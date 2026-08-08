module fortopt_newton_krylov
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR, FORTNUM_CONVERGENCE_ERROR
    use fortopt_objective, only: objective_t, convergence_options_t, &
        convergence_state_t, convergence_reset, convergence_update, &
        CONVERGENCE_GRADIENT
    implicit none
    private

    abstract interface
        subroutine objective_hvp_proc(x, direction, hvp, status)
            import dp, fortnum_status_t
            real(dp), intent(in) :: x(:), direction(:)
            real(dp), intent(out) :: hvp(:)
            type(fortnum_status_t), intent(out) :: status
        end subroutine objective_hvp_proc
    end interface

    type, public :: newton_krylov_options_t
        integer :: max_iterations = 100
        integer :: max_krylov_iterations = 100
        real(dp) :: gradient_tolerance = 1.0e-8_dp
        real(dp) :: step_tolerance = 1.0e-12_dp
        real(dp) :: objective_tolerance = 1.0e-12_dp
        real(dp) :: initial_radius = 1.0_dp
        real(dp) :: maximum_radius = 1.0e6_dp
        real(dp) :: minimum_radius = 1.0e-14_dp
        real(dp) :: acceptance_threshold = 0.1_dp
        real(dp) :: krylov_tolerance = 1.0e-6_dp
        real(dp) :: curvature_tolerance = 1.0e-14_dp
    end type newton_krylov_options_t

    type, public :: newton_krylov_result_t
        type(convergence_state_t) :: state
        real(dp) :: radius = 0.0_dp
        real(dp) :: last_ratio = 0.0_dp
        integer :: accepted_steps = 0
        integer :: rejected_steps = 0
        integer :: hvp_evaluations = 0
        integer :: krylov_iterations = 0
    end type newton_krylov_result_t

    type, public :: newton_krylov_t
    contains
        procedure, public :: minimize => newton_krylov_minimize
    end type newton_krylov_t

    public :: objective_hvp_proc, newton_krylov_minimize

contains

    subroutine newton_krylov_minimize( &
            self, objective, hvp_callback, x, options, result, status)
        class(newton_krylov_t), intent(inout) :: self
        type(objective_t), intent(in) :: objective
        procedure(objective_hvp_proc) :: hvp_callback
        real(dp), intent(inout) :: x(:)
        type(newton_krylov_options_t), intent(in) :: options
        type(newton_krylov_result_t), intent(out) :: result
        type(fortnum_status_t), intent(out) :: status

        real(dp), allocatable :: gradient(:), trial_gradient(:), step(:)
        real(dp), allocatable :: trial(:)
        real(dp) :: value, trial_value, radius, predicted, actual, ratio
        real(dp) :: step_norm
        integer :: iteration
        logical :: hit_boundary, accepted
        !! Default-initialized instances, standing in for empty
        !! structure constructors: nvfortran rejects `T()` outright,
        !! and a declared local carries the same default init.
        type(newton_krylov_result_t) :: newton_krylov_result_t_default

        result = newton_krylov_result_t_default
        call validate_options(options, status)
        if (status%code /= FORTNUM_OK) return
        if (size(x) < 1 .or. size(x) /= objective%n_parameters) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "newton_krylov: objective and x dimensions are invalid")
            return
        end if
        allocate(gradient(size(x)), trial_gradient(size(x)), step(size(x)), &
            trial(size(x)))
        call objective%value_gradient(x, value, gradient, status)
        if (status%code /= FORTNUM_OK) return
        if (.not. ieee_is_finite(value) .or. any(.not. ieee_is_finite(gradient))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "newton_krylov: initial objective is not finite")
            return
        end if
        call convergence_reset(result%state, convergence_options(options), status)
        if (status%code /= FORTNUM_OK) return
        step = 0.0_dp
        call convergence_update(result%state, convergence_options(options), value, &
            gradient, step, status)
        if (status%code /= FORTNUM_OK) return
        if (result%state%converged) then
            call status_set(status, FORTNUM_OK, "")
            return
        end if

        radius = options%initial_radius
        result%radius = radius
        do iteration = 1, options%max_iterations
            call trust_region_step(objective, hvp_callback, x, gradient, radius, &
                options, step, predicted, hit_boundary, result, status)
            if (status%code /= FORTNUM_OK) return
            step_norm = sqrt(sum(step**2))
            if (step_norm <= options%step_tolerance) then
                result%state%converged = .true.
                result%state%reason = CONVERGENCE_GRADIENT
                call status_set(status, FORTNUM_OK, "")
                return
            end if
            trial = x + step
            call objective%value_gradient(trial, trial_value, trial_gradient, status)
            if (status%code /= FORTNUM_OK) return
            actual = value - trial_value
            if (predicted > 0.0_dp) then
                ratio = actual/predicted
            else
                ratio = -huge(1.0_dp)
            end if
            result%last_ratio = ratio
            accepted = ieee_is_finite(trial_value) .and. ratio >= &
                options%acceptance_threshold
            if (accepted) then
                x = trial
                value = trial_value
                gradient = trial_gradient
                result%accepted_steps = result%accepted_steps + 1
                call convergence_update(result%state, convergence_options(options), &
                    value, gradient, step, status)
                if (status%code /= FORTNUM_OK) return
                if (result%state%converged) exit
            else
                result%rejected_steps = result%rejected_steps + 1
            end if
            call update_radius(radius, ratio, hit_boundary, options)
            result%radius = radius
            if (radius <= options%minimum_radius) then
                call status_set(status, FORTNUM_CONVERGENCE_ERROR, &
                    "newton_krylov: trust-region radius collapsed")
                return
            end if
        end do
        call status_set(status, FORTNUM_OK, "")
    end subroutine newton_krylov_minimize

    subroutine trust_region_step(objective, hvp_callback, x, gradient, radius, &
            options, step, predicted, hit_boundary, result, status)
        type(objective_t), intent(in) :: objective
        procedure(objective_hvp_proc) :: hvp_callback
        real(dp), intent(in) :: x(:), gradient(:), radius
        type(newton_krylov_options_t), intent(in) :: options
        real(dp), intent(out) :: step(:), predicted
        logical, intent(out) :: hit_boundary
        type(newton_krylov_result_t), intent(inout) :: result
        type(fortnum_status_t), intent(out) :: status

        real(dp), allocatable :: residual(:), direction(:), hv_direction(:)
        real(dp), allocatable :: candidate(:), hv_step(:)
        real(dp) :: residual_norm, residual_norm_new, rr, rr_new
        real(dp) :: curvature, alpha, beta, tau, step_norm
        integer :: iteration

        allocate(residual(size(gradient)), direction(size(gradient)), &
            hv_direction(size(gradient)), candidate(size(gradient)), &
            hv_step(size(gradient)))
        step = 0.0_dp
        residual = gradient
        direction = -residual
        rr = dot_product(residual, residual)
        residual_norm = sqrt(rr)
        hit_boundary = .false.
        if (residual_norm <= options%gradient_tolerance) then
            predicted = 0.0_dp
            call status_set(status, FORTNUM_OK, "")
            return
        end if

        do iteration = 1, options%max_krylov_iterations
            call hvp_callback(x, direction, hv_direction, status)
            result%hvp_evaluations = result%hvp_evaluations + 1
            result%krylov_iterations = result%krylov_iterations + 1
            if (status%code /= FORTNUM_OK) return
            curvature = dot_product(direction, hv_direction)
            if (curvature <= options%curvature_tolerance) then
                tau = boundary_tau(step, direction, radius)
                step = step + tau*direction
                hit_boundary = .true.
                exit
            end if
            alpha = rr/curvature
            candidate = step + alpha*direction
            step_norm = sqrt(sum(candidate**2))
            if (step_norm >= radius) then
                tau = boundary_tau(step, direction, radius)
                step = step + tau*direction
                hit_boundary = .true.
                exit
            end if
            step = candidate
            residual = residual + alpha*hv_direction
            rr_new = dot_product(residual, residual)
            if (sqrt(rr_new) <= options%krylov_tolerance*residual_norm) exit
            beta = rr_new/rr
            direction = -residual + beta*direction
            rr = rr_new
        end do

        call hvp_callback(x, step, hv_step, status)
        result%hvp_evaluations = result%hvp_evaluations + 1
        if (status%code /= FORTNUM_OK) return
        predicted = -(dot_product(gradient, step) + &
            0.5_dp*dot_product(step, hv_step))
        call status_set(status, FORTNUM_OK, "")
    end subroutine trust_region_step

    real(dp) function boundary_tau(step, direction, radius) result(tau)
        real(dp), intent(in) :: step(:), direction(:), radius
        real(dp) :: a, b, c, discriminant

        a = dot_product(direction, direction)
        b = 2.0_dp*dot_product(step, direction)
        c = dot_product(step, step) - radius*radius
        if (a <= 0.0_dp) then
            tau = 0.0_dp
            return
        end if
        discriminant = max(0.0_dp, b*b - 4.0_dp*a*c)
        tau = (-b + sqrt(discriminant))/(2.0_dp*a)
        tau = max(0.0_dp, tau)
    end function boundary_tau

    subroutine update_radius(radius, ratio, hit_boundary, options)
        real(dp), intent(inout) :: radius
        real(dp), intent(in) :: ratio
        logical, intent(in) :: hit_boundary
        type(newton_krylov_options_t), intent(in) :: options

        if (ratio < 0.25_dp) then
            radius = 0.25_dp*radius
        else if (ratio > 0.75_dp .and. hit_boundary) then
            radius = min(options%maximum_radius, 2.0_dp*radius)
        end if
        radius = min(options%maximum_radius, max(options%minimum_radius, radius))
    end subroutine update_radius

    subroutine validate_options(options, status)
        type(newton_krylov_options_t), intent(in) :: options
        type(fortnum_status_t), intent(out) :: status

        if (options%max_iterations < 1 .or. options%max_krylov_iterations < 1 .or. &
            options%gradient_tolerance < 0.0_dp .or. options%step_tolerance < 0.0_dp .or. &
            options%objective_tolerance < 0.0_dp .or. options%initial_radius <= 0.0_dp .or. &
            options%maximum_radius < options%initial_radius .or. &
            options%minimum_radius <= 0.0_dp .or. &
            options%acceptance_threshold < 0.0_dp .or. &
            options%acceptance_threshold >= 1.0_dp .or. options%krylov_tolerance <= 0.0_dp .or. &
            options%curvature_tolerance < 0.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "newton_krylov: invalid option")
            return
        end if
        call status_set(status, FORTNUM_OK, "")
    end subroutine validate_options

    function convergence_options(options) result(result_options)
        type(newton_krylov_options_t), intent(in) :: options
        type(convergence_options_t) :: result_options

        result_options%gradient_tolerance = options%gradient_tolerance
        result_options%step_tolerance = options%step_tolerance
        result_options%objective_tolerance = options%objective_tolerance
        result_options%max_iterations = options%max_iterations + 1
    end function convergence_options

end module fortopt_newton_krylov
