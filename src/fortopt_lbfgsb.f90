module fortopt_lbfgsb
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR, FORTNUM_CONVERGENCE_ERROR
    use fortopt_objective, only: objective_t, convergence_options_t, &
        convergence_state_t, convergence_reset, convergence_update, &
        CONVERGENCE_GRADIENT
    implicit none
    private

    type, public :: lbfgsb_options_t
        integer :: memory = 10
        integer :: max_iterations = 1000
        integer :: max_line_search = 40
        real(dp) :: gradient_tolerance = 1.0e-8_dp
        real(dp) :: step_tolerance = 1.0e-12_dp
        real(dp) :: objective_tolerance = 1.0e-12_dp
        real(dp) :: armijo_constant = 1.0e-4_dp
        real(dp) :: minimum_step = 1.0e-14_dp
        real(dp) :: curvature_tolerance = 1.0e-10_dp
    end type lbfgsb_options_t

    type, public :: lbfgsb_result_t
        type(convergence_state_t) :: state
        integer :: line_search_evaluations = 0
        integer :: curvature_updates = 0
    end type lbfgsb_result_t

    type, public :: lbfgsb_t
    contains
        procedure, public :: minimize => lbfgsb_minimize
    end type lbfgsb_t

    public :: lbfgsb_minimize

contains

    subroutine lbfgsb_minimize(self, objective, x, lower, upper, options, result, status)
        class(lbfgsb_t), intent(inout) :: self
        type(objective_t), intent(in) :: objective
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: lower(:), upper(:)
        type(lbfgsb_options_t), intent(in) :: options
        type(lbfgsb_result_t), intent(out) :: result
        type(fortnum_status_t), intent(out) :: status

        real(dp), allocatable :: gradient(:), projected_gradient(:)
        real(dp), allocatable :: trial_gradient(:), gradient_step(:), trial(:), step(:)
        real(dp), allocatable :: direction(:), q(:), r(:), alpha(:), rho(:)
        real(dp), allocatable :: s_history(:, :), y_history(:, :)
        real(dp) :: value, trial_value, gamma, dot_sy, dot_yy
        real(dp) :: directional_derivative, step_length, norm_scale
        integer :: n, history_count, iteration, line_search, k
        logical :: accepted, use_fallback
        !! Default-initialized instances, standing in for empty
        !! structure constructors: nvfortran rejects `T()` outright,
        !! and a declared local carries the same default init.
        type(lbfgsb_result_t) :: lbfgsb_result_t_default

        result = lbfgsb_result_t_default
        call validate_options(options, status)
        if (status%code /= FORTNUM_OK) return
        n = size(x)
        if (n < 1 .or. size(lower) /= n .or. size(upper) /= n) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "lbfgsb: parameter and bound shapes are invalid")
            return
        end if
        if (any(lower > upper)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "lbfgsb: lower bound exceeds upper bound")
            return
        end if
        if (objective%n_parameters /= n) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "lbfgsb: objective dimension does not match x")
            return
        end if

        allocate(gradient(n), projected_gradient(n), trial_gradient(n), &
            gradient_step(n), trial(n), step(n), direction(n), q(n), r(n), &
            alpha(options%memory), rho(options%memory), &
            s_history(n, options%memory), y_history(n, options%memory))
        s_history = 0.0_dp
        y_history = 0.0_dp
        rho = 0.0_dp
        history_count = 0

        x = min(upper, max(lower, x))
        call objective%value_gradient(x, value, gradient, status)
        if (status%code /= FORTNUM_OK) return
        if (.not. ieee_is_finite(value) .or. any(.not. ieee_is_finite(gradient))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "lbfgsb: initial objective is not finite")
            return
        end if
        call projected_gradient_at(x, gradient, lower, upper, projected_gradient)
        call initialize_convergence(options, result%state, status)
        if (status%code /= FORTNUM_OK) return
        step = 0.0_dp
        call convergence_update(result%state, convergence_options(options), value, &
            projected_gradient, step, status)
        if (status%code /= FORTNUM_OK) return
        if (result%state%converged) then
            call status_set(status, FORTNUM_OK, "")
            return
        end if

        do iteration = 1, options%max_iterations
            q = projected_gradient
            do k = history_count, 1, -1
                alpha(k) = rho(k)*dot_product(s_history(:, k), q)
                q = q - alpha(k)*y_history(:, k)
            end do
            if (history_count > 0) then
                dot_sy = dot_product(s_history(:, history_count), &
                    y_history(:, history_count))
                dot_yy = dot_product(y_history(:, history_count), &
                    y_history(:, history_count))
                if (dot_yy > 0.0_dp) then
                    gamma = dot_sy/dot_yy
                else
                    gamma = 1.0_dp
                end if
            else
                gamma = 1.0_dp
            end if
            r = gamma*q
            do k = 1, history_count
                r = r + s_history(:, k)*( &
                    alpha(k) - rho(k)*dot_product(y_history(:, k), r))
            end do
            direction = -r
            call projected_step(x, direction, lower, upper, step)
            directional_derivative = dot_product(gradient, step)
            norm_scale = max(1.0_dp, sqrt(sum(projected_gradient**2)))
            use_fallback = directional_derivative >= -1.0e-12_dp*norm_scale
            if (use_fallback) then
                direction = -projected_gradient
                call projected_step(x, direction, lower, upper, step)
                directional_derivative = dot_product(gradient, step)
            end if
            if (sqrt(sum(step**2)) <= options%minimum_step) then
                result%state%converged = .true.
                result%state%reason = CONVERGENCE_GRADIENT
                call status_set(status, FORTNUM_OK, "")
                return
            end if

            accepted = .false.
            step_length = 1.0_dp
            do line_search = 1, options%max_line_search
                trial = min(upper, max(lower, x + step_length*step))
                step = trial - x
                if (sqrt(sum(step**2)) <= options%minimum_step) exit
                call objective%value_gradient(trial, trial_value, trial_gradient, status)
                result%line_search_evaluations = &
                    result%line_search_evaluations + 1
                if (status%code /= FORTNUM_OK) return
                if (ieee_is_finite(trial_value) .and. &
                    all(ieee_is_finite(trial_gradient))) then
                    if (trial_value <= value + options%armijo_constant* &
                        step_length*directional_derivative) then
                        accepted = .true.
                        exit
                    end if
                end if
                step_length = 0.5_dp*step_length
                if (step_length < options%minimum_step) exit
            end do
            if (.not. accepted) then
                call status_set(status, FORTNUM_CONVERGENCE_ERROR, &
                    "lbfgsb: Armijo line search failed")
                return
            end if

            step = trial - x
            gradient_step = trial_gradient - gradient
            call update_history(step, gradient_step, options, &
                s_history, y_history, rho, history_count, &
                result%curvature_updates)
            x = trial
            value = trial_value
            gradient = trial_gradient
            call projected_gradient_at(x, gradient, lower, upper, projected_gradient)
            call convergence_update(result%state, convergence_options(options), value, &
                projected_gradient, step, status)
            if (status%code /= FORTNUM_OK) return
            if (result%state%converged) exit
        end do
        call status_set(status, FORTNUM_OK, "")
    end subroutine lbfgsb_minimize

    subroutine validate_options(options, status)
        type(lbfgsb_options_t), intent(in) :: options
        type(fortnum_status_t), intent(out) :: status

        if (options%memory < 1 .or. options%max_iterations < 1 .or. &
            options%max_line_search < 1 .or. options%gradient_tolerance < 0.0_dp .or. &
            options%step_tolerance < 0.0_dp .or. options%objective_tolerance < 0.0_dp .or. &
            options%armijo_constant <= 0.0_dp .or. options%armijo_constant >= 1.0_dp .or. &
            options%minimum_step <= 0.0_dp .or. options%curvature_tolerance < 0.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "lbfgsb: invalid option")
            return
        end if
        call status_set(status, FORTNUM_OK, "")
    end subroutine validate_options

    subroutine initialize_convergence(options, state, status)
        type(lbfgsb_options_t), intent(in) :: options
        type(convergence_state_t), intent(out) :: state
        type(fortnum_status_t), intent(out) :: status

        call convergence_reset(state, convergence_options(options), status)
    end subroutine initialize_convergence

    function convergence_options(options) result(result_options)
        type(lbfgsb_options_t), intent(in) :: options
        type(convergence_options_t) :: result_options

        result_options%gradient_tolerance = options%gradient_tolerance
        result_options%step_tolerance = options%step_tolerance
        result_options%objective_tolerance = options%objective_tolerance
        result_options%max_iterations = options%max_iterations + 1
    end function convergence_options

    subroutine projected_gradient_at(x, gradient, lower, upper, projected_gradient)
        real(dp), intent(in) :: x(:), gradient(:), lower(:), upper(:)
        real(dp), intent(out) :: projected_gradient(:)
        integer :: i

        projected_gradient = gradient
        do i = 1, size(x)
            if (lower(i) == upper(i)) then
                projected_gradient(i) = 0.0_dp
            else if (x(i) <= lower(i) .and. gradient(i) > 0.0_dp) then
                projected_gradient(i) = 0.0_dp
            else if (x(i) >= upper(i) .and. gradient(i) < 0.0_dp) then
                projected_gradient(i) = 0.0_dp
            end if
        end do
    end subroutine projected_gradient_at

    subroutine projected_step(x, direction, lower, upper, step)
        real(dp), intent(in) :: x(:), direction(:), lower(:), upper(:)
        real(dp), intent(out) :: step(:)

        step = min(upper, max(lower, x + direction)) - x
    end subroutine projected_step

    subroutine update_history(step, gradient_step, options, s_history, &
            y_history, rho, history_count, curvature_updates)
        real(dp), intent(in) :: step(:), gradient_step(:)
        type(lbfgsb_options_t), intent(in) :: options
        real(dp), intent(inout) :: s_history(:, :), y_history(:, :), rho(:)
        integer, intent(inout) :: history_count, curvature_updates
        real(dp) :: dot_sy, scale

        dot_sy = dot_product(step, gradient_step)
        scale = max(1.0_dp, sqrt(sum(step**2))*sqrt(sum(gradient_step**2)))
        if (dot_sy <= options%curvature_tolerance*scale) return
        if (history_count < options%memory) then
            history_count = history_count + 1
        else
            if (options%memory > 1) then
                s_history(:, 1:options%memory - 1) = &
                    s_history(:, 2:options%memory)
                y_history(:, 1:options%memory - 1) = &
                    y_history(:, 2:options%memory)
                rho(1:options%memory - 1) = rho(2:options%memory)
            end if
        end if
        s_history(:, history_count) = step
        y_history(:, history_count) = gradient_step
        rho(history_count) = 1.0_dp/dot_sy
        curvature_updates = curvature_updates + 1
    end subroutine update_history

end module fortopt_lbfgsb
