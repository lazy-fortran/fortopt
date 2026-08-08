module fortopt_least_squares
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_linalg, only: dense_solve, LINALG_OK
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR, FORTNUM_CONVERGENCE_ERROR
    use fortopt_objective, only: convergence_options_t, convergence_state_t, &
        convergence_reset, convergence_update, CONVERGENCE_GRADIENT
    implicit none
    private

    abstract interface
        subroutine residual_value_proc(x, residual, status)
            import dp, fortnum_status_t
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: residual(:)
            type(fortnum_status_t), intent(out) :: status
        end subroutine residual_value_proc

        subroutine residual_jvp_proc(x, direction, residual_dot, status)
            import dp, fortnum_status_t
            real(dp), intent(in) :: x(:), direction(:)
            real(dp), intent(out) :: residual_dot(:)
            type(fortnum_status_t), intent(out) :: status
        end subroutine residual_jvp_proc

        subroutine residual_vjp_proc(x, residual_bar, gradient, status)
            import dp, fortnum_status_t
            real(dp), intent(in) :: x(:), residual_bar(:)
            real(dp), intent(out) :: gradient(:)
            type(fortnum_status_t), intent(out) :: status
        end subroutine residual_vjp_proc
    end interface

    type, public :: least_squares_t
        integer :: n_parameters = 0
        integer :: n_residuals = 0
        procedure(residual_value_proc), pointer, nopass :: value_callback => null()
        procedure(residual_jvp_proc), pointer, nopass :: jvp_callback => null()
        procedure(residual_vjp_proc), pointer, nopass :: vjp_callback => null()
    contains
        procedure, public :: initialize => least_squares_initialize
        procedure, public :: residual => least_squares_residual
        procedure, public :: jvp => least_squares_jvp
        procedure, public :: vjp => least_squares_vjp
    end type least_squares_t

    type, public :: least_squares_options_t
        integer :: max_iterations = 100
        integer :: max_backtracking = 20
        integer :: max_damping_attempts = 12
        real(dp) :: gradient_tolerance = 1.0e-8_dp
        real(dp) :: step_tolerance = 1.0e-12_dp
        real(dp) :: objective_tolerance = 1.0e-12_dp
        real(dp) :: initial_damping = 1.0e-3_dp
        real(dp) :: damping_increase = 10.0_dp
        real(dp) :: damping_decrease = 0.1_dp
        real(dp) :: minimum_damping = 1.0e-14_dp
        real(dp) :: maximum_damping = 1.0e14_dp
        real(dp) :: armijo_constant = 1.0e-4_dp
    end type least_squares_options_t

    type, public :: least_squares_result_t
        type(convergence_state_t) :: state
        real(dp) :: damping = 0.0_dp
        integer :: accepted_steps = 0
        integer :: linear_solves = 0
        integer :: jvp_evaluations = 0
        integer :: vjp_evaluations = 0
    end type least_squares_result_t

    type, public :: levenberg_marquardt_t
    contains
        procedure, public :: minimize => levenberg_marquardt_minimize
    end type levenberg_marquardt_t

    type, public :: gauss_newton_t
    contains
        procedure, public :: minimize => gauss_newton_minimize
    end type gauss_newton_t

    public :: residual_value_proc, residual_jvp_proc, residual_vjp_proc
    public :: least_squares_initialize
    public :: levenberg_marquardt_minimize, gauss_newton_minimize

contains

    subroutine least_squares_initialize(self, n_parameters, n_residuals, &
            value_callback, jvp_callback, vjp_callback, status)
        class(least_squares_t), intent(out) :: self
        integer, intent(in) :: n_parameters, n_residuals
        procedure(residual_value_proc) :: value_callback
        procedure(residual_jvp_proc) :: jvp_callback
        procedure(residual_vjp_proc) :: vjp_callback
        type(fortnum_status_t), intent(out) :: status

        if (n_parameters < 1 .or. n_residuals < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: dimensions must be positive")
            return
        end if
        self%n_parameters = n_parameters
        self%n_residuals = n_residuals
        self%value_callback => value_callback
        self%jvp_callback => jvp_callback
        self%vjp_callback => vjp_callback
        call status_set(status, FORTNUM_OK, "")
    end subroutine least_squares_initialize

    subroutine least_squares_residual(self, x, residual, status)
        class(least_squares_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: residual(:)
        type(fortnum_status_t), intent(out) :: status

        if (.not. associated(self%value_callback)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: residual callback is not initialized")
            return
        end if
        if (size(x) /= self%n_parameters .or. size(residual) /= self%n_residuals) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: residual shape is invalid")
            return
        end if
        call self%value_callback(x, residual, status)
    end subroutine least_squares_residual

    subroutine least_squares_jvp(self, x, direction, residual_dot, status)
        class(least_squares_t), intent(in) :: self
        real(dp), intent(in) :: x(:), direction(:)
        real(dp), intent(out) :: residual_dot(:)
        type(fortnum_status_t), intent(out) :: status

        if (.not. associated(self%jvp_callback)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: JVP callback is not initialized")
            return
        end if
        if (size(x) /= self%n_parameters .or. size(direction) /= self%n_parameters .or. &
            size(residual_dot) /= self%n_residuals) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: JVP shape is invalid")
            return
        end if
        call self%jvp_callback(x, direction, residual_dot, status)
    end subroutine least_squares_jvp

    subroutine least_squares_vjp(self, x, residual_bar, gradient, status)
        class(least_squares_t), intent(in) :: self
        real(dp), intent(in) :: x(:), residual_bar(:)
        real(dp), intent(out) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status

        if (.not. associated(self%vjp_callback)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: VJP callback is not initialized")
            return
        end if
        if (size(x) /= self%n_parameters .or. size(residual_bar) /= self%n_residuals .or. &
            size(gradient) /= self%n_parameters) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: VJP shape is invalid")
            return
        end if
        call self%vjp_callback(x, residual_bar, gradient, status)
    end subroutine least_squares_vjp

    subroutine levenberg_marquardt_minimize( &
            self, problem, x, options, result, status)
        class(levenberg_marquardt_t), intent(inout) :: self
        type(least_squares_t), intent(in) :: problem
        real(dp), intent(inout) :: x(:)
        type(least_squares_options_t), intent(in) :: options
        type(least_squares_result_t), intent(out) :: result
        type(fortnum_status_t), intent(out) :: status

        call least_squares_minimize(problem, x, options, result, status, .true.)
    end subroutine levenberg_marquardt_minimize

    subroutine gauss_newton_minimize(self, problem, x, options, result, status)
        class(gauss_newton_t), intent(inout) :: self
        type(least_squares_t), intent(in) :: problem
        real(dp), intent(inout) :: x(:)
        type(least_squares_options_t), intent(in) :: options
        type(least_squares_result_t), intent(out) :: result
        type(fortnum_status_t), intent(out) :: status

        call least_squares_minimize(problem, x, options, result, status, .false.)
    end subroutine gauss_newton_minimize

    subroutine least_squares_minimize(problem, x, options, result, status, use_lm)
        type(least_squares_t), intent(in) :: problem
        real(dp), intent(inout) :: x(:)
        type(least_squares_options_t), intent(in) :: options
        type(least_squares_result_t), intent(out) :: result
        type(fortnum_status_t), intent(out) :: status
        logical, intent(in) :: use_lm

        real(dp), allocatable :: residual(:), trial_residual(:), gradient(:)
        real(dp), allocatable :: direction(:), step(:), rhs(:), basis(:)
        real(dp), allocatable :: residual_dot(:), vjp_gradient(:)
        real(dp), allocatable :: normal(:, :), shifted(:, :), trial(:)
        real(dp) :: objective, trial_objective, damping, step_length
        real(dp) :: directional_derivative, gradient_norm
        integer :: n, m, iteration, damping_attempt, line_search, j, info
        logical :: accepted
        !! Default-initialized instances, standing in for empty
        !! structure constructors: nvfortran rejects `T()` outright,
        !! and a declared local carries the same default init.
        type(least_squares_result_t) :: least_squares_result_t_default

        result = least_squares_result_t_default
        call validate_options(options, status)
        if (status%code /= FORTNUM_OK) return
        n = problem%n_parameters
        m = problem%n_residuals
        if (n < 1 .or. m < 1 .or. size(x) /= n) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: problem and x dimensions are invalid")
            return
        end if
        if (.not. associated(problem%value_callback) .or. &
            .not. associated(problem%jvp_callback) .or. &
            .not. associated(problem%vjp_callback)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: one or more callbacks are not initialized")
            return
        end if

        allocate(residual(m), trial_residual(m), gradient(n), direction(n), &
            step(n), rhs(n), basis(n), residual_dot(m), vjp_gradient(n), &
            normal(n, n), shifted(n, n), trial(n))
        call problem%residual(x, residual, status)
        if (status%code /= FORTNUM_OK) return
        objective = 0.5_dp*dot_product(residual, residual)
        if (.not. ieee_is_finite(objective)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: initial residual is not finite")
            return
        end if
        damping = options%initial_damping
        if (.not. use_lm) damping = 0.0_dp
        result%damping = damping
        call reset_state(options, result%state, status)
        if (status%code /= FORTNUM_OK) return
        call problem%vjp(x, residual, gradient, status)
        result%vjp_evaluations = result%vjp_evaluations + 1
        if (status%code /= FORTNUM_OK) return
        step = 0.0_dp
        call convergence_update(result%state, convergence_options(options), objective, &
            gradient, step, status)
        if (status%code /= FORTNUM_OK) return
        if (result%state%converged) then
            call status_set(status, FORTNUM_OK, "")
            return
        end if

        do iteration = 1, options%max_iterations
            call build_normal(problem, x, residual, normal, gradient, basis, &
                residual_dot, vjp_gradient, result, status)
            if (status%code /= FORTNUM_OK) return
            gradient_norm = sqrt(sum(gradient**2))
            if (gradient_norm <= options%gradient_tolerance) then
                result%state%value = objective
                result%state%gradient_norm = gradient_norm
                result%state%converged = .true.
                result%state%reason = CONVERGENCE_GRADIENT
                exit
            end if

            accepted = .false.
            do damping_attempt = 1, options%max_damping_attempts
                shifted = normal
                do j = 1, n
                    shifted(j, j) = shifted(j, j) + damping
                end do
                rhs = -gradient
                call dense_solve(shifted, rhs, direction, info)
                result%linear_solves = result%linear_solves + 1
                if (info /= LINALG_OK) then
                    if (.not. use_lm) exit
                    damping = min(options%maximum_damping, &
                        max(options%minimum_damping, damping*options%damping_increase))
                    cycle
                end if
                directional_derivative = dot_product(gradient, direction)
                step_length = 1.0_dp
                do line_search = 1, options%max_backtracking
                    step = step_length*direction
                    trial = x + step
                    call problem%residual(trial, trial_residual, status)
                    if (status%code /= FORTNUM_OK) return
                    trial_objective = 0.5_dp*dot_product(trial_residual, trial_residual)
                    if (ieee_is_finite(trial_objective) .and. &
                        trial_objective <= objective + options%armijo_constant* &
                        step_length*directional_derivative) then
                        accepted = .true.
                        exit
                    end if
                    step_length = 0.5_dp*step_length
                end do
                if (accepted) exit
                if (.not. use_lm) exit
                damping = min(options%maximum_damping, &
                    max(options%minimum_damping, damping*options%damping_increase))
            end do
            if (.not. accepted) then
                call status_set(status, FORTNUM_CONVERGENCE_ERROR, &
                    "least_squares: step acceptance failed")
                return
            end if

            x = trial
            residual = trial_residual
            objective = trial_objective
            result%accepted_steps = result%accepted_steps + 1
            if (use_lm) then
                damping = max(options%minimum_damping, &
                    damping*options%damping_decrease)
            end if
            result%damping = damping
            call convergence_update(result%state, convergence_options(options), objective, &
                gradient, step, status)
            if (status%code /= FORTNUM_OK) return
            if (result%state%converged) exit
        end do
        call status_set(status, FORTNUM_OK, "")
    end subroutine least_squares_minimize

    subroutine build_normal(problem, x, residual, normal, gradient, basis, &
            residual_dot, vjp_gradient, result, status)
        type(least_squares_t), intent(in) :: problem
        real(dp), intent(in) :: x(:), residual(:)
        real(dp), intent(out) :: normal(:, :), gradient(:)
        real(dp), intent(inout) :: basis(:), residual_dot(:), vjp_gradient(:)
        type(least_squares_result_t), intent(inout) :: result
        type(fortnum_status_t), intent(out) :: status
        integer :: j, k

        call problem%vjp(x, residual, gradient, status)
        result%vjp_evaluations = result%vjp_evaluations + 1
        if (status%code /= FORTNUM_OK) return
        normal = 0.0_dp
        basis = 0.0_dp
        do j = 1, problem%n_parameters
            basis(j) = 1.0_dp
            call problem%jvp(x, basis, residual_dot, status)
            result%jvp_evaluations = result%jvp_evaluations + 1
            if (status%code /= FORTNUM_OK) return
            call problem%vjp(x, residual_dot, vjp_gradient, status)
            result%vjp_evaluations = result%vjp_evaluations + 1
            if (status%code /= FORTNUM_OK) return
            normal(:, j) = vjp_gradient
            basis(j) = 0.0_dp
        end do
        do j = 1, size(normal, 1)
            do k = j + 1, size(normal, 2)
                normal(j, k) = 0.5_dp*(normal(j, k) + normal(k, j))
                normal(k, j) = normal(j, k)
            end do
        end do
    end subroutine build_normal

    subroutine validate_options(options, status)
        type(least_squares_options_t), intent(in) :: options
        type(fortnum_status_t), intent(out) :: status

        if (options%max_iterations < 1 .or. options%max_backtracking < 1 .or. &
            options%max_damping_attempts < 1 .or. options%gradient_tolerance < 0.0_dp .or. &
            options%step_tolerance < 0.0_dp .or. options%objective_tolerance < 0.0_dp .or. &
            options%initial_damping < 0.0_dp .or. options%damping_increase <= 1.0_dp .or. &
            options%damping_decrease <= 0.0_dp .or. options%damping_decrease >= 1.0_dp .or. &
            options%minimum_damping <= 0.0_dp .or. options%maximum_damping < options%minimum_damping .or. &
            options%armijo_constant <= 0.0_dp .or. options%armijo_constant >= 1.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "least_squares: invalid option")
            return
        end if
        call status_set(status, FORTNUM_OK, "")
    end subroutine validate_options

    subroutine reset_state(options, state, status)
        type(least_squares_options_t), intent(in) :: options
        type(convergence_state_t), intent(out) :: state
        type(fortnum_status_t), intent(out) :: status

        call convergence_reset(state, convergence_options(options), status)
    end subroutine reset_state

    function convergence_options(options) result(result_options)
        type(least_squares_options_t), intent(in) :: options
        type(convergence_options_t) :: result_options

        result_options%gradient_tolerance = options%gradient_tolerance
        result_options%step_tolerance = options%step_tolerance
        result_options%objective_tolerance = options%objective_tolerance
        result_options%max_iterations = options%max_iterations + 1
    end function convergence_options

end module fortopt_least_squares
