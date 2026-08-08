module fortopt_objective
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR
    implicit none
    private

    integer, parameter, public :: CONVERGENCE_NONE = 0
    integer, parameter, public :: CONVERGENCE_GRADIENT = 1
    integer, parameter, public :: CONVERGENCE_STEP = 2
    integer, parameter, public :: CONVERGENCE_MAX_ITERATIONS = 3

    abstract interface
        subroutine objective_gradient_proc(x, value, gradient, status)
            import dp, fortnum_status_t
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: value
            real(dp), intent(out) :: gradient(:)
            type(fortnum_status_t), intent(out) :: status
        end subroutine objective_gradient_proc

        subroutine objective_gradient_context_proc(context, x, value, gradient, status)
            import dp, fortnum_status_t
            class(*), intent(inout) :: context
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: value
            real(dp), intent(out) :: gradient(:)
            type(fortnum_status_t), intent(out) :: status
        end subroutine objective_gradient_context_proc
    end interface

    type, public :: objective_t
        integer :: n_parameters = 0
        procedure(objective_gradient_proc), pointer, nopass :: callback => null()
        procedure(objective_gradient_context_proc), pointer, nopass :: context_callback => null()
        class(*), pointer :: context => null()
    contains
        procedure, public :: initialize => objective_initialize
        procedure, public :: initialize_context => objective_initialize_context
        procedure, public :: value_gradient => objective_value_gradient
    end type objective_t

    type, public :: convergence_options_t
        real(dp) :: gradient_tolerance = 1.0e-8_dp
        real(dp) :: step_tolerance = 1.0e-12_dp
        real(dp) :: objective_tolerance = 1.0e-12_dp
        integer :: max_iterations = 1000
    end type convergence_options_t

    type, public :: convergence_state_t
        integer :: iteration = 0
        integer :: reason = CONVERGENCE_NONE
        logical :: converged = .false.
        logical :: has_previous = .false.
        real(dp) :: value = huge(1.0_dp)
        real(dp) :: gradient_norm = huge(1.0_dp)
        real(dp) :: step_norm = huge(1.0_dp)
        real(dp) :: objective_change = huge(1.0_dp)
        real(dp) :: previous_value = huge(1.0_dp)
    end type convergence_state_t

    public :: objective_gradient_proc
    public :: objective_gradient_context_proc
    public :: convergence_reset
    public :: convergence_update

contains

    subroutine objective_initialize(self, n_parameters, callback, status)
        class(objective_t), intent(out) :: self
        integer, intent(in) :: n_parameters
        procedure(objective_gradient_proc) :: callback
        type(fortnum_status_t), intent(out) :: status

        if (n_parameters < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "objective: parameter count must be positive")
            return
        end if
        self%n_parameters = n_parameters
        self%callback => callback
        nullify(self%context_callback, self%context)
        call status_set(status, FORTNUM_OK, "")
    end subroutine objective_initialize

    subroutine objective_initialize_context(self, n_parameters, context, callback, status)
        class(objective_t), intent(out) :: self
        integer, intent(in) :: n_parameters
        class(*), target, intent(inout) :: context
        procedure(objective_gradient_context_proc) :: callback
        type(fortnum_status_t), intent(out) :: status

        if (n_parameters < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "objective: parameter count must be positive")
            return
        end if
        self%n_parameters = n_parameters
        nullify(self%callback)
        self%context_callback => callback
        self%context => context
        call status_set(status, FORTNUM_OK, "")
    end subroutine objective_initialize_context

    subroutine objective_value_gradient(self, x, value, gradient, status)
        class(objective_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value
        real(dp), intent(out) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status

        if (.not. associated(self%callback) .and. &
                .not. associated(self%context_callback)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "objective: callback is not initialized")
            return
        end if
        if (size(x) /= self%n_parameters .or. size(gradient) /= size(x)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "objective: parameter or gradient shape is invalid")
            return
        end if
        if (associated(self%context_callback)) then
            if (.not. associated(self%context)) then
                call status_set(status, FORTNUM_DOMAIN_ERROR, &
                    "objective: context callback has no context")
                return
            end if
            call self%context_callback(self%context, x, value, gradient, status)
        else
            call self%callback(x, value, gradient, status)
        end if
    end subroutine objective_value_gradient

    subroutine convergence_reset(state, options, status)
        type(convergence_state_t), intent(out) :: state
        type(convergence_options_t), intent(in) :: options
        type(fortnum_status_t), intent(out) :: status
        !! Default-initialized instances, standing in for empty
        !! structure constructors: nvfortran rejects `T()` outright,
        !! and a declared local carries the same default init.
        type(convergence_state_t) :: convergence_state_t_default

        if (options%gradient_tolerance < 0.0_dp .or. &
            options%step_tolerance < 0.0_dp .or. &
            options%objective_tolerance < 0.0_dp .or. &
            options%max_iterations < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "convergence: invalid tolerance or iteration limit")
            return
        end if
        state = convergence_state_t_default
        call status_set(status, FORTNUM_OK, "")
    end subroutine convergence_reset

    subroutine convergence_update(state, options, value, gradient, step, status)
        type(convergence_state_t), intent(inout) :: state
        type(convergence_options_t), intent(in) :: options
        real(dp), intent(in) :: value, gradient(:), step(:)
        type(fortnum_status_t), intent(out) :: status

        if (size(gradient) < 1 .or. size(step) /= size(gradient)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "convergence: gradient and step shapes are invalid")
            return
        end if
        if (options%gradient_tolerance < 0.0_dp .or. &
            options%step_tolerance < 0.0_dp .or. &
            options%objective_tolerance < 0.0_dp .or. &
            options%max_iterations < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "convergence: invalid tolerance or iteration limit")
            return
        end if
        if (state%converged) then
            call status_set(status, FORTNUM_OK, "")
            return
        end if

        state%iteration = state%iteration + 1
        state%value = value
        state%gradient_norm = sqrt(sum(gradient*gradient))
        state%step_norm = sqrt(sum(step*step))
        if (state%has_previous) then
            state%objective_change = abs(value - state%previous_value)
        else
            state%objective_change = huge(1.0_dp)
        end if

        if (state%gradient_norm <= options%gradient_tolerance) then
            state%converged = .true.
            state%reason = CONVERGENCE_GRADIENT
        else if (state%has_previous .and. state%step_norm <= &
                options%step_tolerance .and. state%objective_change <= &
                options%objective_tolerance) then
            state%converged = .true.
            state%reason = CONVERGENCE_STEP
        else if (state%iteration >= options%max_iterations) then
            state%reason = CONVERGENCE_MAX_ITERATIONS
        end if
        state%previous_value = value
        state%has_previous = .true.
        call status_set(status, FORTNUM_OK, "")
    end subroutine convergence_update

end module fortopt_objective
