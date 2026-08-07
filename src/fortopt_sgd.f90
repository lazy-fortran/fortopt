module fortopt_sgd
    !! Deterministic stochastic-gradient updates with optional momentum.
    !!
    !! The state is deliberately explicit so a caller can checkpoint and
    !! resume a training trajectory without relying on process-global state.
    !! With `nesterov=.false.`, the update is
    !!
    !!     v <- momentum*v + gradient
    !!     x <- x - learning_rate*v.
    !!
    !! With Nesterov acceleration the look-ahead direction is used after the
    !! velocity update: `gradient + momentum*v`.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR
    implicit none
    private

    type, public :: sgd_t
        real(dp), allocatable :: velocity(:)
        real(dp) :: learning_rate = 1.0e-2_dp
        real(dp) :: momentum = 0.0_dp
        logical :: nesterov = .false.
        integer :: step_count = 0
    contains
        procedure, public :: initialize => sgd_initialize
        procedure, public :: step => sgd_step
    end type sgd_t

    public :: sgd_initialize
    public :: sgd_step

contains

    subroutine sgd_initialize(self, n, status, learning_rate, momentum, nesterov)
        class(sgd_t), intent(out) :: self
        integer, intent(in) :: n
        type(fortnum_status_t), intent(out) :: status
        real(dp), intent(in), optional :: learning_rate, momentum
        logical, intent(in), optional :: nesterov

        self%learning_rate = 1.0e-2_dp
        self%momentum = 0.0_dp
        self%nesterov = .false.
        if (present(learning_rate)) self%learning_rate = learning_rate
        if (present(momentum)) self%momentum = momentum
        if (present(nesterov)) self%nesterov = nesterov

        if (n < 1 .or. .not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. &
            .not. ieee_is_finite(self%momentum) .or. &
            self%momentum < 0.0_dp .or. self%momentum >= 1.0_dp .or. &
            (self%nesterov .and. self%momentum <= 0.0_dp)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "sgd: invalid dimension or hyperparameter")
            return
        end if

        allocate(self%velocity(n))
        self%velocity = 0.0_dp
        self%step_count = 0
        call status_set(status, FORTNUM_OK, "")
    end subroutine sgd_initialize

    subroutine sgd_step(self, x, gradient, status)
        class(sgd_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp), allocatable :: direction(:)

        if (.not. allocated(self%velocity)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "sgd: optimizer is not initialized")
            return
        end if
        if (size(x) /= size(self%velocity) .or. size(gradient) /= size(x)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "sgd: state and gradient dimensions do not match")
            return
        end if
        if (.not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. &
            .not. ieee_is_finite(self%momentum) .or. &
            self%momentum < 0.0_dp .or. self%momentum >= 1.0_dp .or. &
            (self%nesterov .and. self%momentum <= 0.0_dp) .or. &
            any(.not. ieee_is_finite(gradient))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "sgd: invalid state or non-finite gradient")
            return
        end if
        if (self%step_count == huge(self%step_count)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, "sgd: step count overflow")
            return
        end if

        self%step_count = self%step_count + 1
        self%velocity = self%momentum*self%velocity + gradient
        allocate(direction(size(x)))
        direction = self%velocity
        if (self%nesterov) direction = gradient + self%momentum*self%velocity
        x = x - self%learning_rate*direction
        call status_set(status, FORTNUM_OK, "")
    end subroutine sgd_step

end module fortopt_sgd
