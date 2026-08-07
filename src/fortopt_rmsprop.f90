module fortopt_rmsprop
    !! RMSprop with explicit diagonal state.
    !!
    !! The update follows the PyTorch RMSprop convention, with optional
    !! centered statistics and momentum:
    !!
    !!   s <- decay*s + (1-decay)*gradient**2
    !!   g <- decay*g + (1-decay)*gradient       (centered only)
    !!   d <- gradient/(sqrt(s-g**2) + epsilon)  (centered)
    !!      or gradient/(sqrt(s) + epsilon)       (uncentered)
    !!   b <- momentum*b + d                      (momentum > 0)
    !!   x <- x - learning_rate*b.
    !!
    !! Every recurrence state is public so callers can checkpoint and resume
    !! an exact trajectory without hidden global state.  The implementation
    !! does not silently transfer data between devices or use finite
    !! differences as a fallback.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR
    implicit none
    private

    type, public :: rmsprop_t
        real(dp), allocatable :: square_average(:)
        real(dp), allocatable :: momentum_buffer(:)
        real(dp), allocatable :: gradient_average(:)
        real(dp) :: learning_rate = 1.0e-2_dp
        real(dp) :: decay = 0.99_dp
        real(dp) :: epsilon = 1.0e-8_dp
        real(dp) :: momentum = 0.0_dp
        logical :: centered = .false.
        integer :: step_count = 0
    contains
        procedure, public :: initialize => rmsprop_initialize
        procedure, public :: step => rmsprop_step
    end type rmsprop_t

    public :: rmsprop_initialize
    public :: rmsprop_step

contains

    subroutine rmsprop_initialize(self, n, status, learning_rate, decay, &
            epsilon, momentum, centered)
        class(rmsprop_t), intent(out) :: self
        integer, intent(in) :: n
        type(fortnum_status_t), intent(out) :: status
        real(dp), intent(in), optional :: learning_rate, decay, epsilon, momentum
        logical, intent(in), optional :: centered

        self%learning_rate = 1.0e-2_dp
        self%decay = 0.99_dp
        self%epsilon = 1.0e-8_dp
        self%momentum = 0.0_dp
        self%centered = .false.
        if (present(learning_rate)) self%learning_rate = learning_rate
        if (present(decay)) self%decay = decay
        if (present(epsilon)) self%epsilon = epsilon
        if (present(momentum)) self%momentum = momentum
        if (present(centered)) self%centered = centered

        if (n < 1 .or. .not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. .not. ieee_is_finite(self%decay) .or. &
            self%decay < 0.0_dp .or. self%decay >= 1.0_dp .or. &
            .not. ieee_is_finite(self%epsilon) .or. self%epsilon <= 0.0_dp .or. &
            .not. ieee_is_finite(self%momentum) .or. self%momentum < 0.0_dp .or. &
            self%momentum >= 1.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: invalid dimension or hyperparameter")
            return
        end if

        allocate(self%square_average(n), self%momentum_buffer(n), &
            self%gradient_average(n))
        self%square_average = 0.0_dp
        self%momentum_buffer = 0.0_dp
        self%gradient_average = 0.0_dp
        self%step_count = 0
        call status_set(status, FORTNUM_OK, "")
    end subroutine rmsprop_initialize

    subroutine rmsprop_step(self, x, gradient, status)
        class(rmsprop_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp), allocatable :: direction(:), denominator(:), variance(:)

        if (.not. allocated(self%square_average) .or. &
            .not. allocated(self%momentum_buffer) .or. &
            .not. allocated(self%gradient_average)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: optimizer is not initialized")
            return
        end if
        if (size(x) /= size(self%square_average) .or. &
            size(gradient) /= size(x)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: state and gradient dimensions do not match")
            return
        end if
        if (.not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. .not. ieee_is_finite(self%decay) .or. &
            self%decay < 0.0_dp .or. self%decay >= 1.0_dp .or. &
            .not. ieee_is_finite(self%epsilon) .or. self%epsilon <= 0.0_dp .or. &
            .not. ieee_is_finite(self%momentum) .or. self%momentum < 0.0_dp .or. &
            self%momentum >= 1.0_dp .or. any(.not. ieee_is_finite(x)) .or. &
            any(.not. ieee_is_finite(gradient)) .or. &
            any(.not. ieee_is_finite(self%square_average)) .or. &
            any(.not. ieee_is_finite(self%momentum_buffer)) .or. &
            any(.not. ieee_is_finite(self%gradient_average))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: invalid state or non-finite parameter/gradient")
            return
        end if
        if (any(self%square_average < 0.0_dp)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: square-average state is negative")
            return
        end if
        if (self%step_count == huge(self%step_count)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: step count overflow")
            return
        end if

        self%square_average = self%decay*self%square_average + &
            (1.0_dp - self%decay)*gradient**2
        if (self%centered) then
            self%gradient_average = self%decay*self%gradient_average + &
                (1.0_dp - self%decay)*gradient
        end if
        if (any(.not. ieee_is_finite(self%square_average)) .or. &
            any(.not. ieee_is_finite(self%gradient_average))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: running average overflow")
            return
        end if
        self%step_count = self%step_count + 1
        allocate(denominator(size(x)), direction(size(x)))
        if (self%centered) then
            allocate(variance(size(x)))
            variance = self%square_average - self%gradient_average**2
            if (any(.not. ieee_is_finite(variance))) then
                call status_set(status, FORTNUM_DOMAIN_ERROR, &
                    "rmsprop: centered variance is non-finite")
                return
            end if
            ! Roundoff can make the mathematically non-negative variance
            ! slightly negative; clamp only that representational artifact.
            denominator = sqrt(max(variance, 0.0_dp)) + self%epsilon
        else
            denominator = sqrt(self%square_average) + self%epsilon
        end if
        direction = gradient/denominator
        if (self%momentum > 0.0_dp) then
            self%momentum_buffer = self%momentum*self%momentum_buffer + direction
            direction = self%momentum_buffer
        end if
        x = x - self%learning_rate*direction
        if (any(.not. ieee_is_finite(self%momentum_buffer)) .or. &
            any(.not. ieee_is_finite(x))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "rmsprop: parameter update is non-finite")
            return
        end if
        call status_set(status, FORTNUM_OK, "")
    end subroutine rmsprop_step

end module fortopt_rmsprop
