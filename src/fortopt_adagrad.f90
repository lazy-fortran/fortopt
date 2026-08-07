module fortopt_adagrad
    !! Adagrad with explicit accumulated-square state.
    !!
    !! The update is the canonical diagonal Adagrad recurrence:
    !!
    !!   G <- G + gradient**2
    !!   x <- x - learning_rate*gradient/(sqrt(G) + epsilon).
    !!
    !! `G` and `step_count` are public state so callers can checkpoint and
    !! resume a trajectory without hidden global state.  The implementation
    !! intentionally has no finite-difference or device fallback.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR
    implicit none
    private

    type, public :: adagrad_t
        real(dp), allocatable :: accumulated_square(:)
        real(dp) :: learning_rate = 1.0e-2_dp
        real(dp) :: epsilon = 1.0e-8_dp
        integer :: step_count = 0
    contains
        procedure, public :: initialize => adagrad_initialize
        procedure, public :: step => adagrad_step
    end type adagrad_t

    public :: adagrad_initialize
    public :: adagrad_step

contains

    subroutine adagrad_initialize(self, n, status, learning_rate, epsilon)
        class(adagrad_t), intent(out) :: self
        integer, intent(in) :: n
        type(fortnum_status_t), intent(out) :: status
        real(dp), intent(in), optional :: learning_rate, epsilon

        self%learning_rate = 1.0e-2_dp
        self%epsilon = 1.0e-8_dp
        if (present(learning_rate)) self%learning_rate = learning_rate
        if (present(epsilon)) self%epsilon = epsilon
        if (n < 1 .or. .not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. .not. ieee_is_finite(self%epsilon) .or. &
            self%epsilon <= 0.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: invalid dimension or hyperparameter")
            return
        end if

        allocate(self%accumulated_square(n))
        self%accumulated_square = 0.0_dp
        self%step_count = 0
        call status_set(status, FORTNUM_OK, "")
    end subroutine adagrad_initialize

    subroutine adagrad_step(self, x, gradient, status)
        class(adagrad_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status

        if (.not. allocated(self%accumulated_square)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: optimizer is not initialized")
            return
        end if
        if (size(x) /= size(self%accumulated_square) .or. &
            size(gradient) /= size(x)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: state and gradient dimensions do not match")
            return
        end if
        if (.not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. .not. ieee_is_finite(self%epsilon) .or. &
            self%epsilon <= 0.0_dp .or. any(.not. ieee_is_finite(x)) .or. &
            any(.not. ieee_is_finite(gradient)) .or. &
            any(.not. ieee_is_finite(self%accumulated_square))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: invalid state or non-finite parameter/gradient")
            return
        end if
        if (self%step_count == huge(self%step_count)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: step count overflow")
            return
        end if

        self%accumulated_square = self%accumulated_square + gradient**2
        if (any(.not. ieee_is_finite(self%accumulated_square))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: accumulated square overflow")
            return
        end if
        self%step_count = self%step_count + 1
        x = x - self%learning_rate*gradient/ &
            (sqrt(self%accumulated_square) + self%epsilon)
        if (any(.not. ieee_is_finite(x))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adagrad: parameter update is non-finite")
            return
        end if
        call status_set(status, FORTNUM_OK, "")
    end subroutine adagrad_step

end module fortopt_adagrad
