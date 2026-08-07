module fortopt_adamw
    !! Adam with decoupled weight decay (AdamW).
    !!
    !! The gradient passed to `step` is the objective gradient.  Weight decay
    !! is applied directly to the parameters, after the bias-corrected Adam
    !! direction has been formed, and is therefore not coupled to the
    !! adaptive moments:
    !!
    !!     m <- beta1*m + (1-beta1)*gradient
    !!     v <- beta2*v + (1-beta2)*gradient**2
    !!     x <- (1-learning_rate*weight_decay)*x
    !!          - learning_rate*mhat/(sqrt(vhat)+epsilon).
    !!
    !! All state is explicit so callers can checkpoint and resume an exact
    !! trajectory without process-global state.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR
    implicit none
    private

    type, public :: adamw_t
        real(dp), allocatable :: first_moment(:)
        real(dp), allocatable :: second_moment(:)
        real(dp) :: learning_rate = 1.0e-3_dp
        real(dp) :: beta1 = 0.9_dp
        real(dp) :: beta2 = 0.999_dp
        real(dp) :: epsilon = 1.0e-8_dp
        real(dp) :: weight_decay = 0.0_dp
        integer :: step_count = 0
    contains
        procedure, public :: initialize => adamw_initialize
        procedure, public :: step => adamw_step
    end type adamw_t

    public :: adamw_initialize
    public :: adamw_step

contains

    subroutine adamw_initialize(self, n, status, learning_rate, beta1, beta2, &
            epsilon, weight_decay)
        class(adamw_t), intent(out) :: self
        integer, intent(in) :: n
        type(fortnum_status_t), intent(out) :: status
        real(dp), intent(in), optional :: learning_rate, beta1, beta2, epsilon
        real(dp), intent(in), optional :: weight_decay

        self%learning_rate = 1.0e-3_dp
        self%beta1 = 0.9_dp
        self%beta2 = 0.999_dp
        self%epsilon = 1.0e-8_dp
        self%weight_decay = 0.0_dp
        if (present(learning_rate)) self%learning_rate = learning_rate
        if (present(beta1)) self%beta1 = beta1
        if (present(beta2)) self%beta2 = beta2
        if (present(epsilon)) self%epsilon = epsilon
        if (present(weight_decay)) self%weight_decay = weight_decay

        if (n < 1 .or. .not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. &
            .not. ieee_is_finite(self%beta1) .or. self%beta1 < 0.0_dp .or. &
            self%beta1 >= 1.0_dp .or. .not. ieee_is_finite(self%beta2) .or. &
            self%beta2 < 0.0_dp .or. self%beta2 >= 1.0_dp .or. &
            .not. ieee_is_finite(self%epsilon) .or. self%epsilon <= 0.0_dp .or. &
            .not. ieee_is_finite(self%weight_decay) .or. &
            self%weight_decay < 0.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adamw: invalid dimension or hyperparameter")
            return
        end if

        allocate(self%first_moment(n), self%second_moment(n))
        self%first_moment = 0.0_dp
        self%second_moment = 0.0_dp
        self%step_count = 0
        call status_set(status, FORTNUM_OK, "")
    end subroutine adamw_initialize

    subroutine adamw_step(self, x, gradient, status)
        class(adamw_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp) :: bias1, bias2, decay_factor
        real(dp), allocatable :: first_hat(:), second_hat(:)

        if (.not. allocated(self%first_moment) .or. &
            size(x) /= size(self%first_moment) .or. &
            size(gradient) /= size(x)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adamw: state and gradient dimensions do not match")
            return
        end if
        if (.not. ieee_is_finite(self%learning_rate) .or. &
            self%learning_rate <= 0.0_dp .or. &
            .not. ieee_is_finite(self%beta1) .or. self%beta1 < 0.0_dp .or. &
            self%beta1 >= 1.0_dp .or. .not. ieee_is_finite(self%beta2) .or. &
            self%beta2 < 0.0_dp .or. self%beta2 >= 1.0_dp .or. &
            .not. ieee_is_finite(self%epsilon) .or. self%epsilon <= 0.0_dp .or. &
            .not. ieee_is_finite(self%weight_decay) .or. &
            self%weight_decay < 0.0_dp .or. any(.not. ieee_is_finite(x)) .or. &
            any(.not. ieee_is_finite(gradient))) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "adamw: invalid state or non-finite parameter/gradient")
            return
        end if
        if (self%step_count == huge(self%step_count)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, "adamw: step count overflow")
            return
        end if

        self%step_count = self%step_count + 1
        self%first_moment = self%beta1*self%first_moment + &
            (1.0_dp - self%beta1)*gradient
        self%second_moment = self%beta2*self%second_moment + &
            (1.0_dp - self%beta2)*gradient**2
        bias1 = 1.0_dp - self%beta1**self%step_count
        bias2 = 1.0_dp - self%beta2**self%step_count
        allocate(first_hat(size(x)), second_hat(size(x)))
        first_hat = self%first_moment/bias1
        second_hat = self%second_moment/bias2
        decay_factor = 1.0_dp - self%learning_rate*self%weight_decay
        x = decay_factor*x - self%learning_rate*first_hat/ &
            (sqrt(second_hat) + self%epsilon)
        call status_set(status, FORTNUM_OK, "")
    end subroutine adamw_step

end module fortopt_adamw
