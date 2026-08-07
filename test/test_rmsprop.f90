program test_rmsprop
    use, intrinsic :: iso_fortran_env, only: error_unit
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortopt_rmsprop, only: rmsprop_t
    implicit none

    integer :: failures

    failures = 0
    call test_uncentered(failures)
    call test_centered_momentum(failures)
    call test_validation(failures)
    if (failures /= 0) error stop 1
    write (*, '(a)') "PASS RMSprop independent behavioral oracles"

contains

    subroutine test_uncentered(failures)
        integer, intent(inout) :: failures
        type(rmsprop_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), square_average(2), expected(2)
        real(dp), parameter :: learning_rate = 0.2_dp
        real(dp), parameter :: decay = 0.8_dp
        real(dp), parameter :: epsilon = 0.1_dp
        integer :: step

        x = [1.0_dp, -2.0_dp]
        square_average = 0.0_dp
        call optimizer%initialize(2, status, learning_rate=learning_rate, &
            decay=decay, epsilon=epsilon)
        call check(status%code == FORTNUM_OK, "RMSprop initialize", failures)
        do step = 1, 3
            gradient = [real(step, dp), -0.5_dp*real(step, dp)]
            square_average = decay*square_average + &
                (1.0_dp - decay)*gradient**2
            expected = x - learning_rate*gradient/(sqrt(square_average) + epsilon)
            call optimizer%step(x, gradient, status)
            call check(status%code == FORTNUM_OK, "RMSprop recurrence status", failures)
            call check(maxval(abs(x - expected)) < 2.0e-15_dp, &
                "RMSprop recurrence oracle", failures)
        end do
        call check(optimizer%step_count == 3, "RMSprop step count", failures)
        call check(maxval(abs(optimizer%square_average - square_average)) < &
            2.0e-15_dp, "RMSprop square-average state", failures)
    end subroutine test_uncentered

    subroutine test_centered_momentum(failures)
        integer, intent(inout) :: failures
        type(rmsprop_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), square_average(2), gradient_average(2)
        real(dp) :: momentum_buffer(2), variance(2), direction(2), expected(2)
        real(dp), parameter :: learning_rate = 0.15_dp
        real(dp), parameter :: decay = 0.75_dp
        real(dp), parameter :: epsilon = 0.05_dp
        real(dp), parameter :: momentum = 0.4_dp
        integer :: step

        x = [1.0_dp, -2.0_dp]
        square_average = 0.0_dp
        gradient_average = 0.0_dp
        momentum_buffer = 0.0_dp
        call optimizer%initialize(2, status, learning_rate=learning_rate, &
            decay=decay, epsilon=epsilon, momentum=momentum, centered=.true.)
        call check(status%code == FORTNUM_OK, &
            "centered RMSprop initialize", failures)
        do step = 1, 4
            gradient = [0.3_dp*real(step, dp), -0.2_dp*real(step, dp)]
            square_average = decay*square_average + &
                (1.0_dp - decay)*gradient**2
            gradient_average = decay*gradient_average + &
                (1.0_dp - decay)*gradient
            variance = max(square_average - gradient_average**2, 0.0_dp)
            direction = gradient/(sqrt(variance) + epsilon)
            momentum_buffer = momentum*momentum_buffer + direction
            expected = x - learning_rate*momentum_buffer
            call optimizer%step(x, gradient, status)
            call check(status%code == FORTNUM_OK, &
                "centered RMSprop recurrence status", failures)
            call check(maxval(abs(x - expected)) < 2.0e-14_dp, &
                "centered RMSprop momentum oracle", failures)
        end do
        call check(maxval(abs(optimizer%gradient_average - gradient_average)) < &
            2.0e-14_dp, "centered RMSprop mean state", failures)
        call check(maxval(abs(optimizer%momentum_buffer - momentum_buffer)) < &
            2.0e-14_dp, "centered RMSprop momentum state", failures)
    end subroutine test_centered_momentum

    subroutine test_validation(failures)
        integer, intent(inout) :: failures
        type(rmsprop_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(1), gradient(1)

        call optimizer%initialize(0, status)
        call check(status%code /= FORTNUM_OK, &
            "RMSprop rejects zero dimension", failures)
        call optimizer%initialize(1, status, decay=1.0_dp)
        call check(status%code /= FORTNUM_OK, &
            "RMSprop rejects unit decay", failures)
        call optimizer%initialize(1, status, momentum=-1.0_dp)
        call check(status%code /= FORTNUM_OK, &
            "RMSprop rejects negative momentum", failures)
        call optimizer%initialize(1, status)
        x = 0.0_dp
        gradient = 1.0_dp
        call optimizer%step(x, [1.0_dp, 2.0_dp], status)
        call check(status%code /= FORTNUM_OK, &
            "RMSprop rejects shape mismatch", failures)
    end subroutine test_validation

    subroutine check(condition, description, failures)
        logical, intent(in) :: condition
        character(len=*), intent(in) :: description
        integer, intent(inout) :: failures

        if (.not. condition) then
            failures = failures + 1
            write (error_unit, '(a)') "FAIL ["//trim(description)//"]"
        end if
    end subroutine check

end program test_rmsprop
