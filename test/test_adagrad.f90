program test_adagrad
    use, intrinsic :: iso_fortran_env, only: error_unit
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortopt_adagrad, only: adagrad_t
    implicit none

    integer :: failures

    failures = 0
    call test_recurrence(failures)
    call test_validation(failures)
    if (failures /= 0) error stop 1

contains

    subroutine test_recurrence(failures)
        integer, intent(inout) :: failures
        type(adagrad_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), accumulated(2), expected(2)
        real(dp), parameter :: learning_rate = 0.2_dp
        real(dp), parameter :: epsilon = 0.1_dp
        integer :: step

        x = [1.0_dp, -2.0_dp]
        accumulated = 0.0_dp
        call optimizer%initialize(2, status, learning_rate=learning_rate, &
            epsilon=epsilon)
        call check(status%code == FORTNUM_OK, "Adagrad initialize", failures)
        do step = 1, 3
            gradient = [real(step, dp), -0.5_dp*real(step, dp)]
            accumulated = accumulated + gradient**2
            expected = x - learning_rate*gradient/(sqrt(accumulated) + epsilon)
            call optimizer%step(x, gradient, status)
            call check(status%code == FORTNUM_OK, "Adagrad recurrence status", failures)
            call check(maxval(abs(x - expected)) < 2.0e-15_dp, &
                "Adagrad recurrence oracle", failures)
        end do
        call check(optimizer%step_count == 3, "Adagrad step count", failures)
        call check(maxval(abs(optimizer%accumulated_square - accumulated)) < &
            2.0e-15_dp, "Adagrad accumulator", failures)
    end subroutine test_recurrence

    subroutine test_validation(failures)
        integer, intent(inout) :: failures
        type(adagrad_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(1), gradient(1)

        call optimizer%initialize(0, status)
        call check(status%code /= FORTNUM_OK, "Adagrad rejects zero dimension", failures)
        call optimizer%initialize(1, status, learning_rate=-1.0_dp)
        call check(status%code /= FORTNUM_OK, "Adagrad rejects negative rate", failures)
        call optimizer%initialize(1, status)
        x = 0.0_dp
        gradient = 1.0_dp
        call optimizer%step(x, [1.0_dp, 2.0_dp], status)
        call check(status%code /= FORTNUM_OK, "Adagrad rejects shape mismatch", failures)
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

end program test_adagrad
