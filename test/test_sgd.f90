program test_sgd
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortopt_sgd, only: sgd_t
    use fortnum_status, only: fortnum_status_t, status_ok
    implicit none

    integer :: failures

    failures = 0
    call test_one_step(failures)
    call test_nesterov_step(failures)
    call test_invalid_state(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, " SGD test(s) failed"
        error stop 1
    end if
    write (*, '(a)') "PASS"

contains

    subroutine test_one_step(failures)
        integer, intent(inout) :: failures
        type(sgd_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2)

        call optimizer%initialize(2, status, learning_rate=0.1_dp, momentum=0.8_dp)
        x = [1.0_dp, -2.0_dp]
        gradient = [2.0_dp, -4.0_dp]
        call optimizer%step(x, gradient, status)
        if (.not. status_ok(status) .or. maxval(abs(x - [0.8_dp, -1.6_dp])) > &
            1.0e-14_dp .or. optimizer%step_count /= 1) then
            write (error_unit, '(a,2es12.4)') "FAIL [sgd] first update=", x
            failures = failures + 1
        end if
        call optimizer%step(x, gradient, status)
        if (.not. status_ok(status) .or. maxval(abs(x - [0.44_dp, -0.88_dp])) > &
            1.0e-14_dp) then
            write (error_unit, '(a,2es12.4)') "FAIL [sgd] momentum update=", x
            failures = failures + 1
        end if
    end subroutine test_one_step

    subroutine test_nesterov_step(failures)
        integer, intent(inout) :: failures
        type(sgd_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(1), gradient(1)

        call optimizer%initialize(1, status, learning_rate=0.1_dp, momentum=0.9_dp, &
            nesterov=.true.)
        x = 1.0_dp
        gradient = 2.0_dp
        call optimizer%step(x, gradient, status)
        if (.not. status_ok(status) .or. abs(x(1) - 0.62_dp) > 1.0e-14_dp) then
            write (error_unit, '(a,es12.4)') "FAIL [sgd] Nesterov update=", x(1)
            failures = failures + 1
        end if
    end subroutine test_nesterov_step

    subroutine test_invalid_state(failures)
        integer, intent(inout) :: failures
        type(sgd_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(1), gradient(1)

        call optimizer%initialize(1, status, momentum=1.0_dp)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [sgd] invalid momentum accepted"
            failures = failures + 1
        end if
        call optimizer%initialize(1, status)
        x = 0.0_dp
        gradient = ieee_value(0.0_dp, ieee_quiet_nan)
        call optimizer%step(x, gradient, status)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [sgd] non-finite gradient accepted"
            failures = failures + 1
        end if
        call optimizer%initialize(1, status, nesterov=.true.)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [sgd] zero-momentum Nesterov accepted"
            failures = failures + 1
        end if
    end subroutine test_invalid_state

end program test_sgd
