program test_adamw
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortopt_adamw, only: adamw_t
    use fortnum_status, only: fortnum_status_t, status_ok
    implicit none

    integer :: failures

    failures = 0
    call test_first_update(failures)
    call test_trajectory_oracle(failures)
    call test_invalid_hyperparameter(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, " AdamW test(s) failed"
        error stop 1
    end if
    write (*, '(a)') "PASS"

contains

    subroutine test_first_update(failures)
        integer, intent(inout) :: failures
        type(adamw_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), expected(2)

        call optimizer%initialize(2, status, learning_rate=0.1_dp, &
            beta1=0.9_dp, beta2=0.99_dp, epsilon=1.0e-8_dp, &
            weight_decay=0.2_dp)
        x = [1.0_dp, -2.0_dp]
        gradient = [2.0_dp, -4.0_dp]
        call optimizer%step(x, gradient, status)
        expected = [0.88_dp, -1.86_dp]
        if (.not. status_ok(status) .or. maxval(abs(x - expected)) > 2.0e-8_dp .or. &
            optimizer%step_count /= 1) then
            write (error_unit, '(a,2es12.4)') "FAIL [adamw] first update=", x
            failures = failures + 1
        end if
    end subroutine test_first_update

    subroutine test_trajectory_oracle(failures)
        integer, intent(inout) :: failures
        type(adamw_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), expected(2)
        real(dp) :: m(2), v(2), bias1, bias2, direction(2)
        integer :: step

        x = [1.5_dp, -0.5_dp]
        expected = x
        gradient = [0.3_dp, -0.7_dp]
        m = 0.0_dp
        v = 0.0_dp
        call optimizer%initialize(2, status, learning_rate=0.03_dp, beta1=0.8_dp, &
            beta2=0.9_dp, epsilon=1.0e-7_dp, weight_decay=0.11_dp)
        do step = 1, 4
            call optimizer%step(x, gradient, status)
            m = 0.8_dp*m + 0.2_dp*gradient
            v = 0.9_dp*v + 0.1_dp*gradient**2
            bias1 = 1.0_dp - 0.8_dp**step
            bias2 = 1.0_dp - 0.9_dp**step
            direction = (m/bias1)/(sqrt(v/bias2) + 1.0e-7_dp)
            ! The independent recurrence covers both moments and decoupled
            ! parameter decay without inspecting optimizer internals.
            expected = (1.0_dp - 0.03_dp*0.11_dp)*expected - 0.03_dp*direction
            if (.not. status_ok(status) .or. maxval(abs(x - expected)) > 2.0e-13_dp) then
                write (error_unit, '(a,i0,2es12.4)') &
                    "FAIL [adamw] trajectory step=", step, x
                failures = failures + 1
            end if
        end do
    end subroutine test_trajectory_oracle

    subroutine test_invalid_hyperparameter(failures)
        integer, intent(inout) :: failures
        type(adamw_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(1), gradient(1)

        call optimizer%initialize(2, status, weight_decay=-1.0_dp)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [adamw] negative decay accepted"
            failures = failures + 1
        end if
        call optimizer%initialize(1, status)
        x = 0.0_dp
        gradient = ieee_value(0.0_dp, ieee_quiet_nan)
        call optimizer%step(x, gradient, status)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [adamw] non-finite gradient accepted"
            failures = failures + 1
        end if
    end subroutine test_invalid_hyperparameter

end program test_adamw
