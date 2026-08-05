program test_adam
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_adam, only: adam_t
    use fortnum_status, only: fortnum_status_t, status_ok
    implicit none

    integer :: failures
    failures = 0
    call test_first_update(failures)
    call test_quadratic_convergence(failures)
    call test_invalid_hyperparameter(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, " Adam test(s) failed"
        error stop 1
    end if
    write (*, '(a)') "PASS"

contains

    subroutine test_first_update(failures)
        integer, intent(inout) :: failures
        type(adam_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), expected(2)

        call optimizer%initialize(2, status, learning_rate=0.1_dp, &
            beta1=0.9_dp, beta2=0.99_dp, epsilon=1.0e-8_dp)
        x = [1.0_dp, -2.0_dp]
        gradient = [2.0_dp, -4.0_dp]
        call optimizer%step(x, gradient, status)
        expected = [0.9_dp, -1.9_dp]
        if (.not. status_ok(status) .or. maxval(abs(x - expected)) > 1.0e-7_dp .or. &
            optimizer%step_count /= 1) then
            write (error_unit, '(a,2es12.4)') "FAIL [adam] first update=", x
            failures = failures + 1
        end if
    end subroutine test_first_update

    subroutine test_quadratic_convergence(failures)
        integer, intent(inout) :: failures
        type(adam_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), initial_value, final_value
        integer :: i

        call optimizer%initialize(2, status, learning_rate=0.03_dp)
        x = [4.0_dp, -3.0_dp]
        initial_value = quadratic(x)
        do i = 1, 300
            gradient = [2.0_dp*(x(1) - 1.0_dp), 6.0_dp*(x(2) + 2.0_dp)]
            call optimizer%step(x, gradient, status)
            if (.not. status_ok(status)) exit
        end do
        final_value = quadratic(x)
        if (.not. status_ok(status) .or. final_value >= initial_value .or. &
            final_value > 1.0e-4_dp .or. maxval(abs(x - [1.0_dp, -2.0_dp])) > 0.03_dp) then
            write (error_unit, '(a,3es12.4)') &
                "FAIL [adam] quadratic x/value=", x, final_value
            failures = failures + 1
        end if
    end subroutine test_quadratic_convergence

    subroutine test_invalid_hyperparameter(failures)
        integer, intent(inout) :: failures
        type(adam_t) :: optimizer
        type(fortnum_status_t) :: status

        call optimizer%initialize(2, status, beta1=1.0_dp)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [adam] invalid beta accepted"
            failures = failures + 1
        end if
    end subroutine test_invalid_hyperparameter

    pure real(dp) function quadratic(x)
        real(dp), intent(in) :: x(:)
        quadratic = (x(1) - 1.0_dp)**2 + 3.0_dp*(x(2) + 2.0_dp)**2
    end function quadratic

end program test_adam
