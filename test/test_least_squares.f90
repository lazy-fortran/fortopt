program test_least_squares
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_status, only: fortnum_status_t, status_ok, status_set
    use fortopt_least_squares, only: gauss_newton_t, least_squares_options_t, &
        least_squares_result_t, least_squares_t, levenberg_marquardt_t
    implicit none

    integer :: failures

    failures = 0
    call test_gauss_newton(failures)
    call test_levenberg_marquardt(failures)
    call test_invalid_problem(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, ' least-squares test(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'

contains

    subroutine test_gauss_newton(failures)
        integer, intent(inout) :: failures
        type(least_squares_t) :: problem
        type(gauss_newton_t) :: optimizer
        type(least_squares_options_t) :: options
        type(least_squares_result_t) :: result
        type(fortnum_status_t) :: status
        real(dp) :: x(2)

        call problem%initialize(2, 2, linear_residual, linear_jvp, linear_vjp, status)
        x = 0.0_dp
        options%max_iterations = 20
        options%gradient_tolerance = 1.0e-10_dp
        options%step_tolerance = 1.0e-13_dp
        options%objective_tolerance = 1.0e-13_dp
        call optimizer%minimize(problem, x, options, result, status)
        if (.not. status_ok(status) .or. .not. result%state%converged .or. &
            maxval(abs(x - [2.0_dp, 1.0_dp])) > 2.0e-10_dp .or. &
            result%jvp_evaluations < 2 .or. result%vjp_evaluations < 3) then
            write (error_unit, '(a,2es12.4)') 'FAIL [gauss_newton] x=', x
            failures = failures + 1
        end if
    end subroutine test_gauss_newton

    subroutine test_levenberg_marquardt(failures)
        integer, intent(inout) :: failures
        type(least_squares_t) :: problem
        type(levenberg_marquardt_t) :: optimizer
        type(least_squares_options_t) :: options
        type(least_squares_result_t) :: result
        type(fortnum_status_t) :: status
        real(dp) :: x(2), residual(2), gradient(2), direction(2), residual_dot(2)
        real(dp) :: lhs, rhs

        call problem%initialize(2, 2, linear_residual, linear_jvp, linear_vjp, status)
        x = [-1.0_dp, 4.0_dp]
        options%max_iterations = 50
        options%gradient_tolerance = 1.0e-10_dp
        options%step_tolerance = 1.0e-13_dp
        options%objective_tolerance = 1.0e-13_dp
        options%initial_damping = 1.0_dp
        call optimizer%minimize(problem, x, options, result, status)
        call linear_residual(x, residual, status)
        direction = [0.3_dp, -0.7_dp]
        call linear_jvp(x, direction, residual_dot, status)
        call linear_vjp(x, residual, gradient, status)
        lhs = dot_product(residual_dot, residual)
        rhs = dot_product(direction, gradient)
        if (.not. status_ok(status) .or. .not. result%state%converged .or. &
            maxval(abs(x - [2.0_dp, 1.0_dp])) > 2.0e-8_dp .or. &
            abs(lhs - rhs) > 1.0e-14_dp .or. result%accepted_steps < 1) then
            write (error_unit, '(a,2es12.4)') 'FAIL [levenberg_marquardt] x=', x
            failures = failures + 1
        end if
    end subroutine test_levenberg_marquardt

    subroutine test_invalid_problem(failures)
        integer, intent(inout) :: failures
        type(least_squares_t) :: problem
        type(least_squares_options_t) :: options
        type(least_squares_result_t) :: result
        type(gauss_newton_t) :: optimizer
        type(fortnum_status_t) :: status
        real(dp) :: x(2)

        call problem%initialize(0, 2, linear_residual, linear_jvp, linear_vjp, status)
        if (status_ok(status)) then
            write (error_unit, '(a)') 'FAIL [least_squares] invalid dimensions accepted'
            failures = failures + 1
        end if
        x = 0.0_dp
        call optimizer%minimize(problem, x, options, result, status)
        if (status_ok(status)) then
            write (error_unit, '(a)') 'FAIL [least_squares] invalid problem accepted'
            failures = failures + 1
        end if
    end subroutine test_invalid_problem

    subroutine linear_residual(x, residual, status)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: residual(:)
        type(fortnum_status_t), intent(out) :: status

        residual = [x(1) + x(2) - 3.0_dp, 2.0_dp*x(1) - x(2) - 3.0_dp]
        call status_set(status, 0, '')
    end subroutine linear_residual

    subroutine linear_jvp(x, direction, residual_dot, status)
        real(dp), intent(in) :: x(:), direction(:)
        real(dp), intent(out) :: residual_dot(:)
        type(fortnum_status_t), intent(out) :: status

        residual_dot = [direction(1) + direction(2), 2.0_dp*direction(1) - direction(2)]
        call status_set(status, 0, '')
    end subroutine linear_jvp

    subroutine linear_vjp(x, residual_bar, gradient, status)
        real(dp), intent(in) :: x(:), residual_bar(:)
        real(dp), intent(out) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status

        gradient = [residual_bar(1) + 2.0_dp*residual_bar(2), &
            residual_bar(1) - residual_bar(2)]
        call status_set(status, 0, '')
    end subroutine linear_vjp

end program test_least_squares
