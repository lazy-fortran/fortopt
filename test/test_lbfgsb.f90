program test_lbfgsb
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_status, only: fortnum_status_t, status_ok, status_set
    use fortopt_lbfgsb, only: lbfgsb_t, lbfgsb_options_t, lbfgsb_result_t
    use fortopt_objective, only: objective_t, CONVERGENCE_GRADIENT
    implicit none

    integer :: failures

    failures = 0
    call test_bounded_quadratic(failures)
    call test_rosenbrock(failures)
    call test_invalid_bounds(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, ' L-BFGS-B test(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'

contains

    subroutine test_bounded_quadratic(failures)
        integer, intent(inout) :: failures
        type(objective_t) :: objective
        type(lbfgsb_t) :: optimizer
        type(lbfgsb_options_t) :: options
        type(lbfgsb_result_t) :: result
        type(fortnum_status_t) :: status
        real(dp) :: x(3), lower(3), upper(3)

        call objective%initialize(3, bounded_quadratic, status)
        x = [-4.0_dp, 0.0_dp, 2.0_dp]
        lower = [0.0_dp, -2.0_dp, -1.0_dp]
        upper = [1.0_dp, -1.0_dp, 1.0_dp]
        options%memory = 4
        options%gradient_tolerance = 1.0e-9_dp
        options%step_tolerance = 1.0e-13_dp
        options%objective_tolerance = 1.0e-13_dp
        options%max_iterations = 200
        call optimizer%minimize(objective, x, lower, upper, options, result, status)
        if (.not. status_ok(status) .or. .not. result%state%converged .or. &
            result%state%reason /= CONVERGENCE_GRADIENT .or. &
            any(x < lower - 1.0e-14_dp) .or. any(x > upper + 1.0e-14_dp) .or. &
            maxval(abs(x - [1.0_dp, -2.0_dp, 0.25_dp])) > 2.0e-7_dp .or. &
            result%line_search_evaluations < 1 .or. result%curvature_updates < 1) then
            write (error_unit, '(a,3es12.4)') &
                'FAIL [lbfgsb] bounded quadratic x=', x
            failures = failures + 1
        end if
    end subroutine test_bounded_quadratic

    subroutine test_rosenbrock(failures)
        integer, intent(inout) :: failures
        type(objective_t) :: objective
        type(lbfgsb_t) :: optimizer
        type(lbfgsb_options_t) :: options
        type(lbfgsb_result_t) :: result
        type(fortnum_status_t) :: status
        real(dp) :: x(2), lower(2), upper(2)

        call objective%initialize(2, rosenbrock, status)
        x = [-1.2_dp, 1.0_dp]
        lower = [-2.0_dp, -2.0_dp]
        upper = [2.0_dp, 2.0_dp]
        options%memory = 5
        options%gradient_tolerance = 1.0e-7_dp
        options%step_tolerance = 1.0e-13_dp
        options%objective_tolerance = 1.0e-13_dp
        options%max_iterations = 1000
        call optimizer%minimize(objective, x, lower, upper, options, result, status)
        if (.not. status_ok(status) .or. .not. result%state%converged .or. &
            maxval(abs(x - 1.0_dp)) > 2.0e-5_dp .or. &
            result%curvature_updates < 2) then
            write (error_unit, '(a,2es12.4)') &
                'FAIL [lbfgsb] Rosenbrock x=', x
            failures = failures + 1
        end if
    end subroutine test_rosenbrock

    subroutine test_invalid_bounds(failures)
        integer, intent(inout) :: failures
        type(objective_t) :: objective
        type(lbfgsb_t) :: optimizer
        type(lbfgsb_options_t) :: options
        type(lbfgsb_result_t) :: result
        type(fortnum_status_t) :: status
        real(dp) :: x(2), lower(2), upper(2)

        call objective%initialize(2, simple_quadratic, status)
        x = 0.0_dp
        lower = [1.0_dp, -1.0_dp]
        upper = [0.0_dp, 1.0_dp]
        call optimizer%minimize(objective, x, lower, upper, options, result, status)
        if (status_ok(status)) then
            write (error_unit, '(a)') 'FAIL [lbfgsb] invalid bounds accepted'
            failures = failures + 1
        end if
    end subroutine test_invalid_bounds

    subroutine bounded_quadratic(x, value, gradient, status)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value, gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp), parameter :: target(3) = [2.0_dp, -3.0_dp, 0.25_dp]
        real(dp), parameter :: weight(3) = [1.0_dp, 2.0_dp, 4.0_dp]

        value = 0.5_dp*sum(weight*(x - target)**2)
        gradient = weight*(x - target)
        call status_set(status, 0, '')
    end subroutine bounded_quadratic

    subroutine simple_quadratic(x, value, gradient, status)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value, gradient(:)
        type(fortnum_status_t), intent(out) :: status

        value = 0.5_dp*sum(x**2)
        gradient = x
        call status_set(status, 0, '')
    end subroutine simple_quadratic

    subroutine rosenbrock(x, value, gradient, status)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value, gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp) :: residual

        residual = x(2) - x(1)**2
        value = (1.0_dp - x(1))**2 + 100.0_dp*residual**2
        gradient(1) = -2.0_dp*(1.0_dp - x(1)) - 400.0_dp*x(1)*residual
        gradient(2) = 200.0_dp*residual
        call status_set(status, 0, '')
    end subroutine rosenbrock

end program test_lbfgsb
