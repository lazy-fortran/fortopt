program test_newton_krylov
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_status, only: fortnum_status_t, status_ok, status_set
    use fortopt_newton_krylov, only: newton_krylov_options_t, &
        newton_krylov_result_t, newton_krylov_t
    use fortopt_objective, only: objective_t, CONVERGENCE_GRADIENT
    implicit none

    integer :: failures

    failures = 0
    call test_convex_quadratic(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, ' Newton-Krylov test(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'

contains

    subroutine test_convex_quadratic(failures)
        integer, intent(inout) :: failures
        type(objective_t) :: objective
        type(newton_krylov_t) :: optimizer
        type(newton_krylov_options_t) :: options
        type(newton_krylov_result_t) :: result
        type(fortnum_status_t) :: status
        real(dp) :: x(2)

        call objective%initialize(2, quadratic, status)
        x = [4.0_dp, -3.0_dp]
        options%initial_radius = 0.5_dp
        options%maximum_radius = 8.0_dp
        options%gradient_tolerance = 1.0e-9_dp
        options%step_tolerance = 1.0e-13_dp
        options%objective_tolerance = 1.0e-13_dp
        options%max_iterations = 100
        call optimizer%minimize(objective, quadratic_hvp, x, options, result, status)
        if (.not. status_ok(status) .or. .not. result%state%converged .or. &
            result%state%reason /= CONVERGENCE_GRADIENT .or. &
            maxval(abs(x - [1.0_dp, -2.0_dp])) > 2.0e-8_dp .or. &
            result%accepted_steps < 1 .or. result%hvp_evaluations < 2) then
            write (error_unit, '(a,2es12.4)') 'FAIL [newton_krylov] x=', x
            failures = failures + 1
        end if
    end subroutine test_convex_quadratic

    subroutine quadratic(x, value, gradient, status)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value, gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp), parameter :: target(2) = [1.0_dp, -2.0_dp]
        real(dp), parameter :: weight(2) = [2.0_dp, 6.0_dp]

        value = 0.5_dp*sum(weight*(x - target)**2)
        gradient = weight*(x - target)
        call status_set(status, 0, '')
    end subroutine quadratic

    subroutine quadratic_hvp(x, direction, hvp, status)
        real(dp), intent(in) :: x(:), direction(:)
        real(dp), intent(out) :: hvp(:)
        type(fortnum_status_t), intent(out) :: status

        hvp = [2.0_dp*direction(1), 6.0_dp*direction(2)]
        call status_set(status, 0, '')
    end subroutine quadratic_hvp

end program test_newton_krylov
