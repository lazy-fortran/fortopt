program test_objective
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_objective, only: objective_t, convergence_options_t, &
        convergence_state_t, convergence_reset, &
        convergence_update, CONVERGENCE_GRADIENT
    use fortnum_status, only: fortnum_status_t, status_ok
    implicit none

    integer :: failures

    failures = 0
    call test_callback_and_convergence(failures)
    call test_invalid_shapes(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, " objective test(s) failed"
        error stop 1
    end if
    write (*, '(a)') "PASS"

contains

    subroutine test_callback_and_convergence(failures)
        integer, intent(inout) :: failures
        type(objective_t) :: objective
        type(convergence_options_t) :: options
        type(convergence_state_t) :: state
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(2), value, step(2), target(2)
        integer :: iteration

        target = [1.25_dp, -0.75_dp]
        call objective%initialize(2, quadratic, status)
        x = [4.0_dp, -5.0_dp]
        call objective%value_gradient(x, value, gradient, status)
        if (.not. status_ok(status) .or. &
            abs(value - 0.5_dp*sum((x - target)**2)) > 1.0e-14_dp .or. &
            maxval(abs(gradient - (x - target))) > 1.0e-14_dp) then
            write (error_unit, '(a)') "FAIL [objective] callback contract"
            failures = failures + 1
            return
        end if

        options%gradient_tolerance = 1.0e-10_dp
        options%step_tolerance = 1.0e-14_dp
        options%objective_tolerance = 1.0e-14_dp
        options%max_iterations = 100
        call convergence_reset(state, options, status)
        do iteration = 1, options%max_iterations
            step = -0.5_dp*gradient
            x = x + step
            call objective%value_gradient(x, value, gradient, status)
            call convergence_update(state, options, value, gradient, step, status)
            if (state%converged) exit
        end do
        if (.not. status_ok(status) .or. .not. state%converged .or. &
            state%reason /= CONVERGENCE_GRADIENT .or. &
            maxval(abs(x - target)) > 1.0e-9_dp) then
            write (error_unit, '(a)') "FAIL [convergence] quadratic convergence"
            failures = failures + 1
        end if
    end subroutine test_callback_and_convergence

    subroutine test_invalid_shapes(failures)
        integer, intent(inout) :: failures
        type(objective_t) :: objective
        type(fortnum_status_t) :: status
        real(dp) :: x(2), gradient(1), value

        call objective%initialize(2, quadratic, status)
        call objective%value_gradient(x, value, gradient, status)
        if (status_ok(status)) then
            write (error_unit, '(a)') "FAIL [objective] invalid gradient shape"
            failures = failures + 1
        end if
    end subroutine test_invalid_shapes

    subroutine quadratic(x, value, gradient, status)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value
        real(dp), intent(out) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status
        real(dp), parameter :: target(2) = [1.25_dp, -0.75_dp]

        if (size(x) /= 2 .or. size(gradient) /= 2) then
            value = 0.0_dp
            gradient = 0.0_dp
            call status_set_local(status, 1)
            return
        end if
        value = 0.5_dp*sum((x - target)**2)
        gradient = x - target
        call status_set_local(status, 0)
    end subroutine quadratic

    subroutine status_set_local(status, code)
        type(fortnum_status_t), intent(out) :: status
        integer, intent(in) :: code

        if (code == 0) then
            status%code = 0
            status%msg = ""
        else
            status%code = code
            status%msg = "quadratic: invalid shape"
        end if
    end subroutine status_set_local

end program test_objective
