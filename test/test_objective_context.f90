program test_objective_context
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_objective, only: objective_t, objective_gradient_context_proc
    use fortnum_status, only: fortnum_status_t, status_ok
    implicit none

    type :: quadratic_context_t
        real(dp) :: target(2)
    end type quadratic_context_t
    type(quadratic_context_t), target :: context
    type(objective_t) :: objective
    type(fortnum_status_t) :: status
    real(dp) :: x(2), gradient(2), value

    context%target = [1.25_dp, -0.75_dp]
    call objective%initialize_context(2, context, quadratic_context, status)
    x = [4.0_dp, -5.0_dp]
    call objective%value_gradient(x, value, gradient, status)
    if (.not. status_ok(status) .or. &
            abs(value - 0.5_dp*sum((x - context%target)**2)) > 1.0e-14_dp .or. &
            maxval(abs(gradient - (x - context%target))) > 1.0e-14_dp) then
        write (error_unit, '(a)') "FAIL [objective-context] callback contract"
        error stop 1
    end if
    write (*, '(a)') "PASS"

contains

    subroutine quadratic_context(context_any, x, value, gradient, status)
        class(*), intent(inout) :: context_any
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: value
        real(dp), intent(out) :: gradient(:)
        type(fortnum_status_t), intent(out) :: status
        select type (context => context_any)
        type is (quadratic_context_t)
            value = 0.5_dp*sum((x - context%target)**2)
            gradient = x - context%target
            status%code = 0
            status%msg = ""
        class default
            value = 0.0_dp
            gradient = 0.0_dp
            status%code = 1
            status%msg = "wrong context type"
        end select
    end subroutine quadratic_context

end program test_objective_context
