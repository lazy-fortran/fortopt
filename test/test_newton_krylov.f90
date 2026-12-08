module test_newton_krylov_problem
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_smooth_problem, only: smooth_problem_t, OPT_OK
    implicit none

    !> f = sum(w (x - x*)^2)/2 with w = (2, 6) and x* = (1, -2), given by its
    !> Hessian-vector product only
    type, extends(smooth_problem_t) :: quadratic_t
        integer :: products = 0
    contains
        procedure :: evaluate => quadratic_evaluate
        procedure :: hessian => quadratic_hessian
        procedure :: apply => quadratic_apply
    end type

    real(dp), parameter :: target(2) = [1.0_dp, -2.0_dp]
    real(dp), parameter :: weight(2) = [2.0_dp, 6.0_dp]

contains

    subroutine quadratic_evaluate(self, x, f, status, g)
        class(quadratic_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        f = 0.5_dp*sum(weight*(x - target)**2)
        if (present(g)) g = weight*(x - target)
        status = OPT_OK
    end subroutine

    subroutine quadratic_hessian(self, x, status)
        class(quadratic_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        status = OPT_OK
    end subroutine

    subroutine quadratic_apply(self, v, bv)
        class(quadratic_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        bv = weight*v
        self%products = self%products + 1
    end subroutine
end module test_newton_krylov_problem

program test_newton_krylov
    !! Matrix-free trust-region Newton-Krylov: Steihaug CG on a convex
    !! quadratic given only by its Hessian-vector product reaches the known
    !! minimiser; the exact subproblem refuses a problem without a factor.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_trust_region, only: trust_region_newton, trust_region_options_t, &
        trust_region_result_t, TR_CONVERGED, TR_NOT_PROVIDED, TR_SUBPROBLEM_CG
    use test_newton_krylov_problem, only: quadratic_t
    implicit none

    integer :: failures

    failures = 0
    call test_convex_quadratic(failures)
    call test_exact_needs_factor(failures)
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, ' Newton-Krylov test(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'

contains

    subroutine test_convex_quadratic(failures)
        integer, intent(inout) :: failures
        type(quadratic_t) :: problem
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp) :: x(2)

        x = [4.0_dp, -3.0_dp]
        options%subproblem = TR_SUBPROBLEM_CG
        options%initial_radius = 0.5_dp
        options%max_radius = 8.0_dp
        options%gradient_tolerance = 1.0e-9_dp
        options%relative_tolerance = 0.0_dp
        options%max_iterations = 100
        call trust_region_newton(problem, x, options, result)
        if (result%status /= TR_CONVERGED .or. &
            maxval(abs(x - [1.0_dp, -2.0_dp])) > 2.0e-8_dp .or. &
            result%iterations - result%rejected < 1 .or. problem%products < 2) then
            write (error_unit, '(a,2es12.4)') 'FAIL [newton_krylov] x=', x
            failures = failures + 1
        end if
    end subroutine test_convex_quadratic

    subroutine test_exact_needs_factor(failures)
        integer, intent(inout) :: failures
        type(quadratic_t) :: problem
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp) :: x(2)

        x = [4.0_dp, -3.0_dp]
        call trust_region_newton(problem, x, options, result)
        if (result%status /= TR_NOT_PROVIDED .or. any(x /= [4.0_dp, -3.0_dp])) then
            write (error_unit, '(a,i0)') 'FAIL [exact without factor] status=', &
                result%status
            failures = failures + 1
        end if
    end subroutine test_exact_needs_factor

end program test_newton_krylov
