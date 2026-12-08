module fortopt_residual_problem
    !! A residual F(x) in R^m with its dense Jacobian J = dF/dx (m, n), for
    !! the nonlinear least-squares problem min |F(x)|^2/2. The optimizer only
    !! calls
    !!
    !! - residual_count(): m;
    !! - residual(x, f, status): F(x), or OPT_DOMAIN where F is undefined,
    !!   which rejects the step;
    !! - jacobian(x, jac, status): J at the point of the last residual call,
    !!   which is the start or an accepted trial point, so the application may
    !!   reuse what it computed there;
    !! - accepted(x), optional: called with every accepted point.
    use fortnum_kinds, only: dp
    use fortopt_smooth_problem, only: OPT_OK, OPT_DOMAIN, OPT_FAILED
    implicit none
    private

    public :: OPT_OK, OPT_DOMAIN, OPT_FAILED

    type, abstract, public :: residual_problem_t
    contains
        procedure(count_proc), deferred :: residual_count
        procedure(residual_proc), deferred :: residual
        procedure(jacobian_proc), deferred :: jacobian
        procedure :: accepted => nothing_accepted
    end type residual_problem_t

    abstract interface
        integer function count_proc(self)
            import residual_problem_t
            class(residual_problem_t), intent(inout) :: self
        end function count_proc

        subroutine residual_proc(self, x, f, status)
            import residual_problem_t, dp
            class(residual_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: f(:)
            integer, intent(out) :: status
        end subroutine residual_proc

        subroutine jacobian_proc(self, x, jac, status)
            !! jac(i, j) = dF_i/dx_j at x
            import residual_problem_t, dp
            class(residual_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: jac(:, :)
            integer, intent(out) :: status
        end subroutine jacobian_proc
    end interface

contains

    subroutine nothing_accepted(self, x)
        class(residual_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
    end subroutine nothing_accepted
end module fortopt_residual_problem
