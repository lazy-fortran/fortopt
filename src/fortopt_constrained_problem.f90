module fortopt_constrained_problem
    !! A smooth objective with equality constraints c(x) = 0 (m of them, few
    !! against n): the application adds to smooth_problem_t the values c, the
    !! dense Jacobian A (m, n) and optionally the curvature of the
    !! constraints, so that the model of the last hessian call becomes the
    !! Hessian of the Lagrangian f + mu . c. A problem that can map a point
    !! back onto c = 0 (a retraction: the identity on c = 0, and tangent to
    !! it to first order) provides retract; the trust region then moves on
    !! the constraint manifold itself.
    use fortnum_kinds, only: dp
    use fortopt_smooth_problem, only: smooth_problem_t, OPT_NOT_PROVIDED
    implicit none
    private

    type, abstract, extends(smooth_problem_t), public :: constrained_problem_t
    contains
        procedure(count_proc), deferred :: constraint_count
        procedure(constraints_proc), deferred :: constraints
        procedure(jacobian_proc), deferred :: constraint_jacobian
        procedure :: constraint_curvature => no_curvature
        procedure :: retract => no_retract
    end type constrained_problem_t

    abstract interface
        integer function count_proc(self)
            import constrained_problem_t
            class(constrained_problem_t), intent(inout) :: self
        end function count_proc

        subroutine constraints_proc(self, x, c, status)
            import constrained_problem_t, dp
            class(constrained_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: c(:)
            integer, intent(out) :: status
        end subroutine constraints_proc

        subroutine jacobian_proc(self, x, a, status)
            !! a(i, :) = grad c_i at x
            import constrained_problem_t, dp
            class(constrained_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: a(:, :)
            integer, intent(out) :: status
        end subroutine jacobian_proc
    end interface

contains

    subroutine no_retract(self, x, status)
        !! x <- a point of c = 0 near x; not provided by default
        class(constrained_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        integer, intent(out) :: status
        status = OPT_NOT_PROVIDED
    end subroutine no_retract

    subroutine no_curvature(self, mu, status)
        !! add sum mu_i hess c_i to the model of the last hessian call;
        !! linear constraints need nothing
        class(constrained_problem_t), intent(inout) :: self
        real(dp), intent(in) :: mu(:)
        integer, intent(out) :: status
        status = 0
    end subroutine no_curvature
end module fortopt_constrained_problem
