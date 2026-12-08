module fortopt_smooth_problem
    !! A smooth objective f(x) with a model Hessian B for second-order methods.
    !!
    !! The application keeps its own storage and linear algebra: banded,
    !! sparse, bordered or dense. The optimizer only calls
    !!
    !! - evaluate(x): f(x) and grad f(x), or OPT_DOMAIN where f is undefined
    !!   (a folded map, a negative density), which rejects the step;
    !! - hessian(x): build B at an accepted point;
    !! - factor(shift): factor B + shift D, reporting whether it is positive
    !!   definite; solve and apply then act on that factor and on B.
    !!
    !! evaluate must leave the model of the last hessian call intact, since
    !! a rejected trial is followed by another subproblem with the same B.
    use fortnum_kinds, only: dp
    implicit none
    private

    integer, parameter, public :: OPT_OK = 0
    !> the point lies outside the domain of f
    integer, parameter, public :: OPT_DOMAIN = 1
    !> the evaluation itself failed
    integer, parameter, public :: OPT_FAILED = 2

    type, abstract, public :: smooth_problem_t
    contains
        procedure(evaluate_proc), deferred :: evaluate
        procedure(hessian_proc), deferred :: hessian
        procedure(factor_proc), deferred :: factor
        procedure(solve_proc), deferred :: solve
        procedure(apply_proc), deferred :: apply
        procedure :: scaling => unit_scaling
        procedure :: accepted => nothing_accepted
    end type smooth_problem_t

    abstract interface
        subroutine evaluate_proc(self, x, f, g, status)
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: f, g(:)
            integer, intent(out) :: status
        end subroutine evaluate_proc

        subroutine hessian_proc(self, x, status)
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            integer, intent(out) :: status
        end subroutine hessian_proc

        subroutine factor_proc(self, shift, positive)
            !! factor B + shift D; positive reports positive definiteness
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: shift
            logical, intent(out) :: positive
        end subroutine factor_proc

        subroutine solve_proc(self, rhs)
            !! rhs <- (B + shift D)^-1 rhs with the last positive factor
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(inout) :: rhs(:)
        end subroutine solve_proc

        subroutine apply_proc(self, v, bv)
            !! bv <- B v
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: v(:)
            real(dp), intent(out) :: bv(:)
        end subroutine apply_proc
    end interface

contains

    subroutine unit_scaling(self, d)
        !! positive diagonal D of the trust-region norm |p|_D = sqrt(p.D p),
        !! asked for after every hessian call
        class(smooth_problem_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = 1.0_dp
    end subroutine unit_scaling

    subroutine nothing_accepted(self, x)
        !! called with every accepted point
        class(smooth_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
    end subroutine nothing_accepted
end module fortopt_smooth_problem
