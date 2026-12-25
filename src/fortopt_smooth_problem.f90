module fortopt_smooth_problem
    !! A smooth objective f(x) with a model Hessian B for second-order methods.
    !!
    !! The application keeps its own storage and linear algebra: banded,
    !! sparse, bordered, dense or matrix-free. The optimizer only calls
    !!
    !! - evaluate(x, f, status, g): f(x), and grad f(x) when g is present, or
    !!   OPT_DOMAIN where f is undefined (a folded map, a negative density),
    !!   which rejects the step. Trial points are evaluated without g; g is
    !!   asked for at the start, at accepted points and where f alone cannot
    !!   rank a step, so an application whose gradient is expensive may cache
    !!   the last value evaluation;
    !! - hessian(x): build B, or prepare its action, at an accepted point;
    !! - apply(v, bv): bv = B v;
    !! - factor(shift) and solve(rhs), optional: factor B + shift D, report
    !!   whether it is positive definite, and solve with that factor. The
    !!   defaults report OPT_NOT_PROVIDED.
    !! - solve_many(rhs), optional: solve for every column of rhs, for a
    !!   factor that treats them as a block. The default calls solve;
    !! - rebase(x, changed), optional: at an accepted point, after accepted,
    !!   the problem may replace f by another smooth function with the same
    !!   value at x, for a discretisation that follows the iterate (a
    !!   reference surface or grid frozen between rebases). changed asks the
    !!   optimizer to evaluate f and grad f at x anew, so that the model and
    !!   the convergence test use the exact gradient of the new function. If
    !!   only finitely many rebases occur, the convergence theory of the
    !!   method holds for the function after the last one.
    !!
    !! evaluate must leave the model and the factor of the last hessian and
    !! factor calls intact, since a rejected trial is followed by another
    !! subproblem with the same B.
    use fortnum_kinds, only: dp
    implicit none
    private

    integer, parameter, public :: OPT_OK = 0
    !> the point lies outside the domain of f
    integer, parameter, public :: OPT_DOMAIN = 1
    !> the evaluation itself failed
    integer, parameter, public :: OPT_FAILED = 2
    !> the problem does not implement this optional hook
    integer, parameter, public :: OPT_NOT_PROVIDED = 3

    type, abstract, public :: smooth_problem_t
    contains
        procedure(evaluate_proc), deferred :: evaluate
        procedure(hessian_proc), deferred :: hessian
        procedure(apply_proc), deferred :: apply
        procedure :: factor => no_factor
        procedure :: solve => no_solve
        procedure :: solve_many => solve_each
        procedure :: scaling => unit_scaling
        procedure :: accepted => nothing_accepted
        procedure :: rebase => no_rebase
    end type smooth_problem_t

    abstract interface
        subroutine evaluate_proc(self, x, f, status, g)
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: f
            integer, intent(out) :: status
            real(dp), intent(out), optional :: g(:)
        end subroutine evaluate_proc

        subroutine hessian_proc(self, x, status)
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            integer, intent(out) :: status
        end subroutine hessian_proc

        subroutine apply_proc(self, v, bv)
            !! bv <- B v
            import smooth_problem_t, dp
            class(smooth_problem_t), intent(inout) :: self
            real(dp), intent(in) :: v(:)
            real(dp), intent(out) :: bv(:)
        end subroutine apply_proc
    end interface

contains

    subroutine no_factor(self, shift, positive, status)
        !! factor B + shift D; positive reports positive definiteness
        class(smooth_problem_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        positive = .false.
        status = OPT_NOT_PROVIDED
    end subroutine no_factor

    subroutine no_solve(self, rhs, status)
        !! rhs <- (B + shift D)^-1 rhs with the last positive factor
        class(smooth_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        status = OPT_NOT_PROVIDED
    end subroutine no_solve

    subroutine solve_each(self, rhs, status)
        class(smooth_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:, :)
        integer, intent(out) :: status
        integer :: j
        status = OPT_OK
        do j = 1, size(rhs, 2)
            call self%solve(rhs(:, j), status)
            if (status /= OPT_OK) return
        end do
    end subroutine solve_each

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

    subroutine no_rebase(self, x, changed)
        !! called with every accepted point after accepted; changed reports
        !! that f was replaced (see the module documentation)
        class(smooth_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        logical, intent(out) :: changed
        changed = .false.
    end subroutine no_rebase
end module fortopt_smooth_problem
