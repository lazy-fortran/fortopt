module test_equality_problems
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortopt_smooth_problem, only: OPT_OK
    use fortopt_constrained_problem, only: constrained_problem_t
    implicit none

    !> two unknowns, one constraint, dense Hessian of the Lagrangian
    type, extends(constrained_problem_t) :: small_t
        integer :: kind = 0
        real(dp) :: b(2, 2) = 0, d(2) = 1, xlast(2) = 0
        type(cholesky_factorization_t) :: chol
    contains
        procedure :: evaluate => small_evaluate
        procedure :: hessian => small_hessian
        procedure :: apply => small_apply
        procedure :: factor => small_factor
        procedure :: solve => small_solve
        procedure :: scaling => small_scaling
        procedure :: constraint_count => small_count
        procedure :: constraints => small_constraints
        procedure :: constraint_jacobian => small_jacobian
        procedure :: constraint_curvature => small_curvature
    end type

    integer, parameter :: LINEAR = 1, HS6 = 2, CIRCLE = 3, GAUGE = 4, RAYLEIGH = 5, INDEFINITE = 6

    !> the same problems with a retraction onto c = 0
    type, extends(small_t) :: retracted_t
    contains
        procedure :: retract => small_retract
    end type

    !> a problem plus eps |x - r|^2 + c, the reference r moved to the
    !> iterate at every accepted point further than delta from it, c keeping
    !> the value there
    type, extends(small_t) :: moving_t
        real(dp) :: eps = 1, delta = 1.0e-3_dp, c = 0, r(2) = 0
    contains
        procedure :: evaluate => moving_evaluate
        procedure :: hessian => moving_hessian
        procedure :: rebase => moving_rebase
    end type

contains

    subroutine small_evaluate(self, x, f, status, g)
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        real(dp) :: q
        select case (self%kind)
        case (LINEAR)
            f = x(1)**2 + x(2)**2
            if (present(g)) g = 2*x
        case (HS6)
            f = (1 - x(1))**2
            if (present(g)) g = [-2*(1 - x(1)), 0.0_dp]
        case (CIRCLE)
            f = x(1) + x(2)
            if (present(g)) g = [1.0_dp, 1.0_dp]
        case (GAUGE)
            q = x(1)**2 + x(2)**2 - 1
            f = q**2
            if (present(g)) g = 4*q*x
        case (RAYLEIGH)
            f = 2*x(1)**2 + 2*x(1)*x(2) + 3*x(2)**2
            if (present(g)) g = [4*x(1) + 2*x(2), 2*x(1) + 6*x(2)]
        case (INDEFINITE)
            f = (x(1) - 1)**2 - 3*x(2)**2 + x(1)*x(2)
            if (present(g)) g = [2*(x(1) - 1) + x(2), -6*x(2) + x(1)]
        end select
        status = OPT_OK
    end subroutine

    subroutine small_hessian(self, x, status)
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        real(dp) :: q
        self%xlast = x
        select case (self%kind)
        case (LINEAR)
            self%b = reshape([2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp], [2, 2])
        case (HS6)
            self%b = reshape([2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [2, 2])
        case (CIRCLE)
            self%b = 0
        case (GAUGE)
            q = x(1)**2 + x(2)**2 - 1
            self%b(1, 1) = 4*q + 8*x(1)**2; self%b(2, 2) = 4*q + 8*x(2)**2
            self%b(1, 2) = 8*x(1)*x(2); self%b(2, 1) = self%b(1, 2)
        case (RAYLEIGH)
            self%b = reshape([4.0_dp, 2.0_dp, 2.0_dp, 6.0_dp], [2, 2])
        case (INDEFINITE)
            self%b = reshape([2.0_dp, 1.0_dp, 1.0_dp, -6.0_dp], [2, 2])
        end select
        self%d = max(abs([self%b(1, 1), self%b(2, 2)]), 1.0_dp)
        status = OPT_OK
    end subroutine

    subroutine small_curvature(self, mu, rho, status)
        ! rebuilt from the objective's Hessian on every call
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: mu(:), rho
        integer, intent(out) :: status
        real(dp) :: a(1, 2)
        call self%hessian(self%xlast, status)
        call self%constraint_jacobian(self%xlast, a, status)
        self%b = self%b + rho*matmul(transpose(a), a)
        select case (self%kind)
        case (HS6)
            self%b(1, 1) = self%b(1, 1) - 20*mu(1)
        case (CIRCLE)
            self%b(1, 1) = self%b(1, 1) + 2*mu(1); self%b(2, 2) = self%b(2, 2) + 2*mu(1)
        case (RAYLEIGH)
            self%b(1, 1) = self%b(1, 1) + mu(1); self%b(2, 2) = self%b(2, 2) + mu(1)
        end select
        status = OPT_OK
    end subroutine

    subroutine small_apply(self, v, bv)
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        bv = matmul(self%b, v)
    end subroutine

    subroutine small_factor(self, shift, positive, status)
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        real(dp) :: k(2, 2)
        type(fortnum_status_t) :: st
        k = self%b
        k(1, 1) = k(1, 1) + shift*self%d(1); k(2, 2) = k(2, 2) + shift*self%d(2)
        call self%chol%factorize(k, st)
        positive = status_ok(st)
        status = OPT_OK
    end subroutine

    subroutine small_solve(self, rhs, status)
        class(small_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        type(fortnum_status_t) :: st
        call self%chol%solve_vector(rhs, st)
        status = OPT_OK
    end subroutine

    subroutine small_scaling(self, d)
        class(small_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = self%d
    end subroutine

    integer function small_count(self)
        class(small_t), intent(inout) :: self
        small_count = 1
    end function

    subroutine small_constraints(self, x, c, status)
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: c(:)
        integer, intent(out) :: status
        select case (self%kind)
        case (LINEAR)
            c(1) = x(1) + x(2) - 1
        case (HS6)
            c(1) = 10*(x(2) - x(1)**2)
        case (CIRCLE)
            c(1) = x(1)**2 + x(2)**2 - 2
        case (GAUGE)
            c(1) = x(2) - x(1)
        case (RAYLEIGH)
            c(1) = 0.5_dp*(x(1)**2 + x(2)**2 - 1)
        case (INDEFINITE)
            c(1) = x(2) - 0.5_dp*x(1)
        end select
        status = OPT_OK
    end subroutine

    subroutine small_jacobian(self, x, a, status)
        class(small_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: a(:, :)
        integer, intent(out) :: status
        select case (self%kind)
        case (LINEAR)
            a(1, :) = [1.0_dp, 1.0_dp]
        case (HS6)
            a(1, :) = [-20*x(1), 10.0_dp]
        case (CIRCLE)
            a(1, :) = 2*x
        case (GAUGE)
            a(1, :) = [-1.0_dp, 1.0_dp]
        case (RAYLEIGH)
            a(1, :) = x
        case (INDEFINITE)
            a(1, :) = [-0.5_dp, 1.0_dp]
        end select
        status = OPT_OK
    end subroutine
    subroutine small_retract(self, x, status)
        ! the nearest point of c = 0: scaling onto the circles, projection onto
        ! the line
        class(retracted_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        integer, intent(out) :: status
        select case (self%kind)
        case (CIRCLE)
            x = sqrt(2.0_dp)*x/norm2(x)
        case (RAYLEIGH)
            x = x/norm2(x)
        case (GAUGE)
            x = 0.5_dp*(x(1) + x(2))
        case default
            status = 3
            return
        end select
        status = OPT_OK
    end subroutine

    subroutine moving_evaluate(self, x, f, status, g)
        class(moving_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        call small_evaluate(self, x, f, status, g)
        f = f + self%eps*sum((x - self%r)**2) + self%c
        if (present(g)) g = g + 2*self%eps*(x - self%r)
    end subroutine

    subroutine moving_hessian(self, x, status)
        class(moving_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        call small_hessian(self, x, status)
        self%b(1, 1) = self%b(1, 1) + 2*self%eps; self%b(2, 2) = self%b(2, 2) + 2*self%eps
    end subroutine

    subroutine moving_rebase(self, x, changed)
        class(moving_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        logical, intent(out) :: changed
        changed = norm2(x - self%r) > self%delta
        if (.not. changed) return
        self%c = self%c + self%eps*sum((x - self%r)**2)
        self%r = x
    end subroutine
end module test_equality_problems

module test_equality_saddle
    !! f = (x1^2 - 1)^2 + (x2 - 1)^2 + x3^2 subject to x3 = 0, from the origin:
    !! the gradient (0, -2, 0) has no part along x1, where the curvature is -4
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortopt_smooth_problem, only: OPT_OK
    use fortopt_constrained_problem, only: constrained_problem_t
    implicit none
    type, extends(constrained_problem_t) :: saddle3_t
        real(dp) :: b(3, 3) = 0, d(3) = 1, xlast(3) = 0
        type(cholesky_factorization_t) :: chol
    contains
        procedure :: evaluate => s_evaluate
        procedure :: hessian => s_hessian
        procedure :: apply => s_apply
        procedure :: factor => s_factor
        procedure :: solve => s_solve
        procedure :: scaling => s_scaling
        procedure :: constraint_count => s_count
        procedure :: constraints => s_constraints
        procedure :: constraint_jacobian => s_jacobian
        procedure :: constraint_curvature => s_curvature
    end type
contains
    subroutine s_evaluate(self, x, f, status, g)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        f = (x(1)**2 - 1)**2 + (x(2) - 1)**2 + x(3)**2
        if (present(g)) g = [4*x(1)*(x(1)**2 - 1), 2*(x(2) - 1), 2*x(3)]
        status = OPT_OK
    end subroutine
    subroutine s_hessian(self, x, status)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        self%xlast = x
        self%b = 0
        self%b(1, 1) = 12*x(1)**2 - 4; self%b(2, 2) = 2; self%b(3, 3) = 2
        self%d = 1
        status = OPT_OK
    end subroutine
    subroutine s_curvature(self, mu, rho, status)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: mu(:), rho
        integer, intent(out) :: status
        call self%hessian(self%xlast, status)
        self%b(3, 3) = self%b(3, 3) + rho
    end subroutine
    subroutine s_apply(self, v, bv)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        bv = matmul(self%b, v)
    end subroutine
    subroutine s_factor(self, shift, positive, status)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        real(dp) :: k(3, 3)
        type(fortnum_status_t) :: st
        integer :: i
        k = self%b
        do i = 1, 3
            k(i, i) = k(i, i) + shift*self%d(i)
        end do
        call self%chol%factorize(k, st)
        positive = status_ok(st)
        status = OPT_OK
    end subroutine
    subroutine s_solve(self, rhs, status)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        type(fortnum_status_t) :: st
        call self%chol%solve_vector(rhs, st)
        status = OPT_OK
    end subroutine
    subroutine s_scaling(self, d)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = self%d
    end subroutine
    integer function s_count(self)
        class(saddle3_t), intent(inout) :: self
        s_count = 1
    end function
    subroutine s_constraints(self, x, c, status)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: c(:)
        integer, intent(out) :: status
        c(1) = x(3); status = OPT_OK
    end subroutine
    subroutine s_jacobian(self, x, a, status)
        class(saddle3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: a(:, :)
        integer, intent(out) :: status
        a(1, :) = [0.0_dp, 0.0_dp, 1.0_dp]; status = OPT_OK
    end subroutine
end module test_equality_saddle

module test_equality_shift
    !! f = g.x + x.W x/2 with W = diag(-1, 2, -5), g = (1, 1, 0) subject to
    !! x3 = 0: W is indefinite on the null space (threshold shift 1) and
    !! more negative off it (threshold 5 on the whole space)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortopt_smooth_problem, only: OPT_OK
    use fortopt_constrained_problem, only: constrained_problem_t
    implicit none
    real(dp), parameter :: wdiag(3) = [-1.0_dp, 2.0_dp, -5.0_dp]
    real(dp), parameter :: gvec(3) = [1.0_dp, 1.0_dp, 0.0_dp]
    type, extends(constrained_problem_t) :: shift3_t
        real(dp) :: b(3, 3) = 0, w(3) = wdiag
        type(cholesky_factorization_t) :: chol
    contains
        procedure :: evaluate => q_evaluate
        procedure :: hessian => q_hessian
        procedure :: apply => q_apply
        procedure :: factor => q_factor
        procedure :: solve => q_solve
        procedure :: scaling => q_scaling
        procedure :: constraint_count => q_count
        procedure :: constraints => q_constraints
        procedure :: constraint_jacobian => q_jacobian
        procedure :: constraint_curvature => q_curvature
    end type

    !> the constraints x3 = 1 and 1e-4 (x1 - 2) = 0, badly scaled to each other
    type, extends(shift3_t) :: scaled3_t
    contains
        procedure :: constraint_count => r_count
        procedure :: constraints => r_constraints
        procedure :: constraint_jacobian => r_jacobian
    end type
contains
    integer function r_count(self)
        class(scaled3_t), intent(inout) :: self
        r_count = 2
    end function
    subroutine r_constraints(self, x, c, status)
        class(scaled3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: c(:)
        integer, intent(out) :: status
        c = [x(3) - 1, 1.0e-4_dp*(x(1) - 2)]; status = OPT_OK
    end subroutine
    subroutine r_jacobian(self, x, a, status)
        class(scaled3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: a(:, :)
        integer, intent(out) :: status
        a(1, :) = [0.0_dp, 0.0_dp, 1.0_dp]; a(2, :) = [1.0e-4_dp, 0.0_dp, 0.0_dp]
        status = OPT_OK
    end subroutine
    subroutine q_evaluate(self, x, f, status, g)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        f = dot_product(gvec, x) + 0.5_dp*sum(self%w*x**2)
        if (present(g)) g = gvec + self%w*x
        status = OPT_OK
    end subroutine
    subroutine q_hessian(self, x, status)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        call q_curvature(self, [0.0_dp], 0.0_dp, status)
    end subroutine
    subroutine q_curvature(self, mu, rho, status)
        ! W + rho A^T A; W is constant and the constraint linear
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: mu(:), rho
        integer, intent(out) :: status
        integer :: i
        self%b = 0
        do i = 1, 3
            self%b(i, i) = self%w(i)
        end do
        self%b(3, 3) = self%b(3, 3) + rho
        status = OPT_OK
    end subroutine
    subroutine q_apply(self, v, bv)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        bv = matmul(self%b, v)
    end subroutine
    subroutine q_factor(self, shift, positive, status)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        real(dp) :: k(3, 3)
        type(fortnum_status_t) :: st
        integer :: i
        k = self%b
        do i = 1, 3
            k(i, i) = k(i, i) + shift
        end do
        call self%chol%factorize(k, st)
        positive = status_ok(st)
        status = OPT_OK
    end subroutine
    subroutine q_solve(self, rhs, status)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        type(fortnum_status_t) :: st
        call self%chol%solve_vector(rhs, st)
        status = OPT_OK
    end subroutine
    subroutine q_scaling(self, d)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = 1
    end subroutine
    integer function q_count(self)
        class(shift3_t), intent(inout) :: self
        q_count = 1
    end function
    subroutine q_constraints(self, x, c, status)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: c(:)
        integer, intent(out) :: status
        c(1) = x(3); status = OPT_OK
    end subroutine
    subroutine q_jacobian(self, x, a, status)
        class(shift3_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: a(:, :)
        integer, intent(out) :: status
        a(1, :) = [0.0_dp, 0.0_dp, 1.0_dp]; status = OPT_OK
    end subroutine
end module test_equality_shift

program test_equality_trust_region
    !! Trust-region SQP (fortopt_equality_trust_region) against known
    !! constrained minimisers: a linear constraint, Hock-Schittkowski 6, a
    !! linear objective on a circle (all curvature from the constraint),
    !! and an objective flat along a circle whose angle the constraint fixes
    !! (the gauge of a relabelling symmetry), and a reference that follows
    !! the iterate (rebase).
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_trust_region, only: TR_CONVERGED
    use fortopt_equality_trust_region, only: equality_trust_region, &
        equality_trust_region_options_t, equality_trust_region_result_t
    use test_equality_problems
    use test_equality_saddle, only: saddle3_t
    use test_equality_shift, only: shift3_t, scaled3_t
    implicit none
    integer :: failures
    failures = 0
    call case(LINEAR, [3.0_dp, -1.0_dp], [0.5_dp, 0.5_dp], 'linear constraint')
    call case(HS6, [-1.2_dp, 1.0_dp], [1.0_dp, 1.0_dp], 'Hock-Schittkowski 6')
    call case(CIRCLE, [1.0_dp, -0.5_dp], [-1.0_dp, -1.0_dp], 'linear objective on a circle')
    call case(GAUGE, [1.5_dp, 0.2_dp], [sqrt(0.5_dp), sqrt(0.5_dp)], 'flat circle, angle fixed')
    call case(RAYLEIGH, [1.0_dp, 0.3_dp], rayleigh_min(), 'Rayleigh quotient on the circle')
    call manifold_case(CIRCLE, [1.0_dp, -0.5_dp], [-1.0_dp, -1.0_dp], 'retracted: linear objective on a circle')
    call manifold_case(GAUGE, [1.5_dp, 0.2_dp], [sqrt(0.5_dp), sqrt(0.5_dp)], 'retracted: flat circle, angle fixed')
    call manifold_case(RAYLEIGH, [1.0_dp, 0.3_dp], rayleigh_min(), 'retracted: Rayleigh quotient')
    call indefinite_case()
    call saddle_case()
    call null_space_shift_case()
    call moving_case()
    call scaled_case()
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, ' equality trust-region check(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'
contains
    subroutine scaled_case()
        ! W = diag(1, 2, 1): x = (2, -1/2, 1), and W x + g + A^T mu = 0 gives
        ! mu = (-1, -3e4)
        type(scaled3_t) :: p
        type(equality_trust_region_options_t) :: options
        type(equality_trust_region_result_t) :: result
        real(dp) :: x(3)
        p%w = [1.0_dp, 2.0_dp, 1.0_dp]
        x = 0
        options%gradient_tolerance = 1.0e-10_dp
        call equality_trust_region(p, x, options, result)
        if (result%status == TR_CONVERGED .and. &
            maxval(abs(x - [2.0_dp, -0.5_dp, 1.0_dp])) < 1.0e-8_dp .and. &
            maxval(abs(result%multipliers - [-1.0_dp, -3.0e4_dp])) < 1.0e-6_dp) return
        failures = failures + 1
        write (error_unit, '(a,i0,5es12.4)') 'FAIL badly scaled constraints: status ', result%status, x, &
            result%multipliers + [1.0_dp, 3.0e4_dp]
    end subroutine

    function rayleigh_min() result(v)
        ! unit eigenvector of [2 1; 1 3] of the eigenvalue (5 - sqrt 5)/2,
        ! with the sign of the start
        real(dp) :: v(2), lam
        lam = (5 - sqrt(5.0_dp))/2
        v = [1.0_dp, lam - 2]
        v = v/norm2(v)
    end function

    subroutine manifold_case(kind, x0, exact, label)
        ! the retracted method: every iterate on c = 0
        integer, intent(in) :: kind
        real(dp), intent(in) :: x0(2), exact(2)
        character(*), intent(in) :: label
        type(retracted_t) :: prob
        type(equality_trust_region_options_t) :: opt
        type(equality_trust_region_result_t) :: res
        real(dp) :: x(2)
        prob%kind = kind
        x = x0
        opt%relative_tolerance = 1.0e-12_dp; opt%constraint_tolerance = 1.0e-12_dp
        call equality_trust_region(prob, x, opt, res)
        print '(a,a,i0,a,i0,a,i0,a,es9.2)', label, ': status ', res%status, ', iterations ', &
            res%iterations, ', corrections ', res%corrections, ', |x - x*| ', norm2(x - exact)
        if (.not. (res%status == TR_CONVERGED .and. norm2(x - exact) <= 1.0e-8_dp .and. &
                   res%corrections == 0)) then
            failures = failures + 1
            write (error_unit, '(2a)') 'FAIL: ', label
        end if
    end subroutine

    subroutine saddle_case()
        ! the hard case of the tangential subproblem leaves the saddle (0, 1, 0)
        type(saddle3_t) :: prob
        type(equality_trust_region_options_t) :: opt
        type(equality_trust_region_result_t) :: res
        real(dp) :: x(3)
        x = 0
        opt%relative_tolerance = 1.0e-12_dp; opt%constraint_tolerance = 1.0e-12_dp
        call equality_trust_region(prob, x, opt, res)
        print '(a,i0,a,i0,a,3f10.6)', 'saddle on the null space: status ', res%status, &
            ', iterations ', res%iterations, ', x ', x
        if (.not. (res%status == TR_CONVERGED .and. abs(abs(x(1)) - 1) <= 1.0e-10_dp .and. &
                   abs(x(2) - 1) <= 1.0e-10_dp .and. abs(x(3)) <= 1.0e-12_dp)) then
            failures = failures + 1
            write (error_unit, '(a)') 'FAIL: saddle on the null space, minimum (+-1, 1, 0)'
        end if
    end subroutine

    subroutine null_space_shift_case()
        ! one step of radius 2 from x = 0 is the exact subproblem minimiser on
        ! x3 = 0: w = -(1/(s - 1), 1/(s + 2), 0) with |w| = 2 and s > 1, the
        ! shift where W + s I is positive definite on the null space (More and
        ! Sorensen), found here by bisection; the objective is its own model,
        ! so the step is accepted
        type(shift3_t) :: prob
        type(equality_trust_region_options_t) :: opt
        type(equality_trust_region_result_t) :: res
        real(dp) :: x(3), w(3), lo, hi, s
        integer :: it
        lo = 1; hi = 10
        do it = 1, 200
            s = (lo + hi)/2
            if (norm2([1/(s - 1), 1/(s + 2)]) > 2) then
                lo = s
            else
                hi = s
            end if
        end do
        w = [-1/(s - 1), -1/(s + 2), 0.0_dp]
        x = 0
        opt%initial_radius = 2; opt%kappa = 1.0e-10_dp; opt%max_iterations = 1
        call equality_trust_region(prob, x, opt, res)
        print '(a,f8.5,a,es9.2)', 'shift on the null space: s ', s, ', |x - w| ', norm2(x - w)
        if (.not. (res%rejected == 0 .and. norm2(x - w) <= 1.0e-8_dp)) then
            failures = failures + 1
            write (error_unit, '(a)') 'FAIL: step to the subproblem minimiser on the null space'
        end if
    end subroutine

    subroutine moving_case()
        ! |x|^2 on x1 + x2 = 1 with a reference that follows the iterate: the
        ! first SQP step minimises the first function, whose gradient there
        ! is normal to the constraint, while the gradient after the rebase is
        ! not. The last function is stationary, and on the null space its
        ! curvature 2 + 2 eps puts x within eps delta of (1/2, 1/2)
        type(moving_t) :: prob
        type(equality_trust_region_options_t) :: opt
        type(equality_trust_region_result_t) :: res
        real(dp) :: x(2), f, g(2), t(2)
        integer :: st
        prob%kind = LINEAR
        x = [3.0_dp, -1.0_dp]; prob%r = x
        opt%relative_tolerance = 0; opt%gradient_tolerance = 1.0e-12_dp
        opt%constraint_tolerance = 1.0e-12_dp
        call equality_trust_region(prob, x, opt, res)
        call prob%evaluate(x, f, st, g)
        t = [1.0_dp, -1.0_dp]/sqrt(2.0_dp)
        print '(a,i0,a,i0,a,es9.2,a,es9.2)', 'moving reference: rebases ', res%rebases, &
            ', iterations ', res%iterations, ', tangential gradient ', abs(dot_product(g, t)), &
            ', |x - x*| ', norm2(x - 0.5_dp)
        if (.not. (res%status == TR_CONVERGED .and. res%rebases >= 2 .and. &
                   abs(dot_product(g, t)) <= 1.0e-12_dp .and. abs(res%f - f) <= 1.0e-14_dp*abs(f) .and. &
                   norm2(x - 0.5_dp) <= prob%eps*prob%delta + 1.0e-12_dp)) then
            failures = failures + 1
            write (error_unit, '(a)') 'FAIL: moving reference, stationary for the last function'
        end if
    end subroutine

    subroutine indefinite_case()
        ! W = [2 1; 1 -6] is indefinite, positive on the null space of the
        ! linear constraint x2 = x1/2: with rho A^T A the first step is the
        ! exact Newton step on that null space and lands on (4/3, 2/3)
        type(small_t) :: prob
        type(equality_trust_region_options_t) :: opt
        type(equality_trust_region_result_t) :: res
        real(dp) :: x(2)
        prob%kind = INDEFINITE
        x = 0
        opt%relative_tolerance = 1.0e-12_dp; opt%constraint_tolerance = 1.0e-12_dp
        opt%initial_radius = 100
        call equality_trust_region(prob, x, opt, res)
        print '(a,i0,a,i0,a,es9.2)', 'indefinite W, positive on the null space: status ', &
            res%status, ', iterations ', res%iterations, ', |x - x*| ', norm2(x - [4.0_dp, 2.0_dp]/3)
        if (.not. (res%status == TR_CONVERGED .and. res%iterations == 1 .and. &
                   norm2(x - [4.0_dp, 2.0_dp]/3) <= 1.0e-12_dp)) then
            failures = failures + 1
            write (error_unit, '(a)') 'FAIL: indefinite W, one Newton step on the null space'
        end if
    end subroutine

    subroutine case(kind, x0, exact, label)
        integer, intent(in) :: kind
        real(dp), intent(in) :: x0(2), exact(2)
        character(*), intent(in) :: label
        type(small_t) :: prob
        type(equality_trust_region_options_t) :: opt
        type(equality_trust_region_result_t) :: res
        real(dp) :: x(2)
        prob%kind = kind
        x = x0
        opt%relative_tolerance = 1.0e-12_dp; opt%constraint_tolerance = 1.0e-12_dp
        call equality_trust_region(prob, x, opt, res)
        print '(a,a,i0,a,i0,a,i0,a,es9.2)', label, ': status ', res%status, ', iterations ', &
            res%iterations, ', corrections ', res%corrections, ', |x - x*| ', norm2(x - exact)
        if (.not. (res%status == TR_CONVERGED .and. norm2(x - exact) <= 1.0e-8_dp)) then
            failures = failures + 1
            write (error_unit, '(2a)') 'FAIL: ', label
        end if
    end subroutine
end program test_equality_trust_region
