module test_trust_region_problems
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_smooth_problem, only: OPT_OK, OPT_DOMAIN
    use fortopt_dense_problem, only: dense_problem_t
    implicit none

    !> f = x.A x/2 - b.x, A tridiagonal (4, -1)
    type, extends(dense_problem_t) :: quadratic_t
        real(dp), allocatable :: rhs(:), scale(:)
    contains
        procedure :: evaluate => quadratic_evaluate
        procedure :: dense_hessian => quadratic_hessian
    end type

    !> extended Rosenbrock, offset + sum of 100 (x_2i - x_2i-1^2)^2 + (1 - x_2i-1)^2
    type, extends(dense_problem_t) :: rosenbrock_t
        real(dp) :: offset = 0.0_dp
        real(dp) :: last_accepted = huge(1.0_dp)
        logical :: monotone = .true.
        integer :: gradients = 0, accepted_points = 0, band = 0, wasted = 0
        real(dp), allocatable :: last_gradient(:)
        logical :: pending = .false., pending_band = .false.
        !> an accepted point without a gradient evaluated at it
        logical :: gradient_elsewhere = .false.
    contains
        procedure :: evaluate => rosenbrock_evaluate
        procedure :: dense_hessian => rosenbrock_hessian
        procedure :: accepted => rosenbrock_accepted
    end type

    !> f = x^2 + (y^2 - 1)^2: from (1, 0) the gradient has no y part and the
    !> Newton step ends on the saddle (0, 0); the minima are (0, +-1)
    type, extends(dense_problem_t) :: saddle_t
    contains
        procedure :: evaluate => saddle_evaluate
        procedure :: dense_hessian => saddle_hessian
    end type

    !> f = (x - 1)^2/2 + soft y^2/2 + y^4/4 with minimum (1, 0): far from it the
    !> Newton step only takes a third off y, and |grad f| = y^3
    type, extends(dense_problem_t) :: soft_t
        real(dp) :: soft = 1.0e-8_dp
    contains
        procedure :: evaluate => soft_evaluate
        procedure :: dense_hessian => soft_hessian
    end type

    !> f = x - log x, defined for x > 0 only
    type, extends(dense_problem_t) :: barrier_t
        integer :: outside = 0
    contains
        procedure :: evaluate => barrier_evaluate
        procedure :: dense_hessian => barrier_hessian
    end type

    !> f = (x - a).A (x - a)/2 + eps |x - r|^2 + c, A = diag(1, 4): the
    !> reference r moves to the iterate at every accepted point further than
    !> delta from it, and c keeps the value there. The gradient there changes
    !> by 2 eps (r_old - x), so a model on the old gradient is stale.
    type, extends(dense_problem_t) :: moving_t
        real(dp) :: eps = 1, delta = 1.0e-3_dp, c = 0, a(2) = [1.0_dp, 2.0_dp]
        real(dp) :: r(2) = 0, xr(2) = 0
        !> a gradient owed at the last rebase point; a model built without it
        logical :: owed = .false., stale = .false.
    contains
        procedure :: evaluate => moving_evaluate
        procedure :: dense_hessian => moving_hessian
        procedure :: rebase => moving_rebase
    end type

contains

    subroutine moving_evaluate(self, x, f, status, g)
        class(moving_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        real(dp), parameter :: w(2) = [1.0_dp, 4.0_dp]
        f = 0.5_dp*sum(w*(x - self%a)**2) + self%eps*sum((x - self%r)**2) + self%c
        if (present(g)) then
            g = w*(x - self%a) + 2*self%eps*(x - self%r)
            if (all(x == self%xr)) self%owed = .false.
        end if
        status = OPT_OK
    end subroutine

    subroutine moving_hessian(self, x, b, status)
        class(moving_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        b = reshape([1 + 2*self%eps, 0.0_dp, 0.0_dp, 4 + 2*self%eps], [2, 2])
        if (self%owed) self%stale = .true.
        status = OPT_OK
    end subroutine

    subroutine moving_rebase(self, x, changed)
        class(moving_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        logical, intent(out) :: changed
        changed = norm2(x - self%r) > self%delta
        if (.not. changed) return
        self%c = self%c + self%eps*sum((x - self%r)**2)
        self%r = x; self%xr = x; self%owed = .true.
    end subroutine

    function tridiagonal(n) result(a)
        integer, intent(in) :: n
        real(dp) :: a(n, n)
        integer :: i
        a = 0
        do i = 1, n
            a(i, i) = 4
            if (i > 1) a(i, i - 1) = -1
            if (i < n) a(i, i + 1) = -1
        end do
    end function

    subroutine quadratic_evaluate(self, x, f, status, g)
        class(quadratic_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        real(dp) :: a(size(x), size(x))
        a = tridiagonal(size(x))
        do status = 1, size(x)
            a(:, status) = a(:, status)*self%scale(status)*self%scale
        end do
        if (present(g)) g = matmul(a, x) - self%rhs
        f = 0.5_dp*dot_product(x, matmul(a, x)) - dot_product(self%rhs, x)
        status = OPT_OK
    end subroutine

    subroutine quadratic_hessian(self, x, b, status)
        class(quadratic_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        integer :: j
        b = tridiagonal(size(x))
        do j = 1, size(x)
            b(:, j) = b(:, j)*self%scale(j)*self%scale
        end do
        status = OPT_OK
    end subroutine

    subroutine rosenbrock_evaluate(self, x, f, status, g)
        class(rosenbrock_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        integer :: i
        f = self%offset
        do i = 1, size(x), 2
            f = f + 100*(x(i + 1) - x(i)**2)**2 + (1 - x(i))**2
        end do
        status = OPT_OK
        if (.not. present(g)) return
        do i = 1, size(x), 2
            g(i) = -400*x(i)*(x(i + 1) - x(i)**2) - 2*(1 - x(i))
            g(i + 1) = 200*(x(i + 1) - x(i)**2)
        end do
        ! a gradient is owed to the start, to the point accepted next, and to
        ! a trial whose change of f lies in the roundoff band; any other one
        ! is wasted
        self%gradients = self%gradients + 1
        if (self%gradients == 1) then
            self%last_accepted = f
        else
            if (self%pending .and. .not. self%pending_band) self%wasted = self%wasted + 1
            self%pending = .true.
            self%pending_band = abs(f - self%last_accepted) <= &
                100*epsilon(1.0_dp)*max(abs(f), abs(self%last_accepted))
            if (self%pending_band) self%band = self%band + 1
        end if
        self%last_gradient = x
    end subroutine

    subroutine rosenbrock_hessian(self, x, b, status)
        class(rosenbrock_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        integer :: i
        b = 0
        do i = 1, size(x), 2
            b(i, i) = 1200*x(i)**2 - 400*x(i + 1) + 2
            b(i, i + 1) = -400*x(i); b(i + 1, i) = -400*x(i)
            b(i + 1, i + 1) = 200
        end do
        status = OPT_OK
    end subroutine

    subroutine rosenbrock_accepted(self, x)
        class(rosenbrock_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: f
        integer :: i
        f = self%offset
        do i = 1, size(x), 2
            f = f + 100*(x(i + 1) - x(i)**2)**2 + (1 - x(i))**2
        end do
        if (f > self%last_accepted) self%monotone = .false.
        self%last_accepted = f
        self%accepted_points = self%accepted_points + 1
        if (.not. self%pending .or. any(x /= self%last_gradient)) &
            self%gradient_elsewhere = .true.
        self%pending = .false.
    end subroutine

    subroutine saddle_evaluate(self, x, f, status, g)
        class(saddle_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        f = x(1)**2 + (x(2)**2 - 1)**2
        if (present(g)) g = [2*x(1), 4*x(2)*(x(2)**2 - 1)]
        status = OPT_OK
    end subroutine

    subroutine saddle_hessian(self, x, b, status)
        class(saddle_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        b = reshape([2.0_dp, 0.0_dp, 0.0_dp, 12*x(2)**2 - 4], [2, 2])
        status = OPT_OK
    end subroutine

    subroutine soft_evaluate(self, x, f, status, g)
        class(soft_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        f = (x(1) - 1)**2/2 + self%soft*x(2)**2/2 + x(2)**4/4
        if (present(g)) g = [x(1) - 1, self%soft*x(2) + x(2)**3]
        status = OPT_OK
    end subroutine

    subroutine soft_hessian(self, x, b, status)
        class(soft_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        b = reshape([1.0_dp, 0.0_dp, 0.0_dp, self%soft + 3*x(2)**2], [2, 2])
        status = OPT_OK
    end subroutine

    subroutine barrier_evaluate(self, x, f, status, g)
        class(barrier_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        f = 0
        if (present(g)) g = 0
        status = OPT_DOMAIN
        if (x(1) <= 0) then
            self%outside = self%outside + 1
            return
        end if
        f = x(1) - log(x(1))
        if (present(g)) g = 1 - 1/x(1)
        status = OPT_OK
    end subroutine

    subroutine barrier_hessian(self, x, b, status)
        class(barrier_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        b = 1/x(1)**2
        status = OPT_OK
    end subroutine
end module test_trust_region_problems

program test_trust_region
    !! Trust-region Newton (fortopt_trust_region) against known minimisers:
    !! one Newton step on a quadratic, also badly scaled; extended Rosenbrock
    !! with monotone accepted values; escape from a saddle that the Newton
    !! step and the gradient both miss (hard case); a domain that the first
    !! trial leaves; a reference that follows the iterate (rebase).
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_trust_region, only: trust_region_newton, trust_region_options_t, &
        trust_region_result_t, TR_CONVERGED, TR_SUBPROBLEM_EXACT, TR_SUBPROBLEM_CG, &
        TR_INVALID_OPTIONS
    use test_trust_region_problems
    implicit none
    integer :: failures
    failures = 0
    call quadratic_case([1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], 'quadratic')
    call quadratic_case([1.0e-3_dp, 1.0e3_dp, 1.0_dp, 1.0e-3_dp, 1.0e3_dp], 'scaled quadratic')
    call rosenbrock_case()
    call rosenbrock_offset_case()
    call rosenbrock_cg_case()
    call saddle_case()
    call saddle_cg_case()
    call soft_case(TR_SUBPROBLEM_EXACT)
    call soft_case(TR_SUBPROBLEM_CG)
    call barrier_case()
    call moving_case()
    call options_case()
    if (failures /= 0) then
        write (error_unit, '(i0,a)') failures, ' trust-region check(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'

contains

    subroutine check(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (.not. ok) then
            failures = failures + 1
            write (error_unit, '(2a)') 'FAIL: ', label
        end if
    end subroutine

    subroutine quadratic_case(scale, label)
        ! the first step is the Newton step and lands on A^-1 b
        real(dp), intent(in) :: scale(:)
        character(*), intent(in) :: label
        type(quadratic_t) :: q
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(5), a(5, 5), exact(5)
        integer :: j
        q%scale = scale; q%rhs = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
        a = tridiagonal(5)
        do j = 1, 5
            a(:, j) = a(:, j)*scale(j)*scale
        end do
        exact = solve_dense(a, q%rhs)
        ! one iteration: the first radius admits the Newton step, which the
        ! ratio test accepts in any diagonal scaling
        x = 0
        opt%max_iterations = 1
        call trust_region_newton(q, x, opt, res)
        print '(a,a,i0,a,es9.2)', label, ': iterations ', res%iterations, ', |x - x*|/|x*| ', &
            norm2(x - exact)/norm2(exact)
        call check(norm2(x - exact) <= 1.0e-10_dp*norm2(exact), label//': one Newton step')
    end subroutine

    function solve_dense(a, b) result(x)
        real(dp), intent(in) :: a(:, :), b(:)
        real(dp) :: x(size(b)), m(size(b), size(b) + 1), f
        integer :: i, k, n
        n = size(b); m(:, :n) = a; m(:, n + 1) = b
        do k = 1, n
            do i = k + 1, n
                f = m(i, k)/m(k, k); m(i, :) = m(i, :) - f*m(k, :)
            end do
        end do
        do i = n, 1, -1
            x(i) = (m(i, n + 1) - dot_product(m(i, i + 1:n), x(i + 1:n)))/m(i, i)
        end do
    end function

    subroutine rosenbrock_case()
        type(rosenbrock_t) :: r
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(10)
        x(1::2) = -1.2_dp; x(2::2) = 1.0_dp
        opt%relative_tolerance = 1.0e-12_dp
        call trust_region_newton(r, x, opt, res)
        print '(a,i0,a,i0,a,es9.2)', 'Rosenbrock n 10: iterations ', res%iterations, &
            ', rejected ', res%rejected, ', |x - 1| ', norm2(x - 1)
        call check(res%status == TR_CONVERGED .and. norm2(x - 1) <= 1.0e-9_dp, &
            'Rosenbrock: minimiser')
        call check(r%monotone, 'Rosenbrock: accepted values decrease')
        call check(res%iterations <= 60, 'Rosenbrock: at most 60 iterations')
        call gradient_checks(r, res, 'Rosenbrock')
    end subroutine

    subroutine rosenbrock_offset_case()
        ! f + 1e3: the last changes of f fall into its roundoff band, where
        ! the trapezoidal rule needs the trial gradient
        type(rosenbrock_t) :: r
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(10)
        x(1::2) = -1.2_dp; x(2::2) = 1.0_dp
        r%offset = 1.0e3_dp
        opt%relative_tolerance = 1.0e-12_dp
        call trust_region_newton(r, x, opt, res)
        call check(res%status == TR_CONVERGED .and. norm2(x - 1) <= 1.0e-9_dp, &
            'Rosenbrock + 1e3: minimiser')
        call gradient_checks(r, res, 'Rosenbrock + 1e3')
        call check(r%band >= 1, 'Rosenbrock + 1e3: roundoff band reached')
    end subroutine

    subroutine gradient_checks(r, res, label)
        ! one gradient at the start and at every accepted point, and the
        ! others only at trials in the roundoff band
        type(rosenbrock_t), intent(inout) :: r
        type(trust_region_result_t), intent(in) :: res
        character(*), intent(in) :: label
        print '(2a,i0,a,i0,a,i0,a,i0)', label, ' gradients: ', res%gradients, &
            ' of ', res%evaluations, ' evaluations, accepted ', r%accepted_points, &
            ', in the roundoff band ', r%band
        if (r%pending .and. .not. r%pending_band) r%wasted = r%wasted + 1
        call check(r%gradients == res%gradients .and. r%wasted == 0 .and. &
            .not. r%gradient_elsewhere, label//': gradients only where owed')
        call check(res%gradients <= 1 + r%accepted_points + r%band .and. &
            res%gradients < res%evaluations, label//': trials without gradient')
    end subroutine

    subroutine rosenbrock_cg_case()
        ! Steihaug CG preconditioned by the Cholesky factor of B + sigma D
        type(rosenbrock_t) :: r
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(10)
        x(1::2) = -1.2_dp; x(2::2) = 1.0_dp
        opt%relative_tolerance = 1.0e-12_dp
        opt%subproblem = TR_SUBPROBLEM_CG
        call trust_region_newton(r, x, opt, res)
        print '(a,i0,a,i0,a,i0,a,es9.2)', 'Rosenbrock n 10, CG: iterations ', res%iterations, &
            ', CG iterations ', res%cg_iterations, ', factorizations ', res%factorizations, &
            ', |x - 1| ', norm2(x - 1)
        call check(res%status == TR_CONVERGED .and. norm2(x - 1) <= 1.0e-9_dp, &
            'Rosenbrock CG: minimiser')
        call check(r%monotone, 'Rosenbrock CG: accepted values decrease')
        call check(res%factorizations >= res%hessians, 'Rosenbrock CG: preconditioned')
    end subroutine

    subroutine saddle_case()
        type(saddle_t) :: s
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(2)
        x = [1.0_dp, 0.0_dp]
        opt%relative_tolerance = 1.0e-12_dp
        call trust_region_newton(s, x, opt, res)
        print '(a,2f12.8,a,i0,a,i0)', 'saddle start (1, 0): x ', x, ', hard cases ', &
            res%hard_cases, ', iterations ', res%iterations
        call check(res%status == TR_CONVERGED .and. abs(x(1)) <= 1.0e-8_dp .and. &
            abs(abs(x(2)) - 1) <= 1.0e-8_dp, 'saddle: reaches a minimum, not (0, 0)')
        call check(res%hard_cases >= 1, 'saddle: hard case taken')
    end subroutine

    subroutine saddle_cg_case()
        ! B = diag(2, -3.88) at the start, where CG meets negative curvature;
        ! from (1, 0) itself the Krylov space misses y and CG ends on the
        ! saddle, the hard case it does not treat
        type(saddle_t) :: s
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(2)
        x = [1.0_dp, 0.1_dp]
        opt%relative_tolerance = 1.0e-12_dp
        opt%subproblem = TR_SUBPROBLEM_CG
        call trust_region_newton(s, x, opt, res)
        print '(a,2f12.8,a,i0)', 'saddle start (1, 0.1), CG: x ', x, ', iterations ', &
            res%iterations
        call check(res%status == TR_CONVERGED .and. abs(x(1)) <= 1.0e-8_dp .and. &
            abs(abs(x(2)) - 1) <= 1.0e-8_dp, 'saddle CG: reaches a minimum, not (0, 0)')
    end subroutine

    subroutine options_case()
        ! eta >= 1/4 or kappa >= 3 lie outside the convergence proof: refused
        ! before the first evaluation
        type(barrier_t) :: b
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(1)
        x = 3.0_dp
        opt%eta = 0.25_dp
        call trust_region_newton(b, x, opt, res)
        call check(res%status == TR_INVALID_OPTIONS .and. res%evaluations == 0, 'options: eta')
        opt%eta = 1.0e-4_dp; opt%kappa = 3.0_dp
        call trust_region_newton(b, x, opt, res)
        call check(res%status == TR_INVALID_OPTIONS .and. res%evaluations == 0, 'options: kappa')
    end subroutine

    subroutine moving_case()
        ! one Newton step minimises the first function, so the old gradient
        ! at the first rebase point is zero while the new one is not. The
        ! returned x minimises the last function, whose reference lies within
        ! delta: |A (x - a)| = 2 eps |x - r| <= 2 eps delta
        type(moving_t) :: m, probe
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(2), f, g(2)
        integer :: st
        x = [-3.0_dp, 5.0_dp]; m%r = x
        opt%relative_tolerance = 0; opt%gradient_tolerance = 1.0e-12_dp
        call trust_region_newton(m, x, opt, res)
        probe = m
        call probe%evaluate(x, f, st, g)
        print '(a,i0,a,i0,a,es9.2,a,es9.2)', 'moving reference: rebases ', res%rebases, &
            ', iterations ', res%iterations, ', |grad f| ', norm2(g), ', |x - a| ', norm2(x - m%a)
        call check(res%status == TR_CONVERGED .and. res%rebases >= 2, &
            'moving reference: converged after rebases')
        call check(.not. m%stale, 'moving reference: every model on the new gradient')
        call check(norm2(g) <= 1.0e-12_dp .and. abs(res%f - f) <= 1.0e-14_dp*abs(f), &
            'moving reference: stationary for the last function')
        call check(norm2([1.0_dp, 4.0_dp]*(x - m%a)) <= 2*m%eps*m%delta + 1.0e-12_dp, &
            'moving reference: within the rebase distance of the minimiser')
    end subroutine

    subroutine soft_case(subproblem)
        ! the gradient test alone stops at y^3 = 1e-8, y = 2e-3
        integer, intent(in) :: subproblem
        type(soft_t) :: s
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(2)
        x = [3.0_dp, 1.0_dp]
        opt%subproblem = subproblem
        opt%relative_tolerance = 0
        opt%gradient_tolerance = 1.0e-8_dp
        opt%step_tolerance = 1.0e-10_dp
        call trust_region_newton(s, x, opt, res)
        print '(a,i0,a,i0,a,es9.2)', 'soft direction, subproblem ', subproblem, ': iterations ', &
            res%iterations, ', |y| ', abs(x(2))
        call check(res%status == TR_CONVERGED .and. abs(x(1) - 1) <= 1.0e-8_dp .and. &
            abs(x(2)) <= 1.0e-6_dp, 'soft direction: minimiser')
    end subroutine

    subroutine barrier_case()
        type(barrier_t) :: b
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp) :: x(1)
        ! from 3 the Newton step 2 x - x^2 lands at -3
        x = 3.0_dp
        opt%relative_tolerance = 1.0e-12_dp
        call trust_region_newton(b, x, opt, res)
        print '(a,f14.10,a,i0,a,i0)', 'x - log x from 3: x ', x(1), ', trials outside ', &
            b%outside, ', iterations ', res%iterations
        call check(res%status == TR_CONVERGED .and. abs(x(1) - 1) <= 1.0e-9_dp, &
            'barrier: minimiser 1')
        call check(b%outside >= 1, 'barrier: a trial left the domain')
    end subroutine
end program test_trust_region
