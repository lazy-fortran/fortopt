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

    !> extended Rosenbrock, sum of 100 (x_2i - x_2i-1^2)^2 + (1 - x_2i-1)^2
    type, extends(dense_problem_t) :: rosenbrock_t
        real(dp) :: last_accepted = huge(1.0_dp)
        logical :: monotone = .true.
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

    !> f = x - log x, defined for x > 0 only
    type, extends(dense_problem_t) :: barrier_t
        integer :: outside = 0
    contains
        procedure :: evaluate => barrier_evaluate
        procedure :: dense_hessian => barrier_hessian
    end type

contains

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

    subroutine quadratic_evaluate(self, x, f, g, status)
        class(quadratic_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f, g(:)
        integer, intent(out) :: status
        real(dp) :: a(size(x), size(x))
        a = tridiagonal(size(x))
        do status = 1, size(x)
            a(:, status) = a(:, status)*self%scale(status)*self%scale
        end do
        g = matmul(a, x) - self%rhs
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

    subroutine rosenbrock_evaluate(self, x, f, g, status)
        class(rosenbrock_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f, g(:)
        integer, intent(out) :: status
        integer :: i
        f = 0; g = 0
        do i = 1, size(x), 2
            f = f + 100*(x(i + 1) - x(i)**2)**2 + (1 - x(i))**2
            g(i) = -400*x(i)*(x(i + 1) - x(i)**2) - 2*(1 - x(i))
            g(i + 1) = 200*(x(i + 1) - x(i)**2)
        end do
        status = OPT_OK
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
        real(dp) :: f, g(size(x))
        integer :: st
        call self%evaluate(x, f, g, st)
        if (f > self%last_accepted) self%monotone = .false.
        self%last_accepted = f
    end subroutine

    subroutine saddle_evaluate(self, x, f, g, status)
        class(saddle_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f, g(:)
        integer, intent(out) :: status
        f = x(1)**2 + (x(2)**2 - 1)**2
        g = [2*x(1), 4*x(2)*(x(2)**2 - 1)]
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

    subroutine barrier_evaluate(self, x, f, g, status)
        class(barrier_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f, g(:)
        integer, intent(out) :: status
        f = 0; g = 0
        status = OPT_DOMAIN
        if (x(1) <= 0) then
            self%outside = self%outside + 1
            return
        end if
        f = x(1) - log(x(1)); g = 1 - 1/x(1)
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
    !! trial leaves.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_trust_region, only: trust_region_newton, trust_region_options_t, &
        trust_region_result_t, TR_CONVERGED
    use test_trust_region_problems
    implicit none
    integer :: failures
    failures = 0
    call quadratic_case([1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], 'quadratic')
    call quadratic_case([1.0e-3_dp, 1.0e3_dp, 1.0_dp, 1.0e-3_dp, 1.0e3_dp], 'scaled quadratic')
    call rosenbrock_case()
    call saddle_case()
    call barrier_case()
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
