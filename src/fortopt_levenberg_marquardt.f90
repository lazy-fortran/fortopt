module fortopt_levenberg_marquardt
    !! Levenberg-Marquardt as a trust-region method for min |F(x)|^2/2 on a
    !! residual_problem_t: More, The Levenberg-Marquardt algorithm:
    !! implementation and theory, Lecture Notes in Mathematics 630 (1978),
    !! in the form of Nocedal and Wright, Numerical Optimization (2nd ed.),
    !! section 10.3.
    !!
    !! Each iteration minimises the Gauss-Newton model |F + J p|^2/2 subject
    !! to |D p| <= radius. Its solution p(lambda) = -(J^T J + lambda D^2)^-1 J^T F
    !! has lambda = 0 where the Gauss-Newton step lies inside the region, else
    !! the lambda > 0 with |D p| within (1 +- sigma) radius, from More's
    !! safeguarded Newton iteration on 1/|D p(lambda)| - 1/radius. Every
    !! p(lambda) is the least-squares solution of [J; sqrt(lambda) D] p =
    !! [-F; 0] from the QR factor J = Q R and the QR factor of
    !! [R; sqrt(lambda) D], never from the normal equations. D_jj is the
    !! largest column norm |J e_j| met so far, so the iterates do not change
    !! under a diagonal scaling of x.
    !!
    !! p(lambda) minimises the model on the ball of its own radius, so with
    !! 0 <= eta < 1/4 the hypotheses of Theorem 10.3 of Nocedal and Wright
    !! hold: J^T F -> 0 where the level set of the start is bounded and F is
    !! Lipschitz continuously differentiable around it. Near a zero-residual
    !! solution with J of full rank the steps become Gauss-Newton steps and
    !! converge quadratically.
    !!
    !! The convergence tests are More's: |F| <= residual_tolerance; the
    !! cosine max_j |J e_j . F|/(|J e_j| |F|) <= gradient_tolerance; actual
    !! and predicted relative reductions of |F|^2 both <= reduction_tolerance;
    !! radius <= step_tolerance |D x|. A trial point where the problem reports
    !! OPT_DOMAIN rejects the step and shrinks the radius.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortnum_lapack_qr, only: fortnum_dgeqrf, fortnum_dormqr
    use fortopt_smooth_problem, only: OPT_OK, OPT_DOMAIN
    use fortopt_residual_problem, only: residual_problem_t
    use fortopt_trust_region, only: TR_CONVERGED, TR_MAX_ITERATIONS, TR_STALLED, &
        TR_START_FAILED, TR_EVALUATION_FAILED, TR_INVALID_OPTIONS
    implicit none
    private

    public :: TR_CONVERGED, TR_MAX_ITERATIONS, TR_STALLED, TR_START_FAILED, &
        TR_EVALUATION_FAILED, TR_INVALID_OPTIONS

    !> the convergence test that ended the iteration
    integer, parameter, public :: LM_RESIDUAL = 1, LM_GRADIENT = 2, LM_REDUCTION = 3, &
        LM_STEP = 4

    type, public :: lm_options_t
        integer :: max_iterations = 200
        real(dp) :: residual_tolerance = 0.0_dp
        real(dp) :: gradient_tolerance = 0.0_dp
        real(dp) :: reduction_tolerance = sqrt(epsilon(1.0_dp))
        real(dp) :: step_tolerance = sqrt(epsilon(1.0_dp))
        !> <= 0: |D p| of the first Gauss-Newton step where J has full rank, else |F(x0)|
        real(dp) :: initial_radius = 0.0_dp
        real(dp) :: max_radius = huge(1.0_dp)
        !> accept a step when actual/predicted reduction exceeds eta
        real(dp) :: eta = 1.0e-4_dp
        real(dp) :: sigma = 0.1_dp
        integer :: max_subproblem_iterations = 10
        logical :: verbose = .false.
    end type lm_options_t

    type, public :: lm_result_t
        integer :: status = TR_MAX_ITERATIONS
        !> LM_RESIDUAL, LM_GRADIENT, LM_REDUCTION or LM_STEP when converged
        integer :: reason = 0
        integer :: iterations = 0, evaluations = 0, jacobians = 0, factorizations = 0
        integer :: rejected = 0
        real(dp) :: residual_norm = huge(1.0_dp), initial_residual_norm = huge(1.0_dp)
        !> max_j |J e_j . F|/(|J e_j| |F|) at the last accepted point
        real(dp) :: gradient_cosine = huge(1.0_dp)
        real(dp) :: radius = 0.0_dp, lambda = 0.0_dp
    end type lm_result_t

    public :: levenberg_marquardt

contains

    subroutine levenberg_marquardt(problem, x, options, result)
        class(residual_problem_t), intent(inout) :: problem
        real(dp), intent(inout) :: x(:)
        type(lm_options_t), intent(in) :: options
        type(lm_result_t), intent(out) :: result
        real(dp), allocatable :: f(:), ft(:), a(:, :), fw(:), tau(:), r(:, :), qtf(:)
        real(dp), allocatable :: d(:), cn(:), p(:), xt(:)
        real(dp) :: fnorm, ftnorm, radius, lambda, dpnorm, pred, ared, rho, cosine
        integer :: m, n, mr, st, it, nfac
        logical :: full, reduced

        if (.not. (options%eta >= 0.0_dp .and. options%eta < 0.25_dp .and. &
                   options%sigma > 0.0_dp .and. options%sigma < 1.0_dp .and. &
                   options%max_radius > 0.0_dp .and. options%residual_tolerance >= 0.0_dp .and. &
                   options%gradient_tolerance >= 0.0_dp .and. &
                   options%reduction_tolerance >= 0.0_dp .and. &
                   options%step_tolerance >= 0.0_dp .and. options%max_iterations >= 0 .and. &
                   options%max_subproblem_iterations >= 1)) then
            result%status = TR_INVALID_OPTIONS
            return
        end if
        n = size(x)
        m = problem%residual_count()
        if (n < 1 .or. m < 1) then
            result%status = TR_INVALID_OPTIONS
            return
        end if
        ! fewer residuals than unknowns: J padded with zero rows to a square R
        mr = max(m, n)
        allocate (f(m), ft(m), a(mr, n), fw(mr), tau(n), r(n, n), qtf(n), d(n), cn(n), &
            p(n), xt(n))
        call problem%residual(x, f, st)
        result%evaluations = 1
        if (st /= OPT_OK .or. .not. all(ieee_is_finite(f))) then
            result%status = TR_START_FAILED
            return
        end if
        fnorm = norm2(f)
        result%initial_residual_norm = fnorm
        call linearize()
        if (result%status == TR_EVALUATION_FAILED) return
        d = cn
        where (d <= 0.0_dp) d = 1.0_dp
        radius = options%initial_radius
        lambda = 0.0_dp
        reduced = .false.
        result%status = TR_MAX_ITERATIONS
        do it = 1, options%max_iterations + 1
            result%iterations = it - 1
            result%residual_norm = fnorm; result%gradient_cosine = cosine
            result%radius = radius; result%lambda = lambda
            if (options%verbose) print '(a,i5,es24.15,3es11.3)', 'levenberg-marquardt ', it - 1, &
                fnorm, cosine, radius, lambda
            if (fnorm <= options%residual_tolerance) then
                call converged(LM_RESIDUAL)
                return
            end if
            if (cosine <= options%gradient_tolerance) then
                call converged(LM_GRADIENT)
                return
            end if
            if (reduced) then
                call converged(LM_REDUCTION)
                return
            end if
            if (it > 1 .and. radius <= options%step_tolerance*norm2(d*x)) then
                call converged(LM_STEP)
                return
            end if
            if (it > options%max_iterations) return
            if (radius <= 0.0_dp) then
                call gauss_newton(r, qtf, p, full)
                radius = fnorm
                if (full) radius = norm2(d*p)
                radius = min(radius, options%max_radius)
            end if
            call lm_subproblem(r, qtf, d, radius, options, lambda, p, nfac)
            result%factorizations = result%factorizations + nfac
            dpnorm = norm2(d*p)
            ! (J^T J + lambda D^2) p = -J^T F: the model falls by |J p|^2/2 +
            ! lambda |D p|^2, relative to |F|^2/2 and with |J p| = |R p|
            pred = (norm2(upper_times(r, p))/fnorm)**2 + 2*lambda*(dpnorm/fnorm)**2
            if (.not. pred > 0.0_dp .or. dpnorm <= 10*epsilon(1.0_dp)*norm2(d*x)) then
                result%status = TR_STALLED
                return
            end if
            xt = x + p
            call problem%residual(xt, ft, st)
            result%evaluations = result%evaluations + 1
            if (st == OPT_OK .and. all(ieee_is_finite(ft))) then
                ftnorm = norm2(ft)
                ared = -1.0_dp
                if (0.1_dp*ftnorm < fnorm) ared = 1 - (ftnorm/fnorm)**2
            else if (st == OPT_DOMAIN .or. st == OPT_OK) then
                ared = -1.0_dp
            else
                result%status = TR_EVALUATION_FAILED
                return
            end if
            rho = ared/pred
            if (rho < 0.25_dp) then
                radius = 0.25_dp*dpnorm
            else if (rho >= 0.75_dp .or. lambda == 0.0_dp) then
                radius = min(2*dpnorm, options%max_radius)
            end if
            reduced = abs(ared) <= options%reduction_tolerance .and. &
                pred <= options%reduction_tolerance .and. rho <= 2
            if (rho > options%eta) then
                x = xt; f = ft; fnorm = ftnorm
                call linearize()
                if (result%status == TR_EVALUATION_FAILED) return
                d = max(d, cn)
                call problem%accepted(x)
            else
                result%rejected = result%rejected + 1
            end if
        end do

    contains

        subroutine converged(reason)
            integer, intent(in) :: reason
            result%status = TR_CONVERGED
            result%reason = reason
        end subroutine converged

        subroutine linearize()
            ! J at x, its QR factor, Q^T F and the cosine test
            integer :: j, info
            call problem%jacobian(x, a(1:m, :), st)
            result%jacobians = result%jacobians + 1
            if (st /= OPT_OK .or. .not. all(ieee_is_finite(a(1:m, :)))) then
                result%status = TR_EVALUATION_FAILED
                return
            end if
            a(m + 1:, :) = 0.0_dp
            do j = 1, n
                cn(j) = norm2(a(:, j))
            end do
            fw = 0.0_dp; fw(1:m) = f
            call qr_factor(a, tau, info)
            call qr_apply_transpose(a, tau, fw, info)
            qtf = fw(1:n)
            r = 0.0_dp
            cosine = 0.0_dp
            do j = 1, n
                r(1:j, j) = a(1:j, j)
                ! (J^T F)_j = (R^T Q^T F)_j
                if (cn(j) > 0.0_dp .and. fnorm > 0.0_dp) cosine = max(cosine, &
                    abs(dot_product(r(1:j, j), qtf(1:j)))/(cn(j)*fnorm))
            end do
        end subroutine linearize
    end subroutine levenberg_marquardt

    subroutine lm_subproblem(r, qtf, d, radius, options, lambda, p, nfac)
        !! the step p(lambda) of More (1978), section 5: lambda = 0 where the
        !! Gauss-Newton step lies within (1 + sigma) radius, else Newton on
        !! 1/|D p| - 1/radius, safeguarded in the bracket [lo, hi] of the root
        !! of phi = |D p| - radius. On entry lambda is the last shift, on
        !! exit the shift of p.
        real(dp), intent(in) :: r(:, :), qtf(:), d(:), radius
        type(lm_options_t), intent(in) :: options
        real(dp), intent(inout) :: lambda
        real(dp), intent(out) :: p(:)
        integer, intent(out) :: nfac
        real(dp), allocatable :: s(:, :), y(:)
        real(dp) :: lo, hi, phi, phi_old, dpn, t2, shift
        logical :: full
        integer :: k

        nfac = 0
        allocate (s(size(qtf), size(qtf)), y(size(qtf)))
        call gauss_newton(r, qtf, p, full)
        lo = 0.0_dp
        phi_old = 0.0_dp
        if (full) then
            dpn = norm2(d*p)
            phi = dpn - radius
            if (phi <= options%sigma*radius) then
                lambda = 0.0_dp
                return
            end if
            ! phi is convex and decreasing: its Newton step from 0 is a lower bound
            y = d*(d*p)/dpn
            call solve_upper_transposed(r, y)
            lo = phi/(dpn*sum(y**2))
        end if
        hi = max(norm2(transposed_times(r, qtf)/d)/radius, tiny(1.0_dp))
        shift = lambda
        do k = 1, options%max_subproblem_iterations
            if (.not. (shift > lo .and. shift < hi)) shift = max(1.0e-3_dp*hi, sqrt(lo*hi))
            call shifted_solve(r, qtf, d, shift, p, s)
            lambda = shift
            nfac = nfac + 1
            dpn = norm2(d*p)
            phi = dpn - radius
            if (abs(phi) <= options%sigma*radius) exit
            ! rank-deficient J: the step stays inside and stops growing as lambda falls
            if (lo == 0.0_dp .and. phi <= phi_old .and. phi_old < 0.0_dp) exit
            ! dphi/dlambda = -|D p| |R_lambda^-T D^2 p/|D p||^2
            y = d*(d*p)/dpn
            call solve_upper_transposed(s, y)
            t2 = sum(y**2)
            lo = max(lo, shift + phi/(dpn*t2))
            if (phi < 0.0_dp) hi = min(hi, shift)
            shift = shift + (phi/radius)/t2
            phi_old = phi
        end do
    end subroutine lm_subproblem

    subroutine gauss_newton(r, qtf, p, full)
        !! R p = -Q^T F where R has full rank to roundoff
        real(dp), intent(in) :: r(:, :), qtf(:)
        real(dp), intent(out) :: p(:)
        logical, intent(out) :: full
        real(dp) :: rmax
        integer :: j, n
        n = size(qtf)
        rmax = 0.0_dp
        do j = 1, n
            rmax = max(rmax, abs(r(j, j)))
        end do
        full = rmax > 0.0_dp
        do j = 1, n
            full = full .and. abs(r(j, j)) > n*epsilon(1.0_dp)*rmax
        end do
        p = 0.0_dp
        if (.not. full) return
        p = -qtf
        call solve_upper(r, p)
    end subroutine gauss_newton

    subroutine shifted_solve(r, qtf, d, lambda, p, s)
        !! least squares [R; sqrt(lambda) D] p = [-Q^T F; 0]; s = R_lambda, the
        !! triangular factor of the stacked matrix
        real(dp), intent(in) :: r(:, :), qtf(:), d(:), lambda
        real(dp), intent(out) :: p(:), s(:, :)
        real(dp), allocatable :: a(:, :), b(:), tau(:)
        integer :: j, n, info
        n = size(qtf)
        allocate (a(2*n, n), b(2*n), tau(n))
        a = 0.0_dp
        a(1:n, :) = r
        do j = 1, n
            a(n + j, j) = sqrt(lambda)*d(j)
        end do
        b = 0.0_dp; b(1:n) = qtf
        call qr_factor(a, tau, info)
        call qr_apply_transpose(a, tau, b, info)
        s = 0.0_dp
        do j = 1, n
            s(1:j, j) = a(1:j, j)
        end do
        p = -b(1:n)
        call solve_upper(s, p)
    end subroutine shifted_solve

    subroutine qr_factor(a, tau, info)
        real(dp), intent(inout) :: a(:, :)
        real(dp), intent(out) :: tau(:)
        integer, intent(out) :: info
        real(dp), allocatable :: work(:)
        real(dp) :: query(1)
        call fortnum_dgeqrf(size(a, 1), size(a, 2), a, size(a, 1), tau, query, -1, info)
        allocate (work(int(query(1))))
        call fortnum_dgeqrf(size(a, 1), size(a, 2), a, size(a, 1), tau, work, size(work), info)
    end subroutine qr_factor

    subroutine qr_apply_transpose(a, tau, b, info)
        !! b <- Q^T b with Q from qr_factor
        real(dp), intent(in) :: a(:, :), tau(:)
        real(dp), intent(inout) :: b(:)
        integer, intent(out) :: info
        real(dp), allocatable :: work(:)
        real(dp) :: query(1)
        integer :: m
        m = size(a, 1)
        call fortnum_dormqr('L', 'T', m, 1, size(a, 2), a, m, tau, b, m, query, -1, info)
        allocate (work(int(query(1))))
        call fortnum_dormqr('L', 'T', m, 1, size(a, 2), a, m, tau, b, m, work, size(work), &
            info)
    end subroutine qr_apply_transpose

    pure subroutine solve_upper(s, v)
        !! v <- S^-1 v, S upper triangular
        real(dp), intent(in) :: s(:, :)
        real(dp), intent(inout) :: v(:)
        integer :: j
        do j = size(v), 1, -1
            v(j) = v(j)/s(j, j)
            v(1:j - 1) = v(1:j - 1) - v(j)*s(1:j - 1, j)
        end do
    end subroutine solve_upper

    pure subroutine solve_upper_transposed(s, v)
        !! v <- S^-T v, S upper triangular
        real(dp), intent(in) :: s(:, :)
        real(dp), intent(inout) :: v(:)
        integer :: j
        do j = 1, size(v)
            v(j) = (v(j) - dot_product(s(1:j - 1, j), v(1:j - 1)))/s(j, j)
        end do
    end subroutine solve_upper_transposed

    pure function upper_times(s, v) result(w)
        real(dp), intent(in) :: s(:, :), v(:)
        real(dp) :: w(size(v))
        integer :: j
        w = 0.0_dp
        do j = 1, size(v)
            w(1:j) = w(1:j) + v(j)*s(1:j, j)
        end do
    end function upper_times

    pure function transposed_times(s, v) result(w)
        !! S^T v, S upper triangular
        real(dp), intent(in) :: s(:, :), v(:)
        real(dp) :: w(size(v))
        integer :: j
        do j = 1, size(v)
            w(j) = dot_product(s(1:j, j), v(1:j))
        end do
    end function transposed_times
end module fortopt_levenberg_marquardt
