module fortopt_equality_trust_region
    !! Trust-region SQP for min f(x) subject to c(x) = 0 (Byrd and Omojokun, in
    !! Nocedal and Wright, Numerical Optimization, 2nd ed., section 18.5) in
    !! the norm |p|_D of the problem's scaling.
    !!
    !! Each step p = v + w: the normal step v towards A v = -c within 0.8 of
    !! the radius (the least-norm step, shortened), and the tangential step w
    !! with A w = 0 from the More-Sorensen iteration on the shift sigma of
    !! K = W + sigma D, W the Hessian of the Lagrangian at the least-squares
    !! multipliers. The null-space solve uses only the problem's factor and
    !! solve of K and the dense m x m Schur complement A K^-1 A^T, so banded
    !! or sparse storage stays with the application. Every tangential step
    !! lowers the model at least as much as the projected Cauchy point. The
    !! merit is the augmented Lagrangian f + mu_k . c + nu |c|^2/2 at the
    !! current multipliers (Nocedal and Wright 18.62), smooth, so that Newton
    !! steps keep a ratio near one without the Maratos effect of an l1 or l2
    !! penalty, and nu is raised so that each step predicts a decrease. A
    !! rejected step is retried once with a second-order correction.
    !!
    !! When the problem provides a retraction onto c = 0, the method is the
    !! Riemannian trust region of Absil, Baker and Gallivan (2007): the start
    !! is retracted, every step is tangential, the trial point is retracted,
    !! and the ratio compares the change of f with the model of the
    !! Lagrangian, without normal step, penalty or correction.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortopt_smooth_problem, only: OPT_OK, OPT_DOMAIN, OPT_NOT_PROVIDED
    use fortopt_constrained_problem, only: constrained_problem_t
    use fortopt_trust_region, only: TR_CONVERGED, TR_MAX_ITERATIONS, TR_STALLED, &
        TR_START_FAILED, TR_EVALUATION_FAILED, TR_NOT_PROVIDED, TR_INVALID_OPTIONS
    implicit none
    private

    type, public :: equality_trust_region_options_t
        !> converged at |grad f + A^T mu| <= max(gradient_tolerance,
        !> relative_tolerance |grad f(x0)|) and |c| <= constraint_tolerance
        real(dp) :: gradient_tolerance = 0.0_dp
        real(dp) :: relative_tolerance = 1.0e-8_dp
        real(dp) :: constraint_tolerance = 1.0e-10_dp
        integer :: max_iterations = 200
        real(dp) :: initial_radius = 0.0_dp
        real(dp) :: max_radius = huge(1.0_dp)
        real(dp) :: eta = 1.0e-4_dp
        !> |p|_D within (1 +- kappa) of the tangential radius ends the subproblem
        real(dp) :: kappa = 0.1_dp
        !> fraction of the radius for the normal step
        real(dp) :: zeta = 0.8_dp
        integer :: max_subproblem_iterations = 30
        logical :: verbose = .false.
    end type equality_trust_region_options_t

    type, public :: equality_trust_region_result_t
        integer :: status = TR_MAX_ITERATIONS
        integer :: iterations = 0, evaluations = 0, gradients = 0, hessians = 0
        integer :: factorizations = 0, rejected = 0, corrections = 0
        !> accepted points at which the problem replaced f (rebase)
        integer :: rebases = 0
        real(dp) :: f = huge(1.0_dp), gradient_norm = huge(1.0_dp)
        real(dp) :: constraint_norm = huge(1.0_dp), penalty = 0.0_dp, radius = 0.0_dp
        real(dp), allocatable :: multipliers(:)
    end type equality_trust_region_result_t

    public :: equality_trust_region

contains

    subroutine equality_trust_region(problem, x, options, result)
        class(constrained_problem_t), intent(inout) :: problem
        real(dp), intent(inout) :: x(:)
        type(equality_trust_region_options_t), intent(in) :: options
        type(equality_trust_region_result_t), intent(out) :: result
        real(dp), allocatable :: g(:), gt(:), c(:), ct(:), a(:, :), at(:, :), d(:), mu(:)
        real(dp), allocatable :: v(:), w(:), p(:), xt(:), wp(:), r(:)
        real(dp) :: f, ft, target, radius, rt, nu, pred, ared, rho, q, dc, pd, vd, aug, aug0
        logical :: model, boundary, manifold, positive, changed
        integer :: n, m, st, it, nfac, info, k

        if (.not. (options%eta >= 0.0_dp .and. options%eta < 0.25_dp .and. &
                   options%kappa > 0.0_dp .and. options%kappa < 3.0_dp .and. &
                   options%zeta > 0.0_dp .and. options%zeta < 1.0_dp .and. &
                   options%max_radius > 0.0_dp)) then
            result%status = TR_INVALID_OPTIONS
            return
        end if
        n = size(x); m = problem%constraint_count()
        allocate (g(n), gt(n), c(m), ct(m), a(m, n), d(n), mu(m), v(n), w(n), p(n), xt(n))
        allocate (wp(n), r(n), at(m, n))
        ! a retraction, if the problem has one, puts the start on c = 0
        xt = x
        call problem%retract(xt, st)
        manifold = st == OPT_OK
        if (manifold) x = xt
        call problem%evaluate(x, f, st, g)
        result%evaluations = 1; result%gradients = 1
        if (st == OPT_OK) call problem%constraints(x, c, st)
        if (st /= OPT_OK .or. .not. ieee_is_finite(f)) then
            result%status = TR_START_FAILED
            return
        end if
        radius = options%initial_radius
        nu = 0
        model = .false.
        result%status = TR_MAX_ITERATIONS
        do it = 1, options%max_iterations + 1
            result%iterations = it - 1
            if (.not. model) then
                call problem%constraint_jacobian(x, a, st)
                if (st /= OPT_OK) then
                    result%status = TR_EVALUATION_FAILED
                    return
                end if
                call problem%hessian(x, st)
                result%hessians = result%hessians + 1
                if (st /= OPT_OK) then
                    result%status = merge(TR_NOT_PROVIDED, TR_EVALUATION_FAILED, &
                        st == OPT_NOT_PROVIDED)
                    return
                end if
                call problem%scaling(d)
                mu = -normal_solve(a, d, matmul(a, g/d))
                ! the step needs W positive definite on the null space of A only:
                ! where W itself is not, rho A^T A is raised first (it leaves the
                ! null space alone), the shift of the subproblem only after that
                aug = 0
                aug0 = maxval(d)/max(maxval(sum(a**2, dim=2)), tiny(1.0_dp))
                do k = 0, 6
                    call problem%constraint_curvature(mu, aug, st)
                    if (st == OPT_NOT_PROVIDED .and. aug > 0.0_dp) then
                        call problem%constraint_curvature(mu, 0.0_dp, st)
                        aug = 0
                        exit
                    end if
                    if (st /= OPT_OK) then
                        result%status = TR_EVALUATION_FAILED
                        return
                    end if
                    call problem%factor(0.0_dp, positive, st)
                    result%factorizations = result%factorizations + 1
                    if (st /= OPT_OK .or. positive) exit
                    aug = merge(aug0, 10*aug, aug == 0.0_dp)
                end do
                ! W negative on the null space itself: no rho makes W + rho A^T A
                ! positive definite, but the last rho tried stays. Then W + sigma D
                ! + rho A^T A turns positive definite where W + sigma D does on the
                ! null space, up to O(1/rho), so the shift of the tangential
                ! subproblem is not held above that threshold by curvature off the
                ! null space, which the tangential step never sees
                if (k > 6) then
                    aug = aug/10
                    call problem%constraint_curvature(mu, aug, st)
                end if
                model = .true.
                if (it == 1) then
                    target = max(options%gradient_tolerance, &
                        options%relative_tolerance*norm2(g + matmul(transpose(a), mu)))
                    nu = 1.0_dp
                    if (radius <= 0.0_dp) radius = min(max(sqrt(sum(g**2/d)), &
                        dnorm(least_norm(a, d, c), d)), options%max_radius)
                end if
            end if
            result%f = f; result%radius = radius; result%penalty = nu
            result%gradient_norm = norm2(g + matmul(transpose(a), mu))
            result%constraint_norm = norm2(c)
            result%multipliers = mu
            if (options%verbose) print '(a,i5,es24.15,3es11.3)', 'equality trust region ', &
                it - 1, f, result%gradient_norm, result%constraint_norm, radius
            if (result%gradient_norm <= target .and. &
                result%constraint_norm <= options%constraint_tolerance) then
                result%status = TR_CONVERGED
                return
            end if
            if (it > options%max_iterations) return
            ! normal step: the least-norm solution of A v = -c, shortened;
            ! none once c is within its tolerance, where it would only chase
            ! roundoff and inflate the penalty
            v = 0
            if (.not. manifold .and. norm2(c) > options%constraint_tolerance) &
                v = least_norm(a, d, c)
            vd = dnorm(v, d)
            if (vd > options%zeta*radius) v = v*(options%zeta*radius/vd)
            vd = dnorm(v, d)
            ! tangential step on the null space of A
            call problem%apply(v, wp)
            r = g + wp
            rt = sqrt(max(radius**2 - vd**2, 0.0_dp))
            call tangential(problem, a, d, r, rt, options, w, boundary, nfac, info)
            result%factorizations = result%factorizations + nfac
            if (info /= TR_CONVERGED) then
                result%status = info
                return
            end if
            p = v + w
            call problem%apply(p, wp)
            ! model of the merit: q of the Lagrangian minus mu . A v, plus the
            ! decrease of nu |c|^2/2 under the linearised constraints
            ! (g + A^T mu).p equals g.p + mu.A v for A w = 0, and is small near
            ! the solution where g itself is mostly normal to the constraints
            ! rho A^T A is no part of the Lagrangian: its share of p.W p is taken out
            q = dot_product(g + matmul(transpose(a), mu), p) + 0.5_dp*dot_product(p, wp) &
                - 0.5_dp*aug*sum(matmul(a, p)**2)
            dc = 0.5_dp*(sum(c**2) - sum((c + matmul(a, v))**2))
            if (dc > 0.0_dp .and. norm2(c) > options%constraint_tolerance .and. .not. manifold) &
                nu = max(nu, q/(0.7_dp*dc) + 1.0e-8_dp)
            pred = -q + nu*dc
            pd = dnorm(p, d)
            if (.not. pred > 0.0_dp .or. pd <= 10*epsilon(1.0_dp)*dnorm(x, d)) then
                result%status = TR_STALLED
                return
            end if
            xt = x + p
            rho = -1.0_dp
            if (manifold) then
                call problem%retract(xt, st)
                if (st == OPT_OK) call trial(xt, rho)
            else
                call trial(xt, rho)
            end if
            if (result%status == TR_EVALUATION_FAILED) return
            if (.not. manifold .and. .not. rho > options%eta .and. &
                norm2(c) <= 1.0e-2_dp*max(1.0_dp, norm2(x))) then
                ! second-order correction: the least-norm step back to c = 0
                ! at the trial point
                call problem%constraints(xt, ct, st)
                if (st == OPT_OK) then
                    xt = xt + least_norm(a, d, ct)
                    call trial(xt, rho)
                    if (result%status == TR_EVALUATION_FAILED) return
                    result%corrections = result%corrections + 1
                end if
            end if
            if (rho < 0.25_dp) then
                radius = 0.25_dp*pd
            else if (rho > 0.75_dp .and. boundary) then
                radius = min(2*radius, options%max_radius)
            end if
            if (rho > options%eta) then
                call problem%evaluate(xt, ft, st, gt)
                result%evaluations = result%evaluations + 1
                result%gradients = result%gradients + 1
                if (st /= OPT_OK) then
                    result%status = TR_EVALUATION_FAILED
                    return
                end if
                x = xt; f = ft; g = gt; c = ct
                model = .false.
                call problem%accepted(x)
                call problem%rebase(x, changed)
                if (changed) then
                    result%rebases = result%rebases + 1
                    call problem%evaluate(x, f, st, g)
                    result%evaluations = result%evaluations + 1
                    result%gradients = result%gradients + 1
                    if (st /= OPT_OK .or. .not. ieee_is_finite(f)) then
                        result%status = TR_EVALUATION_FAILED
                        return
                    end if
                end if
            else
                result%rejected = result%rejected + 1
                if (radius <= 10*epsilon(1.0_dp)*max(dnorm(x, d), tiny(1.0_dp))) then
                    result%status = TR_STALLED
                    return
                end if
            end if
        end do
    contains
        subroutine trial(xx, ratio)
            ! merit ratio at xx; inside the roundoff band of f, the change of
            ! the Lagrangian f + mu . c at fixed mu by the trapezoidal rule:
            ! near a constrained solution its multiplier term cancels the
            ! change of f, so the difference of the values is roundoff
            real(dp), intent(in) :: xx(:)
            real(dp), intent(out) :: ratio
            real(dp) :: dl
            ratio = -1.0_dp
            call problem%evaluate(xx, ft, st)
            result%evaluations = result%evaluations + 1
            if (st == OPT_DOMAIN) return
            if (st /= OPT_OK) then
                result%status = TR_EVALUATION_FAILED
                return
            end if
            call problem%constraints(xx, ct, st)
            if (st /= OPT_OK .or. .not. ieee_is_finite(ft)) return
            ! on c = 0 (manifold) f equals the Lagrangian
            dl = f - ft
            if (.not. manifold) dl = dl + dot_product(mu, c - ct)
            if (abs(dl) <= 100*epsilon(1.0_dp)*max(abs(f), abs(ft))) then
                call problem%evaluate(xx, ft, st, gt)
                result%evaluations = result%evaluations + 1
                result%gradients = result%gradients + 1
                if (st /= OPT_OK) return
                call problem%constraint_jacobian(xx, at, st)
                if (st /= OPT_OK) return
                dl = -0.5_dp*dot_product(g + matmul(transpose(a), mu) + gt &
                    + matmul(transpose(at), mu), xx - x)
            end if
            ared = dl
            if (.not. manifold) ared = dl + 0.5_dp*nu*(sum(c**2) - sum(ct**2))
            ratio = ared/pred
        end subroutine trial
    end subroutine equality_trust_region

    subroutine tangential(problem, a, d, r, radius, options, w, boundary, nfac, info)
        !! min r.w + w.W w/2 subject to A w = 0, |w|_D <= radius: More-Sorensen
        !! on sigma with the null-space solve of K = W + sigma D, then the
        !! projected Cauchy point as a lower bound of the decrease
        class(constrained_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: a(:, :), d(:), r(:), radius
        type(equality_trust_region_options_t), intent(in) :: options
        real(dp), intent(out) :: w(:)
        logical, intent(out) :: boundary
        integer, intent(out) :: nfac, info
        real(dp), allocatable :: y(:, :), s(:, :), z(:), best(:), wd(:), pc(:), bv(:), rt(:)
        real(dp) :: lam, lo, hi, wn, q2, mw, mc, t, tmax, curv, gdg
        logical :: positive, have
        integer :: k, st, m, j
        m = size(a, 1)
        nfac = 0; info = TR_CONVERGED; boundary = .false.; have = .false.
        allocate (y(size(r), m), s(m, m), z(size(r)), best(size(r)), wd(size(r)))
        allocate (pc(size(r)), bv(size(r)))
        w = 0; wn = huge(1.0_dp)
        lo = 0; hi = huge(1.0_dp); lam = 0
        ! r and r - A^T z give the same step on A w = 0; the projected r_t
        ! keeps the model's products free of r's (large) normal part
        rt = r - matmul(transpose(a), normal_solve(a, d, matmul(a, r/d)))
        pc = -rt/d
        gdg = dot_product(rt, rt/d)
        if (radius > 0.0_dp .and. gdg > 0.0_dp) then
            do k = 1, options%max_subproblem_iterations
                call problem%factor(lam, positive, st)
                nfac = nfac + 1
                if (st == OPT_NOT_PROVIDED) then
                    info = TR_NOT_PROVIDED
                    return
                end if
                if (positive) call schur(positive)
                if (.not. positive) then
                    lo = max(lo, lam)
                    lam = next_shift(lo, hi, max(2*lam, sqrt(gdg)/radius))
                    cycle
                end if
                w = -csolve(rt)
                wn = dnorm(w, d)
                if (wn <= radius) then
                    best = w; have = .true.
                end if
                if (lam == 0.0_dp .and. wn <= radius) exit
                if (abs(wn - radius) <= options%kappa*radius) then
                    boundary = .true.
                    exit
                end if
                if (wn < radius) then
                    hi = lam
                    if (hi - lo <= 1.0e-8_dp*hi) exit
                else
                    lo = lam
                end if
                wd = csolve(d*w)
                q2 = dot_product(d*w, wd)
                lam = next_shift(lo, hi, lam + (wn**2/q2)*(wn - radius)/radius)
            end do
            if (.not. boundary .and. wn > radius) then
                if (have) then
                    w = best
                else
                    w = w*(radius/wn)
                    boundary = .true.
                end if
            end if
            ! hard case: the shift stopped at the threshold where W + sigma D
            ! turns positive definite on the null space while the step stays
            ! inside; the direction of the smallest eigenvalue there takes it
            ! to the boundary (Nocedal and Wright section 4.3)
            if (.not. boundary .and. lam > 0.0_dp .and. wn < radius .and. hi < huge(1.0_dp)) then
                call hard_case()
                if (info /= TR_CONVERGED) return
            end if
        end if
        ! projected Cauchy point
        call problem%apply(w, bv)
        mw = dot_product(rt, w) + 0.5_dp*dot_product(w, bv)
        if (gdg > 0.0_dp .and. radius > 0.0_dp) then
            call problem%apply(pc, bv)
            curv = dot_product(pc, bv)
            tmax = radius/sqrt(gdg)
            t = tmax
            if (curv > 0.0_dp) t = min(tmax, gdg/curv)
            mc = -t*gdg + 0.5_dp*t**2*curv
            if (.not. mw <= mc) then
                w = t*pc
                boundary = t == tmax
            end if
        end if
    contains
        subroutine hard_case()
            ! inverse iteration with the null-space solve at sigma = hi
            real(dp) :: b, cc, tau(2), mt(2)
            integer :: jj
            call problem%factor(hi, positive, st)
            nfac = nfac + 1
            if (positive) call schur(positive)
            if (.not. positive) return
            w = -csolve(rt)
            do jj = 1, size(z)
                z(jj) = 1.0_dp + 0.1_dp*mod(jj, 7)
            end do
            z = csolve(d*z)
            do jj = 1, 5
                z = z/dnorm(z, d)
                z = csolve(d*z)
            end do
            z = z/dnorm(z, d)
            b = 2*dot_product(d*w, z); cc = dnorm(w, d)**2 - radius**2
            tau(1) = (-b + sqrt(max(b**2 - 4*cc, 0.0_dp)))/2
            tau(2) = (-b - sqrt(max(b**2 - 4*cc, 0.0_dp)))/2
            do jj = 1, 2
                wd = w + tau(jj)*z
                call problem%apply(wd, bv)
                mt(jj) = dot_product(rt, wd) + 0.5_dp*dot_product(wd, bv)
            end do
            jj = merge(1, 2, mt(1) <= mt(2))
            w = w + tau(jj)*z
            wn = dnorm(w, d)
            boundary = .true.
        end subroutine hard_case

        subroutine schur(ok)
            ! Y = K^-1 A^T and the Cholesky factor of S = A Y
            logical, intent(out) :: ok
            integer :: i, jj
            do j = 1, m
                y(:, j) = a(j, :)
                call problem%solve(y(:, j), st)
            end do
            s = matmul(a, y)
            ok = .true.
            do jj = 1, m
                s(jj, jj) = s(jj, jj) - dot_product(s(jj, 1:jj - 1), s(jj, 1:jj - 1))
                if (.not. s(jj, jj) > 0.0_dp) then
                    ok = .false.
                    return
                end if
                s(jj, jj) = sqrt(s(jj, jj))
                do i = jj + 1, m
                    s(i, jj) = (s(i, jj) - dot_product(s(i, 1:jj - 1), s(jj, 1:jj - 1)))/s(jj, jj)
                end do
            end do
        end subroutine schur

        function csolve(b) result(zz)
            ! [K A^T; A 0] [zz; nu] = [b; 0]
            real(dp), intent(in) :: b(:)
            real(dp) :: zz(size(b)), nu_(m)
            integer :: i
            zz = b
            call problem%solve(zz, st)
            nu_ = matmul(a, zz)
            do i = 1, m
                nu_(i) = (nu_(i) - dot_product(s(i, 1:i - 1), nu_(1:i - 1)))/s(i, i)
            end do
            do i = m, 1, -1
                nu_(i) = (nu_(i) - dot_product(s(i + 1:m, i), nu_(i + 1:m)))/s(i, i)
            end do
            zz = zz - matmul(y, nu_)
        end function csolve
    end subroutine tangential

    function normal_solve(a, d, b) result(x)
        !! (A D^-1 A^T)^-1 b. The elimination takes a ridge of 1e-14 of the largest
        !! diagonal for dependent rows, whose error in x is that times the
        !! condition number. One refinement step removes it.
        real(dp), intent(in) :: a(:, :), d(:), b(:)
        real(dp) :: x(size(b)), s(size(b), size(b)), l(size(b), size(b)), f
        integer :: i, j, m
        m = size(b)
        do j = 1, m
            do i = 1, m
                s(i, j) = sum(a(i, :)*a(j, :)/d)
            end do
        end do
        l = 0
        f = 1.0e-14_dp*maxval([(s(i, i), i=1, m)])
        do i = 1, m
            s(i, i) = s(i, i) + f
        end do
        do j = 1, m
            do i = j + 1, m
                l(i, j) = s(i, j)/s(j, j); s(i, j:) = s(i, j:) - l(i, j)*s(j, j:)
            end do
        end do
        x = solve(b)
        x = x + solve(b - matmul(a, matmul(transpose(a), x)/d))
    contains
        function solve(rhs) result(y)
            real(dp), intent(in) :: rhs(:)
            real(dp) :: y(size(rhs))
            integer :: k
            do k = 1, m
                y(k) = rhs(k) - dot_product(l(k, :k - 1), y(:k - 1))
            end do
            do k = m, 1, -1
                y(k) = (y(k) - dot_product(s(k, k + 1:), y(k + 1:)))/s(k, k)
            end do
        end function solve
    end function normal_solve

    function least_norm(a, d, c) result(v)
        !! v = -D^-1 A^T (A D^-1 A^T)^-1 c: the solution of A v = -c of least |v|_D
        real(dp), intent(in) :: a(:, :), d(:), c(:)
        real(dp) :: v(size(a, 2))
        v = -matmul(transpose(a), normal_solve(a, d, c))/d
    end function least_norm

    pure real(dp) function next_shift(lo, hi, proposal) result(lam)
        real(dp), intent(in) :: lo, hi, proposal
        if (proposal > lo .and. proposal < hi) then
            lam = proposal
        else if (hi < huge(1.0_dp)) then
            lam = max(sqrt(max(lo, tiny(1.0_dp))*hi), lo + 1.0e-3_dp*(hi - lo))
        else
            lam = max(2*lo, proposal, tiny(1.0_dp))
        end if
    end function next_shift

    pure real(dp) function dnorm(v, d)
        real(dp), intent(in) :: v(:), d(:)
        dnorm = sqrt(sum(d*v**2))
    end function dnorm
end module fortopt_equality_trust_region
