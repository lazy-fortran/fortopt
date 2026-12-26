module fortopt_trust_region
    !! Trust-region Newton for a smooth_problem_t: Nocedal and Wright,
    !! Numerical Optimization (2nd ed.), Algorithm 4.1 with one of two
    !! subproblem solvers.
    !!
    !! - TR_SUBPROBLEM_EXACT: the nearly exact subproblem of Algorithm 4.3
    !!   (More and Sorensen 1983) in the norm |p|_D = sqrt(p.D p) of the
    !!   problem's scaling. It needs factor and solve. Every step lowers the
    !!   model at least as much as the Cauchy point, so with a bounded model
    !!   Hessian |grad f| -> 0 from any start in a bounded level set
    !!   (Theorems 4.5 and 4.6). With the exact Hessian, the hard case
    !!   handled by an approximate eigenvector, limit points satisfy the
    !!   second-order conditions (Theorem 4.8) and the local rate is
    !!   quadratic (Theorem 4.9).
    !! - TR_SUBPROBLEM_CG: Steihaug's truncated conjugate gradients
    !!   (Algorithm 7.2) with the forcing min(cg_forcing, sqrt|grad f|). It
    !!   needs only apply. The preconditioner M and the trust-region norm
    !!   |p|_M = sqrt(p.M p) are B + sigma D from factor and solve, with the
    !!   smallest tried shift sigma in 0, sigma_1, 4 sigma_1, ... that makes
    !!   it positive definite, else D. The first CG iterate is the Cauchy
    !!   point in that norm, so Theorems 4.5 and 4.6 hold as well, and with
    !!   the exact Hessian the local rate is superlinear (Theorem 7.2).
    !!
    !! Trial points are evaluated without the gradient; it is asked for at
    !! accepted points and where the change of f lies in its roundoff band.
    !! A point where the problem reports OPT_DOMAIN rejects the step and
    !! shrinks the radius.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortopt_smooth_problem, only: smooth_problem_t, OPT_OK, OPT_DOMAIN, &
        OPT_NOT_PROVIDED
    implicit none
    private

    integer, parameter, public :: TR_CONVERGED = 0
    integer, parameter, public :: TR_MAX_ITERATIONS = 1
    !> the radius fell to roundoff of x or the model predicts no decrease
    integer, parameter, public :: TR_STALLED = 2
    !> f is undefined at the start
    integer, parameter, public :: TR_START_FAILED = 3
    integer, parameter, public :: TR_EVALUATION_FAILED = 4
    !> the subproblem needs a hook the problem does not provide
    integer, parameter, public :: TR_NOT_PROVIDED = 5
    !> options outside the convergence theory (fortopt-proofs): 0 <= eta <
    !> 1/4, 0 < kappa < 3, positive max_radius, nonnegative tolerances
    integer, parameter, public :: TR_INVALID_OPTIONS = 6

    integer, parameter, public :: TR_SUBPROBLEM_EXACT = 0
    integer, parameter, public :: TR_SUBPROBLEM_CG = 1

    type, public :: trust_region_options_t
        !> converged at |grad f| <= max(gradient_tolerance, relative_tolerance |grad f(x0)|)
        real(dp) :: gradient_tolerance = 0.0_dp
        real(dp) :: relative_tolerance = 1.0e-8_dp
        !> > 0: and where the step inside the region is |p|_D <= step_tolerance |x|_D. Along
        !> a direction of small curvature a small gradient leaves a large error of x
        real(dp) :: step_tolerance = 0.0_dp
        integer :: max_iterations = 200
        !> <= 0: the first Newton step where B is positive definite, else |grad f|_(D^-1);
        !> with TR_SUBPROBLEM_CG |M^-1 grad f|_M
        real(dp) :: initial_radius = 0.0_dp
        real(dp) :: max_radius = huge(1.0_dp)
        !> accept a step when actual/predicted decrease exceeds eta
        real(dp) :: eta = 1.0e-4_dp
        integer :: subproblem = TR_SUBPROBLEM_EXACT
        !> exact subproblem: |p|_D within (1 +- kappa) radius ends the iteration
        real(dp) :: kappa = 0.1_dp
        !> exact subproblem iterations; CG: shifts tried for the preconditioner
        integer :: max_subproblem_iterations = 30
        !> CG iterations per subproblem, <= 0: the dimension of x
        integer :: max_cg_iterations = 0
        !> CG stops at |r|_(M^-1) <= min(cg_forcing, sqrt|grad f|) |grad f|_(M^-1)
        real(dp) :: cg_forcing = 0.5_dp
        logical :: verbose = .false.
    end type trust_region_options_t

    type, public :: trust_region_result_t
        integer :: status = TR_MAX_ITERATIONS
        integer :: iterations = 0, evaluations = 0, gradients = 0, hessians = 0
        integer :: factorizations = 0, cg_iterations = 0
        integer :: rejected = 0, hard_cases = 0
        !> accepted points at which the problem replaced f (rebase)
        integer :: rebases = 0
        real(dp) :: f = huge(1.0_dp), gradient_norm = huge(1.0_dp)
        real(dp) :: initial_gradient_norm = huge(1.0_dp), radius = 0.0_dp
    end type trust_region_result_t

    public :: trust_region_newton

contains

    subroutine trust_region_newton(problem, x, options, result)
        class(smooth_problem_t), intent(inout) :: problem
        real(dp), intent(inout) :: x(:)
        type(trust_region_options_t), intent(in) :: options
        type(trust_region_result_t), intent(out) :: result
        real(dp), allocatable :: g(:), gt(:), p(:), xt(:), d(:)
        real(dp) :: f, ft, target, radius, pred, ared, rho, pnorm, pd
        logical :: boundary, model, positive, hard, have_m, have_gt, changed, small_gradient
        integer :: n, st, it, nfac, ncg, info

        if (.not. (options%eta >= 0.0_dp .and. options%eta < 0.25_dp .and. &
                   options%kappa > 0.0_dp .and. options%kappa < 3.0_dp .and. &
                   options%max_radius > 0.0_dp .and. options%gradient_tolerance >= 0.0_dp .and. &
                   options%relative_tolerance >= 0.0_dp .and. &
                   options%step_tolerance >= 0.0_dp)) then
            result%status = TR_INVALID_OPTIONS
            return
        end if
        n = size(x)
        allocate (g(n), gt(n), p(n), xt(n), d(n))
        call problem%evaluate(x, f, st, g)
        result%evaluations = 1
        result%gradients = 1
        if (st /= OPT_OK .or. .not. ieee_is_finite(f)) then
            result%status = TR_START_FAILED
            return
        end if
        result%initial_gradient_norm = norm2(g)
        target = max(options%gradient_tolerance, &
            options%relative_tolerance*result%initial_gradient_norm)
        radius = options%initial_radius
        model = .false.
        have_m = .false.
        result%status = TR_MAX_ITERATIONS
        do it = 1, options%max_iterations + 1
            result%iterations = it - 1
            result%f = f; result%gradient_norm = norm2(g); result%radius = radius
            if (options%verbose) print '(a,i5,es24.15,2es11.3)', 'trust region ', it - 1, f, &
                result%gradient_norm, radius
            small_gradient = result%gradient_norm <= target
            if (small_gradient .and. (options%step_tolerance <= 0.0_dp .or. &
                result%gradient_norm <= 0.0_dp)) then
                result%status = TR_CONVERGED
                return
            end if
            if (it > options%max_iterations) return
            if (.not. model) then
                call problem%hessian(x, st)
                result%hessians = result%hessians + 1
                if (st /= OPT_OK) then
                    result%status = TR_EVALUATION_FAILED
                    return
                end if
                call problem%scaling(d)
                model = .true.
                if (options%subproblem == TR_SUBPROBLEM_CG) then
                    call cg_preconditioner(problem, g, d, radius, options, have_m, &
                        nfac, info)
                    result%factorizations = result%factorizations + nfac
                    if (info /= TR_CONVERGED) then
                        result%status = info
                        return
                    end if
                    if (radius <= 0.0_dp) then
                        p = g
                        call precondition(problem, have_m, d, p, info)
                        if (info /= TR_CONVERGED) then
                            result%status = info
                            return
                        end if
                        radius = min(sqrt(dot_product(g, p)), options%max_radius)
                    end if
                else if (radius <= 0.0_dp) then
                    ! the Newton step where it exists, else the scaled gradient
                    call problem%factor(0.0_dp, positive, st)
                    result%factorizations = result%factorizations + 1
                    if (st == OPT_OK .and. positive) then
                        p = -g
                        call problem%solve(p, st)
                        radius = min(dnorm(p, d), options%max_radius)
                    else
                        radius = min(sqrt(sum(g**2/d)), options%max_radius)
                    end if
                    if (st /= OPT_OK) then
                        result%status = hook_failure(st)
                        return
                    end if
                end if
            end if
            if (options%subproblem == TR_SUBPROBLEM_CG) then
                call cg_subproblem(problem, g, d, radius, options, have_m, p, pred, &
                    pnorm, boundary, ncg, info)
                result%cg_iterations = result%cg_iterations + ncg
            else
                call subproblem(problem, g, d, radius, options, p, pred, boundary, hard, &
                    nfac, info)
                result%factorizations = result%factorizations + nfac
                if (hard) result%hard_cases = result%hard_cases + 1
                pnorm = dnorm(p, d)
            end if
            if (info /= TR_CONVERGED) then
                result%status = info
                return
            end if
            pd = dnorm(p, d)
            if (small_gradient .and. .not. boundary .and. &
                pd <= options%step_tolerance*dnorm(x, d)) then
                result%status = TR_CONVERGED
                return
            end if
            ! no model decrease, or a step below the roundoff of x: the
            ! gradient sits at its floor
            if (.not. pred > 0.0_dp .or. pd <= 10*epsilon(1.0_dp)*dnorm(x, d)) then
                result%status = TR_STALLED
                return
            end if
            xt = x + p
            call problem%evaluate(xt, ft, st)
            result%evaluations = result%evaluations + 1
            have_gt = .false.
            if (st == OPT_OK .and. ieee_is_finite(ft)) then
                ared = f - ft
                ! inside the roundoff band of f the trapezoidal change ranks
                ! the step (exact for a quadratic)
                if (abs(ared) <= 100*epsilon(1.0_dp)*max(abs(f), abs(ft))) then
                    call trial_gradient()
                    if (result%status == TR_EVALUATION_FAILED) return
                    ared = -0.5_dp*dot_product(g + gt, p)
                end if
                rho = ared/pred
            else if (st == OPT_DOMAIN .or. st == OPT_OK) then
                rho = -1.0_dp
            else
                result%status = TR_EVALUATION_FAILED
                return
            end if
            if (rho < 0.25_dp) then
                radius = 0.25_dp*pnorm
            else if (rho > 0.75_dp .and. boundary) then
                radius = min(2*radius, options%max_radius)
            end if
            if (rho > options%eta) then
                if (.not. have_gt) then
                    call trial_gradient()
                    if (result%status == TR_EVALUATION_FAILED) return
                end if
                x = xt; f = ft; g = gt
                model = .false.
                call problem%accepted(x)
                call problem%rebase(x, changed)
                if (changed) then
                    result%rebases = result%rebases + 1
                    call problem%evaluate(x, f, st, g)
                    result%evaluations = result%evaluations + 1
                    result%gradients = result%gradients + 1
                    if (st /= OPT_OK .or. .not. ieee_is_finite(f) .or. &
                        .not. all(ieee_is_finite(g))) then
                        result%status = TR_EVALUATION_FAILED
                        return
                    end if
                end if
            else
                result%rejected = result%rejected + 1
                ! the radius in the D norm along the rejected step
                if (radius*(pd/pnorm) <= 10*epsilon(1.0_dp)*max(dnorm(x, d), tiny(1.0_dp))) then
                    result%status = TR_STALLED
                    result%radius = radius
                    return
                end if
            end if
        end do
    contains
        subroutine trial_gradient()
            call problem%evaluate(xt, ft, st, gt)
            result%evaluations = result%evaluations + 1
            result%gradients = result%gradients + 1
            have_gt = .true.
            if (st /= OPT_OK .or. .not. ieee_is_finite(ft) .or. &
                .not. all(ieee_is_finite(gt))) result%status = TR_EVALUATION_FAILED
        end subroutine trial_gradient
    end subroutine trust_region_newton

    subroutine cg_preconditioner(problem, g, d, radius, options, have_m, nfac, info)
        !! factor M = B + sigma D for the smallest tried shift that makes it
        !! positive definite; have_m is false where the problem has no factor
        !! or no tried shift works, and M = D then
        class(smooth_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: g(:), d(:), radius
        type(trust_region_options_t), intent(in) :: options
        logical, intent(out) :: have_m
        integer, intent(out) :: nfac, info
        real(dp) :: sigma
        logical :: positive
        integer :: k, st

        have_m = .false.; nfac = 0; info = TR_CONVERGED
        sigma = 0.0_dp
        do k = 1, options%max_subproblem_iterations
            call problem%factor(sigma, positive, st)
            if (st == OPT_NOT_PROVIDED) return
            nfac = nfac + 1
            if (st /= OPT_OK) then
                info = TR_EVALUATION_FAILED
                return
            end if
            if (positive) then
                have_m = .true.
                return
            end if
            ! without a radius there is no scale for the shift yet
            if (radius <= 0.0_dp) return
            sigma = max(4*sigma, sqrt(sum(g**2/d))/radius)
        end do
    end subroutine cg_preconditioner

    subroutine precondition(problem, have_m, d, v, info)
        !! v <- M^-1 v
        class(smooth_problem_t), intent(inout) :: problem
        logical, intent(in) :: have_m
        real(dp), intent(in) :: d(:)
        real(dp), intent(inout) :: v(:)
        integer, intent(out) :: info
        integer :: st
        info = TR_CONVERGED
        if (.not. have_m) then
            v = v/d
            return
        end if
        call problem%solve(v, st)
        if (st /= OPT_OK) info = hook_failure(st)
    end subroutine precondition

    subroutine cg_subproblem(problem, g, d, radius, options, have_m, p, pred, pnorm, &
            boundary, ncg, info)
        !! Steihaug-Toint truncated CG for min g.p + p.B p/2 subject to
        !! |p|_M <= radius. The M-norms of the iterates follow from the
        !! recurrences p.M d and d.M d (Conn, Gould and Toint, Trust-Region
        !! Methods, Section 7.5.1), so M itself is never applied.
        class(smooth_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: g(:), d(:), radius
        type(trust_region_options_t), intent(in) :: options
        logical, intent(in) :: have_m
        real(dp), intent(out) :: p(:), pred, pnorm
        logical, intent(out) :: boundary
        integer, intent(out) :: ncg, info
        real(dp), allocatable :: r(:), y(:), dir(:), bd(:)
        real(dp) :: ry, ry_new, pmp, pmd, dmd, curv, alpha, beta, stop_norm
        integer :: j, max_cg

        allocate (r(size(g)), y(size(g)), dir(size(g)), bd(size(g)))
        p = 0.0_dp; pred = 0.0_dp; pnorm = 0.0_dp; boundary = .false.; ncg = 0
        max_cg = options%max_cg_iterations
        if (max_cg <= 0) max_cg = size(g)
        r = g
        y = r
        call precondition(problem, have_m, d, y, info)
        if (info /= TR_CONVERGED) return
        ry = dot_product(r, y)
        dir = -y
        pmp = 0.0_dp; pmd = 0.0_dp; dmd = ry
        stop_norm = min(options%cg_forcing, sqrt(norm2(g)))*sqrt(ry)
        do j = 1, max_cg
            call problem%apply(dir, bd)
            ncg = ncg + 1
            curv = dot_product(dir, bd)
            if (curv <= 0.0_dp) then
                call to_boundary()
                exit
            end if
            alpha = ry/curv
            if (pmp + 2*alpha*pmd + alpha**2*dmd >= radius**2) then
                call to_boundary()
                exit
            end if
            p = p + alpha*dir
            pmp = pmp + 2*alpha*pmd + alpha**2*dmd
            r = r + alpha*bd
            y = r
            call precondition(problem, have_m, d, y, info)
            if (info /= TR_CONVERGED) return
            ry_new = dot_product(r, y)
            if (sqrt(max(ry_new, 0.0_dp)) <= stop_norm) exit
            beta = ry_new/ry
            pmd = beta*(pmd + alpha*dmd)
            dmd = ry_new + beta**2*dmd
            dir = -y + beta*dir
            ry = ry_new
        end do
        pnorm = sqrt(pmp)
        call problem%apply(p, bd)
        pred = -(dot_product(g, p) + 0.5_dp*dot_product(p, bd))
    contains
        subroutine to_boundary()
            ! the root tau >= 0 of |p + tau dir|_M = radius
            real(dp) :: tau
            tau = (-pmd + sqrt(pmd**2 + dmd*(radius**2 - pmp)))/dmd
            p = p + tau*dir
            pmp = radius**2
            boundary = .true.
        end subroutine to_boundary
    end subroutine cg_subproblem

    pure integer function hook_failure(st)
        integer, intent(in) :: st
        hook_failure = merge(TR_NOT_PROVIDED, TR_EVALUATION_FAILED, st == OPT_NOT_PROVIDED)
    end function hook_failure

    subroutine subproblem(problem, g, d, radius, options, p, pred, boundary, hard, nfac, &
            info)
        !! min m(p) = g.p + p.B p/2 subject to |p|_D <= radius: More-Sorensen
        !! iteration on the shift lambda of (B + lambda D) p = -g, bracketed
        !! by [lo, hi]; the Newton update of the secular equation uses
        !! w = (B + lambda D)^-1 D p, so only factor and solve are needed.
        class(smooth_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: g(:), d(:), radius
        type(trust_region_options_t), intent(in) :: options
        real(dp), intent(out) :: p(:), pred
        logical, intent(out) :: boundary, hard
        integer, intent(out) :: nfac, info
        real(dp), allocatable :: w(:), z(:), pc(:), bp(:), best(:)
        real(dp) :: lam, lo, hi, pn, q2, mp, mc, t, tmax, curv, gdg, b, c, tau(2), mt(2)
        logical :: positive, have
        integer :: k, j, st

        nfac = 0; hard = .false.; boundary = .false.; have = .false.
        info = TR_CONVERGED; pred = 0.0_dp
        allocate (w(size(g)), z(size(g)), pc(size(g)), bp(size(g)), best(size(g)))
        ! without any positive factor the Cauchy point below is the step
        p = 0.0_dp; pn = huge(1.0_dp)
        gdg = sum(g**2/d)
        lo = 0.0_dp; hi = huge(1.0_dp); lam = 0.0_dp
        do k = 1, options%max_subproblem_iterations
            call problem%factor(lam, positive, st)
            nfac = nfac + 1
            if (st /= OPT_OK) then
                info = hook_failure(st)
                return
            end if
            if (.not. positive) then
                lo = max(lo, lam)
                lam = next_shift(lo, hi, max(2*lam, sqrt(gdg)/radius))
                cycle
            end if
            p = -g
            call problem%solve(p, st)
            if (st /= OPT_OK) then
                info = hook_failure(st)
                return
            end if
            pn = dnorm(p, d)
            if (pn <= radius) then
                best = p; have = .true.
            end if
            if (lam == 0.0_dp .and. pn <= radius) exit
            if (abs(pn - radius) <= options%kappa*radius) then
                boundary = .true.
                exit
            end if
            if (pn < radius) then
                hi = lam
                ! hard case: the bracket closes on the positive-definite
                ! threshold while the step stays inside; add the direction
                ! of the smallest eigenvalue to reach the boundary
                if (hi - lo <= 1.0e-8_dp*hi) then
                    call hard_case()
                    if (info /= TR_CONVERGED) return
                    exit
                end if
            else
                lo = lam
            end if
            w = d*p
            call problem%solve(w, st)
            if (st /= OPT_OK) then
                info = hook_failure(st)
                return
            end if
            q2 = dot_product(d*p, w)
            lam = next_shift(lo, hi, lam + (pn**2/q2)*(pn - radius)/radius)
        end do
        if (.not. (boundary .or. hard) .and. pn > radius) then
            ! iteration limit outside the region: the last inside step, else
            ! the last step shortened to the boundary
            if (have) then
                p = best
            else
                p = p*(radius/pn)
                boundary = .true.
            end if
        end if
        ! Cauchy point of the scaled steepest descent -D^-1 g: the step must
        ! lower the model at least as much (hypothesis of Theorem 4.5)
        call problem%apply(p, bp)
        mp = dot_product(g, p) + 0.5_dp*dot_product(p, bp)
        pc = -g/d
        call problem%apply(pc, bp)
        curv = dot_product(pc, bp)
        tmax = radius/sqrt(gdg)
        t = tmax
        if (curv > 0.0_dp) t = min(tmax, gdg/curv)
        mc = -t*gdg + 0.5_dp*t**2*curv
        if (.not. mp <= mc) then
            p = t*pc
            mp = mc
            boundary = t == tmax
            hard = .false.
        end if
        pred = -mp
    contains
        subroutine hard_case()
            ! inverse iteration at the threshold shift for the eigenvector
            ! of the smallest eigenvalue of B in the D metric
            do j = 1, size(z)
                z(j) = 1.0_dp + 0.1_dp*mod(j, 7)
            end do
            do j = 1, 4
                z = z/dnorm(z, d)
                w = d*z
                call problem%solve(w, st)
                if (st /= OPT_OK) then
                    info = hook_failure(st)
                    return
                end if
                z = w
            end do
            z = z/dnorm(z, d)
            ! |p + tau z|_D = radius, the root of lower model value
            b = 2*dot_product(d*p, z); c = dnorm(p, d)**2 - radius**2
            tau(1) = (-b + sqrt(b**2 - 4*c))/2; tau(2) = (-b - sqrt(b**2 - 4*c))/2
            do j = 1, 2
                w = p + tau(j)*z
                call problem%apply(w, bp)
                mt(j) = dot_product(g, w) + 0.5_dp*dot_product(w, bp)
            end do
            j = merge(1, 2, mt(1) <= mt(2))
            p = p + tau(j)*z
            boundary = .true.; hard = .true.
        end subroutine hard_case
    end subroutine subproblem

    pure real(dp) function next_shift(lo, hi, proposal) result(lam)
        !! the proposal if it lies inside the bracket, else a safeguarded
        !! interior point (geometric mean, at least 1e-3 of the width)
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
end module fortopt_trust_region
