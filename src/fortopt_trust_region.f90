module fortopt_trust_region
    !! Trust-region Newton for a smooth_problem_t: Nocedal and Wright,
    !! Numerical Optimization (2nd ed.), Algorithm 4.1 with the nearly exact
    !! subproblem of Algorithm 4.3 (More and Sorensen 1983) in the norm
    !! |p|_D = sqrt(p.D p) of the problem's scaling.
    !!
    !! Every step lowers the model at least as much as the Cauchy point, so
    !! with a bounded model Hessian |grad f| -> 0 from any start in a bounded
    !! level set (Theorems 4.5 and 4.6). With the exact Hessian, the hard
    !! case handled by an approximate eigenvector, limit points satisfy the
    !! second-order conditions (Theorem 4.8) and the local rate is quadratic
    !! (Theorem 4.9). A point where the problem reports OPT_DOMAIN rejects the
    !! step and shrinks the radius.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_kinds, only: dp
    use fortopt_smooth_problem, only: smooth_problem_t, OPT_OK, OPT_DOMAIN
    implicit none
    private

    integer, parameter, public :: TR_CONVERGED = 0
    integer, parameter, public :: TR_MAX_ITERATIONS = 1
    !> the radius fell to roundoff of x or the model predicts no decrease
    integer, parameter, public :: TR_STALLED = 2
    !> f is undefined at the start
    integer, parameter, public :: TR_START_FAILED = 3
    integer, parameter, public :: TR_EVALUATION_FAILED = 4

    type, public :: trust_region_options_t
        !> converged at |grad f| <= max(gradient_tolerance, relative_tolerance |grad f(x0)|)
        real(dp) :: gradient_tolerance = 0.0_dp
        real(dp) :: relative_tolerance = 1.0e-8_dp
        integer :: max_iterations = 200
        !> <= 0: the first Newton step where B is positive definite, else |grad f|_(D^-1)
        real(dp) :: initial_radius = 0.0_dp
        real(dp) :: max_radius = huge(1.0_dp)
        !> accept a step when actual/predicted decrease exceeds eta
        real(dp) :: eta = 1.0e-4_dp
        !> subproblem: |p|_D within (1 +- kappa) radius ends the iteration
        real(dp) :: kappa = 0.1_dp
        integer :: max_subproblem_iterations = 30
        logical :: verbose = .false.
    end type trust_region_options_t

    type, public :: trust_region_result_t
        integer :: status = TR_MAX_ITERATIONS
        integer :: iterations = 0, evaluations = 0, hessians = 0, factorizations = 0
        integer :: rejected = 0, hard_cases = 0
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
        real(dp) :: f, ft, target, radius, pred, ared, rho, pnorm
        logical :: boundary, model, positive, hard
        integer :: n, st, it, nfac

        n = size(x)
        allocate (g(n), gt(n), p(n), xt(n), d(n))
        call problem%evaluate(x, f, g, st)
        result%evaluations = 1
        if (st /= OPT_OK .or. .not. ieee_is_finite(f)) then
            result%status = TR_START_FAILED
            return
        end if
        result%initial_gradient_norm = norm2(g)
        target = max(options%gradient_tolerance, &
            options%relative_tolerance*result%initial_gradient_norm)
        radius = options%initial_radius
        model = .false.
        result%status = TR_MAX_ITERATIONS
        do it = 1, options%max_iterations + 1
            result%iterations = it - 1
            result%f = f; result%gradient_norm = norm2(g); result%radius = radius
            if (options%verbose) print '(a,i5,es24.15,2es11.3)', 'trust region ', it - 1, f, &
                result%gradient_norm, radius
            if (result%gradient_norm <= target) then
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
                if (radius <= 0.0_dp) then
                    ! the Newton step where it exists, else the scaled gradient
                    call problem%factor(0.0_dp, positive)
                    result%factorizations = result%factorizations + 1
                    if (positive) then
                        p = -g
                        call problem%solve(p)
                        radius = min(dnorm(p, d), options%max_radius)
                    else
                        radius = min(sqrt(sum(g**2/d)), options%max_radius)
                    end if
                end if
            end if
            call subproblem(problem, g, d, radius, options, p, pred, boundary, hard, nfac)
            result%factorizations = result%factorizations + nfac
            if (hard) result%hard_cases = result%hard_cases + 1
            pnorm = dnorm(p, d)
            ! no model decrease, or a step below the roundoff of x: the
            ! gradient sits at its floor
            if (.not. pred > 0.0_dp .or. pnorm <= 10*epsilon(1.0_dp)*dnorm(x, d)) then
                result%status = TR_STALLED
                return
            end if
            xt = x + p
            call problem%evaluate(xt, ft, gt, st)
            result%evaluations = result%evaluations + 1
            if (st == OPT_OK .and. ieee_is_finite(ft)) then
                ared = f - ft
                ! inside the roundoff band of f the trapezoidal change ranks
                ! the step (exact for a quadratic)
                if (abs(ared) <= 100*epsilon(1.0_dp)*max(abs(f), abs(ft))) &
                    ared = -0.5_dp*dot_product(g + gt, p)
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
                x = xt; f = ft; g = gt
                model = .false.
                call problem%accepted(x)
            else
                result%rejected = result%rejected + 1
                if (radius <= 10*epsilon(1.0_dp)*max(dnorm(x, d), tiny(1.0_dp))) then
                    result%status = TR_STALLED
                    result%radius = radius
                    return
                end if
            end if
        end do
    end subroutine trust_region_newton

    subroutine subproblem(problem, g, d, radius, options, p, pred, boundary, hard, nfac)
        !! min m(p) = g.p + p.B p/2 subject to |p|_D <= radius: More-Sorensen
        !! iteration on the shift lambda of (B + lambda D) p = -g, bracketed
        !! by [lo, hi]; the Newton update of the secular equation uses
        !! w = (B + lambda D)^-1 D p, so only factor and solve are needed.
        class(smooth_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: g(:), d(:), radius
        type(trust_region_options_t), intent(in) :: options
        real(dp), intent(out) :: p(:), pred
        logical, intent(out) :: boundary, hard
        integer, intent(out) :: nfac
        real(dp), allocatable :: w(:), z(:), pc(:), bp(:), best(:)
        real(dp) :: lam, lo, hi, pn, q2, mp, mc, t, tmax, curv, gdg, b, c, tau(2), mt(2)
        logical :: positive, have
        integer :: k, j

        nfac = 0; hard = .false.; boundary = .false.; have = .false.
        allocate (w(size(g)), z(size(g)), pc(size(g)), bp(size(g)), best(size(g)))
        ! without any positive factor the Cauchy point below is the step
        p = 0.0_dp; pn = huge(1.0_dp)
        gdg = sum(g**2/d)
        lo = 0.0_dp; hi = huge(1.0_dp); lam = 0.0_dp
        do k = 1, options%max_subproblem_iterations
            call problem%factor(lam, positive)
            nfac = nfac + 1
            if (.not. positive) then
                lo = max(lo, lam)
                lam = next_shift(lo, hi, max(2*lam, sqrt(gdg)/radius))
                cycle
            end if
            p = -g
            call problem%solve(p)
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
                    exit
                end if
            else
                lo = lam
            end if
            w = d*p
            call problem%solve(w)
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
                call problem%solve(w)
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
