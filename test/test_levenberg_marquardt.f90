module test_levenberg_marquardt_problems
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_residual_problem, only: residual_problem_t, OPT_OK, OPT_DOMAIN
    implicit none

    integer, parameter :: ROSENBROCK = 1, HELICAL_VALLEY = 2, EXPONENTIAL_FIT = 3, &
        ARCTANGENT = 4, LOGARITHM = 5, RANK_ONE = 6
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> the residual of kind at x = scale*y, y the unknowns; records where the
    !> Jacobian is asked for and the residual norms of accepted points
    type, extends(residual_problem_t) :: test_problem_t
        integer :: kind = ROSENBROCK
        real(dp), allocatable :: scale(:), last(:)
        real(dp) :: last_accepted = huge(1.0_dp)
        integer :: outside = 0
        logical :: jacobian_elsewhere = .false., monotone = .true.
    contains
        procedure :: residual_count
        procedure :: residual
        procedure :: jacobian
        procedure :: accepted
    end type test_problem_t

contains

    integer function residual_count(self)
        class(test_problem_t), intent(inout) :: self
        select case (self%kind)
        case (ROSENBROCK, RANK_ONE)
            residual_count = 2
        case (HELICAL_VALLEY)
            residual_count = 3
        case (EXPONENTIAL_FIT)
            residual_count = 10
        case default
            residual_count = 1
        end select
    end function residual_count

    subroutine residual(self, x, f, status)
        class(test_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:)
        integer, intent(out) :: status
        real(dp) :: u(size(x)), t
        integer :: i
        self%last = x
        u = self%scale*x
        status = OPT_OK
        select case (self%kind)
        case (ROSENBROCK)
            f = [10*(u(2) - u(1)**2), 1 - u(1)]
        case (HELICAL_VALLEY)
            if (u(1) == 0.0_dp) then
                status = OPT_DOMAIN
                return
            end if
            f = [10*(u(3) - 10*theta(u)), 10*(hypot(u(1), u(2)) - 1), u(3)]
        case (EXPONENTIAL_FIT)
            do i = 1, 10
                t = (i - 1)/9.0_dp
                f(i) = u(1)*exp(u(2)*t) - observation(i)
            end do
        case (ARCTANGENT)
            f = atan(u(1))
        case (LOGARITHM)
            if (u(1) <= 0.0_dp) then
                self%outside = self%outside + 1
                status = OPT_DOMAIN
                return
            end if
            f = log(u(1))
        case (RANK_ONE)
            f = [u(1) + u(2) - 2, (u(1) + u(2))**2 - 4]
        end select
    end subroutine residual

    subroutine jacobian(self, x, jac, status)
        class(test_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: jac(:, :)
        integer, intent(out) :: status
        real(dp) :: u(size(x)), t, r2
        integer :: i
        if (any(x /= self%last)) self%jacobian_elsewhere = .true.
        u = self%scale*x
        status = OPT_OK
        select case (self%kind)
        case (ROSENBROCK)
            jac = reshape([-20*u(1), -1.0_dp, 10.0_dp, 0.0_dp], [2, 2])
        case (HELICAL_VALLEY)
            r2 = u(1)**2 + u(2)**2
            jac(1, :) = [50*u(2)/(pi*r2), -50*u(1)/(pi*r2), 10.0_dp]
            jac(2, :) = [10*u(1)/sqrt(r2), 10*u(2)/sqrt(r2), 0.0_dp]
            jac(3, :) = [0.0_dp, 0.0_dp, 1.0_dp]
        case (EXPONENTIAL_FIT)
            do i = 1, 10
                t = (i - 1)/9.0_dp
                jac(i, :) = [exp(u(2)*t), u(1)*t*exp(u(2)*t)]
            end do
        case (ARCTANGENT)
            jac = 1/(1 + u(1)**2)
        case (LOGARITHM)
            jac = 1/u(1)
        case (RANK_ONE)
            jac(1, :) = 1.0_dp
            jac(2, :) = 2*(u(1) + u(2))
        end select
        do i = 1, size(x)
            jac(:, i) = jac(:, i)*self%scale(i)
        end do
    end subroutine jacobian

    subroutine accepted(self, x)
        class(test_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: f(:)
        integer :: status
        allocate (f(self%residual_count()))
        call self%residual(x, f, status)
        if (.not. norm2(f) < self%last_accepted) self%monotone = .false.
        self%last_accepted = norm2(f)
    end subroutine accepted

    pure real(dp) function theta(u)
        !! the angle of More, Garbow and Hillstrom's helical valley, in turns
        real(dp), intent(in) :: u(:)
        theta = atan(u(2)/u(1))/(2*pi)
        if (u(1) < 0.0_dp) theta = theta + 0.5_dp
    end function theta

    pure real(dp) function observation(i)
        !! exp(-t) with +-10 % noise: no exact fit
        integer, intent(in) :: i
        observation = exp(-(i - 1)/9.0_dp)*(1 + 0.1_dp*(-1)**i)
    end function observation
end module test_levenberg_marquardt_problems

program test_levenberg_marquardt
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortopt_levenberg_marquardt, only: levenberg_marquardt, lm_options_t, lm_result_t, &
        TR_CONVERGED, TR_INVALID_OPTIONS, LM_RESIDUAL, LM_GRADIENT, LM_REDUCTION, LM_STEP
    use test_levenberg_marquardt_problems
    implicit none
    integer :: failures = 0

    call rosenbrock_case([1.0_dp, 1.0_dp], 'Rosenbrock')
    call scaled_rosenbrock_case()
    call helical_valley_case()
    call exponential_fit_case()
    call arctangent_case()
    call logarithm_case()
    call rank_one_case()
    call options_case()
    if (failures > 0) error stop 1
    print '(a)', 'PASS levenberg-marquardt'

contains

    subroutine check(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (.not. ok) then
            failures = failures + 1
            write (error_unit, '(2a)') 'FAIL: ', label
        end if
    end subroutine check

    subroutine solve(kind, scale, y, options, problem, result)
        integer, intent(in) :: kind
        real(dp), intent(in) :: scale(:)
        real(dp), intent(inout) :: y(:)
        type(lm_options_t), intent(in) :: options
        type(test_problem_t), intent(out) :: problem
        type(lm_result_t), intent(out) :: result
        problem%kind = kind
        problem%scale = scale
        problem%last = y
        call levenberg_marquardt(problem, y, options, result)
    end subroutine solve

    subroutine common_checks(problem, result, label)
        ! J only where F was last evaluated, |F| falls at every accepted point
        type(test_problem_t), intent(in) :: problem
        type(lm_result_t), intent(in) :: result
        character(*), intent(in) :: label
        call check(.not. problem%jacobian_elsewhere, label//': Jacobian at the last residual point')
        call check(problem%monotone, label//': |F| falls at accepted points')
        call check(result%jacobians == result%evaluations - result%rejected, &
            label//': one Jacobian per accepted point')
    end subroutine common_checks

    subroutine rosenbrock_case(scale, label)
        ! F = (10 (x2 - x1^2), 1 - x1) from (-1.2, 1): the Gauss-Newton step
        ! lands at (1, -3.84), where |F| = 48 against 4.9 at the start
        real(dp), intent(in) :: scale(2)
        character(*), intent(in) :: label
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(2)
        y = [-1.2_dp, 1.0_dp]/scale
        options%residual_tolerance = 1.0e-14_dp
        call solve(ROSENBROCK, scale, y, options, problem, result)
        print '(2a,i0,a,i0,a,es9.2)', label, ': iterations ', result%iterations, &
            ', rejected ', result%rejected, ', |x - 1| ', norm2(scale*y - 1)
        call check(result%status == TR_CONVERGED .and. result%reason == LM_RESIDUAL .and. &
            norm2(scale*y - 1) <= 1.0e-13_dp, label//': zero of F')
        call check(result%rejected >= 1, label//': the Gauss-Newton step rejected')
        call check(result%iterations <= 20, label//': at most 20 iterations')
        call common_checks(problem, result, label)
    end subroutine rosenbrock_case

    subroutine scaled_rosenbrock_case()
        ! x = diag(1e3, 1e-2) y: with D from the column norms of J the
        ! iterates are those of the unscaled problem
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: plain, scaled
        real(dp) :: y(2), x(2), s(2)
        s = [1.0e3_dp, 1.0e-2_dp]
        options%residual_tolerance = 1.0e-14_dp
        x = [-1.2_dp, 1.0_dp]
        call solve(ROSENBROCK, [1.0_dp, 1.0_dp], x, options, problem, plain)
        y = [-1.2_dp, 1.0_dp]/s
        call solve(ROSENBROCK, s, y, options, problem, scaled)
        print '(a,i0,a,i0)', 'Rosenbrock scaled by (1e3, 1e-2): iterations ', &
            scaled%iterations, ' against ', plain%iterations
        call check(scaled%status == TR_CONVERGED .and. norm2(s*y - 1) <= 1.0e-13_dp, &
            'scaled Rosenbrock: zero of F')
        call check(scaled%iterations == plain%iterations .and. &
            scaled%rejected == plain%rejected, 'scaled Rosenbrock: iterates invariant')
    end subroutine scaled_rosenbrock_case

    subroutine helical_valley_case()
        ! More, Garbow and Hillstrom (1981), problem 7: zero residual at (1, 0, 0)
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(3)
        y = [-1.0_dp, 0.0_dp, 0.0_dp]
        options%residual_tolerance = 1.0e-14_dp
        call solve(HELICAL_VALLEY, [1.0_dp, 1.0_dp, 1.0_dp], y, options, problem, result)
        print '(a,i0,a,es9.2)', 'helical valley: iterations ', result%iterations, &
            ', |x - (1, 0, 0)| ', norm2(y - [1.0_dp, 0.0_dp, 0.0_dp])
        call check(result%status == TR_CONVERGED .and. &
            norm2(y - [1.0_dp, 0.0_dp, 0.0_dp]) <= 1.0e-13_dp, 'helical valley: solution')
        call check(result%iterations <= 30, 'helical valley: at most 30 iterations')
        call common_checks(problem, result, 'helical valley')
    end subroutine helical_valley_case

    subroutine exponential_fit_case()
        ! a exp(b t) against noisy exp(-t): a nonzero residual, whose minimiser
        ! is the root of the gradient found by Newton with the full Hessian
        ! (J^T J plus the residual curvature) from (1, -1)
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(2), reference(2)
        reference = newton_reference()
        y = [10.0_dp, 3.0_dp]
        options%gradient_tolerance = 1.0e-10_dp
        options%reduction_tolerance = 0.0_dp
        options%step_tolerance = 0.0_dp
        call solve(EXPONENTIAL_FIT, [1.0_dp, 1.0_dp], y, options, problem, result)
        print '(a,i0,a,es9.2,a,es9.2)', 'exponential fit from (10, 3): iterations ', &
            result%iterations, ', |F| ', result%residual_norm, ', |x - x*| ', &
            norm2(y - reference)
        call check(result%status == TR_CONVERGED .and. result%reason == LM_GRADIENT .and. &
            norm2(y - reference) <= 1.0e-10_dp*norm2(reference), 'exponential fit: minimiser')
        call check(result%residual_norm > 0.05_dp, 'exponential fit: nonzero residual')
        call common_checks(problem, result, 'exponential fit')
        ! the default tests: relative reduction or step below sqrt(eps)
        y = [10.0_dp, 3.0_dp]
        call solve(EXPONENTIAL_FIT, [1.0_dp, 1.0_dp], y, lm_options_t(), problem, result)
        call check(result%status == TR_CONVERGED .and. (result%reason == LM_REDUCTION .or. &
            result%reason == LM_STEP) .and. norm2(y - reference) <= 1.0e-6_dp*norm2(reference), &
            'exponential fit: default tests')
    end subroutine exponential_fit_case

    function newton_reference() result(x)
        real(dp) :: x(2), g(2), h(2, 2), e, t, f, det
        integer :: i, k
        x = [1.0_dp, -1.0_dp]
        do k = 1, 50
            g = 0; h = 0
            do i = 1, 10
                t = (i - 1)/9.0_dp
                e = exp(x(2)*t)
                f = x(1)*e - observation(i)
                g = g + f*[e, x(1)*t*e]
                h(1, :) = h(1, :) + [e*e, x(1)*t*e*e + f*t*e]
                h(2, :) = h(2, :) + [x(1)*t*e*e + f*t*e, (x(1)*t*e)**2 + f*x(1)*t*t*e]
            end do
            det = h(1, 1)*h(2, 2) - h(1, 2)*h(2, 1)
            x = x - [h(2, 2)*g(1) - h(1, 2)*g(2), h(1, 1)*g(2) - h(2, 1)*g(1)]/det
        end do
    end function newton_reference

    subroutine arctangent_case()
        ! F = atan(x) from 3: the Gauss-Newton iterates x - (1 + x^2) atan(x)
        ! run away (3, -9.5, 124, ...)
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(1), gn(4)
        integer :: k
        gn(1) = 3.0_dp
        do k = 2, 4
            gn(k) = gn(k - 1) - (1 + gn(k - 1)**2)*atan(gn(k - 1))
        end do
        call check(abs(gn(2)) > 3*abs(gn(1)) .and. abs(gn(4)) > 1.0e4_dp, &
            'arctangent: Gauss-Newton diverges')
        y = 3.0_dp
        options%residual_tolerance = 1.0e-14_dp
        call solve(ARCTANGENT, [1.0_dp], y, options, problem, result)
        print '(a,es9.2,a,i0,a,i0)', 'atan(x) from 3: x ', y(1), ', iterations ', &
            result%iterations, ', rejected ', result%rejected
        call check(result%status == TR_CONVERGED .and. abs(y(1)) <= 1.0e-14_dp, &
            'arctangent: root 0')
        call common_checks(problem, result, 'arctangent')
    end subroutine arctangent_case

    subroutine logarithm_case()
        ! F = log x from 10: the Gauss-Newton step lands at -13, outside the domain
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(1)
        y = 10.0_dp
        options%residual_tolerance = 1.0e-14_dp
        call solve(LOGARITHM, [1.0_dp], y, options, problem, result)
        print '(a,f16.13,a,i0,a,i0)', 'log(x) from 10: x ', y(1), ', trials outside ', &
            problem%outside, ', iterations ', result%iterations
        call check(result%status == TR_CONVERGED .and. abs(y(1) - 1) <= 1.0e-13_dp, &
            'logarithm: root 1')
        call check(problem%outside >= 1, 'logarithm: a trial left the domain')
        call common_checks(problem, result, 'logarithm')
    end subroutine logarithm_case

    subroutine rank_one_case()
        ! F depends on x1 + x2 only: J has rank one everywhere
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(2)
        y = [5.0_dp, 3.0_dp]
        options%residual_tolerance = 1.0e-13_dp
        call solve(RANK_ONE, [1.0_dp, 1.0_dp], y, options, problem, result)
        print '(a,es9.2,a,i0)', 'rank-one Jacobian: x1 + x2 - 2 ', sum(y) - 2, &
            ', iterations ', result%iterations
        call check(result%status == TR_CONVERGED .and. abs(sum(y) - 2) <= 1.0e-13_dp, &
            'rank one: x1 + x2 = 2')
        call common_checks(problem, result, 'rank one')
    end subroutine rank_one_case

    subroutine options_case()
        ! eta >= 1/4 or sigma >= 1 lie outside the convergence theory
        type(test_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp) :: y(1)
        y = 3.0_dp
        options%eta = 0.25_dp
        call solve(ARCTANGENT, [1.0_dp], y, options, problem, result)
        call check(result%status == TR_INVALID_OPTIONS .and. result%evaluations == 0, &
            'options: eta')
        options%eta = 1.0e-4_dp; options%sigma = 1.0_dp
        call solve(ARCTANGENT, [1.0_dp], y, options, problem, result)
        call check(result%status == TR_INVALID_OPTIONS .and. result%evaluations == 0, &
            'options: sigma')
    end subroutine options_case
end program test_levenberg_marquardt
