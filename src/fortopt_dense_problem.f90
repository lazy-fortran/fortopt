module fortopt_dense_problem
    !! smooth_problem_t with a dense Hessian: the application supplies f,
    !! grad f and B; factor, solve and apply use the Cholesky factor of
    !! fortnum. The trust-region norm is |p|_D with D = |diag B| (floored at
    !! 1e-12 of its largest entry), or the identity with unit_scaling.
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_cholesky, only: cholesky_factorization_t
    use fortopt_smooth_problem, only: smooth_problem_t, OPT_OK, OPT_FAILED
    implicit none
    private

    type, abstract, extends(smooth_problem_t), public :: dense_problem_t
        real(dp), allocatable :: b(:, :), d(:)
        type(cholesky_factorization_t) :: chol
        logical :: unit_scaling = .false.
    contains
        procedure(dense_hessian_proc), deferred :: dense_hessian
        procedure :: hessian => dense_build
        procedure :: factor => dense_factor
        procedure :: solve => dense_solve
        procedure :: apply => dense_apply
        procedure :: scaling => dense_scaling
    end type dense_problem_t

    abstract interface
        subroutine dense_hessian_proc(self, x, b, status)
            import dense_problem_t, dp
            class(dense_problem_t), intent(inout) :: self
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: b(:, :)
            integer, intent(out) :: status
        end subroutine dense_hessian_proc
    end interface

contains

    subroutine dense_build(self, x, status)
        class(dense_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        integer :: i, n
        n = size(x)
        if (.not. allocated(self%b)) allocate (self%b(n, n), self%d(n))
        call self%dense_hessian(x, self%b, status)
        if (status /= OPT_OK) return
        do i = 1, n
            self%d(i) = abs(self%b(i, i))
        end do
        self%d = max(self%d, 1.0e-12_dp*maxval(self%d), tiny(1.0_dp))
        if (self%unit_scaling) self%d = 1.0_dp
    end subroutine dense_build

    subroutine dense_factor(self, shift, positive, status)
        class(dense_problem_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        real(dp), allocatable :: a(:, :)
        type(fortnum_status_t) :: st
        integer :: i
        a = self%b
        do i = 1, size(a, 1)
            a(i, i) = a(i, i) + shift*self%d(i)
        end do
        call self%chol%factorize(a, st)
        positive = status_ok(st)
        status = OPT_OK
    end subroutine dense_factor

    subroutine dense_solve(self, rhs, status)
        class(dense_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        type(fortnum_status_t) :: st
        call self%chol%solve_vector(rhs, st)
        status = merge(OPT_OK, OPT_FAILED, status_ok(st))
    end subroutine dense_solve

    subroutine dense_apply(self, v, bv)
        class(dense_problem_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        bv = matmul(self%b, v)
    end subroutine dense_apply

    subroutine dense_scaling(self, d)
        class(dense_problem_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = self%d
    end subroutine dense_scaling
end module fortopt_dense_problem
