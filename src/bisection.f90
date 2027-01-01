!> Root finding by bisection.
!>
!> Approximates, to within 1e-5, the roots of
!>     f1(x) = x**3 - 2.2 x        on [0.5, 3]
!>     f2(x) = x tan(x) - 1        on [2, 4]
module mod_bisection
    implicit none
    integer, parameter :: dp = kind(1.0d0)

    abstract interface
        function func(x) result(y)
            import :: dp
            real(dp), intent(in) :: x
            real(dp) :: y
        end function func
    end interface

contains

    !> Bisection on [a, b]. f(a) and f(b) must have opposite signs.
    !> The search stops when the bracketing interval is shorter than eps
    !> or after nmax iterations.
    function bisection(f, a, b, eps, nmax, n_iter) result(root)
        procedure(func) :: f
        real(dp), intent(in) :: a, b, eps
        integer, intent(in) :: nmax
        integer, intent(out), optional :: n_iter
        real(dp) :: root
        real(dp) :: lo, hi, f_lo, f_mid
        integer :: i

        lo = a
        hi = b
        f_lo = f(lo)
        if (f_lo * f(hi) > 0.0_dp) then
            error stop "bisection: f(a) and f(b) have the same sign"
        end if

        root = 0.5_dp * (lo + hi)
        do i = 1, nmax
            root = 0.5_dp * (lo + hi)           ! midpoint of the search interval
            f_mid = f(root)
            if (abs(f_mid) < tiny(1.0_dp) .or. (hi - lo) < eps) exit
            if (f_lo * f_mid < 0.0_dp) then      ! root lies in [lo, root]
                hi = root
            else                                 ! root lies in [root, hi]
                lo = root
                f_lo = f_mid
            end if
        end do
        if (present(n_iter)) n_iter = min(i, nmax)
    end function bisection

end module mod_bisection


program main_bisection
    use mod_bisection
    implicit none
    real(dp), parameter :: eps = 1.0e-5_dp
    integer, parameter :: nmax = 100
    real(dp) :: r1, r2
    integer :: it1, it2

    r1 = bisection(f1, 0.5_dp, 3.0_dp, eps, nmax, it1)
    r2 = bisection(f2, 2.0_dp, 4.0_dp, eps, nmax, it2)

    print '(a)', "Bisection, tolerance 1e-5"
    print '(a,f10.6,a,i3,a,es9.2)', "  f1 on [0.5, 3]: root = ", r1, "  iterations =", it1, &
          "  |f1(root)| =", abs(f1(r1))
    print '(a,f10.6,a,i3,a,es9.2)', "  f2 on [2, 4]  : root = ", r2, "  iterations =", it2, &
          "  |f2(root)| =", abs(f2(r2))
    print '(a,f10.6)', "  exact root of f1 is sqrt(2.2) = ", sqrt(2.2_dp)

    ! simple self-check, so that `make test` fails if something breaks
    if (abs(r1 - sqrt(2.2_dp)) > eps) error stop "bisection test failed for f1"
    if (abs(f2(r2)) > 1.0e-3_dp)      error stop "bisection test failed for f2"

contains

    function f1(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x**3 - 2.2_dp * x
    end function f1

    function f2(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x * tan(x) - 1.0_dp
    end function f2

end program main_bisection
