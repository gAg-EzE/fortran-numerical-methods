!> Factorial (recursive) and exponential computed from its Taylor series.
module mod_expo
    implicit none
    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: i8 = selected_int_kind(18)   ! 64-bit integer

contains

    !> n! for 0 <= n <= 20 (21! does not fit in a 64-bit integer).
    recursive function fact(n) result(f)
        integer, intent(in) :: n
        integer(i8) :: f
        if (n < 0 .or. n > 20) error stop "fact: n must be between 0 and 20"
        if (n > 1) then
            f = n * fact(n - 1)
        else
            f = 1_i8
        end if
    end function fact

    !> exp(x) = sum_{i>=0} x**i / i!, stopped when |term| < eps * |sum|.
    !> Each term is built from the previous one (term_i = term_{i-1} * x / i),
    !> which avoids computing huge factorials that would overflow.
    function expo(x, eps) result(s)
        real(dp), intent(in) :: x, eps
        real(dp) :: s, term
        integer :: i
        s = 1.0_dp
        term = 1.0_dp
        do i = 1, 1000
            term = term * x / real(i, dp)
            s = s + term
            if (abs(term) < eps * abs(s)) exit
        end do
    end function expo

end module mod_expo


program main_expo
    use mod_expo
    implicit none
    real(dp), parameter :: xs(4) = [-3.0_dp, -1.0_dp, 1.0_dp, 3.0_dp]
    real(dp), parameter :: tols(3) = [1.0e-1_dp, 1.0e-6_dp, 1.0e-12_dp]
    real(dp) :: cosh_1, cosh_2
    integer(i8) :: f4, f5
    integer :: i, k

    f4 = fact(4)
    f5 = fact(5)
    print '(a)', "Factorial"
    print '(a,i0)', "  4! = ", f4
    print '(a,i0)', "  5! = ", f5

    print '(/,a)', "Error expo(x) - exp(x) for several stopping tolerances"
    print '(a8,3(a14))', "x", "eps=1e-1", "eps=1e-6", "eps=1e-12"
    do i = 1, size(xs)
        print '(f8.1,3(es14.3))', xs(i), (expo(xs(i), tols(k)) - exp(xs(i)), k = 1, size(tols))
    end do

    ! cosh(1): expression 1 uses expo, expression 2 uses the series of cosh
    cosh_1 = 0.5_dp * (expo(1.0_dp, 1.0e-12_dp) + expo(-1.0_dp, 1.0e-12_dp))
    cosh_2 = 0.0_dp
    do i = 0, 10                                   ! 2*i <= 20: fact stays in range
        cosh_2 = cosh_2 + 1.0_dp**(2 * i) / real(fact(2 * i), dp)
    end do

    print '(/,a)', "cosh(1)"
    print '(a,f18.15)', "  (expo(1) + expo(-1)) / 2 = ", cosh_1
    print '(a,f18.15)', "  sum x**(2i) / (2i)!      = ", cosh_2
    print '(a,f18.15)', "  intrinsic cosh(1)        = ", cosh(1.0_dp)

    if (f4 /= 24_i8 .or. f5 /= 120_i8)           error stop "factorial test failed"
    if (abs(cosh_1 - cosh(1.0_dp)) > 1.0e-10_dp) error stop "cosh (expression 1) test failed"
    if (abs(cosh_2 - cosh(1.0_dp)) > 1.0e-14_dp) error stop "cosh (expression 2) test failed"
end program main_expo
