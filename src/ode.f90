!> Explicit Euler and Heun methods for  u'(t) = f(t, u),  u(0) = u0.
module mod_ode
    implicit none
    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: EULER = 1, HEUN = 2

    abstract interface
        function rhs(t, u) result(du)
            import :: dp
            real(dp), intent(in) :: t, u
            real(dp) :: du
        end function rhs
    end interface

contains

    !> Integrate on [0, t_end] with step h. Returns t(0:n) and u(0:n), n = t_end / h.
    subroutine integrate(method, f, t_end, u0, h, t, u)
        integer, intent(in) :: method
        procedure(rhs) :: f
        real(dp), intent(in) :: t_end, u0, h
        real(dp), allocatable, intent(out) :: t(:), u(:)
        real(dp) :: k1, k2
        integer :: n, i

        n = nint(t_end / h)
        allocate(t(0:n), u(0:n))
        t(0) = 0.0_dp
        u(0) = u0

        do i = 1, n
            t(i) = i * h
            k1 = f(t(i-1), u(i-1))
            select case (method)
            case (EULER)
                u(i) = u(i-1) + h * k1
            case (HEUN)
                k2 = f(t(i), u(i-1) + h * k1)          ! slope at the predicted point
                u(i) = u(i-1) + 0.5_dp * h * (k1 + k2)
            case default
                error stop "integrate: unknown method"
            end select
        end do
    end subroutine integrate

end module mod_ode


program main_ode
    use mod_ode
    implicit none
    real(dp), parameter :: t_end = 1.0_dp
    real(dp), parameter :: pi = acos(-1.0_dp)

    call run_case("euler", EULER, 1, f1, exact1, 0.0_dp)
    call run_case("euler", EULER, 2, f2, exact2, 1.0_dp)
    call run_case("heun",  HEUN,  1, f1, exact1, 0.0_dp)
    call run_case("heun",  HEUN,  2, f2, exact2, 1.0_dp)

contains

    ! Problem 1:  u' = 1 + 2 t u,    u(0) = 0   ->  u = (sqrt(pi)/2) exp(t**2) erf(t)
    function f1(t, u) result(du)
        real(dp), intent(in) :: t, u
        real(dp) :: du
        du = 1.0_dp + 2.0_dp * t * u
    end function f1

    function exact1(t) result(u)
        real(dp), intent(in) :: t
        real(dp) :: u
        u = 0.5_dp * sqrt(pi) * exp(t**2) * erf(t)
    end function exact1

    ! Problem 2:  u' = -2 t u**2,    u(0) = 1   ->  u = 1 / (1 + t**2)
    function f2(t, u) result(du)
        real(dp), intent(in) :: t, u
        real(dp) :: du
        du = -2.0_dp * t * u**2
    end function f2

    function exact2(t) result(u)
        real(dp), intent(in) :: t
        real(dp) :: u
        u = 1.0_dp / (1.0_dp + t**2)
    end function exact2

    !> One method on one problem:
    !>   - results/<name>_<p>.dat        t, u_numerical, u_exact          (h = 0.1)
    !>   - results/error_<name>_<p>.dat  h, |error at t_end|, max |error|  (h = 2**-k)
    subroutine run_case(name, method, p, f, exact, u0)
        character(*), intent(in) :: name
        integer, intent(in) :: method, p
        procedure(rhs) :: f
        interface
            function exact(t) result(u)
                import :: dp
                real(dp), intent(in) :: t
                real(dp) :: u
            end function exact
        end interface
        real(dp), intent(in) :: u0
        real(dp), allocatable :: t(:), u(:)
        real(dp) :: h, err_end, err_max, prev_max, order
        character(len=64) :: file
        integer :: unit, i, k, n

        ! solution for h = 0.1
        call integrate(method, f, t_end, u0, 0.1_dp, t, u)
        n = size(t) - 1
        write (file, '(a,a,i0,a)') "results/", name // "_", p, ".dat"
        open (newunit=unit, file=trim(file), status='replace', action='write')
        write (unit, '(a)') "# t  u_numerical  u_exact"
        do i = 0, n
            write (unit, '(3(es16.8,1x))') t(i), u(i), exact(t(i))
        end do
        close (unit)

        ! convergence study
        write (file, '(a,a,i0,a)') "results/error_", name // "_", p, ".dat"
        open (newunit=unit, file=trim(file), status='replace', action='write')
        write (unit, '(a)') "# h  error_at_t_end  max_error"
        print '(/,a,a,i0)', trim(name), " - problem ", p
        print '(a10,2a14,a12)', "h", "error(T)", "max error", "order(max)"
        prev_max = 0.0_dp
        order = 0.0_dp
        do k = 1, 10
            h = 1.0_dp / 2.0_dp**k
            call integrate(method, f, t_end, u0, h, t, u)
            n = size(t) - 1
            err_end = abs(exact(t(n)) - u(n))
            err_max = maxval([(abs(exact(t(i)) - u(i)), i = 0, n)])
            write (unit, '(3(es16.8,1x))') h, err_end, err_max
            if (k > 1) then
                order = log(prev_max / err_max) / log(2.0_dp)
                print '(es10.2,2es14.3,f12.2)', h, err_end, err_max, order
            else
                print '(es10.2,2es14.3,a12)', h, err_end, err_max, "-"
            end if
            prev_max = err_max
        end do
        close (unit)

        ! the observed order must match the theory (1 for Euler, 2 for Heun)
        if (abs(order - real(method, dp)) > 0.2_dp) error stop "unexpected order of convergence"
    end subroutine run_case

end program main_ode
