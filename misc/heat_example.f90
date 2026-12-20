! 10 fixed steps of rkdp54 on u_t = u_xx, u(0)=u(1)=0, counting heap allocations.
program heat_example
    use rklib_module, wp => rk_module_rk
    use iso_c_binding, only: c_long_long
    implicit none

    interface
        function malloc_count() bind(c) result(k)
            import :: c_long_long
            integer(c_long_long) :: k
        end function
    end interface

    integer, parameter :: n = 64                    ! interior grid points
    real(wp), parameter :: dx = 1.0_wp/(n+1)
    real(wp), parameter :: h = 0.25_wp*dx**2        ! step size
    type(rkdp54_class) :: solver
    type(stepsize_class) :: fixed
    real(wp) :: u0(n), uf(n)
    integer :: i
    integer(c_long_long) :: m

    u0 = [(sin(acos(-1.0_wp)*i*dx), i = 1, n)]

    call fixed%initialize(fixed_step_mode=.true.)   ! no error control: exactly 10 steps
    call solver%initialize(n=n, f=rhs, stepsize_method=fixed)

    m = malloc_count()
    call solver%integrate(0.0_wp, u0, h, 10*h, uf)
    m = malloc_count() - m                          ! (read before print, which allocates)
    print '(a,i0)', 'mallocs in 10 steps: ', m

contains

    subroutine rhs(me, t, x, xdot)
        class(rk_class), intent(inout) :: me
        real(wp), intent(in) :: t
        real(wp), dimension(:), intent(in) :: x
        real(wp), dimension(:), intent(out) :: xdot
        integer :: j
        xdot(1) = (x(2) - 2*x(1))/dx**2
        do j = 2, n-1
            xdot(j) = (x(j+1) - 2*x(j) + x(j-1))/dx**2
        end do
        xdot(n) = (x(n-1) - 2*x(n))/dx**2
    end subroutine

end program
