! One period of the Arenstorf orbit (Hairer, Norsett & Wanner, Solving ODEs I, Sec. II.0),
! integrated adaptively with rkdp54. The orbit is closed: the final state equals the initial one.
program arenstorf
    use rklib_module, wp => rk_module_rk
    use iso_c_binding, only: c_long_long
    implicit none
    interface
        integer(c_long_long) function malloc_count() bind(c)
            import :: c_long_long
        end function
    end interface
    real(wp), parameter :: mu = 0.012277471_wp, mu1 = 1 - mu, T = 17.0652165601579625588917206249_wp
    real(wp), parameter :: x0(4) = [0.994_wp, 0.0_wp, 0.0_wp, -2.00158510637908252240537862224_wp]
    integer, parameter :: nrep = 1000
    type(rkdp54_class) :: solver
    real(wp) :: xf(4)
    integer :: k, steps
    integer(c_long_long) :: m, c0, c1, rate

    call solver%initialize(n=4, f=rhs, rtol=[1.0e-10_wp], atol=[1.0e-10_wp])
    m = malloc_count()
    call system_clock(c0, rate)
    do k = 1, nrep
        call solver%integrate(0.0_wp, x0, 0.0_wp, T, xf)   ! h=0: automatic initial step
    end do
    call system_clock(c1)
    m = malloc_count() - m                                  ! (read before print, which allocates)
    call solver%info(steps)
    print '(a,i0,a,es8.2,a,i0,a,f0.1,a)', 'steps: ', steps, ', orbit error: ', maxval(abs(xf - x0)), &
        ', mallocs/call: ', m/nrep, ', time/call: ', 1e6*real(c1 - c0)/rate/nrep, ' us'
contains
    subroutine rhs(me, t, x, xdot)
        class(rk_class), intent(inout) :: me
        real(wp), intent(in) :: t, x(:)
        real(wp), intent(out) :: xdot(:)
        real(wp) :: r1, r2, d1, d2
        r1 = (x(1) + mu)**2 + x(2)**2;  d1 = r1*sqrt(r1)    ! Earth
        r2 = (x(1) - mu1)**2 + x(2)**2; d2 = r2*sqrt(r2)    ! Moon
        xdot = [x(3), x(4), x(1) + 2*x(4) - mu1*(x(1) + mu)/d1 - mu*(x(1) - mu1)/d2, &
                            x(2) - 2*x(3) - mu1*x(2)/d1 - mu*x(2)/d2]
    end subroutine
end program
