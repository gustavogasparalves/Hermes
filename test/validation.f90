program validation

    use constants, only: dp,G,pi
    use bodies, only: body
    use gravity, only: compute_accelerations
    use integrators, only: velocity_verlet

    implicit none

    ! Earth flyby / Assistencia gravitacional terrestre

    call check_flyby('Earth',5.9722e24_dp, &
        6371000.0_dp,48844035.75_dp,8984.45_dp)

    ! Mars flyby / Assistencia gravitacional marciana

    call check_flyby('Mars',6.4171e23_dp, &
        3389500.0_dp,7004434.10_dp,10456.12_dp)

    ! Final circular orbit / Orbita circular final

    call check_orbit()

contains

    subroutine check_flyby(name,mass,radius,rp,w)

        character(*), intent(in) :: name

        real(dp), intent(in) :: mass,radius,rp,w

        real(dp) :: mu,a,e,H,T,dt,err(3),v_err

        real(dp) :: ri(3),vi(3),rf(3),vf(3)

        real(dp) :: order(2),minr

        type(body) :: s(2)

        integer :: k,j,n

        mu = G*mass

        a = mu/w**2

        e = 1.0_dp+rp/a

        H = acosh((10.0_dp*rp/a+1.0_dp)/e)

        T = 2.0_dp*sqrt(a**3/mu)*(e*sinh(H)-H)

        ! Analytical solution / Solucao analitica

        call hyperbola(-H,a,e,mu,ri,vi)

        call hyperbola(H,a,e,mu,rf,vf)

        print *, name,' flyby: fixed initial conditions'

        ! Temporal refinement / Refinamento temporal

        do k = 1,3

            s = body()

            s(1)%mass = mass

            s(1)%radius = radius

            s(2)%position = ri

            s(2)%velocity = vi

            call compute_accelerations(s)

            n = ceiling(T/20.0_dp)*2**(k-1)

            dt = T/n

            minr = norm2(ri)

            do j = 1,n

                call velocity_verlet(s,dt)

                minr = min(minr,norm2(s(2)%position))

            end do

            if (minr<=radius) error stop 'Collision'

            err(k) = norm2(s(2)%position-rf)

            v_err = norm2(s(2)%velocity-vf)

            print '(A,F10.4,A,ES13.5,A,ES13.5)', &
                'dt [s] = ',dt, &
                '; position error [m] = ',err(k), &
                '; velocity error [m/s] = ',v_err

        end do

        ! Convergence order / Ordem de convergencia

        order = log(err(:2)/err(2:))/log(2.0_dp)

        print '(A,2F10.4)', &
            'Observed orders: ',order

        if (any(abs(order-2.0_dp)>0.2_dp)) &
            error stop 'Flyby convergence failed'

    end subroutine check_flyby


    ! Analytical hyperbolic solution
    ! Solucao analitica hiperbolica

    subroutine hyperbola(h,a,e,mu,r,v)

        real(dp), intent(in) :: h,a,e,mu

        real(dp), intent(out) :: r(3),v(3)

        real(dp) :: d

        r = a*[e-cosh(h), &
            sqrt(e*e-1.0_dp)*sinh(h),0.0_dp]

        d = sqrt(a**3/mu)*(e*cosh(h)-1.0_dp)

        v = a*[-sinh(h), &
            sqrt(e*e-1.0_dp)*cosh(h),0.0_dp]/d

    end subroutine hyperbola


    ! Circular orbit validation
    ! Validacao da orbita circular

    subroutine check_orbit()

        type(body) :: s(2)

        real(dp) :: mu,r,v,T,dt,err(3),order(2)

        integer :: k,j,n

        mu = G*5.9722e24_dp

        r = 6671000.0_dp

        v = sqrt(mu/r)

        T = 2.0_dp*pi*r/v

        print *, 'Earth circular orbit: fixed initial conditions'

        do k = 1,3

            s = body()

            s(1)%mass = 5.9722e24_dp

            s(2)%position = [r,0.0_dp,0.0_dp]

            s(2)%velocity = [0.0_dp,v,0.0_dp]

            call compute_accelerations(s)

            n = ceiling(T/10.0_dp)*2**(k-1)

            dt = T/n

            do j = 1,n

                call velocity_verlet(s,dt)

            end do

            err(k) = norm2( &
                s(2)%position-[r,0.0_dp,0.0_dp])

            print '(A,F10.4,A,ES13.5)', &
                'dt [s] = ',dt, &
                '; position error [m] = ',err(k)

        end do

        order = log(err(:2)/err(2:))/log(2.0_dp)

        print '(A,2F10.4)', &
            'Observed orders: ',order

        if (any(abs(order-2.0_dp)>0.2_dp)) &
            error stop 'Orbit convergence failed'

    end subroutine check_orbit

end program validation