module trajectory_design

    use constants, only: dp,pi,AU

    use orbital_mechanics, only: orbital_period, &
        vis_viva,circular_velocity,mean_motion

    implicit none

    ! Orbital transfer / Transferencia orbital

    type :: transfer

        real(dp) :: semi_major_axis
        real(dp) :: eccentricity
        real(dp) :: duration

        real(dp) :: departure_velocity
        real(dp) :: arrival_velocity

        real(dp) :: departure_excess
        real(dp) :: arrival_excess

        real(dp) :: phase_angle

    end type transfer

contains

    ! Hohmann transfer / Transferencia de Hohmann

    subroutine design_hohmann(mu,r1,r2,orbit)

        real(dp), intent(in) :: mu,r1,r2

        type(transfer), intent(out) :: orbit

        if (mu<=0.0_dp .or. &
            r1<=0.0_dp .or. r2<=0.0_dp) &
            error stop 'Invalid orbital parameters'

        ! Orbital geometry / Geometria orbital

        orbit%semi_major_axis = (r1+r2)/2.0_dp

        orbit%eccentricity = abs(r2-r1)/(r1+r2)

        ! Transfer time / Tempo de transferencia

        orbit%duration = orbital_period( &
            mu,orbit%semi_major_axis)/2.0_dp

        ! Transfer velocities
        ! Velocidades de transferencia

        orbit%departure_velocity = vis_viva( &
            mu,r1,orbit%semi_major_axis)

        orbit%arrival_velocity = vis_viva( &
            mu,r2,orbit%semi_major_axis)

        ! Hyperbolic excess speeds
        ! Velocidades de excesso hiperbolico

        orbit%departure_excess = abs( &
            orbit%departure_velocity &
            -circular_velocity(mu,r1))

        orbit%arrival_excess = abs( &
            orbit%arrival_velocity &
            -circular_velocity(mu,r2))

        ! Initial phase angle
        ! Angulo de fase inicial

        orbit%phase_angle = pi &
            -mean_motion(mu,r2)*orbit%duration

        orbit%phase_angle = modulo( &
            orbit%phase_angle+pi,2.0_dp*pi)-pi

    end subroutine design_hohmann


    ! Lambert problem / Problema de Lambert
    ! Prograde, zero-revolution transfer

    subroutine solve_lambert(mu,r1,r2,dt,v1,v2,ok)

        real(dp), intent(in) :: mu,r1(2),r2(2),dt

        real(dp), intent(out) :: v1(2),v2(2)

        logical, intent(out) :: ok

        real(dp) :: x(2),w(2),d1,d2

        real(dp) :: cosd,a,tu,vu,goal

        real(dp) :: lo,hi,z,y,t,f,g,gd

        integer :: i

        logical :: valid

        ok = .false.

        v1 = 0.0_dp
        v2 = 0.0_dp

        if (mu<=0.0_dp .or. dt<=0.0_dp) return

        ! Canonical units / Unidades canonicas

        tu = sqrt(AU**3/mu)

        vu = AU/tu

        x = r1/AU

        w = r2/AU

        d1 = norm2(x)

        d2 = norm2(w)

        if (min(d1,d2)<=0.0_dp) return

        ! Transfer angle / Angulo de transferencia

        cosd = max(-1.0_dp,min(1.0_dp, &
            dot_product(x,w)/(d1*d2)))

        if (abs(x(1)*w(2)-x(2)*w(1)) &
            <1.e-10_dp*d1*d2) return

        a = sign(sqrt(d1*d2*(1.0_dp+cosd)), &
            x(1)*w(2)-x(2)*w(1))

        goal = dt/tu

        ! Universal variable interval
        ! Intervalo da variavel universal

        hi = 4.0_dp*pi*pi-1.e-5_dp

        lo = -1.0_dp

        do i = 1,12

            call tof(lo,d1,d2,a,y,t,valid)

            if (.not.valid .or. t<goal) exit

            lo = 2.0_dp*lo

        end do

        if (valid .and. t>=goal) return

        ! Solve time-of-flight equation
        ! Resolver equacao do tempo de voo

        do i = 1,70

            z = (lo+hi)/2.0_dp

            call tof(z,d1,d2,a,y,t,valid)

            if (.not.valid .or. t<goal) then

                lo = z

            else

                hi = z

            end if

            if (valid .and. &
                abs(t-goal)<1.e-11_dp) exit

        end do

        if (.not.valid .or. &
            abs(t-goal)>1.e-8_dp) return

        ! Lagrange coefficients
        ! Coeficientes de Lagrange

        f = 1.0_dp-y/d1

        g = a*sqrt(y)

        gd = 1.0_dp-y/d2

        if (abs(g)<1.e-12_dp) return

        ! Departure and arrival velocities
        ! Velocidades de partida e chegada

        v1 = (w-f*x)/g*vu

        v2 = (gd*w-x)/g*vu

        ok = .true.

    end subroutine solve_lambert


    ! Universal time of flight
    ! Tempo de voo universal

    subroutine tof(z,r1,r2,a,y,t,ok)

        real(dp), intent(in) :: z,r1,r2,a

        real(dp), intent(out) :: y,t

        logical, intent(out) :: ok

        real(dp) :: c,s,q

        ok = .false.

        t = 0.0_dp

        y = 0.0_dp

        ! Stumpff functions / Funcoes de Stumpff

        if (abs(z)<1.e-4_dp) then

            c = 0.5_dp-z/24.0_dp &
                +z*z/720.0_dp-z**3/40320.0_dp

            s = 1.0_dp/6.0_dp-z/120.0_dp &
                +z*z/5040.0_dp-z**3/362880.0_dp

        else if (z>0.0_dp) then

            q = sqrt(z)

            c = (1.0_dp-cos(q))/z

            s = (q-sin(q))/q**3

        else

            q = sqrt(-z)

            c = (cosh(q)-1.0_dp)/(-z)

            s = (sinh(q)-q)/q**3

        end if

        if (c<=0.0_dp) return

        y = r1+r2+a*(z*s-1.0_dp)/sqrt(c)

        if (y<=0.0_dp) return

        t = (y/c)**1.5_dp*s+a*sqrt(y)

        ok = t>0.0_dp

    end subroutine tof

end module trajectory_design