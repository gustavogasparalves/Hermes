module simulation

    use constants, only: dp,G,day
    use bodies, only: body
    use ephemerides, only: ephemeris,planet_state
    use mission, only: mission_plan
    use trajectory_design, only: solve_lambert
    use orbital_mechanics, only: get_orbit, &
        orbit_elements,orbital_period
    use propulsion, only: circularization_delta_v

    implicit none

    private

    public :: simulate_mission

contains

    ! Continuous mission simulation
    ! Simulacao continua da missao

    subroutine simulate_mission(p,e,m,unit, &
        h_cruise,h_local,h_orbit,n_orbits)

        type(body), intent(in) :: p(:)

        type(ephemeris), intent(in) :: e

        type(mission_plan), intent(in) :: m

        integer, intent(in) :: unit,n_orbits

        real(dp), intent(in) :: h_cruise,h_local,h_orbit

        real(dp) :: s(4),target(4),back(4)

        real(dp) :: t0,tf,ta,tb,local,mu

        real(dp) :: rs(3),vs(3),rp(3),vp(3)

        real(dp) :: v(2),v2(2),offset(2)

        real(dp) :: incoming(2),outgoing(2)

        real(dp) :: dv,total,err,dr(2),w(2),period

        real(dp) :: min_alt(3),max_alt(3)

        integer :: leg,b

        logical :: ok

        type(orbit_elements) :: orb

        if (min(h_cruise,h_local,h_orbit)<=0 &
            .or. n_orbits<1) &
            error stop 'Invalid integration settings'

        mu = G*p(1)%mass

        local = 2*day

        total = m%launch%delta_v

        ! Departure from Mars / Partida de Marte

        call planet_state(e,3,0.0_dp,rp,vp)

        s = [rp(1:2)+m%launch%position(1:2), &
             vp(1:2)+m%launch%velocity(1:2)]

        write(unit,'(A)') &
            'leg,time,x,y,vx,vy,ex,ey,mx,my'

        print *, 'Launch delta-v [m/s]: ',total

        ! Interplanetary transfers
        ! Transferencias interplanetarias

        do leg = 1,3

            t0 = m%time(leg-1)

            tf = m%time(leg)

            ta = t0+local

            tb = tf-local

            if (ta>=tb) error stop 'Transfer too short'

            ! Target planet / Planeta de destino

            b = 3-mod(leg,2)

            call planet_state(e,b,tf,rp,vp)

            ! Encounter conditions
            ! Condicoes do encontro

            select case(leg)

            case(1)

                offset = m%earth%position

                incoming = m%earth%velocity_in

                outgoing = m%earth%velocity_out

            case(2)

                offset = m%mars%position

                incoming = m%mars%velocity_in

                outgoing = m%mars%velocity_out

            case(3)

                offset = m%capture%position(1:2)

                incoming = m%capture%velocity(1:2)

                outgoing = m%capture%final_velocity(1:2)

            end select

            target = [rp(1:2)+offset, &
                      vp(1:2)+incoming]

            min_alt = huge(1.0_dp)

            max_alt = -huge(1.0_dp)

            ! Planetary departure integration
            ! Integracao do afastamento planetario

            call advance(s,t0,ta,h_local,.true.,ok)

            if (.not.ok) error stop 'Departure collision'

            ! Determine the approach trajectory
            ! Determinar a trajetoria de aproximacao

            back = target

            call advance(back,tf,tb,h_local,.false.,ok)

            if (.not.ok) error stop 'Invalid approach'

            ! Initial Lambert estimate
            ! Estimativa inicial de Lambert

            call planet_state(e,1,ta,rs,vs)

            call planet_state(e,1,tb,rp,vp)

            call solve_lambert(mu, &
                s(1:2)-rs(1:2), &
                back(1:2)-rp(1:2), &
                tb-ta,v,v2,ok)

            if (.not.ok) &
                error stop 'Lambert correction failed'

            v = v+vs(1:2)

            ! Numerical trajectory correction
            ! Correcao numerica da trajetoria

            call target_position(s,ta,tb,back(1:2),v,ok)

            if (.not.ok) &
                error stop 'Midcourse targeting failed'

            dv = norm2(v-s(3:4))

            total = total+dv

            print *, 'Leg ',leg, &
                ' correction 1 [m/s]: ',dv

            ! Impulsive maneuver / Manobra impulsiva

            s(3:4) = v

            ! Cruise integration / Integracao em cruzeiro

            call advance(s,ta,tb,h_cruise,.true.,ok)

            if (.not.ok) error stop 'Cruise collision'

            ! Approach correction
            ! Correcao de aproximacao

            dv = norm2(back(3:4)-s(3:4))

            total = total+dv

            print *, 'Leg ',leg, &
                ' correction 2 [m/s]: ',dv

            s(3:4) = back(3:4)

            ! Planetary approach / Aproximacao planetaria

            call advance(s,tb,tf,h_local,.true.,ok)

            if (.not.ok) error stop 'Arrival collision'

            ! Encounter validation
            ! Validacao do encontro

            err = norm2(s(1:2)-target(1:2))

            print *, 'Leg ',leg, &
                ' targeting error [m]: ',err

            print *, 'Encounter altitude [km]: ', &
                (norm2(s(1:2) &
                -(target(1:2)-offset)) &
                -p(b)%radius)/1000.0_dp

            if (err>1000.0_dp) &
                error stop 'Arrival targeting failed'

            call planet_state(e,b,tf,rp,vp)

            dr = s(1:2)-rp(1:2)

            w = s(3:4)-vp(1:2)

            ! Gravity assist or orbital capture
            ! Assistencia gravitacional ou captura

            if (leg==3) then

                v = circularization_delta_v( &
                    G*p(b)%mass,dr,w,1)

            else

                v = outgoing-w

            end if

            dv = norm2(v)

            total = total+dv

            s(3:4) = s(3:4)+v

            print *, 'Leg ',leg, &
                ' encounter burn [m/s]: ',dv

        end do

        ! Final Earth orbit / Orbita terrestre final

        call get_orbit(G*p(2)%mass,dr, &
            s(3:4)-vp(1:2),orb)

        period = orbital_period( &
            G*p(2)%mass,orb%semi_major_axis)

        leg = 4

        min_alt = huge(1.0_dp)

        max_alt = -huge(1.0_dp)

        call advance(s,tf,tf+n_orbits*period, &
            h_orbit,.true.,ok)

        if (.not.ok) error stop 'Final orbit collision'

        ! Final orbital diagnostics
        ! Diagnosticos orbitais finais

        call planet_state(e,2, &
            tf+n_orbits*period,rp,vp)

        call get_orbit(G*p(2)%mass, &
            s(1:2)-rp(1:2), &
            s(3:4)-vp(1:2),orb)

        print *, 'Orbit minimum altitude [km]: ', &
            min_alt(2)/1000.0_dp

        print *, 'Orbit maximum altitude [km]: ', &
            max_alt(2)/1000.0_dp

        print *, 'Final eccentricity: ', &
            orb%eccentricity

        print *, 'Final periapsis altitude [km]: ', &
            (orb%periapsis-p(2)%radius)/1000.0_dp

        print *, 'Total delta-v [m/s]: ',total

        if (.not.orb%bound .or. &
            orb%periapsis<=p(2)%radius .or. &
            orb%eccentricity>0.01_dp) &
            error stop 'Final orbit failed'

        print *, 'Mission completed in impulsive model.'

    contains

        ! Spacecraft gravitational acceleration
        ! Aceleracao gravitacional da espaconave

        subroutine accel(t,r,a,alt)

            real(dp), intent(in) :: t,r(2)

            real(dp), intent(out) :: a(2),alt(3)

            real(dp) :: pos(3),vel(3),d(2),rr

            integer :: j

            a = 0.0_dp

            do j = 1,3

                call planet_state(e,j,t,pos,vel)

                d = pos(1:2)-r

                rr = norm2(d)

                alt(j) = rr-p(j)%radius

                a = a+G*p(j)%mass*d &
                    /max(rr,1.0_dp)**3

            end do

        end subroutine accel


        ! Velocity Verlet integration
        ! Integracao por Velocity Verlet

        subroutine advance(x,start,finish,hmax,save,valid)

            real(dp), intent(inout) :: x(4)

            real(dp), intent(in) :: start,finish,hmax

            logical, intent(in) :: save

            logical, intent(out) :: valid

            real(dp) :: h,t,a(2),an(2),alt(3)

            integer :: j,n,stride

            n = max(1,ceiling(abs(finish-start)/hmax))

            h = (finish-start)/n

            stride = max(1,nint( &
                merge(60.0_dp,21600.0_dp, &
                hmax<100.0_dp)/abs(h)))

            call accel(start,x(1:2),a,alt)

            valid = .false.

            if (minval(alt)<=0.0_dp) return

            if (save) then

                min_alt = min(min_alt,alt)

                max_alt = max(max_alt,alt)

                call output_state(start,x)

            end if

            do j = 1,n

                t = start+j*h

                ! Position / Posicao

                x(1:2) = x(1:2)+h*x(3:4) &
                    +0.5_dp*h*h*a

                ! New acceleration / Nova aceleracao

                call accel(t,x(1:2),an,alt)

                ! Collision detection
                ! Deteccao de colisao

                if (minval(alt)<=0.0_dp) return

                ! Velocity / Velocidade

                x(3:4) = x(3:4) &
                    +0.5_dp*h*(a+an)

                a = an

                if (save) then

                    min_alt = min(min_alt,alt)

                    max_alt = max(max_alt,alt)

                    if (mod(j,stride)==0 .or. j==n) &
                        call output_state(t,x)

                end if

            end do

            valid = .true.

        end subroutine advance


        ! Differential trajectory correction
        ! Correcao diferencial da trajetoria

        subroutine target_position(x,start,finish, &
                                   rgoal,v,valid)

            real(dp), intent(in) :: x(4)

            real(dp), intent(in) :: start,finish,rgoal(2)

            real(dp), intent(inout) :: v(2)

            logical, intent(out) :: valid

            real(dp) :: y(4),yp(4),ym(4),f(2)

            real(dp) :: jac(2,2),delta(2),det,d,vc(2)

            integer :: i,j,k

            logical :: good

            valid = .false.

            d = 0.02_dp

            do i = 1,15

                y = [x(1:2),v]

                call advance(y,start,finish, &
                    h_cruise,.false.,good)

                if (.not.good) return

                f = y(1:2)-rgoal

                ! Numerical convergence
                ! Convergencia numerica

                if (norm2(f)<0.01_dp) then

                    valid = .true.

                    return

                end if

                ! Jacobian by finite differences
                ! Jacobiana por diferencas finitas

                do j = 1,2

                    yp = [x(1:2),v]

                    ym = yp

                    yp(j+2) = yp(j+2)+d

                    ym(j+2) = ym(j+2)-d

                    call advance(yp,start,finish, &
                        h_cruise,.false.,good)

                    if (.not.good) return

                    call advance(ym,start,finish, &
                        h_cruise,.false.,good)

                    if (.not.good) return

                    jac(:,j) = &
                        (yp(1:2)-ym(1:2))/(2.0_dp*d)

                end do

                det = jac(1,1)*jac(2,2) &
                      -jac(1,2)*jac(2,1)

                if (abs(det)<1.0_dp) return

                ! Newton correction / Correcao de Newton

                delta = [ &
                    jac(2,2)*f(1)-jac(1,2)*f(2), &
                    -jac(2,1)*f(1)+jac(1,1)*f(2)]/det

                ! Damping / Amortecimento

                do k = 0,10

                    vc = v-delta/(2.0_dp**k)

                    y = [x(1:2),vc]

                    call advance(y,start,finish, &
                        h_cruise,.false.,good)

                    if (good) then

                        if (norm2(y(1:2)-rgoal) &
                            <norm2(f)) exit

                    end if

                end do

                if (k>10) return

                v = vc

            end do

        end subroutine target_position


        ! Export heliocentric states
        ! Exportar estados heliocentricos

        subroutine output_state(t,x)

            real(dp), intent(in) :: t,x(4)

            real(dp) :: r1(3),v1(3)

            real(dp) :: r2(3),v2(3)

            real(dp) :: r3(3),v3(3)

            call planet_state(e,1,t,r1,v1)

            call planet_state(e,2,t,r2,v2)

            call planet_state(e,3,t,r3,v3)

            write(unit,'(I0,9(",",ES24.16E3))') &
                leg,t, &
                x(1:2)-r1(1:2), &
                x(3:4)-v1(1:2), &
                r2(1:2)-r1(1:2), &
                r3(1:2)-r1(1:2)

        end subroutine output_state

    end subroutine simulate_mission

end module simulation