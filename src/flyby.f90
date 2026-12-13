module flyby

    use constants, only: dp, pi

    implicit none

    ! Flyby orbit / Orbita de assistencia gravitacional

    type :: flyby_orbit

        real(dp) :: periapsis
        real(dp) :: eccentricity
        real(dp) :: semi_major_axis
        real(dp) :: impact_parameter
        real(dp) :: turning_angle
        real(dp) :: periapsis_speed
        real(dp) :: excess_speed

        real(dp) :: incoming_velocity(2)
        real(dp) :: outgoing_velocity(2)

    end type flyby_orbit


    ! Planetary encounter / Encontro planetario

    type :: encounter

        real(dp) :: periapsis
        real(dp) :: turn

        real(dp) :: excess_in
        real(dp) :: excess_out

        real(dp) :: impact_parameter
        real(dp) :: delta_v

        real(dp) :: position(2)
        real(dp) :: velocity_in(2)
        real(dp) :: velocity_out(2)

        logical :: feasible = .false.

    end type encounter

contains

    ! Direct flyby design
    ! Projeto direto da assistencia gravitacional

    subroutine design_flyby(mu,radius,altitude, &
                            v_infinity,direction,orbit)

        real(dp), intent(in) :: mu,radius,altitude
        real(dp), intent(in) :: v_infinity(2)

        integer, intent(in) :: direction

        type(flyby_orbit), intent(out) :: orbit

        real(dp) :: theta,c,s

        if (mu<=0.0_dp .or. radius<=0.0_dp &
            .or. altitude<0.0_dp) &
            error stop 'Invalid flyby parameters'

        if (abs(direction)/=1) &
            error stop 'Invalid flyby direction'

        ! Incoming velocity / Velocidade de chegada

        orbit%incoming_velocity = v_infinity

        orbit%excess_speed = norm2(v_infinity)

        if (orbit%excess_speed<=0.0_dp) &
            error stop 'Invalid excess velocity'

        ! Periapsis / Periastro

        orbit%periapsis = radius+altitude

        ! Hyperbolic geometry / Geometria hiperbolica

        orbit%eccentricity = 1.0_dp &
            +orbit%periapsis*orbit%excess_speed**2/mu

        orbit%semi_major_axis = &
            -mu/orbit%excess_speed**2

        ! Periapsis speed / Velocidade no periastro

        orbit%periapsis_speed = sqrt( &
            orbit%excess_speed**2 &
            +2.0_dp*mu/orbit%periapsis)

        ! Impact parameter / Parametro de impacto

        orbit%impact_parameter = &
            orbit%periapsis*orbit%periapsis_speed &
            /orbit%excess_speed

        ! Turning angle / Angulo de deflexao

        orbit%turning_angle = &
            2.0_dp*asin(1.0_dp/orbit%eccentricity)

        theta = direction*orbit%turning_angle

        c = cos(theta)
        s = sin(theta)

        ! Outgoing velocity / Velocidade de saida

        orbit%outgoing_velocity(1) = &
            c*v_infinity(1)-s*v_infinity(2)

        orbit%outgoing_velocity(2) = &
            s*v_infinity(1)+c*v_infinity(2)

    end subroutine design_flyby


    ! Inverse flyby design
    ! Projeto inverso da assistencia gravitacional

    function match_flyby(mu,rmin,rmax,vin,vout) result(f)

        real(dp), intent(in) :: mu,rmin,rmax
        real(dp), intent(in) :: vin(2),vout(2)

        type(encounter) :: f

        real(dp) :: lo,hi,r,angle
        real(dp) :: vi,vo,sgn,theta,nu
        real(dp) :: tangent(2)

        integer :: i

        vi = norm2(vin)

        vo = norm2(vout)

        if (min(mu,rmin,vi,vo)<=0.0_dp .or. &
            rmax<=rmin) return

        ! Required turning angle
        ! Angulo de deflexao necessario

        angle = atan2( &
            abs(vin(1)*vout(2)-vin(2)*vout(1)), &
            dot_product(vin,vout))

        ! Physical feasibility / Viabilidade fisica

        if (angle>turn_at(rmin) .or. &
            angle<turn_at(rmax)) return

        lo = rmin
        hi = rmax

        ! Periapsis search / Busca do periastro

        do i = 1,50

            r = (lo+hi)/2.0_dp

            if (turn_at(r)>angle) then

                lo = r

            else

                hi = r

            end if

        end do

        f%periapsis = (lo+hi)/2.0_dp

        f%turn = angle

        f%excess_in = vi

        f%excess_out = vo

        ! Impact parameter / Parametro de impacto

        f%impact_parameter = f%periapsis * &
            sqrt(1.0_dp+2.0_dp*mu/(f%periapsis*vi**2))

        ! Required periapsis maneuver
        ! Manobra necessaria no periastro

        f%delta_v = abs( &
            sqrt(vo**2+2.0_dp*mu/f%periapsis) &
            -sqrt(vi**2+2.0_dp*mu/f%periapsis))

        ! Encounter geometry / Geometria do encontro

        sgn = sign(1.0_dp, &
            vin(1)*vout(2)-vin(2)*vout(1))

        nu = acos(-1.0_dp/ &
            (1.0_dp+f%periapsis*vi**2/mu))

        theta = atan2(vin(2),vin(1))-sgn*(pi-nu)

        tangent = sgn*[-sin(theta),cos(theta)]

        f%position = f%periapsis * &
            [cos(theta),sin(theta)]

        f%velocity_in = &
            sqrt(vi**2+2.0_dp*mu/f%periapsis)*tangent

        f%velocity_out = &
            sqrt(vo**2+2.0_dp*mu/f%periapsis)*tangent

        f%feasible = .true.

    contains

        ! Turning angle / Angulo de deflexao

        function turn_at(rp) result(d)

            real(dp), intent(in) :: rp

            real(dp) :: d

            d = asin(1.0_dp/(1.0_dp+rp*vi**2/mu)) &
                +asin(1.0_dp/(1.0_dp+rp*vo**2/mu))

        end function turn_at

    end function match_flyby

end module flyby