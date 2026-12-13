module departure

    use constants, only: dp, pi
    use orbital_mechanics, only: circular_velocity

    implicit none

    ! Escape orbit / Orbita de escape

    type :: escape_orbit

        real(dp) :: periapsis
        real(dp) :: excess_velocity
        real(dp) :: circular_speed
        real(dp) :: departure_speed
        real(dp) :: delta_v
        real(dp) :: eccentricity
        real(dp) :: semi_major_axis
        real(dp) :: asymptote_angle
        real(dp) :: periapsis_angle

        real(dp) :: position(3)
        real(dp) :: velocity(3)

    end type escape_orbit

    ! Capture orbit / Orbita de captura

    type :: capture_orbit

        real(dp) :: periapsis
        real(dp) :: excess_speed
        real(dp) :: delta_v

        real(dp) :: position(3)
        real(dp) :: velocity(3)
        real(dp) :: final_velocity(3)

    end type capture_orbit

contains

    ! Planetary escape / Escape planetario

    subroutine design_escape(mu,radius,altitude, &
                             v_infinity,orbit)

        real(dp), intent(in) :: mu,radius,altitude
        real(dp), intent(in) :: v_infinity(2)

        type(escape_orbit), intent(out) :: orbit

        real(dp) :: theta

        orbit%periapsis = radius+altitude

        orbit%excess_velocity = norm2(v_infinity)

        if (min(mu,radius,orbit%excess_velocity) &
            <=0.0_dp .or. altitude<0.0_dp) &
            error stop 'Invalid escape conditions'

        orbit%circular_speed = &
            circular_velocity(mu,orbit%periapsis)

        orbit%departure_speed = sqrt( &
            orbit%excess_velocity**2 &
            +2.0_dp*mu/orbit%periapsis)

        orbit%delta_v = orbit%departure_speed &
                       -orbit%circular_speed

        orbit%eccentricity = 1.0_dp &
            +orbit%periapsis &
            *orbit%excess_velocity**2/mu

        orbit%semi_major_axis = &
            -mu/orbit%excess_velocity**2

        orbit%asymptote_angle = &
            acos(-1.0_dp/orbit%eccentricity)

        theta = atan2(v_infinity(2),v_infinity(1)) &
                -orbit%asymptote_angle

        orbit%periapsis_angle = theta

        orbit%position = orbit%periapsis * &
            [cos(theta),sin(theta),0.0_dp]

        orbit%velocity = orbit%departure_speed * &
            [-sin(theta),cos(theta),0.0_dp]

    end subroutine design_escape


    ! Orbital capture / Captura orbital

    subroutine design_capture(mu,radius,altitude,vin,orbit)

        real(dp), intent(in) :: mu,radius,altitude
        real(dp), intent(in) :: vin(2)

        type(capture_orbit), intent(out) :: orbit

        real(dp) :: rp,w,e,nu,theta
        real(dp) :: tangent(3),vp,vc

        rp = radius+altitude

        w = norm2(vin)

        if (min(mu,radius,w)<=0.0_dp .or. &
            altitude<0.0_dp) &
            error stop 'Invalid capture conditions'

        e = 1.0_dp+rp*w*w/mu

        nu = acos(-1.0_dp/e)

        theta = atan2(vin(2),vin(1))-(pi-nu)

        tangent = [-sin(theta),cos(theta),0.0_dp]

        vp = sqrt(w*w+2.0_dp*mu/rp)

        vc = circular_velocity(mu,rp)

        orbit%periapsis = rp

        orbit%excess_speed = w

        orbit%position = rp * &
            [cos(theta),sin(theta),0.0_dp]

        orbit%velocity = vp*tangent

        orbit%final_velocity = vc*tangent

        orbit%delta_v = vp-vc

    end subroutine design_capture

end module departure