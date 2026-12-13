module orbital_mechanics

    use constants, only: dp, pi

    implicit none

    type :: orbit_elements

        real(dp) :: energy
        real(dp) :: angular_momentum
        real(dp) :: eccentricity
        real(dp) :: semi_major_axis
        real(dp) :: periapsis
        real(dp) :: apoapsis

        logical :: bound

    end type orbit_elements

contains

    ! Circular velocity / Velocidade circular

    pure function circular_velocity(mu,r) result(v)

        real(dp), intent(in) :: mu,r
        real(dp) :: v

        v = sqrt(mu/r)

    end function circular_velocity


    ! Escape velocity / Velocidade de escape

    pure function escape_velocity(mu,r) result(v)

        real(dp), intent(in) :: mu,r
        real(dp) :: v

        v = sqrt(2.0_dp*mu/r)

    end function escape_velocity


    ! Vis-viva equation / Equacao de vis-viva

    pure function vis_viva(mu,r,a) result(v)

        real(dp), intent(in) :: mu,r,a
        real(dp) :: v

        v = sqrt(mu*(2.0_dp/r-1.0_dp/a))

    end function vis_viva


    ! Orbital period / Periodo orbital

    pure function orbital_period(mu,a) result(t)

        real(dp), intent(in) :: mu,a
        real(dp) :: t

        t = 2.0_dp*pi*sqrt(a**3/mu)

    end function orbital_period


    ! Mean motion / Movimento medio

    pure function mean_motion(mu,a) result(n)

        real(dp), intent(in) :: mu,a
        real(dp) :: n

        n = sqrt(mu/a**3)

    end function mean_motion


    ! Osculating planar orbit / Orbita osculadora plana

    subroutine get_orbit(mu,r,v,orbit)

        real(dp), intent(in) :: mu,r(2),v(2)

        type(orbit_elements), intent(out) :: orbit

        real(dp) :: d,h,evec(2)

        d = norm2(r)

        if (mu<=0.0_dp .or. d<=0.0_dp) &
            error stop 'Invalid orbital state'

        ! Specific angular momentum
        ! Momento angular especifico

        h = r(1)*v(2)-r(2)*v(1)

        ! Eccentricity vector / Vetor excentricidade

        evec = ((dot_product(v,v)-mu/d)*r &
               -dot_product(r,v)*v)/mu

        ! Specific energy / Energia especifica

        orbit%energy = 0.5_dp*dot_product(v,v)-mu/d

        orbit%angular_momentum = h

        orbit%eccentricity = norm2(evec)

        orbit%bound = orbit%energy < 0.0_dp

        ! Periapsis / Periastro

        orbit%periapsis = h*h / &
            (mu*(1.0_dp+orbit%eccentricity))

        orbit%semi_major_axis = huge(1.0_dp)

        orbit%apoapsis = -1.0_dp

        if (orbit%energy /= 0.0_dp) then

            orbit%semi_major_axis = &
                -mu/(2.0_dp*orbit%energy)

        end if

        ! Apoapsis exists only for bound orbits
        ! Apoastro existe apenas para orbitas ligadas

        if (orbit%bound) then

            orbit%apoapsis = orbit%semi_major_axis &
                *(1.0_dp+orbit%eccentricity)

        end if

    end subroutine get_orbit

end module orbital_mechanics