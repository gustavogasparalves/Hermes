program test_earth_flyby

    use constants, only: dp, G, AU, pi
    use orbital_mechanics
    use trajectory_design
    use flyby, only: flyby_orbit, design_flyby

    implicit none

    type(transfer) :: hohmann
    type(flyby_orbit) :: encounter

    real(dp), parameter :: M_sun = 1.98847e30_dp
    real(dp), parameter :: M_earth = 5.9722e24_dp
    real(dp), parameter :: R_earth = 6371000.0_dp

    real(dp), parameter :: r_mars = 2.2794e11_dp
    real(dp), parameter :: altitude = 300000.0_dp

    real(dp) :: mu_sun, mu_earth
    real(dp) :: v_earth, v_inf(2)
    real(dp) :: v_out(2)

    real(dp) :: energy, h, a, e
    real(dp) :: perihelion, aphelion
    real(dp) :: error_v

    integer :: direction

    mu_sun = G*M_sun
    mu_earth = G*M_earth

    ! Incoming transfer / Transferencia de chegada
    call design_hohmann(mu_sun, r_mars, AU, hohmann)

    v_earth = circular_velocity(mu_sun, AU)

    ! Radial and tangential components
    ! Componentes radial e tangencial
    v_inf = [0.0_dp, hohmann%arrival_excess]

    print *, "Hermes - Earth Gravity Assist"
    print *, "--------------------------------"

    print *, "Flyby altitude [km]:", altitude/1000.0_dp

    print *, "Incoming excess [km/s]:", &
        norm2(v_inf)/1000.0_dp

    ! Test both flyby directions
    ! Testar os dois sentidos da passagem
    do direction = -1, 1, 2

        call design_flyby(mu_earth, R_earth, altitude, &
                          v_inf, direction, encounter)

        print *, "--------------------------------"
        print *, "Flyby direction:", direction

        print *, "Impact parameter [km]:", &
            encounter%impact_parameter/1000.0_dp

        print *, "Impact parameter [Earth radii]:", &
            encounter%impact_parameter/R_earth

        print *, "Eccentricity:", encounter%eccentricity

        print *, "Turning angle [deg]:", &
            encounter%turning_angle*180.0_dp/pi

        print *, "Periapsis speed [km/s]:", &
            encounter%periapsis_speed/1000.0_dp

        ! Conservation of excess speed
        ! Conservacao da velocidade de excesso
        error_v = abs(norm2(encounter%outgoing_velocity) &
                  - norm2(v_inf))/norm2(v_inf)

        if (error_v > 1.0e-12_dp) &
            error stop "Flyby validation failed."

        ! Heliocentric velocity
        ! Velocidade heliocentrica de saida
        v_out = encounter%outgoing_velocity &
              + [0.0_dp, v_earth]

        print *, "Outgoing radial velocity [km/s]:", &
            v_out(1)/1000.0_dp

        print *, "Outgoing tangential velocity [km/s]:", &
            v_out(2)/1000.0_dp

        print *, "Outgoing heliocentric speed [km/s]:", &
            norm2(v_out)/1000.0_dp

        ! New heliocentric orbit
        ! Nova orbita heliocentrica
        energy = 0.5_dp*dot_product(v_out, v_out) &
               - mu_sun/AU

        h = AU*v_out(2)

        e = sqrt(max(0.0_dp, &
            1.0_dp + 2.0_dp*energy*h**2/mu_sun**2))

        print *, "Heliocentric eccentricity:", e

        if (energy < 0.0_dp) then

            a = -mu_sun/(2.0_dp*energy)

            perihelion = a*(1.0_dp-e)
            aphelion = a*(1.0_dp+e)

            print *, "Semi-major axis [AU]:", a/AU
            print *, "Perihelion [AU]:", perihelion/AU
            print *, "Aphelion [AU]:", aphelion/AU
            print *, "Mars orbital radius [AU]:", r_mars/AU

            if (aphelion >= r_mars .and. &
                perihelion <= r_mars) then

                print *, "Mars orbital radius reachable."

            else

                print *, "Mars orbital radius NOT reachable."

            end if

        else

            print *, "Unbound heliocentric orbit."

        end if

        print *, "Flyby validation passed."

    end do

end program test_earth_flyby