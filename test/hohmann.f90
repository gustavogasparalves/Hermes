program test_hohmann

    use constants, only: dp, G, pi, AU, day
    use bodies, only: body
    use gravity, only: compute_accelerations
    use integrators, only: velocity_verlet
    use trajectory_design

    implicit none

    type(transfer) :: orbit
    type(body) :: system(2)

    real(dp), parameter :: M_sun = 1.98847e30_dp
    real(dp), parameter :: r_earth = AU
    real(dp), parameter :: r_mars = 2.2794e11_dp

    real(dp) :: mu, dt
    real(dp) :: final_position(3)
    real(dp) :: final_velocity(3)
    real(dp) :: expected_position(3)
    real(dp) :: position_error

    integer :: step, nsteps

    mu = G * M_sun

    ! Analytical solution / Solucao analitica
    call design_hohmann(mu, r_mars, r_earth, orbit)

    print *, "Hermes - Hohmann Transfer"
    print *, "Mars -> Earth"
    print *, "--------------------------------"

    print *, "Semi-major axis [AU]:", &
        orbit%semi_major_axis / AU

    print *, "Eccentricity:", orbit%eccentricity

    print *, "Transfer time [days]:", &
        orbit%duration / day

    print *, "Departure velocity [km/s]:", &
        orbit%departure_velocity / 1000.0_dp

    print *, "Arrival velocity [km/s]:", &
        orbit%arrival_velocity / 1000.0_dp

    print *, "Departure excess [km/s]:", &
        orbit%departure_excess / 1000.0_dp

    print *, "Arrival excess [km/s]:", &
        orbit%arrival_excess / 1000.0_dp

    print *, "Earth initial phase [deg]:", &
        orbit%phase_angle * 180.0_dp / pi

    ! Numerical reference system / Sistema de referencia
    system(1)%name = "Sun"
    system(1)%mass = M_sun

    system(2)%name = "Hermes"
    system(2)%mass = 102000.0_dp

    system(2)%position = [r_mars, 0.0_dp, 0.0_dp]

    system(2)%velocity = &
        [0.0_dp, orbit%departure_velocity, 0.0_dp]

    ! Time step / Passo temporal
    nsteps = ceiling(orbit%duration / 600.0_dp)

    dt = orbit%duration / real(nsteps, dp)

    call compute_accelerations(system)

    do step = 1, nsteps

        call velocity_verlet(system, dt)

    end do

    ! Numerical results / Resultados numericos
    final_position = system(2)%position &
                   - system(1)%position

    final_velocity = system(2)%velocity &
                   - system(1)%velocity

    expected_position = [-r_earth, 0.0_dp, 0.0_dp]

    position_error = norm2(final_position &
                         - expected_position)

    print *, "--------------------------------"
    print *, "Velocity Verlet validation"

    print *, "Time step [s]:", dt

    print *, "Final distance from Sun [AU]:", &
        norm2(final_position) / AU

    print *, "Final velocity [km/s]:", &
        norm2(final_velocity) / 1000.0_dp

    print *, "Position error [km]:", &
        position_error / 1000.0_dp

    if (position_error / r_earth > 1.0e-7_dp) then

        error stop "Hohmann validation failed."

    end if

    print *, "Validation passed."

end program test_hohmann