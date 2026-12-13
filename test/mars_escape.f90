program test_mars_escape

    use constants, only: dp, G, AU, pi, day
    use bodies, only: body
    use gravity, only: compute_accelerations
    use integrators, only: velocity_verlet
    use trajectory_design
    use departure

    implicit none

    type(transfer) :: hohmann
    type(escape_orbit) :: escape
    type(body) :: system(2)

    real(dp), parameter :: M_sun = 1.98847e30_dp
    real(dp), parameter :: M_mars = 6.4171e23_dp
    real(dp), parameter :: R_mars = 3389500.0_dp

    real(dp), parameter :: r_mars_orbit = 2.2794e11_dp
    real(dp), parameter :: altitude = 300000.0_dp
    real(dp), parameter :: dt = 2.0_dp

    real(dp) :: mu_sun, mu_mars
    real(dp) :: v_inf(2)
    real(dp) :: r_soi, distance
    real(dp) :: position(3), velocity(3)
    real(dp) :: energy, numerical_excess
    real(dp) :: relative_error, time

    integer :: step

    mu_sun = G*M_sun
    mu_mars = G*M_mars

    ! Hohmann transfer / Transferencia de Hohmann
    call design_hohmann(mu_sun, r_mars_orbit, AU, hohmann)

    ! Retrograde excess direction / Direcao do excesso
    v_inf = [0.0_dp, -hohmann%departure_excess]

    call design_escape(mu_mars, R_mars, altitude, &
                       v_inf, escape)

    ! Sphere of influence / Esfera de influencia
    r_soi = r_mars_orbit * &
        (M_mars/M_sun)**0.4_dp

    print *, "Hermes - Mars Departure"
    print *, "--------------------------------"

    print *, "Parking altitude [km]:", altitude/1000.0_dp

    print *, "Circular speed [km/s]:", &
        escape%circular_speed/1000.0_dp

    print *, "Departure speed [km/s]:", &
        escape%departure_speed/1000.0_dp

    print *, "Required delta-v [km/s]:", &
        escape%delta_v/1000.0_dp

    print *, "Hyperbolic excess [km/s]:", &
        escape%excess_velocity/1000.0_dp

    print *, "Eccentricity:", escape%eccentricity

    print *, "Departure angle [deg]:", &
        modulo(escape%periapsis_angle*180.0_dp/pi, &
               360.0_dp)

    print *, "Sphere of influence [km]:", &
        r_soi/1000.0_dp

    ! Numerical system / Sistema numerico
    system(1)%name = "Mars"
    system(1)%mass = M_mars
    system(1)%radius = R_mars

    system(2)%name = "Hermes"
    system(2)%mass = 102000.0_dp

    system(2)%position = escape%position
    system(2)%velocity = escape%velocity

    call compute_accelerations(system)

    distance = escape%periapsis
    step = 0

    ! Numerical escape / Escape numerico
    do while (distance < r_soi)

        call velocity_verlet(system, dt)

        step = step + 1

        position = system(2)%position &
                 - system(1)%position

        distance = norm2(position)

        if (distance <= R_mars) &
            error stop "Collision with Mars."

        if (step*dt > 10.0_dp*day) &
            error stop "Escape time limit exceeded."

    end do

    time = step*dt

    velocity = system(2)%velocity &
             - system(1)%velocity

    ! Specific orbital energy / Energia especifica
    energy = 0.5_dp*dot_product(velocity, velocity) &
           - mu_mars/distance

    if (energy <= 0.0_dp) &
        error stop "Escape validation failed."

    numerical_excess = sqrt(2.0_dp*energy)

    relative_error = &
        abs(numerical_excess-escape%excess_velocity) &
        / escape%excess_velocity

    print *, "--------------------------------"
    print *, "Numerical validation"

    print *, "Escape time [days]:", time/day

    print *, "SOI velocity [km/s]:", &
        norm2(velocity)/1000.0_dp

    print *, "Numerical excess [km/s]:", &
        numerical_excess/1000.0_dp

    print *, "Relative error:", relative_error

    if (relative_error > 1.0e-4_dp) &
        error stop "Escape validation failed."

    print *, "Validation passed."

end program test_mars_escape