program hermes

    use constants, only: dp,day

    use bodies, only: body

    use initial_conditions, only: load_bodies

    use ephemerides, only: ephemeris, &
        initialize_planets,build_ephemerides

    use mission, only: mission_plan,plan_mission

    use simulation, only: simulate_mission

    use diagnostics, only: analyze_mission

    implicit none

    type(body), allocatable :: planets(:)

    type(ephemeris) :: table

    type(mission_plan) :: plan

    real(dp) :: tmin_days,tmax_days,grid_days

    real(dp) :: earth_alt_km,mars_alt_km

    real(dp) :: ephemeris_step,cruise_step

    real(dp) :: local_step,orbit_step

    integer :: final_orbits,u,ios,i

    character(len=256) :: msg

    namelist /mission_settings/ &
        tmin_days,tmax_days,grid_days, &
        earth_alt_km,mars_alt_km, &
        ephemeris_step,cruise_step, &
        local_step,orbit_step,final_orbits

    ! Default settings / Configuracoes padrao

    tmin_days = 80

    tmax_days = 620

    grid_days = 20

    earth_alt_km = 300

    mars_alt_km = 250

    ephemeris_step = 3600

    cruise_step = 900

    local_step = 5

    orbit_step = 2.5_dp

    final_orbits = 5

    ! Read settings / Leitura das configuracoes

    open(newunit=u,file='input/mission.nml', &
        status='old',action='read', &
        iostat=ios,iomsg=msg)

    if (ios/=0) then

        print *, trim(msg)

        error stop 'Cannot open mission settings'

    end if

    read(u,nml=mission_settings,iostat=ios,iomsg=msg)

    close(u)

    if (ios/=0) then

        print *, trim(msg)

        error stop 'Invalid mission settings'

    end if

    ! Input validation / Validacao das entradas

    if (min(tmin_days,grid_days, &
        earth_alt_km,mars_alt_km, &
        ephemeris_step,cruise_step, &
        local_step,orbit_step)<=0 &
        .or. tmax_days<tmin_days &
        .or. final_orbits<1) &
        error stop 'Invalid input parameters'

    ! Load bodies / Carregar corpos

    call load_bodies('input/bodies.dat',planets)

    if (size(planets)/=3) &
        error stop 'Expected Sun, Earth and Mars'

    call initialize_planets(planets)

    print *, 'Hermes - Rich Purnell Mission'

    ! Ephemerides / Efemerides

    print *, 'Computing planetary ephemerides...'

    call build_ephemerides(planets, &
        (3*tmax_days+2+final_orbits)*day, &
        ephemeris_step,table)

    ! Mission planning / Planejamento da missao

    print *, 'Planning Mars - Earth - Mars - Earth...'

    call plan_mission(planets,table, &
        tmin_days*day,tmax_days*day,grid_days*day, &
        earth_alt_km*1000.0_dp, &
        mars_alt_km*1000.0_dp,plan)

    if (.not.plan%feasible) &
        error stop 'No feasible plan found'

    ! Mission information / Informacoes da missao

    do i = 1,3

        print '(A,I0,A,F12.5)', &
            'Leg ',i,' duration [days]: ', &
            (plan%time(i)-plan%time(i-1))/day

    end do

    print '(A,F12.5)', &
        'Capture time [days]: ',plan%time(3)/day

    ! Continuous integration / Integracao continua

    print *, 'Integrating continuous trajectory...'

    open(newunit=u,file='output/mission.csv', &
        status='replace',action='write')

    call simulate_mission(planets,table,plan,u, &
        cruise_step,local_step,orbit_step,final_orbits)

    close(u)

    ! Mission diagnostics / Diagnosticos da missao

    call analyze_mission(planets,table,plan)

    print *, '--------------------------------'

    print *, 'Trajectory saved in output/mission.csv'

    print *, 'Diagnostics saved in output/mission_diagnostics.csv'

end program hermes