module mission

    use constants, only: dp,G,AU,day

    use bodies, only: body

    use ephemerides, only: ephemeris,planet_state

    use trajectory_design, only: solve_lambert

    use orbital_mechanics, only: orbit_elements,get_orbit

    use flyby, only: encounter,match_flyby

    use departure, only: escape_orbit,design_escape, &
                         capture_orbit,design_capture

    implicit none

    private

    public :: mission_plan,plan_mission

    ! Mission data / Dados da missao

    type :: mission_plan

        ! Encounter times / Instantes dos encontros

        real(dp) :: time(0:3)

        ! Planetary states / Estados planetarios

        real(dp) :: r(2,0:3)
        real(dp) :: vp(2,0:3)

        ! Transfer velocities
        ! Velocidades de transferencia

        real(dp) :: vin(2,3)
        real(dp) :: vout(2,3)

        ! Mission events / Eventos da missao

        type(escape_orbit) :: launch

        type(encounter) :: earth
        type(encounter) :: mars

        type(capture_orbit) :: capture

        ! Optimization / Otimizacao

        real(dp) :: cost = huge(1.0_dp)

        logical :: feasible = .false.

    end type mission_plan

contains

    ! Complete mission planning
    ! Planejamento completo da missao

    subroutine plan_mission(planets,table,tmin,tmax, &
                            grid,alt_e,alt_m,best)

        type(body), intent(in) :: planets(:)

        type(ephemeris), intent(in) :: table

        real(dp), intent(in) :: tmin,tmax,grid

        real(dp), intent(in) :: alt_e,alt_m

        type(mission_plan), intent(out) :: best

        type(mission_plan) :: p

        type(orbit_elements) :: orb

        real(dp) :: mu,me,mm

        real(dp) :: re,rm,emax,mmax

        real(dp) :: te,tm,tf,h

        integer :: i,j,k,pass,nb

        logical :: ok

        ! Input validation / Validacao das entradas

        if (size(planets)/=3) &
            error stop 'Expected Sun, Earth and Mars'

        if (tmin<=0.0_dp .or. tmax<tmin .or. &
            grid<=0.0_dp) &
            error stop 'Invalid search range'

        if (min(alt_e,alt_m)<0.0_dp) &
            error stop 'Invalid altitude'

        if (3.0_dp*tmax>table%duration) &
            error stop 'Ephemeris too short'

        ! Gravitational parameters
        ! Parametros gravitacionais

        mu = G*planets(1)%mass

        me = G*planets(2)%mass

        mm = G*planets(3)%mass

        ! Minimum periapsis radius
        ! Raio minimo do periastro

        re = planets(2)%radius+alt_e

        rm = planets(3)%radius+alt_m

        ! Maximum local flyby radius
        ! Raio maximo da aproximacao local

        emax = 0.1_dp*AU*(me/mu)**0.4_dp

        mmax = 0.1_dp * &
            norm2(planets(3)%position &
            -planets(1)%position)*(mm/mu)**0.4_dp

        best%feasible = .false.

        best%cost = huge(1.0_dp)

        nb = int((tmax-tmin)/grid)

        ! Global grid search
        ! Busca global em malha

        do i = 0,nb

            do j = 0,nb

                do k = 0,nb

                    call evaluate([ &
                        tmin+i*grid, &
                        tmin+j*grid, &
                        tmin+k*grid])

                end do

            end do

        end do

        if (.not.best%feasible) return

        ! Local refinement / Refinamento local

        h = grid

        do pass = 1,5

            te = best%time(1)

            tm = best%time(2)-te

            tf = best%time(3)-best%time(2)

            h = h/4.0_dp

            do i = -4,4

                do j = -4,4

                    do k = -4,4

                        call evaluate([ &
                            te+i*h, &
                            tm+j*h, &
                            tf+k*h])

                    end do

                end do

            end do

        end do

    contains

        ! Evaluate candidate trajectory
        ! Avaliar trajetoria candidata

        subroutine evaluate(d)

            real(dp), intent(in) :: d(3)

            real(dp) :: r(3),v(3)

            real(dp) :: rs(3),vs(3)

            real(dp) :: w(2)

            integer :: b,idx

            if (minval(d)<tmin .or. &
                maxval(d)>tmax) return

            ! Encounter times
            ! Instantes dos encontros

            p%time = [0.0_dp,d(1), &
                      d(1)+d(2),sum(d)]

            ! Future planetary states
            ! Estados futuros dos planetas

            do b = 0,3

                idx = 3-mod(b,2)

                call planet_state(table,idx, &
                    p%time(b),r,v)

                call planet_state(table,1, &
                    p%time(b),rs,vs)

                p%r(:,b) = r(1:2)-rs(1:2)

                p%vp(:,b) = v(1:2)-vs(1:2)

            end do

            ! Solve all three interplanetary legs
            ! Resolver as tres transferencias

            do b = 1,3

                call solve_lambert(mu, &
                    p%r(:,b-1),p%r(:,b),d(b), &
                    p%vin(:,b),p%vout(:,b),ok)

                if (.not.ok) return

                ! Heliocentric orbit
                ! Orbita heliocentrica

                call get_orbit(mu,p%r(:,b-1), &
                    p%vin(:,b),orb)

                if (orb%periapsis<0.35_dp*AU) return

            end do

            ! First gravity assist: Earth
            ! Primeira assistencia: Terra

            p%earth = match_flyby(me,re,emax, &
                p%vout(:,1)-p%vp(:,1), &
                p%vin(:,2)-p%vp(:,1))

            if (.not.p%earth%feasible) return

            ! Second gravity assist: Mars
            ! Segunda assistencia: Marte

            p%mars = match_flyby(mm,rm,mmax, &
                p%vout(:,2)-p%vp(:,2), &
                p%vin(:,3)-p%vp(:,2))

            if (.not.p%mars%feasible) return

            ! Departure from Mars
            ! Partida de Marte

            w = p%vin(:,1)-p%vp(:,0)

            if (norm2(w)<=0.0_dp) return

            call design_escape(mm,planets(3)%radius, &
                alt_m,w,p%launch)

            ! Final Earth capture
            ! Captura terrestre final

            w = p%vout(:,3)-p%vp(:,3)

            if (norm2(w)<=0.0_dp) return

            call design_capture(me,planets(2)%radius, &
                alt_e,w,p%capture)

            ! Total impulsive delta-v
            ! Delta-v impulsivo total

            p%cost = p%launch%delta_v &
                    +p%earth%delta_v &
                    +p%mars%delta_v &
                    +p%capture%delta_v

            p%feasible = .true.

            ! Keep best solution
            ! Armazenar melhor solucao

            if (p%cost<best%cost) then

                best = p

            end if

        end subroutine evaluate

    end subroutine plan_mission

end module mission