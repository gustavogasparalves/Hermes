module diagnostics

    use constants, only: dp,G
    use bodies, only: body

    implicit none

contains

    ! System invariants / Invariantes do sistema

    subroutine compute_invariants(system,kinetic,potential, &
                                  momentum,angular_momentum)

        type(body), intent(in) :: system(:)

        real(dp), intent(out) :: kinetic,potential
        real(dp), intent(out) :: momentum(3)
        real(dp), intent(out) :: angular_momentum(3)

        real(dp) :: dr(3),r

        integer :: i,j,n

        n = size(system)

        kinetic = 0.0_dp
        potential = 0.0_dp
        momentum = 0.0_dp
        angular_momentum = 0.0_dp

        do i = 1,n

            ! Kinetic energy / Energia cinetica

            kinetic = kinetic+0.5_dp*system(i)%mass &
                *dot_product(system(i)%velocity, &
                             system(i)%velocity)

            ! Linear momentum / Momento linear

            momentum = momentum &
                +system(i)%mass*system(i)%velocity

            ! Angular momentum / Momento angular

            angular_momentum = angular_momentum &
                +system(i)%mass &
                *cross_product(system(i)%position, &
                               system(i)%velocity)

            ! Potential energy / Energia potencial

            do j = i+1,n

                dr = system(j)%position-system(i)%position

                r = norm2(dr)

                if (r<=0.0_dp) &
                    error stop 'Gravitational singularity'

                potential = potential &
                    -G*system(i)%mass*system(j)%mass/r

            end do

        end do

    end subroutine compute_invariants


    ! Cross product / Produto vetorial

    function cross_product(a,b) result(c)

        real(dp), intent(in) :: a(3),b(3)

        real(dp) :: c(3)

        c(1) = a(2)*b(3)-a(3)*b(2)
        c(2) = a(3)*b(1)-a(1)*b(3)
        c(3) = a(1)*b(2)-a(2)*b(1)

    end function cross_product


    ! Mission analysis / Analise da missao

    subroutine analyze_mission(p,e,m)

        use constants, only: day,pi
        use ephemerides, only: ephemeris,planet_state
        use mission, only: mission_plan
        use flyby, only: encounter

        type(body), intent(in) :: p(:)

        type(ephemeris), intent(in) :: e

        type(mission_plan), intent(in) :: m

        integer :: u,o,ios,leg,k,b

        real(dp) :: t,r(2),v(2),re(2),rm(2)

        real(dp) :: de,dm,eps

        real(dp) :: rs(3),vs(3),rp(3),vp(3)

        real(dp) :: w(2),w1(2,2),w2(2,2)

        real(dp) :: en1(2),en2(2)

        real(dp) :: speed1(2),speed2(2)

        logical :: found1(2),found2(2)

        type(encounter) :: f

        found1 = .false.
        found2 = .false.

        ! Read trajectory / Ler trajetoria

        open(newunit=u,file='output/mission.csv', &
            status='old',action='read')

        open(newunit=o, &
            file='output/mission_diagnostics.csv', &
            status='replace')

        read(u,*)

        write(o,'(A)') &
            'leg,time,speed,earth_distance,mars_distance,solar_energy'

        do

            read(u,*,iostat=ios) leg,t,r,v,re,rm

            if (ios<0) exit

            if (ios/=0) error stop 'Invalid mission CSV'

            ! Planet distances / Distancias planetarias

            de = norm2(r-re)

            dm = norm2(r-rm)

            ! Solar specific energy
            ! Energia orbital heliocentrica especifica

            eps = 0.5_dp*dot_product(v,v) &
                -G*p(1)%mass/norm2(r)

            ! Export diagnostics / Exportar diagnosticos

            write(o,'(I0,5(",",ES24.16E3))') &
                leg,t,norm2(v),de,dm,eps

            ! Analyze both flybys
            ! Analisar os dois flybys

            do k = 1,2

                ! Incoming boundary
                ! Limite de entrada

                if (leg==k .and. &
                    abs(t-(m%time(k)-2*day))<0.1_dp) then

                    b = 3-mod(k,2)

                    call planet_state(e,1,t,rs,vs)

                    call planet_state(e,b,t,rp,vp)

                    w = v-(vp(1:2)-vs(1:2))

                    w1(:,k) = w

                    en1(k) = eps

                    speed1(k) = norm2(v)

                    found1(k) = .true.

                end if

                ! Outgoing boundary
                ! Limite de saida

                if (leg==k+1 .and. &
                    abs(t-(m%time(k)+2*day))<0.1_dp .and. &
                    .not.found2(k)) then

                    b = 3-mod(k,2)

                    call planet_state(e,1,t,rs,vs)

                    call planet_state(e,b,t,rp,vp)

                    w = v-(vp(1:2)-vs(1:2))

                    w2(:,k) = w

                    en2(k) = eps

                    speed2(k) = norm2(v)

                    found2(k) = .true.

                end if

            end do

        end do

        close(u)
        close(o)

        ! Flyby report / Relatorio dos flybys

        do k = 1,2

            print *, '--------------------------------'

            if (k==1) then

                f = m%earth

                print *, 'Earth flyby'

            else

                f = m%mars

                print *, 'Mars flyby'

            end if

            print '(A,F12.5)', &
                'Planned turning angle [deg]: ', &
                f%turn*180/pi

            print '(A,F12.3)', &
                'Planned impact parameter [km]: ', &
                f%impact_parameter/1000

            print '(A,2F12.5)', &
                'Planned v-infinity in/out [km/s]: ', &
                f%excess_in/1000,f%excess_out/1000

            if (.not.(found1(k).and.found2(k))) then

                print *, 'Local boundary samples not found'

                cycle

            end if

            print '(A,2F12.5)', &
                'Relative speed at +/- 2 days [km/s]: ', &
                norm2(w1(:,k))/1000, &
                norm2(w2(:,k))/1000

            print '(A,F12.5)', &
                'Finite-window relative angle [deg]: ', &
                atan2( &
                    abs(w1(1,k)*w2(2,k)-w1(2,k)*w2(1,k)), &
                    dot_product(w1(:,k),w2(:,k)))*180/pi

            print '(A,F12.5)', &
                'Heliocentric speed change [km/s]: ', &
                (speed2(k)-speed1(k))/1000

            print '(A,F12.5)', &
                'Solar specific energy change [km2/s2]: ', &
                (en2(k)-en1(k))/1.e6_dp

        end do

    end subroutine analyze_mission

end module diagnostics