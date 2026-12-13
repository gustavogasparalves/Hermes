module ephemerides

    use constants, only: dp,G

    use bodies, only: body

    use gravity, only: compute_accelerations

    use integrators, only: velocity_verlet

    use orbital_mechanics, only: circular_velocity

    implicit none

    type :: ephemeris

        integer :: n = 0

        real(dp) :: dt = 0.0_dp
        real(dp) :: duration = 0.0_dp

        real(dp), allocatable :: r(:,:,:)
        real(dp), allocatable :: v(:,:,:)

    end type ephemeris

contains

    ! Initial circular coplanar orbits
    ! Orbitas iniciais circulares e coplanares

    subroutine initialize_planets(system)

        type(body), intent(inout) :: system(:)

        real(dp) :: r(3),d,tangent(3)

        integer :: i

        if (size(system)/=3) &
            error stop 'Expected Sun, Earth and Mars'

        if (system(1)%mass<=0.0_dp) &
            error stop 'Invalid Sun mass'

        do i = 2,3

            r = system(i)%position-system(1)%position

            d = norm2(r(1:2))

            if (d<=0.0_dp .or. abs(r(3))>0.0_dp) &
                error stop 'Invalid planar orbit'

            ! Tangential direction / Direcao tangencial

            tangent = [-r(2),r(1),0.0_dp]/d

            ! Initial orbital velocity
            ! Velocidade orbital inicial

            system(i)%velocity = system(1)%velocity &
                +circular_velocity( &
                    G*system(1)%mass,d)*tangent

        end do

        call compute_accelerations(system)

    end subroutine initialize_planets


    ! Integrate and store planetary states
    ! Integrar e armazenar estados planetarios

    subroutine build_ephemerides(initial,duration, &
                                step,table)

        type(body), intent(in) :: initial(:)

        real(dp), intent(in) :: duration,step

        type(ephemeris), intent(out) :: table

        type(body) :: system(size(initial))

        integer :: i,k,nb

        if (duration<=0.0_dp .or. step<=0.0_dp) &
            error stop 'Invalid ephemeris interval'

        nb = size(initial)

        table%n = ceiling(duration/step)

        table%duration = duration

        table%dt = duration/real(table%n,dp)

        allocate(table%r(3,nb,0:table%n))
        allocate(table%v(3,nb,0:table%n))

        system = initial

        call compute_accelerations(system)

        ! Planetary integration / Integracao planetaria

        do k = 0,table%n

            do i = 1,nb

                table%r(:,i,k) = system(i)%position

                table%v(:,i,k) = system(i)%velocity

            end do

            if (k<table%n) then

                call velocity_verlet(system,table%dt)

            end if

        end do

    end subroutine build_ephemerides


    ! Cubic Hermite interpolation
    ! Interpolacao cubica de Hermite

    subroutine planet_state(table,index,t,r,v)

        type(ephemeris), intent(in) :: table

        integer, intent(in) :: index

        real(dp), intent(in) :: t

        real(dp), intent(out) :: r(3),v(3)

        integer :: k

        real(dp) :: u,h

        real(dp) :: r0(3),r1(3),v0(3),v1(3)

        if (.not.allocated(table%r)) &
            error stop 'Ephemeris not initialized'

        if (index<1 .or. index>size(table%r,2)) &
            error stop 'Invalid body index'

        if (t<0.0_dp .or. t>table%duration) &
            error stop 'Time outside ephemeris'

        h = table%dt

        k = min(int(t/h),table%n-1)

        u = min(1.0_dp, &
            max(0.0_dp,t/h-real(k,dp)))

        r0 = table%r(:,index,k)
        r1 = table%r(:,index,k+1)

        v0 = table%v(:,index,k)
        v1 = table%v(:,index,k+1)

        ! Position interpolation / Interpolar posicao

        r = (2*u**3-3*u**2+1)*r0 &
            +(u**3-2*u**2+u)*h*v0 &
            +(-2*u**3+3*u**2)*r1 &
            +(u**3-u**2)*h*v1

        ! Velocity interpolation / Interpolar velocidade

        v = (6*u**2-6*u)*(r0-r1)/h &
            +(3*u**2-4*u+1)*v0 &
            +(3*u**2-2*u)*v1

    end subroutine planet_state

end module ephemerides