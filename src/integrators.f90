module integrators

    use constants, only: dp
    use bodies, only: body
    use gravity, only: compute_accelerations

    implicit none

contains

    subroutine velocity_verlet(system,dt, &
                               spacecraft,a_start,a_end)

        type(body), intent(inout) :: system(:)

        real(dp), intent(in) :: dt

        integer, optional, intent(in) :: spacecraft

        real(dp), optional, intent(in) :: a_start(3)
        real(dp), optional, intent(in) :: a_end(3)

        real(dp) :: old_acceleration(3,size(system))
        real(dp) :: total(3)

        integer :: i,k

        ! Stored accelerations are gravitational only.
        ! Aceleracoes armazenadas sao apenas gravitacionais.

        k = 0

        if (present(spacecraft)) then

            k = spacecraft

            if (k<1 .or. k>size(system)) &
                error stop 'Invalid spacecraft index'

            if (.not.present(a_start) .or. &
                .not.present(a_end)) &
                error stop 'Missing thrust acceleration'

        else if (present(a_start) .or. present(a_end)) then

            error stop 'Missing spacecraft index'

        end if

        ! Update positions / Atualizar posicoes

        do i = 1,size(system)

            old_acceleration(:,i) = &
                system(i)%acceleration

            total = old_acceleration(:,i)

            if (i==k) total = total+a_start

            system(i)%position = system(i)%position &
                +dt*system(i)%velocity &
                +0.5_dp*dt**2*total

        end do

        ! New gravitational accelerations
        ! Novas aceleracoes gravitacionais

        call compute_accelerations(system)

        ! Update velocities / Atualizar velocidades

        do i = 1,size(system)

            total = old_acceleration(:,i) &
                +system(i)%acceleration

            if (i==k) total = total+a_start+a_end

            system(i)%velocity = system(i)%velocity &
                +0.5_dp*dt*total

        end do

    end subroutine velocity_verlet

end module integrators