module io

    use constants, only: dp
    use bodies, only: body

    implicit none

contains

    subroutine write_trajectory(unit, time, system)

        integer, intent(in) :: unit
        real(dp), intent(in) :: time
        type(body), intent(in) :: system(:)

        integer :: i

        ! Export state vectors / Exportar vetores de estado
        do i = 1, size(system)

            write(unit, '(ES24.16E3,",",A,9(",",ES24.16E3))') &
                time, trim(system(i)%name), &
                system(i)%position, &
                system(i)%velocity, &
                system(i)%acceleration

        end do

    end subroutine write_trajectory


    subroutine write_diagnostics(unit, time, kinetic, &
                                 potential, momentum, angular)

        integer, intent(in) :: unit

        real(dp), intent(in) :: time, kinetic, potential
        real(dp), intent(in) :: momentum(3), angular(3)

        ! Export invariants / Exportar invariantes
        write(unit, '(ES24.16E3,9(",",ES24.16E3))') &
            time, kinetic, potential, kinetic + potential, &
            momentum, angular

    end subroutine write_diagnostics

end module io