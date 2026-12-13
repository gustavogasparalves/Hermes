module initial_conditions

    use bodies, only: body

    implicit none

contains

    subroutine load_bodies(filename, system)

        character(len=*), intent(in) :: filename
        type(body), allocatable, intent(out) :: system(:)

        integer :: unit, n, i, ios

        ! Open input file / Abrir arquivo de entrada
        open(newunit=unit, file=filename, &
             status="old", action="read", iostat=ios)

        if (ios /= 0) error stop "Error opening input file."

        ! Number of bodies / Numero de corpos
        read(unit, *, iostat=ios) n

        if (ios /= 0) error stop "Invalid input file."
        if (n < 1) error stop "Invalid number of bodies."

        allocate(system(n))

        ! Initial conditions / Condicoes iniciais
        do i = 1, n

            read(unit, *, iostat=ios) system(i)%name, &
                system(i)%mass,                       &
                system(i)%radius,                     &
                system(i)%position,                   &
                system(i)%velocity

            if (ios /= 0) error stop "Invalid body data."

            if (system(i)%mass < 0) &
                error stop "Invalid mass."

            if (system(i)%radius < 0) &
                error stop "Invalid radius."

        end do

        close(unit)

    end subroutine load_bodies

end module initial_conditions