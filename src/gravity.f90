module gravity

    use constants, only: dp, G
    use bodies, only: body

    implicit none

contains

    subroutine compute_accelerations(system)

        type(body), intent(inout) :: system(:)

        integer :: i, j, n
        real(dp) :: dr(3)
        real(dp) :: r, r3

        n = size(system)

        ! Reset accelerations / Zerar aceleracoes
        do i = 1, n
            system(i)%acceleration = 0.0_dp
        end do

        ! Gravitational interactions / Interacoes gravitacionais
        do i = 1, n-1

            do j = i+1, n

                dr = system(j)%position - system(i)%position

                r = sqrt(dot_product(dr, dr))

                if (r <= 0.0_dp) then
                    error stop "Gravitational singularity."
                end if

                r3 = r**3

                system(i)%acceleration = system(i)%acceleration &
                    + G * system(j)%mass * dr / r3

                system(j)%acceleration = system(j)%acceleration &
                    - G * system(i)%mass * dr / r3

            end do

        end do

    end subroutine compute_accelerations

end module gravity