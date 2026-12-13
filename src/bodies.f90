module bodies

    use constants, only: dp

    implicit none

    type :: body

        ! Physical properties / Propriedades fisicas
        character(len=50) :: name = ""
        real(dp) :: mass = 0.0_dp
        real(dp) :: radius = 0.0_dp

        ! State vectors / Vetores de estado
        real(dp) :: position(3) = 0.0_dp
        real(dp) :: velocity(3) = 0.0_dp
        real(dp) :: acceleration(3) = 0.0_dp

    end type body

end module bodies