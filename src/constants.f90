module constants

    use, intrinsic :: iso_fortran_env, only: real64

    implicit none

    ! Numerical precision / Precisao numerica
    integer, parameter :: dp = real64

    ! Mathematical constants / Constantes matematicas
    real(dp), parameter :: pi = acos(-1.0_dp)

    ! Gravitational constant / Constante gravitacional [m³/(kg.s²)]
    real(dp), parameter :: G = 6.67430e-11_dp

    ! Astronomical unit / Unidade astronomica [m]
    real(dp), parameter :: AU = 149597870700.0_dp

    ! Time units / Unidades de tempo [s]
    real(dp), parameter :: day = 86400.0_dp
    real(dp), parameter :: year = 365.25_dp * day

end module constants