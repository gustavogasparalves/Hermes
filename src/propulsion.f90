module propulsion

    use constants, only: dp

    use orbital_mechanics, only: circular_velocity

    implicit none

contains

    ! Limit prescribed acceleration
    ! Limitar aceleracao prescrita

    function limit_acceleration(requested,a_max) result(a)

        real(dp), intent(in) :: requested(3)
        real(dp), intent(in) :: a_max

        real(dp) :: a(3),magnitude

        if (a_max<0.0_dp) &
            error stop 'Invalid acceleration limit'

        magnitude = norm2(requested)

        a = requested

        if (magnitude>a_max) then

            a = requested*(a_max/magnitude)

        end if

    end function limit_acceleration


    ! Ideal instantaneous circularization
    ! Circularizacao impulsiva ideal

    function circularization_delta_v(mu,r,v, &
                                    direction) result(dv)

        real(dp), intent(in) :: mu,r(2),v(2)

        integer, intent(in) :: direction

        real(dp) :: dv(2),d,tangent(2)

        d = norm2(r)

        if (mu<=0.0_dp .or. d<=0.0_dp .or. &
            abs(direction)/=1) &
            error stop 'Invalid circularization state'

        ! Tangential direction / Direcao tangencial

        tangent = direction*[-r(2),r(1)]/d

        ! Required velocity variation
        ! Variacao de velocidade necessaria

        dv = circular_velocity(mu,d)*tangent-v

    end function circularization_delta_v

end module propulsion