module incompressible
    use precision
    implicit none
    real(DP) :: dens
    real(DP), dimension(:,:), pointer :: xvel
    real(DP), dimension(:,:), pointer :: yvel
    real(DP), dimension(:,:), pointer :: pressure
    real(DP), dimension(:,:), pointer :: Hx_array
    real(DP), dimension(:,:), pointer :: Hy_array

    real(DP), parameter :: wall_temp = 300.0_DP
    real(DP), parameter :: gamma = 1.4_DP
    real(DP), parameter :: R = 287.0_DP
    real(DP), parameter :: Re = 100.0_DP
    real(DP), parameter :: Pr = 0.7_DP

    real(DP), parameter :: pressure_init = 100000.0_DP
    real(DP), parameter :: temp_init = 300.0_DP

    real(DP) :: cp, omega, a_0, vel_wall
    real(DP) :: nu, lam_rhocp

    real(DP) :: delx, dely, delt
    real(DP) :: time

    integer :: NP
    real(DP) :: Ma
    real(DP) :: len

    contains

    subroutine incompressible_initialize(NP_in, Ma_in)
        use precision
        implicit none
        integer, intent(in) :: NP_in
        real(DP), intent(in) :: Ma_in

        NP = NP_in
        Ma = Ma_in

        ! Allocate and initialize variables
        allocate(pressure(0:NP+1,0:NP+1))
        pressure(:,:) = pressure_init
        allocate(xvel(0:NP+1,0:NP+1))
        xvel(:,:) = 0.0_DP
        allocate(yvel(0:NP+1,0:NP+1))
        yvel(:,:) = 0.0_DP
        dens = pressure_init/(R*temp_init)
        allocate(Hx_array(0:NP+1,0:NP+1))
        Hx_array(:,:) = 0.0_DP
        allocate(Hy_array(0:NP+1,0:NP+1))
        Hy_array(:,:) = 0.0_DP

        ! Compute global constants
        a_0 = sqrt(gamma*R*temp_init)
        vel_wall = Ma*a_0
        nu = 0.025_DP*a_0/100.0_DP

        len = 100.0_DP/vel_wall*nu
        lam_rhocp = nu/0.7_DP
        cp = R*gamma/(gamma - 1.0_DP)
        omega = 2.0_DP/len**2*nu

        ! Discretizations
        delx = len/real(NP, DP)
        dely = len/real(NP, DP)
        time = 0.0_DP

    end subroutine incompressible_initialize


    subroutine incompressible_run(delt_in, t_end)
        use precision
        implicit none
        real(DP), intent(in) :: delt_in
        real(DP), intent(in) :: t_end

        real(DP) :: delt
        integer :: NT, time_int
        integer :: p,q
        integer :: percent_done, next_print

        real(DP) :: CFL
        delt = delt_in

        print *, "running"

        if (delt_in.lt.0.0_DP) then
            delt = 0.05_DP*delx/(abs(vel_wall))
        end if
        CFL = (abs(vel_wall))/delx*delt
        print *, "CFL", CFL
        print *, "Diffusive Convergence", nu*delt/delx**2
        if (CFL.ge.1.0_DP) then
            print *, "Advective CFL too large"
            stop
        end if
        if (nu*delt/delx**2.gt.0.5_DP) then
            print *, "Diffusive CFL too large"
            stop
        end if

        if (t_end.gt.0.0_DP) then
            NT = int(t_end/delt,8)
        else
            NT = int(10.0_DP/omega/delt,8)
        end if


        
        next_print = 1

        do time_int = 1, NT-1

            percent_done = int(100.0_DP * real(time_int) / real(NT-1))

            print *, "time: ", time, 10.0_DP/omega, CFL, len
            ! Update parameters


            ! Update Boundary Conditions
            xvel(0,1:NP)  = 0.0_DP
            xvel(NP+1,1:NP) = 0.0_DP
            xvel(1:NP,NP+1) = 0.0_DP
            xvel(:,0) = vel_wall*sin(omega*time)

            yvel(0,1:NP) = 0.0_DP
            yvel(NP+1,1:NP) = 0.0_DP
            yvel(1:NP,0) = 0.0_DP
            yvel(1:NP,NP+1) = 0.0_DP

            Hx_array(1:NP,0) = (xvel(1:NP,2) - 2.0_DP*xvel(1:NP,1) + xvel(1:NP,0))/dely**2
            Hx_array(0,1:NP)  = 0.0_DP
            Hx_array(NP+1,1:NP) = 0.0_DP
            Hx_array(1:NP,NP+1) = 0.0_DP

            Hy_array(0,1:NP) = 0.0_DP
            Hy_array(NP+1,1:NP) = 0.0_DP
            Hy_array(1:NP,0) = 0.0_DP
            Hy_array(1:NP,NP+1) = 0.0_DP
            
            pressure(0,1:NP) = pressure(1,1:NP)
            pressure(NP+1,1:NP) = pressure(NP,1:NP)
            pressure(1:NP,0) = pressure(1:NP,1)
            pressure(1:NP,NP+1) = pressure(1:NP,NP)



            call incompressible_solvepoisson()
            call incompressible_updatevecs()
            time = time + delt
            !print *, "xvel"
            !print *, xvel
            !print *, "yvel"
            !print *, yvel
            !print *, "press"
            !print *, pressure

            if (any(xvel.ne.xvel)) stop
            if (any(yvel.ne.yvel)) stop

        end do

        return
        contains 
        subroutine incompressible_solvepoisson()
            implicit none

            integer :: p,q

            real(DP), dimension(0:NP+1,0:NP+1) :: prev_press
            
            real(DP) :: error, error_tol
            real(DP) :: Flux_plus, Flux_minus

            real(DP), dimension(0:NP+1,0:NP+1) :: dPdX, dPdY

            real(DP) :: A_sum
            real(DP) :: A_factor

            Hx_array(1:NP,1:NP) = 0.0_DP
            Hy_array(1:NP,1:NP) = 0.0_DP
            dPdY = 0.0_DP
            dPdX = 0.0_DP
            !!$OMP PARALLEL DO PRIVATE(p,q)
            do q = 1,NP
                do p = 1,NP
                    ! X Momentum
                    Flux_plus = (0.5_DP*(xvel(p,q)+xvel(p+1,q)))**2
                    Flux_minus = (0.5_DP*(xvel(p,q)+xvel(p-1,q)))**2
                    Hx_array(p,q) = - (Flux_plus - Flux_minus) / delx
                    
                    Flux_plus = (0.5_DP*(xvel(p,q)+xvel(p,q+1)))*(0.5_DP*(yvel(p,q)+yvel(p,q+1)))
                    Flux_minus = (0.5_DP*(xvel(p,q)+xvel(p,q-1)))*(0.5_DP*(yvel(p,q)+yvel(p,q-1)))
                    Hx_array(p,q) = Hx_array(p,q) - (Flux_plus - Flux_minus) / dely
                    
                    Hx_array(p,q) = Hx_array(p,q) + nu*(xvel(p+1,q) - 2.0_DP*xvel(p,q) + xvel(p-1,q))/delx**2
                    Hx_array(p,q) = Hx_array(p,q) + nu*(xvel(p,q+1) - 2.0_DP*xvel(p,q) + xvel(p,q-1))/dely**2

                    ! Y Momentum
                    Flux_plus = (0.5_DP*(xvel(p,q)+xvel(p+1,q)))*(0.5_DP*(yvel(p,q)+yvel(p+1,q)))
                    Flux_minus = (0.5_DP*(xvel(p,q)+xvel(p-1,q)))*(0.5_DP*(yvel(p,q)+yvel(p-1,q)))
                    Hy_array(p,q) = - (Flux_plus - Flux_minus) / delx

                    Flux_plus = (0.5_DP*(yvel(p,q)+yvel(p,q+1)))**2
                    Flux_minus = (0.5_DP*(yvel(p,q)+yvel(p,q-1)))**2
                    Hy_array(p,q) = Hy_array(p,q) - (Flux_plus - Flux_minus) / dely
                    
                    Hy_array(p,q) = Hy_array(p,q) + nu*(yvel(p+1,q) - 2.0_DP*yvel(p,q) + yvel(p-1,q))/delx**2
                    Hy_array(p,q) = Hy_array(p,q) + nu*(yvel(p,q+1) - 2.0_DP*yvel(p,q) + yvel(p,q-1))/dely**2
                end do
            end do
            !!$OMP END PARALLEL DO

            !print *, pressure
            ! point Jacobi iteration
            error_tol = 1.0e-8_DP
            error = 1.0_DP

            do while (error.ge.error_tol)
                prev_press = pressure
                dPdX(1:NP,1:NP) = (pressure(2:NP+1, 1:NP) - 2.0_DP*pressure(1:NP,1:NP) + pressure(0:NP-1,1:NP))/(2.0_DP*delx)
                dPdY(1:NP,1:NP) = (pressure(1:NP,2:NP+1) - 2.0_DP*pressure(1:NP,1:NP) + pressure(1:NP,0:NP-1))/(2.0_DP*dely)
                do q = 1,NP
                    do p = 1,NP
                        A_sum = 0.0_DP
                        A_factor = 0.0_DP
                        if (p.gt.1) then
                            A_sum = A_sum - prev_press(p-2,q)/(4.0_DP*delx**2)
                            A_factor = A_factor + (1.0_DP/delx**2)/4.0_DP
                        end if
                        if (p.lt.NP) then
                            A_sum = A_sum - prev_press(p+2,q)/(4.0_DP*delx**2)    
                            A_factor = A_factor + (1.0_DP/delx**2)/4.0_DP        
                        end if
                        if (q.gt.1) then
                            A_sum = A_sum - prev_press(p,q-2)/(4.0_DP*dely**2)
                            A_factor = A_factor + (1.0_DP/dely**2)/4.0_DP
                        end if
                        if (q.lt.NP) then
                            A_sum = A_sum - prev_press(p,q+2)/(4.0_DP*dely**2)
                            A_factor = A_factor + (1.0_DP/dely**2)/4.0_DP
                        end if        
                        pressure(p,q) = 1.0_DP/A_factor*( &
                            - A_sum &
                            - dens*(Hx_array(p+1,q) - Hx_array(p-1,q))/(2.0_DP*delx) &
                            - dens*(Hy_array(p,q+1) - Hy_array(p,q-1))/(2.0_DP*dely))        
                    end do
                end do
                 error = sqrt(sum((pressure - prev_press)**2)) / (sqrt(sum(prev_press**2)) + 1.0e-10_DP)
            end do

        end subroutine incompressible_solvepoisson

        subroutine incompressible_updatevecs()
            implicit none

            real(DP), dimension(2,NP*NP) :: rhs

            integer :: p,q
            real(DP) :: Flux_minus, Flux_plus
             
            real(DP), dimension(NP,NP) :: xvel_new, yvel_new

            rhs = 0.0_DP

            do q = 1,NP
                do p = 1,NP
                    ! X Momentum
                    Flux_plus = (0.5_DP*(xvel(p,q)+xvel(p+1,q)))**2
                    Flux_minus = (0.5_DP*(xvel(p,q)+xvel(p-1,q)))**2
                    rhs(1,(p-1)*NP + q) = rhs(1,(p-1)*NP + q) - (Flux_plus - Flux_minus) / delx
                    
                    Flux_plus = (0.5_DP*(xvel(p,q)+xvel(p,q+1)))*(0.5_DP*(yvel(p,q)+yvel(p,q+1)))
                    Flux_minus = (0.5_DP*(xvel(p,q)+xvel(p,q-1)))*(0.5_DP*(yvel(p,q)+yvel(p,q-1)))
                    rhs(1,(p-1)*NP + q) = rhs(1,(p-1)*NP + q) - (Flux_plus - Flux_minus) / dely
                    
                    rhs(1,(p-1)*NP + q) = rhs(1,(p-1)*NP + q) - (pressure(p+1,q) - pressure(p-1,q))/dens/(2.0_DP*delx)

                    rhs(1,(p-1)*NP + q) = rhs(1,(p-1)*NP + q) + nu*(xvel(p+1,q) - 2.0_DP*xvel(p,q) + xvel(p-1,q))/delx**2
                    rhs(1,(p-1)*NP + q) = rhs(1,(p-1)*NP + q) + nu*(xvel(p,q+1) - 2.0_DP*xvel(p,q) + xvel(p,q-1))/dely**2

                    ! Y Momentum
                    Flux_plus = (0.5_DP*(xvel(p,q)+xvel(p+1,q)))*(0.5_DP*(yvel(p,q)+yvel(p+1,q)))
                    Flux_minus = (0.5_DP*(xvel(p,q)+xvel(p-1,q)))*(0.5_DP*(yvel(p,q)+yvel(p-1,q)))
                    rhs(2,(p-1)*NP + q) = rhs(2,(p-1)*NP + q) - (Flux_plus - Flux_minus) / delx

                    Flux_plus = (0.5_DP*(yvel(p,q)+yvel(p,q+1)))**2
                    Flux_minus = (0.5_DP*(yvel(p,q)+yvel(p,q-1)))**2
                    rhs(2,(p-1)*NP + q) = rhs(2,(p-1)*NP + q) - (Flux_plus - Flux_minus) / dely
                    
                    rhs(2,(p-1)*NP + q) = rhs(2,(p-1)*NP + q) - (pressure(p,q+1) - pressure(p,q-1))/dens/(2.0_DP*dely)

                    rhs(2,(p-1)*NP + q) = rhs(2,(p-1)*NP + q) + nu*(yvel(p+1,q) - 2.0_DP*yvel(p,q) + yvel(p-1,q))/delx**2
                    rhs(2,(p-1)*NP + q) = rhs(2,(p-1)*NP + q) + nu*(yvel(p,q+1) - 2.0_DP*yvel(p,q) + yvel(p,q-1))/dely**2

                    ! Update variables
                    xvel_new(p,q) = xvel(p,q) + rhs(1,(p-1)*NP + q)*delt
                    yvel_new(p,q) = yvel(p,q) + rhs(2,(p-1)*NP + q)*delt
                end do
            end do

            xvel(1:NP,1:NP) = xvel_new
            yvel(1:NP,1:NP) = yvel_new

        end subroutine incompressible_updatevecs

    end subroutine incompressible_run

subroutine incompressible_finalize(output_file)
    use precision
    implicit none
    character(len=*), intent(in) :: output_file
    integer :: unit, ios
    character(len=200) :: cmd, dirpath
    integer :: i, j, p

    p = len_trim(output_file)
    do while (p > 0 .and. output_file(p:p) /= '/')
        p = p - 1
    end do

    if (p > 0) then
        dirpath = output_file(1:p-1)
        write(cmd,'("mkdir -p ",A)') trim(dirpath)
        call execute_command_line(cmd)
    end if

    unit = 99
    open(unit=unit, file=trim(output_file), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
        print *, "Error: cannot open output file ", trim(output_file)
        return
    end if

    write(unit,*) "xvel:"
    do i = 1, NP
        write(unit,'(1000ES15.7)') xvel(1:NP,i)
    end do

    write(unit,*) "yvel:"
    do i = 1, NP
        write(unit,'(1000ES15.7)') yvel(1:NP,i)
    end do

    write(unit,*) "pressure:"
    do i = 1, NP
        write(unit,'(1000ES15.7)') pressure(1:NP,i)
    end do
    close(unit)

    deallocate(pressure)
    deallocate(xvel)
    deallocate(yvel)
    deallocate(Hx_array)
    deallocate(Hy_array)

end subroutine incompressible_finalize

end module