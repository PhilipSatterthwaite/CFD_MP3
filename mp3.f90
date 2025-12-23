program mp3
    use incompressible
    use precision
    implicit none

    integer :: num_x
    real(DP) :: del_time
    real(DP) :: end_time
    real(DP) :: Mach
    character(len=100) :: output_dir
    character(len=100) :: arg


    call get_command_argument(1,arg)
    read(arg,*) num_x

    call get_command_argument(2,arg)
    read(arg,*) del_time

    call get_command_argument(3,arg)
    read(arg,*) end_time

    call get_command_argument(4,arg)
    read(arg,*) Mach

    call get_command_argument(5,output_dir)
    output_dir = trim(output_dir)

    call incompressible_initialize(num_x, Mach)
    call incompressible_run(del_time, end_time)
    call incompressible_finalize(output_dir)

end program mp3