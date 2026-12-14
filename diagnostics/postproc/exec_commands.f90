!> Module for execution of user commands (used by jorek2_postproc)
module exec_commands
  
  use constants
  use mod_parameters
  use phys_module
  use data_structure
  use equil_info
  use nodes_elements
  use mod_boundary
  use basis_at_gaussian
  use mod_new_diag
  use mod_ballooning
  use domains
  use parse_commands
  use settings
  use convert_character
  use postproc_help
  use mod_log_params
  use mod_import_restart
  use mod_interp
  use mod_poloidal_currents 
  use mod_bootstrap_functions
  use mod_impurity, only: init_imp_adas 
  use mod_model_settings
  use mod_atomic_coeff_deuterium, only : ad_deuterium 

  implicit none
  
  
  
  
  character(len=256), private :: DIR = './postproc/' !< Output goes into this directory!
                                                     !! set to './postproc/' by default
  
  integer, parameter :: NORMAL_MODE = 1 !< Normal mode
  integer, parameter :: LOOP_S_MODE = 2 !< Mode started by 'for step' and ended by 'done' commands
  integer, parameter :: LOOP_T_MODE = 3 !< Mode started by 'for time' and ended by 'done' commands
  integer :: exec_mode = NORMAL_MODE    !< Current operation mode (NORMAL_MODE or LOOP_X_MODE)
  integer :: loop_mode                  !< Current loop mode (LOOP_S_MODE oder LOOP_T_MODE)
  integer :: loop_min_step              !< Smallest timestep index of for loop
  integer :: loop_max_step              !< Largest timestep index of for loop
  integer :: loop_inc_step              !< Timestep index step width of for loop
  real*8  :: loop_min_time              !< Smallest time of for loop
  real*8  :: loop_max_time              !< Largest time of for loop
  real*8  :: loop_inc_time              !< Timestep time interval width of for loop
  
  integer, parameter :: MAX_QUEUE_LENGTH  = 9999         !< Maximum length of command queue
  integer            :: n_queued_commands = 0            !< Number of commands in the queue
  type(type_command) :: command_queue(MAX_QUEUE_LENGTH)  !< Queued commands
  
  character(len=1024)                :: input_file
  logical,             private, save :: input_loaded  = .false. !< Has an input file been loaded?
  logical,                      save :: step_imported = .false. !< Has a restart file been imported?
  logical,             private, save :: dir_created   = .false. !< Postproc directory created?
  logical,             private, save :: verbose
  logical,             private, save :: debug
  logical,             private, save :: exclude_n0  
  type(t_expr_list),            save :: expr_list, expr_list_four
  real*8, allocatable, private, save :: result(:,:,:,:), res2d(:,:,:), res1d(:,:), res0d(:), the_sum(:)
  complex*16, allocatable, private, save :: cp(:,:,:,:)
  real*8,              private, save :: time_now !< Time of current restart file in selected units
  
  ! --- used by average_h5 command:
  real*8, allocatable, private, save :: values(:,:,:,:)
  real*8,                       save :: weight, total_weight
  
  
  
  private
  public exec_command, general_help, specific_help, clean_up, average, expr_list, step_imported, qprofile, &
         zeroD_quantities, separatrix, rectangle, boundary_quantities

  
  
  
  
  
  save
  
  
  
  
  
  contains
  
  
  
  
  
  !> Execute a command
  subroutine exec_command(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0

    if ( .not. dir_created ) then
      call system('mkdir -p '//trim(DIR))
      dir_created = .true.
    end if
    
    if ( get_setting('debug',ierr) == 'true' ) then
      write(*,'(a)') 'Exec_command was called with:'
      call print_command(command)
      write(*,*)
    end if
    
    ! --- Free shared module arrays
    call clean_up()
    
    ! --- In normal mode, some commands are directly executed
    if ( exec_mode == NORMAL_MODE ) then
      
      if ( ( .not. input_loaded ) .and. ( trim(command%args(0)) == 'for' ) ) then
        write(*,*) 'ERROR: No namelist input file loaded.'
        call specific_help('namelist')
        ierr = 1
        return
      end if
      
      verbose = get_log_setting('verbose', ierr)
      debug   = get_log_setting('debug', ierr)
      
      if ( verbose .or. debug ) then
        write(*,*)
        write(*,*) '- Executing "'//trim(command%args(0))//'"'
      end if
      
      select case ( trim(command%args(0)) )
        case ( 'average' )
          call average(command, first_step, ierr)
        case ( 'ballooning', 'ballooning_eigfun', 'ballooning_salpha', 'ballooning_benchmark' )
          call ballooning(command, first_step, ierr)
        case ( 'boundary_quantities' )
          call boundary_quantities(command, first_step, ierr)
        case ( 'export_helena' )
          call check_step_imported(ierr)
#ifdef fullmhd
          write(*,*) 'Warning: Export to helena is not adapted for full MHD'
#else
          if ( ierr == 0 ) call export_helena(node_list, element_list, bnd_elm_list)
#endif
        case ( 'export_nemec' )
          call check_step_imported(ierr)
          if ( ierr == 0 ) call export_nemec(node_list, element_list, xpoint, xcase)
        case ( 'zeroD_quantities' )
          call zeroD_quantities(command, first_step, ierr) 
        case ( 'average_h5' )
          call average_h5(command, first_step, ierr)
        case ( 'int2d' )
          call int2d(command, first_step, ierr)
        case ( 'int3d' )
          call int3d(command, first_step, ierr)
        case ( 'equil_params' )
          call equil_params(command, first_step, ierr)
        case ( 'energy3d' )
          call energy3d(command, first_step, ierr)
        case ( 'energy_spectrum' )
          call energy_spectrum(command, first_step, ierr)
        case ( 'expressions' )
          call expressions(command, ierr)
        case ( 'expressions_int' )
          call expressions_int(command, ierr)
        case ( 'expressions_four' )
          call expressions_four(command, ierr)
        case ( 'fluxsurfaces' )
          call fluxsurfaces(command, ierr)
        case ( 'fluxsurface' )
          call fluxsurface(command, ierr)
        case ( 'for' )
          call loop_start(command, ierr)
        case ( 'four2d' )
          call four2d(command, ierr)
        case ( 'gourdon' )
          call gourdon(command, first_step, ierr)
        case ( 'grid' )
          call grid(command, ierr)
        case ( 'grid_diagnostics' )
          call grid_diagnostics(command, ierr)
        case ( 'help' )
          call help(command, ierr)
        case ( 'I_halo_TPF' )
          call I_halo_TPF(command, first_step, ierr)
        case ( 'jnorm_bnd_curr' )
          call jnorm_bnd_RZ(command, ierr)
        case ( 'jorek-units' )
          call select_jorek_units(command, ierr)
        case ( 'for-jorek-units' )
          call select_loop_jorek_units(command, ierr)
        case ( 'pol_line' )
          call pol_line(command, first_step, ierr)
        case ( 'int_along_pol_line' )
          call int_along_pol_line(command, first_step, ierr)
        case ( 'tor_line' )
          call tor_line(command, first_step, ierr)
        case ( 'rectangle' )
          call rectangle(command, first_step, ierr)
        case ( 'rectangular_torus' )
          call rectangular_torus(command, first_step, ierr)
        case ( 'mark_coords' )
          call mark_coords(command, ierr)
        case ( 'midplane' )
          call midplane(command, first_step, ierr)
        case ( 'midplane2d' )
          call midplane2d(command, first_step, ierr)
        case ( 'set_postproc_dir' )
          call set_postproc_dir(command, ierr)
        case ( 'namelist' )
          call load_namelist(command, ierr)
#if (defined WITH_Neutrals) || (defined WITH_Impurities)
          ! --- Read ADAS data and generate coronal equilibrium is needed
          call init_imp_adas(0)
#else
          ! --- Initialize ADAS for prescribed background impurity radiation
          if (use_imp_adas .and. (nimp_bg(1) > 0.d0)) then
            call init_imp_adas(0)
          endif
#endif
#if (!defined WITH_Impurities)
        if (deuterium_adas)  ad_deuterium =  read_adf11(0,'96_h') ! For radiation terms
#endif
        case ( 'params' )
          call log_parameters(0, .false.)
        case ( 'point' )
          call point(command, first_step, ierr)
        case ( 'qprofile' )
          call qprofile(command, first_step, ierr)
        case ( 'q_at_psin' )
          call q_at_given_psin(command, first_step, ierr)
        case ( 'find_q_surface' )
          call find_q_surface(command, first_step, ierr)
        case ( 'pol_contour_integrals' )
          call pol_contour_integrals(command, first_step, ierr)
        case ( 'separatrix' )
          call separatrix(command, ierr)
        case ( 'set' )
          call set(command, ierr)
        case ( 'si-units' )
          call select_si_units(command, ierr)
        case ( 'for-si-units' )
          call select_loop_si_units(command, ierr)
        case ( 'RHS_terms_vtk' )
          call RHS_terms_vtk(command, first_step, ierr)
        case ( 'spi-state' )
          call spi_state(command, first_step, ierr)
        case ( 'shards' )
          call shards(command, ierr)
        case ( 'timesteps' )
          call timesteps 
        case default
          write(*,*) 'Command "', trim(command%args(0)), '" does not exist'
          call general_help() 
      end select
      
    ! --- In loop mode, commands are queued and afterwards executed for each timestep separately
    else
      
      select case ( trim(command%args(0)) )
        case ( 'expressions', 'expressions_int', 'mark_coords', 'int2d', 'int3d','energy3d','midplane',       &
          'average', 'point', 'pol_line', 'int_along_pol_line', 'tor_line', 'equil_params',        &
          'qprofile', 'q_at_psin', 'fluxsurfaces', 'fluxsurface', 'separatrix', 'set', 'four2d',   &
          'gourdon', 'jorek-units', 'jnorm_bnd_curr', 'si-units', 'grid', 'grid_diagnostics',      &
          'rectangle', 'rectangular_torus', 'energy_spectrum', 'average_h5', 'I_halo_TPF',         &
          'spi-state', 'shards', 'zeroD_quantities', 'boundary_quantities', 'find_q_surface',      &
          'pol_contour_integrals', 'midplane2d', 'expressions_four', 'RHS_terms_vtk', 'ballooning', &
          'export_helena', 'export_nemec',                                                          &
          'ballooning_eigfun', 'ballooning_salpha')
          call add_to_command_queue(command, ierr)
        case ( 'help' )
          call help(command, ierr)
        case ( 'done' )
          call loop_end(command, ierr)
        case default
          write(*,*) 'Command "', trim(command%args(0)), '" unknown or invalid inside a loop'
          call general_help() 
      end select
        
    end if
    
  end subroutine exec_command
  
  
  
  
  
  !> Finalize a command once a loop has finished (not needed for most commands)
  subroutine finalize_command(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    verbose = get_log_setting('verbose', ierr)
    debug   = get_log_setting('debug', ierr)
    
    if ( debug ) then
      write(*,'(a)') 'Finalize_command was called with:'
      call print_command(command)
      write(*,*)
    end if
    
    select case ( trim(command%args(0)) )
      case ( 'average_h5' )
        call average_h5_finalize(command, first_step, ierr)
      case default
        if (debug) write(*,*) 'Command does not need finalize.'
    end select
    
  end subroutine finalize_command
  
  
  
  
  
  !> Loads a time step from a restart file if the restart file exists
  subroutine load_step(istep, ierr)
    
    ! --- Routine parameters
    integer,            intent(in)  :: istep !< Load this time step
    integer,            intent(out) :: ierr !< Error flag
    
    character(len=64) :: file_name
    real*8            :: minRad
    integer           :: i_fmt
    
    ierr = 0

    i_fmt = restart_file_exists(istep) ! -1 if it does not exist, otherwise index for restart file digit format

    if ( i_fmt < 0 ) then ! file does not exist
      ierr = 42
      return
    end if

    write(file_name, rst_file_ind_fmt(i_fmt)) 'jorek', istep
    
    write(*,*)
    write(*,rst_file_ind_fmt(i_fmt)) '#################### TIME STEP ', istep, ' ####################'
    write(*,*)
    
    ! --- Load the restart file
    call import_restart(node_list, element_list, file_name, rst_format, ierr, .true., aux_node_list)
    if ( ierr /= 0 ) return
    call boundary_from_grid(node_list, element_list, bnd_node_list, bnd_elm_list, .false.)
    
    ! --- Locate magnetic axis and X-point.
    call update_equil_state(0,node_list, element_list, bnd_elm_list, xpoint, xcase)

    ! --- Prepare minor radius and q-,ft-,B-splines for bootstrap current
    minRad = 0.0
    if (bootstrap) then
      call bootstrap_find_minRad(0,node_list, element_list, ES%R_axis, ES%Z_axis, ES%psi_axis, ES%psi_bnd)
      call bootstrap_get_q_and_ft_splines(0,node_list, element_list, ES%psi_axis, ES%psi_xpoint, ES%R_xpoint, ES%Z_xpoint)
    endif
    
    t_now         = t_start
    index_now     = index_start
    step_imported = .true.
    
    ! (not elegant, admittedly... but guarantees consistent time normalization:)
    call eval_expr(ES, get_int_setting('units', ierr), exprs('t',1),                  &
      pol_pos(node_list,element_list,ES,R=ES%R_axis,Z=ES%Z_axis), tor_pos(phi=0.d0), result, ierr)
    time_now = result(1,1,1,1)
    
  end subroutine load_step
  
  
  
  
  
  !> Is called at the start of a for loop.
  !!
  !! It switches the module behaviour (exec_mode) to LOOP_X_MODE, i.e., all commands inside the for
  !! loop are not executed immediately but collected in a command queue. All commands of the
  !! command queue are executed for each time step after the 'done' command of the for loop
  !! has been entered.
  subroutine loop_start(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)     :: command !< Command to be executed
    integer,            intent(out)    :: ierr    !< Error flag
    
    ierr = 0
    
    ! --- Some checks.
    call check_args(command%n_args,ierr,3,5,7);  if ( ierr /= 0 ) return

    ! --- loop through steps
    if ( trim(command%args(1)) == 'step' ) then

      loop_min_step = to_int(command%args(2),ierr)
      if ( ierr /= 0 ) then
        write(*,*) 'ERROR: Wrong syntax for "for" statement.'
        call specific_help('for')
        return
      end if

      if ( command%n_args == 3 ) then ! for step <XXX> do
        if ( trim(command%args(3)) /= 'do' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_max_step = loop_min_step
        loop_inc_step = 1
      else if ( command%n_args == 5 ) then! for step <XXX> to <YYY> do
        if ( trim(command%args(3)) /= 'to' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_max_step = to_int(command%args(4),ierr)
        if ( ierr /= 0 ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        if ( trim(command%args(5)) /= 'do' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_inc_step = 1
      else if ( command%n_args == 7 ) then! for step <XXX> to <YYY> by <ZZZ> do
        if ( trim(command%args(3)) /= 'to' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_max_step = to_int(command%args(4),ierr)
        if ( ierr /= 0 ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        if ( trim(command%args(5)) /= 'by' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_inc_step = to_int(command%args(6),ierr)
        if ( ierr /= 0 ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        if ( trim(command%args(7)) /= 'do' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
      end if
    
      exec_mode = LOOP_S_MODE

    else if ( trim(command%args(1)) == 'time' ) then

      loop_min_time = to_float(command%args(2),ierr)
      if ( ierr /= 0 ) then
        write(*,*) 'ERROR: Wrong syntax for "for" statement.'
        call specific_help('for')
        return
      end if

      if ( command%n_args == 3 ) then ! for time <XXX> do
        if ( trim(command%args(3)) /= 'do' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_max_time = loop_min_time
        loop_inc_time = 1.d0
      else if ( command%n_args == 5 ) then
        write(*,*) 'ERROR: Wrong syntax for "for" statement.'
        write(*,*) '       "time" mode needs one or three arguments.'
        call specific_help('for')
        return
      else if ( command%n_args == 7 ) then! for step <XXX> to <YYY> by <ZZZ> do
        if ( trim(command%args(3)) /= 'to' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_max_time = to_float(command%args(4),ierr)
        if ( ierr /= 0 ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        if ( trim(command%args(5)) /= 'by' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        loop_inc_time = to_float(command%args(6),ierr)
        if ( ierr /= 0 ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
        if ( trim(command%args(7)) /= 'do' ) then
          write(*,*) 'ERROR: Wrong syntax for "for" statement.'
          call specific_help('for')
          return
        end if
      end if

      ! --- Check if values are okay
      if ( loop_max_time .lt. loop_min_time ) then
        write(*,*) 'ERROR: Minimum value has to be larger than maximum value.'
        call specific_help('for')
        return
      end if
      if ( loop_inc_time .lt. 0.d0 ) then
        write(*,*) 'ERROR: Increment needs to be a positive value.'
        call specific_help('for')
        return
      end if

      exec_mode = LOOP_T_MODE

    else
      call report_error('for', 'Wrong syntax.', command)
      return
    end if
    
  end subroutine loop_start
  
  
  
  
  
  !> Is called upon the 'done' command of a for loop and executes all commands enclosed in the loop.
  subroutine loop_end(command, ierr)
    
    include 'omp_lib.h'
    
    ! --- Routine parameters
    type(type_command), intent(in)     :: command !< Command to be executed
    integer,            intent(out)    :: ierr    !< Error flag
    
    ! --- Local variables
    integer              :: jcmd, istep, load_error, n_avail, itime, n_time, iavail, n_select, & 
                            temp_select, loop_unit, input_err, i_fmt
    logical              :: first_step, file_exists   ! Is true for the first timestep loaded in the for-loop
    real*8               :: time_loop, rho_norm, loop_fact_time
    character(len=64)    :: file_name
    integer, allocatable :: selected_steps(:)
    real*8 , allocatable :: selected_times(:)
    integer, allocatable :: available_steps(:)
    
    ierr      = 0
    input_err = 0
    loop_mode = exec_mode
    exec_mode = NORMAL_MODE
		
    if ( n_queued_commands == 0 ) then
      write(*,*) 'WARNING: No commands in for-loop.'
      return
    end if
    
    first_step = .true.
    if ( loop_mode == LOOP_S_MODE ) then
      do istep = loop_min_step, loop_max_step, loop_inc_step
        call load_step(istep, load_error)
        if ( load_error /= 0 ) cycle

        do jcmd = 1, n_queued_commands
        
          call exec_command(command_queue(jcmd), first_step, ierr)  
          if ( ierr /= 0 ) then
            write(*,*) 'ERROR executing the following command (ignoring it):'
            call print_command(command_queue(jcmd))
            call specific_help(command_queue(jcmd)%args(0))
            ierr = 0
          end if
        
        end do
      
        first_step = .false.
      end do
    else		
      write(*,*) '--------------------------------------------------'
      write(*,*) '   Selects restart files for choosen time points'
      write(*,*) '--------------------------------------------------'

      ! --- Get list of available restart files
      n_avail=0
      allocate(available_steps(1000000))
      do istep = 0, 999999
        if ( restart_file_exists(istep) > 0 ) then ! -1 if it does not exist
          n_avail=n_avail+1					
          available_steps(n_avail) = istep
        end if
      end do

      ! --- Get xtime from the restart file with the highest step number
      i_fmt = restart_file_exists(available_steps(n_avail)) ! -1 if it does not exist, otherwise index for restart file digit format
      write(file_name, rst_file_ind_fmt(i_fmt)) 'jorek',  available_steps(n_avail)

      call import_restart(node_list, element_list, file_name, rst_format, ierr, .true., aux_node_list)
      if ( ierr /= 0 ) return

      ! --- Set time unit correctly
      loop_unit = get_int_setting('loop_unit', ierr)
      rho_norm       = central_density *1.d20 * central_mass * ATOMIC_MASS_UNIT   ! rho_0 = central mass density
      loop_fact_time = sqrt(MU_zero*rho_norm)
      if ( loop_unit .eq. SI_UNITS ) then
        loop_min_time  = loop_min_time/loop_fact_time
        loop_max_time  = loop_max_time/loop_fact_time
        loop_inc_time  = loop_inc_time/loop_fact_time
      end if

      ! --- Find for each selected time a corresponding step number
      if (loop_max_time .gt. xtime(index_start)) then
        loop_max_time = xtime(index_start)
      end if
      if (loop_min_time .gt. xtime(index_start)) then
        loop_min_time = xtime(index_start)
      end if
      n_time   = int(((loop_max_time-loop_min_time)/loop_inc_time))+1
      n_select = 0 
      allocate(selected_steps(n_time))
      do itime = 1,n_time
        time_loop = loop_min_time+loop_inc_time*(itime-1) ! requested time
        ! --- Go through list of available restart files
        !     and compare their xtime with time_loop
        do iavail = 1, n_avail
          if ( iavail .gt. 1 ) then
            if ( abs(xtime(available_steps(iavail)) - time_loop) .gt.  &
                 abs(xtime(temp_select)             - time_loop)) then
              exit
            end if
          end if
          temp_select = available_steps(iavail)
        end do
        write(*,'(a,f13.6,a,f13.6,a)') 'Requested time point: ', time_loop,' (',time_loop*loop_fact_Time*1000,' ms)'

        if ( n_select .gt. 0 .and. ANY( selected_steps .eq. temp_select )) then
          write(*,*) 'Ignored, Step number already selected!'
        else
          n_select                 = n_select+1
          selected_steps(n_select) = temp_select

          write(*,'(a, i6.6, a,f13.6)') 'Selected Step: ', selected_steps(n_select),&
          ' at t=',xtime(selected_steps(n_select))
          write(*,'(a,f13.6,a)') '                        (=',xtime(selected_steps(n_select))*loop_fact_Time*1000,' ms)'
        end if

        write(*,*) '****************************'
      end do

      loop_min_step=selected_steps(1)
      loop_max_step=selected_steps(n_select)

      write(*,*) '--------------------------------------------------'

      do istep = 1, n_select
        call load_step( selected_steps(istep), load_error)
        if ( load_error /= 0 ) cycle
      
        do jcmd = 1, n_queued_commands
        
          call exec_command(command_queue(jcmd), first_step, ierr)  
          if ( ierr /= 0 ) then
            write(*,*) 'ERROR executing the following command (ignoring it):'
            call print_command(command_queue(jcmd))
            call specific_help(command_queue(jcmd)%args(0))
            ierr = 0
          end if
        
        end do
      
        first_step = .false.
      end do
    end if 

    do jcmd = 1, n_queued_commands
      call finalize_command(command_queue(jcmd), first_step, ierr)
    end do
    
    if ( first_step ) then
      write(*,'(a,i6.6,a,i6.6,a)') 'WARNING: There were no restart files for steps ',              &
        loop_min_step, ' to ', loop_max_step, '.'
    end if
    
    n_queued_commands = 0
    
  end subroutine loop_end
  
  
  
  
  
  !> Add a command to the command queue (for loop)
  subroutine add_to_command_queue(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)     :: command !< Command to be executed
    integer,            intent(out)    :: ierr    !< Error flag
    
    ierr = 0
    
    if ( n_queued_commands + 1 > MAX_QUEUE_LENGTH) then
      write(*,*) 'ERROR: Too many commands in the command queue of the for loop.'
      ierr = 1
      return
    end if
    
    n_queued_commands = n_queued_commands + 1
    command_queue(n_queued_commands) = command
    
  end subroutine add_to_command_queue
  
  
  
  
  
  !> Retrieve a command from the command queue (currently not used!)
  subroutine get_from_command_queue(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(out)    :: command !< Command to be executed
    integer,            intent(out)    :: ierr    !< Error flag
    
    ierr = 0
    
    if ( n_queued_commands < 1 ) then
      write(*,*) 'ERROR: Cannot get a command from an empty queue.'
      ierr = 1
      return
    end if
    
    n_queued_commands = n_queued_commands - 1
    command = command_queue(1)
    command_queue(1:n_queued_commands) = command_queue(2:n_queued_commands+1)
    
  end subroutine get_from_command_queue
  
  
  
  
  
  !> Clean up global module arrays.
  subroutine clean_up()
    if ( allocated(result) ) deallocate(result)
    if ( allocated(res2d)  ) deallocate(res2d)
    if ( allocated(res1d)  ) deallocate(res1d)
    if ( allocated(res0d)  ) deallocate(res0d)
    if ( allocated(cp)     ) deallocate(cp)
  end subroutine clean_up
  
  
  
  
  
  !> Implements the 'set variable value' command
  subroutine set(command, ierr)
  
    ! --- Routine parameters
    type(type_command), intent(in)     :: command !< Command to be executed
    integer,            intent(out)    :: ierr    !< Error flag
      
    ! --- Local variables
    character(len=128)   :: name
    character(len=1024)  :: value
    
    ierr = 0
    
    ! --- Transformation of input data
    !### check param count
    
    if ( command%n_args == 0 ) then
      call print_settings()
    else
      name  = command%args(1)
      value = command%args(2)
      call set_setting(name, value, ierr)
    end if
    
  end subroutine set
  
  
  
  
  
  !> List all existing restart files
  subroutine timesteps()
    
    character(len=256)  :: filename
    logical             :: file_exists
    integer             :: i, i_fmt
    
    write(*,'(a)') 'Available restart files:'
    do i = 0, 999999
      i_fmt = restart_file_exists(i)
      if (i_fmt>0) write(*,'(i7)',advance='no') i
    end do
    write(*,*)
    
  end subroutine timesteps
  
  
  
  
  
  !> Determine the postproc output directory
  subroutine set_postproc_dir(command, ierr)
    
    use phys_module
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    character(len=256) ::  dirname
    
    ierr = 0
    
    ! --- Some checks.
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    dirname = trim(command%args(1))//'/'
    
    call system('mkdir -p '//trim(dirname))
    DIR = dirname
    dir_created = .true.
    
  end subroutine set_postproc_dir
  
  
  
  
  
  !> Load a specific namelist input file
  subroutine load_namelist(command, ierr)
    
    use phys_module     
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    character(len=1024) ::  filename
    logical             ::  file_exists
    
    ierr = 0
    
    ! --- Some checks.
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    
    filename = trim(command%args(1))
    inquire (file=filename, exist=file_exists)
      
    ! --- Read the input namelist file
    if (file_exists) then
      call initialise_parameters(0, filename)
      input_loaded = .true.
      input_file   = filename
    else
      ierr = 1
      write(*,*) 'ERROR: input file "', trim(filename), '" does not exist.'
      call specific_help('namelist')
    end if

  end subroutine load_namelist
  





  !> Check if a restart file has already been imported
  subroutine check_step_imported(ierr)
    integer, intent(out) :: ierr !< Error flag
    
    ierr = 0
    if ( .not. step_imported ) then
      ierr = 1
      write(*,*) 'ERROR: No restart file has been imported yet. Use the "for" loop:'
      call specific_help('for')
    end if
    
  end subroutine check_step_imported
  
  
  
  
  
  !> Check if expressions have been selected.
  subroutine check_exprs_selected(ierr)
    integer, intent(out) :: ierr !< Error flag
    
    ierr = 0
    if ( expr_list%n_expr <= 0 ) then
      ierr = 1
      write(*,*) 'ERROR: No physical expressions selected yet. Use command "expressions":'
      call specific_help('expressions')
    end if
    
  end subroutine check_exprs_selected
  
  
  
  
  
  !> Check number of arguments correct.
  subroutine check_args(nargs,ierr,ok1,ok2,ok3,ok4)
    integer, intent(in)              :: nargs               !< Number of arguments.
    integer, intent(inout)           :: ierr                !< Error code.
    integer, intent(in),    optional :: ok1, ok2, ok3, ok4
    
    ierr = 1
    if ( present(ok1) .and. (nargs==ok1) ) ierr = 0
    if ( present(ok2) .and. (nargs==ok2) ) ierr = 0
    if ( present(ok3) .and. (nargs==ok3) ) ierr = 0
    if ( present(ok4) .and. (nargs==ok4) ) ierr = 0
    if ( ierr /= 0 ) write(*,*) 'ERROR: Wrong number of parameters for command.'
  end subroutine check_args
  
  
  
  
  
  !> Print usage information
  subroutine help(command, ierr)
  
    ! --- Routine parameters
    type(type_command), intent(in)  :: command !< Command to be executed
    integer,            intent(out) :: ierr    !< Error flag
    
    ! --- Local variables
    integer :: i
    
    ierr = 0
    
    if ( command%n_args == 0 ) then
      call general_help()
    else
      do i = 1, command%n_args
        call specific_help(command%args(i))
      end do
    end if
    
  end subroutine help
  
  
  
  
  
  !> Report an error message.
  subroutine report_error(routine, message, command)
    
    ! --- Routine parameters.
    character(len=*),             intent(in) :: routine
    character(len=*),             intent(in) :: message
    type(type_command), optional, intent(in) :: command
    
    write(*,*)
    write(*,*) 'ERROR in '//trim(routine)//': '//trim(message)
    write(*,*)
    
    if ( present(command) ) call specific_help(trim(command%args(0)))
    
  end subroutine report_error
  
  
  
  
  
  !> List or Select Available Expressions.
  subroutine expressions(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    if ( command%n_args == 0 ) then
      
      call print_exprs(exprs_all)
      
    else
      
      expr_list = exprs(command%args(1:command%n_args), command%n_args)
      call print_exprs(expr_list,.true.)
      
    end if
    
  end subroutine expressions
  
  


  !> List or Select Available Expressions.
  subroutine expressions_four(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    if ( command%n_args == 0 ) then
      
      call print_exprs(exprs_all_four)
      
    else
      
      expr_list_four = exprs(command%args(1:command%n_args), command%n_args, exprs_all_local=exprs_all_four)
      call print_exprs(expr_list_four,.true.)
       
    end if
    
  end subroutine expressions_four
 
   !> List or Select Available Expressions.
  subroutine expressions_int(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    if ( command%n_args == 0 ) then
      
      call print_exprs(exprs_all_int)
      
    else
      
      expr_list = exprs(command%args(1:command%n_args), command%n_args, exprs_all_local=exprs_all_int)
      call print_exprs(expr_list,.true.)
       
    end if
    
  end subroutine expressions_int
  
  
  !> Mark some expressions as coordinates.
  subroutine mark_coords(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: n_coord
    
    ierr = 0
    
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    n_coord = to_int(command%args(1), ierr); if ( ierr /= 0 ) return
    expr_list%n_coord = n_coord
    
  end subroutine mark_coords
  
  
  
  
  
  !> Auxilliary routine for file name construction.
  character(len=64) function step_range_string(min_step, max_step)

    integer, intent(in) :: min_step, max_step
    character(len=2)    :: prefix
    character(len=20)   :: init_string, end_string

    if ( loop_mode .eq. LOOP_S_MODE )  then 
      prefix='_s'
    else
      prefix='_t'
    end if

    if ( min_step /= max_step ) then
      write(init_string, rst_file_ind_fmt(1)) prefix, min_step
      write(end_string,  rst_file_ind_fmt(1)) '..', max_step
      write(step_range_string,'(a,a)') trim(init_string), trim(end_string)
    else
      write(step_range_string,rst_file_ind_fmt(1)) trim(prefix), min_step
    end if

  end function step_range_string
  
  
  
  
  
  !> Read several .h5 files and create an "average" one (average of absolute values).
  subroutine average_h5(command, first_step, ierr)
    
    use mod_export_restart
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: i
    integer, save :: prev_index
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    weight = 0.d0
    if (first_step) then
      allocate(values(n_tor,n_degrees,n_var,node_list%n_nodes))
      values = 0.d0
    else
      weight = xtime(index_now)-xtime(prev_index)
    end if
    total_weight = total_weight + weight
    prev_index = index_now
    
    do i = 1, node_list%n_nodes
      values(:,1,:,i) = values(:,1,:,i) + abs(node_list%node(i)%values(:,1,:)) * weight
      ! Since the purpose of this postproc command is to visualize the localization of a
      ! particular mode activity, we take the time average over the absolute value. In the
      ! Bezier representation, this we have to throw away the degrees of freedomn 2,3,4 in
      ! doing so, since their respective basis functions are not only positive but change
      ! sign. Consequently, the absolute value of them cannot be represented in the same
      ! basis.
      ! As a result, the created h5 file contains the time average of the absolute values
      ! with a limited resolution since only the first dof is kept on each node.
    end do
    
    ! see also average_h5_finalize below, which writes out the result
    
  end subroutine average_h5
  
  
  
  
  
  !> Read several .h5 files and create an "average" one (average of absolute values).
  subroutine average_h5_finalize(command, first_step, ierr)
    
    use mod_export_restart
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    integer :: i
    
    ierr = 0
    if ( .not. allocated(values) ) then
      write(*,*) 'average_h5_finalize called, but values not allocated!'
      ierr = 99
      return
    end if
    
    ! copy back for writing out
    do i = 1, node_list%n_nodes
      node_list%node(i)%values(:,:,:) = values(:,:,:,i) / total_weight
    end do
    call export_restart(node_list, element_list, 'jorek_average', aux_node_list)
    deallocate(values)
    
  end subroutine average_h5_finalize
  
  
  
  
  
  !> Evaluate expressions at a single point.
  subroutine energy_spectrum(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    real*8              :: tmin, tmax, s(n_tor,2), t((n_tor+1)/2,2), left(n_tor,2), right(n_tor,2)
    real*8              :: tleft, tright
    integer             :: i_file, i, j
    character(len=1024) :: filename
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,2);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    ! --- Preparation
    tmin  = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    tmax  = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    
    write(filename,'(9a)') trim(DIR), 'energyspectrum_tmin', trim(real2str(tmin,'(f12.4)')), '_tmax', &
      trim(real2str(tmax,'(f12.4)')), trim(step_range_string(index_now,index_now)), '.dat'
    
    if ( (tmin<xtime(1)) .or. (xtime(index_now)<tmax) .or. (tmax<=tmin) ) then
      write(*,*) 'ERROR in energy_spectrum: Specified time window is invalid.'
      return
    end if
    
    s(:,:) = 0.d0
    
    ! --- sum up for integration (loop over intervals between)
    do i = 2, index_now
      
      ! --- Left value for summation
      if ( (xtime(i-1) < tmin) .and. (tmin <= xtime(i)) ) then
        ! (we are at the beginning of the [tmin,tmax] interval)
        left (:,:) = ( energies(:,:,i-1) * (xtime(i)-tmin) + energies(:,:,i) * (tmin-xtime(i-1)) ) / (xtime(i)-xtime(i-1))
        tleft      = tmin
      else if ( tmin <= xtime(i-1) ) then
        ! (we are somewhere in the middle of the [tmin,tmax] interval)
        left (:,:) = energies(:,:,i-1)
        tleft      = xtime(i-1)
      else
        cycle ! present time point can be skipped
      end if
      
      ! --- Right value for summation
      if ( (xtime(i-1) < tmax) .and. (tmax <= xtime(i)) ) then
        ! (we are at the end of the [tmin,tmax] interval)
        right(:,:) = ( energies(:,:,i-1) * (xtime(i)-tmax) + energies(:,:,i) * (tmax-xtime(i-1)) ) / (xtime(i)-xtime(i-1))
        tright     = tmax
      else if ( xtime(i) < tmax ) then
        ! (we are somewhere in the middle of the [tmin,tmax] interval)
        right(:,:) = energies(:,:,i)
        tright     = xtime(i)
      else
        cycle ! present time point can be skipped
      end if
      
      s(:,:) = s(:,:) + 0.5d0 * ( left(:,:) + right(:,:) ) * ( tright - tleft )
      
    end do
    
    s(:,:) = s(:,:) / (tmax-tmin) ! normalize integral to interval length
    
    ! --- combine cosine and sine components
    t(:,:) = 0.d0
    t(1,:) = s(1,:)
    do i = 1, (n_tor-1)/2
      t(i+1,:) = s(2*i,:) + s(2*i+1,:)
    end do
    
    ! --- write to ascii file
    i_file=133
    open(i_file, file=trim(filename), form='formatted', status='replace', iostat=ierr)
    write(i_file,*) '# energy spectrum'
    write(i_file,*) '# toroidal mode number | magnetic energy spectrum | kinetic energy spectrum'
    do i = 0, (n_tor-1)/2
      write(i_file,'(i7,2es25.15)') i, t(i+1,:)
    end do
    close(i_file)
    
  end subroutine energy_spectrum
  
  
  
  
  
  !> Evaluate expressions at a single point.
  subroutine point(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    real*8  :: R, Z, phi
    integer :: units
    character(len=1024) :: filename
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,2,3);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    ! --- Preparation
    R     = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    Z     = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    units = get_int_setting('units', ierr)
    
    if (command%n_args == 3) then ! local values
      
      phi = to_float(command%args(3), ierr); if ( ierr /= 0 ) return
      
      write(filename,'(9a)') trim(DIR), 'exprs_at_R', trim(real2str(R)), '_Z', trim(real2str(Z)), '_p',  &
        trim(real2str(phi)), trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
      
      call eval_expr(ES, units, expr_list, pol_pos(node_list,element_list,ES,R=R,Z=Z),             &
        tor_pos(phi=phi), result, ierr)
      
      call reduce_result_to_0d(ierr, result, res0d, 1, 1, 1)
      
    else ! toroidally averaged values
      
      write(filename,'(9a)') trim(DIR), 'exprs_at_R', trim(real2str(R)), '_Z', trim(real2str(Z)),        &
        '_toroidally-averaged', trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
      
      call eval_expr(ES, units, expr_list, pol_pos(node_list,element_list,ES,R=R,Z=Z),             &
        tor_pos(nphi=4*n_plane), result, ierr)
      
      call apply_four_filter(result, simple_filter(n=0), expr_list%n_coord, ierr)
      call reduce_result_to_0d(ierr, result, res0d, 1, 1, 1)
      
    end if
    
    call write_ascii_0d(ierr, ES, expr_list, res0d, FORM_TABLE, header=first_step,                 &
      filename=trim(filename), append=(.not.first_step), blanks=.false.)
    
  end subroutine point
  
  
  
  
  
  !> Evaluate expressions on the midplane.
  subroutine midplane(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, npts, side
    character(len=1024) :: filename, comment, s
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0,1);    if ( ierr /= 0 ) return
    call check_step_imported(ierr);              if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);             if ( ierr /= 0 ) return
    
    units = get_int_setting('units', ierr);      if ( ierr /= 0 ) return
    npts  = get_int_setting('linepoints', ierr); if ( ierr /= 0 ) return
    
    if ( command%n_args == 0 ) then
      s = 'midplane'
      side = BOTH_SIDES
    else if ( command%args(1) == 'outer' ) then
      s = 'outer-midplane'
      side = LOWFIELD_SIDE
    else if ( command%args(1) == 'inner' ) then
      s = 'inner-midplane'
      side = HIGHFIELD_SIDE
    else
      write(*,*) 'WARNING: Illegal parameter for command "midplane".'
      ierr = 1
      return
    end if
    
    write(filename,'(4a)') trim(DIR), 'exprs_'//trim(s)//                                                &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    write(comment,'(a,i6.6)') 'time step #', index_now
    
    call midplane_profile(node_list, element_list, ES, units, expr_list, res1d, side, npts,        &
      ierr, filename=trim(filename), append=(.not.first_step), comment=trim(comment) )
    
  end subroutine midplane
  
  
  
  
  
  !> Evaluate expressions on the midplane.
  subroutine midplane2d(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, npts, nphi, side
    character(len=1024) :: filename, comment, s
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0,1);     if ( ierr /= 0 ) return
    call check_step_imported(ierr);               if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);              if ( ierr /= 0 ) return
    
    units = get_int_setting('units', ierr);       if ( ierr /= 0 ) return
    npts  = get_int_setting('linepoints', ierr);  if ( ierr /= 0 ) return
    nphi  = get_int_setting('tor_points', ierr);  if ( ierr /= 0 ) return
    
    if ( command%n_args == 0 ) then
      s = 'midplane2d'
      side = BOTH_SIDES
    else if ( command%args(1) == 'outer' ) then
      s = 'outer-midplane2d'
      side = LOWFIELD_SIDE
    else if ( command%args(1) == 'inner' ) then
      s = 'inner-midplane2d'
      side = HIGHFIELD_SIDE
    else
      write(*,*) 'WARNING: Illegal parameter for command "midplane2d".'
      ierr = 1
      return
    end if
    
    write(filename,'(4a)') trim(DIR), 'exprs_'//trim(s)//                                               &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    write(comment,'(a,i6.6)') 'time step #', index_now
    
    call midplane_plane(node_list, element_list, ES, units, expr_list, res2d, side, npts, nphi,          &
      ierr, filename=trim(filename), append=(.not.first_step), comment=trim(comment) )
    
  end subroutine midplane2d
  
  
  
  
  
  !> Expressions along a line in the poloidal plane.
  subroutine pol_line(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    real*8  :: Rstart, Zstart, Rend, Zend, phi
    integer :: units, npts
    character(len=1024) :: filename, comment
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,5);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    ! --- Preparation
    Rstart = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    Zstart = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    Rend   = to_float(command%args(3), ierr); if ( ierr /= 0 ) return
    Zend   = to_float(command%args(4), ierr); if ( ierr /= 0 ) return
    phi    = to_float(command%args(5), ierr); if ( ierr /= 0 ) return
    units  = get_int_setting('units', ierr);      if ( ierr /= 0 ) return
    npts   = get_int_setting('linepoints', ierr); if ( ierr /= 0 ) return
    
    write(filename,'(15a)') trim(DIR), 'exprs_along_line_R', trim(real2str(Rstart)), '..',               &
      trim(real2str(Rend)), '_Z', trim(real2str(Zstart)), '..', trim(real2str(Zend)), '_p',        &
      trim(real2str(phi)), trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    write(comment,'(a,i6.6)') 'time step #', index_now
    
    call pol_lineout(node_list, element_list, ES, units, expr_list, res1d, phi, Rstart, Zstart,    &
      Rend, Zend, npts, ierr, filename, append=(.not.first_step), comment=trim(comment) )
    
  end subroutine pol_line
  
   !> Integrate expressions along a line in the poloidal plane.
  subroutine int_along_pol_line(command, first_step, ierr)

    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag

    ! --- Local variables
    real*8  :: Rstart, Zstart, Rend, Zend, phi
    integer :: units, npts
    character(len=1024) :: filename, comment

    ierr = 0

    ! --- Some checks
    call check_args(command%n_args,ierr,5);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return

    ! --- Preparation
    Rstart = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    Zstart = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    Rend   = to_float(command%args(3), ierr); if ( ierr /= 0 ) return
    Zend   = to_float(command%args(4), ierr); if ( ierr /= 0 ) return
    phi    = to_float(command%args(5), ierr); if ( ierr /= 0 ) return
    units  = get_int_setting('units', ierr);      if ( ierr /= 0 ) return
    npts   = get_int_setting('linepoints', ierr); if ( ierr /= 0 ) return

    write(filename,'(15a)') trim(DIR), 'integrate_exprs_along_line_R', trim(real2str(Rstart)), '..',             &
      trim(real2str(Rend)), '_Z', trim(real2str(Zstart)), '..', trim(real2str(Zend)), '_p',                &
      trim(real2str(phi)), trim(step_range_string(loop_min_step,loop_max_step)), '.dat'

    write(comment,'(a,i6.6)') 'time step #', index_now

    call int_along_pol_lineout(node_list, element_list, ES, units, expr_list, the_sum, phi, Rstart, Zstart,    &
      Rend, Zend, npts, ierr, filename, append=(.not.first_step), comment=trim(comment) )

  end subroutine int_along_pol_line
 
  
  
  
  !> Expressions along a toroidal line.
  subroutine tor_line(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    real*8  :: R, Z, phi_start, phi_end
    integer :: units, npts
    character(len=1024) :: filename, comment
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,4);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    ! --- Preparation
    R         = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    Z         = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    phi_start = to_float(command%args(3), ierr); if ( ierr /= 0 ) return
    phi_end   = to_float(command%args(4), ierr); if ( ierr /= 0 ) return
    units     = get_int_setting('units', ierr);      if ( ierr /= 0 ) return
    npts      = get_int_setting('linepoints', ierr); if ( ierr /= 0 ) return
    
    write(filename,'(15a)') trim(DIR), 'exprs_along_line_R', trim(real2str(R)), '_Z', trim(real2str(Z)), &
      '_p', trim(real2str(phi_start)), '..', trim(real2str(phi_end)),                              &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    write(comment,'(a,i6.6)') 'time step #', index_now
    
    call tor_lineout(node_list, element_list, ES, units, expr_list, res1d, phi_start, phi_end, R,  &
      Z, npts, ierr, filename, append=(.not.first_step), comment=trim(comment) )
    
  end subroutine tor_line
  
  
  
  
  
  !> Expressions in a rectangular area.
  subroutine rectangle(command, first_step, ierr, only_n0, res2D_out)
    
    use mod_position, only: pol_pos, tor_pos
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    logical, optional,  intent(in)  :: only_n0     !< Only use n=0 component
    
    real*8, allocatable, optional, intent(inout) :: res2D_out(:,:,:)
    
    ! --- Local variables
    real*8  :: Rmin, Rmax, Zmin, Zmax, phi
    integer :: nR, nZ, units
    logical :: just_n0
    character(len=1024) :: filename, comment
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,7);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    ! --- Preparation
    Rmin      = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    Rmax      = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    nR        = to_int  (command%args(3), ierr); if ( ierr /= 0 ) return
    Zmin      = to_float(command%args(4), ierr); if ( ierr /= 0 ) return
    Zmax      = to_float(command%args(5), ierr); if ( ierr /= 0 ) return
    nZ        = to_int  (command%args(6), ierr); if ( ierr /= 0 ) return
    phi       = to_float(command%args(7), ierr); if ( ierr /= 0 ) return
    units     = get_int_setting('units', ierr);      if ( ierr /= 0 ) return
    
    write(filename,'(15a)') trim(DIR), 'exprs_Rmin', trim(real2str(Rmin)), '_Rmax', trim(real2str(Rmax)),&
      '_Zmin', trim(real2str(Zmin)), '_Zmax', trim(real2str(Zmax)), '_phi', trim(real2str(phi)),   &
      trim(step_range_string(index_now,index_now)), '.h5'
      
    comment = 'Output produced by jorek2_postproc command "rectangle"'

    just_n0 = .false.
    if (present(only_n0)) then
      just_n0 = only_n0
    endif
    
    call eval_expr(ES, units, expr_list,                                                           &
       pol_pos(node_list,element_list,ES,Rmin=Rmin,Rmax=Rmax,nR=nR,Zmin=Zmin,Zmax=Zmax,nZ=nZ),     &
       tor_pos(phi=phi), result, ierr,only_n0=just_n0)
    
    call reduce_result_to_2d(ierr, result, res2d, i1=1)

    if (.not. present(res2D_out)) then
      call write_hdf5_2d(ierr, expr_list, res2d, trim(filename), comment=trim(comment), include_time=.true.)
    endif

    if (present(res2D_out)) then
      allocate(res2D_out(size(res2d,1), size(res2d,2),size(res2d,3)))
      res2D_out = res2d
    endif
    
    if ( allocated(result) ) deallocate(result)
    if ( allocated(res2d ) ) deallocate(res2d )
    
  end subroutine rectangle
  
  
  
  

  !> Expressions in a rectangular area.
  subroutine rectangular_torus(command, first_step, ierr)
    
    use mod_position, only: pol_pos, tor_pos
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    real*8  :: Rmin, Rmax, Zmin, Zmax, phimin, phimax
    integer :: nR, nZ, nphi, units
    character(len=1024) :: filename, comment
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,9);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    ! --- Preparation
    Rmin      = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    Rmax      = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    nR        = to_int  (command%args(3), ierr); if ( ierr /= 0 ) return
    Zmin      = to_float(command%args(4), ierr); if ( ierr /= 0 ) return
    Zmax      = to_float(command%args(5), ierr); if ( ierr /= 0 ) return
    nZ        = to_int  (command%args(6), ierr); if ( ierr /= 0 ) return
    phimin    = to_float(command%args(7), ierr); if ( ierr /= 0 ) return
    phimax    = to_float(command%args(8), ierr); if ( ierr /= 0 ) return
    nphi      = to_float(command%args(9), ierr); if ( ierr /= 0 ) return
    units     = get_int_setting('units', ierr);      if ( ierr /= 0 ) return
    
    write(filename,'(15a)') trim(DIR), 'exprs_Rmin', trim(real2str(Rmin)), '_Rmax', trim(real2str(Rmax)),&
                                      '_Zmin', trim(real2str(Zmin)), '_Zmax', trim(real2str(Zmax)),&
                              '_phimin', trim(real2str(phimin)), '_phimax', trim(real2str(phimax)),&
      trim(step_range_string(index_now,index_now)), '.h5'
      
    comment = 'Output produced by jorek2_postproc command "rectangular_torus"'
    
    call eval_expr(ES, units, expr_list,                                                           &
       pol_pos(node_list,element_list,ES,Rmin=Rmin,Rmax=Rmax,nR=nR,Zmin=Zmin,Zmax=Zmax,nZ=nZ),     &
       tor_pos(phistart=phimin, phiend=phimax, nphi=nphi), result, ierr)
    
    call write_hdf5_3d(ierr, expr_list, result, trim(filename), comment=trim(comment), include_time=.true.)
    
    if ( allocated(result) ) deallocate(result)
    
  end subroutine rectangular_torus





  !> Expressions in the computational boundary
  subroutine boundary_quantities(command, first_step, ierr, res2d_tmp)
    
    use mod_position, only: bnd_pos, tor_pos
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    real*8, allocatable, optional, intent(out) :: res2d_tmp(:,:,:)
    
    ! --- Local variables
    real*8  :: phimin, phimax
    integer :: nR, nZ, nphi, units, n_elm_pts, i_phi
    type(t_pol_pos_list), save :: pol_pos_list
    type(t_tor_pos_list), save :: tor_pos_list
    character(len=1024) :: filename, comment
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0,3);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);            if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);           if ( ierr /= 0 ) return
    
    ! --- Preparation
    if (command%n_args == 3) then
      phimin    = to_float(command%args(1),     ierr); if ( ierr /= 0 ) return
      phimax    = to_float(command%args(2),     ierr); if ( ierr /= 0 ) return
      nphi      = to_int(command%args(3),       ierr); if ( ierr /= 0 ) return
    else
      phimin    = 0.d0 
      phimax    = 1.d0
      nphi      = 1
    endif

    units     = get_int_setting('units',      ierr); if ( ierr /= 0 ) return 
    n_elm_pts = get_int_setting('nsub_bnd', ierr); if ( ierr /= 0 ) return

    write(filename,'(4a)') trim(DIR), 'boundary_quantities',                                          &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    ! Create set of R, Z points on the boundary (including normals)
    pol_pos_list = bnd_pos(node_list, element_list, bnd_node_list, bnd_elm_list, n_elm_pts)
    tor_pos_list = tor_pos(phistart=phimin, phiend=phimax, nphi=nphi)

    ! Evaluate expressions 
    call eval_expr(ES, units, expr_list, pol_pos_list, tor_pos_list, result, ierr)

    call reduce_result_to_2d(ierr, result, res2d, i2=1)  ! res2d(phi, i_bnd, expression)

    if ( allocated(res1d) ) deallocate(res1d)   
    allocate( res1d(size(res2d,2),size(res2d,3)) )

    write(comment,'(a,i6.6, a, 1ES14.6)') 'time step #', index_now, ",  t_now = ", t_now 

    if (present(res2d_tmp)) then
      allocate( res2d_tmp(size(res2d,1),size(res2d,2),size(res2d,3)) )
      res2d_tmp = res2d
    else
      ! --- Print every toroidal angle plane
      do i_phi = 1, nphi
        res1d = res2d(i_phi,:,:)
        if ( i_phi==1 ) then
          call write_ascii_1d(ierr, ES, expr_list, res1d, FORM_TABLE, header=.true.,           &
          filename=trim(filename), append=(.not. first_step), blanks=.true., comment=trim(comment))
        else
          call write_ascii_1d(ierr, ES, expr_list, res1d, FORM_TABLE, header=.false.,           &
          filename=trim(filename), append=(.true.), blanks=.false.)
        endif
      enddo
    endif
    
    if ( allocated(result) ) deallocate(result)
    
  end subroutine boundary_quantities 





  !> Toroidally and poloidally averaged expressions.
  subroutine average(command, first_step, ierr, res1d_tmp, flux_av)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    real*8, allocatable, optional, intent(out) :: res1d_tmp(:,:)
    logical, optional, intent(in)   :: flux_av     !< Perform proper flux average
    
    ! --- Local variables
    integer :: units, npts, nsmall, i_exp, nmaxstep
    real*8  :: deltaphi, PsiNmin, PsiNmax
    character(len=1024) :: filename, comment
    type(t_pol_pos_list), save :: pol_pos_list
    type(t_tor_pos_list), save :: tor_pos_list
    type(t_expr_list)   :: el      ! selected expressions (+ unity for the flux-surface average)
    logical             :: fav     ! flux-surface average <f> (weight dl/B_p) instead of theta* average
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0,1);  if ( ierr /= 0 ) return
    fav = .false.
    if ( present(flux_av) ) fav = flux_av
    if ( command%n_args == 1 ) then
      if ( trim(command%args(1)) /= 'flux_av' ) then
        write(*,*) 'ERROR: the only argument of average is flux_av'
        ierr = 1
        return
      end if
      fav = .true.
    end if
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    units    = get_int_setting('units', ierr)
    npts     = get_int_setting('surfaces', ierr)
    nsmall   = get_int_setting('nsmallsteps', ierr)
    nmaxstep = get_int_setting('nmaxsteps', ierr)
    deltaphi = get_float_setting('deltaphi', ierr)
    PsiNmin  = get_float_setting('rad_range_min', ierr)
    PsiNmax  = get_float_setting('rad_range_max', ierr)
    
    write(filename,'(4a)') trim(DIR), 'exprs_averaged',                                                  &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    if ( fav ) write(filename,'(4a)') trim(DIR), 'exprs_flux_averaged',                                &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    ! ### is nTht and nphi really chosen well???
    pol_pos_list = pol_pos(node_list, element_list, ES, nPsiN=npts, nTht=max(150,6*n_plane),                &
      nsmallsteps=nsmall, nmaxsteps=nmaxstep, deltaphi=deltaphi, PsiNmax=PsiNmax, PsiNmin=PsiNmin )
    tor_pos_list = tor_pos(nphi=max(n_plane,2))

    ! --- The theta* average weights with dl/(R^2 B_p); <f> = <R^2 f>_theta* / <R^2>_theta* (weight dl/B_p)
    el = expr_list
    if ( fav ) call add(el, 'unity       ', 'Just unity, used to get R^2 average                   ')

    call eval_expr(ES, units, el, pol_pos_list, tor_pos_list, result, ierr, fav)
    call apply_four_filter(result, simple_filter(m=0,n=0), el%n_coord, ierr)
    call reduce_result_to_1d(ierr, result, res1d, i1=1, i2=1)

    if ( fav ) then
      do i_exp = 1, el%n_expr          ! (unity, the last column, is normalised last)
        res1d(:,i_exp) = res1d(:,i_exp) / res1d(:,el%n_expr)  ! Need to normalize for flux average
      enddo
    endif
    
    if (present(res1d_tmp)) then
      allocate( res1d_tmp(size(res1d,1),size(res1d,2)) )
      res1d_tmp = res1d
    else
      write(comment,'(a,i6.6)') 'time step #', index_now
    
      call write_ascii_1d(ierr, ES, el, res1d, FORM_TABLE, header=.true.,                            &
        filename=trim(filename), append=(.not.first_step), blanks=.true., comment=trim(comment))
    endif
    
  end subroutine average
  
  
  
  
  
  !> Output equilibrium information.
  subroutine equil_params(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, i_file
    character(len=1024) :: filename, status, access
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    units = get_int_setting('units', ierr)
    
    write(filename,'(4a)') trim(DIR), 'equil_params',                                                    &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=133
    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      write(i_file,'(a)') '# time                R_axis              Z_axis              '//       &
        'Psi_axis            R_xpoint(1)         Z_xpoint(1)         Psi_xpoint(1)       '//       &
        'R_xpoint(2)         Z_xpoint(2)         Psi_xpoint(2)       R_lim               '//       &
        'Z_lim               Psi_lim             Psi_bnd'
    end if
    
    write(i_file,'(es20.13,33f20.16)') time_now, ES%R_axis, ES%Z_axis, ES%Psi_axis, ES%R_xpoint(1),&
      ES%Z_xpoint(1), ES%Psi_xpoint(1), ES%R_xpoint(2), ES%Z_xpoint(2), ES%Psi_xpoint(2), ES%R_lim,&
      ES%Z_lim, ES%Psi_lim, ES%Psi_bnd
    
    close(i_file)
    
  end subroutine equil_params




  
  !> Write out SPI related information
  subroutine spi_state(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, i_file, i
    character(len=1024) :: filename, status, access
    real*8 :: R_av, Z_av, phi_av, shard_atoms_left, atoms_left, abl_tot, xx, yy, zz
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    units = get_int_setting('units', ierr)
    
    write(filename,'(4a)') trim(DIR), 'spi', trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=133
    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    xx         = 0.d0
    yy         = 0.d0
    zz         = 0.d0
    atoms_left = 0.d0
    abl_tot    = 0.d0
    
    do i = 1, n_spi_tot
      shard_atoms_left = 4./3.*PI*pellets(i)%spi_radius**3 * pellet_density * 1.d20
      
      atoms_left = atoms_left + shard_atoms_left
      
      xx = xx + pellets(i)%spi_R * cos(pellets(i)%spi_phi) * shard_atoms_left
      yy = yy - pellets(i)%spi_R * sin(pellets(i)%spi_phi) * shard_atoms_left
      zz = zz + pellets(i)%spi_Z                           * shard_atoms_left
      
      abl_tot = abl_tot + pellets(i)%spi_abl
    end do
    
    if ( atoms_left /= 0.d0 ) then
      R_av   = sqrt( xx**2 + yy**2 ) / atoms_left
      Z_av   = Z_av                  / atoms_left
      phi_av = -atan2( yy, xx )      / atoms_left
      if ( phi_av < 0.d0 ) phi_av = phi_av + 2.d0*PI
    else
      R_av   = 0.d0
      Z_av   = 0.d0
      phi_av = 0.d0
    end if
    
    if ( first_step ) then
      write(i_file,'(a)') '# time                R_average           Z_average           '//       &
        'phi_average         atoms_left          ablation_rate'
    end if
    
    write(i_file,'(es20.13,3f20.16,3es20.12)') time_now, R_av, Z_av, phi_av, atoms_left, abl_tot
    
    close(i_file)
    
  end subroutine spi_state



  !> Write out SPI shards characteristics
  subroutine shards(command, ierr)

    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer             :: i_file, i_spi, units, i
    real*8              :: radmin, radmax
    character(len=1024) :: filename, status, access
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    units = get_int_setting('units', ierr)
    
    i_file = 133
    
    do i = 1, 4 ! write four different files
    
      if ( i == 1 ) then
        write(filename,'(4a)') trim(DIR), 'shards', trim(step_range_string(index_start,index_start)), '.txt'
        radmin=-1.d99
        radmax=+1.d99
      else if ( i == 2 ) then
        write(filename,'(4a)') trim(DIR), 'ablated-shards', trim(step_range_string(index_start,index_start)), '.txt'
        radmin=-1.d99
        radmax=0.d0
      else if ( i == 3 ) then
        write(filename,'(4a)') trim(DIR), 'active-shards', trim(step_range_string(index_start,index_start)), '.txt'
        radmin=0.d0
        radmax=+1.d99
      else if ( i == 4 ) then
        write(filename,'(4a)') trim(DIR), 'shards-m3dc1-format', trim(step_range_string(index_start,index_start)), '.txt'
      end if
      
      call open_ascii_file(ierr, i_file, filename, .false.)
      
      if ( i < 4 ) then
        
        write(i_file,'(a)') '# i_spi       R [m]          Z [m]         phi [rad]      '//&
             'VR [m/s]       VZ [m/s]      VRxZ [m/s]     radius [m]    abl [atoms/s]  atomic ratio   '//&
             'quantities_evaluated_at_shards'
        
        do i_spi = 1, n_spi_tot
        
          if ( (pellets(i_spi)%spi_radius <= radmin) .or. (pellets(i_spi)%spi_radius > radmax) ) cycle
          
          call eval_expr(ES, units, expr_list,  &
            pol_pos(node_list,element_list,ES,R=pellets(i_spi)%spi_R,Z=pellets(i_spi)%spi_Z),  &
            tor_pos(phi=pellets(i_spi)%spi_phi), result, ierr)
          
          call reduce_result_to_0d(ierr, result, res0d, 1, 1, 1)
        	
          write(i_file,'(i7,9999es15.7)') i_spi, pellets(i_spi)%spi_R, pellets(i_spi)%spi_Z, pellets(i_spi)%spi_phi, &
            pellets(i_spi)%spi_Vel_R, pellets(i_spi)%spi_Vel_Z, pellets(i_spi)%spi_Vel_RxZ, &
            pellets(i_spi)%spi_radius, pellets(i_spi)%spi_abl, pellets(i_spi)%spi_species, res0d
          
        end do
        
        close(i_file)
        
      else
        
        do i_spi = 1, n_spi_tot
          write(i_file,'(8es15.7)') pellets(i_spi)%spi_R, pellets(i_spi)%spi_phi, pellets(i_spi)%spi_Z, &
            pellets(i_spi)%spi_Vel_R, pellets(i_spi)%spi_Vel_RxZ, pellets(i_spi)%spi_Vel_Z, &
            pellets(i_spi)%spi_radius, (1.d0 - pellets(i_spi)%spi_species)/(1.d0 + pellets(i_spi)%spi_species)
        end do
        
      end if
      
    end do
    
  end subroutine shards



  !> Output integrated poloidal current that is normal to the boudary and
  !! toroidal peaking factor (TPF)
  subroutine I_halo_TPF(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: i_file
    character(len=1024) :: filename, status, access
    real*8 :: I_halo, TPF  
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    write(filename,'(4a)') trim(DIR), 'I_halo_TPF',  &
       trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=133

    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      write(i_file,'(a)') '#               time            I_halo [MA]             TPF'
    end if
    
    call integrated_normal_bnd_curr(node_list, bnd_node_list, bnd_elm_list, I_halo, TPF, .true.)
 
    write(i_file,'(3es20.9)') time_now, I_halo, TPF 
    
    close(i_file)

  end subroutine I_halo_TPF
  
  
  
  
  
  
  !> Output 2d integrals.
  subroutine int2d(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, i_file
    character(len=1024) :: filename, status, access
    real*8 :: aminor, Bgeo, current, beta_p, beta_t, beta_n, density, density_in, density_out,     &
      pressure, pressure_in, pressure_out, heat_src_in, heat_src_out, part_src_in, part_src_out
    real*8 :: fact_mu_zero, fact_ne
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    units = get_int_setting('units', ierr)
    
    write(filename,'(4a)') trim(DIR), 'int2d',                                                           &
      trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=133
    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      write(i_file,'(a)') '#               time            pressure         pressure_in        ' //&
        'pressure_out             density          density_in         density_out              ' //&
        'beta_n              beta_t              beta_p            current'
    end if
    
    if ( units == SI_UNITS ) then
      fact_mu_zero = MU_zero
      fact_ne      = central_density * 1.d20
    else
      fact_mu_zero = 1.d0
      fact_ne      = 1.d0
    end if
    
    call integrals(node_list, element_list, ES%R_axis, ES%Z_axis, ES%psi_axis, ES%R_xpoint,        &
      ES%Z_xpoint, ES%psi_xpoint, ES%psi_lim, aminor, Bgeo, current, beta_p, beta_t, beta_n,       &
      density, density_in, density_out, pressure, pressure_in, pressure_out, heat_src_in,          &
      heat_src_out, part_src_in, part_src_out)
    
    write(i_file,'(33es20.13)') time_now, pressure/fact_mu_zero, pressure_in/fact_mu_zero,         &
      pressure_out/fact_mu_zero, density*fact_ne, density_in*fact_ne, density_out*fact_ne, beta_n, &
      beta_t, beta_p, current
    
    close(i_file)
    
  end subroutine int2d
 



 
  
  !> Output 3d integrals.
  subroutine int3D(command, first_step, ierr)
    
    use mod_integrals3D_nompi

    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: i_file, i, units
    character(len=1024) :: filename, status, access
    real*8, allocatable :: res(:)
    character(len=23)   :: s

    ierr = 0

    ! --- Some checks
    call check_args(command%n_args,ierr,0,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);            if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);           if ( ierr /= 0 ) return
    units = get_int_setting('units', ierr)

    allocate(res(expr_list%n_expr))
    res = 0.d0   
 
    write(filename,'(4a)') trim(DIR), 'integrals3D',  &
       trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=133

    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      do i = 1, expr_list%n_expr
        s = trim(expr_list%expr(i)%name)
        write(i_file,'(a)',advance='no') s
      end do
      write(i_file,'(a)')
    end if
    close(i_file)
   
    exclude_n0 = .false.
    exclude_n0 = get_log_setting('exclude_n0', ierr) 
    call int3d_new(0, node_list, element_list, bnd_node_list, bnd_elm_list, expr_list, res, units, exclude_n0)        

    call write_ascii_0d(ierr, ES, expr_list, res, FORM_TABLE, header=.false.,                   &
     filename=filename, append=.true., blanks=.false.)
   
  end subroutine int3D
  





  !> Output energies distributed among mode families. This routine is intended for use with stellarator models.
  !!
  !! The magnetic and kinetic energies are integrated over the plasma volume and separated into the configuration
  !! mode families (see: C. Schwab 1993 Phys. Fluids B 5 3195-206 Section III)
  subroutine energy3d(command, first_step, ierr)
    
    use mod_energy3D

    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: i_file, i, i_mode_family, units
    real*8, dimension(1+int(n_coord_period/2)) :: Wmag, Wkin
    character(len=1024) :: filename, status, access

    ierr = 0

    ! --- Some checks
    call check_args(command%n_args,ierr,0,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);            if ( ierr /= 0 ) return
    units = get_int_setting('units', ierr)
  
    ! Open file
    write(filename,'(4a)') trim(DIR), 'energies3D', trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    status = 'replace'; access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'; access = 'append'
    end if
    i_file=133
    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access), iostat=ierr)
    
    ! Set header for file
    if ( first_step ) then
      write(i_file,'(a)',advance='no') '# time                   '
      ! List toroidal mode families in header
      do i_mode_family = 1,1+int(n_coord_period/2)
        write(i_file,'(A7,",",I2.2,A2,1x)',advance='no') '"E_{mag', i_mode_family - 1, '}"'
      end do
      do i_mode_family = 1,1+int(n_coord_period/2)
        write(i_file,'(A7,",",I2.2,A2,1x)',advance='no') '"E_{kin', i_mode_family - 1, '}"'
      end do
      write(i_file,'(a)')
    end if
 
    ! Compute energy in mode families
    call energy3d_new(node_list,element_list,Wmag(:),Wkin(:))        

    ! Output time step to file
    write(i_file,'(12E18.8)')  time_now, Wmag(:), Wkin(:)
    close(i_file)
   
  end subroutine energy3d
  
  
 



  !> Output current density normal to the jorek boundary as a function of Rbnd
  !! and Zbnd
  subroutine jnorm_bnd_RZ(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    logical   :: bool_si_units 
    integer   :: i_plane, units
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    units = get_int_setting('units', ierr)

    i_plane  = to_int(command%args(1), ierr); if ( ierr /= 0 ) return

    if ((i_plane <= 0) .or. (i_plane > n_plane) ) then
      write(*,*) 'Incorrect i_plane, note that    0 < i_plane <= n_plane'
      return
    endif

    if ( units == SI_UNITS ) then
      bool_si_units = .true. 
    else
      bool_si_units = .false.
    end if
 
    call normal_bnd_curr(node_list, element_list, bnd_node_list, &
                            bnd_elm_list, i_plane, bool_si_units) 

  end subroutine jnorm_bnd_RZ
  
  


 
  !> Output the q-profile as a function of Psi_N
  recursive subroutine qprofile(command, first_step, ierr, q_out)
  
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    real*8, optional, allocatable,intent(out) :: q_out(:) !< Option to export q-profile

    
    ! --- Local variables
    integer                  :: k, k2, npts, i
    real*8, allocatable      :: q(:), rad(:)
    type (type_surface_list) :: surface_list
    character(len=1024)      :: filename, comment
    type(t_expr_list)        :: tmp_expr_list
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    npts  = get_int_setting('surfaces', ierr)
    
    write(filename,'(4a)') trim(DIR), 'qprofile', trim(step_range_string(loop_min_step,loop_max_step)),  &
      '.dat'
    
    ! --- Find flux surfaces and determine q-profile
    surface_list%n_psi = npts
    allocate( surface_list%psi_values(npts), q(npts), rad(npts) )
    do k = 1, npts
      surface_list%psi_values(k) = ES%psi_axis + (ES%psi_bnd - ES%psi_axis) * real(k-1)/real(npts-1)
    end do
    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)
    call determine_q_profile(node_list, element_list, surface_list, ES%psi_axis, ES%psi_xpoint,    &
      ES%Z_xpoint, q, rad)
    
    if (present(q_out)) then 
      allocate(q_out(size(q,1)))
      q_out = q
    endif
!    ! --- Clean up q-profile from "jumps" -- TODO: a better solution is needed
!    do k = 5, 1, -1
!      do i = k+1, npts-k
!        if ( abs(q(i+k)-q(i-k)) < abs(q(i)-0.5d0*(q(i+k)+q(i-k))) ) then
!          q(i) = q(i-k) + (q(i+k)-q(i-k)) * &
!            (surface_list%psi_values(i)  -surface_list%psi_values(i-k)) / &
!            (surface_list%psi_values(i+k)-surface_list%psi_values(i-k))
!        end if
!      end do
!    end do
    
    
    ! --- Write out q-profile versus Psi_n
    tmp_expr_list%n_expr = 0
    tmp_expr_list%expr(1)%name = 'Psi_n'
    tmp_expr_list%expr(2)%name = 'q'
    write(comment,'(a,i6.6)') 'time step #', index_now
    allocate(res1d(npts-2,2))
    do k2 = 1, npts-2
      k = k2 + 1 ! to avoid first and last point of q-profile which often is bad
      res1d(k2,:) = (/ get_psi_n(surface_list%psi_values(k)) , q(k) /)
    end do

    if (.not. present(q_out)) then
      call write_ascii_1d(ierr, ES, tmp_expr_list, res1d, FORM_TABLE, header=.true.,                 &
        filename=trim(filename), append=(.not.first_step), blanks=.true., comment=trim(comment))
    endif
    
    ! --- Clean up.
    if ( allocated(surface_list%psi_values)    ) deallocate(surface_list%psi_values)
    if ( allocated(surface_list%flux_surfaces) ) deallocate(surface_list%flux_surfaces)
    if ( allocated(q)                          ) deallocate(q)
    if ( allocated(rad)                        ) deallocate(rad)

  end subroutine qprofile





  !> Infinite-n ideal ballooning stability of the n=0 part of the state (see mod_ballooning).
  !!   ballooning               profile of stability, growth rate and marginal alpha
  !!   ballooning_eigfun psin   eigenfunction and coefficients along the field line on one surface
  !!   ballooning_salpha psin   largest eigenvalue on an (s, alpha) grid for one surface
  !!   ballooning_benchmark     s-alpha model test against Forest, lecture 26 (no state needed)
  subroutine ballooning(command, first_step, ierr)

    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag

    ! --- Local variables
    type(t_ball_surface), allocatable, target :: surfs(:)
    type(t_ball_case)   :: cs
    character(len=1024) :: filename, status, access
    character(len=32)   :: cmd
    integer :: nsurf, nsmall, nmaxstep, n_unst, k0, i_file, i, is, ia, nsa
    real*8  :: psin_min, psin_max, alpha_max, s_max, deltaphi, psin, lam, a1, a2, shear, shear_fd, &
      dpsin, f1, f2, an, a2n, fn, lam_c, dm_sa, pm_sa
    real*8, allocatable :: theta(:), X(:), g(:), c(:), w(:), nu(:)

    ierr = 0
    cmd  = trim(command%args(0))

    cs%np      = get_int_setting('ball_ntht', ierr)
    cs%nturns  = get_int_setting('ball_nturns', ierr)
    cs%ntheta0 = get_int_setting('ball_ntheta0', ierr)
    alpha_max  = get_float_setting('ball_alpha_max', ierr)
    s_max      = get_float_setting('ball_s_max', ierr)
    nsa        = get_int_setting('ball_nsalpha', ierr)

    ! --- s-alpha benchmark (Forest, Classic Problems in MHD, lecture 26, Eq. 26.86)
    if ( cmd == 'ballooning_benchmark' ) then
      call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
      cs%analytic = .true.
      cs%s_an     = 0.6d0
      call ball_evaluate(cs, 1.2d0, n_unst, lam, k0, .true.)
      write(*,'(a,f10.6,a)') ' s-alpha benchmark s=0.6, alpha=1.2: lambda_max =', lam,               &
        '   (lecture 26: 0.231)'
      write(filename,'(2a)') trim(DIR), 'ballooning_salpha_benchmark.dat'
      open(newunit=i_file, file=trim(filename), status='replace', action='write')
      write(i_file,'(a,f10.6)') '# s-alpha model, lambda_max(s=0.6, alpha=1.2) = ', lam
      write(i_file,'(a,3i6)') '# ball_ntht, ball_nturns, ball_ntheta0 = ', cs%np, cs%nturns, cs%ntheta0
      write(i_file,'(a)') '# s  alpha_crit_1  alpha_crit_2   (-1: no transition below ball_alpha_max)'
      do is = 1, nsa
        cs%s_an = s_max * real(is) / real(nsa)
        call ball_alpha_crit(cs, alpha_max, nint(alpha_max*20.d0), a1, a2)
        write(i_file,'(3es16.8)') cs%s_an, a1, a2
      end do
      close(i_file)
      write(*,*) 'Marginal curve written to ', trim(filename)
      return
    end if

    call check_step_imported(ierr);          if ( ierr /= 0 ) return

    nsmall   = get_int_setting('nsmallsteps', ierr)
    nmaxstep = get_int_setting('nmaxsteps', ierr)
    deltaphi = get_float_setting('deltaphi', ierr)

    select case ( cmd )

    case ( 'ballooning' )
      call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
      nsurf    = get_int_setting('surfaces', ierr)
      psin_min = get_float_setting('ball_psin_min', ierr)
      psin_max = get_float_setting('ball_psin_max', ierr)
      call ball_surfaces_from_state(node_list, element_list, ES, nsurf, psin_min, psin_max, cs%np,   &
        nsmall, nmaxstep, deltaphi, surfs, ierr)
      if ( ierr /= 0 ) return

      write(filename,'(4a)') trim(DIR), 'ballooning', trim(step_range_string(loop_min_step,          &
        loop_max_step)), '.dat'
      if ( first_step ) then
        status = 'replace'
        access = 'sequential'
      else
        status = 'old'
        access = 'append'
      end if
      open(newunit=i_file, file=trim(filename), status=trim(status), access=trim(access),           &
        action='write')
      if ( .not. first_step ) write(i_file,*)
      write(i_file,'(a,i6.6,a,es14.6)') '# time step #', index_now, '   t_now =', t_now
      write(i_file,'(a,3i6)') '# ball_ntht, ball_nturns, ball_ntheta0 = ', cs%np, cs%nturns,         &
        cs%ntheta0
      write(i_file,'(a)') '# lambda = gamma^2 (JOREK units), > 0 unstable; theta0 in rad of theta*; '&
        //'alpha_crit = -1: no transition below ball_alpha_max'
      write(i_file,'(a)') '# f_marg = alpha_crit / alpha_miller: factor on dp/dpsi (at fixed shear) to '&
        //'reach marginal stability; -1 if alpha_crit = -1'
      write(i_file,'(a)') '# alpha_crit_1/2, f_marg_1/2: self-consistent scan (local shear follows dp/dpsi);'&
        //' alpha_crit_naive, f_marg_naive: naive scan (only the curvature drive is scaled)'
      write(i_file,'(a)') '# rel_var_dP0, rel_var_FFp: poloidal variation of dP0/dpsi and of FF'''  &
        //' = -Delta*psi - R^2 dP0/dpsi on the surface (0 for a Grad-Shafranov equilibrium)'
      write(i_file,'(a)') '# D_Mercier: Mercier coefficient (< 1/4 stable); peel_margin = sqrt(1-4 D_M) - 1 '&
        //'- peel_term (> 0: peeling necessary condition satisfied if this surface were the edge; '   &
        //'Connor et al. 1998); jpar_rec: <mu0 J.B/B> from the toroidal current + Grad-Shafranov '    &
        //'(> 0 along the plasma current); jpar_jorek: <Jpar> of jorek2_postproc (n=0), for comparison'
      write(i_file,'(a)') '#      Psi_N              q          shear       shear_fd   alpha_miller'  &
        //'       dP0_dpsi    rel_var_dP0    rel_var_FFp         lambda         theta0 n_unst'     &
        //'   alpha_crit_1   alpha_crit_2       f_marg_1       f_marg_2 alpha_crit_naive   f_marg_naive'&
        //'      D_Mercier    peel_margin      peel_term       jpar_rec     jpar_jorek'
      do i = 1, nsurf
        if ( .not. surfs(i)%valid ) cycle
        cs%surf => surfs(i)
        cs%shear_factor = 1.d0
        call ball_evaluate(cs, surfs(i)%alpha0, n_unst, lam, k0, .true.)
        call ball_alpha_crit(cs, alpha_max, nint(alpha_max*20.d0), a1, a2)
        cs%drive_only = .true.
        call ball_alpha_crit(cs, alpha_max, nint(alpha_max*20.d0), an, a2n)
        cs%drive_only = .false.
        shear    = 2.d0 * surfs(i)%volume * surfs(i)%dq_dpsi    / surfs(i)%q / surfs(i)%dV_dpsi
        shear_fd = 2.d0 * surfs(i)%volume * surfs(i)%dq_dpsi_fd / surfs(i)%q / surfs(i)%dV_dpsi
        f1 = -1.d0
        f2 = -1.d0
        if ( (a1 > 0.d0) .and. (surfs(i)%alpha0 > 0.d0) ) f1 = a1 / surfs(i)%alpha0
        if ( (a2 > 0.d0) .and. (surfs(i)%alpha0 > 0.d0) ) f2 = a2 / surfs(i)%alpha0
        fn = -1.d0
        if ( (an > 0.d0) .and. (surfs(i)%alpha0 > 0.d0) ) fn = an / surfs(i)%alpha0
        write(i_file,'(10es15.6,i7,11es15.6)') surfs(i)%psin, abs(surfs(i)%q), shear, shear_fd,   &
          surfs(i)%alpha0, surfs(i)%P0p, surfs(i)%P0p_var / max(abs(surfs(i)%P0p), 1.d-300),       &
          surfs(i)%FFp_var, lam, 2.d0 * PI * real(k0) / real(cs%np), n_unst, a1, a2, f1, f2, an, fn,&
          surfs(i)%D_M, surfs(i)%peel_margin, surfs(i)%peel_term, surfs(i)%jpar_rec,              &
          surfs(i)%jpar_jorek
      end do
      close(i_file)

    case ( 'ballooning_eigfun', 'ballooning_salpha' )
      call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
      psin  = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
      ! --- Three neighbouring surfaces (needed for dV/dpsi and r_minor), the middle one is used
      dpsin = 0.002d0
      call ball_surfaces_from_state(node_list, element_list, ES, 3, psin-dpsin, psin+dpsin, cs%np,   &
        nsmall, nmaxstep, deltaphi, surfs, ierr)
      if ( ierr /= 0 ) return
      if ( .not. surfs(2)%valid ) then
        write(*,*) 'ERROR: invalid flux surface for ballooning at Psi_N =', psin
        ierr = 1
        return
      end if
      cs%surf => surfs(2)
      shear = 2.d0 * surfs(2)%volume * surfs(2)%dq_dpsi / surfs(2)%q / surfs(2)%dV_dpsi

      if ( cmd == 'ballooning_eigfun' ) then
        call ball_evaluate(cs, surfs(2)%alpha0, n_unst, lam, k0, .true.)
        call ball_eigenfunction(cs, surfs(2)%alpha0, k0, lam, theta, X, g, c, w, nu)
        write(filename,'(2a,i6.6,a)') trim(DIR), 'ballooning_eigfun_s', index_now, '.dat'
        open(newunit=i_file, file=trim(filename), status='replace', action='write')
        write(i_file,'(a,f10.6,a,es14.6,a,es14.6,a,es14.6)') '# Psi_N =', surfs(2)%psin, '  q =',   &
          abs(surfs(2)%q), '  shear =', shear, '  alpha_miller =', surfs(2)%alpha0
        write(i_file,'(a,es14.6,a,f10.6,a,i4)') '# lambda =', lam, '  theta0 =',                     &
          2.d0 * PI * real(k0) / real(cs%np), '  n_unstable =', n_unst
        write(i_file,'(a)') '#          theta              X         nu_psi              g'           &
          //'              c              w'
        do i = lbound(X,1), ubound(X,1)
          write(i_file,'(6es15.6)') theta(i), X(i), nu(i), g(i), c(i), w(i)
        end do
        close(i_file)
      else
        ! --- One map with both scans: self-consistent (local shear follows dp/dpsi) and naive
        ! --- (only the curvature drive scaled)
        write(filename,'(2a,i6.6,3a)') trim(DIR), 'ballooning_salpha_s', index_now, '_psin',           &
          trim(real2str(surfs(2)%psin)), '.dat'
        open(newunit=i_file, file=trim(filename), status='replace', action='write')
        write(i_file,'(a,f10.6,a,es14.6,a,es14.6,a,es14.6)') '# Psi_N =', surfs(2)%psin, '  q =',     &
          abs(surfs(2)%q), '  shear =', shear, '  alpha_miller =', surfs(2)%alpha0
        write(i_file,'(a)') '# lambda: self-consistent scan (local shear follows dp/dpsi, Grad-Shafranov '&
          //'variation of dp/dpsi and FF''); lambda_naive: only the curvature drive scaled (local '     &
          //'shear of the actual state kept); lambda > 0: unstable'
        write(i_file,'(a)') '# D_Mercier, peel_margin: Mercier coefficient (< 1/4 stable) and peeling margin '&
          //'(> 0: necessary condition satisfied if this surface were the edge) of the same varied '   &
          //'local equilibrium as lambda'
        write(i_file,'(a)') '#          shear          alpha         lambda   lambda_naive      D_Mercier'  &
          //'    peel_margin'
        do is = 1, nsa
          do ia = 1, nsa
            cs%drive_only = .false.
            lam = ball_salpha_lambda(cs, shear, s_max * real(is) / real(nsa),                          &
              alpha_max * real(ia) / real(nsa))
            cs%drive_only = .true.
            lam_c = ball_salpha_lambda(cs, shear, s_max * real(is) / real(nsa),                        &
              alpha_max * real(ia) / real(nsa))
            call ball_salpha_mercier(cs, shear, s_max * real(is) / real(nsa),                         &
              alpha_max * real(ia) / real(nsa), dm_sa, pm_sa)
            write(i_file,'(6es15.6)') s_max * real(is) / real(nsa),                                   &
              alpha_max * real(ia) / real(nsa), lam, lam_c, dm_sa, pm_sa
          end do
          write(i_file,*)
        end do
        close(i_file)
        cs%drive_only = .false.
      end if

    end select

    if ( allocated(surfs) ) then
      do i = 1, size(surfs)
        call ball_cleanup_surface(surfs(i))
      end do
      deallocate(surfs)
    end if

  end subroutine ballooning




  
  !> Output q over time at a certain psi_n
  subroutine q_at_given_psin(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: i_file
    character(len=1024) :: filename, status, access
    real*8 :: t_norm, psin, q_psin(2), rad(2) 
    
    type (type_surface_list) :: surface_list
 
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    psin  = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
   
    write(filename,'(5a)') trim(DIR), 'q_at_psin_', trim(real2str(psin,'(f12.4)')), &
       trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=133

    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      write(i_file,'(a)') '#               time            q'
    end if
    
    ! --- Find flux surfaces and determine q-profile
    surface_list%n_psi = 2 
    allocate( surface_list%psi_values(2) )
    surface_list%psi_values(1) = ES%psi_axis + (ES%psi_bnd - ES%psi_axis) * 0.2d0
    surface_list%psi_values(2) = ES%psi_axis + (ES%psi_bnd - ES%psi_axis) * psin

    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)
    call determine_q_profile(node_list, element_list, surface_list, ES%psi_axis, ES%psi_xpoint,    &
      ES%Z_xpoint, q_psin, rad)
    
    write(i_file,'(es20.13,es20.12)') time_now, q_psin(2) 
    
    close(i_file)

    ! --- Clean up.
    if ( allocated(surface_list%psi_values)    ) deallocate(surface_list%psi_values)
    if ( allocated(surface_list%flux_surfaces) ) deallocate(surface_list%flux_surfaces)
    
  end subroutine q_at_given_psin
  


  

  !> Real-space location of a rational surface
  subroutine find_q_surface(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: i_file, npts, npsi, i_elm, i, k, j, nplot, ip
    character(len=1024) :: filename, status, access
    real*8 :: t_norm, qvalue, ss1, dss1, ss2, dss2, tt1, dtt1, tt2, dtt2, u, si, dsi, ti, dti
    real*8 :: R, R_s, R_t, R_st, R_ss, R_tt, Z, Z_s, Z_t, Z_st, Z_ss, Z_tt
    real*8, allocatable      :: q(:), rad(:), psi_values(:)
    type (type_surface_list) :: surface_list
 
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    qvalue  = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    
    npts    = get_int_setting('surfaces', ierr)
   
    write(filename,'(5a)') trim(DIR), 'q_surface_', trim(real2str(qvalue,'(f12.4)')), &
       trim(step_range_string(index_start,index_start)), '.txt'
    status = 'replace'
    access = 'sequential'
    i_file=133

    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
      iostat=ierr)
    
    ! --- Determine q-profile
    surface_list%n_psi = npts
    allocate( surface_list%psi_values(npts), q(npts), rad(npts), psi_values(npts) )
    do k = 1, npts
      surface_list%psi_values(k) = ES%psi_axis + (ES%psi_bnd - ES%psi_axis) * real(k+1)/real(npts+2)
    end do
    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)
    call determine_q_profile(node_list, element_list, surface_list, ES%psi_axis, ES%psi_xpoint,    &
      ES%Z_xpoint, q, rad)
    
!    ! --- Clean up q-profile from "jumps" -- TODO: a better solution is needed
!    do k = 5, 1, -1
!      do i = k+1, npts-k
!        if ( abs(q(i+k)-q(i-k)) < abs(q(i)-0.5d0*(q(i+k)+q(i-k))) ) then
!          q(i) = q(i-k) + (q(i+k)-q(i-k)) * &
!            (surface_list%psi_values(i)  -surface_list%psi_values(i-k)) / &
!            (surface_list%psi_values(i+k)-surface_list%psi_values(i-k))
!        end if
!      end do
!    end do
    
    ! --- Find the PsiN locations
    npsi = 0
    do i = 2, npts-1  ! to avoid first and last point of q-profile which often is bad especially the first point is always zero
      if ( (q(i)-qvalue)*(q(i+1)-qvalue) < 0.d0 ) then ! is it between these two points?
        npsi = npsi + 1
        psi_values(npsi) = surface_list%psi_values(i) + ( surface_list%psi_values(i+1)-surface_list%psi_values(i) ) * (qvalue-q(i))/(q(i+1)-q(i))
      end if
    end do
    
    if ( npsi < 1 ) then
      write(*,*)
      write(*,*) 'WARNING: q_at_given_psin did not find a rational surface. Sign of q?'
      return
    end if
    
    ! --- Find flux surfaces and determine q-profile
    surface_list%n_psi = max(2, npsi)
    do i = 1, npsi
      surface_list%psi_values(i) = psi_values(i)
    end do

    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)
    
    ! --- Write out flux surfaces
    nplot  = 5
    do i = 1, npsi
      
      ! --- Loop over all segments of this flux surface
      do j=1,surface_list%flux_surfaces(i)%n_pieces
        
        ! --- Bezier element, in which the current flux surface segment is located
        i_elm = surface_list%flux_surfaces(i)%elm(j)
        ss1  = surface_list%flux_surfaces(i)%s(1,j)
        dss1 = surface_list%flux_surfaces(i)%s(2,j)
        ss2  = surface_list%flux_surfaces(i)%s(3,j)
        dss2 = surface_list%flux_surfaces(i)%s(4,j)
        
        tt1  = surface_list%flux_surfaces(i)%t(1,j)
        dtt1 = surface_list%flux_surfaces(i)%t(2,j)
        tt2  = surface_list%flux_surfaces(i)%t(3,j)
        dtt2 = surface_list%flux_surfaces(i)%t(4,j)
        
        ! --- Loop over nplot points in a flux surface segment
        do ip = 1, nplot
          u = -1. + 2.*float(ip-1)/float(nplot-1)
          
          ! --- Determine s and t values of the current point inside element i_elm
          call CUB1D(ss1, dss1, ss2, dss2, u, si, dsi)
          call CUB1D(tt1, dtt1, tt2, dtt2, u, ti, dti)
          
          ! --- Determine (R,Z)-coordinates of the current point on the current flux surface
          call interp_RZ(node_list, element_list, i_elm, si, ti, R, R_s, R_t, R_st, R_ss, R_tt, &
            Z, Z_s, Z_t, Z_st, Z_ss, Z_tt)
            
          ! --- Write out the (R,Z)-coordinates
          if ( xpoint .and. ( xcase /= UPPER_XPOINT ) .and. (Z < ES%Z_xpoint(1) ) ) cycle
          if ( xpoint .and. ( xcase /= LOWER_XPOINT ) .and. (Z > ES%Z_xpoint(2) ) ) cycle
          write(i_file,'(2ES16.7)') R, Z
        end do
        
        write(i_file,*)
        write(i_file,*)
      
      end do
      
    end do
    
    close(i_file)

    ! --- Clean up.
    if ( allocated(psi_values)                 ) deallocate(psi_values)
    if ( allocated(q)                          ) deallocate(q)
    if ( allocated(rad)                        ) deallocate(rad)
    if ( allocated(surface_list%psi_values)    ) deallocate(surface_list%psi_values)
    if ( allocated(surface_list%flux_surfaces) ) deallocate(surface_list%flux_surfaces)
    
  end subroutine find_q_surface
  





  !> integrals of poloidal flux contours performed as in export_helena
  !!
  !! Output columns:
  !!   Psi_n     \oint R/|gradPsi|dl_pol     \oint R*|gradPsi|dl_pol   ...
  !!
  !! Usage:
  !!   pol_contour_integrals
  !!   pol_contour_integrals <n_flux>     ! optional number of flux surfaces (default: setting "surfaces")
  subroutine pol_contour_integrals(command, first_step, ierr)

    use mod_interp, only: interp, interp_RZ
    use mod_sources

    implicit none

    ! --- Routine parameters
    type(type_command), intent(in)  :: command
    logical,            intent(in)  :: first_step
    integer,            intent(out) :: ierr

    ! --- Local variables
    type(type_surface_list) :: surface_list
    type(t_expr_list)       :: tmp_expr_list
    character(len=1024)     :: filename, comment

    integer :: n_flux, i, k, ig, i_elm
    real*8  :: s_value

    ! --- Gaussian points/weights (4-pt Gauss-Legendre on [-1,1])
    real*8 :: xgs(4), wgs(4)
    data xgs /-0.861136311594053d0, -0.339981043584856d0,  0.339981043584856d0,  0.861136311594053d0/
    data wgs / 0.347854845137454d0,  0.652145154862546d0,  0.652145154862546d0,  0.347854845137454d0/

    ! --- Variables copied from export_helena’s contour integral block
    real*8 :: rr1, drr1, rr2, drr2, ss1, dss1, ss2, dss2
    real*8 :: t, ri, dri, si, dsi
    real*8 :: dp_int, zjz_int, sum_dl, qint, dl, dp_dpsi

    real*8 :: PSgi, dPSgi_dr, dPSgi_ds, dPSgi_drs, dPSgi_drr, dPSgi_dss
    real*8 :: R0gi, dR0gi_dr, dR0gi_ds, dR0gi_drs, dR0gi_drr, dR0gi_dss
    real*8 :: T0gi, dT0gi_dr, dT0gi_ds, dT0gi_drs, dT0gi_drr, dT0gi_dss
    real*8 :: Ti0gi, dTi0gi_dr, dTi0gi_ds, dTi0gi_drs, dTi0gi_drr, dTi0gi_dss
    real*8 :: Te0gi, dTe0gi_dr, dTe0gi_ds, dTe0gi_drs, dTe0gi_drr, dTe0gi_dss
    real*8 :: ZJgi, dZJgi_dr, dZJgi_ds, dZJgi_drs, dZJgi_drr, dZJgi_dss

    real*8 :: RRgi, dRRgi_dr, dRRgi_ds, dRRgi_drs, dRRgi_drr, dRRgi_dss
    real*8 :: ZZgi, dZZgi_dr, dZZgi_ds, dZZgi_drs, dZZgi_drr, dZZgi_dss
    real*8 :: dRRgi_dt, dZZgi_dt
    real*8 :: RZjac, PSI_R, PSI_Z, grad_psi
    real*8 :: P0gi, dP0gi_dr, dP0gi_ds, P0_R, P0_Z

    real*8 :: n_prof,   dn_dpsi, dn_dz,  dn_dpsi2,  dn_dz2,  dn_dpsi_dz,  dn_dpsi3,  dn_dpsi_dz2,  dn_dpsi2_dz
    real*8 :: T_prof,   dT_dpsi, dT_dz,  dT_dpsi2,  dT_dz2,  dT_dpsi_dz,  dT_dpsi3,  dT_dpsi_dz2,  dT_dpsi2_dz
    real*8 :: Ti_prof,  dTi_dpsi,dTi_dz, dTi_dpsi2, dTi_dz2, dTi_dpsi_dz, dTi_dpsi3, dTi_dpsi_dz2, dTi_dpsi2_dz
    real*8 :: Te_prof,  dTe_dpsi,dTe_dz, dTe_dpsi2, dTe_dz2, dTe_dpsi_dz, dTe_dpsi3, dTe_dpsi_dz2, dTe_dpsi2_dz
    real*8 :: particle_source, heat_source, heat_source_i, heat_source_e

    real*8 :: psi_axis,  int1, int2, psi_val


    ierr = 0

    ! --- Checks
    call check_args(command%n_args, ierr, 0, 1); if ( ierr /= 0 ) return
    call check_step_imported(ierr);             if ( ierr /= 0 ) return

    ! --- Choose number of surfaces
    if (command%n_args == 1) then
      n_flux = to_int(command%args(1), ierr); if ( ierr /= 0 ) return
    else
      n_flux = get_int_setting('surfaces', ierr); if ( ierr /= 0 ) return
    end if
    if (n_flux < 3) then
      write(*,*) 'ERROR in qprofile_contour: need at least 3 surfaces.'
      ierr = 1
      return
    end if

    ! --- Output filename
    write(filename,'(4a)') trim(DIR), 'pol_contour_integrals', trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    write(comment,'(a,i6.6)') 'time step #', index_now

    ! --- Build Psi grid 
    surface_list%n_psi = n_flux
    allocate(surface_list%psi_values(n_flux))
    do i = 1, n_flux
      s_value = dble(i) / dble(n_flux)
      surface_list%psi_values(i) = ES%psi_axis + s_value * (ES%psi_bnd - ES%psi_axis)
    end do

    ! --- Find the surfaces
    call find_flux_surfaces(0, ES%xpoint, ES%xcase, node_list, element_list, surface_list)

    ! --- Prepare output array: (n_flux-1) rows, 18 columns
    allocate(res1d(n_flux-1, 18))

    ! --- Loop surfaces (skip i=1 like export_helena)
    do i = 2, surface_list%n_psi

      sum_dl  = 0.d0
      qint    = 0.d0
      int1    = 0.d0
      int2    = 0.d0

      do k = 1, surface_list%flux_surfaces(i)%n_pieces
        do ig = 1, 4

          t = xgs(ig)

          rr1  = surface_list%flux_surfaces(i)%s(1,k)
          drr1 = surface_list%flux_surfaces(i)%s(2,k)
          rr2  = surface_list%flux_surfaces(i)%s(3,k)
          drr2 = surface_list%flux_surfaces(i)%s(4,k)

          ss1  = surface_list%flux_surfaces(i)%t(1,k)
          dss1 = surface_list%flux_surfaces(i)%t(2,k)
          ss2  = surface_list%flux_surfaces(i)%t(3,k)
          dss2 = surface_list%flux_surfaces(i)%t(4,k)

          call CUB1D(rr1, drr1, rr2, drr2, t, ri, dri)
          call CUB1D(ss1, dss1, ss2, dss2, t, si, dsi)

          i_elm = surface_list%flux_surfaces(i)%elm(k)

          call interp(node_list,element_list,i_elm,var_psi,1,ri,si,PSgi,dPSgi_dr,dPSgi_ds,dPSgi_drs,dPSgi_drr,dPSgi_dss)

          call interp_RZ(node_list,element_list,i_elm,ri,si,RRgi,dRRgi_dr,dRRgi_ds,dRRgi_drs,dRRgi_drr,dRRgi_dss, &
                                                        ZZgi,dZZgi_dr,dZZgi_ds,dZZgi_drs,dZZgi_drr,dZZgi_dss)

          ! Avoid open flux surfaces
          if (get_psi_n(PSgi,ZZgi) >= 1.d0)  cycle

          dRRgi_dt = dRRgi_dr * dri + dRRgi_ds * dsi
          dZZgi_dt = dZZgi_dr * dri + dZZgi_ds * dsi

          dl = sqrt(dRRgi_dt**2 + dZZgi_dt**2)

          RZjac = dRRgi_dr * dZZgi_ds - dRRgi_ds * dZZgi_dr

          PSI_R = (   dPSgi_dr * dZZgi_ds - dPSgi_ds * dZZgi_dr ) / RZjac
          PSI_Z = ( - dPSgi_dr * dRRgi_ds + dPSgi_ds * dRRgi_dr ) / RZjac

          grad_psi = sqrt(PSI_R*PSI_R + PSI_Z*PSI_Z)

          sum_dl  = sum_dl  + wgs(ig) * dl
          qint    = qint    + wgs(ig) * (1.d0/(RRgi*grad_psi)) * dl
          int1    = int1    + wgs(ig) * RRgi / grad_psi * dl
          int2    = int2    + wgs(ig) * RRgi * grad_psi * dl

        end do
      end do

      if (sum_dl == 0.d0) then
        sum_dl = 1.d99
        write(*,*) 'WARNING: qprofile_contour: sum_dl==0 on surface i=', i
      end if

      psi_val = surface_list%psi_values(i)


      ! --- Get input rho and Te profiles
      call density(ES%xpoint, ES%xcase, ES%Z_axis, ES%Z_xpoint, psi_val, ES%psi_axis, ES%psi_bnd, &
                   n_prof, dn_dpsi,dn_dz,dn_dpsi2,dn_dz2,dn_dpsi_dz,dn_dpsi3,dn_dpsi_dz2, dn_dpsi2_dz)

      if ( with_TiTe ) then
        call temperature_i(ES%xpoint, ES%xcase, ES%Z_axis, ES%Z_xpoint, psi_val, ES%psi_axis, ES%psi_bnd, &
                    Ti_prof, dTi_dpsi,dTi_dz,dTi_dpsi2,dTi_dz2,dTi_dpsi_dz,dTi_dpsi3,dTi_dpsi_dz2, dTi_dpsi2_dz)

        call temperature_e(ES%xpoint, ES%xcase, ES%Z_axis, ES%Z_xpoint, psi_val, ES%psi_axis, ES%psi_bnd, &
                    Te_prof, dTe_dpsi,dTe_dz,dTe_dpsi2,dTe_dz2,dTe_dpsi_dz,dTe_dpsi3,dTe_dpsi_dz2, dTe_dpsi2_dz)
      else
        call temperature(ES%xpoint, ES%xcase, ES%Z_axis, ES%Z_xpoint, psi_val, ES%psi_axis, ES%psi_bnd, &
                    T_prof, dT_dpsi,dT_dz,dT_dpsi2,dT_dz2,dT_dpsi_dz,dT_dpsi3,dT_dpsi_dz2, dT_dpsi2_dz)
      end if

      ! --- Get input sources
#ifdef WITH_TiTe
        call sources(ES%xpoint, ES%xcase, ES%Z_axis, ES%Z_xpoint, psi_val, ES%psi_axis, ES%psi_bnd, &
                     particle_source, heat_source_i, heat_source_e)
#else
        call sources(ES%xpoint, ES%xcase, ES%Z_axis, ES%Z_xpoint, psi_val, ES%psi_axis, ES%psi_bnd, &
                     particle_source, heat_source)
#endif

      res1d(i-1,1) = get_psi_n(psi_val)
      res1d(i-1,2) = int1
      res1d(i-1,3) = int2
      res1d(i-1,4) = F0 * qint / (2.d0 * PI)
      res1d(i-1,5) = n_prof
      res1d(i-1,6) = dn_dpsi * (ES%Psi_bnd-ES%psi_axis)
      res1d(i-1,7) = particle_source
      if (with_TiTe) then
        res1d(i-1,8)  = Ti_prof 
        res1d(i-1,9)  = dTi_dpsi * (ES%Psi_bnd-ES%psi_axis)
        res1d(i-1,10) = Te_prof 
        res1d(i-1,11) = dTe_dpsi * (ES%Psi_bnd-ES%psi_axis)
        res1d(i-1,12) = Ti_prof + Te_prof 
        res1d(i-1,13) = (dTi_dpsi + dTe_dpsi) * (ES%Psi_bnd-ES%psi_axis)
        res1d(i-1,14) = heat_source_i
        res1d(i-1,15) = heat_source_e
        res1d(i-1,16) = heat_source_i + heat_source_e
      else
        res1d(i-1,8)  = T_prof  * 0.5d0
        res1d(i-1,9)  = dT_dpsi * (ES%Psi_bnd-ES%psi_axis) * 0.5d0
        res1d(i-1,10) = T_prof  * 0.5d0
        res1d(i-1,11) = dT_dpsi * (ES%Psi_bnd-ES%psi_axis) * 0.5d0
        res1d(i-1,12) = T_prof 
        res1d(i-1,13) = dT_dpsi * (ES%Psi_bnd-ES%psi_axis)
        res1d(i-1,14) = heat_source * 0.5d0
        res1d(i-1,15) = heat_source * 0.5d0
        res1d(i-1,16) = heat_source
      endif
      res1d(i-1,17) = ES%psi_axis
      res1d(i-1,18) = ES%psi_bnd

    end do ! psi surfaces

    ! --- Write out (table with header/comments like other postproc commands)
    tmp_expr_list%n_expr = 18
    tmp_expr_list%expr(1)%name = 'Psi_n'
    tmp_expr_list%expr(2)%name = 'R/|gradPsi|'
    tmp_expr_list%expr(3)%name = 'R|gradPsi|'
    tmp_expr_list%expr(4)%name = 'q'
    tmp_expr_list%expr(5)%name = 'density'
    tmp_expr_list%expr(6)%name = 'dn_dpsin'
    tmp_expr_list%expr(7)%name = 'src_part'
    tmp_expr_list%expr(8)%name = 'Ti'
    tmp_expr_list%expr(9)%name = 'dTi_dpsin'
    tmp_expr_list%expr(10)%name = 'Te'
    tmp_expr_list%expr(11)%name = 'dTe_dpsin'
    tmp_expr_list%expr(12)%name = 'T'
    tmp_expr_list%expr(13)%name = 'dT_dpsin'
    tmp_expr_list%expr(14)%name = 'src_heat_i'
    tmp_expr_list%expr(15)%name = 'src_heat_e'
    tmp_expr_list%expr(16)%name = 'src_heat'
    tmp_expr_list%expr(17)%name = 'psi_axis'
    tmp_expr_list%expr(18)%name = 'psi_bnd'

    call write_ascii_1d(ierr, ES, tmp_expr_list, res1d, FORM_TABLE, header=.true., &
      filename=trim(filename), append=(.not.first_step), blanks=.true., comment=trim(comment))

    ! --- Clean up
    if (allocated(surface_list%psi_values))    deallocate(surface_list%psi_values)
    if (allocated(surface_list%flux_surfaces)) deallocate(surface_list%flux_surfaces)

  end subroutine pol_contour_integrals



  

  subroutine zeroD_quantities(command, first_step, ierr, res_out)

    use mod_integrals3D_nompi

    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    real*8, allocatable,optional, intent(inout) :: res_out(:) 
    
    ! --- Local variables
    integer :: i_file, i, units
    character(len=1024) :: filename, status, access
    real*8, allocatable :: res(:)
    character(len=23)   :: s
    character(len=54)   :: desc

    ierr = 0

    ! --- Some checks
    call check_step_imported(ierr);            if ( ierr /= 0 ) return
    units = get_int_setting('units', ierr)

    allocate(res(exprs_all_int%n_expr+1))
    res = 0.d0  
    if (present(res_out)) then
      allocate(res_out(exprs_all_int%n_expr+1))
      res_out = 0.d0
    endif 
 
    write(filename,'(4a)') trim(DIR), 'zeroD_quantities',  &
       trim(step_range_string(loop_min_step,loop_max_step)), '.dat'
    
    status = 'replace'
    access = 'sequential'
    if ( .not. first_step ) then
      status = 'old'
      access = 'append'
    end if
    i_file=1775

    open(i_file, file=trim(filename), form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      do i = 1, exprs_all_int%n_expr
        s = trim(exprs_all_int%expr(i)%name)
        write(i_file,'(a)',advance='no') s
      end do
      write(i_file,'(a)')
    end if
    close(i_file)
 
    call int3d_new(0, node_list, element_list, bnd_node_list, bnd_elm_list, exprs_all_int, res, units)        

    if (.not. present(res_out)) then
      call write_ascii_0d(ierr, ES, expr_list, res, FORM_TABLE, header=.false.,                   &
        filename=filename, append=.true., blanks=.false.)
    endif

    i_file =1569    
    open(i_file, file='0D_quantities_list.txt', form='formatted', status=trim(status), access=trim(access),  &
        iostat=ierr)
    
    if ( first_step ) then
      write(i_file,'(a)') 'Column |  Quantity                | Description'
      write(i_file,'(a)') '-------------------------------------------------------------------------------------'
      do i = 1, exprs_all_int%n_expr
        s    = trim(exprs_all_int%expr(i)%name)
        desc = trim(exprs_all_int%expr(i)%descr)
        write(i_file,'(1I6,4a)') i,' |  ' ,s, ' | ', desc
      end do
    end if
    close(i_file)

    if (present(res_out)) then
      res_out = res
    endif
 
  end subroutine zeroD_quantities 
  
  

  
  !> Output the flux surfaces.
  recursive subroutine fluxsurfaces(command, ierr)
  
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    
    ! --- Local variables
    integer                  :: i, j, i_elm, npts, ip, nplot, i_file
    type (type_surface_list) :: surface_list
    character(len=1024)      :: filename, comment
    type(t_expr_list)        :: tmp_expr_list
    real*8                   :: psi_min, psi_max, psi_min2, psi_max2, ss1, dss1, ss2, dss2, tt1,   &
      dtt1, tt2, dtt2, u, si, dsi, ti, dti, R, R_s, R_t, R_st, R_ss, R_tt, Z, Z_s, Z_t, Z_st, Z_ss,&
      Z_tt
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    npts  = get_int_setting('surfaces', ierr)
    
    write(filename,'(4a)') trim(DIR), 'fluxsurfaces', trim(step_range_string(index_start,index_start)),  &
      '.dat'
    
    ! --- Find minimum and maximum psi values
    psi_min=+1.d99
    psi_max=-1.d99
    do i_elm = 1, element_list%n_elements
      call psi_minmax(node_list, element_list, i_elm, psi_min2, psi_max2)
      psi_min = min(psi_min,psi_min2)
      psi_max = max(psi_max,psi_max2)
    end do
    psi_min = psi_min + 0.001*(psi_max-psi_min)
    psi_max = psi_max - 0.001*(psi_max-psi_min)
    
    ! --- Find flux surfaces
    surface_list%n_psi = npts
    allocate( surface_list%psi_values(npts) )
    do i = 1, npts
      surface_list%psi_values(i) = psi_min + (psi_max-psi_min) * real(i-1)/real(npts-1)
    end do
    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)
    
    ! --- Write out flux surfaces
    nplot  = 5
    i_file = 111
    call open_ascii_file(ierr, i_file, filename, .false.)
    do i = 1, npts
      
      ! --- Loop over all segments of this flux surface
      do j=1,surface_list%flux_surfaces(i)%n_pieces
        
        ! --- Bezier element, in which the current flux surface segment is located
        i_elm = surface_list%flux_surfaces(i)%elm(j)
        ss1  = surface_list%flux_surfaces(i)%s(1,j)
        dss1 = surface_list%flux_surfaces(i)%s(2,j)
        ss2  = surface_list%flux_surfaces(i)%s(3,j)
        dss2 = surface_list%flux_surfaces(i)%s(4,j)
        
        tt1  = surface_list%flux_surfaces(i)%t(1,j)
        dtt1 = surface_list%flux_surfaces(i)%t(2,j)
        tt2  = surface_list%flux_surfaces(i)%t(3,j)
        dtt2 = surface_list%flux_surfaces(i)%t(4,j)
        
        ! --- Loop over nplot points in a flux surface segment
        do ip = 1, nplot
          u = -1. + 2.*float(ip-1)/float(nplot-1)
          
          ! --- Determine s and t values of the current point inside element i_elm
          call CUB1D(ss1, dss1, ss2, dss2, u, si, dsi)
          call CUB1D(tt1, dtt1, tt2, dtt2, u, ti, dti)
          
          ! --- Determine (R,Z)-coordinates of the current point on the current flux surface
          call interp_RZ(node_list, element_list, i_elm, si, ti, R, R_s, R_t, R_st, R_ss, R_tt, &
            Z, Z_s, Z_t, Z_st, Z_ss, Z_tt)
            
          ! --- Write out the (R,Z)-coordinates
          write(i_file,'(2ES16.7)') R, Z
        end do
        
        write(i_file,*)
        write(i_file,*)
      
      end do
      
    end do
    
    close(i_file)
    
    ! --- Clean up.
    if ( allocated(surface_list%psi_values)    ) deallocate(surface_list%psi_values)
    if ( allocated(surface_list%flux_surfaces) ) deallocate(surface_list%flux_surfaces)
    
  end subroutine fluxsurfaces
  

  !> Output the flux surface.
  subroutine fluxsurface(command, ierr)
  
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    
    ! --- Local variables
    integer                  :: i, j, i_elm, ip, nplot, i_file
    type (type_surface_list) :: surface_list
    character(len=1024)      :: filename, comment
    type(t_expr_list)        :: tmp_expr_list
    real*8                   :: psi_min, psi_max, psi_min2, psi_max2, ss1, dss1, ss2, dss2, tt1,   &
      dtt1, tt2, dtt2, u, si, dsi, ti, dti, R, R_s, R_t, R_st, R_ss, R_tt, Z, Z_s, Z_t, Z_st, Z_ss,&
      Z_tt, target_psi
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return

    target_psi = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    
    write(filename,'(5a)') trim(DIR), 'fluxsurface_at_psi_', trim(real2str(target_psi)), &
      trim(step_range_string(index_start,index_start)), '.dat'

    if (target_psi < 0.0 .or. target_psi > 1.0) then
      write(*,*), 'fluxsurface target psi must be a valid normalised psi.'
      return
    endif

    target_psi = ES%psi_axis + target_psi * (ES%psi_bnd - ES%psi_axis)

    ! --- Find flux surfaces
    surface_list%n_psi = 1
    allocate( surface_list%psi_values(1) )
    surface_list%psi_values(1) = target_psi
    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)
    
    ! --- Write out flux surfaces
    nplot  = 5
    i_file = 111
    call open_ascii_file(ierr, i_file, filename, .false.)
      
    ! --- Loop over all segments of this flux surface
    do j=1,surface_list%flux_surfaces(1)%n_pieces
      
      ! --- Bezier element, in which the current flux surface segment is located
      i_elm = surface_list%flux_surfaces(1)%elm(j)
      ss1  = surface_list%flux_surfaces(1)%s(1,j)
      dss1 = surface_list%flux_surfaces(1)%s(2,j)
      ss2  = surface_list%flux_surfaces(1)%s(3,j)
      dss2 = surface_list%flux_surfaces(1)%s(4,j)
      
      tt1  = surface_list%flux_surfaces(1)%t(1,j)
      dtt1 = surface_list%flux_surfaces(1)%t(2,j)
      tt2  = surface_list%flux_surfaces(1)%t(3,j)
      dtt2 = surface_list%flux_surfaces(1)%t(4,j)
      
      ! --- Loop over nplot points in a flux surface segment
      do ip = 1, nplot
        u = -1. + 2.*float(ip-1)/float(nplot-1)
        
        ! --- Determine s and t values of the current point inside element i_elm
        call CUB1D(ss1, dss1, ss2, dss2, u, si, dsi)
        call CUB1D(tt1, dtt1, tt2, dtt2, u, ti, dti)
        
        ! --- Determine (R,Z)-coordinates of the current point on the current flux surface
        call interp_RZ(node_list, element_list, i_elm, si, ti, R, R_s, R_t, R_st, R_ss, R_tt, &
          Z, Z_s, Z_t, Z_st, Z_ss, Z_tt)
          
        ! --- Write out the (R,Z)-coordinates
        write(i_file,'(2ES16.7)') R, Z
      end do
      
      write(i_file,*)
      write(i_file,*)
      
    end do
    
    close(i_file)
    
    ! --- Clean up.
    if ( allocated(surface_list%psi_values)    ) deallocate(surface_list%psi_values)
    if ( allocated(surface_list%flux_surfaces) ) deallocate(surface_list%flux_surfaces)
    
  end subroutine fluxsurface


  !> Output vtk file of individual terms of the RHS in elm_matrix 
  subroutine RHS_terms_vtk(command, first_step, ierr)

    use mod_vtk
    use mod_elt_matrix_fft
    use mod_clock
    use omp_lib
    use basis_at_gaussian 
    use mod_openadas, only : read_adf11
    use mod_atomic_coeff_deuterium, only: ad_deuterium
    use mpi_mod
    use mod_impurity, only: init_imp_adas
    use parse_commands, only: type_command
    use nodes_elements, only: type_element, type_node
    use mod_position, only: t_pol_pos_list, t_tor_pos_list
    
    use mod_sparse,          only: solve_sparse_system
    use mod_sparse_data,     only: type_SP_SOLVER
    use data_structure,      only: type_SP_MATRIX, type_RHS, type_thread_buffer
 
    implicit none
  
#include "r3_info.h"
   
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    real*8  :: eq_index 

    type (type_element)                   :: element
    type (type_node)                      :: nodes(n_vertex_max)
  
    type(t_pol_pos_list) :: pol_pos_list
    type(t_tor_pos_list) :: tor_pos_list

    integer,allocatable  :: ien (:,:)
    real*4,allocatable   :: xyz (:,:), scalars(:,:), scalars_o(:,:)
    character*36, allocatable :: scalar_names(:), scalar_names_o(:)
  
    integer  :: n_AA, nz_AA, index_RHS0
    integer :: k_tor, i, j, k, l, n(4), ife, m, iv, inode, index_node, index_total
    integer :: omp_nthreads, omp_tid, n_tor_local, i_order, index_large_i, index_ij
    integer :: index_RHS, k_var, i_tor, i_term, term_count, nsub, nnos, ielm, it_o
    integer :: i_bs, j_bs, ms, mt, n_basis, info
    integer ::  i_elm, in, im, mp, index_kl, ilarge, in_index, knode, im_index, index_large_k 
    integer, allocatable :: ipiv(:)
    logical :: get_terms 
    real*8,   allocatable :: result(:,:,:,:), res2d(:,:,:)
    real*8,   allocatable :: rhs(:,:), BSmat(:,:), BSmat_elm(:,:), BSmat_tmp(:,:)
    real*8  :: rhs_term(n_vertex_max*n_degrees)
    real*8  :: wst, wgauss2(n_gauss), phi_val, xjac
    real*8, allocatable     :: ELM(:,:), A_tmp(:), rhs_save(:)
    real*8, dimension(n_gauss,n_gauss) :: x_g,   x_s,   x_t,   x_ss,   x_tt,   x_st
    real*8, dimension(n_gauss,n_gauss) :: y_g,   y_s,   y_t,   y_ss,   y_tt,   y_st
    integer :: dim0, dim1, dim2, only_itor
    character(len=64)       :: file_name, label, tmp_name1, tmp_name2 
    integer   :: required,provided,StatInfo
#ifdef USE_FFTW
    real*8     :: in_fft(1:n_plane)
    complex*16 :: out_fft(1:n_plane)
#endif
    real*8 :: tsecond, sum_rhs, ftor 
    type(clcktype)           :: t_itstart, t0, t1
    TYPE(type_thread_buffer), dimension(:), allocatable :: test_struct
    
    integer   :: MPI_COMM_N, MPI_GROUP_MASTER, MPI_GROUP_WORLD, MPI_COMM_MASTER, MPI_COMM_TRANS
    integer   :: my_id, my_id_n, my_id_master
    integer   :: i_rank(n_tor), n_mpi, n_mpi_n, n_mpi_master, m_mpi, n_masters, n_mpi_trans, my_id_trans
    integer*4 :: rank, comm_size 
    integer   :: nnz
    integer*8 :: check_data
    integer, allocatable :: irn_tmp(:), jcn_tmp(:)
    
    type(type_SP_MATRIX)        :: a_mat
    type(type_RHS)              :: rhs_vec, sol_vec
    type(type_SP_SOLVER)        :: solver    


  if ((jorek_model/=500) .and. (jorek_model/=600)) then
    write(*,*) 'Sorry RHS diagnostic is only available for models 500 and 600!'
    stop
  endif

#if (JOREK_MODEL == 500) || (JOREK_MODEL==600)    
    
    ! --- Initialize FFTW
#ifdef USE_FFTW
    call dfftw_plan_dft_r2c_1d(fftw_plan,n_plane,in_fft,out_fft,FFTW_PATIENT)
#endif

#ifdef FUNNELED
    required = MPI_THREAD_FUNNELED
#else
    required = MPI_THREAD_MULTIPLE
#endif
    if (first_step) then
      call MPI_Init_thread(required, provided, StatInfo)
    endif

    ! --- Determine number of MPI procs
    call MPI_COMM_SIZE(MPI_COMM_WORLD, comm_size, ierr)
    n_mpi = comm_size
  
    ! --- Determine ID of each MPI proc
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
    my_id = rank

    ! --- Some checks
    call check_args(command%n_args,ierr,0,1);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);            if ( ierr /= 0 ) return

    nsub      = get_int_setting('nsub_vtk'      , ierr);  if ( ierr /= 0 ) return
    phi_val   = get_int_setting('vtk_phi_value' , ierr);  if ( ierr /= 0 ) return
    only_itor = get_int_setting('only_itor'     , ierr);  if ( ierr /= 0 ) return

    if (first_step) then
      ! --- Initialize ADAS
#if (defined WITH_Neutrals) || (defined WITH_Impurities)
      ! --- Read ADAS data and generate coronal equilibrium if needed
      call init_imp_adas(my_id)
#else
      if (use_imp_adas .and. (nimp_bg(1) > 0.d0)) then
        call init_imp_adas(my_id)
      endif
#endif
    endif 

    if (command%n_args > 0) then    
      eq_index  = to_int(command%args(1), ierr); 
    endif

    n_basis = n_vertex_max*n_degrees
    allocate( BSmat(n_basis, n_basis), BSmat_elm(n_basis, n_basis), ipiv(n_basis))
    allocate( BSmat_tmp(n_basis, n_basis))

    call assign_term_names()

    ! --- Initialize clock
    call clck_init()
    call r3_info_init ()

    call init_threads()  ! for OMP threads

    ! --- Allocate and initialize thread structure for calling elm_matrix
    if (allocated(test_struct))  deallocate(test_struct)
    allocate(test_struct(nbthreads))
  
    dim0 = n_tor*n_vertex_max*n_degrees*n_var
    dim1 = n_plane
    dim2 = n_vertex_max*n_var*n_degrees
 
    do i = 1, nbthreads
  
      allocate(test_struct(i)%ELM_p( dim1, dim2, dim2) )
      allocate(test_struct(i)%ELM_n( dim1, dim2, dim2) )
      allocate(test_struct(i)%ELM_k( dim1, dim2, dim2) )
      allocate(test_struct(i)%ELM_kn(dim1, dim2, dim2) )
      allocate(test_struct(i)%RHS_p( dim1, dim2      ) )
      allocate(test_struct(i)%RHS_k( dim1, dim2      ) )
      allocate(test_struct(i)%ELM(   dim0, dim0      ) )
      allocate(test_struct(i)%RHS(   dim0            ) )
      allocate(test_struct(i)%ELM_pnn(dim1, dim2, dim2) )
  
      test_struct(i)%ELM_p   = 0.d0
      test_struct(i)%ELM_n   = 0.d0
      test_struct(i)%ELM_k   = 0.d0
      test_struct(i)%ELM_kn  = 0.d0
      test_struct(i)%RHS_p   = 0.d0
      test_struct(i)%RHS_k   = 0.d0
      test_struct(i)%ELM     = 0.d0
      test_struct(i)%RHS     = 0.d0
      test_struct(i)%ELM_pnn = 0.d0
  
      allocate(test_struct(i)%eq_g    (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_s    (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_t    (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_p    (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_ss   (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_st   (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_tt   (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%eq_pp   (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%delta_g (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%delta_s (n_plane,n_var,n_gauss,n_gauss) )
      allocate(test_struct(i)%delta_t (n_plane,n_var,n_gauss,n_gauss) )
  
      test_struct(i)%eq_g    = 0.d0
      test_struct(i)%eq_s    = 0.d0
      test_struct(i)%eq_t    = 0.d0
      test_struct(i)%eq_p    = 0.d0
      test_struct(i)%eq_ss   = 0.d0
      test_struct(i)%eq_st   = 0.d0
      test_struct(i)%eq_tt   = 0.d0
      test_struct(i)%eq_pp   = 0.d0
      test_struct(i)%delta_g = 0.d0
      test_struct(i)%delta_s = 0.d0
      test_struct(i)%delta_t = 0.d0
    end do

  
    write(*,*) '******************************************************'
    write(*,*) '**** RHS diagnostic for term visualization in vtk ****'
    write(*,*) '******************************************************'
    write(*,*) ''
    write(*,*) '  OpenMP threads = ', nbthreads
    write(*,*) ''
  
    ! --- Initialize time stepping parameters
    call update_time_evol_params()
  
    if ( index_start <= 1 ) then
      tstep_prev = tstep_rst
    else
      tstep_prev = xtime(index_start) - xtime(index_start-1)
    end if
  
  
    ! --- Calculate DOFs
    index_total = -1
    do inode=1,node_list%n_nodes
      index_total = max(index_total,maxval(node_list%node(inode)%index))
    enddo
    node_list%n_dof = index_total * n_tor * n_var
  
    allocate(rhs(max_terms,node_list%n_dof))
  
    ! --- Create grid points and save them for the vtk
    nnos    = nsub*nsub*element_list%n_elements
    allocate(xyz(3,nnos))
    xyz     = 0
  
  
    call create_pol_pos(pol_pos_list, ierr, node_list, element_list, ES, grid=.true., nsub=nsub)
    call create_tor_pos(tor_pos_list, ierr, nphi=1, phi=phi_val)
  
    do i = 1, pol_pos_list%n_pos(1)
      do j = 1, pol_pos_list%n_pos(2)
        xyz(1:3,i) = (/ pol_pos_list%pos(i,j)%R, pol_pos_list%pos(i,j)%Z, 0.d0 /)
      enddo
    enddo
   
    ! --- Create vtk grid indices
    allocate(ien(4,(nsub-1)*(nsub-1)*element_list%n_elements))
    ielm  = 0
    inode = 0
    ien   = 0
  
    do i=1,element_list%n_elements
  
      do j=1,nsub
        do k=1,nsub
          inode       = inode +1
        enddo
      enddo
  
      do j=1,nsub-1
        do k=1,nsub-1
          ielm        = ielm  +1
          ien(1,ielm) = inode - nsub*nsub + nsub*(j-1) + k-1       ! indices for VTK
          ien(2,ielm) = inode - nsub*nsub + nsub*(j  ) + k-1
          ien(3,ielm) = inode - nsub*nsub + nsub*(j  ) + k
          ien(4,ielm) = inode - nsub*nsub + nsub*(j-1) + k
        enddo
      enddo
    enddo
  
    ! ------------------------- 
    ! --- Collect RHS terms ---
    ! -------------------------

    rhs = 0.0d0 
  
    call clck_time_barrier(t0)
  
    write(*,*) '  Starting element loop with elm_matrix calls, this may take a while...'
  
    ! --- Declare shared and private variables for omp
    !$omp parallel default(none) &
    !$omp   shared(element_list,node_list, ES, get_terms, BSmat, n_basis,              &
    !$omp          xpoint,xcase, rhs, my_id, test_struct,n_tor_fft_thresh)             &
    !$omp   private(ife,iv,inode,element,nodes,i_order, info,                     &
    !$omp           index_large_i,index_ij, index_node, BSmat_elm, rhs_term,           &
    !$omp           omp_nthreads,omp_tid, i_term, i,j,k,l,i_bs,j_bs,ftor,ipiv,BSmat_tmp  )
  
   ! --- omp id
#ifdef _OPENMP
    omp_nthreads = omp_get_num_threads()
    omp_tid      = 1+omp_get_thread_num()
#else
    omp_nthreads = 1
    omp_tid      = 1
#endif
  
    !$omp do schedule(runtime)
    do ife = 1, element_list%n_elements 
      
      element = element_list%element(ife)

       
      do iv = 1, n_vertex_max
        inode     = element%vertex(iv)
        nodes(iv) = node_list%node(inode)
      enddo

      call element_matrix_fft(element,nodes, xpoint, xcase, ES%R_axis, ES%Z_axis, ES%psi_axis, ES%psi_bnd,   &
       ES%R_xpoint, ES%Z_xpoint, test_struct(omp_tid)%ELM, test_struct(omp_tid)%RHS, omp_tid,       &
       test_struct(omp_tid)%ELM_p, test_struct(omp_tid)%ELM_n, test_struct(omp_tid)%ELM_k,  &
       test_struct(omp_tid)%ELM_kn, test_struct(omp_tid)%RHS_p, test_struct(omp_tid)%RHS_k, &
       test_struct(omp_tid)%eq_g, test_struct(omp_tid)%eq_s, test_struct(omp_tid)%eq_t,     &
       test_struct(omp_tid)%eq_p, test_struct(omp_tid)%eq_ss, test_struct(omp_tid)%eq_st,   &
       test_struct(omp_tid)%eq_tt, test_struct(omp_tid)%delta_g,                              &
       test_struct(omp_tid)%delta_s, test_struct(omp_tid)%delta_t, 1, n_tor, nodes,         &
       test_struct(omp_tid)%ELM_pnn, get_terms=get_terms)

      do i_term=1, max_terms
  
        do iv=1,n_vertex_max
      
          inode = element%vertex(iv)
      
          do i_order = 1, n_degrees
      
            index_node = node_list%node(inode)%index(i_order)
      
            index_large_i = n_tor * n_var * (index_node - 1)
      
            do j = 1, n_var * n_tor
      
              index_ij = n_tor * n_var * n_degrees * (iv-1) + n_tor * n_var * (i_order-1) + j   ! index in the ELM matrix
              
             !$omp atomic
              rhs(i_term, index_large_i+j) = rhs(i_term, index_large_i+j) + test_struct(omp_tid)%ELM(i_term, index_ij) 
             !$omp end atomic
            enddo 
      
          enddo ! order
        enddo ! vertex
  
      enddo ! terms
    
    enddo ! --- elements
    !$omp end do
    !$omp end parallel
    ! ----------------------------- 
    ! --- End collect RHS terms ---
    ! -----------------------------

    call clck_time_barrier(t1)
    call clck_ldiff(t0,t1,tsecond)
    write(*,*) ''
    write(*,*) '  Element loop finished in ', tsecond, ' s'
    write(*,*) ''

    nz_AA = element_list%n_elements * (n_vertex_max * n_degrees)**2
    n_AA  = maxval(node_list%node(1:node_list%n_nodes)%index(4))

    if (associated(a_mat%val))   call tr_deallocatep(a_mat%val,"a_mat%val",CAT_DMATRIX)  
    if (associated(rhs_vec%val)) call tr_deallocatep(rhs_vec%val,"rhs_vec%val",CAT_DMATRIX)  
    if (associated(a_mat%irn))   call tr_deallocatep(a_mat%irn,"a_mat%irn",CAT_DMATRIX)
    if (associated(a_mat%jcn))   call tr_deallocatep(a_mat%jcn,"a_mat%jcn",CAT_DMATRIX) 
 
    call tr_allocatep(a_mat%val,1,nz_AA,"a_mat%val",CAT_DMATRIX)
    call tr_allocatep(rhs_vec%val,1,n_AA,"rhs_vec%val",CAT_DMATRIX)
    call tr_allocatep(a_mat%irn,1,nz_AA,"a_mat%irn",CAT_DMATRIX)
    call tr_allocatep(a_mat%jcn,1,nz_AA,"a_mat%jcn",CAT_DMATRIX)
 
    a_mat%ng  = n_AA
    a_mat%nnz = nz_AA

    a_mat%irn = 0
    a_mat%jcn = 0
    a_mat%val = 0.d0
    a_mat%comm = MPI_COMM_WORLD
    rhs_vec%val = 0.d0 

    ! --- Obtain A matrix used to find node coefficients 
    wgauss2 = wgauss
    ilarge  = 0

    allocate(ELM(n_vertex_max*n_degrees, n_vertex_max*n_degrees))

    do i_elm=1,element_list%n_elements
      
      ELM = 0.d0
      element = element_list%element(i_elm)

      do m=1,n_vertex_max
        nodes(m) = node_list%node(element%vertex(m))
      enddo

      x_g = 0.d0;   x_s = 0.d0;   x_t = 0.d0;   x_ss = 0.d0;   x_st = 0.d0;   x_tt = 0.d0
      y_g = 0.d0;   y_s = 0.d0;   y_t = 0.d0;   y_ss = 0.d0;   y_st = 0.d0;   y_tt = 0.d0
 
      do i=1,n_vertex_max
        do j=1,n_degrees
          do ms=1, n_gauss
            do mt=1, n_gauss
              x_g(ms,mt)  = x_g(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
              x_s(ms,mt)  = x_s(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
              x_t(ms,mt)  = x_t(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)
    
              x_ss(ms,mt) = x_ss(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_ss(i,j,ms,mt)
              x_st(ms,mt) = x_st(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_st(i,j,ms,mt)
              x_tt(ms,mt) = x_tt(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_tt(i,j,ms,mt)
    
              y_g(ms,mt)  = y_g(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H(i,j,ms,mt)
              y_s(ms,mt)  = y_s(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_s(i,j,ms,mt)
              y_t(ms,mt)  = y_t(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_t(i,j,ms,mt)
    
              y_ss(ms,mt) = y_ss(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_ss(i,j,ms,mt)
              y_st(ms,mt) = y_st(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_st(i,j,ms,mt)
              y_tt(ms,mt) = y_tt(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_tt(i,j,ms,mt)
            enddo
          enddo
        enddo
      enddo

   
      do ms=1, n_gauss
        do mt=1, n_gauss
    
          wst  = wgauss2(ms)*wgauss2(mt)
          xjac =  x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
   
          do i=1,n_vertex_max
            do j=1,n_degrees
    
              index_ij = n_degrees*(i-1) + j   ! index in the ELM matrix
    
              do k=1,n_vertex_max
                do l=1,n_degrees
    
                  index_kl = n_degrees*(k-1) + l   ! index in the ELM matrix
    
                  ELM(index_ij,index_kl) = ELM(index_ij,index_kl)    &
                                         + xjac*x_g(ms,mt)*H(i,j,ms,mt) * h(k,l,ms,mt) * element%size(i,j)*element%size(k,l) * wst 
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
    
      ! Save contribution of this element in solver (MUMPS) format
      do i=1,n_vertex_max
    
        inode = element_list%element(i_elm)%vertex(i)
      
        do j=1,n_degrees
            
            index_ij = n_degrees*(i-1) + j    ! index in the ELM matrix
    
            index_large_i = node_list%node(inode)%index(j)  ! base index in the main matrix
    
            do k=1,n_vertex_max
          
              knode = element_list%element(i_elm)%vertex(k)
            
              do l=1,n_degrees
                
                  index_kl = n_degrees*(k-1) + l    ! index in the ELM matrix
    
                  index_large_k = node_list%node(knode)%index(l)   ! base index in the main matrix
    
                  ilarge = ilarge + 1
    
                  a_mat%irn(ilarge) = index_large_i
                  a_mat%jcn(ilarge) = index_large_k
                  a_mat%val(ilarge) = ELM(index_ij,index_kl) 
    
            enddo
          enddo
        enddo
      enddo
    enddo
    ! --- End obtain A matrix to find node coefficients
 
    allocate(A_tmp(nz_AA), irn_tmp(nz_AA), jcn_tmp(nz_AA))
    allocate(rhs_save(n_AA))
    
    A_tmp(1:nz_AA)   = a_mat%val(1:nz_AA)
    irn_tmp(1:nz_AA) = a_mat%irn(1:nz_AA)
    jcn_tmp(1:nz_AA) = a_mat%jcn(1:nz_AA)
    rhs_save(1:n_AA) = 0.d0
  
    term_count = 0  ! Counts terms with non-zero RHS
  
    write(*,*) '  Looking for non-zero terms to plot in vtk...'            
    write(*,*) ''
    write(*,*) '  Variable index     Term index '
  
    ! Export non-zero terms to vtk
    do k_var=1, n_var

      if (command%n_args == 1) then
        if (k_var /= eq_index) cycle
      endif

      do i_term=1, max_terms
       
        if (trim(term_names(k_var, i_term))=='') cycle

        sum_rhs = 0.d0
 
        ! get RHS of individual harmonics for each term
        do i_tor=1, n_tor

          if (only_itor >= 0) then
            if (only_itor /= i_tor) cycle
          endif

          ! --- Factor coming from Fourier transform
          if (i_tor>1) then
            ftor=2.d0
          else
            ftor=1.d0
          endif

          ! --- Collect RHS for a single harmonic
          do inode=1,node_list%n_nodes
            do i_order=1, n_degrees
              index_node = node_list%node(inode)%index(i_order)
              index_RHS  = n_tor*n_var*(index_node - 1) + n_tor*(k_var-1) + i_tor 
              index_RHS0 = index_node 
              rhs_save(index_RHS0) = rhs(i_term, index_RHS) / n_plane * ftor
            enddo
          enddo

          nz_AA = element_list%n_elements * (n_vertex_max * n_degrees)**2
          n_AA  = maxval(node_list%node(1:node_list%n_nodes)%index(4))
      
          if (associated(a_mat%val))   call tr_deallocatep(a_mat%val,"a_mat%val",CAT_DMATRIX)
          if (associated(a_mat%irn))   call tr_deallocatep(a_mat%irn,"a_mat%irn",CAT_DMATRIX)
          if (associated(a_mat%jcn))   call tr_deallocatep(a_mat%jcn,"a_mat%jcn",CAT_DMATRIX)
          if (associated(rhs_vec%val)) call tr_deallocatep(rhs_vec%val,"rhs_vec%val",CAT_DMATRIX)
      
          call tr_allocatep(a_mat%val,1,nz_AA,"a_mat%val",CAT_DMATRIX)
          call tr_allocatep(a_mat%irn,1,nz_AA,"a_mat%irn",CAT_DMATRIX)
          call tr_allocatep(a_mat%jcn,1,nz_AA,"a_mat%jcn",CAT_DMATRIX)
          call tr_allocatep(rhs_vec%val,1,n_AA,"rhs_vec%val",CAT_DMATRIX)
       
          a_mat%ng  = n_AA
          a_mat%nnz = nz_AA
      
          a_mat%irn = 0
          a_mat%jcn = 0
          a_mat%val   = 0.d0
          rhs_vec%val = 0.d0
      
          a_mat%val(1:nz_AA) = A_tmp(1:nz_AA) 
          a_mat%irn(1:nz_AA) = irn_tmp(1:nz_AA) 
          a_mat%jcn(1:nz_AA) = jcn_tmp(1:nz_AA) 
          rhs_vec%val(1:n_AA) = rhs_save(1:n_AA) 
        
!!!! solve here
          solver%equilibrium = .true.
          solver%verbose = .false.
          call solve_sparse_system(a_mat, rhs_vec, rhs_vec, solver)
          call solver%finalize()  

          do i = 1, pol_pos_list%n_pos(1)
    
            do iv=1, n_vertex_max
    
              do i_order=1, n_degrees
              
                index_node = pol_pos_list%pos(i,1)%nodes(iv)%index(i_order)
       
                index_RHS0 = index_node
            
                pol_pos_list%pos(i,1)%nodes(iv)%values(i_tor, i_order, 1)  = rhs_vec%val(index_RHS0) 
      
                sum_rhs = sum_rhs + abs(rhs_vec%val(index_RHS0))
              enddo
            enddo
          enddo
 
        enddo ! n_tor 
 
 
        if (sum_rhs < 1.d-30) cycle
 
        term_count = term_count + 1
  
        write(*,'(2i15.2)')  k_var, i_term
        
        it_o = term_count - 1
        if (term_count/=1) then 
          scalars_o(:, 1:it_o) = scalars(:,1:it_o)
          scalar_names_o(1:it_o) = scalar_names(1:it_o)
        endif
  
        if (allocated(scalars))      deallocate(scalars)
        if (allocated(scalar_names)) deallocate(scalar_names)
        allocate(scalars(nnos,1:term_count), scalar_names(term_count))
  
        ! --- Evaluate RHS term (Psi) in the grid points
        expr_list = exprs((/'Psi       '/), 1, 0)
  
        call eval_expr(ES, JOREK_UNITS, expr_list, pol_pos_list, tor_pos_list, result, ierr)
        call reduce_result_to_2d(ierr, result, res2d, i1=1)
  
        ! --- Save RHS values into scalar vtk vector 
        scalars(:,term_count)    = res2d(:,1,1)
        write (label,'(a, i2.2, a, i3.3)') 'RHS_', k_var, '_', i_term
        scalar_names(term_count) = trim(term_names(k_var, i_term))
  
        ! Recover old values (to append the array in fortran...) 
        if (term_count/=1) then
          scalars(:, 1:it_o) = scalars_o(:,1:it_o)
          scalar_names(1:it_o) = scalar_names_o(1:it_o)
        endif
  
        if (allocated(scalars_o))      deallocate(scalars_o)
        if (allocated(scalar_names_o)) deallocate(scalar_names_o)
        allocate(scalars_o(nnos,1:term_count), scalar_names_o(term_count))
        scalars_o(:, 1:term_count) = scalars(:,1:term_count)
        scalar_names_o(1:term_count) = scalar_names(1:term_count)
  
      enddo    ! --- max terms
  
    enddo  ! --- variables
  
    write(*,*) ''
    write(*,*) '  Writing non-zero terms to vtk...'
  
    write (tmp_name1,'(a,a)') trim(DIR), 'RHS.'
    write (tmp_name2,rst_file_ind_fmt(1)) trim(tmp_name1), index_start
    write (file_name,'(a,a)') trim(tmp_name2), '.vtk'
    call write_vtk(file_name,xyz,ien,9,scalar_names,scalars)
  
    write(*,*) '  Finished writing vtk'
   
    deallocate(rhs, scalars, scalar_names, scalars_o, scalar_names_o, result, res2d)
    !deallocate(test_struct) ! this causes crash even in develop

#ifdef USE_FFTW
    call dfftw_destroy_plan(fftw_plan)
#endif
    
#endif  

  end subroutine RHS_terms_vtk   
 
  !> Output the separatrix.
  recursive subroutine separatrix(command, ierr, R_sep, Z_sep)
  
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    real*8, optional, allocatable, intent(inout) :: R_sep(:), Z_sep(:)

    ! --- Local variables
    integer                  :: i, j, i_elm, npts, ip, nplot, i_file, i_count
    type (type_surface_list) :: surface_list
    character(len=1024)      :: filename, comment
    type(t_expr_list)        :: tmp_expr_list
    real*8                   :: psi_min, psi_max, psi_min2, psi_max2, ss1, dss1, ss2, dss2, tt1,   &
      dtt1, tt2, dtt2, u, si, dsi, ti, dti, R, R_s, R_t, R_st, R_ss, R_tt, Z, Z_s, Z_t, Z_st, Z_ss,&
      Z_tt
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    write(filename,'(4a)') trim(DIR), 'separatrix', trim(step_range_string(index_start,index_start)),    &
      '.dat'
    
    ! --- Find flux surfaces
    npts = 1
    surface_list%n_psi = 1
    allocate( surface_list%psi_values(1) )
    surface_list%psi_values(1) = ES%psi_bnd
    call find_flux_surfaces(0,xpoint, xcase, node_list, element_list, surface_list)

    ! --- Write out flux surfaces
    nplot  = 5
    i_file = 111
    call open_ascii_file(ierr, i_file, filename, .false.)
    i = 1

    if (present(R_sep) .and. present(Z_sep)) then
      allocate(R_sep(surface_list%flux_surfaces(i)%n_pieces*nplot))
      allocate(Z_sep(surface_list%flux_surfaces(i)%n_pieces*nplot))
    endif

    i_count = 0

    ! --- Loop over all segments of this flux surface
    do j=1,surface_list%flux_surfaces(i)%n_pieces
      
      ! --- Bezier element, in which the current flux surface segment is located
      i_elm = surface_list%flux_surfaces(i)%elm(j)
      ss1  = surface_list%flux_surfaces(i)%s(1,j)
      dss1 = surface_list%flux_surfaces(i)%s(2,j)
      ss2  = surface_list%flux_surfaces(i)%s(3,j)
      dss2 = surface_list%flux_surfaces(i)%s(4,j)
      
      tt1  = surface_list%flux_surfaces(i)%t(1,j)
      dtt1 = surface_list%flux_surfaces(i)%t(2,j)
      tt2  = surface_list%flux_surfaces(i)%t(3,j)
      dtt2 = surface_list%flux_surfaces(i)%t(4,j)
      
      ! --- Loop over nplot points in a flux surface segment
      do ip = 1, nplot
        u = -1. + 2.*float(ip-1)/float(nplot-1)
        
        ! --- Determine s and t values of the current point inside element i_elm
        call CUB1D(ss1, dss1, ss2, dss2, u, si, dsi)
        call CUB1D(tt1, dtt1, tt2, dtt2, u, ti, dti)
        
        ! --- Determine (R,Z)-coordinates of the current point on the current flux surface
        call interp_RZ(node_list, element_list, i_elm, si, ti, R, R_s, R_t, R_st, R_ss, R_tt,      &
          Z, Z_s, Z_t, Z_st, Z_ss, Z_tt)
          
        ! --- Write out the (R,Z)-coordinates
        write(i_file,'(2ES16.7)') R, Z

        i_count = i_count + 1

        if (present(R_sep) .and. present(Z_sep)) then
          R_sep(i_count) = R
          Z_sep(i_count) = Z
        endif
      end do
      
      write(i_file,*)
      write(i_file,*)
    
    end do
    
    close(i_file)
    
    ! --- Clean up.
    if ( allocated(surface_list%psi_values)    ) deallocate(surface_list%psi_values)
    if ( allocated(surface_list%flux_surfaces) ) deallocate(surface_list%flux_surfaces)
    
  end subroutine separatrix
  
  
  
  
  
  !> Perform a 2D Fourier analysis (in straight field line coordinates).
  subroutine four2d(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, npts, nsmall, nmaxstep, n_thetastar
    real*8  :: radial_range(2), delta_phi
    character(len=1024) :: filename_start
    type(t_pol_pos_list), save :: pol_pos_list
    type(t_tor_pos_list), save :: tor_pos_list
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0);  if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    call check_exprs_selected(ierr);         if ( ierr /= 0 ) return
    
    units  = get_int_setting('units', ierr)
    npts   = get_int_setting('surfaces', ierr)
    nsmall = get_int_setting('nsmallsteps', ierr)
    nmaxstep = get_int_setting('nmaxsteps', ierr)
    delta_phi = get_float_setting('deltaphi', ierr)
    radial_range(1) = get_float_setting('rad_range_min', ierr)
    radial_range(2) = get_float_setting('rad_range_max', ierr)
    n_thetastar = get_int_setting('nTht', ierr)
    

    write(filename_start,'(3a)') trim(DIR), 'exprs_four2d', trim(step_range_string(index_now,index_now))
    write(*,*) 'Input parameters set:'
    write(*,*) 'units        =', units
    write(*,*) 'surfaces     =', npts
    write(*,*) 'nsmallsteps  =', nsmall
    write(*,*) 'nmaxsteps    =', nmaxstep
    write(*,*) 'deltaphi     =', delta_phi
    write(*,*) 'rad_range    =', radial_range
    write(*,*) 'n_thetastar  =', n_thetastar
    
    ! --- If no fourier expressions are given, output absolute values by default
    if ( expr_list_four%n_expr .eq. 0 ) then
      write(*,*) 'WARNING: No expressions for 2D Fourier analysis given. Output all components by default.'
      expr_list_four = exprs_all_four
    end if

    call fourier_analysis(node_list, element_list, ES, units, expr_list, cp, npts, ierr,           &
      filename_start, expr_list_four, nsmallsteps=nsmall, nmaxsteps=nmaxstep, deltaphi=delta_phi,  &
      rad_range=radial_range, nTht=n_thetastar)
    
  end subroutine four2d
  
  
  
  
  
  !> Output magnetic field for the Gourdon code.
  subroutine gourdon(command, first_step, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    logical,            intent(in)  :: first_step  !< First time step of a for loop?
    integer,            intent(out) :: ierr        !< Error flag
    
    ! --- Local variables
    integer :: units, npts, n_R, n_Z, n_phi, i, j, k
    character(len=1024) :: filename
    real*8 :: R_min, R_max, Z_min, Z_max, R_max2, Z_max2, phi_max2, fact_phi, fact_btor, fact_bpol,&
      tmp
    real*8, allocatable :: field(:,:,:,:)
    type(t_pol_pos_list), save :: pol_pos_list
    type(t_tor_pos_list), save :: tor_pos_list
    type(t_expr_list),    save :: tmp_expr_list
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,10); if ( ierr /= 0 ) return
    call check_step_imported(ierr);          if ( ierr /= 0 ) return
    
    ! --- Preparation
    R_min = to_float(command%args(1), ierr); if ( ierr /= 0 ) return
    R_max = to_float(command%args(2), ierr); if ( ierr /= 0 ) return
    n_R   = to_int  (command%args(3), ierr); if ( ierr /= 0 ) return
    Z_min = to_float(command%args(4), ierr); if ( ierr /= 0 ) return
    Z_max = to_float(command%args(5), ierr); if ( ierr /= 0 ) return
    n_Z   = to_int  (command%args(6), ierr); if ( ierr /= 0 ) return
    n_phi = to_int  (command%args(7), ierr); if ( ierr /= 0 ) return
    !   --- The following three parameters are correction factors which allow to
    !     transform the field between different coordinate systems.
    fact_phi  = to_float(command%args(8),  ierr); if ( ierr /= 0 ) return
    fact_btor = to_float(command%args(9),  ierr); if ( ierr /= 0 ) return
    fact_bpol = to_float(command%args(10), ierr); if ( ierr /= 0 ) return
    
    write(filename,'(3a)') trim(DIR), 'gourdon', trim(step_range_string(index_now,index_now))
    
    ! --- Take into account that the last points are not included in Gourdon format!
    R_max2   = R_max   - (R_max-R_min) / real(n_R)
    Z_max2   = Z_max   - (Z_max-Z_min) / real(n_Z)
    phi_max2 = 2.d0*pi - (2.d0*pi)     / real(n_phi)    * fact_phi
    
    ! --- Make sure that positions outside the JOREK domain get bfield=0.
    tmp = expr_outside_value
    expr_outside_value = 0.d0
    
    ! --- Calculate field components.
    if ( first_step ) then ! (Positions remain unchanged for all time steps, compute only once)
      call create_pol_pos(pol_pos_list, ierr, node_list, element_list, ES, Rmin=R_min, Rmax=R_max2,&
        nR=n_R, Zmin=Z_min, Zmax=Z_max2, nZ=n_Z)
      tor_pos_list  = tor_pos(phistart=0.d0, phiend=phi_max2, nphi=n_phi)
      tmp_expr_list = exprs((/'B_tor', 'B_R  ', 'B_Z  '/), 3)
    end if
    call eval_expr(ES, JOREK_UNITS, tmp_expr_list, pol_pos_list, tor_pos_list, result, ierr)
    if ( fact_btor /= 1.d0 ) result(:,:,:,1  ) = result(:,:,:,1  ) * fact_btor
    if ( fact_bpol /= 1.d0 ) result(:,:,:,2:3) = result(:,:,:,2:3) * fact_bpol
    allocate(field(3,0:n_R-1,0:n_Z-1,0:n_phi-1))
    !    --- Array transform for file output...
    do k = 0, n_Z-1
      do j = 0, n_R-1
        do i = 1, 3
          field(i,j,k,0:n_phi-1) = result(1:n_phi,j+1,k+1,i)
        end do
      end do
    end do
    
    ! --- Write out the data.
    open(122, file=filename, status='replace', action='write', form='unformatted', iostat=ierr)
    if (ierr /= 0) then
      write(*,*) 'ERROR in routine gourdon: Creating file "', trim(filename), '" failed.'
      return
    end if
    write(122) real(n_phi), real(n_R), real(n_Z), real(3), real(1), real(n_phi)
    write(122) (R_max+R_min)/2.d0, (Z_max+Z_min)/2.d0, (R_max-R_min)/2.d0, (Z_max-Z_min)/2.d0
    do k = 0, n_phi - 1
      write(122) field(:,:,:,k)
    end do
    close(122)
    
    ! --- Clean up.
    expr_outside_value = tmp ! restore previous value
    if ( allocated(field ) ) deallocate(field)
    
  end subroutine gourdon
  
  
  
  
  
  !> Select JOREK normalized units.
  subroutine select_jorek_units(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0); if ( ierr /= 0 ) return
    
    call set_setting('units', '0', ierr)
    
  end subroutine select_jorek_units
  
  
  
  
  
  !> Select SI units.
  subroutine select_si_units(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0); if ( ierr /= 0 ) return
    
    call set_setting('units', '1', ierr)
    
  end subroutine select_si_units
  
  
  
  
  
  !> Select JOREK normalized units in for time loop.
  subroutine select_loop_jorek_units(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0); if ( ierr /= 0 ) return
    
    call set_setting('loop_unit', '0', ierr)
    
  end subroutine select_loop_jorek_units
  
  
  
  
  
  !> Select SI units in for time loop.
  subroutine select_loop_si_units(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0); if ( ierr /= 0 ) return
    
    call set_setting('loop_unit', '1', ierr)
    
  end subroutine select_loop_si_units
  
  
  
  
  
  !> Output the computational grid.
  subroutine grid(command, ierr)
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0); if ( ierr /= 0 ) return
    
    call plot_grid(node_list, element_list, bnd_elm_list, bnd_node_list, .true., .false.,          &
      trim(step_range_string(index_now,index_now)))
    
    call system('mv '//'grid_'//trim(step_range_string(index_now,index_now))//'.dat '//trim(DIR))
    
  end subroutine grid
  
  
  
  
  
  !> Output detailed information about the computational grid.
  subroutine grid_diagnostics(command, ierr)
    
    use mod_boundary, only: log_bnd_info
    
    ! --- Routine parameters
    type(type_command), intent(in)  :: command     !< Command to be executed
    integer,            intent(out) :: ierr        !< Error flag
    
    ierr = 0
    
    ! --- Some checks
    call check_args(command%n_args,ierr,0); if ( ierr /= 0 ) return
    
    write(*,*)
    write(*,*) '*******************************************************************************'
    write(*,*) '*** Information about the computational grid **********************************'
    write(*,*) '*******************************************************************************'

    call log_grid_info(.true., node_list, element_list, trim(DIR), trim(step_range_string(index_now,index_now))//'.dat')
    
    ! --- Also write out the grid in the same way as the "grid" postproc command does
    call grid(command,ierr)
    
    write(*,*)
    write(*,*) '*** Boundary elements and nodes ***********************************************'
    call log_bnd_info(.true., node_list, bnd_node_list, bnd_elm_list, trim(DIR), trim(step_range_string(index_now,index_now))//'.dat')
    
    write(*,*) '*******************************************************************************'
    write(*,*) '*** End: Information about the computational grid *****************************'
    write(*,*) '*******************************************************************************'
    write(*,*)
    
  end subroutine grid_diagnostics
  
end module exec_commands
