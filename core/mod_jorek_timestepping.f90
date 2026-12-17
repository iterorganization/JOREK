module mod_jorek_timestepping
use mod_event
use mod_particle_sim
use iso_c_binding ! for fftw03.f03
use mod_parameters, only: n_plane
use data_structure, only: type_bnd_element_list, type_bnd_node_list, type_SP_MATRIX, type_RHS !< store these in jorek_timestep_action
use mod_simulation_data, only: type_MHD_SIM

use mod_sparse,        only: solve_sparse_system
use mod_sparse_data,   only: type_SP_SOLVER

use equil_info

implicit none

private
public jorek_timestep_action, new_jorek_timestep_action, get_tstep_n

#ifdef USE_FFTW
  include 'fftw3.f03'
#endif

type, extends(action) :: jorek_timestep_action
  integer                                       :: istep !< index in timestep size array from namelist (not jorek timestep number!)
    !< MPI settings
  integer                                       :: my_id = 0
  integer                                       :: n_mpi = 1  

  logical                                       :: setup_done = .false. !< have we set up the solvers etc?
#ifdef USE_FFTW
  real*8                                        :: in_fft(1:n_plane)
  complex*16                                    :: out_fft(1:n_plane)
#endif

  type(t_equil_state)                           :: es !< Information about the equilibrium

  integer, dimension(:), pointer                :: local_elms => null()
  integer                                       :: n_local_elms  
  integer, dimension(:), pointer                :: index_min => null(), index_max => null() !< division of work across processes

  ! Coupling data for in construct_matrix
  type(type_node_list), pointer                 :: node_list => null() !< Current node list
  type(type_node_list), pointer                 :: aux_node_list => null() !< Current node list for particles
  type(type_element_list), pointer              :: element_list => null() !< Current element list    
  type(type_bnd_element_list), pointer          :: bnd_elm_list !< List of boundary elements
  type(type_bnd_node_list), pointer             :: bnd_node_list !< List of boundary nodes.  
  type(type_node_list), pointer                 :: auxiliary_node_list => null()

  ! MHD solver
  type(type_SP_MATRIX)                          :: a_mat
  type(type_RHS)                                :: rhs_vec
  type(type_RHS)                                :: deltas
  type(type_SP_SOLVER)                          :: solver
  type(type_MHD_SIM)                            :: mhd_sim
  
  logical                                       :: freeboundary
  logical                                       :: restart
  
  integer                                       :: sr_n_tor !< to pass sr%n_tor for direct construction
  real*8                                        :: time_evol_zeta_scheme = 0.d0 !< configured time_evol_zeta before step-1 override
  real*8                                        :: tstep_prev_rst        = 0.d0 !< previous timestep size from restart file

  ! Optionally update the start time of anohter event
  type(event), pointer :: extra_event => null()
  
contains
  procedure :: do => do_jorek_timestep
end type
interface jorek_timestep_action
  module procedure new_jorek_timestep_action
end interface

contains


function new_jorek_timestep_action(auxiliary_node_list) result(new)
  type(jorek_timestep_action) :: new
  type(type_node_list), intent(in), target,  optional :: auxiliary_node_list
  if (present(auxiliary_node_list)) new%auxiliary_node_list => auxiliary_node_list
  new%istep = 1
  new%name = "JOREK timestep"
end function new_jorek_timestep_action


!> Initialise parameters for the solvers used in JOREK and perform
!> other preliminary work to be done once before solving
subroutine setup_solvers(this, sim)
  use phys_module
  use nodes_elements
  use mod_clock,            only: clck_init
  use live_data,            only: init_live_data
  use mod_live_data_core,   only: write_live_data_all
  use mpi_mod
  use tr_module
  use mod_boundary,         only: boundary_from_grid
  use mod_global_matrix_structure
  use vacuum
  use vacuum_response,      only: get_vacuum_response, update_response, init_wall_currents, I_coils
  use vacuum_equilibrium,   only: import_external_fields
  use mod_startup_teardown, only: sanity_checks
  use mod_log_params,       only: log_parameters
  use mod_exchange_indices, only: exchange_indices

  implicit none

  class(jorek_timestep_action), intent(inout) :: this
  type(particle_sim),           intent(inout) :: sim

  real*8 :: psi_xpoint(2), R_xpoint, Z_xpoint, s_xpoint, t_xpoint
  integer :: i_elm_xpoint, ifail
  real*8 :: psi_lim, R_lim, Z_lim

  integer :: index_size, id_elements !< number of elements locally
  integer :: inode, ierr, i, block_size, n_masters

  write(*,*) 'setting up the solvers'
  call tr_meminit(sim%my_id, sim%n_mpi)
  call tr_resetfile()

  ! Initialize clock
  call clck_init()
  call r3_info_init()

  ! Initialise mode and mode_type arrays
  call det_modes()

  ! Initialise the data writing 
  if (sim%my_id .eq. 0) then
    call init_live_data()

    if (restart) then
      do i = 1, index_start
       if ( sim%my_id == 0 ) call write_live_data_all(i)
!      call write_live_data_vacuum(index_now, diag_coil_curr)
      end do
    endif
  endif

  ! --- flag that this is a particle simulation
  use_particles = .true.
  
  ! --- Initialize the vacuum part.
  call vacuum_init(sim%my_id, freeboundary_equil, freeboundary, resistive_wall)

  ! --- Set time-stepping scheme
  call update_time_evol_params()
  this%time_evol_zeta_scheme = time_evol_zeta

  ! --- Determine previous timestep from restart file for variable-dt Gears
  if (sim%my_id == 0) then
    if (index_start <= 0) then
      this%tstep_prev_rst = 0.d0
    else if (index_start == 1) then
      this%tstep_prev_rst = max(tstep_rst, 0.d0)
    else if (allocated(xtime)) then
      this%tstep_prev_rst = xtime(index_start) - xtime(index_start-1)
      if (this%tstep_prev_rst <= 0.d0 .and. tstep_rst > 0.d0) this%tstep_prev_rst = tstep_rst
    else
      this%tstep_prev_rst = max(tstep_rst, 0.d0)
    end if
  end if
  call MPI_Bcast(this%tstep_prev_rst, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

  ! --- Write out all parameters defined in parameters and the namelist input file.
  call log_parameters(sim%my_id)

  ! Warn on doing stupid stuff
  call sanity_checks(sim%my_id, sim%n_mpi, 7, 7) ! #### the 7, 7 is just a dummy that needs to be removed later on; the sanity_checks should anyway not be part of setup_solvers in the end (to be addressed in a separate pull request) @TODO

  ! --- Exchange node indices so that the free boundary rows are spread over all MPI tasks,
  !     as jorek2_main does after reading a restart file. Every task holds the same node_list
  !     here, so all tasks build the same exchange table. Restart files are still written
  !     in the natural order (see the export_restart calls in do_jorek_timestep).
  if ( freeboundary .and. freeb_change_indices ) call exchange_indices(sim%fields%node_list, sim%my_id, sim%n_mpi, .false.)

  ! Initialise the boundary element and node list
  if (sim%my_id .eq. 0) then
    call boundary_from_grid(sim%fields%node_list, sim%fields%element_list, bnd_node_list, bnd_elm_list, output_bnd_elements)
  endif

  call broadcast_boundary(sim%my_id, bnd_elm_list, bnd_node_list)

  ! --- Fill the vacuum response matrices for freeboundary computations
  if ( freeboundary ) then
  
    call get_vacuum_response(sim%my_id, sim%fields%node_list, bnd_elm_list, bnd_node_list, freeboundary_equil, resistive_wall)

    call update_response(sim%my_id,get_tstep_n(1), resistive_wall)
    
    call import_external_fields('coil_field.dat', sim%my_id)
    
    call set_coil_curr_time_trace()

    call read_axis_profile(sim%my_id)
    
    call MPI_BCAST(wall_curr_initialized, 1 , MPI_LOGICAL,          0, MPI_COMM_WORLD, ierr)

    if ( (.not. restart) .or. (.not. wall_curr_initialized) ) then
      call init_wall_currents(sim%my_id, resistive_wall)
    endif
  
  end if


  if (RMP_on) then
     if (sim%my_id == 0) then
        call read_RMP_profiles(bnd_node_list)
     endif
     call broadcast_RMP_profiles(sim%my_id, bnd_node_list)        ! psi_RMP profiles
  endif

  ! nodes, elements, bnd_nodes and phys have already been broadcast

  call update_equil_state(sim%my_id, sim%fields%node_list, sim%fields%element_list, bnd_elm_list, xpoint, xcase)
  this%es = ES

  if ( freeboundary ) then
     call broadcast_vacuum(sim%my_id, resistive_wall)
  end if

  if ( sim%my_id == 0 ) then
    call print_equil_state(.true.)
    call save_special_points('special_equilibrium_points.dat', .false., ierr)
  end if

   ! --- Initialize FFTW
#ifdef USE_FFTW
  call dfftw_plan_dft_r2c_1d(fftw_plan,n_plane,this%in_fft,this%out_fft,FFTW_PATIENT)
#endif

  !***********************************************************************
  !*              distribute nodes and elements over mpi's               *
  !***********************************************************************
  index_size  = sim%n_mpi
  id_elements = sim%my_id

  call tr_allocatep(this%local_elms,1,sim%fields%element_list%n_elements,"local_elms",CAT_FEM)


  this%a_mat%comm = MPI_COMM_WORLD
  
  this%mhd_sim%my_id         = sim%my_id
  this%mhd_sim%n_mpi         = sim%n_mpi
  this%mhd_sim%freeboundary  = freeboundary
  this%mhd_sim%restart       = restart

  this%mhd_sim%node_list     => sim%fields%node_list
  this%mhd_sim%element_list  => sim%fields%element_list    
  this%mhd_sim%local_elms    => this%local_elms

  this%mhd_sim%bnd_node_list => bnd_node_list
  this%mhd_sim%bnd_elm_list  => bnd_elm_list
    
  this%mhd_sim%sr_n_tor      = sr%n_tor  
  
  call distribute_nodes_elements(id_elements, this%mhd_sim%n_mpi, index_size, this%mhd_sim%node_list, this%mhd_sim%element_list, .false., this%mhd_sim%local_elms, & 
                                   this%mhd_sim%n_local_elms, this%mhd_sim%restart, this%mhd_sim%freeboundary, this%a_mat)

  call update_deltas(this%mhd_sim%node_list,this%deltas)
                                   
  call global_matrix_structure(this%mhd_sim%node_list, this%mhd_sim%element_list, this%mhd_sim%bnd_elm_list, this%mhd_sim%freeboundary,&
                                 this%mhd_sim%local_elms, this%mhd_sim%n_local_elms, this%a_mat, i_tor_min=1, i_tor_max=n_tor)                                   

  call MPI_Barrier(MPI_COMM_WORLD,ierr)
  
  call this%solver%setup()
  this%setup_done = .true.

  if (.not. associated(aux_node_list)) then 
    allocate(aux_node_list) ! information of particle moments is stored in aux_list
    call init_node_list(aux_node_list, n_nodes_max, aux_node_list%n_dof, n_aux_var)
  endif

end subroutine setup_solvers


!> Perform a single jorek timestep, with timestep size from current time - last time
!> Notes:
!> - STOP_NOW file handling does not work
!> - set_trap_sigterm() is not setup yet
subroutine do_jorek_timestep(this, sim, ev)
  use phys_module
  use nodes_elements
  use mod_clock
  use global_distributed_matrix
  use mod_bootstrap_functions, only: bootstrap_find_minRad, bootstrap_get_q_and_ft_splines
  use live_data
  use mod_live_data_core,      only: write_live_data_all
  use tr_module,               only: tr_print_memsize, tr_resetfile
  use mod_export_restart
  use mod_import_restart,      only: rst_file_ind_fmt
  use construct_matrix_mod
  use pellet_module
  use vacuum
  use vacuum_response,         only: update_response
  use mod_fields_linear
  use mod_expression,          only: exprs_all_int, init_expr
  use mod_integrals3D
  use mod_exchange_indices,    only: exchange_indices

#if (defined WITH_Neutrals) && (!defined WITH_Impurities)
  use mod_neutral_source
#endif
#ifdef WITH_Impurities
  use mod_injection_source
#endif

  class(jorek_timestep_action), intent(inout) :: this
  type(particle_sim), intent(inout)           :: sim
  type(event), intent(inout), optional        :: ev

  real*8         :: dt, dt_jorek
  type(clcktype) :: t0, t1, t_itstart
  real*8         :: tsecond
  logical        :: solve_only

  real*8         :: W_mag(n_tor), W_kin(n_tor), growth_mag, growth_kin, growth_mag0, growth_kin0
  real*8         :: density_tot,density_in,density_out,pressure_tot,pressure_in,pressure_out,Bgeo
  real*8         :: kin_par_tot, kin_par_in, kin_par_out, mom_par_tot, mom_par_in, mom_par_out
  real*8, allocatable :: res(:)

  real*8         :: mindelta, maxdelta, sum_deltas
  character*8    :: label, itlabel
  character*14   :: fileout
  integer        :: i, n_spi_begin

  real*8,dimension(n_var) :: varmin,varmax

  call init_expr()
  allocate(res(exprs_all_int%n_expr+1))
  res = 0.d0  

  ! Get the timestep size
  dt_jorek = get_tstep_n(this%istep)
  if (dt_jorek .eq. 0.d0) then
    write(*,*) "Jorek timestep is 0, assuming end of simulation."
    sim%stop_now = .true.
    return
  end if
  tstep = dt_jorek !< Update the jorek timestep for use in mod_elt_matrix
  dt = dt_jorek * sim%t_norm

  if (.not. this%setup_done) then
    t_now = sim%time / sim%t_norm  
    index_now = index_start
    if (sim%my_id .eq. 0) write(*,"(A,f16.8,A,g13.6,A)") "INFO: JOREK timestep: ", dt_jorek, " = ", dt, " s"
    call setup_solvers(this, sim)
  end if

  index_now = index_now + 1 ! we started at 0

  !< Update the jorek previous timestep for use in mod_elt_matrix.
  !< If omitted, certain models (e.g. 710+) will divide by zero.
  if ( this%istep - 1 > 0 ) then
    tstep_prev = get_tstep_n(this%istep - 1)
  else if ( index_start >= 1 .and. this%tstep_prev_rst > 0.d0 ) then
    tstep_prev = this%tstep_prev_rst
  else
    tstep_prev = tstep
    if (sim%my_id .eq. 0) write(*,*) "INFO: tstep_prev set to tstep at first iteration"
  end if

  ! Start from t=0 (no previous step / deltas == 0): use first-order BDF1 (zeta = 0)
  ! on step 1 to avoid permanently degrading Gears (BDF2) from O(h^2) to O(h).
  if (index_now <= 1) then
    time_evol_zeta = 0.d0
  else
    time_evol_zeta = this%time_evol_zeta_scheme
  end if

  ! Set up the next start time to run this
  if (present(ev)) then
    ev%start = ev%start + dt
    if (sim%my_id .eq. 0) write(*,*) "INFO: scheduling next JOREK event for ", ev%start
  end if

  if (associated(this%extra_event)) then
    this%extra_event%start = ev%start
  endif

  call clck_time_barrier(t_itstart)
  t0 = t_itstart

  if ( freeboundary ) call update_response(sim%my_id,dt_jorek, resistive_wall)

  call update_equil_state(sim%my_id, sim%fields%node_list, sim%fields%element_list, bnd_elm_list, xpoint, xcase )
  this%es = ES

  if ( sim%my_id == 0 ) call print_equil_state(.false.)
  
  ! --- Prepare minor radius and q-,ft-,B-splines for bootstrap current
  minRad=0.d0
  if (bootstrap) then
    call bootstrap_find_minRad(sim%my_id, sim%fields%node_list, sim%fields%element_list, this%es%R_axis, this%es%Z_axis, this%es%psi_axis, this%es%psi_bnd)

    call bootstrap_get_q_and_ft_splines(sim%my_id, sim%fields%node_list, sim%fields%element_list, this%es%psi_axis, this%es%psi_xpoint, this%es%R_xpoint, this%es%Z_xpoint)
  endif
  
  call clck_time_barrier(t1)
  call clck_ldiff(t0,t1,tsecond)

  ! Build the matrix 
  call clck_time_barrier(t0)

  if (use_pellet) then            ! calculating the pellet_volume (total_pellet_volume)
    pellet_volume = PI * pellet_radius**2 * 2.d0 * PI * pellet_R * (pellet_phi/PI)
    call Integrals_3D(sim%my_id, sim%fields%node_list, sim%fields%element_list, density_tot,density_in,density_out,pressure_tot,pressure_in,pressure_out, &
                                                                    kin_par_tot, kin_par_in, kin_par_out, mom_par_tot,mom_par_in, mom_par_out,varmin,varmax)
  endif

  this%mhd_sim%es => es ! assign pointer to the equilibrium state
    
  call construct_matrix(this%mhd_sim, this%mhd_sim%local_elms, this%mhd_sim%n_local_elms, this%a_mat, this%rhs_vec, harmonic_matrix=.false.)

  call clck_time_barrier(t1)
  if (sim%my_id .eq. 0) then
     call clck_ldiff(t0,t1,tsecond)
    write(*,FMT_TIMING) sim%my_id, '# Elapsed time construct_matrix :',tsecond
  endif
  
  this%solver%tstep     = tstep
  this%solver%istep     = this%istep
  this%solver%index_now = index_now
  this%solver%iterative = gmres

  call solve_sparse_system(this%a_mat, this%rhs_vec, this%deltas, this%solver)

  call clck_time(t0)
  if (this%solver%step_success) then  

    if (use_pellet) then
      pellet_volume = total_pellet_volume
      call update_pellet(sim%my_id, sim%fields%node_list, sim%fields%element_list)

      if (sim%my_id == 0) then
        xtime_pellet_R(index_now)         = pellet_R
        xtime_pellet_Z(index_now)         = pellet_Z
        xtime_pellet_psi(index_now)       = pellet_psi
        xtime_pellet_particles(index_now) = pellet_particles
        xtime_phys_ablation(index_now)    = phys_ablation
      endif
    endif

#if (defined WITH_Neutrals) || (defined WITH_Impurities)
    if (using_spi) then
      n_spi_begin = 1
      do i = 1, n_inj !< Do one update for each injection location
        if (t_now >= t_ns(i)) call update_spi(sim%my_id,sim%fields%node_list,sim%fields%element_list,i,n_spi_begin)
        n_spi_begin = n_spi_begin + n_spi(i)
      end do
    end if
#endif    

    call update_values(sim%fields%element_list, sim%fields%node_list, this%deltas)         ! add solution to node values
    call update_deltas(sim%fields%node_list, this%deltas)
    t_now = t_now + dt_jorek
  else
    if ( sim%my_id == 0 ) then
      write(*,*)
      write(*,'(a,i6.6,a)') '>>>>> NO CONVERGENCE AFTER ', this%solver%iter_gmres, ' ITERATIONS. ABORTING <<<<<'
      write(*,*)
    end if
    index_now = index_now - 1
    if (index_now >= 1) tstep = tstep_prev
    time_evol_zeta = this%time_evol_zeta_scheme
    sim%stop_now = .true.
    return
  end if
  call clck_time_barrier(t1)
  call clck_ldiff(t0,t1,tsecond)
  if (sim%my_id .eq. 0) write(*,FMT_TIMING) sim%my_id, '#  Elapsed time Final Update:',tsecond

  !--------------------------------------------------------- energies
  if (sim%my_id == 0) then
    ! This is a change from jorek2_main, where these quantities are calculated using the old xpoint and axis data
    call update_equil_state(sim%my_id,sim%fields%node_list, sim%fields%element_list, bnd_elm_list, xpoint, xcase)
    this%es = ES
    call energy(W_mag, W_kin)
    
!    call integrals(sim%fields%node_list, sim%fields%element_list,                                                         &
!        this%es%R_axis, this%es%Z_axis, this%es%psi_axis, this%es%R_xpoint, this%es%Z_xpoint,       &
!        this%es%psi_xpoint, this%es%psi_bnd, amin, Bgeo, current_t(index_now), beta_p_t(index_now), &
!        beta_t_t(index_now), beta_n_t(index_now), density_tot, density_in_t(index_now),             &
!        density_out_t(index_now), pressure_tot, pressure_in_t(index_now),                           &
!        pressure_out_t(index_now), heat_src_in_t(index_now), heat_src_out_t(index_now),             &
!        part_src_in_t(index_now), part_src_out_t(index_now))

    R_axis_t(index_now)   = this%es%R_axis
    Z_axis_t(index_now)   = this%es%Z_axis
    psi_axis_t(index_now) = this%es%psi_axis

    xtime(index_now)              = t_now
    energies(1:n_tor,1,index_now) = W_mag(1:n_tor)
    energies(1:n_tor,2,index_now) = W_kin(1:n_tor)

    mindelta = minval(this%deltas%val(1:this%deltas%n)); maxdelta = maxval(this%deltas%val(1:this%deltas%n));
    
    ! --- Output some information about the current timestep
    130 format(1x,a,i6.6,a,es10.3,a)
    131 format(1x,a,2(2(es10.2,' ...',es10.2,',')))
    132 format(1x,'-------------------------------------------------------------------')
    133 format(1x,a,2(es10.2,' at ',i10,','))
    write(*,*)
    write(*,132)
    write(*,130) 'After step ', index_now, ' (t_now=', t_now, '):'
    write(*,132)
    write(*,133) 'min,max deltas  =', mindelta, minloc(this%deltas%val(1:this%deltas%n)), maxdelta, maxloc(this%deltas%val(1:this%deltas%n))
    write(*,131) 'W_mag,_kin      =', W_mag(1), W_mag(n_tor), W_kin(1), W_kin(n_tor)
    
    Growth_mag  = 0.d0; Growth_kin  = 0.d0; Growth_mag0 = 0.d0; Growth_kin0 = 0.d0

    if (index_now > index_start+1) then
      if (n_tor .gt. 1) then
        Growth_mag  = 0.5d0*log(abs(energies(n_tor,1,index_now)/energies(n_tor,1,index_now-1)))/ tstep
        Growth_kin  = 0.5d0*log(abs(energies(n_tor,2,index_now)/energies(n_tor,2,index_now-1)))/ tstep
      else
        Growth_mag  = 0.d0
        Growth_kin  = 0.d0
      endif
      if (linear_run) then
        Growth_mag0 = 0.d0
        Growth_kin0 = 0.d0
      else
        Growth_mag0 = 0.5d0*log(abs(energies(1,1,index_now)/energies(1,1,index_now-1)))/ tstep
        Growth_kin0 = 0.5d0*log(abs(energies(1,2,index_now)/energies(1,2,index_now-1)))/ tstep
      endif
      write(*,131) 'Growth_mag,_kin =', Growth_mag0, Growth_mag, Growth_kin0, Growth_kin
    endif
    write(*,132)
    write(*,*)
  
  endif ! myid = 0


  call int3d_new(sim%my_id, sim%fields%node_list, sim%fields%element_list, bnd_node_list, bnd_elm_list, exprs_all_int, res, 1, aux_node_list=this%auxiliary_node_list)

  if (sim%my_id .eq. 0 ) then
    ! --- Output energies and growth_rates to text files during the code run
    call write_live_data(index_now)
    call write_live_data_vacuum(index_now)
  endif

  call clck_time_barrier(t1)
  call clck_ldiff(t0,t1,tsecond)

  if (sim%my_id .eq. 0) write(*,FMT_TIMING) sim%my_id, '#  Elapsed time Diagnostics :',tsecond
  
  !---------------------------------------------------------timing
  if ( this%istep == 1) then
    call r3_info_print (-3, -2, 'ITERATION    1')
  else
    call r3_info_print (this%istep, -2, 'ITERATION')
  endif
  write(itlabel,'(I8)') this%istep
  call tr_print_memsize("AfterIter"//itlabel)
  
  ! --- Write a restart file every nout timesteps
  if ( (sim%my_id == 0) .and. (mod(index_now,nout) == 0) ) then
    if ( freeboundary .and. freeb_change_indices ) call exchange_indices(sim%fields%node_list, sim%my_id, sim%n_mpi, .true.)
    write(fileout,rst_file_ind_fmt(1)) 'jorek',index_now
    call export_restart(sim%fields%node_list, sim%fields%element_list, fileout, aux_node_list)
    if ( freeboundary .and. freeb_change_indices ) call exchange_indices(sim%fields%node_list, sim%my_id, sim%n_mpi, .false.)
  endif
  
  ! --- Exit the code if NaNs are detected.
  if (associated(this%deltas%val)) then
    sum_deltas = sum(this%deltas%val(1:this%deltas%n))
    if ( sum_deltas /= sum_deltas ) then
      write(*,*)
      write(*,*) '>>>>> NaNs DETECTED: EXITING THE CODE <<<<<'
      write(*,*)
      sim%stop_now = .true.
    end if
  end if
  
  call clck_time_barrier(t1)
  call clck_ldiff(t_itstart,t1,tsecond)
  if (sim%my_id .eq. 0) write(*,FMT_TIMING) sim%my_id, '# Elapsed time ITERATION :',tsecond

  this%istep = this%istep + 1

  ! --- Exit the code on end of timestepping spec
  if (get_tstep_n(this%istep) .eq. 0.d0) then
    write(*,*) "Last timestep executed, stopping"
    sim%stop_now = .true.
  end if

  ! Write a restart file on code exit
  if (sim%stop_now .and. sim%my_id .eq. 0) then
    if ( freeboundary .and. freeb_change_indices ) call exchange_indices(sim%fields%node_list, sim%my_id, sim%n_mpi, .true.)
    call export_restart(sim%fields%node_list, sim%fields%element_list, 'jorek_restart', aux_node_list)
    if ( freeboundary .and. freeb_change_indices ) call exchange_indices(sim%fields%node_list, sim%my_id, sim%n_mpi, .false.)
  end if

  select type (fields => sim%fields)
  type is (jorek_fields_interp_linear)
    fields%time_prev = sim%time
    fields%time_now  = sim%time + dt
  end select
  time_evol_zeta = this%time_evol_zeta_scheme
end subroutine do_jorek_timestep


!> Calculate the timestep size (in jorek units) at step i by looping through the nstep_n array
function get_tstep_n(i) result(dt)
  use phys_module
  integer, intent(in) :: i
  integer :: j, n_steps_accum
  real*8  :: dt

  n_steps_accum = 0
  dt = 0.d0
  do j=1,size(tstep_n,1)
    n_steps_accum = n_steps_accum + nstep_n(j)
    if (n_steps_accum .ge. i) then
      dt = tstep_n(j)
      if (dt .eq. 0.d0) then
        write(*,*) "ERROR: No time stepping detected. Exiting."
        stop
      endif
      return
    else
      if (j .eq. size(tstep_n,1)) then
        write(*,*) "WARNING: no next timestep detected, returning 0"
      end if
    end if
  end do
end function get_tstep_n
end module mod_jorek_timestepping
