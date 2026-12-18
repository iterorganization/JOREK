!> Routines to import a restart file written out by a routine in [[export_restart]].
module mod_import_restart
implicit none

character(len=20), parameter :: rst_file_ind_fmt(2) = (/'(a,i6.6)', '(a,i5.5)'/)

contains
!> Imports a restart file written out by the routine export_restart.

subroutine import_restart(node_list, element_list, filename, format_rst, ierr, no_perturbations, aux_node_list, use_3D_rtree)

  use tr_module
  use data_structure
  use phys_module
  use pellet_module
  use equil_info
  use mod_boundary
  use basis_at_gaussian

  implicit none
  
  ! --- Routine parameters
  type(type_node_list),         intent(inout)           :: node_list
  type(type_node_list),pointer, intent(inout), optional :: aux_node_list
  type(type_element_list),      intent(inout)           :: element_list
  character*(*)          ,      intent(in)              :: filename
  integer,                      intent(out)             :: ierr
  integer,                      intent(in)              :: format_rst  ! format of restart file 
  logical, optional,            intent(in)              :: no_perturbations ! don't initialize new harmonics
  logical, optional,            intent(in)              :: use_3D_rtree ! use 3D rtree for stellarator model
 
  ! --- Local parameters
  type (type_bnd_element_list)           :: bnd_elm_list    
  type (type_bnd_node_list)              :: bnd_node_list 

  ! Initialise basis functions before element tree is populated
  call initialise_basis()
  
  if ( rst_hdf5 == 0 ) then
    write(*,*) " Restart from BINARY file " // trim(filename) // '.rst'
    if(present(aux_node_list)) then 
      call import_binary_restart(node_list=node_list, element_list=element_list, &
           filename=trim(filename)//'.rst', format_rst=format_rst, error=ierr, &
           no_perturbations=no_perturbations, aux_node_list=aux_node_list, use_3D_rtree=use_3D_rtree)
   else
      call import_binary_restart(node_list=node_list, element_list=element_list, &
           filename=trim(filename)//'.rst', format_rst=format_rst, error=ierr, &
           no_perturbations=no_perturbations, use_3D_rtree=use_3D_rtree)
   endif

  else if ( rst_hdf5 == 1 ) then
    write(*,*) " Restart from HDF5 file " // trim(filename) // '.h5'
    if(present(aux_node_list)) then 
      call import_hdf5_restart(node_list=node_list, element_list=element_list, &
           filename=trim(filename)//'.h5', format_rst=format_rst, error=ierr, &
           no_perturbations=no_perturbations, aux_node_list=aux_node_list, use_3D_rtree=use_3D_rtree)
   else
      call import_hdf5_restart(node_list=node_list, element_list=element_list, &
           filename=trim(filename)//'.h5', format_rst=format_rst, error=ierr, &
           no_perturbations=no_perturbations, use_3D_rtree=use_3D_rtree)
   endif
 
  end if
  
  ! --- Required initializations to update equilibrium state
  call initialise_basis
  call boundary_from_grid(node_list, element_list, bnd_node_list, bnd_elm_list, .false.)
  call update_equil_state(0,node_list, element_list, bnd_elm_list, xpoint, xcase)
  write(*,*) " "
  write(*,*) " The equilibrium state has been updated "
  
end subroutine import_restart


!
! Import a binary restart file
subroutine import_binary_restart(node_list, element_list, filename, format_rst, error, no_perturbations, aux_node_list, use_3D_rtree)

  use tr_module 
  use data_structure
  use phys_module
  use pellet_module
  use vacuum, only: import_restart_vacuum, current_FB_fact
  use mod_element_rtree, only: populate_element_rtree
  
  implicit none
  
  ! --- Routine parameters
  type(type_node_list),          intent(inout)           :: node_list
  type(type_node_list), pointer, intent(inout), optional :: aux_node_list
  type(type_element_list),       intent(inout)           :: element_list
  character(len=*),              intent(in)              :: filename
  integer,                       intent(out)             :: error
  integer,                       intent(in)              :: format_rst  ! format of restart file
  logical, optional,             intent(in)              :: no_perturbations ! don't initialize new harmonics
  logical, optional,             intent(in)              :: use_3D_rtree ! use 3D rtree for stellarator model
  ! --- Local variables
  integer              :: i, j, m, k, n_tor_tmp, i_p, i_inj, p_begin
  real*8               :: growth_mag, growth_kin, amplitude
  integer, allocatable :: mode_tmp(:)
  real*8,  allocatable :: values_tmp(:,:,:), deltas_tmp(:,:,:), aux_values_tmp(:,:,:)
  real*8,  allocatable :: spi_R_arr (:)
  real*8,  allocatable :: spi_Z_arr (:)
  real*8,  allocatable :: spi_phi_arr (:)
  real*8,  allocatable :: spi_phi_init_arr (:)
  real*8,  allocatable :: spi_Vel_R_arr (:)
  real*8,  allocatable :: spi_Vel_Z_arr (:)
  real*8,  allocatable :: spi_Vel_RxZ_arr (:)
  real*8,  allocatable :: spi_radius_arr (:)
  real*8,  allocatable :: spi_abl_arr (:)
  real*8,  allocatable :: spi_species_arr (:)
  real*8,  allocatable :: spi_vol_arr (:)
  real*8,  allocatable :: spi_psi_arr (:)
  real*8,  allocatable :: spi_grad_psi_arr (:)
  real*8,  allocatable :: spi_vol_arr_drift (:)
  real*8,  allocatable :: spi_psi_arr_drift (:)
  real*8,  allocatable :: spi_grad_psi_arr_drift (:)
  integer, allocatable :: plasmoid_in_domain_arr (:)

  real*8, allocatable  :: xtime_spi_ablation_tmp(:,:)         !< The time history of SPI ablation
  real*8, allocatable  :: xtime_spi_ablation_rate_tmp(:,:)    !< The time history of SPI ablation rate
  real*8, allocatable  :: xtime_spi_ablation_bg_tmp(:,:)      !< The time history of SPI ablation for background species
  real*8, allocatable  :: xtime_spi_ablation_bg_rate_tmp(:,:) ! <The time history of SPI ablation rate for bg species

  integer              :: n_spi_check, n_inj_check
  logical              :: modes_changed
 
  real*8, allocatable :: t_energies(:,:,:)   !< Magnetic and kinetic mode energies at previous timesteps.
  real*8, allocatable :: t_energies2(:,:,:)  !< Magnetic and kinetic mode energies at previous timesteps.
  real*8, allocatable :: t_energies3(:,:,:)  !< Magnetic and kinetic mode energies at previous timesteps.
  real*8, allocatable :: t_energies4(:,:,:)  !< Magnetic and kinetic mode energies at previous timesteps.

  ! --- Perturbation-Import variables
  type (type_node_list)   , pointer	:: node_list_perturbation
  type (type_element_list), pointer	:: element_list_perturbation
  integer              			:: n_tor_tmp_perturbation
  integer, allocatable 			:: mode_tmp_perturbation(:)
  real*8,  allocatable 			:: values_tmp_perturbation(:,:,:), deltas_tmp_perturbation(:,:,:)
  logical, parameter   			:: import_perturbation = .false.
  logical                               :: no_pert
  
  no_pert = .false.
  if ( present(no_perturbations) ) no_pert = no_perturbations


  error = 0

  write(*,*) 'Importing restart file "', trim(filename), '".'
  write(*,*) ' Using format : ',rst_format

  open(21,file=trim(filename), form='unformatted', status='old', action='read', iostat=error)
  if ( error /= 0 ) then
    write(*,*) '...failed!'
    return
  end if

  read(21) n_tor_tmp

  allocate(mode_tmp(n_tor_tmp), values_tmp(n_tor_tmp,n_degrees,n_var), deltas_tmp(n_tor_tmp,n_degrees,n_var))

  if (format_rst == 1) then
    read(21) mode_tmp
    write(*,*) ' NEW format (1) : ',mode_tmp
  elseif (format_rst == 0) then
    write(*,*) ' mode : ',mode
    modes_changed = .false.
    if (n_tor .eq. n_tor_tmp) then 
       mode_tmp = mode
    else
       mode_tmp(1:min(n_tor,n_tor_tmp)) = mode(1:min(n_tor,n_tor_tmp))
       modes_changed = .true.
    endif
    if (modes_changed) then
      write(*,*) 'OLD format (0) : '
      write(*,'(A,999i4)') '  previous modenumbers : ',mode_tmp
      write(*,'(A,999i4)') '  new mode numbers     : ',mode
    else
      write(*,*) 'OLD format (0)'
    endif
  elseif ( format_rst > 2 ) then
    write(*,'(A,i3)') ' restart file format not supported : ',format_rst
    stop
  endif

  if (n_tor_tmp .gt. n_tor) write(*,'(3(a,i4))') &
       ' Warning: Reducing number of harmonics from', n_tor_tmp, ' to', n_tor, '!'
  if (n_tor_tmp .lt. n_tor) write(*,'(3(a,i4))') &
       ' Warning: Increasing number of harmonics from', n_tor_tmp, ' to', n_tor, '!'

  write(*,'(A,i5,A)') ' Importing ',n_tor_tmp,' harmonics'

  read(21) node_list%n_nodes,element_list%n_elements
  read(21) node_list%n_dof

  call init_node_list(node_list, node_list%n_nodes, node_list%n_dof, n_var)

  do i=1,node_list%n_nodes
    read(21) node_list%node(i)%x
    read(21) values_tmp
    read(21) deltas_tmp

#ifdef fullmhd
    read(21) node_list%node(i)%psi_eq               !< equilibrium flux at the nodes
    read(21) node_list%node(i)%Fprof_eq             !< equilibrium profile R*B_phi at the nodes
#elif altcs
    read(21) node_list%node(i)%psi_eq               !< equilibrium flux at the nodes
#endif
    read(21) node_list%node(i)%index
    read(21) node_list%node(i)%boundary
    read(21) node_list%node(i)%axis_node
    read(21) node_list%node(i)%axis_dof
    read(21) node_list%node(i)%parents
    read(21) node_list%node(i)%parent_elem
    read(21) node_list%node(i)%ref_lambda
    read(21) node_list%node(i)%ref_mu
    read(21) node_list%node(i)%constrained

    node_list%node(i)%values = 0.d0
    node_list%node(i)%deltas = 0.d0

    do m=1,n_tor_tmp,2
      do k=1, n_tor,2
        if (mode_tmp(m) .eq. mode(k)) then
          if ((m .eq. 1) .and. (k.eq.1)) then
            node_list%node(i)%values(k,:,:)     = values_tmp(m,:,:)
            node_list%node(i)%deltas(k,:,:)     = deltas_tmp(m,:,:)
          else
            node_list%node(i)%values(k-1,:,:)     = values_tmp(m-1,:,:)
            node_list%node(i)%deltas(k-1,:,:)     = deltas_tmp(m-1,:,:)
            node_list%node(i)%values(k,:,:)       = values_tmp(m,:,:)
            node_list%node(i)%deltas(k,:,:)       = deltas_tmp(m,:,:)
          endif
        endif
      enddo
    enddo
  enddo

#if STELLARATOR_MODEL
  do i = 1, element_list%n_elements
    read(21) element_list%element(i)%vertex             
    read(21) element_list%element(i)%neighbours
    read(21) element_list%element(i)%size
    read(21) element_list%element(i)%father
    read(21) element_list%element(i)%n_sons
    read(21) element_list%element(i)%n_gen
    read(21) element_list%element(i)%sons
    read(21) element_list%element(i)%contain_node
    read(21) element_list%element(i)%nref
  enddo
#else
  read(21) element_list%element(1:element_list%n_elements)
#endif
  read(21) tstep_rst,eta_rst,visco_rst,visco_par_rst
  read(21) index_start
  index_now = index_start
  read(21) t_start
  
  ! Status of the axis treatment
  read(21) treat_axis
 
  write(*,*) 'CHECK (1): allocating energies in import_restart : ',index_start,index_start+nstep

  if (index_start .ge. 1) then

    write(*,*) 'CHECK (2): allocating energies in import_restart : ',index_start,index_start+nstep

    if (allocated(xtime)) call tr_deallocate(xtime,"xtime",CAT_UNKNOWN)
    call tr_allocate(xtime,1,index_start+nstep,"xtime",CAT_UNKNOWN)
    
    if (allocated(t_energies))   call tr_deallocate(t_energies,"t_energies",CAT_UNKNOWN)
    call tr_allocate(t_energies,1,n_tor_tmp,1,2,1,index_start+nstep,"t_energies",CAT_UNKNOWN)
    t_energies = 0.d0
    
    if (allocated(energies)) call tr_deallocate(energies,"energies",CAT_UNKNOWN)
    call tr_allocate(energies,1,n_tor,1,2,1,index_start+nstep,"energies",CAT_UNKNOWN)
    energies = 0.d0
    
    if (allocated(R_axis_t)) call tr_deallocate(R_axis_t,"R_axis_t",CAT_UNKNOWN)
    call tr_allocate(R_axis_t,1,index_start+nstep,"R_axis_t",CAT_UNKNOWN)
    R_axis_t = 0.d0
    
    if (allocated(Z_axis_t)) call tr_deallocate(Z_axis_t,"Z_axis_t",CAT_UNKNOWN)
    call tr_allocate(Z_axis_t,1,index_start+nstep,"Z_axis_t",CAT_UNKNOWN)
    Z_axis_t = 0.d0
    
    if (allocated(psi_axis_t)) call tr_deallocate(psi_axis_t,"psi_axis_t",CAT_UNKNOWN)
    call tr_allocate(psi_axis_t,1,index_start+nstep,"psi_axis_t",CAT_UNKNOWN)
    psi_axis_t = 0.d0
    
    if (allocated(R_xpoint_t)) call tr_deallocate(R_xpoint_t,"R_xpoint_t",CAT_UNKNOWN)
    call tr_allocate(R_xpoint_t,1,index_start+nstep,1,2,"R_xpoint_t",CAT_UNKNOWN)
    R_xpoint_t = 0.d0
    
    if (allocated(Z_xpoint_t)) call tr_deallocate(Z_xpoint_t,"Z_xpoint_t",CAT_UNKNOWN)
    call tr_allocate(Z_xpoint_t,1,index_start+nstep,1,2,"Z_xpoint_t",CAT_UNKNOWN)
    Z_xpoint_t = 0.d0

    if (allocated(psi_xpoint_t)) call tr_deallocate(psi_xpoint_t,"psi_xpoint_t",CAT_UNKNOWN)
    call tr_allocate(psi_xpoint_t,1,index_start+nstep,1,2,"psi_xpoint_t",CAT_UNKNOWN)
    psi_xpoint_t = 0.d0

    if (allocated(R_bnd_t)) call tr_deallocate(R_bnd_t,"R_bnd_t",CAT_UNKNOWN)
    call tr_allocate(R_bnd_t,1,index_start+nstep,"R_bnd_t",CAT_UNKNOWN)
    R_bnd_t = 0.d0
    
    if (allocated(Z_bnd_t)) call tr_deallocate(Z_bnd_t,"Z_bnd_t",CAT_UNKNOWN)
    call tr_allocate(Z_bnd_t,1,index_start+nstep,"Z_bnd_t",CAT_UNKNOWN)
    Z_bnd_t = 0.d0
    
    if (allocated(psi_bnd_t)) call tr_deallocate(psi_bnd_t,"psi_bnd_t",CAT_UNKNOWN)
    call tr_allocate(psi_bnd_t,1,index_start+nstep,"psi_bnd_t",CAT_UNKNOWN)
    psi_bnd_t = 0.d0
    
    if (allocated(current_t)) call tr_deallocate(current_t,"current_t",CAT_UNKNOWN)
    call tr_allocate(current_t,1,index_start+nstep,"current_t",CAT_UNKNOWN)
    current_t = 0.d0
    
    if (allocated(beta_p_t)) call tr_deallocate(beta_p_t,"beta_p_t",CAT_UNKNOWN)
    call tr_allocate(beta_p_t,1,index_start+nstep,"beta_p_t",CAT_UNKNOWN)
    beta_p_t = 0.d0
    
    if (allocated(beta_t_t)) call tr_deallocate(beta_t_t,"beta_t_t",CAT_UNKNOWN)
    call tr_allocate(beta_t_t,1,index_start+nstep,"beta_t_t",CAT_UNKNOWN)
    beta_t_t = 0.d0
    
    if (allocated(beta_n_t)) call tr_deallocate(beta_n_t,"beta_n_t",CAT_UNKNOWN)
    call tr_allocate(beta_n_t,1,index_start+nstep,"beta_n_t",CAT_UNKNOWN)
    beta_n_t = 0.d0
    
    if (allocated(density_in_t)) call tr_deallocate(density_in_t,"density_in_t",CAT_UNKNOWN)
    call tr_allocate(density_in_t,1,index_start+nstep,"density_in_t",CAT_UNKNOWN)
    density_in_t = 0.d0
    
    if (allocated(density_out_t)) call tr_deallocate(density_out_t,"density_out_t",CAT_UNKNOWN)
    call tr_allocate(density_out_t,1,index_start+nstep,"density_out_t",CAT_UNKNOWN)
    density_out_t = 0.d0
    
    if (allocated(pressure_in_t)) call tr_deallocate(pressure_in_t,"pressure_in_t",CAT_UNKNOWN)
    call tr_allocate(pressure_in_t,1,index_start+nstep,"pressure_in_t",CAT_UNKNOWN)
    pressure_in_t = 0.d0
    
    if (allocated(pressure_out_t)) call tr_deallocate(pressure_out_t,"pressure_out_t",CAT_UNKNOWN)
    call tr_allocate(pressure_out_t,1,index_start+nstep,"pressure_out_t",CAT_UNKNOWN)
    pressure_out_t = 0.d0
    
    if (allocated(heat_src_in_t)) call tr_deallocate(heat_src_in_t,"heating_power_t",CAT_UNKNOWN)
    call tr_allocate(heat_src_in_t,1,index_start+nstep,"heat_src_in_t",CAT_UNKNOWN)
    heat_src_in_t = 0.d0
    
    if (allocated(heat_src_out_t)) call tr_deallocate(heat_src_out_t,"heating_power_t",CAT_UNKNOWN)
    call tr_allocate(heat_src_out_t,1,index_start+nstep,"heat_src_out_t",CAT_UNKNOWN)
    heat_src_out_t = 0.d0
    
    if (allocated(part_src_in_t)) call tr_deallocate(part_src_in_t,"parting_power_t",CAT_UNKNOWN)
    call tr_allocate(part_src_in_t,1,index_start+nstep,"part_src_in_t",CAT_UNKNOWN)
    part_src_in_t = 0.d0
    
    if (allocated(part_src_out_t)) call tr_deallocate(part_src_out_t,"parting_power_t",CAT_UNKNOWN)
    call tr_allocate(part_src_out_t,1,index_start+nstep,"part_src_out_t",CAT_UNKNOWN)
    part_src_out_t = 0.d0
    
    if (allocated(E_tot_t)) call tr_deallocate(E_tot_t,"E_tot_t",CAT_UNKNOWN)
    call tr_allocate(E_tot_t,1,index_start+nstep,"E_tot_t",CAT_UNKNOWN)
    E_tot_t = 0.d0

    if (allocated(helicity_tot_t)) call tr_deallocate(helicity_tot_t,"helicity_tot_t",CAT_UNKNOWN)
    call tr_allocate(helicity_tot_t,1,index_start+nstep,"helicity_tot_t",CAT_UNKNOWN)
    helicity_tot_t = 0.d0

    if (allocated(thermal_tot_t)) call tr_deallocate(thermal_tot_t,"thermal_tot_t",CAT_UNKNOWN)
    call tr_allocate(thermal_tot_t,1,index_start+nstep,"thermal_tot_t",CAT_UNKNOWN)
    thermal_tot_t = 0.d0

    if (allocated(thermal_e_tot_t)) call tr_deallocate(thermal_e_tot_t,"thermal_e_tot_t",CAT_UNKNOWN)
    call tr_allocate(thermal_e_tot_t,1,index_start+nstep,"thermal_e_tot_t",CAT_UNKNOWN)
    thermal_e_tot_t = 0.d0

    if (allocated(thermal_i_tot_t)) call tr_deallocate(thermal_i_tot_t,"thermal_i_tot_t",CAT_UNKNOWN)
    call tr_allocate(thermal_i_tot_t,1,index_start+nstep,"thermal_i_tot_t",CAT_UNKNOWN)
    thermal_i_tot_t = 0.d0

    if (allocated(kin_par_tot_t)) call tr_deallocate(kin_par_tot_t,"kin_par_tot_t",CAT_UNKNOWN)
    call tr_allocate(kin_par_tot_t,1,index_start+nstep,"kin_par_tot_t",CAT_UNKNOWN)
    kin_par_tot_t = 0.d0

    if (allocated(kin_perp_tot_t)) call tr_deallocate(kin_perp_tot_t,"kin_perp_tot_t",CAT_UNKNOWN)
    call tr_allocate(kin_perp_tot_t,1,index_start+nstep,"kin_perp_tot_t",CAT_UNKNOWN)
    kin_perp_tot_t = 0.d0

    if (allocated(Ip_tot_t)) call tr_deallocate(Ip_tot_t,"Ip_tot_t",CAT_UNKNOWN)
    call tr_allocate(Ip_tot_t,1,index_start+nstep,"Ip_tot_t",CAT_UNKNOWN)
    Ip_tot_t = 0.d0

    if (allocated(ohmic_tot_t)) call tr_deallocate(ohmic_tot_t,"ohmic_tot_t",CAT_UNKNOWN)
    call tr_allocate(ohmic_tot_t,1,index_start+nstep,"ohmic_tot_t",CAT_UNKNOWN)
    ohmic_tot_t = 0.d0

    if (allocated(Wmag_tot_t)) call tr_deallocate(Wmag_tot_t,"Wmag_tot_t",CAT_UNKNOWN)
    call tr_allocate(Wmag_tot_t,1,index_start+nstep,"Wmag_tot_t",CAT_UNKNOWN)
    Wmag_tot_t = 0.d0

    if (allocated(Magwork_tot_t)) call tr_deallocate(Magwork_tot_t,"Magwork_tot_t",CAT_UNKNOWN)
    call tr_allocate(Magwork_tot_t,1,index_start+nstep,"Magwork_tot_t",CAT_UNKNOWN)
    Magwork_tot_t = 0.d0

    if (allocated(flux_qpar_t)) call tr_deallocate(flux_qpar_t,"flux_qpar_t",CAT_UNKNOWN)
    call tr_allocate(flux_qpar_t,1,index_start+nstep,"flux_qpar_t",CAT_UNKNOWN)
    flux_qpar_t = 0.d0

    if (allocated(flux_qperp_t)) call tr_deallocate(flux_qperp_t,"flux_qperp_t",CAT_UNKNOWN)
    call tr_allocate(flux_qperp_t,1,index_start+nstep,"flux_qperp_t",CAT_UNKNOWN)
    flux_qperp_t = 0.d0

    if (allocated(flux_kinpar_t)) call tr_deallocate(flux_kinpar_t,"flux_kinpar_t",CAT_UNKNOWN)
    call tr_allocate(flux_kinpar_t,1,index_start+nstep,"flux_kinpar_t",CAT_UNKNOWN)
    flux_kinpar_t = 0.d0

    if (allocated(flux_poynting_t)) call tr_deallocate(flux_poynting_t,"flux_poynting_t",CAT_UNKNOWN)
    call tr_allocate(flux_poynting_t,1,index_start+nstep,"flux_poynting_t",CAT_UNKNOWN)
    flux_poynting_t = 0.d0

    if (allocated(flux_Pvn_t)) call tr_deallocate(flux_Pvn_t,"flux_Pvn_t",CAT_UNKNOWN)
    call tr_allocate(flux_Pvn_t,1,index_start+nstep,"flux_Pvn_t",CAT_UNKNOWN)
    flux_Pvn_t = 0.d0

    if (allocated(dE_tot_dt)) call tr_deallocate(dE_tot_dt,"dE_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dE_tot_dt,1,index_start+nstep,"dE_tot_dt",CAT_UNKNOWN)
    dE_tot_dt = 0.d0

    if (allocated(dWmag_tot_dt)) call tr_deallocate(dWmag_tot_dt,"dWmag_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dWmag_tot_dt,1,index_start+nstep,"dWmag_tot_dt",CAT_UNKNOWN)
    dWmag_tot_dt = 0.d0

    if (allocated(dthermal_tot_dt)) call tr_deallocate(dthermal_tot_dt,"dthermal_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dthermal_tot_dt,1,index_start+nstep,"dthermal_tot_dt",CAT_UNKNOWN)
    dthermal_tot_dt = 0.d0

    if (allocated(dkinperp_tot_dt)) call tr_deallocate(dkinperp_tot_dt,"dkinperp_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dkinperp_tot_dt,1,index_start+nstep,"dkinperp_tot_dt",CAT_UNKNOWN)
    dkinperp_tot_dt = 0.d0

    if (allocated(dkinpar_tot_dt)) call tr_deallocate(dkinpar_tot_dt,"dkinpar_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dkinpar_tot_dt,1,index_start+nstep,"dkinpar_tot_dt",CAT_UNKNOWN)
    dkinpar_tot_dt = 0.d0

    if (allocated(heat_src_tot_t)) call tr_deallocate(heat_src_tot_t,"heat_src_tot_t",CAT_UNKNOWN)
    call tr_allocate(heat_src_tot_t,1,index_start+nstep,"heat_src_tot_t",CAT_UNKNOWN)
    heat_src_tot_t = 0.d0

    if (allocated(part_src_tot_t)) call tr_deallocate(part_src_tot_t,"part_src_tot_t",CAT_UNKNOWN)
    call tr_allocate(part_src_tot_t,1,index_start+nstep,"part_src_tot_t",CAT_UNKNOWN)
    part_src_tot_t = 0.d0

    if (allocated(li3_tot_t)) call tr_deallocate(li3_tot_t,"li3_tot_t",CAT_UNKNOWN)
    call tr_allocate(li3_tot_t,1,index_start+nstep,"li3_tot_t",CAT_UNKNOWN)
    li3_tot_t = 0.d0

    if (allocated(li3_t)) call tr_deallocate(li3_t,"li3_t",CAT_UNKNOWN)
    call tr_allocate(li3_t,1,index_start+nstep,"li3_t",CAT_UNKNOWN)
    li3_t = 0.d0

    if (allocated(viscopar_flux_t)) call tr_deallocate(viscopar_flux_t,"viscopar_flux_t",CAT_UNKNOWN)
    call tr_allocate(viscopar_flux_t,1,index_start+nstep,"viscopar_flux_t",CAT_UNKNOWN)
    viscopar_flux_t = 0.d0

    if (allocated(viscopar_dissip_tot_t)) call tr_deallocate(viscopar_dissip_tot_t,"viscopar_dissip_tot_t",CAT_UNKNOWN)
    call tr_allocate(viscopar_dissip_tot_t,1,index_start+nstep,"viscopar_dissip_tot_t",CAT_UNKNOWN)
    viscopar_dissip_tot_t = 0.d0

    if (allocated(visco_dissip_tot_t)) call tr_deallocate(visco_dissip_tot_t,"visco_dissip_tot_t",CAT_UNKNOWN)
    call tr_allocate(visco_dissip_tot_t,1,index_start+nstep,"visco_dissip_tot_t",CAT_UNKNOWN)
    visco_dissip_tot_t = 0.d0

    if (allocated(friction_dissip_tot_t)) call tr_deallocate(friction_dissip_tot_t,"friction_dissip_tot_t",CAT_UNKNOWN)
    call tr_allocate(friction_dissip_tot_t,1,index_start+nstep,"friction_dissip_tot_t",CAT_UNKNOWN)
    friction_dissip_tot_t = 0.d0

    if (allocated(thmwork_tot_t)) call tr_deallocate(thmwork_tot_t,"thmwork_tot_t",CAT_UNKNOWN)
    call tr_allocate(thmwork_tot_t,1,index_start+nstep,"thmwork_tot_t",CAT_UNKNOWN)
    thmwork_tot_t = 0.d0


    if (allocated(volume_t)) call tr_deallocate(volume_t,"volume_t",CAT_UNKNOWN)
    call tr_allocate(volume_t,1,index_start+nstep,"volume_t",CAT_UNKNOWN)
    volume_t = 0.d0

    if (allocated(area_t)) call tr_deallocate(area_t,"area_t",CAT_UNKNOWN)
    call tr_allocate(area_t,1,index_start+nstep,"area_t",CAT_UNKNOWN)
    area_t = 0.d0

    if (allocated(mag_ener_src_tot)) call tr_deallocate(mag_ener_src_tot,"mag_ener_src_tot",CAT_UNKNOWN)
    call tr_allocate(mag_ener_src_tot,1,index_start+nstep,"mag_ener_src_tot",CAT_UNKNOWN)
    mag_ener_src_tot = 0.d0
    
    if (allocated(Px_t)) call tr_deallocate(Px_t,"Px_t",CAT_UNKNOWN)
    call tr_allocate(Px_t,1,index_start+nstep,"Px_t",CAT_UNKNOWN)
    Px_t = 0.d0
    
    if (allocated(Py_t)) call tr_deallocate(Py_t,"Py_t",CAT_UNKNOWN)
    call tr_allocate(Py_t,1,index_start+nstep,"Py_t",CAT_UNKNOWN)
    Py_t = 0.d0
    
    if (allocated(dPx_dt)) call tr_deallocate(dPx_dt,"dPx_dt",CAT_UNKNOWN)
    call tr_allocate(dPx_dt,1,index_start+nstep,"dPx_dt",CAT_UNKNOWN)
    dPx_dt = 0.d0
    
    if (allocated(dPy_dt)) call tr_deallocate(dPy_dt,"dPy_dt",CAT_UNKNOWN)
    call tr_allocate(dPy_dt,1,index_start+nstep,"dPy_dt",CAT_UNKNOWN)
    dPy_dt = 0.d0

#ifdef JECCD
    if (allocated(energies2)) call tr_deallocate(energies2,"energies2",CAT_UNKNOWN)
    call tr_allocate(energies2,1,n_tor,1,2,1,index_start+nstep,"energies2",CAT_UNKNOWN)

    if (allocated(energies3)) call tr_deallocate(energies3,"energies3",CAT_UNKNOWN)
    call tr_allocate(energies3,1,n_tor,1,2,1,index_start+nstep,"energies3",CAT_UNKNOWN)

#ifdef JEC2DIAG
    if (allocated(energies4)) call tr_deallocate(energies4,"energies4",CAT_UNKNOWN)
    call tr_allocate(energies4,1,n_tor,1,2,1,index_start+nstep,"energies4",CAT_UNKNOWN)
#endif

    energies2 = 0.d0
    energies3 = 0.d0
#ifdef JEC2DIAG
    energies4 = 0.d0
#endif
#endif

  read(21) xtime(1:index_start)
  read(21) energies(1:n_tor_tmp,:,1:index_start)

#ifdef JECCD
  read(21) energies2(1:n_tor_tmp,:,1:index_start)
  read(21) energies3(1:n_tor_tmp,:,1:index_start)
#ifdef JEC2DIAG
  read(21) energies4(1:n_tor_tmp,:,1:index_start)
#endif
#endif
endif

  ! --- Initialize previous timestep size for variable-dt Gears
  if (index_start <= 0) then
    tstep_prev = 0.d0
  else if (index_start == 1) then
    tstep_prev = max(tstep_rst, 0.d0)
  else
    tstep_prev = xtime(index_start) - xtime(index_start - 1)
    if (tstep_prev <= 0.d0 .and. tstep_rst > 0.d0) tstep_prev = tstep_rst
  end if

  call import_restart_vacuum(21, freeboundary, resistive_wall)  
  
  !--- Some parameters need to be scaled when importing a free-boundary equilibrium
  T_0  = T_0  * current_FB_fact / prev_FB_fact
  T_1  = T_1  * current_FB_fact / prev_FB_fact
  FF_0 = FF_0 * current_FB_fact / prev_FB_fact
  FF_1 = FF_1 * current_FB_fact / prev_FB_fact
  prev_FB_fact = current_FB_fact

  if (use_pellet) then
    if (index_start .ge. 1) then
      if (allocated(xtime_pellet_R)) call tr_deallocate(xtime_pellet_R,"xtime_pellet_R",CAT_UNKNOWN)
      call tr_allocate(xtime_pellet_R,1,index_start+nstep,"xtime_pellet_R",CAT_UNKNOWN)
      if (allocated(xtime_pellet_Z)) call tr_deallocate(xtime_pellet_Z,"xtime_pellet_Z",CAT_UNKNOWN)
      call tr_allocate(xtime_pellet_Z,1,index_start+nstep,"xtime_pellet_Z",CAT_UNKNOWN)
      if (allocated(xtime_pellet_psi)) call tr_deallocate(xtime_pellet_psi,"xtime_pellet_psi",CAT_UNKNOWN)
      call tr_allocate(xtime_pellet_psi,1,index_start+nstep,"xtime_pellet_psi",CAT_UNKNOWN)
      if (allocated(xtime_pellet_particles)) &
           call tr_deallocate(xtime_pellet_particles,"xtime_pellet_particles",CAT_UNKNOWN)
      call tr_allocate(xtime_pellet_particles,1,index_start+nstep,"xtime_pellet_particles",CAT_UNKNOWN)
      if (allocated(xtime_phys_ablation)) &
           call tr_deallocate(xtime_phys_ablation,"xtime_phys_ablation",CAT_UNKNOWN)
      call tr_allocate(xtime_phys_ablation,1,index_start+nstep,"xtime_phys_ablation",CAT_UNKNOWN)

      read(21,err=999, end=999)  xtime_pellet_R(1:index_start)
      read(21)  xtime_pellet_Z(1:index_start)
      read(21)  xtime_pellet_psi(1:index_start)
      read(21)  xtime_pellet_particles(1:index_start)
      read(21)  xtime_phys_ablation(1:index_start)
    endif
    read(21,err=999, end=999)  pellet_particles, pellet_R, pellet_Z
    write(*,'(A,e12.4,2f10.5)') ' *** PELLET PARAMETERS : ',pellet_particles, pellet_R, pellet_Z
  endif

#if (defined WITH_Neutrals) || (defined WITH_Impurities)
  if (index_start >= 1) then
    if (allocated(xtime_radiation)) &
      call tr_deallocate(xtime_radiation,"xtime_radiation",CAT_UNKNOWN)
    call tr_allocate(xtime_radiation,1,index_start+nstep,"xtime_radiation",CAT_UNKNOWN)
    read(21)  xtime_radiation(1:index_start)
    if (allocated(xtime_rad_power)) &
      call tr_deallocate(xtime_rad_power,"xtime_rad_power",CAT_UNKNOWN)
    call tr_allocate(xtime_rad_power,1,index_start+nstep,"xtime_rad_power",CAT_UNKNOWN)
    read(21)  xtime_rad_power(1:index_start)
    if (allocated(xtime_rad_cooling_power)) &
      call tr_deallocate(xtime_rad_cooling_power,"xtime_rad_cooling_power",CAT_UNKNOWN)
    call tr_allocate(xtime_rad_cooling_power,1,index_start+nstep,"xtime_rad_cooling_power",CAT_UNKNOWN)
    read(21)  xtime_rad_cooling_power(1:index_start)
    if (allocated(xtime_E_ion)) &
      call tr_deallocate(xtime_E_ion,"xtime_E_ion",CAT_UNKNOWN)
    call tr_allocate(xtime_E_ion,1,index_start+nstep,"xtime_E_ion",CAT_UNKNOWN)
    read(21)  xtime_E_ion(1:index_start)
    if (allocated(xtime_E_ion_power)) &
      call tr_deallocate(xtime_E_ion_power,"xtime_E_ion_power",CAT_UNKNOWN)
    call tr_allocate(xtime_E_ion_power,1,index_start+nstep,"xtime_E_ion_power",CAT_UNKNOWN)
    read(21)  xtime_E_ion_power(1:index_start)
    if (allocated(xtime_P_ei)) &
      call tr_deallocate(xtime_P_ei,"xtime_P_ei",CAT_UNKNOWN)
    call tr_allocate(xtime_P_ei,1,index_start+nstep,"xtime_P_ei",CAT_UNKNOWN)
    read(21)  xtime_P_ei(1:index_start)
  end if
#endif

  if (using_spi) then
    if (n_spi_tot >= 1) then

      if (index_start >= 1) then
        if (spi_abl_history_old) then
          if (allocated(xtime_spi_ablation_tmp)) &
            call tr_deallocate(xtime_spi_ablation_tmp,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_rate_tmp)) &
            call tr_deallocate(xtime_spi_ablation_rate_tmp,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_rate_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_tmp)) &
            call tr_deallocate(xtime_spi_ablation_bg_tmp,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_rate_tmp)) &
            call tr_deallocate(xtime_spi_ablation_bg_rate_tmp,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_rate_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)

          read(21)  xtime_spi_ablation_tmp(1:n_spi_tot,1:index_start)
          read(21)  xtime_spi_ablation_rate_tmp(1:n_spi_tot,1:index_start)
          read(21)  xtime_spi_ablation_bg_tmp(1:n_spi_tot,1:index_start)
          read(21)  xtime_spi_ablation_bg_rate_tmp(1:n_spi_tot,1:index_start)

          if (allocated(xtime_spi_ablation)) &
            call tr_deallocate(xtime_spi_ablation,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation,1,n_inj,1,index_start+nstep,"xtime_spi_ablation",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_rate)) &
            call tr_deallocate(xtime_spi_ablation_rate,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg)) &
            call tr_deallocate(xtime_spi_ablation_bg,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_rate)) &
            call tr_deallocate(xtime_spi_ablation_bg_rate,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)

          p_begin = 0
          xtime_spi_ablation = 0.0
          xtime_spi_ablation_rate = 0.0
          xtime_spi_ablation_bg = 0.0
          xtime_spi_ablation_bg_rate = 0.0
          do i_inj = 1, n_inj
            do i_p = 1, n_spi(i_inj)
              xtime_spi_ablation(i_inj,:) = xtime_spi_ablation(i_inj,:) + xtime_spi_ablation_tmp(i_p+p_begin,:)
              xtime_spi_ablation_rate(i_inj,:) = xtime_spi_ablation_rate(i_inj,:) + xtime_spi_ablation_rate_tmp(i_p+p_begin,:)
              xtime_spi_ablation_bg(i_inj,:) = xtime_spi_ablation_bg(i_inj,:) + xtime_spi_ablation_bg_tmp(i_p+p_begin,:)
              xtime_spi_ablation_bg_rate(i_inj,:) = xtime_spi_ablation_bg_rate(i_inj,:) + xtime_spi_ablation_bg_rate_tmp(i_p+p_begin,:)
            end do  
            p_begin = p_begin + n_spi(i_inj)
          end do

          call tr_deallocate(xtime_spi_ablation_tmp,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_deallocate(xtime_spi_ablation_rate_tmp,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_deallocate(xtime_spi_ablation_bg_tmp,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_deallocate(xtime_spi_ablation_bg_rate_tmp,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
        else
          ! For the binary file, simply output the warning so that the users are aware.
          write(*,*) "WARNING! The dimension of the SPI ablation history is changed. Make sure to set spi_abl_history_old = .t. if you are restarting from an old restart file or the first time!"
          if (allocated(xtime_spi_ablation)) &
            call tr_deallocate(xtime_spi_ablation,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation,1,n_inj,1,index_start+nstep,"xtime_spi_ablation",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_rate)) &
            call tr_deallocate(xtime_spi_ablation_rate,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg)) &
            call tr_deallocate(xtime_spi_ablation_bg,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_rate)) &
            call tr_deallocate(xtime_spi_ablation_bg_rate,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)

          read(21)  xtime_spi_ablation(1:n_inj,1:index_start)
          read(21)  xtime_spi_ablation_rate(1:n_inj,1:index_start)
          read(21)  xtime_spi_ablation_bg(1:n_inj,1:index_start)
          read(21)  xtime_spi_ablation_bg_rate(1:n_inj,1:index_start)
        endif
      end if

      read(21,err=999, end=999) n_spi_check

      if (n_spi_check /= n_spi_tot) then
        write(*,*) "Inconsistency in n_spi_tot detected, exiting!"
        stop
      end if

      read(21,err=999, end=999) n_inj_check

      if (n_inj_check /= n_inj) then
        write(*,*) "Inconsistency in n_inj detected, exiting!"
        stop
      end if      

      allocate (spi_R_arr(n_spi_tot))
      allocate (spi_Z_arr(n_spi_tot))
      allocate (spi_phi_arr(n_spi_tot))
      allocate (spi_phi_init_arr(n_spi_tot))
      allocate (spi_Vel_R_arr(n_spi_tot))
      allocate (spi_Vel_Z_arr(n_spi_tot))
      allocate (spi_Vel_RxZ_arr(n_spi_tot))
      allocate (spi_radius_arr(n_spi_tot))
      allocate (spi_abl_arr(n_spi_tot))
      allocate (spi_species_arr(n_spi_tot))
      allocate (spi_vol_arr(n_spi_tot))
      allocate (spi_psi_arr(n_spi_tot))
      allocate (spi_grad_psi_arr(n_spi_tot))
      allocate (spi_vol_arr_drift(n_spi_tot))
      allocate (spi_psi_arr_drift(n_spi_tot))
      allocate (spi_grad_psi_arr_drift(n_spi_tot))
      allocate (plasmoid_in_domain_arr(n_spi_tot))
    
      read(21,err=999, end=999)  spi_R_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_Z_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_phi_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_phi_init_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_Vel_R_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_Vel_Z_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_Vel_RxZ_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_radius_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_abl_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_species_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_vol_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_psi_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_grad_psi_arr(1:n_spi_tot)
      read(21,err=999, end=999)  spi_vol_arr_drift(1:n_spi_tot)
      read(21,err=999, end=999)  spi_psi_arr_drift(1:n_spi_tot)
      read(21,err=999, end=999)  spi_grad_psi_arr_drift(1:n_spi_tot)
      read(21,err=999, end=999)  plasmoid_in_domain_arr(1:n_spi_tot)

      do i=1, n_spi_tot
        pellets(i)%spi_R       = spi_R_arr(i)
        pellets(i)%spi_Z       = spi_Z_arr(i)
        pellets(i)%spi_phi     = spi_phi_arr(i)
        pellets(i)%spi_phi_init= spi_phi_init_arr(i)
        pellets(i)%spi_Vel_R   = spi_Vel_R_arr(i)
        pellets(i)%spi_Vel_Z   = spi_Vel_Z_arr(i)
        pellets(i)%spi_Vel_RxZ = spi_Vel_RxZ_arr(i)
        pellets(i)%spi_radius  = spi_radius_arr(i)
        pellets(i)%spi_abl     = spi_abl_arr(i)
        pellets(i)%spi_species = spi_species_arr(i)
        pellets(i)%spi_vol     = spi_vol_arr(i)
        pellets(i)%spi_psi     = spi_psi_arr(i)
        pellets(i)%spi_grad_psi= spi_grad_psi_arr(i)
        pellets(i)%spi_vol_drift     = spi_vol_arr_drift(i)
        pellets(i)%spi_psi_drift     = spi_psi_arr_drift(i)
        pellets(i)%spi_grad_psi_drift= spi_grad_psi_arr_drift(i)
        pellets(i)%plasmoid_in_domain= plasmoid_in_domain_arr(i)

        write(*,'(A,I5,6ES10.2)') ' *** SHATTERED PELLET PARAMETERS : ',i, pellets(i)%spi_R, pellets(i)%spi_Z, &
                        pellets(i)%spi_phi, pellets(i)%spi_Vel_R, pellets(i)%spi_Vel_Z, pellets(i)%spi_radius
      end do

      deallocate (spi_R_arr)
      deallocate (spi_Z_arr)
      deallocate (spi_phi_arr)
      deallocate (spi_phi_init_arr)
      deallocate (spi_Vel_R_arr)
      deallocate (spi_Vel_Z_arr)
      deallocate (spi_Vel_RxZ_arr)
      deallocate (spi_radius_arr)
      deallocate (spi_abl_arr)
      deallocate (spi_species_arr)
      deallocate (spi_vol_arr)
      deallocate (spi_psi_arr)
      deallocate (spi_grad_psi_arr)
      deallocate (spi_vol_arr_drift)
      deallocate (spi_psi_arr_drift)
      deallocate (spi_grad_psi_arr_drift)
      deallocate (plasmoid_in_domain_arr)

      if (spi_tor_rot) then
        read(21,err=999, end=999) ns_phi_rotate 
      end if

    end if
  end if

999 continue
  
  close(21)
  
  write(*,*) '************* restart ******************'
  write(*,'(A,I6,F14.6,A)') ' *  restart time       : ',index_start,t_start,' *'
  write(*,*) '****************************************'

  do i=2,index_start
    if ( (energies(n_tor,1,i).ne.0.) .and. (energies(n_tor,1,i-1).ne.0.)) then
      Growth_mag  = 0.5d0*log(abs(energies(n_tor,1,i)/energies(n_tor,1,i-1))) &
    	    / (xtime(i)-xtime(i-1))
    else
       Growth_mag  = 0.
    endif
    if ( (energies(n_tor,2,i).ne.0.) .and. (energies(n_tor,2,i-1).ne.0.)) then
      Growth_kin  = 0.5d0*log(abs(energies(n_tor,2,i)/energies(n_tor,2,i-1))) &
    	    / (xtime(i)-xtime(i-1))
    else
      Growth_kin  = 0.
    endif

!     write(*,'(i7,f10.3,200e14.6)') i,xtime(i),energies(1:n_tor,:,i),growth_mag,growth_kin
!     write(*,'(i7,f10.3,200e14.6)') i,xtime(i),energies(1:n_tor,:,i)

  enddo
  
  ! --- initialise new harmonics (only density and temperature, to be improved)
  if ( (.not. no_pert) .and. (n_tor_tmp .lt. n_tor) ) then
    ! --- Using an already computated mode
    if ( (import_perturbation) .and. (n_tor .gt. 1) ) then
      
      write(*,*)'Importing perturbation from jorek_perturbation.rst file...'

      open(21,file='jorek_perturbation.rst', form='unformatted', status='old', action='read', iostat=error)
      if (error .ne. 0) write(*,*) '...failed to open file jorek_perturbation.rst !'
      if (error .ne. 0) return
      
      read(21) n_tor_tmp_perturbation
      
      if (n_tor_tmp_perturbation .lt. 3) then
   	write(*,*)'The jorek_perturbation.rst file does not have n_tor>=3, required...'
   	return
      endif

      allocate( mode_tmp_perturbation  (n_tor_tmp_perturbation                ) )
      allocate( values_tmp_perturbation(n_tor_tmp_perturbation,n_degrees,n_var) )
      allocate( deltas_tmp_perturbation(n_tor_tmp_perturbation,n_degrees,n_var) )

      if (format_rst == 1) then
   	read(21) mode_tmp_perturbation
   	write(*,*) ' NEW format (1) : ',mode_tmp_perturbation
      elseif (format_rst == 0) then
   	write(*,*) ' mode : ',mode
   	if (n_tor .eq. n_tor_tmp) then 
   	  mode_tmp_perturbation = mode
   	else
   	  mode_tmp_perturbation(1:min(n_tor,n_tor_tmp_perturbation)) = mode(1:min(n_tor,n_tor_tmp_perturbation))
   	endif
   	write(*,*) ' OLD format (0) : '
   	write(*,'(A,999i4)') ' previous modenumbers : ',mode_tmp_perturbation
   	write(*,'(A,999i4)') ' new mode numbers     : ',mode
      elseif (format_rst > 2 ) then
   	write(*,'(A,i3)') ' restart file format not supported : ',format_rst
        stop
      endif

      allocate(node_list_perturbation, element_list_perturbation)

      read(21) node_list_perturbation%n_nodes,element_list_perturbation%n_elements
      read(21) node_list_perturbation%n_dof
      call init_node_list(node_list_perturbation, node_list_perturbation%n_nodes, node_list_perturbation%n_dof, n_var)

      do i=1,node_list_perturbation%n_nodes

   	read(21) node_list_perturbation%node(i)%x

   	read(21) values_tmp_perturbation
   	read(21) deltas_tmp_perturbation

#ifdef fullmhd
        read(21) node_list_perturbation%node(i)%psi_eq               !< equilibrium flux at the nodes
        read(21) node_list_perturbation%node(i)%Fprof_eq             !< equilibrium profile R*B_phi at the nodes
#elif altcs
        read(21) node_list_perturbation%node(i)%psi_eq               !< equilibrium flux at the nodes
#endif
   	read(21) node_list_perturbation%node(i)%index
   	read(21) node_list_perturbation%node(i)%boundary
   	read(21) node_list_perturbation%node(i)%axis_node
        read(21) node_list_perturbation%node(i)%axis_dof
   	read(21) node_list_perturbation%node(i)%parents
   	read(21) node_list_perturbation%node(i)%parent_elem
   	read(21) node_list_perturbation%node(i)%ref_lambda
   	read(21) node_list_perturbation%node(i)%ref_mu
   	read(21) node_list_perturbation%node(i)%constrained

   	node_list_perturbation%node(i)%values = 0.d0
   	node_list_perturbation%node(i)%deltas = 0.d0

   	do m=1,n_tor_tmp_perturbation,2
   	  do k=1, n_tor,2
   	    if (mode_tmp_perturbation(m) .eq. mode(k)) then
   	      if ((m .eq. 1) .and. (k.eq.1)) then
   		node_list_perturbation%node(i)%values(k,:,:)   = values_tmp_perturbation(m,:,:)
   		node_list_perturbation%node(i)%deltas(k,:,:)   = deltas_tmp_perturbation(m,:,:)
   	      else
   		node_list_perturbation%node(i)%values(k-1,:,:) = values_tmp_perturbation(m-1,:,:)
   		node_list_perturbation%node(i)%deltas(k-1,:,:) = deltas_tmp_perturbation(m-1,:,:)
   		node_list_perturbation%node(i)%values(k,:,:)   = values_tmp_perturbation(m,:,:)
   		node_list_perturbation%node(i)%deltas(k,:,:)   = deltas_tmp_perturbation(m,:,:)
   	      endif
   	    endif
   	  enddo
   	enddo

      enddo

      ! --- Import (n_tor,n_period) = (3,XX) mode only to another (n_tor,n_period) = (3,XX) equilibrium
      amplitude = 1.d0
      write(*,*)'Copying perturbation into node-structure using amplitude',amplitude
      do i=1,node_list%n_nodes
   	do j=1,n_var
   	  do k = 1, 4
   	    do m = 2, n_tor_tmp_perturbation
 	      node_list%node(i)%values(m,k,j) = amplitude*node_list_perturbation%node(i)%values(m,k,j)
   	      node_list%node(i)%deltas(m,k,j) = amplitude*node_list_perturbation%node(i)%deltas(m,k,j)
    	    enddo
   	  enddo
   	enddo
      enddo
      
      ! --- Deallocate temporary nodes/elements
      deallocate(node_list_perturbation)
      deallocate(element_list_perturbation)
      deallocate(mode_tmp_perturbation  )
      deallocate(values_tmp_perturbation)
      deallocate(deltas_tmp_perturbation)

  
    ! --- Using just noise
    else

      amplitude = 1.d-10
      do i=1,node_list%n_nodes
        node_list%node(i)%values(n_tor_tmp+1:n_tor,:,:)= 0.d0
        do j=n_tor_tmp+1, n_tor
          if (with_rho) then
            node_list%node(i)%values(j,:,var_rho)= amplitude * node_list%node(i)%values(1,:,var_rho)
          endif
#ifdef WITH_TiTe
          node_list%node(i)%values(j,:,var_Ti)= amplitude * node_list%node(i)%values(1,:,var_Ti)
          node_list%node(i)%values(j,:,var_Te)= amplitude * node_list%node(i)%values(1,:,var_Te)
#else
          node_list%node(i)%values(j,:,var_T)  = amplitude * node_list%node(i)%values(1,:,var_T)
#endif
#ifdef fullmhd
          node_list%node(i)%values(j,:,var_AR)= amplitude * node_list%node(i)%values(1,:,var_AR)
          node_list%node(i)%values(j,:,var_AZ)= amplitude * node_list%node(i)%values(1,:,var_AZ)
          node_list%node(i)%values(j,:,var_A3)= amplitude * node_list%node(i)%values(1,:,var_A3)
#endif
        enddo
      enddo
    endif
  endif

  ! End reading binary restart file  
  write(*,*) '********* end restart ******************'

  !call add_pellet(node_list,element_list,25.d0,0.06d0,0.03d0,3.78d0,0.14d0)

  ! -> Deallocate temporary arrays 
  if (allocated(mode_tmp))       call tr_deallocate(mode_tmp,"mode_tmp",CAT_UNKNOWN)
  if (allocated(values_tmp))     call tr_deallocate(values_tmp,"values_tmp",CAT_UNKNOWN)
  if (allocated(deltas_tmp))     call tr_deallocate(deltas_tmp,"deltas_tmp",CAT_UNKNOWN)

  call populate_element_rtree(node_list, element_list, use_3D_rtree)
  
  equil_initialized = .true.

  return
end subroutine import_binary_restart


!
! Import an HDF5 restart file
subroutine import_hdf5_restart(node_list, element_list, filename, format_rst, error, no_perturbations, aux_node_list, use_3D_rtree)

#include "version.h"

  use tr_module 
  use data_structure
  use phys_module
  use pellet_module
  use vacuum, only: import_HDF5_restart_vacuum, current_FB_fact
  use mod_element_rtree, only: populate_element_rtree
#ifdef USE_HDF5
  use hdf5
  use hdf5_io_module
  use mod_parameters 
#endif
  
  implicit none
  
  ! --- Routine parameters
  type(type_node_list),         intent(inout)           :: node_list
  type(type_node_list),pointer, intent(inout), optional :: aux_node_list
  type(type_element_list),      intent(inout)           :: element_list
  character(len=*),             intent(in)              :: filename
  integer,                      intent(in)              :: format_rst  ! format of restart file
  integer,                      intent(out)             :: error
  logical, optional,            intent(in)              :: no_perturbations ! don't initialize new harmonics
  logical, optional,            intent(in)              :: use_3D_rtree ! whether to use 3D rtree for element search (if false, use 2D rtree)
  
  ! --- Perturbation-Import variables
  type (type_node_list)   , pointer	:: node_list_perturbation
  type (type_element_list), pointer	:: element_list_perturbation
  integer              			:: n_tor_tmp_perturbation
  integer, allocatable 			:: mode_tmp_perturbation(:)
  real*8,  allocatable 			:: values_tmp_perturbation(:,:,:), deltas_tmp_perturbation(:,:,:)
  logical, parameter   			:: import_perturbation = .false.

  ! --- Local variables
  integer              :: i, j, m, k, n_tor_tmp, n_coord_tor_tmp, jorek_model_tmp, n_values_file, n_order_tmp, n_period_tmp, rst_hdf5_version_tmp, i_p, p_begin
  integer              :: n_plane_tmp, n_vertex_max_tmp, n_nodes_max_tmp, n_elements_max_tmp,n_boundary_max_tmp, n_nodes_tmp, n_dof_tmp
  integer              :: n_pieces_max_tmp, n_degrees_tmp, nref_max_tmp, n_ref_list_tmp, n_new_modes, n_values_import, index_total
  real*8               :: growth_mag, growth_kin, amplitude
  integer, allocatable :: mode_tmp(:), new_mode(:)
  real*8,  allocatable :: values_tmp(:,:,:), deltas_tmp(:,:,:)
  character*50         :: version_control, version_control_tmp, t_treat_axis
  logical              :: kept, modes_changed, import_3xx_4xx
  
#ifdef USE_HDF5
  integer(HID_T)     :: file_id, datatype, dataset
  integer            :: ind, n_spi_check, n_inj_check
  character          :: t_current_prof_initialized
  integer            :: var_rank       !< Rank of an array in the restart file
  integer(HSIZE_T),dimension(:),allocatable :: var_dims       !< Dimension of an array in the restart file
  
  real(RKIND), allocatable :: t_x(:,:,:,:)
  real(RKIND), allocatable :: t_values(:,:,:,:)
  real(RKIND), allocatable :: t_deltas(:,:,:,:)
  real(RKIND), allocatable :: t_aux_values(:,:,:,:)

  ! Stellarator node members
  real(RKIND), allocatable :: t_pressure(:,:)
  real(RKIND), allocatable :: t_r_tor_eq(:,:)
  real(RKIND), allocatable :: t_j_field(:,:,:,:)
  real(RKIND), allocatable :: t_b_field(:,:,:,:)
  real(RKIND), allocatable :: t_b_vac_field(:,:,:,:)
  real(RKIND), allocatable :: t_chi_correction(:,:,:)
  real(RKIND), allocatable :: t_j_source(:,:,:)

  ! Full MHD node members
  real(RKIND), allocatable :: t_psi_eq(:,:)
  real(RKIND), allocatable :: t_Fprof_eq(:,:)

  integer,     allocatable :: t_index(:,:)
  integer,     allocatable :: t_boundary(:)
  character,   allocatable :: t_axis_node(:)     
  integer,     allocatable :: t_axis_dof(:)
  integer,     allocatable :: t_parents(:,:)
  integer,     allocatable :: t_parent_elem(:)
  real(RKIND), allocatable :: t_ref_lambda(:)
  real(RKIND), allocatable :: t_ref_mu(:)
  character,   allocatable :: t_constrained(:)     

  integer,     allocatable :: t_vertex(:,:)
  integer,     allocatable :: t_neighbours(:,:)
  real(RKIND), allocatable :: t_size(:,:,:)
  integer,     allocatable :: t_father(:)
  integer,     allocatable :: t_n_sons(:)
  integer,     allocatable :: t_n_gen(:)
  integer,     allocatable :: t_sons(:,:)
  integer,     allocatable :: t_contain_node(:,:)
  integer,     allocatable :: t_nref(:)

  ! stellarator fixed temperature parameters
  real*8                   :: T_0_hdf5, Ti_0_hdf5, Te_0_hdf5
  real*8                   :: F_0
  integer                  :: n_flux_hdf5, n_tht_hdf5

  ! local variables
  real*8, allocatable :: spi_R_arr (:)
  real*8, allocatable :: spi_Z_arr (:)
  real*8, allocatable :: spi_phi_arr (:)
  real*8, allocatable :: spi_phi_init_arr (:)
  real*8, allocatable :: spi_Vel_R_arr (:)
  real*8, allocatable :: spi_Vel_Z_arr (:)
  real*8, allocatable :: spi_Vel_RxZ_arr (:)
  real*8, allocatable :: spi_radius_arr (:)
  real*8, allocatable :: spi_abl_arr (:)
  real*8, allocatable :: spi_species_arr (:)
  integer, allocatable :: spi_species_arr_old (:)  !< For backward compatibility only
  real*8, allocatable :: spi_vol_arr (:)
  real*8, allocatable :: spi_psi_arr (:)
  real*8, allocatable :: spi_grad_psi_arr (:)
  real*8, allocatable :: spi_vol_arr_drift (:)
  real*8, allocatable :: spi_psi_arr_drift (:)
  real*8, allocatable :: spi_grad_psi_arr_drift (:)
  integer,allocatable :: plasmoid_in_domain_arr (:)

  real*8, allocatable  :: xtime_spi_ablation_tmp(:,:)         !< The time history of SPI ablation
  real*8, allocatable  :: xtime_spi_ablation_rate_tmp(:,:)    !< The time history of SPI ablation rate
  real*8, allocatable  :: xtime_spi_ablation_bg_tmp(:,:)      !< The time history of SPI ablation for background species
  real*8, allocatable  :: xtime_spi_ablation_bg_rate_tmp(:,:) ! <The time history of SPI ablation rate for bg species

  integer :: err_exists, dterr, n_spi_begin, i_inj
  logical :: flag_exists, type_match, aux_values_read

  real*8, allocatable :: t_energies(:,:,:)   !< Magnetic and kinetic mode energies at previous timesteps.
  real*8, allocatable :: t_energies2(:,:,:)  !< Magnetic and kinetic mode energies at previous timesteps.
  real*8, allocatable :: t_energies3(:,:,:)  !< Magnetic and kinetic mode energies at previous timesteps.
  real*8, allocatable :: t_energies4(:,:,:)  !< Magnetic and kinetic mode energies at previous timesteps.
  logical                               :: no_pert
  
  logical, parameter  :: use_defensive_checks = .true.

  no_pert = .false.
  if ( present(no_perturbations) ) no_pert = no_perturbations

#endif
  error = 0

  
#ifdef USE_HDF5

  ! ->  Reading HDF5 file
  write(*,*) 'Importing HDF5 restart file "', trim(filename), '".' 
  
  ! -> Open HDF5 file
  call HDF5_open(trim(filename),file_id,error)
  if ( error /= 0 ) then
    write(*,*) '...failed!'
    return
  end if

  ! Restart file version
  rst_hdf5_version_tmp = 0
  call HDF5_integer_reading(file_id,rst_hdf5_version_tmp,"rst_hdf5_version")
  write(*,*) 'Restart file has rst_hdf5_version=', rst_hdf5_version_tmp
  if ( rst_hdf5_version_tmp > rst_hdf5_version_supported ) then
    write(*,*) 'ERROR: Cannot read the hdf5 restart file "', trim(filename), '" since it was created with a more recent code version.'
    write(*,*) '* rst_hdf5_version of the restart file: ', rst_hdf5_version_tmp
    write(*,*) '* rst_hdf5_version of the code version: ', rst_hdf5_version_supported
    write(*,*) '* Note that you can export an older restart file version with your newer code by'
    write(*,*) '    explicitly setting rst_hdf5_version in the namelist input file.'
    stop
  end if

  call HDF5_char_reading(file_id,version_control_tmp, "RCS_version")
  version_control = trim(adjustl(RCS_VERSION))

  call HDF5_integer_reading(file_id,jorek_model_tmp,"jorek_model")
  call HDF5_integer_reading(file_id,n_values_file,"n_var")
  if (n_aux_var == 0) call HDF5_integer_reading(file_id,n_aux_var,"n_aux_var") ! for diagnostic purposes
  
  import_3xx_4xx = .false.
  if ( (jorek_model >= 400) .and. (jorek_model <= 499) .and. (jorek_model_tmp >= 300) .and. (jorek_model_tmp <= 399) ) then
    import_3xx_4xx = .true. ! Import a JOREK model 3XX restart file into a 4XX binary
    write(*,*) 'WARNING: Restarting a JOREK model 3XX simulation with model 4XX.'
  else if ( n_var /= n_eq_var ) then
    write(*,*) 'WARNING: Importing stored fields with n_var /= n_eq_var.'
    write(*,*) '  n_var = ', n_var, ', n_eq_var = ', n_eq_var, ', n_values_file = ', n_values_file
    write(*,*) '  Stored field ordering and meanings are assumed compatible with the receiving model.'
    if ( n_values_file < n_eq_var ) then
      write(*,*) 'ERROR: Insufficient stored fields for field import.'
      write(*,*) '  stored fields in file       = ', n_values_file
      write(*,*) '  required equilibrium fields = ', n_eq_var
      write(*,*) '  var_index mapping           = ', var_index
      stop
    endif
    do k=1,n_var
      if ( (var_index(k) < 1) .or. (var_index(k) > n_values_file) ) then
        write(*,*) 'ERROR: Invalid var_index mapping for field import.'
        write(*,*) '  stored fields in file       = ', n_values_file
        write(*,*) '  required equilibrium fields = ', n_eq_var
        write(*,*) '  var_index mapping           = ', var_index
        stop
      endif
    enddo
  else if ( n_var /= n_values_file ) then
    write(*,*) 'ERROR: The number of variables in the restart file and the compiled JOREK binary does not agree.'
    write(*,*) '  Restarting normally works only with the same JOREK model.'
    write(*,*) '  As an exception, importing a 3XX restart file into model 4XX has been implemented.'
    stop
  end if
  n_values_import = n_values_file
  if (import_3xx_4xx) n_values_import = n_var
  call HDF5_integer_reading(file_id,n_order_tmp,"n_order")
  call HDF5_integer_reading(file_id,n_tor_tmp, "n_tor")
  n_tor_restart = n_tor_tmp
  if (rst_hdf5_version_tmp .eq. 2) then
    call HDF5_integer_reading(file_id,n_coord_tor_tmp, "n_coord_tor")
  else
    n_coord_tor_tmp = 1
  endif  
  call HDF5_integer_reading(file_id,n_period_tmp, "n_period")
  call HDF5_integer_reading(file_id,n_plane_tmp, "n_plane")
  call HDF5_integer_reading(file_id,n_vertex_max_tmp, "n_vertex_max")
  call HDF5_integer_reading(file_id,n_nodes_max_tmp, "n_nodes_max")
  call HDF5_integer_reading(file_id,n_elements_max_tmp, "n_elements_max")
  call HDF5_integer_reading(file_id,n_boundary_max_tmp, "n_boundary_max")
  call HDF5_integer_reading(file_id,n_pieces_max_tmp, "n_pieces_max")
  call HDF5_integer_reading(file_id,n_degrees_tmp, "n_degrees")
  if ( (n_var /= n_eq_var) .and. (n_degrees_tmp /= n_degrees) ) then
    write(*,*) 'ERROR: Polynomial order mismatch during field import.'
    write(*,*) '  stored derivatives in file = ', n_degrees_tmp
    write(*,*) '  required derivatives       = ', n_degrees
    stop
  endif
  call HDF5_integer_reading(file_id,nref_max_tmp, "nref_max")
  call HDF5_integer_reading(file_id,n_ref_list_tmp, "n_ref_list")


  if (allocated(mode_tmp))   call tr_deallocate(mode_tmp,"mode_tmp",CAT_UNKNOWN)
  allocate(mode_tmp(n_tor_tmp))
  mode_tmp = -1 ! unset

  if (format_rst == 1) then
    call HDF5_array1D_reading_int(file_id,mode_tmp,"mode_tmp")
    write(*,*) " import_restart, HDF5 file : n_var     = ",mode_tmp
    write(*,*) ' NEW format (1) : ',mode_tmp
  elseif (format_rst == 0) then
    do i=1, n_tor_tmp
       mode_tmp(i) = int(i / 2) * n_period_tmp
    end do
    modes_changed = .false.
    if (n_tor_tmp .ne. n_tor) then
      modes_changed = .true.
    elseif (sum(abs(mode_tmp-mode)) .gt. 0) then
      modes_changed = .true.
    end if
    
    write(*,*) ' OLD format (0) : '
    write(*,'(A,999i4)') ' previous modenumbers : ',mode_tmp
    write(*,'(A,999i4)') ' new mode numbers     : ',mode
    do i = 1, n_tor_tmp, 2
      kept = .false.
      do j = 1, n_tor, 2
        if ( mode_tmp(i) == mode(j) ) kept = .true.
      end do
      if ( .not. kept ) write (*,'(1x,a,i5,a)') 'Warning: The mode n=', mode_tmp(i), ' is being dropped!'
    end do
  elseif ( format_rst > 2 ) then
    write(*,'(A,i3)') ' restart file format not supported : ',format_rst
    stop
  endif

  if (n_tor_tmp .gt. n_tor) write(*,'(3(a,i5))') &
       ' Warning: Reducing number of harmonics from', n_tor_tmp, ' to', n_tor, '!'
  if (n_tor_tmp .lt. n_tor) write(*,'(3(a,i5))') &
       ' Warning: Increasing number of harmonics from', n_tor_tmp, ' to', n_tor, '!'
  if (n_period_tmp .ne. n_period) write(*,'(3(a,i5))') &
       ' Warning: n_period has changed from', n_period_tmp, ' to', n_period
  if (n_coord_tor_tmp .ne. n_coord_tor) then
    write(*,'(3(a,i5))') "Error: The number of toroidal harmonics in the grid representation has changed from ", &
                         n_coord_tor_tmp, " to ", n_coord_tor, "!"
    stop
  endif
    
  !write(*,'(2(A,i5))') ' Importing ',n_tor_tmp,' harmonics with n_period=', n_period_tmp 
  call HDF5_integer_reading(file_id,n_nodes_tmp,"n_nodes")
  call HDF5_integer_reading(file_id,n_dof_tmp,"n_dof")
  call HDF5_integer_reading(file_id,element_list%n_elements,"n_elements")

  ! initialise and allocate node_list
  call init_node_list(node_list, n_nodes_tmp, n_dof_tmp, n_values_import)


  aux_values_read = .false.
  if(present(aux_node_list)) then

    ! --- initialising aux_node_list
    call init_node_list(aux_node_list, n_nodes_tmp, n_dof_tmp, n_aux_var)

    ! --- checking if aux_values are saved
    call h5lexists_f(file_id,'aux_values',flag_exists,err_exists)
    if(flag_exists .and. err_exists == 0) then
      aux_values_read = .true.
    endif

  endif

  ! -> Allocate temporary arrays 
  call tr_allocate(t_x,     1,node_list%n_nodes,1,n_coord_tor_tmp,1,n_degrees_tmp,1,n_dim,         "node_list%x",     CAT_UNKNOWN)
  call tr_allocate(t_values,1,node_list%n_nodes,1,      n_tor_tmp,1,n_degrees_tmp,1,n_values_file, "node_list%values",CAT_UNKNOWN)
  call tr_allocate(t_deltas,1,node_list%n_nodes,1,      n_tor_tmp,1,n_degrees_tmp,1,n_values_file, "node_list%deltas",CAT_UNKNOWN)
  if(aux_values_read) then
    call tr_allocate(t_aux_values,1,aux_node_list%n_nodes,1,n_tor_tmp,1,n_degrees_tmp,1,n_aux_var, "aux_node_list%values",CAT_UNKNOWN)
  endif
   
#if STELLARATOR_MODEL
  call tr_allocate(t_r_tor_eq,1,node_list%n_nodes,1,n_degrees_tmp,                              "node_list%r_tor_eq",CAT_UNKNOWN)
  call tr_allocate(t_pressure,1,node_list%n_nodes,1,n_degrees_tmp,                              "node_list%pressure",CAT_UNKNOWN)
  call tr_allocate(t_j_field,1,node_list%n_nodes,1,n_coord_tor_tmp,1,n_degrees_tmp,1,n_dim+1,  "node_list%j_field",CAT_UNKNOWN)
  call tr_allocate(t_b_field,1,node_list%n_nodes,1,n_coord_tor_tmp,1,n_degrees_tmp,1,n_dim+1,    "node_list%b_field",     CAT_UNKNOWN)
  call tr_allocate(t_b_vac_field,1,node_list%n_nodes,1,n_coord_tor_tmp,1,n_degrees_tmp,1,n_dim+1,"node_list%b_vac_field",     CAT_UNKNOWN)
  call tr_allocate(t_chi_correction,1,node_list%n_nodes,1,     n_coord_tor_tmp,1,n_degrees_tmp,            "node_list%chi_correction",CAT_UNKNOWN)
  call tr_allocate(t_j_source,1,node_list%n_nodes,1,     n_tor_tmp,1,n_degrees_tmp,            "node_list%j_source",CAT_UNKNOWN)
#endif 

#ifdef fullmhd
  call tr_allocate(t_psi_eq,  1,node_list%n_nodes,1,n_degrees_tmp, "node_list%psi_eq",  CAT_UNKNOWN)
  call tr_allocate(t_Fprof_eq,1,node_list%n_nodes,1,n_degrees_tmp, "node_list%Fprof_eq",CAT_UNKNOWN)
#elif altcs
  call tr_allocate(t_psi_eq,  1,node_list%n_nodes,1,n_degrees_tmp, "node_list%psi_eq",  CAT_UNKNOWN)
#endif
 
  call tr_allocate(t_index,      1,node_list%n_nodes,1,n_degrees_tmp,"index",      CAT_UNKNOWN)
  call tr_allocate(t_boundary,   1,node_list%n_nodes,                "boundary",   CAT_UNKNOWN)
  call tr_allocate(t_axis_node,  1,node_list%n_nodes,                "axis_node",  CAT_UNKNOWN)
  call tr_allocate(t_axis_dof,   1,node_list%n_nodes,                "axis_dof",  CAT_UNKNOWN)
  call tr_allocate(t_parents,    1,node_list%n_nodes,1,2,            "parent",     CAT_UNKNOWN)
  call tr_allocate(t_parent_elem,1,node_list%n_nodes,                "parent_elem",CAT_UNKNOWN)
  call tr_allocate(t_ref_lambda, 1,node_list%n_nodes,                "ref_lambda" ,CAT_UNKNOWN)
  call tr_allocate(t_ref_mu,     1,node_list%n_nodes,                "ref_mu",     CAT_UNKNOWN)
  call tr_allocate(t_constrained,1,node_list%n_nodes,                "constrained",CAT_UNKNOWN)

  ! type_element, element_list%n_elements
  call tr_allocate(t_vertex,      1,element_list%n_elements,1,n_vertex_max,                 "vertex",CAT_UNKNOWN)
  call tr_allocate(t_neighbours,  1,element_list%n_elements,1,n_vertex_max,                 "neighbours",CAT_UNKNOWN)
  call tr_allocate(t_size,        1,element_list%n_elements,1,n_vertex_max,1,n_degrees_tmp, "size",CAT_UNKNOWN)
  call tr_allocate(t_father,      1,element_list%n_elements,                                "father",CAT_UNKNOWN)
  call tr_allocate(t_n_sons,      1,element_list%n_elements,                                "n_sons",CAT_UNKNOWN)
  call tr_allocate(t_n_gen,       1,element_list%n_elements,                                "n_gen",CAT_UNKNOWN)
  call tr_allocate(t_sons,        1,element_list%n_elements,1,4,                            "sons",CAT_UNKNOWN)
  call tr_allocate(t_contain_node,1,element_list%n_elements,1,5,                            "contain_node",CAT_UNKNOWN)
  call tr_allocate(t_nref,        1,element_list%n_elements,                                "nref",CAT_UNKNOWN)

  if (rst_hdf5_version .eq. 2) then
    call HDF5_array4D_reading(file_id,t_x,        'x')
  else
    call HDF5_array3D_reading(file_id,t_x(:,1,:,:),        'x')
  endif
  call HDF5_array4D_reading(file_id,t_values,   'values')
  if (jorek_model_tmp .eq. 180) then
    t_deltas = 0.d0 ! There are no meaningful deltas in the stellarator initialization "model" 180
  else
    call HDF5_array4D_reading(file_id,t_deltas,   'deltas')
  end if
  if(aux_values_read) then
     call HDF5_array4D_reading(file_id,t_aux_values,   'aux_values')
  endif

#if STELLARATOR_MODEL
  call HDF5_array2D_reading(file_id,t_r_tor_eq, 'r_tor_eq')
#if JOREK_MODEL == 180
  call HDF5_array2D_reading(file_id,t_pressure, 'pressure')
  call HDF5_array4D_reading(file_id,t_j_field,  'j_field')
  call HDF5_array4D_reading(file_id,t_b_field,   'b_field')
#endif

#ifdef WITH_TiTe
  call HDF5_real_reading(file_id,Ti_0_hdf5,'Ti_0')
  call HDF5_real_reading(file_id,Te_0_hdf5,'Te_0')
  if (use_defensive_checks) then
    if ((abs(Ti_0_hdf5 - Ti_0) .gt. 1.d-16) .or. (abs(Te_0_hdf5 - Te_0) .gt. 1.d-16)) then
      write(*,*) "Error: Value of Ti_0 or Te_0 in restart file and namelist are inconsistent: ", Ti_0_hdf5, Ti_0, Te_0_hdf5, Te_0
      stop
    endif
  else
    Ti_0 = Ti_0_hdf5; Te_0 = Te_0_hdf5
  endif
#else
  call HDF5_real_reading(file_id,T_0_hdf5,'T_0')
  if (use_defensive_checks) then
    if (abs(T_0_hdf5 - T_0) .gt. 1.d-16) then
      write(*,*) "Error: Value of T_0 in restart file and namelist are inconsistent: ", T_0_hdf5, T_0
      stop
    endif
  else
    T_0 = T_0_hdf5
  endif
#endif
  
  call HDF5_real_reading(file_id,F_0,'F0')
  if (abs(F_0 - F0) .gt. 1.d-16) then
    write(*,*) "Error: F0 in restart file and namelist are inconsistent: ", F_0, F0
    stop
  endif

  call HDF5_integer_reading(file_id,n_flux_hdf5,'n_flux')
  call HDF5_integer_reading(file_id,n_tht_hdf5,'n_tht')
  if ((n_tht_hdf5 .ne. n_tht) .or. (n_flux_hdf5 .ne. n_flux)) then
    write(*, *) "Error: Number of radial and poloidal in restart file and namelist are inconsistent: ", n_flux_hdf5, n_flux, n_tht_hdf5, n_tht
    stop
  endif

#ifndef USE_DOMM
#ifdef USE_EXT_FIELD
  call HDF5_array4D_reading(file_id,t_b_vac_field,   'b_vac_field')
#else
  call HDF5_array3D_reading(file_id,t_chi_correction, 'chi_correction')
#endif
#endif

  call HDF5_array3D_reading(file_id,t_j_source, 'j_source')
#endif /* STELLARATOR_MODEL */

#ifdef fullmhd
  call HDF5_array2D_reading(file_id,t_psi_eq,   'psi_eq')
  call HDF5_array2D_reading(file_id,t_Fprof_eq, 'Fprof_eq')
#elif altcs
  call HDF5_array2D_reading(file_id,t_psi_eq,   'psi_eq')
#endif

  call HDF5_array2D_reading_int (file_id,t_index,       'index')
  call HDF5_array1D_reading_int (file_id,t_boundary,    'boundary')
  call HDF5_array1D_reading_char(file_id,t_axis_node,   'axis_node')
  call HDF5_array1D_reading_int (file_id,t_axis_dof,    'axis_dof')
  call HDF5_array2D_reading_int (file_id,t_parents,     'parents')
  call HDF5_array1D_reading_int (file_id,t_parent_elem, 'parent_elem')
  call HDF5_array1D_reading     (file_id,t_ref_lambda,  'ref_lambda')
  call HDF5_array1D_reading     (file_id,t_ref_mu,      'ref_mu')
  call HDF5_array1D_reading_char(file_id,t_constrained, 'constrained')


  ! --- Detect new modes that need to be initialized to noise level
  if (allocated(new_mode))   call tr_deallocate(new_mode,"new_mode",CAT_UNKNOWN)
  allocate(new_mode(n_tor))
  new_mode(:)=1

  do m=1,n_tor_tmp,2
    do k=1, n_tor,2 
      if (mode_tmp(m) .eq. mode(k)) then
        if ((m .eq. 1) .and. (k.eq.1)) then
          new_mode(k)=0
        else
          new_mode(k-1)=0
          new_mode(k)=0
        end if
      end if
    end do
  end do
  if (any(new_mode .ne. 0)) write(*,'(a,999i4)') ' need initialization  : ', new_mode
  
  do i=1,node_list%n_nodes
    do j=1,n_degrees_tmp
      node_list%node(i)%x(:,j,:)  = t_x(i,:,j,:) 
    enddo
    node_list%node(i)%values = 0.d0 
    node_list%node(i)%deltas = 0.d0 

    do m=1,n_tor_tmp,2
      do k=1, n_tor,2
        do j=1,n_degrees_tmp 
          if (mode_tmp(m) .eq. mode(k)) then
            if ((m .eq. 1) .and. (k.eq.1)) then

                

              node_list%node(i)%values(k,j,1:n_values_file)   = t_values(i,m,j,1:n_values_file)
              node_list%node(i)%deltas(k,j,1:n_values_file)   = t_deltas(i,m,j,1:n_values_file)
            else
              node_list%node(i)%values(k-1,j,1:n_values_file) = t_values(i,m-1,j,1:n_values_file)
              node_list%node(i)%deltas(k-1,j,1:n_values_file) = t_deltas(i,m-1,j,1:n_values_file)
              node_list%node(i)%values(k,j,1:n_values_file)   = t_values(i,m,j,1:n_values_file)
              node_list%node(i)%deltas(k,j,1:n_values_file)   = t_deltas(i,m,j,1:n_values_file)
            end if
          end if
        enddo
      end do
    end do

    if(aux_values_read) then
     aux_node_list%node(i)%values = 0.d0
     do m=1,n_tor_tmp,2
      do k=1, n_tor,2
        do j=1,n_degrees_tmp 
          if (mode_tmp(m) .eq. mode(k)) then
            if ((m .eq. 1) .and. (k.eq.1)) then
              aux_node_list%node(i)%values(k,j,1:n_aux_var)   = t_aux_values(i,m,j,1:n_aux_var)
            else
              aux_node_list%node(i)%values(k-1,j,1:n_aux_var) = t_aux_values(i,m-1,j,1:n_aux_var)
              aux_node_list%node(i)%values(k,j,1:n_aux_var)   = t_aux_values(i,m,j,1:n_aux_var) 
            end if
          end if
        enddo
      end do
     end do
    endif
 
#if STELLARATOR_MODEL    
    node_list%node(i)%r_tor_eq = t_r_tor_eq(i,:)
#if JOREK_MODEL == 180
    node_list%node(i)%pressure = t_pressure(i,:)
    node_list%node(i)%b_field  = t_b_field(i,:,:,:)
    node_list%node(i)%j_field  = t_j_field(i,:,:,:)
#endif
#ifndef USE_DOMM
#ifdef USE_EXT_FIELD
    node_list%node(i)%b_vac_field     = t_b_vac_field(i,:,:,:)
#else
    node_list%node(i)%chi_correction  = t_chi_correction(i,:,:)
#endif
#endif
    node_list%node(i)%j_source = 0.d0 
    do m=1,n_tor_tmp,2
      do k=1, n_tor,2
        do j=1,n_degrees_tmp 
          if (mode_tmp(m) .eq. mode(k)) then
            if ((m .eq. 1) .and. (k.eq.1)) then
              node_list%node(i)%j_source(k,j)             = t_j_source(i,m,j)
            else
              node_list%node(i)%j_source(k-1,j)           = t_j_source(i,m-1,j)
              node_list%node(i)%j_source(k,j)               = t_j_source(i,m,j)
            end if
          end if
        enddo
      end do
    end do
#endif


    ! --- Split "total" temperature into electron and ion temperature
    if ( import_3xx_4xx ) then
      do j=1,n_degrees_tmp
        node_list%node(i)%values(:,j,var_Te) = node_list%node(i)%values(:,j,6) / 2.d0
        node_list%node(i)%deltas(:,j,var_Te) = node_list%node(i)%deltas(:,j,6) / 2.d0
        node_list%node(i)%values(:,j,var_Ti) = node_list%node(i)%values(:,j,6) / 2.d0
        node_list%node(i)%deltas(:,j,var_Ti) = node_list%node(i)%deltas(:,j,6) / 2.d0
      enddo
    end if


#ifdef fullmhd
    node_list%node(i)%psi_eq   = t_psi_eq(i,:)
    node_list%node(i)%Fprof_eq = t_Fprof_eq(i,:)
#elif altcs
    node_list%node(i)%psi_eq   = t_psi_eq(i,:)
#endif

    node_list%node(i)%index(1:n_degrees_tmp) = t_index(i,1:n_degrees_tmp)
    node_list%node(i)%boundary = t_boundary(i)
    if (t_axis_node(i) == 'T') then
       node_list%node(i)%axis_node = .true.
    else
       node_list%node(i)%axis_node = .false.
    end if
    node_list%node(i)%axis_dof = t_axis_dof(i)
    node_list%node(i)%parents = t_parents(i,:)
    node_list%node(i)%parent_elem = t_parent_elem(i)
    node_list%node(i)%ref_lambda = t_ref_lambda(i)
    node_list%node(i)%ref_mu = t_ref_mu(i)
    if (t_constrained(i) == 'T') then
       node_list%node(i)%constrained = .true.
    else
       node_list%node(i)%constrained = .false.
    end if
  end do

  if (n_var /= n_eq_var) then
    index_total = -1
    do i=1,node_list%n_nodes
      index_total = max(index_total,maxval(node_list%node(i)%index))
    enddo
    node_list%n_dof = index_total * n_tor * n_var
  endif

  call HDF5_array2D_reading_int(file_id,t_vertex,      'vertex')
  call HDF5_array2D_reading_int(file_id,t_neighbours,  'neighbours')
  call HDF5_array3D_reading    (file_id,t_size,        'size')
  call HDF5_array1D_reading_int(file_id,t_father,      'father')
  call HDF5_array1D_reading_int(file_id,t_n_sons,      'n_sons')
  call HDF5_array1D_reading_int(file_id,t_n_gen,       'n_gen')
  call HDF5_array2D_reading_int(file_id,t_sons,        'sons')
  call HDF5_array2D_reading_int(file_id,t_contain_node,'contain_node')
  call HDF5_array1D_reading_int(file_id,t_nref,        'nref')

  do i=1,element_list%n_elements
    element_list%element(i)%vertex                  = t_vertex(i,:)
    element_list%element(i)%neighbours              = t_neighbours(i,:)
    element_list%element(i)%size(:,1:n_degrees_tmp) = t_size(i,:,1:n_degrees_tmp)
    element_list%element(i)%father                  = t_father(i)
    element_list%element(i)%n_sons                  = t_n_sons(i)
    element_list%element(i)%n_gen                   = t_n_gen(i)
    element_list%element(i)%sons                    = t_sons(i,:)
    element_list%element(i)%contain_node            = t_contain_node(i,:)
    element_list%element(i)%nref                    = t_nref(i)
  end do
   
  call HDF5_real_reading(file_id,tstep_rst,'tstep')
  call HDF5_real_reading(file_id,eta_rst,'eta')
  call HDF5_real_reading(file_id,visco_rst,'visco')
  call HDF5_real_reading(file_id,visco_par_rst,'visco_par')
  call HDF5_integer_reading(file_id,index_start,'index_now')
  index_now = index_start
  call HDF5_real_reading(file_id,t_start,'t_now')
  call HDF5_char_reading(file_id,t_current_prof_initialized,'current_prof_initialized')
  if (t_current_prof_initialized .eq. 'T') then
    current_prof_initialized = .true.
  else
    current_prof_initialized = .false.
  end if
  

  if (index_start .ge. 1) then

    if (allocated(xtime)) call tr_deallocate(xtime,"xtime",CAT_UNKNOWN)
    call tr_allocate(xtime,1,index_start+nstep,"xtime",CAT_UNKNOWN)
    call HDF5_array1D_reading(file_id,xtime,'xtime')

    if (allocated(t_energies))   call tr_deallocate(t_energies,"t_energies",CAT_UNKNOWN)
    call tr_allocate(t_energies,1,n_tor_tmp,1,2,1,index_start+nstep,"t_energies",CAT_UNKNOWN)
    t_energies = 0.d0
    call HDF5_array3D_reading(file_id,t_energies,'energies')

    if (allocated(energies))   call tr_deallocate(energies,"energies",CAT_UNKNOWN)
    call tr_allocate(energies,1,n_tor,1,2,1,index_start+nstep,"energies",CAT_UNKNOWN)
    energies = 0.d0

    do m=1,n_tor_tmp,2
      do k=1, n_tor,2 
        if (mode_tmp(m) .eq. mode(k)) then
          if ((m .eq. 1) .and. (k.eq.1)) then
            energies(k,:,:) = t_energies(m,:,:)
          else
            energies(k-1:k,:,:) = t_energies(m-1:m,:,:)
          end if
        end if
      end do
    end do

    if (allocated(R_axis_t)) call tr_deallocate(R_axis_t,"R_axis_t",CAT_UNKNOWN)
    call tr_allocate(R_axis_t,1,index_start+nstep,"R_axis_t",CAT_UNKNOWN)
    R_axis_t = 0.d0
    call HDF5_array1D_reading(file_id,R_axis_t,'R_axis_t')
    
    if (allocated(Z_axis_t)) call tr_deallocate(Z_axis_t,"Z_axis_t",CAT_UNKNOWN)
    call tr_allocate(Z_axis_t,1,index_start+nstep,"Z_axis_t",CAT_UNKNOWN)
    Z_axis_t = 0.d0
    call HDF5_array1D_reading(file_id,Z_axis_t,'Z_axis_t')
    
    if (allocated(psi_axis_t)) call tr_deallocate(psi_axis_t,"psi_axis_t",CAT_UNKNOWN)
    call tr_allocate(psi_axis_t,1,index_start+nstep,"psi_axis_t",CAT_UNKNOWN)
    psi_axis_t = 0.d0
    call HDF5_array1D_reading(file_id,psi_axis_t,'psi_axis_t')
    
    if (allocated(R_xpoint_t)) call tr_deallocate(R_xpoint_t,"R_xpoint_t",CAT_UNKNOWN)
    call tr_allocate(R_xpoint_t,1,index_start+nstep,1,2,"R_xpoint_t",CAT_UNKNOWN)
    R_xpoint_t = 0.d0
    call HDF5_array2D_reading(file_id,R_xpoint_t,'R_xpoint_t')
    
    if (allocated(Z_xpoint_t)) call tr_deallocate(Z_xpoint_t,"Z_xpoint_t",CAT_UNKNOWN)
    call tr_allocate(Z_xpoint_t,1,index_start+nstep,1,2,"Z_xpoint_t",CAT_UNKNOWN)
    Z_xpoint_t = 0.d0
    call HDF5_array2D_reading(file_id,Z_xpoint_t,'Z_xpoint_t')

    if (allocated(psi_xpoint_t)) call tr_deallocate(psi_xpoint_t,"psi_xpoint_t",CAT_UNKNOWN)
    call tr_allocate(psi_xpoint_t,1,index_start+nstep,1,2,"psi_xpoint_t",CAT_UNKNOWN)
    psi_xpoint_t = 0.d0
    call HDF5_array2D_reading(file_id,psi_xpoint_t,'psi_xpoint_t')

    if (allocated(R_bnd_t)) call tr_deallocate(R_bnd_t,"R_bnd_t",CAT_UNKNOWN)
    call tr_allocate(R_bnd_t,1,index_start+nstep,"R_bnd_t",CAT_UNKNOWN)
    R_bnd_t = 0.d0
    call HDF5_array1D_reading(file_id,R_bnd_t,'R_bnd_t')
    
    if (allocated(Z_bnd_t)) call tr_deallocate(Z_bnd_t,"Z_bnd_t",CAT_UNKNOWN)
    call tr_allocate(Z_bnd_t,1,index_start+nstep,"Z_bnd_t",CAT_UNKNOWN)
    Z_bnd_t = 0.d0
    call HDF5_array1D_reading(file_id,Z_bnd_t,'Z_bnd_t')
    
    if (allocated(psi_bnd_t)) call tr_deallocate(psi_bnd_t,"psi_bnd_t",CAT_UNKNOWN)
    call tr_allocate(psi_bnd_t,1,index_start+nstep,"psi_bnd_t",CAT_UNKNOWN)
    psi_bnd_t = 0.d0
    call HDF5_array1D_reading(file_id,psi_bnd_t,'psi_bnd_t')
    
    if (allocated(current_t)) call tr_deallocate(current_t,"current_t",CAT_UNKNOWN)
    call tr_allocate(current_t,1,index_start+nstep,"current_t",CAT_UNKNOWN)
    current_t = 0.d0
    call HDF5_array1D_reading(file_id,current_t,'current_t')
    
    if (allocated(beta_p_t)) call tr_deallocate(beta_p_t,"beta_p_t",CAT_UNKNOWN)
    call tr_allocate(beta_p_t,1,index_start+nstep,"beta_p_t",CAT_UNKNOWN)
    beta_p_t = 0.d0
    call HDF5_array1D_reading(file_id,beta_p_t,'beta_p_t')
    
    if (allocated(beta_t_t)) call tr_deallocate(beta_t_t,"beta_t_t",CAT_UNKNOWN)
    call tr_allocate(beta_t_t,1,index_start+nstep,"beta_t_t",CAT_UNKNOWN)
    beta_t_t = 0.d0
    call HDF5_array1D_reading(file_id,beta_t_t,'beta_t_t')
    
    if (allocated(beta_n_t)) call tr_deallocate(beta_n_t,"beta_n_t",CAT_UNKNOWN)
    call tr_allocate(beta_n_t,1,index_start+nstep,"beta_n_t",CAT_UNKNOWN)
    beta_n_t = 0.d0
    call HDF5_array1D_reading(file_id,beta_n_t,'beta_n_t')
    
    if (allocated(density_in_t)) call tr_deallocate(density_in_t,"density_in_t",CAT_UNKNOWN)
    call tr_allocate(density_in_t,1,index_start+nstep,"density_in_t",CAT_UNKNOWN)
    density_in_t = 0.d0
    call HDF5_array1D_reading(file_id,density_in_t,'density_in_t')
    
    if (allocated(density_out_t)) call tr_deallocate(density_out_t,"density_out_t",CAT_UNKNOWN)
    call tr_allocate(density_out_t,1,index_start+nstep,"density_out_t",CAT_UNKNOWN)
    density_out_t = 0.d0
    call HDF5_array1D_reading(file_id,density_out_t,'density_out_t')
    
    if (allocated(pressure_in_t)) call tr_deallocate(pressure_in_t,"pressure_in_t",CAT_UNKNOWN)
    call tr_allocate(pressure_in_t,1,index_start+nstep,"pressure_in_t",CAT_UNKNOWN)
    pressure_in_t = 0.d0
    call HDF5_array1D_reading(file_id,pressure_in_t,'pressure_in_t')
    
    if (allocated(pressure_out_t)) call tr_deallocate(pressure_out_t,"pressure_out_t",CAT_UNKNOWN)
    call tr_allocate(pressure_out_t,1,index_start+nstep,"pressure_out_t",CAT_UNKNOWN)
    pressure_out_t = 0.d0
    call HDF5_array1D_reading(file_id,pressure_out_t,'pressure_out_t')
    
    if (allocated(heat_src_in_t)) call tr_deallocate(heat_src_in_t,"heating_power_t",CAT_UNKNOWN)
    call tr_allocate(heat_src_in_t,1,index_start+nstep,"heat_src_in_t",CAT_UNKNOWN)
    heat_src_in_t = 0.d0
    call HDF5_array1D_reading(file_id,heat_src_in_t,'heat_src_in_t')
    
    if (allocated(heat_src_out_t)) call tr_deallocate(heat_src_out_t,"heating_power_t",CAT_UNKNOWN)
    call tr_allocate(heat_src_out_t,1,index_start+nstep,"heat_src_out_t",CAT_UNKNOWN)
    heat_src_out_t = 0.d0
    call HDF5_array1D_reading(file_id,heat_src_out_t,'heat_src_out_t')
    
    if (allocated(part_src_in_t)) call tr_deallocate(part_src_in_t,"parting_power_t",CAT_UNKNOWN)
    call tr_allocate(part_src_in_t,1,index_start+nstep,"part_src_in_t",CAT_UNKNOWN)
    part_src_in_t = 0.d0
    call HDF5_array1D_reading(file_id,part_src_in_t,'part_src_in_t')
    
    if (allocated(part_src_out_t)) call tr_deallocate(part_src_out_t,"parting_power_t",CAT_UNKNOWN)
    call tr_allocate(part_src_out_t,1,index_start+nstep,"part_src_out_t",CAT_UNKNOWN)
    part_src_out_t = 0.d0
    call HDF5_array1D_reading(file_id,part_src_out_t,'part_src_out_t')
  
    if (allocated(E_tot_t)) call tr_deallocate(E_tot_t,"E_tot_t",CAT_UNKNOWN)
    call tr_allocate(E_tot_t,1,index_start+nstep,"E_tot_t",CAT_UNKNOWN)
    E_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,E_tot_t,'E_tot_t')

    if (allocated(helicity_tot_t)) call tr_deallocate(helicity_tot_t,"helicity_tot_t",CAT_UNKNOWN)
    call tr_allocate(helicity_tot_t,1,index_start+nstep,"helicity_tot_t",CAT_UNKNOWN)
    helicity_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,helicity_tot_t,'helicity_tot_t')

    if (allocated(thermal_tot_t)) call tr_deallocate(thermal_tot_t,"thermal_tot_t",CAT_UNKNOWN)
    call tr_allocate(thermal_tot_t,1,index_start+nstep,"thermal_tot_t",CAT_UNKNOWN)
    thermal_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,thermal_tot_t,'thermal_tot_t')

    if (allocated(thermal_e_tot_t)) call tr_deallocate(thermal_e_tot_t,"thermal_e_tot_t",CAT_UNKNOWN)
    call tr_allocate(thermal_e_tot_t,1,index_start+nstep,"thermal_e_tot_t",CAT_UNKNOWN)
    thermal_e_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,thermal_e_tot_t,'thermal_e_tot_t')

    if (allocated(thermal_i_tot_t)) call tr_deallocate(thermal_i_tot_t,"thermal_i_tot_t",CAT_UNKNOWN)
    call tr_allocate(thermal_i_tot_t,1,index_start+nstep,"thermal_i_tot_t",CAT_UNKNOWN)
    thermal_i_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,thermal_i_tot_t,'thermal_i_tot_t')

    if (allocated(kin_par_tot_t)) call tr_deallocate(kin_par_tot_t,"kin_par_tot_t",CAT_UNKNOWN)
    call tr_allocate(kin_par_tot_t,1,index_start+nstep,"kin_par_tot_t",CAT_UNKNOWN)
    kin_par_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,kin_par_tot_t,'kin_par_tot_t')

    if (allocated(kin_perp_tot_t)) call tr_deallocate(kin_perp_tot_t,"kin_perp_tot_t",CAT_UNKNOWN)
    call tr_allocate(kin_perp_tot_t,1,index_start+nstep,"kin_perp_tot_t",CAT_UNKNOWN)
    kin_perp_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,kin_perp_tot_t,'kin_perp_tot_t')

    if (allocated(Ip_tot_t)) call tr_deallocate(Ip_tot_t,"Ip_tot_t",CAT_UNKNOWN)
    call tr_allocate(Ip_tot_t,1,index_start+nstep,"Ip_tot_t",CAT_UNKNOWN)
    Ip_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,Ip_tot_t,'Ip_tot_t')

    if (allocated(ohmic_tot_t)) call tr_deallocate(ohmic_tot_t,"ohmic_tot_t",CAT_UNKNOWN)
    call tr_allocate(ohmic_tot_t,1,index_start+nstep,"ohmic_tot_t",CAT_UNKNOWN)
    ohmic_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,ohmic_tot_t,'ohmic_tot_t')

    if (allocated(Wmag_tot_t)) call tr_deallocate(Wmag_tot_t,"Wmag_tot_t",CAT_UNKNOWN)
    call tr_allocate(Wmag_tot_t,1,index_start+nstep,"Wmag_tot_t",CAT_UNKNOWN)
    Wmag_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,Wmag_tot_t,'Wmag_tot_t')

    if (allocated(Magwork_tot_t)) call tr_deallocate(Magwork_tot_t,"Magwork_tot_t",CAT_UNKNOWN)
    call tr_allocate(Magwork_tot_t,1,index_start+nstep,"Magwork_tot_t",CAT_UNKNOWN)
    Magwork_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,Magwork_tot_t,'Magwork_tot_t')

    if (allocated(flux_qpar_t)) call tr_deallocate(flux_qpar_t,"flux_qpar_t",CAT_UNKNOWN)
    call tr_allocate(flux_qpar_t,1,index_start+nstep,"flux_qpar_t",CAT_UNKNOWN)
    flux_qpar_t = 0.d0
    call HDF5_array1D_reading(file_id,flux_qpar_t,'flux_qpar_t')

    if (allocated(flux_qperp_t)) call tr_deallocate(flux_qperp_t,"flux_qperp_t",CAT_UNKNOWN)
    call tr_allocate(flux_qperp_t,1,index_start+nstep,"flux_qperp_t",CAT_UNKNOWN)
    flux_qperp_t = 0.d0
    call HDF5_array1D_reading(file_id,flux_qperp_t,'flux_qperp_t')

    if (allocated(flux_kinpar_t)) call tr_deallocate(flux_kinpar_t,"flux_kinpar_t",CAT_UNKNOWN)
    call tr_allocate(flux_kinpar_t,1,index_start+nstep,"flux_kinpar_t",CAT_UNKNOWN)
    flux_kinpar_t = 0.d0
    call HDF5_array1D_reading(file_id,flux_kinpar_t,'flux_kinpar_t')

    if (allocated(flux_poynting_t)) call tr_deallocate(flux_poynting_t,"flux_poynting_t",CAT_UNKNOWN)
    call tr_allocate(flux_poynting_t,1,index_start+nstep,"flux_poynting_t",CAT_UNKNOWN)
    flux_poynting_t = 0.d0
    call HDF5_array1D_reading(file_id,flux_poynting_t,'flux_poynting_t')

    if (allocated(flux_Pvn_t)) call tr_deallocate(flux_Pvn_t,"flux_Pvn_t",CAT_UNKNOWN)
    call tr_allocate(flux_Pvn_t,1,index_start+nstep,"flux_Pvn_t",CAT_UNKNOWN)
    flux_Pvn_t = 0.d0
    call HDF5_array1D_reading(file_id,flux_Pvn_t,'flux_Pvn_t')

    if (allocated(dE_tot_dt)) call tr_deallocate(dE_tot_dt,"dE_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dE_tot_dt,1,index_start+nstep,"dE_tot_dt",CAT_UNKNOWN)
    dE_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dE_tot_dt,'dE_tot_dt')

    if (allocated(dWmag_tot_dt)) call tr_deallocate(dWmag_tot_dt,"dWmag_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dWmag_tot_dt,1,index_start+nstep,"dWmag_tot_dt",CAT_UNKNOWN)
    dWmag_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dWmag_tot_dt,'dWmag_tot_dt')

    if (allocated(dthermal_tot_dt)) call tr_deallocate(dthermal_tot_dt,"dthermal_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dthermal_tot_dt,1,index_start+nstep,"dthermal_tot_dt",CAT_UNKNOWN)
    dthermal_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dthermal_tot_dt,'dthermal_tot_dt')

    if (allocated(dkinperp_tot_dt)) call tr_deallocate(dkinperp_tot_dt,"dkinperp_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dkinperp_tot_dt,1,index_start+nstep,"dkinperp_tot_dt",CAT_UNKNOWN)
    dkinperp_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dkinperp_tot_dt,'dkinperp_tot_dt')

    if (allocated(dkinpar_tot_dt)) call tr_deallocate(dkinpar_tot_dt,"dkinpar_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dkinpar_tot_dt,1,index_start+nstep,"dkinpar_tot_dt",CAT_UNKNOWN)
    dkinpar_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dkinpar_tot_dt,'dkinpar_tot_dt')

    if (allocated(heat_src_tot_t)) call tr_deallocate(heat_src_tot_t,"heat_src_tot_t",CAT_UNKNOWN)
    call tr_allocate(heat_src_tot_t,1,index_start+nstep,"heat_src_tot_t",CAT_UNKNOWN)
    heat_src_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,heat_src_tot_t,'heat_src_tot_t')

    if (allocated(part_src_tot_t)) call tr_deallocate(part_src_tot_t,"part_src_tot_t",CAT_UNKNOWN)
    call tr_allocate(part_src_tot_t,1,index_start+nstep,"part_src_tot_t",CAT_UNKNOWN)
    part_src_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,part_src_tot_t,'part_src_tot_t')

    if (allocated(li3_tot_t)) call tr_deallocate(li3_tot_t,"li3_tot_t",CAT_UNKNOWN)
    call tr_allocate(li3_tot_t,1,index_start+nstep,"li3_tot_t",CAT_UNKNOWN)
    li3_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,li3_tot_t,'li3_tot_t')

    if (allocated(li3_t)) call tr_deallocate(li3_t,"li3_t",CAT_UNKNOWN)
    call tr_allocate(li3_t,1,index_start+nstep,"li3_t",CAT_UNKNOWN)
    li3_t = 0.d0
    call HDF5_array1D_reading(file_id,li3_t,'li3_t')

    if (allocated(viscopar_flux_t)) call tr_deallocate(viscopar_flux_t,"viscopar_flux_t",CAT_UNKNOWN)
    call tr_allocate(viscopar_flux_t,1,index_start+nstep,"viscopar_flux_t",CAT_UNKNOWN)
    viscopar_flux_t = 0.d0
    call HDF5_array1D_reading(file_id,viscopar_flux_t,'viscopar_flux_t')

    if (allocated(viscopar_dissip_tot_t)) call tr_deallocate(viscopar_dissip_tot_t,"viscopar_dissip_tot_t",CAT_UNKNOWN)
    call tr_allocate(viscopar_dissip_tot_t,1,index_start+nstep,"viscopar_dissip_tot_t",CAT_UNKNOWN)
    viscopar_dissip_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,viscopar_dissip_tot_t,'viscopar_dissip_tot_t')

    if (allocated(visco_dissip_tot_t)) call tr_deallocate(visco_dissip_tot_t,"visco_dissip_tot_t",CAT_UNKNOWN)
    call tr_allocate(visco_dissip_tot_t,1,index_start+nstep,"visco_dissip_tot_t",CAT_UNKNOWN)
    visco_dissip_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,visco_dissip_tot_t,'visco_dissip_tot_t')

    if (allocated(friction_dissip_tot_t)) call tr_deallocate(friction_dissip_tot_t,"friction_dissip_tot_t",CAT_UNKNOWN)
    call tr_allocate(friction_dissip_tot_t,1,index_start+nstep,"friction_dissip_tot_t",CAT_UNKNOWN)
    friction_dissip_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,friction_dissip_tot_t,'friction_dissip_tot_t')

    if (allocated(thmwork_tot_t)) call tr_deallocate(thmwork_tot_t,"thmwork_tot_t",CAT_UNKNOWN)
    call tr_allocate(thmwork_tot_t,1,index_start+nstep,"thmwork_tot_t",CAT_UNKNOWN)
    thmwork_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,thmwork_tot_t,'thmwork_tot_t')


    if (allocated(volume_t)) call tr_deallocate(volume_t,"volume_t",CAT_UNKNOWN)
    call tr_allocate(volume_t,1,index_start+nstep,"volume_t",CAT_UNKNOWN)
    volume_t = 0.d0
    call HDF5_array1D_reading(file_id,volume_t,'volume_t')

    if (allocated(area_t)) call tr_deallocate(area_t,"area_t",CAT_UNKNOWN)
    call tr_allocate(area_t,1,index_start+nstep,"area_t",CAT_UNKNOWN)
    area_t = 0.d0
    call HDF5_array1D_reading(file_id,area_t,'area_t')

    if (allocated(mag_ener_src_tot)) call tr_deallocate(mag_ener_src_tot,"mag_ener_src_tot",CAT_UNKNOWN)
    call tr_allocate(mag_ener_src_tot,1,index_start+nstep,"mag_ener_src_tot",CAT_UNKNOWN)
    mag_ener_src_tot = 0.d0
    call HDF5_array1D_reading(file_id,mag_ener_src_tot,'mag_ener_src_tot')

    if (allocated(part_flux_Dpar_t)) call tr_deallocate(part_flux_Dpar_t,"part_flux_Dpar_t",CAT_UNKNOWN)
    call tr_allocate(part_flux_Dpar_t,1,index_start+nstep,"part_flux_Dpar_t",CAT_UNKNOWN)
    part_flux_Dpar_t = 0.d0
    call HDF5_array1D_reading(file_id,part_flux_Dpar_t,'part_flux_Dpar_t')

    if (allocated(part_flux_Dperp_t)) call tr_deallocate(part_flux_Dperp_t,"part_flux_Dperp_t",CAT_UNKNOWN)
    call tr_allocate(part_flux_Dperp_t,1,index_start+nstep,"part_flux_Dperp_t",CAT_UNKNOWN)
    part_flux_Dperp_t = 0.d0
    call HDF5_array1D_reading(file_id,part_flux_Dperp_t,'part_flux_Dperp_t')

    if (allocated(part_flux_Vpar_t)) call tr_deallocate(part_flux_Vpar_t,"part_flux_Vpar_t",CAT_UNKNOWN)
    call tr_allocate(part_flux_Vpar_t,1,index_start+nstep,"part_flux_Vpar_t",CAT_UNKNOWN)
    part_flux_Vpar_t = 0.d0
    call HDF5_array1D_reading(file_id,part_flux_Vpar_t,'part_flux_Vpar_t')

    if (allocated(part_flux_Vperp_t)) call tr_deallocate(part_flux_Vperp_t,"part_flux_Vperp_t",CAT_UNKNOWN)
    call tr_allocate(part_flux_Vperp_t,1,index_start+nstep,"part_flux_Vperp_t",CAT_UNKNOWN)
    part_flux_Vperp_t = 0.d0
    call HDF5_array1D_reading(file_id,part_flux_Vperp_t,'part_flux_Vperp_t')

    if (allocated(npart_flux_t)) call tr_deallocate(npart_flux_t,"npart_flux_t",CAT_UNKNOWN)
    call tr_allocate(npart_flux_t,1,index_start+nstep,"npart_flux_t",CAT_UNKNOWN)
    npart_flux_t = 0.d0
    call HDF5_array1D_reading(file_id,npart_flux_t,'npart_flux_t')

    if (allocated(dpart_tot_dt)) call tr_deallocate(dpart_tot_dt,"dpart_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dpart_tot_dt,1,index_start+nstep,"dpart_tot_dt",CAT_UNKNOWN)
    dpart_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dpart_tot_dt,'dpart_tot_dt')

    if (allocated(dnpart_tot_dt)) call tr_deallocate(dnpart_tot_dt,"dnpart_tot_dt",CAT_UNKNOWN)
    call tr_allocate(dnpart_tot_dt,1,index_start+nstep,"dnpart_tot_dt",CAT_UNKNOWN)
    dnpart_tot_dt = 0.d0
    call HDF5_array1D_reading(file_id,dnpart_tot_dt,'dnpart_tot_dt')

    if (allocated(npart_tot_t)) call tr_deallocate(npart_tot_t,"npart_tot_t",CAT_UNKNOWN)
    call tr_allocate(npart_tot_t,1,index_start+nstep,"npart_tot_t",CAT_UNKNOWN)
    npart_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,npart_tot_t,'npart_tot_t')

    if (allocated(density_tot_t)) call tr_deallocate(density_tot_t,"density_tot_t",CAT_UNKNOWN)
    call tr_allocate(density_tot_t,1,index_start+nstep,"density_tot_t",CAT_UNKNOWN)
    density_tot_t = 0.d0
    call HDF5_array1D_reading(file_id,density_tot_t,'density_tot_t')
    
    if (allocated(Px_t)) call tr_deallocate(Px_t,"Px_t",CAT_UNKNOWN)
    call tr_allocate(Px_t,1,index_start+nstep,"Px_t",CAT_UNKNOWN)
    Px_t = 0.d0
    call HDF5_array1D_reading(file_id,Px_t,'Px_t')
    
    if (allocated(Py_t)) call tr_deallocate(Py_t,"Py_t",CAT_UNKNOWN)
    call tr_allocate(Py_t,1,index_start+nstep,"Py_t",CAT_UNKNOWN)
    Py_t = 0.d0
    call HDF5_array1D_reading(file_id,Py_t,'Py_t')
    
    if (allocated(dPx_dt)) call tr_deallocate(dPx_dt,"dPx_dt",CAT_UNKNOWN)
    call tr_allocate(dPx_dt,1,index_start+nstep,"dPx_dt",CAT_UNKNOWN)
    dPx_dt = 0.d0
    call HDF5_array1D_reading(file_id,dPx_dt,'dPx_dt')
    
    if (allocated(dPy_dt)) call tr_deallocate(dPy_dt,"dPy_dt",CAT_UNKNOWN)
    call tr_allocate(dPy_dt,1,index_start+nstep,"dPy_dt",CAT_UNKNOWN)
    dPy_dt = 0.d0
    call HDF5_array1D_reading(file_id,dPy_dt,'dPy_dt')

#ifdef JECCD                   
    if (allocated(t_energies2))   call tr_deallocate(t_energies2,"t_energies2",CAT_UNKNOWN)
    call tr_allocate(t_energies2,1,n_tor_tmp,1,2,1,index_start+nstep, "t_energies2",CAT_UNKNOWN)
    if (allocated(t_energies3))   call tr_deallocate(t_energies3,"t_energies3",CAT_UNKNOWN)
    call tr_allocate(t_energies3,1,n_tor_tmp,1,2,1,index_start+nstep, "t_energies3",CAT_UNKNOWN)
    t_energies2 = 0.d0
    t_energies3 = 0.d0
    call HDF5_array3D_reading(file_id,t_energies2,'energies2')
    call HDF5_array3D_reading(file_id,t_energies3,'energies3')

    if (allocated(energies2))   call tr_deallocate(energies2,"energies2",CAT_UNKNOWN)
    call tr_allocate(energies2,1,n_tor,1,2,1,index_start+nstep, "energies2",CAT_UNKNOWN)
    if (allocated(energies3))   call tr_deallocate(energies3,"energies3",CAT_UNKNOWN)
    call tr_allocate(energies3,1,n_tor,1,2,1,index_start+nstep, "energies3",CAT_UNKNOWN)
    energies2 = 0.d0
    energies3 = 0.d0

    do m=1,n_tor_tmp,2
      do k=1, n_tor,2 
        if (mode_tmp(m) .eq. mode(k)) then
          if ((m .eq. 1) .and. (k.eq.1)) then
            energies2(k,:,:) = t_energies2(m,:,:)
            energies3(k,:,:) = t_energies3(m,:,:)
          else
            energies2(k-1:k,:,:) = t_energies2(m-1:m,:,:)
            energies3(k-1:k,:,:) = t_energies3(m-1:m,:,:)
          end if
        end if
      end do
    end do

#ifdef JEC2DIAG
    if (allocated(t_energies4))   call tr_deallocate(t_energies4,"t_energies4",CAT_UNKNOWN)
    call tr_allocate(t_energies4,1,n_tor_tmp,1,2,1,index_start+nstep, "t_energies4",CAT_UNKNOWN)
    t_energies4 = 0.d0
    call HDF5_array3D_reading(file_id,t_energies4,'energies4')

    if (allocated(energies4))   call tr_deallocate(energies4,"energies4",CAT_UNKNOWN)
    call tr_allocate(energies4,1,n_tor,1,2,1,index_start+nstep, "energies4",CAT_UNKNOWN)
    energies4 = 0.d0
    do m=1,n_tor_tmp,2
      do k=1, n_tor,2 
        if (mode_tmp(m) .eq. mode(k)) then
          if ((m .eq. 1) .and. (k.eq.1)) then
            energies4(k,:,:) = t_energies4(m,:,:)
          else
            energies4(k-1:k,:,:) = t_energies4(m-1:m,:,:)
          end if
        end if
      end do
    end do
#endif

#endif
  end if

  ! --- Initialize previous timestep size for variable-dt Gears
  if (index_start <= 0) then
    tstep_prev = 0.d0
  else if (index_start == 1) then
    tstep_prev = max(tstep_rst, 0.d0)
  else
    tstep_prev = xtime(index_start) - xtime(index_start - 1)
    if (tstep_prev <= 0.d0 .and. tstep_rst > 0.d0) tstep_prev = tstep_rst
  end if

  ! Import restart Vacuum 
  call import_HDF5_restart_vacuum(file_id, freeboundary, resistive_wall)
  
  !--- Some parameters need to be scaled when importing a free-boundary equilibrium
  T_0  = T_0  * current_FB_fact / prev_FB_fact
  T_1  = T_1  * current_FB_fact / prev_FB_fact
  FF_0 = FF_0 * current_FB_fact / prev_FB_fact
  FF_1 = FF_1 * current_FB_fact / prev_FB_fact
  prev_FB_fact = current_FB_fact
  
  if (use_pellet) then
     if (index_start .ge. 1) then
        if (allocated(xtime_pellet_R)) call tr_deallocate(xtime_pellet_R,"xtime_pellet_R",CAT_UNKNOWN)
        call tr_allocate(xtime_pellet_R,1,index_start+nstep,"xtime_pellet_R",CAT_UNKNOWN)
        if (allocated(xtime_pellet_Z)) call tr_deallocate(xtime_pellet_Z,"xtime_pellet_Z",CAT_UNKNOWN)
        call tr_allocate(xtime_pellet_Z,1,index_start+nstep,"xtime_pellet_Z",CAT_UNKNOWN)
        if (allocated(xtime_pellet_psi)) call tr_deallocate(xtime_pellet_psi,"xtime_pellet_psi",CAT_UNKNOWN)
        call tr_allocate(xtime_pellet_psi,1,index_start+nstep,"xtime_pellet_psi",CAT_UNKNOWN)
        if (allocated(xtime_pellet_particles)) &
             call tr_deallocate(xtime_pellet_particles,"xtime_pellet_particles",CAT_UNKNOWN)
        call tr_allocate(xtime_pellet_particles,1,index_start+nstep,"xtime_pellet_particles",CAT_UNKNOWN)
        if (allocated(xtime_phys_ablation)) &
             call tr_deallocate(xtime_phys_ablation,"xtime_phys_ablation",CAT_UNKNOWN)
        call tr_allocate(xtime_phys_ablation,1,index_start+nstep,"xtime_phys_ablation",CAT_UNKNOWN)

        call HDF5_array1D_reading(file_id,xtime_pellet_R,"xtime_pellet_R")
        call HDF5_array1D_reading(file_id,xtime_pellet_Z,"xtime_pellet_Z")
        call HDF5_array1D_reading(file_id,xtime_pellet_psi,"xtime_pellet_psi")
        call HDF5_array1D_reading(file_id,xtime_pellet_particles,"xtime_pellet_particles")
        call HDF5_array1D_reading(file_id,xtime_phys_ablation,"xtime_phys_ablation")
     end if
     call HDF5_real_reading(file_id,pellet_R,"pellet_R")
     call HDF5_real_reading(file_id,pellet_Z,"pellet_Z")
     call HDF5_real_reading(file_id,pellet_particles,"pellet_particles")
  endif

#if (defined WITH_Neutrals) || (defined WITH_Impurities)
  if (index_start >= 1) then
    if (allocated(xtime_radiation)) &
      call tr_deallocate(xtime_radiation,"xtime_radiation",CAT_UNKNOWN)
    call tr_allocate(xtime_radiation,1,index_start+nstep,"xtime_radiation",CAT_UNKNOWN)
    call HDF5_array1D_reading(file_id,xtime_radiation,"xtime_radiation")
    if (allocated(xtime_rad_power)) &
      call tr_deallocate(xtime_rad_power,"xtime_rad_power",CAT_UNKNOWN)
    call tr_allocate(xtime_rad_power,1,index_start+nstep,"xtime_rad_power",CAT_UNKNOWN)
    call HDF5_array1D_reading(file_id,xtime_rad_power,"xtime_rad_power")
    if (allocated(xtime_rad_cooling_power)) &
    call tr_deallocate(xtime_rad_cooling_power,"xtime_rad_cooling_power",CAT_UNKNOWN)
  call tr_allocate(xtime_rad_cooling_power,1,index_start+nstep,"xtime_rad_cooling_power",CAT_UNKNOWN)
  call HDF5_array1D_reading(file_id,xtime_rad_cooling_power,"xtime_rad_cooling_power")
    if (allocated(xtime_E_ion)) &
      call tr_deallocate(xtime_E_ion,"xtime_E_ion",CAT_UNKNOWN)
    call tr_allocate(xtime_E_ion,1,index_start+nstep,"xtime_E_ion",CAT_UNKNOWN)
    call HDF5_array1D_reading(file_id,xtime_E_ion,"xtime_E_ion")
    if (allocated(xtime_E_ion_power)) &
      call tr_deallocate(xtime_E_ion_power,"xtime_E_ion_power",CAT_UNKNOWN)
    call tr_allocate(xtime_E_ion_power,1,index_start+nstep,"xtime_E_ion_power",CAT_UNKNOWN)
    call HDF5_array1D_reading(file_id,xtime_E_ion_power,"xtime_E_ion_power")
    if (allocated(xtime_P_ei)) &
      call tr_deallocate(xtime_P_ei,"xtime_P_ei",CAT_UNKNOWN)
    call tr_allocate(xtime_P_ei,1,index_start+nstep,"xtime_P_ei",CAT_UNKNOWN)
    call HDF5_array1D_reading(file_id,xtime_P_ei,"xtime_P_ei")
  end if
#else
  if (index_start >= 1) then
    if (allocated(xtime_rad_power)) &
      call tr_deallocate(xtime_rad_power,"xtime_rad_power",CAT_UNKNOWN)

    call tr_allocate(xtime_rad_power,1,index_start+nstep, &
                     "xtime_rad_power",CAT_UNKNOWN)
   xtime_rad_power = 0.d0
  endif
#endif

  if (using_spi) then
    if (n_spi_tot >= 1) then

      if (index_start >= 1) then
        if (spi_abl_history_old) then
          ! For the h5 file, check the restart file to consistency
          var_rank = 0
          if(allocated(var_dims)) deallocate(var_dims)
          call HDF5_extract_dataset_rank_shape(file_id,var_rank,var_dims,"xtime_spi_ablation")
          if(var_dims(1) .ne. n_spi_tot) then
            write(*,*) "WARNING! Dimention of xtime_spi_ablation not equal to n_spi_tot, check if the correct spi_abl_history_old flag is set! Exiting!", var_dims(1), n_spi_tot
            stop
          endif
          if(allocated(var_dims)) deallocate(var_dims)
          if (allocated(xtime_spi_ablation_tmp)) &
            call tr_deallocate(xtime_spi_ablation_tmp,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_rate_tmp)) &
            call tr_deallocate(xtime_spi_ablation_rate_tmp,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_rate_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_tmp)) &
            call tr_deallocate(xtime_spi_ablation_bg_tmp,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_rate_tmp)) &
            call tr_deallocate(xtime_spi_ablation_bg_rate_tmp,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_rate_tmp,1,n_spi_tot,1,index_start+nstep,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)

          call HDF5_array2D_reading(file_id,xtime_spi_ablation_tmp,"xtime_spi_ablation")
          call HDF5_array2D_reading(file_id,xtime_spi_ablation_rate_tmp,"xtime_spi_ablation_rate")

          call H5Lexists_f(file_id,"xtime_spi_ablation_bg",flag_exists,err_exists) !Backward compatibility
          if (flag_exists .and. err_exists == 0) then
            call HDF5_array2D_reading(file_id,xtime_spi_ablation_bg_tmp,"xtime_spi_ablation_bg")
            call HDF5_array2D_reading(file_id,xtime_spi_ablation_bg_rate_tmp,"xtime_spi_ablation_bg_rate")
          else
            xtime_spi_ablation_bg_tmp = 0.
            xtime_spi_ablation_bg_rate_tmp = 0.
            write(*,*)"Backward Compatibility: No bg species ablation history information found, assuming none."
          end if

          if (allocated(xtime_spi_ablation)) &
            call tr_deallocate(xtime_spi_ablation,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation,1,n_inj,1,index_start+nstep,"xtime_spi_ablation",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_rate)) &
            call tr_deallocate(xtime_spi_ablation_rate,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg)) &
            call tr_deallocate(xtime_spi_ablation_bg,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_rate)) &
            call tr_deallocate(xtime_spi_ablation_bg_rate,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)

          p_begin = 0
          xtime_spi_ablation = 0.0
          xtime_spi_ablation_rate = 0.0
          xtime_spi_ablation_bg = 0.0
          xtime_spi_ablation_bg_rate = 0.0
          do i_inj = 1, n_inj
            do i_p = 1, n_spi(i_inj)
              xtime_spi_ablation(i_inj,:) = xtime_spi_ablation(i_inj,:) + xtime_spi_ablation_tmp(i_p+p_begin,:)
              xtime_spi_ablation_rate(i_inj,:) = xtime_spi_ablation_rate(i_inj,:) + xtime_spi_ablation_rate_tmp(i_p+p_begin,:)
              xtime_spi_ablation_bg(i_inj,:) = xtime_spi_ablation_bg(i_inj,:) + xtime_spi_ablation_bg_tmp(i_p+p_begin,:)
              xtime_spi_ablation_bg_rate(i_inj,:) = xtime_spi_ablation_bg_rate(i_inj,:) + xtime_spi_ablation_bg_rate_tmp(i_p+p_begin,:)
            end do  
            p_begin = p_begin + n_spi(i_inj)
          end do

          call tr_deallocate(xtime_spi_ablation_tmp,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_deallocate(xtime_spi_ablation_rate_tmp,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_deallocate(xtime_spi_ablation_bg_tmp,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_deallocate(xtime_spi_ablation_bg_rate_tmp,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
        else
          ! For the h5 file, check the restart file to consistency
          var_rank = 0
          if(allocated(var_dims)) deallocate(var_dims)
          call HDF5_extract_dataset_rank_shape(file_id,var_rank,var_dims,"xtime_spi_ablation")
          if(var_dims(1) .ne. n_inj) then
            write(*,*) "WARNING! Dimention of xtime_spi_ablation not equal to n_inj, check if the correct spi_abl_history_old flag is set! Exiting!", var_dims(1), n_inj
            stop
          endif
          if(allocated(var_dims)) deallocate(var_dims)
          if (allocated(xtime_spi_ablation)) &
            call tr_deallocate(xtime_spi_ablation,"xtime_spi_ablation",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation,1,n_inj,1,index_start+nstep,"xtime_spi_ablation",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_rate)) &
            call tr_deallocate(xtime_spi_ablation_rate,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_rate",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg)) &
            call tr_deallocate(xtime_spi_ablation_bg,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg",CAT_UNKNOWN)
          if (allocated(xtime_spi_ablation_bg_rate)) &
            call tr_deallocate(xtime_spi_ablation_bg_rate,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)
          call tr_allocate(xtime_spi_ablation_bg_rate,1,n_inj,1,index_start+nstep,"xtime_spi_ablation_bg_rate",CAT_UNKNOWN)

          call HDF5_array2D_reading(file_id,xtime_spi_ablation,"xtime_spi_ablation")
          call HDF5_array2D_reading(file_id,xtime_spi_ablation_rate,"xtime_spi_ablation_rate")

          call H5Lexists_f(file_id,"xtime_spi_ablation_bg",flag_exists,err_exists) !Backward compatibility
          if (flag_exists .and. err_exists == 0) then
            call HDF5_array2D_reading(file_id,xtime_spi_ablation_bg,"xtime_spi_ablation_bg")
            call HDF5_array2D_reading(file_id,xtime_spi_ablation_bg_rate,"xtime_spi_ablation_bg_rate")
          else
            xtime_spi_ablation_bg = 0.
            xtime_spi_ablation_bg_rate = 0.
            write(*,*)"Backward Compatibility: No bg species ablation history information found, assuming none."
          end if
        endif
      end if

      call H5Lexists_f(file_id,"n_spi_tot",flag_exists,err_exists) !Backward compatibility
      if (flag_exists .and. err_exists == 0) then
        call HDF5_integer_reading(file_id,n_spi_check,"n_spi_tot")
        if (n_spi_check /= n_spi_tot) then
          write(*,*) "Inconsistency in n_spi_tot detected, exiting!"
          stop
        end if
      else if (n_spi_tot == n_spi(1)) then
        write(*,*)"Backward Compatibility: No n_spi_tot information found, assuming consistent."
      else
        write(*,*)"Backward Compatibility: No n_spi_tot information found, but n_spi_tot is not equal to n_spi(1)."
        stop
      end if

      call H5Lexists_f(file_id,"n_inj",flag_exists,err_exists) !Backward compatibility
      if (flag_exists .and. err_exists == 0) then
        call HDF5_integer_reading(file_id,n_inj_check,"n_inj")
        if (n_inj_check /= n_inj) then
          write(*,*) "Inconsistency in n_inj detected, exiting!"
          stop
        end if
      else if (n_inj == 1) then
        write(*,*)"Backward Compatibility: No n_inj information found, assuming consistent."
      else 
        write(*,*)"Backward Compatibility: No n_inj information found, but n_inj larger than 1, aborting."
        stop
      end if

      allocate (spi_R_arr(n_spi_tot))
      allocate (spi_Z_arr(n_spi_tot))
      allocate (spi_phi_arr(n_spi_tot))
      allocate (spi_phi_init_arr(n_spi_tot))
      allocate (spi_Vel_R_arr(n_spi_tot))
      allocate (spi_Vel_Z_arr(n_spi_tot))
      allocate (spi_Vel_RxZ_arr(n_spi_tot))
      allocate (spi_radius_arr(n_spi_tot))
      allocate (spi_abl_arr(n_spi_tot))
      allocate (spi_species_arr(n_spi_tot))
      allocate (spi_vol_arr(n_spi_tot))
      allocate (spi_psi_arr(n_spi_tot))
      allocate (spi_grad_psi_arr(n_spi_tot))
      allocate (spi_vol_arr_drift(n_spi_tot))
      allocate (spi_psi_arr_drift(n_spi_tot))
      allocate (spi_grad_psi_arr_drift(n_spi_tot))
      allocate (plasmoid_in_domain_arr(n_spi_tot))

      call HDF5_array1D_reading(file_id,spi_R_arr,"spi_R_arr")
      call HDF5_array1D_reading(file_id,spi_Z_arr,"spi_Z_arr")
      call HDF5_array1D_reading(file_id,spi_phi_arr,"spi_phi_arr")

      call H5Lexists_f(file_id,"spi_phi_init_arr",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_phi_init_arr,"spi_phi_init_arr")
      else
        n_spi_begin = 1
        do i_inj = 1, n_inj
          if(n_spi(i_inj)>0) spi_phi_init_arr(n_spi_begin:(n_spi_begin+n_spi(i_inj)-1)) = ns_phi(i_inj)
          n_spi_begin = n_spi_begin + n_spi(i_inj)
        end do
        write(*,*)"Backward Compatibility: No spi_phi_init location found, assuming to be ns_phi."
      end if

      call HDF5_array1D_reading(file_id,spi_Vel_R_arr,"spi_Vel_R_arr")
      call HDF5_array1D_reading(file_id,spi_Vel_Z_arr,"spi_Vel_Z_arr")
      call HDF5_array1D_reading(file_id,spi_Vel_RxZ_arr,"spi_Vel_RxZ_arr")
      call HDF5_array1D_reading(file_id,spi_radius_arr,"spi_radius_arr")
      call HDF5_array1D_reading(file_id,spi_abl_arr,"spi_abl_arr")

      call H5Lexists_f(file_id,"spi_species_arr",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call H5Dopen_f(file_id,"spi_species_arr",dataset,dterr)
        call H5Dget_type_f(dataset,datatype,dterr)
        call H5Tequal_f(datatype,H5T_NATIVE_INTEGER,type_match,dterr)
        call H5Tclose_f(datatype,dterr)
        call H5Dclose_f(dataset,dterr)
        if (type_match .and. dterr == 0) then
          write(*,*) "Backward Compatibility: Converting integer spi_species into double precision"
          allocate (spi_species_arr_old(n_spi_tot))
          call HDF5_array1D_reading_int(file_id,spi_species_arr_old,"spi_species_arr")
          spi_species_arr = REAL(spi_species_arr_old,8)
        else if (dterr == 0) then
          call HDF5_array1D_reading(file_id,spi_species_arr,"spi_species_arr")
        else
          write(*,*) "Error while trying to determine spi_species type, exiting!"
          stop
        end if
      else
#ifdef WITH_Impurities
        spi_species_arr = 1.0
        write(*,*)"Backward Compatibility: No species information found, assuming full impurity."
#endif
#ifdef WITH_Neutrals
        spi_species_arr = 0.0
        write(*,*)"Backward Compatibility: No species information found, assuming pure deuterium."
#endif
      end if

      call H5Lexists_f(file_id,"spi_vol_arr",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_vol_arr,"spi_vol_arr")
      else
        spi_vol_arr = 0.0
        write(*,*)"Backward Compatibility: No spi_vol found, assuming to be 0."
      end if

      call H5Lexists_f(file_id,"spi_psi_arr",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_psi_arr,"spi_psi_arr")
      else
        spi_psi_arr = 0.0
        write(*,*)"Backward Compatibility: No spi_psi found, assuming to be 0."
      end if

      call H5Lexists_f(file_id,"spi_grad_psi_arr",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_grad_psi_arr,"spi_grad_psi_arr")
      else
        spi_grad_psi_arr = 0.0
        write(*,*)"Backward Compatibility: No spi_grad_psi found, assuming to be 0."
      end if

      call H5Lexists_f(file_id,"spi_vol_arr_drift",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_vol_arr_drift,"spi_vol_arr_drift")
      else
        spi_vol_arr_drift = 0.0
        write(*,*)"Backward Compatibility: No spi_vol_drift found, assuming to be 0."
      end if

      call H5Lexists_f(file_id,"spi_psi_arr_drift",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_psi_arr_drift,"spi_psi_arr_drift")
      else
        spi_psi_arr_drift = 0.0
        write(*,*)"Backward Compatibility: No spi_psi_drift found, assuming to be 0."
      end if

      call H5Lexists_f(file_id,"spi_grad_psi_arr_drift",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading(file_id,spi_grad_psi_arr_drift,"spi_grad_psi_arr_drift")
      else
        spi_grad_psi_arr_drift = 0.0
        write(*,*)"Backward Compatibility: No spi_grad_psi_drift found, assuming to be 0."
      end if

      call H5Lexists_f(file_id,"plasmoid_in_domain_arr",flag_exists,err_exists)
      if (flag_exists .and. err_exists == 0) then
        call HDF5_array1D_reading_int(file_id,plasmoid_in_domain_arr,"plasmoid_in_domain_arr")
      else
        plasmoid_in_domain_arr = 0
        write(*,*)"Backward Compatibility: No plasmoid_in_domain found, assuming to be 0 (not in domain)."
      end if 

      do i=1, n_spi_tot
        pellets(i)%spi_R       = spi_R_arr(i)
        pellets(i)%spi_Z       = spi_Z_arr(i)
        pellets(i)%spi_phi     = spi_phi_arr(i)
        pellets(i)%spi_phi_init= spi_phi_init_arr(i)
        pellets(i)%spi_Vel_R   = spi_Vel_R_arr(i)
        pellets(i)%spi_Vel_Z   = spi_Vel_Z_arr(i)
        pellets(i)%spi_Vel_RxZ = spi_Vel_RxZ_arr(i)
        pellets(i)%spi_radius  = spi_radius_arr(i)
        pellets(i)%spi_abl     = spi_abl_arr(i)
        pellets(i)%spi_species = spi_species_arr(i)
        pellets(i)%spi_vol     = spi_vol_arr(i)
        pellets(i)%spi_psi     = spi_psi_arr(i)
        pellets(i)%spi_grad_psi= spi_grad_psi_arr(i)
        pellets(i)%spi_vol_drift     = spi_vol_arr_drift(i)
        pellets(i)%spi_psi_drift     = spi_psi_arr_drift(i)
        pellets(i)%spi_grad_psi_drift= spi_grad_psi_arr_drift(i)
        pellets(i)%plasmoid_in_domain= plasmoid_in_domain_arr(i)

        write(*,'(A,I5,6ES10.2)') ' *** SHATTERED PELLET PARAMETERS : ',i, pellets(i)%spi_R, pellets(i)%spi_Z, &
                        pellets(i)%spi_phi, pellets(i)%spi_Vel_R, pellets(i)%spi_Vel_Z, pellets(i)%spi_radius
      end do

      deallocate (spi_R_arr)
      deallocate (spi_Z_arr)
      deallocate (spi_phi_arr)
      deallocate (spi_phi_init_arr)
      deallocate (spi_Vel_R_arr)
      deallocate (spi_Vel_Z_arr)
      deallocate (spi_Vel_RxZ_arr)
      deallocate (spi_radius_arr)
      deallocate (spi_abl_arr)
      deallocate (spi_species_arr)
      if (allocated(spi_species_arr_old)) deallocate (spi_species_arr_old)
      deallocate (spi_vol_arr)
      deallocate (spi_psi_arr)
      deallocate (spi_grad_psi_arr)
      deallocate (spi_vol_arr_drift)
      deallocate (spi_psi_arr_drift)
      deallocate (spi_grad_psi_arr_drift)
      deallocate (plasmoid_in_domain_arr)

      if (spi_tor_rot) then
        call HDF5_real_reading(file_id,ns_phi_rotate,"ns_phi_rotate")
      end if


    end if
  end if

  ! Status of the axis treatment
  call HDF5_char_reading(file_id,t_treat_axis,"treat_axis")
  if (trim(t_treat_axis) .eq. 'T') then
    treat_axis = .true.
  else
    treat_axis = .false.
  endif
  
  call HDF5_close(file_id)
 
  write(*,*) '************* restart ******************'
  write(*,'(A19,i6,f14.6,A)') ' *  restart time : ',index_start,t_start,' *'
  write(*,*) '****************************************'
  
  do i=2,index_start
    if ( (energies(n_tor,1,i).ne.0.) .and. (energies(n_tor,1,i-1).ne.0.)) then
      Growth_mag  = 0.5d0*log(abs(energies(n_tor,1,i)/energies(n_tor,1,i-1))) &
            / (xtime(i)-xtime(i-1))
    else
      Growth_mag  = 0.
    endif
    if ( (energies(n_tor,2,i).ne.0.) .and. (energies(n_tor,2,i-1).ne.0.)) then
      Growth_kin  = 0.5d0*log(abs(energies(n_tor,2,i)/energies(n_tor,2,i-1))) &
            / (xtime(i)-xtime(i-1))
    else
      Growth_kin  = 0.
    endif

    ! write(*,'(i7,f10.3,200e14.6)') i,xtime(i),energies(1:n_tor,:,i),growth_mag,growth_kin
    ! write(*,'(i7,f10.3,200e14.6)') i,xtime(i),energies(1:n_tor,:,i)
  enddo
 
  ! --- initialise new harmonics (only density and temperature, to be improved)
  n_new_modes = sum(new_mode(1:n_tor))
  if ( (n_var /= n_eq_var) .and. (n_new_modes .gt. 0) ) then
    write(*,*) 'Warning:', n_new_modes, ' new field-import modes remain zero'
  endif
  if ( (.not. no_pert) .and. (n_var == n_eq_var) .and. (n_new_modes .gt. 0) ) then
    write(*,*), 'Warning:', n_new_modes, ' new modes initialized to noise level' 
    ! --- Using an already computed mode
    if ( (import_perturbation) .and. (n_tor .gt. 1) ) then
      write(*,*) 'ERROR: Importing perturbation from jorek_perturbation.rst file...'
      write(*,*) 'ERROR: Not yet implemeted!'
      stop
    ! --- Using just noise
    else
      amplitude = 1.d-10
      do i=1,node_list%n_nodes
        do m=2,n_tor
          if ( new_mode(m) .eq. 1 ) then
          node_list%node(i)%values(m,:,:) = 0.d0
          if (with_rho) then
            node_list%node(i)%values(m,:,var_rho)   = amplitude * node_list%node(i)%values(1,:,var_rho)
          endif
#ifdef WITH_TiTe
          node_list%node(i)%values(m,:,var_Ti)   = amplitude * node_list%node(i)%values(1,:,var_Ti)
          node_list%node(i)%values(m,:,var_Te)   = amplitude * node_list%node(i)%values(1,:,var_Te)
#else
          node_list%node(i)%values(m,:,var_T)    = amplitude * node_list%node(i)%values(1,:,var_T)
#endif
#ifdef fullmhd
          node_list%node(i)%values(m,:,var_AR)= amplitude * node_list%node(i)%values(1,:,var_AR)
          node_list%node(i)%values(m,:,var_AZ)= amplitude * node_list%node(i)%values(1,:,var_AZ)
          node_list%node(i)%values(m,:,var_A3)= amplitude * node_list%node(i)%values(1,:,var_A3)
#endif
          end if
        end do
      end do
    endif
  end if

  !call add_pellet(node_list,element_list,25.d0,0.06d0,0.03d0,3.78d0,0.14d0)
  
  ! -> Deallocate temporary arrays 
  call tr_deallocate(mode_tmp,"mode_tmp",CAT_UNKNOWN)
  call tr_deallocate(new_mode,"new_mode",CAT_UNKNOWN)
  
  call tr_deallocate(t_x,"t_x",CAT_UNKNOWN)
  call tr_deallocate(t_values,"t_values",CAT_UNKNOWN)
  call tr_deallocate(t_deltas,"t_deltas",CAT_UNKNOWN)
  if(aux_values_read) then
    call tr_deallocate(t_aux_values,"t_aux_values",CAT_UNKNOWN)
  endif

#if STELLARATOR_MODEL
  call tr_deallocate(t_pressure,"t_pressure",CAT_UNKNOWN)
  call tr_deallocate(t_r_tor_eq,"t_r_tor_eq",CAT_UNKNOWN)
  call tr_deallocate(t_j_field,"t_j_field",CAT_UNKNOWN)
  call tr_deallocate(t_b_field,"t_b_field",CAT_UNKNOWN)
  call tr_deallocate(t_b_vac_field,"t_b_vac_field",CAT_UNKNOWN)
  call tr_deallocate(t_chi_correction,"t_chi_correction",CAT_UNKNOWN)
  call tr_deallocate(t_j_source,"t_j_source",CAT_UNKNOWN)
#endif

  call tr_deallocate(t_energies,"t_energies",CAT_UNKNOWN)

#ifdef JECCD                   
  call tr_deallocate(t_energies2,"t_energies2",CAT_UNKNOWN)
  call tr_deallocate(t_energies3,"t_energies3",CAT_UNKNOWN)
#ifdef JEC2DIAG
  call tr_deallocate(t_energies4,"t_energies4",CAT_UNKNOWN)
#endif
#endif
 
#ifdef fullmhd
  call tr_deallocate(t_psi_eq,"t_psi_eq",CAT_UNKNOWN)
  call tr_deallocate(t_Fprof_eq,"t_Fprof",CAT_UNKNOWN) 
#elif altcs
  call tr_deallocate(t_psi_eq,"t_psi_eq",CAT_UNKNOWN)
#endif
 
  call tr_deallocate(t_index,"index",CAT_UNKNOWN)
  call tr_deallocate(t_boundary,"boundary",CAT_UNKNOWN)
  call tr_deallocate(t_axis_node,"axis_node",CAT_UNKNOWN)
  call tr_deallocate(t_axis_dof,"axis_dof",CAT_UNKNOWN)
  call tr_deallocate(t_parents,"parents",CAT_UNKNOWN)
  call tr_deallocate(t_parent_elem,"parent_elem",CAT_UNKNOWN)
  call tr_deallocate(t_ref_lambda,"ref_lambda",CAT_UNKNOWN)
  call tr_deallocate(t_ref_mu,"ref_mu",CAT_UNKNOWN)
  call tr_deallocate(t_constrained,"constrained",CAT_UNKNOWN)
 
  call tr_deallocate(t_vertex,"t_vertex",CAT_UNKNOWN)
  call tr_deallocate(t_neighbours,"t_neighbours",CAT_UNKNOWN)
  call tr_deallocate(t_size,"t_size",CAT_UNKNOWN)
  call tr_deallocate(t_father,"t_father",CAT_UNKNOWN)
  call tr_deallocate(t_n_sons,"t_n_sons",CAT_UNKNOWN)
  call tr_deallocate(t_n_gen,"t_n_gen",CAT_UNKNOWN)
  call tr_deallocate(t_sons,"t_sons",CAT_UNKNOWN)
  call tr_deallocate(t_contain_node,"t_contain_node",CAT_UNKNOWN)
  call tr_deallocate(t_nref,"t_nref",CAT_UNKNOWN)

#else
  write (6,*) " ERROR: trying to import with hdf5 but USE_HDF5 was not set at compile-time"
#endif
  call populate_element_rtree(node_list, element_list, use_3D_rtree)

  equil_initialized = .true.
  write(*,*) ' restart complete '


  

  return
end subroutine import_hdf5_restart


! Import an HDF5 restart file (aux_node_list) - used only for some diagnostics purpose
! Here we only import the information of node_list, except element_list
subroutine import_hdf5_restart_aux(aux_node_list, filename, format_rst, error)

#include "version.h"
  use tr_module
  use data_structure
  use phys_module
#ifdef USE_HDF5
  use hdf5
  use hdf5_io_module
  use mod_parameters
#endif

  implicit none

  ! --- Routine parameters
  type(type_node_list),target,intent(inout) :: aux_node_list
  character(len=*),           intent(in)    :: filename
  integer,                    intent(in)    :: format_rst  ! format of restart file
  integer,                    intent(out)   :: error

  ! --- Local variables
  integer              :: i, j, m, k, n_tor_tmp, n_coord_tor_tmp, jorek_model_tmp, n_var_tmp, n_order_tmp, n_period_tmp, n_dim_tmp
  integer              :: n_vertex_max_tmp, n_nodes_max_tmp, n_elements_max_tmp,n_boundary_max_tmp
  integer              :: n_pieces_max_tmp, n_degrees_tmp, nref_max_tmp, n_ref_list_tmp, n_new_modes
  integer, allocatable :: mode_tmp(:), new_mode(:)
  character*50         :: version_control, version_control_tmp
  logical              :: kept, modes_changed

#ifdef USE_HDF5
  integer(HID_T)     :: file_id

  ! type_node, node_list%n_nodes
  real(RKIND), allocatable :: t_x(:,:,:,:)        ! n_coord_tor, n_order+1, n_dim
  real(RKIND), allocatable :: t_values(:,:,:,:)   !       n_tor, n_order+1, n_fields

#endif
  error = 0
#ifdef USE_HDF5

  ! ->  Reading HDF5 file
  write(*,*) 'Importing HDF5 restart file "', trim(filename), '".'

  ! -> Open HDF5 file
  call HDF5_open(trim(filename),file_id,error)
  if ( error /= 0 ) then
    write(*,*) '...failed!'
    return
  end if

  call HDF5_char_reading(file_id,version_control_tmp, "RCS_version")
  version_control = trim(adjustl(RCS_VERSION))

  call HDF5_integer_reading(file_id,jorek_model_tmp,"jorek_model")
  call HDF5_integer_reading(file_id,n_var_tmp,"n_var")
  if ( n_var /= n_var_tmp ) then
!    write(*,*) 'WARNING: The number of variables in the restart file and the compiled JOREK binary does not agree.'
!    write(*,*) 'n_var in binary : ', n_var
!    write(*,*) 'n_var in HDF5   : ', n_var_tmp
!    write(*,*) ' --> But we are with particle projection HDF5, therefore we proceed with the n_var in the binary '
    n_var_tmp = n_var
  end if
  call HDF5_integer_reading(file_id,n_dim_tmp,"n_dim")
  call HDF5_integer_reading(file_id,n_order_tmp,"n_order")
  call HDF5_integer_reading(file_id,n_tor_tmp, "n_tor")
  call HDF5_integer_reading(file_id,n_coord_tor_tmp, "n_coord_tor")
  call HDF5_integer_reading(file_id,n_period_tmp, "n_period")
  call HDF5_integer_reading(file_id,n_vertex_max_tmp, "n_vertex_max")
  call HDF5_integer_reading(file_id,n_nodes_max_tmp, "n_nodes_max")
  call HDF5_integer_reading(file_id,n_elements_max_tmp, "n_elements_max")

  if (allocated(mode_tmp))   call tr_deallocate(mode_tmp,"mode_tmp",CAT_UNKNOWN)
  allocate(mode_tmp(n_tor_tmp))
  mode_tmp = -1 ! unset

  if (format_rst == 1) then
    call HDF5_array1D_reading_int(file_id,mode_tmp,"mode_tmp")
    write(*,*) " import_restart, HDF5 file : n_var     = ",mode_tmp
    write(*,*) ' NEW format (1) : ',mode_tmp
  elseif (format_rst == 0) then
    do i=1, n_tor_tmp
       mode_tmp(i) = int(i / 2) * n_period_tmp
    end do
    modes_changed = .false.
    if (n_tor_tmp .ne. n_tor) then
      modes_changed = .true.
    elseif (sum(abs(mode_tmp-mode)) .gt. 0) then
      modes_changed = .true.
    end if

    write(*,*) ' OLD format (0) : '
    write(*,'(A,999i4)') ' previous modenumbers : ',mode_tmp
    write(*,'(A,999i4)') ' new mode numbers     : ',mode
    do i = 1, n_tor_tmp, 2
      kept = .false.
      do j = 1, n_tor, 2
        if ( mode_tmp(i) == mode(j) ) kept = .true.
      end do
      if ( .not. kept ) write (*,'(1x,a,i5,a)') 'Warning: The mode n=', mode_tmp(i), ' is being dropped!'
    end do
  elseif ( format_rst > 2 ) then
    write(*,'(A,i3)') ' restart file format not supported : ',format_rst
    stop
  endif

  if (n_tor_tmp .gt. n_tor) write(*,'(3(a,i5))') &
       ' Warning: Reducing number of harmonics from', n_tor_tmp, ' to', n_tor, '!'
  if (n_tor_tmp .lt. n_tor) write(*,'(3(a,i5))') &
       ' Warning: Increasing number of harmonics from', n_tor_tmp, ' to', n_tor, '!'
  if (n_period_tmp .ne. n_period) write(*,'(3(a,i5))') &
       ' Warning: n_period has changed from', n_period_tmp, ' to', n_period
  if (n_coord_tor_tmp .ne. n_coord_tor) then
    write(*,'(3(a,i5))') "Error: The number of toroidal harmonics in the grid representation has changed from ", &
                         n_coord_tor_tmp, " to ", n_coord_tor, "!"
    stop
  endif

  call HDF5_integer_reading(file_id,aux_node_list%n_nodes,"n_nodes")
  call HDF5_integer_reading(file_id,aux_node_list%n_dof,"n_dof")
  call init_node_list(aux_node_list, aux_node_list%n_nodes, aux_node_list%n_dof, n_aux_var)

  call tr_allocate(t_x, 1,aux_node_list%n_nodes,1,n_coord_tor_tmp,1,n_order+1,1,n_dim_tmp, "aux_node_list%x",     CAT_UNKNOWN)
  call tr_allocate(t_values,1,aux_node_list%n_nodes,1, n_tor_tmp,1,n_order+1,1,n_var_tmp, "aux_node_list%values",CAT_UNKNOWN)

  call HDF5_real_reading(file_id,t_start,'t_now')

  call HDF5_array4D_reading(file_id,t_x, 'x')
  call HDF5_array4D_reading(file_id,t_values,   'values')

  ! --- Detect new modes that need to be initialized to noise level
  if (allocated(new_mode))   call tr_deallocate(new_mode,"new_mode",CAT_UNKNOWN)
  allocate(new_mode(n_tor))
  new_mode(:)=1

  do m=1,n_tor_tmp,2
    do k=1, n_tor,2
      if (mode_tmp(m) .eq. mode(k)) then
        if ((m .eq. 1) .and. (k.eq.1)) then
          new_mode(k)=0
        else
          new_mode(k-1)=0
          new_mode(k)=0
        end if
      end if
    end do
  end do
  if (any(new_mode .ne. 0)) write(*,'(a,999i4)') ' need initialization  : ', new_mode

  do i=1,aux_node_list%n_nodes
    aux_node_list%node(i)%x = t_x(i,:,:,:)

    aux_node_list%node(i)%values = 0.d0
    aux_node_list%node(i)%deltas = 0.d0

    do m=1,n_tor_tmp,2
      do k=1, n_tor,2
        if (mode_tmp(m) .eq. mode(k)) then
          if ((m .eq. 1) .and. (k.eq.1)) then
            aux_node_list%node(i)%values(k,:,1:n_var_tmp)   = t_values(i,m,:,1:n_var_tmp)
          else
            aux_node_list%node(i)%values(k-1,:,1:n_var_tmp) = t_values(i,m-1,:,1:n_var_tmp)
            aux_node_list%node(i)%values(k,:,1:n_var_tmp)   = t_values(i,m,:,1:n_var_tmp)
          end if
        end if
      end do
    end do
  end do

  call HDF5_close(file_id)

  write(*,*) '********** read aux_node_list **********'
  write(*,'(A19,f14.6,A)') ' * aux node time : ',t_start,' *'
  write(*,*) '****************************************'

  ! -> Deallocate temporary arrays 
  call tr_deallocate(t_x,"t_x",CAT_UNKNOWN)
  call tr_deallocate(t_values,"t_values",CAT_UNKNOWN)

#else
  write (6,*) " ERROR: trying to import with hdf5 but USE_HDF5 was not set at compile-time"
#endif
  return
end subroutine import_hdf5_restart_aux






!< Checks if a restart file exists in the current directory
!< Returns -1 if not found, and the digit format index if found (1 for 6 digits), (2 for 5 digits)
integer function restart_file_exists(i_step)

  use phys_module, only : rst_hdf5

  implicit none

  integer, intent(in) :: i_step
  integer             :: i_fmt
  character(len=64)   :: file_name, extension
  logical             :: file_exists

  restart_file_exists = -1

  ! Determine the file extension
  extension = '.rst'
  if (rst_hdf5 .ne. 0) extension = '.h5'

  ! Check each possible format
  do i_fmt = 1, size(rst_file_ind_fmt)
    write(file_name, rst_file_ind_fmt(i_fmt)) 'jorek', i_step
    inquire(file=trim(file_name) // extension, exist=file_exists)

    if (file_exists) then
      restart_file_exists = i_fmt
      return
    end if
  end do

end function restart_file_exists


end module mod_import_restart
