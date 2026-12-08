!*******************************************************************************
!* Module: mod_boundary_ndotB                                                  *
!*                                                                             *
!* Store and retrieve n.B/|B| values per boundary node for stellarator SBC.    *
!* Uses MPI_Allreduce to share values across all ranks.                        *
!* Supports toroidal variation: stores n.B per (node, plane), then computes   *
!* the (nonlinear) v_par target in physical space and Fourier-decomposes      *
!* -- the target cannot be obtained by transforming n.B's own Fourier         *
!* coefficients, since tanh(.) does not commute with the DFT.                 *
!*******************************************************************************

module mod_boundary_ndotB

  implicit none
  private
  
  public :: init_boundary_ndotB
  public :: accumulate_ndotB_at_node_plane
  public :: finalize_boundary_ndotB
  public :: get_vpar_target_for_column
  public :: get_vpar_target_dT_for_column
  public :: check_sbc_settings
  
  ! Per-node-plane storage (physical space, toroidal variation)
  real*8, allocatable, save :: ndotB_per_node_plane(:,:)        ! (n_nodes, n_plane)
  real*8, allocatable, save :: ndotB_count_per_node_plane(:,:)  ! (n_nodes, n_plane)
  real*8, allocatable, save :: Bmag_per_node_plane(:,:)         ! (n_nodes, n_plane), |B| for vpar = v/|B|
  
  ! Fourier coefficients of vpar_target (tanh smoothing applied in physical space first) and its T-derivative
  real*8, allocatable, save :: vpar_target_fourier_cos(:,:)     ! (n_nodes, n_tor)
  real*8, allocatable, save :: vpar_target_fourier_sin(:,:)     ! (n_nodes, n_tor)
  real*8, allocatable, save :: vpar_target_dT_fourier_cos(:,:)
  real*8, allocatable, save :: vpar_target_dT_fourier_sin(:,:)

contains

subroutine init_boundary_ndotB(n_nodes, n_plane_in, n_tor_in)
  implicit none
  integer, intent(in) :: n_nodes, n_plane_in, n_tor_in
  
  if (allocated(ndotB_per_node_plane))       deallocate(ndotB_per_node_plane)
  if (allocated(ndotB_count_per_node_plane)) deallocate(ndotB_count_per_node_plane)
  if (allocated(Bmag_per_node_plane))        deallocate(Bmag_per_node_plane)
  if (allocated(vpar_target_fourier_cos))    deallocate(vpar_target_fourier_cos)
  if (allocated(vpar_target_fourier_sin))    deallocate(vpar_target_fourier_sin)
  if (allocated(vpar_target_dT_fourier_cos)) deallocate(vpar_target_dT_fourier_cos)
  if (allocated(vpar_target_dT_fourier_sin)) deallocate(vpar_target_dT_fourier_sin)
  
  allocate(ndotB_per_node_plane(n_nodes, n_plane_in));       ndotB_per_node_plane       = 0.d0
  allocate(ndotB_count_per_node_plane(n_nodes, n_plane_in)); ndotB_count_per_node_plane = 0.d0
  allocate(Bmag_per_node_plane(n_nodes, n_plane_in));        Bmag_per_node_plane        = 0.d0
  allocate(vpar_target_fourier_cos(n_nodes, n_tor_in));      vpar_target_fourier_cos    = 0.d0
  allocate(vpar_target_fourier_sin(n_nodes, n_tor_in));      vpar_target_fourier_sin    = 0.d0
  allocate(vpar_target_dT_fourier_cos(n_nodes, n_tor_in));   vpar_target_dT_fourier_cos = 0.d0
  allocate(vpar_target_dT_fourier_sin(n_nodes, n_tor_in));   vpar_target_dT_fourier_sin = 0.d0
  
end subroutine init_boundary_ndotB


subroutine accumulate_ndotB_at_node_plane(inode, mp, ndotB_value, Bmag_value)
  !---------------------------------------------------------------------------
  ! Accumulate ndotB at a specific node and toroidal plane. Called once per
  ! boundary element and plane with the element's H1*wgauss-projected nodal
  ! value (see mod_boundary_matrix_open.f90); summed here and averaged over
  ! the elements sharing the node in finalize().
  !---------------------------------------------------------------------------
  implicit none
  integer, intent(in) :: inode, mp
  real*8, intent(in) :: ndotB_value, Bmag_value
  
  if (.not. allocated(ndotB_per_node_plane)) return
  if (inode < 1 .or. inode > ubound(ndotB_per_node_plane,1)) return
  if (mp    < 1 .or. mp    > ubound(ndotB_per_node_plane,2)) return
  
  ndotB_per_node_plane(inode, mp)       = ndotB_per_node_plane(inode, mp)       + ndotB_value
  ndotB_count_per_node_plane(inode, mp) = ndotB_count_per_node_plane(inode, mp) + 1.d0
  Bmag_per_node_plane(inode, mp)        = Bmag_per_node_plane(inode, mp)        + Bmag_value
  
end subroutine accumulate_ndotB_at_node_plane

subroutine finalize_boundary_ndotB()
  use mpi
  use nodes_elements
  use mod_parameters, only: n_period
  use corr_neg,       only: corr_neg_temp, dcorr_neg_temp_dT
  use constants, only: PI
  use phys_module,    only: GAMMA, T_min
  use mod_model_settings, only: var_T, var_Vpar
  implicit none
  integer :: i, mp, in, ierr, my_id, n_nodes_loc, n_plane_loc, n_tor_loc, n_with_data
  real*8  :: phi, ndotB_val, cos_n, sin_n
  real*8  :: vpar_target_val, dvpar_target_dT_val, dT_local_dT_DOF, cs, T_local
  real*8  :: ndotB_min, ndotB_max, ndotB_sum
  real*8, allocatable :: ndotB_plane_global(:,:), count_plane_global(:,:), Bmag_plane_global(:,:)
  real*8, allocatable :: cs_pl(:), dcs_pl(:)            ! per-plane sound speed and d(cs)/d(T_0 dof)
  real*8  :: T_pl
  real*8  :: Bmag_val
  real*8  :: cs_min, cs_max, Tw_min, Tw_max
  logical, save :: cs_printed = .false.
  logical, save :: diag_printed = .false.
  logical, save :: dumped = .false.
  
  if (.not. allocated(ndotB_per_node_plane)) return

  n_nodes_loc = ubound(ndotB_per_node_plane,1)
  n_plane_loc = ubound(ndotB_per_node_plane,2)
  n_tor_loc   = ubound(vpar_target_fourier_cos,2)
  
  call MPI_Comm_rank(MPI_COMM_WORLD, my_id, ierr)

  allocate(ndotB_plane_global(n_nodes_loc, n_plane_loc))
  allocate(count_plane_global(n_nodes_loc, n_plane_loc))
  allocate(Bmag_plane_global(n_nodes_loc, n_plane_loc))
  allocate(cs_pl(n_plane_loc), dcs_pl(n_plane_loc))

  call MPI_Allreduce(ndotB_per_node_plane, ndotB_plane_global, n_nodes_loc*n_plane_loc, &
                      MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  call MPI_Allreduce(ndotB_count_per_node_plane, count_plane_global, n_nodes_loc*n_plane_loc, &
                      MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  call MPI_Allreduce(Bmag_per_node_plane, Bmag_plane_global, n_nodes_loc*n_plane_loc, &
                      MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)

  vpar_target_fourier_cos    = 0.d0
  vpar_target_fourier_sin    = 0.d0
  vpar_target_dT_fourier_cos = 0.d0
  vpar_target_dT_fourier_sin = 0.d0

  n_with_data = 0
  ndotB_sum   = 0.d0
  ndotB_min   =  1.d10
  ndotB_max   = -1.d10

  cs_min = huge(1.d0); cs_max = -huge(1.d0); Tw_min = huge(1.d0); Tw_max = -huge(1.d0) ! diagnostics

  do i = 1, n_nodes_loc

    ! Average the raw accumulation into physical-space n.B per plane,
    ! tracking global min/max/avg for the diagnostic print below.
    do mp = 1, n_plane_loc
      if (count_plane_global(i,mp) > 0.5d0) then
        ndotB_per_node_plane(i,mp) = ndotB_plane_global(i,mp) / count_plane_global(i,mp)
        Bmag_per_node_plane(i,mp)  = Bmag_plane_global(i,mp)  / count_plane_global(i,mp)
        n_with_data = n_with_data + 1
        ndotB_sum   = ndotB_sum + ndotB_per_node_plane(i,mp)
        ndotB_min   = min(ndotB_min, ndotB_per_node_plane(i,mp))
        ndotB_max   = max(ndotB_max, ndotB_per_node_plane(i,mp))
      else
        ndotB_per_node_plane(i,mp) = 0.d0
        Bmag_per_node_plane(i,mp)  = 1.d0      ! no data: target is 0 anyway (tanh(0)); avoids 0/0
      endif
    enddo

    ! Local sound speed: always from the node's own T DOF, floor-corrected
    ! near zero. 2T not yet implemented, use floor value as placeholder
    if (var_T .gt. 0) then
      T_local         = corr_neg_temp(node_list%node(i)%values(1,1,var_T))
      dT_local_dT_DOF = dcorr_neg_temp_dT(node_list%node(i)%values(1,1,var_T))
    else
      T_local         = T_min                 ! 2T placeholder: check_sbc_settings aborts for sheath BC + with_TiTe
      dT_local_dT_DOF = 0.d0
    endif

    ! Node-average sound speed (diagnostic print and 2T placeholder only)
    cs = sqrt(GAMMA * max(T_local, T_min))

    ! sound speed from local temperature
    do mp = 1, n_plane_loc
      if (var_T .gt. 0) then
        phi  = 2.d0*PI*dble(mp-1)/dble(n_plane_loc*n_period)
        T_pl = node_list%node(i)%values(1,1,var_T)
        do in = 2, n_tor_loc
          if (mod(in,2) == 0) then
            T_pl = T_pl + node_list%node(i)%values(in,1,var_T)*cos(dble(in/2)*dble(n_period)*phi)
          else
            T_pl = T_pl + node_list%node(i)%values(in,1,var_T)*sin(dble(in/2)*dble(n_period)*phi)   ! fluid basis +sin
          endif
        enddo
        ! c_s = sqrt(GAMMA*max(T, T_min)) as in the model-600 Mach-1 BC; the derivative is zero where the floor is active
        cs_pl(mp)  = sqrt(GAMMA*max(corr_neg_temp(T_pl), T_min))
        if (corr_neg_temp(T_pl) > T_min) then
          dcs_pl(mp) = GAMMA/(2.d0*cs_pl(mp)) * dcorr_neg_temp_dT(T_pl)
        else
          dcs_pl(mp) = 0.d0
        endif
        if (count_plane_global(i,mp) > 0.5d0) then        ! wall nodes only
          Tw_min = min(Tw_min, T_pl);      Tw_max = max(Tw_max, T_pl)
          cs_min = min(cs_min, cs_pl(mp)); cs_max = max(cs_max, cs_pl(mp))
        endif
      else                                                 ! 2T placeholder, here too
        cs_pl(mp)  = cs
        dcs_pl(mp) = 0.d0
      endif
    enddo

    do in = 1, n_tor_loc
      do mp = 1, n_plane_loc
        phi       = 2.d0 * PI * dble(mp-1) / dble(n_plane_loc * n_period)
        ndotB_val = ndotB_per_node_plane(i, mp)
        Bmag_val  = Bmag_per_node_plane(i, mp)
        
        ! Compute vpar_target in physical space: v_par = cs * f(b.n), f = smoothed sign (sbc_factor); v = vpar*B, local T
        vpar_target_val     = cs_pl(mp)  * sbc_factor(ndotB_val) / Bmag_val

        ! T derivative with chain rule
        dvpar_target_dT_val = dcs_pl(mp) * sbc_factor(ndotB_val) / Bmag_val     ! d/d(T_0 dof): dT_pl/dT_0 = 1
        
        ! Fourier coefficient for mode (in-1) [0-indexed internally]
        ! in=1 is n=0 mode (constant), in=2 is n=1 mode, etc.
        cos_n = cos(dble(in-1) * dble(n_period) * phi)
        sin_n = sin(dble(in-1) * dble(n_period) * phi)
        
        ! Fourier transform of vpar_target (for BC application - nonlinear!) and derivative
        vpar_target_fourier_cos(i,in)    = vpar_target_fourier_cos(i,in)    + vpar_target_val    * cos_n
        vpar_target_fourier_sin(i,in)    = vpar_target_fourier_sin(i,in)    + vpar_target_val    * sin_n
        vpar_target_dT_fourier_cos(i,in) = vpar_target_dT_fourier_cos(i,in) + dvpar_target_dT_val * cos_n
        vpar_target_dT_fourier_sin(i,in) = vpar_target_dT_fourier_sin(i,in) + dvpar_target_dT_val * sin_n
      enddo
      
      ! Normalize by number of planes (DFT normalization)
      vpar_target_fourier_cos(i,in)    = vpar_target_fourier_cos(i,in)    / dble(n_plane_loc)
      vpar_target_fourier_sin(i,in)    = vpar_target_fourier_sin(i,in)    / dble(n_plane_loc)
      vpar_target_dT_fourier_cos(i,in) = vpar_target_dT_fourier_cos(i,in) / dble(n_plane_loc)
      vpar_target_dT_fourier_sin(i,in) = vpar_target_dT_fourier_sin(i,in) / dble(n_plane_loc)
      
      ! For n=0 mode (in=1), the normalization is just the average
      ! For n>0 modes, multiply by 2 (standard DFT convention for real signals)
      if (in > 1) then
        vpar_target_fourier_cos(i,in)    = vpar_target_fourier_cos(i,in)    * 2.d0
        vpar_target_fourier_sin(i,in)    = vpar_target_fourier_sin(i,in)    * 2.d0
        vpar_target_dT_fourier_cos(i,in) = vpar_target_dT_fourier_cos(i,in) * 2.d0
        vpar_target_dT_fourier_sin(i,in) = vpar_target_dT_fourier_sin(i,in) * 2.d0
      endif
    enddo

    if (my_id == 0 .and. node_list%node(i)%boundary .ne. 0 .and. .not. diag_printed) then
      write(*,"(A)") "Mod_boundary_ndotB:"
      write(*,'(A,I6,A,E12.4,A,E12.4,A,E12.4,A,E12.4)') &
        " i=", i, " T_local=", T_local, " cs=", cs, &
        " vpar_target_fourier_cos(DC)=", vpar_target_fourier_cos(i,1), &
        " vpar_target_fourier_sin(DC)=", vpar_target_fourier_sin(i,1)
      if (var_Vpar .gt. 0) then
        write(*,'(A,E12.4,A,E12.4)') &
          "   vpar_target_dT_fourier_cos(DC)=", vpar_target_dT_fourier_cos(i,1), &
          " vpar_current(DC)=", node_list%node(i)%values(1,1,var_Vpar)
      endif
      if (T_local .lt. T_min) then
        write(*,'(A,E12.4,A,E12.4)') "WARNING: node T_local=", T_local, &
          " below T_min=", T_min, " -- v_par SBC uses c_s(T_min) there."
      endif
      diag_printed = .true.
    endif

  enddo

    if (my_id == 0 .and. .not. dumped) then
    open(77, file='ndotB_nodes.dat', status='replace')
    write(77,'(A)') '# inode  mp  bdotn_out  |B|   (node-plane values used for the v_par target)'
    do i = 1, n_nodes_loc
      do mp = 1, n_plane_loc
        if (count_plane_global(i,mp) > 0.5d0) write(77,'(2I7,2ES20.12)') i, mp, &
             ndotB_per_node_plane(i,mp), Bmag_per_node_plane(i,mp)
      enddo
    enddo
    close(77); dumped = .true.
  endif

  deallocate(ndotB_plane_global, count_plane_global, Bmag_plane_global, cs_pl, dcs_pl)

  if (my_id == 0 .and. n_with_data > 0) then
    write(*,'(A,I6,A,E12.4,A,E12.4,A,E12.4)') &
      " ndotB stats (MPI reduced, per node*plane): n_samples=", n_with_data, &
      " min=", ndotB_min, " max=", ndotB_max, " avg=", ndotB_sum/dble(n_with_data)
  endif

  if (my_id == 0 .and. .not. cs_printed .and. cs_max > 0.d0) then
    write(*,'(A,2ES12.4,A,2ES12.4,A,2ES12.4)') " v_par SBC wall T_pl min/max=", Tw_min, Tw_max, &
         "  c_s min/max=", cs_min, cs_max, "  expect sqrt(GAMMA*T)=", sqrt(GAMMA*max(Tw_min,0.d0)), sqrt(GAMMA*Tw_max)
    cs_printed = .true.
  endif
  
end subroutine finalize_boundary_ndotB


subroutine check_sbc_settings(my_id, node_list)
  !---------------------------------------------------------------------------
  ! One-time check (rank 0) of the sheath BC settings for the boundary types
  ! present in the grid. Only present types are checked, because the shared
  ! presets switch mach1/natural on for tokamak target types (1, 3, 4, ...).
  !---------------------------------------------------------------------------
  use mpi
  use data_structure,     only: type_node_list
  use phys_module,        only: bcs, max_bnd_types, bc_natural_open, vpar_smoothing, vpar_smoothing_coef, rho_min_neg, rho_1
  use mod_model_settings, only: with_vpar, with_TiTe
  implicit none
  integer,               intent(in) :: my_id
  type(type_node_list),  intent(in) :: node_list
  logical, save :: done = .false.
  logical :: has_type(max_bnd_types), fatal
  integer :: i, t, ierr

  if (done .or. my_id /= 0) return
  done = .true.

  has_type = .false.
  do i = 1, node_list%n_nodes
    t = node_list%node(i)%boundary
    if (t >= 1 .and. t <= max_bnd_types) has_type(t) = .true.
  enddo

  fatal = .false.
  do t = 1, max_bnd_types
    if (.not. has_type(t)) cycle
    if (with_TiTe .and. ((bcs(t)%mach1 .and. with_vpar) .or. bcs(t)%natural%rho .or. bcs(t)%natural%T)) then
      write(*,'(A,I3,A)') "FATAL: model 183 sheath BC on boundary type", t, " is not implemented for with_TiTe (2T)."
      fatal = .true.
    endif
    if (bcs(t)%mach1 .and. with_vpar) then
      if (.not. bc_natural_open) then
        write(*,'(A,I3,A)') "FATAL: bcs(", t, ")%mach1 needs bc_natural_open=.t. in model 183: n.B is computed in the"
        write(*,'(A)')      "  boundary integrals; without them v_par -> 0. Set bc_natural_open=.t. or bcs(t)%mach1=.f."
        fatal = .true.
      endif
      if (.not. vpar_smoothing .or. vpar_smoothing_coef(1) <= 0.d0) then
        write(*,'(A,I3,A)') "FATAL: bcs(", t, ")%mach1 in model 183 needs vpar_smoothing=.t. and vpar_smoothing_coef(1)>0"
        write(*,'(A)')      "  (b.n/|B| at the sign flip, e.g. 0.0872 = sin 5 deg, the 183 default): a step in b.n rings in phi."
        fatal = .true.
      endif
    endif
    if ((bcs(t)%natural%rho .or. bcs(t)%natural%T) .and. .not. bc_natural_open) then
      write(*,'(A,I3,A)') "WARNING: bcs(", t, ")%natural%rho/T set but bc_natural_open=.f.: no sheath flux is applied."
    endif
    if ((bcs(t)%natural%rho .and. bcs(t)%dirichlet%rho) .or. (bcs(t)%natural%T .and. bcs(t)%dirichlet%T)) then
      write(*,'(A,I3,A)') "WARNING: bcs(", t, ")%natural and %dirichlet both set for rho or T: Dirichlet wins, no sheath flux."
    endif
    if (bcs(t)%natural%rho .and. .not. bcs(t)%dirichlet%rho .and. bc_natural_open .and. rho_min_neg < 0.d0) then
      write(*,'(A,I3,A,ES10.3)') "WARNING: bcs(", t, ")%natural%rho with rho_min_neg not set: corr_neg_dens uses rho_1 =", rho_1
      write(*,'(A)')             "  as threshold, so the wall particle flux does not vanish for rho -> 0 and the wall density can"
      write(*,'(A)')             "  become negative. Set rho_min_neg well below the wall density."
    endif
  enddo
  if (fatal) call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
end subroutine check_sbc_settings


pure function sbc_factor(bn) result(f)
  !---------------------------------------------------------------------------
  ! Smoothed sign of b.n/|B| for the Mach-1 v_par target, same profiles as the
  ! model-600 Mach-1 BC (vpar_smoothing_coef = c1, c2, c3):
  !   c2 <= 0 : f = tanh(bn/c1)                                   (default in 183, c1 = sin(5 deg))
  !   c2  > 0 : f = sign(bn) * (0.25*(1+tanh((|bn|-c1)/c2))**2 - c3)
  ! Unlike model 600, 183 applies it at every wall node (b.n changes sign along
  ! long lines on stellarator walls, not only in elements with a sign flip).
  !---------------------------------------------------------------------------
  use phys_module, only: vpar_smoothing_coef
  implicit none
  real*8, intent(in) :: bn
  real*8 :: f, c1, c2, c3

  c1 = vpar_smoothing_coef(1); c2 = vpar_smoothing_coef(2); c3 = vpar_smoothing_coef(3)
  if (c2 > 0.d0) then
    f = sign(1.d0, bn) * (0.25d0*(1.d0 + tanh((abs(bn) - c1)/c2))**2 - c3)
  else
    f = tanh(bn/c1)
  endif
end function sbc_factor


function get_vpar_target_for_column(inode, in) result(vpar_target)
  !---------------------------------------------------------------------------
  ! Return vpar_target for JOREK column index 'in' at boundary node.
  ! JOREK fluid basis: in=1 DC, (2,3) first harmonic cos/+sin, (4,5) second, etc.
  !---------------------------------------------------------------------------
  implicit none
  integer, intent(in) :: inode, in
  real*8 :: vpar_target
  integer :: k_fourier

  if (.not. allocated(vpar_target_fourier_cos)) then
    vpar_target = 0.d0; return
  endif
  if (inode < 1 .or. inode > ubound(vpar_target_fourier_cos,1)) then
    vpar_target = 0.d0; return
  endif

  if (in .eq. 1) then
    vpar_target = vpar_target_fourier_cos(inode, 1)   ! DC; sin(0)=0 identically
    return
  endif

  k_fourier = in / 2 + 1
  if (k_fourier > ubound(vpar_target_fourier_cos,2)) then
    vpar_target = 0.d0; return
  endif

  if (mod(in, 2) .eq. 0) then
    vpar_target = vpar_target_fourier_cos(inode, k_fourier)
  else
    vpar_target = +vpar_target_fourier_sin(inode, k_fourier)   ! fluid basis is +sin (coordinates use -sin)
  endif

end function get_vpar_target_for_column

function get_vpar_target_dT_for_column(inode, in) result(vpar_target_dT)
  !---------------------------------------------------------------------------
  ! Return target_T for derivatives, for JOREK column index 'in' at boundary node.
  implicit none
  integer, intent(in) :: inode, in
  real*8 :: vpar_target_dT
  integer :: k_fourier

  if (.not. allocated(vpar_target_dT_fourier_cos)) then
    vpar_target_dT = 0.d0; return
  endif
  if (inode < 1 .or. inode > ubound(vpar_target_dT_fourier_cos,1)) then
    vpar_target_dT = 0.d0; return
  endif

  if (in .eq. 1) then
    vpar_target_dT = vpar_target_dT_fourier_cos(inode, 1)
    return
  endif

  k_fourier = in / 2 + 1
  if (k_fourier > ubound(vpar_target_dT_fourier_cos,2)) then
    vpar_target_dT = 0.d0; return
  endif

  if (mod(in, 2) .eq. 0) then
    vpar_target_dT = vpar_target_dT_fourier_cos(inode, k_fourier)
  else
    vpar_target_dT = +vpar_target_dT_fourier_sin(inode, k_fourier)
  endif

end function get_vpar_target_dT_for_column

end module mod_boundary_ndotB