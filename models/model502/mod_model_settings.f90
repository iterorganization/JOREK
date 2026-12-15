!> Basic model-dependend hard-coded run parameters.
module mod_model_settings

  implicit none

! ##################################################################################################
! ####  @USERS: This file should not be modified ###################################################
! ##################################################################################################

  integer, parameter :: jorek_model    = 502       !< JOREK physics model

  logical, parameter :: hydrodynamics   = .false.
  logical, parameter :: reduced_MHD     = .true.
  logical, parameter :: full_MHD        = .false.

  logical, parameter :: with_rho        = .true.
  logical, parameter :: with_TiTe       = .true.
  logical, parameter :: with_neutrals   = .false.
  logical, parameter :: with_impurities = .true.
  logical, parameter :: with_Vpar       = .true.
  logical, parameter :: with_refluid    = .false.

  integer, parameter :: n_mod_ext            = 0 !< this model is not a model family => no extensions

  ! n_var     : Number of variables solved for in this model.
  ! n_eq_var  : Number of fields reconstructed at quadrature points
  !             in the eq_g, eq_s, eq_t, ... arrays for evaluating
  !             the equations. These fields need not all be solved.
  !             Must be consistent with the fields in the restart file,
  !             which must contain at least n_eq_var fields in the
  !             expected order.
  ! var_index : Maps each solved variable to its corresponding field
  !             in the nodal storage (node_list%node%values).
  !
  ! In standard MHD models, n_eq_var = n_var and var_index is
  ! the identity mapping. Other models may use additional fields
  ! that are not independent unknowns.
  integer, parameter :: n_var    = 9
  integer, parameter :: n_eq_var = n_var
  integer, private :: i_var_index
  integer, dimension(n_var), parameter :: var_index = (/ (i_var_index, i_var_index=1,n_var) /)

  integer, parameter :: var_A3   = 0                       ! place of variable psi/mag pot 3               (ps or A3)
  integer, parameter :: var_AR   = 0                       ! place of variable mag pot  1                  (AR)
  integer, parameter :: var_AZ   = 0                       ! place of variable mag pot  2                  (AZ)
  integer, parameter :: var_uR   = 0                       ! place of variable velocity 1                  (UR)
  integer, parameter :: var_uZ   = 0                       ! place of variable velocity 2                  (UZ)
  integer, parameter :: var_up   = 0                       ! place of variable velocity 3                  (Up)
  integer, parameter :: var_rho  = 5                       ! place of variable density                     (r or rho)
  integer, parameter :: var_T    = 0                       ! place of variable temperature                 (T)
  integer, parameter :: var_psi  = 1                       ! place of variable psi/mag pot 3               (ps or A3)
  integer, parameter :: var_u    = 2                       ! place of variable velocity stream function    (u)
  integer, parameter :: var_zj   = 3                       ! place of variable toroidal current density    (zj)
  integer, parameter :: var_w    = 4                       ! place of variable vorticity                   (w)
  integer, parameter :: var_Vpar = 7                       ! place of variable parallel velocity           (Vpar)
  integer, parameter :: var_rhon = 8                       ! place of variable neutral or impurity density (rn)
  integer, parameter :: var_Ti   = 6                       ! place of variable ion temperature             (Ti)
  integer, parameter :: var_Te   = 9                       ! place of variable electron temperature        (Te)
  integer, parameter :: var_jec  = 0                       ! place of variable ECCD current                (jec)
  integer, parameter :: var_jec1 = 0                       ! place of variable ECCD current #1             (jec1)
  integer, parameter :: var_jec2 = 0                       ! place of variable ECCD current #2             (jec2)
  integer, parameter :: var_rhoimp = 8                     ! place of variable for impurity density        (rhoimp)

!  !> Names of the physical variables
!  character(len=11) :: variable_names(n_var) =                       &
!    (/ 'Flux       ','Potential  ','Current    ','Vorticity  ',      &
!       'Density    ','Ions_Temp  ','V_parallel ','N_density  ','Elec_Temp  '/)

  integer, parameter :: var_nre  = 0                       ! place of variable for RE number density       (nre)

  !> element_matrix and element_matrix_fft combined into a single one?
  logical, parameter :: unified_element_matrix = .false.

end module mod_model_settings
