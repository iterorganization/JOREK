module mod_elt_matrix_fft
  implicit none
contains

#include "corr_neg_include.f90"

subroutine element_matrix_fft(element, nodes, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                              ELM, RHS, tid, ELM_p, ELM_n, ELM_k, ELM_kn, RHS_p, RHS_k,                               &
                              eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, delta_g, delta_s, delta_t,                 & 
                              i_tor_min, i_tor_max, aux_nodes, ELM_pnn)

! NOT YET IMPLEMENTED

use mod_parameters
use data_structure
use gauss
use basis_at_gaussian
use phys_module
use diffusivities, only: get_dperp, get_zk_iperp, get_zk_eperp, get_zkperp
use equil_info, only : get_psi_n, ES
use mod_F_profile
use mod_bootstrap_functions
use pellet_module
use mod_neutral_source
use mod_injection_source
use mod_impurity, only: radiation_function, radiation_function_linear
use mod_sources
use mod_plasma_functions

implicit none

! --- Input Variables
type (type_element)   :: element
type (type_node)      :: nodes(n_vertex_max)
type (type_node),optional :: aux_nodes(n_vertex_max)      

logical, intent(in)    :: xpoint2
integer, intent(in)    :: xcase2
real*8,  intent(in)    :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)

#define DIM0 n_tor*n_vertex_max*n_degrees*n_var
#define DIM1 n_plane
#define DIM2 1:n_vertex_max*n_var*n_degrees

real*8, dimension (DIM0,DIM0)  :: ELM
real*8, dimension (DIM0)       :: RHS
integer, intent(in)            :: tid, i_tor_min, i_tor_max
real*8, dimension(DIM1, DIM2, DIM2), intent(inout) :: ELM_p
real*8, dimension(DIM1, DIM2, DIM2), intent(inout) :: ELM_n
real*8, dimension(DIM1, DIM2, DIM2), intent(inout) :: ELM_k
real*8, dimension(DIM1, DIM2, DIM2), intent(inout) :: ELM_kn
real*8, dimension(DIM1, DIM2),       intent(inout) :: RHS_p
real*8, dimension(DIM1, DIM2),       intent(inout) :: RHS_k

real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss), intent(inout) :: eq_g, eq_s, eq_t
real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss), intent(inout) :: eq_p
real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss), intent(inout) :: eq_ss, eq_st, eq_tt
real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss), intent(inout) :: delta_g, delta_s, delta_t

! --- Variables outside the OMP loop
integer    :: n_tor_start, n_tor_end, n_tor_local
integer    :: i, j, index, index_k, index_m, i_v, j_loc, i_loc, m, ik
integer    :: in, im, ivar, kvar, ms, mt, mp
real*8     :: wst, xjac, xjac_R, xjac_Z, R, Z, theta, zeta
real*8     :: current_source_JR(n_gauss,n_gauss), current_source_JZ(n_gauss,n_gauss), current_source_Jp(n_gauss,n_gauss)
real*8     :: particle_source(n_gauss,n_gauss),heat_source_i(n_gauss,n_gauss),heat_source_e(n_gauss,n_gauss),heat_source(n_gauss,n_gauss)
real*8     :: in_fft(1:n_plane)
complex*16 :: out_fft(1:n_plane)
real*8     :: psi_axisym(n_gauss,n_gauss), psi_axisym_s(n_gauss,n_gauss), psi_axisym_t(n_gauss,n_gauss)
real*8     ::                              psi_axisym_R(n_gauss,n_gauss), psi_axisym_Z(n_gauss,n_gauss)
real*8     :: Fprof_time_dep,dF_dpsi(n_gauss,n_gauss)      ,dF_dz      ,dF_dpsi2      ,dF_dz2      ,dF_dpsi_dz
real*8     :: zFFprime      ,dFFprime_dpsi,dFFprime_dz,dFFprime_dpsi2,dFFprime_dz2,dFFprime_dpsi_dz
real*8     :: rho_initial(n_gauss,n_gauss),dn_dpsi, dn_dz, dn_dpsi2, dn_dz2, dn_dpsi_dz, dn_dpsi3, dn_dpsi_dz2,  dn_dpsi2_dz
real*8     :: Ti_initial (n_gauss,n_gauss),dTi_dpsi,dTi_dz,dTi_dpsi2,dTi_dz2,dTi_dpsi_dz,dTi_dpsi3,dTi_dpsi_dz2, dTi_dpsi2_dz
real*8     :: Te_initial (n_gauss,n_gauss),dTe_dpsi,dTe_dz,dTe_dpsi2,dTe_dz2,dTe_dpsi_dz,dTe_dpsi3,dTe_dpsi_dz2, dTe_dpsi2_dz
real*8     :: T_initial  (n_gauss,n_gauss),dT_dpsi,dT_dz,dT_dpsi2,dT_dz2,dT_dpsi_dz,dT_dpsi3,dT_dpsi_dz2, dT_dpsi2_dz
real*8     :: Jb, Jb_0
real*8     :: amu_neo_prof(n_gauss,n_gauss), aki_neo_prof(n_gauss,n_gauss)
real*8     :: V_source(n_gauss,n_gauss), dV_dpsi_source(n_gauss,n_gauss),dV_dz_source(n_gauss,n_gauss)
real*8     :: dV_dpsi2,dV_dz2,dV_dpsi_dz,dV_dpsi3,dV_dpsi_dz2, dV_dpsi2_dz
real*8     :: eta_ARAZ, tauIC_ARAZ
logical    :: use_fft

real*8, dimension(n_gauss,n_gauss)    :: x_g, x_s, x_t, x_ss, x_st, x_tt
real*8, dimension(n_gauss,n_gauss)    :: y_g, y_s, y_t, y_ss, y_st, y_tt
real*8, dimension(n_gauss,n_gauss)    :: Fprofile
real*8, dimension(n_var)              :: TG_NUM
real*8, dimension(n_tor,n_plane) :: HHZ, HHZ_p, HHZ_pp

! --- Variables inside the OMP loop
integer    :: k, l, index_ij, index_kl, ij, kl

real*8     :: AR0,  AR0_R,  AR0_Z,  AR0_p,  AR0_s,  AR0_t,  AR0_ss,  AR0_tt,  AR0_st,  AR0_RR,  AR0_ZZ,  AR0_RZ,  AR0_pp
real*8     :: AZ0,  AZ0_R,  AZ0_Z,  AZ0_p,  AZ0_s,  AZ0_t,  AZ0_ss,  AZ0_tt,  AZ0_st,  AZ0_RR,  AZ0_ZZ,  AZ0_RZ,  AZ0_pp
real*8     :: A30,  A30_R,  A30_Z,  A30_p,  A30_s,  A30_t,  A30_ss,  A30_tt,  A30_st,  A30_RR,  A30_ZZ,  A30_RZ,  A30_pp
real*8     :: UR0,  UR0_R,  UR0_Z,  UR0_p,  UR0_s,  UR0_t,  UR0_ss,  UR0_st,  UR0_tt,  UR0_RR,  UR0_ZZ,  UR0_RZ,  UR0_pp
real*8     :: UZ0,  UZ0_R,  UZ0_Z,  UZ0_p,  UZ0_s,  UZ0_t,  UZ0_ss,  UZ0_st,  UZ0_tt,  UZ0_RR,  UZ0_ZZ,  UZ0_RZ,  UZ0_pp
real*8     :: Up0,  Up0_R,  Up0_Z,  Up0_p,  Up0_s,  Up0_t,  Up0_ss,  Up0_st,  Up0_tt,  Up0_RR,  Up0_ZZ,  Up0_RZ,  Up0_pp
real*8     :: rho0, rho0_R, rho0_Z, rho0_p, rho0_s, rho0_t, rho0_ss, rho0_st, rho0_tt, rho0_RR, rho0_ZZ, rho0_RZ, rho0_pp, rho0_corr
real*8     :: rhon0,rhon0_R,rhon0_Z,rhon0_p,rhon0_s,rhon0_t,rhon0_ss,rhon0_st,rhon0_tt,rhon0_RR,rhon0_ZZ,rhon0_RZ,rhon0_pp,rhon0_corr
real*8     :: rhoimp0,rhoimp0_R,rhoimp0_Z,rhoimp0_p,rhoimp0_s,rhoimp0_t,rhoimp0_ss,rhoimp0_st,rhoimp0_tt,rhoimp0_RR,rhoimp0_ZZ,rhoimp0_RZ,rhoimp0_pp,rhoimp0_corr
real*8     :: T0,  T0_R,  T0_Z,  T0_p,  T0_s,  T0_t,  T0_ss,  T0_st, T0_tt,  T0_RR,  T0_ZZ,  T0_RZ,  T0_pp,  T0_corr
real*8     :: Ti0,  Ti0_R,  Ti0_Z,  Ti0_p,  Ti0_s,  Ti0_t,  Ti0_ss,  Ti0_st,  Ti0_tt,  Ti0_RR,  Ti0_ZZ,  Ti0_RZ,  Ti0_pp,  Ti0_corr
real*8     :: Te0,  Te0_R,  Te0_Z,  Te0_p,  Te0_s,  Te0_t,  Te0_ss,  Te0_st,  Te0_tt,  Te0_RR,  Te0_ZZ,  Te0_RZ,  Te0_pp,  Te0_corr
real*8     :: pi0,   pi0_R,   pi0_Z,   pi0_p,   pi0_s,   pi0_t,   pi0_corr
real*8     :: pe0,   pe0_R,   pe0_Z,   pe0_p,   pe0_s,   pe0_t,   pe0_corr
real*8     :: p0,    p0_R,    p0_Z,    p0_p,    p0_s,    p0_t,    p0_corr
real*8     :: pif0,  pif0_R,  pif0_Z,  pif0_p,  pif0_s,  pif0_t,  pif0_corr
real*8     :: pef0,  pef0_R,  pef0_Z,  pef0_p,  pef0_s,  pef0_t,  pef0_corr
real*8     :: pf0,   pf0_R,   pf0_Z,   pf0_p,   pf0_s,   pf0_t,   pf0_corr

real*8     :: AR,   AR_R,   AR_Z,   AR_p,   AR_s,   AR_t
real*8     :: AZ,   AZ_R,   AZ_Z,   AZ_p,   AZ_s,   AZ_t
real*8     :: A3,   A3_R,   A3_Z,   A3_p,   A3_s,   A3_t
real*8     :: UR,   UR_R,   UR_Z,   UR_p,   UR_s,   UR_t, UR_RR, UR_ZZ, UR_pp
real*8     :: UZ,   UZ_R,   UZ_Z,   UZ_p,   UZ_s,   UZ_t, UZ_RR, UZ_ZZ, UZ_pp
real*8     :: Up,   Up_R,   Up_Z,   Up_p,   Up_s,   Up_t, Up_RR, Up_ZZ, Up_pp
real*8     :: T,     T_R,    T_Z,    T_p,    T_s,   T_t, T_RR, T_ZZ, T_pp
real*8     :: Ti,   Ti_R,   Ti_Z,   Ti_p,   Ti_s,   Ti_t, Ti_RR, Ti_ZZ, Ti_pp
real*8     :: Te,   Te_R,   Te_Z,   Te_p,   Te_s,   Te_t, Te_RR, Te_ZZ, Te_pp
real*8     :: rho,  rho_R,  rho_Z,  rho_p,  rho_s,  rho_t, rho_RR, rho_ZZ, rho_pp
real*8     :: rhon, rhon_R, rhon_Z, rhon_p, rhon_s, rhon_t, rhon_RR, rhon_ZZ, rhon_pp
real*8     :: rhoimp, rhoimp_R, rhoimp_Z, rhoimp_p, rhoimp_s, rhoimp_t, rhoimp_RR, rhoimp_ZZ, rhoimp_pp

real*8     :: v,  v_R,  v_Z,  v_s,  v_t,  v_p,  v_ss,  v_st,  v_tt,  v_RR,  v_ZZ
real*8     :: bf, bf_R, bf_Z, bf_s, bf_t, bf_p, bf_ss, bf_st, bf_tt, bf_RR, bf_ZZ

real*8     :: Fprof
real*8     :: BR0, BR0_AR,    BR0_AZ__n, BR0_A3
real*8     :: BZ0, BZ0_AR__n, BZ0_AZ,    BZ0_A3
real*8     :: Bp0, Bp0_AR,    Bp0_AZ,    Bp0_A3
real*8     :: BB2, BB2_AR__p, BB2_AR__n, BB2_AZ__p, BB2_AZ__n, BB2_A3
real*8     :: Bp00

real*8     :: BgradTi, BgradTi_AR__p, BgradTi_AR__n, BgradTi_AZ__p, BgradTi_AZ__n, BgradTi_A3, BgradTi_Ti__p, BgradTi_Ti__n
real*8     :: BgradTe, BgradTe_AR__p, BgradTe_AR__n, BgradTe_AZ__p, BgradTe_AZ__n, BgradTe_A3, BgradTe_Te__p, BgradTe_Te__n
real*8     :: BgradT , BgradT_AR__p , BgradT_AR__n , BgradT_AZ__p , BgradT_AZ__n , BgradT_A3 , BgradT_T__p  , BgradT_T__n

real*8     :: BgradRho, BgradRho_AR__p, BgradRho_AR__n, BgradRho_AZ__p, BgradRho_AZ__n, BgradRho_A3, BgradRho_rho__p, BgradRho_rho__n
real*8     :: BgradRhoimp, BgradRhoimp_AR__p, BgradRhoimp_AR__n, BgradRhoimp_AZ__p, BgradRhoimp_AZ__n, BgradRhoimp_A3, BgradRhoimp_rhoimp__p, BgradRhoimp_rhoimp__n

real*8     :: BgradPe, BgradPe_AR__p, BgradPe_AR__n, BgradPe_AZ__p, BgradPe_AZ__n, BgradPe_A3, BgradPe_Te__p, BgradPe_Te__n, BgradPe_rho__p, BgradPe_rho__n

real*8     :: BgradVstar__p, BgradVstar__k
real*8     :: BgradVstar_AR__p, BgradVstar_AR__k, BgradVstar_AR__n
real*8     :: BgradVstar_AZ__p, BgradVstar_AZ__k, BgradVstar_AZ__n
real*8     :: BgradVstar_A3__p, BgradVstar_A3__k

real*8     :: UgradRho, UgradRho_UR, UgradRho_UZ, UgradRho_Up, UgradRho_rho__p, UgradRho_rho__n
real*8     :: UgradTi,  UgradTi_UR,  UgradTi_UZ,  UgradTi_Up,  UgradTi_Ti__p,   UgradTi_Ti__n
real*8     :: UgradTe,  UgradTe_UR,  UgradTe_UZ,  UgradTe_Up,  UgradTe_Te__p,   UgradTe_Te__n
real*8     :: UgradT ,  UgradT_UR ,  UgradT_UZ ,  UgradT_Up ,  UgradT_T__p  ,   UgradT_T__n
real*8     :: UgradRhon, UgradRhon_UR, UgradRhon_UZ, UgradRhon_Up, UgradRhon_rhon__p, UgradRhon_rhon__n
real*8     :: UgradRhoimp, UgradRhoimp_UR, UgradRhoimp_UZ, UgradRhoimp_Up, UgradRhoimp_rhoimp__p, UgradRhoimp_rhoimp__n

real*8     :: UgradVstar__p, UgradVstar__k, UgradVstar_UR, UgradVstar_UZ, UgradVstar_Up__k

real*8     :: gradRho_gradVstar__p, gradRho_gradVstar__k, gradRho_gradVstar_rho__p, gradRho_gradVstar_rho__kn
real*8     :: gradTi_gradVstar__p,  gradTi_gradVstar__k,  gradTi_gradVstar_Ti__p,   gradTi_gradVstar_Ti__kn
real*8     :: gradTe_gradVstar__p,  gradTe_gradVstar__k,  gradTe_gradVstar_Te__p,   gradTe_gradVstar_Te__kn
real*8     :: gradT_gradVstar__p ,  gradT_gradVstar__k ,  gradT_gradVstar_T__p,     gradT_gradVstar_T__kn
real*8     :: gradRhoimp_gradVstar__p, gradRhoimp_gradVstar__k, gradRhoimp_gradVstar_rhoimp__p, gradRhoimp_gradVstar_rhoimp__kn

real*8     :: UgradUR, UgradUR_UR__p, UgradUR_UR__n, UgradUR_UZ,    UgradUR_Up
real*8     :: UgradUZ, UgradUZ_UR,    UgradUZ_UZ__p, UgradUZ_UZ__n, UgradUZ_Up
real*8     :: UgradUp, UgradUp_UR,    UgradUp_UZ   , UgradUp_Up__p, UgradUp_Up__n

real*8     :: divU, divU_UR, divU_UZ, divU_Up__n

real*8     :: divRhoU, divRhoU_UR, divRhoU_UZ, divRhoU_Up__p, divRhoU_Up__n, divRhoU_rho__p, divRhoU_rho__n

real*8     :: Vt0, Vt0_R, Vt0_Z

real*8     :: tau_IC, distance_bnd

real*8     :: VdiaR0
real*8     :: VdiaR0_AR__p,  VdiaR0_AR__n
real*8     :: VdiaR0_AZ__p,  VdiaR0_AZ__n
real*8     :: VdiaR0_A3__p,  VdiaR0_A3__n
real*8     :: VdiaR0_rho__p, VdiaR0_rho__n
real*8     :: VdiaR0_Ti__p,  VdiaR0_Ti__n

real*8     :: VdiaZ0
real*8     :: VdiaZ0_AR__p,  VdiaZ0_AR__n
real*8     :: VdiaZ0_AZ__p,  VdiaZ0_AZ__n
real*8     :: VdiaZ0_A3__p,  VdiaZ0_A3__n
real*8     :: VdiaZ0_rho__p, VdiaZ0_rho__n
real*8     :: VdiaZ0_Ti__p,  VdiaZ0_Ti__n

real*8     :: VdiaP0
real*8     :: VdiaP0_AR__p,  VdiaP0_AR__n
real*8     :: VdiaP0_AZ__p,  VdiaP0_AZ__n
real*8     :: VdiaP0_A3__p,  VdiaP0_A3__n
real*8     :: VdiaP0_rho__p, VdiaP0_rho__n
real*8     :: VdiaP0_Ti__p,  VdiaP0_Ti__n

real*8     :: VdiaGradUR
real*8     :: VdiaGradUR_AR__p,  VdiaGradUR_AR__n
real*8     :: VdiaGradUR_AZ__p,  VdiaGradUR_AZ__n
real*8     :: VdiaGradUR_A3__p,  VdiaGradUR_A3__n
real*8     :: VdiaGradUR_rho__p, VdiaGradUR_rho__n
real*8     :: VdiaGradUR_Ti__p,  VdiaGradUR_Ti__n
real*8     :: VdiaGradUR_UR__p,  VdiaGradUR_UR__n

real*8     :: VdiaGradUZ
real*8     :: VdiaGradUZ_AR__p,  VdiaGradUZ_AR__n
real*8     :: VdiaGradUZ_AZ__p,  VdiaGradUZ_AZ__n
real*8     :: VdiaGradUZ_A3__p,  VdiaGradUZ_A3__n
real*8     :: VdiaGradUZ_rho__p, VdiaGradUZ_rho__n
real*8     :: VdiaGradUZ_Ti__p,  VdiaGradUZ_Ti__n
real*8     :: VdiaGradUZ_UZ__p,  VdiaGradUZ_UZ__n

real*8     :: VdiaGradUp
real*8     :: VdiaGradUp_AR__p,  VdiaGradUp_AR__n
real*8     :: VdiaGradUp_AZ__p,  VdiaGradUp_AZ__n
real*8     :: VdiaGradUp_A3__p,  VdiaGradUp_A3__n
real*8     :: VdiaGradUp_rho__p, VdiaGradUp_rho__n
real*8     :: VdiaGradUp_Ti__p,  VdiaGradUp_Ti__n
real*8     :: VdiaGradUp_Up__p,  VdiaGradUp_Up__n

real*8     :: VdiaGradVstar__p, VdiaGradVstar__k
real*8     :: VdiaGradVstar_AR__p,  VdiaGradVstar_AR__n,  VdiaGradVstar_AR__k,  VdiaGradVstar_AR__kn
real*8     :: VdiaGradVstar_AZ__p,  VdiaGradVstar_AZ__n,  VdiaGradVstar_AZ__k,  VdiaGradVstar_AZ__kn
real*8     :: VdiaGradVstar_A3__p,  VdiaGradVstar_A3__n,  VdiaGradVstar_A3__k,  VdiaGradVstar_A3__kn
real*8     :: VdiaGradVstar_rho__p, VdiaGradVstar_rho__n, VdiaGradVstar_rho__k, VdiaGradVstar_rho__kn
real*8     :: VdiaGradVstar_Ti__p,  VdiaGradVstar_Ti__n,  VdiaGradVstar_Ti__k,  VdiaGradVstar_Ti__kn

real*8     :: Btht, Btht_AR__p, Btht_AR__n, Btht_AZ__p, Btht_AZ__n, Btht_A3
real*8     :: Vtht
real*8     :: Vtht_AR__p,  Vtht_AR__n
real*8     :: Vtht_AZ__p,  Vtht_AZ__n
real*8     :: Vtht_A3__p,  Vtht_A3__n
real*8     :: Vtht_rho__p, Vtht_rho__n
real*8     :: Vtht_Ti__p,  Vtht_Ti__n
real*8     :: Vtht_UR, Vtht_UZ

real*8     :: Vneo
real*8     :: Vneo_AR__p,  Vneo_AR__n
real*8     :: Vneo_AZ__p,  Vneo_AZ__n
real*8     :: Vneo_A3__p,  Vneo_A3__n
real*8     :: Vneo_Ti__p,  Vneo_Ti__n

real*8     :: PneoR
real*8     :: PneoR_AR__p,  PneoR_AR__n
real*8     :: PneoR_AZ__p,  PneoR_AZ__n
real*8     :: PneoR_A3__p,  PneoR_A3__n
real*8     :: PneoR_rho__p, PneoR_rho__n
real*8     :: PneoR_Ti__p,  PneoR_Ti__n
real*8     :: PneoR_UR,     PneoR_UZ

real*8     :: PneoZ
real*8     :: PneoZ_AR__p,  PneoZ_AR__n
real*8     :: PneoZ_AZ__p,  PneoZ_AZ__n
real*8     :: PneoZ_A3__p,  PneoZ_A3__n
real*8     :: PneoZ_rho__p, PneoZ_rho__n
real*8     :: PneoZ_Ti__p,  PneoZ_Ti__n
real*8     :: PneoZ_UR,     PneoZ_UZ

real*8     :: ZKi_prof, ZKe_prof, ZK_prof, D_prof, psi_norm, D_prof_imp

real*8     :: eta_T, visco_T, deta_dT, d2eta_d2T, dvisco_dT, d2visco_dT2, visco_num_T
real*8     :: eta_num_T, eta_R, eta_Z, eta_p, ZKi_par_T, dZKi_par_dT, ZKe_par_T, dZKe_par_dT, ZK_par_T, dZK_par_dT
real*8     :: eta_T_T, eta_R_T, eta_Z_T, eta_p_T__p, eta_p_T__n
real*8     :: eta_T_ohm, deta_dT_ohm, d2eta_d2T_ohm 
real*8     :: lnA, dlnA_dT, d2lnA_dT2, dlnA_dr0, dlnA_drimp0

real*8     :: Qconv_UR
real*8     :: Qconv_UR_AR__p,  Qconv_UR_AR__n
real*8     :: Qconv_UR_AZ__p,  Qconv_UR_AZ__n
real*8     :: Qconv_UR_A3__p,  Qconv_UR_A3__n
real*8     :: Qconv_UR_UR__p,  Qconv_UR_UR__n
real*8     :: Qconv_UR_UZ__p,  Qconv_UR_UZ__n
real*8     :: Qconv_UR_Up__p,  Qconv_UR_Up__n
real*8     :: Qconv_UR_rho__p, Qconv_UR_rho__n
real*8     :: Qconv_UR_Ti__p,  Qconv_UR_Ti__n

real*8     :: Qconv_UZ
real*8     :: Qconv_UZ_AR__p,  Qconv_UZ_AR__n
real*8     :: Qconv_UZ_AZ__p,  Qconv_UZ_AZ__n
real*8     :: Qconv_UZ_A3__p,  Qconv_UZ_A3__n
real*8     :: Qconv_UZ_UR__p,  Qconv_UZ_UR__n
real*8     :: Qconv_UZ_UZ__p,  Qconv_UZ_UZ__n
real*8     :: Qconv_UZ_Up__p,  Qconv_UZ_Up__n
real*8     :: Qconv_UZ_rho__p, Qconv_UZ_rho__n
real*8     :: Qconv_UZ_Ti__p,  Qconv_UZ_Ti__n

real*8     :: Qconv_Up
real*8     :: Qconv_Up_AR__p,  Qconv_Up_AR__n
real*8     :: Qconv_Up_AZ__p,  Qconv_Up_AZ__n
real*8     :: Qconv_Up_A3__p,  Qconv_Up_A3__n
real*8     :: Qconv_Up_UR__p,  Qconv_Up_UR__n
real*8     :: Qconv_Up_UZ__p,  Qconv_Up_UZ__n
real*8     :: Qconv_Up_Up__p,  Qconv_Up_Up__n
real*8     :: Qconv_Up_rho__p, Qconv_Up_rho__n
real*8     :: Qconv_Up_Ti__p,  Qconv_Up_Ti__n

real*8     :: JxB_UR__p, JxB_UR__k
real*8     :: JxB_UZ__p, JxB_UZ__k
real*8     :: JxB_Up__p, JxB_Up__k
real*8     :: JxB_UR_AR__p, JxB_UR_AR__k, JxB_UR_AR__n, JxB_UR_AR__kn
real*8     :: JxB_UZ_AR__p, JxB_UZ_AR__k, JxB_UZ_AR__n, JxB_UZ_AR__kn
real*8     :: JxB_Up_AR__p, JxB_Up_AR__k, JxB_Up_AR__n, JxB_Up_AR__kn
real*8     :: JxB_UR_AZ__p, JxB_UR_AZ__k, JxB_UR_AZ__n, JxB_UR_AZ__kn
real*8     :: JxB_UZ_AZ__p, JxB_UZ_AZ__k, JxB_UZ_AZ__n, JxB_UZ_AZ__kn
real*8     :: JxB_Up_AZ__p, JxB_Up_AZ__k, JxB_Up_AZ__n, JxB_Up_AZ__kn
real*8     :: JxB_UR_A3__p, JxB_UR_A3__k, JxB_UR_A3__n, JxB_UR_A3__kn
real*8     :: JxB_UZ_A3__p, JxB_UZ_A3__k, JxB_UZ_A3__n, JxB_UZ_A3__kn
real*8     :: JxB_Up_A3__p, JxB_Up_A3__k, JxB_Up_A3__n, JxB_Up_A3__kn

real*8     :: Qvisc_UR__p, Qvisc_UR__k
real*8     :: Qvisc_UR_UR__p, Qvisc_UR_UR__k, Qvisc_UR_UR__n, Qvisc_UR_UR__kn
real*8     :: Qvisc_UR_UZ__p, Qvisc_UR_UZ__k, Qvisc_UR_UZ__n, Qvisc_UR_UZ__kn
real*8     :: Qvisc_UR_Up__p, Qvisc_UR_Up__k, Qvisc_UR_Up__n, Qvisc_UR_Up__kn

real*8     :: Qvisc_UZ__p, Qvisc_UZ__k
real*8     :: Qvisc_UZ_UR__p, Qvisc_UZ_UR__k, Qvisc_UZ_UR__n, Qvisc_UZ_UR__kn
real*8     :: Qvisc_UZ_UZ__p, Qvisc_UZ_UZ__k, Qvisc_UZ_UZ__n, Qvisc_UZ_UZ__kn
real*8     :: Qvisc_UZ_Up__p, Qvisc_UZ_Up__k, Qvisc_UZ_Up__n, Qvisc_UZ_Up__kn

real*8     :: Qvisc_Up__p, Qvisc_Up__k
real*8     :: Qvisc_Up_UR__p, Qvisc_Up_UR__k, Qvisc_Up_UR__n, Qvisc_Up_UR__kn
real*8     :: Qvisc_Up_UZ__p, Qvisc_Up_UZ__k, Qvisc_Up_UZ__n, Qvisc_Up_UZ__kn
real*8     :: Qvisc_Up_Up__p, Qvisc_Up_Up__k, Qvisc_Up_Up__n, Qvisc_Up_Up__kn

real*8     :: Qvisc_T
real*8     :: Qvisc_T_UR__p, Qvisc_T_UR__n
real*8     :: Qvisc_T_UZ__p, Qvisc_T_UZ__n
real*8     :: Qvisc_T_Up__p, Qvisc_T_Up__n
real*8     :: Qvisc_T_T__p,  Qvisc_T_T__n

! --- fourth order stabilization (numerical diffusion terms)
real*8     :: lap_Vstar, lap_bf
real*8     :: lap_AR, lap_AZ, lap_A3
real*8     :: lap_UR, lap_UZ, lap_Up
real*8     :: lap_rho, lap_T, lap_Ti, lap_Te, lap_rhon, lap_rhoimp

real*8     :: phi, delta_phi
real*8     :: Dn0R, Dn0Z, Dn0p
real*8     :: source_pellet, source_volume

! --- Ion-electron energy transfer
!   -Ion-electron energy transfer
real*8     :: nu_e_imp, nu_e_bg, lambda_e_imp, lambda_e_bg, dTi_e, dTe_i
real*8     :: dnu_e_imp_dTi, dnu_e_imp_dTe, dnu_e_bg_dTi, dnu_e_bg_dTe
real*8     :: dnu_e_imp_drho, dnu_e_imp_drhoimp, dnu_e_bg_drho, dnu_e_bg_drhoimp
real*8     :: ddTi_e_dTi, ddTi_e_dTe, ddTi_e_drho, ddTi_e_drhoimp
real*8     :: ddTe_i_dTi, ddTe_i_dTe, ddTe_i_drho, ddTe_i_drhoimp
real*8     :: Te_corr_eV, dTe_corr_eV_dT                      ! Electron temperature in eV
real*8     :: ne_SI                                          ! Electron density in SI unit
real*8     :: drho0_corr_dn, dTi0_corr_dT, dTe0_corr_dT, dT0_corr_dT, drhoimp0_corr_dn

! neutral source
integer    :: i_inj
real*8     :: source_neutral, source_neutral_arr(n_inj_max)
real*8     :: source_neutral_drift, source_neutral_drift_arr(n_inj_max) !Neutral source deposited at R+drift_distance to impose plasmoid drift
real*8     :: power_dens_teleport_ju, power_dens_teleport_ju_arr(n_inj_max) !Teleported power density in JOREK unit (sink at R and source at R+drift)
real*8     :: source_imp, source_imp_arr(n_inj_max)
real*8     :: source_bg, source_bg_arr(n_inj_max)

! time normalisation
real*8     :: t_norm
! Atomic physics coefficients:
real*8     :: Te_eV                                           ! Electron temperature in eV
!   -Ionization
real*8     :: Sion_T, dSion_dT                                ! Ionization rate and its derivative wrt. temperature
real*8     :: coef_ion_1, coef_ion_2, coef_ion_3, S_ion_puiss ! Ionization rate parameters
real*8     :: ksi_ion_norm                                          ! Ionization energy
!   -Recombination
real*8     :: Srec_T, dSrec_dT                                ! Recombination rate and its derivative wrt. temperature
real*8     :: coef_rec_1                                      ! Recombination rate parameters
!   -Radiation from injected gas/impurities
real*8     :: LradDrays_T, dLradDrays_dT                      ! Line (/rays) radiation rate and its derivative wrt. temperature
real*8     :: LradDcont_T, dLradDcont_dT                      ! Continuum (Brem.) radiation rate and its derivative wrt. T
real*8     :: T_rad                                           ! Temperature used in radiation rate
real*8     :: coef_rad_1                                      ! Radiation rate parameters
!   -Radiation from background impurities
real*8     :: Arad_bg, Brad_bg, Crad_bg, frad_bg, dfrad_bg_dT
real*8     :: Lrad_imp_bg, dLrad_imp_bg_dT                    ! Radiation rate and its derivative wrt. temperature
real*8     :: r_imp_bg                                        ! Background impurity density in JOREK unit
integer    :: i_imp                                           ! Loop for more than one background impurity

! --- Matrix
real*8, dimension(n_var      )   :: rhs_p_ij, rhs_k_ij, Pvec_prev, Qvec_p, Qvec_k
real*8, dimension(n_var,n_var)   :: amat, Pjac, Qjac_p, Qjac_k, Qjac_n, Qjac_kn

! --- Ohmic heating, for details please see:
! https://www.jorek.eu/wiki/doku.php?id=ohmic_heating
real*8, dimension(DIM1, DIM2, DIM2), intent(inout) :: ELM_pnn
real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss) :: eq_pp, eq_sp, eq_tp
real*8, dimension(n_var,n_var)   :: Qjac_pnn
real*8     :: AR0_Rp, AR0_Zp, AR0_sp, AR0_tp
real*8     :: AZ0_Rp, AZ0_Zp, AZ0_sp, AZ0_tp
real*8     :: A30_Rp, A30_Zp, A30_sp, A30_tp
real*8     :: bf_RZ, bf_pp, bf_sp, bf_tp, bf_Rp, bf_Zp
real*8     :: AR_RR, AR_RZ, AR_ZZ, AR_pp, AR_Rp, AR_Zp
real*8     :: AZ_RR, AZ_RZ, AZ_ZZ, AZ_pp, AZ_Rp, AZ_Zp
real*8     :: A3_RR, A3_RZ, A3_ZZ, A3_pp, A3_Rp, A3_Zp
real*8     :: psieq_R,  psieq_Z
real*8     :: BR0_R, BR0_Z, BR0_p, BZ0_R, BZ0_Z, BZ0_p, Bp0_R, Bp0_Z, Bp0_p
real*8     :: JR0 , JR0_AR__p, JR0_AR__n, JR0_AR__nn, JR0_AZ__p, JR0_AZ__n, JR0_AZ__nn, JR0_A3__p, JR0_A3__n, JR0_A3__nn
real*8     :: JZ0 , JZ0_AR__p, JZ0_AR__n, JZ0_AR__nn, JZ0_AZ__p, JZ0_AZ__n, JZ0_AZ__nn, JZ0_A3__p, JZ0_A3__n, JZ0_A3__nn
real*8     :: Jp0 , Jp0_AR__p, Jp0_AR__n, Jp0_AR__nn, Jp0_AZ__p, Jp0_AZ__n, Jp0_AZ__nn, Jp0_A3__p, Jp0_A3__n, Jp0_A3__nn
real*8     :: JJ2,  JJ2_AR__p, JJ2_AR__n, JJ2_AR__nn, JJ2_AZ__p, JJ2_AZ__n, JJ2_AZ__nn, JJ2_A3__p, JJ2_A3__n, JJ2_A3__nn

real*8     :: vv2, vv2_UR, vv2_UZ, vv2_Up

! --- General T for T-denpendent functions
real*8     :: T_or_Te, T_or_Te_corr, T_or_Te_0, dT_or_Te_corr_dT

!   -Section for with_impurities model
! Atomic physics coefficients:
!   -Mass ratio between main ions and impurites (m_i/m_imp)
real*8     :: m_i_over_m_imp, m_imp !   -Mean impurity ionization state
real*8     :: Z_imp, dZ_imp_dT, d2Z_imp_dT2, T0_Zimp, alpha_Zimp, Z_eff, dZ_eff_dT, eta_coef, deta_coef_dZeff
real*8     :: dZ_eff_drho0, dZ_eff_drhoimp0, Z_eff_imp, dZ_eff_imp_dT !   -Coefficients related to Z_imp (with_TiTe) 
real*8     :: alpha_i, dalpha_i_dT, d2alpha_i_dT2
real*8     :: alpha_e, dalpha_e_dT, d2alpha_e_dT2, alpha_e_bis, alpha_e_tri !   -Coefficients related to Z_imp (! with_TiTe)
real*8     :: alpha_imp, dalpha_imp_dT, d2alpha_imp_dT2, alpha_imp_bis, alpha_imp_tri
!   -Radiation from injected impurities
real*8     :: Lrad, dLrad_dT                                  ! Radiation rate and its derivative wrt. temperature
real*8     :: ne_JOREK                                        ! Electron density in JOREK unit 
real*8     :: E_ion, dE_ion_dT, E_ion_bg
real*8     :: deta_drho0, deta_drhoimp0, deta_drho0_ohm, deta_drhoimp0_ohm
!   -Temporary variable for charge state distribution
real*8, allocatable :: dP_imp_dT(:), P_imp(:)
integer*8  :: ion_i, ion_k

!  --- For shock capturing stabilization
real*8     :: midp_edge1(1:2), midp_edge2(1:2), midp_edge3(1:2), midp_edge4(1:2)
real*8     :: len1, len2, h_e
real*8     :: Ptot, Ptot_R,  Ptot_Z,  Ptot_p, Ptot_corr
real*8     :: f_p, d_p, tau_sc, R_rho, R_Ti, R_Te, R_T, R_rhon, R_rhoimp
real*8     :: s_p, src_rho, src_p, src_pi, src_pe, src_rhon, src_rhoimp
real*8     :: rho_eff, rhoi_eff, rhoe_eff, p_eff, pi_eff, pe_eff, T_eff, Ti_eff, Te_eff
!  --- For VMS stabilization
integer    :: jj
real*8     :: tscale
real*8     :: speed(n_plane,n_gauss,n_gauss)
real*8     :: vms_AR__p(n_var), vms_AR__k(n_var)
real*8     :: vms_AZ__p(n_var), vms_AZ__k(n_var)
real*8     :: vms_A3__p(n_var), vms_A3__k(n_var)
real*8     :: vms_UR__p(n_var), vms_UR__k(n_var)
real*8     :: vms_UZ__p(n_var), vms_UZ__k(n_var)
real*8     :: vms_Up__p(n_var), vms_Up__k(n_var)
real*8     :: vms_rho__p(n_var), vms_rho__k(n_var)
real*8     :: vms_T__p(n_var), vms_T__k(n_var)
real*8     :: vms_Ti__p(n_var), vms_Ti__k(n_var)
real*8     :: vms_Te__p(n_var), vms_Te__k(n_var)
real*8     :: vms_rhon__p(n_var), vms_rhon__k(n_var)
real*8     :: vms_rhoimp__p(n_var), vms_rhoimp__k(n_var)
real*8     :: Pvec_prev_k(n_var), Pjac_k(n_var,n_var)
real*8     :: res(n_var), res_jac__p(n_var, n_var), res_jac__n(n_var, n_var), res_jac__nn(n_var,n_var)
real*8     :: vsR, vsR_UR__p, vsR_UR__n, vsR_UR__nn, vsR_UZ__p, vsR_UZ__n, vsR_UZ__nn, vsR_Up__p, vsR_Up__n, vsR_Up__nn
real*8     :: vsZ, vsZ_UR__p, vsZ_UR__n, vsZ_UR__nn, vsZ_UZ__p, vsZ_UZ__n, vsZ_UZ__nn, vsZ_Up__p, vsZ_Up__n, vsZ_Up__nn
real*8     :: vsp, vsp_UR__p, vsp_UR__n, vsp_UR__nn, vsp_UZ__p, vsp_UZ__n, vsp_UZ__nn, vsp_Up__p, vsp_Up__n, vsp_Up__nn

! --- Switches for numerical stability of resistive and diamagnetic terms in AR and AZ equations
eta_ARAZ  = 0.d0  ! =0.0 to switch off resistive   terms for AR and AZ equations
tauIC_ARAZ= 0.d0  ! =0.0 to switch off diamagnetic terms for AR and AZ equations
if (eta_ARAZ_on  ) eta_ARAZ   = 1.d0 ! switched on by default
if (tauIC_ARAZ_on) tauIC_ARAZ = 1.d0 ! switched on by default

! --- Initialise
ELM_p  = 0.d0
ELM_n  = 0.d0
ELM_k  = 0.d0
ELM_kn = 0.d0
RHS_p  = 0.d0
RHS_k  = 0.d0
ELM    = 0.d0
RHS    = 0.d0
ELM_pnn= 0.d0

rhs_p_ij  = 0.d0
rhs_k_ij  = 0.d0
amat      = 0.d0
Pjac      = 0.d0
Qjac_p    = 0.d0
Qjac_k    = 0.d0
Qjac_n    = 0.d0
Qjac_kn   = 0.d0
Qjac_pnn  = 0.d0
Pvec_prev = 0.d0
Qvec_p    = 0.d0
Qvec_k    = 0.d0

! --- Implicit scheme
theta = time_evol_theta
zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)

! --- Do we need to use the FFT or non-FFT version?
if ( (i_tor_min == 1) .and. (i_tor_max == n_tor) ) then
  ! In case of global matrix construction:
  use_fft = n_tor > n_tor_fft_thresh
else
  ! In case of "direct construction" of harmonic matrix never FFT:
  use_fft = .false.
end if

if ( use_fft ) then
  ! In case of FFT, don't loop over toroidal harmonics:
  n_tor_start = 1
  n_tor_end   = 1
else
  n_tor_start = i_tor_min
  n_tor_end   = i_tor_max
end if

n_tor_local = n_tor_end - n_tor_start +1

! --- Toroidal basis functions
if (use_fft) then
  ! --- Not needed in case of FFT
  HHZ    = 1.d0
  HHZ_p  = 1.d0
  HHZ_pp = 1.d0
else
  ! --- Needed in case of non-FFT
  do in = 1,n_tor
    do mp=1,n_plane
      HHZ   (in,mp) = HZ   (in,mp)
      HHZ_p (in,mp) = HZ_p (in,mp)
      HHZ_pp(in,mp) = HZ_pp(in,mp)
    enddo
  enddo
endif

! --- RZ variables, Equations variables, and GS-Equilibrium variables
x_g  = 0.d0; x_s  = 0.d0; x_t  = 0.d0; x_ss = 0.d0; x_st = 0.d0; x_tt = 0.d0 
y_g  = 0.d0; y_s  = 0.d0; y_t  = 0.d0; y_ss = 0.d0; y_st = 0.d0; y_tt = 0.d0
eq_g = 0.d0; eq_s = 0.d0; eq_t = 0.d0; eq_p = 0.d0; eq_ss = 0.d0; eq_st = 0.d0; eq_tt = 0.d0
psi_axisym = 0.d0 ; psi_axisym_s = 0.d0 ; psi_axisym_t = 0.d0
eq_pp    = 0.d0   ; eq_sp    = 0.d0     ; eq_tp=0.d0
delta_g = 0.d0; delta_s = 0.d0; delta_t = 0.d0
Fprofile= 0.d0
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

        Fprofile  (ms,mt) = Fprofile  (ms,mt) + nodes(i)%Fprof_eq(j) * element%size(i,j) * H  (i,j,ms,mt)

        ! --- Equilibrium psi (n=0 only) for sources
        psi_axisym(ms,mt) = psi_axisym(ms,mt) + nodes(i)%values(1,j,var_A3) * element%size(i,j) * H(i,j,ms,mt)  * HZ(1,1)
        psi_axisym_s(ms,mt) = psi_axisym_s(ms,mt) + nodes(i)%values(1,j,var_A3) * element%size(i,j) * H_s(i,j,ms,mt)
        psi_axisym_t(ms,mt) = psi_axisym_t(ms,mt) + nodes(i)%values(1,j,var_A3) * element%size(i,j) * H_t(i,j,ms,mt)
      end do
    end do

    do ms=1, n_gauss
      do mt=1, n_gauss

        do k=1,n_eq_var

          do in=1,n_tor
            do mp=1,n_plane
              ! --- store variables
              eq_g(mp,k,ms,mt) = eq_g(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ(in,mp)
              eq_s(mp,k,ms,mt) = eq_s(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt)* HZ(in,mp)
              eq_t(mp,k,ms,mt) = eq_t(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt)* HZ(in,mp)
              eq_p(mp,k,ms,mt) = eq_p(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ_p(in,mp)

              eq_ss(mp,k,ms,mt) = eq_ss(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_ss(i,j,ms,mt)* HZ(in,mp)
              eq_st(mp,k,ms,mt) = eq_st(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_st(i,j,ms,mt)* HZ(in,mp)
              eq_tt(mp,k,ms,mt) = eq_tt(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_tt(i,j,ms,mt)* HZ(in,mp)


              eq_pp(mp,k,ms,mt) = eq_pp(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ_pp(in,mp)
              eq_sp(mp,k,ms,mt) = eq_sp(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt)* HZ_p(in,mp)
              eq_tp(mp,k,ms,mt) = eq_tp(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt)* HZ_p(in,mp)

              delta_g(mp,k,ms,mt) = delta_g(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H(i,j,ms,mt)   * HZ(in,mp)
              delta_s(mp,k,ms,mt) = delta_s(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt) * HZ(in,mp)
              delta_t(mp,k,ms,mt) = delta_t(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt) * HZ(in,mp)
            enddo

          enddo

        enddo

      enddo
    enddo
  enddo
enddo

! approximate estimate of the element length h_e
! needed for Shock capturing stabilzation
midp_edge1(:) =  0.5d0 * ( nodes(1)%x(1,1,:) + nodes(2)%x(1,1,:) )
midp_edge2(:) =  0.5d0 * ( nodes(2)%x(1,1,:) + nodes(3)%x(1,1,:) )
midp_edge3(:) =  0.5d0 * ( nodes(3)%x(1,1,:) + nodes(4)%x(1,1,:) )
midp_edge4(:) =  0.5d0 * ( nodes(4)%x(1,1,:) + nodes(1)%x(1,1,:) )

len1 = sqrt( (midp_edge1(1)-midp_edge3(1))**2 + (midp_edge1(2)-midp_edge3(2))**2)
len2 = sqrt( (midp_edge2(1)-midp_edge4(1))**2 + (midp_edge2(2)-midp_edge4(2))**2)
h_e = dmin1(len1, len2)

do mp = 1, n_plane
   do ms=1, n_gauss
   do mt=1, n_gauss
      wst  = wgauss(ms)*wgauss(mt)
      xjac = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
      R = x_g(ms,mt)

      AR0_p = eq_p(mp,var_AR,ms,mt)
      AR0_s = eq_s(mp,var_AR,ms,mt)
      AR0_t = eq_t(mp,var_AR,ms,mt)
      AR0_R = (   y_t(ms,mt) * AR0_s  - y_s(ms,mt) * AR0_t ) / xjac
      AR0_Z = ( - x_t(ms,mt) * AR0_s  + x_s(ms,mt) * AR0_t ) / xjac

      AZ0_p = eq_p(mp,var_AZ,ms,mt)
      AZ0_s = eq_s(mp,var_AZ,ms,mt)
      AZ0_t = eq_t(mp,var_AZ,ms,mt)
      AZ0_R = (   y_t(ms,mt) * AZ0_s  - y_s(ms,mt) * AZ0_t ) / xjac
      AZ0_Z = ( - x_t(ms,mt) * AZ0_s  + x_s(ms,mt) * AZ0_t ) / xjac

      A30_p = eq_p(mp,var_A3,ms,mt)
      A30_s = eq_s(mp,var_A3,ms,mt)
      A30_t = eq_t(mp,var_A3,ms,mt)
      A30_R = (   y_t(ms,mt) * A30_s  - y_s(ms,mt) * A30_t ) / xjac
      A30_Z = ( - x_t(ms,mt) * A30_s  + x_s(ms,mt) * A30_t ) / xjac

      BR0 = ( A30_Z - AZ0_p )/ R
      BZ0 = ( AR0_p - A30_R )/ R
      Bp0 = ( AZ0_R - AR0_Z )    + Fprofile(ms,mt) / R

      BB2 = Bp0**2 + BR0**2 + BZ0**2

      UR0    = eq_g(mp,var_UR,ms,mt)
      UZ0    = eq_g(mp,var_UZ,ms,mt)
      Up0    = eq_g(mp,var_Up,ms,mt)
      rho0   = eq_g(mp,var_rho,ms,mt)
      if(with_TiTe)then
        T0     = eq_g(mp,var_Ti,ms,mt) + eq_g(mp,var_Te,ms,mt)
      else
        T0     = eq_g(mp,var_T,ms,mt)
      endif
      p0    = rho0 * T0

      speed(mp,ms,mt) = sqrt(abs((gamma*p0 + BB2)/dmax1(rho0, 1d-3) )) + sqrt(UR0*UR0 + UZ0*UZ0 + Up0*Up0)
  enddo
  enddo
enddo
tscale = h_e/maxval(speed(:,:,:))

! --- Sources
! --- Note about the current sources:
! --- The toroidal current source can be taken from the routine current.f90, as usual.
! --- The JR and JZ current sources, however, need to be calculated using the initial Grad-Shafranov equilibrium
! --- At t=0, with GS equilibrium, we have:
! --- JR = + psi_Z * dF_dpsi / R = + (psi_bnd_init - psi_axis_init) * psi_norm_Z * dF_dpsi / R
! --- JZ = - psi_R * dF_dpsi / R = - (psi_bnd_init - psi_axis_init) * psi_norm_R * dF_dpsi / R
! --- Thus, these are our current sources as a funcion of psi_norm. Now, at any time, the psi-map will change
! --- And so denormalising psi_norm again, we get:
! --- JR = + (psi_bnd_init - psi_axis_init) / (psi_bnd - psi_axis) * psi_Z * dF_dpsi / R
! --- JZ = - (psi_bnd_init - psi_axis_init) / (psi_bnd - psi_axis) * psi_R * dF_dpsi / R
current_source_JR = 0.d0
current_source_JZ = 0.d0
current_source_Jp = 0.d0
particle_source   = 0.d0
heat_source_i     = 0.d0
heat_source_e     = 0.d0
heat_source       = 0.d0
V_source          = 0.d0
dV_dpsi_source    = 0.d0
dV_dz_source      = 0.d0
dF_dpsi           = 0.d0
do ms=1, n_gauss
  do mt=1, n_gauss
    ! --- These are just temporary, only for the sources (they are recalculated afterwards at each n_plane)
    R     = x_g(ms,mt)
    Z     = y_g(ms,mt)
    xjac  = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
    ! --- This will be used in the main loop!
    psi_axisym_R(ms,mt) = (   y_t(ms,mt) * psi_axisym_s(ms,mt)  - y_s(ms,mt) * psi_axisym_t(ms,mt) ) / xjac
    psi_axisym_Z(ms,mt) = ( - x_t(ms,mt) * psi_axisym_s(ms,mt)  + x_s(ms,mt) * psi_axisym_t(ms,mt) ) / xjac
    ! --- These are just temporary, only for the sources (they are recalculated afterwards at each n_plane)
    A30   = eq_g(1,var_A3,ms,mt)
    A30_s = eq_s(1,var_A3,ms,mt)
    A30_t = eq_t(1,var_A3,ms,mt)
    A30_R = (   y_t(ms,mt) * A30_s  - y_s(ms,mt) * A30_t ) / xjac
    A30_Z = ( - x_t(ms,mt) * A30_s  + x_s(ms,mt) * A30_t ) / xjac
    ! --- The dF_dpsi function calculated on time-dependent psi_norm
    ! --- Note: Fprof is be taken from the node values (cleaner)
    call F_profile(xpoint2, xcase2, Z, Z_xpoint, psi_axisym(ms,mt), psi_axis, psi_bnd, &
                   Fprof_time_dep,dF_dpsi(ms,mt) ,dF_dz      ,dF_dpsi2 ,dF_dz2      ,dF_dpsi_dz , &
                   zFFprime ,dFFprime_dpsi,dFFprime_dz,dFFprime_dpsi2,dFFprime_dz2,dFFprime_dpsi_dz)
    if (keep_current_prof) then
      ! --- Toroidal current source. Historically JOREK uses a negative current, so we need to reverse it.
      call current(xpoint2, xcase2, R,Z, Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd,current_source_Jp(ms,mt))
      current_source_Jp(ms,mt) = - current_source_Jp(ms,mt)
      ! --- Poloidal current sources
      current_source_JR(ms,mt) = + (ES%psi_bnd_init - ES%psi_axis_init) / (psi_bnd - psi_axis) * psi_axisym_Z(ms,mt) * dF_dpsi(ms,mt) / R
      current_source_JZ(ms,mt) = - (ES%psi_bnd_init - ES%psi_axis_init) / (psi_bnd - psi_axis) * psi_axisym_R(ms,mt) * dF_dpsi(ms,mt) / R
      if (eta_ARAZ_simple) then
        current_source_JR(ms,mt) = 0.d0
        current_source_JZ(ms,mt) = 0.d0
      endif
    endif
    if ( with_TiTe ) then
      call sources_TiTe(xpoint2, xcase2, Z, Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd,particle_source(ms,mt),heat_source_i(ms,mt),heat_source_e(ms,mt))
    else
      call sources_T(xpoint2, xcase2, Z, Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd,particle_source(ms,mt),heat_source(ms,mt))
    endif      
    ! --- Bootstrap current 
    if (bootstrap) then
      if (with_TiTe) then            
        Ti0    = eq_g(1,var_Ti,ms,mt)
        Ti0_s  = eq_s(1,var_Ti,ms,mt)
        Ti0_t  = eq_t(1,var_Ti,ms,mt)
        Ti0_R  = (   y_t(ms,mt) * Ti0_s  - y_s(ms,mt) * Ti0_t ) / xjac
        Ti0_Z  = ( - x_t(ms,mt) * Ti0_s  + x_s(ms,mt) * Ti0_t ) / xjac
        Te0    = eq_g(1,var_Te,ms,mt)
        Te0_s  = eq_s(1,var_Te,ms,mt)
        Te0_t  = eq_t(1,var_Te,ms,mt)
        Te0_R  = (   y_t(ms,mt) * Te0_s  - y_s(ms,mt) * Te0_t ) / xjac
        Te0_Z  = ( - x_t(ms,mt) * Te0_s  + x_s(ms,mt) * Te0_t ) / xjac
        Rho0   = eq_g(1,var_rho,ms,mt)
        Rho0_s = eq_s(1,var_rho,ms,mt)
        Rho0_t = eq_t(1,var_rho,ms,mt)
        Rho0_R = (   y_t(ms,mt) * rho0_s  - y_s(ms,mt) * rho0_t ) / xjac
        Rho0_Z = ( - x_t(ms,mt) * rho0_s  + x_s(ms,mt) * rho0_t ) / xjac
        call temperature_i(xpoint2, xcase2, y_g(ms,mt), Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd, &
                           Ti_initial (ms,mt),dTi_dpsi,dTi_dz,dTi_dpsi2,dTi_dz2,dTi_dpsi_dz,dTi_dpsi3,dTi_dpsi_dz2, dTi_dpsi2_dz)
        call temperature_e(xpoint2, xcase2, y_g(ms,mt), Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd, &
                           Te_initial (ms,mt),dTe_dpsi,dTe_dz,dTe_dpsi2,dTe_dz2,dTe_dpsi_dz,dTe_dpsi3,dTe_dpsi_dz2, dTe_dpsi2_dz)
      else
        T0     = eq_g(1,var_T,ms,mt)
        T0_s   = eq_s(1,var_T,ms,mt)
        T0_t   = eq_t(1,var_T,ms,mt)
        T0_R   = (   y_t(ms,mt) * T0_s  - y_s(ms,mt) * T0_t ) / xjac
        T0_Z   = ( - x_t(ms,mt) * T0_s  + x_s(ms,mt) * T0_t ) / xjac
        rho0   = eq_g(1,var_rho,ms,mt)
        rho0_s = eq_s(1,var_rho,ms,mt)
        rho0_t = eq_t(1,var_rho,ms,mt)
        rho0_R = (   y_t(ms,mt) * rho0_s  - y_s(ms,mt) * rho0_t ) / xjac
        rho0_Z = ( - x_t(ms,mt) * rho0_s  + x_s(ms,mt) * rho0_t ) / xjac
        ! --- Full Sauter formula
        Ti0   = T0   / 2.d0 ; Te0   = T0   / 2.d0
        Ti0_R = T0_R / 2.d0 ; Te0_R = T0_R / 2.d0
        Ti0_Z = T0_Z / 2.d0 ; Te0_Z = T0_Z / 2.d0              
        call temperature(xpoint2, xcase2, y_g(ms,mt), Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd, &
                         T_initial  (ms,mt),dT_dpsi,dT_dz,dT_dpsi2,dT_dz2,dT_dpsi_dz,dT_dpsi3,dT_dpsi_dz2, dT_dpsi2_dz)
      endif      
      call bootstrap_current(R, Z,                                                        &
                             R_axis,   Z_axis,   psi_axis,                                &
                             R_xpoint, Z_xpoint, psi_bnd, psi_norm,                       &
                             psi_axisym(ms,mt), psi_axisym_R(ms,mt), psi_axisym_Z(ms,mt), &
                             rho0, rho0_R, rho0_Z,                                        &
                             Ti0,  Ti0_R,  Ti0_Z,                                         &
                             Te0,  Te0_R,  Te0_Z,                                         &
                             Jb)
      ! --- Full Sauter formula for initial profiles
      call density      (xpoint2, xcase2, Z, Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd, &
                         rho_initial(ms,mt),dn_dpsi,dn_dz,dn_dpsi2,dn_dz2,dn_dpsi_dz,dn_dpsi3,dn_dpsi_dz2, dn_dpsi2_dz)
      if ( with_TiTe ) then
        Ti0   = Ti_initial(ms,mt)
        Ti0_R = dTi_dpsi * psi_axisym_R(ms,mt)
        Ti0_Z = dTi_dpsi * psi_axisym_Z(ms,mt)
        Te0   = Te_initial(ms,mt)
        Te0_R = dTe_dpsi * psi_axisym_R(ms,mt)
        Te0_Z = dTe_dpsi * psi_axisym_Z(ms,mt)
        rho0   = rho_initial(ms,mt)
        rho0_R = dn_dpsi * psi_axisym_R(ms,mt)
        rho0_Z = dn_dpsi * psi_axisym_Z(ms,mt)              
      else
        Ti0   = T_initial(ms,mt)       / 2.d0
        Ti0_R = dT_dpsi * psi_axisym_R(ms,mt) / 2.d0
        Ti0_Z = dT_dpsi * psi_axisym_Z(ms,mt) / 2.d0
        Te0   = Ti0
        Te0_R = Ti0_R
        Te0_Z = Ti0_Z
        rho0   = rho_initial(ms,mt)
        rho0_R = dn_dpsi * psi_axisym_R(ms,mt)
        rho0_Z = dn_dpsi * psi_axisym_Z(ms,mt)              
      endif      
      call bootstrap_current(R, Z,                                                        &
                             R_axis,   Z_axis,   psi_axis,                                &
                             R_xpoint, Z_xpoint, psi_bnd, psi_norm,                       &
                             psi_axisym(ms,mt), psi_axisym_R(ms,mt), psi_axisym_Z(ms,mt), &
                             rho0, rho0_R, rho0_Z,                                        &
                             Ti0,  Ti0_R,  Ti0_Z,                                         &
                             Te0,  Te0_R,  Te0_Z,                                         &
                             Jb_0)
      ! --- Subtract the initial equilibrium part
      Jb = Jb - Jb_0
      ! --- Historically JOREK uses a negative current, so we need to reverse it.
      Jb = -Jb
      ! --- Add bootstrap to main current source
      current_source_Jp(ms,mt) = current_source_Jp(ms,mt) + Jb
    endif
    ! --- Neoclassical friction
    if ( NEO ) then 
      if (num_neo_file) then
        call neo_coef(xpoint2, xcase2, Z, Z_xpoint, psi_axisym(ms,mt),psi_axis,psi_bnd, amu_neo_prof(ms,mt), aki_neo_prof(ms,mt))
      else
        amu_neo_prof(ms,mt) = amu_neo_const
        aki_neo_prof(ms,mt) = aki_neo_const
      endif
      psi_norm = get_psi_n(psi_axisym(ms,mt), Z)
      if (psi_norm .gt. 0.995) amu_neo_prof(ms,mt) = 0.d0
      if (psi_norm .lt. 0.100) amu_neo_prof(ms,mt) = 0.d0
    endif
    ! --- Source of toroidal velocity
    if ( ( abs(V_0) .ge. 1.e-12 ) .or. ( num_rot ) ) then
      call velocity(xpoint2, xcase2, Z, Z_xpoint, psi_axisym(ms,mt), psi_axis, psi_bnd, &
                    V_source(ms,mt), dV_dpsi_source(ms,mt),dV_dz_source(ms,mt),         &
                    dV_dpsi2,dV_dz2,dV_dpsi_dz,dV_dpsi3,dV_dpsi_dz2, dV_dpsi2_dz)
    else
      V_source(ms,mt)       = 0.d0
      dV_dpsi_source(ms,mt) = 0.d0
      dV_dz_source(ms,mt)   = 0.d0
    endif

  enddo
enddo


! --- Main loops
do i=1,n_vertex_max
  do j=1,n_degrees
    ELM_p(:,:,1:n_var)  = 0
    ELM_n(:,:,1:n_var)  = 0
    ELM_k(:,:,1:n_var)  = 0
    ELM_kn(:,:,1:n_var) = 0

    do ms=1, n_gauss
      do mt=1, n_gauss

        wst = wgauss(ms)*wgauss(mt)

        xjac    = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
        xjac_R  = (x_ss(ms,mt)*y_t(ms,mt)**2 - y_ss(ms,mt)*x_t(ms,mt)*y_t(ms,mt) - 2.d0*x_st(ms,mt)*y_s(ms,mt)*y_t(ms,mt)   &
                + y_st(ms,mt)*(x_s(ms,mt)*y_t(ms,mt) + x_t(ms,mt)*y_s(ms,mt))                                               &
                + x_tt(ms,mt)*y_s(ms,mt)**2 - y_tt(ms,mt)*x_s(ms,mt)*y_s(ms,mt)) / xjac
        xjac_Z  = (y_tt(ms,mt)*x_s(ms,mt)**2 - x_tt(ms,mt)*y_s(ms,mt)*x_s(ms,mt) - 2.d0*y_st(ms,mt)*x_t(ms,mt)*x_s(ms,mt)   &
                + x_st(ms,mt)*(y_t(ms,mt)*x_s(ms,mt) + y_s(ms,mt)*x_t(ms,mt))                                               &
                + y_ss(ms,mt)*x_t(ms,mt)**2 - x_ss(ms,mt)*y_t(ms,mt)*x_t(ms,mt)) / xjac

        R = x_g(ms,mt)
        Z = y_g(ms,mt)

        do mp = 1, n_plane

          ! --- AR
          AR0   = eq_g(mp,var_AR,ms,mt)
          AR0_p = eq_p(mp,var_AR,ms,mt)
          AR0_s = eq_s(mp,var_AR,ms,mt)
          AR0_t = eq_t(mp,var_AR,ms,mt)
          AR0_R = (   y_t(ms,mt) * AR0_s  - y_s(ms,mt) * AR0_t ) / xjac
          AR0_Z = ( - x_t(ms,mt) * AR0_s  + x_s(ms,mt) * AR0_t ) / xjac
          AR0_ss = eq_ss(mp,var_AR,ms,mt)
          AR0_st = eq_st(mp,var_AR,ms,mt)
          AR0_tt = eq_tt(mp,var_AR,ms,mt)
          AR0_RR = (AR0_ss * y_t(ms,mt)**2 - 2.d0*AR0_st * y_s(ms,mt)*y_t(ms,mt) + AR0_tt * y_s(ms,mt)**2 &
                 + AR0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) ) &
                 + AR0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                 - xjac_R * (AR0_s* y_t(ms,mt) - AR0_t * y_s(ms,mt))  / xjac**2
          AR0_ZZ = (AR0_ss * x_t(ms,mt)**2 - 2.d0*AR0_st * x_s(ms,mt)*x_t(ms,mt) + AR0_tt * x_s(ms,mt)**2 &
                 + AR0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) ) &
                 + AR0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) ) / xjac**2             &
                 - xjac_Z * (- AR0_s * x_t(ms,mt) + AR0_t * x_s(ms,mt) )  / xjac**2

          AR0_sp = eq_sp(mp,var_AR,ms,mt)
          AR0_tp = eq_tp(mp,var_AR,ms,mt)
          AR0_pp = eq_pp(mp,var_AR,ms,mt)
          AR0_Rp = (   y_t(ms,mt) * AR0_sp  - y_s(ms,mt) * AR0_tp ) / xjac
          AR0_Zp = ( - x_t(ms,mt) * AR0_sp  + x_s(ms,mt) * AR0_tp ) / xjac
          AR0_RZ = (- AR0_ss * y_t(ms,mt)*x_t(ms,mt) - AR0_tt * x_s(ms,mt)*y_s(ms,mt) &
                 + AR0_st * (y_s(ms,mt)*x_t(ms,mt)  + y_t(ms,mt)*x_s(ms,mt)  ) &
                 - AR0_s  * (x_st(ms,mt)*y_t(ms,mt) - x_tt(ms,mt)*y_s(ms,mt) ) &
                 - AR0_t * (x_st(ms,mt)*y_s(ms,mt)  - x_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                 - xjac_R * (- AR0_s * x_t(ms,mt) + AR0_t * x_s(ms,mt) )   / xjac**2

          ! --- AZ
          AZ0   = eq_g(mp,var_AZ,ms,mt)
          AZ0_p = eq_p(mp,var_AZ,ms,mt)
          AZ0_s = eq_s(mp,var_AZ,ms,mt)
          AZ0_t = eq_t(mp,var_AZ,ms,mt)
          AZ0_R = (   y_t(ms,mt) * AZ0_s  - y_s(ms,mt) * AZ0_t ) / xjac
          AZ0_Z = ( - x_t(ms,mt) * AZ0_s  + x_s(ms,mt) * AZ0_t ) / xjac
          AZ0_ss = eq_ss(mp,var_AZ,ms,mt)
          AZ0_st = eq_st(mp,var_AZ,ms,mt)
          AZ0_tt = eq_tt(mp,var_AZ,ms,mt)
          AZ0_RR = (AZ0_ss * y_t(ms,mt)**2 - 2.d0*AZ0_st * y_s(ms,mt)*y_t(ms,mt) + AZ0_tt * y_s(ms,mt)**2 &
                 + AZ0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) ) &
                 + AZ0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                 - xjac_R * (AZ0_s* y_t(ms,mt) - AZ0_t * y_s(ms,mt))  / xjac**2
          AZ0_ZZ = (AZ0_ss * x_t(ms,mt)**2 - 2.d0*AZ0_st * x_s(ms,mt)*x_t(ms,mt) + AZ0_tt * x_s(ms,mt)**2 &
                 + AZ0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) ) &
                 + AZ0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) ) / xjac**2             &
                 - xjac_Z * (- AZ0_s * x_t(ms,mt) + AZ0_t * x_s(ms,mt) )  / xjac**2

          AZ0_sp = eq_sp(mp,var_AZ,ms,mt)
          AZ0_tp = eq_tp(mp,var_AZ,ms,mt)
          AZ0_pp = eq_pp(mp,var_AZ,ms,mt)
          AZ0_Rp = (   y_t(ms,mt) * AZ0_sp  - y_s(ms,mt) * AZ0_tp ) / xjac
          AZ0_Zp = ( - x_t(ms,mt) * AZ0_sp  + x_s(ms,mt) * AZ0_tp ) / xjac
          AZ0_RZ = (- AZ0_ss * y_t(ms,mt)*x_t(ms,mt) - AZ0_tt * x_s(ms,mt)*y_s(ms,mt) &
                 + AZ0_st * (y_s(ms,mt)*x_t(ms,mt)  + y_t(ms,mt)*x_s(ms,mt)  ) &
                 - AZ0_s  * (x_st(ms,mt)*y_t(ms,mt) - x_tt(ms,mt)*y_s(ms,mt) ) &
                 - AZ0_t * (x_st(ms,mt)*y_s(ms,mt)  - x_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                 - xjac_R * (- AZ0_s * x_t(ms,mt) + AZ0_t * x_s(ms,mt) )   / xjac**2

          ! --- A3:=psi is defined as: A = ... + A03 * grad(phi)
          ! --- as opposed to the magnetic and velocity fieds that are defined as
          ! --- B = ... + Bp * e_phi             and     V = ... + Vp * e_phi       ie.
          ! --- B = ... + Bp * R * grad(phi)     and     V = ... + Vp * R * grad(phi)
          A30   = eq_g(mp,var_A3,ms,mt)
          A30_p = eq_p(mp,var_A3,ms,mt)
          A30_s = eq_s(mp,var_A3,ms,mt)
          A30_t = eq_t(mp,var_A3,ms,mt)
          A30_R = (   y_t(ms,mt) * A30_s  - y_s(ms,mt) * A30_t ) / xjac
          A30_Z = ( - x_t(ms,mt) * A30_s  + x_s(ms,mt) * A30_t ) / xjac
          A30_ss = eq_ss(mp,var_A3,ms,mt)
          A30_st = eq_st(mp,var_A3,ms,mt)
          A30_tt = eq_tt(mp,var_A3,ms,mt)
          A30_RR = (A30_ss * y_t(ms,mt)**2 - 2.d0*A30_st * y_s(ms,mt)*y_t(ms,mt) + A30_tt * y_s(ms,mt)**2 &
                 + A30_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) ) &
                 + A30_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                 - xjac_R * (A30_s* y_t(ms,mt) - A30_t * y_s(ms,mt))  / xjac**2
          A30_ZZ = (A30_ss * x_t(ms,mt)**2 - 2.d0*A30_st * x_s(ms,mt)*x_t(ms,mt) + A30_tt * x_s(ms,mt)**2 &
                 + A30_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) ) &
                 + A30_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) ) / xjac**2             &
                 - xjac_Z * (- A30_s * x_t(ms,mt) + A30_t * x_s(ms,mt) )  / xjac**2

          A30_sp = eq_sp(mp,var_A3,ms,mt)
          A30_tp = eq_tp(mp,var_A3,ms,mt)
          A30_pp = eq_pp(mp,var_A3,ms,mt)
          A30_Rp = (   y_t(ms,mt) * A30_sp  - y_s(ms,mt) * A30_tp ) / xjac
          A30_Zp = ( - x_t(ms,mt) * A30_sp  + x_s(ms,mt) * A30_tp ) / xjac
          A30_RZ = (- A30_ss * y_t(ms,mt)*x_t(ms,mt) - A30_tt * x_s(ms,mt)*y_s(ms,mt)                     &
                 + A30_st * (y_s(ms,mt)*x_t(ms,mt)  + y_t(ms,mt)*x_s(ms,mt)  ) &
                 - A30_s  * (x_st(ms,mt)*y_t(ms,mt) - x_tt(ms,mt)*y_s(ms,mt) ) &
                 - A30_t * (x_st(ms,mt)*y_s(ms,mt)  - x_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                 - xjac_R * (- A30_s * x_t(ms,mt) + A30_t * x_s(ms,mt) )   / xjac**2

          ! --- UR
          UR0   = eq_g(mp,var_UR,ms,mt)
          UR0_p = eq_p(mp,var_UR,ms,mt)
          UR0_s = eq_s(mp,var_UR,ms,mt)
          UR0_t = eq_t(mp,var_UR,ms,mt)
          UR0_R = (   y_t(ms,mt) * UR0_s  - y_s(ms,mt) * UR0_t ) / xjac
          UR0_Z = ( - x_t(ms,mt) * UR0_s  + x_s(ms,mt) * UR0_t ) / xjac
          UR0_ss = eq_ss(mp,var_UR,ms,mt)
          UR0_st = eq_st(mp,var_UR,ms,mt)
          UR0_tt = eq_tt(mp,var_UR,ms,mt)
          UR0_RR =  (   UR0_ss * y_t(ms,mt)**2 - 2.d0*UR0_st * y_s(ms,mt)*y_t(ms,mt)              &
                      + UR0_tt * y_s(ms,mt)**2                                                    &
                      + UR0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                      + UR0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                      - UR0_R * xjac_R / xjac
          UR0_ZZ =  (   UR0_ss * x_t(ms,mt)**2 - 2.d0*UR0_st * x_s(ms,mt)*x_t(ms,mt)              &
                      + UR0_tt * x_s(ms,mt)**2                                                    &
                      + UR0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                      + UR0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                      - UR0_Z * xjac_Z / xjac
          UR0_pp = eq_pp(mp,var_UR,ms,mt)

          ! --- UZ
          UZ0   = eq_g(mp,var_UZ,ms,mt)
          UZ0_p = eq_p(mp,var_UZ,ms,mt)
          UZ0_s = eq_s(mp,var_UZ,ms,mt)
          UZ0_t = eq_t(mp,var_UZ,ms,mt)
          UZ0_R = (   y_t(ms,mt) * UZ0_s  - y_s(ms,mt) * UZ0_t ) / xjac
          UZ0_Z = ( - x_t(ms,mt) * UZ0_s  + x_s(ms,mt) * UZ0_t ) / xjac
          UZ0_ss = eq_ss(mp,var_UZ,ms,mt)
          UZ0_st = eq_st(mp,var_UZ,ms,mt)
          UZ0_tt = eq_tt(mp,var_UZ,ms,mt)
          UZ0_RR =  (   UZ0_ss * y_t(ms,mt)**2 - 2.d0*UZ0_st * y_s(ms,mt)*y_t(ms,mt)              &
                      + UZ0_tt * y_s(ms,mt)**2                                                    &
                      + UZ0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                      + UZ0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                      - UZ0_R * xjac_R / xjac
          UZ0_ZZ =  (   UZ0_ss * x_t(ms,mt)**2 - 2.d0*UZ0_st * x_s(ms,mt)*x_t(ms,mt)              &
                      + UZ0_tt * x_s(ms,mt)**2                                                    &
                      + UZ0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                      + UZ0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                      - UZ0_Z * xjac_Z / xjac
          UZ0_pp = eq_pp(mp,var_UZ,ms,mt)


          ! --- Up is defined u0_phi : V = .. + Up0 * e_phi (physical component)
          Up0   = eq_g(mp,var_Up,ms,mt)
          Up0_p = eq_p(mp,var_Up,ms,mt)
          Up0_s = eq_s(mp,var_Up,ms,mt)
          Up0_t = eq_t(mp,var_Up,ms,mt)
          Up0_R = (   y_t(ms,mt) * Up0_s  - y_s(ms,mt) * Up0_t ) / xjac
          Up0_Z = ( - x_t(ms,mt) * Up0_s  + x_s(ms,mt) * Up0_t ) / xjac
          Up0_ss = eq_ss(mp,var_Up,ms,mt)
          Up0_st = eq_st(mp,var_Up,ms,mt)
          Up0_tt = eq_tt(mp,var_Up,ms,mt)
          Up0_RR =  (   Up0_ss * y_t(ms,mt)**2 - 2.d0*Up0_st * y_s(ms,mt)*y_t(ms,mt)              &
                      + Up0_tt * y_s(ms,mt)**2                                                    &
                      + Up0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                      + Up0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                      - Up0_R * xjac_R / xjac
          Up0_ZZ =  (   Up0_ss * x_t(ms,mt)**2 - 2.d0*Up0_st * x_s(ms,mt)*x_t(ms,mt)              &
                      + Up0_tt * x_s(ms,mt)**2                                                    &
                      + Up0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                      + Up0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                      - Up0_Z * xjac_Z / xjac
          Up0_pp = eq_pp(mp,var_Up,ms,mt)

          ! --- rho
          rho0      = eq_g(mp,var_rho,ms,mt)
          rho0_corr = max(rho0,1.d-12)!corr_neg_dens1(rho0)
          drho0_corr_dn = 0.d0!dcorr_neg_dens_drho(rho0)
          rho0_p    = eq_p(mp,var_rho,ms,mt)
          rho0_s    = eq_s(mp,var_rho,ms,mt)
          rho0_t    = eq_t(mp,var_rho,ms,mt)
          rho0_R    = (   y_t(ms,mt) * rho0_s  - y_s(ms,mt) * rho0_t ) / xjac
          rho0_Z    = ( - x_t(ms,mt) * rho0_s  + x_s(ms,mt) * rho0_t ) / xjac
          rho0_ss   = eq_ss(mp,var_rho,ms,mt)
          rho0_st   = eq_st(mp,var_rho,ms,mt)
          rho0_tt   = eq_tt(mp,var_rho,ms,mt)
          rho0_RR   = ( rho0_ss * y_t(ms,mt)**2 - 2.d0*rho0_st * y_s(ms,mt)*y_t(ms,mt)              &
                      + rho0_tt * y_s(ms,mt)**2 &
                      + rho0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                      + rho0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                      - rho0_R * xjac_R / xjac
          rho0_ZZ   = ( rho0_ss * x_t(ms,mt)**2 - 2.d0*rho0_st * x_s(ms,mt)*x_t(ms,mt)              &
                      + rho0_tt * x_s(ms,mt)**2 &
                      + rho0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                      + rho0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                      - rho0_Z * xjac_Z / xjac
          rho0_pp = eq_pp(mp,var_rho,ms,mt)

          ! --- T
          if(with_TiTe)then
            Ti0      = eq_g(mp,var_Ti,ms,mt)
            Ti0_corr = max(Ti0,1.d-12)!corr_neg_temp1(Ti0)
            dTi0_corr_dT = 0.d0 !dcorr_neg_temp_dT(Ti0) ! Improve the correction
            Ti0_p    = eq_p(mp,var_Ti,ms,mt)
            Ti0_s    = eq_s(mp,var_Ti,ms,mt)
            Ti0_t    = eq_t(mp,var_Ti,ms,mt)
            Ti0_R    = (   y_t(ms,mt) * Ti0_s  - y_s(ms,mt) * Ti0_t ) / xjac
            Ti0_Z    = ( - x_t(ms,mt) * Ti0_s  + x_s(ms,mt) * Ti0_t ) / xjac
            Ti0_ss   = eq_ss(mp,var_Ti,ms,mt)
            Ti0_st   = eq_st(mp,var_Ti,ms,mt)
            Ti0_tt   = eq_tt(mp,var_Ti,ms,mt)
            Ti0_RR   = ( Ti0_ss * y_t(ms,mt)**2 - 2.d0*Ti0_st * y_s(ms,mt)*y_t(ms,mt)              &
                         + Ti0_tt * y_s(ms,mt)**2 &
                         + Ti0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                         + Ti0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                         - Ti0_R * xjac_R / xjac
            Ti0_ZZ   = ( Ti0_ss * x_t(ms,mt)**2 - 2.d0*Ti0_st * x_s(ms,mt)*x_t(ms,mt)              &
                         + Ti0_tt * x_s(ms,mt)**2 &
                         + Ti0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                         + Ti0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                         - Ti0_Z * xjac_Z / xjac
            Ti0_pp = eq_pp(mp,var_Ti,ms,mt)

            Te0      = eq_g(mp,var_Te,ms,mt)
            Te0_corr = max(Te0,1.d-12)!corr_neg_temp1(Te0)
            dTe0_corr_dT = 0.d0 !dcorr_neg_temp_dT(Te0) ! Improve the correction
            Te0_p    = eq_p(mp,var_Te,ms,mt)
            Te0_s    = eq_s(mp,var_Te,ms,mt)
            Te0_t    = eq_t(mp,var_Te,ms,mt)
            Te0_R    = (   y_t(ms,mt) * Te0_s  - y_s(ms,mt) * Te0_t ) / xjac
            Te0_Z    = ( - x_t(ms,mt) * Te0_s  + x_s(ms,mt) * Te0_t ) / xjac
            Te0_ss   = eq_ss(mp,var_Te,ms,mt)
            Te0_st   = eq_st(mp,var_Te,ms,mt)
            Te0_tt   = eq_tt(mp,var_Te,ms,mt)
            Te0_RR   = ( Te0_ss * y_t(ms,mt)**2 - 2.d0*Te0_st * y_s(ms,mt)*y_t(ms,mt)              &
                         + Te0_tt * y_s(ms,mt)**2 &
                         + Te0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                         + Te0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                         - Te0_R * xjac_R / xjac
            Te0_ZZ   = ( Te0_ss * x_t(ms,mt)**2 - 2.d0*Te0_st * x_s(ms,mt)*x_t(ms,mt)              &
                         + Te0_tt * x_s(ms,mt)**2 &
                         + Te0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                         + Te0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                         - Te0_Z * xjac_Z / xjac
            Te0_pp = eq_pp(mp,var_Te,ms,mt)

            T0          = (Ti0+Te0)
            T0_corr     = max(T0,1.d-12)!corr_neg_temp1(T0)
            dT0_corr_dT = 1.d0
            T0_p        = (Ti0_p +Te0_p ) 
            T0_s        = (Ti0_s +Te0_s ) 
            T0_t        = (Ti0_t +Te0_t ) 
            T0_R        = (Ti0_R +Te0_R ) 
            T0_Z        = (Ti0_Z +Te0_Z ) 
            T0_ss       = (Ti0_ss+Te0_ss) 
            T0_st       = (Ti0_st+Te0_st) 
            T0_tt       = (Ti0_tt+Te0_tt) 
            T0_RR       = (Ti0_RR+Te0_RR) 
            T0_ZZ       = (Ti0_ZZ+Te0_ZZ) 
            T0_pp       = (Ti0_pp+Te0_pp)
     
            ! ---Temperature parameters used for general T-dependent functions (eta, visco, etc)
            T_or_Te          = Te0
            T_or_Te_corr     = Te0_corr
            T_or_Te_0        = Te_0
            dT_or_Te_corr_dT = dTe0_corr_dT
                 
          else  ! with_TiTe

            T0      = eq_g(mp,var_T,ms,mt)
            T0_corr = max(T0,1.d-12)
            dT0_corr_dT = 1.d0
            T0_p    = eq_p(mp,var_T,ms,mt)
            T0_s    = eq_s(mp,var_T,ms,mt)
            T0_t    = eq_t(mp,var_T,ms,mt)
            T0_R    = (   y_t(ms,mt) * T0_s  - y_s(ms,mt) * T0_t ) / xjac
            T0_Z    = ( - x_t(ms,mt) * T0_s  + x_s(ms,mt) * T0_t ) / xjac
            T0_ss   = eq_ss(mp,var_T,ms,mt)
            T0_st   = eq_st(mp,var_T,ms,mt)
            T0_tt   = eq_tt(mp,var_T,ms,mt)
            T0_RR   = ( T0_ss * y_t(ms,mt)**2 - 2.d0*T0_st * y_s(ms,mt)*y_t(ms,mt)              &
                         + T0_tt * y_s(ms,mt)**2 &
                         + T0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                         + T0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                         - T0_R * xjac_R / xjac
            T0_ZZ   = ( T0_ss * x_t(ms,mt)**2 - 2.d0*T0_st * x_s(ms,mt)*x_t(ms,mt)              &
                         + T0_tt * x_s(ms,mt)**2 &
                         + T0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                         + T0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                         - T0_Z * xjac_Z / xjac
            T0_pp = eq_pp(mp,var_T,ms,mt)

            Ti0      = T0 / 2.d0
            Ti0_corr = T0_corr / 2.d0
            Ti0_p    = T0_p / 2.d0
            Ti0_s    = T0_s / 2.d0
            Ti0_t    = T0_t / 2.d0
            Ti0_R    = T0_R / 2.d0
            Ti0_Z    = T0_Z / 2.d0
            Ti0_ss   = T0_ss / 2.d0
            Ti0_st   = T0_st / 2.d0
            Ti0_tt   = T0_tt / 2.d0
            Ti0_RR   = T0_RR / 2.d0
            Ti0_ZZ   = T0_ZZ / 2.d0
            Ti0_pp   = T0_pp / 2.d0

            dTi0_corr_dT = 1.d0

            Te0      = Ti0
            Te0_corr = Ti0_corr
            Te0_p    = Ti0_p
            Te0_s    = Ti0_s
            Te0_t    = Ti0_t
            Te0_R    = Ti0_R
            Te0_Z    = Ti0_Z
            Te0_ss   = Ti0_ss
            Te0_st   = Ti0_st
            Te0_tt   = Ti0_tt
            Te0_RR   = Ti0_RR
            Te0_ZZ   = Ti0_ZZ
            Te0_pp   = Ti0_pp

            dTe0_corr_dT = dTi0_corr_dT

            ! --- Temperature parameters used for general T-dependent functions
            ! (eta, visco, etc)
            T_or_Te          = T0
            T_or_Te_corr     = T0_corr
            T_or_Te_0        = T_0
            dT_or_Te_corr_dT = dT0_corr_dT

          endif
           
          rhon0      = 0.d0
          rhon0_corr = 0.d0
          rhon0_p    = 0.d0
          rhon0_s    = 0.d0
          rhon0_t    = 0.d0
          rhon0_R    = 0.d0
          rhon0_Z    = 0.d0
          rhon0_ss   = 0.d0
          rhon0_st   = 0.d0
          rhon0_tt   = 0.d0
          rhon0_RR   = 0.d0
          rhon0_ZZ   = 0.d0
          rhon0_pp   = 0.d0
          
          ! --- rho neutrals
          if (with_neutrals) then
            rhon0      = eq_g(mp,var_rhon,ms,mt)
            rhon0_corr = max(rhon0,1.d-12)!corr_neg_dens1(rho0)
            rhon0_p    = eq_p(mp,var_rhon,ms,mt)
            rhon0_s    = eq_s(mp,var_rhon,ms,mt)
            rhon0_t    = eq_t(mp,var_rhon,ms,mt)
            rhon0_R    = (   y_t(ms,mt) * rhon0_s  - y_s(ms,mt) * rhon0_t ) / xjac
            rhon0_Z    = ( - x_t(ms,mt) * rhon0_s  + x_s(ms,mt) * rhon0_t ) / xjac
            rhon0_ss   = eq_ss(mp,var_rhon,ms,mt)
            rhon0_st   = eq_st(mp,var_rhon,ms,mt)
            rhon0_tt   = eq_tt(mp,var_rhon,ms,mt)
            rhon0_RR   = ( rhon0_ss * y_t(ms,mt)**2 - 2.d0*rhon0_st * y_s(ms,mt)*y_t(ms,mt)              &
                         + rhon0_tt * y_s(ms,mt)**2 &
                         + rhon0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                         + rhon0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                         - rhon0_R * xjac_R / xjac
            rhon0_ZZ   = ( rhon0_ss * x_t(ms,mt)**2 - 2.d0*rhon0_st * x_s(ms,mt)*x_t(ms,mt)              &
                         + rhon0_tt * x_s(ms,mt)**2 &
                         + rhon0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                         + rhon0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                         - rhon0_Z * xjac_Z / xjac
            rhon0_pp   = eq_pp(mp,var_rhon,ms,mt)
          endif

          rhoimp0      = 0.d0
          rhoimp0_corr = 0.d0
          rhoimp0_p    = 0.d0
          rhoimp0_s    = 0.d0
          rhoimp0_t    = 0.d0
          rhoimp0_R    = 0.d0
          rhoimp0_Z    = 0.d0
          rhoimp0_ss   = 0.d0
          rhoimp0_st   = 0.d0
          rhoimp0_tt   = 0.d0
          rhoimp0_RR   = 0.d0
          rhoimp0_ZZ   = 0.d0
          rhoimp0_pp   = 0.d0
          drhoimp0_corr_dn = 0.d0
          
          if (with_impurities) then
            rhoimp0      = eq_g(mp,var_rhoimp,ms,mt)
            rhoimp0_corr = max(rhoimp0,1.d-12)
            rhoimp0_p    = eq_p(mp,var_rhoimp,ms,mt)
            rhoimp0_s    = eq_s(mp,var_rhoimp,ms,mt)
            rhoimp0_t    = eq_t(mp,var_rhoimp,ms,mt)
            rhoimp0_R    = (   y_t(ms,mt) * rhoimp0_s  - y_s(ms,mt) * rhoimp0_t ) / xjac
            rhoimp0_Z    = ( - x_t(ms,mt) * rhoimp0_s  + x_s(ms,mt) * rhoimp0_t ) / xjac
            rhoimp0_ss   = eq_ss(mp,var_rhoimp,ms,mt)
            rhoimp0_st   = eq_st(mp,var_rhoimp,ms,mt)
            rhoimp0_tt   = eq_tt(mp,var_rhoimp,ms,mt)
            rhoimp0_RR   = ( rhoimp0_ss * y_t(ms,mt)**2 - 2.d0*rhoimp0_st * y_s(ms,mt)*y_t(ms,mt)       &
                         + rhoimp0_tt * y_s(ms,mt)**2 &
                         + rhoimp0_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                         + rhoimp0_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                         - rhoimp0_R * xjac_R / xjac
            rhoimp0_ZZ   = ( rhoimp0_ss * x_t(ms,mt)**2 - 2.d0*rhoimp0_st * x_s(ms,mt)*x_t(ms,mt)              &
                         + rhoimp0_tt * x_s(ms,mt)**2 &
                         + rhoimp0_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                         + rhoimp0_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                         - rhoimp0_Z * xjac_Z / xjac
            rhoimp0_pp   = eq_pp(mp,var_rhoimp,ms,mt)
            drhoimp0_corr_dn = 0.d0 ! dcorr_neg_dens_drho(rhoimp0, (/ 0.d-5, 1.d-5 /))
          endif

          ! --- P
          if ( with_TiTe ) then          
            pi0      = rho0 * Ti0
            pi0_corr = rho0_corr * Ti0_corr
            pi0_R    = rho0_R * Ti0 + rho0 * Ti0_R
            pi0_Z    = rho0_Z * Ti0 + rho0 * Ti0_Z
            pi0_s    = rho0_s * Ti0 + rho0 * Ti0_s
            pi0_t    = rho0_t * Ti0 + rho0 * Ti0_t
            pi0_p    = rho0_p * Ti0 + rho0 * Ti0_p

            ! --- P
            pe0      = rho0 * Te0
            pe0_corr = rho0_corr * Te0_corr
            pe0_R    = rho0_R * Te0 + rho0 * Te0_R
            pe0_Z    = rho0_Z * Te0 + rho0 * Te0_Z
            pe0_s    = rho0_s * Te0 + rho0 * Te0_s
            pe0_t    = rho0_t * Te0 + rho0 * Te0_t
            pe0_p    = rho0_p * Te0 + rho0 * Te0_p

            ! --- P
            p0      = rho0 * (Ti0+Te0)
            p0_corr = rho0_corr * (Ti0_corr+Te0_corr)
            p0_R    = rho0_R * (Ti0+Te0) + rho0 * (Ti0_R+Te0_R)
            p0_Z    = rho0_Z * (Ti0+Te0) + rho0 * (Ti0_Z+Te0_Z)
            p0_s    = rho0_s * (Ti0+Te0) + rho0 * (Ti0_s+Te0_s)
            p0_t    = rho0_t * (Ti0+Te0) + rho0 * (Ti0_t+Te0_t)
            p0_p    = rho0_p * (Ti0+Te0) + rho0 * (Ti0_p+Te0_p)

          else ! with_TiTe

            p0      = rho0 * T0
            p0_corr = rho0_corr * T0_corr
            p0_R    = rho0_R * T0 + rho0 * T0_R
            p0_Z    = rho0_Z * T0 + rho0 * T0_Z
            p0_s    = rho0_s * T0 + rho0 * T0_s
            p0_t    = rho0_t * T0 + rho0 * T0_t
            p0_p    = rho0_p * T0 + rho0 * T0_p

            pi0      = 0.5d0 * p0
            pi0_corr = 0.5d0 * p0_corr
            pi0_R    = 0.5d0 * p0_R
            pi0_Z    = 0.5d0 * p0_Z
            pi0_s    = 0.5d0 * p0_s
            pi0_t    = 0.5d0 * p0_t
            pi0_p    = 0.5d0 * p0_p

            pe0      = pi0
            pe0_corr = pi0_corr
            pe0_R    = pi0_R
            pe0_Z    = pi0_Z
            pe0_s    = pi0_s
            pe0_t    = pi0_t
            pe0_p    = pi0_p

          endif

          ! --- psi_norm
          psi_norm = get_psi_n(psi_axisym(ms,mt), y_g(ms,mt))

          ! --- Diffusions
          D_prof   = get_dperp (psi_norm)
          if (with_impurities) then
            if (num_d_perp_imp) then
              D_prof_imp = get_dperp(psi_norm,num_d_prof_x=num_d_perp_x_imp,                          &
                                     num_d_prof_y=num_d_perp_y_imp,num_d_prof_len=num_d_perp_len_imp)
            else
              D_prof_imp = get_dperp(psi_norm,D_perp_sp=D_perp_imp)
            end if
          else
            D_prof_imp = 0.
          endif
          
          if(with_TiTe)then
            ZKi_prof = get_zk_iperp(psi_norm)
            ZKe_prof = get_zk_eperp(psi_norm)
          else
            ZK_prof = get_zkperp(psi_norm)
          endif


          ! --- Viscosity
          call viscosity(visco, T_or_Te, T_or_Te_corr,T_or_Te_0, visco_T, dvisco_dT, d2visco_dT2)

          ! --- Temperature dependent parallel heat diffusivity
          if ( with_TiTe ) then

            ! --- Temperature dependent parallel heat conductivity
            call conductivity_parallel(ZK_i_par, ZK_par_max, Ti0, Ti0_corr, Ti_min_ZKpar, Ti_0, &
                                       ZKi_par_T,  ZK_i_par_neg_thresh, ZK_i_par_neg, dTi0_corr_dT, dZKi_par_dT)
            call conductivity_parallel(ZK_e_par, ZK_par_max, Te0, Te0_corr, Te_min_ZKpar, Te_0, &
                                       ZKe_par_T,  ZK_e_par_neg_thresh, ZK_e_par_neg, dTe0_corr_dT, dZKe_par_dT)

            ! --- Ion-electron energy transfer
            if (thermalization) then
              ! Te in eV:
              Te_corr_eV     = Te0_corr/(EL_CHG*MU_ZERO*central_density*1.d20)
              dTe_corr_eV_dT = dTe0_corr_dT/(EL_CHG*MU_ZERO*central_density*1.d20)

              ne_SI          = rho0_corr * 1.d20 * central_density ! electron density (SI)
              if (ne_SI < 1.d16) ne_SI = 1.d16 ! To prevent absurd number in the coulomb lambda

              lambda_e_bg  = 23. - log((ne_SI*1.d-6)**0.5*Te_corr_eV**(-1.5)) ! Assuming bg_charge is 1! 
              nu_e_bg      = 1.8d-19*(1.d6*MASS_ELECTRON*ATOMIC_MASS_UNIT*central_mass) ** 0.5&
                             * (1.d14*central_density*rho0_corr) * lambda_e_bg &
                             / (1.d3*(MASS_ELECTRON*Ti0_corr+Te0_corr*ATOMIC_MASS_UNIT*central_mass)&
                             / (EL_CHG * MU_ZERO * central_density * 1.d20)) ** 1.5 ! Assuming bg_charge is 1!

              if (nu_e_bg < 0.)  nu_e_bg  = 0.

              !Converting the energy transfer rate from s^-1 to JOREK unit
              t_norm   = sqrt(MU_ZERO * central_mass * ATOMIC_MASS_UNIT * central_density * 1.d20)
              nu_e_bg  = nu_e_bg * t_norm    

              dTe_i    = nu_e_bg * (Ti0_corr - Te0_corr) * rho0_corr
              dTi_e    = -dTe_i

              !Calculating the density and temperature derivative for amats
              !We negelect the coulomb log's dericatives due to their smallness
              ! IMPORTANT NOTE: in full-MHD these derivatives are very unstable for some reason
              !                 this may be for the same reason that correction functions cannot be used for
              !                 the density and temperatures. Will need to be investigated in the future

              dnu_e_bg_dTi    = 0.d0!-1.5*MASS_ELECTRON*nu_e_bg*dTi0_corr_dT / (MASS_ELECTRON*Ti0_corr + ATOMIC_MASS_UNIT*central_mass*Te0_corr)
              dnu_e_bg_dTe    = 0.d0!-1.5*ATOMIC_MASS_UNIT*central_mass*nu_e_bg*dTe0_corr_dT &
                                    !/ (MASS_ELECTRON*Ti0_corr + ATOMIC_MASS_UNIT*central_mass*Te0_corr)

              dnu_e_bg_drho   = 0.d0!nu_e_bg * drho0_corr_dn / rho0_corr

              ddTe_i_dTi      = 0.d0!dnu_e_bg_dTi * (Ti0_corr - Te0_corr) * rho0_corr + nu_e_bg * dTi0_corr_dT * rho0_corr
              ddTe_i_dTe      = 0.d0!dnu_e_bg_dTe * (Ti0_corr - Te0_corr) * rho0_corr - nu_e_bg * dTe0_corr_dT * rho0_corr
              ddTe_i_drho     = 0.d0!dnu_e_bg_drho * (Ti0_corr - Te0_corr) * rho0_corr &
                                !+ nu_e_bg * (Ti0_corr - Te0_corr) * drho0_corr_dn
        
              ddTi_e_dTi      = -ddTe_i_dTi
              ddTi_e_dTe      = -ddTe_i_dTe
              ddTi_e_drho     = -ddTe_i_drho

            else
              dTe_i       = 0.d0
              dTi_e       = 0.d0
              ddTe_i_dTi  = 0.d0
              ddTe_i_dTe  = 0.d0
              ddTe_i_drho = 0.d0
              ddTi_e_dTi  = 0.d0
              ddTi_e_dTe  = 0.d0
              ddTi_e_drho = 0.d0
            endif


          else ! with_TiTe
            ! --- Temperature dependent parallel heat diffusivity
            call conductivity_parallel(ZK_par, ZK_par_max, T0, T0_corr, T_min_ZKpar, T_0, &
                                       ZK_par_T, ZK_par_neg_thresh, ZK_par_neg, dT0_corr_dT, dZK_par_dT)


          endif ! with_TiTe

          ! --- Magnetic field
          Fprof = Fprofile(ms,mt)
          BR0 = ( A30_Z - AZ0_p )/ R
          BZ0 = ( AR0_p - A30_R )/ R
          Bp0 = ( AZ0_R - AR0_Z )    + Fprof / R
          BB2 = Bp0**2 + BR0**2 + BZ0**2

          ! --- RESISTIVITY SWITCHES FOR AR AND AZ EQUATIONS
          ! --- 1.
          ! --- Default set-up is eta_ARAZ_on = .true.
          ! --- In this case, the same resistivity is used for all AR,AZ,A3 components
          ! --- 2.
          ! --- If (eta_ARAZ_on = .true.) and (eta_ARAZ_simple = .true.), then the Fprof component of Bphi is removed from the resistive term.
          ! --- Note that in a stationary equilibrium, the Fprof component of Bphi from the current and the current source should exactly cancel anyway.
          ! --- However, this Fprof component can lead to strong noise at high resistivity, so it is often better to remove it.
          ! --- 3.
          ! --- If (eta_ARAZ_on = .false.), then resistivity is switched off by default for the AR and AZ equations.
          ! --- However, regardless of which eta-model is used for A3, (ie. eta_T_dependent or not), you can still set eta_ARAZ_const 
          ! --- which will use a constant resistivity at the level eta_ARAZ_const.
          ! --- 4.

          ! --- Toroidal magnetic field without F contribution (for eta_ARAZ_simple)
          Bp00 = Bp0
          if (eta_ARAZ_simple) Bp00 = ( AZ0_R - AR0_Z )

          ! --- B.grad and V.grad
          BgradRho = BR0 * rho0_R + BZ0 * rho0_Z + Bp0 * rho0_p / R
          UgradRho = UR0 * rho0_R + UZ0 * rho0_Z + Up0 * rho0_p / R
          BgradTi  = BR0 * Ti0_R  + BZ0 * Ti0_Z  + Bp0 * Ti0_p  / R
          BgradTe  = BR0 * Te0_R  + BZ0 * Te0_Z  + Bp0 * Te0_p  / R
          BgradT   = BR0 * T0_R   + BZ0 * T0_Z   + Bp0 * T0_p   / R
          UgradTi  = UR0 * Ti0_R  + UZ0 * Ti0_Z  + Up0 * Ti0_p  / R
          UgradTe  = UR0 * Te0_R  + UZ0 * Te0_Z  + Up0 * Te0_p  / R
          UgradT   = UR0 * T0_R   + UZ0 * T0_Z   + Up0 * T0_p   / R

          BgradPe  = rho0 * BgradTe + Te0 * BgradRho

          ! --- V.grad.V
          UgradUR  = UR0 * UR0_R + UZ0 * UR0_Z + Up0 * UR0_p / R
          UgradUZ  = UR0 * UZ0_R + UZ0 * UZ0_Z + Up0 * UZ0_p / R
          UgradUp  = UR0 * Up0_R + UZ0 * Up0_Z + Up0 * Up0_p / R

          ! --- div.V
          divU     = UR0_R + UR0/R + UZ0_Z + Up0_p/R
          divRhoU  = rho0 * divU + UgradRho

          ! --- Diamagnetic velocity Vdia = tau / (rho*BB2) * B x grad(p)
          ! --- Note-1: Phi component defined as physical component VdiaP*e_phi, like V and B
          ! --- Note-2: Factor of F0 is here so that we have the same definition of tau_IC in RMHD and FMHD
          tau_IC = tauIC
          !distance_bnd = 1.d10
          !do im=1,n_vertex_max
          !  if (nodes(im)%boundary .eq. 1) then
          !    distance_bnd = min(distance_bnd, sqrt((R-nodes(im)%x(1,1,1))**2 + (Z-nodes(im)%x(1,1,2))**2) )
          !  endif
          !enddo
          !tau_IC = tauIC * (0.5d0 - 0.5d0 * tanh(-(distance_bnd - 0.02)/0.01) )
          VdiaR0 = tau_IC*F0 / (R * rho0_corr * BB2) * (  BZ0*pi0_p - R*Bp0*pi0_Z)
          VdiaZ0 = tau_IC*F0 / (R * rho0_corr * BB2) * (R*BP0*pi0_R -   BR0*pi0_p)
          VdiaP0 = tau_IC*F0 / (    rho0_corr * BB2) * (  BR0*pi0_Z -   BZ0*pi0_R)

          ! --- Vdia.grad.V
          VdiaGradUR  = VdiaR0 * UR0_R + VdiaZ0 * UR0_Z + VdiaP0 * UR0_p / R
          VdiaGradUZ  = VdiaR0 * UZ0_R + VdiaZ0 * UZ0_Z + VdiaP0 * UZ0_p / R
          VdiaGradUp  = VdiaR0 * Up0_R + VdiaZ0 * Up0_Z + VdiaP0 * Up0_p / R
          
          ! --- Toroidal velocity
          Vt0   = V_source(ms,mt)
          Vt0_R = dV_dpsi_source(ms,mt) * psi_axisym_R(ms,mt)
          Vt0_Z = dV_dz_source(ms,mt) + dV_dpsi_source(ms,mt) * psi_axisym_Z(ms,mt)

          ! --- Neoclassical friction, we assume that the magnetic field is from the axisymmetric component only
          if (NEO) then
            Btht  = sqrt(BR0**2 + BZ0**2)
            Btht  = max(1.d-10,Btht)
            Vtht  = ( BR0*(UR0+VdiaR0) + BZ0*(UZ0+VdiaZ0) ) / Btht
            Vneo  = +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2 / Btht * ( BR0*Bp0*Ti0_Z - BZ0*Bp0*Ti0_R)
            PneoR = +amu_neo_prof(ms,mt) * rho0 * BB2/Btht**3 * BR0 * (Vtht - Vneo)
            PneoZ = +amu_neo_prof(ms,mt) * rho0 * BB2/Btht**3 * BZ0 * (Vtht - Vneo)
          else
            PneoR = 0.d0
            PneoZ = 0.d0
          endif

          vv2 = Up0**2 + UR0**2 + UZ0**2

          Sion_T        = 0.d0
          dSion_dT      = 0.d0
          Srec_T        = 0.d0
          dSrec_dT      = 0.d0
          LradDcont_T   = 0.d0
          dLradDcont_dT = 0.d0
          LradDrays_T   = 0.d0
          dLradDrays_dT = 0.d0
          frad_bg     = 0.d0
          dfrad_bg_dT = 0.d0

          power_dens_teleport_ju = 0.d0
          power_dens_teleport_ju_arr = 0.d0
          UgradRhon = UR0 * rhon0_R + UZ0 * rhon0_Z + Up0 * rhon0_p / R

          if (with_neutrals) call neutrals_modeling()

          ! --- Source of impurities (e.g. from MGI or SPI) and main ions (e.g. for mixed SPI)
          source_imp = 0.d0; source_imp_arr = 0.d0
          source_bg  = 0.d0; source_bg_arr = 0.d0
 
          E_ion     = 0.d0
          dE_ion_dT = 0.d0
          alpha_i       = 0.d0
          dalpha_i_dT   = 0.d0
          d2alpha_i_dT2 = 0.d0

          alpha_e       = 0.d0
          dalpha_e_dT   = 0.d0
          d2alpha_e_dT2 = 0.d0
          alpha_e_bis   = 0.d0
          alpha_e_tri   = 0.d0

          alpha_imp       = 0.d0
          dalpha_imp_dT   = 0.d0
          d2alpha_imp_dT2 = 0.d0
          alpha_imp_bis   = 0.d0
          alpha_imp_tri   = 0.d0

          Lrad        = 0.d0
          dLrad_dT    = 0.d0
          frad_bg     = 0.d0
          dfrad_bg_dT = 0.d0

          pif0      = 0.d0
          pif0_R    = 0.d0
          pif0_Z    = 0.d0
          pif0_s    = 0.d0
          pif0_t    = 0.d0
          pif0_p    = 0.d0
          pif0_corr = 0.d0

          pef0      = 0.d0
          pef0_R    = 0.d0
          pef0_Z    = 0.d0
          pef0_s    = 0.d0
          pef0_t    = 0.d0
          pef0_p    = 0.d0
          pef0_corr = 0.d0

          pf0     =  0.d0 
          pf0_R   =  0.d0 
          pf0_Z   =  0.d0 
          pf0_s   =  0.d0 
          pf0_t   =  0.d0 
          pf0_p   =  0.d0 
          pf0_corr=  0.d0
          
          UgradRhoimp = UR0 * rhoimp0_R + UZ0 * rhoimp0_Z + Up0 * rhoimp0_p / R
          BgradRhoimp = BR0 * rhoimp0_R + BZ0 * rhoimp0_Z + Bp0 * rhoimp0_p / R
          
          if (with_impurities) call impurities_modeling()

          if (.not. with_impurities) then
            Z_eff       = 1.d0
            alpha_e     = 0.d0
            dalpha_e_dT = 0.d0
          endif

          ! --- Normalized coulomb logarithm for resistivity
          call coulomb_log_ei(T_or_Te, T_or_Te_corr, rho0, rho0_corr, rhoimp0, rhoimp0_corr, alpha_e, lnA, dalpha_e_dT, &
                              dlnA_dT, d2lnA_dT2, dlnA_dr0, dlnA_drimp0)

          ! --- Eta
          call resistivity(eta, T_or_Te, T_or_Te_corr, T_max_eta, T_or_Te_0, Z_eff, lnA, eta_T,         & 
                           dZ_eff_dT, dZ_eff_drho0, dZ_eff_drhoimp0, drho0_corr_dn, drhoimp0_corr_dn,   & 
                           deta_dT, d2eta_d2T, deta_drho0, deta_drhoimp0,                               &  
                           dlnA_dT, d2lnA_dT2, dlnA_dr0, dlnA_drimp0)         

          ! --- Eta ohmic
          call resistivity(eta_ohmic, T_or_Te, T_or_Te_corr, T_max_eta_ohm, T_or_Te_0, Z_eff, lnA, eta_T_ohm,  &
                           dZ_eff_dT, dZ_eff_drho0, dZ_eff_drhoimp0, drho0_corr_dn, drhoimp0_corr_dn,     & 
                           deta_dT_ohm, d2eta_d2T_ohm, deta_drho0_ohm, deta_drhoimp0_ohm,                 &   
                           dlnA_dT, d2lnA_dT2, dlnA_dr0, dlnA_drimp0)        

          ! --- Resistivity
          if(with_TiTe)then
            eta_R = deta_dT * Te0_R
            eta_Z = deta_dT * Te0_Z
            eta_p = deta_dT * Te0_p
          else
            eta_R = deta_dT * T0_R
            eta_Z = deta_dT * T0_Z
            eta_p = deta_dT * T0_p
          endif               

          source_imp = source_imp + constant_imp_source
          
          psieq_R = (   y_t(ms,mt) * psi_axisym_s(ms,mt)  - y_s(ms,mt) * psi_axisym_t(ms,mt) ) / xjac
          psieq_Z = ( - x_t(ms,mt) * psi_axisym_s(ms,mt)  + x_s(ms,mt) * psi_axisym_t(ms,mt) ) / xjac

          BR0_R = -1.0d0/R**2 * ( A30_Z - AZ0_p ) + ( A30_RZ - AZ0_Rp )/R
          BR0_Z = ( A30_ZZ - AZ0_Zp ) / R
          BR0_p = ( A30_Zp - AZ0_pp ) / R
          BZ0_R = -1.0d0/R**2 * ( AR0_p - A30_R ) + ( AR0_Rp - A30_RR )/R
          BZ0_Z = ( AR0_Zp - A30_RZ ) / R
          BZ0_p = ( AR0_pp - A30_Rp ) / R
          Bp0_R = ( AZ0_RR - AR0_RZ )  &
                + (psi_bnd - psi_axis) / (ES%psi_bnd_init - ES%psi_axis_init) * psieq_R * dF_dpsi(ms,mt) / R  &
                - Fprofile(ms,mt)/R**2
          Bp0_Z = ( AZ0_RZ - AR0_ZZ ) &
                + (psi_bnd - psi_axis) / (ES%psi_bnd_init - ES%psi_axis_init) * psieq_Z * dF_dpsi(ms,mt) / R
          Bp0_p = ( AZ0_Rp - AR0_Zp )

          JR0 = Bp0_Z - BZ0_p / R
          JZ0 = (BR0_p - R*Bp0_R - Bp0) / R
          Jp0 = BZ0_R - BR0_Z

          JJ2 = JR0*JR0 + JZ0*JZ0 + Jp0*Jp0

          ! For shock capturing stabilization
          tau_sc = 0.d0
          if (use_sc) call calculate_sc_quantities()

          do im=n_tor_start, n_tor_end

            ! --- test functions (V*)
            v   = H(i,j,ms,mt)   * element%size(i,j) * HHZ(im,mp)
            v_s = H_s(i,j,ms,mt) * element%size(i,j) * HHZ(im,mp)
            v_t = H_t(i,j,ms,mt) * element%size(i,j) * HHZ(im,mp)
            v_p = H(i,j,ms,mt)   * element%size(i,j) * HHZ_p(im,mp)
            v_R = (  y_t(ms,mt) * v_s - y_s(ms,mt) * v_t ) / xjac
            v_Z = (- x_t(ms,mt) * v_s + x_s(ms,mt) * v_t ) / xjac 
            v_ss= H_ss(i,j,ms,mt) * element%size(i,j) * HHZ(im,mp)
            v_st= H_st(i,j,ms,mt) * element%size(i,j) * HHZ(im,mp)
            v_tt= H_tt(i,j,ms,mt) * element%size(i,j) * HHZ(im,mp)
            v_RR= ( v_ss * y_t(ms,mt)**2 - 2.d0*v_st * y_s(ms,mt)*y_t(ms,mt) &
                  + v_tt * y_s(ms,mt)**2 &
                  + v_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                &
                  + v_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) )   )/ xjac**2   &
                  - v_R * xjac_R / xjac
            v_ZZ= ( v_ss * x_t(ms,mt)**2 - 2.d0*v_st * x_s(ms,mt)*x_t(ms,mt) &
                  + v_tt * x_s(ms,mt)**2 &
                  + v_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                &
                  + v_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) )   )/ xjac**2   &
                  - v_Z * xjac_Z / xjac

            ! --- Terms for Integration-by-parts
            BgradVstar__p = BR0 * v_R + BZ0 * v_Z
            BgradVstar__k = Bp0 * v_p / R

            UgradVstar__p = UR0 * v_R + UZ0 * v_Z
            UgradVstar__k = Up0 * v_p / R

            gradRho_gradVstar__p = rho0_R * v_R  + rho0_Z * v_Z
            gradRho_gradVstar__k = (rho0_p / R) * (v_p  / R)

            gradTi_gradVstar__p = Ti0_R * v_R  + Ti0_Z * v_Z
            gradTi_gradVstar__k = (Ti0_p / R) * (v_p  / R)

            gradTe_gradVstar__p = Te0_R * v_R  + Te0_Z * v_Z
            gradTe_gradVstar__k = (Te0_p / R) * (v_p  / R)

            gradT_gradVstar__p  = T0_R * v_R  + T0_Z * v_Z
            gradT_gradVstar__k  = (T0_p / R) * (v_p  / R)

            ! --- (V.grad)V        normal part                       diamagnetic part
            Qconv_UR = - v * rho0 * ( UgradUR - Up0**2  / R )    - v * rho0 * ( VdiaGradUR - VdiaP0*Up0 / R )
            Qconv_UZ = - v * rho0 * UgradUZ                      - v * rho0 * VdiaGradUZ
            Qconv_Up = - v * rho0 * ( UgradUp + UR0*Up0 / R )    - v * rho0 * ( VdiaGradUp + VdiaP0*UR0 / R )

            JxB_UR__p = - BR0 * BgradVstar__p - Bp0**2 * v / R + ( v_R + v / R ) * ( 0.5d0 * BB2 )
            JxB_UR__k = - BR0 * BgradVstar__k
            JxB_UZ__p = - BZ0 * BgradVstar__p + v_Z * ( 0.5d0 * BB2)
            JxB_UZ__k = - BZ0 * BgradVstar__k
            JxB_Up__p = - Bp0 * BgradVstar__p + Bp0*BR0* v / R
            JxB_Up__k = - Bp0 * BgradVstar__k + ( v_p/ R ) * ( 0.5d0 * BB2 )

            ! --- Diamagnetic terms
            VdiaGradVstar__p = VdiaR0 * v_R + VdiaZ0 * v_Z
            VdiaGradVstar__k = VdiaP0 * v_p / R

            ! --- Viscous terms (The correct viscosity (there is only one...))
            Qvisc_UR__p = 0.d0 ; Qvisc_UR__k = 0.d0
            Qvisc_UZ__p = 0.d0 ; Qvisc_UZ__k = 0.d0
            Qvisc_Up__p = 0.d0 ; Qvisc_Up__k = 0.d0
            Qvisc_T     = 0.d0

            Qvisc_UR__p = - (v_R + v/R) * divU + v_Z * (UZ0_R - UR0_Z)
            Qvisc_UR__k = - v_p/R**2 * (UR0_p - Up0 - R*Up0_R)

            Qvisc_UZ__p = - v_Z * divU - v_R * (UZ0_R - UR0_Z)
            Qvisc_UZ__k = + v_p/R**2 * (R*Up0_Z - UZ0_p)

            Qvisc_Up__p = - v_Z/R * (R*Up0_Z - UZ0_p) + (v_R + v/R)/R * (UR0_p - Up0 - R*Up0_R)
            Qvisc_Up__k = - v_p/R * divU
            
            ! --- The toroidal momentum source (same as above replacing all Up0 by -Vt0)
            Qvisc_UR__k = Qvisc_UR__k + v_p/R**2 * (- Vt0 - R*Vt0_R)
            Qvisc_UZ__k = Qvisc_UZ__k - v_p/R**2 * (R*Vt0_Z)
            Qvisc_Up__p = Qvisc_Up__p + v_Z/R * (R*Vt0_Z) - (v_R + v/R)/R * (- Vt0 - R*Vt0_R)

            ! --- fourth order diffusion terms
            lap_Vstar = v_R / R + v_RR + v_ZZ

            lap_AR  = AR0_R  / R  + AR0_RR   + AR0_ZZ
            lap_AZ  = AZ0_R  / R  + AZ0_RR   + AZ0_ZZ 
            lap_A3  = A30_R  / R  + A30_RR   + A30_ZZ 
            lap_UR  = UR0_R  / R  + UR0_RR   + UR0_ZZ 
            lap_UZ  = UZ0_R  / R  + UZ0_RR   + UZ0_ZZ 
            lap_Up  = Up0_R  / R  + Up0_RR   + Up0_ZZ 
            lap_rho = rho0_R / R  + rho0_RR  + rho0_ZZ
            if (with_TiTe)then
              lap_Ti  = Ti0_R  / R  + Ti0_RR   + Ti0_ZZ
              lap_Te  = Te0_R  / R  + Te0_RR   + Te0_ZZ
              lap_T   = 0.d0
            else
              lap_Ti  = 0.d0
              lap_Te  = 0.d0
              lap_T   = T0_R  / R   + T0_RR    + T0_ZZ
            endif
            if( with_neutrals )then
              lap_rhon= rhon0_R/ R  + rhon0_RR + rhon0_ZZ
            endif
            if( with_impurities )then
              lap_rhoimp= rhoimp0_R/ R  + rhoimp0_RR + rhoimp0_ZZ
              gradRhoimp_gradVstar__p = rhoimp0_R * v_R  + rhoimp0_Z * v_Z
              gradRhoimp_gradVstar__k = (rhoimp0_p / R) * (v_p  / R)
            endif

            rhs_p_ij  = 0.d0
            rhs_k_ij  = 0.d0
            Pvec_prev = 0.d0 ! The time derivative part
            Qvec_p    = 0.d0 ! The rest of the RHS (poloidal part)
            Qvec_k    = 0.d0 ! The rest of the RHS (toroidal part that has phi-derivatives of the test-function)

            !###################################################################################################
            !#  equation 1 (R component induction equation)                                                    #
            !###################################################################################################
            Pvec_prev(var_AR) =   v * delta_g(mp,var_AR,ms,mt)

            Qvec_p(var_AR) = + v * (UZ0 * Bp0 - Up0 * BZ0)                             &
                             + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe&
                             + eta_ARAZ * v * (eta_Z * Bp00 - eta_p * BZ0 / R )        &
                             - eta_ARAZ * eta_T * ( - v_Z * Bp00)                      &
                             - eta_ARAZ_const   * ( - v_Z * Bp00)                      &
                             + eta_ARAZ * eta_T * v * current_source_JR(ms,mt)         &
                             + eta_ARAZ * eta_num * lap_Vstar * lap_AR
            Qvec_k(var_AR) = - eta_ARAZ * eta_T * ( + v_p * BZ0 / R)

            !###################################################################################################
            !#  equation 2 (Z component induction equation)                                                    #
            !###################################################################################################
            Pvec_prev(var_AZ) =   v * delta_g(mp,var_AZ,ms,mt) 

            Qvec_p(var_AZ) = + v * (Up0 * BR0 - UR0 * Bp0)                             &
                             + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe&
                             + eta_ARAZ * v * (eta_p / R * BR0 - eta_R * Bp00)         &
                             - eta_ARAZ * eta_T * ( + v_R * Bp00)                      &
                             - eta_ARAZ_const   * ( + v_R * Bp00)                      &
                             + eta_ARAZ * eta_T * v * current_source_JZ(ms,mt)         &
                             + eta_ARAZ * eta_num * lap_Vstar * lap_AZ
            Qvec_k(var_AZ) = - eta_ARAZ * eta_T * ( - v_p * BR0 / R)

            !###################################################################################################
            !#  equation 3 (PHI component induction equation)                                                  #
            !###################################################################################################
            Pvec_prev(var_A3) =   v * delta_g(mp,var_A3,ms,mt)

            Qvec_p(var_A3) = + R * v * (UR0 * BZ0 - UZ0 * BR0)              &
                             + v * tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe&
                             - eta_T * v_Z * R                * BR0         &
                             + eta_T * ( 2.d0 * v + R * v_R ) * BZ0         &
                             + R * v * (eta_R * BZ0 - eta_Z * BR0)          &
                             + eta_T * v * current_source_Jp(ms,mt)         &
                             + eta_num * lap_Vstar * lap_A3

            !###################################################################################################
            !#  equation 4   (R component momentum equation)                                                   #
            !###################################################################################################
            Pvec_prev(var_UR) =   v * rho0_corr * delta_g(mp,var_UR, ms,mt)
                      
            Qvec_p(var_UR)    = + Qconv_UR              &
                                + (v_R+v/R) * p0        &
                                + JxB_UR__p             &
                                + visco_T * Qvisc_UR__p &
                                - v * PneoR             &
                                - v * particle_source(ms,mt)          * UR0 &
                                - visco_num * lap_Vstar * lap_UR
            Qvec_k(var_UR)    = + JxB_UR__k             &
                                + visco_T * Qvisc_UR__k
            if(with_neutrals)then
              Qvec_p(var_UR)   =  Qvec_p(var_UR) &
                               - v * rho0_corr * rhon0      * Sion_T * UR0 &
                               + v * rho0_corr * rho0_corr  * Srec_T * UR0
            endif
            if(with_impurities)then
              Qvec_p(var_UR)   =  Qvec_p(var_UR) +  (v_R+v/R) * pf0 &
                               - v * (source_bg + source_imp) * UR0
            endif
            !###################################################################################################
            !#  equation 5   (Z component momentum equation)                                                   #
            !###################################################################################################
            Pvec_prev(var_UZ) =   v * rho0_corr * delta_g(mp,var_UZ, ms,mt)

            Qvec_p(var_UZ)  = + Qconv_UZ              &
                              + v_Z * p0              &
                              + JxB_UZ__p             &
                              + visco_T * Qvisc_UZ__p &
                              - v * PneoZ             &
                              - v * particle_source(ms,mt)          * UZ0 &
                              - visco_num * lap_Vstar * lap_UZ
            Qvec_k(var_UZ)  = + JxB_UZ__k             &
                              + visco_T * Qvisc_UZ__k
            if(with_neutrals)then
              Qvec_p(var_UZ)   =  Qvec_p(var_UZ) &
                               - v * rho0_corr * rhon0      * Sion_T * UZ0 &
                               + v * rho0_corr * rho0_corr  * Srec_T * UZ0
            endif
            if(with_impurities)then
              Qvec_p(var_UZ)   =  Qvec_p(var_UZ) +  v_Z * pf0 &
                               - v * (source_bg + source_imp) * UZ0
            endif                           
            !###################################################################################################
            !#  equation 6 (Phi component momentum equation)                                                   #
            !###################################################################################################
            Pvec_prev(var_Up) = + v * rho0_corr * BR0 * delta_g(mp,var_UR, ms,mt) &
                                + v * rho0_corr * BZ0 * delta_g(mp,var_UZ, ms,mt) &
                                + v * rho0_corr * BP0 * delta_g(mp,var_Up, ms,mt)

            Qvec_p(var_Up)    = + BR0 * Qconv_UR              &
                                + BZ0 * Qconv_UZ              &
                                + Bp0 * Qconv_Up              &
                                + BR0 * visco_T * Qvisc_UR__p &
                                + BZ0 * visco_T * Qvisc_UZ__p &
                                + Bp0 * visco_T * Qvisc_Up__p &
                                + p0 * BgradVstar__p          &
                                - v * (BR0*PneoR + BZ0*PneoZ) &
                                - v * particle_source(ms,mt)          * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0) &
                                - visco_num * lap_Vstar * (BR0 * lap_UR + BZ0 * lap_UZ + Bp0 * lap_Up)
            Qvec_k(var_Up)    = + BR0 * visco_T * Qvisc_UR__k &
                                + BZ0 * visco_T * Qvisc_UZ__k &
                                + Bp0 * visco_T * Qvisc_Up__k &
                                + p0 * BgradVstar__k
            if(with_neutrals)then
              Qvec_p(var_Up)   =  Qvec_p(var_Up) &
                                - v * rho0_corr * rhon0      * Sion_T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0) &
                                + v * rho0_corr * rho0_corr  * Srec_T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0)
            endif
            if(with_impurities)then
              Qvec_p(var_Up)   =  Qvec_p(var_Up) + pf0 * BgradVstar__p &
                               - v * (source_bg + source_imp) * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0)
              Qvec_k(var_Up)   =  Qvec_k(var_Up) + pf0 * BgradVstar__k
            endif            
            !###################################################################################################
            !#  equation 7 (Density equation)                                                                  #
            !###################################################################################################
            Pvec_prev(var_rho) =   v * delta_g(mp,var_rho,ms,mt)

            Qvec_p(var_rho) = - v * ( rho0 * divU + UgradRho )                  &
                              + rho0 * VdiaGradVstar__p                         &
                              - D_prof * gradRho_gradVstar__p                   &
                              - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRho / BB2 &
                              + v * particle_source(ms,mt)                      &
                              - D_perp_num * lap_Vstar * lap_Rho
            Qvec_k(var_rho) = + rho0 * VdiaGradVstar__k                         &
                              - D_prof * gradRho_gradVstar__k                   &
                              - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRho / BB2
            if(with_neutrals)then
              Qvec_p(var_rho) = Qvec_p(var_rho) & 
                              + v * rho0_corr * rhon0      * Sion_T             &
                              - v * rho0_corr * rho0_corr  * Srec_T                      
            endif
            if(with_impurities)then
              Qvec_p(var_rho) =   Qvec_p(var_rho) + v * (source_bg + source_imp)     &
                                + D_prof * gradRhoimp_gradVstar__p                   &
                                + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp / BB2 &
                                - D_prof_imp * gradRhoimp_gradVstar__p               &
                                - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp / BB2

              Qvec_k(var_rho) = Qvec_k(var_rho)                  &
                              + D_prof * gradRhoimp_gradVstar__k &
                              + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp / BB2 &
                              - D_prof_imp * gradRhoimp_gradVstar__k               &
                              - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp / BB2
            endif          
            !###################################################################################################
            !#  Pressure/Temperature equations 
            !###################################################################################################
            if(with_TiTe)then
              !###################################################################################################
              !#  equation 8 (Ion Pressure equation)                                                             #
              !###################################################################################################
              Pvec_prev(var_Ti) =   v * rho0_corr * delta_g(mp,var_Ti, ms,mt) &
                                  + v * Ti0_corr  * delta_g(mp,var_rho,ms,mt)

              Qvec_p(var_Ti) = + v * ( - rho0 * UgradTi -  Ti0 * UgradRho - gamma * pi0 * divU ) &
                               + v * heat_source_i(ms,mt)                                        &
                               + v * (gamma-1.d0) * Qvisc_T                                      &
                               - ZKi_prof * gradTi_gradVstar__p                                  &
                               - (ZKi_par_T-ZKi_prof) * BgradVstar__p * BgradTi / BB2            &
                               + v * dTi_e                                                       &
                               - ZK_i_perp_num * lap_Vstar * lap_Ti
              Qvec_k(var_Ti) = - ZKi_prof * gradTi_gradVstar__k                                  &
                               - (ZKi_par_T-ZKi_prof) * BgradVstar__k * BgradTi / BB2

              if(with_neutrals)then
                Qvec_p(var_Ti) = Qvec_p(var_Ti) + v * (gamma-1.d0) * 0.5d0 * vv2 * source_neutral
              endif
              if(with_impurities)then
                Pvec_prev(var_Ti) =   Pvec_prev(var_Ti) &
                                   + v * rhoimp0 * alpha_i * delta_g(mp,var_Ti,ms,mt)           &
                                   + v * Ti0     * alpha_i * delta_g(mp,var_rhoimp,ms,mt)

                Qvec_p(var_Ti) = Qvec_p(var_Ti) &
                              + v * (- rhoimp0 * alpha_i * UgradTi - Ti0 * alpha_i * UgradRhoimp) &
                              - v * gamma * pif0 * divU                                               &
                              + v * (gamma-1.d0) * 0.5d0 * vv2 * (source_bg + source_imp)
              endif
              !###################################################################################################
              !#  equation 9 (Electron Pressure equation)                                                        #
              !###################################################################################################
              Pvec_prev(var_Te) =   v * rho0_corr * delta_g(mp,var_Te, ms,mt) &
                                  + v * Te0_corr  * delta_g(mp,var_rho,ms,mt)

              Qvec_p(var_Te) = + v * ( - rho0 * UgradTe - Te0 * UgradRho -  gamma * pe0 * divU ) &
                               + v * heat_source_e(ms,mt)                                        &
                               + v * (gamma-1.d0) * Qvisc_T                                      &
                               - ZKe_prof * gradTe_gradVstar__p                                  &
                               - (ZKe_par_T-ZKe_prof) * BgradVstar__p * BgradTe / BB2            &
                               + v * dTe_i                                                       &
                               + v * (gamma-1.0d0) * eta_T_ohm * JJ2                             &
                               - ZK_e_perp_num * lap_Vstar * lap_Te
              Qvec_k(var_Te) = - ZKe_prof * gradTe_gradVstar__k                                  &
                               - (ZKe_par_T-ZKe_prof) * BgradVstar__k * BgradTe / BB2
              if(with_neutrals)then
                Qvec_p(var_Te) = Qvec_p(var_Te) &
                               + v * power_dens_teleport_ju                   &                        
                               - v * ksi_ion_norm * rho0_corr * rhon0_corr * Sion_T &
                               - v * rho0_corr * rhon0_corr * LradDrays_T &
                               - v * rho0_corr * rho0_corr  * LradDcont_T &
                               - v * rho0_corr * frad_bg
              endif
              if(with_impurities)then
                Pvec_prev(var_Te) =   Pvec_prev(var_Te) &
                                  + v * rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * delta_g(mp,var_Te,ms,mt)           &
                                  + v * Te0    * alpha_e     * delta_g(mp,var_rhoimp,ms,mt)        &
                                  + v * (gamma-1.d0) * E_ion * delta_g(mp,var_rhoimp,ms,mt)        &
                                  + v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * delta_g(mp,var_Te,ms,mt)  &
                                  + v * (gamma-1.d0) * E_ion_bg * (delta_g(mp,var_rho,ms,mt) - delta_g(mp,var_rhoimp,ms,mt))

                Qvec_p(var_Te) = Qvec_p(var_Te) &
                               + v * (- rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UgradTe - Te0 * alpha_e * UgradRhoimp) &
                               - v * gamma * pef0 * divU                                                         &
                               - v * (rho0 + alpha_e*rhoimp0) * rhoimp0 * Lrad                                   &
                               - v * (rho0 + alpha_e*rhoimp0) * frad_bg                                          &
                               + v * (gamma-1.d0) * ( - rhoimp0 * dE_ion_dT * UgradTe - E_ion * UgradRhoimp - E_ion_bg * (UgradRho - UgradRhoimp))    &
                               - v * (gamma-1.d0) * rhoimp0 * E_ion * divU                                       &
                               - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU                             &                               
                               - (gamma-1.d0) * E_ion * D_prof_imp * gradRhoimp_gradVstar__p                     &
                               - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp / BB2  &
                               - (gamma-1.d0) * E_ion_bg * D_prof * (v_R*(rho0_R-rhoimp0_R) + v_Z*(rho0_Z-rhoimp0_Z))                         &
                               - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * (BgradRho-BgradRhoimp) / BB2

                Qvec_k(var_Te) = Qvec_k(var_Te) &
                               - (gamma-1.d0) * E_ion * D_prof_imp * gradrhoimp_gradVstar__k    &
                               - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp / BB2   &
                               - (gamma-1.d0) * E_ion_bg * D_prof * (v_p*(rho0_p-rhoimp0_p)) / (R*R)                                           &
                               - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * (BgradRho-BgradRhoimp) / BB2
              endif

            else  ! with_TiTe

              !###################################################################################################
              !#  single temperature equation 
              !###################################################################################################
              Pvec_prev(var_T) =   v * rho0_corr * delta_g(mp,var_T, ms,mt) &
                                  + v * T0_corr  * delta_g(mp,var_rho,ms,mt)

              Qvec_p(var_T) = + v * ( - rho0 * UgradT -  T0 * UgradRho - gamma * p0 * divU ) &
                              + v * heat_source(ms,mt)                                       &
                              + v * (gamma-1.d0) * Qvisc_T                                   &
                              + v * (gamma-1.0d0) * eta_T_ohm * JJ2                          &
                              - ZK_prof * gradT_gradVstar__p                                 &
                              - (ZK_par_T-ZK_prof) * BgradVstar__p * BgradT / BB2            &
                              + v * (gamma-1.d0) * 0.5d0 * vv2 * particle_source(ms,mt)      &
                              - ZK_perp_num * lap_Vstar * lap_T
              Qvec_k(var_T) = - ZK_prof * gradT_gradVstar__k                                 &
                              - (ZK_par_T-ZK_prof) * BgradVstar__k * BgradT / BB2

              if(with_neutrals)then
                Qvec_p(var_T) = Qvec_p(var_T)                                      &
                              + v * (gamma-1.d0) * 0.5d0 * vv2 * source_neutral    &
                              + v * power_dens_teleport_ju                         &
                              - v * ksi_ion_norm * rho0_corr * rhon0_corr * Sion_T       &                              
                              - v * rho0_corr * rhon0_corr * LradDrays_T           &
                              - v * rho0_corr * rho0_corr  * LradDcont_T           &
                              - v * rho0_corr * frad_bg
              endif
              if(with_impurities)then
                Pvec_prev(var_T) =   Pvec_prev(var_T) &
                                   + v * rhoimp0_corr * (alpha_imp + dalpha_imp_dT*T0) * delta_g(mp,var_T,ms,mt)   &
                                   + v * T0_corr      * alpha_imp     * delta_g(mp,var_rhoimp,ms,mt)               &
                                   + v * (gamma-1.d0) * E_ion * delta_g(mp,var_rhoimp,ms,mt)                       &
                                   + v * (gamma-1.d0) * rhoimp0_corr * dE_ion_dT * delta_g(mp,var_T,ms,mt)         &
                                   + v * (gamma-1.d0) * E_ion_bg * (delta_g(mp,var_rho,ms,mt) - delta_g(mp,var_rhoimp,ms,mt))

                Qvec_p(var_T) = Qvec_p(var_T) &
                              + v * (- rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UgradT - T0 * alpha_imp * UgradRhoimp) &
                              - v * gamma * pf0 * divU                                                &
                              + v * (gamma-1.d0) * 0.5d0 * vv2 * (source_bg + source_imp)             &
                              - v * (rho0 + alpha_e*rhoimp0) * rhoimp0 * Lrad                         &
                              - v * (rho0 + alpha_e*rhoimp0) * frad_bg                                &
                              + v * (gamma-1.d0) * ( - rhoimp0 * dE_ion_dT * UgradT - E_ion * UgradRhoimp - E_ion_bg * (UgradRho - UgradRhoimp) )       &
                              - v * (gamma-1.d0) * rhoimp0 * E_ion * divU                             &
                              - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU                   &
                              - (gamma-1.d0) * E_ion * D_prof_imp * gradRhoimp_gradVstar__p           &
                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp / BB2  &
                              - (gamma-1.d0) * E_ion_bg * D_prof * (v_R*(rho0_R-rhoimp0_R) + v_Z*(rho0_Z-rhoimp0_Z))                         &
                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * (BgradRho-BgradRhoimp) / BB2
                              
                 Qvec_k(var_T) = Qvec_k(var_T) &
                               - (gamma-1.d0) * E_ion * D_prof_imp * gradrhoimp_gradVstar__k    &
                               - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp / BB2 &
                               - (gamma-1.d0) * E_ion_bg * D_prof * (v_p*(rho0_p-rhoimp0_p)) / (R*R)                                         &
                               - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * (BgradRho-BgradRhoimp) / BB2
              endif

            endif ! with_TiTe              
            !###################################################################################################
            !#  equation 10 (Neutrals density equation)                                                        #
            !###################################################################################################
            if(with_neutrals)then
              Pvec_prev(var_rhon) = v * delta_g(mp,var_rhon, ms,mt)

              Qvec_p(var_rhon) = - Dn0R * rhon0_R * v_R                &
                                 - Dn0Z * rhon0_Z * v_Z                &
                                 - v * rho0_corr * rhon0_corr * Sion_T &
                                 + v * rho0_corr * rho0_corr  * Srec_T &
                                 + v * source_neutral_drift            &
                                - Dn_perp_num * lap_Vstar * lap_Rhon
              Qvec_k(var_rhon) = - Dn0p * rhon0_p * v_p/R**2
            endif

            !###################################################################################################
            !#  equation 11 (impurity density equation)
            !###################################################################################################
            if(with_impurities)then
              Pvec_prev(var_rhoimp) = v * delta_g(mp,var_rhoimp,ms,mt)

              Qvec_p(var_rhoimp) = - v * ( rhoimp0_corr * divU + UgradRhoimp ) + v * source_imp      &
                                   - D_prof_imp * gradRhoimp_gradVstar__p                            &
                                   - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp / BB2      &
                                   - Dn_perp_num * lap_Vstar * lap_rhoimp
              Qvec_k(var_rhoimp) = - D_prof_imp * gradRhoimp_gradVstar__k                            &
                                   - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp / BB2
            endif

            if (use_vms) call add_vms_to_rhs()

            ! --- Fill Up the RHS
            if (use_fft) then
              index_ij =       n_var*n_degrees*(i-1) +       n_var*(j-1) + 1
              do ivar= 1,n_var
                RHS_p_ij(ivar) = tstep * Qvec_p(ivar) + zeta * Pvec_prev(ivar) * tstep / tstep_prev
                RHS_k_ij(ivar) = tstep * Qvec_k(ivar)

                ij = index_ij + (ivar-1)
                RHS_p(mp,ij)   =  RHS_p(mp,ij) + RHS_p_ij(ivar) * wst * R * xjac
                RHS_k(mp,ij)   =  RHS_k(mp,ij) + RHS_k_ij(ivar) * wst * R * xjac
              enddo
            else
              index_ij = n_tor_local*n_var*n_degrees*(i-1) + n_tor_local*n_var*(j-1) + im - n_tor_start +1
              do ivar= 1,n_var
                RHS_p_ij(ivar) = tstep * Qvec_p(ivar) + zeta * Pvec_prev(ivar) * tstep / tstep_prev
                RHS_k_ij(ivar) = tstep * Qvec_k(ivar)

                ij = index_ij + (ivar-1)*n_tor_local
                RHS(ij)        =  RHS(ij) + (RHS_p_ij(ivar) + RHS_k_ij(ivar)) * wst * R * xjac
              enddo
            endif

            do k=1,n_vertex_max

              do l=1,n_degrees

                do in =  n_tor_start, n_tor_end

                  ! --- Basis functions
                  bf    = H(k,l,ms,mt)   * element%size(k,l) * HHZ(in,mp)
                  bf_p  = H(k,l,ms,mt)   * element%size(k,l) * HHZ_p(in,mp)
                  bf_s  = H_s(k,l,ms,mt) * element%size(k,l) * HHZ(in,mp)
                  bf_t  = H_t(k,l,ms,mt) * element%size(k,l) * HHZ(in,mp)
                  bf_R = (   y_t(ms,mt) * bf_s - y_s(ms,mt) * bf_t ) / xjac
                  bf_Z = ( - x_t(ms,mt) * bf_s + x_s(ms,mt) * bf_t ) / xjac
                  bf_ss = H_ss(k,l,ms,mt) * element%size(k,l) * HHZ(in,mp)
                  bf_tt = H_tt(k,l,ms,mt) * element%size(k,l) * HHZ(in,mp)
                  bf_st = H_st(k,l,ms,mt) * element%size(k,l) * HHZ(in,mp)
                  bf_RR = (bf_ss * y_t(ms,mt)**2 - 2.d0*bf_st * y_s(ms,mt)*y_t(ms,mt) + bf_tt * y_s(ms,mt)**2  &
                         + bf_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                              &
                         + bf_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) )    / xjac**2               & 
                         - xjac_R * (bf_s * y_t(ms,mt) - bf_t * y_s(ms,mt)) / xjac**2
                  bf_ZZ = (bf_ss * x_t(ms,mt)**2 - 2.d0*bf_st * x_s(ms,mt)*x_t(ms,mt) + bf_tt * x_s(ms,mt)**2  &
                         + bf_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                              &
                         + bf_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) )       / xjac**2            & 
                         - xjac_Z * (- bf_s * x_t(ms,mt) + bf_t * x_s(ms,mt) ) / xjac**2

                  bf_pp  = H(k,l,ms,mt)   * element%size(k,l) * HHZ_pp(in,mp)
                  bf_sp  = H_s(k,l,ms,mt) * element%size(k,l) * HHZ_p(in,mp)
                  bf_tp  = H_t(k,l,ms,mt) * element%size(k,l) * HHZ_p(in,mp)
                  bf_Rp = (   y_t(ms,mt) * bf_sp - y_s(ms,mt) * bf_tp ) / xjac
                  bf_Zp = ( - x_t(ms,mt) * bf_sp + x_s(ms,mt) * bf_tp ) / xjac
                  bf_RZ = (- bf_ss * y_t(ms,mt)*x_t(ms,mt) - bf_tt * x_s(ms,mt)*y_s(ms,mt) &
                         + bf_st * (y_s(ms,mt)*x_t(ms,mt)  + y_t(ms,mt)*x_s(ms,mt)  ) &
                         - bf_s  * (x_st(ms,mt)*y_t(ms,mt) - x_tt(ms,mt)*y_s(ms,mt) ) &
                         - bf_t * (x_st(ms,mt)*y_s(ms,mt)  - x_ss(ms,mt)*y_t(ms,mt) ) ) / xjac**2             &
                         - xjac_R * (- bf_s * x_t(ms,mt) + bf_t * x_s(ms,mt) ) / xjac**2

                  UR    = bf    ;  UZ    = bf    ;  Up    = bf    ; T = bf
                  UR_R  = bf_R  ;  UZ_R  = bf_R  ;  Up_R  = bf_R  ; T_R = bf_R
                  UR_Z  = bf_Z  ;  UZ_Z  = bf_Z  ;  Up_Z  = bf_Z  ; T_Z = bf_Z
                  UR_p  = bf_p  ;  UZ_p  = bf_p  ;  Up_p  = bf_p  ; T_p = bf_p
                  UR_s  = bf_s  ;  UZ_s  = bf_s  ;  Up_s  = bf_s  ; T_s = bf_s
                  UR_t  = bf_t  ;  UZ_t  = bf_t  ;  Up_t  = bf_t  ; T_t = bf_t

                  AR    = bf    ;  AZ    = bf    ;  A3    = bf    ; Ti    = bf    ; Te    = bf    ; rho    = bf    ; rhon    = bf   ; rhoimp   = bf
                  AR_R  = bf_R  ;  AZ_R  = bf_R  ;  A3_R  = bf_R  ; Ti_R  = bf_R  ; Te_R  = bf_R  ; rho_R  = bf_R  ; rhon_R  = bf_R ; rhoimp_R = bf_R
                  AR_Z  = bf_Z  ;  AZ_Z  = bf_Z  ;  A3_Z  = bf_Z  ; Ti_Z  = bf_Z  ; Te_Z  = bf_Z  ; rho_Z  = bf_Z  ; rhon_Z  = bf_Z ; rhoimp_Z = bf_Z
                  AR_p  = bf_p  ;  AZ_p  = bf_p  ;  A3_p  = bf_p  ; Ti_p  = bf_p  ; Te_p  = bf_p  ; rho_p  = bf_p  ; rhon_p  = bf_p ; rhoimp_p = bf_p
                  AR_s  = bf_s  ;  AZ_s  = bf_s  ;  A3_s  = bf_s  ; Ti_s  = bf_s  ; Te_s  = bf_s  ; rho_s  = bf_s  ; rhon_s  = bf_s ; rhoimp_s = bf_s
                  AR_t  = bf_t  ;  AZ_t  = bf_t  ;  A3_t  = bf_t  ; Ti_t  = bf_T  ; Te_t  = bf_T  ; rho_t  = bf_T  ; rhon_t  = bf_T ; rhoimp_t = bf_t

                  AR_RR = bf_RR ; AR_RZ = bf_RZ ; AR_ZZ = bf_ZZ
                  AZ_RR = bf_RR ; AZ_RZ = bf_RZ ; AZ_ZZ = bf_ZZ
                  A3_RR = bf_RR ; A3_RZ = bf_RZ ; A3_ZZ = bf_ZZ

                  AR_Rp = bf_Rp ; AR_Zp  = bf_Zp ; AR_pp = bf_pp
                  AZ_Rp = bf_Rp ; AZ_Zp  = bf_Zp ; AZ_pp = bf_pp
                  A3_Rp = bf_Rp ; A3_Zp  = bf_Zp ; A3_pp = bf_pp

                  UR_RR = bf_RR ; UR_ZZ  = bf_ZZ ; UR_pp = bf_pp
                  UZ_RR = bf_RR ; UZ_ZZ  = bf_ZZ ; UZ_pp = bf_pp
                  Up_RR = bf_RR ; Up_ZZ  = bf_ZZ ; Up_pp = bf_pp

                  rho_RR= bf_RR ; rho_ZZ = bf_ZZ ; rho_pp= bf_pp
                  T_RR  = bf_RR ; T_ZZ   = bf_ZZ ; T_pp  = bf_pp
                  Ti_RR = bf_RR ; Ti_ZZ  = bf_ZZ ; Ti_pp = bf_pp
                  Te_RR = bf_RR ; Te_ZZ  = bf_ZZ ; Te_pp = bf_pp

                  rhon_RR= bf_RR   ; rhon_ZZ = bf_ZZ   ; rhon_pp= bf_pp
                  rhoimp_RR= bf_RR ; rhoimp_ZZ = bf_ZZ ; rhoimp_pp= bf_pp

                  ! --- Linearised quantities
                  BR0_AR    =   0.d0     ; BR0_AZ__n = - AZ_p / R ; BR0_A3 =   A3_Z / R
                  BZ0_AR__n =   AR_p / R ; BZ0_AZ    =   0.d0     ; BZ0_A3 = - A3_R / R
                  Bp0_AR    = - AR_Z     ; Bp0_AZ    =   AZ_R     ; Bp0_A3 =   0.d0

                  BB2_AR__p = 2.d0*(BR0_AR    * BR0                   + Bp0_AR * Bp0 )
                  BB2_AR__n = 2.d0*(                + BZ0_AR__n * BZ0                )
                  BB2_AZ__p = 2.d0*(                + BZ0_AZ    * BZ0 + Bp0_AZ * Bp0 )
                  BB2_AZ__n = 2.d0*(BR0_AZ__n * BR0                                  )
                  BB2_A3    = 2.d0*(BR0_A3    * BR0 + BZ0_A3    * BZ0 + Bp0_A3 * Bp0 )

                  BgradTi_AR__p = BR0_AR    * Ti0_R                     + Bp0_AR * Ti0_p / R
                  BgradTi_AR__n =                   + BZ0_AR__n * Ti0_Z
                  BgradTi_AZ__p =                   + BZ0_AZ    * Ti0_Z + Bp0_AZ * Ti0_p / R
                  BgradTi_AZ__n = BR0_AZ__n * Ti0_R
                  BgradTi_A3    = BR0_A3    * Ti0_R + BZ0_A3    * Ti0_Z + Bp0_A3 * Ti0_p / R
                  BgradTi_Ti__p = BR0 * Ti_R        + BZ0 * Ti_Z
                  BgradTi_Ti__n =                                         Bp0 * Ti_p / R

                  BgradTe_AR__p = BR0_AR    * Te0_R                     + Bp0_AR * Te0_p / R
                  BgradTe_AR__n =                   + BZ0_AR__n * Te0_Z
                  BgradTe_AZ__p =                   + BZ0_AZ    * Te0_Z + Bp0_AZ * Te0_p / R
                  BgradTe_AZ__n = BR0_AZ__n * Te0_R
                  BgradTe_A3    = BR0_A3    * Te0_R + BZ0_A3    * Te0_Z + Bp0_A3 * Te0_p / R
                  BgradTe_Te__p = BR0 * Te_R        + BZ0 * Te_Z
                  BgradTe_Te__n =                                         Bp0 * Te_p / R

                  BgradT_AR__p = BR0_AR    * T0_R                     + Bp0_AR * T0_p / R
                  BgradT_AR__n =                   + BZ0_AR__n * T0_Z
                  BgradT_AZ__p =                   + BZ0_AZ    * T0_Z + Bp0_AZ * T0_p / R
                  BgradT_AZ__n = BR0_AZ__n * T0_R
                  BgradT_A3    = BR0_A3    * T0_R  + BZ0_A3    * T0_Z  + Bp0_A3 * T0_p / R
                  BgradT_T__p  = BR0 * T_R         + BZ0       * T_Z
                  BgradT_T__n  =                                         Bp0 * T_p / R
                  
                  BgradRho_AR__p  = BR0_AR    * rho0_R                      + Bp0_AR * rho0_p / R
                  BgradRho_AR__n  =                    + BZ0_AR__n * rho0_Z
                  BgradRho_AZ__p  =                    + BZ0_AZ    * rho0_Z + Bp0_AZ * rho0_p / R
                  BgradRho_AZ__n  = BR0_AZ__n * rho0_R
                  BgradRho_A3     = BR0_A3    * rho0_R + BZ0_A3    * rho0_Z + Bp0_A3 * rho0_p / R
                  BgradRho_rho__p = BR0 * rho_R        + BZ0 * rho_Z
                  BgradRho_rho__n =                                           Bp0 * rho_p / R

                  BgradPe_AR__p  = rho0*BgradTe_AR__p + Te0*BgradRho_AR__p  
                  BgradPe_AR__n  = rho0*BgradTe_AR__n + Te0*BgradRho_AR__n  
                  BgradPe_AZ__p  = rho0*BgradTe_AZ__p + Te0*BgradRho_AZ__p  
                  BgradPe_AZ__n  = rho0*BgradTe_AZ__n + Te0*BgradRho_AZ__n  
                  BgradPe_A3     = rho0*BgradTe_A3    + Te0*BgradRho_A3     
                  BgradPe_rho__p = rho*BgradTe        + Te0*BgradRho_rho__p 
                  BgradPe_rho__n =                    + Te0*BgradRho_rho__n 
                  BgradPe_Te__p  = rho0*BgradTe_Te__p + Te *BgradRho        
                  BgradPe_Te__n  = rho0*BgradTe_Te__n                       

                  UgradUR_UR__p = UR  * UR0_R + UR0 * UR_R + UZ0 * UR_Z
                  UgradUR_UR__n = Up0 * UR_p  / R
                  UgradUR_UZ    = UZ  * UR0_Z
                  UgradUR_Up    = Up  * UR0_p / R

                  UgradUZ_UR    = UR  * UZ0_R
                  UgradUZ_UZ__p = UR0 * UZ_R + UZ * UZ0_Z + UZ0 * UZ_Z
                  UgradUZ_UZ__n = Up0 * UZ_p  / R
                  UgradUZ_Up    = Up  * UZ0_p / R

                  UgradUp_UR    = UR  * Up0_R
                  UgradUp_UZ    = UZ  * Up0_Z
                  UgradUp_Up__p = UR0 * Up_R + UZ0 * Up_Z + Up  * Up0_p / R
                  UgradUp_Up__n = Up0 * Up_p  / R

                  if(with_TiTe)then                  
                    UgradTi_UR    = UR * Ti0_R
                    UgradTi_UZ    = UZ * Ti0_Z
                    UgradTi_Up    = Up * Ti0_p / R
                    UgradTi_Ti__p = UR0 * Ti_R + UZ0 * Ti_Z
                    UgradTi_Ti__n = Up0 * Ti_p / R

                    UgradTe_UR    = UR * Te0_R
                    UgradTe_UZ    = UZ * Te0_Z
                    UgradTe_Up    = Up * Te0_p / R
                    UgradTe_Te__p = UR0 * Te_R + UZ0 * Te_Z
                    UgradTe_Te__n = Up0 * Te_p / R

                    UgradT_UR     = 0.d0
                    UgradT_UZ     = 0.d0
                    UgradT_Up     = 0.d0
                    UgradT_T__p   = 0.d0
                    UgradT_T__n   = 0.d0
                  else
                    UgradTi_UR    = 0.d0
                    UgradTi_UZ    = 0.d0
                    UgradTi_Up    = 0.d0
                    UgradTi_Ti__p = 0.d0
                    UgradTi_Ti__n = 0.d0

                    UgradTe_UR    = 0.d0
                    UgradTe_UZ    = 0.d0
                    UgradTe_Up    = 0.d0
                    UgradTe_Te__p = 0.d0
                    UgradTe_Te__n = 0.d0

                    UgradT_UR     = UR * T0_R
                    UgradT_UZ     = UZ * T0_Z
                    UgradT_Up     = Up * T0_p / R
                    UgradT_T__p   = UR0 * T_R + UZ0 * T_Z
                    UgradT_T__n   = Up0 * T_p / R
                  endif

                  UgradRho_UR     = UR * rho0_R
                  UgradRho_UZ     = UZ * rho0_Z
                  UgradRho_Up     = Up * rho0_p / R
                  UgradRho_rho__p = UR0 * rho_R + UZ0 * rho_Z
                  UgradRho_rho__n = Up0 * rho_p / R

                  divU_UR    = UR_R + UR / R
                  divU_UZ    = UZ_Z
                  divU_Up__n = Up_p / R

                  divRhoU_UR    = rho0 * divU_UR + UgradRho_UR
                  divRhoU_UZ    = rho0 * divU_UZ + UgradRho_UZ
                  divRhoU_Up__p = UgradRho_Up
                  divRhoU_Up__n = rho0 * divU_Up__n
                  divRhoU_rho__p = rho * divU + UgradRho_rho__p
                  divRhoU_rho__n = UgradRho_rho__n

                  VdiaR0_AR__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (                  - R*Bp0_AR*pi0_Z) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (  BZ0      *pi0_p - R*Bp0   *pi0_Z) * BB2_AR__p
                  VdiaR0_AR__n  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0_AR__n*pi0_p                 ) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (  BZ0      *pi0_p - R*Bp0   *pi0_Z) * BB2_AR__n
                  VdiaR0_AZ__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0_AZ   *pi0_p - R*Bp0_AZ*pi0_Z) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (  BZ0      *pi0_p - R*Bp0   *pi0_Z) * BB2_AZ__p
                  VdiaR0_AZ__n  = - tau_IC*F0 / (R * rho0_corr * BB2**2) * (  BZ0      *pi0_p - R*Bp0   *pi0_Z) * BB2_AZ__n
                  VdiaR0_A3__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0_A3   *pi0_p - R*Bp0_A3*pi0_Z) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (  BZ0      *pi0_p - R*Bp0   *pi0_Z) * BB2_A3
                  VdiaR0_A3__n  = 0.d0
                  VdiaR0_rho__p = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0*(rho*Ti0_p) - R*Bp0*(rho*Ti0_Z+rho_Z*Ti0)) &
                                  - tau_IC*F0 / (R * rho0_corr**2 * BB2) * (  BZ0*pi0_p       - R*Bp0*pi0_Z                ) * rho
                  VdiaR0_rho__n = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0*(rho_p*Ti0)                              )
                  VdiaR0_Ti__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0*(rho0_p*Ti) - R*Bp0*(rho0*Ti_Z+rho0_Z*Ti))
                  VdiaR0_Ti__n  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (  BZ0*(rho0*Ti_p)                              )

                  VdiaZ0_AR__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (R*BP0_AR*pi0_R -   BR0_AR   *pi0_p) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (R*BP0   *pi0_R -   BR0      *pi0_p) * BB2_AR__p
                  VdiaZ0_AR__n  = - tau_IC*F0 / (R * rho0_corr * BB2**2) * (R*BP0   *pi0_R -   BR0      *pi0_p) * BB2_AR__n
                  VdiaZ0_AZ__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (R*BP0_AZ*pi0_R                    ) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (R*BP0   *pi0_R -   BR0      *pi0_p) * BB2_AZ__p
                  VdiaZ0_AZ__n  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (               -   BR0_AZ__n*pi0_p) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (R*BP0   *pi0_R -   BR0      *pi0_p) * BB2_AZ__n
                  VdiaZ0_A3__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (R*BP0_A3*pi0_R -   BR0_A3   *pi0_p) &
                                  - tau_IC*F0 / (R * rho0_corr * BB2**2) * (R*BP0   *pi0_R -   BR0      *pi0_p) * BB2_A3
                  VdiaZ0_A3__n  = 0.d0
                  VdiaZ0_rho__p = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (R*BP0*(rho*Ti0_R+rho_R*Ti0) -   BR0*(rho*Ti0_p)) &
                                  - tau_IC*F0 / (R * rho0_corr**2 * BB2) * (R*BP0*pi0_R                 -   BR0*pi0_p      ) * rho
                  VdiaZ0_rho__n = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (                            -   BR0*(rho_p*Ti0))
                  VdiaZ0_Ti__p  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (R*BP0*(Ti*rho0_R+Ti_R*rho0) -   BR0*(Ti*rho0_p))
                  VdiaZ0_Ti__n  = + tau_IC*F0 / (R * rho0_corr * BB2   ) * (                            -   BR0*(Ti_p*rho0))

                  VdiaP0_AR__p  = + tau_IC*F0 / (    rho0_corr * BB2   ) * (  BR0_AR   *pi0_Z                    ) &
                                  - tau_IC*F0 / (    rho0_corr * BB2**2) * (  BR0      *pi0_Z -   BZ0      *pi0_R) * BB2_AR__p
                  VdiaP0_AR__n  = + tau_IC*F0 / (    rho0_corr * BB2   ) * (                  -   BZ0_AR__n*pi0_R) &
                                  - tau_IC*F0 / (    rho0_corr * BB2**2) * (  BR0      *pi0_Z -   BZ0      *pi0_R) * BB2_AR__n
                  VdiaP0_AZ__p  = + tau_IC*F0 / (    rho0_corr * BB2   ) * (                  -   BZ0_AZ   *pi0_R) &
                                  - tau_IC*F0 / (    rho0_corr * BB2**2) * (  BR0      *pi0_Z -   BZ0      *pi0_R) * BB2_AZ__p
                  VdiaP0_AZ__n  = + tau_IC*F0 / (    rho0_corr * BB2   ) * (  BR0_AZ__n*pi0_Z                    ) &
                                  - tau_IC*F0 / (    rho0_corr * BB2**2) * (  BR0      *pi0_Z -   BZ0      *pi0_R) * BB2_AZ__n
                  VdiaP0_A3__p  = + tau_IC*F0 / (    rho0_corr * BB2   ) * (  BR0_A3   *pi0_Z -   BZ0_A3   *pi0_R) &
                                  - tau_IC*F0 / (    rho0_corr * BB2**2) * (  BR0      *pi0_Z -   BZ0      *pi0_R) * BB2_A3
                  VdiaP0_A3__n  = 0.d0
                  VdiaP0_rho__p = + tau_IC*F0 / (    rho0_corr * BB2   ) * (  BR0*(rho*Ti0_Z+rho_Z*Ti0) -   BZ0*(rho*Ti0_R+rho_R*Ti0)) &
                                  - tau_IC*F0 / (    rho0_corr**2 * BB2) * (  BR0*pi0_Z                 -   BZ0*pi0_R                ) * rho
                  VdiaP0_rho__n = 0.d0
                  VdiaP0_Ti__p  = + tau_IC*F0 / (    rho0_corr * BB2   ) * (  BR0*(rho0*Ti_Z+rho0_Z*Ti) -   BZ0*(rho0*Ti_R+rho0_R*Ti))
                  VdiaP0_Ti__n  = 0.d0

                  VdiaGradUR_AR__p  = VdiaR0_AR__p  * UR0_R + VdiaZ0_AR__p  * UR0_Z + VdiaP0_AR__p  * UR0_p / R
                  VdiaGradUR_AR__n  = VdiaR0_AR__n  * UR0_R + VdiaZ0_AR__n  * UR0_Z + VdiaP0_AR__n  * UR0_p / R
                  VdiaGradUR_AZ__p  = VdiaR0_AZ__p  * UR0_R + VdiaZ0_AZ__p  * UR0_Z + VdiaP0_AZ__p  * UR0_p / R
                  VdiaGradUR_AZ__n  = VdiaR0_AZ__n  * UR0_R + VdiaZ0_AZ__n  * UR0_Z + VdiaP0_AZ__n  * UR0_p / R
                  VdiaGradUR_A3__p  = VdiaR0_A3__p  * UR0_R + VdiaZ0_A3__p  * UR0_Z + VdiaP0_A3__p  * UR0_p / R
                  VdiaGradUR_A3__n  = VdiaR0_A3__n  * UR0_R + VdiaZ0_A3__n  * UR0_Z + VdiaP0_A3__n  * UR0_p / R
                  VdiaGradUR_rho__p = VdiaR0_rho__p * UR0_R + VdiaZ0_rho__p * UR0_Z + VdiaP0_rho__p * UR0_p / R
                  VdiaGradUR_rho__n = VdiaR0_rho__n * UR0_R + VdiaZ0_rho__n * UR0_Z + VdiaP0_rho__n * UR0_p / R
                  VdiaGradUR_Ti__p  = VdiaR0_Ti__p  * UR0_R + VdiaZ0_Ti__p  * UR0_Z + VdiaP0_Ti__p  * UR0_p / R
                  VdiaGradUR_Ti__n  = VdiaR0_Ti__n  * UR0_R + VdiaZ0_Ti__n  * UR0_Z + VdiaP0_Ti__n  * UR0_p / R
                  VdiaGradUR_UR__p  = VdiaR0        * UR_R  + VdiaZ0        * UR_Z
                  VdiaGradUR_UR__n  =                                               + VdiaP0        * UR_p  / R

                  VdiaGradUZ_AR__p  = VdiaR0_AR__p  * UZ0_R + VdiaZ0_AR__p  * UZ0_Z + VdiaP0_AR__p  * UZ0_p / R
                  VdiaGradUZ_AR__n  = VdiaR0_AR__n  * UZ0_R + VdiaZ0_AR__n  * UZ0_Z + VdiaP0_AR__n  * UZ0_p / R
                  VdiaGradUZ_AZ__p  = VdiaR0_AZ__p  * UZ0_R + VdiaZ0_AZ__p  * UZ0_Z + VdiaP0_AZ__p  * UZ0_p / R
                  VdiaGradUZ_AZ__n  = VdiaR0_AZ__n  * UZ0_R + VdiaZ0_AZ__n  * UZ0_Z + VdiaP0_AZ__n  * UZ0_p / R
                  VdiaGradUZ_A3__p  = VdiaR0_A3__p  * UZ0_R + VdiaZ0_A3__p  * UZ0_Z + VdiaP0_A3__p  * UZ0_p / R
                  VdiaGradUZ_A3__n  = VdiaR0_A3__n  * UZ0_R + VdiaZ0_A3__n  * UZ0_Z + VdiaP0_A3__n  * UZ0_p / R
                  VdiaGradUZ_rho__p = VdiaR0_rho__p * UZ0_R + VdiaZ0_rho__p * UZ0_Z + VdiaP0_rho__p * UZ0_p / R
                  VdiaGradUZ_rho__n = VdiaR0_rho__n * UZ0_R + VdiaZ0_rho__n * UZ0_Z + VdiaP0_rho__n * UZ0_p / R
                  VdiaGradUZ_Ti__p  = VdiaR0_Ti__p  * UZ0_R + VdiaZ0_Ti__p  * UZ0_Z + VdiaP0_Ti__p  * UZ0_p / R
                  VdiaGradUZ_Ti__n  = VdiaR0_Ti__n  * UZ0_R + VdiaZ0_Ti__n  * UZ0_Z + VdiaP0_Ti__n  * UZ0_p / R
                  VdiaGradUZ_UZ__p  = VdiaR0        * UZ_R  + VdiaZ0        * UZ_Z
                  VdiaGradUZ_UZ__n  =                                               + VdiaP0        * UZ_p  / R

                  VdiaGradUp_AR__p  = VdiaR0_AR__p  * Up0_R + VdiaZ0_AR__p  * Up0_Z + VdiaP0_AR__p  * Up0_p / R
                  VdiaGradUp_AR__n  = VdiaR0_AR__n  * Up0_R + VdiaZ0_AR__n  * Up0_Z + VdiaP0_AR__n  * Up0_p / R
                  VdiaGradUp_AZ__p  = VdiaR0_AZ__p  * Up0_R + VdiaZ0_AZ__p  * Up0_Z + VdiaP0_AZ__p  * Up0_p / R
                  VdiaGradUp_AZ__n  = VdiaR0_AZ__n  * Up0_R + VdiaZ0_AZ__n  * Up0_Z + VdiaP0_AZ__n  * Up0_p / R
                  VdiaGradUp_A3__p  = VdiaR0_A3__p  * Up0_R + VdiaZ0_A3__p  * Up0_Z + VdiaP0_A3__p  * Up0_p / R
                  VdiaGradUp_A3__n  = VdiaR0_A3__n  * Up0_R + VdiaZ0_A3__n  * Up0_Z + VdiaP0_A3__n  * Up0_p / R
                  VdiaGradUp_rho__p = VdiaR0_rho__p * Up0_R + VdiaZ0_rho__p * Up0_Z + VdiaP0_rho__p * Up0_p / R
                  VdiaGradUp_rho__n = VdiaR0_rho__n * Up0_R + VdiaZ0_rho__n * Up0_Z + VdiaP0_rho__n * Up0_p / R
                  VdiaGradUp_Ti__p  = VdiaR0_Ti__p  * Up0_R + VdiaZ0_Ti__p  * Up0_Z + VdiaP0_Ti__p  * Up0_p / R
                  VdiaGradUp_Ti__n  = VdiaR0_Ti__n  * Up0_R + VdiaZ0_Ti__n  * Up0_Z + VdiaP0_Ti__n  * Up0_p / R
                  VdiaGradUp_Up__p  = VdiaR0        * Up_R  + VdiaZ0        * Up_Z
                  VdiaGradUp_Up__n  =                                               + VdiaP0        * Up_p  / R

                  !if (NEO) then ! can't remember, I think only the RHS is needed because it's small. maybe all this can be removed...
                  if (.false.) then
                    if (Btht.le. 1.d-10) then
                      Btht_AR__p = 0.d0
                      Btht_AR__n = 0.d0
                      Btht_AZ__p = 0.d0
                      Btht_AZ__n = 0.d0
                      Btht_A3    = 0.d0
                    else
                      Btht_AR__p = 0.d0
                      Btht_AR__n = 0.5*(BR0**2 + BZ0**2)**(-0.5) * 2.0*(BZ0*BZ0_AR__n)
                      Btht_AZ__p = 0.d0
                      Btht_AZ__n = 0.5*(BR0**2 + BZ0**2)**(-0.5) * 2.0*(BR0*BR0_AZ__n)
                      Btht_A3    = 0.5*(BR0**2 + BZ0**2)**(-0.5) * 2.0*(BR0*BR0_A3 + BZ0*BZ0_A3)
                    endif
                    
                    Vtht_AR__p  = + ( BR0      *(VdiaR0_AR__p) + BZ0      *(VdiaZ0_AR__p) ) / Btht &
                                  - ( BR0      *(UR0+VdiaR0)   + BZ0      *(UZ0+VdiaZ0)   ) / Btht**2 * Btht_AR__p
                    Vtht_AR__n  = + ( BR0      *(VdiaR0_AR__n) + BZ0      *(VdiaZ0_AR__n) ) / Btht &
                                  + (                          + BZ0_AR__n*(UZ0+VdiaZ0)   ) / Btht &
                                  - ( BR0      *(UR0+VdiaR0)   + BZ0      *(UZ0+VdiaZ0)   ) / Btht**2 * Btht_AR__n
                    Vtht_AZ__p  = + ( BR0      *(VdiaR0_AZ__p) + BZ0      *(VdiaZ0_AZ__p) ) / Btht &
                                  - ( BR0      *(UR0+VdiaR0)   + BZ0      *(UZ0+VdiaZ0)   ) / Btht**2 * Btht_AZ__p
                    Vtht_AZ__n  = + ( BR0      *(VdiaR0_AZ__n) + BZ0      *(VdiaZ0_AZ__n) ) / Btht &
                                  + ( BR0_AZ__n*(UR0+VdiaR0)                              ) / Btht &
                                  - ( BR0      *(UR0+VdiaR0)   + BZ0      *(UZ0+VdiaZ0)   ) / Btht**2 * Btht_AZ__n
                    Vtht_A3__p  = + ( BR0      *(VdiaR0_A3__p) + BZ0      *(VdiaZ0_A3__p) ) / Btht &
                                  + ( BR0_A3   *(UR0+VdiaR0)   + BZ0_A3   *(UZ0+VdiaZ0)   ) / Btht &
                                  - ( BR0      *(UR0+VdiaR0)   + BZ0      *(UZ0+VdiaZ0)   ) / Btht**2 * Btht_A3
                    Vtht_A3__n  = + ( BR0      *(VdiaR0_A3__n) + BZ0      *(VdiaZ0_A3__n) ) / Btht
                    Vtht_rho__p = + ( BR0*(UR0+VdiaR0_rho__p) + BZ0*(UZ0+VdiaZ0_rho__p) ) / Btht
                    Vtht_rho__n = + ( BR0*(UR0+VdiaR0_rho__n) + BZ0*(UZ0+VdiaZ0_rho__n) ) / Btht
                    Vtht_Ti__p  = + ( BR0*(UR0+VdiaR0_Ti__p ) + BZ0*(UZ0+VdiaZ0_Ti__p ) ) / Btht
                    Vtht_Ti__n  = + ( BR0*(UR0+VdiaR0_Ti__n ) + BZ0*(UZ0+VdiaZ0_Ti__n ) ) / Btht
                    Vtht_UR     = + ( BR0*UR ) / Btht
                    Vtht_UZ     = + ( BZ0*UZ ) / Btht
                    
                    Vneo_AR__p = -aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht    * ( BR0*Bp0_AR*Ti0_Z    - BZ0*Bp0_AR*Ti0_R   ) &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2**2 / Btht    * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * BB2_AR__p &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht**2 * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * Btht_AR__p
                    Vneo_AR__n = -aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht    * (                     - BZ0_AR__n*Bp0*Ti0_R) &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2**2 / Btht    * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * BB2_AR__n &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht**2 * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * Btht_AR__n
                    Vneo_AZ__p = -aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht    * ( BR0*Bp0_AZ*Ti0_Z    - BZ0*Bp0_AZ*Ti0_R   ) &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2**2 / Btht    * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * BB2_AZ__p &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht**2 * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * Btht_AZ__p
                    Vneo_AZ__n = -aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht    * ( BR0_AZ__n*Bp0*Ti0_Z                      ) &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2**2 / Btht    * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * BB2_AZ__n &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht**2 * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * Btht_AZ__n
                    Vneo_A3__p = -aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht    * ( BR0_A3*Bp0*Ti0_Z    - BZ0_A3*Bp0*Ti0_R   ) &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2**2 / Btht    * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * BB2_A3 &
                                 +aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht**2 * ( BR0*Bp0*Ti0_Z       - BZ0*Bp0*Ti0_R      ) * Btht_A3
                    Vneo_A3__n = 0.d0
                    Vneo_Ti__p = -aki_neo_prof(ms,mt) * tau_IC*F0 / BB2    / Btht    * ( BR0*Bp0*Ti_Z        - BZ0*Bp0*Ti_R       )
                    Vneo_Ti__n = 0.d0

                    PneoR_AR__p  = +amu_neo_prof(ms,mt) * rho0 * BB2_AR__p/Btht**3 * BR0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_AR__p  - Vneo_AR__p) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BR0       * (Vtht        - Vneo      ) * 3.0 * Btht_AR__p
                    PneoR_AR__n  = +amu_neo_prof(ms,mt) * rho0 * BB2_AR__n/Btht**3 * BR0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_AR__n  - Vneo_AR__n) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BR0       * (Vtht        - Vneo      ) * 3.0 * Btht_AR__n
                    PneoR_AZ__p  = +amu_neo_prof(ms,mt) * rho0 * BB2_AZ__p/Btht**3 * BR0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_AZ__p  - Vneo_AZ__p) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BR0       * (Vtht        - Vneo      ) * 3.0 * Btht_AZ__p
                    PneoR_AZ__n  = +amu_neo_prof(ms,mt) * rho0 * BB2_AZ__n/Btht**3 * BR0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0_AZ__n * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_AZ__n  - Vneo_AZ__n) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BR0       * (Vtht        - Vneo      ) * 3.0 * Btht_AZ__n
                    PneoR_A3__p  = +amu_neo_prof(ms,mt) * rho0 * BB2_A3   /Btht**3 * BR0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0_A3    * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_A3__p  - Vneo_A3__p) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BR0       * (Vtht        - Vneo      ) * 3.0 * Btht_A3
                    PneoR_A3__n  = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_A3__n  - Vneo_A3__n)
                    PneoR_rho__p = +amu_neo_prof(ms,mt) * rho  * BB2      /Btht**3 * BR0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_rho__p             )
                    PneoR_rho__n = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_rho__n             )
                    PneoR_Ti__p  = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_Ti__p  - Vneo_Ti__p)
                    PneoR_Ti__n  = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_Ti__n  - Vneo_Ti__n)
                    PneoR_UR     = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_UR                 )
                    PneoR_UZ     = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BR0       * (Vtht_UZ                 )
                    
                    PneoZ_AR__p  = +amu_neo_prof(ms,mt) * rho0 * BB2_AR__p/Btht**3 * BZ0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_AR__p  - Vneo_AR__p) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BZ0       * (Vtht        - Vneo      ) * 3.0 * Btht_AR__p
                    PneoZ_AR__n  = +amu_neo_prof(ms,mt) * rho0 * BB2_AR__n/Btht**3 * BZ0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0_AR__n * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_AR__n  - Vneo_AR__n) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BZ0       * (Vtht        - Vneo      ) * 3.0 * Btht_AR__n
                    PneoZ_AZ__p  = +amu_neo_prof(ms,mt) * rho0 * BB2_AZ__p/Btht**3 * BZ0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_AZ__p  - Vneo_AZ__p) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BZ0       * (Vtht        - Vneo      ) * 3.0 * Btht_AZ__p
                    PneoZ_AZ__n  = +amu_neo_prof(ms,mt) * rho0 * BB2_AZ__n/Btht**3 * BZ0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_AZ__n  - Vneo_AZ__n) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BZ0       * (Vtht        - Vneo      ) * 3.0 * Btht_AZ__n
                    PneoZ_A3__p  = +amu_neo_prof(ms,mt) * rho0 * BB2_A3   /Btht**3 * BZ0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0_A3    * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_A3__p  - Vneo_A3__p) &
                                   -amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**4 * BZ0       * (Vtht        - Vneo      ) * 3.0 * Btht_A3
                    PneoZ_A3__n  = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_A3__n  - Vneo_A3__n)
                    PneoZ_rho__p = +amu_neo_prof(ms,mt) * rho  * BB2      /Btht**3 * BZ0       * (Vtht        - Vneo      ) &
                                   +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_rho__p             )
                    PneoZ_rho__n = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_rho__n             )
                    PneoZ_Ti__p  = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_Ti__p  - Vneo_Ti__p)
                    PneoZ_Ti__n  = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_Ti__n  - Vneo_Ti__n)
                    PneoZ_UR     = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_UR                 )
                    PneoZ_UZ     = +amu_neo_prof(ms,mt) * rho0 * BB2      /Btht**3 * BZ0       * (Vtht_UZ                 )
                  else
                    PneoR_AR__p  = 0.d0 ; PneoZ_AR__p  = 0.d0
                    PneoR_AR__n  = 0.d0 ; PneoZ_AR__n  = 0.d0
                    PneoR_AZ__p  = 0.d0 ; PneoZ_AZ__p  = 0.d0
                    PneoR_AZ__n  = 0.d0 ; PneoZ_AZ__n  = 0.d0
                    PneoR_A3__p  = 0.d0 ; PneoZ_A3__p  = 0.d0
                    PneoR_A3__n  = 0.d0 ; PneoZ_A3__n  = 0.d0
                    PneoR_rho__p = 0.d0 ; PneoZ_rho__p = 0.d0
                    PneoR_rho__n = 0.d0 ; PneoZ_rho__n = 0.d0
                    PneoR_Ti__p  = 0.d0 ; PneoZ_Ti__p  = 0.d0
                    PneoR_Ti__n  = 0.d0 ; PneoZ_Ti__n  = 0.d0
                    PneoR_UR     = 0.d0 ; PneoZ_UR     = 0.d0
                    PneoR_UZ     = 0.d0 ; PneoZ_UZ     = 0.d0
                  endif

                  Qconv_UR_AR__p  =                                           - v * rho0 * ( VdiaGradUR_AR__p  - VdiaP0_AR__p *Up0 / R )
                  Qconv_UR_AR__n  =                                           - v * rho0 * ( VdiaGradUR_AR__n  - VdiaP0_AR__n *Up0 / R )
                  Qconv_UR_AZ__p  =                                           - v * rho0 * ( VdiaGradUR_AZ__p  - VdiaP0_AZ__p *Up0 / R )
                  Qconv_UR_AZ__n  =                                           - v * rho0 * ( VdiaGradUR_AZ__n  - VdiaP0_AZ__n *Up0 / R )
                  Qconv_UR_A3__p  =                                           - v * rho0 * ( VdiaGradUR_A3__p  - VdiaP0_A3__p *Up0 / R )
                  Qconv_UR_A3__n  =                                           - v * rho0 * ( VdiaGradUR_A3__n  - VdiaP0_A3__n *Up0 / R )
                  Qconv_UR_rho__p = - v * rho  * ( UgradUR - Up0**2  / R )    - v * rho0 * ( VdiaGradUR_rho__p - VdiaP0_rho__p*Up0 / R ) &
                                                                              - v * rho  * ( VdiaGradUR        - VdiaP0       *Up0 / R )
                  Qconv_UR_rho__n =                                           - v * rho0 * ( VdiaGradUR_rho__n - VdiaP0_rho__n*Up0 / R )
                  Qconv_UR_Ti__p  =                                           - v * rho0 * ( VdiaGradUR_Ti__p  - VdiaP0_Ti__p *Up0 / R )
                  Qconv_UR_Ti__n  =                                           - v * rho0 * ( VdiaGradUR_Ti__n  - VdiaP0_Ti__n *Up0 / R )
                  Qconv_UR_UR__p  = - v * rho0 * ( UgradUR_UR__p         )    - v * rho0 * ( VdiaGradUR_UR__p                          )
                  Qconv_UR_UR__n  = - v * rho0 * ( UgradUR_UR__n         )    - v * rho0 * ( VdiaGradUR_UR__n                          )
                  Qconv_UR_UZ__p  = - v * rho0 * ( UgradUR_UZ            )
                  Qconv_UR_UZ__n  = 0.d0
                  Qconv_UR_Up__p  = - v * rho0 * ( UgradUR_Up-2.0*Up*Up0**2/R)- v * rho0 * (                   - VdiaP0       *Up  / R )
                  Qconv_UR_Up__n  = 0.d0

                  Qconv_UZ_AR__p  =                                           - v * rho0 * VdiaGradUZ_AR__p 
                  Qconv_UZ_AR__n  =                                           - v * rho0 * VdiaGradUZ_AR__n 
                  Qconv_UZ_AZ__p  =                                           - v * rho0 * VdiaGradUZ_AZ__p 
                  Qconv_UZ_AZ__n  =                                           - v * rho0 * VdiaGradUZ_AZ__n 
                  Qconv_UZ_A3__p  =                                           - v * rho0 * VdiaGradUZ_A3__p 
                  Qconv_UZ_A3__n  =                                           - v * rho0 * VdiaGradUZ_A3__n 
                  Qconv_UZ_rho__p = - v * rho  * UgradUZ                      - v * rho0 * VdiaGradUZ_rho__p - v * rho  * VdiaGradUZ
                  Qconv_UZ_rho__n =                                           - v * rho0 * VdiaGradUZ_rho__n
                  Qconv_UZ_Ti__p  =                                           - v * rho0 * VdiaGradUZ_Ti__p
                  Qconv_UZ_Ti__n  =                                           - v * rho0 * VdiaGradUZ_Ti__n
                  Qconv_UZ_UR__p  = - v * rho0 * UgradUZ_UR
                  Qconv_UZ_UR__n  = 0.d0
                  Qconv_UZ_UZ__p  = - v * rho0 * UgradUZ_UZ__p                - v * rho0 * VdiaGradUZ_UZ__p
                  Qconv_UZ_UZ__n  = - v * rho0 * UgradUZ_UZ__n                - v * rho0 * VdiaGradUZ_UZ__n
                  Qconv_UZ_Up__p  = - v * rho0 * UgradUZ_Up
                  Qconv_UZ_Up__n  = 0.d0

                  Qconv_Up_AR__p  =                                           - v * rho0 * ( VdiaGradUp_AR__p  + VdiaP0_AR__p *UR0 / R )
                  Qconv_Up_AR__n  =                                           - v * rho0 * ( VdiaGradUp_AR__n  + VdiaP0_AR__n *UR0 / R )
                  Qconv_Up_AZ__p  =                                           - v * rho0 * ( VdiaGradUp_AZ__p  + VdiaP0_AZ__p *UR0 / R )
                  Qconv_Up_AZ__n  =                                           - v * rho0 * ( VdiaGradUp_AZ__n  + VdiaP0_AZ__n *UR0 / R )
                  Qconv_Up_A3__p  =                                           - v * rho0 * ( VdiaGradUp_A3__p  + VdiaP0_A3__p *UR0 / R )
                  Qconv_Up_A3__n  =                                           - v * rho0 * ( VdiaGradUp_A3__n  + VdiaP0_A3__n *UR0 / R )
                  Qconv_Up_rho__p = - v * rho  * ( UgradUp + UR0*Up0 / R )    - v * rho0 * ( VdiaGradUp_rho__p + VdiaP0_rho__p*UR0 / R ) &
                                                                              - v * rho  * ( VdiaGradUp        + VdiaP0       *UR0 / R )
                  Qconv_Up_rho__n =                                           - v * rho0 * ( VdiaGradUp_rho__n + VdiaP0_rho__n*UR0 / R )
                  Qconv_Up_Ti__p  =                                           - v * rho0 * ( VdiaGradUp_Ti__p  + VdiaP0_Ti__p *UR0 / R )
                  Qconv_Up_Ti__n  =                                           - v * rho0 * ( VdiaGradUp_Ti__n  + VdiaP0_Ti__n *UR0 / R )
                  Qconv_Up_UR__p  = - v * rho0 * ( UgradUp_UR    + UR*Up0 / R)- v * rho0 * (                   + VdiaP0       *UR  / R )
                  Qconv_Up_UR__n  = 0.d0
                  Qconv_Up_UZ__p  = - v * rho0 * ( UgradUp_UZ                )
                  Qconv_Up_UZ__n  = 0.d0
                  Qconv_Up_Up__p  = - v * rho0 * ( UgradUp_Up__p + UR0*Up / R)- v * rho0 * ( VdiaGradUp_Up__p                          )
                  Qconv_Up_Up__n  = - v * rho0 * ( UgradUp_Up__n             )- v * rho0 * ( VdiaGradUp_Up__n                          )

                  BgradVstar_AR__p = BR0_AR    * v_R
                  BgradVstar_AR__n = BZ0_AR__n * v_Z
                  BgradVstar_AR__k = Bp0_AR    * v_p / R

                  BgradVstar_AZ__n = BR0_AZ__n * v_R
                  BgradVstar_AZ__p = BZ0_AZ    * v_Z
                  BgradVstar_AZ__k = Bp0_AZ    * v_p / R

                  BgradVstar_A3__p = BR0_A3 * v_R  + BZ0_A3 * v_Z
                  BgradVstar_A3__k = Bp0_A3 * v_p / R

                  VdiaGradVstar_AR__p   = VdiaR0_AR__p * v_R + VdiaZ0_AR__p * v_Z
                  VdiaGradVstar_AR__n   = VdiaR0_AR__n * v_R + VdiaZ0_AR__n * v_Z
                  VdiaGradVstar_AR__k   = VdiaP0_AR__p * v_p / R
                  VdiaGradVstar_AR__kn  = VdiaP0_AR__n * v_p / R

                  VdiaGradVstar_AZ__p   = VdiaR0_AZ__p * v_R + VdiaZ0_AZ__p * v_Z
                  VdiaGradVstar_AZ__n   = VdiaR0_AZ__n * v_R + VdiaZ0_AZ__n * v_Z
                  VdiaGradVstar_AZ__k   = VdiaP0_AZ__p * v_p / R
                  VdiaGradVstar_AZ__kn  = VdiaP0_AZ__n * v_p / R

                  VdiaGradVstar_A3__p   = VdiaR0_A3__p * v_R + VdiaZ0_A3__p * v_Z
                  VdiaGradVstar_A3__n   = VdiaR0_A3__n * v_R + VdiaZ0_A3__n * v_Z
                  VdiaGradVstar_A3__k   = VdiaP0_A3__p * v_p / R
                  VdiaGradVstar_A3__kn  = VdiaP0_A3__n * v_p / R

                  VdiaGradVstar_rho__p  = VdiaR0_rho__p * v_R + VdiaZ0_rho__p * v_Z
                  VdiaGradVstar_rho__n  = VdiaR0_rho__n * v_R + VdiaZ0_rho__n * v_Z
                  VdiaGradVstar_rho__k  = VdiaP0_rho__p * v_p / R
                  VdiaGradVstar_rho__kn = VdiaP0_rho__n * v_p / R

                  VdiaGradVstar_Ti__p   = VdiaR0_Ti__p * v_R + VdiaZ0_Ti__p * v_Z
                  VdiaGradVstar_Ti__n   = VdiaR0_Ti__n * v_R + VdiaZ0_Ti__n * v_Z
                  VdiaGradVstar_Ti__k   = VdiaP0_Ti__p * v_p / R
                  VdiaGradVstar_Ti__kn  = VdiaP0_Ti__n * v_p / R

                  JxB_UR_AR__p  = - BR0_AR * BgradVstar__p - BR0 * BgradVstar_AR__p &
                                  - 2.0*Bp0*Bp0_AR * v / R + ( v_R + v / R ) * ( 0.5d0 * BB2_AR__p )
                  JxB_UR_AR__n  = - BR0 * BgradVstar_AR__n + ( v_R + v / R ) * ( 0.5d0 * BB2_AR__n )
                  JxB_UR_AR__k  = - BR0_AR * BgradVstar__k - BR0 * BgradVstar_AR__k
                  JxB_UR_AR__kn = 0.d0

                  JxB_UR_AZ__p  = - BR0       * BgradVstar_AZ__p - 2.0*Bp0*Bp0_AZ * v / R + ( v_R + v / R ) * ( 0.5d0 * BB2_AZ__p )
                  JxB_UR_AZ__n  = - BR0_AZ__n * BgradVstar__p    - BR0 * BgradVstar_AZ__n + ( v_R + v / R ) * ( 0.5d0 * BB2_AZ__n )
                  JxB_UR_AZ__k  = - BR0       * BgradVstar_AZ__k
                  JxB_UR_AZ__kn = - BR0_AZ__n * BgradVstar__k

                  JxB_UR_A3__p  = - BR0_A3 * BgradVstar__p - BR0 * BgradVstar_A3__p &
                                  - 2.0*Bp0*Bp0_A3 * v / R + ( v_R + v / R ) * ( 0.5d0 * BB2_A3 )
                  JxB_UR_A3__n  = 0.d0
                  JxB_UR_A3__k  = - BR0_A3 * BgradVstar__k - BR0 * BgradVstar_A3__k
                  JxB_UR_A3__kn = 0.d0

                  JxB_UZ_AR__p  = - BZ0       * BgradVstar_AR__p                          + v_Z * ( 0.5d0 * BB2_AR__p)
                  JxB_UZ_AR__n  = - BZ0_AR__n * BgradVstar__p - BZ0 * BgradVstar_AR__n    + v_Z * ( 0.5d0 * BB2_AR__n)
                  JxB_UZ_AR__k  = - BZ0       * BgradVstar_AR__k
                  JxB_UZ_AR__kn = - BZ0_AR__n * BgradVstar__k

                  JxB_UZ_AZ__p  = - BZ0_AZ * BgradVstar__p - BZ0 * BgradVstar_AZ__p + v_Z * ( 0.5d0 * BB2_AZ__p)
                  JxB_UZ_AZ__n  = - BZ0    * BgradVstar_AZ__n                       + v_Z * ( 0.5d0 * BB2_AZ__n)
                  JxB_UZ_AZ__k  = - BZ0_AZ * BgradVstar__k - BZ0 * BgradVstar_AZ__k
                  JxB_UZ_AZ__kn = 0.d0

                  JxB_UZ_A3__p  = - BZ0_A3 * BgradVstar__p - BZ0 * BgradVstar_A3__p + v_Z * ( 0.5d0 * BB2_A3)
                  JxB_UZ_A3__n  = 0.d0
                  JxB_UZ_A3__k  = - BZ0_A3 * BgradVstar__k - BZ0 * BgradVstar_A3__k
                  JxB_UZ_A3__kn = 0.d0

                  JxB_Up_AR__p  = - Bp0_AR * BgradVstar__p - Bp0 * BgradVstar_AR__p + Bp0_AR*BR0* v / R + Bp0*BR0_AR* v / R
                  JxB_Up_AR__n  = - Bp0    * BgradVstar_AR__n
                  JxB_Up_AR__k  = - Bp0_AR * BgradVstar__k - Bp0 * BgradVstar_AR__k + ( v_p/ R ) * ( 0.5d0 * BB2_AR__p )
                  JxB_Up_AR__kn = + ( v_p/ R ) * ( 0.5d0 * BB2_AR__n )

                  JxB_Up_AZ__p  = - Bp0_AZ * BgradVstar__p - Bp0 * BgradVstar_AZ__p + Bp0_AZ*BR0* v / R
                  JxB_Up_AZ__n  = - Bp0    * BgradVstar_AZ__n                       + Bp0*BR0_AZ__n* v / R
                  JxB_Up_AZ__k  = - Bp0_AZ * BgradVstar__k - Bp0 * BgradVstar_AZ__k + ( v_p/ R ) * ( 0.5d0 * BB2_AZ__p )
                  JxB_Up_AZ__kn = + ( v_p/ R ) * ( 0.5d0 * BB2_AZ__n )

                  JxB_Up_A3__p  = - Bp0_A3 * BgradVstar__p - Bp0 * BgradVstar_A3__p + Bp0_A3*BR0* v / R + Bp0*BR0_A3* v / R
                  JxB_Up_A3__n  = 0.d0
                  JxB_Up_A3__k  = - Bp0_A3 * BgradVstar__k - Bp0 * BgradVstar_A3__k + ( v_p/ R ) * ( 0.5d0 * BB2_A3 )
                  JxB_Up_A3__kn = 0.d0

                  gradRho_gradVstar_rho__p  = rho_R * v_R  + rho_Z * v_Z
                  gradRho_gradVstar_rho__kn = (rho_p / R) * (v_p  / R)

                  gradTi_gradVstar_Ti__p  = Ti_R * v_R  + Ti_Z * v_Z
                  gradTi_gradVstar_Ti__kn = (Ti_p / R) * (v_p  / R)

                  gradTe_gradVstar_Te__p  = Te_R * v_R  + Te_Z * v_Z
                  gradTe_gradVstar_Te__kn = (Te_p / R) * (v_p  / R)

                  gradT_gradVstar_T__p  = T_R * v_R  + T_Z * v_Z
                  gradT_gradVstar_T__kn = (T_p / R) * (v_p  / R)

                  eta_T_T    = deta_dT * Te
                  eta_R_T    = d2eta_d2T * Te * Te0_R + deta_dT * Te_R
                  eta_Z_T    = d2eta_d2T * Te * Te0_Z + deta_dT * Te_Z
                  eta_p_T__p = d2eta_d2T * Te * Te0_p
                  eta_p_T__n = deta_dT * Te_p

                  JR0_AR__p  = 0.d0  ; JR0_AR__n  = 0.d0  ; JR0_AR__nn = 0.d0
                  JR0_AZ__p  = 0.d0  ; JR0_AZ__n  = 0.d0  ; JR0_AZ__nn = 0.d0
                  JR0_A3__p  = 0.d0  ; JR0_A3__n  = 0.d0  ; JR0_A3__nn = 0.d0

                  JZ0_AR__p  = 0.d0  ; JZ0_AR__n  = 0.d0  ; JZ0_AR__nn = 0.d0
                  JZ0_AZ__p  = 0.d0  ; JZ0_AZ__n  = 0.d0  ; JZ0_AZ__nn = 0.d0
                  JZ0_A3__p  = 0.d0  ; JZ0_A3__n  = 0.d0  ; JZ0_A3__nn = 0.d0

                  Jp0_AR__p  = 0.d0  ; Jp0_AR__n  = 0.d0  ; Jp0_AR__nn = 0.d0
                  Jp0_AZ__p  = 0.d0  ; Jp0_AZ__n  = 0.d0  ; Jp0_AZ__nn = 0.d0
                  Jp0_A3__p  = 0.d0  ; Jp0_A3__n  = 0.d0  ; Jp0_A3__nn = 0.d0

                  JJ2_AR__p  = 0.d0  ; JJ2_AR__n  = 0.d0  ; JJ2_AR__nn = 0.d0
                  JJ2_AZ__p  = 0.d0  ; JJ2_AZ__n  = 0.d0  ; JJ2_AZ__nn = 0.d0
                  JJ2_A3__p  = 0.d0  ; JJ2_A3__n  = 0.d0  ; JJ2_A3__nn = 0.d0

                  if(eta_ohmic .gt. 1.d-12)then
                    JR0_AR__p  = - AR_ZZ
                    JR0_AR__n  = 0.d0
                    JR0_AR__nn = - AR_pp / R**2
                    JR0_AZ__p  = AZ_RZ
                    JR0_AZ__n  = 0.0d0
                    JR0_AZ__nn = 0.0d0
                    JR0_A3__p  = dF_dpsi(ms,mt) * A3_Z / R
                    JR0_A3__n  = A3_Rp / R**2
                    JR0_A3__nn = 0.d0

                    JZ0_AR__p  = AR_RZ / R**2 + AR_Z / R
                    JZ0_AR__n  = 0.0d0
                    JZ0_AR__nn = 0.0d0
                    JZ0_AZ__p  = - AZ_RR - AZ_R / R
                    JZ0_AZ__n  = 0.d0
                    JZ0_AZ__nn = - AZ_pp / R**2
                    JZ0_A3__p  = - (dF_dpsi(ms,mt) * A3_R) / R ! + Fprofile(ms,mt)/R**2 - Fprofile(ms,mt)/R**2
                    JZ0_A3__n  = A3_Zp / R**2
                    JZ0_A3__nn = 0.d0

                    Jp0_AR__p  = 0.0d0
                    Jp0_AR__n  = AR_Rp / R - AR_p / R**2
                    Jp0_AR__nn = 0.d0
                    Jp0_AZ__p  = 0.0d0
                    Jp0_AZ__n  = AZ_Zp / R
                    Jp0_AZ__nn = 0.d0
                    Jp0_A3__p  = - A3_RR / R + A3_R / R**2 - A3_ZZ / R
                    Jp0_A3__n  = 0.0d0
                    Jp0_A3__nn = 0.0d0

                    JJ2_AR__p  = 2.0d0 * (JR0*JR0_AR__p  + JZ0*JZ0_AR__p  + Jp0*Jp0_AR__p)
                    JJ2_AR__n  = 2.0d0 * (JR0*JR0_AR__n  + JZ0*JZ0_AR__n  + Jp0*Jp0_AR__n)
                    JJ2_AR__nn = 2.0d0 * (JR0*JR0_AR__nn + JZ0*JZ0_AR__nn + Jp0*Jp0_AR__nn)

                    JJ2_AZ__p  = 2.0d0 * (JR0*JR0_AZ__p  + JZ0*JZ0_AZ__p  + Jp0*Jp0_AZ__p)
                    JJ2_AZ__n  = 2.0d0 * (JR0*JR0_AZ__n  + JZ0*JZ0_AZ__n  + Jp0*Jp0_AZ__n)
                    JJ2_AZ__nn = 2.0d0 * (JR0*JR0_AZ__nn + JZ0*JZ0_AZ__nn + Jp0*Jp0_AZ__nn)

                    JJ2_A3__p  = 2.0d0 * (JR0*JR0_A3__p  + JZ0*JZ0_A3__p  + Jp0*Jp0_A3__p)
                    JJ2_A3__n  = 2.0d0 * (JR0*JR0_A3__n  + JZ0*JZ0_A3__n  + Jp0*Jp0_A3__n)
                    JJ2_A3__nn = 2.0d0 * (JR0*JR0_A3__nn + JZ0*JZ0_A3__nn + Jp0*Jp0_A3__nn)

                  endif

                  ! --- Viscous terms
                  Qvisc_UR_UR__p = 0.d0 ; Qvisc_UR_UR__n = 0.d0 ; Qvisc_UR_UR__k = 0.d0 ; Qvisc_UR_UR__kn = 0.d0
                  Qvisc_UR_UZ__p = 0.d0 ; Qvisc_UR_UZ__n = 0.d0 ; Qvisc_UR_UZ__k = 0.d0 ; Qvisc_UR_UZ__kn = 0.d0
                  Qvisc_UR_Up__p = 0.d0 ; Qvisc_UR_Up__n = 0.d0 ; Qvisc_UR_Up__k = 0.d0 ; Qvisc_UR_Up__kn = 0.d0
                  Qvisc_UZ_UR__p = 0.d0 ; Qvisc_UZ_UR__n = 0.d0 ; Qvisc_UZ_UR__k = 0.d0 ; Qvisc_UZ_UR__kn = 0.d0
                  Qvisc_UZ_UZ__p = 0.d0 ; Qvisc_UZ_UZ__n = 0.d0 ; Qvisc_UZ_UZ__k = 0.d0 ; Qvisc_UZ_UZ__kn = 0.d0
                  Qvisc_UZ_Up__p = 0.d0 ; Qvisc_UZ_Up__n = 0.d0 ; Qvisc_UZ_Up__k = 0.d0 ; Qvisc_UZ_Up__kn = 0.d0
                  Qvisc_Up_UR__p = 0.d0 ; Qvisc_Up_UR__n = 0.d0 ; Qvisc_Up_UR__k = 0.d0 ; Qvisc_Up_UR__kn = 0.d0
                  Qvisc_Up_UZ__p = 0.d0 ; Qvisc_Up_UZ__n = 0.d0 ; Qvisc_Up_UZ__k = 0.d0 ; Qvisc_Up_UZ__kn = 0.d0
                  Qvisc_Up_Up__p = 0.d0 ; Qvisc_Up_Up__n = 0.d0 ; Qvisc_Up_Up__k = 0.d0 ; Qvisc_Up_Up__kn = 0.d0
                  Qvisc_T_UR__p  = 0.d0 ; Qvisc_T_UR__n  = 0.d0
                  Qvisc_T_UZ__p  = 0.d0 ; Qvisc_T_UZ__n  = 0.d0
                  Qvisc_T_Up__p  = 0.d0 ; Qvisc_T_Up__n  = 0.d0
                  Qvisc_T_T__p   = 0.d0 ; Qvisc_T_T__n   = 0.d0
                  
                  ! --- The correct viscosity (there is only one...)
                  Qvisc_UR_UR__p  = - (v_R + v/R) * divU_UR + v_Z * (- UR_Z)
                  Qvisc_UR_UR__k  = 0.d0
                  Qvisc_UR_UR__n  = 0.d0
                  Qvisc_UR_UR__kn = - v_p/R**2 * (UR_p)

                  Qvisc_UR_UZ__p  = - (v_R + v/R) * divU_UZ + v_Z * (UZ_R)
                  Qvisc_UR_UZ__k  = 0.d0
                  Qvisc_UR_UZ__n  = 0.d0
                  Qvisc_UR_UZ__kn = 0.d0

                  Qvisc_UR_Up__p  = 0.d0
                  Qvisc_UR_Up__k  = - v_p/R**2 * (- Up - R*Up_R)
                  Qvisc_UR_Up__n  = - (v_R + v/R) * divU_Up__n
                  Qvisc_UR_Up__kn = 0.d0

                  Qvisc_UZ_UR__p  = - v_Z * divU_UR - v_R * (- UR_Z)
                  Qvisc_UZ_UR__k  = 0.d0
                  Qvisc_UZ_UR__n  = 0.d0
                  Qvisc_UZ_UR__kn = 0.d0

                  Qvisc_UZ_UZ__p  = - v_Z * divU_UZ - v_R * (UZ_R)
                  Qvisc_UZ_UZ__k  = 0.d0
                  Qvisc_UZ_UZ__n  = 0.d0
                  Qvisc_UZ_UZ__kn = + v_p/R**2 * (- UZ_p)

                  Qvisc_UZ_Up__p  = 0.d0
                  Qvisc_UZ_Up__k  = + v_p/R**2 * (R*Up_Z)
                  Qvisc_UZ_Up__n  = - v_Z * divU_Up__n
                  Qvisc_UZ_Up__kn = 0.d0

                  Qvisc_Up_UR__p  = 0.d0
                  Qvisc_Up_UR__k  = - v_p/R * divU_UR
                  Qvisc_Up_UR__n  = + (v_R + v/R)/R * (UR_p)
                  Qvisc_Up_UR__kn = 0.d0

                  Qvisc_Up_UZ__p  = 0.d0
                  Qvisc_Up_UZ__k  = - v_p/R * divU_UZ
                  Qvisc_Up_UZ__n  = - v_Z/R * (- UZ_p)
                  Qvisc_Up_UZ__kn = 0.d0

                  Qvisc_Up_Up__p  = - v_Z/R * (R*Up_Z) + (v_R + v/R)/R * (- Up - R*Up_R)
                  Qvisc_Up_Up__k  = 0.d0
                  Qvisc_Up_Up__n  = 0.d0
                  Qvisc_Up_Up__kn = - v_p/R * divU_Up__n

                  lap_bf = bf_R / R + bf_RR + bf_ZZ

                  vv2_UR = 2.d0 * UR0 * UR
                  vv2_UZ = 2.d0 * UZ0 * UZ
                  vv2_Up = 2.d0 * Up0 * Up

                  BgradRhoimp_AR__p     = 0.d0 
                  BgradRhoimp_AR__n     = 0.d0 
                  BgradRhoimp_AZ__p     = 0.d0 
                  BgradRhoimp_AZ__n     = 0.d0 
                  BgradRhoimp_A3        = 0.d0 
                  BgradRhoimp_rhoimp__p = 0.d0 
                  BgradRhoimp_rhoimp__n = 0.d0 

                  UgradRhoimp_UR        = 0.d0 
                  UgradRhoimp_UZ        = 0.d0 
                  UgradRhoimp_Up        = 0.d0 
                  UgradRhoimp_rhoimp__p = 0.d0 
                  UgradRhoimp_rhoimp__n = 0.d0 

                  gradRhoimp_gradVstar_rhoimp__p  = 0.d0 
                  gradRhoimp_gradVstar_rhoimp__kn = 0.d0 
                  
                  if ( with_impurities ) then
                    BgradRhoimp_AR__p     = BR0_AR    * rhoimp0_R                            + Bp0_AR * rhoimp0_p / R
                    BgradRhoimp_AR__n     =                       + BZ0_AR__n * rhoimp0_Z
                    BgradRhoimp_AZ__p     =                       + BZ0_AZ    * rhoimp0_Z    + Bp0_AZ * rhoimp0_p / R
                    BgradRhoimp_AZ__n     = BR0_AZ__n * rhoimp0_R
                    BgradRhoimp_A3        = BR0_A3    * rhoimp0_R + BZ0_A3    * rhoimp0_Z    + Bp0_A3 * rhoimp0_p / R
                    BgradRhoimp_rhoimp__p = BR0 * rhoimp_R        + BZ0 * rhoimp_Z
                    BgradRhoimp_rhoimp__n = Bp0 * rhoimp_p / R

                    UgradRhoimp_UR        = UR * rhoimp0_R
                    UgradRhoimp_UZ        = UZ * rhoimp0_Z
                    UgradRhoimp_Up        = Up * rhoimp0_p / R
                    UgradRhoimp_rhoimp__p = UR0 * rhoimp_R + UZ0 * rhoimp_Z
                    UgradRhoimp_rhoimp__n = Up0 * rhoimp_p / R

                    gradRhoimp_gradVstar_rhoimp__p  = rhoimp_R * v_R  + rhoimp_Z * v_Z
                    gradRhoimp_gradVstar_rhoimp__kn = (rhoimp_p / R) * (v_p  / R)
                  endif

                  amat      = 0.d0
                  Pjac      = 0.d0 ! time derivative part
                  Qjac_p    = 0.d0 ! rest of the LHS (poloidal part)
                  Qjac_k    = 0.d0 ! rest of the LHS (toroidal part with phi-derivatives of the test-function)
                  Qjac_n    = 0.d0 ! rest of the LHS (toroidal part with phi-derivatives of the basis-functions)
                  Qjac_kn   = 0.d0 ! rest of the LHS (toroidal part with phi-derivatives of the basis-functions and the test-functions)
                  Qjac_pnn  = 0.d0

                  !###################################################################################################
                  !#  equation 1   (R component induction equation)                                                  #
                  !###################################################################################################
                  Pjac   (var_AR,var_AR) =   v * AR 

                  Qjac_p (var_AR,var_AR) = + v * (UZ0   * Bp0_AR ) &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0 * BgradPe_AR__p &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BR0 * BgradPe * BB2_AR__p &
                                           + eta_ARAZ * v * (eta_Z * Bp0_AR ) &
                                           - eta_ARAZ * eta_T * ( - v_Z * Bp0_AR ) &
                                           - eta_ARAZ_const   * ( - v_Z * Bp0_AR ) &
                                           + eta_ARAZ * eta_num * lap_Vstar * lap_bf
                  Qjac_n (var_AR,var_AR) = + v * (- Up0   * BZ0_AR__n     ) &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0 * BgradPe_AR__n &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BR0 * BgradPe * BB2_AR__n &
                                           + eta_ARAZ * v * (- eta_p * BZ0_AR__n / R )
                  Qjac_kn(var_AR,var_AR) = - eta_ARAZ * eta_T * ( + v_p * BZ0_AR__n / R)

                  Qjac_p (var_AR,var_AZ) = + v * (UZ0 * Bp0_AZ - Up0 * BZ0_AZ)          &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0 * BgradPe_AZ__p &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BR0 * BgradPe * BB2_AZ__p &
                                           + eta_ARAZ * v * (eta_Z * Bp0_AZ - eta_p * BZ0_AZ / R ) &
                                           - eta_ARAZ * eta_T * ( - v_Z * Bp0_AZ ) &
                                           - eta_ARAZ_const   * ( - v_Z * Bp0_AZ )
                  Qjac_n (var_AR,var_AZ) = + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0_AZ__n * BgradPe &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0       * BgradPe_AZ__n &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BR0       * BgradPe * BB2_AZ__n
                  Qjac_k (var_AR,var_AZ) = - eta_ARAZ * eta_T * ( + v_p * BZ0_AZ / R)

                  Qjac_p (var_AR,var_A3) = + v * (UZ0 * Bp0_A3 - Up0 * BZ0_A3)          &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0_A3 * BgradPe &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BR0    * BgradPe_A3 &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BR0    * BgradPe * BB2_A3 &
                                           + eta_ARAZ * v * (eta_Z * Bp0_A3 - eta_p * BZ0_A3 / R ) &
                                           - eta_ARAZ * eta_T * ( - v_Z * Bp0_A3 ) &
                                           - eta_ARAZ_const   * ( - v_Z * Bp0_A3 )
                  Qjac_k (var_AR,var_A3) = - eta_ARAZ * eta_T * ( + v_p * BZ0_A3 / R)

                  Qjac_p (var_AR,var_UZ) = + v * (  UZ * Bp0)
                  Qjac_p (var_AR,var_Up) = + v * (- Up * BZ0)

                  Qjac_p (var_AR,var_rho)= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr   /BB2 * BR0 * BgradPe_rho__p &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr**2/BB2 * BR0 * BgradPe * rho
                  Qjac_n (var_AR,var_rho)= - tauIC_ARAZ * v * tau_IC*F0/rho0_corr   /BB2 * BR0 * BgradPe_rho__n

                  if(with_TiTe)then
                    Qjac_p (var_AR,var_Te )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__p &
                                             + eta_ARAZ * v * (eta_Z_T * Bp00 - eta_p_T__p * BZ0 / R ) &
                                             - eta_ARAZ * eta_T_T * ( - v_Z * Bp00 )                   &
                                             + eta_ARAZ * eta_T_T * v * current_source_JR(ms,mt)
                    Qjac_n (var_AR,var_Te )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__n &
                                             + eta_ARAZ * v * (              - eta_p_T__n * BZ0 / R )
                    Qjac_k (var_AR,var_Te )= - eta_ARAZ * eta_T_T * ( + v_p * BZ0 / R)
                  else
                    Qjac_p (var_AR,var_T )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__p &
                                            + eta_ARAZ * v * (eta_Z_T * Bp00 - eta_p_T__p * BZ0 / R ) &
                                            - eta_ARAZ * eta_T_T * ( - v_Z * Bp00 )                   &
                                            + eta_ARAZ * eta_T_T * v * current_source_JR(ms,mt)
                    Qjac_n (var_AR,var_T )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__n &
                                            + eta_ARAZ * v * (              - eta_p_T__n * BZ0 / R )
                    Qjac_k (var_AR,var_T )= - eta_ARAZ * eta_T_T * ( + v_p * BZ0 / R)

                  endif

                  !###################################################################################################
                  !#  equation 2   (Z component induction equation)                                                  #
                  !###################################################################################################
                  Pjac   (var_AZ,var_AZ) =   v * AZ 

                  Qjac_p (var_AZ,var_AR) = + v * (Up0 * BR0_AR - UR0 * Bp0_AR)         &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0 * BgradPe_AR__p &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BZ0 * BgradPe * BB2_AR__p &
                                           + eta_ARAZ * v * (eta_p / R * BR0_AR - eta_R * Bp0_AR) &
                                           - eta_ARAZ * eta_T * ( + v_R * Bp0_AR ) &
                                           - eta_ARAZ_const   * ( + v_R * Bp0_AR )
                  Qjac_n (var_AZ,var_AR) = + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0_AR__n * BgradPe &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0       * BgradPe_AR__n &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BZ0       * BgradPe * BB2_AR__n
                  Qjac_k (var_AZ,var_AR) = - eta_ARAZ * eta_T * ( - v_p * BR0_AR / R)

                  Qjac_p (var_AZ,var_AZ) = + v * (- UR0   * Bp0_AZ) &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0 * BgradPe_AZ__p &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BZ0 * BgradPe * BB2_AZ__p &
                                           + eta_ARAZ * v * (- eta_R * Bp0_AZ) &
                                           - eta_ARAZ * eta_T * ( + v_R * Bp0_AZ ) &
                                           - eta_ARAZ_const   * ( + v_R * Bp0_AZ ) &
                                           + eta_ARAZ * eta_num * lap_Vstar * lap_bf
                  Qjac_n (var_AZ,var_AZ) = + v * (Up0 * BR0_AZ__n)       &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0 * BgradPe_AZ__n &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BZ0 * BgradPe * BB2_AZ__n &
                                           + eta_ARAZ * v * (eta_p / R * BR0_AZ__n)
                  Qjac_kn(var_AZ,var_AZ) = - eta_ARAZ * eta_T * ( - v_p * BR0_AZ__n / R)

                  Qjac_p (var_AZ,var_A3) = + v * (Up0 * BR0_A3 - UR0 * Bp0_A3)         &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0_A3 * BgradPe &
                                           + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2    * BZ0    * BgradPe_A3 &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2**2 * BZ0    * BgradPe * BB2_A3 &
                                           + eta_ARAZ * v * (eta_p / R * BR0_A3 - eta_R * Bp0_A3) &
                                           - eta_ARAZ * eta_T * ( + v_R * Bp0_A3 ) &
                                           - eta_ARAZ_const   * ( + v_R * Bp0_A3 )
                  Qjac_k (var_AZ,var_A3) = - eta_ARAZ * eta_T * ( - v_p * BR0_A3 / R)

                  Qjac_p (var_AZ,var_UR) = + v * (- UR * Bp0)
                  Qjac_p (var_AZ,var_Up) = + v * (  Up * BR0)

                  Qjac_p (var_AZ,var_rho)= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr   /BB2 * BZ0 * BgradPe_rho__p &
                                           - tauIC_ARAZ * v * tau_IC*F0/rho0_corr**2/BB2 * BZ0 * BgradPe * rho
                  Qjac_n (var_AZ,var_rho)= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr   /BB2 * BZ0 * BgradPe_rho__n

                  if(with_TiTe)then                  
                    Qjac_p (var_AZ,var_Te )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__p &
                                             + eta_ARAZ * v * (eta_p_T__p / R * BR0 - eta_R_T * Bp00) &
                                             - eta_ARAZ * eta_T_T * ( + v_R * Bp00 )                  &
                                             + eta_ARAZ * eta_T_T * v * current_source_JZ(ms,mt)
                    Qjac_n (var_AZ,var_Te )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__n &
                                             + eta_ARAZ * v * (eta_p_T__n / R * BR0 )
                    Qjac_k (var_AZ,var_Te )= - eta_ARAZ * eta_T_T * ( - v_p * BR0 / R)
                  else
                    Qjac_p (var_AZ,var_T )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__p &
                                             + eta_ARAZ * v * (eta_p_T__p / R * BR0 - eta_R_T * Bp00) &
                                             - eta_ARAZ * eta_T_T * ( + v_R * Bp00 )                  &
                                             + eta_ARAZ * eta_T_T * v * current_source_JZ(ms,mt)
                    Qjac_n (var_AZ,var_T )= + tauIC_ARAZ * v * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__n &
                                             + eta_ARAZ * v * (eta_p_T__n / R * BR0 )
                    Qjac_k (var_AZ,var_T )= - eta_ARAZ * eta_T_T * ( - v_p * BR0 / R)

                  endif

                  !###################################################################################################
                  !#  equation 3   (Phi component induction equation)                                                #
                  !###################################################################################################
                  Pjac   (var_A3,var_A3) =   v * A3

                  Qjac_p (var_A3,var_AR) = + R * v * (- UZ0 * BR0_AR)                &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0_AR * BgradPe &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AR__p &
                                           - v * tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AR__p &
                                           - eta_T * v_Z * R                * BR0_AR &
                                           + R * v * (- eta_Z * BR0_AR)
                  Qjac_n (var_A3,var_AR) = + R * v * (UR0 * BZ0_AR__n)                  &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AR__n &
                                           - v * tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AR__n &
                                           + eta_T * ( 2.d0 * v + R * v_R ) * BZ0_AR__n &
                                           + R * v * (eta_R * BZ0_AR__n)

                  Qjac_p (var_A3,var_AZ) = + R * v * (UR0 * BZ0_AZ)                  &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0_AZ * BgradPe &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AZ__p &
                                           - v * tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AZ__p &
                                           + eta_T * ( 2.d0 * v + R * v_R ) * BZ0_AZ &
                                            + R * v * (eta_R * BZ0_AZ)
                  Qjac_n (var_A3,var_AZ) = + R * v * (- UZ0 * BR0_AZ__n)                &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AZ__n &
                                           - v * tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AZ__n &
                                           - eta_T * v_Z * R                * BR0_AZ__n &
                                           + R * v * (- eta_Z * BR0_AZ__n)

                  Qjac_p (var_A3,var_A3) = + R * v * (UR0 * BZ0_A3 - UZ0 * BR0_A3)   &
                                           + v * tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_A3 &
                                           - v * tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_A3 &
                                           - eta_T * v_Z * R                * BR0_A3 &
                                           + eta_T * ( 2.d0 * v + R * v_R ) * BZ0_A3 &
                                           + R * v * (eta_R * BZ0_A3 - eta_Z * BR0_A3) &
                                           + eta_num * lap_Vstar * lap_bf

                  Qjac_p (var_A3,var_UR) = + R * v * (  UR * BZ0)
                  Qjac_p (var_A3,var_UZ) = + R * v * (- UZ * BR0)

                  Qjac_p (var_A3,var_rho)= + v * tau_IC*F0/rho0_corr   /BB2 * R*Bp0 * BgradPe_rho__p &
                                           - v * tau_IC*F0/rho0_corr**2/BB2 * R*Bp0 * BgradPe * rho
                  Qjac_n (var_A3,var_rho)= + v * tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_rho__n

                  if(with_TiTe)then                  
                    Qjac_p (var_A3,var_Te )= + v * tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__p &
                                             - eta_T_T * v_Z * R                * BR0 &
                                             + eta_T_T * ( 2.d0 * v + R * v_R ) * BZ0 &
                                             + eta_T_T * v * current_source_Jp(ms,mt) &
                                             + R * v * (eta_R_T * BZ0 - eta_Z_T * BR0)
                    Qjac_n (var_A3,var_Te )= + v * tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__n
                  else
                    Qjac_p (var_A3,var_T )= + v * tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__p &
                                            - eta_T_T * v_Z * R * BR0 &
                                            + eta_T_T * ( 2.d0 * v + R * v_R ) * BZ0 &
                                            + eta_T_T * v * current_source_Jp(ms,mt) &
                                            + R * v * (eta_R_T * BZ0 - eta_Z_T * BR0)
                    Qjac_n (var_A3,var_T )= + v * tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__n
                  endif

                  !###################################################################################################
                  !#  equation 4   (R component momentum equation)                                                   #
                  !###################################################################################################
                  Pjac(var_UR,var_UR )    =   v * rho0_corr * UR

                  Qjac_p (var_UR,var_AR ) =  Qconv_UR_AR__p + JxB_UR_AR__p  - v * PneoR_AR__p
                  Qjac_n (var_UR,var_AR ) =  Qconv_UR_AR__n + JxB_UR_AR__n  - v * PneoR_AR__n
                  Qjac_k (var_UR,var_AR ) =                 + JxB_UR_AR__k
                  Qjac_kn(var_UR,var_AR ) =                 + JxB_UR_AR__kn

                  Qjac_p (var_UR,var_AZ ) =  Qconv_UR_AZ__p + JxB_UR_AZ__p  - v * PneoR_AZ__p
                  Qjac_n (var_UR,var_AZ ) =  Qconv_UR_AZ__n + JxB_UR_AZ__n  - v * PneoR_AZ__n
                  Qjac_k (var_UR,var_AZ ) =                 + JxB_UR_AZ__k
                  Qjac_kn(var_UR,var_AZ ) =                 + JxB_UR_AZ__kn

                  Qjac_p (var_UR,var_A3 ) =  Qconv_UR_A3__p + JxB_UR_A3__p  - v * PneoR_A3__p
                  Qjac_n (var_UR,var_A3 ) =  Qconv_UR_A3__n + JxB_UR_A3__n  - v * PneoR_A3__n
                  Qjac_k (var_UR,var_A3 ) =                 + JxB_UR_A3__k
                  Qjac_kn(var_UR,var_A3 ) =                 + JxB_UR_A3__kn

                  Qjac_p (var_UR,var_UR ) =  Qconv_UR_UR__p + visco_T * Qvisc_UR_UR__p &
                                            - v * PneoR_UR                             &
                                            - v * particle_source(ms,mt) * UR          &
                                            - visco_num * lap_Vstar * lap_bf
                  Qjac_n (var_UR,var_UR ) =  Qconv_UR_UR__n + visco_T * Qvisc_UR_UR__n
                  Qjac_k (var_UR,var_UR ) =                 + visco_T * Qvisc_UR_UR__k
                  Qjac_kn(var_UR,var_UR ) =                 + visco_T * Qvisc_UR_UR__kn

                  Qjac_p (var_UR,var_UZ ) =  Qconv_UR_UZ__p + visco_T * Qvisc_UR_UZ__p  - v * PneoR_UZ
                  Qjac_n (var_UR,var_UZ ) =  Qconv_UR_UZ__n + visco_T * Qvisc_UR_UZ__n
                  Qjac_k (var_UR,var_UZ ) =                 + visco_T * Qvisc_UR_UZ__k
                  Qjac_kn(var_UR,var_UZ ) =                 + visco_T * Qvisc_UR_UZ__kn

                  Qjac_p (var_UR,var_Up ) =  Qconv_UR_Up__p + visco_T * Qvisc_UR_Up__p
                  Qjac_n (var_UR,var_Up ) =  Qconv_UR_Up__n + visco_T * Qvisc_UR_Up__n
                  Qjac_k (var_UR,var_Up ) =                 + visco_T * Qvisc_UR_Up__k
                  Qjac_kn(var_UR,var_Up ) =                 + visco_T * Qvisc_UR_Up__kn

                  if (with_TiTe) then
                    Qjac_p (var_UR,var_rho) =  Qconv_UR_rho__p + ( v_R + v / R ) * (rho*(Ti0+Te0)) - v * PneoR_rho__p
                    Qjac_n (var_UR,var_rho) =  Qconv_UR_rho__n                                     - v * PneoR_rho__n
                          
                    Qjac_p (var_UR,var_Ti ) =  Qconv_UR_Ti__p  + ( v_R + v / R ) * (rho0*Ti      ) - v * PneoR_Ti__p
                    Qjac_n (var_UR,var_Ti ) =  Qconv_UR_Ti__n                                      - v * PneoR_Ti__n

                    Qjac_p (var_UR,var_Te ) =                  + ( v_R + v / R ) * (rho0*Te      ) + dvisco_dT * Te * Qvisc_UR__p
                    Qjac_k (var_UR,var_Te ) =                                                      + dvisco_dT * Te * Qvisc_UR__k
                  else
                    Qjac_p (var_UR,var_rho) =  Qconv_UR_rho__p + ( v_R + v / R ) * (rho*T0)  - v * PneoR_rho__p
                    Qjac_n (var_UR,var_rho) =  Qconv_UR_rho__n                               - v * PneoR_rho__n
                          
                    Qjac_p (var_UR,var_T  ) =  Qconv_UR_Ti__p  + ( v_R + v / R ) * (rho0*T ) - v * PneoR_Ti__p &
                                              + dvisco_dT * T * Qvisc_UR__p
                    Qjac_n (var_UR,var_T  ) =  Qconv_UR_Ti__n                                - v * PneoR_Ti__n
                    Qjac_k (var_UR,var_T  ) = + dvisco_dT * T * Qvisc_UR__k
                  endif

                  if ( with_neutrals) then
                    Qjac_p (var_UR,var_UR ) =  Qjac_p (var_UR,var_UR ) &
                                              - v * rho0_corr * rhon0      * Sion_T * UR &
                                              + v * rho0_corr * rho0_corr  * Srec_T * UR
                    Qjac_p (var_UR,var_rho) =  Qjac_p (var_UR,var_rho) &
                                              - v *       rho * rhon0      * Sion_T * UR0 &
                                              + v * 2.0 * rho * rho0_corr  * Srec_T * UR0
                    if(with_TiTe) then
                      Qjac_p (var_UR,var_Te ) =  Qjac_p (var_UR,var_Te ) &
                                                - v * rho0_corr * rhon0      * dSion_dT * Te * UR0 &
                                                + v * rho0_corr * rho0_corr  * dSrec_dT * Te * UR0
                    else
                      Qjac_p (var_UR,var_T  ) =  Qjac_p (var_UR,var_T  ) &
                                                - v * rho0_corr * rhon0      * dSion_dT * T  * UR0 &
                                                + v * rho0_corr * rho0_corr  * dSrec_dT * T  * UR0
                    endif
                    Qjac_p (var_UR,var_rhon)= - v * rho0_corr * rhon      * Sion_T * UR0
                  endif

                  if ( with_impurities ) then
                    Qjac_p (var_UR,var_UR ) =  Qjac_p (var_UR,var_UR ) - v * (source_bg + source_imp) * UR
                    if(with_TiTe) then
                      Qjac_p (var_UR, var_Ti)     =  Qjac_p(var_UR, var_Ti)    &
                                                  +  (v_R + v/R)*(rhoimp0*alpha_i*Ti)
                      Qjac_p (var_UR, var_Te)     =  Qjac_p(var_UR, var_Te)    &
                                                  +  (v_R + v/R)*(rhoimp0*alpha_e*Te + rhoimp0*Te0*dalpha_e_dT*Te)
                      Qjac_p (var_UR, var_rhoimp) =  Qjac_p(var_UR, var_rhoimp) &
                                                  +  (v_R + v/R)*(rhoimp*(alpha_i*Ti0+alpha_e*Te0))
                    else
                      Qjac_p (var_UR, var_T)    =  Qjac_p(var_UR, var_T)    &
                                                +  (v_R + v/R)*(rhoimp0*alpha_imp*T + rhoimp0*T0*dalpha_imp_dT*T)
                      Qjac_p (var_UR, var_rhoimp) =  Qjac_p(var_UR, var_rhoimp) &
                                                  + (v_R + v/R) * (rhoimp*alpha_imp*T0)
                    endif
                  endif

                  !###################################################################################################
                  !#  equation 5   (Z component momentum equation)                                                   #
                  !###################################################################################################
                  Pjac(var_UZ,var_UZ)      =   v * rho0_corr * UZ

                  Qjac_p (var_UZ,var_AR )  =  Qconv_UZ_AR__p + JxB_UZ_AR__p  - v * PneoZ_AR__p
                  Qjac_n (var_UZ,var_AR )  =  Qconv_UZ_AR__n + JxB_UZ_AR__n  - v * PneoZ_AR__n
                  Qjac_k (var_UZ,var_AR )  =                 + JxB_UZ_AR__k
                  Qjac_kn(var_UZ,var_AR )  =                 + JxB_UZ_AR__kn

                  Qjac_p (var_UZ,var_AZ )  =  Qconv_UZ_AZ__p + JxB_UZ_AZ__p  - v * PneoZ_AZ__p
                  Qjac_n (var_UZ,var_AZ )  =  Qconv_UZ_AZ__n + JxB_UZ_AZ__n  - v * PneoZ_AZ__n
                  Qjac_k (var_UZ,var_AZ )  =                 + JxB_UZ_AZ__k
                  Qjac_kn(var_UZ,var_AZ )  =                 + JxB_UZ_AZ__kn

                  Qjac_p (var_UZ,var_A3 )  =  Qconv_UZ_A3__p + JxB_UZ_A3__p  - v * PneoZ_A3__p
                  Qjac_n (var_UZ,var_A3 )  =  Qconv_UZ_A3__n + JxB_UZ_A3__n  - v * PneoZ_A3__n
                  Qjac_k (var_UZ,var_A3 )  =                 + JxB_UZ_A3__k
                  Qjac_kn(var_UZ,var_A3 )  =                 + JxB_UZ_A3__kn

                  Qjac_p (var_UZ,var_UR )  =  Qconv_UZ_UR__p + visco_T * Qvisc_UZ_UR__p - v * PneoZ_UR
                  Qjac_n (var_UZ,var_UR )  =  Qconv_UZ_UR__n + visco_T * Qvisc_UZ_UR__n
                  Qjac_k (var_UZ,var_UR )  =                 + visco_T * Qvisc_UZ_UR__k
                  Qjac_kn(var_UZ,var_UR )  =                 + visco_T * Qvisc_UZ_UR__kn

                  Qjac_p (var_UZ,var_UZ )  =  Qconv_UZ_UZ__p + visco_T * Qvisc_UZ_UZ__p &
                                             - v * PneoZ_UZ                             &
                                             - v * particle_source(ms,mt) * UZ          &
                                            - visco_num * lap_Vstar * lap_bf
                  Qjac_n (var_UZ,var_UZ )  =  Qconv_UZ_UZ__n + visco_T * Qvisc_UZ_UZ__n
                  Qjac_k (var_UZ,var_UZ )  =                 + visco_T * Qvisc_UZ_UZ__k
                  Qjac_kn(var_UZ,var_UZ )  =                 + visco_T * Qvisc_UZ_UZ__kn

                  Qjac_p (var_UZ,var_Up )  =  Qconv_UZ_Up__p + visco_T * Qvisc_UZ_Up__p
                  Qjac_n (var_UZ,var_Up )  =  Qconv_UZ_Up__n + visco_T * Qvisc_UZ_Up__n
                  Qjac_k (var_UZ,var_Up )  =                 + visco_T * Qvisc_UZ_Up__k
                  Qjac_kn(var_UZ,var_Up )  =                 + visco_T * Qvisc_UZ_Up__kn

                  if (with_TiTe) then
                    Qjac_p (var_UZ,var_rho)  =  Qconv_UZ_rho__p + v_Z * (rho*(Ti0+Te0)) - v * PneoZ_rho__p
                    Qjac_n (var_UZ,var_rho)  =  Qconv_UZ_rho__n                         - v * PneoZ_rho__n
                          
                    Qjac_p (var_UZ,var_Ti )  =  Qconv_UZ_Ti__p  + v_Z * (rho0*Ti      ) - v * PneoZ_Ti__p
                    Qjac_n (var_UZ,var_Ti )  =  Qconv_UZ_Ti__n                          - v * PneoZ_Ti__n

                    Qjac_p (var_UZ,var_Te )  =                  + v_Z * (rho0*Te      ) + dvisco_dT * Te * Qvisc_UZ__p
                    Qjac_k (var_UZ,var_Te )  =                                          + dvisco_dT * Te * Qvisc_UZ__k
                  else
                    Qjac_p (var_UZ,var_rho)  =  Qconv_UZ_rho__p + v_Z * (rho*T0)  - v * PneoZ_rho__p
                    Qjac_n (var_UZ,var_rho)  =  Qconv_UZ_rho__n                   - v * PneoZ_rho__n
                          
                    Qjac_p (var_UZ,var_T  )  =  Qconv_UZ_Ti__p  + v_Z * (rho0*T ) - v * PneoZ_Ti__p &
                                               + dvisco_dT * T  * Qvisc_UZ__p
                    Qjac_n (var_UZ,var_T  )  =  Qconv_UZ_Ti__n                    - v * PneoZ_Ti__n
                    Qjac_k (var_UZ,var_T  )  = + dvisco_dT * T  * Qvisc_UZ__k
                  endif

                  if ( with_neutrals) then
                    Qjac_p (var_UZ,var_UZ )  =  Qjac_p (var_UZ,var_UZ )  &
                                               - v * particle_source(ms,mt) * UZ0 &
                                               - v * rho0_corr * rhon0      * Sion_T * UZ &
                                               + v * rho0_corr * rho0_corr  * Srec_T * UZ

                    Qjac_p (var_UZ,var_rho)  =  Qjac_p (var_UZ,var_rho)  &
                                               - v *       rho * rhon0      * Sion_T * UZ0 &
                                               + v * 2.0 * rho * rho0_corr  * Srec_T * UZ0

                    if (with_TiTe) then
                      Qjac_p (var_UZ,var_Te )  =  Qjac_p (var_UZ,var_Te ) &
                                                 - v * rho0_corr * rhon0      * dSion_dT * Te * UZ0 &
                                                 + v * rho0_corr * rho0_corr  * dSrec_dT * Te * UZ0
                    else
                      Qjac_p (var_UZ,var_T  )  =  Qjac_p (var_UZ,var_T )  &
                                                 - v * rho0_corr * rhon0      * dSion_dT * T * UZ0 &
                                                 + v * rho0_corr * rho0_corr  * dSrec_dT * T * UZ0
                    endif

                      Qjac_p (var_UZ,var_rhon) = - v * rho0_corr * rhon      * Sion_T * UZ0

                  endif

                  if ( with_impurities ) then
                    Qjac_p (var_UZ,var_UZ ) =  Qjac_p (var_UZ, var_UZ ) - v * (source_bg + source_imp) * UZ
                    if(with_TiTe) then
                      Qjac_p (var_UZ, var_Ti)     =  Qjac_p(var_UZ, var_Ti)    &
                                                  +  v_Z*(rhoimp0*alpha_i*Ti)
                      Qjac_p (var_UZ, var_Te)     =  Qjac_p(var_UZ, var_Te)    &
                                                  +  v_Z*(rhoimp0*alpha_e*Te + rhoimp0*Te0*dalpha_e_dT*Te)
                      Qjac_p (var_UZ, var_rhoimp) =  Qjac_p(var_UZ, var_rhoimp) &
                                                  +  v_Z*(rhoimp*(alpha_i*Ti0 + alpha_e*Te0))
                    else
                      Qjac_p (var_UZ, var_T)    =  Qjac_p(var_UZ, var_T)    &
                                                +  v_Z*(rhoimp0*alpha_imp*T + rhoimp0*T0*dalpha_imp_dT*T)
                      Qjac_p (var_UZ, var_rhoimp) =  Qjac_p(var_UZ, var_rhoimp) &
                                                  +  v_Z*(rhoimp*alpha_imp*T0)
                    endif
                  endif

                  !###################################################################################################
                  !#  equation 6   (Phi component momentum equation)                                                 #
                  !###################################################################################################
                  Pjac(var_Up,var_UR)    = v * BR0 * rho0_corr * UR
                  Pjac(var_Up,var_UZ)    = v * BZ0 * rho0_corr * UZ
                  Pjac(var_Up,var_Up)    = v * Bp0 * rho0_corr * Up 

                  Qjac_p (var_Up,var_AR)  = + BR0_AR * Qconv_UR              &
                                            + Bp0_AR * Qconv_Up              &
                                            + BR0    * Qconv_UR_AR__p        &
                                            + BZ0    * Qconv_UZ_AR__p        &
                                            + Bp0    * Qconv_Up_AR__p        &
                                            + BR0_AR * visco_T * Qvisc_UR__p &
                                            + Bp0_AR * visco_T * Qvisc_Up__p &
                                            + p0 * BgradVstar_AR__p          &
                                            - v * (BR0*PneoR_AR__p + BZ0*PneoZ_AR__p) &
                                            - v * particle_source(ms,mt) * (Bp0_AR*Up0) &
                                            - visco_num * lap_Vstar * (BR0_AR * lap_UR               + Bp0_AR * lap_Up)
                  Qjac_n (var_Up,var_AR)  = + BZ0_AR__n * Qconv_UZ              &
                                            + BR0       * Qconv_UR_AR__n        &
                                            + BZ0       * Qconv_UZ_AR__n        &
                                            + Bp0       * Qconv_Up_AR__n        &
                                            + BZ0_AR__n * visco_T * Qvisc_UZ__p &
                                            + p0 * BgradVstar_AR__n             &
                                            - v * (BR0*PneoR_AR__n + BZ0*PneoZ_AR__n) &
                                            - v * (                + BZ0_AR__n*PneoZ) &
                                            - v * particle_source(ms,mt) * (BZ0_AR__n*UZ0) &
                                            - visco_num * lap_Vstar * (               + BZ0_AR__n * lap_UZ)
                  Qjac_k (var_Up,var_AR)  = + BR0_AR * visco_T * Qvisc_UR__k &
                                            + Bp0_AR * visco_T * Qvisc_Up__k &
                                            + p0 * BgradVstar_AR__k
                  Qjac_kn(var_Up,var_AR)  = + BZ0_AR__n * visco_T * Qvisc_UZ__k

                  Qjac_p (var_Up,var_AZ)  = + BZ0_AZ * Qconv_UZ              &
                                            + Bp0_AZ * Qconv_Up              &
                                            + BR0    * Qconv_UR_AZ__p        &
                                            + BZ0    * Qconv_UZ_AZ__p        &
                                            + Bp0    * Qconv_Up_AZ__p        &
                                            + BZ0_AZ * visco_T * Qvisc_UZ__p &
                                            + Bp0_AZ * visco_T * Qvisc_Up__p &
                                            + p0 * BgradVstar_AZ__p          &
                                            - v * (BR0*PneoR_AZ__p + BZ0*PneoZ_AZ__p) &
                                            - v * particle_source(ms,mt) * (Bp0_AZ*Up0) &
                                            - visco_num * lap_Vstar * (              + BZ0_AZ * lap_UZ + Bp0_AZ * lap_Up)
                  Qjac_n (var_Up,var_AZ)  = + BR0_AZ__n * Qconv_UR              &
                                            + BR0       * Qconv_UR_AZ__n        &
                                            + BZ0       * Qconv_UZ_AZ__n        &
                                            + Bp0       * Qconv_Up_AZ__n        &
                                            + BR0_AZ__n * visco_T * Qvisc_UR__p &
                                            + p0 * BgradVstar_AZ__n             &
                                            - v * (BR0*PneoR_AZ__n + BZ0*PneoZ_AZ__n) &
                                            - v * (BR0_AZ__n*PneoR                  ) &
                                            - v * particle_source(ms,mt) * (BR0_AZ__n*UR0) &
                                            - visco_num * lap_Vstar * (BR0_AZ__n * lap_UR )
                  Qjac_k (var_Up,var_AZ)  = + BZ0_AZ * visco_T * Qvisc_UZ__k &
                                            + Bp0_AZ * visco_T * Qvisc_Up__k &
                                            + p0 * BgradVstar_AZ__k
                  Qjac_kn(var_Up,var_AZ)  = + BR0_AZ__n * visco_T * Qvisc_UR__k

                  Qjac_p (var_Up,var_A3)  = + BR0_A3 * Qconv_UR              &
                                            + BZ0_A3 * Qconv_UZ              &
                                            + Bp0_A3 * Qconv_Up              &
                                            + BR0    * Qconv_UR_A3__p        &
                                            + BZ0    * Qconv_UZ_A3__p        &
                                            + Bp0    * Qconv_Up_A3__p        &
                                            + BR0_A3 * visco_T * Qvisc_UR__p &
                                            + BZ0_A3 * visco_T * Qvisc_UZ__p &
                                            + Bp0_A3 * visco_T * Qvisc_Up__p &
                                            + p0 * BgradVstar_A3__p          &
                                            - v * (BR0*PneoR_A3__p + BZ0*PneoZ_A3__p) &
                                            - v * (BR0_A3*PneoR    + BZ0_A3*PneoZ   ) &
                                            - v * particle_source(ms,mt) * (BR0_A3*UR0 + BZ0_A3*UZ0) &
                                            - visco_num * lap_Vstar * (BR0_A3 * lap_UR + BZ0_A3 * lap_UZ + Bp0_A3 * lap_Up)
                  Qjac_n (var_Up,var_A3)  = + BR0    * Qconv_UR_A3__n        &
                                            + BZ0    * Qconv_UZ_A3__n        &
                                            + Bp0    * Qconv_Up_A3__n        &
                                            - v * (BR0*PneoR_A3__n + BZ0*PneoZ_A3__n)
                  Qjac_k (var_Up,var_A3)  = + BR0_A3 * visco_T * Qvisc_UR__k &
                                            + BZ0_A3 * visco_T * Qvisc_UZ__k &
                                            + Bp0_A3 * visco_T * Qvisc_Up__k &
                                            + p0 * BgradVstar_A3__k

                  Qjac_p (var_Up,var_UR)  = + BR0 * Qconv_UR_UR__p           &
                                            + BZ0 * Qconv_UZ_UR__p           &
                                            + Bp0 * Qconv_Up_UR__p           &
                                            + BR0 * visco_T * Qvisc_UR_UR__p &
                                            + BZ0 * visco_T * Qvisc_UZ_UR__p &
                                            + Bp0 * visco_T * Qvisc_Up_UR__p &
                                            - v * (BR0*PneoR_UR + BZ0*PneoZ_UR) &
                                            - v * particle_source(ms,mt) * (BR0*UR) &
                                            - visco_num * lap_Vstar * BR0 * lap_bf
                  Qjac_n (var_Up,var_UR)  = + BR0 * Qconv_UR_UR__n           &
                                            + BZ0 * Qconv_UZ_UR__n           &
                                            + Bp0 * Qconv_Up_UR__n           &
                                            + BR0 * visco_T * Qvisc_UR_UR__n &
                                            + BZ0 * visco_T * Qvisc_UZ_UR__n &
                                            + Bp0 * visco_T * Qvisc_Up_UR__n
                  Qjac_k (var_Up,var_UR)  = + BR0 * visco_T * Qvisc_UR_UR__k &
                                            + BZ0 * visco_T * Qvisc_UZ_UR__k &
                                            + Bp0 * visco_T * Qvisc_Up_UR__k
                  Qjac_kn(var_Up,var_UR)  = + BR0 * visco_T * Qvisc_UR_UR__kn &
                                            + BZ0 * visco_T * Qvisc_UZ_UR__kn &
                                            + Bp0 * visco_T * Qvisc_Up_UR__kn

                  Qjac_p (var_Up,var_UZ)  = + BR0 * Qconv_UR_UZ__p           &
                                            + BZ0 * Qconv_UZ_UZ__p           &
                                            + Bp0 * Qconv_Up_UZ__p           &
                                            + BR0 * visco_T * Qvisc_UR_UZ__p &
                                            + BZ0 * visco_T * Qvisc_UZ_UZ__p &
                                            + Bp0 * visco_T * Qvisc_Up_UZ__p &
                                            - v * (BR0*PneoR_UZ + BZ0*PneoZ_UZ) &
                                            - v * particle_source(ms,mt) * (BZ0*UZ) &
                                            - visco_num * lap_Vstar * BZ0 * lap_bf
                  Qjac_n (var_Up,var_UZ)  = + BR0 * Qconv_UR_UZ__n           &
                                            + BZ0 * Qconv_UZ_UZ__n           &
                                            + Bp0 * Qconv_Up_UZ__n           &
                                            + BR0 * visco_T * Qvisc_UR_UZ__n &
                                            + BZ0 * visco_T * Qvisc_UZ_UZ__n &
                                            + Bp0 * visco_T * Qvisc_Up_UZ__n
                  Qjac_k (var_Up,var_UZ)  = + BR0 * visco_T * Qvisc_UR_UZ__k &
                                            + BZ0 * visco_T * Qvisc_UZ_UZ__k &
                                            + Bp0 * visco_T * Qvisc_Up_UZ__k
                  Qjac_kn(var_Up,var_UZ)  = + BR0 * visco_T * Qvisc_UR_UZ__kn &
                                            + BZ0 * visco_T * Qvisc_UZ_UZ__kn &
                                            + Bp0 * visco_T * Qvisc_Up_UZ__kn

                  Qjac_p (var_Up,var_Up)  = + BR0 * Qconv_UR_Up__p           &
                                            + BZ0 * Qconv_UZ_Up__p           &
                                            + Bp0 * Qconv_Up_Up__p           &
                                            + BR0 * visco_T * Qvisc_UR_Up__p &
                                            + BZ0 * visco_T * Qvisc_UZ_Up__p &
                                            + Bp0 * visco_T * Qvisc_Up_Up__p &
                                            - v * particle_source(ms,mt) * (Bp0*Up) &
                                            - visco_num * lap_Vstar * Bp0 * lap_bf
                  Qjac_n (var_Up,var_Up)  = + BR0 * Qconv_UR_Up__n              &
                                            + BZ0 * Qconv_UZ_Up__n              &
                                            + Bp0 * Qconv_Up_Up__n              &
                                            + BR0 * visco_T * Qvisc_UR_Up__n &
                                            + BZ0 * visco_T * Qvisc_UZ_Up__n &
                                            + Bp0 * visco_T * Qvisc_Up_Up__n
                  Qjac_k (var_Up,var_Up)  = + BR0 * visco_T * Qvisc_UR_Up__k &
                                            + BZ0 * visco_T * Qvisc_UZ_Up__k &
                                            + Bp0 * visco_T * Qvisc_Up_Up__k
                  Qjac_kn(var_Up,var_Up)  = + BR0 * visco_T * Qvisc_UR_Up__kn &
                                            + BZ0 * visco_T * Qvisc_UZ_Up__kn &
                                            + Bp0 * visco_T * Qvisc_Up_Up__kn

                  Qjac_p (var_Up,var_rho) = + BR0 * Qconv_UR_rho__p              &
                                            + BZ0 * Qconv_UZ_rho__p              &
                                            + Bp0 * Qconv_Up_rho__p              &
                                            - v * (BR0*PneoR_rho__p + BZ0*PneoZ_rho__p)
                  Qjac_n (var_Up,var_rho) = + BR0 * Qconv_UR_rho__n              &
                                            + BZ0 * Qconv_UZ_rho__n              &
                                            + Bp0 * Qconv_Up_rho__n              &
                                            - v * (BR0*PneoR_rho__n + BZ0*PneoZ_rho__n)

                  if( with_TiTe) then
                    Qjac_p (var_Up,var_rho) =   Qjac_p (var_Up,var_rho)           &
                                              + (rho*(Ti0+Te0)) * BgradVstar__p
                    Qjac_k (var_Up,var_rho) = Qjac_k (var_Up,var_rho)             &
                                              + (rho*(Ti0+Te0)) * BgradVstar__k

                    Qjac_p (var_Up,var_Ti)  = + BR0 * Qconv_UR_Ti__p              &
                                              + BZ0 * Qconv_UZ_Ti__p              &
                                              + Bp0 * Qconv_Up_Ti__p              &
                                              + (rho0*Ti) * BgradVstar__p         &
                                              - v * (BR0*PneoR_Ti__p + BZ0*PneoZ_Ti__p)
                    Qjac_n (var_Up,var_Ti)  = + BR0 * Qconv_UR_Ti__n              &
                                              + BZ0 * Qconv_UZ_Ti__n              &
                                              + Bp0 * Qconv_Up_Ti__n              &
                                              - v * (BR0*PneoR_Ti__n + BZ0*PneoZ_Ti__n)
                    Qjac_k (var_Up,var_Ti)  = + (rho0*Ti) * BgradVstar__k

                    Qjac_p (var_Up,var_Te)  = + BR0 * dvisco_dT * Te * Qvisc_UR__p &
                                              + BZ0 * dvisco_dT * Te * Qvisc_UZ__p &
                                              + Bp0 * dvisco_dT * Te * Qvisc_Up__p &
                                              + (rho0*Te) * BgradVstar__p
                    Qjac_k (var_Up,var_Te)  = + BR0 * dvisco_dT * Te * Qvisc_UR__k &
                                              + BZ0 * dvisco_dT * Te * Qvisc_UZ__k &
                                              + Bp0 * dvisco_dT * Te * Qvisc_Up__k &
                                              + (rho0*Te) * BgradVstar__k
                  else
                    Qjac_p (var_Up,var_rho) =   Qjac_p (var_Up,var_rho)           &
                                              + (rho*T0) * BgradVstar__p     
                    Qjac_k (var_Up,var_rho) = Qjac_k (var_Up,var_rho)             & 
                                              + (rho*T0) * BgradVstar__k
                          
                    Qjac_p (var_Up,var_T )  = + BR0 * Qconv_UR_Ti__p &
                                              + BZ0 * Qconv_UZ_Ti__p &
                                              + Bp0 * Qconv_Up_Ti__p &
                                              + BR0 * dvisco_dT * T * Qvisc_UR__p &
                                              + BZ0 * dvisco_dT * T * Qvisc_UZ__p &
                                              + Bp0 * dvisco_dT * T * Qvisc_Up__p &
                                              + (rho0*T) * BgradVstar__p &
                                              - v * (BR0*PneoR_Ti__p + BZ0*PneoZ_Ti__p)
                    Qjac_n (var_Up,var_T )  = + BR0 * Qconv_UR_Ti__n &
                                              + BZ0 * Qconv_UZ_Ti__n &
                                              + Bp0 * Qconv_Up_Ti__n &
                                              - v * (BR0*PneoR_Ti__n + BZ0*PneoZ_Ti__n)
                    Qjac_k (var_Up,var_T )  = + BR0 * dvisco_dT * T * Qvisc_UR__k &
                                              + BZ0 * dvisco_dT * T * Qvisc_UZ__k &
                                              + Bp0 * dvisco_dT * T * Qvisc_Up__k &
                                              + (rho0*T) * BgradVstar__k
                  endif

                  if ( with_neutrals) then
                    Qjac_p (var_Up,var_AR)  = Qjac_p (var_Up,var_AR) &
                                              - v * rho0_corr * rhon0      * Sion_T * (Bp0_AR*Up0) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (Bp0_AR*Up0)
                    Qjac_n (var_Up,var_AR)  = Qjac_n (var_Up,var_AR) &
                                              - v * rho0_corr * rhon0      * Sion_T * (BZ0_AR__n*UZ0) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (BZ0_AR__n*UZ0)

                    Qjac_p (var_Up,var_AZ)  = Qjac_p (var_Up,var_AZ) &
                                              - v * rho0_corr * rhon0      * Sion_T * (Bp0_AZ*Up0) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (Bp0_AZ*Up0)
                    Qjac_n (var_Up,var_AZ)  = Qjac_n (var_Up,var_AZ) &
                                              - v * rho0_corr * rhon0      * Sion_T * (BR0_AZ__n*UR0) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (BR0_AZ__n*UR0)

                    Qjac_p (var_Up,var_A3)  = Qjac_p (var_Up,var_A3) &
                                              - v * rho0_corr * rhon0      * Sion_T * (BR0_A3*UR0 + BZ0_A3*UZ0) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (BR0_A3*UR0 + BZ0_A3*UZ0)

                    Qjac_p (var_Up,var_UR)  = Qjac_p (var_Up,var_UR) &
                                              - v * rho0_corr * rhon0      * Sion_T * (BR0*UR) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (BR0*UR)

                    Qjac_p (var_Up,var_UZ)  = Qjac_p (var_Up,var_UZ) &
                                              - v * rho0_corr * rhon0      * Sion_T * (BZ0*UZ) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (BZ0*UZ)

                    Qjac_p (var_Up,var_Up)  =  Qjac_p (var_Up,var_Up) &
                                              - v * rho0_corr * rhon0      * Sion_T * (Bp0*Up) &
                                              + v * rho0_corr * rho0_corr  * Srec_T * (Bp0*Up)
                    Qjac_p (var_Up,var_rho) = Qjac_p (var_Up,var_rho) &
                                              - v *       rho * rhon0      * Sion_T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0) &
                                              + v * 2.0 * rho * rho0_corr  * Srec_T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0)

                    if(with_TiTe)then
                      Qjac_p (var_Up,var_Te)  = Qjac_p (var_Up,var_Te) &
                                                - v * rho0_corr * rhon0      * dSion_dT * Te * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0) &
                                                + v * rho0_corr * rho0_corr  * dSrec_dT * Te * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0)
                    else
                      Qjac_p (var_Up,var_T )  = Qjac_p (var_Up,var_T) &
                                                - v * rho0_corr * rhon0      * dSion_dT * T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0) &
                                                + v * rho0_corr * rho0_corr  * dSrec_dT * T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0)
                    endif

                    Qjac_p (var_Up,var_rhon) = - v * rho0_corr * rhon      * Sion_T * (BR0*UR0 + BZ0*UZ0 + Bp0*Up0)

                  endif

                  if ( with_impurities ) then
                    Qjac_p (var_Up,var_AR)  = Qjac_p (var_Up,var_AR)        &
                                            - v * (source_bg + source_imp) * (Bp0_AR*Up0)
                    Qjac_n (var_Up,var_AR)  = Qjac_n (var_Up,var_AR)        &
                                            - v * (source_bg + source_imp) * (BZ0_AR__n*UZ0)

                    Qjac_p (var_Up,var_AZ)  = Qjac_p (var_Up,var_AZ)        &
                                            - v * (source_bg + source_imp) * (Bp0_AZ*Up0)
                    Qjac_n (var_Up,var_AZ)  = Qjac_n (var_Up,var_AZ) &
                                            - v * (source_bg + source_imp) * (BR0_AZ__n*UR0)

                    Qjac_p (var_Up,var_A3)  = Qjac_p (var_Up,var_A3)    &
                                            - v * (source_bg + source_imp) * (BR0_A3*UR0 + BZ0_A3*UZ0)

                    Qjac_p (var_Up,var_UR)  = Qjac_p (var_Up,var_UR) &
                                            - v * (source_bg + source_imp) * (BR0*UR)

                    Qjac_p (var_Up,var_UZ)  = Qjac_p (var_Up,var_UZ) &
                                            - v * (source_bg + source_imp) * (BZ0*UZ)

                    Qjac_p (var_Up,var_Up)  = Qjac_p (var_Up,var_Up) &
                                            - v * (source_bg + source_imp) * (Bp0*Up)

                    if(with_TiTe)then
                      Qjac_p(var_Up, var_Ti)   =  Qjac_p(var_Up, var_Ti)    &
                                               +  BgradVstar__p * (rhoimp0*alpha_i*Ti)
                      Qjac_k(var_Up, var_Ti)   =  Qjac_k(var_Up, var_Ti)    &
                                               +  BgradVstar__k * (rhoimp0*alpha_i*Ti)

                      Qjac_p(var_Up, var_Te)   =  Qjac_p(var_Up, var_Te)    &
                                               +  BgradVstar__p * (rhoimp0*alpha_e*Te + rhoimp0*Te0*dalpha_e_dT*Te)
                      Qjac_k(var_Up, var_Te)   =  Qjac_k(var_Up, var_Te)    &
                                               +  BgradVstar__k * (rhoimp0*alpha_e*Te + rhoimp0*Te0*dalpha_e_dT*Te)

                      Qjac_p(var_Up, var_rhoimp) =  Qjac_p(var_Up, var_rhoimp) &
                                                 + BgradVstar__p * (rhoimp*(alpha_i*Ti0+alpha_e*Te0))
                      Qjac_k(var_Up, var_rhoimp) =  Qjac_k(var_Up, var_rhoimp) &
                                                 + BgradVstar__k * (rhoimp*(alpha_i*Ti0+alpha_e*Te0))
                    else
                      Qjac_p(var_Up, var_T)    =  Qjac_p(var_Up, var_T)    &
                                               +  BgradVstar__p * (rhoimp0*alpha_imp*T + rhoimp0*T0*dalpha_imp_dT*T)
                      Qjac_k(var_Up, var_T)    =  Qjac_k(var_Up, var_T)    &
                                               +  BgradVstar__k * (rhoimp0*alpha_imp*T + rhoimp0*T0*dalpha_imp_dT*T)

                      Qjac_p(var_Up, var_rhoimp) =  Qjac_p(var_Up, var_rhoimp) &
                                                 + BgradVstar__p * (rhoimp*alpha_imp*T0)
                      Qjac_k(var_Up, var_rhoimp) =  Qjac_k(var_Up, var_rhoimp) &
                                                 + BgradVstar__k * (rhoimp*alpha_imp*T0)
                    endif

                  endif

                  !###################################################################################################
                  !#  equation 7   (Density equation)                                                                #
                  !###################################################################################################
                  Pjac   (var_rho,var_rho) =   v * rho

                  Qjac_p (var_rho,var_AR)  = + rho0 * VdiaGradVstar_AR__p &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__p * BgradRho       / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho_AR__p / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho       / BB2**2 * BB2_AR__p
                  Qjac_n (var_rho,var_AR)  = + rho0 * VdiaGradVstar_AR__n &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__n * BgradRho       / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho_AR__n / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho       / BB2**2 * BB2_AR__n
                  Qjac_k (var_rho,var_AR)  = + rho0 * VdiaGradVstar_AR__k &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__k * BgradRho       / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho_AR__p / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho       / BB2**2 * BB2_AR__p
                  Qjac_kn(var_rho,var_AR)  = + rho0 * VdiaGradVstar_AR__kn &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho_AR__n / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho       / BB2**2 * BB2_AR__n

                  Qjac_p (var_rho,var_AZ)  = + rho0 * VdiaGradVstar_AZ__p &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__p * BgradRho       / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho_AZ__p / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho       / BB2**2 * BB2_AZ__p
                  Qjac_n (var_rho,var_AZ)  = + rho0 * VdiaGradVstar_AZ__n &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__n * BgradRho       / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho_AZ__n / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho       / BB2**2 * BB2_AZ__n
                  Qjac_k (var_rho,var_AZ)  = + rho0 * VdiaGradVstar_AZ__k &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__k * BgradRho       / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho_AZ__p / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho       / BB2**2 * BB2_AZ__p
                  Qjac_kn(var_rho,var_AZ)  = + rho0 * VdiaGradVstar_AZ__kn &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho_AZ__n / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho       / BB2**2 * BB2_AZ__n

                  Qjac_p (var_rho,var_A3)  = + rho0 * VdiaGradVstar_A3__p &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__p * BgradRho    / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho_A3 / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * BgradRho    / BB2**2 * BB2_A3
                  Qjac_n (var_rho,var_A3)  = + rho0 * VdiaGradVstar_A3__n
                  Qjac_k (var_rho,var_A3)  = + rho0 * VdiaGradVstar_A3__k &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__k * BgradRho    / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho_A3 / BB2 &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRho    / BB2**2 * BB2_A3
                  Qjac_kn(var_rho,var_A3)  = + rho0 * VdiaGradVstar_A3__kn

                  Qjac_p (var_rho,var_UR)  = - v * ( rho0 * divU_UR + UgradRho_UR )

                  Qjac_p (var_rho,var_UZ)  = - v * ( rho0 * divU_UZ + UgradRho_UZ )

                  Qjac_p (var_rho,var_Up)  = - v * (                + UgradRho_Up )
                  Qjac_n (var_rho,var_Up)  = - v * ( rho0 * divU_Up__n )

                  Qjac_p (var_rho,var_rho) = - v * ( rho * divU + UgradRho_rho__p )                   &
                                             + rho  * VdiaGradVstar__p &
                                             + rho0 * VdiaGradVstar_rho__p &
                                             - D_prof * gradRho_gradVstar_rho__p                      &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRho_rho__p / BB2 &
                                             - D_perp_num * lap_Vstar * lap_bf
                  Qjac_n (var_rho,var_rho) = - v * (UgradRho_rho__n )                                 &
                                             + rho0 * VdiaGradVstar_rho__n &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRho_rho__n / BB2
                  Qjac_k (var_rho,var_rho) = + rho0 * VdiaGradVstar_rho__k &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRho_rho__p / BB2
                  Qjac_kn(var_rho,var_rho) = + rho0 * VdiaGradVstar_rho__kn &
                                             - D_prof * gradRho_gradVstar_rho__kn                     &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRho_rho__n / BB2

                  if(with_TiTe)then                   
                    Qjac_p (var_rho,var_Ti ) = + rho0 * VdiaGradVstar_Ti__p
                    Qjac_n (var_rho,var_Ti ) = + rho0 * VdiaGradVstar_Ti__n
                    Qjac_k (var_rho,var_Ti ) = + rho0 * VdiaGradVstar_Ti__k
                    Qjac_kn(var_rho,var_Ti ) = + rho0 * VdiaGradVstar_Ti__kn
                  else
                    Qjac_p (var_rho,var_T ) = + rho0 * VdiaGradVstar_Ti__p
                    Qjac_n (var_rho,var_T ) = + rho0 * VdiaGradVstar_Ti__n
                    Qjac_k (var_rho,var_T ) = + rho0 * VdiaGradVstar_Ti__k
                    Qjac_kn(var_rho,var_T ) = + rho0 * VdiaGradVstar_Ti__kn
                  endif
                  if(with_neutrals)then
                    if(with_TiTe)then
                      Qjac_p (var_rho,var_Te ) = Qjac_p (var_rho,var_Te )         &
                                                 + v * rho0_corr * rhon0      * dSion_dT * Te            &
                                                 - v * rho0_corr * rho0_corr  * dSrec_dT * Te
                    else                       
                      Qjac_p (var_rho,var_T ) = Qjac_p (var_rho,var_T )           &
                                                + v * rho0_corr * rhon0      * dSion_dT * T            &
                                                - v * rho0_corr * rho0_corr  * dSrec_dT * T
                    endif      
                    Qjac_p (var_rho,var_rho) = Qjac_p (var_rho,var_rho)                               &
                                             + v *       rho * rhon0      * Sion_T                    &
                                             - v * 2.0 * rho * rho0_corr  * Srec_T 
                    Qjac_p (var_rho,var_rhon)= + v * rho0_corr * rhon     * Sion_T
                  endif
                  if(with_impurities)then
                    Qjac_p (var_rho,var_AR)  = Qjac_p (var_rho,var_AR) &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__p * BgradRhoimp       / BB2 &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_AR__p / BB2 &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AR__p &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__p * BgradRhoimp       / BB2 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_AR__p    / BB2 &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp          / BB2**2 * BB2_AR__p
                    Qjac_n (var_rho,var_AR)  = Qjac_n (var_rho,var_AR) &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__n * BgradRhoimp       / BB2 &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_AR__n / BB2 &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AR__n &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__n * BgradRhoimp       / BB2 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_AR__n / BB2 &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AR__n
                    Qjac_k (var_rho,var_AR)  = Qjac_k (var_rho,var_AR) &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__k * BgradRhoimp       / BB2 &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_AR__p / BB2 &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AR__p &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__k * BgradRhoimp       / BB2 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_AR__p / BB2 &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AR__p
                    Qjac_kn(var_rho,var_AR)  = Qjac_kn(var_rho,var_AR) &
                                             + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * BgradRhoimp_AR__n / BB2 &
                                             - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AR__n &
                                             - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_AR__n / BB2 &
                                             + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AR__n

                    Qjac_p (var_rho,var_AZ)  = Qjac_p (var_rho,var_AZ) &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__p * BgradRhoimp       / BB2 &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_AZ__p / BB2 &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AZ__p &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__p * BgradRhoimp       / BB2 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_AZ__p / BB2 &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AZ__p
                    Qjac_n (var_rho,var_AZ)  = Qjac_n (var_rho,var_AZ) &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__n * BgradRhoimp       / BB2 &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_AZ__n / BB2 &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AZ__n &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__n * BgradRhoimp       / BB2 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_AZ__n / BB2 &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp       / BB2**2 * BB2_AZ__n
                    Qjac_k (var_rho,var_AZ)  = Qjac_k (var_rho,var_AZ) &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__k * BgradRhoimp       / BB2 &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_AZ__p / BB2 &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AZ__p &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__k * BgradRhoimp       / BB2 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_AZ__p / BB2 &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AZ__p
                    Qjac_kn(var_rho,var_AZ)  = Qjac_kn(var_rho,var_AZ) &
                                              + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_AZ__n / BB2 &
                                              - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AZ__n &
                                              - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_AZ__n / BB2 &
                                              + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp       / BB2**2 * BB2_AZ__n

                    Qjac_p (var_rho,var_A3)  = Qjac_p (var_rho,var_A3)                                             &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__p * BgradRhoimp    / BB2          &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_A3 / BB2             &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp    / BB2**2 * BB2_A3 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__p * BgradRhoimp    / BB2  &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_A3 / BB2     &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp    / BB2**2 * BB2_A3
                    Qjac_k (var_rho,var_A3)  = Qjac_k (var_rho,var_A3)                                             &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__k * BgradRhoimp    / BB2          &
                                               + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_A3 / BB2              &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp    / BB2**2 * BB2_A3 &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__k * BgradRhoimp    / BB2  &
                                               - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_A3 / BB2     &
                                               + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp    / BB2**2 * BB2_A3

                    Qjac_p (var_rho,var_rho) = Qjac_p (var_rho,var_rho)                                      &
                                               - D_prof * gradRhoimp_gradVstar_rhoimp__p                     &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2
                    Qjac_n (var_rho,var_rho) = Qjac_n (var_rho,var_rho)                                      &
                                               - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2
                    Qjac_k (var_rho,var_rho) = Qjac_k (var_rho,var_rho)                                      &
                                              - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2
                    Qjac_kn(var_rho,var_rho) = Qjac_kn(var_rho,var_rho)                                      &
                                              - D_prof * gradRhoimp_gradVstar_rhoimp__kn                     &
                                              - ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2

                    Qjac_p (var_rho,var_rhoimp) = + D_prof * gradRhoimp_gradVstar_rhoimp__p                      &
                                                  + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2 &
                                                  - D_prof_imp * gradRhoimp_gradVstar_rhoimp__p                  &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2
                    Qjac_n (var_rho,var_rhoimp) = + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2
                    Qjac_k (var_rho,var_rhoimp) = + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2
                    Qjac_kn(var_rho,var_rhoimp) = + D_prof * gradRhoimp_gradVstar_rhoimp__kn                     &
                                                  + ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2 &
                                                  - D_prof_imp * gradRhoimp_gradVstar_rhoimp__kn                 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2
                                       
                  endif
                  !###################################################################################################
                  !#  equation 8   (Ion Temperature  equation)                                                       #
                  !###################################################################################################
                  if(with_TiTe)then
                    Pjac   (var_Ti,var_Ti)  =   v * rho0_corr * Ti
                    Pjac   (var_Ti,var_rho) =   v * rho       * Ti0_corr

                    Qjac_p (var_Ti,var_AR)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_AR__p * BgradTi       / BB2                &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi_AR__p / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi       / BB2**2 * BB2_AR__p
                    Qjac_n (var_Ti,var_AR)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_AR__n * BgradTi       / BB2                &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi_AR__n / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi       / BB2**2 * BB2_AR__n
                    Qjac_k (var_Ti,var_AR)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_AR__k * BgradTi       / BB2                &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi_AR__p / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi       / BB2**2 * BB2_AR__p
                    Qjac_kn(var_Ti,var_AR)  = - (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi_AR__n / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi       / BB2**2 * BB2_AR__n

                    Qjac_p (var_Ti,var_AZ)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_AZ__p * BgradTi       / BB2                &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi_AZ__p / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi       / BB2**2 * BB2_AZ__p
                    Qjac_n (var_Ti,var_AZ)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_AZ__n * BgradTi       / BB2                &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi_AZ__n / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi       / BB2**2 * BB2_AZ__n
                    Qjac_k (var_Ti,var_AZ)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_AZ__k * BgradTi       / BB2                &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi_AZ__p / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi       / BB2**2 * BB2_AZ__p
                    Qjac_kn(var_Ti,var_AZ)  = - (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi_AZ__n / BB2                &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi       / BB2**2 * BB2_AZ__n

                    Qjac_p (var_Ti,var_A3)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_A3__p * BgradTi    / BB2             &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi_A3 / BB2             &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__p    * BgradTi    / BB2**2 * BB2_A3
                    Qjac_k (var_Ti,var_A3)  = - (ZKi_par_T-ZKi_prof) * BgradVstar_A3__k * BgradTi    / BB2             &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi_A3 / BB2             &
                                              + (ZKi_par_T-ZKi_prof) * BgradVstar__k    * BgradTi    / BB2**2 * BB2_A3

                    Qjac_p (var_Ti,var_UR)  = + v * ( - rho0 * UgradTi_UR - Ti0 * UgradRho_UR  -  gamma * pi0 * divU_UR) &
                                              + v * (gamma-1.d0) * Qvisc_T_UR__p
                    Qjac_n (var_Ti,var_UR)  = + v * (gamma-1.d0) * Qvisc_T_UR__n

                    Qjac_p (var_Ti,var_UZ)  = + v * ( - rho0 * UgradTi_UZ - Ti0 * UgradRho_UZ  -  gamma * pi0 * divU_UZ) &
                                              + v * (gamma-1.d0) * Qvisc_T_UZ__p
                    Qjac_n (var_Ti,var_UZ)  = + v * (gamma-1.d0) * Qvisc_T_UZ__n

                    Qjac_p (var_Ti,var_Up)  = + v * ( - rho0 * UgradTi_Up - Ti0 * UgradRho_Up                             ) &
                                              + v * (gamma-1.d0) * Qvisc_T_Up__p
                    Qjac_n (var_Ti,var_Up)  = + v * (                                          -  gamma * pi0 * divU_Up__n) &
                                              + v * (gamma-1.d0) * Qvisc_T_Up__n

                    Qjac_p (var_Ti,var_rho) = + v * ( - rho * UgradTi - Ti0 * UgradRho_rho__p  -  gamma * (rho*Ti0) * divU) &
                                              + v * ddTi_e_drho
                    Qjac_n (var_Ti,var_rho) = + v * (                 - Ti0 * UgradRho_rho__n                             )

                    Qjac_p (var_Ti,var_Ti)  = + v * ( - rho0 * UgradTi_Ti__p - Ti * UgradRho - gamma * (rho0*Ti) * divU ) &
                                              + v * (gamma-1.d0) * Qvisc_T_T__p                                           &
                                              - ZKi_prof * gradTi_gradVstar_Ti__p                                         &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p * BgradTi_Ti__p / BB2                &
                                              - (dZKi_par_dT*Ti    ) * BgradVstar__p * BgradTi       / BB2                &
                                              + v * ddTi_e_dTi                                                            &
                                              - ZK_i_perp_num * lap_Vstar * lap_bf
                    Qjac_n (var_Ti,var_Ti)  = + v * ( - rho0 * UgradTi_Ti__n                                            ) &
                                              + v * (gamma-1.d0) * Qvisc_T_T__n                                           &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__p * BgradTi_Ti__n / BB2
                    Qjac_k (var_Ti,var_Ti)  = - (ZKi_par_T-ZKi_prof) * BgradVstar__k * BgradTi_Ti__p / BB2                &
                                              - (dZKi_par_dT*Ti    ) * BgradVstar__k * BgradTi       / BB2
                    Qjac_kn(var_Ti,var_Ti)  = - ZKi_prof * gradTi_gradVstar_Ti__kn                                        &
                                              - (ZKi_par_T-ZKi_prof) * BgradVstar__k * BgradTi_Ti__n / BB2

                    Qjac_p (var_Ti,var_Te)  = + v * ddTi_e_dTe
                    if(with_neutrals)then
                      Qjac_p (var_Ti,var_UR)  = Qjac_p (var_Ti,var_UR) &
                                                + v * (gamma-1.d0) * 0.5d0 * vv2_UR * source_neutral
                      Qjac_p (var_Ti,var_UZ)  = Qjac_p (var_Ti,var_UZ) &
                                                + v * (gamma-1.d0) * 0.5d0 * vv2_UZ * source_neutral
                      Qjac_p (var_Ti,var_Up)  = Qjac_p (var_Ti,var_Up) &
                                                + v * (gamma-1.d0) * 0.5d0 * vv2_Up * source_neutral
                    endif
                    if(with_impurities)then
                      Pjac (var_Ti,var_Ti)     =   Pjac (var_Ti,var_Ti) &
                                               + v * rhoimp0_corr * alpha_i * Ti &
                                               + v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * Ti
                      Pjac (var_Ti,var_rhoimp) =   Pjac (var_Ti,var_rhoimp) &
                                               + v * Ti0_corr    * alpha_i     * rhoimp &
                                               + v * (gamma-1.d0) * E_ion * rhoimp

                      Qjac_p (var_Ti,var_UR)  = Qjac_p (var_Ti,var_UR)                                        &
                                              - v * rhoimp0 * alpha_i * UgradTi_UR                            &
                                              - v * Ti0 * alpha_i * UgradRhoimp_UR                            &
                                              - v * gamma * pif0 * divU_UR                                    &
                                              + v * (gamma-1.d0) * 0.5d0 * vv2_UR * (source_imp+source_bg)    &
                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTi_UR           &
                                              - v * (gamma-1.d0) * E_ion * UgradRhoimp_UR                     &
                                              - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_UR

                      Qjac_p (var_Ti,var_UZ)  = Qjac_p (var_Ti,var_UZ)                                     &
                                             - v * rhoimp0 * alpha_i * UgradTi_UZ                          &
                                             - v * Ti0 * alpha_i * UgradRhoimp_UZ                          &
                                             - v * gamma * pif0 * divU_UZ                                  &
                                             + v * (gamma-1.d0) * 0.5d0 * vv2_UZ * (source_imp+source_bg)  &
                                             - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTi_UZ         &
                                             - v * (gamma-1.d0) * E_ion * UgradRhoimp_UZ                   &
                                             - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_UZ

                      Qjac_p (var_Ti,var_Up)  = Qjac_p (var_Ti,var_Up)                                     &
                                             - v * rhoimp0 * alpha_i * UgradTi_Up                          &
                                             - v * Ti0 * alpha_i * UgradRhoimp_Up                          &
                                             + v * (gamma-1.d0) * 0.5d0 * vv2_Up * (source_imp+source_bg)  &
                                             - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTi_Up         &
                                             - v * (gamma-1.d0) * E_ion * UgradRhoimp_Up
                      Qjac_n (var_Ti,var_Up)  = Qjac_n (var_Ti,var_Up)                         &
                                             - v * gamma * pif0 * divU_Up__n                   &
                                             - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_Up__n

                      Qjac_p (var_Ti,var_Ti)  = Qjac_p (var_Ti,var_Ti)                          &
                                              - v * rhoimp0 * alpha_i * UgradTi_Ti__p           &
                                              - v * Ti  * alpha_i * UgradRhoimp                 &
                                              - v * gamma * (rhoimp0 * alpha_i * Ti) * divU

                       Qjac_n (var_Ti,var_Ti)  = Qjac_n (var_Ti,var_Ti)                           &
                                               - v * rhoimp0 * alpha_i * UgradTi_Ti__n            &
                                               - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTi_Ti__n

                       Qjac_p (var_Ti,var_rhoimp)= Qjac_p (var_Ti,var_rhoimp)                           &
                                                 - v * rhoimp * alpha_i* UgradTi   &
                                                 - v * Ti0 * alpha_i * UgradRhoimp_rhoimp__p            &
                                                 - v * gamma * (rhoimp * alpha_i * Ti0) * divU
                       Qjac_n (var_Ti,var_rhoimp)= Qjac_n (var_Ti,var_rhoimp)                         &
                                                 - v * Ti0 * alpha_i * UgradRhoimp_rhoimp__n

                    endif

                    !###################################################################################################
                    !#  equation 9   (Electron Temperature  equation)                                                  #
                    !###################################################################################################
                    Pjac   (var_Te,var_Te)  =   v * rho0_corr * Te
                    Pjac   (var_Te,var_rho) =   v * rho       * Te0_corr

                    Qjac_p (var_Te,var_AR)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_AR__p * BgradTe       / BB2                &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe_AR__p / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe       / BB2**2 * BB2_AR__p &
                                              + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AR__p
                    Qjac_n (var_Te,var_AR)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_AR__n * BgradTe       / BB2                &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe_AR__n / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe       / BB2**2 * BB2_AR__n &
                                              + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AR__n
                    Qjac_k (var_Te,var_AR)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_AR__k * BgradTe       / BB2                &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe_AR__p / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe       / BB2**2 * BB2_AR__p
                    Qjac_kn(var_Te,var_AR)  = - (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe_AR__n / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe       / BB2**2 * BB2_AR__n
                    Qjac_pnn(var_Te,var_AR)  = v * (gamma-1.0d0) * eta_T_ohm * JJ2_AR__nn

                    Qjac_p (var_Te,var_AZ)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_AZ__p * BgradTe       / BB2                &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe_AZ__p / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe       / BB2**2 * BB2_AZ__p &
                                              + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AZ__p
                    Qjac_n (var_Te,var_AZ)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_AZ__n * BgradTe       / BB2                &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe_AZ__n / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe       / BB2**2 * BB2_AZ__n &
                                              + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AZ__n
                    Qjac_k (var_Te,var_AZ)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_AZ__k * BgradTe       / BB2                &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe_AZ__p / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe       / BB2**2 * BB2_AZ__p
                    Qjac_kn(var_Te,var_AZ)  = - (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe_AZ__n / BB2                &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe       / BB2**2 * BB2_AZ__n
                    Qjac_pnn(var_Te,var_AZ) = v * (gamma-1.0d0) * eta_T_ohm * JJ2_AZ__nn

                    Qjac_p (var_Te,var_A3)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_A3__p * BgradTe    / BB2             &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe_A3 / BB2             &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__p    * BgradTe    / BB2**2 * BB2_A3 &
                                              + v * (gamma-1.0d0) * eta_T_ohm * JJ2_A3__p
                    Qjac_k (var_Te,var_A3)  = - (ZKe_par_T-ZKe_prof) * BgradVstar_A3__k * BgradTe    / BB2             &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe_A3 / BB2             &
                                              + (ZKe_par_T-ZKe_prof) * BgradVstar__k    * BgradTe    / BB2**2 * BB2_A3
                    Qjac_n (var_Te,var_A3)  = v * (gamma-1.0d0) * eta_T_ohm * JJ2_A3__n
                    Qjac_pnn(var_Te,var_A3) = v * (gamma-1.0d0) * eta_T_ohm * JJ2_A3__nn

                    Qjac_p (var_Te,var_UR)  = + v * ( - rho0 * UgradTe_UR - Te0 * UgradRho_UR - gamma * pe0 * divU_UR  ) &
                                              + v * (gamma-1.d0) * Qvisc_T_UR__p
                    Qjac_n (var_Te,var_UR)  = + v * (gamma-1.d0) * Qvisc_T_UR__n

                    Qjac_p (var_Te,var_UZ)  = + v * ( - rho0 * UgradTe_UZ - Te0 * UgradRho_UZ - gamma * pe0 * divU_UZ  ) &
                                              + v * (gamma-1.d0) * Qvisc_T_UZ__p
                    Qjac_n (var_Te,var_UZ)  = + v * (gamma-1.d0) * Qvisc_T_UZ__n

                    Qjac_p (var_Te,var_Up)  = + v * ( - rho0 * UgradTe_Up - Te0 * UgradRho_Up                             ) &
                                              + v * (gamma-1.d0) * Qvisc_T_Up__p
                    Qjac_n (var_Te,var_Up)  = + v * (                                          -  gamma * pe0 * divU_Up__n) &
                                              + v * (gamma-1.d0) * Qvisc_T_Up__n

                    Qjac_p (var_Te,var_rho) = + v * ( - rho * UgradTe - Te0 * UgradRho_rho__p  - gamma * (rho*Te0) * divU ) &
                                              + v * ddTe_i_drho
                    Qjac_n (var_Te,var_rho) = + v * (                 - Te0 * UgradRho_rho__n                             )

                    Qjac_p (var_Te,var_Te)  = + v * ( - rho0 * UgradTe_Te__p - Te * UgradRho - gamma * (rho0*Te) * divU ) &
                                              + v * (gamma-1.d0) * Qvisc_T_T__p                                           &
                                              - ZKe_prof * gradTe_gradVstar_Te__p                                         &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p * BgradTe_Te__p / BB2                &
                                              - (dZKe_par_dT*Te    ) * BgradVstar__p * BgradTe       / BB2                &
                                              + v * ddTe_i_dTe                                                            &
                                              + v * (gamma-1.0d0) * deta_dT_ohm * Te * JJ2                                &
                                              - ZK_e_perp_num * lap_Vstar * lap_bf
                    Qjac_n (var_Te,var_Te)  = + v * ( - rho0 * UgradTe_Te__n                                            ) &
                                              + v * (gamma-1.d0) * Qvisc_T_T__n                                           &
                                              - (ZKe_par_T-ZKe_prof) * BgradVstar__p * BgradTe_Te__n / BB2
                    Qjac_k (var_Te,var_Te)  = - (ZKe_par_T-ZKe_prof) * BgradVstar__k * BgradTe_Te__p / BB2                &
                                              - (dZKe_par_dT*Te    ) * BgradVstar__k * BgradTe       / BB2
                    Qjac_kn(var_Te,var_Te)  = - ZKe_prof * gradTe_gradVstar_Te__kn                                        &
                                             - (ZKe_par_T-ZKe_prof) * BgradVstar__k * BgradTe_Te__n / BB2

                    Qjac_p (var_Te,var_Ti)  = + v * ddTe_i_dTi

                   if(with_neutrals)then
                      Qjac_p (var_Te,var_rho) = Qjac_p (var_Te,var_rho) &
                                                - v * ksi_ion_norm * rho * rhon0_corr * Sion_T                                  &
                                                - v *       rho * rhon0_corr * LradDrays_T                                &
                                                - v * 2.0 * rho * rho0_corr  * LradDcont_T                                &
                                                - v *       rho * frad_bg

                      Qjac_p (var_Te,var_Te)  = Qjac_p (var_Te,var_Te) &
                                                - v * ksi_ion_norm * rho0_corr * rhon0_corr * dSion_dT * Te                     &
                                                - v * rho0_corr * rhon0_corr * dLradDrays_dT * Te                         &
                                                - v * rho0_corr * rho0_corr  * dLradDcont_dT * Te                         &
                                                - v * rho0_corr * dfrad_bg_dT * Te

                      Qjac_p (var_Te,var_rhon)= Qjac_p (var_Te,var_rhon)                 &
                                                - v * ksi_ion_norm * rho0_corr * rhon * Sion_T &
                                                - v * rho0_corr * rhon * LradDrays_T
                    endif
                    
                    if(with_impurities)then
                      Pjac (var_Te,var_rho)    = Pjac (var_Te,var_rho) &
                                               + v * (gamma-1.d0) * E_ion_bg * rho
                      Pjac (var_Te,var_Te)     =   Pjac (var_Te,var_Te) &
                                               + v * rhoimp0_corr * (alpha_e + dalpha_e_dT * Te0_corr) * Te &
                                               + v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * Te
                      Pjac (var_Te,var_rhoimp) =   Pjac (var_Te,var_rhoimp) &
                                               + v * Te0_corr    * alpha_e * rhoimp &
                                               + v * (gamma-1.d0) * E_ion * rhoimp  &
                                               - v * (gamma-1.d0) * E_ion_bg * rhoimp

                      Qjac_p (var_Te,var_AR)  = Qjac_p (var_Te,var_AR)                &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__p * BgradRhoimp       / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AR__p / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AR__p &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__p * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AR__p - BgradRhoimp_AR__p) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__p                                              
                      Qjac_n (var_Te,var_AR)  = Qjac_n (var_Te,var_AR) &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__n * BgradRhoimp       / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AR__n / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AR__n &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__n * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AR__n - BgradRhoimp_AR__n) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__n
                      Qjac_k (var_Te,var_AR)  = Qjac_k (var_Te,var_AR) &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__k * BgradRhoimp       / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AR__p / BB2 &
                                              +(gamma-1.d0) *  E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AR__p &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__k * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AR__p - BgradRhoimp_AR__p) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__p                                              
                      Qjac_kn(var_Te,var_AR)  = Qjac_kn(var_Te,var_AR) &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AR__n / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AR__n &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AR__n-BgradRhoimp_AR__n) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__n

                      Qjac_p (var_Te,var_AZ)  = Qjac_p (var_Te,var_AZ)  &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__p * BgradRhoimp       / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AZ__p / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AZ__p &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__p * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AZ__p - BgradRhoimp_AZ__p) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__p                                      
                      Qjac_n (var_Te,var_AZ)  = Qjac_n (var_Te,var_AZ)  &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__n * BgradRhoimp       / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AZ__n / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AZ__n &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__n * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AZ__n - BgradRhoimp_AZ__n) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__n
                      Qjac_k (var_Te,var_AZ)  = Qjac_k (var_Te,var_AZ)  &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__k * BgradRhoimp       / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AZ__p / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AZ__p &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__k * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AZ__p - BgradRhoimp_AZ__p) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__p
                      Qjac_kn(var_Te,var_AZ)  = Qjac_kn(var_Te,var_AZ)  &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AZ__n / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AZ__n &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AZ__n-BgradRhoimp_AZ__n) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__n

                      Qjac_p (var_Te,var_A3)  = Qjac_p (var_Te,var_A3) &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__p * BgradRhoimp    / BB2 &
                                              - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_A3 / BB2 &
                                              + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp    / BB2**2 * BB2_A3 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__p * (BgradRho-BgradRhoimp)       / BB2 &
                                              - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_A3 - BgradRhoimp_A3) / BB2 &
                                              + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_A3
                     Qjac_k (var_Te,var_A3)  = Qjac_k (var_Te,var_A3) &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__k * BgradRhoimp    / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_A3 / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp    / BB2**2 * BB2_A3 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__k * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_A3 - BgradRhoimp_A3) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_A3

                      Qjac_p (var_Te,var_UR)  = Qjac_p (var_Te,var_UR)                                        &
                                              - v * rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UgradTe_UR        &
                                              - v * Te0 * alpha_e * UgradRhoimp_UR                            &
                                              - v * gamma * pef0 * divU_UR                                    &
                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTe_UR           &
                                              - v * (gamma-1.d0) * E_ion * UgradRhoimp_UR                     &
                                              - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_UR                  &
                                              - v * (gamma-1.d0) * E_ion_bg * (UgradRho_UR-UgradRhoimp_UR)    &
                                              - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UR

                      Qjac_p (var_Te,var_UZ)  = Qjac_p (var_Te,var_UZ)                                     &
                                              - v * rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UgradTe_UZ      &
                                              - v * Te0 * alpha_e * UgradRhoimp_UZ                          &
                                              - v * gamma * pef0 * divU_UZ                                  &
                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTe_UZ         &
                                              - v * (gamma-1.d0) * E_ion * UgradRhoimp_UZ                   &
                                              - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_UZ                &
                                              - v * (gamma-1.d0) * E_ion_bg * (UgradRho_UZ-UgradRhoimp_UZ)  &
                                              - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UZ

                      Qjac_p (var_Te,var_Up)  = Qjac_p (var_Te,var_Up)                                     &
                                              - v * rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UgradTe_Up      &
                                              - v * Te0 * alpha_e * UgradRhoimp_Up                          &
                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTe_Up         &
                                              - v * (gamma-1.d0) * E_ion * UgradRhoimp_Up                   &
                                              - v * (gamma-1.d0) * E_ion_bg * (UgradRho_Up-UgradRhoimp_Up)                                             
                      Qjac_n (var_Te,var_Up)  = Qjac_n (var_Te,var_Up)                        &
                                              - v * gamma * pef0 * divU_Up__n                   &
                                              - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_Up__n &
                                              - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_Up__n
                      Qjac_p (var_Te,var_rho)  = Qjac_p (var_Te,var_rho)                      &
                                               - v * rho * rhoimp0 * Lrad                     &
                                               - v * rho * frad_bg                            &
                                               - v * (gamma-1.d0) * rho * E_ion_bg * divU

                      Qjac_p (var_Te,var_Te)  = Qjac_p (var_Te,var_Te)                          &
                                              - v * rhoimp0 * alpha_e * UgradTe_Te__p           &
                                              - v * rhoimp0 * dalpha_e_dT * Te * UgradTe        &
                                              - v * rhoimp0 * dalpha_e_dT * Te * UgradTe        & ! line is repeated and not by mistake
                                              - v * rhoimp0 * d2alpha_e_dT2 * Te * Te0 * UgradTe &
                                              - v * rhoimp0 * dalpha_e_dT * Te0 * UgradTe_Te__p  &

                                              - v * Te  * alpha_e * UgradRhoimp                &
                                              - v * Te0 * dalpha_e_dT * Te * UgradRhoimp       &

                                              - v * gamma * (rhoimp0*alpha_e*Te + rhoimp0*Te0*dalpha_imp_dT*Te) * divU                 &

                                              - v * rho0    * rhoimp0  * dLrad_dT  * Te              &
                                              - v * rhoimp0 * rhoimp0 * dalpha_e_dT * Te * Lrad  &
                                              - v * rhoimp0 * rhoimp0 * alpha_e * dLrad_dT  * Te  &

                                              - v * dalpha_e_dT * Te * rhoimp0 * frad_bg       &
                                              - v * alpha_e * rhoimp0 * dfrad_bg_dT * Te       &

                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTe_Te__p    &

                                              - v * (gamma-1.d0) * dE_ion_dT * Te * UgradRhoimp          &
                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * Te * divU       &
                                              - (gamma-1.d0) * dE_ion_dT * Te * D_prof_imp * gradRhoimp_gradVstar__p                 &
                                              - (gamma-1.d0) * dE_ion_dT * Te * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp / BB2

                       Qjac_k (var_Te,var_Te) = Qjac_k (var_Te,var_Te)   &
                                              - (gamma-1.d0) * dE_ion_dT * Te * D_prof_imp * gradRhoimp_gradVstar__k                 &
                                              - (gamma-1.d0) * dE_ion_dT * Te * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp / BB2

                       Qjac_n (var_Te,var_Te)  = Qjac_n (var_Te,var_Te)                           &
                                               - v * rhoimp0 * alpha_e * UgradTe_Te__n            &
                                               - v * rhoimp0 * dalpha_e_dT * Te0 * UgradTe_Te__n  &
                                               - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradTe_Te__n

                       Qjac_p (var_Te,var_rhoimp)= Qjac_p (var_Te,var_rhoimp)                           &
                                                 - v * rhoimp * (alpha_e + dalpha_e_dT*Te0) * UgradTe   &
                                                 - v * Te0 * alpha_e * UgradRhoimp_rhoimp__p            &
                                                 - v * gamma * (rhoimp * alpha_e * Te0) * divU          &
                                                 - v * rho0 * rhoimp * Lrad                             &
                                                 - 2.d0 * v * alpha_e * rhoimp0 * rhoimp * Lrad         &
                                                 - v * alpha_e * rhoimp * frad_bg                       &
                                                 + v * (gamma-1.d0) * deta_drhoimp0_ohm * rhoimp * JJ2  & 
                                                 - v * (gamma-1.d0) * rhoimp * dE_ion_dT * UgradTe     &
                                                 - v * (gamma-1.d0) * E_ion * UgradRhoimp_rhoimp__p     &
                                                 - v * (gamma-1.d0) * rhoimp * E_ion * divU             &
                                                 - (gamma-1.d0) * E_ion * D_prof_imp * gradRhoimp_gradVstar_rhoimp__p                   &
                                                 - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2 &
                                                 + v * (gamma-1.d0) * E_ion_bg * UgradRhoimp_rhoimp__p     &
                                                 + v * (gamma-1.d0) * rhoimp * E_ion_bg * divU             &
                                                 + (gamma-1.d0) * E_ion_bg * D_prof * gradRhoimp_gradVstar_rhoimp__p                 &
                                                 + (gamma-1.d0) * E_ion_bg * (D_par-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2
                       Qjac_n (var_Te,var_rhoimp)= Qjac_n (var_Te,var_rhoimp)                         &
                                                 - v * Te0 * alpha_e * UgradRhoimp_rhoimp__n          &
                                                 - v * (gamma-1.d0) * E_ion * UgradRhoimp_rhoimp__n    &
                                                 - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2 &
                                                 + v * (gamma-1.d0) * E_ion_bg * UgradRhoimp_rhoimp__n    &
                                                 + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2
                       Qjac_k (var_Te,var_rhoimp) = Qjac_k (var_Te,var_rhoimp) &
                                                  - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2 &
                                                  + (gamma-1.d0) * E_ion_bg * (D_par-D_prof_imp)      * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2                                                 
                       Qjac_kn(var_Te,var_rhoimp) = Qjac_kn(var_Te,var_rhoimp) &
                                                  - (gamma-1.d0) * E_ion * D_prof_imp * gradRhoimp_gradVstar_rhoimp__kn                  &
                                                  - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2

                    endif

                  else
                    !###################################################################################################
                    !#  single temperature equation
                    !###################################################################################################

                    Pjac   (var_T,var_T)   =   v * rho0_corr * T
                    Pjac   (var_T,var_rho) =   v * rho       * T0_corr

                    Qjac_p (var_T,var_AR)  = - (ZK_par_T-ZK_prof) * BgradVstar_AR__p * BgradT       / BB2                &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT_AR__p / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT       / BB2**2 * BB2_AR__p &
                                             + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AR__p
                    Qjac_n (var_T,var_AR)  = - (ZK_par_T-ZK_prof) * BgradVstar_AR__n * BgradT       / BB2                &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT_AR__n / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT       / BB2**2 * BB2_AR__n &
                                             + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AR__n
                    Qjac_k (var_T,var_AR)  = - (ZK_par_T-ZK_prof) * BgradVstar_AR__k * BgradT       / BB2                &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT_AR__p / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT       / BB2**2 * BB2_AR__p
                    Qjac_kn(var_T,var_AR)  = - (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT_AR__n / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT       / BB2**2 * BB2_AR__n
                    Qjac_pnn(var_T,var_AR)  = v * (gamma-1.0d0) * eta_T_ohm * JJ2_AR__nn

                    Qjac_p (var_T,var_AZ)  = - (ZK_par_T-ZK_prof) * BgradVstar_AZ__p * BgradT       / BB2                &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT_AZ__p / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT       / BB2**2 * BB2_AZ__p &
                                             + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AZ__p
                    Qjac_n (var_T,var_AZ)  = - (ZK_par_T-ZK_prof) * BgradVstar_AZ__n * BgradT       / BB2                &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT_AZ__n / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT       / BB2**2 * BB2_AZ__n &
                                             + v * (gamma-1.0d0) * eta_T_ohm * JJ2_AZ__n
                    Qjac_k (var_T,var_AZ)  = - (ZK_par_T-ZK_prof) * BgradVstar_AZ__k * BgradT       / BB2                &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT_AZ__p / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT       / BB2**2 * BB2_AZ__p
                    Qjac_kn(var_T,var_AZ)  = - (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT_AZ__n / BB2                &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT       / BB2**2 * BB2_AZ__n
                    Qjac_pnn(var_T,var_AZ) = v * (gamma-1.0d0) * eta_T_ohm * JJ2_AZ__nn

                    Qjac_p (var_T,var_A3)  = - (ZK_par_T-ZK_prof) * BgradVstar_A3__p * BgradT    / BB2             &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT_A3 / BB2             &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__p    * BgradT    / BB2**2 * BB2_A3 &
                                             + v * (gamma-1.0d0) * eta_T_ohm * JJ2_A3__p
                    Qjac_k (var_T,var_A3)  = - (ZK_par_T-ZK_prof) * BgradVstar_A3__k * BgradT    / BB2             &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT_A3 / BB2             &
                                             + (ZK_par_T-ZK_prof) * BgradVstar__k    * BgradT    / BB2**2 * BB2_A3
                    Qjac_n (var_T,var_A3)  = v * (gamma-1.0d0) * eta_T_ohm * JJ2_A3__n
                    Qjac_pnn(var_T,var_A3) = v * (gamma-1.0d0) * eta_T_ohm * JJ2_A3__nn

                    Qjac_p (var_T,var_UR)  = + v * ( - rho0 * UgradT_UR - Te0 * UgradRho_UR - gamma * p0 * divU_UR  ) &
                                             + v * (gamma-1.d0) * Qvisc_T_UR__p
                    Qjac_n (var_T,var_UR)  = + v * (gamma-1.d0) * Qvisc_T_UR__n

                    Qjac_p (var_T,var_UZ)  = + v * ( - rho0 * UgradT_UZ - T0 * UgradRho_UZ - gamma * p0 * divU_UZ  ) &
                                             + v * (gamma-1.d0) * Qvisc_T_UZ__p
                    Qjac_n (var_T,var_UZ)  = + v * (gamma-1.d0) * Qvisc_T_UZ__n

                    Qjac_p (var_T,var_Up)  = + v * ( - rho0 * UgradT_Up - T0 * UgradRho_Up                             ) &
                                             + v * (gamma-1.d0) * Qvisc_T_Up__p
                    Qjac_n (var_T,var_Up)  = + v * (                                          -  gamma * p0 * divU_Up__n) &
                                             + v * (gamma-1.d0) * Qvisc_T_Up__n

                    Qjac_p (var_T,var_rho) = + v * ( - rho * UgradT - T0 * UgradRho_rho__p  - gamma * (rho*T0) * divU )
                    Qjac_n (var_T,var_rho) = + v * (                - T0 * UgradRho_rho__n                             )

                    Qjac_p (var_T,var_T)   = + v * ( - rho0 * UgradT_T__p - T * UgradRho - gamma * (rho0*T) * divU ) &
                                             + v * (gamma-1.d0) * Qvisc_T_T__p                                           &
                                             - ZK_prof * gradT_gradVstar_T__p                                         &
                                             - (ZK_par_T-ZK_prof) * BgradVstar__p * BgradT_T__p / BB2                &
                                             - (dZK_par_dT*T    ) * BgradVstar__p * BgradT       / BB2                &
                                             + v * (gamma-1.0d0) * deta_dT_ohm * T * JJ2                                &
                                             - ZK_perp_num * lap_Vstar * lap_bf
                    Qjac_n (var_T,var_T)  = + v * ( - rho0 * UgradT_T__n                                            ) &
                                            + v * (gamma-1.d0) * Qvisc_T_T__n                                           &
                                            - (ZK_par_T-ZK_prof) * BgradVstar__p * BgradT_T__n / BB2
                    Qjac_k (var_T,var_T)  = - (ZK_par_T-ZK_prof) * BgradVstar__k * BgradT_T__p / BB2                &
                                            - (dZK_par_dT*T    ) * BgradVstar__k * BgradT       / BB2
                    Qjac_kn(var_T,var_T)  = - ZK_prof * gradT_gradVstar_T__kn                                        &
                                            - (ZK_par_T-ZK_prof) * BgradVstar__k * BgradT_T__n / BB2

                    if(with_neutrals)then
                      Qjac_p (var_T,var_rho) = Qjac_p (var_T,var_rho) &
                                             - v * ksi_ion_norm * rho * rhon0_corr * Sion_T                                  &
                                             - v *       rho * rhon0_corr * LradDrays_T                                &
                                             - v * 2.0 * rho * rho0_corr  * LradDcont_T                                &
                                             - v *       rho * frad_bg

                      Qjac_p (var_T,var_T)  = Qjac_p (var_T,var_T) &
                                            - v * ksi_ion_norm * rho0_corr * rhon0_corr * dSion_dT * T                     &
                                            - v * rho0_corr * rhon0_corr * dLradDrays_dT * T                         &
                                            - v * rho0_corr * rho0_corr  * dLradDcont_dT * T                         &
                                            - v * rho0_corr * dfrad_bg_dT * T

                      Qjac_p (var_T,var_rhon)= Qjac_p (var_T,var_rhon)                 &
                                             - v * ksi_ion_norm * rho0_corr * rhon * Sion_T  &
                                             - v * rho0_corr * rhon * LradDrays_T
                    endif

                    if(with_impurities)then
                      Pjac (var_T,var_rho)   = Pjac (var_T,var_rho) &
                                             + v * (gamma-1.d0) * E_ion_bg * rho     
                      Pjac (var_T,var_T)     =   Pjac (var_T,var_T) &
                                             + v * rhoimp0_corr * (alpha_imp + dalpha_imp_dT * T0_corr) * T &
                                             + v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * T
                      Pjac (var_T,var_rhoimp) =   Pjac (var_T,var_rhoimp) &
                                              + v * T0_corr    * alpha_imp * rhoimp &
                                              + v * (gamma-1.d0) * E_ion * rhoimp   &
                                              - v * (gamma-1.d0) * E_ion_bg * rhoimp 

                      Qjac_p (var_T,var_AR)  = Qjac_p (var_T,var_AR)                &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__p * BgradRhoimp       / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AR__p / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AR__p &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__p * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AR__p - BgradRhoimp_AR__p) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__p                                             
                      Qjac_n (var_T,var_AR)  = Qjac_n (var_T,var_AR) &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__n * BgradRhoimp       / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AR__n / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AR__n &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__n * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AR__n - BgradRhoimp_AR__n) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__n
                      Qjac_k (var_T,var_AR)  = Qjac_k (var_T,var_AR) &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__k * BgradRhoimp       / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AR__p / BB2 &
                                             +(gamma-1.d0) *  E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AR__p &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AR__k * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AR__p - BgradRhoimp_AR__p) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__p
                      Qjac_kn(var_T,var_AR)  = Qjac_kn(var_T,var_AR) &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AR__n / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AR__n &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AR__n-BgradRhoimp_AR__n) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AR__n

                      Qjac_p (var_T,var_AZ)  = Qjac_p (var_T,var_AZ)  &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__p * BgradRhoimp       / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AZ__p / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AZ__p &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__p * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AZ__p - BgradRhoimp_AZ__p) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__p                                     
                      Qjac_n (var_T,var_AZ)  = Qjac_n (var_T,var_AZ)  &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__n * BgradRhoimp       / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AZ__n / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AZ__n &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__n * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_AZ__n - BgradRhoimp_AZ__n) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__n
                      Qjac_k (var_T,var_AZ)  = Qjac_k (var_T,var_AZ)  &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__k * BgradRhoimp       / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AZ__p / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AZ__p &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_AZ__k * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AZ__p - BgradRhoimp_AZ__p) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__p
                      Qjac_kn(var_T,var_AZ)  = Qjac_kn(var_T,var_AZ)  &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AZ__n / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AZ__n &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_AZ__n-BgradRhoimp_AZ__n) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_AZ__n

                      Qjac_p (var_T,var_A3)  = Qjac_p (var_T,var_A3) &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__p * BgradRhoimp    / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_A3 / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp    / BB2**2 * BB2_A3 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__p * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho_A3 - BgradRhoimp_A3) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_A3
                      Qjac_k (var_T,var_A3)  = Qjac_k (var_T,var_A3) &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__k * BgradRhoimp    / BB2 &
                                             - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_A3 / BB2 &
                                             + (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp    / BB2**2 * BB2_A3 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar_A3__k * (BgradRho-BgradRhoimp)       / BB2 &
                                             - (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho_A3 - BgradRhoimp_A3) / BB2 &
                                             + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k    * (BgradRho-BgradRhoimp)       / BB2**2 * BB2_A3

                      Qjac_p (var_T,var_UR)  = Qjac_p (var_T,var_UR)                                        &
                                             - v * rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UgradT_UR     &
                                             - v * T0 * alpha_imp * UgradRhoimp_UR                          &
                                             - v * gamma * pf0 * divU_UR                                    &
                                             - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradT_UR           &
                                             - v * (gamma-1.d0) * E_ion * UgradRhoimp_UR                     &
                                             - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_UR                  &
                                             - v * (gamma-1.d0) * E_ion_bg * (UgradRho_UR-UgradRhoimp_UR)    &
                                             - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UR

                      Qjac_p (var_T,var_UZ)  = Qjac_p (var_T,var_UZ)                                     &
                                             - v * rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UgradT_UZ      &
                                             - v * T0 * alpha_imp * UgradRhoimp_UZ                          &
                                             - v * gamma * pf0 * divU_UZ                                  &
                                             - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradT_UZ         &
                                             - v * (gamma-1.d0) * E_ion * UgradRhoimp_UZ                   &
                                             - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_UZ                & 
                                             - v * (gamma-1.d0) * E_ion_bg * (UgradRho_UZ-UgradRhoimp_UZ)    &
                                             - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UZ

                      Qjac_p (var_T,var_Up)  = Qjac_p (var_T,var_Up)                                     &
                                            - v * rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UgradT_Up      &
                                            - v * T0 * alpha_imp * UgradRhoimp_Up                          &
                                            - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradT_Up         &
                                            - v * (gamma-1.d0) * E_ion * UgradRhoimp_Up                  &
                                            - v * (gamma-1.d0) * E_ion_bg * (UgradRho_Up-UgradRhoimp_Up)
                      Qjac_n (var_T,var_Up)  = Qjac_n (var_T,var_Up)                        &
                                             - v * gamma * pf0 * divU_Up__n                   &
                                             - v * (gamma-1.d0) * rhoimp0 * E_ion * divU_Up__n&
                                             - v * (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_Up__n

                      Qjac_p (var_T,var_rho)  = Qjac_p (var_T,var_rho)                      &
                                              - v * rho * rhoimp0 * Lrad                    &
                                              - v * rho * frad_bg                           &
                                              - v * (gamma-1.d0) * rho * E_ion_bg * divU

                      Qjac_p (var_T,var_T)   = Qjac_p (var_T,var_T)                          &
                                             - v * rhoimp0 * alpha_imp * UgradT_T__p           &
                                             - v * rhoimp0 * dalpha_imp_dT * T * UgradT        &
                                             - v * rhoimp0 * dalpha_imp_dT * T * UgradT        & ! line is repeated and not by mistake
                                             - v * rhoimp0 * d2alpha_imp_dT2 * T * T0 * UgradT &
                                             - v * rhoimp0 * dalpha_imp_dT * T0 * UgradT_T__p  &

                                             - v * T  * alpha_imp * UgradRhoimp               &
                                             - v * T0 * dalpha_imp_dT * T * UgradRhoimp       &

                                             - v * gamma * (rhoimp0*alpha_imp*T + rhoimp0*T0*dalpha_imp_dT*T) * divU    &

                                             - v * rho0    * rhoimp0  * dLrad_dT  * T              &
                                             - v * rhoimp0 * rhoimp0 * dalpha_e_dT * T * Lrad  &
                                             - v * rhoimp0 * rhoimp0 * alpha_e * dLrad_dT  * T  &

                                             - v * dalpha_e_dT * T * rhoimp0 * frad_bg       &
                                             - v * alpha_e * rhoimp0 * dfrad_bg_dT * T       &

                                             - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradT_T__p    &

                                             - v * (gamma-1.d0) * dE_ion_dT * T * UgradRhoimp          &
                                             - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * T * divU       &
                                             - (gamma-1.d0) * dE_ion_dT * T * D_prof_imp * gradRhoimp_gradVstar__p                 &
                                             - (gamma-1.d0) * dE_ion_dT * T * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp / BB2

                       Qjac_k (var_T,var_T ) = Qjac_k (var_T,var_T)   &
                                             - (gamma-1.d0) * dE_ion_dT * T * D_prof_imp * gradRhoimp_gradVstar__k                 &
                                             - (gamma-1.d0) * dE_ion_dT * T * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp / BB2

                       Qjac_n (var_T,var_T)   = Qjac_n (var_T,var_T)                           &
                                              - v * rhoimp0 * alpha_imp * UgradT_T__n            &
                                              - v * rhoimp0 * dalpha_imp_dT * T0 * UgradTe_Te__n  &
                                              - v * (gamma-1.d0) * rhoimp0 * dE_ion_dT * UgradT_T__n

                       Qjac_p (var_T,var_rhoimp)= Qjac_p (var_T,var_rhoimp)                           &
                                                - v * rhoimp * (alpha_imp + dalpha_imp_dT*T0) * UgradT   &
                                                - v * T0 * alpha_imp * UgradRhoimp_rhoimp__p            &
                                                - v * gamma * (rhoimp * alpha_imp * T0) * divU          &
                                                - v * rho0 * rhoimp * Lrad                             &
                                                - 2.0d0 * v * alpha_e * rhoimp0 * rhoimp * Lrad       &
                                                - v * alpha_e * rhoimp * frad_bg                       &
                                                + v * (gamma-1.d0) * deta_drhoimp0_ohm * rhoimp * JJ2  &
                                                - v * (gamma-1.d0) * rhoimp * dE_ion_dT * UgradTe     &
                                                - v * (gamma-1.d0) * E_ion * UgradRhoimp_rhoimp__p     &
                                                - v * (gamma-1.d0) * rhoimp * E_ion * divU             &
                                                - (gamma-1.d0) * E_ion * D_prof_imp * gradRhoimp_gradVstar_rhoimp__p                   &
                                                - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2 &
                                                + v * (gamma-1.d0) * E_ion_bg * UgradRhoimp_rhoimp__p     &
                                                + v * (gamma-1.d0) * rhoimp * E_ion_bg * divU             &
                                                + (gamma-1.d0) * E_ion_bg * D_prof * gradRhoimp_gradVstar_rhoimp__p                 &
                                                + (gamma-1.d0) * E_ion_bg * (D_par-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2

                       Qjac_n (var_T,var_rhoimp) = Qjac_n (var_T,var_rhoimp)                         &
                                                 - v * T0 * alpha_imp * UgradRhoimp_rhoimp__n          &
                                                 - v * (gamma-1.d0) * E_ion * UgradRhoimp_rhoimp__n    &
                                                 - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2 &
                                                 + v * (gamma-1.d0) * E_ion_bg * UgradRhoimp_rhoimp__n    &
                                                 + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2                                        
                       Qjac_k (var_T,var_rhoimp) = Qjac_k (var_T,var_rhoimp) &
                                                 - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2 &
                                                 + (gamma-1.d0) * E_ion_bg * (D_par-D_prof_imp)      * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2
                       Qjac_kn(var_T,var_rhoimp) = Qjac_kn(var_T,var_rhoimp) &
                                                 - (gamma-1.d0) * E_ion * D_prof_imp * gradRhoimp_gradVstar_rhoimp__kn                  &
                                                 - (gamma-1.d0) * E_ion * ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2 &
                                                 + (gamma-1.d0) * E_ion_bg * D_prof * gradRhoimp_gradVstar_rhoimp__kn                  &
                                                 + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2 &
                                                 + (gamma-1.d0) * E_ion_bg * D_prof * gradRhoimp_gradVstar_rhoimp__kn                  &
                                                 + (gamma-1.d0) * E_ion_bg * ((D_par+D_par_sc_num*tau_sc)-D_prof) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2                                                
                    endif

                  endif

                  !###################################################################################################
                  !#  equation 10  (Neutrals density  equation)                                                      #
                  !###################################################################################################
                  if(with_neutrals)then
                    Pjac   (var_rhon,var_rhon)  = v * rhon

                    Qjac_p (var_rhon,var_rho )  = - v *       rho * rhon0_corr * Sion_T &
                                                  + v * 2.0 * rho * rho0_corr  * Srec_T
                    if (with_TiTe)then
                      Qjac_p (var_rhon,var_Te  )  = - v * rho0_corr * rhon0_corr * dSion_dT * Te &
                                                    + v * rho0_corr * rho0_corr  * dSrec_dT * Te
                    else
                      Qjac_p (var_rhon,var_T   )  = - v * rho0_corr * rhon0_corr * dSion_dT * T &
                                                    + v * rho0_corr * rho0_corr  * dSrec_dT * T
                    endif
                    Qjac_p (var_rhon,var_rhon)  = - Dn0R * rhon_R * v_R                &
                                                  - Dn0Z * rhon_Z * v_Z                &
                                                  - v * rho0_corr * rhon * Sion_T      &
                                                  - Dn_perp_num * lap_Vstar * lap_bf
                    Qjac_kn(var_rhon,var_rhon)  = - Dn0p * rhon_p * v_p/R**2
                  endif

                  !###################################################################################################
                  !#  equation 11 (impurities density  equation)
                  !###################################################################################################

                  if(with_impurities)then
                    Pjac   (var_rhoimp,var_rhoimp)  = v * rhoimp

                    Qjac_p (var_rhoimp,var_AR)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__p * BgradRhoimp       / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AR__p / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AR__p
                    Qjac_n (var_rhoimp,var_AR)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__n * BgradRhoimp       / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AR__n / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AR__n
                    Qjac_k (var_rhoimp,var_AR)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AR__k * BgradRhoimp       / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AR__p / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AR__p
                    Qjac_kn(var_rhoimp,var_AR)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AR__n / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AR__n

                    Qjac_p (var_rhoimp,var_AZ)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__p * BgradRhoimp       / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AZ__p / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AZ__p
                    Qjac_n (var_rhoimp,var_AZ)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__n * BgradRhoimp       / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_AZ__n / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp       / BB2**2 * BB2_AZ__n
                    Qjac_k (var_rhoimp,var_AZ)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_AZ__k * BgradRhoimp       / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AZ__p / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AZ__p
                    Qjac_kn(var_rhoimp,var_AZ)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_AZ__n / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp       / BB2**2 * BB2_AZ__n

                    Qjac_p (var_rhoimp,var_A3)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__p * BgradRhoimp    / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp_A3 / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p    * BgradRhoimp    / BB2**2 * BB2_A3
                    Qjac_k (var_rhoimp,var_A3)  = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar_A3__k * BgradRhoimp    / BB2 &
                                                  - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp_A3 / BB2 &
                                                  + ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k    * BgradRhoimp    / BB2**2 * BB2_A3

                    Qjac_p (var_rhoimp,var_UR)  = - v * ( rhoimp0_corr * divU_UR + UgradRhoimp_UR )

                    Qjac_p (var_rhoimp,var_UZ)  = - v * ( rhoimp0_corr * divU_UZ + UgradRhoimp_UZ )

                    Qjac_p (var_rhoimp,var_Up)  = - v * (                + UgradRhoimp_Up )
                    Qjac_n (var_rhoimp,var_Up)  = - v * ( rhoimp0_corr * divU_Up__n )

                    Qjac_p (var_rhoimp,var_rhoimp) = - v * ( rhoimp * divU + UgradRhoimp_rhoimp__p )                   &
                                                     - D_prof_imp * gradRhoimp_gradVstar_rhoimp__p                     &
                                                     - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__p / BB2 &
                                                     - Dn_perp_num * lap_Vstar * lap_bf
                    Qjac_n (var_rhoimp,var_rhoimp) = - v * (UgradRhoimp_rhoimp__n )                                      &
                                                     - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__p * BgradRhoimp_rhoimp__n / BB2
                    Qjac_k (var_rhoimp,var_rhoimp) = - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__p / BB2
                    Qjac_kn(var_rhoimp,var_rhoimp) = - D_prof_imp * gradRhoimp_gradVstar_rhoimp__kn                      &
                                                     - ((D_par_imp+D_par_imp_sc_num*tau_sc)-D_prof_imp) * BgradVstar__k * BgradRhoimp_rhoimp__n / BB2
                  endif

                  if (use_sc) call add_vms_to_elm()

                  if (use_fft) then
                    index_kl =       n_var*n_degrees*(k-1) +       n_var*(l-1) + 1
                    do ivar= 1,n_var
                      do kvar= 1,n_var
                        ij = ivar
                        kl = index_kl + (kvar-1)

                        amat(ivar,kvar)  = (1.d0+zeta)*Pjac(ivar,kvar) - tstep * theta * Qjac_p(ivar,kvar)
                        ELM_p(mp,kl,ij)  = ELM_p(mp,kl,ij)  +  wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar)  = - tstep * theta * Qjac_k(ivar,kvar)
                        ELM_k(mp,kl,ij)  = ELM_k(mp,kl,ij)  +  wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar)  = - tstep * theta * Qjac_n(ivar,kvar)
                        ELM_n(mp,kl,ij)  = ELM_n(mp,kl,ij)  +  wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar)  = - tstep * theta * Qjac_kn(ivar,kvar)
                        ELM_kn(mp,kl,ij) = ELM_kn(mp,kl,ij) +  wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar)  = - tstep * theta * Qjac_pnn(ivar,kvar)
                        ELM_pnn(mp,kl,ij)= ELM_pnn(mp,kl,ij) +  wst * amat(ivar,kvar) * R * xjac
                      enddo
                    enddo
                  else
                    index_kl = n_tor_local*n_var*n_degrees*(k-1) + n_tor_local*n_var*(l-1) + in - n_tor_start +1
                    do ivar= 1,n_var
                      do kvar= 1,n_var
                        ij = index_ij + (ivar-1) * n_tor_local
                        kl = index_kl + (kvar-1) * n_tor_local

                        amat(ivar,kvar) = (1.d0+zeta)*Pjac(ivar,kvar) - tstep * theta * Qjac_p(ivar,kvar)
                        ELM(ij,kl)      = ELM(ij,kl) + wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar) = - tstep * theta * Qjac_k(ivar,kvar)
                        ELM(ij,kl)      = ELM(ij,kl) + wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar) = - tstep * theta * Qjac_n(ivar,kvar)
                        ELM(ij,kl)      = ELM(ij,kl) + wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar) = - tstep * theta * Qjac_kn(ivar,kvar)
                        ELM(ij,kl)      = ELM(ij,kl) + wst * amat(ivar,kvar) * R * xjac

                        amat(ivar,kvar) = - tstep * theta * Qjac_pnn(ivar,kvar)
                        ELM(ij,kl)      = ELM(ij,kl) + wst * amat(ivar,kvar) * R * xjac
                      enddo
                    enddo
                  endif

                enddo ! in loop (n_tor, or not...)

              enddo ! l loop n_degrees
            enddo ! k loop (n_vertex)

          enddo ! im loop (n_tor, or not...)

        enddo ! mp loop (n_plane)

      enddo ! ms loop
    enddo ! mt loop


    if (use_fft) then
      do i_v = 1, n_var
        do j_loc=1, n_vertex_max*n_var*n_degrees
          i_loc = n_var*n_degrees*(i-1) + n_var * (j-1) + i_v 
          in_fft =  ELM_p(1:n_plane,j_loc,i_v)
#ifdef USE_FFTW
          call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
          call my_fft(in_fft, out_fft, n_plane)
#endif
          do m=1,(n_tor+1)/2

            index_m = n_tor*(j_loc-1) + max(2*(m-1),1)

            do k=1,(n_tor+1)/2

              index_k = n_tor*(i_loc-1) + max(2*(k-1),1)

              l = (k-1) + (m-1)

              if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(l+1))
                ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(l+1))
                ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(l+1))
                ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(l+1))
              elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1))
                ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(abs(l)+1))
                ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(abs(l)+1))
                ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(abs(l)+1))
              endif

              l = (k-1) - (m-1)

              if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(l+1))
                ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(l+1))
                ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1))
                ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1))
              elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1))
                ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(abs(l)+1))
                ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1))
                ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(abs(l)+1))
              endif

            enddo

          enddo

          if (maxval(abs(ELM_n(1:n_plane,j_loc, i_v))) .ne. 0.d0) then

            in_fft =  ELM_n(1:n_plane,j_loc, i_v)
#ifdef USE_FFTW
            call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
            call my_fft(in_fft, out_fft, n_plane)
#endif

            do m=1,(n_tor+1)/2
              im = max(2*(m-1),1)
              index_m = n_tor*(j_loc-1) + max(2*(m-1),1)

              do k=1,(n_tor+1)/2

                index_k = n_tor*(i_loc-1) + max(2*(k-1),1)

                l = (k-1) + (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(l+1)) * float(mode(im))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(l+1)) * float(mode(im))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(l+1)) * float(mode(im))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(l+1)) * float(mode(im))
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(abs(l)+1)) * float(mode(im))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(abs(l)+1)) * float(mode(im))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(im))
                endif

                l = (k-1) - (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(l+1)) * float(mode(im))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - real(out_fft(l+1)) * float(mode(im))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(l+1)) * float(mode(im))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(l+1)) * float(mode(im))
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(abs(l)+1)) * float(mode(im))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - real(out_fft(abs(l)+1)) * float(mode(im))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(im))
                endif

              enddo

            enddo

          endif

          if (maxval(abs(ELM_k(1:n_plane,j_loc, i_v))) .ne. 0.d0) then

            in_fft =  ELM_k(1:n_plane,j_loc, i_v)

#ifdef USE_FFTW
            call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
            call my_fft(in_fft, out_fft, n_plane)
#endif

            do m=1,(n_tor+1)/2

              index_m = n_tor*(j_loc-1) + max(2*(m-1),1)

              do k=1,(n_tor+1)/2

                ik      = max(2*(k-1),1)
                index_k = n_tor*(i_loc-1) + max(2*(k-1),1)

                l = (k-1) + (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(l+1)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(l+1)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(l+1)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(l+1)) * float(mode(ik))
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(abs(l)+1)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(abs(l)+1)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(abs(l)+1)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(ik))
                endif

                l = (k-1) - (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(l+1)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(l+1)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - real(out_fft(l+1)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(l+1)) * float(mode(ik))
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(abs(l)+1)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(abs(l)+1)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - real(out_fft(abs(l)+1)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(ik))
                endif

              enddo

            enddo

          endif

          if (maxval(abs(ELM_kn(1:n_plane,j_loc, i_v))) .ne. 0.d0) then

            in_fft =  ELM_kn(1:n_plane,j_loc, i_v)

#ifdef USE_FFTW
            call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
            call my_fft(in_fft, out_fft, n_plane)
#endif

            do m=1,(n_tor+1)/2

              im      = max(2*(m-1),1)
              index_m = n_tor*(j_loc-1) + max(2*(m-1),1)

              do k=1,(n_tor+1)/2

                ik      = max(2*(k-1),1)
                index_k = n_tor*(i_loc-1) + max(2*(k-1),1)

                l = (k-1) + (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                endif

                l = (k-1) - (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                endif

              enddo

            enddo

          endif

          if (maxval(abs(ELM_pnn(1:n_plane,j_loc, i_v))) .ne. 0.d0) then

            in_fft =  ELM_pnn(1:n_plane,j_loc, i_v)

#ifdef USE_FFTW
            call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
            call my_fft(in_fft, out_fft, n_plane)
#endif

            do m=1,(n_tor+1)/2

              im      = max(2*(m-1),1)
              index_m = n_tor*(j_loc-1) + max(2*(m-1),1)

              do k=1,(n_tor+1)/2

                ik      = max(2*(k-1),1)
                index_k = n_tor*(i_loc-1) + max(2*(k-1),1)

                l = (k-1) + (m-1)
                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(l+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(l+1)) * float(mode(im)**2)
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1)) * float(mode(im)**2)
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(abs(l)+1)) * float(mode(im)**2)
                endif

                l = (k-1) - (m-1)

                if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(l+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(l+1)) * float(mode(im)**2)
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(l+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(l+1)) * float(mode(im)**2)
                elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                  ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(abs(l)+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                  ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                  ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(abs(l)+1)) * float(mode(im)**2)
                endif

              enddo

            enddo

          endif

        enddo

      enddo

    endif ! apply fft (or not)

  enddo ! j loop n_degrees
enddo ! i loop (n_vertex)

if (n_tor .le. n_tor_fft_thresh) return

ELM = 0.5d0 * ELM

do j=1, n_vertex_max*n_var*n_degrees

  in_fft = RHS_p(1:n_plane,j)
#ifdef USE_FFTW
  call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
  call my_fft(in_fft, out_fft, n_plane)
#endif
    
  index = n_tor*(j-1) + 1
  RHS(index) = real(out_fft(1))

  do k=2,(n_tor+1)/2
    index = n_tor*(j-1) + 2*(k-1)
    RHS(index)   =   real(out_fft(k))
    RHS(index+1) = - imag(out_fft(k))
  enddo

enddo

do j=1, n_vertex_max*n_var*n_degrees

  in_fft = RHS_k(1:n_plane,j)
#ifdef USE_FFTW
  call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
  call my_fft(in_fft, out_fft, n_plane)
#endif
  
  index = n_tor*(j-1) + 1
  ik    = 1
  RHS(index) = RHS(index) + imag(out_fft(1)) * float(mode(ik))

  do k=2,(n_tor+1)/2
    ik    = max(2*(k-1),1)
    index = n_tor*(j-1) + 2*(k-1)
    RHS(index)   = RHS(index)   + imag(out_fft(k)) * float(mode(ik))
    RHS(index+1) = RHS(index+1) + real(out_fft(k)) * float(mode(ik))
  enddo

enddo

return


CONTAINS


subroutine neutrals_modeling()
   ! --- Neutrals diffusion
   Dn0R = D_neutral_x
   Dn0Z = D_neutral_y
   Dn0p = D_neutral_p

   ! --- Electron temperature in eV
   Te_eV = Te0/(EL_CHG*MU_ZERO*central_density*1.d20)
   ! --- Normalisation of the ionization energy cost for Deuterium
   ksi_ion_norm = central_density * 1.d20 * ksi_ion

   ! --- Ionization rate for Deuterium
   ! --- (see Wiki for more info: http://jorek.eu/wiki/doku.php?id=model500_501_555#ionization_rate_for_deuterium)
   coef_ion_1  = sqrt(MU_ZERO*central_mass*ATOMIC_MASS_UNIT) * (central_density*1.d20)**(1.5d0) * 0.2917d-13
   coef_ion_2  = 0.232d0
   coef_ion_3  = EL_CHG*MU_ZERO*central_density*1.d20 * 27.2d0
   S_ion_puiss = 3.9d-1
   if (Te_eV .gt. 0.1) then
     Sion_T   = coef_ion_1*((coef_ion_3/Te0)**S_ion_puiss)*1/(coef_ion_2+coef_ion_3/Te0)*exp(-coef_ion_3/Te0)
     dSion_dT = Sion_T * ( -S_ion_puiss/Te0 + coef_ion_3/(Te0*(coef_ion_2*Te0+coef_ion_3)) + coef_ion_3*Te0**(-2.d0) )
   else
     Sion_T   = 0.
     dSion_dT = 0. 
   endif

   ! --- Radiative Power for neutral Deuterium
   T_rad = Te0_corr/(EL_CHG*MU_ZERO*central_density*1.d20)

   ! --- Formulae for radiative power is in SI units and for T = Te + Ti
   if (Te_eV .gt. 0.1) then
     coef_rad_1 = 2.d0/(3.d0)*MU_ZERO**1.5d0*(central_mass*ATOMIC_MASS_UNIT)**0.5d0*(central_density*1.d20)**2.5d0
     LradDcont_T = coef_rad_1*5.37d-37*(1.d1)**(-1.5d0)*(1.d0)**2*sqrt(T_rad) ! Only Bremsstrahlung contribution
     dLradDcont_dT = coef_rad_1*5.37d-37*(1.d1)**(-1.5d0)*(1.d0)**2*(8*EL_CHG*MU_ZERO*central_density*1.d20*sqrt(T_rad))**(-1.d0) * dTe0_corr_dT
     LradDrays_T = coef_rad_1*(1.d1)**(-29.44d0*exp(-(log10(T_rad)-4.4283d0)**2.d0/(2.d0*(2.8428d0)**2.d0)) &
                                      -60.947d0*exp(-(log10(T_rad)+2.0835d0)**2.d0/(2.d0*(0.9048d0)**2.d0)) &
                                      -24.067d0*exp(-(log10(T_rad)+0.7363d0)**2.d0/(2.d0*(2.1700d0)**2.d0)))
     dLradDrays_dT = -coef_rad_1*(-29.440d0*(2.8428d0)**(-2.d0)*(log10(T_rad)-4.4283d0)/Te0_corr*exp(-(log10(T_rad)-4.4283d0)**2.d0/(2.d0*(2.8428d0)**2.d0)) &
                                  -60.947d0*(0.9048d0)**(-2.d0)*(log10(T_rad)+2.0835d0)/Te0_corr*exp(-(log10(T_rad)+2.0835d0)**2.d0/(2.d0*(0.9048d0)**2.d0)) &
                                  -24.067d0*(2.1700d0)**(-2.d0)*(log10(T_rad)+0.7363d0)/Te0_corr*exp(-(log10(T_rad)+0.7363d0)**2.d0/(2.d0*(2.1700d0)**2.d0)))&
                                  *(1.d1)**(-29.440d0*exp(-(log10(T_rad)-4.4283d0)**2.d0/(2.d0*(2.8428d0)**2.d0)) &
                                  -60.947d0*exp(-(log10(T_rad)+2.0835d0)**2.d0/(2.d0*(0.9048d0)**2.d0)) &
                                  -24.067d0*exp(-(log10(T_rad)+0.7363d0)**2.d0/(2.d0*(2.1700d0)**2.d0))) * dTe0_corr_dT
   else
     LradDcont_T = 0.d0
     dLradDcont_dT = 0.d0
     LradDrays_T = 0.d0
     dLradDrays_dT = 0.d0
   endif

   ! --- Recombination rate for ionized Deuterium
   ! (see Wiki for more info: http://jorek.eu/wiki/doku.php?id=model500_501_555#recombination_rate_for_deuterium)
   if (Te_ev .gt. 0.1) then      
     coef_rec_1 = (MU_ZERO*central_mass*ATOMIC_MASS_UNIT)**(0.5d0)*(central_density*1.d20)**(1.5d0)
     Srec_T    =            coef_rec_1 * 0.7d-19 * (13.6d0*(2.d0*EL_CHG*MU_ZERO*central_density*1.d20))**(0.5d0) * (Te0_corr)**(-0.5d0)      
     dSrec_dT  = - 0.25d0 * coef_rec_1 * 0.7d-19 * (13.6d0*(2.d0*EL_CHG*MU_ZERO*central_density*1.d20))**(0.5d0) * (Te0_corr)**(-1.5d0) * dTe0_corr_dT
   else
     Srec_T   = 0.d0
     dSrec_dT = 0.d0
   endif

   ! --- Radiation from background impurity
   Arad_bg = 2.4d-31
   Brad_bg = 20.
   Crad_bg = 0.8
   frad_bg     = (2./3.)*(1./(central_mass*ATOMIC_MASS_UNIT))*((MU_ZERO*central_mass*ATOMIC_MASS_UNIT*central_density*1.d20)**(1.5d0))                &
                 *nimp_bg(1)*Arad_bg*exp(-((log(T_rad)-log(Brad_bg))**2.)/Crad_bg**2.)
   dfrad_bg_dT = -(1./3.)*((MU_ZERO*central_mass*ATOMIC_MASS_UNIT*central_density*1.d20)**(0.5d0))*(1./EL_CHG)                                   &
                 *2.*(nimp_bg(1)*Arad_bg/Crad_bg**2.)*(log(T_rad)-log(Brad_bg))*(1./T_rad)*exp(-((log(T_rad)-log(Brad_bg))**2.)/Crad_bg**2.)

   ! --- Pellet source
   phi       = 2.d0*PI*float(mp-1)/float(n_plane) / float(n_period)
   delta_phi = 2.d0*PI/float(n_plane) / float(n_period)
   source_pellet = 0.d0
   source_volume = 0.d0
   if (use_pellet) then
     call pellet_source2(pellet_amplitude,pellet_R,pellet_Z,pellet_psi,pellet_phi, &
                         pellet_radius, pellet_delta_psi, pellet_sig, pellet_length, pellet_ellipse, pellet_theta, &
                         R,Z, psi_axisym(ms,mt), phi, rho0_corr, Te0_corr, &
                         central_density, pellet_particles, pellet_density, total_pellet_volume, &
                         source_pellet, source_volume)
   endif

   ! --- Source of neutrals, e.g. from MGI/SPI
   source_neutral       = 0.d0; source_neutral_arr       = 0.d0
   source_neutral_drift = 0.d0; source_neutral_drift_arr = 0.d0

   call total_neutral_source(x_g(ms,mt),y_g(ms,mt),phi,A30,source_neutral_arr,source_neutral_drift_arr)

   do i_inj = 1,n_inj
     source_neutral       = source_neutral + source_neutral_arr(i_inj)
     source_neutral_drift = source_neutral_drift +source_neutral_drift_arr(i_inj)
   end do

   ! To detect NaNs
   if (source_neutral /= source_neutral .or. source_neutral_drift /= source_neutral_drift) then
     write(*,*) 'ERROR in mod_elt_matrix_fft: source_neutral = ',source_neutral
     write(*,*) 'ERROR in mod_elt_matrix_fft: source_neutral_drift = ',source_neutral_drift
     stop
   end if

   source_neutral       = max(0.,source_neutral)       + source_pellet
   source_neutral_drift = max(0.,source_neutral_drift) + source_pellet

   !------------------------------------------------------------------------------------------
   ! ---Calculate energy teleported in JOREK unit (sink at R and source at R + drift_distance)
   !------------------------------------------------------------------------------------------
   ! Input energy_teleported is in eV
   power_dens_teleport_ju = 0.d0; power_dens_teleport_ju_arr = 0.d0
   do i_inj = 1,n_inj
     if (with_neutrals .and. energy_teleported(i_inj) /= 0.d0) then
       power_dens_teleport_ju_arr(i_inj) = (-source_neutral_arr(i_inj) + source_neutral_drift_arr(i_inj))  * energy_teleported(i_inj) * &
                                           EL_CHG * (GAMMA-1) * MU_ZERO * 1.d20 * central_density
       power_dens_teleport_ju = power_dens_teleport_ju + power_dens_teleport_ju_arr(i_inj)
     end if
   end do

end subroutine neutrals_modeling

subroutine impurities_modeling()

  if (with_impurities) then
    if (allocated(P_imp)) deallocate(P_imp)
    if (allocated(dP_imp_dT)) deallocate(dP_imp_dT)

    allocate(P_imp(0:imp_adas(1)%n_Z))
    allocate(dP_imp_dT(0:imp_adas(1)%n_Z))
  endif

  call construct_imp_charge_states()
  
  call total_imp_source(x_g(ms,mt),y_g(ms,mt),phi,A30,source_bg_arr,source_imp_arr,m_i_over_m_imp,index_main_imp)
  do i_inj = 1,n_inj
    source_imp = source_imp + source_imp_arr(i_inj)
    source_bg  = source_bg  + source_bg_arr(i_inj)
  end do
  ! This is to detect N/A
  if (source_imp /= source_imp .or. source_bg /= source_bg) then
    write(*,*) "WARNING: source_imp = ", source_imp
    write(*,*) "WARNING: source_bg = ", source_bg
    stop
  end if
  source_imp = max(source_imp,0.d0)
  source_bg  = max(source_bg,0.d0)
 
  if ( with_TiTe ) then

    pif0     = rhoimp0 * alpha_i * Ti0
    pif0_R   = rhoimp0_R * alpha_i * Ti0 + rhoimp0 * alpha_i * Ti0_R
    pif0_Z   = rhoimp0_Z * alpha_i * Ti0 + rhoimp0 * alpha_i * Ti0_Z
    pif0_p   = rhoimp0_p * alpha_i * Ti0 + rhoimp0 * alpha_i * Ti0_p
    pif0_corr = rhoimp0_corr * alpha_i * Ti0_corr

    pef0     = rhoimp0 * alpha_e * Te0
    pef0_R   = rhoimp0_R * alpha_e * Te0 + rhoimp0 * alpha_e * Te0_R + rhoimp0 * dalpha_e_dT * Te0 * Te0_R
    pef0_Z   = rhoimp0_Z * alpha_e * Te0 + rhoimp0 * alpha_e * Te0_Z + rhoimp0 * dalpha_e_dT * Te0 * Te0_Z
    pef0_p   = rhoimp0_p * alpha_e * Te0 + rhoimp0 * alpha_e * Te0_p + rhoimp0 * dalpha_e_dT * Te0 * Te0_p
    pef0_corr = rhoimp0_corr * alpha_e * Te0_corr

    pf0      = pif0      +   pef0
    pf0_R    = pif0_R    +   pef0_R
    pf0_Z    = pif0_Z    +   pef0_Z
    pf0_p    = pif0_p    +   pef0_p
    pf0_corr = pif0_corr +   pef0_corr

  else ! with_TiTe

    pif0      = 0.d0
    pif0_R    = 0.d0
    pif0_Z    = 0.d0
    pif0_p    = 0.d0
    pif0_corr = 0.d0

    pef0      = 0.d0
    pef0_R    = 0.d0
    pef0_Z    = 0.d0
    pef0_p    = 0.d0
    pef0_corr = 0.d0

    pf0     = rhoimp0 * alpha_imp * T0
    pf0_R   = rhoimp0_R * alpha_imp * T0 + rhoimp0 * alpha_imp * T0_R + rhoimp0 * dalpha_imp_dT * T0 * T0_R
    pf0_Z   = rhoimp0_Z * alpha_imp * T0 + rhoimp0 * alpha_imp * T0_Z + rhoimp0 * dalpha_imp_dT * T0 * T0_Z
    pf0_p   = rhoimp0_p * alpha_imp * T0 + rhoimp0 * alpha_imp * T0_p + rhoimp0 * dalpha_imp_dT * T0 * T0_p
    pf0_corr = rhoimp0_corr * alpha_imp * T0_corr

  endif
            
  call construct_radiation_parameters()
end subroutine impurities_modeling

! Subroutine which constructs impurity charge state related quantities
! such as Z_eff
subroutine construct_imp_charge_states()

  implicit none

  select case ( trim(imp_type(index_main_imp)) )
  case('D2')
     m_i_over_m_imp = central_mass/2.
     m_imp          = 2.
  case('Ar')
     m_i_over_m_imp = central_mass/40.
     m_imp          = 40.
  case('Ne')
     m_i_over_m_imp = central_mass/20.
     m_imp          = 20.
  case default
     write(*,*) '!! Gas type "', trim(imp_type(index_main_imp)), '" unknown (in inj_source.f90) !!'
     write(*,*) '=> We assume the gas is D2.'
     m_i_over_m_imp = central_mass/2.
     m_imp          = 2.
  end select

  Te_corr_eV     = Te0_corr/(EL_CHG*MU_ZERO*central_density*1.d20)
  dTe_corr_eV_dT = dTe0_corr_dT/(EL_CHG*MU_ZERO*central_density*1.d20)
  Te_eV          = Te0/(EL_CHG*MU_ZERO*central_density*1.d20)

  ! We estimate coefficients assuming a density of 10^20/m^3.
  ! Later maybe we should implement an iterative method.

  if (allocated(imp_adas(1)%ionisation_energy)) then

     call imp_cor(1)%interp_linear(density=20.,temperature=log10(Te_corr_eV*EL_CHG/K_BOLTZ), &
          p_out=P_imp,p_Te_out=dP_imp_dT,z_avg=Z_imp,z_avg_Te=dZ_imp_dT,                     &
          z_avg_TeTe=d2Z_imp_dT2)

     ! Calculate the ionization potential energy and its derivative wrt. temperature
     E_ion     = 0.
     dE_ion_dT = 0.
     E_ion_bg  = 13.6 ! We neglect the small difference between hydrogen and deuterium

     do ion_i=1, imp_adas(1)%n_Z
        do ion_k=1, ion_i
           E_ion     = E_ion + P_imp(ion_i)*imp_adas(1)%ionisation_energy(ion_k)
           dE_ion_dT = dE_ion_dT + dP_imp_dT(ion_i)*imp_adas(1)%ionisation_energy(ion_k)
        end do
     end do

     ! Convert from eV to JOREK unit
     E_ion     = E_ion * EL_CHG*MU_ZERO*central_density*1.d20*m_i_over_m_imp
     dE_ion_dT = dE_ion_dT * EL_CHG*MU_ZERO*central_density*1.d20*m_i_over_m_imp
     dE_ion_dT = dE_ion_dT * dTe_corr_eV_dT * EL_CHG / K_BOLTZ ! Convert gradient from /K to /JOREK unit
     E_ion_bg  = E_ion_bg * EL_CHG*MU_ZERO*central_density*1.d20

  else

     call imp_cor(1)%interp_linear(density=20.,temperature=log10(Te_corr_eV*EL_CHG/K_BOLTZ), &
          p_out=P_imp,p_Te_out=dP_imp_dT,                                                    &
          z_avg=Z_imp,z_avg_Te=dZ_imp_dT,z_avg_TeTe=d2Z_imp_dT2)

     E_ion     = 0.
     dE_ion_dT = 0.
     E_ion_bg  = 0.
  end if

  dZ_imp_dT = dZ_imp_dT * dTe_corr_eV_dT * EL_CHG / K_BOLTZ ! Convert gradient from /K to /JOREK unit

  if (Te_corr_eV < 0.1) then
     Z_imp       = 0.
     dZ_imp_dT   = 0.
     d2Z_imp_dT2 = 0.
  endif

  if (Z_imp /= Z_imp .or. dZ_imp_dT /= dZ_imp_dT) then
     write(*,*) "WARNING!!! Z_imp:", Z_imp, dZ_imp_dT
     write(*,*) "Te_corr_eV =", Te_corr_eV
     stop
  end if

  if (dZ_imp_dT < 0) then
     write(*,*) "WARNING, ERROR with dZ_imp_dT = ", dZ_imp_dT
     write(*,*) "Z_imp, T_e", Z_imp, Te_corr_eV, Te0
     stop
  end if

  alpha_i       = m_i_over_m_imp - 1.
  dalpha_i_dT   = 0.
  d2alpha_i_dT2 = 0.

  alpha_e       = m_i_over_m_imp*Z_imp - 1.
  dalpha_e_dT   = m_i_over_m_imp*dZ_imp_dT
  d2alpha_e_dT2 = m_i_over_m_imp*d2Z_imp_dT2
  alpha_e_bis   = alpha_e + dalpha_e_dT*Te0
  alpha_e_tri   = 2. * dalpha_e_dT + d2alpha_e_dT2 * Te0

  alpha_imp       = 0.5*m_i_over_m_imp*(Z_imp+1.) - 1.
  dalpha_imp_dT   = 0.5*m_i_over_m_imp*dZ_imp_dT
  d2alpha_imp_dT2 = 0.5*m_i_over_m_imp*d2Z_imp_dT2
  alpha_imp_bis   = alpha_imp + dalpha_imp_dT*T0
  alpha_imp_tri   = 2. * dalpha_imp_dT + d2alpha_imp_dT2 * T0

  if(with_TiTe)then
    ne_JOREK    = rho0_corr + alpha_e * rhoimp0_corr                             ! Electron density in JOREK unit
  else
    ne_JOREK    = rho0_corr + alpha_imp * rhoimp0_corr
  endif
  !ne_JOREK    = corr_neg_dens(ne_JOREK,(/1.d-1,1.d-1/),1.d-3)

  Z_eff           = 0. ! Effective charge including all ion species
  dZ_eff_dT       = 0.
  dZ_eff_drho0    = 0.
  dZ_eff_drhoimp0 = 0.

  Z_eff_imp      = 0. ! Effective charge including impurities only
  dZ_eff_imp_dT  = 0.

  Z_eff = rho0_corr - rhoimp0_corr ! Contribution from main ions
  ! Contribution from each impurity charge state
  do ion_i=1, imp_adas(1)%n_Z
     Z_eff         = Z_eff + m_i_over_m_imp * rhoimp0_corr * P_imp(ion_i) * real(ion_i,8)**2
     Z_eff_imp     = Z_eff_imp + P_imp(ion_i) * real(ion_i,8)**2
     dZ_eff_imp_dT = dZ_eff_imp_dT + dP_imp_dT(ion_i) * real(ion_i,8)**2
  end do
  Z_eff = Z_eff / ne_JOREK
  dZ_eff_imp_dT = dZ_eff_imp_dT * dTe_corr_eV_dT * EL_CHG / K_BOLTZ ! Convert gradient from /K to /JOREK unit

  if ((Z_eff_imp < 0.d0) .or. (Z_eff_imp > imp_adas(1)%n_Z**2)) then
    Z_eff_imp = min(max(Z_eff_imp,0.d0),real(imp_adas(1)%n_Z)**2)
    dZ_eff_imp_dT = 0.d0
  endif

  ! Z_eff gradients wrt. T, rho0 and rhoimp0
  if ( (Z_eff >= 1.d0) .and. (Z_eff <= imp_adas(1)%n_Z) ) then
     do ion_i=1, imp_adas(1)%n_Z
        dZ_eff_dT  = dZ_eff_dT + m_i_over_m_imp * rhoimp0_corr * dP_imp_dT(ion_i) * real(ion_i,8)**2
     end do
     dZ_eff_dT = dZ_eff_dT / ne_JOREK
     dZ_eff_dT = dZ_eff_dT * dTe_corr_eV_dT * EL_CHG / K_BOLTZ ! Convert gradient from /K to /JOREK unit
     dZ_eff_dT = dZ_eff_dT - Z_eff * dalpha_e_dT * rhoimp0_corr / ne_JOREK

     dZ_eff_drho0 = (1.-Z_eff)/ne_JOREK

     dZ_eff_drhoimp0 = -1. ! Contribution from main ions
     do ion_i=1, imp_adas(1)%n_Z
        dZ_eff_drhoimp0 = dZ_eff_drhoimp0 + m_i_over_m_imp * P_imp(ion_i) * real(ion_i,8)**2
     end do
     dZ_eff_drhoimp0 = dZ_eff_drhoimp0 / ne_JOREK
     dZ_eff_drhoimp0 = dZ_eff_drhoimp0 - Z_eff * alpha_e / ne_JOREK
  else
     if (Z_eff < 1.) Z_eff = 1.
     if (Z_eff > imp_adas(1)%n_Z)  Z_eff = imp_adas(1)%n_Z
     dZ_eff_dT     = 0.d0
     dZ_eff_drho0    = 0.d0
     dZ_eff_drhoimp0 = 0.d0
  end if

end subroutine construct_imp_charge_states

subroutine construct_radiation_parameters()
  ne_SI       = (rho0_corr + alpha_e * rhoimp0_corr) * 1.d20 * central_density 
  Te_eV       = Te0/(EL_CHG*MU_ZERO*central_density*1.d20)
  Te_corr_eV  = Te0_corr/(EL_CHG*MU_ZERO*central_density*1.d20)

  ! --- Radiation from background impurity
  if (use_imp_adas) then  ! use open adas by default
    frad_bg     = 0. 
    dfrad_bg_dT = 0.

    do i_imp =1, n_adas
      if (i_imp == index_main_imp) cycle
      r_imp_bg = nimp_bg(i_imp)/(1.d20 * central_density) ! Background impurity density in JOREK units     
      if (ne_SI > ne_SI_min .and. Te_eV > Te_eV_min .and. r_imp_bg > 0) then
        Lrad_imp_bg = 0.0
        dLrad_imp_bg_dT = 0.0
        call radiation_function_linear(imp_adas(i_imp),imp_cor(i_imp),log10(ne_SI),                         & 
                                       log10(Te_corr_eV*EL_CHG/K_BOLTZ),.true.,Lrad_imp_bg,dLrad_imp_bg_dT)
        dLrad_imp_bg_dT = dLrad_imp_bg_dT * dT0_corr_dT            
      else     
        Lrad_imp_bg     = 0.
        dLrad_imp_bg_dT = 0.
      end if

      if (dLrad_imp_bg_dT/=dLrad_imp_bg_dT) then
        write(*,*) "WARNING: dLrad_imp_bg_dT ", dLrad_imp_bg_dT
        stop
      end if

      frad_bg     = frad_bg + r_imp_bg * Lrad_imp_bg
      dfrad_bg_dT = dfrad_bg_dT + r_imp_bg * dLrad_imp_bg_dT 

    end do

  else

    if ( trim(imp_type(1)) == 'Ar') then ! Hard-coded fitting exists for argon
      Arad_bg = 2.4d-31
      Brad_bg = 20.
      Crad_bg = 0.8
    
      frad_bg     = (2./3.)*(1./(central_mass*ATOMIC_MASS_UNIT))*((MU_ZERO*central_mass*ATOMIC_MASS_UNIT*central_density*1.d20)**(1.5d0))            &
                    *nimp_bg(1)*Arad_bg*exp(-((log(Te_corr_eV)-log(Brad_bg))**2.)/Crad_bg**2.)
    
      dfrad_bg_dT = -(1./3.)*((MU_ZERO*central_mass*ATOMIC_MASS_UNIT*central_density*1.d20)**(0.5d0))*(1./EL_CHG)                               &
                    *2.*(nimp_bg(1)*Arad_bg/Crad_bg**2.)*(log(Te_corr_eV)-log(Brad_bg))*(1./Te_corr_eV)*exp(-((log(Te_corr_eV)-log(Brad_bg))**2.)/Crad_bg**2.)
    else
      write(*,*) "WARNING: hard-coded fitting doesn't exist for  ", trim(imp_type(1)), ", use open adas instead!"
      stop
    end if 
  end if
  
  ! --- Radiative function for the main impurity, using interpolation
  Lrad     = 0.
  dLrad_dT = 0.

  if (ne_SI > ne_SI_min .and. Te_eV > Te_eV_min .and. rhoimp0 > 0.d0) then
    call radiation_function_linear(imp_adas(index_main_imp),imp_cor(index_main_imp),log10(ne_SI), &
                                   log10(Te_corr_eV*EL_CHG/K_BOLTZ),.true.,Lrad,dLrad_dT)
    Lrad     = Lrad * m_i_over_m_imp
    dLrad_dT = dLrad_dT * m_i_over_m_imp * dTe0_corr_dT
  end if

  if (Lrad/=Lrad .or. dLrad_dT/=dLrad_dT .or. E_ion/=E_ion .or. dE_ion_dT/=dE_ion_dT) then
    write(*,*) "WARNING: Lrad, dLrad_dT, E_ion/=E_ion, dE_ion_dT/=dE_ion_dT = ", &
                         Lrad, dLrad_dT, E_ion, dE_ion_dT
    stop
  end if
end subroutine construct_radiation_parameters

! subroutine that calculates shock-capturing stabilization related terms
subroutine calculate_sc_quantities()

  d_p = 0.d0      
  ! approximate residuals
  R_rho    = rho0 * divU + UgradRho
  R_Ti     = 0.d0
  R_Te     = 0.d0
  R_T      = 0.d0
  R_rhon   = 0.d0
  R_rhoimp = 0.d0
  
  ! total pressure including neutrals and impurities
  if ( with_TiTe ) then
    Ptot     = Pi0   + Pe0
    Ptot_corr= rho0_corr * (Ti0_corr + Te0_corr)
    Ptot_p   = Pi0_p + Pe0_p
    Ptot_R   = Pi0_R + Pe0_R
    Ptot_Z   = Pi0_Z + Pe0_Z

    rhoi_eff = rho0_corr 
    rhoe_eff = rho0_corr
    R_Ti = UgradTi + (gamma-1.d0) * pi0 / rhoi_eff * divU
    R_Te = UgradTe + (gamma-1.d0) * pe0 / rhoe_eff * divU

    d_p  = (Ti0 + Te0) * R_rho + rhoi_eff * R_Ti + rhoe_eff * R_Te
 
    if(with_neutrals)then
      Ptot     = Ptot    + rhon0 * Ti0 
      Ptot_corr= Ptot_corr + rhon0_corr * Ti0_corr 
      Ptot_p   = Ptot_p  + rhon0 * Ti0_p + rhon0_p * Ti0
      Ptot_R   = Ptot_R  + rhon0 * Ti0_R + rhon0_R * Ti0
      Ptot_Z   = Ptot_Z  + rhon0 * Ti0_Z + rhon0_Z * Ti0

      rhoi_eff = rho0_corr
      rhoe_eff = rho0_corr
      R_Ti = UgradTi + (gamma-1.d0) * pi0 / rhoi_eff * divU
      R_Te = UgradTe + (gamma-1.d0) * pe0 / rhoe_eff * divU
      R_rhon   = 0.d0

      d_p   = (Ti0 + Te0) * R_rho + (rho0 + rhon0) * R_Ti + rho0 * R_Te + Ti0 * R_rhon
    endif

    if(with_impurities)then
      Ptot     = Ptot + pif0 + pef0 + (gamma-1.d0) * rhoimp0 * E_ion
      Ptot_corr= Ptot_corr + pif0_corr + pef0_corr + (gamma-1.d0) * rhoimp0_corr * E_ion
      Ptot_p   = Ptot_p + pif0_p + pef0_p + (gamma-1.d0)*(rhoimp0 * dE_ion_dT * Te0_p + rhoimp0_p * E_ion)
      Ptot_R   = Ptot_R + pif0_R + pef0_R + (gamma-1.d0)*(rhoimp0 * dE_ion_dT * Te0_R + rhoimp0_R * E_ion)
      Ptot_Z   = Ptot_Z + pif0_Z + pef0_Z + (gamma-1.d0)*(rhoimp0 * dE_ion_dT * Te0_Z + rhoimp0_Z * E_ion)

      rhoi_eff = rho0_corr + alpha_i*rhoimp0 + rhoimp0*Ti0*dalpha_i_dT
      rhoe_eff = rho0_corr + alpha_e*rhoimp0 + rhoimp0*Te0*dalpha_e_dT + (gamma-1.d0)*rhoimp0*dE_ion_dT
      R_Ti = UgradTi + (gamma-1.d0) * (pi0 + alpha_i*rhoimp0*Ti0) / rhoi_eff * divU
      R_Te = UgradTe + (gamma-1.d0) * (pe0 + alpha_e*rhoimp0*Te0) / rhoe_eff * divU
      R_rhoimp = rhoimp0 * divU + UgradRhoimp

      d_p   = (Ti0 + Te0) * R_rho + rhoi_eff * R_Ti + rhoe_eff * R_Te + (alpha_i*Ti0 + alpha_e*Te0 + (gamma-1.d0)*E_ion) * R_rhoimp
    endif

  else ! with_TiTe

    Ptot     = P0
    Ptot_corr= rho0_corr * T0_corr
    Ptot_p   = P0_p
    Ptot_R   = P0_R
    Ptot_Z   = P0_Z

    rho_eff  = rho0_corr
    R_T      = UgradT + (gamma-1.d0) * p0 / rho_eff * divU    

    d_p      = T0 * R_rho + rho_eff * R_T 

    if(with_neutrals)then
      Ptot     = Ptot + 0.5d0 * rhon0 * T0
      Ptot_corr= Ptot_corr + 0.5d0 * rhon0_corr * T0_corr 
      Ptot_p   = Ptot_p + 0.5d0 * (rhon0 * T0_p + rhon0_p * T0) 
      Ptot_R   = Ptot_R + 0.5d0 * (rhon0 * T0_R + rhon0_R * T0) 
      Ptot_Z   = Ptot_Z + 0.5d0 * (rhon0 * T0_Z + rhon0_Z * T0) 

      rho_eff  = rho0_corr 
      R_T      = UgradT + (gamma-1.d0) * p0 / rho_eff * divU
      R_rhon   = 0.d0

      d_p      = T0 * R_rho + (rho0+0.5d0*rhon0) * R_T + 0.5d0 * T0 * R_rhon
    endif

    if(with_impurities)then
      Ptot     = Ptot + pf0 + (gamma-1.d0) * rhoimp0 * E_ion
      Ptot_corr= Ptot_corr + pf0_corr + (gamma-1.d0) * rhoimp0_corr * E_ion
      Ptot_p   = Ptot_p + pf0_p + (gamma-1.d0)*(rhoimp0 * dE_ion_dT * T0_p + rhoimp0_p * E_ion)
      Ptot_R   = Ptot_R + pf0_R + (gamma-1.d0)*(rhoimp0 * dE_ion_dT * T0_R + rhoimp0_R * E_ion)
      Ptot_Z   = Ptot_Z + pf0_Z + (gamma-1.d0)*(rhoimp0 * dE_ion_dT * T0_Z + rhoimp0_Z * E_ion)

      rho_eff  = rho0_corr + alpha_imp*rhoimp0 + rhoimp0*dalpha_imp_dT*T0 + (gamma-1.d0)*rhoimp0*dE_ion_dT
      R_T      = UgradT + (gamma-1.d0) * (p0 + alpha_imp*rhoimp0*T0) / rho_eff * divU
      R_rhoimp = rhoimp0_corr * divU + UgradRhoimp

      d_p      = T0 * R_rho + rho_eff * R_T + (alpha_imp*T0 + (gamma-1.0d0)*E_ion) * R_rhoimp
    endif

  endif
  
  ! Shock-detector term based on the total pressure gradient
  f_p = dsqrt( Ptot_R*Ptot_R + Ptot_Z*Ptot_Z + Ptot_p*Ptot_p/ (R*R) ) / Ptot_corr * h_e
  ! Estimation of the numerical stabilization coefficient
  tau_sc = h_e * h_e * abs(d_p) / Ptot_corr * f_p
  
  ! Use of source terms to increase the stabilization coefficients
  if(add_sources_in_sc)then
    src_rho    = (particle_source(ms,mt) + source_pellet)
    src_rhon   = 0.d0
    src_rhoimp = 0.d0
    if(with_neutrals)then
      src_rho    = src_rho + rho0_corr * rhon0_corr * Sion_T         &
                           - rho0_corr * rho0_corr  * Srec_T
      src_rhon   = - rho0_corr * rhon0_corr * Sion_T      &
                   + rho0_corr * rho0_corr  * Srec_T      &
                   + source_neutral_drift
      src_rhoimp = 0.d0
    endif
    if(with_impurities)then 
      src_rho    = src_rho + source_bg + source_imp
      src_rhon   = 0.d0
      src_rhoimp = source_imp
    endif
    if ( with_TiTe ) then ! (with_TiTe)
      src_pi  = heat_source_i(ms,mt)
      src_pe  = heat_source_e(ms,mt)
      s_p = (Ti0 + Te0) * src_rho + src_pi + src_pe
      if(with_neutrals)then
        src_pi  = src_pi + (gamma-1.d0) * 0.5d0 * vv2 * source_neutral
        src_pe  = src_pe +                                        &
                -  ksi_ion_norm * rho0_corr * rhon0_corr * Sion_T       &
                -  rho0_corr * rhon0_corr * LradDrays_T           &
                -  rho0_corr * rho0_corr  * LradDcont_T
        s_p     = (Ti0 + Te0) * src_rho + src_pi + src_pe + Ti0 * src_rhon
      endif
      if(with_impurities)then
        src_pi  = src_pi + (gamma-1.d0) * 0.5d0 * vv2 * (source_bg + source_imp)
        src_pe  = src_pe                                          &
                - (rho0 + alpha_e*rhoimp0) * frad_bg              &
                - (rho0 + alpha_e*rhoimp0) * rhoimp0 * Lrad
        s_p     = (Ti0 + Te0) * src_rho + src_pi + src_pe + ( alpha_i*Ti0 + alpha_e*Te0 + (gamma-1.d0)*E_ion ) * src_rhoimp
      endif

    else ! with_TiTe

      src_p   =  heat_source(ms,mt)
      s_p     = T0 * src_rho + src_p
      if(with_neutrals)then
        src_p =  src_p                                          &
              +  (gamma-1.d0) * 0.5d0 * vv2 * source_neutral    &
              -  ksi_ion_norm * rho0_corr * rhon0_corr * Sion_T       &
              -  rho0_corr * rhon0_corr * LradDrays_T           &
              -  rho0_corr * rho0_corr  * LradDcont_T
        s_p   = T0 * src_rho + src_p + 0.5d0 * T0 * src_rhon
      endif
      if(with_impurities)then
        src_p =  src_p +  (gamma-1.d0) * 0.5d0 * vv2 * (source_bg + source_imp)    &
                       -  (rho0 + alpha_imp*rhoimp0) * frad_bg                     &
                       -  (rho0 + alpha_imp*rhoimp0) * rhoimp0 * Lrad
        s_p   = T0 * src_rho + src_p + (alpha_imp*T0 + (gamma-1.0d0)*E_ion) * src_rhoimp
      endif

    endif
  
    tau_sc = h_e * h_e * (abs(d_p) + abs(s_p)) / Ptot_corr * f_p
  endif
  
  ! Updates in the physical diffusivities to locally add numerical
  ! stabilization.
  visco_T = visco_T + visco_sc_num  * tau_sc
  D_prof  = D_prof  + D_perp_sc_num * tau_sc
  D_prof_imp  = D_prof_imp  + D_perp_imp_sc_num * tau_sc
  if ( with_TiTe ) then
    ZKi_prof  = ZKi_prof  + ZK_i_perp_sc_num * tau_sc
    ZKi_par_T = ZKi_par_T + ZK_i_par_sc_num  * tau_sc
    ZKe_prof  = ZKe_prof  + ZK_e_perp_sc_num * tau_sc
    ZKe_par_T = ZKe_par_T + ZK_e_par_sc_num  * tau_sc
  else
    ZK_prof  = ZK_prof   + ZK_perp_sc_num * tau_sc
    ZK_par_T = ZK_par_T  + ZK_par_sc_num  * tau_sc
  endif
  Dn0R = Dn0R + Dn_pol_sc_num * tau_sc
  Dn0Z = Dn0Z + Dn_pol_sc_num * tau_sc
  Dn0p = Dn0p + Dn_p_sc_num   * tau_sc
end subroutine calculate_sc_quantities

! subroutines to calculates VMS stabilization terms
subroutine add_vms_to_rhs()

vms_AR__p = 0.d0 ; vms_AR__k = 0.d0
vms_AZ__p = 0.d0 ; vms_AZ__k = 0.d0
vms_A3__p = 0.d0 ; vms_A3__k = 0.d0
vms_UR__p = 0.d0 ; vms_UR__k = 0.d0
vms_UZ__p = 0.d0 ; vms_UZ__k = 0.d0
vms_Up__p = 0.d0 ; vms_UP__k = 0.d0
vms_rho__p= 0.d0 ; vms_rho__k= 0.d0
vms_T__p  = 0.d0      ; vms_T__k  = 0.d0
vms_Ti__p  = 0.d0      ; vms_Ti__k  = 0.d0
vms_Te__p  = 0.d0      ; vms_Te__k  = 0.d0
vms_rhon__p  = 0.d0   ; vms_rhon__k  = 0.d0
vms_rhoimp__p  = 0.d0 ; vms_rhoimp__k  = 0.d0
 
res = 0.d0

  ! viscosity terms in strong form
  vsR = UR0 / R + UR0_RR + UR0_ZZ + UR0_pp / R**2 - 2.d0 * Up0_p / R - UR0 / R**2
  vsZ = UZ0 / R + UZ0_RR + UZ0_ZZ + UZ0_pp / R**2 
  vsp = Up0 / R + Up0_RR + Up0_ZZ + Up0_pp / R**2 + 2.d0 * UR0_p / R - Up0 / R**2

  ! residual in A
  res(var_AR) = -     (UZ0 * Bp0 - Up0 * BZ0) - tauIC_ARAZ * tau_IC * F0/rho0_corr/BB2 * BR0  * BgradPe &
                +     eta_T * (JR0 - current_source_JR(ms,mt))
  res(var_AZ) = -     (Up0 * BR0 - UR0 * Bp0) - tauIC_ARAZ * tau_IC * F0/rho0_corr/BB2 * BZ0  * BgradPe &
                +     eta_T * (JZ0 - current_source_JZ(ms,mt))
  res(var_A3) = - R * (UR0 * BZ0 - UZ0 * BR0) -              tau_IC * F0/rho0_corr/BB2 * R*Bp0* BgradPe &
                + R * eta_T * (Jp0 - current_source_Jp(ms,mt))

  ! residual in momentum
  res(var_UR) = rho0 * UgradUR - rho0 * Up0 * Up0/R + rho0 * VdiaGradUR - rho0 * VdiaP0*Up0 / R &
              + p0_R   - visco_T * vsR - PneoR + particle_source(ms,mt) * UR0
  res(var_UZ) = rho0 * UgradUZ                      + rho0 * VdiaGradUZ                  & 
              + p0_Z   - visco_T * vsZ - PneoZ + particle_source(ms,mt) * UZ0
  res(var_Up) = rho0 * UgradUp + rho0 * UR0 * Up0/R + rho0 * VdiaGradUp + rho0 * VdiaP0*UR0 / R &
              + p0_p/R - visco_T * vsp         + particle_source(ms,mt) * Up0
  if(with_neutrals)then
    res(var_UR) = res(var_UR) + rho0_corr * rhon0 * Sion_T * UR0 - rho0_corr * rho0_corr * Srec_T * UR0
    res(var_UZ) = res(var_UZ) + rho0_corr * rhon0 * Sion_T * UZ0 - rho0_corr * rho0_corr * Srec_T * UZ0
    res(var_Up) = res(var_Up) + rho0_corr * rhon0 * Sion_T * Up0 - rho0_corr * rho0_corr * Srec_T * Up0
  endif
  if(with_impurities)then
    res(var_UR) = res(var_UR) + pf0_R   + (source_bg + source_imp) * UR0
    res(var_UZ) = res(var_UZ) + pf0_Z   + (source_bg + source_imp) * UZ0
    res(var_Up) = res(var_Up) + pf0_p/R + (source_bg + source_imp) * Up0
  endif

  ! residual in density equation
  res(var_rho)=   UgradRho + rho0 * divU - D_prof * (rho0_R / R + rho0_RR + rho0_ZZ + rho0_pp/R**2)
  if(with_neutrals)then
    res(var_rho) = res(var_rho) - rho0_corr * rhon0 * Sion_T + rho0_corr * rho0_corr * Srec_T
  endif
  if(with_impurities)then
    res(var_rho) = res(var_rho) - (source_bg + source_imp)                                 &
                                + D_prof * (rhoimp0_R / R + rhoimp0_RR + rhoimp0_ZZ + rhoimp0_pp/R**2) &
                                - D_prof_imp * (rhoimp0_R / R + rhoimp0_RR + rhoimp0_ZZ + rhoimp0_pp/R**2)
  endif

  ! residual in temperature equations
  if(with_TiTe)then
     res(var_Ti) = rho0 * UgradTi + Ti0 * UgradRho + gamma * pi0 * divU &
                 - heat_source_i(ms,mt) - (gamma-1.d0) * Qvisc_T        &
                 - ZKi_prof * (Ti0_R / R + Ti0_RR + Ti0_ZZ + Ti0_pp/R**2) - dTi_e
     res(var_Te) = rho0 * UgradTe + Te0 * UgradRho + gamma * pe0 * divU  &
                 - heat_source_e(ms,mt) - (gamma-1.d0) * Qvisc_T       &
                 - ZKe_prof * (Te0_R / R + Te0_RR + Te0_ZZ + Te0_pp/R**2) - dTe_i &
                 - (gamma-1.0d0) * eta_T_ohm * JJ2
     if(with_neutrals)then
       res(var_Ti) = res(var_Ti) - (gamma-1.d0) * 0.5d0 * vv2 * source_neutral
       res(var_Te) = res(var_Te) -  power_dens_teleport_ju                 &
                                 + ksi_ion_norm * rho0_corr * rhon0_corr * Sion_T &
                                 + rho0_corr * rhon0_corr * LradDrays_T     &
                                 + rho0_corr * rho0_corr  * LradDcont_T     &
                                 + rho0_corr * frad_bg
     endif
     if(with_impurities)then
       res(var_Ti) = res(var_Ti) &
                   + rhoimp0 * alpha_i * UgradTi + Ti0 * alpha_i * UgradRhoimp + gamma * pif0 * divU & 
                   - (gamma-1.d0) * 0.5d0 * vv2 * (source_bg + source_imp)
       res(var_Te) = res(var_Te) &
                   + rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UgradTe + Te0 * alpha_e * UgradRhoimp &
                   + v * gamma * pef0 * divU &
                   + (rho0 + alpha_e*rhoimp0) * rhoimp0 * Lrad + (rho0 + alpha_e*rhoimp0) * frad_bg &
                   + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * UgradTe + E_ion * UgradRhoimp + E_ion_bg * (UgradRho - UgradRhoimp)) &
                   + (gamma-1.d0) * rhoimp0 * E_ion * divU + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU &
                   + (gamma-1.d0) * E_ion * D_prof_imp * ( (rho0_R - rhoimp0_R) / R + (rho0_RR-rhoimp0_RR) + (rho0_ZZ - rhoimp0_ZZ) + (rho0_pp-rhoimp0_pp)/R**2 )     &
                   + (gamma-1.d0) * E_ion_bg * D_prof * ((rho0_R-rhoimp0_R)/R + (rho0_RR-rhoimp0_RR) + (rho0_ZZ-rhoimp0_ZZ)+ (rho0_pp-rhoimp0_pp) / R**2 )
     endif

  else ! if with_TiTe
    res(var_T) = rho0 * UgradT + T0 * UgradRho + gamma * p0 * divU & 
               - heat_source(ms,mt) - (gamma-1.d0) * Qvisc_T - (gamma-1.d0) * eta_T_ohm * JJ2 &
               - ZK_prof * (T0_R / R + T0_RR + T0_ZZ + T0_pp/R**2)                         &
               - (gamma-1.d0) * 0.5d0 * vv2 * particle_source(ms,mt)
    if(with_neutrals)then
       res(var_T) = res(var_T) -  (gamma-1.d0) * 0.5d0 * vv2 * source_neutral &
                               - power_dens_teleport_ju                      &
                               + ksi_ion_norm * rho0_corr * rhon0_corr * Sion_T    &
                               + rho0_corr * rhon0_corr * LradDrays_T        &
                               + rho0_corr * rho0_corr  * LradDcont_T        &
                               + rho0_corr * frad_bg 
    endif
    if(with_impurities)then
      res(var_T) = res(var_T) &
                 + rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UgradT + T0 * alpha_imp * UgradRhoimp   &
                 + gamma * pf0 * divU - (gamma-1.d0) * 0.5d0 * vv2 * (source_bg + source_imp)         &
                 -  heat_source(ms,mt) - (gamma-1.d0) * Qvisc_T - (gamma-1.0d0) * eta_T_ohm * JJ2     &
                 - (rho0 + alpha_imp*rhoimp0) * rhoimp0 * Lrad - (rho0 + alpha_imp*rhoimp0) * frad_bg     &
                 - (gamma-1.d0) * (rhoimp0 * dE_ion_dT * UgradT + E_ion * UgradRhoimp + E_ion_bg * (UgradRho - UgradRhoimp)) &
                 + (gamma-1.d0) * rhoimp0 * E_ion * divU                             &
                 + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU                   &
                 + (gamma-1.d0) * E_ion * D_prof_imp * (rhoimp0_R / R + rhoimp0_RR + rhoimp0_ZZ + rhoimp0_pp/R**2)           &
                 + (gamma-1.d0) * E_ion_bg * D_prof * ( (rho0_R - rhoimp0_R) / R + (rho0_RR-rhoimp0_RR) + (rho0_ZZ - rhoimp0_ZZ) + (rho0_pp-rhoimp0_pp)/R**2 )

    endif
  endif

  ! continuity equations in rhon and rhoimp
  if(with_neutrals)   res(var_rho)    = - (Dn0R * (rhon0_R/R + rhon0_RR) + Dn0Z * rhon0_ZZ + Dn0p * rhon0_pp/R**2) &
                                        + rho0_corr * rhon0_corr * Sion_T - rho0_corr * rho0_corr  * Srec_T &
                                        - source_neutral_drift
  if(with_impurities) res(var_rhoimp) =  UgradRhoimp + rhoimp0 * divU - source_imp &
                                       - D_prof_imp * (rhoimp0_R/R + rhoimp0_RR + rhoimp0_ZZ + rhoimp0_pp/R**2)
  
  ! stabilization operators based on first derivatives only
  ! equation A_R
  vms_AR__p(var_AR) =   UZ0 * v_Z
  vms_AR__k(var_AR) =   Up0 * v_p / R

  vms_AR__p(var_AZ) = - UZ0 * v_R

  vms_AR__p(var_A3) = - Up0 * v_R / R

  ! equation A_Z
  vms_AZ__p(var_AR) = - UR0 * v_Z

  vms_AZ__p(var_AZ) =   UR0 * v_R
  vms_AZ__k(var_AZ) =   Up0 * v_p / R

  vms_AZ__p(var_A3) = - Up0 * v_Z / R

  ! equation A_3
  vms_A3__k(var_AR) = - UR0 * v_p

  vms_A3__k(var_AZ) = - UZ0 * v_p

  vms_A3__p(var_A3) = + UZ0 * v_Z + UR0 * v_R + UR0 * v / R
  
  ! equation UR
  vms_UR__p(var_UR) =  rho0 * UgradVstar__p
  vms_UR__k(var_UR) =  rho0 * UgradVstar__k
  
  vms_UR__p(var_Up) =  rho0 * (Up0 * v / R)
 
  if(with_TiTe)then
    vms_UR__p(var_rho)=  (Ti0+Te0) * (v/R + v_R) 

    vms_UR__p(var_Ti) =  rho0 * (v/R + v_R)

    vms_UR__p(var_Te) =  rho0 * (v/R + v_R)
  else
    vms_UR__p(var_rho)=  T0 * (v/R + v_R)

    vms_UR__p(var_T)  =  rho0 * (v/R + v_R)
  endif

  ! equation UZ
  vms_UZ__p(var_UZ) =  rho0 * UgradVstar__p
  vms_UZ__k(var_UZ) =  rho0 * UgradVstar__k
  
  if(with_TiTe)then
    vms_UZ__p(var_rho)=  (Ti0+Te0) * v_Z

    vms_UZ__p(var_Ti) =  rho0 * v_Z

    vms_UZ__p(var_Te) =  rho0 * v_Z
  else
    vms_UZ__p(var_rho)=  T0 * v_Z

    vms_UZ__p(var_T)  =  rho0 * v_Z
  endif

  ! equation Up
  vms_Up__p(var_UR) =  - rho0 * Up0 * v / R 
  
  vms_Up__p(var_Up) =  rho0 * UgradVstar__p
  vms_Up__k(var_Up) =  rho0 * UgradVstar__k
  
  if(with_TiTe)then
    vms_Up__k(var_rho)=  (Ti0+Te0) * v_p / R 

    vms_Up__k(var_Ti) =  rho0 * v_p / R

    vms_Up__k(var_Te) =  rho0 * v_p / R
  else
    vms_Up__k(var_rho)=  T0 * v_p / R
  
    vms_Up__k(var_T)  =  rho0 * v_p / R
  endif

  !! equation rho
  vms_rho__p(var_UR) =  rho0 * v_R

  vms_rho__p(var_UZ) =  rho0 * v_Z
  
  vms_rho__k(var_Up) = rho0 * v_p / R
  
  vms_rho__p(var_rho)=  UgradVstar__p
  vms_rho__k(var_rho)=  UgradVstar__k
  
  if(with_TiTe)then
    !! equation Ti
    vms_Ti__p(var_UR) = gamma * pi0 * v_R
    
    vms_Ti__p(var_UZ) = gamma * pi0 * v_Z

    vms_Ti__k(var_Up) = gamma * pi0 * v_p / R

    vms_Ti__p(var_rho)= Ti0 * UgradVstar__p
    vms_Ti__k(var_rho)= Ti0 * UgradVstar__k
    
    vms_Ti__p(var_Ti) = rho0 * UgradVstar__p
    vms_Ti__k(var_Ti) = rho0 * UgradVstar__k

    if(with_impurities)then
    !! equation Ti
      vms_Ti__p(var_UR) = vms_Ti__p(var_UR) + gamma * pif0 * v_R

      vms_Ti__p(var_UZ) = vms_Ti__p(var_UZ) + gamma * pif0 * v_Z

      vms_Ti__k(var_Up) = vms_Ti__k(var_Up) + gamma * pif0 * v_p / R

      vms_Ti__p(var_Ti)  = vms_Ti__p(var_Ti) + (alpha_i*rhoimp0 + rhoimp0*Ti0*dalpha_i_dT) * UgradVstar__p
      vms_Ti__k(var_Ti)  = vms_Ti__k(var_Ti) + (alpha_i*rhoimp0 + rhoimp0*Ti0*dalpha_i_dT) * UgradVstar__k

      vms_Ti__p(var_rhoimp)= alpha_i * Ti0 * UgradVstar__p
      vms_Ti__k(var_rhoimp)= alpha_i * Ti0 * UgradVstar__k
    endif

    !! equation Te
    vms_Te__p(var_UR) = gamma * pe0 * v_R
  
    vms_Te__p(var_UZ) = gamma * pe0 * v_Z

    vms_Te__k(var_Up) = gamma * pe0 * v_p / R

    vms_Te__p(var_rho)=  Te0 * UgradVstar__p
    vms_Te__k(var_rho)=  Te0 * UgradVstar__k
  
    vms_Te__p(var_Te) =  rho0 * UgradVstar__p
    vms_Te__k(var_Te) =  rho0 * UgradVstar__k

    if(with_impurities)then
      vms_Te__p(var_UR) = vms_Te__p(var_UR) + gamma * (pef0 + (gamma-1.d0) * rhoimp0 * E_ion) * v_R
                                            
      vms_Te__p(var_UZ) = vms_Te__p(var_UZ) + gamma * (pef0 + (gamma-1.d0) * rhoimp0 * E_ion) * v_Z
                                            
      vms_Te__k(var_Up) = vms_Te__k(var_Up) + gamma * (pef0 + (gamma-1.d0) * rhoimp0 * E_ion) * v_p / R
                                            
      vms_Te__p(var_Te) = vms_Te__p(var_Te)  + (alpha_e*rhoimp0 + rhoimp0*Te0*dalpha_e_dT + (gamma-1.d0)*rhoimp0*dE_ion_dT) * UgradVstar__p
      vms_Te__k(var_Te) = vms_Te__k(var_Te)  + (alpha_e*rhoimp0 + rhoimp0*Te0*dalpha_e_dT + (gamma-1.d0)*rhoimp0*dE_ion_dT) * UgradVstar__k

      vms_Te__p(var_rhoimp)= (alpha_e*Te0 + (gamma-1.d0)*E_ion) * UgradVstar__p
      vms_Te__k(var_rhoimp)= (alpha_e*Te0 + (gamma-1.d0)*E_ion) * UgradVstar__k
    endif
  else
    !! equation T
    vms_T__p(var_UR) = gamma * p0 * v_R
  
    vms_T__p(var_UZ) = gamma * p0 * v_Z

    vms_T__k(var_Up) = gamma * p0 * v_p / R

    vms_T__p(var_rho)=  T0 * UgradVstar__p
    vms_T__k(var_rho)=  T0 * UgradVstar__k
  
    vms_T__p(var_T)  =  rho0 * UgradVstar__p
    vms_T__k(var_T)  =  rho0 * UgradVstar__k

    if(with_impurities)then
      vms_T__p(var_UR) = vms_T__p(var_UR) + gamma * (pf0 + (gamma-1.d0) * rhoimp0 * E_ion) * v_R
    
      vms_T__p(var_UZ) = vms_T__p(var_UZ) + gamma * (pf0 + (gamma-1.d0) * rhoimp0 * E_ion) * v_Z
    
      vms_T__k(var_Up) = vms_T__k(var_Up) + gamma * (pf0 + (gamma-1.d0) * rhoimp0 * E_ion) * v_p / R
    
      vms_T__p(var_Te) = vms_T__p(var_Te) + (alpha_imp*rhoimp0 + rhoimp0*T0*dalpha_imp_dT + (gamma-1.d0)*rhoimp0*dE_ion_dT) * UgradVstar__p
      vms_T__k(var_Te) = vms_T__k(var_Te) + (alpha_imp*rhoimp0 + rhoimp0*T0*dalpha_imp_dT + (gamma-1.d0)*rhoimp0*dE_ion_dT) * UgradVstar__k

      vms_T__p(var_rhoimp)= (alpha_imp*T0 + (gamma-1.d0)*E_ion) * UgradVstar__p
      vms_T__k(var_rhoimp)= (alpha_imp*T0 + (gamma-1.d0)*E_ion) * UgradVstar__k
    endif
  endif

  !! equation rhon
  if(with_neutrals)then
    vms_rhon__p (var_rhon)= - Dn0R * (rhon_R/R + rhon_RR) - Dn0Z * rhon_ZZ
    !vms_rhon__kk(var_rhon)= - Dn0p * rhon_pp/R**2 ! not availabble
  endif

  !! equation rhoimp
  if(with_impurities)then
    vms_rhoimp__p(var_UR) = rhoimp0 * v_R

    vms_rhoimp__p(var_UZ) = rhoimp0 * v_Z

    vms_rhoimp__k(var_Up) = rhoimp0 * v_p / R

    vms_rhoimp__p(var_rhoimp)= UgradVstar__p
    vms_rhoimp__k(var_rhoimp)= UgradVstar__k
  endif

! for B-projection
vms_Up__p = BR0*vms_UR__p + BZ0*vms_UZ__p + Bp0*vms_Up__p
vms_Up__k = BR0*vms_UR__k + BZ0*vms_UZ__k + Bp0*vms_Up__k

Qvec_p(var_AR) = Qvec_p(var_AR) - vms_coeff_AR * tscale * dot_product(res, vms_AR__p)
Qvec_k(var_AR) = Qvec_k(var_AR) - vms_coeff_AR * tscale * dot_product(res, vms_AR__k)

Qvec_p(var_AZ) = Qvec_p(var_AZ) - vms_coeff_AZ * tscale * dot_product(res, vms_AZ__p)
Qvec_k(var_AZ) = Qvec_k(var_AZ) - vms_coeff_AZ * tscale * dot_product(res, vms_AZ__k)

Qvec_p(var_A3) = Qvec_p(var_A3) - vms_coeff_A3 * tscale * dot_product(res, vms_A3__p)
Qvec_k(var_A3) = Qvec_k(var_A3) - vms_coeff_A3 * tscale * dot_product(res, vms_A3__k)

Qvec_p(var_UR) = Qvec_p(var_UR) - vms_coeff_UR * tscale * dot_product(res, vms_UR__p)
Qvec_k(var_UR) = Qvec_k(var_UR) - vms_coeff_UR * tscale * dot_product(res, vms_UR__k)

Qvec_p(var_UZ) = Qvec_p(var_UZ) - vms_coeff_UZ * tscale * dot_product(res, vms_UZ__p)
Qvec_k(var_UZ) = Qvec_k(var_UZ) - vms_coeff_UZ * tscale * dot_product(res, vms_UZ__k)

Qvec_p(var_Up) = Qvec_p(var_Up) - vms_coeff_Up * tscale * dot_product(res, vms_Up__p)
Qvec_k(var_Up) = Qvec_k(var_Up) - vms_coeff_Up * tscale * dot_product(res, vms_Up__k)

Qvec_p(var_rho)= Qvec_p(var_rho)- vms_coeff_rho* tscale * dot_product(res, vms_rho__p)
Qvec_k(var_rho)= Qvec_k(var_rho)- vms_coeff_rho* tscale * dot_product(res, vms_rho__k)

if(with_TiTe)then
  Qvec_p(var_Ti) = Qvec_p(var_Ti) - vms_coeff_Ti  * tscale * dot_product(res, vms_Ti__p)
  Qvec_k(var_Ti) = Qvec_k(var_Ti) - vms_coeff_Ti  * tscale * dot_product(res, vms_Ti__k)

  Qvec_p(var_Te) = Qvec_p(var_Te) - vms_coeff_Te  * tscale * dot_product(res, vms_Te__p)
  Qvec_k(var_Te) = Qvec_k(var_Te) - vms_coeff_Te  * tscale * dot_product(res, vms_Te__k)
else
  Qvec_p(var_T) = Qvec_p(var_T)  - vms_coeff_T  * tscale * dot_product(res, vms_T__p)
  Qvec_k(var_T) = Qvec_k(var_T)  - vms_coeff_T  * tscale * dot_product(res, vms_T__k)
endif

if(with_neutrals)then
  Qvec_p(var_rhon) = Qvec_p(var_rhon) - vms_coeff_rhon * tscale * dot_product(res, vms_rhon__p)
  Qvec_k(var_rhon) = Qvec_k(var_rhon) - vms_coeff_rhon * tscale * dot_product(res, vms_rhon__k)
endif

if(with_impurities)then
  Qvec_p(var_rhoimp) = Qvec_p(var_rhoimp) - vms_coeff_rhoimp * tscale * dot_product(res, vms_rhoimp__p)
  Qvec_k(var_rhoimp) = Qvec_k(var_rhoimp) - vms_coeff_rhoimp * tscale * dot_product(res, vms_rhoimp__k)
endif

end subroutine add_vms_to_rhs

subroutine add_vms_to_elm()

res_jac__p = 0.d0 ; res_jac__n = 0.d0 ; res_jac__nn = 0.d0

  vsR_UR__p = UR / R + UR_RR + UR_ZZ - UR / R**2 + UR / R**2
  vsR_UR__n = 0.d0
  vsR_UR__nn= UR_pp / R**2

  vsR_UZ__p = 0.d0
  vsR_UZ__n = 0.d0
  vsR_UZ__nn= 0.d0

  vsR_Up__p = 0.d0
  vsR_Up__n = - 2.d0 * Up_p / R
  vsR_Up__nn= 0.d0

  vsZ_UR__p = 0.d0
  vsZ_UR__n = 0.d0
  vsZ_UR__nn= 0.d0

  vsZ_UZ__p = UZ / R + UZ_RR + UZ_ZZ
  vsZ_UZ__n = 0.d0
  vsZ_UZ__nn= UZ_pp / R**2

  vsZ_Up__p = 0.d0
  vsZ_Up__n = 0.d0
  vsZ_Up__nn= 0.d0

  vsp_UR__p = 0.d0
  vsp_UR__n = 2.d0 * UR_p / R
  vsp_UR__nn= 0.d0

  vsp_UZ__p = 0.d0
  vsp_UZ__n = 0.d0
  vsp_UZ__nn= 0.d0

  vsp_Up__p = Up / R + Up_RR + Up_ZZ - Up / R**2
  vsp_Up__n = 0.d0
  vsp_Up__nn= Up_pp / R**2

  ! AR equation:
  res_jac__p(var_AR, var_AR) = - UZ0 * Bp0_AR &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BR0 * BgradPe_AR__p &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BR0 * BgradPe * BB2_AR__p &
                               + eta_T * JR0_AR__p
  res_jac__n(var_AR, var_AR) =   Up0 * BZ0_AR__n &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BR0 * BgradPe_AR__n &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BR0 * BgradPe * BB2_AR__n &
                               + eta_T * JR0_AR__n
  res_jac__nn(var_AR, var_AR) = + eta_T * JR0_AR__nn

  res_jac__p(var_AR, var_AZ) = - UZ0 * Bp0_AZ + Up0 * BZ0_AZ &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BR0 * BgradPe_AZ__p &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BR0 * BgradPe * BB2_AZ__p &
                               + eta_T * JR0_AZ__p
  res_jac__n(var_AR, var_AZ) = + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BR0_AZ__n * BgradPe &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BR0       * BgradPe_AZ__n &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BR0       * BgradPe * BB2_AZ__n &
                               + eta_T * JR0_AZ__n
  res_jac__nn(var_AR, var_AZ)= + eta_T * JR0_AZ__nn

  res_jac__p(var_AR, var_A3) = - UZ0 * Bp0_A3 + Up0 * BZ0_A3 &
                               - tauIC_ARAZ* tau_IC*F0/rho0_corr/BB2    * BR0_A3 * BgradPe &
                               - tauIC_ARAZ* tau_IC*F0/rho0_corr/BB2    * BR0    * BgradPe_A3 &
                               + tauIC_ARAZ* tau_IC*F0/rho0_corr/BB2**2 * BR0    * BgradPe * BB2_A3 &
                               + eta_T * JR0_A3__p
  res_jac__n(var_AR, var_A3) = + eta_T * JR0_A3__n
  res_jac__nn(var_AR, var_A3)= + eta_T * JR0_A3__nn

  res_jac__p(var_AR, var_UZ) = - UZ * Bp0 
  res_jac__p(var_AR, var_Up) =   Up * BZ0 

  res_jac__p(var_AR, var_rho)= - tauIC_ARAZ * tau_IC*F0/rho0_corr   /BB2 * BR0 * BgradPe_rho__p &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr**2/BB2 * BR0 * BgradPe * rho

  res_jac__n(var_AR, var_rho)= + tauIC_ARAZ * tau_IC*F0/rho0_corr   /BB2 * BR0 * BgradPe_rho__n

  if(with_TiTe)then
    res_jac__p(var_AR,var_Te )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__p + eta_T_T * JR0 
    res_jac__n(var_AR,var_Te )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__n
  else
    res_jac__p(var_AR,var_T )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__p + eta_T_T * JR0
    res_jac__n(var_AR,var_T )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BR0 * BgradPe_Te__n
  endif

  ! AZ equation:
  res_jac__p(var_AZ, var_AR) = - Up0 * BR0_AR + UR0 * Bp0_AR &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0 * BgradPe_AR__p &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BZ0 * BgradPe * BB2_AR__p &
                               + eta_T * JZ0_AR__p
  res_jac__n(var_AZ, var_AR) = - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0_AR__n * BgradPe &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0       * BgradPe_AR__n &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BZ0       * BgradPe * BB2_AR__n &
                               + eta_T * JZ0_AZ__n
  res_jac__nn(var_AR, var_AR) = + eta_T * JZ0_AR__nn

  res_jac__p(var_AZ, var_AZ) = + UR0 * Bp0_AZ &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0 * BgradPe_AZ__p &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BZ0 * BgradPe * BB2_AZ__p &
                               + eta_T * JZ0_AZ__p
  res_jac__n(var_AZ, var_AZ) = - Up0 * BR0_AZ__n &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0 * BgradPe_AZ__n &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BZ0 * BgradPe * BB2_AZ__n &
                               + eta_T * JZ0_AZ__n
  res_jac__nn(var_AZ, var_AZ) = + eta_T * JZ0_AZ__nn

  res_jac__p(var_AZ, var_A3) = - Up0 * BR0_A3 + UR0 * Bp0_A3 &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0_A3 * BgradPe &
                               - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2    * BZ0    * BgradPe_A3 &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2**2 * BZ0    * BgradPe * BB2_A3 &
                               + eta_T * JZ0_A3__p
  res_jac__n (var_AZ, var_A3) = + eta_T * JZ0_A3__n
  res_jac__nn(var_AZ, var_A3) = + eta_T * JZ0_A3__nn

  res_jac__p (var_AZ,var_UR) =   UR * Bp0
  res_jac__p (var_AZ,var_Up) = - Up * BR0

  res_jac__p (var_AZ,var_rho)= - tauIC_ARAZ * tau_IC*F0/rho0_corr   /BB2 * BZ0 * BgradPe_rho__p &
                               + tauIC_ARAZ * tau_IC*F0/rho0_corr**2/BB2 * BZ0 * BgradPe * rho
  res_jac__n (var_AZ,var_rho)= - tauIC_ARAZ * tau_IC*F0/rho0_corr   /BB2 * BZ0 * BgradPe_rho__n

  if(with_TiTe)then
    res_jac__p (var_AZ,var_Te )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__p + eta_T_T * JZ0
    res_jac__n (var_AZ,var_Te )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__n
  else
    res_jac__p (var_AZ,var_T )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__p + eta_T_T * JZ0
    res_jac__n (var_AZ,var_T )= - tauIC_ARAZ * tau_IC*F0/rho0_corr/BB2 * BZ0 * BgradPe_Te__n
  endif

  ! A3 equation:
  res_jac__p(var_A3, var_AR) = + UZ0 * BR0_AR * R &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0_AR * BgradPe &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AR__p &
                               + tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AR__p &
                               + R * eta_T * Jp0_AR__p
  res_jac__n(var_A3, var_AR) = - UR0 * BZ0_AR__n * R &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AR__n &
                               + tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AR__n &
                               + R * eta_T * Jp0_AR__n
  res_jac__nn(var_A3, var_AR) = + R * eta_T * Jp0_AR__nn

  res_jac__p(var_A3, var_AZ) = - UR0 * BZ0_AZ * R &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0_AZ * BgradPe &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AZ__p &
                               + tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AZ__p &
                               + R * eta_T * Jp0_AZ__p
  res_jac__n(var_A3, var_AZ) = + UZ0 * BR0_AZ__n * R &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_AZ__n &
                               + tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_AZ__n &
                               + R * eta_T * Jp0_AZ__n
  res_jac__nn(var_A3, var_AZ) = + R * eta_T * Jp0_AZ__nn

  res_jac__p(var_A3, var_A3) = - UR0 * BZ0_A3 * R + UZ0 * BR0_A3 * R &
                               - tau_IC*F0/rho0_corr/BB2    * R*Bp0    * BgradPe_A3 &
                               + tau_IC*F0/rho0_corr/BB2**2 * R*Bp0    * BgradPe * BB2_A3 &
                               + R * eta_T * Jp0_A3__p
  res_jac__n (var_A3, var_A3) = + R * eta_T * Jp0_A3__n
  res_jac__nn(var_A3, var_A3) = + R * eta_T * Jp0_A3__nn


  res_jac__p(var_A3,var_UR) = - UR * BZ0
  res_jac__n(var_A3,var_UZ) = + UZ * BR0

  res_jac__p(var_A3,var_rho) = - tau_IC*F0/rho0_corr   /BB2 * R*Bp0 * BgradPe_rho__p &
                               + tau_IC*F0/rho0_corr**2/BB2 * R*Bp0 * BgradPe * rho
  res_jac__n (var_A3,var_rho)= - tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_rho__n

  if(with_TiTe)then
    res_jac__p (var_A3,var_Te )= - tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__p + R * eta_T_T * Jp0
    res_jac__n (var_A3,var_Te )= - tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__n
  else
    res_jac__p (var_A3,var_T )= - tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__p + R * eta_T_T * Jp0
    res_jac__n (var_A3,var_T )= - tau_IC*F0/rho0_corr/BB2 * R*Bp0 * BgradPe_Te__n
  endif

  ! UR equation:
  res_jac__p(var_UR,var_AR ) =  rho0 * ( VdiaGradUR_AR__p  - VdiaP0_AR__p * Up0 / R ) - PneoR_AR__p
  res_jac__n(var_UR,var_AR ) =  rho0 * ( VdiaGradUR_AR__n  - VdiaP0_AR__n * Up0 / R ) - PneoR_AR__n

  res_jac__p(var_UR,var_AZ ) =  rho0 * ( VdiaGradUR_AZ__p  - VdiaP0_AZ__p * Up0 / R ) - PneoR_AZ__p
  res_jac__n(var_UR,var_AZ ) =  rho0 * ( VdiaGradUR_AZ__n  - VdiaP0_AZ__n * Up0 / R ) - PneoR_AZ__n

  res_jac__p(var_UR,var_A3 ) =  rho0 * ( VdiaGradUR_A3__p  - VdiaP0_A3__p * Up0 / R ) - PneoR_A3__p
  res_jac__n(var_UR,var_A3 ) =  rho0 * ( VdiaGradUR_A3__n  - VdiaP0_A3__n * Up0 / R ) - PneoR_A3__n

  res_jac__p(var_UR, var_UR) =  rho0 * UgradUR_UR__p + rho0 * VdiaGradUR_UR__p &
                               - visco_T * vsR_UR__p - PneoR_UR + particle_source(ms,mt) * UR 
  res_jac__n(var_UR, var_UR) =  rho0 * UgradUR_UR__n + rho0 * VdiaGradUR_UR__n &
                               - visco_T * vsR_UR__n
  res_jac__nn(var_UR, var_UR)= - visco_T * vsR_UR__nn

  res_jac__p(var_UR, var_UZ) =  rho0 * UgradUR_UZ - visco_T * vsR_UZ__p - PneoR_UZ
  res_jac__n(var_UR, var_UZ) =                    - visco_T * vsR_UZ__n           
  res_jac__nn(var_UR, var_UZ)=                    - visco_T * vsR_UZ__nn          

  res_jac__p(var_UR, var_Up) = rho0 * UgradUR_Up - 2.0*rho0*Up*Up0**2 / R - rho0 * VdiaP0 * Up / R &
                                             - visco_T * vsR_Up__p 
  res_jac__n(var_UR, var_Up) =               - visco_T * vsR_Up__n 
  res_jac__nn(var_UR, var_Up)=               - visco_T * vsR_Up__nn

  if (with_TiTe) then
    ! approximation
    res_jac__p (var_UR,var_rho) = rho * UgradUR - rho * Up0 * Up0 / R                     &
                                + rho0 * VdiaGradUR_rho__p + rho * VdiaGradUR             &
                                - rho0 * VdiaP0_rho__p * Up0 / R - rho * VdiaP0 * Up0 / R &
                                + rho_R*(Ti0+Te0) + rho*(Ti0_R+Te0_R) - PneoR_rho__p
    res_jac__n (var_UR,var_rho) = rho0 * VdiaGradUR_rho__n                                &
                                - rho0 * VdiaP0_rho__n * Up0 / R                          &
                                                                     - PneoR_rho__n   

    res_jac__p (var_UR,var_Ti ) = rho0 * VdiaGradUR_Ti__p  - rho0 * VdiaP0_Ti__p * Up0 / R  &
                                + (rho0_R*Ti     + rho0*Ti_R       ) - PneoR_Ti__p - dvisco_dT * T * Qvisc_UR__p
    res_jac__n (var_UR,var_Ti ) = rho0 * VdiaGradUR_Ti__n  - rho0 * VdiaP0_Ti__n * Up0 / R &
                                                                      - PneoR_Ti__n 

    res_jac__p (var_UR,var_Te ) =  (rho0_R*Te     + rho0*Te_R       ) + dvisco_dT * Te * vsR 
  else
    res_jac__p (var_UR,var_rho) =  rho * UgradUR - rho * Up0 * Up0 / R                    &
                                + rho0 * VdiaGradUR_rho__p + rho * VdiaGradUR             &
                                - rho0 * VdiaP0_rho__p * Up0 / R - rho * VdiaP0 * Up0 / R &
                                + (rho*T0_R + rho_R*T0) - PneoR_rho__p
    res_jac__n (var_UR,var_rho) =  rho0 * VdiaGradUR_rho__n                    &
                                - rho0 * VdiaP0_rho__n * Up0 / R               &
                                                        - PneoR_rho__n

    res_jac__p (var_UR,var_T  ) =  rho0 * VdiaGradUR_Ti__p + (rho0_R*T + rho0*T_R) - PneoR_Ti__p - dvisco_dT * T * Qvisc_UR__p
    res_jac__n (var_UR,var_T  ) =  rho0 * VdiaGradUR_Ti__p +                       - PneoR_Ti__n
  endif

  if ( with_neutrals) then
    res_jac__p (var_UR,var_UR ) =  res_jac__p (var_UR,var_UR ) &
                                + rho0_corr * rhon0_corr * Sion_T * UR - rho0_corr * rho0_corr * Srec_T * UR
    res_jac__n (var_UR,var_rho) =  res_jac__n (var_UR,var_rho) &
                                + rho * rhon0_corr * Sion_T * UR0 - 2.d0 * rho * rho0_corr * Srec_T * UR0
    if(with_TiTe) then
      res_jac__p (var_UR,var_Te ) =  res_jac__p (var_UR,var_Te ) &
                                  +  rho0_corr * rhon0 * dSion_dT * Te * UR0 - rho0_corr * rho0_corr * dSrec_dT * Te * UR0
    else
      res_jac__p (var_UR,var_T  ) =  res_jac__p (var_UR,var_T  ) &
                                  +  rho0_corr * rhon0 * dSion_dT * T  * UR0 - rho0_corr * rho0_corr * dSrec_dT * T  * UR0
    endif
    res_jac__p (var_UR,var_rhon)= + rho0_corr * rhon * Sion_T * UR0
  endif

  if ( with_impurities ) then
    res_jac__p (var_UR,var_UR ) =  res_jac__p (var_UR,var_UR ) + (source_bg + source_imp) * UR
    if(with_TiTe) then
      res_jac__p (var_UR, var_Ti)     =  res_jac__p(var_UR, var_Ti) &
                                       +  rhoimp0_R * alpha_i * Ti + rhoimp0 * alpha_i * Ti_R
      res_jac__p (var_UR, var_Te)     =  res_jac__p(var_UR, var_Te) &
                                       + rhoimp0_R * alpha_e * Te + rhoimp0 * alpha_e * Te_R + rhoimp0 * dalpha_e_dT * Te0 * Te_R
      res_jac__p (var_UR, var_rhoimp) =  res_jac__p(var_UR, var_rhoimp) &
                                       + rhoimp_R * alpha_i * Ti0 + rhoimp * alpha_i * Ti0_R &
                                       + rhoimp_R * alpha_e * Te0 + rhoimp * alpha_e * Te0_R + rhoimp * dalpha_e_dT * Te0 * Te0_R

    else
      res_jac__p (var_UR, var_T)      =  res_jac__p(var_UR, var_T)      & 
                                       + rhoimp0_R * alpha_imp * T + rhoimp0 * alpha_imp * T_R + rhoimp0 * dalpha_imp_dT * T0 * T_R
      res_jac__p (var_UR, var_rhoimp) =  res_jac__p(var_UR, var_rhoimp) &
                                       + rhoimp_R * alpha_imp * T0 + rhoimp * alpha_imp * T0_R + rhoimp * dalpha_imp_dT * T0 * T0_R
    endif
  endif

  ! UZ equation:
  res_jac__p(var_UZ,var_AR ) =  rho0 * VdiaGradUZ_AR__p - PneoZ_AR__p
  res_jac__n(var_UZ,var_AR ) =  rho0 * VdiaGradUZ_AR__n - PneoZ_AR__n

  res_jac__p(var_UZ,var_AZ ) =  rho0 * VdiaGradUZ_AZ__p - PneoZ_AZ__p
  res_jac__n(var_UZ,var_AZ ) =  rho0 * VdiaGradUZ_AZ__n - PneoZ_AZ__n

  res_jac__p(var_UZ,var_A3 ) =  rho0 * VdiaGradUZ_A3__p - PneoZ_A3__p
  res_jac__n(var_UZ,var_A3 ) =  rho0 * VdiaGradUZ_A3__n - PneoZ_A3__n

  res_jac__p(var_UZ, var_UR) =  rho0 * UgradUZ_UR - visco_T * vsZ_UR__p - PneoZ_UR
  res_jac__n(var_UZ, var_UR) =                    - visco_T * vsR_UR__n           
  res_jac__nn(var_UZ, var_UR)=                    - visco_T * vsR_UR__nn          

  res_jac__p(var_UZ, var_UZ) = rho0 * UgradUZ_UZ__p - visco_T * vsZ_UZ__p - PneoZ_UZ + particle_source(ms,mt) * UZ
  res_jac__n(var_UZ, var_UZ) = rho0 * UgradUZ_UZ__n - visco_T * vsZ_UZ__n
  res_jac__nn(var_UZ, var_UZ)=                      - visco_T * vsZ_UZ__nn

  res_jac__p(var_UZ, var_Up) = rho0 * UgradUZ_Up - visco_T * vsZ_Up__p 
  res_jac__n(var_UZ, var_Up) =                   - visco_T * vsZ_Up__n 
  res_jac__nn(var_UZ, var_Up)=                   - visco_T * vsZ_Up__nn

  if (with_TiTe) then
    ! approximation
    res_jac__p (var_UZ,var_rho) =  rho0 * VdiaGradUZ_rho__p + rho_Z*(Ti0+Te0) + rho*(Ti0_Z+Te0_Z) - PneoZ_rho__p
    res_jac__n (var_UZ,var_rho) =  rho0 * VdiaGradUZ_rho__n                                        - PneoZ_rho__n

    res_jac__p (var_UZ,var_Ti ) =  rho0 * VdiaGradUZ_Ti__p  + (rho0_Z*Ti       + rho0*Ti_Z       ) - PneoZ_Ti__p
    res_jac__n (var_UZ,var_Ti ) =  rho0 * VdiaGradUZ_Ti__n                                         - PneoZ_Ti__n

    res_jac__p (var_UZ,var_Te ) =  (rho0_Z*Te     + rho0*Te_Z       ) - dvisco_dT * Te * vsZ
  else
    res_jac__p (var_UZ,var_rho) =  rho0 * VdiaGradUZ_rho__p + (rho*T0_Z + rho_Z*T0) - PneoZ_rho__p 
    res_jac__n (var_UZ,var_rho) =  rho0 * VdiaGradUZ_rho__n                         - PneoZ_rho__n 

    res_jac__p (var_UZ,var_T  ) =  rho0 * VdiaGradUZ_Ti__p + (rho0_Z*T + rho0*T_Z) - PneoZ_Ti__p - dvisco_dT * T * vsZ 
    res_jac__n (var_UZ,var_T  ) =  rho0 * VdiaGradUZ_Ti__p +                       - PneoZ_Ti__n
  endif

  if ( with_neutrals) then
    res_jac__p (var_UZ,var_UZ ) =  res_jac__p (var_UZ,var_UZ ) + rho0_corr * rhon0 * Sion_T * UZ - rho0_corr * rho0_corr * Srec_T * UZ
    res_jac__n (var_UZ,var_rho) =  res_jac__n (var_UZ,var_rho) + rho * rhon0 * Sion_T * UZ  - 2.d0 * rho * rho0_corr * Srec_T * UZ0
    if(with_TiTe) then
      res_jac__p (var_UZ,var_Te ) =  res_jac__p (var_UZ,var_Te ) + rho0_corr * rhon0 * dSion_dT * Te * UZ0 - rho0_corr * rho0_corr * dSrec_dT * Te * UZ0
    else
      res_jac__p (var_UZ,var_T  ) =  res_jac__p (var_UZ,var_T  ) + rho0_corr * rhon0 * dSion_dT * T  * UZ0 - rho0_corr * rho0_corr * dSrec_dT * T  * UZ0
    endif
    res_jac__p (var_UZ,var_rhon)= + rho0_corr * rhon * Sion_T * UZ0
  endif

  if ( with_impurities ) then
    res_jac__p (var_UZ,var_UZ ) =  res_jac__p (var_UZ,var_UZ ) + (source_bg + source_imp) * UZ
    if(with_TiTe) then
      res_jac__p (var_UZ, var_Ti)     =  res_jac__p(var_UZ, var_Ti) &
                                       +  rhoimp0_Z * alpha_i * Ti + rhoimp0 * alpha_i * Ti_Z
      res_jac__p (var_UZ, var_Te)     =  res_jac__p(var_UZ, var_Te) &
                                       + rhoimp0_Z * alpha_e * Te + rhoimp0 * alpha_e * Te_Z + rhoimp0 * dalpha_e_dT * Te0 * Te_Z
      res_jac__p (var_UZ, var_rhoimp) =  res_jac__p(var_UZ, var_rhoimp) &
                                       + rhoimp_Z * alpha_i * Ti0 + rhoimp * alpha_i * Ti0_Z &
                                       + rhoimp_Z * alpha_e * Te0 + rhoimp * alpha_e * Te0_Z + rhoimp * dalpha_e_dT * Te0 * Te0_Z
    else
      res_jac__p (var_UZ, var_T)      =  res_jac__p(var_UZ, var_T)      & 
                                       + rhoimp0_Z * alpha_imp * T + rhoimp0 * alpha_imp * T_Z + rhoimp0 * dalpha_imp_dT * T0 * T_Z
      res_jac__p (var_UZ, var_rhoimp) =  res_jac__p(var_UZ, var_rhoimp) &
                                       + rhoimp_Z * alpha_imp * T0 + rhoimp * alpha_imp * T0_Z + rhoimp * dalpha_imp_dT * T0 * T0_Z
    endif
  endif

  ! Up equation:
  res_jac__p(var_Up,var_AR ) =  rho0 * (VdiaGradUp_AR__p  + VdiaP0_AR__p * UR0 / R) - PneoR_AR__p
  res_jac__n(var_Up,var_AR ) =  rho0 * (VdiaGradUp_AR__n  + VdiaP0_AR__n * UR0 / R) - PneoR_AR__n

  res_jac__p(var_Up,var_AZ ) =  rho0 * (VdiaGradUp_AZ__p  + VdiaP0_AZ__p * UR0 / R) - PneoR_AZ__p
  res_jac__n(var_Up,var_AZ ) =  rho0 * (VdiaGradUp_AZ__n  + VdiaP0_AZ__n * UR0 / R) - PneoR_AZ__n

  res_jac__p(var_Up,var_A3 ) =  rho0 * (VdiaGradUp_A3__p  + VdiaP0_A3__p * UR0 / R) - PneoR_A3__p
  res_jac__n(var_Up,var_A3 ) =  rho0 * (VdiaGradUp_A3__n  + VdiaP0_A3__n * UR0 / R) - PneoR_A3__n

  res_jac__p(var_Up, var_UR) =  rho0 * UgradUp_UR     + rho0 * UR * Up0 / R      + rho0 * VdiaP0 * UR / R &
                               - visco_T * vsp_UR__p
  res_jac__n(var_Up, var_UR) = - visco_T * vsp_UR__n
  res_jac__nn(var_Up, var_UR)= - visco_T * vsp_UR__nn

  res_jac__p(var_Up, var_UZ) =  rho0 * UgradUp_UZ - visco_T * vsp_UZ__p 
  res_jac__n(var_Up, var_UZ) =                    - visco_T * vsp_UZ__n 
  res_jac__nn(var_Up, var_UZ)=                    - visco_T * vsp_UZ__nn

  res_jac__p(var_Up, var_Up) =  rho0 * UgradUp_Up__p + rho0 * UR0 * Up / R - rho0 * VdiaGradUp_Up__p &
                                             - visco_T * vsR_Up__p + particle_source(ms,mt) * Up
  res_jac__n(var_Up, var_Up) =  rho0 * UgradUp_Up__n                       - rho0 * VdiaGradUp_Up__n &
                                             - visco_T * vsR_Up__n 
  res_jac__nn(var_Up, var_Up)=               - visco_T * vsR_Up__nn

  if (with_TiTe) then
    res_jac__p (var_Up,var_rho) = rho0 *  ( VdiaGradUp_rho__p + VdiaP0_rho__p * UR0 / R ) &
                                + rho  *  ( VdiaGradUp        + VdiaP0 * UR0 / R )
    res_jac__n (var_Up,var_rho) = rho0 *  ( VdiaGradUp_rho__n + VdiaP0_rho__n * UR0 / R ) &
                                + (rho_p*(Ti0+Te0) + rho*(Ti0_p+Te0_p))/R

    res_jac__p (var_Up,var_Ti ) = rho0 * ( VdiaGradUp_Ti__p  + VdiaP0_Ti__p * UR0 / R ) 
    res_jac__n (var_Up,var_Ti ) = rho0 * ( VdiaGradUp_Ti__n  + VdiaP0_Ti__n * UR0 / R ) &
                                +  (rho0_p * Ti   + rho0 * Ti_p   ) / R

    res_jac__p (var_Up,var_Te ) =  - dvisco_dT * Te * vsp
    res_jac__n (var_Up,var_Te ) =  (rho0_p * Te   + rho0 * Te_p   ) / R - dvisco_dT * Te * vsp 
  else
    res_jac__p (var_Up,var_rho) =  rho0 * ( VdiaGradUp_rho__p + VdiaP0_rho__p * UR0 / R ) &
                                +  rho * ( VdiaGradUp         + VdiaP0 * UR0 / R )
    res_jac__n (var_Up,var_rho) =  rho0 * ( VdiaGradUp_rho__n        + VdiaP0_rho__n * UR0 / R )  &
                                + (rho * T0_p + rho_p * T0) / R

    res_jac__p (var_Up,var_T  ) =  rho0 * ( VdiaGradUp_Ti__p  + VdiaP0_Ti__p * UR0 / R ) &
                                +  rho * ( VdiaGradUp        + VdiaP0 * UR0 / R ) &
                                + dvisco_dT * T * vsp 
    res_jac__n (var_Up,var_T  ) = rho0 * ( VdiaGradUp_Ti__n  + VdiaP0_Ti__n * UR0 / R ) &
                                + (rho0_p * T + rho0 * T_p) / R 
  endif

  if ( with_neutrals) then
    res_jac__p (var_Up,var_Up ) =  res_jac__p (var_Up,var_Up ) + rho0_corr * rhon0 * Sion_T * Up - rho0_corr * rho0_corr * Srec_T * Up
    res_jac__n (var_Up,var_rho) =  res_jac__n (var_Up,var_rho) + rho * rhon0_corr * Sion_T * Up  - 2.d0 * rho * rho0_corr * Srec_T * Up0
    if(with_TiTe) then
      res_jac__p (var_Up,var_Te ) =  res_jac__p (var_Up,var_Te ) +  rho0_corr * rhon0_corr * dSion_dT * Te * Up0 - rho0_corr * rho0_corr * dSrec_dT * Te * Up0
    else
      res_jac__p (var_Up,var_T  ) =  res_jac__p (var_Up,var_T  ) +  rho0_corr * rhon0_corr * dSion_dT * T  * Up0 - rho0_corr * rho0_corr * dSrec_dT * T  * Up0
    endif
    res_jac__p (var_Up,var_rhon)= + rho0_corr * rhon * Sion_T * Up0
  endif

  if ( with_impurities ) then
    res_jac__p (var_Up,var_Up ) =  res_jac__p (var_Up,var_Up ) + (source_bg + source_imp) * Up
    if(with_TiTe) then
      res_jac__p (var_Up, var_Ti)     =  res_jac__p(var_Up, var_Ti) +  rhoimp0_p * alpha_i * Ti / R 
      res_jac__n (var_Up, var_Ti)     =  res_jac__n(var_Up, var_Ti) + rhoimp0 * alpha_i * Ti_p / R

      res_jac__p (var_Up, var_Te)     =  res_jac__p(var_Up, var_Te) &
                                      + rhoimp0_p / R * alpha_e * Te
      res_jac__n (var_Up, var_Te)     =  res_jac__n(var_Up, var_Te) &
                                      + rhoimp0 * alpha_e * Te_p / R + rhoimp0 * dalpha_e_dT * Te0 * Te_p / R

      res_jac__p (var_Up, var_rhoimp) =  res_jac__p(var_Up, var_rhoimp) &
                                      + rhoimp * alpha_i * Ti0_p / R &
                                      + rhoimp * alpha_e * Te0_p / R + rhoimp * dalpha_e_dT * Te0 * Te0_p / R
      res_jac__n (var_Up, var_rhoimp) =  res_jac__n(var_Up, var_rhoimp) &
                                      + rhoimp_p / R * alpha_i * Ti0 &
                                      + rhoimp_p / R * alpha_e * Te0
    else
      res_jac__p (var_Up, var_T)      =  res_jac__p(var_Up, var_T)      & 
                                      + rhoimp0_p / R * alpha_imp * T
      res_jac__n (var_Up, var_T)      =  res_jac__n(var_Up, var_T)      &
                                      + rhoimp0 * alpha_imp * T_p / R + rhoimp0 * dalpha_imp_dT * T0 * T_p / R

      res_jac__p (var_Up, var_rhoimp) =  res_jac__p(var_Up, var_rhoimp) &
                                      + rhoimp * alpha_imp * T0_p / R + rhoimp * dalpha_imp_dT * T0 * T0_p / R
      res_jac__n (var_Up, var_rhoimp) =  res_jac__n(var_Up, var_rhoimp) &
                                      + rhoimp_p / R * alpha_imp * T0
    endif
  endif

  ! rho equation
  res_jac__p(var_rho, var_UR) =  UR * rho0_R + rho0 * divU_UR

  res_jac__p(var_rho, var_UZ) =  UZ * rho0_Z + rho0 * divU_UZ

  res_jac__p(var_rho, var_Up) =  Up * rho0_p / R
  res_jac__n(var_rho, var_Up) =  rho0 * divU_Up__n

  res_jac__p(var_rho, var_rho) = UR0 * rho_R + UZ0 * rho_Z + rho * divU &
                               - D_prof * (rho_R / R + rho_RR + rho_ZZ)
  res_jac__n(var_rho, var_rho) = Up0 * rho_p / R
  res_jac__nn(var_rho, var_rho) = - D_prof * rho_pp / R**2

  if(with_neutrals)then
    res_jac__p(var_rho, var_rho)  = res_jac__p(var_rho, var_rho) - rho * rhon0 * Sion_T + 2.d0 * rho * rho0_corr * Srec_T
    res_jac__p(var_rho, var_rhon) =                              - rho0_corr * rhon * Sion_T
  endif

  if(with_impurities)then
    res_jac__p(var_rho, var_rhoimp) = + D_prof * (rhoimp_R / R + rhoimp_RR + rhoimp_ZZ) &
                                      - D_prof_imp * (rhoimp_R / R + rhoimp_RR + rhoimp_ZZ)

    res_jac__nn(var_rho, var_rhoimp) = + D_prof * rhoimp_pp / R**2 - D_prof_imp * rhoimp_pp / R**2
  endif

  ! T equations
  if(with_TiTe)then
    ! Ti equation
    res_jac__p(var_Ti, var_UR) =  rho0 * UR * Ti0_R + Ti0 * UR * rho0_R + gamma * p0 * divU_UR

    res_jac__p(var_Ti, var_UZ) =  rho0 * UZ * Ti0_Z + Ti0 * UZ * rho0_Z + gamma * p0 * divU_UZ

    res_jac__p(var_Ti, var_Up) =  rho0 * Up * Ti0_p / R + Ti0 * Up * rho0_p / R
    res_jac__n(var_Ti, var_Up) =  gamma * p0 * divU_Up__n

    res_jac__p(var_Ti, var_rho)=  rho * UgradTi + Ti0 * (UR0*rho_R + UZ0*rho_Z) + gamma * rho * Ti0 * divU  
    res_jac__n(var_Ti, var_rho)=                  Ti0 * (UZ0*rho_p / R)

    res_jac__p(var_Ti, var_Ti) =   rho0 * (UR0 * Ti_R + UZ0 * Ti_Z)                      &
                                 + Ti * (UR0 * rho0_R + UZ0 * rho0_Z + Up0 * rho0_p / R) &
                                 + gamma * rho0 * Ti * divU                              &
                                 - ZKi_prof * (Ti_R / R + Ti_RR + Ti_ZZ) 
    res_jac__n(var_Ti, var_Ti) =   rho0 * Up0 * Ti_p / R
    res_jac__nn(var_Ti, var_Ti)= - ZKi_prof * Ti_pp / R**2 

    res_jac__p(var_Ti, var_Te) =   gamma * rho0 * Te * divU

    ! Te equation
    res_jac__p(var_Te, var_UR) =  rho0 * UR * Te0_R + Te0 * UR * rho0_R + gamma * p0 * divU_UR

    res_jac__p(var_Te, var_UZ) =  rho0 * UZ * Te0_Z + Te0 * UZ * rho0_Z + gamma * p0 * divU_UZ

    res_jac__p(var_Te, var_Up) =  rho0 * Up * Te0_p / R + Te0 * Up * rho0_p / R
    res_jac__n(var_Te, var_Up) =  gamma * p0 * divU_Up__n

    res_jac__p(var_Te, var_rho)=  rho * UgradTe + Te0 * (UR0*rho_R + UZ0*rho_Z) + gamma * rho * Te0 * divU
    res_jac__n(var_Te, var_rho)=                  Te0 * (UZ0*rho_p / R)

    res_jac__p(var_Te, var_Ti) =  gamma * rho0 * Ti * divU

    res_jac__p(var_Te, var_Te) =   rho0 * ( UR0 * Te_R + UZ0 * Te_Z )                      &
                                 + Te   * (UR0 * rho0_R + UZ0 * rho0_Z + Up0 * rho0_p / R) &
                                 + gamma * rho0 * Te * divU                                &
                                 - ZKe_prof * (Te_R / R + Te_RR + Te_ZZ )
    res_jac__n(var_Te, var_Te) =   rho0 * Up0 * Te_p / R
    res_jac__nn(var_Te, var_Te)= - ZKe_prof * Te_pp / R**2

    if(with_neutrals)then
      res_jac__p(var_Ti, var_UR) =   res_jac__p(var_Ti, var_UR) &
                                    - (gamma-1.d0) * 0.5d0 * vv2_UR * source_neutral
      res_jac__p(var_Ti, var_UZ) =   res_jac__p(var_Ti, var_UZ) &
                                    - (gamma-1.d0) * 0.5d0 * vv2_UZ * source_neutral
      res_jac__p(var_Ti, var_Up) =   res_jac__p(var_Ti, var_Up) &
                                    - (gamma-1.d0) * 0.5d0 * vv2_Up * source_neutral

      res_jac__p(var_Te, var_Te)  = res_jac__p(var_Te, var_Te) &
                                  +   ksi_ion_norm * rho0_corr * rhon0_corr * dSion_dT * Te &
                                  +   rho0_corr * rhon0_corr * dLradDrays_dT * Te    &
                                  +   rho0_corr * rho0_corr  * dLradDcont_dT * Te    &
                                  +   rho0_corr * dfrad_bg_dT * Te

      res_jac__p(var_Te, var_rhon)= res_jac__p(var_Te, var_rhon) &
                                  +   ksi_ion_norm * rho0_corr * rhon * Sion_T &
                                  +   rho0_corr * rhon * LradDrays_T
    endif

    if(with_impurities)then
       ! Ti equation
       res_jac__p(var_Ti, var_UR) = res_jac__p(var_Ti, var_UR) &
                                  +  rhoimp0 * alpha_i * UR * Ti0_R + Ti0 * alpha_i * UR * rhoimp0_R &
                                  +  gamma * pif0 * divU_UR                                          &
                                  -  (gamma-1.d0) * 0.5d0 * vv2_UR * (source_bg + source_imp)
  
       res_jac__p(var_Ti, var_UZ) = res_jac__p(var_Ti, var_UZ) &
                                  +  rhoimp0 * alpha_i * UZ * Ti0_Z + Ti0 * alpha_i * UZ * rhoimp0_Z &
                                  +  gamma * pif0 * divU_UZ                                          &
                                  -  (gamma-1.d0) * 0.5d0 * vv2_UZ * (source_bg + source_imp)

       res_jac__p(var_Ti, var_Up) = res_jac__p(var_Ti, var_Up) &
                                  + rhoimp0 * alpha_i * Up * Ti0_p / R + Ti0 * alpha_i * Up * rhoimp0_p / R &
                                  -  (gamma-1.d0) * 0.5d0 * vv2_Up * (source_bg + source_imp)
       res_jac__n(var_Ti, var_Up) = res_jac__n(var_Ti, var_Up) + gamma * pif0 * divU_Up__n

       res_jac__p(var_Ti, var_Ti) = res_jac__p(var_Ti, var_Ti) &
                                  + rhoimp0 * alpha_i * (UR0 * Ti_R + UZ0 * Ti_Z) &
                                  +  rhoimp0 * dalpha_i_dT * Ti * UgradTi + Ti * alpha_i * UgradRhoimp &
                                  +  Ti0 * dalpha_i_dT * Ti * UgradRhoimp          &
                                  +  gamma * rhoimp0 * alpha_i * Ti * divU
       res_jac__n(var_Ti, var_Ti) = res_jac__n(var_Ti, var_Ti) + rhoimp0 * alpha_i * Up0 * Ti_p / R
 
       res_jac__p(var_Ti, var_rhoimp) = res_jac__p(var_Ti, var_rhoimp) &
                                      + rhoimp * alpha_i * UgradTi  &
                                      + Ti0 * alpha_i * (UR0 * rhoimp0_R + UZ0 * rhoimp0_Z) &
                                      + gamma * rhoimp * alpha_i * Ti0 * divU
       res_jac__n(var_Ti, var_rhoimp) = res_jac__n(var_Ti, var_rhoimp) + Ti0 * alpha_i * Up0 * rhoimp0_p / R

       ! Te equation
       res_jac__p(var_Te, var_UR) = res_jac__p(var_Te, var_UR) &
                                  +  rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UR * Te0_R &
                                  + Te0 * alpha_e * UR * rhoimp0_R                      &
                                  + v * gamma * pef0 * divU_UR &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * UR * Te0 + E_ion * UR * rhoimp0_R + E_ion_bg * (UR * rho0_R - UR * rhoimp0_R)) &
                                  + (gamma-1.d0) * rhoimp0 * E_ion * divU_UR + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UR

       res_jac__p(var_Te, var_UZ) = res_jac__p(var_Te, var_UZ) &
                                  +  rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * UZ * Te0_Z &                
                                  + Te0 * alpha_e * UZ * rhoimp0_Z                      &
                                  + v * gamma * pef0 * divU_UZ &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * UZ * Te0 + E_ion * UZ * rhoimp0_R + E_ion_bg * (UZ * rho0_Z - UZ * rhoimp0_Z)) &
                                  + (gamma-1.d0) * rhoimp0 * E_ion * divU_UZ + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UZ 

       res_jac__p(var_Te, var_Up) = res_jac__p(var_Te, var_Up) &
                                  +  rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * Up * Te0_p / R &                
                                  + Te0 * alpha_e * Up * rhoimp0_p / R                      &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * Up * Te0 + E_ion * Up * rhoimp0_R + E_ion_bg * (Up * rho0_p/R - Up * rhoimp0_p/R)) 
       res_jac__n(var_Te, var_Up) = res_jac__n(var_Te, var_Up) &
                                  + v * gamma * pef0 * divU_Up__n &
                                  + (gamma-1.d0) * rhoimp0 * E_ion * divU_Up__n + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_Up__n

       res_jac__p(var_Te, var_rho)= res_jac__p(var_Te, var_rho) &
                                  + rho * rhoimp0 * Lrad + rho * frad_bg &
                                  + (gamma-1.d0) * E_ion_bg * (UR0 * rho_R + UZ0 * rho_Z ) &
                                  + (gamma-1.d0) * rho * E_ion_bg * divU                  &
                                  + (gamma-1.d0) * E_ion * D_prof_imp * ( rho_R / R + rho_RR + rho_ZZ )   &
                                  + (gamma-1.d0) * E_ion_bg * D_prof * (rho0_R/R + rho_RR + rho_ZZ )
       res_jac__n(var_Te, var_rho)= res_jac__n(var_Te, var_rho) &
                                  + (gamma-1.d0) * E_ion_bg * Up0 * rho_p / R
       res_jac__nn(var_Te, var_rho)= res_jac__nn(var_Te, var_rho)                       &
                                  + (gamma-1.d0) * E_ion * D_prof_imp * rho_pp / R**2   &
                                  + (gamma-1.d0) * E_ion_bg * D_prof * rho_pp / R**2

       res_jac__p(var_Te, var_Te) =   res_jac__p(var_Te, var_Te) &
                                  + rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * (UR0 * Te_R + UZ0 * Te_Z) &
                                  + rhoimp0 * (dalpha_e_dT*Te + dalpha_e_dT*Te) * UgradTe             &
                                  + Te  * alpha_e * UgradRhoimp &
                                  + Te0 * dalpha_e_dT * Te * UgradRhoimp &
                                  + gamma * (alpha_e*Te*rhoimp0 + (gamma-1.d0)*rhoimp0*dE_ion_dT*Te) * divU &
                                  + (rho0 + alpha_e*rhoimp0) * rhoimp0 * dLrad_dT * Te &
                                  + (rho0 + dalpha_e_dT*Te*rhoimp0) * rhoimp0 * Lrad   &
                                  + (rho0 + alpha_e*rhoimp0) * dfrad_bg_dT * Te        &
                                  + (rho0 + dalpha_e_dT*Te*rhoimp0) * frad_bg          &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * (UR0*Te_R+UZ0*Te_Z) + dE_ion_dT * UgradRhoimp ) &
                                  + (gamma-1.d0) * rhoimp0 * dE_ion_dT * divU  &
                                  + (gamma-1.d0) * dE_ion_dT * D_prof_imp * ( (rho0_R - rhoimp0_R) / R + (rho0_RR-rhoimp0_RR) + (rho0_ZZ - rhoimp0_ZZ) + (rho0_pp-rhoimp0_pp)/R**2 )

       res_jac__n(var_Te, var_Te) =   res_jac__n(var_Te, var_Te) &
                                  + rhoimp0 * (alpha_e + dalpha_e_dT*Te0) * Up0 * Te_p / R &
                                  + (gamma-1.d0) * rhoimp0 * dE_ion_dT * Up0 * Te_p / R 

       res_jac__p(var_Te, var_rhoimp) = res_jac__p(var_Te, var_rhoimp) &
                                      + rhoimp * (alpha_e + dalpha_e_dT*Te0) * UgradTe  &
                                      + Te0 * alpha_e * (UR0 * rhoimp_R + UZ0 * rhoimp_Z) &
                                      + gamma * (alpha_e * Te0 *rhoimp) * divU &
                                      + (rho0 + alpha_e*rhoimp0) * rhoimp * Lrad   &
                                      + (alpha_e*rhoimp) * rhoimp0 * Lrad   &
                                      + (rho0 + alpha_e*rhoimp) * frad_bg   &
                                      + (gamma-1.d0) * (rhoimp * dE_ion_dT * UgradTe + E_ion * (UR0 * rhoimp_R + UZ0 * rhoimp_Z)) &
                                      - (gamma-1.d0) * E_ion_bg * (UR0 * rhoimp_R + UZ0 * rhoimp_Z)                    &
                                      + (gamma-1.d0) * rhoimp * E_ion * divU - (gamma-1.d0) * rhoimp * E_ion_bg * divU &
                                      - (gamma-1.d0) * E_ion * D_prof_imp * ( rhoimp_R / R + rhoimp_RR + rhoimp_ZZ )   &
                                      - (gamma-1.d0) * E_ion_bg * D_prof * (rho_R/R + rhoimp_RR + rhoimp_ZZ)

       res_jac__n(var_Te, var_rhoimp) = res_jac__n(var_Te, var_rhoimp) &
                                      + Te0 * alpha_e * Up0 * rhoimp_p / R &
                                      + (gamma-1.d0) * E_ion * Up0 * rhoimp_p / R  & 
                                      - (gamma-1.d0) * E_ion_bg * Up0 * rhoimp_p / R

       res_jac__nn(var_Te, var_rhoimp) = res_jac__nn(var_Te, var_rhoimp) &
                                       - (gamma-1.d0) * E_ion * D_prof_imp * rhoimp_pp / R**2   &
                                       - (gamma-1.d0) * E_ion_bg * D_prof * rhoimp_pp / R**2

    endif

  else ! T equation

    res_jac__p(var_T, var_UR) =  res_jac__p(var_T, var_UR) &
                              +  rho0 * UR * T0_R + T * UR0 * rho0_R + gamma * p0 * divU_UR &
                              - (gamma-1.d0) * 0.5d0 * vv2_UR * particle_source(ms,mt) 

    res_jac__p(var_T, var_UZ) =  res_jac__p(var_T, var_UZ) &
                              +  rho0 * UZ * T0_Z + T * UZ0 * rho0_Z + gamma * p0 * divU_UZ &
                              - (gamma-1.d0) * 0.5d0 * vv2_UZ * particle_source(ms,mt)

    res_jac__p(var_T, var_Up) =  res_jac__p(var_T, var_Up) &
                              +  rho0 * Up * T0_p / R + T * Up0 * rho0_p / R &
                              - (gamma-1.d0) * 0.5d0 * vv2_Up * particle_source(ms,mt)

    res_jac__n(var_T, var_Up) =  res_jac__n(var_T, var_Up) +  gamma * p0 * divU_Up__n

    res_jac__p(var_T, var_rho)=  rho * UgradT + T0 * (UR0*rho_R + UZ0*rho_Z) + gamma * rho * T0 * divU
    res_jac__n(var_T, var_rho)=                 T0 * (UZ0*rho_p / R)

    res_jac__p(var_T, var_T) =  res_jac__p(var_T, var_T) &
                             + rho0 * (UR0 * T_R + UZ0 * T_Z) + T * UgradRho + gamma * rho0 * T * divU &
                             - ZK_prof * (T_R / R + T_RR + T_ZZ + T_pp / R**2)
    res_jac__n(var_T, var_T) = res_jac__n(var_T, var_T) + rho0 * Up0 * T_p / R
    res_jac__nn(var_T, var_T)= res_jac__nn(var_T, var_T)- ZK_prof * T_pp / R**2

    if(with_neutrals)then
      res_jac__p(var_T, var_rho) =  res_jac__p(var_T, var_rho)                  &
                                     + ksi_ion_norm * rho * rhon0_corr * Sion_T       &
                                     + rho * rhon0_corr * LradDrays_T           &
                                     + 2.d0 * rho * rho0_corr  * LradDcont_T    &
                                     + rho * frad_bg 

      res_jac__p(var_T, var_T) =  res_jac__p(var_T, var_T)                            &
                                     + ksi_ion_norm * rho0_corr * rhon0_corr * dSion_dT * T &
                                     + rho0_corr * rhon0_corr * dLradDrays_dT * T     &
                                     + rho0_corr * rho0_corr  * dLradDcont_dT * T     &
                                     + rho0_corr * dfrad_bg_dT * T

      res_jac__p(var_T, var_rhon)=   + ksi_ion_norm * rho0_corr * rhon * Sion_T  &
                                     + rho0_corr * rhon * LradDrays_T
    endif

    if(with_impurities)then
       res_jac__p(var_T, var_UR) = res_jac__p(var_T, var_UR) &
                                  +  rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UR * T0_R &
                                  + T0 * alpha_imp * UR * rhoimp0_R                      &
                                  + v * gamma * pf0 * divU_UR &
                                  - (gamma-1.d0) * 0.5d0 * vv2_UR * (source_bg + source_imp) &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * UR * T0 + E_ion * UR * rhoimp0_R + E_ion_bg * (UR * rho0_R - UR * rhoimp0_R)) &
                                  + (gamma-1.d0) * rhoimp0 * E_ion * divU_UR + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UR

       res_jac__p(var_T, var_UZ) = res_jac__p(var_T, var_UZ) &
                                  +  rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * UZ * T0_Z &                
                                  + T0 * alpha_e * UZ * rhoimp0_Z                      &
                                  + v * gamma * pf0 * divU_UZ                          &
                                  - (gamma-1.d0) * 0.5d0 * vv2_UZ * (source_bg + source_imp) &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * UZ * T0 + E_ion * UZ * rhoimp0_R + E_ion_bg * (UZ * rho0_Z - UZ * rhoimp0_Z)) &
                                  + (gamma-1.d0) * rhoimp0 * E_ion * divU_UZ + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_UZ 

       res_jac__p(var_T, var_Up) = res_jac__p(var_T, var_Up) &
                                  +  rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * Up * T0_p / R &                
                                  + T0 * alpha_imp * Up * rhoimp0_p / R                      &
                                  - (gamma-1.d0) * 0.5d0 * vv2_Up * (source_bg + source_imp) &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * Up * T0 + E_ion * Up * rhoimp0_R + E_ion_bg * (Up * rho0_p/R - Up * rhoimp0_p/R)) 
       res_jac__n(var_T, var_Up) = res_jac__n(var_T, var_Up) &
                                  + v * gamma * pf0 * divU_Up__n &
                                  + (gamma-1.d0) * rhoimp0 * E_ion * divU_Up__n + (gamma-1.d0) * (rho0-rhoimp0) * E_ion_bg * divU_Up__n

       res_jac__p(var_T, var_rho)= res_jac__p(var_T, var_rho) &
                                  + rho * rhoimp0 * Lrad + rho * frad_bg &
                                  + (gamma-1.d0) * E_ion_bg * (UR0 * rho_R + UZ0 * rho_Z ) &
                                  + (gamma-1.d0) * rho * E_ion_bg * divU                  &
                                  + (gamma-1.d0) * E_ion * D_prof_imp * ( rho_R / R + rho_RR + rho_ZZ)   &
                                  + (gamma-1.d0) * E_ion_bg * D_prof * (rho0_R/R + rho_RR + rho_ZZ)
       res_jac__n(var_T, var_rho)= res_jac__n(var_T, var_rho) &
                                  + (gamma-1.d0) * E_ion_bg * Up0 * rho_p / R
       res_jac__nn(var_T, var_rho)= res_jac__nn(var_T, var_rho)                       &
                                  + (gamma-1.d0) * E_ion * D_prof_imp * rho_pp / R**2   &
                                  + (gamma-1.d0) * E_ion_bg * D_prof * rho_pp / R**2

       res_jac__p(var_T, var_T) =   res_jac__p(var_T, var_T) &
                                  + rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * (UR0 * T_R + UZ0 * T_Z) &
                                  + rhoimp0 * (dalpha_imp_dT*Te + dalpha_imp_dT*T) * UgradT             &
                                  + T  * alpha_imp * UgradRhoimp &
                                  + T0 * dalpha_imp_dT * T * UgradRhoimp &
                                  + gamma * (alpha_imp * T *rhoimp0 + (gamma-1.d0)*rhoimp0*dE_ion_dT*T) * divU &
                                  + (rho0 + alpha_imp*rhoimp0) * rhoimp0 * dLrad_dT * T &
                                  + (rho0 + dalpha_imp_dT*T*rhoimp0) * rhoimp0 * Lrad   &
                                  + (rho0 + alpha_imp*rhoimp0) * dfrad_bg_dT * T        &
                                  + (rho0 + dalpha_e_dT*T*rhoimp0) * frad_bg          &
                                  + (gamma-1.d0) * (rhoimp0 * dE_ion_dT * (UR0*T_R+UZ0*T_Z) + dE_ion_dT * UgradRhoimp ) &
                                  + (gamma-1.d0) * rhoimp0 * dE_ion_dT * divU  &
                                  + (gamma-1.d0) * dE_ion_dT * D_prof_imp * ( (rho0_R - rhoimp0_R) / R + (rho0_RR-rhoimp0_RR) + (rho0_ZZ - rhoimp0_ZZ) + (rho0_pp-rhoimp0_pp)/R**2 )

       res_jac__n(var_T, var_T) =   res_jac__n(var_T, var_T) &
                                  + rhoimp0 * (alpha_imp + dalpha_imp_dT*T0) * Up0 * T_p / R &
                                  + (gamma-1.d0) * rhoimp0 * dE_ion_dT * Up0 * T_p / R 

       res_jac__p(var_T, var_rhoimp) = res_jac__p(var_T, var_rhoimp) &
                                     + rhoimp * (alpha_imp + dalpha_imp_dT*T0) * UgradT  &
                                     + T0 * alpha_imp * (UR0 * rhoimp_R + UZ0 * rhoimp_Z) &
                                     + gamma * (alpha_imp * T0 *rhoimp) * divU &
                                     + (rho0 + alpha_imp*rhoimp0) * rhoimp * Lrad   &
                                     + (alpha_imp*rhoimp) * rhoimp0 * Lrad   &
                                     + (rho0 + alpha_imp*rhoimp) * frad_bg   &
                                     + (gamma-1.d0) * (rhoimp * dE_ion_dT * UgradT + E_ion * (UR0 * rhoimp_R + UZ0 * rhoimp_Z)) &
                                     - (gamma-1.d0) * E_ion_bg * (UR0 * rhoimp_R + UZ0 * rhoimp_Z)                    &
                                     + (gamma-1.d0) * rhoimp * E_ion * divU - (gamma-1.d0) * rhoimp * E_ion_bg * divU &
                                     - (gamma-1.d0) * E_ion * D_prof_imp * ( rhoimp_R / R + rhoimp_RR + rhoimp_ZZ )   &
                                     - (gamma-1.d0) * E_ion_bg * D_prof * (rho_R/R + rhoimp_RR + rhoimp_ZZ)

       res_jac__n(var_T, var_rhoimp) = res_jac__n(var_T, var_rhoimp) &
                                     + T0 * alpha_imp * Up0 * rhoimp_p / R &
                                     + (gamma-1.d0) * E_ion * Up0 * rhoimp_p / R  & 
                                     - (gamma-1.d0) * E_ion_bg * Up0 * rhoimp_p / R

       res_jac__nn(var_T, var_rhoimp) = res_jac__nn(var_T, var_rhoimp) &
                                      - (gamma-1.d0) * E_ion * D_prof_imp * rhoimp_pp / R**2   &
                                      - (gamma-1.d0) * E_ion_bg * D_prof * rhoimp_pp / R**2
    endif
  endif

  ! rhon equation
  if(with_neutrals)then
    res_jac__p(var_rhon, var_rho)   = + rho * rhon0 * Sion_T - 2.d0 * rho * rho0_corr * Srec_T

    res_jac__p(var_rhon, var_rhon)  = - (Dn0R * (rhon_R/R + rhon_RR) + Dn0Z * rhon_ZZ) + rho0_corr * rhon * Sion_T
    res_jac__nn(var_rhon, var_rhon) = - Dn0p * rhon_pp/R**2
  endif

  ! rhoimp equation
  if(with_impurities)then
    res_jac__p(var_rhoimp, var_UR) =  UR * rhoimp0_R + rhoimp0 * divU_UR

    res_jac__p(var_rhoimp, var_UZ) =  UZ * rhoimp0_Z + rhoimp0 * divU_UZ

    res_jac__p(var_rhoimp, var_Up) =  Up * rhoimp0_p / R
    res_jac__n(var_rhoimp, var_Up) =  rhoimp0 * divU_Up__n

    res_jac__p(var_rhoimp, var_rhoimp) = UR0 * rhoimp_R + UZ0 * rhoimp_Z + rhoimp * divU &
                                       - D_prof_imp * (rhoimp_R/R + rhoimp_RR + rhoimp_ZZ)
    res_jac__n(var_rhoimp, var_rhoimp) = Up0 * rhoimp_p / R
    res_jac__nn(var_rhoimp, var_rhoimp)= - D_prof_imp * rhoimp_pp/R**2
  endif

do jj =1, n_var
  Qjac_p (var_AR,jj)  =  Qjac_p (var_AR,jj) - vms_coeff_AR * tscale * dot_product(vms_AR__p(:) , res_jac__p(:, jj))
  Qjac_k (var_AR,jj)  =  Qjac_k (var_AR,jj) - vms_coeff_AR * tscale * dot_product(vms_AR__k(:) , res_jac__p(:, jj))
  Qjac_n (var_AR,jj)  =  Qjac_n (var_AR,jj) - vms_coeff_AR * tscale * dot_product(vms_AR__p(:) , res_jac__n(:, jj))
  Qjac_kn(var_AR,jj)  =  Qjac_kn(var_AR,jj) - vms_coeff_AR * tscale * dot_product(vms_AR__k(:) , res_jac__n(:, jj))
  Qjac_pnn(var_AR,jj) =  Qjac_pnn(var_AR,jj) - vms_coeff_AR * tscale * dot_product(vms_AR__p(:) , res_jac__nn(:, jj))
  
  Qjac_p (var_AZ,jj)  =  Qjac_p (var_AZ,jj) - vms_coeff_AZ * tscale * dot_product(vms_AZ__p(:) , res_jac__p(:, jj))
  Qjac_k (var_AZ,jj)  =  Qjac_k (var_AZ,jj) - vms_coeff_AZ * tscale * dot_product(vms_AZ__k(:) , res_jac__p(:, jj))
  Qjac_n (var_AZ,jj)  =  Qjac_n (var_AZ,jj) - vms_coeff_AZ * tscale * dot_product(vms_AZ__p(:) , res_jac__n(:, jj))
  Qjac_kn(var_AZ,jj)  =  Qjac_kn(var_AZ,jj) - vms_coeff_AZ * tscale * dot_product(vms_AZ__k(:) , res_jac__n(:, jj))
  Qjac_pnn(var_AZ,jj) =  Qjac_pnn(var_AZ,jj)- vms_coeff_AZ * tscale * dot_product(vms_AZ__p(:) , res_jac__nn(:, jj))

  Qjac_p (var_A3,jj)  =  Qjac_p (var_A3,jj) - vms_coeff_A3 * tscale * dot_product(vms_A3__p(:) , res_jac__p(:, jj))
  Qjac_k (var_A3,jj)  =  Qjac_k (var_A3,jj) - vms_coeff_A3 * tscale * dot_product(vms_A3__k(:) , res_jac__p(:, jj))
  Qjac_n (var_A3,jj)  =  Qjac_n (var_A3,jj) - vms_coeff_A3 * tscale * dot_product(vms_A3__p(:) , res_jac__n(:, jj))
  Qjac_kn(var_A3,jj)  =  Qjac_kn(var_A3,jj) - vms_coeff_A3 * tscale * dot_product(vms_A3__k(:) , res_jac__n(:, jj))
  Qjac_pnn(var_A3,jj) =  Qjac_pnn(var_A3,jj)- vms_coeff_A3 * tscale * dot_product(vms_A3__p(:) , res_jac__nn(:, jj))
  
  Qjac_p (var_UR,jj)  =  Qjac_p (var_UR,jj) - vms_coeff_UR * tscale * dot_product(vms_UR__p(:) , res_jac__p(:, jj))
  Qjac_k (var_UR,jj)  =  Qjac_k (var_UR,jj) - vms_coeff_UR * tscale * dot_product(vms_UR__k(:) , res_jac__p(:, jj))
  Qjac_n (var_UR,jj)  =  Qjac_n (var_UR,jj) - vms_coeff_UR * tscale * dot_product(vms_UR__p(:) , res_jac__n(:, jj))
  Qjac_kn(var_UR,jj)  =  Qjac_kn(var_UR,jj) - vms_coeff_UR * tscale * dot_product(vms_UR__k(:) , res_jac__n(:, jj))
  Qjac_pnn(var_UR,jj) =  Qjac_pnn(var_UR,jj)- vms_coeff_UR * tscale * dot_product(vms_UR__p(:) , res_jac__nn(:, jj))

  Qjac_p (var_UZ,jj)  =  Qjac_p (var_UZ,jj) - vms_coeff_UZ * tscale * dot_product(vms_UZ__p(:) , res_jac__p(:, jj))
  Qjac_k (var_UZ,jj)  =  Qjac_k (var_UZ,jj) - vms_coeff_UZ * tscale * dot_product(vms_UZ__k(:) , res_jac__p(:, jj))
  Qjac_n (var_UZ,jj)  =  Qjac_n (var_UZ,jj) - vms_coeff_UZ * tscale * dot_product(vms_UZ__p(:) , res_jac__n(:, jj))
  Qjac_kn(var_UZ,jj)  =  Qjac_kn(var_UZ,jj) - vms_coeff_UZ * tscale * dot_product(vms_UZ__k(:) , res_jac__n(:, jj))
  Qjac_pnn(var_UZ,jj) =  Qjac_pnn(var_UZ,jj)- vms_coeff_UZ * tscale * dot_product(vms_UZ__p(:) , res_jac__nn(:, jj))
  
  Qjac_p (var_Up,jj)  =  Qjac_p (var_Up,jj) - vms_coeff_Up * tscale * dot_product(vms_Up__p(:) , res_jac__p(:, jj))
  Qjac_k (var_Up,jj)  =  Qjac_k (var_Up,jj) - vms_coeff_Up * tscale * dot_product(vms_Up__k(:) , res_jac__p(:, jj))
  Qjac_n (var_Up,jj)  =  Qjac_n (var_Up,jj) - vms_coeff_Up * tscale * dot_product(vms_Up__p(:) , res_jac__n(:, jj))
  Qjac_kn(var_Up,jj)  =  Qjac_kn(var_Up,jj) - vms_coeff_Up * tscale * dot_product(vms_Up__k(:) , res_jac__n(:, jj))
  Qjac_pnn(var_Up,jj) =  Qjac_pnn(var_Up,jj)- vms_coeff_Up * tscale * dot_product(vms_Up__p(:) , res_jac__nn(:, jj))
  
  Qjac_p (var_rho,jj) =  Qjac_p (var_rho,jj)- vms_coeff_rho* tscale * dot_product(vms_rho__p(:), res_jac__p(:, jj))
  Qjac_k (var_rho,jj) =  Qjac_k (var_rho,jj)- vms_coeff_rho* tscale * dot_product(vms_rho__k(:), res_jac__p(:, jj))
  Qjac_n (var_rho,jj) =  Qjac_n (var_rho,jj)- vms_coeff_rho* tscale * dot_product(vms_rho__p(:), res_jac__n(:, jj))
  Qjac_kn(var_rho,jj) =  Qjac_kn(var_rho,jj)- vms_coeff_rho* tscale * dot_product(vms_rho__k(:), res_jac__n(:, jj))
  Qjac_pnn(var_rho,jj)=  Qjac_pnn(var_rho,jj)- vms_coeff_rho* tscale *dot_product(vms_rho__p(:), res_jac__nn(:, jj))
  
  if(with_TiTe)then
    Qjac_p (var_Ti,jj)   =  Qjac_p (var_Ti,jj)  - vms_coeff_Ti  * tscale * dot_product(vms_Ti__p(:)  , res_jac__p(:, jj))
    Qjac_k (var_Ti,jj)   =  Qjac_k (var_Ti,jj)  - vms_coeff_Ti  * tscale * dot_product(vms_Ti__k(:)  , res_jac__p(:, jj))
    Qjac_n (var_Ti,jj)   =  Qjac_n (var_Ti,jj)  - vms_coeff_Ti  * tscale * dot_product(vms_Ti__p(:)  , res_jac__n(:, jj))
    Qjac_kn(var_Ti,jj)   =  Qjac_kn(var_Ti,jj)  - vms_coeff_Ti  * tscale * dot_product(vms_Ti__k(:)  , res_jac__n(:, jj))
    Qjac_pnn(var_Ti,jj)  =  Qjac_pnn(var_Ti,jj)  - vms_coeff_Ti  * tscale * dot_product(vms_Ti__p(:) , res_jac__nn(:, jj))

    Qjac_p (var_Te,jj)   =  Qjac_p (var_Te,jj)  - vms_coeff_Te  * tscale * dot_product(vms_Te__p(:)  , res_jac__p(:, jj))
    Qjac_k (var_Te,jj)   =  Qjac_k (var_Te,jj)  - vms_coeff_Te  * tscale * dot_product(vms_Te__k(:)  , res_jac__p(:, jj))
    Qjac_n (var_Te,jj)   =  Qjac_n (var_Te,jj)  - vms_coeff_Te  * tscale * dot_product(vms_Te__p(:)  , res_jac__n(:, jj))
    Qjac_kn(var_Te,jj)   =  Qjac_kn(var_Te,jj)  - vms_coeff_Te  * tscale * dot_product(vms_Te__k(:)  , res_jac__n(:, jj))
    Qjac_pnn(var_Te,jj)  =  Qjac_pnn(var_Te,jj)  - vms_coeff_Te  * tscale * dot_product(vms_Te__p(:) , res_jac__nn(:, jj))
  else
    Qjac_p (var_T,jj)   =  Qjac_p (var_T,jj)  - vms_coeff_T  * tscale * dot_product(vms_T__p(:)  , res_jac__p(:, jj))
    Qjac_k (var_T,jj)   =  Qjac_k (var_T,jj)  - vms_coeff_T  * tscale * dot_product(vms_T__k(:)  , res_jac__p(:, jj))
    Qjac_n (var_T,jj)   =  Qjac_n (var_T,jj)  - vms_coeff_T  * tscale * dot_product(vms_T__p(:)  , res_jac__n(:, jj))
    Qjac_kn(var_T,jj)   =  Qjac_kn(var_T,jj)  - vms_coeff_T  * tscale * dot_product(vms_T__k(:)  , res_jac__n(:, jj))
    Qjac_pnn(var_T,jj)  =  Qjac_pnn(var_T,jj) - vms_coeff_T  * tscale * dot_product(vms_T__p(:) , res_jac__nn(:, jj))
  endif

  if(with_neutrals)then
    Qjac_p (var_rhon,jj) =  Qjac_p (var_rhon,jj)- vms_coeff_rhon* tscale * dot_product(vms_rhon__p(:), res_jac__p(:, jj))
    Qjac_k (var_rhon,jj) =  Qjac_k (var_rhon,jj)- vms_coeff_rhon* tscale * dot_product(vms_rhon__k(:), res_jac__p(:, jj))
    Qjac_n (var_rhon,jj) =  Qjac_n (var_rhon,jj)- vms_coeff_rhon* tscale * dot_product(vms_rhon__p(:), res_jac__n(:, jj))
    Qjac_kn(var_rhon,jj) =  Qjac_kn(var_rhon,jj)- vms_coeff_rhon* tscale * dot_product(vms_rhon__k(:), res_jac__n(:, jj))
    Qjac_pnn(var_rhon,jj)=  Qjac_pnn(var_rhon,jj)-vms_coeff_rhon* tscale * dot_product(vms_rhon__p(:), res_jac__nn(:, jj))
  endif

  if(with_impurities)then
    Qjac_p (var_rhoimp,jj) =  Qjac_p (var_rhoimp,jj)- vms_coeff_rhoimp* tscale * dot_product(vms_rhoimp__p(:), res_jac__p(:, jj))
    Qjac_k (var_rhoimp,jj) =  Qjac_k (var_rhoimp,jj)- vms_coeff_rhoimp* tscale * dot_product(vms_rhoimp__k(:), res_jac__p(:, jj))
    Qjac_n (var_rhoimp,jj) =  Qjac_n (var_rhoimp,jj)- vms_coeff_rhoimp* tscale * dot_product(vms_rhoimp__p(:), res_jac__n(:, jj))
    Qjac_kn(var_rhoimp,jj) =  Qjac_kn(var_rhoimp,jj)- vms_coeff_rhoimp* tscale * dot_product(vms_rhoimp__k(:), res_jac__n(:, jj))
    Qjac_pnn(var_rhoimp,jj)=  Qjac_pnn(var_rhoimp,jj)-vms_coeff_rhoimp* tscale * dot_product(vms_rhoimp__p(:), res_jac__nn(:, jj))
  endif

enddo
     
end subroutine add_vms_to_elm

subroutine my_fft(in_fft,out_fft,n)
  implicit none
  real*8     :: in_fft(*)
  complex*16 :: out_fft(*)
  integer    :: i, n
  real*8     :: tmp_fft(2*n+2)
  tmp_fft(1:n) = in_fft(1:n)
  call RFT2(tmp_fft,n,1)
  do i=1,n
    out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i))
  enddo
  return
end subroutine my_fft


end subroutine element_matrix_fft

end module mod_elt_matrix_fft
