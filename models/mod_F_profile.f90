module mod_F_profile

contains


subroutine F_profile(xpoint2,xcase2,Z,Z_xpoint,psi,psi_axis,psi_bnd,&
                     F_prof,dF_dpsi,dF_dz, dF_dpsi2,dF_dz2,dF_dpsi_dz, &
                     FFprime_prof,dFF_dpsi,dFF_dz, dFF_dpsi2,dFF_dz2,dFF_dpsi_dz)
  !-----------------------------------------------------------------------
  ! Routine to calculate F(psi) analytically by integrating FFprime formula
  !-----------------------------------------------------------------------
  use phys_module
  use vacuum, only: current_FB_fact
  use mpi_mod,     only: MPI_COMM_WORLD

  implicit none

  logical :: xpoint2
  integer :: xcase2
  real*8  :: Fconst, profF, profF1, F_prof, dF_dpsi, dF_dz, dF_dpsi2, dF_dz2, dF_dpsi_dz
  real*8  :: FFprime_prof, profFF, profFF1, FF_prof, dFF_dpsi, dFF_dz, dFF_dpsi2, dFF_dz2, dFF_dpsi_dz
  real*8  :: dF_dpsi3, psi_edge, sqrt_edge, F_edge, F_constant
  real*8  :: Z, Z_xpoint(2), psi, psi_axis, psi_bnd,  psi_n, psi_barrier, sig_F, sigz, delta_psi
  real*8  :: psi_star
  real*8  :: atn, datn, d2atn, d3atn
  real*8  :: Z_star, Z_star_u
  real*8  :: atn_z,   datn_z,   d2atn_z
  real*8  :: atn_z_u, datn_z_u, d2atn_z_u
  real*8  :: d_0, d_pert, d2_pert, d3_pert
  real*8  :: tanh2, cosh3, tanh2_u, cosh3_u
  real*8  :: alfa,profFFp, dprofFFp_dpsi, prof_bnd
  real*8  :: prof0,     dprof0_dpsi,     dprof0_dpsi2,     dprof0_dpsi3
  real*8  :: poly,      dpoly_dpsi,      dpoly_dpsi2,      dpoly_dpsi3
  real*8  :: pert,      dpert_dpsi,      dpert_dpsi2,      dpert_dpsi3
  real*8  :: sqrt_term, dsqrt_term_dpsi, dsqrt_term_dpsi2, dsqrt_term_dpsi3
  real*8  :: no_delta_psi
  ! for interpolating numerical profiles
  integer :: left, right, mid, ierr
  real*8  :: Fmid, dFmid, d2Fmid, d3Fmid
  real*8  :: aux1, aux2
  real*8  :: psi_c, F_squared, c_FB

  ! --- Jorek uses -FF' as a convention, so we need to reverse the profile before integrating
  real*8  :: myFF_0, myFF_1, myFF_coef(8)

  ! --- Just to save the analytical formulation, just in case, never know...
  logical, parameter :: force_analytical = .false.

  ! --- psi_norm
  psi_n = (psi - psi_axis)/(psi_bnd - psi_axis)
  delta_psi = (psi_bnd - psi_axis)
  no_delta_psi = 1.d0
  if (FF_coef(9) .eq. 1.d0) no_delta_psi = delta_psi

  ! --- Value of F at the edge should be F0 (NEEDS TO BE DECIDED!!!)
  F_edge = F0
  
  ! --- Initialise
  F_prof     = 0.d0
  dF_dpsi    = 0.d0
  dF_dz      = 0.d0
  dF_dpsi2   = 0.d0
  dF_dz2     = 0.d0
  dF_dpsi_dz = 0.d0
  ! --- Profile as a function of Psi_N.
  if (force_analytical) then 

    ! --- Because Jorek has a negative sign in front of its FFprime by convention
    myFF_0 = - FF_0
    myFF_1 = - FF_1
    myFF_coef(1:8) =   FF_coef(1:8)
    myFF_coef(6)   = - FF_coef(6)



    ! --- There are some rules when using FF_coefs with the F-profile in Full-MHD
    if (myFF_1 .ne. 0.d0) then
      write(*,*)'Full-MHD Warning!!! The F-profile does not like it if FF_1 is not zero !!!'
      write(*,*)'                    if you don,t respect this rule, we cannot guarantee that your F-profile and FFprime will be consistent!'
    endif
    if (myFF_coef(4) .gt. 0.01) then
      write(*,*)'Full-MHD Warning!!! The tanh at FF_coef(5) with width FF_coef(4) is supposed to be a cut-off at the plasma edge !!!'
      write(*,*)'                    ie. FF_coef(5) should be the edge of your plasma, and FF_coef(4) should be very small...'
      write(*,*)'                    if you don,t respect this rule, we cannot guarantee that your F-profile and FFprime will be consistent!'
    endif

    ! --- The cutoff of the FFprime at the edge is traditionally the tanh at FF_coef(5), not at psi_n=1.0
    ! --- However, F needs to be F0 outside the plasma, so we take a point far away.
    ! --- To keep safe, for limiter plasma, the user might have non-zero FF' outside psi_n=1.0, because we
    ! --- simply don't solve this, so in this case, we use psi_n=1.0
    psi_edge  = 1.0
    if (xpoint2) psi_edge  = max(1.0,myFF_coef(5) + 2.0 * myFF_coef(4))

    ! --- Polynomial part
    poly        = ( psi_n  + myFF_coef(1)/2.d0 * psi_n**2 + myFF_coef(2)/3.d0 * psi_n**3 + myFF_coef(3)/4.d0 * psi_n**4 ) * delta_psi
    dpoly_dpsi  = ( 1.d0   + myFF_coef(1)      * psi_n    + myFF_coef(2)      * psi_n**2 + myFF_coef(3)      * psi_n**3 )
    dpoly_dpsi2 = (          myFF_coef(1)                 + myFF_coef(2)*2.0  * psi_n    + myFF_coef(3)*3.0  * psi_n**2 ) / delta_psi
    dpoly_dpsi3 = (                                       + myFF_coef(2)*2.0             + myFF_coef(3)*6.0  * psi_n    ) / delta_psi**2

    ! --- Perturbation part
    pert        = + myFF_coef(6) * tanh((psi_n - myFF_coef(7))/myFF_coef(8))    / 2.d0                                 * no_delta_psi
    dpert_dpsi  = + myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**2 / (2.d0 * myFF_coef(8)) / delta_psi    * no_delta_psi
    dpert_dpsi2 = - myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**3 / myFF_coef(8)**2       / delta_psi**2 * no_delta_psi &
                                 * sinh((psi_n - myFF_coef(7))/myFF_coef(8))
    dpert_dpsi2 = + myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**4 / myFF_coef(8)**3 * 3.0 / delta_psi**3 * no_delta_psi &
                                 * sinh((psi_n - myFF_coef(7))/myFF_coef(8))**2                                                       &
                  - myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**2 / myFF_coef(8)**3       / delta_psi**3 * no_delta_psi
    dpert_dpsi3 = - myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**5 / myFF_coef(8)**4 *12.0 / delta_psi**4 * no_delta_psi &
                                 * sinh((psi_n - myFF_coef(7))/myFF_coef(8))**3                                                       &
                  + myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**3 / myFF_coef(8)**4 * 3.0 / delta_psi**4 * no_delta_psi &
                           * 2.0 * sinh((psi_n - myFF_coef(7))/myFF_coef(8))                                                          &
                  + myFF_coef(6) / cosh((psi_n - myFF_coef(7))/myFF_coef(8))**3 / myFF_coef(8)**4 * 2.0 / delta_psi**4 * no_delta_psi &
                                 * sinh((psi_n - myFF_coef(7))/myFF_coef(8))

    ! --- Value of F at the edge should be F0
    F_edge = F0
    sqrt_edge =   2.0 * (myFF_0 - myFF_1) * (psi_edge + myFF_coef(1)/2.d0 * psi_edge**2 &
                                                      + myFF_coef(2)/3.d0 * psi_edge**3 &
                                                      + myFF_coef(3)/4.d0 * psi_edge**4 ) * delta_psi &
                + 2.0 * myFF_coef(6) * tanh((psi_edge - myFF_coef(7))/myFF_coef(8)) / 2.d0 * no_delta_psi
    F_constant  = F_edge**2 - sqrt_edge

    ! --- sqrt part
    sqrt_term        = 2.0 * (myFF_0 - myFF_1) * poly        + 2.0 * pert            + F_constant
    dsqrt_term_dpsi  = 2.0 * (myFF_0 - myFF_1) * dpoly_dpsi  + 2.0 * dpert_dpsi 
    dsqrt_term_dpsi2 = 2.0 * (myFF_0 - myFF_1) * dpoly_dpsi2 + 2.0 * dpert_dpsi2
    dsqrt_term_dpsi3 = 2.0 * (myFF_0 - myFF_1) * dpoly_dpsi3 + 2.0 * dpert_dpsi3

    ! --- Profile and derivatives
    prof0           =          sqrt_term**(+0.5)
    dprof0_dpsi     = + 0.5  * sqrt_term**(-0.5) * dsqrt_term_dpsi
    dprof0_dpsi2    = - 0.25 * sqrt_term**(-1.5) * dsqrt_term_dpsi**2 + 0.5  * sqrt_term**(-0.5) * dsqrt_term_dpsi2
    dprof0_dpsi3    = + 0.375* sqrt_term**(-2.5) * dsqrt_term_dpsi**3 &
                      - 0.25 * sqrt_term**(-1.5) * dsqrt_term_dpsi * 2.0 * dsqrt_term_dpsi2 &
                      - 0.25 * sqrt_term**(-1.5) * dsqrt_term_dpsi       * dsqrt_term_dpsi2 &
                      + 0.5  * sqrt_term**(-0.5) * dsqrt_term_dpsi3

    if (F0 .lt. 0.d0) then
      prof0        = - prof0
      dprof0_dpsi  = - dprof0_dpsi
      dprof0_dpsi2 = - dprof0_dpsi2
      dprof0_dpsi3 = - dprof0_dpsi3
    endif

  ! --- use numerical representation.
  else

    ! --- New integrator: stored G = 2 * int_psi_n^edge FF' dpsi_n  on the grid intg_ffprime_x
    ! --- G = (1/dp)(F^2 - F0^2),   dp = psi_bnd - psi_ax,   F0 = F at the edge of the profile
    ! --- intg_ffprime_yX are G and its derivatives in psi_n, so:
    !              Fmid = (1/dp) * ( F^2 - F0^2   )
    !             dFmid =   2    * ( FF'          )
    !            d2Fmid =  2dp   * ((F')^2 + FF'' )
    !            d3Fmid = 2dp^2  * (3F'F'' + FF''')
    if (Fprofile_new_integrator) then

      ! --- Clamp to the grid before the bisection (no extrapolation). Beyond the last point G = 0, ie. F = F0
      psi_c = min( max( psi_n, intg_ffprime_x(1) ), intg_ffprime_x(intg_ffprime_len) )

      ! --- Interpolate G and derivatives to position psi_c by bisections.
      left  = 1
      right = intg_ffprime_len
      do
        if ( right == left + 1 ) exit
        mid = (left + right) / 2
        if ( intg_ffprime_x(mid) >= psi_c ) then
          right = mid
        else
          left = mid
        end if
      end do
      aux1 = (psi_c - intg_ffprime_x(left)) / (intg_ffprime_x(right) - intg_ffprime_x(left))
      aux2 = (1.d0 - aux1)
      Fmid   = intg_ffprime_y0(left) * aux2 + intg_ffprime_y0(right) * aux1
      dFmid  = intg_ffprime_y1(left) * aux2 + intg_ffprime_y1(right) * aux1
      d2Fmid = intg_ffprime_y2(left) * aux2 + intg_ffprime_y2(right) * aux1
      d3Fmid = intg_ffprime_y3(left) * aux2 + intg_ffprime_y3(right) * aux1

      ! --- Free-boundary current feedback: FF' is scaled by current_FB_fact (c_FB). G is linear in FF', and was
      ! --- built at start-up from the unscaled profile, so scale G here: F^2 = F0^2 + c*dp*G. This keeps
      ! --- F and FF' consistent (FF' = F*F' = c*G'/2), so the FF' scaling below is skipped on this path.
      ! ---   numerical FF' : same condition as FFprime and the legacy path
      ! ---   analytic FF'  : FF_0, FF_1 are themselves scaled by c (equilibrium.f90 and import_restart)
      c_FB = current_FB_fact
      if (num_ffprime .and. .not. freeboundary_equil) c_FB = 1.d0

      ! --- F^2 must be positive: otherwise the FF' profile is not physical for this F0 and psi_bnd - psi_axis
      F_squared = F0**2 + c_FB*delta_psi*Fmid
      if (F_squared .le. 0.d0) then
        write(*,*) 'F_profile ERROR: F^2 <= 0 from the integrated FF'' profile'
        write(*,*) '  psi_n, F0, psi_bnd - psi_axis, current_FB_fact, F^2 :', psi_n, F0, delta_psi, c_FB, F_squared
        write(*,*) '  The FF'' profile is not compatible with F0 for this equilibrium. Aborting...'
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      endif

      ! --- Compute with F > 0 (sign flip later if required)
      prof0        = sqrt(F_squared)
      dprof0_dpsi  =  c_FB*dFmid / (2.d0*prof0)
      dprof0_dpsi2 = (c_FB*d2Fmid/(2.d0*delta_psi   ) - dprof0_dpsi**2                ) / prof0
      dprof0_dpsi3 = (c_FB*d3Fmid/(2.d0*delta_psi**2) - 3.d0*dprof0_dpsi*dprof0_dpsi2) / prof0

    ! --- Legacy integrator (or numerical F-profile)
    else
  
      ! --- Interpolate profile and derivatives to position psi_n by bisections.
      left  = 1
      right = num_Fprofile_len
      do
        if ( right == left + 1 ) exit
        mid = (left + right) / 2
        if ( num_Fprofile_x(mid) >= psi_n ) then
          right = mid
        else
          left = mid
        end if
      end do
      aux1 = (psi_n - num_Fprofile_x(left)) / (num_Fprofile_x(right) - num_Fprofile_x(left))
      aux2 = (1. - aux1)
      Fmid   = num_Fprofile_y0(left) * aux2 + num_Fprofile_y0(right) * aux1
      dFmid  = num_Fprofile_y1(left) * aux2 + num_Fprofile_y1(right) * aux1
      d2Fmid = num_Fprofile_y2(left) * aux2 + num_Fprofile_y2(right) * aux1
      d3Fmid = num_Fprofile_y3(left) * aux2 + num_Fprofile_y3(right) * aux1
    
      ! --- When using numerical F-profile, no need to denormalise
      if (num_Fprofile) then
        prof0        = Fmid
        dprof0_dpsi  = dFmid
        dprof0_dpsi2 = d2Fmid
        dprof0_dpsi3 = d3Fmid
      ! --- It's not F' that we integrate in the routine "integrate_F_profile"
      ! --- It's (F^2)', and therefore the denormalisation is not just a matter of a factor delta_psi
      else
        if (F0 .lt. 0.d0) Fmid   = - Fmid  
        if (F0 .lt. 0.d0) dFmid  = - dFmid 
        if (F0 .lt. 0.d0) d2Fmid = - d2Fmid
        if (F0 .lt. 0.d0) d3Fmid = - d3Fmid
        prof0        = + ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(+0.5)
        dprof0_dpsi  = + ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(-0.5) * (Fmid * dFmid)
        dprof0_dpsi2 = - ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(-1.5) * (Fmid * dFmid)**2 &
                       + ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(-0.5) * (dFmid**2 + Fmid * d2Fmid) / delta_psi
        dprof0_dpsi3 = + 3 * ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(-2.5) * (Fmid * dFmid)**3 &
                       - ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(-1.5) * ( (2 * d2Fmid * dFmid * Fmid**2) + 2 * (dFmid**3 * Fmid)) / delta_psi &
                       - ( delta_psi * (Fmid**2 - F0**2) + F0**2 )**(-1.5) * ((dFmid**3) * Fmid + d2Fmid * dFmid * Fmid**2) / delta_psi &
                       + ( delta_psi * (Fmid**2 - F0**2) + F0**2 ) ** (-0.5) * ( (3 * dFmid * d2Fmid) + (Fmid * d3Fmid) ) / (delta_psi)**2
      endif
    endif

    ! --- Both the new and legacy integrator give positive F (due to sqrt)
    ! --- We thus change sign of F if F0<0 (not true for reading f directly from file)
    if (F0 .lt. 0.d0 .and. .not. num_Fprofile) then
      prof0        = - prof0
      dprof0_dpsi  = - dprof0_dpsi
      dprof0_dpsi2 = - dprof0_dpsi2
      dprof0_dpsi3 = - dprof0_dpsi3
    endif

  endif ! end of numerical profile




  ! --- Save F-profile
  F_prof    = + prof0
  dF_dpsi   = + dprof0_dpsi
  dF_dpsi2  = + dprof0_dpsi2
  dF_dpsi3  = + dprof0_dpsi3

  ! --- Save FF'-profile
  FFprime_prof = F_prof * dF_dpsi
  dFF_dpsi     = dF_dpsi * dF_dpsi + F_prof * dF_dpsi2
  dFF_dpsi2    = 3.0 * dF_dpsi * dF_dpsi2 + F_prof * dF_dpsi3
  dFF_dz       = 0.d0
  dFF_dz2      = 0.d0
  dFF_dpsi_dz  = 0.d0


  ! --- Cut-off at plasma edge
  if (force_analytical) then 
    sig_F       = myFF_coef(4)
    psi_barrier = myFF_coef(5)

    psi_star  = (psi_n-psi_barrier)/sig_F
    psi_star  = min( max( psi_star, -40.d0), 40.d0) ! avoid floating-point exceptions

    tanh2   = tanh(psi_star)
    cosh3   = cosh(psi_star)

    atn   = (0.5d0 - 0.5d0*tanh2)
    datn  = -0.5d0/cosh3**2 / sig_F
    d2atn =  1.0d0/cosh3**2 / sig_F**2 * tanh2

    F_prof     = F_edge + (F_prof - F_edge) * atn
    dF_dpsi    = dF_dpsi                    * atn + (F_prof - F_edge) *   datn
    dF_dpsi2   = dF_dpsi2                   * atn + (F_prof - F_edge) *   d2atn + 2.0 * dF_dpsi * datn

    FFprime_prof = FFprime_prof * atn
    dFF_dpsi     = dFF_dpsi     * atn + FFprime_prof * datn
    dFF_dpsi2    = dFF_dpsi2    * atn + FFprime_prof * d2atn + 2.0 * dFF_dpsi * datn
  endif



  ! --- Cut-off at X-points
  if ( xpoint2 ) then

    sigz = 0.1d0

    if (xcase2 .eq. LOWER_XPOINT) then
      atn_z_u   = 1.d0
      datn_z_u  = 0.d0
      d2atn_z_u = 0.d0
    else
      Z_star_u  = (Z-Z_xpoint(2))/sigz
      Z_star_u  = min( max( Z_star_u, -40.d0), 40.d0) ! avoid floating-point exceptions
      
      tanh2_u   = tanh(Z_star_u)
      cosh3_u   = cosh(Z_star_u)
      
      atn_z_u   = (0.5d0 - 0.5d0*tanh2_u)
      datn_z_u  = -0.5d0/cosh3_u**2 / sigz
      d2atn_z_u =  1.0d0/cosh3_u**2 / sigz**2 * tanh2_u
    endif

    if (xcase2 .eq. UPPER_XPOINT) then
      atn_z   = 1.d0
      datn_z  = 0.d0
      d2atn_z = 0.d0
    else
      Z_star  = (Z_xpoint(1)-Z)/sigz
      Z_star  = min( max( Z_star, -40.d0), 40.d0) ! avoid floating-point exceptions
      
      tanh2   = tanh(Z_star)
      cosh3   = cosh(Z_star)
      
      atn_z   = (0.5d0 - 0.5d0*tanh2)
      datn_z  =  0.5d0/cosh3**2   / sigz
      d2atn_z =  1.0d0/cosh3**2   / sigz**2 * tanh2
    endif 

    F_prof     = F_edge + (F_prof - F_edge) *    atn_z * atn_z_u
    dF_dpsi    = dF_dpsi                    *    atn_z * atn_z_u
    dF_dpsi2   = dF_dpsi2                   *    atn_z * atn_z_u
    dF_dz      = (F_prof - F_edge)          * ( datn_z * atn_z_u +         atn_z * datn_z_u)
    dF_dz2     = (F_prof - F_edge)          * (d2atn_z * atn_z_u + 2.d0 * datn_z * datn_z_u  +  atn_z * d2atn_z_u)
    dF_dpsi_dz = dF_dpsi                    * ( datn_z * atn_z_u +         atn_z * datn_z_u)

    FFprime_prof = FFprime_prof *    atn_z * atn_z_u
    dFF_dpsi     = dFF_dpsi     *    atn_z * atn_z_u
    dFF_dpsi2    = dFF_dpsi2    *    atn_z * atn_z_u
    dFF_dz       = FFprime_prof * ( datn_z * atn_z_u +         atn_z * datn_z_u)
    dFF_dz2      = FFprime_prof * (d2atn_z * atn_z_u + 2.d0 * datn_z * datn_z_u  +  atn_z * d2atn_z_u) 
    dFF_dpsi_dz  = dFF_dpsi     * ( datn_z * atn_z_u +         atn_z * datn_z_u)

  endif

  ! --- Legacy integrator only: the new integrator already applies current_FB_fact to F (and hence FF') above
  if (freeboundary_equil .and. num_ffprime .and. (.not. Fprofile_new_integrator)) then
     !if the ffprime profile is given in a file and freeboundary equilibrium is on,
     !the full profile is multiplied by a factor in order to iterate to a given current   
     FFprime_prof  = FFprime_prof  * current_FB_fact
     dFF_dpsi      = dFF_dpsi      * current_FB_fact
     dFF_dpsi2     = dFF_dpsi2     * current_FB_fact
     dFF_dz        = dFF_dz        * current_FB_fact
     dFF_dz2       = dFF_dz2       * current_FB_fact
     dFF_dpsi_dz   = dFF_dpsi_dz   * current_FB_fact
  
  end if

  ! --- Legacy integrator only. The new integrator integrates the
  ! --- full FF' (including FF_1), so FF' = F*F' already and nothing must be added.
  if (.not. Fprofile_new_integrator) FFprime_prof = FFprime_prof + FF_1

  return
end subroutine F_profile




! --- LEGACY. Newer method in subroutine integrate_ffprime()
! --- This routine integrates the FFprime numerically.
subroutine integrate_F_profile()

  use phys_module, only: xpoint, F0, FF_0, FF_1, FF_coef, n_Fprofile_internal, Fprofile_internal, Fprofile_psi_max, num_ffprime
  use mpi_mod,     only: MPI_COMM_WORLD

  implicit none
  
  ! --- Internal variables
  integer :: i_prof, j, j_prev, i_step, n_integral, n_integral_max, stay_safe, ierr
  real*8  :: no_delta_psi, delta_psi
  real*8  :: integral, integrand, dx, step, step_min, step_max, psi
  real*8  :: FFprime_now, FFprime_prev, FFprime_mid
  real*8  :: psi_edge, F_edge, psi_star, psi_mid, psi_prev
  real*8  :: diff, reference, quad_tol_min, quad_tol_max
  real*8  :: Z_fake, Z_xpoint_fake(2),  psi_axis_fake, psi_bnd_fake
  real*8  :: ff2,ff3,ff4,ff5,ff6
  real*8, allocatable  :: integral_large(:), psi_large(:)

  ! --- Because when we integrate the F-profile, we don't know the plasma yet...
  Z_fake        = 0.d0
  Z_xpoint_fake = 0.d0
  psi_axis_fake = 0.d0
  psi_bnd_fake  = 1.d0

  if ( (FF_coef(9) .ne. 1.d0) .and. (.not. num_ffprime) ) then
    write(*,*)'Full-MHD Warning!!! You have to use a denormalised edge perturbation for your'
    write(*,*)'                    FFprime, or use a numerical FFprime !!!'
    write(*,*)'                    ie. FF_coef(9) should be set to 1.d0, and FF_coef(6)'
    write(*,*)'                    should be denormalised as '
    write(*,*)'                    FF_coef(6) = FF_coef(6) / (psi_bnd-psi_axis)...'
    write(*,*)'                    where psi_axis and psi_bnd have been calculated from'
    write(*,*)'                    the Grad-Shafranov with Reduced-MHD'
    write(*,*)'                    Aborting...'
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  endif

  ! --- The equilibrium psi amplitude
  delta_psi = (psi_bnd_fake - psi_axis_fake)
  no_delta_psi = 1.d0
  if (FF_coef(9) .eq. 1.d0) no_delta_psi = delta_psi

  ! --- The cutoff of the FFprime at the edge is traditionally the tanh at FF_coef(5), not at psi_n=1.0
  ! --- However, F needs to be F0 outside the plasma, so we take a point far away.
  ! --- To keep safe, for limiter plasma, the user might have non-zero FF' outside psi_n=1.0, because we
  ! --- simply don't solve this, so in this case, we use psi_n=1.0
  psi_edge  = 1.0
  if (xpoint) psi_edge  = max(1.0,FF_coef(5) + 2.0 * FF_coef(4))

  ! --- We need an idea of the amplitude of the FFprime (for the adaptive int-step)
  psi = 0.0
  call FFprime(.false.,0,Z_fake,Z_xpoint_fake,psi,     psi_axis_fake, psi_bnd_fake, FFprime_now, ff2,ff3,ff4,ff5,ff6, .false.)
  call FFprime(.false.,0,Z_fake,Z_xpoint_fake,psi_edge,psi_axis_fake, psi_bnd_fake, FFprime_prev,ff2,ff3,ff4,ff5,ff6, .false.)
  FFprime_now  = -FFprime_now
  FFprime_prev = -FFprime_prev
  reference = abs(FFprime_now - FFprime_prev)
  reference = max(reference, 1.d-3)

  ! --- Compute initial FFprime
  psi  = 0.d0
  call FFprime(.false.,0,Z_fake,Z_xpoint_fake,psi,psi_axis_fake, psi_bnd_fake, FFprime_prev,ff2,ff3,ff4,ff5,ff6, .false.)
  FFprime_prev = -FFprime_prev
  
  ! --- We start the integral at the plasma core, where F should be close to F0
  ! --- Note: we correct the F-profile integration constant at the end, this starting point really doesn't matter...
  integral = F0**2

  ! --- The steps for integration. Assume the full profile will be as large as minimal step
  step     = 1.d-6
  step_min = 1.d-7
  step_max = 1.d-3
  n_integral_max = int(2*psi_edge/step_min)
  allocate(integral_large(n_integral_max))
  allocate(psi_large(n_integral_max))
  integral_large = 0.d0

  ! --- Tollerance to deviate from straight line
  quad_tol_min = 1.d-6
  quad_tol_max = 0.005 ! 0.5% of FFprime amplitude should be enough...

  ! --- Start integral
  psi_prev = 0.d0
  psi      = 0.d0
  i_step   = 0
  stay_safe= 0
  do while (.true.)
  
    ! --- Make sure we are not in an infinite loop...
    stay_safe = stay_safe + 1
    if (stay_safe .gt. 10*n_integral_max) then
      write(*,*)'Warning! F-profile integration stuck in infinite loop!'
      call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    endif
    
    ! --- New step (we go from 0.0 to ~1.0)
    if (psi+step .gt. psi_edge) then
      step = psi_edge - psi
      psi  = psi_edge
    else
      psi  = psi + step
    endif
    
    ! --- Middle of step
    psi_mid = psi - 0.5*step
    
    ! --- FFprime at this psi and at mid-point
    call FFprime(.false.,0,Z_fake,Z_xpoint_fake,psi,     psi_axis_fake, psi_bnd_fake, FFprime_now, ff2,ff3,ff4,ff5,ff6, .false.)
    call FFprime(.false.,0,Z_fake,Z_xpoint_fake,psi_mid, psi_axis_fake, psi_bnd_fake, FFprime_mid, ff2,ff3,ff4,ff5,ff6, .false.)
    FFprime_now = -FFprime_now
    FFprime_mid = -FFprime_mid
    
    ! --- Check error from straight line
    if (psi .lt. psi_edge) then
      diff = abs(FFprime_mid - (FFprime_now+FFprime_prev)/2.0)
      if (diff / reference .gt. quad_tol_max) then
        if (step / 2.0 .ge. step_min) then ! this is our threshold, otherwise continue...
          step = step / 2.0
          psi = psi_prev
          cycle
        endif
      endif
      if (diff / reference .lt. quad_tol_min) then
        if (step * 2.0 .le. step_max) then ! this is our threshold, otherwise continue...
          step = step * 2.0
          psi = psi_prev
          cycle
        endif
      endif
    endif
    
    ! --- Take the contribution (factor two because FF' = 1/2(F**2)' )
    integrand = 2.0 * FFprime_mid
    dx        = step * delta_psi
    integral  = integral + integrand * dx
    
    ! --- Check n_step
    i_step = i_step + 1
    if (i_step .eq. n_integral_max) then
      write(*,*)'Warning! F-profile not fully integrated!'
      exit
    endif
    
    ! --- Save profile
    psi_large(i_step)      = psi
    integral_large(i_step) = integral
    psi_prev = psi
    FFprime_prev = FFprime_now
    
    if (psi .eq. psi_edge) exit
    
  enddo
  n_integral = i_step
  
  ! --- WARNING! THIS IS WHERE WE DECIDE THE F-profile OFFSET! TO BE DISCUSSED/DECIDED!!!
  ! --- Correct the offset to get F0 at the plasma edge (or at the core?)
  diff = F0**2 - integral_large(n_integral)
  integral_large = integral_large + diff
    
  ! --- Squared root profile (because FF' = 1/2(F**2)' )
  integral_large(1:n_integral) = integral_large(1:n_integral)**0.5
  
  ! --- With refined profile, interpolate n_Fprofile_internal on interval psi_n=[0.0,Fprofile_psi_max]
  j_prev = 2
  do i_prof = 1,n_Fprofile_internal
    psi = Fprofile_psi_max * real(i_prof-1)/real(n_Fprofile_internal-1)
    if (psi .le. psi_large(n_integral)) then
      do j=j_prev,n_integral
        if (psi_large(j) .gt. psi) then
          j_prev = j
          diff = (psi_large(j)-psi) / (psi_large(j)-psi_large(j-1))
          Fprofile_internal(i_prof) = integral_large(j) + (integral_large(j-1)-integral_large(j)) * diff
          exit
        endif
      enddo
    else ! outside plasma, F is just constant
      Fprofile_internal(i_prof) = integral_large(n_integral)
    endif
  enddo
  
  ! --- Correct the sign of F-profile depending on F0
  if (F0 .lt. 0.d0) Fprofile_internal = - Fprofile_internal
  
  deallocate(integral_large)
  deallocate(psi_large)
  
  return
  
end subroutine integrate_F_profile



! --- Builds the integrated FF' profile G for the new integrator, on its own psi_n grid (intg_ffprime_x):
! ---   numerical FF' : the grid of the ffprime file
! ---   analytic FF'  : n_intg_ffprime_analytic points on [0, psi_edge], sampled with FFprime (as legacy integrator)
! --- Fills intg_ffprime_len, intg_ffprime_x and intg_ffprime_y0..y3 (G and its derivatives in psi_n)
subroutine build_intg_ffprime()

  use phys_module, only: xpoint, FF_1, FF_coef, num_ffprime, num_ffprime_len, num_ffprime_x, num_ffprime_y0
  use phys_module, only: n_intg_ffprime_analytic, intg_ffprime_len, intg_ffprime_x
  use phys_module, only: intg_ffprime_y0, intg_ffprime_y1, intg_ffprime_y2, intg_ffprime_y3
  use tr_module,   only: tr_allocate, CAT_GRID
  use profiles,    only: derivProf
  use mpi_mod,     only: MPI_COMM_WORLD

  implicit none

  !> internal vars
  integer             :: i, ierr
  real*8, allocatable :: ffp_full(:)
  real*8              :: psi_edge, d1, d2, d_unused(3)

  ! --- Size of the integrated profile: file grid, or fixed fine grid for the analytic profile
  if (num_ffprime) then
    intg_ffprime_len = num_ffprime_len
  else
    intg_ffprime_len = n_intg_ffprime_analytic
  endif
  if ( allocated(intg_ffprime_x ) ) deallocate( intg_ffprime_x  )
  if ( allocated(intg_ffprime_y0) ) deallocate( intg_ffprime_y0 )
  if ( allocated(intg_ffprime_y1) ) deallocate( intg_ffprime_y1 )
  if ( allocated(intg_ffprime_y2) ) deallocate( intg_ffprime_y2 )
  if ( allocated(intg_ffprime_y3) ) deallocate( intg_ffprime_y3 )
  call tr_allocate(intg_ffprime_x ,1,intg_ffprime_len,"intg_ffprime_x" ,CAT_GRID)
  call tr_allocate(intg_ffprime_y0,1,intg_ffprime_len,"intg_ffprime_y0",CAT_GRID)
  call tr_allocate(intg_ffprime_y1,1,intg_ffprime_len,"intg_ffprime_y1",CAT_GRID)
  call tr_allocate(intg_ffprime_y2,1,intg_ffprime_len,"intg_ffprime_y2",CAT_GRID)
  call tr_allocate(intg_ffprime_y3,1,intg_ffprime_len,"intg_ffprime_y3",CAT_GRID)
  allocate(ffp_full(intg_ffprime_len))

  ! --- Numerical FF' from file. num_ffprime_y0 had FF_1 subtracted on reading: add it back
  if (num_ffprime) then
    intg_ffprime_x = num_ffprime_x
    ffp_full       = num_ffprime_y0 + FF_1
    call integrate_ffprime(intg_ffprime_x, ffp_full, intg_ffprime_len, intg_ffprime_y0)
    !> First deriv of G is exactly -2 * FF'(psi_n), use derivProf for higher derivs
    intg_ffprime_y1 = -2.d0 * ffp_full
    call derivProf(intg_ffprime_x, intg_ffprime_y1, intg_ffprime_len, intg_ffprime_y2)
    call derivProf(intg_ffprime_x, intg_ffprime_y2, intg_ffprime_len, intg_ffprime_y3)

  ! --- Analytic FF': same requirement on FF_coef(9) as the legacy integrator
  else
    if (FF_coef(9) .ne. 1.d0) then
      write(*,*)'Full-MHD: the FF'' integrator with an analytic FF'' needs a denormalised'
      write(*,*)'          edge perturbation, ie. FF_coef(9) = 1.d0 and'
      write(*,*)'          FF_coef(6) = FF_coef(6) / (psi_bnd-psi_axis). Aborting...'
      call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    endif
    ! --- Sample to where FF' has vanished, F = F0 beyond this point (as legacy integrator)
    psi_edge = 1.d0
    if (xpoint) psi_edge = max(1.d0, FF_coef(5) + 2.d0*FF_coef(4))
    ! --- FFprime with psi_axis = 0, psi_bnd = 1: d/dpsi = d/dpsi_n. Returns full FF' (FF_1 included)
    do i = 1, intg_ffprime_len
      intg_ffprime_x(i) = psi_edge * dble(i-1) / dble(intg_ffprime_len-1)
      call FFprime(.false., 0, 0.d0, [0.d0, 0.d0], intg_ffprime_x(i), 0.d0, 1.d0, &
                   ffp_full(i), d1, d_unused(1), d2, d_unused(2), d_unused(3), .false.)
      !> Exact derivatives of G = 2 int_psi_n^edge FF' : G' = -2 FF', G'' = -2 (FF')', G''' = -2 (FF')''
      intg_ffprime_y1(i) = -2.d0 * ffp_full(i)
      intg_ffprime_y2(i) = -2.d0 * d1
      intg_ffprime_y3(i) = -2.d0 * d2
    enddo
    call integrate_ffprime(intg_ffprime_x, ffp_full, intg_ffprime_len, intg_ffprime_y0)
  endif
  deallocate(ffp_full)

endsubroutine build_intg_ffprime



! --- Newer ffprime integrator
! --- This method integrates G = 2 * int(FF' dpsi_n) = 1/dpsi (F^2(1) - F^2(psi))
! --- problem is dpsi = psi_bnd - psi_ax is not known before GS solve is finished
! --- Solution here is to store G directly, then apply dpsi normalisation in the F_profile routine.
! --- Previously sqrt(G) was stored, but without the correct dpsi normalisation applied one may have G<0 and therefore internal prof is NaN.
! --- G<0 can be physical, so this way we have a more general algorithm that avoids internally stored NaNs
! --- Integrates the profile on the grid it is given on: the ffprime file grid, or the analytic profile sampled
! --- on a fine grid (see build_intg_ffprime). G is anchored to zero at the last grid point, ie. F = F0 there.
! ---   x(n) : psi_n grid (increasing)
! ---   y(n) : FULL FF' profile (JOREK sign convention, FF_1 included)
! ---   G(n) : output, G = 2 * int_x^x(n) FF' dpsi_n  (eg. intg_ffprime_y0)
subroutine integrate_ffprime(x, y, n, G)

  implicit none
  !> i/o vars
  integer, intent(in)  :: n
  real*8,  intent(in)  :: x(n), y(n)
  real*8,  intent(out) :: G(n)

  !> internal vars
  integer :: i

  !> Anchor at the edge, then trapezium rule backwards to the axis (factor 1/2 absorbed: G = 2 * int)
  G(n) = 0.d0
  do i = n - 1, 1, -1
    G(i) = G(i+1) + (y(i+1) + y(i)) * (x(i+1) - x(i))
  enddo
endsubroutine integrate_ffprime



! --- This routine checks that the numerically integrated F-profile is coherent with the input FFprime
subroutine check_F_profile_accuracy()

  use phys_module, only: n_Fprofile_internal, Fprofile_internal, Fprofile_psi_max, Fprofile_tolerance
  use mpi_mod,     only: MPI_COMM_WORLD

  implicit none

  ! --- Internal variables
  integer :: i_prof, n_prof_core, ierr
  real*8  :: psi, psi_n(n_Fprofile_internal)
  real*8  :: iff1(n_Fprofile_internal),ff1(n_Fprofile_internal),ff2,ff3,ff4,ff5,ff6
  real*8  :: Z_fake, Z_xpoint_fake(2)
  real*8  :: psi_axis_fake, psi_bnd_fake
  real*8  :: accumulated_error, accumulated_profile, diff_average_percent

  Z_fake        = 0.d0
  Z_xpoint_fake = 0.d0
  psi_axis_fake = 0.d0
  psi_bnd_fake  = 1.d0

  accumulated_error   = 0.d0
  accumulated_profile = 0.d0
  n_prof_core         = 0
  ff1                 = 0.d0
  iff1                = 0.d0
  do i_prof = 1,n_Fprofile_internal
    psi_n(i_prof) = Fprofile_psi_max * real(i_prof-1)/real(n_Fprofile_internal-1)
    if (psi_n(i_prof) .gt. 1.01) cycle ! count just the core (outside, FFprime should be zero)
    psi   = psi_n(i_prof)
    call FFprime  (.false.,0,Z_fake,Z_xpoint_fake,psi,psi_axis_fake, psi_bnd_fake,  ff1(i_prof),ff2,ff3,ff4,ff5,ff6, .false.)
    call FFprime  (.false.,0,Z_fake,Z_xpoint_fake,psi,psi_axis_fake, psi_bnd_fake, iff1(i_prof),ff2,ff3,ff4,ff5,ff6, .true.)
    accumulated_error   = accumulated_error   + abs(ff1(i_prof)-iff1(i_prof))
    accumulated_profile = accumulated_profile + abs(ff1(i_prof))
    n_prof_core = n_prof_core + 1 ! count just the core (outside, FFprime should be zero)
  enddo
  accumulated_error    = accumulated_error   / real(n_prof_core)
  accumulated_profile  = accumulated_profile / real(n_prof_core)
  diff_average_percent = 100.0*accumulated_error/accumulated_profile


  if (diff_average_percent .gt. Fprofile_tolerance) then
    write(*,*)'*** WARNING ***'
    write(*,*)'The FFprime could not be integrated accurately. Aborting...'
    write(*,*)'Error on profile: psi_norm, input-FFprime, FFprime (from integrated F-profile), error'
    do i_prof = 1,n_Fprofile_internal
      write(*,'(A,4e15.7)')'error on profile:',psi_n(i_prof),ff1(i_prof),iff1(i_prof),abs(ff1(i_prof)-iff1(i_prof))
    enddo
    write(*,'(A,1e15.7)')'averaged error (%):',diff_average_percent
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  endif

  return
end subroutine check_F_profile_accuracy



! --- Calculates error up to 4th order for trapezium integration for ffprime.
! ---  Replaces check_F_profile on the new integrator path. Since with this integrator
! ---  we have the calculated FF' as F*F'_calc = c*G'/2, but we set G' to be exactly -2*FF'_input
! ---  so this test would alwayas pass. Instead we check accuracy of the integration on the provided grid
! ---        2*integral(y dx) = Sum{h(y_i+y_i+1) - h^2/6(y'_i+1 - y'_i)} + O(h^5);   h = x_i+1 - x_i
! ---  where the first term in the sum above is the regular trapezium rule. We calculate the second term
! ---  and compare the maximum cumulated error to the max value of G.
! ---  Note : G here is integrated FF', and y2 is the second deriv of G, so -2 * first deriv of (FF') and is thus
! ---  -2 * the required y' in the above formula. Just notational in the subroutine below.
function intg_ffprime_error_percent(x, y2, G, n) result(err_percent)

  implicit none
  integer, intent(in) :: n
  real*8,  intent(in) :: x(n), y2(n), G(n)
  real*8              :: err_percent

  integer :: i
  real*8  :: h, err, err_max, G_max

  err     = 0.d0
  err_max = 0.d0
  do i = n - 1, 1, -1
    h       = x(i+1) - x(i)
    err     = err + h**2 / 12.d0 * (y2(i+1) - y2(i))
    err_max = max(err_max, abs(err))
  enddo

  G_max = maxval(abs(G))
  if (G_max .gt. 0.d0) then
    err_percent = 100.d0 * err_max / G_max
  else
    err_percent = 0.d0
  endif

end function intg_ffprime_error_percent



! --- Aborts if the integrated FF' profile is not accurate enough (same tolerance as legacy check)
! --- Wrapper on the subroutine above, as we want to use above in unit tests. This just gets correct
! --- arrays from phys_module and passes to intg_ffrpime_error_percent
subroutine check_intg_ffprime_accuracy()

  use phys_module, only: intg_ffprime_len, intg_ffprime_x, intg_ffprime_y0, intg_ffprime_y2, Fprofile_tolerance
  use mpi_mod,     only: MPI_COMM_WORLD

  implicit none
  integer :: ierr
  real*8  :: err_percent

  err_percent = intg_ffprime_error_percent(intg_ffprime_x, intg_ffprime_y2, intg_ffprime_y0, intg_ffprime_len)

  if (err_percent .gt. Fprofile_tolerance) then
    write(*,*)'*** WARNING ***'
    write(*,*)'The FFprime could not be integrated accurately (new integrator). Aborting...'
    write(*,'(A,1e15.7,A,1e15.7)')' estimated max error on G (%):', err_percent, '  tolerance (%):', Fprofile_tolerance
    write(*,*)'Refine the grid of the ffprime file (or n_intg_ffprime_analytic for an analytic FF'').'
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  endif

end subroutine check_intg_ffprime_accuracy



! --- Writes the F-profile of the converged equilibrium to 'F_profile.dat' (works for both integrators).
! --- F needs psi_bnd - psi_axis and current_FB_fact, so this can only be called after the GS solve.
! --- Also writes FF' rebuilt from F next to the input FF' (both in JOREK's sign convention), to compare them.
! --- Evaluated without X-point/Z dependence (xpoint = .false., Z = 0), ie. the 1D profile in psi_n.
subroutine write_F_profile(psi_axis, psi_bnd, Z_xpoint)

  use vacuum, only: current_FB_fact

  implicit none
  !> i/o vars
  real*8, intent(in) :: psi_axis, psi_bnd, Z_xpoint(2)

  !> internal vars
  integer, parameter :: n_out = 201, file_unit = 433
  real*8,  parameter :: psi_n_max = 1.2d0
  integer :: i
  real*8  :: psi_n, psi, F, dF_dpsi, FFp_from_F, FFp_input, d(10)

  open(file_unit, file='F_profile.dat', action='write', status='replace')
  write(file_unit,'(A)') '# psi_n | F | dF/dpsi | FF'' (from F) | FF'' (input*c_FB_fact) | current_FB_fact'
  do i = 1, n_out
    psi_n = psi_n_max * dble(i-1) / dble(n_out-1)
    psi   = psi_axis + psi_n * (psi_bnd - psi_axis)
    call F_profile(.false., 0, 0.d0, Z_xpoint, psi, psi_axis, psi_bnd, &
                   F, dF_dpsi, d(1), d(2), d(3), d(4), d(5), d(6), d(7), d(8), d(9), d(10))
    !> Calculates from F profile
    call FFprime(.false., 0, 0.d0, Z_xpoint, psi, psi_axis, psi_bnd, &
                 FFp_from_F, d(1), d(2), d(3), d(4), d(5), .true.)
    !> Interpolates internally stored ffprime (equal to input unless FreeBoundary, then scaled by current_FB_fact)
    call FFprime(.false., 0, 0.d0, Z_xpoint, psi, psi_axis, psi_bnd, &
                 FFp_input,  d(1), d(2), d(3), d(4), d(5), .false.)
    write(file_unit,'(6es18.9)') psi_n, F, dF_dpsi, FFp_from_F, FFp_input, current_FB_fact
  enddo
  close(file_unit)

end subroutine write_F_profile



end module mod_F_profile
