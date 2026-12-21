!> Initialise input parameters and read the input namelist
subroutine initialise_parameters(my_id, filename)

use tr_module
use phys_module
use vacuum
use pellet_module
use live_data
use mod_nml_history, only: nml_history_open, nml_history_unit, nml_history_capture

implicit none

! --- Routine parameters
integer,                      intent(in) :: my_id
character(len=*),             intent(in) :: filename
real*8 :: vacuum_fraction, b_over_a, a_over_b

integer :: ierr,err,i
! --- Namelist with input parameters.                                                                                                                        
namelist /in1/  tstep, nstep, tstep_n, nstep_n,                     &
                rst_hdf5, rst_hdf5_version, keep_current_prof,      &
                eta, visco, visco_par,                              &
                restart, rst_format, regrid, bootstrap, write_ps,   &
                bootstrap_psin_cutoff,                              &
                regrid_from_rz, force_horizontal_Xline,             &
                fix_axis_nodes,                                     &
                n_R, n_Z, n_radial, n_pol, n_tht, n_flux,           &
                n_open, n_private, n_leg, n_leg_out, n_ext,         &
                n_outer, n_inner, n_up_priv, n_up_leg, n_up_leg_out,&
                n_tht_equidistant,                                  &
                psi_axis_init, XR_r, SIG_r, XR_tht, SIG_tht,        &
                xr_closed,                                          &
                SIG_closed, SIG_open, SIG_private, SIG_theta,       &
                SIG_leg_0, SIG_leg_1, dPSI_open, dPSI_private,      &
                SIG_up_leg_0, SIG_up_leg_1, SIG_up_priv,            &
                SIG_outer, SIG_inner, SIG_theta_up,                 &
                dPSI_outer, dPSI_inner, dPSI_up_priv,               &
                nout, nout_projection, nout_particles,              &
                xr1, sig1, xr2, sig2,                               &
                R_begin, R_end, Z_begin, Z_end,                     &
                R_geo, Z_geo, amin, mf, fbnd, fpsi, mode,           &
                R_boundary, Z_boundary, psi_boundary, n_boundary,   &
                n_pfc, manipulate_psi_map,                          &
                Rmin_pfc, Rmax_pfc, Zmin_pfc, Zmax_pfc, current_pfc,&
                grid_to_wall, RZ_grid_inside_wall, eqdsk_psi_fact,  &
                RZ_grid_jump_thres,                                 &
                n_wall_blocks, n_ext_block,                         &
                n_block_points_left,  n_block_points_right,         &
                R_block_points_left,  R_block_points_right,         &
                Z_block_points_left,  Z_block_points_right,         &
                use_simple_bnd_types,                               &
                tokamak_device, gamma_i_stangeby, gamma_sheath_e,   &
                F0,gamma_sheath_i,gamma_e_stangeby,                 &
                mach_one_bnd_integral, Vpar_smoothing,              &
                Vpar_smoothing_coef, density_reflection,            &
                zjz_0, zjz_1, zj_coef,                              &
                rho_0, rho_1, rho_coef,                             &
                Ti_0,  Ti_1,  Ti_coef,                              &
                Te_0,  Te_1,  Te_coef,                              &
                FF_0,  FF_1,  FF_coef,                              &
                ZK_i_par, ZK_e_par, ZK_par_max, Wdia,               &
                ZK_i_perp, ZK_e_perp, D_par, D_perp, D_perp_imp,    &
                particlesource, heatsource_i, heatsource_e, tauIC,  &
                eta_num, visco_num, visco_par_num, D_perp_num,      &
                ZK_perp_num, Dn_perp_num, D_par_imp,                &
                pellet_amplitude, pellet_R, pellet_Z, pellet_phi,   &
                pellet_radius, pellet_sig, pellet_length,           &
                pellet_psi, pellet_delta_psi, pellet_density,       &
                pellet_velocity_R, pellet_velocity_Z,               &
                central_density, central_mass,                      &
                pellet_particles, use_pellet,                       &
                ellip,tria_u,tria_l,quad_u,quad_l,                  &
                xampl,xwidth,xsig,xtheta,xshift,xleft, xpoint,      &
                xcase, D_perp_file, ZK_i_perp_file, ZK_e_perp_file, &
                rho_file, T_file, Ti_file, Te_file, ffprime_file,   &
                forceSDN,                                           &
                normalized_velocity_profile, SDN_threshold,         &
                freeboundary_equil, freeboundary,  freeb_change_indices, &
                resistive_wall,                                     &
                wall_resistivity, wall_resistivity_fact,            &
                bc_natural_open, rot_file, D_perp_imp_file,         &
                NEO, neo_file, aki_neo_const, amu_neo_const,        &
                use_mumps_eq, use_pastix_eq, use_strumpack_eq,      &
                use_mumps_prj, use_pastix_prj, use_strumpack_prj,   &
                use_mumps, mumps_ordering,                          &
                use_BLR_compression, epsilon_BLR, just_in_time_BLR, &
                use_pastix, use_wsmp, n_tor_fft_thresh,             &
                refinement, force_central_node,                     &
                fix_axis_nodes, use_strumpack,                      &
                adaptive_time, equil, bench_without_plot,           &
                eta_T_dependent, visco_T_dependent, T_max_visco,    &
                eta_num_T_dependent, visco_num_T_dependent,         &
                zkpar_T_dependent, T_max_eta, T_max_eta_ohm,        & 
                heatsource_psin, heatsource_sig,                    &
                particlesource_psin, particlesource_sig,            &
                edgeparticlesource, edgeparticlesource_psin,        &
                edgeparticlesource_sig,                             &
                particlesource_gauss, heatsource_gauss,             &
                neutral_line_source,                                &
                neutral_line_R_start, neutral_line_Z_start,         &
                neutral_line_R_end,   neutral_line_Z_end,           &
                heatsource_gauss_psin, heatsource_gauss_sig,        &
                particlesource_gauss_psin, particlesource_gauss_sig,&
                produce_live_data, gmres, gmres_max_iter,           &
                gmres_m, gmres_4, gmres_tol, iter_precon,           &
                tgnum,  pastix_pivot, max_steps_noUpdate,           &
                keep_n0_const, linear_run, export_for_nemec,        &
                V_0,V_1,V_coef, output_bnd_elements,                &
                n_limiter, R_limiter, Z_limiter,                    &
                first_target_point, last_target_point,              &
                R_Z_psi_bnd_file, wall_file,time_evol_scheme,       &
                spi_tor_rot, tor_frequency, spi_num_vol,            &
                ZK_e_par_neg_thresh, ZK_i_par_neg_thresh,           &
                corr_neg_temp_coef, corr_neg_dens_coef,             &
                D_prof_neg, ZK_i_prof_neg, ZK_i_par_neg,            &
                ZK_e_prof_neg, ZK_e_par_neg,                        &
                D_prof_neg_thresh, ZK_e_prof_neg_thresh, T_min,     &
                D_prof_imp_neg_thresh, D_prof_tot_neg_thresh,       &
                T_min_neg,rho_min_neg,                              &
                ne_SI_min, Te_eV_min, rn0_min, ZK_i_prof_neg_thresh,&
                D_imp_extra_R, D_imp_extra_Z, D_imp_extra_p,        &
                D_imp_extra_neg, D_imp_extra_neg_thresh,            &
                imp_reflection, neutral_reflection, rho_min,        &
                ns_deltaphi, ns_delta_minor_rad, ksi_ion, spi_rnd_seed, &
                ns_amplitude, ns_R, ns_Z, ns_phi, ns_radius,        &
                spi_Vel_Rref,spi_Vel_Zref, using_spi, n_spi, n_inj, &
                spi_Vel_RxZref, spi_quantity, spi_abl_model,        &
                spi_quantity_bg, pellet_density_bg,                 &
                ns_radius_ratio, ns_radius_min, spi_angle,          &
                spi_L_inj, spi_L_inj_diff,                          &
                drift_distance, energy_teleported,                  &
                K_Dmv, A_Dmv, L_tube, V_Dmv, P_Dmv,                 &
                spi_Vel_diff, t_ns, JET_MGI, ASDEX_MGI,             &
                imp_type, delta_n_convection, nimp_bg,              &
                index_main_imp, spi_abl_mag_reduction,              &
                spi_abl_history_old,                                & 
                adas_dir, output_prad_phi, n_adas,                  &
                RMP_on, RMP_har_cos,RMP_har_sin, spi_shard_file,    &
                spi_plume_file, spi_plume_hdf5,                     &
                RMP_growth_rate, RMP_ramp_up_time,                  &
                RMP_psi_cos_file, RMP_psi_sin_file,                 &
                Number_RMP_harmonics,RMP_har_cos_spectrum,          &
                RMP_har_sin_spectrum,                               &
                amix, amix_freeb, equil_accuracy,                   &
                equil_accuracy_freeb, current_ref, FB_Ip_position,  &
                FB_Ip_integral, Z_axis_ref, FB_Zaxis_position,      &
                FB_Zaxis_derivative,FB_Zaxis_integral, start_VFB,   &
                n_feedback_current, n_feedback_vertical,            &
                n_iter_freeb, n_pf_coils, pf_coils, R_axis_ref,     &
                axis_srch_radius,                                   &
                starwall_equil_coils, freeb_equil_iterate_area,     &
                psi_offset_freeb, diag_coils, rmp_coils,            &
                voltage_coils, vert_FB_amp, find_pf_coil_currents,  &
                delta_psi_GS, newton_GS_fixbnd, newton_GS_freebnd,  &
                pastix_maxthrd, eta_ohmic, centralize_harm_mat,     & 
                vert_FB_amp_ts, vert_FB_gain, axis_pos_file,        & 
                rad_FB_amp_ts, rad_FB_gain,                         &
                pos_FB_tact, start_PFB_ts, I_coils_max, rad_FB_amp, &
                autodistribute_modes, modes_per_family,             &
                mode_families_modes, n_mode_families,               &
                weights_per_family, autodistribute_ranks,           &
                ranks_per_family, cte_current_FB_fact, treat_axis,  &
                ZK_prof_neg_thresh, ZK_prof_neg, ZK_par_neg_thresh, &
                ZK_par_neg, Z_xpoint_limit, visco_par_heating,      &
                Ti_min_ZKpar,Te_min_ZKpar,                          &
                CARIDDI_mode, use_newton, maxNewton, gamma_Newton,  &
                alpha_Newton, vacuum_min, strumpack_matching,       &
                xpoint_search_tries, export_aux_node_list,          &
                use_manual_random_seed, manual_seed,                &
                bgf_rpolar, bgf_tht, use_marker,                    &
                use_fixed_rng_value, fixed_rng_value


if (my_id .eq. 0) then
  ! --- Preset input parameters to reasonable default values.
  call preset_parameters()

  call vacuum_preset(my_id, freeboundary_equil, freeboundary, resistive_wall)
  
  ! --- Model-specific presets
  particlesource_psin = 100.d0
  
  ! --- Read input parameters from namelist.
  if (trim(filename) .ne. "__NO_FILENAME__" ) then
    open(42, file=filename, status='old', action='read', iostat=ierr)
    if ( ierr /= 0 ) then
      write(*,*) 'ERROR: COULD NOT OPEN NAMELIST FILE "', trim(filename), '".'
      stop
    end if
    read(42,in1)
    close(42)
  else
    read(5,in1)
  endif

  ! --- Record the namelist for the HDF5 restart files and namelist.h5 (see mod_nml_history)
  call nml_history_open()
  write(nml_history_unit, nml=in1)
  call nml_history_capture()

  if ( ( n_tor .eq. 1 ) .and. freeboundary .and. (.not. freeboundary_equil) ) then
    write(*,*) 'WARNING: The parameter freeboundary is automatically changed to .false. since n_tor==1 and freeboundary_equil is .false.'
    freeboundary= .false.
  end if

  
  ! --- Calculate normalisation factor for MGI source (related to its toroidal shape)
  ns_tor_norm = ns_deltaphi * PI**0.5 * ERF(PI/ns_deltaphi)

  if (trim(R_Z_psi_bnd_file) .ne. 'none') then
    ! --- Open the file.
    OPEN(UNIT=243, FILE=R_Z_psi_bnd_file, FORM='FORMATTED', STATUS='OLD', ACTION='READ', IOSTAT=err)
    if ( err /= 0 ) then
      write(*,*) 'ERROR in initialise_parameters: Cannot open file '//TRIM(R_Z_psi_bnd_file)//'.'
      stop
    endif
    write(*,'(A)') ' boundary info from R_Z_psi_bnd_file: R_boundary, Z_boundary, psi_boundary '
    do i=1,n_boundary
      read(243,*) R_boundary(i),Z_boundary(i),psi_boundary(i)
      write(*,*) R_boundary(i),Z_boundary(i),psi_boundary(i)
    enddo
  endif

  if (n_limiter.ne.0) then
    ! --- Open the file.
    OPEN(UNIT=244, FILE=wall_file, FORM='FORMATTED', STATUS='OLD', ACTION='READ', IOSTAT=err)
    if ( err /= 0 ) then
      write(*,*) 'ERROR in initialise_parameters: Cannot open file '//TRIM(wall_file)//'.'
      write(*,*) 'Assuming data is in main input file '//TRIM(filename)//'.'
    else
      write(*,'(A)') ' wall info from wall_file: R_wall, Z_wall ' 
      do i=1,n_limiter
        read(244,*) R_limiter(i),Z_limiter(i)
        write(*,*)  R_limiter(i),Z_limiter(i)
      enddo
    endif    
    CLOSE(244)
  endif

  ! --- Calculate JOREK gamma_sheath from gamma_stangeby if provided (otherwise the other way around)
  if (gamma_e_stangeby > -1.d89) then
    gamma_sheath_e = (gamma-1.d0) * (gamma_e_stangeby - 1.d0)
  else
    gamma_e_stangeby = gamma_sheath_e / (gamma-1.d0) + 1.d0
  end if
  if (gamma_i_stangeby > -1.d89) then
    gamma_sheath_i = (gamma-1.d0) * (gamma_i_stangeby - 1.d0 - gamma)
  else
    gamma_i_stangeby = gamma_sheath_i / (gamma-1.d0) + 1.d0 + gamma
  end if

  if (sum(nstep_n) .gt. 0) then
    nstep = sum(nstep_n)
    tstep = tstep_n(1)

  else
    tstep_n    = 0.d0
    tstep_n(1) = tstep
    nstep_n    = 0
    nstep_n(1) = nstep
  endif

  ! --- Fill the same ablation model to others if not specified to keep the old behavior
  do i = 2,n_inj
    if (spi_abl_model(i) < 0) then
      spi_abl_model(i) = spi_abl_model(1)
    end if
  end do

  call allocate_live_data()


  keep_n0_const  = ( keep_n0_const .or. linear_run )

  ! --- Read numerical profiles for rho, T, and ff'.
  call read_num_profiles(my_id)

  ! --- Determine the derivatives of the numerical input profiles.
  call derive_num_profiles(my_id)

  ! --- For now the diamagnetic term has not been implemented properly
  if (tauIC .ne. 0.0) then
    tauIC = 0.0
    write(*,*) "WARNING! The diamagnetic term has not been implemented properly for model 502, setting tauIC = 0 now."
  endif

  if (2*PI/(n_tor*n_period) >= ns_deltaphi .and. my_id == 0) then
    write(*,*) "WARNING! ns_deltaphi too small for the n_tor, BEWARE!"
    if (t_now > minval(t_ns)) then
      write(*,*) "EXITING NOW!!!"
      stop
    end if
  end if

  if (n_inj > n_inj_max .or. n_inj < 1) then
    write(*,*) "ERROR! Do not support n_inj larger than n_inj_max or smaller than 1, EXITING!"
    stop
  end if  

  do i = 1, n_inj_max
    if (n_spi(i)/=0 .and. i > n_inj) then
      write(*,*) "ERROR! Something wrong with n_inj, double check, EXITING!", n_spi, n_inj
      stop
    end if
  end do 

  if (n_adas > n_imp_max) then 
    write(*,*) "ERROR: n_adas should be no larger than n_imp_max, EXITING!"
    stop
  end if

 if (index_main_imp < 0 .or. index_main_imp > n_adas) then 
    write(*,*) "ERROR: Illegal value of index_main_imp, EXITING!"
    write(*,*) "ERROR: index_main_imp:", index_main_imp
    stop
 end if

  do i = 1,n_inj
    if (drift_distance(i) < 0.d0 .or. energy_teleported(i) < 0.d0) then
      write(*,*) "ERROR: drift_distance and energy_teleported should be 0 or positive as signs already handled in codes, EXITING!"
      stop
    end if
  end do

  !if (using_spi) call init_spi()
  if (using_spi) call init_spi_all()
endif

return
end subroutine initialise_parameters
