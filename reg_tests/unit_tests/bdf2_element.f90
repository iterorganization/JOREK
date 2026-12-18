#if JOREK_MODEL == 600 || JOREK_MODEL == 710
! Build with "make bdf2_element" in either model's normal configuration.
program bdf2_element
  use, intrinsic :: ieee_arithmetic
  use, intrinsic :: iso_c_binding
  use mod_elt_matrix, only: element_matrix
  use phys_module
  use basis_at_gaussian, only: initialise_basis
  use equil_info, only: ES
  use mod_plasma_functions, only: initialise_reference_parameters
  implicit none
#ifdef USE_FFTW
  include 'fftw3.f03'
  real*8 :: work(n_plane)
  complex*16 :: spectrum(n_plane)
#endif
  integer, parameter :: nd = n_tor*n_degrees*n_var*n_vertex_max
  real*8, parameter :: eps = 1.d-4, ratios(3) = [0.5d0,1.d0,2.d0]
  type(type_node) :: nodes(n_vertex_max), aux(n_vertex_max)
  type(type_element) :: element
  real*8, allocatable :: mat(:,:), rhs(:), frozen(:,:), base(:)
  real*8 :: raw(n_tor,n_var,n_degrees,n_vertex_max), dy(nd), plus(nd), minus(nd), expected(nd), change(nd), direct(nd), ratio
  integer :: i, j, k, branch, path, level

  if (n_tor < 3 .or. n_order /= 3) error stop 'Use cubic elements and at least three harmonics'
  call preset_parameters()
  call det_modes()
  call initialise_basis()
  call init_threads()
  call tr_meminit(0,1)
  call new_thread_buffers()
#ifdef USE_FFTW
  call dfftw_plan_dft_r2c_1d(fftw_plan,n_plane,work,spectrum,FFTW_ESTIMATE)
#endif
  allocate(mat(nd,nd), rhs(nd), frozen(nd,nd), base(nd))
  F0 = 2.7d0
  rho_1 = 0.1d0
  T_0 = 0.1d0
  Te_0 = 0.05d0
  Ti_0 = 0.05d0
  thermalization = .false.
  keep_current_prof = .false.
  eta_coul_log_dep = .false.
  n_aux_var = 0
  ES%psi_axis = 0.d0
  ES%psi_bnd = 1.d0
  ES%psi_axis_init = 0.d0
  ES%psi_bnd_init = 1.d0
  ES%xpoint = .false.
  ES%LCFS_is_lost = .false.
  call initialise_reference_parameters()
  if (with_impurities) call synthetic_table()
#ifdef fullmhd
  num_Fprofile_len = 2
  num_Fprofile_x = [0.d0,1.d0]
  num_Fprofile_y0 = [F0,F0]
  allocate(num_Fprofile_y1(2),num_Fprofile_y2(2),num_Fprofile_y3(2),source=0.d0)
#endif
  element%size = 1.d0
  raw = 0.d0
  do i=1,n_vertex_max
    call init_node(nodes(i),n_eq_var)
    call init_node(aux(i),n_aux_var)
    associate (node => nodes(i))
      node%x = 0.d0
      node%x(1,1,:) = [2.d0+merge(1.3d0,0.d0,i==2.or.i==3), merge(0.8d0,0.d0,i>2)]
      node%x(1,2,1) = merge(-1.d0,1.d0,i==2.or.i==3) * 1.3d0/3
      node%x(1,3,2) = merge(-1.d0,1.d0,i>2) * 0.8d0/3
#ifdef fullmhd
      node%Fprof_eq = 0.d0
      node%psi_eq = 0.d0
      node%Fprof_eq(1) = F0
#endif
      do k=1,n_var
        node%values(1,1,var_index(k)) = 0.08d0 + 0.01d0*i
        node%values(2,1,var_index(k)) = 0.007d0*k/i
        do j=1,n_tor
          raw(j,k,1,i) = 0.012d0*sin(real(3*i+j*k,8))
        end do
        node%deltas(:,1,var_index(k)) = raw(:,k,1,i)
      end do
      if (with_rho) node%values(1,1,var_rho) = 1.3d0
    end associate
  end do

  do branch=0,merge(1,0,jorek_model==600)
    tauIC = branch*1.d-3
    do level=1,size(ratios)
      ratio = ratios(level)
      tstep_prev = 0.01d0
      tstep = ratio*tstep_prev
      dy = ratio*reshape(raw,[nd])
      do path=1,2
        n_tor_fft_thresh = merge(n_tor,1,path==1)
        call mass_action(eps,plus)
        call mass_action(-eps,minus)
        expected = -(plus-minus)/(2*eps)
        index_now = 1
        call assemble()
        frozen = mat
        base = rhs
        index_now = 2
        use_newton = .true.
        call assemble()
        if (any(rhs /= base) .or. any(mat /= frozen)) error stop 'Newton changed'
        use_newton = .false.
        restart = .true.
        index_start = 1
        tstep_rst = 2*tstep_prev
        call assemble()
        if (any(rhs /= base)) error stop 'used mismatched restart history'
        tstep_rst = tstep_prev
        call assemble()
        if (any(mat /= frozen)) error stop 'implicit matrix changed'
        change = rhs-base
        if (with_impurities) then
          ! The impurity energy rows stay unchanged. Still check the velocity corrections.
          do i=1,nd
            k = mod((i-1)/n_tor,n_var)+1
            if (k == var_T .or. k == var_Ti .or. k == var_Te) then
              expected(i) = 0.d0
              if (change(i) /= 0.d0) error stop 'impurity temperature RHS changed'
            end if
          end do
        end if
        print '(a,f4.1,a,es10.3,l2,a,es12.4)', 'r=', ratio, ' tauIC, FFT=', tauIC, path==2, &
                                          ' max error=', maxval(abs(change-expected))
        call check(change,expected)
        if (path == 1) direct = change
        if (path == 2) call check(change,direct)
#if JOREK_MODEL == 600
        call diagnostic_terms()
#endif
        restart = .false.
        index_start = 0
        if (level == 2) call inactive_schemes()
      end do
    end do
  end do
  print *, 'BDF2 element checks passed', jorek_model, with_TiTe, with_impurities
contains

#if JOREK_MODEL == 600
  subroutine diagnostic_terms()
    use mod_elt_matrix_fft, only: element_matrix_fft
    real*8 :: terms(max_terms,nd)
    integer :: pass
    do pass=1,2
      use_newton = pass==1
      associate (w => thread_struct(1))
        call element_matrix_fft(element,nodes,.false.,0,2.d0,0.d0,0.d0,1.d0,[0.d0,0.d0],[0.d0,0.d0],mat,rhs,1, &
          w%ELM_p,w%ELM_n,w%ELM_k,w%ELM_kn,w%RHS_p,w%RHS_k,w%eq_g,w%eq_s,w%eq_t,w%eq_p,w%eq_ss,w%eq_st,w%eq_tt, &
          w%delta_g,w%delta_s,w%delta_t,1,n_tor,aux,w%ELM_pnn,get_terms=.true.)
      end associate
      if (pass==1) terms = mat(1:max_terms,:)
    end do
    call check(tstep*sum(mat(1:max_terms,:)-terms,dim=1),change)
  end subroutine
#endif

  subroutine assemble()
    call element_matrix(element,nodes,.false.,0,2.d0,0.d0,0.d0,1.d0,[0.d0,0.d0],[0.d0,0.d0],mat,rhs,1,1,n_tor,aux)
    if (.not.all(ieee_is_finite(rhs)) .or. .not.all(ieee_is_finite(mat))) error stop 'nonfinite element'
  end subroutine

  ! Isolate M at y+shift*dy via the zeta dependence of the implicit matrix.
  subroutine mass_action(shift,action)
    real*8, intent(in) :: shift
    real*8, intent(out) :: action(nd)
    real*8 :: zeta
    integer :: iv
    do iv=1,n_vertex_max
      nodes(iv)%values = nodes(iv)%values + shift*ratio*nodes(iv)%deltas
    end do
    index_now = 1
    time_evol_scheme = 'implicit Euler'
    call update_time_evol_params()
    call assemble()
    frozen = mat
    base = rhs
    time_evol_scheme = 'Gears'
    call update_time_evol_params()
    call assemble()
    zeta = ratio/(1.d0+ratio)
    action = matmul(mat-frozen,dy)/zeta
    call check(action,(rhs-base)/zeta)
    do iv=1,n_vertex_max
      nodes(iv)%values = nodes(iv)%values - shift*ratio*nodes(iv)%deltas
    end do
  end subroutine

  subroutine inactive_schemes()
    integer :: scheme
    do scheme=1,4
      time_evol_scheme = 'Gears'
      if (scheme==1) time_evol_scheme = 'implicit Euler'
      if (scheme==2) time_evol_scheme = 'Crank-Nicholson'
      call update_time_evol_params()
      if (scheme==3) time_evol_zeta = 0.d0
      if (scheme==4) time_evol_theta = 0.75d0
      index_now = 1
      call assemble()
      base = rhs
      frozen = mat
      index_now = 2
      call assemble()
      if (any(rhs /= base) .or. any(mat /= frozen)) error stop 'inactive scheme changed'
    end do
  end subroutine

  subroutine check(a,b)
    real*8, intent(in) :: a(nd),b(nd)
    if (.not.all(ieee_is_finite(a-b)) .or. maxval(abs(b)) < 1.d-8 .or. &
        maxval(abs(a-b)) > 2.d-9) error stop 'mass row mismatch'
  end subroutine

  subroutine synthetic_table()
    ! Exercise the unchanged impurity energy rows without external atomic data.
    allocate(imp_adas(1),imp_cor(1))
    imp_type(1) = 'Ne'
    imp_adas(1)%n_Z = 1
    imp_adas(1)%ionisation_energy = [21.6d0]
    ne_SI_min = huge(1.d0)
    n_inj = 0
    associate (table => imp_cor(1))
      table%n_Z = 1
      table%density = [19.d0,21.d0]
      table%temperature = [5.d0,10.d0]
      allocate(table%Z(2,2,2),table%Z_1T(2,2,2))
      table%Z_avg_CE = reshape([0.1d0,0.1d0,0.9d0,0.9d0],[2,2])
      table%Z_avg_1T_CE = table%Z_avg_CE * 1.d-8
      table%Z_avg_2T_CE = table%Z_avg_CE * 0.d0
      table%Z(:,:,2) = table%Z_avg_CE
      table%Z(:,:,1) = 1.d0-table%Z(:,:,2)
      table%Z_1T(:,:,2) = table%Z_avg_1T_CE
      table%Z_1T(:,:,1) = -table%Z_1T(:,:,2)
    end associate
  end subroutine
end program bdf2_element
#endif
