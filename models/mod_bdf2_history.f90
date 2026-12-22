module mod_bdf2_history
  implicit none
contains

  ! The driver increments index_now before assembly. Only a successful step
  ! advances the history. Newton also writes intermediate iterates to deltas.
  logical function use_bdf2_history(accepted)
    use phys_module, only: time_evol_scheme, time_evol_theta, time_evol_zeta, use_newton, &
                           tstep, tstep_prev, restart, index_start, tstep_rst
    integer, intent(in) :: accepted

    ! Check the effective coefficients before scaling zeta by 2h/(h+k).
    use_bdf2_history = time_evol_scheme == 'Gears' .and. time_evol_theta == 1.d0 .and. &
                       time_evol_zeta == 0.5d0 .and. .not. use_newton .and. &
                       accepted > 0 .and. tstep > 0.d0 .and. tstep_prev > 0.d0
    if (.not. use_bdf2_history) return

    ! A restart can supply h in place of k. Allow roundoff in differences
    ! of accepted times, but do not use a known mismatched history interval.
    if (restart .and. accepted == index_start) then
      use_bdf2_history = tstep_rst > 0.d0 .and. &
                         abs(tstep_prev-tstep_rst) <= sqrt(epsilon(1.d0))*tstep_rst
    end if
  end function use_bdf2_history
end module mod_bdf2_history
