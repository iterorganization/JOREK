!> Unit tests for mod_runge_kutta adaptive Cash-Karp RK4(5) integrators
module mod_runge_kutta_test
  use fruit
  use mod_fields, only: fields_base
  use mod_runge_kutta, only: runge_kutta_order_error_control_dt, &
                             runge_kutta_adaptative_dt
  implicit none
  private
  public :: run_fruit_runge_kutta

  type, extends(fields_base) :: dummy_fields
  contains
    procedure, public :: interp_PRZ   => dummy_interp_PRZ
    procedure, public :: interp_PRZ_2 => dummy_interp_PRZ_2
    procedure, public :: interp_PRZP_1 => dummy_interp_PRZP_1
  end type dummy_fields

contains

  pure subroutine dummy_interp_PRZ(this, time, i_elm, i_v, n_v, s, t, phi, &
      P, P_s, P_t, P_phi, P_time, R, R_s, R_t, Z, Z_s, Z_t)
    class(dummy_fields), intent(in) :: this
    real*8, intent(in) :: time, s, t, phi
    integer, intent(in) :: i_elm, n_v, i_v(n_v)
    real*8, intent(out) :: P(n_v), P_s(n_v), P_t(n_v), P_phi(n_v), P_time(n_v)
    real*8, intent(out) :: R, R_s, R_t, Z, Z_s, Z_t
    P = 0.d0; P_s = 0.d0; P_t = 0.d0; P_phi = 0.d0; P_time = 0.d0
    R = 0.d0; R_s = 0.d0; R_t = 0.d0; Z = 0.d0; Z_s = 0.d0; Z_t = 0.d0
  end subroutine dummy_interp_PRZ

  pure subroutine dummy_interp_PRZ_2(this, time, i_elm, i_v, n_v, s, t, phi, &
      P, P_s, P_t, P_phi, P_time, P_ss, P_st, P_tt, P_sphi, P_tphi, P_stime, P_ttime, &
      R, R_s, R_t, R_ss, R_st, R_tt, Z, Z_s, Z_t, Z_ss, Z_st, Z_tt)
    class(dummy_fields), intent(in) :: this
    real(kind=8), intent(in) :: time, s, t, phi
    integer, intent(in) :: i_elm, n_v
    integer, dimension(n_v), intent(in) :: i_v
    real(kind=8), intent(out) :: R, R_s, R_t, R_ss, R_st, R_tt
    real(kind=8), intent(out) :: Z, Z_s, Z_t, Z_ss, Z_st, Z_tt
    real(kind=8), dimension(n_v), intent(out) :: P, P_s, P_t, P_phi, P_time
    real(kind=8), dimension(n_v), intent(out) :: P_ss, P_st, P_tt, P_sphi, P_tphi
    real(kind=8), dimension(n_v), intent(out) :: P_stime, P_ttime
    P = 0.d0; P_s = 0.d0; P_t = 0.d0; P_phi = 0.d0; P_time = 0.d0
    P_ss = 0.d0; P_st = 0.d0; P_tt = 0.d0; P_sphi = 0.d0; P_tphi = 0.d0
    P_stime = 0.d0; P_ttime = 0.d0
    R = 0.d0; R_s = 0.d0; R_t = 0.d0; R_ss = 0.d0; R_st = 0.d0; R_tt = 0.d0
    Z = 0.d0; Z_s = 0.d0; Z_t = 0.d0; Z_ss = 0.d0; Z_st = 0.d0; Z_tt = 0.d0
  end subroutine dummy_interp_PRZ_2

  pure subroutine dummy_interp_PRZP_1(this, time, i_elm, i_v, n_v, s, t, phi, &
      P, P_s, P_t, P_phi, P_time, R, R_s, R_t, R_phi, Z, Z_s, Z_t, Z_phi)
    class(dummy_fields), intent(in) :: this
    real*8, intent(in) :: time, s, t, phi
    integer, intent(in) :: i_elm, n_v, i_v(n_v)
    real*8, intent(out) :: P(n_v), P_s(n_v), P_t(n_v), P_phi(n_v), P_time(n_v)
    real*8, intent(out) :: R, R_s, R_t, R_phi, Z, Z_s, Z_t, Z_phi
    P = 0.d0; P_s = 0.d0; P_t = 0.d0; P_phi = 0.d0; P_time = 0.d0
    R = 0.d0; R_s = 0.d0; R_t = 0.d0; R_phi = 0.d0
    Z = 0.d0; Z_s = 0.d0; Z_t = 0.d0; Z_phi = 0.d0
  end subroutine dummy_interp_PRZP_1

  subroutine rhs_poly4(fields, n_variables, n_int_parameters, n_real_parameters, &
      t, solution_old, solution, int_parameters, real_parameters, derivatives, ifail)
    class(fields_base), intent(in) :: fields
    integer, intent(in) :: n_variables, n_int_parameters, n_real_parameters
    integer, dimension(n_int_parameters), intent(in) :: int_parameters
    real(kind=8), intent(in) :: t
    real(kind=8), dimension(n_variables), intent(in) :: solution_old, solution
    real(kind=8), dimension(n_real_parameters), intent(in) :: real_parameters
    integer, intent(out) :: ifail
    real(kind=8), dimension(n_variables), intent(out) :: derivatives
    ! y'(t) = 4*t^3 => y(t) = t^4 (exact for both 4th- and 5th-order Cash-Karp)
    derivatives = 4.d0 * t**3
    ifail = 1
  end subroutine rhs_poly4

  subroutine rhs_exp(fields, n_variables, n_int_parameters, n_real_parameters, &
      t, solution_old, solution, int_parameters, real_parameters, derivatives, ifail)
    class(fields_base), intent(in) :: fields
    integer, intent(in) :: n_variables, n_int_parameters, n_real_parameters
    integer, dimension(n_int_parameters), intent(in) :: int_parameters
    real(kind=8), intent(in) :: t
    real(kind=8), dimension(n_variables), intent(in) :: solution_old, solution
    real(kind=8), dimension(n_real_parameters), intent(in) :: real_parameters
    integer, intent(out) :: ifail
    real(kind=8), dimension(n_variables), intent(out) :: derivatives
    derivatives = solution
    ifail = 1
  end subroutine rhs_exp

  function always_fail_error(fields, n_variables, n_int_parameters, n_real_parameters, &
      t, solution_1, solution_2, int_parameters, real_parameters) result(maximum_norm_error)
    class(fields_base), intent(in) :: fields
    integer, intent(in) :: n_variables, n_int_parameters, n_real_parameters
    real(kind=8), intent(in) :: t
    real(kind=8), dimension(n_variables), intent(in) :: solution_1, solution_2
    integer, dimension(n_int_parameters), intent(in) :: int_parameters
    real(kind=8), dimension(n_real_parameters), intent(in) :: real_parameters
    real(kind=8) :: maximum_norm_error
    maximum_norm_error = 2.d0
  end function always_fail_error

  function dt_from_solution(fields, n_variables, n_int_parameters, n_real_parameters, &
      t, dt, solution, int_parameters, real_parameters) result(dt_new)
    class(fields_base), intent(in) :: fields
    integer, intent(in) :: n_variables, n_int_parameters, n_real_parameters
    real(kind=8), intent(in) :: t, dt
    real(kind=8), dimension(n_variables), intent(in) :: solution
    integer, dimension(n_int_parameters), intent(in) :: int_parameters
    real(kind=8), dimension(n_real_parameters), intent(in) :: real_parameters
    real(kind=8) :: dt_new
    ! Depends directly on solution (= solution_old); crashes on sNaN if uninitialized
    dt_new = 0.1d0 * solution(1)
  end function dt_from_solution

  subroutine run_fruit_runge_kutta()
    write(*,'(/A)') "  ... setting-up: runge_kutta"
    write(*,'(/A)') "  ... running: runge_kutta"
    call run_test_case(test_rk_error_control_poly4, 'test_rk_error_control_poly4')
    call run_test_case(test_rk_error_control_exp, 'test_rk_error_control_exp')
    call run_test_case(test_rk_error_control_max_iter, 'test_rk_error_control_max_iter')
    call run_test_case(test_rk_adaptative_dt_input, 'test_rk_adaptative_dt_input')
    write(*,'(/A)') "  ... tearing-down: runge_kutta"
  end subroutine run_fruit_runge_kutta

  subroutine test_rk_error_control_poly4()
    type(dummy_fields) :: fields
    real(kind=8) :: dt, dt_new, sol_old(1), sol(1), tol(1), rparams(1)
    integer :: iparams(1), ifail
#ifdef TEST
    real(kind=8) :: err
#endif
    dt = 0.5d0
    sol_old = [0.d0]
    tol = [1.d-10]
    iparams = [0]
    rparams = [0.d0]

#ifdef TEST
    call runge_kutta_order_error_control_dt(rhs_poly4, fields, 1, 1, 1, &
      0.d0, 1.d0, dt, sol_old, iparams, rparams, tol, dt_new, sol, ifail, err)
#else
    call runge_kutta_order_error_control_dt(rhs_poly4, fields, 1, 1, 1, &
      0.d0, 1.d0, dt, sol_old, iparams, rparams, tol, dt_new, sol, ifail)
#endif
    call assert_equals(0.5d0, dt, 1.d-14, 'RK4(5) must accept exact degree-4 step without shrinking dt')
    call assert_equals(0.5d0**4, sol(1), 1.d-14, 'RK4(5) degree-4 polynomial solution mismatch')
  end subroutine test_rk_error_control_poly4

  subroutine test_rk_error_control_exp()
    type(dummy_fields) :: fields
    real(kind=8) :: dt, dt_new, sol_old(1), sol(1), tol(1), rparams(1)
    integer :: iparams(1), ifail
#ifdef TEST
    real(kind=8) :: err
#endif
    dt = 2.d0
    sol_old = [1.d0]
    tol = [1.d-7]
    iparams = [0]
    rparams = [0.d0]

#ifdef TEST
    call runge_kutta_order_error_control_dt(rhs_exp, fields, 1, 1, 1, &
      0.d0, 5.d0, dt, sol_old, iparams, rparams, tol, dt_new, sol, ifail, err)
#else
    call runge_kutta_order_error_control_dt(rhs_exp, fields, 1, 1, 1, &
      0.d0, 5.d0, dt, sol_old, iparams, rparams, tol, dt_new, sol, ifail)
#endif
    call assert_true(dt .lt. 2.d0 .and. dt .gt. 0.d0, 'RK4(5) should reduce dt to satisfy tolerance')
    call assert_equals(exp(dt), sol(1), 1.d-7, 'RK4(5) adaptive exponential solution mismatch')
  end subroutine test_rk_error_control_exp

  subroutine test_rk_error_control_max_iter()
    type(dummy_fields) :: fields
    real(kind=8) :: dt, dt_new, sol_old(1), sol(1), tol(1), rparams(1)
    integer :: iparams(1), ifail
#ifdef TEST
    real(kind=8) :: err
#endif
    dt = 1.d0
    sol_old = [1.d0]
    tol = [1.d-6]
    iparams = [0]
    rparams = [0.d0]

    ! Must terminate cleanly at maximum_iteration rather than looping forever
#ifdef TEST
    call runge_kutta_order_error_control_dt(rhs_exp, fields, 1, 1, 1, &
      0.d0, 5.d0, dt, sol_old, iparams, rparams, tol, dt_new, sol, ifail, err, &
      compute_user_err=always_fail_error)
#else
    call runge_kutta_order_error_control_dt(rhs_exp, fields, 1, 1, 1, &
      0.d0, 5.d0, dt, sol_old, iparams, rparams, tol, dt_new, sol, ifail, &
      compute_user_err=always_fail_error)
#endif
    call assert_true(dt .lt. 1.d0 .and. dt .gt. 0.d0, 'RK4(5) loop terminated after max_iter step reductions')
  end subroutine test_rk_error_control_max_iter

  subroutine test_rk_adaptative_dt_input()
    type(dummy_fields) :: fields
    real(kind=8) :: dt, sol_old(1), sol(1), rparams(1)
    integer :: iparams(1), ifail
    dt = 1.d0
    sol_old = [2.d0]
    iparams = [0]
    rparams = [0.d0]

    call runge_kutta_adaptative_dt(rhs_exp, dt_from_solution, fields, 1, 1, 1, &
      0.d0, 5.d0, dt, sol_old, iparams, rparams, sol, ifail)
    call assert_equals(0.2d0, dt, 1.d-14, 'adaptative_dt must pass solution_old to compute_dt')
    call assert_equals(2.d0 * exp(0.2d0), sol(1), 1.d-7, 'adaptative_dt solution mismatch')
  end subroutine test_rk_adaptative_dt_input

end module mod_runge_kutta_test
