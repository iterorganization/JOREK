!> Unit tests for the new FF' integrator (integrate_ffprime in mod_F_profile)
!> G(psi_n) = 2 * int_psi_n^edge FF' dpsi_n, anchored to 0 at the last grid point
module mod_F_profile_test
use fruit
implicit none
private
public :: run_fruit_F_profile
!> Variables --------------------------------------
integer, parameter :: n_grid = 201
real*8,  parameter :: tol_exact = 1.d-12 !< trapezium rule is exact for linear FF'
real*8,  parameter :: tol_quad  = 1.d-4  !< O(h^2) error for quadratic FF', h = 1/(n_grid-1)
contains
!> Fruit basket -----------------------------------
subroutine run_fruit_F_profile
  implicit none
  write(*,'(/A)') "  ... setting-up: F_profile "
  write(*,'(/A)') "  ... running: F_profile "
  call run_test_case(test_integrate_ffprime_constant ,'test_integrate_ffprime_constant')
  call run_test_case(test_integrate_ffprime_linear   ,'test_integrate_ffprime_linear')
  call run_test_case(test_integrate_ffprime_quadratic,'test_integrate_ffprime_quadratic')
  call run_test_case(test_integrate_ffprime_nonuniform,'test_integrate_ffprime_nonuniform')
  call run_test_case(test_error_estimate_linear      ,'test_error_estimate_linear')
  call run_test_case(test_error_estimate_quadratic   ,'test_error_estimate_quadratic')
  write(*,'(/A)') "  ... tearing-down: F_profile"
end subroutine run_fruit_F_profile

!> Helpers ----------------------------------------
subroutine uniform_grid(x)
  real*8, intent(out) :: x(n_grid)
  integer :: i
  do i = 1, n_grid
    x(i) = dble(i-1) / dble(n_grid-1)
  enddo
end subroutine uniform_grid

!> Tests ------------------------------------------
!> FF' = c  ->  G = 2c(1 - psi_n)
subroutine test_integrate_ffprime_constant()
  use mod_F_profile, only: integrate_ffprime
  real*8 :: x(n_grid), y(n_grid), G(n_grid)
  real*8, parameter :: c = -0.7d0
  call uniform_grid(x)
  y = c
  call integrate_ffprime(x, y, n_grid, G)
  call assert_equals(0.d0, G(n_grid), tol_exact, 'G not anchored to zero at the edge')
  call assert_equals(2.d0*c*(1.d0-x), G, n_grid, tol_exact, 'G wrong for constant FF''')
end subroutine test_integrate_ffprime_constant

!> FF' = 1 - psi_n  ->  G = (1 - psi_n)^2
subroutine test_integrate_ffprime_linear()
  use mod_F_profile, only: integrate_ffprime
  real*8 :: x(n_grid), y(n_grid), G(n_grid)
  call uniform_grid(x)
  y = 1.d0 - x
  call integrate_ffprime(x, y, n_grid, G)
  call assert_equals((1.d0-x)**2, G, n_grid, tol_exact, 'G wrong for linear FF''')
end subroutine test_integrate_ffprime_linear

!> FF' = psi_n^2  ->  G = 2(1 - psi_n^3)/3, second order convergence
subroutine test_integrate_ffprime_quadratic()
  use mod_F_profile, only: integrate_ffprime
  real*8 :: x(n_grid), y(n_grid), G(n_grid)
  call uniform_grid(x)
  y = x**2
  call integrate_ffprime(x, y, n_grid, G)
  call assert_equals(2.d0*(1.d0-x**3)/3.d0, G, n_grid, tol_quad, 'G wrong for quadratic FF''')
end subroutine test_integrate_ffprime_quadratic

!> Non-uniform grid (as an ffprime file may be), linear FF' is still exact
subroutine test_integrate_ffprime_nonuniform()
  use mod_F_profile, only: integrate_ffprime
  real*8 :: x(n_grid), y(n_grid), G(n_grid)
  call uniform_grid(x)
  x = 1.2d0 * x**2       ! packed towards the axis, edge beyond psi_n = 1
  y = 2.d0 + 3.d0*x
  call integrate_ffprime(x, y, n_grid, G)
  ! 2 * int_x^1.2 (2 + 3s) ds
  call assert_equals(2.d0*(2.d0*(1.2d0-x) + 1.5d0*(1.44d0-x**2)), G, n_grid, tol_exact, &
                     'G wrong on non-uniform grid')
end subroutine test_integrate_ffprime_nonuniform

!> Linear FF': trapezium is exact, so the estimated error must vanish
subroutine test_error_estimate_linear()
  use mod_F_profile, only: integrate_ffprime, intg_ffprime_error_percent
  real*8 :: x(n_grid), y(n_grid), y2(n_grid), G(n_grid)
  call uniform_grid(x)
  y  = 1.d0 - x
  y2 = 2.d0             ! G'' = -2 d(FF')/dpsi_n
  call integrate_ffprime(x, y, n_grid, G)
  call assert_equals(0.d0, intg_ffprime_error_percent(x, y2, G, n_grid), tol_exact, &
                     'non-zero error estimate for linear FF''')
end subroutine test_error_estimate_linear

!> FF' = psi_n^2 on a non-uniform grid: the correction is exact for quadratics,
!> so the estimate must equal the true max trapezium error
subroutine test_error_estimate_quadratic()
  use mod_F_profile, only: integrate_ffprime, intg_ffprime_error_percent
  real*8 :: x(n_grid), y(n_grid), y2(n_grid), G(n_grid), G_exact(n_grid), expected
  call uniform_grid(x)
  x  = x**2
  y  = x**2
  y2 = -4.d0 * x
  call integrate_ffprime(x, y, n_grid, G)
  G_exact  = 2.d0*(1.d0 - x**3)/3.d0
  expected = 100.d0 * maxval(abs(G - G_exact)) / maxval(abs(G))
  call assert_equals(expected, intg_ffprime_error_percent(x, y2, G, n_grid), 1.d-10, &
                     'error estimate does not match the true trapezium error')
end subroutine test_error_estimate_quadratic

!> ------------------------------------------------
end module mod_F_profile_test
