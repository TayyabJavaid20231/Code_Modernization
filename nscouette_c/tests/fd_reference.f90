! SPDX-License-Identifier: GPL-3.0-or-later
! Expose the original routine to the C test with compact Fortran arrays.
subroutine fd_matrix_reference(m, n, x, mw_dx, mw_dxx, dr1, dr2, intrdr) bind(C)
  use iso_c_binding, only: c_int32_t, c_double
  use mod_fdinit, only: fd_matrix
  implicit none

  integer(c_int32_t), value :: m, n
  real(c_double), intent(in) :: x(0:n)
  real(c_double), intent(out) :: mw_dx(0:m,0:n), mw_dxx(0:m,0:n)
  real(c_double), intent(out) :: dr1(0:m/2,0:m/2), dr2(0:m/2,0:m/2), intrdr(0:n)

  call fd_matrix(m, n, x, mw_dx, mw_dxx, dr1, dr2, intrdr)
end subroutine fd_matrix_reference
