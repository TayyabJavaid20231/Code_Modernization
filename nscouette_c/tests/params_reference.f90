! SPDX-License-Identifier: GPL-3.0-or-later
subroutine params_defaults_reference(settings, values, ids) bind(C)
  use iso_c_binding, only: c_int32_t, c_double, c_char, c_null_char
  use mod_params
  implicit none
  integer(c_int32_t), intent(out) :: settings(13)
  real(c_double), intent(out) :: values(31)
  character(kind=c_char), intent(out) :: ids(64,3)
  integer :: i

  settings = [n_s, prl_n, fftw_nthreads, merge(1,0,ifpad), merge(1,0,variable_dt), &
      print_time_screen, numsteps, dn_coeff, dn_ke, dn_vel, dn_nu, dn_hdf5, dn_prbs]
  values = [alpha, gap, gra, nu, courant, maxdt, init_dt, pi, epsilon, d_implicit, &
      tolerance_dterr, real(ii,kind=c_double), aimag(ii), prl_r, prl_th, prl_z]
  ids = c_null_char
  do i = 1, min(63,len_trim(git_id))
    ids(i,1) = git_id(i:i)
  end do
  do i = 1, min(63,len_trim(arch_id))
    ids(i,2) = arch_id(i:i)
  end do
  do i = 1, min(63,len_trim(cmp_flgs))
    ids(i,3) = cmp_flgs(i:i)
  end do
end subroutine params_defaults_reference

subroutine params_grid_reference(input, values, dims, domain, r_out, th_out, z_out, status) bind(C)
  use iso_c_binding, only: c_int32_t, c_double
  use mod_params
  implicit none
  integer(c_int32_t), intent(in) :: input(3)
  real(c_double), intent(in) :: values(4)
  integer(c_int32_t), intent(out) :: dims(6), status
  real(c_double), intent(out) :: domain(5), r_out(input(1)), th_out(2*input(2)), z_out(2*input(3))

  m_r = input(1)
  m_th = input(2)
  m_z0 = input(3)
  k_th0 = values(1)
  k_z0 = values(2)
  eta = values(3)
  alpha = values(4)

  ! Successful file input leaves ierr unchanged. Start with a clear status.
  ierr = 0
  call init_grid()
  status = ierr
  dims = [m_z, m_f, n_r, n_th, n_z, n_f]
  domain = [len_r, len_th, len_z, r_i, r_o]
  if (status == 0) r_out = r
  th_out = th
  z_out = z
  deallocate(r, th, z)
end subroutine params_grid_reference
