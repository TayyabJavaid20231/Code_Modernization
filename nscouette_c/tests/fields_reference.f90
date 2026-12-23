! SPDX-License-Identifier: GPL-3.0-or-later
subroutine fields_reference(nr, nth, nz, kth, kz, waves, input, output) bind(C)
  use iso_c_binding, only: c_int32_t, c_double, c_double_complex
  use mod_params, only: m_th, m_z, m_f, mp_r, k_th0, k_z0
  use mod_inout, only: setup_wavenumber
  use mod_mympi, only: local_transp
  implicit none
  integer(c_int32_t), value :: nr, nth, nz
  real(c_double), value :: kth, kz
  complex(c_double_complex), intent(out) :: waves((nth+1)*nz,nr), output((nth+1)*nz,nr)
  complex(c_double_complex), intent(in) :: input(nr,(nth+1)*nz)

  m_th = nth
  m_z = nz
  m_f = (nth+1)*nz
  mp_r = nr
  k_th0 = kth
  k_z0 = kz
  call setup_wavenumber(waves)
  call local_transp(nr,m_f,input,output)
end subroutine fields_reference
