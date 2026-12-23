! SPDX-License-Identifier: GPL-3.0-or-later
subroutine fft_reference(nx, ny, padded, k_x, k_y, x, f_hat, out_hat, inverse, dx, dy) bind(C)
  use iso_c_binding, only: c_int32_t, c_double, c_double_complex
  use mod_fftw, only: planner_fftw, fwd_fft, bwd_fft, deriv_x, deriv_y, destroyer_fftw
  implicit none
  integer(c_int32_t), value :: nx, ny, padded
  real(c_double), value :: k_x, k_y
  real(c_double), intent(in) :: x(*)
  complex(c_double_complex), intent(in) :: f_hat(*)
  complex(c_double_complex), intent(out) :: out_hat(*)
  real(c_double), intent(out) :: inverse(*), dx(*), dy(*)

  call planner_fftw(nx, ny, padded /= 0, 1)
  call fwd_fft(x, out_hat)
  call bwd_fft(f_hat, inverse)
  call deriv_x(k_x, f_hat, dx)
  call deriv_y(k_y, f_hat, dy)
  call destroyer_fftw()
end subroutine fft_reference
