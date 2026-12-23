! SPDX-License-Identifier: GPL-3.0-or-later
subroutine solver_units_reference(initial, nonlinear_terms, prediction, pressure, cfl_value) bind(C)
  use iso_c_binding, only: c_double, c_double_complex
  use mod_timestep, only: pre_timestep, post_timestep, predictor
  use mod_nonlinear, only: nonlinear
  use mod_inout, only: perturb_init
  use mod_mympi
  implicit none
  integer, parameter :: nr_test = 13, modes_test = 24
  complex(c_double_complex), intent(out) :: initial(nr_test,modes_test,3)
  complex(c_double_complex), intent(out) :: nonlinear_terms(nr_test,modes_test,3)
  complex(c_double_complex), intent(out) :: prediction(nr_test,modes_test,3), pressure(nr_test,modes_test)
  real(c_double), intent(out) :: cfl_value

  call mpi_init_thread(MPI_THREAD_FUNNELED, tl_mpi, ierr)
  call pre_mpi()
  m_r = nr_test
  m_th = 3
  m_z0 = 3
  k_th0 = 6d0
  k_z0 = 2.6179938779914944d0
  eta = 0.868d0
  alpha = 0d0
  re_i = 200d0
  re_o = -200d0
  dt = 1.11d-5
  ic_p = 0d0
  ic_p(1,:) = [0.04d0, 0d0, 1d0]
  ic_p(2,:) = [0.006d0, 1d0, 0d0]
  call init_grid()
  call init_mpidist()
  call perturb_init()
  initial(:,:,1) = u_hat_mp%r
  initial(:,:,2) = u_hat_mp%th
  initial(:,:,3) = u_hat_mp%z
  call planner_fftw(n_th,n_z,.true.,1)
  call pre_timestep(.true.)
  call nonlinear(.false.,.true.,.false.)
  nonlinear_terms(:,:,1) = udu_hat_mp%r
  nonlinear_terms(:,:,2) = udu_hat_mp%th
  nonlinear_terms(:,:,3) = udu_hat_mp%z
  cfl_value = cfl
  call predictor()
  prediction(:,:,1) = u_hat_mp%r
  prediction(:,:,2) = u_hat_mp%th
  prediction(:,:,3) = u_hat_mp%z
  pressure = p_hat_mp
  call post_timestep()
  call destroyer_fftw()
  call post_mpi()
  call mpi_finalize(ierr)
end subroutine solver_units_reference
