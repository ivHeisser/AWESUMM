MODULE wall_model_ODEs
  USE precision
  USE init_setups
  USE odes
  USE newton_iter
  implicit none

  real(pr), allocatable, dimension(:) :: u_ode, temp_ode
  real(pr), allocatable, dimension(:) :: tmp_vec

CONTAINS

SUBROUTINE wall_model_eq(u_el_local, p_el_local, T_el_local, tau_w_local, gradT_w_local, mu_w_local, rho_w_local)
  implicit none

  real(pr), intent(in) :: u_el_local(1:3), p_el_local, T_el_local
  real(pr) :: tau_w_local, gradT_w_local, mu_w_local, rho_w_local
  integer, save :: head_flag = 0

  u_el(1:3) = u_el_local(1:3)
  u_el_mag  = sqrt(sum(u_el_local(1:3)**2))
  p_el      = p_el_local
  temp_el   = T_el_local

  if (head_flag == 0) then
    call read_input_ransode
    call setup_lh_bounds

    allocate(u_ode(npt), temp_ode(npt))
    allocate(tmp_vec(npt))

    call read_input_odes()
    call read_input_newton()
  end if
  
  call odes_initial(u_ode, temp_ode, npt, head_flag)
  call newton(u_ode, temp_ode, npt)

  !post-process
  call u_eqn_preprocess(temp_ode, npt, 0) !re-calc dTdy_w, rho and mu
  call u_eqn(tmp_vec, u_ode, npt, 0) !re-calc tau_w, u_tau, Re_tau
  !call u_eqn(tmp_vec, u_ode, npt, 1) !re-calc tau_w, u_tau, Re_tau, y_plus and mu_t

  tau_w_local   = tau_w
  gradT_w_local = dTdy_w
  mu_w_local    = mu_ode(1)
  rho_w_local   = rho_ode(1)

  head_flag = 1
END SUBROUTINE wall_model_eq

END MODULE wall_model_ODEs
