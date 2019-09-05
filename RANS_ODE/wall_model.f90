MODULE wall_model_ODEs
  USE precision
  USE init_setups
  USE odes
  USE newton_iter
  implicit none

  real(pr), allocatable, dimension(:) :: u_ode, temp_ode
  real(pr), allocatable, dimension(:) :: tmp_vec

CONTAINS

SUBROUTINE wall_model_read_input()
  implicit none

       CALL read_input_ransode()
       CALL read_input_odes()
       CALL read_input_newton()
END SUBROUTINE wall_model_read_input

SUBROUTINE wall_model_eq(u_el_local, p_el_local, T_el_local, Re_tau_input, tau_w_local, gradT_w_local, T_w_local, mu_w_local, rho_w_local, nan_flag, iter_w_local)
#ifndef TESTMODE
  USE parallel
  USE io_3D_vars
  USE pde
#endif
  implicit none

  integer, optional :: iter_w_local
  real(pr), intent(in) :: u_el_local(1:3), p_el_local, T_el_local, Re_tau_input
  real(pr) :: tau_w_local, gradT_w_local, T_w_local, mu_w_local, rho_w_local
  real(pr) :: u_tau_local, Re_tau_local
  integer  :: nan_flag, iter_out
  integer, save :: head_flag = 0

  u_el(1:3) = u_el_local(1:3)
  u_el_mag  = sqrt(sum(u_el_local(1:3)**2))
  p_el      = p_el_local
  temp_el   = T_el_local

  if (head_flag == 0) then
    call setup_lh_bounds

    allocate(u_ode(npt), temp_ode(npt))
    allocate(tmp_vec(npt))

  end if

#ifndef TESTMODE
  if (IC_restart_mode .EQ. 0) then
     if(it .GT. 1) THEN
       Re_tau_init = Re_tau_input
     end if
  else if (IC_restart_mode .NE. 0) then
     Re_tau_init = Re_tau_input
  end if
#endif
  
  call odes_initial(u_ode, temp_ode, npt, head_flag)
  call newton(u_ode, temp_ode, npt, iter_out)
  if(present(iter_w_local)) iter_w_local=iter_out

  !post-process
  call u_eqn_preprocess(temp_ode, npt, 0) !re-calc dTdy_w, rho and mu
  call u_eqn(tmp_vec, u_ode, npt, u_tau_local, Re_tau_local, 0) !re-calc tau_w, u_tau, Re_tau
  !call u_eqn(tmp_vec, u_ode, npt, u_tau_local, Re_tau_local, 1) !re-calc tau_w, u_tau, Re_tau, y_plus and mu_t

  tau_w_local   = tau_w
  gradT_w_local = dTdy_w
  T_w_local     = temp_ode(1)
  mu_w_local    = mu_ode(1) !non-dimensional molecular viscosity (mu^*/mu_ref)
  rho_w_local   = rho_ode(1)

  if (isnan(tau_w_local) .or. isnan(gradT_w_local) .or. isnan(mu_w_local) .or. isnan(rho_w_local)) then
#ifndef TESTMODE
  if (ransodes_debug) then
     write (*, '(I8, 1x, A)'), par_rank, 'some of the following return variables from wall_model_eq are NaN. Stop ...'
#else
     write (*, '(1x, A)'), 'some of the following return variables from wall_model_eq are NaN. Stop ...'
#endif
     write (*, '(A, 6(1x, es15.7))') 'u_el, p_el, T_el, Re_tau_in', u_el_local(1:3), p_el_local, T_el_local, Re_tau_input
     write (*, '(A, 4(1x, es15.7))') 'tau_w, gradT_w, mu_w, rho_w', tau_w_local, gradT_w_local, mu_w_local, rho_w_local
#ifndef TESTMODE
  end if
#endif
  nan_flag = 1
  end if

  head_flag = 1
END SUBROUTINE wall_model_eq

END MODULE wall_model_ODEs
