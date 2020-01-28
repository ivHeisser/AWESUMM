program main
  USE precision
  USE init_setups
  USE odes
  USE newton_iter
  USE wall_model_ODEs
  implicit none
  integer :: n_l, n_h, i
  real(pr) :: wgh, l2(2)

  !real(pr), allocatable, dimension(:) :: utest, dutest, d2utest, duexact, d2uexact

  !real(pr), allocatable, dimension(:) :: u_ode, temp_ode
  !real(pr), allocatable, dimension(:) :: tmp_vec

  real(pr) :: u_el_les(1:3), p_el_les, T_el_les, tau_w_les, gradT_w_les, mu_w_les, rho_w_les
  real(pr) :: u_tau_local, Re_tau_local, Re_tau_dummy = 0.0_pr
  integer  :: nan_flag

  !!$interface 
  !!$   function wgh_ddy(i,n_l,n_h,h)
  !!$     USE precision
  !!$     integer :: k, n_l, n_h
  !!$     real(pr) :: wgh_ddy, h
  !!$   end function
  !!$end interface

  !!$n_l = -2 !-1 !0
  !!$n_h = 0 !1 !2

  !!$do i = n_l, n_h
  !!$  wgh = wgh_ddy(i, n_l, n_h, 2.0_pr)
  !!$  print *, i, wgh
  !!$end do

  !call read_input_ransode
  !call setup_lh_bounds

  !!$allocate(utest(npt), dutest(npt), duexact(npt))
  !!$allocate(d2utest(npt), d2uexact(npt))
  !!$utest(:) = sin(x_ode(:))
  !!$duexact(:) = cos(x_ode(:))
  !!$call ddy(utest, dutest, npt)
  !!$d2uexact(:) = -sin(x_ode(:))
  !!$call d2dy(utest, d2utest, npt)

  !!$open(1, file='test.dat', status='unknown')
  !!$l2 = 0.0_pr
  !!$do i = 1,npt
  !!$  write(1,'(5(es15.7))') x_ode(i), duexact(i), dutest(i), d2uexact(i), d2utest(i)
  !!$  l2(1) = l2(1) + (duexact(i)-dutest(i))**2
  !!$  l2(2) = l2(2) + (d2uexact(i)-d2utest(i))**2
  !!$end do
  !!$l2(:) = sqrt(l2(:)/npt)
  !!$print *, 'l2 error: ', l2(1:2)
  !!$close(1)

  !allocate(u_ode(npt), temp_ode(npt))
  !allocate(tmp_vec(npt))

  !call read_input_odes()
  !call read_input_newton()

  !call odes_initial(u_ode, temp_ode, npt, 0)
  !call newton(u_ode, temp_ode, npt)

  !!post-process
  !call u_eqn_preprocess(temp_ode, npt, 0) !re-calc rho and mu
  !call u_eqn(tmp_vec, u_ode, npt, u_tau_local, Re_tau_local, 1) !re-calc tau_w, u_tau, Re_tau, y_plus and mu_t

  !!! re-calculate the case with different boundary conditions at the el
  !!call odes_initial(u_ode, temp_ode, npt, 1)
  !!call newton(u_ode, temp_ode, npt)

  !!!post-process
  !!call u_eqn_preprocess(temp_ode, npt, 0) !re-calc rho and mu
  !!call u_eqn(tmp_vec, u_ode, npt, u_tau_local, Re_tau_local, 1) !re-calc tau_w, u_tau, Re_tau, y_plus and mu_t

  !u_el_les = (/1.5108914E-01_pr,  -3.1918912E-16_pr,  -7.3912856E-03_pr/)
  !u_el_les = (/0.3225_pr,  0.0_pr,  0.0_pr/)
           
  u_el_les = (/-4.9489516E-04, -2.1684043E-18, -1.1074377E-15/) !(/0.63, 0.00, 0.00/) !(/7.8394375E-02, 0.0000000E+00, -5.3176641E-02/) !(/7.6343562E-01_pr,  0.0000000E+00_pr,  -7.2015089E-02_pr/)
  p_el_les = 1.0468921E+00 !1.0434 !9.9033630E-01_pr !1.0105457E+00_pr !1.0_pr !9.6194234E-01_pr 
  T_el_les = 1.1467600E+00 !1.0899 !1.0437230E+00_pr !1.0234544E+00_pr !1.0_pr !8.9815031E-01_pr
  nan_flag = 0
  call wall_model_read_input
  call wall_model_eq(u_el_les, p_el_les, T_el_les, Re_tau_dummy, tau_w_les, gradT_w_les, mu_w_les, rho_w_les, nan_flag)

  !u_el_les = (/0.51_pr, 0.0_pr, 0.0_pr/)
  !p_el_les = 1.0_pr
  !T_el_les = 0.99_pr
  !nan_flag = 0
  !call wall_model_eq(u_el_les, p_el_les, T_el_les, Re_tau_dummy, tau_w_les, gradT_w_les, mu_w_les, rho_w_les, nan_flag)

  open(2, file='solns_ode.dat', status='unknown')
  write(2, '(A, 1x, 6(A, 1x, es15.7, 1x))') '%', 'tau_w', tau_w, 'u_tau', sqrt(tau_w/rho_ode(1)), 'Re_tau', sqrt(rho_ode(1)*tau_w)*Re/mu_ode(1), 'rho_w', rho_ode(1), 'temp_w', temp_ode(1), 'dTdy_w', dTdy_w
  write(2, '(A)') '% y      y^+      u      u^+      temp    rho     mu_t'
  do i = 1,npt
    write(2,'(7(es15.7))') x_ode(i), y_p_ode(i), u_ode(i), u_ode(i)/sqrt(tau_w/rho_ode(1)), temp_ode(i), rho_ode(i), mu_t_ode(i)
  end do
  close(2)
end program
