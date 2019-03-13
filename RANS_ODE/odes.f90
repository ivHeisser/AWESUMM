module odes
  USE precision
  USE init_setups
  implicit none
  real(pr) :: u_el(1:3), p_el, temp_el
  real(pr) :: Re, Ma, gamm, c_p, Prt, Prt_t, sutherland_const, kapp, A_p
  real (pr) :: Re_tau_init
  real(pr) :: tau_w, u_tau, Re_tau, dTdy_w
  real(pr), allocatable, dimension(:) :: rho_ode, mu_ode, mu_t_ode, y_p_ode
  integer :: tempBC_flag ! temperature BC type: 0 - isothermal, 1 - adiabatic

contains

subroutine read_input_odes()
  implicit none

  Re   = 1.0e05_pr !1.25e04_pr
  Ma   = 0.875_pr !0.3_pr
  gamm = 1.4_pr
  Prt   = 0.72_pr
  Prt_t = 0.90_pr
  kapp = 0.41
  A_p  = 17.0_pr
  sutherland_const = 0.376599_pr
  c_p  = 1.0_pr/(gamm-1.0_pr)/Ma**2

  Re_tau_init = 3000.0_pr

  tempBC_flag = 1

end subroutine read_input_odes

subroutine odes_initial(ulocal, temp, nlocal, flag)
  USE spalding
  implicit none
  integer :: nlocal, flag
  real(pr), dimension(nlocal) :: ulocal, temp
  real(pr) :: y_plus, u_plus
  integer :: i

  if (flag == 0) then

  !information from exchange layer
  u_el(1)   = 0.5_pr
  u_el(2:3)   = 0.0_pr
  p_el    = 1.0_pr
  temp_el = 1.0_pr

  !initialization
  !ulocal(:) = 0.0_pr + x_ode(:)*(sqrt(sum(u_el(1:3)**2))-0.0_pr)/(x_ode(nlocal)-0.0_pr)
  temp(:)   = temp_el

  !spalding profile
  ulocal = 0.0_pr
  do i = 2, nlocal
    y_plus = x_ode(i)*Re_tau_init
    CALL newton_iteration(u_plus, y_plus, func, dfunc, Re_tau_init)
    ulocal(i) = u_plus*Re_tau_init/Re
  end do
  
  else if (flag == 1) then ! re-calculate the case with different boundary conditions at the el

  ulocal(nlocal) = sqrt(sum(u_el(1:3)**2))*1.01_pr
  temp(nlocal)   = 0.99_pr

  end if
  
end subroutine odes_initial

subroutine u_eqn_preprocess(temp, nlocal, flag)
  implicit none
  integer, intent(in) :: nlocal, flag
  real(pr), dimension(nlocal), intent(in) :: temp
  integer :: k
  
  if (flag == 1) then

  dTdy_w = 0.0_pr
  do k = lh_diff_ode(1,0,0), lh_diff_ode(1,1,0)
     dTdy_w = dTdy_w + temp(1+k)*wgh_df_ode(k,0) !d_y(T) at the wall
  end do

  if(allocated(rho_ode)) deallocate(rho_ode)
  allocate(rho_ode(1:nlocal))
  if(allocated(mu_ode)) deallocate(mu_ode)
  allocate(mu_ode(1:nlocal))

  end if !flag

  rho_ode(:) = p_el / temp(:)
  mu_ode(:)  = (1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*temp(:)**1.5_pr

end subroutine u_eqn_preprocess

subroutine u_eqn(g_u, ulocal, nlocal, flag)
  implicit none
  integer, intent(in) :: nlocal, flag
  real(pr), dimension(nlocal), intent(in) :: ulocal
  real(pr), dimension(nlocal) :: du, flux
  real(pr), dimension(nlocal) :: g_u
  integer :: k

  if (flag == 1) then

  tau_w = 0.0_pr
  do k = lh_diff_ode(1,0,0), lh_diff_ode(1,1,0)
     tau_w = tau_w + ulocal(1+k)*wgh_df_ode(k,0) !d_y(u) at the wall
  end do
  tau_w = mu_ode(1)/Re*tau_w
  u_tau = sqrt(tau_w/rho_ode(1))
  Re_tau= rho_ode(1)*u_tau*Re/mu_ode(1)

  if(allocated(y_p_ode)) deallocate(y_p_ode)
  allocate(y_p_ode(1:nlocal))
  if(allocated(mu_t_ode)) deallocate(mu_t_ode)
  allocate(mu_t_ode(1:nlocal))

  y_p_ode(:) = sqrt(rho_ode(1)*tau_w)*x_ode(:)*Re/mu_ode(1)
  mu_t_ode(:)= kapp*x_ode(:)*sqrt(rho_ode(:)*tau_w)*(1-exp(-y_p_ode(:)/A_p))**2

  u_el(1) = ulocal(nlocal)
  u_el(2:3) = 0.0_pr
  
  end if !flag

  call ddy(ulocal, du, nlocal)
  flux(:) = (mu_ode(:)/Re + mu_t_ode(:))*du(:)
  call ddy(flux, g_u, nlocal)
end subroutine u_eqn

subroutine u_Deqn(diag_l, diag_m, diag_h, ulocal, nlocal)
  implicit none
  integer, intent(in) :: nlocal
  real(pr), dimension(nlocal), intent(in) :: ulocal 
  real(pr), dimension(nlocal) :: du
  real(pr), dimension(nlocal) :: diag_l, diag_m, diag_h
  integer :: k, i

  diag_l = 0.0_pr
  diag_m = 0.0_pr
  diag_h = 0.0_pr
  call ddy( (mu_ode(:)/Re + mu_t_ode(:)), du, nlocal)
  !middel of the domain
  do i = 2,nlocal-1
    diag_l(i) = du(i)*wgh_df_ode(lh_diff_ode(1,0,i-1),i-1) + (mu_ode(i)/Re + mu_t_ode(i))*wgh_d2f_ode(lh_diff_ode(2,0,i-1),i-1)
    diag_m(i) = du(i)*wgh_df_ode(0,i-1) + (mu_ode(i)/Re + mu_t_ode(i))*wgh_d2f_ode(0,i-1)
    diag_h(i) = du(i)*wgh_df_ode(lh_diff_ode(1,1,i-1),i-1) + (mu_ode(i)/Re + mu_t_ode(i))*wgh_d2f_ode(lh_diff_ode(2,1,i-1),i-1)
  end do
end subroutine u_Deqn

subroutine u_BC(diag_l, diag_m, diag_h, g_u, nlocal)
  implicit none
  integer :: nlocal
  real(pr), dimension(nlocal) :: diag_l, diag_m, diag_h, g_u
  
  !boundary conditions
  ! Dirichlet BC
  diag_m(1) = 1.0_pr
  diag_h(1) = 0.0_pr
  g_u(1) = 0.0_pr

  diag_l(npt) = 0.0_pr
  diag_m(npt) = 1.0_pr
  g_u(npt) = 0.0_pr
end subroutine u_BC

subroutine temp_eqn_preprocess(ulocal, dudy, nlocal)
  implicit none
  integer, intent(in) :: nlocal
  real(pr), dimension(nlocal), intent(in) :: ulocal
  real(pr), dimension(nlocal) :: dudy

  call ddy(ulocal, dudy, nlocal)
end subroutine temp_eqn_preprocess

subroutine temp_eqn(g_temp, temp, ulocal, dudy, nlocal)
  implicit none
  integer, intent(in) :: nlocal
  real(pr), dimension(nlocal), intent(in) :: temp, ulocal, dudy
  real(pr), dimension(nlocal) :: du, flux
  real(pr), dimension(nlocal) :: g_temp
  integer :: k

  tau_w = 0.0_pr
  do k = lh_diff_ode(1,0,0), lh_diff_ode(1,1,0)
     tau_w = tau_w + ulocal(1+k)*wgh_df_ode(k,0) !d_y(u) at the wall
  end do
  tau_w = mu_ode(1)/Re*tau_w
  u_tau = sqrt(tau_w/rho_ode(1))
  Re_tau= rho_ode(1)*u_tau*Re/mu_ode(1)

  y_p_ode(:) = sqrt(rho_ode(1)*tau_w)*x_ode(:)*Re/mu_ode(1)
  mu_t_ode(:)= kapp*x_ode(:)*sqrt(rho_ode(:)*tau_w)*(1-exp(-y_p_ode(:)/A_p))**2

  call ddy(temp, du, nlocal)
  flux(:) = (mu_ode(:)/Re + mu_t_ode(:))*ulocal(:)*dudy(:) + (mu_ode(:)/Re/Prt + mu_t_ode(:)/Prt_t)*c_p*du(:)
  call ddy(flux, g_temp, nlocal)
end subroutine temp_eqn

subroutine temp_Deqn(diag_l, diag_m, diag_h, temp, ulocal, dudy, nlocal)
  implicit none
  integer, intent(in) :: nlocal
  real(pr), dimension(nlocal), intent(in) :: temp, ulocal, dudy
  real(pr), dimension(nlocal) :: du, flux
  real(pr), dimension(nlocal) :: diag_l, diag_m, diag_h
  real(pr), dimension(nlocal) :: dmu, dmu_t
  integer :: k, i

  !d(mu)/d(temp)
  dmu(:)  = (1.0_pr+sutherland_const)/(temp(:)+sutherland_const)**2*(1.5_pr*sqrt(temp(:))*(temp(:)+sutherland_const)-temp(:)**1.5)
  !d(mu_t)/d(temp)
  dmu_t(:)= 0.5_pr*sqrt(tau_w/rho_ode(:))*(-p_el/temp(:)**2)*kapp*x_ode(:)*(1-exp(-y_p_ode(:)/A_p))**2

  call ddy(temp, du, nlocal)
  flux(:) = (dmu(:)/Re + dmu_t(:))*ulocal(:)*dudy(:) + (dmu(:)/Re/Prt + dmu_t(:)/Prt_t)*c_p*du(:)
  call ddy(flux, du, nlocal)

  diag_l = 0.0_pr
  diag_m = 0.0_pr
  diag_h = 0.0_pr

  diag_m(:) = du(:)

  call ddy( (mu_ode(:)/Prt/Re*c_p + mu_t_ode(:)/Prt_t*c_p), du, nlocal)
  !middel of the domain
  do i = 2,nlocal-1
     diag_l(i) = diag_l(i) + du(i)*wgh_df_ode(lh_diff_ode(1,0,i-1),i-1) + (mu_ode(i)/Re/Prt*c_p + mu_t_ode(i)/Prt_t*c_p)*wgh_d2f_ode(lh_diff_ode(2,0,i-1),i-1)
     diag_m(i) = diag_m(i) + du(i)*wgh_df_ode(0,i-1) + (mu_ode(i)/Re/Prt*c_p + mu_t_ode(i)/Prt_t*c_p)*wgh_d2f_ode(0,i-1)
     diag_h(i) = diag_h(i) + du(i)*wgh_df_ode(lh_diff_ode(1,1,i-1),i-1) + (mu_ode(i)/Re/Prt*c_p + mu_t_ode(i)/Prt_t*c_p)*wgh_d2f_ode(lh_diff_ode(2,1,i-1),i-1)
  end do
end subroutine temp_Deqn

subroutine temp_BC(diag_l, diag_m, diag_h, g_temp, nlocal)
  implicit none
  integer :: nlocal
  real(pr), dimension(nlocal) :: diag_l, diag_m, diag_h, g_temp
  real(pr), allocatable, dimension(:) :: tmp_vec
  integer :: k, i

  !boundary conditions
  if(tempBC_flag == 1) then ! adiabatic, i.e. Neumann BC

  if(allocated(tmp_vec)) deallocate(tmp_vec)
  k = lh_diff_ode(1,1,0)-lh_diff_ode(1,0,0)+1
  allocate(tmp_vec(k))
  i = 1
  do k = lh_diff_ode(1,0,0), lh_diff_ode(1,1,0)
    tmp_vec(i) = wgh_df_ode(k,0)
    i = i+1
  end do

  !Eliminate the temp(3) term on eqn(1), i.e. 
  !from
  !A1*temp(1) + B1*temp(2) + C1*temp(3) = g_temp(1) 
  !A2*temp(1) + B2*temp(2) + C2*temp(3) = g_temp(2)
  !to
  !(C2*A1-C1*A2)*temp(1) + (C2*B1-C1*B2)*temp(2) + (C2*C1-C1*C2)*temp(3) = C2*g_temp(1)-C1*g_temp(2) ! Neumann BC
  !           A2*temp(1) +            B2*temp(2) +            C2*temp(3) = g_temp(2)
  diag_m(1) = diag_h(2)*tmp_vec(1) - tmp_vec(3)*diag_l(2)
  diag_h(1) = diag_h(2)*tmp_vec(2) - tmp_vec(3)*diag_m(2)
  g_temp(1) = diag_h(2)*0.0_pr     - tmp_vec(3)*g_temp(2)

  else if (tempBC_flag == 0) then ! isothermal, i.e. Dirichlet BC

  diag_m(1) = 1.0_pr
  diag_h(1) = 0.0_pr
  g_temp(1) = 0.0_pr

  end if

  ! Dirichlet BC
  diag_l(npt) = 0.0_pr
  diag_m(npt) = 1.0_pr
  g_temp(npt) = 0.0_pr
end subroutine temp_BC

end module odes
