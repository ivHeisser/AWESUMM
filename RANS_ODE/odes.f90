module odes
  USE precision
  USE init_setups
#ifndef TESTMODE
  USE equations_compressible 
#endif
  implicit none
  real(pr) :: u_el(1:3), u_el_mag, p_el, temp_el
#ifdef TESTMODE
  real(pr), PRIVATE :: Ma, gamma, c_p, Prt, Prt_t, kapp, A_p, temp_w, sutherland_const
  real(pr), PUBLIC  :: Re
#else
  real(pr), PRIVATE :: Re, Ma, gamma, c_p, Prt, Prt_t, kapp, A_p, temp_w!, sutherland_const
#endif
  real(pr), PUBLIC :: Re_tau_init
  real(pr) :: tau_w, dTdy_w 
  real(pr), allocatable, dimension(:) :: rho_ode, mu_ode, mu_t_ode, y_p_ode
  integer :: tempBC_flag ! temperature BC type: 0 - isothermal, 1 - adiabatic
#ifndef TESTMODE
  logical :: ransodes_debug
#endif

contains

subroutine read_input_odes()
#ifndef TESTMODE
  USE input_file_reader
  USE parallel
#endif
  implicit none

#ifdef TESTMODE
  Re    = 2.763e06_pr !9.36e05_pr !4.84e04_pr !1.0e05_pr !1.25e04_pr
  gamma = 1.4_pr
  Prt   = 0.72_pr
  Ma    = 0.875_pr !0.3_pr !
  c_p   = 1.0_pr/(gamma-1.0_pr)/Ma**2
#else
  Re    = 1.0_pr/mu_in(Nspec) !1.0e05_pr !1.25e04_pr
  gamma = gamm(1) !1.4_pr
  Prt   = cp_in(Nspec)/R_in(Nspec)/Re/kk_in(Nspec) !0.72_pr
  Ma     = sqrt(1.0_pr/F_compress/gamma) !0.875_pr !0.3_pr
  c_p    = R_in(Nspec)/(gamma-1.0_pr)/Ma**2 !1.0_pr/(gamma-1.0_pr)/Ma**2
#endif

#ifndef TESTMODE
  if (par_rank .EQ. 0) then
    print *, 'Re ', Re
    print *, 'gamma ', gamma
    print *, 'Prt ', Prt
    print *, 'Ma ', Ma
    print *, 'c_p ', c_p
  end if
#endif

#ifdef TESTMODE
  Prt_t = 0.90_pr
  kapp  = 0.41
  A_p   = 17.0_pr
  sutherland_const = 0.376599_pr
  Re_tau_init = 2.0e+03_pr !3.4845772E+02_pr !2.3285993E+03_pr !380.00_pr !563.00_pr !3000.0_pr
#else
  call input_real ('Prt_t',Prt_t,'stop', 'Prt_t: turbulent Pradtl number for the RANS ODEs')
  call input_real ('kapp', kapp, 'stop', 'kapp: Von Karman number for the RANS ODEs')
  call input_real ('A_p',  A_p,  'stop', 'A_p: parameter in the eddy visocisty formula for the RANS ODEs')
  call input_real ('Re_tau_init', Re_tau_init, 'stop', 'Re_tau_init: initial guess of Re_tau for the first initiailization of velocity in the RANS ODEs solver')
#endif

#ifdef TESTMODE
  tempBC_flag = 1 !0
  IF(tempBC_flag == 0) temp_w = 1.0_pr
#else
  call input_integer ('tempBC_flag', tempBC_flag, 'stop', 'tempBC_flag: temperature BC type for the RANS ODEs, 0 - isothermal, 1 - adiabatic')
  IF(tempBC_flag == 0) call input_real ('temp_w',  temp_w,  'stop', 'temp_w: dimensionless wall temperature for the RANS ODEs')

  ransodes_debug = .FALSE.
  call input_logical ('ransodes_debug', ransodes_debug, 'default', 'ransodes_debug: debug the RANS ODEs module.')
#endif
end subroutine read_input_odes

subroutine odes_initial(ulocal, temp, nlocal, flag)
  USE spalding
  implicit none
  integer :: nlocal, flag
  real(pr), dimension(nlocal) :: ulocal, temp
  real(pr) :: y_plus, u_plus, ulocal_rescale
  integer :: i

  !if (flag == 0) then

  !information from exchange layer
  !u_el(1)   = 0.5_pr
  !u_el(2:3) = 0.0_pr
  !p_el      = 1.0_pr
  !temp_el   = 1.0_pr

  !initialization
  !ulocal(:) = 0.0_pr + x_ode(:)*(sqrt(sum(u_el(1:3)**2))-0.0_pr)/(x_ode(nlocal)-0.0_pr)

  if (tempBC_flag == 0) then
    temp(:)   = temp_el*x_ode(:)/length_curv_ode + temp_w*(length_curv_ode-x_ode(:))/length_curv_ode
  else if (tempBC_flag == 1) then
    temp(:)   = temp_el
  end if

  !spalding profile
  ulocal = 0.0_pr
  do i = 2, nlocal
    y_plus = x_ode(i)*Re_tau_init
    CALL newton_iteration(u_plus, y_plus, func, dfunc, Re_tau_init)
    ulocal(i) = u_plus*Re_tau_init/Re
  end do

  ulocal_rescale   = u_el_mag/ulocal(nlocal)
  ulocal(1:nlocal) = ulocal(1:nlocal)*ulocal_rescale 
  
  !else if (flag == 1) then ! re-calculate the case with different boundary conditions at the el

  !!temp(nlocal)   = temp_el
  !temp(1:nlocal)  = temp(1:nlocal) + (temp_el - temp(nlocal))*x_ode(1:nlocal)/length_curv_ode

  !!ulocal(nlocal) = u_el_mag !sqrt(sum(u_el(1:3)**2))*1.01_pr
  !ulocal_rescale  = u_el_mag/ulocal(nlocal)
  !ulocal(1:nlocal)= ulocal(1:nlocal)*ulocal_rescale 

  !end if
  
end subroutine odes_initial

subroutine u_eqn_preprocess(temp, nlocal, flag)
  implicit none
  integer, intent(in) :: nlocal, flag
  real(pr), dimension(nlocal), intent(in) :: temp
  integer :: k
  
  if (flag == 0) then !post-process

  dTdy_w = 0.0_pr
  do k = lh_diff_ode(1,0,0), lh_diff_ode(1,1,0)
     dTdy_w = dTdy_w + temp(1+k)*wgh_df_ode(k,0) !d_y(T) at the wall
  end do

  else if (flag == 1) then !first newton interation

  if(allocated(rho_ode)) deallocate(rho_ode)
  allocate(rho_ode(1:nlocal))
  if(allocated(mu_ode)) deallocate(mu_ode)
  allocate(mu_ode(1:nlocal))

  end if !flag

  rho_ode(:) = p_el / temp(:)
  mu_ode(:)  = (1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*temp(:)**1.5_pr

end subroutine u_eqn_preprocess

subroutine u_eqn(g_u, ulocal, nlocal, u_tau, Re_tau, flag)
  implicit none
  integer, intent(in) :: nlocal, flag
  real(pr), dimension(nlocal), intent(in) :: ulocal
  real(pr), dimension(nlocal) :: du, flux
  real(pr), dimension(nlocal) :: g_u
  real(pr) :: u_tau, Re_tau
  integer :: k

  if (flag == 0) then !post-process

  tau_w = 0.0_pr
  do k = lh_diff_ode(1,0,0), lh_diff_ode(1,1,0)
     tau_w = tau_w + ulocal(1+k)*wgh_df_ode(k,0) !d_y(u) at the wall
  end do
  tau_w = mu_ode(1)/Re*tau_w
  u_tau = sqrt(tau_w/rho_ode(1))
  Re_tau= rho_ode(1)*u_tau*Re/mu_ode(1)

  return

  else if (flag == 1) then !first newton iteration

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

  !u_el(1) = ulocal(nlocal)
  !u_el(2:3) = 0.0_pr

  end if !flag

  y_p_ode(:) = sqrt(rho_ode(1)*tau_w)*x_ode(:)*Re/mu_ode(1)
  mu_t_ode(:)= kapp*x_ode(:)*sqrt(rho_ode(:)*tau_w)*(1-exp(-y_p_ode(:)/A_p))**2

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
