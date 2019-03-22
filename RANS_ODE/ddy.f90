subroutine ddy(u, du, nlocal)
  USE precision
  USE init_setups
  implicit none
  integer, intent(in) :: nlocal
  real(pr), dimension(nlocal), intent(in) :: u
  real(pr), dimension(nlocal) :: du
  integer :: i, k 

  do i = 1,nlocal
    du(i) = 0.0_pr
    do k = lh_diff_ode(1, 0, i-1), lh_diff_ode(1, 1, i-1)
      du(i) = du(i) + u(i+k)*wgh_df_ode(k,i-1)
    end do
  end do
  
end subroutine ddy
