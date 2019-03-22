subroutine d2dy(u, d2u, nlocal)
  USE precision
  USE init_setups
  implicit none
  integer, intent(in) :: nlocal
  real(pr), dimension(nlocal), intent(in) :: u
  real(pr), dimension(nlocal) :: d2u
  integer :: i, k 

  do i = 1,nlocal
    d2u(i) = 0.0_pr
    do k = lh_diff_ode(2, 0, i-1), lh_diff_ode(2, 1, i-1)
      d2u(i) = d2u(i) + u(i+k)*wgh_d2f_ode(k,i-1)
    end do
  end do
  
end subroutine d2dy
