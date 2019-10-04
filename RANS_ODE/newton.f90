module newton_iter
  USE precision
  real(pr) :: relax_f(1:2) !relaxation factor for newton iteration
  real(pr) :: tol
  integer  :: maxit

contains

subroutine read_input_newton()
  USE precision
#ifndef TESTMODE
  USE input_file_reader
#endif
  implicit none
 
#ifdef TESTMODE
  !relax_f(1:2) = (/0.3,0.1/)
  write(*,*) 'Please enter relaxation factors for u and temp eqns, respectively'
  read(*,*) relax_f(1:2)
#else
  call input_real_vector ('relax_factors',relax_f(1:2),2,'stop',' relaxation factors for u and temp ODEs, respectively')
#endif

  maxit = 1000
  !write(*,*) 'Please enter maxit'
  !read(*,*) maxit 

  tol = 1.0e-07_pr
end subroutine read_input_newton

subroutine newton(ulocal, temp, nlocal, iter_out)
  USE precision
  USE odes
  USE thomas
  implicit none
  integer :: nlocal, iter_out
  real(pr), dimension(nlocal) :: ulocal, temp
  real(pr), dimension(nlocal) :: dulocal, dtemp
  real(pr), dimension(nlocal) :: dudy, g_u, g_temp, diag_l, diag_m, diag_h
  real(pr) :: u_tau_local, Re_tau_local

  integer :: i
  real(pr):: l2_error(1:2), scl(1:2), res(1:2)

#ifdef TESTMODE
  open(11, file='residual.log', status='unknown', position='append')
  write(11, '(A, A, A)') 'Initial residual ', ' Iter. No. ', '  l2_error(du)'
#endif
  !Iteration
  do i = 1, maxit
    call u_eqn_preprocess(temp, nlocal, i)
    call u_eqn(g_u, ulocal, nlocal, u_tau_local, Re_tau_local, i)
    call u_Deqn(diag_l, diag_m, diag_h, ulocal, nlocal)
    call u_BC(diag_l, diag_m, diag_h, g_u, nlocal)

    !tri-diagonal matix direct solver (Thomas's algorithm)
    call tdma(diag_l, diag_m, diag_h, -g_u, dulocal, 1, nlocal)
    ulocal = (dulocal + ulocal)*relax_f(1) + ulocal*(1.0_pr-relax_f(1))
    scl(1) = sqrt(sum(ulocal(:)**2)/nlocal)
    l2_error(1) = sqrt(sum(dulocal(:)**2)/nlocal)/scl(1)
    res(1) = sqrt(sum(g_u(:)**2)/nlocal)/scl(1)

    call temp_eqn_preprocess(ulocal, dudy, nlocal)
    call temp_eqn(g_temp, temp, ulocal, dudy, nlocal)
    call temp_Deqn(diag_l, diag_m, diag_h, temp, ulocal, dudy, nlocal)
    call temp_BC(diag_l, diag_m, diag_h, g_temp, nlocal)

    !tri-diagonal matix direct solver (Thomas's algorithm)
    call tdma(diag_l, diag_m, diag_h, -g_temp, dtemp, 1, nlocal)
    temp = (dtemp + temp)*relax_f(2) + temp*(1.0_pr-relax_f(2))
    scl(2) = sqrt(sum(temp(:)**2)/nlocal)
    l2_error(2) = sqrt(sum(dtemp(:)**2)/nlocal)/scl(2)
    res(2) = sqrt(sum(g_temp(:)**2)/nlocal)/scl(1)

#ifdef TESTMODE
    write(11, '(es15.7, I4, es15.7)') sum(res(1:2))/2.0_pr, i, sum(l2_error(1:2))/2.0_pr
#endif
    if ( sum(l2_error(1:2))/2.0_pr .le. tol ) exit
  end do
#ifdef TESTMODE
  close(11)
#endif

  iter_out = i-1

end subroutine newton

end module newton_iter
