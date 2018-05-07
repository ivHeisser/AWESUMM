SUBROUTINE iteration_wake(x, f, df, a1, a2, a3, a4, a5, a6)
  USE precision
  IMPLICIT NONE
  REAL (pr) :: x, xn, tol, floor, a1, a2, a3, a4, a5, a6
  INTEGER :: maxit, i
  INTERFACE 
    FUNCTION f(x, a1, a2, a3, a4, a5, a6)
      USE precision
      IMPLICIT NONE
      REAL (pr) :: x, f, a1, a2, a3, a4, a5, a6
    END FUNCTION f

    FUNCTION df(x, a1, a2, a3, a4, a5)
      USE precision
      IMPLICIT NONE
      REAL (pr) :: x, df, a1, a2, a3, a4, a5
    END FUNCTION df
  END INTERFACE

  tol = 1.0e-07_pr
  floor = 1.0e-64_pr
  maxit = 1000

  x=0.5_pr
  DO i = 1, maxit
     IF (abs(df(x, a1, a2, a3, a4, a5)) .LE. floor) THEN
       print *, 'df is too small in newton iteration. STOP!'
       STOP
     END IF
     xn = x - f(x, a1, a2, a3, a4, a5, a6)/df(x, a1, a2, a3, a4, a5)

     IF ( abs(x-xn) .LE. tol*abs(xn) ) EXIT
     x = xn
  END DO
     
END SUBROUTINE iteration_wake

FUNCTION func_wake(x, a1, a2, a3, a4, a5, a6)
  USE precision
  IMPLICIT NONE
  REAL (pr) :: x, func_wake, a1, a2, a3, a4, a5, a6

  !x = (R2*COS(theta1) - R1*COS(theta0) + U0*COS(theta0))*t**2 - U0*COS(theta0)*t + R1*COS(theta0)
  !y = (R2*SIN(theta1) - R1*SIN(theta0) + U0*SIN(theta0))*t**2 - U0*SIN(theta0)*t + R1*SIN(theta0)

  func_wake = ((a2*COS(a4) - a1*COS(a3) + a5*COS(a3))*x**2 - a5*COS(a3)*x + a1*COS(a3))**2 &
            + ((a2*SIN(a4) - a1*SIN(a3) + a5*SIN(a3))*x**2 - a5*SIN(a3)*x + a1*SIN(a3))**2 - a6**2

END FUNCTION func_wake

FUNCTION dfunc_wake(x, a1, a2, a3, a4, a5)
  USE precision
  IMPLICIT NONE
  REAL (pr) :: x, dfunc_wake, a1, a2, a3, a4, a5

  dfunc_wake = 2.0_pr*((a2*COS(a4) - a1*COS(a3) + a5*COS(a3))*x**2 - a5*COS(a3)*x + a1*COS(a3)) &
               *((a2*COS(a4) - a1*COS(a3) + a5*COS(a3))*2.0_pr*x - a5*COS(a3)) &
             + 2.0_pr*((a2*SIN(a4) - a1*SIN(a3) + a5*SIN(a3))*x**2 - a5*SIN(a3)*x + a1*SIN(a3)) &
               *((a2*SIN(a4) - a1*SIN(a3) + a5*SIN(a3))*2.0_pr*x - a5*SIN(a3))

END FUNCTION dfunc_wake

program main 
  USE precision
  IMPLICIT NONE

  INTERFACE 
    FUNCTION func_wake(x, a1, a2, a3, a4, a5, a6)
      USE precision
      IMPLICIT NONE
      REAL (pr) :: x, func_wake, a1, a2, a3, a4, a5, a6
    END FUNCTION func_wake

    FUNCTION dfunc_wake(x, a1, a2, a3, a4, a5)
      USE precision
      IMPLICIT NONE
      REAL (pr) :: x, dfunc_wake, a1, a2, a3, a4, a5
    END FUNCTION dfunc_wake
  END INTERFACE

  REAL(pr) :: R1, R2, R3, R4, R5, R6, t, x, y
  REAL (pr), PARAMETER :: pi = atan(1.0_pr)*4.0_pr, &
                          theta0 = 75.0_pr/180.0_pr*pi, &
                          theta1 = 20.0_pr/180.0_pr*pi, &
                          U0 = -2.0_pr

  REAL (pr), PARAMETER :: s_wall =  1000000.0_pr, & !20000.0_pr, & !                 ! Stretching factor for the wall region, Dr(i+1)/Dr(i) = s_wall^(1/nx)
                          s_wake = 1.01_pr, &                ! Stretching factor for the wake region
                          psi_wall = 0.56_pr, & !0.5_pr, & !0.8_pr, & !                ! fraction of the  computational domain in the 'wall' region for radial stretching
                          radial_trans_param = 50.0_pr      ! Parameter controlling transition from wall to wake stretching 
  REAL(pr) ::             phi_wall                          ! fraction of azimuthal points in the 'envelope of the wake'
  INTEGER, PARAMETER :: dim = 2
  INTEGER, PARAMETER :: j_mx = 5
  REAL(pr) :: stretch_const, frac, tmp1, tmp2

  INTEGER, ALLOCATABLE, DIMENSION(:) :: mxyz, nxyz, prd
  REAL(pr), ALLOCATABLE, DIMENSION(:) :: support, theta_wake, dr
  REAL(pr), ALLOCATABLE, DIMENSION(:,:) :: xx, coords_x, coords_y
  REAL(pr), ALLOCATABLE, DIMENSION(:,:) :: user_mapping
  REAL(pr), ALLOCATABLE, DIMENSION(:,:,:) :: soln

  INTEGER :: i, j, nlocal, imin, shift, k


  ALLOCATE(mxyz(1:dim), nxyz(1:dim), prd(1:dim))
  mxyz(1:2) = (/40, 36/)
  nxyz(1:2) = mxyz(1:2)*2**(j_mx-1)
  prd(1:2) = (/0, 1/)

  nlocal = PRODUCT(nxyz(1:dim)+1-prd(1:dim))
  ALLOCATE(xx(MAXVAL(nxyz(1:dim)+1-prd(1:dim)),1:dim))
  ALLOCATE(dr(MAXVAL(nxyz(1:dim)+1-prd(1:dim))))
  ALLOCATE(user_mapping(nlocal,1:3))
  ALLOCATE(theta_wake(nxyz(1)+1-prd(1)))

  R1 = 0.5_pr
  R2 = 1.00501202 !1.005232 !0.500232 !20.0_pr !2.06_pr
  R3 = 0.0_pr
  R4 = 2.0_pr*pi

  DO i = 1, nxyz(1)+1-prd(1)
    xx(i,1) = (R2-R1)/nxyz(1)*(i-1) + R1
  END DO

  DO i = 1, nxyz(2)+1-prd(2)
    xx(i,2) = (R4-R3)/nxyz(2)*(i-1) + R3
  END DO

  user_mapping = 0.0_pr
  DO j = 1, nxyz(2)+1-prd(2)
    shift = (j-1)*(nxyz(1)+1-prd(1))
    DO i = 1, nxyz(1)+1-prd(1)
       user_mapping(shift+i, 1) = xx(i, 1)
       user_mapping(shift+i, 2) = xx(j, 2)
    END DO
  END DO

  IF(ALLOCATED(support)) DEALLOCATE(support); ALLOCATE(support(nxyz(1)+1-prd(1)))

  !radial coordinates calculation
  stretch_const = 1.0_pr + (R2-1.0_pr)/(1.0_pr - s_wake)
  support = 0.5_pr - 0.5_pr * TANH( radial_trans_param*(xx(1:nxyz(1)+1-prd(1),1) - (psi_wall*(R2-R1)+R1)  ) )
  xx(1:nxyz(1)+1-prd(1),1) = ( stretch_const - (stretch_const-R1)*EXP( (xx(1:nxyz(1)+1-prd(1),1)-R1 )/( R2-R1) * log(s_wall) ) ) * support &
      + ( ( - (stretch_const-R1)*EXP( psi_wall * log(s_wall))*log(s_wall)  )*( (xx(1:nxyz(1)+1-prd(1),1)-R1 )/( R2-R1) - psi_wall ) &
        + stretch_const - (stretch_const-R1)*EXP( psi_wall * log(s_wall) ) )*(1.0_pr - support)

  !stretch_const = R1 + (R2-R1)/(1.0_pr - s_wall)
  !xx(1:nxyz(1)+1-prd(1),1) = stretch_const - (stretch_const-R1)*EXP( (xx(1:nxyz(1)+1-prd(1),1)-R1 )/( R2-R1) * log(s_wall) )

  open ( unit=5, file='dr_vs_r.xyz', status='unknown' )
  DO i=1,nxyz(1)-prd(1)
    dr(i) = xx(i+1,1)-xx(i,1)
    write(5, *), dr(i), xx(i+1,1)
  END DO

  open ( unit=6, file='drr_vs_r.xyz', status='unknown' )
  DO i=1,nxyz(1)-prd(1)-1
    dr(i) = xx(i+1,1)-xx(i,1)
    write(6, *), dr(i+1)/dr(i), xx(i+1,1)
  END DO

  R5 = MINVAL(xx(1:nxyz(1)+1-prd(1),1))
  R6 = MAXVAL(xx(1:nxyz(1)+1-prd(1),1))

  DO i = 1, nxyz(1)+1-prd(1)
      CALL iteration_wake(t, func_wake, dfunc_wake, R5, R6, theta0, theta1, U0, xx(i,1))
      x = (R6*COS(theta1) - R5*COS(theta0) + U0*COS(theta0))*t**2 - U0*COS(theta0)*t + R5*COS(theta0)
      !y = (R6*SIN(theta1) - R5*SIN(theta0) + U0*SIN(theta0))*t**2 - U0*SIN(theta0)*t + R5*SIN(theta0)
      theta_wake(i) = acos(x/xx(i,1))
  END DO

  IF(ALLOCATED(support)) DEALLOCATE(support); ALLOCATE(support(nlocal))

  stretch_const = 1.0_pr + (R2-1.0_pr)/(1.0_pr - s_wake)
  support = 0.5_pr - 0.5_pr * TANH( radial_trans_param*(user_mapping(:,1) - (psi_wall*(R2-R1)+R1)  ) )
  user_mapping(:,1) = ( stretch_const - (stretch_const-R1)*EXP( (user_mapping(:,1)-R1 )/( R2-R1) * log(s_wall) ) ) * support &
      + ( ( - (stretch_const-R1)*EXP( psi_wall * log(s_wall))*log(s_wall)  )*( (user_mapping(:,1)-R1 )/( R2-R1) - psi_wall ) &
        + stretch_const - (stretch_const-R1)*EXP( psi_wall * log(s_wall) ) )*(1.0_pr - support)

  !stretch_const = R1 + (R2-R1)/(1.0_pr - s_wall)
  !user_mapping(:,1) =  stretch_const - (stretch_const-R1)*EXP( (user_mapping(:,1)-R1 )/( R2-R1) * log(s_wall) ) 

  phi_wall = theta0/pi

  DO i = 1, nlocal
    imin = MINLOC(ABS(user_mapping(i,1)-xx(1:nxyz(1)+1-prd(1),1)), DIM=1)
    IF ( user_mapping(i,2) .LE. phi_wall*pi ) THEN
      frac = (user_mapping(i,2) - R3)/((phi_wall*pi)-R3)
      user_mapping(i,2) = frac*(theta_wake(imin)-R3)+R3
    ELSE IF ( user_mapping(i,2) .GE. R4-phi_wall*pi ) THEN
      frac = (user_mapping(i,2) - (R4-phi_wall*pi))/(R4 - (R4-phi_wall*pi))
      user_mapping(i,2) = frac*(R4-(R4-theta_wake(imin)))+(R4-theta_wake(imin))
    ELSE 
      frac = (user_mapping(i,2) - phi_wall*pi) / (R4-2.0_pr*phi_wall*pi)
      tmp1 = frac * (R4 - 2.0_pr*theta_wake(imin)) + theta_wake(imin)
      tmp2 = (0.5_pr + 0.5_pr * TANH( 3.5_pr * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.5_pr  ) + 1.0e-10_pr )) * (R4 - 2.0_pr*theta_wake(imin)) + theta_wake(imin)
      frac = (user_mapping(i,1) - R5)/(R6 - R5)
      user_mapping(i,2) = frac*(tmp2-tmp1)+tmp1
    END IF
  END DO

  DO i = 1, nlocal
    tmp1 = user_mapping(i,1) * COS(user_mapping(i,2))
    tmp2 = user_mapping(i,1) * SIN(user_mapping(i,2))
    user_mapping(i,1) = tmp1
    user_mapping(i,2) = tmp2
  END DO

  ALLOCATE(coords_x(nxyz(1)+1-prd(1),nxyz(2)+1-prd(2)))
  ALLOCATE(coords_y(nxyz(1)+1-prd(1),nxyz(2)+1-prd(2)))

  DO j = 1, nxyz(2)+1-prd(2)
    shift = (j-1)*(nxyz(1)+1-prd(1))
    coords_x(1:nxyz(1)+1-prd(1),j) = user_mapping(shift+1:shift+nxyz(1)+1-prd(1), 1) 
  END DO
  DO j = 1, nxyz(2)+1-prd(2)
    shift = (j-1)*(nxyz(1)+1-prd(1))
    coords_y(1:nxyz(1)+1-prd(1),j) = user_mapping(shift+1:shift+nxyz(1)+1-prd(1), 2) 
  END DO

  open ( unit=1, form='unformatted', file='coords_2d_bi.xyz', status='unknown' )
  write(1) nxyz(1)+1-prd(1), nxyz(2)+1-prd(2)
  write(1) (( coords_x(i,j), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2))), (( coords_y(i,j), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2)))
  close ( unit=1, status='keep' )

  open ( unit=2, form='formatted', file='coords_2d.xyz', status='unknown' )
  write(2,*) nxyz(1)+1-prd(1), nxyz(2)+1-prd(2)
  write(2,*) (( coords_x(i,j), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2))), (( coords_y(i,j), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2)))
  close ( unit=2, status='keep' )

  !ALLOCATE(soln(nxyz(1)+1-prd(1),nxyz(2)+1-prd(2),4))

  !soln(:,:,1) = 1.0_pr
  !soln(:,:,2) = 1.0_pr
  !soln(:,:,3) = 0.0_pr
  !soln(:,:,4) = 1.0_pr

  !open ( unit=2, form='formatted', file='soln_tec.dat', status='unknown' )
  !write(2,'(A)') 'VARIABLES = "X" "Y" "rho" "rho u" "rho v" "E" '
  !write(2,'(A)') 'ZONE '
  !write(2,'(1X, A, I8)', advance='no') 'I = ', nxyz(1)+1-prd(1)
  !write(2,'(1X, A, I8)', advance='yes') 'J = ', nxyz(2)+1-prd(2)
  !write(2,'(A)') 'ZONETYPE = Ordered, DATAPACKING = BLOCK'
  !write(2,*) (( coords_x(i,j), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2))), (( coords_y(i,j), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2)))
  !write(2,*) ((( soln(i,j,k), i=1,(nxyz(1)+1-prd(1))), j=1,(nxyz(2)+1-prd(2))), k=1,4)
  !close ( unit=2, status='keep' )

end program main
