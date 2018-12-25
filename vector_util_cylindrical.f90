!
! Utility routines that act on vectors
!

MODULE vector_util_mod_cylindrical
  USE debug_vars
  USE wlt_vars
  USE wlt_trns_mod
  USE field !u
  USE curvilinear
  USE curvilinear_mesh

  IMPLICIT NONE
CONTAINS

FUNCTION div_cylindrical ( f, nlocal, jlev, meth)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                            INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal, dim), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal)    :: div_cylindrical

  INTEGER                            :: idim
  REAL (pr), DIMENSION (dim,nlocal,dim) :: df, d2f

  IF(dim==1 ) THEN
      PRINT *, 'ERROR: cylindrical divergence is not defined in one dimension'
      STOP
  ELSE IF(dim==2) THEN

  CALL c_diff_fast (f(:,1:dim), df, d2f, jlev, nlocal, meth, 10, dim, 1, dim)
  
  div_cylindrical = 0.0_pr
  div_cylindrical = df(1,:,1) + df(2,:,2) + f(:,2)/u(:,n_map(2))

  ELSE IF(dim==3) THEN

  CALL c_diff_fast (f(:,1:dim), df, d2f, jlev, nlocal, meth, 10, dim, 1, dim)
  
  div_cylindrical = 0.0_pr
  div_cylindrical = df(1,:,1) + df(2,:,2) + f(:,2)/u(:,n_map(2)) + df(3,:,3)/u(:,n_map(2))

  END IF

END FUNCTION div_cylindrical


FUNCTION grad_cylindrical (f, nlocal, jlev, meth)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                       INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal,dim)          :: grad_cylindrical

  REAL (pr), DIMENSION (nlocal, dim) :: d2f
!df unused variable !!

  IF(dim==1 .OR. dim==2) THEN
  CALL c_diff_fast (f, grad_cylindrical, d2f, jlev, nlocal, meth, 10, 1, 1, 1) !!$!--Forward difference
  ELSE IF(dim==3) THEN

  CALL c_diff_fast (f, grad_cylindrical, d2f, jlev, nlocal, meth, 10, 1, 1, 1) !!$!--Forward difference
  grad_cylindrical(:,3) = grad_cylindrical(:,3)/u(:,n_map(2))

  END IF
END FUNCTION grad_cylindrical


FUNCTION grad_velgrad_cylindrical (grad, nlocal)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                       INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: grad
  REAL (pr), DIMENSION (nlocal,dim)          :: grad_velgrad_cylindrical

  IF(dim==1 .OR. dim==2) THEN
  grad_velgrad_cylindrical(:,1:dim) = grad(:,1:dim)
  ELSE IF(dim==3) THEN

  grad_velgrad_cylindrical(:,1:2) = grad(:,1:2)
  grad_velgrad_cylindrical(:,3) = grad(:,3)/u(:,n_map(2))

  END IF
END FUNCTION grad_velgrad_cylindrical

SUBROUTINE cal_vort_cylindrical (ulocal, w, nlocal)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nlocal  
  REAL (pr), DIMENSION (nlocal,dim) :: ulocal
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3)), INTENT (OUT) :: w 
  INTEGER, PARAMETER :: meth=1

  w = curl_cylindrical ( ulocal , nlocal, j_lev, meth)
END SUBROUTINE cal_vort_cylindrical

! Calculate the vorticity from the gradient of u; an optimization for performing
! multiple computations without repeated derivatives
SUBROUTINE cal_vort_velgrad_cylindrical (grad_u, ulocal, w, nlocal)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nlocal  
  REAL (pr), DIMENSION (dim,nlocal,dim) :: grad_u
  REAL (pr), DIMENSION (nlocal, dim), INTENT (IN) :: ulocal
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3)), INTENT (OUT) :: w 
  INTEGER, PARAMETER :: meth=1

  IF(dim==1) THEN
      PRINT *, 'ERROR: cylindrical vorticity is not defined in one dimension'
      STOP
  ELSE IF(dim==2) THEN
     w(:,1) =  grad_u(2,:,1) - grad_u(1,:,2)
  ELSE IF(dim==3) THEN
     w(:,1) =  grad_u(3,:,2) + ulocal(:,3)/u(:,n_map(2)) - grad_u(2,:,3)/u(:,n_map(2))
     w(:,2) =  grad_u(1,:,3)/u(:,n_map(2)) - grad_u(3,:,1)
     w(:,3) =  grad_u(2,:,1) - grad_u(1,:,2)
  END IF
END SUBROUTINE cal_vort_velgrad_cylindrical

! Calculate the magnitude of vorticity from the gradient of u; an optimization for performing
! multiple computations without repeated derivatives
SUBROUTINE cal_magvort_velgrad_cylindrical (ulocal, grad_u, wmod, nlocal)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nlocal  
  REAL (pr), DIMENSION (nlocal, dim), INTENT (IN) :: ulocal
  REAL (pr), DIMENSION (dim,nlocal,dim) :: grad_u
  REAL (pr), DIMENSION (nlocal), INTENT (OUT) :: wmod 
  INTEGER, PARAMETER :: meth=1

  IF(dim==1) THEN
      PRINT *, 'ERROR: cylindrical vorticity is not defined in one dimension'
      STOP
  ELSE IF(dim==2) THEN
     wmod(:) = ABS( grad_u(2,:,1) - grad_u(1,:,2) )
  ELSE IF(dim==3) THEN
     wmod(:) = SQRT( ( grad_u(3,:,2) + ulocal(:,3)/u(:,n_map(2)) - grad_u(2,:,3)/u(:,n_map(2)) )**2 &
                + ( grad_u(1,:,3)/u(:,n_map(2)) - grad_u(3,:,1) )**2 &
                + ( grad_u(2,:,1) - grad_u(1,:,2) )**2 ) 
  END IF

END SUBROUTINE cal_magvort_velgrad_cylindrical

FUNCTION curl_cylindrical ( f, nlocal, jlev, meth)
  USE precision
  USE pde
  USE share_consts
  USE util_vars
  IMPLICIT NONE

  INTEGER,                           INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3))   :: curl_cylindrical !curl of f
                                                       ! if dim=2 then w(1), dim==3 then w(1:3)  REAL (pr), DIMENSION (dim,nlocal,dim) :: df , d2f
  REAL (pr), DIMENSION (dim,nlocal,dim) :: df, d2f

  IF(dim==1) THEN
      PRINT *, 'ERROR: curl is not defined in one dimension'
      STOP
  ELSE IF(dim==2) THEN
     !
     ! find first derivative
     ! (second deriviative not done so pass df twice as a place filler for d2f)
     !
     CALL c_diff_fast (f(:,1:dim), df, d2f, jlev, nlocal,meth, 10, dim, 1, dim)

     curl_cylindrical(:,1) =  df(2,:,1) - df(1,:,2)
  ELSE IF(dim==3) THEN

     !
     ! find first derivative
     ! (second deriviative not done so pass df twice as a place filler for d2f)
     !
     CALL c_diff_fast (f(:,1:dim), df, d2f, jlev, nlocal,meth, 10, dim, 1, dim)

     curl_cylindrical(:,1) =  df(3,:,2) + f(:,3)/u(:,n_map(2)) - df(2,:,3)/u(:,n_map(2))
     curl_cylindrical(:,2) =  df(1,:,3)/u(:,n_map(2)) - df(3,:,1)
     curl_cylindrical(:,3) =  df(2,:,1) - df(1,:,2)
  END IF
END FUNCTION curl_cylindrical

!
! Calculate 6 unique components of Sij
!
! return result in s
! s(:,1) = s_11
! s(:,2) = s_22
! s(:,3) = s_33
! s(:,4) = s_12
! s(:,5) = s_13
! s(:,6) = s_23
!
! smon(:) == ||S||
SUBROUTINE Sij_cylindrical( ulocal, nlocal, s, smod, traceless) 
  USE precision
  USE parallel
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (1:nlocal,1:dim) , INTENT (IN) :: ulocal
  LOGICAL, INTENT(IN) :: traceless
  !REAL (pr), DIMENSION (1:nlocal,dim*(dim+1)/2) , INTENT (OUT):: s
  REAL (pr), DIMENSION (1:nlocal,3*(3+1)/2) , INTENT (OUT):: s
  REAL (pr), DIMENSION (1:nlocal) , INTENT (OUT):: smod

  REAL (pr), DIMENSION (dim,1:nlocal,dim) ::du, d2u

  INTEGER, PARAMETER :: meth=1 ! used meth=1 to match calc_vort()
  
  IF( BTEST(debug_level,1) ) THEN
     IF (par_rank.EQ.0) THEN
        WRITE(*,'(A)') "  "
        WRITE(*,'(A)') "Debug In Sij()" 
     END IF
  END IF
  
  ! dui/dxj
  CALL c_diff_fast (ulocal, du, d2u, j_lev, nlocal ,meth, 10, dim, 1, dim)  

  ! Compute the strain rate tensor from the gradient of u
  CALL Sij_velgrad_cylindrical( ulocal, du, nlocal, s, smod, traceless)
  
END SUBROUTINE Sij_cylindrical


!
! Calculate 6 unique components of Sij from gradient of u: optimization to
! combine multiple computations without repeated derivatives
!
! return result in s
! s(:,1) = s_11
! s(:,2) = s_22
! s(:,3) = s_33
! s(:,4) = s_12
! s(:,5) = s_13
! s(:,6) = s_23
!
! smon(:) == ||S||
SUBROUTINE Sij_velgrad_cylindrical( ulocal, grad_u, nlocal, s, smod, traceless) 
  USE precision
  USE parallel
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (1:nlocal,1:dim) , INTENT (IN) :: ulocal
  REAL (pr), DIMENSION (1:dim,1:nlocal,1:dim) , INTENT (IN) :: grad_u
  LOGICAL, INTENT(IN) :: traceless
  !REAL (pr), DIMENSION (1:nlocal,dim*(dim+1)/2) , INTENT (OUT):: s
  REAL (pr), DIMENSION (1:nlocal,3*(3+1)/2) , INTENT (OUT):: s
  REAL (pr), DIMENSION (1:nlocal) , INTENT (OUT):: smod

  INTEGER :: i,j,k, idim, nS
  REAL(pr) :: tmp1, tmp2
  
  IF( BTEST(debug_level,1) ) THEN
     IF (par_rank.EQ.0) THEN
        WRITE(*,'(A)') "  "
        WRITE(*,'(A)') "Debug In Sij_velgrad()" 
     END IF
  END IF

  IF(dim==1) THEN
      PRINT *, 'ERROR: cylindrical strain rate is not defined in one dimension'
      STOP
  END IF
  !IF(dim==1 .OR. dim==2) THEN
  !    PRINT *, 'ERROR: cylindrical strain rate is not defined in one/two dimension yet'
  !    STOP
  !ELSE IF(dim==3) THEN

  nS = 3*(3+1)/2

  !k = 0
  !DO i = 1, dim
  !   s(:,i) = grad_u(i,:,i) ! s_ii
  !   DO j = i+1, dim
  !      k= k + 1
  !      s(:,dim+k) = 0.5_pr * ( grad_u(i,:,j) + grad_u(j,:,i) ) ! 0.5* (dui/dxj + dui/dxi)
  !   END DO
  !END DO

  IF (dim==3) THEN
  s(:,1) = grad_u(1,:,1)
  s(:,2) = grad_u(2,:,2)
  s(:,3) =(grad_u(3,:,3) + ulocal(:,2))/u(:,n_map(2))
  s(:,4) = 0.5_pr * ( grad_u(1,:,2) + grad_u(2,:,1) )
  s(:,5) = 0.5_pr * ( grad_u(3,:,1) + grad_u(1,:,3)/u(:,n_map(2)) )
  s(:,6) = 0.5_pr * ( (grad_u(2,:,3)-ulocal(:,3))/u(:,n_map(2)) + grad_u(3,:,2) )
  ELSE IF (dim==2) THEN
  s(:,1) = grad_u(1,:,1)
  s(:,2) = grad_u(2,:,2)
  s(:,3) = ulocal(:,2)/u(:,n_map(2))
  s(:,4) = 0.5_pr * ( grad_u(1,:,2) + grad_u(2,:,1) )
  s(:,5) = 0.0_pr
  s(:,6) = 0.0_pr
  END IF
  
  !
  ! Subtract trace 
  ! only makes sense in dim=3 case
  !
  IF(traceless) THEN
     !Smod = SUM( s(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
     Smod = SUM( s(:,1:3), DIM=2 ) / 3.0_pr ! trace
     DO idim = 1, 3 !dim
        s(:,idim) = s(:,idim) - Smod ! makes it traceless
     END DO

  !END IF ! dim

  Smod =  SQRT( 2.0_pr*SUM( s(:,1:3)**2, DIM=2) + &
                4.0_pr*SUM( s(:,3+1:nS)**2, DIM=2) )
  END IF
  
  !debug
  IF( BTEST(debug_level,1) ) THEN
     DO i=1,nS
        tmp1 = MINVAL(s(:,i)); tmp2 = MAXVAL(s(:,i))
        CALL parallel_global_sum (REALMINVAL=tmp1)
        CALL parallel_global_sum (REALMAXVAL=tmp2)
        IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(sij) = ", tmp1, tmp2
     END DO
     tmp1 = MINVAL(Smod(:)); tmp2 = MAXVAL(Smod(:))
     CALL parallel_global_sum (REALMINVAL=tmp1)
     CALL parallel_global_sum (REALMAXVAL=tmp2)
     IF (par_rank.EQ.0) THEN
        WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(Smod) = ", tmp1, tmp2
        WRITE(*,'(A)') "END Debug In Sij()"
        WRITE(*,'(A)') "  "
     END IF
  END IF
  
END SUBROUTINE Sij_velgrad_cylindrical

!!
!! Calculate modu of Sij from gradient of u: optimization to
!! combine multiple computations without repeated derivatives
!!
!! smod(:) == ||S||
!SUBROUTINE modSij_velgrad_cylindrical( grad_u, nlocal, smod, traceless) 
!  USE precision
!  USE parallel
!  IMPLICIT NONE
!  INTEGER,    INTENT (IN) :: nlocal
!  REAL (pr), DIMENSION (1:dim,1:nlocal,1:dim) , INTENT (IN) :: grad_u
!  LOGICAL, INTENT(IN) :: traceless
!  REAL (pr), DIMENSION (1:nlocal) , INTENT (OUT):: smod
!
!  REAL (pr), DIMENSION (1:nlocal) :: smod_trace
!  INTEGER :: i,j,k
!
!  Smod(:) = 0.0_pr
!  Smod_trace = 0.0_pr
!  IF(traceless) THEN
!     DO i = 1, dim
!        Smod_trace(:) = Smod_trace(:) + grad_u(i,:,i) / REAL( dim, pr ) 
!     END DO
!  END IF 
!  DO i = 1, dim
!     Smod(:) = Smod(:) + 2.0_pr * ( grad_u(i,:,i) - Smod_trace(:) ) * ( grad_u(i,:,i) - Smod_trace(:) )  ! Diagonal terms
!     DO j = i+1, dim
!        Smod(:) = Smod(:) + 1.0_pr * ( grad_u(i,:,j) + grad_u(j,:,i) ) * ( grad_u(i,:,j) + grad_u(j,:,i) ) 
!     END DO
!  END DO
!  Smod(:) = SQRT( Smod(:) )
!
!END SUBROUTINE modSij_velgrad_cylindrical

!
! Calculate 3 unique components of Wij
!
! return result in s
! w(:,1) = W23=-0.5*curl(u)_1
! w(:,2) = W31=-0.5*curl(u)_2
! w(:,3) = W12=-0.5*curl(u)_3
!
! Wmod(:) == ||W||
SUBROUTINE Wij_cylindrical( ulocal, nlocal, W, Wmod) 
  USE precision
  USE parallel
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (1:nlocal,1:dim) , INTENT (IN) :: ulocal
  REAL (pr), DIMENSION (1:nlocal,3-MOD(dim,3)) , INTENT (OUT):: W  
  REAL (pr), DIMENSION (1:nlocal) , INTENT (OUT):: Wmod

  INTEGER, PARAMETER :: meth=1 ! used meth=1 to match calc_vort()
  INTEGER :: i
  REAL(pr) :: tmp1, tmp2
  

  w = curl_cylindrical ( ulocal , nlocal, j_lev, meth)

  w= -0.5_pr*w


  Wmod =  2.0_pr * SQRT( SUM( w(:,1:3-MOD(dim,3))**2, DIM=2) ) 
 
  !debug
  IF( BTEST(debug_level,1) ) THEN
     IF (par_rank.EQ.0) THEN
        WRITE(*,'(A)') "  "
        WRITE(*,'(A)') "Debug In Wij()" 
     END IF
     DO i=1,dim
        tmp1 = MINVAL(W(:,i)); tmp2 = MAXVAL(W(:,i))
        CALL parallel_global_sum (REALMINVAL=tmp1)
        CALL parallel_global_sum (REALMAXVAL=tmp2)
        IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(Wij) = ", tmp1, tmp2
     END DO
     IF (par_rank.EQ.0) THEN
        WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(Wmod) = ", MINVAL(Wmod(:)),MAXVAL(Wmod(:))
        WRITE(*,'(A)') "END Debug In Wij()"
        WRITE(*,'(A)') "  "
     END IF
  END IF
  
END SUBROUTINE Wij_cylindrical

END MODULE vector_util_mod_cylindrical
