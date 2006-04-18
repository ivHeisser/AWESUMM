!
! Utility routines that act on vectors
!

MODULE vector_util_mod
  USE wlt_vars
  USE wlt_trns_mod

  IMPLICIT NONE
CONTAINS

FUNCTION div ( f, nlocal, jlev, meth)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                            INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal, dim), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal)    :: div

  INTEGER                            :: idim
  REAL (pr), DIMENSION (nlocal, dim) :: df, d2f



  idim = 1
  CALL c_diff_fast (f(:,idim), df, d2f, jlev, nlocal, meth, 10, 1, 1, 1) !--Backwards difference
  div =  df(:,idim)

  DO idim = 2, dim
     CALL c_diff_fast (f(:,idim), df, d2f, jlev, nlocal, meth, 10, 1, 1, 1) !--Backwards difference
     div = div + df(:,idim)
  END DO
END FUNCTION div


FUNCTION grad (f, nlocal, jlev, meth)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                       INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal,dim)          :: grad

  INTEGER :: idim
  REAL (pr), DIMENSION (nlocal, dim) :: df, d2f
!df unused variable !!


  CALL c_diff_fast (f, grad, d2f, jlev, nlocal, meth, 10, 1, 1, 1) !--Forward difference
END FUNCTION grad


SUBROUTINE cal_vort (u, w, nlocal)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nlocal  
  REAL (pr), DIMENSION (nlocal,dim) :: u, du1, du2, d2u
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3)), INTENT (OUT) :: w 
  INTEGER, PARAMETER :: meth=1



  w = curl ( u , nlocal, j_lev, meth)
END SUBROUTINE cal_vort

FUNCTION curl ( f, nlocal, jlev, meth)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                           INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3))   :: curl !curl of f
                                                       ! if dim=2 then w(1), dim==3 then w(1:3)
  INTEGER :: idim
  REAL (pr), DIMENSION (dim,nlocal,dim) :: df , d2f




  IF(dim==2) THEN
     !
     ! find first derivative
	 ! (second deriviative not done so pass df twice as a place filler for d2f)
	 !
     CALL c_diff_fast (f(:,1:dim), df, d2f, jlev, nlocal,meth, 10, dim, 1, dim)

	 !CALL c_diff_fast (f(:,2), df, d2f, jlev, nlocal,meth, 10, 1, 1, 1)
     curl(:,1) = df(2,:,1)
     !CALL c_diff_fast (f(:,1), df, d2f, jlev, nlocal,meth, 10, 1, 1, 1)
     curl(:,1) = curl(:,1) - df(1,:,2)
  ELSE IF(dim==3) THEN

     !
     ! find first derivative
	 ! (second deriviative not done so pass df twice as a place filler for d2f)
	 !
     CALL c_diff_fast (f(:,1:dim), df, d2f, jlev, nlocal,meth, 10, dim, 1, dim)

     !CALL c_diff_fast (f(:,1), df, d2f, jlev, nlocal,meth, 10, 1, 1, 1)
     curl(:,2) =    df(1,:,3)
     curl(:,3) =  - df(1,:,2)
     !CALL c_diff_fast (f(:,2), df, d2f, jlev, nlocal,meth, 10, 1, 1, 1)
     curl(:,1) =  - df(2,:,3)   
     curl(:,3) = curl(:,3) + df(2,:,1)
     !CALL c_diff_fast (f(:,3), df, d2f, jlev, nlocal,meth, 10, 1, 1, 1)
     curl(:,1) = curl(:,1) + df(3,:,2)
     curl(:,2) = curl(:,2) - df(3,:,1)
  END IF
END FUNCTION curl

!
! Do the cross product in 3d of u^v
!
FUNCTION cross_prod(u, v, nlocal)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER                            :: nlocal
  REAL (pr), DIMENSION (nlocal,dim)  :: u, v
  REAL (pr), DIMENSION (nlocal,dim)  :: cross_prod

  IF (dim ==3) THEN
     cross_prod(:,1) = u(:,2)*v(:,3) - u(:,3)*v(:,2)     
     cross_prod(:,2) = u(:,3)*v(:,1) - u(:,1)*v(:,3) 
     cross_prod(:,3) = u(:,1)*v(:,2) - u(:,2)*v(:,1) 
  ELSE 
     PRINT *,'ERROR: cross product only defined 3d'
  END IF

END FUNCTION cross_prod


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
SUBROUTINE Sij( u,nwlt, s ) 
  USE precision
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (1:nwlt,1:dim) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:nwlt,6) , INTENT (OUT):: s

  REAL (pr), DIMENSION (1:nwlt,dim) ::du, d2u
  REAL (pr), DIMENSION (1:nwlt) :: trace

  INTEGER, PARAMETER :: meth=1 ! used meth=1 to match calc_vort()
  INTEGER :: i


  ! du/dxi
  CALL c_diff_fast (u(:,1), du, d2u, j_lev, nwlt ,meth, 10, 1, 1, 1)
  
  s(:,1) = du(:,1) ! s_11
  s(:,4) = du(:,2) ! s_12
  IF(dim==3) s(:,5) = du(:,3) ! s_13

  ! dv/dxi
  CALL c_diff_fast (u(:,2), du, d2u, j_lev, nwlt ,meth, 10, 1, 1, 1)
  
  s(:,2) = du(:,2) ! s_22
  s(:,4) = 0.5_pr * ( s(:,4) + du(:,1) ) ! 0.5* (s_12 + s_21)
  IF(dim==3) s(:,6) = du(:,3) ! s_23
 
  ! dw/dxi
  IF(dim==3) THEN
     CALL c_diff_fast (u(:,3), du, d2u, j_lev, nwlt ,meth, 10, 1, 1, 1)
  
     s(:,3) = du(:,3) ! s_33
     s(:,5) = 0.5_pr * ( s(:,5) + du(:,1) ) ! 0.5* (s_13 + s_31)
     s(:,6) = 0.5_pr * ( s(:,6) + du(:,2) ) ! 0.5* (s_23 + s_32)
  END IF


  !
  ! Subtract trace 
  ! only makes sense in dim=3 case
  !
  DO i=1,nwlt
     trace(i) = (s(i,1) + s(i,2) + s(i,3)) /3.0_pr
     s(i,1:3) = s(i,1:3) - trace(i)
  END DO
  !PRINT *,'sij(), MINMAXVAL(trace(sij)) =', MINVAL(trace),MAXVAL(trace)
  !
  ! filter the components of Sij at >eps
  ! (We won't do this for now)
  !!CALL wlt_filt_wmask(s,6,u_g_mdl_gridfilt_mask)

 
END SUBROUTINE Sij



END MODULE vector_util_mod
