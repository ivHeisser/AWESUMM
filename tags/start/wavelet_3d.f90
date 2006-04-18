!
! This module contains utility routines that are used by all versions
! of the wavelet transform.
!

MODULE wlt_trns_util_mod
  IMPLICIT NONE

  !TEST
!   TYPE DERIV_ACCEL
!     INTEGER :: ix_l
!     INTEGER :: ix_h
!  END TYPE DERIV_ACCEL
!  TYPE (DERIV_ACCEL) , DIMENSION(:,:,:,:,:)   , ALLOCATABLE, SAVE :: ix_lh_diff_db ! 
   
CONTAINS

!
!************ AUXILIARY INDEXING FUNCTIONS *********************
!
PURE FUNCTION ij2j (ij, j)
  USE precision
  IMPLICIT NONE 
  INTEGER, INTENT (IN) :: ij, j
  INTEGER :: ij2j
  INTEGER :: k
  k = 0

  DO WHILE (MOD(ij+2**k, 2**(k+1)) /= 0 .AND. k < j-1)
     k = k + 1
  END DO
  ij2j = j-k
END FUNCTION ij2j

!
!*************************************************************
!
FUNCTION wgh (k, i, i_l, i_h, istep, i_prd, nx, x)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: k, i, i_l, i_h, istep, i_prd, nx
  REAL (pr), DIMENSION(0:nx), INTENT (IN) :: x
  REAL (pr) :: wgh
  INTEGER :: iprd1, iprd2, l, ip, ipm, kp
  REAL (pr) :: prd1, prd2

  IF(i_prd == 1) THEN
     iprd1 = 1
     iprd2 = 1
     DO l = i_l, k-1
        iprd1 = iprd1*(2*l+1)
        iprd2 = iprd2*2*(l-k)
     END DO
     DO l = k+1, i_h
        iprd1 = iprd1*(2*l+1)
        iprd2 = iprd2*2*(l-k)
     END DO
     wgh = REAL (iprd1, pr) / REAL (iprd2, pr)
  ELSE
     prd1 = 1.0_pr
     prd2 = 1.0_pr
     kp = i+(2*k+1)*istep
     DO ipm = i_l, k-1
        ip = i+(2*ipm+1)*istep
        prd1 = prd1*(x(i)-x(ip))
        prd2 = prd2*(x(kp)-x(ip))
     END DO
     DO ipm = k+1,i_h
        ip = i+(2*ipm+1)*istep
        prd1 = prd1*(x(i)-x(ip))
        prd2 = prd2*(x(kp)-x(ip))
     END DO
     wgh = prd1/prd2
  END IF
END FUNCTION wgh

FUNCTION diff_wgh (k, i, i_l, i_h, istep, i_prd, nx, x, h)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: k, i, i_l, i_h, istep, i_prd, nx
  REAL (pr), DIMENSION(0:nx), INTENT (IN) :: x
  REAL (pr), INTENT (IN) :: h
  REAL (pr) :: diff_wgh
  INTEGER :: iprd1, iprd2, l
  REAL (pr) :: prd1, prd2

  IF(i_prd == 1) THEN
     IF (k == 0) THEN
        diff_wgh = 0.0_pr
        DO l = i_l, -1
           diff_wgh = diff_wgh - 1.0_pr / REAL (l, pr)
        END DO
        DO l = 1, i_h
           diff_wgh = diff_wgh - 1.0_pr / REAL (l, pr)
        END DO
     ELSE
        iprd1 = 1
        iprd2 = 1
        !********* Numerator **************
        DO l =  i_l, k-1
           iprd2 = iprd2*(l-k)
        END DO
        DO l = k+1, i_h
           iprd2 = iprd2*(l-k)
        END DO
        !********* Denominator **************
        DO l = i_l, MIN (0, k) - 1
           iprd1 = iprd1*l
        END DO
        DO l = MIN (0, k) + 1, MAX (0, k) - 1
           iprd1 = iprd1*l
        END DO
        DO l = MAX (0, k) + 1, i_h
           iprd1 = iprd1*l
        END DO
        diff_wgh = - REAL (iprd1, pr) / REAL (iprd2, pr)
     END IF
     diff_wgh=diff_wgh/h
  ELSE
     IF (k == 0) THEN
        diff_wgh = 0.0_pr
        DO l = i_l, -1
           diff_wgh = diff_wgh + 1.0_pr / ( x(i)-x(i+istep*l) )
        END DO
        DO l = 1, i_h
           diff_wgh = diff_wgh + 1.0_pr / ( x(i)-x(i+istep*l) )
        END DO
     ELSE
        prd1 = 1.0_pr
        prd2 = 1.0_pr
        !********* Numerator **************
        DO l =  i_l, k-1
           prd2 = prd2*( x(i+istep*k)-x(i+istep*l) )
        END DO
        DO l = k+1, i_h
           prd2 = prd2*( x(i+istep*k)-x(i+istep*l) )
        END DO
        !********* Denominator **************
        DO l = i_l, MIN (0, k) - 1
           prd1 = prd1*( x(i)-x(i+istep*l) )
        END DO
        DO l = MIN (0, k) + 1, MAX (0, k) - 1
           prd1 = prd1*( x(i)-x(i+istep*l) )
        END DO
        DO l = MAX (0, k) + 1, i_h
           prd1 = prd1*( x(i)-x(i+istep*l) )
        END DO
        diff_wgh = prd1/prd2
     END IF
  END IF
END FUNCTION diff_wgh

FUNCTION diff2_wgh (k, i, i_l, i_h, istep, i_prd, nx, x, h)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: k, i, i_l, i_h, istep, i_prd, nx
  REAL (pr), DIMENSION(0:nx), INTENT (IN) :: x
  REAL (pr), INTENT (IN) :: h
  REAL (pr) :: diff2_wgh
  INTEGER :: iprd1, iprd2, iprd3, l, ll, lr
  REAL (pr) :: prd1, prd2, prd3
      
  IF(i_prd == 1) THEN
     iprd1 = 0
     iprd2 = 1
     !*********Numerator **************
     DO l = i_l, k-1
        iprd2 = iprd2*(l-k)
     END DO
     DO l = k+1, i_h
        iprd2 = iprd2*(l-k)
     END DO
     !*********Denominator **************
     DO l = i_l, i_h
        IF (l /= k) THEN
           DO lr = i_l, i_h
              IF (lr /= k .AND. lr /= l) THEN
                 iprd3 = 1
                 DO ll = i_l, i_h
                    IF (ll /= k .AND. ll /= lr .AND. ll /= l) THEN
                       iprd3 = iprd3*ll
                    END IF
                 END DO
                 iprd1 = iprd1 + iprd3
              END IF
           END DO
        END IF
     END DO
     diff2_wgh = REAL (iprd1, pr) / REAL (iprd2, pr)/ h**2
  ELSE
     prd1 = 0.0_pr
     prd2 = 1.0_pr
     !********* Numerator **************
     DO l =  i_l, k-1
        prd2 = prd2*( x(i+istep*k)-x(i+istep*l) )
     END DO
     DO l = k+1, i_h
        prd2 = prd2*( x(i+istep*k)-x(i+istep*l) )
     END DO
     !*********Denominator **************
     DO l = i_l, i_h
        IF (l /= k) THEN
           DO lr = i_l, i_h
              IF (lr /= k .AND. lr /= l) THEN
                 prd3 = 1.0_pr
                 DO ll = i_l, i_h
                    IF (ll /= k .AND. ll /= lr .AND. ll /= l) THEN
                       prd3 = prd3*( x(i)-x(i+istep*ll) )
                    END IF
                 END DO
                 prd1 = prd1 + prd3
              END IF
           END DO
        END IF
     END DO
     diff2_wgh = prd1/prd2
  END IF
END FUNCTION diff2_wgh


PURE FUNCTION imp6(i) RESULT(iarray)
  IMPLICIT NONE 
  INTEGER, INTENT (IN) :: i
  INTEGER, DIMENSION(6):: iarray

  iarray(1)=INT(i/100000)                         
  iarray(2)=INT((i-100000*iarray(1))/10000)            
  iarray(3)=INT((i-100000*iarray(1)-10000*iarray(2))/1000)  
  iarray(4)=INT((i-100000*iarray(1)-10000*iarray(2)-1000*iarray(3))/100)  
  iarray(5)=INT((i-100000*iarray(1)-10000*iarray(2)-1000*iarray(3)-100*iarray(4))/10)  
  iarray(6)=INT((i-100000*iarray(1)-10000*iarray(2)-1000*iarray(3)-100*iarray(4)-10*iarray(5))) 

END FUNCTION imp6



END MODULE wlt_trns_util_mod
