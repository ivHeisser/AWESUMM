!
! This module contains utility routines that are used by all versions
! of the wavelet transform.
!

MODULE wlt_trns_util_mod
  USE wlt_trns_vars
  USE sizes
  USE util_vars
  USE precision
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

PURE FUNCTION ixyz2j (ixyz, Jmx) RESULT(j)
  USE precision
  USE wlt_vars
  IMPLICIT NONE 
  INTEGER, INTENT (IN):: Jmx
  INTEGER, DIMENSION(dim), INTENT (IN):: ixyz
  INTEGER :: i, j, k
  j = 1
  DO i = 1,dim
     k = 0
     DO WHILE (MOD(ixyz(i)+2**k, 2**(k+1)) /= 0 .AND. k < Jmx-1)
        k = k + 1
     END DO
     j = MAX(j,Jmx-k)
  END DO  

END FUNCTION ixyz2j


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

!------------- auxiliary routines for exctracting arrays or data from indx_DB

SUBROUTINE get_all_local_h (h_arr)
  USE precision
  USE sizes
  USE wlt_vars
  USE wlt_trns_vars

  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,dim), INTENT (INOUT)    :: h_arr(dim,nwlt)

  INTEGER, DIMENSION (dim)   :: ixyz
  INTEGER :: i, k, ii, j, j_df, wlt_type, face_type, idim
  INTEGER, DIMENSION(0:dim) :: i_p

  i_p(0) = 1
  DO i=1,dim
     i_p(i) = i_p(i-1)*(1+nxyz(i))
  END DO
  DO j = 1, j_lev
     DO wlt_type = MIN(j-1,1),2**dim-1
        DO face_type = 0, 3**dim - 1
           DO j_df = j, j_lev
              DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                 ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                 ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
                 i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                 DO idim = 1, dim
                    h_arr(idim,i) = MAX ( xx(MIN(ixyz(idim)+2**(j_lev-j_df),nxyz(idim)),idim) - xx(ixyz(idim),idim), &
                         xx(ixyz(idim),idim) - xx(MAX(ixyz(idim)-2**(j_lev-j_df),0),idim) )
                 END DO
              END DO
           END DO
        END DO
     END DO
  END DO

END SUBROUTINE get_all_local_h

!  returns iloc with shifted indices of all points of given face_type and j <= jlev
SUBROUTINE get_all_indices_by_face (face_type, jlev, nloc, iloc)
  USE precision
  USE sizes
  USE wlt_vars
  USE wlt_trns_vars

  IMPLICIT NONE
  INTEGER, INTENT (IN) :: face_type, jlev
  INTEGER, INTENT (OUT) :: nloc
  INTEGER, DIMENSION(nwlt), INTENT (OUT) :: iloc

  INTEGER :: dnloc
  INTEGER :: j, j_df, wlt_type
  
  nloc  = 0
  dnloc = 0
  DO j = 1, jlev
     DO wlt_type = MIN(j-1,1),2**dim-1
        DO j_df = j, j_lev
           dnloc = indx_DB(j_df,wlt_type,face_type,j)%length
           IF(dnloc > 0) THEN
              iloc(nloc+1:nloc+dnloc) = indx_DB(j_df,wlt_type,face_type,j)%p(1:dnloc)%i + indx_DB(jlev,wlt_type,face_type,j)%shift
              
			  ! error check REMOVE
			  IF( MINVAL(iloc(nloc+1:nloc+dnloc)) <= 0 ) THEN
			     PRINT *,'ERROR in get_all_indices_by_face '
				 STOP
			  END IF
			  nloc = nloc + dnloc
           END IF
        END DO
     END DO
  END DO

END SUBROUTINE get_all_indices_by_face

!  returns iloc with shifted indices of all points of given types
!  asssumes that data are provided on jlev <= j_lev
SUBROUTINE get_indices_and_cooridnates_by_types (wlt_types, face_types,&
  js, jlev, nloc, iloc, indx, deriv_lev_loc)
  USE precision
  USE sizes
  USE wlt_vars
  USE wlt_trns_vars
  IMPLICIT NONE
  INTEGER, DIMENSION(0:1), INTENT (IN) :: wlt_types, face_types, js
  INTEGER, INTENT(IN) :: jlev
  INTEGER, INTENT (OUT) :: nloc
  INTEGER, DIMENSION(nwlt), INTENT (OUT) :: iloc
  INTEGER, DIMENSION(nwlt,1:dim), INTENT (OUT) :: indx
  INTEGER, DIMENSION(nwlt), INTENT (OUT) :: deriv_lev_loc
  INTEGER :: wlt_type, face_type, k, j, j_df
  INTEGER, DIMENSION(0:dim) :: i_p
  INTEGER :: dnloc, ixyz
  
  nloc  = 0
  dnloc = 0
  i_p(0) = 1
  DO k=1,dim
     i_p(k) = i_p(k-1)*(1+nxyz(k))
  END DO
  DO j = MAX(1,js(0)), MIN(jlev,js(1))
     DO face_type = MAX(0,face_types(0)),MIN(3**dim-1,face_types(1))
        DO wlt_type = MAX(0,wlt_types(0)),MIN(2**dim-1,wlt_types(1))
           DO j_df = j, j_lev
              dnloc = indx_DB(j_df,wlt_type,face_type,j)%length
              IF(dnloc > 0) THEN
                 DO k = 1,dnloc
                    iloc(nloc+k) = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i + indx_DB(jlev,wlt_type,face_type,j)%shift
                    ixyz = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                    indx(nloc+k,1:dim) = INT(MOD(ixyz-1,i_p(1:dim))/i_p(0:dim-1))
                    deriv_lev_loc(nloc+k) = j_df ! derivatve level
				 END DO
                 nloc = nloc + dnloc
              END IF
           END DO
        END DO
     END DO
  END DO

END SUBROUTINE get_indices_and_cooridnates_by_types

!
! This routine creates internal indices from the indx_DB stucture.
! It is called from indices(_db) for both wrk and lines DB versions
! on restart or IC from restart file format.
!
SUBROUTINE create_indices_from_indx_BD()
  IMPLICIT NONE
  INTEGER i,j
  !------------ arrays used for indx_DB --------------------
  INTEGER :: j_df, j_lv, wlt_type, face_type, ishift, ibndr
  INTEGER :: face_dim, face_val
  INTEGER, DIMENSION(dim) :: wlt, face, ivec
  INTEGER, DIMENSION(0:dim) :: i_p, i_p_face, i_p_wlt
  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: face_assigned
  !---------------------------------------------------------
  
     !Creating lv_intrnl, lv_bnd, & indx from indx_DB
     i_p(0) = 1
     i_p_face(0) = 1
     DO i=1,dim
        i_p(i) = i_p(i-1)*(1+nxyz(i))
        i_p_face(i) = i_p_face(i-1)*3
     END DO
     IF(ALLOCATED(lv_intrnl)) DEALLOCATE(lv_intrnl)
     ALLOCATE(lv_intrnl(0:j_lev))
     face = 0 
     face_type = SUM((face+1)*i_p_face(0:dim-1))
     lv_intrnl(0) = 0
     DO j = 1, j_lev
        lv_intrnl(j) = lv_intrnl(j-1)
        DO wlt_type = MIN(j-1,1),2**dim-1
           DO j_df = j, j_lev
              lv_intrnl(j) = lv_intrnl(j) + indx_DB(j_df,wlt_type,face_type,j)%length  
           END DO
        END DO
     END DO
     nwlt = lv_intrnl(j_lev)
     IF(ALLOCATED(lv_bnd)) DEALLOCATE(lv_bnd) !changed
     ALLOCATE(lv_bnd(0:3,1:2*dim,0:j_lev)) !changed
     IF(ALLOCATED(face_assigned)) DEALLOCATE(face_assigned)
     ALLOCATE(face_assigned(0:3**dim-1,1:j_mx))
     face_assigned = .FALSE.
     face_assigned((3**dim-1)/2,:) = .TRUE. !internal points
     IF( MINVAL(prd(1:dim)) == 0 ) THEN !non-periodic at least in one direction
        DO i=1,2*dim
           IF(ibnd(i) == 1 .AND. prd(1) == 0) THEN 
              !left  boundary (xmin)
              face_dim = 1
              face_val =-1
           ELSE IF(ibnd(i) == 2 .AND. prd(1) == 0) THEN 
              !right boundary (xmax)
              face_dim = 1
              face_val = 1
           ELSE IF(ibnd(i) == 3 .AND. prd(2) == 0) THEN 
              !bottom boundary (ymin)
              face_dim = 2
              face_val =-1
           ELSE IF(ibnd(i) == 4 .AND. prd(2) == 0) THEN 
              !top boundary (ymax)
              face_dim = 2
              face_val = 1
           ELSE IF(dim == 3 .and. ibnd(i) == 5 .AND. prd(3) == 0) THEN 
              !bottom boundary (zmin)
              face_dim = 3
              face_val =-1
           ELSE IF(dim == 3 .and. ibnd(i) == 6 .AND. prd(3) == 0) THEN 
              !top boundary (zmax)
              face_dim = 3
              face_val = 1
           END IF
           DO j=1,j_lev  !--- the following do-loop changed to set up indicies for multilevel calculations.
              lv_bnd(0,i,j) = nwlt+1 
              lv_bnd(1,i,j) = nwlt   
              DO face_type = 0, 3**dim - 1
                 face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                 IF( face(face_dim) == face_val .AND. .NOT.face_assigned(face_type,j) ) THEN
                    face_assigned(face_type,j) = .TRUE.
                    DO wlt_type = MIN(j-1,1),2**dim-1
                       DO j_df = j, j_lev
                          nwlt = nwlt + indx_DB(j_df,wlt_type,face_type,j)%length
                          lv_bnd(1,i,j) = lv_bnd(1,i,j) + indx_DB(j_df,wlt_type,face_type,j)%length
                       END DO
                    END DO
                 END IF
              END DO
           END DO
        END DO
     END IF
     DEALLOCATE(face_assigned)
     ! update the lv_bnd(2:3, , ) 
     ! The 2:3 indices are for mappign the bnd points to the end of a lower level 
     ! in the flat u array. Used in diff_aux()
     DO j=1,j_lev
        i = 1
        lv_bnd(2,i,j) = lv_intrnl(j) + 1
        lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
        DO i=2,2*dim
           lv_bnd(2,i,j) = lv_bnd(3,i-1,j) + 1
           lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
        END DO
     END DO
 

END SUBROUTINE create_indices_from_indx_BD


END MODULE wlt_trns_util_mod
