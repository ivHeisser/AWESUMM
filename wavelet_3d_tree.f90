! tree
MODULE wlt_trns_mod
!!$  USE precision
!!$  USE debug_vars
!!$  USE wlt_vars
!!$  USE wavelet_filters_vars
!!$  USE wlt_trns_util_mod
!!$  USE wlt_trns_vars
!!$  USE io_3D_vars
!!$  USE sizes
!!$  USE additional_nodes 
!!$  USE tree_structure
  IMPLICIT NONE
  PRIVATE


!==========================================================================================================================

  PUBLIC :: adapt_grid, &
       c_diff_diag, &
       c_diff_diag_bnd, &
       c_diff_fast,  &
       c_diff_fast_db, &
       c_wlt_trns, &
       c_wlt_trns_interp, &
       c_wlt_trns_interp_free, & 
       c_wlt_trns_interp_setup, &
       c_wlt_trns_mask, &
       get_indices_by_coordinate,&
       init_DB, &
       local_lowpass_filt, &
       mdl_filt_EPSplus, &
       release_memory_DB, &
       update_db_from_u, &
       update_u_from_db_noidices,  &
       weights, &
       wlt_filt, &
       wlt_interpolate
  
CONTAINS


!**************************************************************************
! Begin wavelet transform subroutines
!**************************************************************************
!
! modified to have variable level input-output capability
!
!  u_in       1D data array input to be transformed
!  u_out      1D data array that is the result of the transform
!  indx_in    Index between wrk array and 1D u_in() array:  wrk(indx_in(i,1),indx_in(i,2)) = u_in(i)
!  indx_out   Index between wrk array and 1D u_out() array:  u_out(i)=wrk(indx_out(i,1),indx_out(i,2))
!  nwlt_in    Number of active points in input 1D array
!  nwlt_out   Number of active points in output 1D array
!  j_in       Forward transform is done from level j_in to  1
!  j_out      Inverse transform is done from level  1 to  j_outc
!  j_lev_in   Seems to be functionally the same as j_in  ????
!  j_lev_out  Seems to be functionally the same as j_out ????
!  wlt_fmly   Wavelet transform family based on order or type, e.g. Sweldens wavelts of differnt order, Haar, etc.
!  i_coef     If 1 then do forward transform, If -1 then do inverse transform
!
!PRIVATE

!
! Top level call to do a forward or inverse wlt transform on
! components in u(1:nwlt_in,:)  whose position in mask is .TRUE.
! mask_index locates masked vars in uin/u_out
!
SUBROUTINE c_wlt_trns_mask(u_in, u_out, ie, mask, mask2, use_second_mask, old2new, &
                           nwlt_in, nwlt_out, j_lev_in, j_lev_out, wlt_fmly, i_coef, &
						   do_update_db_from_u_mask, do_update_u_from_db_mask)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nwlt_in, nwlt_out, j_lev_in, j_lev_out, wlt_fmly, i_coef
  INTEGER, INTENT(IN) ::  ie
  LOGICAL, INTENT(IN) :: mask(1:ie) , mask2(1:ie)! transform elements in u whose position in mask is .TRUE.
  LOGICAL, INTENT(IN) :: use_second_mask, old2new
  LOGICAL, INTENT(IN) :: do_update_db_from_u_mask, do_update_u_from_db_mask
  REAL (pr), DIMENSION (1:nwlt_in,ie), INTENT (INOUT) :: u_in
  REAL (pr), DIMENSION (1:nwlt_out,ie), INTENT (INOUT) :: u_out
  INTEGER :: i

  !
  ! wrk version of c_wlt_trns_mask()
  ! defaults to 
  ! do_update_db_from_u_mask = .true. , do_update_u_from_db_mask = .true.

!!$  DO i = 1,ie
!!$    IF( mask(i) .OR. (use_second_mask .AND. mask2(i)) ) THEN
!!$       IF(old2new) THEN
!!$          CALL c_wlt_trns_wrk(u_in(1:nwlt_in,n_var_index(i)), u_out(1:nwlt_out,n_var_index(i)),&
!!$               indx_old, indx, nwlt_in, nwlt_out,&
!!$               j_lev_in, j_lev_out, j_lev_in, j_lev_out, wlt_fmly, i_coef)
!!$       ELSE
!!$          CALL c_wlt_trns_wrk(u_in(1:nwlt_in,n_var_index(i)), u_out(1:nwlt_out,n_var_index(i)),&
!!$               indx, indx, nwlt_in, nwlt_out,&
!!$               j_lev_in, j_lev_out, j_lev_in, j_lev_out, wlt_fmly, i_coef)
!!$       END IF
!!$    END IF
!!$  END DO
END SUBROUTINE c_wlt_trns_mask

!
! Top level call to do a forward or inverse wlt transform on
! components mn_var,mx_var of u_in and put the result in u_out
!
!PUBLIC
!Oleg: the code outside DB does not need to use indx_old, it alwasy does transform on j_lev
!thus the high-level transfrom syntax is changed to reflect this
!OLD SYNTAX: c_wlt_trns(u_in, u_out, ie, mn_var,mx_var, indx_in, indx_out,&
!                       nwlt_in, nwlt_out, j_in, j_out, j_lev_in, j_lev_out, i_coef)
SUBROUTINE c_wlt_trns (u, ie, mn_var, mx_var, wlt_fmly, i_coef)
  USE precision
  USE sizes
  USE wlt_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: wlt_fmly, i_coef
  INTEGER, INTENT(IN) :: mn_var,mx_var, ie
  REAL (pr), DIMENSION (1:nwlt,ie), INTENT (INOUT) :: u
  INTEGER :: i

!!$  DO i = mn_var,mx_var
!!$     CALL c_wlt_trns_wrk(u(1:nwlt,i), u(1:nwlt,i),  indx, indx, nwlt, nwlt,&
!!$          j_lev, j_lev, j_lev, j_lev, wlt_fmly, i_coef)
!!$  END DO

END SUBROUTINE c_wlt_trns

!**************************************************************************
! Begin wavelet transform subroutines
!**************************************************************************
!PUBLIC
SUBROUTINE wlt_filt(u, nwlt, j_in, j_filt, regime)
  USE precision
  USE util_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nwlt, j_in, j_filt, regime
  REAL (pr), DIMENSION (1:nwlt), INTENT (INOUT) :: u
  INTEGER :: i,ibndr


!!$  IF(regime == 0 .AND. j_filt < j_in ) THEN
!!$     u(lv_intrnl(j_filt)+1:lv_intrnl(j_in))= 0.0_pr
!!$     DO ibndr=1,2*dim
!!$        u(lv_bnd(0,ibndr,j_filt):lv_bnd(1,ibndr,j_in)) = 0.0_pr
!!$     END DO
!!$   ELSE IF(regime == 1 .AND. j_filt < j_in ) THEN ! zonal filtering (filtering outside of the zone)
!!$      DO i = lv_intrnl(j_filt)+1,lv_intrnl(j_in)
!!$         IF( .NOT.(xyzzone(1,1)<=x(i,1).AND.x(i,1)<=xyzzone(2,1).AND. &
!!$              xyzzone(1,2)<=x(i,2).AND.x(i,2)<=xyzzone(2,2).AND. &
!!$              xyzzone(1,3)<=x(i,3).AND.x(i,3)<=xyzzone(2,3))) THEN 
!!$            u(i)=0.0_pr 
!!$         END IF 
!!$      END DO
!!$      DO ibndr=1,2*dim
!!$         DO i = lv_bnd(0,ibndr,j_filt),lv_bnd(1,ibndr,j_in)
!!$         IF( .NOT.(xyzzone(1,1)<=x(i,1).AND.x(i,1)<=xyzzone(2,1).AND. &
!!$              xyzzone(1,2)<=x(i,2).AND.x(i,2)<=xyzzone(2,2).AND. &
!!$              xyzzone(1,3)<=x(i,3).AND.x(i,3)<=xyzzone(2,3))) THEN 
!!$            u(i)=0.0_pr
!!$         END IF 
!!$         END DO
!!$      END DO
!!$   END IF
END SUBROUTINE wlt_filt

SUBROUTINE mdl_filt_EPSplus( filt_mask, u_in, scl, leps, ne_local) 
  USE precision
  USE main_vars
  USE share_consts
  USE pde
  USE sizes
  USE field
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: ne_local  
  REAL (pr), DIMENSION (1:nwlt,1:ne_local) , INTENT (IN) :: u_in
  REAL (pr), DIMENSION (1:nwlt) , INTENT (INOUT) :: filt_mask
  REAL (pr) , INTENT (IN)   :: scl(1:ne_local)
  REAL (pr) , INTENT (IN)   :: leps ! local epsilon
  INTEGER :: i,ie

!!$  i_c_init = .FALSE. ! tell significant_wlt() to redefine new grid for i_c if necessary
!!$  i_c = .FALSE.
!!$  DO ie = 1, ne_local
!!$     CALL significant_wlt (u_in(1:nwlt,ie), scl(ie)*leps, nwlt, j_lev, j_lev, j_mx, j_mn, nxyz)
!!$  END DO
!!$
!!$  DO ie = 1, ne_local
!!$     CALL adjacent_wlt (u_in(1:nwlt,ie), scl(ie)*leps, nwlt, &
!!$             ij_adj, adj_type, j_lev, j_lev, j_mn, j_mx, ie, ne_local )
!!$  END DO
!!$
!!$  CALL reconstr_check (i_c, HIGH_ORDER, NORMAL, nxyz, j_lev)
!!$
!!$  FORALL (i=1:nwlt, i_c(indx(i,1),indx(i,2),indx(i,3)) ) 
!!$     filt_mask(i) = 1.0_pr
!!$  END FORALL

END SUBROUTINE mdl_filt_EPSplus
!
! 
!**************************************************************************
!
! Find spacial derivatives, vector version
! Calls the old c_diff_fast for each value in second arg of u
!
!
! Arguments
!u, du, d2u, j_in, nlocal, meth, meth1, 
! ID Sets which derivative is done 
!    10 - do first derivative
!    11 - do first and secont derivative
!    01 - do second derivative
!    if ID > 0 then the second derivative is central difference D_central
!    if ID < 0 then the second derivative is D_upwind followed by D_downwind
! meth  - order of the method, high low,
!
!  dimensions of u are u(1:nlocal,1:ie) 
!  derivative is done on  u(1:nlocal,mn_var:mx_var)
!PUBLIC
SUBROUTINE c_diff_fast(u, du, d2u, j_in, nlocal, meth, id, ie, mn_var, mx_var )
  USE precision
  USE sizes
  USE wlt_vars    ! dim
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
  INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
  INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
!  INTEGER, INTENT(IN) ::  mn_varD2, mx_varD2 ! min and max of second index of u that we are doing the 2nd derivatives for.
  INTEGER :: i, idim
  REAL (pr), DIMENSION (1:nlocal, ie), INTENT (IN) :: u
  REAL (pr), DIMENSION (ie, 1:nlocal,dim), INTENT (INOUT) :: du,d2u

!!$  IF( debug_c_diff_fast>=1) THEN
!!$     PRINT *,'c_diff_fast() enter' !debug
!!$     DO i = 1,ie
!!$         WRITE(*,'( "minmax u(:,",i2.2,") ", 2(G20.12,1X) )') &
!!$		     i, MINVAL(u(:,i)),MAXVAL(u(:,i)) !debug 
!!$     END DO 
!!$  END IF
!!$   
!!$  DO i = mn_var, mx_var
!!$	CALL c_diff_fast_wrk(i, u, du , d2u, j_in, nlocal, ie, meth, id)
!!$  END DO
!!$
!!$  IF( debug_c_diff_fast>=1) THEN
!!$     PRINT *,'c_diff_fast()' !debug
!!$     DO i = 1,mx_var-mn_var+1
!!$       DO idim = 1,dim
!!$         WRITE(*,'( "minmax du(",i2.2,":,",i2.2,") ", 2(G20.12,1X) )') &
!!$  	          i,idim,MINVAL(du(i,:,idim)),MAXVAL(du(i,:,idim)) !debug 
!!$  	   ENDDO
!!$     END DO
!!$
!!$	 IF(MOD(id,10) == 1 ) THEN ! du2 was calculated, so print it out also
!!$		 DO i = 1,mx_var-mn_var+1
!!$		   DO idim = 1,dim
!!$			 WRITE(*,'( "minmax d2u(",i2.2,":,",i2.2,") ", 2(G20.12,1X) )') &
!!$  				  i,idim,MINVAL(d2u(i,:,idim)),MAXVAL(d2u(i,:,idim)) !debug 
!!$  		   ENDDO
!!$		 END DO
!!$
!!$	 END IF
!!$  END IF
END SUBROUTINE c_diff_fast

!
! 
!**************************************************************************
!
! Find spacial derivatives
!
!
! Arguments
!u, du, d2u, j_in, nlocal, meth, meth1, 
! ID Sets which derivative is done 
!    10 - do first derivative
!    11 - do first and secont derivative
!    01 - do second derivative
!    if ID > 0 then the second derivative is central difference D_central
!    if ID < 0 then the second derivative is D_upwind followed by D_downwind
! meth  - order of the method, high low,
SUBROUTINE c_diff_fast_wrk(do_ie, u, du, d2u, j_in, nlocal, ie, meth, id)
  USE precision
  USE sizes
  USE wlt_vars   ! dim
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
  INTEGER, INTENT(IN) ::   ie  ! number of equations in u
  INTEGER, INTENT(IN) :: do_ie ! which of the ie equations we will do the deriviative for
  REAL (pr), DIMENSION (1:nlocal,ie), INTENT (IN) :: u
  REAL (pr), DIMENSION (ie,1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
  INTEGER :: i,j,idim
  INTEGER :: ibndr, ishift
  INTEGER :: wlt_fmly, trnsf_type

!print *,'j_in,j_lev,j_full',j_in,j_lev,j_full
!PRINT *,'lv = ', lv !debug only
!PRINT *,'lvj = ', lvj !debug only

!!$  wlt_fmly = MOD(meth,2) 
!!$  trnsf_type = 0
!!$
!!$  DO i=1,lv_intrnl(j_in)
!!$    wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i,do_ie)
!!$  END DO
!!$  DO ibndr=1,2*dim
!!$     ishift = lv_bnd(2,ibndr,j_in)-lv_bnd(0,ibndr,1)
!!$     DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_in)
!!$        wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i+ishift,do_ie)
!!$     END DO
!!$  END DO
!!$  
!!$!
!!$!---------- forward transform -----------------------------
!!$!
!!$  DO j = MIN(j_in,j_lev)-1,  MIN(j_in,j_full), -1
!!$     !
!!$     ! Do the wlt transform for level j
!!$     !
!!$     call c_wlt_trns_aux(MAXVAL(nxyz), dim , j, j_lev, nxyz,&
!!$          lvxyz_odd(:,:,wlt_fmly,trnsf_type),  nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type), &
!!$          lvxyz_even(:,:,wlt_fmly,trnsf_type), nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
!!$          n_prdct, n_updt, wgh_prdct, wgh_updt, wlt_fmly, trnsf_type,  wrk ,jd, prd, WLT_TRNS_FWD )
!!$
!!$  END DO
!!$
!!$!
!!$!----------------  inverse transform ----------------------
!!$!
!!$  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
!!$
!!$     !
!!$     ! calculate some of the derivatives at each level as we do the inverse transform
!!$     !
!!$     !----------------- Calculation of first derivative ---------------
!!$     !
!!$     IF(INT(ID/10) == 1 ) THEN
!!$        IF(j < j_in)  CALL diff_aux (MAXVAL(nxyz), duh, wgh_df, lv, nlv, nlvD, nwlt, j, meth, 1)
!!$        
!!$        !calculate finest level derivative
!!$        IF(j == j_in) CALL diff_aux (MAXVAL(nxyz), duh, wgh_df, lvj, nlvj, nlvjD, nwltj, j, meth, 1)
!!$     END IF
!!$     !
!!$     !----------------- Calculation of second derivative ---------------
!!$     !
!!$     IF(MOD(ID,10) == 1 ) THEN
!!$        IF(j < j_in)  CALL diff_aux (MAXVAL(nxyz), d2uh, wgh_d2f, lv, nlv, nlvD, nwlt, j, meth, 2)
!!$
!!$        !calculate finest level derivative
!!$        IF(j == j_in) CALL diff_aux (MAXVAL(nxyz), d2uh, wgh_d2f, lvj, nlvj, nlvjD, nwltj, j, meth, 2)
!!$     END IF
!!$     !iz = 0 
!!$     !
!!$     !*********** transform in y-direction *********************
!!$     !        
!!$     IF( j < j_in ) THEN
!!$
!!$        call c_wlt_trns_aux(MAXVAL(nxyz), dim , j, j_lev, nxyz,&
!!$          lvdxyz_odd(:,:,wlt_fmly),  nlvdxyz_odd(:,:,:,wlt_fmly), &
!!$          lvdxyz_even(:,:,wlt_fmly), nlvdxyz_even(:,:,:,wlt_fmly), &
!!$          n_prdct, n_updt, wgh_prdct, wgh_updt, wlt_fmly, trnsf_type,  wrk ,jd, prd, WLT_TRNS_INV )
!!$
!!$     END IF
!!$
!!$  END DO
!!$
!!$
!!$  !put result of the deriviative calculations into du and d2u
!!$  IF(INT(ID/10) == 1 ) THEN
!!$     du(do_ie,1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
!!$     DO ibndr=1,2*dim
!!$        du(do_ie,lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$     END DO
!!$  END IF
!!$  IF(MOD(ID,10) == 1 ) THEN
!!$     d2u(do_ie,1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
!!$     DO ibndr=1,2*dim
!!$        d2u(do_ie,lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$     END DO
!!$  END IF
!!$
!!$  !
!!$  !******************** Cleaning wrk ***************************************
!!$  !
!!$  IF( dim == 3 ) THEN
!!$     idim = 3
!!$     DO i=1,lvdxyz_even(MIN(j_in-1,j_lev),idim,wlt_fmly)
!!$        wrk(nlvdxyz_even(1,idim,i,wlt_fmly),nlvdxyz_even(2,idim,i,wlt_fmly),nlvdxyz_even(4,idim,i,wlt_fmly)) = 0.0_pr
!!$     END DO
!!$     DO i=1,lvdxyz_odd(MIN(j_in-1,j_lev),idim,wlt_fmly)
!!$        wrk(nlvdxyz_odd(1,idim,i,wlt_fmly),nlvdxyz_odd(2,idim,i,wlt_fmly),nlvdxyz_odd(4,idim,i,wlt_fmly)) = 0.0_pr
!!$     END DO
!!$  END IF
!!$  idim = 2
!!$  DO i=1,lvdxyz_even(MIN(j_in-1,j_lev),idim,wlt_fmly)
!!$     wrk(nlvdxyz_even(1,idim,i,wlt_fmly),nlvdxyz_even(4,idim,i,wlt_fmly),nlvdxyz_even(3,idim,i,wlt_fmly)) = 0.0_pr
!!$  END DO
!!$  DO i=1,lvdxyz_odd(MIN(j_in-1,j_lev),idim,wlt_fmly)
!!$     wrk(nlvdxyz_odd(1,idim,i,wlt_fmly),nlvdxyz_odd(4,idim,i,wlt_fmly),nlvdxyz_odd(3,idim,i,wlt_fmly)) = 0.0_pr
!!$  END DO
!!$  idim = 1
!!$  DO i=1,lvdxyz_even(MIN(j_in-1,j_lev),idim,wlt_fmly)
!!$     wrk(nlvdxyz_even(4,idim,i,wlt_fmly),nlvdxyz_even(2,idim,i,wlt_fmly),nlvdxyz_even(3,idim,i,wlt_fmly)) = 0.0_pr
!!$  END DO
!!$  DO i=1,lvdxyz_odd(MIN(j_in-1,j_lev),idim,wlt_fmly)
!!$     wrk(nlvdxyz_odd(4,idim,i,wlt_fmly),nlvdxyz_odd(2,idim,i,wlt_fmly),nlvdxyz_odd(3,idim,i,wlt_fmly)) = 0.0_pr
!!$  END DO
!!$
!!$  !**************************************************************************
!!$
!!$!Added by Oleg feb 20,2003. Not all the points were zeroed on the coarsest level
!!$  IF(j_in == 1) THEN
!!$     DO i=1,lv_intrnl(j_in)
!!$        wrk(indx(i,1),indx(i,2),indx(i,3)) = 0.0_pr
!!$     END DO
!!$     DO ibndr=1,2*dim
!!$        DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_in)
!!$           wrk(indx(i,1),indx(i,2),indx(i,3)) = 0.0_pr
!!$        END DO
!!$     END DO
!!$  END IF

END SUBROUTINE c_diff_fast_wrk


!
!**************************************************************************
!
! Arguments
!u, du, d2u, j_in, nlocal, meth, meth1, 
! ID Sets which derivative is done 
!    10 - do first derivative
!    11 - do first and secont derivative
!    01 - do second derivative
!    if ID > 0 then the second derivative is central difference D_central
!    if ID < 0 then the second derivative is D_upwind followed by D_downwind
!
SUBROUTINE c_diff_diag( du, d2u, j_in, nlocal, meth, meth1, ID)
  USE precision
  USE sizes
  USE wlt_vars   ! dim
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, meth1, id
  REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
  INTEGER :: j
  INTEGER :: ibndr, trnsf_type

!!$  trnsf_type = 0
!!$
!!$!
!!$!----------------  inverse transform ----------------------
!!$!
!!$  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
!!$     !
!!$     !----------------- Calculation of first derivative ---------------
!!$     !
!!$     IF(INT(ABS(ID)/10) == 1) THEN
!!$        IF(j < j_in)  CALL diff_diag_aux (MAXVAL(nxyz), duh, wgh_df, lv, nlv, nlvD, nwlt, j, meth, meth, 1)
!!$        IF(j == j_in) CALL diff_diag_aux (MAXVAL(nxyz), duh, wgh_df, lvj, nlvj, nlvjD, nwltj, j, meth, meth, 1)
!!$     END IF
!!$     !
!!$     !----------------- Calculation of second derivative D^2 ---------------
!!$     !
!!$     IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
!!$        IF(j < j_in)  CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_d2f, lv, nlv, nlvD, nwlt, j, meth, meth, 2)
!!$        IF(j == j_in) CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_d2f, lvj, nlvj, nlvjD, nwltj, j, meth, meth, 2)
!!$     END IF
!!$     !
!!$     !----------------- Calculation of second derivative DD ---------------
!!$     !
!!$     IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
!!$        IF(j < j_in)  CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_df, lv, nlv, nlvD, nwlt, j, meth, meth1, 3)
!!$        IF(j == j_in) CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_df, lvj, nlvj, nlvjD, nwltj, j, meth, meth1, 3)
!!$     END IF
!!$  END DO
!!$
!!$  IF(INT(ABS(ID)/10) == 1 ) THEN
!!$     du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
!!$     DO ibndr=1,2*dim
!!$        du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$     END DO
!!$  END IF
!!$  IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
!!$     d2u(1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
!!$     DO ibndr=1,2*dim
!!$        d2u(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$     END DO
!!$  END IF
!!$  IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
!!$     d2u(1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
!!$     DO ibndr=1,2*dim
!!$        d2u(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$     END DO
!!$  END IF

END SUBROUTINE c_diff_diag

!
!**************************************************************************
!
SUBROUTINE c_diff_diag_bnd(du, d2u, j_in, nlocal, meth)
  USE precision
  USE sizes
  USE wlt_vars   ! dim
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth
  REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh
  INTEGER :: j
  INTEGER :: ibndr, trnsf_type


!!$  trnsf_type = 0
!!$
!!$
!!$  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
!!$     !
!!$     !----------------- Calculation of first derivative ---------------
!!$     !
!!$        IF(j < j_in)  CALL diff_diag_bnd_aux (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, lv, nlv, nlvD, nwlt, j, meth)
!!$        IF(j == j_in) CALL diff_diag_bnd_aux (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, lvj, nlvj, nlvjD, nwltj, j, meth)
!!$     !
!!$  END DO
!!$
!!$  du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
!!$  DO ibndr=1,2*dim
!!$     du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$  END DO

END SUBROUTINE c_diff_diag_bnd



!
!**************************************************************************
! trnsf_type = 0 - regular transform
! trnsf_type = 1 - internal transform and along boundaries  
!
SUBROUTINE wlt_interpolate(u, ie,  mn_var,mx_var, j_in, j_out, nlocal, wlt_fmly, trnsf_type)
  USE precision
  USE sizes
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nlocal, j_in, j_out, wlt_fmly, trnsf_type,ie, mn_var,mx_var
  REAL (pr), DIMENSION (1:nlocal,ie), INTENT (INOUT) :: u
  INTEGER , DIMENSION(6)::  ibch
  INTEGER :: i,j
  INTEGER :: ibndr
  INTEGER :: ishift,jmin,jmax
  INTEGER :: ii ! component being worked on

!!$  DO ii = mn_var,mx_var
!!$	ibch = 0
!!$	IF(trnsf_type == 1) ibch = ibc
!!$
!!$	DO i=1,lv_intrnl(j_in)
!!$	 wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i,ii)
!!$	END DO
!!$	DO ibndr=1,2*dim
!!$	 ishift = lv_bnd(2,ibndr,j_in)-lv_bnd(0,ibndr,1)
!!$	 DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_in)
!!$		wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i+ishift,ii)
!!$	 END DO
!!$	END DO
!!$
!!$	jmin = MIN(j_in,j_out)
!!$	jmax = MAX(j_in,j_out)
!!$	!
!!$	!---------- forward transform -----------------------------
!!$	!
!!$	DO j = j_in-1, jmin, -1
!!$	   call c_wlt_trns_aux(MAXVAL(nxyz), dim , j, j_lev, &
!!$	          nxyz,lvxyz_odd(:,:,wlt_fmly,trnsf_type), nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type), &
!!$			 lvxyz_even(:,:,wlt_fmly,trnsf_type), nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
!!$			 n_prdct , n_updt , wgh_prdct, wgh_updt, wlt_fmly, trnsf_type,  wrk ,jd, prd, WLT_TRNS_FWD )
!!$	END DO
!!$
!!$	!
!!$	!----------------  inverse transform ----------------------
!!$	!
!!$	DO j = jmin, j_out-1
!!$		call c_wlt_trns_aux(MAXVAL(nxyz), dim , j, j_lev, &
!!$		     nxyz,lvxyz_odd(:,:,wlt_fmly,trnsf_type), nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type), &
!!$			 lvxyz_even(:,:,wlt_fmly,trnsf_type), nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
!!$			 n_prdct , n_updt , wgh_prdct, wgh_updt, wlt_fmly, trnsf_type,  wrk ,jd, prd, WLT_TRNS_INV )
!!$	END DO
!!$
!!$
!!$	DO i=1,lv_intrnl(j_out)
!!$	 u(i,ii) = wrk(indx(i,1),indx(i,2),indx(i,3)) 
!!$	END DO
!!$	DO ibndr=1,2*dim
!!$	 ishift = lv_bnd(2,ibndr,j_out)-lv_bnd(0,ibndr,1)
!!$	 DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_out)
!!$		u(i+ishift,ii) = wrk(indx(i,1),indx(i,2),indx(i,3))  
!!$	 END DO
!!$	END DO
!!$
!!$	!
!!$	!******************** Cleaning wrk ***************************************
!!$	!
!!$	DO i=1,lv_intrnl(jmax)
!!$	 wrk(indx(i,1),indx(i,2),indx(i,3)) = 0.0_pr
!!$	END DO
!!$	DO ibndr=1,2*dim
!!$	 DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,jmax)
!!$		wrk(indx(i,1),indx(i,2),indx(i,3)) = 0.0_pr
!!$	 END DO
!!$	END DO
!!$	!**************************************************************************
!!$ END DO

END SUBROUTINE wlt_interpolate 


!**************************************************************************
! Version of  wavelet transform used to do an inverse transform 
! from the adapted grid to the whole grid, thus interpolating to a regular grid.
!**************************************************************************
!**************************************************************************
! Begin wavelet transform subroutines
! This routine does an inverse wlt tranform from the c's on the
! adapted grid to the full field
!**************************************************************************
SUBROUTINE c_wlt_trns_interp (u_out, c,  nxyz_out, nwlt, j_in, j_out, wlt_fmly, leps) 
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nwlt,  j_in, j_out, wlt_fmly, nxyz_out(1:3)
  REAL (pr), DIMENSION (1:nwlt), INTENT (IN) :: c
  REAL (pr), DIMENSION (0:nxyz_out(1)+1,0:nxyz_out(2),0:nxyz_out(3)), INTENT (INOUT) :: u_out
  REAL (pr), INTENT (IN) :: leps
  REAL (pr) :: c_predict
  INTEGER :: i,j,inum,idenom
  INTEGER :: ix,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: iz,iz_even,iz_odd,izp,izpm,iz_l,iz_h

!!$  jd = 0
!!$  IF(dim == 3) jd = 1
!!$
!!$  u_out = 0.0_pr
!!$  inum=1
!!$  idenom=1
!!$  IF(j_out > j_in) inum=2**(j_out-j_in)
!!$  IF(j_out < j_in) idenom=2**(j_in-j_out)
!!$  iz = 0
!!$  !!PRINT *,'in wlt_trns_interp'
!!$  !!PRINT *,'j_in, j_out ',j_in, j_out
!!$  !!PRINT *,'inum , idenom ', inum , idenom
!!$  !!PRINT *,'nwlt ', nwlt
!!$  !!PRINT *,'nxyz_out ', nxyz_out
!!$  DO i=1,nwlt
!!$     ix = indx(i,1)
!!$     iy = indx(i,2)
!!$     IF(dim == 3) iz = indx(i,3)
!!$     IF (MOD(ix,idenom)==0 .AND. MOD(iy,idenom)==0 .AND. ABS(c(i)) >= leps ) THEN
!!$!!PRINT *, i, ix*inum/idenom,iy*inum/idenom,iz*inum/idenom
!!$        u_out(ix*inum/idenom,iy*inum/idenom,iz*inum/idenom) = c(i)
!!$     END IF
!!$  END DO
!!$
!!$  DO j = 1, j_out-1
!!$
!!$     IF( dim == 3 ) THEN 
!!$        DO iy=0,mxyz(2)*2**(j_out-1)-prd(2),2**(j_out-j-1)
!!$           DO ix=0,mxyz(1)*2**(j_out-1)-prd(1),2**(j_out-j-1)
!!$              DO iz = 0, mxyz(3)*2**(j-1)-prd(3)
!!$                 iz_even = iz*2**(j_out-j)
!!$                 c_predict = 0.0_pr
!!$                 iz_l = - MIN (iz, n_updt(wlt_fmly))
!!$                 iz_h = iz_l + 2*n_updt(wlt_fmly) - 1
!!$                 iz_h = MIN (iz_h, mxyz(3)*2**(j-1)-iz-1)
!!$                 iz_l = iz_h - 2*n_updt(wlt_fmly) + 1
!!$                 iz_l = (1-prd(3))*MAX(iz_l,-iz) + prd(3)*(-n_updt(wlt_fmly))
!!$                 iz_h = (1-prd(3))*MIN(iz_h,mxyz(3)*2**(j-1)-iz-1) + prd(3)*(n_updt(wlt_fmly) - 1)
!!$                 IF  (iz_l+iz_h+1 < 0 .AND. iz_h >= 0 .AND. prd(3) == 0) THEN                               ! the right boundary
!!$                    iz_l = MAX(iz_l,-(iz_h+1)-n_assym_updt(wlt_fmly,0),-iz)
!!$                 ELSE IF  (iz_l+iz_h+1 < 0 .AND. iz_h == -1 .AND. prd(3) == 0) THEN                         ! right on the right boundary
!!$                    iz_l = MAX(iz_l,-1-n_assym_updt_bnd(wlt_fmly,0),-iz)
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l < 0 .AND. prd(3) == 0) THEN                          !  the left boundary
!!$                    iz_h = MIN(iz_h,-iz_l-1+n_assym_updt(wlt_fmly,0),mxyz(3)*2**(j-1)-iz-1)
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l == 0 .AND. prd(3) == 0) THEN                         ! right on the left boundary
!!$                    iz_h = MIN(iz_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(3)*2**(j-1)-iz-1)   
!!$                 END IF
!!$                 DO izpm = iz_l, iz_h
!!$                    izp = (2*(iz+izpm)+1)*2**(j_out-1-j)
!!$                    izp = (1-prd(3))*izp+prd(3)*MOD(izp+3*nxyz_out(3),nxyz_out(3))
!!$                    c_predict = c_predict + wgh_updt_interp(izpm,iz_even,j,wlt_fmly,1,3) * u_out(ix,iy,izp)
!!$                 END DO
!!$                 u_out(ix,iy,iz_even) = u_out(ix,iy,iz_even) - c_predict
!!$              END DO
!!$              DO iz = 1, mxyz(3)*2**(j-1)
!!$                 iz_odd = (2*iz-1)*2**(j_out-1-j)
!!$                 iz_l   = -MIN(iz,n_prdct(wlt_fmly))
!!$                 iz_h   = iz_l+2*n_prdct(wlt_fmly)-1
!!$                 iz_h   = MIN(iz_h,mxyz(3)*2**(j-1)-iz)
!!$                 iz_l   = iz_h-2*n_prdct(wlt_fmly)+1
!!$                 iz_l = (1-prd(3))*MAX(iz_l,-iz) + prd(3)*(-n_prdct(wlt_fmly))
!!$                 iz_h = (1-prd(3))*MIN(iz_h,mxyz(3)*2**(j-1)-iz) + prd(3)*(n_prdct(wlt_fmly) - 1)
!!$                 IF  (iz_l+iz_h+1 < 0 .AND. iz_h >= 0 .AND. prd(3) ==0 ) THEN                             ! the right boundary
!!$                    iz_l = MAX(iz_l,-(iz_h+1)-n_assym_prdct(wlt_fmly,0),-iz)
!!$                 ELSE IF  (iz_l+iz_h+1 < 0 .AND. iz_h == -1 .AND. prd(3) ==0 ) THEN                       ! right on the right boundary
!!$                    iz_l = MAX(iz_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-iz )
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l < 0 .AND. prd(3) ==0 ) THEN                         !  the left boundary
!!$                    iz_h = MIN(iz_h,-iz_l-1+n_assym_prdct(wlt_fmly,0),mxyz(3)*2**(j-1)-iz )
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l == 0 .AND. prd(3) ==0 ) THEN                        ! right on the left boundary
!!$                    iz_h = MIN(iz_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(3)*2**(j-1)-iz)   
!!$                 END IF
!!$                 c_predict = 0.0_pr
!!$                 DO izpm = iz_l, iz_h
!!$                    izp = (iz+izpm)*2**(j_out-j)
!!$                    izp = (1-prd(3))*izp+prd(3)*MOD(izp+3*nxyz_out(3),nxyz_out(3))
!!$                    c_predict = c_predict + wgh_prdct_interp(izpm,iz_odd,j,wlt_fmly,1,3) * u_out(ix,iy,izp)
!!$                 END DO
!!$                 u_out(ix,iy,iz_odd) = 2.0_pr*u_out(ix,iy,iz_odd) + c_predict
!!$
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END IF
!!$!
!!$!*********** transform in y-direction *********************
!!$!        
!!$     DO iz=0,mxyz(3)*2**(jd*(j_out-1))-prd(3),2**(j_out-j-1)
!!$        DO ix=0,mxyz(1)*2**(j_out-1)-prd(1),2**(j_out-j-1)
!!$           DO iy = 0, mxyz(2)*2**(j-1)-prd(2)
!!$              iy_even = iy*2**(j_out-j)
!!$              c_predict = 0.0_pr
!!$              iy_l = - MIN (iy, n_updt(wlt_fmly))
!!$              iy_h = iy_l + 2*n_updt(wlt_fmly) - 1
!!$              iy_h = MIN (iy_h, mxyz(2)*2**(j-1)-iy-1)
!!$              iy_l = iy_h - 2*n_updt(wlt_fmly) + 1
!!$              iy_l = (1-prd(2))*MAX(iy_l,-iy) + prd(2)*(-n_updt(wlt_fmly))
!!$              iy_h = (1-prd(2))*MIN(iy_h,mxyz(2)*2**(j-1)-iy-1) + prd(2)*(n_updt(wlt_fmly) - 1)
!!$              IF  (iy_l+iy_h+1 < 0 .AND. iy_h >= 0 .AND. prd(2) ==0) THEN                               ! the right boundary
!!$                 iy_l = MAX(iy_l,-(iy_h+1)-n_assym_updt(wlt_fmly,0),-iy)
!!$              ELSE IF  (iy_l+iy_h+1 < 0 .AND. iy_h == -1 .AND. prd(2) ==0) THEN                         ! right on the right boundary
!!$                 iy_l = MAX(iy_l,-1-n_assym_updt_bnd(wlt_fmly,0),-iy)
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l < 0  .AND. prd(2) ==0) THEN                          !  the left boundary
!!$                 iy_h = MIN(iy_h,-iy_l-1+n_assym_updt(wlt_fmly,0),mxyz(2)*2**(j-1)-iy-1)
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l == 0  .AND. prd(2) ==0) THEN                         ! right on the left boundary
!!$                 iy_h = MIN(iy_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(2)*2**(j-1)-iy-1)   
!!$              END IF
!!$              DO iypm = iy_l, iy_h
!!$                 iyp = (2*(iy+iypm)+1)*2**(j_out-1-j)
!!$                 iyp = (1-prd(2))*iyp+prd(2)*MOD(iyp+3*nxyz_out(2),nxyz_out(2))
!!$                 c_predict = c_predict + wgh_updt_interp(iypm,iy_even,j,wlt_fmly,1,2) * u_out(ix,iyp,iz)
!!$              END DO
!!$              u_out(ix,iy_even,iz) = u_out(ix,iy_even,iz) - c_predict
!!$           END DO
!!$           DO iy = 1, mxyz(2)*2**(j-1)
!!$              iy_odd = (2*iy-1)*2**(j_out-1-j)
!!$              iy_l   = -MIN(iy,n_prdct(wlt_fmly))
!!$              iy_h   = iy_l+2*n_prdct(wlt_fmly)-1
!!$              iy_h   = MIN(iy_h,mxyz(2)*2**(j-1)-iy)
!!$              iy_l   = iy_h-2*n_prdct(wlt_fmly)+1
!!$              iy_l = (1-prd(2))*MAX(iy_l,-iy) + prd(2)*(-n_prdct(wlt_fmly))
!!$              iy_h = (1-prd(2))*MIN(iy_h,mxyz(2)*2**(j-1)-iy) + prd(2)*(n_prdct(wlt_fmly) - 1)
!!$              IF  (iy_l+iy_h+1 < 0 .AND. iy_h >= 0 .AND. prd(2) ==0 ) THEN                             ! the right boundary
!!$                 iy_l = MAX(iy_l,-(iy_h+1)-n_assym_prdct(wlt_fmly,0),-iy)
!!$              ELSE IF  (iy_l+iy_h+1 < 0 .AND. iy_h == -1 .AND. prd(2) ==0 ) THEN                       ! right on the right boundary
!!$                 iy_l = MAX(iy_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-iy )
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l < 0 .AND. prd(2) ==0 ) THEN                         !  the left boundary
!!$                 iy_h = MIN(iy_h,-iy_l-1+n_assym_prdct(wlt_fmly,0),mxyz(2)*2**(j-1)-iy )
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l == 0 .AND. prd(2) ==0 ) THEN                        ! right on the left boundary
!!$                 iy_h = MIN(iy_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(2)*2**(j-1)-iy)   
!!$              END IF
!!$              c_predict = 0.0_pr
!!$              DO iypm = iy_l, iy_h
!!$                 iyp = (iy+iypm)*2**(j_out-j)
!!$                 iyp = (1-prd(2))*iyp+prd(2)*MOD(iyp+3*nxyz_out(2),nxyz_out(2))
!!$                 c_predict = c_predict + wgh_prdct_interp(iypm,iy_odd,j,wlt_fmly,1,2) * u_out(ix,iyp,iz)
!!$              END DO
!!$              u_out(ix,iy_odd,iz) = 2.0_pr*u_out(ix,iy_odd,iz) + c_predict
!!$           END DO
!!$        END DO
!!$     END DO
!!$!
!!$!*********** transform in x-direction *********************
!!$!        
!!$     DO iz=0,mxyz(3)*2**(jd*(j_out-1))-prd(3),2**(j_out-j-1)
!!$        DO iy=0,mxyz(2)*2**(j_out-1)-prd(2),2**(j_out-j-1)
!!$           DO ix = 0, mxyz(1)*2**(j-1)-prd(1)
!!$              ix_even = ix*2**(j_out-j)
!!$              c_predict = 0.0_pr
!!$              ix_l = - MIN (ix, n_updt(wlt_fmly))
!!$              ix_h = ix_l + 2*n_updt(wlt_fmly) - 1
!!$              ix_h = MIN (ix_h, mxyz(1)*2**(j-1)-ix-1)
!!$              ix_l = ix_h - 2*n_updt(wlt_fmly) + 1
!!$              ix_l = (1-prd(1))*MAX(ix_l,-ix) + prd(1)*(-n_updt(wlt_fmly))
!!$              ix_h = (1-prd(1))*MIN(ix_h,mxyz(1)*2**(j-1)-ix-1) + prd(1)*(n_updt(wlt_fmly) - 1)
!!$              IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(1) == 0) THEN                               ! the right boundary
!!$                 ix_l = MAX(ix_l,-(ix_h+1)-n_assym_updt(wlt_fmly,0),-ix)
!!$              ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(1) == 0) THEN                         ! right on the right boundary
!!$                 ix_l = MAX(ix_l,-1-n_assym_updt_bnd(wlt_fmly,0),-ix)
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(1) == 0) THEN                          !  the left boundary
!!$                 ix_h = MIN(ix_h,-ix_l-1+n_assym_updt(wlt_fmly,0),mxyz(1)*2**(j-1)-ix-1)
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(1) == 0) THEN                         ! right on the left boundary
!!$                 ix_h = MIN(ix_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(1)*2**(j-1)-ix-1)   
!!$              END IF
!!$              DO ixpm = ix_l, ix_h
!!$                 ixp = (2*(ix+ixpm)+1)*2**(j_out-1-j)
!!$                 ixp = (1-prd(1))*ixp+prd(1)*MOD(ixp+3*nxyz_out(1),nxyz_out(1))
!!$                 c_predict = c_predict + wgh_updt_interp(ixpm,ix_even,j,wlt_fmly,1,1) * u_out(ixp,iy,iz)
!!$              END DO
!!$              u_out(ix_even,iy,iz) = u_out(ix_even,iy,iz) - c_predict
!!$           END DO
!!$           DO ix = 1, mxyz(1)*2**(j-1)
!!$              ix_odd = (2*ix-1)*2**(j_out-1-j)
!!$              ix_l   = -MIN(ix,n_prdct(wlt_fmly))
!!$              ix_h   = ix_l+2*n_prdct(wlt_fmly)-1
!!$              ix_h   = MIN(ix_h,mxyz(1)*2**(j-1)-ix)
!!$              ix_l   = ix_h-2*n_prdct(wlt_fmly)+1
!!$              ix_l = (1-prd(1))*MAX(ix_l,-ix) + prd(1)*(-n_prdct(wlt_fmly))
!!$              ix_h = (1-prd(1))*MIN(ix_h,mxyz(1)*2**(j-1)-ix) + prd(1)*(n_prdct(wlt_fmly) - 1)
!!$              IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(1) ==0 ) THEN                             ! the right boundary
!!$                 ix_l = MAX(ix_l,-(ix_h+1)-n_assym_prdct(wlt_fmly,0),-ix)
!!$              ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(1) ==0 ) THEN                       ! right on the right boundary
!!$                 ix_l = MAX(ix_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-ix )
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(1) ==0 ) THEN                         !  the left boundary
!!$                 ix_h = MIN(ix_h,-ix_l-1+n_assym_prdct(wlt_fmly,0),mxyz(1)*2**(j-1)-ix )
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(1) ==0 ) THEN                        ! right on the left boundary
!!$                 ix_h = MIN(ix_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(1)*2**(j-1)-ix)   
!!$              END IF
!!$              c_predict = 0.0_pr
!!$              DO ixpm = ix_l, ix_h
!!$                 ixp = (ix+ixpm)*2**(j_out-j)
!!$                 ixp = (1-prd(1))*ixp+prd(1)*MOD(ixp+3*nxyz_out(1),nxyz_out(1))
!!$                 c_predict = c_predict + wgh_prdct_interp(ixpm,ix_odd,j,wlt_fmly,1,1) * u_out(ixp,iy,iz)
!!$              END DO
!!$              u_out(ix_odd,iy,iz) = 2.0_pr*u_out(ix_odd,iy,iz) + c_predict
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END DO
!!$
!!$
!!$  IF( prd(1) == 1 ) u_out(nxyz_out(1),:,:)=u_out(0,:,:);
!!$  IF( prd(2) == 1 ) u_out(:,nxyz_out(2),:)=u_out(:,0,:); 
!!$  IF( prd(3) == 1 ) u_out(:,:,nxyz_out(3))=u_out(:,:,0); 

END SUBROUTINE c_wlt_trns_interp

!
!-------- set weights for wavelet transform
!
SUBROUTINE c_wlt_trns_interp_setup(j_out, nxyz_out, max_nxyz_out, xx_out )
  USE precision
  USE wlt_vars   ! dim
  IMPLICIT NONE
  INTEGER , INTENT(IN) :: j_out, nxyz_out(1:3), max_nxyz_out
  REAL (pr) , INTENT(IN) ::  xx_out(0:max_nxyz_out,1:dim)
  INTEGER :: wlt_fmly
  INTEGER :: i, k, ii, j, ix, ix_l, ix_h , ix_odd, ix_even, idim, ixpm

  !------------ arrays used for indx_DB --------------------
  INTEGER :: j_df, j_lv, wlt_type, face_type, ishift, ibndr
  INTEGER :: face_dim, face_val
  INTEGER, DIMENSION(dim) :: wlt, face, ivec
  INTEGER, DIMENSION(0:dim) :: i_p, i_p_face, i_p_wlt
  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: face_assigned
  !---------------------------------------------------------

!!$!------------ copied from indices, IREG=-1
!!$    !Creating lv_intrnl, lv_bnd, & indx from indx_DB
!!$    i_p(0) = 1
!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$    IF(ALLOCATED(lv_intrnl)) DEALLOCATE(lv_intrnl)
!!$    ALLOCATE(lv_intrnl(0:j_lev))
!!$    face = 0 
!!$    face_type = SUM((face+1)*i_p_face(0:dim-1))
!!$    lv_intrnl(0) = 0
!!$    DO j = 1, j_lev
!!$       lv_intrnl(j) = lv_intrnl(j-1)
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO j_df = j, j_lev
!!$             lv_intrnl(j) = lv_intrnl(j) + indx_DB(j_df,wlt_type,face_type,j)%length  
!!$          END DO
!!$       END DO
!!$    END DO
!!$    nwlt = lv_intrnl(j_lev)
!!$    IF(ALLOCATED(lv_bnd)) DEALLOCATE(lv_bnd) !changed
!!$    ALLOCATE(lv_bnd(0:3,1:2*dim,0:j_lev)) !changed
!!$    IF(ALLOCATED(face_assigned)) DEALLOCATE(face_assigned)
!!$    ALLOCATE(face_assigned(0:3**dim-1,1:j_mx))
!!$    face_assigned = .FALSE.
!!$    face_assigned((3**dim-1)/2,:) = .TRUE. !internal points
!!$    IF( MINVAL(prd(1:dim)) == 0 ) THEN !non-periodic at least in one direction
!!$       DO i=1,2*dim
!!$          ibnd(i) = i
!!$          face_dim = 0
!!$          IF(ibnd(i) == 1 .AND. prd(1) == 0) THEN 
!!$             !left  boundary (xmin)
!!$             face_dim = 1
!!$             face_val =-1
!!$          ELSE IF(ibnd(i) == 2 .AND. prd(1) == 0) THEN 
!!$             !right boundary (xmax)
!!$             face_dim = 1
!!$             face_val = 1
!!$          ELSE IF(ibnd(i) == 3 .AND. prd(2) == 0) THEN 
!!$             !bottom boundary (ymin)
!!$             face_dim = 2
!!$             face_val =-1
!!$          ELSE IF(ibnd(i) == 4 .AND. prd(2) == 0) THEN 
!!$             !top boundary (ymax)
!!$             face_dim = 2
!!$             face_val = 1
!!$          ELSE IF(dim == 3 .and. ibnd(i) == 5 .AND. prd(3) == 0) THEN 
!!$             !bottom boundary (zmin)
!!$             face_dim = 3
!!$             face_val =-1
!!$          ELSE IF(dim == 3 .and. ibnd(i) == 6 .AND. prd(3) == 0) THEN 
!!$             !top boundary (zmax)
!!$             face_dim = 3
!!$             face_val = 1
!!$          END IF
!!$          IF(face_dim /= 0) THEN
!!$             DO j=1,j_lev  !--- the following do-loop changed to set up indicies for multilevel calculations.
!!$                lv_bnd(0,i,j) = nwlt+1 
!!$                lv_bnd(1,i,j) = nwlt   
!!$                DO face_type = 0, 3**dim - 1
!!$                   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$                   IF( face(face_dim) == face_val .AND. .NOT.face_assigned(face_type,j) ) THEN
!!$                      face_assigned(face_type,j) = .TRUE.
!!$                      DO wlt_type = MIN(j-1,1),2**dim-1
!!$                         DO j_df = j, j_lev
!!$                            nwlt = nwlt + indx_DB(j_df,wlt_type,face_type,j)%length
!!$                            lv_bnd(1,i,j) = lv_bnd(1,i,j) + indx_DB(j_df,wlt_type,face_type,j)%length
!!$                         END DO
!!$                      END DO
!!$                   END IF
!!$                END DO
!!$             END DO
!!$          END IF
!!$       END DO
!!$    END IF
!!$    DEALLOCATE(face_assigned)
!!$    ! update the lv_bnd(2:3, , ) 
!!$    ! The 2:3 indices are for mappign the bnd points to the end of a lower level 
!!$    ! in the flat u array. Used in diff_aux()
!!$    DO j=1,j_lev
!!$       i = 1
!!$       lv_bnd(2,i,j) = lv_intrnl(j) + 1
!!$       lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
!!$       DO i=2,2*dim
!!$          lv_bnd(2,i,j) = lv_bnd(3,i-1,j) + 1
!!$          lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
!!$       END DO
!!$    END DO
!!$    IF(ALLOCATED(indx)) DEALLOCATE(indx)
!!$    ALLOCATE(indx(1:nwlt,1:3))
!!$    DO j = 1, j_lev
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO face_type = 0, 3**dim - 1
!!$             DO j_df = j, j_lev
!!$                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!!$                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$                   indx(i,1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
!!$
!!$!-------------------------------------------------------------
!!$
!!$  IF( ALLOCATED(wgh_updt_interp) ) DEALLOCATE(wgh_updt_interp)
!!$  IF( ALLOCATED(wgh_prdct_interp) ) DEALLOCATE(wgh_prdct_interp)
!!$  ALLOCATE( wgh_updt_interp(-2*MAXVAL(n_updt):2*MAXVAL(n_updt),0:MAXVAL(nxyz_out),j_out-1,0:n_wlt_fmly,1,1:3))
!!$     wgh_updt=0.0_pr
!!$  ALLOCATE( wgh_prdct_interp(-2*MAXVAL(n_prdct):2*MAXVAL(n_prdct),0:MAXVAL(nxyz_out),j_out-1,0:n_wlt_fmly,1,1:3) )   
!!$  !--Initialize arrays
!!$  wgh_updt_interp  = 0.0_pr 
!!$  wgh_prdct_interp = 0.0_pr
!!$
!!$  DO wlt_fmly = 0, n_wlt_fmly
!!$  DO j = 1, j_out-1
!!$     DO idim =1,dim
!!$        DO ix = 1, mxyz(idim)*2**(j-1)
!!$           ix_odd = (2*ix-1)*2**(j_out-1-j)
!!$           ix_l   = -MIN(ix,n_prdct(wlt_fmly))
!!$           ix_h   = ix_l+2*n_prdct(wlt_fmly)-1
!!$           ix_h   = MIN(ix_h,mxyz(idim)*2**(j-1)-ix)
!!$           ix_l   = ix_h-2*n_prdct(wlt_fmly)+1
!!$           ix_l = (1-prd(idim))*MAX(ix_l,-ix) + prd(idim)*(-n_prdct(wlt_fmly))
!!$           ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix) + prd(idim)*(n_prdct(wlt_fmly) - 1)
!!$           IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) ==0 ) THEN! the right boundary
!!$              ix_l = MAX(ix_l,-(ix_h+1)-n_assym_prdct(wlt_fmly,0),-ix)
!!$           ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) ==0 ) THEN! right on the right boundary
!!$              ix_l = MAX(ix_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-ix )
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) ==0 ) THEN!  the left boundary
!!$              ix_h = MIN(ix_h,-ix_l-1+n_assym_prdct(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix)
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) ==0 ) THEN! right on the left boundary
!!$              ix_h = MIN(ix_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix)   
!!$           END IF
!!$           DO ixpm = ix_l, ix_h
!!$              wgh_prdct_interp(ixpm,ix_odd,j,wlt_fmly,1,idim)= &
!!$                   wgh (ixpm, ix_odd, ix_l, ix_h, 2**(j_out-1-j), prd(idim), &
!!$                   nxyz_out(idim), xx_out(0:nxyz_out(idim),idim))
!!$           END DO
!!$        END DO
!!$        DO ix = 0, mxyz(idim)*2**(j-1)-prd(idim) 
!!$           ix_even = ix*2**(j_out-j)
!!$           ix_l = - MIN (ix, n_updt(wlt_fmly))
!!$           ix_h = ix_l + 2*n_updt(wlt_fmly) - 1
!!$           ix_h = MIN (ix_h, mxyz(idim)*2**(j-1)-ix-1)
!!$           ix_l = ix_h - 2*n_updt(wlt_fmly) + 1
!!$           ix_l = (1-prd(idim))*MAX(ix_l,-ix) + prd(idim)*(-n_updt(wlt_fmly))
!!$           ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix-1) + prd(idim)*(n_updt(wlt_fmly) - 1)
!!$           IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) == 0) THEN                               ! the right boundary
!!$              ix_l = MAX(ix_l,-(ix_h+1)-n_assym_updt(wlt_fmly,0),-ix)
!!$           ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) == 0) THEN                        ! right on the right boundary
!!$              ix_l = MAX(ix_l,-1-n_assym_updt_bnd(wlt_fmly,0),-ix)
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) == 0) THEN                          !  the left boundary
!!$              ix_h = MIN(ix_h,-ix_l-1+n_assym_updt(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix-1)
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) == 0) THEN                         ! right on the left boundary
!!$              ix_h = MIN(ix_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix-1)   
!!$           END IF
!!$           DO ixpm = ix_l, ix_h
!!$              wgh_updt_interp(ixpm,ix_even,j,wlt_fmly,1,idim) = &
!!$                   wgh (ixpm, ix_even, ix_l, ix_h, 2**(j_out-1-j), prd(idim), nxyz_out(idim), xx_out(0:nxyz_out(idim),idim))
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END DO
!!$  END DO


END SUBROUTINE c_wlt_trns_interp_setup

!free weights arrays for wavelet interpolation
SUBROUTINE c_wlt_trns_interp_free()
  USE precision
  IMPLICIT NONE

!!$    DEALLOCATE (wgh_updt_interp, wgh_prdct_interp)

END SUBROUTINE c_wlt_trns_interp_free


!***********************************************************
!* Do grid adaptation 
! 
! arguments
! flag  -  -1 = restart, 0 = in startup code, 1 in main loop
!***********************************************************
SUBROUTINE adapt_grid( flag ,  leps , j_lev_old , j_lev_a, j_mn, j_mx, nxyz_a, ij_adj,&
     adj_type, scl ,new_grid)
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE field
  IMPLICIT NONE
  INTEGER , INTENT (IN)     :: j_mn, j_mx
  LOGICAL , INTENT (INOUT) :: new_grid
  INTEGER , INTENT (INOUT ) :: j_lev_a , j_lev_old
  INTEGER , INTENT (IN)     :: flag  
  INTEGER , INTENT (INOUT ) , DIMENSION(3) :: nxyz_a
  INTEGER, DIMENSION(-1:1)  , INTENT (IN) :: ij_adj, adj_type
  REAL (pr) , INTENT (IN)   :: leps 
  REAL (pr) , INTENT (IN)   :: scl(1:n_var)
  INTEGER :: wlt_fmly, trnsf_type
!  LOGICAL :: startup ! true is we are inthe startup part of the code.
  LOGICAL :: mask(1:n_var) ! 
  INTEGER :: ie, k, nwlt_new

  stop 'adapt_grid'
!!$ !***********************************************************
!!$  !* Start grid adaptation criteria
!!$  !***********************************************************
!!$!PRINT *,'adapt_grid_wrk() u ', u(1:10,1:n_var)
!!$!PRINT *,'adapt_grid_wrk() indx = ', indx
!!$!stop
!!$  i_c_init = .TRUE.
!!$  DO ie = 1, n_var
!!$     IF(n_var_adapt(ie,flag)) THEN 
!!$        CALL max_level (u_old(1:nwlt,n_var_index(ie)), &
!!$             scl(ie)*leps, nwlt, j_lev, j_lev_a, j_mx, j_mn)
!!$     END IF
!!$  END DO
!!$  i_c_init = .TRUE. ! tell significant_wlt() to redefine new grid for i_c if necessary
!!$
!!$WRITE(*,'( "after  max_level MAXVAL(ABS(u_old)) = ", f30.20 )')  MAXVAL(ABS(u_old)) 
!!$
!!$  DO ie = 1, n_var 
!!$     IF(n_var_adapt(ie,flag)) THEN
!!$        IF (wlog) WRITE (6,'("Calling significant_wlt for eqn ", I4,", ", I12," active wlts" )')ie, COUNT(i_c)
!!$        CALL significant_wlt (u_old(1:nwlt,n_var_index(ie)), &
!!$             scl(ie)*leps, nwlt, &
!!$             j_lev, j_lev_a, j_mx, j_mn, nxyz_a)
!!$        IF (wlog) WRITE (6,'("After significant_wlt there are now, ", I12," active wlts" )') COUNT(i_c)
!!$     END IF
!!$  END DO
!!$
!!$  IF( debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after significant_wlt, # significant wlts = ", I12)') COUNT(i_c)
!!$     WRITE (*,'("after significant_wlt, j_lev_new          = ", I6)') j_lev
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$!PRINT *,' after  significant_wlt MAXVAL(ABS(u_old)) = ', MAXVAL(ABS(u_old(:,1:dim))) 
!!$
!!$  DO ie = 1, n_var
!!$     IF(n_var_adapt(ie,flag)) THEN 
!!$        CALL adjacent_wlt (u_old(1:nwlt,n_var_index(ie)), &
!!$             scl(ie)*leps, nwlt, &
!!$             ij_adj, adj_type, j_lev, j_lev_a, j_mn, j_mx, ie,COUNT( n_var_adapt(1:n_var,flag)) )
!!$        IF (wlog) WRITE (6,'("After adjacent_wlt for eqn ", I4,", ", I12," active wlts" )')ie, COUNT(i_c)
!!$
!!$     END IF
!!$  END DO
!!$
!!$  IF( debug_level >= 1 ) nwlt_new = COUNT(i_c)
!!$
!!$  IF( debug_level >= 2 ) THEN
!!$     PRINT *, 'after adjacent_wlt COUNT(i_c) ', nwlt_new
!!$     WRITE(*,'( "after  adjacent_wlt MAXVAL(ABS(u_old)) = ", f30.20 )')  MAXVAL(ABS(u_old)) 
!!$  END IF
!!$
!!$  IF( debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after adjacent_wlt, # significant+adjacent wlts = ", I12)') nwlt_new
!!$     WRITE (*,'("after adjacent_wlt, j_lev_new                   = ", I6)') j_lev_a
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$
!!$ CALL add_nodes (i_c,  nxyz_a, j_lev_a)
!!$
!!$  IF( debug_level >= 1 ) nwlt_new = COUNT(i_c)
!!$
!!$  IF( debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after add_nodes, # wlts    = ", I12)') nwlt_new
!!$     WRITE (*,'("after add_nodes, j_lev_new = ", I6)') j_lev_a
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$
!!$IF(BNDzone) CALL  bnd_zone(i_c,  nxyz_a, j_lev_a) 
!!$
!!$  IF( BNDzone .AND. debug_level >= 1 ) nwlt_new = COUNT(i_c)
!!$
!!$  IF( BNDzone .AND. debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after bnd_zone, # wlts    = ", I12)') nwlt_new
!!$     WRITE (*,'("after bnd_zone, j_lev_new = ", I6)') j_lev_a
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$
!!$  !***********************************************************
!!$  !* End grid adaptation criteria
!!$  !***********************************************************
!!$
!!$  !***********************************************************
!!$  !* Special Grid adaptation criteria within zone
!!$  !***********************************************************
!!$
!!$  CALL zone_wlt (i_c,  nxyz_a, j_lev_a, j_mn)
!!$
!!$  IF( debug_level >= 1 ) nwlt_new = COUNT(i_c)
!!$
!!$  IF( debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after zone_wlt, # wlts    = ", I12)') nwlt_new
!!$     WRITE (*,'("after zone_wlt, j_lev_new = ", I6)') j_lev_a
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$
!!$
!!$  !
!!$  !------------- Performing a reconstruction check  ----------
!!$
!!$  DO trnsf_type =0,n_trnsf_type
!!$  DO wlt_fmly = 0, n_wlt_fmly   
!!$     CALL reconstr_check (i_c, wlt_fmly, trnsf_type, nxyz_a, j_lev_a)
!!$     IF (wlog) WRITE (6,'("After reconstr_check , ", I12," active wlts" )') COUNT(i_c)
!!$  END DO
!!$  END DO
!!$
!!$  IF( debug_level >= 1 ) nwlt_new = COUNT(i_c)
!!$
!!$  IF( debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after reconstr_check, # wlts    = ", I12)') nwlt_new
!!$     WRITE (*,'("after reconstr_check, j_lev_new = ", I6)') j_lev_a
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$			  
!!$! Note must call indices again with last arg 1 to initialize deriviatives
!!$! for elliptic solver (analytic solution). This needs to be fixed to work
!!$! in both cases.
!!              CALL adapt_grid( 1 ,u, eps , j_lev_a, j_mn, j_mx, nxyz_a, ij_adj,&
!!                   adj_type, scl )
!!$              !!test DG END IF
!!$  CALL indices_db (nwlt_old, nwlt, nwltj_old, nwltj, new_grid, j_lev_old, j_lev_a, j_mn, j_mx, 1)
!!$              !
!!$  IF( debug_level >= 1 ) nwlt_new = COUNT(i_d)
!!$
!!$  IF( debug_level >= 1 ) THEN
!!$     WRITE (*,'(" ")')
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'("after set_ghost_pts, # wlts+ghost = ", I12)') nwlt_new
!!$     WRITE (*,'("after set_ghost_pts, j_lev_new    = ", I6)') j_lev_a
!!$     WRITE (*,'("=======================================================")')
!!$     WRITE (*,'(" ")')
!!$  END IF
!!$
!!$!  IF( .NOT. startup ) THEN
!!$      DO trnsf_type = 0,n_trnsf_type
!!$      DO wlt_fmly = 0, n_wlt_fmly   
!!$         CALL accel_size(lvxyz_odd(:,:,wlt_fmly,trnsf_type),lvxyz_even(:,:,wlt_fmly,trnsf_type), &
!!$              nxyz,mxyz,n_prdct,n_updt,prd,trnsf_type,ibc,j_lev,i_c,jd,dim)
!!$         !Print *, 'after accel_size ,   nxyz,nwlt, j_lev, j_lev_a, j_mx = ',   nxyz,nwlt, j_lev, j_lev_a, j_mx!DG TEST
!!$      END DO
!!$	  END DO
!!$      DEALLOCATE(nlvxyz_odd,nlvxyz_even)
!!$      ALLOCATE(  nlvxyz_odd(1:6,1:3,1:MAXVAL(lvxyz_odd (j_lev-1,1:3,0:n_wlt_fmly,0:n_trnsf_type)),0:n_wlt_fmly,0:n_trnsf_type) )
!!$      ALLOCATE( nlvxyz_even(1:6,1:3,1:MAXVAL(lvxyz_even(j_lev-1,1:3,0:n_wlt_fmly,0:n_trnsf_type)),0:n_wlt_fmly,0:n_trnsf_type) )
!!$      DO trnsf_type = 0,n_trnsf_type
!!$      DO wlt_fmly = 0, n_wlt_fmly   
!!$         CALL accel_indices(lvxyz_odd(:,:,wlt_fmly,trnsf_type),lvxyz_even(:,:,wlt_fmly,trnsf_type), &
!!$              nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type),nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
!!$              nxyz,mxyz,n_prdct(wlt_fmly),n_updt(wlt_fmly),&
!!$              n_assym_prdct(wlt_fmly,trnsf_type),n_assym_updt(wlt_fmly,trnsf_type),n_assym_prdct_bnd(wlt_fmly,trnsf_type),n_assym_updt_bnd(wlt_fmly,trnsf_type), &
!!$              prd,trnsf_type,ibc,j_lev,i_c,jd,dim)
!!$      END DO
!!$      END DO
!!$      !
!!$ 
!!$      !WRITE (6,'("Before reonstruction check on ghost points, COUNT(i_d) = ", I10.10 )' ) COUNT(i_d)     
!!$      DO trnsf_type =0, 0
!!$      DO wlt_fmly = 0, n_wlt_fmly   
!!$         CALL reconstr_check (i_d, wlt_fmly, trnsf_type, nxyz_a, j_lev_a)
!!$      END DO
!!$      END DO
!!$      !WRITE (6,'("After  reonstruction check on ghost points, COUNT(i_d)  = ", I10.10 )' ) COUNT(i_d)
!!$	  
!!$	  IF( debug_level >= 1 ) nwlt_new = COUNT(i_c)
!!$
!!$      IF( debug_level >= 1 ) THEN
!!$         WRITE (*,'(" ")')
!!$         WRITE (*,'("=======================================================")')
!!$         WRITE (*,'("after reconstr_check (on ghost pts), # wlts    = ", I12)') nwlt_new
!!$         WRITE (*,'("after reconstr_check,(on ghost pts) j_lev_new  = ", I6)') j_lev_a
!!$         WRITE (*,'("=======================================================")')
!!$         WRITE (*,'(" ")')
!!$      END IF
!!$     
!!$      !
!!$      DO wlt_fmly = 0, n_wlt_fmly   
!!$         CALL accel_size(lvdxyz_odd(:,:,wlt_fmly),lvdxyz_even(:,:,wlt_fmly),&
!!$              nxyz,mxyz,n_prdct,n_updt,prd,0,ibc,j_lev,i_d,jd,dim)
!!$      END DO
!!$      DEALLOCATE(nlvdxyz_odd,nlvdxyz_even)
!!$      ALLOCATE( nlvdxyz_odd(1:6,1:3,1:MAXVAL(lvdxyz_odd(j_lev-1,1:3,0:n_wlt_fmly)),0:n_wlt_fmly) )
!!$      ALLOCATE( nlvdxyz_even(1:6,1:3,1:MAXVAL(lvdxyz_even(j_lev-1,1:3,0:n_wlt_fmly)),0:n_wlt_fmly) )
!!$
!!$      DO trnsf_type = 0,0 !becuse derivatives are only using trnsf_type = 0
!!$      DO wlt_fmly = 0, n_wlt_fmly   
!!$         CALL accel_indices(lvdxyz_odd(:,:,wlt_fmly),lvdxyz_even(:,:,wlt_fmly), &  
!!$              nlvdxyz_odd(:,:,:,wlt_fmly),nlvdxyz_even(:,:,:,wlt_fmly), &  
!!$              nxyz,mxyz,n_prdct(wlt_fmly),n_updt(wlt_fmly),&
!!$              n_assym_prdct(wlt_fmly,trnsf_type),n_assym_updt(wlt_fmly,trnsf_type), &
!!$			  n_assym_prdct_bnd(wlt_fmly,trnsf_type),n_assym_updt_bnd(wlt_fmly,trnsf_type), &
!!$              prd,trnsf_type,ibc,j_lev,i_d,jd,dim)
!!$         !
!!$ 	  END DO
!!$	  END DO		 
!!$
!!$! END IF !.NOT. Startup
!!$    
!!$      IF (nwlt /= nwlt_old) THEN
!!$         DEALLOCATE (u)  
!!$         ALLOCATE   (u(1:nwlt,1:n_var)) 
!!$         u = 0.0_pr
!!$
!!$
!!$		  
!!$		 IF( flag == 0 ) THEN !adapting to initial condition
!!$			IF( ALLOCATED(f) ) DEALLOCATE (f)  
!!$			ALLOCATE   (f(1:nwlt,1:n_integrated))  !startup case  
!!$			f = 0.0_pr !startup case 
!!$		 END IF
!!$      END IF
!!$
!!$     !************ Inverse Wavelet Transform ****************
!!$     ! Do inverse wlt transform on n_var_interpolate variables (logical mask)
!!$	 mask = n_var_interpolate(:,flag)
!!$	 print *,'mask',mask
!!$     CALL c_wlt_trns_mask (u_old, u , n_var, mask ,mask, .FALSE., &
!!$        .TRUE., nwlt_old, nwlt, j_lev_old, j_lev, HIGH_ORDER, WLT_TRNS_INV, .TRUE., .TRUE.)
!!$
!!$!  END IF !.NOT. Startup
!!$
!!$  if(n_var_exact > 0) THEN
!!$	IF( ALLOCATED(u_ex) ) DEALLOCATE (u_ex)  
!!$    ALLOCATE   (u_ex(1:nwlt,1:n_var_exact)) 
!!$	u_ex = 0.0_pr
!!$  END IF
!!$
!!$  nwlt_p_ghost = COUNT(i_d ) !store total # total active wavelets plus ghost points

END SUBROUTINE adapt_grid



!
! Initialize new Field data base
!
SUBROUTINE init_DB (nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
                    j_lev_old, j_lev_a, j_mn_init, j_mn, j_mx, max_nxyz, nxyz_a, IC_from_restart_file)
  USE precision
  USE pde
  USE share_consts
  USE field
  USE wlt_vars                ! nxyz
  USE io_3D_vars              ! IC_from_file
  USE additional_nodes        ! initialize_additional_nodes
  USE tree_structure          ! ..._DB


!  USE debug_vars
!  USE wavelet_filters_vars
!  USE wlt_trns_util_mod
!  USE wlt_trns_vars
!!$  USE sizes
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: j_mn, j_mx, j_mn_init, max_nxyz, nxyz_a(1:3) 
  INTEGER, INTENT (INOUT) :: j_lev_old, nwlt, nwlt_old, nwltj, nwltj_old, j_lev_a
  LOGICAL, INTENT (INOUT) :: new_grid
  LOGICAL, INTENT (IN)    ::  IC_from_restart_file ! true if restart or IC from restart file
  INTEGER :: wlt_fmly, trnsf_type, ireg, i
  
  !
  ! If we are restarting we use j_mn as the lowest level instead of j_mn_init.
  !
  IF((IC_restart .OR. (IC_from_file .AND. IC_file_fmt == 0)) ) THEN
	j_mn_DB = j_mn
  ELSE
	j_mn_DB = j_mn_init
  END IF

  j_mx_DB = j_mx

  CALL initialize_additional_nodes

!!$  !
!!$  ! Set flag for indices, ireg = 0 normal, or ireg=-1 for restart
!!$  ! IC_file_fmt == 0 means native restart file format
!!$  IF( IC_from_restart_file ) THEN
!!$     ireg=-1
!!$  ELSE
!!$     ireg = 0
!!$  END IF
!!$  

  nxyz(1:dim)=mxyz(1:dim)*2**(j_lev-1) !calculate non-adaptive resolution from levels and M
  
  CALL init_DB_tree( mxyz, prd, j_mn_DB, j_mn_DB, j_mx_DB, dim, n_var )
  stop
  CALL initialize_indices_DB( (.NOT.IC_restart) )
  stop
  CALL add_ghost_DB
  stop
  CALL indices_DB
  
  stop
!!$  CALL indices_db (nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
!!$                j_lev_old, j_lev_a, j_mn_DB, j_mx, ireg)
!!$  ! Note must call indices again with last arg 1 to initialize deriviatives
!!$  ! for elliptic solver (analytic solution). This needs to be fixed to work
!!$  ! in both cases.
!!$  
!!$  CALL indices_db (nwlt_old, nwlt, nwltj_old, nwltj, new_grid, j_lev_old, j_lev_a, j_mn_DB, j_mx, 1)
!!$  
!!$  not_IC_restart: IF( .NOT. IC_from_restart_file )  THEN
!!$     ! If not restarting 
!!$     
!!$     !Allocate field variables
!!$     ALLOCATE (  u(1:nwlt,1:n_var), f(1:nwlt,1:n_integrated))
!!$     f = 0.0_pr ; u = 0.0_pr
!!$     
!!$     IF(n_var_exact > 0) THEN
!!$        ALLOCATE ( u_ex(1:nwlt,1:n_var_exact) )
!!$        u_ex = 0.0_pr
!!$     END IF
!!$     
!!$  ELSE
!!$     CALL update_db_from_u(  u , nwlt ,n_var  , 1, n_var, 1  )
!!$  END IF not_IC_restart
!!$     
!!$  ALLOCATE (   u_old(1:nwlt,1:n_var))
!!$  u_old = u ! we start with u_old and then in adapt grid the adapted data will be put in u
!!$     
!!$
!!$  DO wlt_fmly = 0, n_wlt_fmly
!!$  DO trnsf_type = 0,n_trnsf_type
!!$     CALL accel_size(lvxyz_odd(:,:,wlt_fmly,trnsf_type),lvxyz_even(:,:,wlt_fmly,trnsf_type), &
!!$          nxyz,mxyz,n_prdct(wlt_fmly),n_updt(wlt_fmly),prd,trnsf_type,ibc,j_lev,i_c,jd,dim)
!!$  END DO
!!$  END DO  
!!$  ! 
!!$  IF(ALLOCATED(nlvxyz_odd)) DEALLOCATE(nlvxyz_odd)
!!$  IF(ALLOCATED(nlvxyz_even)) DEALLOCATE(nlvxyz_even)
!!$  
!!$  ALLOCATE(  nlvxyz_odd(1:6,1:3,1:MAXVAL(lvxyz_odd(j_lev-1,1:3,0:n_wlt_fmly,0:n_trnsf_type)),0:n_wlt_fmly,0:n_trnsf_type) )
!!$  
!!$  ALLOCATE( nlvxyz_even(1:6,1:3,1:MAXVAL(lvxyz_even(j_lev-1,1:3,0:n_wlt_fmly,0:n_trnsf_type)),0:n_wlt_fmly,0:n_trnsf_type) )
!!$  DO wlt_fmly = 0, n_wlt_fmly
!!$  DO trnsf_type = 0,n_trnsf_type
!!$     CALL accel_indices(lvxyz_odd(:,:,wlt_fmly,trnsf_type), lvxyz_even(:,:,wlt_fmly,trnsf_type),&
!!$            nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type), nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), nxyz &
!!$           ,mxyz,n_prdct(wlt_fmly),n_updt(wlt_fmly), n_assym_prdct(wlt_fmly,trnsf_type) &
!!$           ,n_assym_updt(wlt_fmly,trnsf_type),n_assym_prdct_bnd(wlt_fmly,trnsf_type) &
!!$           ,n_assym_updt_bnd(wlt_fmly,trnsf_type), prd,trnsf_type,ibc,j_lev,i_c,jd,dim)
!!$  END DO
!!$  END DO  
!!$  
!!$  
!!$  
!!$  !*** do a reconstruction check after indices if we are restarting ****
!!$  IF(IC_from_restart_file ) THEN
!!$     DO trnsf_type =0, 0
!!$     DO wlt_fmly = 0, n_wlt_fmly   
!!$        CALL reconstr_check (i_d, wlt_fmly, trnsf_type, nxyz_a, j_lev_a)
!!$     END DO
!!$     END DO
!!$  END IF
!!$  
!!$  !
!!$  !----------- for derivatives ----------------------------
!!$  !
!!$  DO wlt_fmly = 0, n_wlt_fmly   
!!$	 CALL accel_size(lvdxyz_odd(:,:,wlt_fmly),lvdxyz_even(:,:,wlt_fmly),&
!!$            nxyz,mxyz,n_prdct,n_updt,prd,0,ibc,j_lev,i_d,jd,dim)
!!$  END DO
!!$  IF(ALLOCATED(nlvdxyz_odd))  DEALLOCATE(nlvdxyz_odd)
!!$  IF(ALLOCATED(nlvdxyz_even))  DEALLOCATE(nlvdxyz_even)
!!$  ALLOCATE( nlvdxyz_odd(1:6,1:3,1:MAXVAL(lvdxyz_odd(j_lev-1,1:3,0:n_wlt_fmly)),0:n_wlt_fmly) )
!!$  ALLOCATE( nlvdxyz_even(1:6,1:3,1:MAXVAL(lvdxyz_even(j_lev-1,1:3,0:n_wlt_fmly)),0:n_wlt_fmly) )
!!$  
!!$  DO trnsf_type = 0,0
!!$  DO wlt_fmly = 0, n_wlt_fmly 
!!$  CALL accel_indices(lvdxyz_odd(:,:,wlt_fmly),lvdxyz_even(:,:,wlt_fmly), &
!!$       nlvdxyz_odd(:,:,:,wlt_fmly),nlvdxyz_even(:,:,:,wlt_fmly), &
!!$       nxyz,mxyz,n_prdct(wlt_fmly),n_updt(wlt_fmly), n_assym_prdct(wlt_fmly,trnsf_type),n_assym_updt(wlt_fmly,trnsf_type),&
!!$       n_assym_prdct_bnd(wlt_fmly,trnsf_type),n_assym_updt_bnd(wlt_fmly,trnsf_type), prd,trnsf_type,ibc,j_lev,&
!!$       i_d,jd,dim)
!!$  
!!$  END DO 
!!$  END DO 
 
END SUBROUTINE init_DB

!
! update_db_from_u 
! In this routine we update the values in u from the db
! we also delete points flagged for deletion from the db
! and update j_lev and db_nwlt to refelect any changes.
! (This is a dummy routine for wrk version 
SUBROUTINE update_db_from_u(  u , nwlt , ie, n_var_min, n_var_max, db_offset )
  USE precision
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie
  REAL (pr), INTENT(IN) :: u(1:nwlt,1:ie)
  INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset

END SUBROUTINE update_db_from_u

!
! update_u_from_db_noidices 
! In this routine we update the values in u from the db
! No indices are changed. Only use this routine if the 
! grid has not changed since the last call to update_u_from_db()
!(This is a dummy routine for wrk version 
SUBROUTINE update_u_from_db_noidices(  u , nwlt , ie, n_var_min, n_var_max, db_offset )
  USE precision
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie
  REAL (pr), INTENT(INOUT) :: u(1:nwlt,1:ie)
  INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset

END SUBROUTINE update_u_from_db_noidices

!**************************************************************************
!
! Find spacial derivatives of components already in db
!
!
! Arguments
!u, du, d2u, j_in, nlocal, meth, meth1, 
! ID Sets which derivative is done 
!    10 - do first derivative
!    11 - do first and secont derivative
!    01 - do second derivative
!    if ID > 0 then the second derivative is central difference D_central
!    if ID < 0 then the second derivative is D_upwind followed by D_downwind
! meth  - order of the method, high low,
!
!  dimensions of u are u(1:nlocal,1:ie) 
!  derivative is done on  u(1:nlocal,mn_var:mx_var)
!(This is a dummy routine for wrk version
SUBROUTINE c_diff_fast_db(du, d2u, j_in, nlocal, meth, id, ie, mn_var, mx_var, mn_varD, mx_varD , mn_varD2, mx_varD2)
  USE precision
  USE sizes
  USE wlt_vars   ! dim
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
  INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
  INTEGER, INTENT(IN) ::  mn_var, mx_var ! min and max of second index of u that we are doing the derivatives for.
  INTEGER, INTENT(IN) ::  mn_varD, mx_varD , mn_varD2, mx_varD2 ! min/max extents in db to do 1st/2nd derivative
  REAL (pr), DIMENSION (mn_varD :mx_varD , 1:nlocal,dim), INTENT (INOUT) :: du
  REAL (pr), DIMENSION (mn_varD2:mx_varD2, 1:nlocal,dim), INTENT (INOUT) :: d2u
END SUBROUTINE c_diff_fast_db


SUBROUTINE weights 
  !--Calculates weights for volume integration based on the Trapezoid
  !--integration rule (second-order accurate).
  USE precision
  USE sizes
  USE wlt_vars
  USE util_vars
  USE pde
  IMPLICIT NONE

  INTEGER :: i, j, k, m, idim
  INTEGER, DIMENSION(dim) :: ixyz
  INTEGER, DIMENSION(3,2) :: i_k
  REAL (pr), DIMENSION(dim) :: lxyz
  REAL (pr) :: shft(dim,2), dAh 
  INTEGER :: i1(1), ii, j_df, wlt_type, face_type, dir_type, step, step2, ibndr
  INTEGER, DIMENSION(0:dim) :: i_p, i_p_cube
  INTEGER, DIMENSION(dim) :: ivec, dir, ixyz1, wlt, i_l, i_h
  INTEGER, DIMENSION(dim,1) :: ZERO


!!$IF( Weights_Meth ==   0  ) THEN ! # Weights_Meth, 0: dA=area/nwlt, 1: normal
!!$   WRITE(*,'(A)')  " "
!!$   WRITE(*,'(A)')  "************************************************************"
!!$   WRITE(*,'(A,I3)')  'Setting dA = area/nwlt for Weights Method = ',Weights_Meth
!!$   WRITE(*,'(A)')  "************************************************************"
!!$   WRITE(*,'(A)')  " "
!!$   dA = PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))/nwlt
!!$   dA_level = 0.0_pr
!!$   DO j = 1, j_lev
!!$      dA_level(1:Nwlt_lev(j,1),j) = PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))/Nwlt_lev(j,1)
!!$   END DO 
!!$ELSE
!!$
!!$
!!$  ZERO = 0
!!$  dA = 0.0_pr
!!$  i_k = 0
!!$  lxyz(:) = xyzlimits(2,:)-xyzlimits(1,:)
!!$  i_p(0) = 1
!!$  i_p_cube(0) = 1
!!$  DO i=1,dim
!!$     i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$  END DO
!!$  DO i = 1,dim
!!$     ivec(i) = dim-i+1
!!$  END DO
!!$
!!$
!!$  !first go through coarse levels and assign areas to coarse levels only
!!$  j = 1
!!$  step = 2**(j_lev-j)
!!$  DO wlt_type = MIN(j-1,1),2**dim-1
!!$     DO face_type = 0, 3**dim - 1
!!$        DO j_df = j, j_lev
!!$           DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$              ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$              ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
!!$              i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!!$              DO dir_type = 0,2**dim-1
!!$                 dir = 2*IBITS(dir_type,ivec(:)-1,1)-1
!!$                 shft = 0.0_pr
!!$                 ixyz1=ixyz+step*dir
!!$                 WHERE(prd(1:dim) == 1 .AND. ixyz1(1:dim) < 0) shft(1:dim,1)=lxyz(1:dim)                ! left shift for periodic case
!!$                 WHERE(prd(1:dim) == 1 .AND. ixyz1(1:dim) > nxyz(1:dim)-prd(1:dim)) shft(1:dim,2)=prd(1:dim)*lxyz(1:dim)  ! right shift for periodic case
!!$                 ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim)+prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
!!$                 !checks if subcube is in the domain
!!$                 IF(.NOT.(ANY(ixyz1(1:dim) > nxyz(1:dim) - prd(1:dim)) .OR. ANY(ixyz1(1:dim) < 0)) )  THEN 
!!$                    dAh=1.0_pr
!!$                    DO idim=1,dim
!!$                       dAh=dAh*( REAL(dir(idim),pr)*(xx(ixyz1(idim),idim)-xx(ixyz(idim),idim))+shft(idim,1)+shft(idim,2) )
!!$                    END DO
!!$                    dA(i) = dA(i) + dAh/2**dim
!!$                 END IF
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END DO
!!$
!!$  !----------------- Calculate integration weights by level ----------------------
!!$  dA_level(1:lv_intrnl(j),j)=dA(1:lv_intrnl(j))
!!$  DO ibndr=1,2*dim
!!$     dA_level(lv_bnd(2,ibndr,j):lv_bnd(3,ibndr,j),j)  = dA(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j))
!!$  END DO
!!$  
!!$  !Use machinerey of reconstruction check procedure
!!$
!!$  CALL get_indices_by_coordinate(1,ZERO,i1,1) !preparing iwrk
!!$  DO j = 2,j_lev
!!$     step = 2**(j_lev-j)
!!$     step2 = 2*step
!!$     DO wlt_type = MIN(j-1,1),2**dim-1
!!$        wlt(1:dim) = IBITS(wlt_type,ivec(1:dim)-1,1)
!!$        DO face_type = 0, 3**dim - 1
!!$           DO j_df = j, j_lev
!!$              DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                 ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$                 ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
!!$                 i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!!$                 IF(dA(i) /= 0.0_pr) PRINT *, i,'before dA=',dA(i)
!!$                 DO dir_type = 0,2**dim-1
!!$                    dir = 2*IBITS(dir_type,ivec(:)-1,1)-1
!!$                    shft = 0.0_pr
!!$                    ixyz1=ixyz+step*dir
!!$                    WHERE(prd(1:dim) == 1 .AND. ixyz1 < 0) shft(1:dim,1)=lxyz(:)                ! left shift for periodic case
!!$                    WHERE(prd(1:dim) == 1 .AND. ixyz1 > nxyz(1:dim)-prd(1:dim)) shft(1:dim,2)=prd(1:dim)*lxyz(1:dim)  ! right shift for periodic case
!!$                    ixyz1 = (1-prd(1:dim))*ixyz1+prd(1:dim)*MOD(ixyz1+9*nxyz(1:dim),nxyz(1:dim))
!!$                    !checks if subcube is in the domain
!!$                    IF(.NOT.(ANY(ixyz1 > nxyz(1:dim) - prd(1:dim)) .OR. ANY(ixyz1 < 0)) )  THEN 
!!$                       dAh=1.0_pr
!!$                       DO idim=1,dim
!!$                          dAh=dAh*( REAL(dir(idim),pr)*(xx(ixyz1(idim),idim)-xx(ixyz(idim),idim))+shft(idim,1)+shft(idim,2) )
!!$                       END DO
!!$                       dA(i) = dA(i) + dAh/2**dim
!!$                    END IF
!!$                 END DO
!!$                 IF(dA(i) <= 0.0_pr) PRINT *, i,'after dA=',dA(i)
!!$                 i_l(:) = MAX(ixyz(:)-step,ZERO(:,1))
!!$                 i_h(:) = MIN(i_l(:)+step2,nxyz(:)) 
!!$                 i_l(:) = MAX(i_h(:)-step2,ZERO(:,1))
!!$                 i_l(:) = (1-prd(:))*i_l(:) + prd(:)*( ixyz - step )
!!$                 i_h(:) = (1-prd(:))*i_h(:) + prd(:)*( ixyz + step )
!!$                 i_l(:) = ixyz(:) + ( i_l(:) - ixyz(:) ) * wlt(:)
!!$                 i_h(:) = ixyz(:) + ( i_h(:) - ixyz(:) ) * wlt(:)
!!$                 !getting i based on location
!!$                 i_p_cube(1:dim) = (i_h-i_l)/step2 + 1
!!$                 DO idim =1, dim
!!$                    i_p_cube(idim) = i_p_cube(idim-1)*i_p_cube(idim)
!!$                 END DO
!!$                 DO m = 1,i_p_cube(dim)
!!$                    ixyz1 = i_l + INT(MOD(m-1,i_p_cube(1:dim))/i_p_cube(0:dim-1))*step2
!!$                    ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(:)+9*nxyz(1:dim),nxyz(1:dim))
!!$                     CALL get_indices_by_coordinate(1,ixyz1(:),i1(1),0)
!!$                     dA(i1(1)) = dA(i1(1)) - dA(i)/i_p_cube(dim)
!!$                 END DO
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END DO
!!$     !----------------- Calculate integration weights by level ----------------------
!!$     dA_level(1:lv_intrnl(j),j)=dA(1:lv_intrnl(j))
!!$     DO ibndr=1,2*dim
!!$        dA_level(lv_bnd(2,ibndr,j):lv_bnd(3,ibndr,j),j)  = dA(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j))
!!$     END DO
!!$     !----------------------------------------------------------------------------
!!$
!!$  END DO
!!$  
!!$  CALL get_indices_by_coordinate(1,ZERO,i1,-1) !cleaning the iwrk
!!$END IF !IF( Scale_Meth == 1 .OR. Scale_Meth == 2 ) THEN
!!$  IF( ANY(dA < 0) ) PRINT *,'WARNING: dA is negative'
!!$
!!$  sumdA = sum(dA) ! calculate here to use in varies places
!!$ 
!!$  PRINT *, 'A=',sumdA,PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))
!!$  PRINT *, 'finish claculating weights'
END SUBROUTINE weights


!
! 
!**************************************************************************
!
! Find local low-pass filtered u, vector version
! Calls local_lowpass_filt_wrk  for each value in second arg of u
!
! Arguments
!u, j_in, nlocal
!  dimensions of u are u(1:nlocal,1:ie) 
!  filtering is done on  u(1:nlocal,mn_var:mx_var)
SUBROUTINE local_lowpass_filt(u, j_in, nlocal, ie, mn_var, mx_var, filter_support, lowpassFilterType, tensorialFilt )
  USE precision
  USE sizes
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal
  INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
  INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
  INTEGER, INTENT(IN) :: filter_support ! support of low-pass filter -filter_support:filter_support on thelocal scale
  INTEGER, INTENT(IN) :: lowpassFilterType ! 0 - volume averged, 1 - trapezoidal 
  LOGICAL, INTENT(IN) :: tensorialFilt ! if .TRUE. uses tensorial filter for comparison with lines

  INTEGER :: i
  REAL (pr), DIMENSION (1:nlocal, ie), INTENT (INOUT) :: u

!!$  DO i = mn_var, mx_var
!!$	CALL local_lowpass_filt_wrk(i, u, j_in, nlocal, ie, filter_support, lowpassFilterType, tensorialFilt )
!!$  END DO

END SUBROUTINE local_lowpass_filt


!************************** Auxliary functions that are DB specific
!this subroutine uses working array iwrk.  It is not memory efficient this way, but in actual DBs it is more efficient.
SUBROUTINE get_indices_by_coordinate(nvec,ixyz_vec,i_vec,ireg)
  USE precision
  USE wlt_vars   ! dim
  IMPLICIT NONE
  INTEGER , INTENT(IN) :: nvec,ireg
  INTEGER, DIMENSION(dim,nvec), INTENT(IN) :: ixyz_vec !ixyz coordinates for points needed
  INTEGER, DIMENSION(nvec), INTENT(OUT) :: i_vec       !i_vec is the vector of indices in 

  INTEGER :: i, ii, j, k, kk, j_df, wlt_type, face_type
  INTEGER, DIMENSION(dim) :: ixyz
  INTEGER, DIMENSION(0:dim) :: i_p

!!$  i_p(0) = 1
!!$  DO i=1,dim
!!$    i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$  END DO
!!$
!!$  IF(ireg == 1) THEN !putting inverse information to iwrk
!!$     DO j = 1, j_lev
!!$        DO wlt_type = MIN(j-1,1),2**dim-1
!!$           DO face_type = 0, 3**dim - 1
!!$              DO j_df = j, j_lev
!!$                 DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                    ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$                    ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
!!$                    iwrk(ii) = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!!$                 END DO
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END DO
!!$  ELSE IF(ireg == 0) THEN !extracting inverse index
!!$     DO i = 1,nvec
!!$        kk = 1+SUM(ixyz_vec(1:dim,i)*i_p(0:dim-1)) ! index on j_lev level
!!$        i_vec(i) = iwrk(kk)
!!$     END DO
!!$  ELSE IF(ireg == -1) THEN !cleaning iwrk
!!$     DO j = 1, j_lev
!!$        DO wlt_type = MIN(j-1,1),2**dim-1
!!$           DO face_type = 0, 3**dim - 1
!!$              DO j_df = j, j_lev
!!$                 DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                    ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$                    iwrk(ii) = 0
!!$                 END DO
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END IF
  
END SUBROUTINE get_indices_by_coordinate

SUBROUTINE release_memory_DB
  USE precision
  IMPLICIT NONE
  
  ! Not sure why these are not defined here. Gives error in deallocate.
  !DEALLOCATE (iwrk, wrk, indx_old, indx, i_c,  i_d, &
  !            lv_intrnl, lv_bnd, lv, lvj, nlv, nlvj, nlvjD, &
  !            lvxyz_odd, lvxyz_even, nlvxyz_odd, nlvxyz_even,  &
  !            lvdxyz_odd, lvdxyz_even, nlvdxyz_odd, nlvdxyz_even,  &
  !            wgh_updt, wgh_prdct, wgh_df, wgh_d2f,  wgh_updt_interp, wgh_prdct_interp, &
  !            h )
!!$			  
!!$   DEALLOCATE (	xx, Nwlt_lev, indx_DB)

END SUBROUTINE release_memory_DB


END MODULE wlt_trns_mod
!**************************************************************************
! End wavelet transform subroutines
!**************************************************************************

