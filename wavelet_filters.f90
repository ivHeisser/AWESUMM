!
! wavelet filterign routines
!
MODULE wavelet_filters_mod


USE wavelet_filters_vars
USE wlt_vars

CONTAINS

!
! wlt filter u with the mask
! u is passed in real space
!
SUBROUTINE wlt_filt_wmask(u,ie,mask)
  USE pde
  USE sizes
  USE wlt_trns_mod
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: ie
  REAL (pr), DIMENSION (1:nwlt,1:ie) , INTENT (INOUT) :: u
  REAL (PR), DIMENSION (1:nwlt)      ,INTENT (IN) :: mask

  INTEGER i, wlt_fmly

  wlt_fmly = 1 ! need to pass it as a parameter

PRINT *,'wlt_filt_wmask(), nwlt = ',  nwlt
PRINT *,'wlt_filt_wmask(), ie = ',  ie
PRINT *,'wlt_filt_wmask(), sum(mask) = ',  sum(mask)

  CALL c_wlt_trns (u, ie, 1, ie, wlt_fmly, WLT_TRNS_FWD)

  DO i = 1, ie
     u(:,i) = u(:,i)*mask
  END DO
     
  CALL c_wlt_trns (u,  ie, 1, ie, wlt_fmly, WLT_TRNS_INV)

END SUBROUTINE wlt_filt_wmask
!
! setup the model filter masks. (only called if we are using a sgs model)
! u - filed components in wlt space
! nwlt number of active wlts
!
! u
! scl
! type_grid   - type of grid filter
! type_test   _ type of test filter
!   - defined types: 
!         MDL_FILT_NONE - 0: no filter (mask all 1.0_pr)
!         MDL_FILT_EPS  - 1:  u > eps filter
!         MDL_FILT_2EPS - 2:  u > 2eps filter
!         MDL_FILT_jm1  - 3:  retain all collocation pts up to level j-1 (LES)
!
! 
SUBROUTINE  make_mdl_filts( u , scl , type_grid, type_test) 
  USE precision
  USE pde
  USE sizes
  USE wlt_trns_mod
  IMPLICIT NONE
  REAL (pr), DIMENSION (1:nwlt,1:dim) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:n_var), INTENT (IN) :: scl
  INTEGER  , INTENT(IN) :: type_grid, type_test

  INTEGER ie,i
  REAL (pr), DIMENSION (1:nwlt,1)  :: utmp
  INTEGER ,SAVE :: nwlt_saved = -1 ! set to -1 so masks get allocated on first call

PRINT *,' top make_mdl_filts nwlt =' , nwlt

  !
  ! Allocate masks if necessary
  !
  IF( nwlt /= nwlt_saved ) THEN
     IF( ALLOCATED(u_g_mdl_gridfilt_mask)) DEALLOCATE(u_g_mdl_gridfilt_mask)
     IF( ALLOCATED(u_g_mdl_testfilt_mask)) DEALLOCATE(u_g_mdl_testfilt_mask)
     ALLOCATE(u_g_mdl_gridfilt_mask(1:nwlt))
     ALLOCATE(u_g_mdl_testfilt_mask(1:nwlt))
     nwlt_saved = nwlt
  END IF


u_g_mdl_gridfilt_mask = 0.0_pr
u_g_mdl_testfilt_mask = 0.0_pr

!
! NOTE this should be changed so one call to c_wlt_trns does 1:dim transform. Much faster
!

PRINT *,'make_mdl_filts 2'
  DO ie = 1, dim
PRINT *,'make_mdl_filts 3'
     utmp(:,1) = u(:,ie) !save a tmp copy of u
PRINT *,'make_mdl_filts 4'
     CALL c_wlt_trns (utmp(1:nwlt,1), 1, 1, 1, HIGH_ORDER, WLT_TRNS_FWD)

 PRINT *,'make_mdl_filts 5'
    ! grid filter
      
      CALL mdl_filt( u_g_mdl_gridfilt_mask, utmp(1:nwlt,1) , scl(ie) , type_grid )

PRINT *,'make_mdl_filts 6'
      ! test filter
       
      CALL mdl_filt( u_g_mdl_testfilt_mask, utmp(1:nwlt,1) , scl(ie) , type_test )

  END DO
PRINT *,'make_mdl_filts 7'
 
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_gridfilt_mask) = ', SUM(u_g_mdl_gridfilt_mask(1:nwlt))
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_testfilt_mask) = ', SUM(u_g_mdl_testfilt_mask(1:nwlt))
PRINT *, 'nwlt, nwlt_saved',nwlt, nwlt_saved

END SUBROUTINE  

!
! set the mdl filt mask
! u - in wlt space
! scl
! type - type of filter
!
SUBROUTINE mdl_filt( filt_mask, u , scl , type) 
  USE precision
  USE pde
  USE sizes
  USE wlt_trns_vars
  USE wlt_trns_util_mod

  IMPLICIT NONE
  REAL (pr), DIMENSION (1:nwlt,1) , INTENT (IN) :: u
  REAL (pr), INTENT (IN) :: scl
  REAL (pr), DIMENSION (1:nwlt) , INTENT (INOUT) :: filt_mask
  INTEGER  , INTENT(IN) :: type

  REAL (pr) :: m
  INTEGER :: ie,i, j_out 
  INTEGER :: j, jflt, j_df, wlt_type, face_type, k



  ! no filter
  IF( type == 0 ) THEN
     filt_mask(:) = 1.0_pr 
  ! eps or 2eps filter
  ELSE IF( type == 1 .or. type == 2 ) THEN
     IF( type == 1 ) THEN 
        m = eps*scl
        PRINT *,'m = eps*scl = ', m
     ELSE IF( type == 2 )  THEN 
        m = 2.0_pr * eps*scl
        PRINT *,'m = 2.0_pr * eps*scl = ', m
     END IF
     WHERE(ABS(u(1:nwlt,1)) >= m)
        filt_mask(1:nwlt) = 1.0_pr
     ENDWHERE
  ELSE IF( type == 3 .OR. type == 4 ) THEN
     IF( type == 3) jflt = j-1 ! LES level filter at j-1
     IF( type == 3) jflt = j-2 ! LES level filter at j-2
     DO j = 1, jflt
        DO wlt_type = MIN(j-1,1),2**dim-1
           DO face_type = 0, 3**dim - 1
              DO j_df = j, j_lev
                 DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                   filt_mask(indx_DB(j_df,wlt_type,face_type,j)%p(k)%i) = 1.0_pr
                 END DO
              END DO
           END DO
        END DO
     END DO
  ELSE
     ! ERROR
     PRINT *,' Error in mdl_filt(), unknown filt type :', type
     PRINT *,' Exiting....'
     stop
  END IF
 
END SUBROUTINE mdl_filt


END MODULE wavelet_filters_mod
