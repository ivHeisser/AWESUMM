!
! wavelet filterign routines
!
MODULE wavelet_filters_mod

USE precision
USE debug_vars
USE pde
USE sizes
USE wlt_vars
USE wlt_trns_mod
USE wlt_trns_util_mod
USE wavelet_filters_vars

CONTAINS

!
! u is passed in real space
! GridTest_filt: 0 - grid level filter, 1 - test level filter
!
SUBROUTINE mdl_filt_by_type(u_in,ne_local,GridTest_filt)
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: ne_local, GridTest_filt
  REAL (pr), DIMENSION (1:nwlt,1:ne_local) , INTENT (INOUT) :: u_in


  IF(GridTest_filt ==  GRIDfilter) THEN ! Grid-level filter
     IF(mdl_filt_type_grid == MDL_FILT_LPlocal) THEN
       CALL local_lowpass_filt( u_in(:,1:ne_local), j_lev, nwlt, ne_local, 1, ne_local, &
                                lowpassfilt_support_GRID, lowpass_filt_type_GRID, tensorial_filt )
     ELSE
        CALL wlt_filt_wmask( u_in(:,1:ne_local),ne_local,u_g_mdl_gridfilt_mask)
     END IF
  ELSE IF(GridTest_filt == TESTfilter) THEN ! Test-level filter
     IF(mdl_filt_type_test == MDL_FILT_LPlocal) THEN
       CALL local_lowpass_filt( u_in(:,1:ne_local), j_lev, nwlt, ne_local, 1, ne_local, &
                                lowpassfilt_support_TEST, lowpass_filt_type_TEST, tensorial_filt )
     ELSE
        CALL wlt_filt_wmask( u_in(:,1:ne_local),ne_local,u_g_mdl_testfilt_mask)
     END IF
  END IF

END SUBROUTINE mdl_filt_by_type


SUBROUTINE wlt_filt_wmask(u,ie,mask)
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: ie
  REAL (pr), DIMENSION (1:nwlt,1:ie) , INTENT (INOUT) :: u
  REAL (PR), DIMENSION (1:nwlt)      ,INTENT (IN) :: mask

  INTEGER i

PRINT *,'wlt_filt_wmask(), nwlt = ',  nwlt
PRINT *,'wlt_filt_wmask(), ie = ',  ie
PRINT *,'wlt_filt_wmask(), sum(mask) = ',  sum(mask)

  CALL c_wlt_trns (u, ie, 1, ie, HIGH_ORDER, WLT_TRNS_FWD)

  DO i = 1, ie
     u(:,i) = u(:,i)*mask
  END DO
     
  CALL c_wlt_trns (u,  ie, 1, ie, HIGH_ORDER, WLT_TRNS_INV)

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
!         MDL_FILT_NONE         - 0: no filter (mask all 1.0_pr)
!         MDL_FILT_EPS          - 1:  u > eps filter
!         MDL_FILT_2EPS         - 2:  u > 2eps filter
!         MDL_FILT_jm1          - 3:  retain all collocation pts up to level j-1 (LES)
!         MDL_FILT_jm2          - 4:  retain all collocation pts up to level j-2 (LES)
!         MDL_FILT_2EPSplus     - 5:  u > 2eps filter + adjecent zone 
!         MDL_FILT_LPlocal      - 6:  u > local low-pass filter
!         MDL_FILT_EPSexpl      - 7   u > eps_explicit filter  
!         MDL_FILT_EPSexplplus  - 8   u > eps_explicit filter + adjecent zone 
!         MDL_FILT_2EPSexpl     - 9   u > 2eps_explicit filter  
!         MDL_FILT_2EPSexplplus - 10  u > 2eps_explicit filter + adjecent zone 
!
! 
SUBROUTINE  make_mdl_filts( u , n_filt, scl , type_grid, type_test) 
  IMPLICIT NONE
  INTEGER  , INTENT(IN) :: type_grid, type_test, n_filt
  REAL (pr), DIMENSION (1:nwlt,1:n_filt) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:n_var), INTENT (IN) :: scl

  INTEGER ie,i
  REAL (pr), DIMENSION (1:nwlt,1:n_filt)  :: utmp
  INTEGER ,SAVE :: nwlt_saved = -1 ! set to -1 so masks get allocated on first call
  LOGICAL :: check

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
  IF( .NOT. ALLOCATED(u_g_mdl_gridfilt_mask)) ALLOCATE(u_g_mdl_gridfilt_mask(1:nwlt))
  IF( .NOT. ALLOCATED(u_g_mdl_testfilt_mask)) ALLOCATE(u_g_mdl_testfilt_mask(1:nwlt))


u_g_mdl_gridfilt_mask = 0.0_pr
u_g_mdl_testfilt_mask = 0.0_pr

utmp(:,1:n_filt) = u(:,1:n_filt) !save a tmp copy of u

CALL c_wlt_trns (utmp(1:nwlt,1:n_filt), n_filt, 1, n_filt, HIGH_ORDER, WLT_TRNS_FWD)

! grid filter

CALL mdl_filt( u_g_mdl_gridfilt_mask, utmp(1:nwlt,1:n_filt) , scl(1:n_filt) , n_filt, type_grid )

! test filter
CALL mdl_filt( u_g_mdl_testfilt_mask, utmp(1:nwlt,1:n_filt) , scl(1:n_filt) , n_filt, type_test )

PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_gridfilt_mask) = ', SUM(u_g_mdl_gridfilt_mask(1:nwlt))
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_testfilt_mask) = ', SUM(u_g_mdl_testfilt_mask(1:nwlt))
PRINT *, 'nwlt, nwlt_saved',nwlt, nwlt_saved

END SUBROUTINE make_mdl_filts

!
! set the mdl filt mask
! u - in wlt space
! scl
! type - type of filter
!
SUBROUTINE mdl_filt( filt_mask, u , scl , n_filt, type) 
  USE wlt_trns_vars      ! indx_DB
  IMPLICIT NONE
  INTEGER  , INTENT(IN) :: n_filt, type
  REAL (pr), DIMENSION (1:nwlt,1:n_filt) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:n_filt), INTENT (IN) :: scl
  REAL (pr), DIMENSION (1:nwlt) , INTENT (INOUT) :: filt_mask

  REAL (pr), DIMENSION (1:n_filt) :: m
  INTEGER :: ie,i, j_out 
  INTEGER :: j, jflt, j_df, wlt_type, face_type, k


  filt_mask(:) = 0.0_pr
  ! no filter
  IF( type == MDL_FILT_NONE ) THEN
     filt_mask(:) = 1.0_pr 
  ! eps or 2eps filter
  ELSE IF( type == MDL_FILT_EPS .or. type == MDL_FILT_2EPS .or. &
           type == MDL_FILT_EPSexpl .or. type == MDL_FILT_2EPSexpl) THEN
     IF( type == MDL_FILT_EPS ) THEN 
        m = eps*scl
        PRINT *,'m = eps*scl = ', m
     ELSE IF( type == MDL_FILT_2EPS )  THEN 
        m = 2.0_pr * eps*scl
        PRINT *,'m = 2 * eps*scl = ', m
     ELSE IF( type == MDL_FILT_EPSexpl )  THEN
        m = eps_expl*scl
        PRINT *,'m = eps_expl*scl = ', m
     ELSE IF( type == MDL_FILT_2EPSexpl )  THEN
        m = 2.0_pr*eps_expl*scl
        PRINT *,'m = 2*eps_expl*scl = ', m
     END IF
     DO i = 1, nwlt
        IF( ANY(ABS(u(i,1:dim)) >= m) ) filt_mask(i) = 1.0_pr
     END DO
  ELSE IF( type ==  MDL_FILT_jm1 .OR. type ==  MDL_FILT_jm2 ) THEN
     IF( type ==  MDL_FILT_jm1) jflt = j_lev-1 ! LES level filter at j-1
     IF( type ==  MDL_FILT_jm2) jflt = j_lev-2 ! LES level filter at j-2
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
  ELSE IF( type ==  MDL_FILT_2EPSplus ) THEN
     CALL mdl_filt_EPSplus( filt_mask, u, scl, 2.0_pr*eps, dim)
  ELSE IF( type ==  MDL_FILT_EPSexplplus ) THEN
     CALL mdl_filt_EPSplus( filt_mask, u, scl, eps_expl, dim)
  ELSE IF( type ==  MDL_FILT_2EPSexplplus ) THEN
     CALL mdl_filt_EPSplus( filt_mask, u, scl, 2.0_pr*eps_expl, dim)
  ELSE IF( type ==  MDL_FILT_LPlocal ) THEN
     !This option is achieve my different subroutine: local_lowpass_filt
  ELSE
     ! ERROR
     PRINT *,' Error in mdl_filt(), unknown filt type :', type
     PRINT *,' Exiting....'
     stop
  END IF
 
END SUBROUTINE mdl_filt


END MODULE wavelet_filters_mod
