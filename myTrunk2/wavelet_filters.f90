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

  !
  ! Find local low-pass filtered u, vector version
  !
  ! Arguments
  !u, j_in, nlocal
  !  dimensions of u are u(1:nlocal,1:ie) 
  !  filtering is done on  u(1:nlocal,mn_var:mx_var)
  ! u -> comes in unfiltered -> comes out filtered
  !If fitler coefficeints are positive, filter is positive, since it does nto use wavelet transform to interpolate to
  !ghost points.
  SUBROUTINE local_lowpass_filt(u_local, j_in, nlocal, ie, mn_var, mx_var, filter_support, lowpassFilterType, tensorialFilt )
    USE precision
    USE sizes
    USE wlt_trns_vars
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal
    INTEGER, INTENT(IN) ::   ie  ! number of equations in u
    INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
    REAL (pr), DIMENSION (1:nlocal,ie), INTENT (INOUT) :: u_local
    REAL (pr), DIMENSION (1:nlocal,ie) :: fuh
    INTEGER, INTENT(IN) :: filter_support ! support of low-pass filter -filter_support:filter_support on thelocal scale
    INTEGER, INTENT(IN) :: lowpassFilterType ! 0 - top-hat volume averged, 1 - trapezoidal 
    LOGICAL, INTENT(IN) :: tensorialFilt ! if .TRUE. uses tensorial filter for comparison with lines
    REAL (pr) :: wf_1d(-filter_support:filter_support)
    REAL (pr) :: wf((2*filter_support+1)**dim), wf_loc((2*filter_support+1)**dim), u_loc((2*filter_support+1)**dim,1:ie)
    INTEGER :: n_lowpassfilt, lowpassfilt_shift 
    INTEGER :: i_p(0:dim), i_p_f(0:dim), i_p_xyz(0:dim), i_l(dim), i_h(dim), ixyz(dim), ixyz1(3)
    INTEGER :: step, i, ii, j, k, kk, idim
    LOGICAL :: mask_loc((2*filter_support+1)**dim)
    INTEGER :: ONE, i1(1), j_df, wlt_type, face_type

    ONE = 1
    ixyz = 0
    ixyz1 = 0 ! to ensure that it works with i_c(:,:,:), whihc is always 3-D

    CALL get_indices_by_coordinate(1,ixyz,j_lev,i1,1) !preparing iwrk


    n_lowpassfilt = 2*filter_support+1
    lowpassfilt_shift = filter_support+1

    wf_1d = 0.0_pr
    IF(lowpassFilterType == lowpassFilterType_TRAPEZOIDAL) THEN ! trapezoidal volume averaged filter
       DO ii = -1,1
          wf_1d(ii) = 1.0_pr/REAL(2*2**ABS(ii),pr) 
       END DO
    ELSE ! top-hat volume averaged filter with filter support filt_support
       wf_1d(-filter_support:filter_support) = 1.0_pr / REAL(n_lowpassfilt,pr)
    END IF

    IF( tensorialFilt ) THEN !tensorial filter
       PRINT *, 'Curently is not implemented'
       PRINT *, 'If you need tensorial filters, then the only way to do it is to do sequantial filtering from i=1:dim'
       STOP
    ELSE	!volume filter
       !--------------- global use ----------------------------------------
       i_p(0) = 1
       i_p_f(0) = 1
       i_p_f(1:dim) = n_lowpassfilt
       DO ii =1, dim
          i_p_f(ii) = i_p_f(ii-1)*i_p_f(ii)
       END DO

       wf = 1.0_pr
       DO ii = 1,i_p_f(dim)
          ixyz(1:dim) = -filter_support + INT(MOD(ii-1,i_p_f(1:dim))/i_p_f(0:dim-1)) 
          DO idim = 1, dim
             wf(ii) = wf(ii)*wf_1d(ixyz(idim))
          END DO
       END DO

       !=============================== new way ==============================================
       i_p_xyz(0) = 1
       DO i=1,dim
          i_p_xyz(i) = i_p_xyz(i-1)*(1+nxyz(i))
       END DO
       !low-pass filtering at j_filt_local level all the points at level of resolution j_filt_local and below
       DO j_df = MIN(j_in,j_lev),  MIN(j_in,j_full), -1 !@
          step = 2**(j_lev-j_df)
          DO j = 1, j_df
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                      ixyz(1:dim) = INT(MOD(ii-1,i_p_xyz(1:dim))/i_p_xyz(0:dim-1))
                      i_l = ixyz(1:dim) - filter_support*step
                      i_h = ixyz(1:dim) + filter_support*step
                      i_l = (1-prd(1:dim)) * MAX(0,i_l) + prd(1:dim) * i_l
                      i_h = (1-prd(1:dim)) * MIN(nxyz(1:dim),i_h) + prd(1:dim) * i_h
                      i_l = ( i_l-ixyz(1:dim) ) / step
                      i_h = ( i_h-ixyz(1:dim) ) / step
                      i_p(1:dim) = (i_h-i_l) + 1
                      DO ii =1, dim
                         i_p(ii) = i_p(ii-1)*i_p(ii)
                      END DO
                      DO ii = 1,i_p(dim)
                         ixyz1(1:dim) = i_l + INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) 
                         kk = 1 + SUM( (filter_support+ixyz1(1:dim))*i_p_f(0:dim-1) ) !how to convert 3-D coordinate to 1-D!
                         ixyz1(1:dim) = ixyz(1:dim)+ step*ixyz1(1:dim)
                         ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
                         CALL get_indices_by_coordinate(1,ixyz1(:),j_lev,i1(1),0)
                         mask_loc(ii) = LOGICAL( i1(1) > 0) 
                         u_loc(ii,mn_var:mx_var)    = u_local(MAX(ONE,i1(1)), mn_var:mx_var) ! if i1 = 0, assign u(1) value, but do not use it in sum
                         wf_loc(ii)   = wf(kk)
                      END DO
                      DO ii = mn_var, mx_var
                         fuh(i,ii) = SUM( u_loc(1:i_p(dim),ii) * wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) ) &
                              / SUM( wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) )
                      END DO
                   END DO
                END DO
             END DO
          END DO
       END DO
    END IF
    
    u_local(:,mn_var:mx_var) = fuh(:,mn_var:mx_var)

    ixyz = 0
    CALL get_indices_by_coordinate(1,ixyz,j_lev,i1,-1) !cleaning the iwrk


  END SUBROUTINE local_lowpass_filt

END MODULE wavelet_filters_mod
