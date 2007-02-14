! tests wavelet transform as a "stand-alone" subroutine
!
PROGRAM wavelet_transform_test
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod       ! init_DB(), c_wlt_trns_mask()
  USE field              ! u
  USE io_3D              ! read_solution()
  USE io_3D_vars
  USE wlt_vars           ! maxval_n_updt
  USE wlt_trns_vars      ! indx_DB
  USE wlt_trns_util_mod  ! imp6
  IMPLICIT NONE

  REAL (pr), DIMENSION (:), POINTER :: scl
  INTEGER   :: i
  LOGICAL :: new_grid
  INTEGER :: j_lev_old, j_mn_init, j_filt

  INTEGER :: trnsf_type
  INTEGER ::  nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low 
  INTEGER ::  nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high
  INTEGER :: i_h_inp, i_l_inp, wlt_fmly

  CHARACTER(LEN=*), PARAMETER :: filename = &
       !'../../TestCases/SmallVortexArrayTest1/results_good/ccase_small_vortex_array_db_wrk.0006.res'
       !'../../TestCases/SmallVortexArrayTest1/results/ccase_small_vortex_array.2D.0006.res'
       !'../../TestCases/EllipticTest1/results/ccase_elliptic_poisson.3D.0000.res'
       !'../../TestCases/EllipticTest1/results/ccase_elliptic_poisson.0000.res'
       '../../TestCases/channel_compressible/results/ceuler_test.0000.res'
       !'../../TestCases/channel_incompressible/results/cchannel.0000.res'

  CALL read_solution( scl, DO_RESTART_FALSE, TRIM(filename), DO_READ_ALL_VARS_TRUE )
  n_var = SIZE(u_variable_names(:))

  !-----------------------------------------------------------
  ! CALL read_input(...)
  maxval_n_updt = maxval(n_updt)
  maxval_n_prdct = maxval(n_prdct)
  n_diff = 1
  DO i=1,dim
     xyzlimits(1,i) = xx(0,i)
     xyzlimits(2,i) = xx(nxyz(i),i)
  END DO


  !-----------------------------------------------------------
  !CALL read_input_finalize()
  i_h_inp = 123456
  i_l_inp = 111111
  !**************** Predefeine maximum assymetry allowed ***********************************
  DO trnsf_type = 0, n_trnsf_type !0 - regular, 1 - inernal
     n_assym_prdct(:,trnsf_type)     = MAX(0*n_prdct,n_prdct)!0 !  N_assym_prdct for regualr wavelet transform       %
     n_assym_prdct_bnd(:,trnsf_type) = MAX(0*n_prdct,n_prdct)!1 !  N_assym_prdct_bnd for regualr wavelet transform   % 
     n_assym_updt(:,trnsf_type)      = 0!MAX(0*n_updt, n_updt)!0 !  N_assym_updt for regualr wavelet transform        %
     n_assym_updt_bnd(:,trnsf_type)  = 0!MAX(0*n_updt, n_updt)!1 !  N_assym_updt_bnd for regualr wavelet transform    %
  END DO
  nd_assym_high        = 0!MAX(0,n_diff)!0 !  Nd_assym_high                                     %
  nd_assym_bnd_high    = 1!MAX(1,n_diff)!1 !  Nd_assym_bnd_high                                 %
  nd2_assym_high       = 0!MAX(0,n_diff) !  Nd2_assym_high                                    %
  nd2_assym_bnd_high   = 2!MAX(2,n_diff) !  Nd2_assym_bnd_high                                %
  nd_assym_low         = 0!2*n_diff +3 !  Nd_assym_low                                      %
  nd_assym_bnd_low     = 1!2*n_diff +3 !  Nd_assym_bnd_low                                  %
  nd2_assym_low        = 0!2*n_diff +3 !  Nd2_assym_low                                     %
  nd2_assym_bnd_low    = 2!2*n_diff +3 !  Nd2_assym_bnd_low                                 %
!**********************************************************************************

  nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
  nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/) 
  nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
  nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/) 

  nbnd = 0
  ibnd=imp6(i_h_inp)
  ibc=imp6(i_l_inp)
  PRINT *,'ibnd:',ibnd,'ibc:',ibc
  !tol =MAX(1.e-3_pr*eps_run,1.e-12_pr)
  IF(prd(1) == 1) THEN
     ibc(1)=0
     ibc(2)=0
     grid(1)=0
  END IF
  IF(prd(2) == 1) THEN
     ibc(3)=0
     ibc(4)=0
     grid(2)=0
  END IF
  IF(prd(3) == 1) THEN
     ibc(5)=0
     ibc(6)=0
     grid(3)=0
  END IF

  !-----------------------------------------------------------
  ! CALL check_inputs(...)
  jd = 1
  IF(dim==2) THEN
     mxyz(3) = 1
     prd(3) = 1
     jd = 0 
  END IF

  !-----------------------------------------------------------
  !  CALL alloc_variable_mappings
  !  CALL map_veloc_timesteps
  ALLOCATE (n_var_adapt(1:n_var,0:1))
  ALLOCATE (n_var_interpolate(1:n_var,0:1))
  ALLOCATE (n_var_index(1:n_var))
  n_var_adapt(:,0) = .TRUE.
  n_var_interpolate(:,0) = .TRUE.
  DO i=1,n_var        
     n_var_index(i) = i        
  END DO




  !ALLOCATE (n_var_exact_soln(1:n_var,0:1))
  !ALLOCATE (n_var_save(1:n_var))
  !ALLOCATE (n_var_req_restart(1:n_var))
  !ALLOCATE (n_var_wlt_fmly(1:n_var))
  !n_var_adapt = .FALSE. ;n_var_interpolate = .FALSE. ; n_var_exact_soln = .FALSE. ; n_var_save = .FALSE.
  !n_var_req_restart = .TRUE. ! require all by default
  !n_var_index = 0 

  !-----------------------------------------------------------


  DO i=1,n_var
     WRITE(*,'(A," MAX is ",E12.5)') TRIM(u_variable_names(i)), MAXVAL(ABS(u(1:nwlt,i)))
  END DO

  !-------------------------------------------------------------------------------------------------
  !--  inverse wavelet transform things
  !-------------------------------------------------------------------------------------------------
  PRINT *, 'init_DB()----------------------------------------------------------------'
  CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
       j_lev_old, j_lev, j_mn_init, j_mn, j_mx , MAXVAL(nxyz) , nxyz, .TRUE. )

  PRINT *, 'c_wlt_trns_mask()--------------------------------------------------------'
  CALL c_wlt_trns_mask (u, u, n_var, n_var_interpolate(:,0), n_var_adapt(:,0), .TRUE., .FALSE.,&
       nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_UPDATE_DB_FROM_U, DO_UPDATE_U_FROM_DB)
  !-------------------------------------------------------------------------------------------------
  !--  inverse wavelet transform things
  !-------------------------------------------------------------------------------------------------

  DO i=1,n_var
     WRITE(*,'(A," MAX is ",E12.5)') TRIM(u_variable_names(i)), MAXVAL(ABS(u(1:nwlt,i)))
  END DO

  
  ! ------------------------------
  ! nothing is allocated in C_WLT_TRNS_MASK()
  ! safe allocation has been performed in INIT_DB()
  ! allocated in MAIN
  DEALLOCATE (n_var_adapt)
  DEALLOCATE (n_var_interpolate)
  DEALLOCATE (n_var_index)
  ! allocated in READ_SOLUTION()
  IF ( ALLOCATED (u_variable_names) ) DEALLOCATE (u_variable_names)
  IF (ALLOCATED(xx)) DEALLOCATE (xx)
  IF (ALLOCATED(indx_DB)) DEALLOCATE (indx_DB)
  IF (ALLOCATED(u)) DEALLOCATE (u)
  IF (ASSOCIATED(scl)) DEALLOCATE (scl)
  IF (ASSOCIATED(scl_global)) DEALLOCATE(scl_global)
  IF (ALLOCATED(n_var_wlt_fmly)) DEALLOCATE(n_var_wlt_fmly)
  ! ------------------------------
  !  IF (ALLOCATED()) DEALLOCATE ()

END PROGRAM wavelet_transform_test


