! tests wavelet transform as a "stand-alone" subroutine
!
PROGRAM wavelet_transform_test
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod ! init_DB(), c_wlt_trns_mask()
  USE field        ! u
  USE io_3D        ! read_solution_dim(), read_solution(), read_input(), check_inputs()
  IMPLICIT NONE

  REAL (pr), DIMENSION (:), POINTER :: scl
  INTEGER   :: i
  LOGICAL :: new_grid
  INTEGER :: j_lev_old, j_mn_init, j_filt

  CHARACTER(LEN=*), PARAMETER :: filename = &
       '../../TestCases/SmallVortexArrayTest1/results/ccase_small_vortex_array_db_wrk.0006.res'
       !'../../TestCases/SmallVortexArrayTest1/results/ccase_small_vortex_array_db_lines.0006.res'


  CALL read_solution( scl, DO_RESTART_FALSE, TRIM(filename), DO_READ_ALL_VARS_TRUE )
  n_var = SIZE(u_variable_names(:))

  !-----------------------------------------------------------
  ! CALL read_input(...)
  maxval_n_updt = maxval(n_updt)
  maxval_n_prdct = maxval(n_prdct)
  
  !-----------------------------------------------------------
  ! CALL check_inputs(...)
  jd = 1
  IF(dim==2) THEN
     mxyz(3) = 1
     prd(3) = 1
     jd = 0 
  END IF
  !-----------------------------------------------------------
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
       nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_UPDATE_DB_FROM_U, DO_NOT_UPDATE_U_FROM_DB)
  !-------------------------------------------------------------------------------------------------
  !--  inverse wavelet transform things
  !-------------------------------------------------------------------------------------------------

  DO i=1,n_var
     WRITE(*,'(A," MAX is ",E12.5)') TRIM(u_variable_names(i)), MAXVAL(ABS(u(1:nwlt,i)))
  END DO

  
  ! ------------------------------
  ! allocated in C_WLT_TRNS_MASK()
  ! allocated in INIT_DB()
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

  
END PROGRAM wavelet_transform_test



