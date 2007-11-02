
PROGRAM wavelet_interpolation
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod            ! init_DB(), c_wlt_trns_mask()
  USE field                   ! u
  USE turbulence_statistics
  USE io_3D                   ! read_solution_dim()
  USE io_3D_vars
  USE ft_aux
  USE util_mod                ! set_weights()
  USE wlt_trns_vars           ! indx_DB
  IMPLICIT NONE

  REAL (pr), DIMENSION (:), POINTER :: scl
  REAL (pr), SAVE ::  eps_post, eps_sim
  INTEGER   :: i, llc
  CHARACTER (LEN=10)    :: epsname  
  CHARACTER (LEN=256)  :: outputfile
  INTEGER   :: begin_station_num, end_station_num, station_num
  REAL(pr)       :: the_tke,the_tdiss
  REAL(pr)       :: enrg_total, diss_total ! estimate of sum through all k != 0 (by print_spectra_a)
  REAL(pr)       :: e1d_total              ! ... for "1D spectrum" (by print_spectra_a)
  INTEGER        :: e1d_num                ! ...
  REAL(pr)       :: viscosity
  CHARACTER(LEN=FILE_NUM_LEN) :: file_num_str
  INTEGER :: wlt_fmly
  
  ! inverse wavelet transform things
  LOGICAL :: new_grid
  INTEGER :: j_lev_old, j_filt

  
  ! READ ARGUMENTS from stdin
  !----------- inputs
  PRINT *,'Base input file name:'
  READ (*,'(A64)')    file_gen
  PRINT *,'begin_station_num:'
  READ (*,*)   begin_station_num
  PRINT *,'end_station_num:'
  READ (*,*)   end_station_num
  PRINT *,'eps_post:'
  READ (*,*)   eps_post
  PRINT *,'eps_sim:'
  READ (*,*)   eps_sim
  PRINT *,'viscosity'
  READ (*,*)   viscosity
!!$
!!$  ! DEBUG
!!$  file_gen='db_wrk'
!!$  begin_station_num=5
!!$  end_station_num=6
!!$  eps_post=0.1
!!$  eps_sim=0.1
!!$  viscosity=0.1

  PRINT *, 'file_gen: ',file_gen
  PRINT *, 'eps_sim',eps_sim 
  PRINT *, 'eps_post',eps_post 

  
  ! IC_restart is assumed to be known so it is not passed as a parameter into new
  ! endien independent format read_solution_aux...
  ! It is a parameter for read_solution for backward compatibility only.
  IC_restart = .FALSE.
  
  
  !
  !-- Loop through each data file 
  !
  DO station_num = begin_station_num, end_station_num
     PRINT *, 'Process station_num ',station_num
     !-----------------------------------------------------------
     WRITE(file_num_str,FILE_NUM_FMT) station_num
     CALL read_solution( scl, IC_restart, &
          'results/c'//file_gen(1:INDEX(file_gen//' ' , ' ')-1)//'.'//file_num_str//'.res',&
	  DO_READ_ALL_VARS_TRUE )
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
     wlt_fmly = 1 !temporarily fix, need to be read form the input variables
     !-----------------------------------------------------------

     PRINT *,' MAXVAL(ABS(u(1:nwlt,1))) = ', MAXVAL(ABS(u(1:nwlt,1)))
     PRINT *,' MAXVAL(ABS(u(1:nwlt,2))) = ', MAXVAL(ABS(u(1:nwlt,2)))
     PRINT *,' MAXVAL(ABS(u(1:nwlt,3))) = ', MAXVAL(ABS(u(1:nwlt,3)))


     ! initialize fft's and internal i_p array
     CALL init_fft

     !
     !-- Set output file name. If the results were wavelet filtered above (eps_post > eps_sim(ulation) )
     ! this filter eps_post is added to the file name.
     !
     IF( eps_post == 0.0 ) THEN
        outputfile = 'results/'//TRIM(file_gen)//'.'
     ELSE
        WRITE (epsname, '(f10.6)') eps_post
        ! WRITE leaves initial blanks if the non-decimal part is not big
        !enough. So we first use INDEX to find where the real number begins
        llc = INDEX(epsname,' ',BACK=.TRUE.)+1; 
        outputfile = 'results/'//TRIM(file_gen)//'filt.eps'//epsname(llc:LEN(epsname))//'_st.'
     END IF
     
     ! print spectra and dissipation into a file
     CALL print_spectra_a( TRIM(outputfile)//file_num_str//'.spectra' , the_tke, the_tdiss, &
          enrg_total, diss_total, e1d_total, e1d_num )
     
     !write log file
     OPEN(1,FILE=outputfile(1:INDEX(outputfile,' ')-1)//'post.turbstats',&
          STATUS='UNKNOWN',POSITION='APPEND')
     WRITE(1,'("% time tke total_diss u_scaled_eps v_scaled_eps w_scaled_eps")')
     WRITE(1,'( 6(E12.5,1X) )') t, the_tke, the_tdiss ,scl(1)*eps_post,scl(2)*eps_post,scl(3)*eps_post
     CLOSE(1)
     WRITE(*,'("% time tke total_diss u_scaled_eps v_scaled_eps w_scaled_eps")')
     WRITE(*,'( 6(E12.5,1X) )') t, the_tke, the_tdiss ,scl(1)*eps_post,scl(2)*eps_post,scl(3)*eps_post

     !-------------------------------------------------------------------------------------------------
     !--  inverse wavelet transform things
     !-------------------------------------------------------------------------------------------------     
     CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
          j_lev_old, j_lev, j_mn, j_mx , MAXVAL(nxyz) , nxyz, .TRUE. )
     
     CALL set_weights()

     CALL c_wlt_trns_mask (u, u, n_var, n_var_interpolate(:,0), n_var_adapt(:,0), .TRUE., .FALSE.,&
          nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_UPDATE_DB_FROM_U, DO_UPDATE_U_FROM_DB)
     !-------------------------------------------------------------------------------------------------
     !--  inverse wavelet transform things
     !-------------------------------------------------------------------------------------------------
     
     PRINT *,' MAXVAL(ABS(u_out(1:nwlt,1))) = ', MAXVAL(ABS(u(1:nwlt,1)))
     PRINT *,' MAXVAL(ABS(u_out(1:nwlt,2))) = ', MAXVAL(ABS(u(1:nwlt,2)))
     PRINT *,' MAXVAL(ABS(u_out(1:nwlt,3))) = ', MAXVAL(ABS(u(1:nwlt,3)))

     !calculate turbulent stats
     CALL trb_stats( viscosity, scl, eps_post, eps_sim, &
          outputfile(1:INDEX(outputfile,' ')-1)//'turbstats', .TRUE., &
          enrg_total, diss_total, e1d_total, e1d_num )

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
     
  END DO !loop through stations
END PROGRAM wavelet_interpolation



