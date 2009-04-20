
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
  USE wlt_trns_util_mod  ! imp6
  USE input_file_reader
  USE spectrum_parameters
  IMPLICIT NONE

  REAL (pr), DIMENSION (:), POINTER :: scl
  REAL (pr), SAVE ::  eps_post, eps_sim
  INTEGER   :: i, llc
  CHARACTER (LEN=10)    :: epsname  
  CHARACTER (LEN=256)  :: outputfile
  INTEGER   :: begin_station_num, end_station_num, station_num, NUMBER_OF_BINS_READ
  REAL(pr)       :: the_tke,the_tdiss
  REAL(pr)       :: enrg_total, diss_total ! estimate of sum through all k != 0 (by print_spectra_a)
  REAL(pr)       :: e1d_total              ! ... for "1D spectrum" (by print_spectra_a)
  INTEGER        :: e1d_num                ! ...
  REAL(pr)       :: viscosity
  CHARACTER(LEN=FILE_NUM_LEN) :: file_num_str
  
  ! inverse wavelet transform things
  LOGICAL :: new_grid
  INTEGER :: j_lev_old, j_filt
  INTEGER :: trnsf_type
  INTEGER :: nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low 
  INTEGER :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high
  INTEGER :: i_h_inp, i_l_inp

  
    ! READ ARGUMENTS from stdin
     !----------- inputs
     CALL read_command_line_input

     CALL start_reader(TRIM(file_name))      ! initialize general file reader

     CALL input_string ('file_name',file_gen,'stop', &
          '  base file name')

     CALL input_integer ('begin_station_num',begin_station_num,'stop', &
          '  begin_station_num')

     CALL input_integer ('end_station_num',end_station_num,'stop', &
          '  end_station_num')

     CALL input_real ('eps_post',eps_post,'stop', &
          '  post-processing threshold value')

     CALL input_real ('eps_sim',eps_sim,'stop', &
          '  simulation threshold value')

     CALL input_real ('viscosity',viscosity,'stop', &
          '  viscosity')  

     MIN_POINTS_PER_BIN = 100
     CALL input_integer ('MIN_POINTS_PER_BIN',MIN_POINTS_PER_BIN,'default', &
          '  minimum # of points in wavenumber space per shell')

     MAX_POINTS_PER_BIN = 50000
     CALL input_integer ('MAX_POINTS_PER_BIN',MAX_POINTS_PER_BIN,'default', &
          '  maximum # of points in wavenumber space per shell')

     PERCENT_OF_POINTS_PER_BIN_TO_USE = 1.0_pr
     CALL input_real ('PERCENT_OF_POINTS_PER_BIN',PERCENT_OF_POINTS_PER_BIN_TO_USE,'default', &
          '  percentage of points in a shell if between MIN and MAX_POINTS_PER_BIN')
     
     NUMBER_OF_BINS_READ = 2**12
     CALL input_integer ('NUMBER_OF_BINS',NUMBER_OF_BINS_READ,'default', &
          '  # of shells in wavenumber space')
 
     CALL stop_reader           ! clean reader's memory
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
     IC_filename = TRIM( 'results/c'//file_gen(1:INDEX(file_gen//' ' , ' ')-1)//'.'//file_num_str//'.res' )
     CALL read_solution( scl, IC_filename, &
          DO_READ_ALL_VARS_TRUE, EXACT=.TRUE., IGNOREINIT = .TRUE. )
     n_var = SIZE(u_variable_names(:))


!*********************** READ # of point per bin *****************************
     NUMBER_OF_BINS = MIN(NUMBER_OF_BINS_READ,MINVAL(nxyz)/2)
 !****************************************************************************

     !----------------------------------------------------------------!
     ! |------------------------------------------------------------| !
     ! | NOTE: All this initialization is required for stand-alone  | !
     ! |       wavelet transform and is the same as in res2vis.     | !
     ! |       It could be nice to create a separate subroutine     | !
     ! |       for that initialization sometimes.                   | !
     ! |------------------------------------------------------------| !
     !----------------------------------------------------------------!

     !-----------------------------------------------------------
     ! CALL read_input(...)
    
    IC_adapt_grid = .FALSE. 

     maxval_n_updt = maxval(n_updt)
     maxval_n_prdct = maxval(n_prdct)
     n_diff = maxval(n_prdct)
     DO i=1,dim
        xyzlimits(1,i) = xx(0,i)
        xyzlimits(2,i) = xx(nxyz(i),i)
        xyzzone(1,i) =-1.0E+15_pr ! to ensure tha tall points are in the zone
        xyzzone(2,i) = 1.0E+15_pr ! to ensure tha tall points are in the zone
     END DO

     Scale_Meth = 3
     Weights_Meth = 1
     j_tree_root = j_mn                  ! db_tree related variable (normally set in read_input)
     j_mn_init = j_mn                    ! to make sure j_mn will not change in init_DB
     j_mn_evol = j_mn
     j_lev_init = j_lev
     j_IC = j_mx
     j_filt = j_mx + 20         

     BNDzone = .FALSE.
     !-----------------------------------------------------------
     !CALL read_input_finalize()
     i_h_inp = 123456
     i_l_inp = 111111

    !**************** Predefeine maximum assymetry allowed ***********************************
     !READ in io_3d.f90
!!$    DO trnsf_type = 0, n_trnsf_type !0 - regular, 1 - inernal
!!$       n_assym_prdct(:,trnsf_type)     = MAX(0*n_prdct,n_prdct)!0 !  N_assym_prdct for regualr wavelet transform       %
!!$       n_assym_prdct_bnd(:,trnsf_type) = MAX(0*n_prdct,n_prdct)!1 !  N_assym_prdct_bnd for regualr wavelet transform   % 
!!$       n_assym_updt(:,trnsf_type)      = 0!MAX(0*n_updt, n_updt)!0 !  N_assym_updt for regualr wavelet transform        %
!!$       n_assym_updt_bnd(:,trnsf_type)  = 0!MAX(0*n_updt, n_updt)!1 !  N_assym_updt_bnd for regualr wavelet transform    %
!!$    END DO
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
     
     !-----------------------------------------------------------!
     ! |-------------------------------------------------------| !
     ! | END OF WAVELET TRANSFORM VARIABLES INITIALIZATION     | !
     ! |-------------------------------------------------------| !
     !-----------------------------------------------------------!

     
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
     !--  inverse the database
     !-------------------------------------------------------------------------------------------------     

     CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
          j_lev_old, j_lev, j_mn, j_mx , MAXVAL(nxyz) , nxyz, .TRUE. )
     
     CALL set_weights()

     ! this is conditioned by non-updated init_DB subroutine for db_lines,
     ! as soon as it is updated, inverse transform to be removed for all the databases
     IF (TYPE_DB.EQ.DB_TYPE_LINES) &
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
     IF (ALLOCATED (u_variable_names) ) DEALLOCATE (u_variable_names)
     IF (ALLOCATED(xx)) DEALLOCATE (xx)
     IF (ALLOCATED(indx_DB)) DEALLOCATE (indx_DB)
     IF (ALLOCATED(u)) DEALLOCATE (u)
     IF (ASSOCIATED(scl)) DEALLOCATE (scl)
     IF (ASSOCIATED(scl_global)) DEALLOCATE(scl_global)
     IF (ALLOCATED(n_var_wlt_fmly)) DEALLOCATE(n_var_wlt_fmly)

     CALL DB_finalize
     
  END DO !loop through stations
END PROGRAM wavelet_interpolation



