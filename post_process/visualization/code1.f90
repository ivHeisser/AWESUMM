! Convert *.res file into VTK or PLOT3D format for
! processing with ParaView, VisIt or other software
! by Alexei Vezolainen
! Oct 2006
PROGRAM res2vis
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod ! init_DB(), c_wlt_trns_mask()
  USE field        ! u
  USE io_3D        ! read_solution_dim()
  USE io_3D_vars
  USE wlt_vars     ! dim, j_lev, j_mx
  USE code_aux
  IMPLICIT NONE
  
  REAL (pr), DIMENSION (:), POINTER :: scl               ! used in READ_SOLUTION
  INTEGER   :: begin_station_num, end_station_num, &     ! generic numbers in *.res file name
       step_station_num, station_num, &                  ! 
       i, iargc, &
       ierror, &                           ! status variable
       n_var_i, &                          ! number of integer variables
       db_j_max                            ! maximum level in the tree database
  REAL (pr) :: eps_filter                  ! treshold for the purposes of visualization
  INTEGER :: eps_num, &                    ! treshold is applied to that variable
       eps_max_level                       ! consider the wavelets up to that level
  
  
  INTEGER, PARAMETER :: MAXLEN = 256                    ! maximum length of command line argument
  CHARACTER(LEN=FILE_NUM_LEN) :: file_num_str           ! generic file number
  CHARACTER(LEN=MAXLEN) :: input_file_name, &           ! file names
       output_file_name, generic_name, tmp              !
  CHARACTER(LEN=1) :: asci_or_binary                    ! control parameters
  LOGICAL :: VTK_OUTPUT, PLOT_3D_OUTPUT, &              !
       IS_BINARY, SINGLE_FILE, TRANSFORM_TO_REAL        !
  INTEGER :: itmp                                       ! temporal variable
       


  
  IF( iargc() < 2 ) THEN
     CALL usage
  ELSE
     CALL read_file_type (VTK_OUTPUT, PLOT_3D_OUTPUT, IS_BINARY, eps_filter, eps_num, &
          SINGLE_FILE, input_file_name, output_file_name, generic_name, &
          begin_station_num, end_station_num, step_station_num, &
          eps_max_level, TRANSFORM_TO_REAL)
  END IF

  !
  !-- Loop through each data file
  !
  DO station_num = begin_station_num, end_station_num, step_station_num
     PRINT *, 'Process station_num ',station_num

     IF ( SINGLE_FILE ) THEN
        CALL read_solution( scl, DO_RESTART_FALSE, TRIM(input_file_name), DO_READ_ALL_VARS_TRUE )
        tmp = TRIM(output_file_name)
     ELSE
        WRITE(file_num_str,FILE_NUM_FMT) station_num
        CALL read_solution( scl, DO_RESTART_FALSE, &
             TRIM(input_file_name)// &
             generic_name(1:INDEX(generic_name//' ' , ' ')-1)//'.'//file_num_str//'.res',&
             DO_READ_ALL_VARS_TRUE )
        tmp = TRIM(output_file_name)// &
             generic_name(1:INDEX(generic_name//' ' , ' ')-1)//'.'//file_num_str//'.vis'
     END IF
     
     n_var = SIZE(u_variable_names(:))     !
     n_var_i = 0                           ! all the variables considered to be real

     WRITE (*,'("-------------------------------------------------")')
     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u_in (1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
     END DO
     
     db_j_max = 1
     itmp = mxyz(1)
     DO WHILE (itmp.LT.nxyz(1))
        itmp = itmp * 2
        db_j_max = db_j_max + 1
     END DO

!!$     db_j_max = j_mx                  ! default - no filtering by maximum level
!!$     IF ( eps_max_level.GT.0 ) &
!!$          db_j_max = eps_max_level
!!$     IF ( db_j_max.LT.j_mn ) THEN
!!$        WRITE (*,'("Requested filtering level is ", I5)') eps_max_level
!!$        WRITE (*,'("although the minimum data level is ",I5)') j_mn
!!$        WRITE (*,'("Terminating ...")')
!!$        STOP 1
!!$     END IF
!!$     PRINT *, 'nxyz=',nxyz
!!$     PRINT *, 'mxyz=',mxyz
!!$     PRINT *, 'j_mn=',j_mn,', j_mx=',j_mx
!!$     PRINT *, 'tree j_max', db_j_max


     ! initialize tree database
     CALL DB_declare_globals ( mxyz, prd*0, j_mn, db_j_max, dim, n_var, n_var_i, ierror )
     ! filter wavelet coefficients before the transform
     CALL aux__1 ( n_var, prd, eps_filter, eps_num, eps_max_level )
     ! perform inverse wavelet transform if required
     CALL aux_0 ( TRANSFORM_TO_REAL )

     WRITE (*,'("-------------------------------------------------")')
     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u_out(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
     END DO
     

     ! add all significant nodes and make the data non-periodic
     CALL aux_1 ( n_var, prd, eps_max_level, db_j_max )
     ! clear the memory after READ_SOLUTION
     CALL aux_2 ( scl )
     ! make AMR by adding the missing nodes (with zero values)
     !CALL DB_make_amr

     IF (IS_BINARY) THEN
        asci_or_binary = 'b'
     ELSE
        asci_or_binary = 'a'
     END IF
     

     IF (VTK_OUTPUT) THEN
        CALL DB_write_amr_comment ( TRIM(input_file_name), LEN(TRIM(input_file_name)) )
        CALL DB_amr_vtk_write ( TRIM(tmp), LEN(TRIM(tmp)), asci_or_binary )
     END IF

     IF (PLOT_3D_OUTPUT) THEN
        ! no comment is possible in PLOT3D files
        CALL DB_amr_plot3d_write ( TRIM(tmp), LEN(TRIM(tmp)), asci_or_binary )
     END IF
     

     ! clean the memory
     IF ( .NOT. SINGLE_FILE ) &
          CALL DB_finalize
     
  END DO
  
END PROGRAM res2vis



