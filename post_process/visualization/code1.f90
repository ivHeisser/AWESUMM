! Convert *.res file into VTK, PLOT3D or CGNS format for
! processing with ParaView, VisIt, Tecplot or other software.
! by Alexei Vezolainen
! Oct 2006
PROGRAM res2vis
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod              ! init_DB(), c_wlt_trns_mask()
  USE wlt_trns_vars             ! indx_DB, xx
  USE field                     ! u
  USE io_3D                     ! read_solution_dim()
  USE io_3D_vars                ! DO_READ_ALL_VARS_TRUE
  USE wlt_vars                  ! dim, j_lev, j_mx
  USE code_aux
  IMPLICIT NONE
  
  REAL (pr), DIMENSION (:), POINTER :: scl               ! used in READ_SOLUTION
  INTEGER   :: begin_station_num, end_station_num, &     ! generic numbers in *.res file name
       step_station_num, station_num, &                  ! 
       i, iargc, &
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
       IS_BINARY, SINGLE_FILE, TRANSFORM_TO_REAL, &     !
       COORD_INTEGER, MAKE_TETRAHEDRA, &                !
       CGNS_OUTPUT
  INTEGER :: itmp                                       ! temporal variable
  REAL*8,ALLOCATABLE :: xx_c(:)                         ! array to pass to C subroutines
  
  
  
  !
  !-- Read command line arguments
  !
  IF( iargc() < 2 ) THEN
     CALL usage_res2vis
  ELSE
     CALL read_file_type_res2vis (VTK_OUTPUT, PLOT_3D_OUTPUT, IS_BINARY, eps_filter, eps_num, &
          SINGLE_FILE, input_file_name, output_file_name, generic_name, &
          begin_station_num, end_station_num, step_station_num, &
          eps_max_level, TRANSFORM_TO_REAL, COORD_INTEGER, MAKE_TETRAHEDRA, CGNS_OUTPUT)
  END IF

  !
  !-- Loop through each data file
  !
  DO station_num = begin_station_num, end_station_num, step_station_num
     PRINT *, 'Process station_num ',station_num
     
     j_mx      = 0    ! must be zero so that in read_solution if it is still zero it will be
     !                ! set to j_mx_read (from .res file) for post processing code.
     
     IF ( SINGLE_FILE ) THEN
        CALL read_solution( scl, DO_RESTART_FALSE, TRIM(input_file_name), DO_READ_ALL_VARS_TRUE )
        tmp = TRIM(output_file_name)
     ELSE
        WRITE(file_num_str,FILE_NUM_FMT) station_num
        CALL read_solution( scl, DO_RESTART_FALSE, &
             TRIM(input_file_name)// &
             generic_name(1:INDEX(generic_name//' ' , ' ')-1)//file_num_str//'.res',&
             DO_READ_ALL_VARS_TRUE )
        tmp = TRIM(output_file_name)// &
             generic_name(1:INDEX(generic_name//' ' , ' ')-1)//file_num_str
     END IF
     
     n_var = SIZE(u_variable_names(:))     !
     n_var_i = 0                           ! all the variables considered to be real
     IF (.NOT.ALLOCATED(xx_c)) &
          ALLOCATE(xx_c(0:MAXVAL(nxyz(1:dim))))

     WRITE (*,'("-------------------------------------------------")')
     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u_in (1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
     END DO


     ! filter wavelet coefficients before the transform
     ! ( operates with indx_DB and u )
     CALL aux__1 ( n_var, prd, eps_filter, eps_num, eps_max_level )

     ! perform inverse wavelet transform if required
     ! ( make all the required initializations;
     !   init_DB() will initialize it's own database according to gmake's DB parameter;
     !   c_wlt_trns_mask() will perform inverse transform;
     !   DB_finalize() will clean the initialized database )
     CALL aux_0 ( TRANSFORM_TO_REAL )

     WRITE (*,'("-------------------------------------------------")')
     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u_out(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
     END DO


     ! find maximum level of the data to visualize
     ! ( it may be different from j_mx )
     db_j_max = 1
     itmp = mxyz(1)
     DO WHILE (itmp.LT.nxyz(1))
        itmp = itmp * 2
        db_j_max = db_j_max + 1
     END DO

     ! initialize tree database for AMR building purposes
     ! ( this tree is the visualization tree,
     !   differrent from the tree for the inverse transform )
     CALL DB_declare_globals ( mxyz, prd*0, j_mn, db_j_max, dim, n_var, n_var_i )

     ! set variable names and real coordinates
     ! ( inside visualization tree )
     itmp = 0                                  ! xx(0:MAXVAL(nxyz),1:dim)
     IF (COORD_INTEGER) itmp = 1
     DO i=1,dim
        xx_c(0:nxyz(i)) = xx(0:nxyz(i),i)
        CALL DB_amr_set_coordinates ( itmp, nxyz(i), i, xx_c )
     END DO
     DO i=1,n_var
        CALL DB_amr_set_variable_name ( i, &
             TRIM(ADJUSTL(u_variable_names(i))), LEN(TRIM(ADJUSTL(u_variable_names(i)))) )
     END DO
     
     
     ! add all significant nodes and make the data non-periodic;
     ! filter high level nodes if required
     ! ( uses indx_DB and visualization tree,
     !   last argument: store function values (0) or iwlt number (1) inside visualization tree )
     CALL aux_1 ( n_var, prd, eps_max_level, db_j_max, 0 )

     ! clear the memory after READ_SOLUTION
     ! ( last argument: store function values (0) or iwlt number (1) inside visualization tree
     !   effects here as 0 - deallocate u, 1 - do not deallocate u )
     CALL aux_2 ( scl, 0 )

     ! make AMR by adding the missing nodes with zero values
     ! ( interpolation into the added nodes is required
     !   after the using of that subroutine;
     !   currently, no such interpolation is available, so
     !   the incomplete AMR cells are simply discarded )
     !CALL DB_make_amr

     IF (IS_BINARY) THEN
        asci_or_binary = 'b'
     ELSE
        asci_or_binary = 'a'
     END IF
     IF (MAKE_TETRAHEDRA) THEN
        itmp = 1
     ELSE
        itmp = 0
     END IF
     
     IF (VTK_OUTPUT) THEN
        CALL DB_write_amr_comment ( TRIM(ADJUSTL(input_file_name)), LEN(TRIM(ADJUSTL(input_file_name))) )
        CALL DB_amr_vtk_write ( TRIM(ADJUSTL(tmp)), LEN(TRIM(ADJUSTL(tmp))), asci_or_binary, itmp )
     END IF
     IF (PLOT_3D_OUTPUT) THEN
        ! no comments or variable names seems
        ! to be possible in PLOT3D files
        CALL DB_amr_plot3d_write ( TRIM(ADJUSTL(tmp)), LEN(TRIM(ADJUSTL(tmp))), asci_or_binary, itmp )
     END IF
     IF (CGNS_OUTPUT) THEN
        CALL DB_amr_cgns_write ( TRIM(ADJUSTL(tmp)), LEN(TRIM(ADJUSTL(tmp))), asci_or_binary, itmp  )
     END IF
     
     
     ! clean the memory
     IF ( .NOT. SINGLE_FILE ) &
          CALL DB_finalize
     
  END DO
  DEALLOCATE (xx_c)
  
END PROGRAM res2vis



