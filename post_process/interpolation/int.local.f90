! For a given result file and a given file with a properly formatted array
! of coordinate points (see module user_array_format in user_array.local.f90
! for the format details) it will interpolate function value to these points.
!
! by Alexei Vezolainen
! Dec 2006
PROGRAM int
  USE precision
  USE share_consts
  USE pde
  USE sizes                     ! nwlt
  USE wlt_trns_mod              ! init_DB(), c_wlt_trns_mask()
  USE wlt_trns_vars             ! indx_DB, xx
  USE field                     ! u
  USE io_3D                     ! read_solution_dim()
  USE io_3D_vars                ! DO_READ_ALL_VARS_TRUE
  USE wlt_vars                  ! dim, j_lev, j_mx
  USE code_aux                  ! read_file_type(), aux__1(), aux_0(), aux_1(), aux_2()

  USE user_array_format         ! read_input_array(), clean_input_array(),
  ! ...                           xarray(:,:), farray(:,:), which_var(:), XSIZE, VAR_SIZE
  IMPLICIT NONE
  
  REAL (pr), DIMENSION (:), POINTER :: scl               ! used in READ_SOLUTION
  INTEGER   :: begin_station_num, end_station_num, &     ! generic numbers in *.res file name
       step_station_num, station_num, &                  ! 
       i, j, iargc, &
       n_var_i, &                          ! number of integer variables
       db_j_max                            ! maximum level in the tree database
  REAL (pr) :: eps_filter                  ! treshold for the purposes of visualization
  INTEGER :: eps_num, &                    ! treshold is applied to that variable
       eps_max_level                       ! consider the wavelets up to that level
  
  
  INTEGER, PARAMETER :: MAXLEN = 256                    ! maximum length of command line argument
  CHARACTER(LEN=FILE_NUM_LEN) :: file_num_str           ! generic file number
  CHARACTER(LEN=MAXLEN) :: input_file_name, &           ! file names
       output_file_name, generic_name, tmp, &           !
       input_array_name                                 !
  CHARACTER(LEN=1) :: asci_or_binary                    ! control parameters
  LOGICAL :: VTK_OUTPUT, PLOT_3D_OUTPUT, &              !
       IS_BINARY, SINGLE_FILE, TRANSFORM_TO_REAL, &     !
       COORD_INTEGER, MAKE_TETRAHEDRA, &                !
       CGNS_OUTPUT
  INTEGER :: INTERPOLATION_MODE                      ! 0-direct, 1-preprocess uniform, 2-preprocess nonuniform
  INTEGER :: INTERPOLATION_ORDER                     ! 0-linear, 1-3rd order Hermit
  INTEGER :: itmp                                    ! temporal variable
  REAL*8,ALLOCATABLE :: xx_c(:)                      ! coordinates to pass to C subroutines
  
  
!!$  
!!$  IF( iargc() < 2 ) THEN
!!$     CALL usage
!!$  ELSE
     CALL read_file_type (.FALSE.,VTK_OUTPUT, PLOT_3D_OUTPUT, IS_BINARY, eps_filter, eps_num, &
          SINGLE_FILE, input_file_name, output_file_name, generic_name, &
          begin_station_num, end_station_num, step_station_num, &
          eps_max_level, TRANSFORM_TO_REAL, COORD_INTEGER, MAKE_TETRAHEDRA, CGNS_OUTPUT)

     INTERPOLATION_MODE = 1
     INTERPOLATION_ORDER = 0
!!$  END IF

  

  !input_file_name='../../TestCases/SmallVortexArrayTest1/results/ccase_small_vortex_array.2D.0006.res'
  input_file_name='../../TestCases/EllipticTest1/results/cx.0000.res'
  CALL read_solution( scl, DO_RESTART_FALSE, TRIM(input_file_name), DO_READ_ALL_VARS_TRUE )
  tmp = TRIM(output_file_name)
  
  n_var = SIZE(u_variable_names(:))     !
  n_var_i = 0                           ! all the variables are considered to be real
  IF (.NOT.ALLOCATED(xx_c)) &
       ALLOCATE(xx_c(0:MAXVAL(nxyz(1:dim))))
  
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

  ! initialize tree database
  CALL DB_declare_globals ( mxyz, prd*0, j_mn, db_j_max, dim, n_var, n_var_i )
  ! filter wavelet coefficients before the transform
  CALL aux__1 ( n_var, prd, eps_filter, eps_num, eps_max_level )
  ! perform inverse wavelet transform if required
  CALL aux_0
  
  WRITE (*,'("-------------------------------------------------")')
  DO i=1,n_var
     WRITE (*,'("MAXVAL(ABS(u_out(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
  END DO
  
  ! write xx arrays into the database
  itmp = 0                                  ! xx(0:MAXVAL(nxyz),1:dim)
  IF (COORD_INTEGER) itmp = 1
  DO i=1,dim
     xx_c(0:nxyz(i)) = xx(0:nxyz(i),i)
     CALL DB_amr_set_coordinates ( itmp, nxyz(i), i, xx_c )
  END DO
  

  ! read user provided array of points to interpolate into
  CALL read_input_array (XSIZE, VAR_SIZE, xarray, farray, which_var)
  
  
  ! add all significant nodes and make the data non-periodic
  CALL aux_1 ( n_var, prd, eps_max_level, db_j_max )
  ! clear the memory after READ_SOLUTION
  CALL aux_2 ( scl )

  PRINT *, ' '
  PRINT *, '--- DIRECT ----------------------------------------------'
  CALL DB_interpolate (xarray, farray, dim, XSIZE, which_var, VAR_SIZE, INTERPOLATION_MODE*0, INTERPOLATION_ORDER)
  WRITE (*,*) 'farray(:,:)='
  DO i=1,XSIZE
     WRITE (*,'(E12.5,X,100E12.5)') xarray(1,i), farray(:,i)
  END DO
  PRINT *, '--------------------------------------------------------'
  PAUSE
  
  PRINT *, ' '
  PRINT *, '--- PREPROCESS UNIFORM ----------------------------------'
  CALL DB_interpolate (xarray, farray, dim, XSIZE, which_var, VAR_SIZE, INTERPOLATION_MODE*0+1, INTERPOLATION_ORDER)
  WRITE (*,*) 'farray(:,:)='
  DO i=1,XSIZE
     WRITE (*,'(E12.5,X,100E12.5)') xarray(1,i), farray(:,i)
  END DO
  PRINT *, '--------------------------------------------------------'
  PAUSE
  
  PRINT *, ' '
  PRINT *, '--- PREPROCESS NON-UNIFORM ------------------------------'
  CALL DB_interpolate (xarray, farray, dim, XSIZE, which_var, VAR_SIZE, INTERPOLATION_MODE*0+2, INTERPOLATION_ORDER)
  WRITE (*,*) 'farray(:,:)='
  DO i=1,XSIZE
     WRITE (*,'(E12.5,X,100E12.5)') xarray(1,i), farray(:,i)
  END DO
  PRINT *, '--------------------------------------------------------'
  
  DEALLOCATE (xx_c)
  CALL clean_input_array
  
END PROGRAM int



