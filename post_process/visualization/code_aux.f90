! res2vis related subroutines in FORTRAN
! by Alexei Vezolainen
! Oct 2006
MODULE code_aux
  USE precision
  IMPLICIT NONE
  
  PUBLIC :: aux__1, &                         ! some strange initializations for wavelet transform
       aux_0, &                               ! perform inverse wavelet transform
       aux_1, &                               ! add all significant nodes and make the data non-periodic
       aux_2, &                               ! clear the memory after READ_SOLUTION
       usage, &                               ! print usage message
       read_file_type                         ! read command line parameters
  
  PRIVATE :: expand                                                ! add periodic node as a non-periodic
  
  INTEGER, PRIVATE, PARAMETER :: MAXLEN = 256                      ! maximum length of command line argument
  INTEGER, PRIVATE, PARAMETER :: id_sig = 1                        ! ID of significant node
  CHARACTER(LEN=*), PRIVATE, PARAMETER :: EPS_FMT = '(E15.10)'     ! format for the treshold conversion
  CHARACTER(LEN=*), PRIVATE, PARAMETER :: NUM_FMT = '(I5)'         ! format for the variable number conversion
  
  INTEGER, PRIVATE :: j_lev_old, j_mn_init, eps_adapt_steps, j_filt
  INTEGER, PRIVATE, DIMENSION(-1:1) :: ij_adj, adj_type
  LOGICAL, PRIVATE :: new_grid
  REAL(pr), PRIVATE ::  scl_fltwt, eps_run, eps_init, tend, cflmax, cflmin, dtwrite

CONTAINS
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! prepare and perform inverse transform if required
  SUBROUTINE aux__1 ( TRANSFORM_TO_REAL)
    USE io_3D                                ! read_input()
    LOGICAL, INTENT(IN) :: TRANSFORM_TO_REAL
    IF (.NOT.TRANSFORM_TO_REAL) RETURN
    j_lev_old = 0
    j_mn_init = 0
    file_name='1.inp'
    scl_fltwt = 0.0_pr
    eps_run = 0.0_pr
    CALL read_input(eps_init,eps_run,eps_adapt_steps, &
         scl_fltwt, &
         tend,cflmax,cflmin,dtwrite,  &
         j_mn, j_mx,j_mn_init, &
         j_filt,ij_adj, adj_type  )
    
    CALL check_inputs(scl_fltwt, eps_run,j_mn, j_mx,j_mn_init )
    
  END SUBROUTINE aux__1
  SUBROUTINE aux_0 ( TRANSFORM_TO_REAL)
    USE wlt_vars                             ! dim, j_lev, j_mx, etc
    USE sizes                                ! nwlt
    USE field                                ! u
    USE pde                                  ! n_var_interpolate
    USE util_mod                             ! set_weights()
    LOGICAL, INTENT(IN) :: TRANSFORM_TO_REAL
    IF (.NOT.TRANSFORM_TO_REAL) RETURN
    
    
    n_integrated = 3
    n_var_additional = 0 
    n_var = 3
    CALL alloc_variable_mappings
    CALL map_veloc_timesteps
    !-------------------------------------------------------------------------------------------------
    !--  inverse wavelet transform things
    !-------------------------------------------------------------------------------------------------     
    CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
         j_lev_old, j_lev, j_mn_init, j_mn, j_mx , MAXVAL(nxyz) , nxyz, .TRUE. )
    
    CALL set_weights()
    
    n_var_interpolate(1:dim,0) = .TRUE.
    n_var_adapt(1:dim,0) = .TRUE.
    CALL c_wlt_trns_mask (u, u, n_var, n_var_interpolate(:,0), n_var_adapt(:,0), .TRUE., .FALSE.,&
         nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_UPDATE_DB_FROM_U, DO_NOT_UPDATE_U_FROM_DB)
    !-------------------------------------------------------------------------------------------------
    !--  inverse wavelet transform things
    !-------------------------------------------------------------------------------------------------
    
  END SUBROUTINE aux_0
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! add all significant nodes and make the data non-periodic
  ! assumes that indx_DB has been initialized (through read_solution)
  SUBROUTINE aux_1 (n_var, prd_old, eps_filter, eps_num, eps_max_level)
    USE wlt_vars                  ! dim, j_lev, j_mx
    USE sizes                     ! nwlt
    USE field                     ! u
    USE wlt_trns_vars             ! indx_DB

    INTEGER, INTENT(IN) :: n_var, &                                   ! number of variables
         prd_old(1:dim)                                               ! *.res file periodicity
    REAL(pr), INTENT (IN) :: eps_filter                               ! treshold value
    INTEGER, INTENT(IN) :: eps_num, &                                 !  for that variable
         eps_max_level                                                ! filter all above that level
    INTEGER :: j, wlt_type, face_type, j_df, kk, ii, iwlt, &
         i_p(0:dim), i, xyz(1:dim), ierror, num, center_ft, &
         xyz_e(1:dim), j_max_to_consider
    REAL*8 :: f_in(1:n_var)                                           ! single node function values
    INTEGER*4 :: c_ptr                                                ! C style node pointer

    IF (eps_num.GT.n_var) THEN
       WRITE (*,'("Requested treshold for the variable ",I5)') eps_num
       WRITE (*,'("although the total number of variables is ",I5)') n_var
       WRITE (*,'("Terminating ...")')
       STOP
    END IF

    ! initialize i_p array for 1d into 3d coordinate transform
    i_p(0) = 1
    DO i=1,dim
       i_p(i) = i_p(i-1)*(1+nxyz(i))
    END DO
    
    PRINT *, mxyz(1:dim), prd_old(1:dim), nxyz(1:dim), n_var

    ! find maximum level to consider
    j_max_to_consider = j_lev
    IF (eps_max_level.GT.0) &
         j_max_to_consider = MIN( j_lev, eps_max_level )

    ! add all the significant nodes
    num = 0
    DO j = 1, j_max_to_consider
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO kk = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%ixyz           ! 1D coordinate
                   iwlt = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%i            ! wavelet number
                   xyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))          ! 3D coordinate \in [0..N-1]
                   
                   IF ( ABS(u(iwlt,eps_num)).GE.eps_filter ) THEN    ! ---- additional filtering ----
                      
                      f_in(1:n_var) = u(iwlt,1:n_var)
                      CALL DB_add_node ( xyz, j_mx, ierror, c_ptr, id_sig, .TRUE. )
                      CALL DB_set_function_by_pointer ( c_ptr, 1, n_var, f_in, ierror )
                      num = num + 1
                      
                      IF ( ANY(xyz(1:dim).EQ.0) ) THEN ! some non-periodic nodes might need to be added
                         xyz_e(1:dim) = xyz(1:dim)
                         CALL expand ( iwlt, n_var, xyz_e, prd_old )
                      END IF
                   END IF                                            ! ---- additional filtering ----

                END DO
             END DO
          END DO
       END DO
    END DO
    WRITE (*,'("nwlt=",I7,", ",I7," nodes afer filtering")') nwlt, num

  END SUBROUTINE aux_1

  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! clean the memory except for U_VARIABLE_NAMES
  ! (it could be nice to have such a subroutine inside IO_3D module)
  SUBROUTINE aux_2 (scl)
    USE pde                       ! u_variable_names, scl_global, n_var_wlt_fmly
    USE field                     ! u
    USE wlt_trns_vars             ! indx_DB, xx
    REAL (pr) ,  DIMENSION (:), POINTER :: scl
    
    IF ( ALLOCATED(u_variable_names) ) DEALLOCATE(u_variable_names)
    IF ( ASSOCIATED(scl) ) DEALLOCATE(scl)
    IF ( ASSOCIATED(scl_global) ) DEALLOCATE(scl_global)
    IF ( ALLOCATED(n_var_wlt_fmly) ) DEALLOCATE(n_var_wlt_fmly)
    IF ( ALLOCATED(xx) ) DEALLOCATE(xx)
    IF ( ALLOCATED(indx_DB) ) DEALLOCATE(indx_DB)
    IF ( ALLOCATED(u) ) DEALLOCATE(u)
  END SUBROUTINE aux_2

  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! print usage message
  SUBROUTINE usage
    WRITE (*,'("Usage: res2vis [OPTIONS] [IN_FILE] [OUT_FILE]")')
    WRITE (*,'("       res2vis [OPTIONS] [IN_DIR] [IN_FILE] [OUT_DIR] [STATION_BEGIN] [STATION_END] [STEP]")')
    WRITE (*,'("Data options:")')
    WRITE (*,'("  -t                     apply inverse wavelet transform to show the read data values")')
    WRITE (*,'("                         (wavelet coefficients are displayed by default)")')
    WRITE (*,'("Output file formats:")')
    WRITE (*,'("  -v                     VTK file")')
    WRITE (*,'("  -p                     plot3D files")')
    WRITE (*,'("  -a                     the output file is ASCI (binary by default)")')
    WRITE (*,'("Additional filtering:")')
    WRITE (*,'("  -e  treshold_value  number_of_variable_for_treshold")')
    WRITE (*,'("  -l  maximum_level_to_use")')
    WRITE (*,'("Files:")')
    WRITE (*,'("  input_result_file  output_filename")')
    WRITE (*,'("  input_directory  generic_input_filename  output_directory  first_station  last_station  step")')
    WRITE (*,'("Example:")')
    WRITE (*,'("  res2vis -vpa -e 0.15 4 ../res/input.0001.res  out")')
    WRITE (*,'("    produce both VTK and plot3D ASCI files (out.vtk, out.q, out.xyz)")')
    WRITE (*,'("    and the data will be filtered by applying the treshold 0.15 ")')
    WRITE (*,'("    to the variable number 4 of the result file,")')
    WRITE (*,'("  res2vis -v res/ in vis/ 0 6 3")')
    WRITE (*,'("    writes VTK files (in.0000.vis.vtk, in.0003.vis.vtk, in.0006.vis.vtk)")')
    WRITE (*,'("    into the directory ./vis/ for each of the input file from the directory ./res/")')
    WRITE (*,'("    (in.0000.res, in.0003.res, in.0006.res) ")')
    STOP
  END SUBROUTINE usage
  
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! read command line parameters
  SUBROUTINE read_file_type (VTK_OUTPUT, PLOT_3D_OUTPUT, IS_BINARY, eps_filter, eps_num, &
       SINGLE_FILE, input_file_name, output_file_name, generic_name, &
       begin_station_num, end_station_num, step_station_num, &
       eps_max_level, TRANSFORM_TO_REAL)
    USE precision
    LOGICAL, INTENT (INOUT) :: VTK_OUTPUT, PLOT_3D_OUTPUT, IS_BINARY, SINGLE_FILE, &
         TRANSFORM_TO_REAL
    REAL(pr), INTENT (INOUT) :: eps_filter
    INTEGER, INTENT(INOUT) :: eps_num, begin_station_num, end_station_num, step_station_num, &
         eps_max_level
    CHARACTER(LEN=MAXLEN), INTENT(INOUT) :: input_file_name, output_file_name, generic_name
    INTEGER, PARAMETER :: MAX_NAMES = 6
    CHARACTER (LEN=MAXLEN) :: tmp, name(1:MAX_NAMES)
    INTEGER :: i,j,name_counter
    
    ! default values -------
    begin_station_num = 1             ! enter the loop once
    end_station_num = 1               !
    step_station_num = 1              !
    generic_name = 'NONE'             ! not used
    eps_filter = 0.0                  ! no additional filtering, so the
    eps_num = 1                       !  variable number is not important
    IS_BINARY = .TRUE.                ! binary output
    SINGLE_FILE = .TRUE.              ! single input file
    eps_max_level = 0                 ! indicator of no filtering by maximum level
    TRANSFORM_TO_REAL = .FALSE.       ! show wavelet coefficients only
    ! default values -------

    i = 1
    name_counter = 0
    DO WHILE ( i.LE.iargc() )
       CALL getarg( i, tmp )
       IF ( tmp(1:1).EQ.'-' ) THEN ! ---- parameter
          DO j=2,LEN(TRIM(tmp))
             IF ( tmp(j:j).EQ.'v' ) VTK_OUTPUT = .TRUE.
             IF ( tmp(j:j).EQ.'p' ) PLOT_3D_OUTPUT = .TRUE.
             IF ( tmp(j:j).EQ.'a' ) IS_BINARY = .FALSE.
             IF ( tmp(j:j).EQ.'t' ) TRANSFORM_TO_REAL = .TRUE.
             IF ( tmp(j:j).EQ.'e' ) THEN
                i = i + 1
                CALL getarg( i, tmp )
                READ( UNIT=tmp, FMT=EPS_FMT, ERR=1 ) eps_filter
                i = i + 1
                CALL getarg( i, tmp )
                READ( UNIT=tmp, FMT=NUM_FMT, ERR=2 ) eps_num
             END IF
             IF ( tmp(j:j).EQ.'l' ) THEN
                i = i + 1
                CALL getarg( i, tmp )
                READ( UNIT=tmp, FMT=NUM_FMT, ERR=4 ) eps_max_level
             END IF
          END DO
       ELSE ! ---- file name
          name_counter = name_counter + 1
          IF (name_counter.GT.MAX_NAMES) THEN
             WRITE (*,'("Error: too many arguments")')
             WRITE (*,'(" ")')
             CALL usage
          END IF
          CALL getarg( i, name(name_counter))
       END IF
       i = i + 1
    END DO
    IF (name_counter.EQ.2) THEN
       SINGLE_FILE = .TRUE.
       input_file_name = TRIM(name(1))
       output_file_name = TRIM(name(2))
    ELSE IF ((name_counter.EQ.5).OR.(name_counter.EQ.6)) THEN
       SINGLE_FILE = .FALSE.
       input_file_name = TRIM(name(1))
       generic_name = TRIM(name(2))
       output_file_name = TRIM(name(3))
       READ( UNIT=name(4), FMT=NUM_FMT, ERR=3 ) begin_station_num
       READ( UNIT=name(5), FMT=NUM_FMT, ERR=3 ) end_station_num
       IF (name_counter.EQ.6) &
            READ( UNIT=name(6), FMT=NUM_FMT, ERR=3 ) step_station_num
    ELSE
       WRITE (*,'("Error: strange number of arguments")')
       WRITE (*,'(" ")')
       CALL usage
    END IF

    RETURN
1   WRITE (*,'("Error: strange treshold value")')
    WRITE (*,'("")')
    CALL usage
2   WRITE (*,'("Error: strange treshold variable number")')
    WRITE (*,'("")')
    CALL usage
3   WRITE (*,'("Error: strange station numbers")')
    WRITE (*,'("")')
    CALL usage
4   WRITE (*,'("Error: strange maximum level to use")')
    WRITE (*,'("")')
    CALL usage
  END SUBROUTINE read_file_type
  
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PRIVATE
  ! add some non-periodic nodes
  RECURSIVE SUBROUTINE expand ( iwlt, n_var, xyz, prd_old )
    USE wlt_vars                                             ! dim, j_mx
    USE field                                                ! u
    INTEGER, INTENT(IN) :: iwlt, n_var, &
         xyz(1:dim), prd_old(1:dim)
    REAL*8 :: f_in(1:n_var)
    INTEGER*4 :: c_ptr
    INTEGER :: ierror, i, xyz_e(1:dim)
    
    DO i=1,dim
       IF ( (xyz(i).EQ.0).AND.(prd_old(i).EQ.1) ) THEN
          xyz_e(1:dim) = xyz(1:dim)
          xyz_e(i) = nxyz(i)

          f_in(1:n_var) = u(iwlt,1:n_var)
          CALL DB_add_node ( xyz_e, j_mx, ierror, c_ptr, id_sig, .TRUE. )
          CALL DB_set_function_by_pointer ( c_ptr, 1, n_var, f_in, ierror )

          IF ( ANY(xyz_e(1:dim).EQ.0) ) &
               CALL expand ( iwlt, n_var, xyz_e, prd_old )
       END IF
    END DO
  END SUBROUTINE expand

END MODULE code_aux
