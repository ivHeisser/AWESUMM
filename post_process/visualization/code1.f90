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
  USE io_3D                     ! read solution dim()
  USE io_3D_vars                ! DO_READ_ALL_VARS_TRUE
  USE wlt_vars                  ! dim, j_lev, j_mx
  USE code_aux
  USE debug_vars                ! debug_level
  USE parallel                  ! MPI related subroutines

#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
    USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif

  IMPLICIT NONE
  
  REAL (pr), DIMENSION (:), POINTER :: scl               ! used in READ SOLUTION
  INTEGER   :: begin_station_num, end_station_num, &     ! generic numbers in *.res file name
       step_station_num, station_num, &                  ! 
       i, iargc, &
       n_var_i, &                          ! number of integer variables
       db_j_max                            ! maximum level in the tree database
  REAL (pr) :: eps_filter                  ! treshold for the purposes of visualization
  INTEGER :: eps_num, &                    ! treshold is applied to that variable
       eps_max_level                       ! consider the wavelets up to that level
  
  
  INTEGER, PARAMETER :: MAXLEN = 512                    ! maximum length of command line argument
  CHARACTER(LEN=FILE_NUM_LEN) :: file_num_str           ! generic file number
  CHARACTER(LEN=MAXLEN) :: input_file_name, &           ! file names
       output_file_name, tmp, &                         !
       par_name                                         !
  CHARACTER(LEN=1) :: asci_or_binary                    ! control parameters
  LOGICAL :: VTK_OUTPUT, PLOT_3D_OUTPUT, &              !
       IS_BINARY, SINGLE_FILE, TRANSFORM_TO_REAL, &     !
       COORD_INTEGER, MAKE_TETRAHEDRA, &                !
       CGNS_OUTPUT, &
       SAVE_TREE, &                                     ! whether to keep initialization tree or not
       EXPAND_DATA, &                                   ! whether to expand data to non-periodic grid
       ADD_LEVEL, &                                     ! add level as another integer
       ADD_DOMAIN, &                                    ! add domain as another integer
       debug, &
       do_append                                        ! read all relevant .res files and append the data
  
  INTEGER :: itmp, &                                    ! temporal variable
       i_level, i_domain                                ! integer position of level/domain
  REAL*8,ALLOCATABLE :: xx_c(:)                         ! array to pass to C subroutines
  INTEGER :: verb_read                                  ! verbouse .res file reading
  
  CHARACTER (LEN=u_variable_name_len) , DIMENSION(:), ALLOCATABLE :: u_variable_names_tmp
  
  debug_level =  0     !31
  verb_read = 0        ! do not use verbouse reading
  debug = .NOT..FALSE.

  
  CALL parallel_init
  
  ! --- WARNING ---
  ! Each processor assumed to have an access to the command line arguments
  ! --- WARNING ---

  ! Read command line arguments
  IF( iargc() < 2 ) THEN
     CALL usage_res2vis
  ELSE
     CALL read_file_type_res2vis (VTK_OUTPUT, PLOT_3D_OUTPUT, IS_BINARY, eps_filter, eps_num, &
          SINGLE_FILE, input_file_name, output_file_name, par_name, &
          begin_station_num, end_station_num, step_station_num, &
          eps_max_level, TRANSFORM_TO_REAL, COORD_INTEGER, MAKE_TETRAHEDRA, CGNS_OUTPUT, ADD_LEVEL, &
          ADD_DOMAIN, do_append)
  END IF



  ! Loop through each data file
  DO station_num = begin_station_num, end_station_num, step_station_num
     IF (par_rank.EQ.0.AND.begin_station_num.NE.end_station_num) &
          PRINT *, 'Process station_num ',station_num
     
     
     IF ( SINGLE_FILE ) THEN
        IC_filename = TRIM(input_file_name)
        tmp = TRIM( TRIM(output_file_name)//TRIM(par_rank_str) )
     ELSE
        WRITE(file_num_str,FILE_NUM_FMT) station_num
        IC_filename = TRIM( TRIM(input_file_name)//file_num_str//TRIM(par_name)//'.res' )
        tmp = TRIM( TRIM(input_file_name)//file_num_str//TRIM(par_rank_str) )
     END IF
     
!!$     PRINT *, 'stations=',begin_station_num, end_station_num, step_station_num
!!$     PRINT *, 'IN =', TRIM(IC_filename)
!!$     PRINT *, 'OUT=', TRIM(tmp)

     
!!$     ! read all but U and INDX_DB to enable domain re-decomposition
!!$     ! (same parameters are set in aux_0)
!!$     IF (par_size.GT.1 ) THEN
!!$        CALL read_solution_dim( IC_filename, VERBLEVEL=verb_read, &
!!$             EXACT=.TRUE., IGNOREINIT = .TRUE., PARTREAD=3 )
!!$        domain_meth = 10 !test re-decomposition
!!$        j_tree_root = j_mn
!!$        CALL pre_init_DB
!!$        IF (domain_meth.NE.-1) do_append = .TRUE.
!!$     END IF
     

     CALL read_solution( scl, IC_filename, DO_READ_ALL_VARS_TRUE, VERBLEVEL=verb_read, &
          EXACT=.TRUE., IGNOREINIT = .TRUE., APPEND=do_append, CLEAN_IC_DD=.FALSE. )
     
     !CALL parallel_finalize; STOP

     n_var = SIZE(u_variable_names(:))     !
     n_var_i = 0                           ! all the variables considered to be real
     i_level = 0
     i_domain = 0
     IF (ADD_LEVEL) THEN
        n_var_i = n_var_i + 1  ! level is added as integer
        i_level = 1
     END IF
     IF (ADD_DOMAIN) THEN
        n_var_i = n_var_i + 1 ! domain is added as integer
        i_domain = i_level + 1
     END IF
     
     ! allow changes in number of variables (n_var+n_var_i)
     IF (ALLOCATED(u_variable_names_tmp)) THEN
        IF (n_var+n_var_i.GT.SIZE(u_variable_names_tmp)) DEALLOCATE (u_variable_names_tmp)
     END IF
     IF (.NOT.ALLOCATED(u_variable_names_tmp)) ALLOCATE (u_variable_names_tmp(n_var+n_var_i))
     
     u_variable_names_tmp(:) = ' '
     u_variable_names_tmp(1:n_var) = u_variable_names(1:n_var)
     
     IF (ADD_LEVEL) THEN
        WRITE (u_variable_names_fmt,  '( ''( A'', I3.3 , '')'' )') u_variable_name_len
        WRITE (u_variable_names_tmp(n_var+i_level), u_variable_names_fmt) 'Level   '
     END IF
     IF (ADD_DOMAIN) THEN
        WRITE (u_variable_names_fmt,  '( ''( A'', I3.3 , '')'' )') u_variable_name_len
        WRITE (u_variable_names_tmp(n_var+i_domain), u_variable_names_fmt) 'Domain  '
     END IF
     
     ! allow changes in grid length (nxyz)
     IF (ALLOCATED(xx_c)) THEN
        IF (MAXVAL(nxyz(1:dim)).GT.SIZE(xx_c)) DEALLOCATE (xx_c)
     END IF
     IF (.NOT.ALLOCATED(xx_c)) ALLOCATE (xx_c(0:MAXVAL(nxyz(1:dim))))
     
     IF (par_rank.EQ.0.AND.debug) THEN
        WRITE (*,'("------------------------------------ proc #", I5)') par_rank
        DO i=1,n_var
           WRITE (*,'("MAXVAL(ABS(u_in (1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
        END DO
     END IF
     
     

     ! filter wavelet coefficients before the transform
     ! ( operates with indx_DB and u )
     CALL aux__1 ( n_var, prd, eps_filter, eps_num, eps_max_level )
 
     
     ! perform inverse wavelet transform if required
     ! ( make all the required initializations;
     !   init_DB() will initialize it's own database according to gmake's DB parameter;
     !   c_wlt_trns_mask() will perform inverse transform;
     !   DB_finalize() will clean the initialized database if SAVE_TREE is false;
     !   tree to be saved for DB=db_tree and non-periodic case
     SAVE_TREE = (TYPE_DB.EQ.DB_TYPE_TREE_C).AND.ALL(prd(1:dim).EQ.0)

     

     CALL aux_0 ( TRANSFORM_TO_REAL, SAVE_TREE )
     
     IF (par_rank.EQ.0.AND.debug) THEN
        WRITE (*,'("------------------------------------ proc #", I5)') par_rank
        DO i=1,n_var
           WRITE (*,'("MAXVAL(ABS(u_out(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
        END DO
     END IF





     ! find maximum level of the data to visualize
     ! ( it may be different from j_mx )
     db_j_max = 1
     itmp = mxyz(1)
     DO WHILE (itmp.LT.nxyz(1))
        itmp = itmp * 2
        db_j_max = db_j_max + 1
     END DO
     

     !--------------------------------------------------------------------------------------------------------
     ! this is a bug. CGNS does not like using the old tree.
     SAVE_TREE = .FALSE.
     ! a temporary fix, although still a faint memory problem exists inside write_amr_cgns
     ! NOTE: adding level as integer variable happens in aux_1, so it will not occur for SAVE_TREE=.TRUE.,
     !       so a special subroutine will be required for that case as soon as that bug be fixed
     IF (SAVE_TREE.AND.(ADD_LEVEL.OR.ADD_DOMAIN)) THEN
        WRITE (*,'("------------------------------------------------------------------------------")')
        WRITE (*,'("--WARNING, ADD_LEVEL implies .NOT.SAVE_TREE, check code1.f90:150 for details--")')
        WRITE (*,'("------------------------------------------------------------------------------")')
     END IF
     !--------------------------------------------------------------------------------------------------------
     

     ! --- WARNING ---
     ! this is a bug to be fixed soon
     IF (par_size.GT.1.AND.ANY(prd(1:dim).EQ.1)) THEN
        IF (par_rank.EQ.0) THEN
           PRINT *, '-----------------------------------------------------------------'
           PRINT *, '  This is a BUG! Not currently working for periodic in parallel  '
           PRINT *, '-----------------------------------------------------------------'
        END IF
        CALL parallel_finalize; STOP
     END IF

     
     ! initialize tree database for AMR building purposes, if required
     ! ( this tree is the visualization tree,
     !   differrent from the tree for the inverse transform )
     CALL aux_init_vis_db( db_j_max, n_var, n_var_i, TRANSFORM_TO_REAL, SAVE_TREE )
     
     ! set variable names and real coordinates
     ! ( inside visualization tree )
     itmp = 0                                  ! xx(0:MAXVAL(nxyz),1:dim)
     IF (COORD_INTEGER) itmp = 1
     DO i=1,dim
        xx_c(0:nxyz(i)) = xx(0:nxyz(i),i)
        CALL DB_amr_set_coordinates ( itmp, nxyz(i), i, xx_c )
     END DO
     DO i=1,n_var+n_var_i
        CALL DB_amr_set_variable_name ( i, &
             TRIM(ADJUSTL(u_variable_names_tmp(i))), LEN(TRIM(ADJUSTL(u_variable_names_tmp(i)))) )
     END DO



     
     ! add all significant nodes;
     ! make the data non-periodic if EXPAND_DATA is true;
     ! filter high level nodes if required
     ! ( uses indx_DB and visualization tree,
     !   fifth argument: store function values (0) or iwlt number (1) inside visualization tree
     !   seventh argument: store level as integer ival[0] - used in res2vis                     )
     EXPAND_DATA = ANY(prd(1:dim).EQ.1)
     IF ((.NOT.SAVE_TREE).OR.EXPAND_DATA) &
          CALL aux_1 ( n_var, prd, eps_max_level, db_j_max, 0, EXPAND_DATA, ADD_LEVEL, ADD_DOMAIN )

     ! clear the memory after READ SOLUTION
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
     



     ! write input file name as a comment (will not have effect on PLOT3D files)
     CALL DB_write_amr_comment ( TRIM(ADJUSTL(input_file_name)), LEN(TRIM(ADJUSTL(input_file_name))) )
     
     IF (VTK_OUTPUT) &
          CALL DB_amr_vtk_write ( TRIM(ADJUSTL(tmp)), LEN(TRIM(ADJUSTL(tmp))), asci_or_binary, itmp )
     
     IF (PLOT_3D_OUTPUT) &
          CALL DB_amr_plot3d_write ( TRIM(ADJUSTL(tmp)), LEN(TRIM(ADJUSTL(tmp))), asci_or_binary, itmp )
     
     IF (CGNS_OUTPUT) &
          CALL DB_amr_cgns_write ( TRIM(ADJUSTL(tmp)), LEN(TRIM(ADJUSTL(tmp))), asci_or_binary, itmp  )
     
     
     ! clean the memory
     IF ( .NOT. SINGLE_FILE ) &
          CALL DB_finalize
     
  END DO
  DEALLOCATE (xx_c, u_variable_names_tmp)
  CALL parallel_finalize
  
END PROGRAM res2vis



