! Result file comparator
! by Alexei Vezolainen
! May 2006
MODULE com_sol_aux
  USE precision
  USE io_3D
  IMPLICIT NONE
  
  PUBLIC :: read_var,   &                                            ! global user function:
       com_loc,         &                                            !  open files, compare points
       com_var,         &                                            !  and variables, close
       clean_var
  
  PRIVATE :: check_globals, &
       check_dimension, report, find_different, &
       clean_after_read_solution, ixyz2indx, com_aux
  REAL (pr), DIMENSION (:), POINTER, PRIVATE :: scl, scl1                  ! scl(1:n_var)
  REAL (pr), DIMENSION (:,:), ALLOCATABLE, PRIVATE ::  u1                  ! u(1:nwlt,1:n_var)
  INTEGER, DIMENSION (:),ALLOCATABLE, PRIVATE :: indx_i, indx_i1           ! indx_DB ...%i (1:nwlt)
  INTEGER, DIMENSION (:),ALLOCATABLE, PRIVATE :: indx_ixyz, indx_ixyz1     ! indx_DB ...%ixyz (1:nwlt)

  INTEGER, PARAMETER, PRIVATE :: MAXDIM = 4                          ! maximum dimension
  INTEGER, PARAMETER, PRIVATE :: REPORT_UNIT = 1                     ! report file unit
  INTEGER, PARAMETER, PRIVATE :: MAXWARNING = 3                      !
  INTEGER, PRIVATE :: warnings(0:MAXWARNING)                         ! warning: 0-fatal, 3-OK
  
  INTEGER, PRIVATE :: REPORT_VERB                             ! report verbose level (0-minimum, 1-some)
  INTEGER, PRIVATE :: n_var1, &                               ! n_var and
       nwlt1, dim1, nxyz1(1:MAXDIM), mxyz1(1:MAXDIM), &       ! other globals
       prd1(1:MAXDIM), grid1(1:MAXDIM)                        ! ...
  
CONTAINS
  !-----------------------------------------------------------------
  ! PUBLIC
  !-----------------------------------------------------------------
  ! read two result files, allocate all the variables
  ! for all the comparisons
  SUBROUTINE read_var ( filename1, filename2, REPORT_FILE, report_verb_ )
    USE PRECISION
    USE pde
    USE sizes
    USE field
    USE wlt_vars
    USE wlt_trns_mod
    
    CHARACTER*(*), INTENT(IN) :: filename1, filename2, REPORT_FILE
    INTEGER, INTENT(IN) :: report_verb_
    INTEGER :: j, wlt_type, face_type, j_df, nn, length, k, ios

    REPORT_VERB = report_verb
    
!!$    CALL read_solution ( scl, DO_RESTART_FALSE, filename1, DO_READ_ALL_VARS_TRUE )
!!$    CALL clean_after_read_solution
!!$    CALL read_solution ( scl, DO_RESTART_FALSE, filename2, DO_READ_ALL_VARS_TRUE )
!!$    STOP


    ! initialize warning counter
    warnings(0:MAXWARNING) = 0
    
    ! read the first file --------------------------------------------------------
    CALL read_solution_dim ( filename1 )
    CALL check_dimension
    CALL read_solution ( scl, DO_RESTART_FALSE, filename1, DO_READ_ALL_VARS_TRUE )    
    n_var1 = SIZE(u_variable_names(:))
    CALL clean_after_read_solution
    
    ! save grid coordinates
    ALLOCATE (indx_i1(1:nwlt), STAT=ios);        CALL test_alloc (ios)
    ALLOCATE (indx_ixyz1(1:nwlt), STAT=ios);     CALL test_alloc (ios)
    
    nn = 1
    DO j = 1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO k=1, indx_DB(j_df,wlt_type,face_type,j)%length
                   indx_ixyz1(nn) = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                   indx_i1(nn) = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                   nn = nn + 1
                END DO
             END DO
          END DO
       END DO
    END DO

    ! sort by 1D coordinate indx_ixyz1(:)
    CALL IVEC2_SORT_A  ( nwlt, indx_ixyz1, indx_i1 )
    
    ! save globals
    dim1 = dim
    nwlt1 = nwlt
    nxyz1(1:dim) = nxyz(1:dim)
    mxyz1(1:dim) = mxyz(1:dim)
    prd1(1:dim) = prd(1:dim)
    grid1(1:dim) = grid(1:dim)
    
    ! save values
    ALLOCATE (scl1(1:n_var1), STAT=ios);         CALL test_alloc (ios)
    scl1(1:n_var1) = scl(1:n_var1)
    DEALLOCATE (scl, STAT=ios);                  CALL test_alloc (ios)
    ALLOCATE (u1(1:nwlt,1:n_var1), STAT=ios);    CALL test_alloc (ios)
    u1 = u
    DEALLOCATE (u, STAT=ios);                    CALL test_alloc (ios)


    ! read the second file --------------------------------------------------------
    CALL read_solution_dim ( filename1 )
    CALL check_dimension
    CALL read_solution ( scl, DO_RESTART_FALSE, filename2, DO_READ_ALL_VARS_TRUE )
    n_var = SIZE(u_variable_names(:))
    CALL clean_after_read_solution
    
    ! save grid coordinates
    ALLOCATE (indx_i(1:nwlt), STAT=ios);        CALL test_alloc (ios)
    ALLOCATE (indx_ixyz(1:nwlt), STAT=ios);    CALL test_alloc (ios)
    
    nn = 1
    DO j = 1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO k=1, indx_DB(j_df,wlt_type,face_type,j)%length
                   indx_ixyz(nn) = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                   indx_i(nn) = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                   nn = nn + 1
                END DO
             END DO
          END DO
       END DO
    END DO

    ! sort by 1D coordinate indx_ixyz(:)
    CALL IVEC2_SORT_A  ( nwlt, indx_ixyz, indx_i )

    ! open report file
    OPEN (UNIT=REPORT_UNIT, FILE=REPORT_FILE, STATUS='UNKNOWN',FORM='FORMATTED', &
         IOSTAT= ios )
    IF (ios.NE.0) THEN
       WRITE (*,'("Error: opening ",A)') REPORT_FILE
       STOP
    END IF
    WRITE (REPORT_UNIT,'("# comparing result files:")' )
    WRITE (REPORT_UNIT,'("# ",A)') filename1
    WRITE (REPORT_UNIT,'("# ",A)') filename2
    WRITE (REPORT_UNIT,'("#")')
    
    ! check some global variables
    CALL check_globals
    
    ! at this point we have scl(), indx_DB() and u() arrays to compare
    
  END SUBROUTINE read_var
  !-----------------------------------------------------------------
  ! compare the grid only
  ! sorted nodes are stored in indx_ixyz(1:nwlt)
  SUBROUTINE com_loc    
    CALL com_aux (0,0)
  END SUBROUTINE com_loc
  !-----------------------------------------------------------------
  ! compare variable # v1 from the first result file
  ! and variable # v2 from the second result file
  SUBROUTINE com_var (v1, v2)
    INTEGER, INTENT(IN) :: v1,v2
    CALL com_aux (v1,v2)
  END SUBROUTINE com_var
  !-----------------------------------------------------------------
  ! clean the memory
  ! finish the report writing
  SUBROUTINE clean_var
    USE PRECISION
    USE sizes
    USE field
    USE wlt_vars
    USE wlt_trns_mod
    INTEGER :: ios
    
    ! print marker of normal finishing
    WRITE (REPORT_UNIT,'("# end")')
    CLOSE (REPORT_UNIT)
    
    IF (ASSOCIATED(scl)) THEN
       DEALLOCATE (scl, STAT=ios);                   CALL test_alloc (ios)
       NULLIFY (scl)
    END IF
    IF (ASSOCIATED(scl1)) THEN
       DEALLOCATE (scl1, STAT=ios);                  CALL test_alloc (ios)
       NULLIFY (scl)
    END IF
    IF (ALLOCATED(u)) DEALLOCATE (u, STAT=ios);      CALL test_alloc (ios)
    IF (ALLOCATED(u1)) DEALLOCATE (u1, STAT=ios);    CALL test_alloc (ios)
    
  END SUBROUTINE clean_var
  !-----------------------------------------------------------------
  ! PRIVATE
  !-----------------------------------------------------------------
  ! transform 1d into 3d coordinate
  ! similar to weights from wavelet_3d_wrk.f90
  SUBROUTINE ixyz2indx ()
    
!!$    ZERO = 0
!!$    dA = 0.0_pr
!!$    i_k = 0
!!$    lxyz(:) = xyzlimits(2,:)-xyzlimits(1,:)
!!$    i_p(0) = 1
!!$    i_p_cube(0) = 1
!!$    DO i=1,dim
!!$       i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$    END DO
!!$    DO i = 1,dim
!!$       ivec(i) = dim-i+1
!!$    END DO
!!$    
!!$    ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$    ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))

  END SUBROUTINE ixyz2indx
  !-----------------------------------------------------------------
  ! print report and compare grids (v=0) or variables (v > 0)
  !  REPORT_VERB=0 prints L1,L2 norms for common, array1, and array2 nodes
  !   and MAX/MIN and the correspondent coordinates for array1 and array2 nodes
  !  REPORT_VERB=1 additionally prints array1 and array2 nodes' 1D coordinates
  !   and the correspondent variables
  SUBROUTINE com_aux (v1, v2)
    USE PRECISION
    USE pde   ! n_var
    USE field ! u(:,:)
    INTEGER, INTENT(IN) :: v1,v2      ! position of variables to compare, or 0
    LOGICAL :: variables              ! true if comparing variables
    INTEGER :: ic, ic1, &    ! current position in arrays
         n0, n, n1, &        ! total number of common nodes and 1 or 2-only
         it                  ! iteration counter
    REAL(pr) :: L1common, L11, L12, &         ! L1 norm for common nodes and 1 or 2-only
         L2common, L21, L22, &                ! L2 norm ...
         Lmin1, Lmin2,  &                     ! MIN values ...
         Lmax1, Lmax2                         ! MAX values ...
    INTEGER :: imin1, imin2, imax1, imax2     ! and locations
    REAL(pr) :: val, val1                     ! temporal storage for the variables
    
    ! find what to compare and print header
    variables = .FALSE.
    IF ((v1.GT.0).AND.(v2.GT.0)) variables = .TRUE.
    
    WRITE (REPORT_UNIT,'("#")')
    IF (variables) THEN
       WRITE (REPORT_UNIT,'("# comparing variables ",I5," and ",I5)'),v1,v2
    ELSE
       WRITE (REPORT_UNIT,'("# comparing wavelet nodes locations:")' )
    END IF
    WRITE (REPORT_UNIT,'("#")')

    IF (warnings(0).GT.0) THEN
       WRITE (REPORT_UNIT,'("PREVIOUS ERRORS: exiting")')
       RETURN
    END IF
    
    IF (variables) THEN
       IF (v1.GT.n_var) THEN
          WRITE (REPORT_UNIT,'("ERROR: file 1: requested variable ",I5,", from ",I5)') v1,n_var
          RETURN
       END IF
       IF (v2.GT.n_var1) THEN
          WRITE (REPORT_UNIT,'("ERROR: file 2: requested variable ",I5,", from ",I5)') v2,n_var1
          RETURN
       END IF
    END IF
    
    IF (variables) THEN
       ! initialize norms and locations
       L1common = 0.0;  L11 = 0.0;  L12 = 0.0
       L2common = 0.0;  L21 = 0.0;  L22 = 0.0
       val = u ( 1, v1 )
       val1 = u1 ( 1, v2 )
       Lmin1 = val;  Lmin2 = val1
       Lmax1 = val;  Lmax2 = val1
       imin1 = 0; imin2 = 0; imax1 = 0; imax2 = 0
    END IF

    DO it=0,MIN(1,REPORT_VERB)
       IF (REPORT_VERB.GT.0) THEN
          IF (it.EQ.0) WRITE (REPORT_UNIT,'("nodes present in first grid only:")')
          IF (it.EQ.1) WRITE (REPORT_UNIT,'("nodes present in second grid only:")')
       END IF
       
       ! compare
       ic = 1;   ic1 = 1
       n0 = 0;   n = 0;   n1 = 0
       DO
          IF (indx_ixyz(ic).EQ.indx_ixyz1(ic1)) THEN
             IF ((it.EQ.0).AND.(variables)) THEN
                val = u ( indx_i(ic), v1 )
                val1 = u1 ( indx_i1(ic1), v2 )
                L1common = L1common + ABS(val-val1)
                L2common = L2common + (val-val1)*(val-val1)
             END IF
             n0 = n0 + 1   ! ixyz(ic) present in both arrays
             ic = ic + 1
             ic1 = ic1 + 1
          ELSE
             IF (indx_ixyz(ic).GT.indx_ixyz1(ic1)) THEN
                IF ((it.EQ.0).AND.(variables)) THEN
                   val = u1 ( indx_i1(ic1), v2 )
                   L12 = L12 + ABS(val)
                   L22 = L22 + val*val
                   IF (val.GT.Lmax2) THEN
                      Lmax2 = val
                      imax2 = indx_i1(ic1)
                   END IF
                   IF (val.LT.Lmin2) THEN
                      Lmin2 = val
                      imin2 = indx_i1(ic1)
                   END IF
                END IF
                IF ((REPORT_VERB.GT.0).AND.(it.EQ.1)) THEN
                   IF (variables) THEN
                      WRITE (REPORT_UNIT,'(I8," ",E12.5)') indx_ixyz1(ic1), u1 ( indx_i1(ic1), v2 )
                   ELSE
                      WRITE (REPORT_UNIT,'(I8)') indx_ixyz1(ic1)
                   END IF
                END IF
                n1 = n1 + 1    ! ixyz1(ic1) present in the second array only
                ic1 = ic1 + 1
             ELSE
                IF ((it.EQ.0).AND.(variables)) THEN
                   val = u ( indx_i(ic), v1 )
                   L11 = L11 + ABS(val)
                   L21 = L21 + val*val
                   IF (val.GT.Lmax1) THEN
                      Lmax1 = val
                      imax1 = indx_i1(ic1)
                   END IF
                   IF (val.LT.Lmin1) THEN
                      Lmin1 = val
                      imin1 = indx_i1(ic1)
                   END IF
                END IF
                IF ((REPORT_VERB.GT.0).AND.(it.EQ.0)) THEN
                   IF (variables) THEN
                      WRITE (REPORT_UNIT,'(I8," ",E12.5)') indx_ixyz(ic), u ( indx_i(ic), v1 )
                   ELSE
                      WRITE (REPORT_UNIT,'(I8)') indx_ixyz(ic)
                   END IF
                END IF
                n = n + 1      ! ixyz(ic) present in the first array only
                ic = ic + 1
             END IF
          END IF
          
          IF ((ic.GT.nwlt).AND.(ic1.GT.nwlt1)) EXIT
          IF (ic.GT.nwlt) ic = nwlt
          IF (ic1.GT.nwlt1) ic1 = nwlt1
       END DO
    END DO
    
    
    IF ((n.NE.0).OR.(n1.NE.0)) THEN
       CALL report (1,'nodes present in both grids',n0,n0)
       CALL report (1,'nodes present in the first or secong grids only',n,n1)
    END IF
    
    IF (variables) THEN
       ! print L1,L2, etc norms
       IF (n0.GT.0) THEN
          WRITE (REPORT_UNIT,'("common nodes:")')
          WRITE (REPORT_UNIT,'("L1  = ",E12.5,", L2 = ",E12.5)') L1common/n0, L2common/n0
       END IF
       IF (n.GT.0) THEN
          WRITE (REPORT_UNIT,'("nodes in the first grid only:")')
          WRITE (REPORT_UNIT,'("MIN = ",E12.5,"  at ",I8)') Lmin1/n, imin1
          WRITE (REPORT_UNIT,'("MAX = ",E12.5,"  at ",I8)') Lmax1/n, imax1
          WRITE (REPORT_UNIT,'("L1  = ",E12.5,", L2 = ",E12.5)') L11/n, L21/n
       END IF
       IF (n1.GT.0) THEN
          WRITE (REPORT_UNIT,'("nodes in the second grid only:")')
          WRITE (REPORT_UNIT,'("MIN = ",E12.5,"  at ",I8)') Lmin2/n1, imin2
          WRITE (REPORT_UNIT,'("MAX = ",E12.5,"  at ",I8)') Lmax2/n1, imax2
          WRITE (REPORT_UNIT,'("L1  = ",E12.5,", L2 = ",E12.5)') L12/n1, L22/n1
       END IF
    END IF
    
  END SUBROUTINE com_aux
  !-----------------------------------------------------------------
  ! clean what should have been cleaned in read_solution
  SUBROUTINE clean_after_read_solution
    USE pde
    USE sizes
    USE field
    USE wlt_vars
    USE wlt_trns_mod
    INTEGER :: ios
    
    DEALLOCATE(u_variable_names, STAT=ios);    CALL test_alloc (ios)
    DEALLOCATE(scl_global, STAT=ios);          CALL test_alloc (ios)
    DEALLOCATE(n_var_wlt_fmly, STAT=ios);      CALL test_alloc (ios)
    DEALLOCATE(xx, STAT=ios);                  CALL test_alloc (ios)
    ! indx_DB, u, scl
    
  END SUBROUTINE clean_after_read_solution
  !-----------------------------------------------------------------
  ! print message into report file
  ! and count warnings
  SUBROUTINE report (wl,s1,i1,i2)
    INTEGER, INTENT(IN) :: wl          ! warning level, 0-fatal, MAXWARNING-OK
    CHARACTER*(*), INTENT(IN) :: s1    ! string for the output report file
    INTEGER, INTENT(IN) :: i1,i2
    
    IF (wl.GE.0) THEN
       warnings(wl) = warnings(wl) + 1
       IF (wl.EQ.0) THEN
          WRITE (REPORT_UNIT,'("ERROR:    ",A," are: ",I8," ",I8)') s1,i1,i2
       ELSE
          WRITE (REPORT_UNIT,'("WARNING:  ",A," are: ",I8," ",I8)') s1,i1,i2
       END IF
    END IF

  END SUBROUTINE report
  !-----------------------------------------------------------------
  ! check internal parameter MAXDIM
  SUBROUTINE check_dimension
    IF (dim.GT.MAXDIM) THEN
       PRINT *, 'Internal error in MODULE COM_SOL_AUX, com_sol_aux.f90:17'
       PRINT *, 'Problem has dimension:', dim
       PRINT *, 'Please increase MAXDIM parameter and recompile'
       STOP
    END IF
  END SUBROUTINE check_dimension
  !-----------------------------------------------------------------
  ! insure that the globals are the same in both files
  SUBROUTINE check_globals
    USE PRECISION
    USE pde
    USE sizes
    USE field
    USE wlt_vars
    USE wlt_trns_mod
    INTEGER :: err,i
    
    IF (dim.NE.dim1) CALL report (0,'dimensions',dim,dim1)
    err = find_different (nxyz1,nxyz,dim)
    IF (err.NE.0) CALL report (0,'nxyz components',nxyz1(err),nxyz(err))
    err = find_different (mxyz1,mxyz,dim)
    IF (err.NE.0) CALL report (0,'mxyz components',mxyz1(err),mxyz(err))
    err = find_different (prd1,prd,dim)
    IF (err.NE.0) CALL report (0,'prd components',prd1(err),prd(err))
    err = find_different (grid1,grid,dim)
    IF (err.NE.0) CALL report (0,'grid components',grid1(err),grid1(err))
    
    IF (n_var1.NE.n_var) CALL report (1,'total number of variables',n_var1,n_var)
    IF (nwlt1.NE.nwlt) CALL report (1,'total number of wavelets',nwlt1,nwlt)
    
  END SUBROUTINE check_globals
  !-----------------------------------------------------------------
  ! locate different components
  ! in two vectors of the same length
  FUNCTION find_different (a,b,n)
    INTEGER :: find_different
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(IN) :: a(:), b(:)
    INTEGER :: i
    
    find_different = 0
    DO i=1,n
       IF (a(i).NE.b(i)) THEN
          find_different = i
          EXIT
       END IF
    END DO
    
  END FUNCTION find_different
  !-----------------------------------------------------------------
  SUBROUTINE test_alloc(ios)
    INTEGER, INTENT(IN) :: ios
    IF (ios.NE.0) THEN
       WRITE (*,'("Error: allocating")')
       STOP
    END IF
  END SUBROUTINE test_alloc
  !-----------------------------------------------------------------
END MODULE com_sol_aux
