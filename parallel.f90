!
! Parallel processing related subroutines
! which are to be empty if compiled for a
! single processor, i.e. MULTIPROC undefined
!
MODULE parallel
  IMPLICIT NONE
#ifdef MULTIPROC
  INCLUDE 'mpif.h'                  ! MPI subroutines
#endif

  PUBLIC :: parallel_init,        & ! initialize module
       parallel_finalize,         & ! deallocate the module
       parallel_domain_decompose    ! distribute domain among processors

  
  INTEGER, ALLOCATABLE :: par_proc_tree(:)         ! to which processor each tree belongs
  INTEGER, PARAMETER :: par_LENSTR1 = 8            ! length of par_rank_str
  CHARACTER (LEN=par_LENSTR1) :: par_rank_str      ! string representation of par_rank 

  !=========================!
  ! PARALLEL MODE VARIABLES !
  !=========================!
#ifdef MULTIPROC
  INTEGER, PUBLIC :: par_rank,                   & ! processor's number \in [0..par_size-1]
       par_size                                    ! total number of processors
  
  
  INTEGER, PRIVATE :: ierror                    !
  PRIVATE :: parallel_domain_decompose_1,     & ! fair fat tree distribution
       parallel_domain_decompose_10,          & ! simple, based on tree (fat tree) number only
       parallel_domain_decompose_2              ! 

#else
  !=======================!
  ! SERIAL MODE VARIABLES !
  !=======================!
  INTEGER, PARAMETER, PUBLIC :: par_rank = 0, par_size = 1
#endif




CONTAINS
  !===========================!
  ! PARALLEL MODE SUBROUTINES !
  !===========================!
#ifdef MULTIPROC
  !-----------------------------------------------------------
  !  Naming conventions for MPI subroutines
  !  This is an analog to C++/lowercase.h in order to get around
  !  underscore related compiler issues.
  !
  !  Use flag -DDATABASE_MPI_APPEND_UNDERSCORE in the correspondent
  !  makefile in makefiles.machine_specific/ in order to append
  !  an underscore to MPI functions
  !  (e.g. for the use with pgi compilers which seem not to have
  !  a correspondent flag)
  !
  !  Use flag -DDATABASE_MPI_APPEND_UNDERSCORE2 in the correspondent
  !  makefile in makefiles.machine_specific/ in order to append
  !  second underscore to MPI functions
  !
#ifdef DATABASE_MPI_APPEND_UNDERSCORE
  ! append underscore to mpi subroutines
#define MPI_INIT MPI_INIT_
#define MPI_COMM_SIZE MPI_COMM_SIZE_
#define MPI_COMM_RANK MPI_COMM_RANK_
#define MPI_FINALIZE MPI_FINALIZE_
#endif
  !
#ifdef DATABASE_MPI_APPEND_UNDERSCORE2
  ! append second underscore to mpi subroutines
#define MPI_INIT MPI_INIT__
#define MPI_COMM_SIZE MPI_COMM_SIZE__
#define MPI_COMM_RANK MPI_COMM_RANK__
#define MPI_FINALIZE MPI_FINALIZE__
#endif
  !
  !-----------------------------------------------------------
  ! initialize module
  SUBROUTINE parallel_init
    CHARACTER (LEN=par_LENSTR1) :: tmp_str
    
    CALL MPI_INIT(ierror)
    CALL MPI_COMM_SIZE(MPI_COMM_WORLD, par_size, ierror)
    CALL MPI_COMM_RANK(MPI_COMM_WORLD, par_rank, ierror)

    par_rank_str = ''       ! default extension for single processor mode
    IF (par_size.GT.1) THEN
       WRITE( tmp_str,'(I'//CHAR(ICHAR('0')+par_LENSTR1)//')', ERR=1 ) par_rank
       par_rank_str = '.p'//TRIM(ADJUSTL(tmp_str))
    END IF


    RETURN
    ! errors
1   PRINT *, ' internal error in parallel.f90:parallel_init(), proc=',par_rank
    PRINT *, ' set an appropriate value for par_LENSTR1 and recompile'
    CALL MPI_FINALIZE(ierror)
    STOP 1

  END SUBROUTINE parallel_init

  !-----------------------------------------------------------
  ! distribute trees between processors
  ! (several methods available)
  SUBROUTINE parallel_domain_decompose( METH, VERB )
    USE wlt_vars                                   ! dim, j_lev, j_mx
    INTEGER, INTENT(IN), OPTIONAL :: METH, VERB

    INTEGER :: number_of_trees, ONE(dim), &
         i, number_of_fat_trees, verb_level
    INTEGER, ALLOCATABLE :: num_per_proc(:)          ! number of trees per processor
    CHARACTER, PARAMETER :: IFMT = 'I5'              ! format of integers for debugging
    
    verb_level = 0
    IF (PRESENT(VERB)) verb_level = VERB

    ONE(1:dim) = 1
    number_of_trees = PRODUCT( mxyz(1:dim)*2**(j_tree_root-1) + ONE(1:dim) - prd(1:dim) )
    ALLOCATE( par_proc_tree(1:number_of_trees) ) ! one domain number per one tree number
    number_of_fat_trees = PRODUCT( mxyz(1:dim)*2**(j_tree_root-1) )
    
    IF ((verb_level.GE.2).OR.(par_rank.EQ.0.AND.verb_level.GE.1)) &
         WRITE (*,'("# ",'//IFMT//'," trees to distribute between ",'//IFMT//'," processors")') &
         number_of_trees, par_size
    
    IF (PRESENT(METH)) THEN
       IF (METH.EQ.10) THEN
          ! simple, based on tree number only
          CALL parallel_domain_decompose_10( par_proc_tree, number_of_trees )
       ELSE IF (METH.EQ.11) THEN
          ! simple, based on fat tree number only
          CALL parallel_domain_decompose_10( par_proc_tree, number_of_trees,  number_of_fat_trees )
       ELSE IF (METH.EQ.2) THEN
          ! more rounded subdomains than in simple case
          CALL parallel_domain_decompose_2( par_proc_tree )
       ELSE
          ! default decomposition
          CALL parallel_domain_decompose_1( par_proc_tree, number_of_trees )
       END IF
    ELSE
       ! fair fat tree distribution
       CALL parallel_domain_decompose_1( par_proc_tree, number_of_trees )
    END IF
    
    ! print decomposition statistics
    IF ((verb_level.GE.2).OR.(par_rank.EQ.0.AND.verb_level.GE.1)) THEN
       ALLOCATE( num_per_proc(0:par_size-1) )
       num_per_proc(0:par_size-1) = 0
       DO i=1,number_of_trees
          num_per_proc(par_proc_tree(i)) = num_per_proc(par_proc_tree(i)) + 1
       END DO
       WRITE (*,'("# Domain decomposition: trees per processor")')
       DO i=0,par_size-1
          WRITE (*,ADVANCE='NO',FMT='('//IFMT//')') &
               num_per_proc(i)
       END DO
       WRITE (*,'(" ")')
       DEALLOCATE( num_per_proc )
    END IF

!!$    ! j_mn=2 3  4   5
!!$    !      8 32 128 512
!!$    par_proc_tree = 1
!!$    par_proc_tree(2) = 0


  END SUBROUTINE parallel_domain_decompose
  
  !-----------------------------------------------------------
  ! more rounded subdomains than in simple case
  SUBROUTINE parallel_domain_decompose_2( proc_to_tree )
    INTEGER, INTENT(INOUT) :: proc_to_tree(:)
!!$    USE wlt_vars      ! dim, j_lev, j_mx
!!$    INTEGER :: number_of_trees,               & ! total number of the trees
!!$         number_of_trees_count,               & ! trees to consider for decomposition
!!$         idim, idim_bins, ONE(1:dim),         &
!!$         rest
!!$         
!!$    INTEGER, ALLOCATABLE :: assigned_proc(:), & ! size - number of trees
!!$         assigned_limits(:,:,:),              & ! domain boundaries for each dimension
!!$         bins(:)                                ! weight counters
!!$    
!!$    ONE = 1
!!$    number_of_trees = PRODUCT( (mxyz(1:dim)+ONE-prd(1:dim))*2**j_tree_root )
!!$    number_of_trees_count = PRODUCT( (mxyz(1:dim))*2**j_tree_root )
!!$    ! allocate: one domain number per one tree number
!!$    ALLOCATE( assigned_proc(number_of_trees) )
!!$    ! number of bins cannot be greater than par_size
!!$    ALLOCATE( bins(1:par_size) )
!!$    PRINT *, 'number of trees =', number_of_trees, number_of_trees_count, 'par_size =', par_size
!!$    DO idim=dim,1,-1
!!$       idim_bins = INT(par_size**(1.0_pr/REAL(dim,pr)))        ! number of bins for that dimension
!!$       PRINT *, 'idim_bins', idim_bins
!!$       bins(1:idim_bins) = number_of_trees_count / idim_bins   ! regular distribution
!!$       rest = MOD( number_of_trees_count, idim_bins )
!!$       bins(1:rest) = bins(1:rest) + 1                         !  and the remainder
!!$       IF (SUM(bins(1:idim_bins)).NE.number_of_trees_count) THEN
!!$          PRINT *,'ERROR 1'; STOP
!!$       END IF
!!$       
!!$
!!$       
!!$    END DO
!!$
!!$    DEALLOCATE( assigned_proc, bins )

  END SUBROUTINE parallel_domain_decompose_2

  !-----------------------------------------------------------
  ! fair fat tree distribution
  SUBROUTINE parallel_domain_decompose_1( proc_to_tree, number_of_trees )
    USE wlt_vars                                   ! dim, j_lev, j_mx
    INTEGER, INTENT(IN) :: number_of_trees
    INTEGER, INTENT(INOUT) :: proc_to_tree(number_of_trees)
    INTEGER :: i, chunk,                   & !
         ft_count, pr_count,               & !
         t_coord(1:dim),                   & ! tree coordinates
         t_max_coord(1:dim),               & ! tree coordinate limits
         i_pt(0:dim), i_pft(0:dim)           ! 1D tree and fat tree indexing
    
    i_pt(0) = 1
    i_pft(0) = 1
    DO i=1,dim
       i_pt(i) = i_pt(i-1)*( mxyz(i)*2**(j_tree_root-1) + 1 - prd(i) )
       i_pft(i) = i_pft(i-1)*( mxyz(i)*2**(j_tree_root-1) )
       t_max_coord(i) =  mxyz(i)*2**(j_tree_root-1)
    END DO
    
    
    ft_count = 0                                    ! fat tree counter
    pr_count = 0                                    ! processor counter
    chunk = MAX( 1, i_pft(dim)/par_size )           ! processor's chunk
    DO i=1,i_pt(dim)                                ! tree counter
       
       t_coord(1:dim) = INT(MOD(i-1,i_pt(1:dim))/i_pt(0:dim-1))
       
       IF (ALL(t_coord(1:dim).NE.t_max_coord(1:dim))) THEN
          ft_count = ft_count + 1
       END IF
       IF (ft_count.GT.chunk) THEN
          ft_count = 1
          pr_count = MIN( pr_count+1, par_size-1 )
       END IF
       proc_to_tree(i) = pr_count

    END DO

  END SUBROUTINE parallel_domain_decompose_1

  !-----------------------------------------------------------
  ! simple domain decomposition based on the total tree number,
  ! or, if number_of_fat_trees present, on the number of fat (non-boundary) trees
  SUBROUTINE parallel_domain_decompose_10( proc_to_tree, number_of_trees, number_of_fat_trees )
    INTEGER, INTENT(IN) :: number_of_trees
    INTEGER, INTENT(IN), OPTIONAL :: number_of_fat_trees
    INTEGER, INTENT(INOUT) :: proc_to_tree(number_of_trees)
    INTEGER :: i, div
    
    div = number_of_trees
    IF (PRESENT(number_of_fat_trees)) div = number_of_fat_trees
    
    DO i=1,number_of_trees
       proc_to_tree(i) = MIN( (par_size*(i-1))/div, par_size-1 )
    END DO
    
  END SUBROUTINE parallel_domain_decompose_10

  !-----------------------------------------------------------
  ! deallocate the module
  SUBROUTINE parallel_finalize

    IF (ALLOCATED(par_proc_tree)) DEALLOCATE( par_proc_tree )
    CALL MPI_FINALIZE(ierror)

  END SUBROUTINE parallel_finalize

  !=========================!
  ! SERIAL MODE SUBROUTINES !
  !=========================!
#else
  SUBROUTINE parallel_init
    par_rank_str = ''
    ! this is to shut up compiler warnings only
    ! par_proc_tree is not to be used in single processor mode
    ALLOCATE( par_proc_tree(1) )
    par_proc_tree = 0
  END SUBROUTINE parallel_init

  SUBROUTINE parallel_domain_decompose( METH, VERB )
    INTEGER, INTENT(IN), OPTIONAL :: METH, VERB
  END SUBROUTINE parallel_domain_decompose

  SUBROUTINE parallel_finalize
    IF (ALLOCATED(par_proc_tree)) DEALLOCATE( par_proc_tree )
  END SUBROUTINE parallel_finalize
#endif
END MODULE parallel
