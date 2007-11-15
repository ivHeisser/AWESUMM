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
       parallel_finalize            ! deallocate the module
  
  INTEGER, PUBLIC :: par_rank,    & ! processor's number \in [0..par_size-1]
       par_size                     ! total number of processors
  
  INTEGER, PRIVATE :: ierror        !
CONTAINS
  !===============!
  ! PARALLEL MODE !
  !===============!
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
  SUBROUTINE parallel_init
    ! initialize module
    INTEGER :: number_of_domains
    
    CALL MPI_INIT(ierror)
    CALL MPI_COMM_SIZE(MPI_COMM_WORLD, par_size, ierror)
    CALL MPI_COMM_RANK(MPI_COMM_WORLD, par_rank, ierror)
    ! initial distribution of trees among processors
    number_of_domains = par_size
    

  END SUBROUTINE parallel_init
  
  !-----------------------------------------------------------
  SUBROUTINE parallel_finalize
    ! deallocate the module

    CALL MPI_FINALIZE(ierror)

  END SUBROUTINE parallel_finalize

  !=============!
  ! SERIAL MODE !
  !=============!
#else
  SUBROUTINE parallel_init
    par_size = 1
    par_rank = 0
  END SUBROUTINE parallel_init
  SUBROUTINE parallel_finalize
  END SUBROUTINE parallel_finalize
#endif
END MODULE parallel
