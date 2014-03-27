MODULE wlt_trns_vars
  USE wlt_vars                 ! DB_TYPE_...
  USE db_tree_vars             ! pointer_pr, node, node_ptr, etc
  IMPLICIT NONE
  
  
  !=========================== TYPE structure for indx_DB ===============================================================
  TYPE, PUBLIC :: indx_list_DB
     INTEGER*8 :: ixyz                              ! 1-D global coordinate (at level j_lev <--> nxyz)       !AR 2/22/2011!  INTEGER changed to INTEGER*8
     INTEGER :: i                                   ! location in 1...nwlt index 
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
     INTEGER(pointer_pr) :: nptr                    ! pointer to node of tree structure (integer in C/C++)
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
     TYPE(node), POINTER :: nptr                    ! (Fortran's native pointer)
#endif
  END TYPE indx_list_DB
  
  
  ! one cell of j_df x FACE x LEVEL x j matrix
  TYPE, PUBLIC :: indx_type_DB 
     TYPE ( indx_list_DB ), POINTER :: p(:)
     INTEGER :: length                           ! used as a counter
     INTEGER :: real_length                      ! real size of the allocated array p(:)
     INTEGER :: shift                            ! used for finding coordinates of bounary points in V cycle, when j < j_lev
  END TYPE indx_type_DB
  
  
  TYPE (indx_type_DB), ALLOCATABLE, DIMENSION(:,:,:,:), TARGET, PUBLIC :: indx_DB
  !indx_DB(j_df,wlt_type,face_type,j) j_df level of derivative everywhere except %shift
  !Special interpretation of %shift
  !indx_DB(j,wlt_type,face_type,jj)%shift - first index has meaning of level of resolution j < j_lev used for multigrid calculations
  
  
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
  INTEGER ,PARAMETER, PUBLIC :: TYPE_DB = DB_TYPE_TREE_C ! so main knows which db module is being used.
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
  INTEGER ,PARAMETER, PUBLIC :: TYPE_DB = DB_TYPE_TREE_F
#endif


  !============================= TYPE structure for working_lines ==========================================

  ! data for each point on the line
  TYPE, PUBLIC :: point_data   
     INTEGER :: ixyz_line             ! 1D point along line [ixyz_DB(dim)]
     INTEGER :: i                     ! 1...nwlt index 
     INTEGER :: j_df                  ! wavelet level of derivative
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
     INTEGER(pointer_pr) :: nptr      ! C/C++ pointer
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
     TYPE(node), POINTER :: nptr      ! FORTRAN native pointer
#endif
  END TYPE point_data

  ! data for the line
  TYPE, PUBLIC :: line_data
     TYPE (point_data ), POINTER :: p(:) 
     INTEGER  :: length
     INTEGER  :: counter 
  END TYPE line_data

  ! data array
  INTEGER, PARAMETER :: INDX_IXYZLINE = 1
  INTEGER, PARAMETER :: INDX_ILOC     = 2
  INTEGER, PARAMETER :: INDX_JDF      = 3
  INTEGER, PARAMETER :: INDX_NPTR     = 4

  TYPE, PUBLIC :: line_data_array
     INTEGER, ALLOCATABLE, DIMENSION (:,:) :: p
     INTEGER  :: length
     INTEGER  :: counter 
  END type line_data_array

  !Working line index 
  TYPE (line_data_array), ALLOCATABLE, DIMENSION(:,:,:,:), TARGET, PUBLIC :: indx_wrklines 
  ! indx_wrklines(j_lev,list,proc,line)%p(ii)%data
  ! all data for a specific queried point is local


  INTEGER, ALLOCATABLE, DIMENSION(:) :: num_wrk_lines

END MODULE wlt_trns_vars
