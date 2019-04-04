! This module is used to include additional seeding nodes, each of which correspods to a boundary node
!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
#define TREE_NODE_POINTER_STYLE_C
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
#define TREE_NODE_POINTER_STYLE_F
#else
#error Please define correct TREE_VERSION
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!

MODULE additional_seed_nodes
  USE precision
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  INTEGER :: j_seed_nodes
  INTEGER, ALLOCATABLE, DIMENSION(:)    , PRIVATE :: nn_bnd_seed   !nn_bnd_seed(1:par_size) contains # surface points on each processor with (par_rank+1) from 1 to par_size
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:), PRIVATE :: ixyz_seed_nodes !coord indices of points connecting to all surface points of a certain proc: ixyz_seed_nodes(1:nn_bnd_max,1:dim,1:par_size) 
  LOGICAL :: additional_seed_nodes_active
  INTEGER, DIMENSION(2,3) :: seed_surfaces

  PUBLIC :: &
           seed_nodes_read_input, &
           add_seed_nodes

  PRIVATE :: &
           get_ixyz_seed_nodes

CONTAINS

  SUBROUTINE seed_nodes_read_input()
    USE input_file_reader
    USE wlt_vars
    IMPLICIT NONE
    INTEGER, DIMENSION(2*dim)   :: seed_surf_input  ! Temporary storage for parsing inputting zone difftype
    INTEGER :: shift, idim

    additional_seed_nodes_active = .FALSE.
    CALL input_logical ('additional_seed_nodes_active',additional_seed_nodes_active,'default','additional_seed_nodes_active: if T activates additional seeding nodes, each of which correspods to a boundary node')

    IF (additional_seed_nodes_active) THEN 
       CALL input_integer_vector ('seed_surfaces',seed_surf_input(1:2*dim),2*dim,'stop', 'seed_surfaces in xmin, xmax, ymin, ..., 0 - inactive, 1 - active')
       DO idim = 1,dim
          shift = (idim - 1)*2
          seed_surfaces(1:2,idim) = seed_surf_input(shift+1:shift+2)
       END DO
    END IF
  END SUBROUTINE seed_nodes_read_input 

  SUBROUTINE add_seed_nodes(set_ixyz_seed_nodes)
    USE wlt_vars
    USE db_tree
    USE db_tree_vars        ! pointer_pr
    IMPLICIT NONE
#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer      ! (Fortran's native pointer)
#endif

    INTEGER  :: ierr, i, cproc, idim, par

    INTERFACE
       FUNCTION set_ixyz_seed_nodes(ixyz_w, flag)
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: flag
         INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
         INTEGER, DIMENSION (dim) :: set_ixyz_seed_nodes
       END FUNCTION set_ixyz_seed_nodes
    END INTERFACE

    IF(additional_seed_nodes_active) THEN 

      DO idim = 1,dim

        IF(seed_surfaces(1,idim) == 1) CALL get_ixyz_seed_nodes ( -1, idim, set_ixyz_seed_nodes )
        !---------- include all points corresponding to all surface points specified by set_ixyz_seed_nodes ------------------
        IF( ALLOCATED(ixyz_seed_nodes) ) THEN
           DO par = 1,par_size
              IF (nn_bnd_seed(par) /= 0) THEN
              DO i = 1, nn_bnd_seed(par)
                 CALL DB_get_proc_by_coordinates(ixyz_seed_nodes(i,1:dim,par), j_mx, cproc)
                 !CALL CPU_TIME(tmp1)
                 IF (cproc == par_rank) THEN
                   CALL DB_add_node( ixyz_seed_nodes(i,1:dim,par), j_mx, ierr, c_pointer, idp(pos_adj), end_list )
                 END IF ! cproc
              END DO ! i
              END IF ! nn_bnd
           END DO !par
        END IF

        IF(seed_surfaces(2,idim) == 1) CALL get_ixyz_seed_nodes (  1, idim, set_ixyz_seed_nodes )
        !---------- include all points corresponding to all surface points specified by set_ixyz_seed_nodes ------------------
        IF( ALLOCATED(ixyz_seed_nodes) ) THEN
           DO par = 1,par_size
              IF (nn_bnd_seed(par) /= 0) THEN
              DO i = 1, nn_bnd_seed(par)
                 CALL DB_get_proc_by_coordinates(ixyz_seed_nodes(i,1:dim,par), j_mx, cproc)
                 !CALL CPU_TIME(tmp1)
                 IF (cproc == par_rank) THEN
                   CALL DB_add_node( ixyz_seed_nodes(i,1:dim,par), j_mx, ierr, c_pointer, idp(pos_adj), end_list )
                 END IF ! cproc
              END DO ! i
              END IF ! nn_bnd
           END DO !par
        END IF

      END DO ! idim

    END IF ! additional_seed_nodes_active
  END SUBROUTINE add_seed_nodes

  SUBROUTINE get_ixyz_seed_nodes(flag, surf_dir, set_ixyz_seed_nodes)
    USE wlt_vars
    USE sizes
    USE db_tree
    USE db_tree_vars        ! pointer_pr
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: flag, surf_dir
    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim 
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    INTEGER, DIMENSION(1:nwlt,1:dim)             :: ixyz_seed_nodes_l
    INTEGER, DIMENSION(1:dim)                    :: ixyz_w
    INTEGER :: ii, ii_bnd, nn_bnd_max

    INTEGER, ALLOCATABLE,   DIMENSION(:) :: ixyz_seed_nodes_1d ! 1d reshapee of ixyz_seed_nodes
    REAL (pr) :: tmp1, tmp2

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    INTERFACE
       FUNCTION set_ixyz_seed_nodes(ixyz_w, flag)
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: flag
         INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
         INTEGER, DIMENSION (dim) :: set_ixyz_seed_nodes
       END FUNCTION set_ixyz_seed_nodes
    END INTERFACE

    ii_bnd = 0
    ixyz_seed_nodes_l = 0

        DO j = 1, j_mx
           i_p_face(0) = 1
           DO i=1,dim
              i_p_face(i) = i_p_face(i-1)*3
           END DO
           DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(surf_dir) == flag ) THEN                ! if flag = -1, then min surface; if flag = 1, then max surface
               DO wlt_type = MIN(j-1,1),2**dim-1
                  CALL DB_get_initial_type_level_node(par_rank,wlt_type,j,face_type,ii,c_pointer,list_sig)
                  IF(ii > 0) THEN

                     DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                        !CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                        CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_w(1:dim) )

                        ii_bnd = ii_bnd + 1                                                                                
                        ixyz_seed_nodes_l(ii_bnd, 1:dim) = set_ixyz_seed_nodes(ixyz_w(1:dim), flag) !set indices of the point corresponding to the surface point ixyz_w
                        CALL DB_get_next_type_level_node(par_rank,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                        c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                        !i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                        CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_w(1:dim) )

                        ii_bnd = ii_bnd + 1                                                                                
                        ixyz_seed_nodes_l(ii_bnd, 1:dim) = set_ixyz_seed_nodes(ixyz_w(1:dim), flag) !set indices of the point corresponding to the surface point ixyz_w
                        CALL DB_get_next_type_level_node (c_pointer)
#endif
                     END DO

                  END IF
               END DO
             END IF
           END DO
        END DO

    ! nn_bnd_seed: see decleration on the top
    IF(ALLOCATED(nn_bnd_seed)) DEALLOCATE(nn_bnd_seed)
    ALLOCATE(nn_bnd_seed(par_size))
    nn_bnd_seed = 0
    nn_bnd_seed(par_rank+1) = ii_bnd
    CALL parallel_vector_sum( INTEGER=nn_bnd_seed, LENGTH=par_size )
    nn_bnd_max = MAXVAL(nn_bnd_seed(1:par_size))
    
    ! ixyz_seed_nodes: see decleration on the top
    IF(ALLOCATED(ixyz_seed_nodes)) DEALLOCATE(ixyz_seed_nodes)
    ALLOCATE(ixyz_seed_nodes(1:nn_bnd_max,1:dim,1:par_size))
    ixyz_seed_nodes = 0
    IF(ALLOCATED(ixyz_seed_nodes_1d)) DEALLOCATE(ixyz_seed_nodes_1d)
    ALLOCATE(ixyz_seed_nodes_1d(nn_bnd_max*dim*par_size))
    ixyz_seed_nodes_1d = 0

    IF(nn_bnd_seed(par_rank+1) /= 0) THEN ! a processor with surface points
      ixyz_seed_nodes(1:nn_bnd_seed(par_rank+1),1:dim,par_rank+1) = ixyz_seed_nodes_l(1:nn_bnd_seed(par_rank+1),1:dim)
    END IF 
    ixyz_seed_nodes_1d = RESHAPE(ixyz_seed_nodes,    (/nn_bnd_max*dim*par_size/))
    CALL parallel_vector_sum( INTEGER=ixyz_seed_nodes_1d(:), LENGTH=nn_bnd_max*dim*par_size)
    ixyz_seed_nodes    = RESHAPE(ixyz_seed_nodes_1d, (/nn_bnd_max,dim,par_size/))

  END SUBROUTINE get_ixyz_seed_nodes

END MODULE additional_seed_nodes

!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!
