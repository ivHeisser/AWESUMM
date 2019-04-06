! This module is used to include additional sampling nodes, each of which correspods to a boundary node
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

MODULE additional_sample_nodes
  USE precision
  USE debug_vars
  USE parallel

#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
  USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif

  IMPLICIT NONE
  INTEGER :: j_sample_nodes
  INTEGER, ALLOCATABLE, DIMENSION(:)    , PRIVATE :: nn_bnd_sample   !nn_bnd_sample(1:par_size) contains # surface points on each processor with (par_rank+1) from 1 to par_size
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:), PRIVATE :: ixyz_sample_nodes !coord indices of points connecting to all surface points of a certain proc: ixyz_sample_nodes(1:nn_bnd_max,1:dim,1:par_size) 
  LOGICAL :: additional_sample_nodes_active
  INTEGER, DIMENSION(2,3) :: sample_surfaces

  PUBLIC :: &
           sample_nodes_read_input, &
           get_ixyz_sample_nodes, &
           add_sample_nodes

  !PRIVATE :: &
  !         get_ixyz_sample_nodes

CONTAINS

  SUBROUTINE sample_nodes_read_input()
    USE input_file_reader
    USE wlt_vars
    IMPLICIT NONE
    INTEGER, DIMENSION(2*dim)   :: sample_surf_input  ! Temporary storage for parsing inputting zone difftype
    INTEGER :: shift, idim

    additional_sample_nodes_active = .FALSE.
    CALL input_logical ('additional_sample_nodes_active',additional_sample_nodes_active,'default','additional_sample_nodes_active: if T activates additional sampling nodes, each of which correspods to a boundary node')

    IF (additional_sample_nodes_active) THEN 
       CALL input_integer_vector ('sample_surfaces',sample_surf_input(1:2*dim),2*dim,'stop', 'sample_surfaces in xmin, xmax, ymin, ..., 0 - inactive, 1 - active')
       DO idim = 1,dim
          shift = (idim - 1)*2
          sample_surfaces(1:2,idim) = sample_surf_input(shift+1:shift+2)
       END DO
    END IF
  END SUBROUTINE sample_nodes_read_input 

  SUBROUTINE add_sample_nodes(set_ixyz_sample_nodes)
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
    LOGICAL :: sanity_logic

    INTERFACE
       FUNCTION set_ixyz_sample_nodes(ixyz_w, flag)
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: flag
         INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
         INTEGER, DIMENSION (dim) :: set_ixyz_sample_nodes
       END FUNCTION set_ixyz_sample_nodes
    END INTERFACE

    IF(additional_sample_nodes_active) THEN 

      DO idim = 1,dim

        IF(sample_surfaces(1,idim) == 1) THEN 
          CALL get_ixyz_sample_nodes ( -1, idim, set_ixyz_sample_nodes, sanity_logic)
          ! that sanity_logic is true means some sampling nodes are located at a level > j_lev, then do nothing
          IF ( .NOT. sanity_logic) THEN
            !---------- include all points corresponding to all surface points specified by set_ixyz_sample_nodes ------------------
            IF( ALLOCATED(ixyz_sample_nodes) ) THEN
               DO par = 1,par_size
                  IF (nn_bnd_sample(par) /= 0) THEN
                  DO i = 1, nn_bnd_sample(par)
                     CALL DB_get_proc_by_coordinates(ixyz_sample_nodes(i,1:dim,par), j_mx, cproc)
                     !CALL CPU_TIME(tmp1)
                     IF (cproc == par_rank) THEN
                       !CALL DB_add_node( ixyz_sample_nodes(i,1:dim,par), j_mx, ierr, c_pointer, idp(pos_adj), end_list )
                       CALL DB_add_node( ixyz_sample_nodes(i,1:dim,par), j_mx, ierr, c_pointer, idp(pos_adj), beg_list )
                     END IF ! cproc
                  END DO ! i
                  END IF ! nn_bnd
               END DO !par
            END IF
          END IF ! sanity_logic
        END IF

        IF(sample_surfaces(2,idim) == 1) THEN 
          CALL get_ixyz_sample_nodes (  1, idim, set_ixyz_sample_nodes, sanity_logic)
          ! that sanity_logic is true means some sampling nodes are located at a level > j_lev, then do nothing
          IF ( .NOT. sanity_logic) THEN
            !---------- include all points corresponding to all surface points specified by set_ixyz_sample_nodes ------------------
            IF( ALLOCATED(ixyz_sample_nodes) ) THEN
               DO par = 1,par_size
                  IF (nn_bnd_sample(par) /= 0) THEN
                  DO i = 1, nn_bnd_sample(par)
                     CALL DB_get_proc_by_coordinates(ixyz_sample_nodes(i,1:dim,par), j_mx, cproc)
                     !CALL CPU_TIME(tmp1)
                     IF (cproc == par_rank) THEN
                       !CALL DB_add_node( ixyz_sample_nodes(i,1:dim,par), j_mx, ierr, c_pointer, idp(pos_adj), end_list )
                       CALL DB_add_node( ixyz_sample_nodes(i,1:dim,par), j_mx, ierr, c_pointer, idp(pos_adj), beg_list )
                     END IF ! cproc
                  END DO ! i
                  END IF ! nn_bnd
               END DO !par
            END IF
          END IF ! sanity_logic
        END IF

      END DO ! idim

    END IF ! additional_sample_nodes_active
  END SUBROUTINE add_sample_nodes

  SUBROUTINE get_ixyz_sample_nodes(flag, surf_dir, set_ixyz_sample_nodes, sanity_logic)
    USE wlt_vars
    USE db_tree
    USE db_tree_vars        ! pointer_pr
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: flag, surf_dir
    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, jj, lxyz, lxyz_g, ixyz_level(dim), step
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    INTEGER, ALLOCATABLE, DIMENSION(:,:)         :: ixyz_sample_nodes_l
    INTEGER, DIMENSION(1:dim)                    :: ixyz_w
    INTEGER :: ii, ii_bnd, nn_bnd_max

    INTEGER, ALLOCATABLE,   DIMENSION(:) :: ixyz_sample_nodes_1d ! 1d reshapee of ixyz_sample_nodes
    REAL (pr) :: tmp1, tmp2

    LOGICAL :: sanity_logic

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    INTERFACE
       FUNCTION set_ixyz_sample_nodes(ixyz_w, flag)
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: flag
         INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
         INTEGER, DIMENSION (dim) :: set_ixyz_sample_nodes
       END FUNCTION set_ixyz_sample_nodes
    END INTERFACE

    sanity_logic = .FALSE.

    ii_bnd = 0
        DO j = 1, j_lev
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
                        CALL DB_get_next_type_level_node(par_rank,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                        c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                        !i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                        CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_w(1:dim) )

                        ii_bnd = ii_bnd + 1                                                                                
                        CALL DB_get_next_type_level_node (c_pointer)
#endif
                     END DO

                  END IF
               END DO
             END IF
           END DO
        END DO

    IF(ALLOCATED(ixyz_sample_nodes_l)) DEALLOCATE(ixyz_sample_nodes_l)
    ALLOCATE(ixyz_sample_nodes_l(ii_bnd,dim))

    ii_bnd = 0
    ixyz_sample_nodes_l = 0
    lxyz_g = 0

        DO j = 1, j_lev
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
                        ixyz_sample_nodes_l(ii_bnd, 1:dim) = set_ixyz_sample_nodes(ixyz_w(1:dim), flag) !set indices of the point corresponding to the surface point ixyz_w

                        ixyz_level = 0
                        DO idim = 1,dim
                          DO jj = j_mx,1,-1
                             step = 2**(j_mx-jj)
                             IF(MOD(ixyz_sample_nodes_l(ii_bnd,idim),step) == 0) ixyz_level(idim) = jj
                          END DO
                        END DO
                        lxyz = MAXVAL(ixyz_level(1:dim))
                        IF(lxyz .GT. lxyz_g) lxyz_g = lxyz

                        CALL DB_get_next_type_level_node(par_rank,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                        c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                        !i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                        CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_w(1:dim) )

                        ii_bnd = ii_bnd + 1                                                                                
                        ixyz_sample_nodes_l(ii_bnd, 1:dim) = set_ixyz_sample_nodes(ixyz_w(1:dim), flag) !set indices of the point corresponding to the surface point ixyz_w

                        ixyz_level = 0
                        DO idim = 1,dim
                          DO jj = j_mx,1,-1
                             step = 2**(j_mx-jj)
                             IF(MOD(ixyz_sample_nodes_l(ii_bnd,idim),step) == 0) ixyz_level(idim) = jj
                          END DO
                        END DO
                        lxyz = MAXVAL(ixyz_level(1:dim))
                        IF(lxyz .GT. lxyz_g) lxyz_g = lxyz

                        CALL DB_get_next_type_level_node (c_pointer)
#endif
                     END DO

                  END IF
               END DO
             END IF
           END DO
        END DO

    IF(lxyz_g .GT. j_lev) THEN
      sanity_logic = .TRUE.
    END IF
    CALL parallel_global_sum( LOGICALOR=sanity_logic )

    ! that sanity_logic is true means some sampling nodes are located at a level > j_lev, then do nothing
    IF(.NOT. sanity_logic) THEN

    ! nn_bnd_sample: see decleration on the top
    IF(ALLOCATED(nn_bnd_sample)) DEALLOCATE(nn_bnd_sample)
    ALLOCATE(nn_bnd_sample(par_size))
    nn_bnd_sample = 0
    nn_bnd_sample(par_rank+1) = ii_bnd
    CALL parallel_vector_sum( INTEGER=nn_bnd_sample, LENGTH=par_size )
    nn_bnd_max = MAXVAL(nn_bnd_sample(1:par_size))
    !IF(par_rank .EQ. 0) WRITE(*, '(A, I16)'), 'In adapt_grid, total wall points at a surface ', SUM(nn_bnd_sample(:))
    
    ! ixyz_sample_nodes: see decleration on the top
    IF(ALLOCATED(ixyz_sample_nodes)) DEALLOCATE(ixyz_sample_nodes)
    ALLOCATE(ixyz_sample_nodes(1:nn_bnd_max,1:dim,1:par_size))
    ixyz_sample_nodes = 0
    IF(ALLOCATED(ixyz_sample_nodes_1d)) DEALLOCATE(ixyz_sample_nodes_1d)
    ALLOCATE(ixyz_sample_nodes_1d(nn_bnd_max*dim*par_size))
    ixyz_sample_nodes_1d = 0

    IF(nn_bnd_sample(par_rank+1) /= 0) THEN ! a processor with surface points
      ixyz_sample_nodes(1:nn_bnd_sample(par_rank+1),1:dim,par_rank+1) = ixyz_sample_nodes_l(1:nn_bnd_sample(par_rank+1),1:dim)
    END IF 
    ixyz_sample_nodes_1d = RESHAPE(ixyz_sample_nodes,    (/nn_bnd_max*dim*par_size/))
    CALL parallel_vector_sum( INTEGER=ixyz_sample_nodes_1d(:), LENGTH=nn_bnd_max*dim*par_size)
    ixyz_sample_nodes    = RESHAPE(ixyz_sample_nodes_1d, (/nn_bnd_max,dim,par_size/))

    END IF ! sanity_logic

  END SUBROUTINE get_ixyz_sample_nodes

END MODULE additional_sample_nodes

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
