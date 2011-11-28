! This module is designed to include additional variables 
MODULE additional_nodes
  USE precision
  USE debug_vars
  USE wlt_vars
  USE parallel
  PUBLIC
  INTEGER :: j_additional_nodes, n_additional_nodes
  INTEGER, DIMENSION(:,:), ALLOCATABLE :: ixyz_additional_nodes
  LOGICAL :: additional_nodes_active, additional_nodes_initialized
  INTEGER :: n_additional_patches
  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: x_additional_vec  
  INTEGER, DIMENSION(:), ALLOCATABLE :: n_patch
  INTEGER, DIMENSION(:,:), ALLOCATABLE:: i_patch
  
  PUBLIC :: initialize_additional_nodes, &
       add_additional_nodes,             &
       free_additional_nodes
  
CONTAINS

  !
  ! Add additional grid points (nodes) specified by user 
  !
  ! additional_points(n_nodes, ixyz_nodes)
  SUBROUTINE initialize_additional_nodes
    IMPLICIT NONE
    INTEGER :: i, ip

    additional_nodes_initialized = .FALSE.
    !----------------- points hardwired here, in future release will be input parameters
    ! 2D case only
    IF( additional_nodes_active ) THEN
       IF (ALLOCATED(n_patch)) DEALLOCATE (n_patch)
       IF (ALLOCATED(i_patch)) DEALLOCATE (i_patch)
       ALLOCATE(n_patch(n_additional_patches),i_patch(1:dim,n_additional_patches))
!!$       x_additional_vec(:,1) = (/-1.,2.,2.,1.,1.,-1./) 
!!$       x_additional_vec(:,2) = (/-2.,-2.,0.,0.,1.,1./) 
       !-------------- sanity check
       DO i = 1, n_additional_patches
          ip = MOD(i,n_additional_patches) +1
          IF( COUNT(x_additional_vec(ip,1:dim) == x_additional_vec(i,1:dim)) /= 1 ) THEN
             PRINT *, 'ERROR: patch is not aligned with principal axes'
             STOP
          END IF
       END DO
       additional_nodes_initialized = .TRUE.
    END IF

  END SUBROUTINE initialize_additional_nodes
    
  SUBROUTINE add_additional_nodes ( j_out )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_out
    INTEGER :: i, ip, k, l, idim, step, nxyz_out(1:dim)
    INTEGER :: ONE(1:dim)
    

!!$    PRINT *,'add_additional_nodes: j_out=',j_out

    step = MAX(1,2**(j_out-j_additional_nodes))

    IF( (.NOT. additional_nodes_initialized) .AND. j_out > j_additional_nodes  ) THEN
       additional_nodes_initialized = .TRUE. 
    END IF
 
    IF( additional_nodes_initialized ) THEN
       !you create points on the nearest j_out level
       !calculate new n_additional_nodes
       ONE = 1
       nxyz_out(1:dim) = mxyz(1:dim) * 2**(j_out -1)
       DO i = 1, n_additional_patches
          DO idim = 1, dim
             i_patch(idim,i) = (MINLOC( ABS(xx(0:nxyz_out(idim):step,idim) - x_additional_vec(i,idim)), DIM = 1  ) - 1 )
!!$             PRINT *,  i_patch(idim,i), size(xx(:,1)), size(xx(:,2)), nxyz_out
          END DO
       END DO
       DO i = 1, n_additional_patches
          ip = MOD(i,n_additional_patches)  +1
          !finds locaton of nodes on the mesh closest to pathc nodes
          DO idim = 1,dim !this finds direction which patch is parallel to 
             IF(x_additional_vec(ip,idim) /= x_additional_vec(i,idim) ) EXIT !direction  axes || to patch
          END DO
          !finds the length of the patch on MIN(j_out,j_additional_nodes)
          n_patch(i) = ABS( i_patch(idim,ip) - i_patch(idim,i) ) 
       END DO
       n_additional_nodes = SUM(N_patch(1:n_additional_patches))
       IF(ALLOCATED(ixyz_additional_nodes)) DEALLOCATE(ixyz_additional_nodes)
       ALLOCATE(ixyz_additional_nodes(1:dim,n_additional_nodes))

       
       l = 0
       DO i = 1, n_additional_patches
          ip = MOD(i,n_additional_patches)+1
          DO k = 1, n_patch(i)
             l = l+1
             ! cooridiantes on level MIN(j_additional_nodes, j_out) 
             ixyz_additional_nodes(1:dim,l) = i_patch(1:dim,i) +   &
                  REAL(k-1,pr) * SIGN(ONE,i_patch(1:dim,ip) - i_patch(1:dim,i) ) &
                  * MIN(ONE,ABS(i_patch(1:dim,ip) - i_patch(1:dim,i)) ) 
          END DO
       END DO
    END IF
    ixyz_additional_nodes(1:dim,1:n_additional_nodes) = step * ixyz_additional_nodes(1:dim,1:n_additional_nodes)

!!$       PRINT *, 'patches:',n_additional_patches, n_patch
!!$       PRINT *, 'additional_nodes:',l
       !    PRINT *, ixyz_additional_nodes(1:dim,1:n_additional_nodes)
       !PAUSE

  END SUBROUTINE add_additional_nodes



  ! release memory used in the module
  SUBROUTINE free_additional_nodes
    IMPLICIT NONE
    
    IF (ALLOCATED(n_patch)) DEALLOCATE(n_patch)                                ! initialize_additional_nodes
    IF (ALLOCATED(i_patch)) DEALLOCATE(i_patch)                                ! initialize_additional_nodes
    IF (ALLOCATED(ixyz_additional_nodes)) DEALLOCATE(ixyz_additional_nodes)    ! add_additional_nodes
    IF (ALLOCATED(x_additional_vec)) DEALLOCATE(x_additional_vec)              ! read_input
    
  END SUBROUTINE free_additional_nodes


END MODULE additional_nodes
