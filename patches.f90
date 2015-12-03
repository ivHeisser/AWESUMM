! Patches are groups of indices that are created and stored by the user
! This is a clean approach, often for defining BCs

MODULE patches
  USE precision
  IMPLICIT NONE

  PUBLIC :: &
    setup_patches, &  ! Setup the patches module
    set_patch, &      ! Set an array of points as a patch
    get_patch, &      ! Function that returns the indices belonging to a patch
    get_patch_size    ! Function that returns the number of points in a patch

  ! Private storage for the patches
  TYPE, PRIVATE :: PATCH
    INTEGER, DIMENSION(:), ALLOCATABLE :: indices
    INTEGER :: n_points
  END TYPE PATCH
    
  TYPE(PATCH), DIMENSION(:), ALLOCATABLE, PRIVATE :: patches_array
  INTEGER, PRIVATE :: n_patches = 0

CONTAINS

  ! Setup the number of patches
  SUBROUTINE setup_patches( n_patch_in ) 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_patch_in
    INTEGER :: i

    IF( ALLOCATED(patches_array) ) THEN 
      DO i = 1,n_patches
        IF(ALLOCATED(patches_array(i)%indices)) DEALLOCATE(patches_array(i)%indices)
      END DO
      DEALLOCATE( patches_array ) 
      n_patches = 0
    END IF


    ALLOCATE( patches_array(1:n_patch_in) )
    n_patches = n_patch_in
    DO i = 1,n_patches
      patches_array(i)%n_points = 0
    END DO

  END SUBROUTINE setup_patches

  ! Set a group of indices as a patch 
  ! indices_in: array of indices for this patch 
  ! npts_in: number of points in the patch
  ! n_patch: patch number
  SUBROUTINE set_patch( indices_in, npts_in, n_patch )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npts_in, n_patch
    INTEGER, DIMENSION(npts_in), INTENT(IN) :: indices_in 
     
    IF( ALLOCATED( patches_array(n_patch)%indices ) ) DEALLOCATE( patches_array(n_patch)%indices )
    ALLOCATE( patches_array(n_patch)%indices(1:npts_in) )
    patches_array(n_patch)%n_points = npts_in
    patches_array(n_patch)%indices(1:npts_in) = indices_in(1:npts_in)

  END SUBROUTINE set_patch

  ! Get the indices that have been stored for a particular patch  
  PURE FUNCTION get_patch( n_patch )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_patch
    INTEGER, DIMENSION(1:patches_array(n_patch)%n_points) :: get_patch 

    !get_patch(1:npts_in) = patches_array(n_patch)%indices(1:npts_in)
    get_patch = patches_array(n_patch)%indices(1:patches_array(n_patch)%n_points)

  END FUNCTION get_patch

  ! Get the size of a patch
  PURE FUNCTION get_patch_size( n_patch )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_patch
    INTEGER :: get_patch_size

    get_patch_size = patches_array(n_patch)%n_points

  END FUNCTION get_patch_size

END MODULE patches

