! Patches are groups of indices that are created and stored by the user
! This is a clean approach, often for defining BCs

MODULE patches
  USE precision
  IMPLICIT NONE

  PUBLIC :: &
    set_patch, &
    get_patch, &
    get_patch_size

  ! Storage for the patches of 
  INTEGER, PRIVATE :: patch_arrays

CONTAINS

  ! Set a group of indices as a patch 
  SUBROUTINE set_patch( indices_in, npts, n_patch )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npts, n_patch
    INTEGER, DIMENSION(npts), INTENT(IN) :: indices_in 

  END SUBROUTINE set_patch

  ! Get the indices that have been stored for a particular patch 
  SUBROUTINE get_patch( indices_out, n_patch )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_patch
    INTEGER, DIMENSION(npts), INTENT(IN) :: indices_in 
  END SUBROUTINE get_patch

  ! Get the number of points in a patch
  FUNCTION get_patch_size
    IMPLICIT NONE
    INTEGER :: get_patch_size 
    get_patch_size = 0
  END FUNCTION get_patch_size

END MODULE patches

