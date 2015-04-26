!*****************************************************
! A curvilinear meshing suite for structured AWCM
! grids
!*****************************************************

MODULE curvilinear_mesher
  use precision
  IMPLICIT NONE

  PUBLIC :: elliptic_mesh_generator

  ! The elliptic mesher interface
  SUBROUTINE elliptic_mesh_generator( computational_coords, physical_coords, dim_local, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: dim_local, nlocal
    REAL (pr), DIMENSION( 1:nlocal, 1:dim_local ), INTENT(IN) ::computational_coords
    REAL (pr), DIMENSION( 1:nlocal, 1:dim_local ), INTENT(OUT) :: physical_coords


  END SUBROUTINE elliptic_mesh_generator

  
END MODULE curvilinear_mesher


