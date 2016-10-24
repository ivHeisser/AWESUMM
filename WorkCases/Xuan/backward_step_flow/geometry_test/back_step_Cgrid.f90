  MODULE param_mod
  IMPLICIT NONE

  REAL (8), PARAMETER :: step_length=3.8, post_length=20.0, height=4.0 
  REAL (8), ALLOCATABLE, DIMENSION (:,:,2) :: xi, x
  REAL (8), PARAMETER :: frac=step_length/(step_length+1.0) !fractional portion of points allocated for horizontal physical boundaries on upper and lower computational boundaries

  END MODULE param_mod

  SUBROUTINE boundary_mapping(xi_bnd, x_bnd, n_horz, n_bnd, l_horz, l_vert)
    USE param_mod

    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_horz, n_bnd
    REAL (8), INTENT(IN) :: l_horz, l_vert
    REAL (8), DIMENSION(n_bnd), INTENT(IN) :: xi_bnd
    REAL (8), DIMENSION(n_bnd,2) :: x_bnd
    INTEGER :: i
    REAL (8) :: R1, R2, dR1

    R1 = MINVAL(xi_bnd(:))
    R2 = MAXVAL(xi_bnd(:))
    dR1 = (R2-R1) / (n_bnd-1)

    !x-coord of upper or lower boundary
    DO i=1,n_horz-1
      x_bnd(i,1) = -step_length + nint((xi_bnd(i)-R1)/dR1)*l_horz/(n_horz-1)
    END DO
    x_bnd(n_horz:n_bnd,1) = -step_lenth + l_horz

    !y-coord of upper or lower boundary
    x_bnd(1:n_horz,2) = l_vert
    DO i=n_horz+1,n_bnd
      x_bnd(i,2) = l_vert - nint((xi_bnd(i)-xi_bnd(n_horz))/dR1)*l_vert/(n_bnd-n_horz)
    END DO

  END SUBROUTINE boundary_mapping

