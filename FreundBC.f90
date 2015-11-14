MODULE FreundBC
  IMPLICIT NONE

  PUBLIC :: &
    freund_read_input, &
    freund_damping_rhs, &
    freund_damping_Drhs, &
    freund_damping_Drhs_diag, &
    freund_convect_rhs, &
    freund_convect_Drhs, &
    freund_convect_Drhs_diag, &
    freund_cal_cfl

  PRIVATE :: 
    calc_boundary_support

  REAL (pr), DIMENSION(2,3), PRIVATE :: &
    zone_thickness

  REAL (pr), DIMENSION(:,:,:), ALLOCATABLE, PRIVATE :: &
    coeff_damping, &    ! Damping coefficients (1/timescale) for min/max, direction, variable
    coeff_convect       ! Convective coefficients (nondimensional velocity) for min/max, direction, variable

CONTAINS

  SUBROUTINE  freund_read_input()
    IMPLICIT NONE
  END SUBROUTINE  freund_read_input

  SUBROUTINE  freund_damping_rhs()
    IMPLICIT NONE
  END SUBROUTINE  freund_damping_rhs

  SUBROUTINE  freund_damping_Drhs()
    IMPLICIT NONE
  END SUBROUTINE  freund_damping_Drhs

  SUBROUTINE  freund_damping_Drhs_diag()
    IMPLICIT NONE
  END SUBROUTINE  freund_damping_Drhs_diag

  SUBROUTINE  freund_convect_rhs()
    IMPLICIT NONE
  END SUBROUTINE  freund_convect_rhs

  SUBROUTINE  freund_convect_Drhs()
    IMPLICIT NONE
  END SUBROUTINE  freund_convect_Drhs

  SUBROUTINE  freund_convect_Drhs_diag()
    IMPLICIT NONE
  END SUBROUTINE  freund_convect_Drhs_diag

  SUBROUTINE  freund_cal_cfl()
    IMPLICIT NONE
  END SUBROUTINE  freund_cal_cfl

  FUNCTION calc_boundary_support
    IMPLICIT NONE
  END FUNCTION calc_boundary_support

END MODULE FreundBC
