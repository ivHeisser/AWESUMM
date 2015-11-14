MODULE freundBC
  USE precision
  USE wlt_trns_vars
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

  PRIVATE :: & 
    calc_boundary_support

  LOGICAL, PROTECTED :: use_freund_damping, use_freund_convect

  REAL (pr), DIMENSION(2,3), PRIVATE :: &
    zone_thickness

  REAL (pr), PRIVATE :: &
    coeff_damping, &    ! Damping coefficients (1/timescale) for min/max, direction, variable
    coeff_convect       ! Convective coefficients (nondimensional velocity) for min/max, direction, variable


CONTAINS

  SUBROUTINE  freund_read_input()
    USE input_file_reader
    USE error_handling
    IMPLICIT NONE
    REAL (pr), DIMENSION(2*dim) :: zone_input  ! Temporary storage for parsing inputting zone thickness
    INTEGER :: idim, shift

    call input_logical ('use_freund_damping',use_freund_damping,'stop', 'use_freund_damping: use Freund zone damping')
    call input_logical ('use_freund_convect',use_freund_convect,'stop', 'use_freund_convect: use Freund zone convection')
   
    IF ( use_freund_damping .OR. use_freund_convect ) THEN
      call input_real_vector ('zone_thickness',zone_input(1:2*dim),2*dim,'stop',' zone_thickness: Freund zone thickness (xmin,xmax,ymin etc.)')
      zone_thickness = 0.0_pr
      PRINT *, 'zone_thickness'
      DO idim = 1,dim
        shift = (idim - 1)*2
        zone_thickness(1:2,idim) = zone_input(shift+1:shift+2)
print *, zone_thickness(1:2,idim)
      END DO
    END IF


    IF ( use_freund_damping ) THEN 
      call input_real('coeff_damping',coeff_damping,'stop',' coeff_damping: damping coefficient for Freund BC')
    END IF

    IF ( use_freund_convect ) THEN
      call input_real('coeff_convect',coeff_convect,'stop',' coeff_convect: convective coefficient for Freund BC')
    END IF

  END SUBROUTINE  freund_read_input

  SUBROUTINE  freund_damping_rhs( rhs,u_integrated )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs
  END SUBROUTINE  freund_damping_rhs

  SUBROUTINE  freund_damping_Drhs( drhs,u_integrated )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs
  END SUBROUTINE  freund_damping_Drhs

  SUBROUTINE  freund_damping_Drhs_diag( drhs_diag,u_integrated )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_diag
  END SUBROUTINE  freund_damping_Drhs_diag

  SUBROUTINE  freund_convect_rhs( rhs,u_integrated )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs
  END SUBROUTINE  freund_convect_rhs

  SUBROUTINE  freund_convect_Drhs( drhs,u_integrated )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs
  END SUBROUTINE  freund_convect_Drhs

  SUBROUTINE  freund_convect_Drhs_diag( drhs_diag,u_integrated )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_diag
  END SUBROUTINE  freund_convect_Drhs_diag

  SUBROUTINE  freund_cal_cfl()
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE

    IF ( use_freund_convect ) THEN
    END IF

  END SUBROUTINE  freund_cal_cfl

  FUNCTION calc_boundary_support( direction, minmax )
    USE sizes 
    USE util_vars 
    USE wlt_vars 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: direction, minmax   ! The coordinate boundary specified by the coordinate direction (1-dim) and the min/max (1 or 2)
    REAL (pr), DIMENSION(nwlt) :: calc_boundary_support
    REAL (pr), DIMENSION(nwlt) :: distance 

    IF( zone_thickness(minmax,direction) .GT. 1.0e-10_pr ) THEN ! check if zone is active
      distance(:) = ABS( ( xyzlimits(minmax,direction) - x(:,direction) ) / zone_thickness(minmax,direction) )  ! distance from the boundary edge, normalized and unsigned

      WHERE( distance(:) .LE. 1.0_pr )
        calc_boundary_support(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
      ELSEWHERE
        calc_boundary_support(:) = 0.0_pr
      END WHERE
      calc_boundary_support(:) = calc_boundary_support(:) * SIGN( 1.0, zone_thickness(minmax,direction) )   ! Signed by inflow/outflow 
    ELSE
      calc_boundary_support(:) = 0.0_pr
    END IF

  END FUNCTION calc_boundary_support

END MODULE freundBC
