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
    setup_freund, &
    freund_cal_cfl, & 
    freund_diffusion_rhs

  PRIVATE :: & 
    calc_boundary_support

  ! These arrays need to be set up if Freund zone damping is going to be used
  REAL (pr), DIMENSION(:,:,:), ALLOCATABLE, PUBLIC :: freund_damping_target
  REAL (pr), DIMENSION(:,:,:,:), ALLOCATABLE, PUBLIC :: freund_damping_target_varying
  LOGICAL, DIMENSION(:,:,:), ALLOCATABLE, PUBLIC :: freund_damping_active, freund_convect_active

  INTEGER, DIMENSION(:,:), ALLOCATABLE :: face_wall_type
  LOGICAL, PROTECTED :: use_freund_damping, use_freund_convect, use_freund_diffusion

  REAL (pr), DIMENSION(2,3), PUBLIC :: zone_thickness

  !REAL (pr), DIMENSION(:,:), ALLOCATABLE :: v_back,v_for

  REAL (pr), PRIVATE :: & 
    coeff_damping, &    ! Damping coefficients (1/timescale) for min/max, direction, variable
    coeff_convect, &       ! Convective coefficients (nondimensional velocity) for min/max, direction, variable
    coeff_diffuse
	
  REAL (pr), DIMENSION(2), PRIVATE :: & ! element 1 for min, 2 for max
    coeff_damping_vec, &    ! Damping coefficients (1/timescale) for min/max, direction, variable
    coeff_convect_vec       ! Convective coefficients (nondimensional velocity) for min/max, direction, variable

  LOGICAL, PRIVATE :: damping_target_varying,wall_normal_damping ! spatially varying damping target, T for internal flows. If F, uniform damping target and convective velocity for the far field of external flows

CONTAINS

  SUBROUTINE  freund_read_input()
    USE input_file_reader
    USE error_handling
    IMPLICIT NONE
    REAL (pr), DIMENSION(2*dim) :: zone_input  ! Temporary storage for parsing inputting zone thickness
    INTEGER :: idim, shift

    call input_logical ('use_freund_damping',use_freund_damping,'stop', 'use_freund_damping: use Freund zone damping')
    call input_logical ('use_freund_convect',use_freund_convect,'stop', 'use_freund_convect: use Freund zone convection')

    use_freund_diffusion = .FALSE.
    call input_logical ('use_freund_diffusion',use_freund_diffusion,'stop', 'use_freund_diffusion: use Freund zone diffusion')

    damping_target_varying = .FALSE. 
    call input_logical ('damping_target_varying',damping_target_varying,'default', 'damping_target_varying: spatially varying damping target, T for internal flows. If F, uniform damping target and convective velocity for the far field of external flows')

    wall_normal_damping = .FALSE. 
    call input_logical ('wall_normal_damping',wall_normal_damping,'default', 'wall_normal_damping: IF YES, then it uses a damping function close to wall to damp the convection function')
   
    IF ( use_freund_damping .OR. use_freund_convect ) THEN
      call input_real_vector ('zone_thickness',zone_input(1:2*dim),2*dim,'stop',' zone_thickness: Freund zone thickness (xmin,xmax,ymin etc.) in computational domain')
      zone_thickness = 0.0_pr
      DO idim = 1,dim
        shift = (idim - 1)*2
        zone_thickness(1:2,idim) = zone_input(shift+1:shift+2)
      END DO
    END IF

    IF ( use_freund_damping ) THEN 
      IF (.NOT. damping_target_varying) THEN
        call input_real('coeff_damping',coeff_damping,'stop',' coeff_damping: damping coefficient for Freund BC')
      ELSE
        call input_real_vector('coeff_damping_vec',coeff_damping_vec(1:2),2,'stop',' coeff_damping_vec: damping coefficient for Freund BC')
      END IF
    END IF

    IF ( use_freund_diffusion ) THEN 
        call input_real('coeff_diffuse',coeff_diffuse,'stop',' coeff_diffuse: Difffusion coefficient for Freund BC')
    END IF


    IF ( use_freund_convect ) THEN
      IF (.NOT. damping_target_varying) THEN
        call input_real('coeff_convect',coeff_convect,'stop',' coeff_convect: convective coefficient for Freund BC')
      ELSE
        call input_real_vector('coeff_convect_vec',coeff_convect_vec(1:2),2,'stop',' coeff_convect_vec: convective coefficient for Freund BC')
      END IF
    END IF

  END SUBROUTINE  freund_read_input

  ! Set up the freund zone masks and damping targets
  SUBROUTINE setup_freund()
    USE variable_mapping
    USE error_handling 
    USE sizes 
    IMPLICIT NONE

    IF( n_integrated .LE. 0 .OR. n_var .LE. 0 ) CALL error('Cannot set up freund zone, since there are no variables or integrated equations set up.  Try calling after setup_mapping')

    IF ( use_freund_damping ) THEN
      IF (.NOT. damping_target_varying) THEN
        IF( ALLOCATED(freund_damping_target) ) DEALLOCATE( freund_damping_target )
        ALLOCATE( freund_damping_target(1:2,1:dim,1:n_integrated) )
        freund_damping_target = 0.0_pr 
      END IF

      IF( ALLOCATED(freund_damping_active) ) DEALLOCATE( freund_damping_active )
      ALLOCATE( freund_damping_active(1:2,1:dim,1:n_integrated) )
      freund_damping_active = .TRUE.  
    END IF

    IF ( use_freund_convect) THEN
      IF( ALLOCATED(freund_convect_active) ) DEALLOCATE( freund_convect_active )
      ALLOCATE( freund_convect_active(1:2,1:dim,1:n_integrated) )
      freund_convect_active = .TRUE.  
    END IF

    !IF ( use_freund_diffusion) THEN 
	!IF( ALLOCATED(v_back) ) DEALLOCATE( v_back )
        !ALLOCATE( v_back(nwlt,2) )
	!IF( ALLOCATED(v_for) ) DEALLOCATE( v_for )
        !ALLOCATE( v_for(nwlt,2) )
	!CALL calc_visc_freund
    !END IF 

  END SUBROUTINE setup_freund


  ! Append damping RHS terms
  SUBROUTINE  freund_damping_rhs( rhs_loc, u_int_loc )
    USE variable_mapping
    USE sizes 
    USE error_handling
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs_loc
    REAL (pr), DIMENSION (nwlt)  :: min_zone, max_zone
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol

    IF ( use_freund_damping ) THEN
      tol = 1.0e-8  ! for determining inflow, outflow, off
      DO idim = 1,dim
         min_zone = calc_boundary_support( 1, idim, 0 )
         max_zone = calc_boundary_support( 2, idim, 0 )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF (.NOT. damping_target_varying) THEN
              IF( freund_damping_active(1,idim,ie) .AND. ABS(zone_thickness(1,idim)) .GT. tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_damping*( min_zone(:) * ( u_int_loc(:,ie) - freund_damping_target(1,idim,ie) ) ) 
              IF( freund_damping_active(2,idim,ie) .AND. ABS(zone_thickness(2,idim)) .GT. tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_damping*( max_zone(:) * ( u_int_loc(:,ie) - freund_damping_target(2,idim,ie) ) ) 
            ELSE
              IF( freund_damping_active(1,idim,ie) .AND. ABS(zone_thickness(1,idim)) .GT. tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_damping_vec(1)*( min_zone(:) * ( u_int_loc(:,ie) - freund_damping_target_varying(1:nwlt,1,idim,ie) ) ) 
              IF( freund_damping_active(2,idim,ie) .AND. ABS(zone_thickness(2,idim)) .GT. tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_damping_vec(2)*( max_zone(:) * ( u_int_loc(:,ie) - freund_damping_target_varying(1:nwlt,2,idim,ie) ) ) 
              !IF (idim == 1) THEN
              !  IF(par_rank == 0) PRINT *, 'ie = ', ie
              !  CALL print_extrema(freund_damping_target(1:nwlt,1,idim,ie), nwlt, 'freund target')
              !END IF
            END IF
         END DO
      END DO
    END IF

  END SUBROUTINE  freund_damping_rhs

  ! Append damping DRHS terms
  SUBROUTINE  freund_damping_Drhs( drhs_loc, u_p_loc, u_prev_loc )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_p_loc, u_prev_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_loc
    REAL (pr), DIMENSION (nwlt)  :: min_zone, max_zone
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol

    IF ( use_freund_damping ) THEN
      tol = 1.0e-8  ! for determining inflow, outflow, off
      DO idim = 1,dim
         min_zone = calc_boundary_support( 1, idim, 0 )
         max_zone = calc_boundary_support( 2, idim, 0 )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF (.NOT. damping_target_varying) THEN
              IF( freund_damping_active(1,idim,ie) .AND. ABS(zone_thickness(1,idim)) .GT. tol ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_damping*u_p_loc(:,ie) * min_zone(:) 
              IF( freund_damping_active(2,idim,ie) .AND. ABS(zone_thickness(2,idim)) .GT. tol ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_damping*u_p_loc(:,ie) * max_zone(:)
            ELSE
              IF( freund_damping_active(1,idim,ie) .AND. ABS(zone_thickness(1,idim)) .GT. tol  ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_damping_vec(1)*u_p_loc(:,ie) * min_zone(:) 
              IF( freund_damping_active(2,idim,ie) .AND. ABS(zone_thickness(2,idim)) .GT. tol  ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_damping_vec(2)*u_p_loc(:,ie) * max_zone(:)
            END IF
         END DO
      END DO
    END IF

  END SUBROUTINE  freund_damping_Drhs

  ! Append damping DRHS diagonal terms
  SUBROUTINE  freund_damping_Drhs_diag( drhs_diag_loc, u_prev_loc )
    USE variable_mapping
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_prev_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_diag_loc
    REAL (pr), DIMENSION (nwlt)  :: min_zone, max_zone
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol
  
    IF ( use_freund_damping ) THEN
      tol = 1.0e-8  ! for determining inflow, outflow, off
      DO idim = 1,dim
         min_zone = calc_boundary_support( 1, idim, 0 )
         max_zone = calc_boundary_support( 2, idim, 0 )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt   
            IF (.NOT. damping_target_varying) THEN
              IF( freund_damping_active(1,idim,ie) .AND. ABS(zone_thickness(1,idim)) .GT. tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_damping * min_zone(:)
              IF( freund_damping_active(2,idim,ie) .AND. ABS(zone_thickness(2,idim)) .GT. tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_damping * max_zone(:) 
            ELSE 
              IF( freund_damping_active(1,idim,ie) .AND. ABS(zone_thickness(1,idim)) .GT. tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_damping_vec(1) * min_zone(:)
              IF( freund_damping_active(2,idim,ie) .AND. ABS(zone_thickness(2,idim)) .GT. tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_damping_vec(2) * max_zone(:) 
            END IF
         END DO
      END DO
    END IF

  END SUBROUTINE  freund_damping_Drhs_diag

  SUBROUTINE  freund_convect_rhs( rhs_loc,u_int_loc, j_loc)
    USE variable_mapping
    USE wlt_trns_mod
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs_loc
    INTEGER, INTENT(IN) :: j_loc

    REAL (pr), DIMENSION (nwlt)  :: zone
    REAL (pr), DIMENSION (n_integrated,nwlt,dim) :: duF, duB, d2u 
    INTEGER :: mymeth_backward, mymeth_forward 
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol

    IF ( use_freund_damping ) THEN
      tol = 1.0e-8  ! for determining inflow, outflow, off

      ! Take rectilinear derivative forward and backwards
       mymeth_backward = LOW_ORDER + BIASING_BACKWARD  ! Min inflow, and max outflow
       mymeth_forward  = LOW_ORDER + BIASING_FORWARD   ! Max outflow, and min inflow

      IF (.NOT. damping_target_varying) THEN
         CALL c_diff_fast( u_int_loc , duB, d2u, j_loc, nwlt, mymeth_backward, 10, n_integrated, 1, n_integrated, FORCE_RECTILINEAR=.TRUE.)
         CALL c_diff_fast( u_int_loc, duF, d2u, j_loc, nwlt, mymeth_forward, 10, n_integrated, 1, n_integrated, FORCE_RECTILINEAR=.TRUE.)
      ELSE
         CALL c_diff_fast( u_int_loc - freund_damping_target_varying(1:nwlt,1,1,1:n_integrated), duB, d2u, j_loc, nwlt, mymeth_backward, 10, n_integrated, 1, n_integrated ,FORCE_RECTILINEAR=.TRUE.)
         CALL c_diff_fast( u_int_loc, duF, d2u, j_loc, nwlt, mymeth_forward, 10, n_integrated, 1, n_integrated ,FORCE_RECTILINEAR=.TRUE.)
      END IF

      ! do all min boundary zones
      DO idim = 1,dim
         zone = calc_boundary_support( 1, idim, 0 )! * SIGN( 1.0_pr, zone_thickness(1, idim) )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF( freund_convect_active(1,idim,ie) ) THEN 
               IF (.NOT. damping_target_varying) THEN
                  IF( zone_thickness(1, idim) .LT. -tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_convect*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, inflow
                  IF( zone_thickness(1, idim) .GT. tol )  rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) + coeff_convect*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, outflow
               ELSE
                  IF(.NOT. wall_normal_damping) THEN			
                     IF( zone_thickness(1, idim) .LT. -tol) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt)  - coeff_convect_vec(1)*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, inflow
                     IF( zone_thickness(1, idim) .GT. tol )  rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) + coeff_convect_vec(1)*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, outflow
                  ELSE !! THIS IS ONLY TO DAMP THE INFLOW CONVECTION CLOSE TO WALL
                     IF( zone_thickness(1, idim) .LT. -tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - freund_damping_target_varying(1:nwlt,1,1,2)*coeff_convect_vec(1)*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, inflow
                     IF( zone_thickness(1, idim) .GT. tol )  rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) + freund_damping_target_varying(1:nwlt,1,1,2)*coeff_convect_vec(1)*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, outflow
                  END IF
               END IF
            END IF
         END DO
      END DO
      
      ! do all max boundary zones
      DO idim = 1,dim
         zone = calc_boundary_support( 2, idim, 0 ) !* SIGN( 1.0_pr, zone_thickness(2, idim) )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF( freund_convect_active(2,idim,ie) ) THEN 
              IF (.NOT. damping_target_varying) THEN
                IF( zone_thickness(2, idim) .GT. tol )  rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_convect*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, outflow
                IF( zone_thickness(2, idim) .LT. -tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) + coeff_convect*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, inflow
              ELSE 
                IF( zone_thickness(2, idim) .GT. tol  )  rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) - coeff_convect_vec(2)*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, outflow
                IF( zone_thickness(2, idim) .LT. -tol ) rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) + coeff_convect_vec(2)*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, inflow
              END IF
            END IF
         END DO
      END DO

    END IF

  END SUBROUTINE  freund_convect_rhs

  SUBROUTINE  freund_convect_Drhs( drhs_loc, u_p_loc, u_prev_loc, j_loc )
    USE variable_mapping
    USE wlt_trns_mod
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_p_loc, u_prev_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_loc
    INTEGER, INTENT(IN) :: j_loc

    REAL (pr), DIMENSION (nwlt)  :: zone
    REAL (pr), DIMENSION (n_integrated,nwlt,dim) :: duF, duB, d2u 
    INTEGER :: mymeth_backward, mymeth_forward 
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol

    IF ( use_freund_damping ) THEN
      tol = 1.0e-8  ! for determining inflow, outflow, off

      ! Take rectilinear derivative forward and backwards
       mymeth_backward = LOW_ORDER + BIASING_BACKWARD  ! Min inflow, and max outflow
       mymeth_forward  = LOW_ORDER + BIASING_FORWARD   ! Max outflow, and min inflow

      ! ERIC: check convect mask (directional and by variable)? 
      IF (.NOT. damping_target_varying) THEN
        CALL c_diff_fast( u_p_loc, duB, d2u, j_loc, nwlt, mymeth_backward, 10, n_integrated, 1, n_integrated, FORCE_RECTILINEAR=.TRUE.)
        CALL c_diff_fast( u_p_loc, duF, d2u, j_loc, nwlt, mymeth_forward, 10, n_integrated, 1, n_integrated, FORCE_RECTILINEAR=.TRUE.)
      ELSE
        CALL c_diff_fast( u_p_loc, duB, d2u, j_loc, nwlt, mymeth_backward, 10, n_integrated, 1, n_integrated ,FORCE_RECTILINEAR=.TRUE.)
        CALL c_diff_fast( u_p_loc, duF, d2u, j_loc, nwlt, mymeth_forward, 10, n_integrated, 1, n_integrated ,FORCE_RECTILINEAR=.TRUE.)
      END IF

      ! do all min boundary zones
      DO idim = 1,dim
         zone = calc_boundary_support( 1, idim, 0 ) !* SIGN( 1.0_pr, zone_thickness(1, idim) )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF( freund_convect_active(1,idim,ie) ) THEN 
              IF (.NOT. damping_target_varying) THEN
                IF( zone_thickness(1, idim) .LT. -tol ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_convect*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, inflow
                IF( zone_thickness(1, idim) .GT. tol )  drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) + coeff_convect*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, outflow
              ELSE
		IF(.NOT. wall_normal_damping) THEN			
	           IF( zone_thickness(1, idim) .LT. -tol) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) -  coeff_convect_vec(1)*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, inflow
	           IF( zone_thickness(1, idim) .GT. tol )  drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) + coeff_convect_vec(1)*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, outflow
		ELSE
		   IF( zone_thickness(1, idim) .LT. -tol ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - freund_damping_target_varying(1:nwlt,1,1,2)*coeff_convect_vec(1)*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, inflow
	           IF( zone_thickness(1, idim) .GT. tol )  drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) + freund_damping_target_varying(1:nwlt,1,1,2)*coeff_convect_vec(1)*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, outflow
		END IF	
              END IF
            END IF
         END DO
      END DO

      ! do all max boundary zones
      DO idim = 1,dim
         zone = calc_boundary_support( 2, idim ,0 ) !* SIGN( 1.0_pr, zone_thickness(2, idim) )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF( freund_convect_active(2,idim,ie) ) THEN 
              IF (.NOT. damping_target_varying) THEN
                IF( zone_thickness(2, idim) .GT. tol )  drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_convect*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, outflow
                IF( zone_thickness(2, idim) .LT. -tol ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) + coeff_convect*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, inflow
              ELSE
                IF( zone_thickness(2, idim) .GT. tol  )  drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) - coeff_convect_vec(2)*zone(:) * duB(ie,:,idim) ! Right pointing characteristic, outflow
                IF( zone_thickness(2, idim) .LT. -tol ) drhs_loc(shift+1:shift+nwlt) = drhs_loc(shift+1:shift+nwlt) + coeff_convect_vec(2)*zone(:) * duF(ie,:,idim) ! Left pointing characteristic, inflow
              END IF
            END IF
         END DO
      END DO

    END IF

  END SUBROUTINE  freund_convect_Drhs

  SUBROUTINE  freund_convect_Drhs_diag( drhs_diag_loc, u_prev_loc, j_loc )
    USE variable_mapping
    USE wlt_trns_mod
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_prev_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_diag_loc
    INTEGER, INTENT(IN) :: j_loc

    REAL (pr), DIMENSION (nwlt)  :: zone
    REAL (pr), DIMENSION (nwlt,dim) :: duF, duB, d2u 
    INTEGER :: mymeth_backward, mymeth_forward 
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol

    IF ( use_freund_damping ) THEN
      tol = 1.0e-8  ! for determining inflow, outflow, off

      ! Take rectilinear derivative forward and backwards
       mymeth_backward = LOW_ORDER + BIASING_BACKWARD  ! Min inflow, and max outflow
       mymeth_forward  = LOW_ORDER + BIASING_FORWARD   ! Max outflow, and min inflow

      ! ERIC: check convect mask (directional and by variable)? 
      IF (.NOT. damping_target_varying) THEN
        CALL c_diff_diag( duB, d2u, j_loc, nwlt, mymeth_backward, mymeth_backward, 10, FORCE_RECTILINEAR=.TRUE.)
        CALL c_diff_diag( duF, d2u, j_loc, nwlt, mymeth_forward, mymeth_forward, 10, FORCE_RECTILINEAR=.TRUE.)
      ELSE
        CALL c_diff_diag( duB, d2u, j_loc, nwlt, mymeth_backward, mymeth_backward, 10, FORCE_RECTILINEAR=.TRUE.)
        CALL c_diff_diag( duF, d2u, j_loc, nwlt, mymeth_forward, mymeth_forward, 10,FORCE_RECTILINEAR=.TRUE.)
      END IF

      ! do all min boundary zones
      DO idim = 1,dim
         zone = calc_boundary_support( 1, idim, 0) !* SIGN( 1.0_pr, zone_thickness(1, idim) )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF( freund_convect_active(1,idim,ie) ) THEN 
              IF (.NOT. damping_target_varying) THEN
                IF( zone_thickness(1, idim) .LT. -tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_convect*zone(:) * duB(:,idim) ! Right pointing characteristic, inflow
                IF( zone_thickness(1, idim) .GT. tol )  drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) + coeff_convect*zone(:) * duF(:,idim) ! Left pointing characteristic, outflow
              ELSE
		IF(.NOT. wall_normal_damping ) THEN
                   IF( zone_thickness(1, idim) .LT. -tol) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt)  - coeff_convect_vec(1)*zone(:) * duB(:,idim) ! Right pointing characteristic, inflow
                   IF( zone_thickness(1, idim) .GT. tol )  drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) + coeff_convect_vec(1)*zone(:) * duF(:,idim) ! Left pointing characteristic, outflow
		ELSE
		   IF( zone_thickness(1, idim) .LT. -tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - freund_damping_target_varying(1:nwlt,1,1,2)*coeff_convect_vec(1)*zone(:) * duB(:,idim) ! Right pointing characteristic, inflow
                   IF( zone_thickness(1, idim) .GT. tol )  drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) + freund_damping_target_varying(1:nwlt,1,1,2)*coeff_convect_vec(1)*zone(:) * duF(:,idim) ! Left pointing characteristic, outflow
		END IF	
              END IF
            END IF
         END DO
      END DO

      ! do all max boundary zones
      DO idim = 1,dim
         zone = calc_boundary_support( 2, idim, 0 ) !* SIGN( 1.0_pr, zone_thickness(2, idim) )
         DO ie=1, n_integrated
            shift = (ie-1)*nwlt
            IF( freund_convect_active(2,idim,ie) ) THEN 
              IF (.NOT. damping_target_varying) THEN
                IF( zone_thickness(2, idim) .GT. tol )  drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_convect*zone(:) * duB(:,idim) ! Right pointing characteristic, outflow
                IF( zone_thickness(2, idim) .LT. -tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) + coeff_convect*zone(:) * duF(:,idim) ! Left pointing characteristic, inflow
              ELSE
                IF( zone_thickness(2, idim) .GT. tol  )  drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) - coeff_convect_vec(2)*zone(:) * duB(:,idim) ! Right pointing characteristic, outflow
                IF( zone_thickness(2, idim) .LT. -tol ) drhs_diag_loc(shift+1:shift+nwlt) = drhs_diag_loc(shift+1:shift+nwlt) + coeff_convect_vec(2)*zone(:) * duF(:,idim) ! Left pointing characteristic, inflow
              END IF
            END IF
         END DO
      END DO
    END IF

  END SUBROUTINE  freund_convect_Drhs_diag


  SUBROUTINE freund_diffusion_rhs( rhs_loc,u_int_loc, j_loc)
	
    USE variable_mapping
    USE wlt_trns_mod
    USE sizes 
    USE wlt_vars
    USE wlt_trns_vars
    USE wlt_trns_util_mod

    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs_loc
    INTEGER, INTENT(IN) :: j_loc

    REAL (pr), DIMENSION (nwlt)  :: min_zone,max_zone,vMask,phiTemp
    REAL (pr), DIMENSION (nwlt,2)  :: v_for,v_back
    REAL (pr), DIMENSION (n_integrated,nwlt,dim) :: duF, duB, d2u 
    INTEGER :: mymeth_backward, mymeth_forward 
    INTEGER :: idim, ie, shift
    REAL (pr) :: tol = 1.0e-8, Ma=0.3_pr

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    min_zone = calc_boundary_support( 1, 1 ,0)
    max_zone = calc_boundary_support( 2, 1 ,0)

    !! Scale the mask for dissipation term with C_nu/2/Ma
    min_zone(:) = 0.5_pr*coeff_diffuse/Ma*min_zone(:)
    max_zone(:) = 0.5_pr*coeff_diffuse/Ma*max_zone(:)

    !! forward/backward fluxes for min zone shifted in X direction only
    !! shift_by_dim (phiFlux, newPhi, shift_dim, dir) !--Maintain Monotonicity
    CALL shift_by_dim(min_zone, phiTemp, 1,  1)
    v_for (1:nwlt,1) = MAX(min_zone(1:nwlt), phiTemp(1:nwlt))
    CALL shift_by_dim(min_zone, phiTemp, 1, -1)
    v_back(1:nwlt,1) = MAX(min_zone(1:nwlt), phiTemp(1:nwlt))

    !! forward/backward fluxes for max zone shifted in X direction only
    !! shift_by_dim (phiFlux, newPhi, shift_dim, dir) !--Maintain Monotonicity
    CALL shift_by_dim(max_zone, phiTemp, 1,  1)
    v_for (1:nwlt,2) = MAX(max_zone(1:nwlt), phiTemp(1:nwlt))
    CALL shift_by_dim(max_zone, phiTemp, 1, -1)
    v_back(1:nwlt,2) = MAX(max_zone(1:nwlt), phiTemp(1:nwlt))

    !! APPLY diffusion only for inflow and outflow where there is Wall region
    IF ( use_freund_diffusion ) THEN

       ! Take rectilinear derivative forward and backwards
       mymeth_backward = LOW_ORDER + BIASING_BACKWARD  ! Min inflow, and max outflow
       mymeth_forward  = LOW_ORDER + BIASING_FORWARD   ! Max outflow, and min inflow

       CALL c_diff_fast( u_int_loc, duB, d2u, j_loc, nwlt, mymeth_backward, 10, n_integrated, 1, n_integrated, FORCE_RECTILINEAR=.TRUE.)
       CALL c_diff_fast( u_int_loc, duF, d2u, j_loc, nwlt, mymeth_forward , 10, n_integrated, 1, n_integrated, FORCE_RECTILINEAR=.TRUE.)

!--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO idim=1,dim
          i_p_face(idim) = i_p_face(idim-1)*3
       END DO

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             DO ie=1,n_integrated
                shift=(ie-1)*nwlt
	        !! MIN Zone
	        IF( ABS(zone_thickness(1 , 1)) .GT. tol ) THEN 
                   DO idim=1,dim
                      rhs_loc(shift+iloc(1:nloc)) = rhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(idim))) * &
                                                ( - v_back(iloc(1:nloc),1)*duB(ie,iloc(1:nloc),idim) &
                                                  + v_for(iloc(1:nloc),1)*duF(ie,iloc(1:nloc),idim) )
		   END DO
                END IF
	       !! MAX Zone
	        IF( ABS(zone_thickness(2 , 1)) .GT. tol ) THEN 
                   DO idim=1,dim
                      rhs_loc(shift+iloc(1:nloc)) = rhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(idim))) * &
                                                ( - v_back(iloc(1:nloc),2)*duB(ie,iloc(1:nloc),idim) &
                                                  + v_for(iloc(1:nloc),2)*duF(ie,iloc(1:nloc),idim) )
                   END DO
                END IF
             END DO
          END IF
       END DO


 !! END of IF statement
    END IF

  END SUBROUTINE freund_diffusion_rhs


  SUBROUTINE freund_diffusion_drhs_diag(Drhs_diag_loc, u_int_loc, j_loc)
    USE variable_mapping
    USE wlt_trns_mod
    USE sizes 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: Drhs_diag_loc
    INTEGER, INTENT(IN) :: j_loc
	
    INTEGER :: ie, idim
    REAL (pr), DIMENSION (nwlt,dim) :: du_back, du_for, d2u
    INTEGER :: shift
    REAL (pr), DIMENSION (nwlt)  :: min_zone,max_zone,vMask,phiTemp
    REAL (pr), DIMENSION (nwlt,2)  :: v_for,v_back
    REAL (pr) :: tol = 1.0e-8, Ma=0.3_pr

    min_zone = calc_boundary_support( 1, 1,0 )
    max_zone = calc_boundary_support( 2, 1,0 )

    !! Scale the mask for dissipation term with C_nu/2/Ma
    min_zone(:) = 0.5_pr*coeff_diffuse/Ma*min_zone(:)
    max_zone(:) = 0.5_pr*coeff_diffuse/Ma*max_zone(:)

    !! forward/backward fluxes for min zone shifted in X direction only
    !! shift_by_dim (phiFlux, newPhi, shift_dim, dir) !--Maintain Monotonicity
    CALL shift_by_dim(min_zone, phiTemp, 1,  1)
    v_for (1:nwlt,1) = MAX(min_zone(1:nwlt), phiTemp(1:nwlt))
    CALL shift_by_dim(min_zone, phiTemp, 1, -1)
    v_back(1:nwlt,1) = MAX(min_zone(1:nwlt), phiTemp(1:nwlt))

    !! forward/backward fluxes for max zone shifted in X direction only
    !! shift_by_dim (phiFlux, newPhi, shift_dim, dir) !--Maintain Monotonicity
    CALL shift_by_dim(max_zone, phiTemp, 1,  1)
    v_for (1:nwlt,2) = MAX(max_zone(1:nwlt), phiTemp(1:nwlt))
    CALL shift_by_dim(max_zone, phiTemp, 1, -1)
    v_back(1:nwlt,2) = MAX(max_zone(1:nwlt), phiTemp(1:nwlt))

    IF (use_freund_diffusion) THEN

       CALL c_diff_diag(du_back(1:nwlt,1:dim),d2u(1:nwlt,1:dim),j_lev,nwlt,2,2,10,FORCE_RECTILINEAR=.TRUE.) 
       CALL c_diff_diag(du_for(1:nwlt,1:dim) ,d2u(1:nwlt,1:dim),j_lev,nwlt,4,4,10,FORCE_RECTILINEAR=.TRUE.) 


       DO ie=1, n_integrated
          shift = (ie-1)*nwlt
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	  ! Min Zone
	  IF( ABS(zone_thickness(1 , 1)) .GT. tol ) THEN 
	     DO idim=1,dim
	        Drhs_diag_loc(shift+1:shift+nwlt) = Drhs_diag_loc(shift+1:shift+nwlt) + v_for(1:nwlt,1)*du_for(:,idim) - v_back(1:nwlt,1)*du_back(:,idim)
	     END DO
          END IF
	  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	  ! Max Zone
	  IF( ABS(zone_thickness(2 , 1)) .GT. tol ) THEN 
	     DO idim=1,dim
	        Drhs_diag_loc(shift+1:shift+nwlt) = Drhs_diag_loc(shift+1:shift+nwlt) + v_for(1:nwlt,2)*du_for(:,idim) - v_back(1:nwlt,2)*du_back(:,idim)
             END DO
          END IF
 	  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       END DO

     END IF	

  END SUBROUTINE freund_diffusion_drhs_diag


  SUBROUTINE shift_by_dim (phiFlux, newPhi, shift_dim, dir) !--Maintain Monotonicity
    USE sizes
    USE variable_mapping
    USE wlt_trns_mod
    USE wlt_trns_util_mod 
    IMPLICIT NONE
    INTEGER, INTENT (IN)  ::  dir,shift_dim
    REAL (pr), DIMENSION (nwlt), INTENT (IN) :: phiFlux
    REAL (pr), DIMENSION (nwlt), INTENT (OUT) :: newPhi
    REAL (pr), DIMENSION (nwlt,dim) :: du, d2u
    INTEGER :: i
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

    ! Shift in positive direction
    IF ( dir == 1) THEN
       i = shift_dim
       CALL c_diff_fast(phiFlux(:), du(:,:), d2u(:,:), j_lev,nwlt, 4, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE. ) 
       newPhi(:) = phiFlux(:) + h_arr(i,:)*du(:,i)
    ELSE IF ( dir == -1 ) THEN
       i = shift_dim
       CALL c_diff_fast(phiFlux(:), du(:,:), d2u(:,:), j_lev, nwlt, 2, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE. ) 
       newPhi(:) = phiFlux(:) - h_arr(i,:)*du(:,i)
    ELSE
       newPhi = phiFlux
    END IF

  END SUBROUTINE shift_by_dim


  FUNCTION freund_cal_cfl()
    USE variable_mapping
    USE sizes 
    USE wlt_trns_util_mod 
    IMPLICIT NONE
    REAL (pr) :: freund_cal_cfl

    REAL (pr) :: flor 
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    INTEGER idim, ibnd

    flor = 1e-12_pr
    freund_cal_cfl = flor 

    IF ( use_freund_convect ) THEN
      ! Calculate the CFL in computational space
      CALL get_all_local_h (h_arr)
      DO idim = 1,dim
        DO ibnd = 1,2  ! Min/Max faces
          IF (.NOT. damping_target_varying) THEN
            freund_cal_cfl = MAX( freund_cal_cfl, MAXVAL( coeff_convect * calc_boundary_support( ibnd, idim,0 ) * dt / h_arr(idim,1:nwlt) ) )
          ELSE
            freund_cal_cfl = MAX( freund_cal_cfl, MAXVAL( coeff_convect_vec(ibnd) * calc_boundary_support( ibnd, idim,0 ) * dt / h_arr(idim,1:nwlt) ) )
          END IF
        END DO
      END DO

      CALL parallel_global_SUM(REALMAXVAL=freund_cal_cfl)
    END IF


  END FUNCTION freund_cal_cfl

  ! Calculates a positive support function [0,1] for the buffer zone on a domain boundary
  FUNCTION calc_boundary_support( minmax, direction, typeID )
    USE sizes 
    USE util_vars 
    USE wlt_vars 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: direction, minmax   ! The coordinate boundary specified by the coordinate direction (1-dim) and the min/max (1 or 2)
    REAL (pr), DIMENSION(nwlt) :: calc_boundary_support
    REAL (pr), DIMENSION(nwlt) :: distance
    INTEGER, INTENT (IN) :: typeID


    IF( ABS(zone_thickness(minmax,direction)) .GT. 1.0e-10_pr ) THEN ! check if zone is active
       IF (typeID .EQ. 0) THEN !! regular zone
          distance(:) = ABS( ( xyzlimits(minmax,direction) - x(:,direction) ) / zone_thickness(minmax,direction) )  ! distance from the boundary edge, normalized and unsigned
          WHERE( distance(:) .LE. 1.0_pr )
             calc_boundary_support(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
          ELSEWHERE
             calc_boundary_support(:) = 0.0_pr
          END WHERE
       ELSEIF (typeID .EQ. 1) THEN!! inlet zone
          distance(:) = ABS( ( xyzlimits(minmax,direction) - x(:,direction) + ABS(zone_thickness(minmax,direction))/2.0_pr ) / ( ABS(zone_thickness(minmax,direction)/2.0_pr) ) )  ! distance from the boundary edge, normalized and unsigned
          WHERE( distance(:) .LE. 1.0_pr )
             calc_boundary_support(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
          ELSEWHERE
             calc_boundary_support(:) = 0.0_pr
          END WHERE
       ELSE
       calc_boundary_support(:) = 0.0_pr
       END IF
    
    END IF
  END FUNCTION calc_boundary_support




END MODULE freundBC
