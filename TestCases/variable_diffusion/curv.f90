MODULE curv
  IMPLICIT NONE
  PUBLIC :: form_curv_jacobian

CONTAINS

  FUNCTION form_curv_jacobian(x_phys)
    USE precision
    USE wlt_vars!, ONLY: dim 
    USE wlt_trns_mod 
    USE parallel 
    USE curvilinear
    USE error_handling 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt
    REAL (pr), DIMENSION(1:nwlt,1:dim), INTENT(IN) :: x_phys
    INTEGER :: idim, i, j, k
    REAL (pr), DIMENSION(1:dim,1:nwlt,1:dim) :: du, du_dummy
    REAL (pr), DIMENSION(1:nwlt)             :: jacobian_det 
    REAL (pr), DIMENSION(1:dim,1:dim,1:nwlt) :: form_curv_jacobian
    INTEGER :: flag

    CALL c_diff_fast (x_phys(1:nwlt, 1:dim), du(1:dim,1:nwlt,1:dim), du_dummy, j_lev, nwlt, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)


    IF( dim .EQ. 3) THEN
      jacobian_det(:) =    du(1,:,1) * ( du(2,:,2) * du(3,:,3) - du(2,:,3) * du(3,:,2) ) &
                          - du(1,:,2) * ( du(2,:,1) * du(3,:,3) - du(2,:,3) * du(3,:,1) ) &
                          + du(1,:,3) * ( du(2,:,1) * du(3,:,2) - du(2,:,2) * du(3,:,1) ) 
      flag = 0
      IF ( MINVAL( ABS( jacobian_det ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        jacobian_det(:) = 1.0_pr/jacobian_det(:) 
      END IF

      form_curv_jacobian(1,1,:) =   jacobian_det(:) * (du(2,:,2)*du(3,:,3) - du(2,:,3)*du(3,:,2)) ! d xi / dx
      form_curv_jacobian(2,1,:) = - jacobian_det(:) * (du(2,:,1)*du(3,:,3) - du(2,:,3)*du(3,:,1)) ! d eta / dx
      form_curv_jacobian(3,1,:) =   jacobian_det(:) * (du(2,:,1)*du(3,:,2) - du(2,:,2)*du(3,:,1)) ! d zeta / dx

      form_curv_jacobian(1,2,:) = - jacobian_det(:) * (du(1,:,2)*du(3,:,3) - du(1,:,3)*du(3,:,2)) ! d xi / dy
      form_curv_jacobian(2,2,:) =   jacobian_det(:) * (du(1,:,1)*du(3,:,3) - du(1,:,3)*du(3,:,1)) ! d eta / dy
      form_curv_jacobian(3,2,:) = - jacobian_det(:) * (du(1,:,1)*du(3,:,2) - du(1,:,2)*du(3,:,1)) ! d zeta / dy

      form_curv_jacobian(1,3,:) =   jacobian_det(:) * (du(1,:,2)*du(2,:,3) - du(1,:,3)*du(2,:,2)) ! d xi / dz
      form_curv_jacobian(2,3,:) = - jacobian_det(:) * (du(1,:,1)*du(2,:,3) - du(1,:,3)*du(2,:,1)) ! d eta / dz
      form_curv_jacobian(3,3,:) =   jacobian_det(:) * (du(1,:,1)*du(2,:,2) - du(1,:,2)*du(2,:,1)) ! d zeta / dz
           
    ELSE IF( dim .EQ. 2) THEN

      jacobian_det(:) =    du(1,:,1) * du(2,:,2) &
                         - du(1,:,2) * du(2,:,1) 
      flag = 0
      IF ( MINVAL( ABS( jacobian_det ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        jacobian_det(:) = 1.0_pr/jacobian_det(:) 
      END IF

      form_curv_jacobian(1,1,:) =   jacobian_det(:) * du(2,:,2) ! d xi / dx 
      form_curv_jacobian(2,1,:) = - jacobian_det(:) * du(2,:,1) ! d eta / dx

      form_curv_jacobian(1,2,:) = - jacobian_det(:) * du(1,:,2) ! d xi / dy
      form_curv_jacobian(2,2,:) =   jacobian_det(:) * du(1,:,1) ! d eta / dy

    ELSE IF( dim .EQ. 1) THEN
      flag = 0
      IF ( MINVAL( ABS( du(1,:,1) ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        form_curv_jacobian(1,1,:) =    1.0_pr/du(1,:,1)  
      END IF
    ELSE
      CALL error( 'UNKNOWN DIMENSIONALITY (CURVILINEAR JACOBIAN).' )
    END IF
   
  END FUNCTION form_curv_jacobian
END MODULE curv
