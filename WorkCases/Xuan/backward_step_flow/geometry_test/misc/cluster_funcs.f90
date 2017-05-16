  ! A Single-sided Tanh function for boundary layers 
  FUNCTION BL_tanh( x_comp, nlocal, mesh_cluster_param, stretch_dir, bnd )
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  nlocal, &         ! Number of points
                            stretch_dir, &    ! Direction to stretch in
                            bnd               ! Boundary: 1 = min, 2 = max
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), INTENT(IN) :: mesh_cluster_param
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: BL_tanh         ! Mapped coordinates output

    REAL (pr) :: R1, R2, length

    ! Set up to normalize against 
    R1 = MINVAL( x_comp(:,stretch_dir) )
    R2 = MAXVAL( x_comp(:,stretch_dir) )
    CALL parallel_global_sum(REALMINVAL=R1)
    CALL parallel_global_sum(REALMAXVAL=R2)
    length = R2 - R1

    BL_tanh = x_comp
    IF ( dim .GE. stretch_dir ) THEN 

       IF ( bnd .EQ. 1 ) THEN
          BL_tanh(:,stretch_dir) = 1.0_pr * ( 1.0_pr + TANH( mesh_cluster_param * ( ( BL_tanh(:,stretch_dir) - R1 )/length - 1.0_pr ) ) / ( TANH( mesh_cluster_param )+ 1.0e-10_pr ) )
          BL_tanh(:,stretch_dir) = BL_tanh(:,stretch_dir) * length + R1 
       ELSE IF ( bnd .EQ. 2 ) THEN
          BL_tanh(:,stretch_dir) = 1.0_pr * ( 1.0_pr + TANH( mesh_cluster_param * ( ( R2 - BL_tanh(:,stretch_dir) )/length - 1.0_pr ) ) / ( TANH( mesh_cluster_param )+ 1.0e-10_pr ) )
          BL_tanh(:,stretch_dir) = R2 - BL_tanh(:,stretch_dir) * length
       END IF

    END IF

  END FUNCTION BL_tanh

  ! A Tanh function for channel flow
  FUNCTION channel_tanh( x_comp, nlocal, mesh_cluster_param, stretch_dir )
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, stretch_dir
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), INTENT(IN) :: mesh_cluster_param
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: channel_tanh         ! Mapped coordinates output
    REAL (pr) :: R1, R2, length

    ! Set up to normalize against 
    R1 = MINVAL( x_comp(:,stretch_dir) )
    R2 = MAXVAL( x_comp(:,stretch_dir) )
    CALL parallel_global_sum(REALMINVAL=R1)
    CALL parallel_global_sum(REALMAXVAL=R2)
    length = R2 - R1

    channel_tanh = x_comp
    IF ( dim .GE. stretch_dir ) THEN 
       channel_tanh(:,stretch_dir) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( x_comp(:,stretch_dir) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr ) 
       channel_tanh(:,stretch_dir) = channel_tanh(:,stretch_dir) * length + R1 
    END IF

  END FUNCTION channel_tanh
