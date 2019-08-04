!
! SGS Anisotropic Minimum Dissipation model 
!

MODULE SGS_compressible_AMD

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE wlt_trns_mod
  USE wlt_trns_vars
  USE wlt_trns_util_mod
  USE io_3d_vars
  USE util_mod
  USE util_vars
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  !USE vector_util_mod
  USE input_file_reader
  USE equations_compressible
  USE sgs_util 
  USE error_handling

  PUBLIC :: &
    AMD_compress_read_input, &
    calc_AMD_eddy_visc, calc_AMD_eddy_cond

  ! AMD model coefficients 
  REAL (pr), PRIVATE :: &
    C_AMD_in        = 0.0_pr, &
    C_AMD_low_in    = 0.0_pr, &
    C_AMD_low_hgt   = 0.0_pr, &
    Pra_t_in        = 0.0_pr, &
    Sc_t_in         = 0.0_pr

  INTEGER, PRIVATE :: C_AMD_flag, eddy_cond_flag

CONTAINS

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE AMD_compress_read_input()
    IMPLICIT NONE

      call input_real ('C_AMD_in',C_AMD_in,'stop', &
        ' C_AMD_in ! AMD_Eddy viscosity coefficient')
      call input_real ('Pra_t_in',Pra_t_in,'stop', &
        ' Pra_t_in ! Turbulent Prandtl number (for set coefficient)')
      call input_real ('Sc_t_in',Sc_t_in,'stop', &
        ' Sc_t_in ! Turbulent Schmidt number (for set coefficient)')

      C_AMD_flag = 0
      call input_integer ('C_AMD_flag',C_AMD_flag,'default', &
        ' C_AMD_flag ! AMD_Eddy viscosity coefficient flag, 0: a constant, 1: two values for high/low schemes')

      IF(C_AMD_flag == 1) THEN
        call input_real ('C_AMD_low_in',C_AMD_low_in,'stop', &
          ' C_AMD_low_in ! AMD_Eddy viscosity coefficient with the low order scheme near the wall')

        call input_real ('C_AMD_low_hgt',C_AMD_low_hgt,'stop', &
          ' C_AMD_low_hgt ! the height of wall distance for the use of AMD_Eddy viscosity coefficient with the low order scheme')
      END IF

      eddy_cond_flag = 0
      call input_integer ('eddy_cond_flag',eddy_cond_flag,'default', &
        ' eddy_cond_flag ! turbulent conductivity flag, 0: constant turbulent Prandtl number, 1: dynamic turbulent conductivity')

  END SUBROUTINE AMD_compress_read_input


  ! Constant Ceofficient Smagorinsky 
  SUBROUTINE calc_AMD_eddy_visc( mu_t_out, kk_t_out, bd_t_out, u_in ) 
    USE variable_mapping 
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(nwlt),               INTENT (OUT)   :: mu_t_out, kk_t_out, bd_t_out 

    REAL(pr), DIMENSION(nwlt,dim) :: v, h_phys
    !REAL(pr), DIMENSION(dim,nwlt,dim) :: dv_comp 
    REAL(pr), DIMENSION(dim,nwlt,dim) :: dv_phys, S_ij_nonsymm 
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    !REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    !REAL (pr), DIMENSION(nwlt)               :: smod
    REAL (pr), DIMENSION(nwlt)               :: cp_field
    INTEGER :: i,j,l

    REAL (pr), DIMENSION(nwlt)               :: num, denom 

    REAL (pr), PARAMETER :: conditioning_factor = 1.0e-6_pr
    REAL (pr) :: tmp1, mu_t_max

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    CALL get_all_local_h (h_arr)


    ! Calculate velocity components
    DO i = 1,dim
       v(1:nwlt,i) = u_in(1:nwlt,n_mom(i)) / u_in(1:nwlt,n_den)
    END DO
    !! Calculate derivatives of velocity on the computational grid
    !! ERIC: control over the order should absolutely be reserved to the user (or otherwise controlled)
    !CALL c_diff_fast(v(:,1:dim), dv_comp(1:dim,:,:), S_ij_nonsymm(1:dim,:,:), j_lev, nwlt, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR=.TRUE.)
    !CALL c_diff_fast(v(:,1:dim), dv_phys(1:dim,:,:), S_ij_nonsymm(1:dim,:,:), j_lev, nwlt, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR=.FALSE.)
    !! ERIC: should this be traceless?
    !CALL Sij( v, nwlt, s_ij, smod, .FALSE.) 
    !! map from symmetric tensor to i,j indices
    !S_ij_nonsymm(1,:,1) = s_ij(:,1)
    !S_ij_nonsymm(1,:,2) = s_ij(:,4)
    !S_ij_nonsymm(1,:,3) = s_ij(:,5)
    !S_ij_nonsymm(2,:,1) = s_ij(:,4)
    !S_ij_nonsymm(2,:,2) = s_ij(:,2)
    !S_ij_nonsymm(2,:,3) = s_ij(:,6)
    !S_ij_nonsymm(3,:,1) = s_ij(:,5)
    !S_ij_nonsymm(3,:,2) = s_ij(:,6)
    !S_ij_nonsymm(3,:,3) = s_ij(:,3)

    ! Calculate velocity gradient tensor
    dv_phys(1:dim,:,1:dim) = gradV(1:dim,:,1:dim) !gradV is evaluated in compressible_pre_process. Accordingly sgs_force who calls this subroutine calculating eddy visc should be called later than user_pre_process
    IF(cylindrical_pde) THEN 
      DO i = 1,dim
      dv_phys(1,:,dim) = dv_phys(1,:,dim)/u(:,n_map(2))
      END DO
      dv_phys(2,:,dim) = dv_phys(2,:,dim) - v(:,3)/u(:,n_map(2))
      dv_phys(3,:,dim) = dv_phys(3,:,dim) + v(:,2)/u(:,n_map(2))
    END IF

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) * SQRT( SUM(curvilinear_coordgrad(1:dim,:,i)**2, DIM=1 ) )
      END DO

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir
    IF(cylindrical_pde) h_phys(:,dim) = u(:,n_map(2))*h_phys(:,dim) !r*dth

    v(:,:) = 0.0_pr
    DO i = 1,dim
      DO j = 1,dim
       !v(:,i) = v(:,i) + h_arr(j,:) * dv_comp(i,:,j)  ! Calculate intermediate term 
        v(:,i) = v(:,i) + h_phys(:,j) * dv_phys(i,:,j)  ! Calculate intermediate term 
       !Re-define S_ij_nonsymm as the velocity gradients tensor. 
       !Acutally the strain rate tensor S_ij in the original formulation can be replaced by 
       !the vel. grad. tensor with identical results. This is also compatible to cylindrical coordinates.
       !S_ij_nonsymm(i,:,j) = 0.5_pr*(dv_phys(i,:,j) + dv_phys(j,:,i))
        S_ij_nonsymm(i,:,j) = dv_phys(i,:,j) 
      END DO
    END DO

    !the dilatational term for compressible flows
    num   = 0.0_pr
    ! divergence of velocity
    DO i = 1,dim
     !num = num + S_ij_nonsymm(i,:,i) 
      num = num + dv_phys(i,:,i) 
    END DO
    DO i = i,dim
      S_ij_nonsymm(i,:,i) = S_ij_nonsymm(i,:,i) + num ! add div of vel. to the diag. terms of S_ij
    END DO

    num   = 0.0_pr
    denom = 0.0_pr
    DO i = 1,dim
      DO j = 1,dim
        denom = denom + dv_phys(i,:,j) * dv_phys(i,:,j) 
        num = num + ( -v(:,i) * v(:,j) * S_ij_nonsymm(i,:,j) )
!        num = num + MAX( -v(:,i) * v(:,j) * S_ij_nonsymm(i,:,j), 0.0_pr)
      END DO
    END DO
    num = MAX( num, 0.0_pr )

    ! Calculate the eddy viscosity
  IF(C_AMD_flag == 0) THEN
    mu_t_out = C_AMD_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive
  ELSE IF(C_AMD_flag == 1) THEN
    WHERE(distw_t(:) < C_AMD_low_hgt)
      mu_t_out = C_AMD_low_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive
    ELSE WHERE
      mu_t_out = C_AMD_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive
    END WHERE
  END IF

    !WARNING: this is case-dependent to treat which boundaries as walls
    !--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN     ! bottom wall 
               mu_t_out(iloc(1:nloc)) = 0.0_pr !mu_t_out is forced to zero on the wall
             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 )  THEN ! top wall 
               mu_t_out(iloc(1:nloc)) = 0.0_pr !mu_t_out is forced to zero on the wall
             END IF
          END IF
       END IF
    END DO

    !mu_t_max = maxval(mu_t_out(:))
    !tmp1 = mu_t_max
    !CALL parallel_global_sum(REALMAXVAL=mu_t_max)
    !IF (tmp1 == mu_t_max) THEN
    !   i = maxloc(mu_t_out(:), dim=1)
    !   write(*,'(A, 3(1x, es14.6), A, 8(1x, es14.6) )') ' mu_t max at ', u(i,n_map(1:dim)), ' w/ mu_t_max, mom, den ', mu_t_max, u_in(i,n_mom(1:dim)), u_in(i,n_den)
    !   write(*,'(A, 8(1x, es14.6) )') ' w/ num, v, S_11, S_i2 ', num(i), v(i,1:dim), S_ij_nonsymm(1,i,1), S_ij_nonsymm(1:dim,i,2)
    !   write(*,'(A, 6(1x, es14.6) )') ' w/ h_arr, h_phys ', h_arr(1:dim,i), h_phys(i,1:dim)
    !   !DO idim = 1, dim-1
    !   !write(*,'(A, (1x, es14.6) )', ADVANCE='NO',) 1.0_pr/SQRT( SUM(curvilinear_jacobian(idim,1:dim,i)**2, DIM=1 ) ), SQRT( SUM(curvilinear_coordgrad(1:dim,i,idim)**2, DIM=1 ) )
    !   !END DO
    !   !write(*,'(A, (1x, es14.6) )', ADVANCE='YES',) 1.0_pr/SQRT( SUM(curvilinear_jacobian(idim,1:dim,i)**2, DIM=1 ) ), SQRT( SUM(curvilinear_coordgrad(1:dim,i,idim)**2, DIM=1 ) )
    !END IF

    ! Calculation of conductivity. Could use an averaging function 
    cp_field(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       cp_field(:) = cp_field(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    !mu_t_out(:) = MIN(mu_in(Nspec)*50.0_pr, mu_t_out(:))

    IF(eddy_cond_flag == 0) kk_t_out(:) = cp_field(:) * mu_t_out(:) / Pra_t_in
    IF(Nspec>1) bD_t_out(:) = mu_t_out(:) / Sc_t_in

    !CALL print_extrema(mu_t_out(:), nwlt, 'mu_t_out')
    !CALL print_extrema(kk_t_out(:), nwlt, 'kk_t_out')

  END SUBROUTINE calc_AMD_eddy_visc


  SUBROUTINE calc_AMD_eddy_cond( kk_t_out, u_in ) 
    USE variable_mapping 
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    REAL (pr), DIMENSION(nwlt,n_integrated),  INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(nwlt),               INTENT (OUT)   :: kk_t_out

    REAL(pr), DIMENSION(nwlt,dim+1) :: v 
    !REAL(pr), DIMENSION(dim+1,nwlt,dim) :: dv_comp, dv_tmp
    !REAL(pr), DIMENSION(nwlt,dim) :: dv_phys
    REAL(pr), DIMENSION(dim+1,nwlt,dim) :: dv_phys
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL(pr), DIMENSION(nwlt,dim) :: h_phys
    REAL (pr), DIMENSION(nwlt)               :: cp_field
    INTEGER :: i,j,l

    REAL (pr), DIMENSION(nwlt)               :: num, denom 

    REAL (pr), PARAMETER :: conditioning_factor = 1.0e-6_pr

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

  !dynamic turbulent conductivity
  IF(eddy_cond_flag == 1) THEN

    CALL get_all_local_h (h_arr)

    ! Calculate velocity components
    DO i = 1,dim
       v(1:nwlt,i) = u_in(1:nwlt,n_mom(i)) / u_in(1:nwlt,n_den)
    END DO
    
    !! Temperature
    !!v(1:nwlt,dim+1) = u_in(1:nwlt,n_temp)
    !v(1:nwlt,dim+1) = calc_pressure(u_in(:,1:n_integrated), nwlt, n_integrated) / u_in(:,n_den) / R_in(Nspec) 
    !! Calculate derivatives of velocity and temperature on the computational grid
    !CALL c_diff_fast(v(:,1:dim+1), dv_comp(1:dim+1,:,:), dv_tmp(1:dim+1,:,:), j_lev, nwlt, HIGH_ORDER, 10, dim+1, 1, dim+1, FORCE_RECTILINEAR=.TRUE.)
    !! Calculate derivatives of temperature in phyical space
    !CALL c_diff_fast(v(:,dim+1), dv_phys(:,:), dv_tmp(1,:,:), j_lev, nwlt, HIGH_ORDER, 10, 1, 1, 1, FORCE_RECTILINEAR=.FALSE.)

    ! Calculate velocity gradient tensor and temperature gradient vector
    dv_phys(1:dim+1,:,1:dim) = gradV(1:dim+1,:,1:dim) !gradV is evaluated in compressible_pre_process. Accordingly sgs_force who calls this subroutine calculating eddy visc should be called later than user_pre_process
    IF(cylindrical_pde) THEN 
      DO i = 1,dim+1
      dv_phys(1,:,dim) = dv_phys(1,:,dim)/u(:,n_map(2))
      END DO
      dv_phys(2,:,dim) = dv_phys(2,:,dim) - v(:,3)/u(:,n_map(2))
      dv_phys(3,:,dim) = dv_phys(3,:,dim) + v(:,2)/u(:,n_map(2))
    END IF

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) * SQRT( SUM(curvilinear_coordgrad(1:dim,:,i)**2, DIM=1 ) )
      END DO

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir
    IF(cylindrical_pde) h_phys(:,dim) = u(:,n_map(2))*h_phys(:,dim) !r*dth
    
    v(:,:) = 0.0_pr
    DO i = 1,dim+1
      DO j = 1,dim
       !v(:,i) = v(:,i) + h_arr(j,:) * dv_comp(i,:,j)  ! Calculate intermediate term 
        v(:,i) = v(:,i) + h_phys(:,j) * dv_phys(i,:,j)  ! Calculate intermediate term 
      END DO
    END DO

    !the dilatational term
    num   = 0.0_pr
    DO i = 1,dim
      num = num + dv_phys(i,:,i) ! div of velocity
    END DO

!    num   = 0.0_pr
!    DO j = 1,dim
!       num = num + MAX( -v(:,j) * v(:,dim+1) * dv_phys(:,j), 0.0_pr)  !Oleg: I am not sure if we need clipping here
!    END DO
    !Oleg: if we do not do clipping on top, we can do global clipping here and get rid of loop
    !num(:) = MAX( -v(:,dim+1) * SUM(v(:,1:dim)*dv_phys(:,1:dim), DIM=2), 0.0_pr) 
    !denom(:) = SUM(dv_phys(:,1:dim)**2,DIM=2)
    num(:) = MAX( -(v(:,dim+1) * SUM(v(:,1:dim)*dv_phys(dim+1,:,1:dim), DIM=2) + v(:,dim+1)*v(:,dim+1)*num(:)), 0.0_pr) 
    denom(:) = SUM(dv_phys(dim+1,:,1:dim)**2,DIM=2)

    !! Calculate the eddy diffusivitiy
    !kk_t_out(:) = C_AMD_in * num / ( denom + conditioning_factor ) ! Denom will always be positive

    ! Calculate the eddy viscosity
  IF(C_AMD_flag == 0) THEN
    kk_t_out = C_AMD_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive
  ELSE IF(C_AMD_flag == 1) THEN
    WHERE(distw_t(:) < C_AMD_low_hgt)
      kk_t_out = C_AMD_low_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive
    ELSE WHERE
      kk_t_out = C_AMD_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive
    END WHERE
  END IF

    !WARNING: this is case-dependent to treat which boundaries as walls
    !--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN     ! bottom wall 
               kk_t_out(iloc(1:nloc)) = 0.0_pr !kk_t_out is forced to zero on the wall
             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 )  THEN ! top wall 
               kk_t_out(iloc(1:nloc)) = 0.0_pr !kk_t_out is forced to zero on the wall
             END IF
          END IF
       END IF
    END DO

    ! Calculation of conductivity
    cp_field(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       cp_field(:) = cp_field(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    !kk_t_out(:) = cp_field(:) * u_in(:,n_den) * kk_t_out(:)
    kk_t_out(:) = cp_field(:) * kk_t_out(:)

    !CALL print_extrema(kk_t_out(:), nwlt, 'kk_t_out')

  END IF ! eddy_cond_flag == 1

  END SUBROUTINE calc_AMD_eddy_cond

END MODULE SGS_compressible_AMD

