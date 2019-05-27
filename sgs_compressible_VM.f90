!
! SGS Anisotropic Minimum Dissipation model 
!

MODULE SGS_compressible_VM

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
  USE vector_util_mod
  USE input_file_reader
  USE equations_compressible 
  USE sgs_util 
  USE error_handling

  PUBLIC :: &
    VM_compress_read_input, &
    calc_VM_eddy_visc

  ! VM model coefficients 
  REAL (pr), PRIVATE :: &
    C_VM_in        = 0.0_pr, &
    Pra_t_in        = 0.0_pr, &
    Sc_t_in         = 0.0_pr

CONTAINS

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE VM_compress_read_input()
    IMPLICIT NONE

      call input_real ('C_VM_in',C_VM_in,'stop', &
        ' C_VM_in ! VM_Eddy viscosity coefficient')
      call input_real ('Pra_t_in',Pra_t_in,'stop', &
        ' Pra_t_in ! Turbulent Prandtl number (for set coefficient)')
      call input_real ('Sc_t_in',Sc_t_in,'stop', &
        ' Sc_t_in ! Turbulent Schmidt number (for set coefficient)')

  END SUBROUTINE VM_compress_read_input


  ! Constant Ceofficient Smagorinsky 
  SUBROUTINE calc_VM_eddy_visc( mu_t_out, kk_t_out, bd_t_out, u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(nwlt),               INTENT (OUT)   :: mu_t_out, kk_t_out, bd_t_out 

    REAL(pr), DIMENSION(nwlt,dim) :: h_phys !, v
    !REAL(pr), DIMENSION(dim,nwlt,dim) :: dv_comp 
    REAL(pr), DIMENSION(dim,nwlt,dim) :: dv_phys, beta_ij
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


    dv_phys(1:dim,:,1:dim) = gradV(1:dim,:,1:dim) !gradV is evaluated in compressible_pre_process. Accordingly sgs_force who calls this subroutine calculating eddy visc should be called later than user_pre_process

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) * SQRT( SUM(curvilinear_coordgrad(1:dim,:,i)**2, DIM=1 ) )
      END DO

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir

    DO i = 1,dim
      DO j = 1,dim
        beta_ij(i,:,j) = SUM(h_phys(:,1:dim)**2*dv_phys(i,:,1:dim)*dv_phys(j,:,1:dim), DIM=2)
      END DO
    END DO

    num   = beta_ij(1,:,1)*beta_ij(2,:,2)-beta_ij(1,:,2)**2 + beta_ij(1,:,1)*beta_ij(3,:,3)-beta_ij(1,:,3)**2 + beta_ij(2,:,2)*beta_ij(3,:,3)-beta_ij(2,:,3)**2
    denom = 0.0_pr
    DO i = 1,dim
      DO j = 1,dim
        denom = denom + dv_phys(i,:,j) * dv_phys(i,:,j) 
      END DO
    END DO

    ! Calculate the eddy viscosity
    mu_t_out = C_VM_in * u_in(:,n_den) * SQRT(num / ( denom + conditioning_factor )) ! Denom will always be positive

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

    mu_t_max = maxval(mu_t_out(:))
    tmp1 = mu_t_max
    CALL parallel_global_sum(REALMAXVAL=mu_t_max)
    IF (tmp1 == mu_t_max) THEN
       i = maxloc(mu_t_out(:), dim=1)
       write(*,'(A, 3(1x, es14.6), A, 8(1x, es14.6) )') 'mu_t max at ', u(i,n_map(1:dim)), ' w/ mu_t_max, mom, den ', mu_t_max, u_in(i,n_mom(1:dim)), u_in(i,n_den)
       write(*,'(A, 3(1x, es14.6), A, 8(1x, es14.6) )') 'mu_t max at ', u(i,n_map(1:dim)), ' w/ num, denom ', num(i), denom(i) 
    END IF

    ! Calculation of conductivity. Could use an averaging function 
    cp_field(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       cp_field(:) = cp_field(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    mu_t_out(:) = MIN(mu_in(Nspec)*50.0_pr, mu_t_out(:))

    kk_t_out(:) = cp_field(:) * mu_t_out(:) / Pra_t_in
    IF(Nspec>1) bD_t_out(:) = mu_t_out(:) / Sc_t_in


  END SUBROUTINE calc_VM_eddy_visc

END MODULE SGS_compressible_VM

