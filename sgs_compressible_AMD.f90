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
  USE vector_util_mod
  USE input_file_reader
  USE equations_compressible 
  USE sgs_util 
  USE error_handling

!  PUBLIC :: &
!    keqn_compress_setup_pde, &              ! Set up the variable counts
!    keqn_compress_finalize_setup_pde, &     ! Set up the pde variable mappings (adapt, interpolate, save, etc.)
!    keqn_compress_model_setup, &
!    keqn_compress_pre_process, &
!    keqn_compress_additional_vars, &
!    keqn_compress_cal_cfl, &
!    calc_keqn_eddy_visc, &
!    initialize_ksgs

  PRIVATE :: calcStrainRateTensors, calc_u_tau, calc_sgs_production  !, &
!      calc_keqn_momentum_closure, calc_keqn_thermal_closure, &
!      calc_keqn_momentum_closure_OPT, &
!      calc_keqn_triple_corr_closure, calc_keqn_dissipation_closure, &
!      calc_keqn_p_dilat, symm_tensor_contract3D

  PUBLIC :: &
    AMD_compress_read_input, &
    calc_AMD_eddy_visc, calc_AMD_eddy_cond, &
    AMD_compress_rhs, &
    AMD_compress_drhs, &
    AMD_compress_drhs_diag

  ! AMD model coefficients 
  REAL (pr), PRIVATE :: &
    C_AMD_in        = 0.0_pr, &
    Pra_t_in        = 0.0_pr, &
    Sc_t_in         = 0.0_pr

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

  END SUBROUTINE AMD_compress_read_input


  ! Constant Ceofficient Smagorinsky 
  SUBROUTINE calc_AMD_eddy_visc( mu_t_out, kk_t_out, bd_t_out, u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    USE equations_compressible_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(nwlt),               INTENT (OUT)   :: mu_t_out, kk_t_out, bd_t_out 

    REAL(pr), DIMENSION(nwlt,dim) :: v 
    REAL(pr), DIMENSION(dim,nwlt,dim) :: dv_comp, dv_phys, S_ij_nonsymm, B_ij 
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod
    REAL (pr), DIMENSION(nwlt)               :: cp_field
    INTEGER :: i,j,l

    REAL (pr), DIMENSION(nwlt)               :: num, denom 

    REAL (pr), PARAMETER :: conditioning_factor = 1.0e-8_pr   ! was 1.0e-6_pr

    CALL get_all_local_h (h_arr)


    ! Calculate velocity components
    DO i = 1,dim
       v(1:nwlt,i) = u_in(1:nwlt,n_mom(i)) / u_in(1:nwlt,n_den)
    END DO
    ! Calculate derivatives of velocity on the computational grid
    ! ERIC: control over the order should absolutely be reserved to the user (or otherwise controlled)
    CALL c_diff_fast(v(:,1:dim), dv_comp(1:dim,:,:), S_ij_nonsymm(1:dim,:,:), j_lev, nwlt, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR=.TRUE.)
    CALL c_diff_fast(v(:,1:dim), dv_phys(1:dim,:,:), S_ij_nonsymm(1:dim,:,:), j_lev, nwlt, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR=.FALSE.)
    ! ERIC: should this be traceless?
    CALL Sij( v, nwlt, s_ij, smod, .FALSE.) 
    ! map from symmetric tensor to i,j indices
    S_ij_nonsymm(1,:,1) = s_ij(:,1)
    S_ij_nonsymm(1,:,2) = s_ij(:,4)
    S_ij_nonsymm(1,:,3) = s_ij(:,5)
    S_ij_nonsymm(2,:,1) = s_ij(:,4)
    S_ij_nonsymm(2,:,2) = s_ij(:,2)
    S_ij_nonsymm(2,:,3) = s_ij(:,6)
    S_ij_nonsymm(3,:,1) = s_ij(:,5)
    S_ij_nonsymm(3,:,2) = s_ij(:,6)
    S_ij_nonsymm(3,:,3) = s_ij(:,3)

    ! Calculate symmetric tensor B_ij(1:dim,:,1:dim) = (scaled_grad V)^transpose (scaled_grad V)
    DO i = 1,dim
    DO j = 1,dim
      B_ij(i,:,j) = 0.0_pr
      DO l = 1,dim
        B_ij(i,:,j) = B_ij(i,:,j) + h_arr(l,:)*dv_comp(i,:,l) * h_arr(l,:)*dv_comp(j,:,l)
      END DO
    END DO
    END DO

    num = 0.0_pr
    denom = 0.0_pr
    DO i = 1,dim
      DO j = 1,dim
        num = num - B_ij(i,:,j) * S_ij_nonsymm(i,:,j)
        denom = denom + dv_phys(i,:,j) * dv_phys(i,:,j) 
      END DO
    END DO

    ! Compressibility correction (PRF 2021)
    DO i = 1,dim
        num = num - B_ij(i,:,i) * 0.5_pr * ( dv_comp(1,:,1)+dv_comp(2,:,2)+dv_comp(3,:,3) )
    END DO

    num(:) = MAX( num(:), 0.0_pr )

    ! Calculate the eddy viscosity
    mu_t_out = C_AMD_in * u_in(:,n_den) * num / ( denom + conditioning_factor ) ! Denom will always be positive

    ! Calculation of conductivity. Could use an averaging function 
    cp_field(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       cp_field(:) = cp_field(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    kk_t_out(:) = cp_field(:) * mu_t_out(:) / Pra_t_in
    CALL print_extrema( kk_t_out(:), nwlt, 'calc_AMD_eddy_visc: kk_t_out')
    IF(Nspec>1) bD_t_out(:) = mu_t_out(:) / Sc_t_in

  END SUBROUTINE calc_AMD_eddy_visc


  SUBROUTINE calc_AMD_eddy_cond( kk_t_out, u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    USE equations_compressible_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION(nwlt,n_integrated),  INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(nwlt),               INTENT (OUT)   :: kk_t_out

    REAL(pr), DIMENSION(nwlt,dim+1) :: v 
    REAL(pr), DIMENSION(dim+1,nwlt,dim) :: dv_comp, dv_tmp
    REAL(pr), DIMENSION(nwlt,dim) :: dv_phys, B
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(nwlt)               :: cp_field
    INTEGER :: i,j,l

    REAL (pr), DIMENSION(nwlt)               :: num, denom 

    REAL (pr), PARAMETER :: conditioning_factor = 1.0e-8_pr   ! was 1.0e-6_pr

    CALL get_all_local_h (h_arr)

    ! Calculate velocity components
    DO i = 1,dim
       v(1:nwlt,i) = u_in(1:nwlt,n_mom(i)) / u_in(1:nwlt,n_den)
    END DO

    ! Calculate temperature
    v(1:nwlt,dim+1) = calc_temperature(u_in(:,1:n_integrated), nwlt, n_integrated) 

    ! Calculate derivatives of velocity v(:,1:dim) and temperature v(:,dim+1) on the computational grid dv_comp(1:dim+1,:,1:dim)
    CALL c_diff_fast(v(:,1:dim+1), dv_comp(1:dim+1,:,:), dv_tmp(1:dim+1,:,:), j_lev, nwlt, HIGH_ORDER, 10, dim+1, 1, dim+1, FORCE_RECTILINEAR=.TRUE.)

    ! Calculate derivatives of temperature in phyical space dv_phys(:,1:dim)
    CALL c_diff_fast(v(:,dim+1), dv_phys(:,:), dv_tmp(1,:,:), j_lev, nwlt, HIGH_ORDER, 10, 1, 1, 1, FORCE_RECTILINEAR=.FALSE.)
    
    ! Calculate vector B(:,1:dim) = (scaled_grad V)^transpose (scaled_grad T)
    DO i = 1,dim
       B(:,i) = 0.0_pr
       DO l = 1,dim
          B(:,i) = B(:,i) + h_arr(l,:)*dv_comp(i,:,l) * h_arr(l,:)*dv_comp(dim+1,:,l)
       END DO
    END DO

    num(:) = MAX( - SUM(B(:,1:dim)*dv_phys(:,1:dim), DIM=2), 0.0_pr ) 
    denom(:) = SUM(dv_phys(:,1:dim)**2,DIM=2)

    ! Calculate the eddy diffusivitiy
    kk_t_out(:) = C_AMD_in * num / ( denom + conditioning_factor ) ! Denom will always be positive
    CALL print_extrema( kk_t_out(:), nwlt, 'calc_AMD_eddy_cond: kk_t_out')

    ! Calculation of conductivity
    cp_field(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       cp_field(:) = cp_field(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    kk_t_out(:) = cp_field(:) * u_in(:,n_den) * kk_t_out(:)

  END SUBROUTINE calc_AMD_eddy_cond


  SUBROUTINE AMD_compress_rhs( AMD_rhs,u_int, meth )
    USE error_handling 
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int ! integrated variables
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: AMD_rhs
    INTEGER, INTENT(IN) :: meth 

    REAL (pr), DIMENSION (nwlt,dim+2)         :: v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (dim+2,nwlt,dim)     :: du, d2u
    REAL (pr), DIMENSION (1:nwlt,1:6)         :: tau_ij, S_ij, S_ij_traceless
    REAL (pr), DIMENSION (1:nwlt,dim)         :: u_tau      !, q_k, f_correlation
    REAL (pr), DIMENSION (1:nwlt)             :: sgs_production  !, diss_sol, diss_dilat, p_dilatation
    REAL (pr), DIMENSION (1:nwlt)             :: R_field, cp_field 

    REAL (pr), DIMENSION (nwlt,dim)           :: F  !flux: energy
    REAL (pr), DIMENSION (dim,nwlt,dim)       :: dF, d2F

    INTEGER :: i, j, l, jshift, shift

    !Solenoidal dissipation
!    diss_sol = C_diss_sol * MAX(0.0_pr,u_int(:,n_var_k))**1.5_pr / SQRT(u_int(:,n_den))
!    IF(deltaMij) diss_sol = diss_sol/delta(:)
!    CALL print_extrema( diss_sol, nwlt, 'LDKM RHS: diss_sol (should probably be positive for stability)')

    !Dilatational dissipation  ! ERIC: using the local sgs turbulent mach number instead of avg (does avg have meaning?) 
!    diss_dilat = C_diss_dilat*2.0_pr/( calc_speed_of_sound( u_int, nwlt, n_integrated )**2 )*MAX(0.0_pr,u_int(:,n_var_k))**2.5_pr/u_int(:,n_den)**1.5_pr
!    IF(deltaMij) diss_dilat = diss_dilat/delta(:)
!    CALL print_extrema( diss_dilat, nwlt, 'LDKM RHS: diss_dilat (should probably be positive for stability)')

    !calculate native quantities  ! ERIC: put in helper functions 
    DO i = 1,dim
       v(:,i) = u_int(:,n_mom(i))/u_int(:,n_den)  !compute velocity
    END DO

    ! ERIC: wrapper function
    cp_field(:) = cp_in(Nspec)
    R_field(:) = R_in(Nspec)
!    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_int(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_int(:,n_den))*cp_in(Nspec) !cp_Nspec
!    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(u_int(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_int(:,n_den))*R_in(Nspec) !R_Nspec
!    DO l=1,Nspecm
!       cp_field(:) = cp_field(:) + u_int(:,n_spc(l))/u_int(:,n_den)*cp_in(l) !cp
!       R_field(:) = R_field(:) + u_int(:,n_spc(l))/u_int(:,n_den)*R_in(l) !R
!    END DO
    v(:,2+dim) = (u_int(:,n_eng)-0.5_pr*SUM(u_int(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_int(:,n_den))/(cp_field(:)/R_field(:)-1.0_pr) / F_compress  !pressure
    v(:,1+dim) = v(:,2+dim)/( R_field(:)*u_int(:,n_den) )       ! Temperature

    CALL c_diff_fast(v(:,1:dim+2), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, nwlt, meth, 10, dim+2, 1, dim+2)

    !Calculate S_ij and S_ij-traceless from the velocity derivatives
    CALL calcStrainRateTensors( du(1:dim, :, 1:dim), nwlt, S_ij, TRACELESS = S_ij_traceless )

    DO i = 1,6
       tau_ij(:,i) = -2.0_pr*mu_turb(:)*S_ij_traceless(:,i)
    END DO
!    DO i = 1,3 !Isotropic part
!       tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_int(:,n_var_k))
!    END DO

    u_tau(:,:) = calc_u_tau( v(:,1:dim), tau_ij, nwlt)

!    DO j = 1,dim
!       IF(q_coeff_type .EQ. 1) q_k(:,j) = -1.0_pr/Pra_t(:) * mu_turb(:) * du(dim+1,:,j)
!       IF(q_coeff_type .EQ. 2) q_k(:,j) = -Pra_t(:) * mu_turb * du(dim+1,:,j)      ! inv_Pra_t
!       IF(q_coeff_type .EQ. 3) q_k(:,j) = -Pra_t(:)* u_int(:,n_den) * SQRT(MAX(0.0_pr,u_int(:,n_var_k))/u_int(:,n_den) ) * du(dim+1,:,j)
!       !IF(q_coeff_type .EQ. 3) q_k(:,j) = -Pra_t(:) * du(dim+1,:,j) !ERIC: reconcile q_coeff_type == 3 
!       IF(deltaMij .AND. q_coeff_type .EQ. 3) q_k(:,j) = q_k(:,j)*delta(:)
!    END DO

!    f_correlation = 0.0_pr
!    IF ( C_f_type .NE. coeff_alt ) THEN
!       DO j = 1,dim
!          f_correlation(:,j) = C_f(:) * u_int(:,n_den)*SQRT(MAX(0.0_pr,u_int(:,n_var_k)/u_int(:,n_den)  ) ) * du(dim+3,:,j)
!          IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
!       END DO
!    END IF 

    !SGS_production
    sgs_production(:) = calc_sgs_production(tau_ij,S_ij, nwlt)

    !PRESSURE DILATATION
!    IF( C_pi_type .EQ. coeff_off ) THEN 
!      p_dilatation = 0.0_pr
!    ELSE
!      p_dilatation = calc_keqn_p_dilat( du(1:dim,:,1:dim), du(2+dim,:,1:dim), nwlt, meth ) 
!    END IF 
  
    F(:,:) = 0.0_pr ! Variable is fastest varying, then direction
    DO j = 1,dim
       jshift = (j - 1)  ! Only 1 field: E_resolved
       !F(:,jshift+1) =  F(:,jshift+1) + R_field*q_k(:,j)  ! From subtraction of dk/dt to get resolved energy field, Cp*q already accounted for by eddy viscosity 
       F(:,jshift+1) =  F(:,jshift+1) + u_tau(:,j)
    END DO

    CALL c_diff_fast(F(:,1:dim), dF(1:dim,:,:), d2F(1:dim,:,:), j_lev, nwlt, meth, 10, dim, 1, dim)  ! dF/dx_j
    CALL print_extrema( df(1,:,1), nwlt, 'RHS: df_11')
    CALL print_extrema( df(2,:,1), nwlt, 'RHS: df_21')
    CALL print_extrema( df(3,:,1), nwlt, 'RHS: df_32')
    CALL print_extrema( df(1,:,2), nwlt, 'RHS: df_12')
    CALL print_extrema( df(2,:,2), nwlt, 'RHS: df_22')
    CALL print_extrema( df(3,:,2), nwlt, 'RHS: df_32')
    CALL print_extrema( df(1,:,3), nwlt, 'RHS: df_13')
    CALL print_extrema( df(2,:,3), nwlt, 'RHS: df_23')
    CALL print_extrema( df(3,:,3), nwlt, 'RHS: df_33')

    !FLUX TERMS 
    DO j = 1,dim
       jshift = (j - 1)  ! Only 1 field: E_resolved

!       ! MOMENTUM isotropic part of tau 
!       shift=(n_mom(j)-1)*nwlt
!       AMD_rhs(shift+1:shift+nwlt) = AMD_rhs(shift+1:shift+nwlt) - 2.0_pr / 3.0_pr * du(dim+4,:,j)

       ! ENERGY
       shift=(n_eng-1)*nwlt
       AMD_rhs(shift+1:shift+nwlt) = AMD_rhs(shift+1:shift+nwlt) - dF(jshift+1,:,j)

    END DO

    ! ENERGY
    shift=(n_eng-1)*nwlt
    AMD_rhs(shift+1:shift+nwlt) = AMD_rhs(shift+1:shift+nwlt) - SGS_production !+ diss_sol - p_dilatation

    CALL print_extrema( AMD_rhs(shift+1:shift+nwlt), nwlt, 'RHS: AMD' )

    CALL print_extrema( sgs_production, nwlt, 'RHS: sgs_production')
!    CALL print_extrema( diss_sol      , nwlt, 'RHS: diss_sol')
!    CALL print_extrema( p_dilatation  , nwlt, 'RHS: p_dilatation')
!    CALL print_extrema( diss_dilat    , nwlt, 'RHS: diss_dilat')

  END SUBROUTINE AMD_compress_rhs


  SUBROUTINE AMD_compress_Drhs(AMD_Drhs, u_p, u_prev, meth )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: AMD_Drhs

  END SUBROUTINE AMD_compress_Drhs

  SUBROUTINE AMD_compress_Drhs_diag(AMD_diag,u_prev,meth)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: AMD_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

  END SUBROUTINE AMD_compress_Drhs_diag





    ! ERIC: local helper function: wrap many of these into their own helper module
   SUBROUTINE calcStrainRateTensors( du, nlocal, S_ij, TRACELESS )
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: nlocal
      REAL (pr), DIMENSION( 3,nlocal, 3), INTENT(IN) :: du
      REAL (pr), DIMENSION(nlocal,6), INTENT(OUT) :: S_ij
      REAL (pr), DIMENSION(nlocal,6), OPTIONAL, INTENT(OUT) :: TRACELESS

      REAL (pr), DIMENSION(nlocal) :: tmp_array
      INTEGER :: i, j, k

      IF( dim .NE. 3 )  CALL error( 'ERROR in keqn_compressible module: CalcStrainRateTensor.  Only valid in 3D')

      k = 0
      DO i = 1, dim
        S_ij(:,i)      = du(i,:,i) ! s_ii
        DO j = i+1, dim
           k= k + 1
           S_ij(:,dim+k)      = 0.5_pr * ( du(i,:,j) + du(j,:,i) ) ! 0.5* (dui/dxj + dui/dxi)
        END DO
      END DO

      IF( PRESENT( TRACELESS )) THEN
        TRACELESS(:,1:6) = S_ij(:,1:6)
        tmp_array = SUM( S_ij(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
        DO i = 1, dim
          TRACELESS(:,i) = TRACELESS(:,i) - tmp_array ! makes it traceless
        END DO
      END IF
   END SUBROUTINE calcStrainRateTensors







   ! Tensor-vector muliplication with 3D symmetric tensor
   PURE FUNCTION calc_u_tau ( vel_loc, tau_ij_loc, nloc ) 
     IMPLICIT NONE 
     INTEGER, INTENT(IN) :: nloc
     REAL (pr), DIMENSION(1:nloc,1:6), INTENT(IN) :: tau_ij_loc
     REAL (pr), DIMENSION(1:nloc,1:3), INTENT(IN) :: vel_loc 
     REAL (pr), DIMENSION(1:nloc,1:3)             :: calc_u_tau
   
     INTEGER :: j  

     !tau_i1*ui = tau_11*u1 + tau_21*u2 + tau_31*u3
     calc_u_tau(:,1) = tau_ij_loc(:,1) * vel_loc(:,1) + tau_ij_loc(:,4) * vel_loc(:,2) + tau_ij_loc(:,5) * vel_loc(:,3) 

     !tau_i2*ui = tau_12*u1 + tau_22*u2 + tau_32*u3
     calc_u_tau(:,2) = tau_ij_loc(:,4) * vel_loc(:,1)  + tau_ij_loc(:,2) * vel_loc(:,2) + tau_ij_loc(:,6) * vel_loc(:,3)
     
     !tau_i3*ui = tau_13*u1 + tau_23*u2 + tau_33*u3
     calc_u_tau(:,3) = tau_ij_loc(:,5) * vel_loc(:,1)  + tau_ij_loc(:,6) * vel_loc(:,2) + tau_ij_loc(:,3) * vel_loc(:,3)

   END FUNCTION calc_u_tau 


   ! - tau_ij * S_ij
   ! Symmetric tensor contraction
   PURE FUNCTION calc_sgs_production ( tau_ij_loc, S_ij_loc, nloc ) 
     IMPLICIT NONE 
     INTEGER, INTENT(IN) :: nloc
     REAL (pr), DIMENSION(nloc,6), INTENT(IN) :: tau_ij_loc, S_ij_loc
     REAL (pr), DIMENSION(nloc)               :: calc_sgs_production 
   
     INTEGER :: j  
     
     calc_sgs_production(:) = - tau_ij_loc(:,1)*S_ij_loc(:,1)     
     DO j = 2,3
        calc_sgs_production(:) = calc_sgs_production(:) - tau_ij_loc(:,j)*S_ij_loc(:,j)     
     END DO
     DO j = 4,6 !symmetric tensor
        calc_sgs_production(:) = calc_sgs_production(:) - 2.0_pr*tau_ij_loc(:,j)*S_ij_loc(:,j)     
     END DO

   END FUNCTION calc_sgs_production



END MODULE SGS_compressible_AMD

