!
! SGS models for compressible flows
!

MODULE SGS_compressible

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
    sgs_compress_read_input, &
    sgs_compress_setup_pde, &              ! Set up the variable counts
    sgs_compress_finalize_setup_pde, &     ! Set up the pde variable mappings (adapt, interpolate, save, etc.)
    sgs_compress_model_setup, &
    sgs_compress_rhs, &
    sgs_compress_drhs, &
    sgs_compress_drhs_diag, &
    sgs_compress_additional_vars, &
    sgs_compress_force

  PRIVATE :: &
    calc_fixed_eddy_visc, &              ! Calculate fixed coefficient smagorinsky eddy viscosity 
    calc_RBEVM_eddy_visc, &              ! Calculate residual-based eddy viscosity 
    calc_NS_momentum_residual 

  INTEGER, PRIVATE :: adaptk_compress
  REAL (pr), PRIVATE :: ksgs_compress_scale

  ! Eddy viscosity
  LOGICAL, PRIVATE :: save_eddy_visc, save_SGSD
  INTEGER, PRIVATE :: n_var_mu_t  

  ! Constant Smagorinsky Coefficients
  REAL (pr), PRIVATE :: &
    Cs_in           = 0.0_pr, &
    Ciso_in         = 0.0_pr, &
    Pra_t_in        = 0.0_pr, &
    Sc_t_in         = 0.0_pr, & 
    C_f_in          = 0.0_pr, &
    C_diss_sol_in   = 0.0_pr, &
    C_diss_dilat_in = 0.0_pr, &
    C_pi_in        = 0.0_pr

  ! Residual-based eddy viscosity 
  REAL (pr), PRIVATE :: Kolmog_const, modeled_grid_ratio

  ! Ksgs-based model
  REAL (pr), DIMENSION(:), ALLOCATABLE, PRIVATE :: Cs, Pra_t, C_f, C_diss_sol, C_diss_dilat, C_pi

  REAL (pr), DIMENSION(1:2), PRIVATE :: &
    Cs_limit           = (/0.0_pr,0.0_pr/), &
    Ciso_limit         = (/0.0_pr,0.0_pr/), &
    Pra_t_limit        = (/0.0_pr,0.0_pr/), &
    Sc_t_limit         = (/0.0_pr,0.0_pr/), & 
    C_f_limit          = (/0.0_pr,0.0_pr/), &
    C_diss_sol_limit   = (/0.0_pr,0.0_pr/), &
    C_diss_dilat_limit = (/0.0_pr,0.0_pr/), &
    C_pi_limit        = (/0.0_pr,0.0_pr/)

  INTEGER, PRIVATE :: &
    Cs_type           = 0, &
    Pra_t_type        = 0, & 
    q_coeff_type      = 1, & 
    Sc_t_type         = 0, & 
    C_f_type          = 0, & 
    C_diss_sol_type   = 0, & 
    C_diss_dilat_type = 0, & 
    C_pi_type        = 0

  LOGICAL, PRIVATE :: filt_C, preclip_K, clip_Cs

! Model numbers
  INTEGER, PROTECTED :: sgsmodel_compress = 0
  INTEGER, PARAMETER :: sgsmodel_compress_none   = 0 ! 0 - none 
  INTEGER, PARAMETER :: sgsmodel_compress_fixSM  = 1 ! 1 - fixed parameter Smagorinsky (fixSM)
  INTEGER, PARAMETER :: sgsmodel_compress_RBEVM  = 2 ! 2 - Residual based eddy viscosity model (Oberai 2014) 
  INTEGER, PARAMETER :: sgsmodel_compress_ksgs   = 3 ! 3 - Dynamic k-equation (Chai 2012) 

CONTAINS

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE sgs_compress_read_input()
    IMPLICIT NONE

    sgsmodel_compress = 0
    call input_integer ('sgsmodel_compress',sgsmodel_compress,'default',' sgsmodel_compress: Selection of compressible SGS model to use.  See sgs_compressible.f90 for options.') 

    IF ( dim .LT. 3 .AND. sgsmodel_compress .NE. sgsmodel_compress_none ) CALL error("Cannot use compressible LES models for dimensionality other than 3")

    ! Set flag from compressible equations module over whether to use the eddy viscosity ERIC: is there a more elegant way to deal with this?
    IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM .OR. & 
          sgsmodel_compress .EQ. sgsmodel_compress_RBEVM .OR. & 
          sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
      use_comp_eddy_visc = .TRUE.
    END IF

    IF ( sgsmodel_compress .GT. 0 ) THEN

      ! All Eddy Viscosity 
      IF( use_comp_eddy_visc ) THEN 
        call input_logical ('save_eddy_visc',save_eddy_visc,'stop','save_eddy_visc: save the eddy viscosity (mu_T)') 
        call input_logical ('save_SGSD',save_SGSD,'stop','save_SGSD: save the subgrid scale dissipations (SijTij, QkRk, DkSk)') 
      END IF

      ! Fixed Smagorinsky
      IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN
        call input_real ('Cs_in',Cs_in,'stop', &
          ' Cs_in ! Eddy viscosity coefficient (for set coefficient)')
        call input_real ('Pra_t_in',Pra_t_in,'stop', &
          ' Pra_t_in ! Turbulent Prandtl number (for set coefficient)')
        call input_real ('Sc_t_in',Sc_t_in,'stop', &
          ' Sc_t_in ! Turbulent Schmidt number (for set coefficient)')
      END IF

      ! RBEVM 
      IF ( sgsmodel_compress .EQ. sgsmodel_compress_RBEVM ) THEN
        call input_real ('Kolmog_const',Kolmog_const,'stop',' Kolmog_const: Kolmogorev constant in the modeled coefficient computation' ) 
        call input_real ('modeled_grid_ratio',modeled_grid_ratio,'stop','modeled_grid_ratio : Ratio of resolution to resolution where u fluctuations are calculated' ) 

        ! Coefficients for condictivity and diffusivity
        call input_real ('Pra_t_in',Pra_t_in,'stop', &
          ' Pra_t_in ! Turbulent Prandtl number (for set coefficient)')

        call input_real ('Sc_t_in',Sc_t_in,'stop', &
          ' Sc_t_in ! Turbulent Schmidt number (for set coefficient)')
      END IF
      
      ! k-eqn based model 
      IF ( sgsmodel_compress .EQ. sgsmodel_compress_ksgs  ) THEN
          call input_integer ('adaptk_compress',adaptk_compress,'stop',' adaptk_compress: adapt on the compressible rho*ksgs variable') 
          ! ERIC: make sure these scales are added
          call input_real ('ksgs_compress_scale',ksgs_compress_scale,'stop','ksgs_compress_scale: Scale coefficient if ksgs is to be adapted on')

          ! Coefficient types
          call input_integer ('Cs_type',Cs_type,'stop', &
            ' Cs_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
          IF(Cs_type .LT. 0 .OR. Cs_type .GT. 3) CALL error('Invalid selection for Cs_type')

          call input_integer ('Pra_t_type',Pra_t_type,'stop', &
            ' Pra_t_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
          IF(Pra_t_type.LT. 0 .OR. Pra_t_type .GT. 3) CALL error('Invalid selection for Pra_t_type')

          call input_integer ('q_coeff_type',q_coeff_type,'stop', &
            ' q_coeff_type ! 1 - 3, coefficient for turbulent heat flux model (Pra_t,1/Pra_t, kappa_s)')
          IF(q_coeff_type .LT. 1 .OR. q_coeff_type.GT. 3) CALL error('Invalid selection for q_coeff_type')

          call input_integer ('Sc_t_type',Sc_t_type,'stop', &
            ' Sc_t_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
          IF( Sc_t_type.LT. 0 .OR. Sc_t_type .GT. 1) CALL error('Invalid selection for Sc_t_type (0-off or 1-const)')

          call input_integer ('C_f_type',C_f_type,'stop', &
            ' C_f_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient, 10 for DSM')
          IF(C_f_type.LT. 0 .OR. C_f_type .GT. 3) CALL error('Invalid selection for C_f_type')

          call input_integer ('C_diss_sol_type',C_diss_sol_type,'stop', &
            ' C_diss_sol_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
          IF(C_diss_sol_type .LT. 0 .OR. C_diss_sol_type .GT. 3) CALL error('Invalid selection for C_diss_sol_type')

          call input_integer ('C_diss_dilat_type',C_diss_dilat_type,'stop', &
            ' C_diss_dilat_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
          IF(C_diss_dilat_type.LT. 0 .OR. C_diss_dilat_type .GT. 3) CALL error('Invalid selection for C_diss_dilat_type')

          call input_integer ('C_pi_type',C_pi_type,'stop', &
            ' C_pi_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient, 10 for YBIII')
          IF(C_pi_type .LT. 0 .OR. C_pi_type .GT. 3) CALL error('Invalid selection for c_pi_type')

          ! Fixed coefficients
          call input_real ('Cs_in',Cs_in,'stop', &
            ' Cs_in ! Eddy viscosity coefficient (for set coefficient)')

          call input_real ('Ciso_in',Ciso_in,'stop', &
            ' Ciso_in ! Eddy viscosity coefficient for modeled isotropic part (for set coefficient)')

          call input_real ('Pra_t_in',Pra_t_in,'stop', &
            ' Pra_t_in ! Turbulent Prandtl number (for set coefficient)')

          call input_real ('Sc_t_in',Sc_t_in,'stop', &
            ' Sc_t_in ! Turbulent Schmidt number (for set coefficient)')

          call input_real ('C_f_in',C_f_in,'stop', &
            ' C_f_in ! SGS transport coefficient (for set coefficient)')

          call input_real ('C_diss_sol_in',C_diss_sol_in,'stop', &
            ' C_diss_sol_in ! SGS dissipation coefficient (for set coefficient)')

          call input_real ('C_diss_dilat_in',C_diss_dilat_in,'stop', &
            ' C_diss_dilat_in ! SGS dilatational dissipation coefficient (for set coefficient)')

          call input_real ('C_pi_in',C_pi_in,'stop', &
            ' C_pi_in ! SGS pressure dilatation coefficient (for set coefficient)')
          
          ! Limits on dynamic coefficients
          call input_real_vector ('Cs_limit',           Cs_limit(1:2),2,'stop',           ' Cs_limit: limits on the dynamic coefficient Cs')  
          call input_real_vector ('Ciso_limit',         Ciso_limit(1:2),2,'stop',         ' Ciso_limit: limits on the dynamic coefficient Ciso')  
          call input_real_vector ('Pra_t_limit',        Pra_t_limit(1:2),2,'stop',        ' Pra_t_limit: limits on the dynamic coefficient Pra_t')  
          call input_real_vector ('Sc_t_limit',         Sc_t_limit(1:2),2,'stop',         ' Sc_t_limit: limits on the dynamic coefficient Sc_t')  
          call input_real_vector ('C_f_limit',          C_f_limit(1:2),2,'stop',          ' C_f_limit: limits on the dynamic coefficient C_f')  
          call input_real_vector ('C_diss_sol_limit',   C_diss_sol_limit(1:2),2,'stop',   ' C_diss_sol_limit: limits on the dynamic coefficient C_diss_sol')  
          call input_real_vector ('C_diss_dilat_limit', C_diss_dilat_limit(1:2),2,'stop', ' C_diss_dilat_limit: limits on the dynamic coefficient C_diss_dilat')  
          call input_real_vector ('C_pi_limit',         C_pi_limit(1:2),2,'stop',         ' C_pi_limit: limits on the dynamic coefficient C_pi')  

          IF ( Cs_limit(1) .GT. Cs_limit(2) ) CALL error('Invalid limits on Cs')
          IF ( Ciso_limit(1) .GT. Ciso_limit(2) )  CALL error('Invalid limits on C_iso')
          IF ( Pra_t_limit(1) .GT. Pra_t_limit(2) ) CALL error('Invalid limits on Pra_t')
          IF ( Sc_t_limit(1) .GT. Sc_t_limit(2) ) CALL error('Invalid limits on Sc_t')
          IF ( C_f_limit(1) .GT. C_f_limit(2) )  CALL error('Invalid limits on C_f')
          IF ( C_diss_sol_limit(1) .GT. C_diss_sol_limit(2) ) CALL error('Invalid limits on C_diss_sol')
          IF ( C_diss_dilat_limit(1) .GT. C_diss_dilat_limit(2) ) CALL error('Invalid limits on C_diss_dilat')
          IF ( C_pi_limit(1) .GT. C_pi_limit(2) ) CALL error('Invalid limits on C_pi')


          call input_logical ('filt_C', filt_C, 'stop', &
            ' filt_C ! use lowpass filtering for pseudo-volume averaging of coefficients')

          call input_logical ('preclip_K', preclip_K, 'stop', &
            ' preclip_K ! clip Ksgs to positive values in pre-processing')

          call input_logical ('clip_Cs', clip_Cs, 'stop', &
            ' clip_Cs ! clip Cs (non-negative) if true')

          call input_logical ('deltaMij',deltaMij,'stop', &
            '  deltaMij, Mij definition including delta^2')

      END IF


    END IF
  END SUBROUTINE sgs_compress_read_input

   !  Setup the compressible pde equations, registering all of the variables
   SUBROUTINE  sgs_compress_setup_pde () 
      USE variable_mapping
      IMPLICIT NONE
      
      IF (par_rank.EQ.0) THEN
        PRINT * ,''
         PRINT *, '******************* Setting up PDE ******************'
         PRINT * ,'            USING COMPRESSIBLE SCALES MODEL'
         PRINT *, '*****************************************************'
      END IF

      IF( use_comp_eddy_visc .AND. save_eddy_visc ) THEN 
        CALL register_var( 'Mu_turb',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.FALSE.,.FALSE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
      END IF

      IF ( sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
        ! k_sgs 
        CALL register_var( 'Rho_Ksgs',  integrated=.TRUE.,  adapt=(/adaptk_compress .GT. 0,adaptk_compress .GT. 0/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
      END IF

   END SUBROUTINE  sgs_compress_setup_pde



   !  Setup the compressible pde equations: set mappings (indices, adapt, interpolate, save)
   !    start_integrated: indice in u-array to start the contiguous block of integrated compressible equations 
   !    start_additional: indice in u-array to start the contiguous block of additional compressible variables 
   SUBROUTINE  sgs_compress_finalize_setup_pde()
      USE variable_mapping
      IMPLICIT NONE

      n_var_mu_t = get_index('Mu_turb')
      n_var_K = get_index('Rho_Ksgs')
   
   END SUBROUTINE  sgs_compress_finalize_setup_pde

    !
    ! Intialize sgs model
    ! This routine is called once in the first
    ! iteration of the main time integration loop.
    ! weights and model filters have been setup for first loop when this routine is called.
    !
  SUBROUTINE sgs_compress_model_setup( nlocal )
    USE wlt_trns_vars      ! indx_DB 
    USE wlt_trns_mod       ! delta_from_mask
    USE curvilinear
    USE parallel
    USE equations_compressible_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER, SAVE        :: nlocal_last = 0
    INTEGER              :: i, k, ii, j, j_df, wlt_type, face_type, idim
    REAL (pr)            :: tmp1, tmp2

    ! Allocate eddy viscosity terms in the compressible equations
    IF ( use_comp_eddy_visc .AND. nlocal /= nlocal_last) THEN

      IF( ALLOCATED(mu_turb) )         DEALLOCATE( mu_turb )
                                       ALLOCATE(   mu_turb(1:nlocal) )

      IF( ALLOCATED(kk_turb) )         DEALLOCATE( kk_turb )
                                       ALLOCATE(   kk_turb(1:nlocal) )

      IF( ALLOCATED(bD_turb) )         DEALLOCATE( bD_turb )
      IF( Nspec > 1          )         ALLOCATE(   bD_turb(1:nlocal) )
                                 
    END IF
    
    ! Set up Ksgs model: ERIC: some of these might not be needed since we have turb dissipation
    IF ( sgsmodel_compress .EQ. sgsmodel_compress_ksgs  .AND. nlocal /= nlocal_last) THEN
      IF( ALLOCATED(Cs) )             DEALLOCATE( Cs )
                                      ALLOCATE(   Cs(1:nlocal) )

      IF( ALLOCATED(Pra_t) )          DEALLOCATE( Pra_t )
                                      ALLOCATE(   Pra_t(1:nlocal) )

      IF( ALLOCATED(C_f) )            DEALLOCATE( C_f )
                                      ALLOCATE(   C_f(1:nlocal) )

      IF( ALLOCATED(C_diss_sol) )     DEALLOCATE( C_diss_sol )
                                      ALLOCATE(   C_diss_sol(1:nlocal) )

      IF( ALLOCATED(C_diss_dilat) )   DEALLOCATE( C_diss_dilat )
                                      ALLOCATE(   C_diss_dilat(1:nlocal) )

      IF( ALLOCATED(C_pi) )           DEALLOCATE( C_pi )
                                      ALLOCATE(   C_pi(1:nlocal) )
    END IF

    ! Setup filter widths 
    CALL sgs_delta_setup( nlocal )
    
    nlocal_last = nlocal
  END SUBROUTINE  sgs_compress_model_setup


  SUBROUTINE sgs_compress_rhs(sgs_rhs,u_integrated, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_rhs
    INTEGER, INTENT(IN) :: meth 

  END SUBROUTINE sgs_compress_rhs


  SUBROUTINE sgs_compress_Drhs(sgs_Drhs, u_p, u_prev, meth )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_Drhs

  END SUBROUTINE sgs_compress_Drhs

  SUBROUTINE sgs_compress_Drhs_diag(sgs_diag,u_prev,meth)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

  END SUBROUTINE sgs_compress_Drhs_diag

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE sgs_compress_additional_vars( t_local, flag )
    USE field
    USE equations_compressible_vars
    IMPLICIT NONE

    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

    IF( use_comp_eddy_visc .AND. save_eddy_visc ) THEN 
      u(:,n_var_mu_t) = mu_turb(:) 
    END IF

  END SUBROUTINE sgs_compress_additional_vars


  ! Pre processing: any calculation of terms or coefficients static for the whole timestep
  SUBROUTINE  sgs_compress_force ( u_in, nlocal)
    USE util_vars        ! dA
    USE parallel
    USE variable_mapping 
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in

    IF ( use_comp_eddy_visc ) THEN 
       CALL calc_eddy_viscosity( u_in ) 
    END IF


  END SUBROUTINE sgs_compress_force

  ! Calc eddy viscosity
  SUBROUTINE calc_eddy_viscosity( u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    USE equations_compressible_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in

    REAL (pr), DIMENSION(nwlt)               :: cp_glob 
    INTEGER :: l

    ! Calculate the eddy viscosity

    IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN 
      mu_turb(:) = calc_fixed_eddy_visc( u_in ) 
    ELSE IF ( sgsmodel_compress .EQ. sgsmodel_compress_RBEVM ) THEN 
      mu_turb(:) = calc_RBEVM_eddy_visc( u_in ) 
    END IF
    
    ! Calculation of conductivity. Could use an averaging function 
    cp_glob(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) cp_glob(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       cp_glob(:) = cp_glob(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    kk_turb(:) = cp_glob(:) * mu_turb(:) / Pra_t_in
    IF(Nspec>1) bD_turb(:) = mu_turb(:) / Sc_t_in

    CALL print_extrema ( mu_turb, nwlt, "mu_turb" )
    CALL print_extrema ( kk_turb, nwlt, "kk_turb" )
    IF(Nspec>1)CALL print_extrema ( bD_turb, nwlt, "bd_turb" )

  END SUBROUTINE calc_eddy_viscosity

  ! Constant Ceofficient Smagorinsky 
  FUNCTION calc_fixed_eddy_visc( u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in

    REAL(pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod
    REAL (pr), DIMENSION(nwlt)               :: calc_fixed_eddy_visc
    INTEGER :: i,l


    ! Calculate modulus of strain rate
    DO i = 1,dim
       v(1:nwlt,i) = u_in(1:nwlt,n_mom(i)) / u_in(1:nwlt,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 

    ! Calculate the eddy viscosity
    calc_fixed_eddy_visc(:) = u_in(:,n_den) * ( delta(:) * Cs_in )**2 * smod(:)

  END FUNCTION calc_fixed_eddy_visc


  ! Residual Based Eddy Viscosity model 
  FUNCTION calc_RBEVM_eddy_visc( u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(nwlt)               :: calc_RBEVM_eddy_visc

    REAL (pr), DIMENSION(nwlt)               :: VMS_fine_scale
    REAL (pr), DIMENSION(1:nwlt,1:4)         :: spatial_avg     ! Spatially averaged quantities (here we use local top-hat filtering) 
    REAL (pr), DIMENSION(1:nwlt,1:3)         :: res             ! Momentum equation residual 
    REAL (pr), DIMENSION(nwlt)               :: tau, lam, lam2, inv_mach 
    INTEGER :: i,l, idim
    REAL (pr) :: coeff
    REAL (pr), PARAMETER :: PI = 3.1415926533589793_pr 

    ! Modeled fine scale fluctuation magnitude: |u'|

    
    spatial_avg(:,1) = SUM( u_in(:,n_mom(1:dim))**2, DIM=2 )/(u_in(:,n_den)*u_in(:,n_den))  !|u|^2
    spatial_avg(:,2) = u_in(:,n_den) 
    CALL fraction_avg1( spatial_avg(:,3), mu_in(1:Nspec), u_in )
    spatial_avg(:,4) = 1.0_pr !calc_speed_of_sound  ! ERIC: use helper function 
    ! ERIC: does this need to be positive preserving?
    CALL print_extrema (spatial_avg(:,1), nwlt, "|u_prime|" )
    CALL print_extrema (spatial_avg(:,2), nwlt, "den" )
    CALL print_extrema (spatial_avg(:,3), nwlt, "mu" )
    CALL print_extrema (spatial_avg(:,4), nwlt, "sos" )

    CALL mdl_filt_by_type( spatial_avg(:,1:4),4,TESTfilter)
    CALL print_extrema (spatial_avg(:,1), nwlt, "|u_prime|" )
    CALL print_extrema (spatial_avg(:,2), nwlt, "den" )
    CALL print_extrema (spatial_avg(:,3), nwlt, "mu" )
    CALL print_extrema (spatial_avg(:,4), nwlt, "sos" )

    ! Tau calculation
    inv_mach(:) = 1.0_pr / ( SQRT( spatial_avg(:,1) ) / spatial_avg(:,4) +1.0e-8_pr )
    lam2(:) = SQRT( 4.0_pr / (delta(:)*delta(:)) * spatial_avg(:,1) )  ! 4/h^2 <|u|^2>
    lam(:) = lam2(:) * SQRT( 1.0_pr + 2.0_pr*(inv_mach(:)*inv_mach(:)) + inv_mach(:)*SQRT(4.0_pr + (inv_mach(:)*inv_mach(:))) )
    lam(:) = ( 1.0_pr - EXP(-1.0_pr/inv_mach(:)) )/lam(:) + ( EXP(-1.0_pr/inv_mach(:)) )/lam2(:)   ! 1/lam, reuse
    lam(:) = 1.0_pr / lam(:)
    tau(:) = ( lam(:)*lam(:) + Kolmog_const * ( 4.0_pr * spatial_avg(:,3) / ( delta(:)*delta(:)*spatial_avg(:,2) ) )**2.0_pr )**-0.5_pr 
    CALL print_extrema ( tau, nwlt, "tau" )

    ! Residual calculation
    CALL calc_NS_momentum_residual( res(:,1:dim), u_in ) 

    ! In-place calculation to then take the norm of this vector
    DO idim = 1,dim
      res(:,idim) = - tau(:) / u_in(:,n_den) !* res(:,idim) ! ERIC: what about the P operator? 
      CALL print_extrema ( res(:,idim), nwlt, "res" )
    END DO
    VMS_fine_scale(:) = SQRT( SUM( res(:,1:dim)**2, DIM=2 ) )
    CALL print_extrema ( VMS_fine_scale, nwlt, "|u_prime|" )

    ! Coefficient
    coeff = 2.0_pr / ( 3.0_pr * SQRT( 3.0_pr ) * PI ) * Kolmog_const**(-1.5) / SQRT(1.0_pr - modeled_grid_ratio**(-0.6666666666667_pr) )
    IF ( par_rank .EQ. 0 ) PRINT *, 'RBEVM coefficient:', coeff

    ! Eddy viscosity
    calc_RBEVM_eddy_visc(:) = coeff * delta(:) * VMS_fine_scale
    CALL print_extrema ( calc_RBEVM_eddy_visc, nwlt, "RBEV" )

  END FUNCTION calc_RBEVM_eddy_visc

  ! Calculate NS momentum equation residual 
  SUBROUTINE calc_NS_momentum_residual( residual, u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION(1:nwlt,1:dim), INTENT(OUT)          :: residual 

    REAL (pr), DIMENSION (nwlt,n_integrated) :: u_mom_prev

    REAL (pr), DIMENSION (nwlt*n_integrated) :: NS_rhs
    INTEGER :: idim, ie, shift

    REAL (pr), SAVE :: dt_prev = -1.0_pr
    

    ! zero out eddy viscosities for proper calculation of the Navier-stokes residual ERIC: for safety, cache the data somewhere and replace?
    mu_turb = 0.0_pr
    kk_turb = 0.0_pr
    IF(Nspec>1) bD_turb = 0.0_pr

    ! Calculate residual from RHS, high order ERIC: would low order be sufficient?
print *, 'CHECK: ',size(u_in), shape(u_in)
    ! better way to do this?
    n = nwlt*n_integrated
    ne = n_integrated
    ng = nwlt
    CALL navier_stokes_rhs ( NS_rhs,u_in, 1 ) !ERIC: this is largely incompatible with Brinkman (also will cause large residual with Freund) and inflow BCs 

    ! Populate output array
    DO idim = 1,dim
      shift = (n_mom(idim)-1)*nwlt   
      residual(:,idim) = NS_rhs(shift+1:shift+nwlt)
    END DO

    ! Temporal derivative ! ERIC: is this low order approximation sufficient?
    ! ERIC: estimation of residual is flawed, especially for restart (what is dt and prev timestep)
    DO idim = 1,dim
      IF( dt_prev .LT. 0.0_pr ) THEN ! first timestep 
        u_mom_prev(1:nwlt,idim) = u_in(:,n_mom(idim)) 
      ELSE
        u_mom_prev(1:nwlt,idim) = u_prev_timestep(shift+1:shift+nwlt)
      END IF
    END DO
    ! Initialize dt_prev
    IF( dt_prev .LT. 0.0_pr ) THEN !dt_prev = dt  ! ERIC: this could cause issues with an improper restart
      DO idim = 1,dim
        residual(:,idim) = 0.0_pr 
      END DO
    ELSE
      DO idim = 1,dim
        residual(:,idim) = ( u_in(:,n_mom(idim)) - u_mom_prev(:,idim) ) / dt_prev - residual(:,idim) 
      END DO
    END IF
    CALL print_extrema ( mu_turb, nwlt, "mu_turb" )

    dt_prev = dt

  END SUBROUTINE calc_NS_momentum_residual 


END MODULE SGS_compressible
