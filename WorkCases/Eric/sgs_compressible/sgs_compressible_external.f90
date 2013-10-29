!* SGS Compressible Module for Navier-Stokes Equations 5/28/2013                    *
!*   - Dynamic Smagorinsky (Moin 1991) closure, least-squares approach (Lilly 1992) *
!*   - Only valid for a single species                                              *
!************************************************************************************

MODULE SGS_compressible
  !
  ! SGS models for isotropic turbulence
  ! Boulder, 21 April 2009
  !
  USE precision
  USE input_file_reader
  USE io_3D_vars
  USE pde
  USE share_consts
  USE share_kry
  USE util_mod
  USE vector_util_mod
  USE wavelet_filters_vars
  USE wavelet_filters_mod
  USE spectra_module
  USE penalization
  USE parallel

  !ERIC: cull the variable listing once GDM routine is written
  LOGICAL :: compressible_SCALES
  REAL (pr), DIMENSION (:,:) , ALLOCATABLE :: sgs_mdl_force_cmp

  INTEGER, PUBLIC :: n_var_compressible_SGS       ! number of addittional equations solved for SGS model
  INTEGER, PUBLIC :: n_var_compressible_Ilm       ! location of Ilm  in u array
  INTEGER, PUBLIC :: n_var_compressible_Imm       ! location of Imm  in u array
  INTEGER, PUBLIC :: n_var_compressible_Ikn       ! location of Ilm  in u array
  INTEGER, PUBLIC :: n_var_compressible_Inn       ! location of Imm  in u array
  INTEGER, PUBLIC :: n_var_compressible_K         ! location of Ksgs  in u array
  
  !INTEGER, PUBLIC :: n_var_SGSD      ! Local SGS      Dissipation                ! Spatial Adaptive Epsilon
  !INTEGER, PUBLIC :: n_var_RD        ! Local Resolved Dissipation                ! Spatial Adaptive Epsilon
  LOGICAL, PUBLIC :: adaptK                                                    ! Spatial Adaptive Epsilon
  !LOGICAL, PUBLIC :: saveSGSD                                                    ! Spatial Adaptive Epsilon
  !REAL (pr), PUBLIC :: EpsSpatial_Forcing_TimeScale                              ! Spatial Adaptive Epsilon


  !INTEGER   :: SGS_TimeIntegrationType, N_SGS_TimeIntegration
  !INTEGER   :: mdl_form
  !INTEGER   :: Ceps_model                        ! 0 - fixed coefficient, 1 - dynamic Bardina-like scaling, 2 - dynamic Germano-like scaling
  !REAL (pr) :: nu                                ! kinematic viscosity (1/Re) - replaced global with local, dynamic mu passed from user_case 
  !REAL (pr) :: Cs                                ! Smagorinsky model coefficient   !ERIC: made local
  REAL (pr) :: ksgs_bc_ic                      !IC/BC scalar value for ksgs
  !REAL (pr) :: one_Pra_t                                ! Smagorinsky model coefficient
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: Cs, Pra_t, C_f, C_diss_sol  !global for implicit formulations 
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: C_diss_dilat, C_pi
  REAL (pr) :: Cs_in, Pra_t_in, C_f_in, C_diss_sol_in     !Model coefficients for set coefficients, or upper limits for dynamic
  REAL (pr) :: Ciso_in                                    ! Smagorinsky model coefficient, isotropic part
  REAL (pr) :: C_diss_dilat_in, C_pi_in  
  LOGICAL   ::  limit_C                                   ! Enforce upper limit on the magnitude of model coefficients 
  LOGICAL   ::  filt_C
  LOGICAL   ::  lagrangian_avg    ! use lagrangian path averaging for Cs and Pra_t
  REAL (pr) ::  rlx_coeff    ! Relaxation coefficient timescale for lagrangian path averaging
  REAL (pr) ::  diff_coeff    ! diffusion coefficient lengthscale for lagrangian path averaging
  LOGICAL   ::  postclip_K                !clip K to positive values in post processing 
  INTEGER   :: Cs_type, Pra_t_type, C_f_type, C_diss_sol_type,C_diss_dilat_type, C_pi_type  !coefficient controls
  INTEGER   :: q_coeff_type, mdl_int_type       
  LOGICAL   ::  deltaMij
  LOGICAL   ::  ksgs_initialize, lagrange_initialize 
  REAL (pr) ::  delta_L2weight
  !REAL (pr) :: LDMtheta                          ! time constant for Langrangian model
  !REAL (pr) :: CI                                ! CI, langrangian model diffusion scale coefficient
  !REAL (pr) :: C_eps_sgs, C_nu_art_k, delta_L2weight
  !REAL (pr) :: alpha_k                           ! portion of the SGS kinetic energy
  !LOGICAL   :: adaptIlm, adaptImm, adaptk, SpaceTimeAvg, deltaMij
  !LOGICAL   :: print_SGS_stats                   ! if true SGS stats will be printed
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: delta
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nuI, one_t_rlx1, one_t_rlx2
  !REAL (pr), DIMENSION (:) , ALLOCATABLE :: nuK, kprod_coeff, eps_sgs
   !  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nutK ! as nu_t for turbulent diffusion in Ksgs equation (by Giuliano Oct 2011)




!------------------ GDM  --------------------------------------------------------
  REAL (pr) :: total_neg_sgs_diss, backscatter_frac 
  !REAL (pr) :: total_resolved_diss, total_sgs_diss
  !REAL (pr) :: total_residual_diss, total_Leonard_diss     ! by Giuliano
  REAL (pr) :: Mcoeff                                      ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps
  LOGICAL   :: clip_nu_nut                                 ! if true clip nu + nu_t  in the sgs modeling
  LOGICAL   :: clip_Cs                                     ! if true clip  in the sgs modeling
  !LOGICAL   :: Lijtraceless,Mijtraceless                   ! make Lij and Mij traceless in Dyn model
  !LOGICAL   :: DynSmodGridFilt                             !if true |S| is based on grid filt in nu_t=Cdyn|S|
  !LOGICAL   :: DynSmodGridFiltS                            !if true S is based on grid filt in tauij = -2 nu_t Sij
  !LOGICAL   :: DynMdlFiltLijLast                           ! if true Lij=(ugrid ugrid - u_test u_test )_test
                                                           ! else  Lij=(ugrid ugrid)_test - u_test u_test 

!---------------------------------   Ksgs based models  -----------------------------------------
  !REAL (pr) :: total_Ksgs, Ksgs_init
  !LOGICAL   :: uniform_C_nu                                ! if true C_nu uniform in LDKM modeling

!------------------------------------------------------------------------------------------------

! Adaptive eps
  !LOGICAL :: do_const_diss   ! implement constant SGS dissipation
  !LOGICAL :: do_const_k      ! implement constant k_SGS
  !LOGICAL :: model_rescale   ! if .TRUE. - rescale model
  !REAL(pr):: Psgs_diss       ! Percent SGS dissipation
  !REAL(pr):: Psgs_diss_goal  ! Goal for percent SGS dissipation read from input file
  !REAL(PR):: q_eps           ! temporal filtering factor for eps change
  !REAL(PR):: eps_min,eps_max !Allowable range for eps to change 
  !REAL(PR):: sgs_gain        ! gain for modifying nu_t
  !REAL(PR):: Ilm_gain        ! gain for modifying Ilm
  !REAL(PR):: max_eps_scale   ! max change in (eps/eps_old)**2 -1.0

! Model numbers
  INTEGER :: sgsmodel_compressible   
  INTEGER, PARAMETER:: sgsmodel_compressible_none  = 0 ! 0 - none 
  INTEGER, PARAMETER:: sgsmodel_compressible_fixSM = 1 ! 1 - fixed parameter Smagorinsky (fixSM)
  !INTEGER, PARAMETER:: sgsmodel_dynSM = 2 ! 2 - local dynamic Smagorinsky model (dynSM)
  INTEGER, PARAMETER:: sgsmodel_compressible_GDM   = 2 ! 3 - global dynamic Smagorinsky (GDM), 
  !INTEGER, PARAMETER:: sgsmodel_LDM   = 4 ! 4 - Lagrangian dynamic Smagorinsky model (LDM)
  !INTEGER, PARAMETER:: sgsmodel_DSM   = 5 ! 5 - dynamic structure model (DSM), 
  !INTEGER, PARAMETER:: sgsmodel_LKM   = 6 ! 6 - localized kinetic energy based model (LKM)
  !INTEGER, PARAMETER:: sgsmodel_LDKMB = 7 ! 7 - localized dynamic(based on Bardina) kinetic energy based model (LDKMB)
  INTEGER, PARAMETER:: sgsmodel_compressible_LDKM = 3 ! 8 - localized dynamic(based on Germano) kinetic energy based model (LDKM)


CONTAINS

  !
  ! In SGS_setup() we setup all the varaibles necessary for SGS 
  !
  ! The following variables must be setup in this routine:
  !
  !
  ! n_var_SGS        ! 
  !
  !
  !
  !

  SUBROUTINE  SGS_compressible_setup (ireg)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ireg
   
    INTEGER :: i 
    
    IF(ireg == 0) THEN
       n_var_compressible_SGS = 0
       IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
            n_var_compressible_SGS = n_var_compressible_SGS + 1
       END IF
       IF(lagrangian_avg) THEN
            n_var_compressible_SGS = n_var_compressible_SGS + 4   ! 2 for C_s and 2 for Pra_t
       END IF
    ELSE      
       !IF(sgsmodel_compressible <= sgsmodel_GDM) mdl_form = 0 

       IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
          IF(lagrangian_avg) THEN
             n_var_compressible_K  = n_integrated - 4       ! location of Ksgs  in u array
          ELSE
             n_var_compressible_K  = n_integrated           ! location of Ksgs  in u array (no lagrangian averaging)
          END IF

          WRITE (u_variable_names(n_var_compressible_K), u_variable_names_fmt)   'Ksgs  '
          IF(adaptK) n_var_adapt(n_var_compressible_K ,1)  = .TRUE. !adapt on k too
          n_var_interpolate(n_var_compressible_K,:) = .TRUE. 
          IF(IC_restart_mode .LE. 1 ) THEN
              n_var_req_restart(n_var_compressible_K) = .TRUE. 
          ELSE
              n_var_req_restart(n_var_compressible_K) = .FALSE. 
          END IF
          n_var_save(n_var_compressible_K) = .TRUE. 
          IF(adaptK)scaleCoeff(n_var_compressible_K)  = 1.0_pr

       END IF

       IF(lagrangian_avg) THEN  ! Lagrangian averaging for C_s and Pra_t
          n_var_compressible_Ilm  = n_integrated - 3       ! location of Ksgs  in u array, does not account for 
          n_var_compressible_Imm  = n_integrated - 2       ! location of Ksgs  in u array, does not account for 
          n_var_compressible_Ikn  = n_integrated - 1       ! location of Ksgs  in u array, does not account for 
          n_var_compressible_Inn  = n_integrated       ! location of Ksgs  in u array, does not account for 

          WRITE (u_variable_names(n_var_compressible_Ilm), u_variable_names_fmt)   'Ilm  '
          WRITE (u_variable_names(n_var_compressible_Imm), u_variable_names_fmt)   'Imm  '
          WRITE (u_variable_names(n_var_compressible_Ikn), u_variable_names_fmt)   'Ikn  '
          WRITE (u_variable_names(n_var_compressible_Inn), u_variable_names_fmt)   'Inn  '
          n_var_adapt(n_var_compressible_Ilm ,1)  = .FALSE. 
          n_var_adapt(n_var_compressible_Imm ,1)  = .FALSE. 
          n_var_adapt(n_var_compressible_Ikn ,1)  = .FALSE. 
          n_var_adapt(n_var_compressible_Inn ,1)  = .FALSE. 

          n_var_interpolate(n_var_compressible_Ilm,:) = .TRUE. 
          n_var_interpolate(n_var_compressible_Imm,:) = .TRUE. 
          n_var_interpolate(n_var_compressible_Ikn,:) = .TRUE. 
          n_var_interpolate(n_var_compressible_Inn,:) = .TRUE. 
          IF(IC_restart_mode .LE. 1 ) THEN
              n_var_req_restart(n_var_compressible_Ilm) = .TRUE. 
              n_var_req_restart(n_var_compressible_Imm) = .TRUE. 
              n_var_req_restart(n_var_compressible_Ikn) = .TRUE. 
              n_var_req_restart(n_var_compressible_Inn) = .TRUE. 
          ELSE
              n_var_req_restart(n_var_compressible_Ilm) = .FALSE. 
              n_var_req_restart(n_var_compressible_Imm) = .FALSE. 
              n_var_req_restart(n_var_compressible_Ikn) = .FALSE. 
              n_var_req_restart(n_var_compressible_Inn) = .FALSE. 
          END IF
          n_var_save(n_var_compressible_Ilm) = .TRUE. 
          n_var_save(n_var_compressible_Imm) = .TRUE. 
          n_var_save(n_var_compressible_Ikn) = .TRUE. 
          n_var_save(n_var_compressible_Inn) = .TRUE. 

       END IF  

       IF (par_rank.EQ.0) THEN
          PRINT * ,''; PRINT * ,''
          PRINT *, 'PRINT   from   SUBROUTINE SGS_setup'
          PRINT *, '************** Setting up SGS module ****************'
          PRINT * ,' SGS Compressible module'
          PRINT *, '*****************************************************'
          PRINT *, 'n_var_compressible_SGS         = ',  n_var_compressible_SGS
          !IF( (do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol) .AND. saveSGSD ) THEN
          !PRINT *, 'n_var_SGSD        = ',  n_var_SGSD
          !PRINT *, 'n_var_RD          = ',  n_var_RD
          !END IF
          PRINT *, '- - - - - - - - - - - - - - - - - -'
          PRINT *, 'n_integrated      = ',n_integrated 
!          PRINT *, 'n_time_levels     = ',n_time_levels !no longer in use, left for backward compatibility        
!          PRINT *, 'n_var_time_levels = ',n_var_time_levels !no longer in use, left for backward compatibility        
          PRINT *, 'n_var_additional  = ',n_var_additional   
          PRINT *, 'n_var             = ',n_var 
          PRINT *, 'n_var_exact       = ',n_var_exact 
          PRINT *, '*******************Variable Names*******************'
          DO i = 1,n_var
             WRITE (*, u_variable_names_fmt) u_variable_names(i)
          END DO
          PRINT *, '****************************************************'
       END IF



   END IF   ! IF(ireg == 0)    
  END SUBROUTINE SGS_compressible_setup



  !
  ! read variables from input file for this user case 
  !
  SUBROUTINE  SGS_compressible_read_input()
    USE parallel
    IMPLICIT NONE

    INTEGER   :: io_status, eps_status
    REAL (pr) :: tmp_eps     
     
    call input_logical ('compressible_SCALES',compressible_SCALES,'stop', 'compressible_SCALES:  T - use compressible SCALES model')

   !ERIC: use print stats
   !print_SGS_stats = .FALSE.  !also used for incompressible
   !call input_logical ('print_SGS_stats', print_SGS_stats, 'default', &
   !    ' !if true SGS statisitics will be printed')


   call input_integer ('SGS_compressible_model',sgsmodel_compressible,'stop', &
       ' SGS_compressible_model,  0 = no model, 1 = constant coefficient, 2 = GDM Smagorinsky')

   !call input_integer ('SGS_mdl_form',mdl_form,'stop', &
   !    ' SGS_mdl_form,  only relevant to sgsmodel > 3')

   !call input_integer ('SGS_TimeIntegrationType',SGS_TimeIntegrationType,'stop', &
   !    ' SGS_TimeIntegrationType of SGS term: 0 - explicit 1st order, 1 - semi-implicit 1st order, 2 - semi-implicit 2nd order')

   !call input_logical ('Lijtraceless', Lijtraceless, 'stop', &
   !    ' Lijtraceless ! make Lij traceless in dyn sgs model')

   !call input_logical ('Mijtraceless', Mijtraceless, 'stop', &
   !    ' Mijtraceless ! make Mij traceless in dyn sgs model')

   !Here we don't use an explicit grid filter

   !call input_logical ('DynSmodGridFilt', DynSmodGridFilt, 'stop', &
   !    ' DynSmodGridFilt !if true |S| is based on grid filt in nu_t=Cdyn|S|')

   !call input_logical ('DynSmodGridFiltS', DynSmodGridFiltS, 'stop', &
   !    ' DynSmodGridFiltS !if true S is based on grid filt in tauij = -2 nu_t Sij')

   !call input_logical ('DynMdlFiltLijLast', DynMdlFiltLijLast, 'stop', &
   !    ' ! if true Lij=(ugrid ugrid - u_test u_test )_test ! else  Lij=(ugrid ugrid)_test - u_test u_test')

   !call input_real ('Mcoeff', Mcoeff, 'stop', &
   !     ' Mcoeff ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps')
   !     ! also used is LDKMB and LDKM models 

   !do_const_diss = .FALSE. !default
   !call input_logical ('do_const_diss',do_const_diss,'default', &
   !    ' Adjust eps for constant dissipation')

   !do_const_k = .FALSE. !default
   !call input_logical ('do_const_k',do_const_k,'default', &
   !    ' Adjust eps for constant k_SGS')


   !K-Equation coefficients (and upper limits) ERIC: replace SGS_model_coeff
   !with below

   call input_real ('Cs_in',Cs_in,'stop', &
        ' Cs_in ! Eddy viscosity coefficient (for set coefficient) or upper limit (for dynamic)')

   call input_real ('Ciso_in',Ciso_in,'stop', &
        ' Ciso_in ! Eddy viscosity coefficient for modeled isotropic part (for set coefficient) or upper limit (for dynamic)')

   call input_real ('Pra_t_in',Pra_t_in,'stop', &
        ' Pra_t_in ! Turbulent Prandtl number (for set coefficient) or upper limit (for dynamic)')

   call input_real ('C_f_in',C_f_in,'stop', &
        ' C_f_in ! SGS transport coefficient (for set coefficient) or upper limit (for dynamic)')

   call input_real ('C_diss_sol_in',C_diss_sol_in,'stop', &
        ' C_diss_sol_in ! SGS dissipation coefficient (for set coefficient) or upper limit (for dynamic)')

   call input_real ('C_diss_dilat_in',C_diss_dilat_in,'stop', &
        ' C_diss_dilat_in ! SGS dilatational dissipation coefficient (for set coefficient) or upper limit (for dynamic)')

   call input_real ('C_pi_in',C_pi_in,'stop', &
        ' C_pi_in ! SGS pressure dilatation coefficient (for set coefficient) or upper limit (for dynamic)')

   call input_integer ('Cs_type',Cs_type,'stop', &
       ' Cs_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
       
   call input_integer ('Pra_t_type',Pra_t_type,'stop', &
       ' Pra_t_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('q_coeff_type',q_coeff_type,'stop', &
       ' q_coeff_type ! 1 - 3, coefficient for turbulent heat flux model (Pra_t,1/Pra_t, kappa_s)')
       IF(q_coeff_type .LT. 1 .OR. q_coeff_type .GT.3) THEN
          q_coeff_type = 1
          IF(par_rank .EQ. 0) PRINT *, 'WARNING: unknown q_coeff_type, use',q_coeff_type 
       END IF

   call input_integer ('C_f_type',C_f_type,'stop', &
       ' C_f_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('C_diss_sol_type',C_diss_sol_type,'stop', &
       ' C_diss_sol_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('C_diss_dilat_type',C_diss_dilat_type,'stop', &
       ' C_diss_dilat_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('C_pi_type',C_pi_type,'stop', &
       ' C_pi_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('mdl_int_type',mdl_int_type,'stop', &
       ' mdl_int_type ! 1 - 2, time integration type for SGS models: 1 - expicit, 2 - implicit dissipation, 3- implicit')
       IF(mdl_int_type .LT. 1 .OR. mdl_int_type .GT.3) THEN
          mdl_int_type = 1
          IF(par_rank .EQ. 0) PRINT *, 'WARNING: unknown time integration type for models, using explicit', mdl_int_type
       END IF

   call input_logical ('filt_C', filt_C, 'stop', &
        ' filt_C ! use lowpass filtering for pseudo-volume averaging of coefficients') 

   call input_logical ('postclip_K', postclip_K, 'stop', &
        ' postclip_K ! clip Ksgs to positive values in post-processing') 

   call input_logical ('clip_nu_nut', clip_nu_nut, 'stop', &
        ' clip_nu_nut ! clip nu+ nu_t if true')
   
   call input_logical ('clip_Cs', clip_Cs, 'stop', &
        ' clip_Cs ! clip Cs (non-negative) if true')

   call input_logical ('deltaMij',deltaMij,'stop', &
        '  deltaMij, Mij definition including delta^2')

   delta_L2weight = 0.0_pr
   call input_real ('delta_L2weight',delta_L2weight,'default', &
        '  delta_L2weight, parameter for additional weighting  to find global model coefficient, i.e. <delta^(delta_L2weight) Lij Mij>')
   ! Negative values put more emphasis on small scale region, positive on large scale.  
   ! Since dissipation happens at small scale, it makes sence to use delta_L2weight = -3.0_pr


   call input_real ('Mcoeff', Mcoeff, 'stop', &
        ' Mcoeff ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps')
   
   lagrangian_avg = .FALSE.   !ERIC: eventually extend lagrangian averaging to GDM 
   IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
      call input_logical ('adaptK',adaptK,'stop', &
           '  adaptK, Adapt on sgs kinetic energy k')
      call input_logical ('ksgs_initialize',ksgs_initialize,'stop', &
           '  ksgs_initialize: initialize K_sgs at a background state')
      call input_logical ('lagrangian_avg', lagrangian_avg, 'stop', &
           ' lagrangian_avg ! use lagrangian path averaging for Cs and Pra_t') 
   END IF
   IF(lagrangian_avg) THEN 
      call input_logical ('lagrange_initialize',lagrange_initialize,'stop', &
           '  lagrangian_initialize: initialize lagrangian averaged terms to zero')

      call input_real ('rlx_coeff',rlx_coeff,'stop', &
          ' rlx_coeff ! relaxation time scale coefficient for lagrangian path averaging')

      call input_real ('diff_coeff',diff_coeff,'stop', &
          ' diff_coeff ! diffusive length scale coefficient for lagrangian path averaging')
    END IF


   ! Spatial Adaptive Epsilon
   !************** variables specific to Spatial Adaptive Epsilon           **************
   ! IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
   !   saveSGSD = .FALSE. !default
   !   call input_logical ('saveSGSD', saveSGSD, 'default', '  saveSGSD, Adapt on sgs kinetic energy k')
   ! ENDIF
   

  END SUBROUTINE  SGS_compressible_read_input





  SUBROUTINE SGS_compressible_initial_conditions (u_in, nlocal, ne_local, t_local, scl, scl_fltwt)
    USE parallel
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u_in
    REAL (pr)                                              :: scl(1:n_var),scl_fltwt
    REAL (pr),                              INTENT (IN)    :: t_local

   !Initial conditions are conserved variables in user case
    ! Initialize scalars if we are starting from a file, but this is not a restart from a restart file.
    ksgs_bc_ic = 1.0e-8_pr
    IF( ( sgsmodel_compressible == sgsmodel_compressible_LDKM ) .AND. ((IC_restart_mode .EQ. 0) .OR. (ksgs_initialize))) THEN
       IF(par_rank .EQ. 0 ) PRINT *, 'Ksgs initialized' 
       u_in(:,n_var_compressible_K) = u_in(:,1)*ksgs_bc_ic    !ensure same as BC's
    END IF

    IF( ( sgsmodel_compressible == sgsmodel_compressible_LDKM ) .AND. lagrangian_avg .AND. ((IC_restart_mode .EQ. 0) .OR. (lagrange_initialize))) THEN
       IF(par_rank .EQ. 0 ) PRINT *, 'Lagrangian averaging terms initialized' 
       u_in(:,n_var_compressible_Ilm) = 0.0_pr 
       u_in(:,n_var_compressible_Imm) = 0.0_pr 
       u_in(:,n_var_compressible_Ikn) = 0.0_pr 
       u_in(:,n_var_compressible_Inn) = 0.0_pr 
    END IF



  END SUBROUTINE SGS_compressible_initial_conditions





!******************** Boundary conditions for additional SGS equations  *****************
  SUBROUTINE SGS_compressible_algebraic_BC (Lu, u_in, nlocal, ne_local, jlev, meth)
    !--Defines default SGS boundary condition type
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u_in

    INTEGER :: ie, ii, shift, i, lowvar, highvar

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !
    ! BC's as specified in user case
    !
    
    IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
       lowvar = n_var_compressible_K
       highvar = n_var_compressible_K
       IF (lagrangian_avg) highvar = n_var_compressible_Inn
       DO ie = lowvar, highvar
          shift = nlocal*(ie-1)
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
                CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
                IF(nloc > 0 ) THEN
                   IF( face(1) == -1  ) THEN 
                      Lu(shift+iloc(1:nloc)) = u_in(shift+iloc(1:nloc))  !Dirichlet condition, inflow
                   END IF
                END IF
             END IF
          END DO
       END DO
    END IF
    
    
  END SUBROUTINE SGS_compressible_algebraic_BC





  SUBROUTINE SGS_compressible_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines default SGS boundary condition type
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, ii, shift, i, lowvar, highvar

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !
    ! BC's as specified in user case
    !


    IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
       lowvar = n_var_compressible_K
       highvar = n_var_compressible_K
       IF (lagrangian_avg) highvar = n_var_compressible_Inn
       DO ie = lowvar, highvar
          shift = nlocal*(ie-1)
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
                CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   IF( face(1) == -1  ) THEN 
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
             END IF
          END DO
       END DO
    END IF

  END SUBROUTINE SGS_compressible_algebraic_BC_diag





  SUBROUTINE SGS_compressible_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for default SGS boundary conditions
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, ii, shift, i, lowvar, highvar

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !
    ! BC's as specified in user case
    !
    
    IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
       lowvar = n_var_compressible_K
       highvar = n_var_compressible_K
       IF (lagrangian_avg) highvar = n_var_compressible_Inn
       DO ie = lowvar, highvar
          shift = nlocal*(ie-1)
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
                CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   IF( face(1) == -1  ) THEN    
                      IF(ie == n_var_compressible_K) THEN
                         rhs(shift+iloc(1:nloc)) = ksgs_bc_ic  !low background sgs level 
                      ELSE 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                      END IF
                   END IF
                END IF
             END IF
          END DO
       END DO
    END IF
  END SUBROUTINE SGS_compressible_algebraic_BC_rhs


  SUBROUTINE SGS_compressible_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    REAL (pr),                        INTENT(IN)    :: R_nondim, cv_loc, a0_in
    INTEGER,                          INTENT(IN)    :: meth

    REAL (pr)         :: tmp1, tmp2, shift
    !REAL (pr), DIMENSION (ng,1)                   :: k_sgs
    !REAL (pr), DIMENSION (ng,dim)                 :: F
    !REAL (pr), DIMENSION (dim,ng,dim)             :: du, d2u
    !INTEGER            :: ie, shift, i, j

    IF(mdl_int_type .LE. 2 .OR. (sgsmodel_compressible .GE. sgsmodel_compressible_fixSM .AND. sgsmodel_compressible .LE. sgsmodel_compressible_GDM) ) &
           CALL SGS_explicit_rhs (user_rhs, u_integrated, mu_loc, meth )
    IF(mdl_int_type .GE. 2 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_implicit_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in, meth )!, du, d2u)
    IF(lagrangian_avg) CALL SGS_lagrangian_rhs (user_rhs, u_integrated, meth )


    shift=((n_var_compressible_K)-1)*ng
    tmp1 = REAL(COUNT( ( user_rhs(shift+1:shift+ng)   .LT. 0.0_pr) .AND. (u_integrated(:,n_var_compressible_K) .LT. 0.0_pr)    ), pr)
    tmp2 = ng
    CALL parallel_global_sum(REAL=tmp1)
    CALL parallel_global_sum(REAL=tmp2)
    IF(par_rank .EQ. 0) PRINT *, "KSGS RHS < 0 and KSGS< 0", tmp1/tmp2



  END SUBROUTINE SGS_compressible_rhs




 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_compressible_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u_p, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    REAL (pr),                          INTENT(IN)    :: R_nondim, cv_loc, a0_in

    !REAL (pr), DIMENSION (ng,2)                   :: k_sgs
    !REAL (pr), DIMENSION (ng,dim)                 :: F
    !REAL (pr), DIMENSION (dim,ng,dim)             :: du, d2u
    INTEGER,                            INTENT(IN)    :: meth
    !INTEGER :: ie, shift, j


    IF(mdl_int_type .LE. 2 .OR. (sgsmodel_compressible .GE. sgsmodel_compressible_fixSM .AND. sgsmodel_compressible .LE. sgsmodel_compressible_GDM) ) &
           CALL SGS_explicit_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, meth)!, du, d2u, meth)
    IF(mdl_int_type .GE. 2 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_implicit_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in, meth)!, du, d2u, meth)
    IF(lagrangian_avg) CALL SGS_lagrangian_Drhs (user_Drhs, u_p, u_prev,  meth)

  END SUBROUTINE SGS_compressible_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_compressible_Drhs_diag (user_Drhs_diag, u_prev, mu_const,R_nondim, cv_loc, a0_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    REAL (pr),                         INTENT(IN)    :: R_nondim, cv_loc, a0_in
    INTEGER,                            INTENT (IN)  :: meth
    !REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag

    !INTEGER :: shift, ie, j 


    IF(mdl_int_type .LE. 2 .OR. (sgsmodel_compressible .GE. sgsmodel_compressible_fixSM .AND. sgsmodel_compressible .LE. sgsmodel_compressible_GDM) ) &
           CALL SGS_explicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const ,meth)!, du, d2u, meth)
    IF(mdl_int_type .GE. 2 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_implicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const , R_nondim, cv_loc, a0_in, meth)!, du, d2u, meth)
    IF(lagrangian_avg) CALL SGS_lagrangian_Drhs_diag (user_Drhs_diag, u_prev ,meth)

  END SUBROUTINE SGS_compressible_Drhs_diag


  !ERIC: sgs_mdl_force_cmp variable orderings have changed! update _rhs, _Drhs, _Drhs_diag
  SUBROUTINE SGS_explicit_rhs (user_rhs, u_integrated, mu_loc, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    INTEGER,                          INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,1)                   :: k_sgs
    !REAL (pr), DIMENSION (ng,2*dim)                 :: F  !Energy not needed
    REAL (pr), DIMENSION (ng,dim)                 :: F
    REAL (pr), DIMENSION (dim,ng,dim)             :: du, d2u
    !REAL (pr), DIMENSION (2*dim,ng,dim)             :: du, d2u
       

    INTEGER            :: ie, shift, i, j
    IF(par_rank .EQ.0) PRINT *, ''
    IF(par_rank .EQ.0) PRINT *, 'EXPLICIT TERMS'
    !Note: derivatives are passed to take adantage of vector wavelet transform.  They can be done in this subroutine as well.
    
    !adds SGS force into the equation: constant Smagorinsky, Germano, k-eqn
    !ERIC: check sign convention, using Moin's exactly (Moin 1991)
    ! assume that equation ordering is den, u,v,w, eng for rhs
    DO ie = 2,dim+1  !momentum
       shift=(ie-1)*ng 
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,ie)
    END DO
    
    !ERIC: Moin indicates -Cv dq/dx, while Mahesh includes Cp in definition of q_k
    !ERIC: Is nondimensionalization needed here?  Especially examining temperature derivative
    !ERIC: Is additional forcing necessary for Smagorinsky?
    shift=((dim+2)-1)*ng
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,dim+2)   !Energy

    IF( sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN

       !-------Implicitly solved terms------
       k_sgs(:,1) = u_integrated(:,n_var_compressible_K)/u_integrated(:,1)
       CALL c_diff_fast(k_sgs(:,1), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  ! dk/dx_j

       DO j = 1,dim
          F(:,j) = k_sgs(:,1)*u_integrated(:,1+j)-mu_loc(:)*du(1,:,j) ! KSGS:    F_j = rho*k*u_j - mu*dk/dx_j   
      !    F(:,j+dim) = -mu_loc(:)*du(1,:,j)                           ! ENERGY:  F_j =           - mu*dk/dx_j   
       END DO
       !CALL c_diff_fast(F(:,1:2*dim), du(1:2*dim,:,:), d2u(1:2*dim,:,:), j_lev, ng, meth, 10, 2*dim, 1, 2*dim)  ! dF/dx_j, for ENG and KSGS
       CALL c_diff_fast(F(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim)  ! dF/dx_j, for ENG and KSGS

       !shift=(dim+2-1)*ng   !ENG
       !DO j = 1,dim   !nondimensionalization accounted for by passed mu_loc
       !   user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(j+dim,:,j) !  -dF_j/dx_j  [ +d/dx_j(mu dk/dx_j) ]     implicit terms
       !END DO
       shift=(n_var_compressible_K-1)*ng   !KSGS
       DO j = 1,dim   !nondimensionalization accounted for by passed mu_loc
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(j,:,j)     !  -F_j  [ -d/dx_j(rho*k*u_j)  +d/dx_j(mu dk/dx_j) ]     implicit terms
       END DO

       !ERIC: check nondimensionalization for forcing terms, attempted to include in calculation of sgs_mdl_force_cmp
       !KSGS forcing integrated explicitly
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,n_var_compressible_K)  ! ERIC: double check sign and index of sgs forcing

    END IF

  END SUBROUTINE SGS_explicit_rhs




 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_explicit_Drhs (user_Drhs, u, u_prev, mu_loc, mu_prev_loc, meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc

    REAL (pr), DIMENSION (ng,2)                   :: k_sgs
    REAL (pr), DIMENSION (ng,dim)                 :: F
    !REAL (pr), DIMENSION (ng,2*dim)                 :: F
    REAL (pr), DIMENSION (dim,ng,dim)             :: du, d2u
    !REAL (pr), DIMENSION (2*dim,ng,dim)             :: du, d2u
    !REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du         ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    !REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u        ! 2nd derivatives for u 
    INTEGER,                            INTENT(IN)    :: meth

    INTEGER :: ie, shift, j


    IF( sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
       k_sgs(:,1) = u(:,n_var_compressible_K)/u_prev(:,1) - u_prev(:,n_var_compressible_K)*u(:,1)/u_prev(:,1)**2    !perturbation
       k_sgs(:,2) = u_prev(:,n_var_compressible_K)/u_prev(:,1)                                                      !prev

       CALL c_diff_fast(k_sgs(:,1:2), du(1:2,:,:), d2u(1:2,:,:), j_lev, ng, meth, 10, 2, 1, 2)  ! dk/dx_j
       
       DO j = 1,dim
          F(:,j) = k_sgs(:,1)*u_prev(:,1+j)+k_sgs(:,2)*u(:,1+j)   - mu_prev_loc(:)*du(1,:,j) - mu_loc(:)*du(2,:,j)! KSGS: F_j = rho*k*u_j - mu*dk/dx_j
        !  F(:,j+dim) = - mu_prev_loc(:)*du(1,:,j) - mu_loc(:)*du(2,:,j)                                           ! ENG:  F_j = - mu*dk/dx_j
       END DO
       !CALL c_diff_fast(F(:,1:2*dim), du(1:2*dim,:,:), d2u(1:2*dim,:,:), j_lev, ng, meth, 10, 2*dim, 1, 2*dim)  ! dF/dx_j
       CALL c_diff_fast(F(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim)  ! dF/dx_j
       
       !shift=(dim+2-1)*ng   !ENG
       !DO j = 1,dim   !nondimensionalization accounted for by passed mu_loc
       !   user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(j+dim,:,j) !implicit terms
       !END DO
       shift=(n_var_compressible_K-1)*ng   !KSGS
       DO j = 1,dim   !nondimensionalization accounted for by passed mu_loc
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(j,:,j) !implicit terms
       END DO

    END IF



  END SUBROUTINE SGS_explicit_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_explicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const ,meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT)  :: du_prev_timestep
    !REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT)  :: du, d2u
    INTEGER,                            INTENT (IN)  :: meth
    REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag

    INTEGER :: shift, ie, j 
    
    
    IF( sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 11) 

       !shift=((dim+2)-1)*ng    !ENG
       !DO j = 1,dim
       !   user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
       !               + mu_const*d2u_diag(:,j)*u_prev(:,n_var_compressible_K)/u_prev(:,1)
       !END DO

       shift=(n_var_compressible_K-1)*ng   !KSGS
       DO j = 1,dim
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
                      - du_diag(:,j)*u_prev(:,n_var_compressible_K)/u_prev(:,1)*u_prev(:,1+j) &
                      + mu_const*d2u_diag(:,j)*u_prev(:,n_var_compressible_K)/u_prev(:,1)
       END DO

    END IF

  END SUBROUTINE SGS_explicit_Drhs_diag





  !ERIC: sgs_mdl_force_cmp variable orderings have changed! update _rhs, _Drhs, _Drhs_diag
  SUBROUTINE SGS_implicit_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    REAL (pr),                        INTENT(IN)    :: R_nondim, cv_loc, a0_in 
    INTEGER,                          INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,dim*(dim+2))           :: F  !fluxes
    REAL (pr), DIMENSION (dim*(dim+2),ng,dim)       :: dF, d2F
    REAL (pr), DIMENSION (dim+3,ng,dim)             :: du, d2u
    REAL (pr), DIMENSION (6,ng,dim)                 :: dtau, d2tau
    INTEGER            :: ie, shift, jshift, e_mod, i, j
    REAL (pr), DIMENSION (ng,ne)                    :: user_rhs_terms

    REAL (pr)                               :: tmp1, tmp2
    REAL (pr), DIMENSION (ng,dim+3)         ::  v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (1:ng)             :: smod 
    REAL (pr), DIMENSION (1:ng,1:6)         :: tau_ij, s_ij, tau_over_rho
    REAL (pr), DIMENSION (1:ng,1:dim)       :: div_tau 
    REAL (pr), DIMENSION (1:ng,dim)         :: u_tau, q_k, f_correlation
    REAL (pr), DIMENSION (1:ng)             :: diss_sol, diss_dilat, sgs_production, p_dilatation 

    !ERIC: to optimize, roll deltaMij solely into the calculation of
    !coefficients
     IF(par_rank .EQ. 0)  PRINT *, ''
     IF(par_rank .EQ. 0)  PRINT *, 'IMPLICIT TERMS'
    user_rhs_terms(:,:) = 0.0_pr

    IF (verb_level .GT. 0) THEN !verify coefficients
       tmp1 = minval(Cs)
       tmp2 = maxval(Cs)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( Cs ):implicit_rhs = ', tmp1, tmp2
       END IF
       tmp1 = minval(Pra_t)
       tmp2 = maxval(Pra_t)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( Pra_t ):implicit_rhs = ', tmp1, tmp2
       END IF
       tmp1 = minval(C_diss_sol)
       tmp2 = maxval(C_diss_sol)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_diss_sol ):implicit_rhs = ', tmp1, tmp2
       END IF
       tmp1 = minval(C_diss_dilat)
       tmp2 = maxval(C_diss_dilat)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_diss_dilat ):implicit_rhs = ', tmp1, tmp2
       END IF
       tmp1 = minval(C_pi)
       tmp2 = maxval(C_pi)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_pi ):implicit_rhs = ', tmp1, tmp2
       END IF
       tmp1 = minval(C_f)
       tmp2 = maxval(C_f)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_f ):implicit_rhs = ', tmp1, tmp2
       END IF
    END IF

    !Solanoidal dissipation
    diss_sol = C_diss_sol*MAX(0.0_pr,u_integrated(:,n_var_compressible_K))**1.5_pr/SQRT(u_integrated(:,1))
    IF(deltaMij) diss_sol = diss_sol/delta(:)

    !Dilatational dissipation
    diss_dilat = C_diss_dilat*2.0_pr/a0_in**2.0_pr*MAX(0.0_pr,u_integrated(:,n_var_compressible_K))**2.5_pr/u_integrated(:,1)**1.5_pr
    IF(deltaMij) diss_dilat = diss_dilat/delta(:)

    IF (.TRUE.) THEN
       tmp1 = minval(diss_sol)
       tmp2 = maxval(diss_sol)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( diss_sol ):implicit = ', tmp1, tmp2
       END IF
       tmp1 = minval(diss_dilat)
       tmp2 = maxval(diss_dilat)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( diss_dilat ): implicit = ', tmp1, tmp2
       END IF
    END IF

    IF(mdl_int_type .EQ. 3) THEN   !do allmodel terms implicitly
       !calculate native quantities
       DO i = 1,dim
          v(:,i) = u_integrated(:,i+1)/u_integrated(:,1)  !compute velocity
       END DO

       v(:,1+dim) = (u_integrated(:,5) - 0.5_pr*SUM(u_integrated(:,2:4)**2.0_pr,DIM=2)/u_integrated(:,1)) /cv_loc /u_integrated(:,1) !Temperature
       v(:,2+dim) = R_nondim*u_integrated(:,1)*v(:,1+dim)                     !Pressure
       v(:,3+dim) = u_integrated(:,n_var_compressible_K)/u_integrated(:,1)    !ksgs
       CALL c_diff_fast(v(:,1:dim+3), du(1:dim+3,:,:), d2u(1:dim+3,:,:), j_lev, ng, meth, 10, dim+3, 1, dim+3)  


       !Calculate tau_ij, local
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij(:,1:6), smod, .TRUE. )

       DO i = 1,6
          tau_ij(:,i) = -2.0_pr*Cs(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_compressible_K)) )*s_ij(:,i)
       END DO
       IF(deltaMij) THEN
          DO i = 1,6
             tau_ij(:,i) = tau_ij(:,i)*delta(:)
          END DO
       END IF

       DO i = 1,3 !Isotropic part
          tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_integrated(:,n_var_compressible_K))
       END DO
   
      !ERIC: this was copied from forces subroutine, make updates/edits
       !accordingly
       u_tau(:,1) = tau_ij(:,1) * u_integrated(:,2)/u_integrated(:,1)  + tau_ij(:,4) * u_integrated(:,3)/u_integrated(:,1) + tau_ij(:,5) * u_integrated(:,4)/u_integrated(:,1)  !tau_i1*ui = tau_11*u1 + tau_21*u2 + tau_31*u3
       u_tau(:,2) = tau_ij(:,4) * u_integrated(:,2)/u_integrated(:,1)  + tau_ij(:,2) * u_integrated(:,3)/u_integrated(:,1) + tau_ij(:,6) * u_integrated(:,4)/u_integrated(:,1)  !tau_i2*ui = tau_12*u1 + tau_22*u2 + tau_32*u3
       u_tau(:,3) = tau_ij(:,5) * u_integrated(:,2)/u_integrated(:,1)  + tau_ij(:,6) * u_integrated(:,3)/u_integrated(:,1) + tau_ij(:,3) * u_integrated(:,4)/u_integrated(:,1)  !tau_i3*ui = tau_13*u1 + tau_23*u2 + tau_33*u3

       DO i = 1,6
          tau_over_rho(:,i) = tau_ij(:,i)/u_integrated(:,1)
       END DO
       CALL c_diff_fast(tau_over_rho(:,1:6), dtau(1:6,:,:), d2tau(1:6,:,:), j_lev, ng, meth, 10, 6, 1, 6)  
       div_tau(:,1) = dtau(1,:,1)+dtau(4,:,2)+dtau(5,:,3)
       div_tau(:,2) = dtau(4,:,1)+dtau(2,:,2)+dtau(6,:,3)
       div_tau(:,3) = dtau(5,:,1)+dtau(6,:,2)+dtau(3,:,3)


       DO j = 1,dim
          IF(q_coeff_type .EQ. 1) q_k(:,j) = (-Cs(:)/Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_compressible_K)) ) * du(dim+1,:,j) ) 
          IF(q_coeff_type .EQ. 2) q_k(:,j) = (-Cs(:)*Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_compressible_K)) ) * du(dim+1,:,j) ) 
          IF(q_coeff_type .EQ. 3) q_k(:,j) = (-Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_compressible_K)) ) * du(dim+1,:,j) ) 
          IF(deltaMij) q_k(:,j) = q_k(:,j)*delta(:)

          f_correlation(:,j) = C_f * SQRT(u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_compressible_K)) ) * du(dim+3,:,j)
          IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
       END DO

    
      !SGS_production
       SGS_production(:) = 0.0_pr
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij(:,1:6), smod, .FALSE. )   !reuse of variables
       DO j = 1,3
         sgs_production(:) = sgs_production(:) + tau_ij(:,j)*S_ij(:,j)
       END DO
       DO j = 4,6
         sgs_production(:) = sgs_production(:) + 2.0_pr*tau_ij(:,j)*S_ij(:,j)
       END DO
 
       !PRESSURE DILATATION
       !Re-use of variables: velocity indices of v

       p_dilatation = 0.0_pr
       IF( C_pi_type .NE. 0 ) THEN
          v(:,1:3) = 0.0_pr
          DO i = 1,3
             v(:,i)  = v(:,i) + du(i,:,i)
          END DO
          CALL c_diff_fast(v(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, ng, meth, 10, 3, 1, 3)  
          DO i = 1,3
             p_dilatation(:) = p_dilatation(:) + C_pi(:)*du(2+dim,:,i)*du(i,:,i) 
          END DO
          IF(deltaMij) p_dilatation(:) = p_dilatation(:)*delta(:)**2.0_pr
       END IF    

       IF (.TRUE.) THEN
          tmp1 = minval(sgs_production)
          tmp2 = maxval(sgs_production)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'min/max( sgs_production ):implicit = ', tmp1, tmp2
          END IF
          tmp1 = minval(f_correlation)
          tmp2 = maxval(f_correlation)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'min/max( f_correlation ):implicit = ', tmp1, tmp2
          END IF
          tmp1 = minval(p_dilatation)
          tmp2 = maxval(p_dilatation)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'min/max( p_dilatation ): implicit = ', tmp1, tmp2
          END IF
    END IF

       e_mod = dim +2
       F(:,:) = 0.0_pr
         
       !MOMENTUM
       jshift = (1 - 1)*e_mod
       F(:,jshift+1) = tau_ij(:,1) 
       F(:,jshift+2) = tau_ij(:,4)
       F(:,jshift+3) = tau_ij(:,5)
       jshift = (2 - 1)*e_mod
       F(:,jshift+1) = tau_ij(:,4)
       F(:,jshift+2) = tau_ij(:,2)
       F(:,jshift+3) = tau_ij(:,6)
       jshift = (3 - 1)*e_mod
       F(:,jshift+1) = tau_ij(:,5)
       F(:,jshift+2) = tau_ij(:,6)
       F(:,jshift+3) = tau_ij(:,3)
       
       DO j = 1,dim
          jshift = (j - 1)*e_mod

          !ENERGY
          F(:,jshift+4) =  F(:,jshift+4) + (cv_loc+2.0_pr*R_nondim)*q_k(:,j) + u_tau(:,j)
          !KSGS  !ERIC: use MAX(0,Ksgs) for the convective term?
          F(:,jshift+5) =  F(:,jshift+5) + u_integrated(:,n_var_compressible_K) * u_integrated(:,1+j)/u_integrated(:,1) - R_nondim*q_k(:,j) - u_tau(:,j) &
                        - mu_loc * du(dim+3,:,j) + f_correlation(:,j) - mu_loc*div_tau(:,j)  !ERIC: diagnostic
      END DO


       CALL c_diff_fast(F(:,1:dim*e_mod), dF(1:dim*e_mod,:,:), d2F(1:dim*e_mod,:,:), j_lev, ng, meth, 10, dim*e_mod, 1, dim*e_mod)  ! dF/dx_j
   
       !FLUX TERMS 
       DO j = 1,dim
          jshift = (j - 1)*e_mod
          DO ie = 2,e_mod+1  !momentum + energy + ksgs
             shift=(ie-1)*ng 
             user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - dF(jshift + ie-1,:,j)
             user_rhs_terms(:,ie)  =  user_rhs_terms(:,ie)  - dF(jshift + ie-1,:,j) 
          END DO
       END DO
    END IF

    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + diss_sol 
    user_rhs_terms(:,dim+2)  =  user_rhs_terms(:,dim+2)  + diss_sol 

    IF(mdl_int_type .EQ. 3) user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + SGS_production - p_dilatation  
    IF(mdl_int_type .EQ. 3) user_rhs_terms(:,dim+2)  =  user_rhs_terms(:,dim+2)  + SGS_production - p_dilatation  


    shift=((n_var_compressible_K)-1)*ng !KSGS
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - diss_sol - diss_dilat 
    user_rhs_terms(:,n_var_compressible_K)  =  user_rhs_terms(:,n_var_compressible_K) - diss_sol - diss_dilat 

    IF(mdl_int_type .EQ. 3) user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - SGS_production + p_dilatation 
    IF(mdl_int_type .EQ. 3) user_rhs_terms(:,n_var_compressible_K)  = user_rhs_terms(:,n_var_compressible_K) - SGS_production + p_dilatation 

    IF (verb_level .GT. 0) THEN !verify coefficients

       tmp1 = minval(user_rhs_terms(:,1))
       tmp2 = maxval(user_rhs_terms(:,1))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max implicit_rhs 1 = ', tmp1, tmp2
       END IF
       tmp1 = minval(user_rhs_terms(:,2))
       tmp2 = maxval(user_rhs_terms(:,2))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max implicit_rhs 2 = ', tmp1, tmp2
       END IF
       tmp1 = minval(user_rhs_terms(:,3))
       tmp2 = maxval(user_rhs_terms(:,3))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max implicit_rhs 3 = ', tmp1, tmp2
       END IF
       tmp1 = minval(user_rhs_terms(:,4))
       tmp2 = maxval(user_rhs_terms(:,4))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max implicit_rhs 4 = ', tmp1, tmp2
       END IF
       tmp1 = minval(user_rhs_terms(:,5))
       tmp2 = maxval(user_rhs_terms(:,5))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max implicit_rhs 5 = ', tmp1, tmp2
       END IF
       tmp1 = minval(user_rhs_terms(:,6))
       tmp2 = maxval(user_rhs_terms(:,6))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max implicit_rhs 6 = ', tmp1, tmp2
       END IF
    END IF


  END SUBROUTINE SGS_implicit_rhs




 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_implicit_Drhs (user_Drhs, u, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    REAL (pr),                          INTENT(IN)    :: R_nondim, cv_loc, a0_in
    INTEGER,                            INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,dim*(dim+2))           :: F  !fluxes
    REAL (pr), DIMENSION (dim*(dim+2),ng,dim)       :: dF, d2F
    REAL (pr), DIMENSION (2*(dim+3),ng,dim)         :: du, d2u
    REAL (pr), DIMENSION (6*2,ng,dim)               :: dtau, d2tau
    INTEGER            :: ie, shift, jshift, i, j, prev_shift, e_mod

    REAL (pr), DIMENSION (ng,2*(dim+3))     ::  v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (1:ng)             :: smod 
    REAL (pr), DIMENSION (1:ng,1:6)         :: tau_ij, tau_ij_prev, s_ij, s_ij_prev
    REAL (pr), DIMENSION (1:ng,1:6*2)       :: tau_over_rho
    REAL (pr), DIMENSION (1:ng,1:dim)       :: div_tau, div_tau_prev
    REAL (pr), DIMENSION (1:ng,dim)         :: u_tau, u_tau_prev, q_k, q_k_prev, f_correlation
    REAL (pr), DIMENSION (1:ng)             :: diss_sol, diss_dilat, sgs_production, p_dilatation 



    !ERIC: to optimize, roll deltaMij solely into the calculation of
    !coefficients
   
    prev_shift = dim+3 

    !Solanoidal dissipation
    diss_sol = C_diss_sol*(  1.5_pr * SQRT(MAX(0.0_pr,u_prev(:,n_var_compressible_K) ))*u(:,n_var_compressible_K)/SQRT(u_prev(:,1))  &
                             - 0.5_pr* MAX(0.0_pr,u_prev(:,n_var_compressible_K))**1.5_pr*u(:,1)/u_prev(:,1)**1.5_pr     )
    IF(deltaMij) diss_sol = diss_sol/delta(:)

    !Dilatational dissipation
    diss_dilat = 2.0_pr/a0_in**2.0_pr*C_diss_dilat*(2.5_pr * MAX(0.0_pr,u_prev(:,n_var_compressible_K) )**1.5_pr*u(:,n_var_compressible_K)/SQRT(u_prev(:,1))  &
                             - 0.5_pr* MAX(0.0_pr,u_prev(:,n_var_compressible_K))**2.5_pr*u(:,1)/u_prev(:,1)**1.5_pr     )
    IF(deltaMij) diss_dilat = diss_dilat/delta(:)


    IF(mdl_int_type .EQ. 3) THEN  !do allmodel terms implicitly
       !calculate native quantities
       DO i = 1,dim
          v(:,i+prev_shift) = u_prev(:,i+1)/u_prev(:,1)  !compute velocity
          v(:,i)            = u(:,i+1)/u_prev(:,1) -  u_prev(:,i+1)*u(:,1)/u_prev(:,1)**2.0_pr
       END DO

       v(:,1+dim+prev_shift) = (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)**2.0_pr,DIM=2)/u_prev(:,1)) /cv_loc /u_prev(:,1) !Temperature
       v(:,1+dim)            = (u(:,5) - SUM(u_prev(:,2:4)*u(:,2:4),DIM=2)/u_prev(:,1)  + 0.5_pr*SUM(u_prev(:,2:4)**2.0_pr,DIM=2)*u(:,1)/u_prev(:,1)**2.0_pr  ) &
                                 /cv_loc /u_prev(:,1) &
                                 -  (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)**2.0_pr,DIM=2)/u_prev(:,1)) /cv_loc * u(:,1) /u_prev(:,1)**2.0_pr  !Temperature
       v(:,2+dim+prev_shift) = R_nondim*u_prev(:,1)*v(:,1+dim+prev_shift)                     !Pressure
       v(:,2+dim)            = R_nondim*u_prev(:,1)*v(:,1+dim) +  R_nondim*u(:,1)*v(:,1+dim+prev_shift)                    !Pressure
       v(:,3+dim+prev_shift) = u_prev(:,n_var_compressible_K)/u_prev(:,1)    !ksgs
       v(:,3+dim)            = u(:,n_var_compressible_K)/u_prev(:,1) -  u_prev(:,n_var_compressible_K)*u(:,1)/u_prev(:,1)**2.0_pr     !ksgs

       CALL c_diff_fast(v(:,1:2*(dim+3)), du(1:2*(dim+3),:,:), d2u(1:2*(dim+3),:,:), j_lev, ng, meth, 10, 2*(dim+3), 1, 2*(dim+3))  


       !Calculate tau_ij, local
       CALL Sij( v(1:ng,prev_shift+1:prev_shift+dim) ,ng, s_ij_prev(:,1:6), smod, .TRUE. )
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij(:,1:6), smod, .TRUE. )

       DO i = 1,6
          tau_ij_prev(:,i) = -2.0_pr*Cs(:)*SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )*s_ij_prev(:,i)
          tau_ij(:,i) = -2.0_pr*Cs(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )*s_ij(:,i) &
                                    +  0.5_pr/( u_prev(:,1)*u_prev(:,n_var_compressible_K) )**0.5_pr &
                                    *( u(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) + u_prev(:,1)*u(:,n_var_compressible_K)  )  *s_ij_prev(:,i)   )
       END DO
       IF(deltaMij) THEN
          DO i = 1,6
             tau_ij(:,i)      = tau_ij(:,i)*delta(:)
             tau_ij_prev(:,i) = tau_ij_prev(:,i)*delta(:)
          END DO
       END IF

       DO i = 1,3 !Isotropic part
          tau_ij_prev(:,i) = tau_ij_prev(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_prev(:,n_var_compressible_K))
          tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*u(:,n_var_compressible_K)
       END DO
       

 
      !ERIC: this was copied from forces subroutine, make updates/edits
       !accordingly
       u_tau_prev(:,1) = tau_ij_prev(:,1) * v(:,1+prev_shift)  + tau_ij_prev(:,4) * v(:,2+prev_shift) + tau_ij_prev(:,5) * v(:,3+prev_shift)  !tau_i1*ui = tau_11*u1 + tau_21*u2 + tau_31*u3
       u_tau_prev(:,2) = tau_ij_prev(:,4) * v(:,1+prev_shift)  + tau_ij_prev(:,2) * v(:,2+prev_shift) + tau_ij_prev(:,6) * v(:,3+prev_shift)  !tau_i2*ui = tau_12*u1 + tau_22*u2 + tau_32*u3
       u_tau_prev(:,3) = tau_ij_prev(:,5) * v(:,1+prev_shift)  + tau_ij_prev(:,6) * v(:,2+prev_shift) + tau_ij_prev(:,3) * v(:,3+prev_shift)  !tau_i3*ui = tau_13*u1 + tau_23*u2 + tau_33*u3

       u_tau(:,1) = tau_ij(:,1) * v(:,1+prev_shift)  + tau_ij(:,4) * v(:,2+prev_shift) + tau_ij(:,5) * v(:,3+prev_shift) & 
                    + tau_ij_prev(:,1) * v(:,1)  + tau_ij_prev(:,4) * v(:,2) + tau_ij_prev(:,5) * v(:,3)  
       u_tau(:,2) = tau_ij(:,4) * v(:,1+prev_shift)  + tau_ij(:,2) * v(:,2+prev_shift) + tau_ij(:,6) * v(:,3+prev_shift) & 
                    + tau_ij_prev(:,4) * v(:,1)  + tau_ij_prev(:,2) * v(:,2) + tau_ij_prev(:,6) * v(:,3) 
       u_tau(:,3) = tau_ij(:,5) * v(:,1+prev_shift)  + tau_ij(:,6) * v(:,2+prev_shift) + tau_ij(:,3) * v(:,3+prev_shift) & 
                    + tau_ij_prev(:,5) * v(:,1)  + tau_ij_prev(:,6) * v(:,2) + tau_ij_prev(:,3) * v(:,3) 

       DO i = 1,6
          tau_over_rho(:,i+6) = tau_ij_prev(:,i)/u_prev(:,1)  !prev
          tau_over_rho(:,i)   = tau_ij(:,i)/u_prev(:,1) - tau_ij_prev(:,i)*u(:,1)/u_prev(:,1)**2.0_pr
       END DO
       CALL c_diff_fast(tau_over_rho(:,1:6*2), dtau(1:6*2,:,:), d2tau(1:6*2,:,:), j_lev, ng, meth, 10, 6*2, 1, 6*2)  
       !prev
       div_tau_prev(:,1) = dtau(1+6,:,1)+dtau(4+6,:,2)+dtau(5+6,:,3)
       div_tau_prev(:,2) = dtau(4+6,:,1)+dtau(2+6,:,2)+dtau(6+6,:,3)
       div_tau_prev(:,3) = dtau(5+6,:,1)+dtau(6+6,:,2)+dtau(3+6,:,3)
       !perturbation
       div_tau(:,1) = dtau(1,:,1)+dtau(4,:,2)+dtau(5,:,3)
       div_tau(:,2) = dtau(4,:,1)+dtau(2,:,2)+dtau(6,:,3)
       div_tau(:,3) = dtau(5,:,1)+dtau(6,:,2)+dtau(3,:,3)

       DO j = 1,dim
          q_k(:,j)      = 0.0_pr 
          q_k_prev(:,j) = 0.0_pr 
          IF(q_coeff_type .EQ. 1) THEN
             q_k_prev(:,j) = -Cs(:)/Pra_t(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) * du(dim+1+prev_shift,:,j) ) 
             q_k(:,j)      = -Cs(:)/Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )**0.5_pr &
                                              *(u_prev(:,1)*u(:,n_var_compressible_K)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))* du(dim+1+prev_shift,:,j) &
                                              + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))**0.5_pr * du(dim+1,:,j)  ) 
          ELSE IF (q_coeff_type .EQ. 2) THEN
             q_k_prev(:,j) = -Cs(:)*Pra_t(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) * du(dim+1+prev_shift,:,j) ) 
             q_k(:,j)      = -Cs(:)*Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )**0.5_pr &
                                              *(u_prev(:,1)*u(:,n_var_compressible_K)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))* du(dim+1+prev_shift,:,j) &
                                              + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))**0.5_pr * du(dim+1,:,j)  )
          ELSE IF (q_coeff_type .EQ. 3) THEN
             q_k_prev(:,j) = -Pra_t(:)      *(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) * du(dim+1+prev_shift,:,j) ) 
             q_k(:,j)      = -Pra_t(:)      *( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )**0.5_pr &
                                              *(u_prev(:,1)*u(:,n_var_compressible_K)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))* du(dim+1+prev_shift,:,j) &
                                              + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))**0.5_pr * du(dim+1,:,j)  )
          END IF
          IF(deltaMij) q_k(:,j) = q_k(:,j)*delta(:)

          f_correlation(:,j) = C_f * SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) * du(dim+3,:,j) &
                               + C_f * 0.5_pr/SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) & 
                                      * (u(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K))+(u_prev(:,1)*u(:,n_var_compressible_K) ) ) * du(dim+3+prev_shift,:,j)
          IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
       END DO

    
      !SGS_production
       SGS_production(:) = 0.0_pr
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij(:,1:6), smod, .FALSE. )   !reuse of variables for non-traceless
       CALL Sij( v(1:ng,1+prev_shift:dim) ,ng, s_ij_prev(:,1:6), smod, .FALSE. )   !reuse of variables for non-traceless
       DO j = 1,3
         sgs_production(:) = sgs_production(:) + tau_ij_prev(:,j)*S_ij(:,j) + tau_ij(:,j)*S_ij_prev(:,j)
       END DO
       DO j = 4,6
         sgs_production(:) = sgs_production(:) + 2.0_pr*tau_ij_prev(:,j)*S_ij(:,j)   + 2.0_pr*tau_ij(:,j)*S_ij_prev(:,j)
       END DO
 
       !PRESSURE DILATATION
       !Re-use of variables: velocity indices of v

       p_dilatation = 0.0_pr
       IF( C_pi_type .NE. 0 ) THEN
          v(:,1:3)                       = 0.0_pr
          v(:,1+prev_shift:3+prev_shift) = 0.0_pr
          DO i = 1,3
             v(:,i)             = v(:,i) + du(i,:,i)   
             v(:,i+prev_shift)  = v(:,i+prev_shift) + du(i+prev_shift,:,i)   
          END DO
          !CALL c_diff_fast(v(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, ng, meth, 10, 3, 1, 3)  
          CALL c_diff_fast(v(:,1:2*(dim+3)), du(1:2*(dim+3),:,:), d2u(1:2*(dim+3),:,:), j_lev, ng, meth, 10, 2*(dim+3), 1, 2*(dim+3))  
          DO i = 1,3
             p_dilatation(:) = p_dilatation(:) + C_pi(:)*du(2+dim+prev_shift,:,i)*du(i,:,i) + C_pi(:)*du(2+dim+prev_shift,:,i)*du(i+prev_shift,:,i) 
          END DO
          IF(deltaMij) p_dilatation(:) = p_dilatation(:)*delta(:)**2.0_pr
       END IF    
!ERIC: stopped here

       e_mod = dim +2
       F(:,:) = 0.0_pr
         
       !MOMENTUM
       jshift = (1 - 1)*e_mod
       F(:,jshift+1) = tau_ij(:,1) 
       F(:,jshift+2) = tau_ij(:,4)
       F(:,jshift+3) = tau_ij(:,5)
       jshift = (2 - 1)*e_mod
       F(:,jshift+1) = tau_ij(:,4)
       F(:,jshift+2) = tau_ij(:,2)
       F(:,jshift+3) = tau_ij(:,6)
       jshift = (3 - 1)*e_mod
       F(:,jshift+1) = tau_ij(:,5)
       F(:,jshift+2) = tau_ij(:,6)
       F(:,jshift+3) = tau_ij(:,3)
       
       DO j = 1,dim
          jshift = (j - 1)*e_mod

          !ENERGY
          F(:,jshift+4) =  F(:,jshift+4) + (cv_loc+2.0_pr*R_nondim)*q_k(:,j) + u_tau(:,j)
          !KSGS
          F(:,jshift+5) =  F(:,jshift+5) + u(:,n_var_compressible_K) * u_prev(:,1+j)/u_prev(:,1) &  
                          + u_prev(:,n_var_compressible_K) * u(:,1+j)/u_prev(:,1) &
                          - u_prev(:,n_var_compressible_K) * u_prev(:,1+j)*u(:,1)/u_prev(:,1)**2.0_pr &
                          - R_nondim*q_k(:,j) - u_tau(:,j) &
                          - mu_prev_loc * du(dim+3,:,j) + f_correlation(:,j) - mu_prev_loc*div_tau(:,j) &
                          - mu_loc * du(dim+3+prev_shift,:,j)  - mu_loc*div_tau_prev(:,j) 
      END DO

       CALL c_diff_fast(F(:,1:dim*e_mod), dF(1:dim*e_mod,:,:), d2F(1:dim*e_mod,:,:), j_lev, ng, meth, 10, dim*e_mod, 1, dim*e_mod)  ! dF/dx_j
   
       !FLUX TERMS 
       DO j = 1,dim
          jshift = (j - 1)*e_mod
          DO ie = 2,e_mod+1  !momentum + energy + ksgs
             shift=(ie-1)*ng 
             user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - dF(jshift + ie-1,:,j) 
          END DO
       END DO
    END IF

    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + diss_sol 

    IF(mdl_int_type .EQ. 3) user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + SGS_production - p_dilatation  


    shift=((n_var_compressible_K)-1)*ng !KSGS
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - diss_sol - diss_dilat 

    IF(mdl_int_type .EQ. 3) user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - SGS_production + p_dilatation 

  END SUBROUTINE SGS_implicit_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_implicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const, R_nondim, cv_loc, a0_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    REAL (pr),                         INTENT(IN)    :: R_nondim, cv_loc, a0_in
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT)  :: du_prev_timestep
    !REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT)  :: du, d2u
    INTEGER,                            INTENT (IN)  :: meth
    REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag
    REAL (pr), DIMENSION (dim+2,ng,dim)              :: du, d2u

    REAL (pr), DIMENSION (ng)                        :: diss_sol_diag, diss_dilat_diag, SGS_production_diag 
    REAL (pr), DIMENSION (ng)                        :: smod 
    REAL (pr), DIMENSION (ng,dim+2)                  :: v  !velocity_prev + Temperature_prev + ksgs_prev
    REAL (pr), DIMENSION (1:ng,1:6)                  :: tau_ij_diag, s_ij_prev,tau_over_rho_diag
    REAL (pr), DIMENSION (ng,dim)                    :: dq_k_E_diag, q_k_K_diag,u_tau_diag, div_tau_diag, df_correlation 
    INTEGER :: shift, ie, j, i 
    
    !ERIC: use proper second derivative methods for viscous and viscous-type
    !terms 
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 10)

    !Solanoidal dissipation
    diss_sol_diag = C_diss_sol*(  1.5_pr *SQRT(MAX(0.0_pr,u_prev(:,n_var_compressible_K)))/SQRT(u_prev(:,1)) ) 
    IF(deltaMij) diss_sol_diag = diss_sol_diag/delta(:)

    !Dilatational dissipation
    diss_dilat_diag = 2.0_pr/a0_in**2.0_pr*C_diss_dilat*(2.5_pr *MAX(0.0_pr,u_prev(:,n_var_compressible_K))**1.5_pr/SQRT(u_prev(:,1)))  
    IF(deltaMij) diss_dilat_diag = diss_dilat_diag/delta(:)

   
    IF(mdl_int_type .EQ. 3) THEN
       !calculate native quantities
       DO i = 1,dim
          v(:,i) = u_prev(:,i+1)/u_prev(:,1)  !compute velocity
       END DO

       v(:,1+dim) = (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)**2.0_pr,DIM=2)/u_prev(:,1)) /cv_loc /u_prev(:,1) !Temperature
       v(:,2+dim) = u_prev(:,n_var_compressible_K)/u_prev(:,1)    !ksgs

       CALL c_diff_fast(v(:,1:dim+2), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim +2, 1, dim+2)  


       !Calculate tau_ij, local
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij_prev(:,1:6), smod, .TRUE. )
       DO i = 1,6
          tau_ij_diag(:,i) = -2.0_pr*Cs(:)*(        0.5_pr/( u_prev(:,1)*u_prev(:,n_var_compressible_K) )**0.5_pr  *  u_prev(:,1)   *s_ij_prev(:,i)   )
       END DO
       IF(deltaMij) THEN
          DO i = 1,6
             tau_ij_diag(:,i)      = tau_ij_diag(:,i)*delta(:)
          END DO
       END IF

       DO i = 1,3 !Isotropic part
          tau_ij_diag(:,i) = tau_ij_diag(:,i) + 2.0_pr/3.0_pr
       END DO
       

      !ERIC: this was copied from forces subroutine, make updates/edits
       !accordingly
       u_tau_diag(:,1) = tau_ij_diag(:,1) * v(:,1)  + tau_ij_diag(:,4) * v(:,2) + tau_ij_diag(:,5) * v(:,3)  
       u_tau_diag(:,2) = tau_ij_diag(:,4) * v(:,1)  + tau_ij_diag(:,2) * v(:,2) + tau_ij_diag(:,6) * v(:,3)  
       u_tau_diag(:,3) = tau_ij_diag(:,5) * v(:,1)  + tau_ij_diag(:,6) * v(:,2) + tau_ij_diag(:,3) * v(:,3)  

       DO i = 1,6
          tau_over_rho_diag(:,i)   = tau_ij_diag(:,i)/u_prev(:,1)
       END DO
       !perturbation
       div_tau_diag(:,1) = du_diag(:,1)*tau_over_rho_diag(:,1)  + du_diag(:,2)*tau_over_rho_diag(:,4)  + du_diag(:,3)*tau_over_rho_diag(:,5)
       div_tau_diag(:,2) = du_diag(:,1)*tau_over_rho_diag(:,4)  + du_diag(:,2)*tau_over_rho_diag(:,2)  + du_diag(:,3)*tau_over_rho_diag(:,6)
       div_tau_diag(:,3) = du_diag(:,1)*tau_over_rho_diag(:,5)  + du_diag(:,2)*tau_over_rho_diag(:,6)  + du_diag(:,3)*tau_over_rho_diag(:,3)


       DO j = 1,dim
          dq_k_E_diag(:,j)      = 0.0_pr 
          q_k_K_diag(:,j)      = 0.0_pr 
          IF(q_coeff_type .EQ. 1) THEN
             dq_k_E_diag(:,j)      = -Cs(:)/Pra_t(:)*(  ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
             q_k_K_diag(:,j)       = -Cs(:)/Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )**0.5_pr &
                                              * u_prev(:,1)* du(dim+1,:,j) )
          ELSE IF (q_coeff_type .EQ. 2) THEN
             dq_k_E_diag(:,j)      = -Cs(:)*Pra_t(:)*( ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
             q_k_K_diag(:,j)       = -Cs(:)*Pra_t(:)*(0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )**0.5_pr &
                                              * u_prev(:,1)* du(dim+1,:,j) )
          ELSE IF (q_coeff_type .EQ. 3) THEN
             dq_k_E_diag(:,j)      = -Pra_t(:)      *( ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
             q_k_K_diag(:,j)       = -Pra_t(:)      *(0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) )**0.5_pr &
                                              * u_prev(:,1)* du(dim+1,:,j) )
          END IF
          IF(deltaMij) dq_k_E_diag(:,j) = dq_k_E_diag(:,j)*delta(:)
          IF(deltaMij) q_k_K_diag(:,j)  = q_k_K_diag(:,j)*delta(:)

          df_correlation(:,j) = C_f * SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) * d2u_diag(:,j) & 
                               + C_f * 0.5_pr/SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_compressible_K)) ) & 
                                      * u_prev(:,1)  * du(dim+2,:,j)
          IF(deltaMij) df_correlation(:,j) = df_correlation(:,j)*delta(:)
       END DO

    
      !SGS_production
       SGS_production_diag = 0.0_pr
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij_prev(:,1:6), smod, .FALSE. )   !reuse of variables for non-traceless
       DO j = 1,3
         sgs_production_diag(:) = sgs_production_diag(:) + tau_ij_diag(:,j)*S_ij_prev(:,j)
       END DO
       DO j = 4,6
         sgs_production_diag(:) = sgs_production_diag(:) + 2.0_pr*tau_ij_diag(:,j)*S_ij_prev(:,j)
       END DO



    END IF


    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    IF(mdl_int_type .EQ. 3) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - (cv_loc + 2.0_pr*R_nondim)*SUM(dq_k_E_diag(:,1:dim), DIM=2) 


    shift=((n_var_compressible_K)-1)*ng !KSGS

    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - diss_sol_diag - diss_dilat_diag 

    IF(mdl_int_type .EQ. 3) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) & 
                                - SUM(du_diag(:,1:dim)*(-R_nondim*q_k_K_diag(:,1:dim) - u_tau_diag(:,1:3) - v(:,1:dim) - mu_const*div_tau_diag(:,1:dim)),DIM=2) &
                                + mu_const/u_prev(:,1)*SUM(d2u_diag(:,1:dim), DIM=2)  + SUM(df_correlation(:,1:dim),DIM=2) - SGS_production_diag(:)

  END SUBROUTINE SGS_implicit_Drhs_diag

  SUBROUTINE SGS_lagrangian_rhs (user_rhs, u_integrated, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u
    !REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    INTEGER,                          INTENT(IN)    :: meth

!    REAL (pr), DIMENSION(ng)                        :: T_LM, T_MM, T_KN, T_NN
    REAL (pr), DIMENSION(ng,6)                      :: filt_in
    REAL (pr), DIMENSION(ng,3)                      :: v
    REAL (pr), DIMENSION(ng)                        :: smod
    REAL (pr)                                       :: lowlim, highlim

    !REAL (pr), DIMENSION (ng,2*dim)                 :: F  !Energy not needed
    !REAL (pr), DIMENSION (ng,dim)                    :: F
    REAL (pr), DIMENSION (4,ng,dim)                  :: du, d2u
    !REAL (pr), DIMENSION (2*dim,ng,dim)             :: du, d2u
       

    INTEGER            :: ie, shift, i, j

    DO i = 1,dim
       v(:,i) = u_integrated(:,i+1)/u_integrated(:,1)
    END DO

    lowlim = MIN(n_var_compressible_Ilm, &
         n_var_compressible_Imm, &
         n_var_compressible_Ikn, &
         n_var_compressible_Inn)!failsafe for variable ordering, assumes consecutive variables
    highlim = MAX(n_var_compressible_Ilm, &
         n_var_compressible_Imm, &
         n_var_compressible_Ikn, &
         n_var_compressible_Inn)!failsafe for variable ordering, assumes consecutive variables
    CALL c_diff_fast(u_integrated(:,lowlim:highlim), du(1:4,:,:), d2u(1:4,:,:), j_lev, ng, meth, 11, 4, 1, 4)  ! dI/dx_j


    ! Lij*Mij (and similar) and 1/T assumed explicit
    ! sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = Lij*Mij
    shift=((n_var_compressible_Ilm)-1)*ng !
    user_rhs(shift+1:shift+ng) =  one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ilm) - u_integrated(:,n_var_compressible_Ilm))
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ilm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ilm-lowlim+1,:,j)
    END DO

    shift=((n_var_compressible_Imm)-1)*ng !
    user_rhs(shift+1:shift+ng) =  one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Imm) - u_integrated(:,n_var_compressible_Imm))
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Imm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Imm-lowlim+1,:,j)
    END DO

    shift=((n_var_compressible_Ikn)-1)*ng !
    user_rhs(shift+1:shift+ng) =  one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ikn) - u_integrated(:,n_var_compressible_Ikn))
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ikn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ikn-lowlim+1,:,j)
    END DO

    shift=((n_var_compressible_Inn)-1)*ng !
    user_rhs(shift+1:shift+ng) =  one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Inn) - u_integrated(:,n_var_compressible_Inn))
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Inn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Inn-lowlim+1,:,j)
    END DO

  END SUBROUTINE SGS_lagrangian_rhs

 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_lagrangian_Drhs (user_Drhs, u_p, u_prev, meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u_p, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
!    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    INTEGER,                            INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,2*dim)                   :: v


    REAL (pr), DIMENSION (ng,8)                      :: F
    REAL (pr), DIMENSION (8,ng,dim)                  :: du, d2u
    !REAL (pr), DIMENSION (2*dim,ng,dim)             :: du, d2u
    !REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du         ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    !REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u        ! 2nd derivatives for u 

    INTEGER :: ie, shift, j, i
    INTEGER :: lowlim, highlim

    lowlim = MIN(n_var_compressible_Ilm, &
         n_var_compressible_Imm, &
         n_var_compressible_Ikn, &
         n_var_compressible_Inn)!failsafe for variable ordering, assumes consecutive variables
    highlim = MAX(n_var_compressible_Ilm, &
         n_var_compressible_Imm, &
         n_var_compressible_Ikn, &
         n_var_compressible_Inn)!failsafe for variable ordering, assumes consecutive variables

    DO i = 1,dim
       v(:,i)     = u_p(:,i+1)/u_prev(:,1) - u_prev(:,i+1)*u_p(:,1)/u_prev(:,1)**2.0_pr
       v(:,i+dim) = u_prev(:,i+1)/u_prev(:,1)
    END DO

    j = 1
    DO i = lowlim,highlim
       F(:,j)   = u_p(:,i)
       F(:,j+4) = u_prev(:,i)
       j = j+1
    END DO

    CALL c_diff_fast(F(:,1:8), du(1:8,:,:), d2u(1:8,:,:), j_lev, ng, meth, 11, 8, 1, 8)  ! dI/dx_j


    ! Lij*Mij (and similar) and 1/T assumed explicit
    ! sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = Lij*Mij
    shift=((n_var_compressible_Ilm)-1)*ng !
    user_Drhs(shift+1:shift+ng) =  one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ilm) - u_p(:,n_var_compressible_Ilm))
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ilm-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Ilm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ilm-lowlim+1,:,j)
    END DO

    shift=((n_var_compressible_Imm)-1)*ng !
    user_Drhs(shift+1:shift+ng) =  one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Imm) - u_p(:,n_var_compressible_Imm))
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Imm-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Imm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Imm-lowlim+1,:,j)
    END DO

    shift=((n_var_compressible_Ikn)-1)*ng !
    user_Drhs(shift+1:shift+ng) =  one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ikn) - u_p(:,n_var_compressible_Ikn))
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ikn-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Ikn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ikn-lowlim+1,:,j)
    END DO

    shift=((n_var_compressible_Inn)-1)*ng !
    user_Drhs(shift+1:shift+ng) =  one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Inn) - u_p(:,n_var_compressible_Inn))
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Inn-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Inn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Inn-lowlim+1,:,j)
    END DO

  END SUBROUTINE SGS_lagrangian_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_lagrangian_Drhs_diag (user_Drhs_diag, u_prev ,meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    !REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT)  :: du_prev_timestep
    !REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT)  :: du, d2u
    INTEGER,                            INTENT (IN)  :: meth

    REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag
    REAL (pr), DIMENSION (ng, dim)                   :: v_prev

    INTEGER :: shift, ie, j, i
    INTEGER :: lowlim, highlim
    
 
    lowlim = MIN(n_var_compressible_Ilm, &
         n_var_compressible_Imm, &
         n_var_compressible_Ikn, &
         n_var_compressible_Inn)!failsafe for variable ordering, assumes consecutive variables
    highlim = MAX(n_var_compressible_Ilm, &
         n_var_compressible_Imm, &
         n_var_compressible_Ikn, &
         n_var_compressible_Inn)!failsafe for variable ordering, assumes consecutive variables

    DO i = 1,dim
       v_prev(:,i) = u_prev(:,i+1)/u_prev(:,1)
    END DO

    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 11)  !ERIC: what are the two different 'meth'?


    ! Lij*Mij (and similar) and 1/T assumed explicit
    ! sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = Lij*Mij
    shift=((n_var_compressible_Ilm)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) =  - one_t_rlx1(:) 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
    END DO

    shift=((n_var_compressible_Imm)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) =  - one_t_rlx1(:) 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
    END DO

    shift=((n_var_compressible_Ikn)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) =  - one_t_rlx2(:) 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
    END DO

    shift=((n_var_compressible_Inn)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) =  - one_t_rlx2(:) 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
    END DO

  END SUBROUTINE SGS_lagrangian_Drhs_diag



  !ERIC: review stats, which are needed; possibly re-introduce variables and input parameters
  SUBROUTINE SGS_compressible_stats ( u_in ,j_mn, startup_flag)
    USE util_vars        ! dA
    USE parallel
    USE io_3D_vars
   !USE fft_module
   !USE spectra_module
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u_in
    INTEGER ,                            INTENT (IN) :: j_mn, startup_flag 
    
    CHARACTER (LEN=256)  :: filename
   !CHARACTER (LEN=256)  :: file_out
    INTEGER              :: outputfileUNIT
    INTEGER              :: count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
    REAL (pr)            :: area ! area of domain to normalize dA
    REAL (pr)            :: ttke, tSGSke, tmp1, tmp2
    LOGICAL , SAVE       :: start = .TRUE.
    INTEGER      :: itmp1
    REAL (pr)    :: negative_frac, A_total



   IF(sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) THEN 
       itmp1 = COUNT(u_in(:,n_var_compressible_K) < 0.0_pr)
       tmp1 = SUM( MIN(0.0_pr,   SIGN(dA, u_in(:,n_var_compressible_K))      )    )
       A_total = SUM(dA)
       CALL parallel_global_sum(INTEGER=itmp1)
       CALL parallel_global_sum(REAL=tmp1)
       CALL parallel_global_sum(REAL=A_total)
       negative_frac = REAL(itmp1,pr)/REAL(nwlt_global,pr)
       IF (par_rank == 0) PRINT *, 'negative Ksgs fraction (pts)', negative_frac
       negative_frac = ABS(tmp1)/A_total 
       IF (par_rank == 0) PRINT *, 'negative Ksgs fraction (vol)', negative_frac
   END IF
    ! only proc 0 writes the file
!    IF (par_rank.EQ.0) THEN
!       filename = TRIM(res_path)//TRIM(file_gen)//'case_sgs_compressible.log'
!      !PRINT *,' SGS_stats, logging at proc #0 to : ', filename
!    END IF

    
!    IF( ALLOCATED(dA) ) THEN
!       area = (xyzlimits(2,1)- xyzlimits(1,1)) * &
!              (xyzlimits(2,2)- xyzlimits(1,2)) * &
!              (xyzlimits(2,3)- xyzlimits(1,3)) 

!       ttke = 0.5_pr * SUM( (dA(:)/area)*(u_in(:,1)**2 + u_in(:,2)**2 + u_in(:,3)**2 ))
!       CALL parallel_global_sum( REAL=ttke )
 
!       IF( ALLOCATED(u_g_mdl_gridfilt_mask ) ) THEN
!          tmp1 = SUM(u_g_mdl_gridfilt_mask)
!          CALL parallel_global_sum( REAL=tmp1 )
!          count_u_g_mdl_gridfilt_mask = INT( tmp1 )
!       ELSE
!          count_u_g_mdl_gridfilt_mask = -1
!       ENDIF

!       IF( ALLOCATED(u_g_mdl_testfilt_mask ) ) THEN
!          tmp1 = SUM(u_g_mdl_testfilt_mask)
!          CALL parallel_global_sum( REAL=tmp1 )
!          count_u_g_mdl_testfilt_mask = INT( tmp1 )
!       ELSE
!          count_u_g_mdl_testfilt_mask = -1
!       ENDIF



       ! Find the TKE if the dA weights have been allocated (and it is
       ! assumed that if they are allocated they have been calculated)
!       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
!          PRINT *,' SGS_STATS'
!          PRINT *,'***********************************************'
!          WRITE(*,'(" (Approximate) TKE =",E12.5)')  ttke
!          IF(.TRUE.) &
!               PRINT *,' Smagorinsky Mdl. Coeff. Cs = ', Cs
!          PRINT *,' total_resolved_diss = ',total_resolved_diss
!          PRINT *,' total_sgs_diss = ',total_sgs_diss
!       END IF
       
       
       
       !
       ! percentage of SGS dissipation
       !
!       IF((total_resolved_diss+total_sgs_diss) /= 0.0) THEN
!          Psgs_diss = 100._pr*total_sgs_diss/(total_resolved_diss+total_sgs_diss)
!!!$          PRINT *,' Psgs_diss = ', Psgs_diss
!       ENDIF
!       IF( sgsmodel_DSM <= sgsmodel  .AND. sgsmodel <= sgsmodel_LDKM ) THEN
!          total_Ksgs = SUM((dA(:)/sumdA_global)*u_in(:,n_var_k))
!          CALL parallel_global_sum( REAL=total_Ksgs )
!       ELSE
!          total_Ksgs          = 0.0_pr
!          total_neg_sgs_diss  = 0.0_pr
!          backscatter_frac    = 0.0_pr 
!       END IF
       
!       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
!          PRINT *,' # points on grid filt mask = ', count_u_g_mdl_gridfilt_mask
!          PRINT *,' # points on test filt mask = ', count_u_g_mdl_testfilt_mask
!          PRINT *,'***********************************************'
!          PRINT *,''
!       END IF



!       ! only proc 0 writes the file
!       IF (par_rank.EQ.0) THEN
!          outputfileUNIT = 157
!          OPEN (UNIT = outputfileUNIT, FILE =filename, STATUS='unknown',&
!               POSITION='APPEND')
!         !PRINT *,'SGS_stats(), start = ', start 
!          IF( start ) THEN
!             write(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( a )' ) &
!             '%Time           tke            Cs             ttl_res_diss   ttl_sgs_diss   gridfilt_mask  testfilt_mask  Psgs_diss      total_Ksgs     eps   total_neg_sgs_diss  backscatter_frac  total_Leonard_diss  total_residual_diss'
!
!          END IF
!          start = .FALSE.
!          write(UNIT=outputfileUNIT,ADVANCE='YES' , &
!               FMT='(  5(e14.7 , '' '') , 2(i14 , '' ''), 7(e14.7 , '' ''))' ) &
!               t, ttke, Cs, total_resolved_diss, total_sgs_diss, &
!               count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask, Psgs_diss, total_Ksgs, eps, total_neg_sgs_diss, &
!               backscatter_frac, total_Leonard_diss, total_residual_diss 
!          CLOSE(UNIT = outputfileUNIT)
!       END IF

!    END IF

  END SUBROUTINE SGS_compressible_stats

  SUBROUTINE  SGS_compressible_pre_process(u,ne_local,nlocal)
    IMPLICIT NONE

    INTEGER,                               INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT) :: u

    INTEGER  :: itmp1
    REAL(pr) :: min_frac

   IF ((sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) & 
        .AND. postclip_K)THEN 
      !perform a clip during pre-processing as well, adaptation after
      !post-processing can add negative values for ksgs
      u(:,n_var_compressible_K) = MAX( 0.0_pr,u(:,n_var_compressible_K))
      !u(:,n_var_compressible_K) = MAX( u(:,1)*ksgs_bc_ic,u(:,n_var_compressible_K))

   END IF

  END SUBROUTINE SGS_compressible_pre_process

  SUBROUTINE  SGS_compressible_post_process(u,ne_local,nlocal)
    IMPLICIT NONE

    INTEGER,                               INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT) :: u

    INTEGER  :: itmp1
    REAL(pr) :: min_frac


   ! Realizability clipping
   !  ERIC: perhaps remove this from either here or pre_processing
   IF ((sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) & 
        .AND. postclip_K)THEN    

      u(:,n_var_compressible_K) = MAX( 0.0_pr,u(:,n_var_compressible_K))
      !u(:,n_var_compressible_K) = MAX( u(:,1)*ksgs_bc_ic,u(:,n_var_compressible_K))

       itmp1 = COUNT( u(:,n_var_compressible_K) == u(:,1)*ksgs_bc_ic  )
       CALL parallel_global_sum(INTEGER=itmp1)
       min_frac = REAL(itmp1,pr)/REAL(nwlt_global,pr)
       IF (par_rank == 0) PRINT *, 'ksgs clipped fraction =', min_frac


   END IF

  END SUBROUTINE SGS_compressible_post_process


  !******************************************************************************************
  !*************************** COMPRESSIBLE SGS MODEL ROUTINES ******************************
  !******************************************************************************************


  ! call every timestep to resize model force array
  ! Intialize sgs model
  ! This routine is called once in the first
  ! iteration of the main time integration loop.
  ! weights and model filters have been setup for first loop when this routine is called.
  !
  SUBROUTINE sgs_compressible_model_setup( nlocal )
    USE wlt_trns_vars      ! indx_DB 
    USE wlt_trns_mod       ! delta_from_mask
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER, SAVE        :: nlocal_last = 0
    INTEGER              :: i, k, ii, j, j_df, wlt_type, face_type, idim
    REAL (pr)            :: tmp1, tmp2


    ! sanity check
    !model_rescale = .TRUE.  ! set it to .TRUE. during time integartion 
	                        ! and to .FALSE. during initial condition or restart,

    IF( nlocal /= nlocal_last) THEN 
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT * ,'' 
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *,' Reallocating sgs_mdl_force_cmp(1:nlocal, n_integrated) ', nlocal,n_integrated

       IF( ALLOCATED(sgs_mdl_force_cmp) )  DEALLOCATE( sgs_mdl_force_cmp )
                                       ALLOCATE(   sgs_mdl_force_cmp(1:nlocal, n_integrated) )
       
       IF( ALLOCATED(delta) )          DEALLOCATE( delta )
                                       ALLOCATE(   delta(1:nlocal) )
   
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

       IF(lagrangian_avg) THEN
          IF( ALLOCATED(nuI) )            DEALLOCATE( nuI )
                                          ALLOCATE(  nuI(1:nlocal) )
          IF( ALLOCATED(one_t_rlx1) )     DEALLOCATE( one_t_rlx1 )
                                          ALLOCATE(  one_t_rlx1(1:nlocal) )
          IF( ALLOCATED(one_t_rlx2) )     DEALLOCATE( one_t_rlx2 )
                                          ALLOCATE(  one_t_rlx2(1:nlocal) )
       END IF

   
    END IF
    sgs_mdl_force_cmp = 0.0_pr ! setting SGS force to zero for different SGS_TimeIntegrationType
    
    !Initialize
    Cs(:)           = 0.0_pr
    Pra_t(:)        = 0.0_pr
    C_f(:)          = 0.0_pr
    C_diss_sol(:)   = 0.0_pr
    C_diss_dilat(:) = 0.0_pr
    C_pi(:)         = 0.0_pr
    nuI(:)          = 0.0_pr
    one_t_rlx1(:)   = 0.0_pr
    one_t_rlx2(:)   = 0.0_pr
    !
    ! this part to find grid-filter local width delta(i) for LDM model
    !
    ! this is for uniform mesh, for streched meshes use DB_get_all_local_h


    IF( COUNT(u_g_mdl_gridfilt_mask==1.0_pr) == nwlt ) THEN
       DO j = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      delta(i) = PRODUCT(h(j_df,1:dim))**(1.0_pr/REAL(dim,pr))
                   END DO
                END DO
             END DO
          END DO
       END DO
    ELSE
       CALL delta_from_mask(delta,u_g_mdl_gridfilt_mask,nlocal)
    END IF
    
    
    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( delta(:) )
       tmp2 = MAXVAL( delta(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0)             PRINT *, '' 
       IF(par_rank .EQ.0)             PRINT *,'MINMAX delta  = ', tmp1, tmp2
    END IF
    
    nlocal_last = nlocal

  END SUBROUTINE sgs_compressible_model_setup




  ! call this in pre-processing
  ! take derivatives of tau and q, and set up model forcing term

  ! calculate sgs model forcing term
  ! user_sgs_force is called in the beginning of each times step in time_adv_cn().
  ! THE sgs forcign is stored for the time step in sgs_mdl_force_cmp(1:nlocal,1:n_integrated)
  ! where nlocal should be nwlt.
  ! 
  ! Accesses u from field module, 
  !          j_lev from wlt_vars module,
  !
  SUBROUTINE  sgs_compressible_force ( u_in, nlocal, mu_loc, cv_loc, a0_in, gamma_in, R_nondim)
    USE util_vars        ! dA
    USE parallel
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr),                                  INTENT (IN)    :: cv_loc, a0_in, R_nondim, gamma_in
    REAL (pr), DIMENSION (nlocal),              INTENT (IN)    :: mu_loc   !Possibly make global for the module once method verified

    INTEGER                              :: idim, i, j, ie, deriv_meth_sgs
    REAL (pr), DIMENSION (6,nlocal,dim)  :: du, d2u   !for vector derivatives
    REAL (pr), DIMENSION (nlocal, dim)   :: v         ! Favre-averaged velocity for S_ij
    REAL (pr), DIMENSION (1:nlocal,6)    :: tau_ij, S_ij, Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,dim)      :: q_k 
    REAL (pr), DIMENSION (nlocal)            :: nu_t, Smod, Smod_traceless !turbulent eddy viscosity, |S|
    REAL (pr), DIMENSION (1:nlocal,dim)      :: f_correlation
    REAL (pr), DIMENSION (1:nlocal,2)        :: sgs_production  !ERIC: this is a diagnostic, remove for production runs 
    REAL (pr), DIMENSION (1:nlocal)          :: diss_sol, diss_dilat, p_dilatation

    REAL (pr), DIMENSION (1:nlocal,3)        :: u_tau

    REAL(pr)                                    :: tmp1, tmp2
    !LOGICAL,   SAVE                      :: init_flag = .TRUE. !true if we are initializing the model
    ! Spatial Adaptive Epsilon
    REAL (pr), DIMENSION (nlocal)        :: Local_Resolved_Dissipation

    
    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          WRITE(*,'(A)') "  "
          WRITE(*,'(A)') "Debug In sgs_force()" 
       END IF
       DO i=1,n_integrated
          tmp1 = MINVAL(u_in(:,i))
          tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(u_in(:,i)) = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          WRITE(*,'(A)') "END Debug In sgs_force()"
          WRITE(*,'(A)') "  "
       END IF
    ENDIF
    
    !Calculate Velocity:
    DO j = 1,dim
       v(:,j) = u_in(:,j+1)/u_in(:,1)
    END DO
    CALL Sij( v(:,1:3),nlocal, Sij_traceless, Smod_traceless, .TRUE. ) !to pass to modeling subroutines to save computation

    !OLEG: functionality, lit IC_init flag needs to be added here, so we can initialise these
    !    IF(  IC_restart .OR. IC_from_file) init_flag = .FALSE. !if the same model is used for IC_from_file
    !IF(  IC_restart) init_flag = .FALSE.
    deriv_meth_sgs = 1  ! define deriviative method to use (see c_diff_fast )
   


    !This is commented out to restart from non LDM case...  
    ! IF( IC_restart )  init_flag = .FALSE. ! use save Ilm Imm if we restarted..
    
    !
    ! Find total resolved diss even if we are not using a model
    !
    
    ! to pass to the GDM model subroutine, check proper form of Sij
    !CALL Sij( u_in(1:nlocal,1:dim) ,nlocal, tau_ij(:,1:6), nu_t, .TRUE. )
    !now tau_ij -> S_ij
    ! nu_t = SQRT( twoSijSij )
    
    !total_resolved_diss = SUM( dA*nu* nu_t**2 )
    !CALL parallel_global_sum( REAL=total_resolved_diss )
    
    
    
    ! Spatial Adaptive Epsilon
    !IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
    
    !   EpsSpatial_Forcing_TimeScale = SUM( dA * abs(nu_t)) 
    !   CALL parallel_global_sum( REAL=EpsSpatial_Forcing_TimeScale)
    !   EpsSpatial_Forcing_TimeScale = EpsSpatial_Forcing_TimeScale / ( SQRT(2.0_pr) * sumdA_global )
    
    !   !u_in(:,n_var_RD) = nu* nu_t**2    This is NOT Working  B/C  in this Subroutine,  u_in(:,:) is accessible up to  n_integrated, i.e.  u_in(nlocal,n_integrated)
    !   Local_Resolved_Dissipation(:) = nu* nu_t**2
    !   call Set_Local_RD( Local_Resolved_Dissipation, nlocal )
    !END IF
    
    
    
    !IF (verb_level.GT.0 .AND. par_rank.EQ.0) &
    !    PRINT *,'SGS model = ', sgsmodel
    
    !find nu_t turbulent eddy viscosity
    !SELECT CASE (sgsmodel)
    !CASE(sgsmodel_fixSM, sgsmodel_dynSM, sgsmodel_GDM)                  ! constant(1) and dynamic(2-3) coefficient Smagorinsky
    
    !only call this one for Smagorinsky
    !ERIC: optimize to not compute sgs_mdl_force terms when an implicit
    !method is used
    
    IF(mdl_int_type .EQ. 3 .AND. sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN  ! only need to determine coefficients, model forcing determined in user_rhs etc.
       !IF (.FALSE.) THEN  !diagnostic
       CALL sgs_compressible_LDKM_model( u_in(1:nlocal,1:(dim+3)), tau_ij, q_k , nu_t, mu_loc, cv_loc , Sij_traceless, n_integrated, nlocal )   !ERIC: verify cp_loc is proper 
       CALL sgs_compressible_LDKM_residual_terms( u_in, f_correlation, diss_sol, diss_dilat, p_dilatation, nu_t, mu_loc, a0_in, Sij_traceless, n_integrated, nlocal) 
       
    ELSE
       !No variables passed to subroutine
       ! q_k ~ rho [T u_k] + rho [T][u_k]
       IF(sgsmodel_compressible == sgsmodel_compressible_GDM .OR. sgsmodel_compressible == sgsmodel_compressible_fixSM) THEN
          ! Dimensions on u_in listed explicitly to account for possible
          ! usage of characteristic-based volume penalization
          IF (par_rank .EQ. 0 ) PRINT *, 'WARNING: GDM/Smagorinsky not set up for Energy equation.  Exiting ...'
          CALL parallel_finalize; STOP
          CALL sgs_compressible_GDM_model( u_in(1:nlocal,1:(dim+2)), tau_ij, q_k , nu_t, mu_loc, cv_loc ,nlocal )   
       ELSE IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
          CALL sgs_compressible_LDKM_model( u_in(1:nlocal,1:(dim+3)), tau_ij, q_k , nu_t, mu_loc, cv_loc , Sij_traceless, n_integrated, nlocal )   !ERIC: verify cp_loc is proper 
       END IF
       !IF(par_rank ==0) PRINT *, 'cv', cv_loc
       !IF(par_rank ==0) PRINT *, 'cp', cv_loc*gamma_in
       !IF(par_rank ==0) PRINT *, 'R ', R_nondim
       
       ! output: tau_ij <- tau_ij, 
       !         nu_t <- nu_t
       !CASE (sgsmodel_LDM)                                                 ! Lagrangian dynamic coefficient Smagorinsky (LDM)
       !   CALL sgs_LDM_model ( u_in, tau_ij, nu_t,  nlocal, init_flag ) 
       !CASE (sgsmodel_DSM, sgsmodel_LKM, sgsmodel_LDKMB, sgsmodel_LDKM )  ! Ksgs based models
       !   CALL sgs_Kbased_model ( u_in, tau_ij, nu_t,  nlocal, init_flag ) 
       !CASE DEFAULT
       !   IF (par_rank.EQ.0) PRINT *, 'Error, Unknown model type in sgs_mdl_force_cmp(), sgsmodel = ', sgsmodel
       !   IF (par_rank.EQ.0) PRINT *,' Exiting ...'
       !   CALL parallel_finalize; STOP
       !END SELECT
       
       
       !using standard compressible variable orderings:  den, u, v, w, eng, k
       CALL c_diff_fast(tau_ij(:,1:6), du(1:6,:,:), d2u(1:6,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 6, 1, 6)  ! d tau/dx_i
       sgs_mdl_force_cmp(:,2) =  du(1,:,1)                                                          ! d tau_11/dx_1
       sgs_mdl_force_cmp(:,3) =  du(2,:,2)                                                          ! d tau_22/dx_2
       sgs_mdl_force_cmp(:,4) =  du(3,:,3)                                                          ! d tau_33/dx_3
       sgs_mdl_force_cmp(:,2) =  sgs_mdl_force_cmp(:,2) + du(4,:,2)                                ! d tau_11/dx_1 + d tau_12/dx_2
       sgs_mdl_force_cmp(:,3) =  sgs_mdl_force_cmp(:,3) + du(4,:,1)                                ! d tau_22/dx_2 + d tau_21/dx_1
       sgs_mdl_force_cmp(:,2) =  sgs_mdl_force_cmp(:,2) + du(5,:,3)                                ! d tau_11/dx_1 + d tau_12/dx_2 + d tau_13/dx_3
       sgs_mdl_force_cmp(:,4) =  sgs_mdl_force_cmp(:,4) + du(5,:,1)                                ! d tau_33/dx_3 + d tau_31/dx_1
       sgs_mdl_force_cmp(:,3) =  sgs_mdl_force_cmp(:,3) + du(6,:,3)                                ! d tau_22/dx_2 + d tau_21/dx_1 + d tau_23/dx_3
       sgs_mdl_force_cmp(:,4) =  sgs_mdl_force_cmp(:,4) + du(6,:,2)                                ! d tau_33/dx_3 + d tau_31/dx_1 + d tau_32/dx_2
       
       CALL c_diff_fast(q_k(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d tau_23/dx_i
       
       !d q_k / d x_k   !ERIC: not properly set up for GDM, since multiplied by Cp in LDKM subroutine, check if coefficient included in GDM subroutine
       sgs_mdl_force_cmp(:,5) = du(1,:,1)
       sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + du(2,:,2)
       sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + du(3,:,3)
       
       !-----------------------------------------------------------
       
       !IF (verb_level .GT. 0) THEN
       IF (.TRUE.) THEN
          IF (par_rank .EQ. 0) PRINT *, ''
          IF (par_rank .EQ. 0) PRINT *, 'before LDKM terms'
          DO i = 1,6
             tmp1 = MAXVAL(sgs_mdl_force_cmp(:,i))
             tmp2 = MINVAL(sgs_mdl_force_cmp(:,i))
             CALL parallel_global_sum(REALMAXVAL=tmp1)
             CALL parallel_global_sum(REALMINVAL=tmp2)
             IF (par_rank .EQ. 0) THEN
                PRINT *, 'sgs_mdl_force_cmp', i, 'MAX/MIN', tmp1, tmp2
             END IF
          END DO
       END IF
       
       IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
          !call residual terms and add onto to sgs_mdl_force_cmp, be sure that nu_t is accurately returned from sgs_model subroutine
          CALL sgs_compressible_LDKM_residual_terms( u_in, f_correlation, diss_sol, diss_dilat, p_dilatation, nu_t, mu_loc, a0_in, Sij_traceless, n_integrated, nlocal) 
       
          !ERIC: initialize put tau and q terms into sgs_mdl(k_sgs)
          !ERIC: double check that all terms are accounted for, and only once
          
          !ERIC: optimize derivative calls once method verified
          sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5)*(R_nondim + cv_loc*gamma_in)  !  (c_p + R)* grad(q_j) 
          CALL c_diff_fast(q_k(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d tau_23/dx_i !ERIC: redundant?
          sgs_mdl_force_cmp(:,n_var_compressible_K) = 0.0_pr
          DO j = 1,3 !ERIC: the coefficient has been modified for the dimensionality of the problem to make sense (i.e. dimensional error in Chai 2010)
             sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) - R_nondim*du(j,:,j)  !KSGS: R dq_dx   !ERIC: double check the sign with the q_k term in the enrgy eqn
          END DO
          
          
          
          !ERIC: possibly re-use variable to save memory, though safer to leave separate for further development of other modules
          ! only makes sense for dim=3
          !KSGS: - d/dx_j (tauij u_i) + tau_ij S_ij
          u_tau(:,1) = tau_ij(:,1) * u_in(:,2)/u_in(:,1)  + tau_ij(:,4) * u_in(:,3)/u_in(:,1) + tau_ij(:,5) * u_in(:,4)/u_in(:,1)  !tau_i1*ui = tau_11*u1 + tau_21*u2 + tau_31*u3
          u_tau(:,2) = tau_ij(:,4) * u_in(:,2)/u_in(:,1)  + tau_ij(:,2) * u_in(:,3)/u_in(:,1) + tau_ij(:,6) * u_in(:,4)/u_in(:,1)  !tau_i2*ui = tau_12*u1 + tau_22*u2 + tau_32*u3
          u_tau(:,3) = tau_ij(:,5) * u_in(:,2)/u_in(:,1)  + tau_ij(:,6) * u_in(:,3)/u_in(:,1) + tau_ij(:,3) * u_in(:,4)/u_in(:,1)  !tau_i3*ui = tau_13*u1 + tau_23*u2 + tau_33*u3
          
          CALL c_diff_fast(u_tau(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d tau_23/dx_i
          DO j = 1,3
             sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + du(j,:,j)        !KSGS: - d/dx_j (tauij u_i)           
             sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) - du(j,:,j)        !KSGS: - d/dx_j (tauij u_i)           
          END DO
          !KSGS: + tau_ij S_ij
          CALL Sij( v(:,1:3),nlocal, S_ij, Smod, .FALSE. ) !ERIC: possibly move this elsewhere to optimize (and pass to modelling subroutines)
          sgs_production(:,:) = 0.0_pr   !ERIC: diagnostic
          DO j = 1,3
             sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) - tau_ij(:,j)*S_ij(:,j)     
             sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) + tau_ij(:,j)*S_ij(:,j)     
             sgs_production(:,1) = sgs_production(:,1) - tau_ij(:,j)*S_ij(:,j)     
             sgs_production(:,2) = sgs_production(:,2) + tau_ij(:,j)*S_ij(:,j)     
          END DO
          DO j = 4,6
             sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) - 2.0_pr*tau_ij(:,j)*S_ij(:,j)     
             sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) + 2.0_pr*tau_ij(:,j)*S_ij(:,j)     
             sgs_production(:,1) = sgs_production(:,1) - 2.0_pr*tau_ij(:,j)*S_ij(:,j)     
             sgs_production(:,2) = sgs_production(:,2) + 2.0_pr*tau_ij(:,j)*S_ij(:,j)     
          END DO
          
          IF(verb_level .GT. 0) THEN
             tmp1 = minval(-sgs_production(:,1))
             tmp2 = maxval(-sgs_production(:,1))
             CALL parallel_global_sum( REALMINVAL=tmp1 )
             CALL parallel_global_sum( REALMAXVAL=tmp2 )
             IF (par_rank.EQ.0) THEN
                PRINT *, 'min/max( sgs_production_energy term):explicit = ', tmp1, tmp2
             END IF
             tmp1 = minval(-sgs_production(:,2))
             tmp2 = maxval(-sgs_production(:,2))
             CALL parallel_global_sum( REALMINVAL=tmp1 )
             CALL parallel_global_sum( REALMAXVAL=tmp2 )
             IF (par_rank.EQ.0) THEN
                PRINT *, 'min/max( sgs_production_Ksgs term):explicit = ', tmp1, tmp2
             END IF
          END IF
          
          !Triple correlation + d^2 (tau_ij/rho)/dx_i dx_j
          DO i = 1,6
             tau_ij(:,i) = tau_ij(:,i)/u_in(:,1) !Reuse tau_ij
          END DO
          CALL c_diff_fast(tau_ij(:,1:6), du(1:6,:,:), d2u(1:6,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 6, 1, 6)  ! d f/dx
          
          IF(.FALSE.) THEN
             tmp1 = minval(mu_loc)
             tmp2 = maxval(mu_loc)
             CALL parallel_global_sum( REALMINVAL=tmp1 )
             CALL parallel_global_sum( REALMAXVAL=tmp2 )
             IF (par_rank.EQ.0) THEN
                PRINT *, 'min/max EXPLICIT mu_loc = ', tmp1, tmp2
             END IF
          END IF
          
          
          f_correlation(:,1) = f_correlation(:,1) - mu_loc*(du(1,:,1) + du(4,:,2) +du(5,:,3))
          f_correlation(:,2) = f_correlation(:,2) - mu_loc*(du(4,:,1) + du(2,:,2) +du(6,:,3))
          f_correlation(:,3) = f_correlation(:,3) - mu_loc*(du(5,:,1) + du(6,:,2) +du(3,:,3))
          
          
          CALL c_diff_fast(f_correlation(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d f/dx
          DO j = 1,dim
             !sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) - du(j,:,j)! ENERGY:  -df_j/dx_j   unneeded when energy equation is resolved energy
             sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) + du(j,:,j)! K_SGS:   -df_j/dx_j
          END DO
          !IF (verb_level.GT.0) THEN
          !   tmp1 = minval(du(1:3,:,1:3))
          !   tmp2 = maxval(du(1:3,:,1:3))
          !   CALL parallel_global_sum( REALMINVAL=tmp1 )
          !   CALL parallel_global_sum( REALMAXVAL=tmp2 )
          !   IF (par_rank.EQ.0) THEN
          !      PRINT *, ''
          !      PRINT *, 'min/max( d/dx(f_correlation) ) = ', tmp1, tmp2
          !   END IF
          !END IF
          
          
          !DISSIPATION AND DILATATION
          sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + p_dilatation(:)  !ENRGY: - dilatational dissipation + pressure dilatation
          sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) - p_dilatation(:) 
          
          IF(mdl_int_type .EQ. 1) THEN  !Fully explicit
             sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) - diss_sol(:)
             sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) + diss_sol(:) + diss_dilat(:)         !K_SGS:  -PI + eps_s + eps_C
          END IF
          !sgs_mdl_force_cmp(:,n_var_compressible_K) = sgs_mdl_force_cmp(:,n_var_compressible_K) + diss_sgs(:) + diss_dilat(:)        !ERIC: OMIT PRESSURE DILATATION TERM 
          !IF(par_rank ==0) PRINT *, 'pressure dilatation term omitted from sgs_mdl_force_cmp'          
          
       END IF
       
!!$    DO ie=1, n_integrated
!!$       WRITE(*,'("MinMaxVal sgs_mdl_force_cmp(:,",i2,"): ",E12.5,1x,E12.5)')  ie, MINVAL(sgs_mdl_force_cmp(:,ie)), MAXVAL(sgs_mdl_force_cmp(:,ie))
!!$    END DO
       
       !init_flag = .FALSE.
    END IF
  
    IF(sgsmodel_compressible == sgsmodel_compressible_LDKM .AND. lagrangian_avg) THEN
       CALL sgs_compressible_lagrangian_avg_terms(u_in, mu_loc, cv_loc, Smod_traceless, n_integrated, nlocal)  !set explicit terms for lagrangian path averaging
    END IF
  
    !    IF (verb_level .GT. 0) THEN
    IF (.TRUE.) THEN
       IF (par_rank .EQ. 0) PRINT *, ''
       DO i = 1,n_integrated
          tmp1 = MAXVAL(sgs_mdl_force_cmp(:,i))
          tmp2 = MINVAL(sgs_mdl_force_cmp(:,i))
          CALL parallel_global_sum(REALMAXVAL=tmp1)
          CALL parallel_global_sum(REALMINVAL=tmp2)
          IF (par_rank .EQ. 0) THEN
             PRINT *, 'sgs_mdl_force_cmp', i, 'MAX/MIN', tmp1, tmp2
          END IF
          ! IF(tmp1 == MAXVAL(sgs_mdl_force_cmp(:,i))) THEN  !show location of max/min
          !    PRINT *, 'MAX at', x(MAXLOC(sgs_mdl_force_cmp(:,i)),1),x(MAXLOC(sgs_mdl_force_cmp(:,i)),2), x(MAXLOC(sgs_mdl_force_cmp(:,i)),3)
          ! END IF
          ! IF(tmp2 == MINVAL(sgs_mdl_force_cmp(:,i))) THEN  !show location of max/min
          !    PRINT *, 'MIN at', x(MINLOC(sgs_mdl_force_cmp(:,i)),1),x(MINLOC(sgs_mdl_force_cmp(:,i)),2), x(MINLOC(sgs_mdl_force_cmp(:,i)),3)
          ! END IF
       END DO
    END IF
    IF (.FALSE.) THEN
       IF (par_rank .EQ. 0) PRINT *, ''
       DO i = 1,n_integrated
          tmp1 = MAXVAL(sgs_mdl_force_cmp(:,i)*(1.0_pr-penal))
          tmp2 = MINVAL(sgs_mdl_force_cmp(:,i)*(1.0_pr-penal))
          CALL parallel_global_sum(REALMAXVAL=tmp1)
          CALL parallel_global_sum(REALMINVAL=tmp2)
          IF (par_rank .EQ. 0) THEN
             PRINT *, 'sgs_mdl_force_cmp OUTSIDE', i, 'MAX/MIN', tmp1, tmp2
          END IF
       END DO
    END IF
    
    
  END  SUBROUTINE sgs_compressible_force
  












  !****************************************************************************************
  !*                           Global Dynamic Smagorinsky Model (GDM)                     *
  !****************************************************************************************
  !!
  ! FIND: tau_ij, q_j
  !
  ! dynCs -result 
  ! s_ij  - sij based on u>eps+adj
  ! nwlt
  ! u_in - u on current adaptive grid (u>eps+adj)
  !
  ! Globals accessed
  !  Cs - Cs = the Averaged Dynamic Coeff (For either sgsmodel case)
  !  sgsmodel_coef1 - Cs is multiplied by sgsmodel_coef1 (if sgsmodel_coef1 /= 0.0)
  !
  !comiing in: Nothing 
  SUBROUTINE sgs_compressible_GDM_model( u_in, tau_ij, q_k, nu_t, mu_loc, cv_loc, nlocal) 
    USE util_vars        ! dA
    USE parallel
    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
    
    IMPLICIT NONE
    INTEGER,                               INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (1:nlocal,dim+2), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION (1:nlocal,6),     INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal,dim),   INTENT (INOUT) :: q_k
    REAL (pr), DIMENSION (1:nlocal),       INTENT (INOUT) :: nu_t     ! dynamic smagorinski coeffient
    REAL (pr),                             INTENT (IN)    :: cv_loc    ! specific heat to compute temperature
    REAL (pr), DIMENSION (1:nlocal),       INTENT (IN)    :: mu_loc    ! dynamic viscosity (nondimensional)

    REAL (pr)  :: Cs, pra_t, Ciso

    
    REAL (pr), DIMENSION (1:nlocal,6) :: S_ij, S2_ij
    REAL (pr), DIMENSION (1:nlocal)   :: Smod, Smod2
    REAL (pr), DIMENSION (1:nlocal,6) :: L,M 
    REAL (pr), DIMENSION (1:nlocal,3) :: N,K 
    REAL (pr), DIMENSION (1:nlocal,6) :: filt_in 
    REAL (pr), DIMENSION (1:nlocal)   :: rho2, T, T2 
    REAL (pr), DIMENSION (2,1:nlocal,3)   :: dT, d2T 
    REAL (pr)                         :: tmp1, tmp2, tmp3, tmp4
    INTEGER                           :: i, ie, itmp1, nS
    
    !REAL (pr), DIMENSION (1:nlocal)   :: trace          !by Giuliano
    
    
    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_compressible_GDM_model()" 
       END IF
       DO i=1,dim
          tmp1 = MINVAL(u_in(:,i))
          tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAX( u_in(:,i) )  = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_GDM_model()"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF
    
    IF( dim /= 3 ) THEN
       IF (par_rank.EQ.0) PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF(sgsmodel_compressible > sgsmodel_compressible_GDM ) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'sgsmodel should be <2 to call sgs_GDM_model()'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF (verb_level.GT.0 .AND. par_rank.EQ.0)  PRINT *,'In sgs_GDM_model() '
    
    IF(par_rank == 0 ) PRINT *, 'WARNING: clipping to avoid NaN and other options not included for GDM'





      !---------------------------------Calculate Ciso for tau_ii (modeled)------------------------------------ 
    !determine coefficient
    IF(sgsmodel_compressible == sgsmodel_compressible_fixSM ) THEN !constant coefficient Smagorinski
       Ciso = Ciso_in 
    ELSE IF( sgsmodel_compressible == sgsmodel_compressible_GDM) THEN
       !ERIC: check all sign conventions       

       !Test filter to calculate L
       filt_in(:,1) = u_in(:,1)  !rho 
       filt_in(:,2) = u_in(:,2)  !rho*u
       filt_in(:,3) = u_in(:,3)  !rho*v
       filt_in(:,4) = u_in(:,4)  !rho*w

       CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
       rho2(:) = filt_in(:,1) !need this variable in many other calculations
       !Ordering corresponds with Sij 
       L(:,1) = -filt_in(:,2)*filt_in(:,2)/filt_in(:,1)  !(rho*u)(rho*u)/(rho)
       L(:,2) = -filt_in(:,3)*filt_in(:,3)/filt_in(:,1)  !(rho*v)(rho*v)/(rho)
       L(:,3) = -filt_in(:,4)*filt_in(:,4)/filt_in(:,1)  !(rho*w)(rho*w)/(rho)
       L(:,4) = -filt_in(:,2)*filt_in(:,3)/filt_in(:,1)  !(rho*u)(rho*v)/(rho)
       L(:,5) = -filt_in(:,2)*filt_in(:,4)/filt_in(:,1)  !(rho*u)(rho*w)/(rho)
       L(:,6) = -filt_in(:,3)*filt_in(:,4)/filt_in(:,1)  !(rho*v)(rho*w)/(rho)


       filt_in(:,1) = u_in(:,2)*u_in(:,2)/u_in(:,1)  !rho*u*u 
       filt_in(:,2) = u_in(:,3)*u_in(:,3)/u_in(:,1)  !rho*v*v 
       filt_in(:,3) = u_in(:,4)*u_in(:,4)/u_in(:,1)  !rho*w*w 
       filt_in(:,4) = u_in(:,2)*u_in(:,3)/u_in(:,1)  !rho*u*v 
       filt_in(:,5) = u_in(:,2)*u_in(:,4)/u_in(:,1)  !rho*u*w 
       filt_in(:,6) = u_in(:,3)*u_in(:,4)/u_in(:,1)  !rho*v*w 

       CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)

       L(:,1) = L(:,1) + filt_in(:,1)
       L(:,2) = L(:,2) + filt_in(:,2)
       L(:,3) = L(:,3) + filt_in(:,3)
       L(:,4) = L(:,4) + filt_in(:,4)
       L(:,5) = L(:,5) + filt_in(:,5)
       L(:,6) = L(:,6) + filt_in(:,6)
       !L_ij is determined 

       !determine and filter S_ij: grid filter level
       filt_in(:,1) = u_in(:,2)/u_in(:,1)    !u
       filt_in(:,2) = u_in(:,3)/u_in(:,1)    !v
       filt_in(:,3) = u_in(:,4)/u_in(:,1)    !w
       ! calculate both Sij and |S|
       ! NOT traceless, but -S_kk * delta_ij/3 is explicitly computed later
       CALL Sij( filt_in(:,1:3),nlocal, S_ij, Smod, .FALSE. )
       
       !Simply test-filter grid filterd (Favre) stress tensor
       !filt_in(:,1:6) = S_ij(:,1:6)
       !CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)
       !S2_ij(:,1:6) = S_ij(:,1:6)

       !nS = dim*(dim+1)/2                  !modulus copied from SUBROUTINE Sij
       !Smod2 = SQRT( 2.0_pr*SUM( S2_ij(:,1:dim)**2.0_pr,DIM=2 )    &
       !            + 4.0_pr*SUM( S2_ij(:,dim+1:nS)**2.0_pr,DIM=2)  )

       !Calculate Stress tensor: Test level (Favre)  !ERIC: update this is GDM as well
       DO i=1,4
          filt_in(:,i) = u_in(:,i)
       END DO
       CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
       !Favre-filtered quantities
       DO i=2,4
          filt_in(:,i) = filt_in(:,i)/filt_in(:,1)
       END DO
       CALL Sij( filt_in(:,2:4),nlocal, S2_ij, Smod2, .FALSE. ) !calculate both Sij and |S| at the test filter level, assume correct

       !Last filtering for R
       filt_in(:,1) = u_in(:,1)*Smod**2.0_pr
       CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)

       !numerator and denominator
       filt_in(:,2) = (2.0_pr * ( Mcoeff *rho2(:)*Smod2**2.0_pr - filt_in(:,1) ))
       filt_in(:,1) = (L(:,1) + L(:,2) + L(:,3))
       IF(deltaMij) THEN
          filt_in(:,2) = filt_in(:,2)*delta**2
       END IF

       !Calculate Ciso
       ! volume averaging
       IF(imask_obstacle) THEN 
          tmp1 = SUM(  filt_in(:,1)*dA*(1.0_pr - penal) )
          tmp2 = SUM(  filt_in(:,2)*dA*(1.0_pr - penal) )
       ELSE
          tmp1 = SUM( filt_in(:,1) *dA )
          tmp2 = SUM( filt_in(:,2) *dA )
       END IF
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
       Ciso = tmp1/tmp2  !global value

       IF (verb_level.GT.0) THEN
          tmp1 = maxval(ABS(dA))
          tmp3 = maxval(ABS((L(:,1) + L(:,2) + L(:,3)) ))  !Numerator
          tmp4 = maxval(ABS(  (2.0_pr * ( Mcoeff *rho2(:)*Smod2**2.0_pr - filt_in(:,1) ))   ))  !Denominator
          CALL parallel_global_sum( REALMAXVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp3 )
          CALL parallel_global_sum( REALMAXVAL=tmp4 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'Ciso num/denom'
             PRINT *, 'maxval(ABS(dA))     = ', tmp1
             PRINT *, 'maxval(ABS(L_ii)) = ', tmp3
             PRINT *, 'maxval(ABS(2*R)) = ', tmp4
          END IF
       END IF
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *, 'Ciso=', Ciso
          WRITE(*,'(A,1x,e15.7)') "Dynamic Smagorinski Coeff (isotropic part of model) = ", Ciso
       END IF
       

    END IF
    !calculate tau_ii (q^2)
      !-----------------------------------END Calculate Ciso for tau_ii (modeled)------------------------------------------- 

      !-----------------------------------Calculate tau_ij (modeled)--------------------------------------------------- 

    !CALL sgs_Smagorinsky_model(u_in(1:nlocal,1:dim), tau_ij, L, S_ij, nu_t, Smod, Smod2, nlocal)
    IF(sgsmodel_compressible == sgsmodel_compressible_fixSM ) THEN !constant coefficient Smagorinski
       Cs = Cs_in 
    !ELSE IF(sgsmodel == sgsmodel_dynSM .OR. sgsmodel == sgsmodel_GDM) THEN
    ELSE IF( sgsmodel_compressible == sgsmodel_compressible_GDM) THEN
       !
       ! find dynCs = <LijMij>/<MijMij> 
       ! 
       ! in either case calculate the averaged value of Cs
       ! to be logged in __.case_isoturb.log
      
       !Filtering and calculation of M_ij
       filt_in(:,1) = u_in(:,1)*Smod*(S_ij(:,1) - (S_ij(:,1) + S_ij(:,2) + S_ij(:,3))/3.0_pr  ) !rho |S|(S_ij - 1/3*S_kk)
       filt_in(:,2) = u_in(:,1)*Smod*(S_ij(:,2) - (S_ij(:,1) + S_ij(:,2) + S_ij(:,3))/3.0_pr  ) !rho |S|(S_ij - 1/3*S_kk)
       filt_in(:,3) = u_in(:,1)*Smod*(S_ij(:,3) - (S_ij(:,1) + S_ij(:,2) + S_ij(:,3))/3.0_pr  ) !rho |S|(S_ij - 1/3*S_kk)
       filt_in(:,4) = u_in(:,1)*Smod*(S_ij(:,4)  ) !rho|S|S_ij   
       filt_in(:,5) = u_in(:,1)*Smod*(S_ij(:,5)  ) !rho|S|S_ij
       filt_in(:,6) = u_in(:,1)*Smod*(S_ij(:,6)  ) !rho|S|S_ij
       CALL mdl_filt_by_type(filt_in(:,6),6,TESTfilter)
      
       DO i=1,6
          M(:,i) = filt_in(:,i) - Mcoeff*rho2(:)*Smod2*(S2_ij(:,i)  )  !M_ij  (no delta_ij terms)
       END DO
 
       DO i = 1,3
          M(:,i) = M(:,i) - Mcoeff*rho2(:)*Smod2*(  -(S2_ij(:,1) + S2_ij(:,2)+ S2_ij(:,3) )/3.0_pr  )  !M_ij  (delta_ij terms for i=j)
       END DO
      
       !use filt_in temporarily to store     
       filt_in(:,1) = L(:,1)*M(:,1) + L(:,2)*M(:,2) + L(:,3)*M(:,3) + 2.0_pr*L(:,4)*M(:,4)   +2.0_pr*L(:,5)*M(:,5)   +2.0_pr*L(:,6)*M(:,6)   ! L_ij*M_ij    
       filt_in(:,2) = M(:,1)*M(:,1) + M(:,2)*M(:,2) + M(:,3)*M(:,3) + 2.0_pr*M(:,4)*M(:,4)   +2.0_pr*M(:,5)*M(:,5)   +2.0_pr*M(:,6)*M(:,6)   ! M_ij*M_ij   
       filt_in(:,3) =   (L(:,1) + L(:,2) + L(:,3))*(M(:,1) + M(:,2) + M(:,3))  !L_mm*Mjj
 
       IF(deltaMij) THEN  !use local filter width
           filt_in(:,1) = filt_in(:,1)*delta**2
           filt_in(:,2) = filt_in(:,2)*delta**4
           filt_in(:,3) = filt_in(:,3)*delta**2
       END IF

       !possible different weigting delta(:)^(-n) to put more weight where small scales are, i.e. where dissipation is.
       IF (verb_level.GT.0) THEN
          tmp1 = maxval(ABS(dA))
          tmp2 = maxval(ABS(delta))
          tmp3 = maxval(ABS( filt_in(:,1) - filt_in(:,3)/3.0_pr  ))  !Numerator
          tmp4 = maxval(ABS( 2.0_pr*filt_in(:,2)  ))  !Denominator
          CALL parallel_global_sum( REALMAXVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          CALL parallel_global_sum( REALMAXVAL=tmp3 )
          CALL parallel_global_sum( REALMAXVAL=tmp4 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'C num/denom'
             PRINT *, 'maxval(ABS(dA))     = ', tmp1
             PRINT *, 'maxval(ABS(delta))  = ', tmp2
             PRINT *, 'delta_L2weight      = ', delta_L2weight
             PRINT *, 'maxval(ABS(Lij*Mij - Lmm*Mjj/3)) = ', tmp3
             PRINT *, 'maxval(ABS(  2*Mij*Mij        )) = ', tmp4
          END IF
       END IF
       
       !Calculate Cs !
       !volume averaging: adjusted for use with penalization
       IF(imask_obstacle) THEN
          tmp1 = SUM( (filt_in(:,1) - filt_in(:,3)/3.0_pr)*dA*(1.0_pr-penal) )   !Lij*Mij - LmmMjj/3
          tmp2 = SUM( 2.0_pr * filt_in(:,2) * dA*(1.0_pr-penal) )               !2Mij*Mij
       ELSE
          tmp1 = SUM( (filt_in(:,1) - filt_in(:,3)/3.0_pr)*dA )   !Lij*Mij - LmmMjj/3
          tmp2 = SUM( 2.0_pr * filt_in(:,2) * dA )               !2Mij*Mij
       END IF
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
       Cs = tmp1/tmp2  !Global value



       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *, 'Cs=', Cs
          WRITE(*,'(A,1x,e15.7)') "Dynamic Smagorinski Coeff = ", Cs
       END IF

       IF( clip_Cs ) THEN
          Cs =  MAX(Cs , 0.0_pr )
          IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *, 'Cs =  MAX(Cs , 0.0_pr ) '
       END IF
    END IF

    !
    ! here we need |S_(on adaptive grid)|
    ! if we need |S| with Sij based on u_in
    ! IF( mdl_filt_type_grid == 0 ) then Smod has what we need from
    ! above. If not we use already calculated one.
    !IF( mdl_filt_type_grid /= 0 .AND. .NOT. DynSmodGridFilt ) THEN
    !   Smod(:) = nu_t(:)
    !END IF

    ! Now calculate nu_t
    !  Cs  * ||S||
       !density not a part of nu
    !ERIC: is this use of deltaMij consistant?
    IF(deltaMij) THEN  !use local filter width
       nu_t(:) =  Cs *delta**2 * Smod(:)
    ELSE
       nu_t(:) =  Cs  * Smod(:)
    END IF

    !IF( deltaMij ) nu_t(:) =  delta(:)**2 * nu_t(:) !Oleg: added this option to be consistent with LDM 09/27/2006
    !
    ! clip nu + nu_t(:) if called for
    !
    IF( clip_nu_nut ) THEN !Oleg: this is moved, to ensure that clipping is done even for global model.
       nu_t(:) =  MAX( nu_t(:), -mu_loc/u_in(:,1) )

       IF (verb_level.GT.0) THEN
          itmp1 = COUNT( mu_loc/u_in(:,1) + nu_t(:) < 0.0_pr )
          CALL parallel_global_sum( INTEGER=itmp1 )

          tmp1 = MINVAL (nu_t(:) )
          tmp2 = MAXVAL (nu_t(:) )
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, ' Dyn_Smag number of points of (nu +  nu_t(:)) < 0.0   = ', itmp1
             PRINT *, ' nu_t after clipping: MINMAXVAL (nu_t(:) )            = ', tmp1, tmp2
          END IF
       END IF
    END IF


    !calculate stress from nu_t and Ciso
    DO ie = 1, 6
       tau_ij(:,ie) = - 2.0_pr *u_in(:,1)* nu_t(:) * S_ij(:,ie) !SGS stress
    END DO

    DO ie = 1, 3  !additional terms
       tau_ij(:,ie) =  tau_ij(:,ie) + 2.0_pr/3.0_pr * u_in(:,1)*nu_t(:) * ( S_ij(:,1)+S_ij(:,2)+S_ij(:,3) ) ! -2*nu*(-1/3*S_kk)
       !ERIC: this term has been neglected by some authors to limited success (Erlebacher 1988, Moin 1991), omit if necessary for debugging
       IF(deltaMij) THEN
          tau_ij(:,ie) =  tau_ij(:,ie) + 1.0_pr/3.0_pr * 2.0_pr*Ciso*delta**2*u_in(:,1)*Smod**2.0_pr ! + 1/3*tau_ii (modeled)
       ELSE
          tau_ij(:,ie) =  tau_ij(:,ie) + 1.0_pr/3.0_pr * 2.0_pr*Ciso*u_in(:,1)*Smod**2.0_pr ! + 1/3*tau_ii (modeled)
       END IF
    END DO
      !--------------------------------------END Calculate tau_ij (modeled)------------------------------- 

      !---------------------------------------Calculate q_j (modeled)------------------------------------- 
    !Cs determined above, so just calculate 1/Pr
    IF(sgsmodel_compressible == sgsmodel_compressible_fixSM ) THEN !constant coefficient Smagorinski
       Pra_t = Pra_t_in 
    ELSE IF( sgsmodel_compressible == sgsmodel_compressible_GDM) THEN

      !Temperature: filtered and test filtered
      T = (u_in(:,5) - 0.5_pr*SUM(u_in(:,2:4)**2.0_pr,DIM=2 )/u_in(:,1))/cv_loc/u_in(:,1)     !Temperature
      filt_in(:,1) = T 
      CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
      T2 = filt_in(:,1)

      !Temperature derivatives
      filt_in(:,2) = T 
      CALL c_diff_fast(filt_in(:,1:2), dT(1:2,:,:), d2T(1:2,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)

      !Filtering for N_k and K_k
      !K_k term
      filt_in(:,1) = u_in(:,2)*T(:) !rho*u*T
      filt_in(:,2) = u_in(:,3)*T(:) !rho*v*T
      filt_in(:,3) = u_in(:,4)*T(:) !rho*w*T
      !N_k term: staggering to reduce filtering calls
      filt_in(:,4) = u_in(:,1) * Smod * dT(2,:,1)    !rho*|S|* dT/dx_1
      filt_in(:,5) = u_in(:,1) * Smod * dT(2,:,2)    !rho*|S|* dT/dx_2
      filt_in(:,6) = u_in(:,1) * Smod * dT(2,:,3)    !rho*|S|* dT/dx_3

      IF(deltaMij) THEN
         DO i=4,6
            filt_in(:,i) = delta(:)**2*filt_in(:,i)
         END DO
      END IF

      CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)

      K(:,1) =  filt_in(:,1)  !(rho*u*T)
      K(:,2) =  filt_in(:,2)  !(rho*v*T)
      K(:,3) =  filt_in(:,3)  !(rho*w*T)
      IF (deltaMij) THEN
         N(:,1) = Mcoeff*delta**2*rho2*Smod2*dT(1,:,1) - filt_in(:,4)  !2^a * (rho2) * |(S)|*(dT/dx_1)-(rho*|S|*dT/dx_1) 
         N(:,2) = Mcoeff*delta**2*rho2*Smod2*dT(1,:,2) - filt_in(:,5)  !2^a * (rho2) * |(S)|*(dT/dx_1)-(rho*|S|*dT/dx_1) 
         N(:,3) = Mcoeff*delta**2*rho2*Smod2*dT(1,:,3) - filt_in(:,6)  !2^a * (rho2) * |(S)|*(dT/dx_1)-(rho*|S|*dT/dx_1) 
      ELSE 
         N(:,1) = Mcoeff         *rho2*Smod2*dT(1,:,1) - filt_in(:,4)  !2^a * (rho2) * |(S)|*(dT/dx_1)-(rho*|S|*dT/dx_1) 
         N(:,2) = Mcoeff         *rho2*Smod2*dT(1,:,2) - filt_in(:,5)  !2^a * (rho2) * |(S)|*(dT/dx_1)-(rho*|S|*dT/dx_1) 
         N(:,3) = Mcoeff         *rho2*Smod2*dT(1,:,3) - filt_in(:,6)  !2^a * (rho2) * |(S)|*(dT/dx_1)-(rho*|S|*dT/dx_1) 
      END IF

      !final terms for K_k
      filt_in(:,1) = u_in(:,2)       !rho*u
      filt_in(:,2) = u_in(:,3)       !rho*v
      filt_in(:,3) = u_in(:,4)       !rho*w
      filt_in(:,4) = u_in(:,1)*T(:)  !rho*T
      CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
      K(:,1) = K(:,1) - filt_in(:,1)*filt_in(:,4)/rho2(:)  !(rho*u)(rho*T)/(rho2)
      K(:,2) = K(:,2) - filt_in(:,2)*filt_in(:,4)/rho2(:)  !(rho*v)(rho*T)/(rho2)
      K(:,3) = K(:,3) - filt_in(:,3)*filt_in(:,4)/rho2(:)  !(rho*w)(rho*T)/(rho2)
      !N_k and K_k are complete
 
      filt_in(:,1) = SUM(K(:,1:3)*N(:,1:3), DIM=2   )   !numerator
      filt_in(:,2) = Cs * SUM( N(:,1:3)**2.0_pr,DIM=2 ) !denominator

       !Calculate 1/Pr_T
       ! volume averaging
       IF(imask_obstacle) THEN 
          tmp1 = SUM( filt_in(:,1)*dA*(1.0_pr-penal) )
          tmp2 = SUM( filt_in(:,2) *dA*(1.0_pr-penal) )
       ELSE
          tmp1 = SUM( filt_in(:,1) *dA )
          tmp2 = SUM( filt_in(:,2) *dA )
       END IF
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
       pra_t = -tmp2/tmp1  !global value

       IF (verb_level.GT.0) THEN

          tmp1 = minval(( SUM(K(:,1:3)*N(:,1:3), DIM=2   )   ))  !Numerator
          tmp2 = minval((  Cs * SUM( N(:,1:3)**2.0_pr,DIM=2 )     ))  !Denominator
          tmp3 = maxval(( SUM(K(:,1:3)*N(:,1:3), DIM=2   )   ))  !Numerator
          tmp4 = maxval((  Cs * SUM( N(:,1:3)**2.0_pr,DIM=2 )     ))  !Denominator
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMINVAL=tmp2 )
          CALL parallel_global_sum( REALMAXVAL=tmp3 )
          CALL parallel_global_sum( REALMAXVAL=tmp4 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'Pra num/denom'
             PRINT *, 'min/max( Cs*N_k*N_k )) = ', tmp2, tmp4
             PRINT *, 'min/max(    K_k*N_k )) = ', tmp1, tmp3
          END IF
       END IF
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *, 'Pra_t=', pra_t
          WRITE(*,'(A,1x,e15.7)') "Dynamic Turbulent Prandtl number (Pra_t) = ", pra_t
       END IF
    END IF



    !calculate q_k
     DO i = 1,3
        q_k(:,i) = -u_in(:,1)*nu_t(:)/pra_t*dT(2,:,i) !ERIC: is nu_t -> mu_t properly accounted for (presence of density)? also, double check nu_t is properly formed 
     END DO
      !----------------------------------END Calculate q_j (modeled)-------------------------------------- 



  END SUBROUTINE sgs_compressible_GDM_model

  !========================================================================================
  !=                                    END of GDM                                        =
  !========================================================================================

  !****************************************************************************************
  !*                           SGS Kinetic Energy (Germano-Based) Model (LDKM)                     *
  !****************************************************************************************
  !!
  ! FIND: tau_ij, q_j
  !
  ! dynCs -result 
  ! s_ij  - sij based on u>eps+adj
  ! nwlt
  ! u_in - u on current adaptive grid (u>eps+adj)
  !
  ! Globals accessed
  !  Cs - Cs = the Averaged Dynamic Coeff (For either sgsmodel case)
  !  sgsmodel_coef1 - Cs is multiplied by sgsmodel_coef1 (if sgsmodel_coef1 /= 0.0)
  !
  !comiing in: u_in (integrated variables) 
  !            Sij_traceless
  SUBROUTINE sgs_compressible_LDKM_model( u_in, tau_ij, q_k, nu_t, mu_loc, cv_loc, Sij_traceless, ne_local, nlocal) 
    USE util_vars        ! dA 
    USE parallel
    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
    
    IMPLICIT NONE
    INTEGER,                                  INTENT (IN)  :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,ne_local), INTENT (IN)  :: u_in
    REAL (pr), DIMENSION (1:nlocal,6),        INTENT (IN)  :: Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,6),        INTENT (OUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal,dim),      INTENT (OUT) :: q_k
    REAL (pr), DIMENSION (1:nlocal),          INTENT (OUT) :: nu_t     ! dynamic smagorinski coeffient
    REAL (pr),                                INTENT (IN)  :: cv_loc    ! specific heat, to compute temperature
    REAL (pr), DIMENSION (1:nlocal),          INTENT (IN)  :: mu_loc    ! dynamic viscosity (nondimensional)
    
    !REAL (pr), DIMENSION (1:nlocal)                     :: Cs, pra_t    ! dynamic smagorinski coeffient 
    REAL (pr), DIMENSION (1:nlocal,6) :: S_ij
    !REAL (pr), DIMENSION (1:nlocal)   :: Smod
    REAL (pr), DIMENSION (1:nlocal,6) :: L,M 
    REAL (pr), DIMENSION (1:nlocal,3) :: N,K 
    REAL (pr), DIMENSION (1:nlocal,6) :: filt_in 
    REAL (pr), DIMENSION (1:nlocal)   ::   Tmptr
    REAL (pr), DIMENSION (1,1:nlocal,3)   :: dT, d2T 
    REAL (pr)                         :: tmp1, tmp2, tmp3, tmp4
    INTEGER                           :: i, j, ie, itmp1, nS
    

    !REAL (pr), DIMENSION(1:nlocal) :: Cs_loc, Pra_t_loc

    !REAL (pr), DIMENSION (1:nlocal)   :: trace          !by Giuliano
    
    
    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_compressible_LDKM_model()" 
       END IF
       DO i=1,dim
          tmp1 = MINVAL(u_in(:,i))
          tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAX( u_in(:,i) )  = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_LDKM_model()"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF
    
    IF( dim /= 3 ) THEN
       IF (par_rank.EQ.0) PRINT *, 'Error, Dynamic k-eqn Germano model is only defined for 3D simulations'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF(sgsmodel_compressible /= sgsmodel_compressible_LDKM ) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'sgsmodel is incorrect for compressible LDKM'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF (verb_level.GT.0 .AND. par_rank.EQ.0)  PRINT *,'In sgs_compressible_LDKM_model() '
    

    !Calculate stress and temperature gradient
    !ERIC: move stress calculation to compressible_forces
    !filt_in(:,1) = u_in(:,2)/u_in(:,1)    !u
    !filt_in(:,2) = u_in(:,3)/u_in(:,1)    !v
    !filt_in(:,3) = u_in(:,4)/u_in(:,1)    !w
    ! calculate both Sij and |S|
    ! use traceless form ERIC: verify that this computation is in agreement with Chai 2010 
    !CALL Sij( filt_in(:,1:3),nlocal, S_ij, Smod, .TRUE. ) 

    filt_in(:,1) = (u_in(:,5) - 0.5_pr*SUM(u_in(:,2:4)**2.0_pr,DIM=2)/u_in(:,1)    ) /cv_loc     !rho*Temperature
    Tmptr = filt_in(:,1)/u_in(:,1)
 
    IF (.FALSE.) THEN
       tmp1 = MINVAL(Tmptr)
       tmp2 = MAXVAL(Tmptr)
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMAXVAL=tmp2)
       IF(par_rank ==0) PRINT *, ''
       IF(par_rank ==0) PRINT *, 'Temperature calculated in LDKM subroutine:', tmp1,tmp2
    END IF  
 
    !Temperature derivatives
    CALL c_diff_fast(Tmptr, dT(1,:,:), d2T(1,:,:), j_lev, nlocal, HIGH_ORDER, 10, 1, 1, 1)


    ! If either Cs or Pra_t are dynamic and lagrangian averaging not used
    IF (((Cs_type .EQ. 2 .OR. Cs_type .EQ. 3)   .OR. (Pra_t_type .EQ. 2 .OR. Pra_t_type .EQ. 3)) .AND. .NOT. lagrangian_avg ) THEN 
       CALL GM_terms_LDKM(u_in, mu_loc, cv_loc, ne_local, nlocal, filt_in(:,1), filt_in(:,2), filt_in(:,3), filt_in(:,4))! order T_LM, T_MM, T_KN, T_NN  
    END IF


      !--------------------------------------END Calculate Lij and Sij and Ksts-------------------------------------------------


      !-----------------------------------Calculate tau_ij (modeled)--------------------------------------------------- 

    !
    ! find dynCs = <LijMij>/<MijMij> 
    ! 
    ! in either case calculate the averaged value of Cs
    ! to be logged in __.case_isoturb.log
      
    !Filtering and calculation of M_ij
    !MAX(0,k) used to maintain real square roots


    !ERIC: possibly include ksts, Lij computations within to further
    !optimize
    IF(Cs_type .EQ. 0) THEN
       Cs(:) = 0.0_pr
    ELSE IF(Cs_type .EQ. 1) THEN
       Cs(:) = Cs_in
    ELSE IF (Cs_type .EQ. 2 .OR. Cs_type .EQ. 3) THEN
       !ERIC: GM_term subroutine ------------------------------
       IF (filt_C) THEN  !local volume averaging (Chai 2010)  
          !CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)  !ERIC: adjust for change of variables
          CALL local_lowpass_filt( filt_in(:,1:2), j_lev, nlocal, 2, 1, 2,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF

       IF(lagrangian_avg) THEN  !use lagrangian averaged quantities
          filt_in(:,1) = u_in(:,n_var_compressible_Ilm)
          filt_in(:,2) = u_in(:,n_var_compressible_Imm)
       END IF
       WHERE (filt_in(:,2) == 0.0_pr) !Clip nu_t to avoid Nan
          Cs(:) = 0.0_pr
       ELSEWHERE
          Cs(:) = 0.5_pr*filt_in(:,1)/filt_in(:,2)  !local value
       END WHERE

       !Limiting
       IF (Cs_type .EQ.2) THEN
          Cs(:) = MAX(Cs,-Cs_in)
          Cs(:) = MIN(Cs, Cs_in)
          IF(verb_level .GT.0 .AND. par_rank == 0) PRINT *, ''
          IF(verb_level .GT.0 .AND. par_rank == 0) PRINT *, 'Enforcing upper limit on model coeficients'
       END IF
    ELSE
       IF(par_rank .EQ.0) PRINT *, 'unknown Cs_type, Cs = 0'
       Cs(:) = 0.0_pr
    END IF
    !verb level outputs
    
    !
    ! here we need |S_(on adaptive grid)|
    ! if we need |S| with Sij based on u_in
    ! IF( mdl_filt_type_grid == 0 ) then Smod has what we need from
    ! above. If not we use already calculated one.
    !IF( mdl_filt_type_grid /= 0 .AND. .NOT. DynSmodGridFilt ) THEN
    !   Smod(:) = nu_t(:)
    !END IF

    ! Now calculate nu_t
    !  Cs  * sqrt(k) [delta]
     nu_t(:) = Cs(:)*SQRT(MAX(0.0_pr,u_in(:,n_var_compressible_K)/u_in(:,1)   ))   !nu_t = Cs*sqrt(k) 
     IF (deltaMij) nu_t(:) = nu_t(:)*delta(:)                                      !nu_t = Cs*delta*sqrt(k)

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL(Cs) 
       tmp2 = MAXVAL(Cs)
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMAXVAL=tmp2)
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'LDKM MIN/MAX Cs=', tmp1, tmp2
          !WRITE(*,'(A,1x,e15.7)') "MIN/MAX Smagorinski Coeff = ", tmp1/tmp2
       END IF
       tmp1 = MINVAL(nu_t) 
       tmp2 = MAXVAL(nu_t)
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMAXVAL=tmp2)
       IF (par_rank.EQ.0) THEN
          PRINT *, 'LDKM MIN/MAX nu_t=', tmp1, tmp2
       END IF
       !backscatter fraction
       itmp1 = COUNT(nu_t < 0.0_pr)
       CALL parallel_global_sum(INTEGER=itmp1)
       backscatter_frac = REAL(itmp1,pr)/REAL(nwlt_global,pr)
       IF (par_rank == 0) PRINT *, 'LDKM backscatter_frac', backscatter_frac
    END IF

    !
    ! clip nu + nu_t(:) if called for
    !
    IF( clip_nu_nut ) THEN !Oleg: this is moved, to ensure that clipping is done even for global model.
       nu_t(:) =  MAX( nu_t(:), -mu_loc/u_in(:,1) )

       IF (verb_level.GT.0) THEN
          itmp1 = COUNT( mu_loc/u_in(:,1) + nu_t(:) < 0.0_pr )
          CALL parallel_global_sum( INTEGER=itmp1 )

          tmp1 = MINVAL (nu_t(:) )
          tmp2 = MAXVAL (nu_t(:) )
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, ''
             PRINT *, ' LDKM number of points of (nu +  nu_t(:)) < 0.0   = ', itmp1
             PRINT *, ' nu_t after clipping: MINMAXVAL (nu_t(:) )            = ', tmp1, tmp2
          END IF
       END IF
    END IF


    !calculate stress from nu_t and Ciso
    DO ie = 1, 6
       tau_ij(:,ie) = - 2.0_pr *u_in(:,1)* nu_t(:) * Sij_traceless(:,ie) 
    END DO

    DO ie = 1, 3  !additional terms, i=j
    !   tau_ij(:,ie) =  tau_ij(:,ie) + 2.0_pr/3.0_pr * u_in(:,1)*nu_t(:) * ( S_ij(:,1)+S_ij(:,2)+S_ij(:,3) ) ! -2*nu_t*rho*(-1/3*S_kk)
    !   !ERIC: this term has been neglected by some authors to limited success (Erlebacher 1988, Moin 1991), omit if necessary for debugging
       tau_ij(:,ie) =  tau_ij(:,ie) + 2.0_pr/3.0_pr *MAX(u_in(:,n_var_compressible_K),0.0_pr)  !clipping for realizability  
    END DO
      !--------------------------------------END Calculate tau_ij (modeled)------------------------------- 


      !---------------------------------------Calculate q_j (modeled)------------------------------------- 
    IF(Pra_t_type .EQ. 0) THEN
       Pra_t(:) = 0.0_pr
    ELSE IF(Pra_t_type .EQ. 1) THEN
       Pra_t(:) = Pra_t_in
    ELSE IF (Pra_t_type .EQ. 2 .OR. Pra_t_type .EQ. 3) THEN

       IF(q_coeff_type .EQ. 1 .OR. q_coeff_type .EQ. 2) filt_in(:,3) = Cs*filt_in(:,3)
       
       IF (filt_C) THEN
          ! CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
          CALL local_lowpass_filt( filt_in(:,3:4), j_lev, nlocal, 2, 1, 2,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF
       
       IF(lagrangian_avg) THEN  !use lagrangian averaged quantities
          filt_in(:,3) = u_in(:,n_var_compressible_Ikn)
          filt_in(:,4) = u_in(:,n_var_compressible_Inn)
          IF(q_coeff_type .EQ. 1 .OR. q_coeff_type .EQ. 2) filt_in(:,3) = Cs*filt_in(:,3)  !repeat operation since value has been replaced
       END IF

       IF(q_coeff_type .EQ.1)  THEN!Pra_t 
          WHERE (filt_in(:,3) .EQ. 0.0_pr)  !clip to avoid NaN
             pra_t(:) = 0.0_pr
          ELSEWHERE
             pra_t(:) = filt_in(:,4)/filt_in(:,3)   !Pr_t 
          END WHERE
          
       ELSE IF(q_coeff_type .EQ. 2 .OR. q_coeff_type .EQ. 3) THEN  ! 1/Pra_t OR kappa_t = Cs/Pra_t
          WHERE (filt_in(:,4) .EQ. 0.0_pr)  !clip to avoid NaN
             pra_t(:) = 0.0_pr
          ELSEWHERE
             pra_t(:) = filt_in(:,3)/filt_in(:,4)  ! kappa_t
          END WHERE
       ELSE
          IF(par_rank .EQ. 0 ) PRINT *, 'WARNING: unknown q_coeff_type, kappa_t= 0.0'
          pra_t = 0.0_pr
       END IF
       
       !Limiting
       IF (Pra_t_type .EQ. 2) THEN  !limited dynamic model
          IF(q_coeff_type .EQ. 1) THEN  !pra_t 
             IF(par_rank ==0 ) PRINT *, ''
             IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number not limited or clipped'
          ELSE
             !tmp1 = REAL(COUNT(pra_t .LT. 0.0_pr),pr)
             !tmp2 = REAL(COUNT(pra_t .LT. pra_t_in),pr)
             !CALL parallel_global_sum( REAL=tmp1 )
             !CALL parallel_global_sum( REAL=tmp2 )
             pra_t(:) = MAX(pra_t,-pra_t_in)   !ERIC: clip to zero?
             pra_t(:) = MIN(pra_t, pra_t_in)
             IF(par_rank ==0 ) PRINT *, ''
             IF(par_rank ==0 .AND. q_coeff_type .EQ. 2) PRINT *, 'Turbulent Prandtl number (1/Pra_t) magnitude clipped', pra_t_in
             IF(par_rank ==0 .AND. q_coeff_type .EQ. 3) PRINT *, 'Turbulent kappa (Cs/Pra_t) number magnitude clipped', pra_t_in
             !IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number clipped to positive values', tmp1 
             !IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number clipped to lower value (cumulative with positive clipping)', tmp2
          END IF
       END IF
    END IF
    
    IF (verb_level.GT.0) THEN
       tmp1 = minval(pra_t)
       tmp2 = maxval(pra_t)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          IF (q_coeff_type .EQ. 1) THEN
             PRINT *, 'Pra_t '
             PRINT *, 'min/max( Pr_t ) = ', tmp1, tmp2
          ELSE IF (q_coeff_type .EQ. 2) THEN
             PRINT *, '1/Pra_t '
             PRINT *, 'min/max( 1/Pr_t ) = ', tmp1, tmp2
          ELSE 
             PRINT *, 'kappa_t '
             PRINT *, 'min/max( kappa_t ) = ', tmp1, tmp2
          END IF
       END IF
       !ERIC: is there a similar check to backscatter?
    END IF
    
    !calculate q_k
    DO i = 1,3
       IF(q_coeff_type .EQ. 1) THEN  ! Pra_t 
          WHERE (pra_t .EQ. 0.0_pr)
             q_k(:,i) = 0.0_pr
          ELSEWHERE
             q_k(:,i) = -u_in(:,1)*nu_t(:)/pra_t*dT(1,:,i) 
          END WHERE
       ELSE IF (q_coeff_type .EQ. 2 ) THEN  ! 1/Pra_t
          q_k(:,i) = -u_in(:,1)*nu_t(:)*pra_t*dT(1,:,i)
       ELSE IF (q_coeff_type .EQ. 3 ) THEN  ! kappa_t
          q_k(:,i) = -u_in(:,1)* SQRT(MAX( u_in(:,n_var_compressible_K)/u_in(:,1) ,0.0_pr))  *pra_t*dT(1,:,i)
       ELSE
          q_k(:,i) = 0.0_pr
       END IF
       IF(deltaMij) q_k(:,i) = delta(:)*q_k(:,i)
    END DO
    
    !----------------------------------END Calculate q_j (modeled)-------------------------------------- 
    
    IF (verb_level.GT.0) THEN
       tmp1 = minval(q_k)
       tmp2 = maxval(q_k)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'q_k '
          PRINT *, 'min/max( q_k ) = ', tmp1, tmp2
       END IF
    END IF
  
  END SUBROUTINE sgs_compressible_LDKM_model
  


  !needed vars:  mu: dynamic, nondimensional
  !              nu_t: for mu_tot on diss_sgs !ERIC: ensure proper nu_t and mu_loc are passed
  SUBROUTINE sgs_compressible_LDKM_residual_terms( u_in, f_correlation, diss_sol, diss_dilat, p_dilatation, nu_t, mu_loc, a0_in, Sij_traceless, ne_local, nlocal) 
    USE util_vars        ! dA  
    USE parallel
    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
    
    IMPLICIT NONE

    INTEGER,                                  INTENT (IN)   :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,ne_local), INTENT (IN)   :: u_in
    REAL (pr), DIMENSION (1:nlocal,6),        INTENT (IN)   :: Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,dim),      INTENT (OUT)  :: f_correlation
    REAL (pr), DIMENSION (1:nlocal),          INTENT (OUT)  :: diss_sol, diss_dilat, p_dilatation
    REAL (pr), DIMENSION (1:nlocal,1),        INTENT (IN)   :: nu_t, mu_loc  !kinematic turbulent viscosity and molecular dynamic viscosity
    REAL (pr),                                INTENT (IN)   :: a0_in         ! nondimensionalized speed of sound

    INTEGER   :: i,j

    REAL (pr), DIMENSION (1:nlocal,dim)         :: G, W, L
    REAL (pr), DIMENSION (1:nlocal)             :: E_c, F_c  !For Germano approach to calculate C_diss_dilat
    REAL (pr), DIMENSION (1:nlocal)             :: E_s, F_s, E_star, F_star  !For Germano approach to calculate C_diss_sgs and C_diss_star
    REAL (pr), DIMENSION (1:nlocal)             :: P_LHS, P_RHS  !For Chai (2010) modeling approximation for pressure dilatation term
    !REAL (pr), DIMENSION (1:nlocal)             :: C_f, C_diss_sol, C_diss_dilat, C_pi  !check shape optimization for singular dimensional arrrays

    REAL (pr), DIMENSION (1:nlocal,6)           :: filt_in  !ERIC: possibly fewer dimensions needed to save memory
    REAL (pr), DIMENSION (1:nlocal)             :: rho2, ksts, krts
    REAL (pr), DIMENSION (1:nlocal)             :: uu_tilde, model_visc_loc   

    REAL (pr), DIMENSION (1:nlocal,dim)         :: v_testfilt, v_gridfilt      ! (rho*u)_hat/rho_hat
    REAL (pr), DIMENSION (dim*2,1:nlocal,dim)       :: du, d2u
    REAL (pr), DIMENSION (1:nlocal,dim*dim)       :: vel_grad, vel_grad_testfilt

    REAL (pr), DIMENSION (1:nlocal,6) :: S2_ij
    REAL (pr), DIMENSION (1:nlocal)   :: Smod2
    REAL (pr)                         :: tmp1, tmp2


    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_compressible_LDKM_residual_terms()" 
       END IF
       DO j=1,dim
          tmp1 = MINVAL(u_in(:,j))
          tmp2 = MAXVAL(u_in(:,j))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAX( u_in(:,j) )  = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_compressible_LDKM_residual_terms()"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF
    
    IF( dim /= 3 ) THEN
       IF (par_rank.EQ.0) PRINT *, 'Error, Dynamic k-eqn Germano model is only defined for 3D simulations'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF(sgsmodel_compressible /= sgsmodel_compressible_LDKM ) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'CALCULATING RESIDUAL TERMS: sgsmodel is incorrect for compressible LDKM'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF (verb_level.GT.0 .AND. par_rank.EQ.0)  PRINT *,'In sgs_compressible_LDKM_residual_terms() '
    
    !verify inputs
    IF (verb_level.GT.0) THEN
       tmp1 = minval(nu_t)
       tmp2 = maxval(nu_t)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'residual terms, verify inputs '
          PRINT *, 'min/max( nu_t ) = ', tmp1, tmp2
       END IF
       tmp1 = minval(mu_loc)
       tmp2 = maxval(mu_loc)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( mu_loc ) = ', tmp1, tmp2
          PRINT *, 'a0_in             = ', a0_in 
       END IF
    END IF

    !ERIC: make sure that this is the same as calculated in sgs_compressible_model, possibly make ksts a global

      !-------------------------------------- Calculate Ksts (via L_ij)-------------------------------------------------
    !determine coefficient

    !ERIC: check all sign conventions       

    !Test filter to calculate L
    filt_in(:,1) = u_in(:,1)  !rho 
    filt_in(:,2) = u_in(:,2)  !rho*u
    filt_in(:,3) = u_in(:,3)  !rho*v
    filt_in(:,4) = u_in(:,4)  !rho*w

    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    rho2(:)  = filt_in(:,1) !need this variable in many other calculations
    DO j = 1,dim
       v_testfilt(:,j) = filt_in(:,j+1)/filt_in(:,1)   !    (rho*u_j)_hat/(rho)_hat
       v_gridfilt(:,j) = u_in(:,j+1)/u_in(:,1)
    END DO

    !Ordering corresponds with Sij 
    L(:,1) = -filt_in(:,2)*filt_in(:,2)/filt_in(:,1)  !(rho*u)(rho*u)/(rho)
    L(:,2) = -filt_in(:,3)*filt_in(:,3)/filt_in(:,1)  !(rho*v)(rho*v)/(rho)
    L(:,3) = -filt_in(:,4)*filt_in(:,4)/filt_in(:,1)  !(rho*w)(rho*w)/(rho)


    filt_in(:,1) = u_in(:,2)*u_in(:,2)/u_in(:,1)  !rho*u*u 
    filt_in(:,2) = u_in(:,3)*u_in(:,3)/u_in(:,1)  !rho*v*v 
    filt_in(:,3) = u_in(:,4)*u_in(:,4)/u_in(:,1)  !rho*w*w 

    CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)

    DO j = 1,dim
       L(:,j) = L(:,j) + filt_in(:,j)
    END DO
    !L_ij is determined 

    !Ksts   
    !Define Ksts based on the Leonard stress, ERIC: verify
    krts = 0.5_pr*SUM( L(:,1:3), DIM=2 )/rho2
    filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)  !ERIC: possibly move to first filtering operation to reduce filter calls
    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
    ksts = (0.5_pr*SUM( L(:,1:3), DIM=2 ) + filt_in(:,1))/rho2
    
    IF (verb_level.GT.0) THEN
       tmp1 = minval(u(:,n_var_compressible_K)/u(:,1))
       tmp2 = maxval(u(:,n_var_compressible_K)/u(:,1))
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'min/max( ksgs ) = ', tmp1, tmp2
       END IF
       tmp1 = minval(krts)
       tmp2 = maxval(krts)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'min/max( krts ) = ', tmp1, tmp2
       END IF
       tmp1 = minval(ksts)
       tmp2 = maxval(ksts)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( ksts ) = ', tmp1, tmp2
          PRINT *, ' clipping krts, ksts'
       END IF
    END IF
    krts = MAX(krts, 0.0_pr)
    ksts = MAX(ksts, 0.0_pr)


    !mu for calculating model coefficients---------------------------------------
    !model_visc_loc(:) = mu_loc(:,1) + u_in(:,1)*nu_t(:,1)  !total viscosity, using grid-level density (1/Re is included in mu_loc)
    model_visc_loc(:) = mu_loc(:,1)                         !ERIC: Chai 2012 omits the turbulent viscosity 
    
    !-------------------------------- Calculate f_correlation -------------------------------
    
    !k - gradient 
    filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)/u_in(:,1)   !ksgs -clipped for realizability
    filt_in(:,2) = ksts                                     !ksts
    CALL c_diff_fast(filt_in(:,1:2), du(1:2,:,:), d2u(1:2,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)  !dk/dx
    f_correlation(:,1:3) = du(1,:,1:3)  !use of variable to save memory

    IF(C_f_type .EQ.0) THEN
       C_f = 0.0_pr
    ELSE IF (C_f_type .EQ.1) THEN
       C_f = C_f_in
    ELSE IF (C_f_type .EQ. 2 .OR. C_f_type .EQ. 3) THEN 
       !Calculate W_j
       DO j = 1,3
          filt_in(:,j) = u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_compressible_K)/u_in(:,1) ))*du(1,:,j)  !nspotransrho * sqrt(k_sgs) *d ksgs/dx
       END DO

       IF(deltaMij)  THEN  !include filter width in test filter (considering adaptive grid), Mirrored off of Guliano's code
          DO j=1,3
             filt_in(:,j) = delta(:)*filt_in(:,j)
          END DO
       END IF

       CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)

       IF(deltaMij)  THEN  !include filter width in test filter (considering adaptive grid), Mirrored off of Guliano's code
          DO j=1,3
             W(:,j) = rho2*Mcoeff*delta(:)*SQRT(MAX(0.0_pr,ksts))*du(2,:,j) - filt_in(:,j)
          END DO
       ELSE
          DO j=1,3
             W(:,j) = rho2*Mcoeff*SQRT(MAX(0.0_pr,ksts))*du(2,:,j) - filt_in(:,j)
          END DO
       END IF

       !Calculate G_j
       uu_tilde = MAX(u_in(:,n_var_compressible_K),0.0_pr)
       DO j = 1,3
          uu_tilde = uu_tilde + 0.5_pr*u_in(:,j+1)**2.0_pr/u_in(:,1)    !1/2 * (rho u_k u_k) = rho*k + 1/2 * rho u_k u_k
       END DO


       DO j = 1,3
          filt_in(:,j) = uu_tilde * u_in(:,j+1)/ u_in(:,1)
       END DO
       filt_in(:,4) = uu_tilde
       CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)


       !ERIC:should total viscosity be used in f_correlation (Menon doesn't use these residual terms)
       DO j = 1,3
          G(:,j) = filt_in(:,j) - uu_tilde*v_testfilt(:,j)  
       END DO

       !Calculate model coefficient (C_f*delta if .NOT. deltaMij)

       filt_in(:,1) = SUM(W(:,1:3)*G(:,1:3),DIM=2)
       filt_in(:,2) = SUM(W(:,1:3)*W(:,1:3),DIM=2)

       IF (filt_C) THEN
          !CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
          CALL local_lowpass_filt( filt_in(:,1:2), j_lev, nlocal, 2, 1, 2,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF

       WHERE (filt_in(:,2) .EQ. 0.0_pr) 
          C_f = 0.0_pr
       ELSEWHERE
          C_f = filt_in(:,1)/filt_in(:,2) 
       END WHERE

       !Limiting
       IF (C_f_type .EQ. 2) THEN
          C_f(:) = MAX(C_f,-C_f_in)
          C_f(:) = MIN(C_f, C_f_in)
          IF(par_rank ==0) PRINT *, ''
          IF(par_rank == 0) PRINT *, 'Enforcing upper limit on C_f' 
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'unknown C_f_type, C_f = 0.0'
       C_f = 0.0_pr
    END IF

    IF (verb_level.GT.0) THEN
       tmp1 = minval(C_f)
       tmp2 = maxval(C_f)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'C_f '
          PRINT *, 'min/max( C_f ) = ', tmp1, tmp2
       END IF
    END IF

    DO j = 1,3
       f_correlation(:,j) = C_f * u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_compressible_K)/u_in(:,1))) * f_correlation(:,j) !C_f *rho*delta*sqrt(k_sgs)*dk/dx_j
    END DO

    IF(deltaMij) THEN
       DO j = 1,3
          f_correlation(:,j) = f_correlation(:,j)*delta
       END DO
    END IF
    !ERIC: any verb level or ouput checks for f_correlation?
    !--------------------------------- END f_correlation ------------------------------------

    !-------- CALCULATE DISS_SOL ---------------------
     !gradients necessary for p_dilatational terms
   !Reuse of variable for the derivative
    DO i = 1,3
       vel_grad(:,i) = u_in(:,i+1)/u_in(:,1)
    END DO
    vel_grad(:,4:6)  = v_testfilt(:,1:3)

    CALL c_diff_fast(vel_grad(:,1:6), du(1:6,:,:), d2u(1:6,:,:), j_lev, nlocal, HIGH_ORDER, 10, 6, 1, 6)  


    IF(C_diss_sol_type .EQ.0) THEN
       C_diss_sol = 0.0_pr
    ELSE IF (C_diss_sol_type .EQ.1) THEN
       C_diss_sol = C_diss_sol_in
    ELSE IF (C_diss_sol_type .GE. 2 .OR. C_diss_sol_type .LE. 5) THEN !dynamic coefficient

       !CALL Sij( v_gridfilt, nlocal, S_ij,  Smod,  .TRUE.)
       CALL Sij( v_testfilt, nlocal, S2_ij, Smod2, .TRUE.)

       vel_grad(:,1) = du(1,:,1) ! D_11
       vel_grad(:,2) = du(2,:,2) ! D_22
       vel_grad(:,3) = du(3,:,3) ! D_33
       vel_grad(:,4) = du(1,:,2) ! D_12
       vel_grad(:,5) = du(1,:,3) ! D_13
       vel_grad(:,6) = du(2,:,1) ! D_21
       vel_grad(:,7) = du(2,:,3) ! D_23
       vel_grad(:,8) = du(3,:,1) ! D_31
       vel_grad(:,9) = du(3,:,2) ! D_32

       vel_grad_testfilt(:,1) = du(4,:,1) ! D_11
       vel_grad_testfilt(:,2) = du(5,:,2) ! D_22
       vel_grad_testfilt(:,3) = du(6,:,3) ! D_33
       vel_grad_testfilt(:,4) = du(4,:,2) ! D_12
       vel_grad_testfilt(:,5) = du(4,:,3) ! D_13
       vel_grad_testfilt(:,6) = du(5,:,1) ! D_21
       vel_grad_testfilt(:,7) = du(5,:,3) ! D_23
       vel_grad_testfilt(:,8) = du(6,:,1) ! D_31
       vel_grad_testfilt(:,9) = du(6,:,2) ! D_32

       !Make traceless

       DO i = 1,3
          DO j = 1,3
             vel_grad(:,i)      = vel_grad(:,i)      - vel_grad(:,j)     /3.0_pr 
             vel_grad_testfilt(:,i) = vel_grad_testfilt(:,i) - vel_grad_testfilt(:,j)/3.0_pr 
          END DO
       END DO

       filt_in(:,1) = Sij_traceless(:,1)*vel_grad(:,1) + Sij_traceless(:,2)*vel_grad(:,2)  + Sij_traceless(:,3)*vel_grad(:,3) &
                + Sij_traceless(:,4)*(vel_grad(:,4)+vel_grad(:,6)) + Sij_traceless(:,5)*(vel_grad(:,5)+vel_grad(:,8))  + Sij_traceless(:,6)*(vel_grad(:,7)+vel_grad(:,9))
       filt_in(:,1) = 2.0_pr*model_visc_loc *filt_in(:,1)
       CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)

       !DO NOT FILTER 
       filt_in(:,2) = S2_ij(:,1)*vel_grad_testfilt(:,1) + S2_ij(:,2)*vel_grad_testfilt(:,2)  + S2_ij(:,3)*vel_grad_testfilt(:,3) &
                + S2_ij(:,4)*(vel_grad_testfilt(:,4)+vel_grad_testfilt(:,6)) + S2_ij(:,5)*(vel_grad_testfilt(:,5)+vel_grad_testfilt(:,8)) &
                + S2_ij(:,6)*(vel_grad_testfilt(:,7)+vel_grad_testfilt(:,9))
       filt_in(:,2) = 2.0_pr*model_visc_loc *filt_in(:,2)
   
       E_s = filt_in(:,1) - filt_in(:,2)

       IF (par_rank ==0) PRINT *, 'clipping eps_rts'
       E_s = MAX(E_s, 0.0_pr)


       F_s          = rho2      * MAX(ksts,0.0_pr)**1.5_pr/Mcoeff
       IF(deltaMij) F_s = F_s/delta

       IF (C_diss_sol_type .EQ. 2 .OR. C_diss_sol_type .EQ. 3) THEN !Germano - like scaling, otherwise, Bardina (Chai and Mahesh 2012) 
          filt_in(:,1) = u_in(:,1) * MAX(u_in(:,n_var_compressible_K)/u_in(:,1),0.0_pr)**1.5_pr  !rho * ksgs^1.5
          IF(deltaMij) filt_in(:,1) = filt_in(:,1)/delta
          CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
          F_s = F_s - filt_in(:,1)  
       END IF    

       !Model Coefficient:
       IF (filt_C) THEN  !ERIC: reduce to single filter call
          !CALL mdl_filt_by_type(E_s,1,TESTfilter)
          !CALL mdl_filt_by_type(F_s,1,TESTfilter)
          CALL local_lowpass_filt( E_s, j_lev, nlocal, 1, 1, 1,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
          CALL local_lowpass_filt( F_s, j_lev, nlocal, 1, 1, 1,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF
       WHERE (F_s .LE. 0.0_pr)  !Clipping to avoid NaN and negative (unrealizable) values
          C_diss_sol = 0.0_pr
       ELSEWHERE
          C_diss_sol = E_s/F_s  !closed equation, since E_s and F_s are scalars
       END WHERE

       !Limiting
       IF ((C_diss_sol_type .EQ. 2) .OR. (C_diss_sol_type .EQ. 4)) THEN !clipping dynamic coefficient
          C_diss_sol(:) = MAX(C_diss_sol, 0.0_pr)    !C_diss_sol must be non-negative
          C_diss_sol(:) = MIN(C_diss_sol, C_diss_sol_in)
          IF(par_rank == 0) PRINT *, ''
          IF(par_rank == 0) PRINT *, 'Enforcing upper limit on C_diss_sgs'
       END IF

       IF (verb_level.GT.0) THEN
          tmp1 = minval(E_s)
          tmp2 = maxval(E_s)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, ''
             PRINT *, 'C_diss_sol: GERMANO '
             PRINT *, 'min/max( eps_rts ) = ', tmp1, tmp2
          END IF
          tmp1 = minval(F_s)
          tmp2 = maxval(F_s)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'min/max( C_diss_sol - DENOMINATOR ) = ', tmp1, tmp2
          END IF
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'unknown C_diss_sol_type, C_diss_sol = 0.0'
       C_diss_sol = 0.0_pr
    END IF


    IF (verb_level.GT.0) THEN
       tmp1 = minval(C_diss_sol)
       tmp2 = maxval(C_diss_sol)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_diss_sol) = ', tmp1, tmp2
       END IF
    END IF


    !Calculate diss_sgs
    diss_sol(:) = C_diss_sol(:) * u_in(:,1) * MAX(u(:,n_var_compressible_K)/u_in(:,1),0.0_pr)**1.5_pr  !C_diss  * rho * k^2.5/delta
    IF(deltaMij) diss_sol(:) = diss_sol(:)/delta(:)
    !--------------------------------- END diss_sol ---------------------------------------


    !-------------------------------- Calculate diss_dilat --------------------------------


    IF(C_diss_dilat_type .EQ.0) THEN
       C_diss_dilat = 0.0_pr
    ELSE IF (C_diss_dilat_type .EQ.1) THEN
       C_diss_dilat = C_diss_dilat_in
    ELSE IF (C_diss_dilat_type .GE. 2 .OR. C_diss_dilat_type .LE. 5) THEN 
       !Dynamic coefficient
       filt_in(:,1) = 0.0_pr  !ERIC: combine filter calls with calculation of diss_sgs
       DO i = 1,3
          filt_in(:,1) = filt_in(:,1) + du(i,:,i) **2.0_pr  
       END DO
       CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
       DO i = 1,3
          filt_in(:,1) = filt_in(:,1) - du(i+dim,:,i)**2.0_pr
       END DO
       E_c = model_visc_loc*5.0_pr/3.0_pr*filt_in(:,1)

       IF (par_rank ==0) PRINT *, 'clipping eps_rts (dilatational)'
       E_c = MAX(E_c, 0.0_pr)

       F_c = 2.0_pr/a0_in**2.0_pr*rho2*MAX(ksts,0.0_pr)**2.5_pr/Mcoeff
       IF(deltaMij) F_c = F_c/delta

       IF((C_diss_dilat_type .EQ. 2) .OR. (C_diss_dilat_type .EQ. 3)) THEN !Germano - like scaling, otherwise, Bardina (Chai and Mahesh 2012) 
          filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)**2.5_pr/u_in(:,1)**1.5_pr
          IF(deltaMij) filt_in(:,1) = filt_in(:,1)/delta
          CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
          F_c = F_c - 2.0_pr/a0_in**2.0_pr* filt_in(:,1)
       END IF


       !Model Coefficient:
       IF (filt_C) THEN
          !CALL mdl_filt_by_type(E_c(:),1,TESTfilter)
          !CALL mdl_filt_by_type(F_c(:),1,TESTfilter)
          CALL local_lowpass_filt( E_c, j_lev, nlocal, 1, 1, 1,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
          CALL local_lowpass_filt( F_c, j_lev, nlocal, 1, 1, 1,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF
       WHERE (F_c .LE. 0.0_pr)  !Clipping to avoid NaN and negative (unrealizable) values
          C_diss_dilat = 0.0_pr
       ELSEWHERE
          C_diss_dilat = E_c/F_c  !closed equation, since E_c and F_c are scalars
       END WHERE

       !Limiting
       IF ((C_diss_dilat_type .EQ. 2) .OR. (C_diss_dilat_type .EQ. 4)) THEN
          C_diss_dilat(:) = MAX(C_diss_dilat, 0.0_pr)   !negative values unrealizable
          C_diss_dilat(:) = MIN(C_diss_dilat, C_diss_dilat_in)
          IF( par_rank == 0) PRINT *, ''
          IF(par_rank == 0) PRINT *, 'Enforcing upper limit on C_diss_dilat'
       END IF

       IF (verb_level.GT.0) THEN
          tmp1 = minval(E_c)
          tmp2 = maxval(E_c)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, ''
             PRINT *, 'C_diss_dilat '
             PRINT *, 'min/max( C_diss_dilat - NUMERATOR ) = ', tmp1, tmp2
          END IF
          tmp1 = minval(F_c)
          tmp2 = maxval(F_c)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'min/max( C_diss_dilat - DENOMINATOR ) = ', tmp1, tmp2
          END IF
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'unknown C_diss_dilat_type, C_diss_dilat = 0.0'
       C_diss_dilat = 0.0_pr
    END IF


    IF (verb_level.GT.0) THEN
       tmp1 = minval(C_diss_dilat)
       tmp2 = maxval(C_diss_dilat)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_diss_dilat) = ', tmp1, tmp2
       END IF
    END IF

    !Calculate diss_dilat
    diss_dilat(:) = C_diss_dilat(:) * 2.0_pr/a0_in**2.0_pr*MAX(u(:,n_var_compressible_K),0.0_pr)**2.5_pr/u_in(:,1)**1.5_pr  !C_diss * 2/a^2.0_pr * rho * k^2.5/delta
    IF(deltaMij) diss_dilat(:) = diss_dilat(:)/delta(:)
    !---------------------------------- END diss_dilat ------------------------------------

    !-------------------------------- Calculate p_dilatation ------------------------------
    !Germano identity used with series expansion
    !NOTE: this approach assumes an isotropic, uniform filter at the grid level (Bedford and Yao, 1993)
    
    !ERIC: sanity check on pressure
    IF (.FALSE. ) THEN
       tmp1 = SUM(dA*u(:,n_integrated+1))
       tmp2 = SUM(dA)
       CALL parallel_global_sum(REAL=tmp1)
       CALL parallel_global_sum(REAL=tmp2)
       IF (par_rank .EQ. 0)  PRINT *, ''
       IF (par_rank .EQ. 0)  PRINT *, 'SANITY CHECK: nondimensional, volume-averaged pressure:', tmp1/tmp2
    END IF

    IF(C_pi_type .EQ.0) THEN
       C_pi = 0.0_pr
    ELSE IF (C_pi_type .EQ.1) THEN
       C_pi = C_pi_in
    ELSE IF (C_pi_type .EQ. 2 .OR. C_pi_type .EQ. 3) THEN 

       filt_in(:,1) = u(:,n_integrated+1) ! p 
       filt_in(:,2) = 0.0_pr
       DO j=1,3
          filt_in(:,2) = filt_in(:,2) + u(:,n_integrated+1) * du(j,:,j)  !p*du_j/dx_j
       END DO
       CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
       !CALL mdl_filt_by_type(filt_in(:,1:2),2,2) !ERIC: (2 is 2eps) to use same filtering across both levels, since it is the integral of the kernal we are seeking
       P_LHS = filt_in(:,2)
       DO j = 1,3
          P_LHS = P_LHS - filt_in(:,1)*du(j+dim,:,j)     !(p*du_j/dx_j)_hat - p_hat*     d (u_k)_hat/dx_k
       END DO

       !RHS: series expansion
       filt_in(:,2) = 0.0_pr
       filt_in(:,4) = 0.0_pr
       DO j = 1,3
          filt_in(:,2) = filt_in(:,2) + du(j+dim,:,j)  !d (u_k)_hat/dx_k
          filt_in(:,4) = filt_in(:,4) + du(j,:,j)      !du_j/dx_j
       END DO
       filt_in(:,3) = u(:,n_integrated+1)  
    
       !order of variables
       ! 1 = p_hat
       ! 2 = d (u_k)_hat/dx_k
       ! 3 = p
       ! 4 = du_k/dx_k
       CALL c_diff_fast(filt_in(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nlocal, HIGH_ORDER, 10, 4, 1, 4)  
    
       filt_in(:,1) = 0.0_pr
       filt_in(:,2) = 0.0_pr      !not filtered, used to minimize loops
       DO j = 1,3
          filt_in(:,1) = filt_in(:,1) + du(3,:,j)*du(4,:,j)   !dp/dx_j * d/dx_j( du_k/dx_k )
          filt_in(:,2) = filt_in(:,2) + Mcoeff**2.0_pr*du(1,:,j)*du(2,:,j)   !dp/dx_j * d/dx_j( du_k/dx_k )  !ERIC: Mcoeff ^2?
       END DO
       IF(deltaMij) THEN
          filt_in(:,1) = filt_in(:,1)*delta**2.0_pr
          filt_in(:,2) = filt_in(:,2)*delta**2.0_pr
       END IF
       CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
       !CALL mdl_filt_by_type(filt_in(:,1:2),2,2) !ERIC:(2 is 2eps) to use same filtering across both levels, since it is the integral of the kernal we are seeking

       !Calculate C_pi
       !Extra steps used to aid debugging
       P_RHS = filt_in(:,2) - filt_in(:,1)
       IF (filt_C) THEN
          !CALL mdl_filt_by_type(P_LHS(:),1,TESTfilter)
          !CALL mdl_filt_by_type(P_RHS(:),1,TESTfilter)
          CALL local_lowpass_filt( P_LHS, j_lev, nlocal, 1, 1, 1,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
          CALL local_lowpass_filt( P_RHS, j_lev, nlocal, 1, 1, 1,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF
       WHERE (P_RHS .EQ. 0.0_pr)  !Clipping to avoid NaN
          C_pi = 0.0_pr
       ELSEWHERE
          C_pi = P_LHS/P_RHS
       END WHERE

       !Limiting
       IF (C_pi_type .EQ. 2) THEN
          C_pi(:) = MAX(C_pi,-C_pi_in)
          C_pi(:) = MIN(C_pi, C_pi_in)
          IF( par_rank == 0) PRINT *, ''
          IF( par_rank == 0) PRINT *, 'Enforcing upper limit on abs(C_pi)'
          C_pi(:) = MAX(C_pi,0.0_pr)
          IF( par_rank == 0) PRINT *, 'Enforcing positivity on C_pi'
       END IF


       IF (verb_level.GT.0) THEN
          tmp1 = minval(P_LHS)
          tmp2 = maxval(P_LHS)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, ''
             PRINT *, 'C_pi '
             PRINT *, 'min/max( C_pi - NUMERATOR ) = ', tmp1, tmp2
          END IF
          tmp1 = minval(P_RHS)
          tmp2 = maxval(P_RHS)
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) THEN
             PRINT *, 'min/max( C_pi - DENOMINATOR ) = ', tmp1, tmp2
          END IF
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'unknown C_pi_type, C_pi = 0.0'
       C_pi = 0.0_pr
    END IF

    IF (verb_level.GT.0) THEN
       tmp1 = minval(C_pi)
       tmp2 = maxval(C_pi)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( C_pi ) = ', tmp1, tmp2
       END IF
    END IF

    !Calculate p_dilatation
    p_dilatation(:) = 0.0_pr
    DO j = 1,3
       p_dilatation(:) = C_pi(:) * du(3,:,j)*du(4,:,j)
    END DO
    IF(deltaMij) p_dilatation(:) = p_dilatation(:) * delta(:)**2.0_pr

    IF (verb_level.GT.0) THEN
       IF(par_rank .EQ.0) PRINT *, 'Finishing LDKM_residual_terms'
    END IF

    !--------------------------------- END p_dilatation -----------------------------------

    !IF (verb_level.GT.0) THEN
    IF (.TRUE.) THEN
       tmp1 = minval(f_correlation)
       tmp2 = maxval(f_correlation)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'min/max( f_correlation ) = ', tmp1, tmp2
       END IF
       tmp1 = minval(diss_sol)
       tmp2 = maxval(diss_sol)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( diss_sol ) = ', tmp1, tmp2
       END IF
       tmp1 = minval(diss_dilat)
       tmp2 = maxval(diss_dilat)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( diss_dilat ) = ', tmp1, tmp2
       END IF
       tmp1 = minval(p_dilatation)
       tmp2 = maxval(p_dilatation)
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'min/max( p_dilatation ) = ', tmp1, tmp2
       END IF
    END IF

  END SUBROUTINE sgs_compressible_LDKM_residual_terms


  ! Calculate: 
  !    L_ij * M_ij
  !    M_ij * M_ij
  !    N_j * K_j
  !    K_j * K_j
  SUBROUTINE GM_terms_LDKM(u_in, mu_loc, cv_loc, ne_local, nlocal, T_LM, T_MM, T_KN, T_NN)   !ERIC: check that these variables are sufficient, and no extras are needed
    USE util_vars        ! dA 
    IMPLICIT NONE
    INTEGER,                                  INTENT (IN)            :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,ne_local), INTENT (IN)            :: u_in
    REAL (pr),                                INTENT (IN)            :: cv_loc    ! specific heat, to compute temperature
    REAL (pr), DIMENSION (1:nlocal),          INTENT (IN)            :: mu_loc    ! dynamic viscosity (nondimensional)
    REAL (pr), DIMENSION (1:nlocal),          INTENT (OUT)           :: T_LM, T_MM, T_KN, T_NN  ! output dynamic coefficient terms

    !ERIC: maybe output derivatives (temperature and stress) for re-use if subroutine is used outside of lagrangian averaging
    REAL (pr), DIMENSION (1:nlocal,6) :: S_ij, S2_ij
    REAL (pr), DIMENSION (1:nlocal)   :: Smod, Smod2
    REAL (pr), DIMENSION (1:nlocal,6) :: L,M 
    REAL (pr), DIMENSION (1:nlocal,3) :: N,K 
    REAL (pr), DIMENSION (1:nlocal,6) :: filt_in 

    REAL (pr), DIMENSION (1:nlocal)   :: rho2, ksts, Tmptr, Tmptr2 
    REAL (pr), DIMENSION (2,1:nlocal,3)   :: dT, d2T 
    REAL (pr)                         :: tmp1, tmp2, tmp3, tmp4
    INTEGER                           :: i, j, ie, itmp1, nS


    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In GM_terms(): Calculating Cs and Pra_t numerator/denominators" 
       END IF
       DO i=1,dim
          tmp1 = MINVAL(u_in(:,i))
          tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAX( u_in(:,i) )  = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In GM_terms(): Calculating Cs and Pra_t numerator/denominators"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF
    
    IF( dim /= 3 ) THEN
       IF (par_rank.EQ.0) PRINT *, 'Error, Dynamic k-eqn Germano model is only defined for 3D simulations'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF(sgsmodel_compressible /= sgsmodel_compressible_LDKM &
         .OR. ( Cs_type .NE. 2 .AND.  Cs_type .NE. 3 ) &
         .OR. ( Pra_t_type .NE. 2 .AND.  Pra_t_type .NE. 3 )) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'sgsmodel or mdl_types is incorrect for GM_terms, they are unneeded'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF
    
    IF (verb_level.GT.0 .AND. par_rank.EQ.0)  PRINT *,'In GM_terms() '
    






      !-------------------------------------- Calculate Lij and Sij and Ksts-------------------------------------------------
    !determine coefficient

    !ERIC: check all sign conventions       

    !Test filter to calculate L
    filt_in(:,1) = u_in(:,1)  !rho 
    filt_in(:,2) = u_in(:,2)  !rho*u
    filt_in(:,3) = u_in(:,3)  !rho*v
    filt_in(:,4) = u_in(:,4)  !rho*w
    !filt_in(:,5) = u_in(:,n_var_compressible_K)/u_in(:,1)  !possibly filter rho*k_sgs if ksgs2 is no longer needed

    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    rho2(:)  = filt_in(:,1) !need this variable in many other calculations

    !Ordering corresponds with Sij 
    L(:,1) = -filt_in(:,2)*filt_in(:,2)/filt_in(:,1)  !(rho*u)(rho*u)/(rho)
    L(:,2) = -filt_in(:,3)*filt_in(:,3)/filt_in(:,1)  !(rho*v)(rho*v)/(rho)
    L(:,3) = -filt_in(:,4)*filt_in(:,4)/filt_in(:,1)  !(rho*w)(rho*w)/(rho)
    L(:,4) = -filt_in(:,2)*filt_in(:,3)/filt_in(:,1)  !(rho*u)(rho*v)/(rho)
    L(:,5) = -filt_in(:,2)*filt_in(:,4)/filt_in(:,1)  !(rho*u)(rho*w)/(rho)
    L(:,6) = -filt_in(:,3)*filt_in(:,4)/filt_in(:,1)  !(rho*v)(rho*w)/(rho)


    filt_in(:,1) = u_in(:,2)*u_in(:,2)/u_in(:,1)  !rho*u*u 
    filt_in(:,2) = u_in(:,3)*u_in(:,3)/u_in(:,1)  !rho*v*v 
    filt_in(:,3) = u_in(:,4)*u_in(:,4)/u_in(:,1)  !rho*w*w 
    filt_in(:,4) = u_in(:,2)*u_in(:,3)/u_in(:,1)  !rho*u*v 
    filt_in(:,5) = u_in(:,2)*u_in(:,4)/u_in(:,1)  !rho*u*w 
    filt_in(:,6) = u_in(:,3)*u_in(:,4)/u_in(:,1)  !rho*v*w 
    CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)

    DO j = 1,6
       L(:,j) = L(:,j) + filt_in(:,j)
    END DO
    !L_ij is determined, Verified 8/18/13 

    !Calculate Stress tensor: Grid level (Favre)
    !determine and filter S_ij  (Grid filter level)
    filt_in(:,1) = u_in(:,2)/u_in(:,1)    !u
    filt_in(:,2) = u_in(:,3)/u_in(:,1)    !v
    filt_in(:,3) = u_in(:,4)/u_in(:,1)    !w
    ! calculate both Sij and |S|
    ! use traceless form ERIC: verify that this computation is in agreement with Chai 2010 
    CALL Sij( filt_in(:,1:3),nlocal, S_ij, Smod, .TRUE. ) 
       
    !Simply test-filter grid filterd (Favre) stress tensor
    !filt_in(:,1:6) = S_ij(:,1:6)
    !CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)
    !S2_ij(:,1:6) = S_ij(:,1:6)

    !nS = dim*(dim+1)/2                  !modulus copied from SUBROUTINE Sij
    !Smod2 = SQRT( 2.0_pr*SUM( S2_ij(:,1:dim)**2.0_pr,DIM=2 )    &
    !            + 4.0_pr*SUM( S2_ij(:,dim+1:nS)**2.0_pr,DIM=2)  )

    !Calculate Stress tensor: Test level (Favre)
    DO i=1,4
       filt_in(:,i) = u_in(:,i)
    END DO
    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    !Favre-filtered quantities at the test filter level
    DO i=2,4
       filt_in(:,i) = filt_in(:,i)/filt_in(:,1)
    END DO
    CALL Sij( filt_in(:,2:4),nlocal, S2_ij, Smod2, .TRUE. ) !calculate both Sij and |S|, assume correct

    !Ksts:  !ERIC: ensure is harmonized with ksts calculation in SGS_compressible_LDKM_residual_terms
    ! ignore Favre-filtering order of operations at test level
    !filt_in(:,1) = u_in(:,2)/u_in(:,1)         !u 
    !filt_in(:,2) = u_in(:,3)/u_in(:,1)         !v
    !filt_in(:,3) = u_in(:,4)/u_in(:,1)         !w
    !filt_in(:,4) = (u_in(:,2)**2 + u_in(:,3)**2 + u_in(:,4)**2)/u_in(:,1)**2 
    !CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    !krts = 0.5_pr*( filt_in(:,4) - filt_in(:,1) - filt_in(:,2) - filt_in(:,3) )

    !Ksts   
    !Define Ksts based on the Leonard stress
    filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)   !clipping for realizability  !ERIC: possibly move to first filtering operation to reduce filter calls
    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
    ksts = (0.5_pr*SUM( L(:,1:3), DIM=2 ) + filt_in(:,1))/rho2
    ksts = MAX(ksts,0.0_pr)  !clipping for realizability
      !--------------------------------------END Calculate Lij and Sij and Ksts-------------------------------------------------


      !-----------------------------------Calculate tau_ij (modeled)--------------------------------------------------- 

    !
    ! find dynCs = <LijMij>/<MijMij> 
    ! 
    ! in either case calculate the averaged value of Cs
    ! to be logged in __.case_isoturb.log
      
    !Filtering and calculation of M_ij
    !MAX(0,k) used to maintain real square roots


    !ERIC: possibly include ksts,rho2, Lij computations within to further
    !optimize
    DO j = 1,6
       filt_in(:,j) = u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_compressible_K)/u_in(:,1)))*(S_ij(:,j)  ) !rho sqrt(k) S_ij   
    END DO
    !DO j = 1,3  !i=j; -1/3*S_kk*delta_ij commented out since S_ij is computed traceless
    !   filt_in(:,j) = filt_in(:,j) + u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_compressible_K)/u_in(:,1)))*( - (S_ij(:,1) + S_ij(:,2) + S_ij(:,3))/3.0_pr  ) !rho sqrt(k) (-S_kk/3)   
    !END DO
    IF(deltaMij)  THEN  !Mirrored off of Guliano's code
       DO j=1,6
          filt_in(:,j) = delta(:)*filt_in(:,j)
       END DO
    END IF
    
    CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)
    
    IF (deltaMij) THEN
       DO i=1,6
          M(:,i) = filt_in(:,i) - Mcoeff*delta(:)*rho2(:)*SQRT( MAX(0.0_pr,ksts) )*(S2_ij(:,i)  )  !M_ij  2.0_pr factor not implicit in Cs
       END DO
       !DO i = 1,3 !i=j !commented out since S_ij computed traceless
       !   M(:,i) = M(:,i) - Mcoeff*delta(:)*rho2(:)*SQRT( MAX(0.0_pr,ksts) )*(  -(S2_ij(:,1) + S2_ij(:,2)+ S2_ij(:,3) )/3.0_pr  )  !M_ij  (delta_ij terms for i=j)
       !END DO
    ELSE
       DO i=1,6
          M(:,i) = filt_in(:,i) - Mcoeff*rho2(:)*SQRT( MAX(0.0_pr,ksts) )*(S2_ij(:,i)  )  !M_ij  (no delta_ij terms)
       END DO
       !DO i = 1,3 !i=j !commented out since Sij computed traceless
       !   M(:,i) = M(:,i) - Mcoeff*rho2(:)*SQRT( MAX(0.0_pr,ksts) )*(  -(S2_ij(:,1) + S2_ij(:,2)+ S2_ij(:,3) )/3.0_pr  )  !M_ij  (delta_ij terms for i=j)
       !END DO
    END IF
    
    !use filt_in temporarily to store     
    filt_in(:,1) = L(:,1)*M(:,1) + L(:,2)*M(:,2) + L(:,3)*M(:,3) + 2.0_pr*L(:,4)*M(:,4)   +2.0_pr*L(:,5)*M(:,5)   +2.0_pr*L(:,6)*M(:,6)   ! L_ij*M_ij    
    filt_in(:,2) = M(:,1)*M(:,1) + M(:,2)*M(:,2) + M(:,3)*M(:,3) + 2.0_pr*M(:,4)*M(:,4)   +2.0_pr*M(:,5)*M(:,5)   +2.0_pr*M(:,6)*M(:,6)   ! M_ij*M_ij   
    filt_in(:,3) =   (L(:,1) + L(:,2) + L(:,3))*(M(:,1) + M(:,2) + M(:,3))  !L_mm*Mjj
    
    !possible different weigting delta(:)^(-n) to put more weight where small scales are, i.e. where dissipation is.
    IF (verb_level.GT.0) THEN
       tmp1 = maxval(ABS(dA))
       tmp2 = maxval(ABS(delta))
       tmp3 = maxval(ABS( filt_in(:,1) - filt_in(:,3)/3.0_pr  ))  !Numerator
       tmp4 = maxval(ABS( 2.0_pr*filt_in(:,2)  ))  !Denominator
       CALL parallel_global_sum( REALMAXVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       CALL parallel_global_sum( REALMAXVAL=tmp3 )
       CALL parallel_global_sum( REALMAXVAL=tmp4 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, 'Cs num/denom'
          PRINT *, 'maxval(ABS(dA))     = ', tmp1
          PRINT *, 'maxval(ABS(delta))  = ', tmp2
          PRINT *, 'delta_L2weight      = ', delta_L2weight
          PRINT *, 'maxval(ABS(Lij*Mij - Lmm*Mjj/3)) = ', tmp3
          PRINT *, 'maxval(ABS(  2*Mij*Mij        )) = ', tmp4
       END IF
    END IF
    
    !Calculate Cs !    
    !ERIC: need to adjust method for use with penalization, or does eddy viscosity extend into penalized region?
    !ERIC: is this a reuse of nu_t?, should this be replaced with Cs for clarity?
    !Cs (Cs*delta for deltaMij=F)
    filt_in(:,1) = filt_in(:,1)-filt_in(:,3)/3.0_pr

    !outputs
    T_LM(:) = filt_in(:,1)
    T_MM(:) = filt_in(:,2) 


      !---------------------------------------K_j nad N_j (for modeled heat flux)------------------------------------- 

    !Temperature: filtered and test filtered
    filt_in(:,1) = (u_in(:,5) - 0.5_pr*SUM(u_in(:,2:4)**2.0_pr,DIM=2)/u_in(:,1)    ) /cv_loc     !rho*Temperature
    Tmptr = filt_in(:,1)/u_in(:,1)

    DO i = 1,3
       filt_in(:,i) = u_in(:,i+1)/u_in(:,1)
    END DO
    filt_in(:,4) = u_in(:,5)
    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    Tmptr2 =  (filt_in(:,4) - 0.5_pr*SUM(filt_in(:,1:3)**2.0_pr,DIM=2)/rho2  )/cv_loc/rho2     !rho*Temperature
 
    IF (.FALSE.) THEN
       tmp1 = MINVAL(Tmptr)
       tmp2 = MAXVAL(Tmptr)
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMAXVAL=tmp2)
       IF(par_rank ==0) PRINT *, ''
       IF(par_rank ==0) PRINT *, 'Temperature calculated in GM_terms_LDKM subroutine:', tmp1,tmp2
    END IF  
 
    !Temperature derivatives
    filt_in(:,1) = Tmptr2 
    filt_in(:,2) = Tmptr 
    CALL c_diff_fast(filt_in(:,1:2), dT(1:2,:,:), d2T(1:2,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)
 
    !Filtering for N_k and K_k
    !K_k term
    filt_in(:,1) = u_in(:,2)*Tmptr(:) !rho*u*T
    filt_in(:,2) = u_in(:,3)*Tmptr(:) !rho*v*T
    filt_in(:,3) = u_in(:,4)*Tmptr(:) !rho*w*T
    !N_k term: staggering to reduce filtering calls
    filt_in(:,4) = u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_compressible_K)/u_in(:,1)  )) * dT(2,:,1)    !rho*sqrt(k)* dT/dx_1
    filt_in(:,5) = u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_compressible_K)/u_in(:,1)  )) * dT(2,:,2)    !rho*sqrt(k)* dT/dx_2
    filt_in(:,6) = u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_compressible_K)/u_in(:,1)  )) * dT(2,:,3)    !rho*sqrt(k)* dT/dx_3
    
    IF(deltaMij) THEN
       DO j=4,6
          filt_in(:,j) = delta(:)*filt_in(:,j)
       END DO
    END IF
    
    CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)
    
    
    K(:,1) =  filt_in(:,1)  !(rho*u*T)
    K(:,2) =  filt_in(:,2)  !(rho*v*T)
    K(:,3) =  filt_in(:,3)  !(rho*w*T)
    IF(deltaMij) THEN
       N(:,1) = -Mcoeff*delta(:)*rho2*SQRT(MAX(0.0_pr, ksts ))*dT(1,:,1) + filt_in(:,4)  !M * (rho2) * sqrt(Ksts)*(dT/dx_1)-(rho*|S|*dT/dx_1) 
       N(:,2) = -Mcoeff*delta(:)*rho2*SQRT(MAX(0.0_pr, ksts ))*dT(1,:,2) + filt_in(:,5)  !M * (rho2) * sqrt(Ksts)*(dT/dx_2)-(rho*|S|*dT/dx_2) 
       N(:,3) = -Mcoeff*delta(:)*rho2*SQRT(MAX(0.0_pr, ksts ))*dT(1,:,3) + filt_in(:,6)  !M * (rho2) * sqrt(Ksts)*(dT/dx_3)-(rho*|S|*dT/dx_3) 
    ELSE
       N(:,1) = -Mcoeff         *rho2*SQRT(MAX(0.0_pr, ksts ))*dT(1,:,1) + filt_in(:,4)  !M * (rho2) * sqrt(Ksts)*(dT/dx_1)-(rho*|S|*dT/dx_1) 
       N(:,2) = -Mcoeff         *rho2*SQRT(MAX(0.0_pr, ksts ))*dT(1,:,2) + filt_in(:,5)  !M * (rho2) * sqrt(Ksts)*(dT/dx_1)-(rho*|S|*dT/dx_1) 
       N(:,3) = -Mcoeff         *rho2*SQRT(MAX(0.0_pr, ksts ))*dT(1,:,3) + filt_in(:,6)  !M * (rho2) * sqrt(Ksts)*(dT/dx_1)-(rho*|S|*dT/dx_1) 
    END IF
    
    !final terms for K_k
    filt_in(:,1) = u_in(:,2)           !rho*u
    filt_in(:,2) = u_in(:,3)           !rho*v
    filt_in(:,3) = u_in(:,4)           !rho*w
    filt_in(:,4) = u_in(:,1)*Tmptr(:)  !rho*T
    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    K(:,1) = K(:,1) - filt_in(:,1)*Tmptr2(:)  !(rho*u)(rho*T)/(rho2)
    K(:,2) = K(:,2) - filt_in(:,2)*Tmptr2(:)  !(rho*v)(rho*T)/(rho2)
    K(:,3) = K(:,3) - filt_in(:,3)*Tmptr2(:)  !(rho*w)(rho*T)/(rho2)
    !N_k and K_k are complete
    
    IF (verb_level.GT.0) THEN
       tmp1 = MAXVAL(K)
       tmp2 = MINVAL(K)
       tmp3 = MAXVAL(N)
       tmp4 = MINVAL(N)
       CALL parallel_global_sum( REALMAXVAL=tmp1 )
       CALL parallel_global_sum( REALMINVAL=tmp2 )
       CALL parallel_global_sum( REALMAXVAL=tmp3 )
       CALL parallel_global_sum( REALMINVAL=tmp4 )
       IF (par_rank.EQ.0) THEN
          PRINT *, ''
          PRINT *, '1/Pra_t'
          PRINT *, 'maxval(K_j)     = ', tmp1
          PRINT *, 'minval(K_j)     = ', tmp2
          PRINT *, 'maxval(N_j)     = ', tmp3
          PRINT *, 'minval(N_j)     = ', tmp4
       END IF
    END IF
    
    !ERIC: double check summations
    ! least square error reduction 
    filt_in(:,1) = SUM(K(:,1:3)*N(:,1:3), DIM=2   )   !numerator
    
    
    !filt_in(:,2) = nu_t(:)/SQRT(MAX(0.0_pr,u_in(:,n_var_compressible_K)/u_in(:,1) )) * SUM( N(:,1:3)**2.0_pr,DIM=2 ) !denominator Cs*delta calculated from nu (for some reason, Cs not used in this subroutine)
    filt_in(:,2) = SUM( N(:,1:3)**2.0_pr,DIM=2 ) !denominator Cs*delta calculated from nu (for some reason, Cs not used in this subroutine)
    !IF(deltaMij) filt_in(:,2) = filt_in(:,2)/delta(:)      
    
    IF (verb_level.GT.0) THEN
       tmp1 = MAXVAL(filt_in(:,1))
       tmp2 = MINVAL(filt_in(:,1))
       tmp3 = MAXVAL(filt_in(:,2))
       tmp4 = MINVAL(filt_in(:,2))
       CALL parallel_global_sum( REALMAXVAL=tmp1 )
       CALL parallel_global_sum( REALMINVAL=tmp2 )
       CALL parallel_global_sum( REALMAXVAL=tmp3 )
       CALL parallel_global_sum( REALMINVAL=tmp4 )
       IF (par_rank.EQ.0) THEN
          PRINT *, 'maxval(K_j * N_j)     = ', tmp1
          PRINT *, 'minval(K_j * N_j)     = ', tmp2
          PRINT *, 'maxval(N_j * N_j)     = ', tmp3
          PRINT *, 'minval(N_j * N_j)     = ', tmp4
       END IF
       tmp1 = SUM(filt_in(:,1))
       CALL parallel_global_sum( REAL=tmp1 )
       tmp1 = tmp1/REAL(nwlt_global,pr)
       IF(par_rank .EQ. 0) PRINT *, 'wavelet avg K_j * N_j (denominator)', tmp1
    END IF
    !check alternative formulation 
    
    T_KN(:) = filt_in(:,1)
    T_NN(:) = filt_in(:,2)
    
  END SUBROUTINE GM_terms_LDKM


  SUBROUTINE sgs_compressible_lagrangian_avg_terms(u_integrated, mu_loc, cv_loc, Smod_traceless, ne_local, nlocal)
    IMPLICIT NONE
    INTEGER,                                    INTENT(IN)    :: ne_local, nlocal
    REAL (pr), DIMENSION (nlocal,ne_local),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (nlocal),              INTENT(IN)    :: Smod_traceless
    REAL (pr), DIMENSION (nlocal),              INTENT(IN)    :: mu_loc    
    REAL (pr),                                  INTENT(IN)    :: cv_loc    

 
    REAL (pr), DIMENSION(nlocal,3)            :: v
    !REAL (pr), DIMENSION(nlocal,6)            :: S_ij
    REAL (pr), DIMENSION(nlocal,4)            :: filt_in
    !REAL (pr), DIMENSION(ng)                  :: Smod

    INTEGER :: i

    !compute relaxation timescale
    one_t_rlx1(:) = 1.0_pr/(rlx_coeff*delta*(u_integrated(:,n_var_compressible_Ilm)*u_integrated(:,n_var_compressible_Imm))**-0.0125_pr)         !relaxation timescale (DeStefano 2008)
    one_t_rlx2(:) = 1.0_pr/(rlx_coeff*delta*(u_integrated(:,n_var_compressible_Ikn)*u_integrated(:,n_var_compressible_Inn))**-0.0125_pr)



    !compute dissipation lengthscale
    DO i = 1,dim
       v(:,i) = u_integrated(:,i+1)/u_integrated(:,1)
    END DO
    !CALL Sij( v(:,1:dim),nlocal, S_ij, Smod, .TRUE. ) !ERIC: possibly move this elsewhere to optimize (and pass to modelling subroutines)
    nuI = diff_coeff * delta**2 * Smod_traceless

    ! compute LM, MM, KN, NN
    CALL GM_terms_LDKM(u_integrated, mu_loc, cv_loc, ne_local, nlocal, filt_in(:,1), filt_in(:,2), filt_in(:,3), filt_in(:,4))! order T_LM, T_MM, T_KN, T_NN  !ERIC: compare with LDKM coefficient subroutine

    CALL local_lowpass_filt( filt_in(:,1:4), j_lev, nlocal, 4, 1, 4,&
         lowpassfilt_support, lowpass_filt_type, tensorial_filt)

    sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = filt_in(:,1)
    sgs_mdl_force_cmp(:,n_var_compressible_Imm) = filt_in(:,2)
    sgs_mdl_force_cmp(:,n_var_compressible_Ikn) = filt_in(:,3)
    sgs_mdl_force_cmp(:,n_var_compressible_Inn) = filt_in(:,4)
    

  END SUBROUTINE sgs_compressible_lagrangian_avg_terms

!  !needed vars:  mu: dynamic, nondimensional
!  !              nu_t: for mu_tot on diss_sgs !ERIC: ensure proper nu_t and mu_loc are passed
!  SUBROUTINE sgs_compressible_LDKM_residual_terms( u_in, f_transport, diss_sgs, diss_star, diss_dilat, p_dilatation, nu_t, mu_loc, a0_in, nlocal) 
!    USE util_vars        ! dA  
!    USE parallel
!    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
!    
!    IMPLICIT NONE
!
!    INTEGER,                               INTENT (IN)   :: nlocal
!    REAL (pr), DIMENSION (1:nlocal,dim+3), INTENT (IN)   :: u_in
!    REAL (pr), DIMENSION (1:nlocal,dim),   INTENT (OUT)  :: f_transport
!    REAL (pr), DIMENSION (1:nlocal),       INTENT (OUT)  :: diss_sgs, diss_star, diss_dilat, p_dilatation
!    REAL (pr), DIMENSION (1:nlocal,1),     INTENT (IN)   :: nu_t, mu_loc  !kinematic turbulent viscosity and molecular dynamic viscosity
!    REAL (pr),                             INTENT (IN)   :: a0_in         ! nondimensionalized speed of sound
!
!    INTEGER   :: i,j
!
!    REAL (pr), DIMENSION (1:nlocal,dim)         :: G, W, L
!    REAL (pr), DIMENSION (1:nlocal)             :: E_c, F_c  !For Germano approach to calculate C_diss_dilat
!    REAL (pr), DIMENSION (1:nlocal)             :: E_s, F_s, E_star, F_star  !For Germano approach to calculate C_diss_sgs and C_diss_star
!    REAL (pr), DIMENSION (1:nlocal)             :: P_LHS, P_RHS  !For Chai (2010) modeling approximation for pressure dilatation term
!    REAL (pr), DIMENSION (1:nlocal)             :: C_f, C_diss_sgs, C_diss_star, C_diss_dilat, C_pi  !check shape optimization for singular dimensional arrrays
!
!    REAL (pr), DIMENSION (1:nlocal,6)           :: filt_in  !ERIC: possibly fewer dimensions needed to save memory
!    REAL (pr), DIMENSION (1:nlocal)             :: rho2, ksts, krts
!    REAL (pr), DIMENSION (1:nlocal)             :: uu_tilde, model_visc_loc   
!
!    REAL (pr), DIMENSION (1:nlocal,dim)         :: v_testfilt      ! (rho*u)_hat/rho_hat
!    REAL (pr), DIMENSION (dim*2,1:nlocal,dim)       :: du, d2u
!
!    REAL (pr)                                   :: tmp1, tmp2
!
!
!    !debug
!    IF( BTEST(debug_level,1) ) THEN
!       IF (par_rank.EQ.0) THEN
!          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
!          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_compressible_LDKM_residual_terms()" 
!       END IF
!       DO j=1,dim
!          tmp1 = MINVAL(u_in(:,j))
!          tmp2 = MAXVAL(u_in(:,j))
!          CALL parallel_global_sum (REALMINVAL=tmp1)
!          CALL parallel_global_sum (REALMAXVAL=tmp2)
!          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAX( u_in(:,j) )  = ", tmp1, tmp2
!       END DO
!       IF (par_rank.EQ.0) THEN
!          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_compressible_LDKM_residual_terms()"
!          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
!       END IF
!    ENDIF
!    
!    IF( dim /= 3 ) THEN
!       IF (par_rank.EQ.0) PRINT *, 'Error, Dynamic k-eqn Germano model is only defined for 3D simulations'
!       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
!       CALL parallel_finalize; STOP
!    END IF
!    
!    IF(sgsmodel_compressible /= sgsmodel_compressible_LDKM ) THEN !problem
!       IF (par_rank.EQ.0) PRINT *,'CALCULATING RESIDUAL TERMS: sgsmodel is incorrect for compressible LDKM'
!       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
!       CALL parallel_finalize; STOP
!    END IF
!    
!    IF (verb_level.GT.0 .AND. par_rank.EQ.0)  PRINT *,'In sgs_compressible_LDKM_residual_terms() '
!    
!    !verify inputs
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(nu_t)
!       tmp2 = maxval(nu_t)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'residual terms, verify inputs '
!          PRINT *, 'min/max( nu_t ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(mu_loc)
!       tmp2 = maxval(mu_loc)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( mu_loc ) = ', tmp1, tmp2
!          PRINT *, 'a0_in             = ', a0_in 
!       END IF
!    END IF
!
!    !ERIC: make sure that this is the same as calculated in sgs_compressible_model, possibly make ksts a global
!
!      !-------------------------------------- Calculate Ksts (via L_ij)-------------------------------------------------
!    !determine coefficient
!
!    !ERIC: check all sign conventions       
!
!    !Test filter to calculate L
!    filt_in(:,1) = u_in(:,1)  !rho 
!    filt_in(:,2) = u_in(:,2)  !rho*u
!    filt_in(:,3) = u_in(:,3)  !rho*v
!    filt_in(:,4) = u_in(:,4)  !rho*w
!
!    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
!    rho2(:)  = filt_in(:,1) !need this variable in many other calculations
!    DO j = 1,dim
!       v_testfilt(:,j) = filt_in(:,j+1)/filt_in(:,1)   !    (rho*u_j)_hat/(rho)_hat
!    END DO
!
!    !Ordering corresponds with Sij 
!    L(:,1) = -filt_in(:,2)*filt_in(:,2)/filt_in(:,1)  !(rho*u)(rho*u)/(rho)
!    L(:,2) = -filt_in(:,3)*filt_in(:,3)/filt_in(:,1)  !(rho*v)(rho*v)/(rho)
!    L(:,3) = -filt_in(:,4)*filt_in(:,4)/filt_in(:,1)  !(rho*w)(rho*w)/(rho)
!
!
!    filt_in(:,1) = u_in(:,2)*u_in(:,2)/u_in(:,1)  !rho*u*u 
!    filt_in(:,2) = u_in(:,3)*u_in(:,3)/u_in(:,1)  !rho*v*v 
!    filt_in(:,3) = u_in(:,4)*u_in(:,4)/u_in(:,1)  !rho*w*w 
!
!    CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)
!
!    DO j = 1,dim
!       L(:,j) = L(:,j) + filt_in(:,j)
!    END DO
!    !L_ij is determined 
!
!    !Ksts   
!    !Define Ksts based on the Leonard stress, ERIC: verify
!    krts = 0.5_pr*SUM( L(:,1:3), DIM=2 )/rho2
!    filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)  !ERIC: possibly move to first filtering operation to reduce filter calls
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    ksts = (0.5_pr*SUM( L(:,1:3), DIM=2 ) + filt_in(:,1))/rho2
!    
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(krts)
!       tmp2 = maxval(krts)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'min/max( krts ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(ksts)
!       tmp2 = maxval(ksts)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( ksts ) = ', tmp1, tmp2
!          PRINT *, ' clipping krts, ksts'
!       END IF
!    END IF
!    krts = MAX(krts, 0.0_pr)
!    ksts = MAX(ksts, 0.0_pr)
!    !-------------------------------- Calculate f_transport -------------------------------
!    
!    !Calculate W_j
!    filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)/u_in(:,1)   !ksgs -clipped for realizability
!    filt_in(:,2) = ksts                                     !ksts
!    CALL c_diff_fast(filt_in(:,1:2), du(1:2,:,:), d2u(1:2,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)  !dk/dx
!    f_transport(:,1:3) = du(1,:,1:3)  !use of variable to save memory
!
!    DO j = 1,3
!       filt_in(:,j) = u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_compressible_K)/u_in(:,1) ))*du(1,:,j)  !rho * sqrt(k_sgs) *d ksgs/dx
!    END DO
!
!    IF(deltaMij)  THEN  !include filter width in test filter (considering adaptive grid), Mirrored off of Guliano's code
!       DO j=1,3
!          filt_in(:,j) = delta(:)*filt_in(:,j)
!       END DO
!    END IF
!
!    CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)
!
!    IF(deltaMij)  THEN  !include filter width in test filter (considering adaptive grid), Mirrored off of Guliano's code
!       DO j=1,3
!          W(:,j) = rho2*Mcoeff*delta(:)*SQRT(MAX(0.0_pr,ksts))*du(2,:,j) - filt_in(:,j)
!       END DO
!    ELSE
!       DO j=1,3
!          W(:,j) = rho2*Mcoeff*SQRT(MAX(0.0_pr,ksts))*du(2,:,j) - filt_in(:,j)
!       END DO
!    END IF
!
!    !Calculate G_j
!    uu_tilde = 2.0_pr*MAX(u_in(:,n_var_compressible_K),0.0_pr)/u_in(:,1) 
!    DO j = 1,3
!       uu_tilde = uu_tilde + (u_in(:,j)/u_in(:,1))**2.0_pr
!    END DO
!
!    !calculate necessary derivatives
!    DO j=1,dim
!       filt_in(:,j) = u_in(:,j+1)/u_in(:,1)   ! u_k: grid filter
!    END DO
!    DO j=1,dim
!       filt_in(:,dim+j) = v_testfilt(:,j)     ! (rho*u_k)_hat/rho_hat: test filter
!    END DO
!    !make sure du is not re-used until pressure dilatation
!    CALL c_diff_fast(filt_in(:,1:2*dim), du(1:2*dim,:,:), d2u(1:2*dim,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2*dim, 1, 2*dim)  !du_k/dx
!
!    filt_in(:,5) = du(1,:,1) 
!    filt_in(:,6) = du(4,:,1) 
!    DO j = 2,3
!       filt_in(:,5) = filt_in(:,5) + du(j,:,j)    !grid level
!       filt_in(:,6) = filt_in(:,6) + du(j+3,:,j)  !test filter level
!    END DO
!    
!    filt_in(:,1) = u_in(:,1)*uu_tilde
!    DO j = 1,3
!       filt_in(:,j+1) = u_in(:,j+1)/u_in(:,1)*filt_in(:,5)    !u_j * du_k/dx_k
!    END DO
!
!    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
!
!    !mu for calculating model coefficients
!    model_visc_loc(:) = mu_loc(:,1) + u_in(:,1)*nu_t(:,1)  !total viscosity, using grid-level density (1/Re is included in mu_loc)
!
!    !ERIC:should total viscosity be used in f_transport (Menon doesn't use these residual terms)
!    DO j = 1,3
!       G(:,j) = 0.5_pr*(filt_in(:,1)*v_testfilt(:,j) - u_in(:,j+1)*uu_tilde ) &
!            + model_visc_loc/3.0_pr*( filt_in(:,j+1) - v_testfilt(:,j)*filt_in(:,6) )
!    END DO
!
!    !Calculate model coefficient (C_f*delta if .NOT. deltaMij)
!
!    filt_in(:,1) = SUM(W(:,1:3)*G(:,1:3),DIM=2)
!    filt_in(:,2) = SUM(W(:,1:3)*W(:,1:3),DIM=2)
!    WHERE (filt_in(:,2) .EQ. 0.0_pr) 
!       C_f = 0.0_pr
!    ELSEWHERE
!       C_f = filt_in(:,1)/filt_in(:,2) 
!    END WHERE
!    IF (filt_C) THEN
!       CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
!       WHERE (filt_in(:,2) .EQ. 0.0_pr) 
!          C_f = 0.0_pr
!       ELSEWHERE
!          C_f = filt_in(:,1)/filt_in(:,2) 
!       END WHERE
!    END IF
!
!    !Limiting
!    IF (limit_C) THEN
!       C_f(:) = MAX(C_f,-C_f_in)
!       C_f(:) = MIN(C_f, C_f_in)
!       IF(par_rank ==0) PRINT *, ''
!       IF(par_rank == 0) PRINT *, 'Enforcing upper limit on C_f' 
!    END IF
!
!
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(C_f)
!       tmp2 = maxval(C_f)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'C_f '
!          PRINT *, 'min/max( C_f ) = ', tmp1, tmp2
!       END IF
!    END IF
!
!    DO j = 1,3
!       f_transport(:,j) = C_f * u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_compressible_K)/u_in(:,1))) * f_transport(:,j) !C_f *rho*delta*sqrt(k_sgs)*dk/dx_j
!    END DO
!
!    IF(deltaMij) THEN
!       DO j = 1,3
!          f_transport(:,j) = f_transport(:,j)*delta
!       END DO
!    END IF
!    !ERIC: any verb level or ouput checks for f_transport?
!    !--------------------------------- END f_transport ------------------------------------
!
!    !-------------------------------- Calculate diss_sgs ----------------------------------
!!    !(Menon 1996, Chai 2010 )
!!    filt_in(:,1) = 0.0_pr 
!!    DO i = 1,3
!!       DO j = 1,3
!!          filt_in(:,1) = filt_in(:,1) + model_visc_loc*du(i,:,j) * du(i,:,j)   !du_j/dx_k *du_j/dx_k , grid filtered
!!       END DO
!!    END DO
!!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!!    DO i = 1,3
!!       DO j=1,3
!!          filt_in(:,1) = filt_in(:,1) - model_visc_loc*du(i+dim,:,j)*du(i+dim,:,j)
!!       END DO
!!    END DO
!!    
!!    !Model Coefficient:
!!    !use total viscosity per Menon 2010
!!    !deltaMij not applicable to Menon's method
!!    !C_diss_sgs = model_visc_loc*filt_in(:,1) *Mcoeff*delta/rho2/(krts**1.5_pr) 
!!    !C_diss_sgs = model_visc_loc*filt_in(:,1) *Mcoeff*delta/rho2/(MAX(krts,0.0_pr)**1.5_pr) !ERIC: to avoid NaN 
!!    !C_diss_sgs = filt_in(:,1) *Mcoeff*delta/rho2/(MAX(krts,0.0_pr)**1.5_pr) !ERIC: to avoid NaN 
!!    C_diss_sgs = filt_in(:,1) *Mcoeff*delta/rho2/(MAX(krts,0.0_pr)**1.5_pr) !ERIC: to avoid NaN 
!!
!!    IF (verb_level.GT.0) THEN
!!       tmp1 = minval(C_diss_sgs)
!!       tmp2 = maxval(C_diss_sgs)
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, ''
!!          PRINT *, 'C_diss_sgs '
!!          PRINT *, 'min/max( C_diss_sgs ) = ', tmp1, tmp2
!!       END IF
!!    END IF
!!
!!
!!    IF (verb_level.GT.0) THEN
!!       tmp1 = minval(krts)
!!       tmp2 = maxval(krts)
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, ''
!!          PRINT *, 'min/max( krts ) = ', tmp1, tmp2
!!       END IF
!!       tmp1 = minval(ksts)
!!       tmp2 = maxval(ksts)
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, 'min/max( ksts ) = ', tmp1, tmp2
!!       END IF
!!       tmp1 = minval(u_in(:,n_var_compressible_K)/u_in(:,1))
!!       tmp2 = maxval(u_in(:,n_var_compressible_K)/u_in(:,1))
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, 'min/max( ksgs ) = ', tmp1, tmp2
!!       END IF
!!       tmp1 = minval(u_in(:,n_var_compressible_K)/u_in(:,1)/krts)
!!       tmp2 = maxval(u_in(:,n_var_compressible_K)/u_in(:,1)/krts)
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, 'min/max( ksgs/krts ) = ', tmp1, tmp2
!!       END IF
!!       tmp1 = minval(u_in(:,n_var_compressible_K)/u_in(:,1)/ksts)
!!       tmp2 = maxval(u_in(:,n_var_compressible_K)/u_in(:,1)/ksts)
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, 'min/max( ksgs/ksts ) = ', tmp1, tmp2
!!       END IF
!!    END IF
!!
!!
!!    !Calculate diss_sgs
!!    diss_sgs(:) = C_diss_sgs(:) * MAX(u_in(:,n_var_compressible_K),0.0_pr)**1.5_pr/u_in(:,1)**0.5_pr/delta(:)
!!    !PRINT *, 'test delta allocation within computation environment: diss_sgs, C_diss_sgs, delta', SIZE(diss_sgs), SIZE(C_diss_sgs), SIZE(delta)
!    
!    !Germano method
!    filt_in(:,1) = 0.0_pr  !ERIC: combine filter calls with calculation of diss_sgs
!    DO i = 1,3
!        DO j = 1,3
!            filt_in(:,1) = filt_in(:,1) + du(i,:,j) * du(i,:,j)   !assuming that here as well, mu is independent of filtering
!        END DO  
!    END DO
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    DO i = 1,3
!       DO j = 1,3
!          filt_in(:,1) = filt_in(:,1) - du(i+dim,:,j)*du(i+dim,:,j)
!       END DO
!    END DO
!    E_s = model_visc_loc*filt_in(:,1)
!
!    IF (par_rank ==0) PRINT *, 'clipping eps_rts'
!    E_s = MAX(E_s, 0.0_pr)
!
!    filt_in(:,1) = u_in(:,1) * MAX(u_in(:,n_var_compressible_K)/u_in(:,1),0.0_pr)**1.5_pr  !rho * ksgs^1.5
!    IF(deltaMij) filt_in(:,1) = filt_in(:,1)/delta
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    F_s          = rho2      * MAX(ksts,0.0_pr)**1.5_pr/Mcoeff
!    IF(deltaMij) F_s = F_s/delta
!    F_s = F_s - filt_in(:,1)  
!    
!    !Model Coefficient:
!    WHERE (F_s .EQ. 0.0_pr)  !Clipping to avoid NaN
!       C_diss_sgs = 0.0_pr
!    ELSEWHERE
!       C_diss_sgs = E_s/F_s  !closed equation, since E_s and F_s are scalars
!    END WHERE
!    IF (filt_C) THEN
!       CALL mdl_filt_by_type(E_s,1,TESTfilter)
!       CALL mdl_filt_by_type(F_s,1,TESTfilter)
!       WHERE (F_s .EQ. 0.0_pr)  !Clipping to avoid NaN
!          C_diss_sgs = 0.0_pr
!       ELSEWHERE
!          C_diss_sgs = E_s/F_s  !closed equation, since E_s and F_s are scalars
!       END WHERE
!    END IF
!
!    !Limiting
!    IF (limit_C) THEN
!       C_diss_sgs(:) = MAX(C_diss_sgs,-C_diss_sgs_in)
!       C_diss_sgs(:) = MIN(C_diss_sgs, C_diss_sgs_in)
!       IF(par_rank == 0) PRINT *, ''
!       IF(par_rank == 0) PRINT *, 'Enforcing upper limit on C_diss_sgs'
!    END IF
!
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(E_s)
!       tmp2 = maxval(E_s)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'C_diss_sgs: GERMANO '
!          PRINT *, 'min/max( eps_rts ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(F_s)
!       tmp2 = maxval(F_s)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_diss_sgs - DENOMINATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(C_diss_sgs)
!       tmp2 = maxval(C_diss_sgs)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_diss_sgs) = ', tmp1, tmp2
!       END IF
!    END IF
!
!    !Calculate diss_sgs
!    diss_sgs(:) = C_diss_sgs(:) * u_in(:,1) * MAX(u(:,n_var_compressible_K)/u_in(:,1),0.0_pr)**1.5_pr  !C_diss  * rho * k^2.5/delta
!    IF(deltaMij) diss_sgs(:) = diss_sgs(:)/delta(:)
!    !--------------------------------- END diss_sgs ---------------------------------------
!
!    !-------------------------------- Calculate diss_star ---------------------------------
!!    !(Menon 1996, Chai 2010 )
!!    filt_in(:,1) = 0.0_pr  !ERIC: combine filter calls with calculation of diss_sgs
!!    DO i = 1,3
!!       DO j = 1,3
!!          filt_in(:,1) = filt_in(:,1) + du(i,:,j) * du(j,:,i)    
!!       END DO
!!    END DO
!!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!!    DO i = 1,3
!!       DO j=1,3
!!          filt_in(:,1) = filt_in(:,1) - du(i+dim,:,j)*du(j+dim,:,i)
!!       END DO
!!    END DO
!!    
!!    !Model Coefficient:
!!    !use total viscosity per Menon 2010
!!    !deltaMij not applicable to Menon's method
!!    C_diss_star = model_visc_loc*filt_in(:,1) *Mcoeff*delta/rho2/(MAX(krts,0.0_pr)**1.5_pr) 
!!
!!    IF (verb_level.GT.0) THEN
!!       tmp1 = minval(C_diss_star)
!!       tmp2 = maxval(C_diss_star)
!!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!!       IF (par_rank.EQ.0) THEN
!!          PRINT *, ''
!!          PRINT *, 'C_diss_star '
!!          PRINT *, 'min/max( C_diss_star ) = ', tmp1, tmp2
!!       END IF
!!    END IF
!!
!!    !Calculate diss_star
!!    diss_star(:) = C_diss_star(:) * MAX(u_in(:,n_var_compressible_K),0.0_pr)**1.5_pr/u_in(:,1)**0.5_pr/delta(:)
!    
!    !Germano method
!    filt_in(:,1) = 0.0_pr  !ERIC: combine filter calls with calculation of diss_sgs
!    DO i = 1,3
!        DO j = 1,3
!            filt_in(:,1) = filt_in(:,1) + du(i,:,j) * du(j,:,i)   !assuming that here as well, mu is independent of filtering
!        END DO  
!    END DO
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    DO i = 1,3
!       DO j = 1,3
!          filt_in(:,1) = filt_in(:,1) - du(i+dim,:,j)*du(j+dim,:,i)
!       END DO
!    END DO
!    E_star = model_visc_loc*filt_in(:,1)
!    IF (par_rank ==0) PRINT *, ''
!    IF (par_rank ==0) PRINT *, 'clipping eps_star numerator'
!    E_star = MAX(E_star, 0.0_pr)
!
!    filt_in(:,1) = u_in(:,1) * MAX(u_in(:,n_var_compressible_K)/u_in(:,1),0.0_pr)**1.5_pr  !rho * ksgs^1.5
!    IF(deltaMij) filt_in(:,1) = filt_in(:,1)/delta
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    F_star       = rho2      * MAX(ksts,0.0_pr)**1.5_pr/Mcoeff
!    IF(deltaMij) F_star = F_star/delta
!    F_star = F_star - filt_in(:,1)  
!
!    !Model Coefficient:
!    WHERE (F_star .EQ. 0.0_pr)  !Clipping to avoid NaN
!       C_diss_star = 0.0_pr
!    ELSEWHERE
!       C_diss_star = E_star/F_star  !closed equation, since E_star and F_star are scalars
!    END WHERE
!    IF (filt_C) THEN
!       CALL mdl_filt_by_type(E_star(:),1,TESTfilter)
!       CALL mdl_filt_by_type(F_star(:),1,TESTfilter)
!       WHERE (F_star .EQ. 0.0_pr)  !Clipping to avoid NaN
!          C_diss_star = 0.0_pr
!       ELSEWHERE
!          C_diss_star = E_star/F_star  !closed equation, since E_star and F_star are scalars
!       END WHERE
!    END IF
!
!    !Limiting
!    IF (limit_C) THEN
!       C_diss_star(:) = MAX(C_diss_star,-C_diss_star_in)
!       C_diss_star(:) = MIN(C_diss_star, C_diss_star_in)
!       IF( par_rank == 0) PRINT *, ''
!       IF( par_rank == 0) PRINT *, 'Enforcing upper limit on C_diss_star'
!    END IF
!
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(E_star)
!       tmp2 = maxval(E_star)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'C_diss_star: GERMANO '
!          PRINT *, 'min/max( C_diss_star - NUMERATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(F_star)
!       tmp2 = maxval(F_star)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_diss_star - DENOMINATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(C_diss_star)
!       tmp2 = maxval(C_diss_star)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_diss_star) = ', tmp1, tmp2
!       END IF
!    END IF
!
!    !Calculate diss_sgs
!    diss_star(:) = C_diss_star(:) * u_in(:,1) * MAX(u(:,n_var_compressible_K)/u_in(:,1),0.0_pr)**1.5_pr  !C_diss  * rho * k^2.5/delta
!    IF(deltaMij) diss_star(:) = diss_star(:)/delta(:)
!    !---------------------------------- END diss_star -------------------------------------
!
!    !-------------------------------- Calculate diss_dilat --------------------------------
!    !Germano method
!    filt_in(:,1) = 0.0_pr  !ERIC: combine filter calls with calculation of diss_sgs
!    DO i = 1,3
!       filt_in(:,1) = filt_in(:,1) + du(i,:,i) **2.0_pr  
!    END DO
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    DO i = 1,3
!       filt_in(:,1) = filt_in(:,1) - du(i+dim,:,i)**2.0_pr
!    END DO
!    E_c = model_visc_loc/3.0_pr*filt_in(:,1)
!
!    filt_in(:,1) = MAX(u_in(:,n_var_compressible_K),0.0_pr)**2.5_pr/u_in(:,1)**1.5_pr
!    IF(deltaMij) filt_in(:,1) = filt_in(:,1)/delta
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    F_c = rho2*MAX(ksts,0.0_pr)**2.5_pr/Mcoeff
!    IF(deltaMij) F_c = F_c/delta
!    F_c = 2.0_pr/a0_in**2.0_pr*(F_c - filt_in(:,1))   
!
!    !Model Coefficient:
!    WHERE (F_c .EQ. 0.0_pr)  !Clipping to avoid NaN
!       C_diss_dilat = 0.0_pr
!    ELSEWHERE
!       C_diss_dilat = E_c/F_c  !closed equation, since E_c and F_c are scalars
!    END WHERE
!    IF (filt_C) THEN
!       CALL mdl_filt_by_type(E_c(:),1,TESTfilter)
!       CALL mdl_filt_by_type(F_c(:),1,TESTfilter)
!       WHERE (F_c .EQ. 0.0_pr)  !Clipping to avoid NaN
!          C_diss_dilat = 0.0_pr
!       ELSEWHERE
!          C_diss_dilat = E_c/F_c  !closed equation, since E_c and F_c are scalars
!       END WHERE
!    END IF
!
!    !Limiting
!    IF (limit_C) THEN
!       C_diss_dilat(:) = MAX(C_diss_dilat,-C_diss_dilat_in)
!       C_diss_dilat(:) = MIN(C_diss_dilat, C_diss_dilat_in)
!       IF( par_rank == 0) PRINT *, ''
!       IF(par_rank == 0) PRINT *, 'Enforcing upper limit on C_diss_dilat'
!    END IF
!
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(E_c)
!       tmp2 = maxval(E_c)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'C_diss_dilat '
!          PRINT *, 'min/max( C_diss_dilat - NUMERATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(F_c)
!       tmp2 = maxval(F_c)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_diss_dilat - DENOMINATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(C_diss_dilat)
!       tmp2 = maxval(C_diss_dilat)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_diss_dilat) = ', tmp1, tmp2
!       END IF
!    END IF
!
!    !Calculate diss_dilat
!    diss_dilat(:) = C_diss_dilat(:) * 2.0_pr/a0_in**2.0_pr*MAX(u(:,n_var_compressible_K),0.0_pr)**2.5_pr/u_in(:,1)**1.5_pr  !C_diss * 2/a^2.0_pr * rho * k^2.5/delta
!    IF(deltaMij) diss_dilat(:) = diss_dilat(:)/delta(:)
!    !---------------------------------- END diss_dilat ------------------------------------
!
!    !-------------------------------- Calculate p_dilatation ------------------------------
!    !Germano identity used with series expansion
!    !NOTE: this approach assumes an isotropic, uniform filter at the grid level (Bedford and Yao, 1993)
!    
!    !ERIC: sanity check on pressure
!    IF (verb_level.GT.0 ) THEN
!       tmp1 = SUM(dA*u(:,n_integrated+1))
!       tmp2 = SUM(dA)
!       CALL parallel_global_sum(REAL=tmp1)
!       CALL parallel_global_sum(REAL=tmp2)
!       IF (par_rank .EQ. 0)  PRINT *, ''
!       IF (par_rank .EQ. 0)  PRINT *, 'SANITY CHECK: nondimensional, volume-averaged pressure:', tmp1/tmp2
!    END IF
!
!    filt_in(:,1) = u(:,n_integrated+1) ! p 
!    filt_in(:,2) = 0.0_pr
!    DO j=1,3
!       filt_in(:,2) = filt_in(:,2) + u(:,n_integrated+1) * du(j,:,j)  !p*du_j/dx_j
!    END DO
!    CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
!    !CALL mdl_filt_by_type(filt_in(:,1:2),2,2) !ERIC: (2 is 2eps) to use same filtering across both levels, since it is the integral of the kernal we are seeking
!    P_LHS = filt_in(:,2)
!    DO j = 1,3
!       P_LHS = P_LHS - filt_in(:,1)*du(j+dim,:,j)     !(p*du_j/dx_j)_hat - p_hat*     d (u_k)_hat/dx_k
!    END DO
!
!    !RHS: series expansion
!    filt_in(:,2) = 0.0_pr
!    filt_in(:,4) = 0.0_pr
!    DO j = 1,3
!       filt_in(:,2) = filt_in(:,2) + du(j+dim,:,j)  !d (u_k)_hat/dx_k
!       filt_in(:,4) = filt_in(:,4) + du(j,:,j)      !du_j/dx_j
!    END DO
!    filt_in(:,3) = u(:,n_integrated+1)  
!    
!    !order of variables
!    ! 1 = p_hat
!    ! 2 = d (u_k)_hat/dx_k
!    ! 3 = p
!    ! 4 = du_k/dx_k
!    CALL c_diff_fast(filt_in(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nlocal, HIGH_ORDER, 10, 4, 1, 4)  
!    
!    filt_in(:,1) = 0.0_pr
!    filt_in(:,2) = 0.0_pr      !not filtered, used to minimize loops
!    DO j = 1,3
!       filt_in(:,1) = filt_in(:,1) + du(3,:,j)*du(4,:,j)   !dp/dx_j * d/dx_j( du_k/dx_k )
!       filt_in(:,2) = filt_in(:,2) + Mcoeff**2.0_pr*du(1,:,j)*du(2,:,j)   !dp/dx_j * d/dx_j( du_k/dx_k )  !ERIC: Mcoeff ^2?
!    END DO
!    IF(deltaMij) THEN
!       filt_in(:,1) = filt_in(:,1)*delta**2.0_pr
!       filt_in(:,2) = filt_in(:,2)*delta**2.0_pr
!    END IF
!    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!    !CALL mdl_filt_by_type(filt_in(:,1:2),2,2) !ERIC:(2 is 2eps) to use same filtering across both levels, since it is the integral of the kernal we are seeking
!
!    !Calculate C_pi
!    !Extra steps used to aid debugging
!    P_RHS = filt_in(:,2) - filt_in(:,1)
!    WHERE (P_RHS .EQ. 0.0_pr)  !Clipping to avoid NaN
!       C_pi = 0.0_pr
!    ELSEWHERE
!       C_pi = P_LHS/P_RHS
!    END WHERE
!    IF (filt_C) THEN
!       CALL mdl_filt_by_type(P_LHS(:),1,TESTfilter)
!       CALL mdl_filt_by_type(P_RHS(:),1,TESTfilter)
!       WHERE (P_RHS .EQ. 0.0_pr)  !Clipping to avoid NaN
!          C_pi = 0.0_pr
!       ELSEWHERE
!          C_pi = P_LHS/P_RHS
!       END WHERE
!    END IF
!
!    !Limiting
!    IF (limit_C) THEN
!       C_pi(:) = MAX(C_pi,-C_pi_in)
!       C_pi(:) = MIN(C_pi, C_pi_in)
!       IF( par_rank == 0) PRINT *, ''
!       IF( par_rank == 0) PRINT *, 'Enforcing upper limit on abs(C_pi)'
!       C_pi(:) = MAX(C_pi,0.0_pr)
!       IF( par_rank == 0) PRINT *, 'Enforcing positivity on C_pi'
!    END IF
!
!    IF (prescribe_C_pi) THEN
!       C_pi(:) = C_pi_in
!       IF(verb_level .GT.0 .AND. par_rank == 0) PRINT *, 'C_pi set manually to',C_pi_in
!    END IF
!
!    IF (verb_level.GT.0) THEN
!       tmp1 = minval(P_LHS)
!       tmp2 = maxval(P_LHS)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'C_pi '
!          PRINT *, 'min/max( C_pi - NUMERATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(P_RHS)
!       tmp2 = maxval(P_RHS)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_pi - DENOMINATOR ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(C_pi)
!       tmp2 = maxval(C_pi)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( C_pi ) = ', tmp1, tmp2
!       END IF
!       
!       tmp1 = MINVAL(ABS(P_RHS))
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       IF(tmp1 == MINVAL(ABS(P_RHS))) THEN
!           PRINT *, 'C_pi at min(abs(DENOMINATOR))', (C_pi( MINLOC(ABS(P_RHS))  ))
!       END IF 
!
!    END IF
!
!    !Calculate p_dilatation
!    p_dilatation(:) = 0.0_pr
!    DO j = 1,3
!       p_dilatation(:) = C_pi(:) * du(3,:,j)*du(4,:,j)
!    END DO
!    IF(deltaMij) p_dilatation(:) = p_dilatation(:) * delta(:)**2.0_pr
!
!    IF (verb_level.GT.0) THEN
!       IF(par_rank .EQ.0) PRINT *, 'Finishing LDKM_residual_terms'
!    END IF
!
!    !--------------------------------- END p_dilatation -----------------------------------
!
!    !IF (verb_level.GT.0) THEN
!    IF (.TRUE.) THEN
!       tmp1 = minval(f_transport)
!       tmp2 = maxval(f_transport)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, ''
!          PRINT *, 'min/max( f_transport ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(diss_sgs)
!       tmp2 = maxval(diss_sgs)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( diss_sgs ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(diss_star)
!       tmp2 = maxval(diss_star)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( diss_star ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(diss_dilat)
!       tmp2 = maxval(diss_dilat)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( diss_dilat ) = ', tmp1, tmp2
!       END IF
!       tmp1 = minval(p_dilatation)
!       tmp2 = maxval(p_dilatation)
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) THEN
!          PRINT *, 'min/max( p_dilatation ) = ', tmp1, tmp2
!       END IF
!    END IF
!
!  END SUBROUTINE sgs_compressible_LDKM_residual_terms



  !========================================================================================
  !=                                    END of LDKM                                      =
  !========================================================================================



END MODULE SGS_compressible
!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$

MODULE user_case_vars
  USE precision
 ! REAL (pr) :: Re, Rebnd, Pra, Sc, Fr, Ma, At
  INTEGER :: Nspec, Nspecm
  INTEGER :: nden, neng, nprs,ndrho!, ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,ncvtU
  INTEGER, ALLOCATABLE :: nvel(:)!, nspc(:), nvon(:), nson(:) 
  LOGICAL :: no_slip ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL :: conv_drho ! input file parameter, extrapolate drho
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  

  !REAL (pr) :: upwind_norm
  REAL (pr) :: Ma
 ! INTEGER :: nden, neng, nprs, ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,ncvtU
 ! INTEGER, ALLOCATABLE :: nvel(:), nspc(:), nvon(:), nson(:), nUn(:)
 ! REAL (pr) :: rhoL, pL, EL, rhoR, pRR, ER
 ! REAL (pr), DIMENSION(:), ALLOCATABLE :: uL, uR
  ! Spheres
  

END MODULE user_case_vars


MODULE Brinkman

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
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
  USE field
  USE input_file_reader
  USE additional_nodes
  USE penalization
  USE user_case_vars
  USE hyperbolic_solver
  USE VT
  USE SGS_compressible


  LOGICAL :: brinkman_penal, vp  !penalization type flags
  REAL (pr) :: cbvp_A, cbvp_B
  REAL (pr) :: brinkman_temp

  REAL (pr) :: xw, wa ! Wedge
  REAL (pr) :: xsp, ysp, rsp ! Sphere
  ! Spheres
  REAL (pr), DIMENSION(:), ALLOCATABLE :: xsps, ysps, rsps
  INTEGER :: Nsp

  REAL (pr) :: visc_factor_d,visc_factor_n  !parameters for viscous zone around penalized obstacle
  INTEGER :: delta_pts, IB_pts

  LOGICAL :: meth_vect_diff

  REAL (pr) :: xwall
  REAL (pr) :: deltadel_loc
  LOGICAL :: smooth_dist
  LOGICAL :: doCURV
  REAL (pr) :: doNORM

  REAL (pr) :: eta_b, eta_c
  REAL (pr) :: porosity

CONTAINS

  SUBROUTINE user_dist (nlocal, t_local, DISTANCE, NORMAL, U_TARGET)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(nlocal), OPTIONAL, INTENT(INOUT) :: DISTANCE
    REAL (pr), DIMENSION(nlocal, dim), OPTIONAL, INTENT(INOUT) :: NORMAL,U_TARGET
    REAL (pr), DIMENSION(nlocal) :: DST
    REAL (pr), DIMENSION(nlocal,dim) :: xp
    INTEGER :: idim, isp
    REAL (pr), DIMENSION(dim) :: Xs
    REAL (pr), DIMENSION(nlocal) :: DSTS
    REAL (pr) :: pi

    !PRINT *, "Distance:", t_local

          pi = 2.0_pr*ASIN(1.0_pr)

    IF(PRESENT(DISTANCE) .OR. .NOT.use_dist ) THEN
       !PRINT *, 'Distance function is calculated'
       !Find distance function
       !1D obstacle 
       IF (dim ==1 .AND. .NOT.(stationary_obstacle)) THEN
          !DST = 0.075_pr-ABS(    x(:,1) - 0.075_pr)  !closed obstacle centered at x = 0.075
!          DST = x(:,1) - (- 0.001_pr*t_local)! - (-0.01_pr*SIN(5.0_pr*t_local+PI/2.0_pr)   )                           ! interface at origin
          
          DST = x(:,1) - (0.25_pr - 0.5_pr*t_local)
          !DST = x(:,1) - (-0.4_pr*COS(2.0_pr*pi*0.04255_pr*t_local)   )                           ! interface at origin
       ELSE IF (dim==1 .AND. stationary_obstacle) THEN
          DST = x(:,1)
       ELSE   !multidimensional obstacle
          ! WEDGE ONLY:
          !pi = 2.0_pr*ASIN(1.0_pr)
          !xp= 0.0_pr
          !Xs(1) = 1.5_pr
          !Xs(2) = (1.5-xw)*TAN(wa*pi/180.0_pr)
          !xp(:,1) = (x(:,1)-Xs(1))*COS(wa*pi/180.0_pr) + (x(:,2)-Xs(2))*SIN(wa*pi/180.0_pr) 
          !xp(:,2) = (x(:,1)-Xs(1))*SIN(wa*pi/180.0_pr) - (x(:,2)-Xs(2))*COS(wa*pi/180.0_pr)
          !DST(:) = xp(:,2)
          ! Cylinder only
          !DST(:) = rsp - SQRT((x(:, 1) - xsp)**2 + (x(:, 2) - ysp)**2)
          ! Wall only
          !DST(:) = x(:, 1) - xwall
          ! Many spheres
          DST(:) = -1.0D+10
          DO isp = 1, Nsp
             IF(.NOT.(stationary_obstacle)) THEN
                !DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2.0_pr + (x(:, 2) - (ysps(isp) + 0.4_pr*COS(2.0_pr*pi*0.04255_pr*t_local)  ))**2.0_pr)
                DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2.0_pr + (x(:, 2) - ysps(isp))**2.0_pr)
               ! IF(t_local<0.5_pr/0.04255_pr)DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2.0_pr + (x(:, 2) - (ysps(isp) + 0.01_pr*COS(2.0_pr*pi*0.04255_pr*t_local)  ))**2.0_pr)
             ELSE
                DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2.0_pr + (x(:, 2) - ysps(isp))**2.0_pr)
             END IF
             DST = MAX(DST, DSTS)
          END DO
       END IF


!!$       WHERE(xp(:,1) <= 0.0_pr) 
!!$          DST(:) = ABS(xp(:,2))
!!$       ELSEWHERE
!!$          DST(:) = SQRT(SUM(xp(:,1:dim)**2,DIM=2))
!!$       END WHERE
!!$       xp(:,1) = x(:,1)-Xs(1)
!!$       xp(:,2) = x(:,2)-Xs(2)
!!$       WHERE(xp(:,1) >= 0.0_pr) 
!!$          DST(:) = MIN(DST(:),ABS(xp(:,2)))
!!$       ELSEWHERE
!!$          DST(:) = MIN(DST(:),SQRT(SUM(xp(:,1:dim)**2,DIM=2)))
!!$       END WHERE
!!$
!!$       WHERE ( ((x(:, 2) - (x(:, 1) - xw)*TAN(wa*pi/180.0_pr) <= 0.0_pr) .AND. (x(:, 1) <= 1.5_pr)) .OR. &
!!$            ((x(:, 1) > 1.5_pr) .AND. (x(:, 2) <= (1.5_pr - xw)*TAN(wa*pi/180.0_pr))) ) 
!!$          DST(:) = DST(:)
!!$       ELSEWHERE
!!$          DST(:) = -DST(:)
!!$       END WHERE

       IF(smooth_dist) THEN
         CALL diffsmooth (DST,nlocal,1,HIGH_ORDER,11,0,0.5_pr,-MINVAL(h(1,1:dim))/2.0_pr**(REAL(j_mx,pr)-1.0_pr),deltadel_loc,-2,j_lev,3,.FALSE.)
       END IF

       IF (use_dist) dist = DST
    ELSE
       DST = dist
    END IF

    IF(PRESENT(DISTANCE)) DISTANCE = DST

    !Definition of NORMAL in the obstacle

    IF(PRESENT(NORMAL)) THEN
       CALL c_diff_fast(DST, NORMAL(:, :), xp(:, :), j_lev, nlocal, HIGH_ORDER, 10, 1, 1, 1)
    
       xp(:,1) = SQRT(SUM(NORMAL(:,1:dim)**2.0_pr,DIM=2))
       DO idim = 1, dim
          NORMAL(:,idim) = NORMAL(:,idim)/(xp(:,1) + 1.0D-10)
       END DO

       !1D obstacle at origin
       IF (dim ==1) THEN
          NORMAL(:,:) = 0.0_pr
          !WHERE (x(:,1) .LE. 0.075_pr)
          !   NORMAL(:,1) = 1.0_pr
          !ELSEWHERE
          !   NORMAL(:,1) = -1.0_pr
          !END WHERE
          NORMAL(:,1) = 1.0_pr
       END IF
          
    END IF

    IF(PRESENT(U_TARGET)) THEN
       U_TARGET=0.0_pr
       !U_TARGET=-0.001_pr
       !U_TARGET= -0.05_pr*COS(5.0_pr*t_local +PI/2.0_pr)
       IF(dim==1 .AND. .NOT.(stationary_obstacle)) THEN
          !U_TARGET= -0.05_pr*COS(5.0_pr*t_local +PI/2.0_pr)
          U_TARGET=-0.5_pr
           !  PRINT *, 'u_target moving', MINVAL(U_TARGET), MAXVAL(U_TARGET)

       END IF
       IF(dim >1 .AND. .NOT.(stationary_obstacle)) THEN
          !U_TARGET(:,2) = -0.4_pr*2.0_pr*PI*0.04255_pr*SIN(2.0_pr*PI*0.04255_pr*t_local) !oscillation in the y-direction 
          U_TARGET(:,2) = -0.0_pr 
          !IF(t_local< 0.5_pr/0.04255_pr) U_TARGET(:,2) = -0.01_pr*2.0_pr*PI*0.04255_pr*SIN(2.0_pr*PI*0.04255_pr*t_local) !oscillation in the y-direction 
          U_TARGET(:,1) = 0.0_pr
       END IF
    END IF
            !  PRINT *, 'u_target moving', MINVAL(U_TARGET), MAXVAL(U_TARGET)


  END SUBROUTINE user_dist



  SUBROUTINE Brinkman_rhs (user_rhs, u_integrated, homog, meth, cv_loc)
    USE user_case_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    INTEGER, INTENT(IN) :: meth
    LOGICAL, INTENT(IN) :: homog
    REAL (pr), DIMENSION (Nspec), INTENT(IN) :: cv_loc

    INTEGER :: ie, shift,i,j, idim
    REAL (pr), DIMENSION (ng,dim)     :: dp
    REAL (pr), DIMENSION (ng,dim)     :: Unorm, Utan, norm
    REAL (pr), DIMENSION (ng,dim)     :: u_0     !for non-stationary obstacle
    REAL (pr), DIMENSION (ng,dim)     :: brink_var     !for non-stationary obstacle
    REAL (pr), DIMENSION (dim,ng,dim) :: d2u_brink
    REAL (pr) :: cbvp_t

   
    REAL (pr), DIMENSION (ng,ne+dim) :: u_diff
    REAL (pr) :: nu_n    !artificial/physical viscosity with continuous fluxes
    REAL (pr), DIMENSION (ne+dim,ng,dim) :: du_diff, du_diffFD, du_diffBD, d2u_diff
    REAL (pr), DIMENSION (ne+dim,ng) :: dudn
    INTEGER :: n_deriv
    REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
    REAL (pr) :: slope, offset
    REAL (pr) :: delta_Jmx
    INTEGER :: meth_central, meth_backward, meth_forward  
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(ng) :: curv                 ! curvature
    REAL (pr), DIMENSION (ng) :: p                   ! pressure, for curvature adjustment if applicable
    REAL (pr), DIMENSION (dim, ng, dim) :: dn, d2n   ! derivative of normal

    REAL (pr), DIMENSION(ng, dim) :: vel_tan, vel_norm, vel_void
    REAL (pr), DIMENSION (ng)     :: A, C, F
    REAL (pr), DIMENSION(ng, dim) :: B

    REAL (pr), DIMENSION(ng, dim) :: v_back, v_for, vTemp


    REAL (pr), DIMENSION(2*ng,ne+2*dim) ::uh_vector
    REAL (pr), DIMENSION(ne+2*dim,2*ng,dim) ::du_vector, d2u_vector
    INTEGER, DIMENSION(2) :: meth_vector

    !PRINT *, "rhs, t:", t
    IF(t.LE.1.0_pr) THEN
       cbvp_t = cbvp_B*t/1.0_pr
    ELSE
       cbvp_t = cbvp_B
    END IF
    IF(brinkman_penal) THEN   !ERIC: not set up for moving obstacle 
       user_rhs((nden-1)*ng+1:nden*ng) = user_rhs((nden-1)*ng+1:nden*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       DO i = 1,dim  !penalize momentum for both brinkman/vp
          user_rhs((nvel(i)-1)*ng+1:nvel(i)*ng) = user_rhs((nvel(i)-1)*ng+1:nvel(i)*ng) -penal*u_integrated(:,nvel(i))/u_integrated(:,nden)/eta_b  !we need velocity
       END DO
       !user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &
       !   - penal/eta_b*(   &             
       !   ((u_integrated(:,neng)-0.5_pr*SUM(u_integrated(:,nvel(1):nvel(dim))**2.0_pr,DIM=2) &
       !   /u_integrated(:,nden))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_integrated(:,nden)) &
       !   - brinkman_temp) !brinkman on energy
       user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       IF(compressible_SCALES .AND.  (sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM)  ) THEN !k-equation sgs model
          user_rhs((n_var_compressible_K-1)*ng+1:n_var_compressible_K*ng) = user_rhs((n_var_compressible_K-1)*ng+1:n_var_compressible_K*ng)&
                                         -penal*(u_integrated(:,n_var_compressible_K)/u_integrated(:,nden) )/eta_b  
                                         !-penal*(u_integrated(:,n_var_compressible_K)/u_integrated(:,nden)- ksgs_bc_ic )/eta_b  
       END IF
    ELSE

        !order is set in calling function
        meth_central  = meth + BIASING_NONE     !to allow for constant flux testing
        meth_backward = meth + BIASING_BACKWARD
        meth_forward  = meth + BIASING_FORWARD

        IF (use_dist) THEN   !ERIC: what is this flag for
                CALL user_dist (ng, t+dt, NORMAL=norm, U_TARGET=u_0)
                Spenal = dist
        ELSE
                CALL user_dist (ng, t+dt, DISTANCE=Spenal, NORMAL=norm, U_TARGET=u_0)
        END IF
        !PRINT *, MINVAL(u_0), MAXVAL(u_0)
        Spenal2= Spenal
        Spenal3= Spenal
        !MASK within penal to add diffusion and sink
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))

        slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
        offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
        Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
        !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
        Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
        !Spenal2 = penal
        Spenal3 = 0.0_pr
        !   Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition

    
        !Set slip condition for Euler and no-slip for NS

        IF (no_slip) THEN  !only normal is needed for euler, and all velocity components are penalized as "normal" for NS
           DO idim = 1,dim
              Utan(:, idim) = 0.0_pr
              Unorm (:,idim) = u_integrated(:, nvel(idim))
           END DO
           n_deriv = ne  !only take derivatives of the integrated variables
        ELSE     !ERIC: double check this section for Euler
           Utan(:, 1) = 0.0_pr
           DO idim = 1, dim
              Utan (:, 1) = Utan(:,1)+ u_integrated(:, nvel(idim))*norm(:,idim)
           END DO
           DO idim = 1, dim
              Unorm (:, idim) = Utan(:,1)*norm(:,idim)
           END DO
           DO idim = 1,dim
              Utan(:,idim)=u_integrated(:, nvel(idim))-Unorm(:,idim)
           END DO
           n_deriv = ne+dim  !take derivatives of integrated variables, normal momentum, and tangential momentum
        END IF

        !Set up for vector derivatives
        u_diff(:,1:ne) = u_integrated
        u_diff(:,nvel(1):nvel(dim)) = Unorm(:, 1:dim)   !Only "normal" derivatives needed
        u_diff(:,ne+1:ne+dim) = Utan(:, 1:dim)

        IF(conv_drho) THEN
                CALL c_diff_fast(u_integrated(:,nden), du_diff(1, :, :), d2u_diff(1, :, :), j_lev, ng, LOW_ORDER, 10, 1, 1, 1)  !density derivative for convecting
                u_diff(:,ndrho) = SUM(norm(:,:)*du_diff(1,:,:),DIM=2)*(1.0_pr-penal)+u_integrated(:,ndrho)*penal  !normal density derivative
        END IF

        DO i =1,dim
                brink_var(:,i) = Unorm(:,i)/u_integrated(:,nden)   !Dirichlet penalized variables for Laplacian region
        END DO

        CALL c_diff_fast(brink_var(:,1:dim), du_diff(1:dim, :, :), d2u_brink(1:dim, :, :), j_lev, ng, meth_central, 01, dim, 1, dim)  !first derivative unneeded in this implementation
        IF(.NOT. meth_vect_diff ) THEN
                CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
                CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward, 10, n_deriv, 1, n_deriv)
        ELSE
                meth_vector(1) = meth_backward
                meth_vector(2) = meth_forward
                uh_vector(1:ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
                uh_vector(ng+1:2*ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
                CALL c_diff_fast_vector(uh_vector(:,1:n_deriv), du_vector(1:n_deriv, :, :), d2u_vector(1:n_deriv, :, :), j_lev, 2*ng, 2 ,meth_vector, 10, n_deriv, 1, n_deriv)
                du_diffBD(1:n_deriv,:,:) = du_vector(1:n_deriv,1:ng,:)
                du_diffFD(1:n_deriv,:,:) = du_vector(1:n_deriv,1+ng:2*ng,:)
        END IF
        !For Navier-Stokes, zero out tangential velocity derivatives
        IF(no_slip) THEN
           du_diffBD((ne+1):(ne+dim),:,:) = 0.0_pr
           du_diffFD((ne+1):(ne+dim),:,:) = 0.0_pr
        END IF
        
        !Set normal upwind+derivatives
        DO j = 1,ne+dim
           dudn(j,:) = 0.5_pr*SUM( du_diffBD(j, :, :)*(norm(:,:) + ABS(norm(:,:))) + du_diffFD(j, :, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
        END DO
        
        !set nu_n
        nu_n = visc_factor_d**2.0_pr *delta_Jmx**2.0_pr/eta_b
        !nu_n = visc_factor_d *delta_Jmx
        
        
        ! RHS to zero inside of Brinkman zone
        DO ie = 1,ne
           user_rhs((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_rhs((ie-1)*ng+1:ie*ng) 
        END DO
        
        IF(conv_drho) THEN 
           !Convect normal derivative
           user_rhs((ndrho-1)*ng+1:ndrho*ng) = user_rhs((ndrho-1)*ng+1:ndrho*ng) &   ! cont eq penalization
                - (Spenal)* dudn(ndrho,:)/eta_c &!use low order
                - (Spenal3)*dudn(ndrho,:)/eta_c !use low order
           user_rhs((nden-1)*ng+1:nden*ng) = user_rhs((nden-1)*ng+1:nden*ng) &   ! cont eq penalization
                - Spenal*(-u_integrated(:,ndrho))/eta_c -Spenal3*(-u_integrated(:,ndrho))/eta_c   ! cont eq penalization for density matching, across entire convective zone (high and low order)
           DO ie = 1,dim 
              user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &  !density evolution condition
                   - (Spenal+Spenal3)*(-Unorm(:,ie)/ u_integrated(:,nden)*u_integrated(:,ndrho))/eta_c     !density target
           END DO
           user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &
                + Spenal *u_integrated(:,ndrho) * u_integrated(:,neng)/u_integrated(:,nden)/eta_c &  !remove evolutionary drho effects from Temperature slope
                + Spenal3*u_integrated(:,ndrho) * u_integrated(:,neng)/u_integrated(:,nden)/eta_c   !remove evolutionary drho effects from Temperature slope
        END IF
        
        !Continuity Equation
        user_rhs((nden-1)*ng+1:nden*ng) = user_rhs((nden-1)*ng+1:nden*ng) &   ! cont eq penalization
             - Spenal *(dudn(nden,:) )/eta_c &
             - Spenal3*(dudn(nden,:) )/eta_c 
        
        !Momentum Equation
        DO ie = 1,dim 
           user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &
                - Spenal * dudn(ne+ie,:)/eta_c  &       !tangential: Euler, ERIC:need density term
                - Spenal3* dudn(ne+ie,:)/eta_c  &       !tangential: Euler
                + penal*nu_n*u_integrated(:,nden)*SUM(d2u_brink(ie, :, :),DIM=2)  !artificial viscosity in non-conservative form
           user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &
                - penal*(Unorm(:,ie) - u_integrated(:,nden)*u_0(:,ie))/eta_b !&   !Normal & Navier-Stokes: Dirichlet
           user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &  !density evolution condition
                - Spenal *(Unorm(:,ie)/ u_integrated(:,nden) * dudn(nden,:) )/eta_c &
                - Spenal3*(Unorm(:,ie)/ u_integrated(:,nden) * dudn(nden,:) )/eta_c 
        END DO
        
        
        !Energy Equation
        DO ie = 1,dim
           user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &
                + Spenal *(   brink_var(:, ie)*( dudn(nvel(ie),:) - dudn(nden,:)*brink_var(:, ie) )         )/eta_c   &            !do not convect no-slip
                + Spenal3*( brink_var(:, ie)*(dudn(nvel(ie),:) - dudn(nden,:)*brink_var(:, ie) ))/eta_c   &            !do not convect no-slip
                + penal*nu_n*Unorm(:, ie)*SUM(d2u_brink(ie, :, :),DIM=2)  &                               !artificial viscosity in non-conservative form
                - penal*(Unorm(:, ie)*(Unorm(:, ie)/u_integrated(:,nden) - u_0(:,ie)))/eta_b ! &                   ! Dirichlet velocity BC term
           !+ Spenal * 0.5_pr*   Unorm(:,ie)**2.0_pr/u_integrated(:,nden)**2.0_pr *u_integrated(:, ndrho)  /eta_c &   !These terms part of specific total energy added later
           !+ Spenal3* 0.5_pr*   Unorm(:,ie)**2.0_pr/u_integrated(:,nden)**2.0_pr *u_integrated(:, ndrho)  /eta_c
        END DO
        !user_rhs((neng-1)*ng+1:neng*ng) = (1.0_pr-penal)*user_rhs((neng-1)*ng+1:neng*ng) + doNORM * penal*user_rhs((neng-1)*ng+1:neng*ng) !ERIC: is this used?
        
        ! ------- NEED TO CONSISTENTLY UPDATE du to duFD and duBD--------------------
        user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &
             - Spenal * dudn(neng,:)/eta_c &  !convect energy (for Neumann/Robin temperature condition)
             - Spenal3* dudn(neng,:)/eta_c   !convect energy (for Neumann/Robin temperature condition)
        
        !add on Neumann/Robin condition targets
        user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &   ! cont eq penalization
             + Spenal  * u_integrated(:,nden)*cv_loc(Nspec)*cbvp_B/eta_c &
             + Spenal3 * u_integrated(:,nden)*cv_loc(Nspec)*cbvp_B/eta_c 
        
        user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &   ! cont eq penalization
             + Spenal  * (u_integrated(:,neng) - 0.5_pr*SUM(Unorm(:,1:dim)**2.0_pr,DIM=2)/u_integrated(:,nden) )*cbvp_A/eta_c &
             + Spenal3 * (u_integrated(:,neng) - 0.5_pr*SUM(Unorm(:,1:dim)**2.0_pr,DIM=2)/u_integrated(:,nden) )*cbvp_A/eta_c
        
        !Use Conservative form
        
        DO i=1,dim
           vTemp(1:nwlt,i) = Spenal2
        END DO
        
        CALL shift_by(vTemp, v_for, nwlt, 1)
        v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, nwlt, -1)
        v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)
        
        
        !Diffusion
        
        DO ie = 1,ne
           IF( NOT(no_slip .AND. (ANY(nvel==ie)) .OR. ie==ndrho) ) THEN  !skip velocity components for NS
              !       IF( NOT(NS .AND. (ANY(nvel==ie))) ) THEN  !skip velocity components for NS
              shift = ng*(ie-1)
              !--Go through all Boundary points that are specified
              i_p_face(0) = 1
              DO i=1,dim
                 i_p_face(i) = i_p_face(i-1)*3
              END DO
              DO face_type = 0, 3**dim - 1
                 face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                 CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                 IF(nloc > 0 ) THEN 
                    DO i = 1, dim
                       !user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n *&
                       !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
                       
                       user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*visc_factor_n&
                            *MAX(delta_Jmx/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*du_diffFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diffBD(ie,iloc(1:nloc),i) )  
                    END DO
                 END IF
              END DO
           END IF
        END DO
        
        !----------------Add curvature related adjustment for penalization terms
        IF (doCURV) THEN
           ! Calculate additional parameters we'll need to simplify equations-----------------------------------
           DO i = 1, dim
              vel_tan(:, i) = Utan(:, i)/u_integrated(:, nden)                           ! Actual tangential velocity components
              vel_norm(:, i) = Unorm(:, i)/u_integrated(:, nden)                         ! Actual normal velocity components
              vel_void(:, i) = u_integrated(:, nvel(i))/u_integrated(:, nden)            ! Actual velocity components
           END DO
           
           p = (u_integrated(:,neng)-0.5_pr*SUM(u_integrated(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u_integrated(:,nden))*(MW_in(Nspec)-1.0_pr) !pressure
           
           A = SUM(Utan**2.0_pr, DIM=2)/p                                                        ! A parameter, see pdf file for details
           DO i = 1, dim
              B(:, i) = A*vel_tan(:, i)                                                     ! B parameter, see pdf file for details
           END DO
           C = SUM(Utan*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                                    ! C parameter, see pdf file for details
           F = A*(SUM(vel_tan**2.0_pr + ( 1.0_pr - 2.0_pr*doNORM)*vel_norm**2.0_pr, DIM=2))/2.0_pr    ! F parameter, see pdf file for details
           !-----------------------------------------------------------------------------------------------------
           curv(:) = 0.0_pr
           CALL c_diff_fast(norm, dn, d2n, j_lev, ng, HIGH_ORDER, 10, dim, 1, dim)
           ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
           DO i = 1, dim
              curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
           END DO
           curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
           ! Add curvature to continuity
           user_rhs((nden-1)*ng+1:nden*ng) = user_rhs((nden-1)*ng+1:nden*ng) + curv*A
           ! Add curvature to momentum equation
           DO ie = 1,dim 
              user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) + curv*B(:, ie)
           END DO
           ! Add curvature to energy equation
           user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) + curv*(C + F)
        END IF
        !-----------------------------------------------------------------------
        
     END IF
     
     IF( do_Adp_Eps_Spatial_Evol ) & 
          CALL user_rhs__VT (user_rhs, u_integrated, du_diff(1:ne,:,:), d2u_diff(1:ne,:,:)) ! Cf: OPTIONAL
     
     
   END SUBROUTINE Brinkman_rhs
   
   
   ! find Jacobian of Right Hand Side of the problem
   SUBROUTINE  Brinkman_Drhs (user_Drhs, ulc, u_prev, meth,cv_loc)
     USE penalization
     USE user_case_vars
     IMPLICIT NONE
     INTEGER, INTENT(IN) :: meth
     REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: ulc, u_prev
     REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: user_Drhs
     REAL (pr), DIMENSION (Nspec), INTENT(IN) :: cv_loc

     REAL (pr), DIMENSION (ng,dim)     :: Unorm, Unorm_prev, Utan, Utan_prev, norm
     REAL (pr), DIMENSION (ng,2*dim)     :: brink_var     !for non-stationary obstacle
     REAL (pr), DIMENSION (dim*2,ng,dim) :: d2u_brink
     
     REAL (pr), DIMENSION (ne*2,ng,dim) :: du_pass
     REAL (pr), DIMENSION (2*(ne+dim),ng) :: dudn
     REAL (pr), DIMENSION (ng,dim)     :: u_0     !for non-stationary obstacle
     
     REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
     REAL (pr) :: slope, offset
     
     REAL (pr) :: delta_Jmx, nu_n
     REAL (pr) :: cbvp_t
     
     INTEGER :: ie, shift,i,j, idim
     INTEGER :: meth_central, meth_backward, meth_forward  
     
     REAL (pr), DIMENSION (ng,2*(ne+dim)) :: u_diff
     REAL (pr), DIMENSION (2*(ne+dim),ng,dim) :: du_diff, du_diffFD, du_diffBD, d2u_diff
     INTEGER :: n_deriv
     
     REAL (pr), DIMENSION(ng) :: curv                 ! curvature
     REAL (pr), DIMENSION (dim, ng, dim) :: dn, d2n   ! derivative of normal
     
     REAL (pr), DIMENSION (ng) :: p, p_prev                   ! pressure, for curvature adjustment if applicable
     REAL (pr), DIMENSION(ng, dim) :: vel_tan, vel_norm, vel_void
     REAL (pr), DIMENSION(ng, dim) :: vel_tan_prev, vel_norm_prev, vel_void_prev
     REAL (pr), DIMENSION (ng)     :: A, C, F
     REAL (pr), DIMENSION (ng)     :: A_prev, C_prev, F_prev
     REAL (pr), DIMENSION(ng, dim) :: B, B_prev
     
     INTEGER :: prev_shift
     
     INTEGER :: face_type, nloc
     INTEGER, DIMENSION(0:dim) :: i_p_face
     INTEGER, DIMENSION(dim) :: face
     INTEGER, DIMENSION(nwlt) :: iloc
     
     REAL (pr), DIMENSION(ng, dim) :: v_back, v_for, vTemp
     
     REAL (pr), DIMENSION(2*ng,2*(ne+2*dim)) ::uh_vector
     REAL (pr), DIMENSION(2*(ne+2*dim),2*ng,dim) ::du_vector, d2u_vector
     INTEGER, DIMENSION(2) :: meth_vector

    IF(t.LE.1.0_pr) THEN
       cbvp_t = cbvp_B*t/1.0_pr
    ELSE
       cbvp_t = cbvp_B
    END IF

    IF(brinkman_penal) THEN   !ERIC: not set up for moving obstacle 
       user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       DO i = 1,dim  !penalize momentum for both brinkman/vp
          user_Drhs((nvel(i)-1)*ng+1:nvel(i)*ng) = user_Drhs((nvel(i)-1)*ng+1:nvel(i)*ng) &
             -penal*ulc(:,nvel(i))/u_prev(:,nden)/eta_b & 
             +penal*u_prev(:,nvel(i))/u_prev(:,nden)**2.0_pr*ulc(:,nden)/eta_b 
       END DO
       !user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &
       !   - penal/eta_b*(   &             
       !   (ulc(:,neng)-0.5_pr*SUM(2.0_pr*u_prev(:,nvel(1):nvel(dim))*ulc(:,nvel(1):nvel(dim)),DIM=2) &
       !   /u_prev(:,nden)+0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,nden)**2.0_pr*ulc(:,nden))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,nden) &
       !   -(u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,nden))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,nden)**2.0_pr*ulc(:,nden) &
       !   ) !brinkman on energy

       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       IF(compressible_SCALES .AND.  (sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM)  ) THEN !k-equation sgs model
          user_Drhs((n_var_compressible_K-1)*ng+1:n_var_compressible_K*ng) = user_Drhs((n_var_compressible_K-1)*ng+1:n_var_compressible_K*ng) &
             -penal*ulc(:,n_var_compressible_K)/u_prev(:,nden)/eta_b & 
             +penal*u_prev(:,n_var_compressible_K)/u_prev(:,nden)**2.0_pr*ulc(:,nden)/eta_b 
       END IF
    ELSE
       
       
       meth_central  = meth + BIASING_NONE
       meth_backward = meth + BIASING_BACKWARD
       meth_forward  = meth + BIASING_FORWARD
       
       !PRINT *, "Drhs, t:", t
       
       IF (use_dist) THEN
          CALL user_dist (ng, t+dt, NORMAL=norm, U_TARGET=u_0)
          Spenal = dist
       ELSE
          CALL user_dist (ng, t+dt, DISTANCE=Spenal, NORMAL=norm, U_TARGET=u_0)
       END IF
       Spenal2= Spenal
       Spenal3= Spenal
       !MASK within penal to add diffusion and sink
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       
       slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
       offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
       Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
       Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = penal
       Spenal3 = 0.0_pr
       !   Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition
       
       
       IF (no_slip) THEN
          DO idim =1,dim
             Utan(:, idim) = 0.0_pr
             Utan_prev(:, idim) = 0.0_pr
             Unorm (:,idim) = ulc(:, nvel(idim))  
             Unorm_prev(:, idim) = u_prev(:, nvel(idim))
          END DO
       ELSE  !ERIC: double check this for Euler Eqs
          Utan(:, 1) = 0.0_pr
          Utan_prev(:, 1) = 0.0_pr
          DO idim = 1, dim
             Utan(:, 1) = Utan(:,1)+ ulc(:, nvel(idim))*norm(:,idim)
             Utan_prev(:, 1) = Utan_prev(:,1)+ u_prev(:, nvel(idim))*norm(:,idim)
          END DO
          DO idim = 1, dim
             Unorm(:, idim) = Utan(:,1)*norm(:,idim)
             Unorm_prev(:, idim) = Utan_prev(:,1)*norm(:,idim)
          END DO
          DO idim = 1,dim
             Utan(:,idim) = ulc(:, nvel(idim))-Unorm(:,idim)
             Utan_prev(:,idim) = u_prev(:, nvel(idim)) - Unorm_prev(:,idim)
          END DO
       END IF
       n_deriv = (ne+dim)*2 ! taking all of the derivatives because all perterbations are listed before previous  (maintain shift)
       
       
       !Take all high order derivatives at the same time -------
       !get normal derivatives
       prev_shift = ne+dim
       !perturbations
       u_diff(:,1:ne) = ulc
       u_diff(:,nvel(1):nvel(dim)) = Unorm(:, 1:dim)
       u_diff(:,(ne+1):(ne+dim)) = Utan(:, 1:dim)
       !pervious
       u_diff(:,1+prev_shift:ne+prev_shift) = u_prev
       u_diff(:,nvel(1)+prev_shift:nvel(dim)+prev_shift) = Unorm_prev(:, 1:dim)
       u_diff(:,(ne+1)+prev_shift:(ne+dim)+prev_shift) = Utan_prev(:, 1:dim)
       
       brink_var(:,1) = ulc(:,nden)  !reuse variable
       brink_var(:,2) = u_prev(:,nden)  !reuse variable
       CALL c_diff_fast(brink_var(:,1:2), du_diff(1:2, :, :), d2u_diff(1:2, :, :), j_lev, ng, LOW_ORDER, 10, 2, 1, 2)  !density derivative for convecting
       !PRINT *, 'u_ndrho1:', MINVAL(u_diff(:,1)*penal), MAXVAL(u_diff(:,1)*penal)
      
       IF (conv_drho) THEN 
          u_diff(:,ndrho)            = SUM(norm(:,:)*du_diff(1,:,:),DIM=2)*(1.0_pr-penal)+   ulc(:,ndrho)*penal  !normal density derivative
          u_diff(:,ndrho+prev_shift) = SUM(norm(:,:)*du_diff(2,:,:),DIM=2)*(1.0_pr-penal)+u_prev(:,ndrho)*penal  !normal density derivative
       END IF
       
       DO i=1,dim
          brink_var(:,i)       = (Unorm(:,i)*u_prev(:,nden)-Unorm_prev(:,i)*ulc(:,nden))/u_prev(:,nden)**2.0_pr
          brink_var(:,i+dim)   = Unorm_prev(:,i)/u_prev(:,nden)
       END DO
       
       !PRINT *, 'ne', ne, 'ndrho', neng, 'n_deriv', n_deriv, 'prev_shift', prev_shift
       !PRINT *, 'u_ndrho2:', MINVAL(u_diff(:,ndrho)*penal), MAXVAL(u_diff(:,ndrho)*penal)
       
       
       CALL    c_diff_fast(brink_var(:,1:2*dim), du_diff(1:2*dim, :, :), d2u_brink(1:2*dim, :, :), j_lev, ng, meth_central, 01, 2*dim, 1, 2*dim)
       IF(.NOT. meth_vect_diff ) THEN
          CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
          CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward,  10, n_deriv, 1, n_deriv)
       ELSE
          meth_vector(1) = meth_backward
          meth_vector(2) = meth_forward
          uh_vector(1:ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
          uh_vector(ng+1:2*ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
          CALL c_diff_fast_vector(uh_vector(:,1:n_deriv), du_vector(1:n_deriv, :, :), d2u_vector(1:n_deriv, :, :), j_lev, 2*ng, 2 ,meth_vector, 10, n_deriv, 1, n_deriv)
          du_diffBD(1:n_deriv,:,:) = du_vector(1:n_deriv,1:ng,:)
          du_diffFD(1:n_deriv,:,:) = du_vector(1:n_deriv,1+ng:2*ng,:)
       END IF
       IF(no_slip) THEN  !verify that tangential derivatives are zero
          du_diffBD((ne+1):(ne+dim),:,:) = 0.0_pr
          du_diffFD((ne+1):(ne+dim),:,:) = 0.0_pr
          du_diffBD((ne+1)+prev_shift:(ne+dim)+prev_shift,:,:) = 0.0_pr
          du_diffFD((ne+1)+prev_shift:(ne+dim)+prev_shift,:,:) = 0.0_pr
       END IF
       
       !PRINT *, 'duFD_drho:', MINVAL(du_diffFD(neng,:,1)*penal), MAXVAL(du_diffFD(neng,:,1)*penal)
       !PRINT *, 'duBD_drho:', MINVAL(du_diffBD(neng,:,1)*penal), MAXVAL(du_diffBD(neng,:,1)*penal)
       
       
       !Set normal derivatives upwind
       DO j = 1,n_deriv
          dudn(j,:) = 0.5_pr*SUM( du_diffBD(j, :, :)*(norm(:,:) + ABS(norm(:,:))) + du_diffFD(j, :, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
       END DO
       
       !PRINT *, 'dudn_ndrho:', MINVAL(dudn(ndrho,:)*penal), MAXVAL(dudn(ndrho,:)*penal)
       
       
       !set nu_n
       nu_n = visc_factor_d**2.0_pr *delta_Jmx**2.0_pr/eta_b
       !nu_n = visc_factor_d *delta_Jmx
       
       ! sets NN RHS to zero inside of Brinkman zone
       DO ie = 1,ne
          user_Drhs((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_Drhs((ie-1)*ng+1:ie*ng) 
       END DO
       
       !PRINT *, 'DEN_1:', MINVAL(user_Drhs((nden-1)*ng+1:nden*ng)), MAXVAL(user_Drhs((nden-1)*ng+1:nden*ng))
       !PRINT *, 'DRHO_1:', MINVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)), MAXVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng))
       
       !PRINT *, 'DRHO2:', MINVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)*penal), MAXVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)*penal)
       
       IF(conv_drho) THEN 
          !Convect normal derivative
          user_Drhs((ndrho-1)*ng+1:ndrho*ng) = user_Drhs((ndrho-1)*ng+1:ndrho*ng) &   ! cont eq penalization
               - (Spenal)* dudn(ndrho,:)/eta_c &!use low order
               - (Spenal3)*dudn(ndrho,:)/eta_c !use low order
          user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng)  &  ! cont eq penalization
               - Spenal *(-ulc(:,ndrho))/eta_c - Spenal3 *(-ulc(:,ndrho))/eta_c   ! cont eq penalization for density matching, across entire convective zone (high and low order)
          DO ie = 1,dim 
             user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &  !density evolution condition
                  - (Spenal+Spenal3)*(-brink_var(:,ie+dim) *ulc(:,ndrho)     )/eta_c   &   !density target
                  - (Spenal+Spenal3)*(-brink_var(:,ie)     *u_prev(:,ndrho))/eta_c       !density target
          END DO
          user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &
               + Spenal *ulc(:,ndrho)* u_prev(:,neng)/u_prev(:,nden)/eta_c &  !remove evolutionary drho effects from Temperature slope
               + Spenal *u_prev(:,ndrho) * (ulc(:,neng)*u_prev(:,nden)-u_prev(:,neng)*ulc(:,nden) )/u_prev(:,nden)**2.0_pr/eta_c & !remove evolutionary drho effects from Temperature slope
               + Spenal3*ulc(:,ndrho)* u_prev(:,neng)/u_prev(:,nden)/eta_c &  !remove evolutionary drho effects from Temperature slope
               + Spenal3*u_prev(:,ndrho) * (ulc(:,neng)*u_prev(:,nden)-u_prev(:,neng)*ulc(:,nden) )/u_prev(:,nden)**2.0_pr/eta_c  !remove evolutionary drho effects from Temperature slope
       END IF
       
       !Continuity Equation
       user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng)  &  ! cont eq penalization
            - Spenal *  (dudn(nden,:))/eta_c &
            - Spenal3*  (dudn(nden,:))/eta_c 
       
       !PRINT *, 'DEN_2:', MINVAL(user_Drhs((nden-1)*ng+1:nden*ng)), MAXVAL(user_Drhs((nden-1)*ng+1:nden*ng))
       !PRINT *, 'DRHO_2:', MINVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)), MAXVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng))
       
       !Momentum Equation
       DO ie = 1,dim 
          user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &
               - Spenal * dudn(ne+ie,:)/eta_c  & !tangential :Euler
               - Spenal3* dudn(ne+ie,:)/eta_c  & !tangential: Euler
               + penal*nu_n *ulc(:,nden)     *SUM(d2u_brink(dim+ie, :, :),DIM=2) & !artificial viscosity in non-conservative form
               + penal*nu_n *u_prev(:,nden)*SUM(d2u_brink(ie, :, :)    ,DIM=2)   !artificial viscosity in non-conservative form
          user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &
               - penal*(Unorm(:,ie) - ulc(:,nden)*u_0(:,ie))/eta_b !&   !Normal velocity & Navier-Stokes
          user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) &  !density evolution condition
               - Spenal *( brink_var(:,ie+dim) * dudn(nden,:)            )/eta_c &
               - Spenal *( brink_var(:,ie)     * dudn(nden+prev_shift,:) )/eta_c &
               - Spenal3*( brink_var(:,ie+dim) * dudn(nden,:)            )/eta_c &
               - Spenal3*( brink_var(:,ie)     * dudn(nden+prev_shift,:) )/eta_c 
       END DO
       !PRINT *, 'ENG1:', MINVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal), MAXVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal)
       
       !Energy Equation
       DO ie = 1,dim
          user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng)  &
               + Spenal *( brink_var(:, ie+dim) *(dudn(nvel(ie),:)            - dudn(nden+prev_shift,:)*brink_var(:, ie) - dudn(nden,:)*brink_var(:, ie+dim)) )/eta_c   &    !do not convect no-slip
               + Spenal *( brink_var(:, ie)     *(dudn(nvel(ie)+prev_shift,:) - dudn(nden+prev_shift,:)*brink_var(:, ie+dim)                                ) )/eta_c   &   !do not convect no-slip
               + Spenal3*( brink_var(:, ie+dim) *(dudn(nvel(ie),:)            - dudn(nden+prev_shift,:)*brink_var(:, ie) - dudn(nden,:)*brink_var(:, ie+dim)) )/eta_c   &     
               + Spenal3*( brink_var(:, ie)     *(dudn(nvel(ie)+prev_shift,:) - dudn(nden+prev_shift,:)*brink_var(:, ie+dim)                                ) )/eta_c   &            
               + penal*nu_n*( Unorm(:, ie)*SUM(d2u_brink(ie+dim, :, :),DIM=2) +  Unorm_prev(:, ie)*SUM(d2u_brink(ie, :, :),DIM=2) )   &          !artificial viscosity in non-conservative form
               - penal*(     Unorm_prev(:, ie)*brink_var(:, ie) + Unorm(:, ie)*brink_var(:, ie+dim) - Unorm(:, ie)*u_0(:,ie)  )/eta_b ! &                   ! velocity BC term
       END DO
       ! user_Drhs((neng-1)*ng+1:neng*ng) = (1.0_pr-penal)*user_Drhs((neng-1)*ng+1:neng*ng) + doNORM * penal*user_Drhs((neng-1)*ng+1:neng*ng) !ERIC: is this used?
       !PRINT *, 'ENG1:', MINVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal), MAXVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal)
       
       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &
            - Spenal * dudn(neng,:)/eta_c   !convect energy (for Neumann/Robin temperature condition)
       !PRINT *, 'ENG2:', MINVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal), MAXVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal)
       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &
            - Spenal3* dudn(neng,:)/eta_c 
       !PRINT *, 'ENG3:', MINVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal), MAXVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal)
       
       !PRINT *, 'ENG4:', MINVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal), MAXVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal)
       
       !add on Neumann/Robin condition targets
       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &   ! cont eq penalization
            + Spenal  * ulc(:,nden)*cv_loc(Nspec)*cbvp_B/eta_c &
            + Spenal3 * ulc(:,nden)*cv_loc(Nspec)*cbvp_B/eta_c 
       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &   ! cont eq penalization
            + Spenal  * (ulc(:,neng) - 0.5_pr*SUM(Unorm_prev(:,1:dim)*brink_var(:,1:dim),DIM=2) - 0.5_pr*SUM(Unorm(:,1:dim)*brink_var(:,1+dim:2*dim),DIM=2 ))*cbvp_A/eta_c &
            + Spenal3 * (ulc(:,neng) - 0.5_pr*SUM(Unorm_prev(:,1:dim)*brink_var(:,1:dim),DIM=2) - 0.5_pr*SUM(Unorm(:,1:dim)*brink_var(:,1+dim:2*dim),DIM=2 ))*cbvp_A/eta_c
       
       
       !Use conservative form
       
       DO i=1,dim
          vTemp(1:nwlt,i) = Spenal2   
       END DO
       
       CALL shift_by(vTemp, v_for, nwlt, 1)
       v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, nwlt, -1)
       v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)   !
       
       !Diffusion
       DO ie = 1,ne 
          IF( NOT(no_slip .AND. (ANY(nvel==ie)) .OR. ie==ndrho) ) THEN  !skip velocity components for NS
             !       IF( NOT(NS .AND. (ANY(nvel==ie)) ) ) THEN  !skip velocity components for NS
             shift = ng*(ie-1)
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      !user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n*&
                      !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
                      
                      user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *visc_factor_n&
                           !*MAX(9.0_pr*delta_Jmx/eta_b,0.1_pr/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*duFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(ie,iloc(1:nloc),i) )
                           *MAX(delta_Jmx/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*du_diffFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diffBD(ie,iloc(1:nloc),i) )
                   END DO
                END IF
             END DO
          END IF
       END DO
       
       !----------------Add curvature related adjustment for penalization terms
       IF (doCURV) THEN
          ! Calculate additional parameters we'll need to simplify equations-----------------------------------
          ! prev values
          DO i = 1, dim
             vel_tan_prev(:, i) = Utan_prev(:, i)/u_prev(:, nden)     ! Actual tangential velocity components
             vel_norm_prev(:, i) = Unorm_prev(:, i)/u_prev(:, nden)   ! Actual normal velocity components
             vel_void_prev(:, i) = u_prev(:, nvel(i))/u_prev(:, nden) ! Actual velocity components
          END DO
          
          p_prev = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u_prev(:,nden))*(MW_in(Nspec)-1.0_pr) !pressure
          
          A_prev = SUM(Utan_prev**2.0_pr, DIM=2)/p_prev                                       ! A parameter, see pdf file for details
          DO i = 1, dim
             B_prev(:, i) = A_prev*vel_tan_prev(:, i)                                    ! B parameter, see pdf file for details
          END DO
          C_prev = SUM(Utan_prev*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                        ! C parameter, see pdf file for details
          F_prev = A_prev*(SUM(vel_tan_prev**2.0_pr - doNORM*vel_norm_prev**2.0_pr, DIM=2))/2.0_pr ! F parameter, see pdf file for details
          ! perturbations
          DO i = 1, dim
             vel_tan(:, i) = (Utan(:, i)*u_prev(:, nden) - Utan_prev(:, i)*ulc(:, nden))/u_prev(:, nden)**2.0_pr
             vel_norm(:, i) = (Unorm(:, i)*u_prev(:, nden) - Unorm_prev(:, i)*ulc(:, nden))/u_prev(:, nden)**2.0_pr
             vel_void(:, i) = (ulc(:, nvel(i))*u_prev(:, nden) - u_prev(:, nvel(i))*ulc(:, nden))/u_prev(:, nden)**2.0_pr
          END DO
          p = (ulc(:, neng) - 0.5_pr*(SUM(ulc(:, nvel(1):nvel(dim))*vel_void_prev + u_prev(:, nvel(1):nvel(dim))*vel_void, DIM=2)))*(MW_in(Nspec) - 1.0_pr)
          A = (2.0_pr*SUM(u_prev(:, nvel(1):nvel(dim))*ulc(:, nvel(1):nvel(dim)), DIM=2)*p_prev - SUM(u_prev(:, nvel(1):nvel(dim))*u_prev(:, nvel(1):nvel(dim)), DIM=2)*p)/p_prev**2.0_pr
          DO i = 1, dim
             B(:, i) = A*vel_tan_prev(:, i) + A_prev*vel_tan(:, i)
          END DO
          C = SUM(ulc(:, nvel(1):nvel(dim))*vel_tan_prev + u_prev(:, nvel(1):nvel(dim))*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)
          F = A*SUM(vel_tan_prev**2.0_pr +(1.0_pr -2.0_pr*doNORM)*vel_norm_prev**2.0_pr,DIM=2)/2.0_pr + A_prev*SUM(vel_tan_prev*vel_tan + (1.0_pr -2.0_pr*doNORM)*vel_norm_prev*vel_norm,DIM=2)
          !-----------------------------------------------------------------------------------------------------
          curv(:) = 0.0_pr
          CALL c_diff_fast(norm, dn, d2n, j_lev, ng, meth_central, 10, dim, 1, dim)
          ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
          DO i = 1, dim
             curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
          END DO
          curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
          ! Add curvature to continuity
          user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng) + curv*A
          ! Add curvature to momentum equation
          DO ie = 1,dim 
             user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) + curv*B(:, ie)
          END DO
          ! Add curvature to energy equation
          user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) + curv*(C + F)
       END IF
       !-----------------------------------------------------------------------
    END IF
    
    IF( do_Adp_Eps_Spatial_Evol ) THEN
       du_pass(1:ne,:,:) = du_diff(1:ne,:,:)
       du_pass(ne+1:2*ne,:,:) = du_diff(ne+2*dim+1:2*ne+2*dim,:,:)
       CALL user_Drhs__VT (user_Drhs, ulc, u_prev, du_pass(1:2*ne,:,:), d2u_diff(1:ne,:,:), meth)
    END IF
    
    !PRINT *, 'DEN:', MINVAL(user_Drhs((nden-1)*ng+1:nden*ng)*penal), MAXVAL(user_Drhs((nden-1)*ng+1:nden*ng)*penal)
    !PRINT *, 'VEL:', MINVAL(user_Drhs((nvel(1)-1)*ng+1:nvel(1)*ng)*penal), MAXVAL(user_Drhs((nvel(1)-1)*ng+1:nvel(1)*ng)*penal)
    !PRINT *, 'ENG:', MINVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal), MAXVAL(user_Drhs((neng-1)*ng+1:neng*ng)*penal)
    !PRINT *, 'DRHO:', MINVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)*penal), MAXVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)*penal)
    !PRINT *, ' '
END SUBROUTINE Brinkman_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE  Brinkman_Drhs_diag (user_Drhs_diag, u_prev, meth)
    USE user_case_vars
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER, INTENT (IN) :: meth
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
    INTEGER :: ie, shift,i,j,idim
    REAL (pr), DIMENSION (ng,dim) :: du_diagF, d2u_diagF
    REAL (pr), DIMENSION (ng,dim) :: du_diagB, d2u_diagB
    REAL (pr), DIMENSION (ng,dim) :: du_diagC, d2u_diagC
    !REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: duF, d2uF,duB, d2uB
    REAL (pr), DIMENSION (ne,ng) :: dudn, d2udn_new
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,dim)     ::  Unorm_prev, Utan_prev, norm
    REAL (pr), DIMENSION (ng) :: dudn_diag

    REAL (pr), DIMENSION (ng,dim)     :: u_0     !for non-stationary obstacle

    REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
    REAL (pr) :: slope, offset

    REAL (pr) :: delta_Jmx, nu_n, cbvp_t
    REAL (pr), DIMENSION(ng, dim) :: v_back, v_for, vTemp


!    REAL (pr), DIMENSION(ng, dim) :: vel_tan, vel_norm, vel_void
!    REAL (pr), DIMENSION(ng, dim) :: vel_tan_prev, vel_norm_prev, vel_void_prev
!    REAL (pr), DIMENSION (ng)     :: A, C, F
!    REAL (pr), DIMENSION (ng)     :: A_prev, C_prev, F_prev
!    REAL (pr), DIMENSION(ng, dim) :: B, B_prev


    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    !ERIC: not set up for Euler

    IF(t.LE.1.0_pr) THEN
       cbvp_t = cbvp_B*t/1.0_pr
    ELSE
       cbvp_t = cbvp_B
    END IF

    IF(brinkman_penal) THEN   !ERIC: not set up for moving obstacle 
       user_Drhs_diag((nden-1)*ng+1:nden*ng) = user_Drhs_diag((nden-1)*ng+1:nden*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       DO i = 1,dim  !penalize momentum for both brinkman/vp
          user_Drhs_diag((nvel(i)-1)*ng+1:nvel(i)*ng) = user_Drhs_diag((nvel(i)-1)*ng+1:nvel(i)*ng) &
             -penal/u_prev(:,nden)/eta_b  
       END DO
       !user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) &
       !   - penal/eta_b*(   &             
       !   (ulc_prev(:,neng)-0.5_pr*SUM(2.0_pr*u_prev(:,nvel(1):nvel(dim))*ulc(:,nvel(1):nvel(dim)),DIM=2) &
       !   /u_prev(:,nden)+0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,nden)**2.0_pr*ulc(:,nden))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,nden) &
       !   -(u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,nden))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,nden)**2.0_pr*ulc(:,nden) &
       !   ) !brinkman on energy

       user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       IF(compressible_SCALES .AND.  (sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM)  ) THEN !k-equation sgs model
          user_Drhs_diag((n_var_compressible_K-1)*ng+1:n_var_compressible_K*ng) = user_Drhs_diag((n_var_compressible_K-1)*ng+1:n_var_compressible_K*ng) &
             -penal/u_prev(:,nden)/eta_b  
       END IF
    ELSE
       meth_central  = meth + BIASING_NONE
       meth_backward = meth + BIASING_BACKWARD
       meth_forward  = meth + BIASING_FORWARD
       
       CALL c_diff_diag(du_diagF, d2u_diagF, j_lev, ng, meth_forward,  meth_forward, 10)  !ERIC: what are the two different 'meth'?
       CALL c_diff_diag(du_diagB, d2u_diagB, j_lev, ng, meth_backward, meth_backward, 10)
       CALL c_diff_diag(du_diagC, d2u_diagC, j_lev, ng, meth_central,  meth_central, 01)
       
    !   CALL    c_diff_fast(u_prev, du, d2u, j_lev, ng, meth_central, 11, ne, 1, ne)
       CALL    c_diff_fast(u_prev, duF, d2uF, j_lev, ng, meth_forward, 10, ne, 1, ne)
       CALL    c_diff_fast(u_prev, duB, d2uB, j_lev, ng, meth_backward, 10, ne, 1, ne)
       
       IF (use_dist) THEN
          CALL user_dist (ng, t+dt, NORMAL=norm, U_TARGET=u_0)
          Spenal = dist
       ELSE
          CALL user_dist (ng, t+dt, DISTANCE=Spenal, NORMAL=norm, U_TARGET=u_0)
       END IF
       Spenal2= Spenal
       Spenal3= Spenal
       !MASK within penal to add diffusion and sink
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       
       slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
       offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
       Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
       Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = penal
       Spenal3 = 0.0_pr
       !   Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition
       
       
       IF (no_slip) THEN
          DO idim =1,dim
             Utan_prev(:, idim) = 0.0_pr
             Unorm_prev (:,idim) = u_prev(:, nvel(idim))  
          END DO
       ELSE  !ERIC: double check this for Euler Eqsi
          PRINT *, 'DRHS_diag not set up for Euler eqns'
          Utan_prev(:, 1) = 0.0_pr
          DO idim = 1, dim
             Utan_prev(:, 1) = Utan_prev(:,1)+ u_prev(:, nvel(idim))*norm(:,idim)
          END DO
          DO idim = 1, dim
             Unorm_prev(:, idim) = Utan_prev(:,1)*norm(:,idim)
          END DO
          DO idim = 1,dim
             Utan_prev(:,idim) = u_prev(:, nvel(idim))-Unorm_prev(:,idim)
          END DO
       END IF
       
       
       
       
       !Set normal derivatives upwind
       DO j = 1,ne
          dudn(j,:) = 0.5_pr*SUM( duB(j,:, :)*(norm(:,:) + ABS(norm(:,:))) + duF(j,:, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
       END DO
       dudn_diag(:) = 0.5_pr*SUM( du_diagB(:, :)*(norm(:,:) + ABS(norm(:,:))) + du_diagF(:, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
       
       !PRINT *, 'dudn_ndrho:', MINVAL(dudn(ndrho,:)*penal), MAXVAL(dudn(ndrho,:)*penal)
       
       
       !set nu_n
       nu_n = visc_factor_d**2.0_pr *delta_Jmx**2.0_pr/eta_b
       !nu_n = visc_factor_d *delta_Jmx
       
       ! sets NN RHS to zero inside of Brinkman zone
       DO ie = 1,ne
          user_Drhs_diag((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_Drhs_diag((ie-1)*ng+1:ie*ng) 
       END DO
       
       !PRINT *, 'DEN_1:', MINVAL(user_Drhs((nden-1)*ng+1:nden*ng)), MAXVAL(user_Drhs((nden-1)*ng+1:nden*ng))
       !PRINT *, 'DRHO_1:', MINVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)), MAXVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng
       
       IF(conv_drho) THEN 
          !Convect normal derivative
          user_Drhs_diag((ndrho-1)*ng+1:ndrho*ng) = user_Drhs_diag((ndrho-1)*ng+1:ndrho*ng) &   ! cont eq penalization
               - (Spenal)* dudn_diag(:)/eta_c &!use low order
               - (Spenal3)*dudn_diag(:)/eta_c !use low order
          !PRINT *, 'DRHO2:', MINVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)*penal), MAXVAL(user_Drhs((ndrho-1)*ng+1:ndrho*ng)*penal)
          DO ie = 1,dim 
             user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) &  !density evolution condition
                  - (Spenal+Spenal3)*(-u_prev(:,ndrho)/u_prev(:,nden)  )/eta_c       !density target
          END DO
          user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng) &
               + Spenal *u_prev(:,ndrho) * u_prev(:,nden)/u_prev(:,nden)**2.0_pr/eta_c & !remove evolutionary drho effects from Temperature slope
               + Spenal3*u_prev(:,ndrho) * u_prev(:,nden)/u_prev(:,nden)**2.0_pr/eta_c  !remove evolutionary drho effects from Temperature slope
       END IF
       
       !Continuity Equation
       user_Drhs_diag((nden-1)*ng+1:nden*ng) = user_Drhs_diag((nden-1)*ng+1:nden*ng)  &  ! cont eq penalization
            - Spenal *  (dudn_diag(:))/eta_c &
            - Spenal3*  (dudn_diag(:))/eta_c 
       
       
       !Momentum Equation
       DO ie = 1,dim  !ERIC: note, not valid for Euler 
          user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) &
               !- Spenal * (dudn_diag(:)-0.0_pr)/eta_c  & !tangential :Euler  !ERIC:does d(1-n_x)/dn = 1 or 0?
               !- Spenal3* (dudn_diag(:)-0.0_pr)/eta_c  & !tangential: Euler
               !+ penal*nu_n *(2.0_pr/u_prev(:,nden)**3.0_pr*SUM(du(nden, :, :)**2.0_pr,DIM=2)-u_prev(:,nden)**-2.0_pr*SUM(d2u(nden, :, :),DIM=2)) !ERIC: how to do second derivative?  !artificial viscosity in non-conservative form
               + penal*nu_n * SUM(d2u_diagC(:,:),DIM=2) !ERIC: how to do second derivative?  !artificial viscosity in non-conservative form
          user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) &
               - penal*(Unorm_prev(:,ie))/eta_b !&   !Normal velocity & Navier-Stokes
          user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) &  !density evolution condition
               - Spenal *( dudn(nden,:)/u_prev(:,nden))/eta_c &
               - Spenal3*( dudn(nden,:)/u_prev(:,nden))/eta_c 
       END DO
       
       !Energy Equation
       user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng) &
            - Spenal * dudn_diag(:)/eta_c   !convect energy (for Neumann/Robin temperature condition)
       
       user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng) &
            - Spenal3* dudn_diag(:)/eta_c 
       
       
       !add on Neumann/Robin condition targets
       user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng) &   ! cont eq penalization
            + Spenal  *cbvp_A/eta_c &
            + Spenal3 *cbvp_A/eta_c
       
       
       !Use conservative form
       
       DO i=1,dim
          vTemp(1:nwlt,i) = Spenal2   
       END DO
       
       CALL shift_by(vTemp, v_for, nwlt, 1)
       v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, nwlt, -1)
       v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)   !
       
       !Diffusion
       DO ie = 1,ne 
          IF( NOT(no_slip .AND. (ANY(nvel==ie)) .OR. ie==ndrho) ) THEN  !skip velocity components for NS
             !       IF( NOT(NS .AND. (ANY(nvel==ie)) ) ) THEN  !skip velocity components for NS
             shift = ng*(ie-1)
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      !user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n*&
                      !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
                      
                      user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *visc_factor_n&
                           !*MAX(9.0_pr*delta_Jmx/eta_b,0.1_pr/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*duFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(ie,iloc(1:nloc),i) )
                           *MAX(delta_Jmx/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*du_diagF(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diagB(iloc(1:nloc),i) )
                   END DO
                END IF
             END DO
          END IF
       END DO
       
       !----------------Add curvature related adjustment for penalization terms
       !    IF ( .NOT.(NS) .AND. doCURV) THEN
       !       ! Calculate additional parameters we'll need to simplify equations-----------------------------------
       !       ! prev values
       !       DO i = 1, dim
       !          vel_tan_prev(:, i) = Utan_prev(:, i)/u_prev(:, nden)     ! Actual tangential velocity components
       !          vel_norm_prev(:, i) = Unorm_prev(:, i)/u_prev(:, nden)   ! Actual normal velocity components
       !          vel_void_prev(:, i) = u_prev(:, nvel(i))/u_prev(:, nden) ! Actual velocity components
       !       END DO
       !
       !       p_prev = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u_prev(:,nden))*(MW_in(Nspec)-1.0_pr) !pressure
       !
       !       A_prev = SUM(Utan_prev**2.0_pr, DIM=2)/p_prev                                       ! A parameter, see pdf file for details
       !       DO i = 1, dim
       !          B_prev(:, i) = A_prev*vel_tan_prev(:, i)                                    ! B parameter, see pdf file for details
       !       END DO
       !       C_prev = SUM(Utan_prev*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                        ! C parameter, see pdf file for details
       !       F_prev = A_prev*(SUM(vel_tan_prev**2.0_pr - doNORM*vel_norm_prev**2.0_pr, DIM=2))/2.0_pr ! F parameter, see pdf file for details
       !       ! perturbations
       !       DO i = 1, dim
       !          vel_tan(:, i) = (Utan(:, i)*u_prev(:, nden) - Utan_prev(:, i)*ulc(:, nden))/u_prev(:, nden)**2.0_pr
       !          vel_norm(:, i) = (Unorm(:, i)*u_prev(:, nden) - Unorm_prev(:, i)*ulc(:, nden))/u_prev(:, nden)**2.0_pr
       !          vel_void(:, i) = (ulc(:, nvel(i))*u_prev(:, nden) - u_prev(:, nvel(i))*ulc(:, nden))/u_prev(:, nden)**2.0_pr
       !       END DO
       !       p = (ulc(:, neng) - 0.5_pr*(SUM(ulc(:, nvel(1):nvel(dim))*vel_void_prev + u_prev(:, nvel(1):nvel(dim))*vel_void, DIM=2)))*(MW_in(Nspec) - 1.0_pr)
       !       A = (2.0_pr*SUM(u_prev(:, nvel(1):nvel(dim))*ulc(:, nvel(1):nvel(dim)), DIM=2)*p_prev - SUM(u_prev(:, nvel(1):nvel(dim))*u_prev(:, nvel(1):nvel(dim)), DIM=2)*p)/p_prev**2.0_pr
       !       DO i = 1, dim
       !          B(:, i) = A*vel_tan_prev(:, i) + A_prev*vel_tan(:, i)
       !       END DO
       !       C = SUM(ulc(:, nvel(1):nvel(dim))*vel_tan_prev + u_prev(:, nvel(1):nvel(dim))*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)
       !       F = A*SUM(vel_tan_prev**2.0_pr +(1.0_pr -2.0_pr*doNORM)*vel_norm_prev**2.0_pr,DIM=2)/2.0_pr + A_prev*SUM(vel_tan_prev*vel_tan + (1.0_pr -2.0_pr*doNORM)*vel_norm_prev*vel_norm,DIM=2)
       !       !-----------------------------------------------------------------------------------------------------
       !       curv(:) = 0.0_pr
       !       CALL c_diff_fast(norm, dn, d2n, j_lev, ng, meth_central, 10, dim, 1, dim)
       !       ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
       !       DO i = 1, dim
       !          curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
       !       END DO
       !       curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
       !       ! Add curvature to continuity
       !       user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng) + curv*A
       !       ! Add curvature to momentum equation
       !       DO ie = 1,dim 
       !          user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) + curv*B(:, ie)
       !       END DO
       !       ! Add curvature to energy equation
       !       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) + curv*(C + F)
       !    END IF
       !-----------------------------------------------------------------------

    END IF
    !IF( do_Adp_Eps_Spatial_Evol ) &
    !CALL user_Drhs_diag__VT (user_Drhs_diag, du_prev_timestep, du, d2u, meth)

  END SUBROUTINE Brinkman_Drhs_diag

  SUBROUTINE Brinkman_input
  
       !use a vector method for speed (at expense of memory) 
       call input_logical ('meth_vect_diff',meth_vect_diff,'stop','use c_diff_fast_vector for forward/backward derivatives')
       
       !Type of obstacle
       call input_logical ('brinkman_penal',brinkman_penal,'stop','Brinkman penalization to be used')
       IF(.NOT.(brinkman_penal))   call input_logical ('vp',vp,'stop','volume penalization to be used')

       call input_logical ('no_slip',no_slip,'stop','no_slip: use the no slip condition on velocity')
       conv_drho = .FALSE.
       IF(vp) call input_logical ('conv_drho',conv_drho,'stop','conv_drho: extrapolate drho as integrated variable')

       !obstacle inputs for distance function
       call input_real ('xw',xw,'stop', 'wedge apex')
       call input_real ('wa',wa,'stop', 'wedge angle (degree)')
       call input_real ('xsp',xsp,'stop', 'sphere center x')
       call input_real ('ysp',ysp,'stop', 'sphere center y')
       call input_real ('rsp',rsp,'stop', 'sphere radius')
       
       call input_real ('xwall',xwall,'stop', 'wall position')
       
       ! multiple spheres parameters
       call input_integer ('Nsp',Nsp,'stop', 'Number of spheres')
       IF (.NOT. ALLOCATED(xsps)) ALLOCATE(xsps(Nsp))
       IF (.NOT. ALLOCATED(ysps)) ALLOCATE(ysps(Nsp))
       IF (.NOT. ALLOCATED(rsps)) ALLOCATE(rsps(Nsp))
       call input_real_vector ('xsps',xsps(1:Nsp),Nsp,'stop', 'sphere centers x')
       call input_real_vector ('ysps',ysps(1:Nsp),Nsp,'stop', 'sphere centers y')
       call input_real_vector ('rsps',rsps(1:Nsp),Nsp,'stop', 'spheres radii')

       smooth_dist = .FALSE. ! default value
       call input_logical ('smooth_dist',smooth_dist,'default','T smoothes distance function prior finding the normal')
    
       deltadel_loc = 1.0_pr
       call input_real ('deltadel_loc',deltadel_loc,'default', 'sets final diffusion thickness using spatial resolution (dx, dy, or dz), number of points across final thickness')


       !brinkman parameters
       eta_b = 1.0_pr
       eta_c = 1.0_pr
       call input_real ('eta_b',eta_b,'stop',' penalization parameter') !also for volume penalization
       call input_real ('eta_c',eta_c,'stop',' penalization parameter for adiabatic conditions') !also for volume penalization
       
       call input_real ('porosity',porosity,'stop',' porosity for brinkman')

       !penalization control
        call input_logical ('doCURV',doCURV,'stop', 'If true use curvature adjustment')
        call input_real ('doNORM',doNORM,'stop', 'If true add terms with normal velocity')


       !eric's support parameters
       call input_integer ('delta_pts',delta_pts,'stop', 'Number of points to transition from convection to diffusion')
       call input_integer ('IB_pts',IB_pts,'stop', 'Number of points (distance) for convection inside of the immersed boundary')

       !call input_real ('upwind_norm',upwind_norm,'stop', 'Normal-averaged upwind differencing thickness outside of interface.  < 0.0 to turn off')

       cbvp_A = 0.0_pr 
       cbvp_B = 0.0_pr 
       brinkman_temp = 1.0_pr 
       IF (vp)                call input_real ('cbvp_A',cbvp_A,'stop','cbvp_A:  For robin condition of the form dT/dn = AT+B')
       IF (vp)                call input_real ('cbvp_B',cbvp_B,'stop','cbvp_B:  For robin condition of the form dT/dn = AT+B')
       IF (brinkman_penal)    call input_real ('brinkman_temp',brinkman_temp,'stop','brinkman_temp:  Nondimensional obstacle temperature')
       !Only adiabatic condition for Euler
       IF(.NOT. no_slip) cbvp_A=0.0_pr
       IF(.NOT. no_slip) cbvp_B=0.0_pr
       !non-adiabatic obstacle requires conv_drho = T
       IF( (cbvp_A .NE. 0.0_pr) .OR. (cbvp_B .NE. 0.0_pr) ) conv_drho = .TRUE. 
 
       call input_real ('visc_factor_n',visc_factor_n,'stop','visc_factor_n: multiplier on numerical viscosity for penalization stability on neumann terms')
       call input_real ('visc_factor_d',visc_factor_d,'stop','visc_factor_d: multiplier on numerical viscosity for penalization stability on dirichlet terms')
  END SUBROUTINE
  
END MODULE Brinkman




MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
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
  USE field
  USE input_file_reader
  USE parallel
  USE wlt_FWH
  USE hyperbolic_solver
  USE Brinkman
  USE user_case_vars
  USE VT
  USE SGS_compressible
  !
  ! case specific variables
  !

  REAL (pr) :: MAreport, CFLreport, CFLconv, CFLacou, maxsos, mydt_orig
  REAL (pr) :: peakchange, maxMa
  REAL (pr) :: Tconst, Pint, gammR, Y_Xhalf
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma, YR
  REAL (pr) :: e0top, e0bot, e0right,e0left, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot ,velleft  !used anymore?
  REAL (pr) ::  e0,rho0
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot, Lxyz
  REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0, gammBC
  !REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: bndvals
  REAL (pr), DIMENSION (5) :: buffcvd, buffcvf, buffbfd, buffbff
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) ::  Re, S1, Pra, Sc, Fr, At!, Ma

  REAL (pr) :: FWHdt
  INTEGER :: ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk, ncvtU, nQcrit, nQk
  INTEGER :: methpd
  INTEGER, ALLOCATABLE :: nspc(:), nvon(:), nson(:) 
  LOGICAL :: NS ! if NS=.TRUE. - Navier-Stoke, else Euler
  !LOGICAL :: brinkman_penal, vp  !penalization type flags
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  INTEGER :: nspc_lil, nspc_big
  LOGICAL :: GRAV, adaptAt
  LOGICAL ::  buffBC, cnvtBC, upwind_cnvtBC, diffBC
  LOGICAL ::  polybuff,  polyconv,  pBrink
  REAL (pr) ::  buffU0, buffSig, buffDomFrac
  REAL (pr) :: buff_visc
  LOGICAL :: adaptbuoy, savebuoys
  LOGICAL :: adaptMagVort, saveMagVort, adaptComVort, saveComVort, adaptMagVel, saveMagVel, adaptNormS, saveNormS, adaptGradY, saveGradY, saveUcvt, saveQcrit  !4extra - this whole line
  LOGICAL :: saveQ_k
  LOGICAL :: FWHstats,object_forces_volume, object_forces_surface, object_forces_divstress
  INTEGER :: surf_pts,surf_pts_z
  INTEGER :: nmvt, ncvt(3), nmvl, nnms !4extra - this whole line
  INTEGER, ALLOCATABLE :: ngdy(:) !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: boundY, modczn, splitFBpress, stepsplit, savepardom
  REAL (pr) ::  tempscl, specscl
  INTEGER ::  locnvar
  LOGICAL ::  adaptden, adaptvel, adapteng, adaptspc, adaptprs 
  LOGICAL :: adaptvelonly, adaptspconly, adapttmp, convcfl

  !REAL (pr) :: porosity
  REAL (pr) :: upwind_norm
  REAL (pr) :: grav_coeff
  REAL (pr), DIMENSION(1000) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk                                                !spatio-temporal averaged values

  REAL (pr), ALLOCATABLE, DIMENSION(:) :: buff_thick  !thickness of buffer region

    

CONTAINS
!ERIC: not set up for latest cbvp module
   SUBROUTINE  user_setup_pde ( VERB ) 
     USE hyperbolic_solver
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

   IF(compressible_SCALES) CALL SGS_compressible_setup (0)
 
    locnvar = dim+Nspec+1
 
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: External Flow '
       PRINT *, '*****************************************************'
    END IF

    n_integrated = dim + 1 + Nspec     
    IF(conv_drho) n_integrated = n_integrated +1 !extra one to convect drho/dn     

    n_integrated = n_integrated + n_var_compressible_SGS

    
       n_var_additional = 1

!    IF(hypermodel .NE. 0) THEN
!       n_var_additional = n_var_additional + 1
!    END IF

    IF (adapttmp) THEN
       n_var_additional = n_var_additional + 1
       nton = n_integrated + n_var_additional
    END IF

    IF (adaptvelonly) THEN
       IF (ALLOCATED(nvon)) DEALLOCATE(nvon)
       ALLOCATE (nvon(dim))
       DO i=1,dim
          n_var_additional = n_var_additional + 1
          nvon(i) = n_integrated + n_var_additional
       END DO
    END IF

    IF (adaptspconly .AND. Nspec > 1) THEN
       IF (ALLOCATED(nson)) DEALLOCATE(nson)
       ALLOCATE (nson(Nspecm))
       DO l=1,Nspecm
          n_var_additional = n_var_additional + 1
          nson(l) = n_integrated + n_var_additional
       END DO
    END IF

    IF (savebuoys) THEN
       n_var_additional = n_var_additional + 2
       ndpx = n_integrated + n_var_additional - 1
       nboy = n_integrated + n_var_additional
    END IF

    IF (savepardom) THEN
       n_var_additional = n_var_additional + 1
       ndom = n_integrated + n_var_additional
    END IF

    !4extra - need all these definitions
    IF( adaptMagVort .or. saveMagVort ) THEN
       n_var_additional = n_var_additional + 1
       nmvt = n_integrated + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 ) THEN
       n_var_additional = n_var_additional + 1
       ncvt(:) = n_integrated + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO i=1,3
          n_var_additional = n_var_additional + 1
          ncvt(i) = n_integrated + n_var_additional
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  ) THEN
       n_var_additional = n_var_additional + 1
       nmvl = n_integrated + n_var_additional
    END IF
    IF( adaptNormS   .OR. saveNormS   ) THEN
       n_var_additional = n_var_additional + 1
       nnms = n_integrated + n_var_additional
    END IF
    IF (ALLOCATED(ngdy)) DEALLOCATE(ngdy)
    IF (Nspec>1) THEN
       ALLOCATE(ngdy(Nspecm))
       IF( adaptGradY   .OR. saveGradY   ) THEN
          DO l=1,Nspecm
             n_var_additional = n_var_additional + 1
             ngdy(l) = n_integrated + n_var_additional
          END DO
       END IF
    END IF
    IF (imask_obstacle) THEN
       n_var_additional = n_var_additional + 1
       nmsk = n_integrated + n_var_additional
    END IF
    IF ( saveUcvt) THEN 
       n_var_additional = n_var_additional + 1
       ncvtU = n_integrated + n_var_additional
    END IF
    IF ( saveQcrit) THEN 
       n_var_additional = n_var_additional + 1
       nQcrit = n_integrated + n_var_additional
    END IF
    IF ( saveQ_k) THEN 
       n_var_additional = n_var_additional + 1
       nQk = n_integrated + n_var_additional
    END IF


    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0


!***********Variable orders, ensure 1:dim+1+Nspec are density, velocity(dim), energy, species(Nspecm)**************
    IF (ALLOCATED(nvel)) DEALLOCATE(nvel)
    ALLOCATE(nvel(dim))
    IF (ALLOCATED(nspc)) DEALLOCATE(nspc)
    IF (Nspec>1) ALLOCATE(nspc(Nspecm))

    nden = 1
    DO i=1,dim 
       nvel(i) = i+1
    END DO
    neng = dim+2
    IF (Nspec>1) THEN
       DO i=1,Nspecm
          nspc(i) = dim+2+i
       END DO
    END IF
    nprs = n_integrated+1   !to move pressure after all integrated variables

    IF(conv_drho) THEN
       ndrho = nprs - 1
       IF(compressible_SCALES) ndrho = ndrho - n_var_compressible_SGS
    END IF
    
    n_var_pressure  = nprs !pressure
    n_var_mom = nvel



!    nden = dim+Nspec+1
!    DO i=1,dim 
!       nvel(i) = i
!    END DO
!    neng = dim+Nspec
!    DO i=1,Nspecm
!       nspc(i) = dim+i
!    END DO
!    nprs = dim+2+Nspec

    nspc_lil = 1
    nspc_big = 0
    IF (Nspec>1) nspc_lil=nspc(1)
    IF (Nspec>1) nspc_big=nspc(Nspecm)

!******************************************************************************************************************
    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings
    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the call to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    WRITE (u_variable_names(nden), u_variable_names_fmt) 'Den_rho  '
    WRITE (u_variable_names(nvel(1)), u_variable_names_fmt) 'XMom  '
    IF (dim.GE.2)WRITE (u_variable_names(nvel(2)), u_variable_names_fmt) 'YMom  '
    IF (dim.EQ.3) WRITE (u_variable_names(nvel(3)), u_variable_names_fmt) 'ZMom  '
    WRITE (u_variable_names(neng), u_variable_names_fmt) 'E_Total  '
    IF (Nspec>1) THEN
       DO l=1,Nspecm      
          WRITE (specnum,'(I8)') l          
          WRITE (u_variable_names(nspc(l)), u_variable_names_fmt) TRIM('Spec_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF
    WRITE (u_variable_names(nprs), u_variable_names_fmt) 'Pressure  '
    IF(conv_drho)WRITE (u_variable_names(ndrho), u_variable_names_fmt) 'Drho/dn  '
!    IF(hypermodel .NE. 0) WRITE (u_variable_names(nprs+1), u_variable_names_fmt) 'visc  '


    IF (adapttmp) WRITE (u_variable_names(nton), u_variable_names_fmt) 'Temperature  '
    IF (adaptvelonly) THEN
       WRITE (u_variable_names(nvon(1)), u_variable_names_fmt) 'XVelocity  '
       WRITE (u_variable_names(nvon(2)), u_variable_names_fmt) 'YVelocity  '
       IF (dim.eq.3) WRITE (u_variable_names(nvon(3)), u_variable_names_fmt) 'ZVelocity  '
    END IF
    IF (adaptspconly .AND. Nspec > 1) THEN
       DO l=1,Nspecm      
          WRITE (specnum,'(I8)') l          
          WRITE (u_variable_names(nson(l)), u_variable_names_fmt) TRIM('Mass_Frac_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF

    IF (savebuoys) THEN
       WRITE (u_variable_names(ndpx), u_variable_names_fmt) 'dPdx  '
       WRITE (u_variable_names(nboy), u_variable_names_fmt) 'Buoy  '
    END IF
    IF (savepardom)  WRITE (u_variable_names(ndom), u_variable_names_fmt) 'MyDomain  '
    
    !4extra - need all these definitions
    IF( adaptMagVort .or. saveMagVort ) WRITE (u_variable_names(nmvt), u_variable_names_fmt) 'MagVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 )  WRITE (u_variable_names(ncvt(1)), u_variable_names_fmt) 'ComVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO l=1,3
          WRITE (specnum,'(I8)') l
          WRITE (u_variable_names(ncvt(l)), u_variable_names_fmt) TRIM('ComVort_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  )  WRITE (u_variable_names(nmvl), u_variable_names_fmt) 'MagVel  '
    IF( adaptNormS   .OR. saveNormS   )  WRITE (u_variable_names(nnms), u_variable_names_fmt) 'NormS  '
    IF( (adaptGradY   .OR. saveGradY) .AND. Nspec > 1 ) THEN
       DO l=1,Nspecm
          WRITE (specnum,'(I8)') l
          WRITE (u_variable_names(ngdy(l)), u_variable_names_fmt) TRIM('GradY_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF

    IF (imask_obstacle) WRITE (u_variable_names(nmsk), u_variable_names_fmt) 'Mask  '
    IF ( saveUcvt) WRITE (u_variable_names(ncvtU), u_variable_names_fmt) 'ConvectZone  '
    IF ( saveQcrit) WRITE (u_variable_names(nQcrit), u_variable_names_fmt) 'Q_criterion  '
    IF ( saveQ_k) WRITE (u_variable_names(nQk), u_variable_names_fmt) 'SUMdq_k  '



    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !
    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    IF (adaptden) n_var_adapt(nden,:)                  = .TRUE.
    IF (adaptvel) n_var_adapt(nvel(1):nvel(dim),:)     = .TRUE.
    IF (adapteng) n_var_adapt(neng,:)                  = .TRUE.
    IF (adaptspc) n_var_adapt(nspc(1):nspc(Nspecm),:) = .TRUE.
    IF (adaptprs) n_var_adapt(nprs,:)                  = .TRUE.

    IF (adapttmp) n_var_adapt(nton,:)                  = .TRUE.
    IF (adaptvelonly) n_var_adapt(nvel(1):nvel(dim),:)     = .FALSE.
    IF (adaptvelonly) n_var_adapt(nvon(1):nvon(dim),:)     = .TRUE.
    IF (adaptspconly .AND. Nspec > 1) n_var_adapt(nspc(1):nspc(Nspecm),:) = .FALSE.
    IF (adaptspconly .AND. Nspec > 1) n_var_adapt(nson(1):nson(Nspecm),:) = .TRUE.

    !IF (savebuoys) n_var_adapt(ndpx,:)    = .TRUE.
    IF (adaptbuoy) n_var_adapt(nboy,:)    = .TRUE.

    !4extra - adapt
    IF( adaptMagVort ) n_var_adapt(nmvt,:)                  = .TRUE.
    IF( adaptComVort ) n_var_adapt(ncvt(1):ncvt(3),:)       = .TRUE.
    IF( adaptMagVel  ) n_var_adapt(nmvl,:)                  = .TRUE.
    IF( adaptNormS   ) n_var_adapt(nnms,:)                  = .TRUE.
    IF( adaptGradY .AND. Nspec > 1 ) n_var_adapt(ngdy(1):ngdy(Nspecm),:) = .TRUE.

    IF( imask_obstacle ) n_var_adapt(nmsk,:)                  = .TRUE.


    !--integrated variables at first time level
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:nprs,:) = .TRUE.  
    IF(conv_drho)   n_var_interpolate(ndrho,:) = .TRUE.  
    IF(imask_obstacle) n_var_interpolate(nmsk,:) = .TRUE.

    IF (adapttmp) n_var_interpolate(nton,:)                  = .TRUE.
    IF (adaptvelonly) n_var_interpolate(nvon(1):nvon(dim),:)     = .TRUE.
    IF (adaptspconly .AND. Nspec > 1) n_var_interpolate(nson(1):nson(Nspecm),:) = .TRUE.

    IF (savebuoys) n_var_interpolate(ndpx,:)    = .TRUE.
    IF (savebuoys) n_var_interpolate(nboy,:)    = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_interpolate(nmvt,:)                   = .TRUE.
    IF( saveComVort ) n_var_interpolate(ncvt(1):ncvt(3),:)        = .TRUE.
    IF( saveMagVel  ) n_var_interpolate(nmvl,:)                   = .TRUE.
    IF( saveNormS   ) n_var_interpolate(nnms,:)                   = .TRUE.
    IF( saveGradY .AND. Nspec > 1 ) n_var_interpolate(ngdy(1):ngdy(Nspecm),:)  = .TRUE.
    IF( imask_obstacle    ) n_var_interpolate(nmsk,:)    = .TRUE.
    IF( saveUcvt    ) n_var_interpolate(ncvtU,:)    = .TRUE.
    IF( saveQcrit    ) n_var_interpolate(nQcrit,:)    = .TRUE.
    IF( saveQ_k      ) n_var_interpolate(nQk,:)    = .TRUE.

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:nprs) = .TRUE. ! save all for restarting code
!    IF(hypermodel .NE. 0) n_var_save(nprs+1) = .TRUE.

    IF (adapttmp) n_var_save(nton) = .TRUE.
    IF (savebuoys) n_var_save(ndpx)    = .TRUE.
    IF (savebuoys) n_var_save(nboy)    = .TRUE.
    IF (savepardom)  n_var_save(ndom)  = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_save(nmvt)     = .TRUE.
    IF( saveComVort ) n_var_save(ncvt(1):ncvt(3))  = .TRUE.
    IF( saveMagVel  ) n_var_save(nmvl)     = .TRUE.
    IF( saveNormS   ) n_var_save(nnms)     = .TRUE.
    IF( saveGradY .AND. Nspec > 1) n_var_save(ngdy(1):ngdy(Nspecm)) = .TRUE.
    IF( imask_obstacle    ) n_var_save(nmsk)    = .TRUE.
    IF( saveUcvt    ) n_var_save(ncvtU)    = .TRUE.
    IF( saveQcrit    ) n_var_save(nQcrit)    = .TRUE.
    IF( saveQ_k      ) n_var_save(nQk)    = .TRUE.

    n_var_req_restart = n_var_save !does not require hyperbolic module viscosity for restart
    


    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array if we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr
 
   
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(nden) = .TRUE.
!       n_var_hyper(neng) = .TRUE.
       n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(nden) = .TRUE.
!       n_var_hyper_active(neng) = .TRUE.
       n_var_hyper_active = .TRUE.

    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 

       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF

    !Use variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    CALL user_setup_pde__VT

   IF(compressible_SCALES)  CALL SGS_compressible_setup (1)

  END SUBROUTINE  user_setup_pde


  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u          - array to fill in the exact solution
  ! nlocal       - number of active wavelets   
  ! ne_local        - total number of equations
  ! t          - time of current time step 
  ! l_n_var_exact_soln_index - index into the elements of u for which we need to 
  !                            find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, l, ie, ii, k
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr) :: u_max, u_min, v_max, v_min, w_max, w_min
    REAL (pr), DIMENSION(nlocal,1) :: forcing
    !REAL (pr), DIMENSION(nlocal) :: p
    REAL (pr), DIMENSION(nlocal) :: x_rndm
    REAL (pr), DIMENSION(nlocal,2) :: loc_support, Dloc_support

    REAL (pr) :: Re_tau, r_max, PI,nwlt_total,v_mean
    REAL (pr) :: fourier_coeff1, fourier_coeff2,fourier_coeff3,L_x, L_y, L_z, x_mid, y_mid, z_mid
    REAL (pr) :: a_rndm, b_rndm, c_rndm
    REAL (pr) :: y_pos, width
    REAL (pr), DIMENSION(nlocal) :: u_r
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed

    IF(par_rank ==0) PRINT *, 'XLimits', xyzlimits(1,1), xyzlimits(2,1)
    IF(par_rank ==0) PRINT *, 'YLimits', xyzlimits(1,2), xyzlimits(2,2)
    IF(par_rank ==0 .AND. dim ==3) PRINT *, 'ZLimits', xyzlimits(1,3), xyzlimits(2,3)


  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
  ELSE IF (IC_restart_mode .EQ. 0) THEN
     u(:,1:n_integrated)    = 0.0_pr

     !Set Density
     u(:,nden)              = 1.0_pr

     !Set Background Momentum
     DO i=1,dim
        u(:,nvel(i)) = 0.0_pr
     END DO

     IF(imask_obstacle) THEN
        u(:,nvel(1))    = 1.0_pr*(1.0_pr-penal)    !constant flow in x-direction
        u(:,nvel(2))    = 0.05_pr*penal   !slight perturbation to help trip vortex shedding
     ELSE
        u(:,nvel(1))    = 1.0_pr*SIN(x(:,2))    !constant flow in x-direction
        u(:,nvel(2))    = 0.0_pr   !slight perturbation to help trip vortex shedding
     END IF

     IF(j_lev==j_mx)CALL diffsmooth (u(:,nvel(1)),nlocal,1,1,01,0,0.75_pr,0.08_pr,3.0_pr,-2,j_lev,1,.FALSE.)
     IF(j_lev==j_mx)CALL diffsmooth (u(:,nvel(2)),nlocal,1,1,01,0,0.75_pr,0.08_pr,3.0_pr,-2,j_lev,1,.FALSE.)

     !Set Energy for constant temperature
     u(:,neng)              = 0.5_pr*SUM(u(:,nvel(1:dim))**2.0_pr,DIM=2) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst
     !u(:,neng)              =
     !u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*((1.5_pr-1.0_pr)/(xyzlimits(1,2)-xyzlimits(2,2))*(x(:,2)-xyzlimits(1,2))+1.5_pr    )  ! temperature differential
     !u(:,neng)              = 0.5_pr*u(:,nvel(1))**2.0_pr/u(:,nden) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst  !couette flow
      !add acoustic perturbation
    ! u(:,nden) = 1.0_pr +1.0e-3_pr*EXP( -LOG(2.0_pr) * ((x(:,1))**2.0_pr + SUM(x(:,2:dim)**2.0_pr,DIM=2)) / 0.004_pr )! gaussian centered on x,y = 0
    ! u(:,neng)              = u(:,neng) + 1.0e-3_pr*EXP( -LOG(2.0_pr) * ((x(:,1))**2.0_pr + SUM(x(:,2:dim)**2.0_pr,DIM=2)) / 0.004_pr )/(MW_in(Nspec)-1.0_pr)
     !Set species
     IF (Nspec>1) u(:,nspc(1)) = 0.0_pr


             
     !Modify ICs for steady mean flow
     !u(:,nvel(1))       = 1.0_pr
     !u(:,neng)              = u(:,nvel(1))**2.0_pr/(2.0_pr*u(:,nden)) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst

     



  END IF


  IF(ALLOCATED(bndvals)) DEALLOCATE(bndvals)
  ALLOCATE(bndvals(ne_local,dim*2))  !integrated variables,number of boundaries

  bndvals(:,:)                  =  0.0_pr 
  bndvals(nden,:)               =  1.0_pr
  bndvals(nvel(1):nvel(dim),:)  =  0.0_pr
  bndvals(nvel(1),:)            =  1.0_pr
  bndvals(neng,:)               =  0.5_pr*SUM(bndvals(nvel(1):nvel(dim),:)**2.0_pr,DIM=1)+bndvals(nden,:)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst


  !PRINT *, 'bndvals DEN', bndvals(nden,:)
  !PRINT *, 'bndvals XMom', bndvals(nvel(1),:)
  !PRINT *, 'bndvals YMom', bndvals(nvel(2),:)
  !PRINT *, 'bndvals ENG', bndvals(neng,:)
!  bndvals(neng,:)               =  0.5_pr+bndvals(nden,:)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec))*Tconst
  
  !variable thresholding
  IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
       CALL user_initial_conditions__VT(u, nlocal, ne_local)!, t_local, scl, scl_fltwt, iter)

  IF(compressible_SCALES) THEN 
     CALL SGS_compressible_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt)
     IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) bndvals(n_var_compressible_K,:) = ksgs_bc_ic
   END IF

END SUBROUTINE user_initial_conditions

SUBROUTINE dpdx (pderiv,nlocal,Yloc,meth,myjl,split)
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pderiv
    REAL (pr), DIMENSION (nlocal,MAX(Nspecm,1)), INTENT(IN) :: Yloc
    INTEGER, INTENT(IN) :: meth, myjl
    LOGICAL, INTENT(IN) :: split
    INTEGER :: i
    REAL (pr), DIMENSION (nlocal,dim) :: du
    REAL (pr), DIMENSION (nlocal,dim) :: d2u



    IF (split) THEN 
       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, MOD(meth,2)+BIASING_BACKWARD, 10, 1, 1, 1)
       d2u(:,1) = du(:,1)
       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, MOD(meth,2)+BIASING_FORWARD , 10, 1, 1, 1)
       IF (stepsplit) THEN
          d2u(:,2) = 1.0_pr
          d2u(:,2) = (SIGN(d2u(:,2), Yloc(:,1) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u(:,2) = (1.0_pr - SUM(Yloc(:,1:Nspecm),DIM=2))/MW_in(Nspec)  !Y_Nspec/W_Nspec
          DO i=1,Nspecm
             d2u(:,2) = d2u(:,2) + Yloc(:,i)/MW_in(i)  !Y_l/W_l
          END DO
          d2u(:,2) = Yloc(:,1)/MW_in(1)/d2u(:,2)  !X_1
          d2u(:,2) = (d2u(:,2)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       d2u(:,2) = MIN(1.0_pr,MAX(0.0_pr,d2u(:,2)))
       pderiv(:) = d2u(:,2)*d2u(:,1) + (1.0_pr - d2u(:,2))*du(:,1)
    ELSE
       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, meth, 10, 1, 1, 1)
       pderiv(:) = du(:,1)
    END IF
  END SUBROUTINE dpdx

  SUBROUTINE dpdx_diag (pd_diag,nlocal,Yloc,meth,myjl,split)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pd_diag
    REAL (pr), DIMENSION (nlocal,MAX(Nspecm,1)), INTENT(IN) :: Yloc
    INTEGER, INTENT(IN) :: meth, myjl
    LOGICAL, INTENT(IN) :: split
    INTEGER :: i
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    IF (split) THEN 
       CALL c_diff_diag(du_diag, d2u_diag, myjl, nlocal, MOD(meth,2)+BIASING_BACKWARD, MOD(meth,2)+BIASING_FORWARD, 10) 
       pd_diag(:) = du_diag(:,1)
       CALL c_diff_diag(du_diag, d2u_diag, myjl, nlocal, MOD(meth,2)+BIASING_FORWARD, MOD(meth,2)+BIASING_BACKWARD, 10)   
       IF (stepsplit) THEN
          d2u_diag(:,2) = 1.0_pr
          d2u_diag(:,2) = (SIGN(d2u_diag(:,2), Yloc(:,1) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u_diag(:,2) = (1.0_pr - SUM(Yloc(:,1:Nspecm),DIM=2))/MW_in(Nspec)
          DO i=1,Nspecm
             d2u_diag(:,2) = d2u_diag(:,2) + Yloc(:,i)/MW_in(i)
          END DO
          d2u_diag(:,2)=Yloc(:,1)/MW_in(1)/d2u_diag(:,2)  !X
          d2u_diag(:,2)=(d2u_diag(:,2)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       d2u_diag(:,2) = MIN(1.0_pr,MAX(0.0_pr,d2u_diag(:,2)))
       pd_diag(:) = d2u_diag(:,2)*pd_diag(:) + (1.0_pr - d2u_diag(:,2))*du_diag(:,1)
    ELSE
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 2*methpd+meth, 2*methpd+meth, 10)   !dp/dx done using methpd 
       pd_diag(:) = du_diag(:,1)
    END IF
  END SUBROUTINE dpdx_diag


  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal      - number of active points
  ! ne_local       - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! xO
  ! y0
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !shift markers for BC implementation
    denshift  = nlocal*(nden-1)
    DO i = 1,dim
       velshift(i) = nlocal*(nvel(i)-1)
    END DO
    eshift    = nlocal*(neng-1)




    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
!!$    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(1) == -1  ) THEN  !Left  - Full
                   IF(ie == nden) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  
                   ELSE IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - 0.5_pr*u(denshift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !variable thresholding if Evolution eps is used, penalization generally uses interpolation
    IF ( do_Adp_Eps_Spatial_Evol ) &
    CALL VT_algebraic_BC (Lu, u, du, nlocal, ne_local, jlev, meth)
    IF(compressible_SCALES)THEN 
       CALL SGS_compressible_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    END IF

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases

    denshift = nlocal*(nden-1)



    !if Neuman BC are used, need to call 
!!$    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(1) == -1  ) THEN 
                 
                   IF(ie == nden) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !varibale thresholding for evolution eps
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC_diag (Lu_diag, du, nlocal, ne_local, jlev, meth) 
    IF(compressible_SCALES)THEN 
       CALL SGS_compressible_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    END IF

  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift, denshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  
    REAL (pr) :: p_bc

    p_bc = 1.0_pr  !pressure defined for outflow boundary conditions

    denshift=nlocal*(nden-1)

    

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(1) == -1  ) THEN              
                   IF(ie == nden) THEN
                      rhs(shift+iloc(1:nloc)) = 1.0_pr 
                   ELSE IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 1.0_pr 
                   ELSE IF(ie > nvel(1) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                     rhs(shift+iloc(1:nloc)) = 0.0_pr  !define temp in alg
                     ! rhs(shift+iloc(1:nloc)) = 0.5_pr + (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr !ebraic BC
                     !PRINT *, 0.5_pr + (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr !ebraic BC
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !variable thresholding for evolution eps
    IF ( do_Adp_Eps_Spatial_Evol ) &
         CALL VT_algebraic_BC_rhs(rhs, ne_local, nlocal, jlev) 

    IF(compressible_SCALES)THEN 
       CALL SGS_compressible_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    END IF

  END SUBROUTINE user_algebraic_BC_rhs



  SUBROUTINE user_convectzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE

    !SUBROUTINE only for single species flow
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u  !derivatives of native variables
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    !REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

     mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
     mymeth_backward = mymeth + BIASING_BACKWARD
     mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)


    IF(diffBC) THEN  
        buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
        DO i=1,dim
           vTemp(1:mynloc,i) = buffzone(1:mynloc) 
        END DO
     
        CALL shift_by(vTemp, v_for, mynloc, 1)
        v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, mynloc, -1)
        v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   

          !convective zone terms
          IF(cnvtBC) THEN  !ERIC: adjust sign for upwinding inflow/outflow
             IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
                DO j = 1,dim
      !!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                   myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                        - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )  ) &
                        + bigU(:,2*j)      * 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )  )     )*buffU0
                END DO
             ELSE   !use central differencing
                DO j = 1,dim
      !!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                   myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                        - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j) 
                END DO
             END IF
          END IF
          IF(diffBC) THEN !include diffusion in Freund Zone 
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      myrhs_loc(shift+iloc(1:nloc)) = myrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*buff_visc&
                           *MAX(delta_Jmx/Ma,1.0_pr)*(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )  
                   END DO
                END IF
             END DO
          END IF
       END DO


  
       
        
        
  END SUBROUTINE user_convectzone_BC_rhs 

  SUBROUTINE user_convectzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


     mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
     mymeth_backward = mymeth + BIASING_BACKWARD
     mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)
  

    IF(diffBC) THEN  
        buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       
        DO i=1,dim
           vTemp(1:mynloc,i) = buffzone(1:mynloc) 
        END DO
     
        CALL shift_by(vTemp, v_for, mynloc, 1)
        v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, mynloc, -1)
        v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF


       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   

          !convective zone terms
          IF(cnvtBC) THEN
             IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
                DO j = 1,dim
                   Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                         - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   )    &
                         + bigU(:,2*j)*  0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))-1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j)) +1.0_pr )   )  )*buffU0 
                END DO
             ELSE
                DO j = 1,dim
!!$          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                   Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                         - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j)   
                END DO
             END IF 
          END IF  

          IF(diffBC) THEN !include diffusion in Freund Zone 
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      Dmyrhs_loc(shift+iloc(1:nloc)) = Dmyrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc&
                           *MAX(delta_Jmx/Ma,1.0_pr)*(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )
                   END DO
                END IF
             END DO
          END IF
       END DO


  END SUBROUTINE user_convectzone_BC_Drhs 



  SUBROUTINE user_convectzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, du_diag_localF, du_diag_localB, d2u_diag_local
    INTEGER :: ie, i,j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

     mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
     mymeth_backward = mymeth + BIASING_BACKWARD
     mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC)) CALL c_diff_diag(du_diag_local, d2u_diag_local, myjl, mynloc, mymeth_central, mymeth, 10)
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_diag(du_diag_localF, d2u_diag_local, myjl, mynloc, mymeth_forward, mymeth_forward, 10)
       CALL c_diff_diag(du_diag_localB, d2u_diag_local, myjl, mynloc, mymeth_backward, mymeth_backward, 10)
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)

  
    IF(diffBC) THEN  
        buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
        DO i=1,dim
           vTemp(1:mynloc,i) = buffzone(1:mynloc)
        END DO
     
        CALL shift_by(vTemp, v_for, mynloc, 1)
        v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, mynloc, -1)
        v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF




    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       !convective zone terms
       IF(cnvtBC) THEN
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                   - ( - bigU(:,2*j-1)* 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   ) &
                   + bigU(:,2*j)      * 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )   )   )*buffU0
             END DO
          ELSE
             DO j = 1,dim
!!$                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du_diag_local(:,1)
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                      - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du_diag_local(:,j) 
             END DO
          END IF
       END IF
       IF(diffBC) THEN
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   Drhs_diag_local(shift+iloc(1:nloc)) = Drhs_diag_local(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc &
                        *MAX(delta_Jmx/Ma,1.0_pr)*(v_for(iloc(1:nloc),i)*du_diag_localF(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diag_localB(iloc(1:nloc),i) )
                END DO
             END IF
          END DO
       END IF
    END DO
  END SUBROUTINE user_convectzone_BC_Drhs_diag 

  SUBROUTINE user_bufferfunc_eric (bigU, mynloc, buffd,locpoly)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc,2*dim), INTENT(INOUT) :: bigU
    REAL (pr), DIMENSION (5), INTENT(IN) :: buffd
    LOGICAL, INTENT(IN) :: locpoly

    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU2
    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr) :: slope, offset
    REAL (pr) :: delta_Jmx 
    REAL (pr) :: penal_obs 

!    penal_obs = 0.0_pr 
!    IF(imask_obstacle) penal_obs = 1.0_pr    !ERIC: ? 
    bigU(:,:)=0.0_pr
    bigU2(:,:)=0.0_pr
    delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
!Establish buffer functions for each direction - boundary order for bigU: xmin, xmax, ymin, ymax, zmin, zmax

    !slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(buff_thick) !same algorithm as for volume penalization
    DO j = 1,dim
       IF(ABS(buff_thick(2*j-1)) .LE. delta_Jmx/2.0_pr ) THEN
          bigU(:,2*j-1) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j-1)) 
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j-1) = MAX(0.5_pr - 10.0_pr**-1.85_pr - 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(1,j) + offset) )) , 0.0_pr )
       END IF
       IF(ABS(buff_thick(2*j)) .LE. delta_Jmx/2.0_pr ) THEN
          bigU(:,2*j) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j))  
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j) = MAX(0.5_pr - 10.0_pr**-1.85_pr + 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(2,j) - offset) )) , 0.0_pr )
       END IF
    END DO


  END SUBROUTINE user_bufferfunc_eric 


  SUBROUTINE user_bndfunc (bndonly, mynloc, myjl)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc, myjl
    REAL (pr), DIMENSION (mynloc), INTENT(INOUT) :: bndonly
    INTEGER :: i
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    bndonly(:) = 0.0_pr
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                bndonly(iloc(1:nloc)) = 1.0_pr
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_bndfunc 

  SUBROUTINE user_flxfunc (flxfunc, mynloc, myjl)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc, myjl
    REAL (pr), DIMENSION (dim,mynloc,dim), INTENT(INOUT) :: flxfunc
    REAL (pr), DIMENSION (mynloc) :: myflxfunc
    INTEGER :: i,j
       CALL user_bndfunc(myflxfunc, mynloc, myjl)  !puts 1.0 on boundaries, 0.0 elsewhere 
       DO j=1,dim
          DO i=1,dim
             !IF ((i.ne.j) .AND. (MIN(i,j).eq.1)) THEN
             IF ((i.ne.j) .AND. (j.eq.1)) THEN
          
                   flxfunc(i,:,j) = 1.0_pr - myflxfunc(:)
             ELSE
                flxfunc(i,:,j) = 1.0_pr
             END IF
          END DO
       END DO
  END SUBROUTINE user_flxfunc



  FUNCTION user_chi (nlocal, t_local)
    USE parallel
    USE threedobject
    IMPLICIT NONE
    INTEGER,          INTENT (IN) :: nlocal
    REAL (pr),        INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    REAL (pr), DIMENSION (nlocal) :: dist_loc
    REAL(pr), DIMENSION(nlocal,1) :: forcing
    REAL(pr) :: smooth_coeff

    user_chi = 0.0_pr
    IF(read_geometry) THEN
       CALL CADtest(nlocal,.FALSE.,user_chi)
    ELSE


       CALL user_dist (nlocal, t, DISTANCE=dist_loc)   !distance function from main code
       !PRINT *, MAXVAL(dist_loc),MINVAL(dist_loc)
       WHERE (dist_loc .GE. 0 )
          user_chi = 1.0_pr
       END WHERE
       
    END IF
    
!!$square obstacle
!!$   user_chi = 0.5_pr*(tanh((x(:,1)-0.4_pr))-tanh((x(:,1)-0.6_pr))) &
!!$              * 0.5_pr*(tanh((x(:,2)-0.4_pr))-tanh((x(:,2)-0.6_pr))) 


  END FUNCTION user_chi

  SUBROUTINE user_bufferzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL user_bufferfunc_eric(bigU, mynloc, buffbfd, polybuff)

!!$    stri=1
!!$    stpi=myne_loc
!!$    IF (pBrink) THEN
!!$       stri=neng
!!$       stpi=neng
!!$    END IF

    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   
          myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*((bigU(:,2*j)+bigU(:,2*j-1))*ulc(:,ie)-bigU(:,2*j-1)*bndvals(ie,2*j-1)-bigU(:,2*j)*bndvals(ie,2*j)) 
       END DO
    END DO



  END SUBROUTINE user_bufferzone_BC_rhs 

  SUBROUTINE user_bufferzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL user_bufferfunc_eric(bigU, mynloc, buffbfd, polybuff)

!!$    stri=1
!!$    stpi=myne_loc
!!$    IF (pBrink) THEN
!!$       stri=neng
!!$       stpi=neng
!!$    END IF
    DO j = 1,dim
       DO ie = 1,myne_loc
          shift = (ie-1)*mynloc   
          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - buffSig*(bigU(:,2*j)+bigU(:,2*j-1))*ulc(:,ie)
       END DO
    END DO

  END SUBROUTINE user_bufferzone_BC_Drhs 

  SUBROUTINE user_bufferzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL user_bufferfunc_eric(bigU, mynloc, buffbfd, polybuff)

!!$    stri=1
!!$    stpi=myne_loc
!!$    IF (pBrink) THEN
!!$       stri=neng
!!$       stpi=neng
!!$    END IF

    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   
          Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - buffSig*(bigU(:,2*j)+bigU(:,2*j-1))
       END DO
    END DO
  END SUBROUTINE user_bufferzone_BC_Drhs_diag 

  SUBROUTINE internal_rhs (int_rhs,u_integrated,doBC,addingon)
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, idim, ie, shift,  tempintd, jshift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: dudum, d2udum
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: duC, d2uC,duF, d2uF,duB, d2uB,du_upwind, d2u_upwind    !forward and backwards differencing ERIC: apply to derivatives in interior domain
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: usej
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,3) :: props

    REAL (pr) , DIMENSION(ng) :: dist_loc
    REAL (pr) , DIMENSION(ng,dim) :: obs_norm
    REAL (pr) , DIMENSION(ng) :: visc_loc
    REAL (pr) :: min_h
    REAL (pr) , DIMENSION(2,ng,dim) :: bias_mask
    INTEGER :: meth_central,meth_backward,meth_forward

    REAL (pr) :: diff_max,diff_min


    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))

    int_rhs = 0.0_pr
    IF (Nspec>1) THEN
       DO l = 1,Nspecm
          v(:,dim+1+l) = u_integrated(:,nspc(l))/u_integrated(:,nden)
       END DO
    END IF
    p(:) = 1.0_pr
    IF (Nspec>1)  p(:) = (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))  !Y_Nspec
    props(:,1) = p(:)*cp_in(Nspec) !cp_Nspec
    props(:,2) = p(:)/MW_in(Nspec)/Ma**2.0_pr !R_Nspec
    DO l=1,Nspecm
       props(:,1) = props(:,1) + v(:,dim+1+l)*cp_in(l) !cp
       props(:,2) = props(:,2) + v(:,dim+1+l)/MW_in(l)/Ma**2.0_pr !R
    END DO
    p(:) = (u_integrated(:,neng)-0.5_pr*SUM(u_integrated(:,nvel(1):nvel(dim))**2,DIM=2)/u_integrated(:,nden))/(props(:,1)/props(:,2)-1.0_pr)  !pressure
    v(:,dim+1) = p(:)/props(:,2)/u_integrated(:,nden)  !Temperature

    DO i = 1, dim
       v(:,i) = u_integrated(:,nvel(i)) / u_integrated(:,nden) ! u_i
    END DO

    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    DO j = 1+doBC, dim  !iterate across dimensions
       jshift=ne*(j-1)
       F(:,nden+jshift) = F(:,nden+jshift) + u_integrated(:,nvel(j)) ! rho*u_j
       DO i = 1, dim
          F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) + u_integrated(:,nvel(i))*v(:,j) ! rho*u_i*u_j
       END DO
       F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + p(:) ! rho*u_i^2+p
       F(:,neng+jshift) = F(:,neng+jshift) + ( u_integrated(:,neng) + p(:) )*v(:,j) ! (rho*e+p)*u_j
       DO l=1,Nspecm
          F(:,nspc(l)+jshift) = F(:,nspc(l)+jshift) + v(:,dim+1+l)*u_integrated(:,nvel(j)) ! rho*Y*u_j
       END DO  
    END DO
    IF ((doBC .eq. 0) .AND. ((methpd .ne. 0) .OR. splitFBpress )) THEN  !IF doBC>0, these terms are done inside LODI subroutines,  ******problem location?
          F(:,nvel(1)) = F(:,nvel(1)) - p(:)
          F(:,neng)    = F(:,neng)    - p(:)*v(:,1)  
    END IF



    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 

       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth_central, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j

       IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
          CALL c_diff_fast(v, duB(1:dim+Nspec,:,:), d2uB(1:dim+Nspec,:,:), j_lev, ng, meth_backward, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
          CALL c_diff_fast(v, duF(1:dim+Nspec,:,:), d2uF(1:dim+Nspec,:,:), j_lev, ng, meth_forward, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
          CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code

          DO i = 1,dim
             DO j = 1,dim +Nspec
                du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
                d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
                du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) )*obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
             END DO
          END DO

          !Create biased region
!!$          DO i = 1,dim+Nspec
!!$             DO idim = 1,dim
!!$                du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$             END DO
!!$          END DO
       END IF



       p(:)=1.0_pr
       IF (Nspec>1) p(:)=p(:)-SUM(v(:,dim+2:dim+Nspec),DIM=2)
       !props(:,1)=p(:)*mu_in(Nspec)  !mu_Nspec
       props(:,1)=p(:)*mu_in(Nspec) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)  !mu_Nspec - dynamic viscosity
       !props(:,2)=p(:)*kk_in(Nspec)  !kk_Nspec
       props(:,2)=p(:)*kk_in(Nspec) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)   !kk_Nspec
       props(:,3)=p(:)*bD_in(Nspec)  !bD_Nspec
       IF (Nspec>1) THEN
          DO l=1,Nspecm
             props(:,1)=props(:,1)+v(:,dim+1+l)*mu_in(l) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)  !mu
             props(:,2)=props(:,2)+v(:,dim+1+l)*kk_in(l) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)  !kk
             props(:,3)=props(:,3)+v(:,dim+1+l)*bD_in(l)  !bD
          END DO
       END IF
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       
          d2u(:,:,:) = 1.0_pr
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re  
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:) * d2u(j,:,j)  !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) )*v(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re 
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j) - props(:,2)*du(dim+1,:,j) * d2u(2,:,j)  
                                                                                  !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                F(:,neng+jshift) =  F(:,neng+jshift) - u_integrated(:,nden)*cp_in(l)*v(:,dim+1)*props(:,3)*du(dim+1+l,:,j) * d2u(2,:,j)
             END DO
             F(:,neng+jshift) =  F(:,neng+jshift) +  u_integrated(:,nden)*cp_in(Nspec)*v(:,dim+1)*props(:,3)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1) * d2u(2,:,j)
             DO l=1,Nspecm
                F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - u_integrated(:,nden)*props(:,3)*du(dim+1+l,:,j) * d2u(2,:,j)
             END DO
          END IF
       END DO
    END IF
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
            int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - u_integrated(:,nvel(j))*gr_in(Nspec*j)
      END DO
    END IF
    tempintd=ne*dim

    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth_central, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
    
    IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
       CALL c_diff_fast(F(:,1:tempintd), duB(1:tempintd,:,:), d2uB(1:tempintd,:,:), j_lev, ng, meth_backward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL c_diff_fast(F(:,1:tempintd), duF(1:tempintd,:,:), d2uF(1:tempintd,:,:), j_lev, ng, meth_forward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code
!
       DO i = 1,dim
          DO j = 1,tempintd
             du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
             d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
             du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) ) * obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
          END DO
       END DO
       
       !Create biased region
!!$       DO i = 1,tempintd
!!$          DO idim = 1,dim
!!$             du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$          END DO
!!$       END DO
    END IF
    
    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng


          !IF (obstacle == .TRUE. .AND. (i == nden .OR. i == neng)) THEN  !add brinkman term to the continuity equation
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j 
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(Nspec*j)*u_integrated(:,nden)
       END IF
    END DO
 
    
    !cv_loc = 
    CALL SGS_compressible_rhs (int_rhs, u_integrated, props(:,1), 1.0_pr/MW_in(Nspec)/Ma**2.0_pr  , (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr), 1.0_pr/Ma  , meth)

  END SUBROUTINE internal_rhs

  SUBROUTINE internal_Drhs (int_Drhs, u_p, u_prev, meth,doBC,addingon)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, idim, ie, shift,  vshift, jshift, tempintd
    REAL (pr), DIMENSION (ne*(dim+Nspec),ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne*(dim+Nspec),ng,dim) :: dudum, d2udum
    REAL (pr), DIMENSION (ne*(dim+Nspec),ng,dim) :: duC, d2uC,duF, d2uF,duB, d2uB,du_upwind, d2u_upwind    !forward and backwards differencing
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,(dim+Nspec)*2) :: v_prev ! velocity components + temperature
    REAL (pr), DIMENSION (ng) :: p, p_prev
    REAL (pr), DIMENSION (ng,3) :: props, props_prev

    REAL (pr) , DIMENSION(ng) :: dist_loc
    REAL (pr) , DIMENSION(ng,dim) :: obs_norm
    REAL (pr) :: min_h
    REAL (pr) , DIMENSION(ng) :: visc_loc
    INTEGER :: meth_central,meth_backward,meth_forward
    REAL (pr) :: diff_max,diff_min
    REAL (pr) , DIMENSION(2,ng,dim) :: bias_mask


    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))




    int_Drhs = 0.0_pr
    vshift = dim+Nspec
    DO l=1,Nspecm
       v_prev(:,dim+1+l) = u_prev(:,nspc(l))/u_prev(:,nden)
       v_prev(:,vshift+dim+1+l) = u_p(:,nspc(l))/u_prev(:,nden) - u_prev(:,nspc(l))*u_p(:,nden)/u_prev(:,nden)**2
    END DO
    p_prev(:) = 1.0_pr
    p(:) = 0.0_pr
    IF (Nspec>1) p_prev(:) = (p_prev(:)-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))  !Y0_Nspec
    IF (Nspec>1) p(:)      =           -SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)  !Y'_Nspec
    props_prev(:,1) = p_prev(:)*cp_in(Nspec) !cp0_Nspec
    props_prev(:,2) = p_prev(:)/MW_in(Nspec)/Ma**2.0_pr !R0_Nspec
    props(:,1)      = p(:)*cp_in(Nspec) !cp'_Nspec
    props(:,2)      = p(:)/MW_in(Nspec)/Ma**2.0_pr !R'_Nspec
    DO l=1,Nspecm
       props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*cp_in(l) !cp0
       props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)/MW_in(l)/Ma**2.0_pr !R0
       props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*cp_in(l) !cp'
       props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)/MW_in(l)/2.0_pr !R'
    END DO
    p_prev(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden))/(props_prev(:,1)/props_prev(:,2)-1.0_pr)  !pressure
    p(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden)) * (props_prev(:,1)*props(:,2)-props(:,1)*props_prev(:,2)) / (props_prev(:,1)-props_prev(:,2))**2 + &
           (u_p(:,neng)+0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden)**2*u_p(:,nden)-SUM(u_prev(:,nvel(1):nvel(dim))*u_p(:,nvel(1):nvel(dim)),DIM=2)/u_prev(:,nden)) /  &
             (props_prev(:,1)/props_prev(:,2)-1.0_pr) 
    v_prev(:,dim+1) = p_prev(:)/props_prev(:,2)/u_prev(:,nden)  !Temperature
    v_prev(:,vshift+dim+1) = (p(:)-p_prev(:)*(props(:,2)/props_prev(:,2)+u_p(:,nden)/u_prev(:,nden)))/props_prev(:,2)/u_prev(:,nden)  !Temperature 
    
    DO i = 1, dim
       v_prev(:,i) = u_prev(:,nvel(i)) / u_prev(:,nden) ! u_i
       v_prev(:,vshift+i) = u_p(:,nvel(i))/u_prev(:,nden) - u_prev(:,nvel(i))*u_p(:,nden)/u_prev(:,nden)**2  !u_i
    END DO
 
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    DO j = 1+doBC, dim
       jshift=ne*(j-1)
       F(:,nden+jshift) = F(:,nden+jshift) + u_p(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) + u_prev(:,nvel(i))*v_prev(:,vshift+j) + u_p(:,nvel(i))*v_prev(:,j)
       END DO
       F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng+jshift) = F(:,neng+jshift) + (u_p(:,neng) + p(:))*v_prev(:,j) + (u_prev(:,neng) + p_prev(:))*v_prev(:,vshift+j)  ! ((e+p)*u_j)'
       DO l=1,Nspecm
          F(:,nspc(l)+jshift) = F(:,nspc(l)+jshift) + v_prev(:,vshift+dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u_p(:,nvel(j))
       END DO
    END DO

    IF (doBC .ne. 0) THEN  !Missing term from LODI assumps... gamma=constant
       shift = (neng-1)*ng
       props_prev(:,3)=props_prev(:,1)/props_prev(:,2)  !gamma/(gamma-1)0
       CALL c_diff_fast(props_prev(:,3), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  !d(gamma/(gamma-1))/dx
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*(v_prev(:,1)*p(:)+v_prev(:,vshift+1)*p_prev(:)) !pu*d(gamma/(gamma-1))/dx
       props(:,3)=((props(:,1)*props_prev(:,2)-props_prev(:,1)*props(:,2))/props_prev(:,2)**2) !gamma/(gamma-1)'
       CALL c_diff_fast(props(:,3), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  !d(gamma/(gamma-1))/dx
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*v_prev(:,1)*p_prev(:) !pu*d(gamma/(gamma-1))/dx
    END IF

    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       tempintd = 2*vshift

       CALL c_diff_fast(v_prev(:,:), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth_central, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j

       IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
          CALL c_diff_fast(v_prev(:,:), duB(1:tempintd,:,:), d2uB(1:tempintd,:,:), j_lev, ng, meth_backward, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
          CALL c_diff_fast(v_prev(:,:), duF(1:tempintd,:,:), d2uF(1:tempintd,:,:), j_lev, ng, meth_forward, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
          
          CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code
          
          DO i = 1,dim
             DO j = 1,tempintd
                du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
                d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
                du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) )*obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
             END DO
          END DO
          
          !Create biased region
!!$       DO i = 1,tempintd
!!$          DO idim = 1,dim
!!$             du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$          END DO
!!$       END DO
       END IF
    
       p_prev(:) = 1.0_pr
       p(:) = 0.0_pr
       IF (Nspec>1) p_prev(:) = (p_prev(:)-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))  !Y0_Nspec
       IF (Nspec>1) p(:)      =           -SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)  !Y'_Nspec
       !props_prev(:,1) = p_prev(:)*mu_in(Nspec)  !mu0_Nspec
       props_prev(:,1) = p_prev(:)*mu_in(Nspec) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !mu_Nspec - variable viscosity
       !props_prev(:,2) = p_prev(:)*kk_in(Nspec)  !kk0_Nspec
       props_prev(:,2) = p_prev(:)*kk_in(Nspec) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !kk0_Nspec
       props_prev(:,3) = p_prev(:)*bD_in(Nspec)  !bD0_Nspec
       !props(:,1)      = p(:)*mu_in(Nspec)  !mu'_Nspec
       props(:,1)      = p_prev(:)*mu_in(Nspec) * ((1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr) !mu'_Nspec !ERIC: double check for accuracy
       !props(:,2)      = p(:)*kk_in(Nspec)  !kk'_Nspec
       props(:,2)      = p_prev(:)*kk_in(Nspec)   * ((1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr) !kk'_Nspec
       props(:,3)      = p(:)*bD_in(Nspec)  !bD'_Nspec
       DO l=1,Nspecm
          props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*mu_in(l) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !mu0
          props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)*kk_in(l) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !kk0
          props_prev(:,3) = props_prev(:,3) + v_prev(:,dim+1+l)*bD_in(l)  !bD0
          props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*mu_in(l) * (1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr  !mu'
          props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)*kk_in(l) * (1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr  !kk'
          props(:,3)      = props(:,3)      + v_prev(:,vshift+dim+1+l)*bD_in(l)  !bD'
       END DO
       p(:) = du(vshift+1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(vshift+i,:,i) !du'_i/dx_i
       END DO

          d2u(:,:,:) = 1.0_pr
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) )*v_prev(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:)*v_prev(:,j) * d2u(j,:,j) - props_prev(:,2)*du(vshift+dim+1,:,j) * d2u(2,:,j)  
                                                                                             !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspecm
             F(:,neng+jshift) =  F(:,neng+jshift) - u_prev(:,nden)*cp_in(l)*v_prev(:,dim+1)*props_prev(:,3)*du(vshift+dim+1+l,:,j) * d2u(2,:,j)
          END DO
          IF (Nspec>1) F(:,neng+jshift) =  F(:,neng+jshift) +  u_prev(:,nden)*cp_in(Nspec)*v_prev(:,dim+1)*props_prev(:,3)*SUM(du(vshift+dim+2:vshift+dim+Nspec,:,j),DIM=1) * d2u(2,:,j)
          DO l=1,Nspecm
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - u_prev(:,nden)*props_prev(:,3)*du(vshift+dim+1+l,:,j) * d2u(2,:,j)
          END DO
       END DO

       p_prev(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p_prev(:) = p_prev(:) + du(i,:,i) !du0_i/dx_i
       END DO
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p_prev(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - ( du(i,:,j)+du(j,:,i) )*(v_prev(:,i)*props(:,1)+v_prev(:,vshift+i)*props_prev(:,1)) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*p_prev(:)*(v_prev(:,j)*props(:,1)+v_prev(:,vshift+j)*props_prev(:,1)) * d2u(j,:,j) - props(:,2)*du(dim+1,:,j) * d2u(2,:,j)  
                                                                                             !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspecm
             F(:,neng+jshift) =  F(:,neng+jshift) - cp_in(l)*du(dim+1+l,:,j) * &
                             ( u_p(:,nden)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,nden)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) ) * d2u(2,:,j)
          END DO
          IF (Nspec>1) F(:,neng+jshift) =  F(:,neng+jshift) +  cp_in(Nspec)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1) * &
                             ( u_p(:,nden)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,nden)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) ) * d2u(2,:,j)
          DO l=1,Nspecm
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - (u_p(:,nden)*props_prev(:,3)+u_prev(:,nden)*props(:,3))*du(dim+1+l,:,j) * d2u(2,:,j)
          END DO
       END DO
    END IF
    IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspecm
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-(v_prev(:,dim+1+l)*u_p(:,nvel(j))+v_prev(:,vshift+dim+1+l)*u_prev(:,nvel(j)))*gr_in(l+Nspec*(j-1))
         END DO
         IF (Nspec>1) THEN
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u_p(:,nvel(j))-SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)*u_prev(:,nvel(j)) )*gr_in(Nspec*j)
         ELSE
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - u_p(:,nvel(j))*gr_in(Nspec*j)
         END IF
      END DO
   END IF
    tempintd=ne*dim

    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth_central, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k

    IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
       CALL c_diff_fast(F(:,1:tempintd), duB(1:tempintd,:,:), d2uB(1:tempintd,:,:), j_lev, ng, meth_backward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL c_diff_fast(F(:,1:tempintd), duF(1:tempintd,:,:), d2uF(1:tempintd,:,:), j_lev, ng, meth_forward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code

       DO i = 1,dim
          DO j = 1,tempintd
             du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
             d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
             du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) )*obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
          END DO
       END DO
       
       !Create biased region
!!$       DO i = 1,tempintd
!!$          DO idim = 1,dim
!!$             du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$          END DO
!!$       END DO
    END IF    

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j  !continutiy set up
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspecm        
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_p(:,nspc(l))
          END DO
          IF (Nspec>1) THEN
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_p(:,nden)-SUM(u_p(:,nspc(1):nspc(Nspecm)),DIM=2))
          ELSE
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*u_p(:,nden)
          END IF
       END IF
    END DO
    
    IF(compressible_SCALES)    CALL SGS_compressible_Drhs (int_Drhs, u_p, u_prev, props(:,1), props_prev(:,1), &
                                     1.0_pr/MW_in(Nspec)/Ma**2.0_pr ,(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)  ,1.0_pr/Ma  , meth)!, du, d2u, meth)

  END SUBROUTINE internal_Drhs

  SUBROUTINE internal_Drhs_diag (int_diag,u_prev,meth,doBC,addingon)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, ll, ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag, du_diag_F, d2u_diag_F, du_diag_B, d2u_diag_B
    REAL (pr), DIMENSION (MAX(Nspec,dim),ng,dim) :: du, d2u, duB, d2uB, duF, d2uF, du_upwind, d2u_upwind
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec) :: v_prev
    REAL (pr), DIMENSION (ng, dim+1) :: T_prev  !temperature and velocity
    REAL (pr), DIMENSION (ng, dim+1) :: T_p_diag    !momentum and energy
    REAL (pr), DIMENSION (ng, dim+2) :: props_diag  !momentum and energy(x2)
    REAL (pr), DIMENSION (ng,6) :: props_prev
    REAL (pr), DIMENSION (ng) :: p_prev

    REAL (pr) , DIMENSION(ng) :: dist_loc
    REAL (pr) , DIMENSION(ng,dim) :: obs_norm
    REAL (pr) :: min_h
    INTEGER :: meth_central,meth_backward,meth_forward

    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))



    int_diag = 0.0_pr
    DO l=1,Nspecm
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y0
    END DO
    v_prev(:,Nspec)=1.0_pr
    IF (Nspec>1) v_prev(:,Nspec) = v_prev(:,Nspec)-SUM(v_prev(:,1:Nspecm),DIM=2)  !Y0_Nspec
    props_prev(:,:)=0.0_pr
    DO l=1,Nspec
       props_prev(:,1) = props_prev(:,1) + v_prev(:,l)*cp_in(l)  !cp0
       props_prev(:,2) = props_prev(:,2) + v_prev(:,l)/MW_in(l)/Ma**2.0_pr  !R0
       props_prev(:,4) = props_prev(:,1) + v_prev(:,l)*mu_in(l)  !mu0  ERIC: not set up for dynamic viscosity, not modularized
       props_prev(:,5) = props_prev(:,2) + v_prev(:,l)*kk_in(l)  !kk0
       props_prev(:,6) = props_prev(:,3) + v_prev(:,l)*bD_in(l)  !bD0
    END DO
    props_prev(:,3) = props_prev(:,1)/(props_prev(:,1)-props_prev(:,2)) !gamma0 = cp0/(cp0-R0)
   
    IF(.TRUE.) THEN !overwrite props !ERIC: correct this because energy and momentum perturbation used to calculate temperature
       p_prev(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u_prev(:,nden))/(props_prev(:,1)/props_prev(:,2)-1.0_pr)  !pressure    
       T_prev(:,1) = p_prev(:)/props_prev(:,2)/u_prev(:,nden)  !Temperature
       DO i=1,dim !momentum diag terms
          T_p_diag(:,i) =    ( u_prev(:,nvel(i))/u_prev(:,nden)) /  &
               (props_prev(:,1)/props_prev(:,2)-1.0_pr)/props_prev(:,2)/u_prev(:,nden)  
       END DO
       T_p_diag(:,dim+1) =    1.0_pr / (props_prev(:,1)/props_prev(:,2)-1.0_pr)/props_prev(:,2)/u_prev(:,nden)  !Energy diag term
       !ERIC: develop props_p coefficient for energy and momentum
       props_prev(:,4:5) = 0.0_pr
       props_diag(:,:)   = 0.0_pr
       DO l=1,Nspec
          props_prev(:,4) = props_prev(:,4) + v_prev(:,l)*mu_in(l)*(1.0_pr+S1)/(T_prev(:,1) +S1)*(T_prev(:,1))**(1.5_pr)   !mu0
          props_prev(:,5) = props_prev(:,5) + v_prev(:,l)*kk_in(l)*(1.0_pr+S1)/(T_prev(:,1) +S1)*(T_prev(:,1))**(1.5_pr)   !kk0
          !diag terms from Temperature-varying props
          DO i = 1,dim
             props_diag(:,i) = props_diag(:,i) + v_prev(:,l)*mu_in(l)* ((1.5_pr*(1.0_pr+S1)*T_prev(:,1)**0.5_pr*T_p_diag(:,i))/(T_prev(:,1)+S1) &
                  + T_prev(:,1)**1.5_pr*( -(1.0_pr+S1)*T_p_diag(:,i) )/(T_prev(:,1)+S1)**2.0_pr)  !mu', velocity
          END DO
          props_diag(:,dim+1) = props_diag(:,dim+1) + v_prev(:,l)*mu_in(l)* ((1.5_pr*(1.0_pr+S1)*T_prev(:,1)**0.5_pr*T_p_diag(:,dim+1))/(T_prev(:,1)+S1) &
               + T_prev(:,1)**1.5_pr*( -(1.0_pr+S1)*T_p_diag(:,dim+1) )/(T_prev(:,1)+S1)**2.0_pr)  !mu', energy
          props_diag(:,dim+2) = props_diag(:,dim+2) + v_prev(:,l)*kk_in(l)* ((1.5_pr*(1.0_pr+S1)*T_prev(:,1)**0.5_pr*T_p_diag(:,dim+1))/(T_prev(:,1)+S1) &
               + T_prev(:,1)**1.5_pr*( -(1.0_pr+S1)*T_p_diag(:,dim+1) )/(T_prev(:,1)+S1)**2.0_pr)  !kk', energy
       END DO
    END IF
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
    DO j = 1+doBC, dim
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = F(:,nvel(i),j) + u_prev(:,nvel(j))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + u_prev(:,nvel(j))/u_prev(:,nden)*(2.0_pr-props_prev(:,3))
       F(:,neng,j) = F(:,neng,j) + props_prev(:,3)*u_prev(:,nvel(j))/u_prev(:,nden)
       DO l=1,Nspecm
          F(:,nspc(l),j) = F(:,nspc(l),j) + u_prev(:,nvel(j))/u_prev(:,nden)
       END DO
    END DO

    IF (doBC .ne. 0) THEN  !Missing term from LODI assumps... gamma=constant
       shift = (neng-1)*ng
       CALL c_diff_fast(props_prev(:,1)/props_prev(:,2), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  !d(gamma/(gamma-1))/dx
       int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng)-du(1,:,1)*u_prev(:,nvel(1))/u_prev(:,nden)*(props_prev(:,3)-1.0_pr) !pu*d(gamma/(gamma-1))/dx
    END IF
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS .AND. NSdiag) THEN
       CALL c_diff_fast(v_prev, du(1:Nspec,:,:), d2u(1:Nspec,:,:), j_lev, ng, meth, 10, Nspec, 1, Nspec) ! dY_l/dx_j

          d2u(:,:,:) = 1.0_pr
       DO j = 1, dim
          DO l=1,Nspec
             IF (Nspec>1) F(:,neng,j) =  F(:,neng,j) - props_prev(:,6)*du(l,:,j)*cp_in(l)/(props_prev(:,1)-props_prev(:,2))*d2u(2,:,j)
          END DO 
       END DO
       DO j = 1, dim
          DO i = 1, dim
             shift=(nvel(i)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,nden)*d2u_diag(:,j) * d2u(i,:,j)
          END DO
          shift=(nvel(j)-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,nden)*d2u_diag(:,j)/3.0_pr * d2u(j,:,j)
          shift=(neng-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,5)/u_prev(:,nden)/(props_prev(:,1)-props_prev(:,2))*d2u_diag(:,j) * d2u(2,:,j)
          DO l = 1, Nspecm
             shift=(nspc(l)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) +(props_prev(:,6)*d2u_diag(:,j)+bD_in(l)*du(l,:,j)) * d2u(2,:,j)
          END DO
       END DO
    END IF
    DO j = 1, dim
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
       END DO
    END DO

    
    IF(compressible_SCALES)    CALL SGS_compressible_Drhs_diag (int_diag, u_prev, mu_in(Nspec),1.0_pr/MW_in(Nspec)/Ma**2.0_pr ,(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)  ,1.0_pr/Ma  , meth )
        
  END SUBROUTINE internal_Drhs_diag

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER, PARAMETER :: meth=1

     CALL internal_rhs(user_rhs,u_integrated,0,0)

    IF (imask_obstacle ) CALL Brinkman_rhs (user_rhs, u_integrated, .FALSE., LOW_ORDER, (cp_in(:)-1.0_pr/MW_in(:)/Ma**2.0_pr  )) !add penalization ter
    IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, LOW_ORDER) !add artificial convection to bufferzone/obstacle
    IF (buffBC) CALL user_bufferzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    !IF (imask_obstacle .AND. vp) CALL volume_penalization_rhs (user_rhs, u_integrated, ne, ng, j_lev, LOW_ORDER)
    !IF (imask_obstacle == .TRUE.) CALL Brinkman_rhs (user_rhs, u_integrated, .FALSE., HIGH_ORDER) !add penalization ter

    IF(hypermodel .NE. 0) CALL hyperbolic(u_integrated,ng,user_rhs)

  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
!!$    USE Brinkman
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL internal_Drhs(user_Drhs,u_p,u_prev,meth,0,0)

    IF (imask_obstacle) CALL Brinkman_Drhs (user_Drhs, u_p, u_prev, LOW_ORDER,(cp_in(:)-1.0_pr/MW_in(:)/Ma**2.0_pr  ))  !add penalization terms
    IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, LOW_ORDER) !add artificial convection to bufferzone/obstacle
    IF (buffBC) CALL user_bufferzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    !IF (imask_obstacle .AND. vp) CALL volume_penalization_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, LOW_ORDER)
    !IF (imask_obstacle == .TRUE.) CALL Brinkman_Drhs (user_Drhs, u_p, u_prev, HIGH_ORDER)  !add penalization terms


    IF (hypermodel .NE. 0 ) CALL hyperbolic(u_p,ng,user_Drhs)

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
!!$    USE Brinkman
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    INTEGER :: ie, shift

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

 
    CALL internal_Drhs_diag(user_Drhs_diag,u_prev,meth,0,0)

    IF (imask_obstacle) CALL Brinkman_Drhs_diag (user_Drhs_diag, u_prev, LOW_ORDER)
    IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, LOW_ORDER)
    IF (buffBC) CALL user_bufferzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    !IF (imask_obstacle .AND. vp) CALL volume_penalization_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, LOW_ORDER)
    !IF (imask_obstacle == .TRUE.) CALL Brinkman_Drhs_diag (user_Drhs_diag, meth)  !add penalization terms

    IF(hypermodel .NE. 0 ) CALL hyperbolic_diag(user_Drhs_diag, ng)


  END FUNCTION user_Drhs_diag



  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 
    !no projection for compressible flow
  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    Laplace=0.0_pr
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    Laplace_diag=0.0_pr
  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    Laplace_rhs = 0.0_pr 
  END FUNCTION Laplace_rhs

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag

    INTEGER :: i,j,k,iz,n,idim
    INTEGER :: shift,zshift
    REAL(pr) :: num_nodes_added

    REAL(pr),DIMENSION(nwlt,2+dim) :: u_FWH

    REAL(pr), DIMENSION(nwlt,dim) :: v
    REAL(pr), DIMENSION(dim,nwlt,dim) :: dv
    REAL(pr), DIMENSION(dim*2,nwlt,dim) :: du
    REAL(pr), DIMENSION(nwlt) :: Temperature,visc
    REAL(pr), DIMENSION (nwlt,dim*dim) :: u_intfield  !solutions to interpolate from
    REAL(pr), DIMENSION (dim*dim,nwlt,dim) :: du_intfield,temp  !solutions to interpolate from

    !surface integration variables
    INTEGER, DIMENSION(dim*dim) :: int_var
    INTEGER, DIMENSION(dim,surf_pts*surf_pts_z) :: nearest_ixyz
    INTEGER, DIMENSION(surf_pts*surf_pts_z) :: cproc,i_x_interpolate
    REAL (pr), DIMENSION(dim,1) :: x_temp         
    REAL(pr), DIMENSION(dim*dim,1) :: u_temp     !temporary placeholder for all processors to enter interpolation subroutine    
    

    REAL(pr), DIMENSION(dim,surf_pts*surf_pts_z) :: x_interpolate, x_interp_local
    REAL(pr), DIMENSION(dim*dim,surf_pts*surf_pts_z) :: u_interpolate,u_interp_local  !interpolated values
    REAL(pr) :: integral
    REAL(pr), DIMENSION(dim,nwlt) :: h_arr
    REAL(pr) :: hhx, hhy, hhz, area_reconstruction,pi,circ_recon
    REAL(pr), DIMENSION(2) :: F_surf, F_chi

    CHARACTER (LEN=4) :: string,string2
    CHARACTER (LEN=60) :: sformat

    REAL (pr) :: Fx, Fy
    REAL (pr), DIMENSION(dim) ::F_i
    REAL (pr), DIMENSION(1:nwlt,dim*(dim+1)/2) :: S_ij, sigma_ij
    REAL (pr), DIMENSION(nwlt)                 :: Smod
 

!!$    IF(FWHstats) THEN  
!!$       u_FWH(:,1) = u(:,nden)!density
!!$       u_FWH(:,2) = (u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/(cp_in(Nspec)/ (1/MW_in(Nspec)/Ma**2.0_pr)-1.0_pr)  !pressure, is this even real???
!!$       DO i = 1,dim
!!$          u_FWH(:,2+i) = u(:,nvel(i))/u(:,nden) !velocity
!!$       END DO
!!$       CALL FWH_stats ( u_FWH,nwlt,dim+2,FWHdt,startup_flag)
!!$    END IF



    !-------interpolate for aerodynamics------------
    
       IF (object_forces_surface .AND. startup_flag .EQ. 1  .AND. t .GE. twrite  ) THEN
          
          !get normals
          !CALL user_dist (ng, t, NORMAL=norm)
      
          !initialize
          u_interpolate(:,:) = 0.0_pr
          u_interp_local(:,:) = 0.0_pr
          pi = 2.0_pr*ASIN(1.0_pr)

          CALL get_all_local_h (h_arr)
          hhx = MINVAL(h_arr(1,:))
          hhy = MINVAL(h_arr(2,:))
          IF(dim==3)hhz = MINVAL(h_arr(3,:))
          CALL parallel_global_sum(REALMINVAL=hhx)
          CALL parallel_global_sum(REALMINVAL=hhy)
          CALL parallel_global_sum(REALMINVAL=hhz)

          !number of points in integration curve defined as a parameter
          DO iz = 1,surf_pts_z
             zshift = surf_pts*(iz-1)
             DO i = 1,surf_pts  !calculate interpolation points
                x_interpolate(1,i+zshift) = 0.5_pr*COS(pi*2.0_pr/REAL(surf_pts,pr)*i) 
                x_interpolate(2,i+zshift) = 0.5_pr*SIN(pi*2.0_pr/REAL(surf_pts,pr)*i)
                IF(dim ==3) x_interpolate(3,i+zshift) = xyzlimits(1,3)+hhz*REAL(iz-1,pr)
             END DO
          END DO

          
    
          nearest_ixyz(1,:) = CEILING((x_interpolate(1,:)-xyzlimits(1,1))/hhx)
          nearest_ixyz(2,:) = CEILING((x_interpolate(2,:)-xyzlimits(1,2))/hhy)
          IF(dim==3) nearest_ixyz(3,:) = CEILING((x_interpolate(3,:)-xyzlimits(1,3))/hhz)
          
          !Determine locally held points
          n=0
          DO i = 1,surf_pts*surf_pts_z  !same process backwards to reconstruct globally sized vectors with local values
             CALL DB_get_proc_by_coordinates( nearest_ixyz(1:dim,i), j_lev, cproc(i) )  !check proper dimension order
             IF (cproc(i).EQ.par_rank) THEN !move it to local point array for interpolation
                n=n+1
                x_interp_local(1:dim,n)=x_interpolate(1:dim,i)
             END IF
          END DO
          !print *, par_rank,'loc interp pts:',n
          
          !Reconstruction check
!!$       CALL get_indices_by_coordinate(n,nearest_ixyz(1:dim,1:n),j_lev,i_x_interpolate,0)
!!$       print *, i_x_interpolate
!!$       DO i = 1,n
!!$          if(cproc(i).eq.par_rank)PRINT *, par_rank, x(i_x_interpolate(i),: )  !check proper dimension order
!!$       END DO
         
          !calculate variables to interpolate from
          DO idim = 1,dim
             v(:,idim) = u(:,nvel(idim))/u(:,nden)
          END DO

          !Biased differencing to minimize impact of nonphysicical interior
          !region
          CALL c_diff_fast(v,dv,temp(1:dim,:,:),j_lev,nwlt,HIGH_ORDER,10,dim,1,dim)
          !CALL c_diff_fast(v,dvF,temp(1:dim,:,:),j_lev,nwlt,HIGH_ORDER+BIASING_FORWARD,10,dim,1,dim)
          
          !DO i = 1,dim
          !   DO j = 1,dim
          !      dv(j,:,i) = dvB(j,:,i)*0.5_pr*(SIGN(1.0_pr,norm(:,i))+1.0_pr)+dvF(j,:,i)*0.5_pr*(SIGN(1.0_pr,norm(:,i))-1.0_pr) 
          !   END DO
          !END DO

          Temperature = MW_in(Nspec)*Ma**2.0_pr*u(:,nprs)/u(:,nden) 
          


          !IF(dyn_visc) THEN
          IF(.TRUE.) THEN
             visc=mu_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !mu_Nspec - variable viscosity
          ELSE
             visc=mu_in(Nspec) 
          END IF
          !FULL STRESS
          u_intfield = 0.0_pr
          DO i = 1,dim
             DO j = 1,dim
                shift = (j-1)*dim+i
                u_intfield(:,shift) =visc* (dv(i,:,j) +dv(j,:,i))
                IF (i==j) THEN   
                   u_intfield(:,shift) =u_intfield(:,shift) - u(:,nprs)
                   DO k = 1,dim
                      u_intfield(:,shift) =u_intfield(:,shift)- visc*(2.0_pr/3.0_pr* dv(k,:,k))
                   END DO
                END IF
             END DO
          END DO
           !interpolate function on points
          
          !PRINT *, 'stress', MINVAL(u_intfield),MAXVAL(u_intfield)
          CALL c_diff_fast(u_intfield,du_intfield,temp,j_lev,nwlt,LOW_ORDER,10,dim*dim,1,dim*dim)
          !PRINT *, 'dustress', MINVAL(du_intfield),MAXVAL(du_intfield)
         !IF(par_rank == 0) PRINT *, 'check symmetry of sigma:',MAXVAL(ABS(u_intfield(:,1)-u_intfield(:,4))),MAXVAL(ABS(u_intfield(:,2)-u_intfield(:,3)))  
          !PRINT *,  par_rank, 'interpolateing'
         DO i=1,dim*dim
              int_var(i)=i
         END DO 
          IF (n .NE.0) THEN !interpolation points exist on local processor - adjust for proper variables
             CALL interpolate(u_intfield,du_intfield,nwlt,dim*dim,n,x_interp_local(1:dim,1:n),3,dim*dim,int_var,u_interp_local(1:dim*dim,1:n))!use better interpolating b/c of nonphysical spikes in obstacle
             ! PRINT *, par_rank,'PROC',u_interpolate  !DIAGNOSTIC
             !PRINT *, 'du_intfield', MINVAL(u_interp_local(1:dim*dim,1:n)),MAXVAL(u_interp_local(1:dim*dim,1:n))
          ELSE IF (n .EQ. 0) THEN  !need to pass a local point to interpolate because of parallel operations
             x_temp(:,1)=x(1,:)             !Seed x_tmp with a point that's on local processor
             !CALL interpolate(int_fcn,d_int_fcn,nwlt,n_var_interpolate,1,x_temp(1:dim,1:n),3,1,interp_vars(1),v_surface_loc(1:n_var_interpolate,1:n))   
             !CALL interpolate(u(:,1:dim+2),du(1:dim+2,:,:),nwlt,dim+2,1,x_surface_loc(1:dim,1:1),3,dim+2,interp_vars(1:dim+2),v_surface_loc(1:dim+2,1:1))
             !CALL interpolate(v(:,1:dim),dv(1:dim,:,:),nwlt,dim,1,x_temp(1:dim,1:1),3,dim,interp_vars(1:dim),v_surface_loc(1:dim,1:1)) !ERIC: make interpolation order a compile-time parameter
             CALL interpolate(u_intfield,du_intfield,nwlt,dim*dim,1,x_temp(1:dim,1:1),3,dim*dim,int_var,u_temp(1:dim*dim,1))!use better interpolating b/c of nonphysical spikes in obstacle
          END IF
          PRINT *, par_rank, 'interpolation complete'


          !Reconstruct in u_interpolate for global vector sum to save using processor 0
          n=0
          DO i = 1,surf_pts*surf_pts_z  !same process backwards to reconstruct globally sized vectors with local values
             IF (cproc(i).EQ.par_rank) THEN !move it to local point array for interpolation
                n=n+1
                u_interpolate(:,i)=u_interp_local(:,n)
             ELSE
                u_interpolate(:,i)=0.0_pr
             END IF
          END DO
          !PRINT *, MINVAL(u_interpolate(3,:)),MAXVAL(u_interpolate(3,:))
          !PRINT *, par_rank, 'ready for global sum'
          DO i = 1,dim*dim
               CALL parallel_vector_sum(REAL=u_interpolate(i,:),LENGTH=surf_pts*surf_pts_z) 
          END DO
          IF(par_rank==0)PRINT *, 'after sum', MINVAL(u_interpolate(3,:)),MAXVAL(u_interpolate(3,:))
          ! PRINT *, par_rank,'PROC',u_interpolate  !DIAGNOSTIC
          
          !CALCULATE COMPONENT FORCES LOCALLY
          
          !F_surf(1) = 2.0_pr*pi/REAL(surf_pts,pr)*SUM(u_interpolate(1,:)*x_interpolate(1,:))
          !F_surf(2) = 2.0_pr*pi/REAL(surf_pts,pr)*SUM(u_interpolate(1,:)*x_interpolate(2,:))
          !circ_recon = 

          !F_chi(1)  = SUM(penal/eta_b*u(:,nvel(1))/u(:,nden)*da) !is da local or global?
          !F_chi(2)  = SUM(penal/eta_b*u(:,nvel(2))/u(:,nden)*da) !is da local or global?
          !area_reconstruction = SUM(penal*da)
          
          !CALL parallel_global_sum(REAL=area_reconstruction)
          !CALL parallel_vector_sum(REAL=F_chi, LENGTH=2)
          !CALL parallel_vector_sum(REAL=u_interpolate(1,:),LENGTH=surf_pts)  !will need to repeat over n_vars
          !    IF (par_rank .EQ. 0) PRINT *, 'global',u_interpolate  !DIAGNOSTIC
          !PRINT *, par_rank, 'sum complete'
          
             !save forces
             
!!$          IF (par_rank .EQ. 0) THEN  !analyitical integration - development
!!$             integral = 0.0_pr
!!$             DO i = 1,surf_pts  
!!$                integral = integral + 3.14159/REAL(surf_pts)*(u_interpolate(1,i)+u_interpolate(1,MOD(i,surf_pts)+1))
!!$             END DO
!!$             
!!$             PRINT *, 'surface integration: Pi = ',integral
!!$          END IF
          !integral = 0.0_pr
          
!write stat files
           
          IF(par_rank .EQ. 0) THEN
               WRITE(string2,'(I4)') surf_pts*surf_pts_z+1
               sformat = '('//TRIM(ADJUSTL(string2))//'(E20.12))'
               !PRINT *, sformat
               OPEN(UNIT=330, FILE = TRIM(res_path)//TRIM(file_gen)//'surface'//'.stat', STATUS = 'UNKNOWN', form="FORMATTED") 
               DO i = 1,dim*dim
                  WRITE(330,sformat) t, u_interpolate(i,:)
               END DO 
               PRINT *, 'Aero stats (FULL STRESS)  written'   
               !WRITE(331,'(5(E20.12))') t, F_surf, F_chi
               !WRITE(332,'(2(E20.12))') t, area_reconstruction
          END IF
       END IF

       IF (object_forces_volume .AND. startup_flag .EQ. 1  .AND. t .GE. twrite  ) THEN
!volume integral
          Fx = SUM(penal/eta_b*u(:,nvel(1))*dA)
          Fy = SUM(penal/eta_b*u(:,nvel(2))*dA)
          CALL parallel_global_sum(REAL=Fx)
          CALL parallel_global_sum(REAL=Fy)
          IF(par_rank .EQ. 0) THEN
               WRITE(string2,'(I4)') 3
               sformat = '('//TRIM(ADJUSTL(string2))//'(E20.12))'
               !PRINT *, sformat
               OPEN(UNIT=331, FILE = TRIM(res_path)//TRIM(file_gen)//'volume'//'.stat', STATUS = 'UNKNOWN', form="FORMATTED") 
               WRITE(331,sformat) t, Fx, Fy
               PRINT *, 'Aero stats (Brinkman)  written'   
               !WRITE(331,'(5(E20.12))') t, F_surf, F_chi
               !WRITE(332,'(2(E20.12))') t, area_reconstruction
          END IF

       END IF
    
       IF (object_forces_divstress .AND. startup_flag .EQ. 1  ) THEN
          !Velocity Derivatives  !ERIC: for robustness, can replace this with
          !Sij subroutine
          DO idim = 1,dim
             v(:,idim) = u(:,nvel(idim))/u(:,nden)
          END DO
          CALL Sij( v, nwlt, S_ij, Smod, .TRUE.)

          !VISCOSITY
          Temperature = MW_in(Nspec)*Ma**2.0_pr*u(:,nprs)/u(:,nden)

          !IF(dyn_visc) THEN
          IF(.TRUE.) THEN
             visc=mu_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !mu_Nspec - variable viscosity
          ELSE
             visc=mu_in(Nspec)
          END IF

          !FULL Stress
          DO j = 1,dim*(dim+1)/2
             sigma_ij(:,j) = visc*S_ij(:,j)
          END DO

          DO j = 1,dim
             sigma_ij(:,j) = visc*S_ij(:,j) - u(:,nprs)
          END DO

          CALL c_diff_fast(sigma_ij(:,1:dim*(dim+1)/2),du(1:dim*(dim+1)/2,:,:),temp(1:dim,:,:),j_lev,nwlt,HIGH_ORDER,10,dim*(dim+1)/2,1,dim*(dim+1)/2)

          !Calculate forces from div
          DO i = 1,dim
             F_i(i) = SUM(du(i,:,i)*dA*penal,DIM=1)     !d/dx_i (sigma_ii)
          END DO
          IF(dim == 2) THEN
             F_i(1) = F_i(1) + SUM(du(3,:,2)*dA*penal,DIM=1)
             F_i(2) = F_i(2) + SUM(du(3,:,1)*dA*penal,DIM=1)
          ELSE IF(dim ==3) THEN
             F_i(1) = F_i(1) + SUM(du(4,:,2)*dA*penal,DIM=1) + SUM(du(5,:,3)*dA*penal,DIM=1)
             F_i(2) = F_i(2) + SUM(du(4,:,1)*dA*penal,DIM=1) + SUM(du(6,:,3)*dA*penal,DIM=1)
             F_i(3) = F_i(3) + SUM(du(5,:,1)*dA*penal,DIM=1) + SUM(du(6,:,2)*dA*penal,DIM=1)
          END IF
          DO i = 1,dim
              CALL parallel_global_sum(REAL=F_i(i))
          END DO   

          !F_i(:) = 2.0_pr*F_i(:)/Ma**2.0_pr
          F_i(:) = 2.0_pr*F_i(:)
          !PRINT Cd, Cf
          IF(par_rank ==0) THEN
             PRINT *,  'DIVSTRESS'
             PRINT *,  'C_d:', F_i(1)
             PRINT *,  'C_l:', F_i(2)
          END IF
          IF(par_rank .EQ. 0) THEN
               WRITE(string2,'(I4)') 3
               sformat = '('//TRIM(ADJUSTL(string2))//'(E20.12))'
               OPEN(UNIT=331, FILE = TRIM(res_path)//TRIM(file_gen)//'divstress'//'.stat', STATUS = 'UNKNOWN', form="FORMATTED")
               IF(dim == 2) WRITE(331,sformat) t, F_i(1), F_i(2)
               IF(dim == 3)  WRITE(331,sformat) t, F_i(1), F_i(2), F_i(3)
               PRINT *, 'Aero stats (Brinkman)  written'
          END IF

       END IF

       IF(compressible_SCALES)     CALL SGS_compressible_stats ( u ,j_mn, startup_flag)

  END SUBROUTINE user_stats

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
    !
    ! There is no obstacle in flow
    !

  END SUBROUTINE user_cal_force

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    INTEGER :: myiter
    LOGICAL :: checkit 
    REAL (pr) :: halfdomsize

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')
    call input_real ('S1',S1,'stop',' S1: Sutherland Constant S_1/T_0 (variable viscosity)')
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    call input_integer ('methpd',methpd,'stop','  methpd: meth for taking pressure derivative in time')
    call input_integer ('BCver',BCver,'stop','  BCver: version for BC')
    call input_integer ('ICver',ICver,'stop','  ICver: version for IC')


    !ERIC: Nspec hardwired to 1
    !Nspec=MAX(Nspec,1)
    Nspec=1
  
    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(pureX(1:Nspec), pureY(1:Nspec), pureR(1:Nspec), pureg(1:Nspec), puregamma(1:Nspec), YR(1:Nspec))

    call input_real ('At',At,'stop',' At: Atwood Number')
    call input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    call input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    call input_real ('buffU0',buffU0,'stop', 'buffU0: scale for convect BC')
    buffU0 = buffU0/Ma
    call input_real ('buffSig',buffSig,'stop', 'buffSig: scale for buff BC')
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')
    call input_real_vector ('buffcvd',buffcvd(1:5),5,'stop', 'buffcvd: convect zone distances')
    call input_real_vector ('buffcvf',buffcvf(1:5),5,'stop', 'buffcvf: convect zone distance fractions')
    call input_real_vector ('buffbfd',buffbfd(1:5),5,'stop', 'buffbfd: buffer zone distances')
    call input_real_vector ('buffbff',buffbff(1:5),5,'stop', 'buffbff: buffer zone distance fractions')

    IF(ALLOCATED(buff_thick)) DEALLOCATE(buff_thick)
    ALLOCATE(buff_thick(2*dim))
    call input_real_vector ('buff_thick',buff_thick(1:2*dim),2*dim,'stop',' buff_thick: thickness of freund buffer region')


    call input_real ('tempscl',tempscl,'stop', 'tempscl: scale for temperature, set < 0 for default')
    call input_real ('specscl',specscl,'stop', 'specscl: scale for species, set < 0 for default')
    call input_real ('mydt_orig',mydt_orig,'stop', 'mydt_orig: max dt for time integration... dt is only initial dt, set <0 to use dt')

    call input_logical ('GRAV',GRAV,'stop', 'GRAV: T to include body force terms, F to ingore them')
    call input_logical ('NS',NS,'stop', 'NS: T to include viscous terms (full Navier-Stokes), F for Euler Eqs')
    !ERIC: harwire Navier-Stokes
    NS = .TRUE.

    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')

    call input_logical ('adaptAt',adaptAt,'stop', 'adaptAt: T to modify At to get effectivie At = input At due to peakchange')
    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')
    call input_logical ('polybuff',polybuff,'stop', 'polybuff: T to use polynomials for buff zone BCs,  F to use tanh')
    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')
    upwind_cnvtBC = .FALSE.
    IF(cnvtBC) call input_logical ('upwind_cnvtBC',upwind_cnvtBC,'stop', 'upwind_cnvtBC: T to use upwind differencing for convection zone BCs (Freund), F to use central')
    diffBC = .FALSE.
    IF(buffBC .OR. cnvtBC) call input_logical ('diffBC',diffBC,'stop', 'diffBC: T to use diffusive zone damping BCs, F to use algebraic BCs')
    call input_real ('buff_visc',buff_visc,'stop', 'buff_visc: coefficient for diffusion in buffer zone')
    call input_logical ('polyconv',polyconv,'stop', 'polyconv: T to use polynomials for conv zone BCs,  F to use tanh')
    call input_logical ('pBrink',pBrink,'stop', 'pBrink: T to do Brinkman buffer only on pressure')
    call input_logical ('savebuoys',savebuoys,'stop', 'savebuoys: if T adds and saves dPdx and -(dPdx + rho*g)')
    call input_logical ('adaptbuoy',adaptbuoy,'stop', 'adaptbuoy: T to adapt on buoy term')
    call input_logical ('splitFBpress',splitFBpress,'stop', 'splitFBpress: to split derivs for pressure dp/dx FB/BB light/heavy')
    call input_logical ('stepsplit',stepsplit,'stop', 'stepsplit: T to do Heaviside split, F to use X')
    call input_logical ('adapttmp',adapttmp,'stop', 'adapttmp: T to adapt on temperature instead of density and pressure')
    call input_logical ('adaptvelonly',adaptvelonly,'stop', 'adaptvelonly: T to adapt on velocity instead of momentum')
    call input_logical ('adaptspconly',adaptspconly,'stop', 'adaptspconly: T to adapt on mass fraction (Y) instead of volume fraction (rhoY)')
    call input_logical ('adaptden',adaptden,'stop', 'adapt on density')
    call input_logical ('adaptvel',adaptvel,'stop', 'adapt on momentum')
    call input_logical ('adapteng',adapteng,'stop', 'adapt on energy')
    call input_logical ('adaptspc',adaptspc,'stop', 'adapt on species')
    call input_logical ('adaptprs',adaptprs,'stop', 'adapt on pressure')

    call input_logical ('savepardom',savepardom,'stop', 'savepardom: T to save parallel domain as additional var')
    call input_logical ('convcfl',convcfl,'stop', 'convcfl: T to use convective cfl, F to use acoustic cfl')
    call input_logical ('boundY',boundY,'stop', 'boundY: T to bound Y to [0,1] in user_pre/post_process')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('adaptMagVort',adaptMagVort,'stop','adaptMagVort: Adapt on the magnitude of vorticity')
    call input_logical ('adaptComVort',adaptComVort,'stop','adaptComVort: Adapt on the components of vorticity')
    call input_logical ('adaptMagVel',adaptMagVel,'stop','adaptMagVel: Adapt on the magnitude of velocity')
    call input_logical ('adaptNormS',adaptNormS,'stop', 'adaptNormS: Adapt on the L2 of Sij')
    call input_logical ('adaptGradY',adaptGradY,'stop', 'adaptGradY: Adapt on |dY/dx_i*dY/dx_i|')
    call input_logical ('saveMagVort',saveMagVort,'stop', 'saveMagVort: if T adds and saves magnitude of vorticity')
    call input_logical ('saveComVort',saveComVort,'stop', 'saveComVort: if T adds and saves components of vorticity')
    call input_logical ('saveMagVel',saveMagVel,'stop','saveMagVel: if T adds and saves magnitude of velocity')
    call input_logical ('saveNormS',saveNormS,'stop', 'saveNormS: if T adds and saves magnitude of strain rate')
    call input_logical ('saveGradY',saveGradY,'stop', 'saveGradY: if T adds and saves |dY/dx_i*dY/dx_i|')
    call input_logical ('saveUcvt',saveUcvt,'stop', 'saveUcvt: save U and damping support for Freund NRBCs to debug')
    call input_logical ('saveQcrit',saveQcrit,'stop', 'saveQcrit: save Q criterion for visualization')
    call input_logical ('saveQ_k',saveQ_k,'stop', 'saveQ_k: save turbulent heat flux gradient')
   
    FWHstats = .FALSE.
    object_forces_surface = .FALSE.
    object_forces_volume = .FALSE.
    object_forces_divstress = .FALSE.
    call input_logical ('FWHstats',FWHstats,'stop', 'FWHstats: save FWH stats for use in aeroacoustic analogy')
    call input_real ('FWHdt',FWHdt,'stop',' FWHdt: timestep for FWH variables')

    call input_logical ('object_forces_divstress',object_forces_divstress,'stop', 'calculate and save aerodynamic forces using the divergence theorum to integrate the stress over volume') 
    call input_logical ('object_forces_volume',object_forces_volume,'stop', 'calculate and save aerodynamic forces using brinkman volume integration')
    call input_logical ('object_forces_surface',object_forces_surface,'stop', 'calculate and save aerodynamic forces from interpolated surface points')
    surf_pts = 20
    call input_integer ('surf_pts',surf_pts,'stop', 'Number of surface points to use for calculating aerodynamic forces')
    surf_pts_z = 1
    IF(dim ==3) surf_pts_z =  mxyz(3)*2**(j_mx-1)



  

    IF (imask_obstacle) THEN

       call Brinkman_input
       call input_real ('upwind_norm',upwind_norm,'stop', 'Normal-averaged upwind differencing thickness outside of interface.  < 0.0 to turn off')

    END IF
 
    IF (mydt_orig < 0.0_pr) mydt_orig = dt
    IF (IC_restart_mode==1) dt_original = mydt_orig

!!$    IF (buffNe) imask_obstacle=.TRUE.


    IF (Nspec<2) adaptspc=.FALSE. 
    IF (Nspec<2) adaptspconly=.FALSE. 
    IF (Nspec<2) adaptGradY=.FALSE. 
    IF (Nspec<2) saveGradY=.FALSE. 
    IF (Nspec<2) splitFBpress=.FALSE. 
    Nspecm = Nspec - 1


    IF (adaptAt) At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))


    !ALIREZA: the body force is defined here
    gr_in(:) = 0.0_pr  !g's by species, then dimension
    !IF (GRAV) gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
    grav_coeff_hist = grav_coeff
    Re_bulk_hist = Re
    Re_tau_hist = 200.0_pr


!    MW_in(:) = 1.0_pr
    MW_in(:) = gamm(:)
!    MW_in(1) = 1.0_pr+At
    MW_in(1) = MW_in(1)+At
!    IF (Nspec>1) MW_in(2) = 1.0_pr-At
    IF (Nspec>1) MW_in(2) = MW_in(2)-At
    YR(:) = MW_in(:) / SUM(MW_in(:))
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)/Ma**2.0_pr
    gammR = SUM(cp_in(:)*YR(:))/(SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)/Ma**2.0_pr) )
    mu_in(:) = 1.0_pr/Re
!    kk_in(:) = 1.0_pr/Re/Pra*gammR/(gammR-1.0_pr)
    kk_in(:) = 1.0_pr/Re/Pra/(gammR-1.0_pr)/Ma**2.0_pr

    bD_in(:) = 1.0_pr/Re/Sc

    gammBC(:)=gamm(1)
    IF (Nspec>1) gammBC(2)=gamm(2)

!!$    Tconst = 1.0_pr/Ma**2
!!$    Pint = 1.0_pr/Ma**2

    Tconst = 1.0_pr
    Pint = 1.0_pr

     IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))

     IF (NOT(ALLOCATED(Y0top))) ALLOCATE(Y0top(1:Nspec))
     IF (NOT(ALLOCATED(Y0bot))) ALLOCATE(Y0bot(1:Nspec))
     IF (NOT(ALLOCATED(rhoYtopBC))) ALLOCATE(rhoYtopBC(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYbotBC))) ALLOCATE(rhoYbotBC(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYtop))) ALLOCATE(rhoYtop(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYbot))) ALLOCATE(rhoYbot(1:Nspecm))

     !pi=4.0_pr*ATAN(1.0_pr)
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)

    halfdomsize = (xyzlimits(2,1)-xyzlimits(1,1))/2.0_pr
   
    

    IF (buffcvd(1)<0.0_pr) THEN
       buffcvd(1)=halfdomsize*buffcvf(1)
    ELSE
       buffcvf(1)=buffcvd(1)/halfdomsize
    END IF
    IF (ANY(buffcvd(2:4)<0.0_pr)) THEN
       buffcvf(2)=MAX(0.0_pr,MIN(1.0_pr,buffcvf(2)))
       buffcvf(3)=MAX(0.0_pr,MIN(1.0_pr-buffcvf(2),buffcvf(3)))
       buffcvf(4)=MAX(0.0_pr,MIN(1.0_pr-SUM(buffcvf(2:3)),buffcvf(4)))
       buffcvf(5)=MAX(0.0_pr,    1.0_pr-SUM(buffcvf(2:4)))
       buffcvd(2:5)=buffcvf(2:5)*buffcvd(1)
    ELSE
       buffcvd(2)=MIN(buffcvd(2),buffcvd(1))
       buffcvd(3)=MIN(buffcvd(3),buffcvd(1)-buffcvd(2))
       buffcvd(4)=MIN(buffcvd(4),buffcvd(1)-SUM(buffcvd(2:3)))
       buffcvd(5)=MAX(0.0_pr  ,buffcvd(1)-SUM(buffcvd(2:4)))
       buffcvf(2:5)=buffcvd(2:5)/buffcvd(1)
    END IF
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffcvd=', buffcvd
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffcvf=', buffcvf

    IF (buffbfd(1)<0.0_pr) THEN
       buffbfd(1)=halfdomsize*buffbff(1)
    ELSE
       buffbff(1)=buffbfd(1)/halfdomsize
    END IF
    IF (ANY(buffbfd(2:4)<0.0_pr)) THEN
       buffbff(2)=MAX(0.0_pr,MIN(1.0_pr,buffbff(2)))
       buffbff(3)=MAX(0.0_pr,MIN(1.0_pr-buffbff(2),buffbff(3)))
       buffbff(4)=MAX(0.0_pr,MIN(1.0_pr-SUM(buffbff(2:3)),buffbff(4)))
       buffbff(5)=MAX(0.0_pr,    1.0_pr-SUM(buffbff(2:4)))
       buffbfd(2:5)=buffbff(2:5)*buffbfd(1)
    ELSE
       buffbfd(2)=MIN(buffbfd(2),buffbfd(1))
       buffbfd(3)=MIN(buffbfd(3),buffbfd(1)-buffbfd(2))
       buffbfd(4)=MIN(buffbfd(4),buffbfd(1)-SUM(buffbfd(2:3)))
       buffbfd(5)=MAX(0.0_pr  ,buffbfd(1)-SUM(buffbfd(2:4)))
       buffbff(2:5)=buffbfd(2:5)/buffbfd(1)
    END IF
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffbfd=', buffbfd
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffbff=', buffbff

    buffDomFrac = MIN(buffcvf(1),buffbff(1))

    IF (ALLOCATED(bndvals)) DEALLOCATE(bndvals)
    ALLOCATE(bndvals(dim+Nspec+3,2*dim))  ! 1-flow variable, 2-boundary

    !variable thresholding
    CALL user_read_input__VT

    CALL SGS_compressible_read_input

  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    USE penalization
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm,2)) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU


    REAL (pr), DIMENSION(nwlt) :: a_wall
    INTEGER :: face_type, nloc, wlt_type, k, j_df
    INTEGER :: ie, i_bnd,pts_total
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: a_total, rho_w, rho_m, volume_total, vel_bulk
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v

    !Q_k variables

    REAL (pr), DIMENSION (1:nwlt,6)        :: tau_ij
    REAL (pr), DIMENSION (1:nwlt,dim)      :: q_k 
    REAL (pr), DIMENSION (nwlt)            :: nu_t
    REAL (pr)                              :: cv_loc
    REAL (pr), DIMENSION (nwlt)            :: mu_loc, Temperature   !Possibly make global for the module once method verified
    REAL (pr), DIMENSION (dim,nwlt,dim)    :: dq, d2q    
    !INTEGER                                :: i
    !IF(flag .EQ. 1) THEN
    !Wall averaging:
    !DO i = 1,dim
    !    v(:,i) = u(:,nvel(i))/u(:,nden)
    !END DO
    !CALL c_diff_fast(v(:,1:dim), dv(1:dim,:,:), d2v(1:dim,:,:), j_lev, nwlt,meth, 10, dim, 1, dim)  !dv/dx

!   IF(MOD(it,21)==0   ) THEN
!!    a_total = 0.0_pr
!!    pts_total = 0
!!
!       Re_tau = 0.0_pr
!       rho_w = 0.0_pr
!       DO j = 1, j_mn
!          i_p_face(0) = 1
!          DO i=1,dim
!             i_p_face(i) = i_p_face(i-1)*3
!          END DO
!          DO face_type = 0, 3**dim - 1
!             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!             IF( ABS(face(2)) == 1  ) THEN  !only count full top and bottom points
!                DO wlt_type = MIN(j-1,1),2**dim-1
!                   DO j_df = j, j_lev
!                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
!                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!                         !we have the necessary index for this point
!                         !Re_tau = Re_tau + SQRT(-u(i_bnd,nden)*(dv(1,i_bnd,2)+dv(2,i_bnd,1))*SIGN(1.0_pr,x(i_bnd,2))*Re) ! sqrt(rho_w*tau_12_w*Re) SIGN accounts for wall normal                    
!                         Re_tau = Re_tau + SQRT(ABS(u(i_bnd,nden)*(dv(1,i_bnd,2)+dv(2,i_bnd,1))*Re)) ! sqrt(rho_w*tau_12_w*Re) SIGN accounts for wall normal                    
!                         rho_w = rho_w + u(i_bnd,nden) 
!                         !PRINT *, u(i_bnd,nvel(2))
!                         !PRINT *, x(i_bnd,:)
!                         pts_total = pts_total+1
!                         !AREA CHECK
!                         a_total = a_total + h(j_mn,1)*h(j_mn,3)   !y-norm area based on j_mn    
!                      END DO
!                   END DO
!                END DO
!             END IF
!          END DO
!       END DO
!
!       !Bulk averaging
!       rho_m        = SUM(u(:,nden)*dA)
!       volume_total = SUM(dA)
!       vel_bulk     = SUM(u(:,nvel(1))*dA)
!   
!       !PRINT *, 'summing on proc', par_rank
!       !sum across processors
!       CALL parallel_global_sum(REAL=Re_tau)
!       CALL parallel_global_sum(REAL=rho_w)   
!       CALL parallel_global_sum(REAL=rho_m)   
!       CALL parallel_global_sum(REAL=volume_total)   
!       CALL parallel_global_sum(REAL=vel_bulk)   
!       CALL parallel_global_sum(INTEGER=pts_total)  !equal sized area samples
!       CALL parallel_global_sum(REAL=a_total)    !area_check
!
!        !Temporal averaging
!       !wall
!       Re_tau_hist(MOD(it,100)+1)     = Re_tau/REAL(pts_total,pr)
!       rho_w    = rho_w/REAL(pts_total,pr)
!       Re_tau   = Re_tau/REAL(pts_total,pr)
!       !bulk
!       Re_bulk_hist(MOD(it,100)+1)    = vel_bulk/volume_total*Re 
!       rho_m    = rho_m/volume_total 
!
!       !grav_coeff_hist(MOD(it,1000)+1) = Re_tau**2.0_pr/Re**2.0_pr/rho_m/rho_w 
!       grav_coeff_hist(MOD(it,100)+1) = 200.0_pr**2.0_pr/Re**2.0_pr/rho_m/rho_w !with target of Re_tau = 200
!  
!       Re_bulk    = SUM(Re_bulk_hist   )/1000.0_pr
!       Re_tau     = SUM(Re_tau_hist    )/1000.0_pr
!       grav_coeff = SUM(grav_coeff_hist)/1000.0_pr
!       IF (GRAV)  gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
!
!          IF(par_rank == 0) THEN 
!              PRINT *, '**********************************************'
!              PRINT *, 'WALL PTS', pts_total,'WALL AREA', a_total
!              PRINT *, 'VOLUME', volume_total, 'RHO_M', rho_m
!              PRINT *, 'Re', Re_bulk, 'Re_tau', Re_tau
!              PRINT *, 'Grav_coeff', grav_coeff
!              PRINT *, '**********************************************'
!          END IF
!       END IF
!    END IF
    CALL user_bufferfunc_eric(bigU, nwlt, buffcvd, polyconv)
    IF(saveUcvt) u(:,ncvtU) = SUM(bigU(:,:),DIM=2)


    d2u(1,:,2) = cp_in(Nspec) 
    d2u(1,:,1) = 1.0_pr/MW_in(Nspec)/Ma**2.0_pr 
    IF (Nspec>1) d2u(1,:,2) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspecm)),DIM=2)/u(:,nden))*cp_in(Nspec)
    IF (Nspec>1) d2u(1,:,1) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspecm)),DIM=2)/u(:,nden))/MW_in(Nspec)/Ma**2.0_pr
    DO l=1,Nspecm
        d2u(1,:,2) = d2u(1,:,2) + u(:,nspc(l))/u(:,nden)*cp_in(l) !cp
        d2u(1,:,1) = d2u(1,:,1) + u(:,nspc(l))/u(:,nden)/MW_in(l)/Ma**2.0_pr !R
    END DO

    u(:,nprs) = ( u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/(d2u(1,:,2)/d2u(1,:,1)-1.0_pr)  ! p
    IF (adapttmp) u(:,nton) = u(:,nprs)/u(:,nden)/d2u(1,:,1)
    IF (adaptvelonly) THEN
       DO i=1,dim
          u(:,nvon(i)) = u(:,nvel(i))/u(:,nden)
       END DO
    END IF
    IF (adaptspconly) THEN
       DO i=1,Nspecm
          u(:,nson(i)) = u(:,nspc(i))/u(:,nden)
       END DO
    END IF
    IF (savebuoys) THEN
       u(:,ndpx) = u(:,nprs)
       DO i=1,Nspecm
          u(:,nspc(i)) = u(:,nspc(i))/u(:,nden)
       END DO
       IF (Nspec>1) THEN
          CALL dpdx (u(:,ndpx),nwlt,u(:,nspc(1):nspc(Nspecm)),2*methpd+meth,j_lev,splitFBpress)
       ELSE
          CALL dpdx (u(:,ndpx),nwlt,u(:,1),2*methpd+meth,j_lev,.FALSE.)
       END IF
       DO i=1,Nspecm
          u(:,nspc(i)) = u(:,nspc(i))*u(:,nden)
       END DO
       DO i=1,nwlt
          mygr=gr_in(Nspec)
          IF (Nspec>1) mygr=mygr*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspecm))) /u(i,nden)   ) 
          DO j=1,Nspecm
             mygr=mygr+gr_in(j)*u(i,nspc(j))   /u(i,nden)   
          END DO
          u(i,nboy) =  u(i,ndpx) + mygr*u(i,nden)
       END DO
       IF (par_rank.EQ.0 .AND. verb_level>0) PRINT *, 'MAXABS of dp/dx+rho*g:', MAXVAL(ABS(u(:,nboy)))
    END IF
    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS .OR. saveQcrit) THEN
       DO i=1,dim
          du(1,:,i) = u(:,nvel(i))/u(:,nden)
       END DO
       CALL bonusvars_vel(du(1,:,1:dim))  !4extra - call it
    END IF
    IF( adaptGradY .OR. saveGradY) THEN
       DO i=1,Nspecm
          du(1,:,i) = u(:,nspc(i))/u(:,nden)
       END DO
       CALL bonusvars_spc(du(1,:,1:Nspecm))  !4extra - call it
    END IF

       IF (modczn) THEN
          IF (t>tczn) THEN
             modczn=.FALSE.
             xyzzone(1,1) = czn_min
             xyzzone(2,1) = czn_max            
            IF (par_rank.EQ.0 .AND. verb_level>0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'FINALIZING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',xyzzone(1,1),',',xyzzone(2,1),']'
             PRINT *, 'TIME: ', t
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
          END IF
       ELSE  
          IF (tfacczn>0.0_pr .AND. itfacczn>0.0_pr .AND. t>itczn) THEN
             itczn=t_end*10.0_pr
             czn_min = xyzzone(1,1)
             czn_max = xyzzone(2,1)
             xyzzone(1,1) = -Lczn
             xyzzone(2,1) =  Lczn
             cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
             tczn = MAXVAL(ABS(xyzlimits(:,1)))/cczn*tfacczn
            IF (par_rank.EQ.0 .AND. verb_level>0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'APPLYING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
             PRINT *, 'MINIMUM WAVE SPEED: ', cczn
             PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
             PRINT *, 'TIME: ', t
             PRINT *, 'STARTING TIME FOR COORD_ZONE: ', itczn
             PRINT *, 'TIME SAFETY FACTOR: ', tfacczn
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
             IF (t<tczn) THEN
                modczn = .TRUE.
             ELSE
                IF (par_rank.EQ.0) PRINT *, '!!!TOO LATE TO START COORD_ZONE: t>tczn!!!'
             END IF
          END IF  
       END IF



       IF (savepardom) u(:,ndom) = REAL(par_rank,pr)

       IF (imask_obstacle) u(:,nmsk) = penal

       IF (saveUcvt) THEN  !12/2 - modified to carry u = x^2 function to validate surface integrals
!!$          u(:,ncvtU) = 0.0_pr
!!$          DO j = 1,dim
!!$             IF (j == ICver ) THEN
!!$                u(:,ncvtU) = u(:,ncvtU) + (bigU(:,2*j-1) + bigU(:,2*j))*buffU0
!!$             ELSE
!!$                u(:,ncvtU) = u(:,ncvtU) + (-bigU(:,2*j-1) + bigU(:,2*j))*buffU0
!!$             END IF
!!$          END DO

          !u(:,ncvtU) = x(:,1)**2
       END IF


       IF(saveQ_k) THEN
        !  IF( flag == 0) THEN
             u(:,nQk) = 0.0_pr
        !  ELSE
        !     cv_loc =(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)  
        !     Temperature = u(:,nprs)/(u(:,nprs)/MW_in(Nspec)/Ma**2.0_pr)/u(:,nden)  !Temperature
        !     mu_loc=u(:,nprs)*mu_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !mu_loc - dynamic viscosity
        !     CALL sgs_compressible_LDKM_model( u(1:nwlt,1:(dim+3)), tau_ij, q_k , nu_t, mu_loc, cv_loc ,n_integrated, nwlt )   !ERIC: verify cp_loc is proper 
        !     CALL c_diff_fast(q_k(:,1:3), dq(1:dim,:,:), d2q(1:dim,:,:), j_lev, nwlt, meth, 10, dim, 1, dim)  ! d tau_23/dx_i
        !     u(:,nQk) = 0.0_pr
        !     DO i = 1,dim
        !        u(:,nQk) = u(:,nQk) + dq(i,:,i)
        !     END DO
        !  END IF
       END IF

  END SUBROUTINE user_additional_vars

  SUBROUTINE bonusvars_vel(velvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: velvec(nwlt,dim) !velocity
    REAL (pr) :: tmp(nwlt,2*dim) !tmp for vorticity
    INTEGER :: i
    REAL (pr), DIMENSION(nwlt,2*dim) :: tmp_array
    REAL (pr), DIMENSION(nwlt,1:2) :: tmp_array2

    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       tmp = 0.0_pr
       ! Calculate the magnitude vorticity
       IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR.  saveComVort ) THEN
          CALL cal_vort (velvec, tmp(:,1:3-MOD(dim,3)), nwlt)
          IF ( adaptMagVort .OR. saveMagVort )  u(:,nmvt) = SQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
          IF ( adaptComVort .OR. saveComVort )  THEN
             DO i=1,3
                u(:,ncvt(4-i)) = tmp(:,4-i)
             END DO
          END IF
       END IF
       ! Calculate the magnitude of Sij (sqrt(SijSij) )
       ! s(:,1) = s_11
       ! s(:,2) = s_22
       ! s(:,3) = s_33
       ! s(:,4) = s_12
       ! s(:,5) = s_13
       ! s(:,6) = s_23
       tmp = 0.0_pr
       IF( adaptNormS .OR. saveNormS) THEN
          CALL Sij( velvec ,nwlt, tmp(:,1:2*dim), u(:,nnms), .TRUE. )
       END IF

       IF (saveQcrit) THEN !save Q criterion (Hunt, Wray, Moin 1988)
          CALL Sij( velvec ,nwlt, tmp_array(:,1:2*dim), tmp_array2(:,1), .TRUE. ) !Traceless
          CALL Wij( velvec, nwlt, tmp_array(:,1:dim), tmp_array2(:,2)) 
          u(:,nQcrit) = 0.5_pr*(tmp_array2(:,2)**2.0_pr - tmp_array2(:,1)**2.0_pr) !Q = 1/2(|Omga|^2-|S|^2)
       END IF

       ! Calculate the magnitude of velocity
       IF( adaptMagVel .OR. saveMagVel) THEN
          u(:,nmvl) = 0.5_pr*(SUM(velvec(:,:)**2.0_pr,DIM=2))
       END IF
    END IF
  END SUBROUTINE bonusvars_vel

  SUBROUTINE bonusvars_spc(spcvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: spcvec(nwlt,Nspecm) !species
    REAL (pr), DIMENSION(Nspecm,nwlt,dim) :: du, d2u    
    INTEGER :: i
    INTEGER, PARAMETER :: meth=1

    IF( adaptGradY .OR. saveGradY) THEN
       CALL c_diff_fast(spcvec(:,1:Nspecm), du(1:Nspecm,:,:), d2u(1:Nspecm,:,:), j_lev, nwlt,meth, 10, Nspecm, 1, Nspecm)  !dY/dx
       DO i=1,Nspecm
          u(:,ngdy(i)) = SUM(du(i,:,:)**2,DIM=2) !|dY/dx_i*dY/dx_i|
       END DO
    END IF
  END SUBROUTINE bonusvars_spc

  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.0e-12_pr
       scl   =1.0_pr
       !
       ! Calculate scl per component
       !
       mean = 0.0_pr
       IF(.TRUE.) THEN
          DO ie=1,ne_local
             IF(l_n_var_adapt(ie)) THEN
                ie_index = l_n_var_adapt_index(ie)
                IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                   tmpmax=MAXVAL ( u_loc(1:nlocal,ie_index) )
                   tmpmin=MINVAL ( u_loc(1:nlocal,ie_index) )
                   CALL parallel_global_sum(REALMAXVAL=tmpmax)
                   CALL parallel_global_sum(REALMINVAL=tmpmin)
                   mean(ie)= 0.5_pr*(tmpmax-tmpmin)
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   tmpsum=SUM( u_loc(1:nlocal,ie_index) )
                   tmpint=nlocal
                   CALL parallel_global_sum(REAL=tmpsum)
                   CALL parallel_global_sum(INTEGER=tmpint)
                   mean(ie)= tmpsum/REAL(tmpint,pr)
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   tmpsum=SUM( u_loc(1:nlocal,ie_index)*dA )
                   CALL parallel_global_sum(REAL=tmpsum)
                   mean(ie)= tmpsum/ sumdA_global 
                END IF
             END IF
          END DO
       END IF
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(ie)=SQRT(scl(ie)/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=SQRT(scl(ie)/sumdA_global)
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
        !     IF (par_rank.EQ.0) THEN
        !        WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
        !        WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
        !             ie, scl(ie), scaleCoeff(ie)
        !     END IF
          END IF
       END DO
       !
       ! take appropriate vector norm over scl(1:dim)
       IF (adaptvelonly) THEN
          IF( Scale_Meth == 1 ) THEN ! Use Linf scale
             scl(nvon(1):nvon(dim)) = MAXVAL(scl(nvon(1):nvon(dim)))
          ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
             scl(nvon(1):nvon(dim)) = SQRT(SUM(scl(nvon(1):nvon(dim))**2))
          ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
             scl(nvon(1):nvon(dim)) = SQRT(SUM(scl(nvon(1):nvon(dim))**2))
          END IF
       END IF
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          scl(nvel(1):nvel(dim)) = MAXVAL(scl(nvel(1):nvel(dim)))
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          scl(nvel(1):nvel(dim)) = SQRT(SUM(scl(nvel(1):nvel(dim))**2)) !now velocity vector length, rather than individual component
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          scl(nvel(1):nvel(dim)) = SQRT(SUM(scl(nvel(1):nvel(dim))**2)) !now velocity vector length, rather than individual component
       END IF
       !
       ! Print out new scl
       !
       IF (adapttmp .AND. tempscl>floor) scl(nton)=tempscl
       IF (adapttmp .AND. adaptvelonly .AND. ABS(tempscl)<floor) scl(nton)=scl(nvon(1))
       IF (adaptspconly .AND. specscl>0.0_pr) scl(nson(1):nson(Nspecm))=specscl
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl = scaleCoeff * scl
             IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
                WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
             END IF
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
    INTEGER                    :: i
    REAL (pr)                  :: flor
    REAL (pr), DIMENSION(nwlt,dim) :: cfl, cfl_conv, cfl_acou
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr)                  :: min_h
    REAL (pr), DIMENSION(nwlt) :: gam, sos
    INTEGER :: l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt

    IF (it>0) dt_original = mydt_orig

    use_default = .FALSE.

    flor = 1e-12_pr
    cfl_out = flor

    CALL get_all_local_h (h_arr)

    gam(:) = cp_in(Nspec)
    sos(:) = 1.0_pr/MW_in(Nspec)/Ma**2.0_pr 
    IF (Nspec>1) gam(:) = (1.0_pr-SUM(ulocal(:,nspc(1):nspc(Nspecm)),DIM=2)/ulocal(:,nden))*cp_in(Nspec) !cp_Nspec
    IF (Nspec>1) sos(:) = (1.0_pr-SUM(ulocal(:,nspc(1):nspc(Nspecm)),DIM=2)/ulocal(:,nden))/MW_in(Nspec)/Ma**2.0_pr !R_Nspec
    DO l=1,Nspecm
       gam(:) = gam(:) + ulocal(:,nspc(l))/ulocal(:,nden)*cp_in(l) !cp
       sos(:) = sos(:) + ulocal(:,nspc(l))/ulocal(:,nden)/MW_in(l)/Ma**2.0_pr !R
    END DO
    gam(:) = gam(:)/(gam(:)-sos(:))
    sos(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,neng)-0.5_pr*SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden))/ulocal(:,nden))! spd of snd = sqrt(gamma p/rho)
    maxsos = MAXVAL(sos(:))
    CALL parallel_global_sum(REALMAXVAL=maxsos)


!    maxMa = MAXVAL(    SQRT(SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden)**2)/sos(:)* SQRT(gam(:))     )
    maxMa = MAXVAL(    SQRT(SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden)**2)/sos(:))

    CALL parallel_global_sum(REALMAXVAL=maxMa)

    DO i=1,dim
       cfl(:,i)      = ( ABS(ulocal(:,nvel(i))/ulocal(:,nden))+sos(:) ) * dt/h_arr(i,:)
       cfl_conv(:,i) = ( ABS(ulocal(:,nvel(i))/ulocal(:,nden))        ) * dt/h_arr(i,:)
       cfl_acou(:,i) = (                                       sos(:) ) * dt/h_arr(i,:)
    END DO
    CFLreport = MAXVAL(cfl(:,:))
    CFLconv   = MAXVAL(cfl_conv(:,:))
    CFLacou   = MAXVAL(cfl_acou(:,:))
    CALL parallel_global_sum(REALMAXVAL=CFLreport)
    CALL parallel_global_sum(REALMAXVAL=CFLconv)
    CALL parallel_global_sum(REALMAXVAL=CFLacou)
    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))
    CALL parallel_global_sum(REALMINVAL=min_h)
    mynwlt_global = nwlt
    fullnwlt = PRODUCT(mxyz(1:dim)*2**(j_lev-1) + 1 - prd(:))
    CALL parallel_global_sum (INTEGER=mynwlt_global)
    avgnwlt = mynwlt_global/par_size 
    maxnwlt = nwlt
    minnwlt = -nwlt
    CALL parallel_global_sum(INTEGERMAXVAL=maxnwlt)
    CALL parallel_global_sum(INTEGERMAXVAL=minnwlt)
    minnwlt=-minnwlt
    MAreport = maxMa
    IF (convcfl) THEN  !use acoustic cfl for initial states when acoustics dominate
       cfl_out = MAX(cfl_out, CFLconv)
    ELSE
       cfl_out = MAX(cfl_out, CFLreport)
    END IF
    IF((time_integration_method .NE. 1) .AND. (time_integration_method .NE. 2))   cfl_out = MAX(cfl_out,dt/Re/(min_h**2.0_pr)) !viscous length/time scale
    !calculate current Re_tau

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
       PRINT *, 'max Ma = ', maxMa
       PRINT *, 'CFL    = ', cfl_out
       PRINT *, 'CFLconv= ', CFLconv, 'CFLacou= ', CFLacou
       !PRINT *, 'BL pts = ', 1.0_pr/((Re)**0.5_pr*min_h)
       !PRINT *, 'Re_tau = ', Re_tau
       !PRINT *, 'it     = ', it,             '  t       = ', t
       PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt 
       !PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
       PRINT *, 'j_mx   = ', j_mx,           '  twrite  = ', twrite
       !PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
       PRINT *, 'j_lev  = ', j_lev,          '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
       !PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
       !PRINT *, 'n_all  = ', fullnwlt,       '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
       !PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
       PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
       PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
       PRINT *, '**********************************************************'
       
    END IF
    maxMa = MIN(maxMa,1.0_pr)
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc
  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    !user_sound_speed(:) = SQRT( gamm(1)*(gamm(1)-1.0_pr)*(u(:,neng)-0.5_pr*SUM(u(:,nvel(1:dim))**2,DIM=2)/u(:,nden))) ! pressure
    !PRINT *, "c = ", MINVAL(user_sound_speed), MAXVAL(user_sound_speed), "nden = ", nden, MINVAL(u(:, nden)), MAXVAL(u(:, nden))

    gam(:) = cp_in(Nspec)
    user_sound_speed(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/u(:,nden))! spd of snd = sqrt(gamma p/rho)

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    INTEGER :: i, l
    REAL (pr), DIMENSION(nwlt) :: mu_loc, Temperature
!    REAL (pr), DIMENSION(nwlt) :: Pressure 
    REAL (pr)                  :: a0_in
    REAL (pr)                  :: tmp1, tmp2, tmp3

    IF(compressible_SCALES .AND. it > 0 ) CALL SGS_compressible_pre_process(u(:,1:n_integrated),n_integrated,nwlt)
    IF(compressible_SCALES .AND. it > 0 ) THEN 
       !calculate mu (dynamic) 
       !Pressure    = (u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/( cp_in(Nspec) /(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)-1.0_pr) 
       Temperature = u(:,nprs)/(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/u(:,nden)  !Temperature
       mu_loc      = mu_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !mu_loc - dynamic viscosity
       !Sanity check
       IF (verb_level.GT.0 ) THEN
          tmp1 = SUM(Temperature*dA)
          tmp2 = SUM(mu_loc*dA)
          tmp3 = SUM(dA)
          CALL parallel_global_sum(REAL = tmp1)
          CALL parallel_global_sum(REAL = tmp2)
          CALL parallel_global_sum(REAL = tmp3)
          IF(par_rank .EQ. 0) PRINT *, 'usr_pre_process: preparing to call sgs_compressible_model_setup and _model_force'
          IF(par_rank .EQ. 0) PRINT *, 'SANITY CHECK: nondimensional, volume-averaged TEMPERATURE/MU:', tmp1/tmp3, tmp2/tmp3
       END IF

       a0_in = 1.0_pr/Ma          !nondimensional based on freestream velocity      
       CALL sgs_compressible_model_setup( nwlt )
       CALL sgs_compressible_force ( u, nwlt, mu_loc, (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)  , a0_in, MW_in(Nspec), 1.0_pr/MW_in(Nspec)/Ma**2.0_pr )  !ERIC: double check c_v
    END IF 

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE

    IF(compressible_SCALES .AND. it > 0) CALL SGS_compressible_post_process(u(:,1:n_integrated),n_integrated,nwlt)

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    CALL user_post_process__VT(n_var_SGSD)    ! n_var_ExtraAdpt_Der    ! n_var_Epsilon   ! n_var_RSGSD         ! Cf: OPTIONAL
  END SUBROUTINE user_post_process





END MODULE user_case
