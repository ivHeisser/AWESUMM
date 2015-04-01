!* SGS Compressible Module for Navier-Stokes Equations 5/28/2013                    *
!*   - Dynamic Smagorinsky (Moin 1991) closure, least-squares approach (Lilly 1992) *
!*   - Only valid for a single species                                              *
!************************************************************************************

! IMPROVEMENTS:
! 1) Need to make deltaMij flag apply to calc of coefficients, not terms
! temselves - check deltaMij application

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
  USE sgs_util

  !ERIC: cull the variable listing once GDM routine is written
  LOGICAL :: compressible_SCALES
  REAL (pr), DIMENSION (:,:) , ALLOCATABLE :: sgs_mdl_force_cmp

  INTEGER, PUBLIC :: n_var_compressible_Ilm       ! location of Ilm  in u array
  INTEGER, PUBLIC :: n_var_compressible_Imm       ! location of Imm  in u array
  INTEGER, PUBLIC :: n_var_compressible_Ikn       ! location of Ilm  in u array
  INTEGER, PUBLIC :: n_var_compressible_Inn       ! location of Imm  in u array
  


  !INTEGER   :: SGS_TimeIntegrationType, N_SGS_TimeIntegration
  !INTEGER   :: mdl_form
  !INTEGER   :: Ceps_model                        ! 0 - fixed coefficient, 1 - dynamic Bardina-like scaling, 2 - dynamic Germano-like scaling
  !REAL (pr) :: nu                                ! kinematic viscosity (1/Re) - replaced global with local, dynamic mu passed from user_case 
  !REAL (pr) :: Cs                                ! Smagorinsky model coefficient   !ERIC: made local
  REAL (pr) :: ksgs_bc_ic                      !IC/BC scalar value for ksgs
  !REAL (pr) :: one_Pra_t                                ! Smagorinsky model coefficient
  REAL (pr), DIMENSION (:) , ALLOCATABLE   :: Cs, Pra_t, C_f, C_diss_sol  !global for implicit formulations 
  REAL (pr), DIMENSION (:) , ALLOCATABLE   :: C_diss_dilat, C_pi
  REAL (pr), DIMENSION (:) , ALLOCATABLE   :: nu_t 
  REAL (pr), DIMENSION (:,:), ALLOCATABLE  :: alpha_YBIII    ! YBIII expansion coefficient (Bedford and Yeo 1993)
  REAL (pr) :: Cs_in, Pra_t_in, C_f_in, C_diss_sol_in     !Model coefficients for set coefficients, or upper limits for dynamic
  REAL (pr) :: Ciso_in                                    ! Smagorinsky model coefficient, isotropic part
  REAL (pr) :: C_diss_dilat_in, C_pi_in  
  LOGICAL   ::  limit_C                                   ! Enforce upper limit on the magnitude of model coefficients 
  LOGICAL   ::  filt_C
  INTEGER   ::  lagrangian_avg    ! use lagrangian path averaging for Cs and Pra_t
  REAL (pr) ::  rlx_coeff    ! Relaxation coefficient timescale for lagrangian path averaging
  REAL (pr) ::  diff_coeff    ! diffusion coefficient lengthscale for lagrangian path averaging
  REAL (pr) ::  lagrange_porosity
  LOGICAL   ::  postclip_K                !clip K to positive values in post processing 
  INTEGER   :: Cs_type, Pra_t_type, C_f_type, C_diss_sol_type,C_diss_dilat_type, C_pi_type  !coefficient controls
  INTEGER   :: q_coeff_type, mdl_int_type       
  LOGICAL   ::  ksgs_initialize, lagrange_initialize 
  REAL (pr) ::  delta_L2weight
  !REAL (pr) :: LDMtheta                          ! time constant for Langrangian model
  !REAL (pr) :: CI                                ! CI, langrangian model diffusion scale coefficient
  !REAL (pr) :: C_eps_sgs, C_nu_art_k, delta_L2weight
  !REAL (pr) :: alpha_k                           ! portion of the SGS kinetic energy
  !LOGICAL   :: adaptIlm, adaptImm, adaptk, SpaceTimeAvg, deltaMij
  !LOGICAL   :: print_SGS_stats                   ! if true SGS stats will be printed
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nuI, one_t_rlx1, one_t_rlx2
  !REAL (pr), DIMENSION (:) , ALLOCATABLE :: nuK, kprod_coeff, eps_sgs
   !  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nutK ! as nu_t for turbulent diffusion in Ksgs equation (by Giuliano Oct 2011)

  REAL (pr) :: total_resolved_diss, total_sgs_diss
  REAL (pr) :: total_resolved_diss_scl, total_sgs_diss_scl
  REAL (pr) :: psgs_nobckscttr,psgs_full, psgs_scl_nobckscttr, psgs_scl_full
  REAL (pr) :: total_neg_sgs_diss,total_neg_sgs_diss_scl
  REAL (pr) :: backscatter_frac 
  REAL (pr) :: ttl_diss_sol, ttl_diss_dilat 



!------------------ GDM  --------------------------------------------------------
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
  !INTEGER :: sgsmodel_compressible   
  INTEGER, PARAMETER:: sgsmodel_compressible_none  = 0 ! 0 - none 
  INTEGER, PARAMETER:: sgsmodel_compressible_fixSM = 1 ! 1 - fixed parameter Smagorinsky (fixSM)
  !INTEGER, PARAMETER:: sgsmodel_dynSM = 2 ! 2 - local dynamic Smagorinsky model (dynSM)
  INTEGER, PARAMETER:: sgsmodel_compressible_GDM   = 2 ! 3 - global dynamic Smagorinsky (GDM), 
  !INTEGER, PARAMETER:: sgsmodel_LDM   = 4 ! 4 - Lagrangian dynamic Smagorinsky model (LDM)
  !INTEGER, PARAMETER:: sgsmodel_DSM   = 5 ! 5 - dynamic structure model (DSM), 
  !INTEGER, PARAMETER:: sgsmodel_LKM   = 6 ! 6 - localized kinetic energy based model (LKM)
  !INTEGER, PARAMETER:: sgsmodel_LDKMB = 7 ! 7 - localized dynamic(based on Bardina) kinetic energy based model (LDKMB)
  INTEGER, PARAMETER:: sgsmodel_compressible_LDKM = 3 ! 8 - localized dynamic(based on Germano) kinetic energy based model (LDKM)

  PRIVATE :: calc_sgs_production, calc_u_tau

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
       n_var_SGS = 0
       IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
            n_var_SGS = n_var_SGS + 1
       END IF
       IF(lagrangian_avg .NE. 0) THEN
            n_var_SGS = n_var_SGS + 4   ! 2 for C_s and 2 for Pra_t
       END IF
    ELSE      
       !IF(sgsmodel_compressible <= sgsmodel_GDM) mdl_form = 0 

       IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
          IF(lagrangian_avg .NE. 0) THEN
             n_var_k  = n_integrated - 4       ! location of Ksgs  in u array
          ELSE
             n_var_k  = n_integrated           ! location of Ksgs  in u array (no lagrangian averaging)
          END IF

          WRITE (u_variable_names(n_var_k), u_variable_names_fmt)   'Ksgs  '
          IF(adaptK) n_var_adapt(n_var_k ,1)  = .TRUE. !adapt on k too
          n_var_interpolate(n_var_k,:) = .TRUE. 
          IF(IC_restart_mode .LE. 1 ) THEN
              n_var_req_restart(n_var_k) = .TRUE. 
          ELSE
              n_var_req_restart(n_var_k) = .FALSE. 
          END IF
          n_var_save(n_var_k) = .TRUE. 
          IF(adaptK)scaleCoeff(n_var_k)  = 1.0_pr

       END IF

       IF(lagrangian_avg .NE. 0) THEN  ! Lagrangian averaging for C_s and Pra_t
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

       ! Spatial Adaptive Epsilon
       IF( do_Adp_Eps_Spatial ) THEN
          n_var_SCL_SGSD = n_var - 4
          n_var_SCL_RD   = n_var - 3
          n_var_SGSD = n_var - 2
          n_var_RD   = n_var - 1    ! Becasue n_var_Epsilon  is the last n_var
       ELSE IF( do_Adp_Eps_Spatial_Evol ) THEN
          n_var_SCL_SGSD = n_var - 3
          n_var_SCL_RD   = n_var - 2       
          n_var_SGSD = n_var - 1
          n_var_RD   = n_var        
       ENDIF
          
       IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN

          n_var_interpolate(n_var_SCL_SGSD,:) = .TRUE.
          n_var_interpolate(n_var_SCL_RD,:)   = .TRUE.
          n_var_interpolate(n_var_SGSD,:) = .TRUE.
          n_var_interpolate(n_var_RD,:)   = .TRUE.

          IF( saveSGSD ) THEN     
             n_var_save(n_var_SCL_SGSD) = .TRUE.
             n_var_save(n_var_SCL_RD)   = .TRUE.
             n_var_save(n_var_SGSD) = .TRUE.
             n_var_save(n_var_RD)   = .TRUE.
             WRITE (u_variable_names(n_var_SCL_SGSD), u_variable_names_fmt) 'SCL_SGSD  '
             WRITE (u_variable_names(n_var_SCL_RD),   u_variable_names_fmt) 'SCL_RD  '
             WRITE (u_variable_names(n_var_SGSD), u_variable_names_fmt) 'SGSD  '
             WRITE (u_variable_names(n_var_RD),   u_variable_names_fmt) 'RD  '
          ENDIF

       ENDIF


       IF (par_rank.EQ.0) THEN
          PRINT * ,''; PRINT * ,''
          PRINT *, 'PRINT   from   SUBROUTINE SGS_setup'
          PRINT *, '************** Setting up SGS module ****************'
          PRINT * ,' SGS Compressible module'
          PRINT *, '*****************************************************'
          PRINT *, 'n_var_SGS         = ',  n_var_SGS
          IF( (do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol) .AND. saveSGSD ) THEN
          PRINT *, 'n_var_SGSD        = ',  n_var_SGSD
          PRINT *, 'n_var_RD          = ',  n_var_RD
          PRINT *, 'n_var_SCL_SGSD    = ',  n_var_SCL_SGSD
          PRINT *, 'n_var_SCL_RD      = ',  n_var_SCL_RD
          END IF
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
       ' C_f_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient, 10 for DSM')

   call input_integer ('C_diss_sol_type',C_diss_sol_type,'stop', &
       ' C_diss_sol_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('C_diss_dilat_type',C_diss_dilat_type,'stop', &
       ' C_diss_dilat_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')

   call input_integer ('C_pi_type',C_pi_type,'stop', &
       ' C_pi_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient, 10 for YBIII')

   call input_integer ('mdl_int_type',mdl_int_type,'stop', &
       ' mdl_int_type ! 1 - 2, time integration type for SGS models: 1 - expicit, 2 - implicit dissipation, 3-implicit transport, 4- implicit')
       IF(mdl_int_type .LT. 1 .OR. mdl_int_type .GT.4) THEN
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
   
   lagrangian_avg = 0 
   IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN
      call input_logical ('adaptK',adaptK,'stop', &
           '  adaptK, Adapt on sgs kinetic energy k')
      call input_logical ('ksgs_initialize',ksgs_initialize,'stop', &
           '  ksgs_initialize: initialize K_sgs from krts')
      call input_integer ('lagrangian_avg', lagrangian_avg, 'stop', &
           ' lagrangian_avg ! use lagrangian path averaging for Cs and Pra_t (0 - off, 1 - integrated, 2 - characteristic, explicit integration)')
      IF(lagrangian_avg < 0 .OR. lagrangian_avg > 2 ) THEN 
         IF(par_rank .EQ. 0) PRINT *, 'ERROR: unknown flag - lagrangian_avg = ', lagrangian_avg 
         STOP
      END IF
   END IF
   IF(lagrangian_avg .NE. 0) THEN 
      call input_logical ('lagrange_initialize',lagrange_initialize,'stop', &
           '  lagrangian_initialize: initialize lagrangian averaged terms')

      call input_real ('rlx_coeff',rlx_coeff,'stop', &
          ' rlx_coeff ! relaxation time scale coefficient for lagrangian path averaging')

      call input_real ('diff_coeff',diff_coeff,'stop', &
          ' diff_coeff ! diffusive length scale coefficient for lagrangian path averaging')

      call input_real ('lagrange_porosity',lagrange_porosity,'stop', &
          ' lagrange_porosity ! porosity to be used for brinkman obstacles and lagrangian averaging') 
    END IF


   ! Spatial Adaptive Epsilon
   !************** variables specific to Spatial Adaptive Epsilon           **************
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
      saveSGSD = .FALSE. !default
      call input_logical ('saveSGSD', saveSGSD, 'default', '  saveSGSD, Adapt on sgs kinetic energy k')
    ENDIF
   

  END SUBROUTINE  SGS_compressible_read_input





  SUBROUTINE SGS_compressible_initial_conditions (u_in, nlocal, ne_local, cv_loc, t_local, scl, scl_fltwt)
    USE parallel
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u_in
    !REAL (pr), DIMENSION (nlocal),          INTENT (IN)    :: mu_loc
    REAL (pr),                              INTENT (IN)    :: cv_loc 
    REAL (pr)                                              :: scl(1:n_var),scl_fltwt
    REAL (pr),                              INTENT (IN)    :: t_local
    IF(par_rank ==0) PRINT *, 'SGS ICs'
    ksgs_bc_ic = 1.0e-8_pr



    ! Initialize in SGS_compressible_force, similar to sgs_incompressible

   !Initial conditions are conserved variables in user case
    ! Initialize scalars if we are starting from a file, but this is not a restart from a restart file.
    !IF( ( sgsmodel_compressible == sgsmodel_compressible_LDKM ) .AND. ((IC_restart_mode .EQ. 0) .OR. (ksgs_initialize))) THEN
    !   IF(par_rank .EQ. 0 ) PRINT *, 'Ksgs initialized' 
    !   u_in(:,n_var_k) = u_in(:,1)*ksgs_bc_ic    !ensure same as BC's
    !END IF

    !IF( ( sgsmodel_compressible == sgsmodel_compressible_LDKM ) .AND. (lagrangian_avg .EQ. 1) .AND. ((IC_restart_mode .EQ. 0) .OR. (lagrange_initialize))) THEN
    !   IF(par_rank .EQ. 0 ) PRINT *, 'Lagrangian averaging terms initialized' 
    !   u_in(:,n_var_compressible_Ilm) = 0.0_pr 
    !   u_in(:,n_var_compressible_Imm) = 0.0_pr 
    !   u_in(:,n_var_compressible_Ikn) = 0.0_pr 
    !   u_in(:,n_var_compressible_Inn) = 0.0_pr 
    !   CALL GM_terms_LDKM(u_in, cv_loc, ne_local, nlocal, & 
    !      u_in(:,n_var_compressible_Ilm), u_in(:,n_var_compressible_Imm), u_in(:,n_var_compressible_Ikn), u_in(:,n_var_compressible_Inn))! order T_LM, T_MM, T_KN, T_NN  
    !END IF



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

  END SUBROUTINE SGS_compressible_algebraic_BC_rhs


  SUBROUTINE SGS_compressible_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in, gamma_in, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    REAL (pr),                        INTENT(IN)    :: R_nondim, cv_loc, a0_in,gamma_in
    INTEGER,                          INTENT(IN)    :: meth

    REAL (pr)         :: tmp1, tmp2, shift
    !REAL (pr), DIMENSION (ng,1)                   :: k_sgs
    !REAL (pr), DIMENSION (ng,dim)                 :: F
    !REAL (pr), DIMENSION (dim,ng,dim)             :: du, d2u
    !INTEGER            :: ie, shift, i, j


    ! ERIC: better separation of implicit/explicit, probably move method 2 to be
    ! completely within sgs_explicit, and make helper functions for diss terms
    IF(mdl_int_type .LE. 2 .OR. (sgsmodel_compressible .GE. sgsmodel_compressible_fixSM .AND. sgsmodel_compressible .LE. sgsmodel_compressible_GDM) ) &
           ! implicit convective diffusion for k
           CALL SGS_explicit_rhs (user_rhs, u_integrated, mu_loc, meth )
    IF(mdl_int_type .GE. 2 .AND. mdl_int_type .LE. 3 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_implicit_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in,gamma_in, meth )!, du, d2u)
    IF(mdl_int_type .EQ. 4 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_full_implicit_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in,gamma_in, meth )!, du, d2u)
    IF(lagrangian_avg .EQ. 1) CALL SGS_lagrangian_rhs (user_rhs, u_integrated, meth )


    shift=((n_var_k)-1)*ng
    tmp1 = REAL(COUNT( ( user_rhs(shift+1:shift+ng)   .LT. 0.0_pr) .AND. (u_integrated(:,n_var_k) .LT. 0.0_pr)    ), pr)
    tmp2 = ng
    CALL parallel_global_sum(REAL=tmp1)
    CALL parallel_global_sum(REAL=tmp2)
    IF(par_rank .EQ. 0) PRINT *, "KSGS RHS < 0 and KSGS< 0", tmp1/tmp2



  END SUBROUTINE SGS_compressible_rhs




 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_compressible_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in, gamma_in, meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u_p, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    REAL (pr),                          INTENT(IN)    :: R_nondim, cv_loc, a0_in, gamma_in

    !REAL (pr), DIMENSION (ng,2)                   :: k_sgs
    !REAL (pr), DIMENSION (ng,dim)                 :: F
    !REAL (pr), DIMENSION (dim,ng,dim)             :: du, d2u
    INTEGER,                            INTENT(IN)    :: meth
    !INTEGER :: ie, shift, j


    IF(mdl_int_type .LE. 2 .OR. (sgsmodel_compressible .GE. sgsmodel_compressible_fixSM .AND. sgsmodel_compressible .LE. sgsmodel_compressible_GDM) ) &
           CALL SGS_explicit_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, meth)!, du, d2u, meth)
    IF(mdl_int_type .GE. 2 .AND. mdl_int_type .LE. 3 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_implicit_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in,gamma_in, meth)!, du, d2u, meth)
    IF(mdl_int_type .EQ. 4 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_full_implicit_Drhs (user_Drhs, u_p, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in,gamma_in, meth)!, du, d2u, meth)
    IF(lagrangian_avg .EQ. 1) CALL SGS_lagrangian_Drhs (user_Drhs, u_p, u_prev,  meth)

  END SUBROUTINE SGS_compressible_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_compressible_Drhs_diag (user_Drhs_diag, u_prev, mu_const,R_nondim, cv_loc, a0_in,gamma_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    REAL (pr),                         INTENT(IN)    :: R_nondim, cv_loc,a0_in,gamma_in
    INTEGER,                            INTENT (IN)  :: meth
    !REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag

    !INTEGER :: shift, ie, j 


    IF(mdl_int_type .LE. 2 .OR. (sgsmodel_compressible .GE. sgsmodel_compressible_fixSM .AND. sgsmodel_compressible .LE. sgsmodel_compressible_GDM) ) &
           CALL SGS_explicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const ,meth)!, du, d2u, meth)
    IF(mdl_int_type .GE. 2 .AND. mdl_int_type .LE. 3 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_implicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const , R_nondim, cv_loc, a0_in, gamma_in,meth)!, du, d2u, meth)
    IF(mdl_int_type .EQ. 4 .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) &
           CALL SGS_full_implicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const , R_nondim, cv_loc, a0_in, gamma_in,meth)!, du, d2u, meth)
    IF(lagrangian_avg .EQ. 1) CALL SGS_lagrangian_Drhs_diag (user_Drhs_diag, u_prev ,meth)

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
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,ie)    !ERIC: change sign convention to match sgs_incompressible
    END DO
    
    !ERIC: Moin indicates -Cv dq/dx, while Mahesh includes Cp in definition of q_k
    !ERIC: Is nondimensionalization needed here?  Especially examining temperature derivative
    !ERIC: Is additional forcing necessary for Smagorinsky?
    shift=((dim+2)-1)*ng
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,dim+2)   !Energy

    IF( sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN

       !-------Implicitly solved terms on K equation ------
       k_sgs(:,1) = u_integrated(:,n_var_k)/u_integrated(:,1)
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
       shift=(n_var_k-1)*ng   !KSGS
       DO j = 1,dim   !nondimensionalization accounted for by passed mu_loc
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(j,:,j)     !  -F_j  [ -d/dx_j(rho*k*u_j)  +d/dx_j(mu dk/dx_j) ]     implicit terms
       END DO

       !ERIC: check nondimensionalization for forcing terms, attempted to include in calculation of sgs_mdl_force_cmp
       !KSGS forcing integrated explicitly
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,n_var_k)  ! ERIC: double check sign and index of sgs forcing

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
       k_sgs(:,1) = u(:,n_var_k)/u_prev(:,1) - u_prev(:,n_var_k)*u(:,1)/u_prev(:,1)**2    !perturbation
       k_sgs(:,2) = u_prev(:,n_var_k)/u_prev(:,1)                                                      !prev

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
       shift=(n_var_k-1)*ng   !KSGS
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
       !               + mu_const*d2u_diag(:,j)*u_prev(:,n_var_k)/u_prev(:,1)
       !END DO

       shift=(n_var_k-1)*ng   !KSGS
       DO j = 1,dim
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
                      - du_diag(:,j)*u_prev(:,n_var_k)/u_prev(:,1)*u_prev(:,1+j) &
                      + mu_const*d2u_diag(:,j)*u_prev(:,n_var_k)/u_prev(:,1)
       END DO

    END IF

  END SUBROUTINE SGS_explicit_Drhs_diag





  !ERIC: sgs_mdl_force_cmp variable orderings have changed! update _rhs, _Drhs, _Drhs_diag
  SUBROUTINE SGS_implicit_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in,gamma_in, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    REAL (pr),                        INTENT(IN)    :: R_nondim, cv_loc, a0_in,gamma_in
    INTEGER,                          INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,dim*(dim+2))           :: F  !fluxes
    REAL (pr), DIMENSION (dim*(dim+2),ng,dim)       :: dF, d2F
    REAL (pr), DIMENSION (dim+3,ng,dim)             :: du, d2u
    REAL (pr), DIMENSION (6,ng,dim)                 :: dtau, d2tau
    INTEGER            :: ie, idim, shift, jshift, e_mod, i, j, k
    REAL (pr), DIMENSION (ng,ne)                    :: user_rhs_terms

    REAL (pr)                               :: tmp1, tmp2
    REAL (pr), DIMENSION (ng,dim+3)         ::  v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (1:ng)             :: tmp_array 
    REAL (pr), DIMENSION (1:ng,1:6)         :: tau_ij, s_ij, s_ij_traceless, tau_over_rho
    REAL (pr), DIMENSION (1:ng,1:dim)       :: div_tau 
    REAL (pr), DIMENSION (1:ng,dim)         :: u_tau, q_k, f_correlation
    REAL (pr), DIMENSION (1:ng)             :: diss_sol, diss_dilat, sgs_production, p_dilatation 

    !ERIC: to optimize, roll deltaMij solely into the calculation of
    !coefficients
     IF(par_rank .EQ. 0)  PRINT *, ''
     IF(par_rank .EQ. 0)  PRINT *, 'IMPLICIT TERMS'
    user_rhs_terms(:,:) = 0.0_pr

    IF (verb_level .GT. 0) THEN !verify coefficients
       CALL disp_extrema('min/max( Cs           ):implicit_rhs = ', MINVAL(Cs),           MAXVAL(Cs)          )
       CALL disp_extrema('min/max( nu_t         ):implicit_rhs = ', MINVAL(nu_t),         MAXVAL(nu_t)        )
       CALL disp_extrema('min/max( Pra_t        ):implicit_rhs = ', MINVAL(Pra_t),        MAXVAL(Pra_t)       )
       CALL disp_extrema('min/max( C_diss_sol   ):implicit_rhs = ', MINVAL(C_diss_sol),   MAXVAL(C_diss_sol)  )
       CALL disp_extrema('min/max( C_diss_dilat ):implicit_rhs = ', MINVAL(C_diss_dilat), MAXVAL(C_diss_dilat))
       CALL disp_extrema('min/max( C_pi         ):implicit_rhs = ', MINVAL(C_pi),         MAXVAL(C_pi)        )
       CALL disp_extrema('min/max( C_f          ):implicit_rhs = ', MINVAL(C_f),          MAXVAL(C_f)         )
    END IF

    !Solanoidal dissipation
    diss_sol = C_diss_sol*MAX(0.0_pr,u_integrated(:,n_var_k))**1.5_pr/SQRT(u_integrated(:,1))
    IF(deltaMij) diss_sol = diss_sol/delta(:)
    ttl_diss_sol = SUM(diss_sol)
    CALL parallel_global_sum( REAL=ttl_diss_sol )

    !Dilatational dissipation
    diss_dilat = C_diss_dilat*2.0_pr/a0_in**2.0_pr*MAX(0.0_pr,u_integrated(:,n_var_k))**2.5_pr/u_integrated(:,1)**1.5_pr
    IF(deltaMij) diss_dilat = diss_dilat/delta(:)
    ttl_diss_dilat = SUM(diss_dilat)
    CALL parallel_global_sum( REAL=ttl_diss_dilat )

    IF (verb_level .GT. 0) THEN
       CALL disp_extrema('min/max( diss_sol   ):implicit_rhs = ', MINVAL(diss_sol),   MAXVAL(diss_sol)  )  
       CALL disp_extrema('min/max( diss_dilat ):implicit_rhs = ', MINVAL(diss_dilat), MAXVAL(diss_dilat))  
    END IF

    IF(mdl_int_type .GE. 3 .AND.  mdl_int_type .LE. 4 ) THEN   !do model terms implicitly
       !calculate native quantities
       DO i = 1,dim
          v(:,i) = u_integrated(:,i+1)/u_integrated(:,1)  !compute velocity
       END DO

       v(:,1+dim) = (u_integrated(:,5) - 0.5_pr*SUM(u_integrated(:,2:4)**2.0_pr,DIM=2)/u_integrated(:,1)) /cv_loc /u_integrated(:,1) !Temperature
       v(:,2+dim) = R_nondim*u_integrated(:,1)*v(:,1+dim)                     !Pressure
       v(:,3+dim) = MAX(0.0_pr,u_integrated(:,n_var_k))/u_integrated(:,1)    !ksgs
       CALL c_diff_fast(v(:,1:dim+3), du(1:dim+3,:,:), d2u(1:dim+3,:,:), j_lev, ng, meth, 10, dim+3, 1, dim+3)  


       !Calculate tau_ij, local
       !******************************
       !CALL Sij( v(1:ng,1:dim) ,ng, s_ij(:,1:6), tmp_array, .FALSE. )
       k = 0
       DO i = 1, dim
          s_ij(:,i)      = du(i,:,i) ! s_ii
          DO j = i+1, dim
             k= k + 1
             s_ij(:,dim+k)      = 0.5_pr * ( du(i,:,j) + du(j,:,i) ) ! 0.5* (dui/dxj + dui/dxi)
          END DO
       END DO
       S_ij_traceless(:,1:6) = s_ij(:,1:6)
       tmp_array = SUM( S_ij(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
       DO idim = 1, dim	
          S_ij_traceless(:,idim) = S_ij_traceless(:,idim) - tmp_array ! makes it traceless
       END DO
       !******************************

       DO i = 1,6
          !tau_ij(:,i) = -2.0_pr*Cs(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) )*s_ij_traceless(:,i)
          tau_ij(:,i) = -2.0_pr*nu_t(:)*u_integrated(:,1)*s_ij_traceless(:,i)
       END DO
       ! deltaMij already accounted for in nu_t()
       !IF(deltaMij) THEN
       !   DO i = 1,6
       !      tau_ij(:,i) = tau_ij(:,i)*delta(:)
       !   END DO
       !END IF

       DO i = 1,3 !Isotropic part
          tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_integrated(:,n_var_k))
       END DO
   
       u_tau(:,:) = calc_u_tau( v(:,1:dim), tau_ij, nwlt)


       DO i = 1,6
          tau_over_rho(:,i) = tau_ij(:,i)/u_integrated(:,1)
       END DO
       ! ERIC: check all derivative calls to ensure nothing is improperly
       ! overwritten
       CALL c_diff_fast(tau_over_rho(:,1:6), dtau(1:6,:,:), d2tau(1:6,:,:), j_lev, ng, meth, 10, 6, 1, 6)  
       div_tau(:,1) = dtau(1,:,1)+dtau(4,:,2)+dtau(5,:,3)
       div_tau(:,2) = dtau(4,:,1)+dtau(2,:,2)+dtau(6,:,3)
       div_tau(:,3) = dtau(5,:,1)+dtau(6,:,2)+dtau(3,:,3)


       DO j = 1,dim
          IF(q_coeff_type .EQ. 1) q_k(:,j) = -1.0_pr/Pra_t(:) * nu_t(:) * u_integrated(:,1) * du(dim+1,:,j)  
          !IF(q_coeff_type .EQ. 1) q_k(:,j) = (-Cs(:)/Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) ) * du(dim+1,:,j) ) 
          IF(q_coeff_type .EQ. 2) q_k(:,j) = -Pra_t(:) * nu_t(:) * u_integrated(:,1) * du(dim+1,:,j)  
          !IF(q_coeff_type .EQ. 2) q_k(:,j) = (-Cs(:)*Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) ) * du(dim+1,:,j) ) 
          IF(q_coeff_type .EQ. 3) q_k(:,j) = -Pra_t(:)* u_integrated(:,1) * SQRT(MAX(0.0_pr,u_integrated(:,n_var_k))/u_integrated(:,1) ) * du(dim+1,:,j)  
          !IF(q_coeff_type .EQ. 3) q_k(:,j) = (-Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) ) * du(dim+1,:,j) ) 
          IF(deltaMij .AND. q_coeff_type .EQ. 3) q_k(:,j) = q_k(:,j)*delta(:)

          f_correlation(:,j) = C_f * u_integrated(:,1)*SQRT(MAX(0.0_pr,u_integrated(:,n_var_k)/u_integrated(:,1)  ) ) * du(dim+3,:,j)
          IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
       END DO

    
       !SGS_production
       sgs_production(:) = calc_sgs_production(tau_ij,S_ij, nwlt)
 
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

       IF (mdl_int_type .EQ. 4 ) THEN ! Full implicit         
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
             F(:,jshift+4) =  F(:,jshift+4) + (cv_loc*gamma_in + R_nondim)*q_k(:,j) 
             !KSGS  !ERIC: use MAX(0,Ksgs) for the convective term?
             F(:,jshift+5) =  F(:,jshift+5) +  f_correlation(:,j) 
          END DO
       END IF      
 
       DO j = 1,dim
          jshift = (j - 1)*e_mod

          !ENERGY
          F(:,jshift+4) =  F(:,jshift+4) + u_tau(:,j) 
          !KSGS  !ERIC: use MAX(0,Ksgs) for the convective term?
          F(:,jshift+5) =  F(:,jshift+5) + u_integrated(:,n_var_k) * u_integrated(:,1+j)/u_integrated(:,1) - R_nondim*q_k(:,j) - u_tau(:,j) &
                        - mu_loc * du(dim+3,:,j) - mu_loc*div_tau(:,j)  !ERIC: check with diagnostic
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
    END IF ! mdl_int_type .GE. 3 .AND. mdl_int_type .LE. 4

    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + diss_sol 
    user_rhs_terms(:,dim+2)  =  user_rhs_terms(:,dim+2)  + diss_sol 

    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) THEN 
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - SGS_production - p_dilatation  
       user_rhs_terms(:,dim+2)  =  user_rhs_terms(:,dim+2)  - SGS_production - p_dilatation  
    END IF


    shift=((n_var_k)-1)*ng !KSGS
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - diss_sol - diss_dilat 
    user_rhs_terms(:,n_var_k)  =  user_rhs_terms(:,n_var_k) - diss_sol - diss_dilat 

    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) THEN 
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + SGS_production + p_dilatation 
       user_rhs_terms(:,n_var_k)  = user_rhs_terms(:,n_var_k) + SGS_production + p_dilatation 
    END IF

    IF( mdl_int_type .EQ. 3 ) THEN ! Add model forcing terms 
       DO ie = 2,dim+1  !momentum
          shift=(ie-1)*ng 
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - sgs_mdl_force_cmp(:,ie)    !ERIC: change sign convention to match sgs_incompressible
       END DO
    END IF

    IF (verb_level .GT. 0) THEN !verify coefficients
       DO j = 1,ne
          IF(par_rank .EQ. 0) PRINT *, 'min/max implicit_rhs', j
          CALL disp_extrema('rhs = ',MINVAL(user_rhs_terms(:,j)),MAXVAL(user_rhs_terms(:,j))  )
       END DO
    END IF


  END SUBROUTINE SGS_implicit_rhs




 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_implicit_Drhs (user_Drhs, u, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in, gamma_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    REAL (pr),                          INTENT(IN)    :: R_nondim, cv_loc, a0_in, gamma_in
    INTEGER,                            INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,dim*(dim+2))           :: F  !fluxes
    REAL (pr), DIMENSION (dim*(dim+2),ng,dim)       :: dF, d2F
    REAL (pr), DIMENSION (2*(dim+3),ng,dim)         :: du, d2u
    REAL (pr), DIMENSION (6*2,ng,dim)               :: dtau, d2tau
    INTEGER            :: ie, idim, shift, jshift, i, j,k, prev_shift, e_mod

    REAL (pr), DIMENSION (ng,2*(dim+3))     ::  v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (1:ng)             :: tmp 
    REAL (pr), DIMENSION (1:ng,1:6)         :: tau_ij, tau_ij_prev, s_ij, s_ij_prev,s_ij_traceless, s_ij_prev_traceless
    REAL (pr), DIMENSION (1:ng,1:6*2)       :: tau_over_rho
    REAL (pr), DIMENSION (1:ng,1:dim)       :: div_tau, div_tau_prev
    REAL (pr), DIMENSION (1:ng,dim)         :: u_tau, u_tau_prev, q_k, q_k_prev, f_correlation
    REAL (pr), DIMENSION (1:ng)             :: diss_sol, diss_dilat, sgs_production, p_dilatation 

    REAL (pr), DIMENSION (ng,ne)                    :: user_Drhs_terms

    IF (verb_level .GT. 0) THEN !verify coefficients
       !IF(par_rank .EQ. 0) PRINT *, ''
       DO j = 1,ne
          !IF(par_rank .EQ. 0) PRINT *, 'min/max implicit_Drhs', j
          !CALL disp_extrema('u_p = ',MINVAL(u(:,j)),MAXVAL(u(:,j))  )
       END DO
    END IF
    user_Drhs_terms = 0.0_pr
    !ERIC: to optimize, roll deltaMij solely into the calculation of
    !coefficients
   
    prev_shift = dim+3 

    !Solanoidal dissipation
    diss_sol = C_diss_sol*(  1.5_pr * SQRT(MAX(0.0_pr,u_prev(:,n_var_k) ))*u(:,n_var_k)/SQRT(u_prev(:,1))  &
                             - 0.5_pr* MAX(0.0_pr,u_prev(:,n_var_k))**1.5_pr*u(:,1)/u_prev(:,1)**1.5_pr     )
    IF(deltaMij) diss_sol = diss_sol/delta(:)

    !Dilatational dissipation
    diss_dilat = 2.0_pr/a0_in**2.0_pr*C_diss_dilat*(2.5_pr * MAX(0.0_pr,u_prev(:,n_var_k) )**1.5_pr*u(:,n_var_k)/u_prev(:,1)**1.5_pr  &
                             - 1.5_pr* MAX(0.0_pr,u_prev(:,n_var_k))**2.5_pr*u(:,1)/u_prev(:,1)**2.5_pr     )
    IF(deltaMij) diss_dilat = diss_dilat/delta(:)


    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) THEN  !do model terms implicitly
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
       v(:,3+dim+prev_shift) = MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1)    !ksgs
       v(:,3+dim)            = u(:,n_var_k)/u_prev(:,1) -  MAX(0.0_pr,u_prev(:,n_var_k))*u(:,1)/u_prev(:,1)**2.0_pr     !ksgs

       CALL c_diff_fast(v(:,1:2*(dim+3)), du(1:2*(dim+3),:,:), d2u(1:2*(dim+3),:,:), j_lev, ng, meth, 10, 2*(dim+3), 1, 2*(dim+3))  

       !Calculate tau_ij, local
       !CALL Sij( v(1:ng,prev_shift+1:prev_shift+dim) ,ng, s_ij_prev(:,1:6), tmp, .FALSE. )
       !CALL Sij( v(1:ng,prev_shift+1:prev_shift+dim) ,ng, s_ij_prev_traceless(:,1:6), tmp, .TRUE. )
       !CALL Sij( v(1:ng,1:dim) ,ng, s_ij(:,1:6), tmp, .FALSE. )
       !CALL Sij( v(1:ng,1:dim) ,ng, s_ij_traceless(:,1:6), tmp, .TRUE. )
       ! Explicitly calculating Sij from the gradient of v
       k = 0
       DO i = 1, dim
          s_ij_prev(:,i) = du(i+prev_shift,:,i) ! s_ii
          s_ij(:,i)      = du(i,:,i) ! s_ii
          DO j = i+1, dim
             k= k + 1
             s_ij_prev(:,dim+k) = 0.5_pr * ( du(i+prev_shift,:,j) + du(j+prev_shift,:,i) ) ! 0.5* (dui/dxj + dui/dxi)
             s_ij(:,dim+k)      = 0.5_pr * ( du(i,:,j)            + du(j,:,i) ) ! 0.5* (dui/dxj + dui/dxi)
          END DO
       END DO
       S_ij_prev_traceless(:,1:6) = s_ij_prev(:,1:6)
       S_ij_traceless(:,1:6) = s_ij(:,1:6)

       tmp = SUM( s_ij_prev(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
       DO idim = 1, dim	
          S_ij_prev_traceless(:,idim) = S_ij_prev_traceless(:,idim) - tmp ! makes it traceless
       END DO
       tmp = SUM( s_ij(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
       DO idim = 1, dim	
          S_ij_traceless(:,idim) = S_ij_traceless(:,idim) - tmp ! makes it traceless
       END DO


       DO i = 1,6
          !tau_ij_prev(:,i) = -2.0_pr*Cs(:)*SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )*s_ij_prev_traceless(:,i)
          tau_ij_prev(:,i) = -2.0_pr*nu_t(:)*u_prev(:,1)*s_ij_prev_traceless(:,i)
          !tau_ij(:,i) = -2.0_pr*Cs(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )*s_ij_traceless(:,i) &
          !                          +  0.5_pr/( u_prev(:,1)*u_prev(:,n_var_k) )**0.5_pr &
          !                          *( u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) + u_prev(:,1)*u(:,n_var_k)  )  *s_ij_prev_traceless(:,i)   )
          tau_ij(:,i) = -2.0_pr*nu_t(:)* ( u_prev(:,1)*s_ij_traceless(:,i) + u(:,1)*s_ij_prev_traceless(:,i) )
       END DO
       ! deltaMij already accounted for in nu_t()
       !IF(deltaMij) THEN
       !   DO i = 1,6
       !      tau_ij(:,i)      = tau_ij(:,i)*delta(:)
       !      tau_ij_prev(:,i) = tau_ij_prev(:,i)*delta(:)
       !   END DO
       !END IF

       DO i = 1,3 !Isotropic part
          tau_ij_prev(:,i) = tau_ij_prev(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_prev(:,n_var_k))
          tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*u(:,n_var_k)
       END DO
       
       ! Verified vs. explicit perturbation calculation
       u_tau(:,:)      = calc_u_tau( v(:,1:dim), tau_ij_prev, nwlt ) + calc_u_tau( v(:,1+prev_shift:dim+prev_shift), tau_ij, nwlt ) 
       u_tau_prev(:,:) = calc_u_tau( v(:,1+prev_shift:dim+prev_shift), tau_ij_prev, nwlt )

       DO i = 1,6
          tau_over_rho(:,i+6) = tau_ij_prev(:,i)/u_prev(:,1)  !prev
          tau_over_rho(:,i)   = tau_ij(:,i)/u_prev(:,1) - tau_ij_prev(:,i)*u(:,1)/u_prev(:,1)**2.0_pr
       END DO
       ! ERIC: check all derivative calls to ensure nothing is improperly
       ! overwritten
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
             !q_k_prev(:,j) = -Cs(:)/Pra_t(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+1+prev_shift,:,j) ) 
             q_k_prev(:,j) = -1.0_pr/Pra_t(:) * nu_t(:) * u_prev(:,1) * du(dim+1+prev_shift,:,j) 
             !q_k(:,j)      = -Cs(:)/Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
             !                                 *(u_prev(:,1)*u(:,n_var_k)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))* du(dim+1+prev_shift,:,j) &
             !                                 + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * du(dim+1,:,j)  ) 
             q_k(:,j) = -1.0_pr/Pra_t(:) * nu_t(:) * ( u(:,1)* du(dim+1+prev_shift,:,j) +  u_prev(:,1)* du(dim+1,:,j) )
          ELSE IF (q_coeff_type .EQ. 2) THEN
             !q_k_prev(:,j) = -Cs(:)*Pra_t(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+1+prev_shift,:,j) ) 
             q_k_prev(:,j) = -Pra_t(:)*nu_t(:)*u_prev(:,1) * du(dim+1+prev_shift,:,j) 
             !q_k(:,j)      = -Cs(:)*Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
             !                                 *(u_prev(:,1)*u(:,n_var_k)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))* du(dim+1+prev_shift,:,j) &
             !                                 + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * du(dim+1,:,j)  )
             q_k(:,j) = -Pra_t(:)* nu_t(:)* ( u(:,1) * du(dim+1+prev_shift,:,j) + u_prev(:,1) * du(dim+1,:,j)) 

          ELSE IF (q_coeff_type .EQ. 3) THEN
             !q_k_prev(:,j) = -Pra_t(:)      *(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+1+prev_shift,:,j) ) 
             q_k_prev(:,j) = -Pra_t(:)      *  u_prev(:,1)*SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * du(dim+1+prev_shift,:,j)  
             !q_k(:,j)      = -Pra_t(:)      *( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
             !                                 *(u_prev(:,1)*u(:,n_var_k)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))* du(dim+1+prev_shift,:,j) &
             !                                 + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * du(dim+1,:,j)  )
             ! Eddy viscosity scaling nu_t = const -> sqrt(k) = constant
             q_k(:,j)      = -Pra_t(:) *SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) &
                                           * ( u(:,1)* du(dim+1+prev_shift,:,j) + u_prev(:,1)* du(dim+1,:,j) )  
                                           
             IF(deltaMij) q_k(:,j) = q_k(:,j)*delta(:)
                                          
          END IF

          !f_correlation(:,j) = C_f * SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+3,:,j) &
          !                     + C_f * 0.5_pr/SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) & 
          !                            * (u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k))+(u_prev(:,1)*u(:,n_var_k) ) ) * du(dim+3+prev_shift,:,j)
          ! Eddy viscosity scaling sqrt(k) = constant
          f_correlation(:,j) = C_f * u_prev(:,1)*SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * du(dim+3,:,j) &
                                  + C_f * u(:,1)*SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * du(dim+3+prev_shift,:,j) 
          IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
       END DO

    
      !SGS_production
       sgs_production(:) = calc_sgs_production(tau_ij_prev,S_ij, nwlt) +  calc_sgs_production(tau_ij,S_ij_prev, nwlt)
 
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

       IF ( mdl_int_type .EQ. 4 ) THEN ! Full implicit        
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
             F(:,jshift+4) =  F(:,jshift+4) + (cv_loc*gamma_in + R_nondim)*q_k(:,j)
             !KSGS
             F(:,jshift+5) =  F(:,jshift+5) +  f_correlation(:,j)
          END DO
       END IF
 
       DO j = 1,dim
          jshift = (j - 1)*e_mod

          !ENERGY
          F(:,jshift+4) =  F(:,jshift+4)  + u_tau(:,j)
          !KSGS
          F(:,jshift+5) =  F(:,jshift+5) + u(:,n_var_k) * u_prev(:,1+j)/u_prev(:,1) &  
                          + u_prev(:,n_var_k) * u(:,1+j)/u_prev(:,1) &
                          - u_prev(:,n_var_k) * u_prev(:,1+j)*u(:,1)/u_prev(:,1)**2.0_pr &
                          - R_nondim*q_k(:,j) - u_tau(:,j) &
                          - mu_prev_loc * du(dim+3,:,j) - mu_prev_loc*div_tau(:,j) &
                          - mu_loc * du(dim+3+prev_shift,:,j)  - mu_loc*div_tau_prev(:,j) 
       END DO

       CALL c_diff_fast(F(:,1:dim*e_mod), dF(1:dim*e_mod,:,:), d2F(1:dim*e_mod,:,:), j_lev, ng, meth, 10, dim*e_mod, 1, dim*e_mod)  ! dF/dx_j
   
       !FLUX TERMS 
       DO j = 1,dim
          jshift = (j - 1)*e_mod
          DO ie = 2,e_mod+1  !momentum + energy + ksgs
             shift=(ie-1)*ng 
             user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - dF(jshift + ie-1,:,j) 
             user_Drhs_terms(:,ie) = user_Drhs_terms(:,ie) - dF(jshift + ie-1,:,j) 
          END DO
       END DO
    END IF

    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + diss_sol 
    user_Drhs_terms(:,dim+2) = user_Drhs_terms(:,dim+2) + diss_sol 

    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - SGS_production - p_dilatation  
    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) user_Drhs_terms(:,dim+2) = user_Drhs_terms(:,dim+2) - SGS_production - p_dilatation  

    shift=((n_var_k)-1)*ng !KSGS
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - diss_sol - diss_dilat 
    user_Drhs_terms(:,n_var_k) = user_Drhs_terms(:,n_var_k) - diss_sol - diss_dilat 

    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + SGS_production + p_dilatation 
    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) user_Drhs_terms(:,n_var_k) = user_Drhs_terms(:,n_var_k) + SGS_production + p_dilatation 

    IF (verb_level .GT. 0) THEN !verify coefficients
       !IF(par_rank .EQ. 0) PRINT *, '4:'
       DO j = 1,ne
          !IF(par_rank .EQ. 0) PRINT *, 'min/max implicit_Drhs', j
          !CALL disp_extrema('Drhs = ',MINVAL(user_drhs_terms(:,j)),MAXVAL(user_drhs_terms(:,j))  )
       END DO
    END IF

  END SUBROUTINE SGS_implicit_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_implicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const, R_nondim, cv_loc, a0_in,gamma_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    REAL (pr),                         INTENT(IN)    :: R_nondim, cv_loc,a0_in, gamma_in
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
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 11)

    !Solanoidal dissipation
    diss_sol_diag = C_diss_sol*(  1.5_pr *SQRT(MAX(0.0_pr,u_prev(:,n_var_k)))/SQRT(u_prev(:,1)) ) 
    IF(deltaMij) diss_sol_diag = diss_sol_diag/delta(:)

    !Dilatational dissipation
    diss_dilat_diag = 2.0_pr/a0_in**2.0_pr*C_diss_dilat*(2.5_pr *MAX(0.0_pr,u_prev(:,n_var_k))**1.5_pr/u_prev(:,1)**1.5_pr )  
    IF(deltaMij) diss_dilat_diag = diss_dilat_diag/delta(:)

   
    IF( mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4 ) THEN
       !calculate native quantities
       DO i = 1,dim
          v(:,i) = u_prev(:,i+1)/u_prev(:,1)  !compute velocity
       END DO

       v(:,1+dim) = (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)**2.0_pr,DIM=2)/u_prev(:,1)) /cv_loc /u_prev(:,1) !Temperature
       v(:,2+dim) = MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1)    !ksgs

       CALL c_diff_fast(v(:,1:dim+2), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim +2, 1, dim+2)  


       !Calculate tau_ij, local: FOR KSGS EQUATION, momentum diagonal done separately
       !CALL Sij( v(1:ng,1:dim) ,ng, s_ij_prev(:,1:6), smod, .TRUE. )
       !DO i = 1,6
       !   tau_ij_diag(:,i) = -2.0_pr*Cs(:)*(        0.5_pr/( u_prev(:,1)*u_prev(:,n_var_k) )**0.5_pr  *  u_prev(:,1)   *s_ij_prev(:,i)   )
       !END DO
       !IF(deltaMij) THEN
       !   DO i = 1,6
       !      tau_ij_diag(:,i)      = tau_ij_diag(:,i)*delta(:)
       !   END DO
       !END IF

       DO i = 1,3 !Isotropic part
          !tau_ij_diag(:,i) = tau_ij_diag(:,i) + 2.0_pr/3.0_pr
          ! Only portion required for k-equation with const nu_t
          tau_ij_diag(:,i) = 2.0_pr/3.0_pr
       END DO
       

      !ERIC: this was copied from forces subroutine, make updates/edits
       !accordingly
       ! u_tau diagonal term for k-equation
       u_tau_diag(:,:) = calc_u_tau( v(:,1:dim), tau_ij_diag, nwlt)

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
             dq_k_E_diag(:,j)      = -1.0_pr/Pra_t(:)* nu_t(:) * u_prev(:,1) * d2u_diag(:,j) /cv_loc 
             !dq_k_E_diag(:,j)      = -Cs(:)/Pra_t(:)*(  ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
             q_k_K_diag(:,j)       = 0.0_pr
             !q_k_K_diag(:,j)       = -Cs(:)/Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
             !                                 * u_prev(:,1)* du(dim+1,:,j) )
          ELSE IF (q_coeff_type .EQ. 2) THEN
             dq_k_E_diag(:,j)      = -Pra_t(:)* nu_t(:) * u_prev(:,1) * d2u_diag(:,j) /cv_loc 
             !dq_k_E_diag(:,j)      = -Cs(:)*Pra_t(:)*( ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
             q_k_K_diag(:,j)       = 0.0_pr 
             !q_k_K_diag(:,j)       = -Cs(:)*Pra_t(:)*(0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
             !                                 * u_prev(:,1)* du(dim+1,:,j) )
          ELSE IF (q_coeff_type .EQ. 3) THEN
             dq_k_E_diag(:,j)      = -Pra_t(:)* u_prev(:,1) * SQRT( MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * d2u_diag(:,j) /cv_loc 
             !dq_k_E_diag(:,j)      = -Pra_t(:)      *( ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
             q_k_K_diag(:,j)       = 0.0_pr 
             !q_k_K_diag(:,j)       = -Pra_t(:)      *(0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
             !                                 * u_prev(:,1)* du(dim+1,:,j) )
             IF(deltaMij) dq_k_E_diag(:,j) = dq_k_E_diag(:,j)*delta(:)
             !IF(deltaMij) q_k_K_diag(:,j)  = q_k_K_diag(:,j)*delta(:)
          END IF

          !df_correlation(:,j) = C_f * SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * d2u_diag(:,j) & 
          !                     + C_f * 0.5_pr/SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) & 
          !                            * u_prev(:,1)  * du(dim+2,:,j)
          ! Eddy viscosity scaling sqrt(k) = constant
          df_correlation(:,j) = C_f * u_prev(:,1)*SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * d2u_diag(:,j) 
          IF(deltaMij) df_correlation(:,j) = df_correlation(:,j)*delta(:)
       END DO

    
      !SGS_production diagonal term for k-equation
       CALL Sij( v(1:ng,1:dim) ,ng, s_ij_prev(:,1:6), smod, .FALSE. )   !reuse of variables for non-traceless
       sgs_production_diag(:) = calc_sgs_production(tau_ij_diag,S_ij_prev, nwlt )

       IF (mdl_int_type .EQ. 4) THEN
          DO j = 1,dim
             shift=((j+1)-1)*ng                !MOMENTUM - constant nu_t across timestep
             user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + 2.0_pr*u_prev(:,1)*nu_t(:)*( SUM(d2u_diag(:,1:dim), DIM=2) - d2u_diag(:,j)/3.0_pr  )
          END DO
       END IF
    END IF


    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    IF(mdl_int_type .EQ. 4) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - (cv_loc*gamma_in + R_nondim)*SUM(dq_k_E_diag(:,1:dim), DIM=2) 


    shift=((n_var_k)-1)*ng !KSGS

    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - diss_sol_diag - diss_dilat_diag 

    IF(mdl_int_type .EQ. 4) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  + SUM(df_correlation(:,1:dim),DIM=2) 
    IF(mdl_int_type .EQ. 3  .OR. mdl_int_type .EQ. 4) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) & 
                                - SUM(du_diag(:,1:dim)*(-R_nondim*q_k_K_diag(:,1:dim) - u_tau_diag(:,1:3) - v(:,1:dim) - mu_const*div_tau_diag(:,1:dim)),DIM=2) &
                                + mu_const/u_prev(:,1)*SUM(d2u_diag(:,1:dim), DIM=2)  + SGS_production_diag(:)

  END SUBROUTINE SGS_implicit_Drhs_diag



  !ERIC: sgs_mdl_force_cmp variable orderings have changed! update _rhs, _Drhs, _Drhs_diag
  SUBROUTINE SGS_full_implicit_rhs (user_rhs, u_integrated, mu_loc, R_nondim, cv_loc, a0_in,gamma_in, meth )!, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    REAL (pr),                        INTENT(IN)    :: R_nondim, cv_loc, a0_in,gamma_in
    INTEGER,                          INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,dim*(dim+2))           :: F  !fluxes
    REAL (pr), DIMENSION (dim*(dim+2),ng,dim)       :: dF, d2F
    REAL (pr), DIMENSION (dim+3,ng,dim)             :: du, d2u
    REAL (pr), DIMENSION (6,ng,dim)                 :: dtau, d2tau
    INTEGER            :: ie, idim, shift, jshift, e_mod, i, j, k
    REAL (pr), DIMENSION (ng,ne)                    :: user_rhs_terms

    REAL (pr)                               :: tmp1, tmp2
    REAL (pr), DIMENSION (ng,dim+3)         ::  v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (1:ng,1:6)         :: tau_ij, s_ij, s_ij_traceless, tau_over_rho
    REAL (pr), DIMENSION (1:ng,1:dim)       :: div_tau 
    REAL (pr), DIMENSION (1:ng,dim)         :: u_tau, q_k, f_correlation
    REAL (pr), DIMENSION (1:ng)             :: diss_sol, diss_dilat, sgs_production, p_dilatation 

    !ERIC: to optimize, roll deltaMij solely into the calculation of
    !coefficients
     IF(par_rank .EQ. 0)  PRINT *, ''
     IF(par_rank .EQ. 0)  PRINT *, 'IMPLICIT TERMS: full implicit'
    user_rhs_terms(:,:) = 0.0_pr

    IF (verb_level .GT. 0) THEN !verify coefficients
       CALL disp_extrema('min/max( Cs           ):implicit_rhs = ', MINVAL(Cs),           MAXVAL(Cs)          )
       CALL disp_extrema('min/max( nu_t         ):implicit_rhs = ', MINVAL(nu_t),         MAXVAL(nu_t)        )
       CALL disp_extrema('min/max( Pra_t        ):implicit_rhs = ', MINVAL(Pra_t),        MAXVAL(Pra_t)       )
       CALL disp_extrema('min/max( C_diss_sol   ):implicit_rhs = ', MINVAL(C_diss_sol),   MAXVAL(C_diss_sol)  )
       CALL disp_extrema('min/max( C_diss_dilat ):implicit_rhs = ', MINVAL(C_diss_dilat), MAXVAL(C_diss_dilat))
       CALL disp_extrema('min/max( C_pi         ):implicit_rhs = ', MINVAL(C_pi),         MAXVAL(C_pi)        )
       CALL disp_extrema('min/max( C_f          ):implicit_rhs = ', MINVAL(C_f),          MAXVAL(C_f)         )
    END IF

    !Solanoidal dissipation
    diss_sol = C_diss_sol*MAX(0.0_pr,u_integrated(:,n_var_k))**1.5_pr/SQRT(u_integrated(:,1))
    IF(deltaMij) diss_sol = diss_sol/delta(:)

    !Dilatational dissipation
    diss_dilat = C_diss_dilat*2.0_pr/(a0_in*a0_in)*MAX(0.0_pr,u_integrated(:,n_var_k))**2.5_pr/u_integrated(:,1)**1.5_pr
    IF(deltaMij) diss_dilat = diss_dilat/delta(:)

    IF (verb_level .GT. 0) THEN
       CALL disp_extrema('min/max( diss_sol   ):implicit_rhs = ', MINVAL(diss_sol),   MAXVAL(diss_sol)  )  
       CALL disp_extrema('min/max( diss_dilat ):implicit_rhs = ', MINVAL(diss_dilat), MAXVAL(diss_dilat))  
    END IF

    !calculate native quantities
    DO i = 1,dim
       v(:,i) = u_integrated(:,i+1)/u_integrated(:,1)  !compute velocity
    END DO

    v(:,1+dim) = (u_integrated(:,5) - 0.5_pr*SUM(u_integrated(:,2:4)*u_integrated(:,2:4),DIM=2)/u_integrated(:,1)) / ( cv_loc * u_integrated(:,1) ) !Temperature
    v(:,2+dim) = R_nondim*u_integrated(:,1)*v(:,1+dim)                     !Pressure
    v(:,3+dim) = MAX(0.0_pr,u_integrated(:,n_var_k))/u_integrated(:,1)    !ksgs
    CALL c_diff_fast(v(:,1:dim+3), du(1:dim+3,:,:), d2u(1:dim+3,:,:), j_lev, ng, meth, 10, dim+3, 1, dim+3)  


    !Calculate S_ij and S_ij-traceless from the velocity derivatives
    !******************************
    CALL calcStrainRateTensors( du(1:dim, :, 1:dim), ng, s_ij, TRACELESS = S_ij_traceless )

    DO i = 1,6
       !tau_ij(:,i) = -2.0_pr*Cs(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) )*s_ij_traceless(:,i)
       tau_ij(:,i) = -2.0_pr*nu_t(:)*u_integrated(:,1)*s_ij_traceless(:,i)
    END DO
    ! deltaMij already accounted for in nu_t()
    !IF(deltaMij) THEN
    !   DO i = 1,6
    !      tau_ij(:,i) = tau_ij(:,i)*delta(:)
    !   END DO
    !END IF

    DO i = 1,3 !Isotropic part
       tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_integrated(:,n_var_k))
    END DO
   
    u_tau(:,:) = calc_u_tau( v(:,1:dim), tau_ij, ng)


    DO i = 1,6
       tau_over_rho(:,i) = tau_ij(:,i)/u_integrated(:,1)
    END DO
       ! ERIC: check all derivative calls to ensure nothing is improperly
       ! overwritten
    CALL c_diff_fast(tau_over_rho(:,1:6), dtau(1:6,:,:), d2tau(1:6,:,:), j_lev, ng, meth, 10, 6, 1, 6)  
    div_tau(:,1) = dtau(1,:,1)+dtau(4,:,2)+dtau(5,:,3)
    div_tau(:,2) = dtau(4,:,1)+dtau(2,:,2)+dtau(6,:,3)
    div_tau(:,3) = dtau(5,:,1)+dtau(6,:,2)+dtau(3,:,3)


    DO j = 1,dim
       IF(q_coeff_type .EQ. 1) q_k(:,j) = -1.0_pr/Pra_t(:) * nu_t(:) * u_integrated(:,1) * du(dim+1,:,j)  
       !IF(q_coeff_type .EQ. 1) q_k(:,j) = (-Cs(:)/Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) ) * du(dim+1,:,j) ) 
       IF(q_coeff_type .EQ. 2) q_k(:,j) = -Pra_t(:) * nu_t(:) * u_integrated(:,1) * du(dim+1,:,j)  
       !IF(q_coeff_type .EQ. 2) q_k(:,j) = (-Cs(:)*Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) ) * du(dim+1,:,j) ) 
       IF(q_coeff_type .EQ. 3) q_k(:,j) = -Pra_t(:)* u_integrated(:,1) * SQRT(MAX(0.0_pr,u_integrated(:,n_var_k))/u_integrated(:,1) ) * du(dim+1,:,j)  
       !IF(q_coeff_type .EQ. 3) q_k(:,j) = (-Pra_t(:)*SQRT( u_integrated(:,1)*MAX(0.0_pr,u_integrated(:,n_var_k)) ) * du(dim+1,:,j) ) 
       IF(deltaMij .AND. q_coeff_type .EQ. 3) q_k(:,j) = q_k(:,j)*delta(:)

       f_correlation(:,j) = C_f * u_integrated(:,1)*SQRT(MAX(0.0_pr,u_integrated(:,n_var_k)/u_integrated(:,1)  ) ) * du(dim+3,:,j)
       IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
    END DO

    
    !SGS_production
    sgs_production(:) = calc_sgs_production(tau_ij,S_ij, nwlt)
 
    !PRESSURE DILATATION
    !Re-use of variables: velocity indices of v

    p_dilatation = 0.0_pr
    IF( C_pi_type .NE. 0 ) THEN ! avoid derivative call if this term is turned off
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

    e_mod = dim +2 ! No density flux; Momentums + energy + ksgs
    F(:,:) = 0.0_pr ! Variable is fastest varying, then direction

    !MOMENTUM
    jshift = (1 - 1)*e_mod
    F(:,jshift+1) = tau_ij(:,1) ! tau_11
    F(:,jshift+2) = tau_ij(:,4) ! tau_21
    F(:,jshift+3) = tau_ij(:,5) ! tau_31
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
       F(:,jshift+4) =  F(:,jshift+4) + (cv_loc*gamma_in + R_nondim)*q_k(:,j) 
       !KSGS  !ERIC: use MAX(0,Ksgs) for the convective term?
       F(:,jshift+5) =  F(:,jshift+5) +  f_correlation(:,j) 
    END DO
 
    DO j = 1,dim
       jshift = (j - 1)*e_mod

       !ENERGY
       F(:,jshift+4) =  F(:,jshift+4) + u_tau(:,j) 
       !KSGS  !ERIC: use MAX(0,Ksgs) for the convective term?
       F(:,jshift+5) =  F(:,jshift+5) + MAX(0.0_pr,u_integrated(:,n_var_k)) * u_integrated(:,1+j)/u_integrated(:,1) - R_nondim*q_k(:,j) - u_tau(:,j) &
                     - mu_loc * du(dim+3,:,j) - mu_loc*div_tau(:,j)  !ERIC: check with diagnostic
    END DO


    CALL c_diff_fast(F(:,1:dim*e_mod), dF(1:dim*e_mod,:,:), d2F(1:dim*e_mod,:,:), j_lev, ng, meth, 10, dim*e_mod, 1, dim*e_mod)  ! dF/dx_j
   
    !FLUX TERMS 
    DO j = 1,dim
       jshift = (j - 1)*e_mod
       DO ie = 2,e_mod+1  !momentum + energy + ksgs
          shift=(ie-1)*ng 
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - dF(jshift + ie-1,:,j)
       END DO
    END DO

    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + diss_sol 

    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - SGS_production - p_dilatation  


    shift=((n_var_k)-1)*ng !KSGS
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - diss_sol - diss_dilat 

    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + SGS_production + p_dilatation 

  END SUBROUTINE SGS_full_implicit_rhs




 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_full_implicit_Drhs (user_Drhs, u, u_prev, mu_loc, mu_prev_loc, R_nondim, cv_loc, a0_in, gamma_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    REAL (pr),                          INTENT(IN)    :: R_nondim, cv_loc, a0_in, gamma_in
    INTEGER,                            INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,dim*(dim+2))           :: F  !fluxes
    REAL (pr), DIMENSION (dim*(dim+2),ng,dim)       :: dF, d2F
    REAL (pr), DIMENSION (2*(dim+3),ng,dim)         :: du, d2u
    REAL (pr), DIMENSION (6*2,ng,dim)               :: dtau, d2tau
    INTEGER            :: ie, idim, shift, jshift, i, j,k, prev_shift, e_mod

    REAL (pr), DIMENSION (ng,2*(dim+3))     ::  v          !velocity + Temperature + Pressure
    REAL (pr), DIMENSION (1:ng,1:6)         :: tau_ij, tau_ij_prev, s_ij, s_ij_prev,s_ij_traceless, s_ij_prev_traceless
    REAL (pr), DIMENSION (1:ng,1:6*2)       :: tau_over_rho
    REAL (pr), DIMENSION (1:ng,1:dim)       :: div_tau, div_tau_prev
    REAL (pr), DIMENSION (1:ng,dim)         :: u_tau, u_tau_prev, q_k, q_k_prev, f_correlation
    REAL (pr), DIMENSION (1:ng)             :: diss_sol, diss_dilat, sgs_production, p_dilatation 

    REAL (pr), DIMENSION (ng,ne)                    :: user_Drhs_terms

    IF(par_rank .EQ. 0) PRINT *, 'DRHS: full implicit'
    IF (verb_level .GT. 0) THEN !verify coefficients
       !IF(par_rank .EQ. 0) PRINT *, ''
       DO j = 1,ne
          !IF(par_rank .EQ. 0) PRINT *, 'min/max implicit_Drhs', j
          !CALL disp_extrema('u_p = ',MINVAL(u(:,j)),MAXVAL(u(:,j))  )
       END DO
    END IF
    user_Drhs_terms = 0.0_pr
    !ERIC: to optimize, roll deltaMij solely into the calculation of
    !coefficients
   
    prev_shift = dim+3 

    !Solanoidal dissipation
    diss_sol = C_diss_sol*(  1.5_pr * SQRT(MAX(0.0_pr,u_prev(:,n_var_k) ))*u(:,n_var_k)/SQRT(u_prev(:,1))  &
                             - 0.5_pr* MAX(0.0_pr,u_prev(:,n_var_k))**1.5_pr*u(:,1)/u_prev(:,1)**1.5_pr     )
    IF(deltaMij) diss_sol = diss_sol/delta(:)

    !Dilatational dissipation
    diss_dilat = 2.0_pr/(a0_in*a0_in)*C_diss_dilat * ( 2.5_pr * MAX(0.0_pr,u_prev(:,n_var_k) )**1.5_pr*u(:,n_var_k)/u_prev(:,1)**1.5_pr  &
                             - 1.5_pr* MAX(0.0_pr,u_prev(:,n_var_k))**2.5_pr*u(:,1)/u_prev(:,1)**2.5_pr     )
    IF(deltaMij) diss_dilat = diss_dilat/delta(:)


    !calculate native quantities
    DO i = 1,dim
       v(:,i+prev_shift) = u_prev(:,i+1)/u_prev(:,1)  !compute velocity
       v(:,i)            = u(:,i+1)/u_prev(:,1) -  u_prev(:,i+1)*u(:,1)/(u_prev(:,1)*u_prev(:,1))
    END DO
    
    v(:,1+dim+prev_shift) = (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)*u_prev(:,2:4),DIM=2)/u_prev(:,1)) / ( cv_loc  * u_prev(:,1) ) !Temperature
    v(:,1+dim)            = (u(:,5) - SUM(u_prev(:,2:4)*u(:,2:4),DIM=2)/u_prev(:,1)  + 0.5_pr*SUM(u_prev(:,2:4)*u_prev(:,2:4),DIM=2)*u(:,1)/( u_prev(:,1)*u_prev(:,1))  ) &
         /( cv_loc * u_prev(:,1) ) &
         -  (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)*u_prev(:,2:4),DIM=2)/u_prev(:,1)) * u(:,1) / ( cv_loc * u_prev(:,1)*u_prev(:,1))  !Temperature
    v(:,2+dim+prev_shift) = R_nondim*u_prev(:,1)*v(:,1+dim+prev_shift)                     !Pressure
    v(:,2+dim)            = R_nondim*u_prev(:,1)*v(:,1+dim) +  R_nondim*u(:,1)*v(:,1+dim+prev_shift)                    !Pressure
    v(:,3+dim+prev_shift) = MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1)    !ksgs
    v(:,3+dim)            = MAX(0.0_pr,SIGN(1.0_pr,u_prev(:,n_var_k))) * u(:,n_var_k)/u_prev(:,1) -  MAX(0.0_pr,u_prev(:,n_var_k))*u(:,1)/(u_prev(:,1)*u_prev(:,1))     !ksgs
    
    CALL c_diff_fast(v(:,1:2*(dim+3)), du(1:2*(dim+3),:,:), d2u(1:2*(dim+3),:,:), j_lev, ng, meth, 10, 2*(dim+3), 1, 2*(dim+3))  
    
    !Calculate tau_ij, locally
    ! Explicitly calculating Sij from the gradient of v
    CALL calcStrainRateTensors( du(1+prev_shift:dim+prev_shift,:,1:dim), ng, s_ij_prev(:,1:6), TRACELESS = S_ij_prev_traceless(:,1:6) )
    CALL calcStrainRateTensors( du(1:dim,:,1:dim), ng, s_ij(:,1:6), TRACELESS = S_ij_traceless(:,1:6) )
    
    DO i = 1,6
       !tau_ij_prev(:,i) = -2.0_pr*Cs(:)*SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )*s_ij_prev_traceless(:,i)
       tau_ij_prev(:,i) = -2.0_pr*nu_t(:)*u_prev(:,1)*s_ij_prev_traceless(:,i)
       !tau_ij(:,i) = -2.0_pr*Cs(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )*s_ij_traceless(:,i) &
       !                          +  0.5_pr/( u_prev(:,1)*u_prev(:,n_var_k) )**0.5_pr &
       !                          *( u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) + u_prev(:,1)*u(:,n_var_k)  )  *s_ij_prev_traceless(:,i)   )
       tau_ij(:,i) = -2.0_pr*nu_t(:)* ( u_prev(:,1)*s_ij_traceless(:,i) + u(:,1)*s_ij_prev_traceless(:,i) )
    END DO
    ! deltaMij already accounted for in nu_t()
    !IF(deltaMij) THEN
    !   DO i = 1,6
    !      tau_ij(:,i)      = tau_ij(:,i)*delta(:)
    !      tau_ij_prev(:,i) = tau_ij_prev(:,i)*delta(:)
    !   END DO
    !END IF
    
    DO i = 1,3 !Isotropic part
       tau_ij_prev(:,i) = tau_ij_prev(:,i) + 2.0_pr/3.0_pr*MAX(0.0_pr,u_prev(:,n_var_k))
       tau_ij(:,i) = tau_ij(:,i) + 2.0_pr/3.0_pr*u(:,n_var_k)*MAX(0.0_pr, SIGN(1.0_pr,u_prev(:,n_var_k) ) )
    END DO
    
    ! Verified vs. explicit perturbation calculation
    u_tau(:,:)      = calc_u_tau( v(:,1:dim), tau_ij_prev, nwlt ) + calc_u_tau( v(:,1+prev_shift:dim+prev_shift), tau_ij, ng ) 
    u_tau_prev(:,:) = calc_u_tau( v(:,1+prev_shift:dim+prev_shift), tau_ij_prev, ng )
    
    DO i = 1,6
       tau_over_rho(:,i+6) = tau_ij_prev(:,i)/u_prev(:,1)  !prev
       tau_over_rho(:,i)   = tau_ij(:,i)/u_prev(:,1) - tau_ij_prev(:,i)*u(:,1)/( u_prev(:,1)*u_prev(:,1))
    END DO
    ! ERIC: check all derivative calls to ensure nothing is improperly
    ! overwritten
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
          !q_k_prev(:,j) = -Cs(:)/Pra_t(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+1+prev_shift,:,j) ) 
          q_k_prev(:,j) = -1.0_pr/Pra_t(:) * nu_t(:) * u_prev(:,1) * du(dim+1+prev_shift,:,j) 
          !q_k(:,j)      = -Cs(:)/Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
          !                                 *(u_prev(:,1)*u(:,n_var_k)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))* du(dim+1+prev_shift,:,j) &
          !                                 + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * du(dim+1,:,j)  ) 
          q_k(:,j) = -1.0_pr/Pra_t(:) * nu_t(:) * ( u(:,1)* du(dim+1+prev_shift,:,j) +  u_prev(:,1)* du(dim+1,:,j) )
       ELSE IF (q_coeff_type .EQ. 2) THEN
          !q_k_prev(:,j) = -Cs(:)*Pra_t(:)*(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+1+prev_shift,:,j) ) 
          q_k_prev(:,j) = -Pra_t(:)*nu_t(:)*u_prev(:,1) * du(dim+1+prev_shift,:,j) 
          !q_k(:,j)      = -Cs(:)*Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
          !                                 *(u_prev(:,1)*u(:,n_var_k)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))* du(dim+1+prev_shift,:,j) &
          !                                 + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * du(dim+1,:,j)  )
          q_k(:,j) = -Pra_t(:)* nu_t(:)* ( u(:,1) * du(dim+1+prev_shift,:,j) + u_prev(:,1) * du(dim+1,:,j)) 
          
       ELSE IF (q_coeff_type .EQ. 3) THEN
          !q_k_prev(:,j) = -Pra_t(:)      *(SQRT( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+1+prev_shift,:,j) ) 
          q_k_prev(:,j) = -Pra_t(:)      *  u_prev(:,1)*SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * du(dim+1+prev_shift,:,j)  
          !q_k(:,j)      = -Pra_t(:)      *( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
          !                                 *(u_prev(:,1)*u(:,n_var_k)+u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))* du(dim+1+prev_shift,:,j) &
          !                                 + ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * du(dim+1,:,j)  )
          ! Eddy viscosity scaling sqrt(k) = constant
          q_k(:,j)      = -Pra_t(:) *SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) &
               * ( u(:,1)* du(dim+1+prev_shift,:,j) + u_prev(:,1)* du(dim+1,:,j) )  
          
          IF(deltaMij) q_k(:,j) = q_k(:,j)*delta(:)
          
       END IF
       !f_correlation(:,j) = C_f * SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * du(dim+3,:,j) &
       !                     + C_f * 0.5_pr/SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) & 
       !                            * (u(:,1)*MAX(0.0_pr,u_prev(:,n_var_k))+(u_prev(:,1)*u(:,n_var_k) ) ) * du(dim+3+prev_shift,:,j)
       ! Eddy viscosity scaling sqrt(k) = constant
       f_correlation(:,j) = C_f * SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) &
            * ( u_prev(:,1) * du(dim+3,:,j) + u(:,1)* du(dim+3+prev_shift,:,j) ) 
       IF(deltaMij) f_correlation(:,j) = f_correlation(:,j)*delta(:)
    END DO
    
    
    !SGS_production
    sgs_production(:) = calc_sgs_production(tau_ij_prev,S_ij, nwlt) +  calc_sgs_production(tau_ij,S_ij_prev, nwlt)
    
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
    
    e_mod = dim +2 ! No density flux; Momentums + energy + ksgs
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
       F(:,jshift+4) =  F(:,jshift+4) + (cv_loc*gamma_in + R_nondim)*q_k(:,j)
       !KSGS
       F(:,jshift+5) =  F(:,jshift+5) +  f_correlation(:,j)
    END DO
    
    
    DO j = 1,dim
       jshift = (j - 1)*e_mod
       
       !ENERGY
       F(:,jshift+4) =  F(:,jshift+4)  + u_tau(:,j)
       !KSGS
       F(:,jshift+5) =  F(:,jshift+5) &
            + MAX(0.0,SIGN(1.0_pr,u_prev(:,n_var_k)))*u(:,n_var_k) * u_prev(:,1+j)/u_prev(:,1) &  
            + MAX(0.0,u_prev(:,n_var_k)) * u(:,1+j)/u_prev(:,1) &
            - MAX(0.0,u_prev(:,n_var_k)) * u_prev(:,1+j)*u(:,1)/(u_prev(:,1)*u_prev(:,1)) &
            - R_nondim*q_k(:,j) - u_tau(:,j) &
            - mu_prev_loc * du(dim+3,:,j) - mu_prev_loc*div_tau(:,j) &
            - mu_loc * du(dim+3+prev_shift,:,j)  - mu_loc*div_tau_prev(:,j) 
    END DO
    
    CALL c_diff_fast(F(:,1:dim*e_mod), dF(1:dim*e_mod,:,:), d2F(1:dim*e_mod,:,:), j_lev, ng, meth, 10, dim*e_mod, 1, dim*e_mod)  ! dF/dx_j
    
    !FLUX TERMS 
    DO j = 1,dim
       jshift = (j - 1)*e_mod
       DO ie = 2,e_mod+1  !momentum + energy + ksgs
          shift=(ie-1)*ng 
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - dF(jshift + ie-1,:,j) 
          user_Drhs_terms(:,ie) = user_Drhs_terms(:,ie) - dF(jshift + ie-1,:,j) 
       END DO
    END DO
    
 
    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + diss_sol 
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - SGS_production - p_dilatation  
    
    shift=((n_var_k)-1)*ng !KSGS
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - diss_sol - diss_dilat 
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + SGS_production + p_dilatation 
    
  END SUBROUTINE SGS_full_implicit_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_full_implicit_Drhs_diag (user_Drhs_diag, u_prev, mu_const, R_nondim, cv_loc, a0_in,gamma_in,  meth)!, du, d2u, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    REAL (pr),                         INTENT(IN)    :: R_nondim, cv_loc,a0_in, gamma_in
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT)  :: du_prev_timestep
    !REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT)  :: du, d2u
    INTEGER,                            INTENT (IN)  :: meth
    REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag
    REAL (pr), DIMENSION (dim+2,ng,dim)              :: du, d2u

    REAL (pr), DIMENSION (ng)                        :: diss_sol_diag, diss_dilat_diag, SGS_production_diag 
    REAL (pr), DIMENSION (ng)                        :: smod 
    REAL (pr), DIMENSION (ng,dim+2)                  :: v  !velocity_prev + Temperature_prev + ksgs_prev
    REAL (pr), DIMENSION (1:ng,1:6)                  :: tau_ij_ksgs_diag, s_ij_prev,tau_over_rho_ksgs_diag
    REAL (pr), DIMENSION (ng,dim)                    :: dq_k_E_diag, q_k_K_diag,u_tau_ksgs_diag, div_tau_ksgs_diag, df_correlation 
    INTEGER :: shift, ie, j, i 
    
    !ERIC: use proper second derivative methods for viscous and viscous-type
    !terms 
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 11)

    !Solanoidal dissipation
    diss_sol_diag = C_diss_sol*(  1.5_pr *SQRT(MAX(0.0_pr,u_prev(:,n_var_k)))/SQRT(u_prev(:,1)) ) 
    IF(deltaMij) diss_sol_diag = diss_sol_diag/delta(:)

    !Dilatational dissipation
    diss_dilat_diag = 2.0_pr/( a0_in * a0_in)*C_diss_dilat*(2.5_pr *MAX(0.0_pr,u_prev(:,n_var_k))**1.5_pr/u_prev(:,1)**1.5_pr )  
    IF(deltaMij) diss_dilat_diag = diss_dilat_diag/delta(:)

   
    !calculate native quantities
    DO i = 1,dim
       v(:,i) = u_prev(:,i+1)/u_prev(:,1)  !compute velocity
    END DO
    
    v(:,1+dim) = (u_prev(:,5) - 0.5_pr*SUM(u_prev(:,2:4)**2.0_pr,DIM=2)/u_prev(:,1)) /cv_loc /u_prev(:,1) !Temperature
    v(:,2+dim) = MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1)    !ksgs
    
    CALL c_diff_fast(v(:,1:dim+2), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim +2, 1, dim+2)  
    
    
    !Calculate tau_ij, local: FOR KSGS EQUATION, momentum diagonal done separately
    !CALL Sij( v(1:ng,1:dim) ,ng, s_ij_prev(:,1:6), smod, .TRUE. )
    !DO i = 1,6
    !   tau_ij_diag(:,i) = -2.0_pr*Cs(:)*(        0.5_pr/( u_prev(:,1)*u_prev(:,n_var_k) )**0.5_pr  *  u_prev(:,1)   *s_ij_prev(:,i)   )
    !END DO
    !IF(deltaMij) THEN
    !   DO i = 1,6
    !      tau_ij_diag(:,i)      = tau_ij_diag(:,i)*delta(:)
    !   END DO
    !END IF
    tau_ij_ksgs_diag(:,:) = 0.0_pr
    DO i = 1,3 !Isotropic part
       !tau_ij_diag(:,i) = tau_ij_diag(:,i) + 2.0_pr/3.0_pr
       ! Only portion required for k-equation with const nu_t
       tau_ij_ksgs_diag(:,i) = 2.0_pr/3.0_pr*MAX(0.0_pr, SIGN(1.0_pr,u_prev(:,n_var_k) ) )
    END DO
    
    
    !ERIC: this was copied from forces subroutine, make updates/edits
    !accordingly
    ! u_tau diagonal term for k-equation
    u_tau_ksgs_diag(:,:) = calc_u_tau( v(:,1:dim), tau_ij_ksgs_diag, nwlt)
    
    DO i = 1,6
       tau_over_rho_ksgs_diag(:,i)   = tau_ij_ksgs_diag(:,i)/u_prev(:,1)
    END DO
    !perturbation
    div_tau_ksgs_diag(:,1) = du_diag(:,1)*tau_over_rho_ksgs_diag(:,1)  + du_diag(:,2)*tau_over_rho_ksgs_diag(:,4)  + du_diag(:,3)*tau_over_rho_ksgs_diag(:,5)
    div_tau_ksgs_diag(:,2) = du_diag(:,1)*tau_over_rho_ksgs_diag(:,4)  + du_diag(:,2)*tau_over_rho_ksgs_diag(:,2)  + du_diag(:,3)*tau_over_rho_ksgs_diag(:,6)
    div_tau_ksgs_diag(:,3) = du_diag(:,1)*tau_over_rho_ksgs_diag(:,5)  + du_diag(:,2)*tau_over_rho_ksgs_diag(:,6)  + du_diag(:,3)*tau_over_rho_ksgs_diag(:,3)
    
    
    DO j = 1,dim
       dq_k_E_diag(:,j)      = 0.0_pr 
       q_k_K_diag(:,j)      = 0.0_pr 
       IF(q_coeff_type .EQ. 1) THEN
          dq_k_E_diag(:,j)      = -1.0_pr/Pra_t(:)* nu_t(:) * d2u_diag(:,j) /cv_loc ! energy/rho*cv, so rho_prev cancels here 
          !dq_k_E_diag(:,j)      = -Cs(:)/Pra_t(:)*(  ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
          q_k_K_diag(:,j)       = 0.0_pr
          !q_k_K_diag(:,j)       = -Cs(:)/Pra_t(:)*( 0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
          !                                 * u_prev(:,1)* du(dim+1,:,j) )
       ELSE IF (q_coeff_type .EQ. 2) THEN
          dq_k_E_diag(:,j)      = -Pra_t(:)* nu_t(:) * d2u_diag(:,j) /cv_loc !  energy/rho*cv, so rho_prev cancels here
          !dq_k_E_diag(:,j)      = -Cs(:)*Pra_t(:)*( ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
          q_k_K_diag(:,j)       = 0.0_pr 
          !q_k_K_diag(:,j)       = -Cs(:)*Pra_t(:)*(0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
          !                                 * u_prev(:,1)* du(dim+1,:,j) )
       ELSE IF (q_coeff_type .EQ. 3) THEN
          dq_k_E_diag(:,j)      = -Pra_t(:)* SQRT( MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * d2u_diag(:,j) /cv_loc !  energy/rho*cv, so rho_prev cancels here
          !dq_k_E_diag(:,j)      = -Pra_t(:)      *( ( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)))**0.5_pr * d2u_diag(:,j) /cv_loc /u_prev(:,1)   ) 
          q_k_K_diag(:,j)       = 0.0_pr 
          !q_k_K_diag(:,j)       = -Pra_t(:)      *(0.5_pr/( u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) )**0.5_pr &
          !                                 * u_prev(:,1)* du(dim+1,:,j) )
          IF(deltaMij) dq_k_E_diag(:,j) = dq_k_E_diag(:,j)*delta(:)
          !IF(deltaMij) q_k_K_diag(:,j)  = q_k_K_diag(:,j)*delta(:)
       END IF
       
       !df_correlation(:,j) = C_f * SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) * d2u_diag(:,j) & 
       !                     + C_f * 0.5_pr/SQRT(u_prev(:,1)*MAX(0.0_pr,u_prev(:,n_var_k)) ) & 
       !                            * u_prev(:,1)  * du(dim+2,:,j)
       ! Eddy viscosity scaling sqrt(k) = constant
       df_correlation(:,j) = C_f * u_prev(:,1)*SQRT(MAX(0.0_pr,u_prev(:,n_var_k))/u_prev(:,1) ) * d2u_diag(:,j) 
       IF(deltaMij) df_correlation(:,j) = df_correlation(:,j)*delta(:)
    END DO
    
    
    !SGS_production diagonal term for k-equation
    CALL Sij( v(1:ng,1:dim) ,ng, s_ij_prev(:,1:6), smod, .FALSE. )   !reuse of variables for non-traceless
    sgs_production_diag(:) = calc_sgs_production(tau_ij_ksgs_diag,S_ij_prev, nwlt )
    
    DO j = 1,dim
       shift=((j+1)-1)*ng                !MOMENTUM - constant nu_t across timestep
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + 2.0_pr*nu_t(:) * u_prev(:,1)*( 0.5_pr * SUM(d2u_diag(:,1:dim), DIM=2) - d2u_diag(:,j) /6.0_pr  )  ! The divisor of 6 is due to the second term in the strain rate tensor
    END DO
    
    
    !ADDITIONAL TERMS
    shift=((dim+2)-1)*ng                !ENERGY
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - (cv_loc*gamma_in + R_nondim)*SUM(dq_k_E_diag(:,1:dim), DIM=2) 
    
    
    shift=((n_var_k)-1)*ng !KSGS

    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - diss_sol_diag - diss_dilat_diag 

    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  + SUM(df_correlation(:,1:dim),DIM=2) 
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) & 
         - SUM(du_diag(:,1:dim)*(-R_nondim*q_k_K_diag(:,1:dim) - u_tau_ksgs_diag(:,1:3) - v(:,1:dim) - mu_const*div_tau_ksgs_diag(:,1:dim)),DIM=2) &
         + mu_const/u_prev(:,1)*SUM(d2u_diag(:,1:dim), DIM=2)  + SGS_production_diag(:)
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) *  MAX(0.0,SIGN(1.0_pr,u_prev(:,n_var_k)))  ! Account for limiters on all

    
  END SUBROUTINE SGS_full_implicit_Drhs_diag






  SUBROUTINE SGS_lagrangian_rhs (user_rhs, u_integrated, meth )!, du, d2u)
    USE penalization 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u
    !REAL (pr), DIMENSION (ng),        INTENT(IN)    :: mu_loc  !viscosity (to save computation for dynamic viscosity models) 
    INTEGER,                          INTENT(IN)    :: meth

!    REAL (pr), DIMENSION(ng)                        :: T_LM, T_MM, T_KN, T_NN
    REAL (pr), DIMENSION(ng,6)                      :: filt_in
    REAL (pr), DIMENSION(ng,3)                      :: v
    REAL (pr), DIMENSION(ng,5)                      :: diff_var
    REAL (pr), DIMENSION(ng)                        :: smod
    REAL (pr)                                       :: lowlim, highlim

    !REAL (pr), DIMENSION (ng,2*dim)                 :: F  !Energy not needed
    !REAL (pr), DIMENSION (ng,dim)                    :: F
    REAL (pr), DIMENSION (5,ng,dim)                  :: du, d2u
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

    diff_var(:,1:4) = u_integrated(:,lowlim:highlim)
    diff_var(:,5)   = nuI(:) !Penalization applied upon definition

    CALL c_diff_fast(diff_var(:,1:5), du(1:5,:,:), d2u(1:5,:,:), j_lev, ng, meth, 11, 5, 1, 5)  ! dI/dx_j


    ! Lij*Mij (and similar) and 1/T assumed explicit
    ! sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = Lij*Mij
    shift=((n_var_compressible_Ilm)-1)*ng !
    user_rhs(shift+1:shift+ng) = 0.0_pr
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ilm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ilm-lowlim+1,:,j)
       IF(imask_obstacle) user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) + du(5,:,j)*du(n_var_compressible_Ilm-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng)* ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) +  one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ilm) - u_integrated(:,n_var_compressible_Ilm))

    shift=((n_var_compressible_Imm)-1)*ng !
    user_rhs(shift+1:shift+ng) = 0.0_pr
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Imm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Imm-lowlim+1,:,j)
       IF(imask_obstacle) user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) + du(5,:,j)*du(n_var_compressible_Imm-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng)* ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) +  one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Imm) - u_integrated(:,n_var_compressible_Imm))

    shift=((n_var_compressible_Ikn)-1)*ng !
    user_rhs(shift+1:shift+ng) = 0.0_pr
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ikn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ikn-lowlim+1,:,j)
       IF(imask_obstacle) user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) + du(5,:,j)*du(n_var_compressible_Ikn-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_rhs(shift+1:shift+ng) =   user_rhs(shift+1:shift+ng)* ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_rhs(shift+1:shift+ng) =   user_rhs(shift+1:shift+ng) + one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ikn) - u_integrated(:,n_var_compressible_Ikn))

    shift=((n_var_compressible_Inn)-1)*ng !
    user_rhs(shift+1:shift+ng) = 0.0_pr
    DO j = 1,dim
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Inn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Inn-lowlim+1,:,j)
       IF(imask_obstacle) user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) + du(5,:,j)*du(n_var_compressible_Inn-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_rhs(shift+1:shift+ng) =   user_rhs(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_rhs(shift+1:shift+ng) =   user_rhs(shift+1:shift+ng) + one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Inn) - u_integrated(:,n_var_compressible_Inn))

  END SUBROUTINE SGS_lagrangian_rhs

 
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
  SUBROUTINE SGS_lagrangian_Drhs (user_Drhs, u_p, u_prev, meth)!, du, d2u, meth)
    USE penalization
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u_p, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
!    REAL (pr), DIMENSION (ng),          INTENT(IN)    :: mu_loc, mu_prev_loc
    INTEGER,                            INTENT(IN)    :: meth

    REAL (pr), DIMENSION (ng,2*dim)                  :: v


    REAL (pr), DIMENSION (ng,8+1)                      :: F
    REAL (pr), DIMENSION (8+1,ng,dim)                  :: du, d2u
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

    F(:,1:4)   = u_p(:,lowlim:highlim)
    F(:,5:8) = u_prev(:,lowlim:highlim)
    F(:,9) = nuI(:)   !penalization accounted for in definition of nuI    

    CALL c_diff_fast(F(:,1:8), du(1:9,:,:), d2u(1:9,:,:), j_lev, ng, meth, 11, 9, 1, 9)  ! dI/dx_j


    ! Lij*Mij (and similar) and 1/T assumed explicit
    ! sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = Lij*Mij
    shift=((n_var_compressible_Ilm)-1)*ng !
    user_Drhs(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ilm-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Ilm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ilm-lowlim+1,:,j)
       IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + du(9,:,j)*du(n_var_compressible_Ilm-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =   user_Drhs(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ilm) - u_p(:,n_var_compressible_Ilm))

    shift=((n_var_compressible_Imm)-1)*ng !
    user_Drhs(shift+1:shift+ng) = 0.0_pr
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Imm-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Imm-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Imm-lowlim+1,:,j)
       IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + du(9,:,j)*du(n_var_compressible_Imm-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =   user_Drhs(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + one_t_rlx1(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Imm) - u_p(:,n_var_compressible_Imm))

    shift=((n_var_compressible_Ikn)-1)*ng !
    user_Drhs(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Ikn-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Ikn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Ikn-lowlim+1,:,j)
       IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + du(9,:,j)*du(n_var_compressible_Ikn-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =   user_Drhs(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) +  one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Ikn) - u_p(:,n_var_compressible_Ikn))

    shift=((n_var_compressible_Inn)-1)*ng !
    user_Drhs(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
            - v(:,j)*du(n_var_compressible_Inn-lowlim+1+4,:,j) &
            - v(:,j+dim)*du(n_var_compressible_Inn-lowlim+1,:,j) &
            + nuI*d2u(n_var_compressible_Inn-lowlim+1,:,j)
       IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + du(9,:,j)*du(n_var_compressible_Inn-lowlim+1,:,j)
    END DO
    !IF(imask_obstacle) user_Drhs(shift+1:shift+ng) =   user_Drhs(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) +  one_t_rlx2(:) * (sgs_mdl_force_cmp(:,n_var_compressible_Inn) - u_p(:,n_var_compressible_Inn))

  END SUBROUTINE SGS_lagrangian_Drhs





  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_lagrangian_Drhs_diag (user_Drhs_diag, u_prev ,meth)!, du, d2u, meth)
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),          INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne),         INTENT(IN) :: u_prev
    !REAL (pr),                            INTENT(IN) :: mu_const   !Constant density (usually 1/Re) 
    !REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT)  :: du_prev_timestep
    !REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT)  :: du, d2u
    INTEGER,                            INTENT (IN)  :: meth

    REAL (pr), DIMENSION (ng,dim)                    :: du_diag, d2u_diag
    REAL (pr), DIMENSION (1,ng,dim)                  :: du, d2u
    REAL (pr), DIMENSION (ng, dim)                   :: v_prev
    REAL (pr), DIMENSION (ng, 1)                     :: nu_in 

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
    nu_in(:,1) = nuI(:)
    CALL c_diff_fast(nu_in(:,1), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  ! dnu/dx_j


    ! Lij*Mij (and similar) and 1/T assumed explicit
    ! sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = Lij*Mij
    shift=((n_var_compressible_Ilm)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
       IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =  user_Drhs_diag(shift+1:shift+ng) + du(1,:,j)*du_diag(:,j)
    END DO
    !IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =   user_Drhs_diag(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  - one_t_rlx1(:) 

    shift=((n_var_compressible_Imm)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
       IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =  user_Drhs_diag(shift+1:shift+ng) + du(1,:,j)*du_diag(:,j)
    END DO
    !IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =   user_Drhs_diag(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  - one_t_rlx1(:) 

    shift=((n_var_compressible_Ikn)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
       IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =  user_Drhs_diag(shift+1:shift+ng) + du(1,:,j)*du_diag(:,j)
    END DO
    !IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =   user_Drhs_diag(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  - one_t_rlx2(:) 

    shift=((n_var_compressible_Inn)-1)*ng !
    user_Drhs_diag(shift+1:shift+ng) = 0.0_pr 
    DO j = 1,dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
            - v_prev(:,j)*du_diag(:,j) &
            + nuI*d2u_diag(:,j)
       IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =  user_Drhs_diag(shift+1:shift+ng) + du(1,:,j)*du_diag(:,j)
    END DO
    !IF(imask_obstacle) user_Drhs_diag(shift+1:shift+ng) =   user_Drhs_diag(shift+1:shift+ng) * ( 1.0_pr + (1.0_pr/lagrange_porosity - 1.0_pr)*penal)
    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  - one_t_rlx2(:) 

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
    REAL (pr)            :: ttke, tSGSke, ttl_res_eng
    REAL (pr)            :: tmp1, tmp2 
    LOGICAL , SAVE       :: start = .TRUE.
    INTEGER      :: itmp1
    REAL (pr)    :: negative_frac, A_total
    REAL (pr), DIMENSION(1:nwlt)    :: backscatter_mask 



   IF(sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) THEN 
       itmp1 = COUNT(u_in(:,n_var_k) < 0.0_pr)
       tmp1 = SUM( MIN(0.0_pr,   SIGN(dA, u_in(:,n_var_k))      )    )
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
    IF (par_rank.EQ.0) THEN
       filename = TRIM(res_path)//TRIM(file_gen)//'case_sgs_compressible.log'
       PRINT *,' SGS_stats, logging at proc #0 to : ', filename
    END IF

    
    IF( ALLOCATED(dA) .AND. sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM ) THEN

       ttke = 0.5_pr * SUM( (dA(:))*(u_in(:,2)**2 + u_in(:,3)**2 + u_in(:,4)**2 )/u_in(:,1))
       CALL parallel_global_sum( REAL=ttke )

       ttl_res_eng = SUM(dA(:) * u_in(:,5))
       CALL parallel_global_sum( REAL=ttl_res_eng )
    
       tSGSke = SUM((dA(:))*u_in(:,n_var_k)) 
       CALL parallel_global_sum( REAL=tSGSke )

       IF( ALLOCATED(u_g_mdl_gridfilt_mask ) ) THEN
          tmp1 = SUM(u_g_mdl_gridfilt_mask)
          CALL parallel_global_sum( REAL=tmp1 )
          count_u_g_mdl_gridfilt_mask = INT( tmp1 )
       ELSE
          count_u_g_mdl_gridfilt_mask = -1
       ENDIF

       IF( ALLOCATED(u_g_mdl_testfilt_mask ) ) THEN
          tmp1 = SUM(u_g_mdl_testfilt_mask)
          CALL parallel_global_sum( REAL=tmp1 )
          count_u_g_mdl_testfilt_mask = INT( tmp1 )
       ELSE
          count_u_g_mdl_testfilt_mask = -1
       ENDIF


       ! Find the TKE if the dA weights have been allocated (and it is
       ! assumed that if they are allocated they have been calculated)
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *,' SGS_STATS'
          PRINT *,'***********************************************'
          WRITE(*,'(" (Approximate) TKE =",E12.5)')  ttke
          PRINT *,' total_resolved_diss = ',total_resolved_diss
          PRINT *,' total_sgs_diss = ',total_sgs_diss
       END IF
       
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *,' # points on grid filt mask = ', count_u_g_mdl_gridfilt_mask
          PRINT *,' # points on test filt mask = ', count_u_g_mdl_testfilt_mask
          PRINT *,'***********************************************'
          PRINT *,''
       END IF



!       ! only proc 0 writes the file
       IF (par_rank.EQ.0) THEN
          outputfileUNIT = 157
          OPEN (UNIT = outputfileUNIT, FILE =filename, STATUS='unknown',&
               POSITION='APPEND')
         !PRINT *,'SGS_stats(), start = ', start 
          IF( start ) THEN
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A22,A1 )' ) '%Time',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'tke',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_res_eng',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'total_Ksgs',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_res_diss',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_res_diss_scl',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_sgs_diss',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_sgs_diss_scl',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'gridfilt_mask',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'testfilt_mask',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'Psgs_dissFULL',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'Psgs_dissNOBACK',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'Psgs_diss_sclFULL',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'Psgs_diss_sclNOBACK',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'total_neg_sgs_diss',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'total_neg_sgs_diss_scl',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_diss_sol',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( A17,A1 )' ) 'ttl_diss_dilat',','
             WRITE(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( A17,A1 )' ) 'backscatter_frac',','
             !write(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( a )' ) &
             !'%Time           tke         total_Ksgs             ttl_res_diss   ttl_res_diss_scl  ttl_sgs_diss  ttl_sgs_diss_scl   gridfilt_mask  testfilt_mask   Psgs_dissFULL    Psgs_dissNOBACK    Psgs_diss_sclFULL  Psgs_diss_sclNOBACK     total_neg_sgs_diss   total_neg_sgs_diss_scl   backscatter_frac'

          END IF
          start = .FALSE.

          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E20.12,A1)') t, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') ttke, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') ttl_res_eng, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') tSGSke, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') total_resolved_diss, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') total_resolved_diss_scl, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') total_SGS_diss, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') total_SGS_diss_scl, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,I15,A1)') count_u_g_mdl_gridfilt_mask, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,I15,A1)') count_u_g_mdl_testfilt_mask, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') psgs_full, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') psgs_nobckscttr, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') psgs_scl_full, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') psgs_scl_nobckscttr, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') total_neg_sgs_diss, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') total_neg_sgs_diss_scl, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') ttl_diss_sol, ','
          WRITE(outputfileUNIT,ADVANCE='NO',FMT='(2X,E15.5,A1)') ttl_diss_dilat, ','
          WRITE(outputfileUNIT,ADVANCE='YES',FMT='(2X,E15.5,A1)') negative_frac, ','


          CLOSE(UNIT = outputfileUNIT)
       END IF

    END IF

  END SUBROUTINE SGS_compressible_stats

  SUBROUTINE  SGS_compressible_pre_process(u,ne_local,nlocal)
    IMPLICIT NONE

    INTEGER,                               INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT) :: u

    INTEGER  :: itmp1
    REAL(pr) :: min_frac
    
    REAL (pr) :: tmp1, tmp2

    IF(par_rank ==0) PRINT *, 'SGS pre_process'

    IF(it > 0) THEN
       IF(lagrangian_avg .NE. 0 ) CALL set_lagrangian_timescale(u, ne_local, nlocal) !not needed until after start of integration 

       IF ((sgsmodel_compressible .EQ. sgsmodel_compressible_LDKM) & 
            .AND. postclip_K)THEN 
          !perform a clip during pre-processing as well, adaptation after
          !post-processing can add negative values for ksgs
          u(:,n_var_k) = MAX( 0.0_pr,u(:,n_var_k))
          !u(:,n_var_k) = MAX( u(:,1)*ksgs_bc_ic,u(:,n_var_k))
       END IF
    END IF


    ! diagnostic
    IF(lagrangian_avg == 1 .AND. it > 0) THEN
       tmp1 = MINVAL(u(:,n_var_compressible_Ilm))
       tmp2 = MAXVAL(u(:,n_var_compressible_Ilm))
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMINVAL=tmp2)
       IF(par_rank == 0) PRINT *, 'MIN/MAX I_LM', tmp1, tmp2
       tmp1 = MINVAL(u(:,n_var_compressible_Imm))
       tmp2 = MAXVAL(u(:,n_var_compressible_Imm))
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMINVAL=tmp2)
       IF(par_rank == 0) PRINT *, 'MIN/MAX I_MM', tmp1, tmp2
       tmp1 = MINVAL(u(:,n_var_compressible_Ikn))
       tmp2 = MAXVAL(u(:,n_var_compressible_Ikn))
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMINVAL=tmp2)
       IF(par_rank == 0) PRINT *, 'MIN/MAX I_KN', tmp1, tmp2
       tmp1 = MINVAL(u(:,n_var_compressible_Inn))
       tmp2 = MAXVAL(u(:,n_var_compressible_Inn))
       CALL parallel_global_sum(REALMINVAL=tmp1)
       CALL parallel_global_sum(REALMINVAL=tmp2)
       IF(par_rank == 0) PRINT *, 'MIN/MAX I_NN', tmp1, tmp2
    END IF


  END SUBROUTINE SGS_compressible_pre_process

  ! Lagrangian averaging through first order explicit time integration using
  ! convective characteristic.  Ilm etc. are at current timestep, while the rest
  ! of the variables are already integrated to the next time step  
  SUBROUTINE  lagrangian_characteristic (cv_loc)
    USE parallel
!?!    USE db_tree 
    USE db_tree 
    USE field            ! In order to have access to global   u(:,1:dim) & u(:,n_var_Epsilon) & u(:,n_var_EpsilonEvol)
    USE util_vars        ! Access to x 

    IMPLICIT NONE

    REAL (pr),             INTENT(IN) :: cv_loc
    !INTEGER,                      INTENT (IN)            ::  n_var__AdpEpsSp
    !REAL (pr),                    INTENT (IN), OPTIONAL  ::  Cf


   
    
    ! Spatial Adaptive Epsilon


  
   !REAL (pr), DIMENSION (1, nwlt, dim)            ::  d__n_var_AdpEpsSp   ! 1st derivatives  of  u(n_var__AdpEpsSp)
   !REAL (pr), DIMENSION (1, nwlt, dim)            ::  d2__n_var_AdpEpsSp  ! 2nd derivatives  of  u(n_var__AdpEpsSp)
   !REAL (pr), DIMENSION (nwlt)                    ::  du_AdpEpsSp         ! sqrt( d__n_var_AdpEpsSp(1,:,1)**2  +  d__n_var_AdpEpsSp(1,:,2)**2 )

    REAL (pr)        ::  tmp1, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, tmp8, teddy_interval, nu_2
    INTEGER          ::  i, j
  
!?! LOGICAL          :: var_mask(1:n_var)
    LOGICAL          :: var_mask(1:n_var)
    LOGICAL , SAVE   :: start = .TRUE.
    
    !REAL (pr), DIMENSION (nwlt,dim) :: norm_loc
    !REAL (pr), DIMENSION (nwlt)     :: dist_loc

    REAL (pr), DIMENSION (4, nwlt, dim)            ::  dI    ! first derivative of lagrangian averaged quantities
    REAL (pr), DIMENSION (4, nwlt, dim)            ::  d2I   ! second derivative of lagrangian averaged quantities

    REAL (pr), DIMENSION (dim, nwlt)               ::  x_interpolation              ! Interpolation Location ::  ( x-u*dt ; y-v*dt ; z-w*dt )
    REAL (pr), DIMENSION (4,nwlt)                  ::  I_lagrange_prev, lagrange_terms
    INTEGER,   DIMENSION (4)                       ::  var_array_interpolation

    REAL (pr), DIMENSION(nwlt)             :: tscl_int1, tscl_int2   !timescales for explicit integration

    INTEGER :: lowlim, highlim    !upper and lower limits for integrated variables in case of different variable orders
    INTEGER :: n_var_Ilm_loc, n_var_Imm_loc, n_var_Ikn_loc, n_var_Inn_loc !variable locations in integrated array
    INTEGER :: itmp1

    ! timescale integration coefficient
    tscl_int1 = dt*one_t_rlx1/(1.0_pr + dt*one_t_rlx1)
    tscl_int2 = dt*one_t_rlx2/(1.0_pr + dt*one_t_rlx2)

    ! set up variable locations
    lowlim  = MIN(n_var_compressible_Ilm, n_var_compressible_Imm, n_var_compressible_Ikn, n_var_compressible_Inn)
    highlim = MAX(n_var_compressible_Ilm, n_var_compressible_Imm, n_var_compressible_Ikn, n_var_compressible_Inn)

    n_var_Ilm_loc = n_var_compressible_Ilm - lowlim + 1
    n_var_Imm_loc = n_var_compressible_Imm - lowlim + 1
    n_var_Ikn_loc = n_var_compressible_Ikn - lowlim + 1
    n_var_Inn_loc = n_var_compressible_Inn - lowlim + 1

    IF(highlim-lowlim .NE. 3) THEN    ! Check that all four variables are consecutive,  e.g. 4 - 1 = 3
       IF(par_rank == 0) PRINT *, "ERROR: Lagrangian Averaging, check variable ordering"
       STOP
    END IF

   !Calculate terms to be averaged
   ! In pre process, these terms are available from sgs_compressible_force
   CALL GM_terms_LDKM(u(:,n_integrated), cv_loc, n_integrated, nwlt, & 
          lagrange_terms(:,n_var_Ilm_loc),lagrange_terms(:,n_var_Imm_loc),lagrange_terms(:,n_var_Ikn_loc),lagrange_terms(:,n_var_Inn_loc))! order T_LM, T_MM, T_KN, T_NN  

    CALL c_diff_fast(u(:,lowlim:highlim), &
         dI(1:4,:,:), &
         d2I(1:4,:,:), &
               j_lev, nwlt, 1, 10, &                      !meth=1
               4 , 1, 4)


          
          ! Finding Interpolation Location ::  ( x-u*dt ; y-v*dt ; z-w*dt )
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! N O T E ::   
!!!                                   Dimension of  x_interpolation      is(1:dim,1:nwlt)
!!!                                                                                        Although
!!!                                   Dimension of  x ((global x array)) is(1:nwlt,1:dim)
!!! 
!!!                                   Assumes variable orderings of 1 - den, 2:dim+1 - Momentums
          DO i =1, dim
             IF(prd(i) == 1 ) THEN !periodic in this direction
                DO j=1, nwlt
                   IF       ( (x(j, i) - dt*u(j, i+1)/u(j,1)) < xyzlimits(1,i) )     THEN
                      x_interpolation(i, j) = xyzlimits(2,i) - abs( xyzlimits(1,i) - (x(j, i) - dt*u(j, i+1)/u(j,1)) )
                   ELSE IF  ( (x(j, i) - dt*u(j, i+1)/u(j,1)) > xyzlimits(2,i) )     THEN
                      x_interpolation(i, j) = xyzlimits(1,i) + abs( xyzlimits(2,i) - (x(j, i) - dt*u(j, i+1)/u(j,1)) )
                   ELSE
                      x_interpolation(i, j) = x(j, i) - dt*u(j, i+1)/u(j,1)
                   END IF
                END DO
             ELSE !non periodic
                x_interpolation(i, :) = x(:, i) - dt*u(:, i+1)/u(:,1)
                x_interpolation(i, :) = MAX(xyzlimits(1,i),x_interpolation(i, j))  
                x_interpolation(i, :) = MIN(xyzlimits(2,i),x_interpolation(i, j))  
              END IF
!!!!!!!!   I M P L E M E N T    T H I S 
             !x_interpolation(i, j) = xyzlimits(1,:)+MOD(x(j, :)-xyzlimits(1,:)- dt*u(j, :), xyzlimits(2,:)-xyzlimits(1,:))
             
          END DO
!!! N O T E ::   (( In Parallel ))
!!!                                
!!!                                 Question ::   -dt*u(:, 1:dim)   may point to the locations not on myRank ?
!!!                                
!!!                                 Answer   ::   very unlikely !!
!!!
!!!                                               User(s) must make sure that   -dt*u(:, 1:dim)  is small enough
!!!                                               so that it lay within the  Boundary_Zone of  myRank
!!!
!!!                                               In general, 1) CFL has been checked by the "Highest Level of Resolution"  (i.e. smallest dx);
!!!                                                              consequently,  dt*u(:, 1:dim)  should be small enough.
!!!
!!!                                                           2) Each processes has its own  Boundary_Zone  and  J_tree nodes;
!!!                                                              therefore,  x - dt*u(:, 1:dim)  should lay within the  Boundary_Zone
!!!                                                                          provided that  dt*u(:, 1:dim)  is small enough.
!!! 
!!!                                               Otherwise ....  :(
!!!                                
         ! Check all points lie on domain 
         ! NOTE: does not check validity of points
         itmp1 = 0
         DO i = 1,dim
            itmp1 = itmp1 + COUNT(x_interpolation(i,:) - xyzlimits(1,i) < 0.0_pr) 
            itmp1 = itmp1 + COUNT(x_interpolation(i,:) - xyzlimits(2,i) > 0.0_pr) 
         END DO
         CALL parallel_global_sum(INTEGER = itmp1)
         IF(itmp1 > 0) THEN  
            IF(par_rank == 0) PRINT *, 'ERROR: Lagrangian Avg - Interpolation points outside of domain:', itmp1
            STOP   
         END IF
          
          var_array_interpolation(1:4) = (/1,2,3,4/)
          
          ! Interpolate Epsilon_Old   At the   Location (x u*dt; y-v*dt; z-w*dt)
          ! interpolate ( u, du, nwlt, n_var, x_size, x, interpolation_order, var_size, var, res )   in   wavelet_filters.f90
          CALL interpolate ( u(:,lowlim:highlim), &                                   ! u(1:nwlt, 1:n_var)                        ! function
               !?!       CALL interpolate ( u(:,n_var_Epsilon), &                                   ! u(1:nwlt, 1:n_var)                        ! function
               dI(1:4,:,:), &                            ! du(1:n_var,1:nwlt,1:dim)                  ! derivatives
               nwlt, 4, nwlt, &                                         ! nwlt, n_var, x_size
               x_interpolation, &                                       ! x(1:dim,1:x_size)                         ! points to interpolate into
               1, &                                                     ! interpolation_order                       ! (order: 0, 1, 3) 
               4, &                                                     ! var_size
               var_array_interpolation, &                               ! var(1:var_size)                           ! variables to interpolate for
               I_lagrange_prev)                                         ! res(1:var_size,1:x_size)                  ! interpolation result


         !Integrate
         
         u(:,n_var_compressible_Ilm) = tscl_int1*lagrange_terms(:,n_var_Ilm_loc) + (1.0_pr - tscl_int1)*I_lagrange_prev(n_var_Ilm_loc,:)*dt 



  END SUBROUTINE lagrangian_characteristic

SUBROUTINE diffsmooth_mask(smoothu,nlocal,ne_local,methdiff,IDdiff,diffdir,Dfac_loc,delta_loc,deltadel_loc,j_sm_in,j_st_in,BCtype,boundit,SMOOTH_MASK_IN)
    !diffsmooth uses explicit solver of the diffusion eqn to smooth fields
    !written by Scott Reckinger
    !
    !PARAMETERS:
    !   smoothu      - Both input and output of field that will be smoothed
    !   nlocal       - field size (number of points in smoothu)
    !   ne_local     - number of variables in smoothu
    !   methdiff     - meth for c_diff_fast (0 or 1 for central, 2 or 3 for
    !   backward, 4 or 5 for forward; even for low order, odd for high order)
    !   IDdiff       - ID for c_diff_fast (+/- [10, 01, or 11])
    !   diffdir      - direction of diffusion (0 = all directions, [1, 2, or 3]
    !   = diffuse only in that direction)
    !   Dfac_loc     - factor applied to stability requirement for dt (1 = at
    !   stability requirement, 0.1 = one tenth of stability requirement)
    !   delta_loc    - approximate post-smoothing diffusion thickness for and
    !   input step function, used to set total diffusion time; set <0 to use
    !   deltadel_loc
    !   deltadel_loc - sets final diffusion thickness using spatial resolution
    !   (dx, dy, or dz), number of points across final thickness, used to set
    !   total diffusion time; only if delta_loc<0
    !   j_sm_in      - level to set dx, dy, and dz for smoothing; only used for
    !   deltadel_loc; set =-1 to use j_lev, set =-2 to use j_mx, set =-3 to use
    !   j_mx-1
    !   j_st_in      - level to set dx, dy, and dz for stability
    !   BCtype       - type of boundary treatment; 1=Dirichlet (use input
    !   boundary values), 2=Neumann (not implemented yet), 3=Diffuse parallel to
    !   boundary only
    !   boundit      - set .TRUE. to bound the fields by the input max and min
    !   values during diffusion smoothing
    !   SMOOTH_MASK_IN  - Optional parameter - masking function to limit smoothing
    !   to a specific part of the domain
    USE parallel
    USE share_consts
    USE wlt_trns_util_mod
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, j_sm_in, j_st_in
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(INOUT) :: smoothu
    INTEGER, INTENT(IN) :: methdiff, IDdiff, BCtype !1=Dirichlet, 2=Neumann,3=Diffuse in parallel direction to boundary
    INTEGER, INTENT(IN) :: diffdir !0=diff all direction, 1,2,3=diff direction
    LOGICAL, INTENT(IN) :: boundit !TRUE to bound solution by initial max andmin
    REAL(pr), INTENT(IN) :: Dfac_loc, delta_loc, deltadel_loc
    REAL(pr), DIMENSION (nlocal), OPTIONAL, INTENT(IN) ::SMOOTH_MASK_IN
    REAL(pr), DIMENSION (nlocal) ::smooth_mask

    REAL (pr) :: diffdt, difft, curt, mydelta
    REAL (pr), DIMENSION (ne_local) :: umax,umin
    REAL (pr), DIMENSION (dim) :: delxyz_sm, delxyz_st
    REAL (pr), DIMENSION (nlocal,ne_local*dim)     :: diff_in
    REAL (pr), DIMENSION (ne_local*dim,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim,nlocal,dim) :: d2u
    INTEGER :: Nt, tstp, i, ii, j_sm, j_st
    INTEGER, PARAMETER :: meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

!        PRINT *, 'diffsmooth: start'
        smooth_mask(:) = 1.0_pr
        IF(PRESENT(SMOOTH_MASK_IN)) smooth_mask = SMOOTH_MASK_IN
        IF (boundit) THEN
          DO i=1,ne_local
             umax(i)=MAXVAL(smoothu(:,i)*smooth_mask)
             umin(i)=MINVAL(smoothu(:,i)*smooth_mask)
             CALL parallel_global_sum (REALMAXVAL=umax(i))
             CALL parallel_global_sum (REALMINVAL=umin(i))
          END DO
       END IF
       j_sm=j_sm_in
       j_st=j_st_in
       IF (j_sm==-1) j_sm=j_lev
       IF (j_sm==-2) j_sm=j_mx
       IF (j_sm==-3) j_sm=j_mx-1
       delxyz_st(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_st-1),pr)
       !delxyz_st = L/N in every direction on j_st (for stability)
       delxyz_sm(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_sm-1),pr)
       !delxyz_sm = L/N in every direction on j_sm (for smoothing)
       IF (diffdir .EQ. 0) THEN
          diffdt=Dfac_loc/2.0_pr/(SUM(1.0_pr/delxyz_st(:)**2))
       ELSE
          diffdt=Dfac_loc/2.0_pr*delxyz_st(diffdir)**2
       END IF
       mydelta=delta_loc
       IF (mydelta .LT. 0.0_pr) mydelta=deltadel_loc*delxyz_sm(1)
       difft=mydelta**2/4.0_pr/pi
       Nt=CEILING(difft/diffdt)
       tstp=0
       curt=0.0_pr
       DO WHILE(curt.lt.difft)
          curt=curt+diffdt
          tstp=tstp+1
          CALL c_diff_fast(smoothu(:,1:ne_local), du(1:ne_local,:,:),d2u(1:ne_local,:,:), j_lev, nlocal, methdiff, IDdiff, ne_local, 1, ne_local)
          DO i=1,ne_local
             i_p_face(0) = 1
             DO ii=1,dim
                i_p_face(ii) = i_p_face(ii-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                IF(nloc > 0 ) THEN
                   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only throughboundary points
                      IF (BCtype .EQ. 3) THEN !diffuse parallel to boundaries
                         IF (diffdir .EQ. 0) THEN
                            smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*SUM(d2u(i,iloc(1:nloc),:),DIM=2)*smooth_mask(iloc(1:nloc))
                         ELSE
                            smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*d2u(i,iloc(1:nloc),diffdir)*smooth_mask(iloc(1:nloc))
                         END IF
                         DO ii=1,dim
                            IF ( (ABS(face(ii))==1) .AND. (diffdir==0 .OR.diffdir==ii) )smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)-diffdt*d2u(i,iloc(1:nloc),ii)*smooth_mask(iloc(1:nloc))
                         END DO
                     ELSE IF (BCtype .EQ. 2) THEN !Nuemann BCs

                      END IF !IF BCtype==1, Dirichlet conditions require nothingto be done on boundaries
                   ELSE
                      IF (diffdir .EQ. 0) THEN
                         smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*SUM(d2u(i,iloc(1:nloc),:),DIM=2)*smooth_mask(iloc(1:nloc))
                      ELSE
                         smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*d2u(i,iloc(1:nloc),diffdir)*smooth_mask(iloc(1:nloc))
                      END IF
                   END IF
                END IF
             END DO
          END DO
          IF (boundit) THEN
             DO i=1,ne_local
                smoothu(:,i) = smoothu(:,i)*(1.0_pr-smooth_mask(:))+smooth_mask(:)*MIN(umax(i),MAX(umin(i),smoothu(:,i)))
             END DO
          END IF
       END DO
!       PRINT *,'diffsmooth: finish',tstp,diffdt,curt,difft
  END SUBROUTINE diffsmooth_mask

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

      u(:,n_var_k) = MAX( 0.0_pr,u(:,n_var_k))
      !u(:,n_var_k) = MAX( u(:,1)*ksgs_bc_ic,u(:,n_var_k))

       itmp1 = COUNT( u(:,n_var_k) == u(:,1)*ksgs_bc_ic  )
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

       IF( ALLOCATED(nu_t) )           DEALLOCATE( nu_t )
                                       ALLOCATE(   nu_t(1:nlocal) )

       IF(C_pi_type .EQ. 10) THEN
          IF( ALLOCATED(alpha_YBIII) )    DEALLOCATE( alpha_YBIII )
                                          ALLOCATE(   alpha_YBIII(1:nlocal,1:dim) )
       END IF

       IF(lagrangian_avg .NE. 0) THEN
          IF( ALLOCATED(nuI) )            DEALLOCATE( nuI )
                                          ALLOCATE(  nuI(1:nlocal) )
          IF( ALLOCATED(one_t_rlx1) )     DEALLOCATE( one_t_rlx1 )
                                          ALLOCATE(  one_t_rlx1(1:nlocal) )
          IF( ALLOCATED(one_t_rlx2) )     DEALLOCATE( one_t_rlx2 )
                                          ALLOCATE(  one_t_rlx2(1:nlocal) )
       END IF

   
    END IF
    sgs_mdl_force_cmp = 0.0_pr ! setting SGS force to zero for different SGS_TimeIntegrationType
   

       IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *,' Reallocating completed' 
 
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
    ! this is for uniform mesh, for streched meshes use DB_get_all_local_h,
    ! ERIC: this appears to be for ANY mesh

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
    
    IF (verb_level.GT.0)         CALL disp_extrema('MINMAX delta  = ',MINVAL(delta(:)),MAXVAL(delta(:) )  )
   
   
    IF(C_pi_type .EQ. 10) THEN
       DO i = 1,dim
          alpha_YBIII(:,i) = mxyz(i)  * ( 1.0_pr/PRODUCT(mxyz(1:dim)) )**(1.0_pr/REAL(dim,pr)) * delta(:)    ! h_i
       END DO
       alpha_YBIII(:,:) = (alpha_YBIII(:,:)*2.0_pr)**2/24.0_pr    ! Based on an implicit Gaussian filter with width = 2X grid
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
  SUBROUTINE  sgs_compressible_force ( u_in, nlocal, mu_loc, kappa_loc, cv_loc, a0_in, gamma_in, R_nondim)
    USE parallel
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr),                                  INTENT (IN)    :: cv_loc, a0_in, R_nondim, gamma_in
    REAL (pr), DIMENSION (nlocal),              INTENT (IN)    :: mu_loc, kappa_loc   ! spatial viscosity and conductivity TODO:Possibly make global for the module once method verified
    
    IF ( sgsmodel_compressible == sgsmodel_compressible_LDKM ) THEN
       CALL  sgs_compressible_force_LDKM ( u_in, nlocal, mu_loc, kappa_loc, cv_loc, a0_in, gamma_in, R_nondim)
    ELSE IF (sgsmodel_compressible == sgsmodel_compressible_GDM .OR. sgsmodel_compressible == sgsmodel_compressible_fixSM) THEN
       CALL sgs_compressible_force_GDM ( u_in, nlocal, mu_loc, kappa_loc, cv_loc, a0_in, gamma_in, R_nondim)
    ELSE
       IF (par_rank .EQ. 0) PRINT *, "WARNING, NO MODEL SELECTED: not sure how you got here, check logic..."
       STOP  
    END IF

  END SUBROUTINE  sgs_compressible_force


  ! FOR LDKM ONLY
  SUBROUTINE  sgs_compressible_force_LDKM ( u_in, nlocal, mu_loc, kappa_loc, cv_loc, a0_in, gamma_in, R_nondim)
    USE util_vars        ! dA
    USE parallel
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr),                                  INTENT (IN)    :: cv_loc, a0_in, R_nondim, gamma_in
    REAL (pr), DIMENSION (nlocal),              INTENT (IN)    :: mu_loc, kappa_loc   ! spatial viscosity and conductivity TODO:Possibly make global for the module once method verified

    INTEGER                              :: idim, i, j, ie, deriv_meth_sgs
    REAL (pr), DIMENSION (12,nlocal,dim)  :: du, d2u   ! for vector derivatives
    REAL (pr), DIMENSION (nlocal, 12)     :: tmp_vars  ! for taking advantage ofvector derivatives
    REAL (pr), DIMENSION (nlocal, dim)   :: v         ! Favre-averaged velocity for S_ij
    REAL (pr), DIMENSION (1:nlocal,6)    :: tau_ij, S_ij, Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,dim)  :: q_k 
    REAL (pr), DIMENSION (nlocal)        :: Smod, Smod_traceless !turbulent eddy viscosity, |S|
    REAL (pr), DIMENSION (1:nlocal,dim)  :: f_correlation
    REAL (pr), DIMENSION (1:nlocal)      :: grad_f
    REAL (pr), DIMENSION (1:nlocal)      :: resolved_dissipation, sgs_production
    REAL (pr), DIMENSION (1:nlocal)      :: diss_sol, diss_dilat, p_dilatation

    REAL (pr), DIMENSION (1:nlocal,3)        :: u_tau

    REAL(pr)                                    :: tmp1, tmp2
    LOGICAL,   SAVE                      :: init_flag_lagrange = .TRUE. !true if we are initializing the model
    LOGICAL,   SAVE                      :: init_flag_k = .TRUE. !true if we are initializing the model
    ! Spatial Adaptive Epsilon
    !REAL (pr), DIMENSION (nlocal)        :: Local_Resolved_Dissipation

    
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
   
    ! check initialization
    IF( .NOT.(ksgs_initialize) .AND. IC_restart_mode .NE. 0 ) init_flag_k = .FALSE.
    IF( .NOT.(lagrange_initialize) .AND. IC_restart_mode .NE. 0) init_flag_lagrange = .FALSE.
    IF(IC_restart_mode == 1 .OR. IC_restart_mode == 2 ) THEN !Hard/soft restart overrides above
       init_flag_lagrange = .FALSE.
       init_flag_k        = .FALSE.
    END IF 

 
    !Calculate Velocity and stress here:
    DO j = 1,dim
       v(:,j) = u_in(:,j+1)/u_in(:,1)
    END DO
    CALL Sij( v(:,1:3),nlocal, S_ij, Smod, .FALSE. )                    ! Smod needed for GDM, Sij needed for k-eqn    
    !CALL Sij( v(:,1:3),nlocal, Sij_traceless, Smod_traceless, .TRUE. ) !to pass to modeling subroutines to save computation
    Smod_traceless = SUM( S_ij(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
    Sij_traceless = S_ij
    DO idim = 1, dim	
       Sij_traceless(:,idim) = Sij_traceless(:,idim) - Smod_traceless ! makes it traceless
    END DO
    Smod_traceless =  SQRT( 2.0_pr*SUM( Sij_traceless(:,1:dim)**2, DIM=2) + &
                4.0_pr*SUM( Sij_traceless(:,dim+1:dim*(dim+1)/2)**2, DIM=2) )

    deriv_meth_sgs = 1  ! define deriviative method to use (see c_diff_fast )
   
    
    !
    ! Find total resolved diss even if we are not using a model
    !
    
    resolved_dissipation(:) = 2.0_pr * mu_loc(:) * SUM(Sij_traceless(:,1:dim)*S_ij(:,1:dim), DIM = 2) + &
                              4.0_pr * mu_loc(:) * SUM(Sij_traceless(:,dim+1:6)*S_ij(:,dim+1:6), DIM = 2)!local resolved dissipation
    total_resolved_diss = SUM((dA(:))*resolved_dissipation(:)) 
    CALL parallel_global_sum( REAL=total_resolved_diss )
    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
       EpsSpatial_Forcing_TimeScale = SUM( dA * abs(Smod_traceless)) 
       CALL parallel_global_sum( REAL=EpsSpatial_Forcing_TimeScale)
       EpsSpatial_Forcing_TimeScale = EpsSpatial_Forcing_TimeScale / ( SQRT(2.0_pr) * sumdA_global )

       call Set_Local_RD( resolved_dissipation, nlocal )
    END IF
    
    
    !ERIC: optimize to not compute sgs_mdl_force terms when an implicit
    ! method is used
   
    IF( init_flag_k) CALL initialize_LDKM(u_in, nlocal, n_integrated)

    IF( lagrangian_avg .NE. 0) THEN 
       ! set explicit terms for lagrangian path averaging (differential form)
       ! and/or
       ! initialize
       CALL SGS_compressible_lagrangian_avg_terms(u_in, cv_loc, Smod_traceless, n_integrated, nlocal, init_flag_lagrange) !nuI is set at every timestep 
    END IF


    ! ERIC: how is lagrangian dealt with?

    !No variables passed to subroutine
    ! q_k ~ rho [T u_k] + rho [T][u_k]
        
    !Calculate coefficients and models (model terms are disregarded for implicit integration) 
    CALL sgs_compressible_LDKM_model( u_in(1:nlocal,1:n_integrated), tau_ij, q_k , mu_loc, kappa_loc, cv_loc, gamma_in, Sij_traceless, n_integrated, nlocal )   !ERIC: verify cp_loc is proper 
    CALL sgs_compressible_LDKM_residual_terms( u_in, f_correlation, diss_sol, diss_dilat, p_dilatation, mu_loc, a0_in, R_nondim, cv_loc, Sij_traceless, n_integrated, nlocal) 
      
    ! SGS_dissipation = -tau_ij * Sij
    ! calculate here for VT - any model (also needed later for LDKM)
    ! ERIC: put control flag for VT/model and/or move aboce, somewhere better
    ! to put this? 
    sgs_production(:) = calc_sgs_production(tau_ij,S_ij, nlocal)
       
    total_sgs_diss = SUM((dA(:))*sgs_production(:))
    CALL parallel_global_sum( REAL=total_sgs_diss )
    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
       call Set_Local_SGSD( sgs_production, nlocal )
    END IF
    ! Percent SGS - backscatter ignored
    psgs_nobckscttr  = calc_Psgs_diss( resolved_dissipation, sgs_production, .FALSE., nwlt) 
    psgs_full        = calc_Psgs_diss( resolved_dissipation, sgs_production, .TRUE., nwlt) 
    total_neg_sgs_diss = SUM(dA(:)*MAX(sgs_production, 0.0_pr)) ! negative 
    CALL parallel_global_sum( REAL=total_neg_sgs_diss )

    IF( mdl_int_type .LE. 3 ) THEN  ! calculate sgs_mdl_forcing for explicit terms 

       tmp_vars(:,1:6) = tau_ij(:,1:6) 
       tmp_vars(:,7:9) = q_k(:,1:3)
       tmp_vars(:,10:12)  = f_correlation(:,1:3) 
       CALL c_diff_fast(tmp_vars(:,1:12), du(1:12,:,:), d2u(1:12,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 12, 1, 12 )  ! d tau/dx_i
 
       !using standard compressible variable orderings:  den, u, v, w, eng, k
       !CALL c_diff_fast(tau_ij(:,1:6), du(1:6,:,:), d2u(1:6,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 6, 1, 6)  ! d tau/dx_i
       sgs_mdl_force_cmp(:,2) =  du(1,:,1)                                                          ! d tau_11/dx_1
       sgs_mdl_force_cmp(:,3) =  du(2,:,2)                                                          ! d tau_22/dx_2
       sgs_mdl_force_cmp(:,4) =  du(3,:,3)                                                          ! d tau_33/dx_3
       sgs_mdl_force_cmp(:,2) =  sgs_mdl_force_cmp(:,2) + du(4,:,2)                                ! d tau_11/dx_1 + d tau_12/dx_2
       sgs_mdl_force_cmp(:,3) =  sgs_mdl_force_cmp(:,3) + du(4,:,1)                                ! d tau_22/dx_2 + d tau_21/dx_1
       sgs_mdl_force_cmp(:,2) =  sgs_mdl_force_cmp(:,2) + du(5,:,3)                                ! d tau_11/dx_1 + d tau_12/dx_2 + d tau_13/dx_3
       sgs_mdl_force_cmp(:,4) =  sgs_mdl_force_cmp(:,4) + du(5,:,1)                                ! d tau_33/dx_3 + d tau_31/dx_1
       sgs_mdl_force_cmp(:,3) =  sgs_mdl_force_cmp(:,3) + du(6,:,3)                                ! d tau_22/dx_2 + d tau_21/dx_1 + d tau_23/dx_3
       sgs_mdl_force_cmp(:,4) =  sgs_mdl_force_cmp(:,4) + du(6,:,2)                                ! d tau_33/dx_3 + d tau_31/dx_1 + d tau_32/dx_2
       
       !CALL c_diff_fast(q_k(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d tau_23/dx_i
       
       !d q_k / d x_k   
       sgs_mdl_force_cmp(:,5) = du(7,:,1)
       sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + du(8,:,2)
       sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + du(9,:,3)
       sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5)*(R_nondim + cv_loc*gamma_in)  !  (c_p + R)* grad(q_j) 

       ! Triple correlation df_j/dx_j model term       
       sgs_mdl_force_cmp(:,n_var_k) = du(10,:,1)
       sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) + du(11,:,2)
       sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) + du(12,:,3)


       IF( mdl_int_type .LE. 2 ) THEN  ! need transport terms for explict time integration
          !--------- Explicit TRANSPORT TERMS---------------------------------------------------------
          !ERIC: double check that all terms are accounted for, and only once
       
          IF (verb_level .GT. 0) THEN
             IF (par_rank .EQ. 0) PRINT *, ''
             IF (par_rank .EQ. 0) PRINT *, 'LDKM before Transport and ksgs dissipation terms'
             DO i = 1,n_integrated
                IF (par_rank .EQ. 0) PRINT *, 'EQ ', i
                CALL disp_extrema('sgs_mdl_force_cmp ',MINVAL(sgs_mdl_force_cmp(:,i) ),MAXVAL(sgs_mdl_force_cmp(:,i))  )
             END DO
          END IF
          
          !KSGS: - d/dx_j (tauij u_i) + tau_ij S_ij
          IF(C_f_type .EQ. 0 ) THEN   !ERIC: coordinate with implicit
             !ERIC: this cancels with expansion of f_correlation (Pomraning 2002) 
             !ERIC: coordinate with u_tau term after q_k term 
             sgs_mdl_force_cmp(:,n_var_k) = 0.0_pr 
             IF( par_rank .EQ. 0) PRINT *, 'CHECK: f_correlation canceled with u_i * tau_ij'
          END IF
   
          ! div(q_k) on ksgs
          DO j = 1,3 
             sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) - R_nondim*du(j+6,:,j)  !KSGS: R dq_dx   !ERIC: double check the sign with the q_k term in the enrgy eqn
          END DO
             
          IF(C_f_type .NE. 0 ) THEN
             !ERIC: coordinate with term canceling above q_k term 
             u_tau(:,:) = calc_u_tau( v(:,1:dim), tau_ij, nlocal)
             CALL c_diff_fast(u_tau(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d tau_23/dx_i
             DO j = 1,3
                sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + du(j,:,j)        !KSGS: - d/dx_j (tauij u_i)           
                sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) - du(j,:,j)        !KSGS: - d/dx_j (tauij u_i)          
             END DO
          END IF
   
   
          !KSGS: + tau_ij S_ij
          ! sgs_dissipation calculated earlier
          sgs_mdl_force_cmp(:,5)       = sgs_mdl_force_cmp(:,5)       + sgs_production(:)
          sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) - sgs_production(:)
          IF(verb_level .GT. 0) CALL disp_extrema('min/max( sgs_production_energy term):explicit = ',MINVAL( sgs_production(:) ),MAXVAL(sgs_production(:) )  )
             
          !Triple correlation + d^2 (tau_ij/rho)/dx_i dx_j
          DO i = 1,6
             tmp_vars(:,i) = tau_ij(:,i)/u_in(:,1) 
          END DO
          CALL c_diff_fast(tmp_vars(:,1:6), du(1:6,:,:), d2u(1:6,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 6, 1, 6)  ! d f/dx
          
          IF(.FALSE.) CALL disp_extrema('min/max EXPLICIT mu_loc = ',MINVAL( mu_loc ),MAXVAL( mu_loc )  )
         
          !Re-use of variable    
          tmp_vars(:,1) = - mu_loc*(du(1,:,1) + du(4,:,2) +du(5,:,3))
          tmp_vars(:,2) = - mu_loc*(du(4,:,1) + du(2,:,2) +du(6,:,3))
          tmp_vars(:,3) = - mu_loc*(du(5,:,1) + du(6,:,2) +du(3,:,3))
             
             
          CALL c_diff_fast(tmp_vars(:,1:3), du(1:3,:,:), d2u(1:3,:,:), j_lev, nlocal, deriv_meth_sgs, 10, 3, 1, 3)  ! d f/dx
          DO j = 1,dim
             !sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) - du(j,:,j)! ENERGY:  -df_j/dx_j   unneeded when energy equation is resolved energy
             sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) + du(j,:,j)! K_SGS:   -df_j/dx_j
          END DO
             
          !DISSIPATION AND DILATATION
          sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) + p_dilatation(:)  !ENRGY: - dilatational dissipation + pressure dilatation
          sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) - p_dilatation(:) 
             
          IF(mdl_int_type .EQ. 1) THEN  !Fully explicit
             sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5) - diss_sol(:)
             sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) + diss_sol(:) + diss_dilat(:)         !K_SGS:  -PI + eps_s + eps_C
             ttl_diss_sol = SUM(diss_sol)
             CALL parallel_global_sum( REAL=ttl_diss_sol )
             ttl_diss_dilat = SUM(diss_dilat)
             CALL parallel_global_sum( REAL=ttl_diss_dilat )
          END IF
          !sgs_mdl_force_cmp(:,n_var_k) = sgs_mdl_force_cmp(:,n_var_k) + diss_sgs(:) + diss_dilat(:)        !ERIC: OMIT PRESSURE DILATATION TERM 
          !IF(par_rank ==0) PRINT *, 'pressure dilatation term omitted from sgs_mdl_force_cmp'          
   
       END IF  !mdl_int_type .EQ. 1 or 2

    END IF     !mdl_int_type .EQ. 1 or 2 or 3
  
    IF (verb_level .GT. 0) THEN
       IF (par_rank .EQ. 0) PRINT *, ''
       DO i = 1,n_integrated
          IF (par_rank .EQ. 0) PRINT *, 'EQ ', i
          CALL disp_extrema('sgs_mdl_force_cmp ',MINVAL(sgs_mdl_force_cmp(:,i) ),MAXVAL(sgs_mdl_force_cmp(:,i))  )
       END DO
       IF (par_rank .EQ. 0) PRINT *, ''
    END IF
    
    
    init_flag_k        = .FALSE.
    init_flag_lagrange = .FALSE.

  END  SUBROUTINE sgs_compressible_force_LDKM
  

  ! FOR GDM ONLY 
  ! take derivatives of tau and q, and set up model forcing term

  ! calculate sgs model forcing term
  ! user_sgs_force is called in the beginning of each times step in time_adv_cn().
  ! THE sgs forcign is stored for the time step in sgs_mdl_force_cmp(1:nlocal,1:n_integrated)
  ! where nlocal should be nwlt.
  ! 
  ! Accesses u from field module, 
  !          j_lev from wlt_vars module,
  !
  SUBROUTINE  sgs_compressible_force_GDM ( u_in, nlocal, mu_loc, kappa_loc, cv_loc, a0_in, gamma_in, R_nondim)
    USE util_vars        ! dA
    USE parallel
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr),                                  INTENT (IN)    :: cv_loc, a0_in, R_nondim, gamma_in
    REAL (pr), DIMENSION (nlocal),              INTENT (IN)    :: mu_loc, kappa_loc   ! spatial viscosity and conductivity TODO:Possibly make global for the module once method verified

    INTEGER                              :: idim, i, j, ie, deriv_meth_sgs
    REAL (pr), DIMENSION (6,nlocal,dim)  :: du, d2u   !for vector derivatives
    REAL (pr), DIMENSION (nlocal, dim)   :: v         ! Favre-averaged velocity for S_ij
    REAL (pr), DIMENSION (1:nlocal,6)    :: tau_ij, S_ij, Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,dim)      :: q_k 
    REAL (pr), DIMENSION (nlocal)            :: Smod, Smod_traceless !turbulent eddy viscosity, |S|
    REAL (pr), DIMENSION (1:nlocal)          :: resolved_dissipation, sgs_production


    REAL(pr)                                    :: tmp1, tmp2
    ! Spatial Adaptive Epsilon
    !REAL (pr), DIMENSION (nlocal)        :: Local_Resolved_Dissipation

    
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
   
    !Calculate Velocity and stress here:
    DO j = 1,dim
       v(:,j) = u_in(:,j+1)/u_in(:,1)
    END DO
    CALL Sij( v(:,1:3),nlocal, S_ij, Smod, .FALSE. )                    ! Smod needed for GDM, Sij needed for k-eqn    
    !CALL Sij( v(:,1:3),nlocal, Sij_traceless, Smod_traceless, .TRUE. ) !to pass to modeling subroutines to save computation
    Smod_traceless = SUM( S_ij(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
    Sij_traceless = S_ij
    DO idim = 1, dim	
       Sij_traceless(:,idim) = Sij_traceless(:,idim) - Smod_traceless ! makes it traceless
    END DO
    Smod_traceless =  SQRT( 2.0_pr*SUM( Sij_traceless(:,1:dim)**2, DIM=2) + &
                4.0_pr*SUM( Sij_traceless(:,dim+1:dim*(dim+1)/2)**2, DIM=2) )

    deriv_meth_sgs = 1  ! define deriviative method to use (see c_diff_fast )
   
    
    !
    ! Find total resolved diss even if we are not using a model
    !
    
    resolved_dissipation(:) = 2.0_pr * mu_loc(:) * SUM(Sij_traceless(:,1:dim)*S_ij(:,1:dim), DIM = 2) + &
                              4.0_pr * mu_loc(:) * SUM(Sij_traceless(:,dim+1:6)*S_ij(:,dim+1:6), DIM = 2)!local resolved dissipation
    total_resolved_diss = SUM((dA(:))*resolved_dissipation(:)) 
    CALL parallel_global_sum( REAL=total_resolved_diss )
    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
       EpsSpatial_Forcing_TimeScale = SUM( dA * abs(Smod_traceless)) 
       CALL parallel_global_sum( REAL=EpsSpatial_Forcing_TimeScale)
       EpsSpatial_Forcing_TimeScale = EpsSpatial_Forcing_TimeScale / ( SQRT(2.0_pr) * sumdA_global )

       call Set_Local_RD( resolved_dissipation, nlocal )
    END IF
    

       !No variables passed to subroutine
       ! q_k ~ rho [T u_k] + rho [T][u_k]
        
       !Calculate tau_ij and q_j
       ! Dimensions on u_in listed explicitly to account for possible
       ! usage of characteristic-based volume penalization
        CALL sgs_compressible_GDM_model( u_in(1:nlocal,1:(dim+2)), tau_ij, q_k , mu_loc, cv_loc, S_ij, Smod, nlocal )   
       
       ! SGS_dissipation = -tau_ij * Sij
       ! calculate here for VT - any model (also needed later for LDKM)
       ! ERIC: put control flag for VT/model and/or move aboce 
       sgs_production(:) = calc_sgs_production(tau_ij,S_ij, nlocal)
       
       total_sgs_diss = SUM((dA(:))*sgs_production(:))
       CALL parallel_global_sum( REAL=total_sgs_diss )
       ! Spatial Adaptive Epsilon
       IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
          call Set_Local_SGSD( sgs_production, nlocal )
       END IF
       ! Percent SGS - backscatter ignored
       psgs_nobckscttr  = calc_Psgs_diss( resolved_dissipation, sgs_production, .FALSE., nwlt) 
       psgs_full        = calc_Psgs_diss( resolved_dissipation, sgs_production, .TRUE., nwlt) 
       total_neg_sgs_diss = SUM(dA(:)*MAX(sgs_production, 0.0_pr)) ! negative 
       CALL parallel_global_sum( REAL=total_neg_sgs_diss )
       
 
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
       sgs_mdl_force_cmp(:,5) = sgs_mdl_force_cmp(:,5)*cv_loc*gamma_in 
       
       !-----------------------------------------------------------
       
       IF (verb_level .GT. 0) THEN
          IF (par_rank .EQ. 0) PRINT *, ''
          IF (par_rank .EQ. 0) PRINT *, 'before LDKM terms'
          DO i = 1,n_integrated
             IF (par_rank .EQ. 0) PRINT *, 'EQ ', i
             CALL disp_extrema('sgs_mdl_force_cmp ',MINVAL(sgs_mdl_force_cmp(:,i) ),MAXVAL(sgs_mdl_force_cmp(:,i))  )
          END DO
       END IF
       
       IF (verb_level .GT. 0) THEN
          IF (par_rank .EQ. 0) PRINT *, ''
          DO i = 1,n_integrated
             IF (par_rank .EQ. 0) PRINT *, 'EQ ', i
             CALL disp_extrema('sgs_mdl_force_cmp ',MINVAL(sgs_mdl_force_cmp(:,i) ),MAXVAL(sgs_mdl_force_cmp(:,i))  )
          END DO
          IF (par_rank .EQ. 0) PRINT *, ''
       END IF
    
  END  SUBROUTINE sgs_compressible_force_GDM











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
  SUBROUTINE sgs_compressible_GDM_model( u_in, tau_ij, q_k, mu_loc, cv_loc, S_ij, Smod, nlocal) 
    USE util_vars        ! dA
    USE parallel
    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
    
    IMPLICIT NONE
    INTEGER,                               INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (1:nlocal,dim+2), INTENT (IN)    :: u_in
    REAL (pr), DIMENSION (1:nlocal,6),     INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal,dim),   INTENT (INOUT) :: q_k
    REAL (pr), DIMENSION (1:nlocal),       INTENT (IN)    :: Smod           ! |S|
    REAL (pr), DIMENSION (1:nlocal,6),     INTENT (IN)    :: S_ij           ! S_ij  - trace removed explicitly
    REAL (pr),                             INTENT (IN)    :: cv_loc         ! specific heat to compute temperature
    REAL (pr), DIMENSION (1:nlocal),       INTENT (IN)    :: mu_loc    ! dynamic viscosity (nondimensional)

    REAL (pr)  :: Cs, pra_t, Ciso

    
    REAL (pr), DIMENSION (1:nlocal,6) :: S2_ij
    REAL (pr), DIMENSION (1:nlocal)   :: Smod2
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
       !CALL Sij( filt_in(:,1:3),nlocal, S_ij, Smod, .FALSE. )    !
       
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
          IF (par_rank.EQ.0) PRINT *, ' Dyn_Smag number of points of (nu +  nu_t(:)) < 0.0   = ', itmp1
          CALL disp_extrema('nu_t after clipping: MINMAXVAL (nu_t(:) )',MINVAL( nu_t(:) ),MAXVAL( nu_t(:) ))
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
          CALL disp_extrema( 'Pra num/denom:  min/max( Cs*N_k*N_k )) = ',  minval((  Cs * SUM( N(:,1:3)**2.0_pr,DIM=2 )     )) , maxval((  Cs * SUM( N(:,1:3)**2.0_pr,DIM=2 )     )) )
          CALL disp_extrema( 'Pra num/denom:  min/max(    K_k*N_k )) = ', minval(( SUM(K(:,1:3)*N(:,1:3), DIM=2   )   )), maxval(( SUM(K(:,1:3)*N(:,1:3), DIM=2   )   )) ) 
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

  SUBROUTINE initialize_LDKM(u_in, nlocal, ne_local)
     IMPLICIT NONE
     INTEGER,                                   INTENT(IN)    :: nlocal, ne_local
     REAL (pr), DIMENSION(1:nlocal,1:ne_local), INTENT(INOUT) :: u_in

     REAL (pr), DIMENSION(1:nlocal,1:6)  :: filt_in, L
     REAL (pr), DIMENSION(1:nlocal)      :: ksgs_initial, rho2

     REAL (pr) :: tmp1, tmp2
     INTEGER :: j

     IF (verb_level.GT.0 .AND. par_rank.EQ.0)  PRINT *,'Initializing Ksgs'

     ! ******************* Krts Lii *****************
     !Test filter to calculate L
     filt_in(:,1) = u_in(:,1)  !rho 
     filt_in(:,2) = u_in(:,2)  !rho*u
     filt_in(:,3) = u_in(:,3)  !rho*v
     filt_in(:,4) = u_in(:,4)  !rho*w
     !filt_in(:,5) = u_in(:,n_var_k)/u_in(:,1)  !possibly filter rho*k_sgs if ksgs2 is no longer needed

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

     ksgs_initial(:) = MAX(u_in(:,1)*ksgs_bc_ic,0.5*SUM(L(:,1:dim),DIM=2))  !initialize k based on krts (clipped)
     ! **************** END Krts Lii *****************


     ! ******************* Krts (Chai 2012) *****************

!!$     filt_in(:,1) = u_in(:,1)  !rho 
!!$     filt_in(:,2) = u_in(:,2)  !rho*u
!!$     filt_in(:,3) = u_in(:,3)  !rho*v
!!$     filt_in(:,4) = u_in(:,4)  !rho*w
!!$     
!!$     filt_in(:,5) = 0.0_pr
!!$     DO j = 1,3
!!$        filt_in(:,5) = filt_in(:,5) + (u_in(:,1+j)/u_in(:,1))**2    ! [(u_i)(u_i)]
!!$     END DO
!!$     
!!$     CALL mdl_filt_by_type(filt_in(:,1:5),5,TESTfilter)
!!$     
!!$     ksgs_initial = 0.5_pr*filt_in(:,5)     !0.5*[(u_i)(u_i)]
!!$     DO j = 1,3
!!$        ksgs_initial = ksgs_initial - 0.5_pr*filt_in(:,1+j)/filt_in(:,1)    !krts:  0.5*[(u_i)(u_i)] - 0.5*[u_i][u_i]
!!$     END DO
!!$     ksgs_initial(:) = ksgs_initial(:)*u_in(:,1)
     ! **************** END Krts (Chai 2012) *****************


     u_in(:,n_var_k) = ksgs_initial(:)
     
     IF(verb_level .NE. 0) THEN
        CALL disp_extrema('MAX/MIN initial rho ksgs (before filtering):',MINVAL(u_in(:,n_var_k)),MAXVAL(u_in(:,n_var_k))  )
        CALL disp_extrema('MAX/MIN initial ksgs (after filtering):', MINVAL(u_in(:,n_var_k)/u_in(:,1)), MAXVAL(u_in(:,n_var_k)/u_in(:,1))  )
     END IF
     
     CALL local_lowpass_filt( ksgs_initial(:), j_lev, nlocal, 1, 1, 1,&
          lowpassfilt_support, lowpass_filt_type, tensorial_filt)
     
     u_in(:,n_var_k) = ksgs_initial(:)
     
     IF(verb_level .NE. 0) THEN
        CALL disp_extrema('MAX/MIN initial rho ksgs (after filtering):',MINVAL(u_in(:,n_var_k)),MAXVAL(u_in(:,n_var_k))  )
        IF(par_rank .EQ. 0)           PRINT *, ''
     END IF


  END SUBROUTINE initialize_LDKM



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
  SUBROUTINE sgs_compressible_LDKM_model( u_in, tau_ij, q_k, mu_loc, kappa_loc, cv_loc, gamma_loc, Sij_traceless, ne_local, nlocal) 
    USE util_vars        ! dA 
    USE parallel
    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
    
    IMPLICIT NONE
    INTEGER,                                  INTENT (IN)     :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,ne_local), INTENT (INOUT)  :: u_in
    REAL (pr), DIMENSION (1:nlocal,6),        INTENT (IN)     :: Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,6),        INTENT (OUT)    :: tau_ij
    REAL (pr), DIMENSION (1:nlocal,dim),      INTENT (OUT)    :: q_k
    REAL (pr),                                INTENT (IN)     :: cv_loc, gamma_loc    ! specific heat, to compute temperature
    REAL (pr), DIMENSION (1:nlocal),          INTENT (IN)     :: mu_loc, kappa_loc    ! dynamic viscosity and conductivity
    !LOGICAL,                                  INTENT (IN)     :: init_flag_k   
 
    !REAL (pr), DIMENSION (1:nlocal)                     :: Cs, pra_t    ! dynamic smagorinski coeffient 
    REAL (pr), DIMENSION (1:nlocal,6) :: S_ij
    !REAL (pr), DIMENSION (1:nlocal)   :: rho2
    !REAL (pr), DIMENSION (1:nlocal,6) :: L!,M 
    !REAL (pr), DIMENSION (1:nlocal,3) :: N,K 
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
    IF (((Cs_type .EQ. 2 .OR. Cs_type .EQ. 3)   .OR. (Pra_t_type .EQ. 2 .OR. Pra_t_type .EQ. 3)) .AND.  (lagrangian_avg .EQ. 0) ) THEN 
       CALL GM_terms_LDKM(u_in, cv_loc, ne_local, nlocal, filt_in(:,1), filt_in(:,2), filt_in(:,3), filt_in(:,4))! order T_LM, T_MM, T_KN, T_NN  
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

       !Coefficient numerator/denominator calculated in SUBROUTINE GM_terms

       IF (filt_C) THEN  !local volume averaging (Chai 2010)  
          !CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)  !ERIC: adjust for change of variables
          CALL local_lowpass_filt( filt_in(:,1:2), j_lev, nlocal, 2, 1, 2,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF

       IF(lagrangian_avg .NE. 0) THEN  !use lagrangian averaged quantities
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
     nu_t(:) = Cs(:)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)/u_in(:,1)   ))   !nu_t = Cs*sqrt(k) 
     IF (deltaMij) nu_t(:) = nu_t(:)*delta(:)                                      !nu_t = Cs*delta*sqrt(k)

    IF (verb_level.GT.0) THEN
       IF (par_rank.EQ.0) PRINT *, ''
       CALL disp_extrema('LDKM MIN/MAX Cs   =',MINVAL(Cs),MAXVAL(Cs)  )
       CALL disp_extrema('LDKM MIN/MAX nu_t =',MINVAL(nu_t),MAXVAL(nu_t)  )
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
          IF (par_rank.EQ.0)              PRINT *, ' LDKM number of points of (nu +  nu_t(:)) < 0.0   = ', itmp1
          CALL disp_extrema('nu_t after clipping: MINMAXVAL (nu_t(:) )',MINVAL(nu_t),MAXVAL(nu_t)  )
       END IF
    END IF


    !calculate stress from nu_t and Ciso
    DO ie = 1, 6
       tau_ij(:,ie) = - 2.0_pr *u_in(:,1)* nu_t(:) * Sij_traceless(:,ie) 
    END DO

    DO ie = 1, 3  !additional terms, i=j
    !   tau_ij(:,ie) =  tau_ij(:,ie) + 2.0_pr/3.0_pr * u_in(:,1)*nu_t(:) * ( S_ij(:,1)+S_ij(:,2)+S_ij(:,3) ) ! -2*nu_t*rho*(-1/3*S_kk)
    !   !ERIC: this term has been neglected by some authors to limited success (Erlebacher 1988, Moin 1991), omit if necessary for debugging
       tau_ij(:,ie) =  tau_ij(:,ie) + 2.0_pr/3.0_pr *MAX(u_in(:,n_var_k),0.0_pr)  !clipping for realizability  
    END DO
      !--------------------------------------END Calculate tau_ij (modeled)------------------------------- 


      !---------------------------------------Calculate q_j (modeled)------------------------------------- 
    IF(Pra_t_type .EQ. 0) THEN
       Pra_t(:) = 0.0_pr
    ELSE IF(Pra_t_type .EQ. 1) THEN
       Pra_t(:) = Pra_t_in
    ELSE IF (Pra_t_type .EQ. 2 .OR. Pra_t_type .EQ. 3) THEN

       IF(q_coeff_type .EQ. 1 .OR. q_coeff_type .EQ. 2) filt_in(:,3) = Cs*filt_in(:,3)   !needed here before filtering, since volume filtering and lagrange averaging wouldn't be used together
       
       IF (filt_C) THEN
          ! CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
          CALL local_lowpass_filt( filt_in(:,3:4), j_lev, nlocal, 2, 1, 2,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       END IF
       
       IF(lagrangian_avg .NE. 0 ) THEN  !use lagrangian averaged quantities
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
             pra_t(:) = MAX(pra_t,0.0_pr)   !clip turbulent prandtl number to zero
             IF(par_rank ==0 ) PRINT *, ''
             !IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number not limited or clipped'
             IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number clipped to zero - WARNING, can lead to discontinuous forcing term' 
          ELSE
             !tmp1 = REAL(COUNT(pra_t .LT. 0.0_pr),pr)
             !tmp2 = REAL(COUNT(pra_t .LT. pra_t_in),pr)
             !CALL parallel_global_sum( REAL=tmp1 )
             !CALL parallel_global_sum( REAL=tmp2 )
             pra_t(:) = MAX(pra_t,-pra_t_in)   !ERIC: clip to zero?
             IF(q_coeff_type .EQ. 2) pra_t(:) = MAX(pra_t,0.0_pr)   !clip turbulent prandtl number to zero
             pra_t(:) = MIN(pra_t, pra_t_in)
             IF(par_rank ==0 ) PRINT *, ''
             IF(par_rank ==0 .AND. q_coeff_type .EQ. 2) PRINT *, 'Turbulent Prandtl number (1/Pra_t) limited to positive values and clipped by +-', pra_t_in
             IF(par_rank ==0 .AND. q_coeff_type .EQ. 3) PRINT *, 'Turbulent kappa (Cs/Pra_t) number magnitude clipped by +-', pra_t_in
             !IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number clipped to positive values', tmp1 
             !IF(par_rank ==0 ) PRINT *, 'Turbulent Prandtl number clipped to lower value (cumulative with positive clipping)', tmp2
          END IF
       END IF
    END IF
    
    IF (verb_level.GT.0) THEN
       IF (par_rank.EQ.0) PRINT *, ''
       IF (q_coeff_type .EQ. 1) THEN
          CALL disp_extrema('min/max( Pr_t ) = ',MINVAL(Pra_t),MAXVAL(pra_t)  )
       ELSE IF (q_coeff_type .EQ. 2) THEN
          CALL disp_extrema('min/max( 1/Pr_t ) = ',MINVAL(Pra_t),MAXVAL(pra_t)  )
       ELSE 
          CALL disp_extrema('min/max( kappa_t ) = ',MINVAL(Pra_t),MAXVAL(pra_t)  )
       END IF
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
          q_k(:,i) = -u_in(:,1)* SQRT(MAX( u_in(:,n_var_k)/u_in(:,1) ,0.0_pr))  *pra_t*dT(1,:,i)
          IF(deltaMij) q_k(:,i) = delta(:)*q_k(:,i)
       ELSE
          q_k(:,i) = 0.0_pr
       END IF
    END DO
    
    !----------------------------------END Calculate q_j (modeled)-------------------------------------- 
  
    !------------------------- RESOLVED AND SGS SCALAR DISSIPATIONS-------------------------


    Tmptr = kappa_loc(:)*dT(1,:,1)*dT(1,:,1)  ! Re-use of variable
    DO i = 2,dim
       Tmptr = Tmptr + kappa_loc(:)*dT(1,:,i)*dT(1,:,i)
    END DO
    total_resolved_diss_scl = SUM((dA(:))*Tmptr) 
    CALL parallel_global_sum( REAL=total_resolved_diss_scl )

    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
       call Set_Local_SCL_RD ( Tmptr, nlocal)
    END IF 

    filt_in(:,1) = - cv_loc * gamma_loc * q_k(:,1)*dT(1,:,1)  ! Re-use of variable
    DO i = 2,dim
       filt_in(:,1) = filt_in(:,1)  - cv_loc * gamma_loc * q_k(:,i)*dT(1,:,i)
    END DO
    total_sgs_diss_scl = SUM((dA(:))*filt_in(:,1)) 
    CALL parallel_global_sum( REAL=total_sgs_diss_scl )

    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
       call Set_Local_SCL_SGSD ( filt_in(:,1), nlocal)
       IF (par_rank .EQ. 0) PRINT *, 'Local SCL_SGSD and RD set'
    END IF 
    
    psgs_scl_nobckscttr  = calc_Psgs_diss( Tmptr, filt_in(:,1), .FALSE., nwlt) 
    psgs_scl_full        = calc_Psgs_diss( Tmptr, filt_in(:,1), .TRUE., nwlt) 
    total_neg_sgs_diss_scl = SUM(dA(:)*MAX(filt_in(:,1), 0.0_pr)) ! negative 
    CALL parallel_global_sum( REAL=total_neg_sgs_diss_scl )
 
    IF (verb_level.GT.0) THEN
       IF(par_rank .EQ. 0) PRINT *, ''
       CALL disp_extrema('min/max( q_k ) = ',MINVAL(q_k),MAXVAL(q_k)  )
    END IF
  
  END SUBROUTINE sgs_compressible_LDKM_model
  


  !needed vars:  mu: dynamic, nondimensional
  !              nu_t: for mu_tot on diss_sgs !ERIC: ensure proper nu_t and mu_loc are passed
  SUBROUTINE sgs_compressible_LDKM_residual_terms( u_in, f_correlation, diss_sol, diss_dilat, p_dilatation, mu_loc, a0_in, R_nondim, cv_loc, Sij_traceless, ne_local, nlocal) 
    USE util_vars        ! dA  
    USE parallel
    USE field            ! Spatial Adaptive Epsilon       In order to have access to global u(:,n_var_SGSD)
    
    IMPLICIT NONE

    INTEGER,                                  INTENT (IN)   :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,ne_local), INTENT (IN)   :: u_in
    REAL (pr), DIMENSION (1:nlocal,6),        INTENT (IN)   :: Sij_traceless
    REAL (pr), DIMENSION (1:nlocal,dim),      INTENT (OUT)  :: f_correlation
    REAL (pr), DIMENSION (1:nlocal),          INTENT (OUT)  :: diss_sol, diss_dilat, p_dilatation
    REAL (pr), DIMENSION (1:nlocal,1),        INTENT (IN)   :: mu_loc  !kinematic turbulent viscosity and molecular dynamic viscosity
    REAL (pr),                                INTENT (IN)   :: a0_in, R_nondim, cv_loc         ! nondimensionalized speed of sound

    INTEGER   :: i,j

    REAL (pr), DIMENSION (1:nlocal,dim)         :: G, W
    REAL (pr), DIMENSION (1:nlocal,dim)         :: L   ! in moving away from the Lii ksts form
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

    REAL (pr), DIMENSION (1:nlocal,2) :: uu_tmp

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
       CALL disp_extrema('residual terms, verify inputs min/max( mu_loc ) = ',MINVAL(mu_loc),MAXVAL(mu_loc)  )
       IF (par_rank.EQ.0) PRINT *, 'a0_in             = ', a0_in 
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

    !************ only for Chai approach ********** 
!!$    filt_in(:,5) = 0.0_pr
!!$    DO j = 1,3
!!$       filt_in(:,5) = filt_in(:,5) + (u_in(:,1+j)/u_in(:,1))**2    ! [(u_i)(u_i)]
!!$    END DO
    !**********************************************

    CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
    rho2(:)  = filt_in(:,1) !need this variable in many other calculations
    DO j = 1,dim
       v_testfilt(:,j) = filt_in(:,j+1)/filt_in(:,1)   !    (rho*u_j)_hat/(rho)_hat
       v_gridfilt(:,j) = u_in(:,j+1)/u_in(:,1)
    END DO

    !*************************** Ksts (Lii) **************************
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
    !L_ij diagonal terms (needed for krts, ksts) is determined 

    !Ksts   
    !Define Ksts based on the Leonard stress, ERIC: verify
    krts = 0.5_pr*SUM( L(:,1:3), DIM=2 )/rho2
    filt_in(:,1) = MAX(u_in(:,n_var_k),0.0_pr)  !ERIC: possibly move to first filtering operation to reduce filter calls
    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
    ksts = (0.5_pr*SUM( L(:,1:3), DIM=2 ) + filt_in(:,1))/rho2
    !************************END Ksts *************************

    !***************** Ksts (Chai 2012) **********************
!!$    krts = 0.5_pr*filt_in(:,5)     !0.5*[(u_i)(u_i)]
!!$    DO j = 1,3
!!$       krts = krts - 0.5_pr*filt_in(:,1+j)/filt_in(:,1)
!!$    END DO
!!$    filt_in(:,1) = MAX(u_in(:,n_var_k),0.0_pr)/u_in(:,1)      ! ksgs
!!$    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
!!$    ksts = filt_in(:,1) + krts

    !*************** END Ksts (Chai 2012) **********************

    IF (verb_level.GT.0) THEN
       CALL disp_extrema('MIN/MAX ( ksgs  )     :', MINVAL(u(:,n_var_k)/u(:,1) ), MAXVAL(u(:,n_var_k)/u(:,1) )  )
       CALL disp_extrema('MIN/MAX ( krts  )     :', MINVAL(krts),                 MAXVAL( krts )  )
       CALL disp_extrema('MIN/MAX ( rho2*krts  ):', MINVAL(krts*rho2 ),           MAXVAL( krts*rho2 )  )
       CALL disp_extrema('MIN/MAX ( rho2  )     :', MINVAL( rho2 ),               MAXVAL( rho2 )  )
       CALL disp_extrema('MIN/MAX ( ksts  )     :', MINVAL(ksts),                 MAXVAL( ksts )  )
       IF (par_rank.EQ.0) PRINT *, ' clipping krts, ksts'
    END IF
    krts = MAX(krts, 0.0_pr)
    ksts = MAX(ksts, 0.0_pr)




    !mu for calculating model coefficients---------------------------------------
    !model_visc_loc(:) = mu_loc(:,1) + u_in(:,1)*nu_t(:,1)  !total viscosity, using grid-level density (1/Re is included in mu_loc)
    model_visc_loc(:) = mu_loc(:,1)                         !ERIC: Chai 2012 omits the turbulent viscosity 
    
    !-------------------------------- Calculate f_correlation -------------------------------
    
    !k - gradient 
    filt_in(:,1) = MAX(u_in(:,n_var_k),0.0_pr)/u_in(:,1)    !ksgs -clipped for realizability
    filt_in(:,2) = MAX(ksts,0.0_pr)                                     !ksts
    CALL c_diff_fast(filt_in(:,1:2), du(1:2,:,:), d2u(1:2,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)  !dk/dx, d K_sts /dx


    !-------- Gradient Transport alternate ------- 
    !filt_in(:,1:3) = u(:,2:4)  !rho*u
    !CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)
    !uu_tmp(:,1) = 2.0_pr*MAX(u_in(:,n_var_k),0.0_pr)/u_in(:,1)
    !uu_tmp(:,2) = 2.0_pr*MAX(ksts,0.0_pr)
    !DO j = 1,3
    !  uu_tmp(:,1) = uu_tmp(:,1) + (u_in(:,1+j)/u_in(:,1))**2    ! 2*ksgs + (u_i) (u_i) = (u_i u_i)
    !  uu_tmp(:,2) = uu_tmp(:,2) + (filt_in(:,j)/rho2)**2        ! 2*ksts + [u_i] [u_i] = [u_i u_i]
    !END DO
    !!overwrite here, so this alternative is self contained
    !CALL c_diff_fast(uu_tmp(:,1:2), du(1:2,:,:), d2u(1:2,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)  !d (uu) /dx,  d [uu]/dx 
    !-------------------------------------------------

    IF(C_f_type .EQ. 10) THEN   ! ERIC: test DSM here; if it is effective, restructure code and subroutine for a devoted DSM implementation
       !Calculate G_j
       uu_tilde = MAX(u_in(:,n_var_k),0.0_pr)
       DO j = 1,3
          uu_tilde = uu_tilde + 0.5_pr*u_in(:,j+1)**2.0_pr/u_in(:,1)    !1/2 * (rho u_k u_k) = rho*k + 1/2 * rho u_k u_k
       END DO
       
       
       DO j = 1,3
          filt_in(:,j) = uu_tilde * u_in(:,j+1)/ u_in(:,1)              ! 1/2*(rho u_k u_k)*(u_j)
       END DO
       filt_in(:,4) = uu_tilde                                           ! 1/2*(rho u_k u_k)
       CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)
       
       DO j = 1,3
          G(:,j) = filt_in(:,j) - filt_in(:,4)*v_testfilt(:,j)         ! [ 1/2*(rho u_k u_k)*(u_j) ] - [1/2*(rho u_k u_k)] * [u_j]
       END DO
       
       ! Calculate Ksts*u_i and Ksgs*u_i
       filt_in(:,:) = 0.0_pr
       DO i = 1,3
          filt_in(:,i)     =  MAX(u_in(:,n_var_k),0.0_pr)*u_in(:,i+1)/u_in(:,1)      ! rho * ksgs*u_i
          filt_in(:,i+3)   =  MAX(u_in(:,n_var_k),0.0_pr)*u_in(:,i+1)/u_in(:,1)      ! rho * ksgs*u_i
       END DO
       CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)
       DO i = 1,3
          WHERE ( (rho2*MAX(ksts,0.0_pr)*v_testfilt(:,i) - filt_in(:,i)) .EQ. 0.0_pr  )
             filt_in(:,i) = 0.0_pr
          ELSEWHERE
             filt_in(:,i) = filt_in(:,i+3)/(rho2*MAX(ksts,0.0_pr)*v_testfilt(:,i) - filt_in(:,i))
          END WHERE
       END DO

       DO j = 1,3
          f_correlation(:,j) = G(:,j)*SUM(filt_in(:,1:3),DIM=2)
       END DO

    ELSE
       !******************  LDKM MODULE *******************
       IF(C_f_type .EQ.0) THEN
          C_f = 0.0_pr
       ELSE IF (C_f_type .EQ.1) THEN
          C_f = C_f_in
       ELSE IF (C_f_type .GE. 2 .OR. C_f_type .LE. 5) THEN 
          !Calculate W_j
          
          IF (C_f_type .EQ. 2 .OR. C_f_type .EQ. 3) THEN  !Germano scaling, else Menon/Bardina scaling
             DO j = 1,3
                filt_in(:,j) = u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)/u_in(:,1) ))*du(1,:,j)  ! rho * sqrt(k_sgs) *d ksgs/dx
             END DO
             
             IF(deltaMij)  THEN  !include filter width in test filter (considering adaptive grid), Mirrored off of Guliano's code
                DO j=1,3
                   filt_in(:,j) = delta(:)*filt_in(:,j)                                          ! rho * delta *sqrt(k_sgs) *d ksgs/dx
                END DO
             END IF
             
             CALL mdl_filt_by_type(filt_in(:,1:3),3,TESTfilter)                                 ! [ rho * delta *sqrt(k_sgs) *d ksgs/dx ]
          ELSE
             filt_in(:,1:3) = 0.0_pr
          END IF
          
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
          uu_tilde = MAX(u_in(:,n_var_k),0.0_pr)
          DO j = 1,3
             uu_tilde = uu_tilde + 0.5_pr*u_in(:,j+1)**2.0_pr/u_in(:,1)    !1/2 * (rho u_k u_k) = rho*k + 1/2 * rho u_k u_k
          END DO
          
          
          DO j = 1,3
             filt_in(:,j) = uu_tilde * u_in(:,j+1)/ u_in(:,1)          ! 1/2*(rho u_k u_k)*(u_j)
          END DO
          filt_in(:,4) = uu_tilde
          CALL mdl_filt_by_type(filt_in(:,1:4),4,TESTfilter)                ! [1/2*(rho u_k u_k)*(u_j)] , [ rho/2 u_k u_k]
          
          
          !ERIC:should total viscosity be used in f_correlation (Menon doesn't use these residual terms)
          DO j = 1,3
             !G(:,j) = filt_in(:,j) - uu_tilde*v_testfilt(:,j)                    !  [u_j] [ rho/2 u_k u_k] - [1/2*(rho u_k u_k)*(u_j)]
             G(:,j) = filt_in(:,j) - filt_in(:,4)*v_testfilt(:,j)                    !  [u_j] [ rho/2 u_k u_k] - [1/2*(rho u_k u_k)*(u_j)]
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
          IF (C_f_type .EQ. 2 .OR. C_f_type .EQ. 4) THEN
             C_f(:) = MAX(C_f, 0.0_pr)
             C_f(:) = MIN(C_f, C_f_in)
             IF(par_rank ==0) PRINT *, ''
             IF(par_rank == 0) PRINT *, 'Enforcing POSITIVITY and upper limit on C_f' 
          END IF
       ELSE
          IF(par_rank .EQ. 0) PRINT *, 'unknown C_f_type, C_f = 0.0'
          C_f = 0.0_pr
       END IF
       
       IF (verb_level.GT.0) THEN
          IF (par_rank.EQ.0) PRINT *, ''
          CALL disp_extrema('MIN/MAX ( C_f  )     :', MINVAL( C_f ),                 MAXVAL( C_f )  )
       END IF
       
       DO j = 1,3
          f_correlation(:,j) = C_f * u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_k)/u_in(:,1))) * du(1,:,j) !C_f *rho*delta*sqrt(k_sgs)*dk/dx_j
       END DO
       
       IF(deltaMij) THEN
          DO j = 1,3
             f_correlation(:,j) = f_correlation(:,j)*delta
          END DO
       END IF
       !ERIC: any verb level or ouput checks for f_correlation?
       !**************************** END LDKM f_correlation***********************************
    END IF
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

       IF (C_diss_sol_type .EQ. 2 .OR. C_diss_sol_type .EQ. 3) THEN !Germano - like scaling, otherwise, Bardina/Menon (Chai and Mahesh 2012) 
          filt_in(:,1) = u_in(:,1) * MAX(u_in(:,n_var_k)/u_in(:,1),0.0_pr)**1.5_pr  !rho * ksgs^1.5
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
          IF (par_rank.EQ.0)   PRINT *, ''
          CALL disp_extrema('C_diss_sol: MIN/MAX ( eps_rts  )     :', MINVAL( E_s ),                 MAXVAL( E_s )  )
          CALL disp_extrema('C_diss_sol: MIN/MAX ( DENOMINATOR  ) :', MINVAL( F_s ),                 MAXVAL( F_s )  )
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'unknown C_diss_sol_type, C_diss_sol = 0.0'
       C_diss_sol = 0.0_pr
    END IF


    IF (verb_level.GT.0)  CALL disp_extrema('MIN/MAX ( C_diss_sol  ) :', MINVAL( C_diss_sol ),                 MAXVAL( C_diss_sol )  )


    !Calculate diss_sgs
    diss_sol(:) = C_diss_sol(:) * u_in(:,1) * MAX(u(:,n_var_k)/u_in(:,1),0.0_pr)**1.5_pr  !C_diss  * rho * k^2.5/delta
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
          filt_in(:,1) = MAX(u_in(:,n_var_k),0.0_pr)**2.5_pr/u_in(:,1)**1.5_pr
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
          IF (par_rank.EQ.0)    PRINT *, ''
          CALL disp_extrema('min/max( C_diss_dilat - NUMERATOR )   = ',MINVAL(E_c),MAXVAL( E_c )  )
          CALL disp_extrema('min/max( C_diss_dilat - DENOMINATOR ) = ',MINVAL(F_c),MAXVAL( F_c )  )
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'unknown C_diss_dilat_type, C_diss_dilat = 0.0'
       C_diss_dilat = 0.0_pr
    END IF


    IF (verb_level.GT.0)           CALL disp_extrema('min/max( C_diss_dilat )   = ',MINVAL(C_diss_dilat),MAXVAL(C_diss_dilat)   )

    !Calculate diss_dilat
    diss_dilat(:) = C_diss_dilat(:) * 2.0_pr/a0_in**2.0_pr*MAX(u(:,n_var_k),0.0_pr)**2.5_pr/u_in(:,1)**1.5_pr  !C_diss * 2/a^2.0_pr * rho * k^2.5/delta
    IF(deltaMij) diss_dilat(:) = diss_dilat(:)/delta(:)
    !---------------------------------- END diss_dilat ------------------------------------

    !-------------------------------- Calculate p_dilatation ------------------------------

    !These will be needed for derivatives if the series model is used, derivative calculated in respective block
    filt_in(:,4) = 0.0_pr
    DO j = 1,3
       filt_in(:,4) = filt_in(:,4) + du(j,:,j)      !du_j/dx_j
    END DO
    filt_in(:,3) = (u_in(:,5) -0.5_pr*SUM(u_in(:,2:4)**2.0_pr,DIM=2)/u_in(:,1)) /cv_loc*R_nondim  !Pressure 

          

    !Germano identity used with series expansion
    !NOTE: this approach assumes an isotropic, uniform filter at the grid level (Bedford and Yao, 1993)
    IF(C_pi_type .EQ.0) THEN
       C_pi = 0.0_pr
    ELSE IF (C_pi_type .EQ.1) THEN
       C_pi = C_pi_in
       CALL c_diff_fast(filt_in(:,3:4), du(3:4,:,:), d2u(3:4,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)   ! needed for p_dilatation(:)
    ELSE IF (C_pi_type .EQ. 2 .OR. C_pi_type .EQ. 3) THEN 

       !filt_in(:,1) = u(:,n_integrated+1) ! p 
       filt_in(:,1) =  filt_in(:,3)  !Pressure - calculated above

       filt_in(:,2) = 0.0_pr
       DO j=1,3
          filt_in(:,2) = filt_in(:,2) + filt_in(:,1) * du(j,:,j)  !p*du_j/dx_j
       END DO
       CALL mdl_filt_by_type(filt_in(:,1:2),2,TESTfilter)
       !CALL mdl_filt_by_type(filt_in(:,1:2),2,2) !ERIC: (2 is 2eps) to use same filtering across both levels, since it is the integral of the kernal we are seeking
       P_LHS = filt_in(:,2)
       DO j = 1,3
          P_LHS = P_LHS - filt_in(:,1)*du(j+dim,:,j)     !(p*du_j/dx_j)_hat - p_hat*     d (u_k)_hat/dx_k
       END DO

       !RHS: series expansion
       filt_in(:,2) = 0.0_pr
       DO j = 1,3
          filt_in(:,2) = filt_in(:,2) + du(j+dim,:,j)  !d (u_k)_hat/dx_k
       END DO
    
       !order of variables
       ! 1 = p_hat
       ! 2 = d (u_k)_hat/dx_k
       ! 3 = p
       ! 4 = du_k/dx_k
       CALL c_diff_fast(filt_in(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nlocal, HIGH_ORDER, 10, 4, 1, 4)   ! with vector derivatives, redundancy is ok
    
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
       !ERIC: calculate P_LHS here to minimize filter calls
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
       IF (C_pi_type .EQ. 2) THEN    ! Limited, dynamic coefficient
          IF (verb_level.GT.0)     CALL disp_extrema('min/max( C_pi ) = ',MINVAL(C_pi),MAXVAL(C_pi)  )
          C_pi(:) = MAX(C_pi,-C_pi_in)
          C_pi(:) = MIN(C_pi, C_pi_in)
          IF( par_rank == 0) PRINT *, ''
          IF( par_rank == 0) PRINT *, 'Enforcing upper limit on abs(C_pi)'
          C_pi(:) = MAX(C_pi,0.0_pr)
          IF( par_rank == 0) PRINT *, 'Enforcing positivity on C_pi'
       END IF

       IF (verb_level.GT.0) THEN
          IF (par_rank.EQ.0)   PRINT *, ''
          CALL disp_extrema('min/max( C_pi - NUMERATOR)    = ',MINVAL(P_LHS),MAXVAL(P_LHS)  )
          CALL disp_extrema('min/max( C_pi - DENOMINATOR ) = ',MINVAL(P_RHS),MAXVAL(P_RHS)  )
       END IF
    ELSE
       IF(par_rank .EQ. 0) PRINT *, 'Non-Germano C_pi_type, setting C_pi = 0.0'
       C_pi = 0.0_pr
    END IF
       

       
    IF(C_pi_type .EQ. 10 ) THEN !calculate directly from assumed grid-filter shape, defined in SUBROUTINE sgs_compressible_setup_model
       IF(par_rank .EQ. 0) PRINT *, 'Direct calculation of YBIII coefficient'

       !order of variables
       ! 3 = p
       ! 4 = du_k/dx_k
       CALL c_diff_fast(filt_in(:,3:4), du(3:4,:,:), d2u(3:4,:,:), j_lev, nlocal, HIGH_ORDER, 10, 2, 1, 2)   
       
       p_dilatation(:) = 0.0_pr
       DO j = 1,3
          CALL disp_extrema('min/max(alpha_YBiii) =',minval(alpha_YBIII(:,j)),maxval(alpha_YBIII(:,j)))
          CALL disp_extrema('min/max(d div(u)/dx) =',minval(du(4,:,j)),maxval(du(4,:,j)))
          CALL disp_extrema('min/max(d p/dx)      =',minval(du(3,:,j)),maxval(du(3,:,j)))
          p_dilatation(:) = p_dilatation(:) + 2.0_pr*alpha_YBIII(:,j) * du(3,:,j)*du(4,:,j)
       END DO

    ELSE   ! use dynamic method   (Chai 2012) with constant C_pi described above
       
       IF (verb_level.GT.0)     CALL disp_extrema('min/max( C_pi ) = ',MINVAL(C_pi),MAXVAL(C_pi)  )

       !Calculate p_dilatation
       p_dilatation(:) = 0.0_pr
       DO j = 1,3
          p_dilatation(:) = p_dilatation(:) + C_pi(:) * du(3,:,j)*du(4,:,j)  !derivatives are calculated when computing c
       END DO
       IF(deltaMij) p_dilatation(:) = p_dilatation(:) * delta(:)**2.0_pr

    END IF
   
    !--------------------------------- END p_dilatation -----------------------------------


    IF (verb_level.GT.0) THEN
       IF(par_rank .EQ.0) PRINT *, 'Finishing LDKM_residual_terms'
    END IF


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
       CALL disp_extrema('SUBROUTINE TEST: min/max(p_dilatation) =',minval(p_dilatation),maxval(p_dilatation))
    END IF
 
  END SUBROUTINE sgs_compressible_LDKM_residual_terms


  ! Calculate: 
  !    L_ij * M_ij
  !    M_ij * M_ij
  !    N_j * K_j
  !    K_j * K_j
  SUBROUTINE GM_terms_LDKM(u_in, cv_loc, ne_local, nlocal, T_LM, T_MM, T_KN, T_NN)   !ERIC: check that these variables are sufficient, and no extras are needed
    USE util_vars        ! dA 
    IMPLICIT NONE
    INTEGER,                                  INTENT (IN)            :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,ne_local), INTENT (IN)            :: u_in
    REAL (pr),                                INTENT (IN)            :: cv_loc    ! specific heat, to compute temperature
    !REAL (pr), DIMENSION (1:nlocal),          INTENT (IN)            :: mu_loc    ! dynamic viscosity (nondimensional)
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
    !filt_in(:,5) = u_in(:,n_var_k)/u_in(:,1)  !possibly filter rho*k_sgs if ksgs2 is no longer needed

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

    !****************Ksts - Lii **************  
    !Define Ksts based on the Leonard stress
    filt_in(:,1) = MAX(u_in(:,n_var_k),0.0_pr)   !clipping for realizability  !ERIC: possibly move to first filtering operation to reduce filter calls
    CALL mdl_filt_by_type(filt_in(:,1),1,TESTfilter)
    ksts = (0.5_pr*SUM( L(:,1:3), DIM=2 ) + filt_in(:,1))/rho2
    ksts = MAX(ksts,0.0_pr)  !clipping for realizability
    !***************************************************
    !***************** Ksts (Chai 2012) **********************
!!$    filt_in(:,1) = u_in(:,1)  !rho 
!!$    filt_in(:,2) = u_in(:,2)  !rho*u
!!$    filt_in(:,3) = u_in(:,3)  !rho*v
!!$    filt_in(:,4) = u_in(:,4)  !rho*w
!!$
!!$    filt_in(:,5) = 0.0_pr
!!$    DO j = 1,3
!!$       filt_in(:,5) = filt_in(:,5) + (u_in(:,1+j)/u_in(:,1))**2    ! (u_i)(u_i)
!!$    END DO
!!$
!!$    filt_in(:,6) = MAX(u_in(:,n_var_k),0.0_pr)/u_in(:,1)           ! ksgs
!!$    CALL mdl_filt_by_type(filt_in(:,1:6),6,TESTfilter)
!!$
!!$    ksts = 0.5_pr*filt_in(:,5)                                     !0.5*[(u_i)(u_i)]
!!$    DO j = 1,3
!!$       ksts = ksts - 0.5_pr*filt_in(:,1+j)/filt_in(:,1)            !krts:  0.5*[(u_i)(u_i)] - 0.5*[u_i][u_i]
!!$    END DO
!!$    CALL disp_extrema('min/max( krts): GM TERMS  =',minval(ksts),maxval(ksts) )
!!$
!!$    ksts = filt_in(:,6) + ksts       !ksts
!!$
!!$    CALL disp_extrema('min/max( ksts) before clipping: GM TERMS  =',minval(ksts),maxval(ksts) )
!!$    
!!$    ksts = MAX(ksts,0.0_pr)  !clipping for realizability

    !*************** END Ksts (Chai 2012) **********************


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
       filt_in(:,j) = u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)/u_in(:,1)))*(S_ij(:,j)  ) !rho sqrt(k) S_ij   
    END DO
    !DO j = 1,3  !i=j; -1/3*S_kk*delta_ij commented out since S_ij is computed traceless
    !   filt_in(:,j) = filt_in(:,j) + u_in(:,1)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)/u_in(:,1)))*( - (S_ij(:,1) + S_ij(:,2) + S_ij(:,3))/3.0_pr  ) !rho sqrt(k) (-S_kk/3)   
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
    filt_in(:,4) = u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_k)/u_in(:,1)  )) * dT(2,:,1)    !rho*sqrt(k)* dT/dx_1
    filt_in(:,5) = u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_k)/u_in(:,1)  )) * dT(2,:,2)    !rho*sqrt(k)* dT/dx_2
    filt_in(:,6) = u_in(:,1) * SQRT(MAX(0.0_pr, u_in(:,n_var_k)/u_in(:,1)  )) * dT(2,:,3)    !rho*sqrt(k)* dT/dx_3
    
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
       IF (par_rank.EQ.0)   PRINT *, ''
       CALL disp_extrema('1/Pra_t  (K_j)     = ',MINVAL(K),MAXVAL(K)  )
       CALL disp_extrema('1/Pra_t  (N_j)     = ',MINVAL(N),MAXVAL(N)  )
    END IF
    
    !ERIC: double check summations
    ! least square error reduction 
    filt_in(:,1) = SUM(K(:,1:3)*N(:,1:3), DIM=2   )   !numerator
    
    
    !filt_in(:,2) = nu_t(:)/SQRT(MAX(0.0_pr,u_in(:,n_var_k)/u_in(:,1) )) * SUM( N(:,1:3)**2.0_pr,DIM=2 ) !denominator Cs*delta calculated from nu (for some reason, Cs not used in this subroutine)
    filt_in(:,2) = SUM( N(:,1:3)**2.0_pr,DIM=2 ) !denominator Cs*delta calculated from nu (for some reason, Cs not used in this subroutine)
    !IF(deltaMij) filt_in(:,2) = filt_in(:,2)/delta(:)      
    
    IF (verb_level.GT.0) THEN
       CALL disp_extrema('1/Pra_t  (K_j * N_j)  = ',MINVAL(filt_in(:,1)),MAXVAL(filt_in(:,1))  )
       CALL disp_extrema('1/Pra_t  (N_j * N_j)  = ',MINVAL(filt_in(:,2)),MAXVAL(filt_in(:,2))  )
       tmp1 = SUM(filt_in(:,1))
       CALL parallel_global_sum( REAL=tmp1 )
       tmp1 = tmp1/REAL(nwlt_global,pr)
       IF(par_rank .EQ. 0) PRINT *, 'wavelet avg K_j * N_j (denominator)', tmp1
    END IF
    !check alternative formulation 
    
    T_KN(:) = filt_in(:,1)
    T_NN(:) = filt_in(:,2)
    
  END SUBROUTINE GM_terms_LDKM

  ! Sets Lagrangian averaging timescale, must be called before both
  ! lagrangian_avg_terms and lagrangian_characteristic
  SUBROUTINE set_lagrangian_timescale(u_integrated, ne_local, nlocal)
    IMPLICIT NONE
    INTEGER,                                    INTENT(IN)    :: ne_local, nlocal
    REAL (pr), DIMENSION (nlocal,ne_local),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 

    !compute relaxation timescale  !ERIC: inconsistancy with initialization, as
    ! they are initialized to zero

    !ERIC:  As formulated (Meneveau 1996) this is
    !meant for GDM model, and mitigate the effects of backscatter when LijMij are persistantly negative.
    !this effect is already accounted for by ksgs, so it is undesirable here.
    ! furthermore, this restricts Ilm to positive values, again biasing against
    ! backscatter. Negative Ilm, indicative of backscatter, yields a complex
    ! timescale
    !one_t_rlx1(:) = 1.0_pr/(rlx_coeff*delta)*(u_integrated(:,n_var_compressible_Ilm)*u_integrated(:,n_var_compressible_Imm))**0.125_pr         !relaxation timescale (Meneveau 1996, DeStefano 2008)
    !one_t_rlx2(:) = 1.0_pr/(rlx_coeff*delta)*(u_integrated(:,n_var_compressible_Ikn)*u_integrated(:,n_var_compressible_Inn))**0.125_pr

    ! This is IAW Meneveau 1996, though ensures positivity physically, and not
    ! as a constraint
    one_t_rlx1(:) = 1.0_pr/(rlx_coeff*delta)*MAX(0.0_pr,u_integrated(:,n_var_compressible_Imm))**0.25_pr         !relaxation timescale (Meneveau 1996, DeStefano 2008)
    one_t_rlx2(:) = 1.0_pr/(rlx_coeff*delta)*MAX(0.0_pr,u_integrated(:,n_var_compressible_Inn))**0.25_pr         !relaxation timescale (Meneveau 1996, DeStefano 2008)

    ! Using ksgs; Note: can go to zero (infinite timescale)  !ERIC: does this fit the criteria laid out by Meneveau 1996,
    ! or would ksts be more appropriate?
    !one_t_rlx1(:) = 1.0_pr/(rlx_coeff*delta)*MAX(0.0_pr,u_integrated(:,n_var_k))        !relaxation timescale proposed
    !one_t_rlx2(:) = 1.0_pr/(rlx_coeff*delta)*MAX(0.0_pr,u_integrated(:,n_var_k))

  END SUBROUTINE set_lagrangian_timescale

  SUBROUTINE SGS_compressible_lagrangian_avg_terms(u_integrated, cv_loc, Smod_traceless, ne_local, nlocal, init_flag_lagrange)
    USE util_vars
    USE penalization 
    IMPLICIT NONE
    INTEGER,                                    INTENT(IN)       :: ne_local, nlocal
    REAL (pr), DIMENSION (nlocal,ne_local),     INTENT(INOUT)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    !REAL (pr), DIMENSION (nlocal),              INTENT(IN)       :: mu_loc    
    REAL (pr),                                  INTENT(IN)       :: cv_loc    
    REAL (pr), DIMENSION (nlocal),              INTENT(IN)       :: Smod_traceless
    LOGICAL,                                    INTENT(IN)       :: init_flag_lagrange
 
    REAL (pr), DIMENSION(nlocal,3)            :: v
    !REAL (pr), DIMENSION(nlocal,6)            :: S_ij
    REAL (pr), DIMENSION(nlocal,4)            :: filt_in
    !REAL (pr), DIMENSION(ng)                  :: Smod

    INTEGER :: i
    REAL (pr)    :: tmp1


    IF(lagrangian_avg .EQ. 1 .OR. init_flag_lagrange)  THEN   !implicit differentail or initialization

       !DO i = 1,dim
       !   v(:,i) = u_integrated(:,i+1)/u_integrated(:,1)
       !END DO
       !CALL Sij( v(:,1:dim),nlocal, S_ij, Smod, .TRUE. ) !ERIC: possibly move this elsewhere to optimize (and pass to modelling subroutines)
       nuI = diff_coeff * delta**2 * Smod_traceless
       IF(imask_obstacle) nuI = nuI*(1.0_pr-penal) + 1.0e-1_pr*penal
       ! compute LM, MM, KN, NN
       CALL GM_terms_LDKM(u_integrated, cv_loc, ne_local, nlocal, filt_in(:,1), filt_in(:,2), filt_in(:,3), filt_in(:,4))! order T_LM, T_MM, T_KN, T_NN  !ERIC: compare with LDKM coefficient subroutine
       CALL local_lowpass_filt( filt_in(:,1:4), j_lev, nlocal, 4, 1, 4,&
            lowpassfilt_support, lowpass_filt_type, tensorial_filt)
    END IF

    IF(init_flag_lagrange) THEN
       IF(par_rank ==0)PRINT *, 'initializing Lagrangian averaging terms'
       u_integrated(:,n_var_compressible_Ilm) = filt_in(:,1)

       u_integrated(:,n_var_compressible_Imm) = filt_in(:,2)
       !IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *, '....... initialized Imm to a its average'
       !tmp1 = SUM(dA*filt_in(:,2))
       !CALL parallel_global_sum( REAL= tmp1 )
       !u_integrated(:,n_var_compressible_Imm) = tmp1 / sumdA_global ! initialize Imm to a its average, ensures nonzero

       u_integrated(:,n_var_compressible_Ikn) = filt_in(:,3)

       u_integrated(:,n_var_compressible_Inn) = filt_in(:,4)
       !IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *, '....... initialized Inn to a its average'
       !tmp1 = SUM(dA*filt_in(:,4))
       !CALL parallel_global_sum( REAL= tmp1 )
       !u_integrated(:,n_var_compressible_Inn) = tmp1 / sumdA_global ! initialize Imm to a its average, ensures nonzero

    END IF

    IF(lagrangian_avg .EQ. 1)  THEN   !implicit differentail
       sgs_mdl_force_cmp(:,n_var_compressible_Ilm) = filt_in(:,1)
       sgs_mdl_force_cmp(:,n_var_compressible_Imm) = filt_in(:,2)
       sgs_mdl_force_cmp(:,n_var_compressible_Ikn) = filt_in(:,3)
       sgs_mdl_force_cmp(:,n_var_compressible_Inn) = filt_in(:,4)
    END IF

  END SUBROUTINE SGS_compressible_lagrangian_avg_terms



  !========================================================================================
  !=                                    END of LDKM                                      =
  !========================================================================================

  ! Spatial Adaptive Epsilon
  ! This is a copy from SGS_incompressible module
  !****************************************************************************************
  !*    Setting   Local_Resolved_Dissipation(:)                                           *
  !*    To        u(:,n_var_RD)                                                           *
  !*                                                                                      *
  !*    This Subroutine is called from "SUBROUTINE  sgs_compressible_force ( u, nlocal)"   *
  !*    B/C  in  "SUBROUTINE  sgs_compressible_force",   u(:,n_var_RD) is NOT  accessible              *
  !****************************************************************************************
  SUBROUTINE  Set_Local_RD ( Local_RD_in, nlocal)
    USE field            ! In order to have access to global u(:,n_var_RD)
    USE parallel
    IMPLICIT NONE

    INTEGER,                       INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: Local_RD_in


    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
         u(:,n_var_RD) = Local_RD_in(:)
    ENDIF
    
   END SUBROUTINE Set_Local_RD

  !******************************************************************************************
  !*    Setting   Local_SubGridScale_Dissipation(:)                                         *
  !*    To        u(:,n_var_SGSD)                                                           *
  !*                                                                                        *
  !*    This Subroutine is called from "SUBROUTINE  sgs_compressible_force ( u, nlocal)"    *
  !*    B/C  in  "SUBROUTINE  sgs_compressible_force",   u(:,n_var_SGSD) is NOT  accessible *
  !******************************************************************************************
  SUBROUTINE  Set_Local_SGSD ( Local_SGSD_in, nlocal)
    USE field            ! In order to have access to global u(:,n_var_SGSD)
    USE parallel
    IMPLICIT NONE

    INTEGER,                       INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: Local_SGSD_in


    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
         u(:,n_var_SGSD) = Local_SGSD_in(:)
    ENDIF
    
   END SUBROUTINE Set_Local_SGSD

  ! Spatial Adaptive Epsilon - Scalar Criteria
  !****************************************************************************************
  !*    Setting   Local_Resolved_Scalar_Dissipation(:)                                           *
  !*    To        u(:,n_var_SCL_RD)                                                           *
  !*                                                                                      *
  !*    This Subroutine is called from "SUBROUTINE  sgs_compressible_force ( u, nlocal)"   *
  !****************************************************************************************
  SUBROUTINE  Set_Local_SCL_RD ( Local_SCL_RD_in, nlocal)
    USE field            ! In order to have access to global u(:,n_var_RD)
    USE parallel
    IMPLICIT NONE

    INTEGER,                       INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: Local_SCL_RD_in


    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
         u(:,n_var_SCL_RD) = Local_SCL_RD_in(:)
    ENDIF
    
   END SUBROUTINE Set_Local_SCL_RD

  !******************************************************************************************
  !*    Setting   Local_SubGridScale_Scalar_Dissipation(:)                                         *
  !*    To        u(:,n_var_SGSD)                                                           *
  !*                                                                                        *
  !*    This Subroutine is called from "SUBROUTINE  sgs_compressible_force ( u, nlocal)"    *
  !*    B/C  in  "SUBROUTINE  sgs_compressible_force",   u(:,n_var_SGSD) is NOT  accessible *
  !******************************************************************************************
  SUBROUTINE  Set_Local_SCL_SGSD ( Local_SCL_SGSD_in, nlocal)
    USE field            ! In order to have access to global u(:,n_var_SGSD)
    USE parallel
    IMPLICIT NONE

    INTEGER,                       INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: Local_SCL_SGSD_in


    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN     
         u(:,n_var_SCL_SGSD) = Local_SCL_SGSD_in(:)
    ENDIF
    
   END SUBROUTINE Set_Local_SCL_SGSD


   !******** Display Extrema********
   ! This subroutine is to make the code more legible with diagnostic output
   SUBROUTINE disp_extrema(msg, tmp1_in, tmp2_in)
     USE parallel
     IMPLICIT NONE
     CHARACTER (LEN=*), INTENT(IN) :: msg                 ! message to be displayed with extrema values
     REAL (pr),         INTENT(IN) :: tmp1_in, tmp2_in    ! min and max values to sum across partition and display
     REAL (pr)  :: tmp1, tmp2

     tmp1 = MIN(tmp1_in,tmp2_in)
     tmp2 = MAX(tmp1_in,tmp2_in)
     CALL parallel_global_SUM(REALMINVAL=tmp1)
     CALL parallel_global_SUM(REALMAXVAL=tmp2)
     IF(par_rank .EQ. 0) THEN
        PRINT *, msg, tmp1, tmp2
     END IF

   END SUBROUTINE disp_extrema

   ! Calculate the sgs dissipation fraction D_sgs/(D_sgs/D_rd)
   FUNCTION calc_Psgs_diss( rd, sgsd, backscatter, nlocal)
      USE parallel
      USE util_vars        ! dA
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: nlocal
      LOGICAL, INTENT(IN) :: backscatter
      REAL (pr), DIMENSION(1:nlocal), INTENT(IN) :: rd, sgsd
      REAL (pr) :: calc_Psgs_diss

      REAL (pr), DIMENSION(1:nlocal) :: backscatter_mask
      REAL (pr) :: tmp1, tmp2

       ! Percent SGS - backscatter ignored
       IF( backscatter ) THEN
         backscatter_mask(:) = 1.0_pr
       ELSE
         WHERE (sgsd .GT. 0.0)
           backscatter_mask = 1.0_pr
         ELSEWHERE
           backscatter_mask = 0.0_pr
         END WHERE
       END IF
       tmp1 = SUM(    MAX( sgsd,0.0_pr) / ( MAX(sgsd,1.0e-10_pr) + rd ) * dA(:) )
       tmp2 = SUM( backscatter_mask*dA )
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
       calc_Psgs_diss  = tmp1 / tmp2

   END FUNCTION



   SUBROUTINE calcStrainRateTensors( du, nlocal, s_ij, TRACELESS )
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: nlocal
      REAL (pr), DIMENSION( 3,nlocal, 3), INTENT(IN) :: du 
      REAL (pr), DIMENSION(nlocal,6), INTENT(OUT) :: s_ij
      REAL (pr), DIMENSION(nlocal,6), OPTIONAL, INTENT(OUT) :: TRACELESS 

      REAL (pr), DIMENSION(nlocal) :: tmp_array
      INTEGER :: i, j, k 

      IF( dim .NE. 3 ) THEN
         IF(par_rank .eq.0 ) PRINT *, 'ERROR in sgs_compressible module: CalcStrainRateTensor.  Only valid in 3D'
         STOP
      END IF


      k = 0
      DO i = 1, dim
        s_ij(:,i)      = du(i,:,i) ! s_ii
        DO j = i+1, dim
           k= k + 1
           s_ij(:,dim+k)      = 0.5_pr * ( du(i,:,j) + du(j,:,i) ) ! 0.5* (dui/dxj + dui/dxi)
        END DO
      END DO

      IF( PRESENT( TRACELESS )) THEN
        TRACELESS(:,1:6) = s_ij(:,1:6)
        tmp_array = SUM( S_ij(:,1:dim), DIM=2 ) / REAL(dim,pr) ! trace
        DO i = 1, dim	
          TRACELESS(:,i) = TRACELESS(:,i) - tmp_array ! makes it traceless
        END DO
      END IF
   END SUBROUTINE calcStrainRateTensors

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


END MODULE SGS_compressible
