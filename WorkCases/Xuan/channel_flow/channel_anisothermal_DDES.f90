!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$
!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
#define TREE_NODE_POINTER_STYLE_C
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
#define TREE_NODE_POINTER_STYLE_F
#else
#error Please define correct TREE_VERSION
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!


MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE wavelet_filters_localbox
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
  USE hyperbolic_solver
  USE equations_compressible
  USE freundBC 
  USE URANS_compressible 
  USE VT                      ! Spatial Adaptive Epsilon
#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
  USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif
  USE error_handling 


  !
  ! case specific variables
  !

  !REAL (pr) :: MAreport, CFLreport, CFLconv, CFLacou, maxsos, mydt_orig
  !REAL (pr) :: peakchange!, maxMa
  !REAL (pr) :: Y_Xhalf, Tconst, Pint, gammR
  !REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma, YR
  !REAL (pr) :: e0top, e0bot, e0right,e0left, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot ,velleft  !used anymore?
  !REAL (pr) ::  e0,rho0
  !REAL (pr), ALLOCATABLE, DIMENSION (:) :: Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot, Lxyz
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Lxyz
  !REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0, gammBC
  !REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) ::  Re, Pra, Sc, Fr, Ma!, At
  !INTEGER :: ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,nutil
  INTEGER :: nmsk,n_util
  !LOGICAL :: BC_perturb, IC_blasius, perturb_forcing 
  !LOGICAL :: NS ! if NS=.TRUE. - Navier-Stoke, else Euler
  !LOGICAL :: brinkman_penal, vp  !penalization type flags
  !LOGICAL :: adaptAt
  LOGICAL ::  saveUtil  !4extra - this whole line
  !INTEGER :: adaptvel 
  !REAL (pr) :: VelScale 
  !INTEGER :: nmvt, ncvt(3), nmvl, nnms !4extra - this whole line
  !INTEGER, ALLOCATABLE :: ngdy(:) !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: modczn
  !REAL (pr) ::  tempscl, specscl
  !INTEGER ::  locnvar
  !LOGICAL ::  adaptden, adapteng, adaptspc, adaptprs 
  !LOGICAL :: adaptvelonly, adaptspconly, adapttmp
  !LOGICAL :: convcfl, strainratecfl, vorticityCFL

  LOGICAL :: use_OS_IC 
  LOGICAL :: use_smooth_noise_ic
  LOGICAL :: use_rans_ic

  !REAL (pr) :: porosity
  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity
  !REAL (pr), DIMENSION(200) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 200 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target, Re_bulk_target                                                !spatio-temporal averaged values
  LOGICAL :: target_Rt, target_Rb  !flags for two types of dynamic_grav, based on either target bulk or target wall Reynolds number. 

  LOGICAL :: restart_avg !flag to restart averaging for the following quantities
  REAL (pr) :: Re_taum_avg,     &
               Re_bulk_avg,     &
               grav_coeff_avg,  &
               rho_w_avg(1:2),  &
               Re_tau_avg(1:2), &
               u_tau_avg(1:2),  &
               T_tau_avg(1:2)    !temporal average quantities

  !LOGICAL :: mesh_clustering
  REAL (pr) :: mesh_cluster_param 

  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: h_phys ! grid spacing in the physical domain
  INTEGER :: h_phys_opt ! options flag for h_phys calculation
  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field

  ! Smagorinsky model
  LOGICAL :: user_smagorinsky = .FALSE.                  ! Flag for activating a user_case defined smagorinsky model
  REAL (pr), DIMENSION(:), ALLOCATABLE :: user_mu_turb   ! Eddy viscosity
  REAL (pr) :: user_pr_turb, user_sc_turb, user_van_driest, user_cs

  LOGICAL :: use_spalding_ic
  REAL (pr), PARAMETER :: kappa = 0.41_pr
  REAL (pr), PARAMETER :: b = 5.1_pr
  REAL (pr), PARAMETER :: u_plus_mx = 17.0_pr !18.0_pr   !This value is a initial guess. Ideal value should give desired bulk mass flow

  REAL (pr) :: a = kappa*b

  REAL (pr) :: Tlow, Thigh
  LOGICAL :: use_anisothermal_ic

  LOGICAL :: tvTBC !time varying inflow
  REAL(pr) :: tvTBC_ts !time varying inflow time scale

  LOGICAL :: save_vel
  INTEGER, ALLOCATABLE, PROTECTED :: &
        n_vel_avg(:), &     ! Velocity
        n_velstress_avg(:)          ! Reynolds stresses

CONTAINS

  SUBROUTINE newton_iteration(x, y, f, df)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: y
    REAL (pr) :: x, xn, tol, floor, pi, g, yn
    INTEGER :: maxit, i
    INTERFACE 
      FUNCTION f(x)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, f
      END FUNCTION f

      FUNCTION df(x)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, df
      END FUNCTION df
    END INTERFACE

    tol = 1.0e-07_pr
    floor = 1.0e-13_pr
    maxit = 1000

    !coles's law
    pi = (kappa/2.0_pr)*(u_plus_mx - 1.0_pr/kappa*(log(Re_tau_target)+a))
    g = (1.0_pr+6.0_pr*pi)*(y/Re_tau_target)**2 - (1.0_pr+4.0_pr*pi)*(y/Re_tau_target)**3
    yn = y * exp(g) ! y^+ * exp(g) = f(u^+)

    DO i = 1, maxit
       IF (abs(df(x)) .LE. floor) STOP
       xn = x - (f(x)-yn)/df(x)
       IF ( abs(x-xn) .LE. tol*abs(xn) ) EXIT
       x = xn
    END DO
       
  END SUBROUTINE newton_iteration

  FUNCTION func(x)
    IMPLICIT NONE
    REAL (pr) :: x, func

    !spalding's law
    func = x + exp(-a)*(exp(kappa*x) - 1.0_pr - kappa*x - (kappa*x)**2/(2.0_pr*1.0_pr) - (kappa*x)**3/(3.0_pr*2.0_pr*1.0_pr) - (kappa*x)**4/(4.0_pr*3.0_pr*2.0_pr*1.0_pr))

  END FUNCTION func

  FUNCTION dfunc(x)
    IMPLICIT NONE
    REAL (pr) :: x, dfunc

    dfunc = 1.0_pr + exp(-a)*(exp(kappa*x)*kappa - kappa - 2.0_pr*x*kappa**2/(2.0_pr*1.0_pr) - 3.0_pr*x**2*kappa**3/(3.0_pr*2.0_pr*1.0_pr) - 4.0_pr*x**3*kappa**4/(4.0_pr*3.0_pr*2.0_pr*1.0_pr))

  END FUNCTION dfunc

  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp

    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: channel_isothermal' 
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variables 
    CALL compressible_setup_pde
    CALL compressible_setup_mean

    IF (imask_obstacle) THEN
        CALL register_var( 'Mask',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( saveUtil) THEN 
        CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( save_vel) THEN 
        CALL register_var( 'X_VelocityAVG  ', integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        IF( dim .GE. 2 ) CALL register_var( 'Y_VelocityAVG  ', integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),&
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        IF( dim .GE. 3 ) CALL register_var( 'Z_VelocityAVG  ', integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )

      CALL register_var( 'XX_velStress_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      IF( dim .GE. 2 ) THEN
        CALL register_var( 'XY_velStress_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        CALL register_var( 'YY_velStress_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      END IF
      IF( dim .GE. 3 ) THEN
        CALL register_var( 'XZ_velStress_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        CALL register_var( 'YZ_velStress_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        CALL register_var( 'ZZ_velStress_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      END IF

    END IF !save_vel


    !Use variable thresholding
    CALL setup_VT

    CALL setup_mapping() 
    CALL finalize_setup_VT
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean
    !CALL set_exact( get_index('Pressure'), (/.TRUE.,.TRUE./) )  ! Set pressure as an exact solution

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask') 
    n_util = get_index('Utility') 

    IF (ALLOCATED(n_vel_avg)) DEALLOCATE(n_vel_avg)
    ALLOCATE (n_vel_avg(dim))
    n_vel_avg(1) = get_index('X_VelocityAVG') 
    IF(dim.GE.2) n_vel_avg(2) = get_index('Y_VelocityAVG') 
    IF(dim.GE.3) n_vel_avg(3) = get_index('Z_VelocityAVG') 

    ! Velocity based Reynolds stresses 
    IF (ALLOCATED(n_velstress_avg)) DEALLOCATE(n_velstress_avg)
    ALLOCATE( n_velstress_avg(dim*(dim+1)/2) )
    n_velstress_avg(1)      = get_index('XX_velStress_AVG') 
    IF( dim .GE. 2 )THEN
        n_velstress_avg(2)  = get_index('XY_velStress_AVG') 
        n_velstress_avg(3)  = get_index('YY_velStress_AVG') 
    END IF
    IF( dim .GE. 3 )THEN
        n_velstress_avg(4)  = get_index('XZ_velStress_AVG') 
        n_velstress_avg(5)  = get_index('YZ_velStress_AVG') 
        n_velstress_avg(6)  = get_index('ZZ_velStress_AVG') 
    END IF
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(n_den) = .TRUE.
       n_var_hyper(n_mom(1:dim)) = .TRUE.
       n_var_hyper(n_eng) = .TRUE.
       IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(n_den) = .TRUE.
!       n_var_hyper_active(n_eng) = .TRUE.
       n_var_hyper_active = .TRUE.
       
       ! URANS variables (does not work for now)
!       IF(sgsmodel > sgsmodel_max) THEN
        IF(sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) THEN
          n_var_hyper = .FALSE.
!!$          IF( n_mvort > 0 ) THEN
!!$             n_var_hyper(n_mvort) = .TRUE.
!!$          ELSE
!!$             n_var_hyper(n_var_K) = .TRUE.
!!$             n_var_hyper(n_var_W) = .TRUE.
!!$          END IF
          n_var_hyper(n_var_K) = .TRUE.
          n_var_hyper(n_var_W) = .TRUE.
          n_var_hyper_active = .FALSE.
          n_var_hyper_active(n_var_K) = .TRUE.
          n_var_hyper_active(n_var_W) = .TRUE.
       ELSEIF(sgsmodel == compressible_SA) THEN
          n_var_hyper(n_var_MT) = .TRUE.
          n_var_hyper_active = .FALSE.
          n_var_hyper_active(n_var_MT) = .TRUE.
       END IF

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
    USE variable_mapping
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(nlocal) :: radius ! radial coordinate
   
  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE variable_mapping
    USE penalization
    USE parallel 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER              :: j_df, wlt_type
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    REAL (pr) :: y_plus, u_plus

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr), DIMENSION(nlocal) :: distance
    REAL (pr) :: delta_min

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    INTEGER :: n_cycles
    REAL (pr) :: phase_loc
    REAL (pr), DIMENSION(18) :: fourier_coeffs 
    REAL (pr), DIMENSION(nlocal) :: signal, d_signal

    !REAL (pr), PARAMETER :: PI = 3.141592653589793_pr
    REAL (pr), DIMENSION(nlocal) :: temp, local_sutherland

    REAL (pr) :: R1, R2

    REAL (pr) :: volume_total 
       volume_total = SUM(dA)
       CALL parallel_global_sum(REAL    = volume_total               )   
       IF(par_rank .EQ. 0) PRINT *, 'INITIAL CONDITIONS VOLUME: ', volume_total

    x_phys(:,:) = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

  ! Nearest wall distance
  !IF(DIM .GE. 2) THEN
  !  distance(:) = MIN ( ABS(x_phys(:,2) - x_phys_limits(1,2)), ABS(x_phys(:,2) - x_phys_limits(2,2)) )
  !ELSE
  !  CALL error( 'Wall distance is only applicable to DIM = 2 or 3.' )
  !END IF
  CALL nearest_wall_dist(nlocal, distance)

  CALL get_local_h_phys (nlocal)
  CALL determine_deltamin(nlocal, delta_min)

  IF (par_rank .EQ. 0) print *, 'delta_min = ', delta_min

  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
!     IF ( sgsmodel > sgsmodel_max .AND. IC_restart_mode .EQ. 3) THEN
!        distance(:) = SQRT( SUM( x_phys(:,1:2)**2, DIM=2 ) ) - xyzlimits(1,1) !Assumes cylinder, not sphere 
!        u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
!        u(:,n_var_W) = Kdiss_init+(80.0_pr*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
!        IF(par_rank.EQ.0) PRINT *, IC_restart_mode,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
!     END IF

     ! Initialize URANS variables ( Ksgs_wall = 0, Kdiss_wall = 80*mu/delta_n**2 ) 
     IF ( sgsmodel > sgsmodel_max .AND. use_rans_ic ) THEN
!       IF ( sgsmodel > sgsmodel_max ) THEN
        IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
         !u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
          u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
         !u(:,n_var_W) = Kdiss_init + (80.0_pr*mu_in(Nspec)/(delta_min**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_min)
         !u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_min**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_min)
          u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
         !u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_n**2)/u(:,n_den)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
          IF(par_rank.EQ.0) PRINT *,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
        ELSEIF ( sgsmodel == compressible_SA ) THEN
          u(:,n_var_MT) = mutil_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
          IF(par_rank.EQ.0) PRINT *,'mutil_init:', mutil_init
       END IF
     END IF

     IF ( use_smooth_noise_ic ) THEN
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 233, DEFINE_Y = 0.20_pr )
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 3389, DEFINE_Y = -0.20_pr )
     IF( dim .EQ. 3 ) THEN
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 3987983, DEFINE_Y = 0.20_pr )
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 9234, DEFINE_Y = -0.20_pr )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 423, DEFINE_Z = 1.0_pr )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 42673, DEFINE_Z = -1.0_pr )
     END IF
     END IF

     !Use incompressible and anisothermal restart, i.e. linear distribution of the temperature across the channel
     IF ( use_anisothermal_ic ) THEN

       R1 = x_phys_limits(1,2)
       R2 = x_phys_limits(2,2)

       IF (tvTBC .AND. t .LE. tvTBC_ts) THEN
         tmp1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvTBC_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*(Thigh - Tlow) + Tlow
       ELSE 
         tmp1 = Thigh
       END IF

       !Set Density
       u(:,n_den)              = 1.0_pr/((x_phys(:, 2) - R1) / (R2 - R1) * (tmp1 - Tlow) + Tlow)/R_in(Nspec)

       !Set Energy for constant temperature
       u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * ((x_phys(:, 2) - R1) / (R2 - R1) * (tmp1 - Tlow) + Tlow)
     END IF

  ELSE IF (IC_restart_mode .EQ. 0) THEN

     ! Quiescent field

     !Set Density
     u(:,n_den)              = 1.0_pr

     !Set Background Momentum
     DO i=1,dim
        u(:,n_mom(i)) = 0.0_pr
     END DO

     ! Spalding's profile
     IF ( use_spalding_ic ) THEN
        i_p(0) = 1
        DO i=1,dim
           i_p(i) = i_p(i-1)*(1+nxyz(i))
        END DO
        DO j = 1, j_lev
           DO wlt_type = MIN(j-1,1),2**dim-1
              DO face_type = 0, 3**dim - 1
                 DO j_df = j, j_lev
                    DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                       i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                       IF (x_phys(i,2) .LE. 0.0_pr) THEN
                          y_plus = (1.0_pr+x_phys(i,2))*Re_tau_target
                          CALL newton_iteration(u_plus, y_plus, func, dfunc)
                       ELSE IF(x_phys(i,2) .GT. 0.0_pr) THEN
                          y_plus = (1.0_pr-x_phys(i,2))*Re_tau_target
                          CALL newton_iteration(u_plus, y_plus, func, dfunc)
                       END IF
                       u(i,n_mom(1)) = u_plus*Re_tau_target/Re
                          
                    END DO
                 END DO
              END DO
           END DO
        END DO
     ELSE 
        ! Laminar parabolic velocity profile for Poiseuille flow
        u(:,n_mom(1)) = 1.5_pr*(1.0_pr-x_phys(:,2)**2) !background flow
     END IF

     ! Uniform velocity profile
     !u(:,n_mom(1)) = 1.0_pr !background flow
     !u(:,n_mom(1)) = u(:,n_mom(1))*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
     !u(:,n_mom(1)) = 1.1_pr * TANH(  5.5_pr * distance(:) )


     IF ( use_os_ic ) THEN
        !******** Orr - Sommerfeld Solution from fourier modes *************

        !DO k = 1,2049
        !   READ(20,'(E12.5)') eigenfcn_real(k) 
        !END DO
        !DO k = 1,2049
        !   READ(20,'(E12.5)') eigenfcn_imag(k) 
        !END DO


        ! eigenfunction indice, valid on all j_level <= j_mx (where ny = 2049 at j_mx), ERIC: needs to be reconciled as a more general expression, rather than point-by-point lookup
        !iy_loc = INT((x(:,2)-xyzlimits(1,2))/(xyzlimits(2,2)-xyzlimits(1,2))*2048.0_pr) + 1  


        !u_pert(:) = eigenfcn_real(iy_loc)*COS(-x(:,1)) - eigenfcn_imag(iy_loc)*SIN(-x(:,1))
        !CALL c_diff_fast(u_pert(:), du(:,:,:), d2u(:,:,:), j_lev, nlocal, 1, 10, 1, 1, 1)
        !u(:,n_mom(1)) = u(:,n_mom(1)) + 0.085_pr*du(1,:,2)    ! %8.5 turbulence level
        !u(:,n_mom(2)) = 0.085_pr*eigenfcn_real(iy_loc)*SIN(-x(:,1)) + 0.085_pr*eigenfcn_imag(iy_loc)*COS(-x(:,1))
        n_cycles = 0
        IF ( par_rank .EQ. 0 ) THEN 
           OPEN (20, FILE='SPECTRA_OS_eigenfunction_R3000.dat', STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
           READ(20,'(I20)') n_cycles
        END IF
        CALL parallel_global_sum( INTEGER = n_cycles )
        !PRINT *, 'cycles', n_cycles
        d_signal(:) = 0.0_pr
        ! Real Part
        DO i = 0,n_cycles - 1
                fourier_coeffs(:) = 0.0_pr
                IF ( par_rank .EQ. 0 ) READ(20,'(18(E20.12))') fourier_coeffs(:)
                CALL parallel_vector_sum( REAL = fourier_coeffs(1:18), LENGTH = 18 )
                phase_loc = fourier_coeffs(18);
                signal(:) = 0.0_pr
                signal = signal + fourier_coeffs(1);
                !PRINT *, 'a_0', fourier_coeffs(1);
                DO j = 1,8
                        signal   = signal   + fourier_coeffs( 2 * j     )                 * COS( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal - fourier_coeffs( 2 * j     ) * j * phase_loc * SIN( j * phase_loc * x_phys(:,2)) * COS(- x_phys(:,1)); 
                        signal   = signal   + fourier_coeffs( 2 * j + 1 )                 * SIN( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal + fourier_coeffs( 2 * j + 1 ) * j * phase_loc * COS( j * phase_loc * x_phys(:,2)) * COS(- x_phys(:,1));
                END DO
                u(:,n_mom(2)) = u(:,n_mom(2)) + 0.02_pr*signal(:)*SIN(- x_phys(:,1)) 
        END DO
        ! Imaginary Part
        DO i = 0,n_cycles - 1
                fourier_coeffs(:) = 0.0_pr
                IF ( par_rank .EQ. 0 ) READ(20,'(18(E20.12))') fourier_coeffs(:)
                CALL parallel_vector_sum( REAL = fourier_coeffs(1:18), LENGTH = 18 )
                phase_loc = fourier_coeffs(18);
                signal(:) = 0.0_pr
                signal = signal + fourier_coeffs(1);
                !PRINT *, 'a_0', fourier_coeffs(1);
                DO j = 1,8
                        signal   = signal   + fourier_coeffs( 2 * j     )                 * COS( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal - fourier_coeffs( 2 * j     ) * j * phase_loc * SIN( j * phase_loc * x_phys(:,2)) * ( -1.0_pr )*SIN(- x_phys(:,1)); 
                        signal   = signal   + fourier_coeffs( 2 * j + 1 )                 * SIN( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal + fourier_coeffs( 2 * j + 1 ) * j * phase_loc * COS( j * phase_loc * x_phys(:,2)) * ( -1.0_pr )*SIN(- x_phys(:,1)); 
                END DO
                u(:,n_mom(2)) = u(:,n_mom(2)) + 0.02_pr*signal(:)*COS(- x_phys(:,1))
        END DO
        u(:,n_mom(1)) = u(:,n_mom(1)) + 0.02_pr * d_signal(:)    ! %8.5 turbulence level
        IF( par_rank .EQ. 0 )CLOSE(20)
        !******** Orr - Sommerfeld Solution *************

     END IF

     IF ( use_smooth_noise_ic ) THEN
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 50, 0.010_pr, 23423, DEFINE_Y = 0.20_pr ) ! - Xuan
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 50, 0.010_pr, 234463, DEFINE_Y = -0.20_pr ) !- Xuan
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 233, DEFINE_Y = 0.20_pr )
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 3389, DEFINE_Y = -0.20_pr )
     IF( dim .EQ. 3 ) THEN
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 3987983, DEFINE_Y = 0.20_pr )
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 9234, DEFINE_Y = -0.20_pr )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 423, DEFINE_Z = 1.0_pr )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 42673, DEFINE_Z = -1.0_pr )
     END IF
     END IF

    
     !Set Energy for constant temperature
     u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
     !Set species
     IF (Nspec>1) u(:,n_spc(:)) = 0.0_pr


     idim = dim + 2
     !IF ( sgsmodel > sgsmodel_max ) idim = idim + 2
     IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
        idim = idim + 2
     ELSEIF ( sgsmodel == compressible_SA ) THEN
        idim = idim + 1
     END IF
     DO i = 1, idim
        tmp1 = MINVAL(u(:,i))
        tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF(par_rank .EQ. 0) PRINT *, 'Initialize var', i, tmp1,tmp2
     END DO
             
     nwlt_max = nwlt
     CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
     IF(par_rank .EQ. 0 ) PRINT *, 'nwlt_max:', nwlt_max

     ! Initialize URANS variables ( Ksgs_wall = 0, Kdiss_wall = 80*mu/delta_n**2 ) 
!     IF ( sgsmodel > sgsmodel_max ) THEN
      IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
       !u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
        u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
       !u(:,n_var_W) = Kdiss_init + (80.0_pr*mu_in(Nspec)/(delta_min**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_min)
       !u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_min**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_min)
        u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
       !u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_n**2)/u(:,n_den)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
        IF(par_rank.EQ.0) PRINT *,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
      ELSEIF ( sgsmodel == compressible_SA ) THEN
        u(:,n_var_MT) = mutil_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
        IF(par_rank.EQ.0) PRINT *,'mutil_init:', mutil_init
      END IF

     ! Initialize Cf and Yplus fields
     IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN
       u(:, n_var_cf) = 0.0_pr
       u(:, n_var_yPlus) = 0.0_pr
     END IF

     ! Initialize fd for DDES model
     IF ( sgsmodel > sgsmodel_max .AND. user_DDES) u(:, n_var_fd) = 0.0_pr

     ! Initialize fd for IDDES model
     IF ( sgsmodel > sgsmodel_max .AND. user_IDDES) THEN 
        u(:, n_var_fdt) = 0.0_pr
        u(:, n_var_fB) = 0.0_pr
        u(:, n_var_fe) = 0.0_pr
        u(:, n_var_fd_tilde) = 0.0_pr
     END IF

     !introduce boundary conditions so that the code will adapt on IC's if
     !necessary
     DO ie = 1, ne_local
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
                 IF( ABS(face(2)) == 1  ) THEN  !Left and Right - Full
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      u(iloc(1:nloc),ie)              =  0.0_pr  !no-slip
                   ELSE IF(ie == n_eng) THEN
                      u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*cv_in(Nspec) * F_compress * 1.0_pr !temperatures
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      u(iloc(1:nloc),ie)              =  0.0_pr  !no-slip
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                     !u(iloc(1:nloc),ie)              =  80.0_pr*mu_in(Nspec)/(delta_min**2) !Kdiss_wall = 80*mu/delta_n**2
                     !u(iloc(1:nloc),ie)              =  C_delta_n*mu_in(Nspec)/(delta_min**2) !Kdiss_wall = 80*mu/delta_n**2
                      u(iloc(1:nloc),ie)              =  C_delta_n*mu_in(Nspec)/(delta_n**2) !Kdiss_wall = 80*mu/delta_n**2
                     !u(iloc(1:nloc),ie)              =  C_delta_n*mu_in(Nspec)/(delta_n**2)/u(iloc(1:nloc),n_den) !Kdiss_wall = 80*mu/delta_n**2
                     ! variable viscosity
                     !IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
                     !   temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
                     !   ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
                     !   local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
                     !   u(iloc(1:nloc),ie) = u(iloc(1:nloc),ie) * local_sutherland( iloc(1:nloc) )
                     !END IF
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      u(iloc(1:nloc),ie)              =  0.0_pr  !no-slip
                   END IF

                 END IF
              END IF
           END IF
        END DO
     END DO

  END IF !IC_restart_mode

  ! Initialize Freund zone
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN
    freund_damping_target(1:2,1:dim,n_den)    = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(:)) = 0.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(1)) = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_eng)    = 0.5_pr*SUM(freund_damping_target(1:2,1:dim,n_mom(1:dim))**2.0_pr, DIM=3)/freund_damping_target(1:2,1:dim,n_den) &
                                                + freund_damping_target(1:2,1:dim,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
    ! URANS variables
    !IF ( sgsmodel > sgsmodel_max ) THEN
    IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      freund_damping_target(1:2,1:dim,n_var_K) = Ksgs_init
      freund_damping_target(1:2,1:dim,n_var_W) = Kdiss_init
    ELSEIF ( sgsmodel == compressible_SA ) THEN
      freund_damping_target(1:2,1:dim,n_var_MT) = mutil_init
    END IF

    freund_damping_active = .TRUE.  
  END IF
  IF ( use_freund_convect ) THEN 
    freund_convect_active = .TRUE.  
  END IF

  !variable thresholding
  IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
       CALL user_initial_conditions__VT(u, nlocal, ne_local)!, t_local, scl, scl_fltwt, iter)

  nwlt_total = nwlt
  CALL parallel_global_sum(INTEGER=nwlt_total) 
  IF (par_rank .EQ. 0) THEN
        PRINT *, '********************************************'
        PRINT *, '* j_lev = ',j_lev,        '  *' 
        PRINT *, '* nwlt  = ', nwlt_total,  '  *' 
        PRINT *, '********************************************'
  END IF

END SUBROUTINE user_initial_conditions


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
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: tmp

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)

    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the URANS module is not set up for multiple species, requires modification'
       STOP
    END IF 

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
                IF( ABS(face(2)) == 1  ) THEN  ! upper and lower walls 
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
                   END IF
                   IF( face(2) == -1  ) THEN  ! lower walls 
                      IF(ie == n_eng) THEN
                         ! For multi species implementation, will need to average for cv
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * Tlow     !Dirichlet conditions - Isothermal, no slip
                      END IF
                   ELSE IF(face(2) == 1) THEN ! upper walls
                      IF(ie == n_eng) THEN
                         ! For multi species implementation, will need to average for cv
                         IF (tvTBC .AND. t .LE. tvTBC_ts) THEN
                           tmp = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvTBC_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*(Thigh - Tlow) + Tlow
                         ELSE 
                           tmp = Thigh
                         END IF
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * tmp     !Dirichlet conditions - Isothermal, no slip
                      END IF
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC



  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    denshift = nlocal*(n_den-1)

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
                IF( ABS(face(2)) == 1  ) THEN  ! upper and lower walls 
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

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
    REAL (pr) :: p_bc

    REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland
    REAL (pr) :: delta_min
    REAL (pr) :: tmp1, tmp2

    denshift=nlocal*(n_den-1)

    CALL determine_deltamin(nlocal,delta_min)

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
                IF( ABS(face(2)) == 1  ) THEN  ! upper and lower walls 
                   IF(ie == n_mom(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                     !rhs(shift+iloc(1:nloc)) = 80.0_pr*mu_in(Nspec)/(delta_min**2)      ! wall level (delta_n, orig by input, here estimated by delta_min)
                     !rhs(shift+iloc(1:nloc)) = C_delta_n*mu_in(Nspec)/(delta_min**2)      ! wall level (delta_n, orig by input, here estimated by delta_min)
                      rhs(shift+iloc(1:nloc)) = C_delta_n*mu_in(Nspec)/(delta_n**2)      ! wall level (delta_n by input)
                     !rhs(shift+iloc(1:nloc)) = C_delta_n*mu_in(Nspec)/(delta_n**2)/u(iloc(1:nloc),n_den)      ! wall level (delta_n by input)
                     ! variable viscosity
                      IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
                         temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
                         ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
                         local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
                         rhs(shift+iloc(1:nloc)) = rhs(shift+iloc(1:nloc)) * local_sutherland( iloc(1:nloc) )
                      END IF
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs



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

  END FUNCTION user_chi

  FUNCTION user_mapping (xlocal, nlocal, t_local )
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping 

    user_mapping(:,1:dim) = xlocal(:,1:dim)

    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN 
       user_mapping(:,:) = channel_tanh( xlocal, nlocal, mesh_cluster_param, 2 )
    END IF

    !IF( transform_dir(1) .NE. 1 &
    !    .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
    IF( transform_dir(3) .NE. 0 .AND. dim .GE. 3  ) THEN
       CALL error( 'Incorrect transform directions for acoustic scattering case.  Check transform_dir()' )
    END IF

  END FUNCTION user_mapping

  FUNCTION user_set_ixyz_cls(ixyz_w, flag)
    USE wlt_vars!, ONLY: dim 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag
    INTEGER  :: j_plane_loc, step
    INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
    INTEGER, DIMENSION (dim) :: user_set_ixyz_cls

    user_set_ixyz_cls = ixyz_w

  END FUNCTION user_set_ixyz_cls


  FUNCTION user_rhs (u_integrated,scalar)
    USE shared_gradU
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    INTEGER, PARAMETER :: meth = HIGH_ORDER

    CALL compressible_primitive(u_integrated, meth)
    IF ( sgsmodel > sgsmodel_max) CALL URANS_compressible_primitive(u_integrated, meth)

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 
    !
    ! URANS models ( sgsmodel = 21 (KEPS), 22 (KOME), 23 (KOMET) ) 
    !
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_rhs( user_rhs, u_integrated, meth )

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) &
    CALL compressible_gradConserv(u_integrated, ng, ne, 0, .TRUE., .FALSE.)

    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs



  FUNCTION user_Drhs (u_p, u_prev, meth)
    USE shared_gradU
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL compressible_primitive_pert(u_p, u_prev, meth)
    IF ( sgsmodel > sgsmodel_max) CALL URANS_compressible_primitive_pert(u_p, u_prev, meth)

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    !
    ! URANS models ( sgsmodel = 21 (KEPS), 22 (KOME), 23 (KOMET) ) 
    !
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs( user_Drhs, u_p, u_prev, meth )

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) &
    CALL compressible_gradConserv(u_p, ng, ne, 0, .TRUE., .FALSE.)

    IF ( use_freund_damping ) CALL freund_damping_drhs( user_Drhs, u_p, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs( user_Drhs, u_p, u_prev, j_lev ) 

    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic(u_p,ng,user_Drhs)
    END IF

  END FUNCTION user_Drhs



  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    INTEGER :: ie, shift

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )
    !
    ! URANS models ( sgsmodel = 21 (KEPS), 22 (KOME), 23 (KOMET) ) 
    !
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs_diag( user_Drhs_diag, u_prev, meth )

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF

  END FUNCTION user_Drhs_diag



  SUBROUTINE user_project (u, p, nlocal, meth)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    !no projection for compressible flow
  END SUBROUTINE user_project

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u, j_mn_, startup_flag)
    USE parallel
    USE penalization
    USE variable_mapping
    USE vector_util_mod
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER, INTENT (IN) :: j_mn_
    INTEGER, INTENT (IN) :: startup_flag

    REAL (pr), DIMENSION (1:nwlt, dim)           :: v
    REAL (pr), DIMENSION (1:nwlt,dim*(dim+1)/2)  :: s_ij
    REAL (pr), DIMENSION (1:nwlt)                :: mu_loc, p, rad
    REAL (pr), DIMENSION(1:nwlt,1:dim) :: stress
    REAL (pr), DIMENSION(1:dim) :: force 
    
    INTEGER :: i,idim, j, i_plane, nx_plane, ny_plane, step, jj, ie
    INTEGER :: inwlt(1), proc
    INTEGER, DIMENSION(1:dim) :: ixyz, ixyz_line

    REAL (pr), DIMENSION(1:nwlt,1:dim) :: x_phys, cyl_norm 
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: profiles, profs_spanavg
    CHARACTER (LEN=4) :: it_string

    LOGICAL :: test_forcewrite

    IF( dim .EQ. 3 .AND. additional_planes_active ) THEN
 
      IF (par_rank .EQ. 0) PRINT *, 'n_additional_planes: ', n_additional_planes
      step = MAX(1,2**(j_lev-MIN(j_additional_planes,j_lev)))
      ny_plane = nxyz(2)/step+1-prd(2)
      ALLOCATE(profiles(ny_plane,n_var),profs_spanavg(ny_plane,n_var))

      profs_spanavg = 0.0_pr
      DO i_plane = 1, n_additional_planes
         CALL streamwiseavg_additional_plane( profiles, u(:,1:n_var), i_plane,  nwlt, n_var ) 
         profs_spanavg = profs_spanavg + profiles
      END DO
      profs_spanavg(:,:) = profs_spanavg(:,:)/n_additional_planes

      !
      !check control file <run name>.forcewrite in working directory,
      !
      INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

      IF (t  >= twrite .OR. test_forcewrite ) THEN
        WRITE(it_string,'(I4.4)') iwrite

        IF (par_rank .EQ. 0) THEN
          OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_profiles.'//it_string//'.stat', STATUS = 'UNKNOWN', form="FORMATTED")
          DO i = 1,n_var-1
             WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='NO') u_variable_names(i) 
          END DO
          WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='YES') u_variable_names(n_var)
          DO i = 1,ny_plane
            DO j = 1,n_var-1
               WRITE( UNIT=431, ADVANCE='NO', FMT='(2X, E20.12)') profs_spanavg(i,j) 
            END DO
            WRITE( UNIT=431, ADVANCE='YES', FMT='(2X, E20.12)') profs_spanavg(i,n_var)
          END DO
          CLOSE(UNIT=431, STATUS= 'KEEP')
        END IF

      END IF

    ELSE IF (dim .EQ. 2 .AND. additional_lines_active) THEN

      step = MAX(1,2**(j_lev-MIN(j_additional_lines,j_lev)))

      ny_plane = nxyz(2)/step+1-prd(2)
      IF (ALLOCATED(profiles)) DEALLOCATE(profiles)
      ALLOCATE(profiles(ny_plane,n_var))

      profiles = 0.0_pr

      !---------- go through all points on the line for  j <= j_line ------------------
      DO idim = 1, dim
        ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i)), DIM = 1  ) - 1 )*step
      END DO

      jj = 0
      ixyz(1:dim) = ixyz_line(1:dim)
      DO i=0,nxyz(dir_lines(1))-prd(dir_lines(1)),STEP
        jj = jj + 1
        ixyz(dir_lines(1)) = i

        CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
        IF (proc.EQ.par_rank) THEN
          CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

          DO ie = 1, n_var
            profiles(jj,ie) = u(inwlt(1),ie)
          END DO

        END IF
        CALL parallel_vector_sum( REAL=profiles(jj,1:n_var), LENGTH=n_var)
      END DO

      !
      !check control file <run name>.forcewrite in working directory,
      !
      INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

      IF (t  >= twrite .OR. test_forcewrite ) THEN
        WRITE(it_string,'(I4.4)') iwrite

        IF (par_rank .EQ. 0) THEN
          OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_profiles.'//it_string//'.stat', STATUS = 'UNKNOWN', form="FORMATTED")
          DO i = 1,n_var-1
             WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='NO') u_variable_names(i) 
          END DO
          WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='YES') u_variable_names(n_var)
          DO i = 1,ny_plane
            DO j = 1,n_var-1
               WRITE( UNIT=431, ADVANCE='NO', FMT='(2X, E20.12)') profiles(i,j) 
            END DO
            WRITE( UNIT=431, ADVANCE='YES', FMT='(2X, E20.12)') profiles(i,n_var)
          END DO
          CLOSE(UNIT=431, STATUS= 'KEEP')
        END IF

      END IF


    END IF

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
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: YR, gammR  ! temporary calculation quantities 
    REAL (pr) :: dh_additional_planes
    INTEGER :: io

    CALL compressible_read_input()
    CALL compressible_mean_read_input()
    CALL freund_read_input()  

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    call input_logical ('use_os_ic',use_os_ic,'stop', 'use_os_ic: use Orr-Sommerfeld solution from file for initial condition') 
    use_smooth_noise_ic = .FALSE.
    call input_logical ('use_smooth_noise_ic',use_smooth_noise_ic,'default', 'use_smooth_noise_ic: use smooth Gaussian perturbations for initial condition') 
    use_rans_ic = .FALSE.
    call input_logical ('use_rans_ic',use_rans_ic,'default', 'use_rans_ic: use fresh initial conditions for RANS turbulence variables') 
    use_spalding_ic = .FALSE.
    call input_logical ('use_spalding_ic',use_spalding_ic,'default', 'use_spalding_ic: use Spalding Law for the initial velocity profile') 

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')



    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )
    call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')
    call input_real ('Re_bulk_target',Re_bulk_target,'stop',' Re_bulk_target: Target Bulk Reynolds Number')

    target_Rt = .TRUE.
    call input_logical ('target_Rt',target_Rt,'default', 'target_Rt: T to adapt gravity coeff based on target wall Reynolds number') 
    target_Rb = .FALSE.
    call input_logical ('target_Rb',target_Rb,'default', 'target_Rb: T to adapt gravity coeff based on target bulk Reynolds number') 

    restart_avg = .FALSE.
    call input_logical ('restart_avg',restart_avg,'default', 'restart_avg: flag to restart averaging for the case-related quantities') 

    save_vel = .FALSE.
    call input_logical ('save_vel',save_vel,'default', 'save_vel: flag to save time averaged velocity and velocity based Reynolds stress components') 

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
     
    ! mesh stretching

    !call input_logical ('mesh_clustering',mesh_clustering,'stop', 'mesh_clustering: Turn clustering optimizations on or off (F - use const aspect ration cylindrical formulation)') 
    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers')

    h_phys_opt = 0
    call input_integer ('h_phys_opt',h_phys_opt,'default','h_phys_opt: 0 - get h_phys using curvilinear jacobian; 1 - get h_phys using non-adaptive indices')

    call input_real ('Tlow',Tlow,'stop',' Tlow: low wall Temperature')
    call input_real ('Thigh',Thigh,'stop',' Thight: high wall Temperature')

    tvTBC = .FALSE.
    call input_logical ('tvTBC',tvTBC,'default', 'tvTBC: T to use time varying top wall temp BC' )

    IF (tvTBC) THEN
    tvTBC_ts = 4.0_pr*pi
    call input_real ('tvTBC_ts',tvTBC_ts,'default', 'tvTBC_ts: time varying top wall temp BC' )
    END IF

    use_anisothermal_ic = .FALSE.
    call input_logical ('use_anisothermal_ic',use_anisothermal_ic,'default', 'use_anisothermal_ic: use linear distribution of the temperature across the channel for restart') 
 
    IF (par_rank.EQ.0) THEN
       PRINT *, 'Using Re=', Re     
    END IF

    IF (.NOT. (restart_avg .OR. IC_restart_mode==0) .AND. dynamic_gravity) THEN
      io = 0
      grav_coeff = 0.0_pr
      IF (par_rank.EQ.0) THEN
         OPEN  (UNIT=430, FILE = 'grav_coeff.log', FORM='formatted', STATUS='UNKNOWN', IOSTAT=io)
         READ (430, *)  grav_coeff
         CLOSE (430)
      END IF

      CALL parallel_global_sum(INTEGERMAXVAL=io)
      IF (io /= 0) THEN
        CALL error( 'Error occurs when opening grav_coeff.log' ) 
      END IF
      CALL parallel_global_sum(REAL=grav_coeff)
    END IF

    IF( .NOT. (restart_avg .OR. IC_restart_mode==0) ) THEN
      io = 0
      Re_taum_avg     = 0.0_pr
      Re_bulk_avg     = 0.0_pr 
      grav_coeff_avg  = 0.0_pr
      rho_w_avg(1:2)  = 0.0_pr
      Re_tau_avg(1:2) = 0.0_pr
      u_tau_avg(1:2)  = 0.0_pr
      T_tau_avg(1:2)  = 0.0_pr
      IF (par_rank.EQ.0) THEN
         OPEN  (UNIT=430, FILE = 'Avg_coeff.log', FORM='formatted', STATUS='UNKNOWN', IOSTAT=io)
         READ (430, *)
         READ(430,*) &
                     Re_taum_avg,     &
                     Re_bulk_avg,     &
                     grav_coeff_avg,  &
                     rho_w_avg(1:2),  &
                     Re_tau_avg(1:2), &
                     u_tau_avg(1:2),  &
                     T_tau_avg(1:2)    
         CLOSE (430)
      END IF

      CALL parallel_global_sum(INTEGERMAXVAL=io)
      IF (io /= 0) THEN
        CALL error( 'Error occurs when opening Avg_coeff.log' ) 
      END IF
      CALL parallel_global_sum(REAL=Re_taum_avg     )
      CALL parallel_global_sum(REAL=Re_bulk_avg     )
      CALL parallel_global_sum(REAL=grav_coeff_avg  )
      CALL parallel_vector_sum(REAL=rho_w_avg(1:2) , LENGTH = 2)
      CALL parallel_vector_sum(REAL=Re_tau_avg(1:2), LENGTH = 2)
      CALL parallel_vector_sum(REAL=u_tau_avg(1:2) , LENGTH = 2)
      CALL parallel_vector_sum(REAL=T_tau_avg(1:2) , LENGTH = 2)
    END IF

    CALL set_F_compress( 1.0_pr/Ma**2 / gamm(1) )
    ! Set properties
    DO i = 1, Nspec
       IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       ! All molecular weights set equal
       !CALL set_thermo_props( 1.0_pr, 1.0_pr/MW_in(i) * gamm_loc(i)/(gamm_loc(i)-1.0_pr), gamm_loc(i), i )  ! To consistantly initialize derived thermo properties 
       CALL set_thermo_props( 1.0_pr/MW_in(i) * gamm(i)/(gamm(i)-1.0_pr), 1.0_pr/MW_in(i), i )  ! To consistantly initialize derived thermo properties 
    END DO

    !grav_coeff_hist = grav_coeff
    !Re_bulk_hist = Re
    !Re_tau_hist = Re_tau_target 

    ! Intermediate quantities for calculating diffusivity
    IF( ALLOCATED( YR ) ) DEALLOCATE( YR )
    IF( ALLOCATED( gammR ) ) DEALLOCATE( gammR )
    ALLOCATE( YR(1:Nspec), gammR(1:Nspec) )
    YR(:) = MW_in(:) / SUM(MW_in(1:Nspec))                                   
    IF( Nspec .GT. 1 ) YR(Nspec) = 1.0_pr - SUM(YR(1:Nspecm)) ! higher accuracy
    gammR = SUM(cp_in(:)*YR(:))/( SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)) )   
    DO i = 1, Nspec
       CALL set_dynamic_viscosity( 1.0_pr/Re, i )
       CALL set_conductivity( 1.0_pr/Re/Pra*gammR(i)/(gammR(i)-1.0_pr), i )   
       CALL set_diffusivity( 1.0_pr/Re/Sc, i )
    END DO
    IF (par_rank.EQ.0) THEN
            print *, 'gammR',gammR
            print *, 'YR',YR
    END IF
    DEALLOCATE( YR )
    DEALLOCATE( gammR )


    IF (par_rank.EQ.0) THEN
            print *, 'f_comp',F_compress
            print *, 'cp',cp_in
            print *, 'cv',cv_in
            print *, 'R',R_in
            print *, 'mu_in',mu_in
            print *, 'kk_in',kk_in
            print *, 'bd_in',bd_in
            print *, 'gamma',gamm
            print *, 'MW',MW_in
    END IF
    
     !IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))
     IF (.NOT. ALLOCATED(Lxyz)) ALLOCATE(Lxyz(1:dim))

     !pi=4.0_pr*ATAN(1.0_pr) !already defined in share_consts
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)

     xyzlimits(1,1) = -2.0_pr*pi
     xyzlimits(2,1) = 2.0_pr*pi

     IF (dim .EQ. 3) THEN
        xyzlimits(1,dim) = -2.0_pr/3.0_pr*pi
        xyzlimits(2,dim) = 2.0_pr/3.0_pr*pi
     END IF

    !variable thresholding
    CALL user_read_input__VT

    IF (dim .EQ. 3 .AND. additional_planes_active ) THEN
      n_additional_planes = 19 ! An odd number
      dh_additional_planes = (xyzlimits(2,dim) - xyzlimits(1,dim))/n_additional_planes
      IF (ALLOCATED(xyz_planes)) DEALLOCATE(xyz_planes)
      IF (ALLOCATED(dir_planes)) DEALLOCATE(dir_planes)
      ALLOCATE(xyz_planes(1:dim,1:n_additional_planes),dir_planes(1:n_additional_planes))
      DO i=1,n_additional_planes
        xyz_planes(dim, i) = REAL(-(n_additional_planes-1)/2.0_pr+(i-1),pr)*dh_additional_planes
        dir_planes(i) = 3
      END DO
      xyz_planes(1,:) = 0.0_pr
      xyz_planes(2,:) = 0.0_pr
    END IF

  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag)
    USE penalization
    USE variable_mapping 
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm,2)) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU


    REAL (pr), DIMENSION(nwlt) :: a_wall
    INTEGER :: face_type, nloc, wlt_type, k, j_df
    INTEGER :: ie, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    INTEGER, DIMENSION(nwlt)  :: iloc
    REAL (pr) :: a_total, rho_m, volume_total, vel_bulk, mu_bulk
    REAL (pr), DIMENSION(2) :: rho_wav, tau_wall, gradT_wall, Re_tau_wav, u_tau, T_tau, props 
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v
    INTEGER :: j_wall    !minimum j_level at the wall

    REAL (pr) :: y_plus_mx, delta_min, tmp1, tmp2, tmp1_old, tmp2_old
    REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.

    LOGICAL :: dummy(1:n_var)

    LOGICAL :: test_forcewrite

    REAL (pr) :: relax_avg, dt_avg
 
    IF (saveUtil) THEN
      CALL user_exact_soln ( s_ij(:,1), nwlt,  t_local, dummy) 
      u(:,n_util) = s_ij(:,1) 
    END IF
    IF (imask_obstacle) u(:,nmsk) = penal

    IF(flag .EQ. 1) THEN
    !Wall averaging:

    CALL cpu_time(tmp1)
    IF (par_rank.EQ.0) PRINT *,'>>>>>>> CPU time = ', tmp1

    j_wall = j_mn !j_lev !
    !IF( dim .EQ. 3) THEN
    !  IF(additional_planes_active) j_wall = j_additional_planes
    !ELSEIF( dim .EQ. 2) THEN
    !  IF(additional_lines_active) j_wall = j_additional_lines
    !END IF

    DO i = 1,dim
       v(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    !IF(MOD(it,21)==0   ) THEN
    IF(.TRUE.   ) THEN
       ! variable viscosity
       temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
       CALL c_diff_fast(temp(:), du(1,:,1:dim), d2u(1,:,1:dim), j_lev, nwlt, 1, 10, 1, 1, 1)
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
          ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
          local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
       END IF
       tau_wall(:)     = 0.0_pr
       gradT_wall(:)   = 0.0_pr
       a_total         = 0.0_pr
       pts_total(:)    = 0
       rho_wav(:)      = 0.0_pr
       y_plus_mx       = 0.0_pr
       CALL determine_deltamin(nwlt, delta_min) !assuming delta_min equals to the nearest wall-normal grid spacing for y_plus calc
          DO j = 1, j_wall
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                IF( face(2) == -1  ) THEN                                    !bottom wall
                   DO wlt_type = MIN(j-1,1),2**dim-1
                      DO j_df = j, j_lev
                         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            rho_wav(1)      = rho_wav(1) + u(i_bnd,n_den) 
                            pts_total(1) = pts_total(1) + 1
                            gradT_wall(1)  = gradT_wall(1) + du(1,i_bnd,2)
                            IF ( dim .EQ. 3 ) THEN
                               tau_wall(1)  = tau_wall(1) + S_ij(i_bnd,4)
                               tmp1 = SQRT(u(i_bnd,n_den)*S_ij(i_bnd,4)/(mu_in(Nspec)*local_sutherland(i_bnd) ) ) * delta_min
                               a_total = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn    
                            ELSEIF ( dim .EQ. 2) THEN
                               tau_wall(1)  = tau_wall(1) + S_ij(i_bnd,3)
                               tmp1 = SQRT(u(i_bnd,n_den)*S_ij(i_bnd,3)/(mu_in(Nspec)*local_sutherland(i_bnd) ) ) * delta_min
                               a_total = a_total + h(j_wall,1)   !y-norm area based on j_mn    
                            END IF
                            IF (tmp1 .GT. y_plus_mx) y_plus_mx = tmp1

                         END DO
                      END DO
                   END DO
                ELSE IF( face(2) == 1  ) THEN                                 !top wall
                   DO wlt_type = MIN(j-1,1),2**dim-1
                      DO j_df = j, j_lev
                         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            rho_wav(2)      = rho_wav(2) + u(i_bnd,n_den) 
                            pts_total(2) = pts_total(2) + 1
                            gradT_wall(2)  = gradT_wall(2) + du(1,i_bnd,2)
                            IF ( dim .EQ. 3 ) THEN
                               tau_wall(2)  = tau_wall(2) + S_ij(i_bnd,4)
                               tmp1 = SQRT(u(i_bnd,n_den)*S_ij(i_bnd,4)/(mu_in(Nspec)*local_sutherland(i_bnd) ) ) * delta_min
                               a_total      = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn    
                            ELSEIF ( dim .EQ. 2) THEN
                               tau_wall(2)  = tau_wall(2) + S_ij(i_bnd,3)
                               tmp1 = SQRT(u(i_bnd,n_den)*S_ij(i_bnd,3)/(mu_in(Nspec)*local_sutherland(i_bnd) ) ) * delta_min
                               a_total      = a_total + h(j_wall,1)   !y-norm area based on j_mn    
                            END IF
                            IF (tmp1 .GT. y_plus_mx) y_plus_mx = tmp1

                         END DO
                      END DO
                   END DO
                END IF
             END DO
          END DO

       !Bulk averaged values
       rho_m        = SUM(u(:,n_den)*dA)
       volume_total = SUM(dA)
       !vel_bulk     = SUM(SQRT(SUM( u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den)**2.0_pr)*dA)
       !vel_bulk     = SUM(u(:,n_mom(1))/u(:,n_den)*dA) 
       vel_bulk     = SUM(v(:,1)*dA) !bulk velocity
       mu_bulk      = SUM(mu_in(Nspec)*local_sutherland(:)*dA)
   
       !PRINT *, 'summing on proc', par_rank
       !sum across processors
       CALL parallel_vector_sum(REAL    = tau_wall(1:2),   LENGTH = 2)
       CALL parallel_vector_sum(REAL    = gradT_wall(1:2), LENGTH = 2)
       CALL parallel_vector_sum(REAL    = rho_wav(1:2),    LENGTH = 2)   
       CALL parallel_vector_sum(INTEGER = pts_total(1:2),  LENGTH = 2)  !equal sized area samples
       CALL parallel_global_sum(REAL    = a_total                    )    !area_check
       CALL parallel_global_sum(REAL    = rho_m                      )   
       CALL parallel_global_sum(REAL    = volume_total               )   
       CALL parallel_global_sum(REAL    = vel_bulk                   )   
       CALL parallel_global_sum(REAL    = mu_bulk                    )   
       CALL parallel_global_sum(REALMAXVAL = y_plus_mx )

       !SANITY CHECK
       IF(pts_total(1) .NE. pts_total(2) .AND. par_rank ==0) THEN
          PRINT *, 'WARNING: Total points on top and bottom walls do not agree', pts_total(1), pts_total(2)
       END IF

       !Wall averaging
       tau_wall(1:2)   = tau_wall(1:2)/REAL(pts_total(1:2),pr)
       gradT_wall(1:2) = gradT_wall(1:2)/REAL(pts_total(1:2),pr)
       rho_wav(1:2)    = rho_wav(1:2)/REAL( pts_total(1:2),pr) 
       !IF (tau_wall(1)-tau_wall(2) .GE. 0) THEN
       !  Re_tau        =   SQRT(rho_wav * (tau_wall(1)-tau_wall(2))/2.0_pr * Re)
       !ELSE
       !  Re_tau        = - SQRT(rho_wav * (tau_wall(2)-tau_wall(1))/2.0_pr * Re)
       !END IF
       IF (tvTBC .AND. t .LE. tvTBC_ts) THEN
         tmp1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvTBC_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*(Thigh - Tlow) + Tlow
       ELSE
         tmp1 = Thigh
       END IF
       props(1) = (1.0_pr+sutherland_const)/(Tlow+sutherland_const)*(Tlow)**(1.5_pr)
       props(2) = (1.0_pr+sutherland_const)/(tmp1+sutherland_const)*(tmp1)**(1.5_pr)
       Re_tau_wav(1:2) = SQRT( rho_wav(1:2) * ABS(tau_wall(1:2)) * Re / props(1:2) )
       Re_tau   = (Re_tau_wav(1) + Re_tau_wav(2))/2.0_pr
       u_tau(1:2) = Re_tau_wav(1:2)*props(1:2)/Re/rho_wav(1:2)
       T_tau(1:2) = props(1:2)/Re*gradT_wall(1:2)/Pra/rho_wav(1:2)/u_tau(1:2)

       !Bulk Averaging
       rho_m    = rho_m/volume_total
       vel_bulk = vel_bulk/volume_total
       mu_bulk  = mu_bulk/volume_total
       Re_bulk  = rho_m*vel_bulk/mu_bulk

 
       !
       !check control file <run name>.forcewrite in working directory,
       !
       INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

       IF (t  >= twrite .OR. test_forcewrite ) THEN
           !
           ! save Time-Varying grav_coeff
           !
           IF (par_rank.EQ.0 .AND. dynamic_gravity) THEN
              !OPEN  (UNIT=430, FILE = TRIM(res_path)//TRIM(file_gen)//'grav_coeff.log', FORM='formatted', STATUS='UNKNOWN',POSITION="APPEND")
              OPEN  (UNIT=430, FILE = 'grav_coeff.log', FORM='formatted', STATUS='UNKNOWN')
              WRITE (430, FMT='(E14.7)')  grav_coeff
              WRITE (430, FMT='(A,I12)')   'This is the last grav_coeff at iwrite ',iwrite
              CLOSE (430)
           END IF

       END IF
       
       IF ( dynamic_gravity ) THEN
          
         IF (target_Rt) THEN
          !grav_coeff = grav_coeff + 0.05_pr*grav_coeff*(Re_tau_target-Re_tau)/Re_tau_target
          !grav_coeff = MIN(0.1_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk
          grav_coeff = grav_coeff + 0.05_pr*ABS(grav_coeff)*(Re_tau_target-Re_tau)/Re_tau_target
          grav_coeff = MIN(0.1_pr,MAX(grav_coeff,-1.0e-02_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk

         ELSE IF (target_Rb) THEN
          grav_coeff = grav_coeff + 0.05_pr*ABS(grav_coeff)*(Re_bulk_target-Re_bulk)/Re_bulk_target
          grav_coeff = MIN(0.1_pr,MAX(grav_coeff,-1.0e-02_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk
        
         END IF

          !grav_coeff = grav_coeff*(1.0_pr + (1.0 - vel_bulk)*0.03_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
          !grav_coeff = grav_coeff*(1.0_pr + (1.0 - vel_bulk)*0.06_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
          !grav_coeff = MIN(0.02_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk

          !grav_coeff_hist(MOD(it,200)+1) = grav_coeff 
       END IF

       DO i = 1, Nspec
          IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       END DO


       !Temporal averaging
       !wall
       !Re_tau_hist(MOD(it,200)+1)     = Re_tau
       !bulk
       !Re_bulk_hist(MOD(it,200)+1)    = Re_bulk

       !grav_coeff_hist(MOD(it,20)+1) = !Re_tau_target**2.0_pr/Re**2.0_pr/rho_m/rho_wav !with target of Re_tau = 200
       !grav_coeff_hist(MOD(it,20)+1) = !grav_coeff_hist(MOD(it,20)+1)*(5.0_pr*(Re_tau_target-Re_tau)/Re_tau_target + 1.2_pr) !adaptive forcing to hasten convergence
       !IF(Re_bulk .GT. 2.0_pr*Re) grav_coeff_hist(MOD(it,20)+1) = grav_coeff/2.0_pr  !upper limiter to avoid high Re during transition
       !grav_coeff = SUM(grav_coeff_hist)/20.0_pr

       dt_avg = ABS( t_local - avg_timestart )
       IF (exp_avg) THEN
         relax_avg = dt / avg_timescale
       ELSE
         relax_avg = dt / (dt_avg + dt)
       END IF

       IF( (restart_avg .OR. IC_restart_mode==0) .AND. header_flag ) THEN
         Re_taum_avg     = Re_tau
         Re_bulk_avg     = Re_bulk
         grav_coeff_avg  = grav_coeff
         rho_w_avg(1:2)  = rho_wav(1:2)
         Re_tau_avg(1:2) = Re_tau_wav(1:2)
         u_tau_avg(1:2)  = u_tau(1:2)
         T_tau_avg(1:2)  = T_tau(1:2)

        IF ( save_vel) THEN 
         DO i = 1,dim
           u(:,n_vel_avg(i)) = u(:,n_mom(i))/u(:,n_den)
         END DO

         ! Velosity based Reynolds stresses
           u(:,n_velstress_avg(1)) = u(:,n_mom(1))*u(:,n_mom(1))/u(:,n_den)**2 
         IF( dim .GE. 2 ) THEN
           u(:,n_velstress_avg(2)) = u(:,n_mom(1))*u(:,n_mom(2))/u(:,n_den)**2
           u(:,n_velstress_avg(3)) = u(:,n_mom(2))*u(:,n_mom(2))/u(:,n_den)**2
         END IF
         IF( dim .GE. 3 ) THEN
           u(:,n_velstress_avg(4)) = u(:,n_mom(1))*u(:,n_mom(3))/u(:,n_den)**2
           u(:,n_velstress_avg(5)) = u(:,n_mom(2))*u(:,n_mom(3))/u(:,n_den)**2
           u(:,n_velstress_avg(6)) = u(:,n_mom(3))*u(:,n_mom(3))/u(:,n_den)**2
         END IF
        END IF !save_vel

         header_flag = .FALSE.
       END IF

       Re_taum_avg     = ( 1.0_pr - relax_avg ) * Re_taum_avg     + ( relax_avg ) * Re_tau
       Re_bulk_avg     = ( 1.0_pr - relax_avg ) * Re_bulk_avg     + ( relax_avg ) * Re_bulk
       grav_coeff_avg  = ( 1.0_pr - relax_avg ) * grav_coeff_avg  + ( relax_avg ) * grav_coeff
       rho_w_avg(1:2)  = ( 1.0_pr - relax_avg ) * rho_w_avg(1:2)  + ( relax_avg ) * rho_wav(1:2)
       Re_tau_avg(1:2) = ( 1.0_pr - relax_avg ) * Re_tau_avg(1:2) + ( relax_avg ) * Re_tau_wav(1:2)
       u_tau_avg(1:2)  = ( 1.0_pr - relax_avg ) * u_tau_avg(1:2)  + ( relax_avg ) * u_tau(1:2)
       T_tau_avg(1:2)  = ( 1.0_pr - relax_avg ) * T_tau_avg(1:2)  + ( relax_avg ) * T_tau(1:2)

     IF ( save_vel) THEN 

       ! Velocity AVG
       DO i = 1,dim
         u(:,n_vel_avg(i)) = ( 1.0_pr -  relax_avg ) * u(:,n_vel_avg(i)) + ( relax_avg ) * u(:,n_mom(i))/u(:,n_den)
       END DO

       ! Velosity based Reynolds stresses
         u(:,n_velstress_avg(1)) =  ( 1.0_pr - relax_avg ) * u(:,n_velstress_avg(1)) + ( relax_avg ) * u(:,n_mom(1))*u(:,n_mom(1))/u(:,n_den)**2 
       IF( dim .GE. 2 ) THEN
         u(:,n_velstress_avg(2)) =  ( 1.0_pr - relax_avg ) * u(:,n_velstress_avg(2)) + ( relax_avg ) * u(:,n_mom(1))*u(:,n_mom(2))/u(:,n_den)**2 
         u(:,n_velstress_avg(3)) =  ( 1.0_pr - relax_avg ) * u(:,n_velstress_avg(3)) + ( relax_avg ) * u(:,n_mom(2))*u(:,n_mom(2))/u(:,n_den)**2 
       END IF
       IF( dim .GE. 3 ) THEN
         u(:,n_velstress_avg(4)) =  ( 1.0_pr - relax_avg ) * u(:,n_velstress_avg(4)) + ( relax_avg ) * u(:,n_mom(1))*u(:,n_mom(3))/u(:,n_den)**2 
         u(:,n_velstress_avg(5)) =  ( 1.0_pr - relax_avg ) * u(:,n_velstress_avg(5)) + ( relax_avg ) * u(:,n_mom(2))*u(:,n_mom(3))/u(:,n_den)**2 
         u(:,n_velstress_avg(6)) =  ( 1.0_pr - relax_avg ) * u(:,n_velstress_avg(6)) + ( relax_avg ) * u(:,n_mom(3))*u(:,n_mom(3))/u(:,n_den)**2 
       END IF

      END IF !save_vel

       IF (t  >= twrite .OR. test_forcewrite ) THEN
           IF (par_rank.EQ.0 ) THEN
              OPEN  (UNIT=430, FILE = 'Avg_coeff.log', FORM='formatted', STATUS='UNKNOWN')
              WRITE (430, FMT='(A,I12,A)')   'Time averaged coefficients at iwrite=',iwrite,' Re_taum, Re_bulk, grav_coeff, rho_w, Re_tau, u_tau, T_tau'
              WRITE(430,'(11(E20.12))') &
                                        Re_taum_avg,     &
                                        Re_bulk_avg,     &
                                        grav_coeff_avg,  &
                                        rho_w_avg(1:2),  &
                                        Re_tau_avg(1:2), &
                                        u_tau_avg(1:2),  &
                                        T_tau_avg(1:2)    
              CLOSE (430)
           END IF

       END IF

  
         tmp1 = MINVAL(u(:,n_den)); tmp1_old = tmp1
         tmp2 = MAXVAL(u(:,n_den)); tmp2_old = tmp2
         CALL parallel_global_sum( REALMINVAL = tmp1 )
         CALL parallel_global_sum( REALMAXVAL = tmp2 )

         !IF (tmp1_old == tmp1) THEN
         !  i = MINLOC( u(:,n_den), DIM=1)
         !  PRINT *, 'par_rank', par_rank, 'rho min at', u(i, n_map(1:dim))
         !END IF

         !IF (tmp2_old == tmp2) THEN
         !  i = MAXLOC( u(:,n_den), DIM=1)
         !  PRINT *, 'par_rank', par_rank, 'rho max at', u(i, n_map(1:dim))
         !END IF

         IF(par_rank == 0) THEN 
             PRINT *, '*********************************************************'
             PRINT *, 'VOLUME        ', volume_total,               'WALL AREA       ', a_total
             PRINT *, 'DEN WAV(1)    ',  rho_wav(1),                'DEN WAV(2)      ',  rho_wav(2)
             PRINT *, 'Ret WAV(1)    ', Re_tau_wav(1),              'Ret WAV(2)      ', Re_tau_wav(2) 
             PRINT *, 'Ut  WAV(1)    ', u_tau(1),                   'Ut  WAV(2)      ', u_tau(2) 
             PRINT *, 'Tt  WAV(1)    ', T_tau(1),                   'Tt  WAV(2)      ', T_tau(2) 
             PRINT *, 'rho min       ', tmp1,                       'rho max         ', tmp2 
             !PRINT *, 'RHO_M         ', rho_m,                      'Bulk vel        ', vel_bulk
             PRINT *, 'Re_m          ', Re_bulk,                    'Re_tau          ', Re_tau
             PRINT *, 'Re_m (tmp avg)', Re_bulk_avg,                'Re_tau (tmp avg)', Re_taum_avg
             !PRINT *, 'Re_m (tmp avg)', SUM(Re_bulk_hist)/200.0_pr, 'Re_tau (tmp avg)', SUM(Re_tau_hist)/200.0_pr
             IF (dynamic_gravity) THEN
               PRINT '(A, E15.7, A, E15.7)', ' Grav_coeff    ', grav_coeff, '          Grav_coeff (tmp avg)', grav_coeff_avg 
               !PRINT '(A, E15.7, A, E15.7)', ' Grav_coeff    ', grav_coeff, '          Grav_coeff (tmp avg)', SUM(grav_coeff_hist)/200.0_pr
             ELSE IF (.NOT.dynamic_gravity) THEN
               PRINT '(A, E15.7)',           ' Grav_coeff    ', grav_coeff
             END IF
             PRINT *,'**********************************************************'
            
             !IF(header_flag) THEN
             !   OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
             !   WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
             !   !  '%t      Re_bulk             Re_tau           vel_bulk'
             !      'VARIABLES = "t", "Re_bulk", "Re_tau", "vel_bulk"'
             !   WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
             !      'ZONE T = "'//TRIM(file_gen)//'"'
             !   WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
             !      'DT = (DOUBLE DOUBLE DOUBLE DOUBLE)'
             !   header_flag = .FALSE.
             !END IF 

             !OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'OLD', form="FORMATTED", POSITION="APPEND")
             !WRITE(431,'(4(E20.12))') t, Re_bulk, Re_tau, vel_bulk 
         END IF
    END IF
       !Re_bulk    = SUM(Re_bulk_hist   )/200.0_pr
       !Re_tau     = SUM(Re_tau_hist    )/200.0_pr

    END IF

    IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN 
       CALL u_tau_y_plus_sfield(nwlt, u(:, n_var_cf), u(:, n_var_yPlus)) 
    END IF


    CALL compressible_additional_vars( t_local, flag )
    CALL compressible_cal_mean( t_local, flag )
    ! Reynolds-averaged variables
    IF ( sgsmodel > sgsmodel_max ) THEN 
       CALL URANS_compressible_additional_vars( t_local, flag )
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
             cczn = MINVAL(SQRT(gamm/MW_in/Ma**2))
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


  END SUBROUTINE user_additional_vars

  SUBROUTINE nearest_wall_dist(nlocal, distance)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    INTEGER :: idim

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,dim)       :: x_phys_limits
    REAL (pr), DIMENSION(nlocal)      :: distance

    x_phys = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)
    END DO

    ! Nearest wall distance field

    IF(DIM .GE. 2) THEN
      !distance(:) = SQRT( SUM( x_phys(:,1:dim)**2, DIM=2 ) ) - xyzlimits(1,1) ! Xuan - only works for circular cylinder geometry!

      distance(:) = MIN ( ABS(x_phys(:,2) - x_phys_limits(1,2)), ABS(x_phys(:,2) - x_phys_limits(2,2)) ) ! Xuan - only works for channel flow geometry!

      !distance(:) = 1.0_pr !test

    ELSE
      CALL error( 'Wall distance is only applicable to DIM = 2 or 3.' )
    END IF
  END SUBROUTINE nearest_wall_dist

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
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    LOGICAL  , SAVE :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       CALL compressible_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       CALL compressible_mean_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       CALL curv_mesh_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal

    INTEGER                    :: i, idim
    REAL (pr), DIMENSION(nwlt,dim) :: cfl
    REAL (pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr)                  :: min_h
    REAL (pr) :: min_w, max_w
    REAL (pr) :: inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)

    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
      cfl_out = MAX( cfl_out, freund_cal_cfl() )
    END IF 


    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       !PRINT *, 'BL pts = ', 1.0_pr/((Re)**0.5_pr*min_h)
       IF(dim .EQ.3)PRINT *, 'min/max w = ',min_w, max_w
       PRINT *, '**********************************************************'
       
    END IF
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    user_sound_speed(:) = calc_speed_of_sound( u, nwlt, neq )

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process(flag)
    USE variable_mapping
    USE shared_gradU
    IMPLICIT NONE
    INTEGER , INTENT(IN), OPTIONAL :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr), DIMENSION(nwlt) :: h_phys_max, distance_t, props, psi
    INTEGER (pr) :: i

    CALL compressible_pre_process() 
    IF (sgsmodel > sgsmodel_max ) CALL URANS_compressible_pre_process()

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) &
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .TRUE., .FALSE.)

    !IF(sgsmodel > sgsmodel_max) u(:,n_var_K) = MAX(0.0_pr,u(:,n_var_K))

    CALL nearest_wall_dist(nwlt, distance_t)
    IF( ALLOCATED(distw_t) )       DEALLOCATE( distw_t )
    ALLOCATE( distw_t(1:nwlt) )
    distw_t = MAX(distance_t, 1.0e-12) !pass true wall distance to URANS module 
 
    CALL get_local_h_phys (nwlt)

    IF (sgsmodel == compressible_SA ) THEN
        CALL determine_h_phys_max(nwlt, h_phys_max)
        IF( ALLOCATED(h_max) )       DEALLOCATE( h_max )
        ALLOCATE( h_max(1:nwlt) )
        h_max = h_phys_max !pass max(delta_x, delta_y, delta_z) distance to URANS module 

      IF (user_DDES) THEN

        CALL cal_fd(nwlt, distance_t, u(:,n_var_MTB), u(:,1:n_integrated),n_integrated, u(:,n_var_fd), props)
        !DO i = 1, nwlt
        !  IF (distance_t(i) .GT. 0.999_pr ) u(i,n_var_fd) = 1.0_pr !force fd = 1 for small fd at y = 0 due to discontinuity of gradU
        !END DO
        !CALL DDES_length_scale(nwlt, u(:,n_var_distw), distance_t, u(:,1:n_integrated),n_integrated, u(:,n_var_fd), h_phys_max, props)
        CALL DDES_length_scale(nwlt, u(:,n_var_distw), distance_t, u(:,1:n_integrated),n_integrated, u(:,n_var_fd), h_phys, h_phys_max, props)
      ELSE IF (user_IDDES) THEN

        CALL cal_fd_tilde_fe( nwlt, distance_t, u(:,n_var_MTB), u(:,1:n_integrated),n_integrated, h_phys_max, psi, u(:,n_var_fdt), u(:,n_var_fB), u(:,n_var_fd_tilde), u(:,n_var_fe) )
        !DO i = 1, nwlt
        !  IF (distance_t(i) .GT. 0.999_pr ) u(i,n_var_fd_tilde) = 0.0_pr !force fd_tilde= 0 for small fdt at y = 0 due to discontinuity of gradU
        !END DO

        CALL IDDES_length_scale(nwlt, u(:,n_var_distw), distance_t, h_phys, h_phys_max, 2, psi, u(:,n_var_fd_tilde), u(:,n_var_fe))
      ELSE
        !CALL nearest_wall_dist(nwlt, u(:,n_var_distw))
        u(:,n_var_distw) = distance_t
      END IF 
    END IF !sgsmodel 


  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

    CALL compressible_post_process() 
    IF (sgsmodel > sgsmodel_max ) CALL URANS_compressible_post_process()

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN 
      IF (user_DDES)  CALL user_post_process__VT(n_var_fd)             ! Cf: OPTIONAL
      IF (user_IDDES) CALL user_post_process__VT(n_var_fd_tilde)             ! Cf: OPTIONAL
      IF (uni_base) CALL user_post_process__VT(1) !VT with uniform base field. Used for inviscid BC.
    END IF

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 


  END SUBROUTINE user_post_process


  !! ADD_SMOOTH_NOISE:  Adds gaussian perturbations at random locations to the
  !given field
  ! field       - field to add noise to
  ! nloc        - number of points in the field
  ! number_points - number of noise perturbations to add
  ! scale       - height of the perturbations
  ! seed_input  - random seed for reproducability across initial adaptation cycles
  ! OPTIONAL ARGUMENTS:
  ! DEFINE_X    - specify perturbation locations on the x plane
  ! DEFINE_Y    - specify perturbation locations on the y plane
  ! DEFINE_Z    - specify perturbation locations on the z plane
  SUBROUTINE add_smooth_noise( field, nloc, number_points, scale, seed_input, DEFINE_X, DEFINE_Y, DEFINE_Z )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nloc, number_points, seed_input
    REAL (pr), DIMENSION(nloc), INTENT(INOUT) :: field
    REAL (pr), INTENT (IN) :: scale
    REAL (pr), OPTIONAL, INTENT (IN) :: DEFINE_X, DEFINE_Y, DEFINE_Z

    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    REAL (pr), DIMENSION(3) :: x_loc

    INTEGER :: ipoint, idim, iloc



    CALL RANDOM_SEED(SIZE=iseedsize)  
    
    ALLOCATE(seed(iseedsize))
    seed(:) = seed_input 
    CALL RANDOM_SEED(PUT=seed)
    DEALLOCATE(seed)

       
    DO ipoint = 1,number_points
      ! generate random point
      call RANDOM_NUMBER(x_loc)
      IF( par_rank .EQ. 0 ) THEN 
        x_loc(1:dim) = x_loc(1:dim) * (xyzlimits(2,1:dim) - xyzlimits(1,1:dim)) + xyzlimits(1,1:dim)
        !PRINT *, 'NOISE:', par_rank, INT( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * ipoint, x_loc(1), x_loc(2), x_loc(3)    
      ELSE
        x_loc = 0.0_pr
      END IF  
      CALL parallel_vector_sum( REAL=x_loc, LENGTH=3)
  
      IF( PRESENT(DEFINE_X) ) x_loc(1) = DEFINE_X
      IF( PRESENT(DEFINE_Y) ) x_loc(2) = DEFINE_Y
      IF( PRESENT(DEFINE_Z) ) x_loc(3) = DEFINE_Z

      ! Scale and generate point
      DO iloc = 1,nloc
        field(iloc) = field(iloc) + ( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * scale * EXP( - (SUM( ( x(iloc,1:dim) - x_loc(1:dim))**2 ))/ ( 2.0_pr*MINVAL(h(1,1:dim)/2.0_pr**(j_mx - 1)))   )
      END DO
    END DO

  END SUBROUTINE add_smooth_noise

  ! Streamwise averge over X-Y plane only, output streamwise averged profiles along Y direction
  SUBROUTINE streamwiseavg_additional_plane( result_out, integrand, i_plane,  nlocal, ne_local ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    INTEGER,                               INTENT(IN)  :: i_plane 
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), ALLOCATABLE, DIMENSION(:,:),INTENT(OUT) :: result_out        ! First index represents non-adaptive index along Y direction, second index represents ID of vars

    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_plane(1:dim), jj, nx_plane, ny_plane
    INTEGER :: j_plane_loc, proc
    INTEGER :: dir_1, dir_2 
    INTEGER :: inwlt(1)

    ! Only valid in 3 dimensions
    IF( dim .GE. 3 .AND. additional_planes_active .AND. i_plane .LE. n_additional_planes ) THEN

      j_plane_loc = MIN(j_additional_planes,j_lev)
      step = MAX(1,2**(j_lev-j_plane_loc))

      !---------- go through all points on the plane for  j <= j_plane ------------------
      DO idim = 1, dim
        ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_planes(idim,i_plane)), DIM = 1  ) - 1 )*step
      END DO

      IF (dir_planes(i_plane) .NE. dim) CALL error( 'streamwiseavg_additional_plane should ONLY be called when dir_planes = 3' )

      ! Determine in-plane directions
      idim = 1
      dir_1 = 0
      dir_2 = 0
      DO WHILE ( idim .LE. dim .AND. dir_1 .EQ. 0 ) 
        IF( idim .NE. dir_planes(i_plane) ) dir_1 = idim
        idim = idim + 1
      END DO
      DO WHILE ( idim .LE. dim .AND. dir_2 .EQ. 0 )
        IF( idim .NE. dir_planes(i_plane) ) dir_2 = idim
      END DO

      !PRINT *, 'PLANES integration test, directions to integrate:', dir_1, dir_2

      nx_plane = nxyz(dir_1)/step+1-prd(dir_1)
      ny_plane = nxyz(dir_2)/step+1-prd(dir_2)
      IF (ALLOCATED(result_out)) DEALLOCATE(result_out)
      ALLOCATE(result_out(ny_plane,ne_local))

      result_out = 0.0_pr

      !IF (par_rank .EQ. 0) PRINT *, 'number of grid points on the aditional plane #', i_plane, ' nx ', nx_plane, ' ny ', ny_plane

      jj = 0
      ixyz(dir_planes(i_plane)) = ixyz_plane(dir_planes(i_plane))
      DO j=0,nxyz(dir_2)-prd(dir_2),STEP
        jj = jj + 1
        DO i=0,nxyz(dir_1)-prd(dir_1),STEP
          ixyz(dir_1) = i
          ixyz(dir_2) = j

          CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

            DO ie = 1, ne_local
              result_out(jj,ie) = result_out(jj,ie) + integrand(inwlt(1),ie)
            END DO

          END IF
        END DO
        CALL parallel_vector_sum( REAL=result_out(jj,1:ne_local), LENGTH=ne_local)
        DO ie = 1, ne_local
          result_out(jj,ie) = result_out(jj,ie)/nx_plane
        END DO
      END DO
    END IF 

  END SUBROUTINE streamwiseavg_additional_plane


  ! Area integration (physical space) across an additional_plane
  SUBROUTINE integrate_additional_plane( result_out, integrand, i_plane,  nlocal, ne_local ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    INTEGER,                               INTENT(IN)  :: i_plane 
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), DIMENSION(ne_local),        INTENT(OUT) :: result_out        ! Vector of results, reduced across all ranks

    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_plane(1:dim)
    INTEGER :: j_plane_loc, proc
    INTEGER :: dir_1, dir_2 
    INTEGER :: inwlt(1)

    REAL (pr) :: da_plane, tmp1, tmp2, tmp3 

    result_out = 0.0_pr

    ! Only valid in 3 dimensions
    IF( dim .GE. 3 .AND. additional_planes_active .AND. i_plane .LE. n_additional_planes ) THEN

      x_phys(:,:) = user_mapping(x, nlocal, t )
      CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
      DO idim = 1, dim
        IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
          du(1:dim,:,idim) = 0.0_pr
          du(idim,:,1:dim) = 0.0_pr
          du(idim,:,idim)  = 1.0_pr
        END IF
      END DO

      j_plane_loc = MIN(j_additional_planes,j_lev)
      step = MAX(1,2**(j_lev-j_plane_loc))

      !---------- go through all points on the plane for  j <= j_plane ------------------
      DO idim = 1, dim
        ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_planes(idim,i_plane)), DIM = 1  ) - 1 )*step
      END DO

      ! Determine in-plane directions
      idim = 1
      dir_1 = 0
      dir_2 = 0
      DO WHILE ( idim .LE. dim .AND. dir_1 .EQ. 0 ) 
        IF( idim .NE. dir_planes(i_plane) ) dir_1 = idim
        idim = idim + 1
      END DO
      DO WHILE ( idim .LE. dim .AND. dir_2 .EQ. 0 )
        IF( idim .NE. dir_planes(i_plane) ) dir_2 = idim
      END DO

      !PRINT *, 'PLANES integration test, directions to integrate:', dir_1, dir_2

      ixyz(dir_planes(i_plane)) = ixyz_plane(dir_planes(i_plane))
      DO i=0,nxyz(dir_1)-prd(dir_1),STEP
        DO j=0,nxyz(dir_2)-prd(dir_2),STEP
          ixyz(dir_1) = i
          ixyz(dir_2) = j

          ! ERIC: j_lev????
          CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

            ! Calculate discrete area
            da_plane = h(j_plane_loc,dir_1)*h(j_plane_loc,dir_2)
            IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
              tmp1 = 0.0_pr
              tmp2 = 0.0_pr
              tmp3 = 0.0_pr
              DO idim = 1, dim
                !tmp1 = tmp1 + 1.0_pr*(curvilinear_jacobian(dir_1,idim,inwlt(1))*curvilinear_jacobian(dir_1,idim,inwlt(1)) )
                !tmp2 = tmp2 + 1.0_pr*(curvilinear_jacobian(dir_2,idim,inwlt(1))*curvilinear_jacobian(dir_2,idim,inwlt(1)) )
                !tmp3 = tmp3 + 1.0_pr*(curvilinear_jacobian(dir_1,idim,inwlt(1))*curvilinear_jacobian(dir_2,idim,inwlt(1)) )
                tmp1 = tmp1 + du(idim,inwlt(1),dir_1)*du(idim,inwlt(1),dir_1) 
                tmp2 = tmp2 + du(idim,inwlt(1),dir_2)*du(idim,inwlt(1),dir_2) 
                tmp3 = tmp3 + du(idim,inwlt(1),dir_1)*du(idim,inwlt(1),dir_2) 
              END DO
!print *, 'ERIC: tmp check', tmp1, tmp2, tmp3
              da_plane = SQRT( tmp1 * tmp2 - tmp3*tmp3 )*h(j_plane_loc,dir_1)*h(j_plane_loc,dir_2)
            END IF

            DO ie = 1, ne_local
              result_out(ie) = result_out(ie) + integrand(inwlt(1),ie)* da_plane
            END DO

          END IF
        END DO
      END DO
      CALL parallel_vector_sum( REAL=result_out, LENGTH=ne_local)
    END IF 

  END SUBROUTINE integrate_additional_plane


  ! Length integration (physical space) across an additional_line
  SUBROUTINE integrate_additional_line( result_out, integrand, i_line,  nlocal, ne_local ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    INTEGER,                               INTENT(IN)  :: i_line 
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), DIMENSION(ne_local),        INTENT(OUT) :: result_out        ! Vector of results, reduced across all ranks

    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_line(1:dim)
    INTEGER :: j_line_loc, proc
    INTEGER :: inwlt(1)
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    REAL (pr) :: da_line, tmp

    result_out = 0.0_pr

    ! Only valid in 3 dimensions
    IF( dim .GE. 2 .AND. additional_lines_active .AND. i_line .LE. n_additional_lines ) THEN

      x_phys(:,:) = user_mapping(x, nlocal, t )
      CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
      DO idim = 1, dim
        IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
          du(1:dim,:,idim) = 0.0_pr
          du(idim,:,1:dim) = 0.0_pr
          du(idim,:,idim)  = 1.0_pr
        END IF
      END DO


      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      !---------- go through all points on the line for  j <= j_line ------------------
      DO idim = 1, dim
        ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i_line)), DIM = 1  ) - 1 )*step
      END DO

      ! Determine in-line direction

      ixyz(1:dim) = ixyz_line(1:dim)
      DO i=0,nxyz(dir_lines(i_line))-prd(dir_lines(i_line)),STEP
        ixyz(dir_lines(i_line)) = i

        CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
        IF (proc.EQ.par_rank) THEN
          CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

          ! Calculate discrete area
          da_line = h(j_line_loc,dir_lines(i_line))
          IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
            tmp = 0.0_pr
            DO idim = 1,dim 
              !tmp = tmp + curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))* curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))
              tmp = tmp + du(idim,inwlt(1),dir_lines(i_line)) * du(idim,inwlt(1),dir_lines(i_line)) 
            END DO
            da_line = SQRT(tmp) * h(j_line_loc,dir_lines(i_line)) 
!print *, 'ERIC: area',h(j_line_loc,dir_lines(i_line)), da_line 
          END IF

          DO ie = 1, ne_local
            result_out(ie) = result_out(ie) + integrand(inwlt(1),ie)* da_line
          END DO

        END IF
      END DO

      CALL parallel_vector_sum( REAL=result_out, LENGTH=ne_local)

    END IF 

  END SUBROUTINE integrate_additional_line

  SUBROUTINE get_local_h_phys(nlocal)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER              :: i, ii, k, j, j_df, wlt_type, face_type, idim, iidim
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    
    INTEGER, DIMENSION (dim)   :: ixyz, ixyz_l, ixyz_r
    REAL (pr), DIMENSION (dim)   :: xx_phys, xx_phys_l, xx_phys_r
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr
    REAL (pr) :: R1, R2, length

    IF( ALLOCATED(h_phys) )       DEALLOCATE( h_phys )
    ALLOCATE( h_phys(1:nlocal,1:dim) )

    CALL get_all_local_h (h_arr)

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

    IF (h_phys_opt .EQ. 0) THEN
      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) / SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) ) 
      END DO
    ELSE IF (h_phys_opt .EQ. 1) THEN

      ! Set up to normalize against 
      R1 = MINVAL( x(:,2) )
      R2 = MAXVAL( x(:,2) )
      CALL parallel_global_sum(REALMINVAL=R1)
      CALL parallel_global_sum(REALMAXVAL=R2)
      length = R2 - R1

      i_p(0) = 1
      DO i=1,dim
         i_p(i) = i_p(i-1)*(1+nxyz(i))
      END DO
      DO j = 1, j_lev
         DO wlt_type = MIN(j-1,1),2**dim-1
            DO face_type = 0, 3**dim - 1
               DO j_df = j, j_lev
                  DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                     ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                     ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
                     i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                     DO idim = 1, dim

                        ixyz_l = ixyz
                        ixyz_r = ixyz
                        ixyz_l(idim) = MAX(ixyz(idim)-2**(j_lev-j_df),0)
                        ixyz_r(idim) = MIN(ixyz(idim)+2**(j_lev-j_df),nxyz(idim))
                        DO iidim = 1, dim
                          xx_phys(iidim)   = xx(ixyz(iidim),iidim)
                          xx_phys_l(iidim) = xx(ixyz_l(iidim),iidim)
                          xx_phys_r(iidim) = xx(ixyz_r(iidim),iidim)
                        END DO
                        xx_phys(2) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( xx(ixyz(2),2) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr )
                        xx_phys(2) = xx_phys(2) * length + R1 
                        xx_phys_l(2) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( xx(ixyz_l(2),2) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr )
                        xx_phys_l(2) = xx_phys_l(2) * length + R1 
                        xx_phys_r(2) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( xx(ixyz_r(2),2) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr )
                        xx_phys_r(2) = xx_phys_r(2) * length + R1 
                        h_phys(i, idim) = MAX(SQRT(SUM((xx_phys(:)-xx_phys_l(:))**2)),SQRT(SUM((xx_phys(:)-xx_phys_r(:))**2)))
                        
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
    END IF !h_phys_opt

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir

    !x_phys(:,:) = user_mapping(x, nlocal, t )
    !h_phys = 0.0_pr
    !CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
    !  DO idim = 1, dim
    !    IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
    !      du(1:dim,:,idim) = 0.0_pr
    !      du(idim,:,1:dim) = 0.0_pr
    !      du(idim,:,idim)  = 1.0_pr
    !    END IF
    !  END DO
    !
    ! DO j = 1, j_lev
    !    DO wlt_type = MIN(j-1,1),2**dim-1
    !       DO face_type = 0, 3**dim - 1
    !          DO j_df = j, j_lev
    !             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
    !                i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
    !                DO ii = 1,dim
    !                  !h_phys(i,:) = h_phys(i,:) + du(:,i,ii)*h(j_df,ii)
    !                  h_phys(i,:) = h_phys(i,:) + du(:,i,ii)*h_arr(ii,i)
    !                END DO
    !                h_phys(i,:) = ABS(h_phys(i,:))
    !             END DO
    !          END DO
    !       END DO
    !    END DO
    ! END DO

  END SUBROUTINE get_local_h_phys

  !calculate surface fields of cf and y_plus
  SUBROUTINE u_tau_y_plus_sfield(nlocal, cf, y_plus)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nlocal
    INTEGER :: face_type, wlt_type, j, k, j_df, i, ii
    INTEGER, DIMENSION(dim,dim) :: ij2k
    INTEGER :: i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    REAL (pr), DIMENSION(nlocal,dim) :: v
    REAL (pr), DIMENSION(nlocal) :: cf, y_plus

    REAL (pr) :: y_plus_mx, y_plus_sum, delta_min, tmp1, tmp2

    REAL (pr), DIMENSION(nlocal,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nlocal)               :: smod

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    LOGICAL, SAVE :: forcewrite_flag = .TRUE.

    DO i = 1,dim
       v(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO
    CALL Sij( v, nlocal, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    ! mapping from (i,j) to 1:nS                                                       
    k = dim                                                                             
    DO i = 1, dim                                                                      
       ij2k(i,i) = i 
       DO j = i+1, dim                                                                  
          k = k+1
          ij2k(i,j) = k 
          ij2k(j,i) = k                                                                
       END DO
    END DO  

    normal_dir = 0.0_pr
    tang_dir = 0.0_pr
    y_plus_mx=0.0_pr
    delta_min=2.0_pr
       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             !IF( face(2) == -1  ) THEN                                    !bottom wall
             !   DO wlt_type = MIN(j-1,1),2**dim-1
             !      DO j_df = j, j_lev
             !         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
             !            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

             !            tmp1 = u(i_bnd, n_den) * Re
             !            IF ( dim .EQ. 3 ) THEN
             !               u_tau(i_bnd) = SQRT( S_ij(i_bnd, 4) / tmp1 )
             !               y_plus(i_bnd) = tmp1 * u_tau(i_bnd) * h_phys(i_bnd, 2)
             !            ELSEIF ( dim .EQ. 2) THEN
             !               u_tau(i_bnd) = SQRT( S_ij(i_bnd, 3) / tmp1 )
             !               y_plus(i_bnd) = tmp1 * u_tau(i_bnd) * h_phys(i_bnd, 2)
             !            END IF
             !            IF ( delta_min .GT. h_phys(i_bnd, 2)) delta_min = h_phys(i_bnd, 2)

             !         END DO
             !      END DO
             !   END DO
             !ELSE IF( face(2) == 1  ) THEN                                 !top wall
             !   DO wlt_type = MIN(j-1,1),2**dim-1
             !      DO j_df = j, j_lev
             !         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
             !            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

             !            tmp1 = u(i_bnd, n_den) * Re
             !            IF ( dim .EQ. 3 ) THEN
             !               u_tau(i_bnd) = SQRT( - S_ij(i_bnd, 4) / tmp1 )
             !               y_plus(i_bnd) = tmp1 * u_tau(i_bnd) * h_phys(i_bnd, 2)
             !            ELSEIF ( dim .EQ. 2) THEN
             !               u_tau(i_bnd) = SQRT( - S_ij(i_bnd, 3) / tmp1 )
             !               y_plus(i_bnd) = tmp1 * u_tau(i_bnd) * h_phys(i_bnd, 2)
             !            END IF
             !            IF ( delta_min .GT. h_phys(i_bnd, 2)) delta_min = h_phys(i_bnd, 2)

             !         END DO
             !      END DO
             !   END DO
             !END IF
             IF( face(2) == -1  ) THEN                                    !bottom wall
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                         normal_dir(1:2) =  (/0.0_pr, 1.0_pr/)
                         tang_dir(1:2)   =  (/1.0_pr, 0.0_pr/)

                         tmp1 = u(i_bnd, n_den) * Re
                         tmp2 = 0.0_pr
                         DO ii=1,dim
                             tmp2 = tmp2 + SUM (S_ij(i_bnd,ij2k(ii,1:dim))*normal_dir(1:dim), DIM=1 ) * tang_dir(ii)
                         END DO

                         cf(i_bnd) = 2.0_pr*tmp2/Re
                         y_plus(i_bnd) = tmp1 * SQRT( ABS(tmp2 / tmp1) ) * h_phys(i_bnd, 2)
                         IF ( delta_min .GT. h_phys(i_bnd, 2)) delta_min = h_phys(i_bnd, 2)
                         IF ( y_plus_mx .LT. y_plus(i_bnd)) y_plus_mx = y_plus(i_bnd)

                      END DO
                   END DO
                END DO
             ELSE IF( face(2) == 1  ) THEN                                 !top wall
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                         normal_dir(1:2) =  (/0.0_pr, -1.0_pr/)
                         tang_dir(1:2)   =  (/1.0_pr, 0.0_pr/)

                         tmp1 = u(i_bnd, n_den) * Re
                         tmp2 = 0.0_pr
                         DO ii=1,dim
                             tmp2 = tmp2 + SUM (S_ij(i_bnd,ij2k(ii,1:dim))*normal_dir(1:dim), DIM=1 ) * tang_dir(ii)
                         END DO

                         cf(i_bnd) = 2.0_pr*tmp2/Re
                         y_plus(i_bnd) = tmp1 * SQRT( ABS(tmp2 / tmp1) ) * h_phys(i_bnd, 2)
                         IF ( delta_min .GT. h_phys(i_bnd, 2)) delta_min = h_phys(i_bnd, 2)
                         IF ( y_plus_mx .LT. y_plus(i_bnd)) y_plus_mx = y_plus(i_bnd)

                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO

    y_plus_sum = SUM( y_plus(:) )
    CALL parallel_global_sum( REAL = y_plus_sum )
    IF(par_rank .EQ. 0) PRINT *, 'y_plus_sum from y_plus field: ', y_plus_sum
  
    !y_plus_mx = MAXVAL ( y_plus(:) )
    CALL parallel_global_sum( REALMAXVAL = y_plus_mx )
    !IF(par_rank .EQ. 0) PRINT *, 'y_plus_mx from y_plus field: ', y_plus_mx
    IF(par_rank .EQ. 0) PRINT *, 'y_plus_mx from y_plus wall surface field(s): ', y_plus_mx

    CALL parallel_global_sum( REALMINVAL = delta_min )
    IF(par_rank .EQ. 0) PRINT *, 'delta_min by first grid spacing from the boundary, i.e. h_phys(i_bnd, 2): ', delta_min

    !IF (y_plus_mx .GT. 5.0_pr .AND. forcewrite_flag) THEN
    !  OPEN (unit = 631, file = TRIM(file_gen)//'forcewrite', status = 'unknown')
    !  forcewrite_flag = .FALSE.
    !END IF

  END SUBROUTINE u_tau_y_plus_sfield

  ! calculate maximum delta of local grid points
  SUBROUTINE determine_h_phys_max (nlocal, h_phys_max)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr)            :: h_phys_max_max, h_phys_max_min
    
    REAL (pr), DIMENSION(1:nlocal)       :: h_phys_max

    h_phys_max(:) = MAXVAL(h_phys(:,1:dim), DIM=2)

    !h_phys_max_max = MAXVAL( h_phys_max(:) )
    !h_phys_max_min = MINVAL( h_phys_max(:) )
    !CALL parallel_global_sum( REALMAXVAL=h_phys_max_max )
    !CALL parallel_global_sum( REALMINVAL=h_phys_max_min )       
    !IF (par_rank .EQ. 0) PRINT *, 'max(hmax) =', h_phys_max_max, 'min(hmax) =', h_phys_max_min
    
  END SUBROUTINE determine_h_phys_max

  ! calculate minimum delta of global grid points
  SUBROUTINE determine_deltamin (nlocal, deltamin)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr)            :: deltamin
    REAL (pr), DIMENSION(nlocal) :: deltamin_local
    
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    !CALL get_all_local_h (h_arr)
    deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)

    !IF( COUNT(u_g_mdl_gridfilt_mask==1.0_pr) == nwlt ) THEN
       !IF(ANY(transform_dir(:) .EQ. 1)) THEN
       !  deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)
       !ELSE
       !  deltamin_local(:) = MINVAL(h_arr(1:dim,:), DIM=1)
       !END IF
    !ELSE
    !   CALL deltamin_from_mask(deltamin_local,u_g_mdl_gridfilt_mask,nlocal)
    !END IF

    !IF( ANY(transform_dir(1:dim)>0) ) THEN
    !   deltamin_local = calc_jacobian_determinant( curvilinear_jacobian, dim, nwlt)**(-1.0_pr/REAL(dim,pr))*deltamin_local
    !END IF
    
    deltamin = MINVAL( deltamin_local(:) )
    CALL parallel_global_sum( REALMINVAL=deltamin )
    
  END SUBROUTINE determine_deltamin

!  SUBROUTINE deltamin_from_mask(deltamin_local,mask_local,nlocal)
!    !--Calculates weights for volume integration based on the Trapezoid
!    !--integration rule (second-order accurate).
!    USE precision
!    USE sizes
!    USE wlt_vars
!    USE util_vars
!    USE pde
!    USE db_tree 
!    IMPLICIT NONE
!
!    INTEGER, INTENT(IN) :: nlocal 
!    REAL (pr), DIMENSION(nlocal), INTENT(IN)::    mask_local
!    REAL (pr), DIMENSION(nlocal), INTENT(INOUT):: deltamin_local
!    INTEGER :: i, j, k, m, idim, id, id1
!    REAL (pr), DIMENSION(j_lev) :: deltamin_lev
!    INTEGER, DIMENSION(dim) :: ixyz, ixyz1
!    REAL (pr), DIMENSION(dim) :: lxyz
!    INTEGER :: i1(1),     j_df, wlt_type, face_type, dir_type, step, step_cube    
!    INTEGER*8 :: ii                                                               
!    INTEGER*8, DIMENSION(0:dim) :: i_p                                            
!    INTEGER,   DIMENSION(0:dim) :: i_p_cube                                                                       !AR 2/21/2011! added by AR
!    !!                                              !!!!!!!!!!!!!!!!!!!!!! N O T E !!!!!!!!!!!!!!!!!!!!!!!!!      !AR 2/21/2011! added by AR
!    !!                                              !!! AR IS NOT SURE WHETHER                           !!!      !AR 2/21/2011! added by AR
!    !!                                              !!!   i_p_cube(0:dim)   must be INTEGER*8            !!!      !AR 2/21/2011! added by AR
!    !!                                              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      !AR 2/21/2011! added by AR
!    INTEGER, DIMENSION(dim) :: i_l, i_h
!    INTEGER, DIMENSION(dim,1) :: ZERO
!#ifdef TREE_NODE_POINTER_STYLE_C
!    INTEGER(pointer_pr) :: c_pointer      ! pointer to node of tree structure (integer in C/C++)
!#elif defined TREE_NODE_POINTER_STYLE_F
!    TYPE(node), POINTER :: c_pointer      ! (Fortran's native pointer)
!#endif
!
!    ZERO = 0
!    ixyz = 1 ! set up the last dimensions if 2-D case
!    ixyz1 = 1 ! set up the last dimensions if 2-D case
!    DO j = 1, j_lev
!       deltamin_lev(j)   =  MINVAL(h(j,1:dim)) !seting deltamin for each level of resolution
!    END DO
!
!    deltamin_local =  MINVAL(h(j_mn,1:dim)) !seting deltamin to the coarsest level
!
!    i_p_cube(0) = 1
!    i_p(0) = 1
!    DO i=1,dim
!       i_p(i) = i_p(i-1)*(1+nxyz(i))
!    END DO
!    DO j = 1, j_lev
!       DO wlt_type = MIN(j-1,1),2**dim-1
!          DO face_type = 0, 3**dim - 1
!             DO j_df = j, j_lev
!                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
!                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!                   CALL DB_get_id_by_pointer( c_pointer, id )
!                   IF(mask_local(i) == 1.0_pr) THEN               ! ALL grid points on the mask
!                      id1=IBSET(id,pos_msk)
!                   ELSE
!                      id1=IBCLR(id,pos_msk)
!                   END IF
!                   CALL DB_set_id_by_pointer (c_pointer,id1)
!                END DO
!             END DO
!          END DO
!       END DO
!    END DO
! 
!    !----------------- Calculate local deltamin by level ----------------------
!    step_cube = 1
!    DO j = j_mn+1,j_lev
!       step = 2**(j_lev-j)
!       DO wlt_type = MIN(j-1,1),2**dim-1
!          DO face_type = 0, 3**dim - 1
!             DO j_df = j, j_lev
!                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
!                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!                   ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
!                   CALL DB_get_id_by_pointer( c_pointer, id )
!                   IF(BTEST(id,pos_msk)) THEN
!                      i_l(:) = MAX(ixyz(:)-step,ZERO(:,1))
!                      i_h(:) = MIN(i_l(:)+2*step,nxyz(:)) 
!                      i_l(:) = MAX(i_h(:)-2*step,ZERO(:,1))
!                      i_l(:) = (1-prd(:))*i_l(:) + prd(:)*( ixyz - step )
!                      i_h(:) = (1-prd(:))*i_h(:) + prd(:)*( ixyz + step )
!                      !getting i based on location
!                      i_p_cube(1:dim) = (i_h-i_l)/step_cube + 1
!                      DO idim =1, dim
!                         i_p_cube(idim) = i_p_cube(idim-1)*i_p_cube(idim)
!                      END DO
!                      DO m = 1,i_p_cube(dim)
!                         ixyz1 = i_l + INT(MOD(m-1,i_p_cube(1:dim))/i_p_cube(0:dim-1))*step_cube
!                         ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(:)+9*nxyz(1:dim),nxyz(1:dim))
!                         CALL DB_test_node ( ixyz1, j_lev, c_pointer )
!                         IF (is_ok(c_pointer)) THEN
!#ifdef TREE_NODE_POINTER_STYLE_C
!                               CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
!#elif defined TREE_NODE_POINTER_STYLE_F
!                               i = c_pointer%ival( nvarI_nwlt )                                     ! indx for inverse mapping
!#endif
!                               IF(i > 0) deltamin_local(i) = deltamin_lev(j)
!                         END IF
!                      END DO
!                   END IF
!                END DO
!             END DO
!          END DO
!       END DO
!    END DO
!
!
!#ifdef INTEGER8_DEBUG_AR
!    WRITE (*,'(A, A, 4I12)')       'delta_from_mask  ', ' i_p     =', i_p
!    WRITE (*,'(A, A, 4I12, A)')    'delta_from_mask  ', ' i_p_cube=', i_p_cube, '    CHECK !!!!!!!!!!!!!!!!!!'
!#endif
!
!  END SUBROUTINE deltamin_from_mask

END MODULE user_case

!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!

