MODULE equations_compressible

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
  USE parallel
  USE error_handling
  USE print_array
  USE equations_compressible_vars
  USE equations_compressible_thrm_func
  USE equations_compressible_st
  USE equations_compressible_utils
  !
  ! ! Variable indices
  ! INTEGER,              PROTECTED :: &
  !   n_den   = 0, &  ! Density
  !   n_eng   = 0, &  ! Energy
  !   n_eon   = 0, &  ! Specific Energy
  !   n_prs   = 0, &  ! Pressure
  !   n_dpdx  = 0, &  ! dp/dx
  !   n_buoy  = 0, &  ! Buoyancy
  !   n_temp  = 0, &  ! Temperature
  !   n_mvort = 0, &  ! Magnitude of vorticity
  !   n_mvel  = 0, &  ! Magnitude of velocity
  !   n_mods  = 0, &  ! Modulus of strain rate
  !   n_qcrit = 0, &  ! Q-criterion (vortex visualizatin)
  !   n_divu  = 0     ! Divergence of velocity
  ! INTEGER, ALLOCATABLE, PROTECTED :: &
  !   n_mom(:),  &     ! Momentum vector
  !   n_spc(:),  &     ! Species mass fraction array
  !   n_son(:),  &     ! Species fraction array ( rho * phi / rho )
  !   n_vel(:),  &     ! Velocity
  !   n_cvort(:),&     ! Components of vorticity
  !   n_gdy(:)         ! Gradient of species fraction
  ! INTEGER :: Nspec! Nspec - number of species,
  ! COMMON /Nspec_dim/Nspec
  !
  ! INTEGER,             PROTECTED :: &
  !   Nspecm = 0,  &       ! Nspecm - number of species arrays (Nspec - 1),
  !   Ngas   = 0,  &       ! Ngas - number of gas components,
  !   Nliq   = 0           ! Nliq=Nspec-Ngas - number of liquid components
  !
  ! INTEGER,              PROTECTED :: &
  !   n_den_avg   = 0, &  ! Density
  !   n_eng_avg   = 0     ! Energy
  ! INTEGER, ALLOCATABLE, PROTECTED :: &
  !   n_mom_avg(:), &     ! Momentum vector
  !   n_spc_avg(:)        ! Species mass fraction array
  !
  ! ! Public variables
  !
  ! ! Properties
  ! REAL (pr), ALLOCATABLE, DIMENSION (:),   PROTECTED :: mu_in, kk_in, cp_in, cv_in, R_in, MW_in, gamm, C_sound_in
  ! REAL (pr), ALLOCATABLE, DIMENSION (:),   PROTECTED :: bD_in, gr_in, rho_in, p0_in, alpha_v_in, T_in
  ! REAL (pr), ALLOCATABLE, DIMENSION (:),   PROTECTED :: Re_in, Ec_cp_in, Ec_cv_in, Ec_R_in, Sc_in, Pr_in, Ma_in, Fr_in
  ! REAL (pr), ALLOCATABLE, DIMENSION (:,:), PROTECTED :: Ca_in
  ! REAL (pr), ALLOCATABLE, DIMENSION (:),   PROTECTED :: Z_rho, Z_P, Z_T, dens_ratio
  ! REAL (pr), ALLOCATABLE, DIMENSION (:),   PROTECTED :: S_l1!, S_l2, S_g1, S_g2! Factors in the sound formula
  ! REAL (pr), ALLOCATABLE, DIMENSION (:)            :: pressure_prev, pressure_p, sound_prev, Temp_prev, Temp_p, R_gas_prev, R_gas_p, Cv_mix_prev, Cv_mix_p, rho_mix
  ! REAL (pr), ALLOCATABLE, DIMENSION (:,:)          :: rho_prev, rho_p, YAll_prev, YAll_p
  ! REAL (pr), ALLOCATABLE, DIMENSION (:,:)          :: sigma
  ! INTEGER,   ALLOCATABLE, DIMENSION (:),   PROTECTED :: spc_name, spc_phase
  ! REAL (pr)  :: Re, Fr, Ma, Eu, Ec_cp, Ec_cv, Ec_R
  ! REAL (pr)  :: p0, T0, grav_coeff
  ! REAL (pr)  :: tol_EOS
  ! INTEGER    :: max_iter_EOS                    ! max iteration for solving pressure equation
  ! INTEGER    :: dominant_spc = 1, dominant_ind=1              ! which species is dominant. default first species and first liquid if both exists
  ! LOGICAL, PROTECTED   :: NS !=.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  ! LOGICAL, PROTECTED   :: NSdiag !=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  ! LOGICAL, PROTECTED   :: GRAV !=.TRUE. ! if GRAV=.TRUE. - include gravit
  ! LOGICAL, PROTECTED   :: SURF_TENSION =.FALSE. ! if SURF_TENSION=.TRUE. - include Surface tension
  !
  ! CHARACTER(LEN=20),ALLOCATABLE,DIMENSION (:), PROTECTED:: spc_full_name
  ! INTEGER              :: case_component
  ! ! Private variables
  ! REAL (pr), PRIVATE :: MAreport, CFLreport, CFLnonl, CFLconv, CFLacou, CFLvisc, CFLthrm, CFLspec, CFLvort, CFLmods, maxsos, minsos  ! ERIC: why are these global in the module?
  ! !REAL (pr), PRIVATE :: peakchange
  ! !REAL (pr), PRIVATE :: Pint, gammR, Y_Xhalf
  ! !REAL (pr), ALLOCATABLE, DIMENSION (:), PRIVATE :: YR
  ! INTEGER, PRIVATE :: methpd
  ! !LOGICAL, PRIVATE :: evolBC  ! ERIC: is this appropriate to include anymore?
  ! INTEGER, PRIVATE :: dervFlux
  ! LOGICAL, PRIVATE :: ComboIMEXRK
  ! LOGICAL, PRIVATE :: boundY, splitFBpress, stepsplit
  ! REAL (pr), PRIVATE :: visccfl, imexcfl
  ! LOGICAL, PRIVATE :: convcfl, bonusCFL
  !
  ! INTEGER, PRIVATE :: kinevisc
  !
  ! INTEGER, PRIVATE :: viscmodel = 0 ! possibly combine with kinevisc
  ! INTEGER, PARAMETER, PRIVATE :: &
  !   viscmodel_const = 0, & ! Constant viscosity
  !   viscmodel_sutherland = 1    ! Sutherland's law
  !
  ! REAL (pr), PRIVATE :: sutherland_const  ! Sutherland temperature
  !
  ! !LOGICAL, PRIVATE :: adaptAt
  !
  ! ! Variables control
  ! INTEGER, PRIVATE :: adaptMagVort = 0, adaptComVort = 0, adaptMagVel = 0, adaptNormS = 0, adaptGradY = 0, adaptbuoy = 0
  ! INTEGER, PRIVATE :: adaptden = 0, adaptmom = 0, adapteng = 0, adaptspc = 0, adaptprs = 0, adapttmp = 0
  ! INTEGER, PRIVATE :: adaptDivU = 0
  ! LOGICAL, PRIVATE :: adaptvelonly = .FALSE., adaptspconly = .FALSE., adaptengonly = .FALSE., adaptdpdxonly = .FALSE.
  ! REAL (pr), PRIVATE :: magVortScale=1.0_pr, comVortScale=1.0_pr, magVelScale=1.0_pr, normSScale=1.0_pr, gradYScale=1.0_pr, buoyScale=1.0_pr
  ! REAL (pr), PRIVATE :: denScale=1.0_pr, momScale=1.0_pr, engScale=1.0_pr, specScale=1.0_pr, specYScale=1.0_pr, prsScale=1.0_pr, dpdxScale=1.0_pr, tempScale=1.0_pr
  ! REAL (pr), PRIVATE :: divUScale=1.0_pr
  ! LOGICAL, PRIVATE :: saveMagVort = .FALSE., saveComVort = .FALSE., saveMagVel = .FALSE., saveNormS = .FALSE., saveGradY = .FALSE., savebuoys = .FALSE., savetmp = .FALSE.  !!!!
  ! LOGICAL, PRIVATE :: saveQCrit = .FALSE., saveDivU = .FALSE.
  ! LOGICAL, PRIVATE :: saveReyAvgInt = .FALSE.   ! Save Reynolds averaged integrated variables
  ! INTEGER, PRIVATE :: vel_vect_scale = 0        ! Scale for the velocity vector, defaults to the main scale selection
  !
  ! REAL (pr), PRIVATE :: avg_timestart = 0.0_pr
  ! LOGICAL, PRIVATE   :: restart_ReyAvg = .FALSE., fluct_scales_vel = .FALSE.
  ! LOGICAL,   PUBLIC :: inject_source_term =.FALSE.
  ! LOGICAL,   PUBLIC :: debug_eq_compr =.FALSE.
  !


! INTERFACE
!      ! Helper function to calculate the pressure from integrated variables
!      MODULE SUBROUTINE calc_pressure (pressure, ulocal, CALC_YALL)
!        USE precision
!        REAL (pr), DIMENSION (nwlt)                  :: pressure
!        REAL (pr), DIMENSION (nwlt, ne), INTENT (IN) :: ulocal
!        LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL
!     END SUBROUTINE
!
!     MODULE SUBROUTINE calc_pressure_drhs (prs_p, ulocal_prev, ulocal_p, CALC_YALL_PREV, CALC_YALL_P, CALC_DIAG)
!       USE precision
!       REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)           :: ulocal_prev, ulocal_p
!       LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL_PREV, CALC_YALL_P, CALC_DIAG
!       REAL (pr), DIMENSION (nwlt)                            :: prs_p
!     END SUBROUTINE
!
!     MODULE FUNCTION calc_sound (ulocal, nlocal, ne_local) RESULT(sound)
!       USE precision
!       INTEGER,                               INTENT(IN) :: nlocal, ne_local
!       REAL (pr), DIMENSION (nlocal,ne_local),INTENT(IN) :: ulocal
!       REAL (pr), DIMENSION (nlocal)       :: sound
!     END FUNCTION
!     MODULE SUBROUTINE calc_temperature(Temp, ulocal_prev, CALC_CV_PREV, CALC_YALL_PREV, is_D, ULOCAL_P, CALC_CV_P, CALC_YALL_P)
!       USE precision
!       USE sizes
!       USE pde
!       USE variable_mapping
!       REAL (pr), DIMENSION (nwlt),     INTENT (INOUT) :: Temp
!       REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)    :: ulocal_prev
!       LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_CV_PREV, CALC_YALL_PREV ! allow calculate cv and YAll
!       LOGICAL,                         INTENT (IN), OPTIONAL :: is_D, CALC_CV_P, CALC_YALL_P
!       REAL (pr), DIMENSION (nwlt, ne), INTENT (IN), OPTIONAL :: ULOCAL_P
!     END SUBROUTINE
!
!     MODULE SUBROUTINE input_source_terms()
!     END SUBROUTINE input_source_terms
!
!     MODULE SUBROUTINE generation_ic_rhs(user_rhs, ulocal, fi_inj)
!       USE precision
!       REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_rhs
!       REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: ulocal
!       REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: fi_inj
!     END SUBROUTINE generation_ic_rhs
!
!     ! MODULE SUBROUTINE generation_ic_Drhs(user_Drhs, u_prev, u_p, fi_inj)
!     !   REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_Drhs
!     !   REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev, u_p
!     !   REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: fi_inj
!     ! END SUBROUTINE generation_ic_Drhs
!     !
!     ! MODULE SUBROUTINE generation_ic_Drhs_diag(user_Drhs_diag, u_prev, fi_inj, meth)
!     !   INTEGER,                           INTENT (IN)    :: meth
!     !   REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_Drhs_diag
!     !   REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev
!     !   REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: fi_inj
!     ! END SUBROUTINE generation_ic_Drhs_diag
!
!     MODULE FUNCTION volume_fraction_amplitude() RESULT(a)
!       REAL (pr) :: a
!     END FUNCTION
!
! END INTERFACE
  ! Function lists - All functions must be explicitly listed either public or
  ! public for clarity
  PUBLIC :: &
    compressible_setup_pde, &   ! Set up the variable counts
    compressible_finalize_setup_pde, &     ! Set up the pde variable mappings (adapt, interpolate, save, etc.)
    compressible_pre_process, &
    compressible_post_process, &
    compressible_cal_cfl,  &
    compressible_read_input, &
    compressible_scales, &
    compressible_rhs, &
    compressible_drhs, &
    compressible_drhs_diag, &
    compressible_additional_vars, &
    calc_dynamic_viscosity, &
    set_body_force, &
    set_thermo_props, &
    set_dynamic_viscosity, &
    set_conductivity, &
    set_diffusivity, &
    fraction_avg1, &
    fraction_avg2, &
    fraction_avg3, &
    renormalize_Array


  ! Private
  PRIVATE :: &
    !dpdx, &
    !dpdx_diag, &
    bndfunc, &
    flxfunc, &
    buffkine, &
    internal_rhs, &
    internal_drhs, &
    internal_drhs_diag, &
    bonusvars_vel, &
    bonusvars_spc, &
    calc_nondim_sutherland_visc

CONTAINS

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  !
  SUBROUTINE compressible_read_input()
    USE error_handling
    IMPLICIT NONE
    INTEGER :: i, j
    LOGICAL :: checkit
    LOGICAL :: fail

    IF (par_rank.EQ.0) THEN
       PRINT *, '*******************Compressible Equation Inputs*******************'
    END IF

    CALL input_logical ('GRAV',GRAV,'stop', 'GRAV: T to include body force terms, F to ingore them')
    CALL input_logical ('SURF_TENSION',SURF_TENSION,'default', 'SURF_TENSION: T to include surface tension term, F to ingore them')
    CALL input_logical ('NS',NS,'stop', 'NS: T to include viscous terms (full Navier-Stokes), F for Euler Eqs')
    CALL input_logical ('NSdiag',NSdiag,'stop', 'NSdiag: T to use viscous terms in user_rhs_diag')

    CALL input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    CALL input_integer ('dominant_spc',dominant_spc,'default', 'dominant_spc: dominant species. Which component relates Re, Sc and etc.')
    CALL input_integer ('methpd',methpd,'stop','  methpd: meth for taking pressure derivative in time')
    CALL input_integer ('dervFlux',dervFlux,'stop', 'dervFlux: 1 to do derivative fluxes, 0 to set fluxes to 0 on boundary only')
    CALL input_integer ('kinevisc',kinevisc,'stop', 'kinevisc: scale mu and kk by density (1=global, 2=use zone, 3=zone with edgevalues), 0=use dynamic visc and thermal conductivity')
    CALL input_integer ('viscmodel',viscmodel,'stop', 'viscmodel: 0 - const, 1-sutherland')
    IF ( viscmodel .LT. viscmodel_const .OR. viscmodel .GT. viscmodel_sutherland ) CALL error('Invalid selection for viscous model')
    IF ( viscmodel .EQ. viscmodel_sutherland )CALL input_real ('sutherland_const',sutherland_const,'stop', 'sutherland_const: Sutherland temperature (nondimensionalized by reference temperature')

    CALL input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')

    CALL Read_species()

! Sorting of Components
    CALL sort_properties()
! Define Re_in, Sc_in, Ec_cp_in and print them
    CALL Define_dimensionless_vars()

    ! CFL control
    CALL input_real ('visccfl',visccfl,'stop', '|visccfl|: cfl to impose on diffusion terms, set <0 to not check in time')
    CALL input_real ('imexcfl',imexcfl,'stop', 'imexcfl  : cfl threshold for going to imex, set <0 to not check in time')
    CALL input_logical ('convcfl',convcfl,'stop', 'convcfl: T to use convective cfl, F to use acoustic cfl')

    !CALL input_logical ('evolBC',evolBC,'stop', 'evolBC: T to use evol BCs, F to use algebraic BCs')
    CALL input_logical ('splitFBpress',splitFBpress,'stop', 'splitFBpress: to split derivs for pressure dp/dx FB/BB light/heavy')
    CALL input_logical ('stepsplit',stepsplit,'stop', 'stepsplit: T to do Heaviside split, F to use X')
    CALL input_logical ('boundY',boundY,'stop', 'boundY: T to bound Y to [0,1] in user_pre/post_process')
    CALL input_logical ('bonusCFL',bonusCFL,'stop', 'bonusCFL: T to do CFL check for modulus strain rate and magnitude of vorticity')
    CALL input_logical ('ComboIMEXRK',ComboIMEXRK,'stop', 'ComboIMEXRK: T to use IMEX when cfl for diffusion terms becomes restrictive, RK otherwise')

    ! Variables control

    CALL input_integer ('adaptden',adaptden,'stop',         '   adapt on density: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('denScale',denScale,'stop',         '   denScale: scale/coefficient for density')
    CALL input_integer ('adaptmom',adaptmom,'stop',         '   adapt on momentum: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('momScale',momScale,'stop',         '   momScale: scale/coefficient for momentum')
    vel_vect_scale = Scale_Meth
    CALL input_integer ('vel_vect_scale',vel_vect_scale,'default',         '   vel_vect_scale: Scale for the velocity vector, defaults to global method (1-Linf,2-L2,3-L2)')
    CALL input_logical ('adaptvelonly',adaptvelonly,'stop', '   adaptvelonly: T to adapt on velocity instead of momentum')
    CALL input_integer ('adapteng',adapteng,'stop',         'adapt on energy: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('engScale',engScale,'stop',         '   engScale: scale/coefficient for energy')
    CALL input_logical ('adaptengonly',adaptengonly,'stop', '   adaptengonly: T to adapt on specific energy instead of total')
    CALL input_integer ('adaptspc',adaptspc,'stop',         'adapt on species: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('specScale',specScale,'stop',       '   specScale: scale/coefficient for species')
    CALL input_logical ('adaptspconly',adaptspconly,'stop', '   adaptspconly: T to adapt on mass fraction (Y) instead of volume fraction (rhoY)')
    CALL input_real    ('specYScale',specYScale,'stop',       '   specYScale: scale/coefficient for mass fraction')
    CALL input_integer ('adaptprs',adaptprs,'stop',         'adapt on pressure: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('prsScale',prsScale,'stop',         '   prsScale: scale/coefficient for pressure')
    CALL input_real    ('dpdxScale',dpdxScale,'stop',         '   dpdxScale: scale/coefficient for gradient of pressure')
    CALL input_logical ('adaptdpdxonly',adaptdpdxonly,'stop', '   adaptdpdxonly: T to adapt on gradient of pressure, instead of pressure')
    CALL input_integer ('adapttmp',adapttmp,'stop',         'adapt on temperature: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('tempScale',tempScale,'stop',       '   tempScale: scale/coefficient for temperature')
    CALL input_logical ('savetmp',savetmp,'stop',           'savetmp: T to save temperature')

    CALL input_integer ('adaptbuoy',adaptbuoy,'stop',       'adaptbuoy: T to adapt on buoy term: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('buoyScale',buoyScale,'stop',       '   buoyScale: scale/coefficient for buoyancy term')
    CALL input_logical ('savebuoys',savebuoys,'stop',       'savebuoys: if T adds and saves dPdx and -(dPdx + rho*g)')
    CALL input_integer ('adaptMagVel',adaptMagVel,'stop',   'adaptMagVel: Adapt on the magnitude of velocity: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('magVelScale',magVelScale,'stop',   '   magVelScale: scale/coefficient for velocity magnitude')
    CALL input_logical ('saveMagVel',saveMagVel,'stop',     'saveMagVel: if T adds and saves magnitude of velocity')
    CALL input_integer ('adaptNormS',adaptNormS,'stop',     'adaptNormS: Adapt on the L2 of Sij: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('normSScale',normSScale,'stop',     '   normSScale: scale/coefficient for |S|')
    CALL input_logical ('saveNormS',saveNormS,'stop',       'saveNormS: if T adds and saves magnitude of strain rate')
    CALL input_integer ('adaptGradY',adaptGradY,'stop',     'adaptGradY: Adapt on |dY/dx_i*dY/dx_i|: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('gradYScale',gradYScale,'stop',     '   gradYScale: scale/coefficient for species grad term')
    CALL input_logical ('saveGradY',saveGradY,'stop',       'saveGradY: if T adds and saves |dY/dx_i*dY/dx_i|')
    IF ( dim .GE. 2 ) THEN ! Vorticity not defined in one dimension
      CALL input_integer ('adaptMagVort',adaptMagVort,'stop','adaptMagVort: Adapt on the magnitude of vorticity: 0 - off, 1 - const scale, 2 - dynamic scale')
      CALL input_real    ('magVortScale',magVortScale,'stop','   magVortScale: scale/coefficient for magnitude of vorticity')
      CALL input_logical ('saveMagVort',saveMagVort,'stop',  'saveMagVort: if T adds and saves magnitude of vorticity')
      CALL input_integer ('adaptComVort',adaptComVort,'stop','adaptComVort: Adapt on the components of vorticity: 0 - off, 1 - const scale, 2 - dynamic scale')
      CALL input_real    ('comVortScale',comVortScale,'stop','   comVortScale: scale/coefficient for components of vorticity')
      CALL input_logical ('saveComVort',saveComVort,'stop',  'saveComVort: if T adds and saves components of vorticity')
    END IF
    CALL input_logical ('saveQCrit',saveQCrit,'stop',       'saveQCrit: if T adds and saves Q-criterion')
    CALL input_integer ('adaptDivU',adaptDivU,'stop',       'adaptDivU: T to adapt on div(u) term: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('divUScale',divUScale,'stop',       '   divUScale: scale/coefficient for divergence of velocity')
    CALL input_logical ('saveDivU',saveDivU,'stop',         'saveDivU: if T adds and saves Divergence of Velocity')

    CALL input_logical ('saveReyAvgInt',saveReyAvgInt,'stop',         'saveReyAvgInt: if T adds and saves Reynolds Averaged Integrated vars')
    IF (saveReyAvgInt) THEN
      !CALL input_real    ('avg_timescale',avg_timescale,'stop',       '   avg_timescale: exponential moving average timescale (Reynolds Avg)')
      CALL input_real    ('avg_timestart',avg_timestart,'stop',       '   avg_timestart: starting time for Reynolds averaging')
      CALL input_logical ('restart_ReyAvg',restart_ReyAvg,'stop',       '   restart_ReyAvg: restart Reynolds averaging')
      CALL input_logical ('fluct_scales_vel', fluct_scales_vel,'stop',       '   fluct_scales: Use fluctuating scales for momenta/velocity adaptation')
    END IF
    CALL input_real    ('tol_EOS',tol_EOS,'stop','   tol_EOS: tolerence of Newton algorithm for defining pressure (from EOS)')
    CALL input_integer ('max_iter_EOS',max_iter_EOS,'stop','   max_iter_EOS: max_iter_EOS of Newton algorithm for defining pressure (from EOS)')
    CALL input_logical ('debug_eq_compr',debug_eq_compr,'default', '   debug_eq_compr: debug equations compressible module')
    ! Sanity checks
    fail = .FALSE.
    IF ( adaptden .LT. 0 .OR. adaptden .GT. 2 )     fail = .TRUE.
    IF ( adaptmom .LT. 0 .OR. adaptmom .GT. 2 )     fail = .TRUE.
    IF ( adapteng .LT. 0 .OR. adapteng .GT. 2 )     fail = .TRUE.
    IF ( adaptspc .LT. 0 .OR. adaptspc .GT. 2 )     fail = .TRUE.
    IF ( adaptprs .LT. 0 .OR. adaptprs .GT. 2 )     fail = .TRUE.
    IF ( adapttmp .LT. 0 .OR. adapttmp .GT. 2 )     fail = .TRUE.
    IF ( adaptMagVort .LT. 0 .OR. adapttmp .GT. 2 ) fail = .TRUE.
    IF ( adaptComVort .LT. 0 .OR. adapttmp .GT. 2 ) fail = .TRUE.
    IF ( adaptMagVel  .LT. 0 .OR. adapttmp .GT. 2 ) fail = .TRUE.
    IF ( adaptNormS   .LT. 0 .OR. adapttmp .GT. 2 ) fail = .TRUE.
    IF ( adaptGradY   .LT. 0 .OR. adapttmp .GT. 2 ) fail = .TRUE.
    IF ( adaptbuoy    .LT. 0 .OR. adapttmp .GT. 2 ) fail = .TRUE.
    IF ( adaptdpdxonly   .AND.    adaptprs .EQ. 0 ) fail = .TRUE.
    IF ( adaptspconly    .AND.    adaptspc .EQ. 0 ) fail = .TRUE.
    IF ( adaptvelonly    .AND.    adaptmom .EQ. 0 ) fail = .TRUE.
    IF ( adaptengonly    .AND.    adapteng .EQ. 0 ) fail = .TRUE.
    IF ( fail ) THEN
       IF (par_rank .EQ. 0) PRINT *, "ERROR: bad value for one of the adapt flags.  Pleach check that all are between 0 and 2.  Exiting..."
       CALL parallel_finalize()
       STOP
    END IF

    IF (bonusCFL) saveMagVort = .TRUE.
    IF (bonusCFL) saveNormS   = .TRUE.

    ! Set defaults for a single species flow
    IF (Nspec<2) THEN
       adaptspc     = 0         !.FALSE.
       adaptspconly =.FALSE.
       adaptGradY   = 0       !.FALSE.
       saveGradY    =.FALSE.
    END IF
    Nspecm = Nspec - 1

    !IF (NOT(evolBC)) dervFlux = 0

    pi=4.0_pr*ATAN(1.0_pr)

    IF (IC_restart_mode .EQ. 1) eps_init = eps_run

    CFLnonl = 0.1_pr

    IF (par_rank.EQ.0) THEN
       PRINT *, '********************************************************'
    END IF
! Read property file

  END SUBROUTINE compressible_read_input



   !  Setup the compressible pde equations, registering all of the variables
   SUBROUTINE  compressible_setup_pde ()
      USE variable_mapping
      IMPLICIT NONE
      INTEGER :: i, l   !4extra
      CHARACTER(LEN=8) :: specnum  !4extra
      CHARACTER (LEN=u_variable_name_len) :: specname
      LOGICAL :: tmp_adapt, tmp_save
      LOGICAL, DIMENSION(2), PARAMETER :: &
      ff = (/.FALSE.,.FALSE./), ft = (/.FALSE.,.TRUE./), tf = (/.TRUE.,.FALSE./), tt = (/.TRUE.,.TRUE./)
      IF (par_rank.EQ.0) THEN
        PRINT * ,''
         PRINT *, '******************* Setting up PDE ******************'
         PRINT * ,'            USING COMPRESSIBLE EQUATIONS             '
         PRINT *, '*****************************************************'
      END IF

      ! Integrated compressible flow variables

      ! Density
      CALL register_var( 'Density_rho  ',  integrated=.TRUE.,  adapt=(/adaptden.GT.0,adaptden.GT.0/),   interpolate=tt, &
          exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "Density_rho:",' adapt=',adaptden.GT.0,' interpolate=', .TRUE.,' saved=', .TRUE.
      ! Velocity
      tmp_adapt = (adaptmom .GT. 0) .AND. .NOT. adaptvelonly
      CALL register_var( 'X_Momentum  ',  integrated=.TRUE.,  adapt=(/tmp_adapt, tmp_adapt/),   interpolate=tt, &
          exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum  ',  integrated=.TRUE.,  adapt=(/tmp_adapt, tmp_adapt/),   interpolate=tt, &
          exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum  ',  integrated=.TRUE.,  adapt=(/tmp_adapt, tmp_adapt/),   interpolate=tt, &
          exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "Momentum:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.
      ! Energy
      tmp_adapt = (adapteng.GT. 0) .AND. .NOT. adaptengonly
      CALL register_var( 'E_Total  ',  integrated=.TRUE.,  adapt=(/tmp_adapt,tmp_adapt/),    interpolate=tt, &
          exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "E_Total:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.
      ! Species
      IF (Nspec>1) THEN
        tmp_adapt = (adaptspc.GT.0) .AND. .NOT. adaptspconly
        DO l=1,Nspecm
            WRITE (specnum,'(I8)') l
            WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
            CALL register_var( specname,  integrated=.TRUE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=tt, &
                exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
        END DO
        IF (par_rank.EQ.0) PRINT *, "Species_Scalar_:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.
      END IF
      ! Reynolds Averaged integrated variables
      IF (saveReyAvgInt ) THEN
        ! Density
        CALL register_var( 'Density_rho_AVG  ',  integrated=.FALSE.,  adapt=ff,   interpolate=tt, &
              exact=ff,   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

        ! Velocity
        CALL register_var( 'X_Momentum_AVG  ',  integrated=.FALSE.,  adapt=ff,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum_AVG  ',  integrated=.FALSE.,  adapt=ff,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum_AVG  ',  integrated=.FALSE.,  adapt=ff,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

        ! Energy
        CALL register_var( 'E_Total_AVG  ',  integrated=.FALSE.,  adapt=ff,    interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

        ! Species
        IF (Nspec>1) THEN
          DO l=1,Nspecm
              WRITE (specnum,'(I8)') l
              WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_AVG  '
              CALL register_var( specname,  integrated=.FALSE.,  adapt=ff,   interpolate=tt, &
                  exact=ff,   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
          END DO
        END IF
      END IF


      ! Pressure
      tmp_adapt = (adaptprs .GT. 0) .AND. .NOT. adaptdpdxonly
      CALL register_var( 'Pressure  ', integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=tt, &
          exact=ff,   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "Pressure:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.

      ! Additional Variables
      ! Gradient of Pressure
      IF ( adaptprs .GT. 0 .AND. adaptdpdxonly ) THEN
        CALL register_var( 'Grad_Pressure  ', integrated=.FALSE.,  adapt=tt,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.FALSE.)
        IF (par_rank.EQ.0) PRINT *, "Gradient of Pressure:",' adapt=',.TRUE.,' interpolate=', .TRUE.,' saved=', .TRUE.
      END IF
      ! Temperature
      ! IF (adapttmp .GT. 0 .OR. savetmp) THEN
      CALL register_var( 'Temperature ',       integrated=.FALSE.,  adapt=(/adapttmp.GT.0,adapttmp.GT.0/),   interpolate=(/savetmp,savetmp/), &
          exact=ff,   saved=savetmp, req_restart=.FALSE. )
      ! END IF
      IF (par_rank.EQ.0) PRINT *, "Temperature:",' adapt=',adapttmp.GT.0,' interpolate=', savetmp,' saved=', savetmp
      ! Velocity
      IF ( adaptmom .GT. 0 .AND. adaptvelonly ) THEN
        CALL register_var( 'X_Velocity  ', integrated=.FALSE.,  adapt=tt,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.FALSE. )
        IF( dim .GE. 2) CALL register_var( 'Y_Velocity  ', integrated=.FALSE.,  adapt=tt,   interpolate=tt,&
            exact=ff,   saved=.TRUE., req_restart=.FALSE. )
        IF( dim .GE. 3) CALL register_var( 'Z_Velocity  ', integrated=.FALSE.,  adapt=tt,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "Velocity:",' adapt=',.TRUE.,' interpolate=', .TRUE.,' saved=', .TRUE.
      END IF

      ! Specific Total Energy
      IF ( adapteng .GT. 0 .AND. adaptengonly ) THEN
        CALL register_var( 'Spec_Energy', integrated=.FALSE.,  adapt=tt,   interpolate=tt, &
            exact=ff,   saved=.TRUE., req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "Spec_Energy:",' adapt=',.TRUE.,' interpolate=',.TRUE.,' saved=',.TRUE.
      END IF

      ! Species mass fraction
      IF ( adaptspc .GT. 0 .AND. adaptspconly .AND. Nspec > 1) THEN
        DO l=1,Nspecm
          WRITE (specnum,'(I8)') l
          WRITE (specname, u_variable_names_fmt) TRIM('Mass_Frac_'//ADJUSTL(TRIM(specnum)))//'  '
          CALL register_var( specname,       integrated=.FALSE.,  adapt=tt,   interpolate=tt, &
              exact=ff,   saved=.TRUE., req_restart=.FALSE. )
        END DO
        IF (par_rank.EQ.0) PRINT *, "Mass_Frac:",' adapt=',.TRUE.,' interpolate=',.TRUE.,' saved=',.TRUE.
      END IF

      ! Magnitude of Vorticity
      IF( adaptMagVort .GT. 0 .or. saveMagVort ) THEN
        CALL register_var( 'MagVort  ',  integrated=.FALSE.,  adapt=(/adaptMagVort .GT. 0,adaptMagVort .GT. 0/),   interpolate=(/saveMagVort,saveMagVort/), &
            exact=ff,   saved=saveMagVort, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "MagVort:",' adapt=',adaptMagVort,' interpolate=', saveMagVort,' saved=', saveMagVort
      END IF

      ! Components of Vorticity
      IF( (adaptComVort .GT. 0 .or. saveComVort) .AND. dim==2 ) THEN
        CALL register_var( 'ComVort  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=ff,   saved=saveComVort, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "ComVort:",' adapt=',adaptComVort,' interpolate=', saveComVort,' saved=', saveComVort
      END IF
      IF( (adaptComVort .GT. 0 .or. saveComVort) .AND. dim==3 ) THEN
        CALL register_var( 'ComVort_1  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=ff,   saved=saveComVort, req_restart=.FALSE. )
        CALL register_var( 'ComVort_2  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=ff,   saved=saveComVort, req_restart=.FALSE. )
        CALL register_var( 'ComVort_3  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=ff,   saved=saveComVort, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "ComVort:",' adapt=',adaptComVort,' interpolate=', saveComVort,' saved=', saveComVort
      END IF

      ! Magnitude of velocity
      IF( adaptMagVel .GT. 0  .OR. saveMagVel  ) THEN
        CALL register_var( 'MagVel  ',       integrated=.FALSE.,  adapt=(/adaptMagVel.GT.0,adaptMagVel.GT.0/),   interpolate=(/saveMagVel,saveMagVel/), &
            exact=ff,   saved=saveMagVel, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "MagVel:",' adapt=',adaptMagVel,' interpolate=', saveMagVel,' saved=', saveMagVel
      END IF

      ! Norm of the strain rate tensor
      IF( adaptNormS .GT. 0 .OR. saveNormS   ) THEN
        CALL register_var( 'NormS  ',       integrated=.FALSE.,  adapt=(/adaptNormS .GT. 0,adaptNormS .GT. 0/),   interpolate=(/saveNormS,saveNormS/), &
            exact=ff,   saved=saveNormS, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "NormS:",' adapt=',adaptNormS,' interpolate=', saveNormS,' saved=', saveNormS
      END IF

      ! Buoyancy
      IF ( adaptbuoy .GT. 0 .OR. savebuoys) THEN
        CALL register_var( 'Buoyancy ',       integrated=.FALSE.,  adapt=(/adaptbuoy.NE. 0,adaptbuoy.NE. 0/),   interpolate=(/savebuoys,savebuoys/), &
            exact=ff,   saved=savebuoys, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "Buoyancy:",' adapt=',adaptbuoy,' interpolate=', savebuoys,' saved=', savebuoys
      END IF

      ! Gradient of the species fraction
      IF( adaptGradY .GT. 0 .OR. saveGradY   ) THEN
        IF (Nspec>1) THEN
            DO l=1,Nspecm
              WRITE (specnum,'(I8)') l
              WRITE (specname, u_variable_names_fmt) TRIM('GradY_'//ADJUSTL(TRIM(specnum)))//'  '
              CALL register_var( specname,       integrated=.FALSE.,  adapt=(/adaptGradY.GT.0,adaptGradY.GT.0/), interpolate=(/saveGradY,saveGradY/), &
                  exact=ff,   saved=saveGradY, req_restart=.FALSE. )
            END DO
            IF (par_rank.EQ.0) PRINT *, "GradY:",' adapt=',adaptGradY,' interpolate=', saveGradY,' saved=', saveGradY
        END IF
      END IF

      ! Q-criterion
      IF( saveQCrit   ) THEN
        CALL register_var( 'QCriterion  ',       integrated=.FALSE.,  adapt=ff,   interpolate=(/saveQCrit,saveQCrit/), &
            exact=ff,   saved=saveQCrit, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "QCriterion:",' adapt=',.FALSE.,' interpolate=', saveQCrit,' saved=', saveQCrit
      END IF

      ! Q-criterion
      IF( adaptDivU .GT. 0 .OR. saveDivU   ) THEN
        CALL register_var( 'UDivergence  ',       integrated=.FALSE.,  adapt=(/adaptDivU .GT. 0,adaptDivU .GT. 0/),   interpolate=(/saveDivU,saveDivU/), &
            exact=ff,   saved=saveDivU, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "UDivergence:",' adapt=',adaptDivU,' interpolate=', saveDivU,' saved=', saveDivU
      END IF

   END SUBROUTINE  compressible_setup_pde


   !  Setup the compressible pde equations: set mappings (indices, adapt, interpolate, save)
   !    start_integrated: indice in u-array to start the contiguous block of integrated compressible equations
   !    start_additional: indice in u-array to start the contiguous block of additional compressible variables
   SUBROUTINE  compressible_finalize_setup_pde()
      USE variable_mapping
      IMPLICIT NONE
      INTEGER :: i, l   !4extra
      CHARACTER(LEN=8) :: specnum  !4extra
      CHARACTER (LEN=u_variable_name_len) :: specname

      scaleCoeff = 1.0_pr

      ! Allocate variable indices
      IF (ALLOCATED(n_mom)) DEALLOCATE(n_mom)
      IF (ALLOCATED(n_spc)) DEALLOCATE(n_spc)
      ALLOCATE( n_mom(dim) )
      IF( Nspec .GT. 1 ) ALLOCATE(n_spc(Nspecm))  ! Only allocate species fields if the total number of species is greater than one
      ! Integrated Variables
      n_den                     = get_index('Density_rho')
      n_mom(1)                  = get_index('X_Momentum')
      IF( dim .GE. 2 )n_mom(2)  = get_index('Y_Momentum')
      IF( dim .GE. 3 )n_mom(3)  = get_index('Z_Momentum')
      n_eng = get_index('E_Total')
      IF (Nspec>1) THEN
        DO i=1,Nspecm
          WRITE (specnum,'(I8)') i
          WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
          n_spc(i) = get_index(specname)
          IF (par_rank.EQ.0) PRINT *, "n_spc=",n_spc(i)!,specname,i
        END DO
      END IF

      IF (adaptden .GT. 0) scaleCoeff(n_den)                  = denScale
      IF (adaptmom .GT. 0) scaleCoeff(n_mom(1):n_mom(dim))    = momScale
      IF (adapteng .GT. 0) scaleCoeff(n_eng)                  = engScale
      IF (adaptspc .GT. 0 .AND. Nspec .GT. 1) scaleCoeff(n_spc(1):n_spc(Nspecm)) = specScale

      ! Integrated Variables - Reynolds averaging
      IF (ALLOCATED(n_mom_avg)) DEALLOCATE(n_mom_avg)
      IF (ALLOCATED(n_spc_avg)) DEALLOCATE(n_spc_avg)
      ALLOCATE( n_mom_avg(dim) )
      IF( Nspec .GT. 1 ) ALLOCATE(n_spc_avg(Nspecm))  ! Only allocate species fields if the total number of species is greater than one
      n_den_avg                     = get_index('Density_rho_AVG')
      n_mom_avg(1)                  = get_index('X_Momentum_AVG')
      IF( dim .GE. 2 )n_mom_avg(2)  = get_index('Y_Momentum_AVG')
      IF( dim .GE. 3 )n_mom_avg(3)  = get_index('Z_Momentum_AVG')
      n_eng_avg = get_index('E_Total_AVG')
      IF (Nspec>1) THEN
        DO i=1,Nspecm
          WRITE (specnum,'(I8)') i
          WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_AVG '
          n_spc_avg(i) = get_index(specname)
        END DO
      END IF


      ! Additional variables
      ! Pressure
      n_prs = get_index('Pressure')
      IF (adaptprs .GT. 0) scaleCoeff(n_prs)              = prsScale
      ! Gradient of Pressure
      n_dpdx = get_index('Grad_Pressure')
      IF ( adaptdpdxonly ) scaleCoeff(n_dpdx)             = dpdxScale

      ! Temperature
      n_temp = get_index('Temperature')
      IF (adapttmp .GT. 0) scaleCoeff(n_temp)             = tempScale

      ! Velocity
      IF (ALLOCATED(n_vel)) DEALLOCATE(n_vel)
      ALLOCATE (n_vel(dim))
      n_vel(1) = get_index('X_Velocity')
      IF(dim.GE.2) n_vel(2) = get_index('Y_Velocity')
      IF(dim.GE.3) n_vel(3) = get_index('Z_Velocity')
      IF ( adaptvelonly ) THEN
         scaleCoeff(n_mom(1):n_mom(dim))            = 1.0
         scaleCoeff(n_vel(1):n_vel(dim))            = momScale
      END IF

      ! Magnitude of Velocity
      n_mvel = get_index('MagVel')
      IF (adaptMagVel .GT. 0) scaleCoeff(n_mvel)             = magVelScale

      ! Specific energy
      n_eon = get_index('Spec_Energy')
      IF( adaptengonly) THEN
        scaleCoeff(n_eng)            = 1.0
        scaleCoeff(n_eon)            = engScale
      END IF

      ! Species Mass fractions
      IF (ALLOCATED(n_son)) DEALLOCATE(n_son)
      ALLOCATE (n_son(Nspecm))
      DO l=1,Nspecm
        WRITE (specnum,'(I8)') l
        WRITE (specname, u_variable_names_fmt) TRIM('Mass_Frac_'//ADJUSTL(TRIM(specnum)))//'  '
        n_son(l) = get_index(specname)
      END DO
      IF ( adaptspc .GT. 0 .AND. adaptspconly .AND. Nspec > 1 ) THEN
        scaleCoeff(n_spc(1):n_spc(Nspecm))            = 1.0
        scaleCoeff(n_son(1):n_son(Nspecm))            = specYScale
      END IF

      ! Buoyancy
      !n_dpdx = n_var_next   !ERIC: dpdx removed?
      !IF( savebuoys ) n_var_interpolate(n_dpdx,:)     = .TRUE.
      !IF (savebuoys) n_var_save(n_dpdx)               = .TRUE.
      !IF (savebuoys) n_var_req_restart(n_dpdx)        = .TRUE.
      n_buoy = get_index('Buoyancy')
      IF (adaptbuoy .GT. 0) scaleCoeff(n_buoy)       = buoyScale

      ! Magnitude of Vorticity
        n_mvort = get_index('MagVort')
        IF (adaptMagVort .GT. 0) scaleCoeff(n_mvort)            = magVortScale

      ! Components of vorticity
      IF (ALLOCATED(n_cvort)) DEALLOCATE(n_cvort)
      IF( dim .EQ. 2) THEN
        ALLOCATE( n_cvort(1) )
        n_cvort(:) = get_index('ComVort')
      ELSE IF ( dim .EQ. 3 ) THEN
        ALLOCATE( n_cvort(3) )
        n_cvort(1) = get_index('ComVort_1')
        n_cvort(2) = get_index('ComVort_2')
        n_cvort(3) = get_index('ComVort_3')
      END IF
      IF (adaptComVort .GT. 0) scaleCoeff(n_cvort(:))            = comVortScale

      ! Modulus of strain-rate
      n_mods = get_index( 'NormS' )
      IF (adaptNormS .GT. 0) scaleCoeff(n_mods)            = normSScale

      ! Grad species
      IF (ALLOCATED(n_gdy)) DEALLOCATE(n_gdy)
      ALLOCATE(n_gdy(Nspecm))
      DO l=1,Nspecm
        WRITE (specnum,'(I8)') l
        WRITE (specname, u_variable_names_fmt) TRIM('GradY_'//ADJUSTL(TRIM(specnum)))//'  '
        n_gdy(l) = get_index(specname)
      END DO
      IF (adaptGradY .GT. 0) scaleCoeff(n_gdy(:))            = gradYScale

      ! Q-Criterion
      n_qcrit = get_index('QCriterion')

      ! Divergence of velocity
      n_divu = get_index('VelDivergence')
      IF (adaptDivU .GT. 0) scaleCoeff(n_divu)             = divUScale

      ! IF (par_rank.EQ.0) THEN
      !    PRINT *, '*******************Variable Names*******************'
      !    DO i = 1,n_var
      !       WRITE (*, u_variable_names_fmt) u_variable_names(i)
      !    END DO
      !    PRINT *, '****************************************************'
      ! END IF

  END SUBROUTINE  compressible_finalize_setup_pde


!--**************************************************************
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
! bndfunc return 1 for boundary points, otherwise 0
! bndfunc is located in util_3d.f90
! flxfunc for each point constructs next matrix (3D case (dim=3)):
! / 1,  1,  1 /
! / a,  1,  1 /
! / b,  1,  1 /
! where a, b is 0 in boundaries, 1 in internal points

! buffkine is used for transformation kinetic viscosity to dynamic viscosity,
! thermal diffusivity to thermal conductivity
! mu_in = nu_in * rho,   chi_in => chi_in*rho = kk_in
!--*****************************************************************

  SUBROUTINE flxfunc ( flx_func, mynloc, myjl)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc, myjl
    REAL (pr), DIMENSION (dim,mynloc,dim), INTENT(INOUT) :: flx_func
    REAL (pr), DIMENSION (mynloc) :: myflx_func
    INTEGER :: i,j
       CALL bndfunc(myflx_func, mynloc, myjl)  ! puts 1 on boundaries, 0 elsewhere
       DO j=1,dim
          DO i=1,dim
             IF ((i.ne.j) .AND. (j.eq.1)) THEN
                flx_func(i,:,j) = 1.0_pr - myflx_func(:)
             ELSE
                flx_func(i,:,j) = 1.0_pr
             END IF
          END DO
       END DO
  END SUBROUTINE flxfunc

  SUBROUTINE buffkine (kinefunc, u_dens, mynloc)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc), INTENT(INOUT) :: kinefunc
    REAL (pr), DIMENSION (mynloc), INTENT(IN)    :: u_dens

    kinefunc(:) = u_dens(:)
    IF ( kinevisc .GT. 1 .OR. kinevisc .LT. 0) THEN
      IF (par_rank.EQ.0) THEN
        WRITE(*,'("************************ ERROR **************************")')
        WRITE(*,'("*******   KINEVIS IS ONLY FUNCTIONAL AS 1 OR 0   ********")')
        WRITE(*,'("************************ ERROR **************************")')
      END IF
    END IF

  END SUBROUTINE buffkine

  SUBROUTINE internal_rhs (int_rhs,u_integrated, press_prev, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs
    INTEGER, INTENT(IN) :: meth

    INTEGER :: i, j, l, ie, shift, tempintd, jshift
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr), DIMENSION (dim+Nspec,ng,dim) :: dv, d2v
    REAL (pr) :: usej
    REAL (pr), DIMENSION (ng)   :: p, press_prev
    REAL (pr), DIMENSION (ng,3) :: props! viscosity, conductivity, diffusion
    int_rhs = 0.0_pr
    DO i = 1, dim
        v(:,i) = u_integrated(:,n_mom(i)) / u_integrated(:,n_den) ! u_i
    END DO
    CALL calc_temperature(Temp_prev, u_integrated, CALC_CV_PREV=.TRUE., CALC_YALL_PREV=.TRUE.) ! Temp_prev, YAll_prev, Cv_mix_prev are calculated in it
    v(:,dim+1) = Temp_prev
    v(:,dim+2:dim+Nspec) = YAll_prev(:,1:Nspecm)
    CALL calc_pressure (p, u_integrated, CALC_YALL=.FALSE.)! Temp_prev, YAll_prev are calculated in calc_temperature. R_gas_prev, pressure_prev will be calculated

    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    IF (IMEXswitch .LE. 0) THEN
      DO j = 1, dim
        jshift=ne*(j-1)
        F(:,n_den+jshift) = F(:,n_den+jshift) + u_integrated(:,n_mom(j)) ! rho*u_j
        DO i = 1, dim
          F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) + u_integrated(:,n_mom(i))*v(:,j) ! rho*u_i*u_j
        END DO
        F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + Eu * p(:) ! rho*u_i^2+p
        F(:,n_eng+jshift) = F(:,n_eng+jshift) + ( u_integrated(:,n_eng) + Eu * p(:) )*v(:,j) ! (rho*e+p)*u_j
        DO l=1,Nspecm
          F(:,n_spc(l)+jshift) = F(:,n_spc(l)+jshift) + v(:,dim+1+l)*u_integrated(:,n_mom(j)) ! Y_l*rho*u_j
        END DO
      END DO
      IF (((methpd .ne. 0) .OR. splitFBpress)) THEN                                  ! off
        F(:,n_mom(1)) = F(:,n_mom(1)) - Eu * p(:)
        F(:,n_eng)    = F(:,n_eng)    - Eu * p(:)*v(:,1)
      END IF
    END IF

!--*************************************************
! Form right hand side of Navier-Stokes Equations
! Notice p was used, then it will be temporal array
! --************************************************
  IF (IMEXswitch .GE. 0) THEN
    IF(NS) THEN
       CALL c_diff_fast(v, dv, d2v, j_lev, ng, meth, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
       CALL fraction_avg3( props, mu_in, kk_in, bD_in, YAll_prev)

       IF (kinevisc .GT. 0) THEN
          CALL buffkine (p, u_integrated(:,n_den), ng)
          props(:,1) = props(:,1)*p ! nu_in  => nu_in *rho = mu_in
          props(:,2) = props(:,2)*p ! chi_in => chi_in*rho = kk_in
       END IF
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
         props(:,1) = props(:,1) * calc_nondim_sutherland_visc( v(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
         props(:,2) = props(:,2) * calc_nondim_sutherland_visc( v(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
       END IF
       p(:) = dv(1,:,1) !reuse of a variable = du/dx???
       DO i = 2, dim
          p(:) = p(:) + dv(i,:,i) !dv_i/dx_i  calc divergence
       END DO
       IF (dervFlux==1) THEN   !off  0 to set fluxes to 0 on boundary only
          CALL flxfunc (d2u(1:dim,:,1:dim), ng, j_lev)
       ELSE
          d2u(:,:,:) = 1.0_pr
       END IF
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) - props(:,1)*( dv(i,:,j)+dv(j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:) * d2u(j,:,j)  !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) - props(:,1)*( dv(i,:,j)+dv(j,:,i) )*v(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,n_eng+jshift) =  F(:,n_eng+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j) -  props(:,2)*dv(dim+1,:,j) * d2u(2,:,j) !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                F(:,n_eng+jshift) =  F(:,n_eng+jshift) - u_integrated(:,n_den)*cp_in(l)*v(:,dim+1)*props(:,3)*dv(dim+1+l,:,j) * d2u(2,:,j)
             END DO
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) +  u_integrated(:,n_den)*cp_in(Nspec)*v(:,dim+1)*props(:,3)*SUM(dv(dim+2:dim+Nspec,:,j),DIM=1) * d2u(2,:,j)
             DO l=1,Nspecm
               F(:,n_spc(l)+jshift) =  F(:,n_spc(l)+jshift) - u_integrated(:,n_den)*props(:,3)*dv(dim+1+l,:,j) * d2u(2,:,j)
             END DO
          END IF
       END DO
    END IF
  END IF
    IF (GRAV .AND. IMEXswitch .LE. 0) THEN
      shift = (n_eng-1)*ng
      DO j=1,dim
         IF (Nspec>1) THEN
            DO l=1,Nspecm
               int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-v(:,dim+1+l)*u_integrated(:,n_mom(j))*gr_in(l+Nspec*(j-1)) !Y_l*rho*v_j*g
            END DO
            int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,n_mom(j))*gr_in(Nspec*j)
         ELSE
            int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - u_integrated(:,n_mom(j))*gr_in(Nspec*j)
         END IF
      END DO
    END IF
    tempintd=ne*dim
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV .AND. IMEXswitch .LE. 0) THEN
          shift = (n_mom(j)-1)*ng
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_integrated(:,n_spc(l))
             END DO
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_integrated(:,n_den)-SUM(u_integrated(:,n_spc(1):n_spc(Nspecm)),DIM=2))
          ELSE
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(Nspec*j)*u_integrated(:,n_den)
          END IF
       END IF
    END DO
    ! ERIC: check for single species
    IF (NS .AND. dervFlux==2 .AND. IMEXswitch .GE. 0) THEN
       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
       DO i = 2, dim
          F(:,i-1) = props(:,1)*( du(i,:,1)+du(1,:,i) )  !2*mu*S_ij/Re
       END DO
       F(:,dim) =  props(:,2)*du(dim+1,:,1)  !q_j/Re/Pra [ q_j = mu dT/dx_j ]
       IF (Nspec>1) THEN
          DO l=1,Nspecm
             F(:,dim+l) =  u_integrated(:,n_den)*props(:,3)*du(dim+1+l,:,1)
          END DO
          F(:,dim+Nspec) = -u_integrated(:,n_den)*props(:,3)*SUM(du(dim+2:dim+Nspec,:,1),DIM=1)
          CALL c_diff_fast(F(:,1:dim+Nspec), du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1, dim+Nspec)  !du(i,:,k)=dF_ij/dx_k
       ELSE
          CALL c_diff_fast(F(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim)  !du(i,:,k)=dF_ij/dx_k ERIC: just different in the number of fields
       END IF
       CALL flxfunc (d2u(1:dim,:,1:dim), ng, j_lev)
       d2u(1:dim,:,1:dim) = 1.0_pr - d2u(1:dim,:,1:dim)
       DO i=2,dim
          shift=(n_mom(i)-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i-1,:,1)*d2u(2,:,1)
       END DO
       shift=(n_eng-1)*ng
       DO i=2,dim
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i-1,:,1)*v(:,i)*d2u(2,:,1)
       END DO
       int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(dim,:,1)*d2u(2,:,1)
       IF (Nspec>1) THEN
          DO l=1,Nspec
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - v(:,dim+1)*cp_in(l)*du(dim+l,:,1)*d2u(2,:,1)
          END DO
          DO l=1,Nspecm
             shift=(n_spc(l)-1)*ng
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(dim+l,:,1)*d2u(2,:,1)
          END DO
       END IF
    END IF
    IF(debug_eq_compr.EQ..TRUE.) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug internal_rhs'
      CALL PRINT_MINMAX_ARRAY_2D(u_integrated, 'u_integrated')
      CALL PRINT_MINMAX_ARRAY_2D_ANY(v,'velTY',dim+Nspec)
      CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev,'YAll_prev',Nspec)
      CALL PRINT_MINMAX_ARRAY_1D_ANY(int_rhs,'int_rhs',ng*ne)
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug internal_rhs'
    END IF
    IF (par_rank.EQ.0) print*,'end rhs'

  END SUBROUTINE internal_rhs

  SUBROUTINE internal_Drhs (int_Drhs, u_p, u_prev, meth )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs

    INTEGER :: i, j, l, ie, shift, vshift, jshift, tempintd
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,(dim+Nspec)*2) :: v_prev ! velocity components + temperature. Prev + disturbance
    REAL (pr), DIMENSION (ng) :: p, p_prev
    REAL (pr), DIMENSION (ng,3) :: props, props_prev



    int_Drhs = 0.0_pr
    vshift = dim+Nspec
    DO i = 1, dim
       v_prev(:,i) = u_prev(:,n_mom(i)) / u_prev(:,n_den) ! u_i
       v_prev(:,vshift+i) = u_p(:,n_mom(i)) / u_prev(:,n_den) -  u_prev(:,n_mom(i)) * u_p(:,n_den)/ u_prev(:,n_den)**2 ! u_i'
    END DO
    IF (time_integration_method == TIME_INT_Krylov) CALL calc_temperature(Temp_prev, u_prev, CALC_CV_PREV=.TRUE., CALC_YALL_PREV=.TRUE.) !Temp_prev, YAll_prev, Cv_mix_prev are calculated in it
    v_prev(:,dim+1) = Temp_prev
    v_prev(:,dim+2:dim+Nspec) = YAll_prev(:,1:Nspecm)

    CALL calc_temperature(Temp_p, u_prev, CALC_CV_PREV=.FALSE., CALC_YALL_PREV=.FALSE., is_D=.TRUE., ULOCAL_P=u_p, CALC_CV_P=.TRUE., CALC_YALL_P=.TRUE.) ! Temp_p, YAll_p, Cv_mix_p are calculated in it. Temp_prev, YAll_prev, Cv_mix_prev are already calculated above
    v_prev(:,vshift+dim+1) = Temp_p
    v_prev(:,vshift+dim+2:vshift+dim+Nspec) = YAll_p(:,1:Nspecm)

    IF (time_integration_method == TIME_INT_Krylov) CALL calc_pressure (p_prev, u_prev, CALC_YALL=.FALSE.) ! Recalculating of pressure only in Krylov method, because u_prev is different. Temp_prev is already calculated above
    p_prev = pressure_prev
    CALL calc_pressure_drhs(p, u_prev, u_p, CALC_YALL_PREV=.FALSE., CALC_YALL_P=.FALSE., CALC_DIAG=.FALSE.) ! pressure_p, R_gas_prev, R_gas_p, rho_prev (useless) are calculated in it. YAll_prev, YAll_p,  Temp_prev, Temp_p is already calculated above

    F(:,:) = 0.0_pr
  IF (IMEXswitch .LE. 0) THEN
    DO j = 1, dim
       jshift=ne*(j-1)
       F(:,n_den+jshift) = F(:,n_den+jshift) + u_p(:,n_mom(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) + u_prev(:,n_mom(i))*v_prev(:,vshift+j) + u_p(:,n_mom(i))*v_prev(:,j)
       END DO
       F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + Eu * p(:) ! (rho*u_i^2)'+p'
       F(:,n_eng+jshift) = F(:,n_eng+jshift) + (u_p(:,n_eng) + Eu * p(:))*v_prev(:,j) + (u_prev(:,n_eng) + Eu * p_prev(:))*v_prev(:,vshift+j)  ! ((e+p)*u_j)'

       DO l=1,Nspecm
          F(:,n_spc(l)+jshift) = F(:,n_spc(l)+jshift) + v_prev(:,vshift+dim+1+l)*u_prev(:,n_mom(j))+v_prev(:,dim+1+l)*u_p(:,n_mom(j))
       END DO
    END DO
    IF (((methpd .ne. 0) .OR. splitFBpress)) THEN
       F(:,n_mom(1)) = F(:,n_mom(1)) - Eu * p(:)
       F(:,n_eng)    = F(:,n_eng)    - Eu * ( p_prev(:)*v_prev(:,vshift+1) - p(:)*v_prev(:,1) )
    END IF
  END IF

!--*************************************************
! Form right hand side of Navier-Stokes Equations
! Notice p was used, then it will be temporal array
! --************************************************
    IF(NS .AND. IMEXswitch .GE. 0) THEN
       tempintd = 2*vshift
       CALL c_diff_fast(v_prev(:,:), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j

       CALL fraction_avg3( props_prev, mu_in, kk_in, bD_in, YAll_prev )
       CALL fraction_avg3( props,      mu_in, kk_in, bD_in, YAll_p)

       IF (kinevisc .GT. 0) THEN
          CALL buffkine (p_prev, u_prev(:,n_den), ng)
          CALL buffkine (p,      u_p(:,n_den),    ng)
          props_prev(:,1) = props_prev(:,1)*p_prev(:)
          props_prev(:,2) = props_prev(:,2)*p_prev(:)
          props(:,1) = props(:,1)*p_prev(:) + props_prev(:,1)*p(:)
          props(:,2) = props(:,2)*p_prev(:) + props_prev(:,2)*p(:)
       END IF
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
         props_prev(:,1) = props_prev(:,1) * calc_nondim_sutherland_visc( v_prev(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v_prev(:,dim+1) +sutherland_const)*(v_prev(:,dim+1))**(1.5_pr)
         props_prev(:,2) = props_prev(:,2) * calc_nondim_sutherland_visc( v_prev(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v_prev(:,dim+1) +sutherland_const)*(v_prev(:,dim+1))**(1.5_pr)

         props(:,1) = props(:,1) * (1.5_pr*(1.0_pr+ sutherland_const )*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+sutherland_const) &
              + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+ sutherland_const )*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+sutherland_const)**2.0_pr
         props(:,2) = props(:,2) * (1.5_pr*(1.0_pr+ sutherland_const )*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+sutherland_const) &
              + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+ sutherland_const )*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+sutherland_const)**2.0_pr
       END IF
       p(:) = du(vshift+1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(vshift+i,:,i) !du'_i/dx_i
       END DO
       IF (dervFlux==1) THEN
          CALL flxfunc (d2u(1:dim,:,1:dim), ng, j_lev)
       ELSE
          d2u(:,:,:) = 1.0_pr
       END IF
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) )*v_prev(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,n_eng+jshift) =  F(:,n_eng+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:)*v_prev(:,j) * d2u(j,:,j) -  props_prev(:,2)*du(vshift+dim+1,:,j) * d2u(2,:,j)   !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]

          IF (Nspec>1) THEN
             DO l=1,Nspecm
                F(:,n_eng+jshift) =  F(:,n_eng+jshift) - u_prev(:,n_den)*cp_in(l)*v_prev(:,dim+1)*props_prev(:,3)*du(vshift+dim+1+l,:,j) * d2u(2,:,j)
             END DO
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) +  u_prev(:,n_den)*cp_in(Nspec)*v_prev(:,dim+1)*props_prev(:,3)*SUM(du(vshift+dim+2:vshift+dim+Nspec,:,j),DIM=1) * d2u(2,:,j)
             DO l=1,Nspecm
                F(:,n_spc(l)+jshift) =  F(:,n_spc(l)+jshift) - u_prev(:,n_den)*props_prev(:,3)*du(vshift+dim+1+l,:,j) * d2u(2,:,j)
             END DO
          END IF
       END DO
       p_prev(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p_prev(:) = p_prev(:) + du(i,:,i) !du0_i/dx_i
       END DO
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p_prev(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) - ( du(i,:,j)+du(j,:,i) )*(v_prev(:,i)*props(:,1)+v_prev(:,vshift+i)*props_prev(:,1)) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,n_eng+jshift) =  F(:,n_eng+jshift) + 2.0_pr/3.0_pr*p_prev(:)*(v_prev(:,j)*props(:,1)+v_prev(:,vshift+j)*props_prev(:,1)) * d2u(j,:,j) -  props(:,2)*du(dim+1,:,j) * d2u(2,:,j)
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                F(:,n_eng+jshift) =  F(:,n_eng+jshift) - cp_in(l)*du(dim+1+l,:,j) * &
                                ( u_p(:,n_den)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,n_den)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) ) * d2u(2,:,j)
             END DO
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) +  cp_in(Nspec)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1) * &
                                ( u_p(:,n_den)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,n_den)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) ) * d2u(2,:,j)
             DO l=1,Nspecm
                F(:,n_spc(l)+jshift) =  F(:,n_spc(l)+jshift) - (u_p(:,n_den)*props_prev(:,3)+u_prev(:,n_den)*props(:,3))*du(dim+1+l,:,j) * d2u(2,:,j)
             END DO
          END IF
       END DO
    END IF
    IF (GRAV .AND. IMEXswitch .LE. 0) THEN
      shift = (n_eng-1)*ng
      DO j=1,dim
         IF (Nspec>1) THEN
            DO l=1,Nspecm
               int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-(v_prev(:,dim+1+l)*u_p(:,n_mom(j))+v_prev(:,vshift+dim+1+l)*u_prev(:,n_mom(j)))*gr_in(l+Nspec*(j-1))
            END DO
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - (YAll_prev(:,Nspec)*u_p(:,n_mom(j))+YAll_p(:,Nspec)*u_prev(:,n_mom(j)) )*gr_in(Nspec*j)
         ELSE
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - u_p(:,n_mom(j)) * gr_in(Nspec*j)
         END IF
      END DO
    END IF
    tempintd=ne*dim
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j
       END DO

       IF (GRAV .AND. IMEXswitch .LE. 0) THEN
          shift = (n_mom(j)-1)*ng
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_p(:,n_spc(l))
             END DO
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_p(:,n_den)-SUM(u_p(:,n_spc(1):n_spc(Nspecm)),DIM=2))
          ELSE
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j) * u_p(:,n_den)
          END IF
       END IF
    END DO

    IF (NS .AND. dervFlux==2 .AND. IMEXswitch .GE. 0) THEN
       tempintd = 2*vshift
       CALL c_diff_fast(v_prev(:,:), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
       DO i = 2, dim
          F(:,i-1) = props_prev(:,1)*( du(vshift+i,:,1)+du(vshift+1,:,i) )  !2*mu*S_ij/Re
       END DO
       F(:,dim) =  props_prev(:,2)*du(vshift+dim+1,:,1)  !q_j/Re/Pra [ q_j = mu dT/dx_j ]
       IF (Nspec>1) THEN
          DO l=1,Nspecm
             F(:,dim+l) =  u_prev(:,n_den)*props_prev(:,3)*du(vshift+dim+1+l,:,1)
          END DO
          F(:,dim+Nspec) =  -u_prev(:,n_den)*props_prev(:,3)*SUM(du(vshift+dim+2:vshift+dim+Nspec,:,1),DIM=1)
       END IF
       DO i = 2, dim
          F(:,i-1) = F(:,i-1) + props(:,1)*( du(i,:,1)+du(1,:,i) )  !2*mu*S_ij/Re
       END DO
       F(:,dim) = F(:,dim) +  props(:,2)*du(dim+1,:,1)  !q_j/Re/Pra [ q_j = mu dT/dx_j ]
       IF (Nspec>1) THEN
          DO l=1,Nspecm
             F(:,dim+l) = F(:,dim+l) + (u_prev(:,n_den)*props(:,3)+u_p(:,n_den)*props_prev(:,3))*du(dim+1+l,:,1)
          END DO
          F(:,dim+Nspec) =  F(:,dim+Nspec) - (u_prev(:,n_den)*props(:,3)+u_p(:,n_den)*props_prev(:,3))*SUM(du(dim+2:dim+Nspec,:,1),DIM=1)
          DO l=1,Nspecm
             F(:,dim+l+ne) = u_prev(:,n_den)*props_prev(:,3)*du(dim+1+l,:,1)
          END DO
          F(:,dim+Nspec+ne) = -u_prev(:,n_den)*props_prev(:,3)*SUM(du(dim+2:dim+Nspec,:,1),DIM=1)
       END IF
       DO i = 2, dim
          F(:,i-1+ne) = props_prev(:,1)*( du(i,:,1)+du(1,:,i) )  !2*mu*S_ij/Re
       END DO
       F(:,dim+ne) =  props_prev(:,2)*du(dim+1,:,1)  !q_j/Re/Pra [ q_j = mu dT/dx_j ]

       tempintd = 2*vshift
       CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)
       CALL flxfunc (d2u(1:dim,:,1:dim), ng, j_lev)
       d2u(1:dim,:,1:dim) = 1.0_pr - d2u(1:dim,:,1:dim)
       DO i=2,dim
          shift=(n_mom(i)-1)*ng
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i-1,:,1)*d2u(2,:,1)
       END DO
       shift=(n_eng-1)*ng
       DO i=2,dim
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i-1,:,1)*v_prev(:,i)*d2u(2,:,1)
       END DO
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(dim,:,1)*d2u(2,:,1)
       IF (Nspec>1) THEN
          DO l=1,Nspec
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - v_prev(:,dim+1)*cp_in(l)*du(dim+l,:,1)*d2u(2,:,1)
          END DO
          DO l=1,Nspecm
             shift=(n_spc(l)-1)*ng
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(dim+l,:,1)*d2u(2,:,1)
          END DO
       END IF

       shift=(n_eng-1)*ng
       DO i=2,dim
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i-1+ne,:,1)*v_prev(:,vshift+i)*d2u(2,:,1)
       END DO
       IF (Nspec>1) THEN
          DO l=1,Nspec
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - v_prev(:,vshift+dim+1)*cp_in(l)*du(dim+l+ne,:,1)*d2u(2,:,1)
          END DO
       END IF
    END IF

    CALL CHECK_NAN(int_Drhs,'drhs...')

    IF(debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug internal_Drhs'
      CALL PRINT_MINMAX_ARRAY_2D(u_prev, "u_prev:")
      CALL PRINT_MINMAX_ARRAY_2D(u_p, "u_p:")
      CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_p, "YAll_p:",Nspec)
      CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev, "YAll_prev:",Nspec)
      CALL PRINT_MINMAX_ARRAY(pressure_prev, "pressure_prev")
      CALL PRINT_MINMAX_ARRAY(p_prev, "p_prev")
      CALL PRINT_MINMAX_ARRAY(pressure_p, "pressure_p")
      CALL PRINT_MINMAX_ARRAY_1D_ANY(int_Drhs, "int_Drhs:",ne*ng)
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug internal_Drhs'
    END IF
  END SUBROUTINE internal_Drhs

  SUBROUTINE internal_Drhs_diag (int_diag,u_prev,meth)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

    INTEGER :: i, j, l, ll, ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec) :: YAll_prev, rho_liq
    REAL (pr), DIMENSION (ng,6) :: props_prev
    REAL (pr), DIMENSION (ng) :: press_util
    REAL (pr), DIMENSION (ng,dim) :: vel

    int_diag = 0.0_pr
    vel = u_prev(:,n_mom(1:dim))/SPREAD(u_prev(:,n_den),DIM=2,NCOPIES=dim)
    CALL calc_YAll (u_prev, YAll_prev)
    props_prev(:,1) = MATMUL(YAll_prev, cp_in)
    props_prev(:,2) = MATMUL(YAll_prev, cv_in)
!   props_prev(:,3) temporal array
    props_prev(:,4) = MATMUL(YAll_prev, mu_in)
    props_prev(:,5) = MATMUL(YAll_prev, kk_in)
    props_prev(:,6) = MATMUL(YAll_prev, bD_in)


    IF (kinevisc .GT. 0) THEN
       CALL buffkine (props_prev(:,3), u_prev(:,n_den), ng)
       props_prev(:,4) = props_prev(:,4)*props_prev(:,3)
       props_prev(:,5) = props_prev(:,5)*props_prev(:,3)
    END IF
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN ! ERIC: Only approximate, since it is slowly varying (consistent with DRHS)
      CALL calc_temperature(Temp_prev, u_prev, CALC_CV_PREV=.TRUE., CALC_YALL_PREV=.TRUE.) !T_prev, YAll_prev, cv are calculated in it
       props_prev(:,4) = props_prev(:,4) * calc_nondim_sutherland_visc( Temp_prev, nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v_prev(:,dim+1) +sutherland_const)*(v_prev(:,dim+1))**(1.5_pr)
       props_prev(:,5) = props_prev(:,5) * calc_nondim_sutherland_visc( Temp_prev, nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v_prev(:,dim+1) +sutherland_const)*(v_prev(:,dim+1))**(1.5_pr)
    END IF
    CALL calc_pressure_drhs(press_util, u_prev, u_prev, CALC_YALL_PREV=.TRUE., CALC_YALL_P=.FALSE., CALC_DIAG=.TRUE.) ! Cv_mix_prev must be calc
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)


    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
    IF (IMEXswitch .LE. 0) THEN
      DO j = 1, dim
         ! (rho*u_i*u_j)' = (rho*u_i)'* (rho*u_j)/rho + (rho*u_i)*(rho*u_j)'/rho + rho'*u_i*u_j
         F(:,n_mom(j),j) = F(:,n_mom(j),j) + vel(:,j)    ! u_prev(:,n_mom(j))/u_prev(:,n_den) ! (rho*u_j)/rho* { (rho*u_j)' }
         DO i = 1, dim
            F(:,n_mom(i),j) = F(:,n_mom(i),j) + vel(:,j) !u_prev(:,n_mom(j))/u_prev(:,n_den) ! { (rho*u_i)' } * (rho*u_j)/rho
         END DO
         F(:,n_mom(j),j) = F(:,n_mom(j),j) - Eu * vel(:,j)*press_util    !??????????????
         F(:,n_eng,j)    = F(:,n_eng,j)    + Eu * vel(:,j)*press_util    !??????????????
         DO l=1,Nspecm
            F(:,n_spc(l),j) = F(:,n_spc(l),j) + u_prev(:,n_mom(j))/u_prev(:,n_den)
         END DO
      END DO
      IF (((methpd .ne. 0) .OR. splitFBpress)) THEN
         F(:,n_mom(1),1) = F(:,n_mom(1),1) + Eu * vel(:,1)*press_util      !??????
         F(:,n_eng,1)    = F(:,n_eng,1)    - Eu * vel(:,1)*press_util      !???????
      END IF
    END IF
!
! -- Form right hand side of Navier-Stokes Equations
!
    IF(NS .AND. NSdiag .AND. IMEXswitch .GE. 0) THEN
       CALL c_diff_fast(YAll_prev, du(1:Nspec,:,:), d2u(1:Nspec,:,:), j_lev, ng, meth, 10, Nspec, 1, Nspec) ! dY_l/dx_j
       IF (dervFlux==1) THEN
          CALL flxfunc (d2u(1:dim,:,1:dim), ng, j_lev)
       ELSE
          d2u(:,:,:) = 1.0_pr
       END IF
       DO j = 1, dim
          DO l=1,Nspec
             F(:,n_eng,j) =  F(:,n_eng,j) - du(l,:,j)*cp_in(l)*(props_prev(:,6)/props_prev(:,2))*d2u(2,:,j)
          END DO
       END DO
       DO j = 1, dim
          DO i = 1, dim
             shift=(n_mom(i)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,n_den)*d2u_diag(:,j) * d2u(i,:,j)
          END DO
          shift=(n_mom(j)-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,n_den)*d2u_diag(:,j)/3.0_pr * d2u(j,:,j)
          shift=(n_eng-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,5)/u_prev(:,n_den)/(props_prev(:,2))*d2u_diag(:,j) * d2u(2,:,j)
          DO l = 1, Nspecm
             shift=(n_spc(l)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + (props_prev(:,6)*d2u_diag(:,j)+bD_in(l)*du(l,:,j)*du_diag(:,j)) * d2u(2,:,j)
          END DO
       END DO
    END IF
    DO j = 1, dim
       DO i = 1, dim+2+Nspecm !rho [rho*v_i e_tot rho_m*Y_k]
          shift=(i-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
       END DO
    END DO

    IF (NS .AND. NSdiag .AND. dervFlux==2 .AND. IMEXswitch .GE. 0) THEN
       CALL flxfunc (d2u(1:dim,:,1:dim), ng, j_lev)
       d2u(1:dim,:,1:dim) = 1.0_pr - d2u(1:dim,:,1:dim)
       DO i = 2, dim
          shift=(n_mom(i)-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - props_prev(:,4)/u_prev(:,n_den)*d2u_diag(:,1) * d2u(2,:,1)
       END DO
       IF (Nspec>1) THEN
          DO l = 1, Nspecm
             shift=(n_spc(l)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - (props_prev(:,6)*d2u_diag(:,1)+bD_in(l)*du(l,:,1)) * d2u(2,:,1)
          END DO
       END IF
       shift=(n_eng-1)*ng
       int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - props_prev(:,5)/u_prev(:,n_den)/(props_prev(:,2))*d2u_diag(:,1) * d2u(2,:,1)
       IF (Nspec>1) THEN
          DO l = 1, Nspec
             YAll_prev(:,l) = du(l,:,1)*props_prev(:,6)*u_prev(:,n_den)
          END DO
          CALL c_diff_fast(YAll_prev, du(1:Nspec,:,:), d2u(1:Nspec,:,:), j_lev, ng, meth, 10, Nspec, 1, Nspec) ! d/dx_j(rho0*D0*dY_l/dx)
          DO l = 1, Nspec
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - cp_in(l)/u_prev(:,n_den)/(props_prev(:,2))*du(l,:,1) * d2u(2,:,1)
          END DO
       END IF
    END IF

    IF(debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug internal_Drhs_diag'
      CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY_2D_ANY(props_prev, 'props_prev:', 6)
      CALL PRINT_MINMAX_ARRAY(press_util, 'press_util:')
      CALL PRINT_MINMAX_ARRAY_1D_ANY(int_diag, 'int_diag', ng*ne)
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug internal_Drhs_diag'
    END IF
  END SUBROUTINE internal_Drhs_diag

  SUBROUTINE compressible_rhs (comp_rhs, u_integrated, press_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN)    :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: comp_rhs
    REAL (pr), DIMENSION (ng),    INTENT (IN)   :: press_prev

    CALL internal_rhs(comp_rhs, u_integrated, press_prev, meth )

  END SUBROUTINE compressible_rhs

  SUBROUTINE compressible_Drhs (comp_drhs, u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: comp_Drhs

    CALL internal_Drhs(comp_Drhs, u_p, u_prev, meth )

  END SUBROUTINE compressible_Drhs

  SUBROUTINE compressible_Drhs_diag (comp_drhs_diag, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: comp_Drhs_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

    CALL internal_Drhs_diag(comp_Drhs_diag, u_prev, meth )

  END SUBROUTINE compressible_Drhs_diag


!--***************************************************************
! bonusvars_vel calculates:
!       * n_mvort
!       * n_cvort
!       * n_mvel
!       * n_divu
! It is used for user_additional_vars
!--***************************************************************

  SUBROUTINE bonusvars_vel(velvec)   !4extra - this whole subroutine
    USE field
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: velvec(nwlt,dim) !velocity
    REAL (pr) :: tmp(nwlt,2*dim) !tmp for vorticity
    REAL (pr), DIMENSION(dim,nwlt,dim) :: du, d2u
    REAL (pr), DIMENSION(nwlt) :: Smod
    INTEGER :: i

    IF( adaptMagVort .GT. 0  .OR. saveMagVort &
        .OR. adaptComVort .GT. 0  .OR. saveComVort &
        .OR. adaptMagVel .GT. 0  .OR. saveMagVel &
        .OR. adaptNormS .GT. 0 .OR. saveNormS &
        .OR. saveQCrit &
        .OR. adaptDivU .GT. 0  .OR. saveDivU ) THEN
       tmp = 0.0_pr
       ! Calculate the magnitude vorticity
       IF( adaptMagVort .GT. 0  .OR. saveMagVort .OR. adaptComVort .GT. 0  .OR.  saveComVort ) THEN
          CALL cal_vort (velvec, tmp(:,1:3-MOD(dim,3)), nwlt)
          IF ( adaptMagVort .GT. 0  .OR. saveMagVort )  u(:,n_mvort) = SQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
          IF ( adaptComVort .GT. 0  .OR. saveComVort )  THEN
             DO i=1,3
                u(:,n_cvort(4-i)) = tmp(:,4-i)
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
       IF( adaptNormS .GT. 0  .OR. saveNormS) THEN
          CALL Sij( velvec ,nwlt, tmp(:,1:2*dim), u(:,n_mods), .TRUE. )
       END IF
       ! Calculate the magnitude of velocity
       IF( adaptMagVel .GT. 0  .OR. saveMagVel) THEN
          u(:,n_mvel) = 0.5_pr*(SUM(velvec(:,:)**2.0_pr,DIM=2))
       END IF
       ! Calculate the Q-criterion
       IF( saveQCrit ) THEN
          CALL cal_vort (velvec, tmp(:,1:3-MOD(dim,3)), nwlt)
          u(:,n_qcrit) = SQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
          CALL Sij( velvec ,nwlt, tmp(:,1:2*dim), Smod, .TRUE. )
          u(:,n_qcrit) = 0.5_pr * ( u(:,n_qcrit) * u(:,n_qcrit) - Smod * Smod )
       END IF
       ! Calculate the Divergence of U
       IF( adaptDivU .GT. 0  .OR. saveDivU) THEN
          CALL c_diff_fast(velvec(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, nwlt,HIGH_ORDER, 10, dim, 1, dim)  !du/dx
          u(:,n_divu) = du(1,:,1)
          DO i = 2,dim
            u(:,n_divu) = du(i,:,i)
          END DO
       END IF
    END IF
  END SUBROUTINE bonusvars_vel

  SUBROUTINE bonusvars_spc(spcvec)   !4extra - this whole subroutine
    USE field
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: spcvec(nwlt,Nspecm) !species
    REAL (pr), DIMENSION(Nspecm,nwlt,dim) :: du, d2u
    INTEGER :: i
    INTEGER, PARAMETER :: meth=1

    IF( adaptGradY .GT. 0  .OR. saveGradY) THEN
       CALL c_diff_fast(spcvec(:,1:Nspecm), du(1:Nspecm,:,:), d2u(1:Nspecm,:,:), j_lev, nwlt,meth, 10, Nspecm, 1, Nspecm)  !dY/dx
       DO i=1,Nspecm
          u(:,n_gdy(i)) = SUM(du(i,:,:)**2,DIM=2) !|dY/dx_i*dY/dx_i|
       END DO
    END IF
  END SUBROUTINE bonusvars_spc

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  !
  SUBROUTINE compressible_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE variable_mapping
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
    REAL (pr) :: floor, tmp, tmpmax, tmpmin, tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL, SAVE :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE.
    IF( .NOT. use_default ) THEN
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
       DO ie=1,ne_local
          !IF(l_n_var_adapt(ie)) THEN
          !   ie_index = l_n_var_adapt_index(ie)
          IF( Scale_Meth == 1 ) THEN ! Use Linf scale
             !tmpmax=MAXVAL ( u_loc(1:nlocal,ie_index) )
             !tmpmin=MINVAL ( u_loc(1:nlocal,ie_index) )
             tmpmax=MAXVAL ( u_loc(1:nlocal,ie) )
             tmpmin=MINVAL ( u_loc(1:nlocal,ie) )
             CALL parallel_global_sum(REALMAXVAL=tmpmax)
             CALL parallel_global_sum(REALMINVAL=tmpmin)
             mean(ie)= 0.5_pr*(tmpmax+tmpmin)
          ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
             !tmpsum=SUM( u_loc(1:nlocal,ie_index) )
             tmpsum=SUM( u_loc(1:nlocal,ie) )
             tmpint=nlocal
             CALL parallel_global_sum(REAL=tmpsum)
             CALL parallel_global_sum(INTEGER=tmpint)
             mean(ie)= tmpsum/REAL(tmpint,pr)
          ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
             !tmpsum=SUM( u_loc(1:nlocal,ie_index)*dA )
             tmpsum=SUM( u_loc(1:nlocal,ie)*dA )
             CALL parallel_global_sum(REAL=tmpsum)
             mean(ie)= tmpsum/ sumdA_global
          END IF
          !END IF
       END DO
       DO ie=1,ne_local
         !IF(l_n_var_adapt(ie)) THEN
         !   ie_index = l_n_var_adapt_index(ie)
          IF( Scale_Meth == 1 ) THEN ! Use Linf scale
             !scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
             scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie) - mean(ie) ) )
             CALL parallel_global_sum( REALMAXVAL=scl(ie) )
          ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
             !scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )
             scl(ie)= SUM( (u_loc(1:nlocal,ie)-mean(ie))**2 )
             tmpint=nlocal
             CALL parallel_global_sum( REAL=scl(ie) )
             CALL parallel_global_sum(INTEGER=tmpint)
             scl(ie)=SQRT(scl(ie)/REAL(tmpint,pr))
          ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
             !scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
             scl(ie)= SUM( (u_loc(1:nlocal,ie)-mean(ie))**2*dA )
             CALL parallel_global_sum(REAL=scl(ie))
             scl(ie)=SQRT(scl(ie)/sumdA_global)
          ELSE
             PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
             PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
             PRINT *, 'Exiting ...'
             stop
          END IF
          !END IF
       END DO
       ! Fluctuating scales for momenta
       IF ( fluct_scales_vel .AND. saveReyAvgInt ) THEN
          DO i=1,dim
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(n_mom(i))= MAXVAL ( ABS( u_loc(1:nlocal,n_mom(i)) - u_loc(1:nlocal,n_mom_avg(i)) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(n_mom(i)) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(n_mom(i))= SUM( (u_loc(1:nlocal,n_mom(i))-u_loc(1:nlocal,n_mom_avg(i)) )**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(n_mom(i)) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(n_mom(i))=SQRT(scl(n_mom(i))/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(n_mom(i))= SUM( (u_loc(1:nlocal,n_mom(i))-u_loc(1:nlocal,n_mom_avg(i)) )**2*dA )
                CALL parallel_global_sum(REAL=scl(n_mom(i)))
                scl(n_mom(i))=SQRT(scl(n_mom(i))/sumdA_global)
             END IF
          END DO
       END IF

       !
       ! take appropriate vector norm over scl(1:dim)
       ! the vector norm method defaults to global Scale_Meth, but can be
       ! overridden by an optional input parameter: vel_vect_scale
       IF (adaptvelonly) THEN
          IF( vel_vect_scale == 1 ) THEN ! Use Linf scale
             scl(n_vel(1):n_vel(dim)) = MAXVAL(scl(n_vel(1):n_vel(dim)))
          ELSE IF ( vel_vect_scale == 2 ) THEN ! Use L2 scale
             scl(n_vel(1):n_vel(dim)) = SQRT(SUM(scl(n_vel(1):n_vel(dim))**2))
          ELSE IF ( vel_vect_scale == 3 ) THEN ! Use L2 scale using dA
             scl(n_vel(1):n_vel(dim)) = SQRT(SUM(scl(n_vel(1):n_vel(dim))**2))
          END IF
       END IF
       IF( vel_vect_scale == 1 ) THEN ! Use Linf scale
          scl(n_mom(1):n_mom(dim)) = MAXVAL(scl(n_mom(1):n_mom(dim)))
       ELSE IF ( vel_vect_scale == 2 ) THEN ! Use L2 scale
          scl(n_mom(1):n_mom(dim)) = SQRT(SUM(scl(n_mom(1):n_mom(dim))**2)) !now velocity vector length, rather than individual component
       ELSE IF ( vel_vect_scale == 3 ) THEN ! Use L2 scale using dA
          scl(n_mom(1):n_mom(dim)) = SQRT(SUM(scl(n_mom(1):n_mom(dim))**2)) !now velocity vector length, rather than individual component
       END IF

       ! Adapt variables only if adaptvar = 1
       IF ( adaptden .EQ. 1 ) scl(n_den) = 1.0_pr
       IF ( adaptmom .EQ. 1 ) THEN
          DO i = 1,dim
             scl(n_mom(i)) = 1.0_pr
             IF ( adaptvelonly ) scl(n_vel(i)) = 1.0_pr
          END DO
       END IF
       IF ( adapteng .EQ. 1 ) THEN
          scl(n_eng) = 1.0_pr
          if (adaptengonly) scl(n_eon) = 1.0_pr
       END IF
       IF ( adaptspc .EQ. 1 ) THEN
          DO i = 1,Nspecm
             scl(n_spc(i)) = 1.0_pr
             IF(adaptspconly) scl(n_son(i)) =  1.0_pr !T to adapt on mass fraction (Y) instead of volume fraction (rhoY)
          END DO
       END IF
       IF ( adaptprs .EQ. 1 ) THEN
         scl(n_prs ) = 1.0_pr !MAX(scl(n_prs ),1.0E-1_pr)
         IF (adaptdpdxonly) scl(n_dpdx) = 1.0_pr !MAX(scl(n_dpdx ),1.0E-1_pr)
       END IF
       IF ( adapttmp .EQ. 1 ) scl(n_temp) = 1.0_pr
       IF ( adaptMagVort .EQ. 1 ) scl(n_mvort) = 1.0_pr
       IF ( adaptComVort .EQ. 1 ) THEN
          IF(dim==2)scl(n_cvort(1)) = 1.0_pr
          IF(dim==3)scl(n_cvort(1:dim)) = 1.0_pr
       END IF
       IF ( adaptMagVel .EQ. 1 ) scl(n_mvel) = 1.0_pr
       IF ( adaptNormS .EQ. 1 ) scl(n_mods) = 1.0_pr
       IF ( adaptGradY .EQ. 1 ) THEN
          scl(n_gdy(1:Nspecm)) = 1.0_pr
       END IF
       IF ( adaptbuoy .EQ. 1 ) scl(n_buoy) = 1.0_pr

       !
       ! Print out new scl
       !
       DO ie=1,ne_local
          !IF(l_n_var_adapt(ie)) THEN
          !this is done if one of the variable is exactly zero inorder not to adapt to the noise
          IF(scl(ie) .le. floor) scl(ie)=1.0_pr
          scl(ie) = scaleCoeff(ie) * scl(ie)
          tmp = scl(ie)
          ! temporally filter scl
          IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
          scl_old(ie) = scl(ie)           !save scl for this time step
          IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
             WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )')  ie, scl(ie), scaleCoeff(ie)
             WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
          END IF
          !END IF
       END DO
       startup_init = .FALSE.
    END IF

    IF (par_rank.EQ.0) THEN
       WRITE(*,'("************************ SCALES **************************")')
       WRITE(*,*) 'name,             scl*sclCoef,  sclCoef,     mean,   adapt'
       DO ie=1,ne_local
          WRITE(*,'("***", A15, E12.5, E12.5, E12.5, L2"        ***")') u_variable_names(ie), scl(ie), scaleCoeff(ie), mean(ie), l_n_var_adapt(ie)
       END DO
       WRITE(*,'("**********************************************************")')
    END IF

  END SUBROUTINE compressible_scales
!--**********************************************************************
! compressible_cal_cfl calculates maximal cfl
! If Condition: CFL<cflmax<1 satisfies for logocal domain => satisfies for computational domain
! And vise versa
!--**********************************************************************
  SUBROUTINE compressible_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    LOGICAL ,                                 INTENT (INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
    INTEGER   :: i, l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt
    INTEGER, PARAMETER :: meth=1
    REAL (pr) :: maxMa, flor, npert, CFLtemp, dx_arr_min, h_arr_min
    REAL (pr) :: Re_visc, Re_spec, Re_thrm, Reg_visc, Reg_spec, Reg_thrm
    REAL (pr), DIMENSION (dim)          :: delxyz
    REAL (pr), DIMENSION (nwlt)         :: den_array, tmpArray, cv_field, nu, chi
    REAL (pr), DIMENSION (nwlt,3)       :: props
    REAL (pr), DIMENSION (nwlt,dim)     :: cfl_local, cfl_conv, cfl_acou
    REAL (pr), DIMENSION (nwlt,dim)     :: v_phys, v_comp, stretch, tmpArrayDim, dx_arr
    REAL (pr), DIMENSION (dim,nwlt)     :: h_arr
    REAL (pr), DIMENSION (nwlt,Nspec)   :: YAll
    REAL (pr), DIMENSION (dim,nwlt,dim) :: du, d2u
    use_default = .FALSE.
    flor = 1e-12_pr

    cfl_out = flor
    CALL get_all_local_h (h_arr)

    v_phys(:,:) = ulocal(:,n_mom(1:dim))/SPREAD(ulocal(:,n_den),DIM=2, NCOPIES=dim)
    CALL calc_mesh_stretching( v_comp, stretch, v_phys, MESH_STRETCHING_PHYS ) ! Calculate contravarient of momentum vector to align with local computational coordinates

    DO i=1,dim
      dx_arr(:,i) = h_arr(i,:)/stretch(:,i) ! dx_arr(:,i) = h_arr(i,:)/curvilinear_jacobian(:,1:dim,:). but inversing costs expensively, we just estimate
    END DO
    h_arr_min  = MINVAL(h_arr)
    dx_arr_min = MINVAL(dx_arr)
    CALL parallel_global_sum(REALMINVAL=h_arr_min)
    CALL parallel_global_sum(REALMINVAL=dx_arr_min)

    maxMa = MAXVAL(L2_norm(v_phys(:,:),2)/sound_prev(:) )  !??? is here v_phys?
    CALL parallel_global_sum(REALMAXVAL=maxMa)
! Transformed acoustic characteristics on the computational grid
    cfl_acou  = SPREAD(sound_prev,DIM=2,NCOPIES=dim)*dt/dx_arr
    cfl_conv  = ABS(v_phys(:,:))*dt/dx_arr(:,:)
    cfl_local = cfl_conv+cfl_acou
    ! DO i=1,dim
    !    cfl_conv(:,i)  = ABS(v_comp(:,i))*dt/h_arr(i,:)
    !    cfl_local(:,i) = cfl_conv(:,i)+cfl_acou(:,i)
    ! END DO
    CFLnonl = MAXVAL(cfl_local(:,:))
    CFLconv = MAXVAL(cfl_conv(:,:))
    CFLacou = MAXVAL(cfl_acou(:,:))
    CALL parallel_global_sum(REALMAXVAL=CFLnonl)
    CALL parallel_global_sum(REALMAXVAL=CFLconv)
    CALL parallel_global_sum(REALMAXVAL=CFLacou)
    CFLreport = CFLnonl
    ! Von Neumann analysis
    CALL fraction_avg3(props, mu_in, bD_in, kk_in/cp_in, YAll, U_LOCAL=ulocal) !YAll is calculated in it

    ! ERIC: and check kinevisc and division by density and cv, see below
    IF (kinevisc .GT. 0) THEN
      CALL buffkine (den_array(:), ulocal(:,n_den), ng)
      props(:,1) = props(:,1)*den_array(:)
    END IF
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
      CALL calc_temperature (tmpArray, ulocal, CALC_CV_PREV=.TRUE., CALC_YALL_PREV=.FALSE.)
      tmpArray = calc_nondim_sutherland_visc(tmpArray, nwlt, sutherland_const)
      props(:,1) = props(:,1)*tmpArray
      props(:,2) = props(:,2)*tmpArray
    END IF
    nu = props(:,1)/ulocal(:,n_den)
    chi= props(:,3)/ulocal(:,n_den)

    DO i=1,dim                                                    !??? is it right
       tmpArrayDim(:,i) = 2.0_pr*dt*stretch(:,i)**2/h_arr(i,:)**2 !??? is it righ
    END DO
    tmpArray = MAXVAL(2.0_pr*dt/dx_arr(:,:)**2,DIM=2)
    ! IF ( ANY( transform_dir(1:dim) .EQ. 1) ) THEN
    !   ! tmpArray     = 2.0_pr*dt*MAXVAL(( SUM(curvilinear_jacobian(:,1:dim,:)**2, DIM=1 ) )/(h_arr(:,:)**2),DIM=1)
    ! ELSE ! CFL = 2D*dt/h^2
    !   tmpArray     = 2.0_pr*dt*MAXVAL(1.0_pr/(h_arr(:,:)),DIM=1)**2 ! maxval relates to a size of a cell for each point
    ! END IF
    CFLvisc = MAXVAL(nu        *tmpArray)
    CFLspec = MAXVAL(props(:,2)*tmpArray)
    CFLthrm = MAXVAL(chi       *tmpArray)
    CALL parallel_global_sum(REALMAXVAL=CFLvisc)
    CALL parallel_global_sum(REALMAXVAL=CFLspec)
    CALL parallel_global_sum(REALMAXVAL=CFLthrm)

    tmpArray= MAXVAL(v_phys*dx_arr, DIM=2)
    Re_visc = MAXVAL(tmpArray/nu        )
    Re_spec = MAXVAL(tmpArray/props(:,2))
    Re_thrm = MAXVAL(tmpArray/chi       )
    CALL parallel_global_sum(REALMAXVAL=Re_visc)
    CALL parallel_global_sum(REALMAXVAL=Re_spec)
    CALL parallel_global_sum(REALMAXVAL=Re_thrm)

    CALL c_diff_fast(v_phys, du, d2u, j_lev, nwlt, meth, 10, dim, 1, dim)
    PRINT*,SHAPE(MAXVAL(du(:,:,:), DIM=3))
    PRINT*,SHAPE(MAXVAL(MAXVAL(du(:,:,:), DIM=3)*TRANSPOSE(dx_arr), DIM=1))
    tmpArray= MAXVAL(MAXVAL(du(:,:,:), DIM=3)*TRANSPOSE(dx_arr), DIM=1)
    Reg_visc = MAXVAL(tmpArray/nu        )
    Reg_spec = MAXVAL(tmpArray/props(:,2))
    Reg_thrm = MAXVAL(tmpArray/chi       )
    CALL parallel_global_sum(REALMAXVAL=Reg_visc)
    CALL parallel_global_sum(REALMAXVAL=Reg_spec)
    CALL parallel_global_sum(REALMAXVAL=Reg_thrm)


    CFLtemp = 0.0_pr
    IF (ComboIMEXRK) THEN
       IF (visccfl>0.0_pr) CFLtemp = MAX(CFLtemp,CFLvisc,CFLthrm,CFLspec)
       IF (CFLtemp .GT. imexcfl) THEN
          time_integration_method = TIME_INT_IMEX
       ELSE
          time_integration_method = TIME_INT_RK
       END IF
    END IF

    IF (time_integration_method == TIME_INT_RK .AND. NOT(ComboIMEXRK)) THEN
       IF (visccfl>0.0_pr) CFLreport = MAX(CFLreport,cflmax/ABS(visccfl)*MAX(CFLvisc,CFLthrm,CFLspec))
    END IF

    mynwlt_global = nwlt
    fullnwlt = PRODUCT(mxyz(1:dim))
    CALL parallel_global_sum (INTEGER=mynwlt_global)
    npert = REAL(mynwlt_global)
    DO i=1,dim
       npert = npert/REAL(mxyz(i)*2**(j_lev-1)+1-prd(i),pr) !nwlt/Nmax - compression
    END DO
    avgnwlt = mynwlt_global/par_size   ! average value of nwlt per processor
    maxnwlt = nwlt
    minnwlt = -nwlt
    CALL parallel_global_sum(INTEGERMAXVAL=maxnwlt)
    CALL parallel_global_sum(INTEGERMAXVAL=minnwlt)
    minnwlt=-minnwlt
    MAreport = maxMa
    IF (convcfl) THEN
       cfl_out = MAX(cfl_out, CFLconv)
    ELSE
       cfl_out = MAX(cfl_out, CFLreport)
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
       PRINT *, 'max Ma = ', maxMa,          '  cflmax  = ', cflmax
       PRINT *, 'CFL    = ', cfl_out,        '  CFLacou = ', CFLacou
       PRINT *, 'CFLconv= ', cflconv,        '  CFLnonl = ', CFLnonl
       PRINT *, 'CFLvisc= ', cflvisc,        '  CFLthrm = ', CFLthrm
       PRINT *, 'CFLspec= ', cflspec
       PRINT *, 'Re_visc= ', Re_visc,        '  Reg_visc= ', Reg_visc
       PRINT *, 'Re_spec= ', Re_spec,        '  Reg_spec= ', Reg_spec
       PRINT *, 'Re_thrm= ', Re_thrm,        '  Reg_thrm= ', Reg_thrm
       PRINT *, 'harrmin= ', h_arr_min,      '  dxarmin = ', dx_arr_min
       PRINT *, 'it     = ', it,             '  t       = ', t
       PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt
       PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
       PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
       PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
       PRINT *, 'n_mvec = ', fullnwlt,       '  n%      = ', npert
       PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
       PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
       PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
       PRINT *, '**********************************************************'

    END IF

    IF(debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug compressible_cal_cfl'
      CALL PRINT_MINMAX_ARRAY(sound_prev, 'sound_prev in cal_cfl', minsos, maxsos)  ! minsos, maxsos are calculated
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug compressible_cal_cfl'
    END IF
  END SUBROUTINE compressible_cal_cfl

  SUBROUTINE  compressible_pre_process
    USE field
    IMPLICIT NONE
    INTEGER :: i, l, ie, shift
    CHARACTER(LEN=8):: numstrng
    CHARACTER(LEN=100):: commandstrng
    REAL (pr), DIMENSION(nwlt,Nspec) :: YAll
    REAL (pr), DIMENSION(nwlt) :: cv_m, R_m

    IF (boundY .AND. Nspec>1 ) THEN
       DO i=1,nwlt
          u(i,n_spc(1)) = MIN(MAX(u(i,n_spc(1)),0.0_pr),u(i,n_den))
       END DO
       DO l=2,Nspecm
          DO i=1,nwlt
             u(i,n_spc(l)) = MIN(MAX(u(i,n_spc(l)),0.0_pr),u(i,n_den)-SUM(u(i,n_spc(1):n_spc(l-1))))
          END DO
       END DO
    END IF
    ! IF(par_rank.EQ.0)print*, 'compressible_pre_process'
    !===========================================================================
    CALL reallocate_scalar (pressure_prev, nwlt)
    CALL reallocate_scalar (rho_mix,       nwlt)
    CALL reallocate_scalar (sound_prev,    nwlt)
    CALL reallocate_scalar (R_gas_prev,    nwlt)
    CALL reallocate_scalar (Cv_mix_prev,   nwlt)
    CALL reallocate_scalar (Temp_prev,     nwlt)
    CALL reallocate_vector (YAll_prev,     nwlt, Nspec)
    CALL reallocate_vector (rho_prev,      nwlt, Nspec)
    CALL reallocate_scalar (pressure_p, nwlt)
    CALL reallocate_scalar (R_gas_p,    nwlt)
    CALL reallocate_scalar (Cv_mix_p,   nwlt)
    CALL reallocate_scalar (Temp_p,     nwlt)
    CALL reallocate_vector (YAll_p,     nwlt, Nspec)
    CALL reallocate_vector (rho_p,      nwlt, Nspec)

    IF (IC_loop.EQ..FALSE.) THEN
      CALL calc_temperature(Temp_prev, u, CALC_CV_PREV=.TRUE., CALC_YALL_PREV=.TRUE.)
      CALL calc_pressure   (u(:,n_prs ), u, CALC_YALL=.FALSE.)
      sound_prev    = calc_sound (u, nwlt, ne)

      IF(debug_eq_compr) THEN
        IF (par_rank.EQ.0) PRINT*,'<><><> debug compressible_pre_process'
        CALL PRINT_MINMAX_ARRAY_2D_ANY (u,'pre_all u:',10)
        CALL PRINT_MINMAX_ARRAY (Temp_prev,'Temp_prev_pre_proc')
        CALL PRINT_MINMAX_ARRAY (pressure_prev,'pressure_pre_proc')
        CALL PRINT_MINMAX_ARRAY (sound_prev,'sound_pre_proc')
        IF (par_rank.EQ.0) PRINT*,'<><><> END debug compressible_pre_process'
      END IF
    END IF

  END SUBROUTINE compressible_pre_process

  SUBROUTINE  compressible_post_process
    USE field
    IMPLICIT NONE
  END SUBROUTINE compressible_post_process


  !
  ! calculate any additional variables
  ! here u is a new variable after integration
  ! arg
  ! flag  - 0 CALLedwhile adapting to IC, 1 - CALLed in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE compressible_additional_vars( t_local, flag )
    USE field
    USE variable_mapping
    IMPLICIT NONE

    REAL(pr), INTENT (IN) ::  t_local
    INTEGER , INTENT (IN) :: flag ! 0- CALLed during adaption to IC, 1 CALLed during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm)) :: du, d2u
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    REAL (pr), DIMENSION(nwlt,Nspec) :: YAll
    INTEGER, PARAMETER :: meth=1
    CHARACTER(LEN=8):: numstrng
    REAL (pr) :: exp_avg
    LOGICAL, SAVE:: first_CALL=.TRUE.

    ! Reynolds averaged vars
    ! Integarated
    IF (saveReyAvgInt ) THEN
      IF( restart_ReyAvg .AND. first_CALL ) THEN
        u(:,n_den_avg) = u(:,n_den)
        DO i = 1,dim
          u(:,n_mom_avg(i)) = u(:,n_mom(i))
        END DO
        u(:,n_eng_avg) = u(:,n_eng)
        DO i=1,Nspecm
          u(:,n_spc_avg(i)) = u(:,n_spc(i))
        END DO
      END IF
      u(:,n_den_avg) = ( ABS( t_local - avg_timestart  ) * u(:,n_den_avg) + dt * u(:,n_den) ) / ( ABS( t_local - avg_timestart  ) + dt)
      DO i = 1,dim
        u(:,n_mom_avg(i)) = ( ABS(  t_local - avg_timestart  ) * u(:,n_mom_avg(i)) + dt * u(:,n_mom(i)) ) / ( ABS( t_local - avg_timestart  ) + dt)
      END DO
      u(:,n_eng_avg) = ( ABS(  t_local - avg_timestart  ) * u(:,n_eng_avg) + dt * u(:,n_eng) ) / ( ABS( t_local - avg_timestart  ) + dt)
      DO i=1,Nspecm
        u(:,n_spc_avg(i)) = ( ABS( t_local - avg_timestart  ) * u(:,n_spc_avg(i)) + dt * u(:,n_spc(i)) ) / ( ABS( t_local - avg_timestart  ) + dt)
      END DO
    END IF !saveReyAvgInt
!===============================================================================


    IF (IC_loop.EQ..FALSE.) THEN

      CALL calc_temperature(Temp_prev, u, CALC_CV_PREV=.TRUE., CALC_YALL_PREV=.TRUE.)! T, YAll_prev, Cv_mix_prev are calculated in it   !Temperature =(E_tot-0.5rho v^2)/(rho cv_m)
      CALL calc_pressure (u(:,n_prs), u, CALC_YALL=.FALSE.)  ! new pressure value

      IF (adaptdpdxonly) THEN
        CALL c_diff_fast(u(:,n_prs), du, d2u, j_lev, nwlt, meth, 10, 1, 1, 1)
        u(:,n_dpdx) = L2_norm(du(1,:,:), 2)
      END IF
    END IF
    IF (adapttmp .GT. 0 .OR. savetmp) u(:,n_temp) = Temp_prev
    IF (adaptmom  .GT. 0 .AND.  adaptvelonly ) THEN
       DO i=1,dim
          u(:,n_vel(i)) = u(:,n_mom(i))/u(:,n_den)
       END DO
    END IF
    IF (adapteng  .GT. 0 .AND.  adaptengonly ) THEN
       u(:,n_eon) = u(:,n_eng)/u(:,n_den) !specific energy
    END IF

    IF (adaptspc  .GT. 0 .AND. adaptspconly .AND. Nspec>1 ) THEN
      u(:,n_son(1):n_son(Nspecm)) = YAll_prev(:,1:Nspecm)
    END IF

    IF ( adaptbuoy .GT. 0 .OR. savebuoys ) THEN
       u(:,n_buoy) = u(:,n_prs)
    END IF
    IF( adaptMagVort .GT. 0  .OR. saveMagVort &
        .OR. adaptComVort .GT. 0  .OR. saveComVort &
        .OR. adaptMagVel .GT. 0  .OR. saveMagVel &
        .OR. adaptNormS .GT. 0  .OR. saveNormS &
        .OR. saveQCrit &
        .OR. adaptDivU .GT. 0  .OR. saveDivU ) THEN

       DO i=1,dim
          du(1,:,i) = u(:,n_mom(i))/u(:,n_den)
       END DO
       CALL bonusvars_vel(du(1,:,1:dim))  ! u(:,n_mvort), u(:,n_cvort(4-i)), u(:,n_mvel), u(:,n_qcrit), u(:,n_divu)  are calculated
    END IF
    IF( ( adaptGradY .GT. 0  .OR. saveGradY ) .AND. Nspec>1 ) THEN
          du(1,:,:) = YAll_prev(:,1:Nspecm)
       CALL bonusvars_spc(du(1,:,1:Nspecm))  ! u(:,n_gdy(i))= |dY/dx_i*dY/dx_i| is calculated
    END IF
    ! IF (bonusCFL) THEN   !--Updating cfl
    !    CFLvort = MAXVAL(u(:,n_mvort))*dt
    !    CFLmods = MAXVAL(u(:,n_mods ))*dt
    !    CALL parallel_global_sum(REALMAXVAL=CFLvort)
    !    CALL parallel_global_sum(REALMAXVAL=CFLmods)
    !    cfl = MAX(cfl,CFLvort,CFLmods)
    !    IF (cfl>cflmax) THEN !--Limit time step
    !       IF (par_rank.EQ.0) PRINT *,'WARNING: dt being limited by cfl>cflmax: dt, dt_new',dt , MIN(dt * cflmax/cfl,dt_original)
    !       dt = MIN(dtmax,dt * cflmax/cfl,dt_original)
    !       cfl = cflmax
    !       dt_changed = .TRUE.
    !    ELSE IF( dt_changed .AND. t-t_begin<=t_adapt) THEN
    !       dt = MIN(dt, dt_original, dt * cflmax/cfl)
    !       !IF (par_rank.EQ.0) PRINT *, 'dt is increased toward original: dt=',dt
    !       IF (it>0) dt_changed = .FALSE.
    !       IF( dt < dt_original) dt_changed = .TRUE.
    !    END IF
    ! END IF
    ! CALL PRINT_MINMAX_ARRAY_FACE (u, 'u_addit:', n_var)
    ! IF (t-t_begin>2.0_pr) t_adapt = 10.0E+10_pr  !!!turn off t_adapt  !!!!!
    first_CALL = .FALSE.
    IF (debug_eq_compr.EQ..TRUE.) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug compressible_additional_vars'
      CALL PRINT_MINMAX_ARRAY_FACE (u,'addit_vel',n_var)
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug compressible_additional_vars'
    END IF
  END SUBROUTINE compressible_additional_vars





  ! FUNCTION FPressure_Linear_Liquid_For_Iterative(X1, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
  !   IMPLICIT NONE
  !   REAL (pr)     :: F, X1, inv_rho_liq, inv_rho_liqm
  !   INTEGER       :: l
  !   INTEGER,   INTENT(IN)         :: ind, ne_local, nlocal, n_spec
  !   REAL (pr), DIMENSION (Nspec)  :: Bt
  !   REAL (pr), DIMENSION (nlocal) :: props !R
  !   REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
  !   REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
  !   REAL (pr), DIMENSION (nlocal,Nspec   ),    INTENT(IN):: YAll
  !
  !   F = 0.0_pr
  !   STOP
  !   ! inv_rho_liq = 0.0_pr
  !   ! IF (case_component.NE.3) THEN
  !   !   DO l = Ngas+1, Nspec
  !   !     inv_rho_liq = inv_rho_liq + YAll(ind,l)/(rho_in(l)+F_hydra*(1.0_pr/C_sound_in(l))**2*(X1-1.0_pr) &
  !   !               -F_alpha*rho_in(l)*alpha_v_in(l)*(VelTemp(ind,dim+1)-1))
  !   !     IF (l.EQ.Nspecm.AND.case_component.EQ.2) inv_rho_liqm = inv_rho_liq
  !   !   END DO
  !   ! END IF
  !   !
  !   ! IF (case_component.NE.2) THEN
  !   !   F = F_heat*VelTemp(ind,dim+1)*props(ind)/(dens_ratio_l/ulocal(ind,n_den) - inv_rho_liq)
  !   ! ELSE
  !   !   F = (C_sound_in(Nspec)**2/F_hydra)*(YAll(ind,Nspec)+inv_rho_liqm-(dens_ratio_l/ulocal(ind,n_den))*(rho_in(Nspec)+F_hydra*(1.0_pr/C_sound_in(Nspec))**2*(X1-1.0_pr) &
  !   !             -F_alpha*rho_in(Nspec)*alpha_v_in(Nspec)*(VelTemp(ind,dim+1)-1)) )
  !   ! END IF
  !
  ! END FUNCTION FPressure_Linear_Liquid_For_Iterative
  ! FUNCTION IterativeMethod(X_guess, Fun, props, ulocal, VelTemp, YAll, nlocal, ne_local, eps) RESULT(X_new)
  !   IMPLICIT NONE
  !   INTEGER   :: i,ne_local, nlocal,iter
  !   REAL (pr) :: eps, X_old
  !   REAL (pr), DIMENSION (nlocal) :: X_guess, X_new
  !   REAL (pr), DIMENSION (nlocal) :: props !cp,R,nothing
  !   REAL (pr), DIMENSION (nlocal,dim+1) :: VelTemp
  !   REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
  !   REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
  !
  !   INTERFACE
  !     FUNCTION Fun (X1, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
  !       USE wlt_vars
  !       USE precision
  !       IMPLICIT NONE
  !       INTEGER       :: ne_local, nlocal,n_spec, ind
  !       REAL (pr)     :: F, X1
  !       REAL (pr), DIMENSION (nlocal) :: props !R
  !       REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
  !       REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
  !       REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
  !       END FUNCTION Fun
  !   END INTERFACE
  !
  !   ! print*,'X=',X
  !   ! print*,'end X, nlocal=',nlocal
  !   PRINT*,'CORRECT iterative function'
  !   STOP
  !
  !     DO i = 1, nlocal
  !       iter = 0
  !       X_old = X_guess(i)
  !       X_new(i) = Fun(X_old, i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
  !       DO WHILE(ABS(X_new(i) - X_old)>tol_EOS)
  !         X_old = X_new(i)
  !         !print*, 'prVTY:',props(i), VelTemp(i,:),YAll(i,:)
  !         X_new(i) = Fun(X_old, i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
  !         iter = iter + 1
  !         ! print*, i, iter, X(i), IterativeMethod(i)
  !       END DO
  !
  !     END DO
  ! END FUNCTION IterativeMethod





END MODULE equations_compressible
