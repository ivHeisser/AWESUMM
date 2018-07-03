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
  ! USE equations_compressible_vars


  ! Variable indices
  INTEGER,              PROTECTED :: &
    n_den   = 0, &  ! Density
    n_eng   = 0, &  ! Energy
    n_eon   = 0, &  ! Specific Energy
    n_prs   = 0, &  ! Pressure
    !n_dpdx  = 0, &  ! dp/dx
    n_buoy  = 0, &  ! Buoyancy
    n_temp  = 0, &  ! Temperature
    n_mvort = 0, &  ! Magnitude of vorticity
    n_mvel  = 0, &  ! Magnitude of velocity
    n_mods  = 0, &  ! Modulus of strain rate
    n_qcrit = 0, &  ! Q-criterion (vortex visualizatin)
    n_divu  = 0     ! Divergence of velocity
  INTEGER, ALLOCATABLE, PROTECTED :: &
    n_mom(:),  &     ! Momentum vector
    n_spc(:),  &     ! Species mass fraction array
    n_son(:),  &     ! Species fraction array ( rho * phi / rho )
    n_vel(:),  &     ! Velocity
    n_cvort(:),&     ! Components of vorticity
    n_gdy(:)         ! Gradient of species fraction
  INTEGER :: Nspec! Nspec - number of species,
  INTEGER,             PROTECTED :: &
    Nspecm = 0,  &       ! Nspecm - number of species arrays (Nspec - 1),
    Ngas   = 0,  &       ! Ngas - number of gas components,
    Nliq   = 0           ! Nliq=Nspec-Ngas - number of liquid components

  INTEGER,              PROTECTED :: &
    n_den_avg   = 0, &  ! Density
    n_eng_avg   = 0     ! Energy
  INTEGER, ALLOCATABLE, PROTECTED :: &
    n_mom_avg(:), &     ! Momentum vector
    n_spc_avg(:)        ! Species mass fraction array

  ! Public variables

  ! Properties
  REAL (pr), ALLOCATABLE, DIMENSION(:), PROTECTED :: mu_in, kk_in, cp_in, cv_in, R_in, MW_in, gamm, C_sound_in
  REAL (pr), ALLOCATABLE, DIMENSION(:), PROTECTED :: bD_in, gr_in, rho_in, p0_in, alpha_v_in, T_in
  REAL (pr), ALLOCATABLE, DIMENSION(:), PROTECTED :: Re_in, Ec_cp_in, Ec_cv_in, Ec_R_in, Sc_in, Pr_in, Ma_in, Fr_in
  REAL (pr), ALLOCATABLE, DIMENSION(:), PROTECTED :: Z_rho, Z_P, Z_T, dens_ratio
  REAL (pr), ALLOCATABLE, DIMENSION(:), PROTECTED :: S_l1!, S_l2, S_g1, S_g2! Factors in the sound formula
  REAL (pr), ALLOCATABLE, DIMENSION(:) :: pressure_prev
  INTEGER,   ALLOCATABLE, DIMENSION(:), PROTECTED :: spc_name, spc_phase
  REAL (pr)  :: Re, Fr, Ma, Eu, Ec_cp, Ec_cv, Ec_R
  REAL (pr)  :: p0, T0, grav_coeff
  REAL (pr)  :: tol_EOS
  INTEGER    :: max_iter_EOS                    ! max iteration for solving pressure equation
  INTEGER    :: dominant_spc = 1              ! which species is dominant. default first species and first liquid if both exists
  LOGICAL, PROTECTED   :: NS !=.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL, PROTECTED   :: NSdiag !=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL, PROTECTED   :: GRAV !=.TRUE. ! if GRAV=.TRUE. - include gravit

  CHARACTER(LEN=20),ALLOCATABLE,DIMENSION(:), PROTECTED:: spc_full_name
  INTEGER              :: case_component
  ! Private variables
  REAL (pr), PRIVATE :: MAreport, CFLreport, CFLnonl, CFLconv, CFLacou, CFLbffv, CFLbfft, CFLbffs, CFLvisc, CFLthrm, CFLspec, CFLvort, CFLmods, maxsos, minsos  ! ERIC: why are these global in the module?
  !REAL (pr), PRIVATE :: peakchange
  !REAL (pr), PRIVATE :: Pint, gammR, Y_Xhalf
  !REAL (pr), ALLOCATABLE, DIMENSION (:), PRIVATE :: YR
  INTEGER, PRIVATE :: methpd
  !LOGICAL, PRIVATE :: evolBC  ! ERIC: is this appropriate to include anymore?
  INTEGER, PRIVATE :: dervFlux
  LOGICAL, PRIVATE :: ComboIMEXRK
  LOGICAL, PRIVATE :: boundY, splitFBpress, stepsplit
  REAL (pr), PRIVATE :: visccfl, imexcfl
  LOGICAL, PRIVATE :: convcfl, bonusCFL

  INTEGER, PRIVATE :: kinevisc

  INTEGER, PRIVATE :: viscmodel = 0 ! possibly combine with kinevisc
  INTEGER, PARAMETER, PRIVATE :: &
    viscmodel_const = 0, & ! Constant viscosity
    viscmodel_sutherland = 1    ! Sutherland's law

  REAL (pr), PRIVATE :: sutherland_const  ! Sutherland temperature

  !LOGICAL, PRIVATE :: adaptAt

  ! Variables control
  INTEGER, PRIVATE :: adaptMagVort = 0, adaptComVort = 0, adaptMagVel = 0, adaptNormS = 0, adaptGradY = 0, adaptbuoy = 0
  INTEGER, PRIVATE :: adaptden = 0, adaptmom = 0, adapteng = 0, adaptspc = 0, adaptprs = 0, adapttmp = 0
  INTEGER, PRIVATE :: adaptDivU = 0
  LOGICAL, PRIVATE :: adaptvelonly = .FALSE., adaptspconly = .FALSE., adaptengonly = .FALSE.
  REAL (pr), PRIVATE :: magVortScale=1.0_pr, comVortScale=1.0_pr, magVelScale=1.0_pr, normSScale=1.0_pr, gradYScale=1.0_pr, buoyScale=1.0_pr
  REAL (pr), PRIVATE :: denScale=1.0_pr, momScale=1.0_pr, engScale=1.0_pr, specScale=1.0_pr, prsScale=1.0_pr, tempScale=1.0_pr
  REAL (pr), PRIVATE :: divUScale=1.0_pr
  LOGICAL, PRIVATE :: saveMagVort = .FALSE., saveComVort = .FALSE., saveMagVel = .FALSE., saveNormS = .FALSE., saveGradY = .FALSE., savebuoys = .FALSE., savetmp = .FALSE.  !!!!
  LOGICAL, PRIVATE :: saveQCrit = .FALSE., saveDivU = .FALSE.
  LOGICAL, PRIVATE :: saveReyAvgInt = .FALSE.   ! Save Reynolds averaged integrated variables
  INTEGER, PRIVATE :: vel_vect_scale = 0        ! Scale for the velocity vector, defaults to the main scale selection

  REAL (pr), PRIVATE :: avg_timestart = 0.0_pr
  LOGICAL, PRIVATE   :: restart_ReyAvg = .FALSE., fluct_scales_vel = .FALSE.



  ! TYPE SPC_PROPERTIES
  !  INTEGER  :: i,phase
  !  REAL(pr) :: cv,cp,R
  !  REAL(pr) :: D,kappa,nu
  !  REAL(pr) :: C_sound
  ! END TYPE SPC_PROPERTIES

INTERFACE
     ! Helper function to calculate the pressure from integrated variables
    MODULE FUNCTION calc_pressure (props, VelT, YAll, ulocal, nlocal, ne_local ) RESULT(pressure)
       IMPLICIT NONE
       INTEGER, INTENT(IN)                    :: nlocal, ne_local
       REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
       REAL (pr)  :: pressure (nlocal)
       REAL (pr), DIMENSION (nlocal) :: props !cp,R,nothing
       REAL (pr), DIMENSION (nlocal,dim+1) :: VelT
       REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
    END FUNCTION
    MODULE FUNCTION calc_pressure_drhs (props, props_prev, VelT, VelT_prev, YAll, YAll_prev, ulocal, ulocal_prev, nlocal, ne_local, flag) RESULT(pressure_p)
       IMPLICIT NONE
       INTEGER, INTENT(IN) :: nlocal, ne_local
       REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN)::ulocal,ulocal_prev
       REAL (pr), DIMENSION (nlocal) :: pressure_p
       REAL (pr), DIMENSION (nlocal) :: props,props_prev
       REAL (pr), DIMENSION (nlocal,dim+1) :: VelT, VelT_prev
       REAL (pr), DIMENSION (nlocal,Nspec) :: YAll, YAll_prev
       INTEGER                             :: flag ! 0 - full derivative, 1 - rho*v_i, 2 - rho*e
    END FUNCTION

    MODULE FUNCTION calc_sound (ulocal, nlocal, ne_local) RESULT(sound)
      IMPLICIT NONE
      INTEGER                       :: nlocal, ne_local, l
      REAL (pr), DIMENSION (nlocal)               :: sound
      REAL (pr), DIMENSION (nlocal,ne_local),INTENT(IN) :: ulocal
      REAL (pr), DIMENSION (nlocal,2) :: props_t !cp,cv
      REAL (pr), DIMENSION (nlocal,Nspec) :: YAll, rho
      REAL (pr), DIMENSION (nlocal)       :: a, b, gam, temp
      LOGICAL:: use_default
    END FUNCTION
END INTERFACE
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
    calc_sound, &
    calc_temperature, &
    calc_pressure, &
    calc_pressure_drhs, &
    calc_dynamic_viscosity, &
    set_body_force, &
    set_thermo_props, &
    set_dynamic_viscosity, &
    set_conductivity, &
    set_diffusivity, &
    fraction_avg1_Ngas_only, &
    fraction_avg1_YAll_1D_Array_u, &
    fraction_avg1, &
    fraction_avg2, &
    fraction_avg3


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
    CALL input_integer ('adaptprs',adaptprs,'stop',         'adapt on pressure: 0 - off, 1 - const scale, 2 - dynamic scale')
    CALL input_real    ('prsScale',prsScale,'stop',         '   prsScale: scale/coefficient for pressure')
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
    CALL input_integer    ('max_iter_EOS',max_iter_EOS,'stop','   max_iter_EOS: max_iter_EOS of Newton algorithm for defining pressure (from EOS)')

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
    IF ( adaptMagVel .LT. 0 .OR. adapttmp .GT. 2 )  fail = .TRUE.
    IF ( adaptNormS .LT. 0 .OR. adapttmp .GT. 2 )   fail = .TRUE.
    IF ( adaptGradY .LT. 0 .OR. adapttmp .GT. 2 )   fail = .TRUE.
    IF ( adaptbuoy .LT. 0 .OR. adapttmp .GT. 2 )    fail = .TRUE.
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

      IF (par_rank.EQ.0) THEN
        PRINT * ,''
         PRINT *, '******************* Setting up PDE ******************'
         PRINT * ,'            USING COMPRESSIBLE EQUATIONS             '
         PRINT *, '*****************************************************'
      END IF

      ! Integrated compressible flow variables

      ! Density
      CALL register_var( 'Density_rho  ',  integrated=.TRUE.,  adapt=(/adaptden.GT.0,adaptden.GT.0/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "Density_rho:",' adapt=',adaptden.GT.0,' interpolate=', .TRUE.,' saved=', .TRUE.
      ! Velocity
      tmp_adapt = (adaptmom .GT. 0) .AND. .NOT. adaptvelonly
      CALL register_var( 'X_Momentum  ',  integrated=.TRUE.,  adapt=(/tmp_adapt, tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum  ',  integrated=.TRUE.,  adapt=(/tmp_adapt, tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum  ',  integrated=.TRUE.,  adapt=(/tmp_adapt, tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "Momentum:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.
      ! Energy
      tmp_adapt = (adapteng.GT. 0) .AND. .NOT. adaptengonly
      CALL register_var( 'E_Total  ',  integrated=.TRUE.,  adapt=(/tmp_adapt,tmp_adapt/),    interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "E_Total:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.
      ! Species
      IF (Nspec>1) THEN
        tmp_adapt = (adaptspc.GT.0) .AND. .NOT. adaptspconly
        DO l=1,Nspecm
            WRITE (specnum,'(I8)') l
            WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
            CALL register_var( specname,  integrated=.TRUE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
                exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
        END DO
        IF (par_rank.EQ.0) PRINT *, "Species_Scalar_:",' adapt=',tmp_adapt,' interpolate=', .TRUE.,' saved=', .TRUE.
      END IF
      ! Reynolds Averaged integrated variables
      IF (saveReyAvgInt ) THEN
        ! Density
        CALL register_var( 'Density_rho_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
              exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

        ! Velocity
        CALL register_var( 'X_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

        ! Energy
        CALL register_var( 'E_Total_AVG  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),    interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

        ! Species
        IF (Nspec>1) THEN
          DO l=1,Nspecm
              WRITE (specnum,'(I8)') l
              WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_AVG  '
              CALL register_var( specname,  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &
                  exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
          END DO
      END IF


      END IF


      ! Pressure
      CALL register_var( 'Pressure  ', integrated=.FALSE.,  adapt=(/adaptprs.GT.0,adaptprs.GT.0/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      IF (par_rank.EQ.0) PRINT *, "Pressure:",' adapt=',adaptprs.GT.0,' interpolate=', .TRUE.,' saved=', .TRUE.

      ! Additional Variables

      ! Temperature
      IF (adapttmp .GT. 0 .OR. savetmp) THEN
        CALL register_var( 'Temperature ',       integrated=.FALSE.,  adapt=(/adapttmp.GT.0,adapttmp.GT.0/),   interpolate=(/savetmp,savetmp/), &
            exact=(/.FALSE.,.FALSE./),   saved=savetmp, req_restart=.FALSE. )
      END IF
      IF (par_rank.EQ.0) PRINT *, "Temperature:",' adapt=',adapttmp.GT.0,' interpolate=', savetmp,' saved=', savetmp
      ! Velocity
      IF ( adaptmom .GT. 0 .AND. adaptvelonly ) THEN
        CALL register_var( 'X_Velocity  ', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        IF( dim .GE. 2) CALL register_var( 'Y_Velocity  ', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),&
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        IF( dim .GE. 3) CALL register_var( 'Z_Velocity  ', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "Velocity:",' adapt=',.TRUE.,' interpolate=', .TRUE.,' saved=', .TRUE.
      END IF

      ! Specific Total Energy
      IF ( adapteng .GT. 0 .AND. adaptengonly ) THEN
        CALL register_var( 'Spec_Energy', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "Spec_Energy:",' adapt=',.TRUE.,' interpolate=',.TRUE.,' saved=',.TRUE.
      END IF

      ! Species mass fraction
      IF ( adaptspc .GT. 0 .AND. adaptspconly .AND. Nspec > 1) THEN
        DO l=1,Nspecm
          WRITE (specnum,'(I8)') l
          WRITE (specname, u_variable_names_fmt) TRIM('Mass_Frac_'//ADJUSTL(TRIM(specnum)))//'  '
          CALL register_var( specname,       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./), &
              exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
        END DO
        IF (par_rank.EQ.0) PRINT *, "Mass_Frac:",' adapt=',.TRUE.,' interpolate=',.TRUE.,' saved=',.TRUE.
      END IF

      ! Magnitude of Vorticity
      IF( adaptMagVort .GT. 0 .or. saveMagVort ) THEN
        CALL register_var( 'MagVort  ',  integrated=.FALSE.,  adapt=(/adaptMagVort .GT. 0,adaptMagVort .GT. 0/),   interpolate=(/saveMagVort,saveMagVort/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveMagVort, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "MagVort:",' adapt=',adaptMagVort,' interpolate=', saveMagVort,' saved=', saveMagVort
      END IF

      ! Components of Vorticity
      IF( (adaptComVort .GT. 0 .or. saveComVort) .AND. dim==2 ) THEN
        CALL register_var( 'ComVort  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveComVort, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "ComVort:",' adapt=',adaptComVort,' interpolate=', saveComVort,' saved=', saveComVort
      END IF
      IF( (adaptComVort .GT. 0 .or. saveComVort) .AND. dim==3 ) THEN
        CALL register_var( 'ComVort_1  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveComVort, req_restart=.FALSE. )
        CALL register_var( 'ComVort_2  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveComVort, req_restart=.FALSE. )
        CALL register_var( 'ComVort_3  ',  integrated=.FALSE.,  adapt=(/adaptComVort.GT.0,adaptComVort.GT.0/),   interpolate=(/saveComVort,saveComVort/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveComVort, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "ComVort:",' adapt=',adaptComVort,' interpolate=', saveComVort,' saved=', saveComVort
      END IF

      ! Magnitude of velocity
      IF( adaptMagVel .GT. 0  .OR. saveMagVel  ) THEN
        CALL register_var( 'MagVel  ',       integrated=.FALSE.,  adapt=(/adaptMagVel.GT.0,adaptMagVel.GT.0/),   interpolate=(/saveMagVel,saveMagVel/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveMagVel, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "MagVel:",' adapt=',adaptMagVel,' interpolate=', saveMagVel,' saved=', saveMagVel
      END IF

      ! Norm of the strain rate tensor
      IF( adaptNormS .GT. 0 .OR. saveNormS   ) THEN
        CALL register_var( 'NormS  ',       integrated=.FALSE.,  adapt=(/adaptNormS .GT. 0,adaptNormS .GT. 0/),   interpolate=(/saveNormS,saveNormS/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveNormS, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "NormS:",' adapt=',adaptNormS,' interpolate=', saveNormS,' saved=', saveNormS
      END IF

      ! Buoyancy
      IF ( adaptbuoy .GT. 0 .OR. savebuoys) THEN
        CALL register_var( 'Buoyancy ',       integrated=.FALSE.,  adapt=(/adaptbuoy.NE. 0,adaptbuoy.NE. 0/),   interpolate=(/savebuoys,savebuoys/), &
            exact=(/.FALSE.,.FALSE./),   saved=savebuoys, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "Buoyancy:",' adapt=',adaptbuoy,' interpolate=', savebuoys,' saved=', savebuoys
      END IF

      ! Gradient of the species fraction
      IF( adaptGradY .GT. 0 .OR. saveGradY   ) THEN
        IF (Nspec>1) THEN
            DO l=1,Nspecm
              WRITE (specnum,'(I8)') l
              WRITE (specname, u_variable_names_fmt) TRIM('GradY_'//ADJUSTL(TRIM(specnum)))//'  '
              CALL register_var( specname,       integrated=.FALSE.,  adapt=(/adaptGradY.GT.0,adaptGradY.GT.0/), interpolate=(/saveGradY,saveGradY/), &
                  exact=(/.FALSE.,.FALSE./),   saved=saveGradY, req_restart=.FALSE. )
            END DO
            IF (par_rank.EQ.0) PRINT *, "GradY:",' adapt=',adaptGradY,' interpolate=', saveGradY,' saved=', saveGradY
        END IF
      END IF

      ! Q-criterion
      IF( saveQCrit   ) THEN
        CALL register_var( 'QCriterion  ',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/saveQCrit,saveQCrit/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveQCrit, req_restart=.FALSE. )
        IF (par_rank.EQ.0) PRINT *, "QCriterion:",' adapt=',.FALSE.,' interpolate=', saveQCrit,' saved=', saveQCrit
      END IF

      ! Q-criterion
      IF( adaptDivU .GT. 0 .OR. saveDivU   ) THEN
        CALL register_var( 'UDivergence  ',       integrated=.FALSE.,  adapt=(/adaptDivU .GT. 0,adaptDivU .GT. 0/),   interpolate=(/saveDivU,saveDivU/), &
            exact=(/.FALSE.,.FALSE./),   saved=saveDivU, req_restart=.FALSE. )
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
      print *, "index_Species_Scalar_1 :",get_index('Species_Scalar_1  ')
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
          print *, "n_spc=",n_spc(i)!,specname,i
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
          n_spc_avg(l) = get_index(specname)
        END DO
      END IF


      ! Additional variables
      n_prs = get_index('Pressure')
      IF (adaptprs .GT. 0) scaleCoeff(n_prs)              = prsScale

      ! Temperature
      n_temp = get_index('Temperature')
      IF (adapttmp .GT. 0) scaleCoeff(n_temp)                = tempScale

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
        scaleCoeff(n_son(1):n_son(Nspecm))            = specScale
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

      IF (par_rank.EQ.0) THEN
         PRINT *, '*******************Variable Names*******************'
         DO i = 1,n_var
            WRITE (*, u_variable_names_fmt) u_variable_names(i)
         END DO
         PRINT *, '****************************************************'
      END IF

  END SUBROUTINE  compressible_finalize_setup_pde



!  SUBROUTINE dpdx (pderiv,nlocal,Yloc,meth,myjl,split)
!    IMPLICIT NONE
!    INTEGER, INTENT (IN) :: nlocal
!    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pderiv
!    REAL (pr), DIMENSION (nlocal,Nspecm), INTENT(IN) :: Yloc
!    INTEGER, INTENT(IN) :: meth, myjl
!    LOGICAL, INTENT(IN) :: split
!    INTEGER :: i
!    REAL (pr), DIMENSION (nlocal,dim) :: du
!    REAL (pr), DIMENSION (nlocal,dim) :: d2u
!
!    IF (split) THEN
!       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, MOD(meth,2)+BIASING_BACKWARD, 10, 1, 1, 1)
!       d2u(:,1) = du(:,1)
!       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, MOD(meth,2)+BIASING_FORWARD , 10, 1, 1, 1)
!       IF (stepsplit) THEN
!          d2u(:,2) = 1.0_pr
!          d2u(:,2) = (SIGN(d2u(:,2), Yloc(:,1) - Y_Xhalf) + 1.0_pr)/2.0_pr  ! ERIC: Y_Xhalf is not in this module
!       ELSE
!          d2u(:,2) = 1.0_pr  ! ERIC: check
!          IF (Nspec>1) d2u(:,2) = (1.0_pr - SUM(Yloc(:,1:Nspecm),DIM=2))/MW_in(Nspec)  !Y_Nspec/W_Nspec
!          DO i=1,Nspecm
!             d2u(:,2) = d2u(:,2) + Yloc(:,i)/MW_in(i)  !Y_l/W_l
!          END DO
!          d2u(:,2) = Yloc(:,1)/MW_in(1)/d2u(:,2)  !X_1
!          d2u(:,2) = (d2u(:,2)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
!       END IF
!       d2u(:,2) = MIN(1.0_pr,MAX(0.0_pr,d2u(:,2)))
!       pderiv(:) = d2u(:,2)*d2u(:,1) + (1.0_pr - d2u(:,2))*du(:,1)
!    ELSE
!       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, meth, 10, 1, 1, 1)
!       pderiv(:) = du(:,1)
!    END IF
!  END SUBROUTINE dpdx
!
!  SUBROUTINE dpdx_diag (pd_diag,nlocal,Yloc,meth,myjl,split)
!    IMPLICIT NONE
!    INTEGER, INTENT (IN) :: nlocal
!    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pd_diag
!    REAL (pr), DIMENSION (nlocal,Nspecm), INTENT(IN) :: Yloc
!    INTEGER, INTENT(IN) :: meth, myjl
!    LOGICAL, INTENT(IN) :: split
!    INTEGER :: i
!    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
!
!    IF (split) THEN
!       CALL c_diff_diag(du_diag, d2u_diag, myjl, nlocal, MOD(meth,2)+BIASING_BACKWARD, MOD(meth,2)+BIASING_FORWARD, 10)
!       pd_diag(:) = du_diag(:,1)
!       CALL c_diff_diag(du_diag, d2u_diag, myjl, nlocal, MOD(meth,2)+BIASING_FORWARD, MOD(meth,2)+BIASING_BACKWARD, 10)
!       IF (stepsplit) THEN
!          d2u_diag(:,2) = 1.0_pr
!          d2u_diag(:,2) = (SIGN(d2u_diag(:,2), Yloc(:,1) - Y_Xhalf) + 1.0_pr)/2.0_pr
!       ELSE
!          d2u_diag(:,2) = (1.0_pr - SUM(Yloc(:,1:Nspecm),DIM=2))/MW_in(Nspec)
!          DO i=1,Nspecm
!             d2u_diag(:,2) = d2u_diag(:,2) + Yloc(:,i)/MW_in(i)
!          END DO
!          d2u_diag(:,2)=Yloc(:,1)/MW_in(1)/d2u_diag(:,2)  !X
!          d2u_diag(:,2)=(d2u_diag(:,2)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
!       END IF
!       d2u_diag(:,2) = MIN(1.0_pr,MAX(0.0_pr,d2u_diag(:,2)))
!       pd_diag(:) = d2u_diag(:,2)*pd_diag(:) + (1.0_pr - d2u_diag(:,2))*du_diag(:,1)
!    ELSE
!       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 2*methpd+meth, 2*methpd+meth, 10)   !dp/dx done using methpd
!       pd_diag(:) = du_diag(:,1)
!    END IF
!  END SUBROUTINE dpdx_diag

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

  SUBROUTINE bndfunc (bndonly, mynloc, myjl)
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
  END SUBROUTINE bndfunc

  SUBROUTINE flxfunc ( flx_func, mynloc, myjl)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc, myjl
    REAL (pr), DIMENSION (dim,mynloc,dim), INTENT(INOUT) :: flx_func
    REAL (pr), DIMENSION (mynloc) :: myflx_func
    INTEGER :: i,j
       CALL bndfunc(myflx_func, mynloc, myjl)  !puts 1.0 on boundaries, 0.0 elsewhere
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
    REAL (pr), DIMENSION (ng) :: p, press_prev
    REAL (pr), DIMENSION (ng,3) :: props! R0,cv0.  viscosity, conductivity, diffusion
    REAL (pr), DIMENSION (ng,Nspec):: YAll

    int_rhs = 0.0_pr
    DO i = 1, dim
        v(:,i) = u_integrated(:,n_mom(i)) / u_integrated(:,n_den) ! u_i
    END DO
    v(:,dim+1) = calc_temperature( u_integrated, YAll, props(:,2), ng, ne ) ! T, YAll, Cv are calculated in it
    v(:,dim+2:dim+Nspec) = YAll(:,1:Nspecm)
    CALL fraction_avg1_Ngas_only( props(:,1), R_in, YAll )

    p(:) =  calc_pressure(props(:,1), v(:,1:dim+1), YAll, u_integrated, ng, ne)
    CALL PRINT_MINMAX_ARRAY_2D(u_integrated,'u_integrated in rhs')
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(props(:,1:2),'R and cv in rhs',2)
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(v,'velTY in rhs',dim+Nspec)
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll,'YAll in rhs',Nspec)
    ! CALL PRINT_MINMAX_ARRAY(p,'p in rhs')


!    IF (((methpd .ne. 0) .OR. splitFBpress) .AND. IMEXswitch .LE. 0 .AND. Nspec>1 ) THEN  !ERIC: is there a general form of dpdx that works for single species?
!       du(1,:,1) = p(:)
!       CALL dpdx (du(1,:,1),ng,v(:,dim+2:dim+Nspec),2*methpd+meth,j_lev,splitFBpress)
!       shift = (n_mom(1)-1)*ng
!       int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-du(1,:,1)
!       shift = (n_eng-1)*ng
!       int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-du(1,:,1)*v(:,1) !u*dp/dx
!       CALL c_diff_fast(v(:,1), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1) ! du/dx
!       int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-du(1,:,1)*p(:)   !p*du/dx
!    END IF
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
        ! CALL PRINT_MINMAX_ARRAY(( u_integrated(:,n_eng) + Eu * p(:) )*v(:,j), '( u_integrated(:,n_eng) + Eu * p(:) )*v(:,j)')
        DO l=1,Nspecm
          F(:,n_spc(l)+jshift) = F(:,n_spc(l)+jshift) + v(:,dim+1+l)*u_integrated(:,n_mom(j)) ! Y_l*rho*u_j
        END DO
      END DO
      IF (((methpd .ne. 0) .OR. splitFBpress)) THEN                                  ! off
        F(:,n_mom(1)) = F(:,n_mom(1)) - Eu * p(:)
        F(:,n_eng)    = F(:,n_eng)    - Eu * p(:)*v(:,1)
      END IF
    END IF

    !
    !-- Form right hand side of Navier-Stokes Equations
    !
  IF (IMEXswitch .GE. 0) THEN
    IF(NS) THEN
       CALL c_diff_fast(v, dv, d2v, j_lev, ng, meth, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
       CALL fraction_avg3( props, mu_in, kk_in, bD_in, YAll )
       ! DO i=1,dim+Nspec
       !   DO j=1,dim
       !     ! PRINT*,'velTY i=',i,' dim j=',j
       !     ! CALL PRINT_MINMAX_ARRAY(dv(i,:,j), 'dvij')
       !    END DO
       !  END DO
       ! props(:,1)=Y_Nspec(:)*mu_in(Nspec)  !mu_Nspec  kinetic viscosity  ??dynamic
       ! props(:,2)=Y_Nspec(:)*kk_in(Nspec)  !kk_Nspec  conductivity
       ! props(:,3)=Y_Nspec(:)*bD_in(Nspec)  !bD_Nspec  diffusivity
       ! DO l=1,Nspecm
       !    props(:,1)=props(:,1)+v(:,dim+1+l)*mu_in(l)  !mu
       !    props(:,2)=props(:,2)+v(:,dim+1+l)*kk_in(l)  !kk
       !    props(:,3)=props(:,3)+v(:,dim+1+l)*bD_in(l)  !bD
       ! END DO

       IF (kinevisc .GT. 0) THEN
          CALL buffkine (p, u_integrated(:,n_den), ng)
          props(:,1) = props(:,1)*YAll(:,Nspec)
          props(:,2) = props(:,2)*YAll(:,Nspec)
       END IF
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
         !CALL print_extrema(v(:,dim+1),nwlt,'temperature check in RHS')  !Prandtl is Constant
         props(:,1) = props(:,1) * calc_nondim_sutherland_visc( v(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
         props(:,2) = props(:,2) * calc_nondim_sutherland_visc( v(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
         !CALL print_extrema(props(:,1),nwlt,'sutherland visc check in RHS')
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
             ! CALL PRINT_MINMAX_ARRAY(-props(:,1)*( dv(i,:,j)+dv(j,:,i) )*v(:,i) * d2u(i,:,j),'props(:,1)*( dv(i,:,j)+dv(j,:,i) )*v(:,i) * d2u(i,:,j)')
          END DO
          F(:,n_eng+jshift) =  F(:,n_eng+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j) -  props(:,2)*dv(dim+1,:,j) * d2u(2,:,j)
          ! CALL PRINT_MINMAX_ARRAY( 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j),'2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j) ' )                                                                       !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          ! CALL PRINT_MINMAX_ARRAY( -  props(:,2)*dv(dim+1,:,j) * d2u(2,:,j),'-  props(:,2)*dv(dim+1,:,j) * d2u(2,:,j) ' )                                                                       !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                F(:,n_eng+jshift) =  F(:,n_eng+jshift) - u_integrated(:,n_den)*cp_in(l)*v(:,dim+1)*props(:,3)*dv(dim+1+l,:,j) * d2u(2,:,j)
                ! CALL PRINT_MINMAX_ARRAY(- u_integrated(:,n_den)*cp_in(l)*v(:,dim+1)*props(:,3)*dv(dim+1+l,:,j) * d2u(2,:,j),'- u_integrated(:,n_den)*cp_in(l)*v(:,dim+1)*props(:,3)*dv(dim+1+l,:,j) * d2u(2,:,j)' )
             END DO
             ! CALL PRINT_MINMAX_ARRAY(u_integrated(:,n_den)*cp_in(Nspec)*v(:,dim+1)*props(:,3)*SUM(dv(dim+2:dim+Nspec,:,j),DIM=1) * d2u(2,:,j),'u_integrated(:,n_den)*cp_in(Nspec)*v(:,dim+1)*props(:,3)*SUM(dv(dim+2:dim+Nspec,:,j),DIM=1) * d2u(2,:,j)')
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
    ! print*,'Fx',F(:,n_mom(1))
    ! print*,'Fy',F(:,n_mom(2)+ne*(dim-1))
    tempintd=ne*dim
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k


    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j
          ! CALL PRINT_MINMAX_ARRAY(du(i+jshift,:,j),'F derivative!!!')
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

    ! print*,'den=',u_integrated(:,n_den)
    ! print*,'mom=',u_integrated(:,n_mom)
    ! print*,'spc=',u_integrated(:,n_spc)
    ! print*,'eng=',u_integrated(:,n_eng)
    ! print*,'prs=',u_integrated(:,n_prs)
    ! print*,'==============================='

    ! print*,'den=',int_rhs((n_den-1)*ng+1:n_den*ng)
    ! print*,'mom=',int_rhs((n_mom(1)-1)*ng+1:n_mom(dim)*ng+1)
    ! print*,'spc=',int_rhs((n_spc(1)-1)*ng+1:n_spc(Nspecm)*ng+1)
    ! print*,'eng=',int_rhs((n_eng-1)*ng+1:n_eng*ng+1)
    ! print*,'prs=',int_rhs((n_prs-1)*ng+1:n_prs*ng+1)
    IF (par_rank.EQ.0) print*,'end rhs'
    CALL PRINT_MINMAX_ARRAY_1D_ANY(int_rhs,'int_rhs',ng*ne)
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
    REAL (pr), DIMENSION (ng,Nspec):: YAll,YAll_prev
    ! CALL PRINT_MINMAX_ARRAY_2D(u_prev, "u_prev:")
    ! CALL PRINT_MINMAX_ARRAY_2D(u_p, "u_p:")


    int_Drhs = 0.0_pr
    vshift = dim+Nspec
    DO i = 1, dim
       v_prev(:,i) = u_prev(:,n_mom(i)) / u_prev(:,n_den) ! u_i
       v_prev(:,vshift+i) = u_p(:,n_mom(i)) / u_prev(:,n_den) -  u_prev(:,n_mom(i)) * u_p(:,n_den)/ u_prev(:,n_den)**2! u_i'
    END DO
    v_prev(:,dim+1) = calc_temperature( u_prev, YAll_prev, props_prev(:,2), ng, ne ) !T_prev, YAll_prev, props_prev(:,2) are calculated in it
    v_prev(:,dim+2:dim+Nspec) = YAll_prev(:,1:Nspecm)

    v_prev(:,vshift+dim+1) = calc_temperature_drhs( u_p, u_prev, YAll, YAll_prev, props(:,2), props_prev(:,2), ng, ne ) !T', YAll, props(:,2) are calculated in it
    v_prev(:,vshift+dim+2:vshift+dim+Nspec) = YAll(:,1:Nspecm)

    CALL fraction_avg1_Ngas_only( props_prev(:,1), R_in, YAll_prev )
    CALL fraction_avg1_Ngas_only( props(:,1), R_in, YAll )
    p_prev(:)  = calc_pressure     (props_prev(:,1), v_prev(:,1:dim+1), YAll_prev, u_prev,ng,ne)
    p(:)       = calc_pressure_drhs(props     (:,1), props_prev(:,1), v_prev(:,vshift+1:vshift+dim+1), v_prev(:,1:dim+1), YAll, YAll_prev, u_p, u_prev, ng, ne, 0)

    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll, "YAll:",Nspec)
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev, "YAll_prev:",Nspec)
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(props(:,1:2), "props1-2:",2)
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(props_prev(:,1:2), "props_prev1-2:",2)
    ! CALL PRINT_MINMAX_ARRAY(pressure_prev, "pressure_prev")
    ! CALL PRINT_MINMAX_ARRAY(p_prev, "p_prev")
    ! CALL PRINT_MINMAX_ARRAY(p, "p")




    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(v_prev, "v_prev+dist",(dim+Nspec)*2)

    ! CALL PRINT_MINMAX_ARRAY(p_prev, "p_prev")
    ! CALL PRINT_MINMAX_ARRAY(p, "p")

!    IF (((methpd .ne. 0) .OR. splitFBpress) .AND. IMEXswitch .LE. 0 .AND. Nspec>1 ) THEN
!       du(1,:,1) = p(:)
!       du(1,:,2) = p_prev(:)
!       CALL dpdx (du(1,:,1),ng,v_prev(:,dim+2:dim+Nspec),2*methpd+meth,j_lev,splitFBpress)
!       shift = (n_mom(1)-1)*ng
!       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)
!       CALL dpdx (du(1,:,2),ng,v_prev(:,dim+2:dim+Nspec),2*methpd+meth,j_lev,splitFBpress)
!       shift = (n_eng-1)*ng
!       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*v_prev(:,1)-du(1,:,2)*v_prev(:,vshift+1) !u0*dp'/dx+u'*dp0/dx
!       CALL c_diff_fast(v_prev(:,vshift+1), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1) ! du'/dx
!       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*p_prev(:)   !p0*du'/dx
!       CALL c_diff_fast(v_prev(:,1), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1) ! du0/dx
!       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*p(:)   !p'*du0/dx
!    END IF
    !
    !--Form right hand side of Euler Equations
    !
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

    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS .AND. IMEXswitch .GE. 0) THEN
       tempintd = 2*vshift
       CALL c_diff_fast(v_prev(:,:), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
       ! PRINT*,'MAXVAL(du)',MAXVAL(du),'MINVAL(du)',MINVAL(du),'ne=',ne
       ! CALL PRINT_MINMAX_ARRAY(du(vshift+dim+1,:,1), "dT'/dx")
       ! CALL PRINT_MINMAX_ARRAY(du(vshift+dim+1,:,2), "dT'/dy")

       CALL fraction_avg3( props_prev, mu_in, kk_in, bD_in, YAll_prev )
       CALL fraction_avg3( props,      mu_in, kk_in, bD_in, YAll)
       ! CALL PRINT_MINMAX_ARRAY_2D_ANY(props_prev, "full mu kk D:",3)
       ! CALL PRINT_MINMAX_ARRAY_2D_ANY(props, "dist mu kk D:",3)
       ! props_prev(:,1) = p_prev(:)*mu_in(Nspec)  !mu0_Nspec
       ! props_prev(:,2) = p_prev(:)*kk_in(Nspec)  !kk0_Nspec
       ! props_prev(:,3) = p_prev(:)*bD_in(Nspec)  !bD0_Nspec
       ! props(:,1)      = p(:)*mu_in(Nspec)  !mu'_Nspec
       ! props(:,2)      = p(:)*kk_in(Nspec)  !kk'_Nspec
       ! props(:,3)      = p(:)*bD_in(Nspec)  !bD'_Nspec
       ! DO l=1,Nspecm
       !    props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*mu_in(l)  !mu0
       !    props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)*kk_in(l)  !kk0
       !    props_prev(:,3) = props_prev(:,3) + v_prev(:,dim+1+l)*bD_in(l)  !bD0
       !    props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*mu_in(l)  !mu'
       !    props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)*kk_in(l)  !kk'
       !    props(:,3)      = props(:,3)      + v_prev(:,vshift+dim+1+l)*bD_in(l)  !bD'
       ! END DO
       IF (kinevisc .GT. 0) THEN
          CALL buffkine (p_prev, u_prev(:,n_den), ng)
          CALL buffkine (p,      u_p(:,n_den),    ng)
          props_prev(:,1) = props_prev(:,1)*p_prev(:)
          props_prev(:,2) = props_prev(:,2)*p_prev(:)
          props(:,1) = props(:,1)*p_prev(:) + props_prev(:,1)*p(:)
          props(:,2) = props(:,2)*p_prev(:) + props_prev(:,2)*p(:)
       END IF
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
         !CALL print_extrema(v_prev(:,dim+1),nwlt,'temperature check in RHS')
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
       ! CALL PRINT_MINMAX_ARRAY_2D_ANY(F, "F1",ne*dim)
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,n_eng+jshift) =  F(:,n_eng+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) )*v_prev(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,n_eng+jshift) =  F(:,n_eng+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:)*v_prev(:,j) * d2u(j,:,j) -  props_prev(:,2)*du(vshift+dim+1,:,j) * d2u(2,:,j)
                                                                                 !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          ! CALL PRINT_MINMAX_ARRAY(props_prev(:,1), "props_prev(:,1)")                                                                        !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          ! CALL PRINT_MINMAX_ARRAY(p(:), "div v")                                                                        !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          ! CALL PRINT_MINMAX_ARRAY(du(vshift+dim+1,:,j), "dT'/dx")
          ! CALL PRINT_MINMAX_ARRAY(F(:,n_eng+jshift), "eng_kk")                                                                   !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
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
       ! CALL PRINT_MINMAX_ARRAY_2D_ANY(F, "F2",ne*dim)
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
          ! PRINT*, 'eng_mu=',j,MAXVAL(F(:,n_eng+jshift))                                                                                      !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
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
          ! PRINT*, 'eng_spc=',j,MAXVAL(F(:,n_eng+jshift))
       END DO
    END IF
    ! IF (GRAV .AND. IMEXswitch .LE. 0) THEN
    !   shift = (n_eng-1)*ng
    !   DO j=1,dim
    !      IF (Nspec>1) THEN
    !         DO l=1,Nspecm
    !            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-(v_prev(:,dim+1+l)*u_p(:,n_mom(j))+v_prev(:,vshift+dim+1+l)*u_prev(:,n_mom(j)))*gr_in(l+Nspec*(j-1))
    !         END DO
    !         int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - (YAll_prev(:,Nspec)*u_p(:,n_mom(j))+YAll(:,Nspec)*u_prev(:,n_mom(j)) )*gr_in(Nspec*j)
    !      ELSE
    !         int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - u_p(:,n_mom(j)) * gr_in(Nspec*j)
    !      END IF
    !   END DO
    ! END IF
    tempintd=ne*dim
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(F, "F",ne*dim)
    ! PRINT*,F
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
    ! PRINT*,du(1:tempintd,:,:)

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j
       END DO

       ! IF (GRAV .AND. IMEXswitch .LE. 0) THEN
       !    shift = (n_mom(j)-1)*ng
       !    IF (Nspec>1) THEN
       !       DO l=1,Nspecm
       !          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_p(:,n_spc(l))
       !       END DO
       !       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_p(:,n_den)-SUM(u_p(:,n_spc(1):n_spc(Nspecm)),DIM=2))
       !    ELSE
       !       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j) * u_p(:,n_den)
       !    END IF
       ! END IF
    END DO
    ! DO i = 1, ne
    !   shift=(i-1)*ng
    !   PRINT*,'int_Drhs idim=',i,int_Drhs(shift+1:shift+ng)
    ! END DO
    ! PRINT*,'nwlt=',nwlt
    ! CALL PRINT_MINMAX_ARRAY_1D_ANY(int_Drhs, "-int_Drhs..",ne*ng)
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
    ! CALL PRINT_MINMAX_ARRAY_1D_ANY(int_Drhs, "int_Drhs:",ne*ng)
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
    REAL (pr), DIMENSION (ng,dim+1) :: VelT

    int_diag = 0.0_pr
    DO i=1,dim
      VelT(:,i) = u_prev(:,n_mom(i))/u_prev(:,n_den)
    END DO
    VelT(:,dim+1) = calc_temperature( u_prev, YAll_prev, props_prev(:,2), ng, ne ) !T_prev, YAll_prev, cv are calculated in it
    props_prev(:,:)=0.0_pr
    DO l=1,Nspec
       props_prev(:,1) = props_prev(:,1) + YAll_prev(:,l)*cp_in(l)  !cp0
       props_prev(:,2) = props_prev(:,2) + YAll_prev(:,l)*cv_in(l)  !cv0
       props_prev(:,3) = props_prev(:,3) + YAll_prev(:,l)*R_in(l)   !R0
       props_prev(:,4) = props_prev(:,4) + YAll_prev(:,l)*mu_in(l)  !mu0
       props_prev(:,5) = props_prev(:,5) + YAll_prev(:,l)*kk_in(l)  !kk0
       props_prev(:,6) = props_prev(:,6) + YAll_prev(:,l)*bD_in(l)  !bD0
    END DO


    IF (kinevisc .GT. 0) THEN
       CALL buffkine (props_prev(:,3), u_prev(:,n_den), ng)
       props_prev(:,4) = props_prev(:,4)*props_prev(:,3)
       props_prev(:,5) = props_prev(:,5)*props_prev(:,3)
    END IF
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN ! ERIC: Only approximate, since it is slowly varying (consistent with DRHS)
       props_prev(:,4) = props_prev(:,4) * calc_nondim_sutherland_visc( VelT(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v_prev(:,dim+1) +sutherland_const)*(v_prev(:,dim+1))**(1.5_pr)
       props_prev(:,5) = props_prev(:,5) * calc_nondim_sutherland_visc( VelT(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v_prev(:,dim+1) +sutherland_const)*(v_prev(:,dim+1))**(1.5_pr)
    END IF


    press_util = calc_pressure_drhs(props_prev(:,2), props_prev(:,3), VelT, VelT, YAll_prev, YAll_prev, u_prev, u_prev, ng, ne, 1)
!    IF (((methpd .ne. 0) .OR. splitFBpress) .AND. IMEXswitch .LE. 0) THEN
!       CALL c_diff_fast(u_prev(:,n_mom(1))/u_prev(:,n_den), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1) ! du0/dx
!       CALL dpdx_diag (du_diag(:,1),ng,v_prev(:,1:Nspecm),2*methpd+meth,j_lev,splitFBpress)
!       shift = (n_mom(1)-1)*ng
!       int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + du_diag(:,1)*u_prev(:,n_mom(1))/u_prev(:,n_den)*(props_prev(:,3)-1.0_pr)  !pd_rhou*diagFB_x
!       shift = (n_eng-1)*ng
!       int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - (du(1,:,1) + du_diag(:,1)*u_prev(:,n_mom(1))/u_prev(:,n_den))*(props_prev(:,3)-1.0_pr) !pd_rhoe*(du0/dx+u0*diagFB_x)
!    END IF
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
    IF (IMEXswitch .LE. 0) THEN
      DO j = 1, dim
         ! (rho*u_i*u_j)' = (rho*u_i)'* (rho*u_j)/rho + (rho*u_i)*(rho*u_j)'/rho + rho'*u_i*u_j
         F(:,n_mom(j),j) = F(:,n_mom(j),j) + u_prev(:,n_mom(j))/u_prev(:,n_den) ! (rho*u_j)/rho* { (rho*u_j)' }
         DO i = 1, dim
            F(:,n_mom(i),j) = F(:,n_mom(i),j) + u_prev(:,n_mom(j))/u_prev(:,n_den) ! { (rho*u_i)' } * (rho*u_j)/rho
         END DO
         F(:,n_mom(j),j) = F(:,n_mom(j),j) - Eu * VelT(:,j)*press_util    !??????????????
         F(:,n_eng,j)    = F(:,n_eng,j)    + Eu * VelT(:,j)*press_util    !??????????????
         DO l=1,Nspecm
            F(:,n_spc(l),j) = F(:,n_spc(l),j) + u_prev(:,n_mom(j))/u_prev(:,n_den)
         END DO
      END DO
      IF (((methpd .ne. 0) .OR. splitFBpress)) THEN
         F(:,n_mom(1),1) = F(:,n_mom(1),1) + Eu * VelT(:,1)*press_util      !??????
         F(:,n_eng,1)    = F(:,n_eng,1)    - Eu * VelT(:,1)*press_util      !???????
      END IF
    END IF
    !
    !-- Form right hand side of Navier-Stokes Equations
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
       DO i = 2, dim+2+Nspecm !rho [rho*v_i e_tot rho_m*Y_k]   ??? it was changed
          shift=(i-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
       END DO
    END DO

    IF (NS .AND. NSdiag .AND. dervFlux==2 .AND. IMEXswitch .GE. 0) THEN
       IF (par_rank.EQ.0) print*,'NS .AND. NSdiag .AND. dervFlux==2 .AND. IMEXswitch .GE. 0'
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
    ! int_diag = 1.0_pr
    IF (par_rank.EQ.0) then
      print*,'int_diag'
    END IF
    ! CALL PRINT_MINMAX_ARRAY_1D_ANY(int_diag, 'int_diag', ng*ne)

  END SUBROUTINE internal_Drhs_diag

  SUBROUTINE compressible_rhs (comp_rhs, u_integrated, press_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN)    :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: comp_rhs
    REAL (pr), DIMENSION (ng),    INTENT (IN)   :: press_prev
       CALL internal_rhs(comp_rhs,u_integrated, press_prev, meth )

  END SUBROUTINE compressible_rhs

  SUBROUTINE compressible_Drhs (comp_drhs, u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: comp_Drhs

      CALL internal_Drhs(comp_Drhs,u_p,u_prev,meth )

  END SUBROUTINE compressible_Drhs

  SUBROUTINE compressible_Drhs_diag (comp_drhs_diag, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: comp_Drhs_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER :: ie, shift
    REAL, DIMENSION(ng):: uu
       CALL internal_Drhs_diag(comp_Drhs_diag,u_prev,meth )
  END SUBROUTINE compressible_Drhs_diag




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
  SUBROUTINE compressible_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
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
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL, SAVE :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE.
    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales()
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
       IF ( fluct_scales_vel ) THEN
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
             IF(adaptspconly)scl(n_son(i)) = 1.0_pr
          END DO
       END IF
       IF ( adaptprs .EQ. 1 ) scl(n_prs) = 1.0_pr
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
          tmp = scl(ie)
          ! temporally filter scl
          IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
          scl_old(ie) = scl(ie)           !save scl for this time step
          scl(ie) = scaleCoeff(ie) * scl(ie)
          IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
             WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
             WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
          END IF
          !END IF
       END DO

       !scl_old = scl !save scl for this time step
       startup_init = .FALSE.
    END IF

    IF (par_rank.EQ.0) THEN
       WRITE(*,'("************************ SCALES **************************")')
       DO ie=1,ne_local
          WRITE(*,'("***", A,E12.5,"        ***")') u_variable_names(ie), scl(ie)
       END DO
       WRITE(*,'("**********************************************************")')
    END IF

  END SUBROUTINE compressible_scales

  SUBROUTINE compressible_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
    INTEGER                    :: i
    REAL (pr)                  :: flor, npert, CFLtemp
    REAL (pr), DIMENSION(nwlt,dim) :: cfl_local, cfl_conv, cfl_acou
    REAL (pr), DIMENSION(nwlt,dim) :: v, stretch
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(dim) :: delxyz
    REAL (pr), DIMENSION(nwlt) :: den_array, sos, props1, props2, props3
    INTEGER :: l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt
    REAL (pr), DIMENSION (nwlt) :: tmpArray
    REAL (pr), DIMENSION (nwlt,Nspec)     :: YAll
    REAL (pr), DIMENSION (nwlt)           :: cv_field
    REAL (pr) :: maxMa

    use_default = .FALSE.

    flor = 1e-12_pr
    cfl_out = flor

    CALL get_all_local_h (h_arr)

    ! Calculate contravarient of momentum vector to align with local computational coordinates
    CALL calc_mesh_stretching( v, stretch, ulocal(:,n_mom(1:dim)), MESH_STRETCHING_PHYS )

    ! Calculating speed of sound ! ERIC: wrap this in a helper function
    !gam(:) = cp_in(Nspec)
    !sos(:) = R_in(Nspec)
    !!sos(:) = 1.0_pr/MW_in(Nspec)
    !IF (Nspec>1) gam(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*cp_in(Nspec) !cp_Nspec
    !IF (Nspec>1) sos(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*R_in(Nspec) !R_Nspec
    !!IF (Nspec>1) sos(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))/MW_in(Nspec) !R_Nspec
    !DO l=1,Nspecm
    !   gam(:) = gam(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*cp_in(l) !cp
    !   sos(:) = sos(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*R_in(l) !R
    !   !sos(:) = sos(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)/MW_in(l) !R
    !END DO
    !gam(:) = gam(:)/(gam(:)-sos(:))
    !sos(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ulocal(:,n_den))! spd of snd = sqrt(gamma p/rho), Eu cancels

    ! sos(:) = 1.0_pr
    sos(:) = calc_sound(ulocal, nwlt, ne)

    maxsos = MAXVAL(sos(:))
    minsos = MINVAL(sos(:))
    CALL parallel_global_sum(REALMAXVAL=maxsos)
    CALL parallel_global_sum(REALMAXVAL=minsos)
    IF ( par_rank .EQ. 0 ) PRINT*, 'minsos=', minsos, ', maxsos=', maxsos
    ! Termination check, to kill jobs that have blown up
    IF( ABS(maxsos) .GT. HUGE(maxsos) ) CALL error('Speed of sound out of bounds')

    ! ERIC: why is there a multiplication by sqrt(gamma), if it is legit, why isn't it done above?
    !maxMa = MAXVAL(SQRT(SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den)**2)/sos(:)*SQRT(gam(:)))
    maxMa = MAXVAL(SQRT(SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den)**2)/sos(:) )
    CALL parallel_global_sum(REALMAXVAL=maxMa)

    ! Transformed acoustic characteristics on the computational grid
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       DO i=1,dim
          cfl_acou(:,i) = sos(:) * stretch(:,i) * dt/h_arr(i,:)
       END DO
    ELSE
       DO i=1,dim
          cfl_acou(:,i) = sos(:) * dt/h_arr(i,:)
       END DO
    END IF

    DO i=1,dim
       cfl_conv(:,i)  = ( ABS(v(:,i)/ulocal(:,n_den))        ) * dt/h_arr(i,:)
       cfl_local(:,i) = cfl_conv(:,i) + cfl_acou(:,i)
    END DO
    CFLnonl = MAXVAL(cfl_local(:,:))
    CFLconv = MAXVAL(cfl_conv(:,:))
    CFLacou = MAXVAL(cfl_acou(:,:))
    CALL parallel_global_sum(REALMAXVAL=CFLnonl)
    CALL parallel_global_sum(REALMAXVAL=CFLconv)
    CALL parallel_global_sum(REALMAXVAL=CFLacou)
    CFLreport = CFLnonl

    ! Von Neuman analysis
    props1(:) = mu_in(Nspec) !mu_Nspec
    props2(:) = bD_in(Nspec) !bD_Nspec
    props3(:) = kk_in(Nspec)/cv_in(Nspec) !kk_Nspec
    IF (Nspec>1) props1(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*mu_in(Nspec) !mu_Nspec
    IF (Nspec>1) props2(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*bD_in(Nspec) !bD_Nspec
    IF (Nspec>1) props3(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*kk_in(Nspec)/cv_in(Nspec) !kk_Nspec
    DO l=1,Nspecm
       props1(:) = props1(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*mu_in(l) !mu
       props2(:) = props2(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*bD_in(l) !bD
       props3(:) = props3(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*kk_in(l)/cv_in(l) !kk
    END DO
    ! ERIC: and check kinevisc and division by density and cv, see below
    IF (kinevisc .GT. 0) THEN
       CALL buffkine (den_array(:), ulocal(:,n_den), ng)
       props1(:) = props1(:)*den_array(:)
    END IF
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
         tmpArray = calc_temperature(ulocal,  YAll, cv_field, nwlt, n_integrated)
         !CALL print_extrema(tmpArray,nwlt,'calc_temperature function check in CFL')
         tmpArray = calc_nondim_sutherland_visc( tmpArray, nwlt, sutherland_const )
         !CALL print_extrema(tmpArray,nwlt,'Sutherland Scaling in CFL')
         props1(:) = props1(:) * tmpArray
         props2(:) = props2(:) * tmpArray
         !CALL print_extrema(props1(:),nwlt,'CFL: sutherland visc check in RHS')
    END IF
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN  ! ERIC: verify? ERIC: cv?
      CFLvisc = MAXVAL( 2.0_pr*dt*props1(:)/ulocal(:,n_den)           *MAXVAL(( SUM(curvilinear_jacobian(:,1:dim,:)**2, DIM=1 ) )/(h_arr(:,:)*h_arr(:,:)),DIM=1)  )
      CFLspec = MAXVAL( 2.0_pr*dt*props2(:)                           *MAXVAL(( SUM(curvilinear_jacobian(:,1:dim,:)**2, DIM=1 ) )/(h_arr(:,:)*h_arr(:,:)),DIM=1)  )
      CFLthrm = MAXVAL( 2.0_pr*dt*props3(:)/ulocal(:,n_den)*MAXVAL(( SUM(curvilinear_jacobian(:,1:dim,:)**2, DIM=1 ) )/(h_arr(:,:)*h_arr(:,:)),DIM=1)  )
    ELSE
      CFLvisc = MAXVAL( 2.0_pr*dt*props1(:)/ulocal(:,n_den)           *MAXVAL(1.0_pr/(h_arr(:,:)),DIM=1)**2  )
      CFLspec = MAXVAL( 2.0_pr*dt*props2(:)                           *MAXVAL(1.0_pr/(h_arr(:,:)),DIM=1)**2  )
      CFLthrm = MAXVAL( 2.0_pr*dt*props3(:)/ulocal(:,n_den)*MAXVAL(1.0_pr/(h_arr(:,:)),DIM=1)**2  )  !ERIC: check how this nondimensionalizes
    END IF
    CALL parallel_global_sum(REALMAXVAL=CFLvisc)
    CALL parallel_global_sum(REALMAXVAL=CFLspec)
    CALL parallel_global_sum(REALMAXVAL=CFLthrm)

    !ERIC: what is the point of this?
    !delxyz(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_lev-1),pr)
    !CFLvisc = 2.0_pr*dt/Re*MAX(1.0_pr/(1.0_pr-At),Ma**2*MAXVAL(gamm-1.0_pr))*SUM(1.0_pr/(delxyz**2))
    !CFLspec = 2.0_pr*dt/Re/Sc*MAXVAL(gamm)*SUM(1.0_pr/(delxyz**2))
    !CFLthrm = 2.0_pr*dt/Re/Pra*MAXVAL(gamm-1.0_pr)*SUM(1.0_pr/(delxyz**2))

    ! ERIC: remove these
    CFLbffv = flor
    CFLbfft = flor
    CFLbffs = flor

    CFLtemp = 0.0_pr
    IF (ComboIMEXRK) THEN
       IF (visccfl>0.0_pr) CFLtemp = MAX(CFLtemp,CFLvisc,CFLthrm,CFLspec,CFLbffv,CFLbfft,CFLbffs)
       IF (CFLtemp .GT. imexcfl) THEN
          time_integration_method = TIME_INT_IMEX
       ELSE
          time_integration_method = TIME_INT_RK
       END IF
    END IF

    !IF (time_integration_method == TIME_INT_RK .AND. NOT(ComboIMEXRK)) THEN
       IF (visccfl>0.0_pr) CFLreport = MAX(CFLreport,cflmax/ABS(visccfl)*MAX(CFLvisc,CFLthrm,CFLspec,CFLbffv,CFLbfft,CFLbffs))
    !END IF

    mynwlt_global = nwlt
    fullnwlt = PRODUCT(mxyz(1:dim))
    CALL parallel_global_sum (INTEGER=mynwlt_global)
    npert = REAL(mynwlt_global)
    DO i=1,dim
       npert = npert/REAL(mxyz(i)*2**(j_lev-1)+1-prd(i),pr)
    END DO
    avgnwlt = mynwlt_global/par_size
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
       PRINT *, 'max Ma = ', maxMa
       PRINT *, 'max SozS = ', maxsos
       PRINT *, 'CFL    = ', cfl_out,        '  CFLacou = ', CFLacou
       PRINT *, 'CFLconv= ', cflconv,        '  CFLnonl = ', CFLnonl
       PRINT *, 'CFLvisc= ', cflvisc,        '  CFLthrm = ', CFLthrm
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
  END SUBROUTINE compressible_cal_cfl

  SUBROUTINE  compressible_pre_process
    USE field
    IMPLICIT NONE
    INTEGER :: i, l, ie, shift
    CHARACTER(LEN=8):: numstrng
    CHARACTER(LEN=100):: commandstrng
    REAL (pr), DIMENSION(nwlt,dim+1) :: VelTemp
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
    ! DO l=1,Nspecm
    !   CALL PRINT_MINMAX_ARRAY(u(:,n_spc(l)),'End n_spc redefining')
    !   WHERE(u(:,n_spc(l)).LT.0.0_pr)
    !     u(:,n_spc(l))=1.0E-10_pr
    !   END WHERE
    !   CALL PRINT_MINMAX_ARRAY(u(:,n_spc(l)),'End n_spc redefining')
    ! END DO


    !===========================================================================
    IF (.NOT.ALLOCATED (pressure_prev)) THEN
      ALLOCATE (pressure_prev(nwlt))
    END IF

    IF (SIZE(pressure_prev).NE.nwlt) THEN
      DEALLOCATE(pressure_prev)
      ALLOCATE(pressure_prev(nwlt))
    END IF

    IF (IC_loop.EQ..FALSE.) THEN
      ! DO i = 1, dim
      !    VelTemp(:,i) = u(:,n_mom(i)) / u(:,n_den) ! u_i
      ! END DO
      ! CALL fraction_avg1_YAll( cv_m, cv_in, YAll, u ) !cv_m and YAll calculating
      ! CALL fraction_avg1_Ngas_only( R_m, R_in, YAll)
      !
      ! VelTemp(:,dim+1) = (u(:,n_eng)-0.5_pr*SUM(VelTemp(:,1:dim)**2,DIM=2)*u(:,n_den))/ (u(:,n_den)* cv_m(:)) !Temperature =(E_tot-0.5rho v^2)/(rho cv_m)


      pressure_prev = u(:,n_prs)  !after interpolation of old pressure????equal1
      ! u(:,n_prs) = calc_pressure(R_m, VelTemp, YAll, u, nwlt, ne)
      ! pressure_prev = u(:,n_prs)                                      !????equal2
    END IF
  END SUBROUTINE compressible_pre_process

  SUBROUTINE  compressible_post_process
    USE field
    IMPLICIT NONE
  END SUBROUTINE compressible_post_process

  !
  ! calculate any additional variables
  !
  ! arg
  ! flag  - 0 CALLedwhile adapting to IC, 1 - CALLed in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE compressible_additional_vars( t_local, flag )
    USE field
    USE variable_mapping
    IMPLICIT NONE

    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- CALLed during adaption to IC, 1 CALLed during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm)) :: du, d2u
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    REAL (pr), DIMENSION(nwlt,dim+1) :: VelTemp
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
      !exp_avg = dt / avg_timescale
      !u(:,n_den_avg) = ( 1.0_pr - exp_avg ) * u(:,n_den_avg) + ( exp_avg ) * u(:,n_den)
      !DO i = 1,dim
      !  u(:,n_mom_avg(i)) = ( 1.0_pr -  exp_avg ) * u(:,n_mom_avg(i)) + ( exp_avg ) * u(:,n_mom(i))
      !END DO
      !u(:,n_eng_avg) = ( 1.0_pr -  exp_avg ) * u(:,n_eng_avg) + ( exp_avg ) * u(:,n_eng)
      !DO i=1,Nspecm
      !  u(:,n_spc_avg(i)) = ( 1.0_pr -  exp_avg ) * u(:,n_spc_avg(i)) + ( exp_avg ) * u(:,n_spc(i))
      !END DO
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
    YAll = 0.0_pr
    DO i = 1, dim
       VelTemp(:,i) = u(:,n_mom(i)) / u(:,n_den) ! u_i
    END DO
    VelTemp(:,dim+1) = calc_temperature( u, YAll, d2u(1,:,2), nwlt, n_var )!T, YAll, Cvm are calculated in it   !Temperature =(E_tot-0.5rho v^2)/(rho cv_m)
    CALL fraction_avg1_Ngas_only( d2u(1,:,1), R_in, YAll)

    IF (IC_loop.EQ..FALSE.)  u(:,n_prs) = calc_pressure(d2u(1,:,1), VelTemp, YAll, u, nwlt, n_var)  !new pressure value
    ! print*,'minY=',MINVAL(YAll),'maxY',MAXVAL(YAll), nwlt

    IF ((adapttmp .GT. 0 .OR. savetmp).AND.IC_loop.EQ..FALSE.) u(:,n_temp) = VelTemp(:,dim+1)
    CALL PRINT_MINMAX_ARRAY(u(:,n_prs),'u(:,n_prs)')
    CALL PRINT_MINMAX_ARRAY(u(:,n_temp),'u(:,n_temp)')
    IF (adaptmom  .GT. 0 .AND.  adaptvelonly ) THEN
       DO i=1,dim
          u(:,n_vel(i)) = u(:,n_mom(i))/u(:,n_den)
       END DO
    END IF
    IF (adapteng  .GT. 0 .AND.  adaptengonly ) THEN
       u(:,n_eon) = u(:,n_eng)/u(:,n_den) !specific energy
    END IF

    IF (adaptspc  .GT. 0 .AND. adaptspconly .AND. Nspec>1 ) THEN
       DO i=1,Nspecm
          u(:,n_son(i)) = u(:,n_spc(i))/u(:,n_den)
       END DO
    END IF

    IF ( adaptbuoy .GT. 0 .OR. savebuoys ) THEN
       !u(:,n_dpdx) = u(:,n_prs)
       u(:,n_buoy) = u(:,n_prs)  ! ERIC: dummy var, since pulling the calcs below
!       IF (Nspec>1) THEN
!          DO i=1,Nspecm
!             u(:,n_spc(i)) = u(:,n_spc(i))/u(:,n_den)
!          END DO
!          CALL dpdx (u(:,n_dpdx),nwlt,u(:,n_spc(1):n_spc(Nspecm)),2*methpd+meth,j_lev,splitFBpress)
!          DO i=1,Nspecm
!             u(:,n_spc(i)) = u(:,n_spc(i))*u(:,n_den)
!          END DO
!       ELSE
!          CALL dpdx (u(:,n_dpdx),nwlt,u(:,1),2*methpd+meth,j_lev,.FALSE.)
!       END IF
!       IF (Nspec>1) THEN
!          DO i=1,nwlt
!             mygr=gr_in(Nspec)*(1.0_pr-SUM(u(i,n_spc(1):n_spc(Nspecm)))   /u(i,n_den)   )
!             DO j=1,Nspecm
!                mygr=mygr+gr_in(j)*u(i,n_spc(j))   /u(i,n_den)
!             END DO
!             u(i,n_buoy) =  u(i,n_dpdx) + mygr*u(i,n_den)
!          END DO
!       ELSE
!          DO i=1,nwlt
!             mygr=gr_in(Nspec)
!             u(i,n_buoy) =  u(i,n_dpdx) + mygr*u(i,n_den)
!          END DO
!       END IF
!       IF (par_rank.EQ.0 .AND. verb_level>0) PRINT *, 'MAXABS of dp/dx+rho*g:', MAXVAL(ABS(u(:,n_buoy)))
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
          du(1,:,:) = YAll(:,1:Nspecm)
       CALL bonusvars_spc(du(1,:,1:Nspecm))  ! u(:,n_gdy(i))= |dY/dx_i*dY/dx_i| is calculated
    END IF
    IF (bonusCFL) THEN   !--Updating cfl
       CFLvort = MAXVAL(u(:,n_mvort))*dt
       CFLmods = MAXVAL(u(:,n_mods))*dt
       CALL parallel_global_sum(REALMAXVAL=CFLvort)
       CALL parallel_global_sum(REALMAXVAL=CFLmods)
       cfl = MAX(cfl,CFLvort,CFLmods)
       IF (cfl>cflmax) THEN !--Limit time step
          IF (par_rank.EQ.0) PRINT *,'WARNING: dt being limited by cfl>cflmax: dt, dt_new',dt , MIN(dt * cflmax/cfl,dt_original)
          dt = MIN(dtmax,dt * cflmax/cfl,dt_original)
          cfl = cflmax
          dt_changed = .TRUE.
       ELSE IF( dt_changed .AND. t-t_begin<=t_adapt) THEN
          dt = MIN(dt, dt_original, dt * cflmax/cfl)
          !IF (par_rank.EQ.0) PRINT *, 'dt is increased toward original: dt=',dt
          IF (it>0) dt_changed = .FALSE.
          IF( dt < dt_original) dt_changed = .TRUE.
       END IF
    END IF

    first_CALL = .FALSE.
  END SUBROUTINE compressible_additional_vars

  ! Helper function to calculate the temperature from integrated variables
  FUNCTION calc_temperature( ulocal, YAll, cv_field, nlocal, ne_local ) RESULT(temp)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION(nlocal),           INTENT (INOUT) :: cv_field
    REAL (pr), DIMENSION(nlocal)                           :: temp


    CALL fraction_avg1_YAll( cv_field, cv_in, YAll, ulocal ) !YAll, cv_field are calculated in func
    ! temp(:) = 1.0_pr
    temp(:) = ( ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))&
    /(cv_field*ulocal(:,n_den))

  END FUNCTION calc_temperature

  FUNCTION calc_temperature_drhs( u_p, u_prev, YAll, YAll_prev, cv_field, cv_field_prev, nlocal, ne_local ) RESULT(temp)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: l
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: u_p, u_prev
    REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (IN)    :: YAll_prev
    REAL (pr), DIMENSION(nlocal),           INTENT (IN)    :: cv_field_prev
    REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION(nlocal),           INTENT (INOUT) :: cv_field
    REAL (pr), DIMENSION(nlocal)                           :: temp

    DO l=1,Nspecm
       YAll     (:,l) = u_p(:,n_spc(l))/u_prev(:,n_den) - u_prev(:,n_spc(l))*u_p(:,n_den)/u_prev(:,n_den)**2
    END DO

    IF (Nspec>1) THEN
      YAll(:,Nspec)      =       -SUM(YAll(:,1:Nspecm),DIM=2)  !Y'_Nspec
    ELSE
      YAll(:,Nspec) = 0.0_pr
    END IF

    CALL fraction_avg1(cv_field, cv_in, YAll)
    ! temp(:) = 0.0_pr
    temp(:) =  (u_p(:,n_eng)+0.5_pr*(SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2)*u_p(:,n_den)-SUM(u_p(:,n_mom(1):n_mom(dim))*u_prev(:,n_mom(1):n_mom(dim)),DIM=2)/u_prev(:,n_den)) &
              / (u_prev(:,n_den)* cv_field_prev(:)) & !Temperature' =(E_tot'-0.5rho' v^2-rhovv')/(rho cv_m)-(E_tot-0.5rho v^2)(rho'cv+rho cv')/(rho cv)^2
                -(u_prev(:,n_eng)-0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den))*(u_p(:,n_den)* cv_field_prev(:)+u_prev(:,n_den)* cv_field(:))/ (u_prev(:,n_den)* cv_field_prev(:))**2

  END FUNCTION calc_temperature_drhs


  ! Helper function to calculate the pressure from integrated variables
  PURE FUNCTION calc_dynamic_viscosity( ulocal, nlocal, ne_local )
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION(nlocal) :: calc_dynamic_viscosity

    REAL (pr), DIMENSION(nlocal) :: cp_field, R_field
    INTEGER :: l

    ! Calculating speed of sound
    ! ERIC: Scott R's formulation.  Why can't we calc this directly from gamma input array (would simplify the number of intermediate calcs)?
    cp_field(:) = cp_in(Nspec)
    R_field(:) = R_in(Nspec)
    IF (Nspec>1) cp_field(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*cp_in(Nspec) !cp_Nspec
    IF (Nspec>1) R_field(:) = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*R_in(Nspec) !R_Nspec
    DO l=1,Nspecm
       cp_field(:) = cp_field(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*cp_in(l) !cp
       R_field(:) = R_field(:) + ulocal(:,n_spc(l))/ulocal(:,n_den)*R_in(l) !R
    END DO
    calc_dynamic_viscosity(:) = mu_in(Nspec)

  END FUNCTION calc_dynamic_viscosity



  ! Helper function to calculate the nondimensionalized sutherland viscosity coefficient
  PURE FUNCTION calc_nondim_sutherland_visc( temperature, nlocal, s_const )
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT(IN)                           :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN)    :: temperature
    REAL (pr), INTENT (IN)                        :: s_const
    REAL (pr), DIMENSION(nlocal) :: calc_nondim_sutherland_visc

    calc_nondim_sutherland_visc(:) = (1.0_pr+s_const)/(temperature +s_const)*(temperature)**(1.5_pr)

  END FUNCTION calc_nondim_sutherland_visc


  ! Accessor to set the body force coefficient
  SUBROUTINE set_body_force( coeff, species, direction )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species, direction
    REAL (pr), INTENT(IN) :: coeff

    IF ( species .LE. Nspec .AND. direction .LE. dim  ) THEN
       gr_in( species + Nspec * (direction-1) ) = coeff
    ELSE
      CALL error("out of bounds setting of body force coeff")
    END IF

  END SUBROUTINE set_body_force

  ! Accessor to set the thermodynamic properties
  SUBROUTINE set_thermo_props( cp_loc, R_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: cp_loc, R_loc

    IF ( species .LE. Nspec ) THEN
       cp_in( species ) = cp_loc
       R_in( species ) = R_loc
       cv_in(species) = cp_loc - R_loc

       ! ERIC: are these consistency checks valid?
       !IF( ABS( gamm(species) - cp_in(species)/(cv_in(species)) ) .GT. 1.0e-12_pr ) CALL error("Nondimensionalized thermo properties not consistent")
    ELSE
      CALL error("out of bounds setting of thermo_props")
    END IF
  END SUBROUTINE set_thermo_props

  ! Accessor to set the dynamic viscosity
  SUBROUTINE set_dynamic_viscosity( mu_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: mu_loc
    IF ( species .LE. Nspec ) THEN
       mu_in( species ) = mu_loc
       IF(mu_in(species) .LE. 0.0_pr ) CALL error("Dynamic viscosity must be >= 0")
    ELSE
      CALL error("out of bounds setting of mu")
    END IF
  END SUBROUTINE set_dynamic_viscosity

  ! Accessor to set the conductivity
  SUBROUTINE set_conductivity( kappa_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: kappa_loc
    IF ( species .LE. Nspec ) THEN
       kk_in( species ) = kappa_loc
       IF(kk_in(species) .LE. 0.0_pr ) CALL error("Conductivity must be >= 0")
    ELSE
      CALL error("out of bounds setting of kappa")
    END IF
  END SUBROUTINE set_conductivity

  ! Accessor to set the diffusivity
  SUBROUTINE set_diffusivity( diff_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: diff_loc
    IF ( species .LE. Nspec ) THEN
       bD_in( species ) = diff_loc
       IF(bD_in(species) .LE. 0.0_pr ) CALL error("Diffusivity must be >= 0")
    ELSE
      CALL error("out of bounds setting of diffusivity")
    END IF
  END SUBROUTINE set_diffusivity

  ! Routines for species averaging
  SUBROUTINE fraction_avg1( avg, qty_in1, YAll )
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(Nspec), INTENT(IN) :: qty_in1
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: YAll
    REAL (pr), DIMENSION(nwlt),INTENT(INOUT) :: avg
    INTEGER :: l
    avg(:) = qty_in1(Nspec)*YAll(:,Nspec)
    DO l=1,Nspecm
       avg(:) = avg(:) + YAll(:,l) * qty_in1(l)
    END DO
  END SUBROUTINE fraction_avg1

  SUBROUTINE fraction_avg1_YAll( avg, qty_in1, YAll, ulocal )
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (Nspec),   INTENT (IN) :: qty_in1
    REAL (pr), DIMENSION (nwlt,ne), INTENT (IN) :: ulocal
    REAL (pr), DIMENSION (nwlt),    INTENT(INOUT) :: avg
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT) :: YAll
    INTEGER :: l
    DO l = 1,Nspecm
       YAll(:,l) = ulocal(:,n_spc(l))/ulocal(:,n_den) !Y_l = rho_i f_i/rho_whole
    END DO
    IF(Nspec>1) THEN
      YAll(:,Nspec) = (1.0_pr-SUM(YAll(:,1:Nspecm),DIM=2))  !Y_Nspec
    ELSE
      YAll(:,Nspec) = 1.0_pr
    END IF
    avg(:) = qty_in1(Nspec)*YAll(:,Nspec)
    DO l=1,Nspecm
       avg(:) = avg(:) + YAll(:,l) * qty_in1(l)
    END DO
  END SUBROUTINE fraction_avg1_YAll

  SUBROUTINE fraction_avg1_YAll_1D_Array_u( avg, qty_in1, YAll, ulocal, nlocal, ne_local )
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (Nspec), INTENT (IN) :: qty_in1
    REAL (pr), DIMENSION (nlocal*ne_local   ), INTENT (IN) :: ulocal
    REAL (pr), DIMENSION (nlocal),INTENT(INOUT) :: avg
    REAL (pr), DIMENSION (nlocal,Nspec), INTENT (INOUT) :: YAll
    INTEGER :: l, nlocal, ne_local
    INTEGER :: spc_shift(Nspecm), denshift
    spc_shift = nlocal*(n_spc(1:Nspecm)-1)
    denshift  = nlocal*(n_den-1)
    DO l = 1,Nspecm
       YAll(:,l) = ulocal(spc_shift(l)+1:spc_shift(l)+nlocal)/ulocal(denshift+1:denshift+nlocal) !Y_l = rho_i f_i/rho_whole
    END DO
    IF(Nspec>1) THEN
      YAll(:,Nspec) = (1.0_pr-SUM(YAll(:,1:Nspecm),DIM=2))  !Y_Nspec
    ELSE
      YAll(:,Nspec) = 1.0_pr
    END IF
    avg(:) = qty_in1(Nspec)*YAll(:,Nspec)
    DO l=1,Nspecm
       avg(:) = avg(:) + YAll(:,l) * qty_in1(l)
    END DO
  END SUBROUTINE fraction_avg1_YAll_1D_Array_u

  SUBROUTINE fraction_avg1_Ngas_only( avg, qty_in1, YAll )
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(Nspec),       INTENT(IN) :: qty_in1
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT)    :: YAll
    REAL (pr), DIMENSION(nwlt),      INTENT(INOUT) :: avg
    INTEGER :: l
    avg = 0.0_pr
    IF (Ngas>0) THEN
      DO l=1,Ngas
         avg(:) = avg(:) + YAll(:,l) * qty_in1(l)
      END DO
    END IF
  END SUBROUTINE fraction_avg1_Ngas_only

  SUBROUTINE fraction_avg2( avg, qty_in1, qty_in2, YAll )
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(Nspec), INTENT(IN) :: qty_in1, qty_in2
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT)    :: YAll
    REAL (pr), DIMENSION(nwlt,2), INTENT (INOUT) :: avg
    INTEGER :: l
    avg(:,1) = qty_in1(Nspec)*YAll(:,Nspec)
    avg(:,2) = qty_in2(Nspec)*YAll(:,Nspec)
    DO l=1,Nspecm
       avg(:,1) = avg(:,1) + YAll(:,l) * qty_in1(l)
       avg(:,2) = avg(:,2) + YAll(:,l) * qty_in2(l)
    END DO
  END SUBROUTINE fraction_avg2

  SUBROUTINE fraction_avg3( avg, qty_in1, qty_in2, qty_in3, YAll)
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(Nspec), INTENT(IN) :: qty_in1, qty_in2, qty_in3
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: YAll
    REAL (pr), DIMENSION(nwlt,3), INTENT (INOUT) :: avg
    INTEGER :: l

    avg(:,1) = qty_in1(Nspec)*YAll(:,Nspec)
    avg(:,2) = qty_in2(Nspec)*YAll(:,Nspec)
    avg(:,3) = qty_in3(Nspec)*YAll(:,Nspec)
    DO l=1,Nspecm
       avg(:,1) = avg(:,1) + YAll(:,l) * qty_in1(l)
       avg(:,2) = avg(:,2) + YAll(:,l) * qty_in2(l)
       avg(:,3) = avg(:,3) + YAll(:,l) * qty_in3(l)
    END DO

  END SUBROUTINE fraction_avg3

  SUBROUTINE Read_species()
    IMPLICIT NONE
    CHARACTER(LEN=256) :: numstrng
    INTEGER            :: i
! Allocate and initialize
    ALLOCATE(gr_in(1:Nspec*dim))
    gr_in(:) = 0.0_pr
    ALLOCATE(bD_in(1:Nspec))
    bD_in(:) = 0.0_pr
    ALLOCATE(mu_in(1:Nspec))
    mu_in(:) = 0.0_pr
    ALLOCATE(kk_in(1:Nspec))
    kk_in(:) = 0.0_pr
    ALLOCATE(MW_in(1:Nspec))
    MW_in(:) = 0.0_pr
    ALLOCATE(gamm(1:Nspec))
    gamm(:) = 1.0_pr
    ALLOCATE(cp_in(1:Nspec))
    cp_in(:) = 0.0_pr
    ALLOCATE(cv_in(1:Nspec))
    cv_in = 0.0_pr
    ALLOCATE(R_in (1:Nspec))
    R_in = 0.0_pr
    ALLOCATE(p0_in (1:Nspec))
    p0_in  = 0.0_pr
    ALLOCATE(rho_in (1:Nspec))
    rho_in = 0.0_pr
    ALLOCATE(C_sound_in(1:Nspec))
    C_sound_in = 0.0_pr
    ALLOCATE(spc_name  (1:Nspec))
    spc_name = 1
    ALLOCATE(spc_phase (1:Nspec)) !0 gas, 1 liquid
    spc_phase = 0
    ALLOCATE(spc_full_name(1:Nspec))
    spc_full_name = 'None'
    ALLOCATE(T_in(1:Nspec))
    T_in = 1.0_pr
    ALLOCATE(alpha_v_in(1:Nspec))
    alpha_v_in=0.0_pr

    Ngas = 0
    Nliq = 0
    CALL input_integer_vector('spc_name',spc_name(1:Nspec),Nspec,'stop',' species name')
    IF (par_rank.EQ.0) print*, spc_name, dominant_spc
    IF(ANY(spc_name.EQ.dominant_spc).EQ..FALSE.) CALL error('dominant component does not contain in the list of species')
    DO i = 1,Nspec
      ! MAT_PROP_LIB_PATH is defined in the main Makefile. It is path to properties files
      WRITE(numstrng,'(A,I2.2,A)') MAT_PROP_LIB_PATH, spc_name(i),'.txt'
      PRINT*,'Reading files',numstrng
      OPEN (1, FILE=numstrng, STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
      READ(1,*) spc_full_name(i)
      READ(1,*) spc_phase(i)
      READ(1,*) T_in  (i)  ! Important only for liquids
      READ(1,*) p0_in (i)  ! Important only for liquids
      READ(1,*) MW_in (i)  ! Important only for gases
      READ(1,*) mu_in (i)
      READ(1,*) kk_in (i)
      READ(1,*) bD_in (i)

      IF (spc_phase(i).EQ.1) THEN ! Liquid
        READ(1,*) rho_in(i)
        READ(1,*) C_sound_in(i)
        READ(1,*)  cp_in(i)
        READ(1,*)  alpha_v_in(i)
        R_in(i)  = 0.0_pr
        cv_in(i) = cp_in(i)
        gamm(i)  = 1.0_pr
      ELSE                       ! Gas
        READ(1,*) gamm(i)

        R_in (i) = 8.31_pr/MW_in(i)
        cv_in(i) = R_in(i)/(gamm(i)-1.0_pr)
        cp_in(i) = gamm(i)*cv_in(i)

        rho_in(i)= p0/(R_in(i)*T0)
        C_sound_in(i) = SQRT(gamm(i)*p0/rho_in(i))
        alpha_v_in(i) = 1.0_pr/T0  ! Not important for gases
        ! READ(1,*) rho_in(i)
        ! READ(1,*) C_sound_in(i)
        ! READ(1,*) cp_in(i)
        ! READ(1,*) cv_in(i)
      END IF
      IF ( gamm(i)  .LT. 1.0_pr ) CALL error('Gamma (heat capacity ratio) must be > 1 ')
      IF ( MW_in(i) .LT. 0.0_pr ) CALL error('Molecular weight must be > 0')

      ! Gas 0, Liquid 1
      IF (spc_phase(i) == 0 ) THEN
        Ngas=Ngas+1
      ELSE
        Nliq=Nliq+1
      END IF
      CLOSE(1)
    END DO
    CALL Print_dimensionless(REAL(spc_phase,pr),'before spc_phase')
    CALL Print_dimensionless(rho_in,'before rho_in')
    CALL Print_dimensionless(C_sound_in,'before C_sound_in')
    CALL Print_dimensionless(alpha_v_in,'before alpha_v_in')
    CALL Print_dimensionless(gamm,'before gamm')
    CALL Print_dimensionless(cp_in,'before cp_in')
    CALL Print_dimensionless(cv_in,'before cv_in')
    CALL Print_dimensionless(R_in, 'before R_in')
    CALL Print_dimensionless(mu_in, 'before mu_in')
    CALL Print_dimensionless(kk_in, 'before kk_in')
    CALL Print_dimensionless(bD_in, 'before bD_in')
  END SUBROUTINE Read_species

  SUBROUTINE sort_properties()
    IMPLICIT NONE
    REAL (pr), DIMENSION(Nspec) :: mu_loc, kk_loc, cp_loc, cv_loc, R_loc, MW_loc, gamm_loc
    REAL (pr), DIMENSION(Nspec) :: bD_loc, gr_loc, spc_name_loc, spc_phase_loc,rho_loc,C_sound_loc
    CHARACTER(LEN=20),DIMENSION(Nspec)  ::spc_full_name_loc
    INTEGER :: i,l

    IF (par_rank.EQ.0) THEN
      PRINT*, "Sorting of Components, first gases, then liquids"
    END IF

    l = 0
    DO i = 1,Nspec
      IF (spc_phase(i) == 0) THEN ! Gases are first
        l=l+1
        rho_loc(l)  = rho_in(i)
        mu_loc(l)   = mu_in(i)
        kk_loc(l)   = kk_in(i)
        cp_loc(l)   = cp_in(i)
        cv_loc(l)   = cv_in(i)
        R_loc(l)    = R_in(i)
        MW_loc(l)   = MW_in(i)
        gamm_loc(l) = gamm(i)
        bD_loc(l)   = bD_in(i)
        gr_loc(l)   = gr_in(i)
        C_sound_loc(l) = C_sound_in(i)
        spc_name_loc(l)  = spc_name(i)
        spc_phase_loc(l) = spc_phase(i)
        spc_full_name_loc(l) = spc_full_name(i)
      END IF
    END DO

    DO i = 1,Nspec
      IF (spc_phase(i) == 1) THEN ! Liquids are next
        l=l+1
        rho_loc(l)  = rho_in(i)
        mu_loc(l)   = mu_in(i)
        kk_loc(l)   = kk_in(i)
        cp_loc(l)   = cp_in(i)
        cv_loc(l)   = cv_in(i)
        R_loc(l)    = R_in(i)
        MW_loc(l)   = MW_in(i)
        gamm_loc(l) = gamm(i)
        bD_loc(l)   = bD_in(i)
        gr_loc(l)   = gr_in(i)
        C_sound_loc(l) = C_sound_in(i)
        spc_name_loc(l)  = spc_name(i)
        spc_phase_loc(l) = spc_phase(i)
        spc_full_name_loc(l) = spc_full_name(i)
      END IF
    END DO
    rho_in= rho_loc
    mu_in = mu_loc
    kk_in = kk_loc
    cp_in = cp_loc
    cv_in = cv_loc
    R_in  = R_loc
    MW_in = MW_loc
    gamm  = gamm_loc
    bD_in = bD_loc
    gr_in = gr_loc
    C_sound_in = C_sound_loc
    spc_name  = spc_name_loc
    spc_phase = spc_phase_loc
    spc_full_name = spc_full_name_loc
    PRINT*,"ORDER OF SPECIES:    ",spc_full_name
  END SUBROUTINE

  SUBROUTINE Define_dimensionless_vars()
    IMPLICIT NONE
    INTEGER :: i
    REAL(pr):: mu_0, cp_0, cv_0, R_0, kk_0, bD_0, gr_0, C_sound_0, rho_0, alpha_v0, v0
    REAL(pr):: floor, ceil
    floor = 10.0_pr**(-20)
    ceil  = 10.0_pr**( 20)
! Dimensionless numbers for all species
    ALLOCATE(Re_in(1:Nspec))
    ALLOCATE(Ec_cp_in(1:Nspec))
    ALLOCATE(Ec_cv_in(1:Nspec))
    ALLOCATE(Ec_R_in(1:Nspec))
    ALLOCATE(Sc_in(1:Nspec))
    ALLOCATE(Pr_in(1:Nspec))
    ALLOCATE(Ma_in(1:Nspec))
    ALLOCATE(Fr_in(1:Nspec))
    ALLOCATE(dens_ratio(1:Nspec))
    ALLOCATE(Z_rho(1:Nspec))
    ALLOCATE(Z_P(1:Nspec))
    ALLOCATE(Z_T(1:Nspec))
    ALLOCATE(S_l1(1:Nspec))
    S_l1 = 0.0_pr
    ! ALLOCATE(S_l2(1:Nspec))
    ! ALLOCATE(S_g1(1:Nspec))
    ! ALLOCATE(S_g2(1:Nspec))

    Z_P   = 0.0_pr
    Z_T   = 0.0_pr
    Z_rho = 0.0_pr
    DO i=1,Nspec
      IF (dominant_spc.EQ.spc_name(i)) THEN
        Print*, 'dominant_spc is ', spc_full_name(i)
        rho_0     = rho_in(i)
        mu_0      = mu_in(i)
        kk_0      = kk_in(i)
        bD_0      = bD_in(i)
        gr_0      = gr_in (i)
        C_sound_0 = C_sound_in(i)
        cp_0      = cp_in(i)      !
        cv_0      = cv_in(i)
        R_0       = R_in(i)

        v0        = Ma*C_sound_0
        Eu        = p0/(rho_0*v0**2)
        Ec_cp     = v0**2/(cp_0*T0)
        Ec_cv     = v0**2/(cv_0*T0)
        Ec_R      = v0**2/((R_0+floor)*T0)
        IF (ABS(R_in(i))< floor) THEN ! For liquids
          Ec_R = 1.0_pr
        END IF
      END IF
    END DO

    DO i=1,Nspec
      Re_in(i)     = Re*mu_0/mu_in(i)
      Ma_in(i)     = Ma*C_sound_0/C_sound_in(i)

      Sc_in(i)     = mu_in(i)/(rho_0*bD_in(i))
      Pr_in(i)     = mu_in(i)*cp_in(i)/kk_in(i)
      dens_ratio(i)= rho_in(i)/rho_0
      Ec_cp_in(i)  = v0**2/(cp_in(i)*T0)
      Ec_cv_in(i)  = v0**2/(cv_in(i)*T0)
      IF (ABS(R_in(i))>floor) THEN ! For gases
        Ec_R_in(i) = v0**2/( R_in(i)*T0)
      ELSE                         ! For liquids
        Ec_R_in(i) = ceil
      END IF
      IF (ABS(gr_in(i))>floor) THEN
        Fr_in(i)   = Fr*gr_0/gr_in(i)
      ELSE
        Fr_in(i)   = 1.0_pr
      END IF
    END DO

    DO i=Ngas+1,Nspec
      Z_P(i)   = Eu*Ma_in(i)**2
      Z_T(i)   = alpha_v_in(i)*T0*dens_ratio(i)
      Z_rho(i) = rho_in(i)/rho_0 -Z_P(i)*p0_in(i)/p0 + Z_T(i)*T_in(i)/T0
      S_l1(i)  = Eu*Z_T(i)
    END DO

    Print*, 'Eu = ', Eu
    Print*, 'v0 = ', v0
    CALL Print_dimensionless(Re_in,'Re')
    CALL Print_dimensionless(Re*(mu_0/rho_0)/(mu_in/rho_in),'Re_real')
    CALL Print_dimensionless(Ma_in,'Ma')
    CALL Print_dimensionless(Ec_cp_in,'Ec_cp_in')
    CALL Print_dimensionless(Ec_cv_in,'Ec_cv_in')
    CALL Print_dimensionless(Ec_R_in,'Ec_R_in')
    CALL Print_dimensionless(Sc_in,'Sc_in')
    CALL Print_dimensionless(mu_in/(rho_in*bD_in),'Sc_in_real')
    CALL Print_dimensionless(Pr_in,'Pr_in')
    CALL Print_dimensionless(Fr_in,'Fr_in')
    CALL Print_dimensionless(dens_ratio,'dens_ratio')
    CALL Print_dimensionless(Z_P,'Z_P')
    CALL Print_dimensionless(Z_T,'Z_T')
    CALL Print_dimensionless(Z_rho,'Z_rho')
    CALL Print_dimensionless(S_l1,'S_l1')

    rho_in     = rho_in/rho_0
    p0_in      = p0_in/p0
    T_in       = T_in/T0
    C_sound_in = C_sound_in/C_sound_0
    alpha_v_in = alpha_v_in*T0

    DO i = 1, Nspec
      !gas 0, liquid 1
      IF (spc_phase(i) == 0) THEN  ! for gases
        CALL set_thermo_props( 1.0_pr/Ec_cp_in(i), 1.0_pr/Ec_R_in(i), i )
      ELSE                         ! for liquids
        CALL set_thermo_props( 1.0_pr/Ec_cp_in(i), 0.0_pr           , i )
      END IF
      CALL set_diffusivity( 1.0_pr/Re_in(i)/Sc_in(i), i )
      CALL set_dynamic_viscosity( 1.0_pr/Re_in(i), i )
      CALL set_conductivity( 1.0_pr/Ec_cp_in(i)/Pr_in(i)/Re_in(i), i )
      IF (GRAV) CALL set_body_force(-grav_coeff/Fr_in(i), i, 1 )  !sign change for forcing in the positive x-direction
    END DO
    CALL Print_dimensionless(R_in,'R_in_')
    CALL Print_dimensionless(cp_in,'cp_in_')
    CALL Print_dimensionless(cv_in,'cv_in_')
    CALL Print_dimensionless(bD_in,'bD_in_')
    CALL Print_dimensionless(mu_in,'mu_in_')
    CALL Print_dimensionless(kk_in,'kk_in_')
    CALL Print_dimensionless(gr_in,'gr_in_')

    CALL Print_dimensionless(rho_in,'rho_in')
    CALL Print_dimensionless(C_sound_in,'C_sound_in')
    CALL Print_dimensionless(alpha_v_in,'alpha_v_in')
    CALL Print_dimensionless(gamm,'gamm')
  END SUBROUTINE Define_dimensionless_vars

  SUBROUTINE Print_dimensionless(A,S)
    REAL (pr), DIMENSION (Nspec):: A
    CHARACTER(LEN=*), INTENT(IN):: S
    INTEGER :: i
    DO i=1,Nspec
      IF (par_rank.EQ.0) PRINT*,S,'_',i,'=',A(i)
    END DO
  END SUBROUTINE

  FUNCTION FPressure_Linear_Liquid_For_Iterative(X1, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
    IMPLICIT NONE
    REAL (pr)     :: F, X1, inv_rho_liq, inv_rho_liqm
    INTEGER       :: l
    INTEGER,   INTENT(IN)         :: ind, ne_local, nlocal, n_spec
    REAL (pr), DIMENSION (Nspec)  :: Bt
    REAL (pr), DIMENSION (nlocal) :: props !R
    REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
    REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
    REAL (pr), DIMENSION (nlocal,Nspec   ),    INTENT(IN):: YAll

    F = 0.0_pr
    STOP
    ! inv_rho_liq = 0.0_pr
    ! IF (case_component.NE.3) THEN
    !   DO l = Ngas+1, Nspec
    !     inv_rho_liq = inv_rho_liq + YAll(ind,l)/(rho_in(l)+F_hydra*(1.0_pr/C_sound_in(l))**2*(X1-1.0_pr) &
    !               -F_alpha*rho_in(l)*alpha_v_in(l)*(VelTemp(ind,dim+1)-1))
    !     IF (l.EQ.Nspecm.AND.case_component.EQ.2) inv_rho_liqm = inv_rho_liq
    !   END DO
    ! END IF
    !
    ! IF (case_component.NE.2) THEN
    !   F = F_heat*VelTemp(ind,dim+1)*props(ind)/(dens_ratio_l/ulocal(ind,n_den) - inv_rho_liq)
    ! ELSE
    !   F = (C_sound_in(Nspec)**2/F_hydra)*(YAll(ind,Nspec)+inv_rho_liqm-(dens_ratio_l/ulocal(ind,n_den))*(rho_in(Nspec)+F_hydra*(1.0_pr/C_sound_in(Nspec))**2*(X1-1.0_pr) &
    !             -F_alpha*rho_in(Nspec)*alpha_v_in(Nspec)*(VelTemp(ind,dim+1)-1)) )
    ! END IF

  END FUNCTION FPressure_Linear_Liquid_For_Iterative

  FUNCTION FPressure_Linear_Liquid(P, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
    IMPLICIT NONE
    INTEGER       :: l
    INTEGER,   INTENT(IN) :: ind, ne_local, nlocal, n_spec
    REAL (pr), INTENT(IN) :: P
    REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
    REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
    REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
    REAL (pr), DIMENSION (n_spec)  :: Bt
    REAL (pr), DIMENSION (nlocal) :: props !R
    REAL (pr)     :: F

    F = 0.0_pr
    IF (case_component.NE.3) THEN
      DO l = Ngas+1, Nspec
        F = F + YAll(ind,l)/Density_liquid_for_particular_spc_and_ind(P, VelTemp(ind,dim+1), l)
      END DO
    END IF
    IF (case_component.NE.2) THEN
      F = F + VelTemp(ind,dim+1)*props(ind)/P/Eu
    END IF
    F = F - 1.0_pr/ulocal(ind,n_den)

  END FUNCTION FPressure_Linear_Liquid

  FUNCTION dFPressure_Linear_Liquid(P, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(dF)
    IMPLICIT NONE
    INTEGER       :: l
    INTEGER,   INTENT(IN) :: ind, ne_local, nlocal, n_spec
    REAL (pr), INTENT(IN) :: P
    REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
    REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
    REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
    REAL (pr), DIMENSION (n_spec)  :: Bt
    REAL (pr), DIMENSION (nlocal) :: props !R
    REAL (pr)     :: dF
    dF = 0.0_pr

    IF (case_component.NE.3) THEN
      DO l = Ngas+1, Nspec
        dF = dF - (YAll(ind,l)/Density_liquid_for_particular_spc_and_ind(P, VelTemp(ind,dim+1), l)**2)*Z_P(l)
      END DO
    END IF
    IF (case_component.NE.2) THEN
      dF = dF - VelTemp(ind,dim+1)*props(ind)/P**2/Eu
    END IF

  END FUNCTION dFPressure_Linear_Liquid

  FUNCTION FPressure_Linear_Liquid_Arr(P, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
    IMPLICIT NONE
    INTEGER       :: l
    INTEGER,   INTENT(IN):: ne_local, nlocal, n_spec
    REAL (pr), DIMENSION (nlocal), INTENT(IN)::props, P !R
    REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
    REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
    REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
    REAL (pr), DIMENSION (nlocal) :: F

    F = 0.0_pr
    IF (case_component.NE.3) THEN
      DO l = Ngas+1, Nspec
        F = F + YAll(:,l)/Density_liquid_for_particular_spc (P, VelTemp(:,dim+1), l, ne_local, nlocal)
        ! F = F + MIN_ARR(YAll(:,l),nlocal)/Density_liquid_for_particular_spc (P, VelTemp(:,dim+1), l, ne_local, nlocal)
      END DO
    END IF
    IF (case_component.NE.2) THEN
      F = F + VelTemp(:,dim+1)*props(:)/P/Eu
      ! F = F + VelTemp(:,dim+1)*MIN_ARR(props(:),nlocal)/P/Eu
    END IF
    F = F - 1.0_pr/ulocal(:,n_den)

  END FUNCTION FPressure_Linear_Liquid_Arr

  FUNCTION dFPressure_Linear_Liquid_Arr(P, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(dF)
    IMPLICIT NONE
    INTEGER       :: l
    INTEGER,   INTENT(IN):: ne_local, nlocal, n_spec
    REAL (pr), DIMENSION (nlocal),    INTENT(IN):: props, P !R
    REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
    REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
    REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
    REAL (pr), DIMENSION (nlocal) :: dF

    dF = 0.0_pr
    IF (case_component.NE.3) THEN
      DO l = Ngas+1, Nspec
        dF = dF - (YAll(:,l)/Density_liquid_for_particular_spc (P, VelTemp(:,dim+1), l, ne_local, nlocal)**2)*Z_P(l)
        ! dF = dF - (MIN_ARR(YAll(:,l),nlocal)/Density_liquid_for_particular_spc (P, VelTemp(:,dim+1), l, ne_local, nlocal)**2)*Z_P(l)
      END DO
    END IF
    IF (case_component.NE.2) THEN
      dF = dF - VelTemp(:,dim+1)*props(:)/P**2/Eu
      ! dF = dF - VelTemp(:,dim+1)*MIN_ARR(props(:),nlocal)/P**2/Eu
    END IF

  END FUNCTION dFPressure_Linear_Liquid_Arr

  FUNCTION MIN_ARR(A, nlocal) RESULT(A_new)
    IMPLICIT NONE
    INTEGER       :: l
    INTEGER,   INTENT(IN):: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(IN):: A
    REAL (pr), DIMENSION (nlocal)            :: A_new

    WHERE (A<0.0_pr)
      A_new = 0.0_pr
    END WHERE

  END FUNCTION MIN_ARR

  FUNCTION IterativeMethod(X_guess, Fun, props, ulocal, VelTemp, YAll, nlocal, ne_local, eps) RESULT(X_new)
    IMPLICIT NONE
    INTEGER   :: i,ne_local, nlocal,iter
    REAL (pr) :: eps, X_old
    REAL (pr), DIMENSION (nlocal) :: X_guess, X_new
    REAL (pr), DIMENSION (nlocal) :: props !cp,R,nothing
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelTemp
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal

    INTERFACE
      FUNCTION Fun (X1, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
        USE wlt_vars
        USE precision
        IMPLICIT NONE
        INTEGER       :: ne_local, nlocal,n_spec, ind
        REAL (pr)     :: F, X1
        REAL (pr), DIMENSION (nlocal) :: props !R
        REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
        REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
        REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
        END FUNCTION Fun
    END INTERFACE

    ! print*,'X=',X
    ! print*,'end X, nlocal=',nlocal
    PRINT*,'CORRECT iterative function'
    STOP

      DO i = 1, nlocal
        iter = 0
        X_old = X_guess(i)
        X_new(i) = Fun(X_old, i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
        DO WHILE(ABS(X_new(i) - X_old)>tol_EOS)
          X_old = X_new(i)
          !print*, 'prVTY:',props(i), VelTemp(i,:),YAll(i,:)
          X_new(i) = Fun(X_old, i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
          iter = iter + 1
          ! print*, i, iter, X(i), IterativeMethod(i)
        END DO

      END DO
  END FUNCTION IterativeMethod


  FUNCTION NEWTON(X_guess, Fun, dFun, props, ulocal, VelTemp, YAll, nlocal, ne_local) RESULT(X_new)
    IMPLICIT NONE
    INTEGER    :: i,ne_local, nlocal,iter, iterup
    REAL (pr)  :: Fun_val
    REAL (pr), DIMENSION(nlocal), INTENT(IN)  :: X_guess
    REAL (pr), DIMENSION(nlocal)  :: Xo, X_new!,Fun,dFun
    REAL (pr), DIMENSION (nlocal) :: props !cp,R,nothing
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelTemp
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal

    INTERFACE

      FUNCTION Fun (P, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(F)
        USE wlt_vars
        USE precision
        IMPLICIT NONE
        INTEGER,   INTENT(IN) :: ind, ne_local, nlocal, n_spec
        REAL (pr), INTENT(IN) :: P
        REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
        REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
        REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
        REAL (pr), DIMENSION (n_spec)  :: Bt
        REAL (pr), DIMENSION (nlocal)  :: props !R
        REAL (pr)     :: F
      END FUNCTION Fun
      FUNCTION dFun(P, ind, props, ulocal, VelTemp,YAll, nlocal, ne_local, n_spec) RESULT(dF)
        USE wlt_vars
        USE precision
        IMPLICIT NONE
        INTEGER       :: l
        INTEGER,   INTENT(IN) :: ind, ne_local, nlocal, n_spec
        REAL (pr), INTENT(IN) :: P
        REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
        REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
        REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
        REAL (pr), DIMENSION (n_spec) :: Bt
        REAL (pr), DIMENSION (nlocal) :: props !R
        REAL (pr)     :: dF
      END FUNCTION dFun
    END INTERFACE

    iterup = 0
    X_new  = X_guess
    DO i = 1, nlocal
      iter = 0
      ! print*,'P0=',X_new, ' T0=', VelTemp(i,dim+1), ' YAll=', YAll(i,:), ' R=',props(i)
      Fun_val = Fun(X_new(i), i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
      ! print*,'=========================================================end i=', i
      DO WHILE(ABS(Fun_val)>tol_EOS.AND.iter<max_iter_EOS)
        X_new(i) = X_new(i) - Fun_val/dFun(X_new(i), i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
        ! print*, 'prVTY:',props(i), VelTemp(i,:),YAll(i,:)
        ! Print*, "newton,X",NEWTON(i),X(i), " iter=",iter, ", i=", i, ", x=",NEWTON(i),' f=',Fun(X(i), i, props, ulocal, VelTemp, YAll, nlocal, ne_local),' df=',dFun(X(i), i, props, ulocal, VelTemp, YAll, nlocal, ne_local)
        Fun_val = Fun(X_new(i), i, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
        iter = iter + 1
      END DO
      IF (iter>iterup) iterup = iter
    END DO

    ! PRINT*, 'Max number of iteration in pressure', iterup
  END FUNCTION NEWTON
!===============================================================================


  FUNCTION NEWTON_ARR(X_guess, Fun, dFun, props, ulocal, VelTemp, YAll, nlocal, ne_local) RESULT(X_new)
    IMPLICIT NONE
    INTEGER   :: i, ne_local, nlocal, iter, iterup
    REAL (pr), DIMENSION (nlocal), INTENT(IN)  :: X_guess
    REAL (pr), DIMENSION (nlocal)  :: X_new, Fun_val
    REAL (pr), DIMENSION (nlocal) :: props !R
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelTemp
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr)                          :: maxFun_Val
    INTERFACE
        FUNCTION Fun(P,props, ulocal, VelTemp, YAll, nlocal, ne_local, n_spec) RESULT(F)
          USE wlt_vars
          USE precision
          IMPLICIT NONE
          INTEGER,   INTENT(IN):: ne_local, nlocal, n_spec
          REAL (pr), DIMENSION (nlocal), INTENT(IN)::props, P !R
          REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
          REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
          REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
          REAL (pr), DIMENSION (nlocal) :: F
        END FUNCTION Fun
        FUNCTION dFun(P, props, ulocal, VelTemp, YAll, nlocal, ne_local, n_spec) RESULT(F)
          USE wlt_vars
          USE precision
          IMPLICIT NONE
          INTEGER,   INTENT(IN):: ne_local, nlocal, n_spec
          REAL (pr), DIMENSION (nlocal), INTENT(IN)::props, P !R
          REAL (pr), DIMENSION (nlocal,ne_local),    INTENT(IN):: ulocal
          REAL (pr), DIMENSION (nlocal,dim+1   ),    INTENT(IN):: VelTemp
          REAL (pr), DIMENSION (nlocal,n_spec  ),    INTENT(IN):: YAll
          REAL (pr), DIMENSION (nlocal) :: F
        END FUNCTION dFun
    END INTERFACE
    iterup = 0
    iter   = 0
    X_new  = X_guess
    ! CALL PRINT_MINMAX_ARRAY(X_new,'X_new')
    Fun_val = Fun(X_new, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
    ! CALL PRINT_MINMAX_ARRAY(Fun_val,'Fun_val')
    maxFun_Val = MAXVAL(ABS(Fun_val))
    CALL parallel_global_sum( REALMAXVAL=maxFun_Val )
    ! print*,maxFun_Val
    DO WHILE(maxFun_Val>tol_EOS.AND.iter<max_iter_EOS)
      X_new = X_new - Fun_val/dFun(X_new, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
      ! CALL PRINT_MINMAX_ARRAY(X_new,'X_new')
      Fun_val = Fun(X_new, props, ulocal, VelTemp, YAll, nlocal, ne_local, Nspec)
      ! CALL PRINT_MINMAX_ARRAY(Fun_val,'Fun_val')
      maxFun_Val = MAXVAL(ABS(Fun_val))
      CALL parallel_global_sum( REALMAXVAL=maxFun_Val )
      ! print*,maxFun_Val
      iter = iter + 1
    END DO
    IF (iter>iterup) iterup = iter
    ! PRINT*, 'Max number of iteration in pressure', iterup
  END FUNCTION NEWTON_ARR





  ! densities of liquid and gases
  FUNCTION Density_gas(P, T, ne_local, nlocal) RESULT(rho)
    IMPLICIT NONE
    INTEGER                    :: ne_local, nlocal, l
    REAL (pr), DIMENSION (nlocal) :: P, T
    REAL (pr), DIMENSION (nlocal, Ngas) :: rho
    IF (Ngas>0) THEN
      DO l=1,Ngas
        rho(:,l) = Density_gas_for_particular_spc (P, T, l, ne_local, nlocal)
      END DO
    ELSE
      rho = 0.0_pr
    END IF
  END FUNCTION Density_gas

  FUNCTION Density_liquid(P, T, ne_local, nlocal) RESULT(rho)
    IMPLICIT NONE
    INTEGER                    :: ne_local, nlocal, l
    REAL (pr), DIMENSION (nlocal) :: P, T
    REAL (pr), DIMENSION (nlocal, Nliq) :: rho
    IF (Nliq>0) THEN
      DO l=Ngas+1,Nspec
        rho(:,l-Ngas) = Density_liquid_for_particular_spc (P, T, l, ne_local, nlocal)
      END DO
    ELSE
      rho = 0.0_pr
    END IF
    ! CALL PRINT_MINMAX_ARRAY(P,'P liq after')
    ! CALL PRINT_MINMAX_ARRAY(T,'T liq af')
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(rho,'rho liq af',Nliq)
  END FUNCTION Density_liquid

  FUNCTION Density_liquid_for_particular_spc(P, T, l, ne_local, nlocal) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN)                     :: ne_local, nlocal, l
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: P, T
    REAL (pr), DIMENSION (nlocal) :: rho
    rho = Z_rho(l) + Z_P(l)*P(:) - Z_T(l)*T(:)
    ! CALL PRINT_MINMAX_ARRAY(P,'P liq')
    ! CALL PRINT_MINMAX_ARRAY(T,'T liq')
    ! CALL PRINT_MINMAX_ARRAY(rho,'rho liq')

  END FUNCTION Density_liquid_for_particular_spc

  FUNCTION Density_gas_for_particular_spc(P, T, l, ne_local, nlocal) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN)                     :: ne_local, nlocal, l
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: P, T
    REAL (pr), DIMENSION (nlocal) :: rho
    rho = Eu*P(:)/(T(:)*R_in(l))
    ! CALL PRINT_MINMAX_ARRAY(P,'P gas')
    ! CALL PRINT_MINMAX_ARRAY(T,'T gas')
    ! CALL PRINT_MINMAX_ARRAY(rho,'rho gas')
  END FUNCTION Density_gas_for_particular_spc

  FUNCTION Density_liquid_for_particular_spc_and_ind(P, T, l) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: P, T
    REAL (pr)             :: rho
    rho = Z_rho(l) + Z_P(l)*P - Z_T(l)*T
  END FUNCTION Density_liquid_for_particular_spc_and_ind

  FUNCTION Density_gas_for_particular_spc_and_ind(P, T, l) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: P, T
    REAL (pr)             :: rho
    ! print*, 'Eu=', Eu, 'R_in(l)=', R_in(l)
    rho = Eu*P/(T*R_in(l))
  END FUNCTION Density_gas_for_particular_spc_and_ind



  FUNCTION Random_center (number_of_centers, min_length, coord_min, coord_max, x_phys_limits) RESULT(coord)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: number_of_centers
    REAL (pr), INTENT(IN) :: min_length
    REAL (pr)             :: normalized_min_length
    REAL (pr), DIMENSION (dim) :: coord_min, coord_max, coord_expand
    REAL (pr), DIMENSION (dim,number_of_centers) :: coord
    REAL (pr), DIMENSION (2,dim) :: x_phys_limits
    INTEGER,   DIMENSION (number_of_centers)  :: seed
    INTEGER :: i, j, iter
    CALL RANDOM_SEED(size = dim)
    seed = 1
    CALL RANDOM_SEED(PUT = seed)
    CALL RANDOM_NUMBER(coord(:,1)) !between 0 and 1


    coord_expand = ABS(coord_max-coord_min)
    normalized_min_length = min_length/SQRT(SUM(coord_expand**2))
    i=2
    iter = 0
    DO WHILE(i.LE.number_of_centers.AND.i.GT.1)
      iter = iter + 1
      CALL RANDOM_NUMBER(coord(:,i))
      DO j=1,i-1
        IF (SQRT(SUM((coord(:,i)-coord(:,j))**2))<normalized_min_length) THEN !.OR.ANY(coord(:,i)-normalized_min_length.LE.x_phys_limits(1,:)).OR.ANY(coord(:,i)+normalized_min_length.GE.x_phys_limits(2,:))
          IF (iter>10**6) THEN
            PRINT*, 'iteration more than 10**6, choose less min_length'
            STOP
          END IF
          i =i - 1
          EXIT
        END IF
      END DO
      i=i+1
    END DO
    coord = SPREAD(coord_expand, DIM=2, NCOPIES=number_of_centers)*coord + SPREAD(coord_min, DIM=2, NCOPIES=number_of_centers)

  END FUNCTION
END MODULE equations_compressible
