MODULE multi_component_phase_vars

  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE Level_Set

  ! Variable indices
  INTEGER               :: &
    n_den   = 0, &  ! Density
    n_eng   = 0, &  ! Energy
    n_eon   = 0, &  ! Specific Energy
    n_prs   = 0, &  ! Pressure
    n_dpdx  = 0, &  ! dp/dx
    n_buoy  = 0, &  ! Buoyancy
    n_temp  = 0, &  ! Temperature
    n_mvort = 0, &  ! Magnitude of vorticity
    n_mvel  = 0, &  ! Magnitude of velocity
    n_mods  = 0, &  ! Modulus of strain rate
    n_qcrit = 0, &  ! Q-criterion (vortex visualizatin)
    n_divu  = 0, &  ! Divergence of velocity
    n_DivDivOmega = 0,&! Div Div of cappillary tensor
    n_util_eq = 0
  INTEGER, ALLOCATABLE  :: &
    n_mom(:),  &     ! Momentum vector
    n_spc(:),  &     ! Species mass fraction array
    n_son(:),  &     ! Species fraction array ( rho * phi / rho )
    n_vel(:),  &     ! Velocity
    n_cvort(:),&     ! Components of vorticity
    n_gdy(:),  &     ! Gradient of species fraction
    n_Omega(:,:)     ! Omega = g(I-n*n), registered only upper triangular of the matrix
  INTEGER :: Nspec! Nspec - number of species,
  ! COMMON /Nspec_dim/Nspec

  INTEGER              :: &
    Nspecm = 0,  &       ! Nspecm - number of species arrays (Nspec - 1),
    Ngas   = 0,  &       ! Ngas - number of gas components,
    Nliq   = 0           ! Nliq=Nspec-Ngas - number of liquid components

  INTEGER               :: &
    n_den_avg   = 0, &  ! Density
    n_eng_avg   = 0     ! Energy
  INTEGER, ALLOCATABLE  :: &
    n_mom_avg(:), &     ! Momentum vector
    n_spc_avg(:)        ! Species mass fraction array

  ! Public variables

  ! Properties
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: mu_in, kk_in, cp_in, cv_in, R_in, MW_in, gamm, C_sound_in
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: bD_in, gr_in, rho_in, p0_in, alpha_v_in, T_in
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: Re_in, Ec_cp_in, Ec_cv_in, Ec_R_in, Sc_in, Pr_in, Ma_in, Fr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:,:)   :: Ca_in
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: Z_rho, Z_P, Z_T, dens_ratio
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: S_l1 ! Factors in the sound formula
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: pressure_prev,pressure_p, sound_prev, Temp_prev, Temp_p, Cv_mix_prev, Cv_mix_p, rho_mix
  REAL (pr), ALLOCATABLE, DIMENSION (:,:)   :: rho_prev, rho_p, YAll_prev, YAll_p
  REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: grad_YAll_prev
  REAL (pr), ALLOCATABLE, DIMENSION (:,:)   :: sigma
  REAL (pr), ALLOCATABLE, DIMENSION (:,:)   :: Y_inj
  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: rho_inj
  INTEGER,   ALLOCATABLE, DIMENSION (:)     :: spc_name, spc_phase, spc_EOS
  REAL (pr) :: Re, Fr, Ma, Eu=1, Ec_cp, Ec_cv, Ec_R
  REAL (pr) :: p0, T0, grav_coeff
  REAL (pr) :: tol_EOS = 10.0E-9_pr
  INTEGER   :: max_iter_EOS = 100                            ! max iteration for solving pressure equation
  INTEGER   :: dominant_spc = 1, dominant_ind = 1              ! which species is dominant. default first species and first liquid if both exists
  LOGICAL   :: NS =.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL   :: NSdiag =.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL   :: GRAV =.FALSE. ! if GRAV=.TRUE. - include gravit
  LOGICAL   :: SURF_TENSION =.FALSE. ! if SURF_TENSION=.TRUE. - include Surface tension
  LOGICAL   :: THERMODIFFUSION =.TRUE.
  CHARACTER(LEN=20), ALLOCATABLE, DIMENSION (:) :: spc_full_name
  INTEGER :: case_component
  ! Private variables
  REAL (pr) :: MAreport, CFLreport, CFLnonl, CFLconv, CFLacou, CFLvisc, CFLthrm, CFLspec, CFLvort, CFLmods, maxsos, minsos  ! ERIC: why are these global in the module?
  REAL (pr) :: obj_radius = 0.1, delta_in = 0.001, delta_f = 0.001
  INTEGER :: methpd
  INTEGER :: dervFlux
  LOGICAL :: ComboIMEXRK
  LOGICAL :: boundY, splitFBpress, stepsplit
  REAL (pr) :: visccfl, imexcfl
  LOGICAL :: convcfl, bonusCFL

  INTEGER :: kinevisc

  INTEGER :: viscmodel = 0 ! possibly combine with kinevisc
  INTEGER, PARAMETER :: &
    viscmodel_const = 0, & ! Constant viscosity
    viscmodel_sutherland = 1    ! Sutherland's law

  REAL (pr) :: sutherland_const  ! Sutherland temperature


  ! Variables control
  INTEGER :: adaptMagVort = 0, adaptComVort = 0, adaptMagVel = 0, adaptNormS = 0, adaptGradY = 0, adaptbuoy = 0
  INTEGER :: adaptden = 0, adaptmom = 0, adapteng = 0, adaptspc = 0, adaptprs = 0, adapttmp = 0
  INTEGER :: adaptDivU = 0, adaptOmega = 0, adaptDivDivOmega = 0, adaptdpdx = 0
  LOGICAL :: adaptvelonly = .FALSE., adaptspconly = .FALSE., adaptengonly = .FALSE.
  REAL (pr) :: magVortScale=1.0_pr, comVortScale=1.0_pr, magVelScale=1.0_pr, normSScale=1.0_pr, gradYScale=1.0_pr, buoyScale=1.0_pr
  REAL (pr) :: denScale=1.0_pr, momScale=1.0_pr, engScale=1.0_pr, specScale=1.0_pr, prsScale=1.0_pr, dpdxScale=1.0_pr, tempScale=1.0_pr
  REAL (pr) :: divUScale=1.0_pr, OmegaScale=1.0_pr, DivDivOmegaScale=1.0_pr
  LOGICAL :: saveMagVort = .FALSE., saveComVort = .FALSE., saveMagVel = .FALSE., saveNormS = .FALSE., saveGradY = .FALSE., savebuoys = .FALSE., savetmp = .FALSE.  !!!!
  LOGICAL :: saveQCrit = .FALSE., saveDivU = .FALSE., saveOmega = .FALSE., saveDivDivOmega = .FALSE., savedpdx  = .FALSE.
  LOGICAL :: saveReyAvgInt = .FALSE.   ! Save Reynolds averaged integrated variables
  INTEGER :: vel_vect_scale = 0        ! Scale for the velocity vector, defaults to the main scale selection

  REAL (pr) :: avg_timestart = 0.0_pr
  LOGICAL   :: restart_ReyAvg = .FALSE., fluct_scales_vel = .FALSE.
  LOGICAL,   PUBLIC :: inject_source_term =.FALSE.
  LOGICAL,   PUBLIC :: debug_eq_compr =.FALSE.
  REAL (pr) :: delta = 0.001
  ! REAL(pr) :: level_set_delta, level_set_alpha, level_set_beta
  LOGICAL  :: divTflag = .FALSE.
END MODULE multi_component_phase_vars
