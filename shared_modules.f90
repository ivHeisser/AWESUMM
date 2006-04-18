!**************************************************************
! Begin shared module
!**************************************************************
MODULE precision
  IMPLICIT NONE
  INTEGER, PARAMETER, PUBLIC :: pr = KIND (1.0d0)
END MODULE precision
!******************************************
!  nwlt - # of active grid points
!  nwltMbc - # of active grid poits minus boundary points (used in Krylov time intergration routine)
!  told is used by Krylov time integration routine when RHS is explicitely time dependend
!*****************************************
MODULE sizes
  USE precision
  PUBLIC
  INTEGER ::  nwlt,nwltMbc,nwltj
  INTEGER ::  nwlt_p_ghost   ! # avtive wavelets plus all the ghost points
  INTEGER   :: nwlt_old, nwltj_old
  REAL (pr) :: told
END MODULE sizes
!************** Variables defining wavelet transfrom and derivative calculations
! n_prdct - order for predict stage
! n_updt - order of update stage 
! n_diff - order of derivative operator
! j_mx maxe wavelet level
! j_mn min wavelet level
! j_init min wavelet level during reading any initial data and intial grid adaptation
! j_lev - maximum level of resolution 
! J_full - level below which all grid points are present (not uses defined), for faster derivative calculation              
! dim - dimensionality of the problem, 2 or 3
! nbhd - parameter for finding nearest points, used for derivative calculations
! n_df - the code has n_df+1 families of derivateives (upwind, downwind, central) * (low and high order) 
!        low order is used for V-cycle in elliptic solver
! mxyz(3) - # of points on the coarsest level in corresponding directions
! nxyz(3) - # of points at the finest level at coresponding directions
! prd(3) - 0 - non-periodic, 1 -periodic - in corresponding directions
! grid(3) - 0 -uniform grid, 1 - non-uniform grid in correspondign directions
! n_assym_**** - maximum assymetry allowed in the interpolation stencil for inner points 
!               ( used to reduce order of near boundary wlts)
! n_assym_****_bnd - maximum assymetry allowed in the interpolation stencil for boundary points
!                   ( used to reduce order of boundary wlts)
! nd_assym_*** - the same for derivative calcualtion
! upwind, downwind - vectors of dimension n_df+1 that define derivative operators, i.e. upwind and downwind biased 
! ibnd - defines the order of the boundaries (1-xmin,2-xmax,3-ymin,4-ymax,5-zmin,6-zmax), e.g. 132465
! nbnd - # of points on each boundary
! ibc - denotes wheter boundary algebraic or evolution type (not in use curently)
! xyzlimits(2,3)  - x,y,z domain min-max limits
! xyzzone(2,3)  - x, y, z, min-max limits where grid refinement is allowed, 
!                 outside of this zone the gird is uniform set to j_mn level.
! j_mx maxe wavelet level
! j_mn min wavelet level
! j_init min wavelet level during reading any initial data and intial grid adaptation
!*********************************************************
MODULE wlt_vars
  USE precision
  PUBLIC
  INTEGER ::  n_prdct, n_updt, n_diff
  INTEGER ::  j_lev, j_full
  INTEGER ::  dim
  INTEGER, PARAMETER ::  nbhd = 1, n_df = 5
  INTEGER, DIMENSION(3) :: mxyz, prd, grid
  INTEGER, DIMENSION(0:1) ::  n_assym_prdct, n_assym_updt,n_assym_prdct_bnd,n_assym_updt_bnd
  INTEGER, DIMENSION(0:n_df) ::  nd_assym, nd_assym_bnd, nd2_assym, nd2_assym_bnd
  INTEGER, DIMENSION(0:n_df) ::  upwind = (/0,0,1,1,0,0/), downwind = (/0,0,0,0,1,1/) !Note if upwind=1, downwind=0 or vise versa
  LOGICAL :: BNDzone
  ! OLEG: need to make flexible dimension and not hardwired
  INTEGER , DIMENSION(6)::  ibnd, nbnd, ibc 
  REAL (pr)  :: eps ! threshold epsilon   !made global for sgs_model access DG 2/2004
  REAL (pr), DIMENSION (:), ALLOCATABLE, SAVE :: scaleCoeff
  REAL (pr), DIMENSION (2,3) :: xyzlimits,xyzzone
  !--------------------------------------------------------
  INTEGER ,PARAMETER :: WLT_TRNS_FWD = 1         ! FLAG forward wlt transform
  INTEGER ,PARAMETER :: WLT_TRNS_INV = -1        ! FLAG inverse wlt transform
  INTEGER ,PARAMETER :: WLT_TRNS_INV_wGHOST = -2 ! FLAG inverse wlt transform using ghost points
  !-------------------------------------------------------- 
  INTEGER ,PARAMETER :: DB_TYPE_LINES = 1,         & ! define DB type lines
                        DB_TYPE_WRK = 2,           & ! define DB type wrk
                        DB_TYPE_TREE_C = 3,        & ! define DB type tree based on C
                        DB_TYPE_TREE_F = 4,        & ! define DB type tree basedon FORTRAN
                        DB_TYPE_TREE_F_VIRTUAL = 5   ! define DB type virtual tree based on FORTRAN
  !------------------- need to be moved out to wavelet_3d_wrk, but fft does not work
  INTEGER, PUBLIC ::  jd
  INTEGER, DIMENSION(3), PUBLIC :: nxyz
END MODULE wlt_vars
MODULE wlt_filt_mask
  USE precision
  PUBLIC
  INTEGER :: mdl_filt_type_grid, mdl_filt_type_test !type of mdl filters (input )
  REAL (pr), DIMENSION (:), ALLOCATABLE, SAVE :: u_g_mdl_gridfilt_mask, u_g_mdl_testfilt_mask
  LOGICAL :: ExplicitFilter   !apply grid filter as an explicit filter each time step
  LOGICAL :: ExplicitFilterNL !apply grid filter as an explicit filter to the non-linear term
END MODULE wlt_filt_mask
!****************** variables used for elliptic solver
MODULE elliptic_vars
  USE precision
  PUBLIC
  REAL (pr), SAVE :: w0, w1, w2, w3, w4, alph  
  INTEGER, SAVE :: kry_p, len_bicgstab, len_iter
  INTEGER, SAVE :: kry_p_coarse, len_bicgstab_coarse
  LOGICAL :: GMRESflag, BiCGSTABflag, IterMeth
  LOGICAL :: zero_mean ! T- enforce zero mean for 1:dim first variables (velocity usually), F- do nothing
END MODULE elliptic_vars
!************* miscelaneous shaed variables, like filenames
MODULE misc_vars
  PUBLIC
  INTEGER :: timescl ! global time scaling, set to 1.0 by default
  INTEGER ,PARAMETER :: hdr_buf_len = 1024 !length of ascii solution file header
  CHARACTER (LEN=64)  ::  file_gen
  CHARACTER (LEN=256) ::  file_name
  CHARACTER (LEN=64)  ::  file_cwlt, file_fwlt, file_dfwlt, file_nwlt
  CHARACTER (LEN=64)  ::  file_conv,file_cwlt_vort
  CHARACTER (LEN=4)   ::  it_string !string version of current iteration
  LOGICAL :: datafile_formatted ! set formated vs unformattred writes..
END MODULE misc_vars
!--------------- this module is face out and all variables have been moved to other modules
!!$MODULE share_vars
!!$  USE precision
!!$  PUBLIC
!!$END MODULE share_vars
!
MODULE field
  USE precision
  PUBLIC
  REAL (pr), DIMENSION (:,:), ALLOCATABLE, SAVE ::  u, u_ex,f
END MODULE field
MODULE pde
  USE precision
  PUBLIC
  !--Time integration variables
  INTEGER   :: BCtype,ICtype,ifn
  INTEGER   :: iwrite ! file number for saved soln file
  INTEGER   :: time_integration_method ! time integgration method to use (defined below)
  ! Supported time integration methods
  INTEGER   , PARAMETER :: TIME_INT_Meth2          = 0, & ! 
                           TIME_INT_Krylov         = 1, & !
						   TIME_INT_Crank_Nicholson = 2    !
  REAL (pr) :: eta, nu, theta, u0, nu1, theta1, nub
  REAL (pr), PARAMETER :: r0 = 10.0_pr
  REAL (pr) :: x0, y0,z0, x1, y1, z1
  REAL (pr) ::  omega,phi,A,S,t00


  !--Time integration variables added for nicholas's code time_int_meth2()
  INTEGER, PARAMETER :: inl = 0, ivis = 1 !--Nonlinear and viscous term forms
  INTEGER   :: n0 = 1, n1 , n2               !--Time level counters for NS integration
  INTEGER   :: p0 = 1, p1 = 2             !--Time level counters for obstacle integration 
  REAL (pr) :: dt, rho, Uinf, t
  REAL (pr) :: t_begin ! intital time of simulation
  REAL (pr) :: twrite
  REAL (pr) :: xmax, xmin, ymax, ymin, xlen, ylen
  REAL (pr), DIMENSION (1:3) :: Umn, Uo, Xo
  REAL (pr), DIMENSION (:), ALLOCATABLE, SAVE :: dA, beta, penal
  Real (pr) :: sumdA ! sumdA = sum(dA) calculated in weigths routine
  REAL (pr), DIMENSION (:,:), ALLOCATABLE, SAVE :: sol_rhs, u_star
  REAL (pr) :: Cs ! smagorinski model coefficient
  LOGICAL   :: wlog
  LOGICAL   :: ICrestart
  LOGICAL   :: imask_obstacle ! TRUE - there is an obstacle defined
  INTEGER   :: itime ! Order of time integration used in meth2 routines
  INTEGER   :: it_start, lch, nb,   it
  REAL (pr) :: b, b_star,  k0, k_star, mass, m_star
  REAL (pr) :: dtcfl, dtforce, energy
  REAL (pr) :: tol1, tol2
  REAL (pr) :: tol3 ! used to set tolerance for time step
  REAL (pr) :: tol_gmres ! tol used in gmres iterations
  LOGICAL   :: tol_gmres_stop_if_larger ! If true stop iterating in gmres solver if error of last iteration was smalle
  LOGICAL :: first_loop_after_restart   ! true for first main time integration loop after restart
  INTEGER :: n_integrated !--number of equations integrated in time
  INTEGER :: n_var_additional !--number of variables not integrated in time (e.g. pressure, viscosity, etc.)
  INTEGER :: n_time_levels  !--number of time levels in time integration
  INTEGER :: n_var !-- total number of component variables
  INTEGER :: n_var_time_levels !--number of integrated variables for all time levels
  INTEGER :: n_var_exact !--number of variables with exact solution available
  INTEGER, DIMENSION (1:3) :: imv ! flag to determine if an object is movable in a given dimension,
  INTEGER,  PARAMETER :: Base_case_meth2  = 10
  INTEGER :: sgsmodel ! 0=no model, 1=fixed parameter smagorinski
  REAL (pr) :: LDMtheta !time constant for Langrangian model
  REAL (pr) :: tolp
  REAL (pr), DIMENSION (1:3,2) :: Uo_rhs, Xo_rhs
  REAL (pr) :: Pforce(1:3)  ! pressure forcing term
  REAL (pr) :: dtmax !maximum time step
  REAL (pr) :: dtmin !minimum time step
  REAL (PR) :: sgsmodel_coef1 ! first model coefficient for model set by sgsmodel (see above)
  REAL (pr), DIMENSION (:,:), POINTER , SAVE :: u_old 

  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: n_var_adapt       ! Logical map into Variables in u(,) used in 
                                                            ! wavelet adaptation
                                                            ! thresholding to determine new adaptive grid

  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: n_var_interpolate ! Logical map into Variables in u(,)
                                                            ! that must be interpolated to
                                                            ! the new grid each time step.

  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: n_var_exact_soln  ! Logical map into Variables in u(,)
                                                            ! that should be checked against an exact solution

  LOGICAL, DIMENSION(:), ALLOCATABLE ::  n_var_save         ! Logical map into Variables in u(,)
                                                            ! that are saved to restart/result file

  LOGICAL, DIMENSION(:), ALLOCATABLE ::  n_var_req_restart  ! Logical map into Variables in u(,)
                                                            ! that are required for a restart from a result file
														  
  ! These are indices that map the locations of variables at each time step 
  INTEGER, DIMENSION(:), ALLOCATABLE :: n_var_index

  INTEGER ,PARAMETER :: u_variable_name_len = 32
  INTEGER   ::  Scale_Meth !1- Linf, 2-L2
  CHARACTER (LEN=u_variable_name_len) , DIMENSION(:), ALLOCATABLE :: u_variable_names
  CHARACTER (LEN=u_variable_name_len) ::  tmp_name_str
  CHARACTER (LEN=10)  u_variable_names_fmt 

END MODULE pde
MODULE share_consts
  USE precision
  PUBLIC
  REAL (pr) :: pi
END MODULE share_consts
MODULE share_kry
  !--Needs DGEEV, ZGETRF, ZGETRI from LAPACK
  USE precision
  IMPLICIT NONE
  PUBLIC
  INTEGER, PARAMETER :: kry_l = 11, kry_m = 2, n_grid = 2, j_it = 2
  INTEGER :: n, ng, ne
  REAL (pr) :: tol
  REAL (pr), DIMENSION (:), ALLOCATABLE :: u_prev_timestep ! velocity at previous time step
  REAL (pr) :: t_adapt  ! up to this time the delta t is non-adaptive
END MODULE share_kry
!**************************************************************
! End shared modules
!**************************************************************
