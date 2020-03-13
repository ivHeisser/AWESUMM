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
  USE sgs_compressible
  USE wmles_compressible
  USE synthetic_turb_generator
  USE VT                      ! Spatial Adaptive Epsilon
#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
  USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif
  USE error_handling 
  USE geometry_helper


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

  !REAL (pr) :: porosity
  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity
  REAL (pr), DIMENSION(200) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist, Re_inav_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target, Re_inav                                                !spatio-temporal averaged values

  !REAL (pr) :: height !from read input!= 0.9090500_pr
  !REAL (pr) :: Rhoin  = 1.0000000_pr
  !REAL (pr) :: Pin    = 1.0000000_pr
  !REAL (pr) :: Tin    = 1.0000000_pr !Pin/Rhoin/R_in(Nspec) 
  REAL (pr) :: Pout   !from read input != 0.994647_pr !0.99962/1.005 !data referred to NASA website
  REAL (pr) :: P_inf, T_inf, U_inf, V_inf

  !LOGICAL :: mesh_clustering
  REAL (pr) :: mesh_cluster_param_0, mesh_cluster_param_1, mesh_cluster_param_2, mesh_cluster_param_3
  REAL (pr) :: LE_point, SP_point
  INTEGER, DIMENSION(4):: I_clusterInX
  LOGICAL :: clusterInX

  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: h_phys ! grid spacing in the physical domain

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities

  LOGICAL :: filter_field, filter_box
  INTEGER :: filter_interval(2), filter_type
  INTEGER :: filter_it = 0  ! for temporary filter - often used to smooth local instabilities
  INTEGER :: filter_it_limit = 0  ! for temporary filter - often used to smooth local instabilities

  ! Smagorinsky model
  LOGICAL :: user_smagorinsky = .FALSE.                  ! Flag for activating a user_case defined smagorinsky model
  REAL (pr), DIMENSION(:), ALLOCATABLE :: user_mu_turb   ! Eddy viscosity
  REAL (pr) :: user_pr_turb, user_sc_turb, user_van_driest, user_cs

  LOGICAL :: init_user, user_debug
  !LOGICAL :: slipBC    
  LOGICAL :: adiabatic !adiabatic BC imposed in algebraic_BC
  LOGICAL :: viscousTop
  LOGICAL :: tvInflow !time varying inflow
  REAL(pr) :: tvInflow_ts !time varying inflow time scale

  LOGICAL :: hardInflow = .TRUE.
  LOGICAL :: hardOutflow = .FALSE.

  INTEGER :: BL_regime ! boundary layer regime, 0: laminar 1: turbulent
  !INTEGER :: n_jacaux, n_djacaux
  !INTEGER :: n_kappa

  INTEGER :: LODI_mean_type
  INTEGER :: freund_inoutflow_type
  INTEGER :: n_den_init, n_eng_init, n_var_MT_init
  INTEGER, ALLOCATABLE :: n_mom_init(:)

  INTEGER, PRIVATE :: n_distw                  ! location of nearest wall distance field in u array
  LOGICAL, PRIVATE :: save_distw

  !INTEGER :: presBC
  INTEGER, DIMENSION(:,:), ALLOCATABLE :: ixy_cls(:,:) ! x, y index (at level j_mx) of the points closest to the el points 

  REAL (pr) :: BL_thickness

  LOGICAL :: stats_post_process, write_2D_post_process, saveGradPrsRho
  INTEGER :: j_additional_planes_user

  LOGICAL, PRIVATE :: frozen_zone_restart, init_user_restart
  REAL (pr), PRIVATE :: x_frozen_zone_restart, frozen_param

  REAL (pr) :: enthalpy_inviscid, entropy_inviscid, coeff1, coeff2

  LOGICAL :: refineTopGrid
  INTEGER :: presGradType

CONTAINS

  SUBROUTINE iteration(x, y, aux, f, df)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: y
    REAL (pr) :: x, xn, tol, floor, aux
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

    tol = 1.0e-10_pr
    floor = 1.0e-64_pr
    maxit = 1000

    x=1.0_pr
    DO i = 1, maxit
       IF (abs(df(x)) .LE. floor) THEN
         print *, 'df is too small in newton iteration. STOP!'
         STOP
       END IF
       xn = x - (f(x)-y/aux)/df(x)

!       IF (abs(f(x)) .LE. floor) THEN
!         print *, 'f is too small in iteration. STOP!'
!         STOP
!       END IF
!       xn = y/aux/f(x)
       IF ( abs(x-xn) .LE. tol*abs(xn) ) EXIT
       x = xn
    END DO
    x = x*aux
       
  END SUBROUTINE iteration

  FUNCTION func(x)
    IMPLICIT NONE
    REAL (pr) :: x, func

    func = x*(x**3/(x**3+7.1_pr**3))
!    func = x**3/(x**3+7.1_pr**3)

  END FUNCTION func

  FUNCTION dfunc(x)
    IMPLICIT NONE
    REAL (pr) :: x, dfunc

    dfunc = x**3/(x**3+7.1_pr**3) + x*((3.0_pr*x**2*(x**3+7.1_pr**3)-x**3*3.0_pr*x**2)/(x**3+7.1_pr**3)**2)

  END FUNCTION dfunc

  FUNCTION funcP(x)
    IMPLICIT NONE
    REAL (pr) :: x, funcP

   !funcP = x - coeff1*(enthalpy_inviscid*(x/entropy_inviscid)**(1.0_pr/gamm(1)) - coeff2*x)
    funcP = x - coeff1*((x/entropy_inviscid)**(1.0_pr/gamm(1)))

  END FUNCTION funcP

  FUNCTION dfuncP(x)
    IMPLICIT NONE
    REAL (pr) :: x, dfuncP

   !dfuncP = 1.0_pr - coeff1*(enthalpy_inviscid*entropy_inviscid**(-1.0_pr/gamm(1))/gamm(1)*x**(1.0_pr-gamm(1)/gamm(1)) - coeff2)
    dfuncP = 1.0_pr - coeff1*(entropy_inviscid**(-1.0_pr/gamm(1))/gamm(1)*x**(1.0_pr-gamm(1)/gamm(1)))

  END FUNCTION dfuncP


  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp

    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: NASA2DHump_WMLES' 
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variables 
    CALL compressible_setup_pde
    CALL compressible_setup_mean
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_setup_pde
    IF( user_WMLES ) CALL wmles_compressible_setup_pde

    IF (imask_obstacle) THEN
        CALL register_var( 'Mask',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( saveUtil) THEN 
        CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    !CALL register_var( 'Jac_aux',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    !CALL register_var( 'ddEta_Jac_aux',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )

    !CALL register_var( 'kappa',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )

    IF (freund_inoutflow_type == 2) THEN
        !Normally don't need to adapt them since the grids is supposed to be able to resolve them in the inflow Freund zone. And it is not good to adapt them outside.
        CALL register_var( 'Density_rho_init',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        CALL register_var( 'X_Momentum_init',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        IF (dim .GE. 2) CALL register_var( 'Y_Momentum_init',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        IF (dim .GE. 3) CALL register_var( 'Z_Momentum_init',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        CALL register_var( 'E_total_init',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        IF (sgsmodel == compressible_SA) CALL register_var( 'mutil_init',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF (save_distw) THEN
       CALL register_var( 'Distw', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
    END IF

    !Use variable thresholding
    CALL setup_VT

    CALL setup_mapping() 
    CALL finalize_setup_VT
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_finalize_setup_pde
    IF( user_WMLES ) CALL wmles_compressible_finalize_setup_pde
    !CALL set_exact( get_index('Pressure'), (/.TRUE.,.TRUE./) )  ! Set pressure as an exact solution

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask') 
    n_util = get_index('Utility') 
    
    n_den_init = get_index('Density_rho_init')
    IF (ALLOCATED(n_mom_init)) DEALLOCATE(n_mom_init)
    ALLOCATE( n_mom_init(dim) )
    n_mom_init(1)                  = get_index('X_Momentum_init') 
    IF( dim .GE. 2 )n_mom_init(2)  = get_index('Y_Momentum_init') 
    IF( dim .GE. 3 )n_mom_init(3)  = get_index('Z_Momentum_init') 
    n_eng_init = get_index('E_total_init')
    n_var_MT_init = get_index('mutil_init' )

    n_distw = get_index('Distw           ' )
    
    !n_jacaux = get_index('Jac_aux') 
    !n_djacaux = get_index('ddEta_Jac_aux') 

    !n_kappa = get_index('kappa') 
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       n_var_hyper(n_den) = .TRUE.
       n_var_hyper(n_mom(1:dim)) = .TRUE.
       n_var_hyper(n_eng) = .TRUE.
       !IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(n_den) = .TRUE.
!       n_var_hyper_active(n_eng) = .TRUE.
       n_var_hyper_active = .TRUE.
       
       ! URANS variables (does not work for now)
!       IF(sgsmodel > sgsmodel_max) THEN
!        IF(sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) THEN
!          !n_var_hyper = .FALSE.
!!!$          IF( n_mvort > 0 ) THEN
!!!$             n_var_hyper(n_mvort) = .TRUE.
!!!$          ELSE
!!!$             n_var_hyper(n_var_K) = .TRUE.
!!!$             n_var_hyper(n_var_W) = .TRUE.
!!!$          END IF
!          n_var_hyper(n_var_K) = .TRUE.
!          n_var_hyper(n_var_W) = .TRUE.
!          !n_var_hyper_active = .FALSE.
!          !n_var_hyper_active(n_var_K) = .TRUE.
!          !n_var_hyper_active(n_var_W) = .TRUE.
!       ELSEIF(sgsmodel == compressible_SA) THEN
       IF(sgsmodel == compressible_SA) THEN
          n_var_hyper(n_var_MT) = .TRUE.
          !n_var_hyper_active = .FALSE.
          !n_var_hyper_active(n_var_MT) = .TRUE.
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
    USE db_tree
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k, i_field, imin, io, proc
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER              :: j_df, wlt_type

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr), DIMENSION(nlocal) :: distance
    REAL (pr) :: delta_min

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    !REAL (pr), PARAMETER :: PI = 3.141592653589793_pr
    REAL (pr), DIMENSION(nlocal) :: temp, local_sutherland, props, pres
    REAL (pr), DIMENSION(nlocal) :: zone !Freund's zone support
    REAL (pr) :: x_frozen_zone_vec(1:2)

    LOGICAL, SAVE :: init_flag = .TRUE.
    REAL (pr) :: floor

    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: xx_phys ! 2D external coords w/ number of grid points equals to nxyz(1:2) at j_mx. 
    INTEGER, SAVE :: nxyz_j_mx(1:2)
    INTEGER :: nxyz0(1:2), ixyz(dim), step, inwlt(1), n_int_soln, j_plane_loc

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    INTEGER :: nx_j_mx, ny_j_mx, tmp_int
    REAL (pr) :: frac, R1, R2, R3, R4, R5, R6, R7, R8, R9, R10
    REAL (pr), ALLOCATABLE, DIMENSION(:)   :: yy_l, xx_l
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: y_l, x_l, x_cls, x_el
    REAL (pr), ALLOCATABLE, DIMENSION(:)   :: dist_el_cls

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm, bnd_coords_top
    INTEGER, SAVE :: n_coords_btm = 0
    INTEGER, SAVE :: n_coords_top = 0

    REAL (pr) :: btm_local, top_local

    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: &
        bnd_profileU, bnd_profileV, &
        bnd_profileT, bnd_profileP, &
        bnd_profileuv, bnd_profileNUTB, bnd_profileNUT, bnd_profileTKE
    INTEGER, SAVE :: n_profileUV = 0

    REAL (pr) :: volume_total 
       volume_total = SUM(dA)
       CALL parallel_global_sum(REAL    = volume_total               )   
       IF(par_rank .EQ. 0) PRINT *, 'INITIAL CONDITIONS VOLUME: ', volume_total

    floor = 1.0e-8_pr

    !temp(:) = (u(:,n_eng)-0.5_pr*SUM(u(:,n_mom(1):n_mom(dim))**2,DIM=2)/u(:,n_den))/cv_in(Nspec)/u(:,n_den)/F_compress
    !! constant viscosity
    !props(:) = mu_in(Nspec)  ! Nspec=1
    !! variable viscosity
    !IF ( viscmodel .EQ. viscmodel_sutherland ) THEN  ! mu_in*(1.0_pr+sutherland_const)/(v(:,dimp1)+sutherland_const)*(v(:,dimp1))**(1.5_pr)
    !   props(:) = mu_in(Nspec) * calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
    !END IF

    x_phys(:,:) = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 ) write(*,'(I8,1x,A,1x,es15.7,1x,A,1x,es15.7)') idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

  IF (header_flag) THEN

    IF(.NOT. NS) THEN
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_RANS_U')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileV, 'profiles_RANS_V')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileT, 'profiles_RANS_T')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileP, 'profiles_RANS_P')
      U_inf = bnd_profileU(n_profileUV,2)
      V_inf = 0.0_pr
      P_inf = bnd_profileP(n_profileUV,2)
      T_inf = bnd_profileT(n_profileUV,2)
    END IF

    ! Below is calculation of ixy_cls
    IF(user_WMLES .AND. .NOT. stats_post_process) THEN

      j_plane_loc = MIN(j_additional_planes,j_mx)
      step = MAX(1,2**(j_mx-j_plane_loc))
      nx_j_mx = mxyz(1)*2**(j_mx-1)/step
      ny_j_mx = mxyz(2)*2**(j_mx-1)/step

      ALLOCATE(xx_l(nx_j_mx+1))
      ALLOCATE(x_l(nx_j_mx+1,dim),  x_cls(nx_j_mx+1,dim), x_el(nx_j_mx+1,dim))
      ALLOCATE(yy_l(ny_j_mx+1))
      ALLOCATE(y_l(ny_j_mx+1,dim))

      ALLOCATE(ixy_cls(nx_j_mx+1,2))
      ixy_cls(:,:) = 0

      !uniform x coords in the comp. domain
      R1 = xyzlimits(1,1)
      R2 = xyzlimits(2,1)
      DO i = 1, nx_j_mx+1
        xx_l(i) = (R2 - R1)/real(nx_j_mx,pr)*real((i-1),pr) + R1
        ixy_cls(i,1) = (i-1)*step
      END DO

      CALL bnd_coords_input(R3, R4, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
      CALL bnd_coords_input(R3, R4, n_coords_top, bnd_coords_top, 'bnd_coords_top')
      IF (clusterInX) THEN 
      nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
      tmp_int = nxyz_j_mx(1)*I_clusterInX(1)/I_clusterInX(2) !19/32 !1/2 !dividing point for mesh clustering in x direction, i.e. located at 19/32 (user defined) of the total points in non-adapitve index
      R7 = (R2 - R1)/real(nxyz_j_mx(1),pr)*real((tmp_int),pr) + R1
      R8 = SP_point !0.7_pr !dividing point's x-coordinate in physical domain, i.e. around the separation region (x=0.7, user defined) of the hump
      tmp_int = nxyz_j_mx(1)*I_clusterInX(3)/I_clusterInX(4) !3/8 !dividing point for mesh clustering in x direction, i.e. located at 3/8 (user defined) of the total points in non-adapitve index
      R9 = (R2 - R1)/real(nxyz_j_mx(1),pr)*real((tmp_int),pr) + R1
      R10 = LE_point !0.0_pr !dividing point's x-coordinate in physical domain, i.e. the leading edge (x=0.0, user defined) of the hump
      END IF

      !coordinates of x indices on the bottom boundary in the phys. domain
      x_l = 0.0_pr
      DO i = 1, nx_j_mx+1
        IF (clusterInX) THEN
          IF (xx_l(i) .GE. R7) THEN
            frac = (xx_l(i) - R7) / (R2 - R7)
            x_l(i, 1) = (1.0_pr + TANH(mesh_cluster_param_1 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_1) + 1.0e-10_pr)) * (R4 - R8) + R8
          ELSE IF (xx_l(i) .GE. R9 .AND. xx_l(i) .LT. R7) THEN
            frac = (xx_l(i) - R9) / (R7 - R9)
            x_l(i, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
          ELSE
            frac = (R9 - xx_l(i)) / (R9 - R1)
            x_l(i, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
          END IF
        ELSE
          frac = (xx_l(i) - R1) / (R2 - R1)
          x_l(i,1) = frac * (R4 - R3) + R3
        END IF
        imin = MINLOC(ABS(x_l(i,1) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
        x_l(i, 2) = interpolate_bnd_coords(imin, n_coords_btm, bnd_coords_btm, x_l(i, 1))
      END DO

      !uniform y coords in the comp. domain
      R5 = xyzlimits(1,2)
      R6 = xyzlimits(2,2)
      DO i = 1, ny_j_mx+1
        yy_l(i) = (R6 - R5)/real(ny_j_mx,pr)*real((i-1),pr) + R5
      END DO

      !coordinates of y indices on the left boundary in the phys. domain
      y_l = 0.0_pr
      DO i = 1, ny_j_mx+1
        frac = (yy_l(i) - R5) / (R6 - R5)
        IF (refineTopGrid) THEN
          y_l(i,2) = (0.5_pr + 0.5_pr*TANH( mesh_cluster_param_0 * ( frac - 0.5_pr  ) ) / ( TANH( mesh_cluster_param_0 * 0.5_pr ) + 1.0e-10_pr )) * (bnd_coords_top(1,2) - bnd_coords_btm(1,2)) + bnd_coords_btm(1,2)
        ELSE
          y_l(i,2) = (1.0_pr + TANH( mesh_cluster_param_0 * ( frac - 1.0_pr  ) ) / ( TANH( mesh_cluster_param_0  ) + 1.0e-10_pr )) * (bnd_coords_top(1,2) - bnd_coords_btm(1,2)) + bnd_coords_btm(1,2)
        END IF
      END DO
      y_l(:,1) = x_phys_limits(1,1)

      !y index (at level j_mx) of the point closest to the el point at inflow
      ixy_cls(:,2) = (MINLOC(ABS(y_l(:,2)-el_hgt), DIM=1) - 1)*step
      IF(par_rank .EQ. 0) WRITE(*, '(1x, A, 2(1x, es15.7))'), 'min/max y_l at inflow', minval(y_l(:,2)), maxval(y_l(:,2))
      IF(par_rank .EQ. 0) WRITE(*, '(1x, A, 1x, i8)'), 'y index (at level j_mx) of the point closest to the el point at inflow', ixy_cls(1,2)
      
      !coords along the line closest to the el layer in the phys. domain
      !This line is restricted at the same y index (at level j_mx), i.e. ixyz_cls(1,2)
      x_cls(:,:) = 0.0_pr
      x_cls(:,1) = x_l(:,1)
      DO i = 1, nx_j_mx+1
        imin = MINLOC(ABS(x_cls(i,1) - bnd_coords_btm(1:n_coords_btm,1)), DIM =1 )
        btm_local = interpolate_bnd_coords(imin, n_coords_btm, bnd_coords_btm, x_cls(i, 1))
        imin = MINLOC(ABS(x_cls(i,1) - bnd_coords_top(1:n_coords_top,1)), DIM =1 )
        top_local = interpolate_bnd_coords(imin, n_coords_top, bnd_coords_top, x_cls(i, 1))
        frac = real(ixy_cls(1,2)/step,pr)/real(ny_j_mx,pr)
        IF (refineTopGrid) THEN
          x_cls(i,2) = (0.5_pr + 0.5_pr*TANH( mesh_cluster_param_0 * ( frac - 0.5_pr  ) ) / ( TANH( mesh_cluster_param_0 * 0.5_pr ) + 1.0e-10_pr )) * (top_local - btm_local) + btm_local
        ELSE
          x_cls(i,2) = (1.0_pr + TANH( mesh_cluster_param_0 * ( frac - 1.0_pr  ) ) / ( TANH( mesh_cluster_param_0  ) + 1.0e-10_pr )) * (top_local - btm_local) + btm_local 
        END IF
      END DO

      !Find streamwise and radial coords of the el points x_el and indices of the associated closest grid points (ixy_cls)
      IF(par_rank .EQ. 0) THEN
        OPEN(UNIT=284, FILE='check_ixy_cls.dat', STATUS='unknown')
        WRITE(284, '(A)') '# i ixy_cls(x), ixy_cls(y), i - ixy_cls(x) '
      END IF
 
      x_el(:,:) = 0.0_pr
      ALLOCATE(dist_el_cls(nx_j_mx+1))
      DO i = 1,nx_j_mx+1
        imin = MINLOC(ABS(x_l(i,1) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
        x_el(i,1:2) = x_l(i,1:2) + el_hgt*normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0)

        DO ii=1,nx_j_mx+1
           dist_el_cls(ii) = SUM(( x_el(i, 1:2) - x_cls(ii,1:2) )**2, DIM=1)
        END DO
        imin = MINLOC(dist_el_cls(:), DIM=1)
        ixy_cls(i,1) = (imin - 1)*step

        IF(par_rank .EQ. 0) THEN
          WRITE(284,'(4(1x, I8))') (i-1)*step, ixy_cls(i,1:2), (i-imin)*step
        END IF
      END DO

      CLOSE(284)

      IF(user_debug) THEN
        IF(par_rank .EQ. 0) PRINT *, 'user_debug = T, then stop in user_read_input to check ixy_cls'
        CALL parallel_finalize
        STOP
      END IF

    END IF ! user_WMLES

    header_flag = .FALSE.
  END IF !header_flag

  ! Nearest wall distance field
  CALL nearest_wall_dist(nlocal, distance)

  CALL get_local_h_phys (nlocal)
  CALL determine_deltamin(nlocal, delta_min)

  IF (par_rank .EQ. 0) print *, 'delta_min = ', delta_min

  IF (IC_restart_mode > 0 ) THEN !in the case of restart

     IF (init_user .AND. freund_inoutflow_type == 2) THEN

     IF (dim .EQ. 3) THEN
       n_int_soln = n_integrated - 1
     ELSE IF (dim .EQ. 2) THEN
       n_int_soln = n_integrated
     END IF

     IF (init_flag) THEN
        nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
        ALLOCATE(xx_phys((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)),n_int_soln))
        xx_phys=0.0_pr

        IF (par_rank .EQ. 0) THEN 
           OPEN(537, FILE='solutions_2d.dat', STATUS='OLD', FORM='UNFORMATTED', READONLY, POSITION='REWIND', IOSTAT=io)
           IF (io /= 0) THEN
              print *, 'io = ', io
              CALL error( 'Error occurs when opening solutions_2d.dat' ) 
           END IF
           READ(537) nxyz0(1:2)
           print *, 'Reading 2D solutions ...'
           print *, 'nxyz0(1:2): ', nxyz0(1:2), 'nxyz(1:2)+1-prd(1:2) at j_mx: ', nxyz_j_mx(1:2)+1-prd(1:2)
           IF (nxyz0(1)/=(nxyz_j_mx(1)+1-prd(1)) .OR. nxyz0(2)/=(nxyz_j_mx(2)+1-prd(2))) &
                 CALL error( 'Number of external grid points should be consistent with nxyz(j_mx).' )

           DO ie = 1,n_int_soln
             READ(537)((xx_phys(i+(nxyz_j_mx(1)+1-prd(1))*(j-1),ie),i=1,(nxyz_j_mx(1)+1-prd(1))),j=1,(nxyz_j_mx(2)+1-prd(2)))
           END DO
           CLOSE(537, STATUS='KEEP')

        END IF
        DO ie = 1,n_int_soln
          CALL parallel_vector_sum( REAL = xx_phys(1:((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2))),ie), LENGTH = (nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)) )
        END DO
        init_flag = .FALSE.
     END IF !init_flag

     !Save initial fields, usually 2D RANS solutions.
     !These initial fields are interpolated but not updated with time.
     !Then they can be used as Freund target fields for the inflow.
     !Normally don't need to adapt them since the grids is supposed to be able to resolve them in the inflow Freund zone. And it is not good to adapt them outside.
     DO proc = par_rank, par_rank !0, par_size-1
        DO j = 1, j_mx
           DO wlt_type = MIN(j-1,1),2**dim-1
              DO face_type = 0, 3**dim - 1
                 CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                 IF(ii > 0) THEN

                    DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                       CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom_init(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom_init(3))   = 0.0_pr 
                       u(i,n_eng_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       IF (sgsmodel == compressible_SA) u(i,n_var_MT_init)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                       CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                       c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                       i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom_init(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom_init(3))   = 0.0_pr 
                       u(i,n_eng_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       IF (sgsmodel == compressible_SA) u(i,n_var_MT_init)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                       CALL DB_get_next_type_level_node (c_pointer)
#endif
                    END DO

                 END IF
              END DO
           END DO
        END DO
     END DO

     END IF !init_user .AND. freund_inoutflow_type == 2

     IF (frozen_zone_restart .AND. freund_inoutflow_type == 2) THEN
        !Re-assign initial fields into some top region
        u(:,n_den)    = set_frozen_zone(nlocal, x_frozen_zone_restart, frozen_param)*u(:,n_den) + (1.0_pr-set_frozen_zone(nlocal, x_frozen_zone_restart, frozen_param))*u(:,n_den_init)
        DO i=1,dim
        u(:,n_mom(i)) = set_frozen_zone(nlocal, x_frozen_zone_restart, frozen_param)*u(:,n_mom(i)) + (1.0_pr-set_frozen_zone(nlocal, x_frozen_zone_restart, frozen_param))*u(:,n_mom_init(i))
        END DO
        u(:,n_eng)    = set_frozen_zone(nlocal, x_frozen_zone_restart, frozen_param)*u(:,n_eng) + (1.0_pr-set_frozen_zone(nlocal, x_frozen_zone_restart, frozen_param))*u(:,n_eng_init)
     END IF ! frozen_zone_restart

     IF (init_user_restart .AND. freund_inoutflow_type == 2) THEN
        !use original pressure
        pres(:)       = calc_pressure(u(:,1:n_integrated), nlocal, n_integrated ) 

        !modified density and momentum
        x_frozen_zone_vec(1) = -0.1_pr
        x_frozen_zone_vec(2) =  0.2_pr
        frozen_param = 0.02_pr
        u(:,n_den)    = set_frozen_zone_1D_phys(nlocal, u(:,n_map(1)), x_frozen_zone_vec(1:2), frozen_param)*u(:,n_den_init) &
                      + (1.0_pr-set_frozen_zone_1D_phys(nlocal, u(:,n_map(1)), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_den)
        DO i=1,dim
        u(:,n_mom(i)) = set_frozen_zone_1D_phys(nlocal, u(:,n_map(1)), x_frozen_zone_vec(1:2), frozen_param)*u(:,n_mom_init(i)) &
                      + (1.0_pr-set_frozen_zone_1D_phys(nlocal, u(:,n_map(1)), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_mom(i))
        END DO
        u(:,n_eng)    = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + cv_in(Nspec) * F_compress * pres(:)/R_in(Nspec)
     END IF ! init_user_restart

  ELSE IF (IC_restart_mode .EQ. 0) THEN

     IF (init_user) THEN

     IF (dim .EQ. 3) THEN
       n_int_soln = n_integrated - 1
     ELSE IF (dim .EQ. 2) THEN
       n_int_soln = n_integrated
     END IF

     IF (init_flag) THEN
        nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
        ALLOCATE(xx_phys((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)),n_int_soln))
        xx_phys=0.0_pr

        IF (par_rank .EQ. 0) THEN 
           OPEN(537, FILE='solutions_2d.dat', STATUS='OLD', FORM='UNFORMATTED', READONLY, POSITION='REWIND', IOSTAT=io)
           IF (io /= 0) THEN
              print *, 'io = ', io
              CALL error( 'Error occurs when opening coords_2d.dat' ) 
           END IF
           READ(537) nxyz0(1:2)
           print *, 'Reading 2D solutions ...'
           print *, 'nxyz0(1:2): ', nxyz0(1:2), 'nxyz(1:2)+1-prd(1:2) at j_mx: ', nxyz_j_mx(1:2)+1-prd(1:2)
           IF (nxyz0(1)/=(nxyz_j_mx(1)+1-prd(1)) .OR. nxyz0(2)/=(nxyz_j_mx(2)+1-prd(2))) &
                 CALL error( 'Number of external grid points should be consistent with nxyz(j_mx).' )

           DO ie = 1,n_int_soln
             READ(537)((xx_phys(i+(nxyz_j_mx(1)+1-prd(1))*(j-1),ie),i=1,(nxyz_j_mx(1)+1-prd(1))),j=1,(nxyz_j_mx(2)+1-prd(2)))
           END DO
           CLOSE(537, STATUS='KEEP')

        END IF
        DO ie = 1,n_int_soln
          CALL parallel_vector_sum( REAL = xx_phys(1:((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2))),ie), LENGTH = (nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)) )
        END DO
        init_flag = .FALSE.
     END IF !init_flag

     DO proc = par_rank, par_rank !0, par_size-1
        DO j = 1, j_mx
           DO wlt_type = MIN(j-1,1),2**dim-1
              DO face_type = 0, 3**dim - 1
                 CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                 IF(ii > 0) THEN

                    DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                       CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom(3))   = 0.0_pr 
                       u(i,n_eng)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       IF (sgsmodel == compressible_SA) u(i,n_var_MT)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                       CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                       c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                       i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom(3))   = 0.0_pr 
                       u(i,n_eng)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       IF (sgsmodel == compressible_SA) u(i,n_var_MT)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                       CALL DB_get_next_type_level_node (c_pointer)
#endif
                    END DO

                 END IF
              END DO
           END DO
        END DO
     END DO

     IF(.NOT. NS) THEN
       !WHERE(x_phys(:,2) .LE. 0.75_pr)
       !  u(:,n_den)    = bnd_profileP(n_profileUV,2)/bnd_profileT(n_profileUV,2)/R_in(Nspec)
       !  u(:,n_mom(1)) = bnd_profileU(n_profileUV,2)*u(:,n_den)
       !  u(:,n_mom(2)) = 0.0_pr
       !  u(:,n_eng)    = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + bnd_profileP(n_profileUV,2)*cv_in(Nspec)*F_compress/R_in(Nspec)
       !END WHERE
       DO i=1,nwlt
         tmp1 = 0.5_pr*(1.0_pr + tanh(1.0_pr*(distance(i) - 0.75_pr)/0.05_pr))
         u(i,n_den)    = tmp1*u(i,n_den)    + (1.0_pr-tmp1)*bnd_profileP(n_profileUV,2)/bnd_profileT(n_profileUV,2)/R_in(Nspec)
         u(i,n_mom(1)) = tmp1*u(i,n_mom(1)) + (1.0_pr-tmp1)*bnd_profileU(n_profileUV,2)*u(i,n_den)
         u(i,n_mom(2)) = tmp1*u(i,n_mom(2)) + (1.0_pr-tmp1)*0.0_pr
         u(i,n_eng)    = tmp1*u(i,n_eng)    + (1.0_pr-tmp1)*(0.5_pr*SUM(u(i,n_mom(1:dim))**2,DIM=1)/u(i,n_den) + bnd_profileP(n_profileUV,2)*cv_in(Nspec)*F_compress/R_in(Nspec))
       END DO
     END IF

     IF (freund_inoutflow_type == 2) THEN 
       !Save initial fields, usually 2D RANS solutions.
       !These initial fields are interpolated but not updated with time.
       !Then they can be used as Freund target fields for the inflow.
       !Normally don't need to adapt them since the grids is supposed to be able to resolve them in the inflow Freund zone. And it is not good to adapt them outside.
       u(:,n_den_init) =    u(:,n_den)
       DO i=1,dim
       u(:,n_mom_init(i)) = u(:,n_mom(i))
       END DO
       u(:,n_eng_init) =    u(:,n_eng)
       IF (sgsmodel == compressible_SA) u(:,n_var_MT_init) = u(:,n_var_MT)
     END IF

     ELSE ! init_user

     !CALL error('Must use init_user to do initialization.')

     ! Quiescent field

     !Set Density
     u(:,n_den)              = 1.0_pr 

     !Set Background Momentum
     DO i=1,dim
        u(:,n_mom(i)) = 0.0_pr
     END DO

     !Set Energy 
     u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + cv_in(Nspec) * F_compress * 1.0_pr / R_in(Nspec)

     END IF ! init_user

     !Set species
     IF (Nspec>1) u(:,n_spc(:)) = 0.0_pr


     idim = dim + 2
     !IF ( sgsmodel > sgsmodel_max ) idim = idim + 2
     !IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
     !   idim = idim + 2
     !ELSEIF ( sgsmodel == compressible_SA ) THEN
     IF ( sgsmodel == compressible_SA ) THEN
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

     ! Initialize Cf and Yplus fields
     IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN
       u(:, n_var_cf) = 0.0_pr
       u(:, n_var_yPlus) = 0.0_pr
     ELSE IF ( user_WMLES .AND. saveCfyPlus) THEN
       u(:, n_var_cf) = 0.0_pr
       u(:, n_var_yPlus) = 0.0_pr
     END IF
     IF ( user_WMLES .AND. saveMuw) THEN
       u(:, n_var_mu_w) = 0.0_pr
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


  END IF ! IC_restart_mode


  ! Initialize Freund zone for inflow/outflow
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN 
    !freund_damping_active = .TRUE.
    !freund_damping_active(1,1,n_den) = .FALSE.
    !freund_damping_active(1,1,n_mom(1:dim)) = .FALSE.

    IF(freund_inoutflow_type /= 2) THEN
    freund_damping_active(2,1,n_den) = .FALSE.
    freund_damping_active(2,1,n_mom(1:dim)) = .FALSE.
    END IF

    !freund_damping_active(2,2,n_den) = .FALSE.
    !freund_damping_active(2,2,n_mom(1:dim)) = .FALSE.

    ! URANS variables
    IF ( sgsmodel == compressible_SA ) THEN
      IF (STG_flag) freund_damping_active(1,1,n_var_MT) = .FALSE.
      IF(freund_inoutflow_type /= 2) &
      freund_damping_active(2,1,n_var_MT) = .FALSE.
      freund_damping_active(2,2,n_var_MT) = .FALSE.
    END IF
  END IF

  IF ( use_freund_convect ) THEN 
    !freund_convect_active = .TRUE.  
    IF (zone_thickness(1,1) .LT. -floor) hardInflow = .TRUE.
    IF (ABS(zone_thickness(2,1)) .LT. floor) hardOutflow = .TRUE.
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

  FUNCTION set_frozen_zone( nlocal, x_frozen_local, buffer_size_local )
    USE util_vars
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: x_frozen_local, buffer_size_local
    REAL (pr), DIMENSION(nlocal) :: set_frozen_zone, distance
    INTEGER :: idim

    !set_frozen_zone switches from one to zero along positive x dir at around x_frozen_local
    !set_frozen_zone(1:nlocal) = 0.5_pr + 0.5_pr*TANH( frozen_param*( x_frozen_local-u(1:nlocal,n_map(1)) ) ) 

    distance(:) =  ( x_frozen_local - u(:,n_map(2)) ) / buffer_size_local   ! distance from the boundary edge, normalized and unsigned

    WHERE( distance(:) .GE. 0.0_pr .AND. distance(:) .LE. 1.0_pr )
      set_frozen_zone(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
    ELSEWHERE ( distance(:) .GT. 1.0_pr )
      set_frozen_zone(:) = 0.0_pr
    ELSEWHERE
      set_frozen_zone(:) = 1.0_pr
    END WHERE

     set_frozen_zone(:) = 1.0_pr - set_frozen_zone(:)

  END FUNCTION set_frozen_zone

  FUNCTION set_frozen_zone_1D_phys( nlocal, coords1D_local, x_local, buffer_size_local )
    USE util_vars
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), DIMENSION(nlocal), INTENT(IN) :: coords1D_local 
    REAL (pr), INTENT (IN) :: x_local(1:2), buffer_size_local
    REAL (pr), DIMENSION(nlocal) :: set_frozen_zone_1D_phys, distance
    INTEGER :: idim

    distance(:) =  ( x_local(1) - coords1D_local(:) ) / buffer_size_local   ! distance from the boundary edge, normalized and unsigned

    ! Ramp up from 0 to 1 until x_local(1)
    WHERE( distance(:) .GE. 0.0_pr .AND. distance(:) .LE. 1.0_pr )
      set_frozen_zone_1D_phys(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
    ELSEWHERE ( distance(:) .GT. 1.0_pr )
      set_frozen_zone_1D_phys(:) = 0.0_pr
    ELSEWHERE
      set_frozen_zone_1D_phys(:) = 1.0_pr
    END WHERE

    distance(:) =  ( coords1D_local(:) - x_local(2) ) / buffer_size_local   ! distance from the boundary edge, normalized and unsigned

    ! Ramp down from 1 to 0 from x_local(2)
    WHERE( distance(:) .GE. 0.0_pr .AND. distance(:) .LE. 1.0_pr )
      set_frozen_zone_1D_phys(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
    ELSEWHERE ( distance(:) .GT. 1.0_pr )
      set_frozen_zone_1D_phys(:) = 0.0_pr
    END WHERE

  END FUNCTION set_frozen_zone_1D_phys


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
    !REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du, du_comp
    !REAL (pr), DIMENSION (ne_local, nlocal, dim) :: d2u

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: &
        bnd_profileU, bnd_profileV, &
        bnd_profileT, bnd_profileP, &
        bnd_profileuv, bnd_profileNUTB, bnd_profileNUT, bnd_profileTKE
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(nlocal,dim) :: v
    REAL (pr), DIMENSION(dim, nlocal, dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,dim*(dim+1)/2) :: S0_ij
    REAL (pr), DIMENSION(nlocal) :: Smod
    REAL (pr), DIMENSION(nlocal, 1:dim) :: aux_vec_fluc, vec_fluc
    REAL (pr) :: R_normal, R_shear
    REAL (pr), DIMENSION (nlocal,dim*(dim+1)/2) :: a_ij

    !REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    !REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    !REAL (pr), DIMENSION (nlocal,ne_local) :: ulocal
    REAL (pr) :: pres_tmp, temp_tmp, den_tmp
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    REAL (pr) :: floor, V1, V2, V3, NUT, NUTB, props_loc, pres1, pres2
        

    REAL (pr) :: tmp1, tmp2, tmp!, tmp1_old, tmp2_old
    REAL (pr), DIMENSION(nlocal, ne_local) :: u_integrated
    REAL (pr), DIMENSION(nlocal) :: p!, temp
    u_integrated(1:nlocal, 1:ne_local) = RESHAPE(u(:), (/nlocal, ne_local/))

    p(:) = (u_integrated(:,n_eng)-0.5_pr*SUM(u_integrated(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_integrated(:,n_den))/cv_in(Nspec)/F_compress*R_in(Nspec)  !pressure
    !temp(:) = p(:)/R_in(Nspec)/u_integrated(:,n_den)  !Temperature

    !     tmp1 = MINVAL(temp(:)); tmp1_old = tmp1
    !     tmp2 = MAXVAL(temp(:)); tmp2_old = tmp2
    !     CALL parallel_global_sum( REALMINVAL = tmp1 )
    !     CALL parallel_global_sum( REALMAXVAL = tmp2 )

    !     IF (tmp1_old == tmp1) THEN
    !       i = MINLOC( temp(:), DIM=1)
    !       WRITE(*, '(A, es15.7, A, 5(1x, es15.7))'), 'temp min in alg_bc', tmp1, ' w/ mom, rho, prs', u_integrated(i,n_mom(:)), u_integrated(i,n_den), p(i) 
    !     END IF                                                                                                                                                    
    !                                                                                                                                                               
    !     IF (tmp2_old == tmp2) THEN                                                                                                                                
    !       i = MAXLOC( temp(:), DIM=1)                                                                                                                      
    !       WRITE(*, '(A, es15.7, A, 5(1x, es15.7))'), 'temp max in alg_bc', tmp2, ' w/ mom, rho, prs', u_integrated(i,n_mom(:)), u_integrated(i,n_den), p(i) 
    !     END IF

    !CALL determine_deltamin(nlocal,delta_min)

    !if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du_comp, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local, FORCE_RECTILINEAR=.TRUE.)
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    IF(time_integration_method .NE. TIME_INT_RK) THEN
      CALL error('The current implementation of algebraic_BC only works for TIME_INT_RK.')
    END IF

    floor = 1.0e-12_pr

    IF (header_flag) THEN
      IF (prd(1) .EQ. 0) THEN
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_RANS_U')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileV, 'profiles_RANS_V')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileT, 'profiles_RANS_T')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileP, 'profiles_RANS_P')
      !total enthalpy and entropy along the slip surface
      enthalpy_inviscid = 0.5_pr*bnd_profileU(n_profileUV,2)**2 + gamm(1)*bnd_profileT(n_profileUV,2)*R_in(Nspec)/(gamm(1)-1.0_pr)*F_compress
      entropy_inviscid  = bnd_profileP(n_profileUV,2)**(1.0_pr-gamm(1))*(R_in(Nspec)*bnd_profileT(n_profileUV,2))**gamm(1)
      IF(STG_flag) THEN 
        IF(stg_ransmodel == compressible_SA) THEN 
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileuv, 'profiles_RANS_uv')
        ELSE IF(stg_ransmodel == compressible_KOMET) THEN 
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileuv, 'profiles_RANS_uv')
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileTKE,'profiles_RANS_tke')
        END IF
      END IF
      IF (sgsmodel == compressible_SA) THEN
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileNUTB,'profiles_RANS_nu_t')
        ALLOCATE(bnd_profileNUT(n_profileUV, 2))
        bnd_profileNUT(1,1) = 0.0_pr 
        bnd_profileNUT(1,2) = 0.0_pr 
        DO i=2, n_profileUV
          props_loc = mu_in(Nspec)/(bnd_profileP(i,2)/R_in(Nspec)/bnd_profileT(i,2))
          IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
            props_loc = props_loc * (1.0_pr + sutherland_const)/(bnd_profileT(i,2) + sutherland_const)*bnd_profileT(i,2)**1.5_pr
          END IF
          bnd_profileNUT(i,1) = bnd_profileNUTB(i,1)
          CALL iteration(bnd_profileNUT(i,2), bnd_profileNUTB(i,2), props_loc, func, dfunc)
        END DO
      END IF
      END IF
      header_flag = .FALSE.
    END IF

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    velshift  = nlocal*(n_mom(1:dim)-1)
    eshift    = nlocal*(n_eng-1)

    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the URANS module is not set up for multiple species, requires modification'
       STOP
    END IF 

    IF(STG_flag) THEN
      IF (dim .EQ. 3) THEN
        !Calculate Smod
        IF( sgsmodel == compressible_SA ) THEN
        !DO i = 1, dim
        !  v(:,i) = u(:,n_mom(i))/u(:,n_den)
        !END DO

        !IF (saveReyAvgInt) THEN
        !DO i = 1, dim
        !  v(:,i) = u(:,n_mom_avg(i))/u(:,n_den_avg)
        !END DO
        !END IF

        CALL c_diff_fast( v(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, nlocal, meth, 10, dim, 1, dim )  
        CALL Sij_velgrad( du(1:dim,:,1:dim), nlocal, S0_ij, Smod, .TRUE.)       ! zero-trace strain-rate       
        !CALL Sij_velgrad( gradV(1:dim,:,1:dim), nlocal, S0_ij, Smod, .TRUE.)       ! zero-trace strain-rate       
        END IF !sgsmodel

        CALL STG_aux_vec_fluc(nlocal, aux_vec_fluc, jlev)
      ELSE 
        call error('synthetic turbulence generator (STG) only works for 3D cases')
      END IF
    END IF

    !IF(sgsmodel > sgsmodel_max) THEN
    !  du(1,:,:) = gradV(dim+4,:,:)
    !ELSE
    !  du(1,:,:) = gradV(dim+Nspec+1,:,:)
    !END IF
    !Calculate pressure gradient
    CALL c_diff_fast (p(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
    CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nlocal, meth, meth, 10)

    vec_fluc = 0.0_pr
    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
    IF (NS) THEN
     IF(prd(1) .EQ. 0 .AND. hardInflow .AND. inviscidTop ) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) == -1 .AND. .NOT. user_WMLES ) THEN  !inflow and viscous wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           !Correct energy                                                             
                           Lu(eshift+i_bnd) = u(eshift+i_bnd) - u(denshift+i_bnd) * bnd_profileT(1,2) * cv_in(Nspec) * F_compress      !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. face(2) == 1 ) THEN  !inflow and inviscid wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           !!pres_tmp = u(denshift+i_bnd)*bnd_profileT(n_profileUV,2)
                           !pres1 = u(denshift+i_bnd)*bnd_profileT(n_profileUV,2)
                           !!Correct pressure algebraically by imposing dp/dx=0 (outside the boundary layer). It assumes that diagonal term is correct and there is no coupling
                           !pres2 = p(i_bnd) - du(1,i_bnd,1) / du_diag(i_bnd,1) 
                           !!interpolate btw near wall value pres1 with mean temp and away wall value pres2 with mean pres
                           !tmp = 0.5_pr*(1.0_pr + tanh(20.0_pr*(distw_t(i_bnd) - BL_thickness)/BL_thickness))
                           !pres_tmp = pres1*(1.0_pr-tmp) + pres2*tmp 
                           !den_tmp  = pres_tmp / bnd_profileT(n_profileUV,2)
                           pres_tmp = p(i_bnd) - du(1,i_bnd,1) / du_diag(i_bnd,1) 
                           den_tmp  = pres_tmp / bnd_profileT(n_profileUV,2)

                           Lu(denshift+i_bnd)    = u(denshift+i_bnd) - den_tmp
                           V1 = bnd_profileU(n_profileUV,2)
                         IF (inviscidTop) THEN 
                           V2 = 0.0_pr
                         ELSE
                           V2 = bnd_profileV(n_profileUV,2)
                         END IF
                           Lu(velshift(1)+i_bnd) = u(velshift(1)+i_bnd) - den_tmp * V1                                          !Dirichlet conditions
                           Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - den_tmp * V2                                          !Dirichlet conditions
                           IF (dim .EQ. 3) Lu(velshift(3)+i_bnd) = u(velshift(3)+i_bnd) - 0.0_pr                                          !Dirichlet conditions
                           Lu(eshift+i_bnd) = u(eshift+i_bnd) - (pres_tmp * cv_in(Nspec) * F_compress &
                                           + 0.5_pr*(V1**2+V2**2)*den_tmp) !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           ! mean profiles
                           IF(distw_t(i_bnd) .LE. R2) THEN ! within the BL
                             imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                             V1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileU, distw_t(i_bnd))
                             V2 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileV, distw_t(i_bnd))
                             V3 = 0.0_pr
                             temp_tmp = interpolate_bnd_coords(imin, n_profileUV, bnd_profileT, distw_t(i_bnd))
                             !pres2= interpolate_bnd_coords(imin, n_profileUV, bnd_profileP, distw_t(i_bnd))
                           ELSE !outside the BL
                             V1 = bnd_profileU(n_profileUV,2)
                             V2 = bnd_profileV(n_profileUV,2)
                             V3 = 0.0_pr
                             temp_tmp = bnd_profileT(n_profileUV,2)
                             !pres2= bnd_profileP(n_profileUV,2)
                           END IF
                           !pres_tmp = u(denshift+i_bnd)*temp_tmp 
                           pres1 = u(denshift+i_bnd)*temp_tmp 
                           !Correct pressure algebraically by imposing dp/dx=0 (outside the boundary layer). It assumes that diagonal term is correct and there is no coupling
                           pres2 = p(i_bnd) - du(1,i_bnd,1) / du_diag(i_bnd,1) 
                           !interpolate btw near wall value pres1 with mean temp and away wall value pres2 with mean pres
                           tmp = 0.5_pr*(1.0_pr + tanh(20.0_pr*(distw_t(i_bnd) - BL_thickness)/BL_thickness))
                           pres_tmp = pres1*(1.0_pr-tmp) + pres2*tmp 
                           den_tmp  = pres_tmp / temp_tmp 

                           ! add vel perturbations
                           IF(STG_flag .AND. dim .EQ. 3) THEN

                           IF(stg_ransmodel == compressible_SA) THEN
                             IF(distw_t(i_bnd) .LE. R2) THEN ! within the BL
                               imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileuv(1:n_profileUV,1)), DIM = 1)
                               R_shear = interpolate_bnd_coords(imin, n_profileUV, bnd_profileuv, distw_t(i_bnd)) !u'v' = - nu_tb*dydU: turbulent shear stress
                             ELSE !outside the BL
                               R_shear = bnd_profileuv(n_profileUV,2)
                             END IF
                             R_normal = 2.0_pr/3.0_pr*(-R_shear)/0.3_pr ! 2/3*TKE /approx 2/3*(nu_tb*|S|/0.3) = 2/3*(-u'v'/0.3)
                           ELSE IF(stg_ransmodel == compressible_KOMET) THEN
                             IF(distw_t(i_bnd) .LE. R2) THEN ! within the BL
                               imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileuv(1:n_profileUV,1)), DIM = 1)
                               R_shear = interpolate_bnd_coords(imin, n_profileUV, bnd_profileuv, distw_t(i_bnd)) !u'v' = - nu_tb*dydU: turbulent shear stress
                               R_normal= interpolate_bnd_coords(imin, n_profileUV, bnd_profileTKE,distw_t(i_bnd)) !turbulent kinetic energy
                             ELSE !outside the BL
                               R_shear = bnd_profileuv(n_profileUV,2)
                               R_normal= bnd_profileTKE(n_profileUV,2)
                             END IF
                             R_normal = 2.0_pr/3.0_pr*R_normal ! 2/3*TKE 
                           END IF !stg_ransmodel
                             a_ij(i_bnd,:) = 0.0_pr
                             a_ij(i_bnd,1) = SQRT(R_normal)
                             a_ij(i_bnd,4) = R_shear/a_ij(i_bnd,1)
                             a_ij(i_bnd,2) = SQRT(MAX(0.0_pr, R_normal - a_ij(i_bnd,4)**2) )
                             a_ij(i_bnd,3) = SQRT(R_normal - a_ij(i_bnd,5)**2 - a_ij(i_bnd,6)**2)
                             vec_fluc(i_bnd,1) = a_ij(i_bnd,1) * aux_vec_fluc(i_bnd,1)
                             vec_fluc(i_bnd,2) = a_ij(i_bnd,4) * aux_vec_fluc(i_bnd,1) + a_ij(i_bnd,2) * aux_vec_fluc(i_bnd,2)
                             vec_fluc(i_bnd,3) = a_ij(i_bnd,5) * aux_vec_fluc(i_bnd,1) + a_ij(i_bnd,6) * aux_vec_fluc(i_bnd,2) + a_ij(i_bnd,3) * aux_vec_fluc(i_bnd,3)
                             V1 = V1 + vec_fluc(i_bnd,1)
                             V2 = V2 + vec_fluc(i_bnd,2)
                             V3 = V3 + vec_fluc(i_bnd,3)

                           END IF !STG_flag

                           ! nu_tilde
                           IF( sgsmodel == compressible_SA ) THEN
                             IF(STG_flag .AND. dim .EQ. 3) THEN
                               NUTB = (0.16_pr*delta(i_bnd))**2*Smod(i_bnd) !Eddy viscosity estimated by the Smagorinsky model
                               props_loc = mu_in(Nspec)/den_tmp
                               IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
                                 props_loc = props_loc * (1.0_pr + sutherland_const)/(temp_tmp + sutherland_const)*temp_tmp**1.5_pr
                               END IF
                               CALL iteration(NUT, NUTB, props_loc, func, dfunc)
                             ELSE
                               IF(distw_t(i_bnd) .LE. R2) THEN ! within the BL
                                 imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileNUT(1:n_profileUV,1)), DIM = 1)
                                 NUT = interpolate_bnd_coords(imin, n_profileUV, bnd_profileNUT, distw_t(i_bnd))
                               ELSE !outside the BL
                                 NUT = bnd_profileNUT(n_profileUV,2) 
                               END IF
                             END IF
                           END IF

                           ! time varying inflow
                           IF (tvInflow .AND. t .LE. tvInflow_ts) THEN
                             V1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V1
                             V2 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V2
                             IF(STG_flag .AND. dim .EQ. 3) &
                             V3 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V3
                             !IF( sgsmodel == compressible_SA ) THEN
                             !  NUT = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*NUT
                             !END IF
                           END IF

                           ! assign conservative variables
                           Lu(denshift+i_bnd)    = u(denshift+i_bnd) - den_tmp 
                           Lu(velshift(1)+i_bnd) = u(velshift(1)+i_bnd) - den_tmp * V1                          !Dirichlet conditions
                           Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - den_tmp * V2                          !Dirichlet conditions
                           IF (dim .EQ. 3) THEN 
                             IF(STG_flag) THEN 
                               Lu(velshift(3)+i_bnd) = u(velshift(3)+i_bnd) - den_tmp * V3                      !Dirichlet conditions
                             ELSE
                               Lu(velshift(3)+i_bnd) = u(velshift(3)+i_bnd) - 0.0_pr                                      !Dirichlet conditions
                             END IF 
                             Lu(eshift+i_bnd) = u(eshift+i_bnd) - (cv_in(Nspec) * F_compress * pres_tmp &
                                              + 0.5_pr*den_tmp*(V1**2 + V2**2 + V3**2))    !Dirichlet conditions
                           ELSE IF (dim .EQ. 2) THEN
                             Lu(eshift+i_bnd) = u(eshift+i_bnd) - (cv_in(Nspec) * F_compress * pres_tmp &
                                              + 0.5_pr*den_tmp*(V1**2 + V2**2))            !Dirichlet conditions
                           END IF
                           IF( sgsmodel == compressible_SA ) THEN
                             Lu(nlocal*(n_var_MT-1)+i_bnd) = u(nlocal*(n_var_MT-1)+i_bnd) - den_tmp * NUT               !Dirichlet conditions
                           END IF
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
     END IF
    END IF !NS
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

    !IF(STG_flag) THEN 
    !!tmp = 0.0_pr
    !!!--Go through all Boundary points that are specified
    !!i_p_face(0) = 1
    !!DO i=1,dim
    !!   i_p_face(i) = i_p_face(i-1)*3
    !!END DO
    !!DO face_type = 0, 3**dim - 1
    !!   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !!   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !!      CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !!      IF(nloc > 0 ) THEN 
    !!         IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  ! inlet
    !!           tmp = tmp + SUM(Smod(iloc(1:nloc)))
    !!           !DO i=1,dim
    !!           !  !PRINT *, 'vec_fluc min/max dim = ', i, par_rank, MINVAL(vec_fluc(iloc(1:nloc),i)), MAXVAL(vec_fluc(iloc(1:nloc),i))
    !!           !  tmp = tmp + SUM(vec_fluc(iloc(1:nloc),i))
    !!           !END DO
    !!         END IF
    !!      END IF
    !!   END IF
    !!END DO

    !!CALL parallel_global_sum( REAL = tmp )
    !!IF(par_rank .EQ. 0) PRINT *, 'Smod inlet sum: ', tmp
    !!IF(par_rank .EQ. 0) PRINT *, 'vec_fluc inlet sum: ', tmp

    !DO i=1,dim
    !  IF(par_rank .EQ. 0) PRINT *, 'dim = ', i
    !  CALL print_extrema(vec_fluc(:,i), nlocal, 'vec_fluc')
    !END DO
    !END IF

    !All other boundary conditions. 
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
                IF( face(2) == -1 .AND. .NOT. user_WMLES .AND. NS) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      ! For multi species implementation, will need to average for cv
                      IF (.NOT. adiabaticBtm .AND. .NOT. adiabatic) & 
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     !Dirichlet conditions - Isothermal, no slip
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
                ELSE IF( face(2) == 1  ) THEN  ! upper wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      IF (.NOT. inviscidTop) Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      ! For multi species implementation, will need to average for cv
                      IF (.NOT. inviscidTop) Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     !Dirichlet conditions - Isothermal, no slip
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
                END IF
             END IF
          END IF
       END DO
    END DO

    !!Adiabatic boundary conditions - using Neumann BC approximation
    !DO ie = 1, ne_local
    !   shift = nlocal*(ie-1)
    !   !--Go through all Boundary points that are specified
    !   i_p_face(0) = 1
    !   DO i=1,dim
    !      i_p_face(i) = i_p_face(i-1)*3
    !   END DO
    !   DO face_type = 0, 3**dim - 1
    !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !         CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! lower wall excluding the inlet corner point
    !               IF(ie == n_den) THEN
    !                  IF (.NOT. adiabaticBtm .AND. adiabatic) &
    !                    Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)
    !               ELSE IF(ie == n_eng) THEN
    !                  IF (.NOT. adiabaticBtm .AND. adiabatic) &
    !                    Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)
    !               END IF
    !            END IF
    !         END IF
    !      END IF
    !   END DO
    !END DO

  END SUBROUTINE user_algebraic_BC



  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    !REAL (pr), DIMENSION (nlocal,dim) :: du, d2u, du_comp

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    !if Neuman BC are used, need to call 
    !CALL c_diff_diag ( du_comp, d2u, jlev, nlocal, meth, meth, 10, FORCE_RECTILINEAR=.TRUE.)
    !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

    denshift = nlocal*(n_den-1)
    velshift  = nlocal*(n_mom(1:dim)-1)
    eshift    = nlocal*(n_eng-1)

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
    IF (NS) THEN
     IF(prd(1) .EQ. 0 .AND. hardInflow .AND. inviscidTop) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) == -1 .AND. .NOT. user_WMLES ) THEN  !inflow and viscous wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           Lu_diag(eshift+i_bnd) = 1.0_pr                                       !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. face(2) == 1 ) THEN  !inflow and inviscid wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           Lu_diag(denshift+i_bnd) = 1.0_pr                                     !Dirichlet conditions
                           Lu_diag(velshift(1)+i_bnd) = 1.0_pr                                  !Dirichlet conditions
                           Lu_diag(velshift(2)+i_bnd) = 1.0_pr                                  !Dirichlet conditions
                           IF (dim .EQ. 3) Lu_diag(velshift(dim)+i_bnd) = 1.0_pr                !Dirichlet conditions
                           Lu_diag(eshift+i_bnd) = 1.0_pr                                       !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           Lu_diag(denshift+i_bnd) = 1.0_pr                                     !Dirichlet conditions
                           Lu_diag(velshift(1)+i_bnd) = 1.0_pr                                  !Dirichlet conditions
                           Lu_diag(velshift(2)+i_bnd) = 1.0_pr                                  !Dirichlet conditions
                           Lu_diag(eshift+i_bnd) = 1.0_pr                                       !Dirichlet conditions
                           IF( sgsmodel == compressible_SA ) THEN
                             Lu_diag(nlocal*(n_var_MT-1)+i_bnd) = 1.0_pr                        !Dirichlet conditions
                           END IF
                           IF (dim .EQ. 3) Lu_diag(velshift(dim)+i_bnd) = 1.0_pr                !Dirichlet conditions
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
     END IF
    END IF !NS
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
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
                IF( face(2) == -1 .AND. .NOT. user_WMLES .AND. NS) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      IF (.NOT. adiabaticBtm .AND. .NOT. adiabatic) & 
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
                ELSE IF( face(2) == 1  ) THEN  ! upper wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      IF (.NOT. inviscidTop) Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      IF (.NOT. inviscidTop) Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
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

    !!Adiabatic boundary conditions - using Neumann BC approximation
    !DO ie = 1, ne_local
    !   shift = nlocal*(ie-1)
    !   !--Go through all Boundary points that are specified
    !   i_p_face(0) = 1
    !   DO i=1,dim
    !      i_p_face(i) = i_p_face(i-1)*3
    !   END DO
    !   DO face_type = 0, 3**dim - 1
    !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !         CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! lower wall excluding the inlet corner point
    !               IF(ie == n_den) THEN
    !                  IF (.NOT. adiabaticBtm .AND. adiabatic) &
    !                    Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)
    !               ELSE IF(ie == n_eng) THEN
    !                  IF (.NOT. adiabaticBtm .AND. adiabatic) &
    !                    Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)
    !               END IF
    !            END IF
    !         END IF
    !      END IF
    !   END DO
    !END DO

  END SUBROUTINE user_algebraic_BC_diag



  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift, denshift, eshift
    INTEGER, DIMENSION (dim) :: velshift 
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd
    REAL (pr) :: p_bc

    REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland
    REAL (pr) :: delta_min
    REAL (pr) :: tmp1, tmp2

    denshift = nlocal*(n_den-1)
    velshift  = nlocal*(n_mom(1:dim)-1)
    eshift    = nlocal*(n_eng-1)

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
    IF (NS) THEN
     IF(prd(1) .EQ. 0 .AND. hardInflow .AND. inviscidTop) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) == -1 .AND. .NOT. user_WMLES ) THEN  !inflow and viscous wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           rhs(eshift+i_bnd) = 0.0_pr                                       !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. face(2) == 1 ) THEN  !inflow and inviscid wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           rhs(denshift+i_bnd) = 0.0_pr                                  !Dirichlet conditions
                           rhs(velshift(1)+i_bnd) = 0.0_pr                                  !Dirichlet conditions
                           rhs(velshift(2)+i_bnd) = 0.0_pr                                  !Dirichlet conditions
                           IF (dim .EQ. 3) rhs(velshift(dim)+i_bnd) = 0.0_pr                !Dirichlet conditions
                           rhs(eshift+i_bnd) = 0.0_pr                                       !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           rhs(denshift+i_bnd) = 0.0_pr                                  !Dirichlet conditions
                           rhs(velshift(1)+i_bnd) = 0.0_pr                                  !Dirichlet conditions
                           rhs(velshift(2)+i_bnd) = 0.0_pr                                  !Dirichlet conditions
                           rhs(eshift+i_bnd) = 0.0_pr                                       !Dirichlet conditions
                           IF( sgsmodel == compressible_SA ) THEN
                             rhs(nlocal*(n_var_MT-1)+i_bnd) = 0.0_pr                        !Dirichlet conditions
                           END IF
                           IF (dim .EQ. 3) rhs(velshift(dim)+i_bnd) = 0.0_pr                !Dirichlet conditions
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
     END IF
    END IF !NS
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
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
                IF( face(2) == -1 .AND. .NOT. user_WMLES .AND. NS) THEN  ! lower wall
                   IF(ie == n_mom(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      IF (.NOT. adiabaticBtm .AND. .NOT. adiabatic) & 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      !rhs(shift+iloc(1:nloc)) = 80.0_pr*mu_in(Nspec)/(delta_n**2)      ! wall level (delta_n, orig by input)
                      rhs(shift+iloc(1:nloc)) = C_delta_n*mu_in(Nspec)/(delta_n**2)      ! wall level (delta_n, orig by input)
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
                ELSE IF( face(2) == 1  ) THEN  ! upper wall
                   IF(ie == n_mom(1)) THEN
                      IF (.NOT. inviscidTop) rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      IF (.NOT. inviscidTop) rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      IF (.NOT. inviscidTop) rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      IF (.NOT. inviscidTop) THEN
                        rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
                      ELSE 
                        rhs(shift+iloc(1:nloc)) = Ksgs_init                    ! freestream level
                      END IF
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      IF (.NOT. inviscidTop) THEN
                        rhs(shift+iloc(1:nloc)) = C_delta_n*mu_in(Nspec)/(delta_n**2)      ! wall level (delta_n, orig by input)
                        ! variable viscosity
                        IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
                           temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
                           ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
                           local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
                           rhs(shift+iloc(1:nloc)) = rhs(shift+iloc(1:nloc)) * local_sutherland( iloc(1:nloc) )
                        END IF
                      ELSE
                        rhs(shift+iloc(1:nloc)) = Kdiss_init      ! freestream level
                      END IF
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      IF (.NOT. inviscidTop) THEN
                        rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
                      ELSE
                        rhs(shift+iloc(1:nloc)) = mutil_init !u(iloc(1:nloc),n_den) * bnd_profileNUT(n_profileUV,2)*EXP(-1.0_pr*(distw_t(iloc(1:nloc))-R2)/R2)                    ! freestream level
                      END IF
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !!Adiabatic boundary conditions - using Neumann BC approximation
    !DO ie = 1, ne_local
    !   shift = nlocal*(ie-1)
    !   !--Go through all Boundary points that are specified
    !   i_p_face(0) = 1
    !   DO i=1,dim
    !      i_p_face(i) = i_p_face(i-1)*3
    !   END DO
    !   DO face_type = 0, 3**dim - 1
    !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !         CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! lower wall excluding the inlet corner point
    !               IF(ie == n_den) THEN
    !                  IF (.NOT. adiabaticBtm .AND. adiabatic) &
    !                    rhs(shift+iloc(1:nloc)) = 0.0_pr
    !               ELSE IF(ie == n_eng) THEN
    !                  IF (.NOT. adiabaticBtm .AND. adiabatic) &
    !                    rhs(shift+iloc(1:nloc)) = 0.0_pr
    !               END IF
    !            END IF
    !         END IF
    !      END IF
    !   END DO
    !END DO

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
    USE db_tree
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping 

    INTEGER :: face_type, wlt_type, k, j, j_df, i, imin
    INTEGER :: i_bnd, i_internal
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    REAL (pr) :: frac, R1, R2, R5, R6
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm, bnd_coords_top
    INTEGER, SAVE :: n_coords_btm = 0
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr, R7=0.0_pr, R8=0.0_pr, R9=0.0_pr, R10=0.0_pr

    REAL (pr) :: btm_local, top_local

    INTEGER, SAVE :: nxyz_j_mx(1:2)
    INTEGER :: tmp_int 

    user_mapping(:,1:dim) = xlocal(:,1:dim)

    IF(  dim .GE. 3 .AND. transform_dir(dim) .NE. 0  )   THEN
       CALL error( 'Incorrect transform directions for NASA 2D hump case.  Check transform_dir()' )
    END IF

    ! Set up to normalize against 
    !R1 = MINVAL( x(:,1) )
    !R2 = MAXVAL( x(:,1) )
    !CALL parallel_global_sum(REALMINVAL=R1)
    !CALL parallel_global_sum(REALMAXVAL=R2)

    !R5 = MINVAL( x(:,2) )
    !R6 = MAXVAL( x(:,2) )
    !CALL parallel_global_sum(REALMINVAL=R5)
    !CALL parallel_global_sum(REALMAXVAL=R6)

    R1 = xyzlimits(1,1)
    R2 = xyzlimits(2,1)
    R5 = xyzlimits(1,2)
    R6 = xyzlimits(2,2)

    IF (header_flag) THEN
      CALL bnd_coords_input(R3, R4, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
      CALL bnd_coords_input(R3, R4, n_coords_top, bnd_coords_top, 'bnd_coords_top')
      IF (clusterInX) THEN 
      nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
      tmp_int = nxyz_j_mx(1)*I_clusterInX(1)/I_clusterInX(2) !19/32 !1/2 !dividing point for mesh clustering in x direction, i.e. located at 19/32 (user defined) of the total points in non-adapitve index
      R7 = (R2 - R1)/real(nxyz_j_mx(1),pr)*real((tmp_int),pr) + R1
      R8 = SP_point !0.7_pr !dividing point's x-coordinate in physical domain, i.e. around the separation region (x=0.7, user defined) of the hump
      tmp_int = nxyz_j_mx(1)*I_clusterInX(3)/I_clusterInX(4) !3/8 !dividing point for mesh clustering in x direction, i.e. located at 3/8 (user defined) of the total points in non-adapitve index
      R9 = (R2 - R1)/real(nxyz_j_mx(1),pr)*real((tmp_int),pr) + R1
      R10 = LE_point !0.0_pr !dividing point's x-coordinate in physical domain, i.e. the leading edge (x=0.0, user defined) of the hump
      END IF
      header_flag = .FALSE.
    END IF

    IF (transform_dir(2) .EQ. 1) THEN

    DO j = 1, j_lev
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
                      
                      IF (transform_dir(1) .EQ. 1) THEN
                        IF (clusterInX) THEN
                          IF (user_mapping(i_bnd, 1) .GE. R7) THEN
                            frac = (user_mapping(i_bnd, 1) - R7) / (R2 - R7)
                            user_mapping(i_bnd, 1) = (1.0_pr + TANH(mesh_cluster_param_1 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_1) + 1.0e-10_pr)) * (R4 - R8) + R8
                          !ELSE
                          !  frac = (R7 - user_mapping(i_bnd, 1)) / (R7 - R1)
                          !  user_mapping(i_bnd, 1) = R8 - (1.0_pr + TANH(mesh_cluster_param_2 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_2) + 1.0e-10_pr)) * (R8 - R3)
                          ELSE IF (user_mapping(i_bnd, 1) .GE. R9 .AND. user_mapping(i_bnd, 1) .LT. R7) THEN
                            frac = (user_mapping(i_bnd, 1) - R9) / (R7 - R9)
                            user_mapping(i_bnd, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
                          ELSE
                            frac = (R9 - user_mapping(i_bnd, 1)) / (R9 - R1)
                            user_mapping(i_bnd, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
                          END IF
                        ELSE
                          frac = (user_mapping(i_bnd, 1) - R1) / (R2 - R1)
                          user_mapping(i_bnd, 1) = frac * (R4 - R3) + R3
                        END IF
                      END IF
                      imin = MINLOC(ABS(user_mapping(i_bnd,1) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
                      user_mapping(i_bnd, 2) = interpolate_bnd_coords(imin, n_coords_btm, bnd_coords_btm, user_mapping(i_bnd, 1))

                   END DO
                END DO
             END DO
          ELSE IF( face(2) == 1  ) THEN                                 !top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      
                      IF (transform_dir(1) .EQ. 1) THEN
                        IF(clusterInX) THEN
                          IF (user_mapping(i_bnd, 1) .GE. R7) THEN
                            frac = (user_mapping(i_bnd, 1) - R7) / (R2 - R7)
                            user_mapping(i_bnd, 1) = (1.0_pr + TANH(mesh_cluster_param_1 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_1) + 1.0e-10_pr)) * (R4 - R8) + R8
                          !ELSE
                          !  frac = (R7 - user_mapping(i_bnd, 1)) / (R7 - R1)
                          !  user_mapping(i_bnd, 1) = R8 - (1.0_pr + TANH(mesh_cluster_param_2 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_2) + 1.0e-10_pr)) * (R8 - R3)
                          ELSE IF (user_mapping(i_bnd, 1) .GE. R9 .AND. user_mapping(i_bnd, 1) .LT. R7) THEN
                            frac = (user_mapping(i_bnd, 1) - R9) / (R7 - R9)
                            user_mapping(i_bnd, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
                          ELSE
                            frac = (R9 - user_mapping(i_bnd, 1)) / (R9 - R1)
                            user_mapping(i_bnd, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
                          END IF
                        ELSE
                          frac = (user_mapping(i_bnd, 1) - R1) / (R2 - R1)
                          user_mapping(i_bnd, 1) = frac * (R4 - R3) + R3
                        END IF
                      END IF
                      imin = MINLOC(ABS(user_mapping(i_bnd,1) - bnd_coords_top(1:n_coords_top,1)), DIM = 1)
                      user_mapping(i_bnd, 2) = interpolate_bnd_coords(imin, n_coords_top, bnd_coords_top, user_mapping(i_bnd, 1))

                   END DO
                END DO
             END DO
          ELSE                                                         !other locations
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_internal = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      
                      IF (transform_dir(1) .EQ. 1) THEN
                        IF(clusterInX) THEN
                          IF (user_mapping(i_internal, 1) .GE. R7) THEN
                            frac = (user_mapping(i_internal, 1) - R7) / (R2 - R7)
                            user_mapping(i_internal, 1) = (1.0_pr + TANH(mesh_cluster_param_1 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_1) + 1.0e-10_pr)) * (R4 - R8) + R8
                          !ELSE
                          !  frac = (R7 - user_mapping(i_internal, 1)) / (R7 - R1)
                          !  user_mapping(i_internal, 1) = R8 - (1.0_pr + TANH(mesh_cluster_param_2 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_2) + 1.0e-10_pr)) * (R8 - R3)
                          ELSE IF (user_mapping(i_internal, 1) .GE. R9 .AND. user_mapping(i_internal, 1) .LT. R7) THEN
                            frac = (user_mapping(i_internal, 1) - R9) / (R7 - R9)
                            user_mapping(i_internal, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
                          ELSE
                            frac = (R9 - user_mapping(i_internal, 1)) / (R9 - R1)
                            user_mapping(i_internal, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
                          END IF
                        ELSE
                          frac = (user_mapping(i_internal, 1) - R1) / (R2 - R1)
                          user_mapping(i_internal, 1) = frac * (R4 - R3) + R3
                        END IF
                      END IF
                      imin = MINLOC(ABS(user_mapping(i_internal,1) - bnd_coords_btm(1:n_coords_btm,1)), DIM =1 )
                      btm_local = interpolate_bnd_coords(imin, n_coords_btm, bnd_coords_btm, user_mapping(i_internal, 1))
                      imin = MINLOC(ABS(user_mapping(i_internal,1) - bnd_coords_top(1:n_coords_top,1)), DIM =1 )
                      top_local = interpolate_bnd_coords(imin, n_coords_top, bnd_coords_top, user_mapping(i_internal, 1))
                      IF (viscousTop .OR. refineTopGrid) THEN
                        user_mapping(i_internal, 2) = 0.5_pr + 0.5_pr*TANH( mesh_cluster_param_0 * ( (xlocal(i_internal,2) - R5 ) / (R6 - R5) - 0.5_pr  ) ) / ( TANH( mesh_cluster_param_0 * 0.5_pr ) + 1.0e-10_pr ) !clustering of type tanh in eta direction and normalizing into range from 0 and 1
                      ELSE
                        user_mapping(i_internal, 2) = 1.0_pr + TANH( mesh_cluster_param_0 * ( (xlocal(i_internal,2) - R5 ) / (R6 - R5) - 1.0_pr  ) ) / ( TANH( mesh_cluster_param_0  ) + 1.0e-10_pr ) !clustering of type tanh in eta direction and normalizing into range from 0 and 1
                      END IF
                      user_mapping(i_internal, 2) = user_mapping(i_internal, 2) * (top_local - btm_local) + btm_local !rescaling clustering from eta to y direction

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

    END IF !transform_dir(2) = 1

    !IF (par_rank .EQ. 0) print *, 'I am here at station 2.'


  END FUNCTION user_mapping

  FUNCTION user_set_ixyz_cls(ixyz_w, flag)
    USE wlt_vars!, ONLY: dim 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag
    INTEGER  :: j_plane_loc, step
    INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
    INTEGER, DIMENSION (dim) :: user_set_ixyz_cls

    user_set_ixyz_cls = ixyz_w

    IF(user_WMLES) THEN

      j_plane_loc = MIN(j_additional_planes,j_mx)
      step = MAX(1,2**(j_mx-j_plane_loc))

    IF(flag == -1) THEN! bottom wall
      user_set_ixyz_cls(1) = ixy_cls(ixyz_w(1)/step+1,1)
      user_set_ixyz_cls(2) = ixy_cls(ixyz_w(1)/step+1,2)
    ELSE IF(flag == 1) THEN! top wall
      CALL error('TOP boundary is not a modeled no-slip wall.')
    END IF

    END IF ! user_WMLES
  END FUNCTION user_set_ixyz_cls

  FUNCTION user_rhs (u_integrated,scalar)
    USE shared_gradU
#ifdef timer_aux_db
    USE db_tree
#endif
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    REAL (pr), DIMENSION (ng,ne) :: u_integrated_aux

    INTEGER, PARAMETER :: meth = HIGH_ORDER

    INTEGER :: i
    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old

    REAL (pr), SAVE :: t_old = -1.0_pr

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    REAL (pr), DIMENSION (4,ng,dim) :: duF, d2u
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ng) :: sos,press,Uvel,f_rho,f_u,f_T,f_P,fp_u !,fp_T,fp_P,fp_rho
    !REAL (pr), DIMENSION (ng) :: tmp_field
    REAL (pr), DIMENSION (ng,4) :: aux_var
    REAL (pr), DIMENSION (ng, 1:dim) :: aux_vec_fluc

    INTEGER :: wlt_type, j, k, j_df, imin, i_bnd, shift

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileuv, bnd_profileTKE
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    REAL (pr) :: R_normal, R_shear
    REAL (pr), DIMENSION (dim*(dim+1)/2) :: a_ij
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    u_integrated_aux = u_integrated
    IF(user_WMLES) THEN
      CALL compressible_primitive(u_integrated_aux, meth+5) !meth+5  = 6 uses special stencils for the wall adjacent points and regular high order stencils for the others. This meth is only for viscous flux terms
    ELSE
      CALL compressible_primitive(u_integrated_aux, meth) 
    END IF
    IF ( sgsmodel > sgsmodel_max) CALL URANS_compressible_primitive(u_integrated_aux, meth)

    !!$IF(user_WMLES) THEN
    ! Modify wall values based on wall modeled boundary conditions (only for the first stage of RK)
    IF(user_WMLES .AND. t_old .NE. t) THEN
      IF (par_rank == 0) PRINT *, 'CALL wmles_comp_pre_project_BC'
      CALL wmles_comp_pre_project_BC(u_integrated_aux, meth)

      !Redo primitive variables and their gradients calculations because u_integrated_aux is modified in wmles_comp_pre_project_BC
      CALL compressible_primitive(u_integrated_aux, meth+5) !meth+5  = 6 uses special stencils for the wall adjacent points and regular high order stencils for the others. This meth is only for viscous flux terms
    END IF !user_WMLES

    CALL compressible_rhs ( user_rhs, u_integrated_aux, meth) 
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of compressible_rhs'
    CALL aux_db_timer()
#endif
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_rhs( user_rhs, u_integrated_aux, meth )
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of URANS_compressible_rhs'
    CALL aux_db_timer()
#endif
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_rhs ( user_rhs, u_integrated_aux, meth) 
    IF( user_WMLES ) CALL wmles_comp_rhs(user_rhs, u_integrated_aux, meth)
    !!$! Modify wall fluxes with wall shear stresses and heat flux obtained from the RANS wall model (only for the first stage of RK)
    !!$IF(user_WMLES .AND. t_old .NE. t) THEN
    !!$  CALL wmles_comp_rhs(user_rhs, u_integrated_aux, meth)
    !!$END IF

!--------------------------------------------------------------------------------------------------------------
!--------------------------------------------------LODI NSCBC--------------------------------------------------
!--------------------------------------------------------------------------------------------------------------
  IF(NS) THEN
    !! Calculate mean u, v, pressure and temperature
    IF(.NOT. saveReyAvgInt) CALL error('The LODI NSCBC requires the time-averaged conserative variables')

    IF (freund_inoutflow_type == 2 .AND. LODI_mean_type ==1) THEN
       f_rho(:) = u(:,n_den_init)
       f_u(:) = u(:,n_mom_init(1)) / u(:,n_den_init)
       f_P(:) = (u(:,n_eng_init)-0.5_pr*SUM(u(:,n_mom_init(1:dim))**2,DIM=2)/u(:,n_den_init))/cv_in(Nspec)*R_in(Nspec)/F_compress
       f_T(:) = f_P(:)/R_in(Nspec)/u(:,n_den_init)

    ELSE ! freund_inoutflow_type

       f_rho(:) = u(:,n_den_avg)
       f_u(:) = u(:,n_mom_avg(1)) / u(:,n_den_avg)
    IF(n_prs_avg .EQ. 0 .AND. n_temp_avg .EQ. 0) THEN
       f_P(:) = (u(:,n_eng_avg) - 0.5_pr*SUM(u(:,n_mom_avg(1:dim))**2,DIM=2)/u(:,n_den_avg))/(cv_in(Nspec)/R_in(Nspec)*F_compress)
       f_T(:) = f_P(:) / u(:,n_den_avg)
    ELSE IF(n_prs_avg .NE. 0 .AND. n_temp_avg .EQ. 0) THEN
       f_P(:) = u(:,n_prs_avg)
       f_T(:) = f_P(:) / u(:,n_den_avg) / R_in(Nspec)
    ELSE IF(n_prs_avg .EQ. 0 .AND. n_temp_avg .NE. 0) THEN
       f_T(:) = u(:,n_temp_avg)
       f_P(:) = f_T(:) * u(:,n_den_avg) * R_in(Nspec)
    ELSE IF(n_prs_avg .NE. 0 .AND. n_temp_avg .NE. 0) THEN
       f_P(:) = u(:,n_prs_avg)
       f_T(:) = u(:,n_temp_avg)
    END IF

    END IF ! freund_inoutflow_type

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamm(1)*R_in(Nspec)*f_T(:))! Speed of sounds based on mean flow
    !! calculate the pressure 
    press(:) = calc_pressure( u_integrated_aux, ng, ne ) 
    !! Calcualte the U velocity
    Uvel(:) = u_integrated_aux(:,n_mom(1))/u_integrated_aux(:,n_den)

    !PRINT*, 'U-C maximum is: ', MAXVAL(Uvel(:) - sos(:))

    aux_var(:,1) = Uvel(:)  - f_u(:) ! u fluctuation
    aux_var(:,2) = press(:) - f_P(:) ! p fluctuation
    IF (freund_inoutflow_type == 2 .AND. LODI_mean_type ==1) THEN
    aux_var(:,3) = u_integrated_aux(:,n_mom(2)) - u(:,n_mom_init(2))  ! Y mom fluctuation
    IF (dim .EQ. 3) aux_var(:,4) = u_integrated_aux(:,n_mom(3)) - u(:,n_mom_init(3))  ! Z mom fluctuation
    ELSE
    aux_var(:,3) = u_integrated_aux(:,n_mom(2)) - u(:,n_mom_avg(2))  ! Y mom fluctuation
    IF (dim .EQ. 3) aux_var(:,4) = u_integrated_aux(:,n_mom(3)) - u(:,n_mom_avg(3))  ! Z mom fluctuation
    END IF

    !tmp_field(:) = 0.5_pr*(1.0_pr + tanh(20.0_pr*(distw_t(:) - BL_thickness)/BL_thickness))
    !aux_var(:,1) = (1.0_pr - tmp_field(:))*(Uvel(:)  - f_u(:)) + tmp_field(:)*f_u(:) ! u fluctuation
    !aux_var(:,2) = (1.0_pr - tmp_field(:))*(press(:) - f_P(:)) + tmp_field(:)*f_P(:) ! p fluctuation
    !aux_var(:,3) = (1.0_pr - tmp_field(:))*(u_integrated_aux(:,n_mom(2)) - u(:,n_mom_avg(2))) + tmp_field(:)*u(:,n_mom_avg(2))  ! Y mom fluctuation
    !aux_var(:,4) = (1.0_pr - tmp_field(:))*(u_integrated_aux(:,n_mom(3)) - u(:,n_mom_avg(3))) + tmp_field(:)*u(:,n_mom_avg(3))  ! Z mom fluctuation

    !! Forward derivative
    CALL c_diff_fast( aux_var(:,1:dim+1), duF(1:dim+1,1:ng,1:dim), d2u(1:dim+1,1:ng,1:dim), j_lev, ng, 1, 10, dim+1, 1, dim+1) !! derivatives are low order downwind or forward-biased at the boundary

    !! Get du'/dt
    IF (header_flag) THEN
      IF(STG_flag) THEN
        IF(stg_ransmodel == compressible_SA) THEN 
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileuv, 'profiles_RANS_uv')
        ELSE IF(stg_ransmodel == compressible_KOMET) THEN 
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileTKE,'profiles_RANS_tke')
        END IF
      END IF
      header_flag = .FALSE.
    END IF

    IF (STG_flag .AND. dim .EQ. 3) THEN
       CALL STG_aux_vec_fluc(ng, aux_vec_fluc, j_lev, dt_flag=.TRUE.)

       fp_u(:) = 0.0_pr
       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                         IF(stg_ransmodel == compressible_SA) THEN
                           IF(distw_t(i_bnd) .LE. R2) THEN ! within the BL
                             imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileuv(1:n_profileUV,1)), DIM = 1)
                             R_shear = interpolate_bnd_coords(imin, n_profileUV, bnd_profileuv, distw_t(i_bnd)) !u'v' = - nu_tb*dydU: turbulent shear stress
                           ELSE !outside the BL
                             R_shear = bnd_profileuv(n_profileUV,2)
                           END IF
                           R_normal = 2.0_pr/3.0_pr*(-R_shear)/0.3_pr ! 2/3*TKE /approx 2/3*(nu_tb*|S|/0.3) = 2/3*(-u'v'/0.3)
                         ELSE IF(stg_ransmodel == compressible_KOMET) THEN
                           IF(distw_t(i_bnd) .LE. R2) THEN ! within the BL
                             imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileTKE(1:n_profileUV,1)), DIM = 1)
                             R_normal= interpolate_bnd_coords(imin, n_profileUV, bnd_profileTKE,distw_t(i_bnd)) !turbulent kinetic energy
                           ELSE !outside the BL
                             R_normal= bnd_profileTKE(n_profileUV,2)
                           END IF
                           R_normal = 2.0_pr/3.0_pr*R_normal ! 2/3*TKE
                         END IF !stg_ransmodel
                         a_ij(:) = 0.0_pr
                         a_ij(1) = SQRT(R_normal)
                         fp_u(i_bnd) = a_ij(1) * aux_vec_fluc(i_bnd,1)
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
    END IF !STG_flag

!--Go through all Boundary points that are specified
    shift = ng*(n_den-1)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                user_rhs(shift+iloc(1:nloc)) = - gamm(1)*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2 &
                                               * (duF(2,iloc(1:nloc),1)*F_compress - f_rho(iloc(1:nloc))*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),1))  & !! the X mom term
                                               - duF(3,iloc(1:nloc),2) 
                IF(dim .EQ. 3) user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) - duF(4,iloc(1:nloc),3)
                IF(STG_flag .AND. dim .EQ. 3) THEN 
                  IF (stg_ransmodel == compressible_SA .OR. stg_ransmodel == compressible_KOMET) THEN
                  user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) - f_rho(iloc(1:nloc))*( - gamm(1)/sos(iloc(1:nloc))*fp_u(iloc(1:nloc))) 
                  END IF
                END IF

            END IF
          END IF
       END IF
    END DO
  END IF !NS
!--------------------------------------------------------------------------------------------------------------
!--------------------------------------------------LODI NSCBC--------------------------------------------------
!--------------------------------------------------------------------------------------------------------------

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradConserv(u_integrated_aux, ng, ne, 0, .TRUE., .FALSE.) 
    ELSE
    ! dual_diff_flag = F, return phys diffs only
    CALL compressible_gradConserv(u_integrated_aux, ng, ne, 0, .FALSE., .FALSE.)
    END IF
    END IF

    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated_aux ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated_aux, j_lev ) 
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of freund rhs'
    CALL aux_db_timer()
#endif

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated_aux,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

    t_old = t

  END FUNCTION user_rhs



  FUNCTION user_Drhs (u_p, u_prev, meth)
    USE shared_gradU
#ifdef timer_aux_db
    USE db_tree
#endif
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL compressible_primitive_pert(u_p, u_prev, meth)
    IF ( sgsmodel > sgsmodel_max) CALL URANS_compressible_primitive_pert(u_p, u_prev, meth)

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of compressible_Drhs'
    CALL aux_db_timer()
#endif
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs( user_Drhs, u_p, u_prev, meth )
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of URANS_compressible_Drhs'
    CALL aux_db_timer()
#endif
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF( user_WMLES ) CALL wmles_comp_Drhs(user_Drhs, u_p, u_prev, meth )

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradConserv(u_p, ng, ne, 0, .TRUE., .FALSE.)
    ELSE
    ! dual_diff_flag = F, return phys diffs only
    CALL compressible_gradConserv(u_p, ng, ne, 0, .FALSE., .FALSE.)
    END IF
    END IF

    IF ( use_freund_damping ) CALL freund_damping_drhs( user_Drhs, u_p, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs( user_Drhs, u_p, u_prev, j_lev ) 
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of freund Drhs'
    CALL aux_db_timer()
#endif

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
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs_diag( user_Drhs_diag, u_prev, meth )
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_Drhs_diag(user_Drhs_diag,u_prev,meth )
    IF( user_WMLES ) CALL wmles_comp_Drhs_diag(user_Drhs_diag,u_prev,meth )

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF

  END FUNCTION user_Drhs_diag


  SUBROUTINE user_project (ulocal, p, nlocal, meth)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: ulocal
    REAL (pr), DIMENSION (nlocal) :: temp, pres !, v_t
    REAL (pr), DIMENSION (nlocal, 1:dim+3) :: tmp_array
    REAL (pr), DIMENSION (nlocal,dim) :: v !velocity
    REAL (pr), DIMENSION (nlocal,dim) :: dpres, convect_term
    REAL (pr), DIMENSION (1:dim+3, nlocal, dim) :: du  
    REAL (pr), DIMENSION (1:dim+3, nlocal, dim) :: d2u 
    REAL (pr), DIMENSION (nlocal,dim) :: normal_vec
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    !REAL (pr), DIMENSION (dim, nlocal, dim) :: dux, dun
    !REAL (pr), DIMENSION (dim, nlocal, dim) :: dux_dummy, dun_dummy

    INTEGER :: i, j
    INTEGER :: face_type 
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: wlt_type, k, j_df, imin, i_bnd, idim

    LOGICAL, SAVE :: header_flag_btm = .TRUE.
    LOGICAL, SAVE :: header_flag_top = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm, bnd_coords_top, curvature_top
    INTEGER, SAVE :: n_coords_btm = 0
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    REAL (pr) :: floor, tmp1, tmp2
        
    floor = 1.0e-12_pr

    IF(user_WMLES) THEN
      CALL wmles_comp_pre_project_BC(u, meth, slip_wall=.TRUE.) 
    END IF

    IF (adiabaticBtm .OR. inviscidTop) THEN
       temp(1:nlocal) = (ulocal(1:nlocal,n_eng) - 0.5_pr*SUM(ulocal(1:nlocal,n_mom(1:dim))**2,DIM=2)/ulocal(1:nlocal,n_den))/cv_in(Nspec)/F_compress/ulocal(1:nlocal,n_den)
       pres(1:nlocal) = ulocal(1:nlocal,n_den)*R_in(Nspec)*temp(1:nlocal)
       tmp_array(:,1) = temp(:)
       tmp_array(:,2) = pres(:)
       !CALL print_extrema(temp(1:nlocal), nlocal, 'temperature in user_algebraic_BC')

       !Calculate temperature/pressure gradient
       !CALL c_diff_fast (temp(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
       !CALL c_diff_fast (pres(:), du(2,:,:), d2u(2,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
       CALL c_diff_fast (tmp_array(:,1:2), du(1:2,:,:), d2u(1:2,:,:), j_lev, nlocal, meth, 10, 2, 1, 2)
       CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nlocal, meth, meth, 10)

       dpres(:,1:dim) = du(2,:,1:dim)

       !NOTE: this jobcobian matrix dux = dx_i/dxi_i is incorrect for H-type periodic boundary condition
       !CALL c_diff_fast (u(1:nlocal, n_map(1:dim)), dux(1:dim,1:nlocal,1:dim), dux_dummy, j_lev, nlocal, meth, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
       !DO idim = 1, dim
       !  IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
       !    dux(1:dim,:,idim) = 0.0_pr
       !    dux(idim,:,1:dim) = 0.0_pr
       !    dux(idim,:,idim)  = 1.0_pr
       !  END IF
       !END DO
    END IF

    IF (dim .GE. 2) THEN

     !Imposing adiabatic boundary condition at the bottom wall
     IF (adiabaticBtm) THEN

        !IF (header_flag_btm) THEN
        !  CALL bnd_coords_input(R1, R2, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
        !  header_flag_btm = .FALSE.
        !END IF

        DO j = 1, j_lev
           i_p_face(0) = 1
           DO i=1,dim
              i_p_face(i) = i_p_face(i-1)*3
           END DO
           DO face_type = 0, 3**dim - 1
              face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
              IF( face(2) == -1 ) THEN                !adiabatic bottom wall
                 DO wlt_type = MIN(j-1,1),2**dim-1
                    DO j_df = j, j_lev
                       DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                          i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            normal_dir = 0.0_pr
                            tang_dir = 0.0_pr
                            !imin = MINLOC(ABS(u(i_bnd,n_map(1)) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
                            !normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0) 
                            tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                            tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                            normal_dir(1) = - tang_dir(2)
                            normal_dir(2) =   tang_dir(1)
                            !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=0. It assumes that diagonal term is correct and there is no coupling
                            temp(i_bnd) = temp(i_bnd) - (normal_dir(1)*du(1,i_bnd,1) + normal_dir(2)*du(1,i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                            ulocal(i_bnd,n_eng) = temp(i_bnd) * cv_in(Nspec) * F_compress * ulocal(i_bnd,n_den) !Calculate total energy with no-slip BC

                       END DO
                    END DO
                 END DO
              END IF
           END DO
        END DO

     END IF !adiabaticBtm

     !correct the velocity components as no-penetration velocity
     IF(inviscidTop) THEN

       !project velocity to wall tengential direction
       CALL vel_teng_project(ulocal, nlocal, meth, 1)

     IF(presGradType == 2) THEN
       DO i = 1,dim
         v(:,i) = ulocal(:,n_mom(i))/ulocal(:,n_den)
         tmp_array(:,i+2) = v(:,i)
       END DO

       CALL c_diff_fast (tmp_array(:,2+1:2+dim), du(2+1:2+dim,:,:), d2u(2+1:2+dim,:,:), j_lev, nlocal, meth, 10, dim, 1, dim)

       !convect_term = (u_j*d_j)u_i
       DO i = 1,dim
         convect_term(:,i) = SUM(v(:,1:dim)*du(2+i,:,1:dim),DIM=2)
       END DO
     ELSE 
       convect_term(:,:) = 0.0_pr
     END IF

       !project pressure using dp/dn = rho * n_i * (u_j*d_j)u_i 
       CALL pressure_project(ulocal, nlocal, meth, pres, dpres, convect_term, 1)

       !IF (header_flag_top) THEN
       !  CALL bnd_coords_input(R1, R2, n_coords_top, curvature_top, 'curvature_top')
       !  header_flag_top = .FALSE.
       !END IF

       !!!Calculate density gradient
       !!CALL c_diff_fast (ulocal(:,n_den), du(2,:,:), d2u(2,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)

       !DO j = 1, j_lev
       !   i_p_face(0) = 1
       !   DO i=1,dim
       !      i_p_face(i) = i_p_face(i-1)*3
       !   END DO
       !   DO face_type = 0, 3**dim - 1
       !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       !      !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN                                 !top wall (slip BC) except the inflow points
       !      IF( face(2) == 1 ) THEN                                 !top wall (slip BC) 
       !         DO wlt_type = MIN(j-1,1),2**dim-1
       !            DO j_df = j, j_lev
       !               DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
       !                  i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

       !                    normal_dir = 0.0_pr
       !                    tang_dir = 0.0_pr
       !                    !imin = MINLOC(ABS(u(i_bnd,n_map(1)) - bnd_coords_top(1:n_coords_top,1)), DIM = 1)
       !                    !normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 1)
       !                    !tang_dir(1) = - normal_dir(2)
       !                    !tang_dir(2) = normal_dir(1)
       !                    tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
       !                    tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
       !                    normal_dir(1) =   tang_dir(2)
       !                    normal_dir(2) = - tang_dir(1)

       !                    !!Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=0. It assumes that diagonal term is correct and there is no coupling
       !                    !temp(i_bnd) = temp(i_bnd) - (normal_dir(1)*du(1,i_bnd,1) + normal_dir(2)*du(1,i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))

       !                    !Correct wall pressure algebraically by imposing dp/dn = rho * ut_mag**2 * kappa * gamm * Ma**2 while satisfying constant total enthalpy 0.5*ut_mag**2 + gamm*P/rho/((gamm-1)*gamm*Ma**2) and entropy P/rho**gamm
       !                    imin = MINLOC(ABS(u(i_bnd,n_map(1)) - curvature_top(1:n_coords_top,1)), DIM = 1)
       !                    tmp2 = interpolate_bnd_coords(imin, n_coords_top, curvature_top, u(i_bnd,n_map(1)))
       !                    !pres(i_bnd) = ( pres(i_bnd) - (normal_dir(1)*du(2,i_bnd,1) + normal_dir(2)*du(2,i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2)) ) & 
       !                    !                    / ( 1.0_pr - 2.0_pr*tmp2/F_compress*(enthalpy_inviscid/R_in(Nspec)/temp(i_bnd) - gamm(1)/(gamm(1)-1.0_pr)*F_compress)/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2)) )
       !                    coeff1 = 2.0_pr*tmp2/F_compress/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
       !                    coeff2 = gamm(1)/(gamm(1)-1.0_pr)*F_compress
       !                    tmp1   =  pres(i_bnd) - (normal_dir(1)*du(2,i_bnd,1) + normal_dir(2)*du(2,i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
       !                    CALL iteration(pres(i_bnd), tmp1, 1.0_pr, funcP, dfuncP) !solve for pres iteratively

       !                    !!Use Dirichlet condition for pressure assuming steady temperature from initial condition
       !                    !pres(i_bnd) = (u(i_bnd,n_eng_init) - 0.5_pr*SUM(u(i_bnd,n_mom_init(1:dim))**2,DIM=1)/u(i_bnd,n_den_init))/cv_in(Nspec)/F_compress*R_in(Nspec)

       !                    !Correct wall density 
       !                    ulocal(i_bnd,n_den) = (pres(i_bnd)/entropy_inviscid)**(1.0/gamm(1))

       !                    !Correct wall momentum 
       !                    !Correct wall velocity algebraically by imposing no-penetration boundary condition while satisfying constant total enthalpy

       !                    !!$ulocal(i_bnd,n_mom(2)) = ulocal(i_bnd,n_mom(1))*tang_dir(2)/SIGN(MAX(floor,ABS(tang_dir(1))),tang_dir(1)) ! Dirichlet conditions

       !                    !tmp1 = (ulocal(i_bnd,n_mom(1))*tang_dir(1)+ulocal(i_bnd,n_mom(2))*tang_dir(2))/ulocal(i_bnd,n_den) !ut_mag = u_vec*t_vec, magnitude of the tangential velocity
       !                    !v(i_bnd,1) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
       !                    !v(i_bnd,2) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions
       !                    !IF(dim .EQ. 3) v(i_bnd,dim) = ulocal(i_bnd,n_mom(dim))/ulocal(i_bnd,n_den)
       !                    !tmp1 = SQRT(SUM(v(i_bnd,1:dim)**2,DIM=1)) ! ut_mag in 3D

       !                    tmp1 = SQRT(2.0_pr*(enthalpy_inviscid - gamm(1)*pres(i_bnd)/ulocal(i_bnd,n_den)/(gamm(1)-1.0_pr)*F_compress))
       !                    v(i_bnd,1) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
       !                    v(i_bnd,2) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions
       !                    IF (dim .EQ. 3) v(i_bnd,dim) = 0.0_pr
       !                    ulocal(i_bnd,n_mom(1:dim)) = v(i_bnd,1:dim)*ulocal(i_bnd,n_den)

       !                    !Correct total energy algebraically
       !                    ulocal(i_bnd,n_eng) = cv_in(Nspec) * F_compress * pres(i_bnd) / R_in(Nspec) + 0.5_pr*SUM(ulocal(i_bnd,n_mom(1:dim))**2,DIM=1)/ulocal(i_bnd,n_den) !Calculate total energy

       !               END DO
       !            END DO
       !         END DO
       !      END IF
       !   END DO
       !END DO

       IF (frozen_zone_restart .AND. freund_inoutflow_type == 2) THEN
          !Re-assign initial fields into some top region
          u(:,n_den)    = set_frozen_zone(nwlt, x_frozen_zone_restart, frozen_param)*u(:,n_den) + (1.0_pr-set_frozen_zone(nwlt, x_frozen_zone_restart, frozen_param))*u(:,n_den_init)
          DO i=1,dim
          u(:,n_mom(i)) = set_frozen_zone(nwlt, x_frozen_zone_restart, frozen_param)*u(:,n_mom(i)) + (1.0_pr-set_frozen_zone(nwlt, x_frozen_zone_restart, frozen_param))*u(:,n_mom_init(i))
          END DO
          u(:,n_eng)    = set_frozen_zone(nwlt, x_frozen_zone_restart, frozen_param)*u(:,n_eng) + (1.0_pr-set_frozen_zone(nwlt, x_frozen_zone_restart, frozen_param))*u(:,n_eng_init)
       END IF ! frozen_zone_restart

     END IF !inviscidTop

     !correct the velocity components as no-penetration velocity at bottom wall
     IF(.NOT. NS) THEN

       !project velocity to wall tengential direction
       CALL vel_teng_project(ulocal, nlocal, meth, -1)

       !project pressure using dp/dn = rho * n_i * (u_j*d_j)u_i 
       CALL pressure_project(ulocal, nlocal, meth, pres, dpres, convect_term, -1)

     END IF ! .NOT. NS

    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

    !no projection for compressible flow
  END SUBROUTINE user_project

  SUBROUTINE vel_teng_project (ulocal, nlocal, meth, flag)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal, flag
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: ulocal
    REAL (pr), DIMENSION (nlocal,dim) :: v !velocity

    INTEGER :: i, j
    INTEGER :: face_type 
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: wlt_type, k, j_df, imin, i_bnd, idim

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    REAL (pr) :: floor, tmp1, tmp2
        
    floor = 1.0e-12_pr

       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           normal_dir = 0.0_pr
                           tang_dir = 0.0_pr
                           tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                           tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                           normal_dir(1) =  flag * tang_dir(2)
                           normal_dir(2) = -flag * tang_dir(1)

                           tmp1 = (ulocal(i_bnd,n_mom(1))*tang_dir(1)+ulocal(i_bnd,n_mom(2))*tang_dir(2))/ulocal(i_bnd,n_den) !ut_mag = u_vec*t_vec, magnitude of the tangential velocity
                           v(i_bnd,1) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
                           v(i_bnd,2) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions
                           IF(dim .EQ. 3) v(i_bnd,dim) = 0.0_pr !ulocal(i_bnd,n_mom(dim))/ulocal(i_bnd,n_den)
                           ulocal(i_bnd,n_mom(1:dim)) = v(i_bnd,1:dim)*ulocal(i_bnd,n_den)

                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
  END SUBROUTINE vel_teng_project

  SUBROUTINE pressure_project (ulocal, nlocal, meth, pres, dpres, convect_term, flag)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal, flag
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pres
    REAL (pr), DIMENSION (nlocal, 1:dim), INTENT(IN) :: dpres, convect_term
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: ulocal
    REAL (pr), DIMENSION (nlocal,dim) :: v !velocity
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    INTEGER :: i, j
    INTEGER :: face_type 
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: wlt_type, k, j_df, imin, i_bnd, idim

    LOGICAL, SAVE :: header_flag_top = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: curvature_top
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    REAL (pr) :: floor, tmp1, tmp2
        
    floor = 1.0e-12_pr

       IF (header_flag_top) THEN
         IF(presGradType == 1) &
         CALL bnd_coords_input(R1, R2, n_coords_top, curvature_top, 'curvature_top')
         header_flag_top = .FALSE.
       END IF

       CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nlocal, meth, meth, 10)

       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           normal_dir = 0.0_pr
                           tang_dir = 0.0_pr
                           tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                           tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                           normal_dir(1) =  flag * tang_dir(2)
                           normal_dir(2) = -flag * tang_dir(1)

                           v(i_bnd,1:dim) = ulocal(i_bnd,n_mom(1:dim))/ulocal(i_bnd,n_den) !has been projected to tengential velocity using vel_teng_project

                         IF(flag == -1) THEN
                           !Correct wall pressure algebraically by imposing dp/dn = 0
                           pres(i_bnd) = pres(i_bnd) - (normal_dir(1)*dpres(i_bnd,1) + normal_dir(2)*dpres(i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2)) 
                         ELSE IF(flag == 1) THEN

                         IF(presGradType == 1) THEN
                           !Correct wall pressure algebraically by imposing dp/dn = rho * ut_mag**2 * kappa * gamm * Ma**2 while satisfying constant entropy P/rho**gamm
                           imin = MINLOC(ABS(u(i_bnd,n_map(1)) - curvature_top(1:n_coords_top,1)), DIM = 1)
                           tmp2 = interpolate_bnd_coords(imin, n_coords_top, curvature_top, u(i_bnd,n_map(1)))
                           coeff1 = SUM(v(i_bnd,1:dim)**2,DIM=1)*tmp2/F_compress/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                           tmp1   = pres(i_bnd) - (normal_dir(1)*dpres(i_bnd,1) + normal_dir(2)*dpres(i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                           CALL iteration(pres(i_bnd), tmp1, 1.0_pr, funcP, dfuncP) !solve for pres iteratively
                         ELSE IF(presGradType == 2) THEN
                           !Correct wall pressure algebraically by imposing dp/dn = rho * n_i * (u_j*d_j)u_i * gamm * Ma**2 while satisfying constant entropy P/rho**gamm
                           coeff1 = SUM(normal_dir(1:dim)*convect_term(i_bnd,1:dim),DIM=1)/F_compress/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                           tmp1   = pres(i_bnd) - (normal_dir(1)*dpres(i_bnd,1) + normal_dir(2)*dpres(i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                           CALL iteration(pres(i_bnd), tmp1, 1.0_pr, funcP, dfuncP) !solve for pres iteratively
                         END IF

                         END IF

                           !Correct wall density 
                           ulocal(i_bnd,n_den) = (pres(i_bnd)/entropy_inviscid)**(1.0/gamm(1))

                           !Correct wall momentum 
                           ulocal(i_bnd,n_mom(1:dim)) = v(i_bnd,1:dim)*ulocal(i_bnd,n_den)

                           !Correct total energy algebraically
                           ulocal(i_bnd,n_eng) = cv_in(Nspec) * F_compress * pres(i_bnd) / R_in(Nspec) + 0.5_pr*SUM(ulocal(i_bnd,n_mom(1:dim))**2,DIM=1)/ulocal(i_bnd,n_den) !Calculate total energy

                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
  END SUBROUTINE pressure_project

  SUBROUTINE normal_field(nlocal, n_vec)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(nlocal,1:dim) :: n_vec !wall normal vector field
    INTEGER :: idim

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 

    INTEGER :: face_type, face_type_, nloc, wlt_type, k, j, i, j_df, i_field, inloc, imin
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc
    REAL (pr) :: tmp1

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr),ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_top
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), ALLOCATABLE, DIMENSION(:) ::  dist_pw_top !point wise distance to a certain internal point for all top bnd_coords
    REAL (pr), DIMENSION(nlocal)      :: distance
    REAL (pr), DIMENSION (1, nlocal, dim) :: du  
    REAL (pr), DIMENSION (1, nlocal, dim) :: d2u 
    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords

    x_phys(:,:) = user_mapping(x, nlocal, t)
    IF (header_flag) THEN
      CALL bnd_coords_input(R1, R2, n_coords_top, bnd_coords_top, 'bnd_coords_top')
      header_flag = .FALSE.
    END IF

    ALLOCATE(dist_pw_top(n_coords_top))

    n_vec = 0.0_pr
    IF(DIM .GE. 2) THEN
      !nearest wall distance with respect to the top wall for 2D gemotery cases.
      DO j = 1, j_lev
         DO wlt_type = MIN(j-1,1),2**dim-1
            DO face_type_ = 0, 3**dim - 1
               DO j_df = j, j_lev
                  DO k = 1, indx_DB(j_df,wlt_type,face_type_,j)%length
                     i_field = indx_DB(j_df,wlt_type,face_type_,j)%p(k)%i
                     
                     DO i=1,n_coords_top
                        dist_pw_top(i) = SUM(( x_phys(i_field, 1:2) - bnd_coords_top(i,1:2) )**2, DIM=1)
                     END DO

                     imin = MINLOC(dist_pw_top(1:n_coords_top), DIM=1)
                     !n_vec(i_field,1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 1)

                     IF ( (imin == 1 .AND. dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin+1,1:2) - bnd_coords_top(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr) .OR. &
                          (imin == n_coords_top .AND. dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin-1,1:2) - bnd_coords_top(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr) .OR. &
                          (imin /= 1 .AND. imin /= n_coords_top .AND. dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin-1,1:2) - bnd_coords_top(imin+1,1:2) )**2, DIM=1 ) ) * 1.5_pr) &
                        ) THEN !near wall distance correction when the distance to the wall is smaller than 3 times local grid spacing of input bnd_coords
                         normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 1)
                         distance(i_field) =  ABS(SUM ( normal_dir(1:2)*( x_phys(i_field, 1:2) - bnd_coords_top(imin,1:2) ) ))
                     ELSE
                         distance(i_field) = SQRT( dist_pw_top(imin) ) 
                     END IF
                     
                  END DO
               END DO
            END DO
         END DO
      END DO

    ELSE
      CALL error( 'Tangential velocity calculation is only applicable to DIM = 2 or 3.' )
    END IF

    !wall distance gradients
    CALL c_diff_fast (distance(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 1, 10, 1, 1, 1)

    DO idim=1,dim
      n_vec(:,idim) = du(1,:,idim)/SQRT(SUM(du(1,:,1:dim)**2,DIM=2))
    END DO

  END SUBROUTINE normal_field

  SUBROUTINE tangential_vel(nlocal, ulocal, u_t)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(nlocal,1:dim), INTENT(IN) :: ulocal   !velocity
    REAL (pr), DIMENSION(nlocal)                   :: u_t !tangential velocity scalar field
    INTEGER :: idim

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 

    INTEGER :: face_type, face_type_, nloc, wlt_type, k, j, i, j_df, i_field, inloc, imin
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc
    REAL (pr) :: tmp1

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr),ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_top
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(2) :: normal_dir !unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords
    REAL (pr), ALLOCATABLE, DIMENSION(:) ::  dist_pw_top !point wise distance to a certain internal point for all top bnd_coords

    x_phys(:,:) = user_mapping(x, nlocal, t)
    IF (header_flag) THEN
      CALL bnd_coords_input(R1, R2, n_coords_top, bnd_coords_top, 'bnd_coords_top')
      header_flag = .FALSE.
    END IF

    ALLOCATE(dist_pw_top(n_coords_top))

    IF(DIM .GE. 2) THEN
      !tangential velocity field for 2D gemotery cases.
      DO j = 1, j_lev
         DO wlt_type = MIN(j-1,1),2**dim-1
            DO face_type_ = 0, 3**dim - 1
               DO j_df = j, j_lev
                  DO k = 1, indx_DB(j_df,wlt_type,face_type_,j)%length
                     i_field = indx_DB(j_df,wlt_type,face_type_,j)%p(k)%i
                     
                     DO i=1,n_coords_top
                        dist_pw_top(i) = SUM(( x_phys(i_field, 1:2) - bnd_coords_top(i,1:2) )**2, DIM=1)
                     END DO

                     imin = MINLOC(dist_pw_top(1:n_coords_top), DIM=1)
                     normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 1)
                     !local tangential direction with respect to the top wall
                     tang_dir(1) = - normal_dir(2)
                     tang_dir(2) =   normal_dir(1)
                     u_t(i_field) = ulocal(i_field, 1)*tang_dir(1) + ulocal(i_field, 2)*tang_dir(2)
                     
                  END DO
               END DO
            END DO
         END DO
      END DO

    ELSE
      CALL error( 'Tangential velocity calculation is only applicable to DIM = 2 or 3.' )
    END IF
  END SUBROUTINE tangential_vel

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

    !REAL (pr), DIMENSION (1:nwlt, dim)           :: v
    !REAL (pr), DIMENSION (1:nwlt,dim*(dim+1)/2)  :: s_ij
    !REAL (pr), DIMENSION (1:nwlt)                :: mu_loc, p, rad
    !REAL (pr), DIMENSION(1:nwlt,1:dim) :: stress
    !REAL (pr), DIMENSION(1:dim) :: force 
    
    INTEGER :: ie, i, j, ii, jj, idim, step, ixyz(1:dim), ixyz_line(1:dim), i_line, nx_plane, ny_plane
    INTEGER :: j_line_loc, proc, inwlt(1)
    INTEGER :: j_plane_loc, ixyz_plane(1:dim)
    INTEGER :: k, dir_1, dir_2 

    REAL (pr), DIMENSION(1:nwlt,1:dim) :: x_phys

    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: profiles_x,profiles_y
    CHARACTER (LEN=4) :: it_string
    CHARACTER (LEN=2) :: i_line_string

    REAL (pr), DIMENSION (1:nwlt)                :: mu_loc, p
    REAL (pr), DIMENSION(1:nwlt,1:dim+5)               :: v_add
    REAL (pr), DIMENSION (1:nwlt,dim*(dim+1)/2)  :: s_ij, tau_ij

    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: result_tmp                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: x_phys_out                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars

    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: plane_avg      ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: plane_ins      ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: x_phys_plane      ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars
    INTEGER :: ix
    REAL (pr) :: u_tau, y_plus

    LOGICAL :: test_forcewrite
    LOGICAL, SAVE :: delete_forcewrite = .FALSE.

  IF( additional_lines_active .OR. additional_planes_active ) THEN
    !
    !check control file <run name>.forcewrite in working directory,
    !
    INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

    CALL parallel_global_sum(LOGICALOR=test_forcewrite)

    IF(delete_forcewrite) THEN 
      IF(par_rank .EQ. 0) THEN
        OPEN(UNIT=270, FILE = TRIM(file_gen)//'forcewrite', STATUS='old')
        CLOSE(UNIT=270, STATUS='delete')
      END IF
      test_forcewrite = .FALSE. !all proc then know that forcewrite has been deleted
      delete_forcewrite = .FALSE.
    END IF

    x_phys(:,:) = user_mapping(x, nwlt, t )
  END IF

    IF( additional_lines_active ) THEN

    v_add = 0.0_pr
    DO idim = 1,dim
      v_add(:,idim) = u(:,n_mom(idim))/u(:,n_den)
    END DO
    ! Calculate the normal pressure at each point
    p(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) 
    ! pressure coefficient
    v_add(:,dim+1) = (p(:) - 1.0_pr) * F_compress * 2.0_pr
    ! modeled Reynolds stresses
    CALL Sij( v_add, nwlt, s_ij, mu_loc, .TRUE.)
    DO i = 1,dim*(dim+1)/2
      tau_ij(:,i) = 2.0_pr * u(:,n_var_MTB) * s_ij(:,i)
    END DO
    v_add(:,dim+2) = tau_ij(:,dim+1)/u(:,n_den) !modeled u'v'
    
    IF ( saveReyAvgInt ) THEN
      DO idim = 1,dim
        v_add(:,idim) = u(:,n_mom_avg(idim))/u(:,n_den_avg)
      END DO
      ! pressure
      v_add(:,dim+1) = (u(:,n_eng_avg)-0.5_pr*SUM(u(:,n_mom_avg(1):n_mom_avg(dim))*u(:,n_mom_avg(1):n_mom_avg(dim)),DIM=2)/u(:,n_den_avg)) &
                      /(cp_in(Nspec)/R_in(Nspec)-1.0_pr) / F_compress
      p(:) = v_add(:,dim+1)
      ! pressure coefficient
      v_add(:,dim+1) = (p(:) - 1.0_pr) * F_compress * 2.0_pr
      ! modeled Reynolds stresses
      CALL Sij( v_add(:,1:dim), nwlt, s_ij, mu_loc, .TRUE.)
      IF (saveReyAvgRANS) THEN
      DO i = 1,dim*(dim+1)/2
        tau_ij(:,i) = 2.0_pr * u(:,n_var_MTB_avg) * s_ij(:,i)
      END DO
      END IF
      v_add(:,dim+2) = tau_ij(:,dim+1)/u(:,n_den_avg) !modeled u'v'
    END IF
    CALL print_extrema(v_add(1:nwlt,dim+1),nwlt,'Cp')

    ! 2D case with no need of span-wise average
    IF( dim .EQ. 2 ) THEN

      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      nx_plane = nxyz(1)/step+1-prd(1)
      ny_plane = nxyz(2)/step+1-prd(2)
      IF (ALLOCATED(profiles_x)) DEALLOCATE(profiles_x)
      ALLOCATE(profiles_x(nx_plane,n_var+2))
      IF (ALLOCATED(profiles_y)) DEALLOCATE(profiles_y)
      ALLOCATE(profiles_y(ny_plane,n_var+2))

      IF (ALLOCATED(x_phys_out)) DEALLOCATE(x_phys_out)
      ALLOCATE(x_phys_out(nx_plane, ny_plane,dim))
      IF (ALLOCATED(result_tmp)) DEALLOCATE(result_tmp)
      !ALLOCATE(result_tmp(nx_plane, ny_plane,n_integrated))
      ALLOCATE(result_tmp(nx_plane, ny_plane,n_var))

      x_phys_out = 0.0_pr
      result_tmp = 0.0_pr

      jj = 0
      DO j=0,nxyz(2)-prd(2),STEP
        jj = jj + 1
        ii = 0
        DO i=0,nxyz(1)-prd(1),STEP
          ii = ii + 1
          ixyz(1) = i
          ixyz(2) = j

          CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

            DO idim = 1, dim
                x_phys_out(ii,jj,idim) = x_phys(inwlt(1),idim)
            END DO

            DO ie = 1, n_var
              result_tmp(ii,jj,ie) = u(inwlt(1),ie)
            END DO
            !overwrite 1:n_integrated by mean variables
            result_tmp(ii,jj,1) = u(inwlt(1),n_den_avg)
            result_tmp(ii,jj,1+1:1+dim) = u(inwlt(1),n_mom_avg(1:dim))
            result_tmp(ii,jj,dim+2) = u(inwlt(1),n_eng_avg)
            IF (sgsmodel == compressible_SA) result_tmp(ii,jj,dim+3) = u(inwlt(1),n_var_MT_avg)

          END IF
          CALL parallel_vector_sum( REAL=x_phys_out(ii,jj,1:dim), LENGTH=dim)
          CALL parallel_vector_sum( REAL=result_tmp(ii,jj,1:n_var), LENGTH=n_var)
        END DO
      END DO

      !
      !check control file <run name>.forcewrite in working directory,
      !
      INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

      IF (t  >= twrite .OR. test_forcewrite ) THEN

         IF (par_rank .EQ. 0) THEN 

            OPEN(536, FILE='xy_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')
            OPEN(537, FILE='solutions_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')

            WRITE(536) nx_plane, ny_plane
            WRITE(537) nx_plane, ny_plane

            DO idim = 1,dim
              WRITE(536)((x_phys_out(i,j,idim),i=1,nx_plane),j=1,ny_plane)
            END DO
            DO ie = 1,n_integrated
              WRITE(537)((result_tmp(i,j,ie),i=1,nx_plane),j=1,ny_plane)
            END DO

            CLOSE(536, STATUS='KEEP')
            CLOSE(537, STATUS='KEEP')

         END IF ! par_rank .EQ. 0

        DO i_line = 1, n_additional_lines

          !---------- go through all points on the line for  j <= j_line ------------------
          DO idim = 1, dim
            ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i_line)), DIM = 1  ) - 1 )*step
          END DO

          jj = 0
          ixyz(1:dim) = ixyz_line(1:dim)
          IF (i_line .LT. n_additional_lines) THEN
            profiles_y = 0.0_pr
            DO j=0,nxyz(2)-prd(2),STEP
              jj = jj + 1
              ixyz(2) = j

              CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
              IF (proc.EQ.par_rank) THEN
                CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

                DO ie = 1, n_var
                  profiles_y(jj,ie) = u(inwlt(1),ie)
                END DO
                profiles_y(jj,n_var+1) = v_add(inwlt(1),dim+1)
                profiles_y(jj,n_var+2) = v_add(inwlt(1),dim+2)

              END IF
              CALL parallel_vector_sum( REAL=profiles_y(jj,1:n_var+2), LENGTH=n_var+2)
            END DO
          ELSE 
            profiles_x = 0.0_pr
            DO j=0,nxyz(1)-prd(1),STEP*4
              jj = jj + 1
              ixyz(1) = j

              CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
              IF (proc.EQ.par_rank) THEN
                CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

                DO ie = 1, n_var
                  profiles_x(jj,ie) = u(inwlt(1),ie)
                END DO
                profiles_x(jj,n_var+1) = v_add(inwlt(1),dim+1)
                profiles_x(jj,n_var+2) = v_add(inwlt(1),dim+2)

              END IF
              CALL parallel_vector_sum( REAL=profiles_x(jj,1:n_var+2), LENGTH=n_var+2)
            END DO
          END IF !i_line .LT. n_additional_lines

          !
          ! save profiles for i_line
          !
          IF (par_rank .EQ. 0) THEN
            WRITE(it_string,'(I4.4)') iwrite
            WRITE(i_line_string,'(I2.2)') i_line

            OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_profiles_'//i_line_string//'.'//it_string//'.stat', STATUS = 'UNKNOWN', form="FORMATTED")
            DO i = 1,n_var
               WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='NO') u_variable_names(i) 
            END DO
            WRITE( UNIT=431, ADVANCE='YES', FMT='(1A)') " Cp      u'v' "

            IF (i_line .LT. n_additional_lines) THEN
              DO i = 1,ny_plane
                DO j = 1,n_var+1
                   WRITE( UNIT=431, ADVANCE='NO', FMT='(2X, E20.12)') profiles_y(i,j) 
                END DO
                WRITE( UNIT=431, ADVANCE='YES', FMT='(2X, E20.12)') profiles_y(i,n_var+2)
              END DO
            ELSE
              DO i = 1,nx_plane
                DO j = 1,n_var+1
                   WRITE( UNIT=431, ADVANCE='NO', FMT='(2X, E20.12)') profiles_x(i,j) 
                END DO
                WRITE( UNIT=431, ADVANCE='YES', FMT='(2X, E20.12)') profiles_x(i,n_var+2)
              END DO
            END IF !i_line .LT. n_additional_lines

            CLOSE(UNIT=431, STATUS= 'KEEP')
          END IF !par_rank .EQ. 0

        END DO !i_line

      END IF ! t >= twrite

    END IF !dim .EQ. 2 

    END IF !additional_lines_active



    IF( additional_planes_active ) THEN

    IF( dim .EQ. 3 ) THEN

    IF(.NOT. stats_post_process .AND. n_additional_planes .EQ. 2 ) THEN

      !IF (t  >= twrite .OR. test_forcewrite ) THEN
      IF (test_forcewrite .OR. write_2D_post_process) THEN
        WRITE(it_string,'(I4.4)') iwrite

        j_plane_loc = MIN(j_additional_planes_user,j_lev)
        step = MAX(1,2**(j_lev-j_plane_loc))

        ! Determine in-plane directions
        idim = 1
        dir_1 = 0
        dir_2 = 0
        DO WHILE ( idim .LE. dim .AND. dir_1 .EQ. 0 ) 
          IF( idim .NE. dir_planes(2) ) dir_1 = idim
          idim = idim + 1
        END DO
        DO WHILE ( idim .LE. dim .AND. dir_2 .EQ. 0 )
          IF( idim .NE. dir_planes(2) ) dir_2 = idim
          idim = idim + 1
        END DO

        IF (par_rank .EQ. 0) WRITE(*,'(A, 2(1X, I4))'), 'PLANES integration test, after get directions to integrate:', dir_1, dir_2

        nx_plane = nxyz(dir_1)/step+1-prd(dir_1)
        ny_plane = nxyz(dir_2)/step+1-prd(dir_2)
        IF (ALLOCATED(x_phys_out)) DEALLOCATE(x_phys_out)
        ALLOCATE(x_phys_out(nx_plane, ny_plane,2))

        IF (ALLOCATED(result_tmp)) DEALLOCATE(result_tmp)
        ALLOCATE(result_tmp(nx_plane, ny_plane,n_var))

        result_tmp = 0.0_pr
        x_phys_out = 0.0_pr

        !---------- go through all points on the plane for  j <= j_plane ------------------
        DO idim = 1, dim
          ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):(step/2),idim) - xyz_planes(idim,2)), DIM = 1  ) - 1 )*step/2
        END DO

        IF (par_rank .EQ. 0) WRITE(*, '(3(A, 1X, I4))'), 'number of grid points on the aditional plane #', 2, ' nx ', nx_plane, ' ny ', ny_plane
        IF (par_rank .EQ. 0) WRITE(*, '(A, 1X, I4)'), 'ixyz_plane(dir_planes(2)) at j_lev', ixyz_plane(dir_planes(2))

        jj = 0
        ixyz(dir_planes(2)) = ixyz_plane(dir_planes(2))
        DO j=0,nxyz(dir_2)-prd(dir_2),STEP
          jj = jj + 1
          ii = 0
          DO i=0,nxyz(dir_1)-prd(dir_1),STEP
            ii = ii + 1
            ixyz(dir_1) = i
            ixyz(dir_2) = j

            CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
            IF (proc.EQ.par_rank) THEN
              CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

              x_phys_out(ii,jj,1) = x_phys(inwlt(1),dir_1)
              x_phys_out(ii,jj,2) = x_phys(inwlt(1),dir_2)
              DO ie = 1, n_var
                result_tmp(ii,jj,ie) = u(inwlt(1),ie)
              END DO

            END IF
            CALL parallel_vector_sum( REAL=result_tmp(ii,jj,1:n_var), LENGTH=n_var)
            CALL parallel_vector_sum( REAL=x_phys_out(ii,jj,1:2), LENGTH=2)
          END DO
        END DO

        IF (par_rank .EQ. 0) THEN

          ! Output files in tecplot block format
          OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_wallPlaneINS.'//it_string//'.dat', STATUS = 'UNKNOWN')
          WRITE(UNIT=431, FMT='(A)') 'TITLE = " ZONE '//it_string//' " '
          WRITE(UNIT=431, FMT='(A)', ADVANCE='NO') 'VARIABLES = "X" "Theta"'
          DO i=1,n_var-1
            WRITE(UNIT=431, FMT='(3A)', ADVANCE='NO') ' "', TRIM(u_variable_names(i)), '"'
          END DO
          WRITE(UNIT=431, FMT='(3A)', ADVANCE='YES') ' "', TRIM(u_variable_names(n_var)), '"'
          WRITE(UNIT=431, FMT='(A)') 'ZONE '
          WRITE(UNIT=431, FMT='(1X, A, I8)', ADVANCE='NO') 'I = ', nx_plane
          WRITE(UNIT=431, FMT='(1X, A, I8)', ADVANCE='YES') 'J = ', ny_plane
          WRITE(UNIT=431, FMT='(A)') 'ZONETYPE = Ordered, DATAPACKING = BLOCK'
          WRITE(UNIT=431, FMT=*) ((( x_phys_out(i,j,k), i=1,nx_plane), j=1,ny_plane), k=1,2)
          WRITE(UNIT=431, FMT=*) ((( result_tmp(i,j,k), i=1,nx_plane), j=1,ny_plane), k=1,n_var)
          CLOSE(UNIT=431, STATUS= 'KEEP')

          ! Output files with span-wise averaged wall data
          OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_wallPlaneSpanAvg.'//it_string//'.dat', STATUS = 'UNKNOWN')
          WRITE(UNIT=431, FMT='(A)') '# X, density, pressure, temperature, pressure_avg, Cf_avg, pressure_flt'
          DO i = 1, nx_plane
            WRITE(431, '(6(1x, es15.7))') x_phys_out(i,1,1), &
                       SUM(result_tmp(i,:,n_den), DIM = 1)/ny_plane, SUM(result_tmp(i,:,n_prs), DIM = 1)/ny_plane, SUM(result_tmp(i,:,n_temp), DIM = 1)/ny_plane, &
                       SUM(result_tmp(i,:,n_prs_avg), DIM = 1)/ny_plane, SUM(result_tmp(i,:,n_var_cf_avg), DIM = 1)/ny_plane, &
                       SUM(result_tmp(i,:,n_prs_flt_rms), DIM = 1)/ny_plane
          END DO
          CLOSE(UNIT=431, STATUS= 'KEEP')

        END IF !par_rank .EQ. 0

        IF(test_forcewrite) delete_forcewrite = .TRUE.

      END IF ! test_forcewrite

    END IF !stats_post_process

    IF(stats_post_process) THEN
      IF(ALLOCATED(plane_avg)) DEALLOCATE(plane_avg)
      IF(ALLOCATED(plane_ins)) DEALLOCATE(plane_ins)
      IF(ALLOCATED(x_phys_plane)) DEALLOCATE(x_phys_plane)
      CALL spanwiseavg_additional_plane( plane_avg, plane_ins, u(:, 1:n_var), nwlt, n_var, x_phys_plane, nx_plane, ny_plane )

      IF (t  >= twrite .OR. test_forcewrite ) THEN
        WRITE(it_string,'(I4.4)') iwrite

      IF (par_rank .EQ. 0) THEN

        ! Output files in tecplot block format
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)', ADVANCE='NO') 'VARIABLES = "X" "Y"'
        DO i=1,n_var-1
          WRITE(UNIT=431, FMT='(3A)', ADVANCE='NO') ' "', TRIM(u_variable_names(i)), '"'
        END DO
        WRITE(UNIT=431, FMT='(3A)', ADVANCE='YES') ' "', TRIM(u_variable_names(n_var)), '"'
        WRITE(UNIT=431, FMT='(A)') 'ZONE '
        WRITE(UNIT=431, FMT='(1X, A, I8)', ADVANCE='NO') 'I = ', nx_plane
        WRITE(UNIT=431, FMT='(1X, A, I8)', ADVANCE='YES') 'J = ', ny_plane
        WRITE(UNIT=431, FMT='(A)') 'ZONETYPE = Ordered, DATAPACKING = BLOCK'
        WRITE(UNIT=431, FMT=*) ((( x_phys_plane(i,j,k), i=1,nx_plane), j=1,ny_plane), k=1,2)
        WRITE(UNIT=431, FMT=*) ((( plane_avg(i,j,k), i=1,nx_plane), j=1,ny_plane), k=1,n_var)
        CLOSE(UNIT=431, STATUS= 'KEEP')

        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeINS.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)', ADVANCE='NO') 'VARIABLES = "X" "Y"'
        DO i=1,n_var-1
          WRITE(UNIT=431, FMT='(3A)', ADVANCE='NO') ' "', TRIM(u_variable_names(i)), '"'
        END DO
        WRITE(UNIT=431, FMT='(3A)', ADVANCE='YES') ' "', TRIM(u_variable_names(n_var)), '"'
        WRITE(UNIT=431, FMT='(A)') 'ZONE '
        WRITE(UNIT=431, FMT='(1X, A, I8)', ADVANCE='NO') 'I = ', nx_plane
        WRITE(UNIT=431, FMT='(1X, A, I8)', ADVANCE='YES') 'J = ', ny_plane
        WRITE(UNIT=431, FMT='(A)') 'ZONETYPE = Ordered, DATAPACKING = BLOCK'
        WRITE(UNIT=431, FMT=*) ((( x_phys_plane(i,j,k), i=1,nx_plane), j=1,ny_plane), k=1,2)
        WRITE(UNIT=431, FMT=*) ((( plane_ins(i,j,k), i=1,nx_plane), j=1,ny_plane), k=1,n_var)
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at y = 0.0
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_Y0p0.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X, pressure_avg, Cf_avg, pressure_flt'
        DO i = 1, nx_plane
          WRITE(UNIT=431, FMT='(1X, 5(E20.10))') (x_phys_plane(i, 1, k), k=1,2), plane_avg(i, 1, n_prs_avg), plane_avg(i, 1, n_var_cf_avg), plane_avg(i, 1, n_prs_flt_rms)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = -0.50
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_Xm0p50.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-(-0.50)),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = -0.81
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_Xm0p81.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-(-0.81)),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 0.65
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X0p65.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-0.65),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 0.80
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X0p80.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-0.80),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 0.90
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X0p90.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-0.90),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 1.00
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X1p00.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-1.00),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 1.10
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X1p10.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-1.10),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 1.20
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X1p20.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-1.20),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        ! Profile at x = 1.30
        OPEN(UNIT=431, FORM='formatted', FILE = TRIM(res_path)//TRIM(file_gen)//'_planeAVG_X1p30.'//it_string//'.dat', STATUS = 'UNKNOWN')
        WRITE(UNIT=431, FMT='(A)') '# X Y Y_+ U V u^2 uv v^2 w^2 rho'
        ix = MINLOC(ABS(x_phys_plane(:,1,1)-1.30),DIM=1)
        u_tau = plane_avg(ix,1,n_var_cf_avg)*0.5_pr*l_Re_tau/plane_avg(ix,1,n_var_yPlus_avg)*Re/plane_avg(ix,1,n_var_mu_w_avg)
        WRITE(UNIT=431, FMT='(A, 3(E20.10))') '# C_f, u_tau and Re_tau(delta99=0.1) ', plane_avg(ix,1,n_var_cf_avg), u_tau, &
        plane_avg(ix,1,n_var_yPlus_avg)
        DO j = 1, ny_plane
          y_plus = plane_avg(ix,1,n_var_yPlus_avg)/l_Re_tau*(x_phys_plane(ix,j,2)-x_phys_plane(ix,1,2))
          WRITE(UNIT=431, FMT='(1X, 10(E20.10))') (x_phys_plane(ix, j, k), k=1,2), y_plus, plane_avg(ix, j, n_mom_avg(1:2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(1))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(2))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(3))/plane_avg(ix, j, n_den_avg), &
                                              plane_avg(ix, j, n_stress_avg(6))/plane_avg(ix, j, n_den_avg), plane_avg(ix, j, n_den_avg)
        END DO
        CLOSE(UNIT=431, STATUS= 'KEEP')

        !! Output binary files for 2D span-wise averaged results and then may be used for a 2D run as the IC and calculation of Re_theta, etc.
        !OPEN(536, FILE='xy_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')
        !OPEN(537, FILE='solutions_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')

        !WRITE(536) nx_plane, ny_plane
        !WRITE(537) nx_plane, ny_plane

        !DO idim = 1,2
        !  WRITE(536)((x_phys_plane(i,j,idim),i=1,nx_plane),j=1,ny_plane)
        !END DO
        !WRITE(537)((plane_avg(i,j,n_den_avg),i=1,nx_plane),j=1,ny_plane)
        !DO idim = 1,2
        !  WRITE(537)((plane_avg(i,j,n_mom_avg(idim)),i=1,nx_plane),j=1,ny_plane)
        !END DO
        !WRITE(537)((plane_avg(i,j,n_eng_avg),i=1,nx_plane),j=1,ny_plane)
        !WRITE(537)((plane_avg(i,j,n_var_MT_avg),i=1,nx_plane),j=1,ny_plane)

        !CLOSE(536, STATUS='KEEP')
        !CLOSE(537, STATUS='KEEP')

      END IF ! par_rank .EQ. 0

      END IF ! t >= twrite

    END IF !stats_post_process

    END IF !dim .EQ. 3

    END IF !additional_planes_active

  IF( additional_lines_active .OR. additional_planes_active ) THEN
    CALL parallel_global_sum(LOGICALOR=delete_forcewrite)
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
    USE additional_sample_nodes ! sample_nodes_read_input
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: YR, gammR  ! temporary calculation quantities 
    REAL (pr) :: dh_additional_planes

    CALL sample_nodes_read_input
    CALL compressible_read_input()
    CALL compressible_mean_read_input()
    CALL sgs_compress_read_input()
    CALL freund_read_input()  
    CALL STG_read_input()

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    call input_logical ('use_os_ic',use_os_ic,'stop', 'use_os_ic: use Orr-Sommerfeld solution from file for initial condition') 

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')

    call input_integer ('filter_it_limit',filter_it_limit,'stop','  filter_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.')

    filter_field = .FALSE.
    call input_logical ('filter_field',filter_field,'default', 'filter_field: pre_process stabilization of field by applying lowpass filter once')
    filter_box = .FALSE.
    call input_logical ('filter_box',filter_box,'default', 'filter_box: pre_process stabilization inside of a box by applying lowpass filter once')
    filter_interval = 10
    IF(filter_field .OR. filter_box) THEN
    call input_integer_vector ('filter_interval',filter_interval(1:2),2,'default','  filter_interval: number of iteration intervals to apply lowpass filter once for stablization. 1st index for the field filter and 2nd index for the box filter')
    filter_type = 1
    call input_integer ('filter_type',filter_type,'default','  filter_type: type of the filter for the box filter: 1 - top-hat on integrated vars, 2 - wavelet (j_lev-2) on integrated vars, 3 - top-hat on specified vars, 4 - wavelet (j_lev-2) on specified vars')
    END IF
 
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')



    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )
    !call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
    !call input_real ('height',height,'stop',' height: the height of the top wall')
    call input_real ('Pout',Pout,'stop',' Pout: back pressure at outflow')
     
    ! mesh stretching

    clusterInX = .FALSE.
    call input_logical ('clusterInX',clusterInX,'default', 'clusterInX: T to use cluster mesh along X direction' )

    !call input_logical ('mesh_clustering',mesh_clustering,'stop', 'mesh_clustering: Turn clustering optimizations on or off (F - use const aspect ration cylindrical formulation)') 
    call input_real ('mesh_cluster_param_0', mesh_cluster_param_0, 'stop',' mesh_cluster_param_0: Mesh clustering parameter for curvilinear stretching in boundary layers')
    IF (clusterInX) THEN
    call input_real ('mesh_cluster_param_1', mesh_cluster_param_1, 'stop',' mesh_cluster_param_1: Mesh clustering parameter for curvilinear stretching in x-direction downstream of trailing edge')
    call input_real ('mesh_cluster_param_2', mesh_cluster_param_2, 'stop',' mesh_cluster_param_2: Mesh clustering parameter for curvilinear stretching in x-direction between leading and trailing edges')
    call input_real ('mesh_cluster_param_3', mesh_cluster_param_3, 'stop',' mesh_cluster_param_3: Mesh clustering parameter for curvilinear stretching in x-direction upstream of leading edge')
    LE_point = 0.0
    call input_real ('LE_point', LE_point, 'default','LE_point: leading edge point in x coordinate')
    SP_point = 0.7
    call input_real ('SP_point', SP_point, 'default','SP_point: separation point in x coordinate')
    I_clusterInX = (/19,32,3,8/)
    call input_integer_vector('I_clusterInX',I_clusterInX(1:4),4,'default','I_clusterInX: grid indecies of LE_point and SP_point are I3/I4*(# non-adaptive points in X) and I1/I2*(# non-adaptive points in X)')
    END IF

    init_user = .FALSE.
    call input_logical ('init_user',init_user,'default', 'init_user: T to initialize user defined variables fields' )

    user_debug = .FALSE.
    call input_logical ('user_debug',user_debug,'default', 'user_debug: T to print debug info in the user_case' )

    stats_post_process = .FALSE.
    call input_logical ('stats_post_process',stats_post_process,'default', 'stats_post_process: T to activate user_stats functionalities' )

    !slipBC= .FALSE.
    !call input_logical ('slipBC',slipBC,'default', 'slipBC: T to use slip BC by correcting velocity components, F to use Neumann BC for all variables. (Particularly for the top wall.) All operations in algebraic BC subroutines.' )

    adiabatic = .FALSE.
    call input_logical ('adiabatic',adiabatic,'default', 'adiabatic: T to use adiabatic BC (imposes algebraic BC on the bottom wall). If F for both this flag and adiabaticBtm, imposes isothermal BC using algebraic BC.' )

    viscousTop = .FALSE.
    call input_logical ('viscousTop',viscousTop,'default', 'viscousTop: T to use no-slip isothermal BC for the top wall. All operations in algebraic BC subroutines.' )

    tvInflow = .FALSE.
    call input_logical ('tvInflow',tvInflow,'default', 'tvInflow: T to use time varying inflow profiles' )

    IF (tvInflow) THEN
    tvInflow_ts = 6.29_pr
    call input_real ('tvInflow_ts',tvInflow_ts,'default', 'tvInflow_ts: time varying inflow profiles time scale' )
    END IF

    BL_regime = 0
    call input_integer ('BL_regime',BL_regime,'default','BL_regime: 0 - laminar, 1 - turbulent. Used for calculating adiabatic temperature')

    save_distw = .FALSE.
    call input_logical ('save_distw',save_distw,'default', 'save_distw: save nearest wall distance' )

    freund_inoutflow_type = 0
    call input_integer ('freund_inoutflow_type',freund_inoutflow_type,'default','freund_inoutflow_type: 0 - use x-dir invarious profiles, 1 - use runtime mean variables, 2 - use initial conditions (usually steady RANS sltns')

    LODI_mean_type = 0
    call input_integer ('LODI_mean_type',LODI_mean_type,'default','LODI_mean_type: 0 - use u(avg), 1 - use u(init)')

    BL_thickness = 0.07_pr
    call input_real ('BL_thickness',BL_thickness,'default', 'BL_thickness: inlet boundary layer thickness for inflow boundary conditions ' )

    write_2D_post_process = .FALSE.
    call input_logical ('write_2D_post_process',write_2D_post_process,'default', 'write_2D_post_process: T to activate user_stats functionalities' )

    j_additional_planes_user = j_additional_planes
    call input_integer ('j_additional_planes_user',j_additional_planes_user,'default','j_additional_planes_user: level at which points on the planes are added in user_case')

    frozen_zone_restart = .FALSE.
    call input_logical ('frozen_zone_restart', frozen_zone_restart,'default',' frozen_zone_restart: restart frozen zone with blended instant fields and frozen fields at user defined transition location')
    frozen_param  = 100.0_pr
    call input_real ('frozen_param', frozen_param, 'default', 'frozen_param: define the parameter for function set_frozen_zone' )
    x_frozen_zone_restart = 0.0_pr
    call input_real ('x_frozen_zone_restart',x_frozen_zone_restart,'stop', ' x_frozen_zone_restart: transition location for restarting frozen zone' )

    refineTopGrid = .FALSE.
    call input_logical ('refineTopGrid',refineTopGrid,'default', 'refineTopGrid: T to apply mesh clustering refinement for the top wall. ' )

    presGradType = 1
    call input_integer ('presGradType',presGradType,'default', 'presGradType: 1 - based on curvature, 2 - based on vel. grad. . ' )

    init_user_restart = .FALSE.
    call input_logical ('init_user_restart',init_user_restart,'default', 'init_user_restart: T to restart user defined initial variables fields' )
 
    IF (par_rank.EQ.0) THEN
       PRINT *, 'Using Re=', Re     
    END IF

    CALL set_F_compress( 1.0_pr/Ma**2 / gamm(1) )
    ! Set properties
    DO i = 1, Nspec
       IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       ! All molecular weights set equal
       !CALL set_thermo_props( 1.0_pr, 1.0_pr/MW_in(i) * gamm_loc(i)/(gamm_loc(i)-1.0_pr), gamm_loc(i), i )  ! To consistantly initialize derived thermo properties 
       CALL set_thermo_props( 1.0_pr/MW_in(i) * gamm(i)/(gamm(i)-1.0_pr), 1.0_pr/MW_in(i), i )  ! To consistantly initialize derived thermo properties 
    END DO

    !ALIREZA: the body force is defined here
    !gr_in(:) = 0.0_pr  !g's by species, then dimension
    !IF (GRAV) gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
    grav_coeff_hist = grav_coeff
    Re_bulk_hist = Re*0.72_pr
    !Re_tau_hist = Re_tau_target 
    IF (par_rank .EQ. 0) PRINT *, 'Re_bulk_target = ', Re_bulk_hist(1)

    Re_inav_hist = Re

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

    CALL wmles_read_input()

    saveCfyPlus = .TRUE.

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

     IF (transform_dir(1) .EQ. 1) THEN
     xyzlimits(1,1) = -2.0_pr*pi
     xyzlimits(2,1) = 2.0_pr*pi
     END IF

    IF (dim .EQ. 3 .AND. additional_planes_active ) THEN

    IF(stats_post_process) THEN
      n_additional_planes = 32
      IF(par_rank .EQ. 0) PRINT *, 'MIN/MAX xyzlimits DIM ', dim, xyzlimits(1,dim), xyzlimits(2,dim)
      dh_additional_planes = (xyzlimits(2,dim) - xyzlimits(1,dim))/n_additional_planes
      IF (ALLOCATED(xyz_planes)) DEALLOCATE(xyz_planes)
      IF (ALLOCATED(dir_planes)) DEALLOCATE(dir_planes)
      ALLOCATE(xyz_planes(1:dim,1:n_additional_planes),dir_planes(1:n_additional_planes))
      DO i=1,n_additional_planes
        xyz_planes(dim, i) = (i-1)*dh_additional_planes + xyzlimits(1,dim)
        dir_planes(i) = 3
      END DO
      xyz_planes(1,:) = 0.0_pr
      xyz_planes(2,:) = 0.0_pr
    END IF !stats_post_process

    END IF

    !variable thresholding
    CALL user_read_input__VT

    !local filters inside a box
    call filters_localbox_read_input()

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
    USE curvilinear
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
    REAL (pr) :: a_total, rho_wav, rho_m, volume_total, vel_bulk
    REAL (pr), DIMENSION(2) :: tau_wall
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v

    REAL (pr) ::  mom_inav, rho_inav
    REAL (pr), DIMENSION(dim)   :: mom_inav_vec
    REAL (pr), DIMENSION(1) :: rho_inav_vec

    REAL (pr) :: y_plus_mx, delta_min, tmp1, tmp2, tmp1_old, tmp2_old
    REAL (pr) :: p_min, p_max, T_min, T_max
    !REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.

    LOGICAL :: dummy(1:n_var)

    LOGICAL :: test_forcewrite

    INTEGER :: ne_extract
    INTEGER, ALLOCATABLE, DIMENSION(:) :: n_var_extract
    CHARACTER (LEN=15), ALLOCATABLE, DIMENSION(:) :: var_string
    !REAL (pr), DIMENSION(nwlt, 1:dim) :: x_phys

    REAL (pr), DIMENSION (nwlt,dim) :: normal_vec
    REAL (pr), DIMENSION (dim, nwlt, dim) :: dun
    REAL (pr), DIMENSION (dim, nwlt, dim) :: dun_dummy

    INTEGER :: i_field, idim
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    INTEGER :: tmp1_iloc
    REAL (pr) :: Retau_min, Retau_max, Retau_min_old, Retau_max_old, Retau_min_coord(1:dim), Retau_max_coord(1:dim)
    REAL (pr) :: p_min_in, p_max_in

    !x_phys(:,:) = user_mapping(x, nwlt, t )

    !REAL (pr) :: floor

    !REAL (pr), DIMENSION (1, nwlt, dim) :: du_comp
    !REAL (pr), DIMENSION (1, nwlt, dim) :: d2udummy

    !floor = 1.0e-12_pr
    !u(:, n_jacaux) = curvilinear_jacobian(1,1,:) - curvilinear_jacobian(1,2,:)*curvilinear_jacobian(2,1,:)/SIGN(MAX(floor,ABS(curvilinear_jacobian(2,2,:))), curvilinear_jacobian(2,2,:))

    !CALL c_diff_fast (u(:, n_jacaux), du_comp, d2udummy, j_lev, nwlt, HIGH_ORDER, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE.)
    !u(:, n_djacaux) =  du_comp(1,:,2)

    IF (saveUtil) THEN
      CALL user_exact_soln ( s_ij(:,1), nwlt,  t_local, dummy) 
      u(:,n_util) = s_ij(:,1) 
    END IF
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of compressible_add'
    CALL aux_db_timer()
#endif
    CALL compressible_cal_mean( t_local, flag )
    IF(stats_post_process) THEN
      IF(header_flag) THEN
        ! Reynolds stresses
          u(:,n_stress_avg(1)) =  u(:,n_stress_avg(1)) - u(:,n_mom_avg(1))*u(:,n_mom_avg(1))/u(:,n_den_avg)
        IF( dim .GE. 2 ) THEN
          u(:,n_stress_avg(2)) =  u(:,n_stress_avg(2)) - u(:,n_mom_avg(1))*u(:,n_mom_avg(2))/u(:,n_den_avg) 
          u(:,n_stress_avg(3)) =  u(:,n_stress_avg(3)) - u(:,n_mom_avg(2))*u(:,n_mom_avg(2))/u(:,n_den_avg) 
        END IF
        IF( dim .GE. 3 ) THEN
          u(:,n_stress_avg(4)) =  u(:,n_stress_avg(4)) - u(:,n_mom_avg(1))*u(:,n_mom_avg(3))/u(:,n_den_avg) 
          u(:,n_stress_avg(5)) =  u(:,n_stress_avg(5)) - u(:,n_mom_avg(2))*u(:,n_mom_avg(3))/u(:,n_den_avg) 
          u(:,n_stress_avg(6)) =  u(:,n_stress_avg(6)) - u(:,n_mom_avg(3))*u(:,n_mom_avg(3))/u(:,n_den_avg) 
        END IF
      END IF ! header_flag
    END IF !stats_post_process
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of compressible_cal_mean'
    CALL aux_db_timer()
#endif
    ! Reynolds-averaged variables
    IF ( sgsmodel > sgsmodel_max ) THEN 
       CALL URANS_compressible_additional_vars( t_local, flag )
    END IF
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of URANS_compressible_add'
    CALL aux_db_timer()
#endif

    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_additional_vars( t_local, flag )
    IF( user_WMLES) CALL wmles_compressible_additional_vars( t_local, flag)

    IF(flag .EQ. 1) THEN
    !Wall averaging:

    CALL cpu_time(tmp1)
    IF (par_rank.EQ.0) PRINT *,'>>>>>>> CPU time = ', tmp1

    !DO i = 1,dim
    !   v(:,i) = u(:,n_mom(i))/u(:,n_den)
    !END DO
    !CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 
    !s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    !IF(MOD(it,21)==0   ) THEN
    IF(.TRUE.   ) THEN
       ! variable viscosity
       !IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
       !   temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
       !   ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
       !   local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
       !END IF
       !mom_inav        = 0.0_pr
       !CALL determine_deltamin(nwlt, delta_min) !assuming delta_min equals to the nearest wall-normal grid spacing for y_plus calc
       !IF( par_rank == 0 ) PRINT *, 'delta_min = ', delta_min

#ifdef FULL_PRINT
       Retau_min = 1.0e+012_pr
       Retau_max =-1.0e+012_pr       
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
                IF( face(2) == -1 ) THEN  ! wall points
                  tmp1 = MINVAL(u(iloc(1:nloc),n_var_yPlus)*sign(1.0_pr, u(iloc(1:nloc),n_var_cf)))
                  tmp1_iloc = MINLOC(u(iloc(1:nloc),n_var_yPlus)*sign(1.0_pr, u(iloc(1:nloc),n_var_cf)), DIM=1)
                  IF (Retau_min .GT. tmp1) THEN
                     Retau_min = tmp1
                     Retau_min_coord(1:dim) = u(iloc(tmp1_iloc),n_map(1:dim))
                  END IF
                  tmp1 = MAXVAL(u(iloc(1:nloc),n_var_yPlus)*sign(1.0_pr, u(iloc(1:nloc),n_var_cf)))
                  tmp1_iloc = MAXLOC(u(iloc(1:nloc),n_var_yPlus)*sign(1.0_pr, u(iloc(1:nloc),n_var_cf)), DIM=1)
                  IF (Retau_max .LT. tmp1) THEN 
                     Retau_max = tmp1
                     Retau_max_coord(1:dim) = u(iloc(tmp1_iloc),n_map(1:dim))
                  END IF
                END IF
             END IF
          END IF
       END DO

      Retau_min_old = Retau_min
      CALL parallel_global_sum (REALMINVAL=Retau_min)
      IF(Retau_min_old == Retau_min) THEN
        WRITE(*, '(A, 1x, es15.7, 1x, A, 3(1x, es15.7))') '>>>>>>Retau_min', Retau_min, 'at', Retau_min_coord(1:dim)
      END IF

      Retau_max_old = Retau_max
      CALL parallel_global_sum (REALMAXVAL=Retau_max)
      IF(Retau_max_old == Retau_max) THEN
        WRITE(*, '(A, 1x, es15.7, 1x, A, 3(1x, es15.7))') '>>>>>>Retau_max', Retau_max, 'at', Retau_max_coord(1:dim)
      END IF
#endif

       !Bulk averaged values
       rho_m        = SUM(u(:,n_den)*dA)
       volume_total = SUM(dA)
       !vel_bulk     = SUM(SQRT(SUM( u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den)**2.0_pr)*dA)
       !vel_bulk     =  SUM(u(:,n_mom(1))/u(:,n_den)*dA) 
       vel_bulk     =  SUM(u(:,n_mom(1))*dA) !bulk momemtum i.e. bulk mass flux
   
       !PRINT *, 'summing on proc', par_rank
       !sum across processors
       !CALL parallel_global_sum(REAL    = rho_m                      )   
       !CALL parallel_global_sum(REAL    = volume_total               )   
       !CALL parallel_global_sum(REAL    = vel_bulk                   )   


       !!$!Inlet bulk mass flow rate
       !IF( dim .EQ. 2 .AND. additional_lines_active) THEN
       !  CALL integrate_additional_line( mom_inav_vec(1:dim), u(:,n_mom(1:dim)), 1, nwlt, dim )
       !  mom_inav       = mom_inav_vec(1)/(height - 0.0_pr)
       !  CALL integrate_additional_line( rho_inav_vec(1), u(:,n_den), 1, nwlt, 1)
       !  rho_inav       = rho_inav_vec(1)/(height - 0.0_pr)
       !ELSE IF (dim .EQ. 3 .AND. additional_planes_active) THEN
       !  CALL integrate_additional_plane( mom_inav_vec(1:dim), u(:,n_mom(1:dim)), 1, nwlt, dim )
       !  mom_inav       = mom_inav_vec(1)/(height - 0.0_pr)/(xyzlimits(2,dim) - xyzlimits(1,dim))
       !  CALL integrate_additional_plane( rho_inav_vec(1), u(:,n_den), 1, nwlt, 1)
       !  rho_inav       = rho_inav_vec(1)/(height - 0.0_pr)/(xyzlimits(2,dim) - xyzlimits(1,dim))
       !END IF

       !Re_inav        = Re * mom_inav

       !Bulk Averaging
       !rho_m    = rho_m/volume_total
       !vel_bulk = vel_bulk/volume_total

 
        !Temporal averaging
       !wall
       !Re_tau_hist(MOD(it,200)+1)     = Re_tau

       !inlet
       !Re_inav_hist(MOD(it,200)+1)    = Re_inav
       !bulk
       !Re_bulk_hist(MOD(it,200)+1)    = vel_bulk*Re 
       !Re_bulk                        = vel_bulk*Re 

       !
       !check control file <run name>.forcewrite in working directory,
       !
       !INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

       !IF (t  >= twrite .OR. test_forcewrite ) THEN
       !    !
       !    ! save Time-Varying grav_coeff
       !    !
       !    IF (par_rank.EQ.0 .AND. dynamic_gravity) THEN
       !       OPEN  (UNIT=430, FILE = TRIM(res_path)//TRIM(file_gen)//'grav_coeff.log', FORM='formatted', STATUS='UNKNOWN',POSITION="APPEND")
       !       WRITE (430, FMT='(A,I12,A,E14.7)')   'This is the last grav_coeff which was calculated at station number (iwrite)=',iwrite,'.  Grav_coeff=',grav_coeff
       !       CLOSE (430)
       !    END IF
       !END IF

       !IF ( dynamic_gravity ) THEN
       !   grav_coeff = grav_coeff*(1.0_pr + (0.72_pr - vel_bulk)*0.06_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
       !   grav_coeff = MIN(0.10_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk

       !   grav_coeff_hist(MOD(it,200)+1) = grav_coeff 
       !END IF

       DO i = 1, Nspec
          IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       END DO
  
       !IF (GRAV) gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
       !IF (GRAV) gr_in(1+Nspec:Nspec*2) = 0.05_pr  !laterla forcing to re-energize the boundary layer

         p_min = MINVAL(u(:,n_prs)); tmp1_old = p_min
         p_max = MAXVAL(u(:,n_prs)); tmp2_old = p_max
         CALL parallel_global_sum( REALMINVAL = p_min )
         CALL parallel_global_sum( REALMAXVAL = p_max )

         IF (tmp1_old == p_min) THEN
           i = MINLOC( u(:,n_prs), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'p min at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, T and mut', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_temp), u(i,n_var_mu_t)
         END IF

         IF (tmp2_old == p_max) THEN
           i = MAXLOC( u(:,n_prs), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'p max at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, T and mut', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_temp), u(i,n_var_mu_t)
         END IF

         T_min = MINVAL(u(:,n_temp)); tmp1_old = T_min
         T_max = MAXVAL(u(:,n_temp)); tmp2_old = T_max
         CALL parallel_global_sum( REALMINVAL = T_min )
         CALL parallel_global_sum( REALMAXVAL = T_max )

         IF (tmp1_old == T_min) THEN
           i = MINLOC( u(:,n_temp), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'T min at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, P and mut', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_prs), u(i,n_var_mu_t)
         END IF

         IF (tmp2_old == T_max) THEN
           i = MAXLOC( u(:,n_temp), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'T max at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, P and mut', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_prs), u(i,n_var_mu_t)
         END IF

         tmp1 = MINVAL(u(:,n_den)); tmp1_old = tmp1
         tmp2 = MAXVAL(u(:,n_den)); tmp2_old = tmp2
         CALL parallel_global_sum( REALMINVAL = tmp1 )
         CALL parallel_global_sum( REALMAXVAL = tmp2 )

         IF (tmp1_old == tmp1) THEN
           i = MINLOC( u(:,n_den), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'rho min at', u(i, n_map(1:dim)), ' w/ distw, mom, P, T and mut', distw_t(i), u(i,n_mom(:)), u(i,n_prs), u(i,n_temp), u(i,n_var_mu_t)
         END IF

         IF (tmp2_old == tmp2) THEN
           i = MAXLOC( u(:,n_den), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'rho max at', u(i, n_map(1:dim)), ' w/ distw, mom, P, T and mut', distw_t(i), u(i,n_mom(:)), u(i,n_prs), u(i,n_temp), u(i,n_var_mu_t)
         END IF


         IF(par_rank == 0 ) THEN 
             PRINT *, '*********************************************************'
             !PRINT *, 'VOLUME        ', volume_total,               'RHO_M           ', rho_m
             PRINT *, 'rho min       ', tmp1,                       'rho max        ', tmp2 
             PRINT *, 'p   min       ', p_min,                      'p   max        ', p_max
             PRINT *, 'T   min       ', T_min,                      'T   max        ', T_max
             !PRINT *, 'Bulk mass flux', vel_bulk,                   'RHO_M          ', rho_m
             !PRINT *, 'Re_m          ', Re_bulk,                    'Re_m (t avg)   ', SUM(Re_bulk_hist)/200.0_pr 
             !IF (additional_lines_active .OR. additional_planes_active) THEN
             !  PRINT *, 'Re_inav       ', Re_inav,                    'Re_inav (t avg)', SUM(Re_inav_hist)/200.0_pr
             !  !PRINT *, 'Bulk mass flux', mom_inav,                  'Bulk inlet rho', rho_inav
             !END IF
             !IF (GRAV .AND. dynamic_gravity) THEN
             !  PRINT '(A, E15.7, A, E15.7)', ' Grav_coeff    ', grav_coeff, '          Grav_coeff (tmp avg)', SUM(grav_coeff_hist)/200.0_pr
             !ELSE IF (GRAV .AND. .NOT. dynamic_gravity) THEN
             !  PRINT '(A, E15.7)',           ' Grav_coeff    ', grav_coeff
             !END IF
             PRINT *,'**********************************************************'
         END IF
    END IF
       Re_bulk    = SUM(Re_bulk_hist   )/200.0_pr

       !DO j = 1, j_lev
       !   i_p_face(0) = 1
       !   DO i=1,dim
       !      i_p_face(i) = i_p_face(i-1)*3
       !   END DO
       !   DO face_type = 0, 3**dim - 1
       !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       !      IF( face(1) == -1 ) THEN  !inflow
       !       IF(prd(1) .EQ. 0 ) THEN
       !         DO wlt_type = MIN(j-1,1),2**dim-1
       !            DO j_df = j, j_lev
       !               DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
       !                  i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

       !                  IF(face(1) == -1 .AND. face(2) == -1) THEN
       !                    PRINT *, 'X and Y Coords at inlet bottom corner =', x_phys(i_bnd, 1), x_phys(i_bnd, 2)
       !                    PRINT *, 'X and Y Momentum at inlet bottom corner =', u(i_bnd, n_mom(1)), u(i_bnd, n_mom(2))
       !                    PRINT *, 'E_total at inlet bottom corner =', u(i_bnd, n_eng)
       !                  END IF
       !               END DO
       !            END DO
       !         END DO
       !       END IF
       !      END IF
       !   END DO
       !END DO

    END IF

    IF (IC_restart_mode > 0 .OR. (IC_restart_mode == 0 .AND. .NOT. tvInflow)) THEN
      IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN 
         CALL u_tau_y_plus_sfield(nwlt, u(:, n_var_cf), u(:, n_var_yPlus)) 
      END IF
    END IF
#ifdef timer_aux_db
    IF (par_rank == 0) PRINT *, 'end of u_tau_y_plus_sfield'
    CALL aux_db_timer()
#endif


    !IF(flag .EQ. 1) THEN
       IF (t  >= twrite .OR. test_forcewrite ) THEN
           IF ( sgsmodel > sgsmodel_max .AND. additional_lines_active) THEN 
           !
           ! save friction coefficient Cf
           !
              ne_extract = 2

              IF (ALLOCATED(n_var_extract)) DEALLOCATE( n_var_extract )
              ALLOCATE( n_var_extract(ne_extract) )
              n_var_extract(1) = n_var_cf
              n_var_extract(2) = n_var_cf_avg
              var_string (1)   = 'Cf'
              var_string (2)   = 'Cf_AVG'

              CALL extract_additional_line( u(:,:), n_var_extract, var_string, 2, nwlt, ne_extract, iwrite ) 
           END IF

       END IF
    !END IF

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

    header_flag = .FALSE.
  END SUBROUTINE user_additional_vars

  SUBROUTINE nearest_wall_dist(nlocal, distance)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    INTEGER :: idim

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,dim)       :: x_phys_limits
    REAL (pr), DIMENSION(nlocal)      :: distance

    INTEGER :: face_type, face_type_, nloc, wlt_type, k, j, i, j_df, i_field, inloc, imin, nnw
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc
    REAL (pr) :: tmp1

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr),ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm, bnd_coords_top
    INTEGER, SAVE :: n_coords_btm = 0, n_coords_top = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(2) :: normal_dir !unit normal vector at a certain points of bnd_coords
    REAL (pr), ALLOCATABLE, DIMENSION(:) ::  dist_pw_btm !point wise distance to a certain internal point for all bottm bnd_coords
    REAL (pr), ALLOCATABLE, DIMENSION(:) ::  dist_pw_top !point wise distance to a certain internal point for all top bnd_coords
    LOGICAL :: check(3)

    x_phys(:,:) = user_mapping(x, nlocal, t)
    !DO idim = 1,dim
    !   x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
    !   x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
    !   CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
    !   CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
    !   !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)
    !END DO

    IF (header_flag) THEN
      CALL bnd_coords_input(R1, R2, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
      IF (viscousTop) &
      CALL bnd_coords_input(R1, R2, n_coords_top, bnd_coords_top, 'bnd_coords_top')
      header_flag = .FALSE.
    END IF

    !IF(par_rank .EQ. 0) PRINT *, 'R1, R2 ', R1, R2

    IF( ALLOCATED(dist_pw_btm) )       DEALLOCATE( dist_pw_btm )
    IF( ALLOCATED(dist_pw_top) )       DEALLOCATE( dist_pw_top )
    ALLOCATE(dist_pw_btm(n_coords_btm), dist_pw_top(n_coords_top))

    ! Nearest wall distance field

    IF(DIM .GE. 2) THEN
      !distance(:) = SQRT( SUM( x_phys(:,1:dim)**2, DIM=2 ) ) - xyzlimits(1,1) ! Xuan - only works for circular cylinder geometry!

      !distance(:) = MIN ( ABS(u(:x_phys(:,2)) - x_phys_limits(1,2)), ABS(x_phys(:,2) - x_phys_limits(2,2)) ) ! Xuan - only works for channel flow geometry!

      !distance(:) = 1.0_pr !test

      !distance for two-boundary mesh generation mechanism in 2D gemotery cases.
      nnw = 0
      DO j = 1, j_lev
         DO wlt_type = MIN(j-1,1),2**dim-1
            DO face_type_ = 0, 3**dim - 1
               DO j_df = j, j_lev
                  DO k = 1, indx_DB(j_df,wlt_type,face_type_,j)%length
                     i_field = indx_DB(j_df,wlt_type,face_type_,j)%p(k)%i
                     
                     DO i=1,n_coords_btm
                        dist_pw_btm(i) = SUM(( x_phys(i_field, 1:2) - bnd_coords_btm(i,1:2) )**2, DIM=1)
                     END DO

                     imin = MINLOC(dist_pw_btm(1:n_coords_btm), DIM=1)
                     check = .FALSE.
                     !near wall distance correction when the distance to the wall is smaller than 3 times local grid spacing of input bnd_coords
                     IF (imin == 1) THEN
                        IF (dist_pw_btm(imin) .LE. SQRT( SUM(( bnd_coords_btm(imin+1,1:2) - bnd_coords_btm(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr)  check(1) = .TRUE.
                     ELSE IF (imin == n_coords_btm) THEN
                        IF (dist_pw_btm(imin) .LE. SQRT( SUM(( bnd_coords_btm(imin-1,1:2) - bnd_coords_btm(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr)  check(2) = .TRUE.
                     ELSE IF (imin /= 1 .AND. imin /= n_coords_btm) THEN
                        IF (dist_pw_btm(imin) .LE. SQRT( SUM(( bnd_coords_btm(imin-1,1:2) - bnd_coords_btm(imin+1,1:2) )**2, DIM=1 ) ) * 1.5_pr)check(3) = .TRUE.
                     END IF
                     IF ( ANY(check(:)) ) THEN 
                         normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0)
                         distance(i_field) = ABS(SUM ( normal_dir(1:2)*( x_phys(i_field, 1:2) - bnd_coords_btm(imin,1:2) ) )) 
                         !nnw = nnw + 1
                     ELSE
                         distance(i_field) = SQRT( dist_pw_btm(imin) )
                     END IF

                     IF (viscousTop) THEN

                     DO i=1,n_coords_top
                        dist_pw_top(i) = SUM(( x_phys(i_field, 1:2) - bnd_coords_top(i,1:2) )**2, DIM=1)
                     END DO

                     imin = MINLOC(dist_pw_top(1:n_coords_top), DIM=1)
                     check = .FALSE.
                     !near wall distance correction when the distance to the wall is smaller than 3 times local grid spacing of input bnd_coords
                     IF (imin == 1) THEN
                        IF (dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin+1,1:2) - bnd_coords_top(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr)  check(1) = .TRUE.
                     ELSE IF (imin == n_coords_top) THEN
                        IF (dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin-1,1:2) - bnd_coords_top(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr)  check(2) = .TRUE.
                     ELSE IF (imin /= 1 .AND. imin /= n_coords_top) THEN
                        IF (dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin-1,1:2) - bnd_coords_top(imin+1,1:2) )**2, DIM=1 ) ) * 1.5_pr)check(3) = .TRUE.
                     END IF
                     IF ( ANY(check(:)) ) THEN 
                         normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 0)
                         distance(i_field) = ABS(SUM ( normal_dir(1:2)*( x_phys(i_field, 1:2) - bnd_coords_top(imin,1:2) ) )) 
                         !nnw = nnw + 1
                     ELSE
                         distance(i_field) = SQRT( dist_pw_top(imin) )
                     END IF

                     END IF !viscousTop
                     
                  END DO
               END DO
            END DO
         END DO
      END DO

      !IF(par_rank .EQ. 0) PRINT *, 'Number of points by near wall corrections', nnw

!************************************************************************************************************
      !only works for serail computin. needs parallelization (e.g. use parallel_gather and parallel_broadcast) and near wall corrections. Future work!
      !DO j = 1, j_lev
      !   DO wlt_type = MIN(j-1,1),2**dim-1
      !      DO face_type_ = 0, 3**dim - 1
      !         DO j_df = j, j_lev
      !            DO k = 1, indx_DB(j_df,wlt_type,face_type_,j)%length
      !               i_field = indx_DB(j_df,wlt_type,face_type_,j)%p(k)%i

      !               distance(i_field) = (100.0_pr * xyzlimits(2,1))**2
      !               i_p_face(0) = 1
      !               DO i=1,dim
      !                  i_p_face(i) = i_p_face(i-1)*3
      !               END DO
      !               DO face_type = 0, 3**dim - 1
      !                  face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
      !                  IF( ABS(face(2)) == 1  ) THEN  ! upper and lower walls (needs to specify all wall boundaries here for more general cases)
      !                     CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
      !                     IF(nloc > 0 ) THEN 
      !                        DO inloc=1,nloc
      !                          tmp1 = SUM( ( x_phys(i_field,1:dim) - x_phys(iloc(inloc),1:dim) )**2, DIM=1 )
      !                          IF(tmp1 .LT. distance(i_field)) distance(i_field) = tmp1
      !                        END DO
      !                     END IF
      !                  END IF
      !               END DO
      !               distance(i_field) = SQRT( distance(i_field) )
      !                
      !            END DO
      !         END DO
      !      END DO
      !   END DO
      !END DO
!************************************************************************************************************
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
    REAL (pr) :: min_w, max_w, tmp1, tmp2
    REAL (pr) :: inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)
    
    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
      cfl_out = MAX( cfl_out, freund_cal_cfl() )
    END IF 
    IF (par_rank .EQ. 0)  PRINT *, 'cfl_out combining freund_cal_cfl ', cfl_out


    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den)); tmp1 = min_w
       max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den)); tmp2 = max_w
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)

      IF(it .NE. 1) THEN
      IF (tmp1 == min_w) THEN
         i = MINLOC( ulocal(:,n_mom(3))/ulocal(:,n_den), DIM=1)
         WRITE(*,'(A, 1x, I8, 1x, A, 3(1x, es14.6))') 'par_rank', par_rank, 'min_w at', u(i, n_map(1:dim))
       END IF

       IF (tmp2 == max_w) THEN
         i = MAXLOC( ulocal(:,n_mom(3))/ulocal(:,n_den), DIM=1)
         WRITE(*,'(A, 1x, I8, 1x, A, 3(1x, es14.6))') 'par_rank', par_rank, 'max_w at', u(i, n_map(1:dim))
       END IF
       END IF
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

    REAL (pr) :: tmp1, mu_t_max

    INTEGER :: i, idim, face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL(pr),DIMENSION(nwlt) :: distance

    REAL(pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

  IF( sgsmodel_compress .NE. sgsmodel_compress_none ) THEN

    ! Calculate the surface normal    
    x_phys(:,:) = user_mapping(x, nwlt, t )

    CALL sgs_compress_force( u_loc(1:nwlt,1:n_integrated),nlocal)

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
               mu_turb(iloc(1:nloc)) = 0.0_pr !mu_turb is forced to zero on the wall
             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 )  THEN ! top wall 
               mu_turb(iloc(1:nloc)) = 0.0_pr !mu_turb is forced to zero on the wall
             END IF
          END IF
       END IF
    END DO

    !mu_t_max = maxval(mu_turb(:))
    !tmp1 = mu_t_max
    !CALL parallel_global_sum(REALMAXVAL=mu_t_max)
    !IF (tmp1 == mu_t_max) THEN
    !   i = maxloc(mu_turb(:), dim=1)
    !   write(*,'(A, 3(1x, es14.6), A, 8(1x, es14.6) )') ' mu_t max at ', u(i,n_map(1:dim)), ' w/ mu_t_max, mom, den ', mu_t_max, u_in(i,n_mom(1:dim)), u_in(i,n_den)
    !   write(*,'(A, 8(1x, es14.6) )') ' w/ num, v, S_11, S_i2 ', num(i), v(i,1:dim), S_ij_nonsymm(1,i,1), S_ij_nonsymm(1:dim,i,2)
    !   write(*,'(A, 6(1x, es14.6) )') ' w/ h_arr, h_phys ', h_arr(1:dim,i), h_phys(i,1:dim)
    !   !DO idim = 1, dim-1
    !   !write(*,'(A, (1x, es14.6) )', ADVANCE='NO',) 1.0_pr/SQRT( SUM(curvilinear_jacobian(idim,1:dim,i)**2, DIM=1 ) ), SQRT( SUM(curvilinear_coordgrad(1:dim,i,idim)**2, DIM=1 ) )
    !   !END DO
    !   !write(*,'(A, (1x, es14.6) )', ADVANCE='YES',) 1.0_pr/SQRT( SUM(curvilinear_jacobian(idim,1:dim,i)**2, DIM=1 ) ), SQRT( SUM(curvilinear_coordgrad(1:dim,i,idim)**2, DIM=1 ) )
    !END IF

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
               kk_turb(iloc(1:nloc)) = 0.0_pr !kk_turb is forced to zero on the wall
             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 )  THEN ! top wall 
               kk_turb(iloc(1:nloc)) = 0.0_pr !kk_turb is forced to zero on the wall
             END IF
          END IF
       END IF
    END DO

    !!$!WARNING: inviscid_wall_zone is defined in user_read_input__VT
    !!$IF(ANY(inviscid_wall_zone .GT. 0)) THEN
    !!$  DO idim = 1,dim
    !!$    DO i = 1,2
    !!$       IF (inviscid_zone_thickness(i,idim) .GT. 1.0e-10_pr .AND. inviscid_wall_zone(i,idim) .GT. 0) THEN
    !!$         distance(:) = 0.5_pr*( 1.0_pr + TANH( 200.0_pr*((xyzlimits(i,idim) - x(:,idim)) - inviscid_zone_thickness(i,idim))/inviscid_zone_thickness(i,idim) ) )
    !!$       END IF
    !!$    END DO
    !!$  END DO

      !use freund zone_thickness to determine the inviscid region
      !IF (zone_thickness(2,2) .GT. 1.0e-10_pr) THEN
      !  distance(:) = 0.5_pr*( 1.0_pr + TANH( 200.0_pr*((xyzlimits(2,2) - x(:,2)) - zone_thickness(2,2))/zone_thickness(2,2) ) )
      !END IF

      WHERE (x_phys(:,1) .LE. 0.6_pr .OR. x_phys(:,1) .GE. 1.5_pr) 
         distance(:) = 0.5_pr*( 1.0_pr + TANH( 200.0_pr*(BL_thickness - distw_t(:))/BL_thickness ) )
      ELSE WHERE
         distance(:) = 0.5_pr*( 1.0_pr + TANH( 200.0_pr*(0.2_pr - distw_t(:))/0.2_pr ) )
      END WHERE

      !distance is the lower-bound value in the inviscid region and one in the viscous region
      distance(:) = MAX(1.0e-12_pr, distance(:)) !clip lower limit

      mu_turb(:) = mu_turb(:)*distance(:)
      kk_turb(:) = kk_turb(:)*distance(:)
      !further clip mu_turb and kk_turb in the inviscid region by the molecular viscosity
      WHERE (distance(:) .LE. 0.8_pr) 
         mu_turb(:) = MIN(mu_in(Nspec), mu_turb(:))
         kk_turb(:) = MIN(kk_in(Nspec), kk_turb(:))
      END WHERE

      !further clip mu_turb and kk_turb globally
      mu_turb(:) = MIN(mu_in(Nspec)*50.0_pr, mu_turb(:))
      kk_turb(:) = MIN(kk_in(Nspec)*50.0_pr, kk_turb(:))

      !tmp1 = MAXVAL(mu_turb(:))
      !CALL parallel_global_sum(REALMAXVAL=tmp1)
      !IF(par_rank .EQ. 0) PRINT *, 'mu_turb max after modification ', tmp1
    !!$END IF ! inviscid_wall_zone

  END IF !sgsmodel_compress .NE. sgsmodel_compress_none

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
    !REAL (pr), DIMENSION(1:nwlt,1:dim)       :: h_phys
    INTEGER :: i
    REAL (pr) :: tmp1, tmp2

    REAL (pr), DIMENSION(nwlt, n_integrated) :: u_aux
    INTEGER :: flag_local

    flag_local = 0
    IF (PRESENT(flag)) flag_local = flag

    CALL compressible_pre_process() 
    CALL CPU_TIME(tmp1)
    IF( user_WMLES ) THEN
      IF( flag_local == 1 ) THEN
        CALL wmles_comp_pre_process(user_mapping, user_set_ixyz_cls)
      ELSE IF( flag_local == 0 .AND. .NOT. stats_post_process .AND. IC_restart_mode > 0) THEN
        CALL wmles_comp_pre_process(user_mapping, user_set_ixyz_cls)
      END IF
    END IF
    CALL CPU_TIME(tmp2)
    tmp2 = tmp2 - tmp1
    IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for wmles_comp_pre_process at #0:', tmp2
    !CALL parallel_global_sum( REALMAXVAL = tmp2)
    !IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for wmles_comp_pre_process at the longest proc:', tmp2

    IF (sgsmodel > sgsmodel_max ) CALL URANS_compressible_pre_process()

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .TRUE., .FALSE.)
    ELSE
    ! dual_diff_flag = F, return phys diffs only.
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .FALSE., .FALSE.)
    END IF
    END IF

    !IF(sgsmodel > sgsmodel_max) u(:,n_var_K) = MAX(0.0_pr,u(:,n_var_K))

    CALL nearest_wall_dist(nwlt, distance_t)
    IF( ALLOCATED(distw_t) )       DEALLOCATE( distw_t )
    ALLOCATE( distw_t(1:nwlt) )
    distw_t = MAX(distance_t, 1.0e-12) !pass true wall distance to URANS module 

    IF(save_distw) u(:,n_distw) = distw_t
 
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

    !Prescribing freund_damping_target_varying fields
    IF (use_freund_damping) THEN
      IF( ALLOCATED(freund_damping_target_varying) ) DEALLOCATE( freund_damping_target_varying )
      ALLOCATE( freund_damping_target_varying(nwlt,1:2,1:dim,1:n_integrated) )
      freund_damping_target_varying = 0.0_pr 

      !inflow target fields
      IF (freund_inoutflow_type == 0) THEN
        CALL inflow_aux_fields(u_aux, distw_t, nwlt, n_integrated, j_lev)
        freund_damping_target_varying(1:nwlt,1,1,n_den)    = u_aux(1:nwlt,n_den)
        freund_damping_target_varying(1:nwlt,1,1,n_mom(:)) = u_aux(1:nwlt,n_mom(:))
        freund_damping_target_varying(1:nwlt,1,1,n_eng)    = u_aux(1:nwlt,n_eng)
        IF ( sgsmodel == compressible_SA ) THEN
          freund_damping_target_varying(1:nwlt,1,1,n_var_MT) = u_aux(1:nwlt, n_var_MT) !mutil_init
        END IF
      ELSE IF (freund_inoutflow_type == 1) THEN 
        IF (saveReyAvgInt) THEN

        freund_damping_target_varying(1:nwlt,1,1,n_den)    = u(1:nwlt,n_den_avg)   
        freund_damping_target_varying(1:nwlt,1,1,n_mom(:)) = u(1:nwlt,n_mom_avg(:))
        freund_damping_target_varying(1:nwlt,1,1,n_eng)    = u(1:nwlt,n_eng_avg)    
        IF ( sgsmodel == compressible_SA ) THEN
        IF ( saveReyAvgRANS ) THEN
          freund_damping_target_varying(1:nwlt,1,1,n_var_MT) = u(1:nwlt,n_var_MT_avg)
        ELSE
          CALL error('Freund_targe_type = 1, then inflow fields should be specified as time average fields in this case. So make sure saveReyAvgRANS is T for RANS turbulence variable(s).')
        END IF
        END IF

        ELSE !saveReyAvgInt

        CALL error('Freund_targe_type = 1, then inflow fields should be specified as time average fields in this case. So make sure saveReyAvgInt is T.')

        END IF !saveReyAvgInt
      ELSE IF (freund_inoutflow_type == 2) THEN 
       IF(NS) THEN
        freund_damping_target_varying(1:nwlt,1,1,n_den)    = u(1:nwlt,n_den_init)    
        freund_damping_target_varying(1:nwlt,1,1,n_mom(:)) = u(1:nwlt,n_mom_init(:)) 
        freund_damping_target_varying(1:nwlt,1,1,n_eng)    = u(1:nwlt,n_eng_init)    
        IF ( sgsmodel == compressible_SA ) THEN
          freund_damping_target_varying(1:nwlt,1,1,n_var_MT) = u(1:nwlt, n_var_MT_init) !mutil_init
        END IF
       ELSE !NS
        freund_damping_target_varying(1:nwlt,1,1,n_den)    = P_inf/T_inf/R_in(Nspec) 
        freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = P_inf/T_inf/R_in(Nspec)*U_inf
        freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = 0.0_pr
        IF (dim .EQ. 3) freund_damping_target_varying(1:nwlt,1,1,n_mom(dim)) = 0.0_pr
        freund_damping_target_varying(1:nwlt,1,1,n_eng)    = 0.5_pr*SUM(freund_damping_target_varying(1:nwlt,1,1,n_mom(1:dim)),DIM=2)/freund_damping_target_varying(1:nwlt,1,1,n_den) &
                                                           + P_inf*cv_in(Nspec)*F_compress/R_in(Nspec)
       END IF !NS
      END IF

      !outflow target fields
      IF (freund_inoutflow_type == 2) THEN 
        freund_damping_target_varying(1:nwlt,2,1,n_den)    = u(1:nwlt,n_den_init)    
        freund_damping_target_varying(1:nwlt,2,1,n_mom(:)) = u(1:nwlt,n_mom_init(:)) 
        freund_damping_target_varying(1:nwlt,2,1,n_eng)    = u(1:nwlt,n_eng_init)    
        IF ( sgsmodel == compressible_SA ) THEN
          freund_damping_target_varying(1:nwlt,2,1,n_var_MT) = u(1:nwlt, n_var_MT_init) !mutil_init
        END IF
      ELSE
        freund_damping_target_varying(1:nwlt,2,1,n_eng)    = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                    + cv_in(Nspec) * F_compress * Pout / R_in(Nspec)
      END IF

      !top wall target fields
      IF (freund_inoutflow_type == 2) THEN 
       freund_damping_target_varying(1:nwlt,2,2,n_den) = u(:,n_den_init)
       freund_damping_target_varying(1:nwlt,2,2,n_mom(1)) = u(:,n_mom_init(1))
       freund_damping_target_varying(1:nwlt,2,2,n_mom(2)) = u(:,n_mom_init(2))
       freund_damping_target_varying(1:nwlt,2,2,n_eng) = u(:,n_eng_init)
      ELSE
       freund_damping_target_varying(1:nwlt,2,2,n_eng)    = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                   + cv_in(Nspec) * F_compress * 1.0_pr / R_in(Nspec)
      END IF
    END IF

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(nwlt, n_integrated) :: u_aux
    REAL (pr), DIMENSION(nwlt) :: pres, temp
    REAL (pr), DIMENSION(nwlt,dim) :: velo

    REAL (pr)                  :: rho_m_before, rho_m_after 
    !LOGICAL, SAVE :: filter_field_flag = .TRUE.
    LOGICAL :: filter_field_flag(2) !1st index do filtering once at initialization stage, 2nd index do filtering at regular intervals
    LOGICAL, SAVE :: first_call = .TRUE.
    INTEGER :: i

    REAL(pr),DIMENSION(nwlt) :: distance
    REAL(pr), DIMENSION(1:nwlt,1:dim)       :: x_phys 
    REAL(pr) :: x_frozen_zone_vec(1:2)

    ! Calculate the surface normal    
    x_phys(:,:) = user_mapping(x, nwlt, t )

    pres(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated)
    temp(:) = pres(:)/R_in(Nspec)/u(:,n_den)
    DO i =1,dim
      velo(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO

    filter_field_flag = .FALSE.
    IF(first_call) THEN 
       filter_field_flag(1:2) = .TRUE.
    END IF
    IF(it .NE. 0 .AND. MOD(it,filter_interval(1)) == 0 .AND. filter_interval(1) .GT. 0) THEN 
       filter_field_flag(1) = .TRUE.
    END IF
    IF(it .NE. 0 .AND. MOD(it,filter_interval(2)) == 0 .AND. filter_interval(2) .GT. 0) THEN 
       filter_field_flag(2) = .TRUE.
    END IF
    IF ( (filter_field .OR. filter_box) .AND. ANY(filter_field_flag(1:2)) ) THEN
       rho_m_before        = SUM(u(:,n_den)*dA)
       IF(filter_type == 1 .OR. filter_type == 2) THEN
         u_aux(1:nwlt,1:n_integrated) = u(1:nwlt,1:n_integrated)
       ELSE IF(filter_type == 3 .OR. filter_type == 4) THEN
         u_aux(1:nwlt,1) = pres(1:nwlt)
         u_aux(1:nwlt,2) = temp(1:nwlt)
       END IF

       IF(filter_field .AND. (filter_field_flag(1) .OR. filter_it .LT. filter_it_limit) ) THEN
         IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING FIELD FOR STABILIZATION'
         IF( filter_type == 1) THEN !filter conservative vars
           CALL local_lowpass_filt( u_aux(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
                 lowpassfilt_support, lowpass_filt_type, tensorial_filt)
           u(1:nwlt,1:n_integrated) = 0.75_pr*u(1:nwlt,1:n_integrated) + 0.25_pr*u_aux(1:nwlt,1:n_integrated) ! To avoid zero coefficients
         ELSE IF( filter_type == 2) THEN !filter conservative vars
           CALL wlt_lowpass_filt(u_aux(1:nwlt,1:n_integrated),n_integrated,MAX(1,j_lev-2))
           u(1:nwlt,1:n_integrated) = u_aux(1:nwlt,1:n_integrated)
         ELSE IF( filter_type == 3) THEN !filter pressure and temperature
           CALL local_lowpass_filt( u_aux(:,1:2), j_lev, nwlt, 2, 1, 2,&
                 lowpassfilt_support, lowpass_filt_type, tensorial_filt)
           pres(:)    = 0.75_pr*pres(:)    + 0.25_pr*u_aux(:,1) ! To avoid zero coefficients
           temp(:)    = 0.75_pr*temp(:)    + 0.25_pr*u_aux(:,2) ! To avoid zero coefficients 
           u(:,n_den) = pres(:)/R_in(Nspec)/temp(:)
           DO i=1,dim
             u(:,n_mom(i)) = u(:,n_den)*velo(:,i)
           END DO
           u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)
         ELSE IF( filter_type == 4) THEN !filter pressure and temperature
           CALL wlt_lowpass_filt(u_aux(:,1:2),2,MAX(1,j_lev-2))
           pres(:)    = u_aux(:,1) 
           temp(:)    = u_aux(:,2)  
           u(:,n_den) = pres(:)/R_in(Nspec)/temp(:)
           DO i=1,dim
             u(:,n_mom(i)) = u(:,n_den)*velo(:,i)
           END DO
           u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)
         END IF
       END IF
       IF(filter_box .AND. (filter_field_flag(2) .OR. filter_it .LT. filter_it_limit) ) THEN
         IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING BOX FOR STABILIZATION'
         IF( filter_type == 1) THEN !filter conservative vars
           CALL local_lowpass_filt_localbox( u_aux(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
                 lowpassfilt_support, lowpass_filt_type, tensorial_filt, 1)
           u(1:nwlt,1:n_integrated) = 0.75_pr*u(1:nwlt,1:n_integrated) + 0.25_pr*u_aux(1:nwlt,1:n_integrated) ! To avoid zero coefficients
         ELSE IF( filter_type == 2) THEN !filter conservative vars
           CALL wlt_lowpass_filt_localbox(u_aux(1:nwlt,1:n_integrated),n_integrated,MAX(1,j_lev-2), 1)
           u(1:nwlt,1:n_integrated) = u_aux(1:nwlt,1:n_integrated)
         ELSE IF( filter_type == 3) THEN !filter pressure and temperature
           CALL local_lowpass_filt_localbox( u_aux(:,1:2), j_lev, nwlt, 2, 1, 2,&
                 lowpassfilt_support, lowpass_filt_type, tensorial_filt, 1, 2)
           pres(:)    = 0.75_pr*pres(:)    + 0.25_pr*u_aux(:,1) ! To avoid zero coefficients
           temp(:)    = 0.75_pr*temp(:)    + 0.25_pr*u_aux(:,2) ! To avoid zero coefficients 
           u(:,n_den) = pres(:)/R_in(Nspec)/temp(:)
           DO i=1,dim
             u(:,n_mom(i)) = u(:,n_den)*velo(:,i)
           END DO
           u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)
         ELSE IF( filter_type == 4) THEN !filter pressure and temperature
           CALL wlt_lowpass_filt_localbox(u_aux(:,1:2),2,MAX(1,j_lev-2), 1)
           pres(:)    = u_aux(:,1) 
           temp(:)    = u_aux(:,2)  
           u(:,n_den) = pres(:)/R_in(Nspec)/temp(:)
           DO i=1,dim
             u(:,n_mom(i)) = u(:,n_den)*velo(:,i)
           END DO
           u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)
         END IF
       END IF
       ! maintain total mass
       rho_m_after        = SUM(u(:,n_den)*dA)
       CALL parallel_global_sum(REAL    = rho_m_before   )   
       CALL parallel_global_sum(REAL    = rho_m_after    )   
       IF( par_rank .EQ. 0 ) PRINT *, 'rho_m_before / rho_m_after', rho_m_before, rho_m_after
       u(:,n_den) = u(:,n_den) * rho_m_before / rho_m_after

       !filter_field_flag = .FALSE.
    END IF !(filter_field .OR. filter_box) .AND. ANY(filter_field_flag(1:2))

    CALL compressible_post_process() 
    IF (sgsmodel > sgsmodel_max ) CALL URANS_compressible_post_process()

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN 
      IF (user_DDES)  CALL user_post_process__VT(n_var_fd)             ! Cf: OPTIONAL
      IF (user_IDDES) CALL user_post_process__VT(n_var_fd_tilde)             ! Cf: OPTIONAL
      IF (uni_base) CALL user_post_process__VT(1) !VT with uniform base field. Used for inviscid BC.

      !!$!use eps_uni downstream of the flat plate region
      !!$WHERE(x_phys(:,1) .GE. -0.81_pr)
      !!$   u(:,n_var_Epsilon) = eps_uni 
      !!$   eps_in_SpatialSpace(:) = u(:,n_var_Epsilon)
      !!$END WHERE

      !!$!uniform absolute threshold for adaptation on physical coordinates (n_var_sclcoeff_Spatial(n_map(:),1) are .true.)
      !!$DO i=1,n_var_adapt_max
      !!$  IF(n_var_sclcoeff_Spatial(i,1)) THEN
      !!$    WHERE(x_phys(:,1) .GE. -0.81_pr)
      !!$      sclcoeff_in_SpatialSpace(:,i) = 1.0_pr
      !!$    END WHERE
      !!$  END IF
      !!$END DO

      !modify spatially variable eps and sclcoeff downstream the separated point
      x_frozen_zone_vec(1) = 0.7_pr
      x_frozen_zone_vec(2) = 1e02_pr
      frozen_param         = 0.1_pr

      !redefine viscous region downstream the separated point 
      !distance is zero in the inviscid region and one in the viscous region
      distance(:) = 0.5_pr*( 1.0_pr + TANH( 200.0_pr*(0.3_pr - distw_t(:))/0.3_pr ) )
      WHERE (x_phys(:,1) .GE. (x_frozen_zone_vec(1) - frozen_param) ) 
        u(:,n_var_Epsilon) = eps_uni
        u(:,n_var_Epsilon) = u(:,n_var_Epsilon)*(distance(:) * (1.0_pr - eps_r_h) + eps_r_h)
        eps_in_SpatialSpace(:) = u(:,n_var_Epsilon)
      END WHERE
      
      DO i=1,n_var_adapt_max
        IF(n_var_sclcoeff_Spatial(i,1)) THEN
          WHERE (x_phys(:,1) .GE. (x_frozen_zone_vec(1) - frozen_param) ) 
            sclcoeff_in_SpatialSpace(:,i) = sclcoeff_invisc(i,0) + distance(:)*(sclcoeff_invisc(i,1) - sclcoeff_invisc(i,0))
          END WHERE
        END IF
      END DO


      !double eps in the viscous region downstream the separated point
      distance(:) = set_frozen_zone_1D_phys(nwlt, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)
      WHERE (distw_t(:) .LE. 0.3_pr)
        u(:,n_var_Epsilon) = u(:,n_var_Epsilon)*(1.0_pr-distance(:)) &
                           + 2.0_pr*u(:,n_var_Epsilon)*distance(:)
        eps_in_SpatialSpace(:) = u(:,n_var_Epsilon)
      END WHERE

      !if do spatially variable sclcoeff for a certain variable, cancel out the
      !effect of the doubled eps by halving sclcoeff_in_SpatialSpace
      DO i=1,n_var_adapt_max
        IF(n_var_sclcoeff_Spatial(i,1)) THEN
          WHERE (distw_t(:) .LE. 0.3_pr)
            sclcoeff_in_SpatialSpace(:,i) = sclcoeff_in_SpatialSpace(:,i)*(1.0_pr-distance(:)) &
                               + 0.5_pr*sclcoeff_in_SpatialSpace(:,i)*distance(:)
          END WHERE
        END IF
      END DO

    END IF

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 

    IF( (filter_field .OR. filter_box) .AND. ( filter_it .LT. filter_it_limit ) ) filter_it = filter_it + 1 

    first_call = .FALSE.
  END SUBROUTINE user_post_process

  ! Spanwise averge over X-Y plane only, output spanmwise averged plane field
  SUBROUTINE spanwiseavg_additional_plane( result_out1, result_out2, integrand, nlocal, ne_local, x_phys_out, nx_plane, ny_plane ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:),INTENT(OUT) :: x_phys_out      ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:),INTENT(OUT) :: result_out1      ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:),INTENT(OUT) :: result_out2      ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: result_tmp                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars 

    INTEGER :: i_plane 
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_plane(1:dim), ii, jj, nx_plane, ny_plane
    INTEGER :: j_plane_loc, proc
    INTEGER :: dir_1, dir_2 
    INTEGER :: inwlt(1)

    LOGICAL :: header_flag

    ! Only valid in 3 dimensions
    IF( dim .GE. 3 .AND. additional_planes_active ) THEN

      header_flag = .TRUE.

      ! Calculate the surface normal    
      x_phys(:,:) = user_mapping(x, nwlt, t )

      j_plane_loc = MIN(j_additional_planes,j_lev)
      step = MAX(1,2**(j_lev-j_plane_loc))

      DO i_plane = 1, n_additional_planes

        IF (header_flag) THEN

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
          IF (ALLOCATED(x_phys_out)) DEALLOCATE(x_phys_out)
          ALLOCATE(x_phys_out(nx_plane, ny_plane,2))
          IF (ALLOCATED(result_out1)) DEALLOCATE(result_out1)
          IF (ALLOCATED(result_out2)) DEALLOCATE(result_out2)
          ALLOCATE(result_out1(nx_plane, ny_plane,ne_local), result_out2(nx_plane, ny_plane,ne_local))
          result_out1 = 0.0_pr
          result_out2= 0.0_pr

          IF (ALLOCATED(result_tmp)) DEALLOCATE(result_tmp)
          ALLOCATE(result_tmp(nx_plane, ny_plane,ne_local))

          header_flag = .FALSE.

        END IF !header_flag

        result_tmp = 0.0_pr
        x_phys_out = 0.0_pr

        !---------- go through all points on the plane for  j <= j_plane ------------------
        DO idim = 1, dim
          ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_planes(idim,i_plane)), DIM = 1  ) - 1 )*step
        END DO

        !IF (par_rank .EQ. 0) PRINT *, 'number of grid points on the aditional plane #', i_plane, ' nx ', nx_plane, ' ny ', ny_plane

        jj = 0
        ixyz(dir_planes(i_plane)) = ixyz_plane(dir_planes(i_plane))
        DO j=0,nxyz(dir_2)-prd(dir_2),STEP
          jj = jj + 1
          ii = 0
          DO i=0,nxyz(dir_1)-prd(dir_1),STEP
            ii = ii + 1
            ixyz(dir_1) = i
            ixyz(dir_2) = j

            CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
            IF (proc.EQ.par_rank) THEN
              CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

              DO idim=1,2
                x_phys_out(ii,jj,idim) = x_phys(inwlt(1),idim)
              END DO
              DO ie = 1, ne_local
                result_tmp(ii,jj,ie) = integrand(inwlt(1),ie)
              END DO

            END IF
            CALL parallel_vector_sum( REAL=result_tmp(ii,jj,1:ne_local), LENGTH=ne_local)
            CALL parallel_vector_sum( REAL=x_phys_out(ii,jj,1:2), LENGTH=2)
          END DO
        END DO

        result_out1 = result_out1 + result_tmp

      END DO !i_plane

      result_out1 = result_out1/REAL(n_additional_planes, pr)
      result_out2 = result_tmp

    END IF ! additional_planes_active

  END SUBROUTINE spanwiseavg_additional_plane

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

  ! Extract data from additional line
  SUBROUTINE extract_additional_line( ulocal, n_var_fields, var_string, i_line, nlocal, ne_local, it_local ) 
    USE parallel
    USE variable_mapping
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to extract
    INTEGER,                               INTENT(IN)  :: i_line, it_local
    REAL (pr), DIMENSION(nlocal,n_var),  INTENT(IN)  :: ulocal         
    INTEGER, DIMENSION(ne_local), INTENT(IN) :: n_var_fields !Locations of extracted fields in ulocal array
    CHARACTER (LEN=15), DIMENSION(ne_local), INTENT(IN) :: var_string !Name strings of extracted fields
    REAL (pr), DIMENSION(dim+ne_local) :: variables_tmp

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_line(1:dim), ii
    INTEGER :: j_line_loc, proc
    INTEGER :: inwlt(1)
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 
!    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 

    CHARACTER (LEN=4) :: it_string

    ! Only valid in 2 or 3 dimensions
    IF( dim .GE. 2 .AND. additional_lines_active .AND. i_line .LE. n_additional_lines ) THEN

      IF (par_rank.EQ.0) THEN

         WRITE(it_string,'(I4.4)') it_local

         OPEN(UNIT=531, FILE = TRIM(res_path)//TRIM(file_gen)//it_string//'.extract.dat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
         IF (dim .EQ. 2) THEN
            WRITE(531,  ADVANCE='YES', FMT='( a )' ) &
            'VARIABLES = "X", "Y"'
         ELSE IF (dim .EQ. 3) THEN 
            WRITE(531,  ADVANCE='YES', FMT='( a )' ) &
            'VARIABLES = "X", "Y", "Z"'
         END IF 
         DO ie = 1, ne_local
            WRITE(531,  ADVANCE='YES', FMT='( a )' ) &
               ', "'//TRIM(var_string(ie))//'"'
         END DO 
         WRITE(531,  ADVANCE='YES', FMT='( a )' ) &
            'ZONE T = "'//TRIM(file_gen)//'"'
         IF (dim .EQ. 2) THEN
            WRITE(531,  ADVANCE='YES', FMT='( a )' ) &
            'DT = ( DOUBLE DOUBLE'
         ELSE IF (dim .EQ. 3) THEN 
            WRITE(531,  ADVANCE='YES', FMT='( a )' ) &
            'DT = ( DOUBLE DOUBLE DOUBLE'
         END IF 
         DO ie = 1, ne_local
            WRITE(531,  ADVANCE='YES', FMT='( a )' ) ' DOUBLE'
         END DO 
         WRITE(531,  ADVANCE='YES', FMT='( a )' ) ')'

      END IF


      x_phys(:,:) = user_mapping(x, nlocal, t )
      !CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
      !DO idim = 1, dim
      !  IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
      !    du(1:dim,:,idim) = 0.0_pr
      !    du(idim,:,1:dim) = 0.0_pr
      !    du(idim,:,idim)  = 1.0_pr
      !  END IF
      !END DO


      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      !---------- go through all points on the line for  j <= j_line ------------------
      DO idim = 1, dim
        ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i_line)), DIM = 1  ) - 1 )*step
      END DO

      ! Determine in-line direction

      ixyz(1:dim) = ixyz_line(1:dim)
      DO i=0,nxyz(dir_lines(i_line))-prd(dir_lines(i_line)),STEP
        variables_tmp = 0.0_pr
        ixyz(dir_lines(i_line)) = i

        CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
        IF (proc.EQ.par_rank) THEN
           CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)
           variables_tmp(1:dim) = x_phys(inwlt(1), 1:dim)
           variables_tmp((dim+1):(dim+ne_local)) = ulocal( inwlt(1), n_var_fields(1:ne_local) )
        END IF

        CALL parallel_vector_sum( REAL=variables_tmp, LENGTH=(dim+ne_local))

        IF (par_rank .EQ. 0) THEN
           WRITE(531,'(10(E20.12))') variables_tmp(:)
        END IF
      END DO

      IF (par_rank .EQ. 0) THEN
         CLOSE(531)
      END IF

    END IF 

  END SUBROUTINE extract_additional_line

  SUBROUTINE get_local_h_phys(nlocal)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER              :: i, ii, k, j, j_df, wlt_type, face_type, idim, iidim, imin
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    
    INTEGER, DIMENSION (dim,3)   :: ixyz ! ixyz(idim,2) and ixyz(idim, 3) are the left and right active point indices to a point with indices ixyz(idim, 1) in direction idim
    REAL (pr), DIMENSION (dim,3)   :: xx_phys !xx_phys(idim,2) and xx_phys(idim,3) are the left and right active points to xx_phys(idim,1) in direction idim
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    !REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    REAL (pr) :: frac, R1, R2, R5, R6
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords
    INTEGER, SAVE :: n_coords = 0
    REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr

    REAL (pr) :: btm_local

    IF( ALLOCATED(h_phys) )       DEALLOCATE( h_phys )
    ALLOCATE( h_phys(1:nlocal,1:dim) )

    CALL get_all_local_h (h_arr)

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) / SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) )
      END DO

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
    INTEGER :: face_type, wlt_type, j, k, j_df, i, imin, ii
    INTEGER, DIMENSION(dim,dim) :: ij2k
    INTEGER :: i_bnd, idim
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    REAL (pr), DIMENSION(nlocal,dim) :: v
    REAL (pr), DIMENSION(nlocal) :: cf, y_plus, temp

    REAL (pr) :: y_plus_mx, y_plus_mn, y_plus_sum, delta_min, tmp1, tmp2

    REAL (pr), DIMENSION(nlocal,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nlocal)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm
    INTEGER, SAVE :: n_coords_btm = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    !REAL (pr), DIMENSION (dim, nlocal, dim) :: dux
    !REAL (pr), DIMENSION (dim, nlocal, dim) :: dux_dummy

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    LOGICAL, SAVE :: forcewrite_flag = .TRUE.

    !NOTE: this jobcobian matrix dux = dx_i/dxi_i is incorrect for H-type periodic boundary condition
    !CALL c_diff_fast (u(1:nlocal, n_map(1:dim)), dux(1:dim,1:nlocal,1:dim), dux_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
    !DO idim = 1, dim
    !  IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
    !    dux(1:dim,:,idim) = 0.0_pr
    !    dux(idim,:,1:dim) = 0.0_pr
    !    dux(idim,:,idim)  = 1.0_pr
    !  END IF
    !END DO

    !IF (header_flag) THEN
    !  CALL bnd_coords_input(R1, R2, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
    !  header_flag = .FALSE.
    !END IF

    temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) ! temperature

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

    y_plus_mx=0.0_pr
    y_plus_mn=100.0_pr
    delta_min=2.0_pr
    IF(dim .GE. 2) THEN
       DO j = 1, j_lev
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

                         normal_dir = 0.0_pr
                         tang_dir = 0.0_pr
                         !imin = MINLOC(ABS(u(i_bnd,n_map(1)) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
                         !normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0)
                         !tang_dir(1) = normal_dir(2)
                         !tang_dir(2) = - normal_dir(1)
                         tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                         tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                         normal_dir(1) = - tang_dir(2)
                         normal_dir(2) =   tang_dir(1)

                         tmp1 = u(i_bnd, n_den) * Re / ((1.0_pr + sutherland_const)/(temp(i_bnd) + sutherland_const)*temp(i_bnd)**1.5_pr)
                         tmp2 = 0.0_pr
                         DO ii=1,dim
                             tmp2 = tmp2 + SUM (S_ij(i_bnd,ij2k(ii,1:dim))*normal_dir(1:dim), DIM=1 ) * tang_dir(ii)
                         END DO

                         cf(i_bnd) = 2.0_pr*tmp2/Re * ((1.0_pr + sutherland_const)/(temp(i_bnd) + sutherland_const)*temp(i_bnd)**1.5_pr)! tmp2 < 0 for separation
                         y_plus(i_bnd) = tmp1 * SQRT( ABS(tmp2 / tmp1) ) * h_phys(i_bnd, 2)
                         IF ( delta_min .GT. h_phys(i_bnd, 2)) delta_min = h_phys(i_bnd, 2)
                         IF ( y_plus_mx .LT. y_plus(i_bnd)) y_plus_mx = y_plus(i_bnd)
                         IF ( y_plus_mn .GT. y_plus(i_bnd)) y_plus_mn = y_plus(i_bnd)

                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
    ELSE
      CALL error( 'Dimension is invalid. It should be either 2D or 3D' )
    END IF

!    y_plus_sum = SUM( y_plus(:) )
!    CALL parallel_global_sum( REAL = y_plus_sum )
!    IF(par_rank .EQ. 0) PRINT *, 'y_plus_sum from y_plus field: ', y_plus_sum
  
    !y_plus_mx = MAXVAL ( y_plus(:) )
    !IF(par_rank .EQ. 0) PRINT *, 'y_plus_mx from y_plus field: ', y_plus_mx
    !CALL parallel_global_sum( REALMAXVAL = y_plus_mx )
    !IF(par_rank .EQ. 0) PRINT *, 'y_plus_mx from y_plus wall surface field(s): ', y_plus_mx
    !CALL parallel_global_sum( REALMINVAL = y_plus_mn )
    !IF(par_rank .EQ. 0) PRINT *, 'y_plus_mn from y_plus wall surface field(s): ', y_plus_mn

    !CALL parallel_global_sum( REALMINVAL = delta_min )
    !IF(par_rank .EQ. 0) PRINT *, 'delta_min by first grid spacing from the boundary: ', delta_min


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
    INTEGER :: imin
    REAL (pr) :: deltamin_old

    !CALL get_all_local_h (h_arr)
    deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)

    !IF(ANY(transform_dir(:) .EQ. 1)) THEN
    !  deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)
    !ELSE
    !  deltamin_local(:) = MINVAL(h_arr(1:dim,:), DIM=1)
    !END IF

    !IF( ANY(transform_dir(1:dim)>0) ) THEN
    !   deltamin_local = calc_jacobian_determinant( curvilinear_jacobian, dim, nwlt)**(-1.0_pr/REAL(dim,pr))*deltamin_local
    !END IF
    
    deltamin = MINVAL( deltamin_local(:) )
    deltamin_old = deltamin
    CALL parallel_global_sum( REALMINVAL=deltamin )

    !IF (deltamin_old == deltamin) THEN
    !  imin = MINLOC( deltamin_local(:), DIM=1)
    !  PRINT *, 'par_rank', par_rank, 'deltamin at', u(imin, n_map(1:dim))
    !END IF
    
  END SUBROUTINE determine_deltamin

  SUBROUTINE inflow_aux_fields(u_aux, distance, nlocal, ne_local, jlev)
    IMPLICIT NONE
    REAL (pr), DIMENSION(nlocal, ne_local) :: u_aux
    REAL (pr), DIMENSION(nlocal), INTENT(IN) :: distance
    INTEGER, INTENT(IN) :: nlocal, ne_local, jlev

    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileU, bnd_profileV, bnd_profileT, bnd_profileP, bnd_profileNUTB, bnd_profileNUT
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    LOGICAL, SAVE :: header_flag = .TRUE.

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER              :: j_df, wlt_type, j, k, imin, i_field, i
    REAL(pr) :: V1, V2, NUT, tmp1, tmp2, props_loc

      IF (header_flag) THEN
        IF (prd(1) .EQ. 0) THEN
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_RANS_U')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileV, 'profiles_RANS_V')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileT, 'profiles_RANS_T')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileP, 'profiles_RANS_P')
        IF (sgsmodel == compressible_SA) THEN
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileNUTB,'profiles_RANS_nu_t')
          ALLOCATE(bnd_profileNUT(n_profileUV, 2))
          bnd_profileNUT(1,1) = 0.0_pr 
          bnd_profileNUT(1,2) = 0.0_pr 
          DO i=2, n_profileUV
            props_loc = mu_in(Nspec)/(bnd_profileP(i,2)/R_in(Nspec)/bnd_profileT(i,2))
            IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
              props_loc = props_loc * (1.0_pr + sutherland_const)/(bnd_profileT(i,2) + sutherland_const)*bnd_profileT(i,2)**1.5_pr
            END IF
            bnd_profileNUT(i,1) = bnd_profileNUTB(i,1)
            CALL iteration(bnd_profileNUT(i,2), bnd_profileNUTB(i,2), props_loc, func, dfunc)
          END DO
        END IF
        END IF
        header_flag = .FALSE.
      END IF

      u_aux = 0.0_pr
      ! Velocity profiles consistent with the inflow BC. 
      IF (dim .GE. 2) THEN
       IF (prd(1) .EQ. 0) THEN
          DO j = 1, jlev
             DO face_type = 0, 3**dim - 1
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_field = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           IF(distance(i_field) .LE. R2) THEN ! within the BL
                             imin = MINLOC(ABS(distance(i_field) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                             V1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileU,   distance(i_field))
                             V2 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileV,   distance(i_field))
                             tmp1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileT, distance(i_field))
                             tmp2 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileP, distance(i_field))
                           ELSE !outside the BL
                             V1 = bnd_profileU(n_profileUV,2)
                             V2 = bnd_profileV(n_profileUV,2)
                             tmp1 = bnd_profileT(n_profileUV,2)
                             tmp2 = bnd_profileP(n_profileUV,2)
                           END IF
                             u_aux(i_field,n_den) = tmp2/R_in(Nspec)/tmp1
                           IF( sgsmodel == compressible_SA ) THEN
                             IF(distance(i_field) .LE. R2) THEN ! within the BL
                               imin = MINLOC(ABS(distance(i_field) - bnd_profileNUT(1:n_profileUV,1)), DIM = 1)
                               NUT = interpolate_bnd_coords(imin, n_profileUV, bnd_profileNUT, distance(i_field))
                             ELSE !outside the BL
                               NUT = bnd_profileNUT(n_profileUV,2)
                             END IF
                           END IF
                             IF (tvInflow .AND. t.LE. tvInflow_ts) THEN
                               V1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V1
                               V2 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V2
                               !IF( sgsmodel == compressible_SA ) THEN
                               !  NUT = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (tvInflow_ts - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*NUT
                               !END IF
                             END IF
                             u_aux(i_field,n_mom(1)) = u_aux(i_field,n_den) * V1
                             u_aux(i_field,n_mom(2)) = u_aux(i_field,n_den) * V2 
                             u_aux(i_field,n_eng)    = 0.5_pr*SUM(u_aux(i_field,n_mom(1:dim))**2.0_pr, DIM=1)/u_aux(i_field,n_den) &
                             !u_aux(i_field,n_eng)    = 0.5_pr*SUM(u(i_field,n_mom(1:dim))**2.0_pr, DIM=1)/u(i_field,n_den) &
                                                  + cv_in(Nspec) * F_compress * tmp2 / R_in(Nspec)
                             IF( sgsmodel == compressible_SA ) THEN
                               u_aux(i_field,n_var_MT) = u_aux(i_field,n_den) * NUT
                             END IF
                         
                      END DO
                   END DO
                END DO
             END DO
          END DO
       END IF !prd
      ELSE 
        CALL error('Dimension is invalid. It should be either 2D or 3D')
      END IF
  END SUBROUTINE inflow_aux_fields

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
