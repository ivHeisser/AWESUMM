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

  REAL (pr) :: height !from read input!= 0.9090500_pr
  REAL (pr) :: Rhoin  = 1.0000000_pr
  REAL (pr) :: Pin    = 1.0000000_pr
  REAL (pr) :: Tin    = 1.0000000_pr !Pin/Rhoin/R_in(Nspec) 
  REAL (pr) :: Pout   !from read input != 0.9946 !0.9996200_pr/1.0049900_pr !data referred to NASA website

  !LOGICAL :: mesh_clustering
  REAL (pr) :: mesh_cluster_param_0, mesh_cluster_param_1, mesh_cluster_param_2!, mesh_cluster_param_3

  INTEGER :: h_phys_opt ! options flag for h_phys calculation

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field

  ! Smagorinsky model
  LOGICAL :: user_smagorinsky = .FALSE.                  ! Flag for activating a user_case defined smagorinsky model
  REAL (pr), DIMENSION(:), ALLOCATABLE :: user_mu_turb   ! Eddy viscosity
  REAL (pr) :: user_pr_turb, user_sc_turb, user_van_driest, user_cs

  LOGICAL :: init_rans
  LOGICAL :: slipBC 
  LOGICAL :: adiabatic
  LOGICAL :: clusterInX
  LOGICAL :: tvInflow !time varying inflow
  LOGICAL :: viscousTop

  LOGICAL :: hardInflow = .FALSE.
  LOGICAL :: hardOutflow = .FALSE.

  INTEGER :: BL_regime ! boundary layer regime, 0: laminar 1: turbulent
  !INTEGER :: n_jacaux, n_djacaux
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

    x=5.0_pr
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


  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp

    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: NASA2DHump' 
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variables 
    CALL compressible_setup_pde

    IF (imask_obstacle) THEN
        CALL register_var( 'Mask',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( saveUtil) THEN 
        CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    !CALL register_var( 'Jac_aux',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    !CALL register_var( 'ddEta_Jac_aux',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )

    !Use variable thresholding
    CALL setup_VT

    CALL setup_mapping() 
    CALL finalize_setup_VT
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    !CALL set_exact( get_index('Pressure'), (/.TRUE.,.TRUE./) )  ! Set pressure as an exact solution

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask') 
    n_util = get_index('Utility') 
    
    !n_jacaux = get_index('Jac_aux') 
    !n_djacaux = get_index('ddEta_Jac_aux') 
    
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
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k, i_field, imin
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER              :: j_df, wlt_type

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr), DIMENSION(nlocal) :: distance
    REAL (pr), DIMENSION(nlocal) :: h_phys_max
    REAL (pr) :: delta_min

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    !REAL (pr), PARAMETER :: PI = 3.141592653589793_pr
    REAL (pr), DIMENSION(nlocal) :: temp, local_sutherland, props
    REAL (pr), DIMENSION(nlocal) :: zone !Freund's zone support

    LOGICAL, SAVE :: header_flag = .TRUE., init_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileU, bnd_profileV, bnd_profileNUTB, bnd_profileNUT
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    REAL (pr) :: R3, R4
    REAL (pr) :: floor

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

    IF (header_flag) THEN
      IF (prd(1) .EQ. 0) THEN
      !CALL bnd_coords_input(R1, R2, n_profileU, bnd_profileU, 'blasius_solution_u')
      !CALL bnd_coords_input(R1, R2, n_profileV, bnd_profileV, 'blasius_solution_v')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_U')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileV, 'profiles_V')
      IF (sgsmodel == compressible_SA) THEN
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileNUTB,'profiles_nu_t')
        ALLOCATE(bnd_profileNUT(n_profileUV, 2))
        bnd_profileNUT(1,1) = 0.0_pr 
        bnd_profileNUT(1,2) = 0.0_pr 
        DO i=2, n_profileUV
          bnd_profileNUT(i,1) = bnd_profileNUTB(i,1)
          CALL iteration(bnd_profileNUT(i,2), bnd_profileNUTB(i,2), mu_in(Nspec), func, dfunc)
          bnd_profileNUT(i,2) = bnd_profileNUT(i,2) * Rhoin
        END DO
      END IF
      END IF
      header_flag = .FALSE.
    END IF

    x_phys(:,:) = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

  R3 = x_phys_limits(1,1)
  R4 = x_phys_limits(2,1)

  ! Nearest wall distance field
  CALL nearest_wall_dist(nlocal, distance)

  CALL determine_deltamin(nlocal, delta_min)

  !CALL determine_h_phys_max(nlocal, h_phys_max)

  IF (par_rank .EQ. 0) print *, 'delta_min = ', delta_min

  IF (IC_restart_mode > 0 ) THEN !in the case of restart

     zone(1:nlocal) = calc_boundary_support( 1, 1, nlocal )
     ! Velocity profiles consistent with the inflow BC. 
     IF (dim .GE. 2) THEN
      IF (prd(1) .EQ. 0 .AND. init_rans) THEN
       IF (init_flag) THEN
         DO j = 1, j_lev
            DO wlt_type = MIN(j-1,1),2**dim-1
               DO face_type = 0, 3**dim - 1
                  DO j_df = j, j_lev
                     DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                        i_field = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            IF(distance(i_field) .LE. R2) THEN ! within the BL
                              imin = MINLOC(ABS(distance(i_field) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                              u(i_field,n_mom(1)) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileU, distance(i_field)) * zone(i_field) + u(i_field,n_mom(1)) * (1 - zone(i_field))
                              u(i_field,n_mom(2)) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileV, distance(i_field)) * zone(i_field) + u(i_field,n_mom(2)) * (1 - zone(i_field))
                              IF ( sgsmodel == compressible_SA ) &
                              u(i_field,n_var_MT) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileNUT, distance(i_field)) * zone(i_field) + u(i_field,n_var_MT) * (1 - zone(i_field))
                            ELSE !outside the BL
                              u(i_field,n_mom(1)) = u(i_field,n_den) * bnd_profileU(n_profileUV,2) * zone(i_field) * zone(i_field) + u(i_field,n_mom(1)) * (1 - zone(i_field))
                              u(i_field,n_mom(2)) = u(i_field,n_den) * bnd_profileV(n_profileUV,2) * zone(i_field) * zone(i_field) + u(i_field,n_mom(2)) * (1 - zone(i_field))
                              IF ( sgsmodel == compressible_SA ) &
                              u(i_field,n_var_MT) = u(i_field,n_den) * bnd_profileNUT(n_profileUV,2) * zone(i_field) + u(i_field,n_var_MT) * (1 - zone(i_field))
                            END IF
                        
                     END DO
                  END DO
               END DO
            END DO
         END DO
         init_flag = .FALSE.
       END IF !init_flag
      END IF !prd
     ELSE 
       CALL error('Dimension is invalid. It should be either 2D or 3D')
     END IF

     !do nothing
!     IF ( sgsmodel > sgsmodel_max .AND. IC_restart_mode .EQ. 3) THEN
!        distance(:) = SQRT( SUM( x_phys(:,1:2)**2, DIM=2 ) ) - xyzlimits(1,1) !Assumes cylinder, not sphere 
!        u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
!        u(:,n_var_W) = Kdiss_init+(80.0_pr*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
!        IF(par_rank.EQ.0) PRINT *, IC_restart_mode,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
!     END IF
      !IF ( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. init_rans ) THEN
      !  u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-3.0_pr*distance(:)/delta_n))
      !  u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-3.0_pr*distance(:)/delta_n)
      !  IF(par_rank.EQ.0) PRINT *,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
      !ELSEIF ( sgsmodel == compressible_SA .AND. init_rans) THEN

      !IF ( sgsmodel == compressible_SA .AND. init_rans) THEN
      !  IF (prd(1) .NE. 0) THEN
      !    u(:,n_var_MT) = mutil_init*(1.0_pr-EXP(-3.0_pr*distance(:)/delta_min))
      !    IF(par_rank.EQ.0) PRINT *,'mutil_init:', mutil_init
      !  END IF
      !END IF
  ELSE IF (IC_restart_mode .EQ. 0) THEN

     ! Quiescent field

     !Set Density
     u(:,n_den)              = Rhoin !1.0_pr 

     !Set Background Momentum
     DO i=1,dim
        u(:,n_mom(i)) = 0.0_pr
     END DO

     ! Uniform velocity profile
     !u(:,n_mom(1)) = 1.0_pr !background flow
     !u(:,n_mom(1)) = u(:,n_mom(1))*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))

     zone(1:nlocal) = calc_boundary_support( 1, 1, nlocal )
     !Inflow profiles
     IF (dim .GE. 2) THEN
      IF (prd(1) .EQ. 0) THEN

         !!SANITY CHECKS
         !IF(par_rank .EQ. 0) PRINT *,'ERROR! Fresh start for the 2D hump case is invalid for non-periodic BC since the initial condition is unknown.'
         !STOP

         DO j = 1, j_lev
            DO wlt_type = MIN(j-1,1),2**dim-1
               DO face_type = 0, 3**dim - 1
                  DO j_df = j, j_lev
                     DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                        i_field = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            IF(distance(i_field) .LE. R2) THEN ! within the BL
                              imin = MINLOC(ABS(distance(i_field) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                              IF (.NOT. tvInflow) THEN
                                u(i_field,n_mom(1)) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileU, distance(i_field)) 
                                u(i_field,n_mom(2)) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileV, distance(i_field)) 
                                !u(i_field,n_mom(1)) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileU, distance(i_field)) * zone(i_field)
                                !u(i_field,n_mom(2)) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileV, distance(i_field)) * zone(i_field)
                              END IF
                              IF ( sgsmodel == compressible_SA ) &
                              u(i_field,n_var_MT) = u(i_field,n_den) * interpolate_bnd_coords(imin, n_profileUV, bnd_profileNUT, distance(i_field)) 
                            ELSE !outside the BL
                              IF (.NOT. tvInflow) THEN
                                u(i_field,n_mom(1)) = u(i_field,n_den) * bnd_profileU(n_profileUV,2) 
                                u(i_field,n_mom(2)) = u(i_field,n_den) * bnd_profileV(n_profileUV,2) 
                                !u(i_field,n_mom(1)) = u(i_field,n_den) * bnd_profileU(n_profileUV,2) * zone(i_field)
                                !u(i_field,n_mom(2)) = u(i_field,n_den) * bnd_profileV(n_profileUV,2) * zone(i_field)
                              END IF
                              IF ( sgsmodel == compressible_SA ) &
                              u(i_field,n_var_MT) = u(i_field,n_den) * bnd_profileNUT(n_profileUV,2)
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
 
     !Set Energy for constant temperature
     IF (prd(1) .EQ. 0 .AND. .NOT. tvInflow) THEN
       u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + cv_in(Nspec) * F_compress * (-(x_phys(:, 1) - R3) / (R4 - R3) * (Pin - Pout) + Pin) / R_in(Nspec)
     ELSE
       u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + cv_in(Nspec) * F_compress * Pin / R_in(Nspec)
     END IF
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

     ! Initialize URANS variables ( Ksgs_wall = 0, Kdiss_wall = 80*mu/delta_n**2 ) 
!     IF ( sgsmodel > sgsmodel_max ) THEN
      !IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      !  IF (prd(1) .NE. 0) THEN
      !    u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-3.0_pr*distance(:)/delta_n))
      !    u(:,n_var_W) = Kdiss_init + (C_delta_n*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-3.0_pr*distance(:)/delta_n)
      !    IF(par_rank.EQ.0) PRINT *,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
      !  END IF
      !ELSEIF ( sgsmodel == compressible_SA ) THEN !Done above
      IF ( sgsmodel == compressible_SA ) THEN !Done above
        IF (prd(1) .EQ. 1) THEN
          u(:,n_var_MT) = mutil_init*(1.0_pr-EXP(-3.0_pr*distance(:)/delta_min))
          IF(par_rank.EQ.0) PRINT *,'mutil_init:', mutil_init
        END IF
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


  END IF ! IC_restart_mode


  ! Initialize Freund zone for inflow/outflow
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN 
    !freund_damping_active = .TRUE.
    freund_damping_active(2,1,n_den) = .FALSE.
    freund_damping_active(2,1,n_mom(1:dim)) = .FALSE.

    freund_damping_active(2,2,n_mom(1:dim)) = .FALSE.
    freund_damping_active(2,2,n_eng) = .FALSE.

    ! URANS variables
    IF ( sgsmodel == compressible_SA ) THEN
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
  !SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth, tlocal)
  !  !--Defines boundary condition type
  !  IMPLICIT NONE
  !  INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
  !  REAL (pr), INTENT(IN), OPTIONAL :: tlocal
  !  REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
  !  REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u
  !  REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du, du_comp
  !  REAL (pr), DIMENSION (ne_local, nlocal, dim) :: d2u
  !  REAL (pr), DIMENSION (nlocal*ne_local) :: u_aux
  !  REAL (pr), DIMENSION (nlocal) :: temp

  !  INTEGER :: ie, i, ii, shift, denshift,eshift
  !  INTEGER, DIMENSION (dim) :: velshift 
  !  INTEGER :: face_type, nloc
  !  INTEGER, DIMENSION(0:dim) :: i_p_face
  !  INTEGER, DIMENSION(dim) :: face
  !  INTEGER, DIMENSION(nwlt) :: iloc

  !  INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd
  !  LOGICAL, SAVE :: header_flag = .TRUE.
  !  REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileU, bnd_profileV, bnd_profileNUTB, bnd_profileNUT
  !  INTEGER, SAVE :: n_profileU = 0, n_profileV = 0, n_profileNUT = 0
  !  REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
  !  REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_top
  !  INTEGER, SAVE :: n_coords_top = 0
  !  REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr
  !  REAL (pr), DIMENSION(nlocal, 1:dim) :: x_phys

  !  REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
  !  REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

  !  REAL (pr) :: floor, tmp, V1, V2, NUT
  !      
  !  floor = 1.0e-12_pr

  !  x_phys(:,:) = user_mapping(x, nlocal, t )

  !  IF (header_flag) THEN
  !    IF (prd(1) .EQ. 0) THEN
  !    !CALL bnd_coords_input(R1, R2, n_profileU, bnd_profileU, 'blasius_solution_u')
  !    !CALL bnd_coords_input(R1, R2, n_profileV, bnd_profileV, 'blasius_solution_v')
  !    CALL bnd_coords_input(R1, R2, n_profileU, bnd_profileU, 'profiles_U')
  !    CALL bnd_coords_input(R1, R2, n_profileV, bnd_profileV, 'profiles_V')
  !    IF (sgsmodel == compressible_SA) THEN
  !      CALL bnd_coords_input(R1, R2, n_profileNUT, bnd_profileNUTB,'profiles_nu_t')
  !      ALLOCATE(bnd_profileNUT(n_profileNUT, 2))
  !      bnd_profileNUT(1,1) = 0.0_pr 
  !      bnd_profileNUT(1,2) = 0.0_pr 
  !      DO i=2, n_profileNUT
  !        bnd_profileNUT(i,1) = bnd_profileNUTB(i,1)
  !        CALL iteration(bnd_profileNUT(i,2), bnd_profileNUTB(i,2), mu_in(Nspec), func, dfunc)
  !        bnd_profileNUT(i,2) = bnd_profileNUT(i,2) * Rhoin
  !      END DO
  !    END IF
  !    END IF
  !    CALL bnd_coords_input(R3, R4, n_coords_top, bnd_coords_top, 'bnd_coords_top')
  !    header_flag = .FALSE.
  !  END IF

  !  !shift markers for BC implementation
  !  denshift  = nlocal*(n_den-1)
  !  velshift  = nlocal*(n_mom(1:dim)-1)
  !  eshift    = nlocal*(n_eng-1)

  !  !temp(1:nlocal) = calc_pressure(u(nlocal*ne_local), nlocal, ne_local ) / u(denshift+1:denshift+nlocal) / R_in(Nspec) 
  !  u_aux = u
  !  DO i = 1,dim
  !    u_aux(eshift+1:eshift+nlocal) = u_aux(eshift+1:eshift+nlocal) - u_aux(velshift(i)+1:velshift(i)+nlocal)**2/u_aux(denshift+1:denshift+nlocal)
  !  END DO
  !  temp(1:nlocal) = u_aux(eshift+1:eshift+nlocal)/cv_in(Nspec)/F_compress/u_aux(denshift+1:denshift+nlocal)
  !  !CALL print_extrema(temp(1:nlocal), nlocal, 'temperature in user_algebraic_BC')

  !  IF(Nspec > 1) THEN
  !     IF (par_rank.EQ.0) PRINT*,'ERROR: the URANS module is not set up for multiple species, requires modification'
  !     STOP
  !  END IF 

  !  !if Neuman BC are used, need to call 
  !  CALL c_diff_fast (u, du_comp, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local, FORCE_RECTILINEAR=.TRUE.)
  !  !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

  !  !tmp = SUM (temp(:))
  !  !CALL parallel_global_sum (REAL = tmp)
  !  !IF (par_rank .EQ.0) PRINT *, 'sum of temprature before BC operator', tmp

  !  !tmp = SUM (du_comp(n_den,:,2))
  !  !CALL parallel_global_sum (REAL = tmp)
  !  !IF (par_rank .EQ.0) PRINT *, 'sum of drho/deta before BC operator', tmp

  !  !tmp = SUM (Lu(:))
  !  !CALL parallel_global_sum (REAL = tmp)
  !  !IF (par_rank .EQ.0) PRINT *, 'sum of Lu before BC operator', tmp

  !  !Slip conditions at the top wall and 'hard' profiles at the inflow
  !  IF (dim .GE. 2) THEN
  !     DO j = 1, jlev
  !        i_p_face(0) = 1
  !        DO i=1,dim
  !           i_p_face(i) = i_p_face(i-1)*3
  !        END DO
  !        DO face_type = 0, 3**dim - 1
  !           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
  !           !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN                                 !top wall (slip BC) except the inflow points
  !           IF( face(2) == 1 ) THEN                                 !top wall (slip BC) 
  !              DO wlt_type = MIN(j-1,1),2**dim-1
  !                 DO j_df = j, jlev
  !                    DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
  !                       i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

  !                         normal_dir = 0.0_pr
  !                         tang_dir = 0.0_pr
  !                         imin = MINLOC(ABS(x_phys(i_bnd,1) - bnd_coords_top(1:n_coords_top,1)), DIM = 1)
  !                         normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 1)
  !                         tang_dir(1) = - normal_dir(2)
  !                         tang_dir(2) = normal_dir(1)

  !                         IF(inviscidTop) THEN
  !                           !Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - u(velshift(1)+i_bnd)*tang_dir(2)/SIGN(MAX(floor,ABS(tang_dir(1))),tang_dir(1)) ! Dirichlet conditions
  !                         ELSE IF (viscousTop) THEN
  !                           DO i=1,dim
  !                             Lu(velshift(i)+i_bnd) = u(velshift(i)+i_bnd) ! Dirichlet conditions
  !                           END DO
  !                         ELSE 
  !                           Lu(velshift(1)+i_bnd) = du_comp(n_mom(1),i_bnd,2) ! Neumann conditions
  !                           IF(slipBC) THEN
  !                           Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - u(velshift(1)+i_bnd)*tang_dir(2)/SIGN(MAX(floor,ABS(tang_dir(1))),tang_dir(1)) ! Dirichlet conditions
  !                           ELSE
  !                           Lu(velshift(2)+i_bnd) = du_comp(n_mom(2),i_bnd,2) ! Neumann conditions
  !                           END IF
  !                           IF (dim .EQ. 3) &
  !                           Lu(velshift(dim)+i_bnd) = du_comp(n_mom(dim),i_bnd,2) ! Neumann conditions
  !                         END IF
  !                    END DO
  !                 END DO
  !              END DO
  !           ELSE IF( face(1) == -1 ) THEN  !inflow
  !            IF(prd(1) .EQ. 0 .AND. hardInflow ) THEN
  !              DO wlt_type = MIN(j-1,1),2**dim-1
  !                 DO j_df = j, jlev
  !                    DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
  !                       i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

  !                         IF(x_phys(i_bnd,2) .LE. R2) THEN ! within the BL
  !                           imin = MINLOC(ABS(x_phys(i_bnd,2) - bnd_profileU(1:n_profileU,1)), DIM = 1)
  !                           V1 = interpolate_bnd_coords(imin, n_profileU, bnd_profileU, x_phys(i_bnd, 2))
  !                           imin = MINLOC(ABS(x_phys(i_bnd,2) - bnd_profileV(1:n_profileV,1)), DIM = 1)
  !                           V2 = interpolate_bnd_coords(imin, n_profileV, bnd_profileV, x_phys(i_bnd, 2))
  !                           IF( sgsmodel == compressible_SA ) THEN
  !                             imin = MINLOC(ABS(x_phys(i_bnd,2) - bnd_profileNUT(1:n_profileNUT,1)), DIM = 1)
  !                             NUT = interpolate_bnd_coords(imin, n_profileNUT, bnd_profileNUT, x_phys(i_bnd, 2))
  !                           END IF
  !                         ELSE !outside the BL
  !                           V1 = bnd_profileU(n_profileU,2)
  !                           V2 = bnd_profileV(n_profileV,2)
  !                           IF( sgsmodel == compressible_SA ) THEN
  !                             NUT = bnd_profileNUT(n_profileNUT,2)
  !                           END IF
  !                         END IF
  !                         IF (tvInflow .AND. tlocal .LE. 6.29_pr) THEN
  !                           V1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (tlocal - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V1
  !                           V2 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (tlocal - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V2
  !                           !IF( sgsmodel == compressible_SA ) THEN
  !                           !  NUT = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (tlocal - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*NUT
  !                           !END IF
  !                         END IF
  !                         Lu(velshift(1)+i_bnd) = u(velshift(1)+i_bnd) - Rhoin * V1
  !                         Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - Rhoin * V2
  !                         Lu(eshift+i_bnd) = u(eshift+i_bnd) - cv_in(Nspec) * F_compress * Pin / R_in(Nspec) &
  !                                          - 0.5_pr*Rhoin*(V1**2 + V2**2)
  !                         IF( sgsmodel == compressible_SA ) THEN
  !                           Lu(nlocal*(n_var_MT-1)+i_bnd) = u(nlocal*(n_var_MT-1)+i_bnd) - Rhoin * NUT       !Dirichlet conditions
  !                         END IF
  !                         IF (dim .EQ. 3) Lu(velshift(dim)+i_bnd) = u(velshift(dim)+i_bnd)                   !Dirichlet conditions
  !                    END DO
  !                 END DO
  !              END DO
  !            END IF
  !           END IF
  !        END DO
  !     END DO
  !  ELSE 
  !    CALL error('Dimension is invalid. It should be either 2D or 3D')
  !  END IF

  !  !All other boundary conditions
  !  DO ie = 1, ne_local
  !     shift = nlocal*(ie-1)
  !     !--Go through all Boundary points that are specified
  !     i_p_face(0) = 1
  !     DO i=1,dim
  !        i_p_face(i) = i_p_face(i-1)*3
  !     END DO
  !     DO face_type = 0, 3**dim - 1
  !        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
  !        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
  !           CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
  !           IF(nloc > 0 ) THEN 
  !             IF(ie == n_den) THEN
  !                IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - Rhoin ! Dirichlet conditions
  !                !ELSE IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                ELSE IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (.NOT. inviscidTop .AND. .NOT. viscousTop) Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)     ! Neumann conditions
  !                !ELSE IF( face(2) == -1 .AND. ABS(face(1)) /= 1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   !IF (adiabatic) Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)     ! Neumann conditions
  !                END IF
  !             END IF
  !             IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
  !                IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
  !                END IF
  !             END IF 
  !             IF(ie == n_eng) THEN
  !                !IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) except the inflow/outflow points
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) 
  !                   IF (inviscidTop) THEN
  !                   ELSE IF (viscousTop) THEN
  !                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   ELSE
  !                      Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)     ! Neumann conditions
  !                   END IF
  !                !ELSE IF( face(2) == -1 .AND. ABS(face(1)) /= 1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) except the inflow/outflow points
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) 
  !                   !IF (adiabatic) THEN !!$Now moving to adiabatic_rhs
  !                   IF (adiabaticBtm) THEN 
  !                     !Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2) - cv_in(Nspec) * F_compress * temp(iloc(1:nloc)) * du_comp(n_den,iloc(1:nloc),2)   ! Neumann conditions
  !                   ELSE 
  !                     IF (BL_regime .EQ. 0) THEN !adiabatic wall temperature = 1+r*(gamma-1)/2*Ma**2, where r is the recovery factor (Pra**(1/2) for laminar and Pra*(1/3) for turbulent BL)
  !                       tmp = (1.0_pr+0.5_pr*SQRT(Pra)*R_in(Nspec)/cp_in(Nspec)/F_compress) 
  !                     ELSE IF (BL_regime .EQ. 1) THEN
  !                       tmp = (1.0_pr+0.5_pr*(Pra)**(1.0_pr/3.0_pr)*R_in(Nspec)/cp_in(Nspec)/F_compress) 
  !                     END IF
  !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                     !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * tmp     ! Dirichlet conditions in terms of adiabatic temp 
  !                   END IF
  !                ELSE IF( face(1) == 1 .AND. prd(1) .EQ. 0 .AND. hardOutflow ) THEN  !outflow 
  !                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - cv_in(Nspec) * F_compress * Pout / R_in(Nspec)      !Dirichlet conditions
  !                   DO i = 1,dim
  !                     Lu(shift+iloc(1:nloc)) = Lu(shift+iloc(1:nloc)) - 0.5_pr*(u(velshift(i)+iloc(1:nloc))**2.0_pr)/u(denshift+iloc(1:nloc))
  !                   END DO
  !                END IF
  !             END IF
  !             !IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
  !             !   !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) except the inflow points
  !             !   IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) 
  !             !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
  !             !   !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) except the inflow points
  !             !   ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) 
  !             !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
  !             !   ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !             !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet conditions
  !             !   END IF
  !             !END IF
  !             !IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
  !             !   !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) except the inflow points
  !             !   IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) 
  !             !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition 
  !             !   !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) except the inflow points
  !             !   ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) 
  !             !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
  !             !   ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !             !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet conditions
  !             !   END IF
  !             !END IF
  !             IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) except the inflow points
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface) 
  !                   IF (.NOT. viscousTop) THEN
  !                     IF(prd(1) .EQ. 0) THEN
  !                       Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - bnd_profileNUT(n_profileNUT,2)   ! Dirichlet condition 
  !                     ELSE
  !                       Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - mutil_init   ! Dirichlet condition 
  !                     END IF 
  !                   ELSE 
  !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) ! Dirichlet condition 
  !                   END IF
  !                !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) except the inflow points
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs) 
  !                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet conditions
  !                END IF
  !             END IF

  !           END IF
  !        END IF
  !     END DO

  !    !tmp = SUM (Lu(shift+1:shift+nlocal))
  !    !CALL parallel_global_sum (REAL = tmp)
  !    !IF (par_rank .EQ.0) PRINT *, 'ie = ', ie, 'sum of Lu after BC operator', tmp
  !  END DO


  !END SUBROUTINE user_algebraic_BC



  !SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
  !  !--Defines boundary condition type
  !  IMPLICIT NONE
  !  INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
  !  REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
  !  REAL (pr), DIMENSION (nlocal,dim) :: du, d2u, du_comp

  !  INTEGER :: ie, i, ii, shift, denshift

  !  INTEGER :: face_type, nloc
  !  INTEGER, DIMENSION(0:dim) :: i_p_face
  !  INTEGER, DIMENSION(dim) :: face
  !  INTEGER, DIMENSION(nwlt) :: iloc
  !  INTEGER, PARAMETER :: methprev=1

  !  !BC for both 2D and 3D cases
  !  INTEGER :: lowvar, highvar

  !  !if Neuman BC are used, need to call 
  !  CALL c_diff_diag ( du_comp, d2u, jlev, nlocal, meth, meth, 10, FORCE_RECTILINEAR=.TRUE.)
  !  !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

  !  denshift = nlocal*(n_den-1)

  !  DO ie = 1, ne_local
  !     shift = nlocal*(ie-1)
  !     !--Go through all Boundary points that are specified
  !     i_p_face(0) = 1
  !     DO i=1,dim
  !        i_p_face(i) = i_p_face(i-1)*3
  !     END DO
  !     DO face_type = 0, 3**dim - 1
  !        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
  !        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
  !           CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
  !           IF(nloc > 0 ) THEN 
  !             IF(ie == n_den) THEN
  !                IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr     ! Dirichlet conditions
  !                !ELSE IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                ELSE IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (.NOT. inviscidTop .AND. .NOT. viscousTop) Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)     ! Neumann conditions
  !                !ELSE IF( face(2) == -1 .AND. ABS(face(1)) /= 1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   !IF (adiabatic) Lu_diag(shift+iloc(2:nloc)) = du_comp(iloc(1:nloc),2)     ! Neumann conditions
  !                END IF
  !             END IF
  !             IF(ie == n_mom(1)) THEN  !Momentums
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (inviscidTop) THEN
  !                   ELSE IF (viscousTop) THEN
  !                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   ELSE
  !                      Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)     ! Neumann conditions
  !                   END IF
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                END IF
  !             END IF 
  !             IF(ie == n_mom(2)) THEN  !Momentums
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (inviscidTop) THEN
  !                     !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                   ELSE IF (viscousTop) THEN
  !                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   ELSE
  !                     IF(slipBC) THEN
  !                     Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                     ELSE
  !                     Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)  !Neumann conditions
  !                     END IF
  !                   END IF
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                  Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                  !IF(dim .EQ. 3) Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                END IF
  !             END IF 
  !             IF(dim .EQ. 3 .AND. ie == n_mom(dim)) THEN  !Momentums
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (inviscidTop) THEN
  !                   ELSE IF (viscousTop) THEN
  !                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   ELSE
  !                      Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)     ! Neumann conditions
  !                   END IF
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                END IF
  !             END IF 
  !             IF(ie == n_eng) THEN
  !                !IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (inviscidTop) THEN
  !                   ELSE IF (viscousTop) THEN
  !                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   ELSE
  !                      Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)     ! Neumann conditions
  !                   END IF
  !                !ELSE IF( face(2) == -1 .AND. ABS(face(1)) /= 1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   !IF (adiabatic) THEN !!$Now moving to adiabatic_rhs
  !                   IF (adiabaticBtm) THEN 
  !                     !Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)     ! Neumann conditions
  !                   ELSE 
  !                     Lu_diag(shift+iloc(1:nloc)) = 1.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   END IF
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                ELSE IF( face(1) == 1 .AND. prd(1) .EQ. 0 .AND. hardOutflow ) THEN  !outflow 
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr       !Dirichlet conditions
  !                END IF
  !             END IF
  !             !IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
  !             !   !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !   IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet condition
  !             !   !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !   ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet condition
  !             !   ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !             !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet conditions
  !             !   END IF
  !             !END IF
  !             !IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
  !             !   !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !   IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet condition
  !             !   !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !   ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet condition
  !             !   ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !             !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet conditions
  !             !   END IF
  !             !END IF
  !             IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet condition
  !                !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet condition
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr    ! Dirichlet conditions
  !                END IF
  !             END IF

  !           END IF
  !        END IF
  !     END DO
  !  END DO

  !END SUBROUTINE user_algebraic_BC_diag



  !SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
  !  !--Sets rhs for boundary conditions
  !  IMPLICIT NONE
  !  INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
  !  REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

  !  INTEGER :: ie, i, ii, shift, denshift
  !  INTEGER, DIMENSION (dim) :: velshift 
  !  INTEGER, PARAMETER ::  meth=1
  !  INTEGER :: face_type, nloc
  !  INTEGER, DIMENSION(0:dim) :: i_p_face
  !  INTEGER, DIMENSION(dim) :: face
  !  INTEGER, DIMENSION(nwlt) :: iloc
  !  REAL (pr) :: p_bc
  !  INTEGER :: wlt_type, j, k, j_df, imin, i_bnd

  !  REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland
  !  REAL (pr) :: tmp1, tmp2

  !  REAL (pr), DIMENSION(nlocal, 1:dim) :: x_phys

  !  x_phys(:,:) = user_mapping(x, nlocal, t )

  !  denshift  = nlocal*(n_den-1)
  !  velshift  = nlocal*(n_mom(1:dim)-1)

  !  DO ie = 1, ne_local
  !     shift = nlocal*(ie-1)
  !     !--Go through all Boundary points that are specified
  !     i_p_face(0) = 1
  !     DO i=1,dim
  !        i_p_face(i) = i_p_face(i-1)*3
  !     END DO
  !     DO face_type = 0, 3**dim - 1
  !        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
  !        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
  !           CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
  !           IF(nloc > 0 ) THEN 
  !             IF(ie == n_den) THEN
  !                IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr     ! Dirichlet conditions
  !                !ELSE IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                ELSE IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (.NOT. inviscidTop .AND. .NOT. viscousTop) rhs(shift+iloc(1:nloc)) = 0.0_pr     ! Neumann conditions
  !                !ELSE IF( face(2) == -1 .AND. ABS(face(1)) /= 1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   !IF (adiabatic) rhs(shift+iloc(1:nloc)) = 0.0_pr     ! Neumann conditions
  !                END IF
  !             END IF
  !             IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (inviscidTop) THEN
  !                     !IF (ie == n_mom(2)) rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions 
  !                   ELSE
  !                     rhs(shift+iloc(1:nloc)) = 0.0_pr  !All conditions
  !                   END IF
  !                !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr       !Dirichlet conditions
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr       !Dirichlet conditions
  !                   !IF(ie == n_mom(1)) THEN
  !                   !  rhs(shift+iloc(1:nloc)) = 0.0_pr       !Dirichlet conditions
  !                   !ELSE IF(dim .EQ. 3 .AND. ie == n_mom(2)) THEN
  !                   !  rhs(shift+iloc(1:nloc)) = 0.0_pr       !Dirichlet conditions
  !                   !END IF 
  !                END IF
  !             END IF 
  !             IF(ie == n_eng) THEN
  !                !IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   IF (.NOT. inviscidTop) rhs(shift+iloc(1:nloc)) = 0.0_pr     ! All conditions
  !                !ELSE IF( face(2) == -1 .AND. ABS(face(1)) /= 1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   !IF (adiabatic) THEN !!$Now moving to adiabatic_rhs
  !                   IF (adiabaticBtm) THEN 
  !                     !rhs(shift+iloc(1:nloc)) = 0.0_pr     ! All BCs ! Neumann conditions
  !                   ELSE 
  !                     rhs(shift+iloc(1:nloc)) = 0.0_pr     ! Dirichlet conditions - Isothermal, no slip
  !                   END IF
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr       !Dirichlet conditions
  !                ELSE IF( face(1) == 1 .AND. prd(1) .EQ. 0 .AND. hardOutflow ) THEN  !outflow 
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr       !Dirichlet conditions
  !                END IF
  !             END IF
  !             !IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
  !             !   !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !   IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !      rhs(shift+iloc(1:nloc)) = Ksgs_init                   ! far field level
  !             !   !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !   ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !      rhs(shift+iloc(1:nloc)) = 0.0_pr    ! Dirichlet condition
  !             !   ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !             !      rhs(shift+iloc(1:nloc)) = Ksgs_init*(1.0_pr-EXP(-3.0_pr*x_phys(iloc(1:nloc),2)/delta_n)) !turbulent level is set (1-exp(-3.0))=0.09 at y=delta99
  !             !   END IF
  !             !END IF
  !             !IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
  !             !   !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !   IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !             !      rhs(shift+iloc(1:nloc)) = Kdiss_init                  ! far field level
  !             !   !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !   ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !             !      rhs(shift+iloc(1:nloc)) = C_delta_n*mu_in(Nspec)/(delta_n**2)      ! wall level (delta_n, orig by input)
  !             !      ! variable viscosity
  !             !      IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
  !             !         temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
  !             !         ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
  !             !         local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
  !             !         rhs(shift+iloc(1:nloc)) = rhs(shift+iloc(1:nloc)) * local_sutherland( iloc(1:nloc) )
  !             !      END IF
  !             !   ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !             !      tmp1 = (1.0_pr+sutherland_const)/(Tin+sutherland_const)*(Tin)**1.5_pr
  !             !      rhs(shift+iloc(1:nloc)) = Kdiss_init + (C_delta_n*mu_in(Nspec)*tmp1/(delta_n**2)-Kdiss_init)*EXP(-3.0_pr*x_phys(iloc(1:nloc),2)/delta_n) 
  !             !   END IF
  !             !END IF
  !             IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
  !                !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                IF( face(2) == 1 ) THEN  ! top wall (slip BC - ignore curvatures of the surface)
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr !mutil_init                  ! far field level
  !                !ELSE IF( face(2) == -1 .AND. face(1) /= -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                ELSE IF( face(2) == -1 ) THEN  ! bottom wall (non-slip and adiabatic BCs)
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr    ! Dirichlet condition
  !                ELSE IF( face(1) == -1 .AND. prd(1) .EQ. 0 .AND. hardInflow ) THEN  !inflow 
  !                   rhs(shift+iloc(1:nloc)) = 0.0_pr
  !                END IF
  !             END IF

  !           END IF
  !        END IF
  !     END DO
  !  END DO

  !END SUBROUTINE user_algebraic_BC_rhs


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

    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileU, bnd_profileV, bnd_profileNUTB, bnd_profileNUT
    INTEGER, SAVE :: n_profileU = 0, n_profileV = 0, n_profileNUT = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    !REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_top
    !INTEGER, SAVE :: n_coords_top = 0
    !REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr
    REAL (pr), DIMENSION(nlocal, 1:dim) :: x_phys

    !REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    !REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    REAL (pr) :: floor, tmp, V1, V2, NUT
        
    floor = 1.0e-12_pr

    x_phys(:,:) = user_mapping(x, nlocal, t )

    IF (header_flag) THEN
      IF (prd(1) .EQ. 0) THEN
      !CALL bnd_coords_input(R1, R2, n_profileU, bnd_profileU, 'blasius_solution_u')
      !CALL bnd_coords_input(R1, R2, n_profileV, bnd_profileV, 'blasius_solution_v')
      CALL bnd_coords_input(R1, R2, n_profileU, bnd_profileU, 'profiles_U')
      CALL bnd_coords_input(R1, R2, n_profileV, bnd_profileV, 'profiles_V')
      IF (sgsmodel == compressible_SA) THEN
        CALL bnd_coords_input(R1, R2, n_profileNUT, bnd_profileNUTB,'profiles_nu_t')
        ALLOCATE(bnd_profileNUT(n_profileNUT, 2))
        bnd_profileNUT(1,1) = 0.0_pr 
        bnd_profileNUT(1,2) = 0.0_pr 
        DO i=2, n_profileNUT
          bnd_profileNUT(i,1) = bnd_profileNUTB(i,1)
          CALL iteration(bnd_profileNUT(i,2), bnd_profileNUTB(i,2), mu_in(Nspec), func, dfunc)
          bnd_profileNUT(i,2) = bnd_profileNUT(i,2) * Rhoin
        END DO
      END IF
      END IF
      !CALL bnd_coords_input(R3, R4, n_coords_top, bnd_coords_top, 'bnd_coords_top')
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

    !if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du_comp, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local, FORCE_RECTILINEAR=.TRUE.)
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
     IF(prd(1) .EQ. 0 .AND. hardInflow .AND. inviscidTop) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) == -1 ) THEN  !inflow and viscous wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           Lu(denshift+i_bnd) = u(denshift+i_bnd) - Rhoin                                     !Dirichlet conditions
                           Lu(eshift+i_bnd) = u(eshift+i_bnd) - cv_in(Nspec) * F_compress * Pin / R_in(Nspec) !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           IF(x_phys(i_bnd,2) .LE. R2) THEN ! within the BL
                             imin = MINLOC(ABS(x_phys(i_bnd,2) - bnd_profileU(1:n_profileU,1)), DIM = 1)
                             V1 = interpolate_bnd_coords(imin, n_profileU, bnd_profileU, x_phys(i_bnd, 2))
                             imin = MINLOC(ABS(x_phys(i_bnd,2) - bnd_profileV(1:n_profileV,1)), DIM = 1)
                             V2 = interpolate_bnd_coords(imin, n_profileV, bnd_profileV, x_phys(i_bnd, 2))
                             IF( sgsmodel == compressible_SA ) THEN
                               imin = MINLOC(ABS(x_phys(i_bnd,2) - bnd_profileNUT(1:n_profileNUT,1)), DIM = 1)
                               NUT = interpolate_bnd_coords(imin, n_profileNUT, bnd_profileNUT, x_phys(i_bnd, 2))
                             END IF
                           ELSE !outside the BL
                             V1 = bnd_profileU(n_profileU,2)
                             V2 = bnd_profileV(n_profileV,2)
                             IF( sgsmodel == compressible_SA ) THEN
                               NUT = bnd_profileNUT(n_profileNUT,2)
                             END IF
                           END IF
                           IF (tvInflow .AND. t .LE. 6.29_pr) THEN
                             V1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V1
                             V2 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V2
                             !IF( sgsmodel == compressible_SA ) THEN
                             !  NUT = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*NUT
                             !END IF
                           END IF
                           Lu(denshift+i_bnd) = u(denshift+i_bnd) - Rhoin                                     !Dirichlet conditions
                           Lu(velshift(1)+i_bnd) = u(velshift(1)+i_bnd) - Rhoin * V1                          !Dirichlet conditions
                           Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - Rhoin * V2                          !Dirichlet conditions
                           Lu(eshift+i_bnd) = u(eshift+i_bnd) - cv_in(Nspec) * F_compress * Pin / R_in(Nspec) &
                                            - 0.5_pr*Rhoin*(V1**2 + V2**2)                                    !Dirichlet conditions
                           IF( sgsmodel == compressible_SA ) THEN
                             Lu(nlocal*(n_var_MT-1)+i_bnd) = u(nlocal*(n_var_MT-1)+i_bnd) - Rhoin * NUT       !Dirichlet conditions
                           END IF
                           IF (dim .EQ. 3) Lu(velshift(dim)+i_bnd) = u(velshift(dim)+i_bnd)                   !Dirichlet conditions
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
     END IF
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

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
                IF( face(2) == -1  ) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      ! For multi species implementation, will need to average for cv
                      IF (.NOT. adiabaticBtm) & 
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

  END SUBROUTINE user_algebraic_BC



  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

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

    denshift = nlocal*(n_den-1)
    velshift  = nlocal*(n_mom(1:dim)-1)
    eshift    = nlocal*(n_eng-1)

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
     IF(prd(1) .EQ. 0 .AND. hardInflow .AND. inviscidTop) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) == -1 ) THEN  !inflow and viscous wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           Lu_diag(denshift+i_bnd) = 1.0_pr                                     !Dirichlet conditions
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
                IF( face(2) == -1  ) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      IF (.NOT. adiabaticBtm) & 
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

    denshift=nlocal*(n_den-1)
    velshift  = nlocal*(n_mom(1:dim)-1)
    eshift    = nlocal*(n_eng-1)

    !CALL determine_deltamin(nlocal,delta_min)

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
     IF(prd(1) .EQ. 0 .AND. hardInflow .AND. inviscidTop) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) == -1 ) THEN  !inflow and viscous wall points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           rhs(denshift+i_bnd) = 0.0_pr                                     !Dirichlet conditions
                           rhs(eshift+i_bnd) = 0.0_pr                                       !Dirichlet conditions
                      END DO
                   END DO
                END DO
             ELSE IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           rhs(denshift+i_bnd) = 0.0_pr                                     !Dirichlet conditions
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
                IF( face(2) == -1  ) THEN  ! lower wall
                   IF(ie == n_mom(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      IF (.NOT. adiabaticBtm) & 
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
                        rhs(shift+iloc(1:nloc)) = mutil_init                   ! freestream level
                      END IF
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
    USE db_tree
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping, xlocal

    INTEGER :: face_type, wlt_type, k, j, j_df, i, imin
    INTEGER :: i_bnd, i_internal
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    REAL (pr) :: frac, R1, R2, R5, R6
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm, bnd_coords_top
    INTEGER, SAVE :: n_coords_btm = 0
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr, R7=0.0_pr, R8=0.0_pr!, R9=0.0_pr, R10=0.0_pr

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
      nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
      tmp_int = nxyz_j_mx(1)*1/2 !19/32 !dividing point for mesh clustering in x direction, i.e. located at 19/32 (user defined) of the total points in non-adapitve index
      R7 = (R2 - R1)/real(nxyz_j_mx(1),pr)*real((tmp_int-1),pr) + R1
      R8 = 0.7_pr !dividing point's x-coordinate in physical domain, i.e. around the separation region (x=0.7, user defined) of the hump
      !tmp_int = nxyz_j_mx(1)*3/8 !dividing point for mesh clustering in x direction, i.e. located at 3/8 (user defined) of the total points in non-adapitve index
      !R9 = (R2 - R1)/real(nxyz_j_mx(1),pr)*real((tmp_int-1),pr) + R1
      !R10 = 0.0_pr !dividing point's x-coordinate in physical domain, i.e. the leading edge (x=0.0, user defined) of the hump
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
                          !ELSE IF (user_mapping(i_bnd, 1) .GE. R9 .AND. user_mapping(i_bnd, 1) .LT. R7) THEN
                          !  frac = (user_mapping(i_bnd, 1) - R9) / (R7 - R9)
                          !  user_mapping(i_bnd, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
                          !ELSE
                          !  frac = (R9 - user_mapping(i_bnd, 1)) / (R9 - R1)
                          !  user_mapping(i_bnd, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
                          ELSE
                            frac = (R7 - user_mapping(i_bnd, 1)) / (R7 - R1)
                            user_mapping(i_bnd, 1) = R8 - (1.0_pr + TANH(mesh_cluster_param_2 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_2) + 1.0e-10_pr)) * (R8 - R3)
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
                          !ELSE IF (user_mapping(i_bnd, 1) .GE. R9 .AND. user_mapping(i_bnd, 1) .LT. R7) THEN
                          !  frac = (user_mapping(i_bnd, 1) - R9) / (R7 - R9)
                          !  user_mapping(i_bnd, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
                          !ELSE
                          !  frac = (R9 - user_mapping(i_bnd, 1)) / (R9 - R1)
                          !  user_mapping(i_bnd, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
                          ELSE
                            frac = (R7 - user_mapping(i_bnd, 1)) / (R7 - R1)
                            user_mapping(i_bnd, 1) = R8 - (1.0_pr + TANH(mesh_cluster_param_2 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_2) + 1.0e-10_pr)) * (R8 - R3)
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
                          !ELSE IF (user_mapping(i_internal, 1) .GE. R9 .AND. user_mapping(i_internal, 1) .LT. R7) THEN
                          !  frac = (user_mapping(i_internal, 1) - R9) / (R7 - R9)
                          !  user_mapping(i_internal, 1) = (0.5_pr + 0.5_pr * TANH( mesh_cluster_param_2 * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param_2  ) + 1.0e-10_pr )) * (R8 - R10) + R10
                          !ELSE
                          !  frac = (R9 - user_mapping(i_internal, 1)) / (R9 - R1)
                          !  user_mapping(i_internal, 1) = R10 - (1.0_pr + TANH(mesh_cluster_param_3 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_3) + 1.0e-10_pr)) * (R10 - R3)
                          ELSE
                            frac = (R7 - user_mapping(i_internal, 1)) / (R7 - R1)
                            user_mapping(i_internal, 1) = R8 - (1.0_pr + TANH(mesh_cluster_param_2 * (frac - 1.0_pr))/ (TANH(mesh_cluster_param_2) + 1.0e-10_pr)) * (R8 - R3)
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
                      IF (viscousTop) THEN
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

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    INTEGER, PARAMETER :: meth = HIGH_ORDER
    INTEGER :: meth0

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_rhs( user_rhs, u_integrated, meth )

    !IF ( adiabatic ) CALL adiabatic_rhs( user_rhs, u_integrated, meth )

    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs



  FUNCTION user_Drhs (u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs
    INTEGER :: meth0

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs( user_Drhs, u_p, u_prev, meth )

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
    INTEGER :: meth0

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs_diag( user_Drhs_diag, u_prev, meth )

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF

  END FUNCTION user_Drhs_diag

  SUBROUTINE adiabatic_rhs (rhs_loc, u_int_loc, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs_loc
    INTEGER, INTENT(IN) :: meth 

    REAL (pr), DIMENSION (1,nwlt,dim) :: du, d2u
    REAL (pr), DIMENSION (1,nwlt,dim) :: du_q
    REAL (pr), DIMENSION (nwlt) :: F2   ! wall-normal viscous flux relevant to the heat flux from original fields 
    REAL (pr), DIMENSION (nwlt) :: F2_q ! wall-normal viscous flux relevant to the head flux corrected by imposing the adiabatic BC dT/dxi_2 = 0
    !REAL (pr), DIMENSION (nwlt,n_integrated) :: v  ! primitive variables - rho, u_i, p, nu_tilde
    REAL (pr), DIMENSION (nwlt) :: temp  ! temperature 
    REAL (pr), DIMENSION (nwlt,3) :: props

    INTEGER :: face_type, nloc, i
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    F2(:)   = 0.0_pr
    F2_q(:) = 0.0_pr
    props(:,1) = cp_in(Nspec) !cp_Nspec
    props(:,2) = R_in(Nspec) !R_Nspec
    !Viscous flux of the total energy in y diretion relevant to the heat flux
    temp(:) = (u_int_loc(:,n_eng)-0.5_pr*SUM(u_int_loc(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_int_loc(:,n_den))/(props(:,1)/props(:,2)-1.0_pr)/F_compress/R_in(Nspec)/u_int_loc(:,n_den)
    CALL c_diff_fast(temp(:), du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE.)  ! du(1,:,k)=dT/dxi_k
    props(:,2)=kk_in(Nspec)  !kk_Nspec = Re^(-1)*Pra^(-1)*gamma/(gamma-1)
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
      props(:,2) = props(:,2) * calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const ) 
    END IF 
    F2(:)   = F2(:)   - F_compress * props(:,2)*du(1,:,2) ! dT/dxi_2/Re/Pra
    F2_q(:) = F2(:) 

    IF( sgsmodel == compressible_SA ) THEN
      F2(:)   = F2(:) - cp_in(Nspec)*u(:,n_var_MTB)/C9_RANS*F_compress*du(1,:,2) !F_compress*Cp*mu_t/Pr_t*dT/dxi_2
      F2_q(:) = F2(:) 
    END IF

    !Imposing heat flux q_eta = 0 at the bottom wall
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
            IF( face(2) == -1 ) THEN  !no-slip adiabatic wall
                   F2_q(iloc(1:nloc)) = 0.0_pr ! q_eta = 0
            END IF
          END IF
       END IF
    END DO

    CALL c_diff_fast(F2(:), du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE.)  ! du(1,:,k)=dq_eta/dxi_k
    CALL c_diff_fast(F2_q(:), du_q(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE.) !du_q(1,:,k) = dq_eta/dxi_k with adiabatic BC

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
            IF( face(2) == -1 ) THEN  !no-slip adiabatic wall
                   rhs_loc((n_eng-1)*nwlt+iloc(1:nloc)) = rhs_loc((n_eng-1)*nwlt+iloc(1:nloc)) + du(1,iloc(1:nloc),2) - du_q(1,iloc(1:nloc),2)
            END IF
          END IF
       END IF
    END DO

    !rhs_loc((n_eng-1)*nwlt+1:(n_eng-1)*nwlt+nwlt) = rhs_loc((n_eng-1)*nwlt+1:(n_eng-1)*nwlt+nwlt) + du(1,1:nwlt,2) - du_q(1,1:nwlt,2)
  END SUBROUTINE adiabatic_rhs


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
    
    INTEGER :: i,idim

    REAL (pr), DIMENSION(1:nwlt,1:dim) :: x_phys, cyl_norm 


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

    CALL compressible_read_input()
    CALL freund_read_input()  

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    call input_logical ('use_os_ic',use_os_ic,'stop', 'use_os_ic: use Orr-Sommerfeld solution from file for initial condition') 

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')



    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )
    !call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
    call input_real ('height',height,'stop',' height: the height of the top wall')
    call input_real ('Pout',Pout,'stop',' Pout: back pressure at outflow')
     
    ! mesh stretching

    !call input_logical ('mesh_clustering',mesh_clustering,'stop', 'mesh_clustering: Turn clustering optimizations on or off (F - use const aspect ration cylindrical formulation)') 
    call input_real ('mesh_cluster_param_0', mesh_cluster_param_0, 'stop',' mesh_cluster_param_0: Mesh clustering parameter for curvilinear stretching in boundary layers')
    call input_real ('mesh_cluster_param_1', mesh_cluster_param_1, 'stop',' mesh_cluster_param_1: Mesh clustering parameter for curvilinear stretching in x-direction downstream of trailing edge')
    call input_real ('mesh_cluster_param_2', mesh_cluster_param_2, 'stop',' mesh_cluster_param_2: Mesh clustering parameter for curvilinear stretching in x-direction between leading and trailing edges')
    !call input_real ('mesh_cluster_param_3', mesh_cluster_param_3, 'stop',' mesh_cluster_param_3: Mesh clustering parameter for curvilinear stretching in x-direction upstream of leading edge')

    h_phys_opt = 0
    call input_integer ('h_phys_opt',h_phys_opt,'default','h_phys_opt: 0 - get h_phys using curvilinear jacobian; 1 - get h_phys using non-adaptive indices')
 
    init_rans = .FALSE.
    call input_logical ('init_rans',init_rans,'default', 'init_rans: T to initialize RANS variables fields' )

    slipBC= .FALSE.
    call input_logical ('slipBC',slipBC,'default', 'slipBC: T to use slip BC by correcting velocity components, F to use Neumann BC for all variables (particularly for the top wall). All operations in algebraic BC subroutines.' )

    adiabatic = .FALSE.
    call input_logical ('adiabatic',adiabatic,'default', 'adiabatic: T to use adiabatic BC, F to use isothermal BC (particularly for the bottom wall)' )

    clusterInX = .FALSE.
    call input_logical ('clusterInX',clusterInX,'default', 'clusterInX: T to use cluster mesh along X direction' )

    tvInflow = .FALSE.
    call input_logical ('tvInflow',tvInflow,'default', 'tvInflow: T to use time varying inflow profiles' )

    viscousTop = .FALSE.
    call input_logical ('viscousTop',viscousTop,'default', 'viscousTop: T to use no-slip isothermal BC for the top wall. All operations in algebraic BC subroutines.' )

    BL_regime = 0
    call input_integer ('BL_regime',BL_regime,'default','BL_regime: 0 - laminar, 1 - turbulent. Used for calculating adiabatic temperature')
 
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

     pi=4.0_pr*ATAN(1.0_pr)
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)

     IF (transform_dir(1) .EQ. 1) THEN
     xyzlimits(1,1) = -2.0_pr*pi
     xyzlimits(2,1) = 2.0_pr*pi
     END IF

    !variable thresholding
    CALL user_read_input__VT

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
    INTEGER :: j_wall    !minimum j_level at the wall

    REAL (pr) ::  mom_inav, rho_inav
    REAL (pr), DIMENSION(dim)   :: mom_inav_vec
    REAL (pr), DIMENSION(1) :: rho_inav_vec

    REAL (pr) :: y_plus_mx, delta_min, tmp1, tmp2
    REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.

    LOGICAL :: dummy(1:n_var)

    LOGICAL :: test_forcewrite

    INTEGER :: ne_extract
    INTEGER, ALLOCATABLE, DIMENSION(:) :: n_var_extract
    CHARACTER (LEN=15), ALLOCATABLE, DIMENSION(:) :: var_string
    REAL (pr), DIMENSION(nwlt, 1:dim) :: x_phys

    x_phys(:,:) = user_mapping(x, nwlt, t )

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

    IF(flag .EQ. 1) THEN
    !Wall averaging:

    CALL cpu_time(tmp1)
    IF (par_rank.EQ.0) PRINT *,'>>>>>>> CPU time = ', tmp1

    j_wall = j_mn
    IF( dim .EQ. 3) THEN
      IF(additional_planes_active) j_wall = j_additional_planes
    ELSEIF( dim .EQ. 2) THEN
      IF(additional_lines_active) j_wall = j_additional_lines
    END IF

    DO i = 1,dim
       v(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    !IF(MOD(it,21)==0   ) THEN
    IF(.TRUE.   ) THEN
       ! variable viscosity
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
          temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
          ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
          local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
       END IF
       mom_inav        = 0.0_pr
       CALL determine_deltamin(nwlt, delta_min) !assuming delta_min equals to the nearest wall-normal grid spacing for y_plus calc
       IF( par_rank == 0 ) PRINT *, 'delta_min = ', delta_min

       !Bulk averaged values
       rho_m        = SUM(u(:,n_den)*dA)
       volume_total = SUM(dA)
       !vel_bulk     = SUM(SQRT(SUM( u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den)**2.0_pr)*dA)
       !vel_bulk     =  SUM(u(:,n_mom(1))/u(:,n_den)*dA) 
       vel_bulk     =  SUM(u(:,n_mom(1))*dA) !bulk momemtum i.e. bulk mass flux
   
       !PRINT *, 'summing on proc', par_rank
       !sum across processors
       CALL parallel_global_sum(REAL    = rho_m                      )   
       CALL parallel_global_sum(REAL    = volume_total               )   
       CALL parallel_global_sum(REAL    = vel_bulk                   )   


       !Inlet bulk mass flow rate
       IF( dim .EQ. 2 .AND. additional_lines_active) THEN
         CALL integrate_additional_line( mom_inav_vec(1:dim), u(:,n_mom(1:dim)), 1, nwlt, dim )
         mom_inav       = mom_inav_vec(1)/(height - 0.0_pr)
         CALL integrate_additional_line( rho_inav_vec(1), u(:,n_den), 1, nwlt, 1)
         rho_inav       = rho_inav_vec(1)/(height - 0.0_pr)
       ELSE IF (dim .EQ. 3 .AND. additional_planes_active) THEN
         CALL integrate_additional_plane( mom_inav_vec(1:dim), u(:,n_mom(1:dim)), 1, nwlt, dim )
         mom_inav       = mom_inav_vec(1)/(height - 0.0_pr)/(xyzlimits(2,dim) - xyzlimits(1,dim))
         CALL integrate_additional_plane( rho_inav_vec(1), u(:,n_den), 1, nwlt, 1)
         rho_inav       = rho_inav_vec(1)/(height - 0.0_pr)/(xyzlimits(2,dim) - xyzlimits(1,dim))
       END IF

       Re_inav        = Re * mom_inav

       !Bulk Averaging
       rho_m    = rho_m/volume_total
       vel_bulk = vel_bulk/volume_total

 
        !Temporal averaging
       !wall
       !Re_tau_hist(MOD(it,200)+1)     = Re_tau

       !inlet
       Re_inav_hist(MOD(it,200)+1)    = Re_inav
       !bulk
       Re_bulk_hist(MOD(it,200)+1)    = vel_bulk*Re 
       Re_bulk                        = vel_bulk*Re 
       !grav_coeff_hist(MOD(it,20)+1) = !Re_tau_target**2.0_pr/Re**2.0_pr/rho_m/rho_wav !with target of Re_tau = 200
       !grav_coeff_hist(MOD(it,20)+1) = !grav_coeff_hist(MOD(it,20)+1)*(5.0_pr*(Re_tau_target-Re_tau)/Re_tau_target + 1.2_pr) !adaptive forcing to hasten convergence
       !IF(Re_bulk .GT. 2.0_pr*Re) grav_coeff_hist(MOD(it,20)+1) = grav_coeff/2.0_pr  !upper limiter to avoid high Re during transition
       !grav_coeff = SUM(grav_coeff_hist)/20.0_pr
       
       !grav_coeff = grav_coeff + 0.01_pr*grav_coeff*(Re_tau_target-Re_tau)/Re_tau_target

       IF ( dynamic_gravity ) THEN
          !grav_coeff = grav_coeff*(1.0_pr + (1.0 - mom_inav)*0.03_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
          !0.72 * Re_inav = Re_bulk for this case's geometry
          grav_coeff = grav_coeff*(1.0_pr + (0.72_pr - vel_bulk)*0.06_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
          grav_coeff = MIN(0.10_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk
          !grav_coeff = grav_coeff + (1.0 - vel_bulk)*0.001_pr  !Xuan - allow negative grav_coeff to reduce vel_bulk. Ideally resulting in vel_bulk = 1.0
          !grav_coeff = MIN(0.02_pr,MAX(grav_coeff,-0.02_pr)) !Xuan - limiting btw -.02 and .02

          grav_coeff_hist(MOD(it,200)+1) = grav_coeff 
       END IF

       DO i = 1, Nspec
          IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       END DO
  
       !IF (GRAV) gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
       !IF (GRAV) gr_in(1+Nspec:Nspec*2) = 0.05_pr  !laterla forcing to re-energize the boundary layer

       !
       !check control file <run name>.forcewrite in working directory,
       !
       INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

         tmp1 = MINVAL(u(:,n_den))
         tmp2 = MAXVAL(u(:,n_den))
         CALL parallel_global_sum( REALMINVAL = tmp1 )
         CALL parallel_global_sum( REALMAXVAL = tmp2 )

         IF(par_rank == 0 ) THEN 
             PRINT *, '*********************************************************'
             !PRINT *, 'VOLUME        ', volume_total,               'RHO_M           ', rho_m
             PRINT *, 'rho min       ', tmp1,                       'rho max        ', tmp2 
             PRINT *, 'Bulk mass flux', vel_bulk,                   'RHO_M          ', rho_m
             PRINT *, 'Re_m          ', Re_bulk,                    'Re_m (t avg)   ', SUM(Re_bulk_hist)/200.0_pr 
             IF (additional_lines_active .OR. additional_planes_active) THEN
               PRINT *, 'Re_inav       ', Re_inav,                    'Re_inav (t avg)', SUM(Re_inav_hist)/200.0_pr
               !PRINT *, 'Bulk mass flux', mom_inav,                  'Bulk inlet rho', rho_inav
             END IF
             IF (GRAV .AND. dynamic_gravity) THEN
               PRINT '(A, E15.7, A, E15.7)', ' Grav_coeff    ', grav_coeff, '          Grav_coeff (tmp avg)', SUM(grav_coeff_hist)/200.0_pr
             ELSE IF (GRAV .AND. .NOT. dynamic_gravity) THEN
               PRINT '(A, E15.7)',           ' Grav_coeff    ', grav_coeff
             END IF
             PRINT *,'**********************************************************'
            
             IF (additional_lines_active .OR. additional_planes_active) THEN
               IF(header_flag) THEN
                  OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_inlet.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
                  WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
                  !  '%t      Re_bulk             Re_tau           vel_bulk'
                     'VARIABLES = "t", "Re_inav", "mom_inav", "grav_coeff"'
                  WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
                     'ZONE T = "'//TRIM(file_gen)//'"'
                  WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
                     'DT = (DOUBLE DOUBLE DOUBLE DOUBLE)'
                  header_flag = .FALSE.
               END IF 

               OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_inlet.stat', STATUS = 'OLD', form="FORMATTED", POSITION="APPEND")
               WRITE(431,'(4(E20.12))') t, Re_inav, mom_inav, grav_coeff
             END IF
         END IF
    END IF
       Re_bulk    = SUM(Re_bulk_hist   )/200.0_pr
       !Re_tau     = SUM(Re_tau_hist    )/200.0_pr

       IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN 
          CALL u_tau_y_plus_sfield(nwlt, u(:, n_var_cf), u(:, n_var_yPlus)) 
       END IF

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

    CALL compressible_additional_vars( t_local, flag )
    ! Reynolds-averaged variables
    IF ( sgsmodel > sgsmodel_max ) THEN 
       CALL URANS_compressible_additional_vars( t_local, flag )
    END IF

    IF(flag .EQ. 1) THEN
       IF (t  >= twrite .OR. test_forcewrite ) THEN
           !
           ! save Time-Varying grav_coeff
           !
           IF (par_rank.EQ.0 .AND. dynamic_gravity) THEN
              OPEN  (UNIT=430, FILE = TRIM(res_path)//TRIM(file_gen)//'grav_coeff.log', FORM='formatted', STATUS='UNKNOWN',POSITION="APPEND")
              WRITE (430, FMT='(A,I12,A,E14.7)')   'This is the last grav_coeff which was calculated at station number (iwrite)=',iwrite,'.  Grav_coeff=',grav_coeff
              CLOSE (430)
           END IF
                
           !
           ! save friction coefficient Cf
           !
           IF ( sgsmodel > sgsmodel_max .AND. additional_lines_active) THEN 
              ne_extract = 2
              ALLOCATE( n_var_extract(ne_extract), var_string(ne_extract) )
              n_var_extract(1) = n_var_cf
              n_var_extract(2) = n_var_cf_avg
              var_string (1)   = 'Cf'
              var_string (2)   = 'Cf_AVG'

              CALL extract_additional_line( u(:,:), n_var_extract, var_string, 2, nwlt, ne_extract, iwrite ) 
              
              DEALLOCATE( n_var_extract, var_string )
           END IF

       END IF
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
                     IF ( (imin == 1 .AND. dist_pw_btm(imin) .LE. SQRT( SUM(( bnd_coords_btm(imin+1,1:2) - bnd_coords_btm(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr) .OR. &
                          (imin == n_coords_btm .AND. dist_pw_btm(imin) .LE. SQRT( SUM(( bnd_coords_btm(imin-1,1:2) - bnd_coords_btm(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr) .OR. &
                          (imin /= 1 .AND. imin /= n_coords_btm .AND. dist_pw_btm(imin) .LE. SQRT( SUM(( bnd_coords_btm(imin-1,1:2) - bnd_coords_btm(imin+1,1:2) )**2, DIM=1 ) ) * 1.5_pr) &
                        ) THEN !near wall distance correction when the distance to the wall is smaller than 3 times local grid spacing of input bnd_coords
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
                     IF ( (imin == 1 .AND. dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin+1,1:2) - bnd_coords_top(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr) .OR. &
                          (imin == n_coords_top .AND. dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin-1,1:2) - bnd_coords_top(imin,1:2) )**2, DIM=1 ) ) * 3.0_pr) .OR. &
                          (imin /= 1 .AND. imin /= n_coords_top .AND. dist_pw_top(imin) .LE. SQRT( SUM(( bnd_coords_top(imin-1,1:2) - bnd_coords_top(imin+1,1:2) )**2, DIM=1 ) ) * 1.5_pr) &
                        ) THEN !near wall distance correction when the distance to the wall is smaller than 3 times local grid spacing of input bnd_coords
                         normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 0)
                         distance(i_field) = MIN( distance(i_field), ABS(SUM ( normal_dir(1:2)*( x_phys(i_field, 1:2) - bnd_coords_top(imin,1:2) ) )) )
                         !nnw = nnw + 1
                     ELSE
                         distance(i_field) = MIN( distance(i_field), SQRT( dist_pw_top(imin) ) )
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

  SUBROUTINE  user_pre_process
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(nwlt) :: h_phys_max, distance_t, props, psi
    REAL (pr), DIMENSION(1:nwlt,1:dim)       :: h_phys
    INTEGER :: i

    REAL (pr), DIMENSION(nwlt, n_integrated) :: u_aux
    REAL (pr), DIMENSION(nwlt) :: distance
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileU, bnd_profileV, bnd_profileNUTB, bnd_profileNUT
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    LOGICAL, SAVE :: header_flag = .TRUE.

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER              :: j_df, wlt_type, j, k, imin, i_field
    REAL(pr) :: V1, V2, NUT

    CALL compressible_pre_process() 

    !IF(sgsmodel > sgsmodel_max) u(:,n_var_K) = MAX(0.0_pr,u(:,n_var_K))

    IF ( sgsmodel > sgsmodel_max ) THEN 
      IF (user_DDES) THEN
        CALL nearest_wall_dist(nwlt, distance_t)
        !CALL get_local_h_phys (nwlt, h_phys)
        h_phys = 0.0_pr
        CALL determine_h_phys_max(nwlt, h_phys_max)
        CALL cal_fd(nwlt, distance_t, u(:,n_var_MTB), u(:,1:n_integrated),n_integrated, u(:,n_var_fd), props)
        !DO i = 1, nwlt
        !  IF (distance_t(i) .GT. 0.999_pr ) u(i,n_var_fd) = 1.0_pr !force fd = 1 for small fd at y = 0 due to discontinuity of gradU
        !END DO
        !CALL DDES_length_scale(nwlt, u(:,n_var_distw), distance_t, u(:,1:n_integrated),n_integrated, u(:,n_var_fd), h_phys_max, props)
        CALL DDES_length_scale(nwlt, u(:,n_var_distw), distance_t, u(:,1:n_integrated),n_integrated, u(:,n_var_fd), h_phys, h_phys_max, props)
      ELSE IF (user_IDDES) THEN
        CALL nearest_wall_dist(nwlt, distance_t)
        CALL get_local_h_phys (nwlt, h_phys)
        CALL determine_h_phys_max(nwlt, h_phys_max)
        CALL cal_fd_tilde_fe( nwlt, distance_t, u(:,n_var_MTB), u(:,1:n_integrated),n_integrated, h_phys_max, psi, u(:,n_var_fdt), u(:,n_var_fB), u(:,n_var_fd_tilde), u(:,n_var_fe) )
        !DO i = 1, nwlt
        !  IF (distance_t(i) .GT. 0.999_pr ) u(i,n_var_fd_tilde) = 0.0_pr !force fd_tilde= 0 for small fdt at y = 0 due to discontinuity of gradU
        !END DO

        CALL IDDES_length_scale(nwlt, u(:,n_var_distw), distance_t, h_phys, h_phys_max, 2, psi, u(:,n_var_fd_tilde), u(:,n_var_fe))
      ELSE
        CALL nearest_wall_dist(nwlt, u(:,n_var_distw))
      END IF
    END IF

    !Prescribing freund_damping_target fields
    IF (use_freund_damping) THEN
      IF (header_flag) THEN
        IF (prd(1) .EQ. 0) THEN
        !CALL bnd_coords_input(R1, R2, n_profileU, bnd_profileU, 'blasius_solution_u')
        !CALL bnd_coords_input(R1, R2, n_profileV, bnd_profileV, 'blasius_solution_v')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_U')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileV, 'profiles_V')
        IF (sgsmodel == compressible_SA) THEN
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileNUTB,'profiles_nu_t')
          ALLOCATE(bnd_profileNUT(n_profileUV, 2))
          bnd_profileNUT(1,1) = 0.0_pr 
          bnd_profileNUT(1,2) = 0.0_pr 
          DO i=2, n_profileUV
            bnd_profileNUT(i,1) = bnd_profileNUTB(i,1)
            CALL iteration(bnd_profileNUT(i,2), bnd_profileNUTB(i,2), mu_in(Nspec), func, dfunc)
            bnd_profileNUT(i,2) = bnd_profileNUT(i,2) * Rhoin
          END DO
        END IF
        END IF
        header_flag = .FALSE.
      END IF

      ! Velocity profiles consistent with the inflow BC. 
      IF (dim .GE. 2) THEN
       IF (prd(1) .EQ. 0) THEN
          DO j = 1, j_lev
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_field = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                             IF(u(i_field,n_map(2)) .LE. R2) THEN ! within the BL
                               imin = MINLOC(ABS(u(i_field,n_map(2)) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                               V1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileU, u(i_field,n_map(2)))
                               imin = MINLOC(ABS(u(i_field,n_map(2)) - bnd_profileV(1:n_profileUV,1)), DIM = 1)
                               V2 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileV, u(i_field,n_map(2)))
                               IF( sgsmodel == compressible_SA ) THEN
                                 imin = MINLOC(ABS(u(i_field,n_map(2)) - bnd_profileNUT(1:n_profileUV,1)), DIM = 1)
                                 NUT = interpolate_bnd_coords(imin, n_profileUV, bnd_profileNUT, u(i_field,n_map(2)))
                               END IF
                             ELSE !outside the BL
                               V1 = bnd_profileU(n_profileUV,2)
                               V2 = bnd_profileV(n_profileUV,2)
                               IF( sgsmodel == compressible_SA ) THEN
                                 NUT = bnd_profileNUT(n_profileUV,2)
                               END IF
                             END IF
                             IF (tvInflow .AND. t.LE. 6.29_pr) THEN
                               V1 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V1
                               V2 = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*V2
                               !IF( sgsmodel == compressible_SA ) THEN
                               !  NUT = (0.5_pr + 0.5_pr * TANH( 3.0_pr * ( (t - 0.0_pr ) / (6.29_pr - 0.0_pr) - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.0_pr  ) + 1.0e-10_pr ))*NUT
                               !END IF
                             END IF
                             u_aux(i_field,n_mom(1)) = Rhoin * V1
                             u_aux(i_field,n_mom(2)) = Rhoin * V2 
                             IF( sgsmodel == compressible_SA ) THEN
                               u_aux(i_field,n_var_MT) = Rhoin * NUT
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

      IF( ALLOCATED(freund_damping_target) ) DEALLOCATE( freund_damping_target )
      ALLOCATE( freund_damping_target(nwlt,1:2,1:dim,1:n_integrated) )
      freund_damping_target = 0.0_pr 

      !inflow target fields
      freund_damping_target(1:nwlt,1,1,n_den)    = 1.0_pr 
      freund_damping_target(1:nwlt,1,1,n_mom(:)) = u_aux(1:nwlt,n_mom(:))
      freund_damping_target(1:nwlt,1,1,n_eng)    = 0.5_pr*SUM(freund_damping_target(1:nwlt,1,1,n_mom(1:dim))**2.0_pr, DIM=2)/freund_damping_target(1:nwlt,1,1,n_den) &
                                                  + cv_in(Nspec) * F_compress * Pin / R_in(Nspec)
      !outflow target fields
      !freund_damping_target(1:nwlt,2,1,n_den)    = 1.0_pr 
      !freund_damping_target(1:nwlt,2,1,n_mom(:)) = u_aux(1:nwlt,n_mom(:))
      freund_damping_target(1:nwlt,2,1,n_eng)    = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                  + cv_in(Nspec) * F_compress * Pout / R_in(Nspec)
      !top wall target fields
      freund_damping_target(1:nwlt,2,2,n_den)    = 1.0_pr 

      ! URANS variables
      !IF ( sgsmodel > sgsmodel_max ) THEN
      !IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      !  freund_damping_target(1:2,1:dim,n_var_K) = Ksgs_init
      !  freund_damping_target(1:2,1:dim,n_var_W) = Kdiss_init
      !ELSEIF ( sgsmodel == compressible_SA ) THEN
      IF ( sgsmodel == compressible_SA ) THEN
        freund_damping_target(1:nwlt,1,1,n_var_MT) = u_aux(1:nwlt, n_var_MT) !mutil_init
        !freund_damping_target(1:nwlt,2,1,n_var_MT) = u_aux(1:nwlt, n_var_MT) !mutil_init
      END IF

    END IF


  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

    INTEGER :: face_type
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face

    INTEGER :: wlt_type, i, j, k, j_df, imin, i_bnd
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_top
    INTEGER, SAVE :: n_coords_top = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    REAL (pr) :: floor, tmp
        
    floor = 1.0e-12_pr

    !correct the velocity components as no-penetration velocity
    IF (dim .GE. 2) THEN
     IF(inviscidTop) THEN

       IF (header_flag) THEN
         CALL bnd_coords_input(R1, R2, n_coords_top, bnd_coords_top, 'bnd_coords_top')
         header_flag = .FALSE.
       END IF

       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN                                 !top wall (slip BC) except the inflow points
             IF( face(2) == 1 ) THEN                                 !top wall (slip BC) 
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           normal_dir = 0.0_pr
                           tang_dir = 0.0_pr
                           imin = MINLOC(ABS(u(i_bnd,n_map(1)) - bnd_coords_top(1:n_coords_top,1)), DIM = 1)
                           normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_top, bnd_coords_top, 1)
                           tang_dir(1) = - normal_dir(2)
                           tang_dir(2) = normal_dir(1)

                           u(i_bnd,n_mom(2)) = u(i_bnd,n_mom(1))*tang_dir(2)/SIGN(MAX(floor,ABS(tang_dir(1))),tang_dir(1)) ! Dirichlet conditions
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
     END IF
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

    CALL compressible_post_process() 

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN 
      IF (user_DDES)  CALL user_post_process__VT(n_var_fd)             ! Cf: OPTIONAL
      IF (user_IDDES) CALL user_post_process__VT(n_var_fd_tilde)             ! Cf: OPTIONAL
    END IF

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 


  END SUBROUTINE user_post_process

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

    REAL (pr) :: da_line, h_phys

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
            h_phys = 0.0_pr
            DO idim = 1,dim 
              !h_phys = h_phys + curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))* curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))
              h_phys = h_phys + du(idim,inwlt(1),dir_lines(i_line)) * du(idim,inwlt(1),dir_lines(i_line)) 
            END DO
            da_line = SQRT(h_phys) * h(j_line_loc,dir_lines(i_line)) 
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

  SUBROUTINE get_local_h_phys(nlocal, h_phys)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER              :: i, ii, k, j, j_df, wlt_type, face_type, idim, iidim, imin
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    
    INTEGER, DIMENSION (dim,3)   :: ixyz ! ixyz(idim,2) and ixyz(idim, 3) are the left and right active point indices to a point with indices ixyz(idim, 1) in direction idim
    REAL (pr), DIMENSION (dim,3)   :: xx_phys !xx_phys(idim,2) and xx_phys(idim,3) are the left and right active points to xx_phys(idim,1) in direction idim
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys, h_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    REAL (pr) :: frac, R1, R2, R5, R6
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords
    INTEGER, SAVE :: n_coords = 0
    REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr

    REAL (pr) :: btm_local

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
    INTEGER :: i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    REAL (pr), DIMENSION(nlocal,dim) :: v
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: h_phys 
    REAL (pr), DIMENSION(nlocal) :: cf, y_plus

    REAL (pr) :: y_plus_mx, y_plus_mn, y_plus_sum, delta_min, tmp1, tmp2

    REAL (pr), DIMENSION(nlocal,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nlocal)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm
    INTEGER, SAVE :: n_coords_btm = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    REAL (pr), DIMENSION(nlocal, 1:dim) :: x_phys

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    LOGICAL, SAVE :: forcewrite_flag = .TRUE.

    x_phys(:,:) = user_mapping(x, nlocal, t )

    IF (header_flag) THEN
      CALL bnd_coords_input(R1, R2, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
      header_flag = .FALSE.
    END IF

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

    !CALL determine_deltamin(nlocal, delta_min) !assuming delta_min equals to the nearest wall-normal grid spacing for y_plus calc
    CALL get_local_h_phys(nlocal, h_phys)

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
                         imin = MINLOC(ABS(x_phys(i_bnd,1) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
                         normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0)
                         tang_dir(1) = normal_dir(2)
                         tang_dir(2) = - normal_dir(1)

                         tmp1 = u(i_bnd, n_den) * Re
                         tmp2 = 0.0_pr
                         DO ii=1,dim
                             tmp2 = tmp2 + SUM (S_ij(i_bnd,ij2k(ii,1:dim))*normal_dir(1:dim), DIM=1 ) * tang_dir(ii)
                         END DO

                         cf(i_bnd) = 2.0_pr*tmp2/Re ! tmp2 < 0 for separation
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
    CALL parallel_global_sum( REALMAXVAL = y_plus_mx )
    IF(par_rank .EQ. 0) PRINT *, 'y_plus_mx from y_plus wall surface field(s): ', y_plus_mx
    CALL parallel_global_sum( REALMINVAL = y_plus_mn )
    IF(par_rank .EQ. 0) PRINT *, 'y_plus_mn from y_plus wall surface field(s): ', y_plus_mn

    CALL parallel_global_sum( REALMINVAL = delta_min )
    IF(par_rank .EQ. 0) PRINT *, 'delta_min by first grid spacing from the boundary: ', delta_min

!    IF (y_plus_mx .GT. 1.5_pr .AND. forcewrite_flag) THEN
!      OPEN (unit = 631, file = TRIM(file_gen)//'forcewrite', status = 'unknown')
!      forcewrite_flag = .FALSE.
!    END IF

  END SUBROUTINE u_tau_y_plus_sfield

  ! calculate maximum delta of local grid points
  SUBROUTINE determine_h_phys_max (nlocal, h_phys_max)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr)            :: h_phys_max_max, h_phys_max_min
    
    REAL (pr), DIMENSION(1:nlocal)       :: h_phys_max
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: h_phys

    CALL get_local_h_phys (nlocal, h_phys)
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
    
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: h_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    !CALL get_all_local_h (h_arr)
    CALL get_local_h_phys (nlocal, h_phys)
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
    CALL parallel_global_sum( REALMINVAL=deltamin )
    
  END SUBROUTINE determine_deltamin

  ! Calculates a positive support function [0,1] for the buffer zone on a domain boundary
  FUNCTION calc_boundary_support( minmax, direction, nlocal )
    USE sizes 
    USE util_vars 
    USE wlt_vars 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: direction, minmax, nlocal  ! The coordinate boundary specified by the coordinate direction (1-dim) and the min/max (1 or 2)
    REAL (pr), DIMENSION(nlocal) :: calc_boundary_support
    REAL (pr), DIMENSION(nlocal) :: distance 

    !IF( zone_thickness(minmax,direction) .GT. 1.0e-10_pr ) THEN ! check if zone is active
    IF( ABS(zone_thickness(minmax,direction)) .GT. 1.0e-10_pr ) THEN ! check if zone is active
      distance(:) = ABS( ( xyzlimits(minmax,direction) - x(:,direction) ) / zone_thickness(minmax,direction) / 15.0_pr )  ! distance from the boundary edge, normalized and unsigned

      WHERE( distance(:) .LE. 1.0_pr )
        calc_boundary_support(:) = distance(:) * distance(:) * ( 2.0_pr * distance(:) - 3.0_pr ) + 1.0_pr 
      ELSEWHERE
        calc_boundary_support(:) = 0.0_pr
      END WHERE
    ELSE
      calc_boundary_support(:) = 0.0_pr
    END IF

  END FUNCTION calc_boundary_support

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
