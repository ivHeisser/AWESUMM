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
  USE compressible_mean_vars
  USE sgs_compressible
  USE wmles_compressible
  USE freundBC 
  USE synthetic_turb_generator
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
  LOGICAL :: use_smooth_noise_ic
  REAL (pr) :: Tu, amp_noise, loc_noise

  !REAL (pr) :: porosity
  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity
  !REAL (pr), DIMENSION(200) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target, vel_bulk_target                                                !spatio-temporal averaged values
  LOGICAL :: target_Rt, target_Rb  !flags for two types of dynamic_grav, based on either target bulk or target wall Reynolds number. 
  REAL (pr) :: vel_bulk_adj

  !LOGICAL :: mesh_clustering
  REAL (pr) :: mesh_cluster_param 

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

  LOGICAL :: use_spalding_ic
  REAL (pr), PARAMETER :: kappa = 0.41_pr
  REAL (pr), PARAMETER :: b = 5.1_pr
  REAL (pr), PARAMETER :: u_plus_mx = 17.0_pr !18.0_pr   !This value is a initial guess. Ideal value should give desired bulk mass flow

  REAL (pr) :: a = kappa*b

  LOGICAL :: init_user, stats_grids_levels, user_debug, stats_post_process
  LOGICAL, PRIVATE :: init_user_restart, init_user_resoutlet
  INTEGER, PRIVATE :: init_user_restype
  REAL (pr), PRIVATE :: frozen_param
  REAL (pr), DIMENSION(:), ALLOCATABLE, PRIVATE :: x_frozen_zone_restart

  LOGICAL :: hardInflow

  INTEGER :: iy_cls ! y index (at level j_mx) of the points closest to the el points 

  LOGICAL :: restart_avg !flag to restart averaging for the following quantities
  !temporal average quantities
  REAL (pr) :: Re_taum_avg,     & ! Re_tau averaged over both walls and time
               Bq_wav_avg,      & ! Bq (heat flux coeff) averaged over both walls and time
               Re_bulk_avg,     & ! Re_bulk averaged over time
               grav_coeff_avg,  & ! grav_coeff averaged over time
               Re_tau_avg(1:2), & ! Re_tau averaged over each wall and time
               u_tau_avg(1:2)     ! u_tau averaged over each wall and time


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
       PRINT * ,'CASE: channel_isothermal_WMLES' 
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

    CALL setup_mapping() 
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
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       n_var_hyper(n_den) = .TRUE.
       n_var_hyper(n_mom(1:dim)) = .TRUE.
       !n_var_hyper(n_eng) = .TRUE.
       IF ( n_prs .GT. 0) n_var_hyper(n_prs) = .TRUE.  ! Then the pressure is being tracked and saved
       !IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(n_den) = .TRUE.
!       n_var_hyper_active(n_eng) = .TRUE.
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
    INTEGER :: i, j, idim, l, ie, ii, k, io, proc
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

    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    INTEGER :: n_cycles, shift
    REAL (pr) :: phase_loc, alpha
    !REAL (pr), DIMENSION(18) :: fourier_coeffs 
    REAL (pr), DIMENSION(84) :: cheb_coeffs 
    REAL (pr), DIMENSION(nlocal) :: signal, d_signal

    REAL (pr), DIMENSION(nlocal,dim) :: u_min, u_max

    !REAL (pr), PARAMETER :: PI = 3.141592653589793_pr
    REAL (pr), DIMENSION(nlocal) :: temp, local_sutherland, pres
    REAL (pr), DIMENSION(nlocal) :: temp_avg, temp_flt, den_avg, den_flt
    REAL (pr), DIMENSION(nlocal,dim) :: vel_avg, vel_flt

    LOGICAL, SAVE :: init_flag = .TRUE.

    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: xx_phys ! 2D external coords w/ number of grid points equals to nxyz(1:2) at j_mx. 
    INTEGER, SAVE :: nxyz_j_mx(1:2)
    INTEGER :: nxyz0(1:2), ixyz(dim), step, inwlt(1), n_int_soln

    REAL (pr) :: x_frozen_zone_vec(1:2)
    REAL (pr), DIMENSION (nlocal,ne_local):: u_aux
    REAL (pr), DIMENSION(nwlt) :: pres_aux
    REAL (pr), DIMENSION(nwlt,dim) :: velo

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif
    REAL (pr) :: volume_total, vel_bulk

       volume_total = SUM(dA)
       CALL parallel_global_sum(REAL    = volume_total               )   
       IF(par_rank .EQ. 0) PRINT *, 'INITIAL CONDITIONS VOLUME: ', volume_total

    x_phys(:,:) = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       tmp1 = MINVAL(x_phys(:,idim))
       CALL parallel_global_sum( REALMINVAL = tmp1)
       IF(par_rank .EQ. 0) WRITE(*,'(A, 1x, I8, 1x, es15.7)') 'x_phys min in initialization', idim, tmp1
       tmp1 = MAXVAL(x_phys(:,idim))
       CALL parallel_global_sum( REALMAXVAL = tmp1)
       IF(par_rank .EQ. 0) WRITE(*,'(A, 1x, I8, 1x, es15.7)') 'x_phys max in initialization', idim, tmp1
    END DO

  IF (IC_restart_mode > 0 ) THEN !in the case of restart

     IF ( use_smooth_noise_ic ) THEN
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 233, DEFINE_Y = loc_noise )
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 3389, DEFINE_Y = -loc_noise )
     IF( dim .EQ. 3 ) THEN
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, amp_noise, 3987983, DEFINE_Y = loc_noise )
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, amp_noise, 9234, DEFINE_Y = -loc_noise )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 423, DEFINE_Z = 1.0_pr )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 42673, DEFINE_Z = -1.0_pr )
     END IF
     END IF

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

     IF (saveReyAvgInt .AND. saveReyAvgFlt) THEN

     !< rho >_old, (u_i)"_old, {T}_old, T"_old
     den_avg(:) = u(:,n_den_avg)
     DO idim = 1,dim
     vel_avg(:,idim) = u(:,n_mom_avg(idim))/u(:,n_den_avg)
     vel_flt(:,idim) = u(:,n_mom(idim))/u(:,n_den) - vel_avg(:,idim)
     END DO
     temp_avg(:) = ( u(:,n_eng_avg)-0.5_pr*SUM(u(:,n_mom_avg(1:dim))*u(:,n_mom_avg(1:dim)),DIM=2)/u(:,n_den_avg)) /cv_in(Nspec) * gamm(1)*1.5_pr**2 / u(:,n_den_avg) !mean temperature
     temp_flt(:) = u(:,n_temp) - temp_avg(:)
     CALL print_extrema(temp_flt(:), nlocal, ' temp_flt ')

     !new average variables from RANS
     DO proc = par_rank, par_rank !0, par_size-1
        DO j = 1, j_mx
           DO face_type = 0, 3**dim - 1
              DO wlt_type = MIN(j-1,1),2**dim-1
                 CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                 IF(ii > 0) THEN

                    DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                       CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den_avg)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom_avg(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom_avg(3))   = 0.0_pr 
                       u(i,n_eng_avg)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                       c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                       i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den_avg)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom_avg(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom_avg(3))   = 0.0_pr 
                       u(i,n_eng_avg)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       CALL DB_get_next_type_level_node (c_pointer)
#endif
                    END DO

                 END IF
              END DO
           END DO
        END DO
     END DO

     DO idim = 1,dim
     vel_avg(:,idim) = u(:,n_mom_avg(idim))/u(:,n_den_avg)
     END DO
     u(:,n_temp_avg) = ( u(:,n_eng_avg)-0.5_pr*SUM(u(:,n_mom_avg(1:dim))*u(:,n_mom_avg(1:dim)),DIM=2)/u(:,n_den_avg)) /cv_in(Nspec) / F_compress / u(:,n_den_avg) !mean temperature

     !Morkovin's scaling (Note: only for outer layer wall-normal scale, because
     !innter layer scale, i.e. y+ is not local for mapping and rescaling)
     !sqrt(rho_avg/rho_wall)/u_tau*(u_i)' = const.
     DO idim = 1,dim
     vel_flt(:,idim) = sqrt(den_avg(:)/1.36_pr)/0.052_pr*vel_flt(:,idim) / (sqrt(u(:,n_den_avg)/2.42_pr)/0.0379_pr)
     END DO

     !strong Reynolds analogy
     !WHERE(ABS(u(:,n_map(2))) > 0.8_pr) ! near walls
     !temp_flt(:)      = temp_flt(:)
     !ELSEWHERE
     !temp_flt(:)      = -0.8_pr*(gamm(1)-1.0_pr)*Ma**2*vel_flt(:,1)/vel_avg(:,1)*u(:,n_temp_avg) !T" = -b*(gamma-1)*M^2*((u_i)"/{u_i})*{T}
     !END WHERE
     !temp(:)          = MAX(0.5_pr, u(:,n_temp_avg)+temp_flt(:))
     !temp_flt(:)      = temp(:) - u(:,n_temp_avg)
     !den_flt(:)       = -temp_flt(:)/u(:,n_temp_avg)*u(:,n_den_avg)

     temp(:)          = u(:,n_temp_avg)+temp_flt(:)
     den_flt(:)       = -temp_flt(:)/u(:,n_temp_avg)*u(:,n_den_avg)
     u(:,n_den)       = u(:,n_den_avg) + den_flt(:)
     DO idim = 1,dim
     u(:,n_mom(idim)) = u(:,n_den)*( vel_avg(:,idim) + vel_flt(:,idim))
     END DO
     u(:,n_eng)       = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * temp(:)
     !u(:,n_var_MT)    = u(:,n_var_MT)*0.5_pr ! reduce mutil that is from IC of a low Re case

     !u(:,n_den) = u(:,n_den_avg)
     !u(:,n_mom(1:dim)) = u(:,n_mom_avg(1:dim)) + u(:,n_mom_flt(1:dim))
     !u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * u(:,n_temp_avg)
     !u(:,n_var_MT) = u(:,n_var_MT)*0.2_pr ! reduce mutil that is from IC of a low Re case

     ELSE

     CALL error('Mean and fluctuating variables are required for this intialization')

     END IF ! saveReyAvgInt

     init_flag = .FALSE.
     END IF ! init_flag
   END IF !init_user

   IF (init_user_restart) THEN
     CALL inflow_aux_fields(u_aux(:,:), x_phys(:,2), nlocal, ne_local, j_lev)

     IF(init_user_restype == 1) THEN !modify conservative variables

      x_frozen_zone_vec(1:2) = x_frozen_zone_restart(1:2)
      u(:,n_den)    = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_den) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_den)
      DO i=1,dim
      u(:,n_mom(i)) = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_mom(i)) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_mom(i))
      END DO
      u(:,n_eng)    = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_eng) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_eng)

     ELSE IF(init_user_restype == 2) THEN !modify density and pressure and maintain velocity

      DO i =1,dim
        velo(:,i) = u(:,n_mom(i))/u(:,n_den)
      END DO
      pres(:)     = calc_pressure(u(1:nlocal, 1:ne_local), nlocal, ne_local)
      pres_aux(:) = calc_pressure(u_aux(1:nlocal, 1:ne_local), nlocal, ne_local)

      x_frozen_zone_vec(1:2) = x_frozen_zone_restart(1:2)
      u(:,n_den)    = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_den) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_den)
      pres(:) = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*pres_aux(:) &
              + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*pres(:)


      !!Bulk Averaging
      !vel_bulk     =  SUM(u(:,n_mom(1))*dA) !bulk momemtum i.e. bulk mass flux
      !CALL parallel_global_sum(REAL    = vel_bulk                   )   
      !vel_bulk = vel_bulk/volume_total

     !u(:,n_mom(1)) = velo(:,1)*u(:,n_den)/vel_bulk ! keep bulk velocity
      u(:,n_mom(1)) = velo(:,1)*u(:,n_den)/vel_bulk_adj ! adjust bulk velocity for targeting Re_tau
      DO i=2,dim
        u(:,n_mom(i)) = velo(:,i)*u(:,n_den)
      END DO
      u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)

     ELSE IF(init_user_restype == 3) THEN !modify density and pressure and maintain velocity fluctuation

      !velo. fluct. approximation
      DO i =1,dim
        velo(:,i) = (u(:,n_mom_flt(i)) - u(:,n_den_flt)*u(:,n_mom_avg(i))/u(:,n_den_avg))/u(:,n_den_avg)
      END DO
      pres(:)     = calc_pressure(u(1:nlocal, 1:ne_local), nlocal, ne_local)
      pres_aux(:) = calc_pressure(u_aux(1:nlocal, 1:ne_local), nlocal, ne_local)

      x_frozen_zone_vec(1:2) = x_frozen_zone_restart(1:2)
      u(:,n_den)    = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_den) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_den)
      pres(:) = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*pres_aux(:) &
              + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*pres(:)


      DO i=1,dim
        u(:,n_mom(i)) = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*( u_aux(:,n_mom(i))/u_aux(:,n_den) + velo(:,i) )*u_aux(:,n_den) &
                      + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_mom(i))
      END DO
      u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)

     END IF !init_user_restype

     IF(init_user_resoutlet) THEN
      x_frozen_zone_vec(1) = x_frozen_zone_restart(3)
      x_frozen_zone_vec(2) = 5e+05_pr
      frozen_param = 0.1_pr
      u(:,n_den)    = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_den) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_den)
      DO i=1,dim
      u(:,n_mom(i)) = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_mom(i)) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_mom(i))
      END DO
      u(:,n_eng)    = set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param)*u_aux(:,n_eng) &
                    + (1.0_pr-set_frozen_zone_1D_phys(nlocal, x_phys(:,1), x_frozen_zone_vec(1:2), frozen_param))*u(:,n_eng)
     END IF
   END IF ! init_user_restart

   !CALL print_extrema(u(:,n_den), nlocal, ' rho ')
   !temp(:) = ( u(:,n_eng)-0.5_pr*SUM(u(:,n_mom(1:dim))*u(:,n_mom(1:dim)),DIM=2)/u(:,n_den)) /cv_in(Nspec) / F_compress / u(:,n_den) !mean temperature

   !      tmp1 = MINVAL(temp(:)); tmp1_old = tmp1
   !      tmp2 = MAXVAL(temp(:)); tmp2_old = tmp2
   !      CALL parallel_global_sum( REALMINVAL = tmp1 )
   !      CALL parallel_global_sum( REALMAXVAL = tmp2 )

   !      IF (tmp1_old == tmp1) THEN
   !        i = MINLOC( temp(:), DIM=1)
   !        WRITE(*, '(1X, 1A, E12.4, 1A, 3(E12.4))'), 'temp min =', tmp1, ' at', u(i, n_map(1:dim))
   !      END IF

   !      IF (tmp2_old == tmp2) THEN
   !        i = MAXLOC( temp(:), DIM=1)
   !        WRITE(*, '(1X, 1A, E12.4, 1A, 3(E12.4))'), 'temp max =', tmp2, ' at', u(i, n_map(1:dim))
   !      END IF

   !u(:,n_eng)       = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * MAX(0.5_pr, temp(:))

  ELSE IF (IC_restart_mode .EQ. 0) THEN

   IF (init_user) THEN

!     IF (dim .EQ. 3) THEN
!       n_int_soln = n_integrated - 1
!     ELSE IF (dim .EQ. 2) THEN
!       n_int_soln = n_integrated
!     END IF
!
!     IF (init_flag) THEN
!        nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
!        ALLOCATE(xx_phys((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)),n_int_soln))
!        xx_phys=0.0_pr
!
!        IF (par_rank .EQ. 0) THEN 
!           OPEN(537, FILE='solutions_2d.dat', STATUS='OLD', FORM='UNFORMATTED', READONLY, POSITION='REWIND', IOSTAT=io)
!           IF (io /= 0) THEN
!              print *, 'io = ', io
!              CALL error( 'Error occurs when opening coords_2d.dat' ) 
!           END IF
!           READ(537) nxyz0(1:2)
!           print *, 'Reading 2D solutions ...'
!           print *, 'nxyz0(1:2): ', nxyz0(1:2), 'nxyz(1:2)+1-prd(1:2) at j_mx: ', nxyz_j_mx(1:2)+1-prd(1:2)
!           IF (nxyz0(1)/=(nxyz_j_mx(1)+1-prd(1)) .OR. nxyz0(2)/=(nxyz_j_mx(2)+1-prd(2))) &
!                 CALL error( 'Number of external grid points should be consistent with nxyz(j_mx).' )
!
!           DO ie = 1,n_int_soln
!             READ(537)((xx_phys(i+(nxyz_j_mx(1)+1-prd(1))*(j-1),ie),i=1,(nxyz_j_mx(1)+1-prd(1))),j=1,(nxyz_j_mx(2)+1-prd(2)))
!           END DO
!           CLOSE(537, STATUS='KEEP')
!
!        END IF
!        DO ie = 1,n_int_soln
!          CALL parallel_vector_sum( REAL = xx_phys(1:((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2))),ie), LENGTH = (nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)) )
!        END DO
!        init_flag = .FALSE.
!     END IF !init_flag
!
!     DO proc = par_rank, par_rank !0, par_size-1
!        DO j = 1, j_mx
!           DO face_type = 0, 3**dim - 1
!              DO wlt_type = MIN(j-1,1),2**dim-1
!                 CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
!                 IF(ii > 0) THEN
!
!                    DO WHILE (is_ok(c_pointer))
!#ifdef TREE_NODE_POINTER_STYLE_C
!                       CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
!                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
!                       u(i,n_den)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
!                       u(i,n_mom(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
!                       IF (dim .EQ. 3) u(i,n_mom(3))   = 0.0_pr 
!                       u(i,n_eng)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
!                       CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
!                       c_pointer = c_pointer1
!#elif defined TREE_NODE_POINTER_STYLE_F
!                       i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
!                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
!                       u(i,n_den)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
!                       u(i,n_mom(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
!                       IF (dim .EQ. 3) u(i,n_mom(3))   = 0.0_pr 
!                       u(i,n_eng)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
!                       CALL DB_get_next_type_level_node (c_pointer)
!#endif
!                    END DO
!
!                 END IF
!              END DO
!           END DO
!        END DO
!     END DO

     CALL inflow_aux_fields(u(:,:), x_phys(:,2), nlocal, ne_local, j_lev)

   ELSE ! init_user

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


     IF ( use_os_ic ) THEN
        !******** Orr - Sommerfeld Solution from fourier modes *************

        !!DO k = 1,2049
        !!   READ(20,'(E12.5)') eigenfcn_real(k) 
        !!END DO
        !!DO k = 1,2049
        !!   READ(20,'(E12.5)') eigenfcn_imag(k) 
        !!END DO


        !! eigenfunction indice, valid on all j_level <= j_mx (where ny = 2049 at j_mx), ERIC: needs to be reconciled as a more general expression, rather than point-by-point lookup
        !!iy_loc = INT((x(:,2)-xyzlimits(1,2))/(xyzlimits(2,2)-xyzlimits(1,2))*2048.0_pr) + 1  


        !!u_pert(:) = eigenfcn_real(iy_loc)*COS(-x(:,1)) - eigenfcn_imag(iy_loc)*SIN(-x(:,1))
        !!CALL c_diff_fast(u_pert(:), du(:,:,:), d2u(:,:,:), j_lev, nlocal, 1, 10, 1, 1, 1)
        !!u(:,n_mom(1)) = u(:,n_mom(1)) + 0.085_pr*du(1,:,2)    ! %8.5 turbulence level
        !!u(:,n_mom(2)) = 0.085_pr*eigenfcn_real(iy_loc)*SIN(-x(:,1)) + 0.085_pr*eigenfcn_imag(iy_loc)*COS(-x(:,1))
        !n_cycles = 0
        !IF ( par_rank .EQ. 0 ) THEN 
        !   OPEN (20, FILE='SPECTRA_OS_eigenfunction_R3000.dat', STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
        !   READ(20,'(I20)') n_cycles
        !END IF
        !CALL parallel_global_sum( INTEGER = n_cycles )
        !!PRINT *, 'cycles', n_cycles
        !d_signal(:) = 0.0_pr
        !! Real Part
        !DO i = 0,n_cycles - 1
        !        fourier_coeffs(:) = 0.0_pr
        !        IF ( par_rank .EQ. 0 ) READ(20,'(18(E20.12))') fourier_coeffs(:)
        !        CALL parallel_vector_sum( REAL = fourier_coeffs(1:18), LENGTH = 18 )
        !        phase_loc = fourier_coeffs(18);
        !        signal(:) = 0.0_pr
        !        signal = signal + fourier_coeffs(1);
        !        !PRINT *, 'a_0', fourier_coeffs(1);
        !        DO j = 1,8
        !                signal   = signal   + fourier_coeffs( 2 * j     )                 * COS( j * phase_loc * x_phys(:,2));
        !                d_signal = d_signal - fourier_coeffs( 2 * j     ) * j * phase_loc * SIN( j * phase_loc * x_phys(:,2)) * COS(- x_phys(:,1)); 
        !                signal   = signal   + fourier_coeffs( 2 * j + 1 )                 * SIN( j * phase_loc * x_phys(:,2));
        !                d_signal = d_signal + fourier_coeffs( 2 * j + 1 ) * j * phase_loc * COS( j * phase_loc * x_phys(:,2)) * COS(- x_phys(:,1));
        !        END DO
        !        u(:,n_mom(2)) = u(:,n_mom(2)) + 0.02_pr*signal(:)*SIN(- x_phys(:,1)) 
        !END DO
        !! Imaginary Part
        !DO i = 0,n_cycles - 1
        !        fourier_coeffs(:) = 0.0_pr
        !        IF ( par_rank .EQ. 0 ) READ(20,'(18(E20.12))') fourier_coeffs(:)
        !        CALL parallel_vector_sum( REAL = fourier_coeffs(1:18), LENGTH = 18 )
        !        phase_loc = fourier_coeffs(18);
        !        signal(:) = 0.0_pr
        !        signal = signal + fourier_coeffs(1);
        !        !PRINT *, 'a_0', fourier_coeffs(1);
        !        DO j = 1,8
        !                signal   = signal   + fourier_coeffs( 2 * j     )                 * COS( j * phase_loc * x_phys(:,2));
        !                d_signal = d_signal - fourier_coeffs( 2 * j     ) * j * phase_loc * SIN( j * phase_loc * x_phys(:,2)) * ( -1.0_pr )*SIN(- x_phys(:,1)); 
        !                signal   = signal   + fourier_coeffs( 2 * j + 1 )                 * SIN( j * phase_loc * x_phys(:,2));
        !                d_signal = d_signal + fourier_coeffs( 2 * j + 1 ) * j * phase_loc * COS( j * phase_loc * x_phys(:,2)) * ( -1.0_pr )*SIN(- x_phys(:,1)); 
        !        END DO
        !        u(:,n_mom(2)) = u(:,n_mom(2)) + 0.02_pr*signal(:)*COS(- x_phys(:,1))
        !END DO
        !u(:,n_mom(1)) = u(:,n_mom(1)) + 0.02_pr * d_signal(:)    ! %8.5 turbulence level
        !IF( par_rank .EQ. 0 )CLOSE(20)

        !******** Orr - Sommerfeld Solution from chebyshev expansion *************
        !Re = 58,500 is 1.5 times as large as the bulk flow Re of a channel flow with a laminar velocity profile.
        !This is because the dimensionless Orr-Sommerfeld equation uses U_max as the reference velocity, which is 1.5*U_bulk as in the laminar profile.
        !Re = 39,000 is the used bulk flow Re as an estimation for Re_tau = 2000.
        n_cycles = 0
        IF ( par_rank .EQ. 0 ) THEN 
           OPEN (20, FILE='eig_chebcoeffs_Re58500_alpha0p25.dat', STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
           READ(20,'(I20)') n_cycles
           READ(20,*) alpha 
        END IF
        CALL parallel_global_sum( INTEGER = n_cycles )
        !PRINT *, 'cycles', n_cycles
        d_signal(:) = 0.0_pr
        ! Real Part
        DO i = 0,n_cycles - 1
                cheb_coeffs(:) = 0.0
                IF ( par_rank .EQ. 0 ) THEN 
                   DO j = 1,12
                     shift = (j-1)*7
                     READ(20,*) cheb_coeffs(shift+1:shift+7)
                   END DO
                END IF
                CALL parallel_vector_sum( REAL = cheb_coeffs(1:84), LENGTH = 84 )
                signal(:) = 0.0_pr
                DO j = 1,84
                        signal   = signal   + cheb_coeffs(j)*COS((j-1)*ACOS(x_phys(:,2)));
                        WHERE(x_phys(:,2) == 1.0_pr) !on the top wall
                        d_signal = d_signal + cheb_coeffs(j)*real((j-1)**2,pr)*COS(alpha*x_phys(:,1)); 
                        ELSE WHERE(x_phys(:,2) == - 1.0_pr) !on the bottom wall
                        d_signal = d_signal + cheb_coeffs(j)*real(-(j-1)**2,pr)*COS((j-1)*pi)*COS(alpha*x_phys(:,1)); 
                        ELSE WHERE(ABS(x_phys(:,2)) /= 1.0_pr)
                        d_signal = d_signal + cheb_coeffs(j)*SIN((j-1)*ACOS(x_phys(:,2)))*(j-1)/SQRT(1.0_pr-x_phys(:,2)**2)*COS(alpha*x_phys(:,1)); 
                        END  WHERE
                END DO
                u(:,n_mom(2)) = u(:,n_mom(2)) + Tu*signal(:)*SIN(-alpha*x_phys(:,1))*alpha
        END DO
        ! Imaginary Part
        DO i = 0,n_cycles - 1
                cheb_coeffs(:) = 0.0
                IF ( par_rank .EQ. 0 ) THEN 
                   DO j = 1,12
                     shift = (j-1)*7
                     READ(20,*) cheb_coeffs(shift+1:shift+7)
                   END DO
                END IF
                CALL parallel_vector_sum( REAL = cheb_coeffs(1:84), LENGTH = 84 )
                signal(:) = 0.0_pr
                DO j = 1,84
                        signal   = signal   + cheb_coeffs(j)*COS((j-1)*ACOS(x_phys(:,2)));
                        WHERE(x_phys(:,2) == 1.0_pr) !on the top wall
                        d_signal = d_signal + cheb_coeffs(j)*real((j-1)**2,pr) * (-1.0_pr) * SIN(alpha*x_phys(:,1)); 
                        ELSE WHERE(x_phys(:,2) == - 1.0_pr) !on the bottom wall
                        d_signal = d_signal + cheb_coeffs(j)*real(-(j-1)**2,pr)*COS((j-1)*pi) * (-1.0_pr) * SIN(alpha*x_phys(:,1)); 
                        ELSE WHERE(ABS(x_phys(:,2)) /= 1.0_pr)
                        d_signal = d_signal + cheb_coeffs(j)*SIN((j-1)*ACOS(x_phys(:,2)))*(j-1)/SQRT(1.0_pr-x_phys(:,2)**2) * (-1.0_pr) * SIN(alpha*x_phys(:,1)); 
                        END  WHERE
                END DO
                u(:,n_mom(2)) = u(:,n_mom(2)) + Tu*signal(:)*(-1.0_pr)*COS(alpha*x_phys(:,1))*alpha
        END DO
        u(:,n_mom(1)) = u(:,n_mom(1)) + Tu * d_signal(:)    ! %the number Tu controls the turbulence level
        IF( par_rank .EQ. 0 )CLOSE(20)

        !******** Orr - Sommerfeld Solution *************

     END IF !use_os_ic
    
     !Set Energy for constant temperature
     u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
     !Set species
     IF (Nspec>1) u(:,n_spc(:)) = 0.0_pr

   END IF ! init_user

     pres(:)    = calc_pressure(u(1:nlocal, 1:ne_local), nlocal, ne_local)
     ! Add smooth noise to momentum
     IF ( use_smooth_noise_ic ) THEN
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 50, amp_noise, 23423, DEFINE_Y = loc_noise ) ! - Xuan
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 50, amp_noise, 234463, DEFINE_Y = -loc_noise ) !- Xuan
     IF( dim .EQ. 2 ) THEN
        CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 233, DEFINE_Y = loc_noise )
        CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 3389, DEFINE_Y = -loc_noise )
     END IF
     IF( dim .EQ. 3 ) THEN
        CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 233, DEFINE_Y = loc_noise )
        CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 3389, DEFINE_Y = -loc_noise )
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, amp_noise, 3987983, DEFINE_Y = loc_noise )
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, amp_noise, 9234, DEFINE_Y = -loc_noise )

        !u_min(:,1:dim) = u(:,n_mom(1:dim))
        !u_max(:,1:dim) = u(:,n_mom(1:dim))
        !CALL add_smooth_noise( u_min(:,2), nlocal, 50, amp_noise, 233, DEFINE_Y = loc_noise, MINMAX_Z = -1)
        !CALL add_smooth_noise( u_max(:,2), nlocal, 50, amp_noise, 233, DEFINE_Y = loc_noise, MINMAX_Z =  1)
        !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 233, DEFINE_Y = loc_noise )
        !!This constructs u(:,n_mom(2)) satisfying the periodic BC in the z direction
        !u(:,n_mom(2)) = u(:,n_mom(2)) - ( u_min(:,2)*( 1.0_pr - (x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )  + u_max(:,2)*(x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )

        !CALL add_smooth_noise( u_min(:,3), nlocal, 50, amp_noise, 3987983, DEFINE_Y = loc_noise, MINMAX_Z = -1)
        !CALL add_smooth_noise( u_max(:,3), nlocal, 50, amp_noise, 3987983, DEFINE_Y = loc_noise, MINMAX_Z =  1)
        !CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, amp_noise, 3987983, DEFINE_Y = loc_noise )
        !!This constructs u(:,n_mom(3)) satisfying the periodic BC in the z direction
        !u(:,n_mom(3)) = u(:,n_mom(3)) - ( u_min(:,3)*( 1.0_pr - (x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )  + u_max(:,3)*(x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )


        !u_min(:,1:dim) = u(:,n_mom(1:dim))
        !u_max(:,1:dim) = u(:,n_mom(1:dim))
        !CALL add_smooth_noise( u_min(:,2), nlocal, 50, amp_noise, 3389, DEFINE_Y = -loc_noise, MINMAX_Z = -1)
        !CALL add_smooth_noise( u_max(:,2), nlocal, 50, amp_noise, 3389, DEFINE_Y = -loc_noise, MINMAX_Z =  1)
        !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, amp_noise, 3389, DEFINE_Y = -loc_noise )
        !!This constructs u(:,n_mom(2)) satisfying the periodic BC in the z direction
        !u(:,n_mom(2)) = u(:,n_mom(2)) - ( u_min(:,2)*( 1.0_pr - (x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )  + u_max(:,2)*(x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )

        !CALL add_smooth_noise( u_min(:,3), nlocal, 50, amp_noise, 9234, DEFINE_Y = -loc_noise, MINMAX_Z = -1)
        !CALL add_smooth_noise( u_max(:,3), nlocal, 50, amp_noise, 9234, DEFINE_Y = -loc_noise, MINMAX_Z =  1)
        !CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, amp_noise, 9234, DEFINE_Y = -loc_noise )
        !!This constructs u(:,n_mom(3)) satisfying the periodic BC in the z direction
        !u(:,n_mom(3)) = u(:,n_mom(3)) - ( u_min(:,3)*( 1.0_pr - (x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )  + u_max(:,3)*(x(:,3)-xyzlimits(1,3))/(xyzlimits(2,3)-xyzlimits(1,3)) )
     END IF
     END IF ! user_smooth_noise_ic

     !Re-calculate total energy
     u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + pres(:) * cv_in(Nspec) * F_compress / R_in(Nspec)

     idim = dim + 2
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
     IF ( user_WMLES .AND. saveCfyPlus) THEN
       u(:, n_var_cf) = 0.0_pr
       u(:, n_var_yPlus) = 0.0_pr
     END IF
     IF ( user_WMLES .AND. saveMuw) THEN
       u(:, n_var_mu_w) = 0.0_pr
     END IF
     IF ( user_WMLES .AND. savedTw) THEN
       u(:, n_var_dT_w) = 0.0_pr
     END IF

  END IF ! IC_restart_mode

  ! Initialize Freund zone
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN
    freund_damping_target(1:2,1:dim,n_den)    = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(:)) = 0.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(1)) = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_eng)    = 0.5_pr*SUM(freund_damping_target(1:2,1:dim,n_mom(1:dim))**2.0_pr, DIM=3)/freund_damping_target(1:2,1:dim,n_den) &
                                                + freund_damping_target(1:2,1:dim,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
    freund_damping_active = .TRUE.  
  END IF
  IF ( use_freund_convect ) THEN 
    freund_convect_active = .TRUE.  
  END IF

  nwlt_total = nwlt
  CALL parallel_global_sum(INTEGER=nwlt_total) 
  IF (par_rank .EQ. 0) THEN
        PRINT *, '********************************************'
        PRINT *, '* j_lev = ',j_lev,        '  *' 
        PRINT *, '* nwlt_g  = ', nwlt_total,  '  *' 
        PRINT *, '********************************************'
  END IF

END SUBROUTINE user_initial_conditions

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
  SUBROUTINE user_algebraic_BC (Lu, u_local, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u_local

    INTEGER :: ie, i, ii, shift, denshift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)

    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the WMLES module is not set up for multiple species, requires modification'
       STOP
    END IF 

    IF (.NOT. user_WMLES) THEN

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
                      Lu(shift+iloc(1:nloc)) = u_local(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      ! For multi species implementation, will need to average for cv
                      Lu(shift+iloc(1:nloc)) = u_local(shift+iloc(1:nloc)) - u_local(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    END IF !user_WMLES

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

    IF (.NOT. user_WMLES) THEN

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
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    END IF !user_WMLES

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
    REAL (pr) :: tmp1, tmp2

    denshift=nlocal*(n_den-1)

    IF (.NOT. user_WMLES) THEN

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
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    END IF !user_WMLES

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
    INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
    INTEGER, DIMENSION (dim) :: user_set_ixyz_cls

    user_set_ixyz_cls = ixyz_w

    IF(user_WMLES) THEN

    IF(flag == -1) THEN! bottom wall
      user_set_ixyz_cls(2) = iy_cls
    ELSE IF(flag == 1) THEN! top wall
      user_set_ixyz_cls(2) = mxyz(2)*2**(j_mx-1) - iy_cls
    END IF

    END IF ! user_WMLES
  END FUNCTION user_set_ixyz_cls


  FUNCTION user_rhs (u_integrated,scalar)
    USE shared_gradU
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    REAL (pr), DIMENSION (ng,ne) :: u_integrated_aux

    INTEGER, PARAMETER :: meth = HIGH_ORDER

    INTEGER :: i
    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old

    REAL (pr), SAVE :: t_old = -1.0_pr

    u_integrated_aux = u_integrated
    IF(user_WMLES) THEN
      CALL compressible_primitive(u_integrated_aux, meth+5) !meth+5  = 6 uses special stencils for the wall adjacent points and regular high order stencils for the others
    ELSE
      CALL compressible_primitive(u_integrated_aux, meth) 
    END IF

    !!$IF(user_WMLES) THEN
    ! Modify wall values based on wall modeled boundary conditions (only for the first stage of RK)
    IF(user_WMLES .AND. t_old .NE. t) THEN
      IF (par_rank == 0) PRINT *, 'CALL wmles_comp_pre_project_BC'
      CALL wmles_comp_pre_project_BC(u_integrated_aux, meth)

      !Redo primitive variables and their gradients calculations because u_integrated_aux is modified in wmles_comp_pre_project_BC
      CALL compressible_primitive(u_integrated_aux, meth+5) !meth+5  = 6 uses special stencils for the wall adjacent points and regular high order stencils for the others
    END IF !user_WMLES

    CALL compressible_rhs ( user_rhs, u_integrated_aux, meth) 
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_rhs ( user_rhs, u_integrated_aux, meth) 
    IF( user_WMLES ) CALL wmles_comp_rhs(user_rhs, u_integrated_aux, meth)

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

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated_aux,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

    t_old = t

  END FUNCTION user_rhs



  FUNCTION user_Drhs (u_p, u_prev, meth)
    USE shared_gradU
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL compressible_primitive_pert(u_p, u_prev, meth)

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF( user_WMLES ) CALL wmles_comp_Drhs(user_Drhs, u_p, u_prev, meth )

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradConserv(u_p, ng, ne, 0, .TRUE., .FALSE.)
    ELSE
    ! dual_diff_flag = F, return phys diffs only
    CALL compressible_gradConserv(u_p, ng, ne, 0, .FALSE., .FALSE.)
    END IF
    END IF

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
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_Drhs_diag(user_Drhs_diag,u_prev,meth )
    IF( user_WMLES ) CALL wmles_comp_Drhs_diag(user_Drhs_diag,u_prev,meth )

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF

  END FUNCTION user_Drhs_diag



  SUBROUTINE user_project (u, p, nlocal, meth)
    USE variable_mapping
    USE db_tree
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    INTEGER :: ii, imin, imin2
    INTEGER :: ixyz(dim), proc

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: &
        bnd_profileU, bnd_profileRho, &
        bnd_profileEng, &
        bnd_profileuv, bnd_profileTKE
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(nlocal, 1:dim) :: aux_vec_fluc, vec_fluc
    REAL (pr) :: R_normal, R_shear
    REAL (pr), DIMENSION (nlocal,dim*(dim+1)/2) :: a_ij

    REAL (pr), DIMENSION(nlocal) :: pres
    REAL (pr) :: pres_tmp, temp_tmp, den_tmp, eng_tmp
    REAL (pr) :: floor, V1, V2, V3

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#endif

    !REAL (pr), DIMENSION (nlocal) :: p_tmp

    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old

    IF(user_WMLES) THEN
      CALL wmles_comp_pre_project_BC(u, meth, slip_wall=.TRUE.) 
    END IF

    IF (hardInflow .AND. header_flag) THEN
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_RANS_U')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileRho, 'profiles_RANS_Rho')
      CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileEng, 'profiles_RANS_Eng')
      IF(STG_flag) THEN 
        IF(stg_ransmodel == compressible_SA) THEN 
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileuv, 'profiles_RANS_uv')
        ELSE IF(stg_ransmodel == compressible_KOMET) THEN 
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileuv, 'profiles_RANS_uv')
          CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileTKE,'profiles_RANS_tke')
        END IF
      END IF
      header_flag = .FALSE.
    END IF

    IF(STG_flag) THEN
      IF (dim .EQ. 3) THEN
        CALL STG_aux_vec_fluc(nlocal, aux_vec_fluc, j_lev)
      ELSE 
        call error('synthetic turbulence generator (STG) only works for 3D cases')
      END IF
    END IF

    vec_fluc = 0.0_pr
    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
    IF (NS) THEN
     IF(hardInflow) THEN

       pres(:) = calc_pressure(u(:,1:n_integrated), nlocal, n_integrated)

       !DO j = 1, j_lev
       !   i_p_face(0) = 1
       !   DO i=1,dim
       !      i_p_face(i) = i_p_face(i-1)*3
       !   END DO
       !   DO face_type = 0, 3**dim - 1
       !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       !      IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
       !         DO wlt_type = MIN(j-1,1),2**dim-1
       !            DO j_df = j, j_lev
       !               DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
       !                  i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
       DO proc = par_rank, par_rank !0, par_size-1
          DO j = 1, j_mx
             DO face_type = 0, 3**dim - 1
                DO wlt_type = MIN(j-1,1),2**dim-1
                   CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                   IF(ii > 0) THEN

                      DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i_bnd ) ! indx for inverse mapping
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                           ! mean profiles
                           imin = MINLOC(ABS(u(i_bnd,n_map(2)) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                           V1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileU, u(i_bnd,n_map(2)))
                           V2 = 0.0_pr
                           V3 = 0.0_pr
                           den_tmp = interpolate_bnd_coords(imin, n_profileUV, bnd_profileRho, u(i_bnd,n_map(2)))
                           eng_tmp = interpolate_bnd_coords(imin, n_profileUV, bnd_profileEng, u(i_bnd,n_map(2)))
                           pres_tmp = (eng_tmp - 0.5_pr*(den_tmp*(V1**2+V2**2+V3**2)))/cv_in(Nspec)*R_in(Nspec)/F_compress
                           temp_tmp = pres_tmp / R_in(Nspec) / den_tmp

                           ! add vel perturbations
                           IF(STG_flag .AND. dim .EQ. 3) THEN

                           IF(stg_ransmodel == compressible_SA) THEN
                             imin = MINLOC(ABS(u(i_bnd,n_map(2)) - bnd_profileuv(1:n_profileUV,1)), DIM = 1)
                             R_shear = interpolate_bnd_coords(imin, n_profileUV, bnd_profileuv, u(i_bnd,n_map(2))) !u'v' = - nu_tb*dydU: turbulent shear stress
                             R_normal = 2.0_pr/3.0_pr*(-R_shear)/0.3_pr ! 2/3*TKE /approx 2/3*(nu_tb*|S|/0.3) = 2/3*(-u'v'/0.3)
                           ELSE IF(stg_ransmodel == compressible_KOMET) THEN
                             imin = MINLOC(ABS(u(i_bnd,n_map(2)) - bnd_profileuv(1:n_profileUV,1)), DIM = 1)
                             R_shear = interpolate_bnd_coords(imin, n_profileUV, bnd_profileuv, u(i_bnd,n_map(2))) !u'v' = - nu_tb*dydU: turbulent shear stress
                             R_normal= interpolate_bnd_coords(imin, n_profileUV, bnd_profileTKE,u(i_bnd,n_map(2))) !turbulent kinetic energy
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

                             !recalculate temperature using strong Reynolds analogy
                             tmp1 = -0.8_pr*(gamm(1)-1.0_pr)*Ma**2*vec_fluc(i_bnd,1)/V1*temp_tmp !T" = -b*(gamma-1)*M^2*((u_i)"/{u_i})*{T}
                             temp_tmp = MAX(1.0e-03_pr,temp_tmp+tmp1) 
                            !den_tmp  = pres_tmp / R_in(Nspec) / temp_tmp
                             den_tmp  = pres(i_bnd) / R_in(Nspec) / temp_tmp
                             

                           END IF !STG_flag


                           ! assign conservative variables
                           u(i_bnd,n_den)    = den_tmp 
                           u(i_bnd,n_mom(1)) = den_tmp * V1                          !Dirichlet conditions
                           u(i_bnd,n_mom(2)) = den_tmp * V2                          !Dirichlet conditions
                           IF(STG_flag) THEN 
                             u(i_bnd,n_mom(dim)) = den_tmp * V3                      !Dirichlet conditions
                           ELSE
                             u(i_bnd,n_mom(dim)) = 0.0_pr                                      !Dirichlet conditions
                           END IF 
                          !u(i_bnd,n_eng) = (cv_in(Nspec) / R_in(Nspec) * F_compress * pres_tmp &
                           u(i_bnd,n_eng) = (cv_in(Nspec) / R_in(Nspec) * F_compress * pres(i_bnd) &
                                              + 0.5_pr*den_tmp*(V1**2 + V2**2 + V3**2))    !Dirichlet conditions
                         END IF
                         CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                         c_pointer = c_pointer1
#endif
                      END DO

                   END IF
                END DO
             END DO
          END DO
       END DO
       !               END DO
       !            END DO
       !         END DO
       !      END IF
       !   END DO
       !END DO
     END IF !hardInflow
    END IF !NS
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

    !DO i=1,dim
    !  IF(par_rank .EQ. 0) PRINT *, 'dim = ', i
    !  CALL print_extrema(vec_fluc(:,i), nlocal, 'vec_fluc')
    !END DO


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
    USE db_tree
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER, INTENT (IN) :: j_mn_
    INTEGER, INTENT (IN) :: startup_flag

    REAL (pr), DIMENSION (1:nwlt, dim)           :: v
    REAL (pr), DIMENSION (1:nwlt,dim*(dim+1)/2)  :: s_ij
    REAL (pr), DIMENSION (1:nwlt)                :: mu_loc, p, rad
    REAL (pr), DIMENSION(1:nwlt,1:dim) :: stress
    REAL (pr), DIMENSION(1:dim) :: force 
    
    REAL (pr), DIMENSION(dim, nwlt, dim) :: du, d2u
    REAL (pr), DIMENSION (nwlt,dim*(dim+1)/2) :: S0_ij, stress_mdl
    REAL (pr), DIMENSION(nwlt) :: Smod
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: stress_mdl_spanavg

    INTEGER :: i,idim, j, i_plane, step, ixyz(1:dim), ixyz_line(1:dim), i_line, nx_plane, ny_plane, ii, jj, ie
    INTEGER :: j_line_loc, proc, inwlt(1)

    REAL (pr), DIMENSION(1:nwlt,1:dim) :: x_phys, cyl_norm 
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: profiles, profs_spanavg
    CHARACTER (LEN=4) :: it_string

    LOGICAL :: test_forcewrite
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: result_tmp                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID

    INTEGER :: k, face_type, wlt_type
    INTEGER, DIMENSION(1:j_mx, 1:4) :: nwlt_j
    REAL (pr), DIMENSION(4) :: j_avg
    REAL (pr) :: tmp

    CHARACTER (LEN = 12) :: DATE_TIME_ZONE(3)
    INTEGER      :: DATE_TIME(8)           ! Date and Time   
    INTEGER      :: io_status

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    IF(stats_grids_levels) THEN

      nwlt_j = 0
      DO proc = par_rank, par_rank !0, par_size-1
         DO j = 1, j_mx
            DO face_type = 0, 3**dim - 1
                  DO wlt_type = MIN(j-1,1),2**dim-1
                     CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)

                  IF(ii > 0) THEN

                     DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                        CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                        ! sampling four cubes at different wall distances in which numbers of grid points on
                        ! every level are counted
                        IF ((x(i,1) .GT. -0.1_pr .AND. x(i,1) .LT. 0.1_pr) .AND. (x(i,3) .GT. -0.1_pr .AND. x(i,3) .LT. 0.1_pr)) THEN
                          IF      (u(i,n_map(2)) .GT. -1.0_pr .AND. u(i,n_map(2)) .LT. -0.9_pr) THEN
                             nwlt_j(j, 1) = nwlt_j(j, 1) + 1
                          ELSE IF (u(i,n_map(2)) .GT. -0.8_pr .AND. u(i,n_map(2)) .LT. -0.7_pr) THEN
                             nwlt_j(j, 2) = nwlt_j(j, 2) + 1
                          ELSE IF (u(i,n_map(2)) .GT. -0.5_pr .AND. u(i,n_map(2)) .LT. -0.4_pr) THEN
                             nwlt_j(j, 3) = nwlt_j(j, 3) + 1
                          ELSE IF (u(i,n_map(2)) .GT. -0.2_pr .AND. u(i,n_map(2)) .LT. -0.1_pr) THEN
                             nwlt_j(j, 4) = nwlt_j(j, 4) + 1
                          END IF
                        END IF
                        CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                        c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                        i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                        IF ((x(i,1) .GT. -0.1_pr .AND. x(i,1) .LT. 0.1_pr) .AND. (x(i,3) .GT. -0.1_pr .AND. x(i,3) .LT. 0.1_pr)) THEN
                          IF      (u(i,n_map(2)) .GT. -1.0_pr .AND. u(i,n_map(2)) .LT. -0.9_pr) THEN
                             nwlt_j(j, 1) = nwlt_j(j, 1) + 1
                          ELSE IF (u(i,n_map(2)) .GT. -0.8_pr .AND. u(i,n_map(2)) .LT. -0.7_pr) THEN
                             nwlt_j(j, 2) = nwlt_j(j, 2) + 1
                          ELSE IF (u(i,n_map(2)) .GT. -0.5_pr .AND. u(i,n_map(2)) .LT. -0.4_pr) THEN
                             nwlt_j(j, 3) = nwlt_j(j, 3) + 1
                          ELSE IF (u(i,n_map(2)) .GT. -0.2_pr .AND. u(i,n_map(2)) .LT. -0.1_pr) THEN
                             nwlt_j(j, 4) = nwlt_j(j, 4) + 1
                          END IF
                        END IF
                        CALL DB_get_next_type_level_node (c_pointer)
#endif
                     END DO

                  END IF

                  END DO
            END DO
         END DO
      END DO
      DO i = 1, 4
        CALL parallel_vector_sum( INTEGER = nwlt_j(1:j_mx,i), LENGTH = j_mx)
      END DO
      j_avg = 0.0_pr
      DO i = 1, 4
        tmp = 0.0_pr
        DO j = 1, j_mx
          j_avg(i) = j_avg(i) + REAL(nwlt_j(j,i),pr)*REAL(j,pr)
          tmp = tmp + REAL(nwlt_j(j,i),pr)
        END DO
        IF (tmp .NE. 0) THEN
          j_avg(i) = j_avg(i) / tmp
        ELSE
          j_avg(i) = 3.0_pr ! no grid points are included in this cube, then assuming a basic level j = 4 at the neighbourhood around this cube
        END IF
      END DO

      IF ( par_rank.EQ.0 ) THEN
         OPEN (UNIT=UNIT_USER_STATS, FILE=file_name_user_stats,  FORM='formatted', STATUS='old', POSITION='APPEND', IOSTAT=io_status)
         IF( io_status.EQ.0 ) THEN 
            IF ( startup_flag .EQ. 0) THEN
              CALL DATE_AND_TIME( DATE_TIME_ZONE(1), DATE_TIME_ZONE(2), DATE_TIME_ZONE(3), DATE_TIME )
              WRITE (UNIT_USER_STATS, FMT='(A, I6, 2A, 2(I2.2,A), I4.4, A, I6, 2A, 3(I2.2,A), I3.3)') & 
                                                        '% Run on ', par_size, ' CPUs', &
                                                        '     on ',DATE_TIME(2),'/',DATE_TIME(3),'/',DATE_TIME(1),' (UTC:',DATE_TIME(4),')', & 
                                                        '     at ',DATE_TIME(5),':',DATE_TIME(6),':',DATE_TIME(7),'.',     DATE_TIME(8) 
              ! new log file for a (0) new run
              ! or for a (3) restart with initial conditions
              IF ( (IC_restart_mode .EQ. 0) .OR. (IC_restart_mode .EQ. 3) ) THEN
                !WRITE (UNIT=UNIT_USER_STATS, ADVANCE='YES', FMT='("% t,  dt,  j_avg_1, j_avg_2, j_avg_3, j_avg_4")') 
                WRITE (UNIT=UNIT_USER_STATS, ADVANCE='YES', FMT='("% t,  dt, No. cube, nwlt(lev=1), ..., nwlt(lev=j_mx), j_avg")') 
              END IF
            ELSE IF ( startup_flag .EQ. 1) THEN
              !WRITE (UNIT=UNIT_USER_STATS,ADVANCE='NO', &
              !     FMT='(es11.4,1x, es10.4,1x)') t, dt
              !DO i=1,3
              !   WRITE (UNIT=UNIT_USER_STATS, ADVANCE='NO', FMT='(es11.4,1x)') j_avg(i)
              !END DO
              !WRITE (UNIT=UNIT_USER_STATS, ADVANCE='YES', FMT='(es11.4,1x)') j_avg(4)
              DO i=1,4
                WRITE (UNIT=UNIT_USER_STATS,ADVANCE='NO', &
                     FMT='(es11.4,1x, es15.7,1x, I4,1x)') t, dt, i
                DO j=1,j_mx
                  WRITE (UNIT=UNIT_USER_STATS, ADVANCE='NO', FMT='(I8,1x)') nwlt_j(j,i)
                END DO
                WRITE (UNIT=UNIT_USER_STATS, ADVANCE='YES', FMT='(es11.4,1x)') j_avg(i)
              END DO
            END IF ! startup_flag
            CLOSE (UNIT_USER_STATS)
         ELSE
            CALL error('user_stats log file cannot open properly.')
         END IF ! io_status
      END IF

    END IF !stats_grids_levels

    IF( dim .EQ. 3 .AND. additional_planes_active .AND. stats_post_process ) THEN

       DO i = 1, dim
          v(:,i) = u(:,n_mom(i)) / u(:,n_den)       ! u_i
       END DO
       ! velocity gradient
       CALL c_diff_fast( v(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, nwlt, 1, 10, dim, 1, dim )  
       CALL Sij_velgrad( du(1:dim,:,1:dim), nwlt, S_ij, Smod, .FALSE.)

       S0_ij = S_ij
       Smod = SUM( S0_ij(:,1:dim), DIM=2 ) / 3.0_pr
       DO idim = 1, dim
          S0_ij(:,idim) = S0_ij(:,idim) - Smod 
       END DO

       ! Reynolds stresses (rho*tau_ij)
       DO idim = 1, dim*(dim+1)/2
          stress_mdl(:,idim) = 2.0_pr*u(:,n_var_mu_t)*S0_ij(:,idim)
       END DO
 
      IF (par_rank .EQ. 0) PRINT *, 'n_additional_planes: ', n_additional_planes
      step = MAX(1,2**(j_lev-MIN(j_additional_planes,j_lev)))
      ny_plane = nxyz(2)/step+1-prd(2)
      ALLOCATE(profs_spanavg(ny_plane,n_var),stress_mdl_spanavg(ny_plane))

      profs_spanavg = 0.0_pr
      stress_mdl_spanavg = 0.0_pr
      DO i_plane = 1, n_additional_planes
         CALL streamwiseavg_additional_plane( profiles, u(:,1:n_var), i_plane,  nwlt, n_var ) 
         profs_spanavg = profs_spanavg + profiles
         CALL streamwiseavg_additional_plane( profiles, stress_mdl(:,4), i_plane,  nwlt, 1 ) 
         stress_mdl_spanavg = stress_mdl_spanavg + profiles(:,1)
      END DO
      profs_spanavg(:,:) = profs_spanavg(:,:)/n_additional_planes
      stress_mdl_spanavg(:) = stress_mdl_spanavg(:)/n_additional_planes

      !
      !check control file <run name>.forcewrite in working directory,
      !
      INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

      IF (t  >= twrite .OR. test_forcewrite ) THEN
        !
        ! save Time-Varying grav_coeff
        !
        WRITE(it_string,'(I4.4)') iwrite

        IF (par_rank .EQ. 0) THEN
          OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_profiles.'//it_string//'.stat', STATUS = 'UNKNOWN', form="FORMATTED")
         !DO i = 1,n_var-1
          DO i = 1,n_var
             WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='NO') u_variable_names(i) 
          END DO
         !WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='YES') u_variable_names(n_var)
          WRITE( UNIT=431, FMT=u_variable_names_fmt, ADVANCE='YES') 'XY_Stress_MDL'
          DO i = 1,ny_plane
           !DO j = 1,n_var-1
            DO j = 1,n_var
               WRITE( UNIT=431, ADVANCE='NO', FMT='(2X, E20.12)') profs_spanavg(i,j) 
            END DO
           !WRITE( UNIT=431, ADVANCE='YES', FMT='(2X, E20.12)') profs_spanavg(i,n_var)
            WRITE( UNIT=431, ADVANCE='YES', FMT='(2X, E20.12)') stress_mdl_spanavg(i)
          END DO
          CLOSE(UNIT=431, STATUS= 'KEEP')
        END IF

      END IF
    END IF !dim .EQ. 3

    ! 2D case with no need of span-wise average
    IF( dim .EQ. 2 .AND. additional_lines_active ) THEN

      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      nx_plane = nxyz(1)/step+1-prd(1)
      ny_plane = nxyz(2)/step+1-prd(2)
      IF (ALLOCATED(result_tmp)) DEALLOCATE(result_tmp)
      ALLOCATE(result_tmp(nx_plane, ny_plane,n_integrated))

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

            IF(.NOT. saveReyAvgInt) THEN
            DO ie = 1, n_integrated
              result_tmp(ii,jj,ie) = u(inwlt(1),ie)
            END DO
            ELSE
              result_tmp(ii,jj,n_den) = u(inwlt(1),n_den_avg)
              result_tmp(ii,jj,n_mom(1:dim)) = u(inwlt(1),n_mom_avg(1:dim))
              result_tmp(ii,jj,n_eng) = u(inwlt(1),n_eng_avg)
            END IF

          END IF
          CALL parallel_vector_sum( REAL=result_tmp(ii,jj,1:n_integrated), LENGTH=n_integrated)
        END DO
      END DO

      IF (par_rank .EQ. 0) THEN 
         OPEN(537, FILE='solutions_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')
         WRITE(537) nx_plane, ny_plane

         DO ie = 1,n_integrated
           WRITE(537)((result_tmp(i,j,ie),i=1,nx_plane),j=1,ny_plane)
         END DO

         CLOSE(537, STATUS='KEEP')

      END IF

    END IF !dim .EQ. 2 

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
    INTEGER :: ny_j_mx, io
    REAL (pr) :: frac, R1, R2
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: xx_l, x_l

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
    IF(use_os_ic) call input_real ('Tu', Tu, 'stop',' Tu: intensity coefficient to contral amplitudes of the Orr-Sommerfeld velocity fluctuations')
    use_smooth_noise_ic = .FALSE.
    call input_logical ('use_smooth_noise_ic',use_smooth_noise_ic,'default', 'use_smooth_noise_ic: use smooth Gaussian perturbations for initial condition') 
    IF(use_smooth_noise_ic) THEN 
      amp_noise = 0.050_pr
      call input_real ('amp_noise', amp_noise, 'default',' amp_noise: amplitudes of the smooth noise fluctuations')
      loc_noise = 0.80_pr
      call input_real ('loc_noise', loc_noise, 'default',' loc_noise: seeding planes of the smooth noise fluctuations')
    END IF

    use_spalding_ic = .FALSE.
    call input_logical ('use_spalding_ic',use_spalding_ic,'default', 'use_spalding_ic: use Spalding Law for the initial velocity profile') 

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
    call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number Re_tau')
    call input_real ('vel_bulk_target',vel_bulk_target,'stop',' vel_bulk_target: Target bulk velocity')
    call input_real ('vel_bulk_adj', vel_bulk_adj, 'stop',' vel_bulk_adj: bulk veloicity adjusting coefficient')

    target_Rt = .TRUE.
    call input_logical ('target_Rt',target_Rt,'default', 'target_Rt: T to adapt gravity coeff based on target wall Reynolds number') 
    target_Rb = .FALSE.
    call input_logical ('target_Rb',target_Rb,'default', 'target_Rb: T to adapt gravity coeff based on target bulk Reynolds number') 

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
     
    ! mesh stretching

    !call input_logical ('mesh_clustering',mesh_clustering,'stop', 'mesh_clustering: Turn clustering optimizations on or off (F - use const aspect ration cylindrical formulation)') 
    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers')

    init_user = .FALSE.
    call input_logical ('init_user',init_user,'default', 'init_user: T to initialize user defined variables fields' )

    init_user_restart = .FALSE.
    call input_logical ('init_user_restart',init_user_restart,'default', 'init_user_restart: T to restart user defined initial variables fields' )

    IF(init_user_restart) THEN
      frozen_param  = 100.0_pr
      call input_real ('frozen_param', frozen_param, 'default', 'frozen_param: define the parameter for function set_frozen_zone' )
      IF ( ALLOCATED( x_frozen_zone_restart ) ) DEALLOCATE( x_frozen_zone_restart )
      ALLOCATE(x_frozen_zone_restart(1:3))
      x_frozen_zone_restart(1) = -5.0e+05_pr
      x_frozen_zone_restart(2:3) =  5.0e+05_pr
      call input_real_vector ('x_frozen_zone_restart',x_frozen_zone_restart(1:3),3,'default', ' x_frozen_zone_restart: transition locations for restarting frozen zone' )

      init_user_restype = 0
      call input_integer ('init_user_restype',init_user_restype,'default', 'init_user_restype: 0 - do nothing; 1 - modify conservative variables; 2 - modify density and pressure' )
 
      init_user_resoutlet = .FALSE.
      call input_logical ('init_user_resoutlet',init_user_resoutlet,'default', 'init_user_resoutlet: T to restart user defined initial variables fields over the outlet region' )
    END IF


    hardInflow = .FALSE.
    call input_logical ('hardInflow',hardInflow,'default', 'hardInflow: T to initialize fields with STG fluctuations' )

    stats_grids_levels = .FALSE.
    call input_logical ('stats_grids_levels',stats_grids_levels,'default', 'stats_grids_levels: T to collect statistics of grid levels within different sampling cubes' )

    user_debug = .FALSE.
    call input_logical ('user_debug',user_debug,'default', 'user_debug: T to print debug info in the user_case' )

    stats_post_process = .FALSE.
    call input_logical ('stats_post_process',stats_post_process,'default', 'stats_post_process: T to activate user_stats functionalities' )

    restart_avg = .FALSE.
    call input_logical ('restart_avg',restart_avg,'default', 'restart_avg: flag to restart averaging for the case-related quantities') 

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
      Bq_wav_avg      = 0.0_pr
      Re_bulk_avg     = 0.0_pr 
      grav_coeff_avg  = 0.0_pr
      Re_tau_avg(1:2) = 0.0_pr
      u_tau_avg(1:2)  = 0.0_pr
      IF (par_rank.EQ.0) THEN
         OPEN  (UNIT=430, FILE = 'Avg_coeff.log', FORM='formatted', STATUS='UNKNOWN', IOSTAT=io)
         READ (430, *)
         READ(430,*) &
                     Re_taum_avg,     &
                     Bq_wav_avg,      &
                     Re_bulk_avg,     &
                     grav_coeff_avg,  &
                     Re_tau_avg(1:2), &
                     u_tau_avg(1:2)
         CLOSE (430)
      END IF

      CALL parallel_global_sum(INTEGERMAXVAL=io)
      IF (io /= 0) THEN
        CALL error( 'Error occurs when opening Avg_coeff.log' ) 
      END IF
      CALL parallel_global_sum(REAL=Re_taum_avg     )
      CALL parallel_global_sum(REAL=Bq_wav_avg     )
      CALL parallel_global_sum(REAL=Re_bulk_avg     )
      CALL parallel_global_sum(REAL=grav_coeff_avg  )
      CALL parallel_vector_sum(REAL=Re_tau_avg(1:2), LENGTH = 2)
      CALL parallel_vector_sum(REAL=u_tau_avg(1:2) , LENGTH = 2)
    END IF
 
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

    CALL wmles_read_input()
    saveCfyPlus = .TRUE.
    saveMuw     = .TRUE.
    savedTw     = .TRUE.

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

     xyzlimits(1,1) =-2.0_pr*pi
     xyzlimits(2,1) = 2.0_pr*pi

     IF (dim .EQ. 3) THEN
        xyzlimits(1,dim) =-2.0_pr/3.0_pr*pi
        xyzlimits(2,dim) =2.0_pr/3.0_pr*pi
     END IF

    IF(user_WMLES) THEN

    ! below is calculation of iy_cls
    R1 = xyzlimits(1,2)
    R2 = xyzlimits(2,2)
    ny_j_mx = mxyz(2)*2**(j_mx-1)
    ALLOCATE(xx_l(ny_j_mx+1))
    ALLOCATE( x_l(ny_j_mx+1))
    DO i = 1, ny_j_mx+1
      xx_l(i) = (R2 - R1)/real(ny_j_mx,pr)*real((i-1),pr) + R1
    END DO

    DO i = 1, ny_j_mx+1
      frac = (xx_l(i) - R1) / (R2 - R1)
      x_l(i) = (0.5 + 0.5*TANH(mesh_cluster_param * (frac - 0.5))/ (TANH(0.5*mesh_cluster_param) + 1.0e-10)) * (R2 - R1) + R1
    END DO
    iy_cls = MINLOC(ABS(x_l(:)-(R1 + el_hgt)), DIM=1) - 1
    IF(par_rank .EQ. 0) PRINT *, 'y index (at level j_mx) of the points closest to the el points', iy_cls

    END IF ! user_WMLES

    IF (dim .EQ. 3 .AND. additional_planes_active ) THEN

    IF(stats_post_process) THEN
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
    ELSE !stats_post_process
      !n_additional_planes = 4
      !j_additional_planes = j_mx

      !IF (ALLOCATED(xyz_planes)) DEALLOCATE(xyz_planes)
      !IF (ALLOCATED(dir_planes)) DEALLOCATE(dir_planes)
      !ALLOCATE(xyz_planes(1:dim,1:n_additional_planes),dir_planes(1:n_additional_planes))
      !xyz_planes = 0.0_pr
      !xyz_planes(2,1) = xx_l(1)
      !xyz_planes(2,2) = xx_l(ny_j_mx + 1)
      !xyz_planes(2,3) = xx_l(1 + iy_cls)
      !xyz_planes(2,4) = xx_l(ny_j_mx + 1 - iy_cls)
      !IF(par_rank .EQ. 0) WRITE(*,'(A,4(1x, es15.7))') 'xyz_planes(2,1:4)', xyz_planes(2,1:4)
      !dir_planes(:) = 2
    END IF !stats_post_process

    END IF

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
    REAL (pr) :: a_total, rho_m, volume_total, vel_bulk, rho_wav
    REAL (pr), DIMENSION(2) :: tau_wall
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(2) :: u_tau_wall, Re_tau_wav
    REAL (pr), DIMENSION(2) :: Bq_wall !heat flux coefficient on each wall
    REAL (pr) :: Bq_wav                !heat flex coefficient averaged over both walls
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v
    INTEGER :: j_wall    !minimum j_level at the wall

    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old
    !REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.

    LOGICAL :: dummy(1:n_var)

    LOGICAL :: test_forcewrite

    REAL (pr) :: relax_avg, dt_avg
    INTEGER :: io
 
    IF (saveUtil) THEN
      CALL user_exact_soln ( s_ij(:,1), nwlt,  t_local, dummy) 
      u(:,n_util) = s_ij(:,1) 
    END IF
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )
    CALL compressible_cal_mean( t_local, flag )
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_additional_vars( t_local, flag )
    IF( user_WMLES) CALL wmles_compressible_additional_vars( t_local, flag)

    IF(flag .EQ. 1) THEN
    !Wall averaging:

    CALL cpu_time(tmp1)
    IF (par_rank.EQ.0) PRINT *,'>>>>>>> CPU time = ', tmp1

    j_wall = j_mn+1 !j_lev !
    !IF( dim .EQ. 3) THEN
    !  IF(additional_planes_active) j_wall = j_additional_planes
    !ELSEIF( dim .EQ. 2) THEN
    !  IF(additional_lines_active) j_wall = j_additional_lines
    !END IF

    IF(.NOT. user_WMLES) THEN
    DO i = 1,dim
       v(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij
    END IF ! user_WMLES

    !IF(MOD(it,21)==0   ) THEN
    IF(.TRUE.   ) THEN
     !IF (user_WMLES) THEN
       !! variable viscosity
       !IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
       !   temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
       !   ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
       !   local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
       !END IF
       tau_wall(:)     = 0.0_pr
       u_tau_wall(:)   = 0.0_pr
       Bq_wall(:)   = 0.0_pr
       a_total         = 0.0_pr
       pts_total(:)    = 0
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

                            pts_total(1) = pts_total(1) + 1
                            a_total = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn    
                            IF (user_WMLES) THEN
                               tau_wall(1)  = tau_wall(1) + u(i_bnd,n_var_yPlus)*sign(1.0_pr, u(i_bnd,n_var_cf))        !Re_tau
                               u_tau_wall(1)=u_tau_wall(1)+ u(i_bnd,n_var_cf)*0.5_pr/(u(i_bnd,n_var_yPlus)*sign(1.0_pr, u(i_bnd,n_var_cf)))*Re/u(i_bnd,n_var_mu_w) !u_tau
                               Bq_wall(1)   = Bq_wall(1)  + ( -1.0_pr/Pra / (u(i_bnd,n_var_yPlus)*sign(1.0_pr, u(i_bnd,n_var_cf))) * u(i_bnd, n_var_dT_w) )
                            ELSE
                               rho_wav      = rho_wav + u(i_bnd,n_den)    !rho_wall
                               tau_wall(1)  = tau_wall(1) + S_ij(i_bnd,4) !dy_U
                               u_tau_wall(1)=u_tau_wall(1)+ sqrt(abs(S_ij(i_bnd,4))/Re/u(i_bnd,n_den)) !u_tau
                            END IF

                         END DO
                      END DO
                   END DO
                ELSE IF( face(2) == 1  ) THEN                                 !top wall
                   DO wlt_type = MIN(j-1,1),2**dim-1
                      DO j_df = j, j_lev
                         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            pts_total(2) = pts_total(2) + 1
                            a_total      = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn    
                            IF (user_WMLES) THEN
                               tau_wall(2)  = tau_wall(2) + u(i_bnd, n_var_yPlus)*sign(1.0_pr, u(i_bnd,n_var_cf))       !Re_tau
                               u_tau_wall(2)=u_tau_wall(2)+ u(i_bnd,n_var_cf)*0.5_pr/(u(i_bnd,n_var_yPlus)*sign(1.0_pr, u(i_bnd,n_var_cf)))*Re/u(i_bnd,n_var_mu_w) !u_tau
                               Bq_wall(2)   = Bq_wall(2)  + ( -1.0_pr/Pra / (u(i_bnd,n_var_yPlus)*sign(1.0_pr, u(i_bnd,n_var_cf))) * u(i_bnd, n_var_dT_w) )
                            ELSE
                               rho_wav      = rho_wav + u(i_bnd,n_den)    !rho_wall
                               tau_wall(2)  = tau_wall(2) + S_ij(i_bnd,4) !dy_U
                               u_tau_wall(2)=u_tau_wall(2)+ sqrt(abs(S_ij(i_bnd,4))/Re/u(i_bnd,n_den)) !u_tau
                            END IF

                         END DO
                      END DO
                   END DO
                END IF
             END DO
          END DO
     !END IF ! user_WMLES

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
       CALL parallel_vector_sum(INTEGER = pts_total(1:2),  LENGTH = 2)  !equal sized area samples
       CALL parallel_vector_sum(REAL    = tau_wall(1:2),   LENGTH = 2)
       CALL parallel_vector_sum(REAL    = u_tau_wall(1:2), LENGTH = 2)
       CALL parallel_vector_sum(REAL    = Bq_wall(1:2),    LENGTH = 2)
       CALL parallel_global_sum(REAL    = a_total                    )    !area_check
       IF(.NOT. user_WMLES) &
       CALL parallel_global_sum(REAL    = rho_wav                    )   

       !SANITY CHECK
       IF(pts_total(1) .NE. pts_total(2) .AND. par_rank ==0) THEN
          PRINT *, 'WARNING: Total points on top and bottom walls do not agree', pts_total(1), pts_total(2)
       END IF

       !Wall averaging
       tau_wall(1:2) = tau_wall(1:2)/REAL(pts_total(1:2),pr)
       u_tau_wall(1:2) = u_tau_wall(1:2)/REAL(pts_total(1:2),pr)
       Bq_wall(1:2)  = Bq_wall(1:2)/REAL(pts_total(1:2),pr)
     IF (user_WMLES) THEN
       Re_tau_wav(1:2) = tau_wall(1:2)
       Re_tau          = (tau_wall(1)+tau_wall(2))/2.0_pr
       Bq_wav          = (Bq_wall(1)+Bq_wall(2))/2.0_pr
     ELSE
       rho_wav         = rho_wav/REAL( SUM(pts_total)  ,pr) 
       IF (tau_wall(1)-tau_wall(2) .GE. 0) THEN
         Re_tau        =   SQRT(rho_wav * (tau_wall(1)-tau_wall(2))/2.0_pr * Re)
       ELSE
         Re_tau        = - SQRT(rho_wav * (tau_wall(2)-tau_wall(1))/2.0_pr * Re)
       END IF
     END IF ! user_WMLES

       !Bulk Averaging
       rho_m    = rho_m/volume_total
       vel_bulk = vel_bulk/volume_total
       Re_bulk  = vel_bulk*Re 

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
        IF(user_WMLES) THEN
          IF(target_Rt) THEN
          grav_coeff = grav_coeff*(1.0_pr + (Re_tau_target - Re_tau)/Re_tau_target*0.06_pr)  
          ELSE IF(target_Rb) THEN
          grav_coeff = grav_coeff*(1.0_pr + (vel_bulk_target - vel_bulk)/vel_bulk_target*0.06_pr)  
          END IF
        ELSE
          grav_coeff = grav_coeff*(1.0_pr + (1.0_pr - vel_bulk)*0.06_pr)  
        END IF
          grav_coeff = MIN(0.01_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk

          !grav_coeff_hist(MOD(it,200)+1) = grav_coeff 
       END IF

       DO i = 1, Nspec
          IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       END DO
  
 
       !Temporal averaging
       !wall
       !Re_tau_hist(MOD(it,200)+1)     = Re_tau
       !bulk
       !Re_bulk_hist(MOD(it,200)+1)    = vel_bulk*Re 

       !grav_coeff_hist(MOD(it,20)+1) = !Re_tau_target**2.0_pr/Re**2.0_pr/rho_m/rho_wav !with target of Re_tau = 200
       !grav_coeff_hist(MOD(it,20)+1) = !grav_coeff_hist(MOD(it,20)+1)*(5.0_pr*(Re_tau_target-Re_tau)/Re_tau_target + 1.2_pr) !adaptive forcing to hasten convergence
       !IF(Re_bulk .GT. 2.0_pr*Re) grav_coeff_hist(MOD(it,20)+1) = grav_coeff/2.0_pr  !upper limiter to avoid high Re during transition
       !grav_coeff = SUM(grav_coeff_hist)/20.0_pr
       
       !grav_coeff = grav_coeff + 0.01_pr*grav_coeff*(Re_tau_target-Re_tau)/Re_tau_target

       dt_avg = ABS( t_local - avg_timestart )
       IF (exp_avg) THEN
         relax_avg = dt / avg_timescale
       ELSE
         relax_avg = dt / (dt_avg + dt)
       END IF

       IF( (restart_avg .OR. IC_restart_mode==0) .AND. header_flag ) THEN
         Re_taum_avg     = Re_tau
         Bq_wav_avg      = Bq_wav
         Re_bulk_avg     = Re_bulk
         grav_coeff_avg  = grav_coeff
         Re_tau_avg(1:2) = Re_tau_wav(1:2)
         u_tau_avg(1:2)  = u_tau_wall(1:2)

         header_flag = .FALSE.
       END IF

       Re_taum_avg     = ( 1.0_pr - relax_avg ) * Re_taum_avg     + ( relax_avg ) * Re_tau
       Bq_wav_avg     =  ( 1.0_pr - relax_avg ) * Bq_wav_avg      + ( relax_avg ) * Bq_wav
       Re_bulk_avg     = ( 1.0_pr - relax_avg ) * Re_bulk_avg     + ( relax_avg ) * Re_bulk
       grav_coeff_avg  = ( 1.0_pr - relax_avg ) * grav_coeff_avg  + ( relax_avg ) * grav_coeff
       Re_tau_avg(1:2) = ( 1.0_pr - relax_avg ) * Re_tau_avg(1:2) + ( relax_avg ) * Re_tau_wav(1:2)
       u_tau_avg(1:2)  = ( 1.0_pr - relax_avg ) * u_tau_avg(1:2)  + ( relax_avg ) * u_tau_wall(1:2)

       IF (t  >= twrite .OR. test_forcewrite ) THEN
           IF (par_rank.EQ.0 ) THEN
              OPEN  (UNIT=430, FILE = 'Avg_coeff.log', FORM='formatted', STATUS='UNKNOWN')
              WRITE (430, FMT='(A,I12,A)')   'Time averaged coefficients at iwrite=',iwrite,' Re_taum, Bq_wav, Re_bulk, grav_coeff, Re_tau, u_tau'
              WRITE(430,'(11(E20.12))') &
                                        Re_taum_avg,     &
                                        Bq_wav_avg,      &
                                        Re_bulk_avg,     &
                                        grav_coeff_avg,  &
                                        Re_tau_avg(1:2), &
                                        u_tau_avg(1:2)
              CLOSE (430)

              OPEN  (UNIT=430, FILE = TRIM(res_path)//TRIM(file_gen)//'_Avg_coeff.log', FORM='formatted', STATUS='UNKNOWN', POSITION="APPEND")
              WRITE (430, FMT='(A,I12,A)')   'Time averaged coefficients at iwrite=',iwrite,' Re_taum, Bq_wav, Re_bulk, grav_coeff, Re_tau, u_tau'
              WRITE(430,'(11(E20.12))') &
                                        Re_taum_avg,     &
                                        Bq_wav_avg,      &
                                        Re_bulk_avg,     &
                                        grav_coeff_avg,  &
                                        Re_tau_avg(1:2), &
                                        u_tau_avg(1:2)
              CLOSE (430)
           END IF

       END IF


         IF(par_rank == 0) THEN 
             PRINT *, '*********************************************************'
               !PRINT *, 'num pts(1)           ', pts_total(1),        '      num pts(1)          ', pts_total(2)
               PRINT *, 'VOLUME        ', volume_total,               'WALL AREA       ', a_total
               PRINT *, 'Ret WAV(1)    ', Re_tau_wav(1),              'Ret WAV(2)      ', Re_tau_wav(2) 
               PRINT *, 'Ut  WAV(1)    ', u_tau_wall(1),              'Ut  WAV(2)      ', u_tau_wall(2) 
               PRINT *, 'RHO_M         ', rho_m,                      'Bulk vel        ', vel_bulk
               PRINT *, 'Re_m          ', Re_bulk,                    'Re_tau          ', Re_tau
               PRINT *, 'Re_m (tmp avg)', Re_bulk_avg,                'Re_tau (tmp avg)', Re_taum_avg
               !PRINT *, 'Re_m (tmp avg)', SUM(Re_bulk_hist)/200.0_pr, 'Re_tau (tmp avg)', SUM(Re_tau_hist)/200.0_pr
             IF (user_WMLES) &
               PRINT *, 'Bq_wav        ', Bq_wav,                     'Bq_wav (tmp avg)', Bq_wav_avg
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

    END IF ! flag .EQ. 1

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
      distance(:) = MIN ( ABS(x_phys(:,2) - x_phys_limits(1,2)), ABS(x_phys(:,2) - x_phys_limits(2,2)) ) ! Xuan - only works for channel flow geometry!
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
    REAL (pr) :: inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)

    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
      cfl_out = MAX( cfl_out, freund_cal_cfl() )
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

  IF( sgsmodel_compress .NE. sgsmodel_compress_none ) THEN 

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

    !further clip mu_turb and kk_turb globally
    mu_turb(:) = MIN(mu_in(Nspec)*50.0_pr, mu_turb(:))
    kk_turb(:) = MIN(kk_in(Nspec)*50.0_pr, kk_turb(:))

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
    USE shared_gradU
    USE variable_mapping
    IMPLICIT NONE
    INTEGER , INTENT(IN), OPTIONAL :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr), DIMENSION(nwlt) :: distance_t, props, psi
    REAL (pr) :: tmp1, tmp2

    INTEGER, PARAMETER :: meth = HIGH_ORDER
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
    CALL parallel_global_sum( REALMAXVAL = tmp2)
    IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for wmles_comp_pre_process at the longest proc:', tmp2

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .TRUE., .FALSE.)
    ELSE
    ! dual_diff_flag = F, return phys diffs only.
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .FALSE., .FALSE.)
    END IF
    END IF

    CALL nearest_wall_dist(nwlt, distance_t)
    IF( ALLOCATED(distw_t) )       DEALLOCATE( distw_t )
    ALLOCATE( distw_t(1:nwlt) )
    distw_t = MAX(distance_t, 1.0e-12) !pass true wall distance to URANS module 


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

    REAL (pr) :: min_w, max_w, tmp1, tmp2
    REAL (pr) :: tmp1_old, tmp2_old, tmp_xphys
    REAL (pr) :: p_min, p_max, T_min, T_max

    LOGICAL, SAVE :: tmpl = .TRUE.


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
         u_aux(1:nwlt,1:dim) = velo(1:nwlt,1:dim)
         u_aux(1:nwlt,dim+1) = temp(1:nwlt)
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
           CALL local_lowpass_filt( u_aux(:,1:dim+1), j_lev, nwlt, dim+1, 1, dim+1,&
                 lowpassfilt_support, lowpass_filt_type, tensorial_filt)
           velo(:,1:dim) = 0.75_pr*velo(:,1:dim) + 0.25_pr*u_aux(:,1:dim) ! To avoid zero coefficients
           temp(:)       = 0.75_pr*temp(:)       + 0.25_pr*u_aux(:,dim+1) ! To avoid zero coefficients 
           u(:,n_den)    = pres(:)/R_in(Nspec)/temp(:)
           DO i=1,dim
             u(:,n_mom(i)) = u(:,n_den)*velo(:,i)
           END DO
           u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)
         ELSE IF( filter_type == 4) THEN !filter pressure and temperature
           CALL wlt_lowpass_filt(u_aux(:,1:dim+1),dim+1,MAX(1,j_lev-2))
           velo(:,1:dim) = u_aux(:,1:dim) 
           temp(:)       = u_aux(:,dim+1)  
           u(:,n_den)    = pres(:)/R_in(Nspec)/temp(:)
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
           CALL local_lowpass_filt_localbox( u_aux(:,1:dim+1), j_lev, nwlt, dim+1, 1, dim+1,&
                 lowpassfilt_support, lowpass_filt_type, tensorial_filt, 1, 2)
           velo(:,1:dim) = 0.75_pr*velo(:,1:dim) + 0.25_pr*u_aux(:,1:dim) ! To avoid zero coefficients
           temp(:)       = 0.75_pr*temp(:)       + 0.25_pr*u_aux(:,dim+1) ! To avoid zero coefficients 
           u(:,n_den)    = pres(:)/R_in(Nspec)/temp(:)
           DO i=1,dim
             u(:,n_mom(i)) = u(:,n_den)*velo(:,i)
           END DO
           u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den) + pres(:)*cv_in(Nspec)*F_compress/R_in(Nspec)
         ELSE IF( filter_type == 4) THEN !filter pressure and temperature
           CALL wlt_lowpass_filt_localbox(u_aux(:,1:dim+1),dim+1,MAX(1,j_lev-2), 1)
           velo(:,1:dim) = u_aux(:,1:dim) 
           temp(:)       = u_aux(:,dim+1)  
           u(:,n_den)    = pres(:)/R_in(Nspec)/temp(:)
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



  IF(.NOT. first_call) THEN 
  !IF(user_debug .AND. it > 1) THEN 
    tmp_xphys = 0.0_pr

    IF(dim .EQ. 3) THEN
       min_w = MINVAL(u(:,n_mom(3))/u(:,n_den)); tmp1 = min_w
       max_w = MAXVAL(u(:,n_mom(3))/u(:,n_den)); tmp2 = max_w
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)

       IF (tmp1 == min_w) THEN
         i = MINLOC( u(:,n_mom(3))/u(:,n_den), DIM=1)
         WRITE(*, '(A, 3(1x, es15.7))'), 'min_w at', u(i, n_map(1:dim))
       END IF

       IF (tmp2 == max_w) THEN
         i = MAXLOC( u(:,n_mom(3))/u(:,n_den), DIM=1)
         WRITE(*, '(A, 3(1x, es15.7))'), 'max_w at', u(i, n_map(1:dim))
       END IF
    END IF

    p_min = MINVAL(u(:,n_prs)); tmp1_old = p_min
    p_max = MAXVAL(u(:,n_prs)); tmp2_old = p_max
    CALL parallel_global_sum( REALMINVAL = p_min )
    CALL parallel_global_sum( REALMAXVAL = p_max )

    IF (tmp1_old == p_min) THEN
      i = MINLOC( u(:,n_prs), DIM=1)
      WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
           'p min at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, T and mut', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_temp), u(i,n_var_mu_t)
      tmp_xphys = u(i,n_map(1))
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

    IF(par_rank == 0) THEN 
        PRINT *, '*********************************************************'
        PRINT *, 'rho min       ', tmp1,                       'rho max        ', tmp2 
        PRINT *, 'p   min       ', p_min,                      'p   max        ', p_max
        PRINT *, 'T   min       ', T_min,                      'T   max        ', T_max
        PRINT *,'**********************************************************'
        IF(dim .EQ.3)PRINT *, 'min/max w = ',min_w, max_w
        PRINT *,'**********************************************************'
    END IF

    IF (hypermodel .NE. 0) THEN
 
      IF(p_min .LE. 0.1_pr .AND. tmpl) THEN
        hyper_it = 0
        hyper_it_limit = 10

        CALL parallel_global_sum (REAL = tmp_xphys)
        visc_zone_phys(1,1) = tmp_xphys - 0.05_pr
        visc_zone_phys(2,1) = tmp_xphys + 0.05_pr
        IF(par_rank .EQ. 0) PRINT *, 'Hyperbolic Module activated.'
      END IF

      IF(hyper_it .LT. hyper_it_limit) THEN 
        tmpl = .FALSE.
      ELSE
        tmpl = .TRUE.
      END IF
   
    END IF !hypermodel

  END IF !first_call

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 

    IF( (filter_field .OR. filter_box) .AND. ( filter_it .LT. filter_it_limit ) ) filter_it = filter_it + 1 

    first_call = .FALSE.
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
  ! MINMAX_X    - collapse field computational coordinates to the y-z plane with MIN/MAX x (-1: MIN x, 1: MAX x)
  ! MINMAX_Y    - collapse field computational coordinates to the z-x plane with MIN/MAX y (-1: MIN y, 1: MAX y)
  ! MINMAX_Z    - collapse field computational coordinates to the x-y plane with MIN/MAX z (-1: MIN z, 1: MAX z)
  SUBROUTINE add_smooth_noise( field, nloc, number_points, scale, seed_input, DEFINE_X, DEFINE_Y, DEFINE_Z, MINMAX_X, MINMAX_Y, MINMAX_Z )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nloc, number_points, seed_input
    REAL (pr), DIMENSION(nloc), INTENT(INOUT) :: field
    REAL (pr), INTENT (IN) :: scale
    REAL (pr), OPTIONAL, INTENT (IN) :: DEFINE_X, DEFINE_Y, DEFINE_Z
    INTEGER, OPTIONAL, INTENT (IN)   :: MINMAX_X, MINMAX_Y, MINMAX_Z

    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    REAL (pr), DIMENSION(3) :: x_loc
    REAL (pr), DIMENSION(nwlt,1:dim) :: x_aux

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

      x_aux = x
      IF( PRESENT(MINMAX_X) .AND. MINMAX_X ==-1) x_aux(:,1) = xyzlimits(1,1)
      IF( PRESENT(MINMAX_X) .AND. MINMAX_X == 1) x_aux(:,1) = xyzlimits(2,1)
      IF(dim .LE. 2) THEN
        IF( PRESENT(MINMAX_Y) .AND. MINMAX_Y ==-1) x_aux(:,2) = xyzlimits(1,2)
        IF( PRESENT(MINMAX_Y) .AND. MINMAX_Y == 1) x_aux(:,2) = xyzlimits(2,2)
      END IF
      IF(dim .LE. 3) THEN
        IF( PRESENT(MINMAX_Z) .AND. MINMAX_Z ==-1) x_aux(:,3) = xyzlimits(1,3)
        IF( PRESENT(MINMAX_Z) .AND. MINMAX_Z == 1) x_aux(:,3) = xyzlimits(2,3)
      END IF

      ! Scale and generate point
      DO iloc = 1,nloc
        field(iloc) = field(iloc) + ( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * scale * EXP( - (SUM( ( x_aux(iloc,1:dim) - x_loc(1:dim))**2 ))/ ( 2.0_pr*MINVAL(h(1,1:dim)/2.0_pr**(j_mx - 1)))   )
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

  SUBROUTINE inflow_aux_fields(u_aux, distance, nlocal, ne_local, jlev)
    IMPLICIT NONE
    REAL (pr), DIMENSION(nlocal, ne_local) :: u_aux
    REAL (pr), DIMENSION(nlocal), INTENT(IN) :: distance
    INTEGER, INTENT(IN) :: nlocal, ne_local, jlev

    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileU, bnd_profileRho, bnd_profileEng
    INTEGER, SAVE :: n_profileUV = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr
    LOGICAL, SAVE :: header_flag = .TRUE.

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER              :: j_df, wlt_type, j, k, imin, i_field, i
    REAL(pr) :: V1, V2, NUT, tmp1, tmp2, props_loc

      IF (header_flag) THEN
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileU, 'profiles_RANS_U')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileRho, 'profiles_RANS_Rho')
        CALL bnd_coords_input(R1, R2, n_profileUV, bnd_profileEng, 'profiles_RANS_Eng')
        header_flag = .FALSE.
      END IF

      u_aux = 0.0_pr
      ! Velocity profiles consistent with the inflow BC. 
      IF (dim .GE. 2) THEN
        DO j = 1, jlev
           DO face_type = 0, 3**dim - 1
              DO wlt_type = MIN(j-1,1),2**dim-1
                 DO j_df = j, jlev
                    DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                       i_field = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           imin = MINLOC(ABS(distance(i_field) - bnd_profileU(1:n_profileUV,1)), DIM = 1)
                           V1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileU,   distance(i_field))
                           tmp1 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileRho, distance(i_field))
                           tmp2 = interpolate_bnd_coords(imin, n_profileUV, bnd_profileEng, distance(i_field))

                           u_aux(i_field,n_den) = tmp1
                           u_aux(i_field,n_mom(1)) = V1
                           u_aux(i_field,n_mom(2)) = 0.0_pr
                           u_aux(i_field,n_mom(dim)) = 0.0_pr
                           u_aux(i_field,n_eng)    = tmp2
                       
                    END DO
                 END DO
              END DO
           END DO
        END DO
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

