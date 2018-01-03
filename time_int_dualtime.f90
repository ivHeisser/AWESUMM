MODULE dualtime_mod
  USE precision
  USE main_vars
  USE wlt_vars
  USE util_vars
  USE wavelet_filters_mod
  USE wavelet_filters_vars
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE share_kry
  USE sizes
  USE elliptic_mod
  USE pde
  USE share_consts
  USE parallel
  USE default_mod
  USE user_case
  USE SGS_incompressible
  USE equations_compressible
  USE URANS_compressible
  USE hyperbolic_solver
  USE io_3d_vars
  USE io_3D
  USE curvilinear 
  USE curvilinear_mesh 
  USE dualtime_setup_mod
  USE error_handling
  USE time_int_cn_mod

  IMPLICIT NONE

  REAL (pr), DIMENSION(:), ALLOCATABLE, PRIVATE :: &
        u_prev_phystime, &   ! u at previous physical time
        rhs_prev_phystime, & ! RHS at previous physical time
        u_pprev_phystime  ! u at second previous physical time

CONTAINS

!--************************************************************************ 
!--Begin dual time step subroutines
!--************************************************************************

SUBROUTINE time_adv_dualtime (t_local)
  USE share_kry
  USE precision
  USE util_vars
  USE pde
  USE share_consts
  USE variable_mapping
  USE field !u
  IMPLICIT NONE

  REAL (pr),                       INTENT (INOUT) :: t_local
  INTEGER :: ie, shift
  LOGICAL, SAVE :: first_call = .TRUE.

  !REAL(pr) :: tmp1, tmp2, tmp3

  !Convert previous physical time integrated variables into 1D flat array
  !Note that nwlt may change after grid adaptation every pseudo-time step 
  n = nwlt * n_integrated 
  ne = n_integrated       ! needed in user_rhs
  ng = nwlt               ! needed in user_rhs

  !--Allocate array for velocity at previous time step
  IF (physic_time_integration_scheme == 2) THEN
    IF (ALLOCATED(u_pprev_phystime)) DEALLOCATE(u_pprev_phystime) !for BDF2 scheme
    ALLOCATE (u_pprev_phystime(1:n)) !for BDF2 scheme
  END IF

  IF (ALLOCATED(u_prev_phystime)) DEALLOCATE(u_prev_phystime) 
  ALLOCATE (u_prev_phystime(1:n))

  IF (physic_time_integration_scheme == 1) THEN
    IF (ALLOCATED(rhs_prev_phystime)) DEALLOCATE(rhs_prev_phystime) !for C-N scheme
    ALLOCATE (rhs_prev_phystime(1:n)) !for C-N scheme
  END IF

  IF (first_call) THEN
    !--Save old variables at previous physical timestep
    DO ie = 1, n_integrated
       shift = (ie-1)*nwlt
       IF (physic_time_integration_scheme == 2) &
       u(1:nwlt,n_den_pprev+(ie-1)) = u(1:nwlt,ie) !initialize second previous physical time variables before going to pseudo-time loop !for BDF2 scheme

       u(1:nwlt,n_den_prev+(ie-1)) = u(1:nwlt,ie)  !initialize previous physical time variables before going to pseudo-time loop 

       IF (physic_time_integration_scheme == 1) &
       u_prev_phystime(shift+1:shift+nwlt) = u(1:nwlt,n_den_prev+(ie-1)) !for C-N scheme at first call
    END DO
    IF (physic_time_integration_scheme == 2) THEN 
       CALL time_adv_cn (u(1:nwlt,1:n_integrated), u(1:nwlt,n_var_pressure), nwlt, t_local) !for BDF2 scheme
    END IF
    IF (physic_time_integration_scheme == 1) THEN 
       !--Save old rhs at previous physical timestep
       rhs_prev_phystime = user_rhs(u_prev_phystime,u(:,n_var_pressure)) !for C-N scheme at first call
       CALL pseudo_time_loop(100, tol1, SCL=scl_global(1:n_integrated))  !for C-N shceme at first call
       t_local = t_local + dt
    END IF
    first_call = .FALSE.
  ELSE 
    !--Save old variables at last two previous physical timestep
    DO ie = 1, n_integrated
       shift = (ie-1)*nwlt
       IF (physic_time_integration_scheme == 2) THEN
       u(1:nwlt,n_den_pprev+(ie-1)) = u(1:nwlt,n_den_prev+(ie-1)) !update second previous physical time variables before going to pseudo-time loop !for BDF2 scheme
       u_pprev_phystime(shift+1:shift+nwlt) = u(1:nwlt,n_den_pprev+(ie-1)) !for BDF2 scheme
       END IF
       u(1:nwlt,n_den_prev+(ie-1)) = u(1:nwlt,ie) !update previous physical time variables before going to pseudo-time loop
       u_prev_phystime(shift+1:shift+nwlt) = u(1:nwlt,n_den_prev+(ie-1))
    END DO
    !--Save old rhs at previous physical timestep
    IF (physic_time_integration_scheme == 1) &
    rhs_prev_phystime = user_rhs(u_prev_phystime,u(:,n_var_pressure)) !for C-N scheme
    CALL pseudo_time_loop(100, tol1, SCL=scl_global(1:n_integrated)) 
    t_local = t_local + dt
  END IF

END SUBROUTINE time_adv_dualtime

SUBROUTINE pseudo_time_loop(len, tol, SCL)
  USE field !u
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: len
  REAL (pr), INTENT(IN) :: tol
  REAL (pr), DIMENSION (n_integrated), INTENT (IN), OPTIONAL :: SCL
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: res 
  REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: q_local

  INTEGER :: j_lev_a , j_lev_old
  INTEGER , DIMENSION(3) :: nxyz_a

  REAL (pr) :: dtau, tau, error, error0, error_scale, floor, cfl_pseudo
  REAL (pr) :: tmp1, tmp2  ! parallel debug info
  INTEGER   :: itau, ie, io_status, shift
  LOGICAL :: new_grid, dtau_changed=.TRUE.
  LOGICAL :: tmpl

  !*************************************************************
  !  BEGIN PSEUDO TIME INTEGRATION LOOP
  !*************************************************************
  IF (par_rank.EQ.0) WRITE (6,'("Start Pseudo Time Integration"/)')
  new_grid = .TRUE.
  
  !*********** Initial Conditions ************
  itau = 0 ; tau = 0.0_pr ;

  IF( ALLOCATED(res) )       DEALLOCATE( res )
  ALLOCATE(res(nwlt*n_integrated))

  res = res_rhs(u(1:nwlt,1:n_integrated),u(:,n_var_pressure),dt)

  floor = 1.e-12_pr
  cfl_pseudo = 1.0_pr
  dtau = dtau_original
  DO
     !--------------------- checking the error --------------------
     error = 0.0_pr

     DO ie = 1, n_integrated
        shift = (ie-1) * nwlt

        tmp1 = SUM( u(1:nwlt,ie)**2*dA )
        CALL parallel_global_sum( REAL=tmp1 )
        error_scale = tmp1/sumdA_global
        IF(error_scale < floor) error_scale = 1.0_pr
        
        !use of optional scaling argument.  Need to ensure since one variable can be exactly zer like in Poiseulle flow
        IF( PRESENT(SCL) ) error_scale = MAX(error_scale, SCL(ie)**2)
        !note res is already normalized by diag, so it measures error in u
        tmp1 = SUM(res(shift+1:shift+nwlt)**2*dA)
        CALL parallel_global_sum( REAL=tmp1 )
        tmp1 = tmp1/sumdA_global
        error = error + tmp1/ error_scale 
        
     END DO
     
     error = SQRT( error/REAL(n_integrated) )
     IF(itau .EQ. 0) error0 = error

     error = error/error0
     IF (par_rank .EQ. 0) WRITE (6,'("itau ",i3,1x," dtau = ",es11.4," cfl_pseudo = ",es11.4," l2 error0 = ",es11.4," l2 error/error0 = ",es11.4)') &
        itau, dtau, cfl_pseudo, error0, error

     ! tmpl == do continue
     tmpl = .NOT.( (error <= tol .OR. itau==len) )
     CALL parallel_global_sum( LOGICALOR=tmpl )
     IF ( .NOT.tmpl ) EXIT
     !-------------------------------------------------------------
     
     itau = itau + 1
     
     !
     ! Setup up any model filter masks needed 
     !
     IF(  sgsmodel >= 1  .OR. ExplicitFilter .OR. ExplicitFilterNL ) THEN
        IF (par_rank.EQ.0 .AND. verb_level.GT.0) PRINT *,'Finding mdl filter masks '
        
        CALL make_mdl_filts( u(1:nwlt,1:n_integrated), n_integrated, scl_global, &
             mdl_filt_type_grid, mdl_filt_type_test ) 
        
        IF (par_rank.EQ.0 .AND. verb_level.GT.0) THEN
           PRINT *,'In main() '
           PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
           PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
           PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
        END IF
     END IF


     !
     ! Apply grid filter if an explicit filter is called for 
     !
     IF ( ExplicitFilter ) THEN
        IF (par_rank.EQ.0 .AND. verb_level.GT.0) PRINT *,'Apply grid filter as an explicit filter'
        
        CALL mdl_filt_by_type(u(1:nwlt,1:n_integrated),n_integrated,GRIDfilter)
        
        IF(par_rank.EQ.0.AND.GRIDfilter == MDL_FILT_LPlocal) THEN
           WRITE(*,'("WARNING: low pass filter is not a projection filter and should not be used to explicitly filter u")')
        END IF
     END IF

     !
     ! Calculate any SGS model forcing
     ! 
     IF(sgsmodel > 0 .AND. sgsmodel <= sgsmodel_max) THEN
        !-- SGS model step
        IF (par_rank.EQ.0 .AND. verb_level.GT.0) PRINT *,'--------------- SGS model step ---------------------'
        CALL sgs_model_setup( nwlt )
        IF(SGS_TimeIntegrationType /= 1 ) THEN
           CALL user_sgs_force(u(1:nwlt,1:n_integrated), nwlt) 
        ELSE IF(SGS_TimeIntegrationType == 1 .AND.  N_SGS_TimeIntegration < n_integrated ) THEN
           CALL user_sgs_force(u(1:nwlt,1:n_integrated), nwlt) 
           sgs_mdl_force(:,1:N_SGS_TimeIntegration) = 0.0_pr
        END IF
     ELSE IF(sgsmodel > sgsmodel_max) THEN
        !-- SGS model step
        IF (par_rank.EQ.0 .AND. verb_level.GT.0) PRINT *,'--------------- URANS compressible model step ---------------------'
        CALL URANS_compressible_model_setup( nwlt )
     END IF

     !
     ! Calculate hyperbolic module variables
     ! 
     IF(hypermodel /= 0) THEN
        !NOTE: arrays allocation could be modified, once the stuctrue of the code reorganized such that
        !      there is no mutual use of hyperbolic and user_case modules
        IF(ALLOCATED(c_sound))DEALLOCATE(c_sound)
        ALLOCATE ( c_sound(1:nwlt), STAT=io_status )
        CALL test_alloc( io_status, 'c_sound in main', nwlt )
        c_sound = user_sound_speed(u(1:nwlt,1:n_var),n_var, nwlt)
        CALL hyper_pre_process(u,nwlt,n_var,c_sound)
     END IF

     CALL user_pre_process

     ! conservative variables U -> primitive variables Q
     IF( ALLOCATED(q_local) )       DEALLOCATE( q_local )
     ALLOCATE(q_local(1:nwlt,1:n_integrated))
     CALL U2Q_full(q_local(1:nwlt,1:n_integrated),u(1:nwlt,1:n_integrated),nwlt,n_integrated)

     !tmp1 = SUM( ABS(q_local(:,n_den)-u(:,n_prs))*dA )
     !CALL parallel_global_sum( REAL = tmp1 )
     !IF(par_rank .EQ. 0) PRINT *, 'L1 norm of abs(q(prs)-u(prs)) in inner loop: ', tmp1/sumdA_global

     !tmp1 = SUM( ABS(q_local(:,n_eng)-u(:,n_temp))*dA )
     !CALL parallel_global_sum( REAL = tmp1 )
     !IF(par_rank .EQ. 0) PRINT *, 'L1 norm of abs(q(temp)-u(temp)) in inner loop: ', tmp1/sumdA_global

     !--Calculate cfl
     CALL pseudotime_cal_cfl (q_local(1:nwlt,1:n_integrated), cfl_pseudo, dtau)
     IF (cfl_pseudo>cflmax_pseudo) THEN !--Limit time step
        IF (par_rank.EQ.0) PRINT *,'WARNING: dtau being limited by cfl_pseudo>cflmax_pseudo: dtau, dtau_new',dtau , dtau * cflmax_pseudo/cfl_pseudo
        dtau = dtau * cflmax_pseudo/cfl_pseudo
        cfl_pseudo = cflmax_pseudo
        dtau_changed = .TRUE.
     ELSE IF( dtau_changed ) THEN
        dtau = MIN(1.5_pr*dtau, dtau * cflmax_pseudo/cfl_pseudo)
        IF (par_rank.EQ.0) PRINT *, 'dtau is increased toward original: dtau=',dtau 
        dtau_changed = .FALSE.
        IF( dtau < dtau_original) dtau_changed = .TRUE.
     END IF

     !
     !  pseudo time advancement -- currently use only RK3 or RK4
     !
     IF( pseudo_time_integration_method == TIME_INT_RK ) THEN   

        IF (RKtype_pseudo == 3) THEN 
           CALL pseudo_time_adv_rk3tvd (q_local(1:nwlt,1:n_integrated), q_local(1:nwlt,n_den), nwlt, dtau, tau) !q_local(:,n_den) = u(:, n_var_pressure)
        ELSE IF (RKtype_pseudo == 4) THEN 
           CALL pseudo_time_adv_rk4 (q_local(1:nwlt,1:n_integrated), q_local(1:nwlt,n_den), nwlt, dtau, tau)
        ELSE
           PRINT *,' Unsupported RK Type = ', RKtype
           PRINT *,' Exiting ...'
           CALL parallel_finalize; STOP
        END IF
     
     ELSE
        PRINT *,' Unsupported Pseudo Time Integration Method: pseudo_time_integration_method = ', pseudo_time_integration_method
        PRINT *,' Exiting ...'
        CALL parallel_finalize; STOP
     END IF

     ! primitive variables Q -> conservative variables U
     CALL Q2U_full(u(1:nwlt,1:n_integrated),q_local(1:nwlt,1:n_integrated),nwlt,n_integrated)

     CALL user_project (u(1:nwlt,1:n_integrated), q_local(1:nwlt,n_den), nwlt, 1) 
     
     CALL user_post_process

     !
     !============ Additional variables to base grid adaptation put here, e.g. u(1:nwlt,ie+1)
     !

     IF( n_var_additional > 0 ) CALL user_additional_vars( tau, 2 ) 
     IF ( hypermodel > 0 ) CALL hyper_additional_vars(u(1:nwlt,1:n_var),nwlt,u(1:nwlt,1)*0.0_pr,1)
     !IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) CALL write_curvilinear_mappings( user_mapping(nwlt,t) )  
     IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
        IF ( ANY( transform_dir(1:dim)*prd(1:dim) .EQ. 1 ) ) THEN
           CALL record_curvilinear_mapping( periodized_mapping(x,nwlt,tau,user_mapping) )  
           CALL record_Jij_mapping( form_linear_jacobian(x,nwlt,tau,user_mapping) )  
        ELSE
           CALL record_curvilinear_mapping( user_mapping(x,nwlt,tau) )  
        END IF
     END IF

     CALL user_scalar_vars( 1) !update any user defined scalar variables

     !!scales unchanged during pseudo time inner loop
     !CALL scales(2,u(1:nwlt,1:n_var) , nwlt, n_var, n_var_adapt(:,1),  &
     !     n_var_index(:),scl_global, scl_fltwt_global)

     !************ Forward Wavelet Transform ****************
     ! fwd wlt transform is done on adapted, interpolated and saved variables (if we are saving this time step)
     ! The inverse wlt transform at the end of the loop is only done on the interpolated variables
     ! 
     CALL c_wlt_trns_mask(u, u, n_var, n_var_interpolate(:,1), n_var_adapt(:,1), .TRUE. ,&
          .FALSE., nwlt, &
          nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_FWD, DO_UPDATE_DB_FROM_U, DO_NOT_UPDATE_U_FROM_DB)

     
     !************ Analyzing wavelet coefficients ***************
     !*        Start grid adaptation criteria                   *
     !*    Coefficients below EPS threshold are set to zero     *
     !*                                                         *
     !***********************************************************

     !DG1206 adapt to new grid with values of u stil in db from above
     !DG1206 inverse trans at end of adapt grid and get values back into u


     CALL adapt_grid( 1  ,eps , j_lev_old, j_lev_a, j_mn, j_mx, nxyz_a, ij_adj,&
          adj_type, scl_global , new_grid)
     
     
     IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
        IF ( ALLOCATED( curvilinear_jacobian ) ) DEALLOCATE( curvilinear_jacobian )
        ALLOCATE(curvilinear_jacobian(dim,dim,nwlt), STAT=io_status)
        CALL test_alloc( io_status, 'Jacobian Mapping in main', nwlt )
        !curvilinear_jacobian = form_curvilinear_jacobian(user_mapping(nwlt,t),nwlt)
        curvilinear_jacobian = form_curvilinear_jacobian( x, nwlt, tau, .TRUE., user_mapping )
     END IF 

     !--Update weights for area/volume associated with each wlt collocation point
     CALL set_weights()

     !Convert previous physical time integrated variables into 1D flat array
     !Note that nwlt may change after grid adaptation every pseudo-time step 
     n = nwlt * n_integrated 
     ne = n_integrated       ! needed in user_rhs
     ng = nwlt               ! needed in user_rhs

     !--Allocate array for velocity at second previous time step
     IF (physic_time_integration_scheme == 2) THEN 
       IF (ALLOCATED(u_pprev_phystime)) DEALLOCATE(u_pprev_phystime) !for BDF2 scheme
       ALLOCATE (u_pprev_phystime(1:n)) !for BDF2 scheme
     END IF

     !--Allocate array for velocity at previous time step
     IF (ALLOCATED(u_prev_phystime)) DEALLOCATE(u_prev_phystime) 
     ALLOCATE (u_prev_phystime(1:n))
     
     IF (physic_time_integration_scheme == 1) THEN 
       IF (ALLOCATED(rhs_prev_phystime)) DEALLOCATE(rhs_prev_phystime) !for C-N scheme
       ALLOCATE (rhs_prev_phystime(1:n)) !for C-N scheme
     END IF

     !--Save old variables at two previous physical timesteps
     DO ie = 1, n_integrated
        shift = (ie-1)*nwlt
        IF (physic_time_integration_scheme == 2) &
        u_pprev_phystime(shift+1:shift+nwlt) = u(1:nwlt,n_den_pprev+(ie-1)) !second previous physical time variables in u are only interpolated for new adaptive grids. They have no actual change each pseudo-time step !for BDF2 scheme
        u_prev_phystime(shift+1:shift+nwlt) = u(1:nwlt,n_den_prev+(ie-1)) !previous physical time variables in u are only interpolated for new adaptive grids. They have no actual change each pseudo-time step
     END DO

     !--Save old rhs at previous physical timestep
     IF (physic_time_integration_scheme == 1) &
     rhs_prev_phystime = user_rhs(u_prev_phystime,u(:,n_var_pressure)) !for C-N scheme

     !
     ! Check is either dt < dtmin or
     ! cfl < cflmin
     !
     IF( dtau < dtmin ) THEN
        IF (par_rank.EQ.0) PRINT *,'Error, dtau < dtmin, Exiting pseudo loop...'
        EXIT !exit pseudo loop
     END IF

     IF (cfl_pseudo < cflmin) THEN
        IF (par_rank.EQ.0) PRINT *,'Error, cfl_pseudo < cflmin, Exiting pseudo loop...'
        EXIT !exit pseudo loop
     END IF
     
     ! The following call is needed on unpatched absoft compiler to make it release memory
#ifdef COMPILER_UNPATCHED_ABSOFT
     call release_cache()
#endif 

     IF( ALLOCATED(res) )       DEALLOCATE( res )
     ALLOCATE(res(nwlt*n_integrated))
     
     ! Recalculate residual
     res = res_rhs(u(1:nwlt,1:n_integrated),q_local(:,n_den),dt)
     
  END DO
  !*************************************************************
  !  END PSEUDO TIME INTEGRATION LOOP
  !*************************************************************

END SUBROUTINE pseudo_time_loop

SUBROUTINE pseudotime_cal_cfl (ulocal, cfl_out, dtau)
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
  !USE field !u
  USE curvilinear 
  USE curvilinear_mesh 
  IMPLICIT NONE
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
  REAL (pr),                                INTENT (IN)    :: dtau
  INTEGER                    :: i
  REAL (pr), DIMENSION(nwlt,dim) :: cfl_nonl, cfl_conv
  REAL (pr), DIMENSION(nwlt)     :: cfl_time
  REAL (pr), DIMENSION(nwlt,dim) :: v, v_nonl
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr
  REAL (pr), DIMENSION(dim) :: delxyz
  REAL (pr) :: CFLconv, CFLnonl, CFLtime, gamm

  REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old
  INTEGER :: ie, shift, i_maxloc(1:2)

  cfl_out = 1e-12_pr

  gamm = cp_in(Nspec)/(cp_in(Nspec)-R_in(Nspec))

  CALL get_all_local_h (h_arr)

  !Calculate characteristic velocity vector (eigenvalues lambda1, lambda2) of the preconditioned system 
  !ABS(0.5*(u_i*(1+gamm*M^2) +/- sqrt(u_i^2*(1-gamm*M^2)^2+4*gamm*R*T))) < 0.5*(ABS(u_i*(1+gamm*M^2)) + sqrt(u_i^2*(1-gamm*M^2)^2+4*gamm*R*T)) (|a+b| < |a| + |b|)
  !Note that ulocal are primitive variables.
  DO i=1,dim
    v_nonl(:,i) = delta(:)*(0.5_pr*(ABS(ulocal(:,n_mom(i))*(1.0_pr+1.0_pr/F_compress)) + &
                 SQRT(ulocal(:,n_mom(i))**2*(1.0-1.0/F_compress)**2+4.0_pr*gamm*R_in(Nspec)*ulocal(:,n_eng))))
    v(:,i)   = delta(:)*ulocal(:,n_mom(i))
  END DO

  !IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
  !   DO i=1,dim
  !      cfl_nonl(:,i) = ( v_nonl(:,i) * SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) ) ) * dtau/h_arr(i,:)
  !   END DO
  !ELSE
  !   DO i=1,dim
  !      cfl_nonl(:,i) = v_nonl(:,i) * dtau/h_arr(i,:)
  !   END DO
  !END IF

  ! Calculate contravarient of velocity vector to alighn with local computational coordinates. Note that ulocal are primitive variables.
  v_nonl(:,1:dim) = transform_vector_to_comp( v_nonl(:,1:dim) )
  DO i=1,dim
  cfl_nonl(:,i) = ( v_nonl(:,i)        ) * dtau/h_arr(i,:)
  END DO
  v(:,1:dim) = transform_vector_to_comp( v(:,1:dim) )
  DO i=1,dim
  cfl_conv(:,i) = ( ABS(v(:,i))        ) * dtau/h_arr(i,:)
  END DO

  ! CFL of the physical time derivative term
  cfl_time(:) = delta(:) * dtau/dt

  CFLnonl = MAXVAL(cfl_nonl(:,:))
  CALL parallel_global_sum(REALMAXVAL=CFLnonl)
  CFLconv = MAXVAL(cfl_conv(:,:))
  CALL parallel_global_sum(REALMAXVAL=CFLconv)
  CFLtime = MAXVAL(cfl_time(:)); 
  CALL parallel_global_sum(REALMAXVAL=CFLtime)

  cfl_out = MAX(cfl_out, CFLnonl, CFLconv, CFLtime)

  !IF ( ( use_freund_damping .OR. use_freund_convect) .AND. pseudo_time_integration_method == TIME_INT_RK ) THEN
  !cfl_out = MAX( cfl_out, freund_cal_cfl(dtau) )
  !END IF 

  IF (par_rank.EQ.0) THEN
     PRINT *, '*******************************************************************************'
     PRINT *, 'CFL_pseudo    = ', cfl_out, 'CFL_nonl    = ', CFLnonl
     PRINT *, 'CFL_conv      = ', CFLconv, 'CFL_time    = ', CFLtime
     PRINT *, '*******************************************************************************'
  END IF

END SUBROUTINE pseudotime_cal_cfl

SUBROUTINE pseudo_time_adv_rk4 (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  USE variable_mapping
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu, uu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep',nttl )
  IF (ALLOCATED(u_for_BCs)) DEALLOCATE(u_for_BCs)
  ALLOCATE (u_for_BCs(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_for_BCs',nttl )


  u_prev_timestep = u 

  currhs = RK_rhs (u_prev_timestep,p,dt)  !f_n !Note dt here is physical dt
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u*
  u_for_BCs = curu 
  CALL project_BC (curu, meth)
  u      = currhs !f_n  

  currhs = RK_rhs (curu, p, dt) !f*
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u**
  u_for_BCs = curu
  CALL project_BC (curu, meth)
  u      = u + 2*currhs !f_n + 2f*
 
  currhs = RK_rhs (curu, p, dt) !f**
  curu   = u_prev_timestep + ddt*currhs !u***
  u_for_BCs = curu
  CALL project_BC (curu, meth)
  u      = u + 2*currhs !f_n + 2f* + 2f**

  currhs = RK_rhs (curu, p, dt) !f***
  u      = u_prev_timestep + ddt/6.0_pr*(u + currhs) !u_n + dt/6*(f_n + 2f* + 2f** + f***)
  u_for_BCs = u
  CALL project_BC (u, meth)
  
  t_local = t_local + ddt
END SUBROUTINE pseudo_time_adv_rk4

SUBROUTINE pseudo_time_adv_rk3tvd (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  USE variable_mapping
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep',nttl )
  IF (ALLOCATED(u_for_BCs)) DEALLOCATE(u_for_BCs)
  ALLOCATE (u_for_BCs(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_for_BCs',nttl )


  u_prev_timestep = u

  currhs = RK_rhs (u_prev_timestep,p, dt)  !f_n
  curu   = u_prev_timestep + ddt*currhs !u*
  u_for_BCs = curu
  CALL project_BC (curu, meth)

  currhs = RK_rhs (curu, p, dt) !f*
  curu   = (3.0_pr*u_prev_timestep + curu + ddt*currhs)/4.0_pr !u** = 3/4.u_n + 1/4.u* + dt/4.f*
  u_for_BCs = curu
  CALL project_BC (curu, meth)

  currhs = RK_rhs (curu, p, dt) !f**
  u      = (u_prev_timestep + 2.0_pr*(curu + ddt*currhs))/3.0_pr !1/3.u_n + 2/3.u** + 2/3.dt.f**
  u_for_BCs = u
  CALL project_BC (u, meth)
  
  t_local = t_local + ddt
END SUBROUTINE pseudo_time_adv_rk3tvd

FUNCTION RK_rhs (Qvec,scalar,ddt)
  IMPLICIT NONE
  REAL (pr), DIMENSION (n), INTENT(IN) :: Qvec !primitive variables Q
  REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
  REAL (pr), INTENT(IN) :: ddt
  REAL (pr), DIMENSION (n) :: Uvec !conservative variables U
  REAL (pr), DIMENSION (n) :: res_rhs_local
  REAL (pr), DIMENSION (n) :: RK_rhs

  REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old
  INTEGER :: ie, shift, i

  !DO ie = 1, ne
  !  shift = (ie-1)*ng
  !  !tmp1 = MINVAL(Qvec(shift+1:shift+ng)); tmp1_old = tmp1
  !  !tmp2 = MAXVAL(Qvec(shift+1:shift+ng)); tmp2_old = tmp2
  !  !CALL parallel_global_sum( REALMINVAL = tmp1 )
  !  !CALL parallel_global_sum( REALMAXVAL = tmp2 )

  !  !IF (tmp1_old == tmp1) THEN
  !  !  i = MINLOC(Qvec(shift+1:shift+ng), DIM=1)
  !  !  PRINT *, 'Uvec ie',ie,' min', tmp1!, ' at', u(i, n_map(1:dim))
  !  !END IF

  !  !IF (tmp2_old == tmp2) THEN
  !  !  i = MAXLOC(Qvec(shift+1:shift+ng), DIM=1)
  !  !  PRINT *, 'Uvec ie',ie,' max', tmp2!, ' at', u(i, n_map(1:dim))
  !  !END IF
  !  CALL print_extrema( Qvec(shift+1:shift+ng), ng, 'Qvec in RK_rhs')
  !END DO
  !IF(par_rank .EQ. 0) PRINT *, '**************************************'

  CALL Q2U_full(Uvec,Qvec,ng,ne) !Q (i.e. Qvec) -> U (i.e. Uvec)

  !RK_rhs = res_rhs(Uvec,scalar,ddt)

  !P*res_rhs -- low mach number preconditioning operator on res_rhs
  res_rhs_local = res_rhs(Uvec,scalar,ddt) !residual rhs in terms of U
  CALL Low_Ma_P(RK_rhs,res_rhs_local,Qvec,ng,ne)
  IF ( sgsmodel == compressible_SA ) CALL Low_Ma_P_SA(RK_rhs,res_rhs_local,Qvec,ng,ne)

  !further preconditioning, resulting in all the eigenvalues of the system RK_rhs
  !obtained above multiplied by a factor of local grid space delta (i.e. cubic
  !root volume (3D) or square root area (2D), delta defined from URANS_compressible_model_setup)
  DO ie = 1, ne
    shift = (ie-1)*ng
    RK_rhs(shift+1:shift+ng) = delta(1:ng)*RK_rhs(shift+1:shift+ng)
  END DO
  
END FUNCTION RK_rhs

FUNCTION res_rhs(Uvec,scalar,ddt)
  IMPLICIT NONE
  REAL (pr), DIMENSION (n), INTENT(IN) :: Uvec 
  REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
  REAL (pr), INTENT(IN) :: ddt
  REAL (pr), DIMENSION (n) :: res_rhs, cur_rhs
  REAL (pr), DIMENSION (n) :: rhs_BC_local
  REAL (pr) :: tmp1
  INTEGER :: ie, shift

  !cur_rhs = user_rhs(Uvec, scalar)
  !res_rhs = cur_rhs

  cur_rhs  = user_rhs(Uvec, scalar)

  !Crank-Nicolson scheme (C-N, i.e. trapezoidal implicit)
  IF (physic_time_integration_scheme == 1) res_rhs  = cur_rhs - (2.0_pr/ddt*(Uvec - u_prev_phystime) - rhs_prev_phystime)

  !Three-step backward difference implicit scheme (BDF2)
  IF (physic_time_integration_scheme == 2) res_rhs  = cur_rhs - 1.0_pr/ddt*(1.5_pr*Uvec - 2.0_pr*u_prev_phystime + 0.5*u_pprev_phystime)
 
  !DO ie = 1, ne
  !  shift = (ie-1)*ng
  !  IF (par_rank .EQ. 0) PRINT *, '******* ie', ie
  !  CALL print_extrema( u_pprev_phystime(shift+1:shift+ng), ng, 'u_pprev_phystime in res_rhs')
  !  CALL print_extrema( u_prev_phystime(shift+1:shift+ng), ng, 'u_prev_phystime in res_rhs')
  !  CALL print_extrema( Uvec(shift+1:shift+ng), ng, 'Uvec in res_rhs')
  !END DO

  !DO ie = 1, ne
  !  shift = (ie-1)*ng
  !  CALL print_extrema( cur_rhs(shift+1:shift+ng), ng, 'cur_rhs in res_rhs')

  !  tmp1 = SUM( cur_rhs(shift+1:shift+ng) )
  !  CALL parallel_global_sum( REAL = tmp1 )
  !  IF(par_rank .EQ. 0) PRINT *, 'sum of cur_rhs in func res_rhs: ', tmp1
  !END DO

  !tmp1 = SUM( res_rhs(:) )
  !CALL parallel_global_sum( REAL = tmp1 )
  !IF(par_rank .EQ. 0) PRINT *, 'sum of res_rhs in func res_rhs: ', tmp1
  
END FUNCTION res_rhs

!conversion from 1D flat version of conservative variables U to primitive variables Q
SUBROUTINE U2Q_full(Qlocal,Ulocal,nlocal,ne_local)
  IMPLICIT NONE
  REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: Qlocal
  REAL (pr), DIMENSION (nlocal*ne_local), INTENT(IN) :: Ulocal
  INTEGER, INTENT(IN) :: nlocal, ne_local

  !Qlocal = Ulocal

  Qlocal = 0.0_pr
  CALL U2Q(Qlocal, Ulocal, ng, ne)
  IF ( sgsmodel == compressible_SA ) CALL U2Q_SA(Qlocal, Ulocal, ng, ne)
END SUBROUTINE

!conversion from 1D flat version of primitive variables Q to conservative variables U
SUBROUTINE Q2U_full(Ulocal,Qlocal,nlocal,ne_local)
  IMPLICIT NONE
  REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: Ulocal
  REAL (pr), DIMENSION (nlocal*ne_local), INTENT(IN) :: Qlocal
  INTEGER, INTENT(IN) :: nlocal, ne_local

  !Ulocal = Qlocal

  Ulocal = 0.0_pr
  CALL Q2U(Ulocal, Qlocal, ng, ne)
  IF ( sgsmodel == compressible_SA ) CALL Q2U_SA(Ulocal, Qlocal, ng, ne)
END SUBROUTINE

SUBROUTINE project_BC (Qvec, meth)
  IMPLICIT NONE
  REAL (pr), DIMENSION (n), INTENT(INOUT) :: Qvec
  INTEGER, INTENT(IN) :: meth
  REAL (pr), DIMENSION (n) :: Uvec
  REAL (pr), DIMENSION (ng,ne) :: Uvec_tmp
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Qvec_b, Uvec_b
  REAL (pr), DIMENSION (n) :: rhs, RK_diag
  INTEGER :: ie, shift, nwlt_bdr
  LOGICAL :: set_boundaries

  Uvec = 0.0_pr
  CALL Q2U_full(Uvec,Qvec,ng,ne)

  !Imposing linear BCs (i.e. user_algebraic_BCs)
  set_boundaries = ( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) )
  IF (set_boundaries) THEN
    !nwlt_bdr = nwlt - nwlt_intrnl
    !IF(ALLOCATED(Qvec_b)) DEALLOCATE(Qvec_b)
    !ALLOCATE(Qvec_b(nwlt_bdr*ne))
    !IF(ALLOCATED(Uvec_b)) DEALLOCATE(Uvec_b)
    !ALLOCATE(Uvec_b(nwlt_bdr*ne))

    !DO ie = 1, ne
    !     shift = nwlt*(ie-1)
    !     Qvec_b(shift+1:shift+nwlt_bdr)  = Qvec(shift+nwlt_intrnl+1:shift+nwlt)
    !END DO
    !CALL Q2U_full(Uvec_b,Qvec_b,nwlt_bdr,ne) !Q (i.e. Qvec) -> U (i.e. Uvec)
    !DO ie = 1, ne
    !     shift = nwlt*(ie-1)
    !     Uvec(shift+nwlt_intrnl+1:shift+nwlt) = Uvec_b(shift+1:shift+nwlt_bdr)
    !END DO
    !!NOTE that only boundary points are converted. This is valid when only Dirhichlet BCs are used in user_algebraic_BC
    !!And all U2Q, Q2U conversions are made in poisewise manner.

    rhs = 0.0_pr  
    CALL user_algebraic_BC_rhs (rhs, ne, ng, j_lev)

    !Uvec = 0.0_pr
    !CALL Q2U_full(Uvec,Qvec,ng,ne)

    RK_diag = 0.0_pr
    CALL user_algebraic_BC (RK_diag, Uvec, ng, ne, j_lev, meth)
    rhs = rhs - RK_diag !f-Lu

    DO ie = 1, ne
       shift = nwlt*(ie-1)
       RK_diag(shift+nwlt_intrnl+1:shift+nwlt) = 1.0_pr
    END DO
    CALL user_algebraic_BC_diag (RK_diag, nwlt, ne, j_lev, meth)
    DO ie = 1, ne
       shift = nwlt*(ie-1)
       Uvec(shift+nwlt_intrnl+1:shift+nwlt)  = Uvec(shift+nwlt_intrnl+1:shift+nwlt) + rhs(shift+nwlt_intrnl+1:shift+nwlt)/RK_diag(shift+nwlt_intrnl+1:shift+nwlt)  
       !u_new = u_old + (f-Lu)/diag ... assumes that diagonal term is correct and there is no coupling
    END DO

    !DO ie = 1, ne
    !     shift = nwlt*(ie-1)
    !     Uvec_b(shift+1:shift+nwlt_bdr)  = Uvec(shift+nwlt_intrnl+1:shift+nwlt)
    !END DO
    !CALL U2Q_full(Qvec_b,Uvec_b,nwlt_bdr,ne) !U (i.e. Uvec) -> Q (i.e. Qvec)
    !DO ie = 1, ne
    !     shift = nwlt*(ie-1)
    !     Qvec(shift+nwlt_intrnl+1:shift+nwlt) = Qvec_b(shift+1:shift+nwlt_bdr)
    !END DO
    !!NOTE that only boundary points are converted. This is valid when only Dirhichlet BCs are used in user_algebraic_BC.
    !!And all U2Q, Q2U conversions are made in poisewise manner.

    !CALL U2Q_full(Qvec,Uvec,ng,ne)

  END IF !set_boundaries

  !Imposing non-linear BCs (i.e. inviscid and/or adiabatic BCs)
  shift=ng*(n_den-1)
  Uvec_tmp(1:ng,1:ne) = RESHAPE(Uvec(1:n), (/ng,ne/))
  CALL user_project (Uvec_tmp, Qvec(shift+1:shift+ng), nwlt, 1) 

  CALL U2Q_full(Qvec,Uvec,ng,ne)

END SUBROUTINE project_BC

!--********************************
!--End dual time step subroutines
!--********************************

END MODULE dualtime_mod
