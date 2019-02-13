!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011
!!$!****************************************************************************
!!$ c_diff_fast=>wlt_trns_mod in wavelet_3d_tree.f90
!!$



MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
  USE wlt_trns_mod !c_diff_fast in wavelet_3d_tree.f90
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
  USE multi_component_phase
  USE check_Drhs_and_Drhs_diag
  USE print_array
  USE freundBC

  IMPLICIT NONE
  !
  ! case specific variables
  !

  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: Lxyz
  REAL (pr), ALLOCATABLE, DIMENSION (:,:)   :: x_phys, x_phys_limits
  REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: coord   !coordinates of spherical voids
  INTEGER :: n_var_pressure  ! start of pressure in u array
  INTEGER :: nmsk, n_util
  LOGICAL ::  saveUtil  !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: modczn = .FALSE.


  LOGICAL :: dynamic_gravity
  REAL (pr), DIMENSION(20) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target                               !spatio-temporal averaged values


  REAL (pr) :: mesh_cluster_param ! mesh refining near the surface

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field
! Velocity BC
  INTEGER   :: velocity_profile = 0
  LOGICAL   :: accel_plates = .FALSE.
  REAL (pr) :: Time_accel = 10.0E+10_pr
  REAL (pr) :: U_bottom = 0.0_pr, U_top = 0.0_pr, U_front = 0.0_pr
  REAL (pr) :: U_bottom_max = 0.0_pr, U_top_max = 0.0_pr, U_front_max = 0.0_pr
  INTEGER   :: number_of_centers = 0, steps_delta_f = 5



! Area of bubbles and min lendth between each of them
  REAL (pr), ALLOCATABLE, DIMENSION(:) :: coor_min, coor_max
  REAL (pr) :: min_length
  INTEGER   :: N_loop_init !number of loop iterations



CONTAINS

   SUBROUTINE  user_setup_pde ( VERB )
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp
    INTEGER :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Compressible Channel Flow '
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

    CALL setup_mapping()
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations
    CALL compressible_finalize_setup_pde
    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask')
    n_util = get_index('Utility')
    n_util_eq = n_util
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       IF (adaptprs.GT.0)                    n_var_hyper(n_prs) = .TRUE.
       IF (adaptmom.GT.0 .AND. adaptvelonly) n_var_hyper(n_vel(1:dim)) = .TRUE.
       IF (adaptspc.GT.0 .AND. adaptspconly) n_var_hyper(n_son(1:Nspecm)) = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .TRUE.

    END IF
    CALL print_variable_registery( FULL=.TRUE.)

    IF (inject_source_term) p_inj => calc_Y_inj ! we share calc_Y_inj with  multi_component_phase_inject module
    p_frac => fraction_fun ! we share fraction_fun with  multi_component_phase_IC module

!================ Assymetry is put here to ensure that the same assymery is used all the time whetehr curvilinbear module is used or not
!**************** Predefine maximum assymetry allowed
!***********************************
         !CALL set_max_assymetry   ! from wlt_vars module

         nd_assym_high        = 0 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
         nd_assym_bnd_high    = 1 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
         nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high
         nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 ! Nd2_assym_bnd_high                                %
         nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low
         nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low
         nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low
         nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low
         !**********************************************************************************

         nd_assym = (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
         nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/)
         nd2_assym = (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
         nd2_assym_bnd = (/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/)

         DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
           n_assym_prdct(:,i)     = 0 !  N_assym_prdct for regualr wavelet transform       %
           n_assym_prdct_bnd(:,i) = 1 !  N_assym_prdct_bnd for regualr wavelet transform   %
           n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
           n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
         END DO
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

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    USE variable_mapping
    USE penalization
    USE parallel

    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), INTENT (INOUT) :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN)    :: t_local
    INTEGER,   INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, iter_fact
    INTEGER :: face_type, nloc
    INTEGER :: nwlt_total, nwlt_max
    INTEGER, DIMENSION (0:dim)  :: i_p_face
    INTEGER, DIMENSION (dim)    :: face
    INTEGER, DIMENSION (nlocal) :: iloc
    REAL (pr) :: volume_total
    REAL (pr) :: width, length_of_canal
    REAL (pr) :: floor = 1.0E-10_pr
    REAL (pr), DIMENSION (nlocal)      :: cv_m, f, u_temp
    REAL (pr), DIMENSION (nlocal,dim)   :: u_normals
    REAL (pr), DIMENSION (nlocal,Nspec) :: rho
    REAL (pr), DIMENSION (nlocal) :: LS_error, LS_error_old
    REAL (pr):: error_1, error_2, error_3, MinY, MaxY, tmp
    LOGICAL :: use_default
    LOGICAL, SAVE :: first_call = .TRUE.
    IF (first_call) CALL centers_of_spheres()
    delta = delta_f
    CALL reallocate_vector (YAll_prev, nlocal, Nspec)
    CALL reallocate_vector (x_phys, nlocal, dim)
    x_phys(:,:) = user_mapping(x, nlocal, t )

    width = x_phys_limits(2,2)-x_phys_limits(1,2)
    length_of_canal = x_phys_limits(2,1)-x_phys_limits(1,1)
    IF (par_rank.EQ.0) PRINT*,'length_of_canal=', length_of_canal, ' width=', width
    ! volume_total = SUM(dA)
    ! CALL parallel_global_sum(REAL = volume_total)
    ! IF(par_rank.EQ.0) PRINT *, 'INITIAL CONDITIONS VOLUME: ', volume_total
  !===============================================================================
  IF (IC_restart_mode > 0 ) THEN !in the case of restart
    CALL calc_YAll(u, YAll_prev)
    CALL fraction_avg1( cv_m, cv_in, YAll_prev )
  ELSE IF (IC_restart_mode.EQ.0) THEN
    !===============================================================================
    iter_fact = iter - 1
    IF (iter == -1) iter_fact = steps_delta_f
    IF (first_CALL) THEN
      IF (number_of_centers>0 .AND. par_rank.EQ.0) THEN
        print *, 'J_init_delta_in=', 1 + INT(LOG(LS_gamma*MINVAL(h(1,1:dim)/delta_in))/LOG(2.0_pr)), & !h(1:j_lev,1:dim), the coarsest computational mesh size
                 'J_init_delta_f =', 1 + INT(LOG(LS_gamma*MINVAL(h(1,1:dim)/delta_f ))/LOG(2.0_pr))
      END IF
    END IF

    !delta = delta_in*(delta_f/delta_in)**(MIN(REAL(iter_fact,pr)/REAL(steps_delta_f,pr), 1.0_pr))
    !IF (iter_fact.GE.steps_delta_f) delta = MAX(delta, LS_gamma*MINVAL(h(1,1:dim))/2.0_pr**(j_lev - 1))
    !delta = MAX(delta, delta_f) ! delta decreases monotonically. It should stop, when it reaches delta_f
    !IF(par_rank.eq.0) print*, 'delta_origin=', delta_in*(delta_f/delta_in)**(MIN(REAL(iter_fact,pr)/REAL(steps_delta_f,pr), 1.0_pr)), ', LS_delta=', LS_gamma*MINVAL(h(1,1:dim))/2.0_pr**(j_lev - 1)
    delta = LS_gamma*MINVAL(h(1,1:dim))/2.0_pr**(j_mx - 1)
    IF(par_rank.EQ.0) PRINT*, ' iter_fact=', iter_fact, ' delta=', delta

    IF (first_call.OR.inject_source_term) THEN
      u(:,n_temp)= 1.0_pr
      u(:,n_prs) = 1.0_pr ! initial guess
      first_call = .FALSE.
    END IF

    CALL fraction_fun(YAll_prev, f, nlocal, Nspec) ! generate YAll_prev and calculate f
    CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev, 'YAll_prev', Nspec)
    CALL PRINT_MINMAX_ARRAY(f, 'f')


    print*, 'UNCOMMENT YALL_prev reinitializing'
    IF (Nliq.EQ.1 .AND. Nspec>1 .AND. inject_source_term.EQ..FALSE.) THEN
      ! print*,'LS_gamma=', LS_gamma, ' par=', par_rank
      !!! check this!
      !-- for circle
      ! DO i =1, nlocal
      !    df(i,4)=(r-(SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2)))
      !    IF (ABS((x_cent-x(i,1))/(y_cent-x(i,2))) .LT. (x_cent-x1)/(y_cent-y1) .and. x(i,2) .lt. y_cent) THEN
      !       df(i,4) = MIN(SQRT((x1-x(i,1))**2+(y1-x(i,2))**2),SQRT((x4-x(i,1))**2+(y4-x(i,2))**2))
      !    END IF
      ! END DO
      ! ======== levelset
      u_temp(:) = YAll_prev(:,Nspec)
      LS_error_old = 1.0_pr
      DO i=1,N_loop_init
         CALL level_set_correction(u_temp, N_corr_steps_init, 1 , 1 , 0, u_normals, LS_error) ! LS_A_local, LS_B_local, LS_C_local
         error_1 = SUM(LS_error(:)**2)/REAL(nwlt,pr)
         error_2 = SUM(LS_error_old(:)**2)/REAL(nwlt,pr)
         error_3 = SUM(LS_error(:)*LS_error_old(:))/REAL(nwlt,pr)

         YAll_prev(:,Nspec) = (error_1 - error_3)*YAll_prev(:,Nspec)
         YAll_prev(:,Nspec) = YAll_prev(:,Nspec) + (error_2 - error_3)*u_temp(:)
         YAll_prev(:,Nspec) = YAll_prev(:,Nspec)/(error_1 + error_2 - 2.0_pr*error_3)

         LS_error = (error_1 - error_3)*LS_error_old
         LS_error = LS_error + (error_2 - error_3)*LS_error
         LS_error = LS_error /(error_1 + error_2 - 2.0_pr*error_3)

         error_1 = SUM(LS_error(:)**2)/REAL(nwlt,pr)
         PRINT*, 'n_loop_init is: ', i,' and the error is: ', SQRT(error_1)

         IF(SQRT(error_1) .LT. 1.0E-4_pr*eps*scl(n_spc(Nspecm)) .AND. i .GE. 5) EXIT
         LS_error_old = LS_error
         u_temp(:) = YAll_prev(:,Nspec)
      END DO
    END IF

    CALL PRINT_MINMAX_ARRAY(YAll_prev(:,Nspec), 'YAll_prev(:,Nspec)')
    IF (.NOT.inject_source_term) THEN
      tmp = ((dim-1.0_pr)*sigma(1,2)/obj_radius/Eu)
      if(par_rank.eq.0) print*, 'analytical pressure', 1.0_pr + tmp
      u(:,n_prs) = 1.0_pr + (1.0_pr - YAll_prev(:,Nspec))*tmp
      CALL initial_condition_surface_tension (u, YAll_prev, f, nlocal, ne_local, t_local, scl, scl_fltwt, iter, delta) ! calculating pressure
      CALL PRINT_MINMAX_ARRAY(u(:,n_prs), 'Pressure Min Max   ')
      CALL PRINT_MINMAX_ARRAY(u(:,n_temp),'Temperature Min Max')
    END IF

!==============================UNCHANGABLE======================================
    rho(:,:)   = Density(u(:,n_prs), u(:,n_temp), nlocal, is_gas=.TRUE., is_liq=.TRUE.)
    u(:,n_den) = 1.0_pr/SUM(YAll_prev/rho,DIM=2)
    IF (Nspec>1) THEN
      u(:,n_spc(1:Nspecm)) = SPREAD(u(:,n_den), DIM=2, NCOPIES=Nspecm)*YAll_prev(:,1:Nspecm)
    END IF
    IF (adaptspc  .GT. 0 .AND. adaptspconly .AND. Nspec>1 ) THEN
      u(:,n_son(1):n_son(Nspecm)) = YAll_prev(:,1:Nspecm)
    END IF


! Set Momentum and Energy
    DO i=1,dim
      u(:,n_mom(i)) = 0.0_pr
    END DO
    IF     (velocity_profile.EQ.0) THEN ! Flow with zero velocity
      u(:,n_mom(1:dim)) = 0.0_pr
    ELSEIF (velocity_profile.EQ.1) THEN ! Flow with velocity U_front
      u(:,n_mom(1)) = U_front
    ELSEIF (velocity_profile.EQ.2) THEN ! Linear distribution from U_bottom to U_top
      u(:,n_mom(1)) = (U_bottom + (U_top - U_bottom)*(x_phys(:,2) - x_phys_limits(1,2))/(x_phys_limits(2,2) - x_phys_limits(1,2)) )
    ELSEIF (velocity_profile.EQ.3) THEN ! Poiseuille flow
      u(:,n_mom(1)) = 1.5_pr*(1.0_pr-x_phys(:,2)**2)
    ELSEIF (velocity_profile.EQ.4) THEN ! In a bubble speed is zero
      WHERE(ANY(YAll_prev(:,1:Nspecm)>0.05_pr,DIM=2))
        u(:,n_mom(1)) = 0.0_pr
      ELSEWHERE
        u(:,n_mom(1)) = U_front
      END WHERE
    ELSEIF (velocity_profile.EQ.5) THEN ! Zero in the bulk, exponentially attenuates
      WHERE(x_phys(:,2)<=x_phys_limits(1,2)+0.3_pr*width)
        u(:,n_mom(1)) = U_bottom*EXP(-(x_phys(:,2)-x_phys_limits(1,2))/(0.04_pr*width))
      END WHERE
      WHERE(x_phys(:,2)>=x_phys_limits(2,2)-0.3_pr*width)
        u(:,n_mom(1)) = U_top*EXP( (x_phys(:,2)-x_phys_limits(2,2))/(0.04_pr*width))
      END WHERE
    ELSEIF(velocity_profile<0.AND.velocity_profile>4) THEN
      CALL error('There is no such velocity profile. Choose another velocity_profile')
    END IF
    u(:,n_mom(1)) = u(:,n_den)*u(:,n_mom(1))
    ! Set total energy
    CALL fraction_avg1( cv_m, cv_in, YAll_prev )
    u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_m*u(:,n_temp)
  END IF ! IC_restart_mode=0


  ! Initialize Freund zone
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN
    freund_damping_target(1:2,1:dim,n_den)    = 1.0_pr
    freund_damping_target(1:2,1:dim,n_mom(:)) = 0.0_pr
    freund_damping_target(1:2,1:dim,n_eng)    = cv_in(Nspec) !rho cv T
    freund_damping_active = .TRUE.
  END IF
  IF ( use_freund_convect ) THEN
    freund_convect_active = .TRUE.
  END IF


! introduce boundary conditions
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
          IF(face(2) == -1  ) THEN  !Left and Right - Full
            IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN  !Momentums
              u(iloc(1:nloc),ie)              =  0.0_pr     !no-slip
            ELSE IF(ie == n_mom(1)) THEN                    !Momentums
              u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*U_bottom  !slip
            ELSE IF(ie == n_eng) THEN
              u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_bottom**2)!temperatures u(iloc(1:nloc),n_temp)
            END IF
          ELSE IF(face(2) == 1  ) THEN  !Left and Right - Full
            IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN  !Momentums
              u(iloc(1:nloc),ie)              =  0.0_pr     !no-slip
            ELSE IF(ie == n_mom(1)) THEN                    !Momentums
              u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*U_top     !slip
            ELSE IF(ie == n_eng) THEN
              u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_top**2)!temperatures
            END IF
          END IF
        END IF
      END IF
    END DO
  END DO

  nwlt_max = nwlt
  nwlt_total = nwlt
  CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
  CALL parallel_global_sum(INTEGER=nwlt_total)
  IF (par_rank .EQ. 0) THEN
        PRINT *, '********************************************'
        PRINT *, '* j_lev = ',j_lev,        '  *'
        PRINT *, '* nwlt_g  = ', nwlt_total,  '  *'
        PRINT *, '* nwlt_max  = ', nwlt_max,  '  *'
        PRINT *, '********************************************'
  END IF
  IF (debug_eq_compr) THEN
    CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev,'YAll_prev',Nspec)
    CALL PRINT_MINMAX_ARRAY_2D_ANY(rho,'rho',Nspec)
    CALL PRINT_MINMAX_ARRAY(u(:,n_den),'u(:,n_den)')
  END IF
  CALL PRINT_MINMAX_ARRAY_2D_ANY(u,'uinit',ne_local)
  IF (par_rank .EQ. 0) PRINT*,'End user_initial_conditions'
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
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neumann BC are used, need to call
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    REAL (pr), DIMENSION (nlocal) :: cv_m
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (dim)   :: face
    INTEGER, DIMENSION (nwlt)  :: iloc

    ! Shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)

    ! If Neuman BC are used, need to call
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local) ! It can be improved

    i_p_face(0) = 1
    DO i=1,dim
      i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO ie = 1, ne_local
      shift = nlocal*(ie-1)
      !--Go through all Boundary points that are specified
      DO face_type = 0, 3**dim - 1
        ! print*, MOD(face_type,i_p_face(1:dim)),INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
              IF(ABS(face(2)) == 1) THEN  ! Bottom and Top walls- Full
                IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN    !Momentums
                  Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                ELSE IF(ie == n_eng) THEN
                  Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                  ! Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_m(iloc(1:nloc))*1.0_pr   !Dirichlet conditions - Isothermal, no slip
                ELSE IF(ANY( n_spc(1:Nspecm) == ie)) THEN
                  Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                  ! Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2) - u(shift+iloc(1:nloc))*du(n_den,iloc(1:nloc),2)/u_prev_timestep(denshift+iloc(1:nloc)) !????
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

    INTEGER :: ie, i, shift, denshift
    INTEGER :: face_type, nloc
    INTEGER, PARAMETER :: methprev=1
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (dim)   :: face
    INTEGER, DIMENSION (nwlt,0:3**dim-1) :: iloc
    INTEGER, DIMENSION (0:3**dim-1)      :: inloc

    ! REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du_prev, d2u
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used

    denshift = nlocal*(n_den-1)

    !if Neuman BC are used, need to call
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)
    ! CALL c_diff_fast (u_prev_timestep, du_prev, d2u, jlev, nlocal, meth, 10, ne_local, n_den, n_den)
    !--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
      i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1

      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
        CALL get_all_indices_by_face (face_type, jlev, inloc(face_type), iloc(:,face_type))
      END IF
    END DO
    DO ie = 1, ne_local
      shift = nlocal*(ie-1)
      DO face_type = 0, 3**dim - 1
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          IF(inloc(face_type) > 0 ) THEN
              IF( ABS(face(2)) == 1  ) THEN
                IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                  Lu_diag(shift+iloc(1:inloc(face_type),face_type)) = 1.0_pr  !Dirichlet conditions
                ELSE IF(ie == n_eng) THEN
                  Lu_diag(shift+iloc(1:inloc(face_type),face_type)) = 1.0_pr  !Dirichlet conditions
                ELSE IF(ANY( n_spc(1:Nspecm) == ie)) THEN
                  Lu_diag(shift+iloc(1:inloc(face_type),face_type)) = du_diag(iloc(1:inloc(face_type),face_type),2) !Neumann conditions
                  !Below don't forget uncomment c_diff_fast
                  ! Lu_diag(shift+iloc(1:inloc(face_type),face_type)) = du_diag(iloc(1:inloc(face_type),face_type),2)-du_prev(n_den,iloc(1:inloc(face_type),face_type),2)/u_prev_timestep(denshift+iloc(1:inloc(face_type),face_type)) !Neumann conditions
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
    REAL (pr), DIMENSION (nlocal) :: cv_m
    INTEGER :: ie, i, ii, shift, denshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u

    denshift=nlocal*(n_den-1)
    CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    CALL fraction_avg1( cv_m, cv_in, YAll_prev, U_LOCAL=RESHAPE(u_prev_timestep, (/nlocal,ne_local/)))

    DO ie = 1, ne_local
      shift = nlocal*(ie-1)
      !--Go through all Boundary points that are specified
      i_p_face(0) = 1
      DO i=1,dim
        i_p_face(i) = i_p_face(i-1)*3
      END DO
      DO face_type = 0, 3**dim - 1
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        IF (ANY( face(1:dim) /= 0)) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF (nloc > 0) THEN
              IF ( face(2) == -1 ) THEN
                IF (ie == n_mom(1)) THEN
                  rhs(shift+iloc(1:nloc)) = u_prev_timestep(denshift+iloc(1:nloc))*U_bottom
                ELSE IF (ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                  rhs(shift+iloc(1:nloc)) = 0.0_pr
                ELSE IF (ie == n_eng) THEN
                  rhs(shift+iloc(1:nloc)) = u_prev_timestep(denshift+iloc(1:nloc))*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_bottom**2)
                ELSE IF (ANY( n_spc(1:Nspecm) == ie)) THEN
                  rhs(shift+iloc(1:nloc)) =  u_prev_timestep(shift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),2)/u_prev_timestep(denshift+iloc(1:nloc))
                END IF
              ELSE IF ( face(2) == 1 ) THEN
                IF(ie == n_mom(1)) THEN
                  rhs(shift+iloc(1:nloc)) = u_prev_timestep(denshift+iloc(1:nloc))*U_top
                ELSE IF (ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                  rhs(shift+iloc(1:nloc)) = 0.0_pr
                ELSE IF (ie == n_eng) THEN
                  rhs(shift+iloc(1:nloc)) = u_prev_timestep(denshift+iloc(1:nloc))*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_top**2)
                ELSE IF (ANY( n_spc(1:Nspecm) == ie)) THEN
                  rhs(shift+iloc(1:nloc)) =  u_prev_timestep(shift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),2)/u_prev_timestep(denshift+iloc(1:nloc))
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
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping

    user_mapping(:,1:dim) = xlocal(:,1:dim)
    ! channel boundary layer stretching
    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN
       user_mapping(:,:) = channel_tanh( xlocal, nlocal, mesh_cluster_param, 2 )
    END IF

    IF( transform_dir(1) .NE. 0 &
        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
       CALL error( 'Incorrect transform directions for channel flow.  Check transform_dir()' )
    END IF

  END FUNCTION user_mapping

  FUNCTION user_rhs (u_integrated,press_prev)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng),    INTENT(IN) :: press_prev
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER, PARAMETER :: meth=1
    INTEGER :: i
    ! stop ! delete it


    CALL compressible_rhs ( user_rhs, u_integrated, press_prev, meth)
    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated )
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev )
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng)
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF
    !CALL PRINT_MINMAX_ARRAY_FACE(u_integrated,'rhs_u_int', ne)
  END FUNCTION user_rhs

  FUNCTION user_rhs_test (u_integrated,press_prev)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng), INTENT(IN) :: press_prev
    REAL (pr), DIMENSION (ng*ne) :: user_rhs_test
    INTEGER, PARAMETER :: meth=1
    INTEGER            :: i, shift

    DO i=1,ne
      shift = (i-1)*ng
      user_rhs_test(shift+1:shift+ng) = u_integrated(:,i)**2
    END DO

  END FUNCTION user_rhs_test

  FUNCTION user_Drhs (u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs!, int_Drhs_debug
    INTEGER                      :: i, j
    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth )
    ! CALL user_Drhs_debug(user_rhs, pressure_prev, int_Drhs_debug, user_Drhs, u_p, u_prev, meth, ng, ne )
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
    END DO
    u_prev = RESHAPE(u_prev_timestep, (/ng,ne/))
    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )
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

    INTEGER,                                    INTENT (IN)    :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),              INTENT (INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: ulocal
    ! REAL (pr), DIMENSION (1, nlocal, dim) :: du,d2u
    ! REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    ! INTEGER :: i, j
    ! INTEGER :: face_type,jlev,nloc
    ! INTEGER, DIMENSION(0:dim) :: i_p_face
    ! INTEGER, DIMENSION(dim) :: face
    ! INTEGER, DIMENSION(nwlt) :: iloc



    ! CALL c_diff_fast (ulocal(1:nlocal,n_den), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
    ! CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nlocal, meth, meth, 10)
    !
    ! i_p_face(0) = 1
    ! DO i=1,dim
    !   i_p_face(i) = i_p_face(i-1)*3
    ! END DO
    ! DO face_type = 0, 3**dim - 1
    !   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !      CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
    !      IF(nloc > 0 ) THEN
    !         IF( abs(face(2)) == 1  ) THEN  !Left and Right - Full
    !           DO i=1,Nspecm
    !            ulocal(iloc(1:nloc),n_spc(i))=ulocal(iloc(1:nloc),n_spc(i))*(1.0_pr- &
    !            (du(1,iloc(1:nloc),2))/(du_diag(iloc(1:nloc),2))/ulocal(iloc(1:nloc),n_den))
    !          END DO
    !         END IF
    !      END IF
    !   END IF
    ! END DO



    !no projection for compressible flow
  END SUBROUTINE user_project

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    USE penalization
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn
    INTEGER , INTENT (IN) :: startup_flag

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
    USE Level_Set
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: YR, gammR  ! temporary calculation quantities
    LOGICAL :: use_dimensionless_vars=.FALSE.

    call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')
    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
    filter_field = .FALSE.
    call input_logical ('filter_field',filter_field,'default', 'filter_field: pre_process stabilization of field by applying lowpass filter once')
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )
    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable')
    ! channel clow mesh stretchin
    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers')
    ALLOCATE(coor_min(dim))
    ALLOCATE(coor_max(dim))
    CALL input_logical ('use_dimensionless_vars',use_dimensionless_vars,'default', 'use_dimensionless_vars: T read dimensionless variables from the *.inp file and ignore Lib_substance files')
    CALL compressible_read_input(use_dimensionless_vars) ! use_dimensionless_vars = T read dimensionless variables from the *.inp file and ignore Lib_substance files
    CALL freund_read_input()
    call input_logical ('accel_plates',accel_plates,'default', 'accel_plates: Accelerating of plates for Couette flow')
    IF (accel_plates.EQ..TRUE.) call input_real ('Time_accel',Time_accel,'default',' Time_accel: Time for accelerating')
    call input_real ('U_top_max',U_top_max,'default',' U_top_max: Velocity of top surface')
    call input_real ('U_bottom_max',U_bottom_max,'default',' U_bottom_max: Velocity of bottom surface')
    U_top = U_top_max
    U_bottom = U_bottom_max
    call input_real ('U_front',U_front,'default',' U_front: Velocity of bulk')
    call input_integer ('velocity_profile',velocity_profile,'default','velocity_profile: 0 - at rest, 1 - constant, 2 - linear profile, 3 - parabolic profile' )
    call input_integer ('number_of_centers',number_of_centers,'default',' number of bubbles' )
    IF (number_of_centers>0) call input_real ('obj_radius',obj_radius,'stop','obj_radius: bubble radius in x_phys terms')
    IF (number_of_centers>0) call input_real ('delta_in',delta_in,'stop','delta_in: transition thickness between phases for tanh_jump')
    IF (number_of_centers>0) call input_real ('delta_f',delta_f,'stop','delta_f: transition thickness between phases for tanh_jump')
    IF (number_of_centers>0) call input_integer ('steps_delta_f',steps_delta_f,'default','steps_delta_f: number of steps to reach delta_f')
    IF (number_of_centers>0) call input_real_vector ('coor_min',coor_min, dim, 'stop',' coor_min: Min coord where bubble can be')
    IF (number_of_centers>0) call input_real_vector ('coor_max',coor_max, dim, 'stop',' coor_max: Max coord where bubble can be')
    IF (number_of_centers>0) call input_real ('min_length',min_length,'stop','min_length: minimum distance between bubbles centers')


    CALL level_set_input  ()
    call input_integer ('N_loop_init',N_loop_init,'stop',' N_loop_init: Number of initial correction loops')
    CALL debug_Drhs_read_input()
    grav_coeff_hist = grav_coeff
    Re_bulk_hist = Re
    Re_tau_hist  = Re_tau_target
    IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))
    Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  !
  ! arg
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    USE penalization
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    INTEGER :: l, i, j, k
    REAL (pr), DIMENSION(Nspecm,nwlt,dim) :: du, d2u
    INTEGER, PARAMETER :: meth=1
    INTEGER :: face_type, nloc, wlt_type, j_df
    INTEGER :: ie, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    INTEGER, DIMENSION(nwlt)  :: iloc
    REAL (pr) :: a_total, rho_wav, rho_m, volume_total, vel_bulk
    REAL (pr), DIMENSION(2) :: tau_wall
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(nwlt,dim) :: v
    INTEGER :: j_wall    !minimum j_level at the wall
    REAL (pr), DIMENSION (nwlt,Nspec) :: Ytemp
    ! REAL (pr), DIMENSION (Nspecm,nwlt,dim) :: dY, d2Y
    ! REAL (pr), DIMENSION (nwlt,dim,dim)             :: omega
    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt,dim)           :: x_phy
    REAL (pr), DIMENSION(nwlt)               :: smod, r,l2dY
    REAL (pr), DIMENSION(nwlt,dim,dim)       :: Omega, dyadpr
    REAL (pr) :: identity (dim,dim)
    LOGICAL, SAVE :: header_flag = .TRUE.

    CALL compressible_additional_vars( t_local, flag )
! just checking ========================
    ! omega_g is calculated in compressible_additional_vars
!     IF( SURF_TENSION .AND. Nliq .EQ. 1 .AND. Nspec>1 ) THEN
! ! calculating Omega using analytical solution: Omega_ij = |gradY|(I_ij - n_i*n_j)
!       identity = 0.0_pr
!       FORALL (i = 1:dim) identity(i,i) = 1.0_pr
!       x_phy(:,:) = user_mapping(x, nwlt, t )
!       r = SQRT(SUM( (x_phy(:,:)-SPREAD(coord(:,1,1),DIM=1,NCOPIES=nwlt))**2, DIM=2))
!       CALL c_diff_fast(YAll_prev(:,1:Nspecm), du(1:Nspecm,:,:), d2u(1:Nspecm,:,:), j_lev, nwlt, meth, 10, Nspecm, 1, Nspecm)  !dY/dx
!       l2dY= L2_norm_1D(du(1,:,:), 2)
!       dyadpr = Dyadic_product(x_phy(:,:),x_phy(:,:), nwlt, dim)
!       Omega = 0.0_pr
!       DO i=1,dim
!         DO j=i,dim
!           Omega(:,i,j) = sigma(1,2)*l2dY(:)*(identity(i,j) - dyadpr(:, i,j)/r(:)**2)
!           WHERE (r.LT.0.1_pr*obj_radius)
!             Omega(:,i,j) = 0.0_pr
!           END WHERE
!         END DO
!       END DO
!       ! IF (saveUtil) CALL fraction_fun(YAll_prev, u(:,n_util), nwlt, Nspec) ! generate YAll_prev
!       CALL div_div_Sij(Omega, nwlt, u(:,n_util))
!       IF ( adaptOmega .GT. 0  .OR. saveOmega ) THEN
!         DO i=1,dim
!           DO j=i,dim
!               u(:,n_Omega(i,j)) = Omega(:,i,j) - omega_g(:,i,j)
!           END DO
!         END DO
!       END IF
!     END IF

! just checking =========================

    IF (imask_obstacle) u(:,nmsk) = penal
    IF(flag .EQ. 0) THEN
      !Wall averaging:
      j_wall = j_mn
      IF(additional_planes_active) j_wall = j_additional_planes
      v = u(:,n_mom(1:dim))/SPREAD(u(:,n_den), DIM=2, NCOPIES=dim)
      CALL Sij( v, nwlt, s_ij, smod, .TRUE.)
      s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

      IF(.TRUE.   ) THEN
         tau_wall(:)     = 0.0_pr
         a_total         = 0.0_pr
         pts_total(:)    = 1
         rho_wav         = 0.0_pr
         IF ( dim .EQ. 3 ) THEN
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

                              tau_wall(1)  = tau_wall(1) + S_ij(i_bnd,4)
                              rho_wav      = rho_wav + u(i_bnd,n_den)
                              pts_total(1) = pts_total(1) + 1
                              a_total      = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn
                           END DO
                        END DO
                     END DO
                  ELSE IF( face(2) == 1  ) THEN                                 !top wall
                     DO wlt_type = MIN(j-1,1),2**dim-1
                        DO j_df = j, j_lev
                           DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                              i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                              tau_wall(2)  = tau_wall(2) + S_ij(i_bnd,4)
                              rho_wav      = rho_wav + u(i_bnd,n_den)
                              pts_total(2) = pts_total(2) + 1
                              a_total      = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn
                           END DO
                        END DO
                     END DO
                  END IF
               END DO
            END DO
         END IF
         !Bulk averaged values
         rho_m        = SUM(u(:,n_den)*dA)
         volume_total = SUM(dA)
         !vel_bulk     = SUM(SQRT(SUM( u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den)**2.0_pr)*dA)
         vel_bulk     =  SUM(u(:,n_mom(1))/u(:,n_den)*dA)
         !PRINT *, 'summing on proc', par_rank
         !sum across processors
         CALL parallel_vector_sum(REAL    = tau_wall(1:2), LENGTH = 2  )
         CALL parallel_global_sum(REAL    = rho_wav                    )
         CALL parallel_global_sum(REAL    = rho_m                      )
         CALL parallel_global_sum(REAL    = volume_total               )
         CALL parallel_global_sum(REAL    = vel_bulk                   )
         CALL parallel_vector_sum(INTEGER = pts_total(1:2), LENGTH = 2 )  !equal sized area samples
         CALL parallel_global_sum(REAL    = a_total                    )    !area_check

         !SANITY CHECK
         IF(pts_total(1) .NE. pts_total(2) .AND. par_rank ==0) THEN
            PRINT *, 'WARNING: Total points on top and bottom walls do not agree', pts_total(1), pts_total(2)
         END IF

         !Wall averaging
         tau_wall(1:2) = tau_wall(1:2)/REAL(pts_total(1:2),pr)
         rho_wav       = rho_wav/REAL( SUM(pts_total)  ,pr)
         Re_tau        = SQRT(rho_wav * (tau_wall(1)-tau_wall(2))/2.0_pr * Re)

         !Bulk Averaging
         rho_m    = rho_m/volume_total
         vel_bulk = vel_bulk/volume_total


          !Temporal averaging
         !wall
         Re_tau_hist(MOD(it,20)+1)     = Re_tau
         !bulk
         Re_bulk_hist(MOD(it,20)+1)    = vel_bulk*Re
         Re_bulk                       = vel_bulk*Re
         !grav_coeff_hist(MOD(it,20)+1) = !Re_tau_target**2.0_pr/Re**2.0_pr/rho_m/rho_wav !with target of Re_tau = 200
         !grav_coeff_hist(MOD(it,20)+1) = !grav_coeff_hist(MOD(it,20)+1)*(5.0_pr*(Re_tau_target-Re_tau)/Re_tau_target + 1.2_pr) !adaptive forcing to hasten convergence
         !IF(Re_bulk .GT. 2.0_pr*Re) grav_coeff_hist(MOD(it,20)+1) = grav_coeff/2.0_pr  !upper limiter to avoid high Re during transition
         !grav_coeff = SUM(grav_coeff_hist)/20.0_pr

         !grav_coeff = grav_coeff + 0.01_pr*grav_coeff*(Re_tau_target-Re_tau)/Re_tau_target

         IF ( dynamic_gravity ) THEN
            grav_coeff = grav_coeff*(1.0_pr + (1.0 - vel_bulk)*0.03_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
            grav_coeff = MIN(0.02_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk

            grav_coeff_hist(MOD(it,20)+1) = grav_coeff
         END IF

         ! ERIC: how to set gravity?
         DO i = 1, Nspec
            IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
         END DO
           !IF (GRAV) gr_in(1+Nspec:Nspec*2) = 0.05_pr  !laterla forcing to re-energize the boundary layer

         IF(par_rank == 0) THEN
           PRINT *, '*********************************************************'
           PRINT *, 'WALL PTS (TOP)', pts_total(2),              'WALL AREA       ', a_total
          ! PRINT *, 'DEN WAV       ', rho_wav,                   'TAU WAV         ', (tau_wall(2)-tau_wall(1))/2.0_pr
          ! PRINT *, 'TAU WAV(1)    ', tau_wall(1),               'TAU WAV (2)     ', tau_wall(2)
           PRINT *, 'VOLUME        ', volume_total,              'RHO_M           ', rho_m
           PRINT *, 'Re_m (tmp avg)', SUM(Re_bulk_hist)/20.0_pr, 'Re_tau (tmp avg)', SUM(Re_tau_hist)/20.0_pr
           PRINT *, 'Re_m          ', Re_bulk,                   'Re_tau          ', Re_tau
           PRINT *, 'Grav_coeff    ', grav_coeff,                'Bulk Vel        ', vel_bulk
           PRINT *,'**********************************************************'

           IF(header_flag) THEN
             print *, header_flag,TRIM(res_path)//TRIM(file_gen)//'_wall.stat'
             OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
             WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
                '%t      Re_bulk             Re_tau           vel_bulk'
              header_flag = .FALSE.
           END IF
           OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'OLD', form="FORMATTED", POSITION="APPEND")
           WRITE(431,'(4(E20.12))') t, Re_bulk, Re_tau, vel_bulk
         END IF
       END IF
       Re_bulk    = SUM(Re_bulk_hist   )/20.0_pr
       Re_tau     = SUM(Re_tau_hist    )/20.0_pr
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
         cczn = MINVAL(SQRT(R_in*gamm/Ma**2))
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
          IF (par_rank.EQ.0) PRINT *, '!Warning TOO LATE TO START COORD_ZONE: t>tczn!!!'
        END IF
      END IF
    END IF

    CALL PRINT_MINMAX_ARRAY_2D_ANY(u,'u in user_additional_vars',n_var, NO_CHECK_NAN=.TRUE.)
  END SUBROUTINE user_additional_vars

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
    REAL (pr)                  :: min_h, scl_rad, scl_delta
    REAL (pr) :: min_w, max_w
    REAL (pr) :: inv_vortex_timescale, cfl_vortex
    CHARACTER(LEN=30)  :: Format3 = "(A, E9.2, A, E9.2, A, E9.2)", &
                          Format2 = "(A, E9.2, A, E9.2)", &
                          Format1 = "(A, E9.2)"
    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)

    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
      cfl_out = MAX( cfl_out, freund_cal_cfl() )
    END IF

    ! IF(dim .EQ. 3) THEN
    !    min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
    !    max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
    !    CALL parallel_global_sum(REALMINVAL=min_w)
    !    CALL parallel_global_sum(REALMAXVAL=max_w)
    ! END IF
    scl_rad = 2.0_pr*obj_radius/(xyzlimits(2,2) - xyzlimits(1,2)) ! it was considered the diameter of channel is on OY axis
    scl_delta = delta/(xyzlimits(2,2) - xyzlimits(1,2)) ! it was considered the diameter of channel is on OY axis
    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'!'  t_g     = ', Fr_in/grav_coeff/scl_rad

       WRITE(*,Format3) 't_visc_del = ', scl_delta**2/mu_in,    ' t_diff_del  = ', scl_delta**2/bD_in, ' t_cond_del = ', scl_delta**2*cp_in/kk_in
       WRITE(*,Format1) '< tau_inj = ', tau_inject
       WRITE(*,Format2) '< time_acous_D=', scl_rad*Ma_in, ' < t_conv = ', scl_rad
       WRITE(*,Format3) '< t_visc_D = ', scl_rad**2/mu_in,    ' t_diff_D  = ', scl_rad**2/bD_in, ' t_cond_D = ', scl_rad**2*cp_in/kk_in

       PRINT *, '   taud_diff<<tau_inj<<tauD_ac k tau_D_{visc,diff,cond}'

      ! IF(dim .EQ.3)PRINT *, 'min/max w = ',min_w, max_w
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



  SUBROUTINE  user_pre_process
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: i, l, ie, shift, denshift, face_type, nloc, idim
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (dim)   :: face
    INTEGER, DIMENSION (nwlt)  :: iloc
    REAL (pr)                  :: rho_m_before, rho_m_after
    REAL (pr),DIMENSION (nwlt) :: cv_m
    LOGICAL, SAVE :: first_skip = .TRUE.   !  Skip the first iteration - for sgs_calc_forcing control to allow restart.  Forcing needs to be called in wlt_3d_main once compressible variables and properties are set up
    LOGICAL, SAVE :: filter_field_flag = .TRUE.

    IF (IC_loop .AND. first_skip) CALL centers_of_spheres()
    IF (inject_source_term) THEN
      CALL reallocate_vector (x_phys,  nwlt, dim)
      x_phys(:,:) = user_mapping(x, nwlt, t )
    END IF
    CALL compressible_pre_process ()

    IF (accel_plates.EQ..TRUE.) THEN
      U_bottom = U_bottom_max*MIN(1.0_pr,MAX(0.0_pr,MAX(t,0.0_pr)/Time_accel))
      U_top    = U_top_max*   MIN(1.0_pr,MAX(0.0_pr,MAX(t,0.0_pr)/Time_accel))
    END IF
    CALL fraction_avg1 ( cv_m, cv_in, YAll_prev, U_LOCAL=u) !YAll_prev will be calculated

    ! print*,"what is the reason of error?"
    i_p_face(0) = 1
    DO i=1,dim
      i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
      ! print*, 'i_p_face=',i_p_face(0:dim-1)
      ! print*, 'INT(MOD=',INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
      ! print*, 'face=',face
      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
        ! print*, 'bf: get_all_indices_by_face'
        CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
        ! print*, 'af: get_all_indices_by_face'
        IF(nloc > 0 ) THEN
          DO ie = 1, ne
            IF(face(2) == -1  ) THEN  !Left and Right - Full
              IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN  !Momentums
                u(iloc(1:nloc),ie)              =  0.0_pr     !no-slip
              ELSE IF(ie == n_mom(1)) THEN                    !Momentums
                u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*U_bottom  !slip
              ELSE IF(ie == n_eng) THEN
                u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_bottom**2)!temperatures u(iloc(1:nloc),n_temp)
              END IF
            ELSE IF(face(2) == 1  ) THEN  !Left and Right - Full
              IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN  !Momentums
                u(iloc(1:nloc),ie)              =  0.0_pr     !no-slip
              ELSE IF(ie == n_mom(1)) THEN                    !Momentums
                u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*U_top     !slip
              ELSE IF(ie == n_eng) THEN
                u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_top**2)!temperatures
              END IF
            END IF
          END DO
        END IF
      END IF
    END DO
    !IF(par_rank ==0) PRINT *, 'user_pre_process'

    ! IF ( filter_field .AND. filter_field_flag ) THEN
    !    IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING FIELD FOR STABILIZATION'
    !    rho_m_before        = SUM(u(:,n_den)*dA)
    !    u_tmp(1:nwlt,1:n_integrated) = u(1:nwlt,1:n_integrated)
    !    CALL local_lowpass_filt( u_tmp(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
    !          lowpassfilt_support, lowpass_filt_type, tensorial_filt)
    !    u(1:nwlt,1:n_integrated) = 0.75_pr*u(1:nwlt,1:n_integrated) + 0.25_pr*u_tmp(1:nwlt,1:n_integrated) ! To avoid zero coefficients
    !    ! maintain total mass
    !    rho_m_after        = SUM(u(:,n_den)*dA)
    !    CALL parallel_global_sum(REAL    = rho_m_before   )
    !    CALL parallel_global_sum(REAL    = rho_m_after    )
    !    u(:,n_den) = u(:,n_den) * rho_m_before / rho_m_after
    !
    !    filter_field_flag = .FALSE.
    ! END IF


    first_skip = .FALSE.

    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(u,'pre_pr',n_var)
    ! CALL PRINT_MINMAX_ARRAY_FACE(u, 'pre_pr_face', n_var)
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, PARAMETER ::  meth=1
    INTEGER :: ie, i, ii, shift, denshift, face_type, nloc
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (dim) :: face
    INTEGER, DIMENSION (nwlt) :: iloc
    REAL (pr), DIMENSION (nwlt) :: cv_m
    REAL (pr), DIMENSION (1,nwlt,dim) :: du, d2u

    denshift=nwlt*(n_den-1)
    ! CALL c_diff_fast   (u(:,n_den), du, d2u, j_lev, nwlt, meth, 10, 1, 1, 1)
    CALL fraction_avg1 ( cv_m, cv_in, YAll_prev, U_LOCAL=u) !YAll_prev will be calculated

    CALL compressible_post_process()

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1

    !--Go through all Boundary points that are specified
    ! i_p_face(0) = 1
    ! DO i=1,dim
    !   i_p_face(i) = i_p_face(i-1)*3
    ! END DO
    ! DO face_type = 0, 3**dim - 1
    !   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !     CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
    !     IF(nloc > 0 ) THEN
    !       DO ie = 1, ne
    !         IF(face(2) == -1  ) THEN  !Left and Right - Full
    !           IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN  !Momentums
    !             u(iloc(1:nloc),ie)              =  0.0_pr     !no-slip
    !           ELSE IF(ie == n_mom(1)) THEN                    !Momentums
    !             u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*U_bottom  !slip
    !           ELSE IF(ie == n_eng) THEN
    !             u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_bottom**2)!temperatures u(iloc(1:nloc),n_temp)
    !           END IF
    !         ELSE IF(face(2) == 1  ) THEN  !Left and Right - Full
    !           IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN  !Momentums
    !             u(iloc(1:nloc),ie)              =  0.0_pr     !no-slip
    !           ELSE IF(ie == n_mom(1)) THEN                    !Momentums
    !             u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*U_top     !slip
    !           ELSE IF(ie == n_eng) THEN
    !             u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*(cv_m(iloc(1:nloc))*1.0_pr + 0.5_pr*U_top**2)!temperatures
    !           END IF
    !         END IF
    !       END DO
    !     END IF
    !   END IF
    ! END DO
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(u,'user_post_process',n_var)
    ! CALL PRINT_MINMAX_ARRAY_FACE(u, 'post_pr_face', n_var)

  END SUBROUTINE user_post_process

  FUNCTION initial_velocity_spectra( nloc, k0, direction, RNDM_OFFSET_SEED )
    IMPLICIT NONE
    INTEGER,                      INTENT(IN) :: k0, direction, nloc
    INTEGER, OPTIONAL,            INTENT(IN) :: RNDM_OFFSET_SEED
    REAL (pr), DIMENSION(nloc)               :: initial_velocity_spectra

    INTEGER :: k      ! Iterators
    INTEGER :: nyquist      ! nyquist wavenumber

    REAL (pr)                           :: offset, spectra
    INTEGER                             :: iseedsize
    INTEGER, ALLOCATABLE, DIMENSION(:)  :: seed

    REAL (pr), PARAMETER :: PI = 3.14159265358979323846

    IF( direction < 1 .OR. direction > dim ) THEN
      PRINT *, 'Cannot compute spectra for invalid direction', direction, 'of', dim
      STOP
    END IF

    IF( PRESENT(RNDM_OFFSET_SEED)) THEN
      CALL RANDOM_SEED(SIZE=iseedsize)
      ALLOCATE(seed(iseedsize))
      seed(:) = RNDM_OFFSET_SEED
      CALL RANDOM_SEED(PUT=seed)
      DEALLOCATE(seed)
    END IF

    initial_velocity_spectra = 0.0_pr

    offset = 0.0_pr
    nyquist = (mxyz(direction)*2**(j_mx - 1) + 1 - prd(direction))/2
    DO k = 0, nyquist/4
      ! Energy spectra
      spectra = ( REAL(k,pr)/REAL(k0,pr) )**4 * EXP( -2.0_pr *  ( REAL(k,pr)/REAL(k0,pr) )**2 )
      IF( PRESENT(RNDM_OFFSET_SEED)) call RANDOM_NUMBER(offset)
      !IF(par_rank .EQ. 0)PRINT *, 'spectra with offset', spectra, offset
      initial_velocity_spectra = initial_velocity_spectra + &
        spectra * SIN( 2.0_pr * PI * REAL(k,pr) * ( x(:,direction) / (xyzlimits(2,direction) - xyzlimits(1,direction) )+ offset + ( 0.25_pr - 0.25_pr*REAL(MOD(k,2),pr) )   ) )
    END DO



  END FUNCTION initial_velocity_spectra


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


  SUBROUTINE calc_total_KE( momentum, density, total_KE, nloc )
    IMPLICIT NONE
    INTEGER,                        INTENT(IN)  :: nloc
    REAL (pr), DIMENSION(nloc,dim), INTENT(IN)  :: momentum
    REAL (pr), DIMENSION(nloc),     INTENT(IN)  :: density
    REAL (pr),                      INTENT(OUT) :: total_KE

    INTEGER   :: idim
    total_KE = SUM(  0.5_pr * momentum(:,1) * momentum(:,1) * dA(:) / density(:) )
    DO idim = 2,dim
      total_KE = total_KE + SUM(  0.5_pr * momentum(:,idim) * momentum(:,idim) * dA(:) / density(:) )
    END DO

    CALL parallel_global_sum( REAL=total_KE )

  END SUBROUTINE calc_total_KE

  ! Renormalize density based on the bulk density
  ! SUBROUTINE renormalize_density( ulocal, nlocal, ne_local )
  !   IMPLICIT NONE
  !   INTEGER,                               INTENT (IN)    :: nlocal, ne_local
  !   REAL (pr), DIMENSION(nlocal,ne_local), INTENT (INOUT) :: ulocal
  !   REAL (pr) :: rho_m, volume_total
  !   INTEGER   :: idim
  !
  !   !Bulk averaged values
  !   rho_m        = SUM(ulocal(:,n_den)*dA)
  !   volume_total = SUM(dA)
  !
  !   CALL parallel_global_sum(REAL    = rho_m                      )
  !   CALL parallel_global_sum(REAL    = volume_total               )
  !
  !   !Bulk Averaging
  !   rho_m    = rho_m/volume_total
  !
  !   ulocal(:,n_den) = u(:,n_den)/rho_m
  !
  ! END SUBROUTINE renormalize_density

! Here is the model parameters
  FUNCTION user_sound_speed (ulocal, ne_local,nlocal)
    IMPLICIT NONE
    INTEGER,                                INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN) :: ulocal
    REAL (pr), DIMENSION (nlocal)                       :: user_sound_speed
    LOGICAL :: use_compress_eq_sound
    use_compress_eq_sound=.TRUE.

    IF (use_compress_eq_sound .AND. .NOT.IC_loop) THEN
      user_sound_speed(1:nlocal) = sound_prev
    ELSE
      user_sound_speed(1:nlocal) = 1.0_pr
    END IF
  END FUNCTION user_sound_speed



  FUNCTION tanh_jump (coor, cyl, nlocal) RESULT(mask)
    IMPLICIT NONE
    INTEGER,                           INTENT(IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: coor
    REAL (pr), DIMENSION (dim),        INTENT(IN) :: cyl
    REAL (pr), DIMENSION (nlocal) :: r, mask
    r = SQRT(SUM((coor(:,1:dim)-SPREAD(cyl(1:dim),DIM=1,NCOPIES=nlocal))**2,DIM=2))
    mask = 0.5_pr*(1.0_pr - TANH((r-obj_radius)/(2.0_pr*delta))) ! in a circle 1, outside is 0
  END FUNCTION tanh_jump

  ELEMENTAL FUNCTION tanh_transition (r, Nder) RESULT(res)
    IMPLICIT NONE
    INTEGER,   INTENT (IN) :: Nder
    REAL (pr), INTENT (IN) :: r
    REAL (pr)              :: res, tmp
    tmp = (r-obj_radius)/(2.0_pr*delta)
    IF (Nder .EQ. 0) THEN
      res = 0.5_pr*(1.0_pr - TANH(tmp)) ! in a circle 1, outside is 0
    ELSEIF(Nder .EQ. 1) THEN
      res = - (1.0_pr/(4.0_pr*delta))*(1.0_pr/COSH(tmp)**2)
    ELSEIF(Nder .EQ. 2) THEN
      res = (1.0_pr/(4.0_pr*delta**2))*(1.0_pr/COSH(tmp)**2)* TANH(tmp)
    ELSEIF(Nder .EQ. 3) THEN
      res = (2.0_pr - COSH(2.0_pr*tmp))*(1.0_pr/COSH(tmp)**4)/(8.0_pr*delta**3)
    ELSE
      res = 0.0_pr
    END IF
  END FUNCTION tanh_transition

  SUBROUTINE centers_of_spheres()
    IMPLICIT NONE
    INTEGER :: i, idim, l
    IF (.NOT.ALLOCATED(coord)) ALLOCATE(coord(dim, number_of_centers, Nspec))

    x_phys(:,:) = user_mapping(x, nwlt, t )
    IF (.NOT.ALLOCATED(x_phys_limits)) ALLOCATE(x_phys_limits(2, dim))
    DO idim = 1,dim
      x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
      x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
      CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
      CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
    END DO
    DO idim = 1,dim
       IF ( par_rank .EQ. 0 )  PRINT *, idim, 'X_phys min = ', x_phys_limits(1,idim), 'max = ', x_phys_limits(2,idim)
    END DO
    DO i=1,Nspec
      coord(:,:,i) = SPREAD((x_phys_limits(1,1:dim) + x_phys_limits(2,1:dim))/2.0_pr,DIM=2,NCOPIES=number_of_centers)
    END DO
    IF (number_of_centers<1) THEN
      min_length  = 1.0_pr
      coor_min(:) = x_phys_limits(1,:)
      coor_max(:) = x_phys_limits(2,:)
    END IF

    IF (number_of_centers>1) THEN
      DO l=1, Nspec
        coord(:,:,l) = Random_center(number_of_centers, min_length, coor_min, coor_max, x_phys_limits)
      END DO
    END IF
  END SUBROUTINE

  SUBROUTINE fraction_fun(frac, fomega, nlocal, Nspec)
    IMPLICIT NONE
    INTEGER,                             INTENT(IN)  :: nlocal, Nspec
    REAL (pr), DIMENSION (nlocal),       INTENT(OUT) :: fomega
    REAL (pr), DIMENSION (nlocal,Nspec), INTENT(OUT) :: frac
    REAL (pr), DIMENSION (nlocal)       :: r
    REAL (pr), DIMENSION (nlocal,dim)   :: x_phy
    REAL (pr), DIMENSION (nlocal)       :: g, gr, a
    REAL (pr) :: floor = 1.0E-4_pr
    INTEGER                             :: l, i, j
    INTEGER, PARAMETER ::  meth=1

    fomega = 0.0_pr
    frac = 0.0_pr
    frac (:,dominant_ind) = 1.0_pr
    IF (Nspec>1) THEN
      IF (.NOT.inject_source_term) THEN
        DO l=1, Nspec
            IF (l.NE.dominant_ind) THEN
              DO i=1, number_of_centers
                r = SQRT(SUM( (x_phy(:,:)-SPREAD(coord(:,i,l),DIM=1,NCOPIES=nlocal))**2, DIM=2))
                frac(:,l) = frac(:,l) + tanh_transition (r, 0)
                ! divergence divergence of cappillary tensor = -(2/r**2)d(r*g)/dr = -(2/r**2)(g + rgr)
                ! df/dr = sum(x_i/r * df/dx_i)
                IF (Nliq .EQ. 1) THEN
                  a = SIGN(1.0_pr, tanh_transition (r, 1))
                  g (:)  = sigma(1,2)*ABS(tanh_transition (r, 1))
                  gr(:)  = sigma(1,2)* a *tanh_transition (r, 2)
                  DO j=1,nlocal
                    IF (r(j)>0.1*obj_radius) THEN
                      fomega(j) = fomega(j) - (dim-1.0_pr)*(gr(j) + (dim-2.0_pr)*g(j)/r(j))/r(j)
                    ELSE
                      IF (ABS(gr(j)).GE.1.0E-5) print*, 'CAUTION! |gr(j)|.GE.1.0E-5. It can lead to BAD rhs of laplace pressure gr=',gr(j)
                      fomega = fomega - (dim-1.0_pr)*(gr(j) + (dim-2.0_pr)*g(j)/(r(j) + floor))/(r(j) + floor)
                    END IF
                  END DO
                END IF
              END DO
            END IF
        END DO
        DO l=1,Nspec
          IF(l.NE.dominant_ind) frac(:,dominant_ind) =frac(:,dominant_ind)-frac(:,l)
        END DO
      END IF
      CALL renormalize_Array( frac, nlocal )
    ELSE
      frac = 1.0_pr
    END IF ! If Nspec>1
  END SUBROUTINE fraction_fun

  SUBROUTINE calc_Y_inj(Y_inj, t_local, nlocal, Nspec)
    REAL (pr), INTENT(IN) :: t_local
    REAL (pr), DIMENSION (nlocal, Nspec) :: Y_inj
    INTEGER,   INTENT(IN) :: nlocal, Nspec
    REAL (pr) :: amplitude
    INTEGER :: i, l
    amplitude = volume_fraction_amplitude(t_local)

    Y_inj(:,:) = 0.0_pr
    DO l=1,Nspec
      IF (l.NE.dominant_ind) THEN
        DO i=1, number_of_centers
          Y_inj(:,l) = Y_inj(:,l) + amplitude*tanh_jump (x_phys, coord(:,i,l), nlocal)
        END DO
      END IF
    END DO
    Y_inj(:,dominant_ind) = 1.0_pr
    DO l=1,Nspec
        IF(l.NE.dominant_ind) Y_inj(:,dominant_ind) = Y_inj(:,dominant_ind) - Y_inj(:,l)
    END DO
    CALL renormalize_Array (Y_inj, nlocal)
    CALL PRINT_MINMAX_ARRAY_2D_ANY (Y_inj, 'calc_Y_inj: ', Nspec)

  END SUBROUTINE

END MODULE user_case
