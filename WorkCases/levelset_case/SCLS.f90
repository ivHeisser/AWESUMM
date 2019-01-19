! Level set user case
MODULE user_case
  ! CASE 2/3 D channel periodic in x-direction and if dim=3 in z-derection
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
  USE debug_vars
  USE hyperbolic_solver
  USE variable_mapping
  USE Level_Set
  !
  ! case specific variables
  !
  INTEGER :: n_var_pressure  ! start of pressure in u array
  INTEGER :: n_var_phiA
  INTEGER :: n_var_phiC,n_var_gradphi,n_var_gradgradphi,n_var_modSij,n_var_LSrhs,n_var_magnorm,n_var_diffphi
  INTEGER, PUBLIC :: n_var_phi

  REAL (pr) :: nu     ! kinematic viscosity (1/Re)heat conduction
  REAL (pr) :: T_0    ! Temperature of the top wall + initial temperature
  REAL (pr) :: T_1    ! Temperature of the lower wall
  !--Geometry and Evolution
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: vel_field    ! Velocity field for evolution
  REAL (pr) :: x0, y0, d                                  ! Geometry information
  INTEGER, PARAMETER :: Tdim = 1
  !--Level Set
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: normal_vec   ! Normal vector
  INTEGER :: test_no                                      ! Test number
  LOGICAL :: area_plot                                    ! area calculator switch
  REAL (pr) :: myT                                        ! Vortex test time period
  INTEGER :: N_loop,N_loop_init,N_loop_project                                       ! 
  !--Freund Boundary Condition
  LOGICAL ::  buffBC, cnvtBC, upwind_cnvtBC, diffBC, LS_user_rhs, adaptmagnorm
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: bndvals
  REAL (pr), ALLOCATABLE, DIMENSION(:) :: buff_thick      ! Thickness of buffer region
  REAL (pr), DIMENSION (5) :: buffcvd
  LOGICAL ::  polyconv
  REAL (pr) :: buffU0
  REAL (pr) :: buff_visc, LS_rhs_S

  LOGICAL :: doassym


!! added by mohamad
INTEGER, ALLOCATABLE, PROTECTED :: &
    n_var_norm(:) !! normal vector
INTEGER, ALLOCATABLE, PROTECTED :: &
     n_var_vel(:) !! normal vector

REAL (pr), DIMENSION (:,:), ALLOCATABLE :: u_normals    ! Velocity field for evolution

 ! CHARACTER :: area_txt

CONTAINS
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exact solution exists to compare to during the run.
  ! We also set the variable names that are used when the result files are written.
  !

  FUNCTION user_mapping ( xlocal, nlocal, t_local)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping
    user_mapping(:, 1:dim)=xlocal(:, 1:dim)

  END FUNCTION user_mapping

  SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: incompressible Poiseulle - Couette flow channel flow '
       PRINT *, '*****************************************************'
    END IF


    CALL register_var( var_name='phi', integrated=.TRUE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE.   )
    CALL register_var( var_name='phiA', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.FALSE.   )
    CALL register_var( var_name='phiC', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.FALSE.   )
    CALL register_var( var_name='norm_gradphi', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)
    CALL register_var( var_name='norm_gradgradphi', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)
    
    CALL register_var( var_name='modSij', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)

    CALL register_var( var_name='velx', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)
    IF( dim .GE. 2 ) CALL register_var( var_name='vely', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)
    IF( dim .GE. 3 ) CALL register_var( var_name='velz', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)

!! mohamad added the normal vector output too
    CALL register_var( var_name='normalX', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.   )

    IF( dim .GE. 2 ) CALL register_var( var_name='normalY', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.   )

    IF( dim .EQ. 3 ) CALL register_var( var_name='normalZ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.   )

    CALL register_var( var_name='LSrhs', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.)

    CALL register_var( var_name='magnorm', integrated=.FALSE., adapt=(/adaptmagnorm,adaptmagnorm/),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.   )

    CALL register_var( var_name='diffphi', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., FRONT_LOAD=.TRUE.   )

    CALL setup_mapping()

    n_var_phi = get_index('phi')
    n_var_phiA = get_index('phiA')
    n_var_phiC = get_index('phiC')
    n_var_gradphi = get_index('norm_gradphi')
    n_var_gradgradphi = get_index('norm_gradgradphi')
    n_var_modSij = get_index('modSij')
    n_var_LSrhs = get_index('LSrhs')
    n_var_magnorm = get_index('magnorm')
    n_var_diffphi = get_index('diffphi')

    IF (ALLOCATED(n_var_vel)) DEALLOCATE(n_var_vel)
    ALLOCATE( n_var_vel(dim) )
    n_var_vel(1) = get_index('velx')
    IF( dim .GE. 2 )n_var_vel(2) = get_index('vely')
    IF( dim .GE. 3 )n_var_vel(3) = get_index('velz')
    
    IF (ALLOCATED(n_var_norm)) DEALLOCATE(n_var_norm)
    ALLOCATE( n_var_norm(dim) )

    n_var_norm(1) = get_index('normalX')
    IF( dim .GE. 2 ) n_var_norm(2) = get_index('normalY')
    IF( dim .EQ. 3 ) n_var_norm(3) = get_index('normalZ')

    ALLOCATE ( Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    Umn = 0.0_pr !set up here if mean quantities are not zero and used in scales or equation

!!$    IF(hypermodel .NE. 0 ) THEN
!!$      n_var_mom_hyper(1:dim) = 0!n_var_vel(1:dim)
!!$      n_var_den_hyper = 0!n_var_phiC
!!$   END IF
   
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(n_var_phi) = .TRUE.
       !n_var_hyper(n_var_norm(1:dim)) = .TRUE.

       n_var_hyper(n_var_magnorm) = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
       n_var_hyper_active = .TRUE.

    END IF
    
    IF (verb_level.GT.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 
       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF

    IF (doassym) THEN
       !**************** Predefine maximum assymetry allowed ***********************************
       !CALL set_max_assymetry   ! from wlt_vars module

       nd_assym_high        = 0 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high                                     %
       nd_assym_bnd_high    = 1 !n_diff+1 !MAX(1,n_diff)!1 !1 !  Nd_assym_bnd_high                                 %
       nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high                                    %
       nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 !  Nd2_assym_bnd_high                                %
       nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low                                      %
       nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low                                  %
       nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low                                     %
       nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low                                 %
       !**********************************************************************************

       nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
       nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/) 
       nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
       nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/) 

       DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
          n_assym_prdct(:,i)     = 2 !  N_assym_prdct for regualr wavelet transform       %
          n_assym_prdct_bnd(:,i) = 3 !  N_assym_prdct_bnd for regualr wavelet transform   %
          n_assym_updt(:,i)      = 2 !  N_assym_updt for regualr wavelet transform        %
          n_assym_updt_bnd(:,i)  = 3 !  N_assym_updt_bnd for regualr wavelet transform    %
       END DO
    END IF

  END SUBROUTINE user_setup_pde
  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u                           - Array to fill in the exact solution
  ! nlocal                      - Number of active wavelets   
  ! ne_local                    - Total number of equations
  ! t                           - Time of current time step 
  ! l_n_var_exact_soln_index    - Index into the elements of u for which we need to 
  !                               find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    REAL (pr) :: t_zero
    INTEGER :: i
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    DO i =1, nlocal
       u(i,1) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*(t_local+t_zero)) ) &
            /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*t_local) )
    END DO

    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal

  END SUBROUTINE user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: up
    REAL (pr)  :: scl(1:n_var), scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(nlocal,4):: df
    REAL (pr), DIMENSION(nlocal):: del
    REAL (pr) :: t_zero, x1, x2, x3, x4, y1, y2, y3, y4, x_cent, y_cent, r
    REAL (pr) :: l1, l2, l3, dumtau
    INTEGER :: i, j, ie
    DOUBLE PRECISION :: DERF
    REAL (pr), DIMENSION (dim,nwlt) :: h_arr
    REAL (pr), DIMENSION (nwlt):: LS_error, LS_error_old
    REAL (pr), SAVE             :: area

    REAL(pr), DIMENSION(nwlt) :: u_temp    
    REAL (pr):: error_1,error_2,error_3

    !! Mohamad: Deb. the paralle computation
    REAL (pr), DIMENSION (nwlt,dim):: du
    REAL (pr), DIMENSION (dim,nwlt,dim):: d2u


!!$    !OLEG for testing area calcualtion
!!$    REAL (pr) :: x_arr(1:4), y_arr(1:4), f_arr(1:4), dx
!!$    REAL (pr) :: area1, area2
!!$
!!$    !*********************************
    
    EXTERNAL :: DERF

!!$ 
    !--Smoothing IC with LS equations
    IF(ALLOCATED(u_normals))  DEALLOCATE(u_normals)
    ALLOCATE(u_normals(nwlt,1:dim))
    u_normals(nwlt,1:dim) = 0.0_pr
    LS_error = 0.0_pr
    
    !-- Initial value for First variable

    x0 = (xyzlimits(2,1) + xyzlimits(1,1))/2.0_pr
    y0 = (xyzlimits(2,2) + xyzlimits(1,2))/2.0_pr
    d  = (xyzlimits(2,2)-xyzlimits(1,2))
    t_zero = 0.0_pr

    IF(t_local == 0) t_zero = 1.0e-12_pr

    IF (IC_restart_mode == 0 ) THEN  ! If we want to restart and countinue from a res file, it shouldn't read the initial condition. 

       IF (test_no == 1 .OR. test_no == 3) THEN
          !-- Circle disk

          DO i =1, nlocal
!!$             u(i,n_var_phi)= 0.5_pr*(tanh((0.15_pr-sqrt((x(i,1)-x0)**2+(x(i,2)-(y0+0.25_pr))**2))/(2.0_pr*LS_eps))+1.0_pr)
             u(i,n_var_phi)= 0.5_pr*(tanh((0.15_pr-sqrt((x(i,1)-(xyzlimits(2,1) + xyzlimits(1,1))/2.0_pr+0.25_pr*sin(2.0_pr*pi*(t-t_begin)))**2+(x(i,2)-((xyzlimits(2,2) + xyzlimits(1,2))/2.0_pr+0.25_pr*cos(2.0_pr*pi*(t-t_begin))))**2))/(2.0_pr*LS_delta))+1.0_pr)
          END DO

          u(:,n_var_phiA) = u(:,n_var_phi)
          u(:,n_var_phiC) = 1.0_pr

       ELSEIF (test_no ==2) THEN
          !-- Zalesak's Disk

          r = 0.15_pr
          x_cent = x0
          y_cent = y0 + 0.25_pr

          x1 = x_cent - 0.025_pr
          x2 = x1
          x3 = x_cent + 0.025_pr
          x4 = x3

          y1 = y_cent - (sqrt(r**2 - (0.025_pr)**2))
          y2 = y_cent + 0.10_pr
          y3 = y2
          y4 = y1

          l1 = SQRT((x2-x1)**2+(y2-y1)**2) 
          l2 = SQRT((x3-x2)**2+(y3-y2)**2) 
          l3 = SQRT((x4-x3)**2+(y4-y3)**2) 

          !-- for line 1
          DO  i =1, nlocal
             IF ((x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .LE. 1.0_pr & 
                  .AND. (x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .GE. 0.0_pr) THEN
                df(i,1)= ABS( (x(i,1)-x1)*(y2-y1) + (x(i,2)-y1)*(x1-x2) )/l1
             ELSEIF ((x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .LT. 0.0_pr) THEN
                df(i,1)= SQRT((x(i,1)-x1)**2+(x(i,2)-y1)**2)
             ELSEIF ((x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .GT. 1.0_pr) THEN
                df(i,1)= SQRT((x(i,1)-x2)**2+(x(i,2)-y2)**2)
             END IF
          END DO

          !-- for line 2
          DO  i =1, nlocal
             IF ((x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .LE. 1.0_pr & 
                  .AND. (x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .GE. 0.0_pr) THEN
                df(i,2)= ABS( (x(i,1)-x2)*(y3-y2) + (x(i,2)-y2)*(x2-x3) )/l2
             ELSEIF ((x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .LT. 0.0_pr) THEN
                df(i,2)= SQRT((x(i,1)-x2)**2+(x(i,2)-y2)**2)
             ELSEIF ((x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .GT. 1.0_pr) THEN
                df(i,2)= SQRT((x(i,1)-x3)**2+(x(i,2)-y3)**2)
             END IF
          END DO

          !-- for line 3
          DO  i =1, nlocal
             IF ((x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .LE. 1.0_pr & 
                  .AND. (x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .GE. 0.0_pr) THEN
                df(i,3)= ABS( (x(i,1)-x3)*(y4-y3) + (x(i,2)-y3)*(x3-x4) )/l3
             ELSEIF ((x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .LT. 0.0_pr) THEN
                df(i,3)= SQRT((x(i,1)-x3)**2+(x(i,2)-y3)**2)
             ELSEIF ((x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .GT. 1.0_pr) THEN
                df(i,3)= SQRT((x(i,1)-x4)**2+(x(i,2)-y4)**2)
             END IF
          END DO

          !-- for circle
          DO i =1, nlocal
             df(i,4)=(r-(SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2)))
             IF (ABS((x_cent-x(i,1))/(y_cent-x(i,2))) .LT. (x_cent-x1)/(y_cent-y1) .and. x(i,2) .lt. y_cent) THEN
                df(i,4) = MIN(SQRT((x1-x(i,1))**2+(y1-x(i,2))**2),SQRT((x4-x(i,1))**2+(y4-x(i,2))**2))
             END IF
          END DO

          DO i =1, nlocal
             del(i)= min(ABS(df(i,1)), ABS(df(i,2)), ABS(df(i,3)), ABS(df(i,4)))
             IF (x(i,1) .Lt. x3 .and. x(i,1) .gt. x2 .and. x(i,2) .gt. y1 .and. x(i,2) .lt. y2) then
                del(i)=-del(i)
             else if (SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2) .gt. r) then
                del(i)=-del(i)
             else if (SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2) .le. r .and. x(i,2) .le. y1) then
                del(i)=-del(i)
             end if
          END DO


          CALL get_all_local_h (h_arr)

          DO i =1, nlocal
             u(i,n_var_phi)= 0.5_pr*(tanh(del(i)/(2.0_pr*LS_delta))+1.0_pr)
          END DO

          u(:,n_var_phiA) = u(:,n_var_phi)

       END IF


       
       u_temp(:) = u(:,n_var_phi)
       LS_error_old = 1.0_pr 
       DO i=1,N_loop_init   
          !CALL level_set_correction(u(:,1), N_corr_steps, LS_dir, LS_corr_high, LS_corr_low,LS_hom_high,u_normals)
          !CALL level_set_correction(u(:,n_var_phi), N_corr_steps_init, 1 , 1 , 0, u_normals,LS_error)

          !PRINT*, 'j_lev: ',j_lev!,'jmax: ', jmax
          !CALL c_diff_fast(u(1:nwlt,n_var_phi), du, d2u, j_lev, nwlt, 1, 10, 1, 1, 1)
          
	  CALL level_set_correction(u_temp(:), N_corr_steps_init, 1 , 1 , 0, u_normals,LS_error)
!! optimizing the step
          !error_2 = error_1
          error_1 = SUM(LS_error(:)**2)/REAL(nwlt,pr)
	  error_2 = SUM(LS_error_old(:)**2)/REAL(nwlt,pr)
	  error_3 = SUM(LS_error(:)*LS_error_old(:))/REAL(nwlt,pr)

	  u(:,n_var_phi) = (error_1 - error_3)*u(:,n_var_phi) 
          u(:,n_var_phi) = u(:,n_var_phi) + (error_2 - error_3)*u_temp(:)
          u(:,n_var_phi) = u(:,n_var_phi)/(error_1 + error_2 - 2.0_pr*error_3)
          
      	  LS_error = (error_1 - error_3)*LS_error_old
          LS_error = LS_error + (error_2 - error_3)*LS_error
          LS_error = LS_error /(error_1 + error_2 - 2.0_pr*error_3)

          error_1 = SUM(LS_error(:)**2)/REAL(nwlt,pr)
          CALL parallel_global_sum( REAL=error_1)
          IF (par_rank == 0) THEN
             PRINT*, 'n_loop_init is: ', i,' and the error is: ', SQRT(error_1)
          END IF
	
          IF(SQRT(error_1) .LT. 1.0E-4_pr*eps*scl(n_var_phi) .AND. i .GE. 5) EXIT
          LS_error_old = LS_error
          u_temp(:) = u(:,n_var_phi)
       END DO
       !PRINT*, 'n_loop_init is: ', i,' and the error is: ', SQRT(error_1)
       
       !u(:,n_var_norm(1)) = u_normals(:,1)
       !IF(dim .GE. 2) u(:,n_var_norm(2)) = u_normals(:,2)
       !IF(dim .EQ. 3) u(:,n_var_norm(3)) = u_normals(:,3)
       
    END IF
    
    !-- Freund Boundary Condition
    IF(ALLOCATED(bndvals)) DEALLOCATE(bndvals)
    ALLOCATE(bndvals(ne_local,dim*2))  !integrated variables,number of boundaries
    bndvals(n_integrated,:)                  =  1.0_pr 
    !--

    ! PRINT *, 'minmaxval(u):', MINVAL(u(:,1)),MAXVAL(u(:,1))
    ! PAUSE


  END SUBROUTINE user_initial_conditions

  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal    - number of active points
  ! ne_local  - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! x0        - center of coordinate zone in X direction
  ! y0        - center of coordinate zone in Y direction
  ! d         - side of the square zone
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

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
                IF( face(1) == 1  ) THEN                          ! Ymax face (entire face) 
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)     !Neuman conditions
                ELSE IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)     !Neuman conditions
                ELSE IF( face(2) == -1  ) THEN                    ! Xmin face (entire face) 
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)     !Neuman conditions
                ELSE IF( face(2) == 1  ) THEN                     ! Xmax face (entire face)
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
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

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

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
                IF( face(1) == 1 ) THEN                           ! Ymax face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)   !Neuman conditions
                ELSE IF( face(1) == -1 ) THEN                     ! Ymin face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)   !Neuman conditions
                ELSE IF( face(2) == -1  ) THEN                    ! Xmin face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)   !Neuman conditions
                ELSE IF( face(2) == 1  ) THEN                     ! Xmax face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)   !Neuman conditions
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

    INTEGER :: i, ie, ii, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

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
                IF( face(1) == 1  ) THEN                          ! Ymax face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0                 
                ELSE IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0                 
                ELSE IF( face(2) == -1 ) THEN                     ! Xmin face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0
                ELSE IF( face(2) == 1 ) THEN                      ! Xmax face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    USE parallel
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u
    REAL(pr), DIMENSION(nwlt) :: LS_error
    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f
    REAL (pr) :: max_error
    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 

    IF(ALLOCATED(u_normals))  DEALLOCATE(u_normals)
    IF(.NOT. ALLOCATED(u_normals)) ALLOCATE(u_normals(nwlt,1:dim))

    IF(it .GE. 1 .AND. N_loop_project .GE. 1) THEN
       DO i=1,N_loop_project
          CALL level_set_correction(u(:,n_var_phi), N_corr_steps, LS_dir, LS_high, LS_low,u_normals,LS_error)
       END DO

       max_error = MAXVAL(ABS(LS_error))
       CALL parallel_global_sum (REALMAXVAL = max_error)
       IF( par_rank .EQ. 0 ) THEN
          PRINT*, 'n_loop_projection is: ',i,' and the error is: ', max_error         
       END IF
    END IF

    !u(:,n_var_norm(1)) = u_normals(:,1)
    !IF(dim .GE. 2) u(:,n_var_norm(2)) = u_normals(:,2)
    !IF(dim .EQ. 3) u(:,n_var_norm(3)) = u_normals(:,3)


  END SUBROUTINE user_project

  FUNCTION user_rhs (u_integrated,p)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng, ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs
    REAL (pr), DIMENSION (ne , ng, dim) :: du, d2u
    REAL (pr), DIMENSION (dim, ng, dim) :: dv, d2v
    REAL (pr), DIMENSION (ng) :: temp
    INTEGER :: meth_central, i, ie, shift
    REAL (pr) :: error_temp

    meth_central  = HIGH_ORDER + BIASING_NONE   

    user_rhs = 0.0_pr

    IF (IMEXswitch .LE. 0) THEN

    END IF
    IF (IMEXswitch .GE. 0) THEN

       DO ie = 1, 1

          do i=1,dim
             !--Conservative 
             d2u(ie,:,i)= -u_integrated(:,ie)*vel_field(:,i)
          end do

          CALL c_diff_fast(d2u(ie,:,1:dim), dv, d2v, j_lev, ng, meth_central, 10, dim, 1, dim)

          shift = ng*(ie-1)
          DO i = 1, dim
             user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) + dv(i,:,i)
          END DO

       END DO
       !-- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

       !-- Freund BC, add artificial convection to bufferzone/obstacle
       IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, HIGH_ORDER)

       IF(hypermodel .NE. 0 .AND. .NOT. LS_hyper ) THEN
          CALL hyperbolic(u_integrated,ng,user_rhs)
          IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
       END IF

       IF(LS_user_rhs) THEN
          temp = level_set_correction_rhs(u_integrated(:,n_var_phi),1, 1, 0)

          error_temp = MAXVAL(ABS(temp))
          CALL parallel_global_sum (REALMAXVAL = error_temp)	  
          IF (par_rank==0) THEN
             PRINT*, 'Max. Level set correction in RHS: ', error_temp
          END IF
          user_rhs(1:ng) = user_rhs(1:ng) + LS_rhs_S*temp
          
       END IF
       
    END IF
    
    ! user_rhs = 0.0_pr

  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng , ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs
    REAL (pr), DIMENSION (ne , ng, dim) :: du, d2u ! passed when only calculating 1st derivative.
    REAL (pr), DIMENSION (dim, ng, dim) :: dv, d2v
    INTEGER :: meth_central, i, ie, shift

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE 

    user_Drhs = 0.0_pr

    IF (IMEXswitch .LE. 0) THEN

    END IF
    IF (IMEXswitch .GE. 0) THEN

       DO ie = 1, 1

          do i=1,dim
             !--Conservative
             d2u(ie,:,i)= -u(:,ie)*vel_field(:,i)
          end do

          CALL c_diff_fast(d2u(ie,:,1:dim), dv, d2v, j_lev, ng, meth_central, 10, dim, 1, dim)

          shift = ng*(ie-1)
          DO i = 1, dim
             user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + dv(i,:,i)
          END DO

       END DO

       !--Freund BC, add artificial convection to bufferzone/obstacle
       IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_Drhs (user_Drhs, u, u_prev_timestep_loc, ne, ng, j_lev, HIGH_ORDER)

       IF (hypermodel .NE. 0 .AND. .NOT. LS_hyper) THEN
          !hyper_mask = set_hyper_mask(ng) 
          CALL hyperbolic(u,ng,user_Drhs)
       END IF
       
    END IF

    ! user_Drhs = 0.0_pr

  END FUNCTION user_Drhs
  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng, ne) :: u_p, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng, dim) :: du, d2u
    ! REAL (pr), DIMENSION (ne, ng, dim) :: du_prev_timestep
    INTEGER :: i, meth_central, ie, shift

    !order is set in calling function
    meth_central  = high_ORDER + BIASING_NONE   

    ! sign_time=1.0_pr-t
    user_Drhs_diag = 0.0_pr

    IF (IMEXswitch .LE. 0) THEN

    END IF
    IF (IMEXswitch .GE. 0) THEN

       DO ie = 1, ne
          shift=(ie-1)*ng
          u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
       END DO
       !
       ! does not rely on u so we can call it once here
       !
       CALL c_diff_diag(du, d2u, j_lev, ng, meth_central, meth_central, 10)

       DO ie = 1, 1

          shift = ng*(ie-1)
          !--Conservative 
          user_Drhs_diag(shift+1:shift+ng) = -SUM(du(:,1:dim)* vel_field(:,1:dim),DIM=2)

       END DO

       !--Freund BC
       IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, HIGH_ORDER)

       IF(hypermodel .NE. 0.AND. .NOT. LS_hyper) THEN
          !hyper_mask = set_hyper_mask(ng) 
          CALL hyperbolic_diag(user_Drhs_diag, ng)
       END IF
    END IF
    ! user_Drhs_diag = 1.0_pr

  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr

  END FUNCTION user_chi
  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    !  REAL (pr)::l
    REAL (pr) :: Sa, Sc, sym_err, Sexact 
    !===============================
    REAL (pr), SAVE             :: area
    !==============================================
    ! Weight function area calculator:
    ! Call user_cal_LS_area (u, area)
    !-

    !PRINT * ,'area_txt=', area_txt
    if (area_plot==.True.) then

!!$       CALL area_calc (u(:,n_var_phi),  area)
!!$       CALL area_calc (u(:,n_var_phiA), Sa)
!!$       CALL area_calc (u(:,n_var_phiC), Sc)

       
       CALL area_calc_cut_cell (u(:,n_var_phi),  0.5_pr, area)
       CALL area_calc_cut_cell (u(:,n_var_phiA), 0.5_pr, Sa)
!       CALL area_calc_cut_cell (u(:,n_var_phiC), 0.5_pr, Sc)

       sym_err = 2.0_pr* Sc-Sa-area

       !OLEG: CONSISTENCY CHECK:
       Sexact = PI * 0.15_pr**2
       IF(ABS(area-Sa) <= sym_err) THEN
          PRINT *,'++++++++++++++++++++++++++++++++++++++++++++'
          PRINT *, '|area - Sexact| =', ABS(area-Sexact)
          PRINT *, '  |Sa - Sexact| =', ABS(Sa-Sexact)
          PRINT *, '  |Sc - Sexact| =', ABS(Sc-Sexact)
          PRINT *, '      |Snum-Sa| =', ABS(area-Sa),' <= sym_err =', sym_err
          PRINT *,'++++++++++++++++++++++++++++++++++++++++++++'
       ELSE
          PRINT *, 'INCONSITENT: |Snum-Sa| =', ABS(area-Sa),' > sym_err =', sym_err
          STOP
       END IF
       
       IF (par_rank==0) then
          OPEN(UNIT=6,FILE="area_error_stat.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
          WRITE (6,'(8(E22.14))') t, area, Sa, Sc, ABS(area-Sa), sym_err, ABS(area-Sexact), ABS(Sa-Sexact)
          CLOSE(6)
       END IF

       IF (par_rank==0) then
          OPEN(UNIT=1,FILE="area_stat.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
          WRITE (UNIT=1, FMT=* ), area, t!,l
          CLOSE(1)
       end if

       IF (par_rank==0) then
          OPEN(UNIT=1,FILE="area_stat_Sa.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
          WRITE (UNIT=1, FMT=* ), Sa, t!,l
          CLOSE(1)
       end if

       ! IF (par_rank==0) then
       !    OPEN(UNIT=1,FILE="area_stat_Sc.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       !    WRITE (UNIT=1, FMT=* ), Sc, t!,l
       !    CLOSE(1)
       ! end if

       IF (par_rank==0) then
          OPEN(UNIT=1,FILE="sym_err_stat.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
          WRITE (UNIT=1, FMT=* ), sym_err, t!,l
          CLOSE(1)
       end if

    end if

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

    call input_logical ('LS_user_rhs',LS_user_rhs,'stop', 'LS_user_rhs: T to use levelset rhs in the user rhs')
    adaptmagnorm = .FALSE.
    call input_logical ('adaptmagnorm',adaptmagnorm,'default', 'adaptmagnorm: adapt to the mag of the normal vector')

    call input_real ('nu',nu,'stop', ' nu: heat conduction coefficient')

    LS_rhs_S = 0.0_pr
    call input_real ('LS_rhs_S',LS_rhs_S,'default', ' LS_rhs_S: heat conduction coefficient')

    call input_real ('T_0',T_0,'stop', ' T_0: initial temperature')

    call input_real ('T_1',T_1,'stop', ' T_1: temperature at Xmin')

    call input_real ('myT',myT,'stop', ' myT: Vortex test time period')

    call input_integer ('N_loop',N_loop,'stop',' N_loop: Number of correction loops')
    
    call input_integer ('N_loop_init',N_loop_init,'stop',' N_loop_init: Number of initial correction loops')

    call input_integer ('N_loop_project',N_loop_project,'stop',' N_loop_project: Number of projection correction loops')

    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')

    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')

    call input_real_vector ('buffcvd',buffcvd(1:5),5,'stop', 'buffcvd: convect zone distances')

    call input_real ('buffU0',buffU0,'stop', 'buffU0: scale for convect BC')

    call input_logical ('polyconv',polyconv,'stop', 'polyconv: T to use polynomials for conv zone BCs,  F to use tanh')

    IF(ALLOCATED(buff_thick)) DEALLOCATE(buff_thick)
    ALLOCATE(buff_thick(2*dim))
    call input_real_vector ('buff_thick',buff_thick(1:2*dim),2*dim,'stop',' buff_thick: thickness of freund buffer region')

    call input_real ('buff_visc',buff_visc,'stop', 'buff_visc: coefficient for diffusion in buffer zone')

    upwind_cnvtBC = .FALSE.
    IF(cnvtBC) call input_logical ('upwind_cnvtBC',upwind_cnvtBC,'stop', &
         'upwind_cnvtBC: T to use upwind differencing for convection zone BCs (Freund), F to use central')

    diffBC = .FALSE.
    IF(buffBC .OR. cnvtBC) call input_logical ('diffBC',diffBC,'stop', &
         'diffBC: T to use diffusive zone damping BCs, F to use algebraic BCs')

    doassym = .FALSE.
    call input_logical ('doassym',doassym,'default', 'doassym: T to modify assym parameters in user_code')

    area_plot = .FALSE.
    call input_logical ('area_plot',area_plot,'default', 'area_plot: T to calculate area')

    call input_integer ('test_no',test_no,'stop',' test_no: Test number')

  !  call input_string ('area_txt',area_txt,'default')

    CALL level_set_input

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
    IMPLICIT NONE
    REAL (pr), DIMENSION (dim,nwlt,dim) :: du
    REAL (pr), DIMENSION (1,nwlt,dim) :: dv
    REAL (pr), DIMENSION (dim,nwlt,dim) :: d2u
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: t_zero
    INTEGER :: i, meth_central,idim
    DOUBLE PRECISION :: DERF
    REAL (pr), DIMENSION (dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(nwlt) :: u_tar
    EXTERNAL :: DERF

    meth_central  = HIGH_ORDER + BIASING_NONE     !to allow for constant flux testing

    ! CALL get_all_local_h (h_arr)

    CALL c_diff_fast(u(1:nwlt,n_var_phi), dv(1,:,:), d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)
    !! This term doesn't have the SQRT: it is taken after some intermediate calculations
    u(:,n_var_gradphi) = SUM(dv(1,:,1:dim)**2,DIM=2)
    
    CALL c_diff_fast(dv(1,1:nwlt,1:dim), du(1:dim,1:nwlt,1:dim), d2u, j_lev, nwlt, meth_central, 10, dim, 1, dim)
    u(:,n_var_gradgradphi) = SQRT(SUM(SUM(du(1:dim,1:nwlt,1:dim)**2,DIM=1),DIM=2))

    CALL c_diff_fast(u(1:nwlt,n_var_vel(1:dim)), du(1:dim,1:nwlt,1:dim), d2u, j_lev, nwlt, meth_central, 10, dim, 1, dim)
    
    CALL modSij_velgrad( du, nwlt, u(:,n_var_modSij), .FALSE.)
    
    u(:,n_var_LSrhs) = level_set_correction_rhs(u(:,n_var_phi),1, 1, 0)

    u(:,n_var_norm(1:dim)) = dv(1,:,1:dim)

    LS_delta = LS_gamma*MINVAL(h(1,1:dim))
    LS_delta = LS_delta/2.0_pr**(j_mx - 1)
    CALL parallel_global_sum(REALMINVAL=LS_delta)
       
    DO i=1,dim
       u(:,n_var_norm(i)) = LS_delta*dv(1,:,i)/SQRT(LS_delta**2*u(:,n_var_gradphi)+LS_alpha**2*EXP(-LS_beta*LS_delta**2*u(:,n_var_gradphi)))
    END DO

    u(:,n_var_magnorm) = div ( u(:,n_var_norm(1:dim)), nwlt, j_lev, meth_central)
    u(:,n_var_magnorm) = u(:,n_var_magnorm)/(10.0_pr/LS_delta)

    !u(:,n_var_magnorm) = u(:,n_var_magnorm)*(1.0_pr - SUM(u(:,n_var_norm(1:dim))**2,DIM=2))
    !DO idim=1,dim
    !   u(:,n_var_norm(idim)) = u(:,n_var_norm(idim))*(1.0_pr - LS_delta*SQRT(u(:,n_var_gradphi))/SQRT(LS_delta**2*u(:,n_var_gradphi)+1.0E-2*EXP(-100.0_pr*LS_delta**2*u(:,n_var_gradphi))))
    !END DO

    !! TAKE the SQRT of the grad phi
    u(:,n_var_gradphi) = SQRT(u(:,n_var_gradphi))

    !u_tar(:) = u(:,n_var_phi) 
    !CALL wlt_lowpass_filt(u_tar(:),1,j_mx - 1)
    !CALL local_lowpass_filt (u_tar(:), j_lev, nwlt, 1, 1, 1, 2, 0, .FALSE. )

!!!!! Viscc sensor
    u(:,n_var_diffphi)  = 0.0_pr
    CALL c_diff_fast(u(:,n_var_norm(1:dim)), du, d2u, j_lev, nwlt, meth_central, 10, dim, 1, dim)
       DO i=1,dim
          u(:,n_var_diffphi)  = u(:,n_var_diffphi)  + SUM(du(i,:,1:dim)**2,DIM=2)
       END DO
    u(:,n_var_diffphi)  = u(:,n_var_diffphi)*LS_delta**3*1000.0_pr
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    ! DO i =1, nwlt
    !    u(i,n_var_phiA) = 10.0_pr
    ! END DO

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
  SUBROUTINE user_scales(flag, use_default, u, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .TRUE. 

    !
    ! NOTE: For a parallel run, synchronize scl(:) across the processors in user_scales.
    !       use the subroutine scales of default_util.f90 as an example,
    !       subroutine parallel_global_sum of parallel.f90 may be helpful.
    !       Already synchronized: sumdA_global

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u
    INTEGER                    :: i
    REAL (pr)                  :: floor
    REAL (pr), DIMENSION (dim) :: cfl
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), dimension(nwlt,dim) :: u_conv

    use_default = .FALSE.
    floor = 1e-12_pr
    cfl_out = floor

    CALL get_all_local_h (h_arr)

    ! u_conv(:,1) = -(x(:,2)-y0)*omega
    ! u_conv(:,2) =  (x(:,1)-x0)*omega

    u_conv(:,1) = vel_field(:,1)
    u_conv(:,2) = vel_field(:,2)

    DO i = 1, nwlt
       cfl(1:dim) = ABS (u_conv(i,1:dim) ) * dt/h_arr(1:dim,i)
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO

    ! cfl_out = 1.0_pr ! no CFL condition

  END SUBROUTINE user_cal_cfl

  !******************************************************************************************
  !************************************* SGS MODEL ROUTINES *********************************
  !******************************************************************************************

  !
  ! Intialize sgs model
  ! This routine is called once in the first
  ! iteration of the main time integration loop.
  ! weights and model filters have been setup for first loop when this routine is called.
  !
  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE


    ! LDM: Giuliano

    ! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
    ! where nlocal should be nwlt.


    !          print *,'initializing LDM ...'       
    !          CALL sgs_mdl_force( u(:,1:n_integrated), nwlt, j_lev, .TRUE.)

  END SUBROUTINE user_init_sgs_model

  !
  ! calculate sgs model forcing term
  ! user_sgs_force is called int he beginning of each times step in time_adv_cn().
  ! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
  ! where nlocal should be nwlt.
  ! 
  ! Accesses u from field module, 
  !          j_lev from wlt_vars module,
  !
  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE

    INTEGER,                         INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

  END SUBROUTINE user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed


    INTEGER :: i, meth_central, meth_backward, meth_forward

    user_sound_speed(:) = 1.0_pr

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

  END FUNCTION user_sound_speed

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    INTEGER :: i, error_count,nwlt_glob
    REAL(pr), DIMENSION(nwlt) :: LS_error,LS_error_old
    REAL(pr), DIMENSION(nwlt) :: u_temp    
    REAL (pr):: error_1,error_2,error_3

    u_temp(:) = u(:,n_var_phi)

    IF(ALLOCATED(u_normals))  DEALLOCATE(u_normals)
    IF(.NOT.ALLOCATED(u_normals)) ALLOCATE(u_normals(nwlt,1:dim))

    error_count = 0
    LS_error_old = 1.0_pr

    IF(it .GE. 1 .AND. N_loop_project .EQ. 0) THEN
       DO i=1,N_loop
          CALL level_set_correction(u_temp(:), N_corr_steps, LS_dir, LS_high, LS_low,u_normals,LS_error)

	  !! optimizing the step
          !error_2 = error_1
          error_1 = SUM(LS_error(:)**2)!/REAL(nwlt,pr)
	  error_2 = SUM(LS_error_old(:)**2)!/REAL(nwlt,pr)
	  error_3 = SUM(LS_error(:)*LS_error_old(:))!/REAL(nwlt,pr)
	  nwlt_glob = nwlt
 
          CALL parallel_global_sum(REAL=error_1)
	  CALL parallel_global_sum(REAL=error_2)
	  CALL parallel_global_sum(REAL=error_3)
          CALL parallel_global_sum(INTEGER=nwlt_glob)

	  error_1 = error_1/REAL(nwlt_glob)
	  error_2 = error_2/REAL(nwlt_glob)
          error_3 = error_3/REAL(nwlt_glob)          
          
	  u(:,n_var_phi) = (error_1 - error_3)*u(:,n_var_phi) 
          u(:,n_var_phi) = u(:,n_var_phi) + (error_2 - error_3)*u_temp(:)
          u(:,n_var_phi) = u(:,n_var_phi)/(error_1 + error_2 - 2.0_pr*error_3)

      	  LS_error = (error_1 - error_3)*LS_error_old
          LS_error = LS_error + (error_2 - error_3)*LS_error
          LS_error = LS_error /(error_1 + error_2 - 2.0_pr*error_3)

          error_1 = SUM(LS_error(:)**2)!/REAL(nwlt,pr)
	  CALL parallel_global_sum(REAL=error_1)
	  error_1 = error_1/REAL(nwlt_glob)
          
          IF (error_1 .GE. error_2) THEN
             error_count = error_count + 1
          ELSE
             error_count = 0
          END IF

	  !PRINT*, 'the processor is: ', par_rank,' and the nwlt= ', nwlt
          IF (par_rank== 0) PRINT*, 'n_loop_simulation is: ',i,' and the error is: ', SQRT(error_1), 'and error count is: ', error_count

          IF((SQRT(error_1) .LT. 1.0E-01*eps*scaleCoeff(n_var_phi) .AND. i .GE. 5) .OR. error_count .GE. 2) EXIT


          LS_error_old = LS_error
          u_temp(:) = u(:,n_var_phi)

       END DO
       !PRINT*, 'n_loop_simulation is: ',i,' and the error is: ', SQRT(error_1), 'and error count is: ', error_count

       !u(:,n_var_norm(1)) = u_normals(:,1)
       !IF(dim .GE. 2) u(:,n_var_norm(2)) = u_normals(:,2)
       !IF(dim .EQ. 3) u(:,n_var_norm(3)) = u_normals(:,3)

    END IF


  END SUBROUTINE user_post_process

  SUBROUTINE user_pre_process
    IMPLICIT NONE
    
    INTEGER :: i,n_visc
    !REAL (pr), DIMENSION (nwlt,dim) :: dv
    !REAL (pr), DIMENSION (nwlt,dim) :: d2u

    !n_visc = get_index('visc            ')

    !--Conservative Rotation
    IF(ALLOCATED(vel_field) .AND. size(vel_field,DIM=1) /= nwlt)  DEALLOCATE(vel_field)
    IF(.NOT.ALLOCATED(vel_field)) ALLOCATE(vel_field(nwlt,1:dim))
    if (test_no==1 .or. test_no==2) then
       vel_field(:,1)=  -2.0_pr*pi*(x(:,2)-y0) ! 0.0_pr 
       vel_field(:,2)=   2.0_pr*pi*(x(:,1)-x0) ! 0.0_pr 
    elseif (test_no==3) then
       
       !vel_field(:,1)=  (cos(pi*x(:,1)))**2*sin(2.0_pr*pi*(x(:,2)))*cos(pi*t/myT) 
       !vel_field(:,2)= -(sin(pi*x(:,2)))**2*cos(2.0_pr*pi*(x(:,1)))*cos(pi*t/myT)


        !vel_field(:,1)=   2.0_pr*(sin(pi*(x(:,1)-xyzlimits(1,1))))**2*sin(pi*(x(:,2)))*cos(pi*(x(:,2)))*cos(pi*t/myT) 
        !vel_field(:,2)=  -2.0_pr*(sin(pi*(x(:,2)-xyzlimits(1,2))))**2*sin(pi*(x(:,1)))*cos(pi*(x(:,1)))*cos(pi*t/myT)


       vel_field(:,1)=   (cos(pi*x(:,1)))**2*sin(2.0_pr*pi*(x(:,2)))*cos(pi*t/myT) 
       vel_field(:,2)=  -(cos(pi*x(:,2)))**2*sin(2.0_pr*pi*(x(:,1)))*cos(pi*t/myT) 



       ! vel_field(:,1)=   2.0_pr*(sin(pi*(x(:,1)-xyzlimits(1,1))))**2*sin(pi*(x(:,2)))*cos(pi*(x(:,2))) 
       ! vel_field(:,2)=  -2.0_pr*(sin(pi*(x(:,2)-xyzlimits(1,2))))**2*sin(pi*(x(:,1)))*cos(pi*(x(:,1)))
    end if


    u(:,n_var_vel(1:dim)) = vel_field(:,1:dim)

    ! u(:,n_var_phiC) = max(u(:,1), u(:,n_var_pressurephiA………phiA))
    
    DO i =1, nwlt
       u(i,n_var_phiA)= 0.5_pr*(tanh((0.15_pr-sqrt((x(i,1)-(xyzlimits(2,1) + xyzlimits(1,1))/2.0_pr+0.25_pr*sin(2.0_pr*pi*(t-t_begin)))**2+(x(i,2)-((xyzlimits(2,2) + xyzlimits(1,2))/2.0_pr+0.25_pr*cos(2.0_pr*pi*(t-t_begin))))**2))/(2.0_pr*LS_delta))+1.0_pr)
    END DO

    u(:,n_var_phiC) = 1.0_pr

    !CALL c_diff_fast(u(1:nwlt,n_var_phi), dv(:,:), d2u, j_lev, nwlt, 1, 10, 1, 1, 1)
    !! This term doesn't have the SQRT 
    !u(:,n_var_gradphi) = SUM(dv(:,1:dim)**2,DIM=2)
    !u(:,n_visc) = u(:,n_visc)*(1.0_pr - LS_delta*SQRT(u(:,n_var_gradphi))/SQRT(LS_delta**2*u(:,n_var_gradphi)+EXP(-100.0_pr*LS_delta**2*u(:,n_var_gradphi))))

    !u(:,n_var_gradphi) = SQRT(u(:,n_var_gradphi))

  END SUBROUTINE user_pre_process

  SUBROUTINE user_convectzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE

    !SUBROUTINE only for single species flow
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u  !derivatives of native variables
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    !REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
    mymeth_backward = mymeth + BIASING_BACKWARD
    mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)


    IF(diffBC) THEN  
       buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       DO i=1,dim
          vTemp(1:mynloc,i) = buffzone(1:mynloc) 
       END DO

       CALL shift_by(vTemp, v_for, mynloc, 1)
       v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, mynloc, -1)
       v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   

       !convective zone terms
       IF(cnvtBC) THEN  !ERIC: adjust sign for upwinding inflow/outflow
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
!!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                     - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )  ) &
                     + bigU(:,2*j)      * 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )  )     )*buffU0
             END DO
          ELSE   !use central differencing
             DO j = 1,dim
!!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                     - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j) 
             END DO
          END IF
       END IF
       IF(diffBC) THEN !include diffusion in Freund Zone 
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   myrhs_loc(shift+iloc(1:nloc)) = myrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*buff_visc&
                        *(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )  
                END DO
             END IF
          END DO
       END IF
    END DO

  END SUBROUTINE user_convectzone_BC_rhs

  SUBROUTINE user_convectzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
    mymeth_backward = mymeth + BIASING_BACKWARD
    mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)


    IF(diffBC) THEN  
       buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))

       DO i=1,dim
          vTemp(1:mynloc,i) = buffzone(1:mynloc) 
       END DO

       CALL shift_by(vTemp, v_for, mynloc, 1)
       v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, mynloc, -1)
       v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF


    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   

       !convective zone terms
       IF(cnvtBC) THEN
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
                Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                     - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   )    &
                     + bigU(:,2*j)*  0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))-1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j)) +1.0_pr )   )  )*buffU0 
             END DO
          ELSE
             DO j = 1,dim
!!$          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                     - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j)   
             END DO
          END IF
       END IF

       IF(diffBC) THEN !include diffusion in Freund Zone 
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   Dmyrhs_loc(shift+iloc(1:nloc)) = Dmyrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc&
                        *(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )
                END DO
             END IF
          END DO
       END IF
    END DO

  END SUBROUTINE user_convectzone_BC_Drhs

  SUBROUTINE user_convectzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, du_diag_localF, du_diag_localB, d2u_diag_local
    INTEGER :: ie, i,j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
    mymeth_backward = mymeth + BIASING_BACKWARD
    mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC)) CALL c_diff_diag(du_diag_local, d2u_diag_local, myjl, mynloc, mymeth_central, mymeth, 10)
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_diag(du_diag_localF, d2u_diag_local, myjl, mynloc, mymeth_forward, mymeth_forward, 10)
       CALL c_diff_diag(du_diag_localB, d2u_diag_local, myjl, mynloc, mymeth_backward, mymeth_backward, 10)
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)

    IF(diffBC) THEN  
       buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       DO i=1,dim
          vTemp(1:mynloc,i) = buffzone(1:mynloc)
       END DO

       CALL shift_by(vTemp, v_for, mynloc, 1)
       v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, mynloc, -1)
       v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       !convective zone terms
       IF(cnvtBC) THEN
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                     - ( - bigU(:,2*j-1)* 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   ) &
                     + bigU(:,2*j)      * 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )   )   )*buffU0
             END DO
          ELSE
             DO j = 1,dim
!!$                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du_diag_local(:,1)
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                     - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du_diag_local(:,j) 
             END DO
          END IF
       END IF
       IF(diffBC) THEN
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   Drhs_diag_local(shift+iloc(1:nloc)) = Drhs_diag_local(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc &
                        *(v_for(iloc(1:nloc),i)*du_diag_localF(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diag_localB(iloc(1:nloc),i) )
                END DO
             END IF
          END DO
       END IF
    END DO

  END SUBROUTINE user_convectzone_BC_Drhs_diag

  SUBROUTINE user_bufferfunc_eric (bigU, mynloc, buffd,locpoly)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc,2*dim), INTENT(INOUT) :: bigU
    REAL (pr), DIMENSION (5), INTENT(IN) :: buffd
    LOGICAL, INTENT(IN) :: locpoly

    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU2
    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr) :: slope, offset
    REAL (pr) :: delta_Jmx 
    REAL (pr) :: penal_obs 

    !    penal_obs = 0.0_pr 
    !    IF(imask_obstacle) penal_obs = 1.0_pr    !ERIC: ? 
    bigU(:,:)=0.0_pr
    bigU2(:,:)=0.0_pr
    delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
    !Establish buffer functions for each direction - boundary order for bigU: xmin, xmax, ymin, ymax, zmin, zmax

    !slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(buff_thick) !same algorithm as for volume penalization
    DO j = 1,dim
       IF(ABS(buff_thick(2*j-1)) .LE. delta_Jmx/2.0_pr ) THEN 
          bigU(:,2*j-1) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j-1)) 
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j-1) = MAX(0.5_pr - 10.0_pr**-1.85_pr - 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(1,j) + offset) )) , 0.0_pr )
       END IF

       IF(ABS(buff_thick(2*j)) .LE. delta_Jmx/2.0_pr )  THEN 
          bigU(:,2*j) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j))  
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j) = MAX(0.5_pr - 10.0_pr**-1.85_pr + 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(2,j) - offset) )) , 0.0_pr )
       END IF
    END DO

  END SUBROUTINE user_bufferfunc_eric

  ! SUBROUTINE user_cal_LS_area (u, area)
  !   !--Calculates level set shape area
  !   USE parallel
  !   IMPLICIT NONE

  !   REAL (pr), DIMENSION (nwlt) :: area_nodes
  !   REAL (pr), INTENT (OUT) :: area
  !   REAL (pr), DIMENSION (nwlt) :: area_n
  !   REAL (pr), DIMENSION (nwlt,n_var), INTENT (IN)  :: u

  !   area_nodes(:)=0.5_pr+0.5_pr*sign(1.0_pr,(u(:,1)-0.5_pr))

  !   area_n(:)=dA(:)*area_nodes(:)

  !   area = SUM(area_n(:))
  !   CALL parallel_global_sum( REAL=area )    

  ! END SUBROUTINE user_cal_LS_area

  SUBROUTINE area_calc_cut_cell(u_in, zero_level, area)
    !   USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT (IN)  :: u_in
    REAL (pr), INTENT (IN) :: zero_level
    REAL (pr), INTENT (INOUT) :: area
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER, DIMENSION (dim, 4) :: ixyz
    INTEGER, DIMENSION (4) :: ind_vec
    INTEGER :: i, ii, j, step, n_res
    REAL (pr):: s

    CALL get_all_local_h (h_arr)

    area=0.0_pr !initialization
    ixyz = 0 ! initialization

    step = 1  !OLEG: you are going through j_lev level, ixyz is indexed on j_lev

    DO i = 0, nxyz(1) - 1, step !OLEG: it should be 0
       DO j = 0, nxyz(2) - 1, step !OLEG: it should be 0
          ixyz(1,1) = i
          ixyz(1,2) = i+step
          ixyz(1,3) = i
          ixyz(1,4) = i+step
          ixyz(2,1) = j
          ixyz(2,2) = j
          ixyz(2,3) = j+step
          ixyz(2,4) = j+step

          !OLEG: treatment of periodic case, wrapping up indeices
          DO ii = 1, 4
             ixyz(1:dim,ii) = (1-prd(1:dim))*ixyz(1:dim,ii) + prd(1:dim)*MOD(ixyz(1:dim,ii)+9*nxyz(1:dim),nxyz(1:dim))
          END DO

          CALL get_indices_by_coordinate(4, ixyz, j_lev, ind_vec, 0)

          area = area + area_cut_cell (u_in(ind_vec(1:4)), zero_level)

       END DO
    END DO
    area=area*MINVAL(h_arr(1,:))*MINVAL(h_arr(2,:))

  END SUBROUTINE area_calc_cut_cell

  FUNCTION area_cut_cell(f_in, zero_level) 
    IMPLICIT NONE
    
    REAL (pr), DIMENSION (0:1,0:1), INTENT (IN)  :: f_in
    REAL (pr), INTENT (IN) :: zero_level
    REAL (pr), DIMENSION (0:1,0:1):: f_local, perm, sgn
    REAL (pr) :: area_cut_cell
    REAL (pr) :: size(1:2)
    INTEGER :: i, j
    
    area_cut_cell=0.0_pr
    f_local = f_in - zero_level
    sgn = SIGN(1.0_pr,f_local)
    DO i = 0,1
       DO j = 0,1
          perm(i,j)=(-1.0_pr)**(i+j);
       END DO
    END DO
    
    IF( SUM(SUM(sgn,DIM=2)) == 4.0_pr ) THEN  ! all pozitive verticies
       area_cut_cell=1.0_pr
    ELSE IF( SUM(SUM(sgn,DIM=2)) == -4.0_pr ) THEN ! all negative verticies
       area_cut_cell=0.0_pr
    ELSE IF( ALL( SUM(sgn,DIM=1) == 0.0_pr ) .AND. ALL( SUM(sgn,DIM=2) == 0.0_pr ) ) THEN ! different alternative signs along the edges, i.e (-1)^(i+j)
       area_cut_cell=0.0_pr
       WRITE(*, '("ERROR: resolution is to coarse, element is double crossed")')
       STOP
    ELSE IF( SUM(SUM(sgn,DIM=2)) == -2.0_pr ) THEN ! 3 negative and one positive verticies
       size=0.0_pr
       DO i = 0,1
          size(1) = size(1) + ABS(SUM(perm(0:1,i)*sgn(0:1,i)))*MAXVAL(f_local(0:1,i))/SUM(ABS(f_local(0:1,i)))
          size(2) = size(2) + ABS(SUM(perm(i,0:1)*sgn(i,0:1)))*MAXVAL(f_local(i,0:1))/SUM(ABS(f_local(i,0:1)))
       END DO
       area_cut_cell = 0.125_pr*PRODUCT(size)
    ELSE IF( SUM(SUM(sgn,DIM=2)) == 0.0_pr ) THEN ! 2 negative and 2 positive
       area_cut_cell=0.0_pr
       DO i = 0,1
          area_cut_cell = area_cut_cell &
                        + ABS(SUM(perm(0:1,i)*sgn(0:1,i)))*MAXVAL(f_local(0:1,i))/SUM(ABS(f_local(0:1,i))) &
                        + ABS(SUM(perm(i,0:1)*sgn(i,0:1)))*MAXVAL(f_local(i,0:1))/SUM(ABS(f_local(i,0:1)))
       END DO
       area_cut_cell = 0.25_pr*area_cut_cell
    ELSE IF( SUM(SUM(sgn,DIM=2)) == 2.0_pr ) THEN ! 3 positive and one negative verticies
       size=0.0_pr
       DO i = 0,1
          size(1) = size(1) + ABS(SUM(perm(0:1,i)*sgn(0:1,i)))*MINVAL(f_local(0:1,i))/SUM(ABS(f_local(0:1,i)))
          size(2) = size(2) + ABS(SUM(perm(i,0:1)*sgn(i,0:1)))*MINVAL(f_local(i,0:1))/SUM(ABS(f_local(i,0:1)))
       END DO
       area_cut_cell = 1.0_pr-0.125_pr*PRODUCT(size)
    END IF
  END FUNCTION area_cut_cell
    
   SUBROUTINE area_calc(u_in, area)
    !   USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT (IN)  :: u_in
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: D1, D2, D3, D4
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: C1, C2, C3, C4

    REAL (pr), INTENT (INOUT) :: area
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER, DIMENSION (dim, 4) :: ixyz
    INTEGER, DIMENSION (4) :: ind_vec
    INTEGER :: i, ii, j, step, n_res
    REAL (pr):: s

    CALL get_all_local_h (h_arr)

    n_res=100

    !--bilinear stuff
    IF(ALLOCATED(D1)) DEALLOCATE(D1)
    ALLOCATE ( D1(n_res+1,n_res+1) )
    IF(ALLOCATED(D2)) DEALLOCATE(D2)
    ALLOCATE ( D2(n_res+1,n_res+1) )
    IF(ALLOCATED(D3)) DEALLOCATE(D3)
    ALLOCATE ( D3(n_res+1,n_res+1) )
    IF(ALLOCATED(D4)) DEALLOCATE(D4)
    ALLOCATE ( D4(n_res+1,n_res+1) )

    CALL pre_calc_bilinear(D1, D2, D3, D4, n_res)
    !--

    !--bicubic stuff
    ! IF(ALLOCATED(C1)) DEALLOCATE(C1)
    ! ALLOCATE ( C1(n_res+1) )
    ! IF(ALLOCATED(C2)) DEALLOCATE(C2)
    ! ALLOCATE ( C2(n_res+1) )
    ! IF(ALLOCATED(C3)) DEALLOCATE(C3)
    ! ALLOCATE ( C3(n_res+1) )
    ! IF(ALLOCATED(C4)) DEALLOCATE(C4)
    ! ALLOCATE ( C4(n_res+1) )

    ! CALL pre_calc_cubic(C1, C2, C3, C4, n_res)
    !--

    area=0.0_pr !initialization
    ixyz = 0 ! initialization

    step = 1  !OLEG: you are going through j_lev level, ixyz is indexed on j_lev

    DO i = 0, nxyz(1) - 1, step !OLEG: it should be 0
       DO j = 0, nxyz(2) - 1, step !OLEG: it should be 0
          ixyz(1,1) = i
          ixyz(1,2) = i+step
          ixyz(1,3) = i
          ixyz(1,4) = i+step
          ixyz(2,1) = j
          ixyz(2,2) = j
          ixyz(2,3) = j+step
          ixyz(2,4) = j+step

          !OLEG: treatment of periodic case, wrapping up indeices
          DO ii = 1, 4
             ixyz(1:dim,ii) = (1-prd(1:dim))*ixyz(1:dim,ii) + prd(1:dim)*MOD(ixyz(1:dim,ii)+9*nxyz(1:dim),nxyz(1:dim))
          END DO

          CALL get_indices_by_coordinate(4, ixyz, j_lev, ind_vec, 0)

          !--ind_vec indices: 1=i00, 2=i10, 3=i01, 4=i11

          IF (MINVAL(u_in(ind_vec(1:4))) .GE. 0.5_pr) THEN !OLEG 0.5 level should be included
             area=area+1.0_pr
          ELSE IF (MAXVAL(u_in(ind_vec(1:4))) .LT. 0.5_pr) THEN
          ELSE
             !--uncomment bicubic stuff when calling bicubic
             ! CALL bicubic (s, ind_vec(1), ind_vec(2), ind_vec(3), ind_vec(4), C1, C2, C3, C4, n_res)
             CALL bilinear (u_in, s, ind_vec(1), ind_vec(2), ind_vec(3), ind_vec(4), D1, D2, D3, D4, n_res)
             area=area+s
          END IF
       END DO
    END DO
    area=area*MINVAL(h_arr(1,:))*MINVAL(h_arr(2,:))

  END SUBROUTINE area_calc
  
  SUBROUTINE bilinear (u_in, s, i00, i10, i01, i11, D1, D2, D3, D4, n_res) 
    IMPLICIT NONE
    
    REAL (pr), DIMENSION (nwlt), INTENT (IN)  :: u_in
    INTEGER , INTENT (IN)  :: i00, i10, i01, i11, n_res
    REAL (pr), DIMENSION (n_res+1,n_res+1), INTENT (IN) :: D1, D2, D3, D4
    REAL (pr), INTENT (out)  :: s

    REAL (pr), DIMENSION (n_res+1,n_res+1) :: f

    REAL (pr), DIMENSION (2, 2) :: Q
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i, j

    CALL get_all_local_h (h_arr)

    DO j = 1, n_res+1
       f(:,j)=u_in(i00)*D1(:,j)+u_in(i10)*D2(:,j)+u_in(i01)*D3(:,j)+u_in(i11)*D4(:,j)
    END DO

    s=0.0_pr
    DO j=1, n_res
       DO i=1, n_res

          !--bilnear on psi
          ! s=s+max(0.0_pr,sign(1.0_pr,(MIN(MINVAL(f(i:i+1,j)),MINVAL(f(i:i+1,j+1)))-0.5_pr)))
          s=s+max(0.0_pr,sign(1.0_pr,(MIN(f(i,j),f(i+1,j),f(i,j+1),f(i+1,j+1)) -0.5_pr)))
          ! IF (MIN(f(i,j),f(i+1,j),f(i,j+1),f(i+1,j+1)) .GT. 0.5_pr) then
          !--bilnear on phi
          ! IF (MIN(f(i,j),f(i+1,j),f(i,j+1),f(i+1,j+1)) .GT. 0.0_pr) then
          !    s=s+1.0_pr  
          ! END IF
       END DO
    END DO
    s=s/REAL(n_res**2,pr)

  END SUBROUTINE bilinear

  SUBROUTINE pre_calc_bilinear(D1, D2, D3, D4, n_res)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: n_res
    REAL (pr), DIMENSION (n_res+1,n_res+1), INTENT (OUT) :: D1, D2, D3, D4
    REAL (pr), DIMENSION (n_res+1) :: t1
    INTEGER :: i, j

    DO i=1,n_res+1
       t1(i)=REAL(i-1)/REAL(n_res)
    END DO

    DO j = 1, n_res+1
       D1(:,j)= (1-t1(:))*(1-t1(j))   ! u(i00,1)*
       D2(:,j)= (t1(:))*(1-t1(j))     ! u(i10,1)*
       D3(:,j)= (1-t1(:))*(t1(j))     ! u(i01,1)*
       D4(:,j)= (t1(:))*(t1(j))       ! u(i11,1)*
    END DO

  END SUBROUTINE pre_calc_bilinear

  SUBROUTINE bicubic (u_in, s, i00, i10, i01, i11, C1, C2, C3, C4, n_res)
    IMPLICIT NONE
    
    REAL (pr), DIMENSION (nwlt), INTENT (IN)  :: u_in
    INTEGER , INTENT (IN)  :: i00, i10, i01, i11, n_res
    REAL (pr), INTENT (out)  :: s
    REAL (pr)  :: sudo_dx, sudo_dy, xa, xb, ya, yb, x1, y1
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: f_vec
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: u1, u2, dy1, dy2, t1
    REAL (pr), DIMENSION (n_res+1), INTENT (IN) :: C1, C2, C3, C4
    REAL (pr), DIMENSION (nwlt, dim) :: du, dxy
    REAL (pr), DIMENSION (n_var, nwlt, dim) :: d2u

    REAL (pr), DIMENSION (2, 2) :: Q
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i, j, meth_central

    meth_central  = HIGH_ORDER + BIASING_NONE   
    !--du(:,1), du(:,1) 
    CALL c_diff_fast(u_in(:), du, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)
    !--dxy(:,2)
    CALL c_diff_fast(du(:,1), dxy, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)

    CALL get_all_local_h (h_arr)

    IF(ALLOCATED(t1)) DEALLOCATE(t1)
    ALLOCATE ( t1(n_res+1) )
    IF(ALLOCATED(u1)) DEALLOCATE(u1)
    ALLOCATE ( u1(n_res+1) )
    IF(ALLOCATED(u2)) DEALLOCATE(u2)
    ALLOCATE ( u2(n_res+1) )
    IF(ALLOCATED(dy1)) DEALLOCATE(dy1)
    ALLOCATE ( dy1(n_res+1) )
    IF(ALLOCATED(dy2)) DEALLOCATE(dy2)
    ALLOCATE ( dy2(n_res+1) )

    IF(ALLOCATED(f_vec)) DEALLOCATE(f_vec)
    ALLOCATE ( f_vec(n_res+1,n_res+1) )

    CALL cubic(u1, u_in(i00), u_in(i10), du(i00,1), du(i10,1), n_res, C1, C2, C3, C4)
    CALL cubic(u2, u_in(i01), u_in(i11), du(i01,1), du(i11,1), n_res, C1, C2, C3, C4)

    CALL cubic(dy1, du(i00,2), du(i10,2), dxy(i00,2), dxy(i10,2), n_res, C1, C2, C3, C4)
    CALL cubic(dy2, du(i01,2), du(i11,2), dxy(i01,2), dxy(i11,2), n_res, C1, C2, C3, C4)

    DO i=1,n_res+1

       CALL cubic(f_vec(:,i), u1(i), u2(i), dy1(i), dy2(i), n_res, C1, C2, C3, C4)

    END DO

    s=0.0_pr
    DO j=1, n_res
       DO i=1, n_res

          ! s=s+max(0.0_pr,sign(1.0_pr,(MIN(MINVAL(f_vec(i:i+1,j)),MINVAL(f_vec(i:i+1,j+1)))-0.5_pr)))
          s=s+max(0.0_pr,sign(1.0_pr,(MIN(f_vec(i,j),f_vec(i+1,j),f_vec(i,j+1),f_vec(i+1,j+1))-0.5_pr)))

       END DO
    END DO
    s=s/REAL(n_res**2,pr)

  END SUBROUTINE bicubic

  SUBROUTINE pre_calc_cubic(C1, C2, C3, C4, n_res)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n_res+1), INTENT (OUT) :: C1, C2, C3, C4

    INTEGER , INTENT (IN) :: n_res
    REAL (pr), DIMENSION (n_res+1) :: t1
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i

    CALL get_all_local_h (h_arr)

    DO i=1,n_res+1
       t1(i)=REAL(i-1)/REAL(n_res)
    END DO

    C1(:)= (2.0_pr*t1(:)**3-3.0_pr*t1(:)**2+1)                    !      *u1
    C2(:)= (t1(:)**3-2.0_pr*t1(:)**2+t1(:))*MINVAL(h_arr(1,:))    !      *du1! &
    C3(:)= (-2.0_pr*t1(:)**3+3.0_pr*t1(:)**2)                     !      *u2
    C4(:)= (t1(:)**3-t1(:)**2)*MINVAL(h_arr(1,:))                 !      *du2

  END SUBROUTINE pre_calc_cubic

  SUBROUTINE cubic(f_vec, u1, u2, du1, du2, n_res, C1, C2, C3, C4)
    IMPLICIT NONE

    REAL (pr), INTENT (IN) :: u1, u2, du1, du2
    INTEGER , INTENT (IN) :: n_res
    REAL (pr), DIMENSION (n_res+1), INTENT (OUT) :: f_vec
    REAL (pr), DIMENSION (n_res+1), INTENT (IN) :: C1, C2, C3, C4

    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i

    CALL get_all_local_h (h_arr)

    f_vec(:)= C1(:)*u1 + C2(:)*du1 + C3(:)*u2 + C4(:)*du2

  END SUBROUTINE cubic

END MODULE user_case
