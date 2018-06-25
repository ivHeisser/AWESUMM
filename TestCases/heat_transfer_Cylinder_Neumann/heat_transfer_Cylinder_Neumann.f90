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
  USE variable_mapping
  USE sizes
  USE share_kry
  USE vector_util_mod
  USE field
  USE input_file_reader
  USE debug_vars
  USE check_Drhs_and_Drhs_diag
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array
  INTEGER n_var_temp      ! start of temperature
  INTEGER n_var_chi       ! start of mack chi
  INTEGER n_var_cond      ! start of heat conductivity

  REAL (pr) :: nu1     ! kinematic viscosity (1/Re)heat conduction in bulk
  REAL (pr) :: nu2     ! kinematic viscosity (1/Re)heat conduction in the obstacle
  REAL (pr) :: delta_nu! the width of smooth changing of viscosity from nu1 to nu2
  REAL (pr) :: T_0     ! Temperature of the top wall + initial temperature
  REAL (pr) :: T_1     ! Temperature of the lower wall
  REAL (pr),DIMENSION (2) :: cyl! Cylinder coordinate
  REAL (pr) :: rad
  REAL (pr) :: Tobst   ! Temperature on the obstacle
  REAL (pr) :: Qobst   ! Flux to the obstacle
  REAL (pr) :: eta_C   ! Brinkman coefficient
  REAL (pr) :: delta_Jmx !thickness of hyperbolic equation area
  INTEGER, PARAMETER :: Tdim = 1
  REAL (pr),ALLOCATABLE:: cond(:),chi(:),nor(:,:)
CONTAINS

  !
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exeact solution exists to compare to during the run.
  ! We also set the variable names that are used when the result files are written.
  !
  ! The following variables must be setup in this routine:
  !
  !
  ! n_integrated     ! first n_integrated eqns will be acted on for time integration
  ! n_var_additional !
  ! n_var
  !
  !
  !
  !
  SUBROUTINE  user_setup_pde ( VERB )
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: incompressible Poiseulle - Couette flow channel flow '
       PRINT *, '*****************************************************'
    END IF

    !register_var( var_name, integrated, adapt, interpolate, exact, saved, req_restart, FRONT_LOAD )
    CALL register_var( 'T ',       integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='T_old'  )
    CALL register_var( 'chi ',     integrated=.FALSE.,  adapt=(/.TRUE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='chi_old'  )
    CALL register_var( 'cond ',    integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='cond old'  )
    CALL register_var( 'pressure ',integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., IC_MAP_NAME='pressure_old' )
!    CALL register_var( 'T_old ',       integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.TRUE.,.TRUE./),   saved=.TRUE., req_restart=.TRUE.)
!    CALL register_var( 'pressure_old ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE.)
    CALL setup_mapping()
    CALL print_variable_registery( FULL=.TRUE.)

    n_var_pressure  = get_index('pressure ')
    n_var_temp      = get_index('  T    ')
    n_var_chi       = get_index('  chi ')
    n_var_cond      = get_index('  cond ')
    ALLOCATE ( Umn(1:n_var) )
    Umn = 0.0_pr !set up here if mean quantities are not zero and used in scales or equation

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
       u(i,n_var_temp) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu1*(t_local+t_zero)) ) &
            /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu1*t_local) )
    END DO

    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal


  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr) :: t_zero
    INTEGER :: i
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr

    IF ( IC_restart_mode .EQ. 0 ) THEN
       DO i =1, nlocal
          u(i,n_var_temp) = T_1  - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu1*(t_local+t_zero)) ) &
               /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu1*t_local) )
       END DO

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
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii, shift
    !REAL (pr), DIMENSION (ne_nlocal,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    DO ie = n_var_temp, n_var_temp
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
                IF( face(Tdim) == -1  ) THEN                          ! Ymin face (entire face)
                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( face(Tdim) == 1  ) THEN                      ! Ymax face (entire face)
                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Lu(iloc(1:nloc),ie) = du(ie,iloc(1:nloc),2)  !Neuman conditions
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
    ! REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call
    !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

    DO ie = n_var_temp,n_var_temp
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
                IF( face(Tdim) == -1 ) THEN                        ! Ymin face (entire face)
                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                !Dirichlet conditions
!!$                Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( face(Tdim) == 1  ) THEN                    ! Ymax face (entire face)
                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                !Dirichlet conditions
!!$                Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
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

    DO ie =n_var_temp, n_var_temp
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
                IF( face(Tdim) == -1  ) THEN                    ! Ymin face (entire face)
                   rhs(shift+iloc(1:nloc)) = T_1
                ELSE IF( face(Tdim) == 1 ) THEN                ! Ymax face (entire face)
                   rhs(shift+iloc(1:nloc)) = T_0
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f

    INTEGER :: i
	INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip


  END SUBROUTINE user_project

  FUNCTION user_rhs (u_integrated,p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs


    INTEGER :: ie, shift,i
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim)    :: du, d2u,ku,du_diffBD,du_diffFD
    REAL (pr), DIMENSION (dim,ng,dim):: kdu,kd2u
    REAL (pr), DIMENSION (ng,dim)       :: dp
    !REAL (pr), DIMENSION (ng)           :: cond_f,chi_f
    !REAL (pr), DIMENSION(ng,dim)        :: nor
    REAL (pr), DIMENSION(ne,ng)        :: dudn
    INTEGER :: meth_central,meth_backward,meth_forward
    !order is set in calling function
    meth_central  = meth + BIASING_NONE     !to allow for constant flux testing
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD
    print *, 'meths=',meth,meth_central ,meth_backward ,meth_forward
    !delta_Jmx = 3.0_pr*MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
    PRINT *, 'delta_Jmx=',delta_Jmx
    IF (IMEXswitch .LE. 0) THEN

       DO ie = n_var_temp, n_var_temp
          shift = ng*(ie-1)
          user_rhs(shift+1:shift+ng) = 0.0_pr
       END DO

    END IF
    ku=0.0_pr
    kdu=0.0_pr
    IF (IMEXswitch .GE. 0) THEN

       CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, meth_central, 10, ne, 1, ne) !du
       CALL c_diff_fast(u_integrated, du_diffBD, d2u, j_lev, ng, meth_backward, 10, ne, 1, ne)
       CALL c_diff_fast(u_integrated, du_diffFD, d2u, j_lev, ng, meth_forward,  10, ne, 1, ne)

       !--Form right hand side of heat equations
       DO ie = n_var_temp, n_var_temp
          shift = ng*(ie-1)
          DO i=1,ng
             ku(ie,i,:)=cond(i)*du(ie,i,:)
          END DO


          CALL c_diff_fast(ku(ie,:,:), kdu, kd2u, j_lev, ng, meth_central, 10, dim, 1, dim) !kdu
          dudn(ie,:) = 0.5_pr*SUM( du_diffBD(ie, :, :)*(nor(:,:) + ABS(nor(:,:))) + du_diffFD(ie, :, :)*(nor(:,:) - ABS(nor(:,:))) ,DIM=2)



          print *,'h=', h(:,1:dim)
          print *, 'j_mx=',j_mx,'delta_JMX=',delta_Jmx

          user_rhs(shift+1:shift+ng) =(1.0_pr-chi)*(kdu(1,:,1)+kdu(2,:,2)) - chi*(dudn(ie,:) - Qobst)/eta_C!-chi_f*(u_integrated(:,ie)-Tobst)/eta_C
       END DO
       !---------------- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC
    END IF

  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs, int_Drhs_debug
    REAL (pr), DIMENSION (ng) :: pressure_prev

    INTEGER :: ie, shift,i
    REAL (pr), DIMENSION (2*ne,ng,dim)  :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim)  :: d2u,du_diffBD,du_diffFD ! 2nd derivatives for u
    REAL (pr), DIMENSION (ne  ,ng,dim)  :: ku ! passed when only calculating 1st derivative.
    REAL (pr), DIMENSION (dim,ng,dim)::kdu,kd2u
    !Find batter way to do this!! du_dummy with no storage..
    !REAL (pr), DIMENSION (ng)           :: cond_f,chi_f
    !REAL (pr), DIMENSION(ng,dim)        :: nor
    REAL (pr), DIMENSION(ne,ng)         :: dudn
    INTEGER :: meth_central,meth_backward,meth_forward

    meth_central  = meth + BIASING_NONE     !to allow for constant flux testing
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    IF (IMEXswitch .LE. 0) THEN

       DO ie = n_var_temp, n_var_temp
          shift = ng*(ie-1)
          user_Drhs(shift+1:shift+ng) = 0.0_pr
       END DO

    END IF
    ku=0.0_pr
    kdu=0.0_pr
    IF (IMEXswitch .GE. 0) THEN

       CALL c_diff_fast(u, du(1:ne,:,:), d2u, j_lev, ng, meth_central, 10, ne , 1, ne )
       CALL c_diff_fast(u, du_diffBD, d2u, j_lev, ng, meth_backward, 10, ne, 1, ne)
       CALL c_diff_fast(u, du_diffFD, d2u, j_lev, ng, meth_forward,  10, ne, 1, ne)

       DO ie = n_var_temp, n_var_temp
          shift = ng*(ie-1)

          DO i=1,ng
             ku(ie,i,:)=cond(i)*du(ie,i,:)
          END DO
          CALL c_diff_fast(ku(ie,:,:), kdu, kd2u, j_lev, ng, meth_central, 10, dim, 1, dim)


          dudn(ie,:) = 0.5_pr*SUM( du_diffBD(ie, :, :)*(nor(:,:) + ABS(nor(:,:))) + du_diffFD(ie, :, :)*(nor(:,:) - ABS(nor(:,:))) ,DIM=2)

          !CALL c_diff_fast(u_integrated(1:ng,ie), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
         ! user_Drhs(shift+1:shift+ng) = kdu(ie,:,1,1)+kdu(ie,:,2,2)
          user_Drhs(shift+1:shift+ng) =(1.0_pr-chi)*( kdu(1,:,1)+kdu(2,:,2))-chi*dudn(ie,:)/eta_C!-chi_f*u(:,ie)/eta_C
       END DO

    END IF
    CALL user_Drhs_debug(user_rhs, pressure_prev, int_Drhs_debug, user_Drhs, u, u_prev_timestep_loc, meth, ng, ne )

  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift,i
    REAL (pr), DIMENSION (ng,dim) :: du, d2u,kdu,kd2u,du_diffBD,du_diffFD
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !REAL (pr), DIMENSION (ng)           :: cond_f,chi_f
    !REAL (pr), DIMENSION(ng,dim)        :: nor
    REAL (pr), DIMENSION(ng)         :: dudn
    INTEGER :: meth_central,meth_backward,meth_forward

    meth_central  = meth + BIASING_NONE     !to allow for constant flux testing
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD
    IF (IMEXswitch .LE. 0) THEN

       DO ie = n_var_temp, n_var_temp
          shift = ng*(ie-1)
          user_Drhs_diag(shift+1:shift+ng) = 1.0_pr
       END DO

    END IF
    IF (IMEXswitch .GE. 0) THEN
       !PRINT *, cond,SIZE(cond),'nor=',nor(:,:),'chi=',chi
       !
       ! does not rely on u so we can call it once here
       !negative ID ignores the second method. d2u finds immediately.
       CALL c_diff_diag(du, d2u, j_lev, ng, meth_central, meth_central, -01) !d2u
       CALL c_diff_diag(du_diffBD(:, :), d2u(:, :), j_lev, ng, meth_backward, meth_backward, 10)
       CALL c_diff_diag(du_diffFD(:, :), d2u(:, :), j_lev, ng, meth_forward,  meth_forward,  10)
       DO ie = n_var_temp, n_var_temp
          shift = ng*(ie-1)
      !    DO i=1,ng
             !chi_f (i) = obstacle_ind(x(i,:))
             !cond_f(i) = conduct     (x(i,:))
             !nor(i,1) = (cyl(1)-x(i,1))/SQRT((x(i,1)-cyl(1))**2+(x(i,2)-cyl(2))**2)
             !nor(i,2) = (cyl(2)-x(i,2))/SQRT((x(i,1)-cyl(1))**2+(x(i,2)-cyl(2))**2)
             !IF(ISNAN(nor(i,1)).OR.ISNAN(nor(i,2))) then
            !    nor(i,1)=0.0_pr
          !      nor(i,2)=0.0_pr
        !     END IF
      !    END DO
          !delta_Jmx = 3.0_pr*MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))

          dudn(:) = 0.5_pr*SUM( du_diffBD(:, :)*(nor(:,:) + ABS(nor(:,:))) + du_diffFD(:, :)*(nor(:,:) - ABS(nor(:,:))) ,DIM=2)
          !CALL c_diff_fast(u_integrated(1:ng,ie), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
         ! user_Drhs_diag(shift+1:shift+ng) = cond*SUM(d2u,2)
          user_Drhs_diag(shift+1:shift+ng) =(1.0_pr-chi)*cond(:)*SUM(d2u,2)-chi*(dudn(:))/eta_C!-chi_f/eta_C
       END DO

    END IF

  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
  END FUNCTION user_chi


  FUNCTION user_mapping ( xlocal, nlocal, t_local )
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping

    user_mapping(:,1:dim) = xlocal(:,1:dim)

  END FUNCTION user_mapping
  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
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

  call input_real ('nu1',nu1,'stop', &
       ' nu1: heat conduction coefficient in bulk')

  call input_real ('nu2',nu2,'stop', &
       ' nu2: heat conduction coefficient')

  call input_real ('delta_nu',delta_nu, 'stop', &
       'delta_nu, width of viscosity changing')

  call input_real ('T_0',T_0,'stop', &
       ' T_0: initial temperature')

  call input_real ('T_1',T_1,'stop', &
       ' T_1: temperature at Xmin')

  call input_real_vector ('cyl', cyl, 2, 'stop', &
       ' cyl: cylinder coordinate')

  call input_real ('rad', rad, 'stop', &
       ' rad: cylinder coordinate')

  call input_real ('Tobst', Tobst, 'stop', &
       ' Tobst, Temperature on the obstacle')

  call input_real ('Qobst', Qobst, 'stop', &
       ' Qobst, Flus to the obstacle')

  call input_real ('eta_C', eta_C, 'stop', &
       ' eta_C, Characteristic penalization coefficient')

  !delta_Jmx = 3*MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
  !delta_Jmx = 3.0_pr/(4.0_pr*2.0_pr**REAL(j_mx-2,pr))
  !PRINT *, 'delta_Jmx=',delta_Jmx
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
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: t_zero
    INTEGER :: i
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    DO i =1, nwlt
       u(i,n_var_pressure) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu1*(t_local+t_zero)) ) &
            /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu1*t_local) )
        !u(i,n_var_chi) = obstacle_ind(x(i,:))
        !u(i,n_var_cond)= conduct(x(i,:))
    END DO
    u(:,n_var_chi)=chi
    u(:,n_var_cond)=cond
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
    !       Use the subroutine scales of default_util.f90 as an example,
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

  use_default = .FALSE.

  floor = 1e-12_pr
  cfl_out = floor

  CALL get_all_local_h (h_arr)

!!$  DO i = 1, nwlt
!!$     cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i)
!!$     cfl_out = MAX (cfl_out, MAXVAL(cfl))
!!$  END DO
  IF (u(1,1).EQ.u(1,1)+1.0_pr) THEN
     WRITE (*,*) 'INFINITE'
     PAUSE
  END IF
  cfl_out = 1.0_pr ! no CFL condition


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

END SUBROUTINE  user_sgs_force


  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    INTEGER :: i
    Print*, ' user_pre_process is doing nwlt=',nwlt
    !ALLOCATE (cond(1:10000),chi(1:10000))
    !IF (ALLOCATED(cond).AND.SIZE(cond).EQ.nwlt) GOTO 90
    IF (ALLOCATED (cond)) DEALLOCATE(cond,chi,nor)
    Print*, ' user_pre_process1 DONE'
    ALLOCATE (cond(nwlt),chi(nwlt),nor(nwlt,dim))
    Print*, ' user_pre_process2 DONE'
  90 CONTINUE
      ! print *, 'h=',h
      delta_Jmx = 3*MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
    DO i=1,nwlt
       chi (i) = obstacle_ind(x(i,:))
       cond(i) = conduct     (x(i,:))
       nor(i,:) = norm(x(i,:))
    END DO

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    Print *, 'user_post_process'
  !  DEALLOCATE(cond,chi)
  END SUBROUTINE user_post_process

  FUNCTION obstacle_ind (x)
    IMPLICIT NONE
    REAL (pr), DIMENSION (dim), INTENT(IN) :: x
    REAL (pr)                ::obstacle_ind

    !PRINT *, 'Obst_delta_Jmx=',delta_Jmx
    IF (SUM((x(:)-cyl(:))**2.0_pr,1).GE.(rad-delta_Jmx/2.0_pr)**2.0_pr.AND. &
        SUM((x(:)-cyl(:))**2.0_pr,1).LE.(rad+delta_Jmx/2.0_pr)**2.0_pr) THEN
       obstacle_ind=1.0_pr
    ELSE
       obstacle_ind=0.0_pr
    END IF

  END FUNCTION obstacle_ind

  FUNCTION conduct (coor)
    IMPLICIT NONE
    REAL (pr)::conduct,r2
    REAL (pr), DIMENSION(dim)::coor

    r2=SUM((coor(:)-cyl(:))**2/rad**2,1)
    !conduct=nu1+(nu2-nu1)*TANH(1.0_pr/r2**2)
    conduct=nu1+(nu2-nu1)*0.5_pr*(1.0_pr-TANH((r2-1.0_pr)/delta_nu))

  END FUNCTION conduct

  FUNCTION norm (coor)
    IMPLICIT NONE
    REAL (pr)::r
    REAL (pr), DIMENSION(dim)::coor,norm
    r=SQRT(SUM((coor(:)-cyl(:))**2.0_pr,1))
    IF (r.LE.rad) THEN
      norm(:) = (cyl(:)-coor(:))/r
    ELSE
      norm(:) = -(cyl(:)-coor(:))/r
    END IF
    IF(ISNAN(SUM(norm(:) , 1))) norm(:) =0.0_pr

  END FUNCTION norm

  ! Here is the model parameters

    FUNCTION user_sound_speed (ulocal, ne_local,nlocal,use_default)
      IMPLICIT NONE
      INTEGER, INTENT(IN)                    :: nlocal, ne_local
      REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
      REAL (pr), DIMENSION(nlocal) :: user_sound_speed
      LOGICAL, INTENT(INOUT),OPTIONAL:: use_default
      use_default=.TRUE.
      user_sound_speed = 1.0_pr
    END FUNCTION user_sound_speed

    FUNCTION user_pressure (use_default,props, VelT, AllY, ulocal, nlocal, ne_local, nspec )
     IMPLICIT NONE
     INTEGER, INTENT(IN) :: nlocal, ne_local, nspec
     REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: ulocal
     REAL (pr), DIMENSION (nlocal,dim+1) :: VelT
     REAL (pr), DIMENSION (nlocal,nspec) :: AllY
     REAL (pr), DIMENSION (nlocal) :: user_pressure,sound
     REAL (pr), DIMENSION (nlocal) :: props !cp,cv
     LOGICAL, INTENT(INOUT) :: use_default
     use_default=.TRUE.
     user_pressure = 1.0_pr
    END FUNCTION user_pressure

    FUNCTION user_pressure_drhs (use_default,props, props_prev, VelT, VelT_prev, YAll, YAll_prev, ulocal, ulocal_prev, nlocal, ne_local, nspec)
     IMPLICIT NONE
     INTEGER, INTENT(IN) :: nlocal, ne_local, nspec
     REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: ulocal,ulocal_prev
     REAL (pr), DIMENSION (nlocal) :: user_pressure_drhs
     REAL (pr), DIMENSION (nlocal) :: props,props_prev
     REAL (pr), DIMENSION (nlocal,dim+1) :: VelT, VelT_prev
     REAL (pr), DIMENSION (nlocal,nspec) :: YAll, YAll_prev
     LOGICAL, INTENT(INOUT)  :: use_default
     use_default=.TRUE.
     user_pressure_drhs = 0.0_pr
    END FUNCTION user_pressure_drhs
END MODULE user_case
