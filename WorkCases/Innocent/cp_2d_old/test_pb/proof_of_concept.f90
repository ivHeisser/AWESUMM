!> \brief Module user_case, allows user to describe its case by writing th body of subroutines used by the solver.
!! \detail User should provide body of routines defined here. These routines are named user_xxx and are call by the solver.
!! many variables imported from included modules are availaible as global variables.
!! - ne number of equation defining the problems, this is usually equql to the numbers of unknowns variable to solve
!! - ng number of discrete values defining each single unknown variable
!! - dim dimension of the physical space in which the problem is being solved
!! - t current integration time
!! - 
!! - 
!! - 
!! - 
!! - 
!! - 
!! - 
!! - 
!! - 
!! - 
!! - 
!! 
!<
MODULE user_case
  !
  ! Case elliptic poisson 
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
  USE com_tools

  !constants
  !
  ! case specific variables
  !
  INTEGER n_var_vorticity ! start of vorticity in u array
  INTEGER n_var_pressure  ! start of pressure in u array

!!!!!!!!!!!!!!!!!!!
  REAL(pr) :: rg_costb
  REAL(pr), PRIVATE :: rg_mu, rg_sigma, rg_v0, rg_omega, rg_alpha
  INTEGER , PRIVATE :: ig_var_v_idx! index of the additional variable for advection velocity

  !INTEGER , PRIVATE, DIMENSION(3) :: iga_Mvector !> Wavelets count at coarse scale
  LOGICAL :: lg_direct ,& !> running the direct model
             lg_adjoint

  REAL(pr), PRIVATE, DIMENSION(3) :: rga_x0

  REAL(pr), PRIVATE, ALLOCATABLE, DIMENSION(:) :: rga_obsgap, rga_obsgapb
  INTEGER , PRIVATE, ALLOCATABLE, DIMENSION(:) :: iga_obs_idx !> observation indices
  TYPE(exchange_param) :: tg_ep !> exchange parameter structure, used to exchange informations between the minimizer and the solver
  TYPE(obs_structure)  :: tg_obs

  !
  ! local variables
  !
  REAL(pr)  :: nu
  

  LOGICAL :: divgrad

  ! debug flag to be read from .inp file to test database independent interpolation
  LOGICAL, PRIVATE :: test_interpolate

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
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    LOGICAL :: do_verb
    INTEGER :: i
    
    do_verb = .TRUE.
    IF (PRESENT(VERB)) do_verb = VERB
    
    IF (do_verb) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE Elliptic '
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 2 ! dim
    n_time_levels = 1  !--# time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1 !advection velocity
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 1 ! 0 <--> No exact solution

    ig_var_v_idx = n_integrated + 1
    n_var_pressure  = n_var_time_levels ! ! no pressure

    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings


    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the call to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    IF( dim == 3 ) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt)  'u'
       WRITE (u_variable_names(2), u_variable_names_fmt)  'p'
    ELSE IF(dim == 2) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt)  'u'
       WRITE (u_variable_names(2), u_variable_names_fmt)  'p'
    ELSE IF(dim == 1) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt)  'u'
       WRITE (u_variable_names(2), u_variable_names_fmt)  'p'
    END IF

    WRITE (u_variable_names(ig_var_v_idx), u_variable_names_fmt) 'w'

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt(1:1,0) = .TRUE. !--Initially adapt on integrated variables at first time level
    n_var_adapt(1:1,1) = .TRUE. !--After first time step adapt on 

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate(1:n_var,0) = .TRUE. 

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln(:,0:1) = .TRUE.



    !
    ! setup which variables we will save the solution
    !
    n_var_save(:) = .TRUE. ! save all for restarting code


    ! Setup which variables are required on restart
    !
    n_var_req_restart = .FALSE.
    n_var_req_restart(1:n_integrated) = .TRUE.
    !
    !--Time level counters for NS integration
    !   Used for integration meth2
    ! n0 is current time step
    ! n1 is t_n-1 time step
    ! n2 is t_n-2 time step
    !
    n0 = 1; n1 = n0+dim; n2 = n1+dim


    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = 1 ! MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array of we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    IF (do_verb) THEN
       PRINT *, 'n_integrated = ',n_integrated 
       PRINT *, 'n_time_levels = ',n_time_levels
       PRINT *, 'n_var_time_levels = ',n_var_time_levels 
       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF

  END SUBROUTINE  user_setup_pde

  !> \brief read input variables from input file ("case_name"_pde.inp) 
  !!
  !! \detail
  !! Read input from "case_name"_pde.inp file
  !! case_name is in string file_name read from command line
  !! in read_command_line_input()
  !< 
  SUBROUTINE user_read_input()
    IMPLICIT NONE
    INTEGER il_dim
    
    call input_real ('nu',nu,'stop', ' nu: viscosity coefficient')

    !call input_real ('', , 'stop', ' : obs error standard deviation')    
    
    !CALL input_real_vector ('', , , 'stop', ' : control params')!model


    
    CALL read_ep(tg_ep)
    tg_obs%obs_fileName    = get_obs_fileName(tg_ep)
    tg_obs%obsgap_fileName = get_obsgap_fileName(tg_ep)

    rg_alpha  = tg_ep%ra_b_ctl(1) + tg_ep%ra_ctl(1)
    rga_x0(1) = tg_ep%ra_b_ctl(2) + tg_ep%ra_ctl(2)
    rg_sigma  = tg_ep%ra_b_ctl(3) + tg_ep%ra_ctl(3)
    
    rg_omega  = tg_ep%r_omega
    rg_mu     = tg_ep%r_mu
    rg_v0     = tg_ep%r_v0

    CALL debug('', 'In user_read_input ***********************************')
    CALL debug(rg_alpha , '   rg_alpha = ')
    CALL debug(rga_x0(1), '   rga_x0(1)= ')
    CALL debug(rg_sigma , '   rg_sigma = ')
    !CALL print_ep(tg_ep)
    
    lg_direct = .FALSE.
    lg_adjoint= .FALSE.
    SELECT CASE(tg_ep%aa_action)
    CASE (RUN_COST) !cost function recquired
       lg_direct = .TRUE.
       CALL init_cost()
       !CALL cost(tg_ep%ra_ctl, tg_obs%ra_times, tg_ep%r_cost)
       !CALL write_ep(tg_ep)
    CASE (RUN_GRADIENT) !gradient of the cost function recquired
       lg_adjoint = .TRUE.
       CALL init_grad()
       CALL adjoint_zeroing()
       !CALL costb(tg_ep%ra_ctl, tg_ep%ra_grad, tg_obs%ra_times, tg_ep%r_cost, rg_costb)
       !CALL write_ep(tg_ep)
    CASE (MAKE_OBS) !make observations for twin experiments
       lg_direct = .TRUE.       
       CALL init_twin_obs
       !CALL make_obs
    CASE (RUN_DIRECT) ! direct model run recquired 
       lg_direct = .TRUE.
       !CALL init_direct()
       !CALL direct(rga_ctl, rga_time, rga_traj)
       WRITE(*, *) 'user_pre_process: nothing to do for <'//TRIM(tg_ep%aa_action)//'>'
    CASE (RUN_ADJOINT)! adjoint model run recquired
       lg_adjoint = .TRUE.
       !CALL init_adjoint()
       !CALL adjoint(...)
       WRITE(*, *) 'user_pre_process: nothing to do for <'//TRIM(tg_ep%aa_action)//'>'
    CASE DEFAULT
       WRITE(*, *) 'user_pre_process: unknow action <'//TRIM(tg_ep%aa_action)//'>'
       STOP
    END SELECT

  END SUBROUTINE user_read_input
  
  !> Set the exact solution for comparison to the simulated solution
  !!
  !! \param[in,out] u state variable for exact solution, array to fill in the exact solution
  !! \param[in] nlocal number of active wavelets   
  !! \param[in] ne_local total number of equations
  !! \param[in] t time of current time step 
  !! \param[in] l_n_var_exact_soln_index index into the elements of u for which we need to find the exact solution
  !<
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)

  END SUBROUTINE  user_exact_soln

  !< \brief Computes initial condition for the first variable of the direct problem
  !! \param[in] id_ng size of the state vector
  !! \details
  !! uses the global variables x and rg_sigma
  !>
  FUNCTION direct_initial_condition(id_ng) RESULT(rla_u)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_ng
    REAL(KIND=pr), DIMENSION(id_ng) :: rla_u
    
    !rga_x0 = ( MINVAL(x,1)+MAXVAL(x,1) )/2
    rla_u = 0
    !WHERE ( x(:, 2)==MINVAL(x(:, 2)) ) rla_u = rg_alpha*exp( -( x(:, 1) - rga_x0(1))**2/(2 * rg_sigma**2) )
    rla_u = rg_alpha*exp( -( x(:, 1) - rga_x0(1))**2/(2 * rg_sigma**2) )
    CALL debug('', 'In direct_initial_condition ***********************************')
    CALL debug(rg_alpha , '   rg_alpha  = ')
    CALL debug(rga_x0(1), '   rga_x0(1) = ')
    CALL debug(rg_sigma , '   rg_sigma  = ')
    
  END FUNCTION direct_initial_condition

  !> Computes initial condition, this is the system state at initial time
  !! \param[in, out] u sytem state
  !! \param[in] nlocal number of grid point in each single variable of the system state
  !! \param[in] ne_local number of equation in the system of PDE
  !! \param[in] t_local time associated to the initial condition
  !! \param[in] scl [to be specified]
  !! \param[in] scl_fltwt [to be specified]
  !! \param[in, out] iter [to be specified]
  !!
  !! \detail here this routine is used as the driver for the minimizer algorithm
  !<
  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER  , INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    REAL (pr), INTENT (IN)   :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(ne_local) :: scl_u
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: eq1, eq2, il_neq!number of equations to be solve, just for test purposes.

    clip = 0 !no clipping for Dirichlet BC
    u(:, 1) = direct_initial_condition(nlocal)! exp( -( x(:, 1) - x0(1) )**2/(2 * rg_sigma**2) )
    u(:, 2) = 0.0_pr

    scl_u = 1.0_pr
    CALL debug('', 'In user_initial_conditions : calling  Laplace_rhs***')
    f = Laplace_rhs (u, nlocal, ne_local, HIGH_ORDER)

    IF(lg_direct .AND. lg_adjoint)THEN  !both direct and adjoint simulation required
       eq1 = 1
       eq2 = 2
    ELSE IF(lg_direct)THEN !only direct simulation required, when called by the routine <cost>
       eq1 = 1
       eq2 = 1
    ELSE IF(lg_adjoint) THEN !only adjoint required, when called by the routine <costb>
       eq1 = 2
       eq2 = 2
    ELSE
       PRINT*, 'Nothing to do********************************'
       STOP
    END IF

    il_neq = eq2 - eq1 + 1
    CALL debug('', 'In user_initial_conditions : calling Linsolve ***')
    CALL Linsolve ( u(:, eq1:eq2), f(:, eq1:eq2), tol2, nlocal, il_neq, clip, Laplace, Laplace_diag, SCL=scl_u )  !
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

    INTEGER :: ie, ii, shift
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    !
    ! There are periodic BC conditions
    !


  END SUBROUTINE user_algebraic_BC

  !> \brief
  !!
  !<
  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE user_algebraic_BC_diag

  !> \brief
  !!
  !<
  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, ii, shift
    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE user_algebraic_BC_rhs

  !> \brief
  !!
  !<
  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    !------------ not used in this case

  END SUBROUTINE user_project

  !> \brief Computes the advection velocity
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] id_nlocal 
  !! \detail computes the advection velocity field on the grid associate to jlev wavelet decomposition
  !<
  FUNCTION advection_velocity(id_jlev, id_nlocal)RESULT(rla_v)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_jlev
    INTEGER, INTENT(IN) :: id_nlocal
    REAL (pr), DIMENSION ( id_nlocal  ) :: rla_v!spatial advection velocity field. No component in the time direction, to be adapted according to the number of spatial dimensions
    INTEGER :: ibi, face_type, nloc, j, wlt_type, j_df, k, i, ii, id, vshift
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL(KIND=pr) :: rl_omega

    rl_omega = 2*pi
  
    i_p_face(0) = 1
    DO ibi=1,dim
       i_p_face(ibi) = i_p_face(ibi-1)*3
    END DO
    !computing advection velocity
    DO j = 1, id_jlev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             !face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             DO j_df = j, j_lev
                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i 
!! /!\alert ...
                   ii = i+ indx_DB(id_jlev,wlt_type,face_type,j)%shift !!*************************shift not defined********************
                   id = 1
                   vshift=(id-1)*id_nlocal
                   rla_v(vshift+ii) = rg_v0*sin( rl_omega*x(i,2) )
                   !DO id = 1, dim-1!advection velocity only along spatial dimensions
                      !vshift=(id-1)*id_nlocal
                      !rla_v(vshift+ii) = rg_v0*sin( rl_omega*x(i,2) )
                      !a(shift+ii) =(1.0_pr+4.0_pr*x(i,2)*(x(i,1)**2-x(i,1)))
                      !ax(shift+ii)= 4.0_pr*x(i,2)*(2.0_pr*x(i,1)-1.0_pr)
                   !END DO
                END DO
             END DO
          END DO
       END DO
    END DO

  END FUNCTION advection_velocity

  !> \brief direct model equation
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] rda_u state variable
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION direct(id_jlev, rda_u, id_ng, id_neq, id_meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION ( id_ng*id_neq ), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION ( id_ng*id_neq ) :: direct
    REAL (pr), DIMENSION ( id_ng  ) :: rla_v!spatial advection velocity field. No component in the time direction, to be adapted according to the number of spatial dimensions

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_neq,id_ng, dim) :: dub, du, d2u
    REAL (pr), DIMENSION (: , :, :), POINTER :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !PRINT*, ' direct starting <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_fast (rda_u, dub, du_dummy, id_jlev, id_ng, meth_backward, 10, id_neq, 1, id_neq)!first order derivatives for direct model, for time dimension
    CALL c_diff_fast (rda_u, du , d2u     , id_jlev, id_ng, meth_central , 11, id_neq, 1, id_neq)!first order der and laplacian for spatial dimensions

    rla_v = advection_velocity(id_jlev, id_ng)

    !****first equation of the  direct model
    ie = 1
    shift=(ie-1)*id_ng
    direct(shift+1:shift+Nwlt_lev(id_jlev,1)) = dub(ie, 1:Nwlt_lev(id_jlev,1), dim) !time dimension
    DO idim = 1, dim-1
       direct(shift+1:shift+Nwlt_lev(id_jlev,1)) = direct(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            - nu*d2u(ie, 1:Nwlt_lev(id_jlev,1), idim)&
            + rla_v(1:Nwlt_lev(id_jlev,1))*du( ie ,1:Nwlt_lev(id_jlev,1),idim)
    END DO
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1

       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             IF( face(1) == -1  ) THEN                                 ! Xmin face, entire face
                direct(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))    !Boundaries conditions
              ELSE IF( face(1) == 1 ) THEN                              ! Xmax face, entire face
                direct(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))    !Boundaries conditions
             ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
                direct(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))    !boundaries conditions in the time direction
             END IF
          END IF
       END IF
    END DO

    !PRINT*, ' direct ending <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
  END FUNCTION direct

  !> \brief adjoint model equation
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] rda_u state variable
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION adjoint(id_jlev, rda_u, id_ng, id_neq, id_meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION ( id_ng*id_neq ), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION ( id_ng*id_neq ) :: adjoint
    REAL (pr), DIMENSION ( id_ng  ) :: rla_v!spatial advection velocity field. No component in the time direction, to be adapted according to the number of spatial dimensions

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_neq,id_ng, dim) :: duf, du, d2u
    REAL (pr), DIMENSION (1       ,id_ng, dim) :: dv!single advection velocity, to be adapted according to the number of spatial dimensions
    REAL (pr), DIMENSION (: , :, :), POINTER :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !PRINT*, ' adjoint starting vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv '
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_fast (rda_u, duf, du_dummy, id_jlev, id_ng, meth_forward , 10, id_neq, 1, id_neq)!first order derivatives for adjoint model, for time dimension
    CALL c_diff_fast (rda_u, du , d2u     , id_jlev, id_ng, meth_central , 11, id_neq, 1, id_neq)!first order der and laplacian for spatial dimensions

    rla_v = advection_velocity(id_jlev, id_ng)
    CALL c_diff_fast (rla_v, dv,  du_dummy, id_jlev, id_ng, meth_central , 10, 1, 1, 1)

    !****first equation of the adjoint model
    ie = 1
    shift=(ie-1)*id_ng
    adjoint(shift+1:shift+Nwlt_lev(id_jlev,1)) = duf(ie, 1:Nwlt_lev(id_jlev,1), dim) !time dimension
    DO idim = 1, dim-1
       adjoint(shift+1:shift+Nwlt_lev(id_jlev,1)) = adjoint(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            + nu*d2u(ie, 1:Nwlt_lev(id_jlev,1), idim)&
            + rla_v(1:Nwlt_lev(id_jlev,1))*du( ie ,1:Nwlt_lev(id_jlev,1),idim)&
            + rda_u(shift+1:shift+Nwlt_lev(id_jlev,1))*dv( 1, 1:Nwlt_lev(id_jlev,1), idim)
    END DO
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1

       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             IF( face(1) == -1  ) THEN                    ! Xmin face, entire face
                adjoint(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))      !Boundaries conditions
             ELSE IF( face(1) == 1 ) THEN                ! Xmax face, entire face
                adjoint(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))      !Boundaries conditions
             ELSE IF( ALL( face(1:2) == (/0, 1/) ) ) THEN ! Ymin face, edges || to X only, no corners
                adjoint(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))      !boundaries conditions in the time direction
             END IF
          END IF
       END IF
    END DO
    !PRINT*, ' adjoint ending vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv '
  END FUNCTION adjoint
  
  !> \brief Computes the left hand side of time indepemdent problem written as F(u) = 0
  !! \param[in] jlev level of computation, level refers to wavelet decomposition
  !! \param[in] u state variable
  !! \param[in] nlocal size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] ne_local number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION ( nlocal*ne_local ), INTENT (INOUT) :: u
    REAL (pr), DIMENSION ( nlocal*ne_local ) :: Laplace
    INTEGER :: il_dshift, il_ashift
    
    il_dshift = -nlocal
    !PRINT*, 'Entering Laplace ************************************************'
    !direct model
    IF(lg_direct)THEN
       il_dshift = 0
       Laplace(il_dshift+1:il_dshift+nlocal) = direct(jlev, u(il_dshift+1:il_dshift+nlocal), nlocal, 1, meth)
    ELSE
       il_dshift = -nlocal
    END IF

    !adjoint model
    IF(lg_adjoint)THEN
       il_ashift = il_dshift + nlocal
       Laplace(il_ashift+1:il_ashift+nlocal) = adjoint(jlev, u(il_ashift+1:il_ashift+nlocal), nlocal, 1, meth)
    END IF
    
    !PRINT*, 'Ending Laplace ************************************************'
  END FUNCTION Laplace

  !> \brief Computes the diagonal part of direct model equations
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION direct_diag(id_jlev, id_ng, id_neq, id_meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (1:id_ng*id_neq) :: direct_diag
    REAL (pr), DIMENSION ( id_ng  ) :: rla_v

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_ng,dim) :: dub, du, d2u
    REAL (pr), DIMENSION (:, :), POINTER :: du_dummy ! passed when only calculating 1st derivative.

    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !PRINT*, ' direct_diag starting >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>'
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_diag (dub, du_dummy, id_jlev, id_ng, meth_backward, meth_backward, 10)
    CALL c_diff_diag (du , d2u     , id_jlev, id_ng, meth_central , meth_central , 11)

    rla_v = advection_velocity(id_jlev, id_ng)

    !****first equation : direct model
    ie = 1
    shift=(ie-1)*id_ng
    direct_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = dub(1:Nwlt_lev(id_jlev,1),dim)
    DO idim = 1,dim-1
       direct_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = direct_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            - nu*d2u(1:Nwlt_lev(id_jlev,1),idim)&
            + rla_v(shift+1:shift+Nwlt_lev(id_jlev,1))*du( 1:Nwlt_lev(id_jlev,1), idim)
    END DO
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! 2-D (1D + time)
             IF( face(1) == -1  ) THEN                                    ! Xmin face, entire face
                direct_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
             ELSE IF( face(1) == 1 ) THEN                                 ! Xmax face, entire face
                direct_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
             ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN                 ! Ymin face, edges || to X only, no corners
                direct_diag(shift+iloc(1:nloc)) = 1.0_pr                 !initial condition
             END IF
          END IF
       END IF
    END DO

    !PRINT*, ' Ending direct_diag >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>'
  END FUNCTION direct_diag

  !> \brief Computes the diagonal part of adjoint model equations
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION adjoint_diag(id_jlev, id_ng, id_neq, id_meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (id_ng*id_neq) :: adjoint_diag
    REAL (pr), DIMENSION ( id_ng  ) :: rla_v

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_ng,dim) :: duf, du, d2u
    REAL (pr), DIMENSION (id_ng,dim) :: dv
    REAL (pr), DIMENSION (:, :), POINTER :: du_dummy ! passed when only calculating 1st derivative.

    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !PRINT*, ' adjoint_diag starting ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^'
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_diag (duf, du_dummy, id_jlev, id_ng, meth_forward, meth_forward, 10)!first order derivatives for adjoint model
    CALL c_diff_diag (du , d2u     , id_jlev, id_ng, meth_central, meth_central, 11)

    rla_v = advection_velocity(id_jlev, id_ng)
    CALL c_diff_diag (dv , du_dummy, id_jlev, id_ng, meth_central, meth_central, 10)

    !****second equation : adjoint model
    ie = 1
    shift=(ie-1)*id_ng
    adjoint_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = duf(1:Nwlt_lev(id_jlev,1),dim) !time dimension
    DO idim = 1,dim-1
       adjoint_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = adjoint_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            + nu*d2u(1:Nwlt_lev(id_jlev,1),idim)&
            + rla_v(1:Nwlt_lev(id_jlev,1))*du( 1:Nwlt_lev(id_jlev,1), idim)&
            + dv(1:Nwlt_lev(id_jlev,1), idim)
    END DO
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)
          
          IF(nloc > 0 ) THEN ! 2-D (1D + time)
             IF( face(1) == -1  ) THEN                                    ! Xmin face, entire face
                adjoint_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
             ELSE IF( face(1) == 1 ) THEN                                 ! Xmax face, entire face
                adjoint_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
             ELSE IF( ALL( face(1:2) == (/0, 1/) ) ) THEN                 ! Ymin face, edges || to X only, no corners
                adjoint_diag(shift+iloc(1:nloc)) = 1.0_pr                 !initial condition
             END IF
          END IF
       END IF
    END DO
       
    !PRINT*, ' Ending adjoint_diag ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^'
  END FUNCTION adjoint_diag
  
  !> \brief Computes the diagonal of the left hand side of time indepemdent problem written as F(u) = 0
  !! \param[in] jlev level of computation, level refers to wavelet decomposition
  !! \param[in] nlocal size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] ne_local number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION Laplace_diag (jlev, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Laplace_diag
    INTEGER :: il_dshift, il_ashift

    !PRINT*, 'Entering Laplace_diag ***************************** ne_local = ', ne_local
    il_dshift = -nlocal

    !direct model
    IF(lg_direct)THEN
       il_dshift = 0
       Laplace_diag(il_dshift+1:il_dshift+nlocal) = direct_diag (jlev, nlocal, 1, meth)
    END IF

    !adjoint model
    IF(lg_adjoint)THEN
       il_ashift = il_dshift + nlocal
       Laplace_diag(il_ashift+1:il_ashift+nlocal) = adjoint_diag(jlev, nlocal, 1, meth)
    END IF

    !PRINT*, 'Ending Laplace_diag ************************************************'
  END FUNCTION Laplace_diag

!/!\attention, u is the full size u of size nlocal*ne_local
  FUNCTION direct_rhs(rda_u, id_ng, id_neq, id_meth)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (id_ng* id_neq), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION (id_ng) :: direct_rhs

    INTEGER :: i, ii, ie, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (id_ng, dim) :: Xdel
    REAL (pr), DIMENSION (id_neq, id_ng, dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    CALL debug('', ' Entering direct_rhs  *******************************')
    !PRINT*, ' SHAPE(x), SHAPE(direct_rhs) = ', SHAPE(x),'//', SHAPE(direct_rhs)
    direct_rhs  = 0.0_pr
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          !PRINT*, '   nloc, face_type / max(facetype) =  ', nloc, face_type, ' / ', 3**dim - 1
          IF(nloc > 0 ) THEN ! 2-D (1D + time)
             IF( face(1) == -1  ) THEN                    !Xmin face, entire face
                direct_rhs(iloc(1:nloc)) = 0.0_pr         !Dirichlet conditions
             ELSE IF( face(1) == 1 ) THEN                 !Xmax face, entire face
                direct_rhs(iloc(1:nloc)) = 0.0_pr         !Dirichlet conditions
             ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN !Ymin face, edges || to X only, no corners
                direct_rhs(iloc(1:nloc)) = rg_alpha*exp( -( x(iloc(1:nloc), 1) - rga_x0(1))**2/(2 * rg_sigma**2) )!initial condition for direct model
             END IF
          END IF
       END IF
    END DO
    CALL debug('', ' Ending direct_rhs  *******************************')
    !IF(.NOT.lg_m1qn3_initialization) PAUSE
  END FUNCTION direct_rhs


  FUNCTION adjoint_rhs(rda_u, id_ng, id_neq, id_meth)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (id_ng* id_neq), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION (id_ng) :: adjoint_rhs

    INTEGER :: i, ii, ie, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (id_ng, dim) :: Xdel
    REAL (pr), DIMENSION (id_neq, id_ng, dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !adjoint_rhs  = cos( 4*pi*( x(:,1) - rga_x0(1) )**2 + 4*pi*( x(:,2) - rga_x0(2) )**2 )
    CALL debug('', ' Entering adjoint_rhs  *******************************')
    !PRINT*, ' SHAPE(x), SHAPE(adjoint_rhs) = ', SHAPE(x),'//', SHAPE(adjoint_rhs)
 
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          !PRINT*, '   nloc, face_type / max(facetype) =  ', nloc, face_type, ' / ', 3**dim - 1
          IF(nloc > 0 ) THEN ! 2-D (1D + time)
             IF( face(1) == -1  ) THEN                    !Xmin face, entire face
                adjoint_rhs(iloc(1:nloc)) = 0.0_pr      !Dirichlet conditions
             ELSE IF( face(1) == 1 ) THEN                 !Xmax face, entire face
                adjoint_rhs(iloc(1:nloc)) = 0.0_pr      !Dirichlet conditions
             ELSE IF( ALL( face(1:2) == (/0, 1/) ) ) THEN !Ymax face, edges || to X only, no corners, final condition for adjoint model
                adjoint_rhs(iloc(1:nloc)) = 0.0_pr      !Final condition for adjoint model
             END IF
          END IF
       END IF
    END DO
    CALL debug('', ' forcing term based on obs gap')
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx, 1&
    )! Initialization
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx, 0&
    )! Extraction
    adjoint_rhs(iga_obs_idx) = tg_obs%ra_obsgap*tg_obs%ra_Rm1
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx,-1&
    )! Cleaning
    CALL debug('', ' Ending adjoint_rhs  *******************************')

  END FUNCTION adjoint_rhs

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth_in)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal, ne_local) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (nlocal,dim) :: Xdel
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL(pr) :: r(nlocal), Q(nlocal)
    REAL (pr), DIMENSION(dim) :: x0
    

    !PRINT*, 'Entering Laplace_rhs  ******************************* j_lev = ', j_lev
    CALL debug( SHAPE(Laplace_rhs), 'SHAPE(Laplace_rhs) = ')
    CALL debug('', 'In Laplace_rhs, calling direct_rhs')
    IF(lg_direct )  Laplace_rhs(:, 1) = direct_rhs (u, nlocal, 1, meth_in)
    CALL debug('', 'In Laplace_rhs, calling adjoint_rhs')
    IF(lg_adjoint) Laplace_rhs(:, 2) = adjoint_rhs(u, nlocal, 1, meth_in)
    CALL debug('', 'In Laplace_rhs, end of  adjoint_rhs')

    !PRINT*, 'Laplace_rhs ending ********************************************'
  END FUNCTION Laplace_rhs

  !> \brief Compute the right hand side of the PDE
  !!
  !<
  FUNCTION user_rhs (u_integrated,p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)    :: dp
  
    user_rhs = 0.0_pr
    !--Set operator on boundaries
!!$    IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) &
!!$         CALL user_algebraic_BC_rhs (user_rhs, ne, ng, j_lev)
    
  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..
    
    user_Drhs = 0.0_pr
  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.

    user_Drhs_diag = 0.0+pr
  END FUNCTION user_Drhs_diag

  !>
  !!
  !<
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
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u

    ! debug: test database independent interpolation
    IF (test_interpolate) CALL user_interpolate (u)

  END SUBROUTINE user_stats

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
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


    ! Calculate the vorticity if we are in the main integration loop and we
    ! are saving the solution
    ! 
    ! NOTE we do not calculate vorticity in initial adaptation because
    ! derivatives are not setup yet (to save memmory)
    ! This shoild be changed eventually DG

    u(:, ig_var_v_idx) = rg_v0*sin( rg_omega*x(:,2) )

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
  SUBROUTINE user_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE precision
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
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
    !
  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE parallel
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

    DO i = 1, nwlt
       cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i)
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO
    CALL parallel_global_sum( REALMAXVAL=cfl_out )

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

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure
    user_sound_speed = 0.0_pr

  END FUNCTION user_sound_speed



  !-----------------------------------------------------------------------------------
  SUBROUTINE user_interpolate ( u )
    ! This is an example of database independent interpolation subroutine usage;
    ! predefined number of points and stack allocation has been used for that example.
    ! Read also the info inside subroutine interpolate of module wavelet_filters_mod
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, n_var), INTENT (IN) :: u
    REAL (pr), DIMENSION (n_var, nwlt, dim) :: du, d2u
    INTEGER, PARAMETER :: x_size = 5000                  ! number of points to interpolate into
    REAL(pr) :: points(dim,x_size)
    INTEGER :: var(1:n_var)                           ! interpolate for all variables
    REAL (pr) :: res(1:n_var,1:x_size)                ! result of the interpolation
    INTEGER :: i, j, interpolation_order, var_size
    LOGICAL, SAVE :: BEEN_HERE = .FALSE.              ! file initialization flag
    INTEGER, PARAMETER :: iunit = 91                  ! ...
    INTEGER, SAVE :: set_counter = 0
    REAL(pr), PARAMETER :: MARGIN = 0.3_pr            ! margin
    REAL (4)  :: t0(0:2), t1(0:2)
    INTEGER :: cproc, ixyz(1:dim)

    BEEN_HERE = .FALSE. ! force overwriting

    ! set output file for debugging
    IF (BEEN_HERE) THEN
       ! open file for appending
       OPEN (UNIT=iunit, FILE='int'//TRIM(par_rank_str)//'.agr', FORM='formatted', STATUS='old', POSITION='append', ERR=1)
    ELSE
       ! create new file
       ! and write XMGR header
       OPEN (UNIT=iunit, FILE='int'//TRIM(par_rank_str)//'.agr', FORM='formatted', STATUS='unknown', ERR=1)
       WRITE (iunit,'("@g0 hidden false")')
       BEEN_HERE = .TRUE.
    END IF

    
    ! compute first derivatives to be passed to interpolate()
    ! for 2.5 order interpolation
    CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 10, n_var, 1, n_var)
    DO i=1,n_var
       WRITE (*,'("   MAXVAL(ABS(u(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
       WRITE (*,'("   MAXVAL(ABS(du(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(du(i,1:nwlt,1:dim)))
    END DO
    

    ! interpolate for all n_var variables,
    ! set var_size and var(:) respectively
    var_size = n_var
    DO i=1,n_var
       var(i) = i
    END DO


    ! predefine points to interpolate into
    ! diagonal has been used for that example
    DO i=1,x_size
       DO j=1,dim ! xx(0:nxyz(:),1:dim)
          points(j,i) = MARGIN + xx(0,j) + (xx(nxyz(j),j) - xx(0,j) - 2*MARGIN)*(i-1)/(1.0*(x_size-1))
       END DO
    END DO


    ! perform interpolation for different orders
    ! and write XMGR file ordered by the first coordinate
    DO interpolation_order = 1,1 !0,2 !0,2
       CALL CPU_TIME( t0(interpolation_order) )
       CALL interpolate( u, du, nwlt, n_var, &
            x_size, points, interpolation_order, var_size, var, &
            res, &                                    ! output interpolation result
            VERB = .TRUE.)                            ! show interpolation tree statistics (default T)
       CALL CPU_TIME( t1(interpolation_order) )
!!$       DO j=1, n_var
!!$          DO i=1,x_size
!!$             ixyz(1:dim) = INT( (points(1:dim,i)-xx(0,1:dim))/(xx(nxyz(j),j) - xx(0,j))*nxyz(1:dim) )
!!$             CALL DB_get_proc_by_coordinates (ixyz, j_lev, cproc)
!!$             IF (cproc.EQ.par_rank) &
!!$                  WRITE (iunit,'(2(E12.5,1X))') points(1,i), res(j,i)
!!$          END DO
!!$          WRITE (iunit,'("&")')
!!$       END DO
    END DO
    set_counter = set_counter + 1
    
    
    ! close XMGR file
    CLOSE (iunit)
    WRITE (*, '("   DEBUG: 0,1,3 order interpolation sets written ",I5," times")') set_counter
    DO interpolation_order = 0,2
       WRITE (*, '("CALL interpolate (USING CPU_TIME) = ", es12.5)') t1(interpolation_order) - t0(interpolation_order)
    END DO
    !PAUSE
    IF (set_counter.EQ.2) THEN
       CALL parallel_finalize
       STOP
    END IF
    
    
    ! error handling
    RETURN
1   PRINT *, 'ERROR while opening XMGR file'
    STOP 'in user_interpolate'
    
  END SUBROUTINE user_interpolate
  
  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    
    SELECT CASE(tg_ep%aa_action)
    CASE (RUN_COST) !cost function required
       CALL cost(tg_ep%ra_ctl, tg_ep%r_cost)
    CASE (RUN_GRADIENT) !gradient of the cost function required
       CALL costb(tg_ep%ra_ctl, tg_ep%ra_grad, rg_costb)
    CASE (MAKE_OBS) !make observations for twin experiments
       CALL make_twin_obs()
    CASE (RUN_DIRECT) ! direct model run required 
       WRITE(*, *) 'user_post_process: nothing to do for <'//TRIM(tg_ep%aa_action)//'>'
    CASE (RUN_ADJOINT)! adjoint model run required
       WRITE(*, *) 'user_post_process: nothing to do for <'//TRIM(tg_ep%aa_action)//'>'
    CASE DEFAULT
       WRITE(*, *) 'Unknow action <'//TRIM(tg_ep%aa_action)//'>'
       STOP
    END SELECT
    CALL write_ep(tg_ep)
  END SUBROUTINE user_post_process

!!Data assimilation routines

  !> initializes the environment for the computation of the cost function
  SUBROUTINE init_cost()
    IMPLICIT NONE

    CALL read_obs(tg_obs)
    CALL allocate_cost()
  END SUBROUTINE init_cost

  SUBROUTINE allocate_cost()
    IMPLICIT NONE

    IF( ALLOCATED(rga_obsgap ) ) DEALLOCATE(rga_obsgap )
    IF( ALLOCATED(iga_obs_idx) ) DEALLOCATE(iga_obs_idx)
    ALLOCATE(&
         rga_obsgap (tg_obs%i_nobs),&
         iga_obs_idx(tg_obs%i_nobs) &
    )
  END SUBROUTINE allocate_cost

  !> initializes the environment for the computation of the gradient of the cost function
  SUBROUTINE init_grad()
    IMPLICIT NONE

    CALL read_obsgap(tg_obs)
    CALL print_os_gap(tg_obs)
    CALL allocate_cost()
    IF( ALLOCATED(rga_obsgapb) ) DEALLOCATE(rga_obsgapb)
    ALLOCATE( rga_obsgapb(tg_obs%i_nobs) )
  END SUBROUTINE init_grad
  
  !> zeroing adjoint variables
  SUBROUTINE adjoint_zeroing()
    IMPLICIT NONE
    !rga_trajb     = 0.0_cp
    rga_obsgapb   = 0.0_cp
    tg_ep%ra_grad = 0.0_cp
    rg_costb = 1.0_cp
  END SUBROUTINE adjoint_zeroing
  
  !> \brief Computes the cost funtion
  !! \param[in] rda_ctl control vector
  !! \param[out] rd_cost contains the value of the cost function
  !<
  SUBROUTINE cost(rda_ctl, rd_cost)
    IMPLICIT NONE
    !parameters for the cost function
    REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_ctl
    REAL(KIND=cp), INTENT(OUT)              :: rd_cost
    !local variables

    !statements
    CALL debug('', 'Entering cost ++++++++++++++++++++++++++++')
    !compute the cost
    CALL debug(tg_obs%i_nobs            , ' tg_obs%i_nobs = ')
    CALL debug(SIZE(tg_obs%ia_int_coord), ' SIZE(tg_obs%ia_int_coord) = ')
    CALL debug(SIZE(iga_obs_idx)        , ' SIZE(iga_obs_idx) = ')
    
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx, 1&
    )! Initialization
    
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx, 0&
    )! Extraction
    CALL debug('', 'In cost : after getting indexes ************')
    tg_obs%ra_obsgap = u(iga_obs_idx, 1) - tg_obs%ra_obs
    rd_cost = &
         0.5_pr*SUM(tg_ep%ra_Bm1*rda_ctl**2)&!background term
         + 0.5_pr*SUM(tg_obs%ra_Rm1*tg_obs%ra_obsgap**2) + 0.5_pr*SUM(tg_ep%ra_Bm1*rda_ctl**2)
    
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx,-1&
    )! Cleaning
    CALL write_obsgap(tg_obs)
    CALL print_os_gap(tg_obs)
    CALL debug('', 'Exiting cost ++++++++++++++++++++++++++++')
  END SUBROUTINE cost
  
  !> \brief compute the gradient of the cost funtion
  !<
  SUBROUTINE costb(rda_ctl, rda_ctlb, rd_costb)
    IMPLICIT NONE
    REAL(KIND=cp),DIMENSION(:),INTENT(IN)    :: rda_ctl
    REAL(KIND=cp),DIMENSION(:),INTENT(INOUT) :: rda_ctlb
    REAL(KIND=cp),INTENT(INOUT)              :: rd_costb
    !local variables

    !statements
    
    CALL debug('', 'Entering costb *************************************')
    !compute the gradient
    rda_ctlb = tg_ep%ra_Bm1*rda_ctl

    !gradient with respect to the amplitude
    IF(tg_ep%l_amplitude)THEN
       rda_ctlb(1) = rda_ctlb(1) &
            - SUM( u(:,2)*exp( -(x(:,1)- rga_x0(1) )**2/(2.0_pr*rg_sigma**2) ), mask = x(:,2)==rga_x0(2) )
    END IF

    !gradient with respect to the location of the gaussian
    IF(tg_ep%l_location) THEN
       rda_ctlb(2) = rda_ctlb(2) &
            - SUM( 2.0_pr*u(:,2)*( (x(:,1)- rga_x0(1))/(2.0_pr*rg_sigma**2))&
                   *exp( -(x(:,1)- rga_x0(1) )**2/(2.0_pr*rg_sigma**2) ),&
                   mask = x(:,2)==rga_x0(2)&
                 )
    END IF

    !gradient with respect to the standard deviation of the gaussian
    IF(tg_ep%l_sigma) THEN
       rda_ctlb(3) = rda_ctlb(3) &
            - SUM( 2.0_pr*u(:,2)*( (x(:,1)- rga_x0(1))**2/(2.0_pr*rg_sigma**3))&
                   *exp( -(x(:,1)- rga_x0(1) )**2/(2.0_pr*rg_sigma**2) ),&
                   mask = x(:,2)==rga_x0(2)&
                 )
    END IF
    CALL debug(COUNT(x(:,2)==rga_x0(2)), 'costb: COUNT(x(:,2)==rga_x0(2)) = ')
    CALL debug('', 'Exiting costb *************************************')
  END SUBROUTINE costb

  SUBROUTINE init_twin_obs()
    IMPLICIT NONE
    !local variables
    INTEGER  :: ibx, ibt, il_idx, il_nobs_x, il_nobs_t, il_nobs

    CALL debug('', 'Entering init_twin_obs *********************')
    !compute obs locations and dates
    !extract obs
    il_nobs_x = Mxyz(1)*2**(J_MN-1) - 1
    il_nobs_t = Mxyz(2)*2**(J_MN-1) - 1
    il_nobs   = il_nobs_x * il_nobs_t
    CALL allocate_obs(tg_obs, il_nobs, dim, INT_COORD)
    tg_obs%i_obs_level = J_MN
    tg_obs%i_nb_dim    = dim
    
    CALL debug(il_nobs_x    , '  il_nobs_x ... = ')
    CALL debug(il_nobs_t    , '  il_nobs_t ... = ')
    CALL debug(tg_obs%i_nobs, '  tg_obs%i_nobs = ')

    ALLOCATE( iga_obs_idx(tg_obs%i_nobs) )
    il_idx = 0
    DO ibt = 1, il_nobs_t
       DO ibx = 1, il_nobs_x
          il_idx = il_idx + 1
          tg_obs%ia_int_coord(1, il_idx) = ibx
          tg_obs%ia_int_coord(2, il_idx) = ibt
       END DO
    END DO
    CALL debug('', 'Exiting init_twin_obs *********************')
  END SUBROUTINE init_twin_obs
  
  SUBROUTINE make_twin_obs()
    IMPLICIT NONE

    CALL debug('', 'Entering make_twin_obs *********************')

    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx, 1&
    )!initialization
    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx, 0&
    )!extraction

    tg_obs%ra_obs   = u(iga_obs_idx, 1)
    tg_obs%ra_sigma = 1.0_pr

    CALL get_indices_by_coordinate(&
         tg_obs%i_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_int_coord, j_lev, iga_obs_idx,-1&
    )!cleaning
    
    CALL write_obs(tg_obs)
    CALL debug('', '  In make_twin_obs, obs contains :')
    CALL print_os(tg_obs)
    CALL debug('', 'Exiting make_twin_obs *********************')
  END SUBROUTINE make_twin_obs

  SUBROUTINE print_obs(ida_obs_coord, rda_uobs)
    INTEGER , DIMENSION(:,:), INTENT(IN) :: ida_obs_coord
    REAL(pr), DIMENSION(:), INTENT(IN) :: rda_uobs
    INTEGER ::  ibj
    
    WRITE(*,*) ' Num  Coord1  Coord2  Value'
    WRITE(*,*) '--------------------------'
    
    DO ibj = 1, SIZE(rda_uobs)
       WRITE(*, '(I5, I8, I8, E10.2)') ibj, ida_obs_coord(:, ibj), rda_uobs(ibj)
    END DO
  END SUBROUTINE print_obs
!!!!!!!!!!!!!!!!!!!!
END MODULE user_case
