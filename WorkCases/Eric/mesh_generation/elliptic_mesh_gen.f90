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
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array

  CHARACTER(len=64), PRIVATE :: MESH_SOLVER 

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
    INTEGER :: i

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Elliptic mesh generator' 
       PRINT *, '*****************************************************'
    END IF

    n_integrated = dim !-- coordinates 

    n_var_additional = 0 
    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0 

    n_var_pressure  = n_integrated   ! Dummy variable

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
    IF( dim >= 1 ) WRITE (u_variable_names(1), u_variable_names_fmt) 'Xcoord  '
    IF( dim >= 2 ) WRITE (u_variable_names(2), u_variable_names_fmt) 'Ycoord  '
    IF( dim >= 3 ) WRITE (u_variable_names(3), u_variable_names_fmt) 'Zcoord  '

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapt on integrated variables at first time level

    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 

    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_integrated,0) = .TRUE.  
    
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_integrated,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:n_var) = .TRUE. ! save all for restarting code

    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array of we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr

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

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    USE curvilinear_mesher
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local

    LOGICAL, SAVE :: first_call = .TRUE. 

    INTEGER :: i,ii

    REAL (pr), DIMENSION(1:nlocal,1:dim) :: f
    INTEGER :: idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

    REAL (pr) :: step_location, step_height, riser_ratio, lower, upper, slope

    ! o-mesh
    REAL (pr) :: perimeter, top_frac, side_frac, break1, break2, break3, radius, outer_radius
    REAL (pr), DIMENSION(nlocal) :: theta 
    REAL (pr), PARAMETER :: PI = 3.14159265358979323846_pr

    INTEGER :: do_smooth

    ! Backwards-facing step parameters
    step_location = 0.5_pr * ( xyzlimits(2,1) + xyzlimits(1,1) )
    step_height = ( xyzlimits(2,2) - xyzlimits(1,2) ) / 4.0_pr
    riser_ratio = 4.0_pr       ! ratio of total points to riser points
    lower = xyzlimits(1,1) + ( xyzlimits(2,1) - xyzlimits(1,1) ) * ( 0.5_pr - 1.0_pr/(2.0_pr * riser_ratio ) )
    upper = xyzlimits(1,1) + ( xyzlimits(2,1) - xyzlimits(1,1) ) * ( 0.5_pr + 1.0_pr/(2.0_pr * riser_ratio ) )

    ! o-mesh parameters

    perimeter = 2.0_pr * ( ( xyzlimits(2,1) - xyzlimits(1,1) ) + ( xyzlimits(2,2) - xyzlimits(1,2) )  )
    top_frac = ( xyzlimits(2,1) - xyzlimits(1,1) ) / perimeter
    side_frac  = ( xyzlimits(2,2) - xyzlimits(1,2) ) / perimeter
    break1 = xyzlimits(1,1) + top_frac * (( xyzlimits(2,1) - xyzlimits(1,1) ) )
    break2 = break1 + side_frac * (( xyzlimits(2,1) - xyzlimits(1,1) ) )
    break3 = break2 + top_frac * (( xyzlimits(2,1) - xyzlimits(1,1) ) )

    radius = 0.5_pr
    theta(:) = 2.0_pr * PI * ( x(:,1) - xyzlimits(1,1) ) / ( xyzlimits(2,1) - xyzlimits(1,1) ) + 0.25_pr * PI

    ! Initialize solution only the first time
    !IF( first_call ) u( 1:nlocal, 1:dim ) = 1.0_pr!x( 1:nlocal, 1:dim )

    outer_radius = SUM( ABS( xyzlimits(1:2,1:dim) ) )/(2*dim)

    IF( first_call ) THEN
      u( 1:nlocal, 1 ) = ( ( x(:,2) - xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) * ( outer_radius - radius ) + radius ) * COS(theta(:))
      u( 1:nlocal, 2 ) = ( ( x(:,2) - xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) * ( outer_radius - radius ) + radius) * SIN(theta(:))
    END IF

    f(:,:) = 0.0_pr

    ! Boundary Conditions
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO
    
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          
          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             ! Default is for computational and physical boundaries to coincide
             IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                     
                f(iloc(1:nloc),1) =  x( iloc(1:nloc), 1 )              
                IF( dim .GE. 2 ) THEN
                  f(iloc(1:nloc),2) =  x( iloc(1:nloc), 2 )     
                END IF
                IF( dim .GE. 3 ) THEN
                  f(iloc(1:nloc),3) =  x( iloc(1:nloc), 3 )     
                END IF
             END IF

             ! **** Replace non-default boundaries *******
             ! Backwards facing step
!             IF( face(1) .EQ. -1 ) THEN           ! Xmin face, entire face
!                slope = step_height / ( xyzlimits(1,2) - xyzlimits(2,2) ) + 1.0_pr
!                IF( dim .GE. 2 ) THEN
!                  f(iloc(1:nloc),2) =  slope * x( iloc(1:nloc), 2 )  - xyzlimits(2,2) * ( slope - 1.0_pr ) 
!
!                  u(iloc(1:nloc),2) =  f( iloc(1:nloc), 2 )              ! Initialize boundary points  
!                END IF
!             END IF
!             !IF( .FALSE. ) THEN           ! Ymin face, entire face
!             IF( face(2) .EQ. -1 ) THEN           ! Ymin face, entire face
!                DO ii = 1,nloc
!                  IF( x(iloc(ii),1) .LE. lower  ) THEN  ! min side 
!                    f(iloc(ii),1) =  ( xyzlimits(1,1) - step_location ) / ( xyzlimits(1,1) - lower ) * x( iloc(ii), 1 )   
!                    IF( dim .GE. 2 )  f(iloc(ii),2) =  xyzlimits(1,2) + step_height     
!                  ELSE IF( x( iloc(ii),1) .LT. upper .AND. x(iloc(ii),1) .GT. lower ) THEN ! on riser
!                    f(iloc(ii),1) = step_location 
!                    IF( dim .GE. 2 )  f(iloc(ii),2) = (step_height) / (lower-upper) * x( iloc(ii),1 ) - (step_height) / (lower-upper) * upper + xyzlimits(1,2)
!                  ELSE
!                    f(iloc(ii),1) =  ( xyzlimits(2,1) - step_location ) / ( xyzlimits(2,1) - upper ) * x( iloc(ii),1 ) &
!                                     + ( 1.0_pr - ( xyzlimits(2,1) - step_location ) / ( xyzlimits(2,1) - upper ) ) * xyzlimits(2,1)
!                  END IF
!                END DO
!                ! Initialize boundary points 
!                u(iloc(1:nloc),1) =  f( iloc(1:nloc), 1 )               
!                IF( dim .GE. 2 ) u(iloc(1:nloc),2) =  f( iloc(1:nloc), 2 )     
!             END IF

             ! O-mesh
             IF( face(2) .EQ. 1 ) THEN           ! Ymax : outer surface 
                DO ii = 1,nloc
                  IF( x( iloc(ii), 1 ) .LT. break1 ) THEN 
                    slope = ( xyzlimits(1,1) - xyzlimits(2,1) ) / ( break1 - xyzlimits(1,1) )
                    f(iloc(ii),1) = slope * x( iloc(ii),1) + xyzlimits(1,1) - slope * break1
                    f(iloc(ii),2) = xyzlimits(2,2)   
                  ELSE IF( x( iloc(ii), 1 ) .LT. break2  & 
                      .AND. x( iloc(ii), 1 ) .GE. break1 ) THEN 
                    slope = ( xyzlimits(2,2) - xyzlimits(1,2) ) / ( break1 - break2 ) 
                    f(iloc(ii),1) = xyzlimits(1,1)   
                    f(iloc(ii),2) = slope * x( iloc(ii),1) + xyzlimits(1,2) - slope * break2 
                  ELSE IF( x( iloc(ii), 1 ) .LT. break3  & 
                      .AND. x( iloc(ii), 1 ) .GE. break2 ) THEN 
                    slope = ( xyzlimits(1,1) - xyzlimits(2,1) ) / ( break2 - break3 ) 
                    f(iloc(ii),1) = slope * x( iloc(ii),1) + xyzlimits(2,1) - slope * break3
                    f(iloc(ii),2) = xyzlimits(1,2) 
                  ELSE IF( x( iloc(ii), 1 ) .GE. break3 ) THEN 
                    slope = ( xyzlimits(1,2) - xyzlimits(2,2) ) / ( break3 - xyzlimits(2,1) ) 
                    f(iloc(ii),1) = xyzlimits(2,1)
                    f(iloc(ii),2) = slope * x( iloc(ii),1) + xyzlimits(1,2) - slope * break3
                  END IF
                END DO
                u(iloc(1:nloc),1) =  f( iloc(1:nloc), 1 )               
                u(iloc(1:nloc),2) =  f( iloc(1:nloc), 2 )     
 
             END IF
             !IF( .FALSE. ) THEN           ! Ymin face, entire face
             IF( face(2) .EQ. -1 ) THEN           ! Ymin face, entire face
                f(iloc(1:nloc),1) = radius * COS(theta(iloc(1:nloc))) 
                f(iloc(1:nloc),2) = radius * SIN(theta(iloc(1:nloc))) 
                u(iloc(1:nloc),1) =  f( iloc(1:nloc), 1 )               
                u(iloc(1:nloc),2) =  f( iloc(1:nloc), 2 )     
             END IF

          END IF
       END IF
    END DO
    

    ! Limiter
    !WHERE ( u(:,1) .GT. 0.0_pr )
    !  u(:,1) = MAX( radius * COS(theta(:)), u(:,1) ) 
    !ELSEWHERE
    !  u(:,1) = MIN( radius * COS(theta(:)), u(:,1) )  
    !END WHERE
    !WHERE ( u(:,2) .GT. 0.0_pr )
    !  u(:,2) = MAX( radius * SIN(theta(:)), u(:,2) ) 
    !ELSEWHERE
    !  u(:,2) = MIN( radius * SIN(theta(:)), u(:,2) ) 
    !END WHERE

!    do_smooth = 0
!    DO i = 1,nlocal
!      IF ( SQRT( u(i,1)**2 + u(i,2)**2 ) .LT. radius ) THEN
!        u(i,1) = radius * COS(theta(i))
!        u(i,2) = radius * SIN(theta(i))
!        do_smooth = 1 
!      END IF 
!    END DO
!    CALL parallel_global_sum( INTEGER=do_smooth )
!    IF( do_smooth .NE. 0 )CALL diffsmooth ( u(:,1:dim ), nlocal, dim, HIGH_ORDER, 01, 0, 0.1_pr, -0.1_pr, 10.0_pr, j_lev, j_lev, 1, .TRUE. )
    IF(first_call)CALL diffsmooth ( u(:,1:dim ), nlocal, dim, HIGH_ORDER, 01, 0, 0.1_pr, -0.1_pr, 10.0_pr, j_lev, j_lev, 1, .TRUE. )
    CALL elliptic_mesh_generator( u(:,1:dim), f(:,1:dim), nlocal, tol2, j_lev, MESH_SOLVER )


    first_call = .FALSE.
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

    !! No algebraic BCs; solved in nonlinear solver     

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    !! No algebraic BCs; solved in nonlinear solver     
 
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    !! No algebraic BCs; solved in nonlinear solver     

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u


  END SUBROUTINE user_project

  FUNCTION user_rhs (u_integrated,p)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    user_rhs(:) = 0.0_pr

  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

 
    user_Drhs(:) = 0.0_pr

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

    user_Drhs_diag(:) = 1.0_pr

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
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
  END SUBROUTINE user_stats


  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    IMPLICIT NONE

    CALL input_string('MESH_SOLVER',MESH_SOLVER,'stop','# MESH_SOLVER: Nonlinear solver to be used for the mesh generating equations ')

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
    INTEGER :: i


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
    use_default = .FALSE. 
    scl(1:ne_local) = 1.0_pr  ! Unit is natural scale for dimensionless length 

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
  
  !CALL get_all_local_h (h_arr)
  
!!$  DO i = 1, nwlt
!!$     cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i)
!!$     cfl_out = MAX (cfl_out, MAXVAL(cfl))
!!$  END DO

  cfl_out = 1.0_pr ! no CFL condition

END SUBROUTINE user_cal_cfl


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

    user_sound_speed(:) = 0.0_pr 
    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
     
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    
  END SUBROUTINE user_post_process

END MODULE user_case
