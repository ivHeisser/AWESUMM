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
  USE input_file_reader
  USE debug_vars
  USE parallel 
  USE curvilinear
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array

  INTEGER :: nfield
  INTEGER, ALLOCATABLE, DIMENSION(:)       :: nmap   ! indices for curvilinear mapping

  LOGICAL :: doassym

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
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Elliptic mesh generator - Domain Fitted O Mesh ' 
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 1 ! dummy var 

    n_var_additional = 0 
    IF( ANY(transform_dir(1:dim)>0) ) THEN
      n_var_additional = n_var_additional + dim
    END IF

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0 

    n_var_pressure  = n_integrated   ! Dummy variable

    nfield = 1
    IF( ANY(transform_dir(1:dim)>0) ) THEN
      IF ( ALLOCATED( nmap ) ) DEALLOCATE(nmap); ALLOCATE(nmap(dim))
      DO i = 1,dim
        nmap(i) = n_var - dim + i
      END DO
    END IF  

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
    IF( dim <= 3 ) THEN
      WRITE (u_variable_names(nfield), u_variable_names_fmt) 'Field  '

      IF( ANY(transform_dir(1:dim)>0) ) THEN
        IF( dim >= 1 ) WRITE (u_variable_names(nmap(1)), u_variable_names_fmt) 'Xcoord  '
        IF( dim >= 2 ) WRITE (u_variable_names(nmap(2)), u_variable_names_fmt) 'Ycoord  '
        IF( dim >= 3 ) WRITE (u_variable_names(nmap(3)), u_variable_names_fmt) 'Zcoord  '
      END IF
    END IF

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt = .FALSE. !intialize
    !n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapt on integrated variables at first time level

    !n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 

    IF( ANY(transform_dir(1:dim)>0) ) THEN
       DO i = 1,dim
          !IF( prd(i) .EQ. 0 ) n_var_adapt(nmap(1:dim),0:1)     = .TRUE. !--Only adapt on non-periodic coordinates
          n_var_adapt(nmap(1:dim),0:1)     = .TRUE. !-- coordinates are continuous across periodic boundary
       END DO
    END IF

    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_integrated,0) = .TRUE.  
    
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_integrated,1) = .TRUE. 

    IF( ANY(transform_dir(1:dim)>0) ) THEN
       n_var_interpolate(nmap(1:dim),0:1) = .TRUE.  
    END IF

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

   ! Set stencils asymmetry for stability on curvilinear meshes
   IF ( ANY( transform_dir(:) .EQ. 1 ) ) THEN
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
    ELSE IF (doassym) THEN
       !**************** Predefine maximum assymetry allowed ***********************************
       !CALL set_max_assymetry   ! from wlt_vars module
    
       nd_assym_high        = 2 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high                                     %
       nd_assym_bnd_high    = 3 !n_diff+1 !MAX(1,n_diff)!1 !1 !  Nd_assym_bnd_high                                 %
       nd2_assym_high       = 2 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high                                    %
       nd2_assym_bnd_high   = 4 !n_diff+2 !MAX(2,n_diff)   !1 !  Nd2_assym_bnd_high                                %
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
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local

    REAL (pr), DIMENSION(1:nlocal,1:dim) :: x_phys

    x_phys = user_mapping( nlocal,t_local, SOLVE_FLAG=.TRUE. )
    x_phys = user_mapping( nlocal,t_local, SOLVE_FLAG=.TRUE. )
    CALL check_coordinates(nlocal)


    u(:,nfield) = SIN( x_phys(:,1) + x_phys(:,2) )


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

  FUNCTION user_mapping(nlocal, t_local, SOLVE_FLAG )
    USE curvilinear_mesher
    USE field, ONLY: u
    IMPLICIT NONE
    INTEGER,   INTENT(IN)           :: nlocal
    REAL (pr), INTENT(IN)           :: t_local
    LOGICAL,   INTENT(IN), OPTIONAL :: SOLVE_FLAG
    REAL (pr), DIMENSION(nlocal,dim) :: user_mapping

    LOGICAL, SAVE :: first_call = .TRUE., elliptic_active=.FALSE. 
    LOGICAL :: solve_loc

    INTEGER :: i,ii,idim

    REAL (pr), DIMENSION(1:nlocal,1:dim) :: rhs 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

    ! o-mesh
    REAL (pr) :: radius, outer_radius
    REAL (pr), DIMENSION(nlocal) :: theta 
    REAL (pr), PARAMETER :: PI = 3.14159265358979323846_pr

    !TODO: make dimensionality robust - will need to pipe it all the way through the mesher
    !TODO: accesses the stored field; will this ever be called in wavelet space? 
    !TODO: sort for restart 

    solve_loc = .FALSE.
    IF ( PRESENT(SOLVE_FLAG) ) THEN
      solve_loc = SOLVE_FLAG 
      elliptic_active = .TRUE.  
    END IF

    ! Set up omesh parameters
    radius = 0.5_pr
    theta(:) = 2.0_pr * PI * ( x(:,1) - xyzlimits(1,1) ) / ( xyzlimits(2,1) - xyzlimits(1,1) ) + 0.25_pr * PI
    outer_radius = SUM( ABS( xyzlimits(1:2,1:dim) ) )/(2*dim)

    IF( .NOT. ANY(transform_dir(1:dim)>0) ) THEN !.OR. .NOT. elliptic_active ) THEN 

      user_mapping(:,1:dim) = x(:,1:dim)

    ELSE

      IF( .NOT. elliptic_active ) THEN ! Default analytical mesh - required for startup ! TODO: what to do in restart? 
  
        ! Use cylindrical coordinates as the default, to not mess up the periodic direction
        user_mapping( 1:nlocal, 1 ) = ( ( x(:,2) - xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) * ( outer_radius - radius ) + radius ) * COS(theta(:))
        user_mapping( 1:nlocal, 2 ) = ( ( x(:,2) - xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) * ( outer_radius - radius ) + radius) * SIN(theta(:))
        IF ( dim .EQ. 3 ) user_mapping( 1:nlocal, 3 ) = x(:,3)
        print *, 'INITIALIZE MAPPING FROM X'
      ELSE  ! Can use custom elliptic mesh 
        IF ( solve_loc ) THEN ! run the solver 
          IF ( dim .LT. 2 ) THEN
            IF (par_rank .EQ. 0) PRINT *, 'user mapping only set up for 2 or 3D'
            call parallel_finalize
            STOP
          END IF
  
  
          ! solve directly in user_mapping array !TODO : check if there's anything dangerous about this approach
          IF( first_call ) THEN  ! Initialize with cylindrical coordinates for o-mesh
            user_mapping( 1:nlocal, 1 ) = ( ( x(:,2) - xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) * ( outer_radius - radius ) + radius ) * COS(theta(:))
            user_mapping( 1:nlocal, 2 ) = ( ( x(:,2) - xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) * ( outer_radius - radius ) + radius) * SIN(theta(:))
            IF ( dim .EQ. 3 ) user_mapping( 1:nlocal, 3 ) = x(:,3)
        print *, '2 INITIALIZE MAPPING FROM X'
          ELSE  ! load solution from the field 
            DO idim = 1,dim
              user_mapping( 1:nlocal, idim ) = u( 1:nlocal, nmap(idim) ) 
            END DO
        print *, 'LOAD MAPPING FROM U'
          END IF
  
          rhs(:,:) = 0.0_pr
  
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
                IF( face(2) .EQ. -1 ) THEN           ! Ymin face, entire face
                  rhs(iloc(1:nloc),1) = radius * COS(theta(iloc(1:nloc))) 
                  rhs(iloc(1:nloc),2) = radius * SIN(theta(iloc(1:nloc))) 
                  user_mapping(iloc(1:nloc),1) =  rhs( iloc(1:nloc), 1 )               
                  user_mapping(iloc(1:nloc),2) =  rhs( iloc(1:nloc), 2 )     
                END IF
              END IF
            END IF
          END DO
      
  
          ! Generate the outer boundary condition for a domain fitted (outer rectangle) o-mesh
          CALL domain_fitted_omesh( rhs(:,1:dim), nlocal )!, ROUNDING_FACTOR=0.05_pr )
          DO idim = 1,dim  ! match solution to boundary conditions NOTE: not the most robust approach
            WHERE( ABS(rhs(:,idim)) > 1.0e-12_pr )
              !user_mapping(:,idim) = rhs(:,idim) 
            END WHERE
          END DO
        print *, 'OMESH BCS'
    
          IF(first_call) THEN
            CALL diffsmooth ( user_mapping(:,1:dim ), nlocal, dim, HIGH_ORDER, 01, 0, 0.1_pr, -0.1_pr, 10.0_pr, j_lev, j_lev, 1, .TRUE., FORCE_RECTILINEAR=.TRUE. )
        print *, 'DIFFSMOOTH ICS'
          END IF
          CALL elliptic_mesh_generator( user_mapping(:,1:dim), rhs(:,1:dim), nlocal, tol2, j_lev )
        print *, 'SOLVE DONE'
  
          DO idim = 1,dim  ! update the stored variable
            u(:,nmap(idim)) = user_mapping(:,idim)
          END DO
  
          first_call = .FALSE.
        ELSE ! solver_loc
          DO idim = 1,dim
            user_mapping(:,idim) = u(:,nmap(idim))
          END DO
        print *, 'LOAD MAPPING FROM U'
        END IF

      END IF ! elliptic active

    END IF ! transform_dir
  
  END FUNCTION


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
    USE curvilinear_mesher
    IMPLICIT NONE

    doassym = .FALSE.
    call input_logical ('doassym',doassym,'default', 'doassym: T to modify assym parameters in user_code')

    ! Read input file and configure the AWESUMM native mesher
    CALL elliptic_mesh_input()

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

    IF( ANY(transform_dir(1:dim)>0) ) THEN 
      scl(nmap(1:dim)) = 1.0_pr  
    END IF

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

  SUBROUTINE check_coordinates( nlocal )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal) :: jac_local
    INTEGER :: positive, negative
    ! Test
    jac_local(:) = calc_jacobian_determinant( curvilinear_jacobian(1:dim,1:dim,1:nlocal), dim, nlocal ) 
    positive = COUNT( jac_local .GT. 0.0_pr )
    negative = COUNT( jac_local .LT. 0.0_pr )
    CALL parallel_global_sum( INTEGER=positive )
    CALL parallel_global_sum( INTEGER=negative )
    IF ( positive .NE. 0 .AND. negative .NE. 0 ) THEN
      IF ( par_rank .EQ. 0 ) THEN
        PRINT *, "WARNING: coordinate system is non-monotonic"
      END IF
    END IF

  END SUBROUTINE check_coordinates





END MODULE user_case
