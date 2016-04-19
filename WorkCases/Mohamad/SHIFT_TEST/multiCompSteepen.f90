MODULE user_case
  !!$ --- 1-2-3D Case --- !!$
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
  USE parallel
  USE hyperbolic_solver

  IMPLICIT NONE

  !
  ! case specific variables if there is any
  !
  REAL (pr),PRIVATE :: Re  ! Reynolds number
  REAL (pr),PRIVATE :: Pra  ! Prandtle number
  REAL (pr),PRIVATE :: gamma ! Gamma number C_p / C_v
  REAl (pr),PRIVATE :: m_visc !! power law for viscosity
  REAL (pr),PRIVATE :: Sc !! Schmidt Number
  REAL (pr) :: delta, xL, xR, radius
  REAL (pr) :: pi_inf

  INTEGER :: n_var_eng,n_var_den,n_var_pressure,n_var_alpha1D1,n_var_temp,n_var_alpha1,n_var_kappa, n_var_p
  INTEGER, DIMENSION(:), ALLOCATABLE :: n_var_vel 
  REAL (pr), DIMENSION(:), ALLOCATABLE::    mask_local
  REAL (pr), DIMENSION(:), ALLOCATABLE::    delta2
INTEGER :: STEEPEN_flag=0
CONTAINS

  !
  ! Set up the variables
  !

SUBROUTINE user_setup_pde (VERB)
  IMPLICIT NONE
  LOGICAL, OPTIONAL :: VERB         ! print debug info
  INTEGER :: i,j

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,	'CASE:1-2-3D Euler Case'
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 2 + dim + 1    ! 2 for density&Energy + dim ( velocity) + 1 for one component alpha1
    
    n_var_additional = 1 + 1 + 1 + 1  ! pressure + temperture + alpha1 + curvature kappa

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0
    
    n_var_den = 1  ! density
    
    IF(.NOT.ALLOCATED(n_var_vel)) THEN
       ALLOCATE (n_var_vel(dim))
       DO i=1,dim
          n_var_vel(i) = i+1
       END DO
    END IF

    IF(hypermodel /= 0) THEN
       n_var_mom = n_var_vel;
    END IF

    !!$ Integrated variables
    n_var_eng      = 1 + dim    + 1     ! Energy term
    n_var_alpha1D1 = n_var_eng + 1      ! alpha1*Density

    ! For primitive variable vectors
    n_var_p = n_var_eng

    !!$ Additional variables
    n_var_pressure  = n_integrated + 1   ! Pressure
    n_var_temp      = n_integrated + 2   ! Temperature
    n_var_alpha1    = n_integrated + 3   ! alpha1
    n_var_kappa     = n_integrated + 4   ! curvature kappa


    !
    !--Allocate logical arrays
    !
    CALL alloc_variable_mappings 

    IF( dim == 3 ) THEN
       WRITE (u_variable_names(n_var_den     ), u_variable_names_fmt) 'Density  '
       WRITE (u_variable_names(n_var_vel(1)  ), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(n_var_vel(2)  ), u_variable_names_fmt) 'Y-Momentum  '
       WRITE (u_variable_names(n_var_vel(3)  ), u_variable_names_fmt) 'Z-Momentum  '
       WRITE (u_variable_names(n_var_eng     ), u_variable_names_fmt) 'Energy  '
       WRITE (u_variable_names(n_var_alpha1D1), u_variable_names_fmt) 'Alpha1D1'

    ELSE IF(dim == 2) THEN
       WRITE (u_variable_names(n_var_den     ), u_variable_names_fmt) 'Density  '
       WRITE (u_variable_names(n_var_vel(1)  ), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(n_var_vel(2)  ), u_variable_names_fmt) 'Y-Momentum  '
       WRITE (u_variable_names(n_var_eng     ), u_variable_names_fmt) 'Energy  '
       WRITE (u_variable_names(n_var_alpha1D1), u_variable_names_fmt) 'Alpha1D1'

    ELSE IF(dim == 1) THEN
       WRITE (u_variable_names(n_var_den     ), u_variable_names_fmt) 'Density  '
       WRITE (u_variable_names(n_var_vel(1)  ), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(n_var_eng     ), u_variable_names_fmt) 'Energy  '
       WRITE (u_variable_names(n_var_alpha1D1), u_variable_names_fmt) 'Alpha1D1  '

    END IF
    WRITE (u_variable_names(n_var_pressure),u_variable_names_fmt) 'Pressure'
    WRITE (u_variable_names(n_var_temp    ),u_variable_names_fmt) 'Temperature'
    WRITE (u_variable_names(n_var_alpha1    ),u_variable_names_fmt) 'Alpha1'
!!$    WRITE (u_variable_names(n_var_kappa    ),u_variable_names_fmt) 'Curvature'

    !
    !--Setup which components we will base grid adaptation on.
    !

    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapted variables at first time level
    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 

    !--integrated variables at first time level
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation

    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_integrated+n_var_additional,0) = .TRUE.  

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_integrated+n_var_additional,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !

    n_var_exact_soln = .FALSE. !intialize
    n_var_exact_soln(1,0:1) = .FALSE. !.TRUE.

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

    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    IF (VERB) THEN
       PRINT *, 'n_integrated = ',n_integrated 
       PRINT *, 'n_var = ',n_var 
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

  !
  ! Setting up the intial condition for the problem
  !
  
  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE PDE
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION(nwlt) :: r2 , theta
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i,j,k
    REAL (pr), DIMENSION(dim) :: lMAX !! size of the domain
    REAL (pr), DIMENSION (nlocal) :: p,rho, Uy,Ux,Ya, fun, dist

    REAL (pr), DIMENSION (dim,nlocal) :: h_arr
    REAL (pr), DIMENSION (dim) :: hh
    REAL (pr) :: epsH

    IF (.NOT. IC_restart) THEN
       
!!$ ----------- TEST 1D and 2D shock problem ------------- !!$
      IF (dim ==2) THEN
!!$         ! Weak Shock tube problem
!!$         fun = 0.0_pr
!!$         DO i=1,nlocal
!!$            IF ( SUM(x(i,1:dim)**2) .LT. xR**2 ) THEN
!!$               fun(i)=1.0_pr
!!$            END IF
!!$         END DO
!!$
!!$         rho = fun*(1.0_pr-0.125_pr)+0.125_pr
!!$         p = fun*0.9_pr+0.1_pr

         CALL get_all_local_h (h_arr)
         DO i=1,dim
            hh(i) = MINVAL(h_arr(i,:))
            CALL parallel_global_sum( REALMINVAL=hh(i) )
         END DO             
         epsH = minval(hh)


!!$         ! Advection problem
!!$         DIST = xR - sqrt( SUM(x(:,1:dim)**2,DIM=2) )
!!$         fun  = 1/(1+exp(-dist/epsH))

        ! Y-direction IC problem
         DIST = x(:,2) -epsH/2_pr 
         fun  = 1/(1+exp(dist/epsH*1000))

         rho = fun*(1.0_pr-0.125_pr)+0.125_pr
         p = 1.0_pr ! fun*0.9_pr+0.1_pr

         u(:,n_var_den) = rho
         u(:,n_var_alpha1D1) = rho * fun
         u(:,n_var_vel(1:dim)) = 0.0_pr
!         u(:,n_var_vel(1)) = rho * 1.0_pr !0.0_pr
         u(:,n_var_eng) = (p(:) + gamma*pi_inf)/(gamma-1.0_pr) + 0.5_pr*(SUM(u(:,n_var_vel(1:dim))**2,DIM=2))/rho
         
      ELSE IF (dim ==1) THEN
         CALL get_all_local_h (h_arr)
         DO i=1,dim
            hh(i) = MINVAL(h_arr(i,:))
            CALL parallel_global_sum( REALMINVAL=hh(i) )
         END DO             
         epsH = minval(hh)/2_pr


         ! Advection problem
         DIST = x(:,1) -epsH/4_pr 
         fun  = 1/(1+exp(dist/epsH))
!!$          fun = 0.5_pr*(1.0_pr-tanh((x(:,1)-xR)/delta)) - 0.5_pr*(1.0_pr-tanh((x(:,1)+xR)/delta))

!         fun = 0.5_pr*(1.0_pr-tanh((x(:,1))/delta))
!         rho = fun*(1.0_pr-0.125_pr)+0.125_pr
         rho = fun*(1.0_pr-0.2_pr)+0.2_pr ! Testing
         p = fun*0.9_pr+0.1_pr

         u(:,n_var_den) = rho
         u(:,n_var_alpha1D1) = rho * fun
         u(:,n_var_vel(1:dim)) = 0.0_pr
         u(:,n_var_eng) = (p(:)+gamma*pi_inf)/(gamma-1.0_pr) + 0.5_pr*u(:,n_var_vel(1))**2/rho         
       
!!$         IF (verb_level.GT.0) THEN
!!$            print*,'xmax ', maxval(x(:,1)), 'ymax ', maxval(x(:,2))
!!$
!!$            WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal
!!$         END IF
      END IF
   END IF
                      
!!$     print* ,'****---INITIAL CONDITION VARIABLES TEST ---****' 
!!$     print* ,'density  min: ' , minval(u(:,1))
!!$     print* ,'energy   min: ' , minval(u(:,4))
!!$     print* ,'velocity min: ' , minval(u(:,2))
!!$     print* ,'velocity min: ' , minval(u(:,3))
 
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

    INTEGER :: ie, i, ii, shift, denshift, eshift
    INTEGER, DIMENSION (dim) :: velshift
    REAL (pr), DIMENSION (ne_local,nlocal,dim+2) :: du, d2u !uncomment if Neuman BC are used
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !if Neuman BC are used, need to call 
    CALL c_diff_fast(u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    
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
		! ************* Xmin Face ****************!
                IF(face(1) == -1) THEN   ! Entire Xmin face
                   IF(ie == 1) THEN        				
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN                                
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN                                
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1) 
		   ELSE IF (ie == 4) THEN  			        
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   END IF
		! ************* Xmax Face ****************!
                ELSE IF(face(1) == 1) THEN   ! Entire Xmax face
                   IF(ie == 1) THEN        				
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN                               
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN                                
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1) 
		   ELSE IF (ie == 4) THEN  			        
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   END IF
                END IF
                IF(dim >=2) THEN
                   ! ************* Ymin Face ****************!
                   IF(face(2) == -1) THEN   ! Entire Ymin face
                      IF(ie == 1) THEN        				
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 2) THEN                               
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 3) THEN                                
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2) 
                      ELSE IF (ie == 4) THEN  			        
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 5) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      END IF
                   ! ************* Ymax Face ****************!
                   ELSE IF(face(2) == 1) THEN   ! Entire Ymax face
                      IF(ie == 1) THEN        				
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 2) THEN                               
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 3) THEN                                
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2) 
                      ELSE IF (ie == 4) THEN  			        
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 5) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      END IF
                   END IF
                END IF
                IF(dim ==3) THEN
                   ! ************* Zmin Face ****************!
                   IF(face(3) == -1) THEN   ! Entire Zmin face
                      IF(ie == 1) THEN        				
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 2) THEN                               
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 3) THEN                                
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3) 
                      ELSE IF (ie == 4) THEN  			        
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 5) THEN
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 6) THEN
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      END IF
                   ! ************* Zmax Face ****************!
                   ELSE IF(face(3) == 1) THEN   ! Entire Zmax face
                      IF(ie == 1) THEN        				
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 2) THEN                               
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 3) THEN                                
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3) 
                      ELSE IF (ie == 4) THEN  			        
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 5) THEN
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      ELSE IF (ie == 6) THEN
                         Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),3)
                      END IF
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

    INTEGER :: ie, i, ii, shift, denshift, eshift
    INTEGER, DIMENSION (dim) :: velshift

    REAL (pr), DIMENSION (nlocal,dim+2) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
        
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
		
		! ************* Xmin *********************** !
                IF( face(1) == -1 ) THEN   ! Entire Xmin face
                   IF(ie == 1) THEN                                                     
                     Lu_diag(shift+iloc(1:nloc))  = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN 
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN  
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 4) THEN                           
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   END IF
                   ! ************* Xmax *********************** !
                ELSE IF( face(1) == 1 ) THEN ! ENTIRE Xmax face
                   IF(ie == 1) THEN                                                     
                      Lu_diag(shift+iloc(1:nloc)) =  du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN 
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN  
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 4) THEN                           
                      Lu_diag(shift+iloc(1:nloc)) =  du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu_diag(shift+iloc(1:nloc)) =  du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   END IF
                END IF
                IF (dim >=2) THEN
                   ! ************* Ymin *********************** !
                   IF( face(2) == -1 ) THEN   ! Entire Ymin face
                      IF(ie == 1) THEN                                                     
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 2) THEN 
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 3) THEN  
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 4) THEN                           
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 5) THEN
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      END IF
                      ! ************* Ymax *********************** !
                   ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                      IF(ie == 1) THEN                                                     
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 2) THEN 
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 3) THEN  
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 4) THEN                           
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 5) THEN
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      END IF
                   END IF
                END IF
                IF (dim ==3) THEN
                   ! ************* Zmin *********************** !
                   IF( face(3) == -1 ) THEN   ! Entire Zmin face
                      IF(ie == 1) THEN                                                     
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 2) THEN 
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 3) THEN  
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 4) THEN                           
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 5) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      END IF
                      ! ************* Zmax *********************** !
                   ELSE IF( face(3) == 1  ) THEN ! ENTIRE Zmax face
                      IF(ie == 1) THEN                                                     
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 2) THEN 
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 3) THEN  
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 4) THEN                           
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 5) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),3)
                      END IF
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

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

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

		! ************* Xmin *********************** !
                IF( face(1) == -1 ) THEN   ! Entire Xmin face
                   IF(ie == 1) THEN           
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 2) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 3) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF (ie == 4) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  
                   ELSE IF (ie == 5) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 6) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
		! ************* Xmax *********************** !
                ELSE IF( face(1) == 1  ) THEN ! ENTIRE Xmax face
                   IF(ie == 1) THEN           
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 2) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 3) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF (ie == 4) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  
                   ELSE IF (ie == 5) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 6) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
                END IF
                IF (dim >=2) THEN
                   ! ************* Ymin *********************** !
                   IF( face(2) == -1 ) THEN   ! Entire Ymin face
                      IF(ie == 1) THEN           
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 2) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 3) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                      ELSE IF (ie == 4) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr  
                      ELSE IF (ie == 5) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 6) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      END IF
                      ! ************* Ymax *********************** !
                   ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                      IF(ie == 1) THEN           
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 2) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 3) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                      ELSE IF (ie == 4) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr  
                      ELSE IF (ie == 5) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 6) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      END IF
                   END IF
                END IF
                IF (dim ==3) THEN
                   ! ************* Zmin *********************** !
                   IF( face(3) == -1 ) THEN   ! Entire Zmin face
                      IF(ie == 1) THEN           
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 2) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 3) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                      ELSE IF (ie == 4) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr  
                      ELSE IF (ie == 5) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 6) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      END IF
                      ! ************* Zmax *********************** !
                   ELSE IF( face(3) == 1  ) THEN ! ENTIRE Zmax face
                      IF(ie == 1) THEN           
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 2) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 3) THEN 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                      ELSE IF (ie == 4) THEN              
                         rhs(shift+iloc(1:nloc)) = 1.0_pr  
                      ELSE IF (ie == 5) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      ELSE IF (ie == 6) THEN              
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      END IF
                   END IF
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

  !
  ! Setting up the RHS of the main equations
  !

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (dim+3,ng,dim) :: du, d2u

    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F  ! Flux terms
    REAL (pr), DIMENSION (ng,dim+2) :: v             ! velocity components + temp + alpha
    REAL (pr), DIMENSION (ng) :: p,pDum                   ! pressures

    REAL (pr), DIMENSION (ng,n_integrated) :: S
    REAL (pr), DIMENSION (ng) :: Fshift      ! Source terms
    REAL (pr), DIMENSION (ng) :: c                   ! User speed of sound
    
    ! Curvature calculation variables
    REAL (pr) :: alpha_w
    REAL (pr), DIMENSION (ng) :: psi, alpha, myNorm, kappa
    REAL (pr), DIMENSION (ng,dim) :: n
    INTEGER :: meth0, meth1

    ! Setting up pressure from the general EOS function
    CALL user_eos (u_integrated, u_integrated, ne, ng, p, pDum, c)

    ! Finding the velocities and Temperature
    DO i=1,dim 
       v(:,i) = u_integrated(:,n_var_vel(i))/u_integrated(:,n_var_den) ! u_i
    END DO

    v(:,dim+1) = p(:)/u_integrated(:,n_var_den)  ! Temperature

    alpha = u_integrated(:,n_var_alpha1D1)/u_integrated(:,n_var_den)  ! alpha1

     kappa = curvature()
     u(:,n_var_kappa) = kappa*alpha*(1.0_pr-alpha)
    !
    !--Form right hand side of Euler Equations(Eqs without trasnport terms)
    !
    
    DO j = 1,dim
       ! MASS CONSERVATION EQUATION:
       F(:,n_var_den  ,j) = u_integrated(:,j+1) ! Mass Cons. Eq. X,Y,Z
       ! MOM. CONSERVATION EQUATION:
       DO i = 1,dim
          F(:,i+1,j) = u_integrated(:,i+1)*u_integrated(:,j+1)/u_integrated(:,n_var_den)
       END DO
       F(:,j+1,j) = F(:,j+1,j) + p(:) !! add pressure term
       ! ENG. CONSERVATION EQUATION:
       F(:,n_var_eng,j) = ( u_integrated(:,n_var_eng) + p(:) )*u_integrated(:,j+1)/u_integrated(:,n_var_den)
       ! Conservative Level set advection equation
       F(:,n_var_alpha1D1,j) =  u_integrated(:,n_var_alpha1D1)*u_integrated(:,j+1)/u_integrated(:,1) ! alpha component convective term X,Y,Z u_integrated(:,j+1)! 0.0_pr 
    END DO

    ! Set the source terms equal to zero
    S(:,:) = 0.0_pr

    CALL shiftindices(u_integrated(:,n_var_alpha1D1), Fshift, j_lev, ng, 1)!!, f_index)
!!$SUBROUTINE shiftindices(uwlt, f, jlev, nlocal, ne_local)
!    DO i=1,nwlt 
!       PRINT*, Fshift(i)
!!       PRINT*,'not-shifted= ',u_integrated(i,n_var_alpha1D1)
!!$          PRINT*, 'difference',Fshift(i) - u_integrated(i,n_var_alpha1D1)
       !!PRINT*,u_integrated(i,n_var_alpha1D1)
!    END DO


    ! Create right hand side
    user_rhs = 0.0_pr
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+3,j), du(1:dim+3,:,:), d2u(1:dim+3,:,:), j_lev, ng, meth, 10, dim+3, 1, dim+3) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+3
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,:,j) + S(:,i)  ! - dF_ij/dx_j
       END DO
    END DO

    ! Create flux limiter/diffusion for current solution iteration
    IF (hypermodel /= 0) THEN
       c = user_sound_speed(u_integrated,n_integrated,ng)
       CALL hyper_pre_process (u_integrated,ng,n_integrated,c)
       CALL hyperbolic(u_integrated, ng, user_rhs)
    END IF

    user_rhs = 0.0_pr

  END FUNCTION user_rhs

 !
 ! find Jacobian of Right Hand Side of the problem
 !
 
  FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: i, j, ie, shift
    REAL (pr), DIMENSION (n_integrated,ng,dim+2) :: du, d2u, dup, d2up
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,dim+2) :: v, v_prev      ! velocity components + temperature + alpha component
    REAL (pr), DIMENSION (ng) :: p,  p_prev, muT, muT_prev 

    REAL (pr), DIMENSION (ng,n_integrated) :: S      ! Source terms



    user_Drhs = 0.0_pr    

  END FUNCTION user_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: i,j, ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag, du_diag_tmp
    REAL (pr), DIMENSION (n_integrated,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,n_integrated) :: S      ! Source terms

    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ng,dim+2) :: v_prev ! velocity components
    REAL (pr), DIMENSION (ng) :: p,muT, muT_prev 
    
    ! Create u_prev from u_prev_timestep
    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    !
    ! Calculate Diagonal derivative term
    !
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, 11)

    user_Drhs_diag = 0.0_pr
    
  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    !
    !  Create field object here, 1 inside and 0 outside
    !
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

    call input_real ('gamma',gamma,'stop',' gamma: Gamma = C_p / C_v')
    call input_real ('Re',Re,'stop',' Re: Reynolds number')
    call input_real ('Pra',Pra,'stop', ' Pra: Prandtle number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt number')
    call input_real ('m_visc',m_visc,'stop','power law for visc')
    call input_real ('xL',xL,'stop',' xL: left boundary for heat addition')
    call input_real ('xR',xR,'stop',' xR: right boundary for heat addition')
    call input_real ('delta',delta,'stop',' delta: width of initial shock')
    call input_real ('radius',radius,'stop',' radius: Where initial discontinuity lies')
    call input_real ('pi_inf',pi_inf,'stop',' pi_inf: for stiffend-gas eos')
  END SUBROUTINE user_read_input

  SUBROUTINE user_additional_vars( t_local, flag)
    IMPLICIT NONE
    REAL (pr), INTENT (IN) :: t_local
!!    INTEGER, INTENT (IN) :: jlev,nelocal
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    REAL (pr), DIMENSION (nwlt) :: p,pDum,c, alpha
    REAL (pr), DIMENSION (nwlt) :: f
    
    INTEGER, DIMENSION (nwlt,2) :: f_index
    
    REAL (pr), DIMENSION (nwlt,dim) :: du, d2u,duF,duB
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(dim,nwlt) :: h_arrF,h_arrB
    INTEGER :: i
    REAL (pr):: h_arr_TEST(2,nwlt)
    !!INTEGER, DIMENSION (nwlt) :: mask_local (nwlt)    
!!$    IF( ALLOCATED(mask_local)) DEALLOCATE(mask_local)
!!$    ALLOCATE(mask_local(1:nwlt))
!!$    
!!$    IF( ALLOCATED(delta2) )          DEALLOCATE( delta2 )
!!$    ALLOCATE(   delta2(1:nwlt) )
!!$
!!$    mask_local = 1.0_pr
!!$    CALL delta_from_mask(delta2,mask_local,nwlt)
!!$ 
!!$    
!!$    DO i=1,nwlt 
!!$       PRINT*,'i=',i ,'delta=',delta2(i)
!!$    END DO
!!$    !!CALL get_all_local_h_TEST (h_arr_TEST)
!!$    u(:,n_var_alpha1) = h_arr_TEST(2,:) !!f(:)
!!$    u(:,n_var_pressure)= h_arr_TEST(1,:) !! f(:,1) !!- alpha(:) !! #6   Energy




!!$    ! Curvature calculation variables
!!$    REAL (pr) :: alpha_w
!!$    REAL (pr), DIMENSION (nwlt) :: psi, alpha
!!$    INTEGER, PARAMETER :: meth=0
!!$    REAL (pr), DIMENSION (n_integrated,ng,dim) :: du, d2u
!!$    REAL (pr), DIMENSION (ng,n_integrated) :: F  ! Flux terms
!!$    REAL (pr), DIMENSION (2,nwlt,dim) :: var
!!$    REAL (pr), DIMENSION (nwlt,dim) :: normal

    !!CALL get_all_local_h (h_arr)
!!$    CALL user_eos(u,u,n_integrated,nwlt,p,pDum,c)
!!$    u(:,n_var_pressure) = p(:)
!!$
!!$    CALL get_all_local_h (h_arr)
!!$    u(:,n_var_pressure)     = h_arr(1,:)
!!$
!!$    CALL get_all_local_h_TEST(h_arrF)
!!$    u(:,n_var_temp) = h_arrF(1,:) 
!!$    u(:,n_var_alpha1)= h_arrF(2,:) 

!!$    CALL user_eos(u,u,n_integrated,nwlt,p,pDum,c)
!!$
!!$    u(:,n_var_pressure) = p(:)
!!$    u(:,n_var_alpha1)   = u(:,n_var_alpha1D1)/u(:,n_var_den)

!!$********** FIND H backward and forward values************** !!$
    alpha = u(:,n_var_alpha1D1)/u(:,n_var_den)!!SIN(PI*x(:,1))!!*COS(PI*x(2,:))
    CALL get_all_local_h (h_arr)

    CALL c_diff_fast(alpha, du(:,1),  d2u(:,1), j_lev, nwlt, 0, 10, 1, 1, 1) ! du_i/dx_j
    CALL c_diff_fast(alpha, duF(:,1), d2u(:,1), j_lev, nwlt, 4, 10, 1, 1, 1) ! du_i/dx_j
    CALL c_diff_fast(alpha, duB(:,1), d2u(:,1), j_lev, nwlt, 2, 10, 1, 1, 1) ! du_i/dx_j

    DO i=1,nwlt
!!$       print*, 'nwlt ', i, du(i,1)
!!$       print*, 'nwlt ', i, duF(i,1)
!!$       print*, 'nwlt ', i, duB(i,1)
       print*, 'nwlt ', i, duF(i,1)+ duB(i,1)-2.0_pr*du(i,1)
    END DO
!!$    h_arrF(1:dim,:) = h_arr(1:dim,:)
!!$    h_arrB(1:dim,:) = h_arr(1:dim,:)
!!$             
!!$    DO i=1,nwlt
!!$ 
!!$       IF (ABS (duF(i,1) + duB(i,1) - 2.0_pr*du(i,1)) .GE. 0.0000001 ) THEN 
!!$         
!!$          h_arrB(1,i) = 3.0_pr*h_arr(1,i)*du(i,1) - duF(i,1)*h_arr(1,i)
!!$          h_arrB(1,i) = h_arrB(1,i)/duB(i,1)
!!$          IF (ABS(h_arrB(1,i) - h_arr(1,i)) .GE. 0.001) THEN 
!!$             !!print*, 'nwlt ', i
!!$             h_arrB(1,i) = h_arr(1,i)*2.0_pr
!!$          ELSE
!!$             h_arrF(1,i) = h_arr(1,i)*2.0_pr
!!$          END IF
!!$       END IF
!!$    END DO
    
    u(:,n_var_alpha1)  = h_arrB(1,:) !! #8
    u(:,n_var_temp)    = h_arrF(1,:) !! #7
    u(:,n_var_pressure)= alpha!! h_arr(1,:)   !! #6


!!$CALL shiftindices(alpha, f, 3, nwlt, n_integrated)!!, f_index)
!!$SUBROUTINE shiftindices(uwlt, f, jlev, nlocal, ne_local)
!!$    DO i=1,nwlt 
!!$       PRINT*, f(i,1)
!!$    END DO
!!$ CALL shiftindices(alpha, f, 3, nwlt, n_integrated)





  END SUBROUTINE user_additional_vars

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
    REAL (pr)                  :: cflx,cfly,cSum
    REAL (pr), DIMENSION(nwlt) :: c
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION (nwlt) :: p,pDum

    use_default = .FALSE.

    floor = 1e-12_pr
    cfl_out = floor

    CALL user_eos (u, u, n_integrated, nwlt, p, pDum, c)
    
    CALL get_all_local_h (h_arr)

    cSum = 0.0_pr
    DO i=1,dim
       cSum = cSum + MAXVAL( (ABS(u(:,n_var_vel(i))/u(:,n_var_den)) + c) *dt/h_arr(i,:) )
    END DO
    cfl_out = MAX (cfl_out, cSum)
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
    REAL (pr), DIMENSION (nwlt) :: p, pDum

    CALL user_eos (u, u, neq, nwlt, p, pDum, user_sound_speed)

  END FUNCTION user_sound_speed

SUBROUTINE user_eos (u_prev, u, neq, nwlt, p_prev, p, c_sound)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u_prev, u
    REAL (pr), DIMENSION (nwlt), INTENT(OUT) :: p_prev, p, c_sound

    ! Pressure for Stiffened gas
    p_prev(:) = (gamma-1.0_pr)*( u_prev(:,n_var_eng)-0.5_pr*SUM(u_prev(:,n_var_vel(1:dim))**2,DIM=2)/u_prev(:,1) ) - gamma*pi_inf 

    ! Pressure prime term for stiffened gas should be same because gamma and pi_inf are constants for single phase
    p(:) = (gamma-1.0_pr)*( u(:,n_var_eng) - SUM(u_prev(:,n_var_vel(1:dim))*u(:,n_var_vel(1:dim)),DIM=2)/u_prev(:,1) &
                                + 0.5_pr*SUM(u_prev(:,n_var_vel(1:dim))**2,DIM=2)/u_prev(:,1)**2*u(:,1) ) ! pressure prime

    ! Calculate sound speed for ideal gas
    c_sound = SQRT( gamma * (p_prev+pi_inf)/u_prev(:,1) )





    
  END SUBROUTINE user_eos

  FUNCTION test(u)
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT(IN) :: u 
    REAL (pr), DIMENSION (nwlt) :: test
    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (nwlt,dim) :: du, d2u,duF,duB
!    REAL (pr), DIMENSION (nwlt,1) :: duT, d2uT
    REAL (pr), DIMENSION (nwlt) :: phi
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr,h_arrF,h_arrB
    

    CALL get_all_local_h (h_arr)

    phi = u(:,n_var_alpha1D1)/u(:,n_var_den)
!    CALL c_diff_fast(phi, duT(:,1), d2uT(:,1), j_lev, nwlt, meth, 10, 1, 1, 1) ! du_i/dx_j
    CALL c_diff_fast(u(:,n_var_den), du(:,1:dim), d2u(:,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1) ! du_i/dx_j
    
    test = u(:,n_var_den) + h_arr(1,:)*du(:,1)

!!$    phi = u(:,n_var_alpha1D1)/u(:,n_var_den)
!!$    CALL c_diff_fast(phi, du(:,1),  d2u(:,1), j_lev, nwlt, 0, 10, 1, 1, 1) ! du_i/dx_j
!!$    CALL c_diff_fast(phi, duF(:,1), d2u(:,1), j_lev, nwlt, 4, 10, 1, 1, 1) ! du_i/dx_j
!!$    CALL c_diff_fast(phi, duB(:,1), d2u(:,1), j_lev, nwlt, 2, 10, 1, 1, 1) ! du_i/dx_j
!!$
!!$    h_arrF(1,:) = h_arr(1,:)
!!$    h_arrB(1,:) = h_arr(1,:)
!!$             
!!$    DO i=1:nwlt
!!$       IF (ABS (duF(i,1) + duB(i,1) - du(i,1)) .GE. 0.001_pr ) THEN 
!!$          h_arrB(1,i) = 3.0_pr*h_arr(1,i)*du(i,1) - duF(i,1)*h_arr(1,i)
!!$          h_arrB(1,i) = h_arrB(1,i)/duB(i,1)
!!$          IF (ABS(h_arrB(1,i) - h_arr(1,i)) .LE. 0.001) THEN 
!!$             h_arrF(1,i) = h_arr(1,i)*2.0_pr
!!$          ELSE
!!$             h_arrB(1,i) = h_arr(1,i)*2.0_pr
!!$          END IF
!!$       END IF
!!$    END DO
 
    


  END FUNCTION test

  FUNCTION curvature ()
    IMPLICIT NONE
!    REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (nwlt) :: curvature
    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (dim,nwlt,dim) :: du, d2u

    ! Curvature calculation variables
    REAL (pr) :: alpha_w
    REAL (pr), DIMENSION (nwlt) :: psi, alpha, myNorm, kappa
    REAL (pr), DIMENSION (nwlt,dim) :: n
    INTEGER :: meth0, meth1

    alpha = u(:,n_var_alpha1D1)/u(:,n_var_den)  ! alpha1

    ! Calculate psi
    alpha_w = 0.1_pr
    alpha = max(alpha,1.0E-6_pr)-1.0E-6
    psi = alpha**alpha_w/(alpha**alpha_w + (1-alpha)**alpha_w)
!!$    psi = alpha ! psi function isn't working properly, use alpha for now 

    ! Filter noise with low pass filter
    DO j=1,1!2
       CALL local_lowpass_filt (psi(1:nwlt), j_lev, nwlt, 1, 1, 1, 1, 1, .FALSE. )
    END DO

    !! find the derivatives of velocities and temperature and alpha
    meth0=0
    meth1=1
    ! Use higher order derivative
     CALL c_diff_fast(psi, du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth1, 10, 1, 1, 1) ! du_i/dx_j

    ! Calculate normal vector 
    myNorm(1:nwlt) = sqrt( SUM( du(1,1:nwlt,1:dim)**2,DIM=2) )
    
    DO j=1,dim
       n(1:nwlt,j) = du(1,1:nwlt,j)/(myNorm+1E-10_pr)
    END DO

    ! Filter noise with low pass filter
    DO j=1,1!2
       CALL local_lowpass_filt (n(1:nwlt,1:dim), j_lev, nwlt, dim, 1, dim, 1, 1, .FALSE. )
    END DO

    ! Calculate curvature
    ! Use 2nd order central difference derivative
     CALL c_diff_fast(n(1:nwlt,1:dim), du(1:dim,1:nwlt,1:dim), d2u(1:dim,1:nwlt,1:dim), j_lev, nwlt, meth1, 10, dim, 1, 1) ! du_i/dx_j
     kappa = 0.0_pr
     DO j=1,dim
        kappa = kappa - du(j,1:nwlt,j)
     END DO

     curvature = kappa !n(:,2) !du(1,1:nwlt,1) ! n(:,1)*alpha*(1.0_pr-alpha) ! kappa

  END FUNCTION curvature

  SUBROUTINE  user_pre_process
    IMPLICIT NONE

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE

    ! Steepen density and alpha
!    call steepen

  END SUBROUTINE user_post_process

  SUBROUTINE steepen 
    IMPLICIT NONE
    ! Primitive variables
    REAL (pr), DIMENSION (nwlt) :: rho, alpha, p, H
    REAL (pr), DIMENSION (nwlt,dim) :: vel
    REAL (pr), DIMENSION (nwlt) :: psi, myNorm, kappa, pDum, c
    REAL (pr), DIMENSION (nwlt,dim) :: normal
    REAL (pr), DIMENSION (2,nwlt,dim) :: F ! flux vector
    REAL (pr), DIMENSION (nwlt,n_integrated) :: u_prim
    REAL (pr), DIMENSION (nwlt,2) :: rhs
    INTEGER :: i,j, nIter
    REAL (pr) :: cfl

    ! Obtain primitive variables
!!$    rho = u(:,n_var_den)
!!$    alpha = u(:,n_var_alpha1D1)/rho 
!!$    DO i=1,dim
!!$       vel(1:nwlt,i) = u(:,n_var_mom(i))/rho
!!$    END DO
!!$    CALL user_eos (u, u, n_integrated, nwlt, p, pDum, c)

    CALL conservative_to_primitive (u, u_prim)
    rho = u_prim(:,n_var_den)
    vel(:,1:dim) = u_prim(:,n_var_vel(1:dim))
    p = u_prim(:,n_var_p)
    alpha = u_prim(:,n_var_alpha1D1)

    ! Steepen rho and alpha
    nIter = 5
    DO i=1,nIter
       ! Calculate the normal vector
       normal = normal_vector(alpha)
       
       ! Calculate the flux for rho and alpha
       F = steepen_flux(alpha,rho)
       
       ! Calculate H
       H = tanh((alpha*(1-alpha)/1E-4)**2);

       ! Calculate dt
       cfl = 1.0_pr
       dt = steepen_dt(cfl)
       
       ! Evaluate right hand side
       rhs = 0.0_pr
       DO j=1,dim
          rhs(:,1) = rhs(:,1) + normal(:,j)*F(1,:,j)
          rhs(:,2) = rhs(:,2) + normal(:,j)*F(2,:,j)
       END DO

       ! Evaluate new alpha and rho
       alpha = alpha - dt*rhs(:,1)
       rho = rho + dt*H*rhs(:,2)


!!$       alpha = alpha - dt*normal(:,1)*F(1,:,1) - dt*normal(:,2)*F(1,:,2)
!!$       rho = rho + dt*H*normal(:,1)*F(2,:,1) + dt*H*normal(:,2)*F(2,:,2)

    END DO

    ! Condition alpha so that 0 <= alpha <= 1
    alpha = min(alpha,1.0_pr)
    alpha = max(alpha,0.0_pr)

    ! Convert primitive variables back to conservative
    u(:,n_var_den) = rho
    DO i=1,dim
       u(:,n_var_vel(i)) = rho*vel(:,i)
    END DO
    u(:,n_var_eng) = (p + gamma*pi_inf)/(gamma-1.0_pr) + 0.5_pr*(SUM(u(:,n_var_vel(1:dim))**2,DIM=2))/rho
    u(:,n_var_alpha1D1) = alpha*rho

  END SUBROUTINE steepen

  FUNCTION steepen_flux(alpha,rho)
    IMPLICIT NONE
    REAL (pr), DIMENSION (2,nwlt,dim) :: steepen_flux
!    REAL (pr), DIMENSION (nwlt,2) :: u_vec
    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (2,nwlt,dim) :: du, d2u, du_for, du_back
    REAL (pr), DIMENSION (nwlt,2) :: F  ! Flux terms
    REAL (pr), DIMENSION (nwlt) :: c                   ! User speed of sound
    REAL (pr), DIMENSION (nwlt) :: alpha, rho
    REAL (pr), DIMENSION (nwlt,dim) :: normal

    ! Calculate second order central flux
    F(:,1) = alpha*(1-alpha)
    F(:,2) = rho
    CALL c_diff_fast(F, du(:,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, meth, 10, 2, 1, 2) ! du_i/dx_j

    ! Calculate forward and backward fluxes for diffusion terms
    F(:,1) = alpha
    F(:,2) = rho
    CALL c_diff_fast(F, du_back(:,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, 2, 10, 2, 1, 2) 
    CALL c_diff_fast(F,du_for(:,1:nwlt,1:dim),d2u(:,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 2, 1, 2) 

    ! alpha flux 
    steepen_flux(1,1:nwlt,:) = -du(1,1:nwlt,:) + 0.5_pr*abs(du_for(1,1:nwlt,:)) - 0.5_pr*abs(du_back(1,1:nwlt,:)) 

    ! rho flux
    normal = normal_vector(alpha)
    DO i=1,dim
       steepen_flux(2,1:nwlt,i) = (1-2*alpha)*du(2,1:nwlt,i) + 0.5_pr*normal(1:nwlt,i)*du_for(2,1:nwlt,i) &
            - 0.5_pr*normal(1:nwlt,i)*du_back(2,1:nwlt,i) 
    END DO


  END FUNCTION steepen_flux

  FUNCTION normal_vector(alpha)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,dim) :: normal_vector
    REAL (pr), DIMENSION (nwlt) :: alpha

    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (dim,nwlt,dim) :: du, d2u
    REAL (pr) :: alpha_w
    REAL (pr), DIMENSION (nwlt) :: psi, myNorm, kappa
    REAL (pr), DIMENSION (nwlt,dim) :: normal

    ! Calculate psi
    alpha_w = 0.1_pr
!!$    alpha = min(alpha,1-1E-10_pr)
!!$    alpha = max(alpha,1E-10_pr)
    alpha = min(alpha,1.0_pr)
    alpha = max(alpha,0.0_pr)
    psi = alpha**alpha_w/(alpha**alpha_w + (1.0_pr-alpha)**alpha_w)

    ! Debugging 
    DO i=1,nwlt
       IF (ISNAN(psi(i))) print*, 'nan psi: alpha = ', alpha(i)
    END DO

    !! find the derivatives of velocities and temperature and alpha
    ! Use higher order derivative
     CALL c_diff_fast(psi, du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1) ! du_i/dx_j

    ! Calculate normal vector 
    myNorm(1:nwlt) = sqrt( SUM( du(1,1:nwlt,1:dim)**2,DIM=2) )
    
    DO j=1,dim
       normal_vector(1:nwlt,j) = -du(1,1:nwlt,j)/(myNorm+1E-10_pr)
    END DO


  END FUNCTION normal_vector

  FUNCTION steepen_dt(cfl)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    REAL (pr) :: steepen_dt
    REAL (pr) :: cfl
    INTEGER                    :: i
    REAL (pr)                  :: cSum, ddx
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

!!$    ddx = 0.0_pr
!!$    cSum = 0.0_pr
!!$    DO i=1,dim
!!$       cSum = cSum + MAXVAL( 1/h_arr(i,:) )
!!$    END DO
!!$    ddx = MAX (ddx, cSum)
!!$    CALL parallel_global_sum( REALMAXVAL=ddx )

    ! 1-D only
    ddx = MINVAL(h_arr(1,:))
    steepen_dt = cfl*ddx

  END FUNCTION steepen_dt

  SUBROUTINE conservative_to_primitive (u_cons, u_prim)
    IMPLICIT NONE
    INTEGER :: i
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_cons
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(OUT) :: u_prim
    REAL (pr), DIMENSION (nwlt) :: rho, alpha, p, pDum, c
    REAL (pr), DIMENSION (nwlt,dim) :: vel

    ! Calculate primitive variables
    rho = u_cons(:,n_var_den)
    DO i=1,dim
       vel(:,i) = u(:,n_var_vel(i))/rho
    END DO
    CALL user_eos (u_cons, u_cons, n_integrated, nwlt, p, pDum, c)
    alpha = u(:,n_var_alpha1D1)/rho

    ! Export primitive variables
    u_prim(:,1) = rho
    u_prim(:,n_var_vel(1:dim)) = vel(:,1:dim)
    u_prim(:,n_var_p) = p
    u_prim(:,n_var_alpha1D1) = alpha

    
    


  END SUBROUTINE conservative_to_primitive


  SUBROUTINE shiftindices(uwlt, f, jlev, nlocal, ne_local)
    USE precision
    USE sizes
    USE wlt_vars
    USE wlt_trns_vars
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local
    REAL (pr), DIMENSION (nwlt), INTENT (IN)    :: uwlt
    REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: f 
!!$
!!$    INTEGER :: nloc, ixyz, ixyz_jlev, i
!!$    INTEGER :: j, j_df, face_type, wlt_type, shift
!!$    INTEGER :: mysum
!!$
!!$    DO j = 1, jlev
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO face_type = 0, 3**dim - 1
!!$             DO j_df = j, j_lev
!!$                nloc = indx_DB(j_df,wlt_type,face_type,j)%length
!!$                IF(nloc > 0) THEN
!!$                   PRINT*, indx_DB(jlev,wlt_type,face_type,j)%shift
!!$                   shift = indx_DB(jlev,wlt_type,face_type,j)%shift
!!$                   DO i =1, nloc
!!$                      ixyz = indx_DB(j_df,wlt_type,face_type,j)%p(i)%i 
!!$                      ixyz_jlev = ixyz+shift
!!$                      f(ixyz_jlev) = uwlt(ixyz)
!!$                   END DO
!!$                END IF
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
       
       
!!$    USE wlt_trns_vars      ! indx_DB 
!!$    USE wlt_trns_mod
!!$    USE precision
!!$    USE sizes
!!$
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local
!!$    REAL (pr), DIMENSION (nwlt), INTENT (IN)    :: uwlt
!!$    REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: f 
!!$
!!$
!!$    INTEGER*8 :: ii, i_p(0:dim), i_pm(0:dim)   
!!$    INTEGER :: nloc, ixyz, ixyz_jlev, i
!!$    INTEGER :: j, j_df, face_type, wlt_type, shift
!!$    INTEGER :: mysum
!!$    INTEGER, DIMENSION(nwlt) :: iloc
!!    REAL (pr), DIMENSION(nlocal), INTENT(OUT):: iloc

!!$    mysum = 0
!!$    
!!$    i_p(0) = 1
!!$    DO i=1,dim
!!$       i_p(i) = i_p(i-1)*(1+nwlt)                     ! <--> j_lev
!!$       i_pm(i) = i_pm(i-1)*(1+mxyz(i)*2**(db_j_max-1))   ! <--> db_j_max
!!$       i_pm(i) = i_pm(i-1)*(1+mxyz(i)*2**(j_mx-1))       ! <--> j_max
!!$    END DO
!!$    
!!$
!!$    DO j = 1, jlev
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO face_type = 0, 3**dim - 1
!!$             DO j_df = j, j_lev
!!$                DO nloc = 1, indx_DB(j_df,wlt_type,face_type,j)%length !! length in the that wlt and face and jlev
!!$
!!$                   PRINT*, 'wlt_type =  ', wlt_type
!!$                   PRINT*, 'face_type = ', face_type
!!$                   PRINT*, 'nloc=       ', nloc
!!$                   
!!$                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(nloc)%ixyz           ! 1D coordinate
!!$                   ixyz_jlev = INT(MOD(ii-1,i_p(1))/i_p(0))
!!$                   !!shift = INT(MOD(ii-1,i_p(1))/i_p(0))          ! 3D coordinate \in [0..N-1] at j_lev
!!$                   i = indx_DB(j_df,wlt_type,face_type,j)%p(nloc)%i !! wlt number
!!$                   
!!$                   ixyz_jlev = MIN(ixyz_jlev,nwlt)
!!$                   ixyz_jlev = MAX(ixyz_jlev,1)
!!$
!!$                   PRINT*, 'shift=      ', shift
!!$                   
!!$                   f(ixyz_jlev) = uwlt(i) !! shift the indices and values
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
    



!!$    IMPLICIT NONE
!!$
!!$    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local
!!$    REAL (pr), DIMENSION (nwlt), INTENT (IN)    :: uwlt
!!$    REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: f 
!!$
!!$    INTEGER, DIMENSION (dim)   :: ixyz
!!$    INTEGER   :: i, k,     j, j_df, wlt_type, face_type, idim              
!!$    INTEGER*8 :: ii                                                        
!!$    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
!!$
!!$    i_p(0) = 1
!!$    DO i=1,dim
!!$       i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$       !!PRINT*, i_p(i)
!!$    END DO
!!$    
!!$    DO j = 1, j_lev !!$ i <= jlev
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO face_type = 0, 3**dim - 1
!!$             DO j_df = j, j_lev
!!$                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  !!$ find length of array in that j level
!!$                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz !!$ ixyz
!!$                   PRINT*, 'ii = ', ii
!!$                   ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) !!$ find local non adaptive location
!!$
!!$                   PRINT*, 'ixyz(1)=', ixyz(dim)
!!$                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i !! find the wlt index
!!$                   DO idim = 1, dim
!!$                      ixyz(idim) = MAX(ixyz(idim),1)    !!MAX CAP the ixyz
!!$                      ixyz(idim) = MIN(ixyz(idim),nwlt) !!MIN CAP the ixyz
!!$
!!$                      f(ixyz(idim)) = uwlt(i) !! Equate them 
!!$                   END DO
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO


!!$    REAL (pr), DIMENSION (1:nlocal) :: u_tmp
!!$    INTEGER :: i,ii,j,k
!!$    
!!$    INTEGER, DIMENSION (0:dim) :: i_p, i_p_nxyz
!!$    INTEGER, DIMENSION (1:dim) :: ixyz,lxyz, ixyz_l, ixyz_h
!!$    INTEGER :: j_df, wlt_type, face_type, step, jj,j_in
!!$    
!!$    INTEGER, DIMENSION(1:3**dim) :: i_nbhd
!!$    INTEGER, DIMENSION(1:dim,1:3**dim) :: ixyz_nbhd
!!$    REAL(pr), DIMENSION(1:3**dim) :: v_tmp
!!$    REAL (pr):: h_arr_TEST(2,nwlt)
!!$    REAL (pr):: h_arr_temp(2,nwlt)
!!$
!!$
!!$    i_p(0) = 1
!!$    i_p_nxyz(0) = 1
!!$
!!$    DO i=1,dim
!!$       i_p_nxyz(i) = i_p_nxyz(i-1)*(1+nxyz(i))
!!$    END DO
!!$    
!!$    j_in = j_lev
!!$
!!$    DO jj= j_in,j_in-1,-1
!!$       step = 2**(j_in-jj)
!!$       DO j = jj, 1, -1
!!$          DO wlt_type = MIN(j-1,1),2**dim-1
!!$             DO face_type = 0, 3**dim - 1
!!$                DO j_df = j, j_in
!!$                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!!$                      ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$                      ixyz(1:dim) = INT(MOD(ii-1,i_p_nxyz(1:dim))/i_p_nxyz(0:dim-1))
!!$                      ! check if point on the boundary
!!$                      ixyz_l=0; ixyz_h=0
!!$                      ixyz_l(1:dim) = MAX(0,ixyz(1:dim)-step)
!!$                      ixyz_h(1:dim) = MIN(ixyz(1:dim)+step, nxyz(1:dim))
!!$                      ixyz_l(1:dim) = (1-prd(1:dim))*ixyz_l(1:dim) + prd(1:dim)*(ixyz(1:dim)-step)
!!$                      ixyz_h(1:dim) = (1-prd(1:dim))*ixyz_h(1:dim) + prd(1:dim)*(ixyz(1:dim)+step)
!!$                      
!!$                      i_p(1:dim) = ( ixyz_h(1:dim) - ixyz_l(1:dim) )/step + 1
!!$                      DO ii=1,dim
!!$                         i_p(ii) = i_p(ii-1)*i_p(ii)
!!$                      END DO
!!$                      
!!$                      DO ii=1,i_p(dim)
!!$                         lxyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))*step+ixyz_l(1:dim)                 
!!$                         ixyz_nbhd(1:dim,ii)=(1-prd(1:dim))*lxyz(1:dim) &
!!$                              + prd(1:dim)*MOD(lxyz(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
!!$                      END DO
!!$                      PRINT*, ixyz_nbhd(dim,:)
!!$                      CALL get_indices_by_coordinate(i_p(dim),ixyz_nbhd,j_lev,i_nbhd,0)
!!$                      PRINT*, i_nbhd(1:3**dim)
!!$                      IF (i_nbhd(1)/=0) PRINT*, x(i_nbhd(1),1),uwlt(i_nbhd(1))
!!$                      IF (i_nbhd(2)/=0) PRINT*, x(i_nbhd(2),1),uwlt(i_nbhd(2))
!!$                      IF (i_nbhd(3)/=0) PRINT*, x(i_nbhd(3),1), uwlt(i_nbhd(3))
!!$
!!$                     IF (i_nbhd(1)/=0 .AND.i_nbhd(2)/=0 .AND. i_nbhd(3)/=0  ) THEN
!!$                        h_arr_temp(1,i) = ABS(x(i_nbhd(2),1)-x(i_nbhd(1),1)) !! left
!!$                        h_arr_temp(2,i) = ABS(x(i_nbhd(3),1)-x(i_nbhd(2),1)) !! right
!!$                        h_arr_TEST(1,i) =    h_arr_temp(1,i) !!$ left dx
!!$                        h_arr_TEST(2,i) =    h_arr_temp(2,i)!! x(i_nbhd(1),1) !!$ right dx
!!$                     END IF
!!$                   !!FORALL(ii = 1:i_p(dim), i_nbhd(ii)/=0) v_tmp(ii) = u_tmp(i_nbhd(ii))
!!$                      !!u(i) = MAXVAL(v_tmp(1:i_p(dim)),1,i_nbhd(1:i_p(dim))/=0)
!!$                   END DO
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
!!$
!!$    PRINT*, 'left= ',h_arr_TEST(1,:)
!!$    PRINT*, 'right=',h_arr_TEST(2,:)
!!$    PRINT*, 'diff=',h_arr_TEST(2,:)-h_arr_TEST(1,:)
!!$    DO i=1,nwlt
!!$       !!PRINT*,'uwlt=', uwlt(i)
!!$       PRINT*, inbhd
!!$    END DO

!!$ ALLOCATE (mask_local(nwlt))
!!$
!!$    !!iloc (:) = 1.0_pr
!!$    mask_local (:) = 1.0_pr
!!$    CALL delta_from_mask(f,mask_local,nlocal)
!!$
!!$    DEALLOCATE(mask_local)

  END SUBROUTINE shiftindices
  
END MODULE user_case
