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
  REAL (pr),PRIVATE :: gamma1,gamma2 ! Gamma number C_p / C_v
  REAL (pr),PRIVATE :: pi_inf1,pi_inf2 ! Gamma number C_p / C_v
  REAl (pr),PRIVATE :: m_visc !! power law for viscosity
  REAL (pr),PRIVATE :: We !! Weber number Number
  REAL (pr) :: delta, xL, xR, radius
  REAL (pr) :: steepen_iter, steepen_CFL
  REAL (pr),PRIVATE :: mu21 ! physical viscosity
!!  REAL (pr) :: pi_inf

  INTEGER :: n_var_den,n_var_eng,n_var_den1,n_var_den2,n_var_pressure,n_var_alpha,n_var_temp,n_var_dentot,n_var_p
  INTEGER, DIMENSION(:), ALLOCATABLE :: n_var_vel 
  INTEGER :: problem_ID, STEEPEN_flag=0,ST_calc=0,NS=0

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

    n_integrated = 3 + 1 + dim + 1   ! 2 for density, 1Energy + dim (velocity) + 1 for one component alpha1 
    
    n_var_additional = 1 + 1 + 1   ! pressure + temperture + Density + ...

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0

    n_var_den =  1
    n_var_den1 = 2  ! density1
    n_var_den2 = 2 + 1  ! density2
    
    IF(.NOT.ALLOCATED(n_var_vel)) THEN
       ALLOCATE (n_var_vel(dim))
       DO i=1,dim
          n_var_vel(i) = i+3
       END DO
    END IF

    IF(hypermodel /= 0) THEN
       n_var_mom = n_var_vel;
    END IF

    !!$ Integrated variables
    n_var_eng = 3 + dim + 1     ! Energy term
    n_var_p = n_var_eng !! for primitive variables
    n_var_alpha = n_var_eng + 1      ! alpha1*Density

    !!$ Additional variables
    n_var_pressure  = n_integrated + 1   ! Pressure
    n_var_temp      = n_integrated + 2   ! Temperature
    n_var_dentot    = n_integrated + 3   ! Total Density

    !
    !--Allocate logical arrays
    !
    CALL alloc_variable_mappings 

    IF( dim == 3 ) THEN
!!$       WRITE (u_variable_names(n_var_den     ), u_variable_names_fmt) 'Density  '
!!$       WRITE (u_variable_names(n_var_vel(1)  ), u_variable_names_fmt) 'X-Momentum  '
!!$       WRITE (u_variable_names(n_var_vel(2)  ), u_variable_names_fmt) 'Y-Momentum  '
!!$       WRITE (u_variable_names(n_var_vel(3)  ), u_variable_names_fmt) 'Z-Momentum  '
!!$       WRITE (u_variable_names(n_var_eng     ), u_variable_names_fmt) 'Energy  '
!!$       WRITE (u_variable_names(n_var_alpha1D), u_variable_names_fmt) 'Alpha1D'

    ELSE IF(dim == 2) THEN
       WRITE (u_variable_names(n_var_den     ), u_variable_names_fmt) 'Density  '
       WRITE (u_variable_names(n_var_den1    ), u_variable_names_fmt) 'Density1  '
       WRITE (u_variable_names(n_var_den2    ), u_variable_names_fmt) 'Density2  '
       WRITE (u_variable_names(n_var_vel(1)  ), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(n_var_vel(2)  ), u_variable_names_fmt) 'Y-Momentum  '
       WRITE (u_variable_names(n_var_eng     ), u_variable_names_fmt) 'Energy  '
       WRITE (u_variable_names(n_var_alpha), u_variable_names_fmt)    'Alpha1'

    ELSE IF(dim == 1) THEN
       WRITE (u_variable_names(n_var_den   ), u_variable_names_fmt) 'Total Density  '
       WRITE (u_variable_names(n_var_den1  ), u_variable_names_fmt) 'Density1  '
       WRITE (u_variable_names(n_var_den2  ), u_variable_names_fmt) 'Density2  '
       WRITE (u_variable_names(n_var_vel(1)), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(n_var_eng   ), u_variable_names_fmt) 'Energy  '
       WRITE (u_variable_names(n_var_alpha ), u_variable_names_fmt) 'Alpha1'

    END IF
    WRITE (u_variable_names(n_var_pressure  ),u_variable_names_fmt) 'Pressure'
    WRITE (u_variable_names(n_var_temp      ),u_variable_names_fmt) 'Temperature'
    WRITE (u_variable_names(n_var_dentot    ),u_variable_names_fmt) 'AuX1'

    !
    !--Setup which components we will base grid adaptation on.
    !

    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapted variables at first time level
!!$    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 
    n_var_adapt(1:3,1)     = .TRUE. !--After first time step adapt on 

!!$    n_var_adapt(2:3,0)     = .FALSE. !--Initially adapted variables at first time level
!!$    n_var_adapt(2:3,1)     = .FALSE. !--After first time step adapt on 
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
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION(nwlt) :: r2 , theta
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i,j,k
    REAL (pr), DIMENSION(dim) :: lMAX !! size of the domain
    REAL (pr), DIMENSION (nwlt) :: rC,p,rho1,rho2,v,alpha,gamma,g_pi_inf,fun1,fun2,fun3,fun4,fun5,fun6
   
    REAL (pr), DIMENSION (dim,nlocal) :: h_arr
    REAL (pr), DIMENSION (dim) :: hh
    REAL (pr) :: epsH,h

    IF (.NOT. IC_restart) THEN
       IF (dim ==2) THEN 
          IF (problem_ID == 1) THEN    ! breakup of Water column
          
             CALL get_all_local_h (h_arr) 
             h=MINVAL(h_arr(:,:))
             CALL parallel_global_sum( REALMINVAL=h )
             print*, 'h',h
             delta=4.0_pr 
             radius= 0.5_pr
             fun1(:) = radius - sqrt( x(:,1) **2 + x(:,2)**2  ) !! Dist function
             ! alpha(:) = 1.0_pr - 0.5_pr*( 1.0_pr + tanh( -fun1(:)/ ( sqrt(2.0_pr)/8.0_pr)) ) 
             alpha(:) = 1.0_pr - 0.5_pr*( 1.0_pr + tanh( -fun1(:)/ ( sqrt(2.0_pr)/2.0_pr*h*delta)) ) 
             !dp= 1.0_pr/(radius*We)

             rho1 = alpha*10!828.9_pr
             rho2 = (1.0_pr-alpha)
             p(:) = (1.000_pr+1.0_pr/(radius*We)*alpha(:))!/gamma2
             v(:)= 0.0_pr
      
             DO i=1,nwlt
                IF (x(i,1) <= -1.0) THEN !! post shock condition:
                   
                   rho1(i) = 0.0_pr
                   rho2(i) = 1.672_pr!2.5439_pr
                   v(i) =0.661_pr
                   p(i) = 2.087_pr!/gamma2
                   alpha(i) = 0.0_pr
                   
                END IF
             END DO
             !               
             gamma = alpha/(gamma1 - 1.0_pr) + (1.0_pr - alpha)/(gamma2 - 1.0_pr) !! actually :: 1/(gamma-1)
             g_pi_inf = alpha*gamma1*pi_inf1/(gamma1 - 1.0_pr) + (1.0_pr - alpha)*gamma2*pi_inf2/(gamma2 - 1.0_pr)         
             
             
             u(:,n_var_den1) = rho1
             u(:,n_var_den2) = rho2
             u(:,n_var_den ) = rho1 + rho2
             
             u(:,n_var_alpha)= alpha
             u(:,n_var_vel(1)) =(rho1+rho2)*v
             u(:,n_var_vel(2)) = 0.0_pr
             u(:,n_var_eng)    =  p*gamma + g_pi_inf + 0.5_pr*(u(:,n_var_vel(2))**2+u(:,n_var_vel(1))**2)/(rho1+rho2)
             !         
          END IF

          IF (problem_ID == 2) THEN    ! Check steepening with v=0
             CALL get_all_local_h (h_arr) 
             h=MINVAL(h_arr(:,:))
             CALL parallel_global_sum( REALMINVAL=h )
             print*, 'h',h
             
             delta=2.0_pr 
             radius= 1.0_pr
             fun1(:) = radius - sqrt( x(:,1) **2 + x(:,2)**2  ) !! Dist function
             ! alpha(:) = 1.0_pr - 0.5_pr*( 1.0_pr + tanh( -fun1(:)/ ( sqrt(2.0_pr)/8.0_pr)) ) 
             
             alpha(:) = 1.0_pr - 0.5_pr*( 1.0_pr + tanh( -fun1(:)/ ( sqrt(2.0_pr)/2.0_pr*h*delta)) ) 
             rho1 = alpha*10.0!828.9_pr
             rho2 = (1.0_pr-alpha)

             IF (St_calc .EQ. 0) THEN
                p(:) = 1.0_pr
             ELSE
                p(:) = 1.0_pr + alpha(:)/We
             END IF

             v(:)= 0.0_pr!!0.5_pr!!1.0_pr!!0.661_pr
             
             gamma = alpha/(gamma1 - 1.0_pr) + (1.0_pr - alpha)/(gamma2 - 1.0_pr) !! actually :: 1/(gamma-1)
             g_pi_inf = alpha*gamma1*pi_inf1/(gamma1 - 1.0_pr) + (1.0_pr - alpha)*gamma2*pi_inf2/(gamma2 - 1.0_pr)         
             
             
             u(:,n_var_den1) = rho1
             u(:,n_var_den2) = rho2
             u(:,n_var_den ) = rho1 + rho2
             
             u(:,n_var_alpha)= alpha
             u(:,n_var_vel(1)) =(rho1+rho2)*v
             u(:,n_var_vel(2)) = 0.0_pr
             
             print*, u(30,n_var_vel(1)),u(30,n_var_vel(2))
             u(:,n_var_eng)    =  p*gamma + g_pi_inf + 0.5_pr*(u(:,n_var_vel(2))**2+u(:,n_var_vel(1))**2)/(rho1+rho2)
             
          END IF
       END IF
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
                   ELSE IF (ie == 7) THEN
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
                   ELSE IF (ie == 7) THEN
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
                         Lu(shift+iloc(1:nloc)) =u(shift+iloc(1:nloc))!!du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 7) THEN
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
                         Lu(shift+iloc(1:nloc)) =u(shift+iloc(1:nloc))!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
                      ELSE IF (ie == 7) THEN
                         Lu(shift+iloc(1:nloc)) =du(ie,iloc(1:nloc),2) !! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),2)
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
                   ELSE IF (ie == 7) THEN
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
                   ELSE IF (ie == 7) THEN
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
                         Lu_diag(shift+iloc(1:nloc)) =1.0_pr!!du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                       ELSE IF (ie == 7) THEN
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
                         Lu_diag(shift+iloc(1:nloc)) =1.0_pr!!du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),2) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),2)
                      ELSE IF (ie == 7) THEN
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
                   ELSE IF (ie == 7) THEN              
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
                   ELSE IF (ie == 7) THEN              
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
                      ELSE IF (ie == 7) THEN              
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
                      ELSE IF (ie == 7) THEN              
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
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (dim+1,nwlt,dim) :: duF, duB,d2uFX,d2uFY
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F  ! Flux terms
    REAL (pr), DIMENSION (ng,dim+2) :: v             ! velocity components + temp + alpha
    REAL (pr), DIMENSION (ng) :: p,pDum,muT              ! pressures
    REAL (pr), DIMENSION (ng,n_integrated) :: S      ! Source terms
    REAL (pr), DIMENSION (ng) :: c                   ! User speed of sound
    REAL (pr), DIMENSION(nwlt,dim+1) :: Fd

!!$    REAL (pr), DIMENSION (dim*dim,nwlt,dim) :: duF, duB,d2uFX,d2uFY
!!$    REAL (pr), DIMENSION(nwlt,dim*dim) :: tau

    REAL (pr), DIMENSION (ng) :: muT_FavX,muT_FavY,muT_BavX,muT_BavY   !! Forwarded values
    REAL (pr), DIMENSION(nwlt,dim) :: du_FXshifted_Cdiff, du_FYshifted_Cdiff, du_BXshifted_Cdiff, du_BYshifted_Cdiff

    REAL (pr), DIMENSION (ng) :: muT_Xshifted,muT_Yshifted   !! Forwarded values
    REAL (pr), DIMENSION(nwlt,dim) :: du_Xshifted_Bdiff, du_Yshifted_Bdiff,u_FXshifted,u_FYshifted,u_BXshifted,u_BYshifted


    REAL (pr), DIMENSION(nwlt,dim+1) :: SRC_ST
    REAL (pr), DIMENSION(nwlt) :: fkappa
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    ! Setting up pressure from the general EOS function
    CALL user_eos (u_integrated, u_integrated, ne, ng, p, pDum, c)
    CALL get_all_local_h (h_arr)
    ! Finding the velocities and total density
    v(:,1) = u_integrated(:,n_var_den1) + u_integrated(:,n_var_den2) !! Total density
    
    ! Finding the velocities and Temperature
    DO i=1,dim 
       v(:,i+1) = u_integrated(:,n_var_vel(i))/v(:,1) ! u_i
    END DO

    v(:,1) = u_integrated(:,n_var_alpha) !! alpha needed for ST function

    CALL c_diff_fast(v(:,1:dim+1), du(1:dim+1,:,1:dim), d2u, j_lev, ng, meth, 10, dim+1, 1, dim+1)

    !! CALCULATE the fluxed and source terms for surface tension
    SRC_ST(:,:) = 0.0_pr
    fkappa = 0.0_pr
    IF (ST_calc .EQ. 1) CALL Surface_Tension(v,SRC_ST,fkappa)

    
    v(:,1) = u_integrated(:,n_var_den1) + u_integrated(:,n_var_den2) !! FIX later it was causing problem for ST function

    !
    !--Form right hand side of Euler Equations(Eqs without trasnport terms)
    !
    DO j=1,dim
       !!$ MASS CONS. EQ
       F(:,n_var_den,j)  = u_integrated(:,n_var_vel(j))  !!$ Dummy density equation:
       F(:,n_var_den1,j) = u_integrated(:,n_var_den1)*v(:,j+1) ! Mass Cons. Eq. X,Y for alpha1
       F(:,n_var_den2,j) = u_integrated(:,n_var_den2)*v(:,j+1) ! Mass Cons. Eq. X,Y for alpha2
       ! MOM. CONSERVATION EQUATION:
       DO i=1,dim
          F(:,n_var_vel(i),j) = u_integrated(:,n_var_vel(i))*u_integrated(:,n_var_vel(j))/v(:,1)
       END DO
       F(:,n_var_vel(j),j) = F(:,n_var_vel(j),j) + p(:) !! add pressure term
       ! ENG. CONSERVATION EQUATION:
       F(:,n_var_eng,j) = (u_integrated(:,n_var_eng) + p(:) )*v(:,j+1)
       ! Quasi Conservative Level set advection equation
       F(:,n_var_alpha,j) = u_integrated(:,n_var_alpha)*v(:,j+1)
    END DO

    !
    !--Form right hand side of NS equations
    !

    Fd(:,:) = 0.0_pr
    muT(:) = u_integrated(:,n_var_alpha) + (1.0_pr - u(:,n_var_alpha))*mu21

    IF (NS .EQ. 10 .AND. dim .EQ. 2) THEN
       
       !! Central flux based Transport terms (Finite volume like)
       CALL c_diff_fast(v(:,1:dim+1), duF(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 4, 10, dim+1, 1, dim+1)
       CALL c_diff_fast(v(:,1:dim+1), duB(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 2, 10, dim+1, 1, dim+1)
       
       !! intermediate variables "pay attention how you pass the variables to c_diff_fast"
       
       !!$ Backward-Forward Y-direction shifting and averaging
       Fd(:,1) = du(2,:,1)
       Fd(:,2) = du(3,:,1)
       !! FORWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
       du_FYshifted_Cdiff(:,1) = du(2,:,1) + d2uFX(1,:,2)*h_arr(2,:)/2.0_pr
       du_FYshifted_Cdiff(:,2) = du(3,:,1) + d2uFX(2,:,2)*h_arr(2,:)/2.0_pr
       !! BACKWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 2, 10, dim, 1, dim)
       du_BYshifted_Cdiff(:,1) = du(2,:,1) - d2uFX(1,:,2)*h_arr(2,:)/2.0_pr
       du_BYshifted_Cdiff(:,2) = du(3,:,1) - d2uFX(2,:,2)*h_arr(2,:)/2.0_pr
       
       !!$ Backward-Forward X-direction shifting and averaging
       Fd(:,1) = du(2,:,2)
       Fd(:,2) = du(3,:,2)
       !! FORWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
       du_FXshifted_Cdiff(:,1) = du(2,:,2) + d2uFX(1,:,1)*h_arr(1,:)/2.0_pr
       du_FXshifted_Cdiff(:,2) = du(3,:,2) + d2uFX(2,:,1)*h_arr(1,:)/2.0_pr
       !! BACKWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 2, 10, dim, 1, dim)
       du_BXshifted_Cdiff(:,1) = du(2,:,2) - d2uFX(1,:,1)*h_arr(1,:)/2.0_pr
       du_BXshifted_Cdiff(:,2) = du(3,:,2) - d2uFX(2,:,1)*h_arr(1,:)/2.0_pr

       !!$ Shift velocities for energy terms
       u_FXshifted(:,1) = v(:,2) + duF(2,:,1)*h_arr(1,:)/2.0_pr
       u_FXshifted(:,2) = v(:,3) + duF(3,:,1)*h_arr(1,:)/2.0_pr
       u_FYshifted(:,1) = v(:,2) + duF(2,:,2)*h_arr(2,:)/2.0_pr
       u_FYshifted(:,2) = v(:,3) + duF(3,:,2)*h_arr(2,:)/2.0_pr

       u_BXshifted(:,1) = v(:,2) - duB(2,:,1)*h_arr(1,:)/2.0_pr
       u_BXshifted(:,2) = v(:,3) - duB(3,:,1)*h_arr(1,:)/2.0_pr
       u_BYshifted(:,1) = v(:,2) - duB(2,:,2)*h_arr(2,:)/2.0_pr
       u_BYshifted(:,2) = v(:,3) - duB(3,:,2)*h_arr(2,:)/2.0_pr

       !! Shift and average alpha for transport terms ( physical viscosity)
       muT_FavX(:) = muT(:) + h_arr(1,:)*duF(1,:,1)/2.0_pr*(1.0_pr - mu21)
       muT_FavY(:) = muT(:) + h_arr(2,:)*duF(1,:,2)/2.0_pr*(1.0_pr - mu21)

       muT_BavX(:) = muT(:) - h_arr(1,:)*duB(1,:,1)/2.0_pr*(1.0_pr - mu21)
       muT_BavY(:) = muT(:) - h_arr(2,:)*duB(1,:,2)/2.0_pr*(1.0_pr - mu21)

       !! X-momentum Diagonal terms
       Fd(:,1) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(2,:,1)*muT_FavX(:) - duB(2,:,1)*muT_BavX(:))  - &
                                   2.0_pr*(du_FXshifted_Cdiff(:,2)*muT_FavX(:) - du_BXshifted_Cdiff(:,2)*muT_BavX(:)))/h_arr(1,:)

       Fd(:,3) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(2,:,1)*muT_FavX(:)*u_FXshifted(:,1)  - duB(2,:,1)*muT_BavX(:)*u_BXshifted(:,1))  - &
                                   2.0_pr*(du_FXshifted_Cdiff(:,2)*muT_FavX(:)*u_FXshifted(:,1) - du_BXshifted_Cdiff(:,2)*muT_BavX(:)*u_BXshifted(:,1)))/h_arr(1,:)

       !! Y-momentum Diagonal terms
       Fd(:,2) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(3,:,2)*muT_FavY(:) - duB(3,:,2)*muT_BavY(:))  - &
                                   2.0_pr*(du_FYshifted_Cdiff(:,1)*muT_FavY(:) - du_BYshifted_Cdiff(:,1)*muT_BavY(:)))/h_arr(2,:)
       
       Fd(:,3) = Fd(:,3) + 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(3,:,2)*muT_FavY(:)*u_FXshifted(:,2) - duB(3,:,2)*muT_BavY(:)*u_BXshifted(:,2))  - &
                                   2.0_pr*(du_FYshifted_Cdiff(:,1)*muT_FavY(:)*u_FXshifted(:,2) - du_BYshifted_Cdiff(:,1)*muT_BavY(:)*u_BXshifted(:,2)))/h_arr(2,:)

       !! Off-diagonal terms X-momentum terms
       Fd(:,1) =  Fd(:,1) + 1.0_pr/Re*(muT_FavY(:)*du_FYshifted_Cdiff(:,2) - muT_BavY(:)*du_BYshifted_Cdiff(:,2) + & 
                                       muT_FavY(:)*duF(2,:,2) - muT_BavY(:)*duB(2,:,2))/h_arr(2,:)
       
       Fd(:,3) = Fd(:,3) + 1.0_pr/Re*(muT_FavY(:)*du_FYshifted_Cdiff(:,2)*u_FYshifted(:,1) - muT_BavY(:)*du_BYshifted_Cdiff(:,2)*u_BYshifted(:,1) + & 
                                      muT_FavY(:)*duF(2,:,2)*u_FYshifted(:,1) - muT_BavY(:)*duB(2,:,2)*u_BYshifted(:,1))/h_arr(2,:)
       !! Off-diagonal terms Y-momentum terms
       Fd(:,2) = Fd(:,2) + 1.0_pr/Re*(muT_FavX(:)*du_FXshifted_Cdiff(:,1) - muT_BavX(:)*du_BXshifted_Cdiff(:,1) + & 
                                      muT_FavX(:)*duF(3,:,1) - muT_BavX(:)*duB(3,:,1))/h_arr(1,:)

       Fd(:,3) = Fd(:,3) + 1.0_pr/Re*(muT_FavX(:)*du_FXshifted_Cdiff(:,1)*u_FXshifted(:,2) - muT_BavX(:)*du_BXshifted_Cdiff(:,1)*u_BXshifted(:,2) + & 
                                      muT_FavX(:)*duF(3,:,1)*u_FXshifted(:,2) - muT_BavX(:)*duB(3,:,1)*u_BXshifted(:,2))/h_arr(1,:) 
       
    END IF

    ! Set the source terms equal to zero
    S(:,:) = 0.0_pr

    S(:,n_var_vel(1:dim)) = Fd(:,1:dim)/Re + SRC_ST(:,1:2)
    S(:,n_var_eng) = Fd(:,dim+1)/Re + SRC_ST(:,3)
    
    DO j=1,dim
       S(:,n_var_alpha) = S(:,n_var_alpha) + u_integrated(:,n_var_alpha)*du(j+1,:,j)
    END DO

! Create right hand side
    user_rhs = 0.0_pr

    DO j = 1, dim
       CALL c_diff_fast(F(:,1:n_integrated,j), du(1:n_integrated,:,:), d2u, j_lev, ng, meth, 10,n_integrated , 1, n_integrated) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, n_integrated
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,:,j)  ! - dF_ij/dx_j
       END DO
    END DO

 ! Add source terms
    DO i = 1, n_integrated
       shift=(i-1)*ng
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + S(:,i)  ! - dF_ij/dx_j
    END DO
    
    ! Create flux limiter/diffusion for current solution iteration
    IF (hypermodel /= 0) THEN
       c = user_sound_speed(u_integrated,n_integrated,ng)
       !!CALL hyper_pre_process (u_integrated,ng,n_integrated,c)
       CALL hyper_pre_process_new(u_integrated,ng,n_integrated,c,fkappa)
       CALL hyperbolic(u_integrated, ng, user_rhs)
    END IF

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

    call input_real ('gamma1',gamma1,'stop',' gamma1: Gamma1 = C_p / C_v')
    call input_real ('gamma2',gamma2,'stop',' gamma1: Gamma1 = C_p / C_v')
    call input_real ('pi_inf1',pi_inf1,'stop',' pi_inf1: for stiffend-gas eos')
    call input_real ('pi_inf2',pi_inf2,'stop',' pi_inf2: for stiffend-gas eos')
    call input_integer ('problem_ID',problem_ID,'stop','Problem ID number')
    call input_integer ('STEEPEN_flag',STEEPEN_flag,'stop','flag for steepening')
    call input_integer ('ST_calc',ST_calc,'stop','flag for steepening')
    call input_integer ('NS',NS,'stop','flag for navier stokes')
    call input_real ('mu21',mu21,'stop','mu21: mu2/mu1')
    call input_real('steepen_iter',steepen_iter,'stop','Steepening Iteration')
    call input_real('steepen_CFL',steepen_CFL,'stop','Steepening CFL')
    call input_real ('Re',Re,'stop',' Re: Reynolds number')
    call input_real ('Pra',Pra,'stop', ' Pra: Prandtle number')
    call input_real ('We',We,'stop',' We: Weber Number')
    call input_real ('m_visc',m_visc,'stop','power law for visc')
    call input_real ('xL',xL,'stop',' xL: left boundary for heat addition')
    call input_real ('xR',xR,'stop',' xR: right boundary for heat addition')
    call input_real ('delta',delta,'stop',' delta: width of initial shock')
    call input_real ('radius',radius,'stop',' radius: Where initial discontinuity lies')
!!$    call input_real ('pi_inf',pi_inf,'stop',' pi_inf: for stiffend-gas eos')
  END SUBROUTINE user_read_input

  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    REAL (pr), DIMENSION (nwlt) :: p,pDum,c

    CALL user_eos(u,u,n_integrated,nwlt,p,pDum,c)

    u(:,n_var_pressure) = p(:)
    !u(:,n_var_temp)     =  pDum(:) !!$p(:)/(u(:,n_var_den1)+u(:,n_var_den2)*(2.0_pr - 1.0_pr-1.0_pr*u(:,n_var_alpha)))
    u(:,n_var_dentot)   = u(:,n_var_den1) + u(:,n_var_den2)
   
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
       cSum = cSum + MAXVAL( (ABS(u(:,n_var_vel(i))/(u(:,n_var_den1)+u(:,n_var_den2))) + c) *dt/h_arr(i,:) )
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
    REAL (pr), DIMENSION (nwlt) :: alpha, gamma, g_pi_inf,rho
    REAL (pr), DIMENSION (nwlt), INTENT(OUT) :: p_prev, p, c_sound
     
    !! find the alpha
    alpha = u_prev(:,n_var_alpha)
    rho = u_prev(:,n_var_den1) + u_prev(:,n_var_den2)

    !! find the gamma and gamma*pi_inf
    gamma = alpha/(gamma1 - 1.0_pr) + (1.0_pr - alpha)/(gamma2 - 1.0_pr) !! actually :: 1/(gamma-1)
    g_pi_inf = alpha*gamma1*pi_inf1/(gamma1 - 1.0_pr) 
    g_pi_inf = g_pi_inf + (1.0_pr - alpha)*gamma2*pi_inf2/(gamma2 - 1.0_pr)
    g_pi_inf = g_pi_inf/gamma
    
    p_prev(:) = (u_prev(:,n_var_eng)-0.5_pr*SUM(u_prev(:,n_var_vel(1:dim))*u_prev(:,n_var_vel(1:dim)),DIM=2)/rho)/gamma
    p_prev = p_prev - g_pi_inf  

!!$    ! Pressure prime term for stiffened gas should be same because gamma and pi_inf are constants for single phase
!!$    p(:) = (gamma-1.0_pr)*( u(:,n_var_eng) - SUM(u_prev(:,n_var_vel(1:dim))*u(:,n_var_vel(1:dim)),DIM=2)/u_prev(:,1) &
!!$                                + 0.5_pr*SUM(u_prev(:,n_var_vel(1:dim))**2,DIM=2)/u_prev(:,1)**2*u(:,1) ) ! pressure prime
    p = g_pi_inf !!gamma
    ! Calculate sound speed for ideal gas
    c_sound = SQRT( (p_prev*(1.0_pr/gamma+1.0_pr)+g_pi_inf)/rho)
    
  END SUBROUTINE user_eos

  SUBROUTINE  user_pre_process
    IMPLICIT NONE

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    
    
!!$    u(:,n_var_den1) = MAX(0.0_pr,u(:,n_var_den1))
!!$    u(:,n_var_den2) = MAX(0.0_pr,u(:,n_var_den2))
!!$
!!$    u(:,n_var_den) = u(:,n_var_den1) + u(:,n_var_den2)
    
  END SUBROUTINE user_post_process







!! *** SURFACE TENSION *** !!
  SUBROUTINE Surface_Tension(u_ST,SRC,fkappa) 
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    
    REAL (pr), DIMENSION(nwlt,dim+1), INTENT(OUT) :: SRC !! source terms for x-y momentum and energy
    REAL (pr), DIMENSION(nwlt), INTENT(OUT):: fkappa !! filtered curvature output
    REAL (pr), DIMENSION(nwlt,dim+1), INTENT(IN) :: u_ST
    
    REAL (pr), DIMENSION (nwlt) :: kappa,kappaU,kappaV,Filt_kappa,Filt_kappa_nom
    REAL (pr), DIMENSION (nwlt) :: kappaFx,kappaBx,kappaBy,kappaFy,kappaFxFy,kappaFxBy,kappaBxFy,kappaBxBy
    REAL (pr), DIMENSION (nwlt,dim) :: dkappaF,dkappaB
    
    REAL (pr), DIMENSION (nwlt) :: alphaFx,alphaFy,alphaBx,alphaBy,alphaFxFy,alphaFxBy,alphaBxBy,alphaBxFy
    REAL (pr), DIMENSION (nwlt,dim) :: dalphac,ddalphac,dalphaB,dalphaF

    INTEGER :: i
    REAL (pr), PARAMETER ::  meps=1E-16,lpsi = 1
    REAL (pr) :: alpha_w
    !!REAL (pr), DIMENSION (nwlt) :: alpha_x,alpha_y    !!,factor_c
    REAL (pr), DIMENSION (nwlt)  :: alpha_x,alpha_y    !!,factor_c
    REAL (pr), DIMENSION (nwlt)  :: alpha,psi,nx,ny,factor_c
    REAL (pr), DIMENSION (nwlt,dim) ::  ddu,dpsi_c,dalpha_c,nxx,nyy,dkappa

    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    !!** for new surface tension
!!$    REAL (pr), DIMENSION(nwlt,dim) :: dpsiF,dpsiB,magkappaX,magkappaY,dpsiC
!!$    REAL (pr), DIMENSION(dim,nwlt,dim) :: d2psiF,d2psiB
!!$    REAL (pr), DIMENSION(nwlt) :: dpsiFXshifted,dpsiBXshifted,dpsiBYshifted,dpsiFYshifted
    !!************************************************************************************

    CALL get_all_local_h (h_arr)
   !! Alpha and Psi calculations
    alpha(:) = u_ST(:,1)
    alpha_w = 0.1_pr

    alpha = MIN(1.0_pr,alpha)
    alpha = MAX(0.0_pr,alpha)

    !! ***** DEBUGGING **** !!
    psi = alpha**alpha_w/(alpha**alpha_w + (1.0_pr-alpha)**alpha_w+meps)


!!***************************** START of OLD SURFACE TENSION

    !! 4th order central derivatives
    !! CALL c_diff_fast(alpha, dalpha_c(:,:), ddu(:,:),j_lev, nwlt, 1, 10, 1, 1, 1)  
    CALL c_diff_fast(psi, dpsi_c(:,:), ddu(:,:), j_lev, nwlt, 1, 10, 1, 1, 1)   
    
    !! Find derivative of alpha based on Psi terms
    factor_c(:) = 1.0_pr/alpha_w*( alpha(:)*(1.0_pr- alpha(:)))**(1.0_pr-alpha_w)*( alpha(:)**alpha_w + (1.0_pr-alpha(:))**alpha_w )**2 


    alpha_x(:)=dpsi_c(:,1)!*factor_c(:)
    alpha_y(:)=dpsi_c(:,2)!*factor_c(:)
    
    nx(:) = alpha_x/(sqrt(alpha_x*alpha_x + alpha_y*alpha_y ) + meps )
    ny(:) = alpha_y/(sqrt(alpha_x*alpha_x + alpha_y*alpha_y ) + meps )
    
    CALL c_diff_fast(nx, nxx(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1)  
    CALL c_diff_fast(ny, nyy(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1)  
    
    kappa(:) =  nxx(:,1) + nyy(:,2)
    kappa = -1.0_pr*kappa
!!$
!!$
!!$ filter kappa --> makes zero 
!!$    DO i=1,nwlt
!!$       IF(alpha(i)*(1.0_pr - alpha(i)) < 0.001_pr) THEN          
!!$          kappa(i) = 0.0_pr  
!!$       END IF
!!$    END DO

    !!$ if factor_c != 1 then we are using psi otherwise it is phi
    !!$ get back to alpha

!!****************************** START of NEW SURFACE TENSION
!!$    CALL c_diff_fast(psi, dpsiF, ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)  
!!$    CALL c_diff_fast(psi, dpsiB, ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)
!!$    CALL c_diff_fast(psi, dpsiC, ddu(:,:), j_lev, nwlt, 0, 10, 1, 1, 1)
!!$
!!$    CALL c_diff_fast(dpsiC, d2psiF, ddu(:,:), j_lev, nwlt, 4, 10, 2, 1, 2)  
!!$    CALL c_diff_fast(dpsiC, d2psiB, ddu(:,:), j_lev, nwlt, 2, 10, 2, 1, 2)
!!$    
!!$    dpsiFXshifted(:) = dpsiC(:,2) + d2psiF(2,:,1)*h_arr(1,:)/2.0_pr
!!$    dpsiBXshifted(:) = dpsiC(:,2) - d2psiB(2,:,1)*h_arr(1,:)/2.0_pr
!!$    dpsiFYshifted(:) = dpsiC(:,1) + d2psiF(1,:,2)*h_arr(2,:)/2.0_pr
!!$    dpsiBYshifted(:) = dpsiC(:,1) - d2psiB(1,:,2)*h_arr(2,:)/2.0_pr
!!$
!!$    magkappaX(:,1) = SQRT(dpsiF(:,1)**2 + dpsiFXshifted(:)**2) + meps !! forward  ||Dalpha||_i+1/2
!!$    magkappaX(:,2) = SQRT(dpsiB(:,1)**2 + dpsiBXshifted(:)**2) + meps !! backward ||Dalpha||_i-1/2    
!!$    magkappaY(:,1) = SQRT(dpsiF(:,2)**2 + dpsiFYshifted(:)**2) + meps !! forward  ||Dalpha||_j+1/2
!!$    magkappaY(:,2) = SQRT(dpsiB(:,2)**2 + dpsiBYshifted(:)**2) + meps !! backward ||Dalpha||_j-1/2
!!$
!!$    kappa =         ( dpsiF(:,1)/magkappaX(:,1) - dpsiB(:,1)/magkappaX(:,2) )/h_arr(1,:)
!!$    kappa = kappa + ( dpsiF(:,2)/magkappaY(:,1) - dpsiB(:,2)/magkappaY(:,2) )/h_arr(2,:)
!!$    
!!$    kappa = -1.0_pr*kappa

!!$ ****** FILTERING, 5point stencil ********

    psi(:) = alpha(:)
    !! SHIFTING alpha*(1-alpha)
    !!alpha(:) = alpha(:)*(1.0_pr - alpha(:))
    CALL c_diff_fast(alpha, dalphaF, ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1)  
    CALL c_diff_fast(alpha, dalphaB, ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1)
    
    alphaFx(:) = alpha(:) + dalphaF(:,1)*h_arr(1,:) !! alpha in i+1
    alphaFy(:) = alpha(:) + dalphaF(:,2)*h_arr(2,:) !! alpha in j+1
    
    alphaBx(:) = alpha(:) - dalphaB(:,1)*h_arr(1,:) !! alpha in i-1
    alphaBy(:) = alpha(:) - dalphaB(:,2)*h_arr(2,:) !! alpha in j-1
    
    CALL c_diff_fast(alphaFx, dalphaF, ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1)  
    CALL c_diff_fast(alphaFx, dalphaB, ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1)

    alphaFxFy = alphaFx + dalphaF(:,2)*h_arr(2,:)
    alphaFxBy = alphaFx - dalphaB(:,2)*h_arr(2,:)

    CALL c_diff_fast(alphaBx, dalphaF, ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1)  
    CALL c_diff_fast(alphaBx, dalphaB, ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1)

    alphaBxFy = alphaBx + dalphaF(:,2)*h_arr(2,:)
    alphaBxBy = alphaBx - dalphaB(:,2)*h_arr(2,:)
 !!! Find the weights
    alphaFx(:) = alphaFx(:)*(1.0_pr - alphaFx(:))
    alphaFy(:) = alphaFy(:)*(1.0_pr - alphaFy(:))

    alphaBx(:) = alphaBx(:)*(1.0_pr - alphaBx(:))
    alphaBy(:) = alphaBy(:)*(1.0_pr - alphaBy(:))

    alphaFxFy(:) = alphaFxFy(:)*(1.0_pr - alphaFxFy(:)) 
    alphaFxBy(:) = alphaFxBy(:)*(1.0_pr - alphaFxBy(:))

    alphaBxFy(:) = alphaBxFy(:)*(1.0_pr - alphaBxFy(:))
    alphaBxBy(:) = alphaBxBy(:)*(1.0_pr - alphaBxBy(:))
!!$
    alpha(:)   = alpha(:)*(1.0_pr - alpha(:))
!!$
!!$ !!$ Capping the interpolated values!!
    alpha = MAX(alpha,0.0_pr)
    alpha = MIN(alpha,0.25_pr)
!!$
    alphaFx = MAX(alphaFx,0.0_pr)
    alphaFx = MIN(alphaFx,0.25_pr)
    
    alphaFy = MAX(alphaFy,0.0_pr)
    alphaFy = MIN(alphaFy,0.25_pr)

    alphaBx = MAX(alphaBx,0.0_pr)
    alphaBx = MIN(alphaBx,0.25_pr)

    alphaBy = MAX(alphaBy,0.0_pr)
    alphaBy = MIN(alphaBy,0.25_pr)

    alphaFxFy = MAX(alphaFxFy,0.0_pr)
    alphaFxFy = MIN(alphaFxFy,0.25_pr)
    
    alphaFxBy = MAX(alphaFxBy,0.0_pr)
    alphaFxBy = MIN(alphaFxBy,0.25_pr)

    alphaBxFy = MAX(alphaBxFy,0.0_pr)
    alphaBxFy = MIN(alphaBxFy,0.25_pr)

    alphaBxBy = MAX(alphaBxBy,0.0_pr)
    alphaBxBy = MIN(alphaBxBy,0.25_pr)

    Filt_kappa = kappa

    !!u(:,n_var_pressure) = kappa(:)
!!$    DO i=1,5
!!$       CALL local_lowpass_filt (Filt_kappa, j_lev, n, 1, 1, 1, 1, 1, .FALSE.) 
!!$    END DO

 !!$ SHIFTING kappa
    DO i=1,10

       CALL c_diff_fast(Filt_kappa, dkappaF, ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1)  
       CALL c_diff_fast(Filt_kappa, dkappaB, ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1)
       
       kappaFx(:) = Filt_kappa(:) + dkappaF(:,1)*h_arr(1,:) !! kappa in i+1
       kappaFy(:) = Filt_kappa(:) + dkappaF(:,2)*h_arr(2,:) !! kappa in j+1
       
       kappaBx(:) = Filt_kappa(:) - dkappaB(:,1)*h_arr(1,:) !! kappa in i-1
       kappaBy(:) = Filt_kappa(:) - dkappaB(:,2)*h_arr(2,:) !! kappa in j-1

       CALL c_diff_fast(kappaFx,dkappaF, ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1)  
       CALL c_diff_fast(kappaFx,dkappaB, ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1)
       
       kappaFxFy(:) = kappaFx(:) + dkappaF(:,2)*h_arr(2,:) !! kappa in i+1,j+1
       kappaFxBy(:) = kappaFx(:) - dkappaB(:,2)*h_arr(2,:) !! kappa in i+1,j-1

       CALL c_diff_fast(kappaBx, dkappaF, ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1)  
       CALL c_diff_fast(kappaBx, dkappaB, ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1)
       
       kappaBxFy(:) = kappaBx(:) + dkappaF(:,2)*h_arr(2,:) !! kappa in i-1,j+1
       kappaBxBy(:) = kappaBx(:) - dkappaB(:,2)*h_arr(2,:) !! kappa in i-1,j-1
       
       !! Nomerator
       Filt_kappa_nom(:) = 0.0_pr

       Filt_kappa_nom(:) = alpha(:)*Filt_kappa(:) + alphaFx(:)*kappaFx(:)+ alphaFy(:)*kappaFy(:)+ &
            alphaBx(:)*kappaBx(:)+ alphaBy(:)*kappaBy(:)
       
       Filt_kappa_nom(:) = Filt_kappa_nom(:) + alphaFxFy(:)*kappaFxFy + alphaFxBy(:)*kappaFxBy &
            + alphaBxFy(:)*kappaBxFy + alphaBxBy(:)*kappaBxBy
 
       !! Nomerator/Denomerator
       Filt_kappa(:) = Filt_kappa_nom(:)/(alpha(:) + alphaFx(:) + alphaFy(:) +  alphaBx(:) + alphaBy(:) + &
                                                     alphaFxFy(:) + alphaFxBy(:) + alphaBxFy(:) +  alphaBxBy(:) + meps)
       
    END DO

    kappa = Filt_kappa

!!$ ***** WRITING KAPPA ****** !!$
    !! *** debugging *** !!
    u(:,n_var_temp) = kappa(:)
!!$************************************


    CALL c_diff_fast(psi, dpsi_c(:,:), ddu(:,:), j_lev, nwlt, 0, 10, 1, 1, 1)   
    !! DAN's method to calcualte the source terms
    !!FLX(:,:) = 0.0_pr

    SRC(:,1) = kappa*dpsi_c(:,1)/We
    SRC(:,2) = kappa*dpsi_c(:,2)/We
    SRC(:,3) = kappa*(dpsi_c(:,1)*u_ST(:,2)+dpsi_c(:,2)*u_ST(:,3))/We

    fkappa = kappa/We !! -sigma*kappa for hyperbolic solver

  END SUBROUTINE Surface_Tension

!!$ %%%%%%%%%%%%%% STEEPEN 5EQ. VERSION (Zahra Hosseinzadeh) %%%%%%%%%%%%%%%%%%% !!$

  SUBROUTINE steepen 
    IMPLICIT NONE
    ! Primitive variables
    REAL (pr), DIMENSION (nwlt) :: rho1,rho2, alpha, p, H,Rmom1,Rmom2,Reng
    REAL (pr), DIMENSION (nwlt) :: rho1_0,rho2_0, alpha_0
    REAL (pr), DIMENSION (nwlt,dim) :: vel
    REAL (pr), DIMENSION (nwlt) :: psi, myNorm, kappa, pDum, c,gamma,g_pi_inf
    REAL (pr), DIMENSION (nwlt,dim) :: normal
    REAL (pr), DIMENSION (3,nwlt) :: F ! flux vector
    REAL (pr), DIMENSION (nwlt,n_integrated) :: u_prim
    REAL (pr), DIMENSION (nwlt,3) :: rhs
    INTEGER :: i,j,k
    REAL (pr) :: cfl
    REAL (pr) :: dtt
    REAL (pr) :: dS,sum1,sum0,sum_alpha,sum_alpha0
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    REAL (pr) :: Loss_alpha,Loss_rho1,Loss_rho2
    ! Obtain primitive variables from Cons. Variables
    CALL conservative_to_primitive (u, u_prim)
    rho1 = u_prim(:,n_var_den1)
    rho2 = u_prim(:,n_var_den2)

    vel(:,1:dim) = u_prim(:,n_var_vel(1:dim))
    p = u_prim(:,n_var_p)
    alpha = u(:,n_var_alpha)

!!$    ! Calculate the normal vector
!!$    normal = normal_vector(alpha)

    alpha_0=alpha
    rho1_0=rho1
    rho2_0=rho2

    ! Steepen rho and alpha

    CALL get_all_local_h (h_arr)
    DO i=1,steepen_iter

       ! Calculate the flux for rho and alpha
       F = steepen_flux(alpha,rho1,rho2,normal)

       ! Calculate H
       H = tanh((alpha*(1.0_pr-alpha)/1E-2)**2);

       ! Calculate dt based on the CFL
       dtt = steepen_dt(steepen_CFL)

       ! Calculate RHS
       rhs(:,:) = 0.0_pr

       !     

       alpha = alpha - dtt*F(1,:)
       rho1  = rho1  + dtt*F(2,:)
       rho2  = rho2  + dtt*F(3,:)
       !       

!!$       Rmom1 = dtt*(F(2,:) + F(3,:))*vel(:,1)
!!$       Rmom2 = dtt*(F(2,:) + F(3,:))*vel(:,2)
!!$       Reng  = 0.5_pr*(vel(:,1)**2 + vel(:,2)**2)*dtt*(F(2,:) + F(3,:))
!!$       Reng  = Reng - p*(1.0_pr/(gamma2 - 1.0_pr) - 1.0_pr/(gamma1 - 1.0_pr) + gamma2*pi_inf2/(gamma2 - 1.0_pr) - gamma1*pi_inf1/(gamma1 - 1.0_pr))*dtt*F(1,:)




    END DO

    ! Condition alpha so that 0 <= alpha <= 1
    alpha = MIN(alpha,1.0_pr)
    alpha = MAX(alpha,0.0_pr)

    rho1 = MAX(rho1,0.0_pr)
    rho2 = MAX(rho2,0.0_pr)

    ! Convert primitive variables back to conservative
    u(:,n_var_den1) = rho1
    u(:,n_var_den2) = rho2

    u(:,n_var_den) = rho1+rho2 !! Update the total density (dummy Eq.)

    DO i=1,dim
       u(:,n_var_vel(i)) = (rho1+rho2)*vel(:,i)
    END DO
    u(:,n_var_alpha) = alpha

    !! find the gamma and gamma*pi_inf
    gamma = alpha/(gamma1 - 1.0_pr) + (1.0_pr - alpha)/(gamma2 - 1.0_pr) !! actually :: 1/(gamma-1)
    g_pi_inf = alpha*gamma1*pi_inf1/(gamma1 - 1.0_pr) + (1.0_pr - alpha)*gamma2*pi_inf2/(gamma2 - 1.0_pr)

    u(:,n_var_eng) = p*gamma + g_pi_inf + 0.5_pr*(SUM(u(:,n_var_vel(1:dim))**2,DIM=2))/(rho1+rho2)


    !! NEW method to steepen 

!!$    u(:,n_var_alpha) = alpha
!!$    u(:,n_var_den1) = rho1
!!$    u(:,n_var_den2) = rho2
!!$
!!$    u(:,n_var_vel(1)) = u(:,n_var_vel(1)) + Rmom1
!!$    u(:,n_var_vel(2)) = u(:,n_var_vel(2)) + Rmom2
!!$    
!!$    u(:,n_var_eng) =  u(:,n_var_eng) + Reng


  END SUBROUTINE steepen

  FUNCTION steepen_flux(alpha,rho1,rho2,normal)
    IMPLICIT NONE

    REAL (pr), DIMENSION (3,nwlt) :: steepen_flux,FD,FC
    INTEGER :: i


    REAL (pr), DIMENSION (nwlt,dim) :: normal
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), PARAMETER ::  c_eps=0.5_pr*sqrt(2.0_pr), meps=1E-16,lpsi = 1
    REAL (pr) :: alpha_w  
    REAL (pr), DIMENSION (nwlt)  ::alpha, rho1,rho2 
    REAL (pr), DIMENSION (nwlt) :: psi
    REAL (pr) :: F_D,eps,F_C,alpha_L,alpha_R
    REAL (pr) :: factor_c,factor_L,factor_R,alpha_xL,alpha_yL,alpha_xR,alpha_yR
    REAL(pr)::nyf_Lx,nxf_Lx,nyf_Rx,nxf_Rx
    REAL (pr), DIMENSION (nwlt):: nxc,nyc
    REAL(pr):: nxf_Ry,nyf_Ry,nxf_Ly,nyf_Ly,H,denum
    REAL(pr):: fDx_rho,fDy_rho



    REAL (pr), DIMENSION (nwlt,4) :: U
    REAL (pr), DIMENSION (4,nwlt,dim) ::  dU_C,d2U,dU_B,dU_F
    REAL (pr), DIMENSION (nwlt,3)  :: dF
    REAL (pr), DIMENSION (nwlt,3)  :: dU_dx_RY_face,dU_dx_LY_face,dU_dy_RX_face,dU_dy_LX_face
    REAL (pr), DIMENSION (4,nwlt,dim) :: d2U_C_FB



    alpha_w =0.1_pr
    alpha = MIN(alpha,1.0_pr)
    alpha = MAX(alpha,0.0_pr)
    psi= abs(alpha**alpha_w/(alpha**alpha_w + (1.0_pr-alpha)**alpha_w )+meps)
    psi = MAX(psi,0.0_pr)


    U(:,1)=psi(:)
    U(:,2)=rho1(:)
    U(:,3)=rho2(:)
    U(:,4)=alpha(:)

    CALL c_diff_fast(U(:,1:4), dU_C(1:4,:,:), d2U(1:4,:,:), j_lev, nwlt, 0, 10, 4, 1, 4) 
    CALL c_diff_fast(U(:,1:4), dU_B(1:4,:,:), d2U(1:4,:,:), j_lev, nwlt, 2, 10, 4, 1, 4) 
    CALL c_diff_fast(U(:,1:4), dU_F(1:4,:,:), d2U(1:4,:,:), j_lev, nwlt, 4, 10, 4, 1, 4) 

    !   

    CALL get_all_local_h (h_arr) 
    eps=c_eps*MINVAL(h_arr(:,:))!overall minimum
    !print*, 'eps=', eps



    dF(:,1)=dU_C(1,:,1)
    dF(:,2)=dU_C(2,:,1)
    dF(:,3)=dU_C(3,:,1)
    ! dF(:,4)=0.0_pr!dU_C(4,:,1)


    !FORWARD Y OF (dU/dX)c
    CALL c_diff_fast(dF(:,1:3), d2U_C_FB(1:3,:,1:dim), d2U(1:3,:,1:dim), j_lev, nwlt, 4, 10, 3, 1, 3)

    !   
    dU_dx_RY_face(:,1)=dU_C(1,:,1)+d2U_C_FB(1,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j+1))
    dU_dx_RY_face(:,2)=dU_C(2,:,1)+d2U_C_FB(2,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j+1))
    dU_dx_RY_face(:,3)=dU_C(3,:,1)+d2U_C_FB(3,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j+1))
    ! dU_dx_RY_face(:,4)=dU_C(4,:,1)+d2U_C_FB(4,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j+1))


    !BACKWARD Y OF (dU/dX)c
    CALL c_diff_fast(dF(:,1:3), d2U_C_FB(1:3,:,1:dim), d2U(1:3,:,1:dim), j_lev, nwlt, 2, 10, 3, 1, 3)

    !  
    !   
    dU_dx_LY_face(:,1)=dU_C(1,:,1)-d2U_C_FB(1,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j-1))
    dU_dx_LY_face(:,2)=dU_C(2,:,1)-d2U_C_FB(2,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j-1))
    dU_dx_LY_face(:,3)=dU_C(3,:,1)-d2U_C_FB(3,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j-1))
    !dU_dx_LY_face(:,4)=dU_C(4,:,1)-d2U_C_FB(4,:,2)*h_arr(2,:)/2.0_pr !((du/dx)(j-1))


    !sHIFTING AND AVERAGING (dU/dY)c
    dF(:,1)=dU_C(1,:,2)
    dF(:,2)=dU_C(2,:,2)
    dF(:,3)=dU_C(3,:,2)
    ! dF(:,4)=0.0_pr!dU_C(4,:,2)

    !FORWARD X OF (dU/dY)c
    CALL c_diff_fast(dF(:,1:3), d2U_C_FB(1:3,:,1:dim), d2U(1:3,:,1:dim), j_lev, nwlt, 4, 10, 3, 1, 3)

    !  
    !  
    dU_dy_RX_face(:,1)=dU_C(1,:,2)+d2U_C_FB(1,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i+1))
    dU_dy_RX_face(:,2)=dU_C(2,:,2)+d2U_C_FB(2,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i+1))
    dU_dy_RX_face(:,3)=dU_C(3,:,2)+d2U_C_FB(3,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i+1))
    ! dU_dy_RX_face(:,4)=dU_C(4,:,2)+d2U_C_FB(4,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i+1))


    CALL c_diff_fast(dF(:,1:3), d2U_C_FB(1:3,:,1:dim), d2U(1:3,:,1:dim), j_lev, nwlt, 2, 10, 3, 1, 3)

    !  
    !   
    dU_dy_LX_face(:,1)=dU_C(1,:,2)-d2U_C_FB(1,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i-1))
    dU_dy_LX_face(:,2)=dU_C(2,:,2)-d2U_C_FB(2,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i-1))
    dU_dy_LX_face(:,3)=dU_C(3,:,2)-d2U_C_FB(3,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i-1))
    ! dU_dy_LX_face(:,4)=dU_C(4,:,2)-d2U_C_FB(4,:,1)*h_arr(1,:)/2.0_pr !((du/dx)(i-1))






    DO i=1,nwlt !less variable version
       ! x-direction ================================================================================================ 

       !  
       alpha_R= U(i,4)+dU_F(4,i,1)*h_arr(1,i)/2.0_pr
       alpha_L= U(i,4)-dU_B(4,i,1)*h_arr(1,i)/2.0_pr

       alpha_L = MIN(alpha_L,1.0_pr)
       alpha_L = MAX(alpha_L,0.0_pr)

       alpha_R = MIN(alpha_R,1.0_pr)
       alpha_R = MAX(alpha_R,0.0_pr)


       F_C=(alpha_R*(1.0_pr-alpha_R))-(alpha_L*(1.0_pr-alpha_L))
       F_C=F_C/h_arr(1,i)

       factor_c = (1.0_pr/alpha_w)*(( alpha(i)*(1.0_pr- alpha(i)))**(1.0_pr-alpha_w))*(( alpha(i)**alpha_w + (1.0_pr-alpha(i))**alpha_w )**2 )
       factor_L =(1.0_pr/alpha_w)*(( alpha_L* (1.0_pr - alpha_L))**(1.0_pr-alpha_w))*((alpha_L**alpha_w   + (1.0_pr-alpha_L)**alpha_w )**2)
       factor_R = (1.0_pr/alpha_w)*(( alpha_R* (1.0_pr - alpha_R))**(1.0_pr-alpha_w))*((alpha_R**alpha_w   + (1.0_pr-alpha_R)**alpha_w )**2)

       alpha_xL = factor_L*dU_B(1,i,1)
       alpha_yL = factor_L*dU_dy_LX_face(i,1)


       alpha_xR =factor_R*dU_F(1,i,1)
       alpha_yR =factor_R*dU_dy_RX_face(i,1)



       denum=(sqrt(factor_c*factor_c*(dU_C(4,i,1)*dU_C(4,i,1)+dU_C(4,i,2)*dU_C(4,i,2)))+meps)
       nxc(i)= dU_C(4,i,1)*factor_c/denum
       nyc(i)= dU_C(4,i,2)*factor_c/denum


       !      
       denum=(sqrt(alpha_yL*alpha_yL+alpha_xL*alpha_xL)+ meps)
       nyf_Lx = alpha_yL/denum
       nxf_Lx = alpha_xL/denum

       denum=(sqrt( alpha_yR*alpha_yR+alpha_xR*alpha_xR)+ meps)
       nyf_Rx = alpha_yR/denum
       nxf_Rx = alpha_xR/denum

       F_D=-eps*((nxf_Rx* alpha_xR + nyf_Rx*alpha_yR)-(nxf_Lx* alpha_xL + nyf_Lx*alpha_yL))/h_arr(1,i)
       !            
       !        
       steepen_flux(1,i)=nxc(i)*(F_C+F_D)

       !y-direction =======================================================================================================================         


       alpha_R= U(i,4)+dU_F(4,i,2)*h_arr(2,i)/2.0_pr
       alpha_L= U(i,4)-dU_B(4,i,2)*h_arr(2,i)/2.0_pr




       alpha_L = MIN(alpha_L,1.0_pr)
       alpha_L = MAX(alpha_L,0.0_pr)

       alpha_R = MIN(alpha_R,1.0_pr)
       alpha_R = MAX(alpha_R,0.0_pr)




       F_C=(alpha_R*(1.0_pr-alpha_R))-(alpha_L*(1.0_pr-alpha_L))

       F_C=F_C/h_arr(2,i)
       !F_C=((1-alpha(i))*dalpha_c(i,2)-dalpha2_c(i,2)/2.0_pr)


       !factor_c = (1.0_pr/alpha_w)*(( alpha(i)*(1.0_pr- alpha(i)))**(1.0_pr-alpha_w))*(( alpha(i)**alpha_w + (1.0_pr-alpha(i))**alpha_w )**2 )
       factor_L = (1.0_pr/alpha_w)*(( alpha_L* (1.0_pr - alpha_L))**(1.0_pr-alpha_w))*(( alpha_L**alpha_w  + (1.0_pr-alpha_L)**alpha_w )**2)
       factor_R = (1.0_pr/alpha_w)*(( alpha_R* (1.0_pr - alpha_R))**(1.0_pr-alpha_w))*(( alpha_R**alpha_w  + (1.0_pr-alpha_R)**alpha_w )**2)



       alpha_xL = factor_L*dU_dx_LY_face(i,1)
       alpha_yL = factor_L*dU_B(1,i,2)


       alpha_xR = factor_R*dU_dx_RY_face(i,1)
       alpha_yR = factor_R*dU_F(1,i,2)




       denum=( sqrt(alpha_xR*alpha_xR+alpha_yR*alpha_yR)+meps)
       nxf_Ry = alpha_xR/denum
       nyf_Ry = alpha_yR/denum



       denum=(sqrt(alpha_xL*alpha_xL+alpha_yL*alpha_yL)+ meps)
       nxf_Ly = alpha_xL/denum
       nyf_Ly = alpha_yL/denum   



       F_D=-eps*((nxf_Ry* alpha_xR + nyf_Ry*alpha_yR)-(nxf_Ly* alpha_xL + nyf_Ly*alpha_yL))/h_arr(2,i)



       steepen_flux(1,i)=  steepen_flux(1,i)+nyc(i)*(F_C+F_D)

       !rho==============================================================================================

       fDx_rho=-eps*(nxf_Lx*dU_B(2,i,1)+nyf_Lx*dU_dy_Lx_face(i,2))
       fDx_rho=-eps*(nxf_Rx*dU_F(2,i,1)+nyf_Rx*dU_dy_Rx_face(i,2))-fDx_rho

       fDy_rho=-eps*(nxf_Ly* dU_dx_Ly_face(i,2)+nyf_Ly*dU_B(2,i,2))  
       fDy_rho=-eps*(nxf_Ry* dU_dx_Ry_face(i,2)+nyf_Ry*dU_F(2,i,2))-fDy_rho


       F_D=nxc(i)*(fDx_rho)/h_arr(1,i)+nyc(i)*(fDy_rho)/h_arr(2,i)

       F_C=-(1.0_pr-2.0_pr*alpha(i))*(nxc(i)*dU_C(2,i,1)+nyc(i)*dU_C(2,i,2))




       H= tanh((alpha(i)*(1.0_pr-alpha(i))/1E-2)**2)
       steepen_flux(2,i)=H*(F_C-F_D)


       fDx_rho=-eps*(nxf_Lx*dU_B(3,i,1)+nyf_Lx*dU_dy_Lx_face(i,3))
       fDx_rho=-eps*(nxf_Rx*dU_F(3,i,1)+nyf_Rx*dU_dy_Rx_face(i,3))-fDx_rho

       fDy_rho=-eps*(nxf_Ly* dU_dx_Ly_face(i,3)+nyf_Ly*dU_B(3,i,2))  
       fDy_rho=-eps*(nxf_Ry* dU_dx_Ry_face(i,3)+nyf_Ry*dU_F(3,i,2))- fDy_rho

       F_D=nxc(i)*(fDx_rho)/h_arr(1,i)+nyc(i)*(fDy_rho)/h_arr(2,i)

       F_C=-(1.0_pr-2.0_pr*alpha(i))*(nxc(i)*dU_C(3,i,1)+nyc(i)*dU_C(3,i,2))



       steepen_flux(3,i)=H*(F_C-F_D)



    END DO



  END FUNCTION steepen_flux

  FUNCTION steepen_dt(cfl)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    REAL (pr) :: steepen_dt
    REAL (pr) :: cfl
    INTEGER                    :: i
    REAL (pr)                  :: cSum, ddx,ddy
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

    ! 2D
    ddx = MINVAL(h_arr(1,:))
    ddy = ddx;
    IF (dim==2) THEN
       ddy = MINVAL(h_arr(2,:))
    END IF

    steepen_dt = cfl*MIN(ddx,ddy)


    ! steepen_dt = cfl*h_arr(1,:)
    !!steepen_dt = cfl*ddx

  END FUNCTION steepen_dt

  SUBROUTINE conservative_to_primitive (u_cons, u_prim)
    IMPLICIT NONE
    INTEGER :: i
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_cons
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(OUT) :: u_prim
    REAL (pr), DIMENSION (nwlt) :: rho1,rho2, alpha, p, pDum, c,Tmp
    REAL (pr), DIMENSION (nwlt,dim) :: vel

    ! Calculate primitive variables
    rho1 = u_cons(:,n_var_den1)
    rho2 = u_cons(:,n_var_den2)

    DO i=1,dim
       vel(:,i) = u(:,n_var_vel(i))/(rho1+rho2)
    END DO
    CALL user_eos (u_cons, u_cons, n_integrated, nwlt, p, pDum, c)
    alpha = u(:,n_var_alpha)

    ! Export primitive variables
    u_prim(:,n_var_den1) = rho1
    u_prim(:,n_var_den2) = rho2
    u_prim(:,n_var_vel(1:dim)) = vel(:,1:dim)
    u_prim(:,n_var_p) = p
    u_prim(:,n_var_alpha) = alpha

  END SUBROUTINE conservative_to_primitive

 END MODULE user_case
