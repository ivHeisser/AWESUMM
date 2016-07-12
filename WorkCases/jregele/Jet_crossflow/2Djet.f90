MODULE user_case
  !!$ --- 2D Jet in cross flow --- !!$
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
  REAL (pr),PRIVATE :: pi_inf1,pi_inf2,cv21,q_T1,q_T2 ! stiffened gas eos
  REAL (pr),PRIVATE :: mu21 ! physical viscosity
  REAl (pr),PRIVATE :: m_visc !! power law for viscosity
  REAL (pr),PRIVATE :: Sc !! Schmidt Number
  REAL (pr),PRIVATE :: steepen_iter, steepen_CFL
  REAL (pr),PRIVATE :: c_eps=0.5_pr*sqrt(2.0_pr)
  INTEGER :: n_var_den,n_var_eng,n_var_den1,n_var_den2,n_var_pressure,n_var_alpha,n_var_temp,n_var_p
  INTEGER, DIMENSION(:), ALLOCATABLE :: n_var_vel 
  INTEGER :: problem_ID, STEEPEN_flag=0, he_cond=0,NS=0, ST_calc=0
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

    !
    !--Allocate logical arrays
    !
    CALL alloc_variable_mappings 

    WRITE (u_variable_names(n_var_den     ), u_variable_names_fmt) 'Density  '
    WRITE (u_variable_names(n_var_den1    ), u_variable_names_fmt) 'Density1  '
    WRITE (u_variable_names(n_var_den2    ), u_variable_names_fmt) 'Density2  '
    WRITE (u_variable_names(n_var_vel(1)  ), u_variable_names_fmt) 'X-Momentum  '
    WRITE (u_variable_names(n_var_vel(2)  ), u_variable_names_fmt) 'Y-Momentum  '
    WRITE (u_variable_names(n_var_eng     ), u_variable_names_fmt) 'Energy  '
    WRITE (u_variable_names(n_var_alpha), u_variable_names_fmt)    'Alpha1'
    
    WRITE (u_variable_names(n_var_pressure  ),u_variable_names_fmt) 'Pressure'
    WRITE (u_variable_names(n_var_temp      ),u_variable_names_fmt) 'Temperature'
    
    !
    !--Setup which components we will base grid adaptation on.
    !

    n_var_adapt = .FALSE. !intialize

!!$    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapted variables at first time level
!!$    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 
    
    n_var_adapt(1:n_integrated,0)     = .FALSE. !--Initially adapted variables at first time level
    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 

!!$    n_var_adapt(1+dim+2,0)     = .TRUE. !--After first time step adapt on 
!!$    n_var_adapt(1+dim+2,1)     = .TRUE. !--After first time step adapt on 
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
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr) :: scl(1:n_var),scl_fltwt

    INTEGER :: i,j,k
    
    REAL (pr) :: rho1,rho2,v,gamma,p,g_pi_inf,alpha,epsH
    REAL (pr), DIMENSION (nlocal) :: gammaF,pi_infF

    REAL (pr), DIMENSION (dim,nlocal) :: h_arr
    REAL (pr), DIMENSION (dim) :: hh


    IF (.NOT. IC_restart) THEN

       IF (problem_ID == 0 .AND. dim == 2) THEN    ! Jet in corss flow
          
          rho1 = 0.0_pr
          rho2 = 1.0_pr
          v    = 0.0_pr
          gamma= 1.0_pr/(gamma2-1.0_pr)
          p    = 1.0_pr/gamma2
          g_pi_inf = 0.0_pr
          alpha = 0.0_pr
          
         u(:,n_var_den1) = rho1
         u(:,n_var_den2) = rho2
         u(:,n_var_den ) = rho1 + rho2
           
         u(:,n_var_alpha)= alpha
         u(:,n_var_vel(1)) = 0.0_pr
         u(:,n_var_vel(2)) = 0.0_pr
         u(:,n_var_eng)    = p*gamma + g_pi_inf
         
      END IF

!!$      IF (problem_ID == 1 .AND. dim == 2) THEN
!!$
!!$         CALL get_all_local_h (h_arr)
!!$         DO i=1,dim
!!$            hh(i) = MINVAL(h_arr(i,:))
!!$            CALL parallel_global_sum( REALMINVAL=hh(i) )
!!$         END DO             
!!$         epsH = minval(hh)
!!$         
!!$         u(:,n_var_alpha)  = 1.0_pr - 1.0_pr/(1.0_pr+exp((4.0_pr - SQRT(SUM(x(:,1:dim)**2,DIM=2))/(2.0_pr*epsH))))
!!$         
!!$         gammaF = 1.0_pr/(gamma2 - 1.0_pr) +  u(:,n_var_alpha)*(1.0_pr/(gamma1 - 1.0_pr) - 1.0_pr/(gamma2 - 1.0_pr) )
!!$         pi_infF = u(:,n_var_alpha)*(gamma1*pi_inf1/(gamma1 - 1.0_pr) )
!!$
!!$         u(:,n_var_den1) = 1.0_pr*u(:,n_var_alpha)
!!$         u(:,n_var_den2) = 1.0_pr - u(:,n_var_alpha)
!!$         u(:,n_var_den ) = u(:,n_var_den1) + u(:,n_var_den2) 
!!$
!!$         u(:,n_var_vel(1)) =  0.0_pr
!!$         u(:,n_var_vel(dim)) =  0.5_pr*u(:,n_var_den)
!!$         u(:,n_var_eng) = (1.0/gamma2 + gammaF*pi_infF)/(gammaF-1.0_pr) + 0.5_pr*(SUM(u(:,n_var_vel(1:dim))**2,DIM=2))/u(:,n_var_den)
!!$         
!!$      END IF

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

    INTEGER :: ie, i, ii, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used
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
                IF(face(1) == -1 ) THEN   ! Entire Xmin face
                   IF(ie == 1) THEN        				
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN                                
                      Lu(shift+iloc(1:nloc)) =  du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN                                
                      Lu(shift+iloc(1:nloc)) =  du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1) 
		   ELSE IF (ie == 4) THEN  			        
                      Lu(shift+iloc(1:nloc)) =  du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 7) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   END IF
		! ************* Xmax Face ****************!
                ELSE IF(face(1) == 1 ) THEN   ! Entire Xmax face
                   IF(ie == 1) THEN        				
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN                               
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN                                
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1) 
		      ELSE IF (ie == 4) THEN  			        
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! u(shift+iloc(1:nloc))!! du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) !! u(shift+iloc(1:nloc))!! du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   ELSE IF (ie == 7) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)!! D BC: u(shift+iloc(1:nloc)) // N BC: du(ie,iloc(1:nloc),1)
                   END IF
                   ! ************* Ymin Face ****************!
                ELSE IF (face(2) == -1) THEN   ! Entire Ymin face
                   IF(ie == 1) THEN        				
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF (ie == 2) THEN                               
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF (ie == 3) THEN                                
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF (ie == 4) THEN  			        
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) 
                   ELSE IF (ie == 5) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF (ie == 6) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) 
                   ELSE IF (ie == 7) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   END IF
                   ! ************* Ymax Face ****************!
                ELSE IF(face(2) == 1) THEN   ! Entire Ymax face
                   IF(ie == 1) THEN        				
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF (ie == 2) THEN                               
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF (ie == 3) THEN                                
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF (ie == 4) THEN  			        
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF (ie == 5) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF (ie == 6) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF (ie == 7) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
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

    INTEGER :: ie, i, ii, shift

    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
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
                IF(face(1) == -1) THEN   ! Entire Xmin face
                   IF(ie == 1) THEN                                                     
                     Lu_diag(shift+iloc(1:nloc))  =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN 
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN  
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 4) THEN                           
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 7) THEN
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   END IF
                   ! ************* Xmax *********************** !
                ELSE IF( face(1) == 1) THEN ! ENTIRE Xmax face
                   IF(ie == 1) THEN                                                     
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 2) THEN 
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 3) THEN  
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)  !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 4) THEN                           
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 5) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 6) THEN
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1)!!  1.0_pr!!  du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   ELSE IF (ie == 7) THEN
                      Lu_diag(shift+iloc(1:nloc)) =du(iloc(1:nloc),1) !!D BC: 1.0_pr // N BC: du(iloc(1:nloc),1)
                   END IF
                   ! ************* Ymin *********************** !
                   ELSE IF( face(2) == -1 ) THEN   ! Entire Ymin face
                     IF(ie == 1) THEN                                                     
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr 
                      ELSE IF (ie == 2) THEN 
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr 
                      ELSE IF (ie == 3) THEN  
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr 
                      ELSE IF (ie == 4) THEN                           
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr 
                      ELSE IF (ie == 5) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                      ELSE IF (ie == 7) THEN
                         Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                      END IF
                      ! ************* Ymax *********************** !
                   ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                      IF(ie == 1) THEN                                                     
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)
                      ELSE IF (ie == 2) THEN 
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)
                      ELSE IF (ie == 3) THEN  
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)
                      ELSE IF (ie == 4) THEN                           
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2) 
                      ELSE IF (ie == 5) THEN
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)
                      ELSE IF (ie == 6) THEN
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)
                      ELSE IF (ie == 7) THEN
                         Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)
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
    REAL (pr), DIMENSION (nlocal) :: fun1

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
                IF( face(1) == -1) THEN   ! Entire Xmin face
                   IF(ie == 1) THEN           
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!1.0_pr!!1.0_pr
                   ELSE IF (ie == 2) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!1.0_pr
                   ELSE IF (ie == 3) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF (ie == 4) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!1.0_pr*Sc 
                   ELSE IF (ie == 5) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!*Sc !! 0.0_pr
                   ELSE IF (ie == 6) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!2.5_pr+1.0_pr*Sc*Sc/2.0_pr+gamma1*pi_inf1/(gamma1-1.0_pr)
                   ELSE IF (ie == 7) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
		! ************* Xmax *********************** !
                ELSE IF( face(1) == 1 ) THEN ! ENTIRE Xmax face
                   IF(ie == 1) THEN           
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 2) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 3) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF (ie == 4) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!1.0_pr*Sc 
                   ELSE IF (ie == 5) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !! 0.0_pr
                   ELSE IF (ie == 6) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 7) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
                   ! ************* Ymin *********************** !
!!fun1() = 0.5_pr*(TANH(100.0_pr*(x(iloc(1:nloc),1) + 0.5_pr)) - TANH(100.0_pr*(x(:,1) - 0.5_pr)))
                 

                ELSE IF( face(2) == -1 ) THEN   ! Entire Ymin face

                   fun1 = 0.0_pr
                   fun1(iloc(1:nloc)) = 0.5_pr*(TANH(10.0_pr*(x(iloc(1:nloc),1) + 0.5_pr)) - TANH(10.0_pr*(x(iloc(1:nloc),1) - 0.5_pr)))

                   IF(ie == 1) THEN           
                      rhs(shift+iloc(1:nloc)) = 1.0_pr + (1000.0_pr - 1.0_pr)*fun1(iloc(1:nloc))
                   ELSE IF (ie == 2) THEN 
                      rhs(shift+iloc(1:nloc)) = 1000.0_pr*fun1(iloc(1:nloc))
                   ELSE IF (ie == 3) THEN 
                      rhs(shift+iloc(1:nloc)) = 1.0_pr - 1.0_pr*fun1(iloc(1:nloc))
                   ELSE IF (ie == 4) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  
                   ELSE IF (ie == 5) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.5_pr*1000.0_pr*fun1(iloc(1:nloc))
                   ELSE IF (ie == 6) THEN              
                      rhs(shift+iloc(1:nloc)) = 1.0_pr/gamma2/(gamma2-1.0_pr)*(1.0_pr - fun1(iloc(1:nloc))) + ( 1.0_pr/gamma2/(gamma1-1.0_pr) + gamma1*pi_inf1/(gamma1 - 1.0_pr) &  
                                              + 1000.0_pr*0.5_pr**2/2.0_pr)*fun1(iloc(1:nloc))
                   ELSE IF (ie == 7) THEN              
                      rhs(shift+iloc(1:nloc)) = fun1(iloc(1:nloc))
                   END IF
                   ! ************* Ymax *********************** !
                ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                   IF(ie == 1) THEN           
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 2) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!1.0_pr
                   ELSE IF (ie == 3) THEN 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF (ie == 4) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  
                   ELSE IF (ie == 5) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 6) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF (ie == 7) THEN              
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!!1.0_pr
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
    REAL (pr), DIMENSION (dim*dim,nwlt,dim) :: duF, duB,d2uFX,d2uFY
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F  ! Flux terms
    REAL (pr), DIMENSION (ng,dim+1) :: v             ! velocity components + temp + alpha
    REAL (pr), DIMENSION (ng) :: p,pDum,muT,Tmp              ! pressures
    REAL (pr), DIMENSION (ng,n_integrated) :: S      ! Source terms
    REAL (pr), DIMENSION (ng) :: c                  ! User speed of sound
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(nwlt,dim+1) :: Fd

!!$    REAL (pr), DIMENSION (ng) :: muT_FavX,muT_FavY,muT_BavX,muT_BavY   !! Forwarded values
!!$    REAL (pr), DIMENSION(nwlt,dim) :: du_FXshifted_Cdiff, du_FYshifted_Cdiff, du_BXshifted_Cdiff, du_BYshifted_Cdiff
!!$
!!$    REAL (pr), DIMENSION (ng) :: muT_Xshifted,muT_Yshifted   !! Forwarded values
!!$    REAL (pr), DIMENSION(nwlt,dim) :: du_Xshifted_Bdiff, du_Yshifted_Bdiff,u_FXshifted,u_FYshifted,u_BXshifted,u_BYshifted
    
    REAL (pr), DIMENSION(nwlt,dim*dim) :: tau
    
    REAL (pr), DIMENSION(nwlt,dim+3) :: SRC_ST

    CALL get_all_local_h (h_arr)
    ! Setting up pressure from the general EOS function
    CALL user_eos (u_integrated, u_integrated, ne, ng, p, pDum,Tmp, c)
    
    
    muT(:) = u_integrated(:,n_var_alpha) + (1.0_pr - u(:,n_var_alpha))*mu21
    ! Finding the velocities and alpha
    v(:,1) = muT(:) !!u_integrated(:,n_var_alpha) !! alpha 
    
    DO i=1,dim 
       v(:,i+1) = u_integrated(:,n_var_vel(i))/u_integrated(:,n_var_den) ! u_i
    END DO

    !! CALCULATE the fluxed and source terms for surface tension
    SRC_ST(:,:) = 0.0_pr
    IF (ST_calc .EQ. 1) CALL Surface_Tension(v,SRC_ST)
    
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
          F(:,n_var_vel(i),j) = u_integrated(:,n_var_vel(i))*u_integrated(:,n_var_vel(j))/u_integrated(:,n_var_den)
       END DO
       F(:,n_var_vel(j),j) = F(:,n_var_vel(j),j) + p(:) !! add pressure term
       ! ENG. CONSERVATION EQUATION:
       F(:,n_var_eng,j) = (u_integrated(:,n_var_eng) + p(:) )*v(:,j+1)
       ! Quasi Conservative Level set advection equation
       F(:,n_var_alpha,j) = u_integrated(:,n_var_alpha)*v(:,j+1)

    END DO 
    !
    !-- Form right hand side of Navier-Stokes Equations' transport and Conduction terms
    !
    !! Transport flux for momentum and energy equations
    Fd(:,:) = 0.0_pr
    !!
    !! NS = 100 :High order FD
    !! NS = 11&10 :2nd order FV like formulation
    !!

    IF (NS == 100 .AND. dim .GE. 2) THEN

       !! Forward/Backward high order FD Transport terms
       CALL c_diff_fast(v(:,1:dim+1), duF(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 5, 10, dim+1, 1, dim+1)
       
       !! Downwind (Forward difference)
       tau(:,1) = 4.0_pr/3.0_pr*duF(2,:,1) - 2.0_pr/3.0_pr*duF(3,:,2) !! txx
       tau(:,4) = 4.0_pr/3.0_pr*duF(3,:,2) - 2.0_pr/3.0_pr*duF(2,:,1) !! tyy
       
       tau(:,2) = duF(3,:,1) + duF(2,:,2) !! txy
       tau(:,3) = tau(:,3) !! tyx

       !! Backward difference for tau terms
       CALL c_diff_fast(tau(:,dim*dim), duB(1:dim*dim,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 3, 10, dim*dim, 1, dim*dim)

       !! XY-mom terms: mu constant term
       Fd(:,1) = muT(:)*duB(1,:,1)  !! mu txx_x
       Fd(:,2) = muT(:)*duB(4,:,2)  !! mu tyy_y
       
       Fd(:,1) = Fd(:,1) + muT(:)*duB(2,:,2) !! mu txy_y
       Fd(:,2) = Fd(:,2) + muT(:)*duB(3,:,1) !! mu txy_x
       Fd(:,3) = Fd(:,1)*v(:,2) + Fd(:,2)*v(:,3) !! mu*u [t_xx_x + t_xy_y] + mu*v [t_yy_y + t_xy_x] 

       !! High order central differnce
       CALL c_diff_fast(v(:,1:dim+1), du(1:dim+1,:,1:dim),  d2u(1:dim+1,:,1:dim) , j_lev, ng,1, 10, dim+1, 1, dim+1)

       !! central tau terms
       tau(:,1) = 4.0_pr/3.0_pr*du(2,:,1) - 2.0_pr/3.0_pr*du(3,:,2) !! txx
       tau(:,4) = 4.0_pr/3.0_pr*du(3,:,2) - 2.0_pr/3.0_pr*du(2,:,1) !! tyy
       
       tau(:,2) = du(3,:,1) + du(2,:,2) !! txy
       tau(:,3) = tau(:,2) !! tyx

       !! High order central differnce for energy terms
       v(:,2) = v(:,2)*v(:,1)
       v(:,3) = v(:,3)*v(:,1)
       CALL c_diff_fast(v(:,1:dim+1), du(1:dim+1,:,1:dim),  d2u(1:dim+1,:,1:dim) , j_lev, ng,1, 10, dim+1, 1, dim+1)

       !! XY-mom terms: tau constant
       Fd(:,1) = Fd(:,1) + tau(:,1)*du(1,:,1)  !! txx mu_x
       Fd(:,2) = Fd(:,2) + tau(:,4)*du(1,:,2)  !! tyy mu_y
       Fd(:,3) = Fd(:,3) + tau(:,1)*du(2,:,1) + tau(:,4)*du(3,:,2)
       
       Fd(:,1) = Fd(:,1) + tau(:,2)*du(1,:,2)  !! txy mu_y
       Fd(:,2) = Fd(:,2) + tau(:,3)*du(1,:,1)  !! tyx mu_x
       Fd(:,3) = Fd(:,3) + tau(:,2)*du(3,:,1) + tau(:,3)*du(2,:,2)
       
       
!!$    ELSE IF (NS == 11 .AND. dim .GE. 2) THEN
!!$       
!!$       !! FORWARD-BACKWARD BIASED FORMULATION OF TRANSPORT TERMS
!!$       CALL c_diff_fast(v(:,1:dim+1), duF(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 4, 10, dim+1, 1, dim+1)
!!$       CALL c_diff_fast(v(:,1:dim+1), duB(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 2, 10, dim+1, 1, dim+1)
!!$
!!$       !! intermediate variables "pay attention how you pass the variables to c_diff_fast"
!!$       Fd(:,1) = duB(2,:,1)
!!$       Fd(:,2) = duB(3,:,1)
!!$       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
!!$
!!$       Fd(:,1) = duB(2,:,2)
!!$       Fd(:,2) = duB(3,:,2)
!!$       CALL c_diff_fast(Fd(:,1:dim), d2uFY(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim) 
!!$
!!$       du_Xshifted_Bdiff(:,2) = duB(3,:,2) + d2uFY(2,:,1)*h_arr(1,:)  !! d(dv/dy)_B)/dx at (i+1,j)
!!$       du_Yshifted_Bdiff(:,2) = duB(3,:,1) + d2uFX(2,:,2)*h_arr(2,:)  !! d(dv/dx)_B)/dy at (i,j+1)
!!$
!!$       du_Xshifted_Bdiff(:,1) = duB(2,:,2) + d2uFY(1,:,1)*h_arr(1,:)  !! d(du/dy)_B)/dx at (i+1,j)
!!$       du_Yshifted_Bdiff(:,1) = duB(2,:,1) + d2uFX(1,:,2)*h_arr(2,:)  !! d(du/dx)_B)/dy at (i,j+1)
!!$
!!$       !!$ Shift velocities for energy terms
!!$       u_FXshifted(:,1) = v(:,2) + duF(2,:,1)*h_arr(1,:)
!!$       u_FXshifted(:,2) = v(:,3) + duF(3,:,1)*h_arr(1,:)
!!$       u_FYshifted(:,1) = v(:,2) + duF(2,:,2)*h_arr(2,:)
!!$       u_FYshifted(:,2) = v(:,3) + duF(3,:,2)*h_arr(2,:)
!!$       !! Shift alpha for transport terms ( physical viscosity)
!!$       muT_Xshifted(:) = muT(:) + h_arr(1,:)*duF(1,:,1)
!!$       muT_Yshifted(:) = muT(:) + h_arr(2,:)*duF(1,:,2)
!!$
!!$       !!Momentum & Energy
!!$       !! X-momentum Diagonal terms
!!$       Fd(:,1) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(2,:,1)*muT_Xshifted(:) - duB(2,:,1)*muT(:)) - 2.0_pr*(du_Xshifted_Bdiff(:,2)*muT_Xshifted(:) - duB(3,:,2)*muT(:)))/h_arr(1,:) 
!!$       !! Energy Diagonal
!!$       Fd(:,3) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(2,:,1)*u_FXshifted(:,1)*muT_Xshifted(:) - duB(2,:,1)*v(:,2)*muT(:)) &
!!$                                 - 2.0_pr*(du_Xshifted_Bdiff(:,2)*u_FXshifted(:,1)*muT_Xshifted(:) - duB(3,:,2)*v(:,2)*muT(:)))/h_arr(1,:) 
!!$       
!!$       !! Y-momentum Diagonal terms
!!$       Fd(:,2) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(3,:,2)*muT_Yshifted(:) - duB(3,:,2)*muT(:)) - 2.0_pr*(du_Yshifted_Bdiff(:,1)*muT_Yshifted(:) - duB(2,:,1)*muT(:)))/h_arr(2,:)  
!!$       !! Energy Diagonal
!!$       Fd(:,3) = Fd(:,3) + 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(3,:,2)*u_FYshifted(:,2)*muT_Yshifted(:) - duB(3,:,2)*v(:,3)*muT(:)) &
!!$                                           - 2.0_pr*(du_Yshifted_Bdiff(:,1)*u_FYshifted(:,2)*muT_Yshifted(:) - duB(2,:,1)*v(:,3)*muT(:)))/h_arr(2,:) 
!!$
!!$       !! X-momentum off-Diagonal terms
!!$       Fd(:,1) = Fd(:,1) + 1.0_pr/Re*(duF(2,:,2)*muT_Yshifted(:) - duB(2,:,2)*muT(:) + du_Yshifted_Bdiff(:,2)*muT_Yshifted(:) - duB(3,:,1)*muT(:))/h_arr(2,:)
!!$       !! Energy off-Diagonal
!!$       Fd(:,3) = Fd(:,3) + 1.0_pr/Re*(duF(2,:,2)*u_FYshifted(:,1)*muT_Yshifted(:) - duB(2,:,2)*v(:,2)*muT(:) & 
!!$                                    + du_Yshifted_Bdiff(:,2)*u_FYshifted(:,1)*muT_Yshifted(:) - duB(3,:,1)*v(:,2)*muT(:))/h_arr(2,:)
!!$       
!!$       !! Y-momentum off-Diagonal terms
!!$       Fd(:,2) = Fd(:,2) + 1.0_pr/Re*(du_Xshifted_Bdiff(:,1)*muT_Xshifted(:) - duB(2,:,2)*muT(:) + duF(3,:,1)*muT_Xshifted(:) - duB(3,:,1)*muT(:))/h_arr(1,:)
!!$       !! Energy off-diagonal
!!$       Fd(:,3) = Fd(:,3) + 1.0_pr/Re*(du_Xshifted_Bdiff(:,1)*u_FXshifted(:,2)*muT_Xshifted(:) - duB(2,:,2)*v(:,3)*muT(:) & 
!!$                                    + duF(3,:,1)*u_FXshifted(:,2)*muT_Xshifted(:) - duB(3,:,1)*v(:,3)*muT(:))/h_arr(1,:)
!!$       
!!$ 
!!$    ELSE IF (NS .EQ. 10 .AND. dim .GE. 2) THEN
!!$       
!!$
!!$       !! Calculate central differnce
!!$       CALL c_diff_fast(v(:,1:dim+1), du(1:dim+1,:,1:dim),  d2u(1:dim+1,:,1:dim) , j_lev, ng, meth, 10, dim+1, 1, dim+1)
!!$    
!!$       !! Central flux based Transport terms (Finite volume like)
!!$       CALL c_diff_fast(v(:,1:dim+1), duF(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 4, 10, dim+1, 1, dim+1)
!!$       CALL c_diff_fast(v(:,1:dim+1), duB(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 2, 10, dim+1, 1, dim+1)
!!$
!!$       !! intermediate variables "pay attention how you pass the variables to c_diff_fast"
!!$
!!$       !!$ Backward-Forward Y-direction shifting and averaging
!!$       Fd(:,1) = du(2,:,1)
!!$       Fd(:,2) = du(3,:,1)
!!$       !! FORWARD
!!$       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
!!$       du_FYshifted_Cdiff(:,1) = du(2,:,1) + d2uFX(1,:,2)*h_arr(2,:)/2.0_pr
!!$       du_FYshifted_Cdiff(:,2) = du(3,:,1) + d2uFX(2,:,2)*h_arr(2,:)/2.0_pr
!!$       !! BACKWARD
!!$       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 2, 10, dim, 1, dim)
!!$       du_BYshifted_Cdiff(:,1) = du(2,:,1) - d2uFX(1,:,2)*h_arr(2,:)/2.0_pr
!!$       du_BYshifted_Cdiff(:,2) = du(3,:,1) - d2uFX(2,:,2)*h_arr(2,:)/2.0_pr
!!$       
!!$       !!$ Backward-Forward X-direction shifting and averaging
!!$       Fd(:,1) = du(2,:,2)
!!$       Fd(:,2) = du(3,:,2)
!!$       !! FORWARD
!!$       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
!!$       du_FXshifted_Cdiff(:,1) = du(2,:,2) + d2uFX(1,:,1)*h_arr(1,:)/2.0_pr
!!$       du_FXshifted_Cdiff(:,2) = du(3,:,2) + d2uFX(2,:,1)*h_arr(1,:)/2.0_pr
!!$       !! BACKWARD
!!$       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 2, 10, dim, 1, dim)
!!$       du_BXshifted_Cdiff(:,1) = du(2,:,2) - d2uFX(1,:,1)*h_arr(1,:)/2.0_pr
!!$       du_BXshifted_Cdiff(:,2) = du(3,:,2) - d2uFX(2,:,1)*h_arr(1,:)/2.0_pr
!!$
!!$       !!$ Shift velocities for energy terms
!!$       u_FXshifted(:,1) = v(:,2) + duF(2,:,1)*h_arr(1,:)/2.0_pr
!!$       u_FXshifted(:,2) = v(:,3) + duF(3,:,1)*h_arr(1,:)/2.0_pr
!!$       u_FYshifted(:,1) = v(:,2) + duF(2,:,2)*h_arr(2,:)/2.0_pr
!!$       u_FYshifted(:,2) = v(:,3) + duF(3,:,2)*h_arr(2,:)/2.0_pr
!!$
!!$       u_BXshifted(:,1) = v(:,2) - duB(2,:,1)*h_arr(1,:)/2.0_pr
!!$       u_BXshifted(:,2) = v(:,3) - duB(3,:,1)*h_arr(1,:)/2.0_pr
!!$       u_BYshifted(:,1) = v(:,2) - duB(2,:,2)*h_arr(2,:)/2.0_pr
!!$       u_BYshifted(:,2) = v(:,3) - duB(3,:,2)*h_arr(2,:)/2.0_pr
!!$
!!$       !! Shift and average alpha for transport terms ( physical viscosity)
!!$       muT_FavX(:) = muT(:) + h_arr(1,:)*duF(1,:,1)/2.0_pr*(1.0_pr - mu21)
!!$       muT_FavY(:) = muT(:) + h_arr(2,:)*duF(1,:,2)/2.0_pr*(1.0_pr - mu21)
!!$
!!$       muT_BavX(:) = muT(:) - h_arr(1,:)*duB(1,:,1)/2.0_pr*(1.0_pr - mu21)
!!$       muT_BavY(:) = muT(:) - h_arr(2,:)*duB(1,:,2)/2.0_pr*(1.0_pr - mu21)
!!$
!!$       !! X-momentum Diagonal terms
!!$       Fd(:,1) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(2,:,1)*muT_FavX(:) - duB(2,:,1)*muT_BavX(:))  - &
!!$                                   2.0_pr*(du_FXshifted_Cdiff(:,2)*muT_FavX(:) - du_BXshifted_Cdiff(:,2)*muT_BavX(:)))/h_arr(1,:)
!!$
!!$       Fd(:,3) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(2,:,1)*muT_FavX(:)*u_FXshifted(:,1)  - duB(2,:,1)*muT_BavX(:)*u_BXshifted(:,1))  - &
!!$                                   2.0_pr*(du_FXshifted_Cdiff(:,2)*muT_FavX(:)*u_FXshifted(:,1) - du_BXshifted_Cdiff(:,2)*muT_BavX(:)*u_BXshifted(:,1)))/h_arr(1,:)
!!$
!!$       !! Y-momentum Diagonal terms
!!$       Fd(:,2) = 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(3,:,2)*muT_FavY(:) - duB(3,:,2)*muT_BavY(:))  - &
!!$                                   2.0_pr*(du_FYshifted_Cdiff(:,1)*muT_FavY(:) - du_BYshifted_Cdiff(:,1)*muT_BavY(:)))/h_arr(2,:)
!!$       
!!$       Fd(:,3) = Fd(:,3) + 1.0_pr/3.0_pr/Re*(4.0_pr*(duF(3,:,2)*muT_FavY(:)*u_FXshifted(:,2) - duB(3,:,2)*muT_BavY(:)*u_BXshifted(:,2))  - &
!!$                                   2.0_pr*(du_FYshifted_Cdiff(:,1)*muT_FavY(:)*u_FXshifted(:,2) - du_BYshifted_Cdiff(:,1)*muT_BavY(:)*u_BXshifted(:,2)))/h_arr(2,:)
!!$
!!$       !! Off-diagonal terms X-momentum terms
!!$       Fd(:,1) =  Fd(:,1) + 1.0_pr/Re*(muT_FavY(:)*du_FYshifted_Cdiff(:,2) - muT_BavY(:)*du_BYshifted_Cdiff(:,2) + & 
!!$                                       muT_FavY(:)*duF(2,:,2) - muT_BavY(:)*duB(2,:,2))/h_arr(2,:)
!!$       
!!$       Fd(:,3) = Fd(:,3) + 1.0_pr/Re*(muT_FavY(:)*du_FYshifted_Cdiff(:,2)*u_FYshifted(:,1) - muT_BavY(:)*du_BYshifted_Cdiff(:,2)*u_BYshifted(:,1) + & 
!!$                                      muT_FavY(:)*duF(2,:,2)*u_FYshifted(:,1) - muT_BavY(:)*duB(2,:,2)*u_BYshifted(:,1))/h_arr(2,:)
!!$       !! Off-diagonal terms Y-momentum terms
!!$       Fd(:,2) = Fd(:,2) + 1.0_pr/Re*(muT_FavX(:)*du_FXshifted_Cdiff(:,1) - muT_BavX(:)*du_BXshifted_Cdiff(:,1) + & 
!!$                                      muT_FavX(:)*duF(3,:,1) - muT_BavX(:)*duB(3,:,1))/h_arr(1,:)
!!$
!!$       Fd(:,3) = Fd(:,3) + 1.0_pr/Re*(muT_FavX(:)*du_FXshifted_Cdiff(:,1)*u_FXshifted(:,2) - muT_BavX(:)*du_BXshifted_Cdiff(:,1)*u_BXshifted(:,2) + & 
!!$                                      muT_FavX(:)*duF(3,:,1)*u_FXshifted(:,2) - muT_BavX(:)*duB(3,:,1)*u_BXshifted(:,2))/h_arr(1,:) 
!!$       


    END IF
   

    ! Set the source terms equal to zero
    S(:,:) = 0.0_pr
    S(:,n_var_vel(1:dim)) = Fd(:,1:dim)/Re + SRC_ST(:,1:2)
    S(:,n_var_eng) = Fd(:,dim+1)/Re + SRC_ST(:,3)

    DO j=1,dim
       S(:,n_var_alpha)  =  S(:,n_var_alpha) + u_integrated(:,n_var_alpha)*du(j+1,:,j)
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
       CALL hyper_pre_process (u_integrated,ng,n_integrated,c)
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
    call input_real ('cv21',cv21,'stop','cv21: ratio of the phases density')
    call input_real ('q_T1',q_T1,'stop','q_T1: EOS parameter')
    call input_real ('q_T2',q_T2,'stop','q_T2: EOS parameter')
    call input_real ('mu21',mu21,'stop','mu21: mu2/mu1')
    call input_integer ('problem_ID',problem_ID,'stop','Problem ID number')
    call input_integer ('STEEPEN_flag',STEEPEN_flag,'stop','flag for steepening')
    call input_integer ('NS',NS,'stop','flag for NS equations')
    call input_integer ('he_cond',he_cond,'stop','flag to use heat conduction or not')
    call input_integer ('ST_calc',ST_calc,'stop','calculate surface tension in calculation or not')
    call input_real('steepen_iter',steepen_iter,'stop','Steepening Iteration')
    call input_real('steepen_CFL',steepen_CFL,'stop','Steepening CFL')
    call input_real ('Re',Re,'stop',' Re: Reynolds number')
    call input_real ('Pra',Pra,'stop', ' Pra: Prandtle number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt number')
    call input_real ('m_visc',m_visc,'stop','power law for visc')
!!$    call input_real ('xL',xL,'stop',' xL: left boundary for heat addition')
 !   call input_real ('xR',xR,'stop',' xR: right boundary for heat addition')
!!$    call input_real ('delta',delta,'stop',' delta: width of initial shock')
!!$    call input_real ('radius',radius,'stop',' radius: Where initial discontinuity lies')
!!$    call input_real ('pi_inf',pi_inf,'stop',' pi_inf: for stiffend-gas eos')
  END SUBROUTINE user_read_input

  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    REAL (pr), DIMENSION (nwlt) :: p,pDum,c,Tmp,alpha
    REAL (pr) :: alpha_w

    CALL user_eos(u,u,n_integrated,nwlt,p,pDum,Tmp,c)

    !! debugging
!!$    alpha =   u(:,n_var_alpha)
!!$
!!$    alpha_w = 0.1_pr
!!$    p = alpha**alpha_w/(alpha**alpha_w + (1.0_pr-alpha)**alpha_w)


   u(:,n_var_pressure) = p(:)
   u(:,n_var_temp) = 0.0_pr!!Tmp(:)!!(u(:,n_var_temp) - g_pi_inf(:))/(u(:,n_var_den1)/(gamma1 - 1.0_pr) + (pi_inf2+1.0_pr)*(1.0_pr-alpha(:))/(gamma2 - 1.0_pr))  
   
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
    REAL (pr), DIMENSION (nwlt) :: p,pDum,Tmp

    use_default = .FALSE.

    floor = 1e-12_pr
    cfl_out = floor

    CALL user_eos (u, u, n_integrated, nwlt, p, pDum, Tmp,c)
    
    CALL get_all_local_h (h_arr)

    cSum = 0.0_pr
    DO i=1,dim
       cSum = cSum + MAXVAL( (ABS(u(:,n_var_vel(i))/u(:,1)) + c) *dt/h_arr(i,:) )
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
    REAL (pr), DIMENSION (nwlt) :: p, pDum,Tmp

    CALL user_eos (u, u, neq, nwlt, p, pDum,Tmp, user_sound_speed)

  END FUNCTION user_sound_speed

SUBROUTINE user_eos (u_prev, u, neq, nwlt, p_prev, p, Tmp, c_sound)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nwlt, neq
  REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u_prev, u
  REAL (pr), DIMENSION (nwlt) :: Paiq,gamma, g_pi_inf
  REAL (pr), DIMENSION (nwlt), INTENT(OUT) :: p_prev, p, c_sound,Tmp
     
  !! find the alpha
  !!alpha = u_prev(:,n_var_alpha)
  !!rho = u_prev(:,n_var_den1) + u_prev(:,n_var_den2)
  
  !! find the gamma and gamma*pi_inf
  gamma(:) = u_prev(:,n_var_alpha)/(gamma1 - 1.0_pr) + (1.0_pr - u_prev(:,n_var_alpha))/(gamma2 - 1.0_pr) !! actually :: 1/(gamma-1)

  g_pi_inf(:) = u_prev(:,n_var_alpha)*gamma1*pi_inf1/(gamma1 - 1.0_pr) 
  g_pi_inf(:) = g_pi_inf(:) + (1.0_pr - u_prev(:,n_var_alpha))*gamma2*pi_inf2/(gamma2 - 1.0_pr) !! actually :: gamma*pi/(gamma-1)

  !!$ q term
  Paiq(:) = u_prev(:,n_var_den1)*q_T1 + u_prev(:,n_var_den2)*q_T2

  p_prev(:) = u_prev(:,n_var_eng) - 0.5_pr*SUM(u_prev(:,n_var_vel(1:dim))*u_prev(:,n_var_vel(1:dim)),DIM=2)/u_prev(:,n_var_den)
  p_prev(:) = (p_prev(:) - g_pi_inf(:) - Paiq(:))/gamma(:)
  
  !!$ BIG PI term
  Paiq(:) = u_prev(:,n_var_alpha)*pi_inf1 +  (1.0_pr - u_prev(:,n_var_alpha))*pi_inf2 
  
  Tmp(:) = p_prev(:)*gamma(:) + g_pi_inf(:) - Paiq(:)
  !!$ Cv term 
  Paiq(:) = u_prev(:,n_var_den1) + u_prev(:,n_var_den2)*cv21
  
  !!$ Finally find temperature using:
  Tmp(:) = Tmp(:)*(gamma1 - 1.0_pr)/Paiq(:)
  
!!$    ! Pressure prime term for stiffened gas should be same because gamma and pi_inf are constants for single phase
!!$    p(:) = (gamma-1.0_pr)*( u(:,n_var_eng) - SUM(u_prev(:,n_var_vel(1:dim))*u(:,n_var_vel(1:dim)),DIM=2)/u_prev(:,1) &
!!$                                + 0.5_pr*SUM(u_prev(:,n_var_vel(1:dim))**2,DIM=2)/u_prev(:,1)**2*u(:,1) ) ! pressure prime
  p(:) =  gamma(:)!!

  ! Calculate sound speed for ideal gas
  c_sound = SQRT( (p_prev*(1.0_pr/gamma+1.0_pr)+g_pi_inf/gamma)/u_prev(:,n_var_den))
  
END SUBROUTINE user_eos

SUBROUTINE  user_pre_process
  IMPLICIT NONE
  
END SUBROUTINE user_pre_process

SUBROUTINE  user_post_process
  IMPLICIT NONE
  
END SUBROUTINE user_post_process

!! *** SURFACE TENSION *** !!
SUBROUTINE Surface_Tension(u_ST,SRC) 
  USE precision
    USE sizes
    USE pde
    IMPLICIT NONE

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
    !!REAL (pr), DIMENSION(nwlt,dim+2), INTENT(OUT) :: FLX !! flux  terms for x-y momentum and energy
    REAL (pr), DIMENSION(nwlt,dim+1), INTENT(OUT) :: SRC !! source terms for x-y momentum and energy
    REAL (pr), DIMENSION(nwlt,dim+1), INTENT(IN) :: u_ST
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    !!** for new surface tension
    REAL (pr), DIMENSION(nwlt,dim) :: dpsiF,dpsiB,magkappaX,magkappaY,dpsiC
    REAL (pr), DIMENSION(dim,nwlt,dim) :: d2psiF,d2psiB
    REAL (pr), DIMENSION(nwlt) :: dpsiFXshifted,dpsiBXshifted,dpsiBYshifted,dpsiFYshifted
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
!!$    CALL c_diff_fast(psi, dpsi_c(:,:), ddu(:,:), j_lev, nwlt, 1, 10, 1, 1, 1)   
!!$    
!!$    !! Find derivative of alpha based on Psi terms
!!$    factor_c(:) = 1.0_pr/alpha_w*( alpha(:)*(1.0_pr- alpha(:)))**(1.0_pr-alpha_w)*( alpha(:)**alpha_w + (1.0_pr-alpha(:))**alpha_w )**2 
!!$
!!$
!!$    alpha_x(:)=dpsi_c(:,1)!*factor_c(:)
!!$    alpha_y(:)=dpsi_c(:,2)!*factor_c(:)
!!$    
!!$    nx(:) = alpha_x/(sqrt(alpha_x*alpha_x + alpha_y*alpha_y ) + meps )
!!$    ny(:) = alpha_y/(sqrt(alpha_x*alpha_x + alpha_y*alpha_y ) + meps )
!!$    
!!$    CALL c_diff_fast(nx, nxx(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1)  
!!$    CALL c_diff_fast(ny, nyy(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1)  
!!$    
!!$    kappa(:) =  nxx(:,1) + nyy(:,2)
!!$    kappa = -1.0_pr*kappa


!!$ filter kappa --> makes zero 
!!$    DO i=1,nwlt
!!$       IF(alpha(i)*(1.0_pr - alpha(i)) < 0.001_pr) THEN          
!!$          kappa(i) = 0.0_pr  
!!$       END IF
!!$    END DO

    !!$ if factor_c != 1 then we are using psi otherwise it is phi
    !!$ get back to alpha

!!****************************** START of NEW SURFACE TENSION
    CALL c_diff_fast(psi, dpsiF, ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)  
    CALL c_diff_fast(psi, dpsiB, ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)
    CALL c_diff_fast(psi, dpsiC, ddu(:,:), j_lev, nwlt, 0, 10, 1, 1, 1)

    CALL c_diff_fast(dpsiC, d2psiF, ddu(:,:), j_lev, nwlt, 4, 10, 2, 1, 2)  
    CALL c_diff_fast(dpsiC, d2psiB, ddu(:,:), j_lev, nwlt, 2, 10, 2, 1, 2)
    
    dpsiFXshifted(:) = dpsiC(:,2) + d2psiF(2,:,1)*h_arr(1,:)/2.0_pr
    dpsiBXshifted(:) = dpsiC(:,2) - d2psiB(2,:,1)*h_arr(1,:)/2.0_pr
    dpsiFYshifted(:) = dpsiC(:,1) + d2psiF(1,:,2)*h_arr(2,:)/2.0_pr
    dpsiBYshifted(:) = dpsiC(:,1) - d2psiB(1,:,2)*h_arr(2,:)/2.0_pr

    magkappaX(:,1) = SQRT(dpsiF(:,1)**2 + dpsiFXshifted(:)**2) + meps !! forward  ||Dalpha||_i+1/2
    magkappaX(:,2) = SQRT(dpsiB(:,1)**2 + dpsiBXshifted(:)**2) + meps !! backward ||Dalpha||_i-1/2    
    magkappaY(:,1) = SQRT(dpsiF(:,2)**2 + dpsiFYshifted(:)**2) + meps !! forward  ||Dalpha||_j+1/2
    magkappaY(:,2) = SQRT(dpsiB(:,2)**2 + dpsiBYshifted(:)**2) + meps !! backward ||Dalpha||_j-1/2

    kappa =         ( dpsiF(:,1)/magkappaX(:,1) - dpsiB(:,1)/magkappaX(:,2) )/h_arr(1,:)
    kappa = kappa + ( dpsiF(:,2)/magkappaY(:,1) - dpsiB(:,2)/magkappaY(:,2) )/h_arr(2,:)
    
    kappa = -1.0_pr*kappa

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

!! Laplace based filtering for the kappa term 
!!$    CALL get_all_local_h (h_arr)
!!$    alpha(:)   = alpha(:)*(1.0_pr - alpha(:))
!!$
!!$ !!$ Capping the interpolated values!!
!!$    alpha = MAX(alpha,0.0_pr)
!!$    alpha = MIN(alpha,0.25_pr)
!!$
!!$
!!$    !!$ filter alpha first
!!$    Filt_kappa = kappa
!!$    Filt_kappa = Filt_kappa*alpha
!!$
!!$    CALL c_diff_fast(alpha, dalphac, ddalphac,j_lev, nwlt, 0, 01, 1, 1, 1)
!!$    !!alpha = (1.0_pr + 0.001_pr)*alpha + 0.001_pr*(ddalphac(:,1)*h_arr(1,:)**2 + ddalphac(:,2)*h_arr(:,2)**2)
!!$    alpha = 5.0_pr*alpha + ddalphac(:,1)*h_arr(1,:)**2 + ddalphac(:,2)*h_arr(:,2)**2
!!$    alpha = MAX(alpha,0.0_pr)
!!$    alpha = MIN(alpha,0.25_pr)
!!$
!!$    DO i=1,1
!!$
!!$       Filt_kappa = Filt_kappa*alpha
!!$       CALL c_diff_fast(Filt_kappa, dkappaF, ddu(:,:),j_lev, nwlt, 0, 01, 1, 1, 1)
!!$       kappa = 5.0_pr*Filt_kappa(:) + ddu(:,1)*h_arr(1,:)**2 + ddu(:,2)*h_arr(1,:)**2
!!$
!!$       kappa = (1.0_pr + 0.006_pr)*Filt_kappa(:) + 0.006_pr*(ddu(:,1)*h_arr(1,:)**2 + ddu(:,2)*h_arr(2,:)**2)
!!$
!!$       Filt_kappa(:) = kappa(:)/(alpha + meps)
!!$
!!$    END DO

    !!$ Debugging
!!$    u(:,n_var_temp) = ddu(:,1)
    
!!$    Filt_kappa = Filt_kappa/(alpha + meps)


    
!!$ filter kappa --> makes zero 
!!$    DO i=1,nwlt
!!$       IF(alpha(i) < 0.005_pr) THEN          
!!$          kappa(i) = 0.0_pr  
!!$       END IF
!!$    END DO
!!$    
!!$ ***** WRITING KAPPA ****** !!$
    !! *** debugging *** !!
    !u(:,n_var_temp) = kappa(:)
!!$************************************
    

    CALL c_diff_fast(psi, dpsi_c(:,:), ddu(:,:), j_lev, nwlt, 0, 10, 1, 1, 1)   
    !! DAN's method to calcualte the source terms
    !!FLX(:,:) = 0.0_pr
    SRC(:,1) = kappa*dpsi_c(:,1)/Sc
    SRC(:,2) = kappa*dpsi_c(:,2)/Sc
    SRC(:,3) = kappa*(dpsi_c(:,1)*u_ST(:,2)+dpsi_c(:,2)*u_ST(:,3))/Sc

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

    ! Calculate the normal vector
    normal = normal_vector(alpha)

alpha_0=alpha
rho1_0=rho1
rho2_0=rho2
       
    ! Steepen rho and alpha
    
    CALL get_all_local_h (h_arr)
    DO i=1,steepen_iter
       
       
       
       
       
       ! Calculate the flux for rho and alpha
       F = steepen_flux(alpha,rho1,rho2,normal)
       
       ! Calculate H
       H = tanh((alpha*(1.0_pr-alpha)/1E-4)**2);

       ! Calculate dt based on the CFL
       dtt = steepen_dt(steepen_CFL)
       
       ! Calculate RHS
       rhs(:,:) = 0.0_pr

!     

       alpha = alpha - dtt*F(1,:)
       rho1  = rho1  + dtt*F(2,:)
       rho2  = rho2  + dtt*F(3,:)
!       

       Rmom1 = dtt*(F(2,:) + F(3,:))*vel(:,1)
       Rmom2 = dtt*(F(2,:) + F(3,:))*vel(:,2)
       Reng  = 0.5_pr*(vel(:,1)**2 + vel(:,2)**2)*dtt*(F(2,:) + F(3,:))
       Reng  = Reng - p*(1.0_pr/(gamma2 - 1.0_pr) - 1.0_pr/(gamma1 - 1.0_pr) + gamma2*pi_inf2/(gamma2 - 1.0_pr) - gamma1*pi_inf1/(gamma1 - 1.0_pr))*dtt*F(1,:)
       
       
      

    END DO
    
    
    
!!$    DO i=1,2 
!!$      Loss_alpha=SUM(alpha_0(:)- alpha(:))
!!$      Loss_rho1 =SUM(rho1_0(:) - rho1(:))
!!$      Loss_rho2 =SUM(rho2_0(:) - rho2(:))
!!$      CALL parallel_global_sum( REAL=Loss_alpha)
!!$      CALL parallel_global_sum( REAL=Loss_rho1)
!!$      CALL parallel_global_sum( REAL=Loss_rho2)
!!$
!!$      dS=SUM((h_arr(1,:)*h_arr(2,:)*alpha*(1.0_pr-alpha)))
!!$      CALL parallel_global_sum( REAL=dS)
!!$      alpha = alpha + Loss_alpha*(alpha*(1.0_pr-alpha))*h_arr(1,:)*h_arr(2,:)/dS
!!$      rho1 = rho1 + Loss_rho1*(alpha*(1.0_pr-alpha))*h_arr(1,:)*h_arr(2,:)/dS
!!$      rho2 = rho2 + Loss_rho2*(alpha*(1.0_pr-alpha))*h_arr(1,:)*h_arr(2,:)/dS
!!$
!!$   END DO

    
!        alpha = MIN(alpha,1.0_pr)
!    alpha = MAX(alpha,0.0_pr)
!   DO i=1,2 
!    
!       Loss_alpha=SUM(alpha_0) - SUM(alpha)
!       Loss_rho1=SUM(rho1_0) - SUM(rho1)
!      Loss_rho2=SUM(rho2_0) - SUM(rho2)
!  dS=SUM((h_arr(1,:)*h_arr(2,:)*alpha*(1.0-alpha)))
!alpha = alpha + loss_alpha*(alpha*(1.0-alpha))*h_arr(1,:)*h_arr(2,:)/dS
! rho1 = rho1 + Loss_rho1*(alpha*(1.0-alpha))*h_arr(1,:)*h_arr(2,:)/dS
! rho2 = rho2 + Loss_rho2*(alpha*(1.0-alpha))*h_arr(1,:)*h_arr(2,:)/dS
!end Do

!    ! Condition alpha so that 0 <= alpha <= 1
    alpha = MIN(alpha,1.0_pr)
    alpha = MAX(alpha,0.0_pr)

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
    

!! NEW method to steepen Mohamad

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
 !   INTEGER, PARAMETER :: meth=0
!    REAL (pr), PARAMETER :: c_eps=0.5_pr
!    REAL (pr), DIMENSION (3,nwlt,dim) :: du, d2u, du_for, du_back,duu, d2uu,du_R,du_L,d3u,d4u
!    REAL (pr), DIMENSION (3,nwlt,dim) ::dux_back,dux_for,duy_back,duy_for
!    REAL (pr), DIMENSION (nwlt,3) :: F  ! Flux terms
!    REAL (pr), DIMENSION (nwlt) :: c    ! User speed of sound
!    REAL (pr), DIMENSION (nwlt) :: alpha, rho1,rho2,dudy_Rx,dudy_Lx,dudx_Ry,dudx_Ly,Norm_RX,Norm_LX,Norm_Ry,Norm_Ly

!    REAL (pr), DIMENSION (nwlt) :: nxf_RX,nyf_RX,nxf_LX,nyf_LX,nxf_RY,nyf_RY,nxf_LY,nyf_LY
!    REAL (pr), DIMENSION (2,nwlt) :: drho_dy_Rx,drho_dy_Lx,drho_dx_Ry,drho_dx_Ly

    REAL (pr), DIMENSION (nwlt,dim) :: normal
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!new variables
REAL (pr), PARAMETER ::  c_eps=0.5_pr*sqrt(2.0_pr), meps=1E-16,lpsi = 1
!REAL (pr) :: alpha_w,alpha_shift_R, alpha_shift_L,alpha_R,alpha_L,FR,FL,Fc_rho1,Fc_rho2,FD_rho1,FD_rho2,H,F_D,F_C,factor_c 
!REAL (pr), DIMENSION (nwlt) ::alpha, rho1,rho2, psi

REAL (pr) :: alpha_w  
 REAL (pr), DIMENSION (nwlt)  ::alpha, rho1,rho2 
 REAL (pr), DIMENSION (nwlt) :: psi
 REAL (pr), DIMENSION (nwlt,dim) ::  dpsi_c,dpsi_L,dpsi_R,ddu
REAL (pr), DIMENSION (nwlt,dim) ::  dalpha_c,drho1_c,drho2_c,dalpha2_c
REAL (pr), DIMENSION (nwlt,dim) ::  dalpha_L,drho1_L,drho2_L
REAL (pr), DIMENSION (nwlt,dim) ::  dalpha_R,drho1_R,drho2_R
REAL (pr), DIMENSION (nwlt,dim) ::  d2_psi_yc_xR,d2_psi_yc_xL,d2_psi_xc_yR,d2_psi_xc_yL
REAL (pr), DIMENSION (nwlt,dim) ::  d2_alpha_yc_xL,d2_alpha_yc_xR,d2_alpha_xc_yR,d2_alpha_xc_yL
REAL (pr), DIMENSION (nwlt,dim) ::  d2_rho1_yc_xR,d2_rho1_yc_xL,d2_rho1_xc_yR,d2_rho1_xc_yL
REAL (pr), DIMENSION (nwlt,dim) :: d2_rho2_yc_xR,d2_rho2_yc_xL,d2_rho2_xc_yR,d2_rho2_xc_yL
REAL (pr) ::alpha_im1,alpha_ip1,alpha_L,alpha_R,FL,FR,F_C
REAL (pr) :: factor_c,factor_L,factor_R, dpsi_yc_ip1,dpsi_yc_im1,alpha_xL,alpha_yL,alpha_xR,alpha_yR
REAL(pr)::dalpha_yc_ip1,dalpha_yc_im1,nyf_Lx,nxf_Lx,nyf_Rx,nxf_Rx
REAL (pr), DIMENSION (nwlt):: nxc,nyc
REAL(pr):: mgradalphaR,mgradalphaL,F_D,flux_alpha_x,eps,flux_alpha_y
REAL(pr):: alpha_jm1,alpha_jp1,dpsi_xc_jp1,dpsi_xc_jm1,dalpha_xc_jp1,dalpha_xc_jm1
REAL(pr):: nxf_Ry,nyf_Ry,nxf_Ly,nyf_Ly
REAL(pr)::drho1_yc_ip1,drho1_yc_im1,drho1_xc_jp1,drho1_xc_jm1,fDxR_rho1,fDxL_rho1,fDyR_rho1,fDyL_rho1
REAL(pr):: FD_rho1,FC_rho1,H
REAL(pr):: drho2_yc_ip1,drho2_yc_im1,drho2_xc_jp1,drho2_xc_jm1,fDxR_rho2, fDxL_rho2,fDyR_rho2,fDyL_rho2,FD_rho2,FC_rho2
  
alpha_w =0.1_pr
alpha = MIN(alpha,1.0_pr)
alpha = MAX(alpha,0.0_pr)
psi= abs(alpha**alpha_w/(alpha**alpha_w + (1.0_pr-alpha)**alpha_w )+meps)
psi = MAX(psi,0.0_pr)
!!u(:,n_var_temp)=psi
     
     CALL c_diff_fast(psi, dpsi_c(:,:), ddu(:,:), j_lev, nwlt, 0, 10, 1, 1, 1) 
     CALL c_diff_fast(psi, dpsi_L(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1) 
     CALL c_diff_fast(psi, dpsi_R(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1) 
     
     CALL c_diff_fast(alpha, dalpha_c(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1) 
     CALL c_diff_fast(rho1, drho1_c(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1) 
     CALL c_diff_fast(rho2, drho2_c(:,:), ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1) 
     
     CALL c_diff_fast(alpha, dalpha_L(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1) 
     CALL c_diff_fast(rho1, drho1_L(:,:), ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1) 
     CALL c_diff_fast(rho2, drho2_L(:,:), ddu(:,:),j_lev, nwlt, 2, 10, 1, 1, 1) 
!     
     CALL c_diff_fast(alpha, dalpha_R(:,:), ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1) 
     CALL c_diff_fast(rho1, drho1_R(:,:), ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1) 
     CALL c_diff_fast(rho2, drho2_R(:,:), ddu(:,:),j_lev, nwlt, 4, 10, 1, 1, 1) 
     
     CALL c_diff_fast(alpha*alpha, dalpha2_c(:,:),ddu(:,:),j_lev, nwlt, 0, 10, 1, 1, 1) 
     
     !second derivatives for shift calculation
     
     !d2_psi_yc_xR(i,j)=( dpsi_c(i+1,j,2)- dpsi_c(i,j,2))/dx; %second forward derivetive of central derivative
     CALL c_diff_fast(dpsi_c(:,2), d2_psi_yc_xR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_psi_yc_xR(:,1) 
     !d2_psi_yc_xL(i,j)=( dpsi_c(i,j,2)- dpsi_c(i-1,j,2))/dx; %second backward derivetive of central derivative
     CALL c_diff_fast(dpsi_c(:,2), d2_psi_yc_xL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_psi_yc_xL(:,1) 
                                   

     !d2_psi_xc_yR(i,j)=( dpsi_c(i,j+1,1)- dpsi_c(i,j,1))/dy;
     CALL c_diff_fast(dpsi_c(:,1), d2_psi_xc_yR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_psi_xc_yR(:,2) 
     ! d2_psi_xc_yL(i,j)=( dpsi_c(i,j,1)- dpsi_c(i,j-1,1))/dy;
     CALL c_diff_fast(dpsi_c(:,1), d2_psi_xc_yL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_psi_xc_yL(:,2)
        


   !d2_phi_yc_xR(i,j)=( dphi_c(i+1,j,2)- dphi_c(i,j,2))/dx; %second forward derivetive of central derivative
     CALL c_diff_fast(dalpha_c(:,2), d2_alpha_yc_xR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_alpha_yc_xR(:,1) 
     !d2_phi_yc_xL(i,j)=( dphi_c(i,j,2)- dphi_c(i-1,j,2))/dx; %second backward derivetive of central derivative
     CALL c_diff_fast(dalpha_c(:,2), d2_alpha_yc_xL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_alpha_yc_xL(:,1) 
                                   

     !d2_phi_xc_yR(i,j)=( dphi_c(i,j+1,1)- dphi_c(i,j,1))/dy;
     CALL c_diff_fast(dalpha_c(:,1), d2_alpha_xc_yR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_alpha_xc_yR(:,2) 
     !  d2_phi_xc_yL(i,j)=( dphi_c(i,j,1)- dphi_c(i,j-1,1))/dy;
     CALL c_diff_fast(dalpha_c(:,1), d2_alpha_xc_yL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_alpha_xc_yL(:,2)
        

!d2_rho_yc_xR(i,j)=( drho_c(i+1,j,2)- drho_c(i,j,2))/dx; %second forward derivetive of central derivative
         CALL c_diff_fast(drho1_c(:,2), d2_rho1_yc_xR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_rho_yc_xR(:,1) 
     !d2_rho_yc_xL(i,j)=( drho_c(i,j,2)- drho_c(i-1,j,2))/dx; %second backward derivetive of central derivative
         CALL c_diff_fast(drho1_c(:,2), d2_rho1_yc_xL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_rho_yc_xL(:,1) 
                                   

     !d2_rho_xc_yR(i,j)=( drho_c(i,j+1,1)- drho_c(i,j,1))/dy;
        CALL c_diff_fast(drho1_c(:,1), d2_rho1_xc_yR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_rho_xc_yR(:,2) 
     !  d2_rho_xc_yL(i,j)=( drho_c(i,j,1)- drho_c(i,j-1,1))/dy;
            CALL c_diff_fast(drho1_c(:,1), d2_rho1_xc_yL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_rho_xc_yL(:,2)
        
!d2_rho_yc_xR(i,j)=( drho_c(i+1,j,2)- drho_c(i,j,2))/dx; %second forward derivetive of central derivative
         CALL c_diff_fast(drho2_c(:,2), d2_rho2_yc_xR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_rho_yc_xR(:,1) 
     !d2_rho_yc_xL(i,j)=( drho_c(i,j,2)- drho_c(i-1,j,2))/dx; %second backward derivetive of central derivative
         CALL c_diff_fast(drho2_c(:,2), d2_rho2_yc_xL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_rho_yc_xL(:,1) 
                                   

     !d2_rho_xc_yR(i,j)=( drho_c(i,j+1,1)- drho_c(i,j,1))/dy;
        CALL c_diff_fast(drho2_c(:,1), d2_rho2_xc_yR(:,:), ddu(:,:), j_lev, nwlt, 4, 10, 1, 1, 1)!d2_rho_xc_yR(:,2) 
     !  d2_rho_xc_yL(i,j)=( drho_c(i,j,1)- drho_c(i,j-1,1))/dy;
            CALL c_diff_fast(drho2_c(:,1), d2_rho2_xc_yL(:,:), ddu(:,:), j_lev, nwlt, 2, 10, 1, 1, 1)!d2_rho_xc_yL(:,2)
        
CALL get_all_local_h (h_arr) 
eps=c_eps*MINVAL(h_arr(:,:))!overall minimum
!print*, 'eps=', eps

DO i=1,nwlt
! x-direction ================================================================================================ 
   alpha_im1 = alpha(i) - h_arr(1,i)*dalpha_L(i,1)
   alpha_ip1=  alpha(i) + h_arr(1,i)*dalpha_R(i,1)
   
   
   
   alpha_L = (alpha(i)+ alpha_im1)/2.0_pr
   alpha_R= (alpha(i) + alpha_ip1)/2.0_pr
   
   alpha_L = MIN(alpha_L,1.0_pr)
   alpha_L = MAX(alpha_L,0.0_pr)
   
   alpha_R = MIN(alpha_R,1.0_pr)
   alpha_R = MAX(alpha_R,0.0_pr)
   
   FL=alpha_L*(1.0_pr-alpha_L)
   FR=alpha_R*(1.0_pr-alpha_R)
 F_C=(FR-FL)/h_arr(1,i)
 


!F_C=((1-alpha(i))*dalpha_c(i,1)-dalpha2_c(i,1)/2.0_pr)

    

   IF(lpsi == 1) THEN
           factor_c = (1.0_pr/alpha_w)*(( alpha(i)*(1.0_pr- alpha(i)))**(1.0_pr-alpha_w))*(( alpha(i)**alpha_w + (1.0_pr-alpha(i))**alpha_w )**2 )
           factor_L =(1.0_pr/alpha_w)*(( alpha_L* (1.0_pr - alpha_L))**(1.0_pr-alpha_w))*((alpha_L**alpha_w   + (1.0_pr-alpha_L)**alpha_w )**2)
           factor_R = (1.0_pr/alpha_w)*(( alpha_R* (1.0_pr - alpha_R))**(1.0_pr-alpha_w))*((alpha_R**alpha_w   + (1.0_pr-alpha_R)**alpha_w )**2)
         
          


        ! Shift the central y-derivetives in x direction
            dpsi_yc_ip1=dpsi_c(i,2)+h_arr(1,i)*d2_psi_yc_xR(i,1)
            dpsi_yc_im1=dpsi_c(i,2)-h_arr(1,i)*d2_psi_yc_xL(i,1)
            
            
            !face derivatives
            !face derivatives in x faces
            ! left face
            alpha_xL = factor_L*dpsi_L(i,1)
            alpha_yL = factor_L*(dpsi_c(i,2)+dpsi_yc_im1)/2.0_pr 
            
            
            !Right face
            alpha_xR =factor_R*dpsi_R(i,1)
            alpha_yR =factor_R*(dpsi_c(i,2)+dpsi_yc_ip1)/2.0_pr  

           
  ELSE
!              

            ! Shift the central y-derivetives in x direction
            dalpha_yc_ip1=dalpha_c(i,2)+h_arr(1,i)*d2_alpha_yc_xR(i,1)
            dalpha_yc_im1=dalpha_c(i,2)-h_arr(1,i)*d2_alpha_yc_xL(i,1)
            
            
            !face derivatives
            !face derivatives in x faces
            ! left face
            alpha_xL = dalpha_L(i,1)
            alpha_yL = (dalpha_c(i,2)+dalpha_yc_im1)/2.0_pr !(alpha(i,j+1) - alpha(i,j-1) + alpha(i-1,j+1) - alpha(i-1,j-1) )/(4*dy);
            
            
            !Right face
            alpha_xR =  dalpha_R(i,1)
            alpha_yR = (dalpha_c(i,2)+dalpha_yc_ip1)/2.0_pr  !(alpha(i,j+1) - alpha(i,j-1) + alpha(i+1,j+1) - alpha(i+1,j-1) )/(4*dy);

   END IF
   
 
           !Normal at the center
        nxc(i) = dalpha_c(i,1)/(sqrt(dalpha_c(i,1)**2+dalpha_c(i,2)**2)+meps)
        nyc(i) = dalpha_c(i,2)/(sqrt(dalpha_c(i,1)**2+dalpha_c(i,2)**2)+meps)

        !normals at the faces

        nyf_Lx = alpha_yL/(sqrt(alpha_yL**2+alpha_xL**2)+ meps);
        nxf_Lx = alpha_xL/(sqrt(alpha_yL**2+alpha_xL**2)+ meps);
        
        nyf_Rx = alpha_yR/(sqrt( alpha_yR**2+alpha_xR**2)+ meps);
        nxf_Rx = alpha_xR/(sqrt( alpha_yR**2+alpha_xR**2)+ meps);
               
   
            
        mgradalphaR= nxf_Rx* alpha_xR + nyf_Rx*alpha_yR;
        mgradalphaL= nxf_Lx* alpha_xL + nyf_Lx*alpha_yL;
                
        
         
         
      
        F_D=-eps*(mgradalphaR-mgradalphaL)/h_arr(1,i)
        !F_C=0
        !F_D=0
       flux_alpha_x=  nxc(i)*(F_C+F_D)
      ! u(i,n_var_temp)=factor_R
             
!y-direction =======================================================================================================================         
        alpha_jm1=alpha(i)-h_arr(2,i)*dalpha_L(i,2)
        alpha_jp1=alpha(i)+h_arr(2,i)*dalpha_R(i,2)


        alpha_L=(alpha(i)+alpha_jm1)/2.0_pr
        alpha_R=(alpha_jp1+alpha(i))/2.0_pr

        alpha_L = MIN(alpha_L,1.0_pr)
        alpha_L = MAX(alpha_L,0.0_pr)
        
        alpha_R = MIN(alpha_R,1.0_pr)
        alpha_R = MAX(alpha_R,0.0_pr)



        FR=alpha_R*(1.0_pr-alpha_R)
        FL=alpha_L*(1.0_pr-alpha_L)

           
        F_C=(FR-FL)/h_arr(2,i)
       !F_C=((1-alpha(i))*dalpha_c(i,2)-dalpha2_c(i,2)/2.0_pr)
       
       
       
    
IF(lpsi == 1) THEN
            
           factor_c = (1.0_pr/alpha_w)*(( alpha(i)*(1.0_pr- alpha(i)))**(1.0_pr-alpha_w))*(( alpha(i)**alpha_w + (1.0_pr-alpha(i))**alpha_w )**2 )
           factor_L = (1.0_pr/alpha_w)*(( alpha_L* (1.0_pr - alpha_L))**(1.0_pr-alpha_w))*((alpha_L**alpha_w   + (1.0_pr-alpha_L)**alpha_w )**2)
           factor_R = (1.0_pr/alpha_w)*(( alpha_R* (1.0_pr - alpha_R))**(1.0_pr-alpha_w))*((alpha_R**alpha_w   + (1.0_pr-alpha_R)**alpha_w )**2)
           
           
!         
           
         
            ! Shift the central x-derivetives in y direction
            dpsi_xc_jp1= dpsi_c(i,1)+h_arr(2,i)* d2_psi_xc_yR(i,2)
            dpsi_xc_jm1= dpsi_c(i,1)-h_arr(2,i)*d2_psi_xc_yL(i,2)
            
            !face derivatives in y faces
           ! left
            alpha_xL =factor_L*(dpsi_c(i,1)+ dpsi_xc_jm1)/2.0_pr
            alpha_yL = factor_L*dpsi_L(i,2)
            
            !Right
            alpha_xR =factor_R*(dpsi_c(i,1)+dpsi_xc_jp1)/2.0_pr
            alpha_yR =factor_R*dpsi_R(i,2)
            
       ELSE
       
          ! Shift the central x-derivetives in y direction
            dalpha_xc_jp1= dalpha_c(i,1)+h_arr(2,i)* d2_alpha_xc_yR(i,2)
            dalpha_xc_jm1= dalpha_c(i,1)-h_arr(2,i)*d2_alpha_xc_yL(i,2)
            
            !face derivatives in y faces
           ! left
            alpha_xL = (dalpha_c(i,1)+ dalpha_xc_jm1)/2.0_pr!(alpha(i+1,j)-alpha(i-1,j) + alpha(i+1,j-1)-alpha(i-1,j-1))/(4*dx);
            alpha_yL = dalpha_L(i,2)
            
            !Right
            alpha_xR = (dalpha_c(i,1)+dalpha_xc_jp1)/2.0_pr!(alpha(i+1,j)-alpha(i-1,j) + alpha(i+1,j+1)-alpha(i-1,j+1))/(4*dx);
            alpha_yR = dalpha_R(i,2)
END IF 


    
        ! face right y
        
        nxf_Ry = alpha_xR/( sqrt(alpha_xR**2+alpha_yR**2)+meps)
        nyf_Ry = alpha_yR/( sqrt(alpha_xR**2+alpha_yR**2)+meps)

        
       ! face left y
      
        nxf_Ly = alpha_xL/(sqrt(alpha_xL**2+alpha_yL**2)+ meps)
        nyf_Ly = alpha_yL/(sqrt(alpha_xL**2+alpha_yL**2)+ meps)    
        
        
        mgradalphaR= nxf_Ry* alpha_xR + nyf_Ry*alpha_yR;
        mgradalphaL= nxf_Ly* alpha_xL + nyf_Ly*alpha_yL;
            
        
        F_D=-eps*(mgradalphaR-mgradalphaL)/h_arr(2,i)
        
        
        
       ! F_C=0
        !F_D=0
       !u(:,n_var_temp) =flux_alpha_x+nyc(i)*(F_C+F_D)
      flux_alpha_y= nyc(i)*(F_C+F_D)
       
        steepen_flux(1,i)=  flux_alpha_x+flux_alpha_y
          
          ! u(i,n_var_dentot)=factor_R
      !rho==============================================================================================
!      
      
        drho1_yc_ip1=drho1_c(i,2)+h_arr(1,i)*d2_rho1_yc_xR(i,1)
        drho1_yc_im1=drho1_c(i,2)-h_arr(1,i)* d2_rho1_yc_xL(i,1)
        drho1_xc_jp1= drho1_c(i,1)+h_arr(2,i)* d2_rho1_xc_yR(i,2)
        drho1_xc_jm1= drho1_c(i,1)-h_arr(2,i)*d2_rho1_xc_yL(i,2)

!        
    
        fDxR_rho1=-eps*(nxf_Rx*drho1_R(i,1)+nyf_Rx*(drho1_yc_ip1+drho1_c(i,2))/2.0_pr)
        fDxL_rho1=-eps*(nxf_Lx*drho1_L(i,1)+nyf_Lx*(drho1_c(i,2)+ drho1_yc_im1)/2.0_pr)
        
        fDyR_rho1=-eps*(nxf_Ry*( drho1_xc_jp1+drho1_c(i,1))/2.0_pr+nyf_Ry*drho1_R(i,2))
        fDyL_rho1=-eps*(nxf_Ly*(drho1_xc_jm1+drho1_c(i,1))/2.0_pr+nyf_Ly*drho1_L(i,2))
        
        
        
        FD_rho1=nxc(i)*(fDxR_rho1-fDxL_rho1)/h_arr(1,i)+nyc(i)*(fDyR_rho1-fDyL_rho1)/h_arr(2,i)
        FC_rho1=-(1.0_pr-2.0_pr*alpha(i))*(nxc(i)*drho1_c(i,1)+nyc(i)*drho1_c(i,2))
                    

        H= tanh((alpha(i)*(1.0_pr-alpha(i))/1E-2)**2)
        steepen_flux(2,i)=H*(FC_rho1-FD_rho1)
            
        drho2_yc_ip1=drho2_c(i,2)+h_arr(1,i)*d2_rho2_yc_xR(i,1)
        drho2_yc_im1=drho2_c(i,2)-h_arr(1,i)* d2_rho2_yc_xL(i,1)
        drho2_xc_jp1= drho2_c(i,1)+h_arr(2,i)* d2_rho2_xc_yR(i,2)
        drho2_xc_jm1= drho2_c(i,1)-h_arr(2,i)*d2_rho2_xc_yL(i,2)

            
        fDxR_rho2=-eps*(nxf_Rx*drho2_R(i,1)+nyf_Rx*(drho2_yc_ip1+drho2_c(i,2))/2.0_pr)
        fDxL_rho2=-eps*(nxf_Lx*drho2_L(i,1)+nyf_Lx*(drho2_c(i,2)+ drho2_yc_im1)/2.0_pr)
        
        fDyR_rho2=-eps*(nxf_Ry*( drho2_xc_jp1+drho2_c(i,1))/2.0_pr+nyf_Ry*drho2_R(i,2))
        fDyL_rho2=-eps*(nxf_Ly*(drho2_xc_jm1+drho2_c(i,1))/2.0_pr+nyf_Ly*drho2_L(i,2))
      
        FD_rho2=nxc(i)*(fDxR_rho2-fDxL_rho2)/h_arr(1,i)+nyc(i)*(fDyR_rho2-fDyL_rho2)/h_arr(2,i)
        FC_rho2=-(1.0_pr-2.0_pr*alpha(i))*(nxc(i)*drho2_c(i,1)+nyc(i)*drho2_c(i,2))
      
      
      
      steepen_flux(3,i)=H*(FC_rho2-FD_rho2)
!      
     ! steepen_flux(:,:)=0
            
END DO


!END!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!



!    ! convective flux
!    F(:,1) = alpha*alpha
!    F(:,2) = rho1
!    F(:,3) = rho2

!    CALL c_diff_fast(F, duu(:,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, meth, 10, 3, 1, 3) ! du_i/dx_j
!    F(:,1) = alpha
!    CALL c_diff_fast(F, du(:,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, meth, 10, 3, 1, 3) ! du_i/dx_j
!    
!    !!$ alpha convective flux
!    DO i=1,dim
!       FC(1,:,i)=(1.0_pr - alpha(:))*du(1,:,i)-duu(1,:,i)/2.0_pr
!    END DO 

!    ! alpha diffusion Flux
!    CALL c_diff_fast(F, du_back(:,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, 2, 10, 3, 1, 3) 
!    CALL c_diff_fast(F, du_for (:,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 3, 1, 3) 
!    
!    IF (dim==1) THEN
!       FD(1,1:nwlt,1)= -c_eps*(abs(du_for(1,1:nwlt,1)) - abs(du_back(1,1:nwlt,1))) 
!    ELSE
!       !!$ Derivatives of alpha^2
!       CALL c_diff_fast(du(1,1:nwlt,1),dux_back(1,1:nwlt,1:dim), d2u(1,1:nwlt,1:dim), j_lev, nwlt, 2, 10, 1, 1, 1) !d(d(alpha)/dx) forward
!       CALL c_diff_fast(du(1,1:nwlt,1),dux_for (1,1:nwlt,1:dim),d2u(1:,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1)    !d(d(alpha)/dx) backward

!       CALL c_diff_fast(du(1,1:nwlt,2), duy_back(1,1:nwlt,1:dim),d2u(1,1:nwlt,1:dim), j_lev, nwlt, 2, 10, 1, 1, 1) !d(d(alpha)/dy) forward
!       CALL c_diff_fast(du(1,1:nwlt,2), duy_for(1,1:nwlt,1:dim) ,d2u(1,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1)    !d(d(alpha)/dy) backward
!       
!       CALL get_all_local_h (h_arr)
!     
!       du_R(1,1:nwlt,2) = du(1,1:nwlt,2) + h_arr(1,:)*duy_for(1,1:nwlt,1)!du_dy_iR(1,1:nwlt,2)
!       du_L(1,1:nwlt,2) = du(1,1:nwlt,2) - h_arr(1,:)*duy_back(1,1:nwlt,1)
!       
!       du_R(1,1:nwlt,1) = du(1,1:nwlt,1) + h_arr(2,:)*dux_for(1,1:nwlt,2)
!       du_L(1,1:nwlt,1) = du(1,1:nwlt,1) - h_arr(2,:)*dux_back(1,1:nwlt,2)

!       ! Derivatives at the faces
!       dudy_Rx(1:nwlt) = (du_R(1,1:nwlt,2)+du(1,1:nwlt,2))/2.0_pr
!       dudy_Lx(1:nwlt) = (du_L(1,1:nwlt,2)+du(1,1:nwlt,2))/2.0_pr
!       dudx_Ry(1:nwlt) = (du_R(1,1:nwlt,1)+du(1,1:nwlt,1))/2.0_pr
!       dudx_Ly(1:nwlt) = (du_L(1,1:nwlt,1)+du(1,1:nwlt,1))/2.0_pr
!       ! Norms at the faces
!       Norm_RX(1:nwlt) = sqrt(du_for (1,1:nwlt,1)**2+dudy_Rx(1:nwlt)**2)
!       Norm_LX(1:nwlt) = sqrt(du_back(1,1:nwlt,1)**2+dudy_Lx(1:nwlt)**2)
!       Norm_Ry(1:nwlt) = sqrt(du_for (1,1:nwlt,2)**2+dudx_Ry(1:nwlt)**2)
!       Norm_Ly(1:nwlt) = sqrt(du_back(1,1:nwlt,2)**2+dudx_Ly(1:nwlt)**2)

!       !! Normal at the faces
!       nxf_RX(1:nwlt) = du_for(1,1:nwlt,1)/Norm_RX(1:nwlt)
!       nyf_RX(1:nwlt) = dudy_Rx(1:nwlt)/Norm_RX(1:nwlt)
!       
!       nxf_LX(1:nwlt) = du_back(1,1:nwlt,1)/Norm_LX(1:nwlt)
!       nyf_LX(1:nwlt) = dudy_Lx(1:nwlt)/Norm_LX(1:nwlt)
!       
!       nxf_RY(1:nwlt) = dudx_Ry(1:nwlt)/Norm_Ry(1:nwlt)
!       nyf_RY(1:nwlt) = du_for(1,1:nwlt,2)/Norm_Ry(1:nwlt)

!       nxf_LY(1:nwlt) = dudx_Ly(1:nwlt)/Norm_Ly(1:nwlt)
!       nyf_LY(1:nwlt) = du_back(1,1:nwlt,2)/Norm_Ly(1:nwlt)

!       !diffusion flux phi
!       FD(1,1:nwlt,1) =                - c_eps*(Norm_RX(1:nwlt))  
!       FD(1,1:nwlt,1) = FD(1,1:nwlt,1) + c_eps*(Norm_LX(1:nwlt)) 

!       FD(1,1:nwlt,2) =                - c_eps*(Norm_Ry(1:nwlt)) 
!       FD(1,1:nwlt,2) = FD(1,1:nwlt,2) + c_eps*(Norm_Ly(1:nwlt)) 

!    END IF
!       !!$ set flux for alpha(1D and 2D)
!       steepen_flux(1,1:nwlt,:) = FC(1,1:nwlt,:) + FD(1,1:nwlt,:)


!       IF(dim==2) THEN
!          !!$ DIFFUSION flux, rho1,rho2
!          CALL c_diff_fast(du(2,1:nwlt,1),dux_back(2,1:nwlt,1:dim),d2u(2:3,1:nwlt,1:dim),j_lev, nwlt, 2, 10, 1, 1, 1) !d(d(alpha)/dx) forward
!          CALL c_diff_fast(du(3,1:nwlt,1),dux_back(3,1:nwlt,1:dim),d2u(2:3,1:nwlt,1:dim),j_lev, nwlt, 2, 10, 1, 1, 1) !d(d(alpha)/dx) forward


!          CALL c_diff_fast(du(2,1:nwlt,1),dux_for(2,1:nwlt,1:dim),d2u(2,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1)    !d(d(alpha)/dx) backward
!          CALL c_diff_fast(du(3,1:nwlt,1),dux_for(3,1:nwlt,1:dim),d2u(3,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1)    !d(d(alpha)/dx) backward

!          CALL c_diff_fast(du(2,1:nwlt,2), duy_back(2,1:nwlt,1:dim),d2u(2,1:nwlt,1:dim),j_lev, nwlt, 2, 10, 1, 1, 1) !d(d(alpha)/dy) forward
!          CALL c_diff_fast(du(3,1:nwlt,2), duy_back(3,1:nwlt,1:dim),d2u(3,1:nwlt,1:dim),j_lev, nwlt, 2, 10, 1, 1, 1) !d(d(alpha)/dy) forward

!          CALL c_diff_fast(du(2,1:nwlt,2), duy_for(2,1:nwlt,1:dim),d2u(2,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1)    !d(d(alpha)/dy) backward
!          CALL c_diff_fast(du(3,1:nwlt,2), duy_for(3,1:nwlt,1:dim),d2u(3,1:nwlt,1:dim), j_lev, nwlt, 4, 10, 1, 1, 1)    !d(d(alpha)/dy) backward

!          du_R(2,1:nwlt,2) = du(2,1:nwlt,2)+h_arr(1,:)*(duy_for(2,1:nwlt,1))!du_dy_iR(1,1:nwlt,2)
!          du_R(3,1:nwlt,2) = du(3,1:nwlt,2)+h_arr(1,:)*(duy_for(3,1:nwlt,1))

!          du_L(2,1:nwlt,2) = du(2,1:nwlt,2)-h_arr(1,:)*(duy_back(2,1:nwlt,1))
!          du_L(3,1:nwlt,2) = du(3,1:nwlt,2)-h_arr(1,:)*(duy_back(3,1:nwlt,1))

!          du_R(2,1:nwlt,1) = du(2,1:nwlt,1)+h_arr(2,:)*(dux_for(2,1:nwlt,2))
!          du_R(3,1:nwlt,1) = du(3,1:nwlt,1)+h_arr(2,:)*(dux_for(3,1:nwlt,2))

!          du_L(2,1:nwlt,1) = du(2,1:nwlt,1)-h_arr(2,:)*(dux_back(2,1:nwlt,2))
!          du_L(3,1:nwlt,1) = du(3,1:nwlt,1)-h_arr(2,:)*(dux_back(3,1:nwlt,2))

!          !Derivatives at the faces for rho1,rho2
!          drho_dy_Rx(1:2,1:nwlt) = (du_R(2:3,1:nwlt,2) + du(2:3,1:nwlt,2))/2.0_pr
!          drho_dy_Lx(1:2,1:nwlt) = (du_L(2:3,1:nwlt,2) + du(2:3,1:nwlt,2))/2.0_pr
!          drho_dx_Ry(1:2,1:nwlt) = (du_R(2:3,1:nwlt,1) + du(2:3,1:nwlt,1))/2.0_pr
!          drho_dx_Ly(1:2,1:nwlt) = (du_L(2:3,1:nwlt,1) + du(2:3,1:nwlt,1))/2.0_pr

!          FD(2,1:nwlt,1)=                 - c_eps*(nxf_RX(1:nwlt)*du_for(2,1:nwlt,1) +nyf_RX(1:nwlt)*drho_dy_Rx(1,1:nwlt))  
!          FD(2,1:nwlt,1)= FD(2,1:nwlt,1)  + c_eps*(nxf_LX(1:nwlt)*du_back(2,1:nwlt,1)+nyf_LX(1:nwlt)*drho_dy_Lx(1,1:nwlt)) 

!          FD(3,1:nwlt,1)=                 - c_eps*(nxf_RX(1:nwlt)*du_for(3,1:nwlt,1) +nyf_RX(1:nwlt)*drho_dy_Rx(2,1:nwlt))  
!          FD(3,1:nwlt,1)= FD(3,1:nwlt,1)  + c_eps*(nxf_LX(1:nwlt)*du_back(3,1:nwlt,1)+nyf_LX(1:nwlt)*drho_dy_Lx(2,1:nwlt)) 

!          FD(2,1:nwlt,2)=                - c_eps*(nxf_RY(1:nwlt)*drho_dx_Ry(1,1:nwlt)+nyf_RY(1:nwlt)*du_for(2,1:nwlt,2)) 
!          FD(2,1:nwlt,2)= FD(2,1:nwlt,2) + c_eps*(nxf_LY(1:nwlt)*drho_dx_Ly(1,1:nwlt)+nyf_LY(1:nwlt)*du_back(2,1:nwlt,2)) 

!          FD(3,1:nwlt,2)=                - c_eps*(nxf_RY(1:nwlt)*drho_dx_Ry(2,1:nwlt)+nyf_RY(1:nwlt)*du_for(3,1:nwlt,2)) 
!          FD(3,1:nwlt,2)= FD(3,1:nwlt,2) + c_eps*(nxf_LY(1:nwlt)*drho_dx_Ly(2,1:nwlt)+nyf_LY(1:nwlt)*du_back(3,1:nwlt,2)) 

!          !!$ Convective flux: rho1,rho2
!          FC(2,1:nwlt,1)=-(1.0_pr - 2.0_pr*alpha)*du(2,1:nwlt,1)
!          FC(2,1:nwlt,2)=-(1.0_pr - 2.0_pr*alpha)*du(2,1:nwlt,2)

!          FC(3,1:nwlt,1)=-(1.0_pr - 2.0_pr*alpha)*du(3,1:nwlt,1)
!          FC(3,1:nwlt,2)=-(1.0_pr - 2.0_pr*alpha)*du(3,1:nwlt,2)

!          !! set the flux for rho1,rho2(2D)
!          steepen_flux(2,1:nwlt,:) = FC(2,1:nwlt,:) - FD(2,1:nwlt,:)
!          steepen_flux(3,1:nwlt,:) = FC(3,1:nwlt,:) - FD(3,1:nwlt,:)

!       ELSE !! set the fllux for rho1,rho2(1D)
!           steepen_flux(2,1:nwlt,1) = -(1.0_pr - 2.0_pr*alpha)*du(2,1:nwlt,1) + 0.5_pr*normal(1:nwlt,1)*du_for(2,1:nwlt,1) &
!                - 0.5_pr*normal(1:nwlt,1)*du_back(2,1:nwlt,1) 
!           steepen_flux(3,1:nwlt,1) = -(1.0_pr - 2.0_pr*alpha)*du(3,1:nwlt,1) + 0.5_pr*normal(1:nwlt,1)*du_for(3,1:nwlt,1) &
!                - 0.5_pr*normal(1:nwlt,1)*du_back(3,1:nwlt,1) 
!       END IF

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

    !! Modify alpha
    alpha = MIN(alpha,1.0_pr)
    alpha = MAX(alpha,0.0_pr)

    !! Calc psi function
    psi = alpha**alpha_w/(alpha**alpha_w + (1.0_pr-alpha)**alpha_w+1E-8)

    ! Debugging 
    DO i=1,nwlt
       IF (ISNAN(psi(i))) print*, 'nan psi: alpha = ', alpha(i)
    END DO

    !! find the derivatives of velocities and temperature and alpha
    ! Use higher order derivative
     CALL c_diff_fast(psi, du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1) ! du_i/dx_j

    ! Calculate normal vector 
    myNorm(1:nwlt) = sqrt( SUM( du(1,1:nwlt,1:dim)**2,DIM=2) )
       !!myNorm(1:nwlt) = sqrt( du(1,1:nwlt,1)**2) 
    DO j=1,dim
       normal_vector(1:nwlt,j) = du(1,1:nwlt,j)/(myNorm+1E-6_pr)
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
    REAL (pr)                  :: cSum, ddx,ddy
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

    ! 2D
    ddx = MINVAL(h_arr(1,:))
    CALL parallel_global_sum( REALMINVAL=ddx )
    ddy = ddx;
    IF (dim==2) THEN
       ddy = MINVAL(h_arr(2,:))
    END IF
    CALL parallel_global_sum( REALMINVAL=ddy )
    steepen_dt = cfl*MIN(ddx,ddy)
    !!steepen_dt = cfl*ddx

  END FUNCTION steepen_dt

  SUBROUTINE conservative_to_primitive (u_cons, u_prim)
    IMPLICIT NONE
    INTEGER :: i
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_cons
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(OUT) :: u_prim
    REAL (pr), DIMENSION (nwlt) :: rho1,rho2, p, pDum, c,Tmp
    REAL (pr), DIMENSION (nwlt,dim) :: vel

    ! Calculate primitive variables
    rho1 = u_cons(:,n_var_den1)
    rho2 = u_cons(:,n_var_den2)

    DO i=1,dim
       vel(:,i) = u(:,n_var_vel(i))/(rho1+rho2)
    END DO
    CALL user_eos (u_cons, u_cons, n_integrated, nwlt, p, pDum,Tmp, c)
    !!alpha = u(:,n_var_alpha)

    ! Export primitive variables
    u_prim(:,n_var_den1) = rho1
    u_prim(:,n_var_den2) = rho2
    u_prim(:,n_var_vel(1:dim)) = vel(:,1:dim)
    u_prim(:,n_var_p) = p
    u_prim(:,n_var_alpha) =u(:,n_var_alpha)!! alpha

  END SUBROUTINE conservative_to_primitive

END MODULE user_case
