MODULE user_case
  ! 2-D Couette Channel flow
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
  ! case specific variables if there is any
  !

  REAL (pr) :: T_0 ! Constant Temp in domain
  REAL (pr) :: R   ! Gas constant for air
  REAL (pr) :: Re  ! Reynolds number

!  REAL (pr) ::
!  INTEGER ::
!  LOGICAL, PARAMETERS ::

CONTAINS

SUBROUTINE user_setup_pde (VERB)
  IMPLICIT NONE
  LOGICAL, OPTIONAL :: VERB         ! print debug info
  INTEGER :: i

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,	'CASE: channel 2-D compressible Couette flow'
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 1 +  dim    ! 1 for density, dim = 2 for momentum and 1 for energy(if we have...)
    
    n_var_additional = 1   ! pressure

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0
    
    n_var_den = 1

    DO i = 1, dim
       n_var_mom(i) = 1 + i
    END DO

    n_var_pressure  = n_integrated + 1 !pressure

    !
    !--Allocate logical arrays
    !
    CALL alloc_variable_mappings 

    WRITE (u_variable_names(1),u_variable_names_fmt) 'Density'
    WRITE (u_variable_names(2),u_variable_names_fmt) 'X-Momentum'
    WRITE (u_variable_names(3),u_variable_names_fmt) 'Y-Momentum'
    WRITE (u_variable_names(4),u_variable_names_fmt) 'Pressure'

   !WRITE (u_variable_names(-),u_variable_names_fmt) 'Energy'
   !WRITE (u_variable_names(-),u_variable_names_fmt) 'Temperature'

    !
    !--Setup which components we will base grid adaptation on.
    !

    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_adapt,0)     = .TRUE.      !--Initially adapted variables at first time level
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

    IF (do_verb) THEN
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
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  !
  ! Setting up the intial condition for the problem
  !
  
  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i,j, k, dir
    REAL (pr) ::  a,b

    IF (.NOT. IC_restart) THEN !in the case of restart do nothing

       u(:,n_var_den) = 1.0_pr;        ! Uniform density
       u(:,n_var_mom(1:dim)) = 0.0_pr; ! Fluid is at rest
       u(:,n_var_pressure) = u(:,n_var_den)*R*T_0;   ! Pressure = density * R * Temperature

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

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift
    !REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    ! Boundary conditions for 2D Couette flow in a channel
    
    !if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    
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

                IF( face(1) == -1 ) THEN   ! Entire Xmin face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                      ! Do nothing "PERIODIC" ==> Set it in input file
                   END IF

                ELSE IF( face(1) == 1  ) THEN ! ENTIRE Xmax face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                      ! Do nothing "PERIODIC" ==> Set it in input file
                END IF

                IF( face(2) == -1 ) THEN   ! Entire Ymin face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                       Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  ! u = 0 and v = 0
                   END IF

                ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                       Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  ! u = 1 and v = 0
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

   ! Boundary conditions for 2D Couette flow in a channel
    
    !if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    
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

                IF( face(1) == -1 ) THEN   ! Entire Xmin face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                      ! Do nothing "PERIODIC" ==> Set it in input file
                   END IF

                ELSE IF( face(1) == 1  ) THEN ! ENTIRE Xmax face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                      ! Do nothing "PERIODIC" ==> Set it in input file
                END IF

                IF( face(2) == -1 ) THEN   ! Entire Ymin face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                       Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  ! Dirichlet: u = 0 and v = 0
                   END IF

                ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                       Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  ! Dirichlet: u = 1 and v = 0
                   END IF

                END IF
             END IF
          END IF
       END DO
    END DO

 ! Boundary conditions for 2D Couette flow in a channel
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

                IF( face(1) == -1 ) THEN   ! Entire Xmin face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                      ! Do nothing "PERIODIC" ==> Set it in input file
                   END IF

                ELSE IF( face(1) == 1  ) THEN ! ENTIRE Xmax face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                      ! Do nothing "PERIODIC" ==> Set it in input file
                END IF


                IF( face(2) == -1 ) THEN   ! Entire Ymin face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie >=  n_var_mom(1) .AND. ie <= n_var_mom(dim)) THEN  ! Momentum
                       rhs(shift+iloc(1:nloc)) = 0.0_pr  ! Dirichlet: u = 0 and v = 0
                   END IF

                ELSE IF( face(2) == 1  ) THEN ! ENTIRE Ymax face
                   IF(ie == n_var_den) THEN        ! Density
                      ! Do nothing
                   ELSE IF (ie ==  n_var_mom(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 1.0_pr  ! Dirichlet: u = 1
                   ELSE IF (ie >= n_var_mom(1) .AND. ie == n_var_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr ! Dirichlet v = 0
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
    REAL (pr), DIMENSION (n_integrated,ng,dim) :: du, d2u

    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F  ! Flux terms
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v         ! velocity components
    REAL (pr), DIMENSION (ng) :: p                   ! pressure
    
    ! Setting up pressure from ideal gas assumption
    p(:) = u_integrated(:,n_var_den);
    p = p*R*T_0;
    
    ! Finding the velocities
    DO i = 1, dim
       v(:,i) = u_integrated(:,n_var_mom(i)) / u_integrated(:,n_var_den) ! u_i
    END DO

    !
    !--Form right hand side of Euler Equations we need: "p + rho*u^2" and "rho*u*v"
    !
    DO j = 1, dim
       F(:,1,j) = u_integrated(:,1+j) ! rho*u_j
       DO i = 1, dim
          F(:,i+1,j) = u_integrated(:,i+1)*u_integrated(:,j+1)/u_integrated(:,1) ! rho*u_i*u_j
       END DO
       F(:,j+1,j) = F(:,j+1,j) + p(:) ! rho*u_i^2+p
    END DO

    !
    !-- Form right hand side of Navier-Stokes Equations: " (1/Re)* d(tau_ij) / dx_i
    !
    
    CALL c_diff_fast(v, du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1,dim) ! du_i/dx_j
   
    p(:) = du(1,:,1) !reuse of a variable du/dx
    DO i = 2, dim
      p(:) = p(:) + du(i,:,i) ! for Dim = 2: dv/dy
    END DO

    DO j = 1, dim
      DO i = 1, dim
         F(:,i+1,j) = F(:,i+1,j) - (1.0_pr/Re)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - *S_ij/Re  
      END DO
      F(:,j+1,j) = F(:,j+1,j) + 2.0_pr/3.0_pr*(1.0_pr/Re)*p(:) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
    END DO
    
    user_rhs = 0.0_pr
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1,j), du(1:dim+1,:,:), d2u(1:dim+1,:,:), j_lev, ng, meth, 10, dim+1, 1, dim+1) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+1
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
    END DO

  END FUNCTION user_rhs

!
! find Jacobian of Right Hand Side of the problem
!
 
 FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: i, j, ie, shift
    REAL (pr), DIMENSION (MAX(ne,dim+2),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,dim+1) :: v, v_prev      ! velocity components + temperature
    REAL (pr), DIMENSION (ng) :: p,  p_prev 

    ! Setting up the pressure terms " p_i + p'_i "
    p_prev(:) = u_prev(:,1)*R*T_0 ! prev pressure form prev density "ideal gas assumption"
    p(:) = u(:,1)*R*T_0           ! pressure "ideal gas assumption"

    ! Finding the velocities " u_i + u'_i "
    DO i = 1, dim
       v_prev(:,i) = u_prev(:,i+1) / u_prev(:,1)  ! u_i
       v(:,i) = u_integrated(:,n_var_mom(i)) / u_integrated(:,n_var_den) ! u'_i
    END DO
    
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,1,j) = u(:,1+j) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,i+1,j) = -u_prev(:,i+1)*u_prev(:,j+1)/u_prev(:,1)**2*u(:,1) +(u(:,i+1)*u_prev(:,j+1)+u_prev(:,i+1)*u(:,j+1))/u_prev(:,1)
       END DO
       F(:,j+1,j) = F(:,j+1,j) + p(:) ! (rho*u_i^2)'+p'

    END DO
    
    !
    !-- Form right hand side of Navier Stokes Equations
    !
    CALL c_diff_fast(v, du(1:dim,:,:) ,d2u(1:dim,:,:), j_lev, ng , meth , 10 , dim , 1 , dim) ! du'_i / dx_j
    p(:) = du(1,:,1)  ! reuse of a variable

    DO i = 2 , dim 
       p(:) = p(:)  +  du(i,:,i)  ! du'_i/ dx_i
    END DO
    DO j = 1, dim
       DO i = 1: dim
          F(:,i+1,j) = F(:,i+1,j) - (1/Re)*(du(i,:,j) + du(j,:,i)) ! rho*u_i*u_j - 2*S_ij/Re
       END DO
       F(:,j+1,j) = F(:,j+1,j) + 2.0_pr/3.0_pr*(1/Re)*p(:) 
    END DO

    ! -- Now do the same for the previus time step
    CALL c_diff_fast(v_prev, du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim) ! du_i/dx_j
    p(:) = du(1,:,1) !reuse of a variable

    DO i = 2, dim
       p(:) = p(:) + du(i,:,i) !du_i/dx_i
    END DO
    DO j = 1, dim
       DO i = 1, dim
          F(:,i+1,j) = F(:,i+1,j) - (1/Re)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*S_ij/Re  
       END DO
       F(:,j+1,j) = F(:,j+1,j) + 2.0_pr/3.0_pr*mu(:)*p(:) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
    END DO

    user_Drhs = 0.0_pr
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim,j), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim
          shift=(i-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
    END DO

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
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ng,dim+2) :: v_prev ! velocity components
    REAL (pr), DIMENSION (ng) :: p 

! Create u_prev from u_prev_timestep
    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO
    !
    ! Calculate Diagonal derivative term
    !
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !

    
    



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




  END SUBROUTINE user_read_input


  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE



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
    REAL (pr), DIMENSION (dim) :: cfl
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    use_default = .FALSE.

    floor = 1e-12_pr
    cfl_out = floor

    CALL get_all_local_h (h_arr)
   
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

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    user_sound_speed(:) = 0.0_pr !SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE

  END SUBROUTINE user_post_process

 END MODULE user_case
