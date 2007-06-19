MODULE user_case
  ! CASE 2/3 D Euler Equations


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

  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array
  REAL (pr) :: Re, Pra, Sc, Fr, Ru
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  INTEGER :: Nspec
 ! REAL (pr) :: Re, Pra, gamma, Sc, alpha, T_top, U_wall
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, esle Euler
  LOGICAL, PARAMETER :: NSdiag=.FALSE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL, PARAMETER :: GRAV=.FALSE. ! if GRAV=.TRUE. - inclue gravity


CONTAINS

  !
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exeact solution exists to compare to during the run.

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
  SUBROUTINE  user_setup_pde () 
    IMPLICIT NONE
    INTEGER :: i

    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE: compressible Couette channel Flow '
    PRINT *, '*****************************************************'

    n_integrated = dim + 2 + Nspec 
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0.0_pr
    !n_var_exact = dim + 2

    n_var_pressure  = n_var_time_levels + 1 !pressure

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
       WRITE (u_variable_names(1), u_variable_names_fmt) 'Density_rho  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(3), u_variable_names_fmt) 'Y-Momentum  '
       WRITE (u_variable_names(4), u_variable_names_fmt) 'Z-Momentum  '
       WRITE (u_variable_names(5), u_variable_names_fmt) 'E_Total  '
       DO l=1,Nspec-1      
          WRITE (u_variable_names(5+l), u_variable_names_fmt) 'Species_Scalar ' l
       END DO
       WRITE (u_variable_names(5+Nspec), u_variable_names_fmt) 'Pressure  '
    ELSE IF(dim == 2) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt) 'Density_rho  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(3), u_variable_names_fmt) 'Y-Momentum  '
       WRITE (u_variable_names(4), u_variable_names_fmt) 'E_Total  '
       DO l=1,Nspec-1
          WRITE (u_variable_names(4+l), u_variable_names_fmt) 'Species_Scalar ' l
       END DO
       WRITE (u_variable_names(4+Nspec), u_variable_names_fmt) 'Pressure  '
    ELSE IF(dim == 1) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt) 'Density_rho  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'X-Momentum  '
       WRITE (u_variable_names(3), u_variable_names_fmt) 'E_Total  '
       DO l=1,Nspec-1
          WRITE (u_variable_names(3+l), u_variable_names_fmt) 'Species_Scalar ' l
       END DO
       WRITE (u_variable_names(3+Nspec), u_variable_names_fmt) 'Pressure  '
    END IF

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapted variables at first time level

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
   ! n_var_exact_soln(1:dim+2,0:1) = .TRUE.

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:n_var) = .TRUE. ! save all for restarting code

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
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
	! Setup a scaleCoeff array if we want to tweak the scaling of a variable
	! ( if scaleCoeff < 1.0 then more points will be added to grid 
	!
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr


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

    !Couette flow

    !Temperature
!    u(:,dim+2) =  ( (T_top**(alpha+1)-1.0_pr)*x(:,2)+1.0_pr )**(1.0_pr/(1.0_pr+alpha))  
    !density
!    u(:,1) = alpha/(1.0_pr + alpha) / u(:,dim+2) !based on mass conservation from IC
    !x component of velocity
!    u(:,2) = U_wall * ( u(:,dim+2) - 1.0_pr) / (T_top - 1.0_pr)
    !y components of velocity
!    u(:,3) = 0.0_pr
    !z component of velocity
!    IF(dim == 3) u(:,1+dim) = 0.0_pr
    ! energy - e
!    u(:,dim+2) = gamma/(gamma-1.0_pr)*u(:,dim+2) + 0.5_pr*SUM(u(:,2:1+dim)**2,DIM=2)
    
!    DO i = 2,dim+2
!       u(:,i) = u(:,1) * u(:,i)  ! multiplyuing by rho
!    END DO

    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal
   
  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i !TEST

! 
! User defined variables
!
    REAL (pr), DIMENSION (nlocal) :: p
!  p(:) = 1.0_pr
!  u(:,1) = 1.0_pr
!  u(:,2:dim+1) = 1.0e-10
!  u(:,dim+2) = gamma/(gamma-1.0_pr)
! Save pressure at initial condition
!  u(:,dim+3) = p(:)

  
  p(:) = 1.0_pr
  u(:,1) = 1.0_pr
  u(:,2:dim+1) = 1.0e-10
  u(:,dim+2) = 1.0_pr!gamma/(gamma-1.0_pr)
  u(:,dim+3) = 1.0_pr
! Save pressure at initial condition
  u(:,dim+4) = p(:)

    WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal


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
    !REAL (pr), DIMENSION (ne_nlocal,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    !BC for both 2D and 3D cases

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
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(iloc(1:nloc))/gamma/(gamma-1.0_pr) !rho*e=Tw/gamma/(gamma-1)
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == 2) THEN
 !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - U_wall*u(iloc(1:nloc)) !rho*u=rho*Uw
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
 !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
 !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - T_top/gamma/(gamma-1.0_pr)*u(iloc(1:nloc)) !rho*e=gamma/(gamma-1)*Tw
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
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    ! REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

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
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == 2 ) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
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

    INTEGER :: ie, i, ii, shift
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
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(ie == dim + 2) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !rho*e=gamma/(gamma-1)*Tw
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == 2 ) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(ie == dim + 2) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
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

    !--Make u divergence free
!!$    dp = 0.0_pr
!!$    
!!$    clip = 1
!!$    f = Laplace_rhs (u, nlocal, ne, meth)
!!$
!!$    CALL Linsolve (dp, f , tol2, nlocal, 1, clip, Laplace, Laplace_diag)  !
!!$
!!$    u(:,1:dim) = u(:,1:dim) - grad(dp, nlocal, j_lev, meth+2)
!!$
!!$    p = p + dp/dt

    !no projection for compressible flow

  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4

    !
	! Find 1st deriviative of u. 
    !
	CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
!PRINT *,'Laplace du', MINVAL(du), MAXVAL(du)

    !
	! Find 2nd deriviative of u.  d( du ) 
    !
	IF ( TYPE_DB == DB_TYPE_WRK ) THEN 
		CALL c_diff_fast(du, d2u, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )
	ELSE !db

		! Load du  into db
		DO ie=1,ne_local		
			CALL update_db_from_u(  du(ie,1:nlocal,1:dim)  , nlocal ,dim  , 1, dim, 1+(ne_local-1)*dim  ) !Load du	    
		END DO

		! find  2nd deriviative of u (so we first derivative of du/dx)
		CALL c_diff_fast_db(d2u, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim,&
			 1,         &  ! MIN(mn_varD,mn_varD2)
			 ne_local*dim,    &  ! MAX(mx_varD,mx_varD2)
			 1,         &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
			 ne_local*dim,    &  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
			 0 ,        &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
			 0     )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.
!PRINT *,'Laplace d2u', MINVAL(d2u), MAXVAL(d2u)

	END IF
    ! Now:
	! d2u(1,:,1) = d^2 U/ d^2 x
	! d2u(1,:,2) = d^2 U/ d^2 y
	! d2u(1,:,3) = d^2 U/ d^2 z
	! d2u(2,:,1) = d^2 V/ d^2 x
	! d2u(2,:,2) = d^2 V/ d^2 y
	! d2u(2,:,3) = d^2 V/ d^2 z
	! d2u(3,:,1) = d^2 W/ d^2 x
	! d2u(3,:,2) = d^2 W/ d^2 y
	! d2u(3,:,3) = d^2 W/ d^2 z

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       !--- Internal points
       !--- div(grad)
	   idim = 1
       Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u( (ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),1)
       DO idim = 2,dim
          Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace(shift+1:shift+Nwlt_lev(jlev,0)) + &
				d2u((ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),idim)
       END DO
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 .AND. dim == 3) THEN ! 3-D case only
                IF( ALL( face == (/-1,0,0/) ) ) THEN  ! Xmin face, no edges or corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN  ! Xmax face, no edges or corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN  ! Ymin face, edges || to Z, no corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN  ! Ymax face, edges || to Z, no corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( face(3) == -1 ) THEN  ! entire Zmin face
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)  !Neuman conditions
                ELSE IF( face(3) == 1 ) THEN  ! entire Zmax face
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)  !Neuman conditions
                END IF
             END IF
          END IF
       END DO
     END DO
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4


!PRINT *,'IN Laplace_diag, ne_local = ', ne_local

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       !--- div(grad)
!PRINT *,'CAlling c_diff_diag from Laplace_diag() '
!PRINT *,'--- jlev, nlocal, meth1, meth2', jlev, nlocal, meth1, meth2

       CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -11)

       Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),1) + d2u(1:Nwlt_lev(jlev,0),2)
       IF (dim==3) Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
            Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0))+d2u(1:Nwlt_lev(jlev,0),3)

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 .AND. dim == 3) THEN ! 3-D case only
                IF( ALL( face == (/-1,0,0/) ) ) THEN                         ! Xmin face, no edges or corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN                     ! Xmax face, no edges or corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)     !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN               ! Ymin face, edges || to Z, no corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)     !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN                ! Ymax face, edges || to Z, no corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)     !Neuman conditions
                ELSE IF( face(3) == -1 ) THEN                                ! entire Zmin face
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)     !Neuman conditions
                ELSE IF( face(3) == 1 ) THEN                                 ! entire Zmax face
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)     !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO
  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4

    Laplace_rhs = div(u,nlocal,j_lev,meth2)

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF( face(2) == -1 ) THEN                                ! Ymin face, entire face
                Laplace_rhs(iloc(1:nloc)) = 0.0_pr  !Neuman conditions
             ELSE IF( face(2) == 1 ) THEN                            ! Ymax face, entire face
                Laplace_rhs(iloc(1:nloc)) = 0.0_pr
             END IF
          END IF
       END IF
    END DO
    
  END FUNCTION Laplace_rhs

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (MAX(ne,dim+2),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr), DIMENSION (ng) :: p, h1, h2, R, T
    REAL (pr), DIMENSION (ng,Nspec) :: Yspec
    !REAL (pr), DIMENSION (ng) :: p, mu, h1, h2, R, kk, cp, Y1, T 
    !REAL (pr), DIMENSION (Nspec**2) :: bD, gr

    !set up for arbitrary dimensionality
    !bD(1)=bD11
    !bD(2)=bD12
    !bD(3)=bD21
    !bD(4)=bD22
    !gr(1)=gr11
    !gr(2)=gr12
    !gr(3)=gr21
    !gr(4)=gr22
    DO l = 1,Nspec-1
       Yspec(:,l) = u_integrated(:,dim+2+l)/u_integrated(:,1) 
    END DO
    Yspec(:,Nspec) = 1.0_pr - SUM(Yspec(:,1:Nspec-1),DIM=2)
    kk(:)=0.0_pr
    mu(:)=0.0_pr
    cp(:)=0.0_pr
    R(:)=0.0_pr
    DO l=1,Nspec-1
       kk(:) = kk(:)+Yspec(:)*(kk1-kk2)+kk2 !conductivity
    mu(:) = Y1(:)*(mu1-mu2)+mu2 !viscosity
    cp(:) = Y1(:)*(cp1-cp2)+cp2 !specific heat
    R(:) = Ru*(Y1(:)*(1.0_pr/MW1-1.0_pr/MW2)+1.0_pr/MW2) !gas constant
    END DO
    
!p(:) = (gamma-1.0_pr)*( u_integrated(:,dim+2)-0.5_pr*SUM(u_integrated(:,2:1+dim)**2,DIM=2)/u_integrated(:,1) ) ! pressure
    p(:) = (u_integrated(:,dim+2)-0.5_pr*SUM(u_integrated(:,2:1+dim)**2,DIM=2)/u_integrated(:,1))/(cp(:)/R(:)-1.0_pr)! pressure
    T(:) = p(:)/R(:)/u_integrated(:,1)!Temperature
    h1(:) = cp1*T(:)!p(:)/R(:)/u_integrated(:,1)
    h2(:) = cp2*T(:)!p(:)/R(:)/u_integrated(:,1)
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,1,j) = u_integrated(:,1+j) ! rho*u_j
       DO i = 1, dim
          F(:,i+1,j) = u_integrated(:,i+1)*u_integrated(:,j+1)/u_integrated(:,1) ! rho*u_i*u_j
       END DO
       F(:,j+1,j) = F(:,j+1,j) + p(:) ! rho*u_i^2+p
       F(:,dim+2,j) = ( u_integrated(:,dim+2) + p(:) )*u_integrated(:,j+1)/u_integrated(:,1) ! (rho*e+p)*u_j
       F(:,dim+3,j) = Y1(:)*u_integrated(:,j+1) ! rho*Y1*u_j
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v(:,i) = u_integrated(:,1+i) / u_integrated(:,1) ! u_i
       END DO
       !v(:,dim+1) = gamma* p / u_integrated(:,1)  ! T
       v(:,dim+1) = T(:)  ! T
       v(:,dim+2) = Y1(:) ! Y1
       CALL c_diff_fast(v, du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim+2, 1,dim+2) ! du_i/dx_j & dT/dx_j
       !mu(:) = v(:,dim+1)**alpha/Re  ! viscosity / thermal conductivity
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO j = 1, dim
          DO i = 1, dim
             F(:,i+1,j) = F(:,i+1,j) - mu(:)/Re*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
          END DO
          F(:,j+1,j) = F(:,j+1,j) + 2.0_pr/3.0_pr*mu(:)/Re*p(:) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
          DO i = 1, dim
             F(:,dim+2,j) =  F(:,dim+2,j) - mu(:)/Re*( du(i,:,j)+du(j,:,i) )*v(:,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
          END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
          F(:,dim+2,j) =  F(:,dim+2,j) + 2.0_pr/3.0_pr*mu(:)/Re*p(:)*v(:,j) - kk(:)/Re/Pra*du(dim+1,:,j)! mu(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
          F(:,dim+2,j) =  F(:,dim+2,j) - 1.0_pr/Re/Sc* u_integrated(:,1)*du(dim+2,:,j)*(h1(:)*bD(1+Nspec*(j-1))-h2(:)*bD(2+Nspec*(j-1)))
          F(:,dim+3,j) =  F(:,dim+3,j) - 1.0_pr/Re/Sc* u_integrated(:,1)*bD(1+Nspec*(j-1))*du(dim+2,:,j)
       END DO
    END IF
    
    user_rhs = 0.0_pr
    IF (GRAV) THEN    
      shift = (dim+1)*ng   
      user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)-1.0_pr/Fr**2*(u_integrated(:,dim+3)*(gr(1+Nspec*(j-1))-gr(2+Nspec*(j-1)))+u_integrated(:,1)*gr(2+Nspec*(j-1)))
    END IF
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+2,j), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim+2, 1, dim+2) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+3
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (j)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - 1.0_pr/Fr**2*(u_integrated(:,dim+3)*(gr(1+Nspec*(j-1))-gr(2+Nspec*(j-1)))+u_integrated(:,1)*gr(2+Nspec*(j-1))) !gravity term
          shift = (dim+1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - 1.0_pr/Fr**2*(Y1(:)*u_integrated(:,j+1)*(gr(1+Nspec*(j-1))-gr(2+Nspec*(j-1)))+u_integrated(:,j+1)*gr(2+Nspec*(j-1))) !gravity term 
       END IF
    END DO

    !---------------- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

  END FUNCTION user_rhs

! find Jacobian of Right Hand Side of the problem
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
    REAL (pr), DIMENSION (ng,dim+1) :: v, v_prev ! velocity components + temperature
   ! REAL (pr), DIMENSION (ng) :: p, mu, p_prev, mu_prev 
    REAL (pr), DIMENSION (ng) :: p, mu, h1, h2, R, kk, cp, Y1, T, p_prev, mu_prev, h1_prev, h2_prev, R_prev, kk_prev, cp_prev, Y1_prev, T_prev
    !REAL (pr), DIMENSION (Nspec**2) :: bD, gr


    !bD(1)=bD11
    !bD(2)=bD12
    !bD(3)=bD21
    !bD(4)=bD22
    !gr(1)=gr11
    !gr(2)=gr12
    !gr(3)=gr21
    !gr(4)=gr22


    Y1_prev(:) = u_prev(:,dim+3)/u_prev(:,1)
    Y1(:) = -u_prev(:,dim+3)*u(:,1)/u_prev(:,1)**2+u(:,dim+3)/u_prev(:,1)
    kk_prev(:) = Y1_prev(:)*(kk1-kk2)+kk2 !conductivity
    kk(:) = Y1(:)*(kk1-kk2) !conductivity
    mu_prev(:) = Y1_prev(:)*(mu1-mu2)+mu2 !viscosity
    mu(:) = Y1(:)*(mu1-mu2) !viscosity
    cp_prev(:) = Y1_prev(:)*(cp1-cp2)+cp2 !specific heat
    cp(:) = Y1(:)*(cp1-cp2) !specific heat
    R_prev(:) = Ru*(Y1_prev(:)*(1.0_pr/MW1-1.0_pr/MW2)+1.0_pr/MW2) !gas constant
    R(:) = Ru*(Y1(:)*(1.0_pr/MW1-1.0_pr/MW2)) !gas constant

    p_prev(:) = (u_prev(:,dim+2)-0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1))/(cp_prev(:)/R_prev(:)-1.0_pr)! pressure
    p(:) = (u_prev(:,dim+2)-0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1))*(R(:)/(cp_prev(:)-R_prev(:))-R_prev(:)*(cp(:)-R(:))/(cp_prev(:)-R_prev(:))**2)+(u(:,dim+2)+0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1)**2*u(:,1)-SUM(u_prev(:,2:1+dim)*u(:,2:1+dim),DIM=2)/u_prev(:,1))/(cp_prev(:)/R_prev(:)-1.0_pr)
    T_prev(:) = p_prev(:)/R_prev(:)/u_prev(:,1)!Temperature
    T(:) = 1.0_pr/R_prev(:)/u_prev(:,1)*(p(:)-p_prev(:)*(R(:)/R_prev(:)+u(:,1)/u_prev(:,1)))!Temperature
    h1_prev(:) = cp1*T_prev(:)
    h2_prev(:) = cp2*T_prev(:)
    h1(:) = cp1*T(:)
    h2(:) = cp2*T(:)
  

    !p_prev(:) = (gamma-1.0_pr)*( u_prev(:,dim+2)-0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1) ) ! pressure
    !p(:) = (gamma-1.0_pr)*( u(:,dim+2) - SUM(u_prev(:,2:1+dim)*u(:,2:1+dim),DIM=2)/u_prev(:,1) &
    !                            + 0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1)**2*u(:,1) ) ! pressure
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,1,j) = u(:,1+j) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,i+1,j) = -u_prev(:,i+1)*u_prev(:,j+1)/u_prev(:,1)**2*u(:,1) +(u(:,i+1)*u_prev(:,j+1)+u_prev(:,i+1)*u(:,j+1))/u_prev(:,1)
       END DO
       F(:,j+1,j) = F(:,j+1,j) + p(:) ! (rho*u_i^2)'+p'
       F(:,dim+2,j) = ( u(:,dim+2) + p(:) )*u_prev(:,j+1)/u_prev(:,1) & ! ((e+p)*u_j)'
                    + ( u_prev(:,dim+2) + p_prev(:) )*(u(:,j+1)/u_prev(:,1)-u_prev(:,j+1)/u_prev(:,1)**2*u(:,1) )
       F(:,dim+3,j) = Y1(:)*u_prev(:,j+1)+Y1_prev(:)*u(:,j+1)
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v_prev(:,i) = u_prev(:,1+i) / u_prev(:,1) ! u_i
          v(:,i) = u(:,1+i) / u_prev(:,1) - u_prev(:,1+i) / u_prev(:,1)**2 * u(:,1) ! u'_i
       END DO
       v_prev(:,dim+1) = T_prev(:)  ! T
       v(:,dim+1) = T(:)  ! T'
       v_prev(:,dim+2) = Y1_prev(:)  ! Y1
       v(:,dim+2) = Y1(:)  ! Y1'
      ! CALL c_diff_fast(v_prev, du_prev(1:dim+1,:,:), d2u_prev(1:dim+1,:,:), j_lev, ng, meth, 10, dim+1, 1, dim+1) ! du'_i/dx_j & dT'/dx_j
       CALL c_diff_fast(v, du(1:dim+1,:,:), d2u(1:dim+1,:,:), j_lev, ng, meth, 10, dim+1, 1, dim+1) ! du'_i/dx_j & dT'/dx_j
      ! p_prev(:) = du_prev(1,:,1) !reuse of a variable
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du'_i/dx_i
         ! p_prev(:) = p_prev(:) + du_prev(i,:,i) !du'_i/dx_i
       END DO
       DO j = 1, dim
          DO i = 1, dim
             F(:,i+1,j) = F(:,i+1,j) - mu_prev(:)/Re*(du(i,:,j)+du(j,:,i))!mu_prev(:)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
          END DO
          F(:,j+1,j) = F(:,j+1,j) + 2.0_pr/3.0_pr/Re*(mu_prev(:)*p(:)) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
          DO i = 1, dim
             F(:,dim+2,j) =  F(:,dim+2,j) - mu_prev(:)/Re*(du(i,:,j)+du(j,:,i))*v_prev(:,i)! - mu_prev(:)*( du(i,:,j)+du(j,:,i) )*v_prev(:,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
          END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
          F(:,dim+2,j) =  F(:,dim+2,j) + 2.0_pr/3.0_pr/Re*mu_prev(:)*p(:)*v_prev(:,j) - 1.0_pr/Re/Pra*kk_prev(:)*du(dim+1,:,j)!- mu_prev(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
          F(:,dim+2,j) =  F(:,dim+2,j) - 1.0_pr/Re/Sc*u_prev(:,1)*du(dim+2,:,j)*(bD(1+Nspec*(j-1))*h1_prev(:)-bD(2+Nspec*(j-1))*h2_prev(:))
          F(:,dim+3,j) =  F(:,dim+3,j) - 1.0_pr/Re/Sc*bD(1+Nspec*(j-1))*u_prev(:,1)*du(dim+2,:,j) 


       END DO
       ! mu'*(...)_prev
       CALL c_diff_fast(v_prev, du(1:dim+1,:,:), d2u(1:dim+1,:,:), j_lev, ng, meth, 10, dim+1, 1, dim+1) ! du_i/dx_j & dT/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO j = 1, dim
          DO i = 1, dim
             F(:,i+1,j) = F(:,i+1,j) - mu(:)/Re*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu'*S_ij/Re  
          END DO
          F(:,j+1,j) = F(:,j+1,j) + 2.0_pr/3.0_pr/Re*mu(:)*p(:) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
          DO i = 1, dim
             F(:,dim+2,j) =  F(:,dim+2,j) - mu_prev(:)/Re*( du(i,:,j)+du(j,:,i) )*v(:,i) - mu(:)/Re*( du(i,:,j)+du(j,:,i) )*v_prev(:,i) 
          END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
          F(:,dim+2,j) =  F(:,dim+2,j) + 2.0_pr/3.0_pr/Re*mu_prev(:)*p(:)*v(:,j) + 2.0_pr/3.0_pr/Re*mu(:)*p(:)*v_prev(:,j) - 1.0_pr/Re/Pra*kk(:)*du(dim+1,:,j)
          F(:,dim+2,j) =  F(:,dim+2,j) - 1.0_pr/Re/Sc*(u(:,1)*du(dim+2,:,j)*(bD(1+Nspec*(j-1))*h1_prev(:)-bD(2+Nspec*(j-1))*h2_prev(:))+(bD(1+Nspec*(j-1))*h1(:)-bD(2+Nspec*(j-1))*h2(:))*u_prev(:,1)*du(dim+2,:,j))
          F(:,dim+3,j) =  F(:,dim+3,j) - 1.0_pr/Re/Sc*bD(1+Nspec*(j-1))*u(:,1)*du(dim+2,:,j)

       END DO
    END IF
   
   user_Drhs = 0.0_pr
   IF (GRAV) THEN
      shift = (dim+1)*ng
      user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng)-1.0_pr/Fr**2*(u(:,dim+3)*(gr(1+Nspec*(j-1))-gr(2+Nspec*(j-1)))+u(:,1)*gr(2+Nspec*(j-1)))
   END IF
   DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+2,j), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim+2, 1, dim+2) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+2
          shift=(i-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (j)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - 1.0_pr/Fr**2*(u(:,dim+3)*(gr(1+Nspec*(j-1))-gr(2+Nspec*(j-1)))+u(:,1)*gr(2+Nspec*(j-1))) !gravity term
          shift = (dim+1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - 1.0_pr/Fr**2*((Y1_prev(:)*u(:,j+1)+Y1(:)*u_prev(:,j+1) )*(gr(1+Nspec*(j-1))-gr(2+Nspec*(j-1)))+u(:,j+1)*gr(2+Nspec*(j-1))) !gravity term
       END IF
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
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (MAX(ne,dim+2),ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ng,dim+2) :: v_prev ! velocity components + temperature
    REAL (pr), DIMENSION (ng) :: mu_prev, mu_T_prev, p 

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
    DO j = 1, dim
     !  F(:,1,j) = 0.0_pr
       DO i = 1, dim ! (rho*u_i*u_j)'
     !     F(:,i+1,j) = u_prev(:,j+1)/u_prev(:,1)
       END DO
     !  F(:,j+1,j) =  F(:,j+1,j) + u_prev(:,j+1)/u_prev(:,1) - (gamma-1.0_pr)*u_prev(:,j+1)/u_prev(:,1)
     !  F(:,dim+2,j) = gamma*u_prev(:,j+1)/u_prev(:,1)
    END DO
    
    IF(NS) THEN 
       DO i = 1, dim
     !     v_prev(:,i) = u_prev(:,1+i) / u_prev(:,1) ! u_i
       END DO
     !  p(:) = (gamma-1.0_pr)*( u_prev(:,dim+2)-0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1) ) ! pressure
     !  v_prev(:,dim+1) = gamma* p / u_prev(:,1)  ! T
     !  mu_prev(:) = v_prev(:,dim+1)**alpha/Re  ! viscosity / thermal conductivity
     !  mu_T_prev(:) = alpha*v_prev(:,dim+1)**(alpha-1.0_pr)/Re*gamma*(gamma-1.0_pr)/u_prev(:,1)  ! dmu/dT * gamma*(gamma-1)/rho
       ! mu_prev*(...)'
     !  CALL c_diff_fast(v_prev(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim) ! du_i/dx_j & d/dx_j
     !  p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
     !     p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO j = 1, dim
          DO i = 1, dim
     !        F(:,i+1,j) = F(:,i+1,j) + mu_T_prev(:)*u_prev(:,1+i)/u_prev(:,1)*( du(i,:,j)+du(j,:,i) ) 
          END DO
     !     F(:,j+1,j) = F(:,j+1,j) - 2.0_pr/3.0_pr*mu_T_prev(:)*u_prev(:,1+j)/u_prev(:,1)*p(:) 
          DO i = 1, dim
     !        F(:,dim+2,j) =  F(:,dim+2,j) - mu_T_prev(:)*( du(i,:,j)+du(j,:,i) )*v_prev(:,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
          END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
     !     F(:,dim+2,j) =  F(:,dim+2,j) + 2.0_pr/3.0_pr*mu_T_prev(:)*p(:)*v_prev(:,j) 
       END DO
    END IF

    user_Drhs_diag = 0.0_pr
    DO j = 1, dim
     !  CALL c_diff_fast(F(:,1:dim+2,j), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim+2, 1, dim+2) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+2
     !     shift=(i-1)*ng
     !     user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
     !     IF(NS .AND. NSdiag ) THEN
     !        IF(i >=2 .AND. i <= dim+1) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
     !                                                                             + mu_prev(:)/u_prev(:,1)*d2u_diag(:,j)
     !        IF(i == j+1 ) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
     !                                                    + 1.0_pr/3.0_pr*mu_prev(:)/u_prev(:,1)*d2u_diag(:,j)
     !        IF(i == dim+2 ) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
     !                                                               + mu_prev(:)*gamma/Pra/u_prev(:,1)*d2u_diag(:,j)
     !     END IF
       END DO
    END DO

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
!
! Generate statisitics with variables previously defined in this module
!


  END SUBROUTINE user_stats


  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift, itype)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: itype, n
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

  call input_real ('Re',Re,'stop',' Re: Reynolds Number')
  call input_real ('Pra',Pra,'stop',' Pr: Prandtl Number')
 ! call input_real ('gamma',gamma,'stop',' gamma: Specific Heat Ratio')
  call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
  call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
 ! call input_real ('alpha',alpha,'stop',' alpha: power law for both viscosity and conductivity')
 ! call input_real ('T_top',T_top,'stop',' T_top: non-dimensional temperature of the top wall ')
 ! call input_real ('U_wall',U_wall,'stop',' U_wall: non-dimensional velocity of the top wall')
  call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
  call input_real_vector ('gr_in',gr_in,Nspec*dim,'stop','  gr_in: gravity coeffients (i,j:species,xyz)')
  !call input_real ('gr12',gr12,'stop','  gr12: light gravity in y')
  !call input_real ('gr21',gr21,'stop','  gr21: heavy gravity in x')
  !call input_real ('gr22',gr22,'stop','  gr22: heavy gravity in y')
  call input_real_vector ('mu_in',mu_in,Nspec,'stop','  mu_in: viscosities')
  call input_real_vector ('kk_in',kk_in,Nspec,'stop','  kk_in: conductivities')
  call input_real_vector ('cp_in',cp_in,Nspec,'stop','  cp_in: specific heats at constant pressure')
  call input_real_vector ('MW_in',MW_in,Nspec,'stop','  MW_in: molecular weights')
!  call input_real ('mu1',mu1,'stop','  mu1: light viscosity')
!  call input_real ('mu2',mu2,'stop','  mu2: heavy viscosity')
!  call input_real ('kk1',kk1,'stop','  kk1: light conductivity')
!  call input_real ('kk2',kk2,'stop','  kk2: heavy conductivity')
!  call input_real ('cp1',cp1,'stop','  cp1: light specific heat const. pressure')
!  call input_real ('cp2',cp2,'stop','  cp2: heavy specific heat const. pressure')
!  call input_real ('MW1',MW1,'stop','  mw1: light molecular weight')
!  call input_real ('MW2',MW2,'stop','  mw2: heavy molecular weight')
  call input_real ('Ru',Ru,'stop','  Ru: universal gas constant')
  call input_real_vector ('bD_in',bD_in,Nspec*dim,'stop','  bD_in: binary diffusion coefficients (i,j:species,xyz)')
  !call input_real ('bD21',bD21,'stop','  bD21: heavy binary diffusion coefficient in x')
  !call input_real ('bD12',bD12,'stop','  bD12: light binary diffusion coefficient in y')
  !call input_real ('bD22',bD22,'stop','  bD22: heavy binary diffusion coefficient in y')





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
!
! Caluculate additional field variables
!

! Calculate pressure
    IF (dim==1) THEN
  !     u(:,n_var_pressure) = (gamma-1.0_pr)*( u(:,3)-0.5_pr*u(:,2)**2/u(:,1) )
    END IF
    IF (dim==2) THEN
  !     u(:,n_var_pressure) = (gamma-1.0_pr)*(u(:,4)-0.5_pr*(u(:,2)**2+u(:,3)**2)/u(:,1))
    END IF
    IF (dim==3) THEN
  !     u(:,n_var_pressure) = (gamma-1.0_pr)*(u(:,5)-0.5_pr*( u(:,2)**2+u(:,3)**2 &
  !                            +u(:,4)**2 )/u(:,1))
    END IF

 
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
    USE util_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp
    INTEGER :: ie, ie_index
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .TRUE. 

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
  
  DO i = 1, nwlt
     cfl(1:dim) = ABS ( u(i,1:dim) * dt/h_arr(1:dim,i) )
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
  END DO

END SUBROUTINE user_cal_cfl

  !******************************************************************************************
  !************************************* SGS MODEL ROUTINES *********************************
  !******************************************************************************************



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


END MODULE user_case
