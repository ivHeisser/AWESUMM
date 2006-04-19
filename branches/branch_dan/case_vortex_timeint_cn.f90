MODULE user_case
  ! CASE 2/3 D Vortex array

  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE wlt_vars

  !
  ! case specific variables
  !
  INTEGER n_var_vorticity ! start of vorticity in u array
  INTEGER n_var_pressure  ! start of pressure in u array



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
  SUBROUTINE  user_setup_pde () 
    USE precision
    USE share_consts
    USE pde
    USE util_mod
    IMPLICIT NONE
    INTEGER :: i

    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE VORTEX ARRAY '
    PRINT *, '*****************************************************'

    n_integrated = dim
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1 + dim !--1 pressure at one time level +  vorticity (2 to dim+1)
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = dim !--One exact solution for u,v,w

    n_var_vorticity = n_var_time_levels + 2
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
       WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
       WRITE (u_variable_names(3), u_variable_names_fmt) 'Velocity_w_@t  '
       WRITE (u_variable_names(4), u_variable_names_fmt) 'Pressure  '
       WRITE (u_variable_names(5), u_variable_names_fmt) 'Vorticity_u  '
       WRITE (u_variable_names(6), u_variable_names_fmt) 'Vorticity_v  '
       WRITE (u_variable_names(7), u_variable_names_fmt) 'Vorticity_w  '
    ELSE IF(dim == 2) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
       WRITE (u_variable_names(3), u_variable_names_fmt) 'Pressure  '
       WRITE (u_variable_names(4), u_variable_names_fmt) 'Vorticity_u  '
       WRITE (u_variable_names(5), u_variable_names_fmt) 'Vorticity_v  '
    END IF


    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
	n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:2,0)     = .TRUE. !--Initially adapt on u,v integrated variables at first time level

    n_var_adapt(1:2,1)     = .TRUE. !--After first time step adapt on 

    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
	n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:2,0) = .TRUE.  

	!Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var_pressure,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
	n_var_exact_soln = .FALSE. !intialize
    n_var_exact_soln(1:dim,0:1) = .TRUE.
 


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
    USE precision
    USE share_consts
    USE pde
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i



    !u component of velocity
    u(:,1) = -COS(x(:,1))*SIN(x(:,2))*EXP(-2.0_pr*t_local)
    !v component of velocity
    u(:,2) =  SIN(x(:,1))*COS(x(:,2))*EXP(-2.0_pr*t_local)
    !w component of velocity
    IF(dim == 3) u(:,3) = 0.0_pr


    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal
   

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local)
    USE precision
    USE pde
    USE share_consts
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), INTENT (IN) :: t_local

    INTEGER :: i !TEST



    u(:,1) = -COS(x(:,1))*SIN(x(:,2))*EXP(-2.0_pr*t_local)
    u(:,2) =  SIN(x(:,1))*COS(x(:,2))*EXP(-2.0_pr*t_local)
    IF(dim == 3) THEN
       u(:,3) = 0.0_pr
    END IF

    !
	! Set Mean flow
	!
	Umn = 0.0_pr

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
  SUBROUTINE user_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    USE precision
    USE share_consts
    USE pde
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, ii, shift
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u

    

    DO ie = 1, ne_local
       shift = (ie-1) * nlocal
       CALL c_diff_fast (u(shift+1:shift+nlocal), du, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
       DO ii = 1, 2*dim
          IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                  u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !--Dirichlet
             
          ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary  (x==xmax)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                  u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !--Dirichlet
             
          ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary (y==ymin)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                  u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !--Dirichlet
             
          ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary  (y==ymax)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                  u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !--Dirichlet
             
          ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) - &
                  u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !--Mixed
             
          ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) + &
                  u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !--Mixed
          END IF
       END DO
    END DO
  END SUBROUTINE user_BC

  SUBROUTINE user_BC_diag (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    USE precision
    USE share_consts
    USE pde
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, ii, shift
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u



    DO ie = 1, ne_local
       shift = (ie-1) * nlocal
!PRINT *,'CAlling c_diff_diag from user_BC_diag()'

       CALL c_diff_diag (du, d2u, jlev, nlocal, meth, meth, 10)
       DO ii = 1, 2*dim
          IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !--Dirichlet
                               
          ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary  (x==xmax)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !--Dirichlet
             
          ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary (y==ymin)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !--Dirichlet
             
          ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary  (y==ymax)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !--Dirichlet
             
          ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) - 1.0_pr !--Mixed
             
          ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
             Lu(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) + 1.0_pr !--Mixed
          END IF
       END DO
    END DO
  END SUBROUTINE user_BC_diag



  SUBROUTINE user_rhs_BC (rhs, ne_local, nlocal)
    !--Sets rhs for boundary conditions
    USE precision
    USE share_consts
    USE pde
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, ii, shift

    DO ie = 1, ne_local
       shift = (ie-1) * nlocal
       DO ii = 1, 2*dim
          IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary
             rhs(shift+lv_bnd(2,ii,j_lev):shift+lv_bnd(3,ii,j_lev)) = 0.0_pr
          ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
             rhs(shift+lv_bnd(2,ii,j_lev):shift+lv_bnd(3,ii,j_lev)) = 0.0_pr
          ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
             rhs(shift+lv_bnd(2,ii,j_lev):shift+lv_bnd(3,ii,j_lev)) = 0.0_pr
          ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
             rhs(shift+lv_bnd(2,ii,j_lev):shift+lv_bnd(3,ii,j_lev)) = 0.0_pr
          ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary
             rhs(shift+lv_bnd(2,ii,j_lev):shift+lv_bnd(3,ii,j_lev)) = 0.0_pr 
          ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary
             rhs(shift+lv_bnd(2,ii,j_lev):shift+lv_bnd(3,ii,j_lev)) = 0.0_pr
          END IF
       END DO
    END DO
  END SUBROUTINE user_rhs_BC


  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth, clip)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth, clip
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, iclip, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.

    meth1 = meth + 2
    meth2 = meth + 4
    IF (SUM(nbnd) == 0) THEN
       iclip = 1
    ELSE 
!!$ iclip = (mxyz(1)-1+prd(1))*(mxyz(2)/2-1+prd(2)) + mxyz(1)/2+prd(1)
       iclip = lv_intrnl(jlev) + 1 + mxyz(2)/2
    END IF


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
       Laplace(shift+1:shift+lv_intrnl(jlev)) = d2u( (ie-1)*dim+idim ,1:lv_intrnl(jlev),1)
       DO idim = 2,dim
          Laplace(shift+1:shift+lv_intrnl(jlev)) = Laplace(shift+1:shift+lv_intrnl(jlev)) + &
				d2u((ie-1)*dim+idim ,1:lv_intrnl(jlev),idim)
       END DO

       !--Boundary points (incorporate compatible boundary conditions as part of operator)
       IF(SUM(nbnd) /= 0) THEN
          DO ii = 1, 2*dim
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN !--Left boundary
                Laplace(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                Laplace(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(ie,lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),1)
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                Laplace(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(ie,lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),2)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                Laplace(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(ie,lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),2)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN
                !--Front boundary
                Laplace(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(ie,lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1.AND. dim==3) THEN
                !--Behind boundary
                Laplace(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(ie,lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)
             END IF
          END DO
       END IF
       !-- Clipping one point
       IF (clip == 1) Laplace(shift+iclip)= u(iclip)
    END DO
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth, clip)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth, clip
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, iclip, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    meth1 = meth + 2
    meth2 = meth + 4

    IF (SUM(nbnd) == 0) THEN
       iclip = 1
    ELSE 
!!$ iclip = (mxyz(1)-1+prd(1))*(mxyz(2)/2-1+prd(2)) + mxyz(1)/2 +prd(1)
       iclip = lv_intrnl(jlev) + 1 + mxyz(2)/2
    END IF

!PRINT *,'IN Laplace_diag, ne_local = ', ne_local

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       !--- div(grad)
!PRINT *,'CAlling c_diff_diag from Laplace_diag() '
!PRINT *,'--- jlev, nlocal, meth1, meth2', jlev, nlocal, meth1, meth2

       CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -11)

       Laplace_diag(shift+1:shift+lv_intrnl(jlev)) = d2u(1:lv_intrnl(jlev),1) + d2u(1:lv_intrnl(jlev),2)
       IF (dim==3) Laplace_diag(shift+1:shift+lv_intrnl(jlev)) = &
            Laplace_diag(shift+1:shift+lv_intrnl(jlev))+d2u(1:lv_intrnl(jlev),3)

       !--Boundary points
       IF(SUM(nbnd) /= 0) THEN
          DO ii = 1, 2*dim
             IF (ibnd(ii) == 1 .AND. ibc(1)==1) THEN !--Left boundary
                Laplace_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                Laplace_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),1)
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                Laplace_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),2)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                Laplace_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),2)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN
                !--Front boundary
                Laplace_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN
                !--Behind boundary
                Laplace_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)
             END IF
          END DO
       END IF
       !-- Clipping one point
       IF (clip == 1) Laplace_diag(shift+iclip) = 1.0_pr
    END DO
  END FUNCTION Laplace_diag



  FUNCTION user_rhs (u_integrated,p)
    USE precision
    USE sizes
    USE pde
    USE share_kry
	USE vector_util_mod
	USE field
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,ne) :: du, d2u
    REAL (pr), DIMENSION (ng,ne)    :: dp


!    dp = grad (u(1:nwltMbc,n_var_pressure), ng, j_lev, meth+2)
    dp = grad (p, ng, j_lev, meth+2)

	CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, 1, 11, ne, 1, ne)

    !--Form right hand side of Navier-Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng
          !CALL c_diff_fast(u_integrated(shift+1:shift+ng), du, d2u, j_lev, ng, 1, 11, 1, 1, 1)
          user_rhs(shift+1:shift+ng) = - (u_integrated(:,2)+Umn(1))*du(ie,:,1) - &
			  (u_integrated(:,2)+Umn(2))*du(ie,:,2) + nu*SUM(d2u(ie,:,:),2) - dp(:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng
          !CALL c_diff_fast(u_integrated(shift+1:shift+ng), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
          user_rhs(shift+1:shift+ng) = - (u_integrated(:,1)+Umn(1))*du(ie,:,1) - (u_integrated(:,2)+Umn(2))*du(ie,:,2) - &
			  (u_integrated(:,3)+Umn(3))*du(ie,:,3) &
               + nu*SUM(d2u(ie,:,:),2) - dp(:,ie)
       END DO
    END IF

    !--Set operator on boundaries
    IF(SUM(nbnd) /= 0) CALL user_rhs_BC (user_rhs, ne, ng)
  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    USE share_kry
    USE precision
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,ne) :: du  ! 1st derivatives for u and u_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,ne) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,ne) :: du_dummy ! passed when only calculating 1st derivative.

    IF ( TYPE_DB == DB_TYPE_WRK ) THEN
       ! find 1st and 2nd deriviative of u and
       CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 11, ne , 1, ne )
!du(1:ne,:,:) = dub(1:ne,:,:) 
       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast(u_prev_timestep_loc, du(ne+1:2*ne,:,:), du_dummy(1:ne,:,:), j_lev, ng, meth, 10, ne , 1, ne )

    ELSE !db
       ! Load u and u_prev_timestep in to db
       ! update the db from u
       ! u(:, mn_var:mx_var) -> db%u(db_offset:mx_var-mn_var+1)
       ! db_offset = 1 
       CALL update_db_from_u(  u       , ng ,ne  , 1, ne, 1  ) !Load u
       CALL update_db_from_u(  u_prev_timestep_loc , ng ,ne  , 1, ne, ne+1  ) !Load u_prev_timestep_loc offset in db by ne+1

       ! find 1st and 2nd deriviative of u and
       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast_db(du, d2u, j_lev, ng, meth, 11, 2*ne,&
		1,   &  ! MIN(mn_varD,mn_varD2)
		 2*ne,&  ! MAX(mx_varD,mx_varD2)
                 1,   &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
                 2*ne,&  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
                 1 ,  &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
                 ne   )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.



    END IF
	!CALL c_diff_fast_db(du_b, du_b, j_lev, ng, meth, 10, ne, 1, ne) !find 1st derivative u_b

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng

          !CALL c_diff_fast(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = - (u_prev_timestep_loc(:,1)+Umn(1))*du(ie,:,1) - &
			(u_prev_timestep_loc(:,2)+Umn(2))*du(ie,:,2) + &
			 nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,1)*du(ie,:,1) - u(:,2)*du(ie,:,2) 
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng

          !CALL c_diff_fast(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = - (u_prev_timestep_loc(:,1)+Umn(1))*du(ie,:,1) - &
			(u_prev_timestep_loc(:,2)+Umn(2))*du(ie,:,2) &
               - (u_prev_timestep_loc(:,3)+Umn(3))*du(ie,:,3) + nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) &
			- u(:,3)*du(ne+ie,:,3)
       END DO
    END IF
  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (u, meth)
    USE share_kry
    USE precision
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: u
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,ne) :: du_dummy ! passed when only calculating 1st derivative.

    CALL c_diff_fast(u_prev_timestep, du_prev_timestep, du_dummy, j_lev, ng, meth, 10, ne, 1, ne)

	!
	! does not rely on u so we can call it once here
	!
	shift = 0 !tmp
	CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 11)

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng

          !CALL c_diff_diag(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift+1:shift+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
			(u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - du_prev_timestep(ie,:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng
!PRINT *,'CAlling c_diff_diag from user_Drhs_diag()'
          !CALL c_diff_diag(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift+1:shift+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
			 (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) - &
             (u_prev_timestep(2*ng+1:3*ng)+Umn(3))*du(:,3) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - du_prev_timestep(ie,:,ie)
       END DO
    END IF
  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    USE precision
    USE pde
	USE vector_util_mod
    USE elliptic_mod
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f


    !--Make u divergence free
    dp = 0.0_pr
	f = div(u(:,1:dim),nlocal,j_lev,meth+4)
    CALL Linsolve (dp, f , tol2, nlocal, 1, Laplace, Laplace_diag)  !
    u = u - grad(dp, nlocal, j_lev, meth+2)
    p = p + dp/dt
  END SUBROUTINE user_project

  FUNCTION user_chi (nlocal, t_local )
    USE precision
    USE pde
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
    USE precision
    USE pde
    USE sizes
    USE fft_module
    USE spectra_module
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: u

  END SUBROUTINE user_stats


  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift, itype)
    !--Calculates drag and lift on obstacle using penalization formula
    USE precision
    USE pde
    USE share_consts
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
    USE PRECISION
    USE share_consts
    USE pde
    USE sizes
    USE share_kry
    IMPLICIT NONE



  END SUBROUTINE user_read_input

  !
  ! Read input from "case_name"_geometry.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input_geometry()
    USE PRECISION
    USE share_consts
    USE pde
    USE sizes
    USE share_kry
    IMPLICIT NONE



  END SUBROUTINE user_read_input_geometry



  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( flag )
    USE PRECISION
    USE share_consts
    USE pde
    USE sizes
    USE share_kry
    USE field
    USE wlt_trns_mod
    USE vector_util_mod
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop


    ! Calculate the vorticity if we are in the main integration loop and we
    ! are saving the solution
    ! 
	! NOTE we do not calculate vorticity in initial adaptation because
	! derivatives are not setup yet (to save memmory)
	! This should be changed eventually DG
	!
    IF (flag == 1 .AND. t  > twrite ) THEN 


       CALL cal_vort (u(:,n0:n0+dim-1), u(:,n_var_vorticity:n_var_vorticity+3-MOD(dim,3)-1), nwlt)

    END IF
PRINT * ,'Calc Vort '

  END SUBROUTINE user_additional_vars


  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    USE PRECISION
    USE share_consts
    USE pde
    USE sizes
    USE share_kry
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop



  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(use_default, u, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE precision
    USE pde
    IMPLICIT NONE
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

  END SUBROUTINE user_scales


  SUBROUTINE user_set_dt (use_default, u, n, cfl)
    USE precision
    USE pde
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER,                    INTENT (IN) :: n
    REAL (pr),                  INTENT (IN) :: cfl
    REAL (pr), DIMENSION (n,n_integrated), INTENT (IN) :: u

    INTEGER   :: i, j, k
    INTEGER   :: ix, iy, iz
    REAL (pr) :: dt_new, dtx, dty,dtz, floor, hx, hy, hz

    use_default = .FALSE. ! Use the results of this user version of set_dt


    dt_new = 1.0e12_pr
    floor = 1.0e-12_pr
    DO j = 1, j_lev-1
       DO k = lv(j)+1, lv(j+1)
          i  = nlv(1,k)
          ix = nlv(2,k)
          iy = nlv(3,k)
          iz = nlv(4,k)
          hx = MAX ( xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1) - xx(ix,1), xx(ix,1) - xx(MAX(ix-2**(j_lev-j-1),0),1) )
          hy = MAX ( xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2) - xx(iy,2), xx(iy,2) - xx(MAX(iy-2**(j_lev-j-1),0),2) )
          IF(dim==3) THEN
             hz = MAX ( xx(MIN(iz+2**(j_lev-j-1),nxyz(3)),3) - xx(iz,3), xx(iz,3) - xx(MAX(iz-2**(j_lev-j-1),0),3) )
          END IF
          IF (ABS (u(i,1)+Umn(1)) > floor) THEN
             dtx = cfl * hx / ABS (u(i,1)+Umn(1))
          ELSE 
             dtx = 1.0_pr/floor
          END IF
          IF (ABS (u(i,2)+Umn(2)) > floor) THEN
             dty = cfl * hy / ABS (u(i,2)+Umn(2))
          ELSE 
             dty = 1.0_pr/floor
          END IF
          IF(dim==3) THEN
             IF (ABS (u(i,3)+Umn(3)) > floor) THEN
                dtz = cfl * hz / ABS (u(i,3)+Umn(3))
             ELSE 
                dtz = 1.0_pr/floor
             END IF
          END IF
          IF (dim==3) THEN
             dt_new = MIN (dt_new, dtx, dty, dtz)
          ELSE
             dt_new = MIN (dt_new, dtx, dty)
          END IF
       END DO
    END DO

    dt = MIN (dt_new, 1.1_pr * dt,dtmax)


  END SUBROUTINE user_set_dt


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
  USE precision
  USE pde
  USE vector_util_mod
  USE util_mod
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
  USE precision
  USE pde
  USE vector_util_mod
  USE util_mod
  USE field
  IMPLICIT NONE

  INTEGER,                         INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

END SUBROUTINE  user_sgs_force


END MODULE user_case
