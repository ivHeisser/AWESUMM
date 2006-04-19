MODULE user_case
! CASE 2/3 D Vortex array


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
  n_time_levels = 3  !--3 time levels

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
  WRITE (u_variable_names(4), u_variable_names_fmt) 'Velocity_u_@tm1  '
  WRITE (u_variable_names(5), u_variable_names_fmt) 'Velocity_v_@tm1  '
  WRITE (u_variable_names(6), u_variable_names_fmt) 'Velocity_w_@tm1  '
  WRITE (u_variable_names(7), u_variable_names_fmt) 'Velocity_u_@tm2  '
  WRITE (u_variable_names(8), u_variable_names_fmt) 'Velocity_v_@tm2  '
  WRITE (u_variable_names(9), u_variable_names_fmt) 'Velocity_w_@tm2  '
  WRITE (u_variable_names(10), u_variable_names_fmt) 'Pressure  '
  WRITE (u_variable_names(11), u_variable_names_fmt) 'Vorticity_u  '
  WRITE (u_variable_names(12), u_variable_names_fmt) 'Vorticity_v  '
  WRITE (u_variable_names(13), u_variable_names_fmt) 'Vorticity_w  '
  ELSE IF(dim == 2) THEN
  WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
  WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
  WRITE (u_variable_names(3), u_variable_names_fmt) 'Velocity_u_@tm1  '
  WRITE (u_variable_names(4), u_variable_names_fmt) 'Velocity_v_@tm1  '
  WRITE (u_variable_names(5), u_variable_names_fmt) 'Velocity_u_@tm2  '
  WRITE (u_variable_names(6), u_variable_names_fmt) 'Velocity_v_@tm2  '
  WRITE (u_variable_names(7), u_variable_names_fmt) 'Pressure  '
  WRITE (u_variable_names(8), u_variable_names_fmt) 'Vorticity_u  '
  WRITE (u_variable_names(9), u_variable_names_fmt) 'Vorticity_v  '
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
  n_var_adapt(1:2,0) = .TRUE. !--Initially adapt on integrated variables at first time level
  n_var_adapt(1:2,1) = .TRUE. !--After first time step adapt on 
                              !--integrated variables at first time level
  n_var_adapt(3,0:1) = .FALSE.! z component == 0 initially, do not adapt to it

  
  n_var_interpolate(1:10,0) = .TRUE. !Variables that need to be interpoleted to new adapted grid at each time step
  n_var_interpolate(1:10,1) = .TRUE. !Variables that need to be interpoleted to new adapted grid at each time step
   
  !
  ! setup which components we have an exact solution for
  !
  n_var_exact_soln(1:3,0:1) = .TRUE.
  if(dim == 3 )n_var_exact_soln(3,0:1) = .TRUE.

   
  !
  ! setup which variables we will save the solution
  !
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
! nwlt       - number of active wavelets   
! ieq        - total number of equations
! t          - time of current time step 
! l_n_var_exact_soln_index - index into the elements of u for which we need to 
!                            find the exact solution
SUBROUTINE  user_exact_soln (u, nwlt,  t_local, l_n_var_exact_soln)  
  USE precision
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (nwlt,n_var_exact), INTENT (INOUT) :: u
  LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
  INTEGER :: i



  !u component of velocity
  u(:,1) = -COS(x(:,1))*SIN(x(:,2))*EXP(-2.0_pr*t_local)
  !v component of velocity
  u(:,2) =  SIN(x(:,1))*COS(x(:,2))*EXP(-2.0_pr*t_local)
  !w component of velocity
  IF(dim == 3) u(:,3) = 0.0_pr


  WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nwlt
! do i=1,nwlt
!    WRITE(*,'( "i="  i5.5, 1x , "X", 2(f30.20,1x) )')  i, x(i,1), u(i,1)   
!    WRITE(*,'( "i="  i5.5, 1x , "Y", 2(f30.20,1x) )')  i, x(i,2), u(i,2)   
!    WRITE(*,'( "i="  i5.5, 1x , "Z", 2(f30.20,1x) )')  i, x(i,3), u(i,3)   
! end do

END SUBROUTINE  user_exact_soln

SUBROUTINE user_initial_conditions (u, nwlt, ieq, t_local)
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN) :: t_local

INTEGER :: i !TEST

! do i=1,nwlt
!    WRITE(*,'( "i="  i5.5, 1x , "X", 2(f30.20,1x) )')  i, x(i,1)  
!    WRITE(*,'( "i="  i5.5, 1x , "Y", 2(f30.20,1x) )')  i, x(i,2)  
!    WRITE(*,'( "i="  i5.5, 1x , "Z", 2(f30.20,1x) )')  i, x(i,3)  
! end do

  u(:,1) = -COS(x(:,1))*SIN(x(:,2))*EXP(-2.0_pr*t_local)
  u(:,2) =  SIN(x(:,1))*COS(x(:,2))*EXP(-2.0_pr*t_local)
  IF(dim == 3) THEN
     u(:,3) = 0.0_pr
  END IF


 WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nwlt
! do i=1,nwlt
!    WRITE(*,'( "i="  i5.5, 1x , "X", 2(f30.20,1x) )')  i, x(i,1), u(i,1)   
!    WRITE(*,'( "i="  i5.5, 1x , "Y", 2(f30.20,1x) )')  i, x(i,2), u(i,2)   
!    WRITE(*,'( "i="  i5.5, 1x , "Z", 2(f30.20,1x) )')  i, x(i,3), u(i,3)   
! end do

END SUBROUTINE user_initial_conditions


SUBROUTINE user_boundary_conditions  (u, nwlt, ieq, t_local)
  USE precision
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt, ieq
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  INTEGER :: i,ii,ix,iy,ib
  REAL (pr) ::   xloc,yloc,zloc !used in 3D angular convection

 
  !
  ! There are periodic BC conditions
  !

 END SUBROUTINE user_boundary_conditions


!
! make the penelization mask
FUNCTION user_chi ( nwlt, t_local )
  USE precision
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (nwlt) :: user_chi
  REAL (pr), INTENT (IN) :: t_local
  user_chi = 0.0_pr

  !
  ! There is no obstacle
  !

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
SUBROUTINE user_additional_vars( t_local, flag )
  USE PRECISION
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE field
  USE wlt_trns_mod
  USE vector_util_mod
  IMPLICIT NONE
  REAL (pr), INTENT (IN) ::  t_local
  INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop


  ! Calculate the vorticity if we are inthe main integration loop and we
  ! are saving the solution
  ! 
  IF (flag == 1 .AND. t  > twrite ) THEN 


     CALL cal_vort (u(:,n0:n0+dim-1), u(:,n_var_vorticity:n_var_vorticity+3-MOD(dim,3)-1), nwlt)

     CALL c_wlt_trns ( &
		  u(:,n_var_vorticity:n_var_vorticity+3-MOD(dim,3)-1), n_var, &
		  n_var_vorticity,n_var_vorticity+3-MOD(dim,3)-1 , HIGH_ORDER, WLT_TRNS_FWD)
  END IF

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
SUBROUTINE user_scales(use_default, u, nwlt, ieq, l_n_var_adapt , l_n_var_adapt_index, &
     scl, scl_fltwt) !add
  USE precision
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (1:nwlt,1:ieq), INTENT (IN) :: u
  LOGICAL , INTENT (IN) :: l_n_var_adapt(ieq)
  INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ieq)
  REAL (pr), DIMENSION (1:ieq), INTENT (INOUT) :: scl
  REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
  
  !
  ! Ignore the output of this routine and use default scales routine
  !
  use_default = .TRUE. 

END SUBROUTINE user_scales


SUBROUTINE user_set_dt (use_default, u, n, cfl)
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

	FUNCTION user_rhs (u, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: user_rhs

	    user_rhs = 0.0_pr
	END FUNCTION user_rhs

	! find Jacobian of Right Hand Side of the problem
	FUNCTION user_Drhs (u, u_b, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u, u_b
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: user_Drhs

		user_Drhs = 0.0_pr
	END FUNCTION user_Drhs

END MODULE user_case
