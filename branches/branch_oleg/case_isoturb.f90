MODULE user_case 
!
! Case isotropic decaying turbulence
! Dan Goldstein 11/30/2004
!

  !
  ! n_var_db must be set to
  !   Count( Union (n_var_adapt, n_var_interpolate))
  ! This is the total number of variable that either are used for adaptation
  ! criteria or need to be interpolated to new grid at each time step
  !
  INTEGER , PARAMETER :: n_var_db = 10 



  !
  ! case specific variables
  !
  INTEGER n_var_vorticity ! start of vorticity in u array


CONTAINS


! setup anything
! specific to the case being run
! called from setup_pde_meth2( )
!
! This is where we setup general parameters in the begining of a run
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
  PRINT * ,'CASE ISOTURB '
  PRINT *, '*****************************************************'
 
   n_integrated = dim
  n_time_levels = 3  !--3 time levels

  n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

  n_var_additional = 1 + dim !--1 pressure at one time level +  vorticity (2 to dim+1)
  n_var = n_var_time_levels + n_var_additional !--Total number of variables

  n_var_exact = dim !--One exact solution for u,v,w

  n_var_vorticity = n_var_time_levels + 2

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

  ! setup which components we will base grid adaptation on.
  ! Adapt on the 3 velocity components
  n_var_adapt(1:n_integrated,0) = .TRUE. !--Initially adapt on integrated variables at first time level
  n_var_adapt(1:n_integrated,1) = .TRUE. !--After first time step adapt on 
                                         !--integrated variables at first time level

  
  n_var_interpolate(1:10,0) = .TRUE. !Variables that need to be interpoleted to new adapted grid at each time step
  n_var_interpolate(1:10,1) = .TRUE. !Variables that need to be interpoleted to new adapted grid at each time step
   
  !
  ! setup which components we have an exact solution for
  !
  n_var_exact_soln(1:3,0:1) = .FALSE.

   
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

  ! There is no exact solution


 
END SUBROUTINE  user_exact_soln

SUBROUTINE user_initial_conditions (u, nwlt, ieq, t_local)
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN) :: t_local
  character (LEN = 256) :: filename 

  INTEGER :: fmt 

  
  !
  ! Initial conditions read from DNS data file whos name is supplied in the input file
  ! 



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
!
SUBROUTINE user_stats ( u ,j_mn, startup_flag)
  USE precision
  USE pde
  USE sizes
  USE fft_module
  USE spectra_module
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: u
  INTEGER , INTENT (IN) :: j_mn 
  INTEGER , INTENT (IN) :: startup_flag
  CHARACTER (LEN=256)  :: filename
! CHARACTER (LEN=256)             :: file_out
  INTEGER outputfileUNIT
  REAL (pr) :: area !area of domain to normalize dA
  REAL (pr) :: ttke
  INTEGER count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask

  filename = 'results/'//TRIM(file_gen)//'case_isoturb.log'
  PRINT *,' user_stats, logging to :', filename

  IF( ALLOCATED(dA) ) THEN
     area =  (xyzlimits(2,1)- xyzlimits(1,1)) * &
          (xyzlimits(2,2)- xyzlimits(1,2)) * &
          (xyzlimits(2,3)- xyzlimits(1,3)) 

     ttke = 0.5_pr * SUM( (dA(:)/area)*(u(:,1)**2 + u(:,2)**2 + u(:,3)**2 ))


     IF( ALLOCATED(u_g_mdl_gridfilt_mask ) ) THEN
        count_u_g_mdl_gridfilt_mask = INT( SUM(u_g_mdl_gridfilt_mask) )
     ELSE
        count_u_g_mdl_gridfilt_mask = -1
     ENDIF

     IF( ALLOCATED(u_g_mdl_testfilt_mask ) ) THEN
        count_u_g_mdl_testfilt_mask = INT(  SUM(u_g_mdl_testfilt_mask) )
     ELSE
        count_u_g_mdl_testfilt_mask = -1
     ENDIF

     

     ! Find the TKE if the dA weights have been allocated (and it is
     ! assumed that if they are allocated they have been calculated)
     PRINT *,' USER_STATS'
     PRINT *,'***********************************************'
     PRINT *,' (Approximate) TKE =', ttke
     PRINT *,' Smagorinski Mdl. Coeff. Cs = ', Cs
     PRINT *,' total_resolved_diss = ',total_resolved_diss
     PRINT *,' total_sgs_diss = ',total_sgs_diss
     
     PRINT *,' # points on grid filt mask = ', count_u_g_mdl_gridfilt_mask
     PRINT *,' # points on test filt mask = ', count_u_g_mdl_testfilt_mask
     PRINT *,'***********************************************'
     PRINT *,''

     outputfileUNIT = 157
     OPEN (UNIT = outputfileUNIT, FILE =filename, STATUS='unknown',&
          POSITION='APPEND')
     write(UNIT=outputfileUNIT,ADVANCE='YES', &
          FMT='( ''% Time tke Cs total_resolved_diss total_sgs_diss count_u_g_mdl_gridfilt_mask count_u_g_mdl_testfilt_mask '')' )
     write(UNIT=outputfileUNIT,ADVANCE='YES' , &
          FMT='(  5(e15.7 , '' '') , 2(i15 , '' ''))' ) &
          t, ttke, Cs  , total_resolved_diss , total_sgs_diss ,&
          count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
     CLOSE(UNIT = outputfileUNIT)
  END IF
!!$ ttke = 1.0_pr
!!$  Cs  = 1.0_pr
!!$     write(*, &
!!$          FMT='( ''% Time tke Cs '')' )
!!$     write(*, &
!!$          FMT='(  3(e15.7 , '' '') )' ) &
!!$          t, ttke, Cs  
!!$stop
END SUBROUTINE user_stats

!!$!
!!$! Calculate any statitics
!!$!
!!$SUBROUTINE user_stats_XXX ( u , filename ,j_mn)
!!$  USE precision
!!$  USE pde
!!$  USE sizes
!!$  USE fft_module
!!$  USE spectra_module
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: u
!!$  CHARACTER (LEN=*) , INTENT (IN) :: filename
!!$!  CHARACTER (LEN=256)             :: file_out
!!$  INTEGER :: j_mn 
!!$!  INTEGER :: it_local !iteration
!!$
!!$  LOGICAL , SAVE :: start = .TRUE.
!!$  REAL (pr) ::  pi2
!!$  REAL (pr) :: field(nxyz(1)+2,nxyz(2)+1,nxyz(3)+1,3)
!!$  REAL (pr) :: the_tke, the_int_length,total_diss
!!$  INTEGER   :: i, io_status
!!$  !CHARACTER (LEN=LEN(filename))  :: filename2
!!$
!!$  !* Initialize fft's on the first call
!!$  pi2 = 8.0D0 *atan(1.0D0 )
!!$
!!$  IF( start ) THEN
!!$     print *,' In user_stats  initializing fft''s '
!!$     CALL init_fft(nxyz(1),nxyz(2),nxyz(3),pi2,pi2,pi2, .true. )
!!$  END IF
!!$
!!$  !CALL test_fft()
!!$  !stop
!!$
!!$  ! Save the  flat u array  into the field 
!!$  field = 0.0_pr
!!$  DO i=1,nwlt
!!$     field(indx(i,1)+1,indx(i,2)+1,indx(i,3)+1,1) = u(i,1)
!!$  END DO
!!$  DO i=1,nwlt
!!$     field(indx(i,1)+1,indx(i,2)+1,indx(i,3)+1,2) = u(i,2)
!!$  END DO
!!$  DO i=1,nwlt
!!$     field(indx(i,1)+1,indx(i,2)+1,indx(i,3)+1,3) = u(i,3)
!!$  END DO
!!$
!!$  CALL rtoft(field(:,:,:,1))
!!$  CALL rtoft(field(:,:,:,2))
!!$  CALL rtoft(field(:,:,:,3))
!!$
!!$  CALL print_spectra2(field(:,:,:,1),field(:,:,:,2),field(:,:,:,3),&
!!$       TRIM(filename)//"it"//it_string//'.spectra',nxyz(1),nxyz(2),nxyz(3),the_tke,total_diss )
!!$
!!$!  CALL tke( field(:,:,:,1),field(:,:,:,2),field(:,:,:,3), the_tke, the_int_length )
!!$  PRINT *,' '
!!$  PRINT *,'******************* Turbulent statistics ******************* '
!!$  PRINT *,'* TKE                = ', the_tke
!!$  PRINT *,'* TKE real space     = ', SUM( Da*(u(:,1)**2 +u(:,2)**2 + u(:,3)**2) )
!!$
!!$  PRINT *,'* Total Dissipation  = ', total_diss
!!$  PRINT *,'******************* End Turbulent statistics *************** '
!!$  PRINT *,' '
!!$
!!$  ! make sure that any log files exist, and if not create them.
!!$  !filename2 = TRIM(filename)//'.turb.stats'
!!$  CALL open_file(TRIM(filename)//'.turb.stats', it, 13, 1, .TRUE., .TRUE.)
!!$
!!$  IF( start ) WRITE(13,'("% time iteration tke total_dissipation ")')
!!$
!!$  WRITE(13,'(E12.5,1x,I10,1x,3(E12.5,1x) )') t,it,the_tke,total_diss
!!$  CLOSE (13)
!!$     
!!$  start = .FALSE.
!!$
!!$END SUBROUTINE user_stats_XXX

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

     CALL c_wlt_trns (  &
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
