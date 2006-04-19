MODULE time_int_cn_mod
  USE misc_vars
  USE wlt_trns_mod
  USE vector_util_mod
  USE elliptic_mod
  USE util_mod
  USE user_case
  IMPLICIT NONE
CONTAINS
!
! Time advancement routines for crank-Nicholson time advancement method 
!



!--************************************************************************ 
!--Begin Crank-Nicolson time step subroutines
!--************************************************************************
SUBROUTINE time_adv_cn (u, p, nwlt_in, t_local)
  USE share_kry
  USE precision
  USE util_vars
  USE pde
  USE penalization
  USE share_consts
  IMPLICIT NONE
  
  INTEGER,                         INTENT (IN)    :: nwlt_in
  REAL (pr),                       INTENT (INOUT) :: t_local
  REAL (pr), DIMENSION (nwlt_in),     INTENT (INOUT) :: p   
  REAL (pr), DIMENSION (nwlt_in,n_integrated), INTENT (INOUT) :: u
 
  INTEGER                         :: k
  REAL (pr)                       :: err
  REAL (pr)                       :: drag, lift
  REAL (pr), DIMENSION (dim)      :: force
  REAL (pr), DIMENSION (nwlt_in)  :: p_b
  REAL (pr), DIMENSION (nwlt_in,n_integrated) :: du, u_big, u_small_1, u_small_2
  REAL (pr), DIMENSION (nwlt,dim) ::  u_force
!  REAL (pr), PARAMETER            :: t_adapt =  2e-02_pr !moved to share_kry, read in as input parameter
  REAL (pr), DIMENSION (:), ALLOCATABLE :: err_mask
  LOGICAL                         :: dt_fix


  REAL (pr) :: err2(1:n_integrated),err3(1:n_integrated) !TEST
  INTEGER :: ierr !TEST
  !
  ! Calculate any SGS model forcing
  ! 
!PRINT * ,'in time_adv_cn before user_sgs_force, u(1:5,4:5) ', u(1:5,4:5)
!PRINT * ,'MINMAX val u(:,4) ', MINVAL(u(:,4)), MAXVAL(u(:,4))
!PRINT * ,'MINMAX val u(:,5) ', MINVAL(u(:,5)), MAXVAL(u(:,5))


 
CALL user_sgs_force(u, nwlt_in )
!begin test convection of scalars (make sure sgsmodel == 0)
!!PRINT *,'TEST convection t_local = ', t_local
!!IF( t_local == 0.0_pr ) THEN
!! u(:,1) = 1.0_pr
!! u(:,2) = 2.0_pr
!! u(:,3) = 3.0_pr

!! u(:,4) =  SIN(x(:,1) - u(1,1)*t_local) + SIN(x(:,2) - u(1,2)*t_local) + SIN(x(:,3) - u(1,3)*t_local)
!! u(:,5) =  SIN(x(:,1) - u(1,1)*t_local) + SIN(x(:,2) - u(1,2)*t_local) + SIN(x(:,3) - u(1,3)*t_local)
!!END IF
!End test convection of scalars
!PRINT * ,'after user_sgs_force, u(1:5,4:5) ', u(1:5,4:5)
!PRINT * ,' set u(:,4) = 1.0, u(:,5) = 2.0 '
!u(:,4) = 1.0_pr
!u(:,5) = 2.0_pr
!PRINT * ,'MINMAX val u(:,4) ', MINVAL(u(:,4)), MAXVAL(u(:,4))
!PRINT * ,'MINMAX val u(:,5) ', MINVAL(u(:,5)), MAXVAL(u(:,5))
!PRINT * ,'MINMAX val sgs_mdl_force(:,n_var_Ilm) ', MINVAL(sgs_mdl_force(:,n_var_Ilm)) ,MAXVAL(sgs_mdl_force(:,n_var_Ilm))
!PRINT * ,'MINMAX val sgs_mdl_force(:,n_var_Imm) ', MINVAL(sgs_mdl_force(:,n_var_Imm)) ,MAXVAL(sgs_mdl_force(:,n_var_Imm))
!end tst



  n = nwlt_in * n_integrated
  ne = n_integrated
  ng = nwlt_in
 
  IF(ALLOCATED(err_mask)) DEALLOCATE (err_mask); ALLOCATE (err_mask(1:nwlt_in));err_mask = 1.0_pr
  IF (imask_obstacle) THEN
     !--Set up mask
     IF(ALLOCATED(penal)) DEALLOCATE (penal); ALLOCATE (penal(1:nwlt_in)); penal = user_chi(nwlt_in,t_local)
     !--Set up mask for error calculation (exclude obstacle)
     err_mask = 1.0_pr-eta*user_chi(nwlt_in,t_local)
  END IF

  !--Allocate array for velocity at previous time step
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep) ; ALLOCATE (u_prev_timestep(1:n)); u_prev_timestep = 0.0_pr

  err = 1e10_pr
  k = 1
  ! May need to do this for restart?? DG   IF (t-t_begin>=t_adapt .AND. .NOT. first_loop_after_restart ) THEN !--Adaptive time step
  IF (t-t_begin>=t_adapt  ) THEN !--Adaptive time step
     PRINT *,'------------------------------Adaptive time step ----------------------------'
     DO WHILE (err>tol3)
        !--Calculate solution with time step 2*dt
        IF (k==1) THEN
           du = 0.0_pr
           p_b = p
		   PRINT *,'-- Calculate solution with time step 2*dt -- '
           dt = dt*2.0_pr ; CALL time_step_cn (u, u_big, du, p_b, u_force, nwlt_in) ; dt = dt/2.0_pr
           dt_fix = .TRUE.
        ELSE
           dt = dt/2.0_pr
           u_big = u_small_1
           dt_fix = .FALSE.
        END IF
     
        !--Calculate solution with time step dt
        p = p_b
		PRINT *,'-- Calculate solution with time step dt -- '
        CALL time_step_cn (u, u_small_1, du, p, u_force, nwlt_in)
        p_b = p

        !--Calculate another time step dt
		PRINT *,'-- Calculate another time step dt -- '
        CALL time_step_cn (u_small_1, u_small_2, du, p, u_force, nwlt_in)
        
        !--Calculate error
        IF (imask_obstacle) THEN
!           err = SQRT(SUM(SUM((u_big-u_small_2)**2,2)*dA*err_mask))/2.0_pr !--L2 error
!normalized by area as per Nicholas suggestion 02072005
		   err = SQRT(SUM(SUM((u_big-u_small_2)**2,2)*dA*err_mask))/(SUM(dA*err_mask)*2.0_pr) !--L2 error
        ELSE
           !original  err = SQRT(SUM(SUM((u_big-u_small_2)**2,2)*dA*err_mask))/(SUM(dA*err_mask)*6.0_pr) !--L2 error
           !err = SQRT(SUM(SUM((u_big-u_small_2/MAX(ABS(u_big),tol3))**2,2)*dA*err_mask))/(SUM(dA*err_mask)*6.0_pr) !--L2 error
           
		   DO ierr =1,n_integrated
               err3(ierr) = &
                  SQRT(SUM( (u_big(:,ierr)-u_small_2(:,ierr))**2.0_pr*dA*err_mask)/MAX(tol3,SUM(u_small_2(:,ierr)**2.0_pr*dA*err_mask))) !--L2 error 
               PRINT *,'Relative error ', ierr ,  err3(ierr)
           END DO
		   err = MAXVAL( err3 )
           PRINT *,'Using Relative Error '
        END IF


        WRITE (6,'("Time iteration ", i3,1x,"dt = ",es8.2, " L2 error = ",es8.2)') k, dt, err
        k = k+1
     END DO
     IF (imask_obstacle) THEN
        u = (2.0_pr**2*u_small_2-u_big)/(2.0_pr**2-1.0_pr) !--Richardson extrapolation (assume local second-order)
     ELSE
        u = (2.0_pr**3*u_small_2-u_big)/(2.0_pr**3-1.0_pr) !--Richardson extrapolation (assume local third-order)
     END IF
     t_local = t_local + 2.0_pr*dt
     IF(err<tol3/2.0_pr) THEN
        dt = 1.25_pr*dt
		PRINT *,'Increasing dt by 25%'
        dt_fix = .FALSE.
     END IF
  ELSE !--Non-adaptive time step
     PRINT *,'---------------------------Non-adaptive time step ----------------------------'
     du = 0.0_pr
     CALL time_step_cn (u, u, du, p, u_force, nwlt_in)
     t_local = t_local + dt
  END IF

  IF (imask_obstacle .AND. dt_fix) THEN !--Calculate force
     CALL user_cal_force (u_force, nwlt_in, t, force, drag, lift, 0)
     WRITE (6,'("Drag = ", es9.2, 1x, "Lift = ", es9.2)') drag, lift
     OPEN  (11, FILE = TRIM(file_gen)//'_drag', FORM='formatted', STATUS='old', POSITION='append')
     WRITE (11,'(3(es15.8,1x))') t, drag, lift
     CLOSE (11)
  END IF

  ! setup intial mapping for location of variables in field array u
  CALL map_veloc_timesteps

!PRINT * ,'End of time_adv_cn, u(1:5,4:5) ', u(1:5,4:5)
!PRINT * ,'MINMAX val u(:,4) ', MINVAL(u(:,4)), MAXVAL(u(:,4))
!PRINT * ,'MINMAX val u(:,5) ', MINVAL(u(:,5)), MAXVAL(u(:,5))


!!PRINT *,'TEST convection t_local = ', t_local
!!PRINT * ,'linf error u(:,4) - analytical soln ', &
!!  MAXVAL(ABS( u(:,4) -  (SIN(x(:,1) - u(1,1)*t_local) + SIN(x(:,2) - u(1,2)*t_local) + SIN(x(:,3) - u(1,3)*t_local))))
!!PRINT * ,'linf error u(:,5) - analytical soln', &
!!  MAXVAL(ABS( u(:,5) -  (SIN(x(:,1) - u(1,1)*t_local) + SIN(x(:,2) - u(1,2)*t_local) + SIN(x(:,3) - u(1,3)*t_local))))

END SUBROUTINE time_adv_cn

SUBROUTINE time_step_cn (u_in, u_out, du, p, u_force, nwlt_in)
  USE share_kry
  USE precision
  USE util_vars
  USE pde
  USE share_consts
  USE user_case
  IMPLICIT NONE

  INTEGER,                         INTENT (IN)   :: nwlt_in
  REAL (pr), DIMENSION (nwlt_in),     INTENT(INOUT) :: p
  REAL (pr), DIMENSION (nwlt_in,n_integrated), INTENT(IN)    :: u_in
  REAL (pr), DIMENSION (nwlt_in,n_integrated), INTENT(OUT)   :: u_out
  REAL (pr), DIMENSION (nwlt_in,n_integrated), INTENT(INOUT) :: du
  REAL (pr), DIMENSION (nwlt,dim), INTENT(INOUT) :: u_force

  INTEGER                         :: ie, shift
  INTEGER, PARAMETER              :: meth=1


  !--Save old velocity in shared variable
  DO ie = 1, ne
     shift = (ie-1)*ng
     u_prev_timestep(shift+1:shift+ng) = u_in(:,ie)
  END DO
!PRINT *,'sgs_mdl_force(1:10,n_var_Ilm) ',sgs_mdl_force(1:10,n_var_Ilm)
!PRINT *,'sgs_mdl_force(1:10,n_var_Imm) ',sgs_mdl_force(1:10,n_var_Imm)

  !--Non-solenoidal step
  PRINT *,'---------------Non-solenoidal step---------------------'
  CALL BiCGSTAB (j_lev, nwlt_in, n_integrated, 1000, meth, 0, tol1, du, &
	 user_rhs(u_in,p), Lcn, Lcn_diag)

!TEST
!DO ie = 1, ne
!   PRINT *, 'time_step_cn ie  MINMAX u_in ', ie, MINVAL( u_in(:,ie) ), MAXVAL( u_in(:,ie) )
!    PRINT *, 'time_step_cn ie  MINMAX u_out ', ie, MINVAL( u_in(:,ie) + du(:,ie) ), MAXVAL( u_in(:,ie) + du(:,ie) )
!END DO

  !--Save velocity for force calculation
  u_force(:,1:dim) = u_in(:,1:dim) + du(:,1:dim)

  !--Projection step
  PRINT *,'---------------Projection step---------------------'
  CALL user_project (du, p, nwlt_in, meth)
  u_out = u_in + du




  !
  !--Ensure u has zero mean
  !
  IF( zero_mean ) THEN
	DO ie = 1, dim
		u_out(:,ie) = u_out(:,ie) - SUM(u_out(:,ie)*dA)/sumdA
	END DO
  END IF
END SUBROUTINE time_step_cn

  FUNCTION Lcn (jlev, u, nlocal, ne_local, meth, clip)
    USE precision
    USE sizes
    USE pde
	USE share_kry
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth, clip
    INTEGER :: i, ii, ie, shift
    REAL (pr), DIMENSION (nlocal*ne_local) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lcn
    REAL (pr), DIMENSION (nlocal*ne_local) :: Jac

    Jac = user_Drhs(u, u_prev_timestep, nlocal, ne_local, meth)
    DO ie = 1, ne_local
       shift = (ie-1) * nlocal
       Lcn(shift+1:shift+Nwlt_lev(jlev,0)) = u(shift+1:shift+Nwlt_lev(jlev,0))/dt - Jac(shift+1:shift+Nwlt_lev(jlev,0))/2.0_pr
    END DO

    !--Set operator on boundaries
    IF(SUM(nbnd) /= 0) CALL user_algebraic_BC (Lcn, u, nlocal, ne_local, jlev, meth)
  END FUNCTION Lcn

  FUNCTION Lcn_diag (jlev, u, nlocal, ne_local, meth, clip)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth, clip
    INTEGER :: ie, shift
    REAL (pr), DIMENSION (nlocal*ne_local) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lcn_diag
    REAL (pr), DIMENSION (nlocal*ne_local) :: Jac_diag

    Jac_diag = user_Drhs_diag (u, meth)
    DO ie = 1, ne_local
       shift = nlocal * (ie-1)
       Lcn_diag(shift+1:shift+Nwlt_lev(jlev,0)) = 1.0_pr/dt - Jac_diag(shift+1:shift+Nwlt_lev(jlev,0))/2.0_pr
    END DO

    !--Set operator on boundaries
    IF(SUM(nbnd) /= 0) CALL user_algebraic_BC (Lcn_diag, u, nlocal, ne_local, jlev, meth)
  END FUNCTION Lcn_diag

END MODULE time_int_cn_mod

!* CVS Log
!* $Log: time_int_cn.f90,v $
!* Revision 1.2  2006/01/04 20:42:26  dan
!* Updated arguments to  user_Drhs(u, u_prev_timestep, nlocal, ne_local, meth)
!* to match Olegs case file
!*
!*    Rename user_BC to
!*     user_algebraic_BC
!*
!* Revision 1.1  2005/10/26 16:54:34  dan
!* New head for wavelet code with both tree and lines dbs
!*
!* Revision 1.17  2005/06/29 16:51:45  dan
!* -- still working LDM model
!*    I implemented a relative error for time tolerance in time_int_cn.f90
!*   and in BICGSTAB in elliptic_solve_3d.f90
!*
!* Revision 1.16  2005/06/15 22:33:58  dan
!* --Added post_process/convert_output  and manual and results (empty) directories
!*
!* Revision 1.15  2005/06/13 23:10:04  dan
!* --working on LAgrangian mdl..
!*
!* Revision 1.14  2005/06/06 16:49:53  dan
!* -- merging in Giuliano's local dynamic model case.
!*
!* Revision 1.13  2005/06/03 16:54:05  dan
!* -- merging in Giuliano's local dynamic model case.
!*
!* Revision 1.12  2005/06/02 20:24:48  dan
!* -- in main,  changed it to calculate grid and test mask if sgsmodel >= 1
!*    was >1 (this is safer because const Cs needs filter in some cases..)
!*
!*      !
!*      ! Setup up any model filter masks needed
!*      !
!*      IF(  sgsmodel >= 1 .OR. ExplicitFilter .OR. ExplicitFilterNL ) THEN
!*
!* -- moved sgs_model routines into the case file. The routine  user_sgs_force()
!*    is called at the beginning of the time step from time_adv_cn().
!*
!* -- moved usitlity routines
!*
!* -- main, for restart, initial inverse transform now done in adapt_grid.
!*    Also u_old wasn't allocated correctly for restart in wrk version.
!*    I fixed this.
!*    BUT there is still a problem with restart for the case_isoturb..?
!*
!* -- wavelet_3d_wrk.f90
!*    changed adapt_grid() for correct restart. Now all of routine is
!*    used in restart.
!*
!* -- moved sij() to vector_util.f90
!*
!* -- moved wlt_filt_wmask(), make_mdl_filts(),mdl_filt() to util_3d.f90
!*
!* -- added global logical  first_loop_after_restart which is set true for the
!*    first loop after restart. I thought this might be needed for solver on
!*    restart. But not sure yet.
!*
!* -- added routine reverse_endian.f used in reversing byte ordering.
!*    This is currently not used yet.
!*
!* Revision 1.11  2005/05/23 16:26:09  dan
!* -- changed Check_Exact_Soln() to print both abs and relative error.
!*
!* -- gmres()  added two new tolerance variable read from input file
!*     tol_gmres - used in iteration loop as tolerance for gmres
!*     tol_gmres_stop_if_larger - if true and the current error is larger then the last error gmres exits the iteration loop.
!*
!* -- added print statements in time integration routines to better follow it running
!*
!* Revision 1.10  2005/04/19 22:23:46  dan
!* -added input variable t_adapt used in time integration cn method.
!*  if t > t_adapt then adaptive time step is used...
!*
!* Revision 1.9  2005/03/15 22:11:38  dan
!* fix c_wlt_trns() in wavelet_3d_lines.f90 (It was nto putting data in db first
!*
!* Revision 1.8  2005/02/25 17:40:45  dan
!* -- Changes merged from Oleg, 2/24/2005
!*
!*  - case_vortex_timeint_cn.f90 updated to better variable names, ne-> nelocal ...
!*
!*
!* - wlt_3d_main.f90
!*    made calculation on area general for any dim
!*
!* Revision 1.7  2005/02/23 15:33:53  dan
!*
!* -- renamed u_b to u_prev_timestep
!*
!* -- implemented c_diff_fast along an array of variables
!*  - To do this I broke c_diff_fast into two routines.
!*     c_diff_fast_db does the deriviatives directly out of the db.
!*     c_diff_fast loads variables in to the db and then calls
!*     c_diff_fast_db().
!*
!* Revision 1.6  2005/02/14 18:15:58  dan
!* Added inpuit flag Zero_Mean
!*  if true a zero mean is imposed for first three variables (currently velocity).
!* This is only applied to time_int_cn method for now.
!*
!* Fixed error in interpolate that didn't zero out db for levels j_in to j_out if
!* j_in < j_out . This only effects db_lines version
!*
!* Added diff_aux2_db to do derivative in case j==j_in from c_diff_fast (db_lines version)
!*
!* Revision 1.5  2005/02/10 03:20:31  dan
!* changed error check to use L2 norm
!*
!* Revision 1.4  2005/02/07 16:00:20  dan
!* normalized L2 error by the area as per Nicholas suggestion (DG)
!*
!* Revision 1.3  2005/02/02 16:18:15  dan
!* working on new wavelet_lines weights() routine
!* I had to rename nwtl to nwlt_in in many routines becasue it confliced with
!* global nwlt. This needs to be changed to just use the global version (from shar_vars)
!*
!* Revision 1.2  2005/01/31 19:58:58  dan
!* -modified case_vortex_timeint_cn.f90 to run 2d and 3d correctly
!*
!* -default_util.f90 missing comma in write statement cause it not to compile on IBM
!*
!* -io_3d.f90 commented out a check that did not take into account additional variables
!*
