MODULE user_case
! CASE ifn cases using krylov solver
! these could be seperated into different case modules

! set the actual case being run
INTEGER ifn = 1 

CONTAINS



!--************************************************************************
!--Setup any parameters specific to the pde being solved 
!--************************************************************************
SUBROUTINE user_setup_pde 
  USE precision
  USE pde
  IMPLICIT NONE

  IF (ifn == -1) THEN
     IF( dim == 3 ) THEN
        n_integrated    = 2 ! this can be 1 or 2 for 3D
     ELSE
        n_integrated    = 1 ! this can be 1 for 2D
     END IF

   ELSE IF (ifn == 0) THEN
     n_integrated    = 1

  ELSE IF (ifn == 1) THEN
     n_integrated    = 1

  ELSE IF (ifn == 2) THEN
     n_integrated    = 2

  ELSE IF (ifn == 3) THEN ! angular convection
     n_integrated    = 1

  ELSE IF (ifn == 4) THEN ! 3D linear convection
     IF( dim /= 3 ) THEN
        PRINT *, 'Error, 3D linear convection equation is chosen but dim == 2! Exiting... '
        stop
     END IF 

     n_integrated    = 2 ! this can be 1 or 2 for 3D

  ELSE IF (ifn == 5) THEN ! 3D angular convection

     ! NOT FINISHED WITH THIS CASE
     print *, 'Case ifn == 5 is not finished yet, Exiting ...'
     STOP


     IF( dim /= 3 ) THEN
        PRINT *, 'Error, 3D angular convection equation is chosen but dim == 2! Exiting... '
        stop
     END IF 
     n_integrated    = 1

     t00 = t_begin ! 
  END IF

  ! For all test cases
  n_var_exact = dim !--One exact solution
  n_time_levels = 1  !--3 time levels
  n_var_time_levels = n_time_levels * n_integrated !--Number of equations 

  n_nonintegrated = 0 !--1 pressure at one time level
  n_var = n_var_time_levels + n_nonintegrated !--Total number of variables

  !--Allocate logical arrays 
  ALLOCATE (n_var_adapt(1:n_var,0:1), n_var_exact_soln(1:n_var,0:1), n_var_save(1:n_var))
  ALLOCATE (n_var_adapt_index(1:n_var,0:1), n_var_exact_soln_index(1:n_var,0:1), n_var_save_index(1:n_var))
  n_var_adapt = .FALSE. ; n_var_exact_soln = .FALSE. ; n_var_save = .FALSE.
  n_var_adapt_index = 0; n_var_exact_soln_index = 0; n_var_save_index = 0

  n_var_adapt(1:n_integrated,0) = .TRUE. !--Initially adapt on integrated variables at first time level
  n_var_adapt(1:n_integrated,1) = .TRUE. !--After first time step adapt on 
                                         !--integrated variables at first time level

  n_var_exact_soln(1:n_integrated,0) = .TRUE.
  n_var_exact_soln(1:n_integrated,1) = .TRUE.


  n_var_save(1:n_integrated) = .TRUE.

  ALLOCATE (u_variable_names(1:n_var) )
  ! blank out u_variable_names(ie)

  u_variable_names(:) = ' '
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
  ELSE IF(dim == 2) THEN
  WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
  WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
  END IF

END SUBROUTINE  user_setup_pde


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
 

  IF( flag == 1 ) THEN ! in main integration loop

     !--Calculate force
     !Check this if statement
     !     IF ((ifn==10 .OR. ifn==20)  .AND. INT (t/dtforce) > 0 .AND. ABS (t - INT (t/dtforce)*dtforce) < dt) THEN
     IF ( imask_obstacle .AND. (ifn==10 .OR. ifn==20 .OR.  ifn == 999 )) THEN
        IF( ifn == 999 ) THEN
           CALL user_cal_force (u(:,n0:n0+dim-1), nwlt, t, force, drag, lift, 0)
        ELSE
           CALL cal_force (u(:,n0:n0+dim-1), nwlt, t, force, drag, lift, 0)
        END IF
        IF (wlog) WRITE (6,'("Drag = ", es11.4, 1x, "Lift = ", es11.4)') drag, lift
        lc = INDEX (file_gen, ' ') - 1
        OPEN  (11, FILE ='results/'//TRIM(file_gen)//'_drag', FORM='formatted', STATUS='old', POSITION='append')
        WRITE (11,'(3(es15.8,1x))') t, drag, lift
        CLOSE (11)
     END IF
  END IF

END SUBROUTINE user_scalar_vars


! routines for obstacle in flow
SUBROUTINE cal_mean (u, n, eenergy, oomega)
  !--Calculates mean energy and vorticity
  USE precision
  USE pde
  IMPLICIT NONE
  
  INTEGER,                    INTENT (IN)  :: n
  REAL (pr), DIMENSION (n,dim)               :: u
  REAL (pr),                  INTENT (OUT) :: eenergy, oomega

  REAL (pr), DIMENSION (n) :: w



  eenergy = 0.5_pr * SUM(dA*((u(:,1)+Umn(1))**2+(u(:,2)+Umn(2))**2))/SUM(dA) !--Mean energy

  CALL cal_vort (u, w, n) !--Calculate vorticity
  oomega = 0.5_pr * SUM(dA*w**2)/SUM(dA) !--Mean vorticity
END SUBROUTINE cal_mean


SUBROUTINE cal_force (u, n, t_local, force, drag, lift, itype)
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

  INTEGER   :: i, idim
  REAL (pr) :: norm, vol



  IF (dim==2) THEN
     norm = (2.0_pr*rho) * DOT_PRODUCT(Umn,Umn)/2.0_pr !--2D cylinder (disk)
  ELSE IF (dim==3 .AND. ifn==10) THEN
     norm = (2.0_pr*rho)*(xyzlimits(2,3)-xyzlimits(1,3)) * DOT_PRODUCT(Umn,Umn)/2.0_pr !--3D cylinder
  ELSE IF (dim==3 .AND. ifn==20) THEN
     norm = pi*rho**2 * DOT_PRODUCT(Umn,Umn)/2.0_pr !--Sphere
  END IF

  IF (itype == 0) THEN !--Penalization formula
     DO idim = 1, dim
        force(idim) = SUM(penal*dA*(u(:,idim)+Umn(idim)-Uo(idim)))
!!$        force(idim) = Integrate(penal*(u(:,idim)+Umn(idim)-Uo(idim)),n)
     END DO
     drag = ( force(1) * COS (theta) + force(2) * SIN (theta)) / norm
     lift = (-force(1) * SIN (theta) + force(2) * COS (theta)) / norm
  ELSE
     WRITE (6,'("INCORRECT FORCE CALCULATION TYPE")')
  END IF

  !--Test weights routine
  WRITE (6,'("Calculated volume with weights    = ",es11.4)') SUM(penal*dA*eta)
  IF (dim==3 .AND. ifn ==10 ) THEN
     vol = pi*rho**2*(xyzlimits(2,3)-xyzlimits(1,3))
  ELSE IF (dim==3 .AND. ifn ==20 ) THEN 
     vol = 4.0_pr/3.0_pr*pi*rho**3
  ELSE IF (dim==2) THEN
     vol = pi*rho**2
  END IF
  WRITE (6,'("Actual volume                     = ",es11.4)') vol
  WRITE (6,'("Calculated volume with integrate  = ",es11.4)') Integrate(eta*penal,n)
END SUBROUTINE cal_force




SUBROUTINE cal_strain (u, s, nwlt)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (nwlt,3) :: u, du1, du2, d2u
  REAL (pr), DIMENSION (nwlt), INTENT (OUT) :: s



  IF( dim == 2 ) THEN
     CALL c_diff_fast (u(:,2), du2, d2u, j_lev, nwlt, 0, 10)
     CALL c_diff_fast (u(:,1), du1, d2u, j_lev, nwlt, 0, 10)
     s = ABS (du2(:,1) + du1(:,2))
  ELSE IF (dim == 3) THEN
     PRINT *, ' Cal_strain needs to be updated for 3D, exiting ...'
     stop

     
  END IF
END SUBROUTINE cal_strain
! END routines for obstacle in flow

!--************************************************************************
!--Set Maximum Allowable Time Step
!--************************************************************************
!
! This needs to be updated for 3D and to match the right arguments
!
SUBROUTINE user_set_dt (u, n, ieq, ddt, cfl, ddtmax, dtwrite)
  USE precision
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN)  :: n, ieq
  REAL (pr), INTENT (INOUT) :: ddt
  REAL (pr), INTENT (IN) :: cfl, ddtmax, dtwrite
  REAL (pr), DIMENSION (n, ieq), INTENT (IN) :: u
  REAL (pr), DIMENSION (n,dim) :: du, d2u
  INTEGER :: i,j,k
  INTEGER :: ix,iy
  REAL (pr) :: hx, hy



  ddt = 1.0e12_pr
  IF (ifn == 0) THEN
     !CALL c_diff_fast (u(1:n,1), du, d2u, j_lev, n, 1, 10)
     DO j = 1, j_lev-1
        DO k = lv(j)+1, lv(j+1)
           i = nlv(1,k)
           ix   = nlv(2,k)
           iy   = nlv(3,k)
           hx= MAX(xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1)-xx(ix,1),xx(ix,1)-xx(MAX(ix-2**(j_lev-j-1),0),1) )
           hy= MAX(xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2)-xx(iy,2),xx(iy,2)-xx(MAX(iy-2**(j_lev-j-1),0),2) )
           ddt= MIN( hx / MAX( MIN( ABS( u(i,1) * COS (theta) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u(i,1) * SIN (theta) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
        END DO
     END DO
  ELSE IF (ifn == 1) THEN !linear convection
     !CALL c_diff_fast (u(1:n,1), du, d2u, j_lev, n, 1, 10)
     DO j = 1, j_lev-1
        DO k = lv(j)+1, lv(j+1)
           i = nlv(1,k)
           ix   = nlv(2,k)
           iy   = nlv(3,k)
           hx= MAX(xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1)-xx(ix,1),xx(ix,1)-xx(MAX(ix-2**(j_lev-j-1),0),1) )
           hy= MAX(xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2)-xx(iy,2),xx(iy,2)-xx(MAX(iy-2**(j_lev-j-1),0),2) )
           ddt= MIN( hx / MAX( MIN( ABS( u0 * COS (theta) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u0 * SIN (theta) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
        END DO
     END DO
  ELSE IF (ifn == 2) THEN
     !CALL c_diff_fast (u(1:n,1), du, d2u, j_lev, n, 1, 10)
     DO j = 1, j_lev-1
        DO k = lv(j)+1, lv(j+1)
           i = nlv(1,k)
           hx= MAX(xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1)-xx(ix,1),xx(ix,1)-xx(MAX(ix-2**(j_lev-j-1),0),1) )
           hy= MAX(xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2)-xx(iy,2),xx(iy,2)-xx(MAX(iy-2**(j_lev-j-1),0),2) )
           ddt= MIN( hx / MAX( MIN( ABS( u(i,1) * COS (theta) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u(i,1) * SIN (theta) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
           ddt= MIN( hx / MAX( MIN( ABS( u(i,2) * COS (theta1) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u(i,2) * SIN (theta1) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
        END DO
     END DO
  ELSE IF (ifn == 3) THEN  ! angular convection
 !DG NEEDS TO BE UPDATED 
     !CALL c_diff_fast (u(1:n,1), du, d2u, j_lev, n, 1, 10)
     DO j = 1, j_lev-1
        DO k = lv(j)+1, lv(j+1)
           i = nlv(1,k)
           ix   = nlv(2,k)
           iy   = nlv(3,k)
           hx= MAX(xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1)-xx(ix,1),xx(ix,1)-xx(MAX(ix-2**(j_lev-j-1),0),1) )
           hy= MAX(xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2)-xx(iy,2),xx(iy,2)-xx(MAX(iy-2**(j_lev-j-1),0),2) )
           ddt= MIN( hx / MAX( MIN( ABS( u0 * theta * MAXVAL(x(:,2)) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u0 * theta * MAXVAL(x(:,1)) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
        END DO
     END DO
  ELSE IF (ifn == 4) THEN ! 3d linear convection
     !note THIS IS NOT UPDATED FOR 3D. It needs to be fixed DG..
     !CALL c_diff_fast (u(1:n,1), du, d2u, j_lev, n, 1, 10)
     DO j = 1, j_lev-1
        DO k = lv(j)+1, lv(j+1)
           i = nlv(1,k)
           ix   = nlv(2,k)
           iy   = nlv(3,k)
           hx= MAX(xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1)-xx(ix,1),xx(ix,1)-xx(MAX(ix-2**(j_lev-j-1),0),1) )
           hy= MAX(xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2)-xx(iy,2),xx(iy,2)-xx(MAX(iy-2**(j_lev-j-1),0),2) )
           ddt= MIN( hx / MAX( MIN( ABS( u0 * COS (theta) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u0 * SIN (theta) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
        END DO
     END DO
  ELSE IF (ifn == 5) THEN ! 3d angular convection
     !note THIS IS NOT UPDATED FOR 3D. It needs to be fixed DG..
     !CALL c_diff_fast (u(1:n,1), du, d2u, j_lev, n, 1, 10)
     DO j = 1, j_lev-1
        DO k = lv(j)+1, lv(j+1)
           i = nlv(1,k)
           ix   = nlv(2,k)
           iy   = nlv(3,k)
           hx= MAX(xx(MIN(ix+2**(j_lev-j-1),nxyz(1)),1)-xx(ix,1),xx(ix,1)-xx(MAX(ix-2**(j_lev-j-1),0),1) )
           hy= MAX(xx(MIN(iy+2**(j_lev-j-1),nxyz(2)),2)-xx(iy,2),xx(iy,2)-xx(MAX(iy-2**(j_lev-j-1),0),2) )
           ddt= MIN( hx / MAX( MIN( ABS( u0 * COS (theta) ), 1.e12_pr ), 1.e-16_pr ), &
                    hy / MAX( MIN( ABS( u0 * SIN (theta) ), 1.e12_pr ), 1.e-16_pr ), ddt )  
        END DO
     END DO
  END IF
  ddt = MIN (cfl*ddt, ddtmax, 0.5_pr*dtwrite  )

END SUBROUTINE user_set_dt


SUBROUTINE user_initial_conditions (u, nwlt, ieq, t_local)
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN) :: t_local


			   IF ( ifn >= Base_case_meth2 ) THEN
				  PRINT *,'  Initial Conditions from Solving System of Equations for meth2 undefined.. Exiting'
				  STOP
			   END IF

			   CALL elliptic_rhs (f(1:nwlt,1:n_integrated), nwlt, n_integrated, t)
			   CALL BC  (f(1:nwlt,1:n_integrated), nwlt, n_integrated, t)


			   !--Set weights for area/volume associated with each wlt collocation point
			   IF(ALLOCATED(dA)) DEALLOCATE (dA)
			   ALLOCATE (dA(1:nwlt))
			   CALL weights(nwlt)

			   CALL Linsolve (u(1:nwlt,1:n_integrated), f(1:nwlt,1:n_integrated), tol, nwlt, &
					n_integrated, Lu, Lu_diag)


END SUBROUTINE user_initial_conditions


!--********************************  
! Arguments
! u         - field on adaptive grid
! nwlt      - number of active points
! ieq       - number of equations
! t         - current time
!
! Global variables used
! ifn       -  equation to use
! x()
! xO
! y0
!--********************************
SUBROUTINE user_initial_conditions(u, nwlt, ieq, t_local)
  USE precision
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt, ieq
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  INTEGER :: i,ii,ix,iy,ib
  REAL (pr) ::   xloc,yloc,zloc !used in 3D angular convection
 
 

  ! set Initial Conditions
     IF (ifn == -1) THEN
        IF( dim == 2 ) THEN
           u(:,1) = 1.0_pr+exp(-0.5_pr/nu*( (x(:,1)-x0)**2 + (x(:,2)-y0)**2 ) ) 
        ELSE IF( dim == 3 ) THEN
           u(:,1) = 1.0_pr+exp(-0.5_pr/nu*( (x(:,1)-x0)**2 + (x(:,2)-y0)**2 + (x(:,3)-z0)**2 ) ) 
           IF ( n_integrated == 2 ) THEN
              u(:,2) = 1.0_pr+exp(-0.5_pr/nu1*( (x(:,1)-x1)**2 + (x(:,2)-y1)**2 + (x(:,3)-z1)**2 ) )
           END IF
        END IF
!!$        u(:,2) = 1.0_pr+exp(-0.5_pr/nu1*( (x(:,1)-x1)**2 + (x(:,2)-y1)**2 ) )
!!$        u(:,1) =cos(pi*nu*(x(:,1)-x0))*cos(pi*nu*(x(:,2)-y0))
!!$        u(:,2) =cos(pi*nu1*(x(:,1)-x1))*cos(pi*nu1*(x(:,2)-y1))
!!$        u(:,1) = exp(-0.5_pr/nu *( (SIN(pi*(x(:,1)-x0)))**2 + (SIN(pi*(x(:,2)-y0)))**2 ) ) 
!!$        u(:,2) = exp(-0.5_pr/nu1*( (SIN(pi*(x(:,1)-x1)))**2 + (SIN(pi*(x(:,2)-y1)))**2 ) ) 
     ELSE IF (ifn == 0) THEN
        nub = nu
        DO i = 1,nwlt
           u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
        END DO
     ELSE IF (ifn == 1) THEN !linear convection
        u(:,1) = exp(-0.5_pr/nu*( (x(:,1)-x0-u0*COS (theta)*t_local)**2 + (x(:,2)-y0-u0*SIN (theta)*t_local)**2 ) ) 

!        u(:,1) = exp(-0.5_pr/nu*( (x(:,1)-x0-u0*COS (theta)*COS (theta1)*t)**2 + (x(:,2)-y0-u0*COS (theta)*SIN (theta1)*t)**2 ) + (x(:,3)-z0-u0*SIN (theta)*t)**2 ) ) 

     ELSE IF (ifn == 2) THEN
        nub = nu
        DO i = 1,nwlt
           u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
        END DO
        nub = nu1
        DO i = 1,nwlt
           u(i,2) = u_burgers (x(i,1) * COS (theta1) + x(i,2) * SIN (theta1), t_local)
        END DO
     ELSE IF (ifn == 3) THEN !angular convection
        u(:,1) = exp(-0.5_pr/nu*( (x(:,1)-u0* theta*t_local)**2 + &
             (x(:,2)-u0* (-theta)*t_local)**2 ) ) 
     ELSE IF (ifn == 4) THEN !3D linear convection
        u(:,1) = exp(-0.5_pr/nu*( (x(:,1)-x0-u0*COS (theta)*t_local)**2 + &
             (x(:,2)-y0-u0*SIN (theta)*t_local)**2 + &
             (x(:,3)-z0-u0*SIN (theta)*t_local)**2 ) )
        IF ( n_integrated == 2 ) THEN
           u(:,2) = exp(-0.5_pr/nu*( (x(:,1)-x0-u0*COS (theta1)*t)**2 + &
                (x(:,2)-y0-u0*SIN (theta1)*t_local)**2 + &
                (x(:,3)-z0-u0*SIN (theta1)*t_local)**2 ) ) 
        END IF
     ELSE IF (ifn == 5) THEN !3D angular convection
        xloc = -r0*COS(omega*(t_local-t00))*SIN(phi) - &
             r0*SIN(omega*(t_local-t00))*SIN(theta)*COS(phi) +&
             S*COS(theta)*COS(phi)
        yloc =  r0*COS(omega*(t_local-t00))*COS(phi) - &
             r0*SIN(omega*(t_local-t00))*SIN(theta)*SIN(phi) +&
             S*COS(theta)*SIN(phi)
        zloc = r0*SIN(omega*(t_local-t00))*COS(theta) + S*SIN(theta)

        u(:,1) = A/(t_local + (nu1/nu))**(3/2) * &
             exp(( (x(:,1)-xloc)**2 + (x(:,2)-yloc)**2 + &
             (x(:,3)-zloc)**2 )/(-4*(nu1-nu*t_local)) ) 
     END IF

END SUBROUTINE user_initial_conditions 


SUBROUTINE IC_meth2 (u, nwlt, ieq, t_local)
  USE precision
  USE pde
  USE share_consts
  USE user_case
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN) :: t_local
  REAL (pr), PARAMETER :: mu = 1.0e-02_pr, lam = 16.0_pr, delta = 2.0_pr, thickness = 14.0_pr, Ro = 1.0_pr
  REAL (pr), PARAMETER :: delta_s = 1.0_pr
  REAL (pr) :: r
!!$  INTEGER , PARAMETER :: n_pert = 5
  INTEGER :: idim, i



  ! user subroutine version, ifn = 999
  IF ( ifn == 999 ) THEN
     call user_IC (u, nwlt, ieq, t_local)
  !
  ! Flow around a cylinder 
  ! 
  ELSE IF (ifn == 10) THEN
     u(:,1) = chi( nwlt, t_local) 
     DO idim = 2,dim
        u(:,idim) =  u(:,1)
     END DO
  !
  ! Flow around a sphere
  ELSE  IF (ifn == 20) THEN
     u(:,1) = chi( nwlt, t_local) 
     DO idim = 2,dim
        u(:,idim) =  u(:,1)
     END DO
  !
  ! Flow around a square or a cube
  ELSE  IF (ifn == 221) THEN
     u(:,1) = chi( nwlt, t_local) 
     DO idim = 2,dim
        u(:,idim) =  u(:,1)
     END DO

  ELSE IF (ifn == 11) THEN ! Double mixing layer
     DO i = 1,nwlt
        !-----Linear formula without perturbation----------------------------------------
        IF(x(i,2) <= -(thickness+delta)/2.0_pr .OR. x(i,2) >= (thickness+delta)/2.0_pr) THEN
           u(i,1) = 0.0_pr
           u(i,2) = 0.0_pr
           IF(dim == 3) THEN
              u(i,3) = 0.0_pr
           END IF
        ELSE IF (x(i,2) >= (-thickness+delta)/2.0_pr .AND. x(i,2) <= (thickness-delta)/2.0_pr) THEN
           u(i,1) = 1.0_pr
           u(i,2) = 0.0_pr
           IF(dim == 3) THEN
              u(i,3) = 0.0_pr
           END IF
        ELSE IF (x(i,2) > -(thickness+delta)/2.0_pr .AND. x(i,2) < (-thickness+delta)/2.0_pr) THEN
           u(i,1) = 1.0_pr/delta*x(i,2)
           u(i,2) = 0.0_pr
           IF(dim == 3) THEN
              u(i,3) = 0.0_pr
           END IF
        ELSE IF (x(i,2) > (thickness-delta)/2.0_pr .AND.x(i,2) < (thickness+delta)/2.0_pr) THEN
           u(i,1) = -1.0_pr/delta*x(i,2)
           u(i,2) = 0.0_pr
           IF(dim == 3) THEN
              u(i,3) = 0.0_pr
           END IF
        END IF
     END DO
  ELSE IF (ifn == 12) THEN ! Single mixing layer
     !-----Linear formula without perturbation----------------------------------------
     DO i = 1,nwlt
        IF(x(i,2) >= 0.0_pr) THEN
           u(i,1) = 0.0_pr
           u(i,2) = 0.0_pr
           IF(dim == 3) THEN
              u(i,3) = 0.0_pr
           END IF
        ELSE IF (x(i,2) <= 0.0_pr) THEN
           u(i,1) = 1.0_pr
           u(i,2) = 0.0_pr
           IF(dim == 3) THEN
              u(i,3) = 0.0_pr
           END IF
        END IF
     END DO
  ELSE IF (ifn == 13) THEN ! Vortex array
     u(:,1) = -COS(x(:,1))*SIN(x(:,2))*EXP(-2*t_local)
     u(:,2) =  SIN(x(:,1))*COS(x(:,2))*EXP(-2*t_local)
     IF(dim == 3) THEN
        u(:,3) = 0.0_pr
     END IF

  ELSE IF (ifn == 14) THEN ! 3d jet
     DO i =1,nwlt
        r = SQRT(x(i,2)**2+x(i,3)**2)
        IF (r <= Ro) THEN
           u(i,1) = 1.0_pr
        ELSE
           u(i,1) = 0.0_pr
        END IF
     END DO
     u(:,2) = 0.0_pr
     IF (dim==3) THEN
        u(:,3) = 0.0_pr
     END IF

  ELSE IF (ifn == 15) THEN ! High symetry case
     ! Based on a paper of Olus N. Boratov & Richard B. Pelz, 23 March 1994
     ! Direct Numerical simulation of transition to turbulence from a high-symmetry initial condition
     ! The domain should be x[-pi,pi]*y[-pi,pi]*z[-pi,pi] to have periodicity and symetry of the problem
     IF(dim == 3) THEN
           u(:,1) = sin(x(:,1))*(cos(3*x(:,2))*cos(x(:,3))-cos(x(:,2))*cos(3*x(:,3)))
           u(:,2) = sin(x(:,2))*(cos(3*x(:,3))*cos(x(:,1))-cos(x(:,3))*cos(3*x(:,1)))
           u(:,3) = sin(x(:,3))*(cos(3*x(:,1))*cos(x(:,2))-cos(x(:,1))*cos(3*x(:,2)))
     ELSE 
        PRINT *,'This case is only defined for 3d configuration'
        STOP
     END IF
  ELSE IF (ifn == 16) THEN ! Single mixing layer with tanh formula
     ! Based on a paper of Wei Ling, J.N.Chung, T.R.Trout & C.T. crowe; 21 July 1997
     ! Direct numerical simulation of a three-dimensional temporal mixing layer with particle dispersion
     ! The domain used in this paper was :[-2pi,2pi]*[-2pi,2pi]*[-2pi,2pi]
     ! And the resolution was 65*65*65, The Reynolds number choose is 500, so nu = 0.002.
     u(:,1) = 0.5_pr*TANH(x(:,2)/delta_s)
     u(:,2) = 0.0_pr
     IF(dim == 3) THEN
        u(:,3) = 0.0_pr
     END IF
  ELSE IF (ifn == 17) THEN ! Double mixing layer with tanh formula
     ! Based on a paper of Wei Ling, J.N.Chung, T.R.Trout & C.T. crowe; 21 July 1997
     ! Direct numerical simulation of a three-dimensional temporal mixing layer with particle dispersion
     ! The domain used in this paper was :[-2pi,2pi]*[-2pi,2pi]*[-2pi,2pi]
     ! And the resolution was 65*65*65, The Reynolds number choose is 500, so nu = 0.002.
     u(:,1) = 0.5_pr*(TANH((x(:,2)+pi)/delta_s)-TANH((x(:,2)-pi)/delta_s)-1) &
                  +mu*COS(x(:,1))*COS(x(:,2))
     u(:,2) = mu*SIN(x(:,1))*SIN(x(:,2))
     IF(dim == 3) THEN
        u(:,3) = 0.0_pr
     END IF
  ELSE IF (ifn == 100) THEN ! Channel Flow
     u(:,2) = (1.0_pr/(2.0_pr*nu))*(1-x(:,1)**2) !laminar flow to begin with
     u(:,1) = 0.0_pr
     if(dim == 3 ) u(:,3) = 0.0_pr
 
  
  ELSE
     WRITE (6,'("Wrong Initial Conditions in IC_meth2")')
  END IF

  !
  !  Zero out all other parts of the field arrays to begin with
  !
  u(:,dim+1:ieq) = 0.0_pr

END SUBROUTINE IC_meth2


!!$FUNCTION pert(x1,x2,n,par,lam,delta,l)
!!$
!!$  USE precision
!!$  USE pde
!!$  USE share_consts
!!$  IMPLICIT NONE
!!$  REAL (pr), INTENT (IN) :: x1, x2
!!$  REAL (pr), INTENT (IN) :: lam, delta, l
!!$  REAL (pr) :: pert
!!$  INTEGER, INTENT (IN) :: n, par
!!$  INTEGER :: i
!!$
!!$  pert=0.0_pr
!!$  IF (par ==1) THEN
!!$      pert = pert +SIN(2.0_pr*Pi*x1/(lam))
!!$     DO i = 2,n
!!$        pert = pert +SIN(2.0_pr*Pi*x1/(lam/n))
!!$        pert = pert +SIN(2.0_pr*Pi*x1/(lam*n))
!!$     END DO
!!$  ELSE
!!$     pert = pert +SIN(2.0_pr*Pi*x1/(lam))  
!!$     DO i = 2,n
!!$        pert = pert +2.0_pr*Pi/(lam/n)*COS(2.0_pr*Pi*x1/(lam/n))
!!$        pert = pert +2.0_pr*Pi/(lam*n)*COS(2.0_pr*Pi*x1/(lam*n))
!!$     END DO
!!$  END IF
!!$END FUNCTION pert


FUNCTION chi ( nwlt, t_local )
  USE precision
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (nwlt) :: chi
  REAL (pr), INTENT (IN) :: t_local
  REAL (pr) :: r
  INTEGER :: i

  IF (ifn == 10) THEN ! Defines a cylinder (3D) or a disc (2D)
     DO i = 1, nwlt
        IF( dim == 2 ) THEN
           r = SQRT ((x(i,1)-Xo(1))**2 + (x(i,2)-Xo(2))**2)
        ELSE IF( dim == 3 ) THEN
           r = SQRT ((x(i,1)-Xo(1))**2 + (x(i,2)-Xo(2))**2)
        END IF
        IF (r <= rho) THEN
           chi(i) = 1.0_pr/eta
        ELSE 
           chi(i) = 1.0e-12_pr
        END IF
     END DO
  ELSE IF (ifn == 20) THEN ! Defines a sphere (only in 3D)
     DO i = 1, nwlt
        IF( dim == 2 ) THEN
           PRINT *, 'ifn = 20 models a sphere, so it souhld be model in 3d'
        ELSE IF( dim == 3 ) THEN
           r = SQRT ((x(i,1)-Xo(1))**2 + (x(i,2)-Xo(2))**2 + (x(i,3)-Xo(3))**2)
        END IF
        IF (r <= rho) THEN
           chi(i) = 1.0_pr/eta
        ELSE 
           chi(i) = 1.0e-12_pr
        END IF
     END DO
  ELSE IF (ifn == 221) THEN ! Defines a cube or square
     DO i = 1, nwlt
        IF( dim == 2 ) THEN
           IF (ABS(x(i,1)) <= rho .AND. ABS(x(i,2)) <= rho) THEN
              chi(i) = 1.0_pr/eta
           ELSE 
              chi(i) = 1.0e-12_pr
           END IF
        ELSE IF( dim == 3 ) THEN
           IF (ABS(x(i,1)) <= rho .AND. ABS(x(i,2)) <= rho .AND. ABS(x(i,3)) <= rho) THEN
              chi(i) = 1.0_pr/eta
           ELSE 
              chi(i) = 1.0e-12_pr
           END IF
        END IF
     END DO
  ELSE 
     chi = 0.0_pr
  END IF

  !NOTE this can be sped up by using something like
  ! chi = merge( 1.0_pr/eta,1.0e-12_pr, SQRT ((x(i,1)-Xo(1))**2 + (x(i,2)-Xo(2))**2 + (x(i,3)-Xo(3))**2) <= rho )
  ! but I have to test this line. Dan G.


END FUNCTION chi

!!$FUNCTION cal_beta (x1, x2)
!!$  USE precision
!!$  USE pde
!!$  IMPLICIT NONE
!!$  REAL (pr), INTENT (IN) :: x1, x2
!!$  REAL (pr) :: cal_beta
!!$  REAL (pr) :: buff, eta_bnd, rx, ry, rx0, ry0
!!$
!!$      !eta_bnd = 0.3_pr*xlen/REAL(mxy(1)*2**(3-1))
!!$  eta_bnd = eta
!!$  buff    = 5.0_pr
!!$  rx0     = 0.5_pr*xlen - buff
!!$  rx      = x1 - (xmin + 0.5_pr*xlen)
!!$
!!$  cal_beta = 0.0_pr
!!$  IF (x1 >= xmax-2.0_pr*buff) THEN
!!$     cal_beta = (1.0_pr - TANH (- (ABS(rx) - rx0)/(buff/3.0_pr))) / 2.0_pr / eta_bnd
!!$  END IF
!!$END FUNCTION cal_beta
MODULE user_case