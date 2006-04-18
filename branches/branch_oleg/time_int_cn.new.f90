!--************************************************************************ 
!--Begin Crank-Nicolson time step subroutines
!--************************************************************************
SUBROUTINE time_adv_cn (u, p, nwlt, t_local)
  USE share_kry
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  
  INTEGER,                         INTENT (IN)    :: nwlt
  REAL (pr),                       INTENT (INOUT) :: t_local
  REAL (pr), DIMENSION (nwlt),     INTENT (INOUT) :: p
  REAL (pr), DIMENSION (nwlt,dim), INTENT (INOUT) :: u

  INTEGER                         :: k
  REAL (pr)                       :: err
  REAL (pr)                       :: drag, lift
  REAL (pr), DIMENSION (2)        :: force
  REAL (pr), DIMENSION (nwlt)     :: p_b
  REAL (pr), DIMENSION (nwlt,dim) :: du, u_big, u_small_1, u_small_2, u_force
  REAL (pr), PARAMETER            :: t_adapt = 2e-02_pr
  REAL (pr), DIMENSION (:), ALLOCATABLE :: err_mask
  LOGICAL                         :: dt_fix

  INTERFACE 
     FUNCTION chi (nwlt, t_local )
       USE precision
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: nwlt
       REAL (pr), INTENT (IN) :: t_local
       REAL (pr), DIMENSION (nwlt) :: chi
     END FUNCTION chi
     SUBROUTINE time_step_cn (u_in, u_out, du, p, u_force, nwlt)
       USE share_kry
       USE precision
       USE pde
       USE share_consts
       IMPLICIT NONE
       INTEGER,                         INTENT (IN)   :: nwlt
       REAL (pr), DIMENSION (nwlt),     INTENT(INOUT) :: p
       REAL (pr), DIMENSION (nwlt,dim), INTENT(IN)    :: u_in
       REAL (pr), DIMENSION (nwlt,dim), INTENT(OUT)   :: u_out
       REAL (pr), DIMENSION (nwlt,dim), INTENT(INOUT) :: du, u_force
     END SUBROUTINE time_step_cn
  END INTERFACE

  n = nwlt * n_integrated
  ne = n_integrated
  ng = nwlt
 
  IF(ALLOCATED(err_mask)) DEALLOCATE (err_mask); ALLOCATE (err_mask(1:nwlt));err_mask = 1_pr
  IF (imask_obstacle) THEN
     !--Set up mask
     IF(ALLOCATED(penal)) DEALLOCATE (penal); ALLOCATE (penal(1:nwlt)); penal = chi(nwlt,t_local)
     !--Set up mask for error calculation (exclude obstacle)
     err_mask = 1_pr-eta*chi(nwlt,t_local)
  END IF

  !--Allocate array for velocity at previous time step
  IF (ALLOCATED(u_b)) DEALLOCATE(u_b) ; ALLOCATE (u_b(1:n))

  err = 1e10_pr
  k = 1
  IF (t>=t_adapt) THEN !--Adaptive time step
     DO WHILE (err>tol3)
        !--Calculate solution with time step 2*dt
        IF (k==1) THEN
           du = 0_pr
           p_b = p
           dt = dt*2_pr ; CALL time_step_cn (u, u_big, du, p_b, u_force, nwlt) ; dt = dt/2_pr
           dt_fix = .TRUE.
        ELSE
           dt = dt/2_pr
           u_big = u_small_1
           dt_fix = .FALSE.
        END IF
     
        !--Calculate solution with time step dt
        p = p_b
        CALL time_step_cn (u, u_small_1, du, p, u_force, nwlt)
        p_b = p

        !--Calculate another time step dt
        CALL time_step_cn (u_small_1, u_small_2, du, p, u_force, nwlt)
        
        !--Calculate error
        IF (imask_obstacle) THEN
           err = SQRT(SUM(SUM((u_big-u_small_2)**2,2)*dA*err_mask))/2_pr !--L2 error
        ELSE
           err = SQRT(SUM(SUM((u_big-u_small_2)**2,2)*dA*err_mask))/6_pr !--L2 error
        END IF
        WRITE (6,'("Time iteration ", i3,1x,"dt = ",es8.2, " L2 error = ",es8.2)') k, dt, err
        k = k+1
     END DO
     IF (imask_obstacle) THEN
        u = (2_pr**2*u_small_2-u_big)/(2_pr**2-1_pr) !--Richardson extrapolation (assume local second-order)
     ELSE
        u = (2_pr**3*u_small_2-u_big)/(2_pr**3-1_pr) !--Richardson extrapolation (assume local third-order)
     END IF
     t_local = t_local + 2_pr*dt
     IF(err<tol3/2_pr) THEN
        dt = 1.25_pr*dt
        dt_fix = .FALSE.
     END IF
  ELSE !--Non-adaptive time step
     du = 0_pr
     CALL time_step_cn (u, u, du, p, u_force, nwlt)
     t_local = t_local + dt
  END IF

  IF (imask_obstacle .AND. dt_fix) THEN !--Calculate force
     CALL cal_force (u_force, nwlt, t, force, drag, lift)
     WRITE (6,'("Drag = ", es9.2, 1x, "Lift = ", es9.2)') drag, lift
     OPEN  (11, FILE = TRIM(file_gen)//'_drag', FORM='formatted', STATUS='old', POSITION='append')
     WRITE (11,'(3(es15.8,1x))') t, drag, lift
     CLOSE (11)
  END IF

  call map_veloc_timesteps( n_var_exact_soln_index(:,0), n_var_exact_soln(:,0) )
  call map_veloc_timesteps( n_var_exact_soln_index(:,1), n_var_exact_soln(:,1) )
  call map_veloc_timesteps( n_var_adapt_index(:,0), n_var_adapt(:,0) )
  call map_veloc_timesteps( n_var_adapt_index(:,1), n_var_adapt(:,1) )
  call map_veloc_timesteps( n_var_save_index, n_var_save )
END SUBROUTINE time_adv_cn

SUBROUTINE time_step_cn (u_in, u_out, du, p, u_force, nwlt)
  USE share_kry
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE

  INTEGER,                         INTENT (IN)   :: nwlt
  REAL (pr), DIMENSION (nwlt),     INTENT(INOUT) :: p
  REAL (pr), DIMENSION (nwlt,dim), INTENT(IN)    :: u_in
  REAL (pr), DIMENSION (nwlt,dim), INTENT(OUT)   :: u_out
  REAL (pr), DIMENSION (nwlt,dim), INTENT(INOUT) :: du, u_force

  INTEGER                         :: ie, shift
  INTEGER, PARAMETER              :: meth=1

  INTERFACE 
     SUBROUTINE BiCGSTAB (jlev, nlocal, ne, len, meth, clip, tol, u, f, Lulocal, Lulocal_diag)
       USE precision
       IMPLICIT NONE
       INTEGER, INTENT (IN)        :: jlev, nlocal, ne, len, meth, clip
       REAL (pr), DIMENSION (nlocal*ne), INTENT (IN) :: f
       REAL (pr), DIMENSION (nlocal*ne), INTENT (INOUT) :: u
       REAL (pr), INTENT (IN)  :: tol
       INTERFACE
          FUNCTION Lulocal (jlev, u, nlocal, ne, meth, clip)
            USE precision
            USE sizes
            IMPLICIT NONE
            INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
            REAL (pr), DIMENSION (nlocal*ne) :: u
            REAL (pr), DIMENSION (nlocal*ne) :: Lulocal
          END FUNCTION Lulocal
          FUNCTION Lulocal_diag (jlev, u, nlocal, ne, meth, clip)
            USE precision
            USE sizes
            IMPLICIT NONE
            INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
            REAL (pr), DIMENSION (nlocal*ne) :: u
            REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag
          END FUNCTION Lulocal_diag
       END INTERFACE
     END SUBROUTINE BiCGSTAB
     FUNCTION Lcn (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lcn
     END FUNCTION Lcn
     FUNCTION Lcn_diag (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE sizes
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lcn_diag
     END FUNCTION Lcn_diag
     FUNCTION rhs (u,p)
       USE precision
       USE sizes
       USE pde
       USE share_kry
       IMPLICIT NONE
       REAL (pr), DIMENSION (n), INTENT (IN) :: u
       REAL (pr), DIMENSION (ng), INTENT (INOUT) :: p
       REAL (pr), DIMENSION (n) :: rhs
     END FUNCTION rhs
     SUBROUTINE project (u, p, nwlt, meth)
       USE precision
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: meth, nwlt
       REAL (pr), DIMENSION (nwlt),     INTENT(INOUT) :: p
       REAL (pr), DIMENSION (nwlt,dim), INTENT(INOUT) :: u
     END SUBROUTINE project
  END INTERFACE

  !--Save old velocity in shared variable
  DO ie = 1, ne
     shift = (ie-1)*ng
     u_b(shift+1:shift+ng) = u_in(:,ie)
  END DO
  
  !--Non-solenoidal step
  CALL BiCGSTAB (j_lev, nwlt, n_integrated, 1000, 1, 0, tol1, du, rhs(u_in,p), Lcn, Lcn_diag)

  !--Save velocity for force calculation
  u_force = u_in + du

  !--Projection step
  CALL project (du, p, nwlt, meth)
  u_out = u_in + du

  !--Ensure u has zero mean
  DO ie = 1, dim
     u_out(:,ie) = u_out(:,ie) - SUM(u_out(:,ie)*dA)/vol
  END DO
END SUBROUTINE time_step_cn

