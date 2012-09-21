MODULE rk_mod
  USE precision
  USE share_kry
  USE sizes
  USE elliptic_mod
  USE pde
  USE share_consts
  USE user_case

  IMPLICIT NONE
CONTAINS

!--************************************************************************ 
!--Begin RK time step subroutines
!--************************************************************************
SUBROUTINE time_adv_rk2 (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep in rk2_time_step',nttl )
  u_prev_timestep = u

  n = nttl
  ne = n_integrated
  ng = nttl/ne

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u*
  currhs = RK_rhs (curu, p) !f*
  u      = u_prev_timestep + ddt*currhs !u_n+1  
!!$
!!$! Modify to be first order accurte in time FT
!!$  currhs = RK_rhs (u_prev_timestep,p)  !f_n
!!$  u      = u_prev_timestep + ddt*currhs !u_n+1  
  
  t_local = t_local + dt

  !--Projection step
  CALL user_project (u, p, nwlt_in, meth)

  !setting right boundary conditions
  CALL project_BC (u, meth, .FALSE.)

END SUBROUTINE time_adv_rk2

SUBROUTINE time_adv_rk4 (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep in rk2_time_step',nttl )
  u_prev_timestep = u

  n = nttl
  ne = n_integrated
  ng = nttl/ne

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u*
  u      = currhs !f_n  
  currhs = RK_rhs (curu, p) !f*
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u**
  u      = u + 2*currhs !f_n + 2f* 
  currhs = RK_rhs (curu, p) !f**
  curu   = u_prev_timestep + ddt*currhs !u***
  u      = u + 2*currhs !f_n + 2f* + 2f**
  currhs = RK_rhs (curu, p) !f***
  u      = u_prev_timestep + ddt/6.0_pr*(u + currhs) !u_n + dt/6*(f_n + 2f* + 2f** + f***)
  
  t_local = t_local + dt

  !--Projection step
  CALL user_project (u, p, nwlt_in, meth)

  !setting right boundary conditions
  CALL project_BC (u, meth, .FALSE.)

END SUBROUTINE time_adv_rk4

SUBROUTINE time_adv_rk2tvd (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep in rk2_time_step',nttl )
  u_prev_timestep = u

  n = nttl
  ne = n_integrated 
  ng = nttl/ne

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt*currhs !u*
  currhs = RK_rhs (curu, p) !f*
  u      = (u_prev_timestep + curu + ddt*currhs)/2.0_pr  !(u_n + u* + dt.f*)/2
  
  t_local = t_local + dt

  !--Projection step
  CALL user_project (u, p, nwlt_in, meth)

  !setting right boundary conditions
  CALL project_BC (u, meth, .FALSE.)

END SUBROUTINE time_adv_rk2tvd

SUBROUTINE time_adv_rk3tvd (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep in rk2_time_step',nttl )
  u_prev_timestep = u

  n = nttl
  ne = n_integrated
  ng = nttl/ne

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt*currhs !u*
  currhs = RK_rhs (curu, p) !f*
  curu   = (3.0_pr*u_prev_timestep + curu + ddt*currhs)/4.0_pr !u** = 3/4.u_n + 1/4.u* + dt/4.f*
  currhs = RK_rhs (curu, p) !f**
  u      = (u_prev_timestep + 2.0_pr*(curu + ddt*currhs))/3.0_pr !1/3.u_n + 2/3.u** + 2/3.dt.f**
  
  t_local = t_local + dt

  !--Projection step
  CALL user_project (u, p, nwlt_in, meth)

  !setting right boundary conditions
  CALL project_BC (u, meth, .FALSE.)

END SUBROUTINE time_adv_rk3tvd

FUNCTION RK_rhs (Uvec,scalar)
  IMPLICIT NONE
  REAL (pr), DIMENSION (n), INTENT(IN) :: Uvec 
  REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
  REAL (pr), DIMENSION (n) :: RK_rhs
  REAL (pr), DIMENSION (n) :: Uvec_aux
  INTEGER, PARAMETER :: meth=1
  
  !create Uvec_aux that satisfy boundary conditions
  Uvec_aux = Uvec
  IF(MINVAL(ABS(prd(1:dim))) == 0) THEN
     CALL project_BC (Uvec_aux, meth, .FALSE.)
  END IF
  RK_rhs = user_rhs (Uvec_aux,scalar)

  !setting RK_rhs=0 at locations of user_algebraic_BC
  Uvec_aux = 0.0_pr
  CALL user_algebraic_BC_diag (Uvec_aux, nwlt, ne, j_lev, meth)
  WHERE ( Uvec_aux /= 0.0_pr ) RK_rhs = 0.0_pr
END FUNCTION RK_rhs

SUBROUTINE project_BC (Uvec, meth, homogeneous)
  IMPLICIT NONE
  REAL (pr), DIMENSION (ng,ne), INTENT(INOUT) :: Uvec
  INTEGER, INTENT(IN) :: meth
  LOGICAL, INTENT(IN) :: homogeneous
  REAL (pr), DIMENSION (n) :: rhs, rhs_aux
  REAL (pr), DIMENSION (nwlt_bnd*ne):: Uvec_bnd, LRK_bnd_rhs 
  INTEGER :: ie, shift, shift_bnd
  INTEGER, PARAMETER :: project_BC_iter_meth = 0
  INTEGER, DIMENSION (n_integrated) :: clip

  clip = 0
  rhs = 0.0_pr  
  IF(.NOT.homogeneous) CALL user_algebraic_BC_rhs (rhs, ne, ng, j_lev)
  rhs_aux = 0.0_pr
  CALL user_algebraic_BC (rhs_aux, Uvec, ng, ne, j_lev, meth)
  DO ie = 1, ne
     shift_bnd = nwlt_bnd*(ie-1)
     shift = nwlt*(ie-1)
     LRK_bnd_rhs(shift_bnd+1:shift_bnd+nwlt_bnd) = rhs(shift+nwlt_intrnl+1:shift+nwlt) - rhs_aux(shift+nwlt_intrnl+1:shift+nwlt)
  END DO
  Uvec_bnd = 0.0_pr
  IF(project_BC_iter_meth == 0) THEN !assumes that diagonal term is correct and there is no coupling
     Uvec_bnd = LRK_bnd_rhs/LRK_bnd_diag(j_lev, nwlt_bnd, ne, meth)
  ELSE
     CALL BiCGSTAB (j_lev, nwlt_bnd, ne, 1000, meth, clip, tol1, Uvec_bnd, LRK_bnd_rhs, LRK_bnd, LRK_bnd_diag, SCL=scl_global(1:ne)) 
  END IF
  DO ie = 1, ne
     shift_bnd = nwlt_bnd*(ie-1)
     shift = nwlt*(ie-1)
     Uvec(nwlt_intrnl+1:nwlt,ie)  = Uvec(nwlt_intrnl+1:nwlt,ie) + Uvec_bnd(shift_bnd+1:shift_bnd+nwlt_bnd) !add incriment
  END DO
  
END SUBROUTINE project_BC

FUNCTION LRK_bnd (jlev, Uvec, nlocal_bnd, ne_local, meth)
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal_bnd, ne_local, meth
  REAL (pr), DIMENSION (nlocal_bnd*ne_local), INTENT(INOUT) :: Uvec
  REAL (pr), DIMENSION (nlocal_bnd*ne_local) :: LRK_bnd
  REAL (pr), DIMENSION (nwlt*ne_local) :: Uvec_aux, LRK_aux
  INTEGER :: nlocal_intrnl, ie, shift, shift_bnd

  ! jlev is assumed to be j_lev
  Uvec_aux = 0.0_pr
  DO ie = 1, ne_local
     shift_bnd = nlocal_bnd*(ie-1)
     shift = nwlt*(ie-1)
     Uvec_aux(shift+nwlt_intrnl+1:shift+nwlt) = Uvec(shift_bnd+1:shift_bnd+nlocal_bnd)
     LRK_aux(shift+nwlt_intrnl+1:shift+nwlt) = Uvec_aux(shift+nwlt_intrnl+1:shift+nwlt) 
  END DO
  !--Set operator on boundaries
  CALL user_algebraic_BC (LRK_aux, Uvec_aux, nwlt, ne_local, j_lev, meth)
  DO ie = 1, ne_local
     shift_bnd = nlocal_bnd*(ie-1)
     shift = nwlt*(ie-1)
     LRK_bnd(shift_bnd+1:shift_bnd+nlocal_bnd) = LRK_aux(shift+nwlt_intrnl+1:shift+nwlt)
  END DO
  
END FUNCTION LRK_bnd

FUNCTION LRK_bnd_diag (jlev, nlocal_bnd, ne_local, meth)
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal_bnd, ne_local, meth
  REAL (pr), DIMENSION (nlocal_bnd*ne_local) :: LRK_bnd_diag
  REAL (pr), DIMENSION (nwlt*ne_local) :: LRK_diag_aux
  INTEGER :: nlocal_intrnl, ie, shift, shift_bnd
  
  ! jlev is assumed to be j_lev
  DO ie = 1, ne_local
     shift = nwlt*(ie-1)
     LRK_diag_aux(shift+nwlt_intrnl+1:shift+nwlt) = 1.0_pr
  END DO
  !--Set operator on boundaries
  CALL user_algebraic_BC_diag (LRK_diag_aux, nwlt, ne_local, j_lev, meth)
  DO ie = 1, ne_local
     shift_bnd = nlocal_bnd*(ie-1)
     shift = nwlt*(ie-1)
     LRK_bnd_diag(shift_bnd+1:shift_bnd+nlocal_bnd) = LRK_diag_aux(shift+nwlt_intrnl+1:shift+nwlt)
  END DO
  
END FUNCTION LRK_bnd_diag

SUBROUTINE time_adv_euler (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep in rk2_time_step',nttl )
  u_prev_timestep = u

  n = nttl
  ne = n_integrated
  ng = nttl/ne

  ! first order accurte in time Explicit Euler
  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  u      = u_prev_timestep + ddt*currhs !u_n+1  
  
  t_local = t_local + dt

  !--Projection step
  CALL user_project (u, p, nwlt_in, meth)

  !setting right boundary conditions
  CALL project_BC (u, meth, .FALSE.)

END SUBROUTINE time_adv_euler



!--********************************
!--End RK time step subroutines
!--********************************

END MODULE rk_mod
