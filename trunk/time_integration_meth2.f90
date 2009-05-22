MODULE time_int_meth2_mod
  USE wlt_trns_mod
  USE vector_util_mod
  USE time_int_meth2_aux_mod !auxilary routines
  USE elliptic_mod
  IMPLICIT NONE
CONTAINS
  !
  ! Time advancement routines for method 2
  !
  
  
  !
  ! time_adv_meth2()
  ! Advance the solution 1 time step
  !
  SUBROUTINE time_adv_meth2(u,nwlt,it_local,cfl,t_local)
    USE precision
    USE pde
    USE default_mod


    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nwlt,it_local
    REAL (pr) , INTENT (IN) :: cfl
    REAL (pr) , INTENT (INOUT) :: t_local
    REAL (pr), DIMENSION (1:nwlt,1:n_var) , INTENT (INOUT) :: u
    !REAL (pr) :: scl_tst(1:n_var) !TEST
    !REAL (pr), DIMENSION (1:nwlt,1:n_var_exact) ::u_ex !TEST


    !--Initialize pressure to 1.0
    IF (it_local==1) u(1:nwlt,n_var_time_levels+1) = 1.0_pr
    !--Initialize velocity fluctuations to zero if obstacle
    IF( it_local==1 .AND.  imask_obstacle ) u(1:nwlt,1:n_var_time_levels) = 0.0_pr

    !************* Advance in time ******************  
    !IF (it_local>1.OR. ICrestart) CALL set_dt_meth2 (u(:,n0:n0+dim-1), nwlt, cfl)!changed to not depend on restart. DG 100303
    !IF (it_local>1) CALL set_dt (u(:,n0:n0+dim-1), nwlt, cfl)
    ! Oleg: put cal_cfl

    !Now we save all the time_levels for velocity.
    !So we don't need to use a first order for the first step 
    !  IF (it_local <= 2 .AND. itime /= 0 .AND. .NOT. ICrestart) THEN !changed to not depend on restart. DG 100303
    IF (it_local <= 2 .AND. itime /= 0 ) THEN
       CALL time_step (u(1:nwlt,1:n_var_time_levels), &
            u(1:nwlt,n_var_time_levels+1), &
            nwlt,  1,     it_local, t_local,  b, k0, mass)
    ELSE
       CALL time_step (u(1:nwlt,1:n_var_time_levels), &
            u(1:nwlt, n_var_time_levels+1), &
            nwlt,  itime, it_local, t_local,  b, k0, mass)
    END IF

    !!TEST
!!$PRINT *,'in time_adv_meth2 after time_step, t = ', t
!!$CALL Check_Exact_Soln(u,  u_ex,  t, scl_tst,n_var_exact_soln_index(:,1))

  END SUBROUTINE time_adv_meth2

  !--********************************
  !--Begin subroutines defining PDE
  !--********************************









  !--********************************
  !--End subroutines defining PDE
  !--********************************



  !--**********************************************
  !--Begin subroutines defining time advancement
  !--**********************************************

  !
  ! Arguments
  ! u      - velocity initial or from last time step
  ! p      - pressure either from previous time step, IC or restart file
  ! nwlt   - number of active wavelets
  ! itype  - 0: Euler first order
  !          1: Rotational first order
  !          2: Second order
  !          3: Semi-implicit second order
  ! it     - iteration number
  ! imv    - 1: obstacle can move in idim direction
  ! t      - time
  ! Uo_rhs - change in velocity of the obstacle Uo_rhs(idim,current/a previous time step)
  ! Xo_rhs - change in Location of the obstacle Xo_rhs(idim,current/a previous time step)
  ! b      - ??????????????
  ! k      - spring constant for imaginary spring holding obstacle
  ! m      - Mass of obstacle
  !
  ! Variables
  ! Uo     - velocity of the obstacle Uo(idim)
  ! Xo     - Location of the obstacle Xo(idim)
  ! Umn    - mean velocity Umn(idim) 
  SUBROUTINE time_step (u, p, nwlt_in,  itype, it_local,  t_local,  bb, k, m) 
    USE precision
    USE pde
    USE user_case
    USE util_mod
    USE parallel
    IMPLICIT NONE

    INTEGER,                          INTENT (IN)    :: nwlt_in,  it_local, itype
    ! INTEGER, DIMENSION (1:3),           INTENT (IN)    :: imv
    REAL (pr),                        INTENT (INOUT) :: bb, k, m, t_local
    REAL (pr), DIMENSION (nwlt_in),      INTENT (INOUT) :: p
    REAL (pr), DIMENSION (nwlt_in, 1:n_var_time_levels), INTENT (INOUT) :: u 
    !  REAL (pr), DIMENSION (2, 1:3),      INTENT (INOUT) :: Uo_rhs, Xo_rhs

    INTEGER, DIMESNION (n_integrated) :: clip
    INTEGER                        :: i, ii, idim, inter
    REAL (pr)                      :: error, force, drag, lift
    REAL (pr), DIMENSION (nwlt_in, dim) :: dd, diff, du, du1, du2, d2u, rhs
    !! SHOULDN"T THIS BE (nwlt_in, 1:n_var_time_levels) to match u even if n_var_time_levels /= dim!!! DG
    !REAL (pr), DIMENSION (1:nwlt_in,1:n_var_exact) ::u_ex !TEST
    !REAL (pr) :: scl_tst(1:n_var) !TEST
    INTEGER :: alloc_stat


    clip = 0
    !--Begion obstacle equations -----------------------------------------------------
    IF( ALLOCATED(penal) ) DEALLOCATE (penal)
    ALLOCATE (penal(1:nwlt_in), STAT=alloc_stat)
    IF (alloc_stat.ne.0) THEN
       PRINT *, 'ERROR: time_step, ALLOCATE(penal) of size', nwlt_in
       STOP 1
    END IF

    penal = user_chi(nwlt_in, t_local)

    DO idim = 1, dim
       IF (imv(idim)==1.AND.it_local>10) THEN
          force = SUM(penal*dA*(u(:,n0+idim-1)+Umn(idim)-Uo(idim)))
          CALL parallel_global_sum( REAL=force )
          Uo_rhs(idim,p0) = (-bb*Uo(idim) - k*Xo(idim) + force)/m
       ELSE
          Uo_rhs(idim,p0) = 0.0_pr
       END IF
    END DO
    Xo_rhs(:,p0) = Uo
    IF (it_local>1) THEN !--AB2
       Xo = Xo + dt*(1.5_pr*Xo_rhs(:,p0)-0.5_pr*Xo_rhs(:,p1))
       Uo = Uo + dt*(1.5_pr*Uo_rhs(:,p0)-0.5_pr*Uo_rhs(:,p1))
    ELSE !--Euler
       Xo = Xo + dt*Xo_rhs(:,p0)
       Uo = Uo + dt*Uo_rhs(:,p0)
    END IF
    inter = p1 ; p1 = p0 ; p0 = inter
    !--Update mask

    penal = user_chi(nwlt_in, t_local)


    !--End obstacle equations -----------------------------------------------------

!!$!TEST
!!$PRINT *,'Before Time advancement, t = ', t
!!$CALL Check_Exact_Soln(u,  u_ex,  t, scl_tst,n_var_exact_soln_index(:,1))
    !PRINT *,'itype = ',itype 
    !PRINT *,' n_var_time_levels = ', n_var_time_levels
    !PRINT *,' dim  = ',  dim
!!$!END TEST

    !--Time advancement
    IF (itype == 0) THEN !--Euler first-order
       !--Navier--Stokes equations
       u(:,n2:n2+dim-1) = u(:,n0:n0+dim-1)
       IF (it_local>1) CALL solenoid (u, p, nwlt_in,  itype)
       IF (it_local>2) THEN
          dd = 1.5_pr*nl(u(:,n0:n0+dim-1),u(:,n0:n0+dim-1),nwlt_in,j_lev,1,inl) &
               - 0.5_pr*nl(u(:,n1:n1+dim-1),u(:,n1:n1+dim-1),nwlt_in,j_lev,1,inl)
       ELSE
          dd = nl(u(:,n0:n0+dim-1),u(:,n0:n0+dim-1),nwlt_in,j_lev,1,inl)
       END IF
       DO idim = 1, dim 
          rhs(:,idim) = u(:,n2+idim-1)/dt - dd(:,idim) - &
               penal*(Umn(idim)-Uo(idim)) - Pforce(idim)
       END DO
       IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Boundary conditions
          DO ii = 1, 2*dim
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary, x==0
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary x==xmax
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = -0.5_pr
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr  !&
                !                   u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n2:n2+dim-1) 
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG 
                !             DO ie = lv_bnd(2,ii,j_lev),lv_bnd(3,ii,j_lev)
                !                 rhs(ie,1:2) = u_init(x(ie),y(ie),1)
                !             END DO
                !DG               rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.5_pr 
                !DG               rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr !&
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n2:n2+dim-1) 
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr 
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             END IF
          END DO
       END IF
       CALL BiCGSTAB (j_lev, nwlt_in, n_integrated, 1000, 1, clip, tol1, u(:,n2:n2+dim-1), rhs, Ltime1, Ltime1_diag)
    ELSE IF (itype == 1) THEN !--Rotational first-order


       diff = vis( u(:,n0:n0+dim-1),nwlt_in,j_lev,1,1) 

       DO idim = 1, dim 
          rhs(:,idim) = u(:,n0+idim-1)/dt - diff(:,idim) - penal*(Umn(idim)-Uo(idim))- Pforce(idim)
       END DO
       IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Boundary conditions
          DO ii = 1, 2*dim
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr  !DG
                !DG              rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = - 0.5_pr
                !DG              rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr  !&
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n0:n0+dim-1) 
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG
                !DG              rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.5_pr 
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr ! &
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n0:n0+dim-1)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr 
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             END IF
          END DO
       END IF
       u(:,n2:n2+dim-1) = u(:,n0:n0+dim-1)
       CALL BiCGSTAB (j_lev, nwlt_in, n_integrated, 1000, 1, clip, tol1, u(:,n2:n2+dim-1), rhs, Ltime1, Ltime1_diag)
       CALL solenoid (u, p, nwlt_in,  1)
       IF (it_local == 1) THEN
          u(:,n0:n0+dim-1) = u(:,n2:n2+dim-1)
          u(:,n1:n1+dim-1) = u(:,n2:n2+dim-1)
       END IF
    ELSE IF (itype == 2) THEN !--Second-order
       IF (it_local>1) CALL solenoid (u, p, nwlt_in,  2)

       diff = vis( u(:,n0:n0+dim-1),nwlt_in,j_lev,1,1)

       DO idim = 1, dim 
          rhs(:,idim) = 1.5_pr*u(:,n2+idim-1)/dt  - diff(:,idim) - penal * (Umn(idim)-Uo(idim))- Pforce(idim)
       END DO
       IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Boundary conditions
          DO ii = 1, 2*dim
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = -0.5_pr
                !DG              rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr  !&
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n2:n2+dim-1)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG
                !DG            rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.5_pr 
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr !&
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n2:n2+dim-1)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr 
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             END IF
          END DO
       END IF
       CALL BiCGSTAB (j_lev, nwlt_in, n_integrated, 1000, 1, clip, tol1, u(:,n2:n2+dim-1), rhs, Ltime2, Ltime2_diag)
    ELSE IF (itype == 3) THEN !--Semi-implicit second-order
       CALL solenoid (u, p, nwlt_in,  3)


!!$!TEST
       !PRINT *,'after solenoid, t = ', t
!!$CALL Check_Exact_Soln(u,  u_ex,  t, scl_tst,n_var_exact_soln_index(:,1))
       !PRINT *,'itype = ',itype 
!!$!END TEST


       IF (ALLOCATED(u_star)) DEALLOCATE (u_star)
       ALLOCATE (u_star(nwlt_in,dim), STAT=alloc_stat)
       IF (alloc_stat.ne.0) THEN
          PRINT *, 'ERROR: time_step, ALLOCATE(u_star) of size', nwlt_in
          STOP 1
       END IF

       DO idim = 1, dim
          u_star(:,idim) = 2.0_pr*u(:,n0+idim-1) - u(:,n1+idim-1)
       END DO

       diff = vis(  u(:,n0:n0+dim-1),nwlt_in,j_lev,1,1)

       dd     = nl(2.0_pr*u(:,n1:n1+dim-1)-u(:,n2:n2+dim-1),u(:,n0:n0+dim-1),nwlt_in,j_lev,1,inl)
       DO idim = 1, dim
          rhs(:,idim) = 1.5_pr/dt * u(:,n2+idim-1) - diff(:,idim) + dd(:,idim) - penal * (Umn(idim)-Uo(idim))- Pforce(idim)
       END DO
       IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Boundary conditions
          DO ii = 1, 2*dim
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = -0.5_pr 
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr !&
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n2:n2+dim-1)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr !DG
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.5_pr
                !DG             rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2:dim) = 0.0_pr  !&
                !                  u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),n2:n2+dim-1)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr 
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary
                rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),:) = 0.0_pr
             END IF
          END DO
       END IF
       CALL BiCGSTAB (j_lev, nwlt_in, n_integrated, 1000, 1, clip, tol1, u(:,n2:n2+dim-1), rhs, Ltime3, Ltime3_diag)
    END IF

!!$!TEST
    !PRINT *,'After Time advancement, t = ', t
!!$CALL Check_Exact_Soln(u,  u_ex,  t, scl_tst,n_var_exact_soln_index(:,1))
!!$!END TEST

    inter = n2 ; n2 = n1 ; n1 = n0 ; n0 = inter
    t_local     = t_local + dt

    ! setup intial mapping for location of variables in field array u
    CALL map_veloc_timesteps


  END SUBROUTINE time_step

  !
  ! Second half time step which results in a Solenoidal field
  !
  SUBROUTINE solenoid (u, p, nwlt_loc,  itype)
    USE precision
    USE pde
    USE share_consts
    !phasing this out  USE sgs_models
    USE user_case
    !USE fft_util
    !USE spectra_module !testing only
    IMPLICIT NONE

    INTEGER,                          INTENT (IN)    :: nwlt_loc,  itype
    REAL (pr), DIMENSION (nwlt_loc),      INTENT (INOUT) :: p
    REAL (pr), DIMENSION (nwlt_loc, n_var_time_levels), INTENT (INOUT) :: u

    INTEGER, PARAMETER             :: meth = 1 !--High order scheme
    INTEGER                        :: ii,i
    REAL (pr), DIMENSION (nwlt_loc)    :: div_rhs
    REAL (pr), DIMENSION (nwlt_loc, dim) :: d, diff, rhs
    REAL (pr), DIMENSION (:,:,:) ,ALLOCATABLE :: uu,vv,ww
    REAL (pr), DIMENSION (:,:,:)   ,ALLOCATABLE :: u_out!test
    REAL (pr), DIMENSION (nwlt_loc, n_var_time_levels):: u2!test

    REAL (pr) :: pi2
    LOGICAL   :: init_fft_done = .FALSE.
    INTEGER :: alloc_stat
    
    
    ALLOCATE (sol_rhs(nwlt_loc,dim), STAT=alloc_stat)
    IF (alloc_stat.ne.0) THEN
       PRINT *, 'ERROR: solenoid, ALLOCATE(sol_rhs) of size', nwlt_loc*dim
       STOP 1
    END IF

    IF (itype == 0) THEN !--Euler first-order
       sol_rhs  =  u(:,n2:n2+dim-1)/dt
       div_rhs = div(sol_rhs, nwlt_loc, j_lev, meth+4)
       IF ( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Compatible boundary conditions 
          DO ii = 1, 2*dim 
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary
                !original 
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = 0.0_pr
                !div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1)
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1)
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim ==3) THEN !--Front boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim ==3) THEN !--Behind boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             END IF
          END DO
       END IF
       CALL Linsolve (p, div_rhs, tol2, nwlt_loc, 1, Laplace, Laplace_diag) 
       u(:,n2:n2+dim-1) = u(:,n2:n2+dim-1) - dt * grad(p,nwlt_loc,j_lev,meth+2)
    ELSE IF (itype == 1) THEN !--Rotational first-order
       d    = nl(u(:,n2:n2+dim-1),u(:,n2:n2+dim-1),nwlt_loc,j_lev,1,inl)
       diff = vis( u(:,n2:n2+dim-1),nwlt_loc,j_lev,1,1) !+ &
       !sgs_mdl_force( u(:,n2:n2+dim-1),nwlt_loc,j_lev,1)
       sol_rhs  =  u(:,n2:n2+dim-1)/dt - d + diff
       div_rhs = div(sol_rhs, nwlt_loc, j_lev, meth+4)
       IF ( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Compatible boundary conditions 
          DO ii = 1, 2*dim 
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN                    !--Left boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1)
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim ==3) THEN !--Front boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim ==3) THEN !--Behind boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             END IF
          END DO
       END IF
       CALL Linsolve (p, div_rhs, tol2, nwlt_loc, 1, Laplace, Laplace_diag) 
       u(:,n2:n2+dim-1) = u(:,n2:n2+dim-1) + dt * (-grad(p,nwlt_loc,j_lev,meth+2) - d + diff)
    ELSE IF (itype == 2) THEN !--Second-order (explicit advection)
       d    = 2.0_pr * nl(u(:,n0:n0+dim-1),u(:,n0:n0+dim-1),nwlt_loc,j_lev,1,inl) - &
            nl(u(:,n1:n1+dim-1),u(:,n1:n1+dim-1),nwlt_loc,j_lev,1,inl)
       diff = vis( u(:,n0:n0+dim-1),nwlt_loc,j_lev,1,1) !+ &
       !sgs_mdl_force( u(:,n0:n0+dim-1),nwlt_loc,j_lev,1)
       sol_rhs  =  (4.0_pr*u(:,n0:n0+dim-1)-u(:,n1:n1+dim-1))/(2.0_pr*dt) - d + diff
       div_rhs = div(sol_rhs, nwlt_loc, j_lev, meth+4)
       IF ( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Compatible boundary conditions  
          DO ii = 1, 2*dim 
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN                    !--Left boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1)
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim ==3) THEN !--Front boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim ==3) THEN !--Behind boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             END IF
          END DO
       END IF
       CALL Linsolve (p, div_rhs, tol2, nwlt_loc, 1, Laplace, Laplace_diag) 
       u(:,n2:n2+dim-1) = (4.0_pr*u(:,n0:n0+dim-1)-u(:,n1:n1+dim-1))/3.0_pr +&
            (2.0_pr*dt/3.0_pr) * (-grad(p,nwlt_loc,j_lev,meth+2) - d + diff) 
    ELSE IF (itype == 3) THEN !--Second-order (semi-implicit advection)
       d = nl(2.0_pr*u(:,n1:n1+dim-1)-u(:,n2:n2+dim-1),u(:,n0:n0+dim-1),nwlt_loc,j_lev,1,inl)
       diff = vis( u(:,n0:n0+dim-1),nwlt_loc,j_lev,1,1) !+ &
       !sgs_mdl_force( u(:,n0:n0+dim-1),nwlt_loc,j_lev,1)
       sol_rhs =  (4.0_pr*u(:,n0:n0+dim-1)-u(:,n1:n1+dim-1))/(2.0_pr*dt) - d + diff
       div_rhs = div(sol_rhs, nwlt_loc, j_lev, meth+4)
       IF ( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) THEN !--Compatible boundary conditions 
          DO ii = 1, 2*dim 
             IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN                    !--Left boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = 0.0_pr
             ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1)
             ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2)
             ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim ==3) THEN !--Front boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim ==3) THEN !--Behind boundary
                div_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev)) = sol_rhs(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),3)
             END IF
          END DO
       END IF
       CALL Linsolve (p, div_rhs, tol2, nwlt_loc, 1, Laplace, Laplace_diag)
       u(:,n2:n2+dim-1) = (4.0_pr*u(:,n0:n0+dim-1)-u(:,n1:n1+dim-1))/3.0_pr + &
            (2.0_pr*dt/3.0_pr) * (-grad(p,nwlt_loc,j_lev,meth+2) - d + diff)
    END IF
    DEALLOCATE (sol_rhs)
!!$  END IF
    div_rhs = ABS(div(u(:,n2:n2+dim-1),nwlt_loc,j_lev,meth+4))
    IF (wlog) WRITE (6,'("Linf Divergence after = ",es10.4)') MAXVAL(div_rhs(1:Nwlt_lev(j_lev,0))) !--Only include internal points
  END SUBROUTINE solenoid



  !
  ! calculate viscous term 
  !

  FUNCTION vis ( u, nlocal, jlev, meth, itype)
    USE precision
    USE pde
    IMPLICIT NONE

    INTEGER,                         INTENT (IN) :: nlocal, jlev, meth, itype
    REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: u
    REAL (pr), DIMENSION (nlocal,dim) :: vis

    INTEGER                                      :: idim
    REAL (pr), DIMENSION (nlocal,3-MOD(dim,3))   :: w ! vorticity, if dim=2 then w(1), dim==3 then w(1:3)
    REAL (pr), DIMENSION (nlocal,dim)            :: du, d2u




    IF (itype == 0) THEN      !--Standard form
       DO idim = 1, dim
          CALL c_diff_fast(u(:,idim), du, d2u, jlev, nlocal, meth, 01, 1, 1, 1)
          vis(:,idim) = nu * SUM(d2u,2) ! SUM over second dimension of d2u
       END DO
    ELSE IF (itype == 1) THEN !--Rotational form 

       w = curl ( u, nlocal,jlev, meth)
       IF( dim == 2) THEN
          CALL c_diff_fast(w, du, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
          vis(:,1) = -nu * du(:,2)
          vis(:,2) = nu *  du(:,1)
       ELSE IF( dim == 3) THEN
          vis  = nu *curl ( -w, nlocal,jlev, meth)
          !now vis = - curl( curl( u))
       END IF

    END IF


  END  FUNCTION vis


  !--**********************************************
  !--End subroutines defining time advancement
  !--**********************************************





  FUNCTION Integrate (f, nwlt)
    USE precision
    USE parallel
    IMPLICIT NONE

    INTEGER ,    INTENT (IN)    :: nwlt
    REAL (pr), DIMENSION (nwlt) :: f
    REAL (pr) :: Integrate

    !must att call to update_db_from_u for f and thenback to f
    IF ( TYPE_DB == DB_TYPE_LINES )  THEN
       PRINT *, 'Routine Integrate must be updated for db_lines. exiting...'
       stop
    END IF
    
    
    !--Forward wavelet transform
    CALL c_wlt_trns (f, 1, 1, 1, HIGH_ORDER, WLT_TRNS_FWD)
    
    !--Calculate integral by summing wavelet coefficients and normalizing
    Integrate = SUM(f) * PRODUCT(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/PRODUCT(mxyz(1:dim))
    CALL parallel_global_sum( REAL=Integrate )
    
  END FUNCTION Integrate






END MODULE time_int_meth2_mod
