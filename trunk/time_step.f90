module time_step
  USE debug_vars
  USE wlt_trns_mod
  USE vector_util_mod
  USE nonlinear
  USE util_mod
  USE user_case
  USE penalization, only: penal,eta_chi
  IMPLICIT NONE
CONTAINS

  SUBROUTINE advance_one_step (u, p, nlocal, neq, t_local)
    USE share_kry
    USE precision
    USE util_vars
    USE pde
    USE share_consts
    USE parallel
    USE penalization
    IMPLICIT NONE

    INTEGER,                         INTENT (IN)    :: nlocal, neq
    REAL (pr),                       INTENT (INOUT) :: t_local
    REAL (pr), DIMENSION (nlocal),     INTENT (INOUT) :: p   
    REAL (pr), DIMENSION (nlocal,neq), INTENT (INOUT) :: u

    INTEGER                         :: k
    REAL (pr)                       :: err, cfl
    REAL (pr)                       :: drag, lift
    REAL (pr), DIMENSION (dim)      :: force
    REAL (pr), DIMENSION (nlocal)  :: p_b
    REAL (pr), DIMENSION (nlocal,neq) :: du, u_big, u_small_1, u_small_2
    REAL (pr), DIMENSION (nwlt,dim) ::  u_force
    !  REAL (pr), PARAMETER            :: t_adapt =  2e-02_pr !moved to share_kry, read in as input parameter
    REAL (pr), DIMENSION (:), ALLOCATABLE :: err_mask
    LOGICAL                         :: dt_fix

    REAL (pr) :: err2(1:n_integrated),err3(1:n_integrated),err4(1:n_integrated)  !TEST
    INTEGER :: ierr !TEST

    told = t_local
    n = nlocal * n_integrated
    ne = n_integrated
    ng = nlocal

    IF(ALLOCATED(err_mask)) DEALLOCATE (err_mask); 
    ALLOCATE (err_mask(1:nlocal));
    err_mask = 1.0_pr

    err = 1e10_pr
    k = 1
    ! May need to do this for restart?? DG   IF (t-t_begin>=t_adapt .AND. .NOT. first_loop_after_restart ) THEN !--Adaptive time step
    IF (t-t_begin>=t_adapt  ) THEN !--Adaptive time step
       write(6,'(/)')
       write(6,'(5x,"-------Adaptive time step --------",/)')
       DO WHILE (err>tol3)
          !--Calculate solution with time step 2*dt
          IF (k==1) THEN
             du = 0.0_pr
             p_b = p
             write(6,'(5x,"-------First, time step = 2*dt--------",/)')

             dt = dt*2.0_pr ; CALL calculate_time_step (u, u_big, du, p_b, nlocal, neq) ; dt = dt/2.0_pr
             dt_fix = .TRUE.
          ELSE
             dt = dt/2.0_pr
             u_big = u_small_1
             dt_fix = .FALSE.
          END IF

          !--Calculate solution with time step dt
          !p = p_b
          p = 0.5_pr*(p+p_b)

          write(6,'(/)')
          write(6,'(5x,"-------now, time step = dt--------",/)')

          CALL calculate_time_step (u, u_small_1, du, p, nlocal, neq)
          p_b = p

          !--Calculate another time step dt
          write(6,'(/)')
          write(6,'(5x,"-------another time step dt--------",/)')

          CALL calculate_time_step (u_small_1, u_small_2, du, p, nlocal, neq)

          !--Calculate error
          IF (imask_obstacle) THEN

          ELSE

             DO ierr =1,n_integrated
                err4(ierr) = MAX(SUM(dA*err_mask)*scl_global(ierr)**2,SUM(u_small_2(:,ierr)**2.0_pr*dA*err_mask))
                err3(ierr) = &
                     SQRT(SUM( (u_big(:,ierr)-u_small_2(:,ierr))**2*dA*err_mask)/MAX(SUM(dA*err_mask)*scl_global(ierr)**2,SUM(u_small_2(:,ierr)**2*dA*err_mask))) !--L2 error 
                PRINT *,'Relative error ', ierr ,  err3(ierr),  err4(ierr)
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
          dt = MIN(dtmax,1.25_pr*dt)
          PRINT *,'Increasing dt by 25%'
          dt_fix = .FALSE.
       END IF
    ELSE !--Non-adaptive time step

       if(par_rank.eq.0) write(6,'("------------Non-adaptive time step -------------")')

#ifdef TESTS
       !--time step adjustment based on CFL
       CALL cal_cfl (u(:,1:n_integrated), cfl)
       if(cfl < 1.0_pr) then
          !dt = min(dtmax,1.25*dt)
          CALL cal_cfl (u(:,1:n_integrated), cfl)
          print*,'new CFL',cfl
       end if
       if(cfl>0.75_pr) then
          print*, 'nonlinear solver needs dt be reduced!'
          !dt = min(dtmax, 0.75_pr*dt/cfl)
          CALL cal_cfl (u(:,1:n_integrated), cfl)
          print*,'CFL=',cfl,'in time step'
       end if
#endif

       du = 0.0_pr
       CALL calculate_time_step (u, u, du, p, nlocal, neq)
       t_local = t_local + dt
    END IF


    ! setup intial mapping for location of variables in field array u
    CALL map_veloc_timesteps

  END SUBROUTINE advance_one_step

  SUBROUTINE calculate_time_step (u_in, u_out, du, p, nlocal, neq)
    USE share_kry
    USE precision
    USE util_vars
    USE pde
    USE share_consts
    USE user_case
    USE SGS_incompressible
    USE parallel
    IMPLICIT NONE

    INTEGER,                         INTENT (IN)   :: nlocal, neq
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,neq), INTENT(IN)    :: u_in
    REAL (pr), DIMENSION (nlocal,neq), INTENT(OUT)   :: u_out
    REAL (pr), DIMENSION (nlocal,neq), INTENT(INOUT) :: du
    !REAL (pr), DIMENSION (nwlt,dim), INTENT(INOUT) :: u_force
    REAL (pr), DIMENSION (nlocal*neq)    :: rhs_local, rhs_BC_local
    REAL (pr), DIMENSION (nlocal,neq)    :: rhs_fas
    INTEGER, DIMENSION (neq) :: clip
    INTEGER                         :: ie!, shift
    INTEGER, PARAMETER              :: meth=1
    logical, parameter :: EXPLICIT = .false.
    REAL(pr) :: tmp1

    clip=1;
    !--Save old velocity in shared variable
!!$    DO ie = 1, neq
!!$       shift = (ie-1)*nlocal
!!$       u_prev_timestep(shift+1:shift+nlocal) = u_in(:,ie)
!!$    END DO

    rhs_local = user_nrhs(nlocal, neq, u_in,p)
    du = u_in ! input for time step
    if(par_rank.eq.0) write(6,'("Crank-Nicholson scheme")')
    CALL NONLINEAR_SOLVER (du(1:nlocal,1:neq), rhs_local, tol1, nlocal, neq, clip, Lw, Lw_diag, METHOD='FAS',SCL=scl_global(1:neq),verb=1)  !
    u_out = du ! output for time step

!!$    CALL explicit_time_step (u_in, u_out, du, p, nlocal, neq)

    !--Projection step
    if(par_rank.eq.0) write(6,'("Projection scheme")')

    CALL user_project (u_out, p, nlocal, meth)
    !
    !--Ensure u has zero mean
    !
    IF( zero_mean ) THEN
       DO ie = 1, neq
          tmp1 = SUM(u_out(:,ie)*dA)
          CALL parallel_global_sum( REAL=tmp1 )
          u_out(:,ie) = u_out(:,ie) - tmp1/sumdA_global
       END DO
       !the above effects boundary points
       u_out(Nwlt_lev(j_lev,0)+1:Nwlt_lev(j_lev,1),1:dim) = 0.0_pr
    END IF
  END SUBROUTINE calculate_time_step

  SUBROUTINE advance_space_time_step (uio, p, nlocal, neq, t_local)
    USE share_kry
    USE precision
    USE util_vars
    USE pde
    USE share_consts
    USE parallel
    USE penalization
    IMPLICIT NONE

    INTEGER,    INTENT (IN)    :: nlocal, neq
    REAL (pr),  INTENT (INOUT) :: t_local
    REAL (pr), DIMENSION (nlocal),     INTENT (INOUT) :: p   
    REAL (pr), DIMENSION (nlocal,neq), INTENT (INOUT) :: uio

    REAL (pr), DIMENSION (nlocal,neq)    :: fio
    INTEGER, DIMENSION (neq) :: clip

    clip=0
    told = t_local ! do I need this
    fio = reshape(user_nrhs (nlocal, neq, uio,p),(/nlocal,neq/))
    print*,maxval(abs(fio-uio)),'******************'
    CALL NONLINEAR_SOLVER (uio, fio, tol1, nlocal, neq, clip, Lu, Lu_diag, METHOD='FAS', SCL=scl_global(1:neq),verb=1)  !
    
    ! projection step to be consistent with time marching
    call user_project (uio, p, nlocal, 0)
    t_local = t_local + dt
    
    ! setup intial mapping for location of variables in field array u
    CALL map_veloc_timesteps
    
  END SUBROUTINE advance_space_time_step

  SUBROUTINE explicit_time_step (u_in, u_out, du, p, nlocal, neq)
    USE share_kry
    USE precision
    USE util_vars
    USE pde
    USE share_consts
    USE user_case
    USE SGS_incompressible
    IMPLICIT NONE

    INTEGER,                         INTENT (IN)   :: nlocal, neq
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,neq), INTENT(IN)    :: u_in
    REAL (pr), DIMENSION (nlocal,neq), INTENT(OUT)   :: u_out
    REAL (pr), DIMENSION (nlocal,neq), INTENT(INOUT) :: du
    !REAL (pr), DIMENSION (nwlt,dim), INTENT(INOUT) :: u_force
    REAL (pr), DIMENSION (nlocal*neq)    :: rhs_local, rhs_BC_local
    REAL (pr), DIMENSION (nlocal,neq)    :: rhs_fas
    INTEGER, DIMENSION (neq) :: clip
    INTEGER                         :: ie!, shift
    INTEGER, PARAMETER              :: meth=1
    REAL(pr) :: tmp1

    !explicit method
    du(1:nlocal,1:neq) = u_in(1:nlocal,1:neq) + dt*reshape(user_nrhs(nlocal, neq, u_in,p),(/nlocal,neq/))
    !explicit method

    u_out = du ! output for time step
    !
  END SUBROUTINE explicit_time_step

  !! Lcn and Lcn_diag are not used by this time integration routines
  FUNCTION Lcn (jlev, uio, nlocal, ne_local, meth)
    USE precision
    USE sizes
    USE pde
    USE share_kry
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lcn
    ! Local variables

    INTEGER :: i, ii, ie,idim
    real, parameter :: implicit_factor = 0.5_pr
    INTEGER, dimension(ne_local) :: shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du  
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u 

    do ie = 1, ne_local
       shift(ie) = nlocal*(ie-1)
    end do

    IF ( TYPE_DB .EQ. DB_TYPE_LINES ) THEN
       stop 'DB LINES IS INCOMPATIBLE IN LCN'
    else
       ! find 1st and 2nd deriviative of uio
       CALL c_diff_fast(uio, du, d2u, jlev, nlocal, meth, 11, ne_local , 1, ne_local ) 
    end IF

    DO ie = 1, ne_local
       Lcn(shift(ie)+1:shift(ie)+nlocal) &
            = uio(shift(ie)+1:shift(ie)+nlocal)/dt 
       !Advection
       do idim = 1, dim
          Lcn(shift(ie)+1:shift(ie)+nlocal) &
               = Lcn(shift(ie)+1:shift(ie)+nlocal) &
               + implicit_factor*uio(shift(idim)+1:shift(idim)+nlocal)*du(ie,1:nlocal,idim)
       end do
       !Diffusion
       do idim = 1, dim
          Lcn(shift(ie)+1:shift(ie)+nlocal) &
               = Lcn(shift(ie)+1:shift(ie)+nlocal) &
               - implicit_factor*ReInv(ie)*d2u(ie,1:nlocal,idim)
       end do
    end DO
    !--Set operator on boundaries
    IF(MINVAL(ABS(prd)) == 0) THEN
       CALL user_algebraic_BC (Lcn, uio, nlocal, ne_local, jlev, meth)
!!$       PRINT *, 'in Lcn after user_algebraic_BC:'
!!$       PRINT *, '  MINMAX(Lcn)=', MINVAL(Lcn), MAXVAL(Lcn)
!!$       PRINT *, '  MINMAX(u)=', MINVAL(u), MAXVAL(u)
    END IF


  END FUNCTION Lcn

  FUNCTION Lcn_diag (jlev, uio, nlocal, ne_local, meth)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lcn_diag

    !Local variables
    INTEGER :: ie, idim
    INTEGER, dimension(ne_local) :: shift
    real, parameter :: implicit_factor = 0.5_pr
    REAL (pr), DIMENSION (nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du,d2u_dummy

    do ie = 1, ne_local
       shift(ie) = nlocal*(ie-1)
    end do
    !
    IF ( TYPE_DB .EQ. DB_TYPE_LINES ) THEN
       stop 'DB LINES IS INCOMPATIBLE IN LCN'
    else
       CALL c_diff_diag(du(1,1:nlocal,1:dim), d2u, jlev, nlocal, meth, meth, 11)
       ! find 1st derivative of uio
       CALL c_diff_fast(uio, du, d2u_dummy, jlev, nlocal, meth, 10, ne_local , 1, ne_local ) 
    !
    end IF
    
    !--Form Crank-Nicholson system
    DO ie = 1, ne_local
       Lcn_diag(shift(ie)+1:shift(ie)+nlocal) = 1.0_pr/dt
!!$       print*,"CN",ie,maxval(abs(Lcn_diag)), 1.0_pr/dt
       !Advection
!!$       do idim = 1, dim
!!$          Lcn_diag(shift(ie)+1:shift(ie)+nlocal) = &
!!$               Lcn_diag(shift(ie)+1:shift(ie)+nlocal) &
!!$               + implicit_factor*du(ie,1:nlocal,idim)
!!$       end do
!!$       print*,"AD",ie,maxval(abs(Lcn_diag)) 
       !Diffusion
       do idim = 1, dim
          Lcn_diag(shift(ie)+1:shift(ie)+nlocal) = &
               Lcn_diag(shift(ie)+1:shift(ie)+nlocal) &
               - implicit_factor*ReInv(ie)*d2u(1:nlocal,idim)
       end do
!!$       print*,"DF",ie,maxval(abs(Lcn_diag)) 
    end DO

    !--Set operator on boundaries
    IF(MINVAL(ABS(prd)) == 0) CALL user_algebraic_BC_diag (Lcn_diag, nlocal, ne_local, jlev, meth)
  END FUNCTION Lcn_diag

end module time_step

