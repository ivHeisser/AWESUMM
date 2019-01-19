MODULE equations_compressible_IC
  USE precision
  USE sizes
  USE share_kry
  USE pde
  USE elliptic_mod
  USE variable_mapping
  USE equations_compressible_vars
  USE equations_compressible_utils
  USE equations_compressible_thrm_func
  USE print_array
  USE vector_util_mod
  USE surface_tension
  USE wlt_trns_vars



  REAL (pr), ALLOCATABLE :: kappa_avg(:), dkappa_avg(:,:), bD_avg(:)!, tmp_save(:)
  PROCEDURE (Y_fun), POINTER :: pY


  PUBLIC :: &
    initial_condition_surface_tension

    ABSTRACT INTERFACE
      SUBROUTINE Y_fun(YAll, f, nlocal, Nspec)
        USE precision
        USE wlt_vars
        IMPLICIT NONE
        INTEGER,                             INTENT(IN)  :: nlocal, Nspec
        REAL (pr), DIMENSION (nlocal),       INTENT(OUT) :: f
        REAL (pr), DIMENSION (nlocal,Nspec), INTENT(OUT) :: YAll
      END SUBROUTINE
    END INTERFACE
CONTAINS
    SUBROUTINE initial_condition_surface_tension(ulocal, YAll_pr, f, nlocal, ne_local, t_local, scl, scl_fltwt, iter, pY_loc, delta)
      IMPLICIT NONE
      INTEGER,   INTENT (IN) :: nlocal, ne_local
      INTEGER  , INTENT (INOUT) :: iter
      REAL (pr), INTENT (IN) :: t_local
      REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (INOUT) :: YAll_pr
      REAL (pr), DIMENSION (nlocal),          INTENT (INOUT) :: f
      REAL (pr),                              INTENT (IN)    :: scl(1:n_var), scl_fltwt, delta
      REAL (pr), DIMENSION (ne_local)           :: scl_u
      REAL (pr), DIMENSION (nlocal)             :: tmp_new, tmp_old
      REAL (pr), DIMENSION (nlocal,dim)         :: vect_arr
      REAL (pr), DIMENSION (nlocal,dim,dim)     :: omega
      REAL (pr), DIMENSION (nlocal,Nspec+1)     :: tmp
      REAL (pr), DIMENSION (Nspec+1,nlocal,dim) :: du, d2u_dummy
      REAL (pr)          :: tmp_delta, tol_TP=1.0E-5_pr, floor = 1.0E-10_pr, MinA, MaxA, identity(dim,dim)
      INTEGER, PARAMETER ::  meth=1
      INTEGER                       :: i, j, l, steps, kry_p_h, len_iter_h
      INTEGER, DIMENSION (ne_local) :: clip
      PROCEDURE (Y_fun), POINTER    :: pY_loc
      pY => pY_loc
      clip  = 0.0_pr
      steps = 20
      ! scl_u = 1.0_pr
      ! print*,'delete tmp_save'
      ! CALL reallocate_scalar (tmp_save,nlocal)
      CALL reallocate_scalar (bD_avg, nlocal)
      CALL reallocate_scalar (kappa_avg, nlocal)
      CALL reallocate_vector (dkappa_avg,nlocal, dim)
      CALL reallocate_matrix (grad_YAll_prev, Nspec, nlocal, dim)

      CALL fraction_avg1 (bd_avg, bD_in, YAll_prev)
      CALL fraction_avg1 (kappa_avg, kk_in, YAll_prev)
      tmp(1:nlocal,1:Nspec) = YAll_prev(1:nlocal,1:Nspec)
      tmp(1:nlocal,Nspec+1) = kappa_avg(1:nlocal)
      CALL c_diff_fast (tmp, du, d2u_dummy, j_lev, nlocal, meth, 10, Nspec+1, 1, Nspec+1)

      grad_YAll_prev(1:Nspec,1:nlocal,1:dim)  = du(1:Nspec,1:nlocal,1:dim)
      dkappa_avg(1:nlocal,1:dim) = du(Nspec+1,1:nlocal,1:dim)

      CALL MIN_MAX_ARR(ulocal(:,n_temp), nlocal, MinA, MaxA)
      IF (par_rank.EQ.0) print*,'Min/Max Temp =',MinA, MaxA


      IF (ABS(MaxA-MinA)<floor) THEN
        vect_arr(1:nlocal,1:dim) = cp_in(1)*du(1,1:nlocal,1:dim) ! temporal array
        DO l=2,Nspec
          vect_arr(1:nlocal,1:dim) = vect_arr(1:nlocal,1:dim) + cp_in(l)*du(l,1:nlocal,1:dim)
        END DO
        ulocal(1:nlocal,n_den) = Density_mix (ulocal(1:nlocal,n_prs), ulocal(1:nlocal,n_temp), YAll_prev, nlocal)
        tmp_new(1:nlocal) = ABS((ulocal(1:nlocal,n_den)*ulocal(1:nlocal,n_temp)*bD_avg/kappa_avg)*delta*L2_norm_1D(vect_arr(1:nlocal,1:dim),2))
        CALL MIN_MAX_ARR(tmp_new, nlocal, MinA, MaxA)
        IF (par_rank.EQ.0) print*, 'Min/Max dT_estim =', MinA, MaxA
      END IF

      scl_u(n_temp)  = Val_less_or_more_floor((MaxA - MinA)/2.0_pr, floor, 1.0_pr) ! WEugene: questions?
      CALL MIN_MAX_ARR(ulocal(:,n_prs), nlocal, MinA, MaxA)
      IF (par_rank.EQ.0) print*,'Min/Max Pressure =',MinA, MaxA
      scl_u(n_prs)  = Val_less_or_more_floor((MaxA - MinA)/2.0_pr, floor, 1.0_pr)  ! WEugene: questions?
      IF (par_rank.EQ.0) print*,'scl_u(n_prs)=', scl_u(n_prs), ' scl_u(n_temp)=', scl_u(n_temp)

          CALL PRINT_MINMAX_ARRAY(kappa_avg,'kk_avg')
          CALL PRINT_MINMAX_ARRAY(bd_avg,'bd_avg')


      ! print*, '!WarningTurn on pressure calculation'
      ! ! print*,'!Warningcorrect steps=0 !!!'
      i = 0
      tmp_old = ulocal(:,n_prs)
      tmp_new = ulocal(:,n_prs)
      tmp_delta = 10.0_pr

      DO WHILE(i.EQ.0 .OR. (i.LE.steps .AND. tmp_delta.GT.tol_TP))
        if (par_rank.eq.0) print*, 'rhs of Pressure was redefined:  calc_f=.TRUE.'
        f = Laplace_P_rhs (f, ulocal(:,n_temp), tmp_old, nlocal, meth, calc_f=.TRUE.)
        ! f = Laplace_P_rhs (f, ulocal(:,n_temp), tmp_old, nlocal, meth, calc_f=.FALSE.)
        CALL PRINT_MINMAX_ARRAY(f, 'fP_new') ! don't do it
        CALL PRINT_MINMAX_ARRAY(tmp_old, 'p_old')
        CALL Linsolve (tmp_new, f, tol2, nlocal, 1, clip(n_prs), Laplace_P, Laplace_P_diag, SCL=scl_u(n_prs))
        CALL PRINT_MINMAX_ARRAY(tmp_new, 'p_new')
        IF (.NOT.GRAV) i = i + steps
        tmp_delta = MAXVAL(ABS(tmp_old - tmp_new))
        CALL parallel_global_sum (REALMAXVAL=tmp_delta)
        tmp_old = tmp_new
        i = i + 1
      END DO
      ulocal(:,n_prs) = tmp_new

      tmp_new = f - Laplace_P (j_lev, ulocal(:,n_prs), nlocal, 1, HIGH_ORDER)
      DO i=1,nlocal
        IF(tmp_new(i)>eps) print*,i, ' LP-f=', tmp_new(i), ' f=',f(i)
      END DO
      ! print* , tmp_new
      CALL PRINT_MINMAX_ARRAY(tmp_new, 'check momentum pressure:')

      ! ulocal(:,n_prs) = tmp_new
      ! print*, '!WarningTurn on pressure calculation'
      IF (THERMODIFFUSION) THEN
        i = 0
        tmp_old = ulocal(:,n_temp)
        tmp_new = ulocal(:,n_temp)
        tmp_delta = 10.0_pr

        DO WHILE(i.EQ.0 .OR. (i.LE.steps .AND. tmp_delta.GT.tol_TP))
          f = Laplace_T_rhs (tmp_old, ulocal(:,n_prs), nlocal, meth)
          CALL PRINT_MINMAX_ARRAY(f, 'fT')
          CALL PRINT_MINMAX_ARRAY(tmp_new, 'tmp_old')
          kry_p_h = kry_p
          len_iter_h = len_iter
          kry_p = 20
          len_iter = 1
          IF (divTflag)      CALL Linsolve (tmp_new, f, tol2, nlocal, 1, clip(n_temp), Laplace_T, Laplace_T_diag, SCL=scl_u(n_temp))
          IF (.NOT.divTflag) CALL Linsolve (tmp_new, f, tol2, nlocal, 1, clip(n_temp), Laplace_T_nondiv, Laplace_T_nondiv_diag, SCL=scl_u(n_temp))
          kry_p = kry_p_h
          len_iter = len_iter_h
          tmp_delta = MAXVAL(ABS(tmp_old - tmp_new))
          CALL parallel_global_sum (REALMAXVAL=tmp_delta)
          tmp_old = tmp_new
          i = i + 1
          IF(par_rank.EQ.0) print*, 'iter=', i, 'residual=', tmp_delta, '>tol=', tol_TP
          CALL PRINT_MINMAX_ARRAY(tmp_new, 'temp_new')
        END DO
        ! tmp_new = f - Laplace_T (j_lev, ulocal(:,n_temp), nlocal, 1, HIGH_ORDER)
        ! DO i=1,nlocal
        !   IF(tmp_new(i)>1e-7) print*,i, ' LT-f=', tmp_new(i), ' f=',f(i)
        ! END DO
        ! CALL PRINT_MINMAX_ARRAY(tmp_new, 'check momentum temperature:')
        IF(par_rank.EQ.0) print*,'end of iteration'
        ulocal(:,n_temp) = tmp_new
      END IF
      omega = calc_omega ( grad_YAll_prev(1:Nspecm,1:nlocal,1:dim))

      identity = 0.0_pr
      FORALL (i = 1:dim) identity(i,i) = 1.0_pr

      FORALL (i = 1:nlocal) omega(i,:,:) = omega(i,:,:) - Eu*ulocal(i,n_prs)*identity(:,:)
      vect_arr = div_Sij( omega, nlocal)
      CALL PRINT_MINMAX_ARRAY_2D_ANY(vect_arr, '2D: grad P - div Omega', dim)
      CALL PRINT_MINMAX_ARRAY(minval(vect_arr,DIM=2), '1D: minval(grad P - div Omega)')
      CALL PRINT_MINMAX_ARRAY(maxval(vect_arr,DIM=2), '1D: maxval(grad P - div Omega)')
      CALL PRINT_MINMAX_ARRAY(L2_norm_1D(vect_arr,2), '1D: L2(grad P - div Omega)')

      CALL c_diff_fast(ulocal(:,n_prs), vect_arr, d2u_dummy(1,:,:), j_lev, nlocal, meth, 10, 1, 1,1)
      CALL PRINT_MINMAX_ARRAY_2D_ANY(-Eu*vect_arr(:,:) + div_Sij( calc_omega ( grad_YAll_prev(1:Nspecm,1:nlocal,1:dim)), nlocal), '2D_deriv: grad P - div Omega', dim)
      CALL PRINT_MINMAX_ARRAY(minval(-Eu*vect_arr(:,:) + div_Sij( calc_omega ( grad_YAll_prev(1:Nspecm,1:nlocal,1:dim)), nlocal), DIM=2), '1D_deriv: minval(grad P - div Omega)')
      CALL PRINT_MINMAX_ARRAY(maxval(-Eu*vect_arr(:,:) + div_Sij( calc_omega ( grad_YAll_prev(1:Nspecm,1:nlocal,1:dim)), nlocal), DIM=2), '1D_deriv: maxval(grad P - div Omega)')
      CALL PRINT_MINMAX_ARRAY(L2_norm_1D(-Eu*vect_arr(:,:) + div_Sij( calc_omega ( grad_YAll_prev(1:Nspecm,1:nlocal,1:dim)), nlocal), 2), 'L2_deriv: maxval(grad P - div Omega)')
      DEALLOCATE(bD_avg)
      DEALLOCATE(kappa_avg)
      DEALLOCATE(dkappa_avg)
      DEALLOCATE(grad_YAll_prev)
    END SUBROUTINE

    FUNCTION Laplace_P (jlev, ulocal, nlocal, ne_local, meth)

      IMPLICIT NONE
      INTEGER,                       INTENT (IN)    :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal) :: Laplace_P
      REAL (pr), DIMENSION (1,nlocal,dim) :: du, d2u
      INTEGER :: N_in

      INTEGER :: face_type, nloc, idim
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
      Laplace_P = 0.0_pr
      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      N_in = Nwlt_lev(jlev,0)
      CALL c_diff_fast (ulocal, du, d2u, jlev, nlocal, meth, 01, 1, 1, 1)

      Laplace_P(1:N_in) = Eu*SUM(d2u(1,1:N_in,:),DIM=2)

      !--Boundary points.
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              Laplace_P(iloc(1:nloc))  = ulocal(iloc(1:nloc)) ! each BC is Dirichlet
            END IF
         END IF
      END DO
      ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_P, 'Laplace_P', nlocal)
    END FUNCTION Laplace_P

    FUNCTION Laplace_P_rhs (f, Temp, Press, nlocal, meth, calc_f) RESULT(rhs)

      IMPLICIT NONE
      LOGICAL,                       INTENT (IN)    :: calc_f
      INTEGER,                       INTENT (IN)    :: nlocal, meth
      REAL (pr), DIMENSION (nlocal), INTENT (IN)    :: Temp, Press
      REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: f
      REAL (pr), DIMENSION (nlocal)           :: rhs
      REAL (pr), DIMENSION (MAX(1,Nspecm),nlocal,dim)     :: du,d2u
      REAL (pr), DIMENSION (nlocal, Nspec)    :: rho_spc
      REAL (pr), DIMENSION (nlocal)           :: rho_m
      REAL (pr), DIMENSION (nlocal,dim)       :: g_avg
      INTEGER :: i, meth1, meth2

      INTEGER :: face_type, nloc, idim
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc

      rhs = 0.0_pr
      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO

      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD
      IF (GRAV) THEN
        rho_spc = Density(Press, Temp, nlocal, is_gas=.TRUE., is_liq=.TRUE.)
        rho_m   = SUM(rho_spc*YAll_prev,DIM=2)
        CALL c_diff_fast (rho_m, du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)

        DO i=1,dim
          IF (Nspec>1) THEN
            CALL fraction_avg1 (g_avg(:,i), gr_in(1+Nspec*(i-1):Nspec*i), YAll_prev)
          ELSE
            g_avg(:,i) = gr_in(Nspec*i)
          END IF
        END DO
        rhs =  SUM(g_avg(:,:)*du(1,:,:), DIM=2)
      END IF
      ! more general way to find pressure field:
      IF (calc_f) THEN
        PRINT*,'f=DivDivOmega is calculated numerically... '
        CALL c_diff_fast(YAll_prev(:,1:Nspecm), du(1:Nspecm,:,:), d2u(1:Nspecm,:,:), j_lev, nlocal,meth, 10, Nspecm, 1, Nspecm)  !dY/dx
        CALL div_div_Sij(calc_omega(du), nlocal, f)
        CALL PRINT_MINMAX_ARRAY(f,'f_numerical_diff')
      ENDIF
      rhs = rhs + f
      !*******************************************************************************
      !--Boundary points.
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              rhs(iloc(1:nloc))  = Press(iloc(1:nloc)) ! each BC is Dirichlet
            END IF
         END IF
      END DO
      ! CALL PRINT_MINMAX_ARRAY_1D_ANY(rhs, 'rhs',nlocal)
    END FUNCTION Laplace_P_rhs

    FUNCTION Laplace_P_diag (jlev,  nlocal, ne_local, meth)
      USE precision
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_P_diag

      INTEGER :: i, ii, ie, shift, idim, jdim, N_in
      REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
      Laplace_P_diag = 0.0_pr
      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      N_in = Nwlt_lev(jlev,0)
      CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 01)

       DO ie=1, ne_local
         shift = (ie - 1)*nlocal
         DO idim=1,dim
            Laplace_P_diag(shift+1:shift+ N_in) = &
                 Laplace_P_diag(shift+1:shift+ N_in) + Eu*d2u(1: N_in,idim)
         END DO
       !--Boundary points
         DO face_type = 0, 3**dim - 1
            face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
            IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
               CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
               IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                 Laplace_P_diag(shift+iloc(1:nloc)) = 1.0_pr
               END IF
            END IF
         END DO
       END DO
       ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_P_diag, 'Laplace_P_diag',nlocal)
    END FUNCTION Laplace_P_diag


    FUNCTION Laplace_T (jlev, ulocal, nlocal, ne_local, meth)

      IMPLICIT NONE
      INTEGER,                                INTENT (IN)    :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_T
      REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
      REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad, du_dummy
      INTEGER :: i, j, k, ii, N_in, wlt_type, j_df

      INTEGER :: face_type, nloc, idim, meth1, meth2
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
      Laplace_T = 0.0_pr

      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      N_in = Nwlt_lev(jlev,0)
      meth1 = meth                    ! it needs for coupled variables
      meth2 = meth

      CALL c_diff_fast (ulocal, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
      d2u_divgrad = 0.0_pr

      ! here must be specific treatment if we use divergent form or operator.
      ! 1:N_in are internal points, then boundary points are listed.
      ! boundary points must be calculated simultaneously!
      ! otherwise garbage will be in BC points and after taking derivative
      ! garbage will be NOT ONLY in BC points, BUT internal points near boundaries
      DO j = 1, jlev
        DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
            !face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
            DO j_df = j, j_lev
              DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i     ! index on j_lev mesh
                ii = i+ indx_DB(jlev,wlt_type,face_type,j)%shift  ! index on jlev mesh used by multilevel solver
                du(1,ii,:) = du(1,ii,:)*kappa_avg(i)              ! example: penal(i)/eta_chi*u(ii). see OLEG: bio_Darcy.f90
              END DO
            END DO
          END DO
        END DO
      END DO



      ! DO face_type = 0, 3**dim - 1
      !   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
      !   CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
      !   IF(nloc > 0 ) THEN ! 2-D & 3-D cases
      !     DO idim=1,dim
      !       du(1,iloc(1:nloc),idim)= du(1,iloc(1:nloc),idim)*kappa_avg(iloc(1:nloc))
      !     END DO
      !   END IF
      ! END DO
      ! FORALL(i=1:ne_local) du(i,:,:) = du(1,:,idim)*SPREAD(kappa_avg(1:nlocal),DIM=2, NCOPIES=dim)
      CALL c_diff_fast(du, d2u_divgrad, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )! meth changed!


      DO idim = 1,dim
         Laplace_T(1:N_in) = Laplace_T(1:N_in) + d2u_divgrad(idim,1:N_in,idim) ! defining only internal points
      END DO
        !--Boundary points.
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              Laplace_T(iloc(1:nloc))  = ulocal(iloc(1:nloc)) ! each BC is Dirichlet
            END IF
         END IF
      END DO
      ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_T, 'Laplace_T',nlocal)
      ! CALL CHECK_NAN_ARR (Laplace_T)
    END FUNCTION Laplace_T


    FUNCTION Laplace_T_diag (jlev,  nlocal, ne_local, meth)
      USE precision
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_T_diag

      INTEGER :: idim, meth1, meth2, N_in
      REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc

      meth1 = meth
      meth2 = meth

      Laplace_T_diag = 0.0_pr
      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      N_in = Nwlt_lev(jlev,0)
      ! order of points in the array: internal 1:jlev, then boundary points:
      CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -01) ! neative ID means just using of second method

      Laplace_T_diag(1:N_in) = kappa_avg(1:N_in)*SUM(d2u(1:N_in,1:dim), DIM=2)
       !--Boundary points
      DO face_type = 0, 3**dim - 1
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
           CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
           IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             Laplace_T_diag(iloc(1:nloc)) = 1.0_pr
           END IF
        END IF
      END DO
       ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_T_diag, 'Laplace_T_diag',nlocal)
    END FUNCTION Laplace_T_diag


    FUNCTION Laplace_T_nondiv (jlev, ulocal, nlocal, ne_local, meth)

      IMPLICIT NONE
      INTEGER,                                INTENT (IN)    :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_T_nondiv
      REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
      INTEGER :: N_in

      INTEGER :: face_type, nloc, idim, meth1, meth2
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
      ! Laplace_T_nondiv = 0.0_pr

      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      N_in = Nwlt_lev(jlev,0)
      CALL c_diff_fast (ulocal, du, d2u, jlev, nlocal, meth, 11, ne_local, 1, ne_local)




      ! DO j = 1, jlev
      !    DO wlt_type = MIN(j-1,1),2**dim-1
      !       DO face_type = 0, 3**dim - 1
      !          DO j_df = j, j_lev
      !             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
      !                i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i     !index on j_lev mesh
      !                ii = i+ indx_DB(jlev,wlt_type,face_type,j)%shift  !index on jlev mesh used by multilevel solver
      !                Laplace_IC(ii) = Laplace_IC(ii) - penal(i)/eta_chi*u(ii)
      !                kappa_avg(1: N_in)*SUM(d2u(1,1: N_in,:),DIM=2) &
      !                      + SUM(dkappa_avg(1:N_in,:)*du(1,1:N_in,:),DIM=2)
      !             END DO
      !          END DO
      !       END DO
      !    END DO
      ! END DO




      Laplace_T_nondiv(1: N_in) = kappa_avg(1:N_in)*SUM(d2u(1,1:N_in,:),DIM=2) &
            + SUM(dkappa_avg(1:N_in,:)*du(1,1:N_in,:),DIM=2)
        !--Boundary points.
        DO face_type = 0, 3**dim - 1
           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
           IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
              CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
              IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                Laplace_T_nondiv(iloc(1:nloc))  = ulocal(iloc(1:nloc)) ! each BC is Dirichlet
              END IF
           END IF
        END DO

        ! tmp_save = 0.0_pr
        ! tmp_save = Laplace_T_nondiv
      ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_T_nondiv, 'Laplace_T_nondiv',nlocal)
      ! CALL CHECK_NAN_ARR(Laplace_T_nondiv)
    END FUNCTION Laplace_T_nondiv

    FUNCTION Laplace_T_rhs (Temp, Press, nlocal, meth) RESULT(rhs)

      IMPLICIT NONE
      INTEGER,                       INTENT (IN) :: nlocal, meth
      REAL (pr), DIMENSION (nlocal), INTENT (IN) :: Temp, Press
      REAL (pr), DIMENSION (nlocal)              :: rhs
      REAL (pr), DIMENSION (1,nlocal,dim)        :: du
      REAL (pr), DIMENSION (nlocal, Nspec)       :: rho_spc
      REAL (pr), DIMENSION (dim ,nlocal,dim)     :: d2u_divgrad, du_dummy
      REAL (pr), DIMENSION (nlocal)              :: rho_m
      INTEGER :: i, meth1, meth2

      INTEGER :: face_type, nloc, idim
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc


      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      rho_spc = Density(Press, Temp, nlocal, is_gas=.TRUE., is_liq=.TRUE.)
      rho_m   = SUM(rho_spc*YAll_prev,DIM=2)

      FORALL(i=1:nlocal) du(1,i,:) = SUM(grad_YAll_prev(1:Nspec,i,1:dim)*SPREAD(cp_in(1:Nspec),DIM=2,NCOPIES=dim),DIM=1) &
            * rho_m(i)*Temp(i)*bD_avg(i)
      d2u_divgrad = 0.0_pr
      CALL c_diff_fast(du(1,:,:), d2u_divgrad, du_dummy, j_lev, nlocal, meth, 10, dim, 1, dim )! meth changed!

      rhs(:) = - (d2u_divgrad(1 ,:,1))
      DO idim = 2,dim
         rhs(:) = rhs(:) - d2u_divgrad(idim ,:,idim)
      END DO
      !--Boundary points.
      ! print*,'Boundary points. Laplace_T_rhs!!!'
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              rhs(iloc(1:nloc))  = Temp(iloc(1:nloc)) ! each BC is Dirichlet
            END IF
         END IF
      END DO
      CALL PRINT_MINMAX_ARRAY_1D_ANY(rhs, 'rhs_T',nlocal)
    END FUNCTION Laplace_T_rhs


    FUNCTION Laplace_T_nondiv_diag (jlev,  nlocal, ne_local, meth)
      USE precision
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_T_nondiv_diag

      INTEGER :: i, ii, idim, jdim, N_in
      REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc

      Laplace_T_nondiv_diag = 0.0_pr
      i_p_face(0) = 1
      DO idim=1,dim
         i_p_face(idim) = i_p_face(idim-1)*3
      END DO
      N_in = Nwlt_lev(jlev,0)
      ! order of points in the array: internal 1:jlev, then boundary points:
      CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 11)

      Laplace_T_nondiv_diag(1:N_in) = kappa_avg(1:N_in)*SUM(d2u(1:N_in,:),DIM=2) &
                      + SUM(dkappa_avg(1:N_in,:)*du(1:N_in,:),DIM=2)
    !--Boundary points
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              Laplace_T_nondiv_diag(iloc(1:nloc)) = 1.0_pr
            END IF
         END IF
      END DO
       ! CALL PRINT_MINMAX_ARRAY_1D_ANY(ABS(Laplace_T_nondiv_diag), 'ABS(Laplace_T_nondiv_diag) check for Zero',nlocal)
    END FUNCTION Laplace_T_nondiv_diag

END MODULE equations_compressible_IC
