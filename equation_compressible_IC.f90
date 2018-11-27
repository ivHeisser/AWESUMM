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


  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
  USE wlt_trns_mod !c_diff_fast in wavelet_3d_tree.f90
  USE wlt_trns_vars
  USE wlt_trns_util_mod
  USE io_3d_vars
  USE util_mod
  USE util_vars
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE vector_util_mod
  USE field
  USE input_file_reader
  USE parallel
  USE hyperbolic_solver

  INTEGER :: dim_tmp
  REAL (pr), ALLOCATABLE :: kappa_avg(:), bD_avg(:), tmp_save(:)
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
    SUBROUTINE initial_condition_surface_tension(ulocal, YAll_pr, f, nlocal, ne_local, t_local, scl, scl_fltwt, iter, pY_loc)
      IMPLICIT NONE
      INTEGER,   INTENT (IN) :: nlocal, ne_local
      INTEGER  , INTENT (INOUT) :: iter
      REAL (pr), INTENT (IN) :: t_local
      REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (INOUT) :: YAll_pr
      REAL (pr), DIMENSION (nlocal),          INTENT (INOUT) :: f
      REAL (pr), INTENT (IN)   :: scl(1:n_var), scl_fltwt
      REAL (pr), DIMENSION (ne_local) :: scl_u
      REAL (pr), DIMENSION (nlocal)   :: tmp_new, tmp_old
      ! REAL (pr), DIMENSION (Nspecm,nlocal,dim) :: dY, d2Y
      REAL (pr) :: tmp_delta, tol_TP=1.0E-5_pr
      INTEGER, PARAMETER ::  meth=1
      INTEGER :: i, j, l, steps, kry_p_h, len_iter_h
      INTEGER, DIMENSION (ne_local) :: clip


      PROCEDURE (Y_fun), POINTER :: pY_loc
      pY => pY_loc

      clip  = 0.0_pr  !REAL(1-MIN(1,BCtype),pr) !BCtype !no clipping for Dirichlet BC
      scl_u = 1.0_pr
      dim_tmp = dim*(dim + 1)/2      ! indexs of omega array, where d2Omega_ij/dx_i dx_j
            print*,'delete tmp_save'
            CALL reallocate_scalar(tmp_save,nlocal)

      print*, '!!!!Turn on pressure calculation!!!!'
      steps = 0
      i = 0
      tmp_old = ulocal(:,n_prs)
      tmp_new = ulocal(:,n_prs)
              ! print*,'!!! delete T=P'
              ! ulocal(:,n_temp) = ulocal(:,n_prs)

      tmp_delta = 10.0_pr

      ! DO WHILE(i.EQ.0 .OR. (i.LE.steps .AND. tmp_delta.GT.tol_TP))
      !   f = Laplace_P_rhs (f, ulocal(:,n_temp), tmp_old, nlocal, meth, calc_f=.FALSE.)
      !   tmp_save = f
      !   CALL PRINT_MINMAX_ARRAY(f, 'fP_new')
      !   CALL PRINT_MINMAX_ARRAY(tmp_old, 'p_old')
      !   CALL Linsolve (tmp_new, f, tol2, nlocal, 1, clip(n_prs), Laplace_P, Laplace_P_diag, SCL=scl_u(n_prs))
      !   CALL PRINT_MINMAX_ARRAY(tmp_new, 'p_new')
      !   IF (.NOT.GRAV) i = i + steps
      !   tmp_delta = MAXVAL(ABS(tmp_old - tmp_new))
      !   tmp_old = tmp_new
      !   i = i + 1
      ! END DO
      ! ulocal(:,n_prs) = tmp_new
      print*, '!!!!Turn on pressure calculation!!!!'

      i = 0
      tmp_old = ulocal(:,n_temp)
      tmp_new = ulocal(:,n_temp)
      tmp_delta = 10.0_pr


      CALL reallocate_scalar(kappa_avg,nlocal)
      CALL reallocate_scalar(bD_avg,nlocal)
      CALL fraction_avg1(kappa_avg, kk_in, YAll_prev)
      CALL fraction_avg1 (bd_avg, bD_in, YAll_prev)
          CALL PRINT_MINMAX_ARRAY(kappa_avg,'kk_avg')
          CALL PRINT_MINMAX_ARRAY(bd_avg,'bd_avg')
          do j=0,30
            print*, j, BTEST(j,1), BTEST(j,2), BTEST(j,3), BTEST(j,4)
          end do
      DO WHILE(i.EQ.0 .OR. (i.LE.steps .AND. tmp_delta.GT.tol_TP))
        ! print*, '!!! uncomment f = Laplace_T_rhs'
        ! f = Laplace_T_rhs (tmp_old, ulocal(:,n_prs), nlocal, meth)
        ! kry_p_h = kry_p
        ! len_iter_h = len_iter
        ! kry_p = 20
        ! len_iter = 0
        !    CALL Linsolve (tmp_new, f, tol2, nlocal, 1, clip(n_temp), Laplace_T, Laplace_T_diag, SCL=scl_u(n_temp))
        ! kry_p = kry_p_h
        ! len_iter = len_iter_h
        CALL PRINT_MINMAX_ARRAY(f, 'fT_new')
        CALL PRINT_MINMAX_ARRAY(tmp_new, 'temp_new')
        tmp_delta = MAXVAL(ABS(tmp_old - tmp_new))
        tmp_old = tmp_new
        i = i + 1
        print*,'i=',i
      END DO
      tmp_save = tmp_new
      ! print*,'!!! redefine temp=1'
      ! ulocal(:,n_temp) = 1
      ulocal(:,n_temp) = tmp_new
    END SUBROUTINE

    FUNCTION Laplace_P (jlev, ulocal, nlocal, ne_local, meth)

      IMPLICIT NONE
      INTEGER,                                INTENT (IN)    :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_P
      REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
      ! REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad, du_dummy
      INTEGER :: i, j, l, ie, shift

      INTEGER :: face_type, nloc, idim
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
            ! print*,'!!! delete Laplace_P meth=',meth
      Laplace_P = 0.0_pr
      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO
      CALL c_diff_fast (ulocal, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)
      ! meth1 = meth + BIASING_BACKWARD
      ! meth2 = meth + BIASING_FORWARD
      ! CALL c_diff_fast (ulocal, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local) ! meth changed meth1 must be
      ! d2u_divgrad = 0.0_pr
      ! FORALL(i=1:nlocal) du(:,i,:) = du(:,i,:)
      ! CALL c_diff_fast(du, d2u_divgrad, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )! meth changed!

      DO ie=1, ne_local
        shift = (ie - 1)*nlocal
        ! DO idim = 1,dim
        !    Laplace_P(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace_P(shift+1:shift+Nwlt_lev(jlev,0)) + &
        !         d2u_divgrad((ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),idim)
        ! END DO
        DO idim=1,dim
           Laplace_P(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace_P(shift+1:shift+Nwlt_lev(jlev,0)) + Eu*d2u(ie,1:Nwlt_lev(jlev,0),idim)
        END DO
        !--Boundary points.
        DO face_type = 0, 3**dim - 1
           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
           IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
              CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
              IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                Laplace_P(shift+iloc(1:nloc))  = ulocal(shift+iloc(1:nloc)) ! each BC is Dirichlet
              END IF
           END IF
        END DO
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
        IF (par_rank.EQ.0) PRINT*,'f=DivDivOmega is calculated numerically... '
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

      INTEGER :: i, ii, ie, shift, idim, jdim
      REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
      ! REAL (pr), DIMENSION (nlocal,dim) :: du_meth1, du_meth2

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
            ! print*,'!!! delete Laplace_P_diag meth=',meth
      ! meth1 = meth + BIASING_BACKWARD
      ! meth2 = meth + BIASING_FORWARD
      Laplace_P_diag = 0.0_pr
      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO

      CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 01)

      ! CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth1, meth2, -01) ! neative ID means just using of second method

       DO ie=1, ne_local
         shift = (ie - 1)*nlocal
         DO idim=1,dim
            Laplace_P_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
                 Laplace_P_diag(shift+1:shift+Nwlt_lev(jlev,0)) + Eu*d2u(1:Nwlt_lev(jlev,0),idim)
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
      INTEGER :: i, j, l, ie, shift

      INTEGER :: face_type, nloc, idim, meth1, meth2
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc
      Laplace_T = 0.0_pr
      iloc = 0
      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO
      ! we can use meth1=meth and meth2 = meth. Try it!
      meth1 = meth + BIASING_BACKWARD ! it needs to avoid even-odd decopling
      meth2 = meth + BIASING_FORWARD

      CALL c_diff_fast (ulocal, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
      d2u_divgrad = 0.0_pr


      DO face_type = 0, 3**dim - 1
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                  print*,'delete it'
                  iloc=0
        CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
        IF(nloc > 0 ) THEN ! 2-D & 3-D cases
          DO idim=1,dim
            du(1,iloc(1:nloc),idim)= du(1,iloc(1:nloc),idim)*kappa_avg(iloc(1:nloc))
                  print*,'==== MAX(iloc(1:nloc))=', MAXVAL(iloc(1:nloc)), nloc, nlocal
          END DO
        END IF
      END DO
      ! FORALL(i=1:ne_local) du(i,:,:) = du(1,:,idim)*SPREAD(kappa_avg(1:nlocal),DIM=2, NCOPIES=dim)
      CALL c_diff_fast(du, d2u_divgrad, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )! meth changed!


      DO ie=1, ne_local
        shift = (ie - 1)*nlocal
        DO idim = 1,dim
           Laplace_T(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace_T(shift+1:shift+Nwlt_lev(jlev,0)) + &
                d2u_divgrad((ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),idim)
        END DO
        !--Boundary points.
        DO face_type = 0, 3**dim - 1
           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
           IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
              CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
              IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                Laplace_T(shift+iloc(1:nloc))  = ulocal(shift+iloc(1:nloc)) ! each BC is Dirichlet
              END IF
           END IF
        END DO
      END DO
      ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_T, 'Laplace_T',nlocal)
    END FUNCTION Laplace_T

    FUNCTION Laplace_T_rhs (Temp, Press, nlocal, meth) RESULT(rhs)

      IMPLICIT NONE
      INTEGER,                       INTENT (IN) :: nlocal, meth
      REAL (pr), DIMENSION (nlocal), INTENT (IN) :: Temp, Press
      REAL (pr), DIMENSION (nlocal)           :: rhs
      REAL (pr), DIMENSION (1,nlocal,dim)     :: du, d2u
      REAL (pr), DIMENSION (Nspec,nlocal,dim) :: dY,d2Y
      REAL (pr), DIMENSION (nlocal, Nspec)    :: rho_spc
      REAL (pr), DIMENSION (dim ,nlocal,dim)  :: d2u_divgrad, du_dummy
      REAL (pr), DIMENSION (nlocal)           :: rho_m
      INTEGER :: i, meth1, meth2

      INTEGER :: face_type, nloc, idim
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc


      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO
      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD
      rho_spc = Density(Press, Temp, nlocal, is_gas=.TRUE., is_liq=.TRUE.)
      rho_m   = SUM(rho_spc*YAll_prev,DIM=2)

      CALL c_diff_fast (YAll_prev, dY, d2Y, j_lev, nlocal, meth1, 10, Nspec, 1, Nspec)

      FORALL(i=1:nlocal) du(1,i,:) = SUM(dY(1:Nspec,i,1:dim)*SPREAD(cp_in(1:Nspec),DIM=2,NCOPIES=dim),DIM=1) &
            * rho_m(i)*Temp(i)*bD_avg(i)

      d2u_divgrad = 0.0_pr
      CALL c_diff_fast(du, d2u_divgrad, du_dummy, j_lev, nlocal, meth2, 10, dim, 1, dim )! meth changed!
      rhs(:) = - d2u_divgrad(1 ,:,1)
      DO idim = 2,dim
         rhs(:) = rhs(:) - d2u_divgrad(idim ,:,idim)
      END DO
                !DELETE!
                ! print*, 'delete rhs=0!'
                ! rhs = 0.0_pr
                ! rhs = + 0.001*Exp(-(L2_norm_1D(x,2)-0.1)**2/0.02**2)
                ! CALL PRINT_MINMAX_ARRAY_2D_ANY(x,'x in T_rhs laplace',dim)
                ! - Exp(-(r-obj_radius)**2/transition_thickness**2)
      !--Boundary points.
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              rhs(iloc(1:nloc))  = Temp(iloc(1:nloc)) ! each BC is Dirichlet
            END IF
         END IF
      END DO
      ! CALL PRINT_MINMAX_ARRAY_1D_ANY(rhs, 'rhs_T',nlocal)
    END FUNCTION Laplace_T_rhs


    FUNCTION Laplace_T_diag (jlev,  nlocal, ne_local, meth)
      USE precision
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_T_diag

      INTEGER :: i, ii, ie, shift, idim, jdim, meth1, meth2
      REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
      ! REAL (pr), DIMENSION (nlocal,dim) :: du_meth1, du_meth2

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc

      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD

      Laplace_T_diag = 0.0_pr
      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO
      ! order of points in the array: internal 1:jlev, then boundary points:
      CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -01) ! neative ID means just using of second method

       DO ie=1, ne_local
         shift = (ie - 1)*nlocal
         DO idim=1,dim
            Laplace_T_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
                 Laplace_T_diag(shift+1:shift+Nwlt_lev(jlev,0)) + d2u(1:Nwlt_lev(jlev,0),idim)*kappa_avg(1:Nwlt_lev(jlev,0))
         END DO
       !--Boundary points
         DO face_type = 0, 3**dim - 1
            face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
            IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
               CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
               IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                 ! print*,'nloc=',nloc, 'diag=1',shift+iloc(1:nloc),'<=',nlocal
                 Laplace_T_diag(shift+iloc(1:nloc)) = 1.0_pr
               END IF
            END IF
         END DO
       END DO
       ! CALL PRINT_MINMAX_ARRAY_1D_ANY(Laplace_T_diag, 'Laplace_T_diag',nlocal)
    END FUNCTION Laplace_T_diag


END MODULE equations_compressible_IC
