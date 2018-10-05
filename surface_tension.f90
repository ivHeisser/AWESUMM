MODULE surface_tension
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

  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: dYliq
  INTEGER,   ALLOCATABLE, DIMENSION (:)   :: indi, indj
  INTEGER :: dim_tmp
  PROCEDURE (fi_fun), POINTER :: fun_fi
  PUBLIC :: &
    initial_condition_surface_tension, &
    calc_omega, &
    regularization, &
    level_set_normal, &
    level_set_curvature, &
    calc_sigma

    ABSTRACT INTERFACE
      SUBROUTINE fi_fun(fi, nlocal, Nspec)
        USE precision
        USE wlt_vars
        IMPLICIT NONE
        INTEGER,                             INTENT(IN)  :: nlocal, Nspec
        REAL (pr), DIMENSION (nlocal,Nspec), INTENT(OUT) :: fi
        REAL (pr), DIMENSION (nlocal,dim)                :: x_phy
      END SUBROUTINE
    END INTERFACE
CONTAINS
    SUBROUTINE initial_condition_surface_tension(ulocal, fi, nlocal, ne_local, t_local, scl, scl_fltwt, iter, fun_fi_loc)
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: nlocal, ne_local
      INTEGER  , INTENT (INOUT) :: iter
      REAL (pr), INTENT (IN) :: t_local
      REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal,Nspec),   INTENT (INOUT) :: fi
      REAL (pr), DIMENSION (nlocal,ne_local) :: f
      REAL (pr), INTENT (IN)   :: scl(1:n_var), scl_fltwt
      REAL (pr), DIMENSION (ne_local) :: scl_u
      REAL (pr), DIMENSION (dim*(dim+1)/2,nlocal,dim) :: du, d2u
      REAL (pr), DIMENSION (Nspecm,nlocal,dim) :: dY, d2Y
      REAL (pr), DIMENSION (dim**2*(dim+1)/2 ,nlocal,dim) :: d2u_divgrad, d3u_dummy ! passed when only calculating 1st derivative.
      ! REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) ::
      REAL (pr), DIMENSION (nwlt,dim,dim)             :: omega
      REAL (pr), DIMENSION (nwlt,dim*(dim+1)/2)         :: tmp_omega
      INTEGER, PARAMETER ::  meth=1
      INTEGER :: i, j, l, meth1, meth2
      INTEGER, DIMENSION(ne_local) :: clip

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nwlt) :: iloc

      PROCEDURE (fi_fun), POINTER :: fun_fi_loc
      fun_fi => fun_fi_loc
      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD

      dim_tmp = dim*(dim + 1)/2      ! indexs of omega array, where d2Omega_ij/dx_i dx_j
      CALL reallocate_scalar_integer (indi, dim_tmp)
      CALL reallocate_scalar_integer (indj, dim_tmp)
      IF (dim == 2) THEN
        indi = (/1, 2, 6/)
        indj = (/1, 2, 2/)
      ELSEIF (dim == 3) THEN
        indi = (/1, 2, 3, 10, 11, 18/)
        indj = (/1, 2, 3,  2,  3,  3/)
      ELSE
        CALL error('dim error (dim>). Surface tension')
      END IF

      clip  = 0.0_pr  !REAL(1-MIN(1,BCtype),pr) !BCtype !no clipping for Dirichlet BC
      scl_u = 1.0_pr
      f     = 0.0_pr

      YAll_prev(:,:) = fi(:,:) ! initial guess of mass fraction

      CALL c_diff_fast (YAll_prev(:,1:Nspecm), dY, d2Y, j_lev, nlocal, meth1, 10, Nspecm, 1, Nspecm)
      omega = calc_omega (dY, ulocal, meth)
      l = 0
      DO i=1,dim
        DO j=1,dim
          IF (j>=i) THEN
            l = l + 1
            tmp_omega (:,l) = omega(:,i,j) ! putting vars in next order: O_xx, O_xy, O_xz, O_yy, O_yz, O_zz
          END IF
        END DO
      END DO
      CALL c_diff_fast (tmp_omega, du, d2u, j_lev, nlocal, meth1, 10, dim_tmp, 1, dim_tmp)
      d2u_divgrad = 0.0_pr
      CALL c_diff_fast (du, d2u_divgrad, d3u_dummy, j_lev, nlocal, meth2, 10, dim_tmp*dim, 1, dim_tmp*dim)

      !---------- internal forcing -------------------
      DO i=1,dim_tmp
        f(:, n_prs) = d2u_divgrad(indi(i),:,indj(i))
      END DO


      !--Boundary points
      i_p_face(0) = 1
      DO i=1,dim
         i_p_face(i) = i_p_face(i-1)*3
      END DO
      DO face_type = 0, 3**dim - 1
         face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
         IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases
              f(iloc(1:nloc), n_prs) = ulocal(:,n_prs) ! each BC is Dirichlet
            END IF
         END IF
      END DO

      CALL Linsolve (ulocal(:,1:ne_local), f(:,1:ne_local) , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag, SCL=scl_u) !
    END SUBROUTINE

    FUNCTION Laplace (jlev, ulocal, nlocal, ne_local, meth)

      IMPLICIT NONE
      INTEGER,                                INTENT (IN)    :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace
      REAL (pr), DIMENSION (dim*(dim+1)/2,nlocal,dim) :: du, d2u
      REAL (pr), DIMENSION (nlocal,Nspec)      :: Ypr
      REAL (pr), DIMENSION (Nspecm,nlocal,dim) :: dY, d2Y
      REAL (pr), DIMENSION (dim**2*(dim+1)/2 ,nlocal,dim) :: d2u_divgrad, d3u_dummy ! passed when only calculating 1st derivative.
      ! REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) ::
      REAL (pr), DIMENSION (nlocal,dim,dim)             :: omega
      REAL (pr), DIMENSION (nlocal,dim*(dim+1)/2)       :: tmp_omega
      REAL (pr), DIMENSION (nlocal,Nspec)               :: fi_loc, rho_loc


      INTEGER :: i, j, l, meth1, meth2, ie, shift, denshift, tempshift, prsshift
      INTEGER :: clip

      INTEGER :: face_type, nloc, idim
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nlocal) :: iloc

      denshift  = (n_den  - 1)*nlocal
      tempshift = (n_temp - 1)*nlocal
      prsshift  = (n_prs  - 1)*nlocal
      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD
      Laplace = 0.0_pr

      CALL fun_fi(fi_loc, nlocal, Nspec)
      rho_loc(:,:)   = Density(ulocal(prsshift+1:prsshift+nlocal), ulocal(tempshift+1:tempshift+nlocal), nlocal, is_gas=.TRUE., is_liq=.TRUE.)

      ulocal(denshift+1:denshift+nlocal) = SUM(rho_loc(:,:)*fi_loc(:,:),DIM=2)
      Ypr(:,:) = rho_loc(:,:)*fi_loc(:,:)/SPREAD(ulocal(denshift+1:denshift+nlocal) , DIM=2, NCOPIES=Nspec)



      CALL c_diff_fast (Ypr(:,1:Nspecm), dY, d2Y, jlev, nlocal, meth1, 10, Nspecm, 1, Nspecm)
      omega = calc_omega (dY, ulocal, meth)

      l = 0
      DO i=1,dim
        DO j=1,dim
          IF (j>=i) THEN
            l = l + 1
            tmp_omega (:,l) = omega(:,i,j) ! putting vars in next order: O_xx, O_xy, O_xz, O_yy, O_yz, O_zz
          END IF
        END DO
      END DO
      CALL c_diff_fast (tmp_omega, du, d2u, j_lev, nlocal, meth1, 10, dim_tmp, 1, dim_tmp)
      d2u_divgrad = 0.0_pr
      CALL c_diff_fast (du, d2u_divgrad, d3u_dummy, j_lev, nlocal, meth2, 10, dim_tmp*dim, 1, dim_tmp*dim)

      !---------- internal forcing -------------------
      shift = (n_prs-1)*nlocal
      DO i=1,dim_tmp
        Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u_divgrad(indi(i),Nwlt_lev(jlev,0),indj(i))
      END DO
      !
      !
      !

      DO ie = 1, dim**2
        !--Boundary points
        i_p_face(0) = 1
        DO i=1,dim
           i_p_face(i) = i_p_face(i-1)*3
        END DO
        DO face_type = 0, 3**dim - 1
           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
           IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
              CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
              IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                Laplace(shift+1:shift+Nwlt_lev(jlev,0))  = ulocal(prsshift+1:prsshift+Nwlt_lev(jlev,0)) ! each BC is Dirichlet
              END IF
           END IF
        END DO
      END DO

    END FUNCTION Laplace

    FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
      USE precision
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

      INTEGER :: i, ii, ie, shift, meth1, meth2, idim, jdim
      REAL (pr), DIMENSION (nlocal,dim) :: du_meth1, d2u, du_meth2, du_comp, d2u_comp
      REAL (pr), DIMENSION (nlocal,dim) :: norm

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nwlt) :: iloc

      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD

      Laplace_diag = 0.0_pr

      CALL c_diff_diag ( du_meth2, d2u, jlev, nlocal, meth2, meth1, 10)
      CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth1, meth2, -11)


       ! shift=(ie-1)*nlocal
       ! IF(divgrad) THEN  !-------------- div(grad) option
       !
       ! ELSE
       !    !ERROR while entering the subroutine'
       !    CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth, meth, 11)
       ! END IF

       Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),1)
       DO i=2,dim
          Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
               Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) + d2u(1:Nwlt_lev(jlev,0),i)
       END DO


       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       CALL c_diff_diag ( du_comp, d2u_comp, jlev, nlocal, meth, meth, 11, FORCE_RECTILINEAR=.TRUE.)

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
               Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
             END IF
          END IF
       END DO



    !!$    PRINT *, 'Laplace_diag internal:', MINVAL(ABS(Laplace_diag(1:Nwlt_lev(jlev,0)))), MAXVAL(ABS(Laplace_diag(1:Nwlt_lev(jlev,0))))
    !!$    PRINT *, 'Laplace_diag all:     ', MINVAL(ABS(Laplace_diag)), MAXVAL(ABS(Laplace_diag))

    END FUNCTION Laplace_diag
  !--*****************************************************************************
  ! calc_omega calculates surface tension force
  ! omega = sigma*(|grad Y|*I - grad Y*grad Y/|grad Y|)      (only if is_p = FALSE or nothing)
  ! To calculate perturbation of omega it needs to remember next fact:
  !               df(|x|)/dx = sgn(x)*df(x)/dx
  ! domega = sigma*(|grad dY|*I - 2*grad Y*grad dY/|grad Y| + grad Y*grad Y*|grad dY|/|grad Y|^2)      (only if is_p = TRUE)
  !--*****************************************************************************
    FUNCTION calc_omega(dY_prev, u_prev, meth, is_p, dY_p, u_p) RESULT(omega)
      IMPLICIT NONE
      INTEGER,                                INTENT(IN) :: meth
      REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN) :: dY_prev
      REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN) :: u_prev
      REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN), OPTIONAL :: dY_p
      REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN), OPTIONAL :: u_p
      LOGICAL,                                INTENT(IN), OPTIONAL :: is_p
      INTEGER                                              :: i
      REAL (pr)                                            :: MinA, MaxA
      REAL (pr), DIMENSION (nwlt,dim,dim)                  :: omega, tmp_prev, tmp_p1, tmp_p2
      REAL (pr), DIMENSION (nwlt)                          :: NdYliq_prev, NdYliq_p, tmp
      REAL (pr), DIMENSION (nwlt,dim)                      :: dYliq_prev, dYliq_p
      REAL (pr), DIMENSION (dim,dim)                       :: identity

      IF (Ngas + 1 .NE. Nspec) CALL error ('incorrect using of surface tension model')
      identity = 0.0_pr
      FORALL (i = 1:dim) identity(i,i) = 1.0_pr
      dYliq_prev(:,:) = - SUM(dY_prev(1:Nspecm,:,:), DIM=1)
      NdYliq_prev(:) = L2_norm (dYliq_prev, 2)
      tmp_prev = Dyadic_product(dYliq_prev, dYliq_prev, nwlt, dim)
      tmp = regularization(NdYliq_prev(:))
      IF (NOTPRESENT(is_p)) THEN
          FORALL (i = 1:nwlt) omega(i,:,:) = sigma(1,2)*(NdYliq_prev(i)*identity - tmp_prev(i,:,:)/tmp(i))
      ELSE
        IF (.NOT. PRESENT(dY_p) .OR. .NOT. PRESENT(u_p)) CALL error ("ERROR: incorrect calling of calc_omega")
        dYliq_p(:,:) = - SUM(dY_p(1:Nspecm,:,:), DIM=1)
        NdYliq_p(:) = SUM(dYliq_prev*dYliq_p, DIM=2)/NdYliq_prev ! d(sqrt(sum a_i^2))=sum a_k*da_k/(sqrt(sum a_i^2))
        tmp_p1 = Dyadic_product(dYliq_p, dYliq_prev, nwlt, dim)
        tmp_p2 = Dyadic_product(dYliq_prev, dYliq_p, nwlt, dim) ! Transpose tmp_p1
        FORALL (i = 1:nwlt) omega(i,:,:) = sigma(1,2)*(NdYliq_p(i)*identity - tmp_p1(i,:,:)/tmp(i) - tmp_p2(i,:,:)/tmp(i) + tmp_prev(i,:,:)*NdYliq_p(i)/tmp(i)**2)
      END IF

      ! print*, '§ MIN MAX val=',minval(omega), maxval(omega), 'NOTPRESENT(is_p)=', NOTPRESENT(is_p)
    END FUNCTION calc_omega

    ELEMENTAL FUNCTION regularization(a) RESULT(b)
      IMPLICIT NONE
      REAL (pr), INTENT(IN) :: a
      REAL (pr)             :: b
      b = SQRT(a**2 + (level_set_alpha/level_set_delta)**2* EXP(-level_set_beta*(level_set_delta*a)**2))
    END FUNCTION

    FUNCTION level_set_normal (A, is_D, gradA_opt) RESULT(normal)
      IMPLICIT NONE
      REAL (pr), DIMENSION (nwlt),     INTENT(IN) :: A
      LOGICAL,                         INTENT(IN), OPTIONAL :: is_D
      REAL (pr), DIMENSION (nwlt,dim), INTENT(IN), OPTIONAL :: gradA_opt
      REAL (pr), DIMENSION (nwlt,dim)         :: normal
      REAL (pr), DIMENSION (1,nwlt,dim)       :: gradA, d2u
      INTEGER, PARAMETER                      :: meth=1
      IF (NOTPRESENT(is_D)) THEN
        CALL c_diff_fast(A, gradA, d2u, j_lev, nwlt, meth, 10, 1, 1, 1)
      ELSE
        gradA(1,:,:) = gradA_opt
      END IF
      normal = gradA(1,:,:)/SPREAD(regularization(L2_norm(gradA(1,:,:),2)), DIM=2, NCOPIES=dim)
    END FUNCTION

    FUNCTION level_set_curvature (normal) RESULT(curvature)
      USE wlt_trns_mod
      IMPLICIT NONE
      REAL (pr), DIMENSION (nwlt,dim), INTENT(IN) :: normal
      REAL (pr), DIMENSION (nwlt)                 :: curvature
      REAL (pr), DIMENSION (dim,nwlt,dim)         :: du, d2u
      INTEGER, PARAMETER                          :: meth=1
      INTEGER                                     :: i
      CALL c_diff_fast(normal, du, d2u, j_lev, nwlt, meth, 10, dim, 1, dim)
      curvature = 0.0_pr
      DO i=1,dim
        curvature = curvature - du (i,:,i)
      END DO
    END FUNCTION
  !--*****************************************************************************
  ! calc_sigma calculates surface tension tensor
  !
  !--*****************************************************************************
    FUNCTION calc_sigma(Temp_prev, u_prev, is_p, Temp_p, u_p) RESULT(surf_tens)
      IMPLICIT NONE
      REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: Temp_prev
      REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_prev
      REAL (pr), DIMENSION (nwlt),    INTENT(IN), OPTIONAL :: Temp_p
      REAL (pr), DIMENSION (nwlt,ne), INTENT(IN), OPTIONAL :: u_p
      LOGICAL,                        INTENT(IN), OPTIONAL :: is_p
      REAL (pr), DIMENSION (nwlt)              :: surf_tens

      IF (NOTPRESENT(is_p)) THEN
        surf_tens = sigma(1,2)
      ELSE
        surf_tens = 0.0_pr
      END IF
    END FUNCTION calc_sigma

END MODULE surface_tension
