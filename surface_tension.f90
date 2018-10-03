MODULE surface_tension
  USE precision
  USE sizes
  USE share_kry
  USE pde
  USE variable_mapping
  USE equations_compressible_vars
  USE equations_compressible_utils
  USE print_array
  PUBLIC :: &
    initial_condition_surface_tension, &
    calc_omega, &
    regularization, &
    level_set_normal, &
    level_set_curvature, &
    calc_sigma


CONTAINS
    SUBROUTINE initial_condition_surface_tension(ulocal, fi, ne_local, nlocal)
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: nlocal, ne_local
      REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal,Nspecm),   INTENT (INOUT) :: fi
      REAL (pr), DIMENSION (nlocal,1) :: f
      REAL (pr), DIMENSION (ne_local) :: scl_u

      INTEGER :: i, nb, idim !TEST
      INTEGER :: clip

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nwlt) :: iloc


      clip = 0.0_pr  !REAL(1-MIN(1,BCtype),pr) !BCtype !no clipping for Dirichlet BC
      scl_u = 1.0_pr
      f = 0
      !
      !
      ! x_loc = user_mapping(x, nlocal, t_local)
      CALL calc_YAll (ulocal, YAll_prev)
      CALL c_diff_fast (YAll_prev(:,1:Nspecm), dY, d2Y, jlev, nlocal, meth1, 10, Nspecm, 1, Nspecm)
      omega = calc_omega (dY, ulocal, meth)



      !---------- internal forcing -------------------
      IF( dim == 1 ) THEN

         f(:,n_var_scalar) =
      ELSE IF (dim == 2 ) THEN
         f(:,n_var_scalar) =0.0_pr * ((x_loc(:,1)-x0_loc(1))**2/nu_loc(0)**2+(x_loc(:,2)-x0_loc(2))**2/nu_loc(0)**2-2.0_pr/nu_loc(0) ) &
              * exp(-0.5_pr*((x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2)/nu_loc(0) )&
              + (xp(:,1)**2/nu_loc(1)**2+xp(:,2)**2/nu_loc(2)**2-1.0_pr/nu_loc(1)-1.0_pr/nu_loc(2)) &
              * exp(-0.5_pr*( xp(:,1)**2/nu_loc(1) + xp(:,2)**2/nu_loc(2) ) )
      ELSE IF (dim == 3 ) THEN
         f(:,n_var_scalar) = ((x_loc(:,1)-x0_loc(1))**2/nu_loc(0)**2+(x_loc(:,2)-x0_loc(2))**2/nu_loc(0)**2+(x_loc(:,3)-x0_loc(3))**2/nu_loc(0)**2-3.0_pr/nu_loc(0) ) &
              * exp(-0.5_pr*((x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2+  (x_loc(:,3)-x0_loc(3))**2)/nu_loc(0)) &
              + (xp(:,1)**2/nu_loc(1)**2+xp(:,2)**2/nu_loc(2)**2+xp(:,3)**2/nu_loc(3)**2-1.0_pr/nu_loc(1)-1.0_pr/nu_loc(2)-1.0_pr/nu_loc(3) ) &
              * exp(-0.5_pr*( xp(:,1)**2/nu_loc(1) + xp(:,2)**2/nu_loc(2)  + xp(:,3)**2/nu_loc(3)) )
      END IF
      !--------- exact --------------------
      IF( dim == 1 ) THEN
         f_ex(:,n_var_scalar) =  REAL(1-MIN(1,BCtype),pr)*( 1.0_pr + exp(-0.5_pr* (x_loc(:,1)-x0_loc(1))**2/nu_loc(0) ) &
                 + exp(-0.5_pr*xp(:,1)**2/nu_loc(1) ) )
      ELSE IF( dim == 2 ) THEN
         f_ex(:,n_var_scalar) =  REAL(1-MIN(1,BCtype),pr)*( 1.0_pr + exp(-0.5_pr*( (x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2 )/nu_loc(0) ) &
                 + exp(-0.5_pr*( xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2) ) ) )
      ELSE IF( dim == 3 ) THEN
         f_ex(:,n_var_scalar) =  REAL(1-MIN(1,BCtype),pr)*( 1.0_pr + exp(-0.5_pr*( (x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2+ (x_loc(:,3)-x0_loc(3))**2 )/nu_loc(0) ) &
              + exp(-0.5_pr*( xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2)+xp(:,3)**2/nu_loc(3) ) ) )
      END IF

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
               !BCtype = 0 - Dirichlet BC, BCtype = 1 - Neuman BC
               IF( face(1) == 1 .OR. ABS(face(2)) == 1 ) THEN
                  f(iloc(1:nloc),n_var_scalar) = f_ex(iloc(1:nloc),n_var_scalar)
               ELSE IF( face(1) == -1 ) THEN
                  IF(BCtype == 0) THEN
                     f(iloc(1:nloc),n_var_scalar) = f_ex(iloc(1:nloc),n_var_scalar)
                  ELSE IF(BCtype ==1) THEN
                     f(iloc(1:nloc),n_var_scalar) = 0.0_pr
                  ELSE IF(BCtype ==2) THEN
                     f(iloc(1:nloc),n_var_scalar) = 0.0_pr
                  END IF
               ELSE IF( ABS(face(3)) == 1) THEN
                     f(iloc(1:nloc),n_var_scalar) = f_ex(iloc(1:nloc),n_var_scalar)
               END IF
            END IF
         END IF
      END DO

      CALL Linsolve (ulocal(:,1:ne_local), f(:,1:ne_local) , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag, SCL=scl_u)
    END SUBROUTINE

    FUNCTION Laplace (jlev, ulocal, nlocal, ne_local, meth)
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
      REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

      INTEGER :: i, ii, ie, shift, meth1, meth2, idim, jdim
      REAL (pr), DIMENSION (dim*dim,nlocal,dim) :: du, d2u
      REAL (pr), DIMENSION (Nspecm,nlocal,dim) :: dY, d2Y
      REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
      REAL (pr), DIMENSION (nwlt,dim,dim)             :: omega

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nwlt) :: iloc

      divgrad = .TRUE.
      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD




      CALL calc_YAll (ulocal, YAll_prev)
      CALL c_diff_fast (YAll_prev(:,1:Nspecm), dY, d2Y, jlev, nlocal, meth1, 10, Nspecm, 1, Nspecm)
      omega = calc_omega (dY, ulocal, meth)

      CALL c_diff_fast (omega, du, d2u, jlev, nlocal, meth, 01, dim*dim, 1, dim*dim)

      DO ie = 1, dim**2
        shift=(ie-1)*nlocal
        idim = 1
        Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u( ie ,1:Nwlt_lev(jlev,0),idim)
        DO idim = 2,dim
           Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace(shift+1:shift+Nwlt_lev(jlev,0)) + & !on internal point and below
                d2u(ie ,1:Nwlt_lev(jlev,0),idim)
        END DO

        !--Boundary points
        i_p_face(0) = 1
        DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
        END DO
        DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
            CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
            IF(nloc > 0 ) THEN ! 2-D & 3-D cases              !BCtype = 0 - Dirichlet BC, BCtype = 1 - Neuman BC
              IF( face(1) == 1 .OR. ABS(face(2)) == 1 ) THEN
                 Laplace(shift+iloc(1:nloc)) = ulocal(shift+iloc(1:nloc))
              ELSE IF( face(1) == -1 .OR. ABS(face(2)) == 1) THEN
                IF(BCtype == 0) THEN
                  Laplace(shift+iloc(1:nloc)) = ulocal(shift+iloc(1:nloc))
                ELSE IF(BCtype ==1) THEN
                        Laplace(shift+iloc(1:nloc)) = face(1)*du_comp(ie,iloc(1:nloc),1)
                ELSE IF(BCtype ==2) THEN
                        Laplace(shift+iloc(1:nloc)) = SUM(d2u_comp(ie,iloc(1:nloc),2:dim),DIM=2)
                END IF
              ELSE IF( ABS(face(3)) == 1) THEN
                   Laplace(shift+iloc(1:nloc)) = ulocal(shift+iloc(1:nloc))
              END IF
            END IF
          END IF
        END DO
      END DO
    !!$    PRINT *,'Laplace_BC: ', MINVAL(ABS(Laplace)), MAXVAL(ABS(Laplace))

    !!$    Laplace = 0.0_pr

    END FUNCTION Laplace

    FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
      USE precision
      IMPLICIT NONE
      INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
      REAL (pr), DIMENSION (1:nlocal*ne_local) :: Laplace_diag

      INTEGER :: i, ii, ie, shift, meth1, meth2, idim, jdim
      REAL (pr), DIMENSION (nlocal,dim) :: du_meth1, d2u, du_meth2, du_comp, d2u_comp
      REAL (pr), DIMENSION (nlocal,dim) :: norm

      INTEGER :: face_type, nloc
      INTEGER, DIMENSION(0:dim) :: i_p_face
      INTEGER, DIMENSION(dim) :: face
      INTEGER, DIMENSION(nwlt) :: iloc

      meth1 = meth + BIASING_BACKWARD
      meth2 = meth + BIASING_FORWARD

      norm = 0.0_pr
      norm(:,1) = COS(PI*x(1:nlocal,2))
      norm(:,2) = SIN(PI*x(1:nlocal,2))

      DO ie = 1, ne_local
         shift=(ie-1)*nlocal
         IF(divgrad) THEN  !-------------- div(grad) option
            CALL c_diff_diag ( du_meth2, d2u, jlev, nlocal, meth2, meth1, 10)
            CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth1, meth2, -11)
         ELSE
            !ERROR while entering the subroutine'
            CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth, meth, 11)
         END IF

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

         IF(BCtype > 0) CALL c_diff_diag ( du_comp, d2u_comp, jlev, nlocal, meth, meth, 11, FORCE_RECTILINEAR=.TRUE.)

         DO face_type = 0, 3**dim - 1
            face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
            IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

               CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)

               IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                  IF( face(1) == 1 .OR. ABS(face(2)) == 1 ) THEN                                    ! Xmin face, entire face
                     Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
                  ELSE IF( face(1) == -1 ) THEN                                 ! Xmax face, entire face
                     IF(BCtype == 0) THEN
                        Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
                     ELSE IF(BCtype ==1) THEN
    !!$                      Laplace_diag(shift+iloc(1:nloc)) = face(1)*(COS(PI*x(iloc(1:nloc),2))*du_meth1(iloc(1:nloc),1)+SIN(PI*x(iloc(1:nloc),2))*du_meth1(iloc(1:nloc),2))
                        Laplace_diag(shift+iloc(1:nloc)) = face(1)*du_comp(iloc(1:nloc),1)
                     ELSE IF(BCtype ==2) THEN
                        Laplace_diag(shift+iloc(1:nloc)) = SUM(d2u_comp(iloc(1:nloc),2:dim),DIM=2)
                     END IF
                  ELSE IF( ABS(face(3)) == 1) THEN
                     Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
                  END IF
               END IF
            END IF
         END DO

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
    FUNCTION calc_omega(gradY_prev, u_prev, meth, is_p, gradY_p, u_p) RESULT(omega)
      IMPLICIT NONE
      INTEGER,                                INTENT(IN) :: meth
      REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN) :: gradY_prev
      REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN) :: u_prev
      REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN), OPTIONAL :: gradY_p
      REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN), OPTIONAL :: u_p
      LOGICAL,                                INTENT(IN), OPTIONAL :: is_p
      INTEGER                                              :: i
      REAL (pr)                                            :: MinA, MaxA
      REAL (pr), DIMENSION (nwlt,dim,dim)                  :: omega, tmp_prev, tmp_p1, tmp_p2
      REAL (pr), DIMENSION (nwlt,Nspecm)                   :: NgradY_prev, NgradY_p
      REAL (pr), DIMENSION (dim,dim)                       :: identity

      identity = 0.0_pr
      FORALL (i = 1:dim) identity(i,i) = 1.0_pr
      DO i=1,Nspecm
        NgradY_prev(:,i) = L2_norm (gradY_prev(i,:,:),2)
      END DO
      tmp_prev = Dyadic_product(gradY_prev(1,:,:), gradY_prev(1,:,:), nwlt, dim)

      IF (NOTPRESENT(is_p)) THEN
        IF (Nspecm==1) THEN
          FORALL (i = 1:nwlt) omega(i,:,:) = sigma(1,2)*(NgradY_prev(i,1)*identity - tmp_prev(i,:,:)/regularization(NgradY_prev(i,1)))
        END IF
      ELSE
        IF (.NOT. PRESENT(gradY_p) .OR. .NOT. PRESENT(u_p)) CALL error ("ERROR: incorrect calling of calc_omega")
        DO i=1,Nspecm
          NgradY_p(:,i) = L2_norm (gradY_p(i,:,:),2)
        END DO

        IF (Nspecm==1) THEN
          tmp_p1 = Dyadic_product(gradY_p(1,:,:), gradY_prev(1,:,:), nwlt, dim)
          tmp_p2 = Dyadic_product(gradY_prev(1,:,:), gradY_p(1,:,:), nwlt, dim)
          FORALL (i = 1:nwlt) omega(i,:,:) = sigma(1,2)*(NgradY_p(i,1)*identity - tmp_p1(i,:,:)/regularization(NgradY_prev(i,1)) - tmp_p2(i,:,:)/regularization(NgradY_prev(i,1)) + tmp_prev(i,:,:)*NgradY_p(i,1)/regularization(NgradY_prev(i,1))**2)
        END IF
      END IF

      ! print*, 'calc_omega: gradY_prev', minval(gradY_prev), maxval(gradY_prev), minval(ABS(gradY_prev)), maxval(ABS(gradY_prev))
      ! print*, 'calc_omega: tmp_prev', minval(tmp_prev), maxval(tmp_prev), minval(ABS(tmp_prev)), maxval(ABS(tmp_prev))
      ! print*, 'calc_omega: NgradY_prev', minval(NgradY_prev(:,1)), maxval(NgradY_prev(:,1)), minval(ABS(NgradY_prev(:,1))), maxval(ABS(NgradY_prev(:,1)))
      ! print*, 'calc_omega: NgradY_prev', minval(regularization(NgradY_prev(:,1))), maxval(regularization(NgradY_prev(:,1))), minval(ABS(regularization(NgradY_prev(:,1)))), maxval(ABS(regularization(NgradY_prev(:,1))))
      !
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
      normal = gradA(1,:,:)/SPREAD(regularization(L2_norm(gradA(1,:,:),2)),DIM=2,NCOPIES=dim)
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
