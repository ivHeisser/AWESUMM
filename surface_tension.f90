MODULE surface_tension
  USE precision
  USE sizes
  USE share_kry
  USE pde
  USE elliptic_mod
  USE variable_mapping
  USE multi_component_phase_vars
  USE multi_component_phase_utils
  USE multi_component_phase_thrm_func
  USE print_array
  USE vector_util_mod

  REAL (pr), ALLOCATABLE, DIMENSION (:)     :: Yliq
  REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: omega_g

CONTAINS
  !--*****************************************************************************
  ! calc_omega calculates surface tension force
  ! omega = sigma*(|grad Y|*I - grad Y*grad Y/|grad Y|)      (only if is_p = FALSE or nothing)
  ! To calculate perturbation of omega it needs to remember next fact:
  !               df(|x|)/dx = sgn(x)*df(x)/dx
  ! domega = sigma*(|grad dY|*I - 2*grad Y*grad dY/|grad Y| + grad Y*grad Y*|grad dY|/|grad Y|^2)      (only if is_p = TRUE)
  !--*****************************************************************************
    FUNCTION calc_omega(dY_prev, is_p, dY_p) RESULT(omega)
      USE multi_component_phase_inject
      IMPLICIT NONE
      REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN) :: dY_prev
      REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN), OPTIONAL :: dY_p
      LOGICAL,                                INTENT(IN), OPTIONAL :: is_p
      INTEGER                                              :: i,j
      REAL (pr)                                            :: MinA, MaxA, amplitude
      REAL (pr), DIMENSION (nwlt,dim,dim)                  :: omega, tmp_prev, tmp_p1, tmp_p2
      REAL (pr), DIMENSION (nwlt)                          :: NdYliq_prev, NdYliq_p, tmp, tmp_p
      REAL (pr), DIMENSION (nwlt,dim)                      :: dYliq_prev, dYliq_p, normal_prev, normal_p
      REAL (pr), DIMENSION (dim,dim)                       :: identity

      IF (Ngas + 1 .NE. Nspec) CALL error ('incorrect using of surface tension model')

      identity = 0.0_pr
      FORALL (i = 1:dim) identity(i,i) = 1.0_pr
      dYliq_prev(:,:) = - SUM(dY_prev(1:Nspecm,:,:), DIM=1)
      NdYliq_prev(:) = L2_norm_1D (dYliq_prev, 2)
      tmp = regularization(NdYliq_prev, 0)
      normal_prev = dYliq_prev/SPREAD(tmp, DIM=2, NCOPIES=dim)
      tmp_prev = Dyadic_product(normal_prev, normal_prev, nwlt, dim)
      amplitude = 1.0_pr
      IF (inject_source_term) amplitude = volume_fraction_amplitude(t)
      IF (NOTPRESENT(is_p)) THEN
          FORALL (i = 1:nwlt) omega(i,:,:) = amplitude*sigma(1,2)*NdYliq_prev(i)*(identity - tmp_prev(i,:,:))
      ELSE
        IF (.NOT. PRESENT(dY_p)) CALL error ("ERROR: incorrect calling of calc_omega")
        dYliq_p(:,:) = - SUM(dY_p(1:Nspecm,:,:), DIM=1)
        NdYliq_p(:) = SUM(dYliq_prev*dYliq_p, DIM=2)/tmp ! d(sqrt(sum a_i^2))=sum a_k*da_k/(sqrt(sum a_i^2))
        tmp_p = regularization(NdYliq_prev, 1)
        normal_p = dYliq_p/SPREAD(tmp, DIM=2, NCOPIES=dim) - dYliq_prev *SPREAD(tmp_p*NdYliq_p/tmp**2, DIM=2, NCOPIES=dim)
        tmp_p1 = Dyadic_product(normal_p, normal_prev, nwlt, dim)
        tmp_p2 = Dyadic_product(normal_prev, normal_p, nwlt, dim) ! Transpose tmp_p1
        FORALL (i = 1:nwlt) omega(i,:,:) = amplitude*sigma(1,2)*NdYliq_p(i)*(identity - tmp_prev(i,:,:)) - NdYliq_prev(i)*(tmp_p1(i,:,:) + tmp_p2(i,:,:))
        ! CALL PRINT_MINMAX_ARRAY(tmp,'regular.tmp')
        ! CALL PRINT_MINMAX_ARRAY(NdYliq_prev,'NdYliq_prev')
        ! CALL PRINT_MINMAX_ARRAY_2D_ANY(dY_p,'dY_p',dim)
        ! CALL PRINT_MINMAX_ARRAY_2D_ANY(dYliq_p,'dYliq_p',dim)
        ! CALL PRINT_MINMAX_ARRAY(NdYliq_p,'NdYliq_p')
        !
        ! CALL PRINT_MINMAX_ARRAY_2D_ANY(normal_prev,'normal_prev',dim)
        ! CALL PRINT_MINMAX_ARRAY_2D_ANY(normal_p,'normal_p',dim)
        ! CALL PRINT_MINMAX_ARRAY_1D_ANY(RESHAPE(omega,(/1/)),'omega_reshape',dim**2*nwlt)
      END IF

    END FUNCTION calc_omega

    ! ELEMENTAL FUNCTION fn (a, da, d2a, r, Nder) RESULT(res)
    !   IMPLICIT NONE
    !   INTEGER,   INTENT (IN)  :: Nder
    !   REAL (pr), INTENT (IN)  :: r, a, da, d2a
    !   REAL (pr)               :: res
    !   REAL (pr)               :: reg, dreg, d2reg
    !   reg = regularization(a, da, d2a, 0)
    !   IF (Nder .EQ. 0) THEN
    !     res = a/(reg*r)
    !   ELSEIF (Nder .EQ. 1) THEN
    !     dreg = regularization(a, da, d2a, 1)
    !     res  = da/(reg*r) - (a/(reg*r)**2)*(dreg*r +reg)
    !   ELSEIF (Nder .EQ. 2) THEN
    !     dreg  = regularization(a, da, d2a, 1)
    !     d2reg = regularization(a, da, d2a, 2)
    !     res   = d2a/(reg*r) - (da/(reg*r)**2)*(dreg*r +reg) &
    !             - (a/(reg*r)**2)*(d2reg*r + 2.0_pr*dreg) &
    !             + 2.0_pr*(a/(reg*r)**3)*(dreg*r +reg)**2
    !   END IF
    ! END FUNCTION fn

    FUNCTION regularization(a, Nder) RESULT(b)
      IMPLICIT NONE
      INTEGER,   INTENT (IN) :: Nder
      ! REAL (pr), INTENT (IN) :: a
      ! REAL (pr)              :: b, tmp, expt
      REAL (pr), INTENT (IN) :: a(nwlt)
      REAL (pr)              :: b(nwlt), tmp(nwlt), expt(nwlt)
      ! b = a + 1.0E-5_pr
      expt = EXP(-LS_beta*(delta*a)**2)
      tmp = SQRT(a**2 + (LS_alpha/delta)**2*expt)
      IF (Nder .EQ. 0) THEN
        b = tmp
      ELSEIF (Nder .EQ. 1) THEN
        b = (1.0_pr - LS_alpha**2 *LS_beta*expt )*a/tmp
      ! ELSEIF (Nder .EQ. 2) THEN
      !   b = ((da**2 +a*d2a)*(1.0_pr - LS_alpha**2 *LS_beta*expt) &
      !     + 2.0_pr*(a*da)**2*(LS_alpha*LS_beta*delta)**2*expt)/tmp &
      !     - 0.5_pr*a*da*(1.0_pr - LS_alpha**2 *LS_beta*expt)/tmp**3
      END IF
    END FUNCTION

    ! FUNCTION level_set_normal (A, is_D, gradA_opt) RESULT(normal)
    !   IMPLICIT NONE
    !   REAL (pr), DIMENSION (nwlt),     INTENT(IN) :: A
    !   LOGICAL,                         INTENT(IN), OPTIONAL :: is_D
    !   REAL (pr), DIMENSION (nwlt,dim), INTENT(IN), OPTIONAL :: gradA_opt
    !   REAL (pr), DIMENSION (nwlt,dim)         :: normal
    !   REAL (pr), DIMENSION (1,nwlt,dim)       :: gradA, d2u
    !   INTEGER, PARAMETER                      :: meth=1
    !   IF (NOTPRESENT(is_D)) THEN
    !     CALL c_diff_fast(A, gradA, d2u, j_lev, nwlt, meth, 10, 1, 1, 1)
    !   ELSE
    !     gradA(1,:,:) = gradA_opt
    !   END IF
    !   normal = gradA(1,:,:)/SPREAD(regularization(L2_norm_1D(gradA(1,:,:),2)), DIM=2, NCOPIES=dim)
    ! END FUNCTION
    !
    ! FUNCTION level_set_curvature (normal) RESULT(curvature)
    !   USE wlt_trns_mod
    !   IMPLICIT NONE
    !   REAL (pr), DIMENSION (nwlt,dim), INTENT(IN) :: normal
    !   REAL (pr), DIMENSION (nwlt)                 :: curvature
    !   REAL (pr), DIMENSION (dim,nwlt,dim)         :: du, d2u
    !   INTEGER, PARAMETER                          :: meth=1
    !   INTEGER                                     :: i
    !   CALL c_diff_fast(normal, du, d2u, j_lev, nwlt, meth, 10, dim, 1, dim)
    !   curvature = 0.0_pr
    !   DO i=1,dim
    !     curvature = curvature - du (i,:,i)
    !   END DO
    ! END FUNCTION
  !--*****************************************************************************
  ! calc_sigma calculates surface tension tensor
  !
  !--*****************************************************************************
    ! FUNCTION calc_sigma(Temp_prev, u_prev, is_p, Temp_p, u_p) RESULT(surf_tens)
    !   IMPLICIT NONE
    !   REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: Temp_prev
    !   REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_prev
    !   REAL (pr), DIMENSION (nwlt),    INTENT(IN), OPTIONAL :: Temp_p
    !   REAL (pr), DIMENSION (nwlt,ne), INTENT(IN), OPTIONAL :: u_p
    !   LOGICAL,                        INTENT(IN), OPTIONAL :: is_p
    !   REAL (pr), DIMENSION (nwlt)              :: surf_tens
    !
    !   IF (NOTPRESENT(is_p)) THEN
    !     surf_tens = sigma(1,2)
    !   ELSE
    !     surf_tens = 0.0_pr
    !   END IF
    ! END FUNCTION calc_sigma

    SUBROUTINE  surface_tension_pre_process
      USE field
      IMPLICIT NONE
      CALL reallocate_matrix(omega_g,nwlt,dim,dim)
    END SUBROUTINE surface_tension_pre_process


END MODULE surface_tension
