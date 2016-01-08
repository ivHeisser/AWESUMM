! This module provides Stabilized Conservative Level Set (SCLS) methodology.
!-- By Navid 1.7.2016.
MODULE Level_Set
  !-- correct these stuff
  USE precision
  USE parallel
  USE wlt_vars
  USE sizes
  USE wlt_trns_util_mod
  USE vector_util_mod
  USE variable_mapping

  PRIVATE

  PUBLIC :: level_set_correction
  REAL (pr) :: delta, AA, BB, CC  ! Used in the additional variable
  REAL (pr) ::  eps1   !Geometry information
  INTEGER :: N_corr_steps  !Number of correction steps
  REAL (pr) :: CFL_corr    !CFL in level set correction
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: normal_vec

CONTAINS

  SUBROUTINE level_set_correction(u,IC_LS_Check)
    !-- LS time integration and parameters setting
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_var),INTENT(inout) :: u
    LOGICAL, INTENT(in), OPTIONAL :: IC_LS_Check
    REAL (pr), DIMENSION (nwlt,n_var) :: u_tar
    REAL (pr), DIMENSION (n_var,nwlt,dim) :: du, d2u
    REAL (pr), DIMENSION (nwlt,dim) :: dua
    REAL (pr), DIMENSION (dim,nwlt,dim) :: dv
    REAL (pr), DIMENSION (dim,nwlt) :: h_arr
    REAL (pr), DIMENSION (nwlt) :: scl_fact
    REAL (pr) :: dtau, hmin, AA1, BB1, CC1, eta_frac
    INTEGER :: i, ie, meth_central, j, NN1

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE

    IF (PRESENT(IC_LS_Check)) THEN
       !--IC_LS_Check: T:LS on IC for smoothing, F:LS not on IC
       IF (IC_LS_Check==.TRUE.) THEN
          !--Save current values
          AA1=AA
          BB1=BB
          CC1=CC
          NN1=N_corr_steps
          !--Alternative config for IC smoothing
          AA=0.0_pr
          BB=0.0_pr
          CC=1.0_pr
          N_corr_steps=150
       END IF
    END IF

    !--interface zone width
    CALL get_all_local_h (h_arr)
    eps1 = delta*MINVAL(h_arr(1:dim,:))
    CALL parallel_global_sum( REALMINVAL=eps1 )

    IF(ALLOCATED(normal_vec)) DEALLOCATE(normal_vec)
    ALLOCATE(normal_vec(nwlt,1:dim))

    CALL c_diff_fast(u(1:nwlt,1), dua, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)
    !--renormalized vector
    DO i=1,dim
       normal_vec(:,i)= eps1*dua(:,i) / SQRT( SUM(eps1**2*dua(:,1:dim)**2,DIM=2)+0.00001_pr*4.0_pr*(u(:,1)-0.5_pr)**2)      
    END DO
    !--Target psi
    u_tar(:,1)=0.5_pr+0.5_pr*sign(1.0_pr,(u(:,1)-0.5_pr))
    scl_fact = 1.0_pr-(SUM((normal_vec(:,1:dim))**2,DIM=2))

    DO j=1,N_corr_steps
       !--LS numerical psuedo time integration
       hmin = MINVAL(h_arr(1:dim,:))
       CALL parallel_global_sum( REALMINVAL=hmin )
       dtau = CFL_corr*hmin
       !--Dumping term coeff
       eta_frac= 0.06_pr

       DO ie = 1, 1

          CALL LS_catalyst(u, dv, ie, scl_fact)

          u(:,ie) =  u(:,ie) + (dtau*(dv(1,:,1)+dv(2,:,2))-scl_fact(:)*(u(:,ie)-u_tar(:,ie))*eta_frac)/(1.0_pr+scl_fact(:)*eta_frac)

       END DO

    END DO

    IF (PRESENT(IC_LS_Check)) THEN
       IF (IC_LS_Check==.TRUE.) THEN
          !--Set back IC smoothing config to pseudo time integration config
          AA=AA1
          BB=BB1
          CC=CC1
          N_corr_steps=NN1
       END IF
    END IF

  END SUBROUTINE Level_set_correction

  SUBROUTINE LS_catalyst(u, dv, ie, scl_fact)
    !--Main LS formulation
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_var), INTENT(in) :: u
    REAL (pr), DIMENSION (dim,nwlt,dim), INTENT(out) :: dv
    REAL (pr), DIMENSION (nwlt), INTENT(in) :: scl_fact

    INTEGER , INTENT(in):: ie
    REAL (pr), DIMENSION (n_var,nwlt,dim) :: du, d2u, a1
    REAL (pr), DIMENSION (dim,nwlt,dim) :: d2v
    INTEGER :: i, meth_central

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE

    CALL c_diff_fast(u(:,1:n_var), du, d2u, j_lev, nwlt, meth_central, 10, n_var, 1, n_var)

    d2u(ie,:,1)= -u(:,ie)*(1.0_pr-u(:,ie)) + AA* eps1*SUM(du(ie,:,1:dim)*normal_vec(:,1:dim),DIM=2)
    DO i=1,dim
       !--Conservative
       a1(ie,:,i)= d2u(ie,:,1) * normal_vec(:,i) + BB * scl_fact(:) * eps1 * du(ie,:,i) + CC * eps1 * du(ie,:,i) 
    END DO

    CALL c_diff_fast(a1(ie,:,1:dim), dv, d2v, j_lev, nwlt, meth_central, 10, dim, 1, dim)

  END SUBROUTINE LS_catalyst

END MODULE Level_Set
