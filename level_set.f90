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
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: normal_vec
  REAL (pr) :: eps1   !Geometry information

CONTAINS

  SUBROUTINE level_set_correction(u, LS_CFL, LS_steps, A_coef, B_coef, C_coef, LS_delta)
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, n_var), INTENT(inout) :: u
    REAL (pr), DIMENSION (nwlt, n_var) :: u_tar
    REAL (pr), DIMENSION (nwlt, dim) :: dua
    REAL (pr), DIMENSION (nwlt) :: scl_fact
    REAL (pr), DIMENSION (dim, nwlt, dim) :: dv
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    REAL (pr), DIMENSION (n_var, nwlt, dim) :: du, d2u

    REAL (pr), INTENT(in) :: LS_CFL, A_coef, B_coef, C_coef, LS_delta 
    INTEGER, INTENT(in) :: LS_steps

    REAL (pr) :: dtau, hmin, eta_frac
    INTEGER :: i, ie, meth_central, j

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE   

    eps1 =LS_delta*MINVAL(h(1,1:dim))/2.0_pr**(j_mx-1) 

    print*,'!--LS Parameters'    
    print*,'dx  =', ' ', MINVAL(h(:,:))    

    IF(par_rank == 0) PRINT *, 'level_set_coprrection: j_lev=', j_lev,  'eps1=', eps1

    IF(ALLOCATED(normal_vec)) DEALLOCATE(normal_vec)
    ALLOCATE(normal_vec(nwlt,1:dim))


    CALL c_diff_fast(u(1:nwlt,1), dua, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)

    DO i=1,dim
       normal_vec(:,i)= eps1*dua(:,i) / SQRT( eps1**2*SUM(dua(:,1:dim)**2,DIM=2)+(0.0001_pr)**2*4.0_pr*(u(:,1)-0.5_pr)**2)      
       ! normal_vec(:,i)= dua(:,i) / SQRT( SUM(dua(:,1:dim)**2,DIM=2)+4.0_pr*(u(:,1)-0.5_pr)**2) 
    END DO
    scl_fact = 1.0_pr-(SUM((normal_vec(:,1:dim))**2,DIM=2))
    u_tar(:,1)=0.5_pr+0.5_pr*sign(1.0_pr,(u(:,1)-0.5_pr))

    dtau = LS_CFL*eps1
    eta_frac= LS_CFL   ! eta_frac = LS_CFL

    print*,'eta_LS  =', ' ', dtau/eta_frac 
    print*,'dtau    =', ' ', dtau 
    print*,'!---'    

    DO j=1,LS_steps
       ! hmin = MINVAL(h_arr(1:dim,:))
       ! CALL parallel_global_sum( REALMINVAL=hmin )
       DO ie = 1, 1
          CALL LS_catalyst(u, dv, ie, scl_fact, A_coef, B_coef, C_coef)
          u(:,ie) =  u(:,ie) + (dtau*(dv(1,:,1)+dv(2,:,2))-scl_fact(:)*(u(:,ie)-u_tar(:,ie))*eta_frac)/(1.0_pr+scl_fact(:)*eta_frac)
       END DO
    END DO

  END SUBROUTINE Level_set_correction

  SUBROUTINE LS_catalyst(u, dv, ie, scl_fact, A_coef, B_coef, C_coef)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_var), INTENT(in) :: u
    REAL (pr), DIMENSION (nwlt), INTENT(in) :: scl_fact
    REAL (pr), DIMENSION (dim,nwlt,dim), INTENT(out) :: dv
    REAL (pr), INTENT(in) :: A_coef, B_coef, C_coef 
    INTEGER , INTENT(in):: ie

    REAL (pr), DIMENSION (n_var,nwlt,dim) :: du, d2u, a1
    REAL (pr), DIMENSION (dim,nwlt,dim) :: d2v

    INTEGER :: i, meth_central

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE    

    CALL c_diff_fast(u(:,1:n_var), du, d2u, j_lev, nwlt, meth_central, 10, n_var, 1, n_var)

    d2u(ie,:,1)= -u(:,ie)*(1.0_pr-u(:,ie)) + A_coef* eps1*SUM(du(ie,:,1:dim)*normal_vec(:,1:dim),DIM=2)
    DO i=1,dim
       !--Conservative
       a1(ie,:,i)= d2u(ie,:,1) * normal_vec(:,i) + B_coef * scl_fact(:) * eps1 * du(ie,:,i) + C_coef * eps1 * du(ie,:,i) 
    END DO

    CALL c_diff_fast(a1(ie,:,1:dim), dv, d2v, j_lev, nwlt, meth_central, 10, dim, 1, dim)

  END SUBROUTINE LS_catalyst

END MODULE Level_Set
