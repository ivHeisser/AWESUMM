MODULE shared_gradU
  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE wlt_trns_mod
  USE wlt_trns_vars
  USE wlt_trns_util_mod
  USE io_3d_vars
  USE util_mod
  USE util_vars
  USE share_consts
  USE pde
  USE sizes
  USE vector_util_mod
  USE input_file_reader
  USE parallel
  USE error_handling

  REAL (pr), DIMENSION(:,:,:), ALLOCATABLE, PUBLIC :: gradUF_p, gradUB_p, gradUF_c, gradUB_c !gradients of conservative variables or their perturbations (p: physical, c:computational). They are allocated and calcualted in this module and used in fruedBC and hyperbolic modules.

CONTAINS
  SUBROUTINE compressible_gradU_pre_process( nlocal, ne, dual_diff_flag, comp_diff_flag)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, ne
    LOGICAL, INTENT(IN) :: dual_diff_flag, comp_diff_flag

    IF (dual_diff_flag) THEN !return both physical and computational grads
       IF(ALLOCATED(gradUF_p)) DEALLOCATE(gradUF_p)
       ALLOCATE(gradUF_p(ne,nlocal,dim))
       IF(ALLOCATED(gradUB_p)) DEALLOCATE(gradUB_p)
       ALLOCATE(gradUB_p(ne,nlocal,dim))
       IF(ALLOCATED(gradUF_c)) DEALLOCATE(gradUF_c)
       ALLOCATE(gradUF_c(ne,nlocal,dim))
       IF(ALLOCATED(gradUB_c)) DEALLOCATE(gradUB_c)
       ALLOCATE(gradUB_c(ne,nlocal,dim))
    ELSE 
     IF (comp_diff_flag) THEN !return only computational grads
       IF(ALLOCATED(gradUF_c)) DEALLOCATE(gradUF_c)
       ALLOCATE(gradUF_c(ne,nlocal,dim))
       IF(ALLOCATED(gradUB_c)) DEALLOCATE(gradUB_c)
       ALLOCATE(gradUB_c(ne,nlocal,dim))
     ELSE !return only physical grads
       IF(ALLOCATED(gradUF_p)) DEALLOCATE(gradUF_p)
       ALLOCATE(gradUF_p(ne,nlocal,dim))
       IF(ALLOCATED(gradUB_p)) DEALLOCATE(gradUB_p)
       ALLOCATE(gradUB_p(ne,nlocal,dim))
     END IF
    END IF
  END SUBROUTINE compressible_gradU_pre_process

  !calculate conservative (or perturbation) variables gradients
  !This subroutine is to be called in user_rhs
  SUBROUTINE compressible_gradConserv (u_integrated, nlocal, ne, meth, dual_diff_flag, comp_diff_flag )
    IMPLICIT NONE
    REAL (pr), DIMENSION (nlocal,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    INTEGER, INTENT(IN) :: nlocal, ne, meth
    LOGICAL, INTENT(IN) :: dual_diff_flag, comp_diff_flag
    REAL (pr), DIMENSION (nlocal*2,ne) :: u_v
    REAL (pr), DIMENSION (ne,nlocal*2,dim) :: du, d2u, du_c, d2u_c ! du -- forward & backward physical grads; du_c -- forward & backward computational grads;
    INTEGER, DIMENSION(2) :: meth_v
    REAL (pr) :: tmp

    !currently only these two diff methods for freundBC and/or hyperbolic viscosity terms.
    meth_v(1) = meth + BIASING_FORWARD
    meth_v(2) = meth + BIASING_BACKWARD
    
    u_v(1:nlocal,:) = u_integrated(1:nlocal,:)
    u_v(nlocal+1:nlocal*2,:) = 0.0_pr !u_integrated(1:nlocal,:) !
    IF (dual_diff_flag) THEN !return both physical and computational grads
       CALL c_diff_fast_vector(u_v, du, d2u, j_lev, nlocal*2, 2, meth_v, 10, ne, 1, ne, DUAL_DIFF=dual_diff_flag, du_=du_c, d2u_=d2u_c)
       gradUF_p(:,1:nlocal,:) = du(:,1:nlocal,:)
       gradUB_p(:,1:nlocal,:) = du(:,nlocal+1:nlocal*2,:)
       gradUF_c(:,1:nlocal,:) = du_c(:,1:nlocal,:)
       gradUB_c(:,1:nlocal,:) = du_c(:,nlocal+1:nlocal*2,:)
    ELSE 
     IF (comp_diff_flag) THEN !return only computational grads
       CALL c_diff_fast_vector(u_v, du_c, d2u_c, j_lev, nlocal*2, 2, meth_v, 10, ne, 1, ne, FORCE_RECTILINEAR=comp_diff_flag)
       gradUF_c(:,1:nlocal,:) = du_c(:,1:nlocal,:)
       gradUB_c(:,1:nlocal,:) = du_c(:,nlocal+1:nlocal*2,:)
     ELSE !return only physical grads
       CALL c_diff_fast_vector(u_v, du, d2u, j_lev, nlocal*2, 2, meth_v, 10, ne, 1, ne)
       gradUF_p(:,1:nlocal,:) = du(:,1:nlocal,:)
       gradUB_p(:,1:nlocal,:) = du(:,nlocal+1:nlocal*2,:)
     END IF
    END IF

    ! tmp = SUM(du(:,1:nlocal,:))
    ! CALL parallel_global_sum(tmp)
    ! IF(par_rank .EQ. 0) PRINT *, 'sum of gradUF_p from c_diff_fast_vector', tmp
    ! tmp = SUM(du(:,nlocal+1:nlocal*2,:))
    ! CALL parallel_global_sum(tmp)
    ! IF(par_rank .EQ. 0) PRINT *, 'sum of gradUB_p from c_diff_fast_vector', tmp

    ! tmp = SUM(du_c(:,1:nlocal,:))
    ! CALL parallel_global_sum(tmp)
    ! IF(par_rank .EQ. 0) PRINT *, 'sum of gradUF_c from c_diff_fast_vector', tmp
    ! tmp = SUM(du_c(:,nlocal+1:nlocal*2,:))
    ! CALL parallel_global_sum(tmp)
    ! IF(par_rank .EQ. 0) PRINT *, 'sum of gradUB_c from c_diff_fast_vector', tmp

    !!   IF(ALLOCATED(gradUF_p)) DEALLOCATE(gradUF_p)
    !!   ALLOCATE(gradUF_p(ne,nlocal,dim))
    !!   IF(ALLOCATED(gradUB_p)) DEALLOCATE(gradUB_p)
    !!   ALLOCATE(gradUB_p(ne,nlocal,dim))

    !   CALL c_diff_fast(u_v(1:nlocal,:), du(:,1:nlocal,:), d2u(:,1:nlocal,:), j_lev, nlocal, meth_v(1), 10, ne, 1, ne)
    !   tmp = SUM(du(:,1:nlocal,:))
    !   CALL parallel_global_sum(tmp)
    !   IF(par_rank .EQ. 0) PRINT *, 'sum of gradUF_p from c_diff_fast', tmp
    !!   gradUF_p(:,1:nlocal,:) = du(:,1:nlocal,:)
    !   CALL c_diff_fast(u_v(1:nlocal,:), du(:,1:nlocal,:), d2u(:,1:nlocal,:), j_lev, nlocal, meth_v(2), 10, ne, 1, ne)
    !   tmp = SUM(du(:,1:nlocal,:))
    !   CALL parallel_global_sum(tmp)
    !   IF(par_rank .EQ. 0) PRINT *, 'sum of gradUB_p from c_diff_fast', tmp
    !!   gradUB_p(:,1:nlocal,:) = du(:,1:nlocal,:)

    !   CALL c_diff_fast(u_v(1:nlocal,:), du(:,1:nlocal,:), d2u(:,1:nlocal,:), j_lev, nlocal, meth_v(1), 10, ne, 1, ne, FORCE_RECTILINEAR=.TRUE. )
    !   tmp = SUM(du(:,1:nlocal,:))
    !   CALL parallel_global_sum(tmp)
    !   IF(par_rank .EQ. 0) PRINT *, 'sum of gradUF_c from c_diff_fast', tmp
    !   CALL c_diff_fast(u_v(1:nlocal,:), du(:,1:nlocal,:), d2u(:,1:nlocal,:), j_lev, nlocal, meth_v(2), 10, ne, 1, ne, FORCE_RECTILINEAR=.TRUE. )
    !   tmp = SUM(du(:,1:nlocal,:))
    !   CALL parallel_global_sum(tmp)
    !   IF(par_rank .EQ. 0) PRINT *, 'sum of gradUB_c from c_diff_fast', tmp

  END SUBROUTINE compressible_gradConserv 

END MODULE shared_gradU
