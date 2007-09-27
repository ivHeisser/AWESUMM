MODULE hyperbolic_solver
  !
  ! hyperbolic  module for compressible flow problems
  ! Jonathan Regele 7/25/07
  !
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
  USE share_kry
  USE vector_util_mod
  USE field
  USE input_file_reader
  USE additional_nodes
  USE wavelet_filters_mod
 
  REAL (pr) :: nu, hyper_mode, eps_high, eps_low
  INTEGER :: n_visc
  INTEGER, DIMENSION(:), ALLOCATABLE :: n_var_mom
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: v_back, v_for
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: vMask
  REAL (pr), DIMENSION (:), ALLOCATABLE :: visc
  INTEGER, DIMENSION (:), ALLOCATABLE :: min_wall_type, max_wall_type
  REAL (pr), DIMENSION(:), ALLOCATABLE :: c_sound 

 
CONTAINS

  !
  ! In hyper_setup() we setup all the varaibles necessary for SGS 
  !
  ! The following variables must be setup in this routine:
  !
  !
  !
  SUBROUTINE  hyper_setup (ireg) 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ireg
    INTEGER :: i
    PRINT * ,''
    PRINT *, '************** Setting up hyperbolic module ****************'
    PRINT * ,' Hyperbolic module'
    PRINT *, '*****************************************************'

    IF(ireg == 0) THEN
       n_var_additional = 1
       IF(ALLOCATED(n_var_mom))DEALLOCATE(n_var_mom)
       ALLOCATE(n_var_mom(1:dim))
	   n_var_mom = 0
    ELSE
       n_visc = n_var
       WRITE (u_variable_names(n_visc), u_variable_names_fmt) 'visc'
       n_var_interpolate(1:n_visc,0) = .TRUE.  
       n_var_interpolate(1:n_visc,1) = .TRUE. 

    END IF

  END SUBROUTINE hyper_setup
  !
  ! read variables from input file for this user case 
  !
  SUBROUTINE  hyper_read_input()
    IMPLICIT NONE

    IF(ALLOCATED(min_wall_type)) DEALLOCATE(min_wall_type)
    ALLOCATE(min_wall_type(1:dim))
    IF(ALLOCATED(max_wall_type)) DEALLOCATE(max_wall_type)
    ALLOCATE(max_wall_type(1:dim))

    call input_real ('eps_high',eps_high,'stop',' eps_high: error upper bound')
    call input_real ('eps_low',eps_low,'stop',' eps_low: error lower bound')
    call input_real ('hyper_mode',hyper_mode,'stop',' hyper_mode: hyper_mode used by hyperbolic solver')
    call input_integer_vector ('min_wall_type',min_wall_type(1:dim),dim,'stop',&
         ' min_wall_type: Specifies if using reflecting or evolutionary walls with hyperbolic solver')
    call input_integer_vector ('max_wall_type',max_wall_type(1:dim),dim,'stop',&
         ' max_wall_type: Specifies if using reflecting or evolutionary walls with hyperbolic solver')

  END SUBROUTINE hyper_read_input

  !******************************************************************************************
  !******************************** HYPERBOLIC MODULE ROUTINES ******************************
  !******************************************************************************************

  SUBROUTINE hyper_pre_process (u,n,neq,c)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n) :: c
    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION (n,dim) :: uMin, uMax
    INTEGER :: i
    
!!$    IF(ALLOCATED(n_var_mtm))DEALLOCATE(n_var_mtm)
!!$    ALLOCATE(n_var_mtm(1:dim))
!!$    n_var_mtm(1:dim) = n_mom

    IF(ALLOCATED(vMask)) DEALLOCATE(vMask)
    ALLOCATE(vMask(1:n,1:dim))

    IF(ALLOCATED(v_back)) DEALLOCATE(v_back)
    ALLOCATE(v_back(1:n,1:dim))
    IF(ALLOCATED(v_for)) DEALLOCATE(v_for)
    ALLOCATE(v_for(1:n,1:dim))

    IF(ALLOCATED(visc)) DEALLOCATE(visc)
    ALLOCATE(visc(n))

    CALL set_diffusion(u, n, neq, c)

    CALL add_bc(n, j_lev)

  END SUBROUTINE hyper_pre_process

  SUBROUTINE hyper_additional_vars (u,nwlt,c,flag)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nwlt,flag
    REAL (pr), DIMENSION (nwlt) :: c
    REAL (pr), DIMENSION (nwlt,n_var), INTENT(INOUT) :: u 

    IF(.NOT. flag) THEN
       CALL hyper_pre_process (u, nwlt, n_var,c)
    END IF

    u(1:nwlt,n_visc) = visc(1:nwlt)

  END SUBROUTINE hyper_additional_vars

  SUBROUTINE set_diffusion (u, n, ieq, c) !--Set Localized diffusion
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, ieq
    REAL (pr), DIMENSION (n, ieq), INTENT (IN) :: u
    REAL (pr), DIMENSION (n,2) :: du, d2u
    INTEGER :: i,j,k,ie
    INTEGER :: ix,iy, nx_loc, ny_loc
    ! --------------- Viscosity Modifications ------------------------
    INTEGER :: i_adj, adj_type 
    REAL (pr), DIMENSION (n) :: uTemp, Fy, r_p, vMask_loc
    REAL (pr) :: scl_visc, q_wght, gama
    INTEGER :: iTemp1, iTemp2
    REAL (pr), DIMENSION(n) :: c
    REAL (pr), DIMENSION (dim,n) :: h_arr
    REAL (pr), DIMENSION (dim) :: hh
    REAL (pr), DIMENSION (n,dim) :: phiTemp
    ! Get coefficients for maxima locations

    CALL get_all_local_h (h_arr)
    DO i=1,dim
       hh(i) = MINVAL(h_arr(i,:))
    END DO
    ! ----------------------------------------------------------------

    IF(ALLOCATED(visc)) THEN
       IF(SIZE(visc) /= n) THEN
          DEALLOCATE(visc)
          ALLOCATE(visc(1:n))
       END IF
    ELSE
       ALLOCATE(visc(1:n))
    END IF

    ! --------------- Add diffusion on the finest scale
    adj_type = 1

    visc = 0.0_pr

    uTemp = 0.0_pr

    DO i=1,n_integrated
       visc(1:n)=u(1:n,i)
       CALL c_wlt_trns (visc, 1, 1, 1, 1, 1)


       ! Try volume filter
       vMask_loc = ABS(visc)
       CALL hyper_filter(vMask_loc, j_lev, n, 1)
       uTemp = MAX(uTemp,(vMask_loc-eps_low*scl_global(i))/((eps_high-eps_low)*scl_global(i)))

    END DO
    vMask_loc = ABS(uTemp)
    

    DO i=1,n
       vMask_loc(i) = MIN(vMask_loc(i),1.0_pr)
    END DO

    IF(.NOT.ALLOCATED(n_var_mom) .OR. (ALLOCATED(n_var_mom) .AND. MAXVAL(ABS(n_var_mom)) == 0) ) THEN
	   WRITE(*,'("ERROR: n_var_mom is either not allocated or not set up right")') 
       STOP
	END IF
    visc = c
    visc = MAX(SQRT(SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)**2)+visc, MAXVAL(visc)*vMask_loc)*vMask_loc
    visc = vMask_loc*MAXVAL(visc)


    ! Smooth the viscosity function
    DO i=1,2
       CALL local_lowpass_filt (visc(1:n), j_lev, n, 1, 1, 1, 1, 1, .FALSE. )
    END DO

    ! Time average viscosity
    q_wght = 0.5_pr
    q_wght = 0.5_pr*MAXVAL(c*dt/MINVAL(hh))

    print*, 'maxval(c)', maxval(c)
    print*, 'minval(h)', minval(hh)
    print*, 'dt q_wght ', dt, q_wght
   If(ALLOCATED(visc)) visc(1:n) = (1.0_pr-q_wght)*MAX(0.0_pr*u(1:n,1),u(1:n,n_visc)) + q_wght*visc(1:n)

    DO i=1,dim
       vMask(1:nwlt,i) = visc(1:nwlt)
    END DO

    CALL shift_by(vMask, phiTemp, nwlt, 1)
    v_for(1:nwlt,1:dim) = MAX(vMask(1:nwlt,1:dim), phiTemp(1:nwlt,1:dim))
    CALL shift_by(vMask, phiTemp, nwlt, -1)
    v_back(1:nwlt,1:dim) = MAX(vMask(1:nwlt,1:dim), phiTemp(1:nwlt,1:dim))

    ! Non-conservative formulation
    DO i=1,dim
       v_for(1:nwlt,i) = visc(1:nwlt)
       v_back(1:nwlt,i) = visc(1:nwlt)
    END DO


  END SUBROUTINE set_diffusion

  SUBROUTINE add_BC (nlocal, jlev)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev,nlocal
    INTEGER :: ie, i, ii, idim, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             DO idim=1,dim
                IF( face(idim) == -1  ) THEN                          ! min face (entire face) 
                   IF( min_wall_type(idim) ) THEN
                      v_back(iloc(1:nloc),idim) = 0.0_pr
!                      v_for(iloc(1:nloc),idim) = 0.0_pr
                   END IF
                ELSE IF( face(idim) == 1  ) THEN                      ! max face (entire face) 
                   IF( max_wall_type(idim) ) THEN
!                      v_back(iloc(1:nloc),idim) = 0.0_pr
                      v_for(iloc(1:nloc),idim) = 0.0_pr
                   END IF
                END IF
             END DO
          END IF
       END IF
    END DO

  END SUBROUTINE add_BC

  SUBROUTINE add_obstacle (nwlt,mask)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nwlt
    REAL (pr), DIMENSION (nwlt) :: mask
    INTEGER :: idim

    DO idim=1,dim
       v_back(1:nwlt,idim) = v_back(1:nwlt,idim)*(1.0_pr-mask(1:nwlt))
       v_for(1:nwlt,idim) = v_for(1:nwlt,idim)*(1.0_pr-mask(1:nwlt))
    END DO
       visc(1:nwlt) = visc(1:nwlt)*(1.0_pr-mask(1:nwlt))
    
    
  END SUBROUTINE add_obstacle

  SUBROUTINE hyper_post_process (u,n,neq,c)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n), INTENT(IN) :: c
    REAL (pr), DIMENSION (n,neq) :: uh, u_new
    REAL (pr), DIMENSION (neq,n,dim) :: du, d2u 
    REAL (pr), DIMENSION (neq,ng,dim) :: du_back, du_for
    REAL (pr), DIMENSION (n) :: coef
    INTEGER :: i, ieq
    INTEGER :: meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr), DIMENSION (n) :: Fy,highpass,delta_k, mask


    
  END SUBROUTINE hyper_post_process

  SUBROUTINE shift_by (phiFlux, newPhi, n, dir) !--Maintain Monotonicity
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, dir
    REAL (pr), DIMENSION (n, dim), INTENT (IN) :: phiFlux
    REAL (pr), DIMENSION (n, dim), INTENT (OUT) :: newPhi
    REAL (pr), DIMENSION (n,dim) :: du, d2u
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr), DIMENSION (n,dim) :: hhx

    CALL get_all_local_h (h_arr)

    ! Shift in positive direction
    IF ( dir == 1) THEN
       DO i=1,dim
          CALL c_diff_fast(phiFlux(:,i), du(:,:), d2u(:,:), j_lev, n, 4, 10, 1, 1, 1) 
          newPhi(:,i) = phiFlux(:,i) + h_arr(i,:)*du(:,i)
       END DO
    ELSE IF ( dir == -1 ) THEN
       DO i=1,dim
          CALL c_diff_fast(phiFlux(:,i), du(:,:), d2u(:,:), j_lev, n, 2, 10, 1, 1, 1) 
          newPhi(:,i) = phiFlux(:,i) - h_arr(i,:)*du(:,i)
       END DO
    ELSE
       newPhi = phiFlux
    END IF

  END SUBROUTINE shift_by

SUBROUTINE hyper_filter(u, j_in, nlocal, filter_type)
  USE precision
  USE sizes
  USE wlt_vars
!  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, filter_type
  REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: u
  REAL (pr), DIMENSION (1:nlocal) :: u_tmp
  INTEGER :: i,ii,j,k,ibndr,ishift,idim
  INTEGER :: ix,ix_l,ix_h,iix,iiy, xstep
  INTEGER :: iy,iy_l,iy_h, ystep
  INTEGER :: jx,jy,ly,lx
  REAL :: sum_weights
  REAL (pr), DIMENSION (-1:1,-1:1) :: filt_weight
  LOGICAL :: check

  INTEGER, DIMENSION (0:dim) :: i_p, i_p_nxyz
  INTEGER, DIMENSION (1:dim) :: ixyz,iixyz,lxyz,jxyz, ixyz_l, ixyz_h, xyzstep
  INTEGER :: j_df, wlt_type, face_type
  INTEGER, DIMENSION(1:3**dim) :: i_nbhd
  INTEGER, DIMENSION(1:dim,1:3**dim) :: ixyz_nbhd
  INTEGER :: ZERO(1:dim), i1(1)
  REAL(pr), DIMENSION(1:3**dim) :: v_tmp

  u = ABS(u)

!  ZERO = 0
!  CALL get_indices_by_coordinate(1,ZERO,j_lev,i1,1) !preparing iwrk

  !---- Note, that u is assumed on level j_lev (highest level), i.e. j_in = j_lev
  IF(j_in /= j_lev) THEN
     PRINT *, 'ERROR: j_in /= j_lev'
     STOP
  END IF 

  i_p(0) = 1
  i_p_nxyz(0) = 1
  DO i=1,dim
     i_p_nxyz(i) = i_p_nxyz(i-1)*(1+nxyz(i))
  END DO

 ! Filter wavelets on finest level only
 DO j = 1,j_in-1
    DO wlt_type = MIN(j-1,1),2**dim-1
       DO face_type = 0, 3**dim - 1
          DO j_df = j, j_in
             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                u(indx_DB(j_df,wlt_type,face_type,j)%p(k)%i)=0.0_pr
             END DO
          END DO
       END DO
    END DO
 END DO
 u_tmp =  u


!!$ u_tmp = 0.0_pr
!!$  testpoint: DO i=1,nlocal
!!$        ixyz(1:dim) = indx(i,1:dim)
!!$        jxyz=0
!!$        DO idim=1,dim
!!$           jxyz(idim) = ij2j(ixyz(idim), j_in)
!!$        END DO
!!$        j=MAXVAL(jxyz)
!!$        IF(j==j_in .AND. MINVAL(ixyz(1:dim)) > 3 .AND. MINVAL(nxyz(1:dim) - ixyz(1:dim)) > 3) THEN
!!$           WRITE(*,'("ixyz=",3(I8,1x))') ixyz(1:dim)
!!$           WRITE(*,'("Do you want to test this point? (1/0)",$)')
!!$           READ *, ii
!!$           IF(ii == 1) THEN
!!$              u_tmp(i)=1.0_pr
!!$              ix = i
!!$              print*, 'test point on level ',j, j_in
!!$              exit testpoint
!!$           END IF
!!$        END IF
!!$     END DO testpoint

  !******************* Filtering  ******************************************

 !---------- filtering only on level j=j_lev
 DO j = 1, j_in
    DO wlt_type = MIN(j-1,1),2**dim-1
       DO face_type = 0, 3**dim - 1
          DO j_df = j, j_in
             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                ixyz(1:dim) = INT(MOD(ii-1,i_p_nxyz(1:dim))/i_p_nxyz(0:dim-1))
                ! check if point on the boundary
                ixyz_l=0; ixyz_h=0
                ixyz_l(1:dim) = MAX(0,ixyz(1:dim)-1)
                ixyz_h(1:dim) = MIN(ixyz(1:dim)+1, nxyz(1:dim))
                ixyz_l(1:dim) = (1-prd(1:dim))*ixyz_l(1:dim) + prd(1:dim)*(ixyz(1:dim)-1)
                ixyz_h(1:dim) = (1-prd(1:dim))*ixyz_h(1:dim) + prd(1:dim)*(ixyz(1:dim)+1)
           
                i_p(1:dim) = ( ixyz_h(1:dim) - ixyz_l(1:dim) ) + 1
                DO ii=1,dim
                   i_p(ii) = i_p(ii-1)*i_p(ii)
                END DO

                DO ii=1,i_p(dim)
                   lxyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))+ixyz_l(1:dim)                 
                   ixyz_nbhd(1:dim,ii)=(1-prd(1:dim))*lxyz(1:dim) &
                        + prd(1:dim)*MOD(lxyz(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
                END DO
                CALL get_indices_by_coordinate(i_p(dim),ixyz_nbhd,j_lev,i_nbhd,0)
				FORALL(ii = 1:i_p(dim), i_nbhd(ii)/=0) v_tmp(ii) = u_tmp(i_nbhd(ii))
				u(i) = MAXVAL(v_tmp(1:i_p(dim)),1,i_nbhd(1:i_p(dim))/=0)
              END DO
           END DO
        END DO
     END DO
  END DO

!!$  DO i=1,nlocal
!!$     IF(u(i) > 0.0_pr) THEN
!!$        PRINT *, 'ixyz=', indx(i,1:dim), u(i)
!!$     END IF
!!$  END DO

  !******************** Cleaning iwrk ***************************************
 ! CALL get_indices_by_coordinate(1,ZERO,j_lev,i1,-1) !cleaning the iwrk
  !**************************************************************************
END SUBROUTINE hyper_filter

SUBROUTINE hyperbolic(uh, ng, rhs)
  IMPLICIT NONE
  INTEGER :: ng, ieq,nb,i,ib,idim
  REAL (pr), DIMENSION (ng,n_integrated) :: uh
  REAL (pr), DIMENSION (ng*n_integrated), INTENT (INOUT) :: rhs
  REAL (pr), DIMENSION (ng,n_integrated) :: F
  REAL (pr), DIMENSION (n_integrated,ng,dim) :: du, du_back, du_for, d2u
  INTEGER :: shift
  REAL (pr), DIMENSION(dim,ng) :: h_arr
  REAL (pr), DIMENSION(dim) :: hhx

  CALL get_all_local_h (h_arr)
  hhx(1:dim)=MINVAL(h_arr(1:dim,:))

  IF (hyper_mode == 1) THEN
     F(1:ng,1:n_integrated) = uh(1:ng,1:n_integrated)
     CALL c_diff_fast(F(1:ng,1:n_integrated), du_back(1:n_integrated,1:ng,1:dim), d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 2, 10, n_integrated, 1, n_integrated) 
     CALL c_diff_fast(F(1:ng,1:n_integrated),du_for(1:n_integrated,1:ng,1:dim),d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 4, 10, n_integrated, 1, n_integrated) 

     DO ieq=1,n_integrated
        DO idim=1,dim
           shift=(ieq-1)*ng
           rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
                - 0.5_pr*v_back(1:ng,idim)*du_back(ieq,1:ng,idim) &
                + 0.5_pr*v_for(1:ng,idim)*du_for(ieq,1:ng,idim) 
        END DO
     END DO
  ELSE ! Non-conservative formulation
     F(1:ng,1:n_integrated) = uh(1:ng,1:n_integrated)
     CALL c_diff_fast(F(1:ng,1:n_integrated), du_back(1:n_integrated,1:ng,1:dim), &
          d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 0, 01, n_integrated, 1, n_integrated) 

     DO ieq=1,n_integrated
        DO idim=1,dim
           shift=(ieq-1)*ng
           rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
                + 0.5_pr*visc(1:ng)*d2u(ieq,1:ng,idim)
        END DO
     END DO

  END IF
END SUBROUTINE hyperbolic

SUBROUTINE hyperbolic_diag(rhs, ng)
  IMPLICIT NONE
  INTEGER :: ng, ieq,nb,i,ib, idim
  REAL (pr), DIMENSION (ng,n_integrated) :: uh
  REAL (pr), DIMENSION (ng*n_integrated), INTENT (INOUT) :: rhs
  REAL (pr), DIMENSION (ng,n_integrated) :: F
  REAL (pr), DIMENSION (ng,dim) :: du_back, du_for, d2u
  INTEGER :: shift

  IF (hyper_mode == 1) THEN
     CALL c_diff_diag(du_back(1:ng,1:dim),d2u(1:ng,1:dim),j_lev,ng,2,2,10) 
     CALL c_diff_diag(du_for(1:ng,1:dim),d2u(1:ng,1:dim),j_lev,ng,4,4,10) 

     DO ieq=1,n_integrated
        DO idim=1,dim
           shift=(ieq-1)*ng
           rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
                - 0.5_pr*v_back(1:ng,idim)*du_back(1:ng,idim) &
                + 0.5_pr*v_for(1:ng,idim)*du_for(1:ng,idim)
        END DO
     END DO
  ELSE ! Non-conservative formulation
     CALL c_diff_diag(du_back(1:ng,1:dim),d2u(1:ng,1:dim),j_lev,ng,0,0,01) 
     
     DO ieq=1,n_integrated
        DO idim=1,dim
           shift=(ieq-1)*ng
           rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
                + 0.5_pr*visc(1:ng)*d2u(1:ng,idim)
        END DO
     END DO

  END IF

END SUBROUTINE hyperbolic_diag




END MODULE hyperbolic_solver
