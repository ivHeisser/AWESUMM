!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$

MODULE user_case_vars
  USE precision
 ! REAL (pr) :: Re, Pra, Sc, Fr, Ma, At
  INTEGER :: Nspec, Nspecm, methpd
  INTEGER :: nden, neng, nprs!, ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,ncvtU
  INTEGER, ALLOCATABLE :: nvel(:)!, nspc(:), nvon(:), nson(:) 
  LOGICAL :: NS ! if NS=.TRUE. - Navier-Stoke, else Euler
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  

 ! INTEGER :: nden, neng, nprs, ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,ncvtU
 ! INTEGER, ALLOCATABLE :: nvel(:), nspc(:), nvon(:), nson(:), nUn(:)
 ! REAL (pr) :: rhoL, pL, EL, rhoR, pRR, ER
 ! REAL (pr), DIMENSION(:), ALLOCATABLE :: uL, uR
  REAL (pr) :: xw, wa ! Wedge
  REAL (pr) :: xsp, ysp, rsp ! Sphere
  ! Spheres
  REAL (pr), DIMENSION(:), ALLOCATABLE :: xsps, ysps, rsps
  INTEGER :: Nsp
  REAL (pr) :: Re,S1!, Pra, Sc, Fr, Ma, At
  ! Spheres
  REAL (pr) :: delta_conv, delta_diff, shift_conv, shift_diff
  REAL (pr) :: xwall
  REAL (pr) :: deltadel_loc
  LOGICAL :: smooth_dist
  LOGICAL :: doCURV
  REAL (pr) :: doNORM
  
  REAL (pr) :: eta_b, eta_c
  REAL (pr) :: visc_factor_d,visc_factor_n  !parameters for viscous zone around penalized obstacle
  INTEGER :: delta_pts, IB_pts


END MODULE user_case_vars


MODULE Brinkman

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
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
  USE penalization
  USE user_case_vars
  USE hyperbolic_solver
  USE SGS_util


CONTAINS

  SUBROUTINE user_dist (nlocal, t_local, DISTANCE, NORMAL)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(nlocal), OPTIONAL, INTENT(INOUT) :: DISTANCE
    REAL (pr), DIMENSION(nlocal, dim), OPTIONAL, INTENT(INOUT) :: NORMAL
    REAL (pr), DIMENSION(nlocal) :: DST
    REAL (pr), DIMENSION(nlocal,dim) :: xp
    INTEGER :: idim, isp
    REAL (pr), DIMENSION(dim) :: Xs
    REAL (pr), DIMENSION(nlocal) :: DSTS

!!$    IF(PRESENT(DISTANCE) .OR. .NOT.use_dist ) THEN
!!$       !PRINT *, 'Distance function is calculated'
!!$       !Find distance function
!!$       !1D obstacle 
!!$       IF (dim ==1) THEN
!!$          !DST = 0.075_pr-ABS(    x(:,1) - 0.075_pr)  !closed obstacle centered at x = 0.075
!!$          DST = x(:,1)                               ! interface at origin
!!$       ELSE
!!$          ! WEDGE ONLY:
!!$          !pi = 2.0_pr*ASIN(1.0_pr)
!!$          !xp= 0.0_pr
!!$          !Xs(1) = 1.5_pr
!!$          !Xs(2) = (1.5-xw)*TAN(wa*pi/180.0_pr)
!!$          !xp(:,1) = (x(:,1)-Xs(1))*COS(wa*pi/180.0_pr) + (x(:,2)-Xs(2))*SIN(wa*pi/180.0_pr) 
!!$          !xp(:,2) = (x(:,1)-Xs(1))*SIN(wa*pi/180.0_pr) - (x(:,2)-Xs(2))*COS(wa*pi/180.0_pr)
!!$          !DST(:) = xp(:,2)
!!$          ! Cylinder only
!!$          !DST(:) = rsp - SQRT((x(:, 1) - xsp)**2 + (x(:, 2) - ysp)**2)
!!$          ! Wall only
!!$          !DST(:) = x(:, 1) - xwall
!!$          ! Many spheres
!!$          DST(:) = -1.0D+10
!!$          DO isp = 1, Nsp
!!$             DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2 + (x(:, 2) - ysps(isp))**2)
!!$             DST = MAX(DST, DSTS)
!!$          END DO
!!$       END IF

!***************************************************
!!$       WHERE(xp(:,1) <= 0.0_pr) 
!!$          DST(:) = ABS(xp(:,2))
!!$       ELSEWHERE
!!$          DST(:) = SQRT(SUM(xp(:,1:dim)**2,DIM=2))
!!$       END WHERE
!!$       xp(:,1) = x(:,1)-Xs(1)
!!$       xp(:,2) = x(:,2)-Xs(2)
!!$       WHERE(xp(:,1) >= 0.0_pr) 
!!$          DST(:) = MIN(DST(:),ABS(xp(:,2)))
!!$       ELSEWHERE
!!$          DST(:) = MIN(DST(:),SQRT(SUM(xp(:,1:dim)**2,DIM=2)))
!!$       END WHERE
!!$
!!$       WHERE ( ((x(:, 2) - (x(:, 1) - xw)*TAN(wa*pi/180.0_pr) <= 0.0_pr) .AND. (x(:, 1) <= 1.5_pr)) .OR. &
!!$            ((x(:, 1) > 1.5_pr) .AND. (x(:, 2) <= (1.5_pr - xw)*TAN(wa*pi/180.0_pr))) ) 
!!$          DST(:) = DST(:)
!!$       ELSEWHERE
!!$          DST(:) = -DST(:)
!!$       END WHERE
!***************************************************

!!$       IF(smooth_dist) THEN
!!$         CALL diffsmooth (DST,nlocal,1,HIGH_ORDER,11,0,0.5_pr,-MINVAL(h(1,1:dim))/2.0_pr**(j_mx-1),deltadel_loc,-2,j_lev,3,.FALSE.)
!!$       END IF
!!$
!!$       IF (use_dist) dist = DST
!!$    ELSE
!!$       DST = dist
!!$    END IF
!!$
!!$    IF(PRESENT(DISTANCE)) DISTANCE = DST
!!$
!!$    !Definition of NORMAL in the obstacle
!!$
!!$    IF(PRESENT(NORMAL)) THEN
!!$       CALL c_diff_fast(DST, NORMAL(:, :), xp(:, :), j_lev, nlocal, HIGH_ORDER, 10, 1, 1, 1)
!!$    
!!$       xp(:,1) = SQRT(SUM(NORMAL(:,1:dim)**2,DIM=2))
!!$       DO idim = 1, dim
!!$          NORMAL(:,idim) = NORMAL(:,idim)/(xp(:,1) + 1.0D-10)
!!$       END DO
!!$
!!$       !1D obstacle at origin
!!$       IF (dim ==1) THEN
!!$          NORMAL(:,:) = 0.0_pr
!!$          !WHERE (x(:,1) .LE. 0.075_pr)
!!$          !   NORMAL(:,1) = 1.0_pr
!!$          !ELSEWHERE
!!$          !   NORMAL(:,1) = -1.0_pr
!!$          !END WHERE
!!$          NORMAL(:,1) = 1.0_pr
!!$       END IF
!!$          
!!$    END IF

  END SUBROUTINE user_dist



  SUBROUTINE Brinkman_rhs (user_rhs, u_integrated, homog, meth)
    USE user_case_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    INTEGER, INTENT(IN) :: meth
    LOGICAL, INTENT(IN) :: homog

    INTEGER :: ie, shift,i,j, idim
    REAL (pr), DIMENSION (ng,dim)     :: dp
    REAL (pr), DIMENSION (ng,dim)     :: Unorm, Utan, xp, norm
   
    REAL (pr), DIMENSION (ng,ne) :: uh, un
    REAL (pr), DIMENSION (ng,ne+2*dim) :: u_diff
    REAL (pr), DIMENSION (ng,dim) :: Vtan, Vnorm   !velocity
    !REAL (pr), DIMENSION (dim,ng,dim) :: dv, d2v
    REAL (pr), DIMENSION (ng,dim*dim) :: visc    !artificial/physical viscosity with continuous fluxes
    !REAL (pr), DIMENSION (dim*dim,ng,dim) :: dvisc, d2visc    !artificial/physical viscosity with continuous fluxes
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u, d2un
    REAL (pr), DIMENSION (ne,ng,dim) :: duBD, duFD,dunBD, dunFD, duBD_LO, duFD_LO
    REAL (pr), DIMENSION (ne+2*dim,ng,dim) :: du_diff, du_diffFD, du_diffBD, d2u_diff
    INTEGER :: n_deriv, norm_shift, tan_shift
    REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
    REAL (pr) :: slope, offset
    REAL (pr), DIMENSION (ne) :: Ugoal
    REAL (pr) :: delta_Jmx
    INTEGER :: meth_central, meth_backward, meth_forward  
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(ng) :: curv                 ! curvature
    REAL (pr), DIMENSION (ng) :: p                   ! pressure, for curvature adjustment if applicable
    REAL (pr), DIMENSION (dim, ng, dim) :: dn, d2n   ! derivative of normal

    REAL (pr), DIMENSION(ng, dim) :: vel_tan, vel_norm, vel_void
    REAL (pr), DIMENSION (ng)     :: A, C, F
    REAL (pr), DIMENSION(ng, dim) :: B

    REAL (pr), DIMENSION(ng, dim) :: v_back, v_for, vTemp

!!$
!!$    meth_central  = meth + BIASING_NONE     !to allow for constant flux testing
!!$    meth_backward = meth + BIASING_BACKWARD
!!$    meth_forward  = meth + BIASING_FORWARD
!!$    !meth_backward = meth + BIASING_NONE
!!$    !meth_forward  = meth + BIASING_NONE
!!$
!!$
!!$
!!$    IF (use_dist) THEN
!!$       CALL user_dist (ng, t, NORMAL=norm)
!!$       Spenal = dist
!!$    ELSE
!!$       CALL user_dist (ng, t, DISTANCE=Spenal, NORMAL=norm)
!!$    END IF
!!$    Spenal2= Spenal
!!$    Spenal3= Spenal
!!$    !MASK within penal to add diffusion and sink
!!$    delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(j_mx - 1))
!!$
!!$    IF (delta_conv < 0.0_pr) THEN
!!$       slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
!!$       offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
!!$       Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
!!$       !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
!!$       Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )*penal
!!$       Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition
!!$    ELSE
!!$       Spenal  = 0.5_pr*(1.0_pr - TANH( (Spenal  - shift_conv*delta_Jmx)/(delta_conv*delta_Jmx)))*penal  !ERIC: insert alternate version of support equations
!!$       Spenal2 = 0.5_pr*(1.0_pr + TANH( (Spenal2 - shift_diff*delta_Jmx)/(delta_diff*delta_Jmx)))*penal
!!$    END IF
!!$    
!!$    !Set slip condition for Euler and no-slip for NS
!!$
!!$    IF (NS) THEN  !only normal is needed for euler, and all velocity components are penalized as "normal" for NS
!!$       DO idim = 1,dim
!!$          Utan(:, idim) = 0.0_pr
!!$          Vtan(:, idim) = 0.0_pr
!!$          Unorm (:,idim) = u_integrated(:, nvel(idim))
!!$          Vnorm (:,idim) = u_integrated(:, nvel(idim))/u_integrated(:, nden)
!!$       END DO
!!$       n_deriv = ne  !only take derivatives of the integrated variables
!!$    ELSE     !ERIC: double check this formulation, only needed for Euler Eqs
!!$       Utan(:, 1) = 0.0_pr
!!$       Vtan(:, 1) = 0.0_pr
!!$       DO idim = 1, dim
!!$          Utan (:, 1) = Utan(:,1)+ u_integrated(:, nvel(idim))*norm(:,idim)
!!$          Vtan (:, 1) = Vtan(:,1)+ u_integrated(:, nvel(idim))/u_integrated(:,nden)*norm(:,idim)
!!$       END DO
!!$       DO idim = 1, dim
!!$          Unorm (:, idim) = Utan(:,1)*norm(:,idim)
!!$          Vnorm (:, idim) = Vtan(:,1)*norm(:,idim)
!!$       END DO
!!$       DO idim = 1,dim
!!$          Utan(:,idim)=u_integrated(:, nvel(idim))-Unorm(:,idim)
!!$          Vtan(:,idim)=u_integrated(:, nvel(idim))/u_integrated(:,nden)-Vnorm(:,idim)
!!$       END DO
!!$       n_deriv = ne+2*dim  !take derivatives of integrated variables, normal momentum, and tangential momentum
!!$    END IF
!!$
!!$    uh = u_integrated
!!$    un = u_integrated
!!$    uh(:, nvel(1):nvel(dim)) = Utan(:,1:dim)
!!$    un(:, nvel(1):nvel(dim)) = Unorm(:, 1:dim)
!!$
!!$    !Take all high order derivatives at the same time -------
!!$    u_diff(:,1:ne) = u_integrated
!!$    u_diff(:,(ne+1):(ne+dim)) = Unorm(:, 1:dim)
!!$    u_diff(:,(ne+dim+1):(ne+2*dim)) = Utan(:, 1:dim)
!!$    CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
!!$    CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward, 10, n_deriv, 1, n_deriv)
!!$    CALL c_diff_fast(u_diff(:,1:n_deriv), du_diff(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_central, 11, n_deriv, 1, n_deriv)
!!$    
!!$    !populate derivatives  ERIC: some derivatives are unnecessary, reduce only to necessary derivatives
!!$    duBD(1:ne,:,:) = du_diffBD(1:ne,:,:)
!!$    duFD(1:ne,:,:) = du_diffFD(1:ne,:,:)
!!$    duBD(nvel(1):nvel(dim),:,:) = 0.0_pr  !zero out tangential components
!!$    duFD(nvel(1):nvel(dim),:,:) = 0.0_pr
!!$    dunBD(1:ne,:,:) = du_diffBD(1:ne,:,:)
!!$    dunFD(1:ne,:,:) = du_diffFD(1:ne,:,:)
!!$    d2u(1:ne,:,:) = d2u_diff(1:ne,:,:)
!!$    du(1:ne,:,:) = du_diff(1:ne,:,:)
!!$    d2un(1:ne,:,:) = d2u_diff(1:ne,:,:)
!!$
!!$    IF(.NOT. NS) THEN  !overwrite normal and tangential components of momentum for Euler penalization
!!$       norm_shift = ne
!!$       tan_shift = ne+dim
!!$       duBD(nvel(1):nvel(dim),:,:) = du_diffBD(tan_shift+1:tan_shift+dim,:,:)
!!$       duFD(nvel(1):nvel(dim),:,:) = du_diffFD(tan_shift+1:tan_shift+dim,:,:)
!!$       dunBD(nvel(1):nvel(dim),:,:) = du_diffBD(norm_shift+1:norm_shift+dim,:,:)
!!$       dunFD(nvel(1):nvel(dim),:,:) = du_diffFD(norm_shift+1:norm_shift+dim,:,:)
!!$       du(1:ne,:,:) = du_diff(norm_shift+1:norm_shift+dim,:,:)
!!$       d2un(1:ne,:,:) = du_diff(norm_shift+1:norm_shift+dim,:,:)
!!$    END IF
!!$
!!$    
!!$    !-----------------
!!$    !taker derivatives separately
!!$    !CALL c_diff_fast(uh, duBD(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_backward, 10, ne, 1, ne)
!!$    !CALL c_diff_fast(uh, duFD(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_forward, 10, ne, 1, ne)
!!$    !CALL c_diff_fast(un, dunBD(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_backward, 10, ne, 1, ne)
!!$    !CALL c_diff_fast(un, dunFD(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_forward, 10, ne, 1, ne)
!!$    !CALL c_diff_fast(u_integrated, du(1:ne, :, :),   d2u(1:ne, :, :), j_lev, ng, meth_central, 11, ne, 1, ne)
!!$    !CALL c_diff_fast(un, du(1:ne, :, :),   d2un(1:ne, :, :), j_lev, ng, meth_central, 11, ne, 1, ne)
!!$
!!$
!!$
!!$    !LOW ORDER DERIVATIVES FOR CORE DIFFUSION
!!$    CALL c_diff_fast(uh, duBD_LO(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, LOW_ORDER + BIASING_BACKWARD, 10, ne, 1, ne)
!!$    CALL c_diff_fast(uh, duFD_LO(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, LOW_ORDER + BIASING_FORWARD, 10, ne, 1, ne)
!!$
!!$    
!!$
!!$    
!!$    !For testoing purposes only, sets NN RHS to zero inside of Brinkman zone
!!$    DO ie = 1,ne
!!$       user_rhs((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_rhs((ie-1)*ng+1:ie*ng) 
!!$    END DO 
!!$
!!$    !Continuity Equation
!!$    DO i = 1,dim
!!$       user_rhs((nden-1)*ng+1:nden*ng) = user_rhs((nden-1)*ng+1:nden*ng) - Spenal* &  ! cont eq penalization
!!$            0.5_pr*( duBD(nden, :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD(nden, :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c &
!!$            - Spenal3* 0.5_pr*( duBD_LO(nden, :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD_LO(nden, :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c
!!$    END DO
!!$
!!$    !Momentum Equation
!!$    DO ie = 1,dim 
!!$       DO i = 1, dim
!!$          user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) - Spenal* &
!!$              0.5_pr*( duBD(nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD(nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  &
!!$              - Spenal3* 0.5_pr*( duBD_LO(nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD_LO(nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  &
!!$              + penal*visc_factor_d *delta_Jmx*d2un(nvel(ie), :, i)  !artificial viscosity in non-conservative form
!!$       END DO
!!$       user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) - penal*Unorm(:,ie)/eta_B !&
!!$            !+ visc(:,ie) !artificial viscosity in divergence form
!!$    END DO
!!$
!!$    !Energy Equation
!!$    DO ie = 1,dim
!!$       DO i = 1,dim
!!$          user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) &
!!$               + penal*(Unorm(:, ie)/u_integrated(:,nden)*  0.5_pr*( dunBD(nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + dunFD(nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  ) &
!!$          !Nurlybek's original
!!$!               + penal*(Unorm(:, ie)*du(nvel(ie), :, i)*norm(:, i)/eta_c) &  !convects using central differencing
!!$               + penal*visc_factor_d*delta_Jmx*Unorm(:, ie)*d2un(nvel(ie), :, i)/u_integrated(:, nden) !artificial viscosity in non-conservative form
!!$       END DO
!!$          !user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) !&
!!$!            + visc(:,ie) *Vnorm(:, ie)  !artificial viscosity in divergence form
!!$!            + visc(:,ie) *Unorm(:, ie)/u_integrated(:, nden)  !artificial viscosity in divergence form
!!$    END DO
!!$    user_rhs((neng-1)*ng+1:neng*ng) = (1.0_pr-penal)*user_rhs((neng-1)*ng+1:neng*ng) + doNORM * penal*user_rhs((neng-1)*ng+1:neng*ng) 
!!$    
!!$    DO ie = 1,dim
!!$       ! ------- NEED TO CONSISTENTLY UPDATE du to duFD and duBD--------------------
!!$       user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) -  Spenal* &
!!$            0.5_pr*( duBD(neng, :, ie)*(norm(:,ie)+ABS(norm(:,ie))) + duFD(neng, :, ie)*(norm(:,ie)-ABS(norm(:,ie))) )/eta_c - &
!!$            Spenal3* 0.5_pr*( duBD_LO(neng, :, ie)*(norm(:,ie)+ABS(norm(:,ie))) + duFD_LO(neng, :, ie)*(norm(:,ie)-ABS(norm(:,ie))) )/eta_c - &
!!$            penal*Unorm(:, ie)**2/(eta_B*u_integrated(:, nden))
!!$    END DO
!!$
!!$    !IF(homog) THEN   !ERIC: unused
!!$    !   Ugoal=0.0_pr
!!$    !ELSE
!!$    !   Ugoal(nden) = rhoR
!!$    !   Ugoal(nvel(1:dim)) = rhoR*uR(1:dim)
!!$    !   Ugoal(neng) = ER
!!$    !END IF
!!$
!!$    !Use Conservative form
!!$
!!$    DO i=1,dim
!!$       vTemp(1:nwlt,i) = Spenal2
!!$    END DO
!!$
!!$    CALL shift_by(vTemp, v_for, nwlt, 1)
!!$    v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
!!$    CALL shift_by(vTemp, v_back, nwlt, -1)
!!$    v_back(1:nwlt,1:dim) = MAX(vTemp, v_for)
!!$    
!!$    !Diffusion
!!$    DO ie = nden, neng, (neng-nden)   !skip momentum !ERIC: this is not general for EULER
!!$       shift = ng*(ie-1)
!!$       !--Go through all Boundary points that are specified
!!$       i_p_face(0) = 1
!!$       DO i=1,dim
!!$          i_p_face(i) = i_p_face(i-1)*3
!!$       END DO
!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$          IF(nloc > 0 ) THEN 
!!$             DO i = 1, dim
!!$                !user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n *&
!!$                !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
!!$
!!$                user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))* visc_factor_n&
!!$                     *MAX(delta_Jmx/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*duFD_LO(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD_LO(ie,iloc(1:nloc),i) )  !ERIC: diffusion normal to boundary?
!!$
!!$             END DO
!!$          END IF
!!$       END DO
!!$    END DO
!!$
!!$!----------------Add curvature related adjustment for penalization terms
!!$    IF (doCURV) THEN
!!$       ! Calculate additional parameters we'll need to simplify equations-----------------------------------
!!$       DO i = 1, dim
!!$          vel_tan(:, i) = Utan(:, i)/u_integrated(:, nden)                           ! Actual tangential velocity components
!!$          vel_norm(:, i) = Unorm(:, i)/u_integrated(:, nden)                         ! Actual normal velocity components
!!$          vel_void(:, i) = u_integrated(:, nvel(i))/u_integrated(:, nden)            ! Actual velocity components
!!$       END DO
!!$
!!$       p = (u_integrated(:,neng)-0.5_pr*SUM(u_integrated(:,nvel(1):nvel(dim))**2,DIM=2)/u_integrated(:,nden))*(MW_in(Nspec)-1.0_pr) !pressure
!!$
!!$       A = SUM(Utan**2, DIM=2)/p                                                        ! A parameter, see pdf file for details
!!$       DO i = 1, dim
!!$          B(:, i) = A*vel_tan(:, i)                                                     ! B parameter, see pdf file for details
!!$       END DO
!!$       C = SUM(Utan*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                                    ! C parameter, see pdf file for details
!!$       F = A*(SUM(vel_tan**2 + ( 1.0_pr - 2.0_pr*doNORM)*vel_norm**2, DIM=2))/2.0_pr    ! F parameter, see pdf file for details
!!$       !-----------------------------------------------------------------------------------------------------
!!$       curv(:) = 0.0_pr
!!$       CALL c_diff_fast(norm, dn, d2n, j_lev, ng, HIGH_ORDER, 10, dim, 1, dim)
!!$       ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
!!$       DO i = 1, dim
!!$          curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
!!$       END DO
!!$       curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
!!$       ! Add curvature to continuity
!!$       user_rhs((nden-1)*ng+1:nden*ng) = user_rhs((nden-1)*ng+1:nden*ng) + curv*A
!!$       ! Add curvature to momentum equation
!!$       DO ie = 1,dim 
!!$          user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_rhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) + curv*B(:, ie)
!!$       END DO
!!$       ! Add curvature to energy equation
!!$       user_rhs((neng-1)*ng+1:neng*ng) = user_rhs((neng-1)*ng+1:neng*ng) + curv*(C + F)
!!$    END IF
!!$!-----------------------------------------------------------------------
!!$
!!$
!!$
!!$    IF( do_Adp_Eps_Spatial_Evol ) & 
!!$         CALL user_rhs__VT (user_rhs, u_integrated, du_diff(1:ne,:,:), d2u_diff(1:ne,:,:)) ! Cf: OPTIONAL
!!$

  END SUBROUTINE Brinkman_rhs


! find Jacobian of Right Hand Side of the problem
SUBROUTINE  Brinkman_Drhs (user_Drhs, u, u_prev, meth)
    USE penalization
    USE user_case_vars
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u, u_prev
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (ng,dim)     :: Unorm, Unorm_prev, Utan, Utan_prev, xp, norm, Uprime
    REAL (pr), DIMENSION (ng,dim)     :: Vnorm, Vnorm_prev, Vtan, Vtan_prev
    REAL (pr), DIMENSION (dim,ng,dim) :: dv, d2v, dv_prev, d2v_prev
    !REAL (pr), DIMENSION (ne,ng,dim) :: duBD, duFD, dunBD, dunFD, dunBD_prev, dunFD_prev, duBD_LO, duFD_LO
    REAL (pr), DIMENSION (ne*2,ng,dim) :: dunBD, dunFD,du_pass
    REAL (pr), DIMENSION (ne,ng,dim) :: duBD, duFD, duBD_LO, duFD_LO

    REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
    REAL (pr) :: slope, offset

    REAL (pr) :: delta_Jmx

    INTEGER :: ie, shift,i,j, idim
    INTEGER :: meth_central, meth_backward, meth_forward  

    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    !REAL (pr), DIMENSION (ne  ,ng,dim) :: d2un, d2un_prev ! 2nd derivatives for u 
    REAL (pr), DIMENSION (2*ne  ,ng,dim) :: d2un ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..
!
! User defined variables
!
!    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F

    !REAL (pr), DIMENSION (ng,ne) :: uh, uh_b, un, un_prev, uh_prev  !for development
    REAL (pr), DIMENSION (ng,ne*2) :: uh, un     !more efficient
    REAL (pr), DIMENSION (ng,2*(ne+2*dim)) :: u_diff
    REAL (pr), DIMENSION (2*(ne+2*dim),ng,dim) :: du_diff, du_diffFD, du_diffBD, d2u_diff
    INTEGER :: n_deriv, norm_shift, tan_shift

    REAL (pr), DIMENSION (ng,dim*dim) :: visc, visc_prev    !artificial/physical viscosity with continuous fluxes
    !REAL (pr), DIMENSION (dim*dim,ng,dim) :: dvisc, d2visc, dvisc_prev, d2visc_prev    !artificial/physical viscosity with continuous fluxes
    REAL (pr), DIMENSION (ng) ::  rho_b, e_b, press_b,TT_b
    REAL (pr), DIMENSION (ng) ::  rho, e, press, TT
    REAL (pr), DIMENSION (ng,dim) ::vel, vel_b
    REAL (pr), DIMENSION (ng) ::  Fx
    REAL (pr), DIMENSION (ng,2) :: dFx, dDum
    REAL (pr), DIMENSION (ng,2) :: dUx_b, dUy_b  


    REAL (pr), DIMENSION(ng) :: curv                 ! curvature
    REAL (pr), DIMENSION (dim, ng, dim) :: dn, d2n   ! derivative of normal

    REAL (pr), DIMENSION (ng) :: p, p_prev                   ! pressure, for curvature adjustment if applicable
    REAL (pr), DIMENSION(ng, dim) :: vel_tan, vel_norm, vel_void
    REAL (pr), DIMENSION(ng, dim) :: vel_tan_prev, vel_norm_prev, vel_void_prev
    REAL (pr), DIMENSION (ng)     :: A, C, F
    REAL (pr), DIMENSION (ng)     :: A_prev, C_prev, F_prev
    REAL (pr), DIMENSION(ng, dim) :: B, B_prev

    INTEGER :: prev_shift

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(ng, dim) :: v_back, v_for, vTemp

!!$
!!$    meth_central  = meth + BIASING_NONE
!!$    meth_backward = meth + BIASING_BACKWARD
!!$    meth_forward  = meth + BIASING_FORWARD
!!$    !meth_backward = meth + BIASING_NONE
!!$    !meth_forward  = meth + BIASING_NONE
!!$
!!$    
!!$    IF (use_dist) THEN
!!$       CALL user_dist (ng, t, NORMAL=norm)
!!$       Spenal = dist
!!$    ELSE
!!$       CALL user_dist (ng, t, DISTANCE=Spenal, NORMAL=norm)
!!$    END IF
!!$    Spenal2= Spenal
!!$    Spenal3= Spenal
!!$    !MASK within penal to add diffusion and sink
!!$    delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(j_mx - 1))
!!$
!!$    IF (delta_conv < 0.0_pr) THEN
!!$       slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
!!$       offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
!!$       Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
!!$       !vp_core = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal
!!$       Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset - 3.0_pr*delta_Jmx)) , 0.0_pr )*penal
!!$       Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr ) - Spenal)*penal !low order convection before transition
!!$    ELSE
!!$       Spenal  = 0.5_pr*(1.0_pr - TANH( (Spenal  - shift_conv*delta_Jmx)/(delta_conv*delta_Jmx)))*penal  !ERIC: insert alternate version of support equations
!!$       Spenal2 = 0.5_pr*(1.0_pr + TANH( (Spenal2 - shift_diff*delta_Jmx)/(delta_diff*delta_Jmx)))*penal
!!$    END IF
!!$
!!$    IF (NS) THEN
!!$       DO idim =1,dim
!!$          Utan(:, idim) = 0.0_pr
!!$          Utan_prev(:, idim) = 0.0_pr
!!$          Vtan(:, idim) = 0.0_pr
!!$          Vtan_prev(:, idim) = 0.0_pr
!!$          
!!$          Unorm (:,idim) = u(:, nvel(idim))  
!!$          Unorm_prev(:, idim) = u_prev(:, nvel(idim))
!!$          Vnorm (:,idim) = (u(:, nvel(idim))*u_prev(:,nden) - u_prev(:, nvel(idim))*u(:,nden))/u_prev(:,nden)**2.0_pr
!!$          Vnorm_prev(:, idim) = u_prev(:, nvel(idim))/u_prev(:,nden)
!!$       END DO
!!$       n_deriv = (ne+2*dim)*2  !ERIC: taking all of the derivatives because all perterbations are listed before previous
!!$    ELSE  !ERIC: double check this formulation, only needed for Euler Eqs
!!$       Utan(:, 1) = 0.0_pr
!!$       Utan_prev(:, 1) = 0.0_pr
!!$       Vtan(:, 1) = 0.0_pr
!!$       Vtan_prev(:, 1) = 0.0_pr
!!$       DO idim = 1, dim
!!$          Utan(:, 1) = Utan(:,1)+ u(:, nvel(idim))*norm(:,idim)
!!$          Utan_prev(:, 1) = Utan_prev(:,1)+ u_prev(:, nvel(idim))*norm(:,idim)
!!$          Vtan(:, 1) = Vtan(:,1)+ norm(:,idim)*(u(:, nvel(idim))*u_prev(:,nden) - u_prev(:, nvel(idim))*u(:,nden))/u_prev(:,nden)**2.0_pr
!!$          Vtan_prev(:, 1) = Vtan_prev(:,1) + norm(:,idim)*u_prev(:, nvel(idim))/u_prev(:,nden)
!!$       END DO
!!$       DO idim = 1, dim
!!$          Unorm(:, idim) = Utan(:,1)*norm(:,idim)
!!$          Unorm_prev(:, idim) = Utan_prev(:,1)*norm(:,idim)
!!$          Vnorm(:, idim) = Vtan(:,1)*norm(:,idim)
!!$          Vnorm_prev(:, idim) = Vtan_prev(:,1)*norm(:,idim)
!!$       END DO
!!$       DO idim = 1,dim
!!$          Utan(:,idim) = u(:, nvel(idim))-Unorm(:,idim)
!!$          Utan_prev(:,idim) = u_prev(:, nvel(idim)) - Unorm_prev(:,idim)
!!$          Vtan(:,idim) = (u(:, nvel(idim))*u_prev(:,nden) - u_prev(:, nvel(idim))*u(:,nden))/u_prev(:,nden)**2.0_pr-Vnorm(:,idim)
!!$          Vtan_prev(:,idim) = u_prev(:, nvel(idim))/u_prev(:,nden) - Vnorm_prev(:,idim)
!!$       END DO
!!$       n_deriv = (ne+2*dim)*2
!!$    END IF
!!$
!!$    uh(:,1:ne) = u
!!$    un(:,1:ne) = u
!!$    uh(:,ne+1:2*ne) = u_prev
!!$    un(:,ne+1:2*ne) = u_prev
!!$    uh(:, nvel(1):nvel(dim)) = Utan(:,1:dim)
!!$    uh(:, ne+nvel(1):ne+nvel(dim)) = Utan_prev(:,1:dim) !previous
!!$    un(:, nvel(1):nvel(dim)) = Unorm(:,1:dim)
!!$    un(:, ne+nvel(1):ne+nvel(dim)) = Unorm_prev(:, 1:dim)!previous
!!$
!!$    !Take all high order derivatives at the same time -------
!!$    !perturbations
!!$    u_diff(:,1:ne) = u
!!$    u_diff(:,(ne+1):(ne+dim)) = Unorm(:, 1:dim)
!!$    u_diff(:,(ne+dim+1):(ne+2*dim)) = Utan(:, 1:dim)
!!$    !pervious
!!$    prev_shift = ne+2*dim
!!$    u_diff(:,1+prev_shift:ne+prev_shift) = u_prev
!!$    u_diff(:,(ne+1)+prev_shift:(ne+dim)+prev_shift) = Unorm_prev(:, 1:dim)
!!$    u_diff(:,(ne+dim+1)+prev_shift:(ne+2*dim)+prev_shift) = Utan_prev(:, 1:dim)
!!$
!!$    CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
!!$    CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward, 10, n_deriv, 1, n_deriv)
!!$    CALL c_diff_fast(u_diff(:,1:n_deriv), du_diff(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_central, 11, n_deriv, 1, n_deriv)
!!$
!!$    !populate derivatives  ERIC: some derivatives are unnecessary, reduce only to necessary derivatives
!!$    duBD(1:ne, :, :) = du_diffBD(1:ne, :, :)  !no previous variables necessary for tangent components
!!$    duFD(1:ne, :, :) = du_diffFD(1:ne, :, :)
!!$    duBD(nvel(1):nvel(dim),:,:) = 0.0_pr  !zero out tangential components
!!$    duFD(nvel(1):nvel(dim),:,:) = 0.0_pr
!!$    dunBD(1:ne, :, :) = du_diffBD(1:ne,:,:)
!!$    dunFD(1:ne, :, :) = du_diffBD(1:ne,:,:)
!!$    dunBD(ne+1:2*ne, :, :) = du_diffBD(1+prev_shift:ne+prev_shift,:,:)  !previous
!!$    dunFD(ne+1:2*ne, :, :) = du_diffBD(1+prev_shift:ne+prev_shift,:,:)  !previous
!!$    d2u(1:ne, :, :) = d2u_diff(1:ne,:,:)
!!$    du(1:ne, :, :) = du_diff(1:ne,:,:)
!!$    d2un(1:ne, :, :) = d2u_diff(1:ne,:,:)
!!$    du(1+ne:2*ne, :, :) = du_diff(1+prev_shift:ne+prev_shift,:,:)    !previous
!!$    d2un(1+ne:2*ne, :, :) = d2u_diff(1+prev_shift:ne+prev_shift,:,:) !previous
!!$    IF(.NOT. NS) THEN  !overwrite normal and tangential components of momentum for Euler penalization
!!$       !perturbations
!!$       norm_shift = ne
!!$       tan_shift = ne+dim
!!$       duBD(nvel(1):nvel(dim),:,:) = du_diffBD(tan_shift+1:tan_shift+dim,:,:)
!!$       duFD(nvel(1):nvel(dim),:,:) = du_diffFD(tan_shift+1:tan_shift+dim,:,:)
!!$       dunBD(nvel(1):nvel(dim),:,:) = du_diffBD(norm_shift+1:norm_shift+dim,:,:)
!!$       dunFD(nvel(1):nvel(dim),:,:) = du_diffFD(norm_shift+1:norm_shift+dim,:,:)
!!$       du(nvel(1):nvel(dim),:,:) = du_diff(norm_shift+1:norm_shift+dim,:,:)
!!$       d2un(nvel(1):nvel(dim),:,:) = du_diff(norm_shift+1:norm_shift+dim,:,:)
!!$       !previous
!!$       norm_shift = ne + prev_shift
!!$       tan_shift = ne+dim + prev_shift
!!$       dunBD(nvel(1)+ne:nvel(dim)+ne,:,:) = du_diffBD(norm_shift+1:norm_shift+dim,:,:)
!!$       dunFD(nvel(1)+ne:nvel(dim)+ne,:,:) = du_diffFD(norm_shift+1:norm_shift+dim,:,:)
!!$       du(nvel(1)+ne:nvel(dim)+ne,:,:) = du_diff(norm_shift+1:norm_shift+dim,:,:)
!!$       d2un(1+ne:2*ne,:,:) = du_diff(norm_shift+1:norm_shift+dim,:,:)
!!$    END IF
!!$    !CALL c_diff_fast(uh(:,1:ne), duBD(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_backward, 10, ne, 1, ne)
!!$    !CALL c_diff_fast(uh(:,1:ne), duFD(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_forward, 10, ne, 1, ne)
!!$
!!$    !CALL c_diff_fast(un(:,1:2*ne), dunBD(1:2*ne, :, :), d2un(1:2*ne, :, :), j_lev, ng, meth_backward, 10, 2*ne, 1, 2*ne)  !previous in the same array
!!$    !CALL c_diff_fast(un(:,1:2*ne), dunFD(1:2*ne, :, :), d2un(1:2*ne, :, :), j_lev, ng, meth_forward, 10, 2*ne, 1, 2*ne)
!!$    !consolidated variable prev CALL c_diff_fast(un_prev, dunBD_prev(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_backward, 10, ne, 1, ne)
!!$    !consolidated varibale prev CALL c_diff_fast(un_prev, dunFD_prev(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_forward, 10, ne, 1, ne)
!!$
!!$    !CALL c_diff_fast(u(:,1:ne), du(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, meth_central, 11, ne, 1, ne)    
!!$    !CALL c_diff_fast(un(:,1:2*ne), du(1:2*ne, :, :), d2un(1:2*ne, :, :), j_lev, ng, meth_central, 11, 2*ne, 1, 2*ne)
!!$    !consolidated variable prev CALL c_diff_fast(un_prev, du(ne+1:2*ne, :, :), d2un_prev(1:ne, :, :), j_lev, ng, meth_central, 11, ne, 1, ne)
!!$
!!$    !unneeded for non-conservative vis on momentum CALL c_diff_fast(Vnorm, dv(1:dim, :, :), d2v(1:dim, :, :), j_lev, ng, meth_central, 11, dim, 1, dim)  !ERIC: combine the velocity perturbations and prev for vector derivative
!!$    !unneeded for non-conservative vis on momentum CALL c_diff_fast(Vnorm_prev, dv_prev(1:dim, :, :), d2v_prev(1:dim, :, :), j_lev, ng, meth_central, 11, dim, 1, dim)
!!$
!!$    !LOW ORDER DERIVATIVES FOR CORE DIFFUSION
!!$    CALL c_diff_fast(uh(:,1:ne), duBD_LO(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, LOW_ORDER + BIASING_BACKWARD, 10, ne, 1, ne)
!!$    CALL c_diff_fast(uh(:,1:ne), duFD_LO(1:ne, :, :), d2u(1:ne, :, :), j_lev, ng, LOW_ORDER + BIASING_FORWARD, 10, ne, 1, ne)
!!$
!!$
!!$    !For continuous fluxes
!!$    !du/dx
   
!!$
!!$    !For testoing purposes only, sets NN RHS to zero inside of Brinkman zone
!!$    DO ie = 1,ne
!!$       user_Drhs((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_Drhs((ie-1)*ng+1:ie*ng) 
!!$    END DO
!!$
!!$    !Continuity Equation
!!$    DO i = 1,dim
!!$       user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng) - Spenal* &  ! cont eq penalization
!!$            0.5_pr*( duBD(nden, :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD(nden, :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c &
!!$            - Spenal3*  0.5_pr*( duBD_LO(nden, :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD_LO(nden, :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c
!!$    END DO
!!$
!!$    !Momentum Equation
!!$    DO ie = 1,dim 
!!$       DO i = 1, dim
!!$          user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) - Spenal* &
!!$              0.5_pr*( duBD(nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD(nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  &
!!$              - Spenal3*  0.5_pr*( duBD_LO(nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + duFD_LO(nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  &
!!$              + penal*visc_factor_d*delta_Jmx*d2un(nvel(ie), :, i)  !artificial viscosity in non-conservative form
!!$       END DO
!!$       user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) -  penal*Unorm(:,ie)/eta_B 
!!$            !+ visc(:,ie) !artificial viscosity in divergence form
!!$    END DO
!!$
!!$    !Energy Equation
!!$    DO ie = 1,dim
!!$       DO i = 1,dim
!!$          user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng)  &
!!$               + penal*(Vnorm_prev(:, ie)*  0.5_pr*( dunBD(nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + dunFD(nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  ) &  
!!$               + penal*(Vnorm(:, ie)*  0.5_pr*( dunBD(ne+nvel(ie), :, i)*(norm(:,i) + ABS(norm(:,i))) + dunFD(ne+nvel(ie), :, i)*(norm(:,i) - ABS(norm(:,i))) )/eta_c  )   &
!!$          !Nurlybek's original
!!$               !penal*(norm(:,i)*du(ne+nvel(ie),:,i)*(Unorm(:,ie)*u_prev(:,nden)-Unorm_prev(:,ie)*u(:,nden))/u_prev(:,nden)**2+Unorm_prev(:,ie)*du(nvel(ie),:,i)*norm(:,i)/u_prev(:,nden))/eta_c & ! 0 -> 1
!!$               + penal*visc_factor_d*delta_Jmx*(d2un(ne+nvel(ie),:,i)*(Unorm(:,i)*u_prev(:,nden)-Unorm_prev(:,i)*u(:,nden))/u_prev(:,nden)**2.0_pr+Unorm_prev(:,i)*d2un(nvel(ie),:,i)/u_prev(:,nden)) !+ &
!!$       END DO
!!$       !user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) + &
!!$            !+ visc(:,ie) *Vnorm_prev(:, ie) + visc_prev(:,ie) *Vnorm(:, ie)  !artificial viscosity in divergence form
!!$            !+ visc(:,ie) *Unorm_prev(:, ie)/u_prev(:, nden)  &
!!$            !+ visc_prev(:,ie) *(   Unorm(:, ie) *u_prev(:, nden) - Unorm_prev(:, ie) *u(:, nden) )/u_prev(:, nden)**2.0_pr    !ERIC: artificial viscosity in divergence form
!!$    END DO
!!$    user_Drhs((neng-1)*ng+1:neng*ng) = (1.0_pr-penal)*user_Drhs((neng-1)*ng+1:neng*ng) + doNORM * penal*user_Drhs((neng-1)*ng+1:neng*ng) 
!!$    DO ie = 1,dim
!!$       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) -  Spenal* &
!!$            0.5_pr*( duBD(neng, :, ie)*(norm(:,ie)+ABS(norm(:,ie))) + duFD(neng, :, ie)*(norm(:,ie)-ABS(norm(:,ie))) )/eta_c - &
!!$            Spenal3*  0.5_pr*( duBD_LO(neng, :, ie)*(norm(:,ie)+ABS(norm(:,ie))) + duFD_LO(neng, :, ie)*(norm(:,ie)-ABS(norm(:,ie))) )/eta_c - &
!!$            penal*(2.0_pr*Unorm_prev(:, ie)*Unorm(:, ie)*u_prev(:, nden) - u(:, nden)*Unorm_prev(:, ie)**2)/(eta_B*u_prev(:, nden)**2)
!!$    END DO
!!$    
!!$    !Use conservative form
!!$
!!$    DO i=1,dim
!!$       vTemp(1:nwlt,i) = Spenal2
!!$    END DO
!!$
!!$    CALL shift_by(vTemp, v_for, nwlt, 1)
!!$    v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
!!$    CALL shift_by(vTemp, v_back, nwlt, -1)
!!$    v_back(1:nwlt,1:dim) = MAX(vTemp, v_for)
!!$
!!$    !Diffusion
!!$    DO ie = nden, neng, (neng-nden)  !ERIC: this is not general to EULER
!!$       shift = ng*(ie-1)
!!$       !--Go through all Boundary points that are specified
!!$       i_p_face(0) = 1
!!$       DO i=1,dim
!!$          i_p_face(i) = i_p_face(i-1)*3
!!$       END DO
!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$          IF(nloc > 0 ) THEN 
!!$             DO i = 1, dim
!!$                !user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n*&
!!$                !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
!!$
!!$                user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))* visc_factor_n&
!!$                     *MAX(delta_Jmx/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*duFD_LO(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD_LO(ie,iloc(1:nloc),i) ) !ERIC: diffusion normal to boundary?
!!$             END DO
!!$          END IF
!!$       END DO
!!$    END DO
!!$
!!$!----------------Add curvature related adjustment for penalization terms
!!$    IF (doCURV) THEN
!!$       ! Calculate additional parameters we'll need to simplify equations-----------------------------------
!!$       ! prev values
!!$       DO i = 1, dim
!!$          vel_tan_prev(:, i) = Utan_prev(:, i)/u_prev(:, nden)     ! Actual tangential velocity components
!!$          vel_norm_prev(:, i) = Unorm_prev(:, i)/u_prev(:, nden)   ! Actual normal velocity components
!!$          vel_void_prev(:, i) = u_prev(:, nvel(i))/u_prev(:, nden) ! Actual velocity components
!!$       END DO
!!$
!!$       p_prev = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden))*(MW_in(Nspec)-1.0_pr) !pressure
!!$
!!$       A_prev = SUM(Utan_prev**2, DIM=2)/p_prev                                       ! A parameter, see pdf file for details
!!$       DO i = 1, dim
!!$          B_prev(:, i) = A_prev*vel_tan_prev(:, i)                                    ! B parameter, see pdf file for details
!!$       END DO
!!$       C_prev = SUM(Utan_prev*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                        ! C parameter, see pdf file for details
!!$       F_prev = A_prev*(SUM(vel_tan_prev**2 - doNORM*vel_norm_prev**2, DIM=2))/2.0_pr ! F parameter, see pdf file for details
!!$       ! perturbations
!!$       DO i = 1, dim
!!$          vel_tan(:, i) = (Utan(:, i)*u_prev(:, nden) - Utan_prev(:, i)*u(:, nden))/u_prev(:, nden)**2
!!$          vel_norm(:, i) = (Unorm(:, i)*u_prev(:, nden) - Unorm_prev(:, i)*u(:, nden))/u_prev(:, nden)**2
!!$          vel_void(:, i) = (u(:, nvel(i))*u_prev(:, nden) - u_prev(:, nvel(i))*u(:, nden))/u_prev(:, nden)**2
!!$       END DO
!!$       p = (u(:, neng) - 0.5_pr*(SUM(u(:, nvel(1):nvel(dim))*vel_void_prev + u_prev(:, nvel(1):nvel(dim))*vel_void, DIM=2)))*(MW_in(Nspec) - 1.0_pr)
!!$       A = (2.0_pr*SUM(u_prev(:, nvel(1):nvel(dim))*u(:, nvel(1):nvel(dim)), DIM=2)*p_prev - SUM(u_prev(:, nvel(1):nvel(dim))*u_prev(:, nvel(1):nvel(dim)), DIM=2)*p)/p_prev**2
!!$       DO i = 1, dim
!!$          B(:, i) = A*vel_tan_prev(:, i) + A_prev*vel_tan(:, i)
!!$       END DO
!!$       C = SUM(u(:, nvel(1):nvel(dim))*vel_tan_prev + u_prev(:, nvel(1):nvel(dim))*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)
!!$       F = A*SUM(vel_tan_prev**2 +(1.0_pr -2.0_pr*doNORM)*vel_norm_prev**2,DIM=2)/2.0_pr + A_prev*SUM(vel_tan_prev*vel_tan + (1.0_pr -2.0_pr*doNORM)*vel_norm_prev*vel_norm,DIM=2)
!!$       !-----------------------------------------------------------------------------------------------------
!!$       curv(:) = 0.0_pr
!!$       CALL c_diff_fast(norm, dn, d2n, j_lev, ng, meth_central, 10, dim, 1, dim)
!!$       ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
!!$       DO i = 1, dim
!!$          curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
!!$       END DO
!!$       curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
!!$       ! Add curvature to continuity
!!$       user_Drhs((nden-1)*ng+1:nden*ng) = user_Drhs((nden-1)*ng+1:nden*ng) + curv*A
!!$       ! Add curvature to momentum equation
!!$       DO ie = 1,dim 
!!$          user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs((nvel(ie)-1)*ng+1:nvel(ie)*ng) + curv*B(:, ie)
!!$       END DO
!!$       ! Add curvature to energy equation
!!$       user_Drhs((neng-1)*ng+1:neng*ng) = user_Drhs((neng-1)*ng+1:neng*ng) + curv*(C + F)
!!$    END IF
!!$!-----------------------------------------------------------------------
!!$
!!$    IF( do_Adp_Eps_Spatial_Evol ) THEN
!!$       du_pass(1:ne,:,:) = du_diff(1:ne,:,:)
!!$       du_pass(ne+1:2*ne,:,:) = du_diff(ne+2*dim+1:2*ne+2*dim,:,:)
!!$       CALL user_Drhs__VT (user_Drhs, u, u_prev, du_pass(1:2*ne,:,:), d2u_diff(1:ne,:,:), meth)
!!$    END IF

END SUBROUTINE Brinkman_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE  Brinkman_Drhs_diag (user_Drhs_diag, meth)
    USE user_case_vars
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
    INTEGER :: ie, shift,i
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,ne) :: u_prev
!!$
!!$    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, 10)
!!$    
!!$    !For testoing purposes only, sets NN RHS to zero inside of Brinkman zone
!!$    DO ie = 1,ne
!!$       user_Drhs_diag((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_Drhs_diag((ie-1)*ng+1:ie*ng) 
!!$    END DO
!!$
!!$    PRINT *, 'WARNING: This subroutine is not calculated right'
!!$    CALL release_memory_DB
!!$    CALL parallel_finalize
!!$    STOP
    !--------
!!$    !Continuity Equation
!!$    DO i = 1,dim
!!$       user_Drhs_diag((nden-1)*ng+1:nden*ng) = user_Drhs_diag((nden-1)*ng+1:nden*ng) - penal*du_diag(:, i)*norm(i)/eta     ! cont eq penalization
!!$    END DO
!!$    !Momentum Equation
!!$    DO ie = 1,dim
!!$       DO i = 1,dim
!!$          user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) - penal*du_diag(:, i)*norm(i)*(1.0_pr-norm(ie)**2)/eta
!!$       END DO
!!$          user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) = user_Drhs_diag((nvel(ie)-1)*ng+1:nvel(ie)*ng) - penal*norm(ie)**2/eta
!!$    END DO
!!$
!!$    !Energy Equation
!!$    DO i = 1,dim
!!$       user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng) - penal*du_diag(:, i)*norm(i)/eta     ! cont eq penalization
!!$    END DO

!!$    DO ie = 1,ne
!!$       user_Drhs_diag((ie-1)*ng+1:ie*ng) = user_Drhs_diag((ie-1)*ng+1:ie*ng) + penal/eta
!!$    END DO

!IF( do_Adp_Eps_Spatial_Evol ) &
    !CALL user_Drhs_diag__VT (user_Drhs_diag, du_prev_timestep, du, d2u, meth)

  END SUBROUTINE Brinkman_Drhs_diag



END MODULE Brinkman




MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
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
  USE parallel
  USE hyperbolic_solver
  USE Brinkman
  USE user_case_vars
  USE VT
  USE SGS_compressible
  USE SGS_util

  !
  ! case specific variables
  !

  REAL (pr) :: MAreport, CFLreport, CFLconv, CFLacou, maxsos, mydt_orig
  REAL (pr) :: peakchange, maxMa
  REAL (pr) :: Tconst, Pint, gammR, Y_Xhalf
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma, YR
  REAL (pr) :: e0top, e0bot, e0right,e0left, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot ,velleft  !used anymore?
  REAL (pr) ::  e0,rho0
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot
  REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0, gammBC
  !REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: bndvals
  LOGICAL,   ALLOCATABLE, DIMENSION (:)   :: bnd_var_mask
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) ::  Pra, Sc, Fr, Ma, At
  INTEGER :: ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,nutil
  LOGICAL :: BC_perturb, IC_blasius, perturb_forcing 
  INTEGER, ALLOCATABLE :: nspc(:), nvon(:), nson(:) 
  !LOGICAL :: NS ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL :: brinkman_penal, vp  !penalization type flags
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  INTEGER :: nspc_lil, nspc_big
  LOGICAL :: GRAV, adaptAt
  LOGICAL ::  buffBC, cnvtBC, upwind_cnvtBC, diffBC
  REAL (pr) :: buff_visc
  REAL (pr) ::  buffU0, buffSig, buffDomFrac
  LOGICAL :: adaptbuoy, savebuoys
  LOGICAL ::  saveMagVort, adaptComVort, saveComVort, adaptMagVel, saveMagVel, saveNormS, adaptGradY, saveGradY, saveUtil  !4extra - this whole line
  INTEGER :: adaptvel 
  INTEGER :: adaptMagVort, adaptNormS
  REAL (pr) :: MagVortScale, NormSScale
  REAL (pr) :: VelScale 
  INTEGER :: nmvt, ncvt(3), nmvl, nnms !4extra - this whole line
  INTEGER, ALLOCATABLE :: ngdy(:) !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: boundY, modczn, splitFBpress, stepsplit, savepardom
  REAL (pr) ::  tempscl, specscl
  INTEGER ::  locnvar
  LOGICAL ::  adaptden, adapteng, adaptspc, adaptprs 
  LOGICAL :: adaptvelonly, adaptspconly, adapttmp, convcfl

  REAL (pr) :: porosity
  REAL (pr), ALLOCATABLE, DIMENSION(:) :: buff_thick  !thickness of buffer region
  REAL (pr) :: upwind_norm
  REAL (pr) :: grav_coeff

  REAL (pr) :: mixingLayerDenRatio    

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l, n_next   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    IF(compressible_SCALES) CALL SGS_compressible_setup (0)
 
    locnvar = dim+Nspec+1
 
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: COMPRESSIBLE MIXING LAYER COMPRESSIBLE SCALES' 
       PRINT *, '*****************************************************'
    END IF

    n_integrated = dim + 1 + Nspec      

    IF(do_Adp_Eps_Spatial_Evol) n_integrated = n_integrated +1 ! variable thresholding

    n_integrated = n_integrated + n_var_SGS

    
    n_var_additional = 1   ! save pressure


    IF (adapttmp) THEN
       n_var_additional = n_var_additional + 1
       nton = n_integrated + n_var_additional
    END IF

    IF (adaptvelonly) THEN
       IF (ALLOCATED(nvon)) DEALLOCATE(nvon)
       ALLOCATE (nvon(dim))
       DO i=1,dim
          n_var_additional = n_var_additional + 1
          nvon(i) = n_integrated + n_var_additional
       END DO
    END IF

    IF (adaptspconly .AND. Nspec > 1) THEN
       IF (ALLOCATED(nson)) DEALLOCATE(nson)
       ALLOCATE (nson(Nspecm))
       DO l=1,Nspecm
          n_var_additional = n_var_additional + 1
          nson(l) = n_integrated + n_var_additional
       END DO
    END IF

    IF (savebuoys) THEN
       n_var_additional = n_var_additional + 2
       ndpx = n_integrated + n_var_additional - 1
       nboy = n_integrated + n_var_additional
    END IF

    IF (savepardom) THEN
       n_var_additional = n_var_additional + 1
       ndom = n_integrated + n_var_additional
    END IF

    !4extra - need all these definitions
    IF( adaptMagVort .NE. 0 .or. saveMagVort ) THEN
       n_var_additional = n_var_additional + 1
       nmvt = n_integrated + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 ) THEN
       n_var_additional = n_var_additional + 1
       ncvt(:) = n_integrated + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO i=1,3
          n_var_additional = n_var_additional + 1
          ncvt(i) = n_integrated + n_var_additional
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  ) THEN
       n_var_additional = n_var_additional + 1
       nmvl = n_integrated + n_var_additional
    END IF
    IF( adaptNormS .NE. 0 .OR. saveNormS   ) THEN
       n_var_additional = n_var_additional + 1
       nnms = n_integrated + n_var_additional
    END IF
    IF (ALLOCATED(ngdy)) DEALLOCATE(ngdy)
    IF (Nspec>1) THEN
       ALLOCATE(ngdy(Nspecm))
       IF( adaptGradY   .OR. saveGradY   ) THEN
          DO l=1,Nspecm
             n_var_additional = n_var_additional + 1
             ngdy(l) = n_integrated + n_var_additional
          END DO
       END IF
    END IF
    IF (imask_obstacle) THEN
       n_var_additional = n_var_additional + 1
       nmsk = n_integrated + n_var_additional
    END IF
    IF ( saveUtil) THEN 
       n_var_additional = n_var_additional + 1
       nutil = n_integrated + n_var_additional
    END IF

    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial==.TRUE. .OR. do_Adp_Eps_Spatial_Evol==.TRUE. ) THEN
        n_var_additional = n_var_additional + 4  ! n_var_SGSD  &  n_var_RD But they will be set in    SUBROUTINE SGS_setup
    END IF

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0


!***********Variable orders, ensure 1:dim+1+Nspec are density, velocity(dim), energy, species(Nspecm)**************
    IF (ALLOCATED(nvel)) DEALLOCATE(nvel)
    ALLOCATE(nvel(dim))
    IF (ALLOCATED(nspc)) DEALLOCATE(nspc)
    IF (Nspec>1) ALLOCATE(nspc(Nspecm))

    nden = 1
    DO i=1,dim 
       nvel(i) = i+1
    END DO
    neng = dim+2
    IF (Nspec>1) THEN
       DO i=1,Nspecm
          nspc(i) = dim+2+i
       END DO
    END IF
 
    n_next = neng + Nspecm + 1  !ERIC: how does this mesh with sgs module
    IF( do_Adp_Eps_Spatial_Evol ) THEN
       n_var_EpsilonEvol = n_next
       n_next = n_next+1
    END IF
    nprs = n_integrated+1   !to move pressure after all integrated variables
    n_var_pressure  = nprs !pressure

    IF(hypermodel .NE. 0 ) n_var_mom(1:dim) = nvel(1:dim)

!    nden = dim+Nspec+1
!    DO i=1,dim 
!       nvel(i) = i
!    END DO
!    neng = dim+Nspec
!    DO i=1,Nspecm
!       nspc(i) = dim+i
!    END DO
!    nprs = dim+2+Nspec

    nspc_lil = 1
    nspc_big = 0
    IF (Nspec>1) nspc_lil=nspc(1)
    IF (Nspec>1) nspc_big=nspc(Nspecm)

!******************************************************************************************************************
    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings
    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the call to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    WRITE (u_variable_names(nden), u_variable_names_fmt) 'Den_rho  '
    WRITE (u_variable_names(nvel(1)), u_variable_names_fmt) 'XMom  '
    IF (dim.GE.2)WRITE (u_variable_names(nvel(2)), u_variable_names_fmt) 'YMom  '
    IF (dim.EQ.3) WRITE (u_variable_names(nvel(3)), u_variable_names_fmt) 'ZMom  '
    WRITE (u_variable_names(neng), u_variable_names_fmt) 'E_Total  '
    IF (Nspec>1) THEN
       DO l=1,Nspecm      
          WRITE (specnum,'(I8)') l          
          WRITE (u_variable_names(nspc(l)), u_variable_names_fmt) TRIM('Spec_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF
    WRITE (u_variable_names(nprs), u_variable_names_fmt) 'Pressure  '


    IF (adapttmp) WRITE (u_variable_names(nton), u_variable_names_fmt) 'Temperature  '
    IF (adaptvelonly) THEN
       WRITE (u_variable_names(nvon(1)), u_variable_names_fmt) 'XVelocity  '
       WRITE (u_variable_names(nvon(2)), u_variable_names_fmt) 'YVelocity  '
       IF (dim.eq.3) WRITE (u_variable_names(nvon(3)), u_variable_names_fmt) 'ZVelocity  '
    END IF
    IF (adaptspconly .AND. Nspec > 1) THEN
       DO l=1,Nspecm      
          WRITE (specnum,'(I8)') l          
          WRITE (u_variable_names(nson(l)), u_variable_names_fmt) TRIM('Mass_Frac_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF

    IF (savebuoys) THEN
       WRITE (u_variable_names(ndpx), u_variable_names_fmt) 'dPdx  '
       WRITE (u_variable_names(nboy), u_variable_names_fmt) 'Buoy  '
    END IF
    IF (savepardom)  WRITE (u_variable_names(ndom), u_variable_names_fmt) 'MyDomain  '
    
    !4extra - need all these definitions
    IF( adaptMagVort .NE. 0 .or. saveMagVort ) WRITE (u_variable_names(nmvt), u_variable_names_fmt) 'MagVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 )  WRITE (u_variable_names(ncvt(1)), u_variable_names_fmt) 'ComVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO l=1,3
          WRITE (specnum,'(I8)') l
          WRITE (u_variable_names(ncvt(l)), u_variable_names_fmt) TRIM('ComVort_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  )  WRITE (u_variable_names(nmvl), u_variable_names_fmt) 'MagVel  '
    IF( adaptNormS .NE. 0   .OR. saveNormS   )  WRITE (u_variable_names(nnms), u_variable_names_fmt) 'NormS  '
    IF( (adaptGradY   .OR. saveGradY) .AND. Nspec > 1 ) THEN
       DO l=1,Nspecm
          WRITE (specnum,'(I8)') l
          WRITE (u_variable_names(ngdy(l)), u_variable_names_fmt) TRIM('GradY_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF

    IF (imask_obstacle) WRITE (u_variable_names(nmsk), u_variable_names_fmt) 'Mask  '
    IF ( saveUtil) WRITE (u_variable_names(nUtil), u_variable_names_fmt) 'Utility  '



    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !
    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    IF (adaptden) n_var_adapt(nden,:)                  = .TRUE.
    IF (adaptvel .NE. 0 ) n_var_adapt(nvel(1):nvel(dim),:)     = .TRUE.
    IF (adapteng) n_var_adapt(neng,:)                  = .TRUE.
    IF (adaptspc) n_var_adapt(nspc(1):nspc(Nspecm),:) = .TRUE.
    IF (adaptprs) n_var_adapt(nprs,:)                  = .TRUE.

    IF (adapttmp) n_var_adapt(nton,:)                  = .TRUE.
    IF (adaptvelonly) n_var_adapt(nvel(1):nvel(dim),:)     = .FALSE.
    IF (adaptvelonly) n_var_adapt(nvon(1):nvon(dim),:)     = .TRUE.
    IF (adaptspconly .AND. Nspec > 1) n_var_adapt(nspc(1):nspc(Nspecm),:) = .FALSE.
    IF (adaptspconly .AND. Nspec > 1) n_var_adapt(nson(1):nson(Nspecm),:) = .TRUE.

    !IF (savebuoys) n_var_adapt(ndpx,:)    = .TRUE.
    IF (adaptbuoy) n_var_adapt(nboy,:)    = .TRUE.

    !4extra - adapt
    IF( adaptMagVort .NE. 0 ) n_var_adapt(nmvt,:)                  = .TRUE.
    IF( adaptComVort ) n_var_adapt(ncvt(1):ncvt(3),:)       = .TRUE.
    IF( adaptMagVel  ) n_var_adapt(nmvl,:)                  = .TRUE.
    IF( adaptNormS .NE. 0 ) n_var_adapt(nnms,:)                  = .TRUE.
    IF( adaptGradY .AND. Nspec > 1 ) n_var_adapt(ngdy(1):ngdy(Nspecm),:) = .TRUE.

    IF( imask_obstacle ) n_var_adapt(nmsk,:)                  = .TRUE.


    !--integrated variables at first time level
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:nprs,:) = .TRUE.  
    IF(imask_obstacle) n_var_interpolate(nmsk,:) = .TRUE.

    IF (adapttmp) n_var_interpolate(nton,:)                  = .TRUE.
    IF (adaptvelonly) n_var_interpolate(nvon(1):nvon(dim),:)     = .TRUE.
    IF (adaptspconly .AND. Nspec > 1) n_var_interpolate(nson(1):nson(Nspecm),:) = .TRUE.

    IF (savebuoys) n_var_interpolate(ndpx,:)    = .TRUE.
    IF (savebuoys) n_var_interpolate(nboy,:)    = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_interpolate(nmvt,:)                   = .TRUE.
    IF( saveComVort ) n_var_interpolate(ncvt(1):ncvt(3),:)        = .TRUE.
    IF( saveMagVel  ) n_var_interpolate(nmvl,:)                   = .TRUE.
    IF( saveNormS   ) n_var_interpolate(nnms,:)                   = .TRUE.
    IF( saveGradY .AND. Nspec > 1 ) n_var_interpolate(ngdy(1):ngdy(Nspecm),:)  = .TRUE.
    IF( imask_obstacle    ) n_var_interpolate(nmsk,:)    = .TRUE.
    IF( saveUtil    ) n_var_interpolate(nUtil,:)    = .TRUE.

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:nprs) = .TRUE. ! save all for restarting code

    IF (adapttmp) n_var_save(nton) = .TRUE.
    IF (savebuoys) n_var_save(ndpx)    = .TRUE.
    IF (savebuoys) n_var_save(nboy)    = .TRUE.
    IF (savepardom)  n_var_save(ndom)  = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_save(nmvt)     = .TRUE.
    IF( saveComVort ) n_var_save(ncvt(1):ncvt(3))  = .TRUE.
    IF( saveMagVel  ) n_var_save(nmvl)     = .TRUE.
    IF( saveNormS   ) n_var_save(nnms)     = .TRUE.
    IF( saveGradY .AND. Nspec > 1) n_var_save(ngdy(1):ngdy(Nspecm)) = .TRUE.
    IF( imask_obstacle    ) n_var_save(nmsk)    = .TRUE.
    IF( saveUtil    ) n_var_save(nUtil)    = .TRUE.

    n_var_req_restart = n_var_save !does not require hyperbolic module viscosity for restart
    


    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array if we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr
    IF(adaptvel .NE. 0 )  scaleCoeff(nvel(1:dim)) = VelScale
    IF(adaptMagVort .NE. 0 )  scaleCoeff(nmvt) = MagVortScale
    IF(adaptNormS .NE. 0 )  scaleCoeff(nnms) = NormSScale
   
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(nden) = .TRUE.
       n_var_hyper(nvel(1:dim)) = .TRUE.
       n_var_hyper(neng) = .TRUE.
       IF ( adaptMagVort .NE. 0) n_var_hyper(nmvt) = .TRUE.
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(nden) = .TRUE.
!       n_var_hyper_active(neng) = .TRUE.
       n_var_hyper_active = .TRUE.

    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 

       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF

    !Use variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    CALL user_setup_pde__VT

   IF(compressible_SCALES)  CALL SGS_compressible_setup (1)

  END SUBROUTINE  user_setup_pde


  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u          - array to fill in the exact solution
  ! nlocal       - number of active wavelets   
  ! ne_local        - total number of equations
  ! t          - time of current time step 
  ! l_n_var_exact_soln_index - index into the elements of u for which we need to 
  !                            find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE penalization
    USE parallel 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, ie, ii, k, idim
    INTEGER :: b_parameter, nwlt_total
    REAL (pr) :: momentum_thickness
    REAL (pr) :: tmp1, tmp2 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: cv_loc
    REAL (pr) :: domain_length 

    REAL (pr), PARAMETER :: PI = 3.14159265358979323846

  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
  ELSE IF (IC_restart_mode .EQ. 0) THEN

     momentum_thickness = 1.0_pr

     !Set Density
     u(:,nden)              = 1.0_pr + (mixingLayerDenRatio-1.0_pr)/(mixingLayerDenRatio+1.0_pr)*TANH( x(:,2) / ( 2.0_pr * momentum_thickness ) )

     !Set Background Momentum
     DO i=1,dim
        u(:,nvel(i)) = 0.0_pr
     END DO
     
     ! ***********  Roussel  ****************
     !domain_length = xyzlimits(2,1) - xyzlimits(1,1)
     !u(:,nvel(1)) = 0.5_pr * COS(2.0_pr*PI*(x(:,1)+x(:,3))/domain_length)&
     !                   + 0.5_pr * COS(2.0_pr*PI*(x(:,1)-x(:,3))/domain_length)  
     !DO i=1,2
     !   u(:,nvel(1)) = u(:,nvel(1)) + COS(2.0_pr**(i+1)*PI*x(:,1)/ domain_length)
     !END DO
     !u(:,nvel(1)) = u(:,nvel(1))/(3.0_pr*COSH(x(:,2))**2) 
 
     ! ***********  Roussel  ****************
     ! ***********  Pantano ****************
     u(:,nvel(1))               = 0.25_pr * initial_velocity_spectra(nwlt, 32, 1 ) 
     IF( dim >= 2) u(:,nvel(2)) = 0.10_pr * initial_velocity_spectra(nwlt, 40, 1, 8794 ) 
     IF( dim >= 3 )u(:,nvel(3)) = 0.10_pr * initial_velocity_spectra(nwlt, 40, 1, 94453 ) 

      !!Enforce locality
     DO idim = 1,dim
        !u(:,nvel(idim)) = u(:,nvel(idim)) / ( COSH( x(:,2) )**2 )
        u(:,nvel(idim)) = u(:,nvel(idim)) * EXP( -ABS(x(:,2) ) )
     END DO
     ! ***********  Pantano ****************

     ! Add noise at centerline
     CALL add_smooth_noise( u(:,nvel(1)), nwlt, 1000, 0.1_pr, 354, DEFINE_Y=0.0_pr  )
     IF( dim >=2 )CALL add_smooth_noise( u(:,nvel(2)), nwlt, 1000, 0.1_pr, 34243, DEFINE_Y=0.0_pr  )
     IF( dim >=3 )CALL add_smooth_noise( u(:,nvel(3)), nwlt, 1000, 0.1_pr, 4990, DEFINE_Y=0.0_pr  )

     ! Profile
     u(:,nvel(1)) = u(:,nvel(1)) + TANH( x(:,2) / ( 2.0_pr * momentum_thickness ) )

     ! Velocity to momentum
     DO idim = 1,dim
        u(:,nvel(idim)) = u(:,nden)*u(:,nvel(idim))
     END DO

     !Set Energy with normalized temperature (given by 1/nden profile, since both are normalized to one: YEILDS CONSTANT PRESSURE)
     u(:,neng)              = 0.5_pr*(u(:,nvel(1))**2.0_pr+u(:,nvel(2))**2.0_pr+u(:,nvel(3))**2.0_pr)/u(:,nden) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/u(:,nden)
     IF (Nspec>1) u(:,nspc(1)) = 0.0_pr

     DO i = 1,dim + 2
        tmp1 = MINVAL(u(:,i))
        tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF(par_rank .EQ. 0) PRINT *, 'Initialize var', i, tmp1,tmp2

     END DO

  END IF


  IF(ALLOCATED(bndvals)) DEALLOCATE(bndvals)
  ALLOCATE(bndvals(ne_local,dim*2))  !integrated variables,number of boundaries

  bndvals(:,:)                  =  0.0_pr 
  bndvals(nden,3)               =  1.0_pr - (mixingLayerDenRatio-1.0_pr)/(mixingLayerDenRatio+1.0_pr)
  bndvals(nden,4)               =  1.0_pr + (mixingLayerDenRatio-1.0_pr)/(mixingLayerDenRatio+1.0_pr)
  bndvals(nvel(1):nvel(dim),:)  =  0.0_pr
  bndvals(nvel(1),3)            = -1.0_pr !min
  bndvals(nvel(1),4)            =  1.0_pr !max
  bndvals(neng,3)               =  0.5_pr*SUM(bndvals(nvel(1):nvel(dim),3)**2.0_pr,DIM=1) + bndvals(nden,3)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/bndvals(nden,3) 
  bndvals(neng,4)               =  0.5_pr*SUM(bndvals(nvel(1):nvel(dim),4)**2.0_pr,DIM=1) + bndvals(nden,4)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/bndvals(nden,4)  

  
  IF(ALLOCATED(bnd_var_mask)) DEALLOCATE(bnd_var_mask)
  ALLOCATE(bnd_var_mask(ne_local))   !which variables to apply Freund bufferzone to (often exclude lagrangian averaged variables(explicit integration))
  bnd_var_mask = .TRUE.

  !variable thresholding
  IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
       CALL user_initial_conditions__VT(u, nlocal, ne_local)!, t_local, scl, scl_fltwt, iter)
  

  nwlt_total = nwlt
  CALL parallel_global_sum(INTEGER=nwlt_total) 
  IF (par_rank .EQ. 0) THEN
        PRINT *, '********************************************'
        PRINT *, '* j_lev = ',j_lev,        '  *' 
        PRINT *, '* nwlt  = ', nwlt_total,  '  *' 
        PRINT *, '********************************************'
  END IF

 
END SUBROUTINE user_initial_conditions

SUBROUTINE dpdx (pderiv,nlocal,Yloc,meth,myjl,split)
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pderiv
    REAL (pr), DIMENSION (nlocal,MAX(Nspecm,1)), INTENT(IN) :: Yloc
    INTEGER, INTENT(IN) :: meth, myjl
    LOGICAL, INTENT(IN) :: split
    INTEGER :: i
    REAL (pr), DIMENSION (nlocal,dim) :: du
    REAL (pr), DIMENSION (nlocal,dim) :: d2u



    IF (split) THEN 
       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, MOD(meth,2)+BIASING_BACKWARD, 10, 1, 1, 1)
       d2u(:,1) = du(:,1)
       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, MOD(meth,2)+BIASING_FORWARD , 10, 1, 1, 1)
       IF (stepsplit) THEN
          d2u(:,2) = 1.0_pr
          d2u(:,2) = (SIGN(d2u(:,2), Yloc(:,1) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u(:,2) = (1.0_pr - SUM(Yloc(:,1:Nspecm),DIM=2))/MW_in(Nspec)  !Y_Nspec/W_Nspec
          DO i=1,Nspecm
             d2u(:,2) = d2u(:,2) + Yloc(:,i)/MW_in(i)  !Y_l/W_l
          END DO
          d2u(:,2) = Yloc(:,1)/MW_in(1)/d2u(:,2)  !X_1
          d2u(:,2) = (d2u(:,2)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       d2u(:,2) = MIN(1.0_pr,MAX(0.0_pr,d2u(:,2)))
       pderiv(:) = d2u(:,2)*d2u(:,1) + (1.0_pr - d2u(:,2))*du(:,1)
    ELSE
       CALL c_diff_fast(pderiv(:), du(:,:), d2u(:,:), myjl, nlocal, meth, 10, 1, 1, 1)
       pderiv(:) = du(:,1)
    END IF
  END SUBROUTINE dpdx

  SUBROUTINE dpdx_diag (pd_diag,nlocal,Yloc,meth,myjl,split)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: pd_diag
    REAL (pr), DIMENSION (nlocal,MAX(Nspecm,1)), INTENT(IN) :: Yloc
    INTEGER, INTENT(IN) :: meth, myjl
    LOGICAL, INTENT(IN) :: split
    INTEGER :: i
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    IF (split) THEN 
       CALL c_diff_diag(du_diag, d2u_diag, myjl, nlocal, MOD(meth,2)+BIASING_BACKWARD, MOD(meth,2)+BIASING_FORWARD, 10) 
       pd_diag(:) = du_diag(:,1)
       CALL c_diff_diag(du_diag, d2u_diag, myjl, nlocal, MOD(meth,2)+BIASING_FORWARD, MOD(meth,2)+BIASING_BACKWARD, 10)   
       IF (stepsplit) THEN
          d2u_diag(:,2) = 1.0_pr
          d2u_diag(:,2) = (SIGN(d2u_diag(:,2), Yloc(:,1) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u_diag(:,2) = (1.0_pr - SUM(Yloc(:,1:Nspecm),DIM=2))/MW_in(Nspec)
          DO i=1,Nspecm
             d2u_diag(:,2) = d2u_diag(:,2) + Yloc(:,i)/MW_in(i)
          END DO
          d2u_diag(:,2)=Yloc(:,1)/MW_in(1)/d2u_diag(:,2)  !X
          d2u_diag(:,2)=(d2u_diag(:,2)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       d2u_diag(:,2) = MIN(1.0_pr,MAX(0.0_pr,d2u_diag(:,2)))
       pd_diag(:) = d2u_diag(:,2)*pd_diag(:) + (1.0_pr - d2u_diag(:,2))*du_diag(:,1)
    ELSE
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 2*methpd+meth, 2*methpd+meth, 10)   !dp/dx done using methpd 
       pd_diag(:) = du_diag(:,1)
    END IF
  END SUBROUTINE dpdx_diag


  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal      - number of active points
  ! ne_local       - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! xO
  ! y0
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   
    INTEGER :: lowvar, highvar
 
    !shift markers for BC implementation
    !denshift  = nlocal*(nden-1)
    !DO i = 1,dim
    !   velshift(i) = nlocal*(nvel(i)-1)
    !END DO
    !eshift    = nlocal*(neng-1)


    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF


    !BC for both 2D and 3D cases

    !!if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    !DO ie = 1, ne_local
    !   shift = nlocal*(ie-1)
    !   !--Go through all Boundary points that are specified
    !   i_p_face(0) = 1
    !   DO i=1,dim
    !      i_p_face(i) = i_p_face(i-1)*3
    !   END DO
    !   DO face_type = 0, 3**dim - 1
    !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !         CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            IF( ABS(face(2)) == 1  ) THEN  !Left and Right - Full
    !               Lu(shift+iloc(1:nloc)) = du( ie, iloc(1:nloc), 2 )!Neumann
    !               IF( ie == nvel(2) ) THEN  ! No-penetration condition on normal velocity
    !                  Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
    !               END IF
    !            END IF
    !         END IF
    !      END IF
    !   END DO
    !END DO

    !variable thresholding if Evolution eps is used, penalization generally uses interpolation
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC (Lu, u, du, nlocal, ne_local, jlev, meth)

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    !denshift = nlocal*(nden-1)


    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF

    !if Neuman BC are used, need to call 
    !CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

    !DO ie = 1, ne_local
    !   shift = nlocal*(ie-1)
    !   !--Go through all Boundary points that are specified
    !   i_p_face(0) = 1
    !   DO i=1,dim
    !      i_p_face(i) = i_p_face(i-1)*3
    !   END DO
    !   DO face_type = 0, 3**dim - 1
    !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !         CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            IF( ABS(face(2)) == 1  ) THEN 
    !               IF( ABS(face(2)) == 1  ) THEN  !Left and Right - Full
    !                  Lu_diag(shift+iloc(1:nloc)) = du_diag( iloc(1:nloc), 2 )!Neumann
    !                  IF( ie == nvel(2) ) THEN  ! No-penetration condition on normal velocity
    !                     Lu_diag(shift+iloc(1:nloc)) = 1.0_pr 
    !                  END IF
    !               END IF
    !            END IF
    !         END IF
    !      END IF
    !   END DO
    !END DO

    !varibale thresholding for evolution eps
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC_diag (Lu_diag, du_diag, nlocal, ne_local, jlev, meth) 
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift, denshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  
    REAL (pr) :: p_bc
    INTEGER :: lowvar, highvar

    !p_bc = 1.0_pr  !pressure defined for outflow boundary conditions

    !denshift=nlocal*(nden-1)

    

    !DO ie = 1, ne_local
    !   shift = nlocal*(ie-1)
    !   !--Go through all Boundary points that are specified
    !   i_p_face(0) = 1
    !   DO i=1,dim
    !      i_p_face(i) = i_p_face(i-1)*3
    !   END DO
    !   DO face_type = 0, 3**dim - 1
    !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !         CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            IF( ABS(face(2)) == 1  ) THEN              
    !               rhs(shift+iloc(1:nloc)) = 0.0_pr 
    !               IF( ie == nvel(2) ) THEN  ! No-penetration condition on normal velocity
    !                  rhs(shift+iloc(1:nloc)) = 0.0_pr 
    !               END IF
    !            END IF
    !         END IF
    !      END IF
    !   END DO
    !END DO

    !variable thresholding for evolution eps
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !     CALL VT_algebraic_BC_rhs(rhs, ne_local, nlocal, jlev) 

  END SUBROUTINE user_algebraic_BC_rhs
  
  SUBROUTINE user_bufferfunc_eric (bigU, mynloc)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc,2*dim), INTENT(INOUT) :: bigU

    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU2
    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr) :: slope, offset
    REAL (pr) :: delta_Jmx 
    REAL (pr) :: penal_obs 

!    penal_obs = 0.0_pr 
!    IF(imask_obstacle) penal_obs = 1.0_pr    !ERIC: ? 
    bigU(:,:)=0.0_pr
    bigU2(:,:)=0.0_pr
    delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
!Establish buffer functions for each direction - boundary order for bigU: xmin, xmax, ymin, ymax, zmin, zmax

    !slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(buff_thick) !same algorithm as for volume penalization
    DO j = 1,dim
       IF(ABS(buff_thick(2*j-1)) .LE. delta_Jmx/2.0_pr ) THEN 
          bigU(:,2*j-1) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j-1)) 
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j-1) = MAX(0.5_pr - 10.0_pr**-1.85_pr - 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(1,j) + offset) )) , 0.0_pr )
       END IF        

       IF(ABS(buff_thick(2*j)) .LE. delta_Jmx/2.0_pr )  THEN 
          bigU(:,2*j) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j))  
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j) = MAX(0.5_pr - 10.0_pr**-1.85_pr + 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(2,j) - offset) )) , 0.0_pr )
       END IF
    END DO


  END SUBROUTINE user_bufferfunc_eric 
  SUBROUTINE user_convectzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE

    !SUBROUTINE only for single species flow
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u  !derivatives of native variables
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    !REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

     mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
     mymeth_backward = mymeth + BIASING_BACKWARD
     mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
    CALL user_bufferfunc_eric(bigU, mynloc)


    IF(diffBC) THEN  
        buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
        DO i=1,dim
           vTemp(1:mynloc,i) = buffzone(1:mynloc) 
        END DO
     
        CALL shift_by(vTemp, v_for, mynloc, 1)
        v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, mynloc, -1)
        v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   

          !convective zone terms
          IF(cnvtBC) THEN  !ERIC: adjust sign for upwinding inflow/outflow
             IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
                DO j = 1,dim
      !!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                   myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                        - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )  ) &
                        + bigU(:,2*j)      * 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )  )     )*buffU0
                END DO
             ELSE   !use central differencing
                DO j = 1,dim
      !!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                   myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                        - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j) 
                END DO
             END IF
          END IF
          IF(diffBC) THEN !include diffusion in Freund Zone 
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      myrhs_loc(shift+iloc(1:nloc)) = myrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*buff_visc&
                           *MAX(delta_Jmx/Ma,1.0_pr)*(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )  
                   END DO
                END IF
             END DO
          END IF
       END DO
        
  END SUBROUTINE user_convectzone_BC_rhs 

  SUBROUTINE user_convectzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


     mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
     mymeth_backward = mymeth + BIASING_BACKWARD
     mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
    CALL user_bufferfunc_eric(bigU, mynloc)
  

    IF(diffBC) THEN  
        buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       
        DO i=1,dim
           vTemp(1:mynloc,i) = buffzone(1:mynloc) 
        END DO
     
        CALL shift_by(vTemp, v_for, mynloc, 1)
        v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, mynloc, -1)
        v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF


       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   

          !convective zone terms
          IF(cnvtBC) THEN
             IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
                DO j = 1,dim
                   Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                         - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   )    &
                         + bigU(:,2*j)*  0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))-1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j)) +1.0_pr )   )  )*buffU0 
                END DO
             ELSE
                DO j = 1,dim
!!$          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                   Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                         - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j)   
                END DO
             END IF 
          END IF  

          IF(diffBC) THEN !include diffusion in Freund Zone 
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      Dmyrhs_loc(shift+iloc(1:nloc)) = Dmyrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc&
                           *MAX(delta_Jmx/Ma,1.0_pr)*(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )
                   END DO
                END IF
             END DO
          END IF
       END DO


  END SUBROUTINE user_convectzone_BC_Drhs 



  SUBROUTINE user_convectzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, du_diag_localF, du_diag_localB, d2u_diag_local
    INTEGER :: ie, i,j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

     mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
     mymeth_backward = mymeth + BIASING_BACKWARD
     mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC)) CALL c_diff_diag(du_diag_local, d2u_diag_local, myjl, mynloc, mymeth_central, mymeth, 10)
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_diag(du_diag_localF, d2u_diag_local, myjl, mynloc, mymeth_forward, mymeth_forward, 10)
       CALL c_diff_diag(du_diag_localB, d2u_diag_local, myjl, mynloc, mymeth_backward, mymeth_backward, 10)
    END IF
    CALL user_bufferfunc_eric(bigU, mynloc )

  
    IF(diffBC) THEN  
        buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
        DO i=1,dim
           vTemp(1:mynloc,i) = buffzone(1:mynloc)
        END DO
     
        CALL shift_by(vTemp, v_for, mynloc, 1)
        v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, mynloc, -1)
        v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       !convective zone terms
       IF(cnvtBC) THEN
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                   - ( - bigU(:,2*j-1)* 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   ) &
                   + bigU(:,2*j)      * 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )   )   )*buffU0
             END DO
          ELSE
             DO j = 1,dim
!!$                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du_diag_local(:,1)
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                      - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du_diag_local(:,j) 
             END DO
          END IF
       END IF
       IF(diffBC) THEN
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   Drhs_diag_local(shift+iloc(1:nloc)) = Drhs_diag_local(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc &
                        *MAX(delta_Jmx/Ma,1.0_pr)*(v_for(iloc(1:nloc),i)*du_diag_localF(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diag_localB(iloc(1:nloc),i) )
                END DO
             END IF
          END DO
       END IF
    END DO
  END SUBROUTINE user_convectzone_BC_Drhs_diag 



  FUNCTION user_chi (nlocal, t_local)
    USE parallel
    USE threedobject
    IMPLICIT NONE
    INTEGER,          INTENT (IN) :: nlocal
    REAL (pr),        INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    REAL (pr), DIMENSION (nlocal) :: dist_loc
    REAL(pr), DIMENSION(nlocal,1) :: forcing
    REAL(pr) :: smooth_coeff

    user_chi = 0.0_pr
     WHERE ( SQRT( (x(:,1)- SIGN(2.5_pr/3.0_pr,x(:,2)))**2.0_pr + (ABS(x(:,2)) - 0.7_pr )**2.0_pr) <= 0.2_pr )
        user_chi = 1.0_pr
     ELSEWHERE
        user_chi = 0.0_pr
     END WHERE

  END FUNCTION user_chi

  SUBROUTINE user_bufferzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL user_bufferfunc_eric(bigU, mynloc )

    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   
          myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*((bigU(:,2*j)+bigU(:,2*j-1))*ulc(:,ie)-bigU(:,2*j-1)*bndvals(ie,2*j-1)-bigU(:,2*j)*bndvals(ie,2*j)) 
       END DO
    END DO



  END SUBROUTINE user_bufferzone_BC_rhs 

  SUBROUTINE user_bufferzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL user_bufferfunc_eric(bigU, mynloc )

    DO j = 1,dim
       DO ie = 1,myne_loc
          shift = (ie-1)*mynloc   
          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - buffSig*(bigU(:,2*j)+bigU(:,2*j-1))*ulc(:,ie)
       END DO
    END DO

  END SUBROUTINE user_bufferzone_BC_Drhs 

  SUBROUTINE user_bufferzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL user_bufferfunc_eric(bigU, mynloc )

    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   
          Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - buffSig*(bigU(:,2*j)+bigU(:,2*j-1))
       END DO
    END DO
  END SUBROUTINE user_bufferzone_BC_Drhs_diag 
   

  SUBROUTINE internal_rhs (int_rhs,u_integrated,doBC,addingon)
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, idim, ie, shift,  tempintd, jshift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: dudum, d2udum
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: duC, d2uC,duF, d2uF,duB, d2uB,du_upwind, d2u_upwind    !forward and backwards differencing ERIC: apply to derivatives in interior domain
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: usej
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,3) :: props

    REAL (pr) , DIMENSION(ng) :: dist_loc
    REAL (pr) , DIMENSION(ng,dim) :: obs_norm
    REAL (pr) , DIMENSION(ng) :: visc_loc
    REAL (pr) :: min_h
    REAL (pr) , DIMENSION(2,ng,dim) :: bias_mask
    INTEGER :: meth_central,meth_backward,meth_forward

    REAL (pr) :: diff_max,diff_min


    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))

    int_rhs = 0.0_pr
    IF (Nspec>1) THEN
       DO l = 1,Nspecm
          v(:,dim+1+l) = u_integrated(:,nspc(l))/u_integrated(:,nden)
       END DO
    END IF
    p(:) = 1.0_pr
    IF (Nspec>1)  p(:) = (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))  !Y_Nspec
    props(:,1) = p(:)*cp_in(Nspec) !cp_Nspec
    props(:,2) = p(:)/MW_in(Nspec)/Ma**2.0_pr !R_Nspec
    DO l=1,Nspecm
       props(:,1) = props(:,1) + v(:,dim+1+l)*cp_in(l) !cp
       props(:,2) = props(:,2) + v(:,dim+1+l)/MW_in(l)/Ma**2.0_pr !R
    END DO
    p(:) = (u_integrated(:,neng)-0.5_pr*SUM(u_integrated(:,nvel(1):nvel(dim))**2,DIM=2)/u_integrated(:,nden))/(props(:,1)/props(:,2)-1.0_pr)  !pressure
    v(:,dim+1) = p(:)/props(:,2)/u_integrated(:,nden)  !Temperature

    DO i = 1, dim
       v(:,i) = u_integrated(:,nvel(i)) / u_integrated(:,nden) ! u_i
    END DO

    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    DO j = 1+doBC, dim  !iterate across dimensions
       jshift=ne*(j-1)
       F(:,nden+jshift) = F(:,nden+jshift) + u_integrated(:,nvel(j)) ! rho*u_j
       DO i = 1, dim
          F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) + u_integrated(:,nvel(i))*v(:,j) ! rho*u_i*u_j
       END DO
       F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + p(:) ! rho*u_i^2+p
       F(:,neng+jshift) = F(:,neng+jshift) + ( u_integrated(:,neng) + p(:) )*v(:,j) ! (rho*e+p)*u_j
       DO l=1,Nspecm
          F(:,nspc(l)+jshift) = F(:,nspc(l)+jshift) + v(:,dim+1+l)*u_integrated(:,nvel(j)) ! rho*Y*u_j
       END DO  
    END DO
    IF ((doBC .eq. 0) .AND. ((methpd .ne. 0) .OR. splitFBpress )) THEN  !IF doBC>0, these terms are done inside LODI subroutines,  ******problem location?
          F(:,nvel(1)) = F(:,nvel(1)) - p(:)
          F(:,neng)    = F(:,neng)    - p(:)*v(:,1)  
    END IF



    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 

       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth_central, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j

       IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
          CALL c_diff_fast(v, duB(1:dim+Nspec,:,:), d2uB(1:dim+Nspec,:,:), j_lev, ng, meth_backward, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
          CALL c_diff_fast(v, duF(1:dim+Nspec,:,:), d2uF(1:dim+Nspec,:,:), j_lev, ng, meth_forward, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
          CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code

          DO i = 1,dim
             DO j = 1,dim +Nspec
                du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
                d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
                du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) )*obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
             END DO
          END DO

          !Create biased region
!!$          DO i = 1,dim+Nspec
!!$             DO idim = 1,dim
!!$                du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$             END DO
!!$          END DO
       END IF



       p(:)=1.0_pr
       IF (Nspec>1) p(:)=p(:)-SUM(v(:,dim+2:dim+Nspec),DIM=2)
       !props(:,1)=p(:)*mu_in(Nspec)  !mu_Nspec
       props(:,1)=p(:)*mu_in(Nspec) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)  !mu_Nspec - variable viscosity
       !props(:,2)=p(:)*kk_in(Nspec)  !kk_Nspec
       props(:,2)=p(:)*kk_in(Nspec) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)   !kk_Nspec
       props(:,3)=p(:)*bD_in(Nspec)  !bD_Nspec
       IF (Nspec>1) THEN
          DO l=1,Nspecm
             props(:,1)=props(:,1)+v(:,dim+1+l)*mu_in(l) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)  !mu
             props(:,2)=props(:,2)+v(:,dim+1+l)*kk_in(l) * (1.0_pr+S1)/(v(:,dim+1) +S1)*(v(:,dim+1))**(1.5_pr)  !kk
             props(:,3)=props(:,3)+v(:,dim+1+l)*bD_in(l)  !bD
          END DO
       END IF
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       
          d2u(:,:,:) = 1.0_pr
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re  
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:) * d2u(j,:,j)  !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) )*v(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re 
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j) - props(:,2)*du(dim+1,:,j) * d2u(2,:,j)  
                                                                                  !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          IF (Nspec>1) THEN
             DO l=1,Nspecm
                F(:,neng+jshift) =  F(:,neng+jshift) - u_integrated(:,nden)*cp_in(l)*v(:,dim+1)*props(:,3)*du(dim+1+l,:,j) * d2u(2,:,j)
             END DO
             F(:,neng+jshift) =  F(:,neng+jshift) +  u_integrated(:,nden)*cp_in(Nspec)*v(:,dim+1)*props(:,3)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1) * d2u(2,:,j)
             DO l=1,Nspecm
                F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - u_integrated(:,nden)*props(:,3)*du(dim+1+l,:,j) * d2u(2,:,j)
             END DO
          END IF
       END DO
    END IF
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - u_integrated(:,nvel(j))*gr_in(Nspec*j)
      END DO
    END IF
    tempintd=ne*dim

    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth_central, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
    
    IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
       CALL c_diff_fast(F(:,1:tempintd), duB(1:tempintd,:,:), d2uB(1:tempintd,:,:), j_lev, ng, meth_backward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL c_diff_fast(F(:,1:tempintd), duF(1:tempintd,:,:), d2uF(1:tempintd,:,:), j_lev, ng, meth_forward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code
!
       DO i = 1,dim
          DO j = 1,tempintd
             du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
             d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
             du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) ) * obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
          END DO
       END DO
       
       !Create biased region
!!$       DO i = 1,tempintd
!!$          DO idim = 1,dim
!!$             du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$          END DO
!!$       END DO
    END IF
    
    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng


          !IF (obstacle == .TRUE. .AND. (i == nden .OR. i == neng)) THEN  !add brinkman term to the continuity equation
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j 
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(Nspec*j)*u_integrated(:,nden)
       END IF
    END DO
 
    
    !cv_loc = 
    IF(compressible_SCALES)CALL SGS_compressible_rhs (int_rhs, u_integrated, props(:,1), 1.0_pr/MW_in(Nspec)/Ma**2.0_pr  , (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr), 1.0_pr/Ma, MW_in(Nspec)  , meth)

  END SUBROUTINE internal_rhs

  SUBROUTINE internal_Drhs (int_Drhs, u_p, u_prev, meth,doBC,addingon)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, idim, ie, shift,  vshift, jshift, tempintd
    REAL (pr), DIMENSION (ne*(dim+Nspec),ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne*(dim+Nspec),ng,dim) :: dudum, d2udum
    REAL (pr), DIMENSION (ne*(dim+Nspec),ng,dim) :: duC, d2uC,duF, d2uF,duB, d2uB,du_upwind, d2u_upwind    !forward and backwards differencing
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,(dim+Nspec)*2) :: v_prev ! velocity components + temperature
    REAL (pr), DIMENSION (ng) :: p, p_prev
    REAL (pr), DIMENSION (ng,3) :: props, props_prev

    REAL (pr) , DIMENSION(ng) :: dist_loc
    REAL (pr) , DIMENSION(ng,dim) :: obs_norm
    REAL (pr) :: min_h
    REAL (pr) , DIMENSION(ng) :: visc_loc
    INTEGER :: meth_central,meth_backward,meth_forward
    REAL (pr) :: diff_max,diff_min
    REAL (pr) , DIMENSION(2,ng,dim) :: bias_mask


    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))




    int_Drhs = 0.0_pr
    vshift = dim+Nspec
    DO l=1,Nspecm
       v_prev(:,dim+1+l) = u_prev(:,nspc(l))/u_prev(:,nden)
       v_prev(:,vshift+dim+1+l) = u_p(:,nspc(l))/u_prev(:,nden) - u_prev(:,nspc(l))*u_p(:,nden)/u_prev(:,nden)**2
    END DO
    p_prev(:) = 1.0_pr
    p(:) = 0.0_pr
    IF (Nspec>1) p_prev(:) = (p_prev(:)-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))  !Y0_Nspec
    IF (Nspec>1) p(:)      =           -SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)  !Y'_Nspec
    props_prev(:,1) = p_prev(:)*cp_in(Nspec) !cp0_Nspec
    props_prev(:,2) = p_prev(:)/MW_in(Nspec)/Ma**2.0_pr !R0_Nspec
    props(:,1)      = p(:)*cp_in(Nspec) !cp'_Nspec
    props(:,2)      = p(:)/MW_in(Nspec)/Ma**2.0_pr !R'_Nspec
    DO l=1,Nspecm
       props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*cp_in(l) !cp0
       props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)/MW_in(l)/Ma**2.0_pr !R0
       props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*cp_in(l) !cp'
       props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)/MW_in(l)/2.0_pr !R'
    END DO
    p_prev(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden))/(props_prev(:,1)/props_prev(:,2)-1.0_pr)  !pressure
    p(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden)) * (props_prev(:,1)*props(:,2)-props(:,1)*props_prev(:,2)) / (props_prev(:,1)-props_prev(:,2))**2 + &
           (u_p(:,neng)+0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden)**2*u_p(:,nden)-SUM(u_prev(:,nvel(1):nvel(dim))*u_p(:,nvel(1):nvel(dim)),DIM=2)/u_prev(:,nden)) /  &
             (props_prev(:,1)/props_prev(:,2)-1.0_pr) 
    v_prev(:,dim+1) = p_prev(:)/props_prev(:,2)/u_prev(:,nden)  !Temperature
    v_prev(:,vshift+dim+1) = (p(:)-p_prev(:)*(props(:,2)/props_prev(:,2)+u_p(:,nden)/u_prev(:,nden)))/props_prev(:,2)/u_prev(:,nden)  !Temperature 
    
    DO i = 1, dim
       v_prev(:,i) = u_prev(:,nvel(i)) / u_prev(:,nden) ! u_i
       v_prev(:,vshift+i) = u_p(:,nvel(i))/u_prev(:,nden) - u_prev(:,nvel(i))*u_p(:,nden)/u_prev(:,nden)**2  !u_i
    END DO
 
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    DO j = 1+doBC, dim
       jshift=ne*(j-1)
       F(:,nden+jshift) = F(:,nden+jshift) + u_p(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) + u_prev(:,nvel(i))*v_prev(:,vshift+j) + u_p(:,nvel(i))*v_prev(:,j)
       END DO
       F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng+jshift) = F(:,neng+jshift) + (u_p(:,neng) + p(:))*v_prev(:,j) + (u_prev(:,neng) + p_prev(:))*v_prev(:,vshift+j)  ! ((e+p)*u_j)'
       DO l=1,Nspecm
          F(:,nspc(l)+jshift) = F(:,nspc(l)+jshift) + v_prev(:,vshift+dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u_p(:,nvel(j))
       END DO
    END DO

    IF (doBC .ne. 0) THEN  !Missing term from LODI assumps... gamma=constant
       shift = (neng-1)*ng
       props_prev(:,3)=props_prev(:,1)/props_prev(:,2)  !gamma/(gamma-1)0
       CALL c_diff_fast(props_prev(:,3), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  !d(gamma/(gamma-1))/dx
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*(v_prev(:,1)*p(:)+v_prev(:,vshift+1)*p_prev(:)) !pu*d(gamma/(gamma-1))/dx
       props(:,3)=((props(:,1)*props_prev(:,2)-props_prev(:,1)*props(:,2))/props_prev(:,2)**2) !gamma/(gamma-1)'
       CALL c_diff_fast(props(:,3), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  !d(gamma/(gamma-1))/dx
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)*v_prev(:,1)*p_prev(:) !pu*d(gamma/(gamma-1))/dx
    END IF

    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       tempintd = 2*vshift

       CALL c_diff_fast(v_prev(:,:), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth_central, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j

       IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
          CALL c_diff_fast(v_prev(:,:), duB(1:tempintd,:,:), d2uB(1:tempintd,:,:), j_lev, ng, meth_backward, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
          CALL c_diff_fast(v_prev(:,:), duF(1:tempintd,:,:), d2uF(1:tempintd,:,:), j_lev, ng, meth_forward, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
          
          CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code
          
          DO i = 1,dim
             DO j = 1,tempintd
                du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
                d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
                du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) )*obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
             END DO
          END DO
          
          !Create biased region
!!$       DO i = 1,tempintd
!!$          DO idim = 1,dim
!!$             du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$          END DO
!!$       END DO
       END IF
    
       p_prev(:) = 1.0_pr
       p(:) = 0.0_pr
       IF (Nspec>1) p_prev(:) = (p_prev(:)-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))  !Y0_Nspec
       IF (Nspec>1) p(:)      =           -SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)  !Y'_Nspec
       !props_prev(:,1) = p_prev(:)*mu_in(Nspec)  !mu0_Nspec
       props_prev(:,1) = p_prev(:)*mu_in(Nspec) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !mu_Nspec - variable viscosity
       !props_prev(:,2) = p_prev(:)*kk_in(Nspec)  !kk0_Nspec
       props_prev(:,2) = p_prev(:)*kk_in(Nspec) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !kk0_Nspec
       props_prev(:,3) = p_prev(:)*bD_in(Nspec)  !bD0_Nspec
       !props(:,1)      = p(:)*mu_in(Nspec)  !mu'_Nspec
       props(:,1)      = p_prev(:)*mu_in(Nspec) * ((1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr) !mu'_Nspec !ERIC: double check for accuracy
       !props(:,2)      = p(:)*kk_in(Nspec)  !kk'_Nspec
       props(:,2)      = p_prev(:)*kk_in(Nspec)   * ((1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr) !kk'_Nspec
       props(:,3)      = p(:)*bD_in(Nspec)  !bD'_Nspec
       DO l=1,Nspecm
          props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*mu_in(l) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !mu0
          props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)*kk_in(l) * (1.0_pr+S1)/(v_prev(:,dim+1) +S1)*(v_prev(:,dim+1))**(1.5_pr)  !kk0
          props_prev(:,3) = props_prev(:,3) + v_prev(:,dim+1+l)*bD_in(l)  !bD0
          props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*mu_in(l) * (1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr  !mu'
          props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)*kk_in(l) * (1.5_pr*(1.0_pr+S1)*v_prev(:,dim+1)**0.5_pr*v_prev(:,vshift+dim+1))/(v_prev(:,dim+1)+S1) &
        + v_prev(:,dim+1)**1.5_pr*( -(1.0_pr+S1)*v_prev(:,vshift+dim+1) )/(v_prev(:,dim+1)+S1)**2.0_pr  !kk'
          props(:,3)      = props(:,3)      + v_prev(:,vshift+dim+1+l)*bD_in(l)  !bD'
       END DO
       p(:) = du(vshift+1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(vshift+i,:,i) !du'_i/dx_i
       END DO

          d2u(:,:,:) = 1.0_pr
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) )*v_prev(:,i) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:)*v_prev(:,j) * d2u(j,:,j) - props_prev(:,2)*du(vshift+dim+1,:,j) * d2u(2,:,j)  
                                                                                             !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspecm
             F(:,neng+jshift) =  F(:,neng+jshift) - u_prev(:,nden)*cp_in(l)*v_prev(:,dim+1)*props_prev(:,3)*du(vshift+dim+1+l,:,j) * d2u(2,:,j)
          END DO
          IF (Nspec>1) F(:,neng+jshift) =  F(:,neng+jshift) +  u_prev(:,nden)*cp_in(Nspec)*v_prev(:,dim+1)*props_prev(:,3)*SUM(du(vshift+dim+2:vshift+dim+Nspec,:,j),DIM=1) * d2u(2,:,j)
          DO l=1,Nspecm
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - u_prev(:,nden)*props_prev(:,3)*du(vshift+dim+1+l,:,j) * d2u(2,:,j)
          END DO
       END DO

       p_prev(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p_prev(:) = p_prev(:) + du(i,:,i) !du0_i/dx_i
       END DO
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) ) * d2u(i,:,j)  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p_prev(:) * d2u(j,:,j) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - ( du(i,:,j)+du(j,:,i) )*(v_prev(:,i)*props(:,1)+v_prev(:,vshift+i)*props_prev(:,1)) * d2u(i,:,j)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*p_prev(:)*(v_prev(:,j)*props(:,1)+v_prev(:,vshift+j)*props_prev(:,1)) * d2u(j,:,j) - props(:,2)*du(dim+1,:,j) * d2u(2,:,j)  
                                                                                             !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspecm
             F(:,neng+jshift) =  F(:,neng+jshift) - cp_in(l)*du(dim+1+l,:,j) * &
                             ( u_p(:,nden)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,nden)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) ) * d2u(2,:,j)
          END DO
          IF (Nspec>1) F(:,neng+jshift) =  F(:,neng+jshift) +  cp_in(Nspec)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1) * &
                             ( u_p(:,nden)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,nden)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) ) * d2u(2,:,j)
          DO l=1,Nspecm
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - (u_p(:,nden)*props_prev(:,3)+u_prev(:,nden)*props(:,3))*du(dim+1+l,:,j) * d2u(2,:,j)
          END DO
       END DO
    END IF
    IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspecm
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-(v_prev(:,dim+1+l)*u_p(:,nvel(j))+v_prev(:,vshift+dim+1+l)*u_prev(:,nvel(j)))*gr_in(l+Nspec*(j-1))
         END DO
         IF (Nspec>1) THEN
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u_p(:,nvel(j))-SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)*u_prev(:,nvel(j)) )*gr_in(Nspec*j)
         ELSE
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - u_p(:,nvel(j))*gr_in(Nspec*j)
         END IF
      END DO
   END IF
    tempintd=ne*dim

    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth_central, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k

    IF (upwind_norm > 0.0_pr) THEN  !do upwinding near the edges of the obstacle
       CALL c_diff_fast(F(:,1:tempintd), duB(1:tempintd,:,:), d2uB(1:tempintd,:,:), j_lev, ng, meth_backward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL c_diff_fast(F(:,1:tempintd), duF(1:tempintd,:,:), d2uF(1:tempintd,:,:), j_lev, ng, meth_forward, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
       CALL user_dist (ng, t, DISTANCE=dist_loc, NORMAL=obs_norm)   !distance function from main code

       DO i = 1,dim
          DO j = 1,tempintd
             du_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
             d2u_upwind(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)
             du(j,:,i) = (du_upwind(j,:,i)  - du(j,:,i) )*obs_norm(:,i)*MAX(dist_loc/upwind_norm/min_h + 1.0_pr ,0.0_pr) + du(j,:,i)
          END DO
       END DO
       
       !Create biased region
!!$       DO i = 1,tempintd
!!$          DO idim = 1,dim
!!$             du(i,:,idim) = (du_upwind(i,:,idim)  - du(i,:,idim) )*obs_norm(:,idim)*MAX(dist_loc/4.0_pr/min_h + 1.0_pr ,0.0_pr) + du(i,:,idim)
!!$          END DO
!!$       END DO
    END IF    

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j  !continutiy set up
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspecm        
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_p(:,nspc(l))
          END DO
          IF (Nspec>1) THEN
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_p(:,nden)-SUM(u_p(:,nspc(1):nspc(Nspecm)),DIM=2))
          ELSE
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*u_p(:,nden)
          END IF
       END IF
    END DO
    
    IF(compressible_SCALES)    CALL SGS_compressible_Drhs (int_Drhs, u_p, u_prev, props(:,1), props_prev(:,1), &
                                     1.0_pr/MW_in(Nspec)/Ma**2.0_pr ,(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)  ,1.0_pr/Ma , MW_in(Nspec) , meth)!, du, d2u, meth)

  END SUBROUTINE internal_Drhs

  SUBROUTINE internal_Drhs_diag (int_diag,u_prev,meth,doBC,addingon)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, ll, ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag, du_diag_F, d2u_diag_F, du_diag_B, d2u_diag_B
    REAL (pr), DIMENSION (MAX(Nspec,dim),ng,dim) :: du, d2u, duB, d2uB, duF, d2uF, du_upwind, d2u_upwind
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec) :: v_prev
    REAL (pr), DIMENSION (ng, dim+1) :: T_prev  !temperature and velocity
    REAL (pr), DIMENSION (ng, dim+1) :: T_p_diag    !momentum and energy
    REAL (pr), DIMENSION (ng, dim+2) :: props_diag  !momentum and energy(x2)
    REAL (pr), DIMENSION (ng,6) :: props_prev
    REAL (pr), DIMENSION (ng) :: p_prev

    REAL (pr) , DIMENSION(ng) :: dist_loc
    REAL (pr) , DIMENSION(ng,dim) :: obs_norm
    REAL (pr) :: min_h
    INTEGER :: meth_central,meth_backward,meth_forward

    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))



    int_diag = 0.0_pr
    DO l=1,Nspecm
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y0
    END DO
    v_prev(:,Nspec)=1.0_pr
    IF (Nspec>1) v_prev(:,Nspec) = v_prev(:,Nspec)-SUM(v_prev(:,1:Nspecm),DIM=2)  !Y0_Nspec
    props_prev(:,:)=0.0_pr
    DO l=1,Nspec
       props_prev(:,1) = props_prev(:,1) + v_prev(:,l)*cp_in(l)  !cp0
       props_prev(:,2) = props_prev(:,2) + v_prev(:,l)/MW_in(l)/Ma**2.0_pr  !R0
       props_prev(:,4) = props_prev(:,1) + v_prev(:,l)*mu_in(l)  !mu0  ERIC: not set up for dynamic viscosity, not modularized
       props_prev(:,5) = props_prev(:,2) + v_prev(:,l)*kk_in(l)  !kk0
       props_prev(:,6) = props_prev(:,3) + v_prev(:,l)*bD_in(l)  !bD0
    END DO
    props_prev(:,3) = props_prev(:,1)/(props_prev(:,1)-props_prev(:,2)) !gamma0 = cp0/(cp0-R0)
   
    IF(.TRUE.) THEN !overwrite props !ERIC: correct this because energy and momentum perturbation used to calculate temperature
       p_prev(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u_prev(:,nden))/(props_prev(:,1)/props_prev(:,2)-1.0_pr)  !pressure    
       T_prev(:,1) = p_prev(:)/props_prev(:,2)/u_prev(:,nden)  !Temperature
       DO i=1,dim !momentum diag terms
          T_p_diag(:,i) =    ( u_prev(:,nvel(i))/u_prev(:,nden)) /  &
               (props_prev(:,1)/props_prev(:,2)-1.0_pr)/props_prev(:,2)/u_prev(:,nden)  
       END DO
       T_p_diag(:,dim+1) =    1.0_pr / (props_prev(:,1)/props_prev(:,2)-1.0_pr)/props_prev(:,2)/u_prev(:,nden)  !Energy diag term
       !ERIC: develop props_p coefficient for energy and momentum
       props_prev(:,4:5) = 0.0_pr
       props_diag(:,:)   = 0.0_pr
       DO l=1,Nspec
          props_prev(:,4) = props_prev(:,4) + v_prev(:,l)*mu_in(l)*(1.0_pr+S1)/(T_prev(:,1) +S1)*(T_prev(:,1))**(1.5_pr)   !mu0
          props_prev(:,5) = props_prev(:,5) + v_prev(:,l)*kk_in(l)*(1.0_pr+S1)/(T_prev(:,1) +S1)*(T_prev(:,1))**(1.5_pr)   !kk0
          !diag terms from Temperature-varying props
          DO i = 1,dim
             props_diag(:,i) = props_diag(:,i) + v_prev(:,l)*mu_in(l)* ((1.5_pr*(1.0_pr+S1)*T_prev(:,1)**0.5_pr*T_p_diag(:,i))/(T_prev(:,1)+S1) &
                  + T_prev(:,1)**1.5_pr*( -(1.0_pr+S1)*T_p_diag(:,i) )/(T_prev(:,1)+S1)**2.0_pr)  !mu', velocity
          END DO
          props_diag(:,dim+1) = props_diag(:,dim+1) + v_prev(:,l)*mu_in(l)* ((1.5_pr*(1.0_pr+S1)*T_prev(:,1)**0.5_pr*T_p_diag(:,dim+1))/(T_prev(:,1)+S1) &
               + T_prev(:,1)**1.5_pr*( -(1.0_pr+S1)*T_p_diag(:,dim+1) )/(T_prev(:,1)+S1)**2.0_pr)  !mu', energy
          props_diag(:,dim+2) = props_diag(:,dim+2) + v_prev(:,l)*kk_in(l)* ((1.5_pr*(1.0_pr+S1)*T_prev(:,1)**0.5_pr*T_p_diag(:,dim+1))/(T_prev(:,1)+S1) &
               + T_prev(:,1)**1.5_pr*( -(1.0_pr+S1)*T_p_diag(:,dim+1) )/(T_prev(:,1)+S1)**2.0_pr)  !kk', energy
       END DO
    END IF
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
    DO j = 1+doBC, dim
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = F(:,nvel(i),j) + u_prev(:,nvel(j))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + u_prev(:,nvel(j))/u_prev(:,nden)*(2.0_pr-props_prev(:,3))
       F(:,neng,j) = F(:,neng,j) + props_prev(:,3)*u_prev(:,nvel(j))/u_prev(:,nden)
       DO l=1,Nspecm
          F(:,nspc(l),j) = F(:,nspc(l),j) + u_prev(:,nvel(j))/u_prev(:,nden)
       END DO
    END DO

    IF (doBC .ne. 0) THEN  !Missing term from LODI assumps... gamma=constant
       shift = (neng-1)*ng
       CALL c_diff_fast(props_prev(:,1)/props_prev(:,2), du(1,:,:), d2u(1,:,:), j_lev, ng, meth, 10, 1, 1, 1)  !d(gamma/(gamma-1))/dx
       int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng)-du(1,:,1)*u_prev(:,nvel(1))/u_prev(:,nden)*(props_prev(:,3)-1.0_pr) !pu*d(gamma/(gamma-1))/dx
    END IF
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS .AND. NSdiag) THEN
       CALL c_diff_fast(v_prev, du(1:Nspec,:,:), d2u(1:Nspec,:,:), j_lev, ng, meth, 10, Nspec, 1, Nspec) ! dY_l/dx_j

          d2u(:,:,:) = 1.0_pr
       DO j = 1, dim
          DO l=1,Nspec
             IF (Nspec>1) F(:,neng,j) =  F(:,neng,j) - props_prev(:,6)*du(l,:,j)*cp_in(l)/(props_prev(:,1)-props_prev(:,2))*d2u(2,:,j)
          END DO 
       END DO
       DO j = 1, dim
          DO i = 1, dim
             shift=(nvel(i)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,nden)*d2u_diag(:,j) * d2u(i,:,j)
          END DO
          shift=(nvel(j)-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,nden)*d2u_diag(:,j)/3.0_pr * d2u(j,:,j)
          shift=(neng-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) + props_prev(:,5)/u_prev(:,nden)/(props_prev(:,1)-props_prev(:,2))*d2u_diag(:,j) * d2u(2,:,j)
          DO l = 1, Nspecm
             shift=(nspc(l)-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) +(props_prev(:,6)*d2u_diag(:,j)+bD_in(l)*du(l,:,j)) * d2u(2,:,j)
          END DO
       END DO
    END IF
    DO j = 1, dim
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
             int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
       END DO
    END DO

    
    IF(compressible_SCALES)    CALL SGS_compressible_Drhs_diag (int_diag, u_prev, mu_in(Nspec),1.0_pr/MW_in(Nspec)/Ma**2.0_pr ,(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)  ,1.0_pr/Ma , MW_in(Nspec) , meth )
        
  END SUBROUTINE internal_Drhs_diag

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    INTEGER, PARAMETER :: meth=1
       CALL internal_rhs(user_rhs,u_integrated,0,0)

    IF (cnvtBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, LOW_ORDER) !add artificial convection to bufferzone/obstacle
    IF (buffBC) CALL user_bufferzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    !IF (imask_obstacle .AND. vp) CALL volume_penalization_rhs (user_rhs, u_integrated, ne, ng, j_lev, LOW_ORDER)
    !IF (imask_obstacle == .TRUE.) CALL Brinkman_rhs (user_rhs, u_integrated, .FALSE., HIGH_ORDER) !add penalization ter
    IF( do_Adp_Eps_Spatial_Evol )  THEN 
       CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, meth, 11, ne, 1, ne)
       CALL user_rhs__VT (user_rhs, u_integrated, du, d2u) ! Cf: OPTIONAL
    END IF

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
!!$    USE Brinkman
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du
    REAL (pr), DIMENSION (ne,ng,dim)   :: d2u

    CALL internal_Drhs(user_Drhs,u_p,u_prev,meth,0,0)

    IF (cnvtBC) CALL user_convectzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, LOW_ORDER) !add artificial convection to bufferzone/obstacle
    IF (buffBC) CALL user_bufferzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    !IF (imask_obstacle .AND. vp) CALL volume_penalization_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, LOW_ORDER)
    !IF (imask_obstacle == .TRUE.) CALL Brinkman_Drhs (user_Drhs, u_p, u_prev, HIGH_ORDER)  !add penalization terms


    IF( do_Adp_Eps_Spatial_Evol ) THEN
       CALL c_diff_fast(u_prev, du(ne+1:2*ne,:,:), d2u, j_lev, ng, meth, 10, ne, 1, ne)
       CALL c_diff_fast(u_p,    du(1:ne,:,:)     , d2u, j_lev, ng, meth, 11, ne, 1, ne)
       CALL user_Drhs__VT (user_Drhs, u_p, u_prev, du(1:2*ne,:,:), d2u, meth)
    END IF

    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) CALL hyperbolic(u_p,ng,user_Drhs)

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
!!$    USE Brinkman
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy
    REAL (pr), DIMENSION (ng,dim)    :: du_diag, d2u_diag 
    INTEGER :: ie, shift

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

 
    CALL internal_Drhs_diag(user_Drhs_diag,u_prev,meth,0,0)

    IF (cnvtBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, LOW_ORDER)
    IF (buffBC) CALL user_bufferzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    !IF (imask_obstacle .AND. vp) CALL volume_penalization_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, LOW_ORDER)
    !IF (imask_obstacle == .TRUE.) CALL Brinkman_Drhs_diag (user_Drhs_diag, meth)  !add penalization terms
    IF( do_Adp_Eps_Spatial_Evol ) THEN
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 11) 
       CALL user_Drhs_diag__VT (user_Drhs_diag, du_dummy, du_diag, d2u_diag, meth)
    END IF
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) CALL hyperbolic_diag(user_Drhs_diag, ng)


  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 
    !no projection for compressible flow
  END SUBROUTINE user_project

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag

    INTEGER :: i,n

    REAL (pr) :: momentum_thickness, totalKE
    LOGICAL, SAVE :: write_header = .TRUE.
    LOGICAL, SAVE :: planes_flag = .FALSE.


    IF( startup_flag ) hyper_it = hyper_it + 1

    IF ( startup_flag ) THEN
      ! Calculate the avg momentum thickness
      CALL calc_momentum_thickness( u(:,nvel(1)), u(:,nden), 2.0_pr, momentum_thickness, 2, nwlt ) 
      CALL calc_total_KE( u(:,nvel(:)), u(:,nden), totalKE, nwlt ) 
    
      IF(par_rank .EQ. 0) THEN
        IF (write_header) THEN
          OPEN(UNIT=330, FILE = TRIM(res_path)//TRIM(file_gen)//'mixing'//'.stat', STATUS = 'UNKNOWN', form="FORMATTED",POSITION='append') 
          WRITE(330, ADVANCE='YES',FMT='( a )') '%'
          WRITE(330, ADVANCE='YES',FMT='( a )') '% Time     MomThick    Re_MT     TotalKE '
          write_header = .FALSE.
          CLOSE(330)
        END IF
        OPEN(UNIT=330, FILE = TRIM(res_path)//TRIM(file_gen)//'mixing'//'.stat', STATUS = 'OLD', form="FORMATTED",POSITION='append') 
        WRITE(330, ADVANCE='NO',FMT='(E20.12,a)') t, ','
        WRITE(330, ADVANCE='NO',FMT='(E20.12,a)') momentum_thickness, ','
        WRITE(330, ADVANCE='NO',FMT='(E20.12,a)') momentum_thickness * Re, ','
        WRITE(330, ADVANCE='YES',FMT='(E20.12)') totalKE
        CLOSE(330)
      
        PRINT *, 'Momentum Thickness, (Re)', momentum_thickness, momentum_thickness * Re
      END IF
    END IF

    IF(compressible_SCALES)     CALL SGS_compressible_stats ( u ,j_mn, startup_flag)
    IF(additional_planes_active .AND. planes_flag ) CALL mixingLayer_plane_stats (u, startup_flag)
    planes_flag = .TRUE.

  END SUBROUTINE user_stats

  ! Plane stats for compressible mixing layer case:
  !   1st plane: centerline, shear normal
  !   Additional planes are spanwise normal
  SUBROUTINE mixingLayer_plane_stats (u , startup_flag)
    USE precision
!    USE fft_module
!    USE spectra_module
    USE db_tree
    USE wlt_vars
    USE vector_util_mod
    USE parallel            ! par_size
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: startup_flag
    CHARACTER (LEN=256)  :: filename


    !================= PLANE STATS ====================
    REAL (pr), DIMENSION(:,:,:),   ALLOCATABLE :: ReynoldsStress
    REAL (pr), DIMENSION(:,:,:),   ALLOCATABLE :: momMom, momHeat
    REAL (pr), DIMENSION(:,:)    , ALLOCATABLE :: momX, momKsgs, momT, momDen
    REAL (pr)                                  :: TMPij(nwlt,2*dim), tmp(nwlt)  !tmp for Sij

    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(nwlt)     :: Temperature

    INTEGER, DIMENSION(:), ALLOCATABLE :: momN, momSHIFT, dir_line
    INTEGER :: dir_homog, mom, inwlt(1)
    INTEGER :: i_plane, j_plane, i_line, proc
    INTEGER :: i, idim, step, ixyz(1:dim), ixyz_plane(1:dim)
    LOGICAL , SAVE :: start = .TRUE.
    !==============================================
    INTEGER :: num_points
    !USER may define additional statistics output here.

    ! Mixing Layer specifics
    REAL (pr) :: momentumThickness
    INTEGER :: nwltPlane
    REAL (pr) :: xtmp, ytmp, ztmp, tmp1, tmp2, tmp3
    INTEGER, DIMENSION(1:3) :: targetPoint

    ! Sanity check for this test case

    !--Calculate statistics on the additional planes
    IF (additional_planes_active .AND. n_additional_planes .GT. 0) THEN    !conditional for calculating stats, change for channel flow, 
       IF (par_rank.EQ.0) WRITE(*,'("STATISTICS ON THE ADDITIONAL PLANES")')

       j_plane = MIN(j_additional_planes,j_lev)
       step = MAX(1,2**(j_lev-j_plane))

       !Variables to calculate/average on extra planes
       ! number of points in line
       num_points =  MAXVAL(nxyz(:)/step+1-prd(:))
       ALLOCATE(  ReynoldsStress(num_points,1:dim*2,n_additional_planes)) !<rho*u_i*u_i>
       ALLOCATE(  momDen(num_points,n_additional_planes))
       ALLOCATE(  momMom(num_points,1:dim,n_additional_planes))
       ALLOCATE(  momHeat(num_points,1:dim,n_additional_planes))
       ALLOCATE(  momT(num_points,n_additional_planes))
       ALLOCATE(  momKsgs(num_points,n_additional_planes))
       ALLOCATE(  momN(n_additional_planes),momSHIFT(n_additional_planes),dir_line(n_additional_planes))
       ALLOCATE(  momX(num_points,n_additional_planes))

       ReynoldsStress    = 0.0_pr
       momDen  = 0.0_pr
       momMom  = 0.0_pr
       momHeat = 0.0_pr
       momT    = 0.0_pr
       momKsgs = 0.0_pr
       momX    = 0.0_pr        

       Temperature = (u(:,neng) - 0.5_pr*SUM(u(:,nvel(1:dim))**2.0_pr,DIM=2)/u(:,nden) )/(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/u(:,nden)

       DO i_plane = 1,n_additional_planes
       
         ! find periodic direction
         IF(SUM(prd) - prd( dir_planes(i_plane) ) .NE. 1) THEN
            IF(par_rank .EQ. 0 ) THEN
                PRINT *, 'Wrong periodicity for additional planes, skipping plane', i_plane
            END IF
         END IF


         HOMOG_LOOP: DO idim=1,dim
            IF( idim .NE. dir_planes(i_plane) ) THEN
               IF(prd(idim) == 1) THEN
                  dir_homog = idim
                  EXIT HOMOG_LOOP
               END IF
            END IF
         END DO HOMOG_LOOP

 !         IF(prd(dir_planes(i_plane)) /= 1) THEN  !plane periodic in one direction
             DO idim=1,dim
                IF(idim /= dir_homog .AND. idim /= dir_planes(i_plane)) dir_line(i_plane)=idim  !non-periodic direction of a line that lies in the plane (line of desired profile)
             END DO
             i=0
             DO WHILE (xx(i*STEP,dir_line(i_plane)) <= xyzzone(1,dir_line(i_plane)) .AND. xx(i*STEP,dir_line(i_plane)) < xyzlimits(2,dir_line(i_plane)) )
                i=i+1
             END DO
             momSHIFT(i_plane)=i-1
             i=nxyz(dir_line(i_plane))/STEP
             DO WHILE (xx(i*STEP,dir_line(i_plane)) >= xyzzone(2,dir_line(i_plane)) .AND. xx(i*STEP,dir_line(i_plane)) > xyzlimits(1,dir_line(i_plane)) )
                i=i-1
             END DO
             momN(i_plane)=i-momSHIFT(i_plane)
             DO i=1,momN(i_plane)
                momX(i,i_plane) = xx((momSHIFT(i_plane)+i)*STEP,dir_line(i_plane))
             END DO

             DO idim = 1, dim
                ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_planes(idim,i_plane)), DIM = 1  ) - 1 )*step
             END DO
             !---------- go through all points on the plane for  j <= j_plane ------------------
             !-------------------- calculate and write statistics ------------------------------
             ixyz(dir_planes(i_plane)) = ixyz_plane(dir_planes(i_plane))
             DO i_line = 1 ,momN(i_plane)
                ixyz(dir_line(i_plane)) = (momSHIFT(i_plane)+i_line)*STEP
                DO i=0,nxyz(dir_homog)-prd(dir_homog),STEP
                   ixyz(dir_homog) = i
                   CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
                   IF (proc.EQ.par_rank) THEN
                      CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)
                      DO idim=1,dim ! diagonal terms
                        ReynoldsStress(i_line,idim,i_plane) = ReynoldsStress(i_line,idim,i_plane) + u(inwlt(1),nvel(idim)) * u(inwlt(1),nvel(idim))/u(inwlt(1),nden) 
                      END DO
                      ReynoldsStress(i_line,4,i_plane) = ReynoldsStress(i_line,4,i_plane) + u(inwlt(1),nvel(1)) * u(inwlt(1),nvel(2))/u(inwlt(1),nden) 
                      ReynoldsStress(i_line,5,i_plane) = ReynoldsStress(i_line,4,i_plane) + u(inwlt(1),nvel(1)) * u(inwlt(1),nvel(3))/u(inwlt(1),nden) 
                      ReynoldsStress(i_line,6,i_plane) = ReynoldsStress(i_line,4,i_plane) + u(inwlt(1),nvel(2)) * u(inwlt(1),nvel(3))/u(inwlt(1),nden) 
                      DO idim=1,dim
                         momMom(i_line,idim,i_plane) = momMom(i_line,idim,i_plane) +  u(inwlt(1),nvel(idim)) ! <rho*u> 
                         momHeat(i_line,idim,i_plane) = momHeat(i_line,idim,i_plane) +  u(inwlt(1),nvel(idim))*Temperature(inwlt(1)) !<rho*u*T>
                      END DO
                      !this can only be used in a compressible SCALES context, commented out until module developed
                      momKsgs(i_line,i_plane) = momKsgs(i_line,i_plane) + u(inwlt(1),n_var_K)/u(inwlt(1),nden)
                      momT(i_line,i_plane) = momT(i_line,i_plane) + u(inwlt(1),nden)*Temperature(inwlt(1))
                      momDen(i_line,i_plane) = momDen(i_line,i_plane) + u(inwlt(1),nden)
                   END IF
                END DO
             END DO

             DO  i = 1,momN(i_plane)
                DO idim=1,6
                  CALL parallel_global_sum( REAL = ReynoldsStress(i,idim,i_plane ) )
                END DO
                DO idim=1,dim
                  CALL parallel_global_sum( REAL = momMom(i,idim,i_plane) )
                  CALL parallel_global_sum( REAL = momHeat(i,idim,i_plane)) 
                END DO
                CALL parallel_global_sum( REAL = momT(i,i_plane)  )
                CALL parallel_global_sum( REAL = momDen(i,i_plane)  )
                CALL parallel_global_sum( REAL = momKsgs(i,i_plane)  )
             END DO
             momMom  = momMom/(nxyz(dir_homog+1-prd(dir_homog)))*STEP
             momHeat = momHeat/(nxyz(dir_homog+1-prd(dir_homog)))*STEP
             momT    = momT/(nxyz(dir_homog+1-prd(dir_homog)))*STEP
             momDen  = momDen/(nxyz(dir_homog+1-prd(dir_homog)))*STEP
             momKsgs = momKsgs/(nxyz(dir_homog+1-prd(dir_homog)))*STEP

             IF (par_rank.EQ.0)  THEN
                ! ------  Additional statistic computation --------- !
                ! Calculate the momentum thickness, assuming that refrence velocity is 0.5 * delta U (one half that used by Pantano 2002 )
                momentumThickness = 0.0_pr
                momentumThickness = SUM( momDen(1:momN(i_plane),i_plane )/4.0_pr &
                       * ( 1.0_pr - momMom(1:momN(i_plane),1,i_plane ) / momDen(1:momN(i_plane),i_plane ) ) &
                       * ( 1.0_pr + momMom(1:momN(i_plane),1,i_plane ) / momDen(1:momN(i_plane),i_plane ) ) &
                       * ABS( momX(2,i_plane) - momX(1,i_plane ) )  )


                WRITE(*,'("i_plane=",I4," dir_line=",I2)') i_plane, dir_line(i_plane)
                !---------- write output file for time-average ------------------
                !OPEN (UNIT_USER_STATZ, FILE = file_name_user_statz, FORM='formatted', STATUS='old', POSITION='append')
                OPEN(UNIT=335, FILE = TRIM(res_path)//TRIM(file_gen)//'planeavg'//'.stat', STATUS = 'UNKNOWN', form="FORMATTED",POSITION='append') 
                 WRITE(335,ADVANCE='YES', FMT='( a )' ) '%Time         Number      Plane      MomThick'
                 WRITE(335,'(E20.12,A,2X,I6,A,2X,I6,A,2X,E20.12)') t,',', momN(i_plane),',', i_plane,',', momentumThickness
                 WRITE(335,ADVANCE='YES', FMT='( a )' ) &
!                   '%Abscissa      u             u^2           v            v^2            w            w^2            S12          Ksgs        uv'
                   '%Abscissa,        <uu>,             <vv>,        <ww>,            <uv>,            <uw>,              <vw>,             Den,         rho* T,           rho*u*T,          rho*v*T,          rho*w*T,          rho*u,          rho*v,          rho*w,          <rho*Ksgs>,'
                 DO  i = 1,momN(i_plane)
!                  WRITE(UNIT_USER_STATZ,'(10(E12.5,2X))') momX(i,i_plane),momU(i,1:2,1:dim,i_plane),momS12(i,i_plane),momKsgs(i,i_plane),momUV(i,i_plane)
!                  WRITE(335,'(16(E15.5,2X))') momX(i,i_plane),ReynoldsStress(i,1:dim*2,i_plane),momDen(i,i_plane),momT(i,i_plane),momHeat(i,1:dim,i_plane),momMom(i,1:dim,i_plane), momKsgs(i,i_plane)
                  ! Write CSV file
                  WRITE(335,ADVANCE='NO',FMT='(2X,E15.5,A)') momX(i,i_plane), ','
                  DO idim = 1,dim*2
                     WRITE(335,ADVANCE='NO',FMT='(2X,E15.5,A)') ReynoldsStress(i,idim,i_plane), ','
                  END DO
                  WRITE(335,ADVANCE='NO',FMT='(2X,E15.5,A)') momDen(i,i_plane), ','
                  WRITE(335,ADVANCE='NO',FMT='(2X,E15.5,A)') momT(i,i_plane), ','
                  DO idim = 1,dim
                     WRITE(335,ADVANCE='NO',FMT='(2X,E15.5,A)') momHeat(i,idim,i_plane), ','
                  END DO
                  DO idim = 1,dim
                     WRITE(335,ADVANCE='NO',FMT='(2X,E15.5,A)') momMom(i,idim,i_plane), ','
                  END DO
                  WRITE(335,ADVANCE='YES',FMT='(2X,E15.5)') momKsgs(i,i_plane)
                 END DO
                CLOSE (335)
             END IF

          !END IF

       END DO

    END IF



  END SUBROUTINE mixingLayer_plane_stats



  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
    !
    ! There is no obstacle in flow
    !

  END SUBROUTINE user_cal_force

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    INTEGER :: myiter
    LOGICAL :: checkit 

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')
    call input_real ('S1',S1,'stop',' S1: Sutherland Constant S_1/T_0 (variable viscosity)')
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    call input_integer ('methpd',methpd,'stop','  methpd: meth for taking pressure derivative in time')
    call input_integer ('BCver',BCver,'stop','  BCver: version for BC')
    call input_integer ('ICver',ICver,'stop','  ICver: version for IC')

    call input_logical ('BC_perturb',BC_perturb,'stop', 'Boundary perturbation to aid transition')
    call input_logical ('IC_blasius',IC_blasius,'stop', 'pseudo-blasius BL IC')
    call input_logical ('perturb_forcing',perturb_forcing,'stop', 'volume forcing at unstable frequency')

    call input_real ('mixingLayerDenRatio',mixingLayerDenRatio,'stop',' mixingLayerDenRation: density ratio in initial conditions')
    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    filter_field = .FALSE.
    call input_logical ('filter_field',filter_field,'default', 'filter_field: pre_process stabilization of field by applying lowpass filter once')

    Nspec=MAX(Nspec,1)
  
    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(pureX(1:Nspec), pureY(1:Nspec), pureR(1:Nspec), pureg(1:Nspec), puregamma(1:Nspec), YR(1:Nspec))

    call input_real ('At',At,'stop',' At: Atwood Number')
    call input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    call input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    call input_real ('buffU0',buffU0,'stop', 'buffU0: scale for convect BC')
    buffU0 = buffU0/Ma
    call input_real ('buffSig',buffSig,'stop', 'buffSig: scale for buff BC')
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')

    IF(ALLOCATED(buff_thick)) DEALLOCATE(buff_thick)
    ALLOCATE(buff_thick(2*dim))
    call input_real_vector ('buff_thick',buff_thick(1:2*dim),2*dim,'stop',' buff_thick: thickness of freund buffer region')

    call input_real ('tempscl',tempscl,'stop', 'tempscl: scale for temperature, set < 0 for default')
    call input_real ('specscl',specscl,'stop', 'specscl: scale for species, set < 0 for default')
    call input_real ('mydt_orig',mydt_orig,'stop', 'mydt_orig: max dt for time integration... dt is only initial dt, set <0 to use dt')

    call input_logical ('GRAV',GRAV,'stop', 'GRAV: T to include body force terms, F to ingore them')
    call input_logical ('NS',NS,'stop', 'NS: T to include viscous terms (full Navier-Stokes), F for Euler Eqs')

    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')

    call input_logical ('adaptAt',adaptAt,'stop', 'adaptAt: T to modify At to get effectivie At = input At due to peakchange')
    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')
    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')
    upwind_cnvtBC = .FALSE.
    IF(cnvtBC) call input_logical ('upwind_cnvtBC',upwind_cnvtBC,'stop', 'upwind_cnvtBC: T to use upwind differencing for convection zone BCs (Freund), F to use central')
    diffBC = .FALSE.
    IF(buffBC .OR. cnvtBC) call input_logical ('diffBC',diffBC,'stop', 'diffBC: T to use diffusive zone damping BCs, F to use algebraic BCs')
    call input_real ('buff_visc',buff_visc,'stop', 'buff_visc: coefficient for diffusion in buffer zone')
    call input_logical ('savebuoys',savebuoys,'stop', 'savebuoys: if T adds and saves dPdx and -(dPdx + rho*g)')
    call input_logical ('adaptbuoy',adaptbuoy,'stop', 'adaptbuoy: T to adapt on buoy term')
    call input_logical ('splitFBpress',splitFBpress,'stop', 'splitFBpress: to split derivs for pressure dp/dx FB/BB light/heavy')
    call input_logical ('stepsplit',stepsplit,'stop', 'stepsplit: T to do Heaviside split, F to use X')
    call input_logical ('adapttmp',adapttmp,'stop', 'adapttmp: T to adapt on temperature instead of density and pressure')
    call input_logical ('adaptvelonly',adaptvelonly,'stop', 'adaptvelonly: T to adapt on velocity instead of momentum')
    call input_logical ('adaptspconly',adaptspconly,'stop', 'adaptspconly: T to adapt on mass fraction (Y) instead of volume fraction (rhoY)')
    call input_logical ('adaptden',adaptden,'stop', 'adapt on density')
    call input_integer ('adaptvel',adaptvel,'stop', 'adapt on momentum: 0 - none, 1 - const scale, 2 - dynamic scale')
    call input_logical ('adapteng',adapteng,'stop', 'adapt on energy')
    call input_logical ('adaptspc',adaptspc,'stop', 'adapt on species')
    call input_logical ('adaptprs',adaptprs,'stop', 'adapt on pressure')

    call input_logical ('savepardom',savepardom,'stop', 'savepardom: T to save parallel domain as additional var')
    call input_logical ('convcfl',convcfl,'stop', 'convcfl: T to use convective cfl, F to use acoustic cfl')
    call input_logical ('boundY',boundY,'stop', 'boundY: T to bound Y to [0,1] in user_pre/post_process')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_integer ('adaptMagVort',adaptMagVort,'stop','adaptMagVort: Adapt on the magnitude of vorticity: 0 - none, 1 - const scale, 2 - dynamic scale')
    call input_logical ('adaptComVort',adaptComVort,'stop','adaptComVort: Adapt on the components of vorticity')
    call input_logical ('adaptMagVel',adaptMagVel,'stop','adaptMagVel: Adapt on the magnitude of velocity')
    call input_integer ('adaptNormS',adaptNormS,'stop', 'adaptNormS: Adapt on the L2 of Sij: 0 - none, 1 - const scale, 2 - dynamic scale')
    call input_logical ('adaptGradY',adaptGradY,'stop', 'adaptGradY: Adapt on |dY/dx_i*dY/dx_i|')
    call input_logical ('saveMagVort',saveMagVort,'stop', 'saveMagVort: if T adds and saves magnitude of vorticity')
    call input_logical ('saveComVort',saveComVort,'stop', 'saveComVort: if T adds and saves components of vorticity')
    call input_logical ('saveMagVel',saveMagVel,'stop','saveMagVel: if T adds and saves magnitude of velocity')
    call input_logical ('saveNormS',saveNormS,'stop', 'saveNormS: if T adds and saves magnitude of strain rate')
    call input_logical ('saveGradY',saveGradY,'stop', 'saveGradY: if T adds and saves |dY/dx_i*dY/dx_i|')
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
    IF( adaptvel .NE. 0 ) call input_real ('VelScale',VelScale,'stop', 'VelScale: scale weight for adaptation on velocity (momentum)')
    IF( adaptMagVort .NE. 0 ) call input_real ('MagVortScale',MagVortScale,'stop', 'MagVortScale: scale weight for adaptation on modulus of vorticity')
    IF( adaptNormS .NE. 0 ) call input_real ('NormSScale',NormSScale,'stop', 'NormSScale: scale weight for adaptation on modulus of strain rate')


    IF (imask_obstacle) THEN
       !Type of obstacle
       call input_logical ('brinkman_penal',brinkman_penal,'stop','Brinkman penalization to be used')
       call input_logical ('vp',vp,'stop','volume penalization to be used')
       
       !obstacle inputs for distance function
       call input_real ('xw',xw,'stop', 'wedge apex')
       call input_real ('wa',wa,'stop', 'wedge angle (degree)')
       call input_real ('xsp',xsp,'stop', 'sphere center x')
       call input_real ('ysp',ysp,'stop', 'sphere center y')
       call input_real ('rsp',rsp,'stop', 'sphere radius')
       
       call input_real ('xwall',xwall,'stop', 'wall position')
       
       ! multiple spheres parameters
       call input_integer ('Nsp',Nsp,'stop', 'Number of spheres')
       IF (.NOT. ALLOCATED(xsps)) ALLOCATE(xsps(Nsp))
       IF (.NOT. ALLOCATED(ysps)) ALLOCATE(ysps(Nsp))
       IF (.NOT. ALLOCATED(rsps)) ALLOCATE(rsps(Nsp))
       call input_real_vector ('xsps',xsps(1:Nsp),Nsp,'stop', 'sphere centers x')
       call input_real_vector ('ysps',ysps(1:Nsp),Nsp,'stop', 'sphere centers y')
       call input_real_vector ('rsps',rsps(1:Nsp),Nsp,'stop', 'spheres radii')

       smooth_dist = .FALSE. ! default value
       call input_logical ('smooth_dist',smooth_dist,'default','T smoothes distance function prior finding the normal')
    
       deltadel_loc = 1.0_pr
       call input_real ('deltadel_loc',deltadel_loc,'default', 'sets final diffusion thickness using spatial resolution (dx, dy, or dz), number of points across final thickness')


       !brinkman parameters
       call input_real ('eta_b',eta_b,'stop',' penalization parameter') !also for volume penalization
       call input_real ('eta_c',eta_c,'stop',' penalization parameter for adiabatic conditions') !also for volume penalization
       
       call input_real ('porosity',porosity,'stop',' porosity for brinkman')

       !penalization control
        call input_logical ('doCURV',doCURV,'stop', 'If true use curvature adjustment')
        call input_real ('doNORM',doNORM,'stop', 'If true add terms with normal velocity')


       !eric's support parameters
       call input_integer ('delta_pts',delta_pts,'stop', 'Number of points to transition from convection to diffusion')
       call input_integer ('IB_pts',IB_pts,'stop', 'Number of points (distance) for convection inside of the immersed boundary')
       !Nurlybek's support parameters
       call input_real ('delta_conv',delta_conv,'stop', 'transition thickness of the convective penalization zone')
       call input_real ('delta_diff',delta_diff,'stop', 'transition thickness of the diffusion penalization zone')
       call input_real ('shift_conv',shift_conv,'stop', 'thickness when convections is off')
       call input_real ('shift_diff',shift_diff,'stop', 'thickness of the diffusion is on')

       call input_real ('upwind_norm',upwind_norm,'stop', 'Normal-averaged upwind differencing thickness outside of interface.  < 0.0 to turn off')

       
       
       call input_real ('visc_factor_n',visc_factor_n,'stop','visc_factor_n: multiplier on numerical viscosity for penalization stability on neumann terms')
       call input_real ('visc_factor_d',visc_factor_d,'stop','visc_factor_d: multiplier on numerical viscosity for penalization stability on dirichlet terms')
    END IF
 
    IF (mydt_orig < 0.0_pr) mydt_orig = dt
    IF (IC_restart_mode==1) dt_original = mydt_orig

!!$    IF (buffNe) imask_obstacle=.TRUE.


    IF (Nspec<2) adaptspc=.FALSE. 
    IF (Nspec<2) adaptspconly=.FALSE. 
    IF (Nspec<2) adaptGradY=.FALSE. 
    IF (Nspec<2) saveGradY=.FALSE. 
    IF (Nspec<2) splitFBpress=.FALSE. 
    Nspecm = Nspec - 1


    IF (adaptAt) At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))


    !ALIREZA: the body force is defined here
    gr_in(:) = 0.0_pr  !g's by species, then dimension
    gr_in(1) = grav_coeff ! x-direction

!    MW_in(:) = 1.0_pr
    MW_in(:) = gamm(:)
!    MW_in(1) = 1.0_pr+At
    MW_in(1) = MW_in(1)+At
!    IF (Nspec>1) MW_in(2) = 1.0_pr-At
    IF (Nspec>1) MW_in(2) = MW_in(2)-At
    YR(:) = MW_in(:) / SUM(MW_in(:))
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)/Ma**2.0_pr
    gammR = SUM(cp_in(:)*YR(:))/(SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)/Ma**2.0_pr) )
    mu_in(:) = 1.0_pr/Re
!    kk_in(:) = 1.0_pr/Re/Pra*gammR/(gammR-1.0_pr)
    kk_in(:) = 1.0_pr/Re/Pra/(gammR-1.0_pr)/Ma**2.0_pr

    bD_in(:) = 1.0_pr/Re/Sc

    gammBC(:)=gamm(1)
    IF (Nspec>1) gammBC(2)=gamm(2)



!!$    Tconst = 1.0_pr/Ma**2
!!$    Pint = 1.0_pr/Ma**2

    Tconst = 1.0_pr
    Pint = 1.0_pr


     IF (NOT(ALLOCATED(Y0top))) ALLOCATE(Y0top(1:Nspec))
     IF (NOT(ALLOCATED(Y0bot))) ALLOCATE(Y0bot(1:Nspec))
     IF (NOT(ALLOCATED(rhoYtopBC))) ALLOCATE(rhoYtopBC(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYbotBC))) ALLOCATE(rhoYbotBC(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYtop))) ALLOCATE(rhoYtop(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYbot))) ALLOCATE(rhoYbot(1:Nspecm))

     !pi=4.0_pr*ATAN(1.0_pr)

    !variable thresholding
    CALL user_read_input__VT
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) nu = 1.0_pr/Re   ! to be used as timescale for eps_forcing

    CALL SGS_compressible_read_input

  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    USE penalization
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm,2)) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU


    REAL (pr), DIMENSION(nwlt) :: a_wall
    INTEGER :: face_type, nloc, wlt_type, k, j_df
    INTEGER :: ie, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    INTEGER, DIMENSION(nwlt)  :: iloc
    REAL (pr) :: a_total, rho_wav, rho_m, volume_total, vel_bulk
    REAL (pr), DIMENSION(2) :: tau_wall
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v
    INTEGER :: j_wall    !minimum j_level at the wall

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.

    j_wall = j_mn
    IF(additional_planes_active) j_wall = j_additional_planes

    DO i = 1,dim
       v(:,i) = u(:,nvel(i))/u(:,nden)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    CALL user_bufferfunc_eric(bigU, nwlt )
    IF(saveUtil) u(:,nutil) = SUM(bigU(:,:),DIM=2)


    d2u(1,:,2) = cp_in(Nspec) 
    d2u(1,:,1) = 1.0_pr/MW_in(Nspec)/Ma**2.0_pr 
    IF (Nspec>1) d2u(1,:,2) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspecm)),DIM=2)/u(:,nden))*cp_in(Nspec)
    IF (Nspec>1) d2u(1,:,1) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspecm)),DIM=2)/u(:,nden))/MW_in(Nspec)/Ma**2.0_pr
    DO l=1,Nspecm
        d2u(1,:,2) = d2u(1,:,2) + u(:,nspc(l))/u(:,nden)*cp_in(l) !cp
        d2u(1,:,1) = d2u(1,:,1) + u(:,nspc(l))/u(:,nden)/MW_in(l)/Ma**2.0_pr !R
    END DO

    u(:,nprs) = ( u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/(d2u(1,:,2)/d2u(1,:,1)-1.0_pr)  ! p
    IF (adapttmp) u(:,nton) = u(:,nprs)/u(:,nden)/d2u(1,:,1)
    IF (adaptvelonly) THEN
       DO i=1,dim
          u(:,nvon(i)) = u(:,nvel(i))/u(:,nden)
       END DO
    END IF
    IF (adaptspconly) THEN
       DO i=1,Nspecm
          u(:,nson(i)) = u(:,nspc(i))/u(:,nden)
       END DO
    END IF
    IF (savebuoys) THEN
       u(:,ndpx) = u(:,nprs)
       DO i=1,Nspecm
          u(:,nspc(i)) = u(:,nspc(i))/u(:,nden)
       END DO
       IF (Nspec>1) THEN
          CALL dpdx (u(:,ndpx),nwlt,u(:,nspc(1):nspc(Nspecm)),2*methpd+meth,j_lev,splitFBpress)
       ELSE
          CALL dpdx (u(:,ndpx),nwlt,u(:,1),2*methpd+meth,j_lev,.FALSE.)
       END IF
       DO i=1,Nspecm
          u(:,nspc(i)) = u(:,nspc(i))*u(:,nden)
       END DO
       DO i=1,nwlt
          mygr=gr_in(Nspec)
          IF (Nspec>1) mygr=mygr*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspecm))) /u(i,nden)   ) 
          DO j=1,Nspecm
             mygr=mygr+gr_in(j)*u(i,nspc(j))   /u(i,nden)   
          END DO
          u(i,nboy) =  u(i,ndpx) + mygr*u(i,nden)
       END DO
       IF (par_rank.EQ.0 .AND. verb_level>0) PRINT *, 'MAXABS of dp/dx+rho*g:', MAXVAL(ABS(u(:,nboy)))
    END IF
    IF( adaptMagVort .NE. 0 .OR. saveMagVort    &
            .OR. adaptComVort .OR. saveComVort  &
            .OR. adaptMagVel .OR. saveMagVel    &
            .OR. adaptNormS .NE. 0 .OR. saveNormS ) THEN
       DO i=1,dim
          du(1,:,i) = u(:,nvel(i))/u(:,nden)
       END DO
       CALL bonusvars_vel(du(1,:,1:dim))  !4extra - call it
    END IF
    IF( adaptGradY .OR. saveGradY) THEN
       DO i=1,Nspecm
          du(1,:,i) = u(:,nspc(i))/u(:,nden)
       END DO
       CALL bonusvars_spc(du(1,:,1:Nspecm))  !4extra - call it
    END IF

       IF (modczn) THEN
          IF (t>tczn) THEN
             modczn=.FALSE.
             xyzzone(1,1) = czn_min
             xyzzone(2,1) = czn_max            
            IF (par_rank.EQ.0 .AND. verb_level>0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'FINALIZING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',xyzzone(1,1),',',xyzzone(2,1),']'
             PRINT *, 'TIME: ', t
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
          END IF
       ELSE  
          IF (tfacczn>0.0_pr .AND. itfacczn>0.0_pr .AND. t>itczn) THEN
             itczn=t_end*10.0_pr
             czn_min = xyzzone(1,1)
             czn_max = xyzzone(2,1)
             xyzzone(1,1) = -Lczn
             xyzzone(2,1) =  Lczn
             cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
             tczn = MAXVAL(ABS(xyzlimits(:,1)))/cczn*tfacczn
            IF (par_rank.EQ.0 .AND. verb_level>0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'APPLYING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
             PRINT *, 'MINIMUM WAVE SPEED: ', cczn
             PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
             PRINT *, 'TIME: ', t
             PRINT *, 'STARTING TIME FOR COORD_ZONE: ', itczn
             PRINT *, 'TIME SAFETY FACTOR: ', tfacczn
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
             IF (t<tczn) THEN
                modczn = .TRUE.
             ELSE
                IF (par_rank.EQ.0) PRINT *, '!!!TOO LATE TO START COORD_ZONE: t>tczn!!!'
             END IF
          END IF  
       END IF



       IF (savepardom) u(:,ndom) = REAL(par_rank,pr)

       IF (imask_obstacle) u(:,nmsk) = penal

  END SUBROUTINE user_additional_vars

  SUBROUTINE bonusvars_vel(velvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: velvec(nwlt,dim) !velocity
    REAL (pr) :: tmp(nwlt,2*dim) !tmp for vorticity
    INTEGER :: i

    IF( adaptMagVort .NE. 0 .OR. saveMagVort    &
        .OR. adaptComVort .OR. saveComVort      &
        .OR. adaptMagVel .OR. saveMagVel        &
        .OR. adaptNormS .NE. 0 .OR. saveNormS) THEN
       tmp = 0.0_pr
       ! Calculate the magnitude vorticity
       IF( adaptMagVort .NE. 0 .OR. saveMagVort &
                .OR. adaptComVort .OR.  saveComVort ) THEN
          CALL cal_vort (velvec, tmp(:,1:3-MOD(dim,3)), nwlt)
          IF ( adaptMagVort .NE. 0 .OR. saveMagVort )  u(:,nmvt) = SQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
          IF ( adaptComVort .OR. saveComVort )  THEN
             DO i=1,3
                u(:,ncvt(4-i)) = tmp(:,4-i)
             END DO
          END IF
       END IF
       ! Calculate the magnitude of Sij (sqrt(SijSij) )
       ! s(:,1) = s_11
       ! s(:,2) = s_22
       ! s(:,3) = s_33
       ! s(:,4) = s_12
       ! s(:,5) = s_13
       ! s(:,6) = s_23
       tmp = 0.0_pr
       IF( adaptNormS .NE. 0 .OR. saveNormS) THEN
          CALL Sij( velvec ,nwlt, tmp(:,1:2*dim), u(:,nnms), .TRUE. )
       END IF
       ! Calculate the magnitude of velocity
       IF( adaptMagVel .OR. saveMagVel) THEN
          u(:,nmvl) = 0.5_pr*(SUM(velvec(:,:)**2.0_pr,DIM=2))
       END IF
    END IF
  END SUBROUTINE bonusvars_vel

  SUBROUTINE bonusvars_spc(spcvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: spcvec(nwlt,Nspecm) !species
    REAL (pr), DIMENSION(Nspecm,nwlt,dim) :: du, d2u    
    INTEGER :: i
    INTEGER, PARAMETER :: meth=1

    IF( adaptGradY .OR. saveGradY) THEN
       CALL c_diff_fast(spcvec(:,1:Nspecm), du(1:Nspecm,:,:), d2u(1:Nspecm,:,:), j_lev, nwlt,meth, 10, Nspecm, 1, Nspecm)  !dY/dx
       DO i=1,Nspecm
          u(:,ngdy(i)) = SUM(du(i,:,:)**2,DIM=2) !|dY/dx_i*dY/dx_i|
       END DO
    END IF
  END SUBROUTINE bonusvars_spc

  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.0e-12_pr
       scl   =1.0_pr
       !
       ! Calculate scl per component
       !
       mean = 0.0_pr
       IF(.TRUE.) THEN
          DO ie=1,ne_local
             IF(l_n_var_adapt(ie)) THEN
                ie_index = l_n_var_adapt_index(ie)
                IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                   tmpmax=MAXVAL ( u_loc(1:nlocal,ie_index) )
                   tmpmin=MINVAL ( u_loc(1:nlocal,ie_index) )
                   CALL parallel_global_sum(REALMAXVAL=tmpmax)
                   CALL parallel_global_sum(REALMINVAL=tmpmin)
                   mean(ie)= 0.5_pr*(tmpmax+tmpmin)
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   tmpsum=SUM( u_loc(1:nlocal,ie_index) )
                   tmpint=nlocal
                   CALL parallel_global_sum(REAL=tmpsum)
                   CALL parallel_global_sum(INTEGER=tmpint)
                   mean(ie)= tmpsum/REAL(tmpint,pr)
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   tmpsum=SUM( u_loc(1:nlocal,ie_index)*dA )
                   CALL parallel_global_sum(REAL=tmpsum)
                   mean(ie)= tmpsum/ sumdA_global 
                END IF
             END IF
          END DO
       END IF
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(ie)=SQRT(scl(ie)/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=SQRT(scl(ie)/sumdA_global)
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
        !     IF (par_rank.EQ.0) THEN
        !        WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
        !        WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
        !             ie, scl(ie), scaleCoeff(ie)
        !     END IF
          END IF
       END DO
       !
       ! take appropriate vector norm over scl(1:dim)
       IF (adaptvelonly) THEN
          IF( Scale_Meth == 1 ) THEN ! Use Linf scale
             scl(nvon(1):nvon(dim)) = MAXVAL(scl(nvon(1):nvon(dim)))
          ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
             scl(nvon(1):nvon(dim)) = SQRT(SUM(scl(nvon(1):nvon(dim))**2))
          ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
             scl(nvon(1):nvon(dim)) = SQRT(SUM(scl(nvon(1):nvon(dim))**2))
          END IF
       END IF
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          scl(nvel(1):nvel(dim)) = MAXVAL(scl(nvel(1):nvel(dim)))
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          scl(nvel(1):nvel(dim)) = SQRT(SUM(scl(nvel(1):nvel(dim))**2)) !now velocity vector length, rather than individual component
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          scl(nvel(1):nvel(dim)) = SQRT(SUM(scl(nvel(1):nvel(dim))**2)) !now velocity vector length, rather than individual component
       END IF
       !
       ! Print out new scl
       !
       ! Constant scale override ERIC: make standard for all variables with 2
       ! controls
       IF (adapttmp .AND. tempscl>floor) scl(nton)=tempscl
       IF (adapttmp .AND. adaptvelonly .AND. ABS(tempscl)<floor) scl(nton)=scl(nvon(1))
       IF (adaptspconly .AND. specscl>0.0_pr) scl(nson(1):nson(Nspecm))=specscl

       IF ( adaptvel     .EQ. 1 ) scl( nvel(1:dim) ) = 1.0_pr 
       IF ( adaptMagVort .EQ. 1 ) scl( nmvt ) = 1.0_pr
       IF ( adaptNormS   .EQ. 1 ) scl( nnms ) = 1.0_pr

       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl_old(ie) = scl(ie) !save scl for this time step
             scl(ie) = scaleCoeff(ie) * scl(ie)
             IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
                WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
             END IF
          END IF
       END DO
       
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
    INTEGER                    :: i
    REAL (pr)                  :: flor
    REAL (pr), DIMENSION(nwlt,dim) :: cfl, cfl_conv, cfl_acou
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr)                  :: min_h
    REAL (pr), DIMENSION(nwlt) :: gam, sos
    INTEGER :: l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt
    REAL (pr) :: min_w, max_w

    IF (it>0) dt_original = mydt_orig

    use_default = .FALSE.

    flor = 1e-12_pr
    cfl_out = flor

    CALL get_all_local_h (h_arr)

    gam(:) = cp_in(Nspec)
    sos(:) = 1.0_pr/MW_in(Nspec)/Ma**2.0_pr 
    IF (Nspec>1) gam(:) = (1.0_pr-SUM(ulocal(:,nspc(1):nspc(Nspecm)),DIM=2)/ulocal(:,nden))*cp_in(Nspec) !cp_Nspec
    IF (Nspec>1) sos(:) = (1.0_pr-SUM(ulocal(:,nspc(1):nspc(Nspecm)),DIM=2)/ulocal(:,nden))/MW_in(Nspec)/Ma**2.0_pr !R_Nspec
    DO l=1,Nspecm
       gam(:) = gam(:) + ulocal(:,nspc(l))/ulocal(:,nden)*cp_in(l) !cp
       sos(:) = sos(:) + ulocal(:,nspc(l))/ulocal(:,nden)/MW_in(l)/Ma**2.0_pr !R
    END DO
    gam(:) = gam(:)/(gam(:)-sos(:))
    sos(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,neng)-0.5_pr*SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden))/ulocal(:,nden))! spd of snd = sqrt(gamma p/rho)
    maxsos = MAXVAL(sos(:))
    CALL parallel_global_sum(REALMAXVAL=maxsos)


!    maxMa = MAXVAL(    SQRT(SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden)**2)/sos(:)* SQRT(gam(:))     )
    maxMa = MAXVAL(    SQRT(SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden)**2)/sos(:))

    CALL parallel_global_sum(REALMAXVAL=maxMa)

    DO i=1,dim
       cfl(:,i)      = ( ABS(ulocal(:,nvel(i))/ulocal(:,nden))+sos(:) ) * dt/h_arr(i,:)
       cfl_conv(:,i) = ( ABS(ulocal(:,nvel(i))/ulocal(:,nden))        ) * dt/h_arr(i,:)
       cfl_acou(:,i) = (                                       sos(:) ) * dt/h_arr(i,:)
    END DO
    CFLreport = MAXVAL(cfl(:,:))
    CFLconv   = MAXVAL(cfl_conv(:,:))
    CFLacou   = MAXVAL(cfl_acou(:,:))
    CALL parallel_global_sum(REALMAXVAL=CFLreport)
    CALL parallel_global_sum(REALMAXVAL=CFLconv)
    CALL parallel_global_sum(REALMAXVAL=CFLacou)
    min_h = MINVAL(h(1,1:dim)/2**(j_mx - 1))
    CALL parallel_global_sum(REALMINVAL=min_h)
    mynwlt_global = nwlt
    fullnwlt = PRODUCT(mxyz(1:dim)*2**(j_lev-1) + 1 - prd(:))
    CALL parallel_global_sum (INTEGER=mynwlt_global)
    avgnwlt = mynwlt_global/par_size 
    maxnwlt = nwlt
    minnwlt = -nwlt
    CALL parallel_global_sum(INTEGERMAXVAL=maxnwlt)
    CALL parallel_global_sum(INTEGERMAXVAL=minnwlt)
    minnwlt=-minnwlt
    MAreport = maxMa
    IF (convcfl) THEN  !use acoustic cfl for initial states when acoustics dominate
       cfl_out = MAX(cfl_out, CFLconv)
    ELSE
       cfl_out = MAX(cfl_out, CFLreport)
    END IF
    IF(time_integration_method .NE. 1 .AND. time_integration_method .NE. 2) cfl_out = MAX(cfl_out,dt/Re/(min_h**2.0_pr)) !viscous length/time scale
    !calculate current Re_tau

    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,nvel(3))/ulocal(:,nden))
       max_w = MAXVAL(ulocal(:,nvel(3))/ulocal(:,nden))
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       PRINT *, ' t = ', t 
       PRINT *, '**********************************************************'
       PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
       PRINT *, 'max Ma = ', maxMa
       PRINT *, 'CFL    = ', cfl_out
       PRINT *, 'CFLconv= ', CFLconv, 'CFLacou= ', CFLacou
       !PRINT *, 'BL pts = ', 1.0_pr/((Re)**0.5_pr*min_h)
       !PRINT *, 'Re_tau = ', Re_tau
       !PRINT *, 'it     = ', it,             '  t       = ', t
       PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt 
       !PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
       PRINT *, 'j_mx   = ', j_mx,           '  twrite  = ', twrite
       !PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
       PRINT *, 'j_lev  = ', j_lev,          '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
       !PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
       !PRINT *, 'n_all  = ', fullnwlt,       '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
       !PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
       PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
       PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
       IF(dim .EQ.3)PRINT *, 'min/max w = ',min_w, max_w
       PRINT *, '**********************************************************'
       
    END IF
    maxMa = MIN(maxMa,1.0_pr)
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc
  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    !user_sound_speed(:) = SQRT( gamm(1)*(gamm(1)-1.0_pr)*(u(:,neng)-0.5_pr*SUM(u(:,nvel(1:dim))**2,DIM=2)/u(:,nden))) ! pressure
    !PRINT *, "c = ", MINVAL(user_sound_speed), MAXVAL(user_sound_speed), "nden = ", nden, MINVAL(u(:, nden)), MAXVAL(u(:, nden))

    gam(:) = cp_in(Nspec)
    user_sound_speed(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/u(:,nden))! spd of snd = sqrt(gamma p/rho)

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE

    REAL (pr), DIMENSION(1:nwlt,1:n_integrated) :: u_tmp 
    INTEGER :: i, l
    REAL (pr), DIMENSION(nwlt) :: mu_loc, kappa_loc, Temperature
!    REAL (pr), DIMENSION(nwlt) :: Pressure 
    REAL (pr)                  :: a0_in, cv_loc
    REAL (pr)                  :: tmp1, tmp2, tmp3

    LOGICAL, SAVE :: first_skip = .TRUE.   !  Skip the first iteration - for sgs_calc_forcing control to allow restart.  Forcing needs to be called in wlt_3d_main once compressible variables and properties are set up
    LOGICAL, SAVE :: filter_field_flag = .TRUE.

    IF(par_rank ==0) PRINT *, 'user_pre_process'

    IF(compressible_SCALES ) CALL SGS_compressible_pre_process(u(:,1:n_integrated),n_integrated,nwlt)
    IF(compressible_SCALES .AND. .NOT.( first_skip ) .AND. it > 0) THEN 
       IF ( filter_field .AND. filter_field_flag ) THEN
          IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING FIELD FOR STABILIZATION'
          u_tmp(1:nwlt,1:n_integrated) = u(1:nwlt,1:n_integrated)
          CALL local_lowpass_filt( u_tmp(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
               lowpassfilt_support, lowpass_filt_type, tensorial_filt)
          u(1:nwlt,1:n_integrated) = 0.25_pr*u(1:nwlt,1:n_integrated) + 0.75_pr*u_tmp(1:nwlt,1:n_integrated) ! To avoid zero coefficients
          filter_field_flag = .FALSE.
       END IF  
    !IF(compressible_SCALES ) THEN 
       cv_loc = (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)
       !calculate mu (dynamic) 
       !Pressure    = (u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/( cp_in(Nspec) /(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)-1.0_pr) 
       !Temperature = u(:,nprs)/(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/u(:,nden)  !Temperature
       Temperature = (u(:,neng) - 0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u(:,nden)) /cv_loc /u(:,nden) !Temperature
       mu_loc      = mu_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !mu_loc - dynamic viscosity
       kappa_loc   = kk_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !kappa_loc - dynamic conductivity 
       !Sanity check
       IF (verb_level.GT.0 ) THEN
          tmp1 = SUM(Temperature*dA)
          tmp2 = SUM(mu_loc*dA)
          tmp3 = SUM(dA)
          CALL parallel_global_sum(REAL = tmp1)
          CALL parallel_global_sum(REAL = tmp2)
          CALL parallel_global_sum(REAL = tmp3)
          IF(par_rank .EQ. 0) PRINT *, 'usr_pre_process: preparing to call sgs_compressible_model_setup and _model_force'
          IF(par_rank .EQ. 0) PRINT *, 'SANITY CHECK: nondimensional, volume-averaged TEMPERATURE/MU:', tmp1/tmp3, tmp2/tmp3
       END IF

       a0_in = 1.0_pr/Ma          !nondimensional based on freestream velocity      
       ! if it < = 0, this performs initialization
       CALL sgs_compressible_force ( u, nwlt, mu_loc, kappa_loc, cv_loc, a0_in, MW_in(Nspec), 1.0_pr/MW_in(Nspec)/Ma**2.0_pr )  !ERIC: double check c_v
    END IF 

    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    CALL user_pre_process__VT
  
    first_skip = .FALSE.
 
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE

    IF(compressible_SCALES .AND. it > 0) CALL SGS_compressible_post_process(u(:,1:n_integrated),n_integrated,nwlt)

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    CALL user_post_process__VT(n_var_SGSD)    ! n_var_ExtraAdpt_Der    ! n_var_Epsilon   ! n_var_RSGSD         ! Cf: OPTIONAL


  END SUBROUTINE user_post_process

  FUNCTION initial_velocity_spectra( nloc, k0, direction, RNDM_OFFSET_SEED ) 
    IMPLICIT NONE
    INTEGER,                      INTENT(IN) :: k0, direction, nloc
    INTEGER, OPTIONAL,            INTENT(IN) :: RNDM_OFFSET_SEED 
    REAL (pr), DIMENSION(nloc)               :: initial_velocity_spectra

    INTEGER :: k      ! Iterators
    INTEGER :: nyquist      ! nyquist wavenumber 

    REAL (pr)                           :: offset, spectra
    INTEGER                             :: iseedsize
    INTEGER, ALLOCATABLE, DIMENSION(:)  :: seed
    
    REAL (pr), PARAMETER :: PI = 3.14159265358979323846    

    IF( direction < 1 .OR. direction > dim ) THEN
      PRINT *, 'Cannot compute spectra for invalid direction', direction, 'of', dim
      STOP
    END IF
    
    IF( PRESENT(RNDM_OFFSET_SEED)) THEN 
      CALL RANDOM_SEED(SIZE=iseedsize)  
      ALLOCATE(seed(iseedsize))
      seed(:) = RNDM_OFFSET_SEED
      CALL RANDOM_SEED(PUT=seed)
      DEALLOCATE(seed)
    END IF

    initial_velocity_spectra = 0.0_pr

    offset = 0.0_pr
    nyquist = (mxyz(direction)*2**(j_mx - 1) + 1 - prd(direction))/2
    DO k = 0, nyquist/4
      ! Energy spectra
      spectra = ( REAL(k,pr)/REAL(k0,pr) )**4 * EXP( -2.0_pr *  ( REAL(k,pr)/REAL(k0,pr) )**2 )
      IF( PRESENT(RNDM_OFFSET_SEED)) call RANDOM_NUMBER(offset)
      !IF(par_rank .EQ. 0)PRINT *, 'spectra with offset', spectra, offset
      initial_velocity_spectra = initial_velocity_spectra + &
        spectra * SIN( 2.0_pr * PI * REAL(k,pr) * ( x(:,direction) / (xyzlimits(2,direction) - xyzlimits(1,direction) )+ offset + ( 0.25_pr - 0.25_pr*REAL(MOD(k,2),pr) )   ) )
    END DO



  END FUNCTION initial_velocity_spectra


  !! ADD_SMOOTH_NOISE:  Adds gaussian perturbations at random locations to the
  !given field
  ! field       - field to add noise to
  ! nloc        - number of points in the field
  ! number_points - number of noise perturbations to add
  ! scale       - height of the perturbations
  ! seed_input  - random seed for reproducability across initial adaptation cycles
  ! OPTIONAL ARGUMENTS:
  ! DEFINE_X    - specify perturbation locations on the x plane
  ! DEFINE_Y    - specify perturbation locations on the y plane
  ! DEFINE_Z    - specify perturbation locations on the z plane
  SUBROUTINE add_smooth_noise( field, nloc, number_points, scale, seed_input, DEFINE_X, DEFINE_Y, DEFINE_Z )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nloc, number_points, seed_input
    REAL (pr), DIMENSION(nloc), INTENT(INOUT) :: field
    REAL (pr), INTENT (IN) :: scale
    REAL (pr), OPTIONAL, INTENT (IN) :: DEFINE_X, DEFINE_Y, DEFINE_Z

    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    REAL (pr), DIMENSION(3) :: x_loc

    INTEGER :: ipoint, idim, iloc



    CALL RANDOM_SEED(SIZE=iseedsize)  
    
    ALLOCATE(seed(iseedsize))
    seed(:) = seed_input 
    CALL RANDOM_SEED(PUT=seed)
    DEALLOCATE(seed)

       
    DO ipoint = 1,number_points
      ! generate random point
      call RANDOM_NUMBER(x_loc)
      IF( par_rank .EQ. 0 ) THEN 
        x_loc(1:dim) = x_loc(1:dim) * (xyzlimits(2,1:dim) - xyzlimits(1,1:dim)) + xyzlimits(1,1:dim)
        !PRINT *, 'NOISE:', par_rank, INT( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * ipoint, x_loc(1), x_loc(2), x_loc(3)    
      ELSE
        x_loc = 0.0_pr
      END IF  
      CALL parallel_vector_sum( REAL=x_loc, LENGTH=3)
  
      IF( PRESENT(DEFINE_X) ) x_loc(1) = DEFINE_X
      IF( PRESENT(DEFINE_Y) ) x_loc(2) = DEFINE_Y
      IF( PRESENT(DEFINE_Z) ) x_loc(3) = DEFINE_Z

      ! Scale and generate point
      DO iloc = 1,nloc
        field(iloc) = field(iloc) + ( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * scale * EXP( - (SUM( ( x(iloc,1:dim) - x_loc(1:dim))**2 ))/ ( 2.0_pr*MINVAL(h(1,1:dim)/2.0_pr**(j_mx - 1)))   )
      END DO
    END DO

  END SUBROUTINE add_smooth_noise

  SUBROUTINE calc_momentum_thickness( stream_momentum, density, vel_diff, momentum_thickness, cross_dir, nloc )
    IMPLICIT NONE
    INTEGER,                       INTENT (IN)  :: nloc, cross_dir
    REAL (pr), DIMENSION(ng),       INTENT(IN)  :: stream_momentum, density 
    REAL (pr),                      INTENT(IN)  :: vel_diff
    REAL (pr),                      INTENT(OUT) :: momentum_thickness

    INTEGER   :: i,idim

    REAL (pr), DIMENSION(:), ALLOCATABLE :: rho_line, mom_line, dA_line, x_line
    INTEGER, DIMENSION(:), ALLOCATABLE :: count_line 
    INTEGER :: npts, bin_pts, itmp, line_index

    bin_pts = 4

    IF( cross_dir .GT. dim ) THEN
      PRINT *, 'ERROR: invalid cross direction dimension (user_case:calc_momentum_thickness) '
      STOP
    END IF

    npts = nxyz(cross_dir)/bin_pts
    IF(ALLOCATED(count_line)) DEALLOCATE(count_line); ALLOCATE(count_line(1:npts))
    IF(ALLOCATED(rho_line))   DEALLOCATE(rho_line);   ALLOCATE(rho_line(1:npts))
    IF(ALLOCATED(mom_line))   DEALLOCATE(mom_line);   ALLOCATE(mom_line(1:npts))
    IF(ALLOCATED(dA_line))    DEALLOCATE(dA_line);    ALLOCATE(dA_line(1:npts))
    count_line(:) = 0
    rho_line(:) = 0.0_pr
    mom_line(:) = 0.0_pr
    dA_line(:) = 0.0_pr

    DO i = 1,nloc
       line_index = 1 + FLOOR(REAL(npts-1,pr) * (x(i,cross_dir) - xyzlimits(1,cross_dir))/(xyzlimits(2,cross_dir) - xyzlimits(1,cross_dir)))
       count_line(line_index) = count_line(line_index) + 1
       rho_line(line_index)   = rho_line(line_index) + density(i)*dA(i)
       mom_line(line_index)   = mom_line(line_index) + stream_momentum(i)*dA(i)
       dA_line(line_index)    = dA_line(line_index) + dA(i)
    END DO
    CALL parallel_vector_sum(INTEGER=count_line, LENGTH=npts)
    CALL parallel_vector_sum(REAL=rho_line, LENGTH=npts)
    CALL parallel_vector_sum(REAL=mom_line, LENGTH=npts)
    CALL parallel_vector_sum(REAL=dA_line, LENGTH=npts)
   
    momentum_thickness = 0.0_pr
    IF( par_rank .EQ. 0 ) THEN
       IF(ALLOCATED(x_line)) DEALLOCATE(x_line); ALLOCATE(x_line(1:npts))
       DO i = 1,npts
          x_line(i) = xyzlimits(1,cross_dir) + REAL(i-1,pr)*REAL(xyzlimits(2,cross_dir) - xyzlimits(1,cross_dir),pr)/REAL(npts-1,pr)
       END DO
       ! filter out zero points
       itmp = 1
       DO i = 1,npts
          IF(count_line(i).NE.0) THEN
             x_line(itmp)     = x_line(i)
             rho_line(itmp)   = rho_line(i)
             mom_line(itmp)   = mom_line(i)
             dA_line(itmp)    = dA_line(i)
             count_line(itmp) = count_line(i)
             itmp = itmp + 1
          END IF
       END DO
       npts = itmp - 1

       ! filter out low point counts
       itmp = 1
       DO i = 1,npts
          IF(count_line(i).GT.   FLOOR(0.05_pr * REAL(SUM(count_line(1:npts))/npts,pr))   ) THEN
             x_line(itmp)     = x_line(i)
             rho_line(itmp)   = rho_line(i)
             mom_line(itmp)   = mom_line(i)
             dA_line(itmp)    = dA_line(i)
             count_line(itmp) = count_line(i)
             itmp = itmp + 1
          END IF
       END DO
       npts = itmp - 1
       ! Check number of points:
       PRINT *, 'Momentum Thickness Calculation - Post filter',npts,'of', nxyz(cross_dir)
       PRINT *, 'Momentum Thickness Calculation - min/max x  ',x_line(1),x_line(npts)
       !Integrate to get momentum thickness
       momentum_thickness = 0.0_pr
       DO i = 1,npts-1
          rho_line(i) = rho_line(i)/dA_line(i)
          mom_line(i) = mom_line(i)/dA_line(i)
          IF(count_line(i) .EQ. 0) PRINT *, 'ERROR: count_line == 0'
          IF(rho_line(i) .EQ. 0.0_pr) PRINT *, 'ERROR: rho_line == 0'
          momentum_thickness = momentum_thickness + (x_line(i+1) - x_line(i))*( &
                 rho_line(i+1)/4.0_pr * ( 1.0_pr - mom_line(i+1)**2/rho_line(i+1)**2 )*( 1.0_pr +  mom_line(i+1)**2/rho_line(i+1)**2 )  &
               + rho_line(i)  /4.0_pr * ( 1.0_pr - mom_line(i)**2  /rho_line(i)**2   )*( 1.0_pr +  mom_line(i)**2  /rho_line(i)**2   )      )
       END DO
       momentum_thickness = momentum_thickness*0.5_pr
       

    END IF
    CALL parallel_global_sum(REAL=momentum_thickness)

    ! Clean up
    IF(ALLOCATED(count_line)) DEALLOCATE(count_line); ALLOCATE(count_line(1:npts))
    IF(ALLOCATED(rho_line)) DEALLOCATE(rho_line); ALLOCATE(rho_line(1:npts))
    IF(ALLOCATED(mom_line)) DEALLOCATE(mom_line); ALLOCATE(mom_line(1:npts))
    IF(ALLOCATED(dA_line)) DEALLOCATE(dA_line); ALLOCATE(dA_line(1:npts))

  END SUBROUTINE calc_momentum_thickness

  SUBROUTINE calc_total_KE( momentum, density, total_KE, nloc )
    IMPLICIT NONE
    INTEGER,                        INTENT(IN)  :: nloc
    REAL (pr), DIMENSION(nloc,dim), INTENT(IN)  :: momentum
    REAL (pr), DIMENSION(nloc),     INTENT(IN)  :: density 
    REAL (pr),                      INTENT(OUT) :: total_KE 

    INTEGER   :: idim
    total_KE = SUM(  0.5_pr * momentum(:,1) * momentum(:,1) * dA(:) / density(:) )
    DO idim = 2,dim
      total_KE = total_KE + SUM(  0.5_pr * momentum(:,idim) * momentum(:,idim) * dA(:) / density(:) )
    END DO

    CALL parallel_global_sum( REAL=total_KE )

  END SUBROUTINE calc_total_KE




END MODULE user_case
