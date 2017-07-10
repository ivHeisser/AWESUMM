!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$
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
  USE hyperbolic_solver
  USE equations_compressible
  USE VT


  LOGICAL :: brinkman_penal, vp  !penalization type flags
  LOGICAL :: no_slip ! if NS=.TRUE. - Navier-Stoke, else Euler

  REAL (pr) :: cbvp_A, cbvp_B
  REAL (pr) :: brinkman_temp

  REAL (pr) :: xw, wa, xe ! Wedge and trapezoid
  REAL (pr) :: xsp, ysp, rsp ! Sphere
  REAL (pr) :: xsp_fixed, ysp_fixed

  INTEGER :: nvert
  REAL (pr), ALLOCATABLE, DIMENSION(:) :: xvert, yvert
  
  ! Spheres
  REAL (pr), DIMENSION(:), ALLOCATABLE :: xsps, ysps, rsps
  INTEGER :: Nsp

  REAL (pr) :: visc_factor_d,visc_factor_n  !parameters for viscous zone around penalized obstacle
  INTEGER :: delta_pts, IB_pts

  LOGICAL :: meth_vect_diff

  REAL (pr) :: xwall
  REAL (pr) :: deltadel_loc
  LOGICAL :: smooth_dist
  LOGICAL :: doCURV
  REAL (pr) :: doNORM

  REAL (pr) :: eta_b, eta_c
  REAL (pr) :: porosity

  REAL (pr) :: semix, semiy, w_freq
  REAL (pr) :: upwind_norm

CONTAINS

  SUBROUTINE user_dist (nlocal, t_local, DISTANCE, NORMAL, U_TARGET)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(nlocal), OPTIONAL, INTENT(INOUT) :: DISTANCE
    REAL (pr), DIMENSION(nlocal, dim), OPTIONAL, INTENT(INOUT) :: NORMAL,U_TARGET
    ! U_TARGET_TMP for normal U_TARGET
    REAL (pr), DIMENSION(nlocal, dim) :: U_TARGET_TMP
    REAL (pr), DIMENSION(nlocal) :: DST
    REAL (pr), DIMENSION(nlocal,dim) :: xp
    INTEGER :: idim, isp
    REAL (pr), DIMENSION(dim) :: Xs
    REAL (pr), DIMENSION(nlocal) :: DSTS
    REAL (pr) :: pi

    INTEGER :: nvert
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: xvert, yvert
    REAL (pr) :: xmin, xmax

    !PRINT *, "Distance:", t_local

    pi = 2.0_pr*ASIN(1.0_pr)

    IF(PRESENT(DISTANCE) .OR. .NOT.use_dist ) THEN
       !PRINT *, 'Distance function is calculated'
       !Find distance function
       !1D obstacle 
       IF (dim ==1 .AND. .NOT.(stationary_obstacle)) THEN
          !DST = 0.075_pr-ABS(    x(:,1) - 0.075_pr)  !closed obstacle centered at x = 0.075
!          DST = x(:,1) - (- 0.001_pr*t_local)! - (-0.01_pr*SIN(5.0_pr*t_local+PI/2.0_pr)   )                           ! interface at origin
          
          DST = x(:,1) - (0.25_pr - 0.5_pr*t_local)
          !DST = x(:,1) - (-0.4_pr*COS(2.0_pr*pi*0.04255_pr*t_local)   )                           ! interface at origin
       ELSE IF (dim==1 .AND. stationary_obstacle) THEN
          DST = x(:,1) - xwall
       ELSE   !multidimensional obstacle
!!$          ! WEDGE ONLY:
!!$          DST(:) = HUGE
!!$          pi = 2.0_pr*ASIN(1.0_pr)
!!$          xp= 0.0_pr
!!$          Xs(1) = 1.5_pr
!!$          Xs(2) = (1.5-xw)*TAN(wa*pi/180.0_pr)
!!$          xp(:,1) = (x(:,1)-Xs(1))*COS(wa*pi/180.0_pr) + (x(:,2)-Xs(2))*SIN(wa*pi/180.0_pr) 
!!$          xp(:,2) = (x(:,1)-Xs(1))*SIN(wa*pi/180.0_pr) - (x(:,2)-Xs(2))*COS(wa*pi/180.0_pr)
!!$          DST(:) = xp(:,2)
          ! Trapezoidal obstacle
          ! Setting up vertices
          nvert = 3
          ALLOCATE(xvert(nvert))
          ALLOCATE(yvert(nvert))
          xmax = MAXVAL(x(:, 1))
          xmin = MINVAL(x(:, 1))
          CALL parallel_global_sum (REALMAXVAL=xmax)
          CALL parallel_global_sum (REALMINVAL=xmin)
          xvert = (/xmin, xe, 10.0_pr*xmax/)
          yvert = (/-(xw-xmin)*TAN(wa*pi/180.0_pr), (xe-xw)*TAN(wa*pi/180.0_pr), (xe-xw)*TAN(wa*pi/180.0_pr)/)

!!$          PRINT *, 'directly from', par_rank
!!$          PRINT *, xvert
!!$          PRINT *, yvert
!!$          PRINT *, '-----------------'
          DST(:) = Dist_Poly(xvert, yvert, nvert, nlocal)
          ! Cylinder only
!!$          IF (.NOT. stationary_obstacle) THEN
!!$             xsp = xsp_fixed + semix*COS(w_freq*t_local)
!!$             ysp = ysp_fixed + semiy*SIN(w_freq*t_local)
!!$          END IF
!!$          DST(:) = rsp - SQRT((x(:, 1) - xsp)**2 + (x(:, 2) - ysp)**2)
          ! Wall only
          !DST(:) = x(:, 1) - xwall
          ! Many spheres
!!$          DST(:) = -1.0D+10
!!$          DO isp = 1, Nsp
!!$             IF(.NOT.(stationary_obstacle)) THEN
!!$                !DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2.0_pr + (x(:, 2) - (ysps(isp) + 0.4_pr*COS(2.0_pr*pi*0.04255_pr*t_local)  ))**2.0_pr)
!!$                DSTS(:) = rsps(isp) - SQRT((x(:, 1) - (-Ma*t_local))**2.0_pr + (x(:, 2) - (ysps(isp) + 0.00_pr*COS(2.0_pr*pi*0.04255_pr*t_local)  ))**2.0_pr)
!!$                IF(t_local<0.5_pr/0.04255_pr)DSTS(:) = rsps(isp) - SQRT((x(:, 1) - (-Ma*t_local))**2.0_pr + (x(:, 2) - (ysps(isp) + 0.01_pr*COS(2.0_pr*pi*0.04255_pr*t_local)  ))**2.0_pr)
!!$             ELSE
!!$                DSTS(:) = rsps(isp) - SQRT((x(:, 1) - xsps(isp))**2.0_pr + (x(:, 2) - ysps(isp))**2.0_pr)
!!$             END IF
!!$             DST = MAX(DST, DSTS)
!!$          END DO
       END IF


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

       IF(smooth_dist) THEN
         CALL diffsmooth (DST,nlocal,1,HIGH_ORDER,11,0,0.5_pr,-MINVAL(h(1,1:dim))/2.0_pr**(REAL(j_mx,pr)-1.0_pr),deltadel_loc,-2,j_lev,3,.FALSE.)
       END IF

       IF (use_dist) dist = DST
    ELSE
       DST = dist
    END IF

    IF(PRESENT(DISTANCE)) DISTANCE = DST

    !Definition of NORMAL in the obstacle

    IF(PRESENT(NORMAL)) THEN
       CALL c_diff_fast(DST, NORMAL(:, :), xp(:, :), j_lev, nlocal, HIGH_ORDER, 10, 1, 1, 1)
    
       xp(:,1) = SQRT(SUM(NORMAL(:,1:dim)**2.0_pr,DIM=2))
       DO idim = 1, dim
          NORMAL(:,idim) = NORMAL(:,idim)/(xp(:,1) + 1.0D-10)
       END DO

       !1D obstacle at origin
       IF (dim ==1) THEN
          NORMAL(:,:) = 0.0_pr
          !WHERE (x(:,1) .LE. 0.075_pr)
          !   NORMAL(:,1) = 1.0_pr
          !ELSEWHERE
          !   NORMAL(:,1) = -1.0_pr
          !END WHERE
          NORMAL(:,1) = 1.0_pr
       END IF
          
    END IF

    IF(PRESENT(U_TARGET)) THEN
       U_TARGET=0.0_pr
       !U_TARGET=-0.001_pr
       !U_TARGET= -0.05_pr*COS(5.0_pr*t_local +PI/2.0_pr)
!!$       IF(dim==1 .AND. .NOT.(stationary_obstacle)) THEN
!!$          !U_TARGET= -0.05_pr*COS(5.0_pr*t_local +PI/2.0_pr)
!!$          U_TARGET=-0.5_pr
!!$           !  PRINT *, 'u_target moving', MINVAL(U_TARGET), MAXVAL(U_TARGET)
!!$
!!$       END IF
!!$       IF(dim >1 .AND. .NOT.(stationary_obstacle)) THEN
!!$          !U_TARGET(:,2) = -0.4_pr*2.0_pr*PI*0.04255_pr*SIN(2.0_pr*PI*0.04255_pr*t_local) !oscillation in the y-direction 
!!$          U_TARGET(:,2) = -0.0_pr 
!!$          IF(t_local< 0.5_pr/0.04255_pr) U_TARGET(:,2) = -0.01_pr*2.0_pr*PI*0.04255_pr*SIN(2.0_pr*PI*0.04255_pr*t_local) !oscillation in the y-direction 
!!$          U_TARGET(:,1) = -Ma 
!!$       END IF
       IF (.NOT. stationary_obstacle) THEN
          U_TARGET(:, 1) = -w_freq*semix*SIN(w_freq*t_local)
          U_TARGET(:, 2) = w_freq*semiy*COS(w_freq*t_local)
          IF (.NOT. no_slip) THEN
             U_TARGET_TMP(:, 1) = 0.0_pr
             DO idim = 1, dim
                U_TARGET_TMP(:, 1) = U_TARGET_TMP(:,1)+ U_TARGET(:, idim)*NORMAL(:,idim)
             END DO
             DO idim = 1, dim
                U_TARGET(:, idim) = U_TARGET_TMP(:,1)*NORMAL(:,idim)
             END DO
          END IF
       END IF
    END IF
            !  PRINT *, 'u_target moving', MINVAL(U_TARGET), MAXVAL(U_TARGET)


  END SUBROUTINE user_dist

  FUNCTION  Dist_Poly(xvert, yvert, nvert, nlocal)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    INTEGER, INTENT (IN) :: nvert
    REAL (pr), DIMENSION(nvert), INTENT(IN) :: xvert
    REAL (pr), DIMENSION(nvert), INTENT(IN) :: yvert
    REAL (pr), DIMENSION(nlocal) :: Dist_Poly

    REAL (pr), DIMENSION(nvert+1) :: xvertex
    REAL (pr), DIMENSION(nvert+1) :: yvertex
    INTEGER :: ivert, ilocal
    REAL (pr), DIMENSION(2) :: xlocal
    REAL (pr), DIMENSION(2) :: ylocal
    REAL (pr), DIMENSION(nlocal, dim) :: xrot
    REAL (pr), DIMENSION(dim) :: r_vector
    REAL (pr) :: R_absr
    REAL (pr) :: cosa, sina
    REAL (pr), DIMENSION(nlocal) :: Dist_tmp

    xvertex(1:nvert) = xvert(:)
    yvertex(1:nvert) = yvert(:)
    xvertex(nvert+1) = xvert(1)
    yvertex(nvert+1) = yvert(1)

!!$    PRINT *, xvertex
!!$    PRINT *, 'from poly'
!!$    PRINT *, yvertex
!!$    PRINT *, '---------'
!!$    PAUSE

    DO ivert = 1,nvert-1
       xlocal = (/xvertex(ivert), xvertex(ivert+1)/)
       ylocal = (/yvertex(ivert), yvertex(ivert+1)/)
       r_vector = (/xlocal(2)-xlocal(1), ylocal(2) - ylocal(1)/)
       R_absr = SQRT(SUM(r_vector**2))
       cosa = r_vector(1)/R_absr
       sina = r_vector(2)/R_absr

       DO ilocal = 1,nlocal
          xrot(ilocal, 1) = (x(ilocal, 1) - xlocal(1))*cosa + (x(ilocal, 2)-ylocal(1))*sina
          xrot(ilocal, 2) = -(x(ilocal, 1) - xlocal(1))*sina + (x(ilocal, 2)-ylocal(1))*cosa
       END DO

       DO ilocal = 1,nlocal
          IF (xrot(ilocal, 2) > 0.0_pr) THEN
             IF (xrot(ilocal, 1) <= 0.0_pr) THEN
                Dist_tmp(ilocal) = -SQRT(xrot(ilocal, 1)**2 + xrot(ilocal, 2)**2)
             ELSEIF (xrot(ilocal, 1) >= R_absr) THEN
                Dist_tmp(ilocal) = -SQRT((xrot(ilocal, 1)-R_absr)**2 + xrot(ilocal, 2)**2)
             ELSE
                Dist_tmp(ilocal) = -xrot(ilocal, 2)
             END IF
          ELSE
             IF (xrot(ilocal, 1) <= 0.0_pr) THEN
                Dist_tmp(ilocal) = SQRT(xrot(ilocal, 1)**2 + xrot(ilocal, 2)**2)
             ELSEIF (xrot(ilocal, 1) >= R_absr) THEN
                Dist_tmp(ilocal) = SQRT((xrot(ilocal, 1)-R_absr)**2 + xrot(ilocal, 2)**2)
             ELSE
                Dist_tmp(ilocal) = -xrot(ilocal, 2)
             END IF
          END IF
       END DO

       IF (ivert == 1) THEN
          Dist_Poly(:) = Dist_tmp
       ELSE
          DO ilocal = 1,nlocal
             IF (Dist_Poly(ilocal) < 0 .AND. Dist_tmp(ilocal) < 0) THEN
                Dist_Poly(ilocal) = MAX(Dist_Poly(ilocal), Dist_tmp(ilocal))
             ELSE
                Dist_Poly(ilocal) = MIN(Dist_Poly(ilocal), Dist_tmp(ilocal))
             END IF
          END DO
       END IF
    END DO
  END FUNCTION Dist_Poly

  SUBROUTINE Brinkman_rhs (user_rhs, u_integrated, homog, meth)
    USE user_case_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    INTEGER, INTENT(IN) :: meth
    LOGICAL, INTENT(IN) :: homog

    INTEGER :: ie, shift,i,j, idim
    REAL (pr), DIMENSION (ng,dim)     :: dp
    REAL (pr), DIMENSION (ng,dim)     :: Unorm, Utan, norm
    REAL (pr), DIMENSION (ng,dim)     :: u_0     !for non-stationary obstacle
    REAL (pr), DIMENSION (ng,dim)     :: brink_var     !for non-stationary obstacle
    REAL (pr), DIMENSION (dim,ng,dim) :: d2u_brink
    REAL (pr) :: cbvp_t

   
    REAL (pr), DIMENSION (ng,ne+dim) :: u_diff
    REAL (pr) :: nu_n    !artificial/physical viscosity with continuous fluxes
    REAL (pr), DIMENSION (ne+dim,ng,dim) :: du_diff, du_diffFD, du_diffBD, d2u_diff
    REAL (pr), DIMENSION (ne+dim,ng) :: dudn
    INTEGER :: n_deriv
    REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
    REAL (pr) :: slope, offset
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


    REAL (pr), DIMENSION(2*ng,ne+2*dim) ::uh_vector
    REAL (pr), DIMENSION(ne+2*dim,2*ng,dim) ::du_vector, d2u_vector
    INTEGER, DIMENSION(2) :: meth_vector

    !PRINT *, "rhs, t:", t
    IF(t.LE.1.0_pr) THEN
       cbvp_t = cbvp_B*t/1.0_pr
    ELSE
       cbvp_t = cbvp_B
    END IF
    IF(brinkman_penal) THEN   !ERIC: not set up for moving obstacle 
       user_rhs((n_den-1)*ng+1:n_den*ng) = user_rhs((n_den-1)*ng+1:n_den*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       DO i = 1,dim  !penalize momentum for both brinkman/vp
          user_rhs((n_mom(i)-1)*ng+1:n_mom(i)*ng) = user_rhs((n_mom(i)-1)*ng+1:n_mom(i)*ng) -penal*u_integrated(:,n_mom(i))/u_integrated(:,n_den)/eta_b  !we need velocity
       END DO
       !user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) &
       !   - penal/eta_b*(   &             
       !   ((u_integrated(:,n_eng)-0.5_pr*SUM(u_integrated(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2) &
       !   /u_integrated(:,n_den))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_integrated(:,n_den)) &
       !   - brinkman_temp) !brinkman on energy
       user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
    ELSE

        !order is set in calling function
        meth_central  = meth + BIASING_NONE     !to allow for constant flux testing
        meth_backward = meth + BIASING_BACKWARD
        meth_forward  = meth + BIASING_FORWARD

        IF (use_dist) THEN   !ERIC: what is this flag for
                CALL user_dist (ng, t+dt, NORMAL=norm, U_TARGET=u_0)
                Spenal = dist
        ELSE
                CALL user_dist (ng, t+dt, DISTANCE=Spenal, NORMAL=norm, U_TARGET=u_0)
        END IF 
        !PRINT *, MINVAL(u_0), MAXVAL(u_0)
        Spenal2= Spenal
        Spenal3= Spenal
        !MASK within penal to add diffusion and sink
        delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))

        slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
        offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
        Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
        !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
        Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
        !Spenal2 = penal
        Spenal3 = 0.0_pr
        !   Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition

    
        !Set slip condition for Euler and no-slip for NS

        IF (no_slip) THEN  !only normal is needed for euler, and all velocity components are penalized as "normal" for NS
           DO idim = 1,dim
              Utan(:, idim) = 0.0_pr
              Unorm (:,idim) = u_integrated(:, n_mom(idim))
           END DO
           n_deriv = ne  !only take derivatives of the integrated variables
        ELSE     !ERIC: double check this section for Euler
           Utan(:, 1) = 0.0_pr
           DO idim = 1, dim
              Utan (:, 1) = Utan(:,1)+ u_integrated(:, n_mom(idim))*norm(:,idim)
           END DO
           DO idim = 1, dim
              Unorm (:, idim) = Utan(:,1)*norm(:,idim)
           END DO
           DO idim = 1,dim
              Utan(:,idim)=u_integrated(:, n_mom(idim))-Unorm(:,idim)
           END DO
           n_deriv = ne+dim  !take derivatives of integrated variables, normal momentum, and tangential momentum
        END IF

        !Set up for vector derivatives
        u_diff(:,1:ne) = u_integrated
        u_diff(:,n_mom(1):n_mom(dim)) = Unorm(:, 1:dim)   !Only "normal" derivatives needed
        u_diff(:,ne+1:ne+dim) = Utan(:, 1:dim)

        DO i =1,dim
                brink_var(:,i) = Unorm(:,i)/u_integrated(:,n_den)   !Dirichlet penalized variables for Laplacian region
        END DO

        CALL c_diff_fast(brink_var(:,1:dim), du_diff(1:dim, :, :), d2u_brink(1:dim, :, :), j_lev, ng, meth_central, 01, dim, 1, dim)  !first derivative unneeded in this implementation
        IF(.NOT. meth_vect_diff ) THEN
                CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
                CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward, 10, n_deriv, 1, n_deriv)
        ELSE
                meth_vector(1) = meth_backward
                meth_vector(2) = meth_forward
                uh_vector(1:ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
                uh_vector(ng+1:2*ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
                CALL c_diff_fast_vector(uh_vector(:,1:n_deriv), du_vector(1:n_deriv, :, :), d2u_vector(1:n_deriv, :, :), j_lev, 2*ng, 2 ,meth_vector, 10, n_deriv, 1, n_deriv)
                du_diffBD(1:n_deriv,:,:) = du_vector(1:n_deriv,1:ng,:)
                du_diffFD(1:n_deriv,:,:) = du_vector(1:n_deriv,1+ng:2*ng,:)
        END IF
        !For Navier-Stokes, zero out tangential velocity derivatives
        IF(no_slip) THEN
           du_diffBD((ne+1):(ne+dim),:,:) = 0.0_pr
           du_diffFD((ne+1):(ne+dim),:,:) = 0.0_pr
        END IF
        
        !Set normal upwind+derivatives
        DO j = 1,ne+dim
           dudn(j,:) = 0.5_pr*SUM( du_diffBD(j, :, :)*(norm(:,:) + ABS(norm(:,:))) + du_diffFD(j, :, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
        END DO
        
        !set nu_n
        !nu_n = visc_factor_d**2.0_pr *delta_Jmx**2.0_pr/eta_b
        nu_n = visc_factor_d *delta_Jmx
        
        ! RHS to zero inside of Brinkman zone
        DO ie = 1,ne
           user_rhs((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_rhs((ie-1)*ng+1:ie*ng) 
        END DO
        
        !Continuity Equation
        user_rhs((n_den-1)*ng+1:n_den*ng) = user_rhs((n_den-1)*ng+1:n_den*ng) &   ! cont eq penalization
             - Spenal *(dudn(n_den,:) )/eta_c &
             - Spenal3*(dudn(n_den,:) )/eta_c 
        
        !Momentum Equation
        DO ie = 1,dim 
           user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
                - Spenal * dudn(ne+ie,:)/eta_c  &       !tangential: Euler, ERIC:need density term
                - Spenal3* dudn(ne+ie,:)/eta_c  !&       !tangential: Euler
                !+ penal*nu_n*u_integrated(:,n_den)*SUM(d2u_brink(ie, :, :),DIM=2)  !artificial viscosity in non-conservative form
           user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
                - penal*(Unorm(:,ie) - u_integrated(:,n_den)*u_0(:,ie))/eta_b !&   !Normal & Navier-Stokes: Dirichlet
           ! NURLYBEK: check with older case
           user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &  !density evolution condition
                - Spenal *(Unorm(:,ie)/ u_integrated(:,n_den) * dudn(n_den,:) )/eta_c &
                - Spenal3*(Unorm(:,ie)/ u_integrated(:,n_den) * dudn(n_den,:) )/eta_c 
        END DO
        
        
        !Energy Equation
        DO ie = 1,dim
           user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) &
                + Spenal *(   brink_var(:, ie)*( dudn(n_mom(ie),:) - dudn(n_den,:)*brink_var(:, ie) )         )/eta_c   &            !do not convect no-slip
                + Spenal3*( brink_var(:, ie)*(dudn(n_mom(ie),:) - dudn(n_den,:)*brink_var(:, ie) ))/eta_c   &            !do not convect no-slip
                - penal*(Unorm(:, ie)*(Unorm(:, ie)/u_integrated(:,n_den) - u_0(:,ie)))/eta_b !& ! &                   ! Dirichlet velocity BC term
                ! + penal*nu_n*Unorm(:, ie)*SUM(d2u_brink(ie, :, :),DIM=2)  &                               !artificial viscosity in non-conservative form
        END DO
        !user_rhs((n_eng-1)*ng+1:n_eng*ng) = (1.0_pr-penal)*user_rhs((n_eng-1)*ng+1:n_eng*ng) + doNORM * penal*user_rhs((n_eng-1)*ng+1:n_eng*ng) !ERIC: is this used?
        
        ! ------- NEED TO CONSISTENTLY UPDATE du to duFD and duBD--------------------
        user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) &
             - Spenal * dudn(n_eng,:)/eta_c &  !convect energy (for Neumann/Robin temperature condition)
             - Spenal3* dudn(n_eng,:)/eta_c   !convect energy (for Neumann/Robin temperature condition)
        
        !add on Neumann/Robin condition targets
        user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) &   ! cont eq penalization
             + Spenal  * u_integrated(:,n_den)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec))*cbvp_B/eta_c &
             + Spenal3 * u_integrated(:,n_den)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec))*cbvp_B/eta_c 
        
        user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) &   ! cont eq penalization
             + Spenal  * (u_integrated(:,n_eng) - 0.5_pr*SUM(Unorm(:,1:dim)**2.0_pr,DIM=2)/u_integrated(:,n_den) )*cbvp_A/eta_c &
             + Spenal3 * (u_integrated(:,n_eng) - 0.5_pr*SUM(Unorm(:,1:dim)**2.0_pr,DIM=2)/u_integrated(:,n_den) )*cbvp_A/eta_c
        
        !Use Conservative form
        
        DO i=1,dim
           vTemp(1:nwlt,i) = Spenal2
        END DO
        
        CALL shift_by(vTemp, v_for, nwlt, 1)
        v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
        CALL shift_by(vTemp, v_back, nwlt, -1)
        v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)
        
        
        !Diffusion
        
        DO ie = 1,ne
           shift = ng*(ie-1)
           !--Go through all Boundary points that are specified
           i_p_face(0) = 1
           DO i=1,dim
              i_p_face(i) = i_p_face(i-1)*3
           END DO
           DO face_type = 0, 3**dim - 1
              face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
              CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
              IF(nloc > 0 ) THEN 
                 DO i = 1, dim
                    !user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n *&
                    !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
                    ! NURLYBEK: CHECK diffusion timescale
                    user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*visc_factor_n*MAX(delta_Jmx/eta_c,1.0_pr)&
                         *( v_for(iloc(1:nloc),i)*du_diffFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diffBD(ie,iloc(1:nloc),i))
                    IF (ANY(n_mom == ie)) THEN
                       user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*visc_factor_n*MAX(delta_Jmx/eta_c,1.0_pr)&
                         *( v_for(iloc(1:nloc),i)*du_diffFD(ne+ie-1,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diffBD(ne+ie-1,iloc(1:nloc),i))

                       user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*&
                            penal(iloc(1:nloc))*nu_n*u_integrated(iloc(1:nloc),n_den)*d2u_brink(ie, iloc(1:nloc), i) ! from momentum
                    END IF
                    IF (n_eng == ie) THEN
                       DO idim = 1, dim
                          user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*&
                               penal(iloc(1:nloc))*nu_n*Unorm(iloc(1:nloc), idim)*d2u_brink(idim, iloc(1:nloc), i) ! From energy
                       END DO
                    END IF
                 END DO
              END IF
           END DO
        END DO

        
        !----------------Add curvature related adjustment for penalization terms
        IF (doCURV) THEN
           ! Calculate additional parameters we'll need to simplify equations-----------------------------------
           DO i = 1, dim
              vel_tan(:, i) = Utan(:, i)/u_integrated(:, n_den)                           ! Actual tangential velocity components
              vel_norm(:, i) = Unorm(:, i)/u_integrated(:, n_den)                         ! Actual normal velocity components
              vel_void(:, i) = u_integrated(:, n_mom(i))/u_integrated(:, n_den)            ! Actual velocity components
           END DO
           
           p = (u_integrated(:,n_eng)-0.5_pr*SUM(u_integrated(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2)/u_integrated(:,n_den))*(MW_in(Nspec)-1.0_pr) !pressure
           
           A = SUM(Utan**2.0_pr, DIM=2)/p                                                        ! A parameter, see pdf file for details
           DO i = 1, dim
              B(:, i) = A*vel_tan(:, i)                                                     ! B parameter, see pdf file for details
           END DO
           C = SUM(Utan*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                                    ! C parameter, see pdf file for details
           F = A*(SUM(vel_tan**2.0_pr + ( 1.0_pr - 2.0_pr*doNORM)*vel_norm**2.0_pr, DIM=2))/2.0_pr    ! F parameter, see pdf file for details
           !-----------------------------------------------------------------------------------------------------
           curv(:) = 0.0_pr
           CALL c_diff_fast(norm, dn, d2n, j_lev, ng, HIGH_ORDER, 10, dim, 1, dim)
           ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
           DO i = 1, dim
              curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
           END DO
           curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
           ! Add curvature to continuity
           user_rhs((n_den-1)*ng+1:n_den*ng) = user_rhs((n_den-1)*ng+1:n_den*ng) + curv*A
           ! Add curvature to momentum equation
           DO ie = 1,dim 
              user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_rhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) + curv*B(:, ie)
           END DO
           ! Add curvature to energy equation
           user_rhs((n_eng-1)*ng+1:n_eng*ng) = user_rhs((n_eng-1)*ng+1:n_eng*ng) + curv*(C + F)
        END IF
        !-----------------------------------------------------------------------
        
     END IF
     
     IF( do_Adp_Eps_Spatial_Evol ) & 
          CALL user_rhs__VT (user_rhs, u_integrated, du_diff(1:ne,:,:), d2u_diff(1:ne,:,:)) ! Cf: OPTIONAL
     
     
   END SUBROUTINE Brinkman_rhs
   
   
   ! find Jacobian of Right Hand Side of the problem
   SUBROUTINE  Brinkman_Drhs (user_Drhs, ulc, u_prev, meth)
     USE penalization
     USE user_case_vars
     IMPLICIT NONE
     INTEGER, INTENT(IN) :: meth
     REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: ulc, u_prev
     REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: user_Drhs
     REAL (pr), DIMENSION (ng,dim)     :: Unorm, Unorm_prev, Utan, Utan_prev, norm
     REAL (pr), DIMENSION (ng,2*dim)     :: brink_var     !for non-stationary obstacle
     REAL (pr), DIMENSION (dim*2,ng,dim) :: d2u_brink
     
     REAL (pr), DIMENSION (ne*2,ng,dim) :: du_pass
     REAL (pr), DIMENSION (2*(ne+dim),ng) :: dudn
     REAL (pr), DIMENSION (ng,dim)     :: u_0     !for non-stationary obstacle
     
     REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
     REAL (pr) :: slope, offset
     
     REAL (pr) :: delta_Jmx, nu_n
     REAL (pr) :: cbvp_t
     
     INTEGER :: ie, shift,i,j, idim
     INTEGER :: meth_central, meth_backward, meth_forward  
     
     REAL (pr), DIMENSION (ng,2*(ne+dim)) :: u_diff
     REAL (pr), DIMENSION (2*(ne+dim),ng,dim) :: du_diff, du_diffFD, du_diffBD, d2u_diff
     INTEGER :: n_deriv
     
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
     
     REAL (pr), DIMENSION(2*ng,2*(ne+2*dim)) ::uh_vector
     REAL (pr), DIMENSION(2*(ne+2*dim),2*ng,dim) ::du_vector, d2u_vector
     INTEGER, DIMENSION(2) :: meth_vector

    IF(t.LE.1.0_pr) THEN
       cbvp_t = cbvp_B*t/1.0_pr
    ELSE
       cbvp_t = cbvp_B
    END IF

    IF(brinkman_penal) THEN   !ERIC: not set up for moving obstacle 
       user_Drhs((n_den-1)*ng+1:n_den*ng) = user_Drhs((n_den-1)*ng+1:n_den*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       DO i = 1,dim  !penalize momentum for both brinkman/vp
          user_Drhs((n_mom(i)-1)*ng+1:n_mom(i)*ng) = user_Drhs((n_mom(i)-1)*ng+1:n_mom(i)*ng) &
             -penal*ulc(:,n_mom(i))/u_prev(:,n_den)/eta_b & 
             +penal*u_prev(:,n_mom(i))/u_prev(:,n_den)**2.0_pr*ulc(:,n_den)/eta_b 
       END DO
       !user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) &
       !   - penal/eta_b*(   &             
       !   (ulc(:,n_eng)-0.5_pr*SUM(2.0_pr*u_prev(:,n_mom(1):n_mom(dim))*ulc(:,n_mom(1):n_mom(dim)),DIM=2) &
       !   /u_prev(:,n_den)+0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,n_den)**2.0_pr*ulc(:,n_den))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,n_den) &
       !   -(u_prev(:,n_eng)-0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,n_den))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,n_den)**2.0_pr*ulc(:,n_den) &
       !   ) !brinkman on energy

       user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
    ELSE
       
       
       meth_central  = meth + BIASING_NONE
       meth_backward = meth + BIASING_BACKWARD
       meth_forward  = meth + BIASING_FORWARD
       
       !PRINT *, "Drhs, t:", t
       
       IF (use_dist) THEN
          CALL user_dist (ng, t+dt, NORMAL=norm, U_TARGET=u_0)
          Spenal = dist
       ELSE
          CALL user_dist (ng, t+dt, DISTANCE=Spenal, NORMAL=norm, U_TARGET=u_0)
       END IF
       Spenal2= Spenal
       Spenal3= Spenal
       !MASK within penal to add diffusion and sink
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       
       slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
       offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
       Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
       Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = penal
       Spenal3 = 0.0_pr
       !   Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition
       
       
       IF (no_slip) THEN
          DO idim =1,dim
             Utan(:, idim) = 0.0_pr
             Utan_prev(:, idim) = 0.0_pr
             Unorm (:,idim) = ulc(:, n_mom(idim))  
             Unorm_prev(:, idim) = u_prev(:, n_mom(idim))
          END DO
       ELSE  !ERIC: double check this for Euler Eqs
          Utan(:, 1) = 0.0_pr
          Utan_prev(:, 1) = 0.0_pr
          DO idim = 1, dim
             Utan(:, 1) = Utan(:,1)+ ulc(:, n_mom(idim))*norm(:,idim)
             Utan_prev(:, 1) = Utan_prev(:,1)+ u_prev(:, n_mom(idim))*norm(:,idim)
          END DO
          DO idim = 1, dim
             Unorm(:, idim) = Utan(:,1)*norm(:,idim)
             Unorm_prev(:, idim) = Utan_prev(:,1)*norm(:,idim)
          END DO
          DO idim = 1,dim
             Utan(:,idim) = ulc(:, n_mom(idim))-Unorm(:,idim)
             Utan_prev(:,idim) = u_prev(:, n_mom(idim)) - Unorm_prev(:,idim)
          END DO
       END IF
       n_deriv = (ne+dim)*2 ! taking all of the derivatives because all perterbations are listed before previous  (maintain shift)
       
       
       !Take all high order derivatives at the same time -------
       !get normal derivatives
       prev_shift = ne+dim
       !perturbations
       u_diff(:,1:ne) = ulc
       u_diff(:,n_mom(1):n_mom(dim)) = Unorm(:, 1:dim)
       u_diff(:,(ne+1):(ne+dim)) = Utan(:, 1:dim)
       !pervious
       u_diff(:,1+prev_shift:ne+prev_shift) = u_prev
       u_diff(:,n_mom(1)+prev_shift:n_mom(dim)+prev_shift) = Unorm_prev(:, 1:dim)
       u_diff(:,(ne+1)+prev_shift:(ne+dim)+prev_shift) = Utan_prev(:, 1:dim)
       
       brink_var(:,1) = ulc(:,n_den)  !reuse variable
       brink_var(:,2) = u_prev(:,n_den)  !reuse variable
       CALL c_diff_fast(brink_var(:,1:2), du_diff(1:2, :, :), d2u_diff(1:2, :, :), j_lev, ng, LOW_ORDER, 10, 2, 1, 2)  !density derivative for convecting
      
       DO i=1,dim
          brink_var(:,i)       = (Unorm(:,i)*u_prev(:,n_den)-Unorm_prev(:,i)*ulc(:,n_den))/u_prev(:,n_den)**2.0_pr
          brink_var(:,i+dim)   = Unorm_prev(:,i)/u_prev(:,n_den)
       END DO
       
       CALL    c_diff_fast(brink_var(:,1:2*dim), du_diff(1:2*dim, :, :), d2u_brink(1:2*dim, :, :), j_lev, ng, meth_central, 01, 2*dim, 1, 2*dim)
       IF(.NOT. meth_vect_diff ) THEN
          CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
          CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward,  10, n_deriv, 1, n_deriv)
       ELSE
          meth_vector(1) = meth_backward
          meth_vector(2) = meth_forward
          uh_vector(1:ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
          uh_vector(ng+1:2*ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
          CALL c_diff_fast_vector(uh_vector(:,1:n_deriv), du_vector(1:n_deriv, :, :), d2u_vector(1:n_deriv, :, :), j_lev, 2*ng, 2 ,meth_vector, 10, n_deriv, 1, n_deriv)
          du_diffBD(1:n_deriv,:,:) = du_vector(1:n_deriv,1:ng,:)
          du_diffFD(1:n_deriv,:,:) = du_vector(1:n_deriv,1+ng:2*ng,:)
       END IF
       IF(no_slip) THEN  !verify that tangential derivatives are zero
          du_diffBD((ne+1):(ne+dim),:,:) = 0.0_pr
          du_diffFD((ne+1):(ne+dim),:,:) = 0.0_pr
          du_diffBD((ne+1)+prev_shift:(ne+dim)+prev_shift,:,:) = 0.0_pr
          du_diffFD((ne+1)+prev_shift:(ne+dim)+prev_shift,:,:) = 0.0_pr
       END IF
       
       !Set normal derivatives upwind
       DO j = 1,n_deriv
          dudn(j,:) = 0.5_pr*SUM( du_diffBD(j, :, :)*(norm(:,:) + ABS(norm(:,:))) + du_diffFD(j, :, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
       END DO
       
       !set nu_n
       !nu_n = visc_factor_d**2.0_pr *delta_Jmx**2.0_pr/eta_b
       nu_n = visc_factor_d *delta_Jmx
       
       ! sets NN RHS to zero inside of Brinkman zone
       DO ie = 1,ne
          user_Drhs((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_Drhs((ie-1)*ng+1:ie*ng) 
       END DO
       
       !Continuity Equation
       user_Drhs((n_den-1)*ng+1:n_den*ng) = user_Drhs((n_den-1)*ng+1:n_den*ng)  &  ! cont eq penalization
            - Spenal *  (dudn(n_den,:))/eta_c &
            - Spenal3*  (dudn(n_den,:))/eta_c 
       
       !Momentum Equation
       DO ie = 1,dim 
          user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
               - Spenal * dudn(ne+ie,:)/eta_c  & !tangential :Euler
               - Spenal3* dudn(ne+ie,:)/eta_c ! & !tangential: Euler
!!$               + penal*nu_n *ulc(:,n_den)     *SUM(d2u_brink(dim+ie, :, :),DIM=2) & !artificial viscosity in non-conservative form
!!$               + penal*nu_n *u_prev(:,n_den)*SUM(d2u_brink(ie, :, :)    ,DIM=2)   !artificial viscosity in non-conservative form
          user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
               - penal*(Unorm(:,ie) - ulc(:,n_den)*u_0(:,ie))/eta_b !&   !Normal velocity & Navier-Stokes
          user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &  !density evolution condition
               - Spenal *( brink_var(:,ie+dim) * dudn(n_den,:)            )/eta_c &
               - Spenal *( brink_var(:,ie)     * dudn(n_den+prev_shift,:) )/eta_c &
               - Spenal3*( brink_var(:,ie+dim) * dudn(n_den,:)            )/eta_c &
               - Spenal3*( brink_var(:,ie)     * dudn(n_den+prev_shift,:) )/eta_c 
       END DO
       !PRINT *, 'ENG1:', MINVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal), MAXVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal)
       
       !Energy Equation
       DO ie = 1,dim
          user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng)  &
               + Spenal *( brink_var(:, ie+dim) *(dudn(n_mom(ie),:)            - dudn(n_den+prev_shift,:)*brink_var(:, ie) - dudn(n_den,:)*brink_var(:, ie+dim)) )/eta_c   &    !do not convect no-slip
               + Spenal *( brink_var(:, ie)     *(dudn(n_mom(ie)+prev_shift,:) - dudn(n_den+prev_shift,:)*brink_var(:, ie+dim)                                ) )/eta_c   &   !do not convect no-slip
               + Spenal3*( brink_var(:, ie+dim) *(dudn(n_mom(ie),:)            - dudn(n_den+prev_shift,:)*brink_var(:, ie) - dudn(n_den,:)*brink_var(:, ie+dim)) )/eta_c   &     
               + Spenal3*( brink_var(:, ie)     *(dudn(n_mom(ie)+prev_shift,:) - dudn(n_den+prev_shift,:)*brink_var(:, ie+dim)                                ) )/eta_c   &            
               - penal*(     Unorm_prev(:, ie)*brink_var(:, ie) + Unorm(:, ie)*brink_var(:, ie+dim) - Unorm(:, ie)*u_0(:,ie)  )/eta_b ! &                   ! velocity BC term
!!$               + penal*nu_n*( Unorm(:, ie)*SUM(d2u_brink(ie+dim, :, :),DIM=2) +  Unorm_prev(:, ie)*SUM(d2u_brink(ie, :, :),DIM=2) )   &          !artificial viscosity in non-conservative form
       END DO
       ! user_Drhs((n_eng-1)*ng+1:n_eng*ng) = (1.0_pr-penal)*user_Drhs((n_eng-1)*ng+1:n_eng*ng) + doNORM * penal*user_Drhs((n_eng-1)*ng+1:n_eng*ng) !ERIC: is this used?
       !PRINT *, 'ENG1:', MINVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal), MAXVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal)
       
       user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) &
            - Spenal * dudn(n_eng,:)/eta_c   !convect energy (for Neumann/Robin temperature condition)
       !PRINT *, 'ENG2:', MINVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal), MAXVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal)
       user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) &
            - Spenal3* dudn(n_eng,:)/eta_c 
       !PRINT *, 'ENG3:', MINVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal), MAXVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal)
       
       !PRINT *, 'ENG4:', MINVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal), MAXVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal)
       
       !add on Neumann/Robin condition targets
       user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) &   ! cont eq penalization
            + Spenal  * ulc(:,n_den)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec))*cbvp_B/eta_c &
            + Spenal3 * ulc(:,n_den)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec))*cbvp_B/eta_c 
       user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) &   ! cont eq penalization
            + Spenal  * (ulc(:,n_eng) - 0.5_pr*SUM(Unorm_prev(:,1:dim)*brink_var(:,1:dim),DIM=2) - 0.5_pr*SUM(Unorm(:,1:dim)*brink_var(:,1+dim:2*dim),DIM=2 ))*cbvp_A/eta_c &
            + Spenal3 * (ulc(:,n_eng) - 0.5_pr*SUM(Unorm_prev(:,1:dim)*brink_var(:,1:dim),DIM=2) - 0.5_pr*SUM(Unorm(:,1:dim)*brink_var(:,1+dim:2*dim),DIM=2 ))*cbvp_A/eta_c
       
       
       !Use conservative form
       
       DO i=1,dim
          vTemp(1:nwlt,i) = Spenal2   
       END DO
       
       CALL shift_by(vTemp, v_for, nwlt, 1)
       v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, nwlt, -1)
       v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)   !
       
       !Diffusion
       DO ie = 1,ne 
          ! Change for NS
          IF( NOT(no_slip .AND. ANY(n_mom==ie)) ) THEN  !skip velocity components for NS
             !       IF( NOT(NS .AND. (ANY(n_mom==ie)) ) ) THEN  !skip velocity components for NS
             shift = ng*(ie-1)
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      !user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n*&
                      !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
                      
                      user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *visc_factor_n&
                           !*MAX(9.0_pr*delta_Jmx/eta_b,0.1_pr/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*duFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(ie,iloc(1:nloc),i) )
                           *MAX(delta_Jmx/eta_c,1.0_pr)&
                           *( v_for(iloc(1:nloc),i)*du_diffFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diffBD(ie,iloc(1:nloc),i))
                      IF (ANY(n_mom == ie)) THEN
                         user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*visc_factor_n*MAX(delta_Jmx/eta_c,1.0_pr)&
                              *( v_for(iloc(1:nloc),i)*du_diffFD(ne+ie-1,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diffBD(ne+ie-1,iloc(1:nloc),i))

                         user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*penal(iloc(1:nloc))*nu_n*(&
                              ulc(iloc(1:nloc),n_den)*d2u_brink(dim+ie, iloc(1:nloc), i) + u_prev(iloc(1:nloc),n_den)*d2u_brink(ie, iloc(1:nloc), i))
                      END IF
                      IF (n_eng == ie) THEN
                         DO idim = 1, dim
                            user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*penal(iloc(1:nloc))*nu_n*&
                                 (Unorm(1:nloc, ie)*d2u_brink(idim+dim, 1:nloc, i) +  Unorm_prev(1:nloc, idim)*d2u_brink(idim, 1:nloc, i))
                         END DO
                      END IF
                   END DO
                END IF
             END DO
          END IF
       END DO
       
       !----------------Add curvature related adjustment for penalization terms
       IF (doCURV) THEN
          ! Calculate additional parameters we'll need to simplify equations-----------------------------------
          ! prev values
          DO i = 1, dim
             vel_tan_prev(:, i) = Utan_prev(:, i)/u_prev(:, n_den)     ! Actual tangential velocity components
             vel_norm_prev(:, i) = Unorm_prev(:, i)/u_prev(:, n_den)   ! Actual normal velocity components
             vel_void_prev(:, i) = u_prev(:, n_mom(i))/u_prev(:, n_den) ! Actual velocity components
          END DO
          
          p_prev = (u_prev(:,n_eng)-0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2)/u_prev(:,n_den))*(MW_in(Nspec)-1.0_pr) !pressure
          
          A_prev = SUM(Utan_prev**2.0_pr, DIM=2)/p_prev                                       ! A parameter, see pdf file for details
          DO i = 1, dim
             B_prev(:, i) = A_prev*vel_tan_prev(:, i)                                    ! B parameter, see pdf file for details
          END DO
          C_prev = SUM(Utan_prev*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                        ! C parameter, see pdf file for details
          F_prev = A_prev*(SUM(vel_tan_prev**2.0_pr - doNORM*vel_norm_prev**2.0_pr, DIM=2))/2.0_pr ! F parameter, see pdf file for details
          ! perturbations
          DO i = 1, dim
             vel_tan(:, i) = (Utan(:, i)*u_prev(:, n_den) - Utan_prev(:, i)*ulc(:, n_den))/u_prev(:, n_den)**2.0_pr
             vel_norm(:, i) = (Unorm(:, i)*u_prev(:, n_den) - Unorm_prev(:, i)*ulc(:, n_den))/u_prev(:, n_den)**2.0_pr
             vel_void(:, i) = (ulc(:, n_mom(i))*u_prev(:, n_den) - u_prev(:, n_mom(i))*ulc(:, n_den))/u_prev(:, n_den)**2.0_pr
          END DO
          p = (ulc(:, n_eng) - 0.5_pr*(SUM(ulc(:, n_mom(1):n_mom(dim))*vel_void_prev + u_prev(:, n_mom(1):n_mom(dim))*vel_void, DIM=2)))*(MW_in(Nspec) - 1.0_pr)
          A = (2.0_pr*SUM(u_prev(:, n_mom(1):n_mom(dim))*ulc(:, n_mom(1):n_mom(dim)), DIM=2)*p_prev - SUM(u_prev(:, n_mom(1):n_mom(dim))*u_prev(:, n_mom(1):n_mom(dim)), DIM=2)*p)/p_prev**2.0_pr
          DO i = 1, dim
             B(:, i) = A*vel_tan_prev(:, i) + A_prev*vel_tan(:, i)
          END DO
          C = SUM(ulc(:, n_mom(1):n_mom(dim))*vel_tan_prev + u_prev(:, n_mom(1):n_mom(dim))*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)
          F = A*SUM(vel_tan_prev**2.0_pr +(1.0_pr -2.0_pr*doNORM)*vel_norm_prev**2.0_pr,DIM=2)/2.0_pr + A_prev*SUM(vel_tan_prev*vel_tan + (1.0_pr -2.0_pr*doNORM)*vel_norm_prev*vel_norm,DIM=2)
          !-----------------------------------------------------------------------------------------------------
          curv(:) = 0.0_pr
          CALL c_diff_fast(norm, dn, d2n, j_lev, ng, meth_central, 10, dim, 1, dim)
          ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
          DO i = 1, dim
             curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
          END DO
          curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
          ! Add curvature to continuity
          user_Drhs((n_den-1)*ng+1:n_den*ng) = user_Drhs((n_den-1)*ng+1:n_den*ng) + curv*A
          ! Add curvature to momentum equation
          DO ie = 1,dim 
             user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) + curv*B(:, ie)
          END DO
          ! Add curvature to energy equation
          user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) + curv*(C + F)
       END IF
       !-----------------------------------------------------------------------
    END IF
    
    IF( do_Adp_Eps_Spatial_Evol ) THEN
       du_pass(1:ne,:,:) = du_diff(1:ne,:,:)
       du_pass(ne+1:2*ne,:,:) = du_diff(ne+2*dim+1:2*ne+2*dim,:,:)
       CALL user_Drhs__VT (user_Drhs, ulc, u_prev, du_pass(1:2*ne,:,:), d2u_diff(1:ne,:,:), meth)
    END IF
    
    !PRINT *, 'DEN:', MINVAL(user_Drhs((n_den-1)*ng+1:n_den*ng)*penal), MAXVAL(user_Drhs((n_den-1)*ng+1:n_den*ng)*penal)
    !PRINT *, 'VEL:', MINVAL(user_Drhs((n_mom(1)-1)*ng+1:n_mom(1)*ng)*penal), MAXVAL(user_Drhs((n_mom(1)-1)*ng+1:n_mom(1)*ng)*penal)
    !PRINT *, 'ENG:', MINVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal), MAXVAL(user_Drhs((n_eng-1)*ng+1:n_eng*ng)*penal)
    !PRINT *, ' '
END SUBROUTINE Brinkman_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE  Brinkman_Drhs_diag (user_Drhs_diag, u_prev, meth)
    USE user_case_vars
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER, INTENT (IN) :: meth
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
    INTEGER :: ie, shift,i,j,idim
    REAL (pr), DIMENSION (ng,dim) :: du_diagF, d2u_diagF
    REAL (pr), DIMENSION (ng,dim) :: du_diagB, d2u_diagB
    REAL (pr), DIMENSION (ng,dim) :: du_diagC, d2u_diagC
    !REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: duF, d2uF,duB, d2uB
    REAL (pr), DIMENSION (ne,ng) :: dudn, d2udn_new
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,dim)     ::  Unorm_prev, Utan_prev, norm
    ! NURLYBEK: I added this
    REAL (pr), DIMENSION (ng, dim) :: tangent_coeff
    !-----------------------------------------
    REAL (pr), DIMENSION (ng) :: dudn_diag

    REAL (pr), DIMENSION (ng,dim)     :: u_0     !for non-stationary obstacle

    REAL (pr), DIMENSION (ng) :: Spenal,Spenal2,Spenal3
    REAL (pr) :: slope, offset

    REAL (pr) :: delta_Jmx, nu_n, cbvp_t
    REAL (pr), DIMENSION(ng, dim) :: v_back, v_for, vTemp


!    REAL (pr), DIMENSION(ng, dim) :: vel_tan, vel_norm, vel_void
!    REAL (pr), DIMENSION(ng, dim) :: vel_tan_prev, vel_norm_prev, vel_void_prev
!    REAL (pr), DIMENSION (ng)     :: A, C, F
!    REAL (pr), DIMENSION (ng)     :: A_prev, C_prev, F_prev
!    REAL (pr), DIMENSION(ng, dim) :: B, B_prev


    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    !ERIC: not set up for Euler

    IF(t.LE.1.0_pr) THEN
       cbvp_t = cbvp_B*t/1.0_pr
    ELSE
       cbvp_t = cbvp_B
    END IF

    IF(brinkman_penal) THEN   !ERIC: not set up for moving obstacle 
       user_Drhs_diag((n_den-1)*ng+1:n_den*ng) = user_Drhs_diag((n_den-1)*ng+1:n_den*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
       DO i = 1,dim  !penalize momentum for both brinkman/vp
          user_Drhs_diag((n_mom(i)-1)*ng+1:n_mom(i)*ng) = user_Drhs_diag((n_mom(i)-1)*ng+1:n_mom(i)*ng) &
             -penal/u_prev(:,n_den)/eta_b  
       END DO
       !user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) &
       !   - penal/eta_b*(   &             
       !   (ulc_prev(:,n_eng)-0.5_pr*SUM(2.0_pr*u_prev(:,n_mom(1):n_mom(dim))*ulc(:,n_mom(1):n_mom(dim)),DIM=2) &
       !   /u_prev(:,n_den)+0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,n_den)**2.0_pr*ulc(:,n_den))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,n_den) &
       !   -(u_prev(:,n_eng)-0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2) &
       !   /u_prev(:,n_den))/(cp_in(Nspec)*MW_in(Nspec)-1.0_pr)*MW_in(Nspec)/u_prev(:,n_den)**2.0_pr*ulc(:,n_den) &
       !   ) !brinkman on energy

       user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) = user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) * ( 1.0_pr + (1.0_pr/porosity - 1.0_pr)*penal) !brinkman on density
    ELSE
       meth_central  = meth + BIASING_NONE
       meth_backward = meth + BIASING_BACKWARD
       meth_forward  = meth + BIASING_FORWARD
       
       CALL c_diff_diag(du_diagF, d2u_diagF, j_lev, ng, meth_forward,  meth_forward, 10)  !ERIC: what are the two different 'meth'?
       CALL c_diff_diag(du_diagB, d2u_diagB, j_lev, ng, meth_backward, meth_backward, 10)
       CALL c_diff_diag(du_diagC, d2u_diagC, j_lev, ng, meth_central,  meth_central, 01)
       
       !CALL    c_diff_fast(u_prev, du, d2u, j_lev, ng, meth_central, 11, ne, 1, ne)
       CALL    c_diff_fast(u_prev, duF, d2uF, j_lev, ng, meth_forward, 10, ne, 1, ne)
       CALL    c_diff_fast(u_prev, duB, d2uB, j_lev, ng, meth_backward, 10, ne, 1, ne)
       
       IF (use_dist) THEN
          CALL user_dist (ng, t+dt, NORMAL=norm, U_TARGET=u_0)
          Spenal = dist
       ELSE
          CALL user_dist (ng, t+dt, DISTANCE=Spenal, NORMAL=norm, U_TARGET=u_0)
       END IF
       Spenal2= Spenal
       Spenal3= Spenal
       !MASK within penal to add diffusion and sink
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       
       slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(REAL(delta_pts,pr)*delta_Jmx)
       offset = REAL(IB_pts,pr)*delta_Jmx - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr )
       Spenal = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 1.0_pr*delta_Jmx)) , 0.0_pr )*penal  !core
       Spenal2 = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*(Spenal2 - offset- 0.0_pr*delta_Jmx)) , 0.0_pr )*penal
       !Spenal2 = penal
       Spenal3 = 0.0_pr
       !   Spenal3 = (MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*(Spenal3 - offset- 3.0_pr*delta_Jmx)) , 0.0_pr )  - Spenal)  *penal  !low order convection before transition
       
       
       IF (no_slip) THEN
          DO idim =1,dim
             Utan_prev(:, idim) = 0.0_pr
             Unorm_prev (:,idim) = u_prev(:, n_mom(idim))  
          END DO
          tangent_coeff(:,:) = 0.0_pr
       ELSE  !ERIC: double check this for Euler Eqsi
!!$          PRINT *, 'DRHS_diag not set up for Euler eqns'
          Utan_prev(:, 1) = 0.0_pr
          DO idim = 1, dim
             Utan_prev(:, 1) = Utan_prev(:,1)+ u_prev(:, n_mom(idim))*norm(:,idim)
          END DO
          DO idim = 1, dim
             Unorm_prev(:, idim) = Utan_prev(:,1)*norm(:,idim)
          END DO
          DO idim = 1,dim
             Utan_prev(:,idim) = u_prev(:, n_mom(idim))-Unorm_prev(:,idim)
          END DO
          ! NURLYBEK: Save Utan length to calculate tangent components
!!$          Utan_len = SQRT(SUM(Utan_prev**2, DIM=2))
!!$          tangent_coeff(:,:) = 0.0_pr
          DO idim = 1,dim
             tangent_coeff(:, idim) = 1.0_pr-norm(:, idim)**2
          END DO
       END IF

       

       DO j = 1,ne
          dudn(j,:) = 0.5_pr*SUM( duB(j,:, :)*(norm(:,:) + ABS(norm(:,:))) + duF(j,:, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
       END DO
       dudn_diag(:) = 0.5_pr*SUM( du_diagB(:, :)*(norm(:,:) + ABS(norm(:,:))) + du_diagF(:, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
       
       !set nu_n
       !nu_n = visc_factor_d**2.0_pr *delta_Jmx**2.0_pr/eta_b
       nu_n = visc_factor_d *delta_Jmx
       
       ! sets NN RHS to zero inside of Brinkman zone
       DO ie = 1,ne
          user_Drhs_diag((ie-1)*ng+1:ie*ng) = (1.0_pr-penal)*user_Drhs_diag((ie-1)*ng+1:ie*ng) 
       END DO
              
       !Continuity Equation
       user_Drhs_diag((n_den-1)*ng+1:n_den*ng) = user_Drhs_diag((n_den-1)*ng+1:n_den*ng)  &  ! cont eq penalization
            - Spenal *  (dudn_diag(:))/eta_c &
            - Spenal3*  (dudn_diag(:))/eta_c 
       
       
       !Momentum Equation
       DO ie = 1,dim  !ERIC: note, not valid for Euler 
          ! ASSUMPTION: TAU IS FROZEN
          user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
               - Spenal * dudn_diag(:)*tangent_coeff(:, ie)/eta_c  & !tangential :Euler  !ERIC:does d(1-n_x)/dn = 1 or 0?
               - Spenal3* dudn_diag(:)*tangent_coeff(:, ie)/eta_c ! & !tangential: Euler
               !+ penal*nu_n *(2.0_pr/u_prev(:,n_den)**3.0_pr*SUM(du(n_den, :, :)**2.0_pr,DIM=2)-u_prev(:,n_den)**-2.0_pr*SUM(d2u(n_den, :, :),DIM=2)) !ERIC: previous (incorrect) form
!!$               + (1.0_pr - tangent_coeff(:, ie))* penal*nu_n * norm(:,ie) /u_prev(:,n_den)*SUM(d2u_diagC(:,:),DIM=2) !artificial viscosity in non-conservative form
!!$          user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
!!$               - penal*(Unorm_prev(:,ie))/eta_b !&   !Normal velocity & Navier-Stokes
          user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &
               - (1.0_pr - tangent_coeff(:, ie))*penal/eta_b !&   !Normal velocity & Navier-Stokes
          user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs_diag((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) &  !density evolution condition
               - (1.0_pr - tangent_coeff(:, ie)) * Spenal *( dudn(n_den,:)/u_prev(:,n_den))/eta_c &
               - (1.0_pr - tangent_coeff(:, ie)) * Spenal3*( dudn(n_den,:)/u_prev(:,n_den))/eta_c 
       END DO
       
       !Momentum structure
       !- chi/eta_b * NormMomentum - chi/eta_c * d/dn(tangentialMomentum)
!!$        user_Drhs_diag(n_mom(i)) = user_Drhs_diag(n_mom(i)) - penal/eta_b*norm_coeff(:,i) - penal/eta_c * SUM(norm_coeff(:,:)*du_diag_upwind(:,:),DIM=2)*tangent_coeff(:,i)

       !Energy Equation
       user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) = user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) &
            - Spenal * dudn_diag(:)/eta_c   !convect energy (for Neumann/Robin temperature condition)
       
       user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) = user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) &
            - Spenal3* dudn_diag(:)/eta_c 
       
       
       !add on Neumann/Robin condition targets
       user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) = user_Drhs_diag((n_eng-1)*ng+1:n_eng*ng) &   ! cont eq penalization
            + Spenal  *cbvp_A/eta_c &
            + Spenal3 *cbvp_A/eta_c
       
       
       !Use conservative form
       
       DO i=1,dim
          vTemp(1:nwlt,i) = Spenal2   
       END DO
       
       CALL shift_by(vTemp, v_for, nwlt, 1)
       v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, nwlt, -1)
       v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)   !
       
       !Diffusion
       DO ie = 1,ne 
          IF( NOT(no_slip .AND. (ANY(n_mom==ie)) ) ) THEN  !skip velocity components for NS
             !       IF( NOT(NS .AND. (ANY(n_mom==ie)) ) ) THEN  !skip velocity components for NS
             shift = ng*(ie-1)
             !--Go through all Boundary points that are specified
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                IF(nloc > 0 ) THEN 
                   DO i = 1, dim
                      !user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + (1.0_pr-ABS(face(i)))*delta_Jmx* visc_factor_n*&
                      !                               Spenal2(iloc(1:nloc))*d2u(ie,iloc(1:nloc),i) ! No diffusion normal to the boundary
                      
                      user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *visc_factor_n&
                           !*MAX(9.0_pr*delta_Jmx/eta_b,0.1_pr/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*duFD(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(ie,iloc(1:nloc),i) )
                           *MAX(delta_Jmx/eta_c,1.0_pr)*(v_for(iloc(1:nloc),i)*du_diagF(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diagB(iloc(1:nloc),i) )
                      IF (ANY(n_mom == ie)) THEN
                         user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))* &
                              (1.0_pr - tangent_coeff(1:nloc, ie))* penal(1:nloc)*nu_n /u_prev(1:nloc,n_den)*d2u_diagC(1:nloc,i)
                      END IF
                   END DO
                END IF
             END DO
          END IF
       END DO
       
       !----------------Add curvature related adjustment for penalization terms
       !    IF ( .NOT.(NS) .AND. doCURV) THEN
       !       ! Calculate additional parameters we'll need to simplify equations-----------------------------------
       !       ! prev values
       !       DO i = 1, dim
       !          vel_tan_prev(:, i) = Utan_prev(:, i)/u_prev(:, n_den)     ! Actual tangential velocity components
       !          vel_norm_prev(:, i) = Unorm_prev(:, i)/u_prev(:, n_den)   ! Actual normal velocity components
       !          vel_void_prev(:, i) = u_prev(:, n_mom(i))/u_prev(:, n_den) ! Actual velocity components
       !       END DO
       !
       !       p_prev = (u_prev(:,n_eng)-0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2)/u_prev(:,n_den))*(MW_in(Nspec)-1.0_pr) !pressure
       !
       !       A_prev = SUM(Utan_prev**2.0_pr, DIM=2)/p_prev                                       ! A parameter, see pdf file for details
       !       DO i = 1, dim
       !          B_prev(:, i) = A_prev*vel_tan_prev(:, i)                                    ! B parameter, see pdf file for details
       !       END DO
       !       C_prev = SUM(Utan_prev*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)                        ! C parameter, see pdf file for details
       !       F_prev = A_prev*(SUM(vel_tan_prev**2.0_pr - doNORM*vel_norm_prev**2.0_pr, DIM=2))/2.0_pr ! F parameter, see pdf file for details
       !       ! perturbations
       !       DO i = 1, dim
       !          vel_tan(:, i) = (Utan(:, i)*u_prev(:, n_den) - Utan_prev(:, i)*ulc(:, n_den))/u_prev(:, n_den)**2.0_pr
       !          vel_norm(:, i) = (Unorm(:, i)*u_prev(:, n_den) - Unorm_prev(:, i)*ulc(:, n_den))/u_prev(:, n_den)**2.0_pr
       !          vel_void(:, i) = (ulc(:, n_mom(i))*u_prev(:, n_den) - u_prev(:, n_mom(i))*ulc(:, n_den))/u_prev(:, n_den)**2.0_pr
       !       END DO
       !       p = (ulc(:, n_eng) - 0.5_pr*(SUM(ulc(:, n_mom(1):n_mom(dim))*vel_void_prev + u_prev(:, n_mom(1):n_mom(dim))*vel_void, DIM=2)))*(MW_in(Nspec) - 1.0_pr)
       !       A = (2.0_pr*SUM(u_prev(:, n_mom(1):n_mom(dim))*ulc(:, n_mom(1):n_mom(dim)), DIM=2)*p_prev - SUM(u_prev(:, n_mom(1):n_mom(dim))*u_prev(:, n_mom(1):n_mom(dim)), DIM=2)*p)/p_prev**2.0_pr
       !       DO i = 1, dim
       !          B(:, i) = A*vel_tan_prev(:, i) + A_prev*vel_tan(:, i)
       !       END DO
       !       C = SUM(ulc(:, n_mom(1):n_mom(dim))*vel_tan_prev + u_prev(:, n_mom(1):n_mom(dim))*vel_tan, DIM=2)/(MW_in(Nspec) - 1.0_pr)
       !       F = A*SUM(vel_tan_prev**2.0_pr +(1.0_pr -2.0_pr*doNORM)*vel_norm_prev**2.0_pr,DIM=2)/2.0_pr + A_prev*SUM(vel_tan_prev*vel_tan + (1.0_pr -2.0_pr*doNORM)*vel_norm_prev*vel_norm,DIM=2)
       !       !-----------------------------------------------------------------------------------------------------
       !       curv(:) = 0.0_pr
       !       CALL c_diff_fast(norm, dn, d2n, j_lev, ng, meth_central, 10, dim, 1, dim)
       !       ! Calculating the curvature. PROBABLY NEED TO CREATE SEPARATE SUBROUTINE FOR SIMPLICITY!!!!
       !       DO i = 1, dim
       !          curv(:) = curv(:) + dn(i, :, i) ! Calculate the curvature
       !       END DO
       !       curv = Spenal*curv/eta_c ! Common term to simplify the equations, S*k/eta
       !       ! Add curvature to continuity
       !       user_Drhs((n_den-1)*ng+1:n_den*ng) = user_Drhs((n_den-1)*ng+1:n_den*ng) + curv*A
       !       ! Add curvature to momentum equation
       !       DO ie = 1,dim 
       !          user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) = user_Drhs((n_mom(ie)-1)*ng+1:n_mom(ie)*ng) + curv*B(:, ie)
       !       END DO
       !       ! Add curvature to energy equation
       !       user_Drhs((n_eng-1)*ng+1:n_eng*ng) = user_Drhs((n_eng-1)*ng+1:n_eng*ng) + curv*(C + F)
       !    END IF
       !-----------------------------------------------------------------------

    END IF
    !IF( do_Adp_Eps_Spatial_Evol ) &
    !CALL user_Drhs_diag__VT (user_Drhs_diag, du_prev_timestep, du, d2u, meth)

  END SUBROUTINE Brinkman_Drhs_diag

  SUBROUTINE Brinkman_read_input
  
       !use a vector method for speed (at expense of memory) 
       call input_logical ('meth_vect_diff',meth_vect_diff,'stop','use c_diff_fast_vector for forward/backward derivatives')
       
       !Type of obstacle
       call input_logical ('brinkman_penal',brinkman_penal,'stop','Brinkman penalization to be used')
       IF(.NOT.(brinkman_penal))   call input_logical ('vp',vp,'stop','volume penalization to be used')

       call input_logical ('no_slip',no_slip,'stop','no_slip: use the no slip condition on velocity')

       !obstacle inputs for distance function
       call input_real ('xw',xw,'stop', 'wedge apex')
       call input_real ('wa',wa,'stop', 'wedge angle (degree)')
       call input_real ('xsp',xsp,'stop', 'sphere center x')
       call input_real ('xe',xe,'stop', 'trapezoid')
       xsp_fixed = xsp
       ysp_fixed = ysp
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
       eta_b = 1.0_pr
       eta_c = 1.0_pr
       call input_real ('eta_b',eta_b,'stop',' penalization parameter') !also for volume penalization
       call input_real ('eta_c',eta_c,'stop',' penalization parameter for adiabatic conditions') !also for volume penalization
       
       call input_real ('porosity',porosity,'stop',' porosity for brinkman')

       !penalization control
        call input_logical ('doCURV',doCURV,'stop', 'If true use curvature adjustment')
        call input_real ('doNORM',doNORM,'stop', 'If true add terms with normal velocity')


       !eric's support parameters
       call input_integer ('delta_pts',delta_pts,'stop', 'Number of points to transition from convection to diffusion')
       call input_integer ('IB_pts',IB_pts,'stop', 'Number of points (distance) for convection inside of the immersed boundary')

       call input_real ('upwind_norm',upwind_norm,'stop', 'Normal-averaged upwind differencing thickness outside of interface.  < 0.0 to turn off')

       cbvp_A = 0.0_pr 
       cbvp_B = 0.0_pr 
       brinkman_temp = 1.0_pr 
       IF (vp)                call input_real ('cbvp_A',cbvp_A,'stop','cbvp_A:  For robin condition of the form dT/dn = AT+B')
       IF (vp)                call input_real ('cbvp_B',cbvp_B,'stop','cbvp_B:  For robin condition of the form dT/dn = AT+B')
       IF (brinkman_penal)    call input_real ('brinkman_temp',brinkman_temp,'stop','brinkman_temp:  Nondimensional obstacle temperature')
       !Only adiabatic condition for Euler
       IF(.NOT. no_slip) cbvp_A=0.0_pr
       IF(.NOT. no_slip) cbvp_B=0.0_pr
 
       call input_real ('visc_factor_n',visc_factor_n,'stop','visc_factor_n: multiplier on numerical viscosity for penalization stability on neumann terms')
       call input_real ('visc_factor_d',visc_factor_d,'stop','visc_factor_d: multiplier on numerical viscosity for penalization stability on dirichlet terms')

     END SUBROUTINE Brinkman_read_input
  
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
  USE equations_compressible
  USE freundBC 

  !
  ! case specific variables
  !
  REAL (pr), PROTECTED :: Re, Pra, Sc, Fr, Ma

  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Lxyz
  INTEGER :: n_var_pressure  ! start of pressure in u array
  INTEGER :: nmsk,n_util
  LOGICAL ::  saveUtil  !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: modczn

  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity

  REAL (pr) :: mesh_cluster_param 

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities

  REAL (pr) :: meanflow 
  REAL (pr) :: rhoL, pL, uL

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp

    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Shock Propagation on an open domain' 
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variables 
    CALL compressible_setup_pde

    IF (imask_obstacle) THEN
        CALL register_var( 'Mask',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( saveUtil) THEN 
        CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF


    CALL setup_mapping() 
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    !CALL set_exact( get_index('Pressure'), (/.TRUE.,.TRUE./) )  ! Set pressure as an exact solution

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask') 
    n_util = get_index('Utility') 
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(n_den) = .TRUE.
       n_var_hyper(n_mom(1:dim)) = .TRUE.
       n_var_hyper(n_eng) = .TRUE.
       IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(n_den) = .TRUE.
!       n_var_hyper_active(n_eng) = .TRUE.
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
    USE variable_mapping
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE variable_mapping
    USE penalization
    USE parallel 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr), DIMENSION(nlocal) :: perturb

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    ! Shock related params
    REAL (pr) :: EL, rhoR, pRR, ER, SSPEED
    REAL (pr) :: uR
    REAL (pr) :: shock_delta, shock_position 
    REAL (pr) :: hypdelta, alpha, beta 
    INTEGER :: j_shock

    x_phys(:,:) = user_mapping( x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

    rhoL =  1.0_pr
    uL =    2.0_pr
    uR =    0.0_pr
    pL =    1.0_pr
    shock_delta = 0.01_pr
    j_shock = j_mx
    shock_position = -1.0_pr

    EL = rhoL*uL**2/2.0_pr + pL/(gamm(1) - 1.0_pr)
    hypdelta = shock_delta*h(1, 1)/2.0_pr**(j_shock - 1) ! sometimes hypdelta is too high. NURLYBEK

    alpha = SQRT(rhoL)*(uL - uR); 
    beta = SQRT(1 + 16.0_pr*pL*gamm(1)/(alpha**2*(1.0_pr + gamm(1))**2))
    pRR = pL - 0.25_pr*alpha**2*(gamm(1) + 1.0_pr)*(beta - 1.0_pr)
    rhoR = rhoL*(4.0_pr*pL*gamm(1) - alpha**2*(1.0_pr + gamm(1))*(beta - 1.0_pr))/(2*(alpha**2*(gamm(1) - 1.0_pr) + 2*pL*gamm(1)))
    ER = rhoR*uR**2/2.0_pr + pRR/(gamm(1) - 1.0_pr)
    SSPEED = (uL - uR)*(3.0_pr - gamm(1) + (1.0_pr + gamm(1))*beta)/4.0_pr + uR

  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
  ELSE IF (IC_restart_mode .EQ. 0) THEN

       u(:,n_den) = rhoL + 0.5_pr*(rhoR - rhoL)*(1.0_pr + TANH((x_phys(:, 1) - shock_position)/hypdelta))!*0.5_pr*(1.0_pr - SIGN(1.0_pr, x_phys(:, 1) - shock))
       u(:,n_mom(1:dim)) = 0.0_pr
       u(:,n_mom(1)) = uL + 0.5_pr*(uR - uL)*(1.0_pr + TANH((x_phys(:, 1) - shock_position)/hypdelta))!*0.5_pr*(1.0_pr - SIGN(1.0_pr, x_phys(:, 1) - shock))
       u(:,n_mom(1)) = u(:,n_den) * u(:,n_mom(1)) 
       u(:,n_eng) = pL + 0.5_pr*(pRR - pL)*(1.0_pr + TANH((x_phys(:, 1) - shock_position)/hypdelta))!*0.5_pr*(1.0_pr - SIGN(1.0_pr, x_phys(:, 1) - shock))

       !w = project_U(w)

      u(:,n_eng)  = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + F_compress * u(:,n_eng)/(gamm(1) - 1.0_pr) 


     DO i = 1,dim + 2
        tmp1 = MINVAL(u(:,i))
        tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF(par_rank .EQ. 0) PRINT *, 'Initialize var', i, tmp1,tmp2
     END DO
             
     nwlt_max = nwlt
     CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
     IF(par_rank .EQ. 0 ) PRINT *, 'nwlt_max:', nwlt_max

  END IF

  ! Initialize Freund zone
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN
    freund_damping_target(1:2,1:dim,n_den)    = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(:)) = 0.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(1)) = meanflow 
    freund_damping_target(1:2,1:dim,n_eng)    = 0.5_pr*SUM(freund_damping_target(1:2,1:dim,n_mom(1:dim))**2.0_pr, DIM=3)/freund_damping_target(1:2,1:dim,n_den) &
                                                + freund_damping_target(1:2,1:dim,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
    freund_damping_active = .TRUE.  
  END IF
  IF ( use_freund_convect ) THEN 
    freund_convect_active = .TRUE.  
  END IF

  nwlt_total = nwlt
  CALL parallel_global_sum(INTEGER=nwlt_total) 
  IF (par_rank .EQ. 0) THEN
        PRINT *, '********************************************'
        PRINT *, '* j_lev = ',j_lev,        '  *' 
        PRINT *, '* nwlt  = ', nwlt_total,  '  *' 
        PRINT *, '********************************************'
  END IF

 
END SUBROUTINE user_initial_conditions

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
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   
    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
 
    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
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
                IF( face(1) .EQ. -1  ) THEN  !Xmin, inflow
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim) .OR. ie==n_den .OR. ie==n_eng ) THEN   
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   !Dirichlet conditions
                   END IF
                ELSE IF(dim >  1 .AND. face(2) == 1 ) THEN         !Ymin and Ymax
                   IF (n_mom(2) == ie) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   ! Dirichlet
                   ELSE
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)   !Neuman conditions
                   END IF
                ELSE IF(dim >  1 .AND. face(2) == -1) THEN         !Ymin and Ymax
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)   !Neuman conditions
                   IF(ie == n_mom(2)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))                                     ! Dirichlet: no penetration
                   ELSE IF( ie == n_mom(1) .OR. ( ie > n_mom(2) .AND. ie <= n_mom(dim) ) ) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   ! Dirichlet: no slip
                   ELSE IF(ie == n_den) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)   !Neuman conditions: adiabatic + no separation
                   ELSE IF(ie == n_eng) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)   !Neuman conditions: adiabatic + no separation
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used

    INTEGER :: ie, i, ii, shift, denshift

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    denshift = nlocal*(n_den-1)

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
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
                IF( face(1) .EQ. -1  ) THEN  !Xmin, inflow                   
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim) .OR. ie==n_den .OR. ie==n_eng ) THEN  !Momentums
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                    !Dirichlet conditions
                   END IF
                ELSE IF(dim >  1 .AND. face(2) == 1) THEN                !Ymin and Ymax
                   IF (n_mom(2) == ie) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                    !Dirichlet conditions
                   ELSE
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)   !Neuman conditions
                   END IF
                ELSE IF(dim >  1 .AND. face(2) == -1) THEN                !Ymin and Ymax
                   Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)   !Neuman conditions
                   IF(ie == n_mom(2)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                                     ! Dirichlet: no penetration
                   ELSE IF( ie == n_mom(1) .OR. ( ie > n_mom(2) .AND. ie <= n_mom(dim) ) ) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) Lu_diag(shift+iloc(1:nloc)) = 1.0_pr   ! Dirichlet: no slip
                   ELSE IF(ie == n_den) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)   !Neuman conditions: adiabatic + no separation
                   ELSE IF(ie == n_eng) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)   !Neuman conditions: adiabatic + no separation
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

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
    REAL (pr) :: p_bc

    denshift=nlocal*(n_den-1)

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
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
                IF( face(1) .EQ. -1  ) THEN  !Xmin, inflow
                   IF(ie == n_mom(1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoL * uL 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_den) THEN
                      rhs(shift+iloc(1:nloc)) = rhoL 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.5_pr * uL * uL + F_compress*pL/(gamm(1) - 1.0_pr)  
                   END IF
                ELSE IF(dim >  1 .AND. face(2) == 1) THEN         !Ymin and Ymax
                   IF (n_mom(2) == ie) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr            ! Dirichlet
                   ELSE
                      rhs(shift+iloc(1:nloc)) = 0.0_pr            !Neuman conditions
                   END IF
                ELSE IF(dim >  1 .AND. face(2) == -1) THEN        !Ymin and Ymax
                   rhs(shift+iloc(1:nloc)) = 0.0_pr                                        !Neuman conditions
                   IF(ie == n_mom(2)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr                                     ! Dirichlet: no penetration
                   ELSE IF( ie == n_mom(1) .OR. ( ie > n_mom(2) .AND. ie <= n_mom(dim) ) ) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) rhs(shift+iloc(1:nloc)) = 0.0_pr   ! Dirichlet: no slip
                   ELSE IF(ie == n_den) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions: adiabatic + no separation
                   ELSE IF(ie == n_eng) THEN
                      WHERE( x(iloc(1:nloc),1) >= 0.0 ) rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions: adiabatic + no separation
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs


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

  END FUNCTION user_chi

  FUNCTION user_mapping ( xlocal, nlocal, t_local )
    USE curvilinear
    USE curvilinear_mesh
    USE error_handling 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim) :: xlocal, user_mapping
    INTEGER :: idim 

    user_mapping(:,1:dim) = xlocal(:,1:dim)

    ! Tensorial stretching 
    DO idim = 1,dim
      IF( transform_dir(idim).EQ.1)user_mapping(:,:) = channel_sinh( user_mapping, nlocal, mesh_cluster_param, idim )
    END DO

  END FUNCTION user_mapping

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    INTEGER, PARAMETER :: meth = HIGH_ORDER

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 
    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF ( use_freund_damping ) CALL freund_damping_drhs( user_Drhs, u_p, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs( user_Drhs, u_p, u_prev, j_lev ) 

    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic(u_p,ng,user_Drhs)
    END IF

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    INTEGER :: ie, shift

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )
    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF


  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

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
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag

  END SUBROUTINE user_stats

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
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: YR, gammR  ! temporary calculation quantities 

    CALL compressible_read_input()
    CALL freund_read_input()  

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    call input_real ('meanflow',meanflow,'stop',' meanflow: mean flow velocity')

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')



    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
     
    ! channel clow mesh stretchin
    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers')
 
    IF (par_rank.EQ.0) THEN
       PRINT *, 'Using Re=', Re     
    END IF

    CALL set_F_compress( 1.0_pr/Ma**2 / gamm(1) )
    ! Set properties
    DO i = 1, Nspec
       IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       ! All molecular weights set equal
       !CALL set_thermo_props( 1.0_pr, 1.0_pr/MW_in(i) * gamm_loc(i)/(gamm_loc(i)-1.0_pr), gamm_loc(i), i )  ! To consistantly initialize derived thermo properties 
       CALL set_thermo_props( 1.0_pr/MW_in(i) * gamm(i)/(gamm(i)-1.0_pr), 1.0_pr/MW_in(i), i )  ! To consistantly initialize derived thermo properties 
    END DO

    ! Intermediate quantities for calculating diffusivity
    IF( ALLOCATED( YR ) ) DEALLOCATE( YR )
    IF( ALLOCATED( gammR ) ) DEALLOCATE( gammR )
    ALLOCATE( YR(1:Nspec), gammR(1:Nspec) )
    YR(:) = MW_in(:) / SUM(MW_in(1:Nspec))                                   
    IF( Nspec .GT. 1 ) YR(Nspec) = 1.0_pr - SUM(YR(1:Nspecm)) ! higher accuracy
    gammR = SUM(cp_in(:)*YR(:))/( SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)) )   
    DO i = 1, Nspec
       CALL set_dynamic_viscosity( 1.0_pr/Re, i )
       CALL set_conductivity( 1.0_pr/Re/Pra*gammR(i)/(gammR(i)-1.0_pr), i )   
       CALL set_diffusivity( 1.0_pr/Re/Sc, i )
    END DO
    print *, 'gammR',gammR
    print *, 'YR',YR
    DEALLOCATE( YR )
    DEALLOCATE( gammR )


    print *, 'f_comp',F_compress
    print *, 'cp',cp_in
    print *, 'cv',cv_in
    print *, 'R',R_in
    print *, 'mu_in',mu_in
    print *, 'kk_in',kk_in
    print *, 'bd_in',bd_in
    print *, 'gamma',gamm
    print *, 'MW',MW_in
    
     IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))

     !pi=4.0_pr*ATAN(1.0_pr)
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)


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
    USE variable_mapping 
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j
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

    LOGICAL :: dummy(1:n_var)
 
    IF (saveUtil) THEN
      CALL user_exact_soln ( s_ij(:,1), nwlt,  t_local, dummy) 
      u(:,n_util) = s_ij(:,1) 
    END IF
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )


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
             cczn = MINVAL(SQRT(gamm/MW_in/Ma**2))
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


  END SUBROUTINE user_additional_vars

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
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    LOGICAL  , SAVE :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       CALL compressible_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       CALL curv_mesh_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal

    INTEGER                    :: i, idim
    REAL (pr), DIMENSION(nwlt,dim) :: cfl
    REAL (pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr)                  :: min_h
    REAL (pr) :: min_w, max_w
    REAL (pr) :: inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)

    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
      cfl_out = MAX( cfl_out, freund_cal_cfl() )
    END IF 


    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       !PRINT *, 'BL pts = ', 1.0_pr/((Re)**0.5_pr*min_h)
       IF(dim .EQ.3)PRINT *, 'min/max w = ',min_w, max_w
       PRINT *, '**********************************************************'
       
    END IF
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc
  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    user_sound_speed(:) = calc_speed_of_sound( u, nwlt, neq )

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    USE variable_mapping
    IMPLICIT NONE

    CALL compressible_pre_process() 

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

    CALL compressible_post_process() 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 


  END SUBROUTINE user_post_process

END MODULE user_case

