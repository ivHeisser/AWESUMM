!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$

 !-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
#define TREE_NODE_POINTER_STYLE_C
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
#define TREE_NODE_POINTER_STYLE_F
#else
#error Please define correct TREE_VERSION
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!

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
  USE URANS_compressible 
  USE error_handling 
  USE VT                      ! Spatial Adaptive Epsilon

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

  LOGICAL :: use_rans_ic

  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity

  LOGICAL :: mesh_clustering
  REAL (pr) :: BL_cluster_param, azimuth_cluster_param 

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities

  INTEGER :: curv_id ! curve id for data extraction during post-process. 1 - over the wall; 2 - in the wake along the central line; 3 - lateral wake profile x/D=3; 4 - lateral wake profile x/D=6.

  LOGICAL :: spanwiseAvg

  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: h_phys ! grid spacing in the physical domain

  INTEGER :: n_rad
  LOGICAL :: radius_adapt, saveradius
  REAL (pr) :: radius_adapt_scale

  LOGICAL :: init_user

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
       PRINT * ,'CASE: External flow around a 2D cylinder' 
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variables 
    CALL compressible_setup_pde
    CALL compressible_setup_mean

    IF (imask_obstacle) THEN
        CALL register_var( 'Mask',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( saveUtil) THEN 
        CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      IF (radius_adapt) THEN
        CALL register_var( 'radius',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=saveradius, req_restart=.FALSE. )
      END IF
    END IF

    !Use variable thresholding
    CALL setup_VT

    CALL setup_mapping() 
    CALL finalize_setup_VT
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean
    !CALL set_exact( get_index('Pressure'), (/.TRUE.,.TRUE./) )  ! Set pressure as an exact solution

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask') 
    n_util = get_index('Utility') 

    n_rad = get_index('radius')
    IF (radius_adapt) THEN
      scaleCoeff(n_rad) = radius_adapt_scale
    END IF
    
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
       
       ! URANS variables (does not work for now)
!       IF(sgsmodel > sgsmodel_max) THEN
        IF(sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) THEN
          n_var_hyper = .FALSE.
!!$          IF( n_mvort > 0 ) THEN
!!$             n_var_hyper(n_mvort) = .TRUE.
!!$          ELSE
!!$             n_var_hyper(n_var_K) = .TRUE.
!!$             n_var_hyper(n_var_W) = .TRUE.
!!$          END IF
          n_var_hyper(n_var_K) = .TRUE.
          n_var_hyper(n_var_W) = .TRUE.
          n_var_hyper_active = .FALSE.
          n_var_hyper_active(n_var_K) = .TRUE.
          n_var_hyper_active(n_var_W) = .TRUE.
       ELSEIF(sgsmodel == compressible_SA) THEN
          n_var_hyper(n_var_MT) = .TRUE.
          n_var_hyper_active = .FALSE.
          n_var_hyper_active(n_var_MT) = .TRUE.
       END IF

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

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(nlocal) :: radius ! radial coordinate
   
  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE variable_mapping
    USE penalization
    USE parallel 
    USE db_tree
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k, i_field, imin, io, proc
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER              :: j_df, wlt_type
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr), DIMENSION(nlocal) :: distance 
    REAL (pr) :: delta_min

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    REAL (pr), DIMENSION(nlocal) :: temp, props

    REAL (pr), PARAMETER :: PI = 3.141592653589793_pr

    LOGICAL, SAVE :: init_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: xx_phys ! 2D external coords w/ number of grid points equals to nxyz(1:2) at j_mx. 
    INTEGER, SAVE :: nxyz_j_mx(1:2)
    INTEGER :: nxyz0(1:2), ixyz(dim), step, inwlt(1), n_int_soln

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    x_phys(:,:) = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

  CALL nearest_wall_dist(nlocal, distance)

  CALL get_local_h_phys (nlocal)
  CALL determine_deltamin(nlocal, delta_min)

  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
!     IF ( sgsmodel > sgsmodel_max .AND. IC_restart_mode .EQ. 3) THEN
!        distance(:) = SQRT( SUM( x_phys(:,1:2)**2, DIM=2 ) ) - xyzlimits(1,1) !Assumes cylinder, not sphere 
!        u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
!        u(:,n_var_W) = Kdiss_init+(80.0_pr*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
!        IF(par_rank.EQ.0) PRINT *, IC_restart_mode,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
!     END IF

     ! Initialize URANS variables ( Ksgs_wall = 0, Kdiss_wall = 80*mu/delta_n**2 ) 
     IF ( sgsmodel > sgsmodel_max .AND. use_rans_ic ) THEN
!     IF ( sgsmodel > sgsmodel_max ) THEN
      IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
        u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
        u(:,n_var_W) = Kdiss_init + (80.0_pr*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
        IF(par_rank.EQ.0) PRINT *,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
      ELSEIF ( sgsmodel == compressible_SA ) THEN
!        u(:,n_var_MT) = mutil_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
!        IF(par_rank.EQ.0) PRINT *,'mutil_init:', mutil_init
        temp(:) = (u(:,n_eng)-0.5_pr*SUM(u(:,n_mom(1):n_mom(dim))**2,DIM=2)/u(:,n_den))/cv_in(Nspec)/u(:,n_den)/F_compress
        ! constant viscosity
        props(:) = mu_in(Nspec)  ! Nspec=1
        ! variable viscosity
        IF ( viscmodel .EQ. viscmodel_sutherland ) THEN  ! mu_in*(1.0_pr+sutherland_const)/(v(:,dimp1)+sutherland_const)*(v(:,dimp1))**(1.5_pr)
           props(:) = mu_in(Nspec) * calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
        END IF
        DO j = 1, j_lev
           i_p_face(0) = 1
           DO i=1,dim
              i_p_face(i) = i_p_face(i-1)*3
           END DO
           DO face_type = 0, 3**dim - 1
              face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
              IF( face(1) .EQ. -1  ) THEN  ! y_min (radius_min) face, i.e. solid wall
                 DO wlt_type = MIN(j-1,1),2**dim-1
                    DO j_df = j, j_lev
                       DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                          i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                          u(i,n_var_MT) = 0.0_pr
                       END DO
                    END DO
                 END DO
              ELSE                                                         !other locations
                 DO wlt_type = MIN(j-1,1),2**dim-1
                    DO j_df = j, j_lev
                       DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                          i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                          CALL iteration(u(i,n_var_MT), u(i,n_var_MTB), props(i), func, dfunc)
                       END DO
                    END DO
                 END DO
              END IF
           END DO
        END DO
      END IF
     END IF
  ELSE IF (IC_restart_mode .EQ. 0) THEN

     IF (init_user) THEN

     IF (dim .EQ. 3) THEN
       n_int_soln = n_integrated - 1
     ELSE IF (dim .EQ. 2) THEN
       n_int_soln = n_integrated
     END IF

     IF (init_flag) THEN
        nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
        ALLOCATE(xx_phys((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)),n_int_soln))
        xx_phys=0.0_pr

        IF (par_rank .EQ. 0) THEN 
           OPEN(537, FILE='solutions_2d.dat', STATUS='OLD', FORM='UNFORMATTED', READONLY, POSITION='REWIND', IOSTAT=io)
           IF (io /= 0) THEN
              print *, 'io = ', io
              CALL error( 'Error occurs when opening coords_2d.dat' ) 
           END IF
           READ(537) nxyz0(1:2)
           print *, 'Reading 2D solutions ...'
           print *, 'nxyz0(1:2): ', nxyz0(1:2), 'nxyz(1:2)+1-prd(1:2) at j_mx: ', nxyz_j_mx(1:2)+1-prd(1:2)
           IF (nxyz0(1)/=(nxyz_j_mx(1)+1-prd(1)) .OR. nxyz0(2)/=(nxyz_j_mx(2)+1-prd(2))) &
                 CALL error( 'Number of external grid points should be consistent with nxyz(j_mx).' )

           DO ie = 1,n_int_soln
             READ(537)((xx_phys(i+(nxyz_j_mx(1)+1-prd(1))*(j-1),ie),i=1,(nxyz_j_mx(1)+1-prd(1))),j=1,(nxyz_j_mx(2)+1-prd(2)))
           END DO
           CLOSE(537, STATUS='KEEP')

        END IF
        DO ie = 1,n_int_soln
          CALL parallel_vector_sum( REAL = xx_phys(1:((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2))),ie), LENGTH = (nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)) )
        END DO
        init_flag = .FALSE.
     END IF !init_flag

     DO proc = par_rank, par_rank !0, par_size-1
        DO j = 1, j_mx
           DO face_type = 0, 3**dim - 1
              DO wlt_type = MIN(j-1,1),2**dim-1
                 CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                 IF(ii > 0) THEN

                    DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                       CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom(3))   = 0.0_pr 
                       u(i,n_eng)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       IF (sgsmodel == compressible_SA) u(i,n_var_MT)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                       IF (sgsmodel == compressible_KOME) THEN 
                         u(i,n_var_K)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                         u(i,n_var_W)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),6) 
                       END IF
                       CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                       c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                       i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                       CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                       u(i,n_den)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                       u(i,n_mom(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                       IF (dim .EQ. 3) u(i,n_mom(3))   = 0.0_pr 
                       u(i,n_eng)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                       IF (sgsmodel == compressible_SA) u(i,n_var_MT)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                       IF (sgsmodel == compressible_KOME) THEN 
                         u(i,n_var_K)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),5) 
                         u(i,n_var_W)   = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),6) 
                       END IF
                       CALL DB_get_next_type_level_node (c_pointer)
#endif
                    END DO

                 END IF
              END DO
           END DO
        END DO
     END DO

     ELSE ! init_user

     ! Quiescent field

     !Set Density
     u(:,n_den)              = 1.0_pr

     !Set Background Momentum
     DO i=1,dim
        u(:,n_mom(i)) = 0.0_pr
     END DO

     ! Add mean flow damped to the boundary conditions
     ! For cylindrical coordinates
     !distance(:) = SQRT( SUM( x_phys(:,1:2)**2, DIM=2 ) ) - xyzlimits(1,1) !Assumes cylinder, not sphere 
     IF( dim .EQ. 2 )u(:,n_mom(1)) = TANH( ( 1.0_pr + 0.10_pr * SIN( x(:,2) )  ) * distance(:) )  ! Asymmetric distribution to encourace initiation of shedding for 2D laminar case 
     IF( dim .EQ. 3 )u(:,n_mom(1)) = TANH( ( 1.0_pr &
                  + 0.07_pr * SIN( x(:,2) + 6.0_pr * PI * x(:,3)/(xyzlimits(2,3)-xyzlimits(1,3)) ) &
                  + 0.05_pr * COS( x(:,2) + 2.0_pr * PI * x(:,3)/(xyzlimits(2,3)-xyzlimits(1,3)) ) &
                  ) * distance(:) )  ! Asymmetric distribution to encourace initiation of shedding for 2D laminar case 
    
     u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 

     ! Initialize URANS variables ( Ksgs_wall = 0, Kdiss_wall = 80*mu/delta_n**2 ) 
!     IF ( sgsmodel > sgsmodel_max ) THEN
      IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
        u(:,n_var_K) = Ksgs_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_n))
        u(:,n_var_W) = Kdiss_init + (80.0_pr*mu_in(Nspec)/(delta_n**2)-Kdiss_init)*EXP(-1.0_pr*distance(:)/delta_n)
        IF(par_rank.EQ.0) PRINT *,'Ksgs_init and Kdiss_init:', Ksgs_init, Kdiss_init
      ELSEIF ( sgsmodel == compressible_SA ) THEN
        u(:,n_var_MT) = mutil_init*(1.0_pr-EXP(-1.0_pr*distance(:)/delta_min))
        IF(par_rank.EQ.0) PRINT *,'mutil_init:', mutil_init
     END IF

     END IF ! init_user

     !Set species
     IF (Nspec>1) u(:,n_spc(:)) = 0.0_pr


     idim = dim + 2
     !IF ( sgsmodel > sgsmodel_max ) idim = idim + 2
     IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
        idim = idim + 2
     ELSEIF ( sgsmodel == compressible_SA ) THEN
        idim = idim + 1
     END IF
     DO i = 1, idim
        tmp1 = MINVAL(u(:,i))
        tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF(par_rank .EQ. 0) PRINT *, 'Initialize var', i, tmp1,tmp2
     END DO
             
     nwlt_max = nwlt
     CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
     IF(par_rank .EQ. 0 ) PRINT *, 'nwlt_max:', nwlt_max

     ! Initialize Cf and Yplus fields
     IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN
       u(:, n_var_cf) = 0.0_pr
       u(:, n_var_yPlus) = 0.0_pr
     END IF

     ! Initialize fd for DDES model
     IF ( sgsmodel > sgsmodel_max .AND. user_DDES) u(:, n_var_fd) = 0.0_pr

     ! Initialize fd for IDDES model
     IF ( sgsmodel > sgsmodel_max .AND. user_IDDES) THEN 
        u(:, n_var_fdt) = 0.0_pr
        u(:, n_var_fB) = 0.0_pr
        u(:, n_var_fe) = 0.0_pr
        u(:, n_var_fd_tilde) = 0.0_pr
     END IF

  END IF

  ! Initialize Freund zone
  IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()

  IF ( use_freund_damping ) THEN
    freund_damping_target(1:2,1:dim,n_den)    = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(:)) = 0.0_pr 
    freund_damping_target(1:2,1:dim,n_mom(1)) = 1.0_pr 
    freund_damping_target(1:2,1:dim,n_eng)    = 0.5_pr*SUM(freund_damping_target(1:2,1:dim,n_mom(1:dim))**2.0_pr, DIM=3)/freund_damping_target(1:2,1:dim,n_den) &
                                                + freund_damping_target(1:2,1:dim,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
    ! URANS variables
    !IF ( sgsmodel > sgsmodel_max ) THEN
    IF ( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      freund_damping_target(1:2,1:dim,n_var_K) = Ksgs_init
      freund_damping_target(1:2,1:dim,n_var_W) = Kdiss_init
    ELSEIF ( sgsmodel == compressible_SA ) THEN
      freund_damping_target(1:2,1:dim,n_var_MT) = mutil_init
    END IF

    freund_damping_active = .TRUE.  
  END IF
  IF ( use_freund_convect ) THEN 
    freund_convect_active = .TRUE.  
  END IF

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

  SUBROUTINE nearest_wall_dist(nlocal, distance)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    INTEGER :: idim

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(nlocal)      :: distance

    x_phys(:,:) = user_mapping(x, nlocal, t )
    ! Nearest wall distance field

    IF(DIM .GE. 2) THEN

    ! For cylindrical coordinates
    distance(:) = SQRT( SUM( x_phys(:,1:2)**2, DIM=2 ) ) - xyzlimits(1,1) !Assumes cylinder, not sphere 

    ELSE
      CALL error( 'Wall distance is only applicable to DIM = 2 or 3.' )
    END IF
  END SUBROUTINE nearest_wall_dist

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
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)

    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the URANS module is not set up for multiple species, requires modification'
       STOP
    END IF 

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
                IF( face(1) .EQ. -1  ) THEN  ! y_min (radius_min) face
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      ! For multi species implementation, will need to average for cv
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    ! Dirichlet condition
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

    INTEGER :: ie, i, ii, shift, denshift

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    denshift = nlocal*(n_den-1)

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
                IF( face(1) .EQ. -1  ) THEN 
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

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

    REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland
    REAL (pr) :: delta_min
    REAL (pr) :: tmp1, tmp2

    denshift=nlocal*(n_den-1)

    !CALL determine_deltamin(nlocal,delta_min)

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
                IF( face(1) .EQ. -1  ) THEN              
                   IF(ie == n_mom(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   ! URANS equations
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_K) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_K) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
                   !ELSE IF(sgsmodel > sgsmodel_max .AND. ie == n_var_W) THEN
                   ELSE IF( (sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET) .AND. ie == n_var_W) THEN
                      rhs(shift+iloc(1:nloc)) = 80.0_pr*mu_in(Nspec)/(delta_n**2)      ! wall level (delta_n by input)
                      ! variable viscosity
                      IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
                         temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
                         ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
                         local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
                         rhs(shift+iloc(1:nloc)) = rhs(shift+iloc(1:nloc)) * local_sutherland( iloc(1:nloc) )
                      END IF
                   ELSE IF( sgsmodel == compressible_SA .AND. ie == n_var_MT) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr                   ! wall level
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

  FUNCTION user_mapping (xlocal, nlocal, t_local )
    USE curvilinear
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping 

    REAL (pr) :: R1, R2, R3, R4
    ! ******************** Moin and Beaudan 1994 *****************
    REAL (pr), DIMENSION (nlocal) :: theta_0_field,theta_1_field 
    REAL (pr), DIMENSION (nlocal) :: support 

    ! Theta indicates locations of intersaction on cylinder and far-field boundary
    !REAL (pr), PARAMETER :: theta_1=0.3490658503988659_pr, theta_0=1.4835298641951802_pr
    !REAL (pr), PARAMETER :: U_0=-2.0_pr, exp_param=10.0_pr
    REAL (pr), PARAMETER :: theta_1=0.3490658503988659_pr, theta_0=1.3089969389957472_pr
    REAL (pr), PARAMETER :: U_0=-2.0_pr, exp_param=10.0_pr
    REAL (pr), PARAMETER :: PI = 3.14159265358979323846_pr 

    REAL (pr), PARAMETER :: A_param = PI*(-theta_0 + theta_1) /( 2.0_pr*(PI-theta_0)**3*theta_0)
    REAL (pr), PARAMETER :: B_param = 3.0_pr*PI**2*(theta_0 - theta_1) /( 2.0_pr*(PI-theta_0)**3*theta_0)
    REAL (pr), PARAMETER :: C_param = ( 6.0_pr*PI**2*theta_0**2 - 2.0_pr*PI**3*theta_1 + 2.0_pr*theta_0**3*theta_1 - 3.0_pr*PI* theta_0**2*(theta_0+theta_1) ) /( 2.0_pr*(-PI+theta_0)**3*theta_0)
    REAL (pr), PARAMETER :: D_param = PI*(3.0_pr*PI - 2.*theta_0)*theta_0*(theta_0-theta_1)/( 2.0_pr*(PI-theta_0)**3)

    ! Radial stretching params
    REAL (pr), PARAMETER :: s_wall = 1.2_pr, &                ! Stretching factor for the wall region
                            s_wake = 1.01_pr, &                ! Stretching factor for the wake region
                            psi_wall = 0.1_pr, &                ! fraction of the  computational domain in the 'wall' region for radial stretching
                            radial_trans_param = 50.0_pr      ! Parameter controlling transition from wall to wake stretching 
    REAL(pr) :: stretch_const
    ! ******************** Moin and Beaudan 1994 *****************

    ! ******************** Moin and Beaudan 1994 revised *****************
!    REAL (pr), PARAMETER :: theta0 = 75.0_pr/180.0_pr*pi, &
!                            theta1 = 20.0_pr/180.0_pr*pi, &
!                            U_0 = -2.0_pr
!
!    ! Radial stretching params
!    REAL (pr), PARAMETER :: s_wall = 1000000.0_pr, & !20000.0_pr, &                ! Stretching factor for the wall region, Dr(i+1)/Dr(i) = s_wall^(1/nx)
!                            s_wake = 1.01_pr, &                ! Stretching factor for the wake region
!                            psi_wall = 0.56_pr, & !0.5_pr, &                ! fraction of the  computational domain in the 'wall' region for radial stretching
!                            radial_trans_param = 50.0_pr      ! Parameter controlling transition from wall to wake stretching 
!    REAL(pr) ::             phi_wall                          ! fraction of azimuthal points in the 'envelope of the wake'
!    REAL(pr) :: stretch_const, x_tmp, t_tmp, tmp1, tmp2, frac
!
!    REAL(pr), ALLOCATABLE, DIMENSION(:) :: support
!    REAL (pr), SAVE :: R5, R6
!    INTEGER, SAVE :: nxyz_j_mx(1:2)
!    REAL(pr), ALLOCATABLE, DIMENSION(:), SAVE :: theta_wake, rad
!    LOGICAL, SAVE :: header_flag = .TRUE.
!    INTEGER :: i, imin
    ! ******************** Moin and Beaudan 1994 revised *****************

    user_mapping(:,1:dim) = xlocal(:,1:dim)


    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN 
      R1 = MINVAL( user_mapping(:,1) )
      R2 = MAXVAL( user_mapping(:,1) )
      CALL parallel_global_sum(REALMINVAL=R1)
      CALL parallel_global_sum(REALMAXVAL=R2)

      R3 = MINVAL( user_mapping(:,2) )
      R4 = MAXVAL( user_mapping(:,2) )
      CALL parallel_global_sum(REALMINVAL=R3)
      CALL parallel_global_sum(REALMAXVAL=R4)

      ! ******************** Moin and Beaudan 1994 *****************
      ! Radial distribution 
      stretch_const = 1.0_pr + (R2-1.0_pr)/(1.0_pr - s_wake)
      support = 0.5_pr - 0.5_pr * TANH( radial_trans_param*(user_mapping(:,1) - (psi_wall*(R2-R1)+R1)  ) )
      !user_mapping(:,1) = 1.0_pr + (R2 - 1.0_pr)*( 1.0_pr - stretch_factor )/( 1.0_pr - s_wake )
      !user_mapping(:,1) = 1.0_pr + (R2 - 1.0_pr)*( 1.0_pr - stretch_factor )/( 1.0_pr - s_wake )
      user_mapping(:,1) = ( stretch_const - (stretch_const-R1)*EXP( (user_mapping(:,1)-R1 )/( R2-R1) * log(s_wall) ) ) * support &
          + ( ( - (stretch_const-R1)*EXP( psi_wall * log(s_wall))*log(s_wall)  )*( (user_mapping(:,1)-R1 )/( R2-R1) - psi_wall ) + stretch_const - (stretch_const-R1)*EXP( psi_wall * log(s_wall) ) )*(1.0_pr - support)
      ! normalize into a parameter
      !user_mapping(:,1) = R1 * exp( ( user_mapping(:,1)-R1 )/( R2-R1) * log(R2/R1) ) 
      R1 = MINVAL( user_mapping(:,1) )
      R2 = MAXVAL( user_mapping(:,1) )
      CALL parallel_global_sum(REALMINVAL=R1)
      CALL parallel_global_sum(REALMAXVAL=R2)
      ! Normalize into a parameter [0 1]
      user_mapping(:,1) = ( user_mapping(:,1) - R1 ) / (R2-R1) 

      ! Azimuthal stretching params
      theta_0_field = user_mapping(:,2) ! ERIC: can replace with a direct reference to x (computational coordinates) 

      WHERE( theta_0_field .LE. theta_0)
        theta_1_field = ( theta_1/theta_0 * theta_0_field )
      ELSE WHERE( theta_0_field .GE. 2.0_pr * PI - theta_0)
        theta_1_field = ( theta_1/theta_0 * theta_0_field + 2.0_pr * PI * ( 1.0_pr - theta_1 / theta_0 ) )
      ELSEWHERE
        theta_1_field = ( A_param*theta_0_field*theta_0_field*theta_0_field + B_param*theta_0_field*theta_0_field + C_param*theta_0_field + D_param ) 
                    !+ ( (PI-theta_1)/(PI-theta_0) * user_mapping(:,2) + theta_1 - (PI-theta_1)/(PI-theta_0) * theta_0 )        * (1.0_pr - support1 - support2 )&
      END WHERE

      user_mapping(:,2) = (R2 * SIN(theta_1_field) - R1*SIN(theta_0_field(:)) + U_0*SIN(theta_0_field(:))) & 
          *user_mapping(:,1)*user_mapping(:,1) &
          - U_0*SIN(theta_0_field(:))*user_mapping(:,1) + R1*SIN(theta_0_field(:))
      user_mapping(:,1) = (R2 * COS(theta_1_field) - R1*COS(theta_0_field(:)) + U_0*COS(theta_0_field(:)))*user_mapping(:,1)*user_mapping(:,1) - U_0 *COS(theta_0_field(:))* user_mapping(:,1) + R1*COS(theta_0_field(:)) 
      ! ******************** Moin and Beaudan 1994 *****************

      ! ******************** Moin and Beaudan 1994 revised *****************
!
!      stretch_const = 1.0_pr + (R2-1.0_pr)/(1.0_pr - s_wake)
!
!      !calculating non-adaptive radial coodinates rad and corresponding
!      !azimuthal coordinates theta_wake along the curve 'envelope of the wake'
!      IF (header_flag) THEN
!
!        nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
!        ALLOCATE(rad(nxyz_j_mx(1)+1-prd(1)))
!        ALLOCATE(theta_wake(nxyz_j_mx(1)+1-prd(1)))
!
!        DO i = 1, nxyz_j_mx(1)+1-prd(1)
!          rad(i) = (R2-R1)/nxyz_j_mx(1)*(i-1) + R1
!        END DO
!
!        IF(ALLOCATED(support)) DEALLOCATE(support); ALLOCATE(support(nxyz_j_mx(1)+1-prd(1)))
!        support = 0.5_pr - 0.5_pr * TANH( radial_trans_param*(rad(1:nxyz_j_mx(1)+1-prd(1)) - (psi_wall*(R2-R1)+R1)  ) )
!        rad(1:nxyz_j_mx(1)+1-prd(1)) = ( stretch_const - (stretch_const-R1)*EXP( (rad(1:nxyz_j_mx(1)+1-prd(1))-R1 )/( R2-R1) * log(s_wall) ) ) * support &
!            + ( ( - (stretch_const-R1)*EXP( psi_wall * log(s_wall))*log(s_wall)  )*( (rad(1:nxyz_j_mx(1)+1-prd(1))-R1 )/( R2-R1) - psi_wall ) &
!              + stretch_const - (stretch_const-R1)*EXP( psi_wall * log(s_wall) ) )*(1.0_pr - support)
!
!        R5 = MINVAL(rad(1:nxyz_j_mx(1)+1-prd(1)))
!        R6 = MAXVAL(rad(1:nxyz_j_mx(1)+1-prd(1)))
!
!        DO i = 1, nxyz_j_mx(1)+1-prd(1)
!            CALL iteration_wake(t_tmp, func_wake, dfunc_wake, R5, R6, theta0, theta1, U_0, rad(i))
!            x_tmp = (R6*COS(theta1) - R5*COS(theta0) + U_0*COS(theta0))*t_tmp**2 - U_0*COS(theta0)*t_tmp + R5*COS(theta0)
!            !y_tmp = (R6*SIN(theta1) - R5*SIN(theta0) + U_0*SIN(theta0))*t_tmp**2 - U_0*SIN(theta0)*t_tmp + R5*SIN(theta0)
!            theta_wake(i) = acos(x_tmp/rad(i))
!        END DO
!        header_flag = .FALSE.
!      END IF
!
!      !calculating adaptive radial coodinates
!      IF(ALLOCATED(support)) DEALLOCATE(support); ALLOCATE(support(nlocal))
!      support = 0.5_pr - 0.5_pr * TANH( radial_trans_param*(user_mapping(:,1) - (psi_wall*(R2-R1)+R1)  ) )
!      user_mapping(:,1) = ( stretch_const - (stretch_const-R1)*EXP( (user_mapping(:,1)-R1 )/( R2-R1) * log(s_wall) ) ) * support &
!          + ( ( - (stretch_const-R1)*EXP( psi_wall * log(s_wall))*log(s_wall)  )*( (user_mapping(:,1)-R1 )/( R2-R1) - psi_wall ) &
!            + stretch_const - (stretch_const-R1)*EXP( psi_wall * log(s_wall) ) )*(1.0_pr - support)
!
!      phi_wall = theta0/pi
!
!      DO i = 1, nlocal
!        imin = MINLOC(ABS(user_mapping(i,1)-rad(1:nxyz_j_mx(1)+1-prd(1))), DIM=1)
!        IF ( user_mapping(i,2) .LE. phi_wall*pi ) THEN
!          frac = (user_mapping(i,2) - R3)/((phi_wall*pi)-R3)
!          user_mapping(i,2) = frac*(theta_wake(imin)-R3)+R3
!        ELSE IF ( user_mapping(i,2) .GE. R4-phi_wall*pi ) THEN
!          frac = (user_mapping(i,2) - (R4-phi_wall*pi))/(R4 - (R4-phi_wall*pi))
!          user_mapping(i,2) = frac*(R4-(R4-theta_wake(imin)))+(R4-theta_wake(imin))
!        ELSE 
!          frac = (user_mapping(i,2) - phi_wall*pi) / (R4-2.0_pr*phi_wall*pi)
!          tmp1 = frac * (R4 - 2.0_pr*theta_wake(imin)) + theta_wake(imin)
!          tmp2 = (0.5_pr + 0.5_pr * TANH( 3.5_pr * ( frac - 0.5_pr  ) ) / ( TANH( 0.5_pr * 3.5_pr  ) + 1.0e-10_pr )) * (R4 - 2.0_pr*theta_wake(imin)) + theta_wake(imin)
!          frac = (user_mapping(i,1) - R5)/(R6 - R5)
!          user_mapping(i,2) = frac*(tmp2-tmp1)+tmp1
!        END IF
!      END DO
!
!      DO i = 1, nlocal
!        tmp1 = user_mapping(i,1) * COS(user_mapping(i,2))
!        tmp2 = user_mapping(i,1) * SIN(user_mapping(i,2))
!        IF (radius_adapt) u(i,n_rad) = user_mapping(i,1)
!        user_mapping(i,1) = tmp1
!        user_mapping(i,2) = tmp2
!      END DO
!
      ! ******************** Moin and Beaudan 1994 revised *****************

      ! ******************** Eric: tanh and aspect ratio stretching *****************
      ! Stretching to optimize aspect ratio towards 1 everywhere 
      !user_mapping(:,1) = R1 * exp( ( user_mapping(:,1)-R1 )/( R2-R1) * log(R2/R1) ) 

      ! Boundary layer stretching: boundary layer on the x_min face
      !IF ( mesh_clustering ) THEN
      !  user_mapping(:,:) = BL_tanh( user_mapping(:,:), nlocal, BL_cluster_param, 1, 1 )
      !  user_mapping(:,:) = channel_tanh( user_mapping(:,:), nlocal, azimuth_cluster_param, 2 )
      !END IF

      ! Cylindrical 
      ! user_mapping(:,:) = cylindrical( user_mapping(:,1:dim), nlocal ) 
      ! ******************** Eric: tanh and aspect ratio stretching *****************
    END IF

    IF( transform_dir(1) .NE. 1 &
        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
       CALL error( 'Incorrect transform directions for acoustic scattering case.  Check transform_dir()' )
    END IF

  END FUNCTION user_mapping

  FUNCTION user_set_ixyz_cls(ixyz_w, flag)
    USE wlt_vars!, ONLY: dim 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag
    INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
    INTEGER, DIMENSION (dim) :: user_set_ixyz_cls

    user_set_ixyz_cls = 0
  END FUNCTION user_set_ixyz_cls

  FUNCTION user_rhs (u_integrated,scalar)
    USE shared_gradU
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    INTEGER, PARAMETER :: meth = HIGH_ORDER
    REAL (pr) :: tmp

    CALL compressible_primitive(u_integrated, meth)
    IF ( sgsmodel > sgsmodel_max) CALL URANS_compressible_primitive(u_integrated, meth)

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 

    !
    ! URANS models ( sgsmodel = 21 (KEPS), 22 (KOME), 23 (KOMET) ) 
    !
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_rhs( user_rhs, u_integrated, meth )

     !tmp = SUM(user_rhs(:))
     !CALL parallel_global_sum(tmp)
     !IF(par_rank .EQ. 0) PRINT *, 'sum of user_rhs ', tmp

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) &
    CALL compressible_gradConserv(u_integrated, ng, ne, 0, .FALSE., .TRUE.)

    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs



  FUNCTION user_Drhs (u_p, u_prev, meth)
    USE shared_gradU
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL compressible_primitive_pert(u_p, u_prev, meth)
    IF ( sgsmodel > sgsmodel_max) CALL URANS_compressible_primitive_pert(u_p, u_prev, meth)

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 

    !
    ! URANS models ( sgsmodel = 21 (KEPS), 22 (KOME), 23 (KOMET) ) 
    !
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs( user_Drhs, u_p, u_prev, meth )

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) &
    CALL compressible_gradConserv(u_p, ng, ne, 0, .FALSE., .TRUE.)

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

    !
    ! URANS models ( sgsmodel = 21 (KEPS), 22 (KOME), 23 (KOMET) ) 
    !
    IF ( sgsmodel > sgsmodel_max ) CALL URANS_compressible_Drhs_diag( user_Drhs_diag, u_prev, meth )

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
  SUBROUTINE user_stats ( u, j_mn_, startup_flag)
    USE parallel
    USE penalization
    USE variable_mapping
    USE vector_util_mod
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER, INTENT (IN) :: j_mn_
    INTEGER, INTENT (IN) :: startup_flag

    REAL (pr), DIMENSION (1:nwlt, dim)           :: v
    REAL (pr), DIMENSION (1:nwlt,dim*(dim+1)/2)  :: s_ij
    REAL (pr), DIMENSION (1:nwlt)                :: mu_loc, p, rad
    REAL (pr), DIMENSION(1:nwlt,1:dim) :: stress
    REAL (pr), DIMENSION(1:dim) :: force 
    REAL (pr) :: surf_area

    REAL (pr), DIMENSION(1:dim+6,1:n_additional_lines) :: avg_var
    REAL (pr), DIMENSION(1:nwlt,1:dim+6)               :: v_avg
    
    INTEGER :: ie, i, j, jj, idim, step, ixyz(1:dim), ixyz_line(1:dim), i_line, nx_plane, ny_plane, ii
    INTEGER :: j_line_loc, proc, inwlt(1)
    REAL (pr), DIMENSION(1:nwlt,1:dim) :: x_phys, cyl_norm
    REAL (pr), DIMENSION(1:dim) :: coords_phys

    LOGICAL :: test_forcewrite
    CHARACTER(LEN=2) :: curv_string

    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: result_tmp                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: x_phys_out                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars

    LOGICAL, SAVE :: first_call = .TRUE.

  IF( additional_lines_active .OR. additional_planes_active ) THEN

    ! Calculate the surface normal    
    x_phys(:,:) = user_mapping(x, nwlt, t )

    ! Outward facing normal
    rad = SQRT( SUM( x_phys(:,1:2)*x_phys(:,1:2), DIM = 2 ) ) + 1.0e-10_pr
    cyl_norm(:,1) = x_phys(:,1) / rad
    cyl_norm(:,2) = x_phys(:,2) / rad
    IF( dim .GE. 3 ) cyl_norm(:,3:dim) = 0.0_pr

    ! Calculate the normal pressure at each point
    p(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) 

    ! Calculate the shear stress
    DO idim = 1,dim
      v(:,idim) = u(:,n_mom(idim))/u(:,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, mu_loc, .TRUE.)
    
    ! Assume isothermal single species
    DO i = 1,dim*(dim+1)/2
      s_ij(:,i) = 2.0_pr * mu_in(Nspec) * s_ij(:,i)
    END DO
    DO i = 1,dim 
      s_ij(:,i) = s_ij(:,i) - F_compress * p(:)
    END DO

    ! Measure the surface area
    stress = 1.0_pr
    force  = 0.0_pr
    IF( dim .EQ. 2 .AND. .NOT. spanwiseAvg ) CALL integrate_additional_line( force, stress, 1,  nwlt, dim ) 
    IF( dim .EQ. 3 ) CALL integrate_additional_plane( force, stress, 1,  nwlt, dim ) 
    IF (par_rank .EQ. 0) PRINT*, 'surface area=', force(1)
    surf_area = force(1)

    ! Force evaluation
    IF (dim .EQ. 2) THEN
      stress(:,1) = cyl_norm(:,1)*s_ij(:,1) + cyl_norm(:,2)*s_ij(:,3)
      stress(:,2) = cyl_norm(:,1)*s_ij(:,3) + cyl_norm(:,2)*s_ij(:,2) 
    ELSE IF (dim .EQ. 3) THEN
      stress(:,1) = cyl_norm(:,1)*s_ij(:,1) + cyl_norm(:,2)*s_ij(:,4) + cyl_norm(:,3)*s_ij(:,5) 
      stress(:,2) = cyl_norm(:,1)*s_ij(:,4) + cyl_norm(:,2)*s_ij(:,2) + cyl_norm(:,3)*s_ij(:,6) 
      stress(:,3) = cyl_norm(:,1)*s_ij(:,5) + cyl_norm(:,2)*s_ij(:,6) + cyl_norm(:,3)*s_ij(:,3) 
    ELSE
      CALL error('Lift/Drag calc only valid for 2D/3D')
    END IF 

    IF( dim .EQ. 2 .AND. .NOT. spanwiseAvg ) CALL integrate_additional_line( force, stress, 1,  nwlt, dim ) 
    IF( dim .EQ. 3 ) CALL integrate_additional_plane( force, stress, 1,  nwlt, dim ) 

    IF (par_rank .EQ. 0) THEN
      OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_force.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
      WRITE( UNIT=431, ADVANCE='NO',FMT='((E20.12),A)') t, ','
      DO idim = 1,dim-1
         WRITE( UNIT=431, ADVANCE='NO', FMT='((E20.12),A)') force(idim), ','
      END DO
      WRITE( UNIT=431, ADVANCE='YES', FMT='(E20.12)') force(dim)
    END IF


    ! Spanwise-averaged variables (Giuliano)
    v_avg(:,:) = 0.0_pr

    v_avg(:,1:dim) = v(:,1:dim)
    v_avg(:,dim+1) = ( p(:) - 1.0_pr ) * F_compress * 2.0_pr

    CALL Sij( v, nwlt, s_ij, mu_loc, .TRUE.)
    ! shear stresses
    DO i = 1,dim*(dim+1)/2
      s_ij(:,i) = 2.0_pr * mu_in(Nspec) * s_ij(:,i)
    END DO

    IF ( saveReyAvgInt ) THEN
      DO idim = 1,dim
        v_avg(:,idim) = u(:,n_mom_avg(idim))/u(:,n_den_avg)
      END DO
      ! pressure
      v_avg(:,dim+1) = (u(:,n_eng_avg)-0.5_pr*SUM(u(:,n_mom_avg(1):n_mom_avg(dim))*u(:,n_mom_avg(1):n_mom_avg(dim)),DIM=2)/u(:,n_den_avg)) &
                      /(cp_in(Nspec)/R_in(Nspec)-1.0_pr) / F_compress
      p(:) = v_avg(:,dim+1)
      ! pressure coefficient
      v_avg(:,dim+1) = (v_avg(:,dim+1) - 1.0_pr) * F_compress * 2.0_pr
      ! shear stresses
      CALL Sij( v_avg(:,1:dim), nwlt, s_ij, mu_loc, .TRUE.)
      DO i = 1,dim*(dim+1)/2
        s_ij(:,i) = 2.0_pr * mu_in(Nspec) * s_ij(:,i)
      END DO
      v_avg(:,dim+6) = u(:,n_den_avg)            ! <rho> 
    END IF

    IF (dim .EQ. 2) THEN
      stress(:,1) = cyl_norm(:,1)*s_ij(:,1) + cyl_norm(:,2)*s_ij(:,3)
      stress(:,2) = cyl_norm(:,1)*s_ij(:,3) + cyl_norm(:,2)*s_ij(:,2) 
    ELSE IF (dim .EQ. 3) THEN
      stress(:,1) = cyl_norm(:,1)*s_ij(:,1) + cyl_norm(:,2)*s_ij(:,4) + cyl_norm(:,3)*s_ij(:,5) 
      stress(:,2) = cyl_norm(:,1)*s_ij(:,4) + cyl_norm(:,2)*s_ij(:,2) + cyl_norm(:,3)*s_ij(:,6) 
      stress(:,3) = cyl_norm(:,1)*s_ij(:,5) + cyl_norm(:,2)*s_ij(:,6) + cyl_norm(:,3)*s_ij(:,3) 
    END IF
    v_avg(:,dim+2) = ( - stress(:,1)*cyl_norm(:,2) + stress(:,2)*cyl_norm(:,1) ) * 2.0_pr       

    IF ( saveReyStrRsv ) THEN
       v_avg(:,dim+3) = u(:,n_stress_avg(1))      ! <uu> 
       v_avg(:,dim+4) = u(:,n_stress_avg(2))      ! <uv> 
       v_avg(:,dim+5) = u(:,n_stress_avg(3))      ! <vv> 
    END IF

    !Total stresses
    DO i = 1,dim 
      s_ij(:,i) = s_ij(:,i) - F_compress * p(:)
    END DO

    ! Force evaluation
    IF (dim .EQ. 2) THEN
      stress(:,1) = cyl_norm(:,1)*s_ij(:,1) + cyl_norm(:,2)*s_ij(:,3)
      stress(:,2) = cyl_norm(:,1)*s_ij(:,3) + cyl_norm(:,2)*s_ij(:,2) 
    ELSE IF (dim .EQ. 3) THEN
      stress(:,1) = cyl_norm(:,1)*s_ij(:,1) + cyl_norm(:,2)*s_ij(:,4) + cyl_norm(:,3)*s_ij(:,5) 
      stress(:,2) = cyl_norm(:,1)*s_ij(:,4) + cyl_norm(:,2)*s_ij(:,2) + cyl_norm(:,3)*s_ij(:,6) 
      stress(:,3) = cyl_norm(:,1)*s_ij(:,5) + cyl_norm(:,2)*s_ij(:,6) + cyl_norm(:,3)*s_ij(:,3) 
    ELSE
      CALL error('Lift/Drag calc only valid for 2D/3D')
    END IF 

    p(:) = stress(:,1)*2.0_pr !reuse p
    IF( dim .EQ. 2 .AND. .NOT. spanwiseAvg ) THEN 
      CALL integrate_additional_line( force(1), p(:), 1,  nwlt, dim ) 
      IF (par_rank .EQ. 0) PRINT*, 'Mean drag coefficient Cd ', force(1)/1.0_pr !force over projection area
    ELSE IF( dim .EQ. 3 ) THEN
      CALL integrate_additional_plane( force(1), p(:), 1,  nwlt, dim ) 
      IF (par_rank .EQ. 0) PRINT*, 'Mean drag coefficient Cd ', force(1)/(1.0_pr*(xyzlimits(2,dim)-xyzlimits(1,dim))) !force over projection area
    END IF

  IF(.NOT. first_call) THEN

    IF( spanwiseAvg ) THEN

      ! Spanwise & time-averaged variables
      !stress = 1.0_pr
      !CALL integrate_additional_line( force, stress, 1,  nwlt, dim ) 
      !IF (par_rank .EQ. 0) PRINT*, 'spanwise length=', force(1)
      !IF (par_rank .EQ. 0) PRINT*, 'SPANWISE-AVERAGED VARIABLES: U   V   W   Cp  Cf  UU  VV'
      !DO i_line = 1, n_additional_lines 
      !  CALL integrate_additional_line( avg_var(1:idim+4,i_line), v_avg, i_line, nwlt, dim+4 ) 
      !  IF (par_rank .EQ. 0) WRITE(*,'(I2,9(2X,E15.7))') i_line, xyz_lines(1:2,i_line), avg_var(1:dim+4,i_line)/force(1)
      !END DO

      !
      !check control file <run name>.forcewrite in working directory,
      !
      INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

      IF (t  >= twrite .OR. test_forcewrite ) THEN
        WRITE(it_string,'(I4.4)') iwrite
        WRITE(curv_string,'(I2.2)') curv_id

        ! Spanwise & time-averaged variables
        stress = 1.0_pr
        IF( dim .EQ. 3 ) THEN
          CALL integrate_additional_line( force, stress, 1,  nwlt, dim ) 
        ELSE IF( dim .EQ. 2) THEN
          force(1) = 1.0_pr
        END IF
        IF (par_rank .EQ. 0) THEN
          OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_profiles_'//curv_string//'.'//it_string//'.stat', STATUS = 'UNKNOWN', form="FORMATTED")
          WRITE( 431, '(1A, E20.12)') 'spanwise length=', force(1)
          IF(dim .EQ. 2) WRITE( 431, '(1A)') 'SPANWISE-AVERAGED VARIABLES: Xcoord Ycoord   U   V  Cp  Cf  UU  UV  VV  rho'
          IF(dim .EQ. 3) WRITE( 431, '(1A)') 'SPANWISE-AVERAGED VARIABLES: Xcoord Ycoord   U   V   W  Cp  Cf  UU  UV  VV  rho'
        END IF

        DO i_line = 1, n_additional_lines 

          j_line_loc = MIN(j_additional_lines,j_lev)
          step = MAX(1,2**(j_lev-j_line_loc))
          !---------- go through all points on the line for  j <= j_line ------------------
          DO idim = 1, dim
            ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i_line)), DIM = 1  ) - 1 )*step
          END DO

          CALL DB_get_proc_by_coordinates (ixyz_line, j_lev, proc)
          coords_phys(1:dim) = 0.0_pr
          avg_var = 0.0_pr
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz_line(1:dim),j_lev,inwlt(1), 0)
            DO idim=1,dim
              coords_phys(idim) = x_phys(inwlt(1),idim)
            END DO
            IF( dim .EQ. 2) THEN
              avg_var(1:dim+6,i_line) = v_avg(inwlt(1),1:dim+6) !data extraction for 2D cases
            END IF
          END IF
          CALL parallel_vector_sum( REAL=coords_phys, LENGTH=dim )
          IF( dim .EQ. 2) THEN
            CALL parallel_vector_sum( REAL=avg_var(1:dim+6,i_line), LENGTH=dim+6 )
          END IF

          IF( dim .EQ. 3 ) THEN
            CALL integrate_additional_line( avg_var(1:dim+6,i_line), v_avg, i_line, nwlt, dim+6 ) !span-wise averaging for 3D cases
          END IF
          IF (par_rank .EQ. 0) THEN
            !WRITE( 431, '(I4,11(2X,E15.7))') i_line, xyz_lines(1:2,i_line), avg_var(1:dim+6,i_line)/force(1)
            WRITE( 431, '(I4,11(2X,E15.7))') i_line, coords_phys(1:2), avg_var(1:dim+6,i_line)/force(1)
          END IF
        END DO !i_line 
        IF (par_rank .EQ. 0) THEN
          CLOSE(UNIT=431, STATUS= 'KEEP')
          PRINT *, 'Writing spanwise avg vars, curv_id = ', curv_id, ' n_additional_lines = ', n_additional_lines
        END IF

      END IF ! t >= twrite

    END IF ! spanwiseAvg

    IF( .NOT. spanwiseAvg ) THEN

    IF( dim .EQ. 2 ) THEN

      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      nx_plane = nxyz(1)/step+1-prd(1)
      ny_plane = nxyz(2)/step+1-prd(2)
      IF (ALLOCATED(x_phys_out)) DEALLOCATE(x_phys_out)
      ALLOCATE(x_phys_out(nx_plane, ny_plane,dim))
      IF (ALLOCATED(result_tmp)) DEALLOCATE(result_tmp)
      ALLOCATE(result_tmp(nx_plane, ny_plane,n_integrated))

      x_phys_out = 0.0_pr
      result_tmp = 0.0_pr

      jj = 0
      DO j=0,nxyz(2)-prd(2),STEP
        jj = jj + 1
        ii = 0
        DO i=0,nxyz(1)-prd(1),STEP
          ii = ii + 1
          ixyz(1) = i
          ixyz(2) = j

          CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

            DO idim = 1, dim
                x_phys_out(ii,jj,idim) = x_phys(inwlt(1),idim)
              END DO

            DO ie = 1, n_integrated
              result_tmp(ii,jj,ie) = u(inwlt(1),ie)
            END DO

          END IF
          CALL parallel_vector_sum( REAL=x_phys_out(ii,jj,1:dim), LENGTH=dim)
          CALL parallel_vector_sum( REAL=result_tmp(ii,jj,1:n_integrated), LENGTH=n_integrated)
        END DO
      END DO

      IF (par_rank .EQ. 0) THEN 
         OPEN(536, FILE='xy_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')
         OPEN(537, FILE='solutions_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')

         WRITE(536) nx_plane, ny_plane
         WRITE(537) nx_plane, ny_plane

         DO idim = 1,dim
           WRITE(536)((x_phys_out(i,j,idim),i=1,nx_plane),j=1,ny_plane)
         END DO
         DO ie = 1,n_integrated
           WRITE(537)((result_tmp(i,j,ie),i=1,nx_plane),j=1,ny_plane)
         END DO

         CLOSE(536, STATUS='KEEP')
         CLOSE(537, STATUS='KEEP')

      END IF

    END IF !dim .EQ. 2 

    END IF ! spanwiseAvg

  END IF ! first_call

  END IF !additional_lines_active .OR. additional_planes_active  

  first_call = .FALSE.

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

    REAL (pr) :: dh_additional_lines

    CALL compressible_read_input()
    CALL compressible_mean_read_input()
    CALL freund_read_input()  

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    use_rans_ic = .FALSE.
    call input_logical ('use_rans_ic',use_rans_ic,'default', 'use_rans_ic: use fresh initial conditions for RANS turbulence variables') 

    init_user = .FALSE.
    call input_logical ('init_user',init_user,'default', 'init_user: T to initialize user defined variables fields' )

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')



    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
     
    ! mesh stretching
    call input_logical ('mesh_clustering',mesh_clustering,'stop', 'mesh_clustering: Turn clustering optimizations on or off (F - use const aspect ration cylindrical formulation)') 
    call input_real ('BL_cluster_param', BL_cluster_param, 'stop',' BL_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers: TANH')
    call input_real ('azimuth_cluster_param', azimuth_cluster_param, 'stop',' azimuth_cluster_param: Mesh clustering parameter for curvilinear stretching in azimuthal direction: SINH')

    spanwiseAvg = .FALSE.
    call input_logical ('spanwiseAvg',spanwiseAvg,'default', 'spanwiseAvg: Extract data from prescribed curvs') 

    radius_adapt = .FALSE. 
    call input_logical ('radius_adapt',radius_adapt,'default', 'radius_adapt: if T, then adapt on radius coord in physical domain') 

    IF (radius_adapt) THEN 
      call input_real ('radius_adapt_scale',radius_adapt_scale,'stop', 'radius_adapt_scale: radius coord scale in physical domain') 
      call input_logical ('saveradius',saveradius,'stop', 'saveradius: if T, then save the radius coord in physical domain') 
    END IF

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
    IF (par_rank.EQ.0) THEN
      print *, 'gammR',gammR
      print *, 'YR',YR
    END IF
    DEALLOCATE( YR )
    DEALLOCATE( gammR )


    IF (par_rank.EQ.0) THEN
      print *, 'f_comp',F_compress
      print *, 'cp',cp_in
      print *, 'cv',cv_in
      print *, 'R',R_in
      print *, 'mu_in',mu_in
      print *, 'kk_in',kk_in
      print *, 'bd_in',bd_in
      print *, 'gamma',gamm
      print *, 'MW',MW_in
    END IF
    
     !IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))
     IF (.NOT. ALLOCATED(Lxyz)) ALLOCATE(Lxyz(1:dim))

     !pi=4.0_pr*ATAN(1.0_pr) !already defined in share_consts
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)

     xyzlimits(1,2) = 0.0_pr
     xyzlimits(2,2) = 2.0_pr*pi

     IF ( dim .EQ. 3 ) THEN
     xyzlimits(1,dim) = 0.0_pr
     xyzlimits(2,dim) = pi
     END IF

    IF (additional_lines_active .AND. spanwiseAvg) THEN
      curv_id = 0
      call input_integer ('curv_id',curv_id,'default',' curve id for data extraction during post-process. 1 - over the wall; 2 - in the wake along the central line; 3 - lateral wake profile x/D=3; 4 - lateral wake profile x/D=6')
 
      IF (curv_id .EQ. 1)THEN
        n_additional_lines = 59
        dh_additional_lines = Lxyz(2)/2.0_pr/(n_additional_lines-1.0_pr)
        IF (ALLOCATED(xyz_lines)) DEALLOCATE(xyz_lines)
        IF (ALLOCATED(dir_lines)) DEALLOCATE(dir_lines)
        ALLOCATE(xyz_lines(1:dim,1:n_additional_lines),dir_lines(1:n_additional_lines))
        xyz_lines(:,:)=0.0_pr
        DO i=1,n_additional_lines
          xyz_lines(2, i) = REAL(i-1,pr)*dh_additional_lines
        END DO
        xyz_lines(1,:) = 0.5_pr
        dir_lines(:) = dim
      ELSEIF (curv_id .EQ. 2)THEN
        n_additional_lines = 195
        dh_additional_lines = Lxyz(1)/n_additional_lines
        IF (ALLOCATED(xyz_lines)) DEALLOCATE(xyz_lines)
        IF (ALLOCATED(dir_lines)) DEALLOCATE(dir_lines)
        ALLOCATE(xyz_lines(1:dim,1:n_additional_lines),dir_lines(1:n_additional_lines))
        xyz_lines(:,:)=0.0_pr
        DO i=1,n_additional_lines
          xyz_lines(1, i) = REAL(i-1,pr)*dh_additional_lines + 0.5_pr
        END DO
        dir_lines(:) = dim
      ELSEIF (curv_id .EQ. 3)THEN
        n_additional_lines = 127
        IF (ALLOCATED(xyz_lines)) DEALLOCATE(xyz_lines)
        IF (ALLOCATED(dir_lines)) DEALLOCATE(dir_lines)
        ALLOCATE(xyz_lines(1:dim,1:n_additional_lines),dir_lines(1:n_additional_lines))
        xyz_lines(:,:)=0.0_pr
        IF ( par_rank .EQ. 0 ) THEN 
          OPEN(UNIT=1270,FILE='coords_wake_X_3.dat',STATUS='old')
          DO i=1,n_additional_lines
            READ(1270, *) xyz_lines(1:2,i)
          ENDDO
        ENDIF
        CALL parallel_vector_sum( REAL = xyz_lines(1,1:n_additional_lines), LENGTH = n_additional_lines )
        CALL parallel_vector_sum( REAL = xyz_lines(2,1:n_additional_lines), LENGTH = n_additional_lines )
        dir_lines(:) = dim
      ELSEIF (curv_id .EQ. 4)THEN
        n_additional_lines = 150
        IF (ALLOCATED(xyz_lines)) DEALLOCATE(xyz_lines)
        IF (ALLOCATED(dir_lines)) DEALLOCATE(dir_lines)
        ALLOCATE(xyz_lines(1:dim,1:n_additional_lines),dir_lines(1:n_additional_lines))
        xyz_lines(:,:)=0.0_pr
        IF ( par_rank .EQ. 0 ) THEN 
          OPEN(UNIT=1500,FILE='coords_wake_X_6.dat',STATUS='old')
          DO i=1,n_additional_lines
            READ(1500, *) xyz_lines(1:2,i)
          ENDDO
        ENDIF
        CALL parallel_vector_sum( REAL = xyz_lines(1,1:n_additional_lines), LENGTH = n_additional_lines )
        CALL parallel_vector_sum( REAL = xyz_lines(2,1:n_additional_lines), LENGTH = n_additional_lines )
        dir_lines(:) = dim
      ENDIF

    END IF

    !variable thresholding
    CALL user_read_input__VT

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
    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old
    REAL (pr) :: delta_min

    REAL (pr), DIMENSION(nwlt)               :: temp
    LOGICAL, SAVE :: header_flag = .TRUE.

    LOGICAL :: dummy(1:n_var)
 
    IF (saveUtil) THEN
      CALL user_exact_soln ( s_ij(:,1), nwlt,  t_local, dummy) 
      u(:,n_util) = s_ij(:,1) 
    END IF
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )
    CALL compressible_cal_mean( t_local, flag )
    ! Reynolds-averaged variables
    IF ( sgsmodel > sgsmodel_max ) THEN 
       !CALL nearest_wall_dist(nwlt, u(:,n_var_distw))
       CALL URANS_compressible_additional_vars( t_local, flag )
    END IF

    IF(flag .EQ. 1) THEN

       CALL determine_deltamin(nwlt, delta_min) !assuming delta_min equals to the nearest wall-normal grid spacing for y_plus calc

       temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 

       tmp1 = MINVAL(temp(:)); tmp1_old = tmp1
       tmp2 = MAXVAL(temp(:)); tmp2_old = tmp2
       CALL parallel_global_sum( REALMINVAL = tmp1 )
       CALL parallel_global_sum( REALMAXVAL = tmp2 )

       IF (tmp1_old == tmp1) THEN
         i = MINLOC( temp(:), DIM=1)
         WRITE(*,'(A, E16.6, A, 3(E16.6))'), 'temp min ', tmp1, ' at', u(i, n_map(1:2)), x(i,dim)
       END IF

       IF (tmp2_old == tmp2) THEN
         i = MAXLOC( temp(:), DIM=1)
         WRITE(*,'(A, E16.6, A, 3(E16.6))'), 'temp max ', tmp2, ' at', u(i, n_map(1:2)), x(i,dim)
       END IF

       tmp1 = MINVAL(u(:,n_den)); tmp1_old = tmp1
       tmp2 = MAXVAL(u(:,n_den)); tmp2_old = tmp2
       CALL parallel_global_sum( REALMINVAL = tmp1 )
       CALL parallel_global_sum( REALMAXVAL = tmp2 )

       IF (tmp1_old == tmp1) THEN
         i = MINLOC( u(:,n_den), DIM=1)
         WRITE(*,'(A, I6, A, 3(E16.6))'), 'par_rank', par_rank, ' rho min at', u(i, n_map(1:2)), x(i,dim)
       END IF

       IF (tmp2_old == tmp2) THEN
         i = MAXLOC( u(:,n_den), DIM=1)
         WRITE(*,'(A, I6, A, 3(E16.6))'), 'par_rank', par_rank, ' rho max at', u(i, n_map(1:2)), x(i,dim)
       END IF

       IF(par_rank == 0) THEN 
         PRINT *,'**********************************************************'
         PRINT *, 'rho min ', tmp1, 'rho max ', tmp2
         PRINT *, 'delta_min    ', delta_min
         CALL cpu_time(tmp1)
         PRINT *,'>>>>>>> CPU time = ', tmp1
         PRINT *,'**********************************************************'
       END IF

       !IF ( sgsmodel > sgsmodel_max .AND. saveCfyPlus) THEN 
       !   CALL u_tau_y_plus_sfield(nwlt, u(:, n_var_cf), u(:, n_var_yPlus)) 
       !END IF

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

    REAL (pr) :: tmpmax, tmpmin, tmpmean

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN

       CALL compressible_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 

       ! Use Linf scale for MagVort and NormS if Scale_Meth /= 1
       IF( Scale_Meth /= 1 ) THEN 
          tmpmax=MAXVAL ( u(1:nlocal,n_mvort) )
          tmpmin=MINVAL ( u(1:nlocal,n_mvort) )
          CALL parallel_global_sum(REALMAXVAL=tmpmax)
          CALL parallel_global_sum(REALMINVAL=tmpmin)
          tmpmean= 0.5_pr*(tmpmax+tmpmin)
          scl(n_mvort)= MAXVAL ( ABS( u(1:nlocal,n_mvort) - tmpmean ) )
          CALL parallel_global_sum( REALMAXVAL=scl(n_mvort) )
          tmpmax=MAXVAL ( u(1:nlocal,n_mods) )
          tmpmin=MINVAL ( u(1:nlocal,n_mods) )
          CALL parallel_global_sum(REALMAXVAL=tmpmax)
          CALL parallel_global_sum(REALMINVAL=tmpmin)
          tmpmean= 0.5_pr*(tmpmax+tmpmin)
          scl(n_mods)= MAXVAL ( ABS( u(1:nlocal,n_mods) - tmpmean ) )
          CALL parallel_global_sum( REALMAXVAL=scl(n_mods) )

          IF (par_rank.EQ.0) THEN
              WRITE(*,'("***", A,E12.5,"        ***")') u_variable_names(n_mvort), scl(n_mvort)
              WRITE(*,'("***", A,E12.5,"        ***")') u_variable_names(n_mods), scl(n_mods)
          END IF
       END IF

       CALL compressible_mean_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       CALL curv_mesh_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       IF (radius_adapt) THEN
         scl(n_rad) = scaleCoeff(n_rad)
         IF (par_rank.EQ.0) THEN
             WRITE(*,'("***", A,E12.5,"        ***")') u_variable_names(n_rad), scl(n_rad)
         END IF
       END IF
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
    REAL (pr) :: min_w, max_w, tmp1, tmp2
    REAL (pr) :: inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)

    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
      cfl_out = MAX( cfl_out, freund_cal_cfl() )
    END IF 


    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den)); tmp1 = min_w
       max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den)); tmp2 = max_w
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)

      IF (tmp1 == min_w) THEN
         i = MINLOC( ulocal(:,n_mom(3))/ulocal(:,n_den), DIM=1)
         PRINT *, 'par_rank', par_rank, 'min_w at', u(i, n_map(1:2)), x(i,dim)
       END IF

       IF (tmp2 == max_w) THEN
         i = MAXLOC( ulocal(:,n_mom(3))/ulocal(:,n_den), DIM=1)
         PRINT *, 'par_rank', par_rank, 'max_w at', u(i, n_map(1:2)), x(i,dim)
       END IF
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

  SUBROUTINE  user_pre_process(flag)
    USE variable_mapping
    USE shared_gradU
    IMPLICIT NONE
    INTEGER , INTENT(IN), OPTIONAL :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr), DIMENSION(nwlt) :: h_phys_max, distance_t, props, psi

    CALL compressible_pre_process() 
    IF (sgsmodel > sgsmodel_max ) CALL URANS_compressible_pre_process()

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) &
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .FALSE., .TRUE.)

    !IF(sgsmodel > sgsmodel_max) u(:,n_var_K) = MAX(0.0_pr,u(:,n_var_K))

    CALL nearest_wall_dist(nwlt, distance_t)
    IF( ALLOCATED(distw_t) )       DEALLOCATE( distw_t )
    ALLOCATE( distw_t(1:nwlt) )
    distw_t = MAX(distance_t, 1.0e-12) !pass true wall distance to URANS module 

    CALL get_local_h_phys (nwlt)

    IF (sgsmodel == compressible_SA ) THEN
        CALL determine_h_phys_max(nwlt, h_phys_max)
        IF( ALLOCATED(h_max) )       DEALLOCATE( h_max )
        ALLOCATE( h_max(1:nwlt) )
        h_max = h_phys_max !pass max(delta_x, delta_y, delta_z) distance to URANS module 
 
      IF (user_DDES) THEN

        CALL cal_fd(nwlt, distance_t, u(:,n_var_MTB), u(:,1:n_integrated),n_integrated, u(:,n_var_fd), props)
        !DO i = 1, nwlt
        !  IF (distance_t(i) .GT. 0.999_pr ) u(i,n_var_fd) = 1.0_pr !force fd = 1 for small fd at y = 0 due to discontinuity of gradU
        !END DO
        !CALL DDES_length_scale(nwlt, u(:,n_var_distw), distance_t, u(:,1:n_integrated),n_integrated, u(:,n_var_fd), h_phys_max, props)
        CALL DDES_length_scale(nwlt, u(:,n_var_distw), distance_t, u(:,1:n_integrated),n_integrated, u(:,n_var_fd), h_phys, h_phys_max, props)
      ELSE IF (user_IDDES) THEN

        CALL cal_fd_tilde_fe( nwlt, distance_t, u(:,n_var_MTB), u(:,1:n_integrated),n_integrated, h_phys_max, psi, u(:,n_var_fdt), u(:,n_var_fB), u(:,n_var_fd_tilde), u(:,n_var_fe) )
        !DO i = 1, nwlt
        !  IF (distance_t(i) .GT. 0.999_pr ) u(i,n_var_fd_tilde) = 0.0_pr !force fd_tilde= 0 for small fdt at y = 0 due to discontinuity of gradU
        !END DO

        CALL IDDES_length_scale(nwlt, u(:,n_var_distw), distance_t, h_phys, h_phys_max, 2, psi, u(:,n_var_fd_tilde), u(:,n_var_fe))
      ELSE
        !CALL nearest_wall_dist(nwlt, u(:,n_var_distw))
        u(:,n_var_distw) = distance_t
      END IF 
    END IF !sgsmodel 


  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

    CALL compressible_post_process() 
    IF (sgsmodel > sgsmodel_max) CALL URANS_compressible_post_process()

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN 
      IF (user_DDES)  CALL user_post_process__VT(n_var_fd)             ! Cf: OPTIONAL
      IF (user_IDDES) CALL user_post_process__VT(n_var_fd_tilde)             ! Cf: OPTIONAL
      IF (uni_base) CALL user_post_process__VT(1) !VT with uniform base field. Used for inviscid BC.
    END IF

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 


  END SUBROUTINE user_post_process

  ! Area integration (physical space) across an additional_plane
  SUBROUTINE integrate_additional_plane( result_out, integrand, i_plane,  nlocal, ne_local ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    INTEGER,                               INTENT(IN)  :: i_plane 
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), DIMENSION(ne_local),        INTENT(OUT) :: result_out        ! Vector of results, reduced across all ranks

    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_plane(1:dim)
    INTEGER :: j_plane_loc, proc
    INTEGER :: dir_1, dir_2 
    INTEGER :: inwlt(1)

    REAL (pr) :: da_plane, tmp1, tmp2, tmp3 

    result_out = 0.0_pr

    ! Only valid in 3 dimensions
    IF( dim .GE. 3 .AND. additional_planes_active .AND. i_plane .LE. n_additional_planes ) THEN

      x_phys(:,:) = user_mapping(x, nlocal, t )
      CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
      DO idim = 1, dim
        IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
          du(1:dim,:,idim) = 0.0_pr
          du(idim,:,1:dim) = 0.0_pr
          du(idim,:,idim)  = 1.0_pr
        END IF
      END DO

      j_plane_loc = MIN(j_additional_planes,j_lev)
      step = MAX(1,2**(j_lev-j_plane_loc))

      !---------- go through all points on the plane for  j <= j_plane ------------------
      DO idim = 1, dim
        ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_planes(idim,i_plane)), DIM = 1  ) - 1 )*step
      END DO

      ! Determine in-plane directions
      idim = 1
      dir_1 = 0
      dir_2 = 0
      DO WHILE ( idim .LE. dim .AND. dir_1 .EQ. 0 ) 
        IF( idim .NE. dir_planes(i_plane) ) dir_1 = idim
        idim = idim + 1
      END DO
      DO WHILE ( idim .LE. dim .AND. dir_2 .EQ. 0 )
        IF( idim .NE. dir_planes(i_plane) ) dir_2 = idim
      END DO

      !PRINT *, 'PLANES integration test, directions to integrate:', dir_1, dir_2

      ixyz(dir_planes(i_plane)) = ixyz_plane(dir_planes(i_plane))
      DO i=0,nxyz(dir_1)-prd(dir_1),STEP
        DO j=0,nxyz(dir_2)-prd(dir_2),STEP
          ixyz(dir_1) = i
          ixyz(dir_2) = j

          ! ERIC: j_lev????
          CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

            ! Calculate discrete area
            da_plane = h(j_plane_loc,dir_1)*h(j_plane_loc,dir_2)
            IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
              tmp1 = 0.0_pr
              tmp2 = 0.0_pr
              tmp3 = 0.0_pr
              DO idim = 1, dim
                !tmp1 = tmp1 + 1.0_pr*(curvilinear_jacobian(dir_1,idim,inwlt(1))*curvilinear_jacobian(dir_1,idim,inwlt(1)) )
                !tmp2 = tmp2 + 1.0_pr*(curvilinear_jacobian(dir_2,idim,inwlt(1))*curvilinear_jacobian(dir_2,idim,inwlt(1)) )
                !tmp3 = tmp3 + 1.0_pr*(curvilinear_jacobian(dir_1,idim,inwlt(1))*curvilinear_jacobian(dir_2,idim,inwlt(1)) )
                tmp1 = tmp1 + du(idim,inwlt(1),dir_1)*du(idim,inwlt(1),dir_1) 
                tmp2 = tmp2 + du(idim,inwlt(1),dir_2)*du(idim,inwlt(1),dir_2) 
                tmp3 = tmp3 + du(idim,inwlt(1),dir_1)*du(idim,inwlt(1),dir_2) 
              END DO
!print *, 'ERIC: tmp check', tmp1, tmp2, tmp3
              da_plane = SQRT( tmp1 * tmp2 - tmp3*tmp3 )*h(j_plane_loc,dir_1)*h(j_plane_loc,dir_2)
            END IF

            DO ie = 1, ne_local
              result_out(ie) = result_out(ie) + integrand(inwlt(1),ie)* da_plane
            END DO

          END IF
        END DO
      END DO
      CALL parallel_vector_sum( REAL=result_out, LENGTH=ne_local)
    END IF 

  END SUBROUTINE integrate_additional_plane


  ! Length integration (physical space) across an additional_line
  SUBROUTINE integrate_additional_line( result_out, integrand, i_line,  nlocal, ne_local ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    INTEGER,                               INTENT(IN)  :: i_line 
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), DIMENSION(ne_local),        INTENT(OUT) :: result_out        ! Vector of results, reduced across all ranks

    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_line(1:dim)
    INTEGER :: j_line_loc, proc
    INTEGER :: inwlt(1)
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    REAL (pr) :: da_line, tmp !h_phys!, a_line

    result_out = 0.0_pr

    ! Only valid in 3 dimensions
    IF( dim .GE. 2 .AND. additional_lines_active .AND. i_line .LE. n_additional_lines ) THEN

      x_phys(:,:) = user_mapping(x, nlocal, t )
      CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
      DO idim = 1, dim
        IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
          du(1:dim,:,idim) = 0.0_pr
          du(idim,:,1:dim) = 0.0_pr
          du(idim,:,idim)  = 1.0_pr
        END IF
      END DO


      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      !---------- go through all points on the line for  j <= j_line ------------------
      DO idim = 1, dim
        ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i_line)), DIM = 1  ) - 1 )*step
      END DO

      ! Determine in-line direction

      !a_line = 0.0_pr
      ixyz(1:dim) = ixyz_line(1:dim)
      DO i=0,nxyz(dir_lines(i_line))-prd(dir_lines(i_line)),STEP
        ixyz(dir_lines(i_line)) = i

        CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
        IF (proc.EQ.par_rank) THEN
          CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

          ! Calculate discrete area
          da_line = h(j_line_loc,dir_lines(i_line))
          IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
            tmp = 0.0_pr
            DO idim = 1,dim 
              !tmp = tmp + curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))* curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))
              tmp = tmp + du(idim,inwlt(1),dir_lines(i_line)) * du(idim,inwlt(1),dir_lines(i_line)) 
            END DO
            da_line = SQRT(tmp) * h(j_line_loc,dir_lines(i_line)) 
!print *, 'ERIC: area',h(j_line_loc,dir_lines(i_line)), da_line 
          END IF

          DO ie = 1, ne_local
            result_out(ie) = result_out(ie) + integrand(inwlt(1),ie)* da_line
          END DO
!            a_line = a_line + da_line

        END IF
      END DO

      CALL parallel_vector_sum( REAL=result_out, LENGTH=ne_local )
!      CALL parallel_global_sum( REAL=a_line )

!      IF(par_rank == 0) print *, '**********a_line = ', a_line

    END IF 

  END SUBROUTINE integrate_additional_line

  SUBROUTINE get_local_h_phys(nlocal)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER              :: i, ii, k, j, j_df, wlt_type, face_type, idim, iidim, imin
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    
    INTEGER, DIMENSION (dim,3)   :: ixyz ! ixyz(idim,2) and ixyz(idim, 3) are the left and right active point indices to a point with indices ixyz(idim, 1) in direction idim
    REAL (pr), DIMENSION (dim,3)   :: xx_phys !xx_phys(idim,2) and xx_phys(idim,3) are the left and right active points to xx_phys(idim,1) in direction idim
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    REAL (pr) :: frac, R1, R2, R5, R6
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords
    INTEGER, SAVE :: n_coords = 0
    REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr

    REAL (pr) :: btm_local

    IF( ALLOCATED(h_phys) )       DEALLOCATE( h_phys )
    ALLOCATE( h_phys(1:nlocal,1:dim) )

    CALL get_all_local_h (h_arr)

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      !h_phys (:, i) = h_arr(i, :) / SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) )
      h_phys (:, i) = h_arr(i, :) * SQRT( SUM(curvilinear_coordgrad(1:dim,:,i)**2, DIM=1 ) )
      END DO

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir

    !x_phys(:,:) = user_mapping(x, nlocal, t )
    !h_phys = 0.0_pr
    !CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
    !  DO idim = 1, dim
    !    IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
    !      du(1:dim,:,idim) = 0.0_pr
    !      du(idim,:,1:dim) = 0.0_pr
    !      du(idim,:,idim)  = 1.0_pr
    !    END IF
    !  END DO
    !
    ! DO j = 1, j_lev
    !    DO wlt_type = MIN(j-1,1),2**dim-1
    !       DO face_type = 0, 3**dim - 1
    !          DO j_df = j, j_lev
    !             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
    !                i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
    !                DO ii = 1,dim
    !                  !h_phys(i,:) = h_phys(i,:) + du(:,i,ii)*h(j_df,ii)
    !                  h_phys(i,:) = h_phys(i,:) + du(:,i,ii)*h_arr(ii,i)
    !                END DO
    !                h_phys(i,:) = ABS(h_phys(i,:))
    !             END DO
    !          END DO
    !       END DO
    !    END DO
    ! END DO

  END SUBROUTINE get_local_h_phys

  ! calculate maximum delta of local grid points
  SUBROUTINE determine_h_phys_max (nlocal, h_phys_max)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr)            :: h_phys_max_max, h_phys_max_min
    
    REAL (pr), DIMENSION(1:nlocal)       :: h_phys_max

    h_phys_max(:) = MAXVAL(h_phys(:,1:dim), DIM=2)

    !h_phys_max_max = MAXVAL( h_phys_max(:) )
    !h_phys_max_min = MINVAL( h_phys_max(:) )
    !CALL parallel_global_sum( REALMAXVAL=h_phys_max_max )
    !CALL parallel_global_sum( REALMINVAL=h_phys_max_min )       
    !IF (par_rank .EQ. 0) PRINT *, 'max(hmax) =', h_phys_max_max, 'min(hmax) =', h_phys_max_min
    
  END SUBROUTINE determine_h_phys_max

  ! calculate minimum delta of global grid points
  SUBROUTINE determine_deltamin (nlocal, deltamin)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr)            :: deltamin
    REAL (pr), DIMENSION(nlocal) :: deltamin_local
    
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr
    INTEGER :: imin
    REAL (pr) :: deltamin_old

    !CALL get_all_local_h (h_arr)
    deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)

    !IF(ANY(transform_dir(:) .EQ. 1)) THEN
    !  deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)
    !ELSE
    !  deltamin_local(:) = MINVAL(h_arr(1:dim,:), DIM=1)
    !END IF

    !IF( ANY(transform_dir(1:dim)>0) ) THEN
    !   deltamin_local = calc_jacobian_determinant( curvilinear_jacobian, dim, nwlt)**(-1.0_pr/REAL(dim,pr))*deltamin_local
    !END IF
    
    deltamin = MINVAL( deltamin_local(:) )
    deltamin_old = deltamin
    CALL parallel_global_sum( REALMINVAL=deltamin )

    !IF (deltamin_old == deltamin) THEN
    !  imin = MINLOC( deltamin_local(:), DIM=1)
    !  PRINT *, 'par_rank', par_rank, 'deltamin at', u(imin, n_map(1:dim))
    !END IF
    
  END SUBROUTINE determine_deltamin

  SUBROUTINE iteration(x, y, aux, f, df)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: y
    REAL (pr) :: x, xn, tol, floor, aux
    INTEGER :: maxit, i
    INTERFACE 
      FUNCTION f(x)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, f
      END FUNCTION f

      FUNCTION df(x)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, df
      END FUNCTION df
    END INTERFACE

    tol = 1.0e-07_pr
    floor = 1.0e-64_pr
    maxit = 1000

    x=5.0_pr
    DO i = 1, maxit
       IF (abs(df(x)) .LE. floor) THEN
         print *, 'df is too small in newton iteration. STOP!'
         STOP
       END IF
       xn = x - (f(x)-y/aux)/df(x)

!       IF (abs(f(x)) .LE. floor) THEN
!         print *, 'f is too small in iteration. STOP!'
!         STOP
!       END IF
!       xn = y/aux/f(x)
       IF ( abs(x-xn) .LE. tol*abs(xn) ) EXIT
       x = xn
    END DO
    x = x*aux
       
  END SUBROUTINE iteration

  FUNCTION func(x)
    IMPLICIT NONE
    REAL (pr) :: x, func

    func = x*(x**3/(x**3+7.1_pr**3))
!    func = x**3/(x**3+7.1_pr**3)

  END FUNCTION func

  FUNCTION dfunc(x)
    IMPLICIT NONE
    REAL (pr) :: x, dfunc

    dfunc = x**3/(x**3+7.1_pr**3) + x*((3.0_pr*x**2*(x**3+7.1_pr**3)-x**3*3.0_pr*x**2)/(x**3+7.1_pr**3)**2)

  END FUNCTION dfunc


  SUBROUTINE iteration_wake(x, f, df, a1, a2, a3, a4, a5, a6)
    USE precision
    IMPLICIT NONE
    REAL (pr) :: x, xn, tol, floor, a1, a2, a3, a4, a5, a6
    INTEGER :: maxit, i
    INTERFACE 
      FUNCTION f(x, a1, a2, a3, a4, a5, a6)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, f, a1, a2, a3, a4, a5, a6
      END FUNCTION f

      FUNCTION df(x, a1, a2, a3, a4, a5)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, df, a1, a2, a3, a4, a5
      END FUNCTION df
    END INTERFACE

    tol = 1.0e-07_pr
    floor = 1.0e-64_pr
    maxit = 1000

    x=0.5_pr
    DO i = 1, maxit
       IF (abs(df(x, a1, a2, a3, a4, a5)) .LE. floor) THEN
         print *, 'df is too small in newton iteration. STOP!'
         STOP
       END IF
       xn = x - f(x, a1, a2, a3, a4, a5, a6)/df(x, a1, a2, a3, a4, a5)

       IF ( abs(x-xn) .LE. tol*abs(xn) ) EXIT
       x = xn
    END DO
       
  END SUBROUTINE iteration_wake

  FUNCTION func_wake(x, a1, a2, a3, a4, a5, a6)
    USE precision
    IMPLICIT NONE
    REAL (pr) :: x, func_wake, a1, a2, a3, a4, a5, a6

    !x = (R2*COS(theta1) - R1*COS(theta0) + U_0*COS(theta0))*t**2 - U_0*COS(theta0)*t + R1*COS(theta0)
    !y = (R2*SIN(theta1) - R1*SIN(theta0) + U_0*SIN(theta0))*t**2 - U_0*SIN(theta0)*t + R1*SIN(theta0)

    func_wake = ((a2*COS(a4) - a1*COS(a3) + a5*COS(a3))*x**2 - a5*COS(a3)*x + a1*COS(a3))**2 &
              + ((a2*SIN(a4) - a1*SIN(a3) + a5*SIN(a3))*x**2 - a5*SIN(a3)*x + a1*SIN(a3))**2 - a6**2

  END FUNCTION func_wake

  FUNCTION dfunc_wake(x, a1, a2, a3, a4, a5)
    USE precision
    IMPLICIT NONE
    REAL (pr) :: x, dfunc_wake, a1, a2, a3, a4, a5

    dfunc_wake = 2.0_pr*((a2*COS(a4) - a1*COS(a3) + a5*COS(a3))*x**2 - a5*COS(a3)*x + a1*COS(a3)) &
                 *((a2*COS(a4) - a1*COS(a3) + a5*COS(a3))*2.0_pr*x - a5*COS(a3)) &
               + 2.0_pr*((a2*SIN(a4) - a1*SIN(a3) + a5*SIN(a3))*x**2 - a5*SIN(a3)*x + a1*SIN(a3)) &
                 *((a2*SIN(a4) - a1*SIN(a3) + a5*SIN(a3))*2.0_pr*x - a5*SIN(a3))

  END FUNCTION dfunc_wake

END MODULE user_case

!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!
