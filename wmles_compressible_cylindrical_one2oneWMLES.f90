#define COMM_ONE2ONE_WMLES

MODULE wmles_compressible_cyl
  USE precision
  USE wlt_vars
  USE pde
  USE field
  USE sizes
  USE parallel
  USE SGS_util ! sgsmodel, sgsmodel_max
  USE vector_util_mod
  USE vector_util_mod_cylindrical
  USE equations_compressible
  USE wall_model_ODEs
  USE share_kry
  USE curvilinear 
  USE curvilinear_mesh 
  USE error_handling
  
  IMPLICIT NONE

  !LOGICAL  :: user_WMLES !moved to sgs_util
  REAL(pr) :: el_hgt   ! height of the exchange layer
  REAL(pr) :: l_Re_tau ! length scale of the wall-point Re_tau (n_var_yPlus) for a specific case, usually the BL thickness
  !INTEGER, DIMENSION(2,3) :: wmles_surfaces !moved to sgs_util
  LOGICAL  :: t_scale_flag  ! time scale flag to relax the imposed fluxes BCs
  REAL(pr) :: t_scale       ! time scale to relax the imposed fluxes BCs
  REAL(pr) :: tt_scale      ! time scale = t_scale*tt_scale to relax the imposed fluxes BCs neat the inflow plane
  REAL(pr) :: t_scale_thickness      ! thickness of the region applying t_scale*tt_scale to relax the imposed fluxes BCs neat the inflow plane

  REAL(pr), ALLOCATABLE, DIMENSION(:), PRIVATE :: gradT_w, T_w, mu_w, rho_w, p_w
  REAL(pr), ALLOCATABLE, DIMENSION(:,:), PRIVATE :: tau_w_vec

  INTEGER, ALLOCATABLE, DIMENSION(:)        , PRIVATE :: nn_bnd   !nn_bnd(1:par_size) contains # wall points on each processor with (par_rank+1) from 1 to par_size
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:)    , PRIVATE :: ixyz_cls !coord indices of points closest to their el counterparts (closest points) connecting to all wall points of a certain proc: ixyz_cls(1:nn_bnd_max,1:dim,1:par_size) 
  REAL (pr), ALLOCATABLE, DIMENSION(:,:,:)  , PRIVATE :: func_cls !func values of points closest to their el counterparts (closest points) connecting to all wall points of a certain proc: func_cls(1:nn_bnd_max,1:nfunc,1:par_size)
  REAL (pr), ALLOCATABLE, DIMENSION(:,:,:,:), PRIVATE :: dfunc_cls!func grad values of points closest to their el counterparts (closest points) connecting to all wall points of a certain proc: dfunc_cls(1:nn_bnd_max,1:nfunc,1:dim,1:par_size)

  INTEGER, ALLOCATABLE, DIMENSION(:)        , PRIVATE :: nn_bnd_new !nn_bnd_new(1:par_size) contains # wall points almost evenly distributed on each processor with (par_rank+1) from 1 to par_size

  INTEGER :: wmles_rhs_wall_type ! wall conditions for the convective terms and engery viscous disspation term applied in wmles_rhs, 0 -  no modification on rhs; 1 - no-penetration; 2 - no-slip

#ifdef COMM_ONE2ONE_WMLES
  INTEGER, ALLOCATABLE, DIMENSION(:)        , PRIVATE :: nn_cls   !nn_cls(1:par_size) contains # clc  points on each processor with (par_rank+1) from 1 to par_size
  INTEGER, ALLOCATABLE :: &         
       procwall_to_send(:),                  & ! number of wall nodes (1:par_size)
       procwall_to_recv(:)
  INTEGER, ALLOCATABLE :: &         
       proccls_to_send(:),                  & ! number of wall nodes (1:par_size)
       proccls_to_recv(:)
  INTEGER, ALLOCATABLE :: &         
       procwallnew_to_send(:),                  & ! number of wall nodes (1:par_size)
       procwallnew_to_recv(:)
#endif
  

  PUBLIC :: &
          wmles_read_input, &
          wmles_compressible_setup_pde, &
          wmles_compressible_finalize_setup_pde, &
          wmles_compressible_additional_vars, &
          wmles_comp_pre_process, &
          wmles_comp_pre_project_BC, &
          wmles_comp_rhs, &
          wmles_comp_Drhs, &
          wmles_comp_Drhs_diag

  PRIVATE :: & 
          calc_wall_model_BC, &
          get_funcs_on_el_closest_points, &
          wmles_comp_pre_project_BC_aux, &
          tau_w_to_u_w, &
          share_wall_values_func_in, &
          share_wall_values_func_out, &
          share_wall_values_dfunc_out, &
          share_wall_values_ifunc_io
          

CONTAINS

  SUBROUTINE wmles_read_input()
    IMPLICIT NONE
    INTEGER, DIMENSION(2*dim)   :: wmles_surf_input  ! Temporary storage for parsing inputting 
    INTEGER :: shift, idim

    IF(sgsmodel_compress /= sgsmodel_compress_none) THEN
    CALL input_logical ('user_WMLES',user_WMLES,'default','user_WMLES: if T activates wall-modeled LES method')
    END IF

    IF (user_WMLES) THEN 
       CALL input_real ('el_hgt',el_hgt,'stop', 'el_hgt: height of the exchange layer for the WMLES module')
       CALL input_integer_vector ('wmles_surfaces',wmles_surf_input(1:2*dim),2*dim,'stop', 'wmles_surfaces in xmin, xmax, ymin, ..., 0 - inactive, 1 - active')
       DO idim = 1,dim
          shift = (idim - 1)*2
          wmles_surfaces(1:2,idim) = wmles_surf_input(shift+1:shift+2)
       END DO
       IF (ANY(wmles_surfaces(1:2,1) == 1) .OR. ANY(wmles_surfaces(1:2,3) == 1)) THEN
         CALL error('Currently the WMLES module only supports the top and/or bottom wall(s) as the wall modeled surface(s). More general setup is not ready.')
       END IF

       l_Re_tau = 1.0_pr
       CALL input_real ('l_Re_tau',l_Re_tau,'default', 'l_Re_tau: length scale of the wall-point Re_tau (n_var_yPlus) for a specific case')

       t_scale_flag = .FALSE.
       CALL input_logical ('t_scale_flag',t_scale_flag,'default','t_scale_flag: if T activates relaxation operation for the imposed fluxes BC')

       IF(t_scale_flag) THEN
         CALL input_real ('t_scale_wmles', t_scale,'stop', 't_scale_wmles: time scale to relax the imposed fluxes BCs')
         tt_scale = 1.0_pr
         CALL input_real ('tt_scale_wmles', tt_scale,'default', 'tt_scale_wmles: time scale = t_scale_wmles*tt_scale_wmles to relax the imposed fluxes BCs near the inflow plane')
         t_scale_thickness = -1.0_pr
         CALL input_real ('t_scale_thickness', t_scale_thickness,'default', 't_scale_thickness: thickness (in comp. domain) of the region applying t_scale*tt_scale to relax the imposed fluxes BCs near the inflow plane')
       END IF

       wmles_rhs_wall_type = 2
       CALL input_integer ('wmles_rhs_wall_type',wmles_rhs_wall_type,'default','wmles_rhs_wall_type: wall conditions for the convective terms and engery viscous disspation term applied in wmles_rhs, 0 -  no modification on rhs; 1 - no-penetration; 2 - no-slip ')

       CALL wall_model_read_input()

    END IF

    saveCfyPlus = .FALSE.
    call input_logical ('saveCfyPlus',saveCfyPlus,'default','saveCfyPlus: if T adds and saves Cf and yPlus fields')
  END SUBROUTINE wmles_read_input

  SUBROUTINE  wmles_compressible_setup_pde()
    USE variable_mapping
    USE compressible_mean_vars_cyl
    IMPLICIT NONE

    !register_var( var_name, integrated, adapt, interpolate, exact, saved, req_restart, FRONT_LOAD )
    IF (saveCfyPlus) THEN 
      CALL register_var( 'Cf', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      CALL register_var( 'Yplus', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      IF (saveReyAvgInt) THEN 
         CALL register_var( 'Cf_AVG', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
                      exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        CALL register_var( 'Yplus_AVG', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
                             exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      END IF
    END IF
  END SUBROUTINE  wmles_compressible_setup_pde

  ! get the indices alloted to sgs variables
  SUBROUTINE  wmles_compressible_finalize_setup_pde ()
    USE variable_mapping
    USE compressible_mean_vars_cyl
    IMPLICIT NONE
    INTEGER :: i

    IF (saveCfyPlus) THEN 
       n_var_cf = get_index('Cf           ' )
       n_var_yPlus = get_index('Yplus           ' )
       IF ( saveReyAvgInt ) THEN
          n_var_cf_avg = get_index('Cf_AVG')
          n_var_yPlus_avg = get_index('Yplus_AVG')
       END IF
    END IF

  END SUBROUTINE wmles_compressible_finalize_setup_pde

  SUBROUTINE wmles_compressible_additional_vars( t_local, flag )
    USE compressible_mean_vars_cyl
    IMPLICIT NONE

    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    LOGICAL, SAVE :: first_call = .TRUE.

    REAL (pr) :: dt_avg, relax_avg

    dt_avg = ABS( t_local - avg_timestart )
    IF (exp_avg) THEN
      relax_avg = dt / avg_timescale
    ELSE
      relax_avg = dt / (dt_avg + dt)
    END IF

    IF (saveReyAvgInt ) THEN
      IF( (restart_ReyAvg .OR. IC_restart_mode==0) .AND. first_call ) THEN

        IF (saveCfyPlus) THEN 
        u(:,n_var_cf_avg) = u(:,n_var_cf)
        u(:,n_var_yPlus_avg) = u(:,n_var_yPlus)
        END IF

      END IF

      IF(flag == 1) THEN

      IF (saveCfyPlus) THEN 
      u(:,n_var_cf_avg) =    ( 1.0_pr - relax_avg ) * u(:,n_var_cf_avg)    + ( relax_avg ) * u(:,n_var_cf) 
      u(:,n_var_yPlus_avg) = ( 1.0_pr - relax_avg ) * u(:,n_var_yPlus_avg) + ( relax_avg ) * u(:,n_var_yPlus)
      END IF
      
      END IF !flag

    END IF !saveReyAvgInt

    first_call = .FALSE.
  END SUBROUTINE wmles_compressible_additional_vars

  SUBROUTINE wmles_comp_pre_process(mapping_function, set_ixyz_cls)
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(1:nwlt,1:dim)             :: x_phys
    INTEGER :: idim
    REAL (pr) :: tmp1

    INTERFACE
       FUNCTION mapping_function ( xlocal, nlocal, t_local )
         USE curvilinear
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: nlocal
         REAL (pr), INTENT (IN) :: t_local
         REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: xlocal
         REAL (pr), DIMENSION (nlocal,dim) :: mapping_function
       END FUNCTION mapping_function
       FUNCTION set_ixyz_cls(ixyz_w, flag)
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: flag
         INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
         INTEGER, DIMENSION (dim) :: set_ixyz_cls
       END FUNCTION set_ixyz_cls
    END INTERFACE

    IF(ALLOCATED(gradT_w)) DEALLOCATE(gradT_w)
    IF(ALLOCATED(T_w)) DEALLOCATE(T_w)
    IF(ALLOCATED(mu_w)) DEALLOCATE(mu_w)
    IF(ALLOCATED(rho_w)) DEALLOCATE(rho_w)
    IF(ALLOCATED(p_w)) DEALLOCATE(p_w)
    ALLOCATE(gradT_w(1:nwlt),T_w(1:nwlt),mu_w(1:nwlt),rho_w(1:nwlt),p_w(1:nwlt))
    gradT_w = 0.0_pr
    T_w     = 0.0_pr
    mu_w    = 0.0_pr
    rho_w   = 0.0_pr
    p_w     = 0.0_pr

    IF(ALLOCATED(tau_w_vec)) DEALLOCATE(tau_w_vec)
    ALLOCATE(tau_w_vec(1:nwlt,1:dim))
    tau_w_vec=0.0_pr

    !x_phys = mapping_function( x, nwlt, t )
    x_phys(:,1:dim) = u(:,n_map(1:dim))
    IF ( ANY( transform_dir(1:dim)*prd(1:dim) .EQ. 1 ) ) THEN
       DO idim = 1, dim
         IF (prd(idim) == 1) THEN
            IF (transform_dir(idim) == 0) THEN
              x_phys(:,idim) = x(:,idim)
            ELSE IF (transform_dir(idim) == 1) THEN
              IF ( ANY(u(:,Jij_map(idim,idim)) .NE. 0.0_pr)) THEN ! H-type grids with periodic boundary conditions, thus u(:,n_map(:)) are not physical coords
                x_phys = mapping_function( x, nwlt, t )
              END IF
            END IF
         END IF
       END DO
    END IF

    !DO idim = 1,dim
    !   tmp1 = MINVAL(x_phys(:,idim))
    !   CALL parallel_global_sum( REALMINVAL = tmp1)
    !   IF(par_rank .EQ. 0) WRITE(*,'(A, 1x, I8, 1x, es15.7)') 'x_phys min in wmles pre-process', idim, tmp1
    !   tmp1 = MAXVAL(x_phys(:,idim))
    !   CALL parallel_global_sum( REALMAXVAL = tmp1)
    !   IF(par_rank .EQ. 0) WRITE(*,'(A, 1x, I8, 1x, es15.7)') 'x_phys max in wmles pre-process', idim, tmp1
    !END DO

    IF( wmles_surfaces(1,2) == 1) CALL calc_wall_model_BC(x_phys, -1, set_ixyz_cls) ! bottom wall

    IF( wmles_surfaces(2,2) == 1) CALL calc_wall_model_BC(x_phys,  1, set_ixyz_cls) ! top wall

  END SUBROUTINE wmles_comp_pre_process

  SUBROUTINE calc_wall_model_BC(x_phys, flag, set_ixyz_cls)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: flag
    REAL (pr), DIMENSION(1:nwlt,1:dim), INTENT(IN) :: x_phys
    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, i_bnd, par!, i_cls(1)
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER*8, DIMENSION(0:dim) :: i_p     
    INTEGER, DIMENSION(dim)   :: face

    REAL (pr), DIMENSION(1:nwlt,1:dim)             :: tang_dir, para_dir
    REAL (pr), DIMENSION(1:dim)                    :: normal_dir
    REAL (pr), DIMENSION(1:dim)                    :: coord_el
    REAL (pr), DIMENSION(1:dim)                    :: u_el_local, u_el_para
    REAL (pr), DIMENSION(1:dim+2)                    :: du_el
    REAL (pr) :: p_el_local, T_el_local, tau_w_local

    INTEGER, DIMENSION(1:nwlt,1:dim)             :: ixyz_cls_l
    INTEGER, DIMENSION(1:dim)                    :: ixyz_w
    INTEGER :: ii_bnd
    INTEGER*8 :: ixyz_1d

    !INTEGER,   DIMENSION(1:nwlt)                   :: nan_flag
    INTEGER, ALLOCATABLE, DIMENSION(:)             :: nan_flag
    LOGICAL   :: nan_logic
    LOGICAL, SAVE :: first_call = .TRUE.
    REAL (pr) :: tmp1, tmp2

    LOGICAL   :: cls_error

    !INTEGER,   DIMENSION(1:nwlt)                   :: iter_w, iloc
    !INTEGER :: ntmp1, ntmp1_iloc, nloc
    INTEGER, ALLOCATABLE, DIMENSION(:)             :: iter_w
    INTEGER :: iter_w_max, iter_w_max_old 
    REAL(pr):: iter_w_max_coord(1:dim)

    INTEGER :: n_wall_tot, n_wall_avg, n_wall_mod, shift
    REAL(pr), ALLOCATABLE, DIMENSION(:) :: func_el_1d, func_w_1d
    REAL(pr), ALLOCATABLE, DIMENSION(:,:,:) :: func_el, func_w

    INTERFACE
       FUNCTION set_ixyz_cls(ixyz_w, flag)
         USE wlt_vars!, ONLY: dim 
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: flag
         INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
         INTEGER, DIMENSION (dim) :: set_ixyz_cls
       END FUNCTION set_ixyz_cls
    END INTERFACE

    cls_error = .FALSE.

    !nan_flag = 0
    nan_logic = .FALSE.

    !iter_w = 0

    i_p(0) = 1
    DO i=1,dim
       i_p(i) = i_p(i-1)*(1+nxyz(i))
    END DO

    ii_bnd = 0
    ixyz_cls_l = 0
    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                      ixyz_1d       = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz !1D indices at j_lev
                      ixyz_w(1:dim) = INT(MOD(ixyz_1d-1,i_p(1:dim))/i_p(0:dim-1))  !3D indices at j_lev
                      ixyz_w(1:dim) = ixyz_w(1:dim)*2**(j_mx - j_lev)              !3D indices at j_mx

                      ii_bnd = ii_bnd + 1                                                                                
                      ixyz_cls_l(ii_bnd, 1:dim) = set_ixyz_cls(ixyz_w(1:dim), flag) !set indices of the point closest to the el point corresponding to the wall point ixyz_w
                   END DO                                                                                       
                END DO                                                                                          
             END DO
          END IF
       END DO
    END DO

    !CALL CPU_TIME(tmp1)

    ! get nn_bnd, ixyz_cls, func_cls and dfunc_cls for the wall points
    CALL get_funcs_on_el_closest_points(x_phys, ii_bnd, ixyz_cls_l(1:ii_bnd,1:dim))

    !CALL CPU_TIME(tmp2)
    !tmp2 = tmp2 - tmp1
    !CALL parallel_global_sum( REALMAXVAL = tmp2)
    !IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for get_funcs_on_el_closest_points at the longest proc', tmp2

    IF(ransodes_debug) THEN
      DO par = 1,par_size
        IF(nn_bnd(par) /= 0) THEN
           IF (par_rank .EQ. 0) WRITE(*,'(I8, 1x, A, 2(1x, es15.7))') nn_bnd(par), 'MIN/MAX y_cls', MINVAL(func_cls(1:nn_bnd(par),dim+2+2,par)), MAXVAL(func_cls(1:nn_bnd(par),dim+2+2,par))
        END IF
      END DO
    END IF

    !interpolation from values at closest grid points to values at el points
    IF(ALLOCATED(func_el)) DEALLOCATE(func_el)
    ALLOCATE( func_el(1:MAXVAL(nn_bnd(:)),1:dim+3,1:par_size) )
    func_el = 0.0_pr

    ii_bnd = 0
    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        ii_bnd = ii_bnd + 1                                                                                

                        normal_dir = 0.0_pr
                        tang_dir(i_bnd,:) = 0.0_pr
                        tang_dir(i_bnd,1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(i_bnd,2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) = flag * tang_dir(i_bnd,2)
                        normal_dir(2) =-flag * tang_dir(i_bnd,1)

                        !EL point coordinates
                        coord_el(1:dim) = x_phys(i_bnd,1:dim) + el_hgt*normal_dir(1:dim)
                        IF(SQRT(SUM((coord_el(1:dim)-func_cls(ii_bnd,dim+2+1:dim+2+dim,par_rank+1))**2)) .GT. 0.5*el_hgt) THEN
                          ixyz_1d       = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz !1D indices at j_lev
                          ixyz_w(1:dim) = INT(MOD(ixyz_1d-1,i_p(1:dim))/i_p(0:dim-1))  !3D indices at j_lev
                          ixyz_w(1:dim) = ixyz_w(1:dim)*2**(j_mx - j_lev)              !3D indices at j_mx
                          WRITE(*, '(A, 8(1x, I8))') 'par_rank, ii_bnd, ixyz_w, ixyz_cls', par_rank, ii_bnd, ixyz_w(1:dim), ixyz_cls(ii_bnd,1:dim,par_rank+1) 
                          WRITE(*, '(A, 9(1x, es15.7))') 'x_phys, coord_el, coord_cls', x_phys(i_bnd,1:dim), coord_el(1:dim), func_cls(ii_bnd,dim+2+1:dim+2+dim,par_rank+1)
                          PRINT *, '************************'
                          cls_error = .TRUE.
                          GOTO 421
                        END IF

                        du_el(1:dim+2) = 0.0_pr
                        DO idim = 1,2
                          du_el(1:dim+2) = du_el(1:dim+2) + dfunc_cls(ii_bnd,1:dim+2,idim,par_rank+1)*(coord_el(idim)-func_cls(ii_bnd,dim+2+idim,par_rank+1))
                        END DO
                        IF(.NOT. cylindrical_pde) THEN
                          du_el(1:dim+2) = du_el(1:dim+2) + dfunc_cls(ii_bnd,1:dim+2,dim,par_rank+1)*(coord_el(dim)-func_cls(ii_bnd,dim+2+dim,par_rank+1))
                        ELSE
                          du_el(1:dim+2) = du_el(1:dim+2) + dfunc_cls(ii_bnd,1:dim+2,dim,par_rank+1)*(coord_el(dim)-func_cls(ii_bnd,dim+2+dim,par_rank+1))*func_cls(ii_bnd,dim+2+2,par_rank+1)
                        END IF
                        u_el_local(1:dim) = func_cls(ii_bnd,1:dim,par_rank+1) + du_el(1:dim)
                        p_el_local        = func_cls(ii_bnd,dim+1,par_rank+1) + du_el(dim+1)
                        T_el_local        = func_cls(ii_bnd,dim+2,par_rank+1) + du_el(dim+2)
                        !p_el_local = func_cls(ii_bnd,dim+1,par_rank+1) + SUM(dfunc_cls(ii_bnd,dim+1,1:dim,par_rank+1)*(coord_el(1:dim)-func_cls(ii_bnd,dim+2+1:dim+2+dim,par_rank+1)),DIM=1)
                        !T_el_local = func_cls(ii_bnd,dim+2,par_rank+1) + SUM(dfunc_cls(ii_bnd,dim+2,1:dim,par_rank+1)*(coord_el(1:dim)-func_cls(ii_bnd,dim+2+1:dim+2+dim,par_rank+1)),DIM=1)

                        u_el_para(1:dim) = u_el_local(1:dim) - SUM(normal_dir(1:dim)*u_el_local(1:dim))*normal_dir(1:dim) ! velocity component parallel to the wall
                        para_dir(i_bnd, 1:dim)  = u_el_para(1:dim)/SQRT(SUM(u_el_para(1:dim)**2)) ! normalized vector of the parallel velocity direction

                        !func_el for values at el points
                        func_el(ii_bnd,1:dim,par_rank+1) = u_el_para(1:dim)
                        func_el(ii_bnd,dim+1,par_rank+1) = p_el_local
                        func_el(ii_bnd,dim+2,par_rank+1) = T_el_local
                        func_el(ii_bnd,dim+3,par_rank+1) = u(i_bnd,n_var_yPlus) 

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

    !share updated func_el to all proc returning a one-dimensional array func_el_1d(SUM(nn_bnd(:))*(dim+3))
    CALL share_wall_values_func_in(func_el(:,1:dim+3,:), func_el_1d, MAXVAL(nn_bnd(:)), dim+3, flag_in=0) !dim+3 vars represent u_el_para(1:dim), p_el_local, T_el_local, yPlus(i.e. Re_tau)

    n_wall_tot = SUM(nn_bnd(:))

    !allocate outputs of RANS ODE calculations
    IF(ALLOCATED(func_w_1d)) DEALLOCATE(func_w_1d)
    ALLOCATE( func_w_1d(n_wall_tot*5) ) ! 5 vars represent tau_w_local, gradT_w, T_w, mu_w, rho_w
    func_w_1d = 0.0_pr

    IF(ALLOCATED(nan_flag)) DEALLOCATE(nan_flag)
    ALLOCATE( nan_flag(n_wall_tot) )
    nan_flag = 0

    IF(ALLOCATED(iter_w)) DEALLOCATE(iter_w)
    ALLOCATE( iter_w(n_wall_tot) )
    iter_w = 0

    CALL CPU_TIME(tmp1)

    !RANS ODE calculations through all wall points organized in a 1D array with nice load balancing
    DO i = 1, nn_bnd_new(par_rank+1)
       IF(par_rank == 0) THEN
         shift = (i-1)
       ELSE
         shift = (SUM(nn_bnd_new(1:par_rank))+i-1)
       END IF

       !CALL wall_model_eq(u_el_para, p_el_local, T_el_local, u(i_bnd, n_var_yPlus), &
       !      tau_w_local, gradT_w(i_bnd), T_w(i_bnd), mu_w(i_bnd), rho_w(i_bnd), nan_flag(i_bnd), iter_w(i_bnd))
       CALL wall_model_eq(func_el_1d(shift*(dim+3)+1:shift*(dim+3)+dim), func_el_1d(shift*(dim+3)+dim+1), func_el_1d(shift*(dim+3)+dim+2), func_el_1d(shift*(dim+3)+dim+3), &
            func_w_1d(shift*5+1), func_w_1d(shift*5+2), func_w_1d(shift*5+3), func_w_1d(shift*5+4), func_w_1d(shift*5+5), nan_flag(shift+1), iter_w(shift+1))

       IF(nan_flag(shift+1) == 1) THEN 
         !WRITE(*,'(A,6(1x,es15.7))') 'u_el_para, p_el, T_el, Re_tau', u_el_para(1:dim), p_el_local, T_el_local, u(i_bnd, n_var_yPlus)
         WRITE(*,'(A,6(1x,es15.7))') 'u_el_para, p_el, T_el, Re_tau', func_el_1d(shift*(dim+3)+1:shift*(dim+3)+dim), func_el_1d(shift*(dim+3)+dim+1), func_el_1d(shift*(dim+3)+dim+2), func_el_1d(shift*(dim+3)+dim+3)
       END IF
    END DO

    CALL CPU_TIME(tmp2)
    tmp2 = tmp2 - tmp1
    CALL parallel_global_sum( REALMAXVAL = tmp2)
#ifdef FULL_PRINT
    IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for RANS ODE calculations at the longest proc', tmp2
#endif

    !share updated func_w_1d to all proc returning a three-dimensional array func_w(MAVAL(nn_bnd(:)),5,par_size)
    CALL share_wall_values_func_out(func_w, func_w_1d, n_wall_tot, 5, flag_in=2) !tau_w, gradT_w, T_w, mu_w, rho_w

    !assign RAND ODE outputs to global wall variables
    ii_bnd = 0
    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        ii_bnd = ii_bnd + 1                                                                                

                        p_w(i_bnd) = func_el(ii_bnd,dim+1,par_rank+1)
                        tau_w_vec(i_bnd,1:dim) = func_w(ii_bnd,1,par_rank+1)*para_dir(i_bnd,1:dim) ! wall stress vector. Note that the sign of tau_w_local (func_w) is obtained by the derivative with respect to the wall distance coordinate, not the global y coordinate, and is always positive from wall_model_eq
                        gradT_w(i_bnd) = func_w(ii_bnd,2,par_rank+1)
                        T_w(i_bnd)     = func_w(ii_bnd,3,par_rank+1)
                        mu_w(i_bnd)    = func_w(ii_bnd,4,par_rank+1)
                        rho_w(i_bnd)   = func_w(ii_bnd,5,par_rank+1)
                        u(i_bnd,n_var_cf)    = 2.0_pr*SUM(tau_w_vec(i_bnd,1:dim)*tang_dir(i_bnd,1:dim)) ! local Cf projected on the stream-wise direction, a negative value means the flow is separated
                        u(i_bnd,n_var_yPlus) = SQRT(ABS(u(i_bnd,n_var_cf)*0.5_pr)*rho_w(i_bnd))*l_Re_tau/mu_w(i_bnd)/mu_in(Nspec) ! local Re_tau

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

!jump from the cls_error assignment inside the above nested loops when the distance between an el point and its closest grid points are greater than 0.5*el_hgt
421 CALL parallel_global_sum ( LOGICALOR = cls_error )
    IF(cls_error) THEN
      IF(par_rank .EQ. 0) WRITE(*, '(A)') 'The found physical coordinates of some el closest points are wrong during calculations of the wall-model BC. Stop ...'
      CALL parallel_finalize
      STOP
    END IF

    IF(ANY(nan_flag(:) == 1)) nan_logic = .TRUE.
    !DO i = 1,nwlt
    !   IF(nan_flag(i) == 1) THEN 
    !     nan_logic = .TRUE.
    !     WRITE(*,'(A,3(1x,es15.7))'), 'loc_NaN ', u(i,n_map(1:dim))
    !     EXIT
    !   END IF
    !END DO
       
    CALL parallel_global_sum ( LOGICALOR = nan_logic )
    IF(nan_logic) THEN
      IF(par_rank .EQ. 0) PRINT *, 'The wall_model RANS solver returns NaN. Stop ...'
      CALL parallel_finalize
      STOP
    END IF

  END SUBROUTINE calc_wall_model_BC

  SUBROUTINE get_funcs_on_el_closest_points(x_phys, ii_bnd, ixyz_cls_l)
    USE db_tree
    USE variable_mapping !n_integrated
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ii_bnd, ixyz_cls_l(1:ii_bnd,1:dim)
    REAL (pr), DIMENSION(1:nwlt,1:dim), INTENT(IN) :: x_phys
    INTEGER :: par, proc, i, idim, i_bnd, ip, ie, i_cls_vec(1), i_cls, i_field, ixyz_field(dim), nfunc
    INTEGER*8 :: ixyz_1d
    INTEGER :: nn_bnd_max, nn_bnd_tot, ntmp1, shift, shift1!, face_type, ii, j, k, j_df, wlt_type
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(0:dim) :: i_p_face
    !INTEGER*8, DIMENSION(0:dim) :: i_p     
    !INTEGER, DIMENSION(1+dim, nwlt) :: ixyz2i

    INTEGER, ALLOCATABLE, DIMENSION(:) :: np_cls !np_cls(1:par_size) contains # closest points on each processor distributed from a certain processor with wall points
    !INTEGER, ALLOCATABLE,   DIMENSION(:) :: ixyz_cls_1d ! 1d reshapee of ixyz_cls
    !REAL (pr), ALLOCATABLE, DIMENSION(:) :: func_cls_1d ! 1d reshapee of func_cls
    !REAL (pr), ALLOCATABLE, DIMENSION(:) :: dfunc_cls_1d! 1d reshapee of dfunc_cls
    !INTEGER, ALLOCATABLE, DIMENSION(:,:,:)     :: ixyz_cls_tmp
    !REAL (pr), ALLOCATABLE, DIMENSION(:,:,:)   :: func_cls_tmp
    !REAL (pr), ALLOCATABLE, DIMENSION(:,:,:,:) :: dfunc_cls_tmp
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: func_cls_1d_c ! 1d compression of func_cls
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: dfunc_cls_1d_c! 1d compression of dfunc_cls

    REAL (pr), DIMENSION(nwlt) :: pres, temp
    REAL (pr) :: tmp1, tmp2, tmp3
    LOGICAL   :: cls_error

    INTEGER :: n_wall_avg, n_wall_mod

#ifdef COMM_ONE2ONE_WMLES
    INTEGER :: ierror, &
         pbr(0:par_size-1), &
         sdispl(0:par_size-1)                 ! send/recv displacements
    !REAL (pr), ALLOCATABLE, DIMENSION(:) :: func_cls_1d_c_tmp ! 1d compression of func_cls
    !REAL (pr), ALLOCATABLE, DIMENSION(:) :: dfunc_cls_1d_c_tmp! 1d compression of dfunc_cls
#endif

    cls_error = .FALSE.

    !!$!------------------------generate a map between ixyz at j_mx and i in 1:nwlt------------------------
    !!$i_field = 0
    !!$i_p(0) = 1
    !!$DO i=1,dim
    !!$   i_p(i) = i_p(i-1)*(1+nxyz(i))
    !!$END DO
    !!$DO j = 1, j_lev
    !!$   DO wlt_type = MIN(j-1,1),2**dim-1
    !!$      DO face_type = 0, 3**dim - 1
    !!$         DO j_df = j, j_lev
    !!$            DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
    !!$               i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

    !!$               ixyz_1d       = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz !1D indices at j_lev
    !!$               ixyz_field(1:dim) = INT(MOD(ixyz_1d-1,i_p(1:dim))/i_p(0:dim-1))  !3D indices at j_lev
    !!$               ixyz_field(1:dim) = ixyz_field(1:dim)*2**(j_mx - j_lev)              !3D indices at j_mx

    !!$               i_field = i_field + 1
    !!$               ixyz2i(1,i_field) = i 
    !!$               ixyz2i(2:1+dim,i_field) = ixyz_field(1:dim)
    !!$            END DO
    !!$         END DO
    !!$      END DO
    !!$   END DO
    !!$END DO

    !!$     IF (ransodes_debug) THEN
    !!$        !---SANITY CHECK---
    !!$        IF ( i_field /= nwlt) THEN
    !!$           PRINT *, par_rank, 'ERROR: total number of grids is not equal to nwlt when assigning ixyz2i'
    !!$           CALL parallel_finalize()
    !!$           STOP
    !!$        END IF
    !!$     END IF !ransodes_debug
    !!$!---------------------------------------------------------------------------------------------------


    ! nn_bnd: see declaration on the top
    IF(.NOT. ALLOCATED(nn_bnd)) ALLOCATE(nn_bnd(par_size)) 
    nn_bnd = 0
    nn_bnd(par_rank+1) = ii_bnd
    CALL parallel_vector_sum( INTEGER=nn_bnd, LENGTH=par_size )
    nn_bnd_max = MAXVAL(nn_bnd(1:par_size))
    nn_bnd_tot = SUM(nn_bnd(1:par_size))
#ifdef COMM_ONE2ONE_WMLES
    IF (.NOT.ALLOCATED(procwall_to_recv) ) THEN
      ALLOCATE (procwall_to_recv(0:par_size-1))
      ALLOCATE (procwall_to_send(0:par_size-1))
    END IF
  
    procwall_to_recv = 0
    procwall_to_send = 0
    DO proc=0, par_size-1
      IF (proc.NE.par_rank) &
         procwall_to_recv(proc) = nn_bnd(proc+1) !number of points to receive by the current proc from each other proc
    END DO
  
    pbr = 1
    sdispl(0) = 0
    DO proc=1, par_size-1
       sdispl(proc) = sdispl(proc-1) + 1
    END DO
    CALL MPI_ALLTOALLV( procwall_to_recv,  &
         pbr,                                &
         sdispl, MPI_INTEGER,                &
         procwall_to_send,                 &     !number of points to send by the current proc to each other proc
         pbr,                                &
         sdispl, MPI_INTEGER,                &
         MPI_COMM_WORLD, ierror )
#endif

    IF(.NOT. ALLOCATED(nn_bnd_new)) ALLOCATE(nn_bnd_new(par_size)) 
    nn_bnd_new(:) = 0

    !load balancing for rans-ode calculations through all wall points
    n_wall_avg = nn_bnd_tot/par_size
    n_wall_mod = MOD(nn_bnd_tot,par_size)
    !IF(par_rank .EQ. 0) write(*,'(A, 3(1x, I8))') 'nn_bnd_tot/avg/mod', nn_bnd_tot, n_wall_avg, n_wall_mod
    DO par = 1,par_size
      IF(par .LE. n_wall_mod) THEN 
        nn_bnd_new(par) = n_wall_avg + 1
      ELSE
        nn_bnd_new(par) = n_wall_avg
      END IF
    END DO
    !IF(par_rank .EQ. 0) write(*,'(A, 1x, I8)') 'n_bnd_tot from nn_bnd_new', SUM(nn_bnd_new(:))
#ifdef COMM_ONE2ONE_WMLES
    IF (.NOT.ALLOCATED(procwallnew_to_recv) ) THEN
      ALLOCATE (procwallnew_to_recv(0:par_size-1))
      ALLOCATE (procwallnew_to_send(0:par_size-1))
    END IF
  
    procwallnew_to_recv = 0
    procwallnew_to_send = 0
    DO proc=0, par_size-1
      IF (proc.NE.par_rank) &
         procwallnew_to_recv(proc) = nn_bnd_new(proc+1) !number of points to receive by the current proc from each other proc
    END DO
  
    pbr = 1
    sdispl(0) = 0
    DO proc=1, par_size-1
       sdispl(proc) = sdispl(proc-1) + 1
    END DO
    CALL MPI_ALLTOALLV( procwallnew_to_recv,  &
         pbr,                                &
         sdispl, MPI_INTEGER,                &
         procwallnew_to_send,                 &     !number of points to send by the current proc to each other proc
         pbr,                                &
         sdispl, MPI_INTEGER,                &
         MPI_COMM_WORLD, ierror )
#endif


    !IF(par_rank .EQ. 0) WRITE(*, '(A, I16)') 'In wmles, total wall points at a surface ', SUM(nn_bnd(:))
    !IF(par_rank .EQ. 0) WRITE(*, '(A, 2(I16))') 'In wmles, the most wall points among all proc ', nn_bnd_max
    !ntmp1=0
    !do par=1,par_size
    !  if(nn_bnd(par) .NE. 0) ntmp1 = ntmp1 + 1 
    !end do
    !IF(par_rank .EQ. 0) WRITE(*, '(A, 2(I16))') 'In wmles, no. proc w/ bottom wall points ', ntmp1
    
    ! ixyz_cls: see decleration on the top
    IF(ALLOCATED(ixyz_cls)) DEALLOCATE(ixyz_cls)
    ALLOCATE(ixyz_cls(1:nn_bnd_max,1:dim,1:par_size))
    ixyz_cls = 0
    !IF(ALLOCATED(ixyz_cls_1d)) DEALLOCATE(ixyz_cls_1d)
    !ALLOCATE(ixyz_cls_1d(nn_bnd_max*dim*par_size))
    !ixyz_cls_1d = 0

    IF(nn_bnd(par_rank+1) /= 0) THEN ! a processor with wall points
      ixyz_cls(1:nn_bnd(par_rank+1),1:dim,par_rank+1) = ixyz_cls_l(1:nn_bnd(par_rank+1),1:dim)
    END IF 

!****************************************************************************
    !IF(ALLOCATED(ixyz_cls_tmp)) DEALLOCATE(ixyz_cls_tmp)
    !ALLOCATE(ixyz_cls_tmp(1:nn_bnd_max,1:dim,1:par_size))
    !ixyz_cls_tmp = ixyz_cls
    CALL share_wall_values_ifunc_io(ixyz_cls, nn_bnd_max, dim, flag_in=0)
!****************************************************************************

    !ixyz_cls_1d = RESHAPE(ixyz_cls,    (/nn_bnd_max*dim*par_size/))
    !CALL parallel_vector_sum( INTEGER=ixyz_cls_1d(:), LENGTH=nn_bnd_max*dim*par_size)
    !ixyz_cls    = RESHAPE(ixyz_cls_1d, (/nn_bnd_max,dim,par_size/))

!****************************************************************************
    !ntmp1 = 0
    !ntmp1 = SUM(ABS(ixyz_cls_tmp(:,:,:)-ixyz_cls(:,:,:)))
    !CALL parallel_global_sum( INTEGER=ntmp1 )
    !IF(par_rank .EQ. 0) PRINT *, 'compare two ixyz_cls arrays', ntmp1 
!****************************************************************************

    nfunc = dim+2
    ! func_cls: see decleration on the top
    ! 1:nfunc+dim -- u(1:dim), p, T & x_phys(1:dim)
    IF(ALLOCATED(func_cls)) DEALLOCATE(func_cls)
    ALLOCATE( func_cls(1:nn_bnd_max,1:nfunc+dim,1:par_size) )
    func_cls = 0.0_pr
    !IF(ALLOCATED(func_cls_1d)) DEALLOCATE(func_cls_1d)
    !ALLOCATE( func_cls_1d(nn_bnd_max*(nfunc+dim)*par_size) )
    !func_cls_1d = 0.0_pr

!****************************************************************************
    IF(ALLOCATED(func_cls_1d_c)) DEALLOCATE(func_cls_1d_c)
    ALLOCATE( func_cls_1d_c(nn_bnd_tot*(nfunc+dim)) )
    func_cls_1d_c = 0.0_pr
!****************************************************************************

    ! dfunc_cls: see decleration on the top
    ! 1:nfunc -- u(1:dim), p & T
    IF(ALLOCATED(dfunc_cls)) DEALLOCATE(dfunc_cls)
    ALLOCATE( dfunc_cls(1:nn_bnd_max,1:nfunc,1:dim,1:par_size) )
    dfunc_cls = 0.0_pr
    !IF(ALLOCATED(dfunc_cls_1d)) DEALLOCATE(dfunc_cls_1d)
    !ALLOCATE( dfunc_cls_1d(nn_bnd_max*nfunc*dim*par_size) )
    !dfunc_cls_1d = 0.0_pr

!****************************************************************************
    IF(ALLOCATED(dfunc_cls_1d_c)) DEALLOCATE(dfunc_cls_1d_c)
    ALLOCATE( dfunc_cls_1d_c(nn_bnd_tot*nfunc*dim) )
    dfunc_cls_1d_c = 0.0_pr
!****************************************************************************
 
    IF (ransodes_debug) THEN
    IF(ALLOCATED(np_cls)) DEALLOCATE(np_cls)
    ALLOCATE(np_cls(par_size))
    np_cls = 0
    END IF !ransodes_debug

    pres(:) = calc_pressure(u(:,1:n_integrated),nwlt,n_integrated)
    temp(:) = pres(:) / u(:,n_den) / R_in(Nspec)

    !fill func_cls and dfunc_cls by every individual proc
    !tmp3 = 0.0_pr
#ifdef COMM_ONE2ONE_WMLES
    IF(.NOT. ALLOCATED(nn_cls)) ALLOCATE(nn_cls(par_size)) 
    nn_cls = 0
#endif
    DO par = 1,par_size
       IF (nn_bnd(par) /= 0) THEN
          IF (ransodes_debug) THEN
          ip = 0
          np_cls = 0
          END IF
          DO i = 1, nn_bnd(par)
             CALL DB_get_proc_by_coordinates(ixyz_cls(i,1:dim,par), j_mx, proc)
             !CALL CPU_TIME(tmp1)
             IF (proc == par_rank) THEN
                IF (ransodes_debug) THEN
                ip = ip + 1
                END IF
#ifdef COMM_ONE2ONE_WMLES
                nn_cls(par_rank+1) = nn_cls(par_rank+1) + 1 !count cls points belonging to par_rank
#endif

                !---------------find i_cls in 1:nwlt mapping from ixyz at j_mx---------------
                !!$DO i_field = 1,nwlt
                !!$  IF(ALL(ixyz_cls(i,1:dim,par)==ixyz2i(2:1+dim,i_field))) THEN 
                !!$    i_cls = ixyz2i(1,i_field)
                !!$    EXIT
                !!$  END IF
                !!$END DO
                !!$IF(ANY(ixyz_cls(i,1:dim,par)/=ixyz2i(2:1+dim,i_field))) THEN
                !!$  cls_error = .TRUE.
                !!$  EXIT
                !!$END IF
                CALL get_indices_by_coordinate(1,ixyz_cls(i,1:dim,par),j_mx,i_cls_vec(1),0)
                i_cls = i_cls_vec(1)
                IF(i_cls == 0) THEN
                  cls_error = .TRUE.
                  WRITE(*,'(A, 3(1x,I8))') 'ixyz_cls', ixyz_cls(i,1:dim,par)
                  EXIT
                END IF

                !IF(par == 1) WRITE(*,'(A, 8(1x, I8))') 'ixyz_cls, ixyz2i, i_cls, nwlt', ixyz_cls(i,1:dim,par), ixyz2i(2:1+dim,i_field), i_cls, nwlt
                !IF(par == 1) WRITE(*,'(A, 2(1x, I8), 1x, es15.7)') 'y coord', par_rank, i, x_phys(i_cls,2)
                func_cls(i,1:dim,par) = u(i_cls,n_mom(1:dim))/u(i_cls,n_den)  !u_i
                func_cls(i,dim+1,par) = pres(i_cls)                           !p
                func_cls(i,dim+2,par) = temp(i_cls)                           !T
                DO idim = 1,dim
                func_cls(i,dim+2+idim,par) = x_phys(i_cls,idim)               !x_phys
                dfunc_cls(i,1:dim,idim,par)  = gradV(1:dim,i_cls,idim)        !grad(u_i)
                END DO
                dfunc_cls(i,dim+1,1:dim,par) = gradV(dim+Nspec+1,i_cls,1:dim) !grad(p)
                dfunc_cls(i,dim+2,1:dim,par) = gradV(dim+1,i_cls,1:dim)       !grad(T)
                IF(cylindrical_pde) THEN
                  dfunc_cls(i,1:dim,3,par) = dfunc_cls(i,1:dim,3,par)/func_cls(i,dim+2+2,par)
                  dfunc_cls(i,2,3,par)     = dfunc_cls(i,2,3,par) - func_cls(i,3,par)/func_cls(i,dim+2+2,par)
                  dfunc_cls(i,3,3,par)     = dfunc_cls(i,3,3,par) + func_cls(i,2,par)/func_cls(i,dim+2+2,par)
                  dfunc_cls(i,dim+1,3,par) = dfunc_cls(i,dim+1,3,par)/func_cls(i,dim+2+2,par)
                  dfunc_cls(i,dim+2,3,par) = dfunc_cls(i,dim+2,3,par)/func_cls(i,dim+2+2,par)
                END IF

!****************************************************************************
                !assign corresponding elements in 1d compression of func_cls and dfunc_cls
                IF (par ==1) THEN
                  shift = (i-1)
                ELSE
                  shift = (SUM(nn_bnd(1:par-1))+i-1)
                END IF
                func_cls_1d_c(shift*(nfunc+dim)+1:shift*(nfunc+dim)+(nfunc+dim)) = func_cls(i,1:nfunc+dim,par)
                DO idim = 1,dim
                  dfunc_cls_1d_c(shift*nfunc*dim+(idim-1)*nfunc+1:shift*nfunc*dim+(idim-1)*nfunc+nfunc) = dfunc_cls(i,1:nfunc,idim,par)
                END DO
!****************************************************************************
             END IF
             !CALL CPU_TIME(tmp2)
             !tmp3 = tmp3 + tmp2 - tmp1
          END DO
          !IF (ransodes_debug) THEN
          !   np_cls(par_rank+1) = ip
          !   CALL parallel_vector_sum( INTEGER=np_cls, LENGTH=par_size )
          !   !IF(par_rank .EQ. 0) WRITE(*,'(A, 3(1x, I8))') 'np_cls/nn_bnd(', par, SUM(np_cls(1:par_size)), nn_bnd(par)
          !   !---SANITY CHECK---
          !   IF (SUM(np_cls(1:par_size)) /= nn_bnd(par)) THEN
          !      IF(par_rank .EQ. 0) WRITE(*,'(A, 2(1x, I16))') &
          !      'ERROR: sum of distributed closest points from a certatin proc is not equal to total num of wall points of this proc', SUM(np_cls(1:par_size)), nn_bnd(par)
          !      CALL parallel_finalize()
          !      STOP
          !   END IF
          !END IF !ransodes_debug
          IF(cls_error) THEN
            EXIT
          END IF
       END IF ! nn_bnd
    END DO !par
    !CALL parallel_global_sum( REALMAXVAL = tmp3)
    !IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for evaluating (d)func_cls at the longest proc:', tmp3
#ifdef COMM_ONE2ONE_WMLES
    CALL parallel_vector_sum( INTEGER=nn_cls, LENGTH=par_size )
    IF(par_rank .EQ. 0) PRINT *, 'sum of nn_bnd and nn_cls', nn_bnd_tot, SUM(nn_cls(1:par_size))

    !IF(ALLOCATED(func_cls_1d_c_tmp)) DEALLOCATE(func_cls_1d_c_tmp)
    !ALLOCATE( func_cls_1d_c_tmp(nn_bnd_tot*(nfunc+dim)) )
    !func_cls_1d_c_tmp = 0.0_pr

    !IF(ALLOCATED(dfunc_cls_1d_c_tmp)) DEALLOCATE(dfunc_cls_1d_c_tmp)
    !ALLOCATE( dfunc_cls_1d_c_tmp(nn_bnd_tot*nfunc*dim) )
    !dfunc_cls_1d_c_tmp = 0.0_pr

    !DO par = 1,par_size
    !   IF (nn_cls(par) /= 0) THEN
    !      DO i = 1, nn_cls(par)
    !         !assign corresponding elements in 1d compression of func_cls and dfunc_cls
    !         IF (par ==1) THEN
    !           shift = (i-1)
    !         ELSE
    !           shift = (SUM(nn_cls(1:par-1))+i-1)
    !         END IF
    !         shift1 = shift*(nfunc+dim)
    !         func_cls_1d_c_tmp(shift1+1:shift1+(nfunc+dim)) = func_cls_1d_c(shift1+1:shift1+(nfunc+dim))
    !         DO idim = 1,dim
    !           shift1 = shift*nfunc*dim+(idim-1)*nfunc
    !           dfunc_cls_1d_c_tmp(shift1+1:shift1+nfunc) = dfunc_cls_1d_c(shift1+1:shift1+nfunc)
    !         END DO
    !      END DO
    !   END IF ! nn_cls
    !END DO !par

    IF (.NOT.ALLOCATED(proccls_to_recv) ) THEN
      ALLOCATE (proccls_to_recv(0:par_size-1))
      ALLOCATE (proccls_to_send(0:par_size-1))
    END IF
  
    proccls_to_recv = 0
    proccls_to_send = 0
    DO proc=0, par_size-1
      IF (proc.NE.par_rank) &
         proccls_to_recv(proc) = nn_cls(proc+1) !number of points to receive by the current proc from each other proc
    END DO
  
    pbr = 1
    sdispl(0) = 0
    DO proc=1, par_size-1
       sdispl(proc) = sdispl(proc-1) + 1
    END DO
    CALL MPI_ALLTOALLV( proccls_to_recv,  &
         pbr,                                &
         sdispl, MPI_INTEGER,                &
         proccls_to_send,                 &     !number of points to send by the current proc to each other proc
         pbr,                                &
         sdispl, MPI_INTEGER,                &
         MPI_COMM_WORLD, ierror )
#endif

    CALL parallel_global_sum ( LOGICALOR = cls_error )
    IF(cls_error) THEN
      IF(par_rank .EQ. 0) WRITE(*, '(A)') 'Errors occur when finding function values of el closest points among processors. '
      IF(par_rank .EQ. 0) WRITE(*, '(A)') 'Most likely some closest points are not present in the adaptive mesh (sig+adj). Stop ...'
      CALL parallel_finalize
      STOP
    END IF

    !IF(ransodes_debug) THEN
    !  DO par = 1,par_size
    !    IF(nn_bnd(par) /= 0) THEN
    !       WRITE(*,'(2(I8, 1x), A, 2(1x, es15.7))') par_rank, count(func_cls(:,dim+2+2,par).NE.0.0_pr), 'MIN/MAX y_cls', MINVAL(func_cls(:,dim+2+2,par)), MAXVAL(func_cls(:,dim+2+2,par))
    !       EXIT
    !    END IF
    !  END DO
    !END IF

    !CALL CPU_TIME(tmp1)

!****************************************************************************
    !IF(ALLOCATED(func_cls_tmp)) DEALLOCATE(func_cls_tmp)
    !!ALLOCATE( func_cls_tmp(1:nn_bnd_max,1:nfunc+dim,1:par_size) )
    !!func_cls_tmp = func_cls
    CALL share_wall_values_func_out(func_cls, func_cls_1d_c, nn_bnd_tot, nfunc+dim, flag_in=1)

    !IF(ALLOCATED(dfunc_cls_tmp)) DEALLOCATE(dfunc_cls_tmp)
    !!ALLOCATE( dfunc_cls_tmp(1:nn_bnd_max,1:nfunc,1:dim,1:par_size) )
    !!dfunc_cls_tmp = dfunc_cls
    CALL share_wall_values_dfunc_out(dfunc_cls, dfunc_cls_1d_c, nn_bnd_tot, nfunc, flag_in=1)
!****************************************************************************

    !func_cls_1d = RESHAPE(func_cls,    (/nn_bnd_max*(nfunc+dim)*par_size/))
    !CALL parallel_vector_sum( REAL=func_cls_1d(:), LENGTH=nn_bnd_max*(nfunc+dim)*par_size)
    !func_cls    = RESHAPE(func_cls_1d, (/nn_bnd_max,(nfunc+dim),par_size/))

    !dfunc_cls_1d = RESHAPE(dfunc_cls,    (/nn_bnd_max*nfunc*dim*par_size/))
    !CALL parallel_vector_sum( REAL=dfunc_cls_1d(:), LENGTH=nn_bnd_max*nfunc*dim*par_size)
    !dfunc_cls    = RESHAPE(dfunc_cls_1d, (/nn_bnd_max,nfunc,dim,par_size/))

!****************************************************************************
    !tmp1 = 0.0_pr
    !tmp1 = SUM(ABS(func_cls_tmp(:,:,:)-func_cls(:,:,:)))
    !CALL parallel_global_sum( REAL=tmp1 )
    !IF(par_rank .EQ. 0) PRINT *, 'compare two func_cls arrays', tmp1 

    !tmp1 = 0
    !tmp1 = SUM(ABS(dfunc_cls_tmp(:,:,:,:)-dfunc_cls(:,:,:,:)))
    !CALL parallel_global_sum( REAL=tmp1 )
    !IF(par_rank .EQ. 0) PRINT *, 'compare two dfunc_cls arrays', tmp1 
!****************************************************************************

    !CALL CPU_TIME(tmp2)
    !tmp2 = tmp2 - tmp1
    !CALL parallel_global_sum( REALMAXVAL = tmp2)
    !IF (par_rank .eq. 0) WRITE(*,'(A, es15.7)'), 'CPU time for sync (d)func_cls at the longest proc:', tmp2

  END SUBROUTINE get_funcs_on_el_closest_points

  SUBROUTINE wmles_comp_pre_project_BC(u_integrated, meth, slip_wall, adiab_wall)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    LOGICAL, INTENT(IN), OPTIONAL :: slip_wall !flag to modify wall velocity as no-penetration condition
    LOGICAL, INTENT(IN), OPTIONAL :: adiab_wall !flag to modify wall temperature as adiabatic temperature
    REAL (pr), DIMENSION (ng,ne), INTENT(INOUT) :: u_integrated
    LOGICAL :: slip_local, adiab_local

    slip_local = .FALSE.
    IF(PRESENT(slip_wall)) slip_local = slip_wall
    adiab_local = .FALSE.
    IF(PRESENT(adiab_wall)) adiab_local = adiab_wall

    IF( wmles_surfaces(1,2) == 1) CALL wmles_comp_pre_project_BC_aux(u_integrated, meth, -1, slip_local, adiab_local)
                                      
    IF( wmles_surfaces(2,2) == 1) CALL wmles_comp_pre_project_BC_aux(u_integrated, meth,  1, slip_local, adiab_local)
  END SUBROUTINE wmles_comp_pre_project_BC 

  SUBROUTINE wmles_comp_pre_project_BC_aux(u_integrated, meth, flag, slip_wall, adiab_wall)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth, flag
    LOGICAL, INTENT(IN) :: slip_wall, adiab_wall
    REAL (pr), DIMENSION (ng,ne), INTENT(INOUT) :: u_integrated
    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    REAL (pr), DIMENSION(1:dim)                    :: normal_dir, tang_dir
    REAL (pr), DIMENSION(1:nwlt,1:dim)             :: du_diag, d2u_diag
    REAL (pr), DIMENSION(1:dim)                    :: u_w

    REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old, v_tmp(dim+Nspec+1,2), f_tmp, p_min, p_max, T_tmp
    INTEGER   :: i_bnd_p_min, i_bnd_p_max

    IF(ransodes_debug) THEN
       tmp1 = SUM(gradVprim(1:dim+1,:,1:dim))
       CALL parallel_global_sum( REAL = tmp1)
       IF(par_rank .EQ. 0) WRITE(*,'(A, es15.7)') 'Sum of gradVprim in wmles project BC', tmp1
    END IF

    IF(.NOT. t_scale_flag) t_scale = dt

    p_min = 1.0e+12_pr
    p_max =-1.0e+12_pr

    CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nwlt, meth, meth, 10)
    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) = flag * tang_dir(2)
                        normal_dir(2) =-flag *  tang_dir(1)

                        !Correct wall velocity algebraically by imposing tau_ij*n_j = tau_w_i
                        IF(.NOT. cylindrical_pde) THEN
                        CALL tau_w_to_u_w(u_w(1:dim), tau_w_vec(i_bnd,1:dim)/mu_w(i_bnd)/mu_in(Nspec), u_integrated(i_bnd,n_mom(1:dim))/u_integrated(i_bnd,n_den), gradVprim(1:dim,i_bnd,1:dim), du_diag(i_bnd, 1:dim), normal_dir(1:dim))
                        ELSE
                        CALL tau_w_to_u_w(u_w(1:dim), tau_w_vec(i_bnd,1:dim)/mu_w(i_bnd)/mu_in(Nspec), u_integrated(i_bnd,n_mom(1:dim))/u_integrated(i_bnd,n_den), gradVprim(1:dim,i_bnd,1:dim), du_diag(i_bnd, 1:dim), normal_dir(1:dim), u(i_bnd,n_map(2)))
                        END IF

                      IF (adiab_wall) THEN
                        !Modify wall temperature as adiabatic temperature
                        T_tmp = T_w(i_bnd)
                      ELSE
                        !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=gradT_w. It assumes that diagonal term is correct and there is no coupling
                        T_tmp = Vprim(i_bnd,dim+1) - (normal_dir(1)*gradVprim(dim+1,i_bnd,1) + normal_dir(2)*gradVprim(dim+1,i_bnd,2) - gradT_w(i_bnd))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                      END IF !adiab_wall

                        !Relaxation operation (soft BC) for the primitive wall values
                      IF( t_scale_flag ) THEN
                        v_tmp(1:dim,1)       = (1.0_pr - dt/t_scale)*Vprim(i_bnd,1:dim) + dt/t_scale*u_w(1:dim)
                        v_tmp(dim+1,1)       = (1.0_pr - dt/t_scale)*Vprim(i_bnd,dim+1) + dt/t_scale*T_tmp
                        v_tmp(dim+Nspec+1,1) = (1.0_pr - dt/t_scale)*Vprim(i_bnd,dim+Nspec+1) + dt/t_scale*p_w(i_bnd)

                        v_tmp(1:dim,2)       = (1.0_pr - dt/(t_scale*tt_scale))*Vprim(i_bnd,1:dim) + dt/(t_scale*tt_scale)*u_w(1:dim)
                        v_tmp(dim+1,2)       = (1.0_pr - dt/(t_scale*tt_scale))*Vprim(i_bnd,dim+1) + dt/(t_scale*tt_scale)*T_tmp
                        v_tmp(dim+Nspec+1,2) = (1.0_pr - dt/(t_scale*tt_scale))*Vprim(i_bnd,dim+Nspec+1) + dt/(t_scale*tt_scale)*p_w(i_bnd)

                        f_tmp = 0.5_pr*(1.0_pr + tanh(20.0_pr*(x(i_bnd,1) - xyzlimits(1,1) - t_scale_thickness)/t_scale_thickness))
                        Vprim(i_bnd,1:dim)       = (1.0_pr - f_tmp)*v_tmp(1:dim,2)       + f_tmp*v_tmp(1:dim,1)           !velocity   
                        Vprim(i_bnd,dim+1)       = (1.0_pr - f_tmp)*v_tmp(dim+1,2)       + f_tmp*v_tmp(dim+1,1)           !temperature
                        Vprim(i_bnd,dim+Nspec+1) = (1.0_pr - f_tmp)*v_tmp(dim+Nspec+1,2) + f_tmp*v_tmp(dim+Nspec+1,1)     !pressure
                      ELSE !t_scale_flag
                        Vprim(i_bnd,1:dim)       = (1.0_pr - dt/t_scale)*Vprim(i_bnd,1:dim) + dt/t_scale*u_w(1:dim)       !velocity
                        Vprim(i_bnd,dim+1)       = (1.0_pr - dt/t_scale)*Vprim(i_bnd,dim+1) + dt/t_scale*T_tmp            !temperature
                        Vprim(i_bnd,dim+Nspec+1) = (1.0_pr - dt/t_scale)*Vprim(i_bnd,dim+Nspec+1) + dt/t_scale*p_w(i_bnd) !pressure
                      END IF !t_scale_flag

                      ! Modify wall velocity as no-penetration condition
                      IF (slip_wall) THEN
                        !below is true because normal_dir(3) = 0
                        tmp1 = Vprim(i_bnd,1)*tang_dir(1)+Vprim(i_bnd,2)*tang_dir(2) !ut_mag = u_vec*t_vec, magnitude of the tangential velocity
                        Vprim(i_bnd,1) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
                        Vprim(i_bnd,2) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions
                      END IF !slip_wall

                        u_integrated(i_bnd,n_den) = Vprim(i_bnd,dim+Nspec+1)/R_in(Nspec)/Vprim(i_bnd,dim+1)
                        u_integrated(i_bnd,n_mom(1:dim)) = u_integrated(i_bnd,n_den)*Vprim(i_bnd,1:dim)
                        u_integrated(i_bnd,n_eng) = 0.5_pr*u_integrated(i_bnd,n_den)*SUM(Vprim(i_bnd,1:dim)**2) + Vprim(i_bnd,dim+1) * cv_in(Nspec) * F_compress * u_integrated(i_bnd,n_den) !Calculate total energy 

                      IF( t_scale_flag ) THEN
                        IF(p_min .GT. Vprim(i_bnd, dim+Nspec+1)) THEN 
                           p_min = Vprim(i_bnd, dim+Nspec+1)
                           i_bnd_p_min = i_bnd
                        END IF
                        IF(p_max .LT. Vprim(i_bnd, dim+Nspec+1)) THEN 
                           p_max = Vprim(i_bnd, dim+Nspec+1)
                           i_bnd_p_max = i_bnd
                        END IF
                      END IF !t_scale_flag

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

    IF( t_scale_flag ) THEN
         tmp1_old = p_min
         tmp2_old = p_max
         CALL parallel_global_sum( REALMINVAL = p_min )
         CALL parallel_global_sum( REALMAXVAL = p_max )

         IF (tmp1_old == p_min) THEN
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'wall p min at', u(i_bnd_p_min, n_map(1:dim)), ' w/ p, and p_w (p_el)', Vprim(i_bnd_p_min,dim+Nspec+1), p_w(i_bnd_p_min)
         END IF

         IF (tmp2_old == p_max) THEN
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'wall p max at', u(i_bnd_p_max, n_map(1:dim)), ' w/ p, and p_w (p_el)', Vprim(i_bnd_p_max,dim+Nspec+1), p_w(i_bnd_p_max)
         END IF
    END IF !t_scale_flag

    IF(ransodes_debug) THEN
         tmp1 = MINVAL(Vprim(:,dim+1)); tmp1_old = tmp1
         tmp2 = MAXVAL(Vprim(:,dim+1)); tmp2_old = tmp2
         CALL parallel_global_sum( REALMINVAL = tmp1 )
         CALL parallel_global_sum( REALMAXVAL = tmp2 )

         IF (tmp1_old == tmp1) THEN
           i = MINLOC( Vprim(:,dim+1), DIM=1)
           WRITE(*, '(A, es15.7, A, 3(1x, es15.7))'), 'temp min after wmles project BC', tmp1, ' at', u(i, n_map(1:dim))
           WRITE(*, '(A, 3(1x,es15.7))'), 'gradT_w and du_diag(1:2) at the temp min point', gradT_w(i), du_diag(i,1:2)
         END IF

         IF (tmp2_old == tmp2) THEN
           i = MAXLOC( Vprim(:,dim+1), DIM=1)
           WRITE(*, '(A, es15.7, A, 3(1x, es15.7))'), 'temp max after wmles project BC', tmp2, ' at', u(i, n_map(1:dim))
           WRITE(*, '(A, 3(1x,es15.7))'), 'gradT_w and du_diag(1:2) at the temp max point', gradT_w(i), du_diag(i,1:2)
         END IF
    END IF

  END SUBROUTINE wmles_comp_pre_project_BC_aux

  SUBROUTINE tau_w_to_u_w(u_w, tau_w, u_old, du_old, du_diag, n_vec, radius)
    IMPLICIT NONE
    REAL(pr), DIMENSION(1:dim), INTENT(IN)       :: tau_w, u_old, du_diag, n_vec
    REAL(pr), DIMENSION(1:dim,1:dim), INTENT(IN) :: du_old
    REAL(pr), DIMENSION(1:dim)                   :: u_w, tau_ij_n_j, f_tmp
    REAL(pr), DIMENSION(1:dim,1:dim)             :: du, tau_ij, Au, Au_inv
    REAL(pr) :: div, det
    INTEGER :: i, j, flag
    REAL(pr), OPTIONAL :: radius

    u_w = 0.0_pr
    !velocity gradients in terms of zero wall velocity u_w
    DO j = 1,dim
      DO i = 1,dim
        du(i,j) = du_old(i,j) - du_diag(j)*u_old(i) + du_diag(j)*u_w(i)
      END DO
    END DO
    IF(cylindrical_pde) THEN
       du(1:dim,3) = du(1:dim,3)/radius
       du(2,3) = du(2,3) - u_w(3)/radius
       du(3,3) = du(3,3) + u_w(2)/radius
    END IF

    !velocity divergence in terms of zero wall velocity u_w
    div = 0.0_pr
    DO i = 1,dim
      div = div + du(i,i)
    END DO

    !stress tensor components (without mu) in terms of zero wall velocity u_w
    DO j = 1,dim
      DO i = 1,dim
        tau_ij(i,j) = du(i,j) + du(j,i)
        IF(i == j) THEN
          tau_ij(i,j) = tau_ij(i,j) - 2.0_pr/3.0_pr*div
        END IF
      END DO
    END DO

    DO i = 1,dim
      tau_ij_n_j(i) = SUM(tau_ij(i,1:dim)*n_vec(1:dim), DIM=1)
    END DO

    !coefficients of matrix operator A for A*u_w = tau_w - tau_ij*n_j(u_w=0) (recasted from tau_ij*n_j = tau_w). Note n_vec(3) is 0.
    IF(.NOT. cylindrical_pde) THEN

    Au(1,1) =  4.0_pr/3.0_pr*n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)
    Au(1,2) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(2) + n_vec(2)*du_diag(1)
    Au(1,3) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(3)
    Au(2,1) =                n_vec(1)*du_diag(2) - 2.0_pr/3.0_pr*n_vec(2)*du_diag(1)
    Au(2,2) =                n_vec(1)*du_diag(1) + 4.0_pr/3.0_pr*n_vec(2)*du_diag(2)
    Au(2,3) =                                    - 2.0_pr/3.0_pr*n_vec(2)*du_diag(3)
    Au(3,1) =                n_vec(1)*du_diag(3) 
    Au(3,2) =                                      n_vec(2)*du_diag(3) 
    Au(3,3) =                n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)

    ELSE

    Au(1,1) =  4.0_pr/3.0_pr*n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)
    Au(1,2) = -2.0_pr/3.0_pr*(n_vec(1)*du_diag(2) + n_vec(1)/radius) + n_vec(2)*du_diag(1)
    Au(1,3) = -2.0_pr/3.0_pr*(n_vec(1)*du_diag(3)/radius)
    Au(2,1) =                n_vec(1)*du_diag(2) - 2.0_pr/3.0_pr*n_vec(2)*du_diag(1)
    Au(2,2) =                n_vec(1)*du_diag(1) + 4.0_pr/3.0_pr*n_vec(2)*du_diag(2) - 2.0_pr/3.0_pr*n_vec(2)/radius
    Au(2,3) =                                    - 2.0_pr/3.0_pr*n_vec(2)*du_diag(3)/radius
    Au(3,1) =                n_vec(1)*du_diag(3)/radius
    Au(3,2) =                                      n_vec(2)*du_diag(3)/radius
    Au(3,3) =                n_vec(1)*du_diag(1) + n_vec(2)*(du_diag(2) - 1.0_pr/radius)

    END IF

    f_tmp(1:dim) = tau_w(1:dim) - tau_ij_n_j(1:dim)
    
    !find inverse of A for A*u_w = tau_w - tau_ij*n_j(u_w=0)
    det =    Au(1,1) * ( Au(2,2) * Au(3,3) - Au(2,3) * Au(3,2) ) &
           - Au(1,2) * ( Au(2,1) * Au(3,3) - Au(2,3) * Au(3,1) ) &
           + Au(1,3) * ( Au(2,1) * Au(3,2) - Au(2,2) * Au(3,1) ) 
    flag = 0
    IF ( ABS( det ) .LT. 1.0e-10_pr ) flag = 1
    IF ( flag .EQ. 1 ) THEN
      PRINT *, 'Determinant of A for A*u_w = tau_w - tau_ij*n_j(u_w=0) is zero.'
    ELSE
      det = 1.0_pr/det
    END IF

    Au_inv(1,1) =   det * (Au(2,2)*Au(3,3) - Au(2,3)*Au(3,2)) 
    Au_inv(2,1) = - det * (Au(2,1)*Au(3,3) - Au(2,3)*Au(3,1)) 
    Au_inv(3,1) =   det * (Au(2,1)*Au(3,2) - Au(2,2)*Au(3,1)) 

    Au_inv(1,2) = - det * (Au(1,2)*Au(3,3) - Au(1,3)*Au(3,2)) 
    Au_inv(2,2) =   det * (Au(1,1)*Au(3,3) - Au(1,3)*Au(3,1)) 
    Au_inv(3,2) = - det * (Au(1,1)*Au(3,2) - Au(1,2)*Au(3,1)) 

    Au_inv(1,3) =   det * (Au(1,2)*Au(2,3) - Au(1,3)*Au(2,2)) 
    Au_inv(2,3) = - det * (Au(1,1)*Au(2,3) - Au(1,3)*Au(2,1)) 
    Au_inv(3,3) =   det * (Au(1,1)*Au(2,2) - Au(1,2)*Au(2,1)) 
           
    DO i = 1,dim
      u_w(i)  = SUM(Au_inv(i,1:dim) * f_tmp(1:dim), DIM=1)
    END DO

  END SUBROUTINE tau_w_to_u_w 

  SUBROUTINE wmles_comp_rhs (wmles_rhs, u_integrated, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: wmles_rhs
    REAL (pr), DIMENSION (ng*ne) :: int_rhs
    INTEGER, INTENT(IN) :: meth 

    INTEGER :: i, j, shift, jshift,j_df, k, i_bnd, tempintd
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,ne*dim) :: F !flux
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: dF, d2F
    REAL (pr), DIMENSION (ng,3) :: props
    REAL (pr), DIMENSION (ng,3*(3+1)/2) :: S0_ij
    REAL (pr), DIMENSION (ng) :: Smod
    INTEGER, DIMENSION(dim,dim)             :: ij2k

    REAL (pr), DIMENSION(1:dim)                    :: normal_dir, tang_dir
    REAL (pr), DIMENSION(ng,dim)                   :: u_w, gradT

    INTEGER :: face_type, nloc, wlt_type
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: tmp1

    !Impose wall velocity with the no-penetration (or no-slip) condition on the wall
    u_w(:,1:dim) = Vprim(:,1:dim)
    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN     ! bottom wall 
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                      IF(wmles_rhs_wall_type == 1) THEN ! no-penetration
                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) = -tang_dir(2)
                        normal_dir(2) =  tang_dir(1)

                        !u_w is the wall parallel velocity for the no-penetration condition
                        !below is true because normal_dir(3) = 0
                        tmp1 = Vprim(i_bnd,1)*tang_dir(1)+Vprim(i_bnd,2)*tang_dir(2) !ut_mag = u_vec*t_vec, magnitude of the tangential velocity
                        u_w(i_bnd,1) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
                        u_w(i_bnd,2) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions

                      ELSE IF(wmles_rhs_wall_type == 2) THEN ! no-slip
                        !no-slip condition for the convective flux terms on the wall
                        u_w(i_bnd,:) = 0.0_pr
                      END IF

                   END DO
                END DO
             END DO
             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 ) THEN ! top wall 
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                      IF(wmles_rhs_wall_type == 1) THEN ! no-penetration
                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) =  tang_dir(2)
                        normal_dir(2) = -tang_dir(1)

                        !u_w is the wall parallel velocity for the no-penetration condition
                        !below is true because normal_dir(3) = 0
                        tmp1 = Vprim(i_bnd,1)*tang_dir(1)+Vprim(i_bnd,2)*tang_dir(2) !ut_mag = u_vec*t_vec, magnitude of the tangential velocity
                        u_w(i_bnd,1) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
                        u_w(i_bnd,2) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions

                      ELSE IF(wmles_rhs_wall_type == 2) THEN ! no-slip
                        !no-slip condition for the convective flux terms on the wall
                        u_w(i_bnd,:) = 0.0_pr
                      END IF

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO


    p(:) = Vprim(:,dim+Nspec+1) !pressure
    F(:,:) = 0.0_pr
    !Calculate the inviscid flux terms (more precisely the convective terms, not including the pressure) and make it updated for the no-penetration (or no-slip) condition on the wall
    DO j = 1, dim
      jshift=ne*(j-1)
      F(:,n_den+jshift) = F(:,n_den+jshift) + u_integrated(:,n_den)*(Vprim(:,j) - u_w(:,j)) ! rho*u_j
      DO i = 1, dim
        F(:,n_mom(i)+jshift) = F(:,n_mom(i)+jshift) + u_integrated(:,n_mom(i))*(Vprim(:,j) - u_w(:,j)) ! rho*u_i*u_j
      END DO
      !F(:,n_mom(j)+jshift) = F(:,n_mom(j)+jshift) + F_compress * p(:) ! rho*u_i^2+p
      F(:,n_eng+jshift) = F(:,n_eng+jshift) + ( u_integrated(:,n_eng) + F_compress * p(:) )*(Vprim(:,j) - u_w(:,j)) ! (rho*e+p)*u_j
    END DO

    !UPDATE the source terms derived from the cylindrical system
    int_rhs(:) = 0.0_pr
    IF(cylindrical_pde) THEN
      shift = (n_den-1)*ng   
      int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + u_integrated(:,n_den)*(Vprim(:,2) - u_w(:,2)) !rho*u_r
      shift = (n_mom(1)-1)*ng   
      int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + u_integrated(:,n_mom(1))*(Vprim(:,2) - u_w(:,2)) !rho*u_x*u_r
      shift = (n_mom(2)-1)*ng   
      int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + (u_integrated(:,n_mom(2))*(Vprim(:,2) - u_w(:,2)) - u_integrated(:,n_mom(3))*(Vprim(:,3) - u_w(:,3))) !(rho*u_r*u_r - rho*u_th*u_th)
      shift = (n_mom(3)-1)*ng   
      int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + 2.0_pr*u_integrated(:,n_mom(3))*(Vprim(:,2) - u_w(:,2)) !2*rho*u_th*u_r
      shift = (n_eng-1)*ng   
      int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + ( u_integrated(:,n_eng) + F_compress * p(:) )*(Vprim(:,2) - u_w(:,2)) !(rho*e+p)*u_r
    END IF




    !UPDATE the viscous terms 
    !!!****** NOTE that all viscous terms need to be updated because mu_w from the RANS wall model should be used rather that props obtained from equation_compressible based on the incorrect wall temperature  ******!!!
    !!!****** The incorrect wall temperature is only used to impose gradT_w, not used to evaluate wall props ******!!!

    props(:,1)=mu_in(Nspec)  !mu_Nspec = Re^(-1)
    props(:,2)=kk_in(Nspec)  !kk_Nspec = Re^(-1)*Pra^(-1)*gamma/(gamma-1)
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
      !CALL print_extrema(v(:,dim+1),nwlt,'temperature check in RHS')
      props(:,1) = props(:,1) * calc_nondim_sutherland_visc( Vprim(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
      props(:,2) = props(:,2) * calc_nondim_sutherland_visc( Vprim(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
      !CALL print_extrema(props(:,1),nwlt,'sutherland visc check in RHS')
    END IF 
    IF(.NOT. cylindrical_pde) THEN 
       CALL Sij_velgrad( gradVprim(1:dim,:,1:dim), ng, S0_ij, Smod, .TRUE.)       ! zero-trace strain-rate       
       gradT(1:ng, 1:dim)   = gradVprim(dim+1,:,1:dim)
    ELSE
       CALL Sij_velgrad_cylindrical( Vprim(:,1:dim), gradVprim(1:dim,:,1:dim), ng, S0_ij, Smod, .TRUE.)       ! zero-trace strain-rate       
       gradT(1:ng, 1:dim)   = grad_cylindrical(gradVprim(dim+1,:,1:dim),ng) 
    END IF
    !p(:) = gradVprim(1,:,1) !reuse of a variable
    !DO i = 2, dim
    !   p(:) = p(:) + gradVprim(i,:,i) !du_i/dx_i
    !END DO

    ! mapping from (i,j) to 1:3*(3+1)/2
    k = dim
    DO i = 1, dim
       ij2k(i,i) = i 
       DO j = i+1, dim
          k = k+1
          ij2k(i,j) = k
          ij2k(j,i) = k
       END DO
    END DO

    !--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN     ! bottom wall 

               DO j = 1, dim
                  jshift=ne*(j-1)
                  DO i = 1, dim
                     F(iloc(1:nloc),n_mom(i)+jshift) = F(iloc(1:nloc),n_mom(i)+jshift) &  !rho*u_i*u_j - tau_ij
                     - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j)) &
                     + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j))
                  END DO
                  DO i = 1, dim
                     F(iloc(1:nloc),n_eng+jshift) =  F(iloc(1:nloc),n_eng+jshift) &  !(e+p)*u_j - u_i*2*mu*S_ij/Re 
                     - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j))*Vprim(iloc(1:nloc),i) &
                     + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j))*u_w(iloc(1:nloc),i)  
                  END DO
                  F(iloc(1:nloc),n_eng+jshift) =  F(iloc(1:nloc),n_eng+jshift) &  !q_j
                     - F_compress * ( props(iloc(1:nloc),2)           + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),j) &
                     + F_compress * ( mu_w(iloc(1:nloc))*kk_in(Nspec) + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),j) 
               END DO
               IF(cylindrical_pde) THEN
                 !source terms derived from the cylindrical system
                 shift = (n_mom(1)-1)*ng   
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !+ tau_ij(:,4) !tau_12
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),4) &
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),4)
                 shift = (n_mom(2)-1)*ng   
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !+ (tau_ij(:,2) - tau_ij(:,3)) !(tau_22 - tau_33)
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*(S0_ij(iloc(1:nloc),2) - S0_ij(iloc(1:nloc),3)) &
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*(S0_ij(iloc(1:nloc),2) - S0_ij(iloc(1:nloc),3))
                 shift = (n_mom(3)-1)*ng   
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !+ 2.0_pr*tau_ij(:,6) !2*tau_23
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),6)*2.0_pr &
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),6)*2.0_pr
                 shift = (n_eng-1)*ng   
                 DO i = 1, dim
                   int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) &  !2*mu*S_i2 * u_i
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc), ij2k(i,2))*Vprim(iloc(1:nloc),i) & 
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc), ij2k(i,2))*u_w(iloc(1:nloc),i)
                 END DO
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !-q_2
                   - F_compress * ( props(iloc(1:nloc),2)           + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),2) &
                   + F_compress * ( mu_w(iloc(1:nloc))*kk_in(Nspec) + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),2)  
               END IF

             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 ) THEN ! top wall 

               DO j = 1, dim
                  jshift=ne*(j-1)
                  DO i = 1, dim
                     F(iloc(1:nloc),n_mom(i)+jshift) = F(iloc(1:nloc),n_mom(i)+jshift) &  !rho*u_i*u_j - tau_ij
                     - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j)) &
                     + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j))
                  END DO
                  DO i = 1, dim
                     F(iloc(1:nloc),n_eng+jshift) =  F(iloc(1:nloc),n_eng+jshift) &  !(e+p)*u_j - u_i*2*mu*S_ij/Re 
                     - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j))*Vprim(iloc(1:nloc),i) &
                     + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),ij2k(i,j))*u_w(iloc(1:nloc),i)  
                  END DO
                  F(iloc(1:nloc),n_eng+jshift) =  F(iloc(1:nloc),n_eng+jshift) &  !q_j
                     - F_compress * ( props(iloc(1:nloc),2)           + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),j) &
                     + F_compress * ( mu_w(iloc(1:nloc))*kk_in(Nspec) + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),j) 
               END DO
               IF(cylindrical_pde) THEN
                 !source terms derived from the cylindrical system
                 shift = (n_mom(1)-1)*ng   
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !+ tau_ij(:,4) !tau_12
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),4) &
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),4)
                 shift = (n_mom(2)-1)*ng   
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !+ (tau_ij(:,2) - tau_ij(:,3)) !(tau_22 - tau_33)
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*(S0_ij(iloc(1:nloc),2) - S0_ij(iloc(1:nloc),3)) &
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*(S0_ij(iloc(1:nloc),2) - S0_ij(iloc(1:nloc),3))
                 shift = (n_mom(3)-1)*ng   
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !+ 2.0_pr*tau_ij(:,6) !2*tau_23
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),6)*2.0_pr &
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc),6)*2.0_pr
                 shift = (n_eng-1)*ng   
                 DO i = 1, dim
                   int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) &  !2*mu*S_i2 * u_i
                   - 2.0_pr*( props(iloc(1:nloc),1)           + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc), ij2k(i,2))*Vprim(iloc(1:nloc),i) & 
                   + 2.0_pr*( mu_w(iloc(1:nloc))*mu_in(Nspec) + mu_turb(iloc(1:nloc)) )*S0_ij(iloc(1:nloc), ij2k(i,2))*u_w(iloc(1:nloc),i)
                 END DO
                 int_rhs(shift+iloc(1:nloc)) = int_rhs(shift+iloc(1:nloc)) & !-q_2
                   - F_compress * ( props(iloc(1:nloc),2)           + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),2) &
                   + F_compress * ( mu_w(iloc(1:nloc))*kk_in(Nspec) + kk_turb(iloc(1:nloc)) )*gradT(iloc(1:nloc),2)  
               END IF

             END IF
          END IF
       END IF
    END DO

    !!$tmp1 = 0.0_pr
    !!$!--Go through all Boundary points that are specified
    !!$i_p_face(0) = 1
    !!$DO i=1,dim
    !!$   i_p_face(i) = i_p_face(i-1)*3
    !!$END DO
    !!$DO face_type = 0, 3**dim - 1
    !!$   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !!$   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !!$      CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
    !!$      IF(nloc > 0 ) THEN 
    !!$         IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN     ! bottom wall 
    !!$           !do nothing
    !!$         ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 ) THEN ! top wall 
    !!$           !do nothing
    !!$         ELSE
    !!$           tmp1 = tmp1 + SUM(F(iloc(1:nloc),:))
    !!$         END IF
    !!$      END IF
    !!$   ELSE IF( ALL(face(1:dim) == 0) ) THEN
    !!$      CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
    !!$      IF(nloc > 0 ) THEN 
    !!$           tmp1 = tmp1 + SUM(F(iloc(1:nloc),:))
    !!$      END IF
    !!$   END IF
    !!$END DO

    !!$!before update, F(:,:) should be zero away from the wall
    !!$CALL parallel_global_sum(REAL=tmp1)
    !!$IF(par_rank .EQ. 0) print *, 'sum of F on away-wall points', tmp1



    IF(cylindrical_pde) THEN
      !(source terms)/r
      DO i = 1, dim+1+Nspec
         shift=(i-1)*ng
         int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)/u(1:ng,n_map(2))
      END DO
      !UPDATE wmles_rhs with modified source terms for the no-penetration (or no-slip) condition on the wall
      wmles_rhs(:) = wmles_rhs(:) + int_rhs(:)
    END IF

    !UPDATE left-hand-side fluxes (i.e. Flux from compressible_rhs) with the new convective fluxes on the wall and cancel out the stress work terms u_i*tau_ij on the wall
    F(:,:) = Flux(:,:) - F(:,:)

    tempintd=ne*dim
    CALL c_diff_fast(F(:,1:tempintd ), dF(1:tempintd,:,:), d2F(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  ! dF/dx_j

    IF(.NOT. cylindrical_pde) THEN

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          wmles_rhs(shift+1:shift+ng) = wmles_rhs(shift+1:shift+ng) - dF(jshift+i,1:ng,j) 
       END DO
    END DO

    ELSE ! cylindrical_pde

    DO j = 1, 2
       jshift=ne*(j-1)
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          wmles_rhs(shift+1:shift+ng) = wmles_rhs(shift+1:shift+ng) - dF(i+jshift,:,j)  ! -dF_ij/dx_j
       END DO
    END DO
    DO i = 1, dim+1+Nspec
       shift=(i-1)*ng
       wmles_rhs(shift+1:shift+ng) = wmles_rhs(shift+1:shift+ng) - dF(i+ne*2,:,3)/u(:,n_map(2))  ! -dF_i3/d(th)/r
    END DO

    END IF ! cylindrical_pde

  END SUBROUTINE wmles_comp_rhs


  SUBROUTINE wmles_comp_Drhs(wmles_Drhs, u_p, u_prev, meth )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: wmles_Drhs

    CALL error('wmles_comp_Drhs is not ready')
  END SUBROUTINE wmles_comp_Drhs

  SUBROUTINE wmles_comp_Drhs_diag(wmles_diag, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: wmles_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

    CALL error('wmles_comp_Drhs_diag is not ready')
  END SUBROUTINE wmles_comp_Drhs_diag

  SUBROUTINE share_wall_values_func_in(func, func_1d, n_max, n_func, flag_in)
    IMPLICIT NONE
    INTEGER :: n_max, n_func
    REAL(pr), DIMENSION(n_max,n_func,par_size), INTENT(IN) :: func
    REAL(pr), ALLOCATABLE, DIMENSION(:) :: func_1d
    INTEGER, INTENT(IN), OPTIONAL :: flag_in
    INTEGER :: n_tot, i, shift, flag_local

    REAL(pr), ALLOCATABLE, DIMENSION(:) :: func_1d_tmp

    flag_local = 0
    IF(PRESENT(flag_in)) flag_local = flag_in

    IF(.NOT. ALLOCATED(nn_bnd)) THEN
      IF(par_rank .EQ. 0) PRINT *, 'ERROR: nn_bnd is not allocated. Stop...'
      CALL parallel_finalize
      STOP
    END IF

    !reorganize func to put together infomation of all wall points, excluding trivial info from proc w/o wall points
    n_tot = SUM(nn_bnd(1:par_size))
    IF(ALLOCATED(func_1d)) DEALLOCATE(func_1d)
    ALLOCATE( func_1d(n_tot*n_func) )
    func_1d = 0.0_pr

    IF(nn_bnd(par_rank+1) /= 0) THEN
       DO i = 1, nn_bnd(par_rank+1)
          IF (par_rank == 0) THEN
            shift = (i-1)*n_func
          ELSE
            shift = (SUM(nn_bnd(1:par_rank))+i-1)*n_func
          END IF
          func_1d(shift+1:shift+n_func)=func(i,1:n_func,par_rank+1)
       END DO
    END IF

#ifdef COMM_ONE2ONE_WMLES
    ! share func1_1d among processors using one2one MPI functions
    !CALL one2one_func_1d(func_1d,n_tot,n_func)

    IF(ALLOCATED(func_1d_tmp)) DEALLOCATE(func_1d_tmp)
    ALLOCATE( func_1d_tmp(n_tot*n_func) )
    func_1d_tmp = func_1d
    CALL one2one_func_1d(func_1d_real=func_1d_tmp,n_tot=n_tot,n_func=n_func,flag=flag_local)

    CALL parallel_vector_sum( REAL=func_1d(:), LENGTH=n_tot*n_func)
    IF(par_rank .EQ. 0) PRINT *, 'MAXVAL(ABS(func_1d_tmp-func_1d))', MAXVAL(ABS(func_1d_tmp-func_1d))
#else
    CALL parallel_vector_sum( REAL=func_1d(:), LENGTH=n_tot*n_func)
#endif
  END SUBROUTINE share_wall_values_func_in

  SUBROUTINE share_wall_values_func_out(func, func_1d, n_tot, n_func, flag_in)
    IMPLICIT NONE
    INTEGER :: n_tot, n_func
    REAL(pr), DIMENSION(n_tot*n_func) :: func_1d
    REAL(pr), ALLOCATABLE, DIMENSION(:,:,:) :: func
    INTEGER, INTENT(IN), OPTIONAL :: flag_in
    INTEGER :: n_max, i, shift, par, flag_local

    REAL(pr), ALLOCATABLE, DIMENSION(:) :: func_1d_tmp

    flag_local = 0
    IF(PRESENT(flag_in)) flag_local = flag_in

    IF(.NOT. ALLOCATED(nn_bnd)) THEN
      IF(par_rank .EQ. 0) PRINT *, 'ERROR: nn_bnd is not allocated. Stop...'
      CALL parallel_finalize
      STOP
    END IF

#ifdef COMM_ONE2ONE_WMLES
    ! share func1_1d among processors using one2one MPI functions
    !CALL one2one_func_1d(func_1d,n_tot,n_func)

    IF(ALLOCATED(func_1d_tmp)) DEALLOCATE(func_1d_tmp)
    ALLOCATE( func_1d_tmp(n_tot*n_func) )
    func_1d_tmp = func_1d
    CALL one2one_func_1d(func_1d_real=func_1d_tmp,n_tot=n_tot,n_func=n_func,flag=flag_local)

    CALL parallel_vector_sum( REAL=func_1d(:), LENGTH=n_tot*n_func)
    IF(par_rank .EQ. 0) PRINT *, 'MAXVAL(ABS(func_1d_tmp-func_1d))', MAXVAL(ABS(func_1d_tmp-func_1d))
#else
    CALL parallel_vector_sum( REAL=func_1d(:), LENGTH=n_tot*n_func)
#endif

    !reorganize func to put together infomation of all wall points, excluding trivial info from proc w/o wall points
    n_max = MAXVAL(nn_bnd(1:par_size))
    IF(ALLOCATED(func)) DEALLOCATE(func)
    ALLOCATE( func(n_max,n_func,par_size) )
    func = 0.0_pr

    DO par = 1,par_size
       IF (nn_bnd(par) /= 0) THEN
          DO i = 1, nn_bnd(par)
             IF (par ==1) THEN
               shift = (i-1)*n_func
             ELSE
               shift = (SUM(nn_bnd(1:par-1))+i-1)*n_func
             END IF
             func(i,1:n_func,par) = func_1d(shift+1:shift+n_func)
          END DO
       END IF
    END DO
  END SUBROUTINE share_wall_values_func_out

  SUBROUTINE share_wall_values_dfunc_out(dfunc, dfunc_1d, n_tot, n_func, flag_in)
    IMPLICIT NONE
    INTEGER :: n_tot, n_func
    REAL(pr), DIMENSION(n_tot*n_func*dim) :: dfunc_1d
    REAL(pr), ALLOCATABLE, DIMENSION(:,:,:,:) :: dfunc
    INTEGER, INTENT(IN), OPTIONAL :: flag_in
    INTEGER :: n_max, i, idim, shift, par, flag_local

    REAL(pr), ALLOCATABLE, DIMENSION(:) :: func_1d_tmp

    flag_local = 0
    IF(PRESENT(flag_in)) flag_local = flag_in

    IF(.NOT. ALLOCATED(nn_bnd)) THEN
      IF(par_rank .EQ. 0) PRINT *, 'ERROR: nn_bnd is not allocated. Stop...'
      CALL parallel_finalize
      STOP
    END IF

#ifdef COMM_ONE2ONE_WMLES
    ! share func1_1d among processors using one2one MPI functions
    !CALL one2one_func_1d(dfunc_1d,n_tot,n_func*dim)

    IF(ALLOCATED(func_1d_tmp)) DEALLOCATE(func_1d_tmp)
    ALLOCATE( func_1d_tmp(n_tot*n_func*dim) )
    func_1d_tmp = dfunc_1d
    CALL one2one_func_1d(func_1d_real=func_1d_tmp,n_tot=n_tot,n_func=n_func*dim,flag=flag_local)

    CALL parallel_vector_sum( REAL=dfunc_1d(:), LENGTH=n_tot*n_func*dim)
    IF(par_rank .EQ. 0) PRINT *, 'MAXVAL(ABS(dfunc_1d_tmp-dfunc_1d))', MAXVAL(ABS(func_1d_tmp-dfunc_1d))
#else
    CALL parallel_vector_sum( REAL=dfunc_1d(:), LENGTH=n_tot*n_func*dim)
#endif


    !reorganize dfunc to put together infomation of all wall points, excluding trivial info from proc w/o wall points
    n_max = MAXVAL(nn_bnd(1:par_size))
    IF(ALLOCATED(dfunc)) DEALLOCATE(dfunc)
    ALLOCATE( dfunc(n_max,n_func,dim,par_size) )
    dfunc = 0.0_pr

    DO par = 1,par_size
       IF (nn_bnd(par) /= 0) THEN
          DO i = 1, nn_bnd(par)
             IF (par ==1) THEN
               shift = (i-1)*n_func*dim
             ELSE
               shift = (SUM(nn_bnd(1:par-1))+i-1)*n_func*dim
             END IF
             DO idim = 1,dim
               dfunc(i,1:n_func,idim,par) = dfunc_1d(shift+(idim-1)*n_func+1:shift+(idim-1)*n_func+n_func)
             END DO
          END DO
       END IF
    END DO
  END SUBROUTINE share_wall_values_dfunc_out

  SUBROUTINE share_wall_values_ifunc_io(func, n_max, n_func, flag_in)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_max, n_func
    INTEGER, DIMENSION(n_max,n_func,par_size), INTENT(INOUT) :: func
    INTEGER, ALLOCATABLE, DIMENSION(:) :: func_1d
    INTEGER, INTENT(IN), OPTIONAL :: flag_in
    INTEGER :: n_tot, i, shift, par, flag_local
    REAL(pr) :: tmp1, tmp2

    INTEGER, ALLOCATABLE, DIMENSION(:) :: func_1d_tmp

    flag_local = 0
    IF(PRESENT(flag_in)) flag_local = flag_in

    IF(.NOT. ALLOCATED(nn_bnd)) THEN
      IF(par_rank .EQ. 0) PRINT *, 'ERROR: nn_bnd is not allocated. Stop...'
      CALL parallel_finalize
      STOP
    END IF

    !reorganize func to put together infomation of all wall points, excluding trivial info from proc w/o wall points
    n_tot = SUM(nn_bnd(1:par_size))
    IF(ALLOCATED(func_1d)) DEALLOCATE(func_1d)
    ALLOCATE( func_1d(n_tot*n_func) )
    func_1d = 0

    IF(nn_bnd(par_rank+1) /= 0) THEN
       DO i = 1, nn_bnd(par_rank+1)
          IF (par_rank == 0) THEN
            shift = (i-1)*n_func
          ELSE
            shift = (SUM(nn_bnd(1:par_rank))+i-1)*n_func
          END IF
          func_1d(shift+1:shift+n_func)=func(i,1:n_func,par_rank+1)
       END DO
    END IF

#ifdef COMM_ONE2ONE_WMLES
    ! share func1_1d among processors using one2one MPI functions
    !CALL one2one_ifunc_1d(func_1d,n_tot,n_func)

    IF(ALLOCATED(func_1d_tmp)) DEALLOCATE(func_1d_tmp)
    ALLOCATE( func_1d_tmp(n_tot*n_func) )
    func_1d_tmp = func_1d
    CALL one2one_func_1d(func_1d_int=func_1d_tmp,n_tot=n_tot,n_func=n_func,flag=flag_local)

    CALL parallel_vector_sum( INTEGER=func_1d(:), LENGTH=n_tot*n_func)
    IF(par_rank .EQ. 0) PRINT *, 'MAXVAL(ABS(ifunc_1d_tmp-ifunc_1d))', MAXVAL(ABS(func_1d_tmp-func_1d))
#else
    CALL parallel_vector_sum( INTEGER=func_1d(:), LENGTH=n_tot*n_func)
#endif


    DO par = 1,par_size
       IF (nn_bnd(par) /= 0) THEN
          DO i = 1, nn_bnd(par)
             IF (par ==1) THEN
               shift = (i-1)*n_func
             ELSE
               shift = (SUM(nn_bnd(1:par-1))+i-1)*n_func
             END IF
             func(i,1:n_func,par) = func_1d(shift+1:shift+n_func)
          END DO
       END IF
    END DO
 
  END SUBROUTINE share_wall_values_ifunc_io

#ifdef COMM_ONE2ONE_WMLES
  SUBROUTINE one2one_func_1d(func_1d_real, func_1d_int, n_tot, n_func, flag)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: n_tot, n_func
      INTEGER, INTENT(IN), OPTIONAL :: flag
      REAL(pr), DIMENSION(n_tot*n_func), INTENT(INOUT), OPTIONAL :: func_1d_real
      INTEGER, DIMENSION(n_tot*n_func), INTENT(INOUT), OPTIONAL :: func_1d_int
      INTEGER :: i, shift, shift1, par, n_max, flag_local

      INTEGER, ALLOCATABLE :: nn_bnd_local(:)
   
      REAL(pr), ALLOCATABLE :: &         
           valuewall_real_to_send(:),                  & ! values of wall nodes (size_node_to_send*nfunc)
           valuewall_real_to_recv(:)

      INTEGER, ALLOCATABLE :: &         
           valuewall_int_to_send(:),                  & ! values of wall nodes (size_node_to_send*nfunc)
           valuewall_int_to_recv(:)
  
      INTEGER :: ierror, proc, k, kk, starti, startkk, &
           size_node_to_recv, size_node_to_send, &
           pbs(0:par_size-1), pbr(0:par_size-1), &
           sdispl(0:par_size-1), rdispl(0:par_size-1)                 ! send/recv displacements
      INTEGER :: sreq(par_size), &
           rreq(par_size), &                      ! MPI_Request
           sstat(MPI_STATUS_SIZE,par_size), &
           rstat(MPI_STATUS_SIZE,par_size), &     ! MPI_Status
           scount, rcount

      flag_local = 0
      IF(PRESENT(flag)) flag_local = flag

      IF(.NOT. ALLOCATED(nn_bnd_local)) ALLOCATE(nn_bnd_local(par_size)) 
      nn_bnd_local(:) = 0
      IF(flag_local == 0) THEN ! wall points original distribution on each processor
        pbr(0:par_size-1) = procwall_to_recv(0:par_size-1)
        pbs(0:par_size-1) = procwall_to_send(0:par_size-1)
        nn_bnd_local(:)   = nn_bnd(:)
      ELSE IF(flag_local == 1) THEN ! cls points distribution on each processor
        pbr(0:par_size-1) = proccls_to_recv(0:par_size-1)
        pbs(0:par_size-1) = proccls_to_send(0:par_size-1)
        nn_bnd_local(:)   = nn_cls(:)
      ELSE IF(flag_local == 2) THEN ! wall points almost even distribution on each processor
        pbr(0:par_size-1) = procwallnew_to_recv(0:par_size-1)
        pbs(0:par_size-1) = procwallnew_to_send(0:par_size-1)
        nn_bnd_local(:)   = nn_bnd_new(:)
      END IF
      size_node_to_recv = SUM( pbr(0:par_size-1) )
      size_node_to_send = SUM( pbs(0:par_size-1) )

      IF(PRESENT(func_1d_real)) THEN
        IF(ALLOCATED(valuewall_real_to_recv)) DEALLOCATE (valuewall_real_to_recv)
        IF(ALLOCATED(valuewall_real_to_send)) DEALLOCATE (valuewall_real_to_send)
        ALLOCATE(valuewall_real_to_recv(size_node_to_recv*n_func))
        ALLOCATE(valuewall_real_to_send(size_node_to_send*n_func))
      ELSE IF(PRESENT(func_1d_int)) THEN
        IF(ALLOCATED(valuewall_int_to_recv)) DEALLOCATE (valuewall_int_to_recv)
        IF(ALLOCATED(valuewall_int_to_send)) DEALLOCATE (valuewall_int_to_send)
        ALLOCATE(valuewall_int_to_recv(size_node_to_recv*n_func))
        ALLOCATE(valuewall_int_to_send(size_node_to_send*n_func))
      END IF
  
      startkk = 1
      DO proc=0, par_size-1
         kk = startkk
         DO i=1, pbs(proc)
  
            IF (par_rank == 0) THEN
              shift = (i-1)*n_func
            ELSE
              shift = (SUM(nn_bnd_local(1:par_rank))+i-1)*n_func
            END IF
            DO k=1,n_func
               IF(PRESENT(func_1d_real)) THEN
                 valuewall_real_to_send(kk) = func_1d_real(shift+k) !values to send by the current proc to each other proc in a 1D array
               ELSE IF(PRESENT(func_1d_int)) THEN
                 valuewall_int_to_send(kk) = func_1d_int(shift+k) !values to send by the current proc to each other proc in a 1D array
               END IF
               kk = kk + 1
            END DO
         END DO
         startkk = startkk + pbs(proc)*n_func
      END DO
  
      !get values to receive by the current proc from each other proc in a 1D array
      pbs = pbs*n_func
      pbr = pbr*n_func
      sdispl(0) = 0
      rdispl(0) = 0
      DO proc=1, par_size-1
         sdispl(proc) = sdispl(proc-1) + pbr(proc-1)
         rdispl(proc) = rdispl(proc-1) + pbs(proc-1)
      END DO
  
      scount = 0
      rcount = 0
  
      DO proc=0, par_size-1
         IF ( pbr(proc).NE.0 ) THEN
            rcount = rcount + 1
            IF(PRESENT(func_1d_real)) THEN
              CALL MPI_IRECV( valuewall_real_to_recv(sdispl(proc)+1), pbr(proc), MPI_DOUBLE_PRECISION, &
                   proc, proc, MPI_COMM_WORLD, rreq(rcount), ierror ) !source, tag, etc.
            ELSE IF(PRESENT(func_1d_int)) THEN
              CALL MPI_IRECV( valuewall_int_to_recv(sdispl(proc)+1), pbr(proc), MPI_INTEGER, &
                   proc, proc, MPI_COMM_WORLD, rreq(rcount), ierror ) !source, tag, etc.
            END IF
         END IF
      END DO
      DO proc=0, par_size-1
         IF ( pbs(proc).NE.0 ) THEN
            scount = scount + 1
            IF(PRESENT(func_1d_real)) THEN
              CALL MPI_ISEND( valuewall_real_to_send(rdispl(proc)+1), pbs(proc), MPI_DOUBLE_PRECISION, &
                   proc, par_rank, MPI_COMM_WORLD, sreq(scount), ierror ) !dest, tag, etc.
            ELSE IF(PRESENT(func_1d_int)) THEN
              CALL MPI_ISEND( valuewall_int_to_send(rdispl(proc)+1), pbs(proc), MPI_INTEGER, &
                   proc, par_rank, MPI_COMM_WORLD, sreq(scount), ierror ) !dest, tag, etc.
            END IF
         END IF
      END DO
  
      CALL MPI_WAITALL( scount, sreq, sstat, ierror)
      CALL MPI_WAITALL( rcount, rreq, rstat, ierror)
  
      !get full func_1d 
      DO proc=0, par_rank-1
        shift = sdispl(proc)
        IF(PRESENT(func_1d_real)) THEN
          func_1d_real(shift+1:shift+pbr(proc)) = valuewall_real_to_recv(shift+1:shift+pbr(proc))
        ELSE IF(PRESENT(func_1d_int)) THEN
          func_1d_int(shift+1:shift+pbr(proc)) = valuewall_int_to_recv(shift+1:shift+pbr(proc))
        END IF
      END DO
      DO proc=par_rank+1,par_size-1
        shift = sdispl(proc)
        shift1= shift +nn_bnd_local(par_rank+1)*n_func
        IF(PRESENT(func_1d_real)) THEN
          func_1d_real(shift1+1:shift1+pbr(proc)) = valuewall_real_to_recv(shift+1:shift+pbr(proc))
        ELSE IF(PRESENT(func_1d_int)) THEN
          func_1d_int(shift1+1:shift1+pbr(proc)) = valuewall_int_to_recv(shift+1:shift+pbr(proc))
        END IF
      END DO
  END SUBROUTINE one2one_func_1d

  !SUBROUTINE one2one_ifunc_1d(func_1d, n_tot, n_func)
  !    IMPLICIT NONE
  !    INTEGER, INTENT(IN) :: n_tot, n_func
  !    INTEGER, DIMENSION(n_tot*n_func), INTENT(INOUT) :: func_1d
  !    INTEGER :: i, shift, shift1, par, n_max
  ! 
  !    INTEGER, ALLOCATABLE :: &         
  !         valuewall_to_send(:),                  & ! values of wall nodes (size_node_to_send*nfunc)
  !         valuewall_to_recv(:)
  !
  !    INTEGER :: ierror, proc, k, kk, starti, startkk, &
  !         size_node_to_recv, size_node_to_send, &
  !         pbs(0:par_size-1), pbr(0:par_size-1), &
  !         sdispl(0:par_size-1), rdispl(0:par_size-1)                 ! send/recv displacements
  !    INTEGER :: sreq(par_size), &
  !         rreq(par_size), &                      ! MPI_Request
  !         sstat(MPI_STATUS_SIZE,par_size), &
  !         rstat(MPI_STATUS_SIZE,par_size), &     ! MPI_Status
  !         scount, rcount
  !
  !    pbr(0:par_size-1) = procwall_to_recv(0:par_size-1)
  !    pbs(0:par_size-1) = procwall_to_send(0:par_size-1)
  !    size_node_to_recv = SUM( pbr(0:par_size-1) )
  !    size_node_to_send = SUM( pbs(0:par_size-1) )
  !
  !    IF(ALLOCATED(valuewall_to_recv)) DEALLOCATE (valuewall_to_recv)
  !    IF(ALLOCATED(valuewall_to_send)) DEALLOCATE (valuewall_to_send)
  !    ALLOCATE(valuewall_to_recv(size_node_to_recv*n_func))
  !    ALLOCATE(valuewall_to_send(size_node_to_send*n_func))
  !
  !    startkk = 1
  !    DO proc=0, par_size-1
  !       kk = startkk
  !       DO i=1, pbs(proc)
  !
  !          IF (par_rank == 0) THEN
  !            shift = (i-1)*n_func
  !          ELSE
  !            shift = (SUM(nn_bnd(1:par_rank))+i-1)*n_func
  !          END IF
  !          DO k=1,n_func
  !             valuewall_to_send(kk) = func_1d(shift+k) !values to send by the current proc to each other proc in a 1D array
  !             kk = kk + 1
  !          END DO
  !       END DO
  !       startkk = startkk + pbs(proc)*n_func
  !    END DO
  !
  !    !get values to receive by the current proc from each other proc in a 1D array
  !    pbs = pbs*n_func
  !    pbr = pbr*n_func
  !    sdispl(0) = 0
  !    rdispl(0) = 0
  !    DO proc=1, par_size-1
  !       sdispl(proc) = sdispl(proc-1) + pbr(proc-1)
  !       rdispl(proc) = rdispl(proc-1) + pbs(proc-1)
  !    END DO
  !
  !    scount = 0
  !    rcount = 0
  !
  !    DO proc=0, par_size-1
  !       IF ( pbr(proc).NE.0 ) THEN
  !          rcount = rcount + 1
  !          CALL MPI_IRECV( valuewall_to_recv(sdispl(proc)+1), pbr(proc), MPI_INTEGER, &
  !               proc, proc, MPI_COMM_WORLD, rreq(rcount), ierror ) !source, tag, etc.
  !       END IF
  !    END DO
  !    DO proc=0, par_size-1
  !       IF ( pbs(proc).NE.0 ) THEN
  !          scount = scount + 1
  !          CALL MPI_ISEND( valuewall_to_send(rdispl(proc)+1), pbs(proc), MPI_INTEGER, &
  !               proc, par_rank, MPI_COMM_WORLD, sreq(scount), ierror ) !dest, tag, etc.
  !       END IF
  !    END DO
  !
  !    CALL MPI_WAITALL( scount, sreq, sstat, ierror)
  !    CALL MPI_WAITALL( rcount, rreq, rstat, ierror)
  !
  !    !get full func_1d 
  !    DO proc=0, par_rank-1
  !      shift = sdispl(proc)
  !      func_1d(shift+1:shift+pbr(proc)) = valuewall_to_recv(shift+1:shift+pbr(proc))
  !    END DO
  !    DO proc=par_rank+1,par_size-1
  !      shift = sdispl(proc)
  !      shift1= shift +nn_bnd(par_rank+1)*n_func
  !      func_1d(shift1+1:shift1+pbr(proc)) = valuewall_to_recv(shift+1:shift+pbr(proc))
  !    END DO
  !END SUBROUTINE one2one_ifunc_1d
#endif
END MODULE wmles_compressible_cyl
