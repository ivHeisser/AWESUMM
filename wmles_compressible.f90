MODULE wmles_compressible
  USE precision
  USE wlt_vars
  USE pde
  USE field
  USE sizes
  USE parallel
  USE SGS_util ! sgsmodel, sgsmodel_max
  USE equations_compressible
  USE wall_model_ODEs
  USE share_kry
  USE curvilinear 
  USE curvilinear_mesh 
  USE error_handling
  
  IMPLICIT NONE

  LOGICAL  :: user_WMLES
  REAL(pr) :: el_hgt   ! height of the exchange layer
  REAL(pr) :: l_Re_tau ! length scale of the wall-point Re_tau (n_var_yPlus) for a specific case, usually the BL thickness
  INTEGER, DIMENSION(2,3) :: wmles_surfaces

  REAL(pr), ALLOCATABLE, DIMENSION(:), PRIVATE :: gradT_w, mu_w, rho_w
  REAL(pr), ALLOCATABLE, DIMENSION(:,:), PRIVATE :: tau_w_vec

  PUBLIC :: &
          wmles_read_input, &
          wmles_compressible_setup_pde, &
          wmles_compressible_finalize_setup_pde, &
          wmles_compressible_additional_vars, &
          wmles_comp_pre_process, &
          wmles_comp_rhs, &
          wmles_comp_Drhs, &
          wmles_comp_Drhs_diag

  PRIVATE :: tau_w_to_u_w

CONTAINS

  SUBROUTINE wmles_read_input()
    IMPLICIT NONE
    INTEGER, DIMENSION(2*dim)   :: wmles_surf_input  ! Temporary storage for parsing inputting zone difftype
    INTEGER :: shift, idim

    user_WMLES = .FALSE.
    CALL input_logical ('user_WMLES',user_WMLES,'default','user_WMLES: if T activates wall-modeled LES method')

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

       CALL wall_model_read_input()

    END IF

    saveCfyPlus = .FALSE.
    call input_logical ('saveCfyPlus',saveCfyPlus,'default','saveCfyPlus: if T adds and saves Cf and yPlus fields')
  END SUBROUTINE wmles_read_input

  SUBROUTINE  wmles_compressible_setup_pde()
    USE variable_mapping
    USE compressible_mean_vars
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
    USE compressible_mean_vars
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
    USE compressible_mean_vars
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

  SUBROUTINE wmles_comp_pre_process(mapping_function, meth)
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION(1:nwlt,1:dim)             :: x_phys
    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, i_bnd, i_cls, meth
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    REAL (pr), DIMENSION(1:dim)                    :: normal_dir, tang_dir, para_dir
    REAL (pr), DIMENSION(1:nwlt)                   :: dist_el
    REAL (pr), DIMENSION(1:dim)                    :: coord_el, du_el, u_el_local, u_el_para
    REAL (pr) :: p_el_local, T_el_local, tau_w_local

    INTEGER,   DIMENSION(1:nwlt)                   :: nan_flag
    LOGICAL   :: nan_logic
    LOGICAL, SAVE :: first_call = .TRUE.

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
    END INTERFACE

    IF(ALLOCATED(gradT_w)) DEALLOCATE(gradT_w)
    IF(ALLOCATED(mu_w)) DEALLOCATE(mu_w)
    IF(ALLOCATED(rho_w)) DEALLOCATE(rho_w)
    ALLOCATE(gradT_w(1:nwlt),mu_w(1:nwlt),rho_w(1:nwlt))

    IF(ALLOCATED(tau_w_vec)) DEALLOCATE(tau_w_vec)
    ALLOCATE(tau_w_vec(1:nwlt,1:dim))

    nan_flag = 0
    nan_logic = .FALSE.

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

    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN                !bottom wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) = - tang_dir(2)
                        normal_dir(2) =   tang_dir(1)

                        !EL point coordinates
                        coord_el(1:dim) = x_phys(i_bnd,1:dim) + el_hgt*normal_dir(1:dim)
                        DO i = 1, nwlt
                          dist_el(i) = SUM((x_phys(i,1:dim)-coord_el(1:dim))**2, DIM=1)
                        END DO
                        !closest point to the EL point
                        i_cls = MINLOC(dist_el(1:nwlt),DIM=1)

                        du_el(1:dim) = 0.0_pr
                        DO idim = 1,dim
                          du_el(1:dim) = du_el(1:dim) + gradV(1:dim,i_cls,idim)*(coord_el(idim)-x_phys(i_cls,idim))
                        END DO
                        u_el_local(1:dim) = u(i_cls,n_mom(1:dim))/u(i_cls,n_den) + du_el(1:dim)
                        p_el_local = u(i_cls,n_prs) + SUM(gradV(dim+Nspec+1,i_cls,1:dim)*(coord_el(1:dim)-x_phys(i_cls,1:dim)),DIM=1)
                        T_el_local = u(i_cls,n_temp) + SUM(gradV(dim+1,i_cls,1:dim)*(coord_el(1:dim)-x_phys(i_cls,1:dim)),DIM=1)

                        u_el_para(1:dim) = u_el_local(1:dim) - SUM(normal_dir(1:dim)*u_el_local(1:dim))*normal_dir(1:dim) ! velocity component parallel to the wall
                        para_dir(1:dim)  = u_el_para(1:dim)/SQRT(SUM(u_el_para(1:dim)**2)) ! normalized vector of the parallel velocity direction

                        CALL wall_model_eq(u_el_para, p_el_local, T_el_local, u(i_bnd, n_var_yPlus), tau_w_local, gradT_w(i_bnd), mu_w(i_bnd), rho_w(i_bnd), nan_flag(i_bnd))
                        tau_w_vec(i_bnd,1:dim) = tau_w_local*para_dir(1:dim) ! wall stress vector. Note that the sign of tau_w_local is obtained by the derivative with respect to the wall distance coordinate, not the global y coordinate
                        u(i_bnd,n_var_cf)    = 2.0_pr*SUM(tau_w_vec(i_bnd,1:dim)*tang_dir(1:dim)) ! local Cf projected on the stream-wise direction, a negative value means the flow is separated
                        u(i_bnd,n_var_yPlus) = SQRT(ABS(u(i_bnd,n_var_cf)*0.5_pr)*rho_w(i_bnd))*l_Re_tau/mu_w(i_bnd)/mu_in(Nspec) ! local Re_tau

                        IF(ransodes_debug) THEN
                        IF(nan_flag(i_bnd) == 1) THEN
                          WRITE (*, '(A, 6(1x, es15.7))') 'coord_el, coord_cls', coord_el(1:dim), x_phys(i_cls,1:dim) 
                          WRITE (*, '(A, 6(1x, es15.7))') 'u_cls, gradV_cls', u(i_cls,n_mom(1:dim))/u(i_cls,n_den), gradV(1:dim,i_cls,2)
                          WRITE (*, '(A, 6(1x, es15.7))') 'u_el, du_el', u_el_local(1:dim), du_el(1:dim) 
                        END IF
                        END IF

                   END DO
                END DO
             END DO
          ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 ) THEN            !top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) =   tang_dir(2)
                        normal_dir(2) = - tang_dir(1)

                        !EL point coordinates
                        coord_el(1:dim) = x_phys(i_bnd,1:dim) + el_hgt*normal_dir(1:dim)
                        DO i = 1, nwlt
                          dist_el(i) = SUM((x_phys(i,1:dim)-coord_el(1:dim))**2, DIM=1)
                        END DO
                        !closest point to the EL point
                        i_cls = MINLOC(dist_el(1:nwlt),DIM=1)

                        du_el(1:dim) = 0.0_pr
                        DO idim = 1,dim
                          du_el(1:dim) = du_el(1:dim) + gradV(1:dim,i_cls,idim)*(coord_el(idim)-x_phys(i_cls,idim))
                        END DO
                        u_el_local(1:dim) = u(i_cls,n_mom(1:dim))/u(i_cls,n_den) + du_el(1:dim)
                        p_el_local = u(i_cls,n_prs) + SUM(gradV(dim+Nspec+1,i_cls,1:dim)*(coord_el(1:dim)-x_phys(i_cls,1:dim)),DIM=1)
                        T_el_local = u(i_cls,n_temp) + SUM(gradV(dim+1,i_cls,1:dim)*(coord_el(1:dim)-x_phys(i_cls,1:dim)),DIM=1)
                        
                        u_el_para(1:dim) = u_el_local(1:dim) - SUM(normal_dir(1:dim)*u_el_local(1:dim))*normal_dir(1:dim) ! velocity component parallel to the wall
                        para_dir(1:dim)  = u_el_para(1:dim)/SQRT(SUM(u_el_para(1:dim)**2)) ! normalized vector of the parallel velocity direction

                        CALL wall_model_eq(u_el_para, p_el_local, T_el_local, u(i_bnd, n_var_yPlus), tau_w_local, gradT_w(i_bnd), mu_w(i_bnd), rho_w(i_bnd), nan_flag(i_bnd))
                        tau_w_vec(i_bnd,1:dim) = tau_w_local*para_dir(1:dim) ! wall stress vector. Note that the sign of tau_w_local is obtained by the derivative with respect to the wall distance coordinate, not the global y coordinate
                        u(i_bnd,n_var_cf)    = 2.0_pr*SUM(tau_w_vec(i_bnd,1:dim)*tang_dir(1:dim)) ! local Cf projected on the stream-wise direction, a negative value means the flow is separated
                        u(i_bnd,n_var_yPlus) = SQRT(ABS(u(i_bnd,n_var_cf)*0.5_pr)*rho_w(i_bnd))*l_Re_tau/mu_w(i_bnd)/mu_in(Nspec) ! local Re_tau

                        IF(ransodes_debug) THEN
                        IF(nan_flag(i_bnd) == 1) THEN
                          WRITE (*, '(A, 6(1x, es15.7))') 'coord_el, coord_cls', coord_el(1:dim), x_phys(i_cls,1:dim) 
                          WRITE (*, '(A, 6(1x, es15.7))') 'u_cls, gradV_cls', u(i_cls,n_mom(1:dim))/u(i_cls,n_den), gradV(1:dim,i_cls,2)
                          WRITE (*, '(A, 6(1x, es15.7))') 'u_el, du_el', u_el_local(1:dim), du_el(1:dim) 
                          IF(first_call) THEN
                            OPEN(250, file='x_phys_debug.log', status='unknown')
                            DO i = 1, nwlt
                               IF(x_phys(i,1) == -1.2500000E+01 .AND. x_phys(i,3) == -4.5312500E+00) WRITE(*, '(A, 1x, es15.7)') 'y at (x,z)|i_cls', x_phys(i,2)
                               WRITE(250, '(3(1x, es15.7))') x_phys(i,1:dim)
                            END DO
                            first_call = .FALSE. 
                            CLOSE(250)
                          END IF
                        END IF
                        END IF

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

    IF(ANY(nan_flag(:) == 1)) nan_logic = .TRUE.
    CALL parallel_global_sum ( LOGICALOR = nan_logic )
    IF(nan_logic) THEN
      IF(par_rank .EQ. 0) PRINT *, 'The wall_model RANS solver returns NaN. Stop ...'
      CALL parallel_finalize
      STOP
    END IF

  END SUBROUTINE wmles_comp_pre_process

  SUBROUTINE tau_w_to_u_w(u_w, tau_w, u_old, du_old, du_diag, n_vec)
    IMPLICIT NONE
    REAL(pr), DIMENSION(1:dim), INTENT(IN)       :: tau_w, u_old, du_diag, n_vec
    REAL(pr), DIMENSION(1:dim,1:dim), INTENT(IN) :: du_old
    REAL(pr), DIMENSION(1:dim)                   :: u_w, tau_ij_n_j, f_tmp
    REAL(pr), DIMENSION(1:dim,1:dim)             :: du, tau_ij, Au, Au_inv
    REAL(pr) :: div, det
    INTEGER :: i, j, flag

    u_w = 0.0_pr
    !velocity gradients in terms of zero wall velocity u_w
    DO j = 1,dim
      DO i = 1,dim
        du(i,j) = du_old(i,j) - du_diag(j)*u_old(i) + du_diag(j)*u_w(i)
      END DO
    END DO

    !velocity divergent
    div = 0.0_pr
    DO i = 1,dim
      div = div + du(i,i)
    END DO

    !strain rate components (without mu) in terms of zero wall velocity u_w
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
    Au(1,1) =  4.0_pr/3.0_pr*n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)
    Au(1,2) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(2) + n_vec(2)*du_diag(1)
    Au(1,3) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(3)
    Au(2,1) =                n_vec(1)*du_diag(2) - 2.0_pr/3.0_pr*n_vec(2)*du_diag(1)
    Au(2,2) =                n_vec(1)*du_diag(1) + 4.0_pr/3.0_pr*n_vec(2)*du_diag(2)
    Au(2,3) =                                    - 2.0_pr/3.0_pr*n_vec(2)*du_diag(3)
    Au(3,1) =                n_vec(1)*du_diag(3) 
    Au(3,2) =                                      n_vec(2)*du_diag(3) 
    Au(3,3) =                n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)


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
    INTEGER, INTENT(IN) :: meth 

    INTEGER :: i, j, shift, jshift
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,dim) :: F !fluxes that need to update in the energy eqn 
    REAL (pr), DIMENSION (dim,ng,dim) :: dF, d2F
    REAL (pr), DIMENSION (ng,3) :: props

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    props(:,1)=mu_in(Nspec)  !mu_Nspec = Re^(-1)
    !props(:,2)=kk_in(Nspec)  !kk_Nspec = Re^(-1)*Pra^(-1)*gamma/(gamma-1)
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
      !CALL print_extrema(v(:,dim+1),nwlt,'temperature check in RHS')
      props(:,1) = props(:,1) * calc_nondim_sutherland_visc( Vprim(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
      !props(:,2) = props(:,2) * calc_nondim_sutherland_visc( Vprim(:,dim+1), nwlt, sutherland_const ) !(1.0_pr+sutherland_const)/(v(:,dim+1) +sutherland_const)*(v(:,dim+1))**(1.5_pr)
      !CALL print_extrema(props(:,1),nwlt,'sutherland visc check in RHS')
    END IF 
    p(:) = gradVprim(1,:,1) !reuse of a variable
    DO i = 2, dim
       p(:) = p(:) + gradVprim(i,:,i) !du_i/dx_i
    END DO

    F(:,:) = 0.0_pr
    DO j = 1, dim
      !jshift=ne*(j-1)
       jshift=j-1
       DO i = 1, dim
          F(:,1+jshift) =  F(:,1+jshift) - ( props(:,1) + mu_turb(:) )*( gradVprim(i,:,j)+gradVprim(j,:,i) )*Vprim(:,i)  !(e+p)*u_j - u_i*2*mu*S_ij/Re 
       END DO
       !F(:,1+jshift) =  F(:,1+jshift) + 2.0_pr/3.0_pr*( props(:,1) + mu_turb(:) )*p(:)*Vprim(:,j) - F_compress * ( props(:,2) + kk_turb(:) )*gradVprim(dim+1,:,j) 
       !                                                                        !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
       F(:,1+jshift) =  F(:,1+jshift) + 2.0_pr/3.0_pr*( props(:,1) + mu_turb(:) )*p(:)*Vprim(:,j) 
                                                                               !(e+p)*u_j - u_i*tau_ij/Re 
    END DO

    CALL c_diff_fast(F(:,1:dim ), dF(1:dim,:,:), d2F(1:dim,:,:), j_lev, nwlt, meth, 10, dim, 1, dim)  ! dF/dx_j

    shift=(n_eng-1)*nwlt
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
                   jshift=j-1
                   wmles_rhs(shift+iloc(1:nloc)) = wmles_rhs(shift+iloc(1:nloc)) + dF(jshift+1,iloc(1:nloc),j) !cancel out stress work terms u_i*tau_ij on the wall
                END DO
             ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 ) THEN ! top wall 
                DO j = 1, dim
                   jshift=j-1
                   wmles_rhs(shift+iloc(1:nloc)) = wmles_rhs(shift+iloc(1:nloc)) + dF(jshift+1,iloc(1:nloc),j) !cancel out stress work terms u_i*tau_ij on the wall
                END DO
             END IF
          END IF
       END IF
    END DO

  END SUBROUTINE wmles_comp_rhs

  SUBROUTINE wmles_comp_pre_project_BC(u_integrated, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(INOUT) :: u_integrated

    INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face

    REAL (pr), DIMENSION(1:dim)                    :: normal_dir, tang_dir
    REAL (pr), DIMENSION(1:nwlt,1:dim)             :: du_diag, d2u_diag
    REAL (pr), DIMENSION(1:dim)                    :: u_w

    CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nwlt, meth, meth, 10)
    DO j = 1, j_lev
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(2) == -1 .AND. wmles_surfaces(1,2) == 1 ) THEN                !bottom wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) = - tang_dir(2)
                        normal_dir(2) =   tang_dir(1)

                        !Correct wall velocity algebraically by imposing tau_ij*n_j = tau_w_i
                        CALL tau_w_to_u_w(u_w(1:dim), tau_w_vec(i_bnd,1:dim)/mu_w(i_bnd)/mu_in(Nspec), u_integrated(i_bnd,n_mom(1:dim))/u_integrated(i_bnd,n_den), gradVprim(1:dim,i_bnd,1:dim), du_diag(i_bnd, 1:dim), normal_dir(1:dim))

                        !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=gradT_w. It assumes that diagonal term is correct and there is no coupling
                        Vprim(i_bnd,dim+1) = Vprim(i_bnd,dim+1) - (normal_dir(1)*gradVprim(dim+1,i_bnd,1) + normal_dir(2)*gradVprim(dim+1,i_bnd,2) - gradT_w(i_bnd))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))

                        u_integrated(i_bnd,n_den) = p_el/R_in(Nspec)/Vprim(i_bnd,dim+1)
                        u_integrated(i_bnd,n_mom(1:dim)) = u_integrated(i_bnd,n_den)*u_w(1:dim)
                        u_integrated(i_bnd,n_eng) = 0.5_pr*u_integrated(i_bnd,n_den)*SUM(u_w(1:dim)**2) + Vprim(i_bnd,dim+1) * cv_in(Nspec) * F_compress * u_integrated(i_bnd,n_den) !Calculate total energy 

                   END DO
                END DO
             END DO
          ELSE IF( face(2) == 1 .AND. wmles_surfaces(2,2) == 1 ) THEN            !top wall
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        normal_dir = 0.0_pr
                        tang_dir = 0.0_pr
                        tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                        tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                        normal_dir(1) =   tang_dir(2)
                        normal_dir(2) = - tang_dir(1)

                        !Correct wall velocity algebraically by imposing tau_ij*n_j = tau_w_i
                        CALL tau_w_to_u_w(u_w(1:dim), tau_w_vec(i_bnd,1:dim)/mu_w(i_bnd)/mu_in(Nspec), u_integrated(i_bnd,n_mom(1:dim))/u_integrated(i_bnd,n_den), gradVprim(1:dim,i_bnd,1:dim), du_diag(i_bnd, 1:dim), normal_dir(1:dim))

                        !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=gradT_w. It assumes that diagonal term is correct and there is no coupling
                        Vprim(i_bnd,dim+1) = Vprim(i_bnd,dim+1) - (normal_dir(1)*gradVprim(dim+1,i_bnd,1) + normal_dir(2)*gradVprim(dim+1,i_bnd,2) - gradT_w(i_bnd))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))

                        u_integrated(i_bnd,n_den) = p_el/R_in(Nspec)/Vprim(i_bnd,dim+1)
                        u_integrated(i_bnd,n_mom(1:dim)) = u_integrated(i_bnd,n_den)*u_w(1:dim)
                        u_integrated(i_bnd,n_eng) = 0.5_pr*u_integrated(i_bnd,n_den)*SUM(u_w(1:dim)**2) + Vprim(i_bnd,dim+1) * cv_in(Nspec) * F_compress * u_integrated(i_bnd,n_den) !Calculate total energy 

                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

  END SUBROUTINE wmles_comp_pre_project_BC 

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
END MODULE wmles_compressible
