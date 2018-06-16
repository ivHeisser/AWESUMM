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
  USE variable_mapping 
  USE debug_vars

  PRIVATE
  INTEGER n_var_pressure, n_var_functional
  INTEGER, ALLOCATABLE :: n_Xphys(:)   ! Physical coordinates

  REAL (pr) :: tau ! tuning variable

  ! This set is use in any case
  REAL (pr) :: sigma ! dispersion
  REAL (pr) :: amplitude ! amplitude

  ! This set is used for elliptic perturbation. 2D and 3D
  REAL (pr), ALLOCATABLE :: center(:) ! center coordinate for the "monitor function"
  REAL (pr) :: radius ! radius of the circle
  REAL (pr), ALLOCATABLE :: scales(:) ! compress x, y, z axes
  
CONTAINS

  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB
    INTEGER :: i

    IF (dim .GE. 1) CALL register_var( 'xCoord ', integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='xCoord' )
    IF (dim .GE. 2) CALL register_var( 'yCoord ', integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='yCoord' )
    IF (dim .GE. 3) CALL register_var( 'zCoord ', integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='zCoord' )
    
    CALL register_var( 'pressure ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., IC_MAP_NAME='pressure_old' )
    
    CALL register_var( 'functional ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.FALSE.,.FALSE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE., IC_MAP_NAME='functional' )
    
    CALL setup_mapping()
    CALL print_variable_registery( FULL=.TRUE.)

    IF (ALLOCATED(n_Xphys)) DEALLOCATE(n_Xphys)
    ALLOCATE( n_Xphys(dim) )
    IF (dim .GE. 1) THEN 
	n_Xphys(1) = get_index('  xCoord    ')
    END IF
    IF (dim .GE. 2) THEN
	n_Xphys(2) = get_index('  yCoord    ')
    END IF
    IF (dim .GE. 3) THEN 
	n_Xphys(3) = get_index('  zCoord    ')  
    END IF
    
    n_var_pressure  = get_index('pressure ') 
    n_var_functional = get_index('functional ')

    ALLOCATE ( Umn(1:n_var) )
    Umn = 0.0_pr 

    IF (verb_level.GT.0) THEN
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

  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    REAL (pr) :: t_zero
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter 
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local

    ! Natural initial conditions: xPhys=xComp, yPhys=yComp, zPhys=zComp
    !u(:,:) = x(:,:)
    
    ! This is an example of stretching mapping
    !u(:, 2) = (EXP(1.5_pr*x(:,2))-1.0_pr)/(EXP(1.5_pr)-1.0_pr)
    
    ! Initial guess for cosine bottom boundary 
    !u(:, 1) = x(:, 1)
    !u(:, 2) = 0.5_pr*(COS(u(:, 1)*2.0_pr*pi)-1.0_pr) + (1.0_pr-0.5_pr*(COS(u(:, 1)*2.0_pr*pi)-1.0_pr))*x(:, 2)!(EXP(3.0_pr*x(:, 2))-1.0_pr)/(EXP(3.0_pr)-1.0_pr)
	
    ! Initial guess for Obtuse&Acute angles
    u(:, 1) = (1.0_pr - x(:, 2))*0.5_pr + x(:, 1)*(1.0_pr - (1.0_pr - x(:, 2))*0.5_pr)
    u(:, 2) = x(:, 2)
        
  END SUBROUTINE user_initial_conditions

  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du, d2u
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    DO ie = 1, dim ! Change (dim -> ne_local) if there are additional variables apart from n_Xphys
       shift = nlocal*(ie-1)
       i_p_face(0) = 1
       DO i=1, dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN
		DO jj = 1, dim
		    IF( ABS(face(jj)) == 1) THEN
				Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) ! Dirichlet boundary condition on each face

				!IF (jj .NE. ie .AND. face(ie) == 0) THEN ! Neumann condition excluding corners
				!	Lu(shift+iloc(1:nloc)) = du(ie,  iloc(1:nloc), jj) 
				!END IF

		    END IF
		END DO
                ! Neumann boundary conditions for cosine
                !IF (face(2) == -1 .AND. ie == 2) THEN
                    !! 'Homotopic' cosine boundary
                    !IF (t .LE. 100.0_pr) Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - 0.5_pr*(COS(2.0_pr*pi*u(iloc(1:nloc))) - 1.0_pr)*t/100.0_pr
                    !IF (t .GE. 100.0_pr) Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - 0.5_pr*(COS(2.0_pr*pi*u(iloc(1:nloc))) - 1.0_pr)
                                    
                    ! Exact form of the boundary after relaxation
                    !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - 0.5_pr*(COS(2.0_pr*pi*u(iloc(1:nloc))) - 1.0_pr)
                    ! Note that in the linear form of the r.h.s. only y survives
                !END IF
		    
                ! Neumann boundary conditions for Obtuse&Acute angles
                !IF (face(1) == -1 .AND. ie == 2) THEN
                !    Lu(iloc(1:nloc)) = u(iloc(1:nloc)) - 0.5_pr*( 1.0_pr - u(shift+iloc(1:nloc)) )
                !END IF
                
                ! Lines will be parallel to the wedge. Do not work!
                !IF (ABS(face(1)) == 1 .AND. ie == 1) THEN
                !    Lu(iloc(1:nloc)) = du(ie,  iloc(1:nloc), 1) - 2*du(ie,  iloc(1:nloc), 2)
                !END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: i, ie, ii, jj, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)
    	
    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       i_p_face(0) = 1
       DO i=1, dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN
		DO jj = 1, dim
		    IF( ABS(face(jj)) == 1  ) THEN
	            Lu_diag(shift+iloc(1:nloc)) = 1.0_pr ! Dirichlet boundary condition on each face

				!IF (jj .NE. ie .AND. face(ie) == 0) THEN ! Neumann condition excluding corners
                                !    Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc), jj) 
				!END IF
				
		    END IF
		END DO
		
		! Neumann boundary conditions for Obtuse&Acute angles
		! Lines will be parallel to the wedge
                !IF (ABS(face(1)) == 1 .AND. ie == 1) THEN
                !    Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc), 1) - 2*du(iloc(1:nloc), 2)
                !END IF
                
             END IF
          END IF
       END DO
    END DO


 
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: i, ie, ii, jj, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    DO ie = 1, dim
       shift = nlocal*(ie-1)
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN
		DO jj = 1, dim
		    IF( ABS(face(jj)) == 1  ) THEN
	            rhs(shift+iloc(1:nloc)) = x(iloc(1:nloc), ie) ! Dirichlet boundary condition on each face
	            
				!IF (jj .NE. ie .AND. face(ie) == 0) THEN ! Neumann condition excluding corners
				!	rhs(shift+iloc(1:nloc)) = 0 
				!END IF

		    END IF
		END DO
                ! Neumann type cosine boundary condition
                !IF (face(2) == -1 .AND. ie == 2) THEN
                !    rhs(shift+iloc(1:nloc)) = 0.0_pr
                !END IF
                
                ! Dirichlet type cosine boundary condition
                !IF (face(2) == -1 .AND. ie == 2) THEN
                !    rhs(shift+iloc(1:nloc)) = 0.5_pr*(COS(2.0_pr*pi*x(iloc(1:nloc),1)) - 1.0_pr)
                !END IF
                
                ! Neumann type boundary condition for Obtuse&Acute angles
                ! It is necessary to fix one point
                !IF (face(2) == -1 .AND. face(1) == -1 .AND. ie == 1) THEN
                !    rhs(shift+iloc(1:nloc)) = 0.0_pr
                !END IF
                ! Condition for x on the left border
                !IF (face(1) == -1 .AND. ie == 1) THEN
                !    rhs(shift+iloc(1:nloc)) = 0.0_pr
                !END IF
		
                ! Dirichlet type boundary condition for Obtuse&Acute angles
                ! Condition for x on the left border
                IF (face(1) == -1 .AND. ie == 1) THEN
                    rhs(shift+iloc(1:nloc)) = 0.5_pr*(1.0_pr - x(iloc(1:nloc), 2) )
                END IF
                
                ! Condition for x on the bottom border
                IF (face(2) == -1 .AND. ie == 1) THEN
                    rhs(shift+iloc(1:nloc)) = 0.5_pr+ 0.5_pr*x(iloc(1:nloc), 1)
                END IF
                
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f

    INTEGER :: i
	INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 


  END SUBROUTINE user_project

  FUNCTION user_rhs (u_integrated, dummy)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng, dim), INTENT(IN) :: u_integrated
    REAL (pr), DIMENSION (ng), INTENT(IN) :: dummy
    REAL (pr), DIMENSION (n) :: user_rhs
    REAL (pr), DIMENSION (ng, dim) :: f
    INTEGER :: ie, je, ke, le, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (dim, ng, dim) :: jacobian, mapped_jacobian ! Format J_{i,j} (i, j, :)
    REAL (pr), DIMENSION (dim, ng, dim) :: weighted_jacobian, map, inv_map ! weighted with Winslow function. Format J_{i,j} (i, :, j)
    REAL (pr), DIMENSION (ng) :: winslow ! Winslow function -- w(x,t) and p(x,t). x -- physical coordinates 
	REAL (pr), DIMENSION (ng,dim) :: balancing
    REAL (pr), DIMENSION(dim, ng, dim) :: du, d2u_dummy, mapped_du ! only first derivative is needed. Format [D_j x_i] du(i, :, j)
    REAL (pr), DIMENSION (dim, ng, dim, dim) :: d_weighted_jacobian, mapped_d_weighted_jacobian ! derivative of W*J. Format [D_k (WJ)_{i,j}] (j, :, i, k)
    REAL (pr), DIMENSION (ng) :: jacobian_det
    
    user_rhs = 0.0_pr
    
    mapped_du = 0.0_pr
    mapped_d_weighted_jacobian = 0.0_pr
    
    Winslow(1:ng) = Winslow_function (u_integrated, ng, ne) ! Set up Winslow function
    balancing = balancing_function (u_integrated, ng, ne, j_lev) ! Set up balancing functions
    jacobian(1:dim, : ,1:dim) = form_curv_jacobian(u_integrated, j_lev, ng) ! Calculate jacobian
    jacobian_det = determinant (jacobian, dim, ng)
    
    ! Additional mapping and its inverse are forming
    map = algebraic_mapping(ng, ne, u_integrated)
    inv_map = inverse_matrix (map, dim, ng)
    
    ! Jacobian should be modified
    mapped_jacobian = matrix_product(map, jacobian, dim, ng)
    
    CALL c_diff_fast(u_integrated, du, d2u_dummy, j_lev, ng, meth, 10, dim, 1, dim) ! First derivative for r.h.s.
    
    ! Derivative should be modified
    DO ie = 1, dim 
        DO je = 1, dim 
            DO ke = 1, dim
                mapped_du (ie, :, je) = mapped_du (ie, :, je) + inv_map(ke, :,je)*du(ie, :, ke)
            END DO
        END DO
    END DO
    
    ! Weighted jacobian is forming
    DO ie = 1, dim 
        DO je = 1, dim
            !weighted_jacobian(ie, 1:ng, je) = jacobian(ie, 1:ng, je)/Winslow(1:ng)! weighted jacobian without mapping
            weighted_jacobian(ie, 1:ng, je) = mapped_jacobian(ie, 1:ng, je)/Winslow(1:ng)! weighted_jacobian with mapping
        END DO
    END DO
    ! Derivative of weighted jacobian
    DO ie = 1, dim
	CALL c_diff_fast( weighted_jacobian(ie, 1:ng, 1:dim), d_weighted_jacobian( 1:dim, 1:ng, ie, 1:dim), d2u_dummy, j_lev, ng, meth, 10, dim, 1, dim )	
    END DO
    
    ! Derivative of the weighted jacobian is modified due to mapping
        DO ie = 1, dim 
            DO je = 1, dim 
                DO ke = 1, dim
                    DO le = 1, dim
                        mapped_d_weighted_jacobian(ie, :, je, ke) = mapped_d_weighted_jacobian(ie, :, je, ke) + inv_map(le, :, ke)*d_weighted_jacobian(ie, :, je, le)
                    END DO
                END DO
            END DO
        END DO
        
    DO ie = 1, dim
        shift = ng*(ie-1)
	DO je = 1, dim
	    DO ke = 1, dim
                DO le = 1, dim
                    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + mapped_du(ie, :, je)*mapped_jacobian(ke, :, le)*mapped_d_weighted_jacobian(je, :, le, ke)
                    !user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + du(ie, :, je)*jacobian(ke, :, le)*d_weighted_jacobian(je, :, le, ke)
                END DO
	    END DO
	END DO
	user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)/(-tau*balancing(:, ie)*Winslow(:))
        !user_rhs(shift+1:shift+ng) = - SUM(d2u_dummy(ie, :, je), 2)
    END DO
    
    
    u(:, n_var_functional) = SUM(SUM(jacobian(1:dim, : ,1:dim)*jacobian(1:dim, : ,1:dim), 1), 2)*ABS(jacobian_det)
    
  END FUNCTION user_rhs


  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs
    REAL (pr), DIMENSION (ng,ne) :: f
 
    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy 
    user_Drhs=0.0_pr

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy
    user_Drhs_diag=0.0_pr

 END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
  END FUNCTION user_chi


  FUNCTION user_mapping ( xlocal, nlocal, t_local )
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping

    user_mapping(:,1:dim) = xlocal(:,1:dim)

  END FUNCTION user_mapping

  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
  END SUBROUTINE user_stats


  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
  END SUBROUTINE user_cal_force


  SUBROUTINE user_read_input()
    IMPLICIT NONE

  IF (ALLOCATED(center)) DEALLOCATE(center)
  ALLOCATE( center(dim) )

  IF (ALLOCATED(scales)) DEALLOCATE(scales)
  ALLOCATE( scales(dim) )
  
  call input_real ('tau', tau, 'stop', &
       ' tau: tuning coefficient')

  call input_real ('amplitude', amplitude, 'stop', &
       ' amplitude: amplitude of perturbation')


  call input_real ('radius', radius, 'stop', 'radius of the circle')

  IF (dim .GE. 1) THEN
      call input_real ('x_0', center(1), 'stop', &
       ' x_0: monitor function is localized nearby')
  END IF

  IF (dim .GE. 2) THEN
      call input_real ('y_0', center(2), 'stop', &
       ' y_0: monitor function is localized nearby')
  END IF

  IF (dim .GE. 3) THEN
      call input_real ('z_0', center(3), 'stop', &
       ' z_0: monitor function is localized nearby')
  END IF

  call input_real ('sigma', sigma, 'stop', &
       ' sigma: dispersion of the monitor function')

  
  IF (dim .GE. 1) THEN
      call input_real ('a', scales(1), 'stop', &
       ' a: a(x-x_0)**2 + ...')
  END IF

  IF (dim .GE. 2) THEN
      call input_real ('b', scales(2), 'stop', &
       ' b: ... + b(y-y_0)**2 + ...')
  END IF

  IF (dim .GE. 3) THEN
      call input_real ('c', scales(3), 'stop', &
       ' c: ... + c(z-z_0)**2')  
  END IF

  END SUBROUTINE user_read_input


  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag
    INTEGER :: ie, je
    
    u(:, n_var_pressure) = Winslow_function(u, nwlt, dim)
    u(:, n_var_functional) = u(:, n_var_functional)/u(:, n_var_pressure)

  END SUBROUTINE user_additional_vars


  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag



  END SUBROUTINE user_scalar_vars


  SUBROUTINE user_scales(flag, use_default, u, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt

    use_default = .FALSE. 

  END SUBROUTINE user_scales

SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u

  REAL (pr), DIMENSION(dim,nwlt) :: h_arr
  REAL (pr), DIMENSION (nwlt) :: f
 
  REAL (pr), DIMENSION (nwlt, dim) :: du, d2u
  use_default = .FALSE.
  
  cfl_out=1.0_pr

END SUBROUTINE user_cal_cfl


SUBROUTINE user_init_sgs_model( )
  IMPLICIT NONE

END SUBROUTINE user_init_sgs_model

SUBROUTINE  user_sgs_force (u_loc, nlocal)
  IMPLICIT NONE

  INTEGER,                         INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    user_sound_speed(:) = 0.0_pr 

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
     
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    
  END SUBROUTINE user_post_process
  
  
! specify mapping Jacobi matrix here
! By first second etc we mean: Logical domain 3 -[second]-> Logical domain 2 -[first]-> Logical domain 1 --> Physical domain
  FUNCTION algebraic_mapping(n_w, n_e, u)
    REAL (pr), DIMENSION (n_w, n_e), INTENT(IN) :: u
    INTEGER, INTENT(IN) :: n_w, n_e
    REAL (pr), DIMENSION (dim, n_w, dim) :: algebraic_mapping
    REAL (pr), DIMENSION (dim, n_w, dim) :: first_mapping
    REAL (pr), DIMENSION (dim, n_w, dim) :: second_mapping
    INTEGER :: ie, je
    
    second_mapping = 0.0_pr
    first_mapping = 0.0_pr
    
    DO ie = 1, dim 
            second_mapping(ie, :, ie) = 1.0_pr
            first_mapping(ie, :, ie) = 1.0_pr
    END DO
    
    !first_mapping(2, :, 2) = 1.5_pr*EXP(1.5_pr*x(:,2))/(EXP(1.5_pr)-1.0_pr)
    
    algebraic_mapping = matrix_product(first_mapping, second_mapping, dim, n_w)
  
  END FUNCTION algebraic_mapping
  
  FUNCTION Winslow_function (u, n_w, n_e) ! the final mesh will be localized near the maximum of this function

	IMPLICIT NONE
	REAL (pr), DIMENSION (n_w, n_e), INTENT(IN) :: u
	INTEGER, INTENT(IN) :: n_w, n_e !(n_w = nwlt -- active wavelets), (n_e) -- number of equations
	REAL (pr) :: Winslow_function (n_w)
	REAL (pr), DIMENSION (n_w) :: r
	INTEGER :: ie
	
	!r=0.0_pr

	!DO ie = 1, dim
		!r(:) = r(:) + scales(ie)*((u(:,ie)-center(ie))**2)
		!r(:) = x(:,1)-0.5_pr
		!r(:) = x(:,2)*x(:,1)
	!END DO
	
	!Winslow_function(:)=SQRT(  1 + amplitude*EXP( (r(:)-radius)**2/(-2*sigma) )  )
	!Winslow_function(:)= 10.0_pr - (amplitude/radius)*LOG( COSH( radius*(u(:,1)-0.3_pr) ) )
        !Winslow_function(:)=SQRT(  1 + amplitude*EXP( (u(:,2) + 0.0007_pr*t)**2/(-2*sigma) )  )
        Winslow_function = 1.0_pr
        
  END FUNCTION Winslow_function

  FUNCTION balancing_function (u, n_w, n_e, j_j) ! this function controls time step and make scales uniform. works almost like CFL

	IMPLICIT NONE
        INTEGER, INTENT(IN) :: n_w, n_e, j_j !(n_w = nwlt -- active wavelets), (n_e) -- number of equations, j_j = j_wlt -- level
	REAL (pr), DIMENSION (n_w,n_e), INTENT(IN) :: u
	REAL (pr), DIMENSION (n_w, dim) :: balancing_function
        REAL (pr), DIMENSION(1:dim, 1:n_w ,1:dim) :: jacobian, map, inv_map, mapped_jacobian
        REAL (pr), DIMENSION(1:dim, 1:n_w, 1:dim) :: jacobian_squared
	REAL (pr), DIMENSION(1:n_w) :: Winslow
        REAL (pr), DIMENSION(dim, 1:n_w) :: delta
	INTEGER :: ie, je, ke
 
	Winslow = Winslow_function(u, n_w, n_e)
	jacobian(:, :, :) = form_curv_jacobian(u, j_j, n_w)
	
        ! Additional mapping are forming
        map = algebraic_mapping(n_w, dim, u)
        inv_map = inverse_matrix (map, dim, ng)
        
        ! Jacobian should be modified
        mapped_jacobian = matrix_product(map, jacobian, dim, n_w)
        
        ! Derivatives add another modification. Jacobian is used as a container
        jacobian = matrix_product(mapped_jacobian, inv_map, dim, n_w)
        
	
	CALL get_all_local_h(delta)
	
	DO ie = 1, dim
		DO je = 1, dim
			jacobian_squared (ie, :, je) = SUM(jacobian(ie, :, 1:dim)*jacobian(je, :, 1:dim), 2)/(delta(ie,:)*delta(je,:))
		END DO	
	END DO

	DO ie = 1, dim
		balancing_function(:, ie) = frobenius_norm(jacobian_squared, n_w)/Winslow ! diffusion CFL
	END DO

  END FUNCTION balancing_function

  FUNCTION frobenius_norm (A, n_w) ! (n_w = nwlt -- active wavelets)
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: n_w
	REAL (pr), DIMENSION (dim, n_w, dim), INTENT(IN) :: A
	REAL (pr), DIMENSION (n_w) :: frobenius_norm	
	
	frobenius_norm = SQRT(SUM(SUM(A*A,1),2))
	
  END FUNCTION frobenius_norm

  FUNCTION determinant (A, N, n_w) ! (Determinant of matrix N*N, N = 1, 2, 3) A[i, :, j] - i rows, j columns, n_w - active wavelets
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: N, n_w
	REAL (pr), DIMENSION (dim, n_w, dim), INTENT(IN) :: A
	REAL (pr), DIMENSION (n_w) :: determinant

	IF (N == 1) determinant (:) = A(1, :, 1)

	IF (N == 2) determinant (:) = A(1, :, 1)*A(2, :, 2)-A(1, :, 2)*A(2, :, 1)
	
	IF (N == 3) determinant (:) = A(1, :, 1)*( A(2, :, 2)*A(3, :, 3) - A(2, :, 3)*A(3, :, 2) ) &
							- A(1, :, 2)*( A(2, :, 1)*A(3, :, 3) - A(2, :, 3)*A(3, :, 1) ) &
							+ A(1, :, 3)*( A(2, :, 1)*A(3, :, 2) - A(2, :, 2)*A(3, :, 1) )

	IF (N > 3) STOP

  END FUNCTION determinant

FUNCTION inverse_matrix (A, N, n_w) ! (Inverse of matrix N*N, N = 1, 2, 3) A[i, :, j] - i rows, j columns, n_w - active wavelets
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: N, n_w
    REAL (pr), DIMENSION (dim, n_w, dim), INTENT(IN) :: A
    REAL (pr), DIMENSION (n_w) :: det
    REAL (pr), DIMENSION (dim, n_w, dim) :: inverse_matrix
    
    det = determinant(A, N, n_w)

    IF ( MINVAL( ABS( det ) ) .LT. 1.0e-10_pr ) THEN
        PRINT *, 'The matrix is singular'
    END IF
    
    IF (N == 1) THEN
    
        inverse_matrix(1, :, 1) = 1.0_pr/det
        
    END IF

    IF (N == 2) THEN
    
        inverse_matrix(1, :, 1) = A(2, :, 2)/det
        inverse_matrix(1, :, 2) = -A(1, :, 2)/det
        
        inverse_matrix(2, :, 1) = -A(2, :, 1)/det
        inverse_matrix(2, :, 2) = A(1, :, 1)/det
        
    END IF
    
    IF (N == 3) THEN
    
        inverse_matrix(1, :, 1) = ( A(2, :, 2)*A(3, :, 3) - A(3, :, 2)*A(2, :, 3) )/det
        inverse_matrix(1, :, 2) = -( A(1, :, 2)*A(3, :, 3) - A(1, :, 3)*A(3, :, 2) )/det
        inverse_matrix(1, :, 3) = ( A(1, :, 2)*A(2, :, 3) - A(2, :, 2)*A(1, :, 3) )/det
        
        inverse_matrix(2, :, 1) = -( A(2, :, 1)*A(3, :, 3) - A(3, :, 1)*A(2, :, 3) )/det
        inverse_matrix(2, :, 2) = ( A(1, :, 1)*A(3, :, 3) - A(3, :, 1)*A(1, :, 3) )/det
        inverse_matrix(2, :, 3) = -( A(1, :, 1)*A(2, :, 3) - A(2, :, 1)*A(1, :, 3) )/det
        
        inverse_matrix(3, :, 1) = ( A(2, :, 1)*A(3, :, 2) - A(3, :, 1)*A(2, :, 2) )/det
        inverse_matrix(3, :, 2) = -( A(1, :, 1)*A(3, :, 2) - A(3, :, 1)*A(1, :, 2) )/det
        inverse_matrix(3, :, 3) = ( A(1, :, 1)*A(2, :, 2) - A(1, :, 2)*A(2, :, 1) )/det
        
    END IF
END FUNCTION inverse_matrix

FUNCTION matrix_product (A, B, N, n_w) ! Form matrix product A*B
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: N, n_w
    REAL (pr), DIMENSION (dim, n_w, dim), INTENT(IN) :: A,B
    REAL (pr), DIMENSION (dim, n_w, dim) :: matrix_product
    INTEGER :: ie, je, ke
    
    matrix_product = 0.0_pr
    DO ie = 1, N
        DO je = 1, N
            DO ke = 1, N
                matrix_product (ie, :, je) = matrix_product (ie, :, je) + A(ie, :, ke)*B(ke, :, je)
            END DO
        END DO
    END DO
END FUNCTION matrix_product

FUNCTION form_curv_jacobian(x_phys, j_j, n_w) ! (j_j = j_wlt -- level), (n_w = nwlt -- active wavelets)
    USE precision
    USE wlt_vars
    USE wlt_trns_mod 
    USE parallel 
    USE curvilinear
    USE error_handling 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_w
    INTEGER, INTENT(IN) :: j_j
    REAL (pr), DIMENSION(1:n_w,1:dim), INTENT(IN) :: x_phys
    INTEGER :: i, j, k
    REAL (pr), DIMENSION(1:dim,1:n_w,1:dim) :: du, du_dummy
    REAL (pr), DIMENSION(1:n_w)             :: jacobian_det 
    REAL (pr), DIMENSION(1:dim, 1:n_w, 1:dim) :: form_curv_jacobian
    INTEGER :: flag

    CALL c_diff_fast (x_phys(1:n_w, 1:dim), du(1:dim,1:n_w,1:dim), du_dummy, j_j, n_w, 1, 10, dim, 1, dim)

    IF( dim .EQ. 3) THEN
      jacobian_det(:) =    du(1,:,1) * ( du(2,:,2) * du(3,:,3) - du(2,:,3) * du(3,:,2) ) &
                          - du(1,:,2) * ( du(2,:,1) * du(3,:,3) - du(2,:,3) * du(3,:,1) ) &
                          + du(1,:,3) * ( du(2,:,1) * du(3,:,2) - du(2,:,2) * du(3,:,1) ) 
      flag = 0
      IF ( MINVAL( ABS( jacobian_det ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        jacobian_det(:) = 1.0_pr/jacobian_det(:) 
      END IF

      form_curv_jacobian(1, :, 1) =   jacobian_det(:) * (du(2,:,2)*du(3,:,3) - du(2,:,3)*du(3,:,2)) ! d xi / dx
      form_curv_jacobian(2, :, 1) = - jacobian_det(:) * (du(2,:,1)*du(3,:,3) - du(2,:,3)*du(3,:,1)) ! d eta / dx
      form_curv_jacobian(3, :, 1) =   jacobian_det(:) * (du(2,:,1)*du(3,:,2) - du(2,:,2)*du(3,:,1)) ! d zeta / dx

      form_curv_jacobian(1, :, 2) = - jacobian_det(:) * (du(1,:,2)*du(3,:,3) - du(1,:,3)*du(3,:,2)) ! d xi / dy
      form_curv_jacobian(2, :, 2) =   jacobian_det(:) * (du(1,:,1)*du(3,:,3) - du(1,:,3)*du(3,:,1)) ! d eta / dy
      form_curv_jacobian(3, :, 2) = - jacobian_det(:) * (du(1,:,1)*du(3,:,2) - du(1,:,2)*du(3,:,1)) ! d zeta / dy

      form_curv_jacobian(1, :, 3) =   jacobian_det(:) * (du(1,:,2)*du(2,:,3) - du(1,:,3)*du(2,:,2)) ! d xi / dz
      form_curv_jacobian(2, :, 3) = - jacobian_det(:) * (du(1,:,1)*du(2,:,3) - du(1,:,3)*du(2,:,1)) ! d eta / dz
      form_curv_jacobian(3, :, 3) =   jacobian_det(:) * (du(1,:,1)*du(2,:,2) - du(1,:,2)*du(2,:,1)) ! d zeta / dz
           
    ELSE IF( dim .EQ. 2) THEN

      jacobian_det(:) =    du(1,:,1) * du(2,:,2) &
                         - du(1,:,2) * du(2,:,1) 
      flag = 0
      IF ( MINVAL( ABS( jacobian_det ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        jacobian_det(:) = 1.0_pr/jacobian_det(:) 
      END IF

      form_curv_jacobian(1, :, 1) =   jacobian_det(:) * du(2,:,2) ! d xi / dx 
      form_curv_jacobian(2, :, 1) = - jacobian_det(:) * du(2,:,1) ! d eta / dx

      form_curv_jacobian(1, :, 2) = - jacobian_det(:) * du(1,:,2) ! d xi / dy
      form_curv_jacobian(2, :, 2) =   jacobian_det(:) * du(1,:,1) ! d eta / dy

    ELSE IF( dim .EQ. 1) THEN
      flag = 0
      IF ( MINVAL( ABS( du(1,:,1) ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        form_curv_jacobian(1, :, 1) =    1.0_pr/du(1,:,1)  
      END IF
    ELSE
      CALL error( 'UNKNOWN DIMENSIONALITY (CURVILINEAR JACOBIAN).' )
    END IF
   
  END FUNCTION form_curv_jacobian
  
END MODULE user_case
