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
  USE variable_mapping 
  USE sizes
  USE share_kry
  USE vector_util_mod
  USE field
  USE input_file_reader
  USE debug_vars
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array
  INTEGER, ALLOCATABLE :: n_Xphys(:)
  
  REAL (pr) :: nu     ! kinematic viscosity (1/Re)heat conduction
  REAL (pr) :: T_0    ! Temperature of the top wall + initial temperature
  REAL (pr) :: T_1    ! Temperature of the lower wall

  
  CONTAINS
  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i
    
    IF (dim .GE. 1) CALL register_var( 'xCoord ', integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='xCoord' )
    IF (dim .GE. 2) CALL register_var( 'yCoord ', integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='yCoord' )
    IF (dim .GE. 3) CALL register_var( 'zCoord ', integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='zCoord' )
    
    CALL register_var( 'pressure ', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., IC_MAP_NAME='pressure_old' )
    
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
      

    ALLOCATE ( Umn(1:n_var) )
    Umn = 0.0_pr !set up here if mean quantities are not zero and used in scales or equation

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


  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var), scl_fltwt, y
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), EXTERNAL, POINTER :: top_p => two_and_three_top
    REAL (pr), EXTERNAL, POINTER :: bottom_p => two_and_three_bottom
    REAL (pr), EXTERNAL, POINTER :: top_pp => theta_top
    REAL (pr), EXTERNAL, POINTER :: bottom_pp => theta_bottom

    CALL transfinite_interpolation (u(1:nwlt, 1:dim), 2, 2, 'Lagr', bottom_p, top_p, nwlt)
    CALL transfinite_interpolation (u(1:nwlt, 3), 1, 2, 'Lagr', bottom_pp, top_pp, nwlt)
    
  END SUBROUTINE user_initial_conditions

  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii, jj, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    DO ie = 1, dim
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
		    IF( ABS(face(jj)) == 1) Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
		END DO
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
    ! REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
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
		    IF( ABS(face(jj)) == 1  ) Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                END DO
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

    INTEGER :: i, ie, ii, jj, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    DO ie = 1, dim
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
                    DO ii = 1, nloc
                        IF (face(jj) == -1) rhs(shift+iloc(ii)) = two_and_three_bottom (x(iloc(ii), 1), x(iloc(ii), 2), ie, jj)
                        IF (face(jj) == +1) rhs(shift+iloc(ii)) = two_and_three_top (x(iloc(ii), 1), x(iloc(ii), 2), ie, jj)
                    END DO
                END DO
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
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

  FUNCTION user_rhs (u_integrated, p)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs
    REAL (pr), DIMENSION (ng,ne) :: f
    INTEGER :: ie, je, ke, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne, ng, dim) :: du, d2u, d2u_dummy, d_cross
    
    REAL (pr), DIMENSION (ng, dim) :: dtheta, d2theta
    
    REAL (pr), DIMENSION (ng) :: theta, g11, g12, g22, P1, P2
    REAL (pr), DIMENSION (dim, ng) :: weighted_der
    REAL (pr), EXTERNAL, POINTER :: top_pp => theta_top
    REAL (pr), EXTERNAL, POINTER :: bottom_pp => theta_bottom
    
    user_rhs = 0.0_pr
    
    CALL transfinite_interpolation (theta, 1, 2, 'Lagr', bottom_pp, top_pp, nwlt)

    CALL c_diff_fast( theta(1:ng), dtheta(1:ng, 1:dim), d2theta(1:ng, 1:dim), j_lev, ng, meth, 10, 1, 1, 1 )
    
    CALL c_diff_fast( u_integrated(1:ng, 1:dim), du(1:dim, 1:ng, 1:dim), d2u(1:dim, 1:ng, 1:dim), j_lev, ng, meth, 11, dim, 1, dim )

    ! Evaluation of cross derivative d_1 d_2 x
    CALL c_diff_fast( du(1:dim, 1:ng, 1), d_cross(1:dim, 1:ng, 1:dim), d2u_dummy(1:dim, 1:ng, 1:dim), j_lev, ng, meth, 10, dim, 1, dim )
    
    ! Elements of (inverse metric tensor)*det(g)
    g11(1:ng) = du(2, 1:ng, 2)*du(2, 1:ng, 2) + du(1, 1:ng, 2)*du(1, 1:ng, 2)
    
    g22(1:ng) = du(2, 1:ng, 1)*du(2, 1:ng, 1) + du(1, 1:ng, 1)*du(1, 1:ng, 1)
    
    g12(1:ng) = -(du(2, 1:ng, 1)*du(2, 1:ng, 2) + du(1, 1:ng, 1)*du(1, 1:ng, 2))
    
    ! Control functions
    P1(1:ng) = g12(1:ng)*dtheta(1:ng, 1) + g22(1:ng)*dtheta(1:ng, 2)
    
    P2(1:ng) = -g11(1:ng)*dtheta(1:ng, 1) - g22(1:ng)*dtheta(1:ng, 2)
    
     DO ie = 1, dim
        shift = ng*(ie-1)
        DO je = 1, dim
            user_rhs( (shift+1):(ng+shift) ) = user_rhs( (shift+1):(ng+shift) ) + du(ie, 1:ng, je)*(g11(1:ng)*d2u(je, 1:ng, 1) + g22(1:ng)*d2u(je, 1:ng, 2) - 2.0_pr*g12(1:ng)*d_cross(je, 1:ng, 2)) !+ P1(1:ng)*du(ie, 1:ng, 1) + P2(1:ng)*du(ie, 1:ng, 2)
        END DO
        !user_rhs( (shift+1):(ng+shift) ) = g11(1:ng)*d2u(ie, 1:ng, 1) + g22(1:ng)*d2u(ie, 1:ng, 2) - 2.0_pr*g12(1:ng)*d_cross(ie, 1:ng, 2)
        user_rhs( (shift+1):(ng+shift) ) = -user_rhs( (shift+1):(ng+shift) )/SQRT(g11(1:ng)**2 + g22(1:ng)**2 + 2.0_pr*g12(1:ng)**2) !+ P1(1:ng)**2 + P2(1:ng)**2)
     END DO

    !user_rhs(1:ng) = -(du(2, 1:ng, 1)*(g11(1:ng)*d2u(1, 1:ng, 1) + g22(1:ng)*d2u(1, 1:ng, 2) + 2.0_pr*g12(1:ng)*d_cross(1, 1:ng, 2)) - du(1, 1:ng, 2)*(g11(1:ng)*d2u(2, 1:ng, 1) + g22(1:ng)*d2u(2, 1:ng, 2) + 2.0_pr*g12(1:ng)*d_cross(2, 1:ng, 2)))/SQRT(g11(1:ng)**2 + g22(1:ng)**2 + 2.0_pr*g12(1:ng)**2)
    
    !user_rhs((ng+1):(2*ng)) = -(du(1, 1:ng, 1)*(g11(1:ng)*d2u(2, 1:ng, 1) + g22(1:ng)*d2u(2, 1:ng, 2) + 2.0_pr*g12(1:ng)*d_cross(2, 1:ng, 2)) - du(2, 1:ng, 1)*(g11(1:ng)*d2u(1, 1:ng, 1) + g22(1:ng)*d2u(1, 1:ng, 2) + 2.0_pr*g12(1:ng)*d_cross(1, 1:ng, 2)))/SQRT(g11(1:ng)**2 + g22(1:ng)**2 + 2.0_pr*g12(1:ng)**2)
    
    IF (MAXVAL(u_integrated(1:ng,1)) .GE. 7) THEN
        PRINT *, 'Noooooooooooooooooooooooooooooooooooooooooooo'
        STOP
    END IF
    
  END FUNCTION user_rhs

  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs
    REAL (pr), DIMENSION (ng,ne) :: f
 
    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..
    user_Drhs=0.0_pr

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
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

  call input_real ('nu',nu,'stop', &
       ' nu: heat conduction coefficient')

  call input_real ('T_0',T_0,'stop', &
       ' T_0: initial temperature')

  call input_real ('T_1',T_1,'stop', &
       ' T_1: temperature at Xmin')

  END SUBROUTINE user_read_input

  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: t_zero
    INTEGER :: ie, je

  END SUBROUTINE user_additional_vars

  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag
  END SUBROUTINE user_scalar_vars

  SUBROUTINE user_scales(flag, use_default, u, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    use_default = .TRUE. 
  END SUBROUTINE user_scales

SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u
  use_default = .FALSE.
  cfl_out = 1.0_pr
  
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

! xPhys represents a massive of adaptive grid point where data of dimensionality di is stored
! di is a dimensionality of massive xPhys
! d is a dimensionality of space where interpolation is performed. d affects a choise of legitimate functions top_pointer and bootom_pointer
! method is for a method of interpolation. 'Lagr', 'Herm' are valid choises right now.
! top_pointer, bottom_pointer point on a function of the form for 3D (REAL, REAL, REAL, INTEGER, INTEGER) which returns REAL value
! first three REALs are coordinates in the logical domain, first INTEGER (from 1 to di) is a coordinate from massive xPhys, second INTEGER (from 1 to d) is a direction 
! again in the logical domain

SUBROUTINE transfinite_interpolation (xPhys, di, d, method, bottom_pointer, top_pointer, N_wavelets, Der_bottom, Der_top)
    IMPLICIT NONE
    INTEGER , INTENT(IN):: di, d
    REAL (pr), EXTERNAL, POINTER, INTENT(IN) :: top_pointer
    REAL (pr), EXTERNAL, POINTER, INTENT(IN) :: bottom_pointer
    REAL (pr), OPTIONAL, EXTERNAL, POINTER, INTENT(IN) :: Der_top
    REAL (pr), OPTIONAL, EXTERNAL, POINTER, INTENT(IN) :: Der_bottom
    REAL (pr), DIMENSION(N_wavelets, di), INTENT(INOUT) :: xPhys 
    CHARACTER (LEN = 4), INTENT(IN) :: method
    INTEGER, INTENT(IN) :: N_wavelets
    REAL (pr), DIMENSION(N_wavelets, di, d):: xPhys_b
    REAL (pr), DIMENSION(d+1) :: interp_error
    REAL (pr), DIMENSION(d+1) :: interp_error_two
    INTEGER :: ie, je
    
    SELECT CASE (method)
        
        CASE ('Lagr')
            
            SELECT CASE (d)
                
                CASE (1)
                    DO je = 1, di
                        DO ie = 1, N_wavelets
                            xPhys (ie, je) = top_pointer(x(ie,1) , 1, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), 1, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                        END DO
                    END DO
                
                CASE (2)
                
                    DO je = 1, di
                        DO ie = 1, N_wavelets
                            ! Interpolation along the first direction
                            xPhys_b (ie, je, 1) = top_pointer(x(ie, 1) , x(ie, 2), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), x(ie,2), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Unwanted term from the first interpolation (TOP)
                            interp_error(1) = top_pointer(x(ie, 1) , xyzlimits(2, 2), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(2, 2), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Unwanted term from the first interpolation (BOTTOM)
                            interp_error(2) = top_pointer(x(ie, 1) , xyzlimits(1, 2), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(1, 2), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Corrected interpolation along the second direction
                            xPhys_b (ie, je, 2) = ( top_pointer(x(ie, 1) , x(ie, 2), je, 2) - interp_error(1) )*(x(ie, 2) - xyzlimits(1, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2)) + ( bottom_pointer(x(ie, 1), x(ie,2), je, 2) - interp_error(2) )*(xyzlimits(2, 2) - x(ie, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2))
                        END DO
                    END DO
                    
                    xPhys = SUM(xPhys_b, 3)
                    
                CASE (3)
                
                    DO je = 1, di
                        DO ie = 1, N_wavelets
                            ! Interpolation along the first direction
                            xPhys_b (ie, je, 1) = top_pointer(x(ie, 1) , x(ie, 2), x(ie, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), x(ie,2), x(ie, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))

                            ! Unwanted term from the first interpolation (TOP2)
                            interp_error(1) = top_pointer(x(ie, 1) , xyzlimits(2, 2), x(ie, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(2, 2), x(ie, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Unwanted term from the first interpolation (BOTTOM2)
                            interp_error(2) = top_pointer(x(ie, 1) , xyzlimits(1, 2), x(ie, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(1, 2), x(ie, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Corrected interpolation along the second direction
                            xPhys_b (ie, je, 2) = ( top_pointer(x(ie, 1) , x(ie, 2), x(ie, 3), je, 2) - interp_error(1) )*(x(ie, 2) - xyzlimits(1, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2)) + ( bottom_pointer(x(ie, 1), x(ie,2), x(ie, 3), je, 2) - interp_error(2) )*(xyzlimits(2, 2) - x(ie, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2))

                            ! Unwanted term from the first interpolation (TOP3)
                            interp_error(1) = top_pointer(x(ie, 1) , x(ie, 2), xyzlimits(2, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), x(ie,2), xyzlimits(2, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Unwanted term from the first interpolation (BOTTOM3)
                            interp_error(2) = top_pointer(x(ie, 1) , x(ie, 2), xyzlimits(1, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), x(ie,2), xyzlimits(1, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))
                            
                            ! Unwanted term from the second interpolation (TOP3)
                            interp_error(3) = (top_pointer(x(ie, 1) , x(ie, 2), xyzlimits(2, 3), je, 2) - (top_pointer(x(ie, 1) , xyzlimits(2, 2), xyzlimits(2, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(2, 2), xyzlimits(2, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))) )*(x(ie, 2) - xyzlimits(1, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2)) + ( bottom_pointer(x(ie, 1), x(ie,2), xyzlimits(2, 3), je, 2) - (top_pointer(x(ie, 1) , xyzlimits(1, 2), xyzlimits(2, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(1, 2), xyzlimits(2, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))) )*(xyzlimits(2, 2) - x(ie, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2))
                            
                            ! Unwanted term from the second interpolation (BOTTOM3)
                            interp_error(4) = (top_pointer(x(ie, 1) , x(ie, 2), xyzlimits(1, 3), je, 2) - (top_pointer(x(ie, 1) , xyzlimits(2, 2), xyzlimits(1, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(2, 2), xyzlimits(1, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))) )*(x(ie, 2) - xyzlimits(1, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2)) + ( bottom_pointer(x(ie, 1), x(ie,2), xyzlimits(1, 3), je, 2) - (top_pointer(x(ie, 1) , xyzlimits(1, 2), xyzlimits(1, 3), je, 1)*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)) + bottom_pointer(x(ie, 1), xyzlimits(1, 2), xyzlimits(1, 3), je, 1)*(xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1))) )*(xyzlimits(2, 2) - x(ie, 2))/(xyzlimits(2, 2) - xyzlimits(1, 2))
                            
                            ! Two times corrected interpolation along the second direction
                            xPhys_b (ie, je, 3) = (top_pointer(x(ie, 1) , x(ie, 2), x(ie, 3), je, 3) - interp_error(1) - interp_error(3) )*(x(ie, 3) - xyzlimits(1, 3))/(xyzlimits(2, 3) - xyzlimits(1, 3)) + ( bottom_pointer(x(ie, 1) , x(ie, 2), x(ie, 3), je, 3) - interp_error(2) - interp_error(4) )*(xyzlimits(2, 3) - x(ie, 3))/(xyzlimits(2, 3) - xyzlimits(1, 3))
                        END DO
                    END DO
                    
                    xPhys = SUM(xPhys_b, 3)
                    
            END SELECT

        CASE ('Herm')
            
            IF (.NOT.(PRESENT(Der_top) .OR. PRESENT(Der_bottom))) THEN
                PRINT *, 'Derivatives are not specified'
                STOP
            END IF
            
            SELECT CASE (d)
            
                CASE (1)
                    DO je = 1, di
                        DO ie = 1, N_wavelets
                            xPhys (ie, je) = Der_bottom(x(ie,1), 1, 1)*(x(ie, 1) - xyzlimits(1, 1))*((xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) -xyzlimits(1, 1)))**2.0_pr + bottom_pointer(x(ie, 1), 1, 1)*(1.0_pr + 2.0_pr*(x(ie, 1) - xyzlimits(1, 1))/(xyzlimits(2, 1) - xyzlimits(1, 1)))*((xyzlimits(2, 1) - x(ie, 1))/(xyzlimits(2, 1) -xyzlimits(1, 1)))**2.0_pr + Der_top(x(ie, 1), 1, 1)*(x(ie, 1) - xyzlimits(2, 1))*((xyzlimits(1, 1) - x(ie, 1))/(xyzlimits(1, 1) -xyzlimits(2, 1)))**2.0_pr + top_pointer(x(ie, 1), 1, 1)*(1.0_pr + 2.0_pr*(x(ie, 1) - xyzlimits(2, 1))/(xyzlimits(1, 1) - xyzlimits(2, 1)))*((xyzlimits(1, 1) - x(ie, 1))/(xyzlimits(1, 1) -xyzlimits(2, 1)))**2.0_pr
                        END DO
                    END DO
                
                CASE (2)
                
                    DO je = 1, di
                        DO ie = 1, N_wavelets
                            xPhys_b (ie, je, 1) = 0

                            xPhys_b (ie, je, 2) = 0
                        END DO
                    END DO
                    
                    xPhys = SUM(xPhys_b, 3)
                
                CASE (3)
                    
                    DO je = 1, di
                        DO ie = 1, N_wavelets
                            xPhys_b (ie, je, 1) = 0

                            xPhys_b (ie, je, 2) = 0

                            xPhys_b (ie, je, 3) = 0
                        END DO
                    END DO
                    
                    xPhys = SUM(xPhys_b, 3)
                    
            END SELECT
    END SELECT
    
END SUBROUTINE transfinite_interpolation

FUNCTION top_rect(x, y, coord, dir) ! x in (0, 1), y in (0, 1) or (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x, y
    REAL (pr) :: top_rect
    IF (coord == 1 .AND. dir == 1) top_rect = 0.5_pr + 1.5_pr*y
    IF (coord == 1 .AND. dir == 2) top_rect = 0.5_pr + 1.5_pr*x
    
    IF (coord == 2 .AND. dir == 1) top_rect = (0.5_pr + 1.5_pr*y)/6.0_pr - 1.0_pr/12.0_pr
    IF (coord == 2 .AND. dir == 2) top_rect = - (0.5_pr + 1.5_pr*x)/6.0_pr + 7.0_pr/12.0_pr
END FUNCTION top_rect

FUNCTION bot_rect(x, y, coord, dir) ! x in (0, 1), y in (0, 1) or (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x, y
    REAL (pr) :: bot_rect
    IF (coord == 1 .AND. dir == 1) bot_rect = 0.5_pr*y
    IF (coord == 1 .AND. dir == 2) bot_rect = 0.5_pr*x
    
    IF (coord == 2 .AND. dir == 1) bot_rect = y
    IF (coord == 2 .AND. dir == 2) bot_rect = 0.0_pr
END FUNCTION bot_rect

FUNCTION top_circle(x, y, coord, dir) ! x in (-1, 1), y in (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y
    REAL (pr) :: top_circle
    
    IF (coord == 1 .AND. dir == 1) top_circle = SQRT(2.0_pr - y**2)
    IF (coord == 1 .AND. dir == 2) top_circle = x
    
    IF (coord == 2 .AND. dir == 1) top_circle = y
    IF (coord == 2 .AND. dir == 2) top_circle = SQRT(2.0_pr - x**2)
    
END FUNCTION top_circle

FUNCTION bot_circle(x, y, coord, dir) ! x in (-1, 1), y in (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x, y
    REAL (pr) :: bot_circle
    
    IF (coord == 1 .AND. dir == 1) bot_circle = -SQRT(2.0_pr - y**2)
    IF (coord == 1 .AND. dir == 2) bot_circle = x
    
    IF (coord == 2 .AND. dir == 1) bot_circle = y
    IF (coord == 2 .AND. dir == 2) bot_circle = -SQRT(2.0_pr - x**2)
    
END FUNCTION bot_circle

FUNCTION sphere_top(x, y, z, coord, dir) ! x in (-1, 1), y in (-1, 1), z in (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y, z
    REAL (pr) :: sphere_top
    IF (coord == 1 .AND. dir == 1) sphere_top = SQRT(3.0_pr)/SQRT(y**2 + z**2 + 1.0_pr)
    IF (coord == 1 .AND. dir == 2) sphere_top = x*SQRT(3.0_pr)/SQRT(x**2 + z**2 + 1.0_pr)
    IF (coord == 1 .AND. dir == 3) sphere_top = x*SQRT(3.0_pr)/SQRT(x**2 + y**2 + 1.0_pr)

    IF (coord == 2 .AND. dir == 1) sphere_top = y*SQRT(3.0_pr)/SQRT(z**2 + y**2 + 1.0_pr)
    IF (coord == 2 .AND. dir == 2) sphere_top = SQRT(3.0_pr)/SQRT(x**2 + z**2 + 1.0_pr)
    IF (coord == 2 .AND. dir == 3) sphere_top = y*SQRT(3.0_pr)/SQRT(x**2 + y**2 + 1.0_pr)
    
    IF (coord == 3 .AND. dir == 1) sphere_top = z*SQRT(3.0_pr)/SQRT(z**2 + y**2 + 1.0_pr)
    IF (coord == 3 .AND. dir == 2) sphere_top = z*SQRT(3.0_pr)/SQRT(x**2 + z**2 + 1.0_pr)
    IF (coord == 3 .AND. dir == 3) sphere_top = SQRT(3.0_pr)/SQRT(x**2 + y**2 + 1.0_pr)

END FUNCTION sphere_top

FUNCTION sphere_bot(x, y, z, coord, dir) ! x in (-1, 1), y in (-1, 1), z in (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y, z
    REAL (pr) :: sphere_bot
    IF (coord == 1 .AND. dir == 1) sphere_bot = -SQRT(3.0_pr)/SQRT(y**2 + z**2 + 1.0_pr)
    IF (coord == 1 .AND. dir == 2) sphere_bot = x*SQRT(3.0_pr)/SQRT(x**2 + z**2 + 1.0_pr)
    IF (coord == 1 .AND. dir == 3) sphere_bot = x*SQRT(3.0_pr)/SQRT(x**2 + y**2 + 1.0_pr)

    IF (coord == 2 .AND. dir == 1) sphere_bot = y*SQRT(3.0_pr)/SQRT(z**2 + y**2 + 1.0_pr)
    IF (coord == 2 .AND. dir == 2) sphere_bot = -SQRT(3.0_pr)/SQRT(x**2 + z**2 + 1.0_pr)
    IF (coord == 2 .AND. dir == 3) sphere_bot = y*SQRT(3.0_pr)/SQRT(x**2 + y**2 + 1.0_pr)
    
    IF (coord == 3 .AND. dir == 1) sphere_bot = z*SQRT(3.0_pr)/SQRT(z**2 + y**2 + 1.0_pr)
    IF (coord == 3 .AND. dir == 2) sphere_bot = z*SQRT(3.0_pr)/SQRT(x**2 + z**2 + 1.0_pr)
    IF (coord == 3 .AND. dir == 3) sphere_bot = -SQRT(3.0_pr)/SQRT(x**2 + y**2 + 1.0_pr)

END FUNCTION sphere_bot

FUNCTION top_cylinder(x, y, z, coord, dir) ! x in (-1, 1), y in (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y, z
    REAL (pr) :: top_cylinder
    
    IF (coord == 1 .AND. dir == 1) top_cylinder = 1.0_pr + (y**2-1.0_pr)*(z**2-1.0_pr)
    IF (coord == 1 .AND. dir == 2) top_cylinder = x
    IF (coord == 1 .AND. dir == 3) top_cylinder = x
    
    IF (coord == 2 .AND. dir == 1) top_cylinder = y
    IF (coord == 2 .AND. dir == 2) top_cylinder = 1.0_pr + (x**2-1.0_pr)*(z**2-1.0_pr)
    IF (coord == 2 .AND. dir == 3) top_cylinder = y

    IF (coord == 3 .AND. dir == 1) top_cylinder = z
    IF (coord == 3 .AND. dir == 2) top_cylinder = z
    IF (coord == 3 .AND. dir == 3) top_cylinder = 1.0_pr + (y**2-1.0_pr)*(x**2-1.0_pr)

END FUNCTION top_cylinder

FUNCTION bot_cylinder(x, y, z, coord, dir) ! x in (-1, 1), y in (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x, y, z
    REAL (pr) :: bot_cylinder
    
    IF (coord == 1 .AND. dir == 1) bot_cylinder = - (1.0_pr + (y**2-1.0_pr)*(z**2-1.0_pr))
    IF (coord == 1 .AND. dir == 2) bot_cylinder = x
    IF (coord == 1 .AND. dir == 3) bot_cylinder = x
    
    IF (coord == 2 .AND. dir == 1) bot_cylinder = y
    IF (coord == 2 .AND. dir == 2) bot_cylinder = - (1.0_pr + (x**2-1.0_pr)*(z**2-1.0_pr))
    IF (coord == 2 .AND. dir == 3) bot_cylinder = y
    
    IF (coord == 3 .AND. dir == 1) bot_cylinder = z
    IF (coord == 3 .AND. dir == 2) bot_cylinder = z
    IF (coord == 3 .AND. dir == 3) bot_cylinder = - (1.0_pr + (y**2-1.0_pr)*(x**2-1.0_pr))
    
END FUNCTION bot_cylinder

FUNCTION line_herm_top (x, coord, dir)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: x
    INTEGER, INTENT (IN) :: coord, dir
    REAL (pr) :: line_herm_top
    
    IF (coord == 1 .AND. dir == 1) line_herm_top = 1.0_pr 
    
END FUNCTION line_herm_top

FUNCTION line_herm_bottom (x, coord, dir)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: x
    INTEGER, INTENT (IN) :: coord, dir
    REAL (pr) :: line_herm_bottom
    
    IF (coord == 1 .AND. dir == 1) line_herm_bottom = -1.0_pr 
    
END FUNCTION line_herm_bottom

FUNCTION line_herm_top_der (x, coord, dir)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: x
    INTEGER, INTENT (IN) :: coord, dir
    REAL (pr) :: line_herm_top_der
    
    IF (coord == 1 .AND. dir == 1) line_herm_top_der = 0.2_pr 
    
END FUNCTION line_herm_top_der

FUNCTION line_herm_bottom_der (x, coord, dir)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: x
    INTEGER, INTENT (IN) :: coord, dir
    REAL (pr) :: line_herm_bottom_der
    
    IF (coord == 1 .AND. dir == 1) line_herm_bottom_der = 1.0_pr 
    
END FUNCTION line_herm_bottom_der

FUNCTION two_and_three_top (x, y, coord, dir) ! x, y in (0, 1)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: x, y
    INTEGER, INTENT(IN) :: coord, dir
    REAL (pr) :: two_and_three_top
    
    IF (coord == 1 .AND. dir == 1) two_and_three_top = 4.0_pr + 2.0_pr*y
    IF (coord == 1 .AND. dir == 2) two_and_three_top = 2.0_pr + 4.0_pr*x
    
    IF (coord == 2 .AND. dir == 1) two_and_three_top = 8.0_pr*y**3.0_pr - 2.0_pr
    IF (coord == 2 .AND. dir == 2) two_and_three_top = 4.0_pr + 2.0_pr*x
    
END FUNCTION two_and_three_top

FUNCTION two_and_three_bottom (x, y, coord, dir) ! x, y in (0, 1)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: x, y
    INTEGER, INTENT(IN) :: coord, dir
    REAL (pr) :: two_and_three_bottom    
    
    IF (coord == 1 .AND. dir == 1) two_and_three_bottom = 1.0_pr + y
    IF (coord == 1 .AND. dir == 2) two_and_three_bottom = 1.0_pr +3.0_pr*x
    
    IF (coord == 2 .AND. dir == 1) two_and_three_bottom = (1.0_pr + y)**2.0_pr
    IF (coord == 2 .AND. dir == 2) two_and_three_bottom = -3.0_pr*x + 1.0_pr
    
END FUNCTION two_and_three_bottom

FUNCTION theta_top (x, y, coord, dir)
    REAL (pr), INTENT(IN) :: x, y
    INTEGER, INTENT(IN) :: coord, dir
    REAL (pr) :: theta_top    
    
    IF (coord == 1 .AND. dir == 1) theta_top = ATAN(1.0_pr/(12.0_pr*y**2))
    IF (coord == 1 .AND. dir == 2) theta_top = ATAN(0.5_pr)
    
END FUNCTION theta_top

FUNCTION theta_bottom (x, y, coord, dir)
    REAL (pr), INTENT(IN) :: x, y
    INTEGER, INTENT(IN) :: coord, dir
    REAL (pr) :: theta_bottom    
    
    IF (coord == 1 .AND. dir == 1) theta_bottom = ATAN(0.5_pr/(1.0_pr + y))
    IF (coord == 1 .AND. dir == 2) theta_bottom = ATAN(-1.0_pr)
    
END FUNCTION theta_bottom

END MODULE user_case