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
    INTEGER  , INTENT (INOUT) :: iter
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var), scl_fltwt, y
    REAL (pr), INTENT (IN) :: t_local

	! 3D

	!REAL (pr), EXTERNAL, POINTER :: top_p => sphere_top
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => sphere_bot

	!REAL (pr), EXTERNAL, POINTER :: top_p => top_3Dstretching
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => bot_3Dstretching

	! 2D

    !REAL (pr), EXTERNAL, POINTER :: top_p => top_circle
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => bot_circle

    !REAL (pr), EXTERNAL, POINTER :: top_p => two_and_three_top
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => two_and_three_bottom

	!REAL (pr), EXTERNAL, POINTER :: top_p => bot_rect
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => top_rect

	!REAL (pr), EXTERNAL, POINTER :: top_p => top_sandglass_pipe
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => bot_sandglass_pipe

	!REAL (pr), EXTERNAL, POINTER :: top_p => top_asymmetric_pipe
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => bot_asymmetric_pipe

	! 2D periodic

	!REAL (pr), EXTERNAL, POINTER :: top_p => top_superformula
    !REAL (pr), EXTERNAL, POINTER :: bottom_p => bot_superformula

	REAL (pr), EXTERNAL, POINTER :: top_p => top_superformula
    REAL (pr), EXTERNAL, POINTER :: bottom_p => bot_superformula

	CALL TI(u(1:nwlt, 1:dim), 1, bottom_p, top_p, nwlt)
	CALL polar_transform(u(1:nwlt, 1:dim), dim, nwlt)

    !CALL TI(u(1:nwlt, 1:dim), dim, bottom_p, top_p, nwlt)
	!CALL polar_transform(u(1:nwlt, 1:dim), dim, nwlt)
    
  END SUBROUTINE user_initial_conditions

  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u
    
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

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
    
    user_rhs = 0.0_pr
    
  END FUNCTION user_rhs

  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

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

SUBROUTINE polar_transform(xPhys, d, N_wavelets)
    IMPLICIT NONE
    INTEGER , INTENT(IN):: d
    INTEGER, INTENT(IN) :: N_wavelets
    REAL (pr), DIMENSION(N_wavelets, d), INTENT(INOUT) :: xPhys
    REAL (pr) :: phi, rho
	INTEGER :: ie
	
	pi = 4.0_pr*ATAN(1.0_pr)

	IF (d == 2) THEN

		DO ie = 1, N_wavelets
			phi = xPhys(ie, 1)
			rho = xPhys(ie, 2)
			xPhys(ie, 1) = COS(phi*2.0_pr*pi) - rho*SIN(phi*2.0_pr*pi)
			xPhys(ie, 2) = SIN(phi*2.0_pr*pi) + rho*COS(phi*2.0_pr*pi)
		END DO

	ELSE

		PRINT *, 'For 2D case only!'
		STOP

	END IF

END SUBROUTINE polar_transform

! xPhys represents a massive of adaptive grid point where data of dimensionality d is stored
! d is a dimensionality of space where interpolation is performed. d affects a choise of legitimate functions top_pointer and bootom_pointer
! method is for a method of interpolation. 'Lagr', 'Herm' are valid choises right now.
! top_pointer, bottom_pointer point on a function of the form for 3D (REAL, REAL, REAL, INTEGER, INTEGER) which returns REAL value
! first three REALs are coordinates in the logical domain, first INTEGER (from 1 to di) is a coordinate from massive xPhys, second INTEGER (from 1 to d) is a direction 
! again in the logical domain

SUBROUTINE TI(xPhys, d, bot_pointer, top_pointer, N_wavelets, Der_bottom, Der_top)
    IMPLICIT NONE
    INTEGER , INTENT(IN):: d
    REAL (pr), EXTERNAL, POINTER, INTENT(IN) :: top_pointer
    REAL (pr), EXTERNAL, POINTER, INTENT(IN) :: bot_pointer
    REAL (pr), OPTIONAL, EXTERNAL, POINTER, INTENT(IN) :: Der_top
    REAL (pr), OPTIONAL, EXTERNAL, POINTER, INTENT(IN) :: Der_bottom
    REAL (pr), DIMENSION(N_wavelets, d), INTENT(INOUT) :: xPhys
    INTEGER, INTENT(IN) :: N_wavelets
    REAL (pr), DIMENSION(N_wavelets, d, d):: xPhys_b
    REAL (pr), DIMENSION(2) :: int_er2
    REAL (pr), DIMENSION(d+1) :: int_er
	REAL (pr) :: xx, yy, zz, x_min, x_max, y_min, y_max, z_min, z_max
	REAL (pr) :: Pr_top_x, Pr_bot_x, Pr_top_y, Pr_bot_y, Pr_top_z, Pr_bot_z
    INTEGER :: ie, je
    
            
   	SELECT CASE (d)
                
    	CASE (1)
        	DO je = 1, d
            	DO ie = 1, N_wavelets

					xx = x(ie, 1)
					x_min = xyzlimits(1, 1)
					x_max = xyzlimits(2, 1)
					Pr_top_x = (xx - x_min)/(x_max - x_min)
					Pr_bot_x = (x_max - xx)/(x_max - x_min)

                	xPhys(ie, je) = top_pointer(xx, 1, 1)*Pr_top_x + bot_pointer(xx, 1, 1)*Pr_bot_x
                END DO
            END DO
                
         CASE (2)      
         	DO je = 1, d
            	DO ie = 1, N_wavelets

					xx = x(ie, 1)
					x_min = xyzlimits(1, 1)
					x_max = xyzlimits(2, 1)
					Pr_top_x = (xx - x_min)/(x_max - x_min)
					Pr_bot_x = (x_max - xx)/(x_max - x_min)

					yy = x(ie, 2)
					y_min = xyzlimits(1, 2)
					y_max = xyzlimits(2, 2)
					Pr_top_y = (yy - y_min)/(y_max - y_min)
					Pr_bot_y = (y_max - yy)/(y_max - y_min)

					! Interpolation along the first direction
					xPhys_b(ie, je, 1) = top_pointer(xx, yy, je, 1)*Pr_top_x + bot_pointer(xx, yy, je, 1)*Pr_bot_x
                            
					! Unwanted term from the first interpolation (TOP)
					int_er(1) = top_pointer(xx, y_max, je, 1)*Pr_top_x + bot_pointer(xx, y_max, je, 1)*Pr_bot_x
                            
					! Unwanted term from the first interpolation (BOTTOM)
					int_er(2) = top_pointer(xx, y_min, je, 1)*Pr_top_x + bot_pointer(xx, y_min, je, 1)*Pr_bot_x
                            
					! Corrected interpolation along the second direction
					xPhys_b(ie, je, 2) = (top_pointer(xx, yy, je, 2) - int_er(1))*Pr_top_y + &
											(bot_pointer(xx, yy, je, 2) - int_er(2))*Pr_bot_y

				END DO
			END DO
                    
		xPhys = SUM(xPhys_b, 3)
                    
		CASE (3)
			DO je = 1, d
				DO ie = 1, N_wavelets

					xx = x(ie, 1)
					x_min = xyzlimits(1, 1)
					x_max = xyzlimits(2, 1)
					Pr_top_x = (xx - x_min)/(x_max - x_min)
					Pr_bot_x = (x_max - xx)/(x_max - x_min)

					yy = x(ie, 2)
					y_min = xyzlimits(1, 2)
					y_max = xyzlimits(2, 2)
					Pr_top_y = (yy - y_min)/(y_max - y_min)
					Pr_bot_y = (y_max - yy)/(y_max - y_min)

					zz = x(ie, 3)
					z_min = xyzlimits(1, 3)
					z_max = xyzlimits(2, 3)
					Pr_top_z = (zz - z_min)/(z_max - z_min)
					Pr_bot_z = (z_max - zz)/(z_max - z_min)

					! Interpolation along the first direction
					xPhys_b (ie, je, 1) = top_pointer(xx, yy, zz, je, 1)*Pr_top_x + bot_pointer(xx, yy, zz, je, 1)*Pr_bot_x

					! Unwanted term from the first interpolation (TOP2)
					int_er(1) = top_pointer(xx, y_max, zz, je, 1)*Pr_top_x + bot_pointer(xx, y_max, zz, je, 1)*Pr_bot_x
                            
					! Unwanted term from the first interpolation (BOTTOM2)
					int_er(2) = top_pointer(xx, y_min, zz, je, 1)*Pr_top_x + bot_pointer(xx, y_min, zz, je, 1)*Pr_bot_x
                            
					! Corrected interpolation along the second direction
					xPhys_b (ie, je, 2) = (top_pointer(xx, yy, zz, je, 2) - int_er(1))*Pr_top_y + &
											(bot_pointer(xx, yy, zz, je, 2) - int_er(2))*Pr_bot_y

					! Unwanted term from the first interpolation (TOP3)
					int_er(1) = top_pointer(xx, yy, z_max, je, 1)*Pr_top_x + bot_pointer(xx, yy, z_max, je, 1)*Pr_bot_x
                            
					! Unwanted term from the first interpolation (BOTTOM3)
					int_er(2) = top_pointer(xx, yy, z_min, je, 1)*Pr_top_x + bot_pointer(xx, yy, z_min, je, 1)*Pr_bot_x
                            
					! Unwanted term from the second interpolation (TOP3)
					int_er2(1) = top_pointer(xx, y_max, z_max, je, 1)*Pr_top_x + bot_pointer(xx, y_max, z_max, je, 1)*Pr_bot_x
					int_er2(2) = top_pointer(xx, y_min, z_max, je, 1)*Pr_top_x + bot_pointer(xx, y_min, z_max, je, 1)*Pr_bot_x
					int_er(3) = (top_pointer(xx, yy, z_max, je, 2) - int_er2(1))*Pr_top_y + &
											(bot_pointer(xx, yy, z_max, je, 2) - int_er2(2))*Pr_bot_y
                            
					! Unwanted term from the second interpolation (BOTTOM3)
					int_er2(1) = top_pointer(xx, y_max, z_min, je, 1)*Pr_top_x + bot_pointer(xx, y_max, z_min, je, 1)*Pr_bot_x
					int_er2(2) = top_pointer(xx, y_min, z_min, je, 1)*Pr_top_x + bot_pointer(xx, y_min, z_min, je, 1)*Pr_bot_x
					int_er(4) = (top_pointer(xx, yy, z_min, je, 2) - int_er2(1))*Pr_top_y + &
											(bot_pointer(xx, yy, z_min, je, 2) - int_er2(2))*Pr_bot_y
                            
					! Two times corrected interpolation along the second direction
					xPhys_b (ie, je, 3) = (top_pointer(xx, yy, zz, je, 3) - int_er(1) - int_er(3))*Pr_top_z + &
											(bot_pointer(xx, yy, zz, je, 3) - int_er(2) - int_er(4))*Pr_bot_z
				END DO
			END DO
                    
		xPhys = SUM(xPhys_b, 3)
                    
	END SELECT
    
END SUBROUTINE TI

FUNCTION 1dtop(x, coord, dir) ! first coord is periodic
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y_in
	REAL (pr) :: y, a, b, m1, m2, n1, n2, n3
    REAL (pr) :: 1dtop
	
	a = 1.0_pr
	b = 1.0_pr
	m1 = 4.0_pr
	m2 = 4.0_pr
	n1 = 12.0_pr
	n2 = 15.0_pr
	n3 = 15.0_pr

	y = y_in

	IF (coord == 1 .AND. dir == 1) 1dtop = 1.0_pr
    IF (coord == 1 .AND. dir == 2) 1dtop = x
    
END FUNCTION 1dtop

FUNCTION 1dbot(x, coord, dir) ! first coord is periodic
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y_in
	REAL (pr) :: y, a, b, m1, m2, n1, n2, n3
    REAL (pr) :: 1dbot
	
	a = 1.0_pr
	b = 1.0_pr
	m1 = 4.0_pr
	m2 = 4.0_pr
	n1 = 12.0_pr
	n2 = 15.0_pr
	n3 = 15.0_pr

	y = y_in

    IF (coord == 1 .AND. dir == 1) 1dbot = 0.0_pr
    IF (coord == 1 .AND. dir == 2) 1dbot = x
    
END FUNCTION 1dbot


FUNCTION top_superformula(x, y_in, coord, dir) ! first coord is periodic
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y_in
	REAL (pr) :: y, a, b, m1, m2, n1, n2, n3
    REAL (pr) :: top_superformula
	
	a = 1.0_pr
	b = 1.0_pr
	m1 = 4.0_pr
	m2 = 4.0_pr
	n1 = 12.0_pr
	n2 = 15.0_pr
	n3 = 15.0_pr

	y = y_in

	IF (coord == 1 .AND. dir == 1) top_superformula = 1.0_pr
    IF (coord == 1 .AND. dir == 2) top_superformula = x
    
    IF (coord == 2 .AND. dir == 1) top_superformula = y
    IF (coord == 2 .AND. dir == 2) top_superformula = 1.0_pr
    
    !IF (coord == 1 .AND. dir == 1) top_superformula = 2.0_pr*pi
    !IF (coord == 1 .AND. dir == 2) top_superformula = x
    
    !IF (coord == 2 .AND. dir == 1) top_superformula = (1.0_pr - y/3.0_pr)*((COS(m1*x/4.0_pr)/a)**n2 + (SIN(m2*x/4.0_pr)/b)**n3)**(-1.0_pr/n1) + y
    !IF (coord == 2 .AND. dir == 2) top_superformula = 3.0_pr
    
END FUNCTION top_superformula

FUNCTION bot_superformula(x, y_in, coord, dir) ! first coord is periodic
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y_in
	REAL (pr) :: y, a, b, m1, m2, n1, n2, n3
    REAL (pr) :: bot_superformula
	
	a = 1.0_pr
	b = 1.0_pr
	m1 = 4.0_pr
	m2 = 4.0_pr
	n1 = 12.0_pr
	n2 = 15.0_pr
	n3 = 15.0_pr

	y = y_in

    IF (coord == 1 .AND. dir == 1) bot_superformula = 0.0_pr
    IF (coord == 1 .AND. dir == 2) bot_superformula = x
    
    IF (coord == 2 .AND. dir == 1) bot_superformula = y
    IF (coord == 2 .AND. dir == 2) bot_superformula = 0.0_pr
    
    !IF (coord == 1 .AND. dir == 1) bot_superformula = 0.0_pr
    !IF (coord == 1 .AND. dir == 2) bot_superformula = x
    
    !IF (coord == 2 .AND. dir == 1) bot_superformula = (1.0_pr - y/3.0_pr)*((COS(m1*x/4.0_pr)/a)**n2 + (SIN(m2*x/4.0_pr)/b)**n3)**(-1.0_pr/n1) + y
    !IF (coord == 2 .AND. dir == 2) bot_superformula = ((COS(m1*x/4.0_pr)/a)**n2 + (SIN(m2*x/4.0_pr)/b)**n3)**(-1.0_pr/n1)
    
END FUNCTION bot_superformula


FUNCTION top_asymmetric_pipe(x_in, y, coord, dir) ! x in (0, 1), y in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x_in, y
    REAL (pr) :: top_asymmetric_pipe, x, delta, width, p, x_max, x_min
	delta = 0.4_pr
	width = 2.0_pr
	p = 2.0_pr
	x_max = 1.0_pr
	x_min = -1.5_pr
	x = x_min*(1.0_pr - x_in) + x_max*x_in

    IF (coord == 1 .AND. dir == 1) top_asymmetric_pipe = 1.0_pr
    IF (coord == 1 .AND. dir == 2) top_asymmetric_pipe = x
    
    IF (coord == 2 .AND. dir == 1) top_asymmetric_pipe = (2.0_pr*width*x_max**p*EXP(-width*x_max**2)/(p*(p-1.0_pr)) + delta/2.0_pr)*y - &
														(2.0_pr*width*x_max**p*EXP(-width*x_max**2)/(p*(p-1.0_pr)) + delta/2.0_pr)*(1.0_pr - y)
    IF (coord == 2 .AND. dir == 2) THEN
		
		IF (x < 0) top_asymmetric_pipe =  (1.0_pr - EXP(-width*x**2) + delta/2.0_pr)
		
		IF (x >= 0) top_asymmetric_pipe = (2.0_pr*width*x**p*EXP(-width*x)/(p*(p-1.0_pr)) + delta/2.0_pr)		
		
	END IF
END FUNCTION top_asymmetric_pipe

FUNCTION bot_asymmetric_pipe(x_in, y, coord, dir) ! x in (0, 1), y in (0, 1) or (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x_in, y
    REAL (pr) :: bot_asymmetric_pipe, x, delta, width, p, x_max, x_min
	delta = 0.4_pr
	width = 2.0_pr
	p = 2.0_pr
	x_max = 1.0_pr
	x_min = -1.5_pr
	x = x_min*(1.0_pr - x_in) + x_max*x_in

    IF (coord == 1 .AND. dir == 1) bot_asymmetric_pipe = -1.0_pr
    IF (coord == 1 .AND. dir == 2) bot_asymmetric_pipe = x
    
    IF (coord == 2 .AND. dir == 1) bot_asymmetric_pipe = (1.0_pr - EXP(-width*x_min**2) + delta/2.0_pr)*y - &
															(1.0_pr - EXP(-width*x_min**2) + delta/2.0_pr)*(1.0_pr - y)
        IF (coord == 2 .AND. dir == 2) THEN
		
		IF (x < 0) bot_asymmetric_pipe =  -(1.0_pr - EXP(-width*x**2) + delta/2.0_pr)
		
		IF (x >= 0) bot_asymmetric_pipe = -(2.0_pr*width*x**p*EXP(-width*x)/(p*(p-1.0_pr)) + delta/2.0_pr)		
		
	END IF
END FUNCTION bot_asymmetric_pipe

FUNCTION top_sandglass_pipe(x_in, y, coord, dir) ! x in (0, 1), y in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x_in, y
    REAL (pr) :: top_sandglass_pipe, x, delta, width
	delta = 0.4_pr
	width = 3.0_pr
	x = 2.0_pr*(x_in - 0.5_pr)

    IF (coord == 1 .AND. dir == 1) top_sandglass_pipe = 1.0_pr
    IF (coord == 1 .AND. dir == 2) top_sandglass_pipe = x
    
    IF (coord == 2 .AND. dir == 1) top_sandglass_pipe = (1.0_pr - EXP(-width) + delta/2.0_pr)*y - &
															(1.0_pr - EXP(-width) + delta/2.0_pr)*(1.0_pr - y)
    IF (coord == 2 .AND. dir == 2) top_sandglass_pipe = (1.0_pr - EXP(-width*x**2) + delta/2.0_pr)
END FUNCTION top_sandglass_pipe

FUNCTION bot_sandglass_pipe(x_in, y, coord, dir) ! x in (0, 1), y in (0, 1) or (-1, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x_in, y
    REAL (pr) :: bot_sandglass_pipe, x, delta, width
	delta = 0.4_pr
	width = 3.0_pr
	x = 2.0_pr*(x_in - 0.5_pr)

    IF (coord == 1 .AND. dir == 1) bot_sandglass_pipe = -1.0_pr
    IF (coord == 1 .AND. dir == 2) bot_sandglass_pipe = x
    
    IF (coord == 2 .AND. dir == 1) bot_sandglass_pipe = (1.0_pr - EXP(-width) + delta/2.0_pr)*y - &
															(1.0_pr - EXP(-width) + delta/2.0_pr)*(1.0_pr - y)
    IF (coord == 2 .AND. dir == 2) bot_sandglass_pipe = -(1.0_pr - EXP(-width*x**2) + delta/2.0_pr)
END FUNCTION bot_sandglass_pipe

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

FUNCTION top_circle(x_in, y_in, coord, dir) ! x in (0, 1), y in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x_in, y_in
	REAL (pr) :: x, y
    REAL (pr) :: top_circle

	x = 2.0_pr*(x_in - 0.5_pr)
	y = 2.0_pr*(y_in - 0.5_pr)
    
    IF (coord == 1 .AND. dir == 1) top_circle = SQRT(2.0_pr - y**2)
    IF (coord == 1 .AND. dir == 2) top_circle = x
    
    IF (coord == 2 .AND. dir == 1) top_circle = y
    IF (coord == 2 .AND. dir == 2) top_circle = SQRT(2.0_pr - x**2)
    
END FUNCTION top_circle

FUNCTION bot_circle(x_in, y_in, coord, dir) ! x in (0, 1), y in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x_in, y_in
	REAL (pr) :: x, y
    REAL (pr) :: bot_circle

	x = 2.0_pr*(x_in - 0.5_pr)
	y = 2.0_pr*(y_in - 0.5_pr)
    
    IF (coord == 1 .AND. dir == 1) bot_circle = -SQRT(2.0_pr - y**2)
    IF (coord == 1 .AND. dir == 2) bot_circle = x
    
    IF (coord == 2 .AND. dir == 1) bot_circle = y
    IF (coord == 2 .AND. dir == 2) bot_circle = -SQRT(2.0_pr - x**2)
    
END FUNCTION bot_circle

FUNCTION sphere_top(x_in, y_in, z_in, coord, dir) ! x in (0, 1), y in (0, 1), z in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x_in, y_in, z_in
    REAL (pr) :: sphere_top
	REAL (pr) :: x, y, z

	x = 2.0_pr*(x_in - 0.5)
	y = 2.0_pr*(y_in - 0.5)
	z = 2.0_pr*(z_in - 0.5)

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

FUNCTION sphere_bot(x_in, y_in, z_in, coord, dir) ! x in (0, 1), y in (0, 1), z in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x_in, y_in, z_in
    REAL (pr) :: sphere_bot
	REAL (pr) :: x, y, z

	x = 2.0_pr*(x_in - 0.5)
	y = 2.0_pr*(y_in - 0.5)
	z = 2.0_pr*(z_in - 0.5)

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

FUNCTION top_3Dstretching(x, y, z, coord, dir) ! x in (0, 1), y in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  dir, coord
    REAL (pr), INTENT(IN) :: x, y, z
    REAL (pr) :: top_3Dstretching, a
	a = 9.0_pr
    
    IF (coord == 1 .AND. dir == 1) top_3Dstretching = TANH(a*0.5_pr)
    IF (coord == 1 .AND. dir == 2) top_3Dstretching = TANH(a*(x-0.5_pr))
    IF (coord == 1 .AND. dir == 3) top_3Dstretching = TANH(a*(x-0.5_pr))
    
    IF (coord == 2 .AND. dir == 1) top_3Dstretching = TANH(a*(y-0.5_pr))
    IF (coord == 2 .AND. dir == 2) top_3Dstretching = TANH(a*0.5_pr)
    IF (coord == 2 .AND. dir == 3) top_3Dstretching = TANH(a*(y-0.5_pr))

    IF (coord == 3 .AND. dir == 1) top_3Dstretching = TANH(a*(z-0.5_pr))
    IF (coord == 3 .AND. dir == 2) top_3Dstretching = TANH(a*(z-0.5_pr))
    IF (coord == 3 .AND. dir == 3) top_3Dstretching = TANH(a*0.5_pr)

END FUNCTION top_3Dstretching

FUNCTION bot_3Dstretching(x, y, z, coord, dir) ! x in (0, 1), y in (0, 1)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, coord
    REAL (pr), INTENT(IN) :: x, y, z
    REAL (pr) :: bot_3Dstretching, a
	a = 9.0_pr
    
    IF (coord == 1 .AND. dir == 1) bot_3Dstretching = TANH(-a*0.5_pr)
    IF (coord == 1 .AND. dir == 2) bot_3Dstretching = TANH(a*(x-0.5_pr))
    IF (coord == 1 .AND. dir == 3) bot_3Dstretching = TANH(a*(x-0.5_pr))
    
    IF (coord == 2 .AND. dir == 1) bot_3Dstretching = TANH(a*(y-0.5_pr))
    IF (coord == 2 .AND. dir == 2) bot_3Dstretching = TANH(-a*0.5_pr)
    IF (coord == 2 .AND. dir == 3) bot_3Dstretching = TANH(a*(y-0.5_pr))
    
    IF (coord == 3 .AND. dir == 1) bot_3Dstretching = TANH(a*(z-0.5_pr))
    IF (coord == 3 .AND. dir == 2) bot_3Dstretching = TANH(a*(z-0.5_pr))
    IF (coord == 3 .AND. dir == 3) bot_3Dstretching = TANH(-a*0.5_pr)
    
END FUNCTION bot_3Dstretching

FUNCTION two_and_three_top(x, y, coord, dir) ! x, y in (0, 1)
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

END MODULE user_case
