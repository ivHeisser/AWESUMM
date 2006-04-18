
Go in user_read_input for some case (I do know which)

!CHANGE: create variable in user_case module and
! move all following case dependent variable to user_read_input e.g. x0,  alph, theta,  .....

  alph = eta
!!$  x0=0.15_pr; y0=0.07_pr; x1=0.06_pr; y1=0.07_pr
!!$  x0=0.0_pr; y0=0.0_pr; z0=0.0_pr; x1=0.1_pr; y1=0.1_pr; z1=0.1_pr
  x0=0.0_pr; y0=0.0_pr; z0=0.0_pr; x1=0.0_pr; y1=0.0_pr; z1=0.0_pr
!!$  x0=0.5_pr; y0=0.5_pr; x1=x0; y1=y0

  theta=theta/1.8e2_pr*pi
  theta1=theta1/1.8e2_pr*pi
---------------------------------------------------------------------

  !CHANGE: move it to case.f90 file user_pde()
  !scl is not allocated yet!!! DG.       scl =1.0_pr
  IF (ifn == 0 .OR. ifn == 2) THEN
     timescl=pi
     dt = dt/timescl
     dtmax = dtmax/timescl
     dtwrite = dtwrite/timescl
     tbeg = tbeg/timescl
     tend = tend/timescl
     nu   = nu/timescl
     nu1   = nu1/timescl
  END IF

--------------------------------------------------


!OLD setup_pde_meth2 . Case specific info for cylinder and sphere case is in this routine.

!
! setup for cases that use meth2 , ifn >= 10
!
 SUBROUTINE setup_pde_meth2 ( d )
  USE precision
  USE share_consts
  USE pde
  USE user_case
  IMPLICIT NONE
  REAL (pr) :: d !diameter of obstacle
  REAL (pr) :: f_N
  INTEGER :: i

PRINT *, '**********************Setting up PDE*****************'

  !--Obstacle parameters from Shiels et al. (2001)
  pi   = 2.0_pr * ASIN (1.0_pr) 
  rho  = d/2.0_pr                                    !--Cylinder radius
  mass = m_star * d**2 / 2.0_pr + pi * d**2 / 4.0_pr !--Mass - added mass
    ! note u0 is the imposed mean flow formerly called Uinf
  k0   = k_star * u0**2 / 2.0_pr                   !--Spring constant
  b    = b_star * u0 * d                           !--Damping
  IF( mass /= 0.0 ) THEN
     f_N  = SQRT (k0/mass) / (2.0_pr * pi)            ! f_N
  ELSE
     PRINT *,'In setup_pde_meth2(), mass == 0.0 so setting f_n = -1 ..'
     f_N  = -1
  END IF
  WRITE (6,'("m = ", es8.2, "  k = ", es8.2, "  b = ", es8.2, "  f_N = ", es8.2)') &
       mass, k0, b, f_N

  !--Calculate the components of the mean velocity
  ! commented out by Nicholas instructions: DG.  theta = theta/1.8e2_pr*pi
  Umn(1) = u0 * COS (theta)
  Umn(2) = u0 * SIN (theta)
  IF( dim == 3) Umn(3) = 0.0_pr

  

  n_integrated = dim
  n_time_levels = 3  !--3 time levels
  n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

  n_nonintegrated = 1 !--1 pressure at one time level
  n_var = n_var_time_levels + n_nonintegrated !--Total number of variables

  n_var_exact = dim !--One exact solution

  !--Allocate logical arrays 
  ALLOCATE (n_var_adapt(1:n_var,0:1) )
  ALLOCATE (n_var_exact_soln(1:n_var,0:1))
  ALLOCATE (n_var_save(1:n_var))
  ALLOCATE (n_var_adapt_index(1:n_var,0:1), n_var_exact_soln_index(1:n_var,0:1), n_var_save_index(1:n_var))
  n_var_adapt = .FALSE. ; n_var_exact_soln = .FALSE. ; n_var_save = .FALSE.
  n_var_adapt_index = 0; n_var_exact_soln_index = 0; n_var_save_index = 0
  ALLOCATE (u_variable_names(1:n_var) )
  ! blank out u_variable_names(ie)
  ! This line may cause a problem with Arnauds linux computer, not sure why?DG
  !u_variable_names(:)(1:LEN(u_variable_names(1))) = ' '

  !alternative
  u_variable_names(:) = ' '
  
  ! make format for writing 
  WRITE(u_variable_names_fmt,  '( ''( A'', I3.3 , '')'' )') u_variable_name_len

  !
  ! Fill in variable names for default variables for integration meth 2
  ! These may be changed in the call to the user specified routine
  !  user_setup_pde()
  !
  ! In integrated variables (3D)
  IF( dim == 3 ) THEN
  WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
  WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
  WRITE (u_variable_names(3), u_variable_names_fmt) 'Velocity_w_@t  '
  WRITE (u_variable_names(4), u_variable_names_fmt) 'Velocity_u_@tm1  '
  WRITE (u_variable_names(5), u_variable_names_fmt) 'Velocity_v_@tm1  '
  WRITE (u_variable_names(6), u_variable_names_fmt) 'Velocity_w_@tm1  '
  WRITE (u_variable_names(7), u_variable_names_fmt) 'Velocity_u_@tm2  '
  WRITE (u_variable_names(8), u_variable_names_fmt) 'Velocity_v_@tm2  '
  WRITE (u_variable_names(9), u_variable_names_fmt) 'Velocity_w_@tm2  '
  WRITE (u_variable_names(10), u_variable_names_fmt) 'Pressure  '
  ELSE IF(dim == 2) THEN
  WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
  WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
  WRITE (u_variable_names(3), u_variable_names_fmt) 'Velocity_u_@tm1  '
  WRITE (u_variable_names(4), u_variable_names_fmt) 'Velocity_v_@tm1  '
  WRITE (u_variable_names(5), u_variable_names_fmt) 'Velocity_u_@tm2  '
  WRITE (u_variable_names(6), u_variable_names_fmt) 'Velocity_v_@tm2  '
  WRITE (u_variable_names(7), u_variable_names_fmt) 'Pressure  '
  END IF

!!$  ! Adapt on the 3 velocity components
!!$  n_var_adapt(1:n_integrated,0) = .TRUE. !--Initially adapt on integrated variables at first time level
!!$  n_var_adapt(1:n_integrated,1) = .TRUE. !--After first time step adapt on 
!!$                                         !--integrated variables at first time level

  ! Only u and v component are non zero, example vortex array.
  n_var_adapt(1:2,0) = .TRUE. !--Initially adapt on integrated variables at first time level
  n_var_adapt(1:2,1) = .TRUE. !--After first time step adapt on 

!!$  ! Only u  component are non zero, example mixing layer.
!!$  n_var_adapt(1,0) = .TRUE. !--Initially adapt on integrated variables at first time level
!!$  n_var_adapt(1,1) = .TRUE. !--After first time step adapt on 

  n_var_exact_soln(1:n_integrated,0) = .TRUE.
  IF (ifn == Base_case_meth2+3) n_var_exact_soln(1:n_integrated,1) = .TRUE.

!!$  n_var_save(1:n_integrated) = .TRUE.
  n_var_save(1:n_var) = .TRUE.

  !--Time level counters for NS integration
  n0 = 1; n1 = n0+dim; n2 = n1+dim

  !Special cases
  if( ifn == 13 ) THEN
     n_var_adapt(1:2,0:1) = .TRUE. 
     n_var_adapt(3,0:1) = .FALSE. ! z component == 0 initially, do not adapt to it
     n_var_exact_soln(1:3,0:1) = .TRUE.

  END IF

  if( ifn == 100 ) THEN
     n_var_adapt = .FALSE. 
     n_var_adapt(1:3,0:1) = .TRUE. 
     n_var_exact_soln= .FALSE.
     Umn = 0.0_pr
  END IF

  ! Call the user defined routine user_setup_pde() to setup anything
  ! specific to the case being run
  IF( ifn == 999 ) THEN
     call  user_setup_pde()
  END IF

  ! Set the maximum number of components for which we have an exact solution
  n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )
PRINT *, 'n_integrated = ',n_integrated 
PRINT *, 'n_time_levels = ',n_time_levels
PRINT *, 'n_var_time_levels = ',n_var_time_levels 
PRINT *, 'n_var = ',n_var 
PRINT *, 'n_var_exact = ',n_var_exact 
PRINT *, '*******************Variable Names*******************'
DO i = 1,n_var
   WRITE (*, u_variable_names_fmt) u_variable_names(i)
END DO
PRINT *, '****************************************************'

END SUBROUTINE 

---------------------------------------------
