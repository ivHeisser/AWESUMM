MODULE user_case
  ! CASE 2/3 D channel periodic in x-direction and if dim=3 in z-derection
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
  USE debug_vars
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array

  REAL (pr) :: nu     ! kinematic viscosity (1/Re)heat conduction
  REAL (pr) :: T_0    ! Temperature of the top wall + initial temperature
  REAL (pr) :: T_1    ! Temperature of the lower wall
  INTEGER, PARAMETER :: Tdim = 1
CONTAINS

  !
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exeact solution exists to compare to during the run.
  ! We also set the variable names that are used when the result files are written.
  !
  ! The following variables must be setup in this routine:
  !
  !
  ! n_integrated     ! first n_integrated eqns will be acted on for time integration
  ! n_var_additional ! 
  ! n_var
  !
  !
  !
  !
  SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'Pseudo-Transient solution for elliptic grid generation'
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 2
    !n_time_levels = 1  !--3 time levels

    !n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 0 !-- heat flux pressure
    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0 !--One exact solution for u,v,w

    n_var_pressure  = n_integrated  !pressure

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
    IF( dim == 2 ) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt) 'X  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'Y '
    ELSE
       PRINT *, 'Case only set up for dim = 2'
       STOP
    END IF

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapt on integrated variables at first time level

    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 

    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_integrated,0) = .TRUE.  
    
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_integrated,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize
    n_var_exact_soln(1:n_integrated,0:1) = .FALSE.

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:n_var) = .TRUE. ! save all for restarting code

    !
    !--Time level counters for NS integration
    !   Used for integration meth2
    ! n0 is current time step
    ! n1 is t_n-1 time step
    ! n2 is t_n-2 time step
    !
    !n0 = 1; n1 = n0+dim; n2 = n1+dim

    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = 0!MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array of we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr


    Umn = 0.0_pr !set up here if mean quantities are not zero and used in scales or equation

    IF (verb_level.GT.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 
     !  PRINT *, 'n_time_levels = ',n_time_levels
     !  PRINT *, 'n_var_time_levels = ',n_var_time_levels 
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
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    REAL (pr) :: t_zero
    INTEGER :: i
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr) :: t_zero, scl_u(ne_local)
    INTEGER :: i, ie, idim
    INTEGER :: clip(nlocal) 
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    LOGICAL, SAVE :: grid_initialized = .FALSE.


    IF(  .NOT.(grid_initialized) ) THEN
       PRINT *, "Initialize Grid"
       DO idim = 1,dim
          u(:,idim) = x(:,idim) + 0.01_pr
       END DO
       grid_initialized = .TRUE.
    END IF

    clip = 0 !no clipping for Dirichlet BC
    scl_u = 1.0_pr
    f(:,1:dim) =   Laplace_rhs ( u(:,1:dim), nlocal, dim, HIGH_ORDER) 
    CALL Linsolve (u(:,1:dim), f(:,1:dim) , tol2, nlocal, dim, clip, Laplace, Laplace_diag, SCL=scl_u)  !

!    u(:,1:dim) = x(:,1:dim)

!    DO ie = 1, ne_local
!       !--Go through all Boundary points that are specified
!       i_p_face(0) = 1
!       DO i=1,dim
!          i_p_face(i) = i_p_face(i-1)*3
!       END DO
!       DO face_type = 0, 3**dim - 1
!          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!             IF(nloc > 0 ) THEN 
!                IF ( ie .EQ. 2 ) THEN
!                   IF ( face(1) .EQ. 1 ) THEN
!                      u(iloc(1:nloc),ie) = (1 + ( xyzlimits(2,1) - xyzlimits(1,1) )*0.1_pr/( xyzlimits(1,2) - xyzlimits(2,2) ))*( x(iloc(1:nloc),ie) - xyzlimits(2,2) ) + xyzlimits(2,2)
!                   ELSE IF ( face(2) .EQ. -1 ) THEN
!                      u(iloc(1:nloc),ie) = xyzlimits(1,2) + ( x(iloc(1:nloc),1) - xyzlimits(1,1) )* 0.1_pr
!                   ELSE
!                      u(iloc(1:nloc),ie) = x(iloc(1:nloc),ie)
!                   END IF
!                ELSE
!                   u(iloc(1:nloc),ie) = x(iloc(1:nloc),ie)
!                END IF
!             END IF
!          END IF
!       END DO
!    END DO

    PRINT *, 'Writing ASCII file'

    OPEN( UNIT=134, FILE='output.dat', ACTION='WRITE', FORM='FORMATTED',STATUS='REPLACE' )

    DO i = 1,nlocal
       WRITE(134,'(E12.5,A,E12.5,A,E12.5,A,E12.5)') x(i,1),',', x(i,2),',', u(i,1),',',  u(i,2)
    END DO

    CLOSE(134)


    PRINT *, 'Done' 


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

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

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
                Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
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

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !BC for both 2D and 3D cases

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
                Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                !Dirichlet conditions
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

    INTEGER :: i, ie, ii, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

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
                IF ( ie .EQ. 2 ) THEN
                   IF ( face(1) .EQ. 1 ) THEN
                      rhs(shift+iloc(1:nloc)) = (1 + ( xyzlimits(2,1) - xyzlimits(1,1) )*0.1_pr/( xyzlimits(1,2) - xyzlimits(2,2) ))*( x(iloc(1:nloc),ie) - xyzlimits(2,2) ) + xyzlimits(2,2)
                   ELSE IF ( face(2) .EQ. -1 ) THEN
                      rhs(shift+iloc(1:nloc)) = xyzlimits(1,2) + ( x(iloc(1:nloc),1) - xyzlimits(1,1) )* 0.1_pr
                   ELSE
                      rhs(shift+iloc(1:nloc)) = x(iloc(1:nloc),ie)
                   END IF
                ELSE
                   rhs(shift+iloc(1:nloc)) = x(iloc(1:nloc),ie)
                END IF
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
    INTEGER, PARAMETER :: ne = 2
    INTEGER, DIMENSION(ne) :: clip 


  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal)         :: alpha, beta, gam
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)

    ! X
    shift=(1-1)*nlocal
    Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = SUM( d2u(1,:,1:dim), DIM=2 ) 

    ! Y
    shift=(2-1)*nlocal
    Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = SUM( d2u(2,:,1:dim), DIM=2 )  

    ! Boundary points
    DO ie = 1, ne_local
       shift=(ie-1)*nlocal

!!$       PRINT *,'Laplace: ', MINVAL(ABS(Laplace)), MAXVAL(ABS(Laplace))
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
!!$    PRINT *,'Laplace_BC: ', MINVAL(ABS(Laplace)), MAXVAL(ABS(Laplace))

!!$    Laplace = 0.0_pr

  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal) :: alpha, beta, gam

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 01)

    ! X
    shift=(1-1)*nlocal
    Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = SUM( d2u_diag(:,1:dim), DIM=2 ) 

    ! Y
    shift=(2-1)*nlocal
    Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = SUM( d2u_diag(:,1:dim), DIM=2 )  


    DO ie = 1, ne_local
       shift=(ie-1)*nlocal

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)

             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
             END IF
          END IF
       END DO

    END DO

  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth_in)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth, idim, shift
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy !
    ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL(pr) :: r(nlocal), Q(nlocal)

    meth_central  = meth_in + BIASING_NONE
    meth_backward = meth_in + BIASING_BACKWARD
    meth_forward  = meth_in + BIASING_FORWARD

    !set variables by hand
    IF(dim /= 2) THEN
       PRINT *, 'This case is only set up for dim=2'
       STOP
    END IF

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       Laplace_rhs(:,ie) = 0.0_pr


       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF ( ie .EQ. 2 ) THEN
                   IF ( face(1) .EQ. 1 ) THEN
                      Laplace_rhs(iloc(1:nloc),ie) = (1 + ( xyzlimits(2,1) - xyzlimits(1,1) )*0.1_pr/( xyzlimits(1,2) - xyzlimits(2,2) ))*( x(iloc(1:nloc),ie) - xyzlimits(2,2) ) + xyzlimits(2,2)
                   ELSE IF ( face(2) .EQ. -1 ) THEN
                      Laplace_rhs(iloc(1:nloc),ie) = xyzlimits(1,2) + ( x(iloc(1:nloc),1) - xyzlimits(1,1) )* 0.1_pr
                   ELSE
                      Laplace_rhs(iloc(1:nloc),ie) = x(iloc(1:nloc),ie)
                   END IF
                ELSE
                   Laplace_rhs(iloc(1:nloc),ie) = x(iloc(1:nloc),ie)
                END IF

             END IF
          END IF
       END DO
    END DO   
 
  END FUNCTION Laplace_rhs
  FUNCTION user_rhs (u_integrated,p)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs


    INTEGER :: ie, shift, idim
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (dim*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (ng)         :: alpha, beta, gam 

    CALL c_diff_fast (u_integrated(1:ng,1:dim), du(1:dim,1:ng,1:dim), d2u(1:dim,1:ng,1:dim), j_lev, ng, meth, 11, dim, 1, dim)
    alpha(:) = du(1,:,2)**2 + du(2,:,2)**2
    beta(:)  = du(1,:,1)*du(1,:,2) + du(2,:,2)*du(2,:,1)
    gam(:)   = du(1,:,1)**2 + du(2,:,1)**2
    
    ! X
    ie = 1 
    shift = ng*(ie-1)
    user_rhs(shift+1:shift+ng) = alpha(:)*d2u(1,:,1) + gam(:)*d2u(1,:,2) 

    ! Y
    ie = 2 
    shift = ng*(ie-1)
    user_rhs(shift+1:shift+ng) = alpha(:)*d2u(2,:,1) + gam(:)*d2u(2,:,2) 

    !PRINT *, 'MIN/MAX user_rhs: 1'
    ie = 1 
    shift = ng*(ie-1)
    !PRINT *,  MINVAL(user_rhs(shift+1:shift+ng)),MAXVAL(user_rhs(shift+1:shift+ng))
    !PRINT *, 'MIN/MAX user_rhs: 2'
    ie = 2
    shift = ng*(ie-1)
    !PRINT *,  MINVAL(user_rhs(shift+1:shift+ng)),MAXVAL(user_rhs(shift+1:shift+ng))

    DO idim = 1,dim
       du_reshape(:,idim) = du(1,:,idim)
       du_reshape(:,idim+dim) = du(2,:,idim)
    END DO

    CALL c_diff_fast (du_reshape(1:ng,1:dim*dim), du(1:dim*dim,1:ng,1:dim), d2u(1:dim*dim,1:ng,1:dim), j_lev, ng, meth, 10, dim*dim, 1, dim*dim)

    ! X
    ie = 1 
    shift = ng*(ie-1)
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
                - 2.0_pr * beta(:) * du(1,:,2) 

    ! Y
    ie = 2 
    shift = ng*(ie-1)
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
                - 2.0_pr * beta(:) * du(1+dim,:,2) 


    !PRINT *, 'MIN/MAX user_rhs: 1'
    ie = 1 
    shift = ng*(ie-1)
    !PRINT *,  MINVAL(user_rhs(shift+1:shift+ng)),MAXVAL(user_rhs(shift+1:shift+ng))
    !PRINT *, 'MIN/MAX user_rhs: 2'
    ie = 2
    shift = ng*(ie-1)
    !PRINT *,  MINVAL(user_rhs(shift+1:shift+ng)),MAXVAL(user_rhs(shift+1:shift+ng))

  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

 
    REAL (pr), DIMENSION (MAX(ne,dim*dim),ng,dim) :: du, d2u
    REAL (pr), DIMENSION (MAX(ne,dim*dim),ng,dim) :: du_prev, d2u_prev
    REAL (pr), DIMENSION (ng,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (ng,dim*dim) :: du_reshape_prev
    REAL (pr), DIMENSION (ng)         :: alpha, beta, gam 
    REAL (pr), DIMENSION (ng)         :: alpha_prev, beta_prev, gam_prev
    INTEGER :: ie, shift, idim
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..

    CALL c_diff_fast (u_prev_timestep_loc(1:ng,1:ne), du_prev(1:ne,1:ng,1:dim), d2u_prev(1:ne,1:ng,1:dim), j_lev, ng, meth, 11, ne, 1, ne)
    alpha_prev(:) = du_prev(1,:,2)**2 + du_prev(2,:,2)**2
    beta_prev(:)  = du_prev(1,:,1)*du_prev(1,:,2) + du_prev(2,:,2)*du_prev(2,:,1)
    gam_prev(:)   = du_prev(1,:,1)**2 + du_prev(2,:,1)**2


    CALL c_diff_fast (u(1:ng,1:ne), du(1:ne,1:ng,1:dim), d2u(1:ne,1:ng,1:dim), j_lev, ng, meth, 11, ne, 1, ne)
    !PRINT *, 'PERT DIFF' 
    !PRINT *,MINVAL(  u(:,1)),MAXVAL(u(:,1))
    !PRINT *, MINVAL(du(1,:,1)), MAXVAL(du(1,:,1))


    alpha(:) = 2.0_pr*du(1,:,2)*du_prev(1,:,2) + 2.0_pr*du(2,:,2)*du_prev(2,:,2)


    beta(:)  = du_prev(1,:,1)*du(1,:,2) + du(1,:,1)*du_prev(1,:,2) + &
                   + du_prev(2,:,1)*du(2,:,2) + du(2,:,1)*du_prev(2,:,2)
    gam(:)   = 2.0_pr*du_prev(1,:,1)*du(1,:,1) + 2.0_pr*du_prev(2,:,1)*du(2,:,1)


    ! X
    ie = 1 
    shift = ng*(ie-1)
    user_Drhs(shift+1:shift+ng) = alpha(:)*d2u_prev(1,:,1) + alpha_prev(:)*d2u(1,:,1) + gam(:)*d2u_prev(1,:,2) + gam_prev(:)*d2u(1,:,2) 

    ! Y
    ie = 2 
    shift = ng*(ie-1)
    user_Drhs(shift+1:shift+ng) = alpha(:)*d2u_prev(2,:,1) + alpha_prev(:)*d2u(2,:,1) + gam(:)*d2u_prev(2,:,2) + gam_prev(:)*d2u(2,:,2) 

    ie = 1 
    shift = ng*(ie-1)
    ie = 2
    shift = ng*(ie-1)
    DO idim = 1,dim
       du_reshape(:,idim) = du(1,:,idim)
       du_reshape(:,idim+dim) = du(2,:,idim)
       du_reshape_prev(:,idim) = du_prev(1,:,idim)
       du_reshape_prev(:,idim+dim) = du_prev(2,:,idim)
    END DO

    CALL c_diff_fast (du_reshape(:,1:dim*dim), du(1:dim*dim,:,:), d2u(1:dim*dim,:,:), j_lev, ng, meth, 10, dim*dim, 1, dim*dim)
    CALL c_diff_fast (du_reshape_prev(:,1:dim*dim), du_prev(1:dim*dim,:,:), d2u_prev(1:dim*dim,:,:), j_lev, ng, meth, 10, dim*dim, 1, dim*dim)

    ! X
    ie = 1 
    shift = ng*(ie-1)
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
                - 2.0_pr * beta_prev(:) * du(1,:,2) &
                - 2.0_pr * beta(:)      * du_prev(1,:,2) 

    ! Y
    ie = 2 
    shift = ng*(ie-1)
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) &
                - 2.0_pr * beta_prev(:) * du(1+dim,:,2) & 
                - 2.0_pr * beta(:)      * du_prev(1+dim,:,2) 

    !PRINT *, 'MIN/MAX user_Drhs: 1'
    ie = 1 
    shift = ng*(ie-1)
    !PRINT *,  MINVAL(user_Drhs(shift+1:shift+ng)),MAXVAL(user_Drhs(shift+1:shift+ng))
    !PRINT *, 'MIN/MAX user_Drhs: 2'
    ie = 2
    shift = ng*(ie-1)
    !PRINT *,  MINVAL(user_Drhs(shift+1:shift+ng)),MAXVAL(user_Drhs(shift+1:shift+ng))

  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.

    !
    ! does not rely on u so we can call it once here
    !
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 01)

    DO ie = 1, 1
       shift = ng*(ie-1)
       !CALL c_diff_fast(u_integrated(1:ng,ie), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
       user_Drhs_diag(shift+1:shift+ng) = nu*SUM(d2u,2)
    END DO

  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
  END FUNCTION user_chi


  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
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

  call input_real ('nu',nu,'stop', &
       ' nu: heat conduction coefficient')

  call input_real ('T_0',T_0,'stop', &
       ' T_0: initial temperature')

  call input_real ('T_1',T_1,'stop', &
       ' T_1: temperature at Xmin')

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
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: t_zero
    INTEGER :: i
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF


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

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .TRUE. 

    !
    ! NOTE: For a parallel run, synchronize scl(:) across the processors in user_scales.
    !       Use the subroutine scales of default_util.f90 as an example,
    !       subroutine parallel_global_sum of parallel.f90 may be helpful.
    !       Already synchronized: sumdA_global
  END SUBROUTINE user_scales

SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u

  INTEGER                    :: i
  REAL (pr)                  :: floor
  REAL (pr), DIMENSION (dim) :: cfl
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr

  use_default = .FALSE.

  floor = 1e-12_pr
  cfl_out = floor
  
  CALL get_all_local_h (h_arr)
  
!!$  DO i = 1, nwlt
!!$     cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i)
!!$     cfl_out = MAX (cfl_out, MAXVAL(cfl))
!!$  END DO

  cfl_out = 1.0_pr ! no CFL condition

END SUBROUTINE user_cal_cfl

!******************************************************************************************
!************************************* SGS MODEL ROUTINES *********************************
!******************************************************************************************

!
! Intialize sgs model
! This routine is called once in the first
! iteration of the main time integration loop.
! weights and model filters have been setup for first loop when this routine is called.
!
SUBROUTINE user_init_sgs_model( )
  IMPLICIT NONE


! LDM: Giuliano

! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
! where nlocal should be nwlt.


!          print *,'initializing LDM ...'       
!          CALL sgs_mdl_force( u(:,1:n_integrated), nwlt, j_lev, .TRUE.)


END SUBROUTINE user_init_sgs_model

!
! calculate sgs model forcing term
! user_sgs_force is called int he beginning of each times step in time_adv_cn().
! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
! where nlocal should be nwlt.
! 
! Accesses u from field module, 
!          j_lev from wlt_vars module,
!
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
    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    
    PRINT *, 'Pre-process:' 
    PRINT *, 'j_lev - ',j_lev
    PRINT *, 'nwlt - ',nwlt
 
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE

   INTEGER :: i

   PRINT *, 'nwlt',nwlt 
    PRINT *, 'Writing ASCII file'

    OPEN( UNIT=134, FILE='output_final.dat', ACTION='WRITE', FORM='FORMATTED',STATUS='REPLACE' )

    DO i = 1,nwlt
       WRITE(134,'(E12.5,A,E12.5,A,E12.5,A,E12.5)') x(i,1),',', x(i,2),',', u(i,1),',',  u(i,2)
    END DO

    CLOSE(134)


    PRINT *, 'Done' 
  END SUBROUTINE user_post_process

END MODULE user_case
