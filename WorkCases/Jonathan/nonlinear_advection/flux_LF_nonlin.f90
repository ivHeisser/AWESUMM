
MODULE hyperbolic_solver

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

  REAL (pr) :: nu, dt_hyp, cfl_hyper, a_s, limiter
  REAL (pr), DIMENSION (:), ALLOCATABLE :: vMask
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: v_back, v_for, a_for, a_back



CONTAINS


  SUBROUTINE hyper_pre_process (u,n,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION (1,n,dim) :: du_for, du_back, d2u, du
    REAL (pr), DIMENSION (n) :: Fy, r_pos, r_neg, phiPlus, phiMinus, phiTemp
    REAL (pr), DIMENSION (n) :: psi, psiPlus, psiMinus, psiTemp
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr) :: eps_hyper, hhx, a_s

    meth=0
    eps_hyper=0.00001_pr

    CALL get_all_local_h (h_arr)
    uh = u

    phiPlus = 2.0_pr
    phiMinus = 2.0_pr
    DO ie=1,neq
       Fy = uh(:,ie)
       r_pos = 0.0_pr
       r_neg = 0.0_pr
       CALL c_diff_fast(Fy, du_for(1,:,:), d2u(1,:,:), j_lev, n, 4, 10, 1, 1, 1) 
       r_pos = SIGN(1.0_pr,du_for(1,:,1))*MAX(ABS(h_arr(1,:)*du_for(1,:,1)),eps_hyper)
       CALL c_diff_fast(Fy, du_back(1,:,:), d2u(1,:,:), j_lev, n, 2, 10, 1, 1, 1) 
       r_pos = h_arr(1,:)*du_back(1,:,1)/r_pos
       r_neg = SIGN(1.0_pr,du_back(1,:,1))*MAX(ABS(h_arr(1,:)*du_back(1,:,1)),eps_hyper)
       r_neg = h_arr(1,:)*du_for(1,:,1)/r_neg
       phiPlus = MIN(phiPlus,phiFlux(r_pos, n))
       phiMinus = MIN(phiMinus,phiFlux(r_neg, n))
    END DO
    ! Normalize with convection speeds
!!$    phiPlus = phiPlus*ABS(u(:,1))
!!$    phiMinus = phiMinus*ABS(u(:,1))

    IF(ALLOCATED(vMask)) DEALLOCATE(vMask)
    ALLOCATE(vMask(1:n))

    IF(ALLOCATED(v_back)) DEALLOCATE(v_back)
    ALLOCATE(v_back(1:n,1:dim))
    IF(ALLOCATED(v_for)) DEALLOCATE(v_for)
    ALLOCATE(v_for(1:n,1:dim))

    CALL shift_by(phiMinus, phiTemp, n, 1, 1)
    v_for(1:n,1) = MIN(phiPlus, phiTemp)
    
    CALL shift_by(phiPlus, phiTemp, n, 1, -1)
    v_back(1:n,1) = MIN(phiMinus, phiTemp)

    vMask = phiPlus


! Fixed direction a>0
    v_for(1:n,1) = phiPlus
    CALL shift_by(phiPlus, phiTemp, n, 1, -1)
    v_back(1:n,1) = phiTemp
    

  END SUBROUTINE hyper_pre_process

  SUBROUTINE visc_coeff (uMin,uMax,n)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n
    REAL (pr), DIMENSION (n), INTENT (IN) :: uMin,uMax
    REAL (pr), DIMENSION (n) :: uMinFor, uMinBack,uMaxFor,uMaxBack
    INTEGER :: i


    IF(ALLOCATED(a_back)) DEALLOCATE(a_back)
    ALLOCATE(a_back(1:n,1:dim))
    IF(ALLOCATED(a_for)) DEALLOCATE(a_for)
    ALLOCATE(a_for(1:n,1:dim))

    

    CALL shift_by(uMin, uMinFor, n, 1, 1)
    CALL shift_by(uMin, uMinBack, n, 1, -1)
    CALL shift_by(uMax, uMaxFor, n, 1, 1)
    CALL shift_by(uMax, uMaxBack, n, 1, -1)

    DO i=1,n
       IF (v_for(i,1) > 1.0_pr) THEN
          a_for(i,1) = MIN(uMin(i), uMinFor(i))
       ELSE
          a_for(i,1) = MAX(uMax(i), uMaxFor(i))
       END IF
       IF (v_back(i,1) > 1.0_pr) THEN
          a_back(i,1) = MIN(uMin(i), uMinBack(i))
       ELSE
          a_back(i,1) = MAX(uMax(i), uMaxBack(i))
       END IF
    END DO

  END SUBROUTINE visc_coeff

  FUNCTION phiFlux(r, n)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n
    REAL (pr), DIMENSION (n) :: r
    REAL (pr), DIMENSION (n) :: phiFlux
    REAL (pr) :: phi_g
    REAL (pr), DIMENSION (n) :: phi_gHat
    INTEGER :: i

    IF (limiter == 0) THEN
       ! No limiting, full viscosity
       phiFlux = 0.0_pr
    ELSE IF ( limiter == 1) THEN
       ! Min Bee limiter
       DO i=1,n
          IF ( r(i) <= 0.0_pr) phiFlux(i) = 0.0_pr
          IF ( r(i) > 0.0_pr .AND. r(i) <= 1.0_pr ) phiFlux(i) = r(i)
          IF ( r(i) > 1.0_pr ) phiFlux(i) = 1.0_pr
       END DO
    ELSE IF( limiter == 2) THEN
       ! Van Leer Flux limiter
       phiFlux = MAX(0.0_pr, 2.0_pr*r/(1.0_pr+r))
    ELSE IF( limiter == 3) THEN
       ! Super Bee limiter
       DO i=1,n
          IF ( r(i) <= 0.0_pr) phiFlux(i) = 0.0_pr
          IF ( r(i) > 0.0_pr .AND. r(i) <= 0.5_pr ) phiFlux(i) = 2.0_pr*r(i)
          IF ( r(i) > 0.5_pr .AND. r(i) <= 1.0_pr ) phiFlux(i) = 1.0_pr
          IF ( r(i) > 1.0_pr .AND. r(i)  <= 2.0_pr ) phiFlux(i) = r(i)
          IF ( r(i) > 2.0_pr ) phiFlux(i) = 2.0_pr
       END DO
    ELSE IF( limiter == 4) THEN
       ! Ultra limiter
       DO i=1,n
          IF ( r(i) <= 0.0_pr) phiFlux(i) = 0.0_pr
          IF ( r(i) > 0.0_pr .AND. r(i) <= 1.0_pr ) phiFlux(i) = 2.0_pr*r(i)
          IF ( r(i) > 1.0_pr ) phiFlux(i) = 2.0_pr
       END DO
    END IF

    ! Calculate phi_g for Lax-Friedrichs flux limiter offset
    phi_g=1.0_pr-cfl_hyper
print*, 'cfl_hyper ', cfl_hyper
    DO i=1,n
       IF (r(i) <= 1.0_pr) phi_gHat(i) = 0.0_pr
       IF (r(i) > 1.0_pr)  phi_gHat(i) = phi_g
    END DO

    phiFlux = phi_gHat + (1.0_pr-phi_gHat)*phiFlux
    IF (limiter == 0) phiFlux = 0.0_pr

  END FUNCTION phiFlux

  SUBROUTINE hyper_post_process (u,n,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u 
    REAL (pr), DIMENSION (n) :: coef
    INTEGER :: i
    REAL (pr) :: eps_hyper
    INTEGER :: meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr), DIMENSION (n,neq,dim) :: F
    REAL (pr), DIMENSION (n) :: Fy,highpass,delta_k

  END SUBROUTINE hyper_post_process

  SUBROUTINE shift_by (phiFlux, newPhi, n, ieq, dir) !--Maintain Monotonicity
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, ieq, dir
    REAL (pr), DIMENSION (n, ieq), INTENT (IN) :: phiFlux
    REAL (pr), DIMENSION (n, ieq), INTENT (OUT) :: newPhi
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

    ! Shift in positive direction
    IF ( dir == 1) THEN
       CALL c_diff_fast(phiFlux(:,1), du(1,:,:), d2u(1,:,:), j_lev, n, 4, 10, 1, 1, 1) 
       newPhi(:,1) = phiFlux(:,1) + h_arr(1,:)*du(1,:,1)
    ELSE IF ( dir == -1 ) THEN
       CALL c_diff_fast(phiFlux(:,1), du(1,:,:), d2u(1,:,:), j_lev, n, 2, 10, 1, 1, 1) 
       newPhi(:,1) = phiFlux(:,1) - h_arr(1,:)*du(1,:,1)
    ELSE
       newPhi = phiFlux
    END IF

  END SUBROUTINE shift_by

SUBROUTINE hyperbolic(uh, ng, rhs)
  IMPLICIT NONE
  INTEGER :: ng, ieq,nb,i,ib
  REAL (pr), DIMENSION (ng,n_integrated) :: uh
  REAL (pr), DIMENSION (ng*n_integrated), INTENT (INOUT) :: rhs
  REAL (pr), DIMENSION (ng,n_integrated) :: F
  REAL (pr), DIMENSION (n_integrated,ng,dim) :: du_back, du_for, d2u
  INTEGER :: shift
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr

  CALL get_all_local_h (h_arr)

  IF (limiter >= 0) THEN
     F(1:ng,1:n_integrated) = uh(1:ng,1:n_integrated)
     CALL c_diff_fast(F(1:ng,1:n_integrated), du_back(1:n_integrated,1:ng,1:dim), d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 2, 10, n_integrated, 1, n_integrated) 
     CALL c_diff_fast(F(1:ng,1:n_integrated),du_for(1:n_integrated,1:ng,1:dim),d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 4, 10, n_integrated, 1, n_integrated) 

!!$     DO ieq=1,n_integrated
!!$        ! Calculate second order derivative
!!$        shift=(ieq-1)*ng
!!$        rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
!!$             - 0.5_pr*(1.0_pr-v_back(1:ng,1))*a_back(1:ng,1)*du_back(ieq,1:ng,1) &
!!$             + 0.5_pr*(1.0_pr-v_for(1:ng,1))*a_for(1:ng,1)*du_for(ieq,1:ng,1) 
!!$     END DO

  CALL c_diff_fast(F(1:ng,1:n_integrated),du_for(1:n_integrated,1:ng,1:dim),d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 0, 01, n_integrated, 1, n_integrated) 
     DO ieq=1,n_integrated
        ! Calculate second order derivative
        shift=(ieq-1)*ng
        rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
             - 0.5_pr*(1.0_pr-v_back(1:ng,1))*h_arr(1,1:ng)/dt*du_back(ieq,1:ng,1) &
             + 0.5_pr*(1.0_pr-v_for(1:ng,1))*h_arr(1,1:ng)/dt*du_for(ieq,1:ng,1) 
!!$        rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
!!$             + d2u(ieq,1:ng,1)*h_arr(1,1:ng)**2/dt
     END DO
  END IF
END SUBROUTINE hyperbolic

SUBROUTINE hyperbolic_diag(rhs, ng)
  IMPLICIT NONE
  INTEGER :: ng, ieq,nb,i,ib
  REAL (pr), DIMENSION (ng,n_integrated) :: uh
  REAL (pr), DIMENSION (ng*n_integrated), INTENT (INOUT) :: rhs
  REAL (pr), DIMENSION (ng,n_integrated) :: F
  REAL (pr), DIMENSION (n_integrated,ng,dim) :: du_back, du_for, d2u
  INTEGER :: shift

  IF (limiter >= 0) THEN
     F(1:ng,1:n_integrated) = uh(1:ng,1:n_integrated)
     CALL c_diff_diag(du_back(1:n_integrated,1:ng,1:dim),d2u(1:n_integrated,1:ng,1:dim),j_lev,ng,2,2,10) 
     CALL c_diff_diag(du_for(1:n_integrated,1:ng,1:dim),d2u(1:n_integrated,1:ng,1:dim),j_lev,ng,4,4,10) 

     DO ieq=1,n_integrated
        ! Calculate second order derivative
        shift=(ieq-1)*ng
        rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
             - 0.5_pr*(1.0_pr-v_back(1:ng,1))*a_back(1:ng,1)*du_back(ieq,1:ng,1) &
             + 0.5_pr*(1.0_pr-v_for(1:ng,1))*a_for(1:ng,1)*du_for(ieq,1:ng,1) 
     END DO
  END IF
END SUBROUTINE hyperbolic_diag

END MODULE hyperbolic_solver






MODULE user_case
  ! CASE 2/3 D Euler Equations
 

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
  USE hyperbolic_solver

  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array
  REAL (pr) :: delta
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, esle Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: uh_old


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
  SUBROUTINE  user_setup_pde () 
    IMPLICIT NONE
    INTEGER :: i

    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE: compressible Couette channel Flow '
    PRINT *, '*****************************************************'

    n_integrated = 1 
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 7
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0

    n_var_pressure  = n_var_time_levels + 1 !pressure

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

       WRITE (u_variable_names(1), u_variable_names_fmt) 'u_sol'
       WRITE (u_variable_names(2), u_variable_names_fmt) 'vMask'

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated,0)     = .TRUE. !--Initially adapted variables at first time level

    n_var_adapt(1:n_integrated,1)     = .TRUE. !--After first time step adapt on 

    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_integrated+n_var_additional,0) = .TRUE.  

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_integrated+n_var_additional,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize
    n_var_exact_soln(1,0:1) = .FALSE. !.TRUE.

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
    n0 = 1; n1 = n0+dim; n2 = n1+dim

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

    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal
   
!!$    u(:,1) = sin(pi*(x(:,1)-t_local))

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i !TEST
    REAL (pr) :: delta, xL, xR

    xL = -1.0_pr/3.0_pr
    xR = 1.0_pr/3.0_pr
    delta = 0.001_pr
! 
! User defined variables
!
! Test Case 1
!!$   u(:,1) = sin(pi*x(:,1))


! Test Case 2
   u(:,1) = -0.5_pr * ( tanh((xL - x(:,1))/delta) + tanh((x(:,1) - xR)/delta) )

!!$! Test Case 5
!!$   u(:,1) = -1.0_pr-( tanh((xL - x(:,1))/delta) + tanh((x(:,1) - xR)/delta) )



    WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal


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

    INTEGER :: ie, i, ii, shift
    !REAL (pr), DIMENSION (ne_nlocal,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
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
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(iloc(1:nloc))/gamma/(gamma-1.0_pr) !rho*e=Tw/gamma/(gamma-1)
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == 2) THEN
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - U_wall*u(iloc(1:nloc)) !rho*u=rho*Uw
!                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
 !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
  !                    Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - T_top/gamma/(gamma-1.0_pr)*u(iloc(1:nloc)) !rho*e=gamma/(gamma-1)*Tw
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

    INTEGER :: ie, i, ii, shift
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    ! REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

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
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == 2 ) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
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

    INTEGER :: ie, i, ii, shift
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
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(ie == dim + 2) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !rho*e=gamma/(gamma-1)*Tw
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == 2 ) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(ie == dim + 2) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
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
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 

    !--Make u divergence free
!!$    dp = 0.0_pr
!!$    
!!$    clip = 1
!!$    f = Laplace_rhs (u, nlocal, ne, meth)
!!$
!!$    CALL Linsolve (dp, f , tol2, nlocal, 1, clip, Laplace, Laplace_diag)  !
!!$
!!$    u(:,1:dim) = u(:,1:dim) - grad(dp, nlocal, j_lev, meth+2)
!!$
!!$    p = p + dp/dt

    !no projection for compressible flow

  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4

    !
	! Find 1st deriviative of u. 
    !
	CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
!PRINT *,'Laplace du', MINVAL(du), MAXVAL(du)

    !
	! Find 2nd deriviative of u.  d( du ) 
    !
	IF ( TYPE_DB == DB_TYPE_WRK ) THEN 
		CALL c_diff_fast(du, d2u, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )
	ELSE !db

		! Load du  into db
		DO ie=1,ne_local		
			CALL update_db_from_u(  du(ie,1:nlocal,1:dim)  , nlocal ,dim  , 1, dim, 1+(ne_local-1)*dim  ) !Load du	    
		END DO

		! find  2nd deriviative of u (so we first derivative of du/dx)
		CALL c_diff_fast_db(d2u, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim,&
			 1,         &  ! MIN(mn_varD,mn_varD2)
			 ne_local*dim,    &  ! MAX(mx_varD,mx_varD2)
			 1,         &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
			 ne_local*dim,    &  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
			 0 ,        &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
			 0     )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.
!PRINT *,'Laplace d2u', MINVAL(d2u), MAXVAL(d2u)

	END IF
    ! Now:
	! d2u(1,:,1) = d^2 U/ d^2 x
	! d2u(1,:,2) = d^2 U/ d^2 y
	! d2u(1,:,3) = d^2 U/ d^2 z
	! d2u(2,:,1) = d^2 V/ d^2 x
	! d2u(2,:,2) = d^2 V/ d^2 y
	! d2u(2,:,3) = d^2 V/ d^2 z
	! d2u(3,:,1) = d^2 W/ d^2 x
	! d2u(3,:,2) = d^2 W/ d^2 y
	! d2u(3,:,3) = d^2 W/ d^2 z

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       !--- Internal points
       !--- div(grad)
	   idim = 1
       Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u( (ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),1)
       DO idim = 2,dim
          Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace(shift+1:shift+Nwlt_lev(jlev,0)) + &
				d2u((ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),idim)
       END DO
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 .AND. dim == 3) THEN ! 3-D case only
                IF( ALL( face == (/-1,0,0/) ) ) THEN  ! Xmin face, no edges or corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN  ! Xmax face, no edges or corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN  ! Ymin face, edges || to Z, no corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN  ! Ymax face, edges || to Z, no corners
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( face(3) == -1 ) THEN  ! entire Zmin face
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)  !Neuman conditions
                ELSE IF( face(3) == 1 ) THEN  ! entire Zmax face
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)  !Neuman conditions
                END IF
             END IF
          END IF
       END DO
     END DO
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4


!PRINT *,'IN Laplace_diag, ne_local = ', ne_local

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       !--- div(grad)
!PRINT *,'CAlling c_diff_diag from Laplace_diag() '
!PRINT *,'--- jlev, nlocal, meth1, meth2', jlev, nlocal, meth1, meth2

       CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -11)

       Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),1) + d2u(1:Nwlt_lev(jlev,0),2)
       IF (dim==3) Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
            Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0))+d2u(1:Nwlt_lev(jlev,0),3)

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 .AND. dim == 3) THEN ! 3-D case only
                IF( ALL( face == (/-1,0,0/) ) ) THEN                         ! Xmin face, no edges or corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN                     ! Xmax face, no edges or corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)     !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN               ! Ymin face, edges || to Z, no corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)     !Neuman conditions
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN                ! Ymax face, edges || to Z, no corners
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)     !Neuman conditions
                ELSE IF( face(3) == -1 ) THEN                                ! entire Zmin face
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)     !Neuman conditions
                ELSE IF( face(3) == 1 ) THEN                                 ! entire Zmax face
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)     !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO
  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4

    Laplace_rhs = div(u,nlocal,j_lev,meth2)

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
             IF( face(2) == -1 ) THEN                                ! Ymin face, entire face
                Laplace_rhs(iloc(1:nloc)) = 0.0_pr  !Neuman conditions
             ELSE IF( face(2) == 1 ) THEN                            ! Ymax face, entire face
                Laplace_rhs(iloc(1:nloc)) = 0.0_pr
             END IF
          END IF
       END IF
    END DO
    
  END FUNCTION Laplace_rhs

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (n) :: user_rhs
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (MAX(ne,dim+2),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F

    !set up for arbitrary dimensionality

    CALL get_all_local_h (h_arr)

!    F(1:ng,1,1) = u_integrated(1:ng,1)
    F(1:ng,1,1) = 0.5_pr*u_integrated(1:ng,1)**2
    du=0.0_pr
    d2u=0.0_pr

    user_rhs = 0.0_pr
    CALL c_diff_fast(F(1:ng,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 10, 1, 1, 1) 
    i=1
    shift=(i-1)*ng
    user_rhs(1:ng) = user_rhs(1:ng) -a_s*du(1,1:ng,1) 






    CALL hyperbolic(u_integrated, ng, user_rhs)
    !---------------- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

  END FUNCTION user_rhs

! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    INTEGER :: i, j, ie, shift
    REAL (pr), DIMENSION (MAX(ne,dim+2),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F


    CALL get_all_local_h (h_arr)
!   F(1:ng,1,1) = u(1:ng,1)
    F(1:ng,1,1) = u_prev(1:ng,1)*u(1:ng,1)

    user_Drhs = 0.0_pr
    j=1
    du=0.0_pr
    d2u=0.0_pr
    CALL c_diff_fast(F(1:ng,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx_k
    i=1
    shift=(i-1)*ng

    user_Drhs(1:ng) = user_Drhs(1:ng) - a_s*du(1,1:ng,1)  ! -dF_ij/dx    

!!$print*, 'max_val Drhs', MAXVAL(ABS(user_Drhs(1:ng)))

    F(1:ng,1,1) = u(1:ng,1)

!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 2, 10, 1, 1, 1) 
!!$    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - 0.5_pr*(1.0_pr-v_back(1:ng,1))*du(1,1:ng,1) 
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 4, 10, 1, 1, 1) 
!!$    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + 0.5_pr*(1.0_pr-v_for(1:ng,1))*du(1,1:ng,1) 




    CALL hyperbolic(u, ng, user_Drhs)

  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: i,j, ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag, du_diag_tmp
    REAL (pr), DIMENSION (MAX(ne,dim+2),ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)
    F(1:ng,1,1) = u(1:ng,1)

    user_Drhs_diag = 0.0_pr
    j=1
    du=0.0_pr
    d2u=0.0_pr
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 1, 1, 11)
!!$    CALL c_diff_diag(F(1:ng,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx_k
    i=1
    shift=(i-1)*ng

    user_Drhs_diag(1:ng) = user_Drhs_diag(1:ng) - a_s*du_diag(1:ng,1)  ! -dF_ij/dx    

!!$    CALL c_diff_diag(du_diag_tmp, d2u_diag, j_lev, ng, 4, 4, 10)
!!$    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 2, 2, 10)
!!$
!!$    user_Drhs_diag(1:ng) = user_Drhs_diag(1:ng) - 0.5_pr*(1.0_pr-v_back(1:ng,1))*du_diag(1:ng,1) + 0.5_pr*(1.0_pr-v_for(1:ng,1))*du_diag_tmp(1:ng,1) 




    CALL hyperbolic_diag(user_Drhs_diag, ng)

  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
!
!  Create field object here, 1 inside and 0 outside
!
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
!
! Generate statisitics with variables previously defined in this module
!


  END SUBROUTINE user_stats


  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift, itype)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: itype, n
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

!!$  call input_real ('Re',Re,'stop',' Re: Reynolds Number')
!!$  call input_real ('Pra',Pra,'stop',' Pr: Prandtl Number')
!!$  call input_real ('gamma',gamma,'stop',' gamma: Specific Heat Ratio')
!!$  call input_real ('alpha',alpha,'stop',' alpha: power law for both viscosity and conductivity')
!!$  call input_real ('T_top',T_top,'stop',' T_top: non-dimensional temperature of the top wall ')
!!$  call input_real ('U_wall',U_wall,'stop',' U_wall: non-dimensional velocity of the top wall')
  call input_real ('delta',delta,'stop',' delta: width of initial shock')
  call input_real ('a_s',a_s,'stop',' a_s: direction of propagation')
  call input_real ('limiter',limiter,'stop',' limiter: 0-None, 1-Minbee, 2-Vanleer, 3-Superbee, 4-Ultrabee')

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
    REAL (pr), DIMENSION (nwlt) :: u_mod
    REAL (pr), DIMENSION (1,nwlt,dim) :: du, d2u
    REAL (pr), DIMENSION (nwlt) :: Fy
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr) :: hhx
    
    IF(.NOT. flag) THEN
       CALL hyper_pre_process (u, nwlt, 1)
    ELSE
!!$       CALL hyper_post_process (u, nwlt, 1)
    END IF

    CALL get_all_local_h (h_arr)
    hhx = MINVAL(h_arr)
    meth=1

    u(1:nwlt,2) = vMask

!
! Caluculate additional field variables
!

! Calculate pressure
!!$    IF (dim==1) THEN
!!$       u(:,n_var_pressure) = (gamma-1.0_pr)*( u(:,3)-0.5_pr*u(:,2)**2/u(:,1) )
!!$    END IF
!!$    IF (dim==2) THEN
!!$       u(:,n_var_pressure) = (gamma-1.0_pr)*(u(:,4)-0.5_pr*(u(:,2)**2+u(:,3)**2)/u(:,1))
!!$    END IF
!!$    IF (dim==3) THEN
!!$       u(:,n_var_pressure) = (gamma-1.0_pr)*(u(:,5)-0.5_pr*( u(:,2)**2+u(:,3)**2 &
!!$                              +u(:,4)**2 )/u(:,1))
!!$    END IF

 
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
 SUBROUTINE user_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE precision
    USE pde
    USE util_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp
    INTEGER :: ie, ie_index
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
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

    INTEGER                    :: i
    REAL (pr)                  :: floor
    REAL (pr), DIMENSION (dim) :: cfl
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(nwlt) :: c
    REAL (pr) :: cMax

    use_default = .FALSE.

    floor = 1e-12_pr
    cfl_out = floor

!!$  c   = SQRT(gamma*(gamma-1.0_pr)* &
!!$                   (u(:,4)*u(:,1)-0.5d0*(u(:,2)**2+u(:,3)**2))/u(:,1)**2)
    c   = 1.0_pr

    CALL get_all_local_h (h_arr)
    

    DO i = 1, nwlt
       cfl(1) = dt/h_arr(1,i)!( ABS(u(i,2))+c(i) ) * dt/h_arr(1,i) 
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO
    cfl_hyper = cfl_out

  END SUBROUTINE user_cal_cfl

  SUBROUTINE pre_time_step (u, n, neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u

    CALL hyper_pre_process(u,n,neq)
    CALL visc_coeff(u(:,1),u(:,1),n)

    IF(ALLOCATED(uh_old)) DEALLOCATE(uh_old)
    ALLOCATE(uh_old(n,neq))
    uh_old = u

  END SUBROUTINE pre_time_step

  SUBROUTINE post_time_step (u, n, neq, dt)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), INTENT (IN) :: dt
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u
    
    REAL (pr), DIMENSION (MAX(ne,dim+2),n,dim) :: du, d2u,dDum,du_back, du_for
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (n,n_integrated,dim) :: F
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    !set up for arbitrary dimensionality

    CALL get_all_local_h (h_arr)

!!$    u(1:n,1) = uh_old(1:n,1) + dt*user_rhs(uh_old(1:n,1),uh_old(1:n,1))
!!$
!!$!    F(1:n,1,1) = u_integrated(1:n,1)

    F(1:n,1,1) = 0.5_pr*uh_old(1:n,1)**2
    CALL c_diff_fast(F(1:n,1,1), du(1,1:n,:), dDum(1,1:n,:), j_lev, n, 0, 10, 1, 1, 1) 
    F(1:n,1,1) = uh_old(1:n,1)
!!$    CALL c_diff_fast(F(1:n,1,1), dDum(1,1:n,:), d2u(1,1:n,:), j_lev, n, 0, 01, 1, 1, 1) 
!!$    u(1:,1) = uh_old(:,1) -dt*a_s*du(1,1:n,1)  +0.5_pr*d2u(1,1:n,1)*h_arr(1,1:n)**2

     CALL c_diff_fast(F(1:n,1:n_integrated,1), du_back(1:n_integrated,1:n,1:dim), d2u(1:n_integrated,1:n,1:dim), j_lev, n, 2, 10, n_integrated, 1, n_integrated) 
     CALL c_diff_fast(F(1:n,1:n_integrated,1),du_for(1:n_integrated,1:n,1:dim),d2u(1:n_integrated,1:n,1:dim), j_lev, n, 4, 10, n_integrated, 1, n_integrated) 
     u(1:n,1) = uh_old(:,1) -dt*a_s*du(1,1:n,1) &
          - 0.5_pr*(1.0_pr-v_back(1:n,1))*h_arr(1,1:n)*du_back(1,1:n,1) &
          + 0.5_pr*(1.0_pr-v_for(1:n,1))*h_arr(1,1:n)*du_for(1,1:n,1) 
print*, 'V_BACK ', MAXVAL(v_back)

!    CALL hyper_post_process(u,n,neq)
print*, ' n ', n
pause
print*, 'post_time_step', neq
print*,'min/max',MINVAL(u(:,1)), MAXVAL(u(:,1))
!print*, 'u ', u(:,1)

  END SUBROUTINE post_time_step
  !******************************************************************************************
  !************************************* SGS MODEL ROUTINES *********************************
  !******************************************************************************************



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


END MODULE user_case
