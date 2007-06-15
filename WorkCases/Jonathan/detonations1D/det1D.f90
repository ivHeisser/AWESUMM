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

  REAL (pr) :: nu, dt_hyp, eps_hyper, cfl_hyper, a_s, limiter, eps_high, eps_low
  LOGICAL, DIMENSION (:), ALLOCATABLE :: scl_mask
  REAL (pr), DIMENSION (:), ALLOCATABLE :: predict, vMaskg, maskCoef
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: v_back, v_for, a_for, a_back,uh_old
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: vMask


CONTAINS


  SUBROUTINE hyper_pre_process (u,n,neq,c)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n) :: c
    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION (n,dim) :: uMin, uMax
    INTEGER :: i
    
    IF(ALLOCATED(vMask)) DEALLOCATE(vMask)
    ALLOCATE(vMask(1:n,1:dim))
    IF(ALLOCATED(vMaskg)) DEALLOCATE(vMaskg)
    ALLOCATE(vMaskg(1:n))

    IF(ALLOCATED(v_back)) DEALLOCATE(v_back)
    ALLOCATE(v_back(1:n,1:dim))
    IF(ALLOCATED(v_for)) DEALLOCATE(v_for)
    ALLOCATE(v_for(1:n,1:dim))

    IF(ALLOCATED(maskCoef)) DEALLOCATE(maskCoef)
    ALLOCATE(maskCoef(nwlt))


    CALL scale_mask(nwlt,neq)
    
    CALL mask_coef ( u, nwlt, neq )

    DO i=1,dim
!!$       IF (limiter == 0) THEN
!!$          uMin(1:n,i) = c(1:n)+ABS(u(1:n,1+i)/u(1:n,1))
!!$       ELSE IF (limiter == 1) THEN
!!$          uMin(1:n,i) = ABS(u(1:n,1+i)/u(1:n,1))
!!$       ELSE 
!!$          uMin(1:n,i) = c(1:n)-ABS(u(1:n,1+i)/u(1:n,1))
!!$       END IF
       uMin(1:n,i) = c(1:n)-ABS(u(1:n,1+i)/u(1:n,1))
       uMax(1:n,i) = c(1:n)+ABS(u(1:n,1+i)/u(1:n,1))
    END DO



    CALL visc_coeff(uMin,uMax,nwlt)


  END SUBROUTINE hyper_pre_process

  SUBROUTINE mask_coef (uh, nwlt, neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT (IN) :: uh
    REAL (pr), DIMENSION (nwlt) :: highpass
    REAL (pr), DIMENSION (nwlt,dim) :: passFor, passBack, phiTemp
    REAL (pr), DIMENSION (nwlt) :: coef, mask
    INTEGER :: i,idim
    
!!$    mask = 0.0_pr
!!$    coef = 0.0_pr
!!$    DO i=1,neq
!!$       IF ( scl_mask(i) ) THEN
!!$       highpass = uh(:,i)
!!$       CALL c_wlt_trns (highpass, 1, 1, 1, 1, 1)
!!$       CALL wlt_filt(highpass, nwlt, j_lev, j_mx-1, -1)
!!$
!!$       highpass=ABS(highpass)
!!$       coef = MAX(coef,(highpass-eps_low*scl_global(i))/((eps_high-eps_low)*scl_global(i)))
!!$       END IF
!!$    END DO
!!$
!!$    CALL shift_by(coef, passFor, nwlt, 1)
!!$    CALL shift_by(coef, passBack, nwlt, -1)
!!$    DO idim=1,dim
!!$       coef(1:nwlt) = MAX(coef, &
!!$            (passFor(1:nwlt,idim)+passBack(1:nwlt,idim))*0.5_pr)
!!$    END DO
!!$
!!$    DO i=1,dim
!!$       vMask(:,i) = MIN(ABS(coef(:)),1.0_pr)
!!$    END DO
!!$
!!$!    DO i=1,n
!!$!       vMask(:) = MIN(vMask(:),vMask*0.0_pr+1.0_pr)
!!$!    END DO
!!$       
!!$    DO i=1,nwlt
!!$       IF (coef(i) > eps_hyper/2.0_pr) mask(i) = 1.0_pr
!!$    END DO
!!$
!    phiTemp = maxima_filter(uh, nwlt,neq)
!    DO i=1,nwlt
!       maskCoef(i) = MAXVAL(phiTemp(i,1:dim))
!       DO idim = 1,dim
!          IF (phiTemp(i,idim) > 1.0_pr) vMask(i,idim) = phiTemp(i,idim)!1.0_pr
!          IF (phiTemp(i,idim) > 1.0_pr) vMask(i,idim) = 1.0_pr
!       END DO
!    END DO
!!$
!!$    DO i=1,dim
!!$       CALL local_lowpass_filt (vMask(1:nwlt,i), j_lev, nwlt, 1, 1, 1, 1, 1, .FALSE. )
!!$!       CALL local_lowpass_filt (vMask(1:nwlt,i), j_lev, nwlt, 1, 1, 1, 1, 1, .FALSE. )
!!$    END DO



! New way
    mask = 0.0_pr
    coef = 0.0_pr
    DO i=1,neq
       highpass = uh(:,i)
       CALL c_wlt_trns (highpass, 1, 1, 1, 1, 1)
       CALL wlt_filt(highpass, nwlt, j_lev, j_mx-1, -1)

       highpass=ABS(highpass)
       coef = MAX(coef, highpass)
    END DO

       CALL shift_by(coef, passFor, nwlt, 1)
       CALL shift_by(coef, passBack, nwlt, -1)
       DO idim=1,dim
          coef(1:nwlt) = MAX(coef, &
               (passFor(1:nwlt,idim)+passBack(1:nwlt,idim))*0.5_pr)
       END DO

    DO i=1,nwlt
       IF (coef(i) > eps_hyper/2.0_pr) mask(i) = 1.0_pr
    END DO

    vMaskg = mask
    vMask(1:nwlt,1:dim) = MIN(1.0_pr,maxima_filter(uh, nwlt,neq))
    DO i=1,dim
!       CALL local_lowpass_filt (vMask(1:nwlt,i), j_lev, nwlt, 1, 1, 1, 1, 1, .FALSE. )
       CALL local_lowpass_filt (vMask(1:nwlt,i), j_lev, nwlt, 1, 1, 1, 1, 1, .FALSE. )
    END DO

    DO i=1,dim
       vMask(1:nwlt,i) = vMask(1:nwlt,i)*mask
    END DO



    CALL shift_by(vMask, phiTemp, nwlt, 1)
    v_for(1:nwlt,1:dim) = MAX(vMask(:,1:dim), phiTemp(:,1:dim))
    CALL shift_by(vMask, phiTemp, nwlt, -1)
    v_back(1:nwlt,1:dim) = MAX(vMask(:,1:dim), phiTemp(:,1:dim))


  END SUBROUTINE mask_coef

  SUBROUTINE visc_coeff (uMin,uMax,n)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n
    REAL (pr), DIMENSION (n,dim), INTENT (IN) :: uMin,uMax
    REAL (pr), DIMENSION (n,dim) :: uMinFor, uMinBack,uMaxFor,uMaxBack
    REAL (pr) :: uMinTemp, uMaxTemp
    INTEGER :: i, idim


    IF(ALLOCATED(a_back)) DEALLOCATE(a_back)
    ALLOCATE(a_back(1:n,1:dim))
    IF(ALLOCATED(a_for)) DEALLOCATE(a_for)
    ALLOCATE(a_for(1:n,1:dim))

    

    CALL shift_by(uMin, uMinFor, n, 1)
    CALL shift_by(uMin, uMinBack, n, -1)
    CALL shift_by(uMax, uMaxFor, n, 1)
    CALL shift_by(uMax, uMaxBack, n, -1)

    DO i=1,n
       DO idim=1,dim
          uMinTemp = MAX(uMin(i,idim), uMinFor(i,idim))
          uMaxTemp = MAX(uMax(i,idim), uMaxFor(i,idim))
          a_for(i,idim) = uMinTemp+v_for(i,idim)*(uMaxTemp-uMinTemp)
          uMinTemp = MAX(uMin(i,idim), uMinBack(i,idim))
          uMaxTemp = MAX(uMax(i,idim), uMaxBack(i,idim))
          a_back(i,idim) = uMinTemp+v_back(i,idim)*(uMaxTemp-uMinTemp)
!!$          IF (v_for(i,idim) > 0.5_pr) THEN
!!$             a_for(i,idim) = MAX(uMax(i,idim), uMaxFor(i,idim))
!!$          ELSE
!!$             a_for(i,idim) = MAX(uMin(i,idim), uMinFor(i,idim))
!!$          END IF
!!$          IF (v_back(i,1) > 0.5_pr) THEN
!!$             a_back(i,idim) = MAX(uMax(i,idim), uMaxBack(i,idim))
!!$          ELSE
!!$             a_back(i,idim) = MAX(uMin(i,idim), uMinBack(i,idim))
!!$          END IF
       END DO
    END DO

  END SUBROUTINE visc_coeff

  FUNCTION maxima_filter (u,n,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(IN) :: u    
    REAL (pr), DIMENSION (n,dim) :: maxima_filter
    REAL (pr), DIMENSION (n,dim) :: coef

    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr), DIMENSION (n,neq) :: F
    REAL (pr), DIMENSION (n) :: Fy
    REAL (pr), DIMENSION (neq,n,dim) :: du, d2u,highpass,delta_k 
    INTEGER :: i
    ! Get coefficients for maxima locations

    CALL get_all_local_h (h_arr)
    uh = u

    coef = 0.0_pr
    F = uh
    CALL c_diff_fast(F(1:n,1:neq), du(1:neq,:,:), d2u(1:neq,:,:), j_lev, n, 0, 11, neq, 1, neq) 
    DO i=1,neq
!       IF ( scl_mask(i) ) THEN
          delta_k(i,1:n,1:dim) = 2.0_pr*MAX(eps_hyper,h_arr(1:dim,1:n)*ABS(du(i,1:n,1:dim)))
          highpass(i,1:n,1:dim) = ABS(d2u(i,1:n,1:dim))*h_arr(1:dim,1:n)**2
          coef(1:n,1:dim) = MAX(coef(1:n,1:dim),highpass(i,1:n,1:dim)/delta_k(i,1:n,1:dim))
!       END IF
    END DO

    maxima_filter = coef

  END FUNCTION maxima_filter

  SUBROUTINE scale_mask (n,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    INTEGER :: i

    IF(ALLOCATED(scl_mask)) DEALLOCATE(scl_mask)
    ALLOCATE(scl_mask(neq))

    DO i=1,neq
       IF ( scl_global(i) >= eps_low ) scl_mask(i) = .TRUE.
!       scl_mask(i) = .TRUE.
    END DO
   
  END SUBROUTINE scale_mask

  SUBROUTINE hyper_post_process (u,n,neq,c)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n), INTENT(IN) :: c
    REAL (pr), DIMENSION (n,neq) :: uh, u_new
    REAL (pr), DIMENSION (neq,n,dim) :: du, d2u 
    REAL (pr), DIMENSION (neq,ng,dim) :: du_back, du_for
    REAL (pr), DIMENSION (n) :: coef
    INTEGER :: i, ieq
    INTEGER :: meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr), DIMENSION (n) :: Fy,highpass,delta_k, mask


    
  END SUBROUTINE hyper_post_process

  SUBROUTINE shift_by (phiFlux, newPhi, n, dir) !--Maintain Monotonicity
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, dir
    REAL (pr), DIMENSION (n, dim), INTENT (IN) :: phiFlux
    REAL (pr), DIMENSION (n, dim), INTENT (OUT) :: newPhi
    REAL (pr), DIMENSION (n,dim) :: du, d2u
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

    ! Shift in positive direction
    IF ( dir == 1) THEN
       CALL c_diff_fast(phiFlux(:,1:dim), du(:,:), d2u(:,:), j_lev, n, 4, 10, 1, 1, 1) 
       newPhi(:,1:dim) = phiFlux(:,1:dim) + h_arr(1:dim,:)*du(:,1:dim)
    ELSE IF ( dir == -1 ) THEN
       CALL c_diff_fast(phiFlux(:,1:dim), du(:,:), d2u(:,:), j_lev, n, 2, 10, 1, 1, 1) 
       newPhi(:,1:dim) = phiFlux(:,1:dim) - h_arr(1:dim,:)*du(:,1:dim)
    ELSE
       newPhi = phiFlux
    END IF

  END SUBROUTINE shift_by

SUBROUTINE hyperbolic(uh, ng, rhs)
  IMPLICIT NONE
  INTEGER :: ng, ieq,nb,i,ib,idim
  REAL (pr), DIMENSION (ng,n_integrated) :: uh
  REAL (pr), DIMENSION (ng*n_integrated), INTENT (INOUT) :: rhs
  REAL (pr), DIMENSION (ng,n_integrated) :: F
  REAL (pr), DIMENSION (n_integrated,ng,dim) :: du, du_back, du_for, d2u
  INTEGER :: shift
  REAL (pr), DIMENSION(dim,ng) :: h_arr
  REAL (pr), DIMENSION(dim) :: hhx

  CALL get_all_local_h (h_arr)
  hhx(1:dim)=MINVAL(h_arr(1:dim,:))

  IF (limiter >= 0) THEN
     F(1:ng,1:n_integrated) = uh(1:ng,1:n_integrated)
     CALL c_diff_fast(F(1:ng,1:n_integrated), du_back(1:n_integrated,1:ng,1:dim), d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 2, 10, n_integrated, 1, n_integrated) 
     CALL c_diff_fast(F(1:ng,1:n_integrated),du_for(1:n_integrated,1:ng,1:dim),d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 4, 10, n_integrated, 1, n_integrated) 

     DO ieq=1,n_integrated
        DO idim=1,dim
        ! Calculate second order derivative
           shift=(ieq-1)*ng
           rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
                - 0.5_pr*v_back(1:ng,idim)*a_back(1:ng,idim)*du_back(ieq,1:ng,idim) &
                + 0.5_pr*v_for(1:ng,idim)*a_for(1:ng,idim)*du_for(ieq,1:ng,idim) 
        END DO
     END DO

  END IF
END SUBROUTINE hyperbolic

SUBROUTINE hyperbolic_diag(rhs, ng)
  IMPLICIT NONE
  INTEGER :: ng, ieq,nb,i,ib, idim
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
        DO idim=1,dim
        ! Calculate second order derivative
           shift=(ieq-1)*ng
           rhs(shift+1:shift+ng) = rhs(shift+1:shift+ng) &
                - 0.5_pr*(1.0_pr-v_back(1:ng,idim))*a_back(1:ng,idim)*du_back(ieq,1:ng,idim) &
                + 0.5_pr*(1.0_pr-v_for(1:ng,idim))*a_for(1:ng,idim)*du_for(ieq,1:ng,idim)
        END DO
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
  INTEGER n_var_pressure, n_var_reaction, n_var_heat, n_var_vMask
  REAL (pr) :: delta, gamma, radius
  REAL (pr) :: Bhat, E_act, qHeat, qDepos ! Reaction variables
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, esle Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhsdiag

  REAL (pr) :: xL, xR, t_init, t_final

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

    n_integrated = 2+dim +1
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 5
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0

    n_var_pressure  = n_var_time_levels + 3 !pressure
    n_var_reaction = n_var_time_levels + 2 ! Reaction rate
    n_var_heat = n_var_time_levels + 1 ! Heat addition
    n_var_vMask = n_var_time_levels + 5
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

       WRITE (u_variable_names(1), u_variable_names_fmt) 'Density'
       WRITE (u_variable_names(2), u_variable_names_fmt) 'X-Momentum'
       WRITE (u_variable_names(3), u_variable_names_fmt) 'Energy'
       WRITE (u_variable_names(4), u_variable_names_fmt) 'Fuel'

       WRITE (u_variable_names(5), u_variable_names_fmt) 'Heat'
       WRITE (u_variable_names(6), u_variable_names_fmt) 'Reaction'
       WRITE (u_variable_names(7), u_variable_names_fmt) 'Pressure'
       WRITE (u_variable_names(8), u_variable_names_fmt) 'Temperature'
       WRITE (u_variable_names(9), u_variable_names_fmt) 'vMask'


    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_var_reaction,0)     = .TRUE. !--Initially adapted variables at first time level

    n_var_adapt(1:n_var_reaction,1)     = .TRUE. !--After first time step adapt on 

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

  SUBROUTINE explicit_predict (uIn, uPredict,nwlt,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt*neq), INTENT (IN) :: uIn
    REAL (pr), DIMENSION (nwlt*neq), INTENT (OUT) :: uPredict
    REAL (pr), DIMENSION (nwlt) :: scalar
    REAL (pr), DIMENSION (nwlt*neq) :: rhs, uTemp
    INTEGER :: i
    print*, 'in explicit_predict ', nwlt*neq

    scalar = 0.0_pr
    ng = nwlt
    rhs = user_rhs(uIn,scalar)
    uPredict = uIn +dt*rhs

!!$    uPredict = maxima_filter(uPredict,nwlt,neq)
 
  END SUBROUTINE explicit_predict

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i,j,k, step !TEST
    REAL (pr) :: xL, xR
    REAL (pr), DIMENSION (nlocal) :: p,rho, Ux,Ya,Uy

! 
! User defined variables
!

    rho = 1.0_pr
    p=0.7142857E+00

    u(:,1) = rho
    u(:,4) = rho
    u(:,2) = 0.0_pr
    u(:,3) = p(:)/(gamma-1.0_pr) + 0.5_pr*u(:,2)**2/rho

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
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    DO ie = 2, ne_local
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
                IF( face(1) == -1  ) THEN                          ! Xmin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN !Momentum Equations
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == dim + 3) THEN ! Fuel Condition
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(iloc(1:nloc)+shift)/u(iloc(1:nloc))*du(1,iloc(1:nloc),1)  !Mixed Boundary condition
                   ELSE !Continuity and Energy equations
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                ELSE IF( face(1) == 1  ) THEN                      ! Xmax face (entire face) 
                   IF(ie == 2) THEN
!                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - U_wall*u(iloc(1:nloc)) !rho*u=rho*Uw
!                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
 !                     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
  !                    Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - T_top/gamma/(gamma-1.0_pr)*u(iloc(1:nloc)) !rho*e=gamma/(gamma-1)*Tw
                   END IF
                END IF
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
!!$    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

    DO ie = 2, ne_local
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
                IF( face(1) == -1  ) THEN                          ! Xmin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == dim + 3) THEN ! Fuel Condition
!                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions
                   ELSE 
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions

                   END IF
                ELSE IF( face(1) == 1  ) THEN                      ! Xmax face (entire face) 
                   IF(ie == 2 ) THEN
!                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
!                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                      Lu_diag(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == dim + 2) THEN
!                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   END IF
                END IF
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
!!$                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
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

    DO ie = 2, ne_local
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
                IF( face(1) == -1  ) THEN                          ! Xmin face (entire face) 
                   IF(ie >= 2 .AND. ie <= dim +1) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(ie == dim + 3) THEN ! Fuel Condition
!                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Neumann conditions
                   END IF
                ELSE IF( face(1) == 1  ) THEN                      ! Xmax face (entire face) 
                   IF(ie == 2 ) THEN
!                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF(ie >= 3 .AND. ie <= dim +1) THEN
!                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(ie == dim + 2) THEN
!                      rhs(shift+iloc(1:nloc)) = 0.0_pr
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
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
!!$    REAL (pr), DIMENSION (n) :: user_rhs
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    INTEGER :: i, j, ie, shift
    INTEGER, PARAMETER :: meth=0
    REAL (pr), DIMENSION (n_integrated,ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,n_integrated) :: S
    REAL (pr), DIMENSION (ng) :: p, Yf, TT, Wi

    !set up for arbitrary dimensionality

    p(:) = (gamma-1.0_pr)*( u_integrated(:,dim+2)-0.5_pr*SUM(u_integrated(:,2:1+dim)**2,DIM=2)/u_integrated(:,1) ) ! pressure
    Yf = u_integrated(:,4)/u_integrated(:,1) ! Fuel mass fraction

    TT = gamma*p/u_integrated(:,1)

!!$    Wi(1:ng) = Bhat*u_integrated(1:ng,4)*EXP(-1.0_pr/(E_act*TT(1:ng)))
    Wi = w_e(u_integrated, u_integrated, ng, n_integrated, 0)

    user_rhs = 0.0_pr

    ! Create flux
    F(:,1,1) = u_integrated(:,2)
    F(:,2,1) = u_integrated(:,2)**2/u_integrated(:,1) + p(:)
    F(:,3,1) = (u_integrated(:,3)+p)*u_integrated(:,2)/u_integrated(:,1)
    F(:,4,1) = u_integrated(:,2)*Yf
    
    CALL c_diff_fast(F(1:ng,1:n_integrated,1), du(1:n_integrated,1:ng,1:dim), d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 0, 10, n_integrated,1,n_integrated)

    ! Create source term
!!$    S(:,1) = -1.0_pr/x(:,1)*u_integrated(:,2)
!!$    S(:,2) = -1.0_pr/x(:,1)*(F(:,2,1)-p)
!!$    S(:,3) = -1.0_pr/x(:,1)*F(:,3,1)
    S = 0.0_pr
    S(:,3) = qHeat*Wi/(gamma-1.0_pr) + heat_addition(ng,t)
    S(:,4) = -Wi

    DO i = 1, n_integrated
       shift=(i-1)*ng
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,1:ng,1) +S(1:ng,i)  ! -dF_ij/dx_j
    END DO



!!$    CALL jacobian (u_integrated, ng, n_integrated, gamma)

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
    REAL (pr), DIMENSION (ng,n_integrated) :: S
    REAL (pr), DIMENSION (ng) :: p_b, p, Yf, Yf_b, TT, TT_b, Wi

    !set up for arbitrary dimensionality
    user_Drhs = 0.0_pr


!!$    DO ie=1,n_integrated
!!$       F(:,ie,1) = 0.0_pr
!!$       DO i=1,n_integrated
!!$          F(1:ng,ie,1)=F(1:ng,ie,1)+A(ie,i,1:ng)*u(1:ng,i)
!!$       END DO
!!$    END DO
!!$
!!$
    p_b(:) = (gamma-1.0_pr)*( u_prev(:,dim+2)-0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1) ) ! pressure
    p(:) = (gamma-1.0_pr)*( u(:,dim+2) - SUM(u_prev(:,2:1+dim)*u(:,2:1+dim),DIM=2)/u_prev(:,1) &
                                + 0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1)**2*u(:,1) ) ! pressure
    Yf_b = u_prev(:,4)/u_prev(:,1)
    Yf = (u_prev(:,1)*u(:,4)-u_prev(:,4)*u(:,1))/u_prev(:,1)**2

    TT_b = gamma*p_b/u_prev(:,1)
    TT = gamma*1.0_pr/u_prev(:,1)**2*(u_prev(:,1)*p-p_b*u(:,1))

!!$    Wi(1:ng) = Bhat*EXP(-1.0_pr/(E_act*TT_b(1:ng)))*(u(1:ng,4) &
!!$       + u_prev(1:ng,4)/(E_act*TT_b(1:ng)**2)*TT(1:ng))

    
    Wi = w_e(u, u_prev, ng, n_integrated, 1)

    F(:,1,1) = u(:,2)
    F(:,2,1) = 2.0_pr*u_prev(:,2)*u(:,2)/u_prev(:,1)-u_prev(:,2)**2*u(:,1)/u_prev(:,1)**2 + p(:)
    F(:,3,1) = (u(:,3)+p)*(u_prev(:,2)/u_prev(:,1)) + (u_prev(:,3)+p_b)*(u(:,2)/u_prev(:,1) &
         - u_prev(:,2)*u(:,1)/u_prev(:,1)**2)
    F(:,4,1) = u_prev(:,2)*Yf + u(:,2)*Yf_b
!!$    F(:,4,1) = u(:,2)

    ! Create source term
!!$    S(:,1) = -1.0_pr/x(:,1)*u(:,2)
!!$    S(:,2) = -1.0_pr/x(:,1)*(F(:,2,1)-p)
!!$    S(:,3) = -1.0_pr/x(:,1)*F(:,3,1)
    S=0.0_pr
    S(:,3) = qHeat*Wi/(gamma-1.0_pr)
    S(:,4) = -Wi

    CALL c_diff_fast(F(1:ng,1:n_integrated,1), du(1:n_integrated,1:ng,1:dim), d2u(1:n_integrated,1:ng,1:dim), j_lev, ng, 0, 10, n_integrated,1,n_integrated)
    DO i = 1, n_integrated
       shift=(i-1)*ng
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(i,:,1) +S(:,i)
    END DO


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
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    INTEGER :: i, status
    REAL (pr) :: qChem, xPos
    REAL (pr), DIMENSION (nwlt,dim) :: pMask
    CHARACTER (LEN=256)  :: qFileName, fileName

    CALL get_all_local_h (h_arr)
!
! Generate statisitics with variables previously defined in this module
!

!
! Integrate chemical heat release and save in file
!

    qChem = 0.0_pr
    DO i=1,nwlt
       qChem = qChem + h_arr(1,i)*u(i,6)
    END DO

    print*, '*********************************************'
    print*, 'qHeat: ', qChem
     qFileName = 'results/'//TRIM(file_gen)//'qChem.txt'

    IF (startup_flag) THEN
       OPEN (UNIT=20,FILE=qFileName,ACTION='WRITE',FORM='FORMATTED',STATUS='UNKNOWN',IOSTAT=status)
    ELSE
       OPEN (UNIT=20,FILE=qFileName,ACTION='WRITE',FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND', IOSTAT=status)
    END IF

  IF(status == 0) THEN
     WRITE (*,FMT=100,IOSTAT=status) t, qChem
     WRITE (UNIT=20,FMT=100) t, qChem
100 FORMAT ( es10.4, 2x, es10.4 )
  END IF
  
  CLOSE (20)




    fileName = 'results/'//TRIM(file_gen)//'pPoints.txt'

    IF (startup_flag) THEN
       OPEN (UNIT=30,FILE=fileName,ACTION='WRITE',FORM='FORMATTED',STATUS='UNKNOWN',IOSTAT=status)
       CLOSE (UNIT=30,STATUS='DELETE')
       OPEN (UNIT=30,FILE=fileName,ACTION='WRITE',FORM='FORMATTED',STATUS='NEW',IOSTAT=status)
    ELSE
       OPEN (UNIT=30,FILE=fileName,ACTION='WRITE',FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND', IOSTAT=status)
    END IF

!    pMask = maxima_filter(u(:,n_var_pressure),nwlt,1)
!    IF(ALLOCATED(vMaskg)) pMask(:,1) = pMask(:,1)*vMaskg
  IF(status == 0) THEN
     DO i=1,nwlt
           IF (u(i,n_var_vMask) > 0.9_pr) THEN
!           IF (pMask(i,1) > 0.9_pr) THEN
              WRITE (UNIT=30,FMT=200) x(i,1), t
200           FORMAT ( es10.4, 2x, es10.4 )
           END IF
     END DO
  END IF
  
  CLOSE (30)

    print*, '*********************************************'
 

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

  call input_real ('xL',xL,'stop',' xL: left boundary for heat addition')
  call input_real ('xR',xR,'stop',' xR: right boundary for heat addition')
  call input_real ('t_init',t_init,'stop',' t_init: Time for heat to start')
  call input_real ('t_final',t_final,'stop',' t_final: Time for heat to stop')
!!$  call input_real ('T_top',T_top,'stop',' T_top: non-dimensional temperature of the top wall ')
!!$  call input_real ('U_wall',U_wall,'stop',' U_wall: non-dimensional velocity of the top wall')
  call input_real ('delta',delta,'stop',' delta: width of initial shock')
  call input_real ('gamma',gamma,'stop',' gamma: specific heat ratio')
  call input_real ('radius',radius,'stop',' radius: Where initial discontinuity lies')
  call input_real ('Bhat',Bhat,'stop',' Bhat: Reaction pre-exponential factor')
  call input_real ('E_act',E_act,'stop',' E_act: Reaction activation Energy')
  call input_real ('qHeat',qHeat,'stop',' qHeat: Heat of reaction')
  call input_real ('qDepos',qDepos,'stop',' qDepos: Magnitude of thermal deposition increase')


  call input_real ('eps_high',eps_high,'stop',' eps_high: error upper bound')
  call input_real ('eps_low',eps_low,'stop',' eps_low: error lower bound')
  call input_real ('eps_hyper',eps_hyper,'stop',' eps_hyper: epsilon used in maxima_filter')
  call input_real ('limiter',limiter,'stop',' limiter: limiter used by hyperbolic solver')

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
    REAL (pr), DIMENSION (nwlt,dim) :: du, d2u
    REAL (pr), DIMENSION (nwlt) :: Fy,c, We
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr) :: hhx
    
    CALL get_all_local_h (h_arr)

    IF(.NOT. flag) THEN
       c = SQRT( gamma*(gamma-1.0_pr)* &
            ( u(:,dim+2)-0.5_pr*SUM(u(:,2:1+dim)**2,DIM=2)/u(:,1)) ) ! sound speed
       CALL hyper_pre_process (u, nwlt, 1,c)
    END IF

    meth=1

    u(:,n_var_pressure) = gamma*(gamma-1.0_pr)*( u(:,dim+2) &
      -0.5_pr*SUM(u(:,2:1+dim)**2,DIM=2)/u(:,1) ) ! pressure
    u(:,n_var_heat) = heat_addition(nwlt, t_local)
    We = w_e(u, u, nwlt, n_integrated, 0)
    u(:,n_var_reaction) = We*qHeat/(gamma-1.0_pr) !u(:,2)/u(:,1)
    u(:,n_var_reaction+2) = u(:,n_var_pressure)/u(:,1) ! Temperature
    u(:,n_var_reaction+3) = vMask(:,1)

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

    c = SQRT( gamma*(gamma-1.0_pr)* &
         ( u(:,dim+2)-0.5_pr*SUM(u(:,2:1+dim)**2,DIM=2)/u(:,1)) ) ! pressure

    CALL get_all_local_h (h_arr)
    

    DO i = 1, dim
       cfl(i) = MAXVAL( (ABS(u(:,1+i)/u(:,1))+c(:))* dt/h_arr(i,:) ) 
!!$       cfl(1) = dt/h_arr(1,i)
    END DO
    cfl_out = MAX (cfl_out, MAXVAL(cfl))
    cfl_hyper = cfl_out

  END SUBROUTINE user_cal_cfl

  SUBROUTINE pre_time_step (u, nwlt, neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(INOUT) :: u
    REAL (pr), DIMENSION(nwlt) :: c
    INTEGER :: i

    c = SQRT( gamma*(gamma-1.0_pr)* &
         ( u(:,dim+2)-0.5_pr*SUM(u(:,2:1+dim)**2,DIM=2)/u(:,1)) ) ! pressure

    CALL hyper_pre_process(u,nwlt,neq,c)

  END SUBROUTINE pre_time_step

  SUBROUTINE post_time_step (u, n, neq, dt)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), INTENT (IN) :: dt
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u
    REAL (pr), DIMENSION (n,neq) :: uh, uh_old
    REAL (pr), DIMENSION(nwlt) :: c


  END SUBROUTINE post_time_step
  !******************************************************************************************
  !************************************* SGS MODEL ROUTINES *********************************
  !******************************************************************************************

FUNCTION w_e (u, u_b, n, ne, regime)
  IMPLICIT NONE
  INTEGER :: n, ne, regime
  REAL (pr), DIMENSION (n,ne), INTENT (IN) :: u, u_b
  REAL (pr), DIMENSION (n) :: w_e
  REAL (pr), DIMENSION (n) :: TT_b, TT, rho_b, rho, p_b, p
  REAL (pr), DIMENSION (n) :: Ux_b,Ux,Uy_b,Uy
  INTEGER :: i

  rho_b = u_b(1:n,1)
  p_b(1:n) = (gamma-1.0_pr)*(u_b(1:n,2+dim)-0.5d0*(u_b(1:n,2)**2)/rho_b(1:n))
  TT_b(1:n) = gamma*p_b/rho_b
!!$  TT_b(1:n) = p_b/rho_b

  Ux_b  = u_b(1:n,2)/rho_b(1:n)

  ! Rhs term
  IF( regime == 0) THEN
!!$     w_e(1:n) = Bhat/gamma*u_b(1:n,1)*EXP(-1.0_pr/(E_act*TT_b(1:n)))
     w_e(1:n) = Bhat/gamma*u_b(1:n,4)*EXP(-1.0_pr/(E_act*TT_b(1:n)))
  ELSE
  rho = u(1:n,1)
  Ux  = (u(1:n,2)-rho*Ux_b)/rho_b(1:n)
  p   = (gamma-1.0_pr)*(u(:,2+dim)-0.5_pr*rho*(Ux_b**2)-rho_b*(Ux_b*Ux))!&
!!$  p = (gamma-1.0_pr) * ( u(1:n,4)+u_b(1:n,2)/rho_b(1:n)*( -u(1:n,2) &
!!$       + 0.5_pr*u_b(1:n,2)/rho_b(1:n)*rho(1:n) ) + u_b(1:n,3)/rho_b(1:n) &
!!$       * (-u(1:n,3) + 0.5_pr*u_b(1:n,3)/rho_b(1:n)*rho(1:n) ) )


  TT = gamma*(rho_b*p-p_b*rho)/rho_b**2
!!$  TT = 1.0_pr/rho_b**2*(rho_b*p-p_b*rho)

!!$  w_e(1:n) = Bhat/gamma*EXP(-1.0_pr/(E_act*TT_b(1:n)))*(rho(1:n)+rho_b(1:n)*TT(1:n) &
!!$       /(E_act*TT_b(1:n)**2))
  w_e(1:n) = Bhat/gamma*EXP(-1.0_pr/(E_act*TT_b(1:n)))*(u(1:n,4) &
       + u_b(1:n,4)/(E_act*TT_b(1:n)**2)*TT(1:n))

  END IF

END FUNCTION w_e

FUNCTION heat_addition (n, t)
  IMPLICIT NONE
  INTEGER :: n
  REAL (pr), DIMENSION (n) :: heat_addition
  REAL (pr), INTENT (IN) ::  t
  REAL (pr)::  pi,f_s, z_i

  pi = ASIN(1.0_pr)*2.0_pr
  z_i = (xL+xR)/2.0_pr
  f_s = 0.7_pr*(tanh(5.0_pr*(t-t_init))-tanh(5.0_pr*(t-t_final)))

  heat_addition = qDepos*3.0_pr*f_s*COS(pi/4.0_pr*(z_i-x(:,1))) &
       *0.5_pr*(sign(1.0_pr,(x(:,1)-xL))-sign(1.0_pr,(x(:,1)-xR)))
  
  

END FUNCTION heat_addition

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
