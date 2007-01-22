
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

  REAL (pr) :: nu, dt_hyp
  REAL (pr), DIMENSION (:), ALLOCATABLE :: deriv, explicit_2nd, explicit_Nnd, vMask,replaceR, v_back, v_for
  LOGICAL, DIMENSION (:), ALLOCATABLE :: replace


CONTAINS


  SUBROUTINE hyper_pre_process (u,n,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u
    REAL (pr), DIMENSION (n) :: Fy,highpass,delta_k
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr) :: up_bound_l, hhx, a_s

    meth=0
    up_bound_l=0.001_pr
    a_s = 1.0_pr


    CALL get_all_local_h (h_arr)
    uh = u

    IF (dt_hyp == 0.0_pr) dt_hyp = 0.5_pr*MINVAL(h_arr(1,:))
!!$    IF (dt_hyp == 0.0_pr) dt_hyp = MINVAL(h_arr(1,:))

    meth = 0
    Fy(:) = uh(:,1)
    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, meth, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx       

    IF(ALLOCATED(deriv)) DEALLOCATE(deriv)
    ALLOCATE(deriv(1:n))
    deriv(:) = u(:,1)

    IF(ALLOCATED(explicit_2nd)) DEALLOCATE(explicit_2nd)
    ALLOCATE(explicit_2nd(1:n))
    print*, 'dt_hyp in pre_process ', dt_hyp

    explicit_2nd(:) = uh(:,1) - dt_hyp*du(1,:,1)


    ! Create N-order estimate
    meth = 1
    Fy(:) = uh(:,1)
    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, meth, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx       
    IF(ALLOCATED(explicit_Nnd)) DEALLOCATE(explicit_Nnd)
    ALLOCATE(explicit_Nnd(1:n))
    explicit_Nnd(:) = uh(:,1) - dt_hyp*du(1,:,1)

    ! Create vMask
    highpass(:) = uh(:,1)!explicit_Nnd(:)!uh(:,1)
    Fy(:) = highpass(:)
    CALL local_highpass_filt(highpass, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx       
    delta_k(1:n) = SIGN(1.0_pr,du(1,1:n,1))*MAX(up_bound_l,h_arr(1,1:n)*ABS(du(1,1:n,1)))
    IF(ALLOCATED(vMask)) DEALLOCATE(vMask)
    ALLOCATE(vMask(1:n))
!!$    vMask = highpass/delta_k
    vMask = 2.0_pr*ABS(highpass)/ABS(delta_k)

    vMask = MIN(1.0_pr, vMask)

!   Find finest level of resolution neighborhood
  highpass = uh(:,1)
  CALL c_wlt_trns (highpass, 1, 1, 1, 1, 1)
  CALL wlt_filt(highpass, n, j_lev, j_mx-1, -1)
  CALL nbhd_wlt(highpass, 0.001_pr, n, n_diff, PRODUCT(nxyz(1:dim)+1-prd(1:dim)))

!!$  vMask = 1.0_pr

!  vMask = vMask*highpass

!vMask = 0.0_pr
  explicit_2nd = ABS(highpass)





!!$    highpass(:) = explicit_Nnd(:)!uh(:,1)
!!$    Fy(:) = highpass(:)
!!$    CALL local_highpass_filt(highpass, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
!!$    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1) 
!!$    delta_k(1:n) = SIGN(1.0_pr,du(1,1:n,1))*MAX(up_bound_l,h_arr(1,1:n)*ABS(du(1,1:n,1)))
!!$    vMask = MIN(1.0_pr,MAX(vMask,2.0_pr*ABS(highpass)/ABS(delta_k)))
!!$    vMask = 2.0_pr*ABS(highpass)/ABS(delta_k)
!!$    vMask = MAX(vMask,2.0_pr*ABS(highpass)/ABS(delta_k))

!!$    vMask = MIN(1.0_pr,MIN(vMask,2.0_pr*ABS(highpass)/ABS(delta_k)))

!!$    DO i=1,n
!!$       IF( vMask(i) <= 1.0_pr) vMask(i) = 0.0_pr
!!$       IF( vMask(i) > 1.0_pr) vMask(i) = 1.0_pr
!!$    END DO

    IF(ALLOCATED(v_for)) DEALLOCATE(v_for)
    ALLOCATE(v_for(1:n))
    IF(ALLOCATED(v_back)) DEALLOCATE(v_back)
    ALLOCATE(v_back(1:n))

    CALL backward_forward (v_back, v_for, n, 1)
!!$vMask=0.0_pr
!!$    v_for = vMask
!!$    v_back = vMask

!    vMask = v_for + v_back
!pause

!vMask = vMask**4

!!$vMask = 0.0_pr
!    CALL nbhd_wlt(vMask, 1.0_pr, n, 1, PRODUCT(nxyz(1:dim)+1-prd(1:dim)))

! Test vMask with u instead of prediction
!!$    highpass(:) = u(:,1)!uh(:,1)
!!$    Fy(:) = highpass(:)
!!$    CALL local_highpass_filt(highpass, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
!!$    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx       
!!$    delta_k(1:n) = SIGN(1.0_pr,du(1,1:n,1))*MAX(up_bound_l,h_arr(1,1:n)*ABS(du(1,1:n,1)))
!!$    explicit_Nnd = 2.0_pr*ABS(highpass)/ABS(delta_k)
!!$
!!$! Test
!!$    vMask = explicit_Nnd
!!$    DO i=1,n
!!$!       IF( vMask(i) <= 0.2_pr) vMask(i) = 0.0_pr
!!$       IF( vMask(i) > 1.0_pr) vMask(i) = 1.0_pr
!!$    END DO



!    vMask = vMask**2    CALL clipping(u,n,1)

!    vMask = 1.0_pr
!!$    print*, 'nxyz ', nxyz(1:dim)

  END SUBROUTINE hyper_pre_process

  SUBROUTINE hyper_post_process (u,n,neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n,neq) :: uh
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u 
    REAL (pr), DIMENSION (n) :: coef
    INTEGER :: i
    REAL (pr) :: up_bound_l
    INTEGER :: meth
    REAL (pr), DIMENSION(dim,n) :: h_arr
    REAL (pr), DIMENSION (n,neq,dim) :: F
    REAL (pr), DIMENSION (n) :: Fy,highpass,delta_k

    up_bound_l = 0.001_pr

    CALL get_all_local_h (h_arr)

    uh = u
    F(:,1,1) = uh(:,1)

!!$    meth = 0
!!$    Fy(:) = uh(:,1)
!!$    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, meth, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx       
!!$    explicit_2nd(:) = uh(:,1) - h_arr(1,:)*du(1,:,1)

    meth=1
    CALL c_diff_fast(F(:,1,1), du(1,:,:), d2u(1,:,:), j_lev, n, meth, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx_k
    u(:,1) = uh(:,1) - dt_hyp*du(1,:,1) 


!!$    CALL c_diff_fast(F(:,1,1), du(1,:,:), d2u(1,:,:), j_lev, n, 4, 10, 1, 1, 1) 
!!$    F(:,1,1) = vMask(:)*h_arr(1,:)*du(1,:,1)
!!$    CALL c_diff_fast(F(:,1,1), du(1,:,:), d2u(1,:,:), j_lev, n, 2, 10, 1, 1, 1) 
!!$    u(:,1) = u(:,1) + 0.5_pr*dt_hyp*du(1,:,1) 


!!$    CALL clipping(u(1:n,1),n,1)
!!$    u(:,1) = u(:,1) + 0.5_pr*h_arr(1,:)*du(1,:,1) 

!!$    CALL c_diff_fast(F(:,1,1), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 01, 1, 1, 1) 
!!$    u(:,1) = u(:,1) + 0.5_pr*h_arr(1,:)*d2u(1,:,1) 

!!$    u(:,1) = 0.0_pr

!!$
!!$    IF(ALLOCATED(replace)) DEALLOCATE(replace)
!!$    ALLOCATE(replace(1:n))
!!$    replace = .FALSE.
!!$    DO i=1,n
!!$       IF(ABS(explicit_2nd(i)-u(i,1)) > up_bound_l) replace(i) = .TRUE.
!!$    END DO
!!$    IF(ALLOCATED(replaceR)) DEALLOCATE(replaceR)
!!$    ALLOCATE(replaceR(1:n))
!!$    replaceR = 0.0_pr
!!$    DO i=1,n
!!$       replaceR(i) = ABS(explicit_2nd(i)-u(i,1))
!!$    END DO
!!$
!!$    DO i=1,n
!!$       IF(replaceR(i) > up_bound_l ) u(i,1) = explicit_2nd(i)
!!$    END DO

  END SUBROUTINE hyper_post_process

  SUBROUTINE clipping (u, n, ieq) !--Set Localized diffusion
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, ieq
    REAL (pr), DIMENSION (n, ieq), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (n) :: d_k, delta_k,clip_k
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u
    REAL (pr), DIMENSION (n) :: Fy
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr) :: up_bound_l, hhx
   INTEGER :: i,j,k,ie,meth

    meth=0
    up_bound_l = 1e-12_pr
    up_bound_l=0.001_pr
    CALL get_all_local_h (h_arr)
    hhx = MINVAL(h_arr)
print*, 'hhx ', hhx

!!$    DO ie=1,ieq
    ie=1
       Fy(1:n)= u(1:n,1)
       CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, meth, 11, 1, 1, 1) ! du(i,:,k)=dF_ij/dx       CALL c_diff_fast (Fy, du, d2u, j_lev, n, 0, 11)
       delta_k = 2.0_pr*MAX(up_bound_l,hhx*ABS(du(1,1:n,1)))
!!$       delta_k = 2.0_pr*hhx*ABS(du(1,1:n,1))
       d_k = -hhx**2/2.0_pr*d2u(1,1:n,1)/delta_k
!!$  delta_k = 2.0_pr*SIGN(du(1:n,1),1.0_pr)*MAX(up_bound_l,hhx*ABS(du(1:n,1)))
!!$  d_k = ABS(-hhx**2/2.0_pr*d2u(1:n,1)/delta_k)


       clip_k=0.0_pr
       DO i=1,n
          IF(d_k(i) >=  0.5_pr) clip_k(i) = (d_k(i)-0.5_pr)*delta_k(i)
          IF(d_k(i) <= -0.5_pr) clip_k(i) = (d_k(i)+0.5_pr)*delta_k(i)
       END DO

       u(:,ie) = u(:,ie)-clip_k(:)

!!$       explicit_Nnd(:) = u(:,ie)!clip_k(:)
print*, 'max/min u ------------------------------', MAXVAL(u(:,1)), MINVAL(u(:,1))
print*, 'max/min u', MAXVAL(clip_k), MINVAL(clip_k)
       
!!$  u(:,ie) = d_k
!!$  u(:,ie) = clip_k
!!$    END DO

  END SUBROUTINE clipping

  SUBROUTINE monotonic (u_old, u_new, n, ieq) !--Maintain Monotonicity
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, ieq
    REAL (pr), DIMENSION (n, ieq), INTENT (INOUT) :: u_old,u_new
    REAL (pr), DIMENSION (n) :: d_k, d_bar, delta_k,clip_k,u_bar
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u
    REAL (pr), DIMENSION (n) :: Fy,highpass,highpass_new, u_new_bar, delta,mask
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr) :: up_bound_l, hhx
    INTEGER :: i,j,k,ie,meth


    up_bound_l = 1.0E-3
    CALL get_all_local_h (h_arr)

    highpass(:) = u_old(:,1)
    Fy(:) = highpass(:)
    CALL local_highpass_filt(highpass, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1) 
    delta_k(1:n) = h_arr(1,1:n)*ABS(du(1,1:n,1))

    highpass = -2.0_pr*highpass
    d_k(:) = u_new(:,1)-u_old(:,1)
    d_bar = 0.0_pr

!!$    highpass_new(:) = u_new(:,1)
!!$    Fy(:) = highpass_new(:)
!!$    CALL local_highpass_filt(highpass_new, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
!!$    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1)
!!$    delta(1:n) = SIGN(1.0_pr,du(1,1:n,1))*MAX(up_bound_l,h_arr(1,1:n)*ABS(du(1,1:n,1)))
!!$    highpass_new = 2.0_pr*ABS(highpass_new)/ABS(delta)

    mask = 0.0_pr
    DO i=1,n
       IF ( d_k(i) > 0.0_pr ) d_bar(i) = MIN(d_k(i), highpass(i) + delta_k(i))
       IF ( d_k(i) < 0.0_pr ) d_bar(i) = MAX(d_k(i), highpass(i) - delta_k(i))
       IF ( d_bar(i) == d_k(i) ) mask(i) = 1.0_pr
    END DO

!!$    explicit_Nnd = u_new(:,1)
!!$
!!$    u_new_bar = u_old(:,1)+d_bar
!!$
!!$    highpass_new(:) = u_new_bar
!!$    Fy(:) = highpass_new(:)
!!$    CALL local_highpass_filt(highpass_new, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
!!$    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1) 
!!$    delta(1:n) = SIGN(1.0_pr,du(1,1:n,1))*MAX(up_bound_l,h_arr(1,1:n)*ABS(du(1,1:n,1)))
!!$    highpass_new = 2.0_pr*ABS(highpass_new)/ABS(delta)*mask
!!$
!!$    DO i=1,n
!!$       IF ( highpass_new(i) >= 1.0_pr ) THEN
!!$          IF ( d_k(i) > 0.0_pr ) d_bar(i) = highpass(i) - delta_k(i)
!!$          IF ( d_k(i) < 0.0_pr ) d_bar(i) = highpass(i) + delta_k(i)
!!$       END IF
!!$    END DO
!!$


    u_new(:,1) = u_old(:,1)+d_bar
!!$    u_new_bar = u_old(:,1)+d_bar
!!$
!!$    highpass_new = 0.0_pr
!!$
!!$    highpass_new(:) = u_new_bar(:)
!!$    Fy(:) = highpass_new(:)
!!$    CALL local_highpass_filt(highpass_new, j_lev, n, 1, 1, 1, 1,1, .FALSE. )
!!$    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, n, 0, 10, 1, 1, 1) 
!!$    delta(1:n) = SIGN(1.0_pr,du(1,1:n,1))*MAX(up_bound_l,h_arr(1,1:n)*ABS(du(1,1:n,1)))
!!$
!!$    highpass_new = 2.0_pr*ABS(highpass_new)/ABS(delta)
!!$
!!$    u_new(:,1) = u_new_bar(:)
!!$
!!$    delta = u_new_bar-u_new(:,1)



!!$    explicit_2nd = mask
!!$    deriv = d_bar
!print*, 'delta ', delta_k
!!$    u_new(:,1) = u_new(:,1) + delta(:)

   END SUBROUTINE monotonic


  SUBROUTINE backward_forward (v_back, v_for, n, ieq) !--Maintain Monotonicity
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, ieq
    REAL (pr), DIMENSION (n, ieq), INTENT (OUT) :: v_back,v_for
    REAL (pr), DIMENSION (1,n,dim) :: du, d2u
    REAL (pr), DIMENSION (n) :: Fy
    INTEGER :: i,j,k,ie,meth
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    CALL get_all_local_h (h_arr)

    CALL c_diff_fast(vMask, du(1,:,:), d2u(1,:,:), j_lev, n, 4, 10, 1, 1, 1) 
!!$    v_back(:,1) = MAX(vMask, vMask + h_arr(1,:)*du(1,:,1))
    v_back(:,1) = (vMask + vMask + h_arr(1,:)*du(1,:,1))/2.0_pr
    CALL c_diff_fast(vMask, du(1,:,:), d2u(1,:,:), j_lev, n, 2, 10, 1, 1, 1) 
    v_for(:,1) = MAX(vMask, vMask - h_arr(1,:)*du(1,:,1))
!!$    v_for(:,1) = (vMask + vMask - h_arr(1,:)*du(1,:,1))/2.0_pr

  END SUBROUTINE backward_forward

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

       WRITE (u_variable_names(1), u_variable_names_fmt) 'u'
       WRITE (u_variable_names(2), u_variable_names_fmt) 'highpass'
       WRITE (u_variable_names(3), u_variable_names_fmt) 'derivative'
       WRITE (u_variable_names(4), u_variable_names_fmt) 'explicit_2nd'
       WRITE (u_variable_names(5), u_variable_names_fmt) 'vMask'
       WRITE (u_variable_names(6), u_variable_names_fmt) 'explicit_Nnd'
       WRITE (u_variable_names(7), u_variable_names_fmt) 'replaceR'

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

    F(1:ng,1,1) = 0.5_pr*u_integrated(1:ng,1)**2
    du=0.0_pr
    d2u=0.0_pr

    user_rhs = 0.0_pr
    CALL c_diff_fast(F(1:ng,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 10, 1, 1, 1) 
    i=1
    shift=(i-1)*ng
    user_rhs(1:ng) = user_rhs(1:ng) - du(1,1:ng,1) 

!!$print*, 'max_val ', MAXVAL(ABS(user_rhs(1:ng)))

    F(1:ng,1,1) = u_integrated(1:ng,1)

!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 4, 10, 1, 1, 1) 
!!$    F(:,1,1) = vMask(:)*du(1,:,1)
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 2, 10, 1, 1, 1) 
!!$
!!$    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + 0.5_pr*h_arr(1,1:ng)*du(1,1:ng,1) 



    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 2, 10, 1, 1, 1) 
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - 0.5_pr*v_back(1:ng)*du(1,1:ng,1) 
    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 4, 10, 1, 1, 1) 
    user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + 0.5_pr*v_for(1:ng)*du(1,1:ng,1) 




!!$
!!$    F(1:ng,1,1) = u(1:ng,1)
!!$    du=0.0_pr
!!$    d2u=0.0_pr
!!$
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 01, 1, 1, 1) 
!!$
!!$    user_rhs(1:ng) = user_rhs(1:ng) + vMask(1:ng)*0.5_pr*h_arr(1,1:ng)*d2u(1,1:ng,1)

!!$print*, 'max_val ', MAXVAL(ABS(user_rhs(1:ng)))
!!$pause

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
    F(1:ng,1,1) = u_prev(1:ng,1)*u(1:ng,1)

    user_Drhs = 0.0_pr
    j=1
    du=0.0_pr
    d2u=0.0_pr
    CALL c_diff_fast(F(1:ng,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 10, 1, 1, 1) ! du(i,:,k)=dF_ij/dx_k
    i=1
    shift=(i-1)*ng

    user_Drhs(1:ng) = user_Drhs(1:ng) - du(1,1:ng,1)  ! -dF_ij/dx    

!!$print*, 'max_val Drhs', MAXVAL(ABS(user_Drhs(1:ng)))

    F(1:ng,1,1) = u(1:ng,1)

!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 4, 10, 1, 1, 1) 
!!$    F(:,1,1) = vMask(:)*du(1,:,1)
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 2, 10, 1, 1, 1) 
!!$
!!$    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + 0.5_pr*h_arr(1,1:ng)*du(1,1:ng,1)


    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 2, 10, 1, 1, 1) 
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - 0.5_pr*v_back(1:ng)*du(1,1:ng,1) 
    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 4, 10, 1, 1, 1) 
    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + 0.5_pr*v_for(1:ng)*du(1,1:ng,1) 


!!$
!!$    F(1:ng,1,1) = u(1:ng,1)
!!$    du = 0.0_pr
!!$    d2u = 0.0_pr
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 01, 1, 1, 1) 
!!$
!!$    user_Drhs(1:ng) = user_Drhs(1:ng) + vMask(1:ng)*0.5_pr*h_arr(1,1:ng)*d2u(1,1:ng,1)

!!$print*, 'max_val Drhs', MAXVAL(ABS(user_Drhs(1:ng)))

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

    user_Drhs_diag(1:ng) = user_Drhs_diag(1:ng) - du_diag(1:ng,1)  ! -dF_ij/dx    

!!$    F(1:ng,1,1) = u(1:ng,1)
!!$
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 4, 10, 1, 1, 1) 
!!$    F(:,1,1) = du(1,:,1)
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 2, 10, 1, 1, 1) 
!!$
!!$    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + 0.5_pr*h_arr(1,1:ng)*du(1,1:ng,1)

!!$    F(1:ng,1,1) = u(1:ng,1)
!!$    du = 0.0_pr
!!$    d2u = 0.0_pr
!!$    CALL c_diff_fast(F(:,1,1), du(1,1:ng,:), d2u(1,1:ng,:), j_lev, ng, 1, 01, 1, 1, 1) 

    CALL c_diff_diag(du_diag_tmp, d2u_diag, j_lev, ng, 4, 4, 10)
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 2, 2, 10)

    user_Drhs_diag(1:ng) = user_Drhs_diag(1:ng) - v_for(1:ng)*v_back(1:ng)*0.5_pr*du_diag_tmp(1:ng,1)*du_diag(1:ng,1)

! Create u_prev from u_prev_timestep
!!$    DO ie = 1, ne
!!$       shift=(ie-1)*ng
!!$       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
!!$    END DO
!!$    !
!!$    ! Calculate Diagonal derivative term
!!$    !
!!$    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
!!$    !
!!$    !--Form right hand side of Euler Equations
!!$    !
!!$    DO j = 1, dim
!!$       F(:,1,j) = 0.0_pr
!!$       DO i = 1, dim ! (rho*u_i*u_j)'
!!$          F(:,i+1,j) = u_prev(:,j+1)/u_prev(:,1)
!!$       END DO
!!$       F(:,j+1,j) =  F(:,j+1,j) + u_prev(:,j+1)/u_prev(:,1) - (gamma-1.0_pr)*u_prev(:,j+1)/u_prev(:,1)
!!$       F(:,dim+2,j) = gamma*u_prev(:,j+1)/u_prev(:,1)
!!$    END DO
!!$    
!!$    IF(NS) THEN 
!!$       DO i = 1, dim
!!$          v_prev(:,i) = u_prev(:,1+i) / u_prev(:,1) ! u_i
!!$       END DO
!!$       p(:) = (gamma-1.0_pr)*( u_prev(:,dim+2)-0.5_pr*SUM(u_prev(:,2:1+dim)**2,DIM=2)/u_prev(:,1) ) ! pressure
!!$       v_prev(:,dim+1) = gamma* p / u_prev(:,1)  ! T
!!$       mu_prev(:) = v_prev(:,dim+1)**alpha/Re  ! viscosity / thermal conductivity
!!$       mu_T_prev(:) = alpha*v_prev(:,dim+1)**(alpha-1.0_pr)/Re*gamma*(gamma-1.0_pr)/u_prev(:,1)  ! dmu/dT * gamma*(gamma-1)/rho
!!$       ! mu_prev*(...)'
!!$       CALL c_diff_fast(v_prev(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, ng, meth, 10, dim, 1, dim) ! du_i/dx_j & d/dx_j
!!$       p(:) = du(1,:,1) !reuse of a variable
!!$       DO i = 2, dim
!!$          p(:) = p(:) + du(i,:,i) !du_i/dx_i
!!$       END DO
!!$       DO j = 1, dim
!!$          DO i = 1, dim
!!$             F(:,i+1,j) = F(:,i+1,j) + mu_T_prev(:)*u_prev(:,1+i)/u_prev(:,1)*( du(i,:,j)+du(j,:,i) ) 
!!$          END DO
!!$          F(:,j+1,j) = F(:,j+1,j) - 2.0_pr/3.0_pr*mu_T_prev(:)*u_prev(:,1+j)/u_prev(:,1)*p(:) 
!!$          DO i = 1, dim
!!$             F(:,dim+2,j) =  F(:,dim+2,j) - mu_T_prev(:)*( du(i,:,j)+du(j,:,i) )*v_prev(:,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
!!$          END DO
!!$                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
!!$          F(:,dim+2,j) =  F(:,dim+2,j) + 2.0_pr/3.0_pr*mu_T_prev(:)*p(:)*v_prev(:,j) 
!!$       END DO
!!$    END IF
!!$
!!$    user_Drhs_diag = 0.0_pr
!!$    DO j = 1, dim
!!$       CALL c_diff_fast(F(:,1:dim+2,j), du(1:dim+2,:,:), d2u(1:dim+2,:,:), j_lev, ng, meth, 10, dim+2, 1, dim+2) ! du(i,:,k)=dF_ij/dx_k
!!$       DO i = 1, dim+2
!!$          shift=(i-1)*ng
!!$          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
!!$          IF(NS .AND. NSdiag ) THEN
!!$             IF(i >=2 .AND. i <= dim+1) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
!!$                                                                                  + mu_prev(:)/u_prev(:,1)*d2u_diag(:,j)
!!$             IF(i == j+1 ) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
!!$                                                         + 1.0_pr/3.0_pr*mu_prev(:)/u_prev(:,1)*d2u_diag(:,j)
!!$             IF(i == dim+2 ) user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
!!$                                                                    + mu_prev(:)*gamma/Pra/u_prev(:,1)*d2u_diag(:,j)
!!$          END IF
!!$       END DO
!!$    END DO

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

!!$    u(1:nwlt,2) = u(1:nwlt,1)
    u_mod(1:nwlt) = u(1:nwlt,1)
!!$    CALL clipping(u_mod,nwlt,1)
!!$    CALL local_lowpass_filt(u_mod(1:nwlt), j_lev, nwlt, 1, 1, 1, 1,1, .FALSE. )
    CALL local_highpass_filt(u_mod(1:nwlt), j_lev, nwlt, 1, 1, 1, 1,1, .FALSE. )
    u(1:nwlt,2) = u_mod(1:nwlt)

    Fy(:) = u(:,1)
    CALL c_diff_fast(Fy(:), du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1) ! du(i,:,k)=dF_i
!!$    IF(ALLOCATED(deriv)) u(:,3) = deriv(:) !h_arr(1,:)*du(1,:,1)
    u(:,3) = deriv(:) !h_arr(1,:)*du(1,:,1)
    u(:,4) = explicit_2nd(:) !u(:,1) - h_arr(1,:)*du(1,:,1)
    u(:,5) = vMask(:)
    u(:,6) = explicit_Nnd(:)
print*, 'assigning vars'
    IF(ALLOCATED(replaceR)) u(:,7) = replaceR(:)
print*,'assigned vars'

!!$    IF(ALLOCATED(vMask)) DEALLOCATE(vMask)
!!$    ALLOCATE(vMask(1:nwlt))
!!$    vMask(:) = u(:,1) - h_arr(1,:)*du(1,:,1)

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

  END SUBROUTINE user_cal_cfl

  SUBROUTINE pre_time_step (u, n, neq)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u

    CALL hyper_pre_process(u,n,neq)

  END SUBROUTINE pre_time_step

  SUBROUTINE post_time_step (u, n, neq, dt)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n, neq
    REAL (pr), INTENT (IN) :: dt
    REAL (pr), DIMENSION (n,neq), INTENT(INOUT) :: u
    REAL (pr), DIMENSION (n,neq) :: uh, uh_old
    
    uh_old = u

    dt_hyp = dt
    uh(:,1) = u(:,1)
!!$    CALL hyper_post_process(u,n,neq)
!!$

!!$    CALL monotonic (deriv, u(:,1), n, 1)
!!$
!!$    CALL clipping(u,n,1)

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
