MODULE level_set_mod
	USE precision
	USE wlt_trns_mod
	USE wlt_vars
	USE parallel
! 	USE input_file_reader
	
!   !
!   ! case specific variables
!   	REAL (pr), ALLOCATABLE, DIMENSION (:) :: visc
! 	REAL(pr), ALLOCATABLE, DIMENSION (:, :) :: nvec
	REAL (pr) :: eps_lset, dt_iter
	
	INTEGER :: titer
	REAL (pr) :: del_tau
	LOGICAL :: lset_init = .FALSE.
	INTEGER :: j_lset
	
CONTAINS
	SUBROUTINE level_set_correction(psi, nlocal, j_lev)
		IMPLICIT NONE
		REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: psi
! 		REAL (pr), DIMENSION (nlocal) :: psi_old
		INTEGER, INTENT (IN) :: nlocal, j_lev
		REAL (pr), DIMENSION (nlocal) :: visc
		REAL (pr), DIMENSION (nlocal) :: scal, scal_tmp
		REAL (pr), DIMENSION (nlocal) :: comp
		REAL (pr), DIMENSION (nlocal) :: diff
		
		INTEGER :: meth_central, meth_backward, meth_forward 
		INTEGER :: i, idim
		
		
		REAL(pr), ALLOCATABLE, DIMENSION (:,:) :: dpsi, d2psi, nvec
		REAL(pr), ALLOCATABLE, DIMENSION (:,:) :: tmp, tmp2
		REAL(pr), ALLOCATABLE, DIMENSION (:,:,:) :: dtmp, dtmp2, d2tmp
		REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: dpsi_diag, d2psi_diag
		
! 		CALL input_real ('eps_lset', eps_lset, 'default', 'no comm')
! 		PRINT *, 'ok'
! 		PAUSE
! 		CALL input_integer ('titer', titer, 'default', 'no comm')
! 		CALL input_real ('dt_iter', dt_iter, 'default', 'no comm')
		
! 		PRINT *, eps_lset, titer, dt_iter
		
		ALLOCATE(dpsi(nlocal, dim)); ALLOCATE(d2psi(nlocal, dim)); ALLOCATE(nvec(nlocal, dim))
		ALLOCATE(tmp(nlocal, dim)); ALLOCATE(tmp2(nlocal, dim))
		ALLOCATE(dtmp(dim, nlocal, dim)); ALLOCATE(dtmp2(dim, nlocal, dim)); ALLOCATE(d2tmp(dim, nlocal, dim)); 
		ALLOCATE(dpsi_diag(nlocal, dim)); ALLOCATE(d2psi_diag(nlocal, dim));
		
		meth_central  = HIGH_ORDER + BIASING_NONE
		meth_backward = HIGH_ORDER + BIASING_BACKWARD
		meth_forward  = HIGH_ORDER + BIASING_FORWARD
		
		CALL c_diff_diag (dpsi_diag, d2psi_diag, j_lev, nlocal, 1, 1, -11)
		CALL c_diff_fast (psi, dpsi, d2psi, j_lev, nlocal, meth_central, 10, 1, 1, 1)
		visc = 0.0_pr
		DO idim=1, dim
! 			nvec(:,idim) = 4.0_pr*eps_lset*dpsi(:, idim)/(1.0_pr + (2.0_pr*psi - 1.0_pr)**2)
			nvec(:,idim) = dpsi(:, idim)/SQRT(SUM(dpsi(:, 1:dim)**2, DIM = 2) + eps_lset**2)
		ENDDO
		PRINT *, 'nvec', MINVAL(SUM(nvec**2,DIM=2)), MAXVAL(SUM(nvec**2,DIM=2))
		visc = eps_lset*(2.0_pr*(psi - 0.5_pr))**4/MIN(4.0_pr*REAL(dim, pr)*dt_iter, 1.0_pr)
! 		del_tau = dt_iter/(eps_lset*MAXVAL(ABS(SUM(nvec**2*d2psi_diag, DIM=2))))
		del_tau = dt_iter*MINVAL(h(j_lev, 1:dim))**2/MAX(eps_lset, MINVAL(h(j_lev, 1:dim)))
 		PRINT *, 'deltau = ', del_tau
! 		PRINT *, 'dtiter'
! 		PRINT *, titer
! 		PRINT *, 'nvec = ', MAXVAL(nvec), MINVAL(nvec)
! 		PRINT *, 'visc = ', MAXVAL(visc), MINVAL(visc)
! 		psi_old = psi
! 		PRINT *, 'eps_lset', eps_lset, MINVAL(h(MIN(j_lev, j_lset), 1:dim))
		DO i = 1, titer
    		CALL c_diff_fast (psi, dpsi, d2psi, j_lev, nlocal, meth_central, 10, 1, 1, 1)
	    	scal_tmp = 0.0_pr
	    	comp = 0.0_pr
	    	diff = 0.0_pr
			DO idim = 1, dim
				tmp(:, idim) = MAX(psi*(1.0_pr - psi), 0.0_pr)*nvec(:, idim)
				tmp2(:,idim) = eps_lset*SUM(dpsi*nvec, DIM = 2)*nvec(:, idim) !+ visc*dpsi(:, idim)
	    	ENDDO
! 			PRINT *, 'tmp = ', MAXVAL(tmp), MINVAL(tmp)
! 			PRINT *, 'tmp2 = ', MAXVAL(tmp2), MINVAL(tmp2)
	    	CALL c_diff_fast (tmp, dtmp, d2tmp, j_lev, nlocal, meth_central, 10, dim, 1, dim)
	    	CALL c_diff_fast (tmp2, dtmp2, d2tmp, j_lev, nlocal, meth_central, 10, dim, 1, dim)
	    	DO idim = 1, dim
				comp = comp + dtmp(idim, :, idim)
				diff = diff + dtmp2(idim, :, idim)
			ENDDO
! 			PRINT *, '-----------'
! 			PRINT *, MINVAL(comp), MAXVAL(comp), MINVAL(diff), MAXVAL(diff)
! 			PRINT *, '-----------'
			psi = psi + del_tau*(diff - comp)
		ENDDO
! 		PRINT *, '-------'
! 		PRINT *, MINVAL(psi), MAXVAL(psi)
! 		PRINT *, del_tau, MAXVAL(ABS(diff)), MAXVAL(ABS(comp)), MAXVAL(ABS(diff - comp)), MINVAL(psi - psi_old), MAXVAL(psi - psi_old)
! 		PRINT *, '-------'
	
  END SUBROUTINE level_set_correction

  SUBROUTINE level_set_init(u, nlocal)
    IMPLICIT NONE
    INTEGER :: nlocal
    REAL (pr), DIMENSION (nlocal) :: u
!     REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: psi
    u = .5_pr*(TANH(u/(2.0_pr*eps_lset)) + 1.0_pr)
! 		IF (SQRT())
  END SUBROUTINE level_set_init

	! diffsmooth by Scott Reckinger
	SUBROUTINE diffsmooth (smoothu,nlocal,ne_local,methdiff,IDdiff,diffall,Dfac_loc,delta_loc,deltadel_loc,j_sm_in,j_st_in)
		!---vartype: 1-pressure, 2-density, else-smooth based on species
		IMPLICIT NONE
		INTEGER, INTENT (IN) :: nlocal, ne_local, j_sm_in, j_st_in
		REAL (pr), DIMENSION (nlocal,ne_local), INTENT(INOUT) :: smoothu
		INTEGER, INTENT(IN) :: methdiff, IDdiff
		LOGICAL, INTENT(IN) :: diffall
		REAL(pr), INTENT(IN) :: Dfac_loc, delta_loc, deltadel_loc
		REAL (pr) :: diffdt, difft, curt, mydelta
		REAL (pr), DIMENSION (dim) :: delxyz_sm, delxyz_st
		REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
		REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
		INTEGER :: Nt, tstp, i, j_sm, j_st
		INTEGER, PARAMETER :: meth=1
		j_sm=j_sm_in
		j_st=j_st_in
		IF (j_sm==-1) j_sm=j_lev
		IF (j_sm==-2) j_sm=j_mx
		IF (j_sm==-3) j_sm=j_mx-1
		delxyz_st(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_st-1),pr)  !delxyz_st = L/N in every direction on j_st (for stability)
		delxyz_sm(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_sm-1),pr)  !delxyz_sm = L/N in every direction on j_sm (for smoothing)
		PRINT *, Dfac_loc, delxyz_st
! 		PAUSE
		IF (diffall) THEN
! 		   diffdt=Dfac_loc/(SUM(1.0_pr*delxyz_st(:)**2)2.0_pr
			diffdt=Dfac_loc/2.0_pr/(SUM(1.0_pr/delxyz_st(:)**2))
		ELSE
		   diffdt=Dfac_loc/2.0_pr*delxyz_st(1)**2
		END IF
		mydelta=delta_loc
		IF (mydelta .LT. 0.0_pr) mydelta=deltadel_loc*delxyz_sm(1)
! 		difft=mydelta**2/4.0_pr/pi
		difft=mydelta**2/(ASIN(1.0_pr)*8.0_pr)
! 		PRINT *, mydelta**2, diffdt
! 		PRINT *, difft
! 		difft=difft - mydelta**2/4.0_pr/(2*ASIN(1.0_pr))
! 		PRINT *, difft
! 		PAUSE
		Nt=CEILING(difft/diffdt)
		tstp=0
		curt=0.0_pr
		IF (par_rank.EQ.0) THEN
					PRINT *, '*******BEFORE INITIALIZATION DIFFUSION FOR PERTURBATION*******'
					IF (diffall) THEN
					   PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
					ELSE
					   PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
					END IF
					WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
				END IF
		DO WHILE(curt.lt.difft)
			curt=curt+diffdt
			tstp=tstp+1
			CALL c_diff_fast(smoothu(:,1:ne_local), du(1:ne_local,:,:), d2u(1:ne_local,:,:), j_lev, nlocal, methdiff, IDdiff, ne_local, 1, ne_local)
! 			CALL level_set(u, nlocal)
! 			PRINT *, MAXVAL(ABS(d2u)), diffdt
! 			PAUSE
			DO i=1,ne_local
				IF (diffall) THEN
					smoothu(:,i)=smoothu(:,i)+diffdt*SUM(d2u(i,:,:),DIM=2)
				ELSE
					smoothu(:,i)=smoothu(:,i)+diffdt*d2u(i,:,1)
				END IF
			END DO
! 			PRINT *, tstp
		END DO
		IF (par_rank.EQ.0) THEN
			PRINT *, '********AFTER INITIALIZATION DIFFUSION FOR PERTURBATION*******'
			WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
			WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
		END IF
	END SUBROUTINE diffsmooth
	
END MODULE level_set_mod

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
  USE level_set_mod
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array

	REAL (pr) :: nu     ! kinematic viscosity (1/Re)heat conduction
	REAL (pr) :: T_0    ! Temperature of the top wall + initial temperature
	REAL (pr) :: T_1    ! Temperature of the lower wall
	REAL (pr) :: OMEGA  ! frequency of oscillation of tepmerature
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
       PRINT * ,'CASE: incompressible Poiseulle - Couette flow channel flow '
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 1
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1 !-- heat flux pressure
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0 !--One exact solution for u,v,w

    n_var_pressure  = n_var_time_levels + 1 !pressure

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
    IF( dim <= 3 ) THEN
       WRITE (u_variable_names(1), u_variable_names_fmt) 'T  '
       WRITE (u_variable_names(2), u_variable_names_fmt) 'pressure '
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
    n0 = 1; n1 = n0+dim; n2 = n1+dim

    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array of we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr


    Umn = 0.0_pr !set up here if mean quantities are not zero and used in scales or equation

    IF (verb_level.GT.0) THEN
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

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    DO i =1, nlocal
       u(i,1) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*(t_local+t_zero)) ) &
            /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*t_local) )
    END DO

    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal
   

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
	USE level_set_mod
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
	REAL (pr), DIMENSION (nlocal) :: uc, ub
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr) :: t_zero
    INTEGER :: i, titerh
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF
	INTEGER, SAVE :: j_lev_prev
	LOGICAL, SAVE :: reset_psi
	
	eps_lset = MAX(eps_lset, MAXVAL(h(j_mx, 1:dim)))

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
!     DO i =1, nlocal
       ! u(i,1) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*(t_local+t_zero)) ) &
       !             /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*t_local) )
!!$       u(i,1) = T_0
! 		u(:, 1) = SQRT((x(:, 1) - 1)**2 + x(:, 2)**2) - 0.25_pr
! 		DO i = 1, nlocal
! 			IF ((SQRT((x(i, 1) - 1.0_pr)**2 + x(i, 2)**2) - (0.5_pr - eps_lset)) .LT. 0) THEN
! 				u(i, 1) = -1
! 			ELSE IF ((SQRT((x(i, 1) - 1.0_pr)**2 + x(i, 2)**2) - (0.5_pr + eps_lset)) .GT. 0) THEN
! 				u(i, 1) = 1
! 			ELSE
! 				u(i, 1) = 0
! 			ENDIF
! 		ENDDO
	IF (iter .EQ. 1) j_lev_prev = j_lev - 1
	titerh = titer
! 	titer = 40*titer
	titer = 0
	PRINT *, iter, j_lev_prev, reset_psi
	IF ((j_lev > j_lev_prev .OR. iter < j_lev - j_lev_init + 2) .AND. iter > 0) THEN
		DO i = 1, nlocal
			IF (IsInsideCircle(x(i, 1), x(i, 2), 0.0_pr, 0.0_pr, 0.5_pr) == 1 .AND. &
				IsInsideRect(x(i, 1), x(i, 2), -0.1_pr, -0.6_pr, 0.2_pr, 0.9_pr) == 0) THEN
				u(i, 1) = 1.0_pr
			ELSE
				u(i, 1) = 0.0_pr
			ENDIF
! 			u(i, 1) = IsInsideCircle(x(i, 1), x(i, 2), 0.0_pr, 0.0_pr, 0.5_pr)
! 			u(i, 1) = IsInsideRect(x(i, 1), x(i, 2), -0.1_pr, -0.5_pr, 0.2_pr, 0.8_pr)
		ENDDO
		j_lev_prev = j_lev
		reset_psi = .TRUE.
		CALL diffsmooth (u(:, 1),nlocal, 1, 0, 11, .TRUE., .5_pr, MINVAL(h(MIN(j_lev, j_lset), 1:dim)), 20.0_pr, j_mx - 1, j_lev)
	ELSE
		reset_psi = .FALSE.
		PRINT *, 'no smooth', iter
!  		IF (titer > 0) CALL level_set_correction(u(:, 1), nwlt, j_lev)
		titer = 200
		CALL level_set_correction(u(:, 1), nwlt, j_lev)
	ENDIF
	titer = titerh
	j_lev_prev = j_lev
! 	IF (reset_psi) THEN
! ! 		PAUSE
! 		CALL level_set_init(u(:, 1), nlocal)
! 	ENDIF
	PRINT *, '------------------------------'
	PRINT *, MAXVAL(u(:, 1)), MINVAL(u(:, 1))
	PRINT *, '------------------------------'
! 	CALL diffsmooth (uc(:),nlocal, 1, 1, 11, .TRUE., .5_pr, 2.0_pr*MINVAL(h(MIN(j_lev, j_lset), 1:dim)), 20.0_pr, j_mx - 1, j_lev)
! 	u(:, 1) = uc*(1.0_pr - ub)
! ALLOCATE( h(1:j_lev,1:dim), x(1:nwlt_l,1:dim), Nwlt_lev(1:j_mx_local,0:1) )
! 	CALL level_set_correction(u, nwlt, j_lev)
! 	PRINT *, 'diffsmooth'
! 	PAUSE
! 		print *, x(:, 2)
! 		print *, size(u, 1), size(u, 2), nlocal
! 		DO i = 1, nlocal
! ! 			PRINT *, SQRT((x(i, 1) - 1)**2 + x(i, 2)**2) - 0.5_pr, x(i, 1), x(i, 2)
! 			IF ((SQRT((x(i, 1) - 1)**2 + x(i, 2)**2) - 0.5_pr) .LT. -1e-10) THEN
! ! 				PRINT *, 'ok'
! 				u(i, 1) = -1
! 			ELSE IF ((SQRT((x(i, 1) - 1)**2 + x(i, 2)**2) - 0.5_pr) .GT. 1e-10) THEN
! ! 				PRINT *, x(i, 1)
! 				u(i, 1) = 1
! 			ELSE
! ! 				PRINT *, 'ok'
! 				u(i, 1) = 0
! 			ENDIF
! 		ENDDO
! 		print *, u
! 		u(:, 1) = .5_pr*(TANH(u(:, 1)/(2.0_pr*eps_lset)) + 1.0_pr)
! 		CALL level_set(u, nlocal)
! 		PRINT *, u
! 		CALL level_set_preprocess(u, nvec, visc, d2psi_diag, nlocal)
		PRINT *, '------------------------------'
		PRINT *, MAXVAL(u(:, 1)), MINVAL(u(:, 1))
		PRINT *, '------------------------------'
! 		PAUSE
!     END DO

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
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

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
                IF( ALL( face(1:2) == (/-1,0/) )  ) THEN           ! left face (no corners) 
!                    Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)      !Neuman conditions
				   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))      !Dirichlet conditions
                ELSE IF( ALL( face(1:2) == (/1,0/) )  ) THEN       ! right face (no corners) 
!                    Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)        !Neuman conditions
				   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))        !Neuman conditions
                ELSE IF( face(2) == -1  ) THEN                      ! bottom face (entire face) 
                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))      !Dirichlet conditions
                ELSE IF( face(2) == 1  ) THEN                      ! top face (entire face) 
                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))     !Dirichlet conditions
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

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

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
                IF( ALL( face(1:2) == (/-1,0/) )  ) THEN           ! left face (no corners) 
!                    Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions
				   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/1,0/) )  ) THEN       ! right face (no corners) 
!                    Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions
                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Neuman conditions
                ELSE IF( face(2) == -1  ) THEN                      ! bottom face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                !Dirichlet conditions
                ELSE IF( face(2) == 1  ) THEN                      ! top face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                !Dirichlet conditions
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
                IF( ALL( face(1:2) == (/-1,0/) )  ) THEN           ! left face (no corners) 
                   rhs(shift+iloc(1:nloc)) = 1.0_pr
                ELSE IF( ALL( face(1:2) == (/1,0/) )  ) THEN       ! right face (no corners) 
                   rhs(shift+iloc(1:nloc)) = 1.0_pr
                ELSE IF( face(2) == -1  ) THEN                      ! bottom face (entire face) 
                   rhs(shift+iloc(1:nloc)) = 1.0_pr
                ELSE IF( face(2) == 1  ) THEN                      ! top face (entire face) 
!                    rhs(shift+iloc(1:nloc)) = T_0 + (T_1-T_0)*SIN(OMEGA*t)
				   rhs(shift+iloc(1:nloc)) = 1.0_pr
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


  END SUBROUTINE user_project

  FUNCTION user_rhs (u_integrated,p)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs


    INTEGER :: ie, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)     :: dp


    CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, 1, 11, ne, 1, ne)

    !--Form right hand side of heat equations
    DO ie = 1, 1
       shift = ng*(ie-1)
       !CALL c_diff_fast(u_integrated(1:ng,ie), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
!        user_rhs(shift+1:shift+ng) = nu*SUM(d2u(ie,:,:),2)
	   user_rhs(shift+1:shift+ng) = omega*(x(:, 2)*du(ie, :, 1) - x(:, 1)*du(ie, :, 2)) + nu*SUM(d2u(ie,:,:),2)
    END DO

  !---------------- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

 
    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..

    CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 11, ne , 1, ne )

    DO ie = 1, 1
       shift = ng*(ie-1)
       !CALL c_diff_fast(u_integrated(1:ng,ie), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
       user_Drhs(shift+1:shift+ng) = omega*(x(:, 2)*du(ie, :, 1) - x(:, 1)*du(ie, :, 2)) + nu*SUM(d2u(ie,:,:),2)
    END DO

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
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 11)

    DO ie = 1, 1
       shift = ng*(ie-1)
       !CALL c_diff_fast(u_integrated(1:ng,ie), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
!        user_Drhs_diag(shift+1:shift+ng) = nu*SUM(d2u,2)
	   user_Drhs_diag(shift+1:shift+ng) = omega*(x(:, 2)*du(:, 1) - x(:, 1)*du(:, 2)) + nu*SUM(d2u(:,:),2)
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
	USE level_set_mod
    IMPLICIT NONE

  call input_real ('nu',nu,'stop', &
       ' nu: heat conduction coefficient')

  call input_real ('T_0',T_0,'stop', &
       ' T_0: initial temperature')

  call input_real ('T_1',T_1,'stop', &
       ' T_1: temperature at Xmin')

  call input_real ('omega',omega,'stop', &
       ' omega: frequency of temperature pscillation')
	omega = 2*omega*ASIN(1.0_pr)

  call input_real ('eps_lset',eps_lset,'stop', &
       ' level set thickness')
  call input_real ('dt_iter',dt_iter,'stop', &
       ' level set thickness')
  call input_integer ('titer',titer,'stop', &
       ' level set thickness')
  call input_integer ('j_lset',j_lset,'stop', &
       ' level set thickness')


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

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    DO i =1, nwlt
!!$       u(i,n_var_pressure) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*(t_local+t_zero)) ) &
!!$            /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*t_local) )
       u(i,n_var_pressure) = T_1
    END DO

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
    use_default = .FALSE.

    scl = 1.0_pr 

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
  
IF (dim == 2) THEN
  DO i = 1, nwlt
     cfl(1) = ABS (omega*x(i, 2)) * dt/h_arr(1, i)
     cfl(2) = ABS (omega*x(i, 1)) * dt/h_arr(2, i)
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
  END DO
ELSE
	cfl_out = 1.0_pr ! no CFL condition
ENDIF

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

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
	USE level_set_mod
    IMPLICIT NONE
	CALL level_set_correction(u(:, 1), nwlt, j_lev)
! 	PRINT *, 'im preproc'
     
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
	USE level_set_mod
	IMPLICIT NONE
! 	INTEGER, INTENT(IN) :: nlocal
! 	REAL (pr), DIMENSION (nlocal) :: visc
!  	REAL(pr), DIMENSION (nlocal,dim) :: nvec
! 	REAL (pr), DIMENSION (nlocal,dim) :: d2psi_diag
! 	CALL user_level_set_correction(u)
! 	PRINT *, 'here'
! 	PRINT *, 'u:', size(u), MINVAL(u(:, 1)), MAXVAL(u(:, 1))
	CALL level_set_correction(u(:, 1), nwlt, j_lev)
! 	PRINT *, 'u:', size(u), MINVAL(u(:, 1)), MAXVAL(u(:, 1))
  END SUBROUTINE user_post_process

FUNCTION IsInsideCircle(x, y, x0, y0, r)
	REAL (pr), INTENT(IN) :: x, y, x0, y0, r
	REAL (pr) :: dist
	INTEGER :: IsInsideCircle
	dist = SQRT((x - x0)**2 + (y - y0)**2) - r
	IF (dist <= 0.0_pr) THEN
		IsInsideCircle = 1
	ELSE
		IsInsideCircle = 0
	ENDIF
END FUNCTION IsInsideCircle

FUNCTION IsInsideRect(x, y, x0, y0, a, b)
	REAL (pr), INTENT(IN) :: x, y, x0, y0, a, b
	REAL (pr) :: distx, disty
	INTEGER :: IsInsideRect
	distx = x - x0
	disty = y - y0
	IF (distx < a .AND. distx > 0.0_pr .AND. disty < b .AND. disty > 0.0_pr) THEN
		IsInsideRect = 1
	ELSE
		IsInsideRect = 0
	ENDIF
END FUNCTION IsInsideRect

END MODULE user_case
