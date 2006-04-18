MODULE kry_mod

  IMPLICIT NONE
CONTAINS

!--************************************************************************ 
!--Begin Krylov time step subroutines
!--************************************************************************
SUBROUTINE kry_time_step (U_b,  n_eq, n_integration_pts, ddt, ddtmax, t_local, local_rhs, local_Drhs )
  USE share_kry
  USE precision
  USE pde
  USE share_consts

  IMPLICIT NONE
  
  INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
  REAL (pr) :: ddt, ddtmax, t_local
  REAL (pr), DIMENSION (n_integration_pts*n_eq) :: U_b

  INTEGER   :: j, jmax, j_p, m
  REAL (pr) :: mod_cj, mod_rhs_U, mod_Ub
  REAL (pr), DIMENSION (n_integration_pts*n_eq)                  :: err, rhs_U, u_aux1, u_aux2, zsum, zsum_err
  REAL (pr), DIMENSION (n_grid)									 :: tau_p
  REAL (pr), DIMENSION (n_integration_pts*n_eq, n_grid)          :: R_taup, u_err, u_tau
  REAL (pr), DIMENSION (n_integration_pts*n_eq, kry_l)           :: v
  REAL (pr), DIMENSION (n_integration_pts*n_eq, j_it)            :: c_j
  REAL (pr), DIMENSION (kry_l, kry_l)							 :: hess 
  REAL (pr), DIMENSION (n_integration_pts*n_eq, kry_m, j_it)     :: v_m
  REAL (pr), DIMENSION (kry_m, kry_m, j_it)						 :: h_m 
  LOGICAL :: ireturn

  INTERFACE 
	! find Right Hand Side of the problem
	FUNCTION local_rhs (u, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: local_rhs
	END FUNCTION local_rhs
	! find Jacobian of Right Hand Side of the problem
	FUNCTION local_Drhs (u, u_b, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u, u_b
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: local_Drhs

	END FUNCTION local_Drhs
  END INTERFACE


!  n = nttl
!  ne = n_integrated
!  ng = nttl/ne
  mod_Ub = SQRT (DOT_PRODUCT (U_b, U_b))

  !--Generate orthonormal basis for Krylov subspace v and approximate operator h
  rhs_U = local_rhs (U_b, t, n_eq, n_integration_pts) !rhs of the equation
  mod_rhs_U = SQRT (DOT_PRODUCT (rhs_U, rhs_U)) 

 !routine arnoldi calls Drhs()
  CALL arnoldi (kry_l, rhs_U, mod_rhs_U, v, hess, U_b, t_local, n_eq, n_integration_pts, local_Drhs)  

  m = 1	
  ireturn = .TRUE.			
  DO WHILE (ireturn)
     !--Chebychev grid
     DO j_p = 1, n_grid
        tau_p(j_p) = 0.5_pr  * ddt * ( 1.0_pr - COS ( j_p * pi / n_grid ))
        
        !--Linear solution at each grid point
        u_tau(:,j_p) = MATMUL (v, MATMUL (exp_mat (hess, tau_p(j_p), 1), u_vec (kry_l, mod_rhs_U)))
        u_err(:,j_p) = MATMUL (v, MATMUL (exp_mat (hess, tau_p(j_p), 2), u_vec (kry_l, mod_rhs_U)))

        !--Remainder term	
        !   note: routine rmd_t calls Drhs()
        R_taup(:,j_p) = rmd_t (u_tau(:,j_p), U_b, t+tau_p(j_p), &
			 n_eq, n_integration_pts, local_rhs, local_Drhs)
     END DO

     !--Obtain the coefficients C_j
     CALL least_square (n_integration_pts*n_eq, n_grid, j_it, tau_p, R_taup, c_j)

     !--Form krylov subspace for each polynomial

     DO j = 1, j_it	
        mod_cj = SQRT (DOT_PRODUCT (c_j(:,j), c_j(:,j)))
        CALL arnoldi (kry_m, c_j(:,j), mod_cj, v_m(:,:,j), h_m(:,:,j), &
			U_b, t, n_eq, n_integration_pts, local_Drhs)
     END DO

     !--Calcul de la somme non lineaire pour chaque point de la grille
     DO j_p = 1, n_grid
        zsum     = u_tau(:, j_p)
        zsum_err = u_err(:, j_p)
        DO j = 1, j_it
           mod_cj = SQRT (DOT_PRODUCT (c_j(:,j), c_j(:,j)))
           u_aux1 = MATMUL (v_m(:,:,j), MATMUL (integ (h_m(:,:,j), j+1, tau_p(j_p), 1), u_vec(kry_m, mod_cj)))
           u_aux2 = MATMUL (v_m(:,:,j), MATMUL (integ (h_m(:,:,j), j+1, tau_p(j_p), 2), u_vec(kry_m, mod_cj))) &
                  + c_j(:,j) * tau_p(j_p)**(j+1)
           zsum     =	zsum     + u_aux1
           zsum_err =	zsum_err + u_aux2
        END DO

        !--Final form for u at each grid-point
        u_tau(:,j_p) = zsum
	
        !--Local error
        err = ABS (zsum_err - local_rhs (U_tau(:,j_p) + U_b, t_local+tau_p(j_p) , n_eq, n_integration_pts))&
			 * tau_p(j_p) / mod_Ub
        jmax = 0
        IF (MAXVAL (err(2:n_integration_pts*n_eq-1)) < tol) jmax = j_p  !--Do not include boundary points (set by boundary conditions)
     END DO

     IF (jmax /= 0 .AND. ddt <= ddtmax) THEN
        U_b = U_b + u_tau(:,jmax)
        t_local   = t_local + tau_p(jmax)
        ddt  = MIN( tau_p(jmax) * 2.0_pr, ddtmax)
        ireturn = .FALSE.
     ELSE
        ddt = ddt / 2.0_pr
        ireturn = .TRUE.
        m = m+1
     END IF
  END DO
END SUBROUTINE kry_time_step


FUNCTION exp_mat (hess, ddt, flag)
  USE share_kry
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: flag
  REAL (pr), INTENT (IN) :: ddt
  REAL (pr), DIMENSION (kry_l, kry_l), INTENT (IN) :: hess

  INTEGER :: i, j
  REAL (pr), DIMENSION (kry_l, kry_l) :: exp_mat
  COMPLEX (pr), DIMENSION (kry_l) :: eval
  COMPLEX (pr), DIMENSION (kry_l, kry_l) :: evec, evec_inv

  !--Variables for linear algebra routines
  INTEGER :: info
  INTEGER, PARAMETER :: lwork = 34*kry_l, lwork1 = kry_l
  INTEGER, DIMENSION (kry_l) :: ipvt
  REAL (pr), DIMENSION (lwork) :: work
  REAL (pr), DIMENSION (kry_l) :: wr, wi
  REAL (pr), DIMENSION (kry_l, kry_l) :: h_tmp, vl, vr
  COMPLEX (pr), DIMENSION (2) :: det
  COMPLEX (pr), DIMENSION (lwork1) :: work1

!!$  INTERFACE
!!$     FUNCTION diag_mat (m, val)
!!$       USE share_kry
!!$       USE precision
!!$       IMPLICIT NONE
!!$       INTEGER, INTENT (IN) :: m
!!$       COMPLEX (pr), DIMENSION (m), INTENT (IN) :: val
!!$       COMPLEX (pr), DIMENSION (m,m) :: diag_mat
!!$     END FUNCTION diag_mat
!!$  END INTERFACE

  h_tmp = hess
  CALL dgeev ('N', 'V', kry_l, h_tmp, kry_l, wr, wi, vl, 1, vr, kry_l, work, lwork, info)
  eval = CMPLX (wr, wi)

  DO i = 1, kry_l
    IF (wi(i) == 0.0_pr) THEN
      evec(:,i) = CMPLX (vr(:,i), 0.0_pr)
    ELSE IF (wi(i) > 0.0_pr) THEN
      evec(:,i)   = CMPLX (vr(:,i),  vr(:,i+1))
      evec(:,i+1) = CMPLX (vr(:,i), -vr(:,i+1))
    END IF
  END DO

  evec_inv = evec
  CALL zgetrf (kry_l, kry_l, evec_inv, kry_l, ipvt, info)
  CALL zgetri (kry_l, evec_inv, kry_l, ipvt, work1, lwork, info)

  !--Calculate exponential matrix   
  IF (flag == 1) exp_mat = REAL (MATMUL (evec, MATMUL (diag_mat (kry_l, (EXP (ddt * eval) - 1.0_pr) / eval), evec_inv)), pr)  
  IF (flag == 2) exp_mat = REAL (MATMUL (evec, MATMUL (diag_mat (kry_l,  EXP (ddt * eval)), evec_inv)), pr)
END FUNCTION exp_mat

SUBROUTINE arnoldi (kry, u, mod_u, v, hess, U_b, t_loc, n_eq, n_integration_pts, local_Drhs)
  USE share_kry
  USE precision

  IMPLICIT NONE
  INTEGER :: i, j
  INTEGER, INTENT (IN) :: kry
  INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
  REAL (pr), INTENT (IN) :: t_loc
  REAL (pr), INTENT (IN) :: mod_u
  REAL (pr), DIMENSION (n_integration_pts*n_eq) :: Av_j, w
  REAL (pr), DIMENSION (n_integration_pts*n_eq), INTENT (IN) :: u, U_b
  REAL (pr), DIMENSION (n_integration_pts*n_eq, kry), INTENT (OUT) :: v 
  REAL (pr), DIMENSION (kry, kry), INTENT (OUT) :: hess

  INTERFACE 
	! find Jacobian of Right Hand Side of the problem
	FUNCTION local_Drhs (u, u_b, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u, u_b
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: local_Drhs

	END FUNCTION local_Drhs
  END INTERFACE
	  	
  hess = 0.0_pr
  w    = 0.0_pr
  v    = 0.0_pr
  v(:,1) = u / mod_u 
  DO j = 1, kry
     Av_j = local_Drhs(v(:,j), U_b, t_loc, n_eq, n_integration_pts)
     w = Av_j
     DO i = 1, j
        hess (i,j) = DOT_PRODUCT (v(:,i), Av_j) 
        w = w - v(:,i) * hess(i,j) 
     END DO
     IF (j < kry) THEN
        hess (j+1,j) = SQRT (DOT_PRODUCT (w, w))
        v(:,j+1) = w / hess(j+1,j)
     END IF
  END DO
END SUBROUTINE arnoldi

SUBROUTINE integral (Int, lambda, j, ddt)
  USE share_kry
  USE precision
  IMPLICIT NONE
  INTEGER :: i
  INTEGER , INTENT (IN) :: j
  REAL (pr), INTENT (IN) :: ddt
  COMPLEX (pr), INTENT (OUT) :: Int
  COMPLEX (pr),INTENT (IN) :: lambda
  COMPLEX (pr), DIMENSION (0:j) :: Rec

  Rec(0) = 1.0_pr/lambda * (EXP (lambda * ddt) - 1.0_pr)
  DO i = 1, j
     Rec(i)= 1.0_pr/lambda * (REAL(i, pr) * Rec(i-1)- ddt**i)
  END DO
  Int = Rec(j)
END SUBROUTINE integral

SUBROUTINE  least_square (Ndim, Nobs, NCOF, tau, REM, BB)
  USE share_kry
  USE precision
  IMPLICIT NONE
  INTEGER :: i, nn, Ndeg
  INTEGER , INTENT (IN) :: Ndim, Nobs, NCOF
  REAL (pr), DIMENSION (Nobs), INTENT(IN) :: tau
  REAL (pr), DIMENSION (Ndim,Nobs), INTENT (IN) :: REM
  REAL (pr), DIMENSION (Ndim, Ncof), INTENT (OUT) :: BB
  REAL (pr), DIMENSION (Nobs) :: Xdata
  REAL (pr), DIMENSION (Nobs) :: Ydata
  REAL (pr) :: det, det1, det2

  Ndeg = ncof+1

  DO i = 1, Ndim
     DO nn = 1, Nobs
        Xdata(nn) = tau(nn)
        Ydata(nn) = REM(i,nn)
     END DO
     det  = xdata(1)**2 * xdata(2)**3 - xdata(2)**2 * xdata(1)**3
     det1 = ydata(1)    * xdata(2)**3 - ydata(2)    * xdata(1)**3
     det2 = xdata(1)**2 * ydata(2)    - xdata(2)**2 * ydata(1)

     BB(i,1) = det1/det
     BB(i,2) = det2/det
  END DO
END SUBROUTINE least_square


FUNCTION integ (hess, j, ddt, flag)
  USE share_kry
  USE precision
  IMPLICIT NONE
  INTEGER :: i
  INTEGER, INTENT (IN) :: flag, j
  REAL (pr), INTENT (IN) :: ddt
  REAL (pr), DIMENSION (kry_m, kry_m), INTENT (IN) :: hess
  REAL (pr), DIMENSION (kry_m, kry_m) :: integ
  COMPLEX (pr), DIMENSION (kry_m, kry_m) :: evec, evec_inv
  COMPLEX (pr), DIMENSION (kry_m)   :: eval, stok

  !--Variables for linear algebra routines
  INTEGER :: info
  INTEGER, PARAMETER :: lwork = 34*kry_m, lwork1 = kry_m
  INTEGER, DIMENSION (kry_m) :: ipvt
  REAL (pr), DIMENSION (lwork) :: work
  REAL (pr), DIMENSION (kry_m) :: wr, wi
  REAL (pr), DIMENSION (kry_m, kry_m) :: h_tmp, vl, vr
  COMPLEX (pr), DIMENSION (2) :: det
  COMPLEX (pr), DIMENSION (lwork1) :: work1

!!$  INTERFACE
!!$     FUNCTION diag_mat (m, val)
!!$       USE share_kry
!!$       USE precision
!!$       IMPLICIT NONE
!!$       INTEGER, INTENT (IN) :: m
!!$       COMPLEX (pr), DIMENSION (m), INTENT (IN)   :: val
!!$       COMPLEX (pr), DIMENSION (m,m) :: diag_mat
!!$     END FUNCTION diag_mat
!!$     SUBROUTINE integral (Int, lambda, j, ddt)
!!$       USE share_kry
!!$       USE precision
!!$       IMPLICIT NONE
!!$       INTEGER , INTENT (IN) :: j
!!$       REAL (pr), INTENT (IN) :: ddt
!!$       COMPLEX (pr),INTENT (IN) :: lambda
!!$       COMPLEX (pr), INTENT (OUT) :: Int
!!$     END SUBROUTINE integral
!!$  END INTERFACE

  h_tmp = hess
  CALL dgeev ('N', 'V', kry_m, h_tmp, kry_m, wr, wi, vl, 1, vr, kry_m, work, lwork, info)
  eval = CMPLX (wr, wi)

  DO i = 1, kry_m
    IF (wi(i) == 0.0_pr) THEN
      evec(:,i) = CMPLX (vr(:,i), 0.0_pr)
    ELSE IF (wi(i) > 0.0_pr) THEN
      evec(:,i)   = CMPLX (vr(:,i),  vr(:,i+1))
      evec(:,i+1) = CMPLX (vr(:,i), -vr(:,i+1))
    END IF
  END DO	  

  DO i = 1, kry_m
     CALL integral (stok(i), eval(i), j, ddt)
  END DO

  evec_inv = evec
  CALL zgetrf (kry_m, kry_m, evec_inv, kry_m, ipvt, info)
  CALL zgetri (kry_m, evec_inv, kry_m, ipvt, work1, lwork, info)

  !--Calculate exponential matrix 
  IF (flag == 1) integ = REAL (MATMUL (evec, MATMUL (diag_mat (kry_m, stok), evec_inv)), pr)  
  IF (flag == 2) integ = REAL (MATMUL (evec, MATMUL (diag_mat (kry_m, eval*stok), evec_inv)), pr)
END FUNCTION integ


FUNCTION rmd_t (u, U_b, t_loc, n_eq, n_integration_pts, local_rhs, local_Drhs)
  USE share_kry
  USE precision
  USE sizes

  IMPLICIT NONE
  INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
  REAL (pr), INTENT (IN) :: t_loc
  REAL (pr), DIMENSION (n_integration_pts,n_eq), INTENT (IN) :: u, U_b
  REAL (pr), DIMENSION (n_integration_pts*n_eq) :: rmd_t


    INTERFACE 
	! find Right Hand Side of the problem
	FUNCTION local_rhs (u, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: local_rhs
	END FUNCTION local_rhs
	! find Jacobian of Right Hand Side of the problem
	FUNCTION local_Drhs (u, u_b, t_local, n_eq, n_integration_pts )
		USE precision
		USE sizes
		USE pde
		USE share_kry
		IMPLICIT NONE
		INTEGER  , INTENT (IN) ::  n_eq, n_integration_pts
		REAL (pr), INTENT (IN) ::  t_local
		REAL (pr), DIMENSION (n_integration_pts,n_eq) :: u, u_b
		REAL (pr), DIMENSION (n_integration_pts*n_eq) :: local_Drhs

	END FUNCTION local_Drhs
  END INTERFACE

  rmd_t = local_rhs (u + U_b, t_loc, n_eq, n_integration_pts) - &
	local_rhs (U_b, told, n_eq, n_integration_pts) - local_Drhs (u, U_b, t_loc, n_eq, n_integration_pts) 
  !changed, I do not know wheter it is right, or not, but changing  rhs(U_b,t)-> rhs(U_b, told)
  !seemes fixed the problem of stability
END FUNCTION rmd_t


FUNCTION diag_mat (m, val)
  USE share_kry
  USE precision
  IMPLICIT NONE
  INTEGER :: i
  INTEGER, INTENT (IN) :: m
  COMPLEX (pr), DIMENSION (m), INTENT (IN)   :: val
  COMPLEX (pr), DIMENSION (m,m) :: diag_mat

  diag_mat = CMPLX (0.0_pr, 0.0_pr)
  DO i = 1, m
     diag_mat(i,i) = val(i)
  END DO
END FUNCTION diag_mat

FUNCTION u_vec (m, val)
  USE share_kry
  USE precision
  IMPLICIT NONE
  INTEGER :: i
  INTEGER, INTENT (IN) :: m
  REAL (pr), INTENT (IN) :: val
  REAL (pr), DIMENSION (m) :: u_vec
	
  u_vec (1) = val
  u_vec (2:m) = 0.0_pr
END FUNCTION u_vec
!--********************************
!--End Krylov time step subroutines
!--********************************

END MODULE kry_mod
