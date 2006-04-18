!--************************************************************************
!--Begin Krylov time step subroutines
!--************************************************************************
MODULE share_kry
  IMPLICIT NONE
  INTEGER                                           :: kry_l
  INTEGER, PARAMETER                                :: kry_m = 2, n_grid = 2, j_it = 2
  REAL (pr)                                         :: tol
  REAL (pr), DIMENSION (:,:,:), ALLOCATABLE, SAVE :: ub
  REAL (pr), DIMENSION (:,:), ALLOCATABLE, SAVE :: wb
END MODULE share_kry

SUBROUTINE krylov_r (u_b)
  USE share_kry
  IMPLICIT NONE
  
  !--Arguments
  REAL (pr), DIMENSION (n_dim), INTENT (INOUT)  :: u_b

  INTEGER                                       :: i, j, j_p, m
  REAL (pr)                                     :: t0, t1, t2, t3
  REAL (pr)                                     :: drag, lift
  REAL (pr), DIMENSION (3)                      :: sdrag, slift
  REAL (pr)                                     :: dt, t
  REAL (pr)                                     :: err, mod_cj, mod_rhs_U, mod_Ub
  REAL (pr), DIMENSION (n_dim)                  :: drhs, rhs, rhs_U, u_aux1, u_aux2, zsum, zsum_err
  REAL (pr), DIMENSION (n_grid)                 :: tau_p
  REAL (pr), DIMENSION (n_dim, n_grid)          :: R_taup, u_err, u_tau
  REAL (pr), DIMENSION (n_dim, kry_l)           :: v
  REAL (pr), DIMENSION (n_dim, j_it)            :: c_j
  REAL (pr), DIMENSION (kry_l, kry_l)           :: hess 
  REAL (pr), DIMENSION (n_dim, kry_m, j_it)     :: v_m
  REAL (pr), DIMENSION (kry_m, kry_m, j_it)     :: h_m 
  LOGICAL :: ireturn

  INTEGER                                      :: iwrite
  REAL (pr), DIMENSION (2)                     :: cfl, u_max, w_rms
  REAL (pr), DIMENSION (0:n(1)-1, 0:n(2)-1, 2) :: u
  REAL (pr), DIMENSION (0:n(1)-1, 0:n(2)-1)    :: w

  INTERFACE 
     SUBROUTINE arnoldi (kry, u, mod_u, v, h, u_b, time)
       USE share_kry
       IMPLICIT NONE
       INTEGER,                           INTENT (IN) :: kry
       REAL (pr),                         INTENT (IN) :: mod_u, time
       REAL (pr), DIMENSION (n_dim),      INTENT (IN)  :: u, u_b
       REAL (pr), DIMENSION (n_dim, kry), INTENT (OUT) :: v 
       REAL (pr), DIMENSION (kry, kry),   INTENT (OUT) :: h
     END SUBROUTINE arnoldi
     FUNCTION exp_mat (hess, dt, flag)
       USE share_kry
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: flag
       REAL (pr), INTENT (IN) :: dt
       REAL (pr), DIMENSION (kry_l, kry_l), INTENT (IN) :: hess
       REAL (pr), DIMENSION (kry_l, kry_l) :: exp_mat
     END FUNCTION exp_mat
     FUNCTION integ (hess, j, dt, flag)
       USE share_kry
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: flag, j
       REAL (pr), INTENT (IN) :: dt
       REAL (pr), DIMENSION (kry_m, kry_m), INTENT (IN) :: hess
       REAL (pr), DIMENSION (kry_m, kry_m) :: integ
     END FUNCTION integ
     SUBROUTINE  least_square (Ndim, Nobs, NCOF, tau, REM, BB)
       USE share_kry
       IMPLICIT NONE
       INTEGER ,                          INTENT (IN)  :: Ndim, Nobs, NCOF
       REAL (pr), DIMENSION (Nobs),       INTENT (IN)  :: tau
       REAL (pr), DIMENSION (Ndim,Nobs),  INTENT (IN)  :: REM
       REAL (pr), DIMENSION (Ndim,Ncof),  INTENT (OUT) :: BB
     END SUBROUTINE least_square
     SUBROUTINE rhs_kry (u_kry, time, rhs_u) 
       IMPLICIT NONE
       REAL (pr),                    INTENT (IN)    :: time
       REAL (pr), DIMENSION (n_dim)                 :: u_kry
       REAL (pr), DIMENSION (n_dim), INTENT (OUT)   :: rhs_u
     END SUBROUTINE rhs_kry
     FUNCTION rmd_t (u, U_b, rhs_u, time) 
       USE share_kry  
       IMPLICIT NONE  
       REAL (KIND = pr),                INTENT (IN) :: time
       REAL (pr), DIMENSION (n_dim), INTENT (IN) :: u, U_b 
       REAL (pr), DIMENSION (n_dim), INTENT (IN) :: rhs_u 
       REAL (pr), DIMENSION (n_dim)              :: rmd_t  
     END FUNCTION rmd_t
     SUBROUTINE save_fields (u, iwrite)
       USE fourier
       IMPLICIT NONE
       INTEGER,                                     INTENT (IN) :: iwrite
       REAL(pr), DIMENSION (0:n(1)-1, 0:n(2)-1, 2), INTENT (IN) :: u
     END SUBROUTINE save_fields
     FUNCTION u_vec (m, val)
       USE share_kry
       IMPLICIT NONE
       INTEGER :: m
       REAL (pr), INTENT (IN) :: val
       REAL (pr), DIMENSION (m) :: u_vec
     END FUNCTION u_vec
     SUBROUTINE cal_drag (u, drag, lift)
       USE fourier
       IMPLICIT NONE
       REAL (pr),                                    INTENT (OUT) :: drag, lift
       REAL (pr), DIMENSION (0:n(1)-1, 0:n(2)-1, 2), INTENT (IN)  :: u  
     END SUBROUTINE cal_drag
     SUBROUTINE cal_drag_surf (u, t)
       IMPLICIT NONE
       REAL (pr),                                    INTENT (IN) :: t
       REAL (pr), DIMENSION (0:n(1)-1, 0:n(2)-1, 2), INTENT (IN) :: u
     END SUBROUTINE cal_drag_surf
     SUBROUTINE cal_drag_local (u, iwrite)
       IMPLICIT NONE
       INTEGER,                                      INTENT (IN)  :: iwrite
       REAL (pr), DIMENSION (0:n(1)-1, 0:n(2)-1, 2), INTENT (IN)  :: u
     END SUBROUTINE cal_drag_local
    END INTERFACE

  !-- Open file for data
  IF (inicond==3) THEN
     OPEN (16, file = TRIM(file_gen)//'_log', STATUS = 'old', FORM = 'formatted', position = 'append')
  ELSE
     OPEN (16, file = TRIM(file_gen)//'_log', status = 'replace', form = 'formatted')
  END IF
  IF (idrag==1) OPEN (17, file = TRIM(file_gen)//'_force', status = 'replace', form = 'formatted')
  IF (idrag==3) OPEN (18, file = TRIM(file_gen)//'_partial', status = 'replace', form = 'formatted')
  
  !--Time loop   
  dt = eps
  t  = t_init  
  iwrite = 0
  CALL CPU_TIME (t0)
  DO WHILE (t <= t_end)  
     CALL CPU_TIME (t2)
     !--Generate orthonormal basis for Krylov subspace v and approximate operator h
     mod_Ub = SQRT (DOT_PRODUCT (u_b, u_b))
     CALL rhs_kry (U_b, t, rhs_U)
     mod_rhs_u = SQRT (DOT_PRODUCT (rhs_u, rhs_u)) 
     CALL arnoldi (kry_l, rhs_U, mod_rhs_U, v, hess, U_b, t)

     ireturn = .TRUE.
     m = 1
     DO WHILE (ireturn)
        !--Chebychev grid     
        DO j_p = 1, n_grid
           tau_p(j_p) = dt * (1.0_pr - COS (j_p * pi / n_grid))/2.0_pr
        
           !--Linear solution at each grid point
           u_tau(:,j_p) = MATMUL (v, MATMUL (exp_mat (hess, tau_p(j_p), 1), u_vec (kry_l, mod_rhs_u)))
           u_err(:,j_p) = MATMUL (v, MATMUL (exp_mat (hess, tau_p(j_p), 2), u_vec (kry_l, mod_rhs_u)))

           !--Remainder term	
           R_taup(:,j_p) = rmd_t (u_tau(:,j_p), U_b, rhs_u, t+tau_p(j_p))  
        END DO

        !--Obtain the coefficients C_j
        CALL least_square (n_dim, n_grid, j_it, tau_p, R_taup, c_j)

        !--Form krylov subspace for each polynomial
        DO j = 1, j_it
           mod_cj = SQRT (DOT_PRODUCT (c_j(:,j), c_j(:,j)))
           CALL arnoldi (kry_m, c_j(:,j), mod_cj, v_m(:,:,j), h_m(:,:,j), u_b, t)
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
              zsum     = zsum     + u_aux1
              zsum_err = zsum_err + u_aux2
           END DO
           
           !--Final form for u at each grid-point
           u_tau(:,j_p) = zsum
        END DO

        !--Local error
        CALL rhs_kry (u_tau(:,n_grid)+U_b, t+tau_p(n_grid), rhs)
        err = tau_p(n_grid) * MAXVAL(ABS(zsum_err-rhs)) / MAXVAL(ABS(u_b))

        IF (err<tol) THEN
           IF (m/=1) write (6,'("After = ",es11.4)') err
           CALL CPU_TIME (t3)
           u_b = u_b + u_tau(:,n_grid)
           t   = t + tau_p(n_grid)
           IF (err<tol/4.0_pr) THEN !--Assume third-order error (verified)
              dt = tau_p(n_grid) * 1.5_pr 
           ELSE
              dt = tau_p(n_grid)
           END IF
           ireturn = .FALSE.

           !--Output analysis
           CALL vecmat (U_b, u)
           !--Calculate cfl
           DO i = 1, 2
              u_max(i) = MAXVAL(ABS(u(:,:,i)+Umn(i)))
           END DO
           cfl = u_max * tau_p(n_grid) / (len/REAL(n))

           !--Set up cylinder velocity
           uo(1)  = u_b(n_dim-2)*COS(phi) - u_b(n_dim)*SIN(phi)   
           uo(2)  = u_b(n_dim-2)*SIN(phi) + u_b(n_dim)*COS(phi) 
           
           !--Calculate drag and lift
           CALL cal_drag (u, drag, lift)
           IF(idrag==1) CALL cal_drag_surf (u, t)
           IF(idrag==3) CALL cal_drag_partial (u, t)
!!$           WRITE (6, '(12(es13.6,1x))') t, tau_p(n_grid), cfl(1), cfl(2), drag, lift, &
!!$                u_b(n_dim-3), u_b(n_dim-1), u_b(n_dim-2), u_b(n_dim), t3-t2
           WRITE (16, '(12(es13.6,1x))') t, tau_p(n_grid), cfl(1), cfl(2), drag, lift, &
                u_b(n_dim-3), u_b(n_dim-1), u_b(n_dim-2), u_b(n_dim), t3-t2
           IF (INT (t/dwrite) > 0 .AND. ABS (t - INT (t/dwrite)*dwrite) < dt/2.0) THEN !--Save fields
              iwrite = iwrite + 1
              CALL Save_fields (u, iwrite)
              IF(idrag==2) CALL cal_drag_local (u, iwrite)
           END IF
        ELSE
           dt = dt * 0.75_pr !--Decrease error by 1/2 assuming third-order error
           m  = m+1
           ireturn = .TRUE.
           WRITE (6,'("Before = ",es11.4)') err
        END IF
     END DO
  END DO
  CALL CPU_TIME (t1)
  WRITE (6,'("total cpu time = ", es8.2)') t1-t0
  CLOSE (16)
  IF (idrag==1) CLOSE (17)
  IF (idrag==2) CLOSE (18)
END SUBROUTINE krylov_r

FUNCTION exp_mat (hess, dt, flag)
  USE share_kry
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: flag
  REAL (pr), INTENT (IN) :: dt
  REAL (pr), DIMENSION (kry_l, kry_l), INTENT (IN) :: hess

  INTEGER :: i, j
  REAL (pr), DIMENSION (kry_l, kry_l) :: exp_mat
  COMPLEX (pr), DIMENSION (kry_l) :: eval
  COMPLEX (pr), DIMENSION (kry_l, kry_l) :: evec, evec_inv

  !--Variables for linear algebra routines
  INTEGER :: info
  INTEGER, DIMENSION (kry_l) :: ipvt
  REAL (pr), DIMENSION (34*kry_l) :: work
  REAL (pr), DIMENSION (kry_l) :: wr, wi
  REAL (pr), DIMENSION (kry_l, kry_l) :: h_tmp, vl, vr
  COMPLEX (pr), DIMENSION (2) :: det
  COMPLEX (pr), DIMENSION (kry_l) :: work1

  INTERFACE
     FUNCTION diag_mat (m, val)
       USE share_kry
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: m
       COMPLEX (pr), DIMENSION (m), INTENT (IN) :: val
       COMPLEX (pr), DIMENSION (m,m) :: diag_mat
     END FUNCTION diag_mat
  END INTERFACE

  h_tmp = hess
  CALL dgeev ('N', 'V', kry_l, h_tmp, kry_l, wr, wi, vl, 1, vr, kry_l, work, 34*kry_l, info)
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
  CALL zgetri (kry_l, evec_inv, kry_l, ipvt, work1, 34*kry_l, info)

  !--Calculate exponential matrix   
  IF (flag == 1) exp_mat = REAL (MATMUL (evec, MATMUL (diag_mat (kry_l, (EXP (dt * eval) - 1.0_pr) / eval), evec_inv)), pr)  
  IF (flag == 2) exp_mat = REAL (MATMUL (evec, MATMUL (diag_mat (kry_l,  EXP (dt * eval)), evec_inv)), pr)
END FUNCTION exp_mat

SUBROUTINE arnoldi (kry, u, mod_u, v, h, u_b, time)
  USE share_kry
  IMPLICIT NONE
  INTEGER,                           INTENT (IN) :: kry
  REAL (pr),                         INTENT (IN) :: mod_u, time
  REAL (pr), DIMENSION (n_dim),      INTENT (IN)  :: u, u_b
  REAL (pr), DIMENSION (n_dim, kry), INTENT (OUT) :: v 
  REAL (pr), DIMENSION (kry, kry),   INTENT (OUT) :: h

  INTEGER :: i, j
  REAL (pr), DIMENSION (n_dim) :: Av_j, w
  
  INTERFACE
     SUBROUTINE drhs_kry (u_kry, time, drhs_u)
       IMPLICIT NONE
       REAL (pr),                    INTENT (IN)    :: time
       REAL (pr), DIMENSION (n_dim)                 :: u_kry
       REAL (pr), DIMENSION (n_dim), INTENT (OUT)   :: drhs_u
     END SUBROUTINE drhs_kry
  END INTERFACE

  h = 0.0_pr
  w = 0.0_pr
  v = 0.0_pr
  v(:,1) = u / mod_u 
  DO j = 1, kry
     CALL drhs_kry (v(:,j), time, Av_j)
     w = Av_j
     DO i = 1, j
        h (i,j) = DOT_PRODUCT (v(:,i), Av_j) 
        w = w - v(:,i) * h(i,j) 
     END DO
     IF (j < kry) THEN
        h (j+1,j) = SQRT (DOT_PRODUCT (w, w))
        v(:,j+1) = w / h(j+1,j)
     END IF
  END DO
END SUBROUTINE arnoldi

SUBROUTINE integral (Int, lambda, j, dt)
  USE share_kry
  IMPLICIT NONE
  INTEGER :: i
  INTEGER , INTENT (IN) :: j
  REAL (pr), INTENT (IN) :: dt
  COMPLEX (pr), INTENT (OUT) :: Int
  COMPLEX (pr),INTENT (IN) :: lambda
  COMPLEX (pr), DIMENSION (0:j) :: Rec

  Rec(0) = 1.0_pr/lambda * (EXP (lambda * dt) - 1.0_pr)
  DO i = 1, j
     Rec(i)= 1.0_pr/lambda * (REAL(i, pr) * Rec(i-1)- dt**i)
  END DO
  Int = Rec(j)
END SUBROUTINE integral

SUBROUTINE  least_square (Ndim, Nobs, NCOF, tau, REM, BB)
  USE share_kry
  IMPLICIT NONE
  INTEGER ,                          INTENT (IN)  :: Ndim, Nobs, NCOF
  REAL (pr), DIMENSION (Nobs),       INTENT (IN)  :: tau
  REAL (pr), DIMENSION (Ndim,Nobs),  INTENT (IN)  :: REM
  REAL (pr), DIMENSION (Ndim,Ncof),  INTENT (OUT) :: BB

  INTEGER                     :: i, nn, Ndeg
  REAL (pr), DIMENSION (Nobs) :: Xdata
  REAL (pr), DIMENSION (Nobs) :: Ydata
  REAL (pr)                   :: det, det1, det2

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

FUNCTION integ (hess, j, dt, flag)
  USE share_kry
  IMPLICIT NONE
  INTEGER :: i
  INTEGER, INTENT (IN) :: flag, j
  REAL (pr), INTENT (IN) :: dt
  REAL (pr), DIMENSION (kry_m, kry_m), INTENT (IN) :: hess
  REAL (pr), DIMENSION (kry_m, kry_m) :: integ
  COMPLEX (pr), DIMENSION (kry_m, kry_m) :: evec, evec_inv
  COMPLEX (pr), DIMENSION (kry_m)   :: eval, stok

  !--Variables for linear algebra routines
  INTEGER :: info
  INTEGER, DIMENSION (kry_m) :: ipvt
  REAL (pr), DIMENSION (34*kry_m) :: work
  REAL (pr), DIMENSION (kry_m) :: wr, wi
  REAL (pr), DIMENSION (kry_m, kry_m) :: h_tmp, vl, vr
  COMPLEX (pr), DIMENSION (2) :: det
  COMPLEX (pr), DIMENSION (kry_m) :: work1

  INTERFACE
     FUNCTION diag_mat (m, val)
       USE share_kry
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: m
       COMPLEX (pr), DIMENSION (m), INTENT (IN)   :: val
       COMPLEX (pr), DIMENSION (m,m) :: diag_mat
     END FUNCTION diag_mat
     SUBROUTINE integral (Int, lambda, j, dt)
       USE share_kry
       IMPLICIT NONE
       INTEGER , INTENT (IN) :: j
       REAL (pr), INTENT (IN) :: dt
       COMPLEX (pr),INTENT (IN) :: lambda
       COMPLEX (pr), INTENT (OUT) :: Int
     END SUBROUTINE integral
  END INTERFACE

  h_tmp = hess
  CALL dgeev ('N', 'V', kry_m, h_tmp, kry_m, wr, wi, vl, 1, vr, kry_m, work, 34*kry_m, info)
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
     CALL integral (stok(i), eval(i), j, dt)
  END DO

  evec_inv = evec
  CALL zgetrf (kry_m, kry_m, evec_inv, kry_m, ipvt, info)
  CALL zgetri (kry_m, evec_inv, kry_m, ipvt, work1, 34*kry_m, info)

  !--Calculate exponential matrix 
  IF (flag == 1) integ = REAL (MATMUL (evec, MATMUL (diag_mat (kry_m, stok), evec_inv)), pr)  
  IF (flag == 2) integ = REAL (MATMUL (evec, MATMUL (diag_mat (kry_m, eval*stok), evec_inv)), pr)
END FUNCTION integ

FUNCTION rmd_t (u, u_b, rhs_u, time)  
  USE share_kry  
  IMPLICIT NONE  
  
  REAL (pr),                    INTENT (IN) :: time
  REAL (pr), DIMENSION (n_dim), INTENT (IN) :: u, U_b
  REAL (pr), DIMENSION (n_dim), INTENT (IN) :: rhs_u
  REAL (pr), DIMENSION (n_dim)              :: rmd_t  

  REAL (pr), DIMENSION (n_dim) :: rhs1, drhs
  
  INTERFACE
     SUBROUTINE rhs_kry (u_kry, time, rhs_u) 
       IMPLICIT NONE
       REAL (pr),                    INTENT (IN)    :: time
       REAL (pr), DIMENSION (n_dim)                 :: u_kry
       REAL (pr), DIMENSION (n_dim), INTENT (OUT)   :: rhs_u
     END SUBROUTINE rhs_kry
     SUBROUTINE drhs_kry (u_kry, time, drhs_u)
       IMPLICIT NONE
       REAL (pr),                    INTENT (IN)    :: time
       REAL (pr), DIMENSION (n_dim)                 :: u_kry
       REAL (pr), DIMENSION (n_dim), INTENT (OUT)   :: drhs_u
     END SUBROUTINE drhs_kry
  END INTERFACE

  CALL drhs_kry (u, time, drhs)
  CALL rhs_kry  (u + u_b, time, rhs1)

  rmd_t = rhs1 - (rhs_u + drhs)   
END FUNCTION rmd_t

FUNCTION diag_mat (m, val)
  USE share_kry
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
