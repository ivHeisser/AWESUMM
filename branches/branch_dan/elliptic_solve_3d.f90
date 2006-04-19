!--**********************************    
!--Subroutines to solve Lu(u)=f
!--**********************************

MODULE elliptic_mod  
  USE wlt_trns_mod
  USE wlt_vars
  USE elliptic_vars
  !USE  precision
  !USE  sizes
  !USE  elliptic_vars
  !USE  pde
  !USE  share_consts
  !USE  share_kry

CONTAINS

!--**********************************    
!--Begin subroutines to solve Lu(u)=f
!--**********************************
SUBROUTINE Linsolve (u, f, tol, nlocal, ne, Lulocal, Lulocal_diag)
  !--Solves equation Lu(u) = f for u.
  USE precision
  USE wlt_vars
  USE elliptic_vars
  USE util_vars
  USE pde
  IMPLICIT NONE

  INTEGER,                          INTENT (IN)    :: nlocal, ne
  REAL (pr),                        INTENT (IN)    :: tol
  REAL (pr), DIMENSION (nlocal,ne), INTENT (INOUT) :: u
  REAL (pr), DIMENSION (nlocal,ne), INTENT (INOUT) :: f


  INTEGER, PARAMETER                     :: j_up = 0, j_down = 1, noclip = 0
  INTEGER, PARAMETER :: internal = 1, normal = 0, low = 0, high = 1
  INTEGER             :: i, ii, j, jj, jmin, jmax, j0, k, kk, m, ie, clip_finest, clip_j, clip_coarsest, clip_exact
  INTEGER :: iclp
  INTEGER,   DIMENSION (j_lev)           :: iclip
  REAL (pr), DIMENSION (nlocal,ne,j_lev) :: res, v
  REAL (pr), DIMENSION (ne)              :: res_clip
  REAL (pr)                              :: error, scl_rhs, tolh

  INTERFACE
     FUNCTION Lulocal (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE wlt_vars
	   USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal
     END FUNCTION Lulocal
     FUNCTION Lulocal_diag (jlev, nlocal, ne, meth, clip)
       USE precision
       USE wlt_vars
	   USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag
     END FUNCTION Lulocal_diag

  END INTERFACE

  PRINT *,'Linsolve: solve Lu(u)=f '

  !--Clipping
  iclp = (mxyz(1)-1+prd(1))*(mxyz(2)/2-1+prd(2)) + mxyz(1)/2 +prd(1)
  IF (SUM(nbnd) == 0) THEN !--Periodic boundary conditions
     clip_finest   = 0
     clip_j        = 0
     clip_coarsest = 0
     clip_exact    = 1
     iclip = 1
  ELSE                     !--Non-periodic boundary conditions
     clip_finest   = 0
     clip_j        = 0
     clip_coarsest = 1
     clip_exact    = 0
     DO j = 1, j_lev
        iclip(j) = Nwlt_lev(j,0) + 1 + mxyz(2)/2
     END DO
  END IF
  
  !--Solve problem Lu(u)=f
  scl_rhs = MAX(MAXVAL(ABS(f)), 1.0_pr)
 
  tolh = tol * scl_rhs

  !---------- Standard multigrid strategy ------------------------
  jmin = 1
  jmax = j_lev
  IF(clip_finest == 1) THEN
     DO ie=1,ne
        u(1:nlocal,ie)= u(1:nlocal,ie)-u(iclip(j_lev),ie)
     END DO
     res_clip(1:ne) = RESHAPE( f(iclip(j_lev),1:ne), (/ne/) )
     f(iclip(j_lev),1:ne) = 0.0_pr
  END IF

  PRINT *,'Initial iterative solver'
  CALL gmres (jmax, kry_p, nlocal, ne, high, clip_finest, u, f, Lulocal, Lulocal_diag)

  IF(clip_finest == 1) THEN
     f(iclip(j_lev):iclip(j_lev),1:ne) =  RESHAPE( res_clip(1:ne), (/1,ne/) )
  END IF

  res(:,:,j_lev) = f - RESHAPE( Lulocal (j_lev, u, nlocal, ne, high, noclip), (/nlocal,ne/) ) 

  error = SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)) !--l2 error

  k = 1
  IF (wlog) WRITE (6,'("Initial error = ", es21.10)') error
  IF (wlog) WRITE (6,'("scl_rhs = ", es21.10)') scl_rhs
  IF (wlog) WRITE (6,'("scaled tol = ", es21.10)') tolh
  DO WHILE (error > tolh .AND. k <= 15 .OR. k==1)
     IF (wlog) WRITE (6,'("----------------------- V-cycle Iteration ", i3, " -----------------------")') k
!-- Down V-cycle ----------------------------------------------------------------------------------------------------
     PRINT *,'Down V-cycle'
     DO j = jmax, jmin+1, -1
        m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
        v(1:m,1:ne,j) = 0.0_pr

        PRINT *,'Jacoby soln j = ',j
        CALL Jacoby(v(1:m,1:ne,j), res(1:m,1:ne,j), j, m, ne, len_iter, low, clip_j, Lulocal, Lulocal_diag)

       IF(clip_j == 1) res(iclip(j):iclip(j),1:ne,j) =  RESHAPE( res_clip(1:ne), (/1,ne/) )
        res(1:m,1:ne,j-1) = res(1:m,1:ne,j) - RESHAPE (Lulocal (j, v(1:m,1:ne,j), m, ne, low, noclip), (/m,ne/) ) 
        CALL wlt_interpolate(res(1:nlocal,1:ne,j-1), ne,  1, ne, j, j-1, &
	   nlocal, internal)

     END DO

     !-- Coarsest level ----------------------------------------------------------------------------------------------------
     j = jmin
     m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
     v(1:m,1:ne,j) = 0.0_pr
     IF(clip_coarsest == 1) THEN
        DO ie=1,ne
           v(1:m,ie,j)= v(1:m,ie,j)-v(iclip(j),ie,j)
        END DO
        res_clip(1:ne) = RESHAPE( res(iclip(j),1:ne,j), (/ne/) )
        res(iclip(j),1:ne,j) = 0.0_pr
     END IF
!db_lines version different here, in Lulocal I think...
!PRINT *,'NO gmres on coarsest level'
     PRINT *,'Coarsest Level iterative Solver'
     CALL gmres (j, kry_p_coarse, m, ne, high, clip_coarsest, v(1:m,1:ne,j), res(1:m,1:ne,j), Lulocal, Lulocal_diag)
     IF(clip_coarsest == 1) THEN
        DO ie=1,ne
           v(1:m,ie,j)= v(1:m,ie,j) - v(iclip(j),ie,j)
        END DO
        res(iclip(j):iclip(j),1:ne,j) =  RESHAPE( res_clip(1:ne), (/1,ne/) )
     END IF


     !-- Up V-cycle ------------------
	 PRINT *,'Up V-cycle'
     DO j = jmin+1, jmax
        m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral

!PRINT * ,'UPV bfr interp j = ', j
!PRINT * ,' v(1:10,1:ne,j-1) ', v(1:10,1:ne,j-1)

        CALL wlt_interpolate(v(:,1:ne,j-1), ne, 1, ne, j-1, j, nlocal, normal)
!PRINT * ,'UPV after interp j = ', j
!PRINT * ,' v(1:10,1:ne,j-1) ', v(1:10,1:ne,j-1)

        v(1:m,1:ne,j) = v(1:m,1:ne,j) + w0 * v(1:m,1:ne,j-1)
        IF(clip_j == 1) THEN
           DO ie=1,ne
              v(1:m,ie,j)= v(1:m,ie,j)-v(iclip(j),ie,j)
           END DO
           res_clip(1:ne) = RESHAPE( res(iclip(j),1:ne,j), (/ne/) )
           res(iclip(j),1:ne,j) = 0.0_pr
        END IF
		PRINT *,'Jacoby soln j = ',j
        CALL Jacoby (v(1:m,1:ne,j), res(1:m,1:ne,j), j, m, ne, len_iter, low, clip_j, Lulocal, Lulocal_diag)
        IF(clip_j == 1) res(iclip(j):iclip(j),1:ne,j) =  RESHAPE( res_clip(1:ne), (/1,ne/) )
        res(1:m,1:ne,j) = res(1:m,1:ne,j) - RESHAPE (Lulocal (j, v(1:m,1:ne,j), m, ne, low, noclip), (/m,ne/) )
 
      END DO
     u = u + w1 * v(:,:,jmax) 
     IF(clip_exact==1) THEN
        DO ie=1,ne
           u(1:nlocal,ie)= u(1:nlocal,ie)-u(iclip(j_lev),ie)
        END DO
     END IF
     res(:,:,j_lev) = f - RESHAPE(Lulocal (j_lev, u, nlocal, ne, high, noclip), (/m,ne/) ) ; error = MAXVAL (ABS(res(:,:,j_lev)))

     !--------- Exact Solver ---------
     IF(clip_finest == 1) THEN
        DO ie=1,ne
           u(1:nlocal,ie)= u(1:nlocal,ie)-u(iclip(j_lev),ie)
        END DO
        res_clip(1:ne) = RESHAPE( f(iclip(j_lev),1:ne), (/ne/) )
        f(iclip(j_lev),1:ne) = 0.0_pr
     END IF

     PRINT *,'Exact iterative Solver'
     CALL gmres (j_lev, kry_p, nlocal, ne, high, clip_finest, u, f, Lulocal, Lulocal_diag)

     IF(clip_finest == 1) f(iclip(j_lev):iclip(j_lev),1:ne) =  RESHAPE( res_clip(1:ne), (/1,ne/) )
    IF(clip_exact==1) THEN
        DO ie=1,ne
           u(1:nlocal,ie)= u(1:nlocal,ie)-u(iclip(j_lev),ie)
        END DO
     END IF
     res(:,:,j_lev) = f - RESHAPE (Lulocal (j_lev, u, nlocal, ne, high, noclip), (/nlocal,ne/))


     error = SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)) !--l2 error
     IF (wlog) WRITE (6,'("      After V-cycle", i2, ": L2 residue = ", es21.11)') k,error/scl_rhs !was es11.4 format DG
     IF (wlog) WRITE (6,'("      After V-cycle", i2, ": error = ", es21.11)') k, error
     k = k+1
  END DO
  WRITE (6,'(" "/)')
END SUBROUTINE Linsolve



SUBROUTINE BiCGSTAB (jlev, nlocal, ne, len, meth, clip, tol, u, f, Lulocal, Lulocal_diag)
  !--Solves the linear equation L(u) = f using Bi-CGSTAB algorithm (van der Vorst 1992)
  !--This is a conjugate gradient type algorithm
  USE precision
  USE elliptic_vars
  USE util_vars
  IMPLICIT NONE
  INTEGER, INTENT (IN)        :: jlev, nlocal, ne, len, meth, clip 
  REAL (pr), DIMENSION (nlocal*ne), INTENT (IN) :: f
  REAL (pr), DIMENSION (nlocal*ne), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN)  :: tol

  INTEGER :: i, ie, shift
  REAL (pr) :: alpha, b1, error, norm, omega1, ro, ro_old, error_scale
  REAL (pr), DIMENSION (nlocal*ne) :: diag, p, res, res0, s1, t_local, v

INTEGER itmp !debugging

  INTERFACE
     FUNCTION Lulocal (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal
     END FUNCTION Lulocal
     FUNCTION Lulocal_diag (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
	   REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag
     END FUNCTION Lulocal_diag
  END INTERFACE
 
! DO itmp=0,ne-1
!   PRINT *,' MINMAX(f) itmp+1 ', MINVAL(f(itmp*nlocal+1:(1+itmp)*nlocal)),MAXVAL(f(itmp*nlocal+1:(1+itmp)*nlocal))
!   PRINT *,' MINMAX(u) itmp+1 ', MINVAL(u(itmp*nlocal+1:(1+itmp)*nlocal)),MAXVAL(u(itmp*nlocal+1:(1+itmp)*nlocal))
!END DO
 
PRINT *, 'calling Lulocal_diag() from BiCGSTAB(), meth = ', meth
!PRINT *,'MINMAX(f)',MINVAL(f),MAXVAL(f)
!PRINT *,'MINMAX(u)',MINVAL(u),MAXVAL(u)

  diag = Lulocal_diag(jlev, u, nlocal, ne, meth, clip)


v= Lulocal (jlev, u, nlocal, ne, meth, clip)
!PRINT *,'MINMAX(v)',MINVAL(v),MAXVAL(v)
!PRINT *,'MINMAX(diag)',MINVAL(diag),MAXVAL(diag)


  res = (f - Lulocal (jlev, u, nlocal, ne, meth, clip))/diag

!PRINT *,'MINMAX(res)',MINVAL(res),MAXVAL(res)

  res0 = res

  ro   = 1.0_pr
  alpha = 1.0_pr
  omega1 = 1.0_pr

  v     = 0.0_pr
  p     = 0.0_pr

  i = 0
  DO
     i = i+1

     ro_old = ro
!PRINT *,'MINMAX(res0(1:nlocal) ', MINVAL(res0(1:nlocal)), MAXVAL(res0(1:nlocal))
!PRINT *,'MINMAX(res0(nlocal+1:2*nlocal) ', MINVAL(res0(nlocal+1:2*nlocal)), MAXVAL(res0(nlocal+1:2*nlocal))
!PRINT *,'MINMAX(res0(2*nlocal+1:3*nlocal) ', MINVAL(res0(2*nlocal+1:3*nlocal)), MAXVAL(res0(2*nlocal+1:3*nlocal))
!PRINT *,'MINMAX(res0(3*nlocal+1:4*nlocal) ', MINVAL(res0(3*nlocal+1:4*nlocal)), MAXVAL(res0(3*nlocal+1:4*nlocal))
!PRINT *,'MINMAX(res0(4*nlocal+1:5*nlocal) ', MINVAL(res0(4*nlocal+1:5*nlocal)), MAXVAL(res0(4*nlocal+1:5*nlocal))
!PRINT *,'MINMAX(res(1:nlocal) ', MINVAL(res(1:nlocal)), MAXVAL(res(1:nlocal))
!PRINT *,'MINMAX(res(nlocal+1:2*nlocal) ', MINVAL(res(nlocal+1:2*nlocal)), MAXVAL(res(nlocal+1:2*nlocal))
!PRINT *,'MINMAX(res(2*nlocal+1:3*nlocal) ', MINVAL(res(2*nlocal+1:3*nlocal)), MAXVAL(res(2*nlocal+1:3*nlocal))
!PRINT *,'MINMAX(res(3*nlocal+1:4*nlocal) ', MINVAL(res(3*nlocal+1:4*nlocal)), MAXVAL(res(3*nlocal+1:4*nlocal))
!PRINT *,'MINMAX(res(4*nlocal+1:5*nlocal) ', MINVAL(res(4*nlocal+1:5*nlocal)), MAXVAL(res(4*nlocal+1:5*nlocal))
!PRINT *,'MINMAX(res0 ', MINVAL(res0), MAXVAL(res0)
!PRINT *,'MINMAX(res ', MINVAL(res), MAXVAL(res)

!PRINT *,'DOT_PRODUCT (res0(1:nlocal), res(1:nlocal)) ', DOT_PRODUCT (res0(1:nlocal), res(1:nlocal))
!PRINT *,'DOT_PRODUCT (res0(nlocal+1:2*nlocal), res(nlocal+1:2*nlocal)) ', &
!         DOT_PRODUCT (res0(nlocal+1:2*nlocal), res(nlocal+1:2*nlocal))
!PRINT *,'DOT_PRODUCT (res0(2*nlocal+1:3*nlocal), res(2*nlocal+1:3*nlocal)) ', &
!         DOT_PRODUCT (res0(2*nlocal+1:3*nlocal), res(2*nlocal+1:3*nlocal))
!PRINT *,'DOT_PRODUCT (res0(3*nlocal+1:4*nlocal), res(3*nlocal+1:4*nlocal)) ', &
!         DOT_PRODUCT (res0(3*nlocal+1:4*nlocal), res(3*nlocal+1:4*nlocal))
!PRINT *,'DOT_PRODUCT (res0(4*nlocal+1:5*nlocal), res(4*nlocal+1:5*nlocal)) ', &
!         DOT_PRODUCT (res0(4*nlocal+1:5*nlocal), res(4*nlocal+1:5*nlocal))


     ro = DOT_PRODUCT (res0, res) 
!PRINT *,'ro ', ro

!!DO itmp=1,n
!!   ro = ro + res(itmp) * res0(itmp)
!!   print *, itmp, ro
!!END DO

b1 = (ro/ro_old) * (alpha/omega1)
!PRINT *,'b1',b1

     p = res + b1 * (p - omega1 * v)
!PRINT *,'MINMAX(p)',MINVAL(p),MAXVAL(p)

     v = Lulocal (jlev, p, nlocal, ne, meth, clip)/diag
     !**** note if v = 0, then p is null space of operator Lulocal
!PRINT *,'MINMAX(v)',MINVAL(v),MAXVAL(v)

     alpha = ro / DOT_PRODUCT (res0, v)
!PRINT *,'alpha ', alpha

     s1 = res - alpha * v
!PRINT *,'MINMAX(s1)',MINVAL(s1),MAXVAL(s1)
!PRINT *,'MINMAX(s1(1:nlocal) ', MINVAL(s1(1:nlocal)), MAXVAL(s1(1:nlocal))
!PRINT *,'MINMAX(s1(nlocal+1:2*nlocal) ', MINVAL(s1(nlocal+1:2*nlocal)), MAXVAL(s1(nlocal+1:2*nlocal))
!PRINT *,'MINMAX(s1(2*nlocal+1:3*nlocal) ', MINVAL(s1(2*nlocal+1:3*nlocal)), MAXVAL(s1(2*nlocal+1:3*nlocal))
!PRINT *,'MINMAX(s1(3*nlocal+1:4*nlocal) ', MINVAL(s1(3*nlocal+1:4*nlocal)), MAXVAL(s1(3*nlocal+1:4*nlocal))
!PRINT *,'MINMAX(s1(4*nlocal+1:5*nlocal) ', MINVAL(s1(4*nlocal+1:5*nlocal)), MAXVAL(s1(4*nlocal+1:5*nlocal))

     t_local = Lulocal (jlev, s1, nlocal, ne, meth, clip)/diag
!PRINT *,'MINMAX(t_local)',MINVAL(t_local),MAXVAL(t_local)

     omega1 = DOT_PRODUCT (t_local, s1) / DOT_PRODUCT (t_local, t_local)
!PRINT *,'omega1 ',omega1
 
     u = u + alpha*p + omega1*s1
!PRINT *,'MINMAX(u)',MINVAL(u),MAXVAL(u)
     res = s1 - omega1 * t_local
     error = 0.0_pr
     DO ie = 1, ne
        shift = (ie-1) * nlocal

		!original    error = error + SUM((diag(shift+1:shift+nlocal)*res(shift+1:shift+nlocal))**2*dA)
		error_scale = SUM((diag(shift+1:shift+nlocal)*u(shift+1:shift+nlocal))**2*dA)
		IF( error_scale /= 0.0_pr ) THEN
           error = error + SUM((diag(shift+1:shift+nlocal)*res(shift+1:shift+nlocal))**2*dA)/ error_scale
        END IF
     END DO
     error = SQRT(error/ne) !--Actual average l2 error
	 PRINT *,'Using Relative Error'
     WRITE (6,'("BICGSTAB iteration ",i3,1x," l2 error = ",es11.4)') i, error

     IF (error<tol .OR. i==len) EXIT
  END DO


END SUBROUTINE BiCGSTAB

SUBROUTINE gmres (jlev, kry, nlocal, ne, meth, clip, psi, b_loc, Lulocal, Lulocal_diag)
  !--Solves a linear system of the form Apsi = b, using initial guess psi0 
  USE precision
  USE elliptic_vars
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, kry, nlocal, ne, meth, clip
  INTEGER :: i, j, info, lwork, kryh, ntotal, ie, shift
  REAL (pr), DIMENSION (nlocal*ne), INTENT (IN) :: b_loc
  REAL (pr), DIMENSION (nlocal*ne), INTENT (INOUT) :: psi
  REAL (pr), DIMENSION (nlocal*ne) :: w, res
  REAL (pr), DIMENSION (nlocal*ne, kry+1) :: v 
  REAL (pr), DIMENSION (kry+1, kry) :: hess
  REAL (pr)                         :: hess_last
  REAL (pr), DIMENSION (kry+1) :: e1
  REAL (pr) :: beta_loc
  REAL (pr), DIMENSION (kry+(kry+1)*32) :: work
  REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag_tmp ! local result of Lulocal_diag
  REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_tmp ! TESTDG local result of Lulocal_diag

  INTERFACE 
     FUNCTION Lulocal (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal
     END FUNCTION Lulocal
     FUNCTION Lulocal_diag (jlev, nlocal, ne, meth, clip)
       USE precision
       USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag
     END FUNCTION Lulocal_diag
  END INTERFACE

  ntotal = nlocal*ne

  kryh = MIN(kry,ntotal)
  hess_last = HUGE(hess_last) !set hass_last to max possile value

  !
  ! Call Lulocal_diag once and store result 
  !
  Lulocal_diag_tmp = Lulocal_diag(jlev, nlocal, ne, meth, clip)
!  Lulocal_tmp = Lulocal (jlev, psi, nlocal, ne, meth, clip) !TEST
!PRINT *,'gmres ', MINVAL(Lulocal_diag_tmp), MAXVAL(Lulocal_diag_tmp), SQRT(SUM(Lulocal_diag_tmp*Lulocal_diag_tmp))!TESTDG
!PRINT *,'gmres ', MINVAL(Lulocal_tmp), MAXVAL(Lulocal_tmp), SQRT(SUM(Lulocal_tmp*Lulocal_tmp))!TESTDG
!PRINT *,'gmres ', MINVAL(b_loc), MAXVAL(b_loc), SQRT(SUM(b_loc*b_loc))!TESTDG

!PRINT *, 'calling Lulocal_diag() from gmres(), meth = ', meth

  res = ( b_loc - Lulocal (jlev, psi, nlocal, ne, meth, clip) ) / Lulocal_diag_tmp

!TESTDG  PRINT *,'TEST L2norm psi(:,ie) (real space, in gmres )1 ' , SUM( psi(:)**2 )
!PRINT *,'gmres ', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG
  beta_loc = SQRT (DOT_PRODUCT (res, res))
!WRITE(*,'("beta_loc = ", e21.11 )') beta_loc !TESTDG

  hess = 0.0_pr
  w    = 0.0_pr
  v    = 0.0_pr
  v(:,1) = res / beta_loc 
  j = 1 

  DO WHILE( j <= kryh) 
  
 !PRINT *, 'calling Lulocal_diag() 2 from gmres(), meth = ', meth

     w = Lulocal(jlev, v(:,j), nlocal, ne, meth, clip) / Lulocal_diag_tmp
!PRINT *,'TEST gmres j, w', j,w
     DO i = 1, j
        hess (i,j) = DOT_PRODUCT (v(:,i), w) 
!PRINT *,'TEST gmres i, v(:,i)',i, v(:,i)
        w = w - v(:,i) * hess(i,j) 
     END DO
     hess(j+1,j) = SQRT (DOT_PRODUCT (w, w))

     !OLD IF(hess(j+1,j) > 1.e-12_pr )  THEN
     IF(hess(j+1,j) > tol_gmres .AND. .NOT. ( tol_gmres_stop_if_larger .AND. hess(j+1,j) > hess_last)  )  THEN
        v(:,j+1) = w / hess (j+1,j)
     ELSE
	    IF( hess(j+1,j) > hess_last ) PRINT *,'Exiting gmres iteration hess(j+1,j) > hess_last'
        v(:,j+1) = 0._pr
        kryh=j
     END IF
     hess_last = hess(j+1,j) ! save last error criterion

	 WRITE (*,'(" GMRES it = ",I4 ," Err = ",  es21.11 )') j, hess(j+1,j)
     j = j+1
  END DO
  e1 = 0.0_pr ; e1(1) = beta_loc

!PRINT *,'gmres before DGLES kryh, info', kryh, info
!PRINT *,'gmres before DGLES hess ', hess
!PRINT *,'gmres before DGLES e1 ', e1
!PRINT *,'gmres before DGLES work ', work

  CALL DGELS ('N', kryh+1, kryh, 1, hess, kry+1, e1, kry+1, work, kry+(kry+1)*32, info)

!PRINT *,'gmres after  DGLES e1(1:kryh) ,', e1(1:kryh)

  IF (info /=0) WRITE (6,'(i3)') info
  psi = psi + MATMUL (v(:,1:kryh), e1(1:kryh))  

END SUBROUTINE gmres
!
!**************************************************************************
!
SUBROUTINE Jacoby(u, f, jlev, nlocal, ne, len, meth, clip, Lulocal, Lulocal_diag)
  USE precision
  USE sizes
  USE elliptic_vars
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nlocal, ne, jlev, len, meth, clip
  REAL (pr), DIMENSION (1:nlocal*ne), INTENT (INOUT) :: u
  REAL (pr), DIMENSION (1:nlocal*ne), INTENT (IN) :: f
  REAL (pr), DIMENSION (1:nlocal*ne)              :: res
  REAL (pr) :: cu_predict, cf_predict, a, ax, ay, d
  INTEGER :: i,j,jj,k,kk,ie,shift
  INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: ibndr, istep, ishift
  INTEGER, PARAMETER :: internal = 1, normal = 0
  REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag_tmp
  INTERFACE
!!$     SUBROUTINE wlt_projection(u, j_in, j_out, nlocal, type)
!!$       USE precision
!!$       USE sizes
!!$       USE elliptic_vars
!!$       USE share_consts
!!$       IMPLICIT NONE
!!$       INTEGER, INTENT(IN) :: nlocal, j_in, j_out, type
!!$       REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: u
!!$     END SUBROUTINE wlt_projection
     FUNCTION Lulocal (jlev, u, nlocal, ne, meth, clip)
       USE precision
       USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal
     END FUNCTION Lulocal
     FUNCTION Lulocal_diag (jlev, nlocal, ne, meth, clip)
       USE precision
       USE elliptic_vars
       USE sizes
       USE pde
       IMPLICIT NONE
       INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
       REAL (pr), DIMENSION (nlocal*ne) :: u
       REAL (pr), DIMENSION (nlocal*ne) :: Lulocal_diag
     END FUNCTION Lulocal_diag
  END INTERFACE
  
!WRITE (*,'( "Entering Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u) , MAXVAL(u)
!WRITE (*,'( "Entering Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f) , MAXVAL(f)

  !
  ! call Lulocal_diag once anc save result
  !
  Lulocal_diag_tmp = Lulocal_diag (jlev, nlocal, ne, meth, clip)

  DO k = 1,len
     IF(SUM(nbnd) > 0) THEN
!PRINT *, 'calling Lulocal_diag() 1 from Jacoby(), meth = ', meth

        res = ( f - Lulocal (jlev, u, nlocal, ne, meth, clip) ) / Lulocal_diag_tmp

        DO ie=1,ne
           shift=(ie-1)*nlocal
           u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w3*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
        END DO
     END IF

 !PRINT *, 'calling Lulocal_diag() 2 from Jacoby(), meth = ', meth
    res = ( f - Lulocal (jlev, u, nlocal, ne, meth, clip) ) / Lulocal_diag_tmp

     DO ie=1,ne
        shift=(ie-1)*nlocal
        u(shift+1:shift+Nwlt_lev(jlev,0))=u(shift+1:shift+Nwlt_lev(jlev,0)) + w2*res(shift+1:shift+Nwlt_lev(jlev,0))
        IF(SUM(nbnd) > 0) THEN
           u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w4*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
        END IF
     END DO
!!$     IF(.TRUE.) THEN 
!!$        DO ie=1,ne
!!$           CALL wlt_projection(u((ie-1)*nlocal+1:ie*nlocal), jlev, jlev, nlocal, normal)
!!$       END DO
!!$     END IF
     
  END DO
!WRITE (*,'( "LEAVING Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u) , MAXVAL(u)
!WRITE (*,'( "LEAVING Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f) , MAXVAL(f)

END SUBROUTINE Jacoby





!--********************************
!--End subroutines for Lu(u)=f solver
!--********************************

END MODULE elliptic_mod
