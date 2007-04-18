!--**********************************    
!--Subroutines to solve Lu(u)=f
!--**********************************

MODULE elliptic_mod
  USE debug_vars  
  USE wlt_trns_mod
  USE wlt_vars
  USE elliptic_vars

CONTAINS

  !--**********************************    
  !--Begin subroutines to solve Lu(u)=f
  !--**********************************
  SUBROUTINE Linsolve (u, f, tol, nlocal, ne_local, clip, Lulocal, Lulocal_diag, SCL)
    !--Solves equation Lu(u) = f for u.
    USE precision
    USE wlt_vars
    USE elliptic_vars
    USE util_vars
    USE pde
    IMPLICIT NONE

    INTEGER,                          INTENT (IN)    :: nlocal, ne_local
    INTEGER, DIMENSION(ne_local),           INTENT (IN)    :: clip
    REAL (pr),                        INTENT (IN)    :: tol
    REAL (pr), DIMENSION (nlocal, ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal, ne_local), INTENT (INOUT) :: f
    REAL (pr), DIMENSION (ne_local), INTENT (IN), OPTIONAL :: SCL


    INTEGER, DIMENSION(ne_local)                           :: noclip
    INTEGER, PARAMETER                     :: j_up = 0, j_down = 1
    INTEGER             :: i, ii, j, jj, jmin, jmax, j0, k, kk, m, ie, mh, repeart_corrections
    INTEGER,   DIMENSION (j_lev)           :: iclip
    REAL (pr), DIMENSION (nlocal, ne_local,j_lev) :: res, v
    REAL (pr), DIMENSION (ne_local)              :: error, scl_u, scl_f, scl_local, tolh
    REAL (pr)                              :: floor_rhs
    REAL (pr), DIMENSION (nlocal, ne_local) :: res_old, res_new
    REAL (pr), DIMENSION (ne_local) :: w_correction
    REAL (pr), DIMENSION (nlocal,j_lev) :: dA_local
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev,  nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    noclip = 0

    PRINT *,'Linsolve: solve Lu(u)=f '
    floor_rhs = 1.e-12_pr
    !--Clipping
    DO j = 1, j_lev
       iclip(j) = i_clip(j)
    END DO
    !  
    !--Solve problem Lu(u)=f
    DO ie = 1, ne_local  !L2-norm
       scl_f(ie) =  SQRT(SUM(f(:,ie)**2*dA))
       scl_u(ie) =  SQRT(SUM(u(:,ie)**2*dA))
    END DO
    scl_local = MAX(scl_u,scl_f)
    IF( PRESENT(SCL) ) scl_local = MAX(scl_local, SCL)
    WHERE( scl_local < floor_rhs ) scl_local = 1.0_pr ! if scl_local is small, it becomes absolute error

    tolh = tol * scl_local

    !---------- Standard multigrid strategy ------------------------
    jmin = 1
    jmax = j_lev

<<<<<<< .mine
    IF(diagnostics_elliptic) PRINT *,'Initial iterative solver'
    PRINT *, jmax, kry_p, nlocal, ne_local, HIGH_ORDER, clip
    CALL gmres (jmax, kry_p, nlocal, ne_local, HIGH_ORDER, clip, u, f, Lulocal, Lulocal_diag)
    !PRINT *, jmax, kry_p, nlocal, ne_local, HIGH_ORDER, clip, u, f
    !PAUSE  'in Linsolve after gmres'
=======
    IF(diagnostics_elliptic) PRINT *,'Initial iterative solver'
    PRINT *, jmax, kry_p, nlocal, ne_local, HIGH_ORDER, clip
    CALL gmres (jmax, kry_p, nlocal, ne_local, HIGH_ORDER, clip, u, f, Lulocal, Lulocal_diag)
    PRINT *, jmax, kry_p, nlocal, ne_local, HIGH_ORDER, clip, u, f
    STOP 'in Linsolve'
>>>>>>> .r206

    res(:,:,j_lev) = f - RESHAPE( Lulocal (j_lev, u, nlocal, ne_local, HIGH_ORDER), (/nlocal, ne_local/) ) 


    IF(diagnostics_elliptic) PRINT *, 'after exactsolver: ||res||=', &
         SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2))/REAL(nlocal*ne_local,pr)), MAXVAL (ABS(res(:,:,j_lev))),SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)/sumdA)

    DO ie = 1, ne_local
       error(ie) = SQRT(SUM(res(:,ie,j_lev)**2*dA)/sumdA) !--l2 error
!!$     error(ie) = MAXVAL(ABS(res(:,ie,j_lev))) !L_infty error
<<<<<<< .mine
    END DO
    k = 1
    repeart_corrections = 0
    IF (wlog) WRITE (6,'("Initial error = ", es21.10)') error
    IF (wlog) WRITE (6,'("scl_local = ", es21.10)') scl_local
    IF (wlog) WRITE (6,'("absolute tol = ", es21.10," (stopping criteria)")') tolh
    DO WHILE ( ANY(error > tolh) .AND. k <= 50 )  !Oleg:  I do not like fixing # of iterations
       IF (wlog) WRITE (6,'("----------------------- V-cycle Iteration ", i3, " (",i1,") -----------------------")') k, repeart_corrections 
       !-- Down V-cycle ----------------------------------------------------------------------------------------------------
       IF(diagnostics_elliptic) PRINT *,'Down V-cycle'
       DO j = jmax, jmin+1, -1
          m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
          v(1:m,1:ne_local,j) = 0.0_pr
=======
    END DO
>>>>>>> .r206

          CALL Jacoby(v(1:m,1:ne_local,j), res(1:m,1:ne_local,j), j, m, ne_local, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)
          !PRINT *,'v=',v,'res=',res,'others=',j, m, ne_local, len_iter, LOW_ORDER, clip
          !PAUSE 'in Linsolve after Jacoby'

<<<<<<< .mine
=======
    k = 1
    repeart_corrections = 0
    IF (wlog) WRITE (6,'("Initial error = ", es21.10)') error
    IF (wlog) WRITE (6,'("scl_local = ", es21.10)') scl_local
    IF (wlog) WRITE (6,'("absolute tol = ", es21.10," (stopping criteria)")') tolh
    DO WHILE ( ANY(error > tolh) .AND. k <= 50 )  !Oleg:  I do not like fixing # of iterations
       IF (wlog) WRITE (6,'("----------------------- V-cycle Iteration ", i3, " (",i1,") -----------------------")') k, repeart_corrections 
       !-- Down V-cycle ----------------------------------------------------------------------------------------------------
       IF(diagnostics_elliptic) PRINT *,'Down V-cycle'
       DO j = jmax, jmin+1, -1
          m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
          v(1:m,1:ne_local,j) = 0.0_pr
>>>>>>> .r206

<<<<<<< .mine
          res(1:m,1:ne_local,j-1) = res(1:m,1:ne_local,j) - RESHAPE (Lulocal (j, v(1:m,1:ne_local,j), m, ne_local, LOW_ORDER), (/m, ne_local/) ) 
=======
          CALL Jacoby(v(1:m,1:ne_local,j), res(1:m,1:ne_local,j), j, m, ne_local, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)
          PRINT *,'v=',v,'res=',res,'others=',j, m, ne_local, len_iter, LOW_ORDER, clip; STOP 'in Linsolve'
>>>>>>> .r206


<<<<<<< .mine
          IF(diagnostics_elliptic) PRINT *, 'j=',j,' ||res||=',SQRT(SUM(SUM(res(1:m,1:ne_local,j-1)**2,DIM=2))/REAL(m*ne_local,pr)), MAXVAL (ABS(res(1:m,1:ne_local,j-1)))
=======
          res(1:m,1:ne_local,j-1) = res(1:m,1:ne_local,j) - RESHAPE (Lulocal (j, v(1:m,1:ne_local,j), m, ne_local, LOW_ORDER), (/m, ne_local/) ) 


          IF(diagnostics_elliptic) PRINT *, 'j=',j,' ||res||=',SQRT(SUM(SUM(res(1:m,1:ne_local,j-1)**2,DIM=2))/REAL(m*ne_local,pr)), MAXVAL (ABS(res(1:m,1:ne_local,j-1)))
>>>>>>> .r206
!!$        IF(diagnostics_elliptic) PRINT *, 'Low pass filtering'
!!$        CALL local_lowpass_filt(res(1:m,1:ne_local,j-1), j, m, ne_local, 1, ne_local )
!!$        IF(diagnostics_elliptic) PRINT *, 'j=',j,' ||res||=',SQRT(SUM(SUM(res(1:m,1:ne_local,j-1)**2,DIM=2))/REAL(m*ne_local,pr)), MAXVAL (ABS(res(1:m,1:ne_local,j-1)))

          CALL wlt_interpolate(res(1:nlocal,1:ne_local,j-1), ne_local,  1, ne_local, j, j-1, nlocal, LOW_ORDER, INTERNAL) !original
!!$        CALL wlt_interpolate(res(1:nlocal,1:ne_local,j-1), ne_local,  1, ne_local, j, j-1, nlocal, LOW_ORDER, NORMAL) 

       END DO

       !-- Coarsest level ----------------------------------------------------------------------------------------------------
       j = jmin
       m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
       v(1:m,1:ne_local,j) = 0.0_pr
       IF(diagnostics_elliptic) PRINT *,'Coarsest Level iterative Solver'
!!$     CALL BiCGSTAB (j, m, ne_local, len_bicgstab_coarse, low_order, clip, tol_gmres, v(1:m,1:ne_local,j), res(1:m,1:ne_local,j), Lulocal, Lulocal_diag, SCL=scl_local)
!!$     CALL Jacoby (v(1:m,1:ne_local,j), res(1:m,1:ne_local,j), j, m, ne_local, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)
       CALL gmres (j, kry_p_coarse, m, ne_local, LOW_ORDER, clip, v(1:m,1:ne_local,j), res(1:m,1:ne_local,j), Lulocal, Lulocal_diag)

       IF(diagnostics_elliptic) THEN
          res(1:m,1:ne_local,j) = res(1:m,1:ne_local,j) - RESHAPE (Lulocal (j, v(1:m,1:ne_local,j), m, ne_local, LOW_ORDER), (/m, ne_local/) )
          PRINT *, 'j=',j,' ||res||=',SQRT(SUM(SUM(res(1:m,1:ne_local,j)**2,DIM=2))/REAL(m*ne_local,pr)), MAXVAL (ABS(res(1:m,1:ne_local,j)))
       END IF
       !-- Up V-cycle ------------------
       IF(diagnostics_elliptic) PRINT *,'Up V-cycle'
       DO j = jmin+1, jmax
          m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
          CALL wlt_interpolate(v(:,1:ne_local,j-1), ne_local, 1, ne_local, j-1, j, nlocal, LOW_ORDER, NORMAL)
          !PRINT * ,'UPV after interp j = ', j
          !PRINT * ,' v(1:10,1:ne_local,j-1) ', v(1:10,1:ne_local,j-1)

          v(1:m,1:ne_local,j) = v(1:m,1:ne_local,j) + w0 * v(1:m,1:ne_local,j-1)

          IF(Jacoby_correction) THEN
             res(1:m,1:ne_local,j-1) = res(1:m,1:ne_local,j) - RESHAPE (Lulocal (j, v(1:m,1:ne_local,j), m, ne_local, LOW_ORDER), (/m, ne_local/) )
             IF(diagnostics_elliptic) PRINT *, 'Up V-cycle'
             CALL correction_factor (res(1:m,1:ne_local,j), res(1:m,1:ne_local,j-1), dA_level(1:m,j), w_min*w0, w0, w_correction, m, ne_local)
             DO ie =1, ne_local
                v(1:m,1:ne_local,j) = v(1:m,1:ne_local,j) + (w_correction(ie)-w0) * v(1:m,1:ne_local,j-1)
             END DO
!!$           mh = Nwlt_lev(j,0)
!!$           !internal points
!!$           IF(diagnostics_elliptic) PRINT *, 'internal points'
!!$           mh = Nwlt_lev(j,0)
!!$           CALL correction_factor (res(1:mh,1:ne_local,j), res(1:mh,1:ne_local,j-1), dA_level(1:mh,j), w_min*w0, w0, w_correction, mh, ne_local)
!!$           DO ie =1, ne_local
!!$              v(1:mh,1:ne_local,j) = v(1:mh,1:ne_local,j) + (w_correction(ie)-w0) * v(1:mh,1:ne_local,j-1)
!!$           END DO
!!$           !boundary points
!!$           IF(diagnostics_elliptic) PRINT *, 'boundary points'
!!$           IF( mh < m) THEN
!!$              CALL correction_factor (res(mh+1:m,1:ne_local,j), res(mh+1:m,1:ne_local,j-1), dA_level(mh+1:m,j), w_min*w0, w0, w_correction, m-mh, ne_local)
!!$              DO ie =1, ne_local
!!$                 v(mh+1:m,1:ne_local,j) = v(mh+1:m,1:ne_local,j) + (w_correction(ie)-w0) * v(mh+1:m,1:ne_local,j-1)
!!$              END DO
!!$           END IF
          END IF

          CALL Jacoby (v(1:m,1:ne_local,j), res(1:m,1:ne_local,j), j, m, ne_local, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)


!!!!!!!!!!!! need to add correction here

          res(1:m,1:ne_local,j) = res(1:m,1:ne_local,j) - RESHAPE (Lulocal (j, v(1:m,1:ne_local,j), m, ne_local, LOW_ORDER), (/m, ne_local/) )

          IF(diagnostics_elliptic) PRINT *, 'j=',j,' ||res||=',SQRT(SUM(SUM(res(1:m,1:ne_local,j)**2,DIM=2))/REAL(m*ne_local,pr)), MAXVAL (ABS(res(1:m,1:ne_local,j)))

       END DO

       IF(multigrid_correction) res(:,:,j_lev-1) = f - RESHAPE(Lulocal (j_lev, u, nlocal, ne_local, HIGH_ORDER), (/m, ne_local/) )

       u = u + w1 * v(:,:,jmax) 

       IF(multigrid_correction) THEN
          res(:,:,j_lev) = f - RESHAPE(Lulocal (j_lev, u, nlocal, ne_local, HIGH_ORDER), (/m, ne_local/) )
          IF(diagnostics_elliptic) PRINT *, 'update after multi-grid'
          CALL correction_factor (res(1:m,:,j_lev-1), res(1:m,:,j_lev), dA_level(1:m,j_lev), w_min*w1, w_max*w1, w_correction, m, ne_local)
          DO ie =1, ne_local
             u(1:m,ie) = u(1:m,ie) + (w_correction(ie)-w1) * v(1:m,ie,jmax) 
          END DO
!!$        mh = Nwlt_lev(j_lev,0)
!!$        !internal points
!!$        IF(diagnostics_elliptic) PRINT *, 'internal points'
!!$        CALL correction_factor (res(1:mh,:,j_lev-1), res(1:mh,:,j_lev), dA_level(1:mh,j_lev), w_min*w1, w_max*w1, w_correction, mh, ne_local)
!!$        DO ie =1, ne_local
!!$           u(1:mh,ie) = u(1:mh,ie) + (w_correction(ie)-w1) * v(1:mh,ie,jmax) 
!!$        END DO
!!$        !boundary points
!!$        IF(diagnostics_elliptic) PRINT *, 'boundary points'
!!$        IF( mh < m) THEN
!!$           CALL correction_factor (res(mh+1:m,:,j_lev-1), res(mh+1:m,:,j_lev), dA_level(mh+1:m,j_lev), w_min*w1, w_max*w1, w_correction, m-mh, ne_local)
!!$           DO ie =1, ne_local
!!$              u(mh+1:m,ie) = u(mh+1:m,ie) + (w_correction(ie)-w1) * v(mh+1:m,ie,jmax) 
!!$           END DO
!!$        END IF
       END IF

       res(:,:,j_lev) = f - RESHAPE(Lulocal (j_lev, u, nlocal, ne_local, HIGH_ORDER), (/nlocal, ne_local/) )

       DO ie = 1, ne_local
          error(ie) = SQRT(SUM(res(:,ie,j_lev)**2*dA)/sumdA) !--l2 error
!!$        error(ie) = MAXVAL(ABS(res(:,ie,j_lev))) !L_infty error
       END DO

       IF(diagnostics_elliptic .OR. .TRUE.) &
            PRINT *, 'before exact solver: ||res||=', &
            SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2))/REAL(nlocal*ne_local,pr)), MAXVAL (ABS(res(:,:,j_lev))), &
            SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)/sumdA)

       !--------- Exact Solver ---------

       IF(diagnostics_elliptic) PRINT *,'Exact iterative Solver'

       IF(GMRES_correction .AND. kry_p > 0  )  THEN
          v(:,:,j_lev) = u         
          res(:,:,j_lev-1 ) = res(:,:,j_lev ) 
       END IF

       IF( kry_p > 0) THEN
          CALL gmres (j_lev, kry_p, nlocal, ne_local, HIGH_ORDER, clip, u, f, Lulocal, Lulocal_diag)
       END IF

       res(:,:,j_lev) = f - RESHAPE(Lulocal (j_lev, u, nlocal, ne_local, HIGH_ORDER), (/nlocal, ne_local/) )

       IF(diagnostics_elliptic) PRINT *, 'After exact solver: ||res||=', &
            SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2))/REAL(nlocal*ne_local,pr)), MAXVAL (ABS(res(:,:,j_lev))),&
            SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)/sumdA)

       IF(GMRES_correction) THEN
          IF(diagnostics_elliptic) PRINT *, 'GMRES correction'
          CALL correction_factor (res(:,:,j_lev-1), res(:,:,j_lev), dA_level(:,j_lev),w_min, w_max, w_correction, nlocal, ne_local)
          IF(diagnostics_elliptic) PRINT *, 'w_correction=',w_correction
          DO ie =1, ne_local
             u(:,ie) = v(:,ie,j_lev) + w_correction(ie) * (u(:,ie)-v(:,ie,j_lev)) 
          END DO
!!$        mh = Nwlt_lev(j_lev,0)
!!$        m=nlocal
!!$        !internal points
!!$        IF(diagnostics_elliptic) PRINT *, 'internal points'
!!$        CALL correction_factor (res(1:mh,:,j_lev-1), res(1:mh,:,j_lev), dA_level(1:mh,j_lev), w_min, w_max, w_correction, nlocal, ne_local)
!!$        DO ie =1, ne_local
!!$           u(1:mh,ie) = v(1:mh,ie,j_lev) + w_correction(ie) * (u(1:mh,ie)-v(:,ie,j_lev)) 
!!$        END DO
!!$        !boundary points
!!$        IF(diagnostics_elliptic) PRINT *, 'boundary points'
!!$        IF( mh < m) THEN
!!$           CALL correction_factor (res(mh+1:m,:,j_lev-1), res(mh+1:m,:,j_lev), dA_level(mh+1:m,j_lev), w1, w1, w_correction, nlocal-mh, ne_local)
!!$           DO ie =1, ne_local
!!$              u(mh+1:m,ie) = v(mh+1:m,ie,j_lev) + w_correction(ie) * (u(mh+1:m,ie)-v(mh+1:m,ie,j_lev)) 
!!$           END DO
!!$        END IF
          res(:,:,j_lev) = f - RESHAPE(Lulocal (j_lev, u, nlocal, ne_local, HIGH_ORDER), (/nlocal, ne_local/) )
          IF(diagnostics_elliptic) PRINT *, 'After GMRES correction: ||res||=', &
               SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2))/REAL(nlocal*ne_local,pr)), MAXVAL (ABS(res(:,:,j_lev))),&
               SQRT(SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)/sumdA)
          IF (ALL(w_correction==w_min) ) THEN
             repeart_corrections = repeart_corrections + 1
          ELSE
             repeart_corrections = 0
          END IF
       END IF

       !OLEG: I put this change to stabilize solutoin when f = 0 and initial guess is 0
       DO ie = 1, ne_local  !L2-norm
          scl_u(ie) =  SQRT(SUM(u(:,ie)**2*dA))
       END DO
       scl_local = MAX(scl_u,scl_f)
       IF( PRESENT(SCL) ) scl_local = MAX(scl_local, SCL)
       WHERE( scl_local < floor_rhs ) scl_local = 1.0_pr ! if scl_local is small, it becomes absolute error
       tolh = tol * scl_local
       IF(diagnostics_elliptic) PRINT *, 'scl_u=',scl_u
       IF(diagnostics_elliptic) PRINT *, 'scl_f=',scl_f
       IF(diagnostics_elliptic .AND. PRESENT(SCL) ) PRINT *, 'SCL=',SCL
       IF(diagnostics_elliptic) PRINT *, 'scl_local=',scl_local

       DO ie = 1, ne_local
          error(ie) = SQRT(SUM(res(:,ie,j_lev)**2*dA)/sumdA) !--l2 error
!!$        error(ie) = MAXVAL(ABS(res(:,ie,j_lev))) !L_infty error
       END DO
       IF (wlog) WRITE (6,'("      After V-cycle", i4, ": relative L2 residue = ",20(es21.11,1x))') k,error/scl_local !was es11.4 format DG
       IF (wlog) WRITE (6,'("      After V-cycle", i4, ": absolute L2 residue = ",20(es21.11,1x))') k, error
       k = k+1
       IF( repeart_corrections > 4) THEN
          WRITE(*,'("WARNING: the iterations stopped converging, and started diverging")')
          k =k + 100
       END IF
    END DO
    WRITE (6,'(" ")')
  END SUBROUTINE Linsolve

  SUBROUTINE correction_factor (res_old, res_new, dA_local, w_min, w_max, w_correction, nlocal, ne_local)
    !-- correction factor for U_new = U_old  + w * dU
    USE precision
    IMPLICIT NONE

    INTEGER,                          INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal, ne_local), INTENT (IN) :: res_old, res_new
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: dA_local
    REAL (pr), INTENT (IN) :: w_min, w_max
    REAL (pr), DIMENSION (ne_local), INTENT (INOUT) :: w_correction
    REAL (pr), DIMENSION (nlocal, ne_local) :: del_res
    REAL (pr) :: Rold_Rold, Rnew_Rnew, dR_dR, dR_Rold, sumdA_local
    INTEGER :: ie

    sumdA_local = SUM(dA_local)
    IF(diagnostics_elliptic) PRINT *, 'correction_factor: sum dA=',sumdA_local
    del_res = res_new - res_old
    DO ie =1, ne_local
       dR_dR = DOT_PRODUCT(del_res(:,ie),del_res(:,ie))
       dR_Rold = DOT_PRODUCT(del_res(:,ie),res_old(:,ie))
       IF(diagnostics_elliptic) THEN
          Rold_Rold = DOT_PRODUCT(res_old(:,ie),res_old(:,ie))
          Rnew_Rnew = DOT_PRODUCT(res_new(:,ie),res_new(:,ie))
       END IF
!!$     dR_dR = DOT_PRODUCT(del_res(:,ie),del_res(:,ie)*dA_local(:))/sumdA_local
!!$     dR_Rold = DOT_PRODUCT(del_res(:,ie),res_old(:,ie)*dA_local(:))/sumdA_local
!!$     IF(diagnostics_elliptic) THEN
!!$        Rold_Rold = DOT_PRODUCT(res_old(:,ie),res_old(:,ie)*dA_local(:))/sumdA_local
!!$        Rnew_Rnew = DOT_PRODUCT(res_new(:,ie),res_new(:,ie)*dA_local(:))/sumdA_local
!!$     END IF
       w_correction(ie) = -dR_Rold/dR_dR
       IF(diagnostics_elliptic) THEN
          WRITE(*,'("w_correction=",E12.5," res: ",3(E12.5,1x))') &
               w_correction(ie), SQRT(Rold_Rold), SQRT(Rnew_Rnew), &
               SQRT(ABS(Rold_Rold+2.0_pr*w_correction(ie)*dR_Rold+w_correction(ie)**2*dR_dR)) 
       END IF
       w_correction(ie) = MIN(w_max,MAX(w_min, -dR_Rold/dR_dR ))
       IF(diagnostics_elliptic) THEN
          WRITE(*,'("w_correction=",E12.5," res: ",3(E12.5,1x))') &
               w_correction(ie), SQRT(Rold_Rold), SQRT(Rnew_Rnew), &
               SQRT(ABS(Rold_Rold+2.0_pr*w_correction(ie)*dR_Rold+w_correction(ie)**2*dR_dR)) 
       END IF
    END DO

  END SUBROUTINE correction_factor

  PURE FUNCTION i_clip (j) 
    IMPLICIT NONE 
    INTEGER, INTENT (IN):: j
    INTEGER :: i_clip

    IF (MINVAL(prd) == 1) THEN  ! all directions periodic 
       i_clip = 1
    ELSE ! atleast one direction is non-periodic
       i_clip = Nwlt_lev(j,0) + 1! + mxyz(2)/2
    END IF


  END FUNCTION i_clip

  SUBROUTINE BiCGSTAB (jlev, nlocal, ne_local, len, meth, clip, tol, u, f, Lulocal, Lulocal_diag, SCL)
    !--Solves the linear equation L(u) = f using Bi-CGSTAB algorithm (van der Vorst 1992)
    !--This is a conjugate gradient type algorithm
    USE precision
    USE elliptic_vars
    USE util_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN)        :: jlev, nlocal, ne_local, len, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN):: clip
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN) :: f
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (ne_local), INTENT (IN), OPTIONAL :: SCL
    REAL (pr), INTENT (IN)  :: tol

    INTEGER :: i, ie, shift
    REAL (pr) :: alpha, b1, error, error_scale, norm, omega1, ro, ro_old, floor
    REAL (pr) :: minmax_error_scale(0:1) 
    REAL (pr), DIMENSION (nlocal*ne_local) :: diag, p, res, res0, s1, t_local, v
    INTEGER :: iclip
    INTEGER itmp !debugging

    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev,  nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

    floor = 1.e-12_pr


    ! DO itmp=0, ne_local-1
    !   PRINT *,' MINMAX(f) itmp+1 ', MINVAL(f(itmp*nlocal+1:(1+itmp)*nlocal)),MAXVAL(f(itmp*nlocal+1:(1+itmp)*nlocal))
    !   PRINT *,' MINMAX(u) itmp+1 ', MINVAL(u(itmp*nlocal+1:(1+itmp)*nlocal)),MAXVAL(u(itmp*nlocal+1:(1+itmp)*nlocal))
    !END DO

    IF(diagnostics_elliptic) PRINT *, 'calling Lulocal_diag() from BiCGSTAB(), meth = ', meth
    !PRINT *,'MINMAX(f)',MINVAL(f),MAXVAL(f)
    !PRINT *,'MINMAX(u)',MINVAL(u),MAXVAL(u)

    diag = Lulocal_diag(jlev, nlocal, ne_local, meth)

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u(shift+1:ie*nlocal)= u(shift+1:ie*nlocal)-u(shift+iclip) 
    END DO

    res = (f - Lulocal (jlev, u, nlocal, ne_local, meth) )/diag

    !PRINT *,'MINMAX(res)',MINVAL(res),MAXVAL(res)

    res0 = res

    ro   = 1.0_pr
    alpha = 1.0_pr
    omega1 = 1.0_pr

    v     = 0.0_pr
    p     = 0.0_pr

    i = 0
    DO
       !--------------------- checking the error --------------------
       error = 0.0_pr
       minmax_error_scale = (/ 1.E24_pr, 0.0_pr /)

       DO ie = 1, ne_local
          shift = (ie-1) * nlocal
          !original    error = error + SUM((diag(shift+1:shift+nlocal)*res(shift+1:shift+nlocal))**2*dA)
!!$        error_scale = MAX( SUM((f(shift+1:shift+nlocal))**2*dA), SUM((diag(shift+1:shift+nlocal)*u(shift+1:shift+nlocal))**2*dA) )
          error_scale = SUM( u(shift+1:shift+nlocal)**2*dA )/sumdA
          !use of optional scaling argument.  Need to ensure since one variable can be exactly zer like in Poiseulle flow
          IF( PRESENT(SCL) ) error_scale = MAX(error_scale, SCL(ie)**2)
          minmax_error_scale(0) = MIN(minmax_error_scale(0),error_scale)
          minmax_error_scale(1) = MAX(minmax_error_scale(1),error_scale)
!!$        error = error + SUM((diag(shift+1:shift+nlocal)*res(shift+1:shift+nlocal))**2*dA)/ error_scale
          !note res is already normalized by diag, so it measures error in u
          error = error + SUM(res(shift+1:shift+nlocal)**2*dA)/ error_scale 
       END DO
       error = SQRT(error/REAL(ne_local))
       !PRINT *,'Using Relative Error'
       IF(diagnostics_elliptic) WRITE (6,'("BICGSTAB iteration ",i3,1x," l2 error = ",es11.4," min_error_scale= ",es11.4," max_error_scale= ",es11.4)') &
            i, error, minmax_error_scale

       !IF ( ALL( errors(1:ne_local) <= tol * error_scales(1:ne_local) ) .OR. i==len) EXIT
       IF ( error <= tol .OR. i==len) EXIT
       !-------------------------------------------------------------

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

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) p(shift+1:ie*nlocal)= p(shift+1:ie*nlocal)-p(shift+iclip) 
       END DO

       v = Lulocal (jlev, p, nlocal, ne_local, meth)/diag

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

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) s1(shift+1:ie*nlocal)= s1(shift+1:ie*nlocal)-s1(shift+iclip) 
       END DO

       t_local = Lulocal (jlev, s1, nlocal, ne_local, meth)/diag
       !PRINT *,'MINMAX(t_local)',MINVAL(t_local),MAXVAL(t_local)

       IF(MAXVAL(ABS(t_local)) >= floor) THEN
          omega1 = DOT_PRODUCT (t_local, s1) / DOT_PRODUCT (t_local, t_local)
       ELSE
          omega1 = 0.0_pr
       END IF
       !PRINT *,'omega1 ',omega1

       u = u + alpha*p + omega1*s1
       !PRINT *,'MINMAX(u)',MINVAL(u),MAXVAL(u)
       res = s1 - omega1 * t_local
    END DO

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u(shift+1:ie*nlocal)= u(shift+1:ie*nlocal)-u(shift+iclip) 
    END DO


  END SUBROUTINE BiCGSTAB

  SUBROUTINE gmres (jlev, kry, nlocal, ne_local, meth, clip, psi, b_loc, Lulocal, Lulocal_diag)
    !--Solves a linear system of the form Apsi = b, using initial guess psi0 
    USE precision
    USE elliptic_vars
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, kry, nlocal, ne_local, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN):: clip
    INTEGER :: i, j, info, lwork, kryh, ntotal, ie, shift
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN) :: b_loc
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: psi
    REAL (pr), DIMENSION (nlocal*ne_local) :: w, res
    REAL (pr), DIMENSION (nlocal*ne_local, kry+1) :: v 
    REAL (pr), DIMENSION (kry+1, kry) :: hess
    REAL (pr)                         :: hess_last
    REAL (pr), DIMENSION (kry+1) :: e1
    REAL (pr) :: beta_loc, scl_local
    REAL (pr), DIMENSION (kry+(kry+1)*32) :: work
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag_tmp ! local result of Lulocal_diag
    !  REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_tmp ! temp array
    INTEGER :: iclip

    INTERFACE 
       FUNCTION Lulocal (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev,  nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

    ntotal = nlocal*ne_local

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO

    scl_local =  MAX(SQRT(SUM(psi(:)**2)/REAL(nlocal*ne_local,pr)),SQRT(SUM(b_loc(:)**2)/REAL(nlocal*ne_local,pr)),1.e-12_pr)

    kryh = MIN(kry,ntotal)
    hess_last = HUGE(hess_last) !set hass_last to max possile value

<<<<<<< .mine
    !
    ! Call Lulocal_diag once and store result 
    !
    Lulocal_diag_tmp = Lulocal_diag(jlev, nlocal, ne_local, meth)
    !  Lulocal_tmp = Lulocal (jlev, psi, nlocal, ne_local, meth) !TEST
!!$    Lulocal_diag_tmp = 1.0_pr
    PRINT *,'gmres Lulocal_diag_tmp', MINVAL(Lulocal_diag_tmp), MAXVAL(Lulocal_diag_tmp), SQRT(SUM(Lulocal_diag_tmp*Lulocal_diag_tmp))!TESTDG
    !PRINT *,'gmres ', MINVAL(Lulocal_tmp), MAXVAL(Lulocal_tmp), SQRT(SUM(Lulocal_tmp*Lulocal_tmp))!TESTDG
    !PRINT *,'gmres ', MINVAL(b_loc), MAXVAL(b_loc), SQRT(SUM(b_loc*b_loc))!TESTDG
=======
    !
    ! Call Lulocal_diag once and store result 
    !
    Lulocal_diag_tmp = Lulocal_diag(jlev, nlocal, ne_local, meth)
    !  Lulocal_tmp = Lulocal (jlev, psi, nlocal, ne_local, meth) !TEST
    PRINT *,'gmres Lulocal_diag_tmp', MINVAL(Lulocal_diag_tmp), MAXVAL(Lulocal_diag_tmp), SQRT(SUM(Lulocal_diag_tmp*Lulocal_diag_tmp))!TESTDG
    !PRINT *,'gmres ', MINVAL(Lulocal_tmp), MAXVAL(Lulocal_tmp), SQRT(SUM(Lulocal_tmp*Lulocal_tmp))!TESTDG
    !PRINT *,'gmres ', MINVAL(b_loc), MAXVAL(b_loc), SQRT(SUM(b_loc*b_loc))!TESTDG
>>>>>>> .r206

<<<<<<< .mine
    !PRINT *, 'calling Lulocal_diag() from gmres(), meth = ', meth

    res = ( b_loc - Lulocal (jlev, psi, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

    !PRINT *, res
    !PAUSE 'in gmres'
    !PRINT *, b_loc
    PRINT *,'gmres res=', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG

    !TESTDG  PRINT *,'TEST L2norm psi(:,ie) (real space, in gmres )1 ' , SUM( psi(:)**2 )
    !PRINT *,'gmres ', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG
    beta_loc = SQRT (DOT_PRODUCT (res, res))
    !WRITE(*,'("beta_loc = ", e21.11 )') beta_loc !TESTDG

    hess = 0.0_pr
    w    = 0.0_pr
    v    = 0.0_pr
    v(:,1) = res / MAX(beta_loc,1.0e-24_pr) 
    j = 1 

    DO WHILE( j <= kryh ) 

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) v(shift+1:ie*nlocal,j)= v(shift+1:ie*nlocal,j)-v(shift+iclip,j) 
       END DO
       !PRINT *, 'calling Lulocal_diag() 2 from gmres(), meth = ', meth


       w = Lulocal(jlev, v(:,j), nlocal, ne_local, meth) / Lulocal_diag_tmp

       PRINT *,'gmres ', MINVAL(w), MAXVAL(w), SQRT(SUM(w*w))!TESTDG
       !PRINT *,'TEST gmres j, w', j,w
       DO i = 1, j
          hess (i,j) = DOT_PRODUCT (v(:,i), w) 
          !PRINT *,'TEST gmres i, v(:,i)',i, v(:,i)
          w = w - v(:,i) * hess(i,j) 
       END DO

       hess(j+1,j) = SQRT (DOT_PRODUCT (w, w))

       !OLD IF(hess(j+1,j) > 1.e-12_pr )  THEN
       IF(hess(j+1,j) > tol_gmres * scl_local .AND. .NOT. ( tol_gmres_stop_if_larger .AND. hess(j+1,j) > hess_last)  )  THEN
          v(:,j+1) = w / hess (j+1,j)
       ELSE
          IF( hess(j+1,j) > hess_last ) PRINT *,'Exiting gmres iteration hess(j+1,j) > hess_last'
          v(:,j+1) = 0.0_pr
          kryh=j
       END IF
       hess_last = hess(j+1,j) ! save last error criterion

       WRITE (*,'("GMRES it = ",I4 ," Err = ",  es21.11 )') j, hess(j+1,j)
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

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO

  END SUBROUTINE gmres
  !
  !**************************************************************************
  !
  SUBROUTINE Jacoby(u, f, jlev, nlocal, ne_local, len, meth, clip, Lulocal, Lulocal_diag)
    USE precision
    USE sizes
    USE elliptic_vars
    USE share_consts
    IMPLICIT NONE
=======
    !PRINT *, 'calling Lulocal_diag() from gmres(), meth = ', meth

    res = ( b_loc - Lulocal (jlev, psi, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

    PRINT *, res
    PAUSE
    PRINT *, b_loc
    PRINT *,'gmres res=', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG

    !TESTDG  PRINT *,'TEST L2norm psi(:,ie) (real space, in gmres )1 ' , SUM( psi(:)**2 )
    !PRINT *,'gmres ', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG
    beta_loc = SQRT (DOT_PRODUCT (res, res))
    !WRITE(*,'("beta_loc = ", e21.11 )') beta_loc !TESTDG

    hess = 0.0_pr
    w    = 0.0_pr
    v    = 0.0_pr
    v(:,1) = res / MAX(beta_loc,1.0e-24_pr) 
    j = 1 

    DO WHILE( j <= kryh ) 

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) v(shift+1:ie*nlocal,j)= v(shift+1:ie*nlocal,j)-v(shift+iclip,j) 
       END DO
       !PRINT *, 'calling Lulocal_diag() 2 from gmres(), meth = ', meth


       w = Lulocal(jlev, v(:,j), nlocal, ne_local, meth) / Lulocal_diag_tmp

       PRINT *,'gmres ', MINVAL(w), MAXVAL(w), SQRT(SUM(w*w))!TESTDG
       PRINT *,'TEST gmres j, w', j,w
       DO i = 1, j
          hess (i,j) = DOT_PRODUCT (v(:,i), w) 
          !PRINT *,'TEST gmres i, v(:,i)',i, v(:,i)
          w = w - v(:,i) * hess(i,j) 
       END DO

       hess(j+1,j) = SQRT (DOT_PRODUCT (w, w))

       !OLD IF(hess(j+1,j) > 1.e-12_pr )  THEN
       IF(hess(j+1,j) > tol_gmres * scl_local .AND. .NOT. ( tol_gmres_stop_if_larger .AND. hess(j+1,j) > hess_last)  )  THEN
          v(:,j+1) = w / hess (j+1,j)
       ELSE
          IF( hess(j+1,j) > hess_last ) PRINT *,'Exiting gmres iteration hess(j+1,j) > hess_last'
          v(:,j+1) = 0.0_pr
          kryh=j
       END IF
       hess_last = hess(j+1,j) ! save last error criterion

       WRITE (*,'("GMRES it = ",I4 ," Err = ",  es21.11 )') j, hess(j+1,j)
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

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO

  END SUBROUTINE gmres
  !
  !**************************************************************************
  !
  SUBROUTINE Jacoby(u, f, jlev, nlocal, ne_local, len, meth, clip, Lulocal, Lulocal_diag)
    USE precision
    USE sizes
    USE elliptic_vars
    USE share_consts
    IMPLICIT NONE
>>>>>>> .r206
!!$     END IF
    INTEGER, INTENT(IN) :: nlocal, ne_local, jlev, len, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN) :: clip
    REAL (pr), DIMENSION (1:nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (1:nlocal*ne_local), INTENT (IN) :: f
    REAL (pr), DIMENSION (1:nlocal*ne_local)              :: res
    REAL (pr) :: cu_predict, cf_predict, a, ax, ay, d
    INTEGER :: i,j,jj,k,kk,ie,shift
    INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
    INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
    INTEGER :: ibndr, istep, ishift, iclip
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag_tmp
    LOGICAL, PARAMETER :: print_diag_Jacoby = .FALSE.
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
       FUNCTION Lulocal (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev,  nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

    WRITE (*,'( "Entering Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u) , MAXVAL(u)
    WRITE (*,'( "Entering Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f) , MAXVAL(f)

<<<<<<< .mine
    !
    ! call Lulocal_diag once anc save result
    !
    Lulocal_diag_tmp = 0.0_pr
    Lulocal_diag_tmp = Lulocal_diag (jlev, nlocal, ne_local, meth)
!!$    Lulocal_diag_tmp = 1.0_pr
    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u(shift+1:ie*nlocal)= u(shift+1:ie*nlocal)-u(shift+iclip) 
    END DO
=======
    !
    ! call Lulocal_diag once anc save result
    !
    Lulocal_diag_tmp = Lulocal_diag (jlev, nlocal, ne_local, meth)
>>>>>>> .r206

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u(shift+1:ie*nlocal)= u(shift+1:ie*nlocal)-u(shift+iclip) 
    END DO

<<<<<<< .mine
    PRINT *, 'MINMAX_diag', jlev, nlocal, Nwlt_lev(jlev,1),MINVAL(ABS(Lulocal_diag_tmp)),MAXVAL(ABS(Lulocal_diag_tmp))
    PAUSE
=======
    DO k = 1,len
>>>>>>> .r206

    DO k = 1,len

       !PRINT *, 'calling Lulocal_diag() 2 from Jacoby(), meth = ', meth
       res = ( f - Lulocal (jlev, u, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

<<<<<<< .mine
       !PRINT *, 'calling Lulocal_diag() 2 from Jacoby(), meth = ', meth
       res = ( f - Lulocal (jlev, u, nlocal, ne_local, meth) ) / Lulocal_diag_tmp
=======
       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          ! updating internal points
          u(shift+1:shift+Nwlt_lev(jlev,0))=u(shift+1:shift+Nwlt_lev(jlev,0)) + w2*res(shift+1:shift+Nwlt_lev(jlev,0))
       END DO
>>>>>>> .r206

<<<<<<< .mine
       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          ! updating internal points
          u(shift+1:shift+Nwlt_lev(jlev,0))=u(shift+1:shift+Nwlt_lev(jlev,0)) + w2*res(shift+1:shift+Nwlt_lev(jlev,0))
       END DO
=======
>>>>>>> .r206


<<<<<<< .mine
=======
       ! updating booundary points
       IF(Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0)) THEN
          DO i = 1, 2
             !PRINT *, 'calling Lulocal_diag() 1 from Jacoby(), meth = ', meth
>>>>>>> .r206

<<<<<<< .mine
       ! updating booundary points
       IF(Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0)) THEN
          DO i = 1, 2
             !PRINT *, 'calling Lulocal_diag() 1 from Jacoby(), meth = ', meth

             res = ( f - Lulocal (jlev, u, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

             DO ie=1, ne_local
                shift=(ie-1)*nlocal
                ! updating boundary points
                u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w3*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
             END DO

             DO ie=1, ne_local
                shift=(ie-1)*nlocal
                !clipping the solution for ie variable
                IF(clip(ie) == 1) u(shift+1:ie*nlocal)= u(shift+1:ie*nlocal)-u(shift+iclip) 
             END DO

             IF(print_diag_Jacoby) THEN
                PRINT *, 'k,i=',k,i
                DO ie=1, ne_local
                   shift=(ie-1)*nlocal
                   PRINT *, 'Internal: ie = ',ie
                   WRITE(*,'("  ||res||_inf=",E12.5," ||res||_2=",E12.5)') MAXVAL(ABS(res(shift+1:shift+Nwlt_lev(jlev,0)))),&
                        SQRT(DOT_PRODUCT(res(shift+1:shift+Nwlt_lev(jlev,0)),res(shift+1:shift+Nwlt_lev(jlev,0)))/nlocal)
                   PRINT *, 'Boundary: '
                   WRITE(*,'("  ||res||_inf=",E12.5," ||res||_2=",E12.5)') MAXVAL(ABS(res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal))),&
                        SQRT(DOT_PRODUCT(res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal),res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal))/nlocal)
                   PRINT *,' '
                END DO
             END IF


          END DO
       END IF


=======
             res = ( f - Lulocal (jlev, u, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

             DO ie=1, ne_local
                shift=(ie-1)*nlocal
                ! updating boundary points
                u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=u(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w3*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
             END DO

             DO ie=1, ne_local
                shift=(ie-1)*nlocal
                !clipping the solution for ie variable
                IF(clip(ie) == 1) u(shift+1:ie*nlocal)= u(shift+1:ie*nlocal)-u(shift+iclip) 
             END DO

             IF(print_diag_Jacoby) THEN
                PRINT *, 'k,i=',k,i
                DO ie=1, ne_local
                   shift=(ie-1)*nlocal
                   PRINT *, 'Internal: ie = ',ie
                   WRITE(*,'("  ||res||_inf=",E12.5," ||res||_2=",E12.5)') MAXVAL(ABS(res(shift+1:shift+Nwlt_lev(jlev,0)))),&
                        SQRT(DOT_PRODUCT(res(shift+1:shift+Nwlt_lev(jlev,0)),res(shift+1:shift+Nwlt_lev(jlev,0)))/nlocal)
                   PRINT *, 'Boundary: '
                   WRITE(*,'("  ||res||_inf=",E12.5," ||res||_2=",E12.5)') MAXVAL(ABS(res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal))),&
                        SQRT(DOT_PRODUCT(res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal),res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal))/nlocal)
                   PRINT *,' '
                END DO
             END IF


          END DO
       END IF


>>>>>>> .r206
!!$     IF(.TRUE.) THEN 
!!$        DO ie=1, ne_local
!!$           CALL wlt_projection(u((ie-1)*nlocal+1:ie*nlocal), jlev, jlev, nlocal, NORMAL)
!!$       END DO
!!$     END IF

<<<<<<< .mine
    END DO
    WRITE (*,'( "LEAVING Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u) , MAXVAL(u)
    WRITE (*,'( "LEAVING Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f) , MAXVAL(f)
=======
    END DO
    WRITE (*,'( "LEAVING Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u) , MAXVAL(u)
    WRITE (*,'( "LEAVING Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f) , MAXVAL(f)
    STOP 'in Jacoby'
>>>>>>> .r206

  END SUBROUTINE Jacoby




  !--********************************
  !--End subroutines for Lu(u)=f solver
  !--********************************

END MODULE elliptic_mod
