! Fourier spectrum in wavelet space
! by Alexei Vezolainen
! June 2006
MODULE ft_aux
  USE precision
  USE io_3D
  IMPLICIT NONE
  
  PUBLIC :: ft_read_var, ft_compute,  &                              ! global user function:
       ft_clean_var
  
  PRIVATE :: clean_after_read_solution, set_table, set_table_aux, &  ! private functions
       check_dimension, test_alloc, &
       ixyz2indx_init,  &
       get_phi, get_psi, &
       print_solution, get_f3
  
  INTEGER, PARAMETER, PRIVATE :: MAXDIM = 4                       ! maximum dimension
  INTEGER, PARAMETER, PRIVATE :: VERB_1 = 0                        ! xmgr phi/psi
  INTEGER, PARAMETER, PRIVATE :: VERB_2 = 0                        ! xmgr FFT of phi/psi
  
  REAL (pr), DIMENSION (:), POINTER, PRIVATE :: scl               ! scl(1:n_var)
  COMPLEX, DIMENSION (:,:), ALLOCATABLE, PRIVATE :: PSI, PHI      ! tabulated wavelet functions
  INTEGER, PRIVATE :: i_p(0:MAXDIM)                               ! coordinate transformation array
CONTAINS
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! compoute FFT transform
  ! for the given values of k(:),   k \in [1..N]
  ! for the given variables ie(:)
  SUBROUTINE ft_compute( res, k, k_size, ie, ie_size )
    USE pde
    USE field
    INTEGER, INTENT(IN) :: k_size                         ! length of k(:)
    INTEGER, INTENT(IN) :: k(1:dim, 1:k_size)             ! kx(1), ky(1), kx(2), ky(2), ...
    COMPLEX, INTENT(INOUT) :: res(1:k_size)               ! FT result
    INTEGER, INTENT(IN) :: ie_size                        ! length of ie(:)
    INTEGER, INTENT(IN) :: ie(1:ie_size)                  ! array of variables to compute FFT for
    INTEGER :: ie_cur, k_cur                              ! current index
    INTEGER :: nn, j, wlt_type, face_type, j_df, kk, ios
    INTEGER :: xyz(1:MAXDIM), ii, iwlt
    COMPLEX :: summ, fac(1:MAXDIM), ONE

    ONE = -1.0D0
    fac(1:dim) = -2.0D0 * DACOS (-1.0D0) * CSQRT(ONE) / nxyz(1:dim)     ! -2\pi i / N(1:dim)
!!$    WRITE (*,*) 'nxyz=', nxyz, 'mxyz=', mxyz, 'nwlt=', nwlt, &
!!$         'j_lev=',j_lev, 'dim=',dim, 'fac=',fac(1:dim)
    

    ! for all k(:), for all ie(:)
    DO ie_cur = 1, ie_size
       DO k_cur = 1, k_size
          
          !WRITE (*,*) 'k=', k(1:dim,k_cur)
          ! ------------------------ level 1 -----------------------------
          summ = (0.0,0.0)
          nn = 0
          j = 1
          wlt_type = 0
          face_type = (3**dim - 1)/2
          DO j_df = j, j_lev
             DO kk = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                ii = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%ixyz
                iwlt = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%i
                xyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) + 1
!!$                WRITE (*,'("xyz=",2(1X,I3),", u=",10E15.5)') xyz(1:dim), u(iwlt,ie_cur), get_phi( k(1:dim,k_cur) )
!!$                !SUM(fac(1:dim)*(k(1:dim,k_cur)+5)*xyz(1:dim))
!!$                WRITE (*,*) k(1:dim,k_cur)

                ! x \in [1..N]
                ! k \in [1..N]
                ! FFT reconstruction
                summ = summ + u(iwlt,ie_cur) * &
                     get_phi( k(1:dim,k_cur) ) * &
                     CEXP (  SUM( fac(1:dim) * (k(1:dim,k_cur)-1) * (nxyz(1:dim)-xyz(1:dim)) )  )
                
!!$                ! function reconstruction
!!$                summ = summ + u(iwlt,ie_cur) * get_f3 ( k(:,k_cur), xyz(1:dim), 1, 0 )
                !exit
                nn = nn + 1
             END DO
          END DO


          ! ------------------------ levels 2:j_lev ----------------------
          DO j = 2, j_lev
             DO wlt_type = 1,2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO j_df = j, j_lev
                      DO kk = 1, indx_DB(j_df,wlt_type,face_type,j)%length            ! sweep through all wavelets
                         
                         ii = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%ixyz           ! 1D coordinate
                         iwlt = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%i            ! wavelet number
                         xyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) + 1      ! 3D coordinate
                         !print *, 'j=',j,', t=',wlt_type,', xyz=',xyz(1:dim), & !', u=',u(iwlt,ie_cur)
                         !     ', k=',k(:,k_cur)!, ', f=',get_f3 ( k(:,k_cur), xyz(1:dim), j, wlt_type )
                         
                         ! FFT reconstruction
                         summ = summ + u(iwlt,ie_cur) * get_psi( k(1:dim,k_cur),j,wlt_type ) * &
                              CEXP (  SUM( fac(1:dim) * (k(1:dim,k_cur)-1) * (nxyz(1:dim)-xyz(1:dim)) )  )

                         ! function reconstruction
                         ! summ = summ + u(iwlt,ie_cur) * get_f3 ( k(:,k_cur), xyz(1:dim), j, wlt_type )

                         nn = nn + 1
                      END DO
                   END DO
                END DO
             END DO
          END DO
          
          res (k_cur) = summ
          !PRINT *, summ, ABS(summ); stop

       END DO
    END DO
    
  END SUBROUTINE ft_compute
  !-----------------------------------------------------------------
  ! read result file
  ! initialize table of wavelet functions
  SUBROUTINE ft_read_var ( filename )
    USE pde
    USE field
    CHARACTER*(*), INTENT(IN) :: filename
    
    CALL read_solution_dim ( filename )
    CALL read_solution ( scl, DO_RESTART_FALSE, filename, DO_READ_ALL_VARS_TRUE )
    n_var = SIZE(u_variable_names(:))

    ! at this point we have:
    !  scl(1:n_var), indx_DB(), u(1:nwlt,1:n_var)
    !  u_variable_names, scl_global, n_var_wlt_fmly, xx

    ! check periodicity
    IF (ANY(prd(1:dim).EQ.0)) THEN
       PRINT *, 'ERROR: periodic data required'
       !STOP
    END IF

    ! set table of wavelet functions
    CALL set_table
    
    ! initialize coordinate transformation array
    CALL ixyz2indx_init

!!$    ! debug
!!$    CALL print_solution
    
  END SUBROUTINE ft_read_var
  !-----------------------------------------------------------------
  ! clean the memory
  SUBROUTINE ft_clean_var
    USE field
    INTEGER :: ios
    
    CALL clean_after_read_solution
    IF (ASSOCIATED(scl)) DEALLOCATE (scl, STAT=ios);           CALL test_alloc (ios)
    IF (ALLOCATED(indx_DB)) DEALLOCATE (indx_DB, STAT=ios);    CALL test_alloc (ios)
    IF (ALLOCATED(u)) DEALLOCATE (u, STAT=ios);                CALL test_alloc (ios)

    IF (ALLOCATED(PSI)) DEALLOCATE (PSI, STAT=ios);          CALL test_alloc (ios)
    IF (ALLOCATED(PHI)) DEALLOCATE (PHI, STAT=ios);          CALL test_alloc (ios)

  END SUBROUTINE ft_clean_var

  
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PRIVATE
  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! return FT of wavelet function of level 1
  ! k - is the real K vector, k \in [1:N]
  FUNCTION get_phi ( k )
    COMPLEX :: get_phi
    INTEGER, DIMENSION(1:dim), INTENT(IN) :: k
    !INTEGER :: i, c(1:dim)
    
    get_phi = PRODUCT ( PHI(1,k) )

  END FUNCTION get_phi
  !-----------------------------------------------------------------
  ! return FFT of wavelet function of given level and type
  ! k - is the real K vector, k \in [1:N]
  ! j - is wavelet level
  ! type - is wavelet type
  FUNCTION get_psi ( k, j, type )
    COMPLEX :: get_psi
    INTEGER, INTENT(IN) :: j, type
    INTEGER, DIMENSION(1:dim), INTENT(IN) :: k
    INTEGER :: i
    COMPLEX :: f(1:dim)
    
    DO i=1,dim
       f(i) = IBITS( type, dim-i, 1 ) * PSI( j,k(i) ) + &
            (1-IBITS( type, dim-i, 1 )) * PHI( j-1,k(i) )
    END DO
    get_psi = PRODUCT ( f )

  END FUNCTION get_psi
  !-----------------------------------------------------------------
  ! return wavelet function itself
  FUNCTION get_f3 ( k, x, j, type )
    REAL :: get_f3
    INTEGER, INTENT(IN) :: j, type
    INTEGER, DIMENSION(1:dim), INTENT(IN) :: k,x
    INTEGER :: i, c(1:dim)
    REAL :: f(1:dim)

    c = nxyz - MOD( ABS(k-x) + 2*nxyz, nxyz)
    IF (type.EQ.0) THEN                     ! level 1
       get_f3 = PRODUCT ( PHI(1,c) )
    ELSE                                    ! level > 1
       DO i=1,dim
          f(i) = IBITS( type, dim-i, 1 ) * PSI( j,c(i) ) + &
               (1-IBITS( type, dim-i, 1 )) * PHI( j-1,c(i) )
       END DO
       get_f3 = PRODUCT ( f ) 
    END IF

  END FUNCTION get_f3
  !-----------------------------------------------------------------
  ! transform 1d into 3d coordinate
  ! similar to weights from wavelet_3d_wrk.f90
  SUBROUTINE ixyz2indx_init
    INTEGER :: i

    i_p(0) = 1
    DO i=1,dim
       i_p(i) = i_p(i-1)*(1+nxyz(i))
    END DO
!!$    ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
!!$    ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
    
  END SUBROUTINE ixyz2indx_init
  !-----------------------------------------------------------------
  ! compute wavelet functions
  ! through 1D inv wlt transform
  SUBROUTINE set_table_aux
    USE wlt_xxx
    REAL(pr), ALLOCATABLE :: x(:)
    REAL (pr), DIMENSION (:,:,:,:,:,:), ALLOCATABLE :: wgh_updt, wgh_prdct
    INTEGER, DIMENSION (:,:,:,:), ALLOCATABLE :: lvxyz_odd,lvxyz_even
    INTEGER, DIMENSION (:,:,:,:,:), ALLOCATABLE :: nlvxyz_odd,nlvxyz_even
    INTEGER :: N, M, i_coef, wlt_fmly, trnsf_type, jd, j_in, j_out, j
    INTEGER , DIMENSION(6)::  ibch
    LOGICAL, DIMENSION (:), ALLOCATABLE :: i_c
    INTEGER :: idim, JJ, IDIM_, ios, D, ix, ix_even, ix_odd, ix_l, ix_h, ixpm
    INTEGER :: NXUZ_(1:MAXDIM), MXUZ_(1:MAXDIM), DIM_, NWLT_

    i_coef = -1
    IDIM_ = MAXLOC(nxyz(1:dim),1)
    N = nxyz( IDIM_ )
    M = mxyz( IDIM_ )

    ! save globals
    DIM_ = dim
    NXUZ_(1:dim) = nxyz(1:dim)
    MXUZ_(1:dim) = mxyz(1:dim)
    NWLT_ = nwlt
    
    ALLOCATE( PSI(2:j_lev,1:N), PHI(1:j_lev,1:N), x(0:N), STAT=ios )
    CALL test_alloc (ios, 'PSI,PHI,x in set_table_aux')
    PSI = (0.0D0, 0.0D0)
    PHI = (0.0D0, 0.0D0)
    x = 0.0_pr

    ALLOCATE( wgh_updt(-2*MAXVAL(n_updt):2*MAXVAL(n_updt),0:MAXVAL(nxyz),j_lev-1,0:n_wlt_fmly,0:n_trnsf_type,1:3), STAT=ios )
    CALL test_alloc (ios, 'wgh_updt in set_table_aux')
    ALLOCATE( wgh_prdct(-2*MAXVAL(n_prdct):2*MAXVAL(n_prdct),0:MAXVAL(nxyz),j_lev-1,0:n_wlt_fmly,0:n_trnsf_type,1:3), STAT=ios )
    CALL test_alloc (ios, 'wgh_prdct in set_table_aux')
    wgh_updt  = 0.0_pr 
    wgh_prdct = 0.0_pr

    ! prepare globals for 1D wavelet transform
    nxyz(1:dim) = 1; nxyz(1) = N
    mxyz(1:dim) = 1; mxyz(1) = M
    prd(1:dim) = 1
    jd = 0
    dim = 1
    nwlt = N-1
    j_in = j_lev        !  Forward transform is done from level j_in to  1
    j_out = j_lev       !  Inverse transform is done from level  1 to  j_out

    ALLOCATE( i_c(0:N) )
    i_c = .TRUE.
    ALLOCATE( lvxyz_odd(0:j_lev,1:3,0:n_wlt_fmly,0:n_trnsf_type),       lvxyz_even(0:j_lev,1:3,0:n_wlt_fmly,0:n_trnsf_type) )
    ALLOCATE( nlvxyz_odd(1:5,1:3,1:2*nwlt,0:n_wlt_fmly,0:n_trnsf_type),nlvxyz_even(1:5,1:3,1:2*nwlt,0:n_wlt_fmly,0:n_trnsf_type))

    DO trnsf_type = 0,n_trnsf_type
       DO wlt_fmly = 0, n_wlt_fmly
          ibch = 0
          IF(trnsf_type == 1) ibch = ibc
          idim = 1
          DO j = 1, j_lev-1
             DO ix = 1, mxyz(idim)*2**(j-1)
                ix_odd = (2*ix-1)*2**(j_lev-1-j)
                ix_l   = -MIN(ix-ibch(2*idim-1),n_prdct(wlt_fmly))
                ix_h   = ix_l+2*n_prdct(wlt_fmly)-1
                ix_h   = MIN(ix_h,mxyz(idim)*2**(j-1)-ix-ibch(2*idim))
                ix_l   = ix_h-2*n_prdct(wlt_fmly)+1
                ix_l = (1-prd(idim))*MAX(ix_l,-ix+ibch(2*idim-1)) + prd(idim)*(-n_prdct(wlt_fmly))
                ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix-ibch(2*idim)) + prd(idim)*(n_prdct(wlt_fmly) - 1)
                DO ixpm = ix_l, ix_h
                   wgh_prdct(ixpm,ix_odd,j,wlt_fmly,trnsf_type,idim)= &
                        wgh (ixpm, ix_odd, ix_l, ix_h, 2**(j_lev-1-j), prd(idim), nxyz(idim), xx(0:nxyz(idim),idim))
                END DO
             END DO
             DO ix = ibch(2*idim-1), mxyz(idim)*2**(j-1)-prd(idim) - ibch(2*idim)
                ix_even = ix*2**(j_lev-j)
                ix_l = - MIN (ix, n_updt(wlt_fmly))
                ix_h = ix_l + 2*n_updt(wlt_fmly) - 1
                ix_h = MIN (ix_h, mxyz(idim)*2**(j-1)-ix-1)
                ix_l = ix_h - 2*n_updt(wlt_fmly) + 1
                ix_l = (1-prd(idim))*MAX(ix_l,-ix) + prd(idim)*(-n_updt(wlt_fmly))
                ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix-1) + prd(idim)*(n_updt(wlt_fmly) - 1)
                DO ixpm = ix_l, ix_h
                   wgh_updt(ixpm,ix_even,j,wlt_fmly,trnsf_type,idim) = &
                        wgh (ixpm, ix_even, ix_l, ix_h, 2**(j_lev-1-j), prd(idim), nxyz(idim), xx(0:nxyz(idim),idim))
                END DO
             END DO
          END DO
       END DO
    END DO
    
    DO trnsf_type = 0,n_trnsf_type
       DO wlt_fmly = 0, n_wlt_fmly   
          CALL accel_size_xxx( lvxyz_odd(:,:,wlt_fmly,trnsf_type),lvxyz_even(:,:,wlt_fmly,trnsf_type), &
               nxyz,mxyz,n_prdct,n_updt,prd,trnsf_type,ibc,j_lev,i_c,jd,dim )
          CALL accel_indices_xxx( lvxyz_odd(:,:,wlt_fmly,trnsf_type),lvxyz_even(:,:,wlt_fmly,trnsf_type), &
               nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type),nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
               nxyz,mxyz,n_prdct(wlt_fmly),n_updt(wlt_fmly),&
               n_assym_prdct(wlt_fmly,trnsf_type),n_assym_updt(wlt_fmly,trnsf_type), &
               n_assym_prdct_bnd(wlt_fmly,trnsf_type),n_assym_updt_bnd(wlt_fmly,trnsf_type), &
               prd,trnsf_type,ibc,j_lev,i_c,jd,dim )
       END DO
    END DO


    wlt_fmly = 1        ! 1 - HIGH_ORDER
    trnsf_type = 0
    
    DO JJ=1,j_lev                           ! compute phi of the level JJ
       x = 0.0_pr
       x( N-2**(j_lev-JJ) ) = 1.0_pr
       
       DO j=1,j_lev-1
          D = 2**(j_lev-j-1)
          DO ix = 1,M*2**(j-1)
             ix_odd = (2*ix-1)*D
             DO ixpm = -2*MAXVAL(n_prdct), 2*MAXVAL(n_prdct)
                ix_even = 2*ix*D + 2*D*ixpm
                ix_even = MOD( ix_even-1+N*MAXVAL(n_prdct), N ) + 1
                x(ix_odd) = x(ix_odd) + x(ix_even) * wgh_updt(ixpm,0,1,1,1,1)
             END DO
          END DO
       END DO
       
       ix = 2**(j_lev-JJ)
       PHI( JJ,1:ix ) = x( N-ix+1:N )
       PHI( JJ,ix+1:N ) = x( 1:N-ix )
    END DO
    
    
    DO JJ=2,j_lev                           ! compute psi of the level JJ
       x = 0.0_pr;
       x( N-2**(j_lev-JJ) ) = 1.0_pr
       
       IF (i_coef == 1) THEN ! direct transform
          DO j = 1, j_lev-1
             call c_wlt_trns_aux_xxx( N, dim , j, j_in, nxyz, &
                  lvxyz_odd(:,:,wlt_fmly,trnsf_type), nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type), &
                  lvxyz_even(:,:,wlt_fmly,trnsf_type), nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
                  n_prdct(wlt_fmly), n_updt(wlt_fmly), wgh_prdct, wgh_updt, wlt_fmly, trnsf_type, x ,jd, prd, i_coef )
          END DO
       ELSE                  ! inverse transform
          DO j = 1, j_out-1
             call c_wlt_trns_aux_xxx( N, 1 , j, j_out, &
                  nxyz,lvxyz_odd(:,:,wlt_fmly,trnsf_type), nlvxyz_odd(:,:,:,wlt_fmly,trnsf_type), &
                  lvxyz_even(:,:,wlt_fmly,trnsf_type), nlvxyz_even(:,:,:,wlt_fmly,trnsf_type), &
                  n_prdct(wlt_fmly), n_updt(wlt_fmly), wgh_prdct, wgh_updt, wlt_fmly, trnsf_type, x ,jd, prd, i_coef )
          END DO
       END IF

       ix = 2**(j_lev-JJ)-1
       PSI( JJ,1:ix ) = x( N-ix:N-1 )
       PSI( JJ,ix+1:N ) = x( 0:N-ix-1 )
    END DO
    
    DEALLOCATE ( x, wgh_prdct, wgh_updt, lvxyz_odd, lvxyz_even, nlvxyz_odd, nlvxyz_even, i_c, &
         STAT=ios )
    CALL test_alloc (ios, 'deallocating in set_table_aux_1')
    
    ! restore globals
    dim = DIM_
    nxyz(1:dim) = NXUZ_(1:dim)
    mxyz(1:dim) = MXUZ_(1:dim)
    nwlt = NWLT_

    IF (VERB_1.EQ.1) THEN
       OPEN (99,FILE='phi.dat', STATUS='UNKNOWN')
       OPEN (88,FILE='psi.dat', STATUS='UNKNOWN')
       WRITE (99,'("#",A7,1(1X,A18))') 'i','phi(lev=...)'
       WRITE (88,'("#",A7,1(1X,A18))') 'i','psi(lev=...)'
       WRITE (99,'(I8,100(1X,E18.8))') 0, Real(PHI( 1:j_lev,N ))
       WRITE (88,'(I8,100(1X,E18.8))') 0, 0.0, Real(PSI( 2:j_lev,N ))
       DO ix=1,N
          WRITE (99,'(I8,100(1X,E18.8))') ix, Real(PHI( 1:j_lev,ix ))
          WRITE (88,'(I8,100(1X,E18.8))') ix, 0.0, Real(PSI( 2:j_lev,ix ))
       END DO
       CLOSE (99)
       CLOSE (88)
       CALL SYSTEM('xmgr -free -noask -nxy phi.dat&')
       CALL SYSTEM('xmgr -free -noask -nxy psi.dat&')
!!$       PRINT *,'set_table_aux'; STOP
    END IF

  END SUBROUTINE set_table_aux
  !-----------------------------------------------------------------
  ! tabulate wavelets
  SUBROUTINE set_table
    INTEGER :: ios, i, j, N
    COMPLEX, DIMENSION (:), ALLOCATABLE :: w, x
    
    N = MAXVAL(nxyz(1:dim))    
    ALLOCATE( w(N), x(N), STAT=ios )
    CALL test_alloc (ios, 'w and x in set_table')
    
    ! compute wavelet functions
    CALL set_table_aux
    
    ! make FFT of wavelet functions
    DO j=2,j_lev
       x = PSI(j,1:N)
       CALL FFT ( x, N, w );
       x = x/N
       PSI(j,1:N) = x
    END DO
    DO j=1,j_lev
       x = PHI(j,1:N)
       CALL FFT ( x, N, w );
       x = x/N
       PHI(j,1:N) = x
    END DO
    
    DEALLOCATE ( w, x, STAT=ios )
    CALL test_alloc (ios, 'deallocating in set_table')
    
    IF (VERB_2.EQ.1) THEN
       OPEN (99,FILE='fft_of_phi.dat', STATUS='UNKNOWN')
       OPEN (88,FILE='fft_of_psi.dat', STATUS='UNKNOWN')
       WRITE (99,'("#",A7,200(1X,A18))') 'i', '|fft(PHI) lev=...|'
       WRITE (88,'("#",A7,200(1X,A18))') 'i', '|fft(PSI) lev=...|'
       DO i=1,N,1
          WRITE (99,'(I8,200(1X,E18.8))') i, ABS(PHI(1:j_lev,i))
          WRITE (88,'(I8,200(1X,E18.8))') i, 0.0, ABS(PSI(2:j_lev,i))
       END DO
       CLOSE (99)
       CLOSE (88)
       CALL SYSTEM('xmgr -free -noask -nxy fft_of_phi.dat&')
       CALL SYSTEM('xmgr -free -noask -nxy fft_of_psi.dat&')
!!$       PRINT *,'set_table'; STOP
    END IF

  END SUBROUTINE set_table
  !-----------------------------------------------------------------
  ! clean what should have been cleaned in read_solution
  SUBROUTINE clean_after_read_solution
    USE pde
    INTEGER :: ios
    
    DEALLOCATE(u_variable_names, STAT=ios);    CALL test_alloc (ios, 'u_variable_names')
    DEALLOCATE(scl_global, STAT=ios);          CALL test_alloc (ios, 'scl_global')
    DEALLOCATE(n_var_wlt_fmly, STAT=ios);      CALL test_alloc (ios, 'n_var_wlt_fmly')
    DEALLOCATE(xx, STAT=ios);                  CALL test_alloc (ios, 'xx')
    ! header2 - internal to read_solution()
    ! indx_DB (1:j_mx,0:2**dim-1,0:3**dim-1,1:j_mx)
    ! u (1:nwlt,n_var)
    ! scl (1:n_var)
    
  END SUBROUTINE clean_after_read_solution
  !-----------------------------------------------------------------
  ! check internal parameter MAXDIM
  SUBROUTINE check_dimension (dim)
    INTEGER, INTENT(IN) :: dim

    IF (dim.GT.MAXDIM) THEN
       PRINT *, 'Internal error in MODULE FT_AUX, ft_aux.f90'
       PRINT *, 'Problem has dimension:', dim
       PRINT *, 'Please increase MAXDIM parameter and recompile'
       STOP
    END IF

  END SUBROUTINE check_dimension
  !-----------------------------------------------------------------
  ! test (de)allocation status
  SUBROUTINE test_alloc(ios,s)
    INTEGER, INTENT(IN) :: ios
    CHARACTER*(*), INTENT(IN), OPTIONAL :: s

    IF (ios.NE.0) THEN
       WRITE (*,'("Error: (de)allocating ",A)') s
       STOP
    END IF

  END SUBROUTINE test_alloc
  !-----------------------------------------------------------------
  ! DEBUG
  !-----------------------------------------------------------------
  SUBROUTINE print_solution
    USE pde
    USE field
    INTEGER :: ie_cur                                     ! current number of variable
    INTEGER :: j, wlt_type, face_type, j_df, kk, ios
    INTEGER :: xyz(1:MAXDIM), ii, iwlt, i
    REAL, ALLOCATABLE :: data(:,:)
    
    WRITE (*,*) 'nxyz=', nxyz, 'mxyz=', mxyz, 'nwlt=', nwlt, 'j_lev=',j_lev, &
         'dim=',dim
    ie_cur = 1
    PRINT *,' FFT for variable #', ie_cur
    
    ALLOCATE (data(1:nxyz(1),1:nxyz(2)))
    data  = 0.0

    DO j = 1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO kk = 1, indx_DB(j_df,wlt_type,face_type,j)%length            ! sweep through all wavelets
                   
                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%ixyz           ! 1D coordinate
                   iwlt = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%i            ! wavelet number
                   xyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) + 1      ! 3D coordinate
                   !print *, wlt_type, 'xyz=',xyz(1:dim), 'u=',u(iwlt,ie_cur)
                   data(xyz(1),xyz(2)) = u(iwlt,ie_cur)
                END DO
             END DO
          END DO
       END DO
    END DO

    ! print data field
    OPEN (99,FILE='field_out.dat', STATUS='UNKNOWN')
    DO i=1,nxyz(1)
       DO j=1,nxyz(2)
          WRITE (99, *) i, j, data(i,j)
       END DO
    END DO
    CLOSE (99)
    
    ! print FFT of the data field
    CALL fft2D(data,nxyz(1),nxyz(2))
    DEALLOCATE (data)
    PRINT *, 'print_solution'; STOP

  END SUBROUTINE print_solution
  !-----------------------------------------------------------------
  SUBROUTINE fft2D (data,n1,n2)
    INTEGER, INTENT(IN) :: n1, n2
    REAL, INTENT(IN) :: data(n1,n2)
    COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: cdata
    INTEGER :: i, j
    COMPLEX, DIMENSION (:), ALLOCATABLE :: WORK, tmp

    ! transform real data into complex aray
    ALLOCATE (cdata(n1,n2))
    cdata = (0.0,0.0)
    cdata = data
    
    ALLOCATE ( WORK(MAX(n1,n2)), tmp(MAX(n1,n2)) )

    ! x pass
    DO i=1,n2
       tmp (1:n1) = cdata(1:n1,i)
       WORK = 0.0
       CALL FFT ( tmp, n1, WORK )
       cdata(1:n1,i) = tmp (1:n1) / n1
    END DO
    ! y pass
    DO i=1,n1
       tmp (1:n2) = cdata(i,1:n2)
       WORK = 0.0
       CALL FFT ( tmp, n2, WORK )
       cdata(i,1:n2) = tmp (1:n2) / n2
    END DO

    ! write data
    OPEN (99,FILE='fft_out.dat', STATUS='UNKNOWN')
    DO i=1,nxyz(1)
       DO j=1,nxyz(2)
          WRITE (99, *) i, j, ABS(cdata(i,j))
       END DO
    END DO
    CLOSE (99)

    DEALLOCATE ( cdata, WORK, tmp )

  END SUBROUTINE fft2D
  !-----------------------------------------------------------------
END MODULE ft_aux
