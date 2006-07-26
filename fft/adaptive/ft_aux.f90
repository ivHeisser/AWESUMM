! Fourier spectrum in wavelet space
! by Alexei Vezolainen
! June 2006
MODULE ft_aux
  USE precision
  USE io_3D
  IMPLICIT NONE
  
  PUBLIC :: ft_read_var, ft_compute, ft_clean_var, &  ! general user functions for standalone version
       init_fft, print_spectra2, ft_clean_var_2, &    ! special user functions for turbulent statistics module
       compute_1d_spectrum
  
  PRIVATE :: clean_after_read_solution, set_table, set_table_aux, &  ! private functions
       check_dimension, test_alloc, &
       ixyz2indx_init,  &
       get_phi, get_psi, &
       print_solution, get_f3, set_k, total_k
  
  INTEGER, PARAMETER, PRIVATE :: MAXDIM = 4                       ! maximum dimension
  INTEGER, PARAMETER, PRIVATE :: VERB_1 = 0                        ! run xmgr phi/psi
  INTEGER, PARAMETER, PRIVATE :: VERB_2 = 0                        ! run xmgr FFT of phi/psi
  
  REAL (pr), DIMENSION (:), POINTER, PRIVATE :: scl               ! scl(1:n_var)
  COMPLEX, DIMENSION (:,:), ALLOCATABLE, PRIVATE :: PSI, PHI      ! tabulated wavelet functions
  INTEGER, PRIVATE :: i_p(0:MAXDIM)                               ! coordinate transformation array
  REAL(pr), ALLOCATABLE, PRIVATE :: fsq(:)                        ! k^2 linear array

CONTAINS





  !------------------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! to be called from TURB_STATS
  ! to compute 1D spectrum
  ! e1_sum <--> e11(1) + e12(1) + e13(1) of non-adaptive version
  !
  SUBROUTINE compute_1d_spectrum( percent_of_points_to_use_1d, min_points_1d, max_points_1d, e1_sum )
    REAL(pr), INTENT(IN) :: percent_of_points_to_use_1d
    INTEGER, INTENT(IN) :: min_points_1d, max_points_1d
    REAL(pr), INTENT(OUT) :: e1_sum
    INTEGER :: ie_arr(1:dim), ii, knum(1:dim), i, np, sknum, mark_limit, rndi_index, &
         k_index, i1,i2,i3, cur_dim, xyz(1:dim), rnp(1:dim), N(1:dim)
    INTEGER, ALLOCATABLE :: kav(:,:), rndi(:), rndi_sorted(:)
    COMPLEX, ALLOCATABLE :: res(:,:)
    REAL(pr), ALLOCATABLE :: rnd(:)
    REAL(pr) :: e1(1:3), mult              !   <--> e11(1), etc
    
    N(1) = nxyz(1)/2+1                     ! (half space) for compilance with the
    N(2:dim) = nxyz(2:dim)                 ! previous non-adaptive version
    knum(1:dim) = PRODUCT( N(1:dim) )
    DO i=1,dim
       ie_arr(i) = i                       ! FT for all variables
       knum(i) = knum(i) / N(i)            ! maximum number of points on face
    END DO
    sknum = SUM( knum(1:dim) )
    
    ! compute number of points to use
    np = INT( sknum*percent_of_points_to_use_1d/100.0_pr )
    np = MIN( MAX( min_points_1d, np ), max_points_1d )
    np = MIN( np, sknum )
    ALLOCATE( kav(1:dim,1:np), res(1:dim,1:np) )
    
    ! randomly distribute points on faces
    !CALL RANDOM_SEED
    ALLOCATE ( rnd(sknum), rndi(sknum), rndi_sorted(sknum) )
    CALL RANDOM_NUMBER( rnd )                       ! rnd \in [0..1]
    rndi = INT( rnd*sknum )                         ! rndi \in [0..knum]
    rndi_sorted = rndi
    CALL IVEC_SORT_HEAP_A( sknum,rndi_sorted )
    mark_limit = rndi_sorted( np )                  ! mark all below the limit
    rndi_index = 1                                  ! current index in rndi(:)
    k_index = 1                                     ! current index in k(1:dim,:)
    rnp(1:dim) = 0
    c0: DO
       xyz(1) = 1                            ! X-face
       DO i2=1,N(2)
          xyz(2) = i2
          DO i3=1,N(3)
             xyz(3) = i3
             IF(rndi(rndi_index).LE.mark_limit) THEN             ! randomly mark
                kav(1:dim,k_index) = xyz(1:dim)                  ! that point
                k_index = k_index + 1
                rnp(1) = rnp(1) + 1
             END IF
             rndi_index = rndi_index + 1
             IF (k_index.GT.np) EXIT c0                          ! k() array has been filled, end
             IF (rndi_index.GT.sknum) rndi_index = 1              ! reset random array marker, continue
          END DO
       END DO
       xyz(2) = 1                            ! Y-face
       DO i1=1,N(1)
          xyz(1) = i1
          DO i3=1,N(3)
             xyz(3) = i3
             IF(rndi(rndi_index).LE.mark_limit) THEN             ! randomly mark
                kav(1:dim,k_index) = xyz(1:dim)                  ! that point
                k_index = k_index + 1
                rnp(2) = rnp(2) + 1
             END IF
             rndi_index = rndi_index + 1
             IF (k_index.GT.np) EXIT c0                          ! k() array has been filled, end
             IF (rndi_index.GT.sknum) rndi_index = 1              ! reset random array marker, continue
          END DO
       END DO
       xyz(3) = 1                            ! Z-face
       DO i1=1,N(1)
          xyz(1) = i1
          DO i2=1,N(2)
             xyz(2) = i2
             IF(rndi(rndi_index).LE.mark_limit) THEN             ! randomly mark
                kav(1:dim,k_index) = xyz(1:dim)                  ! that point
                k_index = k_index + 1
                rnp(3) = rnp(3) + 1
             END IF
             rndi_index = rndi_index + 1
             IF (k_index.GT.np) EXIT c0                          ! k() array has been filled, end
             IF (rndi_index.GT.sknum) rndi_index = 1              ! reset random array marker, continue
          END DO
       END DO
    END DO c0
    DEALLOCATE (rnd, rndi, rndi_sorted)

    ! compute Fourier transform
    CALL ft_compute( res, kav, np, ie_arr, dim )

    ! --------------------------------------------------------------
    ! set k=N/2 values to zero according to the non-adaptive version
    ! and compute averages
    ! --------------------------------------------------------------
    e1(1:3) = 0.0_pr
    DO i = 1, rnp(1)
       IF ( (kav(2,i).EQ.nxyz(2)/2+1).OR.(kav(3,i).EQ.nxyz(3)/2+1) ) res(1:dim,i) = 0.0_pr
       e1(1) = e1(1) + SUM( ABS( res(1:dim,i) )**2 )
    END DO
    DO i = rnp(1)+1, rnp(1)+rnp(2)
       IF ( (kav(1,i).EQ.nxyz(1)/2+1).OR.(kav(3,i).EQ.nxyz(3)/2+1) )  res(1:dim,i) = 0.0_pr
       mult = 2.0_pr
       IF ( kav(1,i).EQ.1 ) mult = 1.0_pr
       e1(2) = e1(2) + mult*SUM( ABS( res(1:dim,i) )**2 )
    END DO
    DO i = rnp(1)+rnp(2)+1, np
       IF ( (kav(1,i).EQ.nxyz(1)/2+1).OR.(kav(2,i).EQ.nxyz(2)/2+1) )  res(1:dim,i) = 0.0_pr
       mult = 2.0_pr
       IF ( kav(1,i).EQ.1 ) mult = 1.0_pr
       e1(3) = e1(3) + mult*SUM( ABS( res(1:dim,i) )**2 )
    END DO
    e1(1:3) = e1(1:3) * knum(1:3)/(1.0_pr*rnp(1:3))
    e1_sum = SUM( e1(1:3) )
    DEALLOCATE ( kav, res )
!!$    PRINT *, 'e1=',e1(1:3),'e1_sum=',e1_sum
    
  END SUBROUTINE compute_1d_spectrum
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! DEBUG version
  !   assume non-adaptive arrays K(1:DIM, 1:K_SIZE) and RES(1:DIM, 1:K_SIZE),
  !   where K_SIZE = PRODUCT( NXYZ(1:DIM) )
  !   prints spectra into the file "afilename.dat"
  ! TESTS the correctness of a)FT  b)shell averaging
  !
  SUBROUTINE print_spectra ( afilename, the_tke, the_tdiss, k, res, k_size )
    CHARACTER (LEN=*) , INTENT(IN)    :: afilename
    REAL(pr), INTENT(INOUT) :: the_tke,the_tdiss
    INTEGER, INTENT(IN) :: k_size, k(1:dim, 1:k_size)
    COMPLEX, INTENT(IN) :: res(1:dim, 1:k_size)
    REAL(pr), ALLOCATABLE ::  enrg(:), diss(:)
    REAL(pr) :: e, k2
    INTEGER :: spectrafile, ii, i, j, ios, N, points_per_bin, mppb
    INTEGER :: i1, i2, i3, delta, r, np, xyz(1:dim)
    INTEGER :: mult                                                 ! factor to comply with previous non-adaptive spectra
    INTEGER, ALLOCATABLE :: knum(:), klim(:,:)
    INTEGER :: i_pe(0:dim)                                          ! local analog of I_P()
    
    N = MINVAL( nxyz(1:dim) ) / 2             ! maximum K-vector's value
    
    ALLOCATE( enrg(N), diss(N), knum(N), klim(N,1:2) )
    
    delta = 1
    klim(1,1) = 0;
    klim(1,2) = delta
    DO j=2,N
       klim(j,1) = klim(j-1,2)                  ! lower limit of the shell
       klim(j,2) = klim(j,1) + delta            ! upper limit of the shell
    END DO
    klim(N,2) = N
    
!!$    PRINT *, 'j, klim(j,1), klim(j,2)'
!!$    DO j=1,N
!!$       PRINT *, j, klim(j,1), klim(j,2)
!!$    END DO
!!$    PRINT *, 'fsq', fsq
    
    
    i_pe(0) = 1
    DO i=1,dim
       i_pe(i) = i_pe(i-1)*(nxyz(i))                              ! xyz \in [0..N-1]
    END DO
    
    enrg = 0.0_pr
    diss = 0.0_pr
    knum = 0                                    ! number of points inside the shell
    DO ii = 1,k_size
       xyz(1:dim) = INT(MOD(ii-1,i_pe(1:dim))/i_pe(0:dim-1)) + 1       ! xyz \in [1..N]
       r = INT( SQRT( SUM(fsq(xyz(1:dim))) ) )
       
       !PRINT *, xyz, INT(fsq(xyz(1:dim)))  !, SUM(fsq(xyz(1:dim)))
       
       IF ((r.GT.0).AND.(r.LE.N).AND.(MAXVAL(xyz).LE.N)) THEN

          ! ---- factor to comply with previous non-adaptive spectra: k=(4,0,0) -> mult=1
          mult = 2**( 2 - COUNT(xyz(1:dim).EQ.1) ) !                  k=(4,1,0) -> mult=2
          ! ----                                                      k=(4,1,2) -> mult=4

          e = mult * SUM( Real(res(1:dim,ii))**2 + Aimag(res(1:dim,ii))**2 )
          k2 = SUM( fsq(xyz(1:dim)) )
          knum(r) = knum(r) + 1
          enrg(r) = enrg(r) + e
          diss(r) = diss(r) + k2 * e
!!$          IF (e.gt.1e-5) &
!!$               PRINT *,'e=',e,res(:,ii), 'xyz=',xyz, 'r=',r, 'fsq=',fsq(xyz(1:dim))
!!$          IF (r.EQ.8) THEN
!!$             WRITE (*, '("xyz8=",3(I3),", fsq=",3(I3),", e=",E12.5,", mult=",I2,", res=",10(E12.5))') &
!!$                  xyz, INT(fsq(xyz)), e, mult, res(1,ii)
!!$             PRINT *, 'k2=', k2
!!$          END IF
       END IF
    END DO
    PRINT *, knum, '=', SUM(knum), 'N^3=', N**3
    
    the_tke   = SUM(enrg)
    the_tdiss = SUM(diss)
    
    spectrafile = 100
    OPEN(FILE='afilename.dat',UNIT=spectrafile)
    WRITE (spectrafile,*) '#% wave_number engr1 diss1 '
    WRITE (*,*) '#% wave_number engr1 diss1 '
    DO j=1,N
       WRITE (spectrafile,*)  j, ' ', enrg(j), ' ', diss(j)
       WRITE (*,*)  j, ' ', enrg(j), ' ', diss(j)
    END DO
    CLOSE(spectrafile)
    
    DEALLOCATE( enrg, diss, knum, klim )
    
    PRINT *, 'print_spectra'; STOP
    
  END SUBROUTINE print_spectra
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  ! adaptive version of PRINT_SPECTRA2 from SPECTRA_MODULE (fft/spectra.f90)
  SUBROUTINE print_spectra2 ( afilename, the_tke, the_tdiss, number_of_bins, &
       percent_of_points_per_bin_to_use, min_points_per_bin, max_points_per_bin  )
    CHARACTER (LEN=*) , INTENT(IN)    :: afilename
    INTEGER, INTENT(IN) :: number_of_bins, min_points_per_bin, max_points_per_bin
    REAL(pr), INTENT(IN) :: percent_of_points_per_bin_to_use
    REAL(pr), INTENT(INOUT) :: the_tke, the_tdiss
    REAL(pr), ALLOCATABLE ::  enrg(:), diss(:)
    INTEGER :: spectrafile, j, ios, N, points_per_bin, mppb
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: k          ! K-vector
    COMPLEX, DIMENSION(:,:), ALLOCATABLE :: res        ! FT result for the given K-vector
    INTEGER :: ie(1:MAXDIM)                            ! variable numbers
    REAL(pr) :: appb                                   ! actual percent of points per bin
    INTEGER :: i, delta, r, np, ii, xyz(1:dim)
    INTEGER, ALLOCATABLE :: knum(:), klim(:,:)         ! number of points in a bin, bin limits
    INTEGER :: anob                                    ! actual number of bins
    INTEGER :: i_pe(0:dim)                             ! local analog of I_P()
    
    N = MINVAL( nxyz(1:dim) ) / 2               ! maximum K-vector's value
    
    DO j=1,dim                                  ! FT for the first three variables
       ie(j) = j
    END DO
    
    delta = MAX( 1,N/number_of_bins )           ! radial size of a K-shell
    anob = N/delta                              ! actual number of bins to use
    
    ALLOCATE( enrg(anob), diss(anob), knum(anob), klim(anob,1:2), STAT=ios )
    CALL test_alloc (ios,'print_spectra2: alloc enrg, diss, knum, klim')    

    klim(1,1) = 0
    klim(1,2) = delta
    DO j=2,anob                                 ! set shell limits:  LO < x <= HI
       klim(j,1) = klim(j-1,2)                  ! LO: lower limit of the shell
       klim(j,2) = klim(j,1) + delta            ! HI: upper limit of the shell
    END DO
    klim(anob,2) = N

    i_pe(0) = 1                                                  ! initialize coordinate transform
    DO i=1,dim
       i_pe(i) = i_pe(i-1)*(nxyz(i))                             ! xyz \in [0..N-1]
    END DO

!!$    PRINT *,'fsq=',INT(fsq)

    knum = 0                                    ! count number of points inside each shell
    DO ii=1,PRODUCT( nxyz(1:dim) )
       xyz(1:dim) = INT(MOD(ii-1,i_pe(1:dim))/i_pe(0:dim-1)) + 1     ! xyz \in [1..N]
       r = INT( SQRT( SUM(fsq(xyz(1:dim))) ) )
       
       IF ((r.GT.0).AND.(r.LE.N).AND.(xyz(1).LE.N+1)) THEN
          
          np = (r-1) / delta + 1                                     ! point belongs to bin NP
          knum(np) = knum(np) + 1
          
!!$          IF ( (.NOT.(r.GT.klim(np,1))) .OR. (.NOT.(r.LE.klim(np,2))) ) THEN
!!$             PRINT *, 'ERROR 1 in print_spectra2', r, klim(np,:), np
!!$             STOP
!!$          END IF
       END IF
    END DO


    ! compute maximum number of points per bin
    np = INT( MAXVAL(knum(:))*percent_of_points_per_bin_to_use/100.0_pr )
    np = MIN( MAX( min_points_per_bin, np ), max_points_per_bin )
    np = MIN( np, MAXVAL(knum(:)) )

    ALLOCATE( k(1:dim,1:np), res(1:dim,1:np), STAT=ios )
    CALL test_alloc (ios,'print_spectra2: alloc k, res')
    

!!$    PRINT *, 'j, klim(j,1), klim(j,2), knum(j) ', 'actual number of bins=',anob, 'delta=',delta
!!$    DO j=1,anob
!!$       PRINT *, j, klim(j,1), klim(j,2), knum(j)
!!$    END DO
!!$    PRINT *, 'fsq', fsq
!!$    PRINT *, 'SUM(knum)=',  SUM(knum), 'SIZE=', np, 'max_points_per_bin=',max_points_per_bin
!!$    !STOP

    
    !OPEN(77, FILE='res.data.det32', STATUS='UNKNOWN', FORM='UNFORMATTED')
    
    ! compute spectrum
    DO j=1,anob
       np = INT( knum(j)*percent_of_points_per_bin_to_use/100.0_pr )   ! number of k-vectors to initialize inside the shell
       np = MIN( MAX( min_points_per_bin, np ), max_points_per_bin )   !  np \in [min..max]
       np = MIN( np, knum(j) )                                         !  np < knum
       appb = np/( 1.0_pr*knum(j) )                                    ! actual percent of points per bin

       WRITE (*,'("bin=",I2,", number of points is ",I5," of ",I5,", which is ",I3," %")' ) &
            j, np, knum(j), INT(appb*100)
       
       !CALL set_k ( k, np, klim(j,1), klim(j,2), N )                ! assign np k-points to the given shell, non-unique
       CALL set_ku ( k, np, klim(j,1), klim(j,2), N, knum(j) )       !  ... unique assignment
       
       CALL ft_compute( res, k, np, ie, dim )                        ! compute FT for the given k-points

       DO ii=1,np                                                    ! set k=N/2 to zero
          IF ( ANY( k(1:dim,ii).EQ.nxyz(1:dim)/2+1 ) ) &             ! to mimic the behaviour of
               res(1:dim,ii) = 0.0_pr                                ! the previous non-adaptive version
       END DO
              
!!$       WRITE (77) res, k, np, appb
!!$       READ (77) res, k, np, appb
!!$       
       CALL total_k ( res, k, np, enrg(j), diss(j), &                ! average k-values inside the shell
            appb )
       PRINT *, '#', j,enrg(j), diss(j)
    END DO
!!$    STOP

    the_tke   = SUM(enrg)
    the_tdiss = SUM(diss)
    
    appb = anob/( 1.0_pr*N )
    spectrafile = 10
    OPEN(FILE=afilename,UNIT=spectrafile)
    WRITE (spectrafile,*) '% wave_number enrg1 diss1 '
    DO r=1,N
       DO j=1,anob
          IF ((r.GT.klim(j,1)).AND.(r.LE.klim(j,2))) THEN
             WRITE (spectrafile,*) r,' ',enrg(j)*appb,' ',diss(j)*appb
!!$             WRITE (*,*) r,' ',enrg(j)*appb,' ',diss(j)*appb
          END IF
       END DO
    END DO
    CLOSE(spectrafile)
    
    DEALLOCATE( enrg, diss, k, res, knum, klim, STAT=ios )
    CALL test_alloc (ios,'free enrg, diss, k, res')
    
    !PRINT *, 'print_spectra2'; STOP
    
  END SUBROUTINE print_spectra2
  !------------------------------------------------------------------------------------------------
  ! PRIVATE
  ! assignment of k-points to the given shell
  ! non-unique
  SUBROUTINE set_k (k, k_size, klim1, klim2, k_max )
    INTEGER, INTENT(IN) :: k_size                           ! working length of k(:)
    INTEGER, INTENT(IN) :: klim1, klim2                     ! limits of the shell
    INTEGER, INTENT(IN) ::  k_max                           ! maximum k
    INTEGER, INTENT(OUT) :: k(1:dim, 1:k_size)              ! asigneg k-points inside the shell
    REAL(pr) :: rnd(1:dim), pi, rppb
    INTEGER :: i, point, k_test(1:dim), r
    
    !CALL RANDOM_SEED
    pi = DACOS (-1.0D0)
    
    ! distribute k_size k-vectors inside the bin
    point = 1
    DO WHILE (point.LE.k_size)
       CALL RANDOM_NUMBER( rnd )
       
       rnd(:) = pi* 0.5_pr * rnd(:)                                     ! random angle \in [0..pi/2]
       rnd(1) = klim1 + (klim2-klim1)*rnd(1)                            ! random radius
       IF (dim.EQ.1) THEN
          k_test(1) = MAX(1,INT( rnd(1) ))
       ELSE IF (dim.EQ.2) THEN
          k_test(1) = MAX(1,INT( rnd(1)*COS( rnd(2) ) ))
          k_test(2) = MAX(1,INT( rnd(1)*SIN( rnd(2) ) ))
       ELSE
          k_test(1) = MAX(1,INT( rnd(1)*COS( rnd(3) )*COS( rnd(2) ) ))  ! transform k_test to
          k_test(2) = MAX(1,INT( rnd(1)*COS( rnd(3) )*SIN( rnd(2) ) ))  !  orthogonal coordinates
          k_test(3) = MAX(1,INT( rnd(1)*SIN( rnd(3) ) ))                !
       END IF
       
       r = INT( SQRT( 1.0_pr*SUM( k_test(1:dim)**2 ) ) )
       IF ((r.GT.klim1).AND.(r.LE.klim2)) THEN
          k(1:dim,point) = k_test(1:dim)
          point = point + 1
       END IF
       
    END DO
!!$    IF (MINVAL(k(1:dim,1:k_size)).EQ.0) PRINT *, 'small- ooo', k(:,point)
!!$    IF (MAXVAL(k(1:dim,1:k_size)).GT.k_max) PRINT *, 'large- ooo', MAXVAL(k(1:dim,1:k_size))
    
  END SUBROUTINE set_k
  !------------------------------------------------------------------------------------------------
  ! PRIVATE
  ! assignment of k-points to the given shell, k \in [1..N]
  ! unique
  ! called from PRINT_SPECTRA2
  SUBROUTINE set_ku (k, k_size, klim1, klim2, k_max, knum)
    INTEGER, INTENT(IN) :: k_size                                 ! working length of k(:)
    INTEGER, INTENT(IN) :: klim1, klim2                           ! limits of the shell
    INTEGER, INTENT(IN) ::  k_max, knum                           ! maximum k, maximum number of k
    INTEGER, INTENT(OUT) :: k(1:dim, 1:k_size)                    ! asigneg k-points inside the shell
    INTEGER :: j, rndi_index, i1, i2, i3, r, k_index
    INTEGER :: xyz(1:dim), ii, mark_limit, N
    REAL(pr), ALLOCATABLE :: rnd(:)
    INTEGER, ALLOCATABLE :: rndi(:), rndi_sorted(:)
    
    !CALL RANDOM_SEED
    ALLOCATE ( rnd(knum), rndi(knum), rndi_sorted(knum) )
    
    ! set appropriate random array and mark limit
    CALL RANDOM_NUMBER( rnd )                       ! rnd \in [0..1]
    rndi = INT( rnd*knum )                          ! rndi \in [0..knum]
    rndi_sorted = rndi
    CALL IVEC_SORT_HEAP_A( knum,rndi_sorted )
    mark_limit = rndi_sorted( k_size )              ! mark all below the limit


!!$    PRINT *, 'klim1, klim2, k_size, knum',klim1, klim2, k_size, knum
!!$    PRINT *, 'rndi=',rndi(1:knum)
!!$    PRINT *, 'rndi_sorted=',rndi_sorted(1:knum)
!!$    PRINT *, 'mark_limit=', mark_limit

    rndi_index = 1                           ! current index in rndi(:)
    k_index = 1                              ! current index in k(1:dim,:)
    
!!$    DO ii=1,PRODUCT( nxyz(1:dim) )
!!$       xyz(1:dim) = INT(MOD(ii-1,i_pe(1:dim))/i_pe(0:dim-1)) + 1       ! xyz \in [1..N]
!!$       r = INT( SQRT( SUM(fsq(xyz(1:dim))) ) )
!!$       
!!$       IF ((r.GT.0).AND.(r.LE.N).AND.(MAXVAL(xyz).LE.N)) THEN        !
!!$          
!!$          np = (r-1) / delta + 1                                     ! point belongs to bin NP
!!$          knum(np) = knum(np) + 1
!!$          IF (np.EQ.1) &
!!$               PRINT *, xyz, 'r=',r, 'np=',np
!!$          
!!$          IF ( (.NOT.(r.GT.klim(np,1))) .OR. (.NOT.(r.LE.klim(np,2))) ) THEN
!!$             PRINT *, 'ERROR 11', r, klim(np,:), np
!!$             STOP
!!$          END IF
!!$       END IF
!!$    END DO
!!$    
!!$    
!!$
!!$

    N = MINVAL( nxyz(1:dim) ) / 2

    c0: DO
       c1: DO i1=1,nxyz(1)/2+1
          xyz(1) = i1
          DO i2=1,nxyz(2)
             xyz(2) = i2
             DO i3=1,nxyz(3)
                xyz(3) = i3
                r = INT( SQRT( SUM(fsq(xyz(1:dim))) ) )
                IF ((r.GT.klim1).AND.(r.LE.klim2)) &
                     THEN                                              ! point inside the shell
                   IF(rndi(rndi_index).LE.mark_limit) THEN             ! randomly mark
                      k(1:dim,k_index) = xyz(1:dim)                    ! that point
                      k_index = k_index + 1
                   END IF
                   rndi_index = rndi_index + 1
                   IF (k_index.GT.k_size) EXIT c0                      ! k() array has been filled, end
                   IF (rndi_index.GT.knum)  THEN
                      rndi_index = 1                                   ! reset random array marker, continue
                      PRINT *,'reset random counter, k_index =', k_index
                   END IF
                END IF
             END DO
          END DO
       END DO c1
    END DO c0
    
!!$    PRINT *,'k_size=',k_size, 'k_index=',k_index, 'k(:)='
!!$    DO j=1,k_size
!!$       PRINT *, k(:,j), 'r=',INT( SQRT( SUM(fsq(k(1:dim,j))) ) )
!!$    END DO
!!$    !STOP
    
    DEALLOCATE (rnd, rndi, rndi_sorted)
    
  END SUBROUTINE set_ku
  !------------------------------------------------------------------------------------------------
  ! PRIVATE
  ! compute total energy inside the shell (similar to the non-adaptive version)
  ! called from PRINT_SPECTRA2
  SUBROUTINE total_k (res, k, k_size, enrg, diss, appb )
    INTEGER, INTENT(IN) :: k_size                            ! working length of k(:) and res(:)
    INTEGER, INTENT(IN) :: k(1:dim, 1:k_size)
    COMPLEX, INTENT(IN) :: res(1:dim, 1:k_size)              ! F(k)
    REAL(pr), INTENT(IN) :: appb                             ! actual percent of points per bin
    REAL(pr), INTENT(OUT) :: enrg, diss
    INTEGER :: i
    REAL(pr) :: e, k2, mult

!!$    PRINT *, 'total_k'
    enrg = 0.0_pr
    diss = 0.0_pr
    DO i=1,k_size

!!$       ! ---- factor to comply with previous non-adaptive spectra: k=(4,0,0) -> mult=1
!!$       mult = 2**( 2 - COUNT(k(1:dim,i).EQ.1) ) !                  k=(4,1,0) -> mult=2
!!$       ! ----                                                      k=(4,1,2) -> mult=4
       
       mult = 1.0_pr
       IF (fsq(k(1,i)).EQ.0) mult = 0.5_pr

       e = mult * SUM( Real(res(1:dim,i))**2 + Aimag(res(1:dim,i))**2 )
       enrg = enrg + e
       k2 = SUM( fsq(k(1:dim,i)) )
       diss = diss + k2 * e

!!$       IF (k_size.EQ.79) THEN
!!$          WRITE (*, '("k8=",3(I3),", fsq=",3(I3),", e=",E12.5,", mult=",I2,", res=",10(E12.5))') &
!!$               k(1:dim,i), INT(fsq(k(1:dim,i))), e, mult, res(1,i)
!!$       END IF
       
    END DO
    enrg = enrg/appb
    diss = diss/appb

!!$    PRINT *, 'enrg, diss', enrg, diss

  END SUBROUTINE total_k
  !------------------------------------------------------------------------------------------------
  ! PUBLIC
  !   compute Fourier transform
  !   for the given values of k(:),   k \in [1..N]
  !   for the given variables ie(:)
  ! uses global I_P(:) initialized in INIT_FFT.IXYZ2INDX_INIT
  SUBROUTINE ft_compute( res, k, k_size, ie, ie_size )
    USE pde
    USE field
    INTEGER, INTENT(IN) :: k_size                         ! length of k(:)
    INTEGER, INTENT(IN) :: k(1:dim, 1:k_size)             ! kx(1), ky(1), kx(2), ky(2), ...
    COMPLEX, INTENT(OUT) :: res(1:ie_size,1:k_size)       ! FT result
    INTEGER, INTENT(IN) :: ie_size                        ! length of ie(:)
    INTEGER, INTENT(IN) :: ie(1:ie_size)                  ! array of variables to compute FFT for
    INTEGER :: ie_cur, k_cur                              ! current index
    INTEGER :: nn, j, wlt_type, face_type, j_df, kk, ios
    INTEGER :: xyz(1:MAXDIM), ii, iwlt, done, step
    COMPLEX :: summ(ie_size), fac(1:MAXDIM), ONE

!!$    PRINT *,'+++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
!!$    PRINT *, 'ft_compute( res, k, k_size, ie, ie_size )'
!!$    PRINT *, res, k, 'k_size=',k_size, ie, 'ie_size=', ie_size
!!$    PRINT *, 'i_p=', i_p




    ONE = -1.0D0
    fac(1:dim) = -2.0D0 * DACOS (-1.0D0) * CSQRT(ONE) / nxyz(1:dim)     ! -2\pi i / N(1:dim)
    
    done = 0
    step = k_size/100

    ! for all k(:), for all ie(:)
    !PRINT *, 'WARNING, for variable # 1 only'
    DO ie_cur = 1, ie_size
       DO k_cur = 1, k_size
          
          ! ------------------------ level 1 -----------------------------
          summ(ie_cur) = (0.0,0.0)
          nn = 0
          j = 1
          wlt_type = 0
          face_type = (3**dim - 1)/2
          DO j_df = j, j_lev
             DO kk = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                ii = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%ixyz
                iwlt = indx_DB(j_df,wlt_type,face_type,j)%p(kk)%i
                xyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) + 1

                ! x \in [1..N]
                ! k \in [1..N]
                ! FFT reconstruction
                summ(ie_cur) = summ(ie_cur) + u(iwlt,ie_cur) * &
                     get_phi( k(1:dim,k_cur) ) * &
                     CEXP (  SUM( fac(1:dim) * (k(1:dim,k_cur)-1) * (nxyz(1:dim)-xyz(1:dim)) )  )
                
!!$                ! function reconstruction
!!$                summ(ie_cur) = summ(ie_cur) + u(iwlt,ie_cur) * get_f3 ( k(:,k_cur), xyz(1:dim), 1, 0 )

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
                         
                         ! FFT reconstruction
                         summ(ie_cur) = summ(ie_cur) + u(iwlt,ie_cur) * get_psi( k(1:dim,k_cur),j,wlt_type ) * &
                              CEXP (  SUM( fac(1:dim) * (k(1:dim,k_cur)-1) * (nxyz(1:dim)-xyz(1:dim)) )  )

                         ! function reconstruction
                         ! summ(ie_cur) = summ(ie_cur) + u(iwlt,ie_cur) * get_f3 ( k(:,k_cur), xyz(1:dim), j, wlt_type )

                         nn = nn + 1
                      END DO
                   END DO
                END DO
             END DO
          END DO
          
          res (ie_cur,k_cur) = summ(ie_cur)
!!$
!!$          PRINT *,'res (ie_cur,k_cur)=',res (ie_cur,k_cur)

!!$          IF (k_cur.GE.done*step) THEN
!!$             WRITE (*,'()') done
!!$             
!!$             done = done + 1
!!$          END IF

       END DO
    END DO
!!$    PRINT *,'+++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    
  END SUBROUTINE ft_compute
  !-----------------------------------------------------------------
  ! PUBLIC, to be used in standalone version
  ! read result file
  ! call subroutine to initialize table of wavelet functions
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
    
    CALL init_fft
    
!!$    ! debug
!!$    CALL print_solution
    
  END SUBROUTINE ft_read_var
  !-----------------------------------------------------------------
  ! PUBLIC
  ! initialize table of wavelet functions
  ! initialize coordinate transformation array
  ! initialize FSQ array (similar to non-adaptive spectra version)
  SUBROUTINE init_fft
    INTEGER :: i
    REAL(pr) :: tmp

    ! check periodicity
    IF (ANY(prd(1:dim).EQ.0)) THEN
       PRINT *, 'ERROR: periodic data required'
       STOP
    END IF
    
    CALL set_table
    CALL ixyz2indx_init
    
    ! just in case, prohibit non-square grids
    ! I will think later if it matters
    IF (MINVAL(mxyz(1:dim)).NE.MAXVAL(mxyz(1:dim))) THEN
       PRINT *, 'ERROR: equal MXYZ data required (it is a BUG)'
       PRINT *, 'This will be fixed in the future'
       STOP
    END IF
    
    ! initialize fsq array [1..N] = 0,1,2,...,N/2,...,2,1
    ALLOCATE ( fsq(nxyz(1)) )
    fsq (1)           = 0.0_pr
    fsq (nxyz(1)/2+1) = 1.0_pr * (nxyz(1)/2)**2
    DO i=2,nxyz(1)/2                            !  0, 1,2,3, 4, 3,2,1  of [1..8]
       tmp = 1.0_pr * (i-1)**2
       fsq (i)           = tmp
       fsq (nxyz(1)-i+2) = tmp
    END DO
!!$    PRINT *, fsq
!!$    STOP

  END SUBROUTINE init_fft
  !-----------------------------------------------------------------
  ! PUBLIC, for the standalone version
  ! clean the memory
  SUBROUTINE ft_clean_var
    USE field
    INTEGER :: ios
    
    CALL clean_after_read_solution
    IF (ASSOCIATED(scl)) THEN 
       DEALLOCATE (scl, STAT=ios)
       CALL test_alloc (ios,'scl')
    END IF
    IF (ALLOCATED(indx_DB)) THEN
       DEALLOCATE (indx_DB, STAT=ios)
       CALL test_alloc (ios,'indx_DB')
    END IF
    IF (ALLOCATED(u)) THEN
       DEALLOCATE (u, STAT=ios)
       CALL test_alloc (ios,'u')
    END IF
    IF (ALLOCATED(PSI)) THEN
       DEALLOCATE (PSI, STAT=ios)
       CALL test_alloc (ios,'PSI')
    END IF
    IF (ALLOCATED(PHI)) THEN
       DEALLOCATE (PHI, STAT=ios)
       CALL test_alloc (ios,'PHI')
    END IF
    IF (ALLOCATED(fsq)) DEALLOCATE(fsq)
  END SUBROUTINE ft_clean_var
  !-----------------------------------------------------------------
  ! PUBLIC, to clean inside the loop through stations
  ! clean the memory except for U_VARIABLE_NAMES
  SUBROUTINE ft_clean_var_2
    USE field
    INTEGER :: ios
    
    CALL clean_after_read_solution_2
    IF (ASSOCIATED(scl)) THEN 
       DEALLOCATE (scl, STAT=ios)
       CALL test_alloc (ios,'scl')
    END IF
    IF (ALLOCATED(indx_DB)) THEN
       DEALLOCATE (indx_DB, STAT=ios)
       CALL test_alloc (ios,'indx_DB')
    END IF
    IF (ALLOCATED(u)) THEN
       DEALLOCATE (u, STAT=ios)
       CALL test_alloc (ios,'u')
    END IF
    IF (ALLOCATED(PSI)) THEN
       DEALLOCATE (PSI, STAT=ios)
       CALL test_alloc (ios,'PSI')
    END IF
    IF (ALLOCATED(PHI)) THEN
       DEALLOCATE (PHI, STAT=ios)
       CALL test_alloc (ios,'PHI')
    END IF
    IF (ALLOCATED(fsq)) DEALLOCATE(fsq)
  END SUBROUTINE ft_clean_var_2

  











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
  ! initialize global I_P for use in FT_COMPUTE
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
    
    IF (ALLOCATED(u_variable_names)) THEN
       DEALLOCATE(u_variable_names, STAT=ios)
       CALL test_alloc (ios, 'u_variable_names')
    END IF
    IF (ASSOCIATED(scl_global)) THEN
       DEALLOCATE(scl_global, STAT=ios)
       CALL test_alloc (ios, 'scl_global')
    END IF
    IF (ALLOCATED(n_var_wlt_fmly)) THEN
       DEALLOCATE(n_var_wlt_fmly, STAT=ios)
       CALL test_alloc (ios, 'n_var_wlt_fmly')
    END IF
    IF (ALLOCATED(xx)) THEN
       DEALLOCATE(xx, STAT=ios)
       CALL test_alloc (ios, 'xx')
    END IF
    ! header2 - internal to read_solution()
    ! indx_DB (1:j_mx,0:2**dim-1,0:3**dim-1,1:j_mx)
    ! u (1:nwlt,n_var)
    ! scl (1:n_var)
    
  END SUBROUTINE clean_after_read_solution
  !-----------------------------------------------------------------
  ! clean what should have been cleaned in read_solution
  ! leave U_VARIABLE_NAMES allocated
  SUBROUTINE clean_after_read_solution_2
    USE pde
    INTEGER :: ios
    
    IF (ASSOCIATED(scl_global)) THEN
       DEALLOCATE(scl_global, STAT=ios)
       CALL test_alloc (ios, 'scl_global')
    END IF
    IF (ALLOCATED(n_var_wlt_fmly)) THEN
       DEALLOCATE(n_var_wlt_fmly, STAT=ios)
       CALL test_alloc (ios, 'n_var_wlt_fmly')
    END IF
    IF (ALLOCATED(xx)) THEN
       DEALLOCATE(xx, STAT=ios)
       CALL test_alloc (ios, 'xx')
    END IF
  END SUBROUTINE clean_after_read_solution_2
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
  ! print U and FFT(U) into the files
  ! uses global I_P(:)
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
