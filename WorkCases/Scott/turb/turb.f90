MODULE myparallel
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
  USE parallel

#ifdef MULTIPROC
    INTEGER, DIMENSION( 1:MPI_STATUS_SIZE ) :: status_recv
    INTEGER :: ierr
  CONTAINS
    SUBROUTINE mympi_intsend(buf,num,toproc,toID)
       INTEGER, INTENT(IN) :: num, toproc, toID
       INTEGER, INTENT(IN) :: buf(num)
       CALL MPI_SEND(buf, num, MPI_INTEGER, toproc, toID, MPI_COMM_WORLD, ierr)
    END SUBROUTINE mympi_intsend
    SUBROUTINE mympi_dblsend(buf,num,toproc,toID)
       INTEGER, INTENT(IN) :: num, toproc, toID
       REAL(pr), INTENT(IN) :: buf(num)
       CALL MPI_SEND(buf, num, MPI_DOUBLE_PRECISION, toproc, toID, MPI_COMM_WORLD, ierr)
    END SUBROUTINE mympi_dblsend
    SUBROUTINE mympi_intrecv(buf,num,fmproc,fmID)
       INTEGER, INTENT(IN) :: num, fmproc, fmID
       INTEGER, INTENT(OUT) :: buf(num)
       CALL MPI_RECV(buf, num, MPI_INTEGER, fmproc, fmID, MPI_COMM_WORLD, status_recv, ierr)
    END SUBROUTINE mympi_intrecv
    SUBROUTINE mympi_dblrecv(buf,num,fmproc,fmID)
       INTEGER, INTENT(IN) :: num, fmproc, fmID
       REAL(pr), INTENT(OUT) :: buf(num)
       CALL MPI_RECV(buf, num, MPI_DOUBLE_PRECISION, fmproc, fmID, MPI_COMM_WORLD, status_recv, ierr)
    END SUBROUTINE mympi_dblrecv
    SUBROUTINE mympi_barrier()
       CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
    END SUBROUTINE mympi_barrier
#else
  CONTAINS
    SUBROUTINE mympi_intsend(buf,num,toproc,toID)
       INTEGER :: num, toproc, toID
       INTEGER :: buf(num)
    END SUBROUTINE mympi_intsend
    SUBROUTINE mympi_dblsend(buf,num,toproc,toID)
       INTEGER :: num, toproc, toID
       REAL(pr) :: buf(num)
    END SUBROUTINE mympi_dblsend
    SUBROUTINE mympi_intrecv(buf,num,fmproc,fmID)
       INTEGER :: num, fmproc, fmID
       INTEGER :: buf(num)
    END SUBROUTINE mympi_intrecv
    SUBROUTINE mympi_dblrecv(buf,num,fmproc,fmID)
       INTEGER :: num, fmproc, fmID
       REAL(pr) :: buf(num)
    END SUBROUTINE mympi_dblrecv
    SUBROUTINE mympi_barrier()
    END SUBROUTINE mympi_barrier
#endif
END MODULE myparallel

MODULE parfft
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
  USE parallel
  USE myparallel
    INTEGER, PRIVATE :: nn1,nn2,nn3
    INTEGER, PRIVATE :: n1p, n2p, n3p, n1pp, n2d, n3d,  npts
    INTEGER, PRIVATE :: n1h, n2h, n3h, n1hp, n2hp, n3hp
    INTEGER, PRIVATE :: jumpx, jumpy, jumpz,  incx,  incy, incz
    INTEGER, PRIVATE :: n2dp2, n3dp2, loty, lotz
    INTEGER, DIMENSION (:), ALLOCATABLE :: ifaxx, ifaxy, ifaxz
    REAL(pr), DIMENSION (:), ALLOCATABLE :: trigsx, trigsy, trigsz
    REAL(pr), DIMENSION (:), ALLOCATABLE :: kw11, kw22, kw33
    REAL(pr), DIMENSION (:), ALLOCATABLE :: gkw11
    REAL(pr), DIMENSION (:), ALLOCATABLE :: kp11, kp22, kp33
    REAL(pr), DIMENSION (:), ALLOCATABLE :: gkp11
    REAL(pr), DIMENSION (:), ALLOCATABLE :: myespec, myYspec, mykspec, facspec
    LOGICAL :: zero_oddball   ! module flag to zero oddball location
    INTEGER, DIMENSION(3) :: Nglob
    INTEGER, DIMENSION(2) :: nlocs
    INTEGER, DIMENSION(3,2) :: nxyzs, minds, maxds
    INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: allminds, allmaxds
    INTEGER :: myverblev, kmax, Nkmax,spectype
    INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: IDx, IDy, newprocx, newprocy
    INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: myindx, myindy
    LOGICAL, DIMENSION(:,:,:), ALLOCATABLE :: mymaskx, mymasky
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: acc2send, acc2recv, num2send, num2recv
    REAL(pr) :: pi2, volconst, dfac1, dfac2, dfac3, dfacprod, dfac, myspectime
  CONTAINS
  !-----------------------------
  ! Initialize fft routines
  ! --------------------------------
  SUBROUTINE init_parfft(nns,lls,do_zero_oddball,nrs,nfs)
    IMPLICIT NONE
    INTEGER, INTENT(IN), DIMENSION(dim) :: nns
    REAL(pr), INTENT(IN), DIMENSION(dim) :: lls
    LOGICAL, INTENT(IN) :: do_zero_oddball
    INTEGER, INTENT(OUT), DIMENSION(dim) :: nrs, nfs
    INTEGER :: i,j,k
    INTEGER :: niter
    
    IF (ALLOCATED(allminds)) DEALLOCATE(allminds)
    IF (ALLOCATED(allmaxds)) DEALLOCATE(allmaxds)
    IF (ALLOCATED(acc2send)) DEALLOCATE(acc2send)
    IF (ALLOCATED(acc2recv)) DEALLOCATE(acc2recv)
    IF (ALLOCATED(num2send)) DEALLOCATE(num2send)
    IF (ALLOCATED(num2recv)) DEALLOCATE(num2recv)
    ALLOCATE(allminds(3,par_size,2),allmaxds(3,par_size,2),acc2send(par_size+1,2),acc2recv(par_size+1,2),num2send(par_size,2),num2recv(par_size,2))

    pi2 = pi*2.0_pr
    volconst=(REAL(dim,pr)+1.0_pr)/3.0_pr*pi
    zero_oddball = do_zero_oddball ! set module flag to zero oddball location

    nn1  = nns(1)
    nn2  = nns(2)
    nn3  = nns(3)
    n1p  = nn1+1
    n2p  = nn2+1
    n3p  = nn3+1
    n1pp = nn1+2
    n2d  = nn2*2
    n3d  = nn3*2
    npts = nn1*nn2*nn3
    n1h  = nn1/2
    n2h  = nn2/2
    n3h  = nn3/2 
    n1hp = n1h+1
    n2hp = n2h+1
    n3hp = n3h+1 
    n2dp2= n2d+2
    n3dp2= n3d+2 
    loty = nn2
    lotz = nn3 
    incx = 1
    incy = 1
    incz = 1
    jumpx= n1pp
    jumpy= nn2
    jumpz= nn3 

    ! ALLOCATE table arrays
    IF (par_rank.EQ.0 .AND. myverblev .GT. 0) write(*,*) par_rank, 'Allocating table array  = trigsx , length = ', 3*n1h+1
    IF( ALLOCATED(trigsx ) ) DEALLOCATE(trigsx)
    ALLOCATE( trigsx(3*n1h+1) )

    IF (par_rank.EQ.0 .AND. myverblev .GT. 0) write(*,*) par_rank, 'Allocating table array  = trigsy , length = ', n2d
    IF( ALLOCATED(trigsy ) ) DEALLOCATE(trigsy)
    ALLOCATE( trigsy(n2d) )

    IF (par_rank.EQ.0 .AND. myverblev .GT. 0) write(*,*) par_rank, 'Allocating table array  = trigsz , length = ', n3d
    IF( ALLOCATED(trigsz ) ) DEALLOCATE(trigsz)
    ALLOCATE( trigsz(n3d) )

    IF( .NOT. ALLOCATED( ifaxx ) ) ALLOCATE( ifaxx(13) )
    IF( .NOT. ALLOCATED( ifaxy ) ) ALLOCATE( ifaxy(13) )
    IF( .NOT. ALLOCATED( ifaxz ) ) ALLOCATE( ifaxz(13) )
 
     IF (par_rank.EQ.0 .AND. myverblev .GT. 0) write(*,*) par_rank, 'Initializing ffts'
     !initialize arrays for fft
     CALL fftfax(nn1,ifaxx,trigsx)
     CALL cftfax(nn2,ifaxy,trigsy)
     CALL cftfax(nn3,ifaxz,trigsz)
     Nglob(1) = n1pp
     Nglob(2) = nn2
     Nglob(3) = nn3

     CALL myremap_init

     IF (myverblev .GT. 0) PRINT *, par_rank, 'MININDS1 for proc ', minds(:,1)
     IF (myverblev .GT. 0) PRINT *, par_rank, 'MAXINDS1 for proc ', maxds(:,1)
     IF (myverblev .GT. 0) PRINT *, par_rank, 'MININDS2 for proc ', minds(:,2)
     IF (myverblev .GT. 0) PRINT *, par_rank, 'MAXINDS2 for proc ', maxds(:,2)
     IF (myverblev .GT. 0) PRINT *, par_rank, 'ALLNLOCS for proc ', nlocs(:)

     nrs(1) = nxyzs(1,2)
     nrs(2) = nxyzs(2,2)
     nrs(3) = nxyzs(3,2)
     nfs(1) = nxyzs(1,1)
     nfs(2) = nxyzs(2,1)
     nfs(3) = nxyzs(3,1)

     IF(ALLOCATED(kw11)) DEALLOCATE(kw11)
     IF(ALLOCATED(kw22)) DEALLOCATE(kw22)
     IF(ALLOCATED(kw33)) DEALLOCATE(kw33)
     IF(ALLOCATED(kp11)) DEALLOCATE(kp11)
     IF(ALLOCATED(kp22)) DEALLOCATE(kp22)
     IF(ALLOCATED(kp33)) DEALLOCATE(kp33)
     ALLOCATE(kw11(nxyzs(1,1)),kw22(nxyzs(2,1)),kw33(nxyzs(3,1)),kp11(nxyzs(1,1)),kp22(nxyzs(2,1)),kp33(nxyzs(3,1)))
     IF(ALLOCATED(gkw11)) DEALLOCATE(gkw11)
     IF(ALLOCATED(gkp11)) DEALLOCATE(gkp11)
     ALLOCATE(gkw11(Nglob(1)),gkp11(Nglob(1)))
 
     kw11(:)=0.0_pr
     kw22(:)=0.0_pr
     kw33(:)=0.0_pr

     DO i=1,nxyzs(1,1)/2
        kw11(2*i-1)=REAL(i-1,pr) + REAL(minds(1,1),pr)/2.0_pr 
        kw11(2*i)=kw11(2*i-1)
     END DO
     DO j=1,nn2/2+1
        kw22(j)=REAL(j-1,pr)
     END DO
     DO j=1,nn2/2-1
        kw22(j+nn2/2+1)=(REAL(j,pr)-REAL(nn2,pr)/2.0_pr)
     END DO
     IF (dim == 3) THEN
        DO k=1,nn3/2+1
           kw33(k)=REAL(k-1,pr)
        END DO
        DO k=1,nn3/2-1
           kw33(k+nn3/2+1)=(REAL(k,pr)-REAL(nn3,pr)/2.0_pr)
        END DO
     END IF
     dfac1=pi2/lls(1)
     dfac2=pi2/lls(2)
     dfac3=pi2/lls(3)  
     dfac=dfac1
     dfacprod = dfac1*dfac2*dfac3
     kp11(:)=kw11(:)*dfac1
     kp22(:)=kw22(:)*dfac2
     kp33(:)=kw33(:)*dfac3 
     gkw11(:)=0.0_pr
     DO i=1,Nglob(1)/2
        gkw11(2*i-1)=REAL(i-1,pr) 
        gkw11(2*i)=gkw11(2*i-1)
     END DO
     gkp11(:)=gkw11(:)*dfac1

     Nkmax=REAL(nn1,pr)/2.0_pr
     kmax=CEILING(SQRT(REAL(nn1,pr)**2 + REAL(nn2,pr)**2 + REAL(nn3,pr)**2)/2.0_pr)
     IF (ALLOCATED(myespec)) DEALLOCATE(myespec)
     IF (ALLOCATED(myYspec)) DEALLOCATE(myYspec)
     IF (ALLOCATED(mykspec)) DEALLOCATE(mykspec)
     IF (ALLOCATED(facspec)) DEALLOCATE(facspec)
     ALLOCATE(myespec(kmax+1),myYspec(kmax+1),mykspec(kmax+1),facspec(kmax+1))
  END SUBROUTINE init_parfft

  SUBROUTINE parf_invdudx(ersatz,dir)
  IMPLICIT NONE
  REAL(pr) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  INTEGER :: dir
  INTEGER :: kk, jj, ii
  REAL(pr) :: const, kconst
     DO kk=1,nxyzs(3,1)
        DO jj=1,nxyzs(2,1)
           DO ii=1,nxyzs(1,1)/2
              IF (dir==1) THEN
                 kconst=kp11(2*ii-1)
              ELSE IF (dir==2) THEN
                 kconst=kp22(jj)
              ELSE
                 kconst=kp33(kk)
              END IF
              IF (kconst>1.0e-12_pr) THEN
                 const = ersatz(2*ii,jj,kk)/kconst
                 ersatz(2*ii,jj,kk) = -ersatz(2*ii-1,jj,kk)/kconst
                 ersatz(2*ii-1,jj,kk) = const
              ELSE
                 ersatz(2*ii-1,jj,kk)=0.0_pr
                 ersatz(2*ii  ,jj,kk)=0.0_pr
              END IF
           END DO
        END DO 
     END DO
  END SUBROUTINE parf_invdudx

  SUBROUTINE parf_dudx(ersatz,dir)
  IMPLICIT NONE
  REAL(pr) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  INTEGER :: dir
  INTEGER :: kk, jj, ii
  REAL(pr) :: const, kconst
     DO kk=1,nxyzs(3,1)
        DO jj=1,nxyzs(2,1)
           DO ii=1,nxyzs(1,1)/2
              IF (dir==1) THEN
                 kconst=kp11(2*ii-1)
              ELSE IF (dir==2) THEN
                 kconst=kp22(jj)
              ELSE
                 kconst=kp33(kk)
              END IF
              const = ersatz(2*ii,jj,kk)*kconst
              ersatz(2*ii,jj,kk) = ersatz(2*ii-1,jj,kk)*kconst
              ersatz(2*ii-1,jj,kk) = -const
           END DO
        END DO 
     END DO
  END SUBROUTINE parf_dudx

  SUBROUTINE parf_d2udx2(ersatz,dir)
  IMPLICIT NONE
  REAL(pr) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  INTEGER :: dir
  INTEGER :: kk, jj, ii
  REAL(pr) :: const, kconst
     DO kk=1,nxyzs(3,1)
        DO jj=1,nxyzs(2,1)
           DO ii=1,nxyzs(1,1)/2
              IF (dir==1) THEN
                 kconst=kp11(2*ii-1)**2
              ELSE IF (dir==2) THEN
                 kconst=kp22(jj)**2
              ELSE
                 kconst=kp33(kk)**2
              END IF
              ersatz(2*ii-1,jj,kk) = -ersatz(2*ii-1,jj,kk)*kconst
              ersatz(2*ii  ,jj,kk) = -ersatz(2*ii  ,jj,kk)*kconst
           END DO
        END DO 
     END DO
  END SUBROUTINE parf_d2udx2

  SUBROUTINE parf_divg(ersatzx,ersatzy,ersatzz,ersatz)
  IMPLICIT NONE
  REAL(pr) :: ersatzx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  REAL(pr) :: ersatzy(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  REAL(pr) :: ersatzz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  REAL(pr) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  INTEGER :: kk, jj, ii
     DO kk=1,nxyzs(3,1)
        DO jj=1,nxyzs(2,1)
           DO ii=1,nxyzs(1,1)/2
              ersatz(2*ii-1,jj,kk) = -(ersatzx(2*ii  ,jj,kk)*kp11(2*ii-1) + ersatzy(2*ii  ,jj,kk)*kp22(jj) + ersatzz(2*ii  ,jj,kk)*kp33(kk))
              ersatz(2*ii  ,jj,kk) =   ersatzx(2*ii-1,jj,kk)*kp11(2*ii-1) + ersatzy(2*ii-1,jj,kk)*kp22(jj) + ersatzz(2*ii-1,jj,kk)*kp33(kk)
           END DO
        END DO 
     END DO
  END SUBROUTINE parf_divg

  SUBROUTINE parf_laplacian(ersatz)
  IMPLICIT NONE
  REAL(pr) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  INTEGER :: kk, jj, ii
  REAL(pr) :: kconst
     DO kk=1,nxyzs(3,1)
        DO jj=1,nxyzs(2,1)
           DO ii=1,nxyzs(1,1)/2
              kconst=kp11(2*ii-1)**2+kp22(jj)**2+kp33(kk)**2
              ersatz(2*ii-1,jj,kk)=-ersatz(2*ii-1,jj,kk)*kconst
              ersatz(2*ii  ,jj,kk)=-ersatz(2*ii  ,jj,kk)*kconst
           END DO
        END DO 
     END DO
  END SUBROUTINE parf_laplacian

  SUBROUTINE parf_invlaplacian(ersatz)
  IMPLICIT NONE
  REAL(pr) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
  INTEGER :: kk, jj, ii
  REAL(pr) :: kconst
     DO kk=1,nxyzs(3,1)
        DO jj=1,nxyzs(2,1)
           DO ii=1,nxyzs(1,1)/2
              kconst=kp11(2*ii-1)**2+kp22(jj)**2+kp33(kk)**2
              IF (kconst>1.0e-12_pr) THEN
                 ersatz(2*ii-1,jj,kk)=-ersatz(2*ii-1,jj,kk)/kconst
                 ersatz(2*ii  ,jj,kk)=-ersatz(2*ii  ,jj,kk)/kconst
              ELSE
                 ersatz(2*ii-1,jj,kk)=0.0_pr
                 ersatz(2*ii  ,jj,kk)=0.0_pr
              END IF
           END DO
        END DO 
     END DO
  END SUBROUTINE parf_invlaplacian

  SUBROUTINE parf_randomfill(ersatz,numarr,rndsd)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: numarr, rndsd
  REAL(pr), INTENT(OUT) :: ersatz(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),numarr)
  INTEGER :: kk, jj, ii, mm, randsz
  REAL(pr) :: const, const2
  INTEGER :: endp, totpts, totparpts, curp, checkpts, checkparpts, bp, bpm
  LOGICAL :: wetru
  INTEGER, DIMENSION(:), ALLOCATABLE :: SEED

  CALL RANDOM_SEED(SIZE=randsz)
  IF (ALLOCATED(SEED)) DEALLOCATE(SEED)
  ALLOCATE(SEED(randsz))
  DO ii=1,randsz
     SEED(ii) = rndsd + (ii-1)
  END DO
  CALL RANDOM_SEED(PUT=SEED)

  endp=NINT(LOG(REAL(nn1,pr))/LOG(2.0_pr))
  totpts=0
  totparpts=0
  DO curp=1,endp-1
     checkpts=0
     checkparpts=0
     bp =2**curp
     bpm=2**(curp-1)
     IF (curp.eq.1) bpm=-2
     DO kk=1,Nglob(3)
        DO jj=1,Nglob(2)
           DO ii=1,Nglob(1)
              wetru=(NINT(ABS(gkw11(ii))).le.bp .AND. NINT(ABS(kw22(jj))).le.bp .AND. NINT(ABS(kw33(kk))).le.bp) .AND. &
                    (bpm.lt.NINT(ABS(gkw11(ii))) .OR. bpm.lt.NINT(ABS(kw22(jj))) .OR. bpm.lt.NINT(ABS(kw33(kk))))
              IF (wetru) THEN
                 checkpts=checkpts+1                 
                 DO mm=1,numarr
                    CALL RANDOM_NUMBER(const)
                    CALL RANDOM_NUMBER(const2)
                    IF (ii>minds(1,1) .AND. ii<maxds(1,1)+2 .AND. jj>minds(2,1) .AND. jj<maxds(2,1)+2 .AND. kk>minds(3,1) .AND. kk<maxds(3,1)+2) THEN
                       ersatz(ii-minds(1,1),jj-minds(2,1),kk-minds(3,1),mm)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
                       IF (mm==1) checkparpts = checkparpts + 1
                    END IF
                 END DO
              END IF
           END DO 
        END DO
     END DO
     IF (myverblev .GT. 0) THEN
        IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: p=",I5," checkpoints=",I12," points=",I12)') &
                                                    par_rank, curp, checkpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
        IF (curp.eq.1) WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: p=",I5," checkpoints=",I12," points=",I12)') & 
                                                    par_rank, curp, checkpts, (2**(curp+1)+2)**dim
        IF (curp.eq.endp-1) WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: p=",I5," checkpoints=",I12," points=",I12)') &
                                                    par_rank, curp, checkpts,Nglob(1)*Nglob(2)*Nglob(3) - (2**(curp)+2)**dim
        IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') &
                                                    par_rank, curp, checkparpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
        IF (curp.eq.1) WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') & 
                                                    par_rank, curp, checkparpts, (2**(curp+1)+2)**dim
        IF (curp.eq.endp-1) WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') &
                                                    par_rank, curp, checkparpts,Nglob(1)*Nglob(2)*Nglob(3) - (2**(curp)+2)**dim
        totpts=totpts+checkpts
        totparpts=totparpts+checkparpts
     END IF
  END DO
  IF (myverblev .GT. 0) THEN
     CALL parallel_global_sum(INTEGER=totparpts)
     WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: TOTAL POINTS CHECKED    :",I12," TOTAL POINTS=",I12)') &
                                                    par_rank, totpts, Nglob(1)*Nglob(2)*Nglob(3)
     WRITE(*,'("Proc:", I7,"  IN SPECTRAL INITIALIZATION: TOTAL POINTS INITIALIZED:",I12," TOTAL POINTS=",I12)') &
                                                    par_rank, totparpts, Nglob(1)*Nglob(2)*Nglob(3)
  END IF
  END SUBROUTINE parf_randomfill

  SUBROUTINE parf_velsplit(ersatzuu)
  IMPLICIT NONE
  REAL(pr),INTENT(INOUT) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),6)
  INTEGER :: k, j, i
  REAL(pr) :: const, kmagE2
  !Spliting velocity into solenoidal(div(u)=0) and dilatational(curl(u)=0) parts
  DO k=1,nxyzs(3,1)
     DO j=1,nxyzs(2,1)
        DO i=1,nxyzs(1,1)/2
           kmagE2=kp11(2*i-1)**2+kp22(j)**2+kp33(k)**2
           IF (kmagE2<1.0e-10_pr) THEN
              kmagE2=1.0_pr
           END IF
           const=(kp11(2*i-1)*ersatzuu(2*i-1,j,k,1)+kp22(j)*ersatzuu(2*i-1,j,k,2)+kp33(k)*ersatzuu(2*i-1,j,k,3))/kmagE2
           ersatzuu(2*i-1,j,k,4)=const*kp11(2*i-1) !dilatational velocity
           ersatzuu(2*i-1,j,k,5)=const*kp22(j)
           ersatzuu(2*i-1,j,k,6)=const*kp33(k)
           const=(kp11(2*i  )*ersatzuu(2*i  ,j,k,1)+kp22(j)*ersatzuu(2*i  ,j,k,2)+kp33(k)*ersatzuu(2*i  ,j,k,3))/kmagE2
           ersatzuu(2*i  ,j,k,4)=const*kp11(2*i)
           ersatzuu(2*i  ,j,k,5)=const*kp22(j)
           ersatzuu(2*i  ,j,k,6)=const*kp33(k)
           ersatzuu(2*i  ,j,k,1)=ersatzuu(2*i  ,j,k,1)-ersatzuu(2*i  ,j,k,4) !solenoidal velocity
           ersatzuu(2*i  ,j,k,2)=ersatzuu(2*i  ,j,k,2)-ersatzuu(2*i  ,j,k,5)
           ersatzuu(2*i  ,j,k,3)=ersatzuu(2*i  ,j,k,3)-ersatzuu(2*i  ,j,k,6)
           ersatzuu(2*i-1,j,k,1)=ersatzuu(2*i-1,j,k,1)-ersatzuu(2*i-1,j,k,4)
           ersatzuu(2*i-1,j,k,2)=ersatzuu(2*i-1,j,k,2)-ersatzuu(2*i-1,j,k,5)
           ersatzuu(2*i-1,j,k,3)=ersatzuu(2*i-1,j,k,3)-ersatzuu(2*i-1,j,k,6)
        END DO
     END DO
  END DO
  END SUBROUTINE parf_velsplit

  SUBROUTINE parf_checkKE(ersatzuu,myKE)
  IMPLICIT NONE
  REAL(pr),INTENT(IN) :: ersatzuu(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),3)
  REAL(pr) :: ersatzsum(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
  INTEGER :: k, j, i, ntot
  REAL(pr), INTENT(OUT) :: myKE
  ersatzsum(:,:,:) = SUM(ersatzuu(:,:,:,:)**2/2.0_pr,DIM=4)
  CALL mysumr(ersatzsum(:,:,:),myKE)
  ntot = nlocs(2)
  CALL parallel_global_sum(INTEGER=ntot)
  myKE = myKE/REAL(ntot,pr)
  PRINT *, par_rank, 'CHECK KE: SUM(u_i u_i)/2 = ', myKE
  END SUBROUTINE parf_checkKE

  SUBROUTINE parf_checkdivg(ersatzuu)
  IMPLICIT NONE
  REAL(pr), INTENT(IN) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),6)
  INTEGER :: k, j, i
  REAL(pr) :: const, kmagE2
  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,nxyzs(3,1)
     DO j=1,nxyzs(2,1)
        DO i=1,nxyzs(1,1)/2
           const=MAX(const,ABS(kp11(2*i-1)*ersatzuu(2*i-1,j,k,1)+kp22(j)*ersatzuu(2*i-1,j,k,2)+kp33(k)*ersatzuu(2*i-1,j,k,3)))
           const=MAX(const,ABS(kp11(2*i  )*ersatzuu(2*i  ,j,k,1)+kp22(j)*ersatzuu(2*i  ,j,k,2)+kp33(k)*ersatzuu(2*i  ,j,k,3)))
        END DO
     END DO
  END DO
  PRINT *, par_rank, 'TEST SOL VEL: MAX(ABS(du^s_i/dx_i)) = ', const
  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,nxyzs(3,1)
     DO j=1,nxyzs(2,1)
        DO i=1,nxyzs(1,1)/2
           const=MAX(const,ABS(kp11(2*i-1)*ersatzuu(2*i-1,j,k,4)+kp22(j)*ersatzuu(2*i-1,j,k,5)+kp33(k)*ersatzuu(2*i-1,j,k,6)))
           const=MAX(const,ABS(kp11(2*i  )*ersatzuu(2*i  ,j,k,4)+kp22(j)*ersatzuu(2*i  ,j,k,5)+kp33(k)*ersatzuu(2*i  ,j,k,6)))
        END DO
     END DO
  END DO
  PRINT *, par_rank, 'ALSO DIL VEL: MAX(ABS(du^d_i/dx_i)) = ', const
  END SUBROUTINE parf_checkdivg

  SUBROUTINE parf_checkdivgfull(ersatzuu)
  IMPLICIT NONE
  REAL(pr), INTENT(IN) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),3)
  INTEGER :: k, j, i
  REAL(pr) :: const, kmagE2
  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,nxyzs(3,1)
     DO j=1,nxyzs(2,1)
        DO i=1,nxyzs(1,1)/2
           const=MAX(const,ABS(kp11(2*i-1)*ersatzuu(2*i-1,j,k,1)+kp22(j)*ersatzuu(2*i-1,j,k,2)+kp33(k)*ersatzuu(2*i-1,j,k,3)))
           const=MAX(const,ABS(kp11(2*i  )*ersatzuu(2*i  ,j,k,1)+kp22(j)*ersatzuu(2*i  ,j,k,2)+kp33(k)*ersatzuu(2*i  ,j,k,3)))
        END DO
     END DO
  END DO
  PRINT *, par_rank, 'TEST VEL: MAX(ABS(du^s_i/dx_i)) = ', const
  END SUBROUTINE parf_checkdivgfull

  SUBROUTINE parf_velnorm(ersatzuu,numarr,ntot,KEval)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: numarr, ntot
  REAL(pr), INTENT(IN) :: KEval
  REAL(pr), INTENT(INOUT) :: ersatzuu(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),numarr)
  REAL(pr) :: ersatzsum(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
  INTEGER :: i
  REAL(pr) :: totval
  ersatzsum(:,:,:) = SUM(ersatzuu(:,:,:,:)**2,DIM=4)
  CALL mysumr(ersatzsum(:,:,:),totval)
  totval = totval/REAL(ntot,pr) !Take average value
  ersatzuu(:,:,:,:) = ersatzuu(:,:,:,:)*SQRT(KEval/totval)
  END SUBROUTINE parf_velnorm

  SUBROUTINE parf_Xfsmooth(ersatzuu,Nseq,alpht)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: Nseq
  REAL(pr), INTENT(INOUT) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),Nseq)
  REAL(pr), INTENT(IN) :: alpht
  INTEGER :: k, j, i, m
  REAL(pr) :: kmagE2
    DO k=1,nxyzs(3,1)
       DO j=1,nxyzs(2,1)
          DO i=1,nxyzs(1,1)/2
             DO m=1,Nseq
                kmagE2=(kp11(2*i-1)**2+kp22(j)**2+kp33(k)**2)*alpht
                ersatzuu(2*i-1,j,k,m)=EXP(-kmagE2)*ersatzuu(2*i-1,j,k,m)
                ersatzuu(2*i,j,k,m)  =EXP(-kmagE2)*ersatzuu(2*i,j,k,m)
             END DO
          END DO
       END DO
    END DO
  END SUBROUTINE parf_Xfsmooth

  SUBROUTINE parf_Xflat1D(ersatzn)
  IMPLICIT NONE
  REAL(pr), INTENT(INOUT) :: ersatzn(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
  INTEGER :: i, j, k  
   ersatzn(:,:,:) = 0.0_pr
   DO i=1,nxyzs(1,2)
    DO j=1,nxyzs(2,2)
     DO k=1,nxyzs(3,2)
        IF (ABS(REAL(myindy(i,j,k,1),pr)/REAL(nn1,pr)-0.5_pr) .GT. 0.25_pr) ersatzn(i,j,k) = 1.0_pr 
     END DO
    END DO
   END DO
  END SUBROUTINE parf_Xflat1D

  SUBROUTINE parf_Xspec(ersatzuu,Nseq,klo,khi)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: Nseq
  REAL(pr), INTENT(INOUT) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),Nseq)
  REAL(pr), INTENT(IN) :: klo, khi
  INTEGER :: k, j, i, m, knum, num, totnum, allnum, totallnum, numzeros, num2add
  REAL(pr) :: rad, sumn(Nseq+1), Cvals(Nseq), espec
  REAL(pr) :: kmag, const

  totnum = 0
  totallnum = 0
  !Imposing Spectrum on X
  DO knum = 0,kmax
    rad=REAL(knum,pr)
    num=0
    allnum=0
    sumn(:)=0.0_pr
    DO k=0,kmax
       DO j=0,kmax
          DO i=0,kmax
             kmag=SQRT(REAL(i**2+j**2+k**2,pr))
             IF (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr) THEN
                numzeros = 0
                IF (i==0) numzeros = numzeros + 1
                IF (j==0) numzeros = numzeros + 1
                IF (k==0) numzeros = numzeros + 1
                num2add = 2**(3-numzeros)
                allnum = allnum + num2add
             END IF
          END DO
       END DO
    END DO
    DO k=1,nxyzs(3,1)
       DO j=1,nxyzs(2,1)
          DO i=1,nxyzs(1,1)/2
             kmag=SQRT(kw11(2*i-1)**2+kw22(j)**2+kw33(k)**2)
             IF ((knum==0 .AND. kmag<=0.5_pr) .OR. (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr)) THEN
                IF (par_rank==0 .AND. i==1) THEN
                   num=num+1
                   DO m=1,Nseq
                      sumn(m)=sumn(m)+ersatzuu(2*i-1,j,k,m)**2+ersatzuu(2*i,j,k,m)**2 !Find kinetic energy in wavenumber shell
                   END DO
                ELSE
                   num=num+2
                   DO m=1,Nseq
                      sumn(m)=sumn(m)+2.0_pr*(ersatzuu(2*i-1,j,k,m)**2+ersatzuu(2*i,j,k,m)**2) !Find kinetic energy in wavenumber shell
                   END DO
                END IF
             END IF
          END DO
       END DO
    END DO
    CALL parallel_global_sum(INTEGER=num)
    IF (myverblev .GT. 0) PRINT *, par_rank, 'k-rad, num: ', knum, num, allnum
    totnum = totnum + num
    totallnum = totallnum + allnum 
    sumn(Nseq+1)=REAL(num,pr) !number of wavenumbers in shell
    DO m=1,Nseq
       CALL parallel_global_sum(REAL=sumn(m))
    END DO
    IF (sumn(Nseq+1)<0.5_pr) THEN
       sumn(1:Nseq)=1.0e10_pr
    END IF
    IF (spectype == 1) THEN
       DO m=1,Nseq
          Cvals(m)=2.0_pr*dfac*REAL(allnum,pr)/sumn(m)/volconst/((rad+0.5_pr)**dim-(rad-0.5_pr)**dim) !coefficient for specific shell
       END DO 
       IF (knum==0) THEN
          DO m=1,Nseq
             Cvals(m)=2.0_pr*dfac*REAL(allnum,pr)/sumn(m)/volconst/(0.5_pr)**dim !coefficient for specific shell
          END DO
       END IF
    ELSE
       DO m=1,Nseq
          Cvals(m)=2.0_pr*dfac/sumn(m)
       END DO 
    END IF
    IF (rad>=klo .AND. rad<=khi) THEN
       espec=1.0_pr
    ELSE
       espec=0.0_pr
    END IF
    DO k=1,nxyzs(3,1)
       DO j=1,nxyzs(2,1)
          DO i=1,nxyzs(1,1)/2
             kmag=SQRT(kw11(2*i-1)**2+kw22(j)**2+kw33(k)**2)
             IF ((knum==0 .AND. kmag<=0.5_pr) .OR. (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr)) THEN
                DO m=1,Nseq
                   ersatzuu(2*i-1,j,k,m)=ersatzuu(2*i-1,j,k,m)*SQRT(espec*Cvals(m))  !Normalize the shell values to obtain the imposed spectrum
                   ersatzuu(2*i  ,j,k,m)=ersatzuu(2*i  ,j,k,m)*SQRT(espec*Cvals(m))
                END DO
             END IF
          END DO
       END DO
    END DO
  END DO
  IF (myverblev .GT. 0) PRINT *, par_rank, 'totnum vs. Nglob:', totnum, (Nglob(1)-1)*Nglob(2)*Nglob(3), totallnum
  END SUBROUTINE parf_Xspec

  SUBROUTINE parf_velspec(ersatzuu,kcut,kpeak,erat)
  IMPLICIT NONE
  REAL(pr), INTENT(IN) :: kcut, kpeak, erat
  REAL(pr), INTENT(INOUT) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),6)
  INTEGER :: k, j, i, m, knum, num, totnum, allnum, totallnum, numzeros, num2add
  REAL(pr) :: rad, sumn(7), Cvals(6), espec
  REAL(pr) :: kmag, const

  totnum = 0
  totallnum = 0
  !Imposing Spectrum on velocity
  DO knum = 0,kmax
    rad=REAL(knum,pr)
    num=0
    allnum=0
    sumn(:)=0.0_pr
    DO k=0,kmax
       DO j=0,kmax
          DO i=0,kmax
             kmag=SQRT(REAL(i**2+j**2+k**2,pr))
             IF (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr) THEN
                numzeros = 0
                IF (i==0) numzeros = numzeros + 1
                IF (j==0) numzeros = numzeros + 1
                IF (k==0) numzeros = numzeros + 1
                num2add = 2**(3-numzeros)
                allnum = allnum + num2add
             END IF
          END DO
       END DO
    END DO
    DO k=1,nxyzs(3,1)
       DO j=1,nxyzs(2,1)
          DO i=1,nxyzs(1,1)/2
             kmag=SQRT(kw11(2*i-1)**2+kw22(j)**2+kw33(k)**2)
             IF ((knum==0 .AND. kmag<=0.5_pr) .OR. (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr)) THEN
                IF (par_rank==0 .AND. i==1) THEN
                   num=num+1
                   DO m=1,6
                      sumn(m)=sumn(m)+ersatzuu(2*i-1,j,k,m)**2+ersatzuu(2*i,j,k,m)**2 !Find kinetic energy in wavenumber shell
                   END DO
                ELSE
                   num=num+2
                   DO m=1,6
                      sumn(m)=sumn(m)+2.0_pr*(ersatzuu(2*i-1,j,k,m)**2+ersatzuu(2*i,j,k,m)**2) !Find kinetic energy in wavenumber shell
                   END DO
                END IF
             END IF
          END DO
       END DO
    END DO
    CALL parallel_global_sum(INTEGER=num)
    IF (myverblev .GT. 0) PRINT *, par_rank, 'k-rad, num: ', knum, num, allnum
    totnum = totnum + num
    totallnum = totallnum + allnum 
    sumn(1:3)=sumn(1)+sumn(2)+sumn(3) !Total kinetic energy in shell
    sumn(4:6)=sumn(4)+sumn(5)+sumn(6) 
    sumn(7)=REAL(num,pr) !number of wavenumbers in shell
    DO m=1,6
       CALL parallel_global_sum(REAL=sumn(m))
    END DO
    IF (sumn(7)<0.5_pr) THEN
       sumn(1:6)=1.0e10_pr
    END IF
    IF (spectype == 1) THEN
       DO m=1,6
          Cvals(m)=2.0_pr*dfac*REAL(allnum,pr)/sumn(m)/volconst/((rad+0.5_pr)**dim-(rad-0.5_pr)**dim) !coefficient for specific shell
       END DO 
       IF (knum==0) THEN
          DO m=1,6
             Cvals(m)=2.0_pr*dfac*REAL(allnum,pr)/sumn(m)/volconst/(0.5_pr)**dim !coefficient for specific shell
          END DO
       END IF
    ELSE
       DO m=1,6
          Cvals(m)=2.0_pr*dfac/sumn(m)
       END DO 
    END IF
    IF (rad>kcut) THEN
       Cvals(:)=0.0_pr
    END IF
    espec=rad**4/kpeak**5*EXP(-2.0_pr*(rad/kpeak)**2)/dfac !spectrum to be imposed
    DO k=1,nxyzs(3,1)
       DO j=1,nxyzs(2,1)
          DO i=1,nxyzs(1,1)/2
             kmag=SQRT(kw11(2*i-1)**2+kw22(j)**2+kw33(k)**2)
             IF ((knum==0 .AND. kmag<=0.5_pr) .OR. (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr)) THEN
                DO m=1,3
                   ersatzuu(2*i-1,j,k,m)  =ersatzuu(2*i-1,j,k,m)  *SQRT(espec*Cvals(m))  !Normalize the shell values to obtain the imposed spectrum
                   ersatzuu(2*i  ,j,k,m)  =ersatzuu(2*i  ,j,k,m)  *SQRT(espec*Cvals(m))
                   ersatzuu(2*i-1,j,k,m+3)=ersatzuu(2*i-1,j,k,m+3)*SQRT(espec*Cvals(m+3)*erat)
                   ersatzuu(2*i  ,j,k,m+3)=ersatzuu(2*i  ,j,k,m+3)*SQRT(espec*Cvals(m+3)*erat)
                END DO
             END IF
          END DO
       END DO
    END DO
  END DO
  IF (myverblev .GT. 0) PRINT *, par_rank, 'totnum vs. Nglob:', totnum, (Nglob(1)-1)*Nglob(2)*Nglob(3), totallnum
  END SUBROUTINE parf_velspec
 
  SUBROUTINE parf_writespecs(ersatzuu,ne_uu,specfilename,doingYspec)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: ne_uu
  REAL(pr), INTENT(IN) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),ne_uu)
  CHARACTER (LEN=64), INTENT(IN)  ::  specfilename
  LOGICAL, INTENT(IN) :: doingYspec
  REAL(pr) :: espec(kmax+1), kspec(kmax+1)
     CALL parf_getgenspec(ersatzuu,ne_uu,espec,kspec)
     IF (par_rank.EQ.0) THEN
        OPEN(unit=78,file=TRIM(specfilename))
        WRITE(78,*) kspec
        WRITE(78,*) espec
        CLOSE(78)
     END IF
     IF (doingYspec) THEN
        myYspec=espec
     ELSE
        myespec=espec
     END IF
     mykspec=kspec
  END SUBROUTINE parf_writespecs

  SUBROUTINE parf_getgenspec(ersatzuu,ne_uu,espec,kspec)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: ne_uu
  REAL(pr), INTENT(IN) :: ersatzuu(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),ne_uu)
  REAL(pr), INTENT(OUT) :: espec(kmax+1), kspec(kmax+1)
  INTEGER :: k, j, i, m, knum, num, totnum, allnum, numzeros, num2add
  REAL(pr) :: rad, sumn(ne_uu)
  REAL(pr) :: kmag, locespec, mynum

  totnum = 0
  DO knum = 0,kmax
    rad=REAL(knum,pr)
    num=0
    allnum=0
    sumn(:)=0.0_pr
    DO k=0,kmax
       DO j=0,kmax
          DO i=0,kmax
             kmag=SQRT(REAL(i**2+j**2+k**2,pr))
             IF (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr) THEN
                numzeros = 0
                IF (i==0) numzeros = numzeros + 1
                IF (j==0) numzeros = numzeros + 1
                IF (k==0) numzeros = numzeros + 1
                IF (numzeros == 0) num2add = 8
                IF (numzeros == 1) num2add = 4
                IF (numzeros == 2) num2add = 2
                IF (numzeros == 3) num2add = 1
                allnum = allnum + num2add
             END IF
          END DO
       END DO
    END DO
    DO k=1,nxyzs(3,1)
       DO j=1,nxyzs(2,1)
          DO i=1,nxyzs(1,1)/2
             kmag=SQRT(kw11(2*i-1)**2+kw22(j)**2+kw33(k)**2)
             IF ((knum==0 .AND. kmag<=0.5_pr) .OR. (kmag>rad-0.5_pr .AND. kmag<=rad+0.5_pr)) THEN
                IF (i==1) THEN
                   num=num+1
                   DO m=1,ne_uu
                      sumn(m)=sumn(m)+ersatzuu(2*i-1,j,k,m)**2+ersatzuu(2*i,j,k,m)**2 !Find kinetic energy in wavenumber shell
                   END DO
                ELSE
                   num=num+2
                   DO m=1,ne_uu
                      sumn(m)=sumn(m)+2.0_pr*(ersatzuu(2*i-1,j,k,m)**2+ersatzuu(2*i,j,k,m)**2) !Find kinetic energy in wavenumber shell
                   END DO
                END IF
             END IF
          END DO
       END DO
    END DO
    IF (myverblev .GT. 0) PRINT *, par_rank, 'k-rad, num: ', knum, num, allnum
    totnum = totnum + num
    locespec=SUM(sumn(:)) !Total kinetic energy in shell
    mynum=REAL(num,pr) !number of wavenumbers in shell
    CALL parallel_global_sum(REAL=locespec)
    CALL parallel_global_sum(REAL=mynum)
    IF (mynum<0.5_pr) THEN
       mynum=1.0
    END IF
    IF (spectype == 1) THEN
       locespec = volconst*((rad+0.5_pr)**dim-(rad-0.5_pr)**dim)*locespec/2.0_pr/mynum/dfac
       IF (knum==0) locespec = volconst*(0.5_pr)**dim*locespec/2.0_pr/mynum/dfac
    ELSE
       locespec = locespec/2.0_pr/dfac
    END IF
    kspec(knum+1) = rad*dfac
    espec(knum+1) = locespec 
    facspec(knum+1) = REAL(num,pr)/REAL(allnum,pr)
  END DO
  CALL parallel_global_sum(INTEGER=totnum)
  IF (myverblev .GT. 0) PRINT *, par_rank, 'totnum vs. Nglob:', totnum, (Nglob(1)-1)*Nglob(2)*Nglob(3)
  END SUBROUTINE parf_getgenspec

  SUBROUTINE getkps(mykp1,mykp2,mykp3)
  IMPLICIT NONE
  REAL(pr) :: mykp1(nxyzs(1,1)),mykp2(nxyzs(2,1)),mykp3(nxyzs(3,1))
     mykp1(:)=kp11(:)
     mykp2(:)=kp22(:)
     mykp3(:)=kp33(:)
  END SUBROUTINE getkps

  SUBROUTINE getks(mykw1,mykw2,mykw3)
  IMPLICIT NONE
  REAL(pr) :: mykw1(nxyzs(1,1)),mykw2(nxyzs(2,1)),mykw3(nxyzs(3,1))
     mykw1(:)=kw11(:)
     mykw2(:)=kw22(:)
     mykw3(:)=kw33(:)
  END SUBROUTINE getks

  SUBROUTINE getIDs(nlocal,myx,nns,lls,myID)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nlocal, nns(dim)
  REAL(pr), INTENT(IN) :: myx(nlocal,dim), lls(dim)
  INTEGER, INTENT(OUT) :: myID(nlocal)
  myID(:) = INT(myx(:,1)/lls(1)*REAL(nns(1),pr)) + (nns(1)+2)*INT(myx(:,2)/lls(2)*REAL(nns(2),pr)) + (nns(1)+2)*nns(2)*INT(myx(:,3)/lls(3)*REAL(nns(3),pr))
  END SUBROUTINE getIDs

  !real to fourier transform
  SUBROUTINE parrtoft(ersatzn,ersatzx)
    IMPLICIT NONE
    REAL (pr), INTENT(IN)  :: ersatzn(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
    REAL (pr)              :: ersatzy(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
    REAL (pr), INTENT(OUT) :: ersatzx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
    INTEGER itemp1,itemp2,jtemp1,jtemp2,ktemp1,ktemp2
    INTEGER i,j,k, isign
    REAL(pr)  workx(lotz*n1p)
    REAL(pr)  worky(lotz*n2d)
    REAL(pr)  workz(loty*n3d)
    REAL(pr)  ax(n1pp,lotz),ay(n2d,lotz),az(n3d,loty)
    ! Set direction of the fft
    isign=-1 
    ersatzy(:,:,:) = ersatzn(:,:,:)
    !	----------------------------------------------------
    !	transform in x-direction
    !       ~~~~~~~~~~~~~~~~~~~~~~~~
    !	-  send an entire slice of constant y at a time
    !	-  real to complex, but:
    !	-  comes back in real array, with real and imaginary
    !          parts alternating
    !	----------------------------------------------------
    DO j=1,nxyzs(2,2)
       DO k=1,nn3
          DO i=1,nn1
             ax(i,k)=ersatzy(i,j,k)
          ENDDO
          ax(n1p,k)=0.0D0
          ax(n1pp,k)=0.0D0
       ENDDO
       CALL fft991(ax,workx,trigsx,ifaxx,incx,jumpx,nn1,lotz,isign)
       DO k=1,nn3
          DO i=1,n1p
             ersatzy(i,j,k)  = ax(i,k)
          ENDDO
          ersatzy(n1pp,j,k)=0.0D0 !imaginary part of n/2 wave # is zero 
       ENDDO
    ENDDO
    CALL myremap(ersatzy,IDy,newprocy,2,1,ersatzx)
    !	-----------------------------------------------
    !	transform in y-direction
    !	~~~~~~~~~~~~~~~~~~~~~~~~
    !	-  send an entire slice of constant x at a time
    !	-  complex to complex
    !	-----------------------------------------------
    DO i=1,nxyzs(1,1)/2
       itemp1=2*(i-1)+1
       itemp2=itemp1+1
       DO k=1,nn3
          DO j=1,nn2
             jtemp1=2*(j-1)+1
             jtemp2=jtemp1+1
             ay(jtemp1,k)=ersatzx(itemp1,j,k)
             ay(jtemp2,k)=ersatzx(itemp2,j,k)
          ENDDO
       ENDDO
       CALL cfft99(ay,worky,trigsy,ifaxy,incy,jumpy,nn2,lotz,isign)
       DO k=1,nn3
          DO j=1,nn2
             jtemp1=2*(j-1)+1
             jtemp2=jtemp1+1
             ersatzx(itemp1,j,k)=ay(jtemp1,k)
             ersatzx(itemp2,j,k)=ay(jtemp2,k)
          ENDDO
       ENDDO
    ENDDO
    !	-----------------------------------------------
    !	transform in z-direction
    !	~~~~~~~~~~~~~~~~~~~~~~~~
    !	-  send an entire slice of constant x at a time
    !	-  complex to complex
    !	-----------------------------------------------
    DO i=1,nxyzs(1,1)/2
       itemp1=2*(i-1)+1
       itemp2=itemp1+1
       DO j=1,nn2
          DO k=1,nn3
             ktemp1=2*(k-1)+1
             ktemp2=ktemp1+1
             az(ktemp1,j)=ersatzx(itemp1,j,k)
             az(ktemp2,j)=ersatzx(itemp2,j,k) 
          ENDDO
       ENDDO
       CALL cfft99(az,workz,trigsz,ifaxz,incz,jumpz,nn3,loty,isign)
       DO j=1,nn2
          DO k=1,nn3
             ktemp1=2*(k-1)+1
             ktemp2=ktemp1+1
             ersatzx(itemp1,j,k)=az(ktemp1,j)
             ersatzx(itemp2,j,k)=az(ktemp2,j)
          ENDDO
       ENDDO
    ENDDO
    !	------------------------------
    !	normalize fourier coefficients
    !	------------------------------
    DO k=1,nn3
       DO j=1,nn2
          DO i=1,nxyzs(1,1)
             ersatzx(i,j,k)=ersatzx(i,j,k)/DBLE(nn2*nn3)
          ENDDO
       ENDDO
    ENDDO
    !setting oddball points to zero
    IF( zero_oddball .AND. nlocs(1).GT.0) then
       IF (par_rank .EQ. 0) ersatzx(2,1,1) = 0.0D0 !imaginary part of zero'th wave #
       ersatzx(:,n2hp,:) = 0.0D0 ! n/2 wave number
       ersatzx(:,:,n3hp) = 0.0D0 ! n/2 wave number
       !setting outlying points to zero
       IF (maxds(1,1)+1 .EQ. n1pp) ersatzx(nxyzs(1,1)-1,:,:) = 0.0D0 ! n/2 wave number in the x dir (real)
       IF (maxds(1,1)+1 .EQ. n1pp) ersatzx(nxyzs(1,1)  ,:,:) = 0.0D0 ! n/2 wave number in the x dir (imaginary)
    ENDIF
  END SUBROUTINE parrtoft

  !-------------------------
  !fourier to REAL(pr) transform
  !-------------------------
  SUBROUTINE parftort(ersatzn,ersatzy)
    IMPLICIT NONE
    REAL (pr), INTENT(OUT) :: ersatzy(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
    REAL (pr), INTENT(IN)  :: ersatzn(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
    REAL (pr)              :: ersatzx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1))
    INTEGER itemp1,itemp2,jtemp1,jtemp2,ktemp1,ktemp2
    INTEGER i,j,k, isign
    REAL(pr)  workx(lotz*n1p)
    REAL(pr)  worky(lotz*n2d)
    REAL(pr)  workz(loty*n3d)
    REAL(pr)  ax(n1pp,lotz),ay(n2d,lotz),az(n3d,loty)
    ! Set direction of the fft
    isign=1 
    ersatzx(:,:,:) = ersatzn(:,:,:)
    IF( zero_oddball .AND. nlocs(1).GT.0) then
       IF (par_rank .EQ. 0) ersatzx(2,1,1) = 0.0D0 !imaginary part of zero'th wave #
       ersatzx(:,n2hp,:) = 0.0D0 ! n/2 wave number
       ersatzx(:,:,n3hp) = 0.0D0 ! n/2 wave number
       !setting outlying points to zero
       IF (maxds(1,1)+1 == n1pp) ersatzx(nxyzs(1,1)-1,:,:) = 0.0D0 ! n/2 wave number in the x dir (real)
       IF (maxds(1,1)+1 == n1pp) ersatzx(nxyzs(1,1)  ,:,:) = 0.0D0 ! n/2 wave number in the x dir (imaginary)
    ENDIF
    !	-----------------------------------------------
    !	transform in z-direction
    !	~~~~~~~~~~~~~~~~~~~~~~~~
    !	-  send an entire slice of constant x at a time
    !	-  complex to complex
    !	-----------------------------------------------
    DO i=1,nxyzs(1,1)/2
       itemp1=2*(i-1)+1
       itemp2=itemp1+1
       DO j=1,nn2
          DO k=1,nn3
             ktemp1=2*(k-1)+1
             ktemp2=ktemp1+1
             az(ktemp1,j)=ersatzx(itemp1,j,k)
             az(ktemp2,j)=ersatzx(itemp2,j,k)
          ENDDO
       ENDDO
       CALL cfft99(az,workz,trigsz,ifaxz,incz,jumpz,nn3,loty,isign)           
       DO j=1,nn2
          DO k=1,nn3
             ktemp1=2*(k-1)+1
             ktemp2=ktemp1+1
             ersatzx(itemp1,j,k)=az(ktemp1,j)
             ersatzx(itemp2,j,k)=az(ktemp2,j)
          ENDDO
       ENDDO
    ENDDO
    !	-----------------------------------------------
    !	transform in y-direction
    !	~~~~~~~~~~~~~~~~~~~~~~~~
    !	-  send an entire slice of constant x at a time
    !	-  complex to complex
    !	-----------------------------------------------
    DO i=1,nxyzs(1,1)/2
       itemp1=2*(i-1)+1
       itemp2=itemp1+1
       DO k=1,nn3
          DO j=1,nn2
             jtemp1=2*(j-1)+1
             jtemp2=jtemp1+1
             ay(jtemp1,k)=ersatzx(itemp1,j,k)
             ay(jtemp2,k)=ersatzx(itemp2,j,k)
          ENDDO
       ENDDO
       CALL cfft99(ay,worky,trigsy,ifaxy,incy,jumpy,nn2,lotz,isign)        
       DO k=1,nn3
          DO j=1,nn2
             jtemp1=2*(j-1)+1
             jtemp2=jtemp1+1
             ersatzx(itemp1,j,k)=ay(jtemp1,k)
             ersatzx(itemp2,j,k)=ay(jtemp2,k)
          ENDDO
       ENDDO
    ENDDO
    CALL myremap(ersatzx,IDx,newprocx,1,2,ersatzy)
    !	----------------------------------------------------
    !	transform in x-direction
    !       ~~~~~~~~~~~~~~~~~~~~~~~~
    !	-  send an entire slice of constant y at a time
    !	-  complex to real
    !	----------------------------------------------------
    DO j=1,nxyzs(2,2)
       DO k=1,nn3
          DO i=1,n1p
             ax(i,k)=ersatzy(i,j,k)
          ENDDO
          ax(n1pp,k)=0.0D0
       ENDDO
       CALL fft991(ax,workx,trigsx,ifaxx,incx,jumpx,nn1,lotz,isign)          
       DO k=1,nn3
          DO i=1,n1pp
             ersatzy(i,j,k)=ax(i,k)
          ENDDO
       ENDDO
    ENDDO
    ! Now we are in real space so we zero out the points outside the n1xn2xn3 grid
    ! setting outlying points to zero
    ersatzy(n1p,:,:) = 0.0D0 
    ersatzy(n1pp,:,:) = 0.0D0
   END SUBROUTINE parftort

   SUBROUTINE myshare(ushare,nshare,IDshare,ne_both,uhave)
    IMPLICIT NONE
    INTEGER,  INTENT(IN) :: nshare, ne_both
    REAL(pr), INTENT(INOUT), DIMENSION(nshare,ne_both) :: ushare
    INTEGER,  INTENT(IN), DIMENSION(nshare) :: IDshare
    REAL(pr), INTENT(IN), DIMENSION(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),ne_both) :: uhave

    INTEGER,  DIMENSION(nshare) :: indneed
    INTEGER :: mpibuf(1)
    INTEGER,  DIMENSION(par_size) :: mynum2recv, num2getback
    INTEGER,  DIMENSION(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)) :: myind
    LOGICAL,  DIMENSION(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)) :: mymask
    INTEGER :: i, j, ii, jj, kk
    INTEGER,  DIMENSION(:), ALLOCATABLE :: IDgive, indgive, IDneed
    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: ugive, uneed
    REAL(pr), DIMENSION(:), ALLOCATABLE :: ugiveone
    INTEGER :: num2giveback, indi, keyind, keyi, keyj, keyk, nneed, allnneed

    DO kk=1,nxyzs(3,2)
     DO jj=1,nxyzs(2,2)
      DO ii=1,nxyzs(1,2)
       myind(ii,jj,kk) = ii + nxyzs(1,2)*(jj-1) + nxyzs(1,2)*nxyzs(2,2)*(kk-1)
      END DO
     END DO
    END DO

    nneed=0
    DO i=1,nshare
       mymask = (IDshare(i).EQ.IDy(:,:,:))
       IF (COUNT(mymask).EQ.1) THEN
          keyind = MAXVAL(myind,mymask)
          keyk = keyind/(nxyzs(1,2)*nxyzs(2,2)) + 1
          keyj = (keyind - nxyzs(1,2)*nxyzs(2,2)*(keyk-1))/nxyzs(1,2) + 1
          keyi = keyind - nxyzs(1,2)*(nxyzs(2,2)*(keyk-1) + (keyj-1))
          DO jj=1,ne_both
             ushare(i,jj) = uhave(keyi,keyj,keyk,jj)
          END DO
       ELSEIF (COUNT(mymask)==0) THEN
          nneed=nneed+1
          indneed(nneed) = i
       ELSE
          PRINT *, par_rank, 'ERROR WITH IDs!!!  NOW STOPPING...'
          CALL parallel_finalize
          STOP
       END IF
    END DO
    IF (myverblev>0) PRINT *, par_rank, 'STILL NEED: ', nneed
    allnneed=nneed
    CALL parallel_global_sum(INTEGER=allnneed)
    IF (allnneed.GT.0) THEN
       IF (myverblev.GT.0) PRINT *, par_rank, nneed, 'NEED HELP FILLING'
       IF (ALLOCATED(IDneed)) DEALLOCATE(IDneed)
       ALLOCATE(IDneed(nneed))
       IF (ALLOCATED(uneed)) DEALLOCATE(uneed)
       ALLOCATE(uneed(nneed,ne_both))
       DO i=1,nneed
          IDneed(i) = IDshare(indneed(i))
       END DO

       mynum2recv(par_rank+1) = nneed
       mpibuf(1) = nneed
       DO i=1,par_size
          IF (i == (par_rank+1)) THEN
             DO j=1,par_size
                IF (i.ne.j) CALL mympi_intsend(mpibuf, 1, j-1, i)
             END DO
          ELSE
             CALL mympi_intrecv(mynum2recv(i), 1, i-1, i)
          END IF
       END DO

       IF (ALLOCATED(IDgive)) DEALLOCATE(IDgive)
       ALLOCATE(IDgive(MAXVAL(mynum2recv)))
       IF (ALLOCATED(indgive)) DEALLOCATE(indgive)
       ALLOCATE(indgive(MAXVAL(mynum2recv)))
       IF (ALLOCATED(ugive)) DEALLOCATE(ugive)
       ALLOCATE(ugive(MAXVAL(mynum2recv),ne_both))
       IF (ALLOCATED(ugiveone)) DEALLOCATE(ugiveone)
       ALLOCATE(ugiveone(MAXVAL(mynum2recv)))
 
       num2getback(par_rank+1) = 0
       DO i=1,par_size
          IF (i == (par_rank+1)) THEN
             DO j=1,par_size
                IF (i.ne.j) CALL mympi_intsend(IDneed, nneed, j-1, j)
             END DO
             DO j=1,par_size
                IF (i.ne.j) CALL mympi_intrecv(num2getback(j), 1, j-1, j+par_size)
             END DO
             IF (myverblev>0) PRINT *, par_rank, 'GB', num2getback
             DO j=1,par_size
                IF ( (i.ne.j) .AND. (num2getback(j)>0) ) THEN
                   CALL mympi_intrecv(indgive(1:num2getback(j)), num2getback(j), j-1, j+2*par_size)
                   DO jj=1,ne_both
                      CALL mympi_dblrecv(ugiveone(1:num2getback(j)), num2getback(j), j-1, j+(2+jj)*par_size)
                      ugive(1:num2getback(j),jj) = ugiveone(1:num2getback(j))
                   END DO
                   DO ii=1,num2getback(j)
                      uneed(indgive(ii),:) = ugive(ii,:)
                   END DO
                END IF
             END DO
          ELSE
             CALL mympi_intrecv(IDgive(1:mynum2recv(i)), mynum2recv(i), i-1, par_rank+1)
             num2giveback = 0
             indi = 0
             DO ii=1,mynum2recv(i)
                mymask=(IDgive(ii).EQ.IDy(:,:,:))
                IF (COUNT(mymask)==1) THEN
                   num2giveback = num2giveback + 1
                   keyind = MAXVAL(myind,mymask)
                   keyk = keyind/(nxyzs(1,2)*nxyzs(2,2)) + 1
                   keyj = (keyind - nxyzs(1,2)*nxyzs(2,2)*(keyk-1))/nxyzs(1,2) + 1
                   keyi = keyind - nxyzs(1,2)*(nxyzs(2,2)*(keyk-1) + (keyj-1))
                   DO jj=1,ne_both
                      ugive(num2giveback,jj) = uhave(keyi,keyj,keyk,jj)
                   END DO
                   indgive(num2giveback) = ii
                ELSEIF (COUNT(mymask)==0) THEN
                   indi=indi+1
                ELSE
                   PRINT *, par_rank, 'ERROR WITH IDs!!!  NOW STOPPING...'
                   CALL parallel_finalize
                   STOP
                END IF
             END DO
             mpibuf(1)=num2giveback
             CALL mympi_intsend(mpibuf, 1, i-1, par_rank+1+par_size)
             IF (num2giveback > 0) THEN
                CALL mympi_intsend(indgive(1:num2giveback), num2giveback, i-1, par_rank+1+2*par_size)
                DO jj=1,ne_both
                   ugiveone(1:num2giveback) = ugive(1:num2giveback,jj)
                   CALL mympi_dblsend(ugiveone(1:num2giveback), num2giveback, i-1, par_rank+1+(2+jj)*par_size)
                END DO
             END IF
          END IF
       END DO
       DO i=1,nneed
          ushare(indneed(i),:) = uneed(i,:)
       END DO
    ELSE
       IF (myverblev.GT.0) PRINT *, par_rank, 'NO HELP FILLING' 
    END IF
   END SUBROUTINE myshare

   SUBROUTINE myshare_inv(ushare,nshare,IDshare,ne_both,uhave)
    IMPLICIT NONE
    INTEGER,  INTENT(IN) :: nshare, ne_both
    REAL(pr), INTENT(IN), DIMENSION(nshare,ne_both) :: ushare
    INTEGER,  INTENT(IN), DIMENSION(nshare) :: IDshare
    REAL(pr), INTENT(OUT), DIMENSION(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),ne_both) :: uhave

    INTEGER,  DIMENSION(nshare) :: indneed
    INTEGER :: mpibuf(1)
    INTEGER,  DIMENSION(par_size) :: mynum2recv, num2getback
    INTEGER,  DIMENSION(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)) :: myind
    LOGICAL,  DIMENSION(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)) :: mymask
    INTEGER :: i, j, ii, jj, kk
    INTEGER,  DIMENSION(:), ALLOCATABLE :: IDgive, IDneed
    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: ugive, uneed
    REAL(pr), DIMENSION(:), ALLOCATABLE :: ugiveone
    INTEGER :: num2giveback, indi, keyind, keyi, keyj, keyk, nneed, allnneed
    INTEGER, DIMENSION(par_size) :: ngive, allngive

    DO kk=1,nxyzs(3,2)
     DO jj=1,nxyzs(2,2)
      DO ii=1,nxyzs(1,2)
       myind(ii,jj,kk) = ii + nxyzs(1,2)*(jj-1) + nxyzs(1,2)*nxyzs(2,2)*(kk-1)
      END DO
     END DO
    END DO

    nneed=0
    ngive(:) = 0
    DO i=1,nshare
       mymask = (IDshare(i).EQ.IDy(:,:,:))
       IF (COUNT(mymask).EQ.1) THEN
          keyind = MAXVAL(myind,mymask)
          keyk = keyind/(nxyzs(1,2)*nxyzs(2,2)) + 1
          keyj = (keyind - nxyzs(1,2)*nxyzs(2,2)*(keyk-1))/nxyzs(1,2) + 1
          keyi = keyind - nxyzs(1,2)*(nxyzs(2,2)*(keyk-1) + (keyj-1))
          DO jj=1,ne_both
             uhave(keyi,keyj,keyk,jj) = ushare(i,jj) 
          END DO
       ELSEIF (COUNT(mymask)==0) THEN
          nneed=nneed+1
          indneed(nneed) = i
       ELSE
          PRINT *, par_rank, 'ERROR WITH IDs!!!  NOW STOPPING...'
          CALL parallel_finalize
          STOP
       END IF
    END DO
    IF (myverblev>0) PRINT *, par_rank, 'STILL NEED: ', nneed
    allnneed=nneed
    CALL parallel_global_sum(INTEGER=allnneed)
    IF (allnneed.GT.0) THEN
       IF (myverblev.GT.0) PRINT *, par_rank, nneed, 'NEED HELP FILLING'
       IF (ALLOCATED(IDneed)) DEALLOCATE(IDneed)
       ALLOCATE(IDneed(nneed))
       IF (ALLOCATED(uneed)) DEALLOCATE(uneed)
       ALLOCATE(uneed(nneed,ne_both))
       DO i=1,nneed
          IDneed(i) = IDshare(indneed(i))
          uneed(i,:) = ushare(indneed(i),:)
       END DO

       mynum2recv(par_rank+1) = nneed
       mpibuf(1) = nneed
       DO i=1,par_size
          IF (i == (par_rank+1)) THEN
             DO j=1,par_size
                IF (i.ne.j) CALL mympi_intsend(mpibuf, 1, j-1, i)
             END DO
          ELSE
             CALL mympi_intrecv(mynum2recv(i), 1, i-1, i)
          END IF
       END DO

       IF (ALLOCATED(IDgive)) DEALLOCATE(IDgive)
       ALLOCATE(IDgive(MAXVAL(mynum2recv)))
       IF (ALLOCATED(ugive)) DEALLOCATE(ugive)
       ALLOCATE(ugive(MAXVAL(mynum2recv),ne_both))
       IF (ALLOCATED(ugiveone)) DEALLOCATE(ugiveone)
       ALLOCATE(ugiveone(MAXVAL(mynum2recv)))
 
       num2getback(par_rank+1) = 0
       DO i=1,par_size
          IF (i == (par_rank+1)) THEN
             DO j=1,par_size
                IF (i.ne.j) THEN
                   CALL mympi_intsend(IDneed, nneed, j-1, j)
                   DO jj=1,ne_both
                      ugiveone(1:nneed) = uneed(1:nneed,jj)
                      CALL mympi_dblsend(ugiveone(1:nneed), nneed, j-1, j+jj*par_size)
                   END DO
                END IF
             END DO
          ELSE
             CALL mympi_intrecv(IDgive(1:mynum2recv(i)), mynum2recv(i), i-1, par_rank+1)
             DO jj=1,ne_both
                CALL mympi_dblrecv(ugiveone(1:mynum2recv(i)), mynum2recv(i), i-1, par_rank+1+jj*par_size)
                ugive(1:mynum2recv(i),jj) = ugiveone(1:mynum2recv(i))
             END DO
             DO ii=1,mynum2recv(i)
                mymask = (IDgive(ii).EQ.IDy(:,:,:))
                IF (COUNT(mymask).EQ.1) THEN
                   keyind = MAXVAL(myind,mymask)
                   keyk = keyind/(nxyzs(1,2)*nxyzs(2,2)) + 1
                   keyj = (keyind - nxyzs(1,2)*nxyzs(2,2)*(keyk-1))/nxyzs(1,2) + 1
                   keyi = keyind - nxyzs(1,2)*(nxyzs(2,2)*(keyk-1) + (keyj-1))
                   DO jj=1,ne_both
                      uhave(keyi,keyj,keyk,jj) = ugive(ii,jj) 
                   END DO
                   ngive(i)=ngive(i)+1
                ELSEIF (COUNT(mymask).NE.0) THEN
                   PRINT *, par_rank, 'ERROR WITH IDs!!!  NOW STOPPING...'
                   CALL parallel_finalize
                   STOP
                END IF
             END DO
          END IF
       END DO
       allngive(:)=ngive(:)
       DO ii=1,par_size
          CALL parallel_global_sum(INTEGER=allngive(ii))
          IF (myverblev>0 .AND. par_rank==0) PRINT *, 'IN myshare_inv; ngive, nneed:', allngive(ii), mynum2recv(ii) 
       END DO
       IF (MAXVAL(ABS(allngive(:)-mynum2recv(:)))>0) THEN
          PRINT *, 'PROBLEM WITH NGIVE!!!'
          CALL parallel_finalize
          STOP
       END IF
    ELSE
       IF (myverblev.GT.0) PRINT *, par_rank, 'NO HELP FILLING' 
    END IF
   END SUBROUTINE myshare_inv

   SUBROUTINE myremap(uuinn,IDinn,newproc,dir,dirout,uuout)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir, dirout
    REAL(pr), INTENT(IN) , DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir)) :: uuinn
    INTEGER,  INTENT(IN) , DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir)) :: IDinn
    INTEGER,  INTENT(IN) , DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir)) :: newproc
    REAL(pr), INTENT(OUT), DIMENSION(nxyzs(1,dirout),nxyzs(2,dirout),nxyzs(3,dirout)) :: uuout

    INTEGER :: i, j, ii, jj, kk
    INTEGER :: iter
    LOGICAL, DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir)) :: sendit
    REAL(pr), DIMENSION(nlocs(dir)) :: uutmp
    INTEGER,  DIMENSION(nlocs(dir)) :: IDtmp
    REAL(pr), DIMENSION(nlocs(dirout)) :: uunew
    INTEGER,  DIMENSION(nlocs(dirout)) :: IDnew
    INTEGER,  DIMENSION(nlocs(dirout),3) :: myindnew
    IF (dirout .NE. (MOD(dir,2)+1)) THEN
       PRINT *, par_rank, 'INCORRECT dir AND dirout COMBO IN MYREMAP'
       CALL parallel_finalize
       STOP
    END IF
    DO i=1,par_size
       IF (i .EQ. (par_rank+1)) THEN
          DO j=1,par_size
             IF(num2send(j,dir).GT.0) THEN
                sendit(:,:,:) = (newproc(:,:,:) .EQ. (j-1))
                iter = 1 
                DO kk=1,nxyzs(3,dir)
                 DO jj=1,nxyzs(2,dir)
                  DO ii=1,nxyzs(1,dir)
                   IF (sendit(ii,jj,kk)) THEN
                      uutmp(iter) = uuinn(ii,jj,kk)
                      IDtmp(iter) = IDinn(ii,jj,kk)
                      iter = iter + 1
                   END IF 
                  END DO
                 END DO
                END DO
                IF (iter-1 .NE. num2send(j,dir)) THEN
                   PRINT *, 'WHOA!!! MISTAKE!!! iter not equal to num2send... duh... STOPPING!!!', iter-1, num2send(j,dir)
                   CALL parallel_finalize
                   STOP
                END IF
                IF (i.EQ.j) THEN
                   uunew((acc2recv(j,dir)+1):acc2recv(j+1,dir)) = uutmp(1:num2send(j,dir))
                   IDnew((acc2recv(i,dir)+1):acc2recv(i+1,dir)) = IDtmp(1:num2send(j,dir))
                ELSE
                   CALL mympi_dblsend(uutmp(1:num2send(j,dir)), num2send(j,dir), j-1, i)
                   CALL mympi_intsend(IDtmp(1:num2send(j,dir)), num2send(j,dir), j-1, i+par_size)
                END IF
             END IF
          END DO
       ELSE
          IF (num2recv(i,dir).GT.0) CALL mympi_dblrecv(uunew((acc2recv(i,dir)+1):acc2recv(i+1,dir)), num2recv(i,dir), i-1, i)
          IF (num2recv(i,dir).GT.0) CALL mympi_intrecv(IDnew((acc2recv(i,dir)+1):acc2recv(i+1,dir)), num2recv(i,dir), i-1, i+par_size)
       END IF
    END DO
    CALL myind_vec(myindnew,IDnew,dirout)
    DO i=1,dim
       myindnew(:,i) = myindnew(:,i) - minds(i,dirout) + 1
    END DO
    DO i=1,nlocs(dirout)
       uuout(myindnew(i,1),myindnew(i,2),myindnew(i,3)) = uunew(i) 
    END DO
   END SUBROUTINE myremap

   SUBROUTINE mysumr(ersatzn,outsum)
    IMPLICIT NONE
    REAL(pr), INTENT(IN) :: ersatzn(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
    REAL(pr), INTENT(OUT) :: outsum
    INTEGER :: ii, jj, kk
    outsum = SUM(ersatzn,MASK=mymasky)
    CALL parallel_global_sum(REAL=outsum)
   END SUBROUTINE mysumr

   SUBROUTINE myminr(ersatzn,outmin)
    IMPLICIT NONE
    REAL(pr), INTENT(IN) :: ersatzn(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
    REAL(pr), INTENT(OUT) :: outmin
    INTEGER :: ii, jj, kk
    outmin = MINVAL(ersatzn,MASK=mymasky)
    CALL parallel_global_sum(REALMINVAL=outmin)
   END SUBROUTINE myminr

   SUBROUTINE mymaxr(ersatzn,outmax)
    IMPLICIT NONE
    REAL(pr), INTENT(IN) :: ersatzn(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2))
    REAL(pr), INTENT(OUT) :: outmax
    INTEGER :: ii, jj, kk
    outmax = MAXVAL(ersatzn,MASK=mymasky)
    CALL parallel_global_sum(REALMAXVAL=outmax)
   END SUBROUTINE mymaxr

   SUBROUTINE myind_init(myind,myID,dir)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir
    INTEGER, INTENT(IN), DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir)) :: myID
    INTEGER, INTENT(OUT), DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir),3) :: myind
    myind(:,:,:,3) = myID(:,:,:)/(Nglob(1)*Nglob(2))
    myind(:,:,:,2) = (myID(:,:,:) - Nglob(1)*Nglob(2)*myind(:,:,:,3))/Nglob(1)
    myind(:,:,:,1) = myID(:,:,:) - Nglob(1)*Nglob(2)*myind(:,:,:,3) - Nglob(1)*myind(:,:,:,2)
   END SUBROUTINE myind_init

   SUBROUTINE myind_vec(myind,myID,dir)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir
    INTEGER, INTENT(IN), DIMENSION(nlocs(dir)) :: myID
    INTEGER, INTENT(OUT), DIMENSION(nlocs(dir),3) :: myind
    myind(:,3) = myID(:)/(Nglob(1)*Nglob(2))
    myind(:,2) = (myID(:) - Nglob(1)*Nglob(2)*myind(:,3))/Nglob(1)
    myind(:,1) = myID(:) - Nglob(1)*Nglob(2)*myind(:,3) - Nglob(1)*myind(:,2)
   END SUBROUTINE myind_vec

   SUBROUTINE myID_init(myID,dir)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dir
    INTEGER, INTENT(OUT), DIMENSION(nxyzs(1,dir),nxyzs(2,dir),nxyzs(3,dir)) :: myID
    INTEGER :: ii, jj, kk
    DO kk=1,nxyzs(3,dir)
     DO jj=1,nxyzs(2,dir)
      DO ii=1,nxyzs(1,dir)
       myID(ii,jj,kk) = (ii+minds(1,dir)-1) + Nglob(1)*(jj+minds(2,dir)-1) + Nglob(1)*Nglob(2)*(kk+minds(3,dir)-1)
      END DO
     END DO
    END DO
   END SUBROUTINE myID_init

   SUBROUTINE myremap_init()
    IMPLICIT NONE
    INTEGER :: i, j, dir
    INTEGER, DIMENSION(par_size+1) :: begplane
    INTEGER, DIMENSION(par_size) :: numplanes
    INTEGER :: myN123, myN3, myN3h, bonus
    REAL(pr), DIMENSION(:,:,:), ALLOCATABLE :: tempuse
    myN123 = PRODUCT(Nglob(:))
    DO dir=1,2
       myN3 = Nglob(dir)
       IF (dir == 1) THEN
          myN3h = myN3/2
          numplanes(:) = myN3h/par_size
          bonus = myN3h - par_size*numplanes(1)
          IF (bonus .GT. 0) numplanes(1:bonus) = numplanes(1:bonus) + 1
          numplanes(:) = numplanes(:)*2
       ELSE
          numplanes(:) = myN3/par_size
          bonus = myN3 - par_size*numplanes(1)
          IF (bonus > 0) numplanes(1:bonus) = numplanes(1:bonus) + 1
       END IF
       begplane(1) = 0
       DO i=1,par_size
          begplane(i+1) = begplane(i) + numplanes(i)
       END DO
       allminds(dir,:,dir) = begplane(1:par_size)
       allmaxds(dir,:,dir) = begplane(2:par_size+1) - 1
       DO i=1,dim
          IF (i .ne. dir) THEN
             allminds(i,:,dir) = 0
             allmaxds(i,:,dir) = Nglob(i) - 1
          END IF
       END DO
       minds(:,dir) = allminds(:,par_rank+1,dir)
       maxds(:,dir) = allmaxds(:,par_rank+1,dir)
    END DO
    nxyzs(:,:) = maxds(:,:) - minds(:,:) + 1
    DO dir=1,2
       nlocs(dir) = PRODUCT(nxyzs(:,dir))
    END DO

    IF (ALLOCATED(IDx)) DEALLOCATE(IDx)
    IF (ALLOCATED(IDy)) DEALLOCATE(IDy)
    ALLOCATE(IDx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1)))
    ALLOCATE(IDy(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)))
    CALL myID_init(IDx,1)
    CALL myID_init(IDy,2)

    IF (ALLOCATED(myindx)) DEALLOCATE(myindx)
    IF (ALLOCATED(myindy)) DEALLOCATE(myindy)
    ALLOCATE(myindx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),3))
    ALLOCATE(myindy(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),3))
    CALL myind_init(myindx,IDx,1)
    CALL myind_init(myindy,IDy,2)

    IF (ALLOCATED(mymaskx)) DEALLOCATE(mymaskx)
    IF (ALLOCATED(mymasky)) DEALLOCATE(mymasky)
    ALLOCATE(mymaskx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1)))
    ALLOCATE(mymasky(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)))
    mymaskx = (myindx(:,:,:,1) < nn1) .AND. (myindx(:,:,:,2) < nn2) .AND. (myindx(:,:,:,3) < nn3)
    mymasky = (myindy(:,:,:,1) < nn1) .AND. (myindy(:,:,:,2) < nn2) .AND. (myindy(:,:,:,3) < nn3)

    IF (ALLOCATED(newprocx)) DEALLOCATE(newprocx)
    IF (ALLOCATED(newprocy)) DEALLOCATE(newprocy)
    ALLOCATE(newprocx(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1)))
    ALLOCATE(newprocy(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)))

    IF (ALLOCATED(tempuse)) DEALLOCATE(tempuse)
    ALLOCATE(tempuse(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1)))
    newprocx(:,:,:) = 0
    DO i=1,par_size
       tempuse(:,:,:) = 1.0_pr
       newprocx(:,:,:) = newprocx(:,:,:) + (i-1) * &
                          INT((SIGN(tempuse(:,:,:),(REAL(myindx(:,:,:,1)-allminds(1,i,2),pr)+0.5_pr) * (REAL(allmaxds(1,i,2)-myindx(:,:,:,1),pr)+0.5_pr))+1.0_pr)/2.0_pr) &
                         *INT((SIGN(tempuse(:,:,:),(REAL(myindx(:,:,:,2)-allminds(2,i,2),pr)+0.5_pr) * (REAL(allmaxds(2,i,2)-myindx(:,:,:,2),pr)+0.5_pr))+1.0_pr)/2.0_pr) &
                         *INT((SIGN(tempuse(:,:,:),(REAL(myindx(:,:,:,3)-allminds(3,i,2),pr)+0.5_pr) * (REAL(allmaxds(3,i,2)-myindx(:,:,:,3),pr)+0.5_pr))+1.0_pr)/2.0_pr)
    END DO

    IF (ALLOCATED(tempuse)) DEALLOCATE(tempuse)
    ALLOCATE(tempuse(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2)))
    newprocy(:,:,:) = 0
    DO i=1,par_size
       tempuse(:,:,:) = 1.0_pr
       newprocy(:,:,:) = newprocy(:,:,:) + (i-1) * &
                          INT((SIGN(tempuse(:,:,:),(REAL(myindy(:,:,:,1)-allminds(1,i,1),pr)+0.5_pr) * (REAL(allmaxds(1,i,1)-myindy(:,:,:,1),pr)+0.5_pr))+1.0_pr)/2.0_pr) &
                         *INT((SIGN(tempuse(:,:,:),(REAL(myindy(:,:,:,2)-allminds(2,i,1),pr)+0.5_pr) * (REAL(allmaxds(2,i,1)-myindy(:,:,:,2),pr)+0.5_pr))+1.0_pr)/2.0_pr) &
                         *INT((SIGN(tempuse(:,:,:),(REAL(myindy(:,:,:,3)-allminds(3,i,1),pr)+0.5_pr) * (REAL(allmaxds(3,i,1)-myindy(:,:,:,3),pr)+0.5_pr))+1.0_pr)/2.0_pr)
    END DO

    DO i=1,par_size
       num2send(i,1) = COUNT(newprocx(:,:,:) == (i-1))
       num2send(i,2) = COUNT(newprocy(:,:,:) == (i-1))
    END DO
    num2recv(par_rank+1,:) = num2send(par_rank+1,:)
    DO i=1,par_size
       IF (i == (par_rank+1)) THEN
          DO j=1,par_size
             IF (i.ne.j) CALL mympi_intsend(num2send(j,:), 2, j-1, i)
          END DO
       ELSE
          CALL mympi_intrecv(num2recv(i,:), 2, i-1, i)
       END IF
    END DO

    acc2send(1,:) = 0
    acc2recv(1,:) = 0
    DO i=1,par_size
       acc2send(i+1,:) = acc2send(i,:) + num2send(i,:)
       acc2recv(i+1,:) = acc2recv(i,:) + num2recv(i,:)
    END DO

    IF (myverblev.GT.1) THEN
       DO i=1,2
          PRINT *, par_rank, i, 'S ', num2send(:,i)
          PRINT *, par_rank, i, 'R ', num2recv(:,i)
          PRINT *, par_rank, i, 'AS', acc2send(:,i)
          PRINT *, par_rank, i, 'AR', acc2recv(:,i)
          PRINT *, par_rank, i, 'NB', SUM(num2send(:,i)), nlocs(i)
          PRINT *, par_rank, i, 'NA', SUM(num2recv(:,i)), nlocs(i)
       END DO
    END IF   
   END SUBROUTINE myremap_init

   SUBROUTINE my_trb_stats( ersatzuur, visc, Ydff, outputfile, print_stats)
   ! ersatzuur    - Input velocity field in real space
   ! viscr        - average viscosity (input)
   ! outputfile   - output file name  
   ! print_stats  - if true the statistics are printed to stdout
      IMPLICIT NONE
      REAL (pr), INTENT(IN) :: ersatzuur(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),3)
      REAL (pr), INTENT(IN) :: visc, Ydff
      CHARACTER (LEN=*), INTENT (IN) ::  outputfile
      LOGICAL, INTENT (IN) ::  print_stats

      REAL (pr) :: ersatzuuf(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),3)
      REAL (pr) :: ersatzuur2(nxyzs(1,2),nxyzs(2,2),nxyzs(3,2),3)
      REAL (pr) :: ersatzuuf2(nxyzs(1,1),nxyzs(2,1),nxyzs(3,1),3)

      REAL (pr) :: int_length, numpts
      REAL (pr) :: sspvc, scpvc, sfpvc
      REAL (pr) :: uprime, skew_u, kurt_u
      REAL (pr) :: ssfvc
      REAL (pr) :: t11(n1pp), t12(nn2), t13(nn3)
      REAL (pr) :: tke1, tke2, tke3, tke4, tke5, tke6
      REAL (pr) :: e11(n1hp), e12(n2hp), e13(n3hp)
      REAL (pr) :: multfac(nxyzs(1,1))
      REAL (pr) :: ssdpvc, scdpvc, sfdpvc
      REAL (pr) :: ssddpvc, scddpvc, sfddpvc
      REAL (pr) :: duprime, skew_du, kurt_du
      REAL (pr) :: dduprime, skew_ddu, kurt_ddu
      REAL (pr) :: ediss, Ydiss
      REAL (pr) :: eta, lambda, ldiss, veld_micro
      REAL (pr) :: fts, lett, kts
      REAL (pr) :: ret, rei
      REAL (pr) :: ssspc, scspc, sfspc
      REAL (pr) :: kmag
 
      INTEGER :: i, j, k, kint
      INTEGER :: outputfileUNIT

      numpts=REAL(nn1*nn2*nn3,pr)
      IF (par_rank == 0) THEN
         outputfileUNIT = 157
         OPEN (UNIT = outputfileUNIT, FILE =outputfile, STATUS='unknown',POSITION='APPEND')
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( ''% time tke tkeF tkeE tkeFfac tkeFzero tkeRzero uprime skew.u kurt.u duprime skew.du kurt.du dduprime skew.dd  kurt.ddu  '')' )
         write(UNIT=outputfileUNIT,ADVANCE='YES',FMT= '( '' vis ediss Ydiff Ydiss eta  lambda  ldiss int.length veldermicro kts lett  ret rei  '' ) ' )
      END IF

      sspvc = SUM( ersatzuur(:,:,:,:)**2 )
      CALL parallel_global_sum(REAL=sspvc)
      tke1 = 0.5_pr * sspvc/numpts  !tke=1/2 <u_i u_i>
      uprime = SQRT(sspvc/(3.0_pr*numpts))

      scpvc = SUM( ersatzuur(:,:,:,:)**3 )
      CALL parallel_global_sum(REAL=scpvc)
      sfpvc = SUM( ersatzuur(:,:,:,:)**4 )
      CALL parallel_global_sum(REAL=sfpvc)

      skew_u = scpvc/(3.0_pr*numpts)/uprime**3
      kurt_u = sfpvc/(3.0_pr*numpts)/uprime**4

      IF (par_rank==0) THEN
         if( print_stats ) write(*,'(''*************************************************************************'')')
         if( print_stats ) write(*,'(''* Time:                         '', e12.5,28x,''*'')') myspectime
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  myspectime
      END IF 

      IF (par_rank==0) THEN
         if( print_stats ) write(*,'(''* TKE from physical components: '', e12.5,28x,''*'')') tke1
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  tke1
      END IF 

      !     -----------------------------------------
      !     calucalte 1D spectrum of velocity squared
      !     -----------------------------------------
      DO i=1,3
         CALL parrtoft(ersatzuur(:,:,:,i),ersatzuuf(:,:,:,i))
      END DO
      ersatzuuf2(:,:,:,:) = ersatzuuf(:,:,:,:)  !save velocity in Fourier space

      t11(:) = 0.0_pr
      DO i = 1, nxyzs(1,1)
         IF ( kw11(i) .GT. 1.0e-8_pr ) THEN
            multfac(i) = 2.0_pr
         ELSE
            multfac(i) = 1.0_pr
         END IF         
         t11(i+minds(1,1)) = multfac(i)*SUM( ersatzuuf(i,:,:,:)**2 )
      END DO
      DO i = 1, n1pp
         CALL parallel_global_sum(REAL=t11(i))
      END DO

      DO j = 1, nn2
         t12(j) = SUM( multfac(:)*SUM( SUM( ersatzuuf(:,j,:,:)**2, DIM=3 ), DIM=2) )
         CALL parallel_global_sum(REAL=t12(j))
      END DO

      DO k = 1, nn3
         t13(k) = SUM( multfac(:)*SUM( SUM( ersatzuuf(:,:,k,:)**2, DIM=3 ), DIM=2) )
         CALL parallel_global_sum(REAL=t13(k))
      END DO

      ssfvc = SUM(multfac(:)*SUM(SUM(SUM(ersatzuuf(:,:,:,:)**2,DIM=4),DIM=3),DIM=2))
      CALL parallel_global_sum(REAL=ssfvc)
      tke3 = 0.5_pr * ssfvc  !tke=1/2 sum(u^*_i u^_i)
      tke6 = dfac*SUM(myespec(:)) !tke= sum(delkappa E(kappa))

      tke4=0.0_pr
      DO k=1,nxyzs(3,1)
         DO j=1,nxyzs(2,1)
            DO i=1,nxyzs(1,1)/2
               kmag=SQRT(kw11(2*i-1)**2+kw22(j)**2+kw33(k)**2)
               kint=NINT(kmag)
               tke4=tke4+facspec(kint+1)*multfac(i)*SUM(ersatzuuf(i,j,k,:)**2)
               IF (kmag.GT.Nkmax) ersatzuuf(i,j,k,:)=0.0_pr
            END DO
         END DO
      END DO
      CALL parallel_global_sum(REAL=tke4)
      tke4=0.5_pr*tke4 !tke=1/2 sum(u^*_i u^_i) factored for kappa>N/2

      tke5 = SUM(multfac(:)*SUM(SUM(SUM(ersatzuuf(:,:,:,:)**2,DIM=4),DIM=3),DIM=2))
      CALL parallel_global_sum(REAL=tke5)
      tke5=0.5_pr*tke5 !tke=1/2 sum(u^*_i u^_i) zeroed-out for kappa>N/2

      DO i=1,3
         CALL parftort(ersatzuuf(:,:,:,i),ersatzuur2(:,:,:,i))  !now uur2 is velocity with small scales removed
      END DO
      tke2 = SUM( ersatzuur2(:,:,:,:)**2 )
      CALL parallel_global_sum(REAL=tke2)
      tke2 = 0.5_pr * tke2/numpts  !tke=1/2 <u_i u_i> zeroed-out for kappa>N/2
      
      IF (par_rank == 0) THEN
         if( print_stats ) write(*,'(''* TKE from zeroed physical:     '', e12.5,28x,''*'')') tke2
         if( print_stats ) write(*,'(''* TKE from fourier components:  '', e12.5,28x,''*'')') tke3
         if( print_stats ) write(*,'(''* TKE from factored fourier:    '', e12.5,28x,''*'')') tke4
         if( print_stats ) write(*,'(''* TKE from zeroed fourier:      '', e12.5,28x,''*'')') tke5
         if( print_stats ) write(*,'(''* TKE from energy spectrum:     '', e12.5,28x,''*'')') tke6
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  tke2
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  tke3
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  tke4
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  tke5
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( e16.8   , '' ''  )' )  tke6
      END IF
      ersatzuuf(:,:,:,:) = ersatzuuf2(:,:,:,:)  

      !     reduce data to meaningful 1D arrays:
      !       1) combine real*8 and imaginary parts (x-direction)
      !       2) combine k and -k wavenumbers (y- and z- directions)
      do i = 1, n1hp
         e11(i) = t11(2*i-1) + t11(2*i)
      enddo

      e12(1) = t12(1)
      do j = 2, n2h
         e12(j) = t12(j) + t12(nn2-j+2)
      enddo
      e12(n2hp) = t12(n2hp)

      e13(1) = t13(1)
      do k = 2, n3h
         e13(k) = t13(k) + t13(nn3-k+2)
      enddo
      e13(n3hp) = t13(n3hp)

      !     -----------------------------------------
      !     derivative statistics
      !     -----------------------------------------
      DO i=1,3
         CALL parf_dudx(ersatzuuf(:,:,:,i),i)  !now uvw are velocity derivative in Fourier space
         CALL parftort(ersatzuuf(:,:,:,i),ersatzuur2(:,:,:,i))  !now uvw are velocity derivative in real space
      END DO
      ssdpvc = SUM( ersatzuur2(:,:,:,:)**2 )
      CALL parallel_global_sum(REAL=ssdpvc)
      scdpvc = SUM( ersatzuur2(:,:,:,:)**3 )
      CALL parallel_global_sum(REAL=scdpvc)
      sfdpvc = SUM( ersatzuur2(:,:,:,:)**4 )
      CALL parallel_global_sum(REAL=sfdpvc)
   
      ersatzuuf(:,:,:,:) = ersatzuuf2(:,:,:,:)  !take velocity in Fouier space from uvw2 
      DO i=1,3
         CALL parf_d2udx2(ersatzuuf(:,:,:,i),i)  !now uvw are velocity 2nd derivative in Fourier space
         CALL parftort(ersatzuuf(:,:,:,i),ersatzuur2(:,:,:,i))  !now uvw are velocity 2nd derivative in real space
      END DO
      ssddpvc = SUM( ersatzuur2(:,:,:,:)**2 )
      CALL parallel_global_sum(REAL=ssddpvc)
      scddpvc = SUM( ersatzuur2(:,:,:,:)**3 )
      CALL parallel_global_sum(REAL=scddpvc)
      sfddpvc = SUM( ersatzuur2(:,:,:,:)**4 )
      CALL parallel_global_sum(REAL=sfddpvc)
   
      duprime = SQRT(ssdpvc/(3.0_pr*numpts))
      dduprime = SQRT(ssddpvc/(3.0_pr*numpts))

      skew_du = scdpvc/(3.0_pr*numpts)/duprime**3
      kurt_du = sfdpvc/(3.0_pr*numpts)/duprime**4

      skew_ddu = scddpvc/(3.0_pr*numpts)/dduprime**3
      kurt_ddu = sfddpvc/(3.0_pr*numpts)/dduprime**4

      IF (par_rank == 0) THEN
         if( print_stats ) write(*,'(''* uprime, skew_u, kurt_u: '', 3(1x, e12.5),7x,''*'')')  uprime, skew_u, kurt_u
         if( print_stats ) write(*,'(''* duprime, skew_du, kurt_du: '', 3(1x, e12.5),4x,''*'')')  duprime, skew_du, kurt_du
         if( print_stats ) write(*,'(''* dduprime, skew_ddu, kurt_ddu: '', 3(1x, e12.5),1x,''*'')')  dduprime, skew_ddu, kurt_ddu
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='(9(e16.8 , '' '')  )' )  &
              uprime, skew_u, kurt_u ,duprime, skew_du, kurt_du,dduprime, skew_ddu, kurt_ddu 
      END IF 

      ediss = 2.0_pr*visc*SUM(mykspec(:)**2*myespec(:))*dfac !dissipation=int_0^inf(2*nu*kappa^2*E(kappa)*dkappa)
      Ydiss = 2.0_pr*Ydff*SUM(mykspec(:)**2*myYspec(:))*dfac !dissipation=int_0^inf(2*nu*kappa^2*E(kappa)*dkappa)

      IF (par_rank == 0) THEN
         if( print_stats ) write(*,'(''* Viscosity: '', e12.5,47x,''*'')') visc
         if( print_stats ) write(*,'(''* Kinetic energy dissipation: '', e12.5,30x,''*'')') ediss
         if( print_stats ) write(*,'(''* Scalar diffusion:           '', e12.5,30x,''*'')') Ydff
         if( print_stats ) write(*,'(''* Scalar dissipation:         '', e12.5,30x,''*'')') Ydiss
         write(UNIT=outputfileUNIT,ADVANCE='NO', FMT='( 4(e16.8 , '' '')  )' )  visc, ediss, Ydff, Ydiss
      END IF

      !     -----------------------------------------
      !     length scales
      !     -----------------------------------------
      !     Kolmogorov length scale
      eta = (visc**3/ediss)**(0.25_pr)
      !     Taylor microscale
      lambda = uprime/duprime
      !     Dissipation length scale
      ldiss = uprime**3/ediss
      !     Integral length scale
      int_length = pi/(2.0_pr*uprime**2) * (e11(1) + e12(1) + e13(1)) / 3.0_pr
      !     Velocity derivative microscale
      veld_micro = duprime/dduprime

      !     -----------------------------------------
      !     Time scales
      !     -----------------------------------------
      !     Kolmogorov time scale
      kts = (visc/ediss)**0.5_pr
      !     Large eddy turnover time
      lett = ldiss/uprime

      !     -----------------------------------------
      !     Reynolds numbers
      !     -----------------------------------------
      !     Taylor Re
      ret = uprime * lambda / visc
      !     Integral Re
      rei = uprime * ldiss / visc
      IF (par_rank == 0) THEN
         if( print_stats ) write(*,'(''* Kolmogorov length scale: '', e12.5,33x,''*'')') eta
         if( print_stats ) write(*,'(''* Taylor microscale: '', e12.5,39x,''*'')') lambda
         if( print_stats ) write(*,'(''* Dissipation length scale: '', e12.5,32x,''*'')') ldiss
         if( print_stats ) write(*,'(''* Integral length scale: '', e12.5,35x,''*'')') int_length
         if( print_stats ) write(*,'(''* Velocity derivative microscale: '', e12.5,26x,''*'')')  duprime/dduprime
         if( print_stats ) write(*,'(''* Kolmogorov time scale: '', e12.5,35x,''*'')') kts
         if( print_stats ) write(*,'(''* Large-eddy turnover time (diss length scale): '',  e12.5,12x,''*'')') lett
         if( print_stats ) write(*,'(''* Taylor microscale Reynolds number: '', e12.5,23x,''*'')') ret
         if( print_stats ) write(*,'(''* Dissipation scale Reynolds number: '', e12.5,23x,''*'')') rei
         if( print_stats ) write(*,'(''*************************************************************************'')')
         write(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( 9(e16.8 , '' '')  )' )  &
              eta, lambda, ldiss,int_length,veld_micro,kts,lett,ret,rei
         CLOSE(UNIT=outputfileUNIT)
      END IF
   END SUBROUTINE my_trb_stats
END MODULE parfft


MODULE user_case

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
  USE parallel
  USE parfft

  !
  ! case specific variables
  !

  REAL (pr) :: peakchange, deltakmax, maxMa
  REAL (pr) :: MAreport, CFLreport, CFLconv, CFLacou, maxsos, mydt_orig
  REAL (pr) :: Tint, Pint, gammR
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  bD_in, gr_in, mu_in, kk_in, cp_in, MW_in, gamm, YR  
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) :: At, Re, Pra, Sc, Fr, Ma
  INTEGER :: Nspec, nden, neng, nprs, ndom, nton
  INTEGER, ALLOCATABLE :: nvel(:), nspc(:), nvon(:), nson(:) 
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL, PARAMETER :: GRAV=.FALSE. 
  LOGICAL :: adaptAt, savepardom, getspec
  LOGICAL :: adaptMagVort, saveMagVort, adaptComVort, saveComVort, adaptMagVel, saveMagVel, adaptNormS, saveNormS  !4extra - this whole line
  LOGICAL :: same_filename, erase_old, usespecfilename
  CHARACTER (LEN=64)  ::  stat_filebase, stat_filebasePDF, stat_filebasespec
  INTEGER :: nmvt, ncvt(3), nmvl, nnms  !4extra - this whole line
  REAL (pr) :: tempscl, specscl
  LOGICAL :: adaptvelonly, adaptspconly, adapttmp
  REAL(pr) :: kpk, klo, khi, Eratio
  REAL(pr) :: KE, KErand, KEnew, MINeta, MAXeta, etadel, deltadel
  REAL(pr) :: rhobar, Pbar, Tbar, u2avg, u0avg, dt_PDF, t_PDF, t_startup, layerthresh
  INTEGER :: rndsd1, rndsd2, ReEtaIters, ReMeth, rhotype, u2type, myj_IC
  LOGICAL :: oddball,ReEta 
  LOGICAL :: boundY, checkdivg, mydebug, doPDF, doallPDF, statprint
  LOGICAL :: mystart = .FALSE.
  INTEGER :: itPDF, itspec, PDFinitit, specinitit, Nbins
  LOGICAL :: adaptden, adaptvel, adapteng, adaptspc, adaptprs, dosimpleX, convcfl 

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
 
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*********************'
       PRINT * ,'CASE: Compressible Homogeneous Isotropic Turbulent Mixing'
       PRINT *, '*********************************************************'
    END IF

    n_integrated = dim + 1 + Nspec      
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1
    IF (adapttmp) n_var_additional = n_var_additional + 1 ! +1  temperature
    IF (adaptvelonly) n_var_additional = n_var_additional + dim ! +d  velocities
    IF (adaptspconly) n_var_additional = n_var_additional + Nspec - 1 ! +N_s-1  mass fractions

    IF (savepardom) n_var_additional = n_var_additional + 1

    !4extra - need all these definitions
    IF( adaptMagVort .or. saveMagVort ) THEN
       n_var_additional = n_var_additional + 1
       nmvt = n_var_time_levels + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 ) THEN
       n_var_additional = n_var_additional + 1
       ncvt(:) = n_var_time_levels + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO i=1,3
          n_var_additional = n_var_additional + 1
          ncvt(i) = n_var_time_levels + n_var_additional
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  ) THEN
       n_var_additional = n_var_additional + 1
       nmvl = n_var_time_levels + n_var_additional
    END IF
    IF( adaptNormS   .OR. saveNormS   ) THEN
       n_var_additional = n_var_additional + 1
       nnms = n_var_time_levels + n_var_additional
    END IF

    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0

    n_var_pressure  = n_var_time_levels + 1 !pressure

!***********Variable orders, ensure 1:dim+1+Nspec are density, velocity(dim), energy, species(Nspec-1)**************
    IF (ALLOCATED(nvel)) DEALLOCATE(nvel)
    IF (ALLOCATED(nspc)) DEALLOCATE(nspc)
    IF (ALLOCATED(nvon)) DEALLOCATE(nvon)
    IF (ALLOCATED(nson)) DEALLOCATE(nson)

    ALLOCATE(nvel(dim),nspc(Nspec-1),nvon(dim),nson(Nspec-1))

    nden = 1
    DO i=1,dim 
       nvel(i) = i+1
    END DO
    neng = dim+2
    DO i=1,Nspec-1
       nspc(i) = dim+2+i
    END DO
    nprs = dim+2+Nspec

    IF (adapttmp) THEN
       nton = nprs + 1
    ELSE
       nton = nprs
    END IF
    IF (adaptvelonly) THEN
       DO i=1,dim
          nvon(i) = nton + i
       END DO
    ELSE
       nvon(:) = nton
    END IF
    IF (adaptspconly) THEN
       DO i=1,Nspec-1
          nson(i) = nvon(dim) + i
       END DO
    ELSE
       nson(:) = nvon(dim)
    END IF

    IF (savepardom) ndom = nson(Nspec-1) + 1

!******************************************************************************************************************
    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings
    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the CALL to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    WRITE (u_variable_names(nden), u_variable_names_fmt) 'Density_rho  '
    WRITE (u_variable_names(nvel(1)), u_variable_names_fmt) 'X_Momentum  '
    WRITE (u_variable_names(nvel(2)), u_variable_names_fmt) 'Y_Momentum  '
    IF (dim.eq.3) WRITE (u_variable_names(nvel(3)), u_variable_names_fmt) 'Z_Momentum  '
    WRITE (u_variable_names(neng), u_variable_names_fmt) 'E_Total  '
    DO l=1,Nspec-1      
       WRITE (specnum,'(I8)') l          
       WRITE (u_variable_names(nspc(l)), u_variable_names_fmt) TRIM('Species_Scalar_'//TRIM(ADJUSTL(specnum)))//'  '
    END DO
    WRITE (u_variable_names(nprs), u_variable_names_fmt) 'Pressure  '

    IF (adapttmp) WRITE (u_variable_names(nton), u_variable_names_fmt) 'Temperature  '
    IF (adaptvelonly) THEN
       WRITE (u_variable_names(nvon(1)), u_variable_names_fmt) 'X_Velocity  '
       WRITE (u_variable_names(nvon(2)), u_variable_names_fmt) 'Y_Velocity  '
       IF (dim.eq.3) WRITE (u_variable_names(nvon(3)), u_variable_names_fmt) 'Z_Velocity  '
    END IF
    IF (adaptspconly) THEN
       DO l=1,Nspec-1      
          WRITE (specnum,'(I8)') l          
          WRITE (u_variable_names(nson(l)), u_variable_names_fmt) TRIM('Mass_Frac_'//TRIM(ADJUSTL(specnum)))//'  '
       END DO
    END IF

    IF (savepardom)  WRITE (u_variable_names(ndom), u_variable_names_fmt) 'MyDomain  '
    
    !4extra - need all these definitions
    IF( adaptMagVort .or. saveMagVort ) WRITE (u_variable_names(nmvt), u_variable_names_fmt) 'MagVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 )  WRITE (u_variable_names(ncvt(1)), u_variable_names_fmt) 'ComVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO l=1,3
          WRITE (specnum,'(I8)') l
          WRITE (u_variable_names(ncvt(l)), u_variable_names_fmt) TRIM('ComVort_'//TRIM(ADJUSTL(specnum)))//'  '
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  )  WRITE (u_variable_names(nmvl), u_variable_names_fmt) 'MagVel  '
    IF( adaptNormS   .OR. saveNormS   )  WRITE (u_variable_names(nnms), u_variable_names_fmt) 'NormS  '

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !
    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    IF (adaptden) n_var_adapt(nden,:)                  = .TRUE.
    IF (adaptvel) n_var_adapt(nvel(1):nvel(dim),:)     = .TRUE.
    IF (adapteng) n_var_adapt(neng,:)                  = .TRUE.
    IF (adaptspc) n_var_adapt(nspc(1):nspc(Nspec-1),:) = .TRUE.
    IF (adaptprs) n_var_adapt(nprs,:)                  = .TRUE.

    IF (adapttmp) n_var_adapt(nton,:)                  = .TRUE.
    IF (adaptvelonly) n_var_adapt(nvel(1):nvel(dim),:)     = .FALSE.
    IF (adaptvelonly) n_var_adapt(nvon(1):nvon(dim),:)     = .TRUE.
    IF (adaptspconly) n_var_adapt(nspc(1):nspc(Nspec-1),:) = .FALSE.
    IF (adaptspconly) n_var_adapt(nson(1):nson(Nspec-1),:) = .TRUE.

    !4extra - adapt
    IF( adaptMagVort ) n_var_adapt(nmvt,:)             = .TRUE.
    IF( adaptComVort ) n_var_adapt(ncvt(1):ncvt(3),:)  = .TRUE.
    IF( adaptMagVel  ) n_var_adapt(nmvl,:)             = .TRUE.
    IF( adaptNormS   ) n_var_adapt(nnms,:)             = .TRUE.

    !--integrated variables at first time level
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_var_pressure,:) = .TRUE.  

    IF (adapttmp) n_var_interpolate(nton,:)                  = .TRUE.
    IF (adaptvelonly) n_var_interpolate(nvon(1):nvon(dim),:)     = .TRUE.
    IF (adaptspconly) n_var_interpolate(nson(1):nson(Nspec-1),:) = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_interpolate(nmvt,:)             = .TRUE.
    IF( saveComVort ) n_var_interpolate(ncvt(1):ncvt(3),:)  = .TRUE.
    IF( saveMagVel  ) n_var_interpolate(nmvl,:)             = .TRUE.
    IF( saveNormS   ) n_var_interpolate(nnms,:)             = .TRUE.

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:n_var_pressure) = .TRUE. ! save all for restarting code
    IF (adapttmp) n_var_save(nton) = .TRUE.
    IF (savepardom)  n_var_save(ndom)  = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_save(nmvt)     = .TRUE.
    IF( saveComVort ) n_var_save(ncvt(1):ncvt(3))  = .TRUE.
    IF( saveMagVel  ) n_var_save(nmvl)     = .TRUE.
    IF( saveNormS   ) n_var_save(nnms)     = .TRUE.
    n_var_req_restart = n_var_save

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

    IF (par_rank.EQ.0) THEN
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
    INTEGER :: i
  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter

    REAL (pr), DIMENSION (nlocal,6) :: utemp
    REAL (pr), SAVE, DIMENSION(:,:,:,:), ALLOCATABLE :: uur
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:,:) :: uuf, myu
    INTEGER :: i, ii, jj, kk, l, m
    INTEGER :: ntot
    LOGICAL :: aboveinit
    INTEGER, DIMENSION(nlocal) :: myID
    INTEGER :: bigiter, myindi, myindj, myindk, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt
    INTEGER, DIMENSION (3) :: Nxyz_init, nxyz_f, nxyz_r
    REAL (pr), DIMENSION (3) :: Lxyz_init
    INTEGER :: myiter, bigi
    REAL (pr) :: delxyz, velkmax, alph, pi2, const, Rbar, maxspot, minspot, avgspot, nuave, bDave
    REAL (pr), DIMENSION (12) :: tempp, tempp2
    CHARACTER(LEN=8) :: procnum, specvar
    CHARACTER (LEN=64)  ::  spec_filename

      IF (iter==0) myspectime=t

      Pbar=Pint !KE/Ma**2/gamm0*rhobar
      Tbar=Tint !Pbar/rhobar/(SUM(1.0_pr/MW_in(1:Nspec))/REAL(Nspec,pr))

      t_startup = t
      fullnwlt = PRODUCT(mxyz(1:dim)*2**(j_lev-1))
      mynwlt_global=nwlt 
      CALL parallel_global_sum(INTEGER=mynwlt_global)
      avgnwlt = mynwlt_global/par_size 
      maxnwlt = nwlt
      minnwlt = -nwlt
      CALL parallel_global_sum(INTEGERMAXVAL=maxnwlt)
      CALL parallel_global_sum(INTEGERMAXVAL=minnwlt)
      minnwlt=-minnwlt
      IF (par_rank.EQ.0) THEN
        PRINT *, '*****************BEGIN************************************'
        PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
        PRINT *, 'IC iter= ', iter,           '  t       = ', t
        PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt 
        PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
        PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
        PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
        PRINT *, 'n_all  = ', fullnwlt,       '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
        PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
        PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
        PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
        PRINT *, '**********************************************************'
      END IF

      IF (IC_restart_mode > 0 ) THEN !in the case of restart
       !if restarts - DO NOTHING
       IF (savepardom) u(:,ndom) = REAL(par_rank,pr)
       IF (IC_restart_mode==3 .AND. iter==1 .AND. getspec) THEN
          IF (IC_restart_mode.NE.3) THEN
             PRINT *, 'TO GET SPECTRA, IC_restart_mode must be 3... STOPPING!!!'
             CALL parallel_finalize
             STOP
          END IF
          IF (NOT((j_mx.EQ.j_mn_init) .OR. (eps.LT.1.0e-10_pr))) THEN
             PRINT *, 'TO GET SPECTRA, NEED FULL GRID... STOPPING!!!'
             CALL parallel_finalize
             STOP
          END IF
          Nxyz_init(1:dim)=mxyz(1:dim)*2**(myj_IC-1)
          Lxyz_init(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
          CALL init_parfft(Nxyz_init,Lxyz_init,oddball,nxyz_r,nxyz_f)
          IF (ALLOCATED(uur)) DEALLOCATE(uur)
          ALLOCATE(uur(nxyz_r(1),nxyz_r(2),nxyz_r(3),3))
          IF (ALLOCATED(uuf)) DEALLOCATE(uuf)
          ALLOCATE(uuf(nxyz_f(1),nxyz_f(2),nxyz_f(3),3))
          CALL getIDs(nlocal,x,Nxyz_init,Lxyz_init,myID)

          WRITE (procnum,'(I8)') par_rank          

          !SPECTRA WRITTEN TO FILE WITH THESE LABELS: 1-E(turb energy)
          !                                           2-U
          !                                           3-V
          !                                           4-W
          !                                           5-rhoU
          !                                           6-rhoV
          !                                           7-rhoW
          !                                           8-X
          !                                           9-Y
          !                                           10-rhoY
          !                                           11-rho
          !                                           12-e
          !                                           13-rhoe
          !                                           14-P
          !                                           15-T
          !u(:,nvel(:))=0.0_pr
          !DO i=1,3
          !   u(:,nvel(i))=SIN(x(:,1)*2.0_pr*6.0_pr*pi)*u(:,nden)
          !END DO
          !u(:,nvel(1))=SIN(x(:,3)*2.0_pr*6.0_pr*pi+x(:,2)*2.0_pr*6.0_pr*pi)*u(:,nden)
          !u(:,nvel(1))=u(:,nden)

          WRITE (specvar,'(I8)') 8 !E
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          DO i=1,3
             u(:,nvel(i))=u(:,nvel(i))/u(:,nden)
          END DO
          CALL myshare_inv(u(:,nvel(1):nvel(3)),nlocal,myID,3,uur(:,:,:,1:3))
          DO i=1,3
             CALL parrtoft(uur(:,:,:,i),uuf(:,:,:,i))
          END DO
          CALL parf_writespecs(uuf(:,:,:,1:3),3,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 3 !Y
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nspc(1))/u(:,nden),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.TRUE.)

          spec_filename=TRIM(stat_filebasespec)//".trbstats.p"//TRIM(ADJUSTL(procnum))//".txt"
          utemp(:,1)=mu_in(Nspec)/u(:,nden)*(1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden)) !mu/rho
          DO i=1,Nspec-1
             utemp(:,1)=utemp(:,1)+u(:,nspc(i))/u(:,nden)**2*mu_in(i) !nu=mu/rho  , kinematic viscosity
          END DO
          nuave = SUM(dA(:)*utemp(:,1))   
          CALL parallel_global_sum(REAL=nuave)
          nuave = nuave/sumdA_global !average kinematic viscosity
          utemp(:,1)=bD_in(Nspec)/u(:,nden)*(1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden)) !bD/rho
          DO i=1,Nspec-1
             utemp(:,1)=utemp(:,1)+u(:,nspc(i))/u(:,nden)**2*bD_in(i) !Gamma=bD/rho 
          END DO
          bDave = SUM(dA(:)*utemp(:,1))   
          CALL parallel_global_sum(REAL=bDave)
          bDave = bDave/sumdA_global !average kinematic viscosity
          CALL my_trb_stats( uur(:,:,:,1:3), nuave, bDave, spec_filename, statprint)

          WRITE (specvar,'(I8)') 5 !u
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(1)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 6 !v
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(2)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 7 !w
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(3)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          DO i=1,3
             u(:,nvel(i))=u(:,nvel(i))*u(:,nden)
          END DO

          WRITE (specvar,'(I8)') 9 !rhou
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(1)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 10 !rhov
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(2)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 11 !rhow
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(3)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 12 !rhoE
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nvel(1):nvel(3)),nlocal,myID,3,uur(:,:,:,1:3))
          DO i=1,3
             CALL parrtoft(uur(:,:,:,i),uuf(:,:,:,i))
          END DO
          CALL parf_writespecs(uuf(:,:,:,1:3),3,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 2 !rhoY
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nspc(1)),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 1 !rho
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,nden),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 14 !rhoe
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,neng),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          WRITE (specvar,'(I8)') 13 !e
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(u(:,neng)/u(:,nden),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          utemp(:,1) = (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden))*cp_in(Nspec)  !cp_Nspec
          utemp(:,2) = (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden))/MW_in(Nspec)  !R_Nspec
          DO i=1,Nspec-1
             utemp(:,1) = utemp(:,1) + u(:,nspc(i))/u(:,nden)*cp_in(i) !cp
             utemp(:,2) = utemp(:,2) + u(:,nspc(i))/u(:,nden)/MW_in(i) !R
          END DO
          utemp(:,3) = (u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/(utemp(:,1)/utemp(:,2)-1.0_pr)  !pressure

          WRITE (specvar,'(I8)') 15 !P
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(utemp(:,3),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          utemp(:,4) = utemp(:,3)/utemp(:,2)/u(:,nden)  !Temperature

          WRITE (specvar,'(I8)') 16 !T
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(utemp(:,4),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          DO i=1,nwlt
             utemp(:,5) = SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1)) + (u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec)
          END DO
          utemp(:,5) = u(:,nspc(1))/MW_in(1)/utemp(:,5) !X

          WRITE (specvar,'(I8)') 4 !X
          spec_filename=TRIM(stat_filebasespec)//".Espec_"//TRIM(ADJUSTL(specvar))//".p"//TRIM(ADJUSTL(procnum))//".txt"
          IF (par_rank==0) PRINT *, 'WRITING spectrum to ', spec_filename
          CALL myshare_inv(utemp(:,5),nlocal,myID,1,uur(:,:,:,1))
          CALL parrtoft(uur(:,:,:,1),uuf(:,:,:,1))
          CALL parf_writespecs(uuf(:,:,:,1),1,spec_filename,.FALSE.)

          CALL user_stats(u,j_mn,1)
          IF (par_rank==0) PRINT *, 'DONE WITH SPECTRA STUFF... '
       END IF
      ELSE
       Nxyz_init(1:dim)=mxyz(1:dim)*2**(myj_IC-1)
       Lxyz_init(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
       delxyz = MAXVAL(Lxyz_init(:)/REAL(Nxyz_init(:),pr))
       ntot = PRODUCT(Nxyz_init)
       pi2=2.0_pr*pi
       aboveinit =  (nxyz(1)>Nxyz_init(1) .OR. nxyz(2)>Nxyz_init(2) .OR. nxyz(3)>Nxyz_init(3))
       IF (iter == 1 .AND. NOT(aboveinit)) THEN
        CALL init_parfft(Nxyz_init,Lxyz_init,oddball,nxyz_r,nxyz_f)
        IF (ALLOCATED(uur)) DEALLOCATE(uur)
        ALLOCATE(uur(nxyz_r(1),nxyz_r(2),nxyz_r(3),MAX(Nspec,6)))
        IF (ALLOCATED(uuf)) DEALLOCATE(uuf)
        ALLOCATE(uuf(nxyz_f(1),nxyz_f(2),nxyz_f(3),MAX(Nspec,6)))
        IF (ALLOCATED(myu)) DEALLOCATE(myu)
        ALLOCATE(myu(nxyz_r(1),nxyz_r(2),nxyz_r(3),ne_local))
        !INITIALIZING X WITH RANDOM FIELD
        IF (dosimpleX) THEN
           !SET X to 1-D... leave in fourier space
           DO i=1,Nspec-1
              CALL parf_Xflat1D(uur(:,:,:,i))
              CALL parrtoft(uur(:,:,:,i),uuf(:,:,:,i))
           END DO 
        ELSE
           CALL parf_randomfill(uuf(:,:,:,1:Nspec-1),Nspec-1,rndsd1)
           CALL parf_Xspec(uuf(:,:,:,1:Nspec-1),Nspec-1,klo,khi)
           DO i=1,Nspec-1
              CALL parftort(uuf(:,:,:,i),uur(:,:,:,i))
              DO kk=1,nxyz_r(3)
               DO jj=1,nxyz_r(2)
                DO ii=1,nxyz_r(1)
                 IF (uur(ii,jj,kk,i)>0.0_pr) THEN
                    uur(ii,jj,kk,i)=1.0_pr
                 ELSE
                    uur(ii,jj,kk,i)=0.0_pr
                 END IF
                END DO
               END DO
              END DO
              CALL parrtoft(uur(:,:,:,i),uuf(:,:,:,i))
           END DO 
        END IF
        alph = deltadel**2/4.0_pr/pi*delxyz**2
        CALL parf_Xfsmooth(uuf(:,:,:,1:Nspec-1),Nspec-1,alph)
        DO i=1,Nspec-1
           CALL parftort(uuf(:,:,:,i),uur(:,:,:,i))
        END DO
        uur(:,:,:,1:Nspec-1)=uur(:,:,:,1:Nspec-1)*(1.0_pr-2.0_pr*peakchange)+peakchange
        myu(:,:,:,nspc(1):nspc(Nspec-1)) = uur(:,:,:,1:Nspec-1)  !X
        myu(:,:,:,neng) = 1.0_pr/(MW_in(2)-myu(:,:,:,nspc(1))*(MW_in(2)-MW_in(1))) !R from X
        CALL mysumr(1.0_pr/myu(:,:,:,neng),Rbar)
        Rbar=Rbar/REAL(ntot,pr)  !<1/R>
        myu(:,:,:,nden)=rhobar/myu(:,:,:,neng)/Rbar   !FINAL PUT: rho^0
        DO kk=1,nxyz_r(3)
         DO jj=1,nxyz_r(2)
          DO ii=1,nxyz_r(1)
           myu(ii,jj,kk,neng) = SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*MW_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*MW_in(Nspec)
          END DO
         END DO
        END DO
        DO ii=1,Nspec-1
           myu(:,:,:,nspc(ii)) = myu(:,:,:,nspc(ii))*MW_in(ii)/myu(:,:,:,neng)  !FINAL PUT: Y
        END DO
       END IF !iter==1
       myiter=1
       IF (ReEta .AND. iter.eq.1) myiter=ReEtaIters+1
       DO bigi=1,myiter
        IF (iter .EQ. 1) THEN 
         DO bigiter=1,2
          !INITIALIZING VECLOCITY WITH RANDOM FIELD
          velkmax = Nxyz_init(1)/2.0_pr
          IF (bigiter.EQ.1) THEN
            uur(:,:,:,4)=LOG(myu(:,:,:,nden))
            CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
            DO i=1,3
               uuf(:,:,:,i) = uuf(:,:,:,4)
               CALL parf_dudx(uuf(:,:,:,i),i)  !d/dx_i(LOG(rho))
               CALL parftort(uuf(:,:,:,i),uur(:,:,:,i+3)) 
               DO kk=1,nxyz_r(3)
                DO jj=1,nxyz_r(2)
                 DO ii=1,nxyz_r(1)
                  uur(ii,jj,kk,i+3) = -uur(ii,jj,kk,i+3)*(SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*bD_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*bD_in(Nspec) ) 
                                                  !-D*d/dx_i(LOG(rho))
                 END DO
                END DO
               END DO
               CALL mysumr(uur(:,:,:,i+3),avgspot)
               uur(:,:,:,i+3) = uur(:,:,:,i+3) - avgspot/REAL(ntot,pr) + u0avg
            END DO
            uur(:,:,:,1:3)=0.0_pr
          ELSE
            CALL parf_randomfill(uuf(:,:,:,1:6),6,rndsd2)
            CALL parf_velsplit(uuf(:,:,:,1:6))
            IF (checkdivg) CALL parf_checkdivg(uuf(:,:,:,1:6))
            DO ii=1,6
               CALL parftort(uuf(:,:,:,ii),uur(:,:,:,ii))
            END DO
            CALL parf_velnorm(uur(:,:,:,1:3),3,ntot,1.0_pr)
            CALL parf_velnorm(uur(:,:,:,4:6),3,ntot,1.0_pr)
            DO ii=1,6
               CALL parrtoft(uur(:,:,:,ii),uuf(:,:,:,ii))
            END DO
            CALL parf_velspec(uuf(:,:,:,1:6),velkmax,kpk,Eratio)
            IF (checkdivg) CALL parf_checkdivg(uuf(:,:,:,1:6))
            IF (myverblev>0) PRINT *, par_rank, 'B4 SPEC - MAXABS SOLENOIDAL: ', MAXVAL(ABS(uuf(:,:,:,1:3)))
            IF (myverblev>0) PRINT *, par_rank, 'B4 SPEC - MAXABS DILATATION: ', MAXVAL(ABS(uuf(:,:,:,4:6)))
            DO ii=1,6
               CALL parftort(uuf(:,:,:,ii),uur(:,:,:,ii))
            END DO
            IF (myverblev>0) PRINT *, par_rank, 'B4 SUM and RESCALE - MAXABS SOLENOIDAL: ', MAXVAL(ABS(uur(:,:,:,1:3)))
            IF (myverblev>0) PRINT *, par_rank, 'B4 SUM and RESCALE - MAXABS DILATATION: ', MAXVAL(ABS(uur(:,:,:,4:6)))
            uur(:,:,:,1:3) = uur(:,:,:,1:3) + uur(:,:,:,4:6)
            CALL parf_velnorm(uur(:,:,:,1:3),3,ntot,KErand*2.0_pr)
            uur(:,:,:,4:6) = myu(:,:,:,nvel(1):nvel(3))
          END IF
          IF (checkdivg) THEN
            DO ii=1,6
               CALL parrtoft(uur(:,:,:,ii),uuf(:,:,:,ii))
            END DO
            CALL parf_checkdivg(uuf(:,:,:,1:6))
          END IF
          IF (myverblev>0) PRINT *, par_rank, 'MAXABS RANDOM: ', MAXVAL(ABS(uur(:,:,:,1:3)))
          IF (myverblev>0) PRINT *, par_rank, 'MAXABS MIXING: ', MAXVAL(ABS(uur(:,:,:,4:6)))
          uur(:,:,:,1:3)=uur(:,:,:,1:3)+uur(:,:,:,4:6) !Add together solenoidal and dilatational parts
          IF (checkdivg) CALL parf_checkKE(uur(:,:,:,1:3),KEnew) !actual <KE> will be greater than KE, but dilatatational part should be small
          myu(:,:,:,nvel(1):nvel(3)) = uur(:,:,:,1:3) !FINAL PUT: u^0_i or u^01_i

          !SOLVING FOR PRESSURE
          DO ii=1,3
            CALL parrtoft(myu(:,:,:,nvel(ii)),uuf(:,:,:,ii))
          END DO
          uuf(:,:,:,6)=0.0_pr
          DO myindi=1,3
           DO myindj=1,3 
              uuf(:,:,:,4) = uuf(:,:,:,myindi)
              uuf(:,:,:,5) = uuf(:,:,:,myindj)
              CALL parf_dudx(uuf(:,:,:,4),myindj) !du_i/dx_j
              CALL parf_dudx(uuf(:,:,:,5),myindi) !du_j/dx_i
              uuf(:,:,:,4)=uuf(:,:,:,4)+uuf(:,:,:,5) !du_i/dx_j + du_j/dx_i
              IF (myindi .EQ. myindj) THEN
                 CALL parf_divg(uuf(:,:,:,1),uuf(:,:,:,2),uuf(:,:,:,3),uuf(:,:,:,5))
                 uuf(:,:,:,4)=uuf(:,:,:,4)-2.0_pr/3.0_pr*uuf(:,:,:,5)  !du_j/dx_i + du_i/dx_j - 2/3*delta_(i,j)*du_k/du_k
              END IF
              CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
              DO kk=1,nxyz_r(3)
               DO jj=1,nxyz_r(2)
                DO ii=1,nxyz_r(1)
                 uur(ii,jj,kk,4)=uur(ii,jj,kk,4)*(SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*mu_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*mu_in(Nspec))  !tau_ij
                END DO
               END DO
              END DO
              CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
              CALL parf_dudx(uuf(:,:,:,4),myindj) !dtau_ij/dx_j
              CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
              uur(:,:,:,4)=uur(:,:,:,4)/myu(:,:,:,nden) !1/rho*dtau_ij/dx_j
      
              uuf(:,:,:,5)=uuf(:,:,:,myindi) !u_i
              CALL parf_dudx(uuf(:,:,:,5),myindj) !du_i/dx_j
              CALL parftort(uuf(:,:,:,5),uur(:,:,:,5))
              uur(:,:,:,5)=uur(:,:,:,5)*myu(:,:,:,nvel(myindj)) !u_j*du_i/dx_j
              uur(:,:,:,4)=uur(:,:,:,4)-uur(:,:,:,5)   !  -[u_j*du_i/dx_j] + [1/rho*dtau_ij/dx_j]
      
              uur(:,:,:,5)=myu(:,:,:,nden)*myu(:,:,:,nvel(myindj))
              CALL parrtoft(uur(:,:,:,5),uuf(:,:,:,5))
              CALL parf_dudx(uuf(:,:,:,5),myindj) !drho*u_j/dx_j
              CALL parftort(uuf(:,:,:,5),uur(:,:,:,5))
              uur(:,:,:,5)=uur(:,:,:,5)/myu(:,:,:,nden) !1/rho*drho*u_j/dx_j
              CALL parrtoft(uur(:,:,:,5),uuf(:,:,:,5))
              CALL parf_dudx(uuf(:,:,:,5),myindi)  ! d/dx_i[ 1/rho * drho*u_j/dx_j ]
              CALL parftort(uuf(:,:,:,5),uur(:,:,:,5))
              DO kk=1,nxyz_r(3)
               DO jj=1,nxyz_r(2)
                DO ii=1,nxyz_r(1)
                 uur(ii,jj,kk,5)=uur(ii,jj,kk,5)*(SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*bD_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*bD_in(Nspec)) 
                                                                                !D*d/dx_i[ 1/rho * drho*u_j/dx_j ]
                END DO
               END DO
              END DO
              uur(:,:,:,4)=uur(:,:,:,4)-uur(:,:,:,5)  ! -[u_j*du_i/dx_j] + [1/rho*dtau_ij/dx_j] - D*d/dx_i[ 1/rho * drho*u_j/dx_j ] 
        
              CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
              CALL parf_dudx(uuf(:,:,:,4),myindi)  ! d/dx_i( [u_j*du_i/dx_j] - [1/rho*dtau_ij/dx_j] + D*d/dx_i[1/rho*drho*u_j/dx_j] )
              CALL parf_invlaplacian(uuf(:,:,:,4))
              uuf(:,:,:,6)=uuf(:,:,:,6)+uuf(:,:,:,4)   !contribution to g^
           END DO
          END DO
      
          !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX 
          IF (checkdivg) THEN
            uuf(:,:,:,4)=uuf(:,:,:,6) !g^
            CALL parf_laplacian(uuf(:,:,:,4))
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            CALL mysumr(uur(:,:,:,4),avgspot)
            CALL myminr(uur(:,:,:,4),minspot)
            CALL mymaxr(uur(:,:,:,4),maxspot)
            IF (par_rank .EQ. 0) THEN
               PRINT *, par_rank, 'LAPLACIAN OF g:   MAXMINAVG(d^2 g/dx_i dx_i) = '
               PRINT *, par_rank,  maxspot
               PRINT *, par_rank,  minspot
               PRINT *, par_rank,  avgspot/REAL(ntot,pr)
            END IF
            IF (mydebug) CALL mycheck(uuf(:,:,:,1:6),nxyz_f,myu(:,:,:,nden),nxyz_r,ntot,1,tempp)
          END IF
          !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX 
       
          uuf(:,:,:,5)=0.0_pr
          DO myindi=1,3
            uuf(:,:,:,4)=uuf(:,:,:,6)  ! g^
            CALL parf_dudx(uuf(:,:,:,4),myindi)  ! dg^/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            uur(:,:,:,4)=uur(:,:,:,4)*myu(:,:,:,nden) !rho*dg/dx_i
            CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i(rho*dg/dx_i)
            CALL parf_invlaplacian(uuf(:,:,:,4)) !G^
            uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,4)
          END DO 
       
          DO myindi=1,3
            uuf(:,:,:,4)=uuf(:,:,:,5)  ! G^
            CALL parf_dudx(uuf(:,:,:,4),myindi)  ! dG^/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            uur(:,:,:,4)=uur(:,:,:,4)/myu(:,:,:,nden) !1/rho*dG/dx_i
            CALL mysumr(uur(:,:,:,4),avgspot)
            tempp(9+myindi)= -avgspot/REAL(ntot,pr) !RHS_j=-<1/rho*dG/dx_j>
            IF ((myverblev.GT.0) .AND. (par_rank .EQ. 0)) PRINT *, par_rank, 'j= ', myindi, 'RHS_j= ', tempp(9+myindi)
          END DO 
  
          CALL parrtoft(myu(:,:,:,nden),uuf(:,:,:,6))
          DO myindi=1,3
           DO myindj=1,myindi
              uuf(:,:,:,4) = uuf(:,:,:,6) !rho^
              CALL parf_dudx(uuf(:,:,:,4),myindi)  !drho/dx_i
              CALL parf_invlaplacian(uuf(:,:,:,4)) !Q_i
              CALL parf_dudx(uuf(:,:,:,4),myindj)  !dQ_i/dx_j
              CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
              uur(:,:,:,4)=uur(:,:,:,4)/myu(:,:,:,nden) !1/rho*dQ_i/dx_j
              CALL mysumr(uur(:,:,:,4),avgspot)
              tempp((myindi-1)*3+myindj) = avgspot/REAL(ntot,pr)  !Aij = <1/rho*dQ_i/dx_j> - delta_ij
              IF ((myverblev.GT.0) .AND. (par_rank .EQ. 0)) PRINT *, par_rank, 'i=',myindi,'j=',myindj,'Aij=',tempp((myindi-1)*3+myindj)
           END DO
          END DO
          tempp(2)=tempp(4) !B21=B12
          tempp(3)=tempp(7) !B31=B13
          tempp(6)=tempp(8) !B32=B23
          tempp(1)=tempp(1)-1.0_pr !B11-1
          tempp(5)=tempp(5)-1.0_pr !B22-1
          tempp(9)=tempp(9)-1.0_pr !B33-1
       
          tempp2=tempp
      
          const=tempp(4)/tempp(1)
          tempp(5:6)=const*tempp(2:3)-tempp(5:6)
          tempp(11)=const*tempp(10)-tempp(11)
          const=tempp(7)/tempp(1)
          tempp(8:9)=const*tempp(2:3)-tempp(8:9)
          tempp(12)=const*tempp(10)-tempp(12)
          const=tempp(8)/tempp(5)
          tempp(9)=const*tempp(6)-tempp(9)
          tempp(12)=const*tempp(11)-tempp(12)
          tempp(9)=tempp(12)/tempp(9)
          tempp(8)=(tempp(11)-tempp(9)*tempp(6))/tempp(5)
          tempp(7)=(tempp(10)-tempp(9)*tempp(3)-tempp(8)*tempp(2))/tempp(1)
          tempp(1:3)=tempp(7:9)      !Mi
          DO i=1,3
            IF ((myverblev.GT.0) .AND. (par_rank .EQ. 0)) PRINT *, par_rank, 'i=', i, ' Mi =',tempp(i)
          END DO
          !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
          IF (par_rank==0 .AND. myverblev.GT.0) THEN
            WRITE(*,'("Proc:", I7," DEBUG MATRIX: ",E12.5," ",E12.5," ",E12.5," ",E12.5)') par_rank, tempp2(1), tempp2(2), tempp2(3), tempp2(10)
            WRITE(*,'("Proc:", I7," DEBUG MATRIX: ",E12.5," ",E12.5," ",E12.5," ",E12.5)') par_rank, tempp2(4), tempp2(5), tempp2(6), tempp2(11)
            WRITE(*,'("Proc:", I7," DEBUG MATRIX: ",E12.5," ",E12.5," ",E12.5," ",E12.5)') par_rank, tempp2(7), tempp2(8), tempp2(9), tempp2(12)
            PRINT *, par_rank, 'THESE SHOULD ALL BE ZERO'
            PRINT *, par_rank, 'j=1',tempp2(1)*tempp(1)+tempp2(2)*tempp(2)+tempp2(3)*tempp(3)-tempp2(10)
            PRINT *, par_rank, 'j=2',tempp2(4)*tempp(1)+tempp2(5)*tempp(2)+tempp2(6)*tempp(3)-tempp2(11)
            PRINT *, par_rank, 'j=3',tempp2(7)*tempp(1)+tempp2(8)*tempp(2)+tempp2(9)*tempp(3)-tempp2(12)
          END IF
          !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
      
          CALL parrtoft(myu(:,:,:,nden),uuf(:,:,:,4))
          DO myindi=1,3
            uuf(:,:,:,6) = uuf(:,:,:,4)
            CALL parf_dudx(uuf(:,:,:,6),myindi)  !drho/dx_i
            uuf(:,:,:,6) = uuf(:,:,:,6)*tempp(myindi)
            CALL parf_invlaplacian(uuf(:,:,:,6)) !Q_i*M_i
            uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,6) !G^+Q^_i*M_i
          END DO
          CALL parftort(uuf(:,:,:,5),uur(:,:,:,5)) !p = G + Q_i*M_i
          IF (myverblev.GT.0) PRINT *, par_rank, ' MAX[abs(G+Qi*Mi)] = MAX[p'']',  MAXVAL(ABS(uur(:,:,:,5)))
          IF (myverblev.GT.0) PRINT *, par_rank, ' <p> = ', Pbar
          IF (myverblev.GT.0) PRINT *, par_rank, ' MAX[abs(p/<p>)]',  MAXVAL(ABS(uur(:,:,:,5)/Pbar))
          uur(:,:,:,5) = uur(:,:,:,5)+Pbar 
          IF (bigiter .EQ. 1) myu(:,:,:,nprs) = uur(:,:,:,5)
       
          IF (u2type .GT. 1) THEN
            DO i=1,3
               CALL parrtoft(myu(:,:,:,nvel(i)),uuf(:,:,:,i))
            END DO
            uuf(:,:,:,5) = 0.0_pr
            DO myindi=1,3 
               DO myindj=1,3 
                  DO myindk=1,3 
                     uur(:,:,:,4)=myu(:,:,:,nden)*myu(:,:,:,nvel(myindj))*myu(:,:,:,nvel(myindk))
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                     CALL parf_dudx(uuf(:,:,:,4),myindk)  !drho u_j u_k/dx_k
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) !drho u_j u_k/dx_k
                     uuf(:,:,:,4)=uuf(:,:,:,myindi)
                     CALL parf_dudx(uuf(:,:,:,4),myindj)  !du_i/dx_j
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,6)) !du_i/dx_j
                     uur(:,:,:,4)=uur(:,:,:,4)*uur(:,:,:,6)
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4)) !drho u_j u_k/dx_k * du_i/dx_j
                     CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[ drho u_j u_k/dx_k * du_i/dx_j ]
                     uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,4)
       
                     uuf(:,:,:,4)=uuf(:,:,:,myindi)
                     CALL parf_dudx(uuf(:,:,:,4),myindk)  !du_i/dx_k
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) !du_i/dx_k
                     uur(:,:,:,4)=uur(:,:,:,4)*myu(:,:,:,nvel(myindk))  !u_k*du_i/dx_k
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                     CALL parf_dudx(uuf(:,:,:,4),myindj)  !d/dx_j[ u_k*du_i/dx_k ]
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) 
                     uur(:,:,:,4)=uur(:,:,:,4)*myu(:,:,:,nvel(myindj))*myu(:,:,:,nden)
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4)) !rho*u_j*d/dx_j[ u_k*du_i/dx_k ]
                     CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[ rho*u_j*d/dx_j( u_k*du_i/dx_k ) ]
                     uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,4)
       
                     uuf(:,:,:,4) = uuf(:,:,:,myindj)
                     uuf(:,:,:,6) = uuf(:,:,:,myindk)
                     CALL parf_dudx(uuf(:,:,:,4),myindk) !du_j/dx_k
                     CALL parf_dudx(uuf(:,:,:,6),myindj) !du_k/dx_j
                     uuf(:,:,:,4)=uuf(:,:,:,4)+uuf(:,:,:,6) !du_j/dx_k + du_k/dx_j
                     IF (myindj .EQ. myindk) THEN
                        CALL parf_divg(uuf(:,:,:,1),uuf(:,:,:,2),uuf(:,:,:,3),uuf(:,:,:,6))
                        uuf(:,:,:,4)=uuf(:,:,:,4)-2.0_pr/3.0_pr*uuf(:,:,:,6)  !du_j/dx_k + du_k/dx_j - 2/3*delta_(j,k)*du_l/du_l
                     END IF
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
                     DO kk=1,nxyz_r(3)
                      DO jj=1,nxyz_r(2)
                       DO ii=1,nxyz_r(1)
                        uur(ii,jj,kk,4)=uur(ii,jj,kk,4)*(SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*mu_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*mu_in(Nspec))  !tau_jk
                       END DO
                      END DO
                     END DO
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                     CALL parf_dudx(uuf(:,:,:,4),myindk)  !dtau_jk/dx_k
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
                     uuf(:,:,:,4)=uuf(:,:,:,myindi)
                     CALL parf_dudx(uuf(:,:,:,4),myindj)  !du_i/dx_j
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,6)) !du_i/dx_j
                     uur(:,:,:,4)=uur(:,:,:,4)*uur(:,:,:,6)
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4)) !dtau_jk/dx_k * du_i/dx_j
                     CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[ dtau_jk/dx_k * du_i/dx_j ]
                     uuf(:,:,:,5) = uuf(:,:,:,5) - uuf(:,:,:,4)
       
                     uuf(:,:,:,4) = uuf(:,:,:,myindi)
                     uuf(:,:,:,6) = uuf(:,:,:,myindk)
                     CALL parf_dudx(uuf(:,:,:,4),myindk)    !du_i/dx_k
                     CALL parf_dudx(uuf(:,:,:,6),myindi)    !du_k/dx_i
                     uuf(:,:,:,4)=uuf(:,:,:,4)+uuf(:,:,:,6) !du_i/dx_k + du_k/dx_i
                     IF (myindi .EQ. myindk) THEN
                        CALL parf_divg(uuf(:,:,:,1),uuf(:,:,:,2),uuf(:,:,:,3),uuf(:,:,:,6))
                        uuf(:,:,:,4)=uuf(:,:,:,4)-2.0_pr/3.0_pr*uuf(:,:,:,6)  !du_i/dx_k + du_k/dx_i - 2/3*delta_(i,k)*du_l/du_l
                     END IF
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
                     DO kk=1,nxyz_r(3)
                      DO jj=1,nxyz_r(2)
                       DO ii=1,nxyz_r(1)
                        uur(ii,jj,kk,4)=uur(ii,jj,kk,4)*(SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*mu_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*mu_in(Nspec))  !tau_ik
                       END DO
                      END DO
                     END DO
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                     CALL parf_dudx(uuf(:,:,:,4),myindk)    !dtau_ik/dx_k
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
                     uur(:,:,:,4)=uur(:,:,:,4)/myu(:,:,:,nden)            !1/rho*dtau_ik/dx_k
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                     CALL parf_dudx(uuf(:,:,:,4),myindj)  !d/dx_j[ 1/rho*dtau_ik/dx_k ]
                     CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) 
                     uur(:,:,:,4)=uur(:,:,:,4)*myu(:,:,:,nvel(myindj))*myu(:,:,:,nden)
                     CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4)) !rho*u_j*d/dx_j[ 1/rho*dtau_ik/dx_k ]
                     CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[ rho*u_j*d/dx_j( 1/rho*dtau_ik/dx_k ) ]
                     uuf(:,:,:,5) = uuf(:,:,:,5) - uuf(:,:,:,4)
                  END DO
                  uur(:,:,:,4)=uur(:,:,:,5) !p
                  CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                  CALL parf_dudx(uuf(:,:,:,4),myindj)  !dp/dx_j
                  CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) !dp/dx_j
                  uuf(:,:,:,4)=uuf(:,:,:,myindi)
                  CALL parf_dudx(uuf(:,:,:,4),myindj)  !du_i/dx_j
                  CALL parftort(uuf(:,:,:,4),uur(:,:,:,6)) !du_i/dx_j
                  uur(:,:,:,4)=uur(:,:,:,4)*uur(:,:,:,6)
                  CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4)) !dp/dx_j * du_i/dx_j
                  CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[ dp/dx_j * du_i/dx_j ]
                  uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,4)
       
                  uur(:,:,:,4)=uur(:,:,:,5) !p
                  CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                  CALL parf_dudx(uuf(:,:,:,4),myindi)  !dp/dx_i
                  CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) !dp/dx_i
                  uur(:,:,:,4)=uur(:,:,:,4)/myu(:,:,:,nden)          !1/rho*dp/dx_i
                  CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
                  CALL parf_dudx(uuf(:,:,:,4),myindj)  !d/dx_j[ 1/rho*dp/dx_i ]
                  CALL parftort(uuf(:,:,:,4),uur(:,:,:,4)) 
                  uur(:,:,:,4)=uur(:,:,:,4)*myu(:,:,:,nvel(myindj))*myu(:,:,:,nden)
                  CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4)) !rho*u_j*d/dx_j[ 1/rho*dp/dx_i ]
                  CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[ rho*u_j*d/dx_j( 1/rho*dp/dx_i ) ]
                  uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,4)
               END DO
            END DO
            CALL parf_invlaplacian(uuf(:,:,:,5)) !dp/dt
            CALL parftort(uuf(:,:,:,5),uur(:,:,:,4)) !dp/dt
            IF (bigiter==1) myu(:,:,:,neng) = uur(:,:,:,4) !dp^0/dt
          END IF
         END DO
         IF (rhotype==1) THEN
           uur(:,:,:,6) = myu(:,:,:,nden)*(uur(:,:,:,5)/myu(:,:,:,nprs))**(1.0_pr/gammR)  !rho=rho^0 * (P/P^0) ** (1/gamma)
         ELSE
           uur(:,:,:,6) = myu(:,:,:,nden)* (1.0_pr + (uur(:,:,:,5)/myu(:,:,:,nprs)-1.0_pr)/gammR)  !rho=rho^0 * (1+(P/P^0-1)/gamma)
         END IF
         uur(:,:,:,6) = uur(:,:,:,6)-myu(:,:,:,nden) !rho1
 
         IF (u2type .EQ. 1) THEN
           CALL mysumr(1.0_pr/myu(:,:,:,nden),const)
           const=const/REAL(ntot,pr)
           DO i=1,3
              CALL mysumr(myu(:,:,:,nvel(i))*uur(:,:,:,6)/myu(:,:,:,nden),avgspot) !<rho^1*u^01_j/rho^0>
              avgspot=avgspot/REAL(ntot,pr)
              uur(:,:,:,i) = ((u2avg+avgspot)/const-uur(:,:,:,6)*myu(:,:,:,nvel(i)))/myu(:,:,:,nden) !u^2_j
           END DO 
         ELSEIF (u2type .EQ. 2) THEN
           uuf(:,:,:,1) = 0.0_pr
           DO myindi=1,3
              uur(:,:,:,3)=myu(:,:,:,nden)*myu(:,:,:,nvel(myindi)) !rho*u_i
              CALL parrtoft(uur(:,:,:,3),uuf(:,:,:,3)) 
              CALL parf_dudx(uuf(:,:,:,3),myindi)  !drho*u_i/dx_i
              uuf(:,:,:,1) = uuf(:,:,:,1) + uuf(:,:,:,3)
           END DO
           CALL parftort(uuf(:,:,:,1),uur(:,:,:,3)) !drho*u_i/dx_i
           DO kk=1,nxyz_r(3)
            DO jj=1,nxyz_r(2)
             DO ii=1,nxyz_r(1)
              uur(ii,jj,kk,1) = SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))*cp_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))*cp_in(Nspec) !cp
              uur(ii,jj,kk,2) = SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1))+(1.0_pr-SUM(myu(ii,jj,kk,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) !R
             END DO
            END DO
           END DO
           uur(:,:,:,1) = uur(:,:,:,1)/(uur(:,:,:,1)-uur(:,:,:,2)) !gamma=cp/(cp-R)
           uur(:,:,:,3) = -myu(:,:,:,nden)/uur(:,:,:,1)/myu(:,:,:,nprs)*(uur(:,:,:,4) - uur(:,:,:,5)/myu(:,:,:,nprs)*myu(:,:,:,neng) - (uur(:,:,:,5)-myu(:,:,:,nprs))/myu(:,:,:,nden)*uur(:,:,:,3))
                        !-drho'/dt = -1/c0^2*[dp/dt - p/p^0*dp^0/dt - (p-p^0)/rho^0*drho^0*u^01_i/dx_i]
           CALL parrtoft(uur(:,:,:,3),uuf(:,:,:,3)) 
           CALL parf_invlaplacian(uuf(:,:,:,3)) !g
           CALL mysumr(1.0_pr/myu(:,:,:,nden),const) 
           const=const/REAL(ntot,pr)
           DO myindj=1,3
              uuf(:,:,:,1) = uuf(:,:,:,3) !g
              CALL parf_dudx(uuf(:,:,:,1),myindj)  !dg/dx_j
              CALL parftort(uuf(:,:,:,1),uur(:,:,:,myindj)) 
              CALL mysumr(uur(:,:,:,myindj)/myu(:,:,:,nden),avgspot) 
              avgspot=avgspot/REAL(ntot,pr)
              uur(:,:,:,myindj) = uur(:,:,:,myindj) - avgspot/const !dg/dx_j - <1/rho^0*dg_dx_j>/<1/rho^0> ...
              CALL mysumr(myu(:,:,:,nvel(myindj))*uur(:,:,:,6)/myu(:,:,:,nden),avgspot) !<rho^1*u^01_j/rho^0>
              avgspot=avgspot/REAL(ntot,pr)
              uur(:,:,:,myindj) = uur(:,:,:,myindj) - (myu(:,:,:,nvel(myindj))*uur(:,:,:,6) - avgspot/const) !... - (rho^1*u^01_j - <rho^1*u^01_j/rho^0>/<1/rho^0>)
              uur(:,:,:,myindj) = (uur(:,:,:,myindj) + u2avg/const)/myu(:,:,:,nden) !u^2_j
           END DO
         ELSE
           uur(:,:,:,1:3) = 0.0_pr !u^2_j=0
         END IF
         IF (myverblev.GT.0) PRINT *, par_rank, 'MAXABS u2 VELOCITY: ', MAXVAL(ABS(uur(:,:,:,1:3)))
         uur(:,:,:,6) = uur(:,:,:,6)+myu(:,:,:,nden) !rho
      
         !myu(:,nden) = rho^0
         !myu(:,nvel(1):nvel(3)) = u^01 (was u^0)
         !myu(:,neng) = dp^0/dt 
         !myu(:,nspc(1):nspc(Nspec-1)) = Y_l
         !myu(:,nprs) = p^0
         !uur(:,1:3) = u^2
         !uur(:,4) = dp/dt
         !uur(:,5) = p
         !uur(:,6) = rho

         myu(:,:,:,nprs) = uur(:,:,:,5)
         myu(:,:,:,neng) = uur(:,:,:,6)
      
         !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
         IF (checkdivg) THEN
            DO i=1,3
               CALL parrtoft(myu(:,:,:,nvel(i)),uuf(:,:,:,3+i))
            END DO
            CALL parf_checkdivgfull(uuf(:,:,:,4:6))
            PRINT *, par_rank, 'MAXABS VELOCITY: ', MAXVAL(ABS(myu(:,:,:,nvel(1):nvel(3))))
        
            uuf(:,:,:,5)=0.0_pr
            CALL parrtoft(uur(:,:,:,5),uuf(:,:,:,6))
            DO myindi=1,3
               uuf(:,:,:,4)=uuf(:,:,:,6) !P
               CALL parf_dudx(uuf(:,:,:,4),myindi)  !dP/dx_i
               CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
               uur(:,:,:,4)=uur(:,:,:,4)/myu(:,:,:,nden)  ! 1/rho*dP/dx_i
               CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
               CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i[1/rho*dP/dx_i]
               uuf(:,:,:,5)=uuf(:,:,:,5) + uuf(:,:,:,4)  
            END DO
            CALL parftort(uuf(:,:,:,5),uur(:,:,:,5))
            CALL mysumr(uur(:,:,:,5),avgspot)
            CALL myminr(uur(:,:,:,5),minspot)
            CALL mymaxr(uur(:,:,:,5),maxspot)
            IF (par_rank == 0) THEN
               PRINT *, par_rank, 'EQC1', ' CHECKING WITH EQUATION:  MAXMINAVG(d/dx_i[1/rho * dp/dx_i]) = '
               PRINT *, par_rank, 'EQC1', maxspot
               PRINT *, par_rank, 'EQC1', minspot
               PRINT *, par_rank, 'EQC1', avgspot/REAL(ntot,pr)
            END IF
       
            uuf(:,:,:,4)=uuf(:,:,:,6) !P
            CALL parf_laplacian(uuf(:,:,:,4))
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            CALL mysumr(uur(:,:,:,4),avgspot)
            CALL myminr(uur(:,:,:,4),minspot)
            CALL mymaxr(uur(:,:,:,4),maxspot)
            IF (par_rank == 0) THEN
               PRINT *, par_rank, 'EQC2', ' LAPLACIAN OF PRESSURE:   MAXMINAVG(d^2 p/dx_i dx_i) = '
               PRINT *, par_rank, 'EQC2', maxspot
               PRINT *, par_rank, 'EQC2', minspot
               PRINT *, par_rank, 'EQC2', avgspot/REAL(ntot,pr)
            END IF
     
            IF (mydebug) CALL mycheck(uuf(:,:,:,1:6),nxyz_f,myu(:,:,:,nden),nxyz_r,ntot,2,tempp)
         END IF
         !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

         uur(:,:,:,1:3) = myu(:,:,:,nvel(1):nvel(3)) + uur(:,:,:,1:3) !u_i
         uur(:,:,:,4)   = myu(:,:,:,nspc(1)) !Y_1
         uur(:,:,:,5)   = myu(:,:,:,nprs) !p
         uur(:,:,:,6)   = myu(:,:,:,neng) !rho 
 
        END IF  !iter=1
        IF (j_lev.LE.myj_IC) THEN
           CALL getIDs(nlocal,x,Nxyz_init,Lxyz_init,myID)
           CALL myshare(utemp(:,1:6),nlocal,myID,6,uur(:,:,:,1:6))
           u(:,nvel(1):nvel(dim)) = utemp(:,1:3)
           u(:,nspc(1))           = utemp(:,4)
           u(:,nprs)              = utemp(:,5)
           u(:,nden)              = utemp(:,6)
           DO i=1,nlocal
              u(i,neng) = u(i,nprs)*( (SUM(u(i,nspc(1):nspc(Nspec-1))*cp_in(1:Nspec-1))+(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))*cp_in(Nspec)) / &
                                      (SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1))+(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec))-1.0_pr ) + &
                          0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)*u(i,nden)
           END DO
           DO i=1,dim
              u(:,nvel(i))=u(:,nvel(i))*u(:,nden)
           END DO
           DO i=1,Nspec-1
              u(:,nspc(i))=u(:,nspc(i))*u(:,nden)
           END DO
        ELSE
           IF (myverblev>0) PRINT *, par_rank, 'NONE FILLED (ONLY INTERPOLATED) for iter=', iter
        END IF

        IF (bigi.lt.myiter .AND. iter.eq.1) mystart=.TRUE.
        IF (mystart) CALL user_stats(u,j_mn,1)
       END DO !bigi=1,myiter

       IF (iter .EQ. -1 .AND. ALLOCATED(uur)) DEALLOCATE(uur)

       IF (myverblev.GT.0 .AND. par_rank==0) PRINT *, par_rank, 'iter= ', iter
       IF (myverblev.GT.0) PRINT *, par_rank, 'nlocal= ', nlocal
       maxMa = MAXVAL(SQRT(SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden)/u(:,nprs)))
       CALL parallel_global_sum(REALMAXVAL=maxMa)
       MAreport=maxMa
       IF (par_rank.EQ.0) THEN
          PRINT *, '*****************AFTER************************************'
          PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
          PRINT *, 'max Ma = ', maxMa
          PRINT *, 'IC iter= ', iter,           '  t       = ', t
          PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt 
          PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
          PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
          PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
          PRINT *, 'n_all  = ', fullnwlt,       '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
          PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
          PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
          PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
          PRINT *, '**********************************************************'
       END IF
      END IF
      MAXeta=0.0_pr
      MINeta=1.0e12_pr
  END SUBROUTINE user_initial_conditions

  SUBROUTINE testfft(mynxyzr, mynxyzf, mynxyzi)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: mynxyzr(3), mynxyzf(3),mynxyzi(3)
    INTEGER ii,jj,kk
    REAL (pr) :: myuur(mynxyzr(1),mynxyzr(2),mynxyzr(3))
    REAL (pr) :: myuuf(mynxyzf(1),mynxyzf(2),mynxyzf(3))
           DO kk=1,mynxyzr(3)
            DO jj=1,mynxyzr(2)
             DO ii=1,mynxyzr(1)
                !   uur(ii,jj,kk,1) = SIN(15*2*pi*(ii-1)/Nxyz_init(1)) + COS(12*2*pi*(ii-1)/Nxyz_init(1)) + SIN(9*2*pi*(jj-1)/Nxyz_init(2)) &
                !                     - COS(13*2*pi*(jj-1)/Nxyz_init(2)) - SIN(8*2*pi*(kk-1)/Nxyz_init(3)) + COS(11*2*pi*(kk-1)/Nxyz_init(3))
                !   uur(ii,jj,kk,1) = 15 + SIN(-5*2*pi*(ii-1)/Nxyz_init(1) + 3*2*pi*(jj-1)/Nxyz_init(2) + 7*2*pi*(kk-1)/Nxyz_init(3)) &
                !                     + COS(-2*pi*(ii-1)/Nxyz_init(1) + 4*2*pi*(jj-1)/Nxyz_init(2) + 2*2*pi*(kk-1)/Nxyz_init(3)) &
                !                     !+ SIN(15*2*pi*(ii-1)/Nxyz_init(1)) + COS(12*2*pi*(ii-1)/Nxyz_init(1)) + SIN(9*2*pi*(jj-1)/Nxyz_init(2)) &
                !                     - COS(13*2*pi*(jj-1)/Nxyz_init(2)) - SIN(8*2*pi*(kk-1)/Nxyz_init(3)) + COS(11*2*pi*(kk-1)/Nxyz_init(3))
                myuur(ii,jj,kk) = SIN(10*2*pi*(jj-1)/mynxyzi(2))! + 7*2*pi*(kk-1)/Nxyz_init(3)) + COS(4*2*pi*(jj-1)/Nxyz_init(2) - 2*2*pi*(kk-1)/Nxyz_init(3)) 
             END DO
            END DO
           END DO
           CALL parrtoft(myuur(:,:,:),myuuf(:,:,:))
           DO kk=1,mynxyzf(3)
            DO jj=1,mynxyzf(2)
             DO ii=1,mynxyzf(1)
                IF (ABS(myuuf(ii,jj,kk))>1.0e-8_pr) THEN
                PRINT *, ii,jj,kk,myuuf(ii,jj,kk)
                PAUSE
                END IF
             END DO
            END DO
           END DO
  END SUBROUTINE testfft 
 
  SUBROUTINE mycheck(uuin,Ncheck,uden,ncheckloc,ntot,checkflag,tempp)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: Ncheck(3), checkflag, ncheckloc(3), ntot
    REAL (pr), INTENT(IN) :: uuin(Ncheck(1),Ncheck(2),Ncheck(3),6)
    REAL (pr), INTENT(IN) :: uden(ncheckloc(1),ncheckloc(2),ncheckloc(3))
    REAL (pr), DIMENSION (12), INTENT(IN) :: tempp
    REAL (pr), SAVE, ALLOCATABLE, DIMENSION(:,:,:,:) :: mycheckersf
    REAL (pr) :: uuf(Ncheck(1),Ncheck(2),Ncheck(3),6)
    REAL (pr) :: uur(ncheckloc(1),ncheckloc(2),ncheckloc(3),6)
    REAL (pr) :: maxspot, minspot, avgspot
    INTEGER :: myindi

      IF (NOT(ALLOCATED(mycheckersf))) ALLOCATE(mycheckersf(Ncheck(1),Ncheck(2),Ncheck(3),6))

      uuf(:,:,:,:) = uuin(:,:,:,:)
      IF (checkflag==1) THEN
         mycheckersf(:,:,:,1)=uuf(:,:,:,4) !d^2(g)/dx_idx_i
         mycheckersf(:,:,:,4)=uuf(:,:,:,6) !g
         uuf(:,:,:,5)=0.0_pr
         DO myindi=1,3
            uuf(:,:,:,4)=uuf(:,:,:,6) !g
            CALL parf_dudx(uuf(:,:,:,4),myindi)  ! dg/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            uur(:,:,:,4)=uur(:,:,:,4)*uden(:,:,:) !rho*dg/dx_i
            CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i(rho*dg/dx_i)
            uuf(:,:,:,5) = uuf(:,:,:,5) + uuf(:,:,:,4)
         END DO
         mycheckersf(:,:,:,6)=uuf(:,:,:,5) !d/dx_i(rho*dg/dx_i)
      ELSE
         mycheckersf(:,:,:,2)=uuf(:,:,:,5)
         mycheckersf(:,:,:,3)=uuf(:,:,:,4)
         !mycheckersf(:,:,:,3)=d^2 p/dx_i dx_i
         !mycheckersf(:,:,:,2)=d/dx_i[1/rho * dp/dx_i]
         !mycheckersf(:,:,:,6)=d/dx_i [rho * dg/dx_i]
         !mycheckersf(:,:,:,1)=d^2 g/dx_i dx_i
         !mycheckersf(:,:,:,4)=g
         !uuf(:,:,:,6)        =p

         DO myindi=1,3
            uuf(:,:,:,4)=mycheckersf(:,:,:,4) !g
            uuf(:,:,:,5)=uuf(:,:,:,6) !p
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !dg/dx_i
            CALL parf_dudx(uuf(:,:,:,5),myindi)  !dp/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            CALL parftort(uuf(:,:,:,5),uur(:,:,:,5))
            uur(:,:,:,5)=ABS(uur(:,:,:,5)/uden(:,:,:)-uur(:,:,:,4)-tempp(myindi))
            maxspot=MAXVAL(uur(:,:,:,5))
            minspot=MINVAL(uur(:,:,:,5))
            avgspot=SUM(uur(:,:,:,5)**2)
            CALL parallel_global_sum(REALMAXVAL=maxspot)
            CALL parallel_global_sum(REALMINVAL=minspot)
            CALL parallel_global_sum(REAL=avgspot)
            IF (par_rank == 0) THEN
               PRINT *, par_rank, 'EQC3', ' MMR (1/rho*dp/dx_i)-(dg/dx_i+M_i) for i=',myindi
               PRINT *, par_rank, 'EQC3', maxspot
               PRINT *, par_rank, 'EQC3', minspot
               PRINT *, par_rank, 'EQC3', SQRT(avgspot)/REAL(ntot,pr)
            END IF
         END DO
     
         mycheckersf(:,:,:,5)=mycheckersf(:,:,:,1)-mycheckersf(:,:,:,3)
         CALL parftort(mycheckersf(:,:,:,5),uur(:,:,:,5))
         uur(:,:,:,5)=ABS(uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC4', ' MMR (d^2 g/dx_i dx_i) - (d^2 p/dx_i dx_i)= '
            PRINT *, par_rank, 'EQC4', maxspot
            PRINT *, par_rank, 'EQC4', minspot
            PRINT *, par_rank, 'EQC4', SQRT(avgspot)/REAL(ntot,pr)
         END IF

         CALL parftort(mycheckersf(:,:,:,1),uur(:,:,:,4))
         CALL parftort(mycheckersf(:,:,:,3),uur(:,:,:,5))
         uur(:,:,:,5)=ABS(uden(:,:,:)*uur(:,:,:,4)-uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC5', ' MMR (rho*d^2 g/dx_i dx_i) - (d^2 p/dx_i dx_i)= '
            PRINT *, par_rank, 'EQC5', maxspot
            PRINT *, par_rank, 'EQC5', minspot
            PRINT *, par_rank, 'EQC5', SQRT(avgspot)/REAL(ntot,pr)
         END IF
 
         mycheckersf(:,:,:,5)=mycheckersf(:,:,:,2)-mycheckersf(:,:,:,1)
         CALL parftort(mycheckersf(:,:,:,5),uur(:,:,:,5))
         uur(:,:,:,5)=ABS(uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC6', ' MMR (d^2 g/dx_i dx_i) - (d/dx_i[1/rho * dp/dx_i])= '
            PRINT *, par_rank, 'EQC6', maxspot
            PRINT *, par_rank, 'EQC6', minspot
            PRINT *, par_rank, 'EQC6', SQRT(avgspot)/REAL(ntot,pr)
         END IF

         uur(:,:,:,5)=0.0_pr
         DO myindi=1,3
            CALL parrtoft(uden(:,:,:),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !drho/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            uur(:,:,:,5) = uur(:,:,:,5) + uur(:,:,:,4)*tempp(myindi)  ! M_i * drho/dx_i
         END DO
         CALL parrtoft(uur(:,:,:,5),uuf(:,:,:,5))     
         mycheckersf(:,:,:,5) = mycheckersf(:,:,:,3) - mycheckersf(:,:,:,6) - uuf(:,:,:,5)
         CALL parftort(mycheckersf(:,:,:,5),uur(:,:,:,5))
         uur(:,:,:,5)=ABS(uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC7', ' MMR (d^2 p/dx_i dx_i)-(d/dx_i[rho*dg/dx_i]+M_i*drho/dx_i)= '
            PRINT *, par_rank, 'EQC7', maxspot
            PRINT *, par_rank, 'EQC7', minspot
            PRINT *, par_rank, 'EQC7', SQRT(avgspot)/REAL(ntot,pr)
         END IF

         uur(:,:,:,5)=0.0_pr
         DO myindi=1,3
            CALL parrtoft(uden(:,:,:),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !drho/dx_i
            mycheckersf(:,:,:,5)=uuf(:,:,:,4)
            uuf(:,:,:,4)=mycheckersf(:,:,:,4) !g
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !dg/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            maxspot=MAXVAL(uur(:,:,:,4))
            minspot=MINVAL(uur(:,:,:,4))
            avgspot=SUM(uur(:,:,:,4)**2)
            CALL parallel_global_sum(REALMAXVAL=maxspot)
            CALL parallel_global_sum(REALMINVAL=minspot)
            CALL parallel_global_sum(REAL=avgspot)
            IF (par_rank == 0) THEN
               PRINT *, par_rank, 'EQC8', ' MAXDIFF,MINDIFF,RMSDIFF (dg/dx_i) for i=',myindi
               PRINT *, par_rank, 'EQC8', maxspot
               PRINT *, par_rank, 'EQC8', minspot
               PRINT *, par_rank, 'EQC8', SQRT(avgspot)/REAL(ntot,pr)
            END IF
            CALL parftort(mycheckersf(:,:,:,5),uur(:,:,:,6))
            uur(:,:,:,5)=uur(:,:,:,5) + uur(:,:,:,6)*(uur(:,:,:,4)+tempp(myindi))  ! M_i * drho/dx_i
         END DO
     
         uur(:,:,:,5) = ABS(uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC9', ' MAXDIFF,MINDIFF,RMSDIFF (drho/dx_i dg/dx_i)+(drho/dx_i M_i)= '
            PRINT *, par_rank, 'EQC9', maxspot
            PRINT *, par_rank, 'EQC9', minspot
            PRINT *, par_rank, 'EQC9', SQRT(avgspot)/REAL(ntot,pr)
         END IF
         CALL parrtoft(uur(:,:,:,5),mycheckersf(:,:,:,5))

         uur(:,:,:,5)=0.0_pr
         DO myindi=1,3
            CALL parrtoft(uden(:,:,:),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !drho/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            maxspot=MAXVAL(uur(:,:,:,4))
            minspot=MINVAL(uur(:,:,:,4))
            avgspot=SUM(uur(:,:,:,4)**2)
            CALL parallel_global_sum(REALMAXVAL=maxspot)
            CALL parallel_global_sum(REALMINVAL=minspot)
            CALL parallel_global_sum(REAL=avgspot)
            IF (par_rank == 0) THEN
               PRINT *, par_rank, 'EQC10', ' MAXDIFF,MINDIFF,RMSDIFF (drho/dx_i) for i=',myindi
               PRINT *, par_rank, 'EQC10', maxspot
               PRINT *, par_rank, 'EQC10', minspot
               PRINT *, par_rank, 'EQC10', SQRT(avgspot)/REAL(ntot,pr)
            END IF
 
            uur(:,:,:,6)=uur(:,:,:,4)
            uuf(:,:,:,4)=uuf(:,:,:,6) !p
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !dp/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            maxspot=MAXVAL(uur(:,:,:,4))
            minspot=MINVAL(uur(:,:,:,4))
            avgspot=SUM(uur(:,:,:,4)**2)
            CALL parallel_global_sum(REALMAXVAL=maxspot)
            CALL parallel_global_sum(REALMINVAL=minspot)
            CALL parallel_global_sum(REAL=avgspot)
            IF (par_rank == 0) THEN
               PRINT *, par_rank, 'EQC11', ' MAXDIFF,MINDIFF,RMSDIFF (dp/dx_i) for i=',myindi
               PRINT *, par_rank, 'EQC11', maxspot
               PRINT *, par_rank, 'EQC11', minspot
               PRINT *, par_rank, 'EQC11', SQRT(avgspot)/REAL(ntot,pr)
            END IF
            uur(:,:,:,5) = uur(:,:,:,5) + uur(:,:,:,6)*uur(:,:,:,4)/uden(:,:,:)
         END DO

         uur(:,:,:,5) = ABS(uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC12', ' MAXDIFF,MINDIFF,RMSDIFF (1/rho*drho/dx_i dp/dx_i)= '
            PRINT *, par_rank, 'EQC12', maxspot
            PRINT *, par_rank, 'EQC12', minspot
            PRINT *, par_rank, 'EQC12', SQRT(avgspot)/REAL(ntot,pr)
         END IF
         CALL parrtoft(uur(:,:,:,5),uuf(:,:,:,6))

         CALL parftort(mycheckersf(:,:,:,1),uur(:,:,:,4))
         CALL parftort(mycheckersf(:,:,:,3),uur(:,:,:,6))
         uur(:,:,:,5) = ABS(uur(:,:,:,5)+uden(:,:,:)*uur(:,:,:,4)-uur(:,:,:,6))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC13', ' MMR (rho*d^2g-d^2p+1/rho*drho/dx_i*dp/dx_i)= '
            PRINT *, par_rank, 'EQC13', maxspot
            PRINT *, par_rank, 'EQC13', minspot
            PRINT *, par_rank, 'EQC13', SQRT(avgspot)/REAL(ntot,pr)
         END IF

         CALL parftort(mycheckersf(:,:,:,5),uur(:,:,:,5))
         uur(:,:,:,5) = ABS(uur(:,:,:,5)+uden(:,:,:)*uur(:,:,:,4)-uur(:,:,:,6))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC14', ' MMR (rho*d^2g-d^2p+dg/dx_i*drho/dx_i+M_i*drho/dx_i)= '
            PRINT *, par_rank, 'EQC14', maxspot
            PRINT *, par_rank, 'EQC14', minspot
            PRINT *, par_rank, 'EQC14', SQRT(avgspot)/REAL(ntot,pr)
         END IF

         uuf(:,:,:,6) = uuf(:,:,:,6) - mycheckersf(:,:,:,5)
         CALL parftort(mycheckersf(:,:,:,5),uur(:,:,:,5))
         uur(:,:,:,5) = ABS(uur(:,:,:,5))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC15', ' MMR (dg*drho+M*drho-1/rho*drho*dp)= '
            PRINT *, par_rank, 'EQC15', maxspot
            PRINT *, par_rank, 'EQC15', minspot
            PRINT *, par_rank, 'EQC15', SQRT(avgspot)/REAL(ntot,pr)
         END IF

         CALL parftort(mycheckersf(:,:,:,1),uur(:,:,:,6))
         uur(:,:,:,6) = uur(:,:,:,6)*uden(:,:,:) !rho*d^2g/dx_idx_i
         DO myindi=1,3
            CALL parrtoft(uden(:,:,:),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !drho/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            uuf(:,:,:,4)=mycheckersf(:,:,:,4) !g
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !dg/dx_i
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,5))
            uur(:,:,:,6)=uur(:,:,:,6) + uur(:,:,:,4)*uur(:,:,:,5)  ! dg/dx_i*drho/dx_i + rho*d^2g/dx_idx_i
            uur(:,:,:,4)=uur(:,:,:,5)*uden(:,:,:) !rho*dg/dx_i
            CALL parrtoft(uur(:,:,:,4),uuf(:,:,:,4))
            CALL parf_dudx(uuf(:,:,:,4),myindi)  !d/dx_i [rho * dg/dx_i]
            CALL parftort(uuf(:,:,:,4),uur(:,:,:,4))
            uur(:,:,:,6)=uur(:,:,:,6) - uur(:,:,:,4)  ! dg/dx_i*drho/dx_i + rho*d^2g/dx_idx_i - d/dx_i [rho * dg/dx_i]
         END DO
         uur(:,:,:,5) = ABS(uur(:,:,:,6))
         maxspot=MAXVAL(uur(:,:,:,5))
         minspot=MINVAL(uur(:,:,:,5))
         avgspot=SUM(uur(:,:,:,5)**2)
         CALL parallel_global_sum(REALMAXVAL=maxspot)
         CALL parallel_global_sum(REALMINVAL=minspot)
         CALL parallel_global_sum(REAL=avgspot)
         IF (par_rank == 0) THEN
            PRINT *, par_rank, 'EQC16', ' MMR (dg*drho+rho*d^2g-d/dx_i[rho*dg/dx_i])= '
            PRINT *, par_rank, 'EQC16', maxspot
            PRINT *, par_rank, 'EQC16', minspot
            PRINT *, par_rank, 'EQC16', SQRT(avgspot)/REAL(ntot,pr)
         END IF
      END IF
  END SUBROUTINE mycheck

  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs
  END SUBROUTINE user_algebraic_BC_rhs

  FUNCTION user_chi (nlocal, t_local)
    IMPLICIT NONE
    INTEGER,          INTENT (IN) :: nlocal
    REAL (pr),        INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    user_chi(:) = 0.0_pr
  END FUNCTION user_chi

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated  
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER, PARAMETER :: meth=1

    INTEGER :: i, j, l, ie, shift, tempintd, jshift
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,3) :: props

    user_rhs = 0.0_pr
    DO l = 1,Nspec-1
       v(:,dim+1+l) = u_integrated(:,nspc(l))/u_integrated(:,nden)
    END DO
    p(:) = (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))  !Y_Nspec
    props(:,1) = p(:)*cp_in(Nspec) !cp_Nspec
    props(:,2) = p(:)/MW_in(Nspec) !R_Nspec
    DO l=1,Nspec-1
       props(:,1) = props(:,1) + v(:,dim+1+l)*cp_in(l) !cp
       props(:,2) = props(:,2) + v(:,dim+1+l)/MW_in(l) !R
    END DO
    p(:) = (u_integrated(:,neng)-0.5_pr*SUM(u_integrated(:,nvel(1):nvel(dim))**2,DIM=2)/u_integrated(:,nden))/(props(:,1)/props(:,2)-1.0_pr)  !pressure
    v(:,dim+1) = p(:)/props(:,2)/u_integrated(:,nden)  !Temperature
    DO i = 1, dim
       v(:,i) = u_integrated(:,nvel(i)) / u_integrated(:,nden) ! u_i
    END DO
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    DO j = 1, dim
       jshift=ne*(j-1)
       F(:,nden+jshift) = F(:,nden+jshift) + u_integrated(:,nvel(j)) ! rho*u_j
       DO i = 1, dim
          F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) + u_integrated(:,nvel(i))*v(:,j) ! rho*u_i*u_j
       END DO
       F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + p(:) ! rho*u_i^2+p
       F(:,neng+jshift) = F(:,neng+jshift) + ( u_integrated(:,neng) + p(:) )*v(:,j) ! (rho*e+p)*u_j
       DO l=1,Nspec-1
          F(:,nspc(l)+jshift) = F(:,nspc(l)+jshift) + v(:,dim+1+l)*u_integrated(:,nvel(j)) ! rho*Y*u_j
       END DO  
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j & dY_l/dx_j
       p(:)=(1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))
       props(:,1)=p(:)*mu_in(Nspec)  !mu_Nspec
       props(:,2)=p(:)*kk_in(Nspec)  !kk_Nspec
       props(:,3)=p(:)*bD_in(Nspec)  !bD_Nspec
       DO l=1,Nspec-1
          props(:,1)=props(:,1)+v(:,dim+1+l)*mu_in(l)  !mu
          props(:,2)=props(:,2)+v(:,dim+1+l)*kk_in(l)  !kk
          props(:,3)=props(:,3)+v(:,dim+1+l)*bD_in(l)  !bD
       END DO
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) )  !rho*u_i*u_j - 2*mu*S_ij/Re  
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)  !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) )*v(:,i)  !(e+p)*u_j - u_i*2*mu*S_ij/Re 
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) - props(:,2)*du(dim+1,:,j)  
                                                                                  !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspec-1
             F(:,neng+jshift) =  F(:,neng+jshift) - u_integrated(:,nden)*cp_in(l)*v(:,dim+1)*props(:,3)*du(dim+1+l,:,j)
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) +  u_integrated(:,nden)*cp_in(Nspec)*v(:,dim+1)*props(:,3)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1)
          DO l=1,Nspec-1
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - u_integrated(:,nden)*props(:,3)*du(dim+1+l,:,j)
          END DO
       END DO
    END IF
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         DO l=1,Nspec-1
            user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)-v(:,dim+1+l)*u_integrated(:,nvel(j))*gr_in(l+Nspec*(j-1))
         END DO
         user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,nvel(j))*gr_in(Nspec*j)
      END DO
    END IF
    tempintd=ne*dim
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, ne
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1
             user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_integrated(:,nspc(l))
          END DO
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_integrated(:,nden)-SUM(u_integrated(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    INTEGER :: i, j, l, ie, shift, vshift, jshift, tempintd
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,(dim+Nspec)*2) :: v_prev ! velocity components + temperature
    REAL (pr), DIMENSION (ng) :: p, p_prev
    REAL (pr), DIMENSION (ng,3) :: props, props_prev

    user_Drhs = 0.0_pr
    vshift = dim+Nspec
    DO l=1,Nspec-1
       v_prev(:,dim+1+l) = u_prev(:,nspc(l))/u_prev(:,nden)
       v_prev(:,vshift+dim+1+l) = u_p(:,nspc(l))/u_prev(:,nden) - u_prev(:,nspc(l))*u_p(:,nden)/u_prev(:,nden)**2
    END DO
    p_prev(:) = (1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))  !Y0_Nspec
    p(:)      =        -SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)  !Y'_Nspec
    props_prev(:,1) = p_prev(:)*cp_in(Nspec) !cp0_Nspec
    props_prev(:,2) = p_prev(:)/MW_in(Nspec) !R0_Nspec
    props(:,1)      = p(:)*cp_in(Nspec) !cp'_Nspec
    props(:,2)      = p(:)/MW_in(Nspec) !R'_Nspec
    DO l=1,Nspec-1
       props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*cp_in(l) !cp0
       props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)/MW_in(l) !R0
       props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*cp_in(l) !cp'
       props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)/MW_in(l) !R'
    END DO
    p_prev(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden))/(props_prev(:,1)/props_prev(:,2)-1.0_pr)  !pressure
    p(:) = (u_prev(:,neng)-0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden)) * (props_prev(:,1)*props(:,2)-props(:,1)*props_prev(:,2)) / (props_prev(:,1)-props_prev(:,2))**2 + &
           (u_p(:,neng)+0.5_pr*SUM(u_prev(:,nvel(1):nvel(dim))**2,DIM=2)/u_prev(:,nden)**2*u_p(:,nden)-SUM(u_prev(:,nvel(1):nvel(dim))*u_p(:,nvel(1):nvel(dim)),DIM=2)/u_prev(:,nden)) /  &
             (props_prev(:,1)/props_prev(:,2)-1.0_pr) 
    v_prev(:,dim+1) = p_prev(:)/props_prev(:,2)/u_prev(:,nden)  !Temperature
    v_prev(:,vshift+dim+1) = (p(:)-p_prev(:)*(props(:,2)/props_prev(:,2)+u_p(:,nden)/u_prev(:,nden)))/props_prev(:,2)/u_prev(:,nden)  !Temperature
    DO i = 1, dim
       v_prev(:,i) = u_prev(:,nvel(i)) / u_prev(:,nden) ! u_i
       v_prev(:,vshift+i) = u_p(:,nvel(i))/u_prev(:,nden) - u_prev(:,nvel(i))*u_p(:,nden)/u_prev(:,nden)**2  !u_i
    END DO
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:) = 0.0_pr
    DO j = 1, dim
       jshift=ne*(j-1)
       F(:,nden+jshift) = F(:,nden+jshift) + u_p(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) + u_prev(:,nvel(i))*v_prev(:,vshift+j) + u_p(:,nvel(i))*v_prev(:,j)
       END DO
       F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng+jshift) = F(:,neng+jshift) + (u_p(:,neng) + p(:))*v_prev(:,j) + (u_prev(:,neng) + p_prev(:))*v_prev(:,vshift+j)  ! ((e+p)*u_j)'
       DO l=1,Nspec-1
          F(:,nspc(l)+jshift) = F(:,nspc(l)+jshift) + v_prev(:,vshift+dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u_p(:,nvel(j))
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       tempintd = 2*vshift
       CALL c_diff_fast(v_prev(:,:), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd) ! du'_i/dx_j & dT'/dx_j
       p_prev(:) = (1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))  !Y0_Nspec
       p(:)      =        -SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)  !Y'_Nspec
       props_prev(:,1) = p_prev(:)*mu_in(Nspec)  !mu0_Nspec
       props_prev(:,2) = p_prev(:)*kk_in(Nspec)  !kk0_Nspec
       props_prev(:,3) = p_prev(:)*bD_in(Nspec)  !bD0_Nspec
       props(:,1)      = p(:)*mu_in(Nspec)  !mu'_Nspec
       props(:,2)      = p(:)*kk_in(Nspec)  !kk'_Nspec
       props(:,3)      = p(:)*bD_in(Nspec)  !bD'_Nspec
       DO l=1,Nspec-1
          props_prev(:,1) = props_prev(:,1) + v_prev(:,dim+1+l)*mu_in(l)  !mu0
          props_prev(:,2) = props_prev(:,2) + v_prev(:,dim+1+l)*kk_in(l)  !kk0
          props_prev(:,3) = props_prev(:,3) + v_prev(:,dim+1+l)*bD_in(l)  !bD0
          props(:,1)      = props(:,1)      + v_prev(:,vshift+dim+1+l)*mu_in(l)  !mu'
          props(:,2)      = props(:,2)      + v_prev(:,vshift+dim+1+l)*kk_in(l)  !kk'
          props(:,3)      = props(:,3)      + v_prev(:,vshift+dim+1+l)*bD_in(l)  !bD'
       END DO
       p(:) = du(vshift+1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(vshift+i,:,i) !du'_i/dx_i
       END DO
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) )  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:)  !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - props_prev(:,1)*( du(vshift+i,:,j)+du(vshift+j,:,i) )*v_prev(:,i)  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*props_prev(:,1)*p(:)*v_prev(:,j) - props_prev(:,2)*du(vshift+dim+1,:,j) 
                                                                                             !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspec-1
             F(:,neng+jshift) =  F(:,neng+jshift) - u_prev(:,nden)*cp_in(l)*v_prev(:,dim+1)*props_prev(:,3)*du(vshift+dim+1+l,:,j)
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) +  u_prev(:,nden)*cp_in(Nspec)*v_prev(:,dim+1)*props_prev(:,3)*SUM(du(vshift+dim+2:vshift+dim+Nspec,:,j),DIM=1)
          DO l=1,Nspec-1
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - u_prev(:,nden)*props_prev(:,3)*du(vshift+dim+1+l,:,j)
          END DO
       END DO

       p_prev(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p_prev(:) = p_prev(:) + du(i,:,i) !du0_i/dx_i
       END DO
       DO j = 1, dim
          jshift=ne*(j-1)
          DO i = 1, dim
             F(:,nvel(i)+jshift) = F(:,nvel(i)+jshift) - props(:,1)*( du(i,:,j)+du(j,:,i) )  !rho*u_i*u_j - 2*mu*S_ij/Re
          END DO
          F(:,nvel(j)+jshift) = F(:,nvel(j)+jshift) + 2.0_pr/3.0_pr*props(:,1)*p_prev(:) !rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ]
          DO i = 1, dim
             F(:,neng+jshift) =  F(:,neng+jshift) - ( du(i,:,j)+du(j,:,i) )*(v_prev(:,i)*props(:,1)+v_prev(:,vshift+i)*props_prev(:,1))  !(e+p)*u_j - u_i*2*mu*S_ij/Re
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) + 2.0_pr/3.0_pr*p_prev(:)*(v_prev(:,j)*props(:,1)+v_prev(:,vshift+j)*props_prev(:,1)) - props(:,2)*du(dim+1,:,j) 
                                                                                             !(e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
          DO l=1,Nspec-1
             F(:,neng+jshift) =  F(:,neng+jshift) - cp_in(l)*du(dim+1+l,:,j) * &
                             ( u_p(:,nden)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,nden)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) )
          END DO
          F(:,neng+jshift) =  F(:,neng+jshift) +  cp_in(Nspec)*SUM(du(dim+2:dim+Nspec,:,j),DIM=1) * &
                             ( u_p(:,nden)*v_prev(:,dim+1)*props_prev(:,3) + u_prev(:,nden)*(v_prev(:,vshift+dim+1)*props_prev(:,3) + v_prev(:,dim+1)*props(:,3)) )
          DO l=1,Nspec-1
             F(:,nspc(l)+jshift) =  F(:,nspc(l)+jshift) - (u_p(:,nden)*props_prev(:,3)+u_prev(:,nden)*props(:,3))*du(dim+1+l,:,j)
          END DO
       END DO
    END IF
    IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspec-1
            user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng)-(v_prev(:,dim+1+l)*u_p(:,nvel(j))+v_prev(:,vshift+dim+1+l)*u_prev(:,nvel(j)))*gr_in(l+Nspec*(j-1))
         END DO
         user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u_p(:,nvel(j))-SUM(v_prev(:,vshift+dim+2:vshift+dim+Nspec),DIM=2)*u_prev(:,nvel(j)) )*gr_in(Nspec*j)
      END DO
    END IF
    tempintd=ne*dim
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k
    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, ne
          shift=(i-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(i+jshift,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1        
             user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_p(:,nspc(l))
          END DO
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - gr_in(Nspec*j)*(u_p(:,nden)-SUM(u_p(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev

    INTEGER :: i, j, l, ll, ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec) :: v_prev
    REAL (pr), DIMENSION (ng,6) :: props_prev

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    user_Drhs_diag = 0.0_pr
    DO l=1,Nspec-1
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y0
    END DO
    v_prev(:,Nspec) = 1.0_pr-SUM(v_prev(:,1:Nspec-1),DIM=2)  !Y0_Nspec
    props_prev(:,:)=0.0_pr
    DO l=1,Nspec
       props_prev(:,1) = props_prev(:,1) + v_prev(:,l)*cp_in(l)  !cp0
       props_prev(:,2) = props_prev(:,2) + v_prev(:,l)/MW_in(l)  !R0
       props_prev(:,4) = props_prev(:,1) + v_prev(:,l)*mu_in(l)  !mu0
       props_prev(:,5) = props_prev(:,2) + v_prev(:,l)*kk_in(l)  !kk0
       props_prev(:,6) = props_prev(:,3) + v_prev(:,l)*bD_in(l)  !bD0
    END DO
    props_prev(:,3) = props_prev(:,1)/(props_prev(:,1)-props_prev(:,2)) !gamma0 = cp0/(cp0-R0)
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
    DO j = 1, dim
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = F(:,nvel(i),j) + u_prev(:,nvel(j))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + u_prev(:,nvel(j))/u_prev(:,nden)*(2.0_pr-props_prev(:,3))
       F(:,neng,j) = F(:,neng,j) + props_prev(:,3)*u_prev(:,nvel(j))/u_prev(:,nden)
       DO l=1,Nspec-1
          F(:,nspc(l),j) = F(:,nspc(l),j) + u_prev(:,nvel(j))/u_prev(:,nden)
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS .AND. NSdiag) THEN
       CALL c_diff_fast(v_prev, du(1:Nspec,:,:), d2u(1:Nspec,:,:), j_lev, ng, meth, 10, Nspec, 1, Nspec) ! dY_l/dx_j
       DO j = 1, dim
          DO l=1,Nspec
             F(:,neng,j) =  F(:,neng,j) - props_prev(:,6)*du(l,:,j)*cp_in(l)/(props_prev(:,1)-props_prev(:,2))
          END DO 
       END DO
       DO j = 1, dim
          DO i = 1, dim
             shift=(nvel(i)-1)*ng
             user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,nden)*d2u_diag(:,j)
          END DO
          shift=(nvel(j)-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + props_prev(:,4)/u_prev(:,nden)*d2u_diag(:,j)/3.0_pr
          shift=(neng-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + props_prev(:,5)/u_prev(:,nden)/(props_prev(:,1)-props_prev(:,2))*d2u_diag(:,j)
          DO l = 1, Nspec-1
             shift=(nspc(l)-1)*ng
             user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + (props_prev(:,6)*d2u_diag(:,j)+bD_in(l)*du(l,:,j)) 
          END DO
       END DO
    END IF
    DO j = 1, dim
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
       END DO
    END DO
  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u
  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace
    Laplace=0.0_pr
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag
    Laplace_diag=0.0_pr
  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: Laplace_rhs
    Laplace_rhs = 0.0_pr 
  END FUNCTION Laplace_rhs

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
  END SUBROUTINE user_cal_force
 
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
   USE vector_util_mod
   IMPLICIT NONE
   REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
   INTEGER , INTENT (IN) :: j_mn
   INTEGER , INTENT (IN) :: startup_flag
   INTEGER outputfileUNIT, idim
   REAL (pr) :: area !area of domain to normalize dA
   INTEGER count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
   REAL (pr), DIMENSION (1:nwlt,6) :: S_ij
   REAL (pr), DIMENSION (1:nwlt) :: Smod, nu, Ymod, bdiff, scalarY, Xvals
   REAL (pr) :: resolved_diss_av, dissY, Rek, KE_av, Cf0, nuave, bDave, Sbar, Smodavg, Ymodavg
   REAL (pr) :: lambda, uprime, duprime, Ret, Rei, ldiss, t_eddy_turnover, eta, u_eta, t_eta
   REAL (pr), DIMENSION (nwlt,dim) :: uact
   INTEGER :: i,j, k, indx, mynwlt_global, fullnwlt, allnwlt
   REAL (pr) :: nwltper, nwltcomp, nwltpermx, nwltcompmx
   REAL (pr) :: delxyz, Rerat, avespot, maxspot, minspot, delspot
   REAL(pr), DIMENSION(Nbins,4) :: bins, binvals
   CHARACTER(LEN=8) :: procnum, numstrng
   CHARACTER(LEN=64)::stat_filebase_temp
   REAL (pr), DIMENSION (4,nwlt,dim) :: du, d2u
   INTEGER, PARAMETER :: meth=1
   REAL (pr), DIMENSION(15) :: minvals, maxvals, avevals
   REAL (pr) :: VolXheavy, VolXlight, VolXtotal, VolXmixed, Xheavyg, Xlightg

   minvals = 0.0_pr
   maxvals = 0.0_pr
   avevals = 0.0_pr

   DO i=1,nwlt
      du(1,i,1) = SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1)) + (u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) !rhoR
   END DO

   du(1,:,2) = u(:,nspc(1))/MW_in(1)/du(1,:,1) !X
   minvals(1) =MINVAL(u(:,nden))
   minvals(2) =MINVAL(u(:,nvel(1)))
   minvals(3) =MINVAL(u(:,nvel(2)))
   IF (dim==3) minvals(4) =MINVAL(u(:,nvel(3)))
   minvals(5) =MINVAL(u(:,nvel(1))/u(:,nden))
   minvals(6) =MINVAL(u(:,nvel(2))/u(:,nden))
   IF (dim==3) minvals(7) =MINVAL(u(:,nvel(3))/u(:,nden))
   minvals(8) =MINVAL(SUM(u(:,nvel(1):nvel(dim))**2,DIM=2))
   minvals(9) =MINVAL(u(:,neng))
   minvals(10)=MINVAL(u(:,neng)/u(:,nden))
   minvals(11)=MINVAL(u(:,nspc(1)))
   minvals(12)=MINVAL(u(:,nspc(1))/u(:,nden))
   minvals(13)=MINVAL(du(1,:,2))
   minvals(14)=MINVAL(u(:,nprs))
   minvals(15)=MINVAL(u(:,nprs)/du(1,:,1))

   maxvals(1) =MAXVAL(u(:,nden))
   maxvals(2) =MAXVAL(u(:,nvel(1)))
   maxvals(3) =MAXVAL(u(:,nvel(2)))
   IF (dim==3) maxvals(4) =MAXVAL(u(:,nvel(3)))
   maxvals(5) =MAXVAL(u(:,nvel(1))/u(:,nden))
   maxvals(6) =MAXVAL(u(:,nvel(2))/u(:,nden))
   IF (dim==3) maxvals(7) =MAXVAL(u(:,nvel(3))/u(:,nden))
   maxvals(8) =MAXVAL(SUM(u(:,nvel(1):nvel(dim))**2,DIM=2))
   maxvals(9) =MAXVAL(u(:,neng))
   maxvals(10)=MAXVAL(u(:,neng)/u(:,nden))
   maxvals(11)=MAXVAL(u(:,nspc(1)))
   maxvals(12)=MAXVAL(u(:,nspc(1))/u(:,nden))
   maxvals(13)=MAXVAL(du(1,:,2))
   maxvals(14)=MAXVAL(u(:,nprs))
   maxvals(15)=MAXVAL(u(:,nprs)/du(1,:,1))
   
   avevals(1) =SUM(dA*u(:,nden))
   avevals(2) =SUM(dA*u(:,nvel(1)))
   avevals(3) =SUM(dA*u(:,nvel(2)))
   IF (dim==3) avevals(4) =SUM(dA*u(:,nvel(3)))
   avevals(5) =SUM(dA*u(:,nvel(1))/u(:,nden))
   avevals(6) =SUM(dA*u(:,nvel(2))/u(:,nden))
   IF (dim==3) avevals(7) =SUM(dA*u(:,nvel(3))/u(:,nden))
   avevals(8) =SUM(dA*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2))
   avevals(9) =SUM(dA*u(:,neng))
   avevals(10)=SUM(dA*u(:,neng)/u(:,nden))
   avevals(11)=SUM(dA*u(:,nspc(1)))
   avevals(12)=SUM(dA*u(:,nspc(1))/u(:,nden))
   avevals(13)=SUM(dA*du(1,:,2))
   avevals(14)=SUM(dA*u(:,nprs))
   avevals(15)=SUM(dA*u(:,nprs)/du(1,:,1))
   
   DO i=1,15
      CALL parallel_global_sum(REALMAXVAL=maxvals(i))
      CALL parallel_global_sum(REALMINVAL=minvals(i))
      CALL parallel_global_sum(REAL      =avevals(i))
      avevals(i)=avevals(i)/sumdA_global
   END DO

   mynwlt_global = nwlt
   fullnwlt = PRODUCT(mxyz(1:dim)*2**(j_lev-1))
   allnwlt = PRODUCT(mxyz(1:dim)*2**(j_mx-1))
   CALL parallel_global_sum (INTEGER=mynwlt_global)
   nwltper = REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
   nwltcomp = 100.0_pr*(1.0_pr-nwltper)
   nwltpermx = REAL(mynwlt_global,pr)/REAL(allnwlt,pr)
   nwltcompmx = 100.0_pr*(1.0_pr-nwltpermx)

   IF (mystart .OR. ReMeth.gt.0) THEN 
      IF (ABS(ReMeth).eq.1) THEN
         delxyz=MAXVAL((xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_lev-1),pr))  !delxyz=max(L/N)  in every direction
         IF (par_rank==0 .AND. myverblev>0) PRINT *, ' deltaxyz based on j_lev=', j_lev
      ELSEIF (ABS(ReMeth).eq.2) THEN
         delxyz=MAXVAL((xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(myj_IC-1),pr))  !delxyz=max(L/N)  in every direction
         IF (par_rank==0 .AND. myverblev>0) PRINT *, ' deltaxyz based on myj_IC=', myj_IC
      ELSEIF (ABS(ReMeth).eq.3) THEN
         delxyz=MAXVAL((xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(myj_IC),pr))  !delxyz=max(L/N)  in every direction
         IF (par_rank==0 .AND. myverblev>0) PRINT *, ' deltaxyz based on myj_IC+1=', myj_IC+1
      ELSEIF (ABS(ReMeth).eq.4) THEN
         delxyz=MAXVAL((xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_mx-1),pr))  !delxyz=max(L/N)  in every direction
         IF (par_rank==0 .AND. myverblev>0) PRINT *, ' deltaxyz based on j_max=', j_mx 
      END IF
   ELSE
      delxyz=MAXVAL((xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_lev-1),pr))  !delxyz=max(L/N)  in every direction
      IF (par_rank==0 .AND. myverblev>0) PRINT *, ' deltaxyz based on j_lev=', j_lev
   END IF

   scalarY = u(:,nspc(1))/u(:,nden)
   nu(:)   =mu_in(Nspec)/u(:,nden)*(1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden)) !mu/rho
   bdiff(:)=bD_in(Nspec)/u(:,nden)*(1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden)) !D/rho
   DO i=1,Nspec-1
      nu(:)   =nu(:)   +u(:,nspc(i))/u(:,nden)**2*mu_in(i) !nu=mu/rho  , kinematic viscosity
      bdiff(:)=bdiff(:)+u(:,nspc(i))/u(:,nden)**2*bD_in(i) !bdiff=D/rho, Gamma  
   END DO
   nuave = SUM(dA(:)*nu(:))   
   CALL parallel_global_sum(REAL=nuave)
   nuave = nuave/sumdA_global !average kinematic viscosity
   bDave = SUM(dA(:)*bdiff(:))   
   CALL parallel_global_sum(REAL=bDave)
   bDave = bDave/sumdA_global !average scalar diffusion

   DO i = 1,dim
      uact(:,i) = u(:,nvel(i))/u(:,nden)  !getting just velocities
   END DO

   Smod(:) = SUM(uact(:,:)**2,DIM=2)  !Smod=u_i u_i
   uprime =SUM(dA*Smod)
   CALL parallel_global_sum(REAL=uprime)
   KE_av = uprime
   uprime = SQRT(uprime/sumdA_global/3.0_pr) !u'=RMS(|u|)
   KE_av = 0.5_pr*KE_av/sumdA_global  !KE_av=<u_i u_i>/2

   CALL c_diff_fast(scalarY(:), du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 10, 1, 1, 1) 
   CALL Sij( uact(:,:) ,nwlt, S_ij(:,:), Smod, .TRUE. )   !S_ij=1/2*(du_i/dx_j+du_j/du_i)-<du_l/dx_l>*delta_ij   
                                                                     !last term to make it traceless for variable-density flow (Pope, p.23)
                                                                     !Smod=SQRT(2*S_ij*S_ij)
   Smodavg = SUM(dA*Smod)
   CALL parallel_global_sum(REAL=Smodavg)
   Smodavg = Smodavg/sumdA_global   != <SQRT(2 S_ij S_ij)>

   resolved_diss_av = SUM(dA*nu*Smod**2)
   CALL parallel_global_sum(REAL=resolved_diss_av)
   resolved_diss_av = resolved_diss_av/sumdA_global   !Average dissipation = <2 nu S_ij S_ij>

   Ymod = SQRT( 2.0_pr*SUM( du(1,:,:)**2 , DIM=2 ) )
   Ymodavg = SUM(dA*Ymod)
   CALL parallel_global_sum(REAL=Ymodavg)
   Ymodavg = Ymodavg/sumdA_global   !<SQRT(2 dY/dxi dY/dxi)>

   dissY = SUM(dA*bdiff*Ymod**2)
   CALL parallel_global_sum(REAL=dissY)
   dissY = dissY/sumdA_global   !Average dissipation = <2 Gamma dY/dxi dY/dxi>

   eta = (nuave**3/resolved_diss_av)**0.25_pr
   u_eta = (resolved_diss_av*nuave)**0.25_pr
   t_eta = (nuave/resolved_diss_av)**0.5_pr
   Rek = u_eta*eta/nuave !should =1
   MAXeta=MAX(MAXeta,eta)
   CALL parallel_global_sum(REALMAXVAL=MAXeta)
   MINeta=MIN(MINeta,eta)
   CALL parallel_global_sum(REALMINVAL=MINeta)

   Smod = SUM(S_ij(:,1:dim)**2,DIM=2)  !S_ii^2
   duprime = SUM(dA*Smod)
   CALL parallel_global_sum(REAL=duprime)
   duprime =SQRT(duprime/sumdA_global/3.0_pr) !RMS(S_ii)
   Sbar = duprime

   lambda = uprime/duprime  !RMS(|u|)/RMS(S_ii)
   Ret = uprime * lambda / nuave   !Taylor-scale Reynolds number
   t_eddy_turnover = uprime**2/resolved_diss_av !large eddy turnover time
   Cf0= 0.5*resolved_diss_av/KE_av
   ldiss = uprime**3/resolved_diss_av
   Rei = uprime*ldiss/nuave

   Xvals(:) = ( u(:,nden) - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2) ) / MW_in(Nspec)
   DO i=1,Nspec-1
      Xvals(:) = Xvals(:) + u(:,nspc(i))/MW_in(i)
   END DO
   Xvals(:) = u(:,nspc(1))/MW_in(1)/Xvals(:)

   Xheavyg = (1.0_pr-layerthresh)*(1.0_pr-peakchange)+layerthresh*peakchange
   Xlightg = layerthresh*(1.0_pr-peakchange)+(1.0_pr-layerthresh)*peakchange

   VolXheavy = 0.0_pr
   VolXlight = 0.0_pr
   VolXmixed = 0.0_pr
   DO i=1,nwlt
      IF (Xvals(i) .GT. Xheavyg) THEN
         VolXheavy = VolXheavy + dA(i) 
      ELSEIF (Xvals(i) .LT. Xlightg) THEN
         VolXlight = VolXlight + dA(i) 
      ELSE 
         VolXmixed = VolXmixed + dA(i) 
      END IF
   END DO
   CALL parallel_global_sum (REAL=VolXheavy)
   CALL parallel_global_sum (REAL=VolXlight)
   CALL parallel_global_sum (REAL=VolXmixed)
   VolXtotal = VolXheavy + VolXlight + VolXmixed

   !ORDER OF STATS WRITE TO FILE
   ! time eps nwlt nper comp npermax compmax cpu denscl velscl prsscl spcscl Re Ret Rei Rek lambda ldiss eta etamax etamin delta deltaeta uprime ueta diss KE nuave Smodavg Sbar dissY bDave Ymodavg Cf0 teta teddy CFL CFLconv CFLacou MAreport maxsos dt, VolXheavy, VolXlight, VolXmixed'
   IF (par_rank==0) THEN
      WRITE(*,'(" ")')
      WRITE(*,'("************************ Turbulence Statistics on the Fly **************************")')
      WRITE(*,'("*       time=",E12.5,"             eps=",E12.5,"      nwlt=",I12  ,5x," *")') &
                    t,eps,mynwlt_global
      WRITE(*,'("*  n_percent=",E12.5,"     compression=",E12.5," n_per_all=",E12.5,5x," *")') &
                    nwltper,nwltcomp,nwltpermx
      WRITE(*,'("*   comp_all=",E12.5,"             cpu=",E12.5,"    denscl=",E12.5,5x," *")') &
                    nwltcompmx,timer_val(2),scl_global(nden)
      WRITE(*,'("*     velscl=",E12.5,"          prsscl=",E12.5,"    spcscl=",E12.5,5x," *")') &
                    scl_global(nvel(1)),scl_global(nprs),scl_global(nspc(1))
      WRITE(*,'("*         Re=",E12.5,"       Re_taylor=",E12.5,"   Re_diss=",E12.5,5x," *")') &
                    Re,Ret,Rei
      WRITE(*,'("*     Re_eta=",E12.5,"          lambda=",E12.5,"     ldiss=",E12.5,5x," *")') &
                    Rek,lambda,ldiss
      WRITE(*,'("*        eta=",E12.5,"         eta_max=",E12.5,"   eta_min=",E12.5,5x," *")') &
                    eta,MAXeta,MINeta
      WRITE(*,'("*      delta=",E12.5,"       delta/eta=",E12.5,"    uprime=",E12.5,5x," *")') &
                    delxyz,delxyz/eta,uprime
      WRITE(*,'("*      u_eta=",E12.5,"          <DISS>=",E12.5,"      <KE>=",E12.5,5x," *")') &
                    u_eta,resolved_diss_av, KE_av
      WRITE(*,'("*       <nu>=",E12.5,"            Smod=",E12.5,"      Sbar=",E12.5,5x," *")') &
                    nuave, Smodavg,Sbar
      WRITE(*,'("*       <bD>=",E12.5,"            Ymod=",E12.5,"   <dissY>=",E12.5,5x," *")') &
                    bDave, Ymodavg, dissY
      WRITE(*,'("*       <Cf>=",E12.5,"           t_eta=",E12.5,"    t_eddy=",E12.5,5x," *")') &
                    Cf0,t_eta,t_eddy_turnover
      WRITE(*,'("*        CFL=",E12.5,"         CFLconv=",E12.5,"   CFLacou=",E12.5,5x," *")') &
                    CFLreport,CFLconv,CFLacou
      WRITE(*,'("*         Ma=",E12.5,"          maxsos=",E12.5,"        dt=",E12.5,5x," *")') &
                    MAreport,maxsos,dt
      WRITE(*,'("*  VolXheavy=",E12.5,"       VolXlight=",E12.5," VolXmixed=",E12.5,5x," *")') &
                    VolXheavy,VolXlight,VolXmixed
      DO i=1,15
         WRITE(*,'("*     varmax=",E12.5,"          varmin=",E12.5,"    varave=",E12.5,5x," *")') &
                       maxvals(i),minvals(i),avevals(i)
      END DO
      WRITE(*,'("************************************************************************************")')
      WRITE(*,'(" ")')
   END IF

   IF (par_rank==0) THEN
      WRITE (procnum,'(I8)') par_rank          
      OPEN(unit=55,file=TRIM(stat_filebase)//".stats.p"//TRIM(ADJUSTL(procnum))//".txt",position="append")
      WRITE(UNIT=55,ADVANCE='NO', FMT='( 2(e16.8 , '' ''),i12, '' '', 42(e16.8 , '' '')  )' )  &
               t,eps,mynwlt_global, nwltper,nwltcomp,nwltpermx,nwltcompmx,timer_val(2),scl_global(nden),scl_global(nvel(1)),scl_global(nprs),scl_global(nspc(1)), & 
               Re,Ret,Rei,Rek,lambda,ldiss,eta,MAXeta,MINeta,delxyz,delxyz/eta,uprime,u_eta,resolved_diss_av, KE_av,nuave, Smodavg,Sbar,bDave,Ymodavg,dissY,      &
               Cf0,t_eta,t_eddy_turnover,CFLreport,CFLconv,CFLacou,MAreport,maxsos,dt,VolXheavy,VolXlight,VolXmixed
      DO i=1,14
         WRITE(UNIT=55,ADVANCE='NO', FMT='( 3(e16.8 , '' '') )' )  &
                  maxvals(i),minvals(i),avevals(i)
      END DO
      WRITE(UNIT=55,ADVANCE='YES', FMT='( 3(e16.8 , '' '') )' )  &
               maxvals(15),minvals(15),avevals(15)
      CLOSE(55)
   END IF

   IF (ReEta.AND.mystart) THEN
      IF (par_rank==0 .AND. myverblev>0) THEN
         PRINT *, '......................................................................'
         PRINT *, 'Setting Reynolds number based on delta xyz: OLD Re=', Re
      END IF
      Rerat=SQRT(nuave**3/resolved_diss_av)/etadel**2/delxyz**2
      Re=Rerat*Re
      IF (par_rank==0 .AND. myverblev>0) THEN
         PRINT *, '                                            NEW Re=', Re
         PRINT *, '......................................................................'
      END IF
      mystart=.FALSE.
      mu_in(:) = mu_in(:)/Rerat
      kk_in(:) = kk_in(:)/Rerat
      bD_in(:) = bD_in(:)/Rerat
   END IF

   IF (doPDF) THEN
      IF (ABS(t-t_startup)<1.0e-12_pr) THEN
         t_PDF = t
         itPDF = itPDF - 1
      END IF
      IF (t.GE.t_PDF) THEN
         IF (PDFinitit==-10) THEN
            IF (dt_PDF>0) THEN
               itPDF = INT(t/dt_PDF) 
            ELSE
               itPDF = it    
            END IF
         END IF   
         IF (par_rank==0) THEN
            WRITE (procnum,'(I8)') par_rank          
            WRITE (numstrng,'(I8)') itPDF
         END IF
         S_ij(:,1) = u(:,nden) !rho
         S_ij(:,2) = u(:,nspc(1)) !rhoY
         S_ij(:,3) = u(:,nspc(1))/u(:,nden) !Y
         DO i=1,nwlt
            S_ij(i,4) = SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1)) + (u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec)
         END DO
         S_ij(:,4) = u(:,nspc(1))/MW_in(1)/S_ij(:,4) !X
         CALL c_diff_fast(S_ij(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nwlt, meth, 10, 4, 1, 4) 
         DO i=1,4  !rho, rhoY, Y, X
            bins(:,:) = 0.0_pr
            DO k=1,4  !var, d/dx, d/dy. d/dz
               IF (k==1) THEN
                  avespot = SUM(dA(:)*S_ij(:,i))   
                  maxspot=MAXVAL(S_ij(:,i))
                  minspot=MINVAL(S_ij(:,i))
               ELSE
                  avespot = SUM(dA(:)*du(i,:,k-1))   
                  maxspot=MAXVAL(du(i,:,k-1))
                  minspot=MINVAL(du(i,:,k-1))
               END IF
               CALL parallel_global_sum(REAL=avespot)
               CALL parallel_global_sum(REALMAXVAL=maxspot)
               CALL parallel_global_sum(REALMINVAL=minspot)
               avespot = avespot/sumdA_global !average 
               delspot = (maxspot-minspot)/REAL(Nbins,pr)
               DO j=1,Nbins
                  binvals(j,k) = minspot + delspot*(REAL(j,pr)-0.5_pr)
               END DO
               DO j=1,nwlt
                  IF (k==1) THEN
                     indx = MIN(Nbins,MAX(0,CEILING((S_ij(j,i)-minspot)/delspot)))
                  ELSE
                     indx = MIN(Nbins,MAX(0,CEILING((du(i,j,k-1)-minspot)/delspot)))
                  END IF
                  bins(indx,k) = bins(indx,k) + dA(j)
               END DO
               DO j=1,Nbins
                  CALL parallel_global_sum(REAL=bins(j,k))
               END DO
               bins(:,k) = bins(:,k)/delspot/sumdA_global
               IF (myverblev>0 .AND. par_rank==0) THEN
                  PRINT *, par_rank, 'PDFave', i, k, avespot
                  PRINT *, par_rank, 'PDFmax', i, k, maxspot
                  PRINT *, par_rank, 'PDFmin', i, k, minspot
               END IF
            END DO
            IF (par_rank==0) THEN
               stat_filebase_temp=TRIM(stat_filebasePDF)//"."//TRIM(ADJUSTL(numstrng))//".PDF.p"//TRIM(ADJUSTL(procnum))//".txt"
               IF (myverblev>0) WRITE(*,'("Proc:", I7," PDF writing to ",A)') par_rank, stat_filebase_temp
               IF (i==1) THEN
                  OPEN(unit=85,file=TRIM(stat_filebase_temp))
               ELSE
                  OPEN(unit=85,file=TRIM(stat_filebase_temp),position='APPEND')
               END IF
               WRITE(85,*) binvals
               WRITE(85,*) bins
               CLOSE(85)
            END IF
         END DO
         IF (doallPDF) THEN
            DO i=1,3
               S_ij(:,i) = u(:,nvel(i))/u(:,nden) !u,v,w
            END DO
            S_ij(:,4) = SUM(S_ij(:,1:3)**2,DIM=2)/2.0_pr !KE
            CALL c_diff_fast(S_ij(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nwlt, meth, 10, 4, 1, 4) 
            DO i=1,4  !u,v,w,KE
               bins(:,:) = 0.0_pr
               DO k=1,4  !var, d/dx, d/dy. d/dz
                  IF (k==1) THEN
                     avespot = SUM(dA(:)*S_ij(:,i))   
                     maxspot=MAXVAL(S_ij(:,i))
                     minspot=MINVAL(S_ij(:,i))
                  ELSE
                     avespot = SUM(dA(:)*du(i,:,k-1))   
                     maxspot=MAXVAL(du(i,:,k-1))
                     minspot=MINVAL(du(i,:,k-1))
                  END IF
                  CALL parallel_global_sum(REAL=avespot)
                  CALL parallel_global_sum(REALMAXVAL=maxspot)
                  CALL parallel_global_sum(REALMINVAL=minspot)
                  avespot = avespot/sumdA_global !average 
                  delspot = (maxspot-minspot)/REAL(Nbins,pr)
                  DO j=1,Nbins
                     binvals(j,k) = minspot + delspot*(REAL(j,pr)-0.5_pr)
                  END DO
                  DO j=1,nwlt
                     IF (k==1) THEN
                        indx = MIN(Nbins,MAX(0,CEILING((S_ij(j,i)-minspot)/delspot)))
                     ELSE
                        indx = MIN(Nbins,MAX(0,CEILING((du(i,j,k-1)-minspot)/delspot)))
                     END IF
                     bins(indx,k) = bins(indx,k) + dA(j)
                  END DO
                  DO j=1,Nbins
                     CALL parallel_global_sum(REAL=bins(j,k))
                  END DO
                  bins(:,k) = bins(:,k)/delspot/sumdA_global
                  IF (myverblev>0 .AND. par_rank==0) THEN
                     PRINT *, par_rank, 'PDFave', i, k, avespot
                     PRINT *, par_rank, 'PDFmax', i, k, maxspot
                     PRINT *, par_rank, 'PDFmin', i, k, minspot
                  END IF
               END DO
               IF (par_rank==0) THEN
                  stat_filebase_temp=TRIM(stat_filebasePDF)//"."//TRIM(ADJUSTL(numstrng))//".PDF.p"//TRIM(ADJUSTL(procnum))//".txt"
                  IF (myverblev>0) WRITE(*,'("Proc:", I7," PDF writing to ",A)') par_rank, stat_filebase_temp
                  OPEN(unit=85,file=TRIM(stat_filebase_temp),position='APPEND')
                  WRITE(85,*) binvals
                  WRITE(85,*) bins
                  CLOSE(85)
               END IF
            END DO

            DO i=1,3
               S_ij(:,i) = u(:,nvel(i)) !rhou,rhov,rhow
            END DO
            S_ij(:,4) = SUM(S_ij(:,1:3)**2,DIM=2)/u(:,nden)/2.0_pr !rhoKE
            CALL c_diff_fast(S_ij(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nwlt, meth, 10, 4, 1, 4) 
            DO i=1,4  !rhou,rhov,rhow,rhoKE
               bins(:,:) = 0.0_pr
               DO k=1,4  !var, d/dx, d/dy. d/dz
                  IF (k==1) THEN
                     avespot = SUM(dA(:)*S_ij(:,i))   
                     maxspot=MAXVAL(S_ij(:,i))
                     minspot=MINVAL(S_ij(:,i))
                  ELSE
                     avespot = SUM(dA(:)*du(i,:,k-1))   
                     maxspot=MAXVAL(du(i,:,k-1))
                     minspot=MINVAL(du(i,:,k-1))
                  END IF
                  CALL parallel_global_sum(REAL=avespot)
                  CALL parallel_global_sum(REALMAXVAL=maxspot)
                  CALL parallel_global_sum(REALMINVAL=minspot)
                  avespot = avespot/sumdA_global !average 
                  delspot = (maxspot-minspot)/REAL(Nbins,pr)
                  DO j=1,Nbins
                     binvals(j,k) = minspot + delspot*(REAL(j,pr)-0.5_pr)
                  END DO
                  DO j=1,nwlt
                     IF (k==1) THEN
                        indx = MIN(Nbins,MAX(0,CEILING((S_ij(j,i)-minspot)/delspot)))
                     ELSE
                        indx = MIN(Nbins,MAX(0,CEILING((du(i,j,k-1)-minspot)/delspot)))
                     END IF
                     bins(indx,k) = bins(indx,k) + dA(j)
                  END DO
                  DO j=1,Nbins
                     CALL parallel_global_sum(REAL=bins(j,k))
                  END DO
                  bins(:,k) = bins(:,k)/delspot/sumdA_global
                  IF (myverblev>0 .AND. par_rank==0) THEN
                     PRINT *, par_rank, 'PDFave', i, k, avespot
                     PRINT *, par_rank, 'PDFmax', i, k, maxspot
                     PRINT *, par_rank, 'PDFmin', i, k, minspot
                  END IF
               END DO
               IF (par_rank==0) THEN
                  stat_filebase_temp=TRIM(stat_filebasePDF)//"."//TRIM(ADJUSTL(numstrng))//".PDF.p"//TRIM(ADJUSTL(procnum))//".txt"
                  IF (myverblev>0) WRITE(*,'("Proc:", I7," PDF writing to ",A)') par_rank, stat_filebase_temp
                  OPEN(unit=85,file=TRIM(stat_filebase_temp),position='APPEND')
                  WRITE(85,*) binvals
                  WRITE(85,*) bins
                  CLOSE(85)
               END IF
            END DO

            S_ij(:,1) = u(:,neng)/u(:,nden) !e
            S_ij(:,2) = u(:,neng) !rhoe
            S_ij(:,3) = u(:,nprs) !P
            DO i=1,nwlt
               S_ij(i,4) = SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1)) + (u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) !rho*R
            END DO
            S_ij(:,4) = u(:,nprs)/S_ij(:,4) !T=P/(rho*R)
            CALL c_diff_fast(S_ij(:,1:4), du(1:4,:,:), d2u(1:4,:,:), j_lev, nwlt, meth, 10, 4, 1, 4) 
            DO i=1,4  !e,rhoe,P,T
               bins(:,:) = 0.0_pr
               DO k=1,4  !var, d/dx, d/dy. d/dz
                  IF (k==1) THEN
                     avespot = SUM(dA(:)*S_ij(:,i))   
                     maxspot=MAXVAL(S_ij(:,i))
                     minspot=MINVAL(S_ij(:,i))
                  ELSE
                     avespot = SUM(dA(:)*du(i,:,k-1))   
                     maxspot=MAXVAL(du(i,:,k-1))
                     minspot=MINVAL(du(i,:,k-1))
                  END IF
                  CALL parallel_global_sum(REAL=avespot)
                  CALL parallel_global_sum(REALMAXVAL=maxspot)
                  CALL parallel_global_sum(REALMINVAL=minspot)
                  avespot = avespot/sumdA_global !average 
                  delspot = (maxspot-minspot)/REAL(Nbins,pr)
                  DO j=1,Nbins
                     binvals(j,k) = minspot + delspot*(REAL(j,pr)-0.5_pr)
                  END DO
                  DO j=1,nwlt
                     IF (k==1) THEN
                        indx = MIN(Nbins,MAX(0,CEILING((S_ij(j,i)-minspot)/delspot)))
                     ELSE
                        indx = MIN(Nbins,MAX(0,CEILING((du(i,j,k-1)-minspot)/delspot)))
                     END IF
                     bins(indx,k) = bins(indx,k) + dA(j)
                  END DO
                  DO j=1,Nbins
                     CALL parallel_global_sum(REAL=bins(j,k))
                  END DO
                  bins(:,k) = bins(:,k)/delspot/sumdA_global
                  IF (myverblev>0 .AND. par_rank==0) THEN
                     PRINT *, par_rank, 'PDFave', i, k, avespot
                     PRINT *, par_rank, 'PDFmax', i, k, maxspot
                     PRINT *, par_rank, 'PDFmin', i, k, minspot
                  END IF
               END DO
               IF (par_rank==0) THEN
                  stat_filebase_temp=TRIM(stat_filebasePDF)//"."//TRIM(ADJUSTL(numstrng))//".PDF.p"//TRIM(ADJUSTL(procnum))//".txt"
                  IF (myverblev>0) WRITE(*,'("Proc:", I7," PDF writing to ",A)') par_rank, stat_filebase_temp
                  OPEN(unit=85,file=TRIM(stat_filebase_temp),position='APPEND')
                  WRITE(85,*) binvals
                  WRITE(85,*) bins
                  CLOSE(85)
               END IF
            END DO
         END IF
         t_PDF = t_PDF + dt_PDF
         itPDF = itPDF + 1
      END IF
   END IF
 END SUBROUTINE user_stats 

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 

  SUBROUTINE user_read_input()
    IMPLICIT NONE
    LOGICAL :: checkit
    INTEGER :: myiter, i
    CHARACTER(LEN=8):: numstrng
    CHARACTER(LEN=8) :: procnum  
    CHARACTER(LEN=64)::stat_filebase_temp

    CALL input_real ('Re',Re,'stop',' Re: Reynolds Number')
    CALL input_real ('Pra',Pra,'stop',' Pr: Prandtl Number')
    CALL input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    CALL input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    CALL input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')

    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(YR(1:Nspec))

    CALL input_real ('Ma',Ma,'stop',' Ma: Mach Number')
    CALL input_real ('At',At,'stop',' At: Atwood Number')
    CALL input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    CALL input_real ('rhobar',rhobar,'stop',' rhobar: mean density')
    CALL input_real ('KErand',KErand,'stop',' KErand: Kinetic Energy from random velocity')
    CALL input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    CALL input_real ('deltadel',deltadel,'stop', 'deltadel: alph=deltadel**2/(4pi)*deltaxyz**2)')
    CALL input_real ('etadel',etadel,'stop', 'etadel: eta*kmax for setting Re')
    CALL input_real ('kpk',kpk,'stop', 'kpk: peak wavenumber of velocity spectrum')
    CALL input_real ('klo',klo,'stop', 'klo:  low wavenumber for top hat double-delta PDF spectrum')
    CALL input_real ('khi',khi,'stop', 'khi: high wavenumber for top hat double-delta PDF spectrum')
    CALL input_real ('Eratio',Eratio,'stop', 'Eratio: ratio of solenoidal velocity to dilatational velocity')
    CALL input_real ('u2avg',u2avg,'stop', 'u2avg: average value for u2 velocity')
    CALL input_real ('u0avg',u0avg,'stop', 'u0avg: average value for u0 velocity')
    CALL input_real ('dt_PDF',dt_PDF,'stop', 'dt_PDF: save PDFs at every dt_PDF, set <0 for every timestep')
    call input_real ('layerthresh',layerthresh,'stop', 'layerthresh: threshold for layer width calculation')
    call input_real ('mydt_orig',mydt_orig,'stop', 'mydt_orig: max dt for time integration... dt is only initial dt, set <0 to use dt')

    CALL input_integer ('rndsd1',rndsd1,'stop','rndsd1: random seed 1')
    CALL input_integer ('rndsd2',rndsd2,'stop','rndsd2: random seed 2')
    CALL input_integer ('ReEtaIters',ReEtaIters,'stop','ReEtaIters: number of iterations to set Re')
    CALL input_integer ('ReMeth',ReMeth,'stop','ReMeth: base level for delta xyz - 1=j_lev,2=myj_IC,3=myj_IC+1,4=j_max')
    CALL input_integer ('rhotype',rhotype,'stop','rhotype: adiabatic formula for rho 1=true,2=approx')
    CALL input_integer ('u2type',u2type,'stop','u2type: u2 addition type 0=nothing,1=simple,2=with drho/dt term')
    CALL input_integer ('myverblev',myverblev,'stop','myverblev: my verb level 0=print nothing,1=print some things,2=print all things')
    CALL input_integer ('myj_IC',myj_IC,'stop','myj_IC: >0=level of full grid IC, -1=J_MX, -2=J_MX-1, -3=j_lev_init')
    CALL input_integer ('PDFinitit',PDFinitit,'stop','PDFinitit: iter to start PDF writes, <0 to find next, =-10 if use t to set itPDF')
    CALL input_integer ('specinitit',specinitit,'stop','specinitit: iter for spec write, <0 to find next')
    CALL input_integer ('Nbins',Nbins,'stop','Nbins: number of bins for PDFs')
    CALL input_integer ('spectype',spectype,'stop','spectype: spectra calulation type - 1=ShellVolumeAvg, 2=ShellSum')

    CALL input_string ('stat_filebase',stat_filebase,'stop', 'base filename for statfiles')

    CALL input_logical ('same_filename',same_filename,'stop', 'logical: T use filegen for stat_filebase')
    CALL input_logical ('erase_old',erase_old,'stop', 'logical: T write over existing stat_filebase')
    CALL input_logical ('oddball',oddball,'stop', 'oddball: T to set oddball points in fft to zero, F leave oddball points alone')
    CALL input_logical ('ReEta',ReEta,'stop', 'ReEta: T to use Re such that eta/deltaxyz<1, F to use input Re')
    CALL input_logical ('checkdivg',checkdivg,'stop', 'checkdivg: T to check divergences in IC')
    CALL input_logical ('mydebug',mydebug,'stop', 'mydebug: T to take debugging steps')
    CALL input_logical ('doPDF',doPDF,'stop', 'doPDF: T to save PDFs')
    CALL input_logical ('doallPDF',doallPDF,'stop', 'doallPDF: T to do all PDFs (incl. vels, KEs, P, T, etc.)')
    call input_logical ('adaptden',adaptden,'stop', 'adapt on density')
    call input_logical ('adaptvel',adaptvel,'stop', 'adapt on momentum')
    call input_logical ('adapteng',adapteng,'stop', 'adapt on energy')
    call input_logical ('adaptspc',adaptspc,'stop', 'adapt on species')
    call input_logical ('adaptprs',adaptprs,'stop', 'adapt on pressure')
    call input_logical ('getspec',getspec,'stop', 'getspec: calculating spectra and writing to file')
    CALL input_logical ('usespecfilename',usespecfilename,'stop', 'logical: T use old filegen for spec_filebase')
    CALL input_logical ('statprint',statprint,'stop', 'T to print spec stats')
    CALL input_logical ('dosimpleX',dosimpleX,'stop', 'T to do 1D simple X')
    call input_logical ('convcfl',convcfl,'stop', 'convcfl: T to use convective cfl, F to use acoustic cfl')
    call input_logical ('boundY',boundY,'stop', 'boundY: T to bound Y to [0,1] in user_pre/post_process')

    CALL input_real ('tempscl',tempscl,'stop', 'tempscl: scale for temperature, set < 0 for default')
    CALL input_real ('specscl',specscl,'stop', 'specscl: scale for species, set < 0 for default')
    CALL input_logical ('adaptAt',adaptAt,'stop', 'adaptAt: T to modify At to get effectivie At = input At due to peakchange')

    CALL input_logical ('adapttmp',adapttmp,'stop', 'adapttmp: T to adapt on temperature instead of density and pressure')
    CALL input_logical ('adaptvelonly',adaptvelonly,'stop', 'adaptvelonly: T to adapt on velocity instead of momentum')
    CALL input_logical ('adaptspconly',adaptspconly,'stop', 'adaptspconly: T to adapt on mass fraction (Y) instead of volume fraction (rhoY)')
    CALL input_logical ('savepardom',savepardom,'stop', 'savepardom: T to save parallel domain as additional var')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    CALL input_logical ('adaptMagVort',adaptMagVort,'stop','adaptMagVort: Adapt on the magnitude of vorticity')
    CALL input_logical ('adaptComVort',adaptComVort,'stop','adaptComVort: Adapt on the components of vorticity')
    CALL input_logical ('adaptMagVel',adaptMagVel,'stop','adaptMagVel: Adapt on the magnitude of velocity')
    CALL input_logical ('adaptNormS',adaptNormS,'stop', 'adaptNormS: Adapt on the L2 of Sij')
    CALL input_logical ('saveMagVort',saveMagVort,'stop', 'saveMagVort: if T adds and saves magnitude of vorticity')
    CALL input_logical ('saveComVort',saveComVort,'stop', 'saveComVort: if T adds and saves components of vorticity')
    CALL input_logical ('saveMagVel',saveMagVel,'stop','saveMagVel: if T adds and saves magnitude of velocity')
    CALL input_logical ('saveNormS',saveNormS,'stop', 'saveNormS: if T adds and saves magnitude of strain rate')

    IF (do_Sequential_run) erase_old = .TRUE.

    IF (mydt_orig < 0.0_pr) mydt_orig = dt
    IF (IC_restart_mode==1) dt_original = mydt_orig

    IF (myj_IC == -1) THEN
       myj_IC=j_mx
    ELSE IF (myj_IC == -2) THEN
       myj_IC=j_mx-1
    ELSE IF (myj_IC == -3) THEN
       myj_IC=j_lev_init
    END IF
    IF (myj_IC .LT. j_lev_init) myj_IC=j_lev_init

    IF (mydebug) checkdivg=.TRUE.

    IF (IC_restart_mode==1) erase_old=.TRUE.
    IF (same_filename) stat_filebase='stats/'//file_gen(1:LEN_TRIM(file_gen)-1)

    WRITE (procnum,'(I8)') par_rank          
    myiter=0
    IF (erase_old) THEN
       IF (par_rank==0) THEN
          INQUIRE(FILE=TRIM(stat_filebase)//".stats.p0.txt",EXIST=checkit)
          IF (checkit) THEN
             IF (NOT(getspec) .AND. IC_restart_mode.NE.1) THEN
                PRINT *, 'REPLACING OLD STAT FILES:', TRIM(stat_filebase)
                OPEN(unit=55,file=TRIM(stat_filebase)//".stats.p"//TRIM(ADJUSTL(procnum))//".txt")
                WRITE(55,ADVANCE='NO',  FMT='( '' % time eps nwlt nper comp npermax compmax cpu denscl velscl prsscl spcscl Re Ret Rei Rek '')')
                WRITE(55,ADVANCE='NO',  FMT='( '' lambda ldiss eta etamax etamin delta deltaeta uprime ueta diss KE nuave Smodavg Sbar '')')
                WRITE(55,ADVANCE='NO',  FMT='( '' bDave Ymodavg dissY Cf0 teta teddy CFL CFLconv CFLacou Ma maxsos dt VolXheavy VolXlight VolXmixed '')')
                DO i=1,14
                   WRITE(55,ADVANCE='NO', FMT='( '' maxval minval aveval '')')
                END DO
                WRITE(55,ADVANCE='YES', FMT='( '' maxval minval aveval '')')
                CLOSE(55)
             END IF
          END IF
       END IF
    ELSE
       stat_filebase_temp=stat_filebase
       IF (par_rank==0) THEN
          checkit=.TRUE.
          DO WHILE (checkit)
             INQUIRE(FILE=TRIM(stat_filebase)//".stats.p0.txt",EXIST=checkit)
             IF (checkit) THEN
                myiter=myiter+1
                PRINT *, 'FILE ALREADY EXISTS:  ',TRIM(stat_filebase)//".stats.p"//TRIM(ADJUSTL(procnum))//".txt" 
                WRITE (numstrng,'(I8)') myiter
                stat_filebase=TRIM(stat_filebase_temp)//"_"//TRIM(ADJUSTL(numstrng))
                PRINT *, 'USING:  ',TRIM(stat_filebase)//".stats.p"//TRIM(ADJUSTL(procnum))//".txt"
             END IF
          END DO
          PRINT *, 'FINAL STAT BASE FILENAME:  ', TRIM(stat_filebase)
          IF (NOT(getspec) .AND. IC_restart_mode.NE.1) THEN
             OPEN(unit=55,file=TRIM(stat_filebase)//".stats.p"//TRIM(ADJUSTL(procnum))//".txt")
             WRITE(55,ADVANCE='NO',  FMT='( '' % time eps nwlt nper comp npermax compmax cpu denscl velscl prsscl spcscl Re Ret Rei Rek '')')
             WRITE(55,ADVANCE='NO',  FMT='( '' lambda ldiss eta etamax etamin delta deltaeta uprime ueta diss KE nuave Smodavg Sbar '')')
             WRITE(55,ADVANCE='NO',  FMT='( '' bDave Ymodavg dissY Cf0 teta teddy CFL CFLconv CFLacou Ma maxsos dt VolXheavy VolXlight VolXmixed '')')
             DO i=1,14
                WRITE(55,ADVANCE='NO', FMT='( '' maxval minval aveval '')')
             END DO
             WRITE(55,ADVANCE='YES', FMT='( '' maxval minval aveval '')')
             CLOSE(55)
          END IF
       END IF
       CALL parallel_global_sum(INTEGERMAXVAL=myiter)
       WRITE (numstrng,'(I8)') myiter
       IF (myiter>0) stat_filebase=TRIM(stat_filebase_temp)//"_"//TRIM(ADJUSTL(numstrng))
    END IF
    
    stat_filebasePDF=stat_filebase
    stat_filebasespec=stat_filebase
    IF (getspec .AND. usespecfilename) THEN
       stat_filebasespec='stats/'//IC_filename(9:LEN_TRIM(IC_filename)-4)
    END IF

    IF (PDFinitit>0) THEN 
       itPDF = PDFinitit
    ELSEIF (PDFinitit==-10) THEN
       itPDF  = -10
    ELSE
       checkit=.TRUE.
       myiter=0
       WRITE (numstrng,'(I8)') myiter
       DO WHILE (checkit)
          stat_filebase_temp = TRIM(stat_filebasePDF)//"."//TRIM(ADJUSTL(numstrng))//".PDF.p0.txt"
          INQUIRE(FILE=stat_filebase_temp,EXIST=checkit)
          IF (checkit) THEN
             myiter=myiter+1
             PRINT *, 'FILE ALREADY EXISTS:  ', stat_filebase_temp 
             WRITE (numstrng,'(I8)') myiter
          END IF
       END DO
       PRINT *, 'USING:  ',stat_filebase_temp
       itPDF = myiter
    END IF
    itPDF = itPDF + 1

    IF (specinitit>0) THEN 
       itspec = specinitit
    ELSE
       checkit=.TRUE.
       myiter=0
       WRITE (numstrng,'(I8)') myiter
       DO WHILE (checkit)
          stat_filebase_temp = TRIM(stat_filebasespec)//"."//TRIM(ADJUSTL(numstrng))//".Espec_1.p0.txt"
          INQUIRE(FILE=stat_filebase_temp,EXIST=checkit)
          IF (checkit) THEN
             myiter=myiter+1
             PRINT *, 'FILE ALREADY EXISTS:  ', stat_filebase_temp 
             WRITE (numstrng,'(I8)') myiter
          END IF
       END DO
       PRINT *, 'USING:  ',stat_filebase_temp
       itspec = myiter
    END IF

    IF (getspec) THEN
       file_gen = stat_filebasespec(7:LEN_TRIM(stat_filebasespec))//"."
       stat_filebasespec=TRIM(stat_filebasespec)//"."//TRIM(ADJUSTL(numstrng))
       stat_filebase=stat_filebasespec
       stat_filebasePDF=stat_filebasespec
 
       t_end = t_begin

       IF (par_rank==0) THEN
          OPEN(unit=55,file=TRIM(stat_filebase)//".stats.p"//TRIM(ADJUSTL(procnum))//".txt")
          WRITE(55,ADVANCE='NO',  FMT='( '' % time eps nwlt nper comp npermax compmax cpu denscl velscl prsscl spcscl Re Ret Rei Rek '')')
          WRITE(55,ADVANCE='NO',  FMT='( '' lambda ldiss eta etamax etamin delta deltaeta uprime ueta diss KE nuave Smodavg Sbar '')')
          WRITE(55,ADVANCE='NO',  FMT='( '' bDave Ymodavg dissY Cf0 teta teddy CFL CFLconv CFLacou Ma maxsos dt VolXheavy VolXlight VolXmixed '')')
          DO i=1,14
             WRITE(55,ADVANCE='NO', FMT='( '' maxval minval aveval '')')
          END DO
          WRITE(55,ADVANCE='YES', FMT='( '' maxval minval aveval '')')
          CLOSE(55)
       END IF
    END IF
    IF (same_filename .AND. NOT(getspec)) THEN
       file_gen = stat_filebase(7:LEN_TRIM(stat_filebase))//"."
    END IF

    IF (adaptAt) THEN
       IF (par_rank.EQ.0) PRINT *, 'Effective (Input) Atwood number: ', At
       At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))
       IF (par_rank.EQ.0) PRINT *, 'Applied Atwood number: ', At
    ELSE
       IF (par_rank.EQ.0) PRINT *, 'Applied (Input) Atwood number: ', At
       IF (par_rank.EQ.0) PRINT *, 'Effective Atwood number: ', At*(1.0_pr-2.0_pr*peakchange)
    END IF

    gr_in(:) = 0.0_pr  !g's by species, then dimension
    IF (GRAV) gr_in(1:Nspec) = 1.0_pr
    gr_in(:) = gr_in(:)/Fr**2

    MW_in(1) = 1.0_pr+At
    MW_in(2) = 1.0_pr-At
    YR(1:Nspec) = MW_in(1:Nspec) / SUM(MW_in(:))
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)
    gammR = SUM(cp_in(:)*YR(:))/( SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)) )
    mu_in(:) = 1.0_pr/Re
    kk_in(:) = 1.0_pr/Re/Pra*gammR/(gammR-1.0_pr)
    bD_in(:) = 1.0_pr/Re/Sc

    Tint = 1.0/Ma**2
    Pint = 1.0/Ma**2

  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 CALLedwhile adapting to IC, 1 - CALLed in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- CALLed during adaption to IC, 1 CALLed during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,dim) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    
    d2u(1,:,2) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden))*cp_in(Nspec)
    d2u(1,:,1) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden))/MW_in(Nspec)
    DO l=1,Nspec-1
        d2u(1,:,2) = d2u(1,:,2) + u(:,nspc(l))/u(:,nden)*cp_in(l) !cp
        d2u(1,:,1) = d2u(1,:,1) + u(:,nspc(l))/u(:,nden)/MW_in(l) !R
    END DO
    u(:,nprs) = (u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/(d2u(1,:,2)/d2u(1,:,1)-1.0_pr)  ! p
    IF (adapttmp) u(:,nton) = u(:,nprs)/u(:,nden)/d2u(1,:,1)
    IF (adaptvelonly) THEN
       DO i=1,dim
          u(:,nvon(i)) = u(:,nvel(i))/u(:,nden)
       END DO
    END IF
    IF (adaptspconly) THEN
       DO i=1,Nspec-1
          u(:,nson(i)) = u(:,nspc(i))/u(:,nden)
       END DO
    END IF
    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       DO i=1,dim
          du(1,:,i) = u(:,nvel(i))/u(:,nden)
       END DO
       CALL bonusvars(du(1,:,:))  !4extra - CALL it
    END IF
    IF (savepardom) u(:,ndom) = REAL(par_rank,pr)
  END SUBROUTINE user_additional_vars

  SUBROUTINE bonusvars(velvec)   !4extra - this whole SUBROUTINE
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: velvec(nwlt,dim) !velocity
    REAL (pr) :: tmp(nwlt,2*dim) !tmp for vorticity
    INTEGER :: i

    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       tmp = 0.0_pr
       ! Calculate the magnitude vorticity
       IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR.  saveComVort ) THEN
          CALL cal_vort (velvec, tmp(:,1:3-MOD(dim,3)), nwlt)
          IF ( adaptMagVort .OR. saveMagVort )  u(:,nmvt) = DSQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
          IF ( adaptComVort .OR. saveComVort )  THEN
             DO i=1,3
                u(:,ncvt(4-i)) = tmp(:,4-i)
             END DO
          END IF
       END IF
       ! Calculate the magnitude of Sij (sqrt(SijSij) )
       ! s(:,1) = s_11
       ! s(:,2) = s_22
       ! s(:,3) = s_33
       ! s(:,4) = s_12
       ! s(:,5) = s_13
       ! s(:,6) = s_23
       tmp = 0.0_pr
       IF( adaptNormS .OR. saveNormS) THEN
          CALL Sij( velvec ,nwlt, tmp(:,1:2*dim), u(:,nnms), .TRUE. )
       END IF
       ! Calculate the magnitude of velocity
       IF( adaptMagVel .OR. saveMagVel) THEN
          u(:,nmvl) = 0.5_pr*(SUM(velvec(:,:)**2.0_pr,DIM=2))
       END IF
    END IF
  END SUBROUTINE bonusvars

  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 CALLedwhile adapting to IC, 1 - CALLed in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- CALLed during adaption to IC, 1 CALLed during main integration loop

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.0e-12_pr
       scl   =1.0_pr
       !
       ! Calculate scl per component
       !
       mean = 0.0_pr
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                tmpmax=MAXVAL ( u_loc(1:nlocal,ie_index) )
                tmpmin=MINVAL ( u_loc(1:nlocal,ie_index) )
                CALL parallel_global_sum(REALMAXVAL=tmpmax)
                CALL parallel_global_sum(REALMINVAL=tmpmin)
                mean(ie)= 0.5_pr*(tmpmax-tmpmin)
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                tmpsum=SUM( u_loc(1:nlocal,ie_index) )
                tmpint=nlocal
                CALL parallel_global_sum(REAL=tmpsum)
                CALL parallel_global_sum(INTEGER=tmpint)
                mean(ie)= tmpsum/REAL(tmpint,pr)
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                tmpsum=SUM( u_loc(1:nlocal,ie_index)*dA )
                CALL parallel_global_sum(REAL=tmpsum)
                mean(ie)= tmpsum/ sumdA_global 
             END IF
          END IF
       END DO
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(ie)=DSQRT(scl(ie)/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=DSQRT(scl(ie)/sumdA_global)
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
        !     IF (par_rank.EQ.0) THEN
        !        WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
        !        WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
        !             ie, scl(ie), scaleCoeff(ie)
        !     END IF
          END IF
       END DO
       !
       ! take appropriate vector norm over scl(1:dim)
       IF (adaptvelonly) THEN
          IF( Scale_Meth == 1 ) THEN ! Use Linf scale
             scl(nvon(1):nvon(dim)) = MAXVAL(scl(nvon(1):nvon(dim)))
          ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
             scl(nvon(1):nvon(dim)) = SQRT(SUM(scl(nvon(1):nvon(dim))**2))
          ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
             scl(nvon(1):nvon(dim)) = SQRT(SUM(scl(nvon(1):nvon(dim))**2))
          END IF
       END IF
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          scl(nvel(1):nvel(dim)) = MAXVAL(scl(nvel(1):nvel(dim)))
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          scl(nvel(1):nvel(dim)) = SQRT(SUM(scl(nvel(1):nvel(dim))**2)) !now velocity vector length, rather than individual component
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          scl(nvel(1):nvel(dim)) = SQRT(SUM(scl(nvel(1):nvel(dim))**2)) !now velocity vector length, rather than individual component
       END IF
       !
       ! Print out new scl
       !
       IF (adapttmp .AND. tempscl>floor) scl(nton)=tempscl
       IF (adapttmp .AND. adaptvelonly .AND. ABS(tempscl)<floor) scl(nton)=scl(nvon(1))
       IF (adaptspconly .AND. specscl>0.0_pr) scl(nson(1):nson(Nspec-1))=specscl
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.NOT. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl = scaleCoeff * scl
             IF (par_rank.EQ.0 .AND. myverblev .GT. 0) THEN
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
                WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
             END IF
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
  INTEGER                    :: i
  REAL (pr)                  :: flor
  REAL (pr), DIMENSION(nwlt,dim) :: cfl, cfl_conv, cfl_acou
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr
  REAL (pr), DIMENSION(nwlt) :: gam, sos
  INTEGER :: l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt

  use_default = .FALSE.

  flor = 1e-12_pr
  cfl_out = flor

  CALL get_all_local_h (h_arr)
  
  gam(:) = (1.0_pr-SUM(ulocal(:,nspc(1):nspc(Nspec-1)),DIM=2)/ulocal(:,nden))*cp_in(Nspec) !cp_Nspec
  sos(:) = (1.0_pr-SUM(ulocal(:,nspc(1):nspc(Nspec-1)),DIM=2)/ulocal(:,nden))/MW_in(Nspec) !R_Nspec
  DO l=1,Nspec-1
     gam(:) = gam(:) + ulocal(:,nspc(l))/ulocal(:,nden)*cp_in(l) !cp
     sos(:) = sos(:) + ulocal(:,nspc(l))/ulocal(:,nden)/MW_in(l) !R
  END DO
  gam(:) = gam(:)/(gam(:)-sos(:))
  sos(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,neng)-0.5_pr*SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden))/ulocal(:,nden))! spd of snd = sqrt(gamma p/rho)
  maxsos = MAXVAL(sos(:))
  CALL parallel_global_sum(REALMAXVAL=maxsos)

  maxMa = MAXVAL(SQRT(SUM(ulocal(:,nvel(1):nvel(dim))**2,DIM=2)/ulocal(:,nden)**2)/sos(:)*SQRT(gam(:)))
  CALL parallel_global_sum(REALMAXVAL=maxMa)

  DO i=1,dim
     cfl(:,i)      = ( ABS(ulocal(:,nvel(i))/ulocal(:,nden))+sos(:) ) * dt/h_arr(i,:)
     cfl_conv(:,i) = ( ABS(ulocal(:,nvel(i))/ulocal(:,nden))        ) * dt/h_arr(i,:)
     cfl_acou(:,i) = (                                       sos(:) ) * dt/h_arr(i,:)
  END DO
  CFLreport = MAXVAL(cfl(:,:))
  CFLconv   = MAXVAL(cfl_conv(:,:))
  CFLacou   = MAXVAL(cfl_acou(:,:))
  CALL parallel_global_sum(REALMAXVAL=CFLreport)
  CALL parallel_global_sum(REALMAXVAL=CFLconv)
  CALL parallel_global_sum(REALMAXVAL=CFLacou)

  mynwlt_global = nwlt
  fullnwlt = PRODUCT(mxyz(1:dim)*2**(j_lev-1) + 1 - prd(:))
  CALL parallel_global_sum (INTEGER=mynwlt_global)
  avgnwlt = mynwlt_global/par_size 
  maxnwlt = nwlt
  minnwlt = -nwlt
  CALL parallel_global_sum(INTEGERMAXVAL=maxnwlt)
  CALL parallel_global_sum(INTEGERMAXVAL=minnwlt)
  minnwlt=-minnwlt
  MAreport = maxMa
  IF (convcfl) THEN
     cfl_out = MAX(cfl_out, CFLconv)
  ELSE
     cfl_out = MAX(cfl_out, CFLreport)
  END IF
    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
       PRINT *, 'max Ma = ', maxMa
       PRINT *, 'CFL    = ', cfl_out
       PRINT *, 'it     = ', it,             '  t       = ', t
       PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt 
       PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
       PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
       PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
       PRINT *, 'n_all  = ', fullnwlt,       '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
       PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
       PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
       PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
       PRINT *, '**********************************************************'
    END IF
    maxMa = MIN(maxMa,1.0_pr)
END SUBROUTINE user_cal_cfl

SUBROUTINE user_init_sgs_model( )
  IMPLICIT NONE
END SUBROUTINE user_init_sgs_model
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
  user_sound_speed(:) = 0.0_pr
END FUNCTION user_sound_speed

SUBROUTINE  user_pre_process
  IMPLICIT NONE
  INTEGER :: i
    IF (boundY) THEN
       DO i=1,nwlt
          u(i,nspc(1)) = MIN(MAX(u(i,nspc(1)),0.0_pr),u(i,nden))
       END DO
    END IF
END SUBROUTINE user_pre_process

SUBROUTINE  user_post_process
  IMPLICIT NONE
  INTEGER :: i
    IF (boundY) THEN
       DO i=1,nwlt
          u(i,nspc(1)) = MIN(MAX(u(i,nspc(1)),0.0_pr),u(i,nden))
       END DO
    END IF
END SUBROUTINE user_post_process

END MODULE user_case
