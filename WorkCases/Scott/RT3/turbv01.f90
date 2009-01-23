MODULE random_spectra_init
  USE debug_vars
  USE read_netcdf_mod
  USE precision
  USE pde
  USE share_consts
  USE fft_module
  USE ch_resolution
  USE spectra_module
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE util_mod
  USE sizes
  IMPLICIT NONE

  REAL(pr) :: Ma,miin,peakchange,DIFFthresh, kpk, klo, khi, ERAT
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  INTEGER n_var_pressure  ! start of pressure in u array
  REAL (pr) :: Re, Pra, Sc, Fr, At, rhobar, KE, KErand, MINeta, MAXeta,alphcoef,deletarat,myrat
  REAL (pr) :: pbar, Tconst
  INTEGER :: Nspec, initmeth, rndsd1, rndsd2, ReEtaIters, ReMeth
  CHARACTER (LEN=64)  ::  stat_filebase
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, esle Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL, PARAMETER :: GRAV=.FALSE. ! if GRAV=.TRUE. - inclue gravity
  LOGICAL :: myFILT,Drhsdefault,oddball,ReEta,dozeroord ! if myFILT=.TRUE. - use filter for scalar IC; if myFILT=.FALSE. - use high-wavelength damper with diffusion  
  LOGICAL :: checkdivg, mydebug
  LOGICAL :: mystart = .TRUE.
  INTEGER :: nden, neng, nprs
  INTEGER, ALLOCATABLE :: nvel(:),nspc(:) 

  CONTAINS


  SUBROUTINE randspecUXcomp(Nxyz_init,Lxyz_init,KMAX,iter,u,nlocal,ieq,pdel,Rrat,Yin)

  IMPLICIT NONE
  INTEGER :: i, j, k, knum, num, m, myindi, myindj, myindk, curp, endp, bp, bpm, totpts, checkpts
  INTEGER, INTENT (IN), DIMENSION (3)  :: Nxyz_init
  REAL (pr), INTENT (IN), DIMENSION (3)  :: Lxyz_init 
  REAL (pr), INTENT (IN) :: KMAX
  REAL (pr), ALLOCATABLE, DIMENSION (:,:), SAVE :: kw
  REAL (pr), ALLOCATABLE, DIMENSION (:,:,:,:) :: mycheckers
  REAL (pr), DIMENSION (7) :: sumn
  REAL (pr), DIMENSION (12) :: tempp, tempp2
  REAL (pr) :: espec, mu, KEnew 
  REAL (pr), DIMENSION (6) :: Cvals
  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:,:) :: uu
  REAL (pr), DIMENSION (nlocal,ieq), INTENT (INOUT) :: u 
  REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: pdel
  REAL (pr), DIMENSION (Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1), INTENT (INOUT) :: Rrat
  REAL (pr), DIMENSION (Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,Nspec-1), INTENT (IN) :: Yin
  REAL (pr) ::   pi2, kmagE2, const, r, kmag, volconst, const2
  INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
  INTEGER, INTENT (IN) :: nlocal, ieq
  INTEGER, DIMENSION (3)   :: offset
  INTEGER :: nloc
  INTEGER, DIMENSION(nwlt) ::  i_arr,deriv_lev_loc
  INTEGER, DIMENSION(nwlt,1:dim) ::  indx_loc
  INTEGER, DIMENSION(1) :: SEED
  LOGICAL :: wetru


!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
   !OPEN(unit=85,file="densitycheck.txt")
   !WRITE(85,*) Rrat(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3))
   !CLOSE(85)
   !STOP
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

  pi=4.0_pr*atan(1.0_pr)
  pi2=pi*2.0_pr
  volconst=(REAL(dim,pr)+1.0_pr)/3.0_pr*pi

  WRITE(*,'("SPECTRAL INITIALIZATION: velocity for compressible X-double-delta, iter= ",I5)'),iter
  IF( iter == 1 ) THEN

  IF(ALLOCATED(uu)) DEALLOCATE(uu)
  ALLOCATE(uu(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,6))
  IF(ALLOCATED(kw)) DEALLOCATE(kw)
  ALLOCATE(kw(3,MAXVAL(Nxyz_init(:))+2))
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  IF (mydebug) THEN
     IF (ALLOCATED(mycheckers)) DEALLOCATE(mycheckers)
     ALLOCATE(mycheckers(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,6))
  END IF
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

     IF(  MOD(MOD(Nxyz_init(1),nxyz(1)),2) /= 0 .or. &
          MOD(MOD(Nxyz_init(2),nxyz(2)),2) /= 0 .or. &
          (dim == 3 .AND. MOD(MOD(Nxyz_init(3),nxyz(3)),2) /= 0 ))  THEN
        PRINT *,'Error in randspec(), mod(mod(Nxyz_init,nxyz)),2) /= 0 '
        PRINT *,' mod(mod(Nxyz_init,nxyz)) =', &
             MOD(MOD(Nxyz_init(1),nxyz(1)),2), &
             MOD(MOD(Nxyz_init(2),nxyz(2)),2), &
             MOD(MOD(Nxyz_init(3),nxyz(3)),2)
        PRINT *,' Exiting ... '
        stop
     END IF
 
  kw(1,:)=0.0_pr
  kw(2,:)=0.0_pr
  kw(3,:)=0.0_pr

!Setting up wave numbers, if domain is not 2*pi^3, then need the pi2/Lxyz terms
  DO i=1,Nxyz_init(1)/2+1
     kw(1,2*i-1)=REAL(i-1,pr)!*pi2/Lxyz_init(1)
     kw(1,2*i)=kw(1,2*i-1)
  END DO
  DO j=1,Nxyz_init(2)/2
     kw(2,j)=REAL(j-1,pr)!*pi2/Lxyz_init(2)
     kw(2,j+Nxyz_init(2)/2+1)=(REAL(j,pr)-REAL(Nxyz_init(2),pr)/2.0_pr)!*pi2/Lxyz_init(2)
  END DO
  kw(2,Nxyz_init(2)/2+1)=REAL(Nxyz_init(2),pr)/2.0_pr!*pi2/Lxyz_init(2)
  IF (dim == 3) THEN
     DO k=1,Nxyz_init(3)/2
        kw(3,k)=REAL(k-1,pr)!*pi2/Lxyz_init(3)
        kw(3,k+Nxyz_init(3)/2+1)=(REAL(k,pr)-REAL(Nxyz_init(3),pr)/2.0_pr)!*pi2/Lxyz_init(3)
     END DO
     kw(3,Nxyz_init(3)/2+1)=REAL(Nxyz_init(3),pr)/2.0_pr!*pi2/Lxyz_init(3)
  END IF

!Initialize FFT
  CALL init_fft(Nxyz_init(1),Nxyz_init(2),Nxyz_init(3),Lxyz_init(1),Lxyz_init(2),Lxyz_init(3),oddball)

 IF (dozeroord) THEN
  uu(:,:,:,1:3)=0.0_pr
 ELSE
  SEED(1) = rndsd2
  CALL RANDOM_SEED(PUT=SEED(1:1))

!Initialize velocity field with Gaussian random distribution
  endp=NINT(LOG(REAL(Nxyz_init(1),pr))/LOG(2.0_pr))
  totpts=0
  DO curp=1,endp-1
     checkpts=0
     bp =2**curp
     bpm=2**(curp-1)
     IF (curp.eq.1) bpm=-2
     DO k=1,Nxyz_init(3)+1
        DO j=1,Nxyz_init(2)+1
           DO i=1,Nxyz_init(1)+2
              wetru=(NINT(ABS(kw(1,i))).le.bp .AND. NINT(ABS(kw(2,j))).le.bp .AND. NINT(ABS(kw(3,k))).le.bp) .AND. &
                    (bpm.lt.NINT(ABS(kw(1,i))) .OR. bpm.lt.NINT(ABS(kw(2,j))) .OR. bpm.lt.NINT(ABS(kw(3,k))))
              IF (wetru) THEN
                 checkpts=checkpts+1                 
                 DO m=1,6
                    CALL RANDOM_NUMBER(const)
                    CALL RANDOM_NUMBER(const2)
                    uu(i,j,k,m)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
                 END DO
              END IF
           END DO 
        END DO
     END DO
     IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
     IF (curp.eq.1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim
     IF (curp.eq.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1) - (2**(curp)+2)**dim
     totpts=totpts+checkpts
  END DO
  WRITE(*,'("IN SPECTRAL INITIALIZATION: TOTAL POINTS INITIALIZED:",I12," TOTAL POINTS=",I12)') totpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1)

!Spliting velocity into solenoidal(div(u)=0) and dilatational(curl(u)=0) parts
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=(kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2
           uu(2*i-1,j,k,4)=const*kw(1,2*i-1) !dilatational velocity
           uu(2*i-1,j,k,5)=const*kw(2,j)
           uu(2*i-1,j,k,6)=const*kw(3,k)
           const=(kw(1,2*i)*uu(2*i,j,k,1)+kw(2,j)*uu(2*i,j,k,2)+kw(3,k)*uu(2*i,j,k,3))/kmagE2
           uu(2*i,j,k,4)=const*kw(1,2*i)
           uu(2*i,j,k,5)=const*kw(2,j)
           uu(2*i,j,k,6)=const*kw(3,k)
           uu(2*i,j,k,1)=uu(2*i,j,k,1)-uu(2*i,j,k,4) !solenoidal velocity
           uu(2*i,j,k,2)=uu(2*i,j,k,2)-uu(2*i,j,k,5)
           uu(2*i,j,k,3)=uu(2*i,j,k,3)-uu(2*i,j,k,6)
           uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)-uu(2*i-1,j,k,4)
           uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)-uu(2*i-1,j,k,5)
           uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)-uu(2*i-1,j,k,6)
        END DO
     END DO
  END DO

  CALL ftort(uu(:,:,:,1))  !inverse FFT
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))

!May not be necessary, but normalizing field to ensure no extremely high values
  sumn(:)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2 !Total solenoidal kinetic energy
           sumn(2)=sumn(2)+uu(i,j,k,4)**2+uu(i,j,k,5)**2+uu(i,j,k,6)**2 !Total dilatational kinetic energy
        END DO
     END DO
  END DO
  sumn(:)=sumn(:)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr) !Take average value
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3) !Normalize so average velocity magnitude =1
           uu(i,j,k,4:6)=SQRT(1.0_pr/sumn(2))*uu(i,j,k,4:6)
        END DO
     END DO
  END DO

  CALL rtoft(uu(:,:,:,1)) !Forward FFT
  CALL rtoft(uu(:,:,:,2))
  CALL rtoft(uu(:,:,:,3))
  CALL rtoft(uu(:,:,:,4))
  CALL rtoft(uu(:,:,:,5))
  CALL rtoft(uu(:,:,:,6))

!Imposing Spectrum on velocity
 DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1),pr)+1.0_pr)/2.0_pr),CEILING((REAL(Nxyz_init(2),pr))/2.0_pr),CEILING((REAL(Nxyz_init(3),pr))/2.0_pr))
    r=REAL(knum,pr)
    num=0
    DO m=1,7
       sumn(m)=0.0_pr
    END DO
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              num=num+1
              DO m=1,6
                 sumn(m)=sumn(m)+uu(2*i-1,j,k,m)**2+uu(2*i,j,k,m)**2 !Find kinetic energy in wavenumber shell
              END DO
           END IF
        END DO
     END DO
  END DO
  sumn(1:3)=sumn(1)+sumn(2)+sumn(3) !Total kinetic energy in shell
  sumn(4:6)=sumn(4)+sumn(5)+sumn(6) 
  sumn(7)=REAL(num,pr) !number of wavenumbers in shell
  DO m=1,6
     IF (sumn(m)<0.0000001_pr) THEN
        sumn(m)=9999999999.0_pr
     END IF
  END DO
  DO m=1,6
     Cvals(m)=2.0_pr*sumn(7)/(volconst*((r+0.5_pr)**dim-(r-0.5_pr)**dim)*sumn(m)) !coefficient for specific shell
  END DO 
  IF (knum==1) THEN
     DO m=1,6
        Cvals(m)=2.0_pr*sumn(7)/(volconst*((1.5_pr)**dim)*sumn(m))
     END DO
  END IF
  IF (r>KMAX) THEN
     Cvals(:)=0.0_pr
  END IF
  espec=r**4/kpk**5*EXP(-2.0_pr*(r/kpk)**2) !spectrum to be imposed

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)*SQRT(espec*Cvals(1))  !Normalize the shell values to obtain the imposed spectrum
              uu(2*i,j,k,1)=uu(2*i,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i,j,k,2)=uu(2*i,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i,j,k,3)=uu(2*i,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i-1,j,k,4)=uu(2*i-1,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i,j,k,4)=uu(2*i,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i,j,k,5)=uu(2*i,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)*SQRT(ERAT*espec*Cvals(6))
              uu(2*i,j,k,6)=uu(2*i,j,k,6)*SQRT(ERAT*espec*Cvals(6))
           END IF
        END DO
     END DO
  END DO
 END DO

  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=MAX(const,ABS((kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2))
           const=MAX(const,ABS((kw(1,2*i  )*uu(2*i  ,j,k,1)+kw(2,j)*uu(2*i  ,j,k,2)+kw(3,k)*uu(2*i  ,j,k,3))/kmagE2))
        END DO
     END DO
  END DO
  PRINT *, 'TESTING SOLENOIDAL VELOCITY: MAX(ABS(du^s_i/dx_i)) = ', const
  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=MAX(const,ABS((kw(1,2*i-1)*uu(2*i-1,j,k,4)+kw(2,j)*uu(2*i-1,j,k,5)+kw(3,k)*uu(2*i-1,j,k,6))/kmagE2))
           const=MAX(const,ABS((kw(1,2*i  )*uu(2*i  ,j,k,4)+kw(2,j)*uu(2*i  ,j,k,5)+kw(3,k)*uu(2*i  ,j,k,6))/kmagE2))
        END DO
     END DO
  END DO
  PRINT *, 'ALSO DILATATIONAL VELOCITY : MAX(ABS(du^d_i/dx_i)) = ', const

  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))

  PRINT *, 'B4 SUM and RESCALE - MAXABS SOLENOIDAL: ', MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1:3)))
  PRINT *, 'B4 SUM and RESCALE - MAXABS DILATATION: ', MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4:6)))

  uu(:,:,:,1:3)=uu(:,:,:,1:3)+uu(:,:,:,4:6) !Add together solenoidal and dilatational parts
  sumn(1)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2 !Total kinetic energy
        END DO
     END DO
  END DO
  sumn(1)=sumn(1)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)/2.0_pr/KErand !Getting ratio of average value of kinetic energy to imposed KE
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3) !Ensures that total KE = imposed KE
        END DO
     END DO
  END DO
 END IF  !not dozeroord

  !Must add dilatational velocity
  DO myindj=1,3
     uu(:,:,:,3+myindj)=LOG(Rrat(:,:,:))
     CALL rtoft(uu(:,:,:,3+myindj))
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)/2+1
              IF (myindj==1) THEN
                 num=2*i-1
              ELSE IF (myindj==2) THEN
                 num=j
              ELSE
                 num=k
              END IF
              const=uu(2*i,j,k,3+myindj)*kw(myindj,num)  !d[ln(rho)]/dx_j
              uu(2*i,j,k,3+myindj)=uu(2*i-1,j,k,3+myindj)*kw(myindj,num)
              uu(2*i-1,j,k,3+myindj)=-const
           END DO
        END DO 
     END DO
     CALL ftort(uu(:,:,:,3+myindj))   
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)
              const=SUM(Yin(i,j,k,1:Nspec-1)*bD_in(1:Nspec-1))+(1.0_pr-SUM(Yin(i,j,k,1:Nspec-1)))*bD_in(Nspec)   !D
              uu(i,j,k,3+myindj)=uu(i,j,k,3+myindj)*const/Re/Sc   !D/Re/Sc * d[ln(rho)]/dx_j
           END DO
        END DO
     END DO
  END DO

  IF (checkdivg) THEN
  CALL rtoft(uu(:,:,:,1))
  CALL rtoft(uu(:,:,:,2))
  CALL rtoft(uu(:,:,:,3))
  CALL rtoft(uu(:,:,:,4))
  CALL rtoft(uu(:,:,:,5))
  CALL rtoft(uu(:,:,:,6))
  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=MAX(const,ABS((kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2))
           const=MAX(const,ABS((kw(1,2*i  )*uu(2*i  ,j,k,1)+kw(2,j)*uu(2*i  ,j,k,2)+kw(3,k)*uu(2*i  ,j,k,3))/kmagE2))
        END DO
     END DO
  END DO
  PRINT *, 'TESTING RANDOM VELOCITY : MAX(ABS(du^r_i/dx_i)) = ', const
  const=0.0_pr
  !Ensure solenoidal velocity is divergence free
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=MAX(const,ABS((kw(1,2*i-1)*uu(2*i-1,j,k,4)+kw(2,j)*uu(2*i-1,j,k,5)+kw(3,k)*uu(2*i-1,j,k,6))/kmagE2))
           const=MAX(const,ABS((kw(1,2*i  )*uu(2*i  ,j,k,4)+kw(2,j)*uu(2*i  ,j,k,5)+kw(3,k)*uu(2*i  ,j,k,6))/kmagE2))
        END DO
     END DO
  END DO
  PRINT *, 'AND ALSO MIXING VELOCITY: MAX(ABS(du^m_i/dx_i)) = ', const
  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))
  END IF
  PRINT *, 'MAXABS RANDOM: ', MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1:3)))
  PRINT *, 'MAXABS MIXING: ', MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4:6)))

  uu(:,:,:,1:3)=uu(:,:,:,1:3)+uu(:,:,:,4:6) !Add together solenoidal and dilatational parts
         !  actual <KE> will be greater than KE, but dilatatational part should be small

  KEnew=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           KEnew=KEnew+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2 !Total kinetic energy
        END DO
     END DO
  END DO
  KEnew=KEnew/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)/2.0_pr !Getting actual <KE>

  PRINT *, 'Old <KE>=',KE,' Old pbar=',pbar,' Old Tbar=',Tconst
  pbar=pbar/KE*KEnew
  Tconst=Tconst/KE*KEnew
  KE=KEnew
  PRINT *, 'New <KE>=',KE,' New pbar=',pbar,' New Tbar=',Tconst

!Done with velocity, moving on to the termodynamic variables

!The notation of the comments are from notebook #10, about 1/8 from the end
!Rrat is rho
!pdel is pressure variation from mean
  tempp(:)=0.0_pr
  uu(:,:,:,6)=0.0_pr
  DO myindi=1,3
    DO myindj=1,3
       uu(:,:,:,4)=uu(:,:,:,myindi)
       uu(:,:,:,5)=uu(:,:,:,myindj)
       CALL rtoft(uu(:,:,:,4))
       CALL rtoft(uu(:,:,:,5)) 
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                const=uu(2*i,j,k,5)*kw(myindi,knum)  !du_j/dx_i
                uu(2*i,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)
                uu(2*i-1,j,k,5)=-const 
                const=uu(2*i,j,k,4)*kw(myindj,num)  !du_i/dx_j
                uu(2*i,j,k,4)=uu(2*i-1,j,k,4)*kw(myindj,num)
                uu(2*i-1,j,k,4)=-const
             END DO
          END DO 
       END DO
       uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,5) !du^_i/dx_j + du^_j/dx_i
       IF (myindi.eq.myindj) THEN
          DO myindk=1,3
             uu(:,:,:,5)=uu(:,:,:,myindk)
             CALL rtoft(uu(:,:,:,5))
             DO k=1,Nxyz_init(3)
                DO j=1,Nxyz_init(2)
                   DO i=1,Nxyz_init(1)/2+1
                      IF (myindk==1) THEN
                         knum=2*i-1
                      ELSE IF (myindk==2) THEN
                         knum=j
                      ELSE
                         knum=k
                      END IF
                      const=uu(2*i,j,k,5)*kw(myindk,knum)  !du_k/dx_k
                      uu(2*i,j,k,5)=uu(2*i-1,j,k,5)*kw(myindk,knum)
                      uu(2*i-1,j,k,5)=-const
                   END DO
                END DO 
             END DO
             uu(:,:,:,4)=uu(:,:,:,4)-2.0_pr/3.0_pr*uu(:,:,:,5)  !du_j/dx_i + du_i/dx_j - 2/3*delta_(i,j)*du_k/du_k
          END DO
       END IF
       CALL ftort(uu(:,:,:,4))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)
                const=SUM(Yin(i,j,k,1:Nspec-1)*mu_in(1:Nspec-1))+(1.0_pr-SUM(Yin(i,j,k,1:Nspec-1)))*mu_in(Nspec)   !mu
                uu(i,j,k,4)=uu(i,j,k,4)*const   !tau_ij
             END DO
          END DO
       END DO
       CALL rtoft(uu(:,:,:,4))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                const=uu(2*i,j,k,4)*kw(myindj,num)  !dtau_ij/dx_j
                uu(2*i,j,k,4)=uu(2*i-1,j,k,4)*kw(myindj,num)
                uu(2*i-1,j,k,4)=-const
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,4))  !dtau_ij/dx_j
       IF (NOT(dozeroord)) uu(:,:,:,4)=uu(:,:,:,4)/Rrat(:,:,:)   !1/rho*dtau_ij/dx_j

       uu(:,:,:,5)=uu(:,:,:,myindi)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                const=uu(2*i,j,k,5)*kw(myindj,num)  !du_i/dx_j
                uu(2*i,j,k,5)=uu(2*i-1,j,k,5)*kw(myindj,num)
                uu(2*i-1,j,k,5)=-const
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,5))
       IF (dozeroord) THEN
          uu(:,:,:,5)=uu(:,:,:,5)*uu(:,:,:,myindj)*Rrat(:,:,:)   !rho*u_j*du_i/dx_j
       ELSE
          uu(:,:,:,5)=uu(:,:,:,5)*uu(:,:,:,myindj)   !u_j*du_i/dx_j
       END IF

       uu(:,:,:,4)=-uu(:,:,:,4)/Re+uu(:,:,:,5)   
                   !  -(  -[u_j*du_i/dx_j] + 1/Re*[1/rho*dtau_ij/dx_j] ) or  -(  -[rho*u_j*du_i/dx_j] + 1/Re*[dtau_ij/dx_j] ) 

       IF (dozeroord) THEN
          uu(:,:,:,5)=Rrat(:,:,:)*uu(:,:,:,myindj)
          CALL rtoft(uu(:,:,:,5))
          DO k=1,Nxyz_init(3)
             DO j=1,Nxyz_init(2)
                DO i=1,Nxyz_init(1)/2+1
                   IF (myindj==1) THEN
                      knum=2*i-1
                   ELSE IF (myindj==2) THEN
                      knum=j
                   ELSE
                      knum=k
                   END IF
                   const=uu(2*i,j,k,5)*kw(myindj,knum)   ! drho*u_j/dx_j
                   uu(2*i,j,k,5)=uu(2*i-1,j,k,5)*kw(myindj,knum)
                   uu(2*i-1,j,k,5)=-const
                END DO
             END DO 
          END DO
          CALL ftort(uu(:,:,:,5))
          uu(:,:,:,5)=uu(:,:,:,5)/Rrat(:,:,:)  !1/rho*drho*u_j/dx_j
          CALL rtoft(uu(:,:,:,5))
          DO k=1,Nxyz_init(3)
             DO j=1,Nxyz_init(2)
                DO i=1,Nxyz_init(1)/2+1
                   IF (myindi==1) THEN
                      knum=2*i-1
                   ELSE IF (myindi==2) THEN
                      knum=j
                   ELSE
                      knum=k
                   END IF
                   const=uu(2*i,j,k,5)*kw(myindi,knum)   ! d/dx_i[ 1/rho * drho*u_j/dx_j ]
                   uu(2*i,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)
                   uu(2*i-1,j,k,5)=-const
                END DO
             END DO 
          END DO
          CALL ftort(uu(:,:,:,5))
          DO k=1,Nxyz_init(3)
             DO j=1,Nxyz_init(2)
                DO i=1,Nxyz_init(1)
                   const=SUM(Yin(i,j,k,1:Nspec-1)*bD_in(1:Nspec-1))+(1.0_pr-SUM(Yin(i,j,k,1:Nspec-1)))*bD_in(Nspec)   !D
                   uu(i,j,k,5)=uu(i,j,k,5)*const/Re/Sc*Rrat(i,j,k)   !D/Re/Sc*rho * d/dx_i[ 1/rho * drho*u_j/dx_j ]
                END DO
             END DO
          END DO

          uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,5)  !adding on first term to g
                   ! -(  -[rho*u_j*du_i/dx_j] + 1/Re*[dtau_ij/dx_j] - D/Re/Sc*rho * d/dx_i[ 1/rho * drho*u_j/dx_j ] ) 
       END IF

       CALL rtoft(uu(:,:,:,4))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   const=uu(2*i,j,k,4)*kw(myindi,knum)/kmagE2  !first part of g=F^-1[-1/k^2 F(S)]=P if dozeroord
                   uu(2*i,j,k,4)=uu(2*i-1,j,k,4)*kw(myindi,knum)/kmagE2  
                   uu(2*i-1,j,k,4)=-const
                ELSE
                   uu(2*i-1,j,k,4)=0.0_pr
                   uu(2*i,j,k,4)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,4))
       IF (myindi.eq.myindj .AND. NOT(dozeroord)) THEN  !Needed this to save on memory
          uu(:,:,:,5)=Rrat(:,:,:)*uu(:,:,:,myindi)
          CALL rtoft(uu(:,:,:,5))
          DO k=1,Nxyz_init(3)
             DO j=1,Nxyz_init(2)
                DO i=1,Nxyz_init(1)/2+1
                   IF (myindi==1) THEN
                      knum=2*i-1
                   ELSE IF (myindi==2) THEN
                      knum=j
                   ELSE
                      knum=k
                   END IF
                   const=uu(2*i,j,k,5)*kw(myindi,knum)
                   uu(2*i,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)
                   uu(2*i-1,j,k,5)=-const
                END DO
             END DO 
          END DO
          CALL ftort(uu(:,:,:,5))
          DO k=1,Nxyz_init(3)
             DO j=1,Nxyz_init(2)
                DO i=1,Nxyz_init(1)
                   const=SUM(Yin(i,j,k,1:Nspec-1)*bD_in(1:Nspec-1))+(1.0_pr-SUM(Yin(i,j,k,1:Nspec-1)))*bD_in(Nspec)   !D
                   uu(i,j,k,5)=-uu(i,j,k,5)*const/Re/Sc/Rrat(i,j,k)   !-D/Re/Sc/rho * d[rho*u_i]/dx_i
                END DO
             END DO
          END DO
          uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,5)  !adding on first term to g
       END IF
       uu(:,:,:,6)=uu(:,:,:,6)+uu(:,:,:,4)   !g (in real space)
    END DO
  END DO


!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX 
  IF (checkdivg) THEN
     uu(:,:,:,4)=uu(:,:,:,6) !g
     CALL rtoft(uu(:,:,:,4))
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)/2+1
              kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
              uu(2*i-1,j,k,4)=-uu(2*i-1,j,k,4)*kmagE2
              uu(2*i  ,j,k,4)=-uu(2*i  ,j,k,4)*kmagE2
           END DO
        END DO
     END DO
     CALL ftort(uu(:,:,:,4))
     PRINT *, 'LAPLACIAN OF g:   MAXMINAVG(d^2 g/dx_i dx_i) = '
     PRINT *, MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
     IF (mydebug) mycheckers(:,:,:,1)=uu(:,:,:,4)
     IF (mydebug) mycheckers(:,:,:,4)=uu(:,:,:,6)
     IF (mydebug) THEN
        uu(:,:,:,5)=0.0_pr
        DO myindi=1,3
           uu(:,:,:,4)=uu(:,:,:,6) !g
           CALL rtoft(uu(:,:,:,4))
           DO k=1,Nxyz_init(3)
              DO j=1,Nxyz_init(2)
                 DO i=1,Nxyz_init(1)/2+1
                    IF (myindi==1) THEN
                       knum=2*i-1
                    ELSE IF (myindi==2) THEN
                       knum=j
                    ELSE
                       knum=k
                    END IF
                    const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !dg/dx_i
                    uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
                    uu(2*i  ,j,k,4)= const
                 END DO
              END DO
           END DO
           CALL ftort(uu(:,:,:,4))
           uu(:,:,:,4)=uu(:,:,:,4)*Rrat(:,:,:)  ! rho*dg/dx_i
           CALL rtoft(uu(:,:,:,4))
           DO k=1,Nxyz_init(3)
              DO j=1,Nxyz_init(2)
                 DO i=1,Nxyz_init(1)/2+1
                    IF (myindi==1) THEN
                       knum=2*i-1
                    ELSE IF (myindi==2) THEN
                       knum=j
                    ELSE
                       knum=k
                    END IF
                    const          = uu(2*i-1,j,k,4)*kw(myindi,knum)
                    uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
                    uu(2*i  ,j,k,4)= const
                 END DO
              END DO
           END DO
           CALL ftort(uu(:,:,:,4))
           uu(:,:,:,5)=uu(:,:,:,5) + uu(:,:,:,4)  ! d/dx_i [rho * dg/dx_i]
        END DO
        mycheckers(:,:,:,6)=uu(:,:,:,5)
     END IF
  END IF
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX 
 
  IF (NOT(dozeroord)) THEN
  uu(:,:,:,4)=uu(:,:,:,6)  ! g
  CALL rtoft(uu(:,:,:,4))  ! g^
  uu(:,:,:,6)=0.0_pr
  DO myindi=1,3
       uu(:,:,:,5)=uu(:,:,:,4)  ! g^
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                const=uu(2*i-1,j,k,5)*kw(myindi,knum)
                uu(2*i-1,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)
                uu(2*i,j,k,5)=const !(dg/dxi)^
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)*Rrat(:,:,:) !rho*dg/dxi
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   const=-uu(2*i-1,j,k,5)*kw(myindi,knum)/kmagE2 ! G^_i
                   uu(2*i-1,j,k,5)=uu(2*i,j,k,5)*kw(myindi,knum)/kmagE2
                   uu(2*i,j,k,5)=const
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       uu(:,:,:,6)=uu(:,:,:,6)+uu(:,:,:,5) ! G^
  END DO 

  DO myindi=1,3
     uu(:,:,:,5)=uu(:,:,:,6)  ! G^
     DO k=1,Nxyz_init(3) 
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)/2+1
              IF (myindi==1) THEN
                 knum=2*i-1
              ELSE IF (myindi==2) THEN
                 knum=j
              ELSE
                 knum=k
              END IF
              const=uu(2*i-1,j,k,5)*kw(myindi,knum)   ! (dG/dx_i)^
              uu(2*i-1,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)
              uu(2*i,j,k,5)=const
           END DO
        END DO 
     END DO
     CALL ftort(uu(:,:,:,5))
     uu(:,:,:,5)=uu(:,:,:,5)/Rrat(:,:,:)   ! 1/rho*dG/dx_i
     tempp(9+myindi)=-SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)  !RHS_j=-<1/rho*dG/dx_i>
     PRINT *, 'j= ', myindi, 'RHS_j= ', tempp(9+myindi)
  END DO 

  DO myindi=1,3
    DO myindj=1,myindi
       uu(:,:,:,5)=Rrat(:,:,:)
       CALL rtoft(uu(:,:,:,5))  !rho^
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2 !(dQ_i/dx_j)^
                   uu(2*i,j,k,5)=uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)/Rrat(:,:,:)  !1/rho*dQ_i/dx_j
       tempp((myindi-1)*3+myindj)=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3) 
                                                                                     !Aij+delta_ij = <1/rho*dQ_i/dx_j>
       PRINT *, 'i=',myindi,'j=',myindj,'Aij=',tempp((myindi-1)*3+myindj)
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
  PRINT *, 'Mi =   ',tempp(1:3)

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  IF (mydebug) THEN
     PRINT *, ' '
     PRINT *, '!@#$%^&**&^%$#@! IN MYDEBUGGING !@#$%^&**&^%$#@!'
     PRINT *, 'MATRIX:'
     PRINT *, tempp2(1:3),tempp2(10)
     PRINT *, tempp2(4:6),tempp2(11)
     PRINT *, tempp2(7:9),tempp2(12)
     PRINT *, 'THESE SHOULD ALL BE ZERO'
     PRINT *, 'j=1',tempp2(1)*tempp(1)+tempp2(2)*tempp(2)+tempp2(3)*tempp(3)-tempp2(10)
     PRINT *, 'j=2',tempp2(4)*tempp(1)+tempp2(5)*tempp(2)+tempp2(6)*tempp(3)-tempp2(11)
     PRINT *, 'j=3',tempp2(7)*tempp(1)+tempp2(8)*tempp(2)+tempp2(9)*tempp(3)-tempp2(12)
     PRINT *, '!@#$%^&**&^%$#@!!@#$%^&**&^%$#@!!@#$%^&**&^%$#@!'
     PRINT *, ' '
  END IF
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

  uu(:,:,:,5)=Rrat(:,:,:)
  CALL rtoft(uu(:,:,:,5))
  DO myindi=1,3
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i,j,k,6)=uu(2*i,j,k,6)-uu(2*i-1,j,k,5)*kw(myindi,knum)/kmagE2*tempp(myindi)     !G^ + Qi^ * Mi  Imag
                   uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)+uu(2*i,j,k,5)*kw(myindi,knum)/kmagE2*tempp(myindi)     !G^ + Qi^ * Mi  Real
                ELSE
                   uu(2*i,j,k,6)=0.0_pr
                   uu(2*i-1,j,k,6)=0.0_pr 
                END IF
             END DO
          END DO
       END DO
  END DO
  CALL ftort(uu(:,:,:,6))    !G + Qi*Mi = p'
  END IF  !extra work for not dozeroord

  PRINT *, 'MAX[abs(G+Qi*Mi)] = MAX[p'']',  MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6)))
  PRINT *, '<p> = ', pbar
  uu(:,:,:,6) = uu(:,:,:,6)+pbar 


!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  IF (checkdivg) THEN
  CALL rtoft(uu(:,:,:,1))
  CALL rtoft(uu(:,:,:,2))
  CALL rtoft(uu(:,:,:,3))
  const=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=MAX(const,ABS((kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2))
           const=MAX(const,ABS((kw(1,2*i  )*uu(2*i  ,j,k,1)+kw(2,j)*uu(2*i  ,j,k,2)+kw(3,k)*uu(2*i  ,j,k,3))/kmagE2))
        END DO
     END DO
  END DO
  PRINT *, 'VELOCITY : MAX(ABS(du_i/dx_i)) = ', const
  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  PRINT *, 'MAXABS VELOCITY: ', MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1:3)))

  uu(:,:,:,5)=0.0_pr
  DO myindi=1,3
  uu(:,:,:,4)=uu(:,:,:,6) !Pressure
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !dp/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  uu(:,:,:,4)=uu(:,:,:,4)/Rrat(:,:,:)  ! 1/rho*dp/dx_i
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum)
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  uu(:,:,:,5)=uu(:,:,:,5) + uu(:,:,:,4)  ! d/dx_i [1/rho * dp/dx_i]
  END DO
  PRINT *, 'CHECKING WITH EQUATION:  MAXMINAVG(d/dx_i[1/rho * dp/dx_i]) = '
  PRINT *, MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
  PRINT *, MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
  PRINT *, SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
  IF (mydebug) mycheckers(:,:,:,2)=uu(:,:,:,5)

  uu(:,:,:,4)=uu(:,:,:,6) !Pressure
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           uu(2*i-1,j,k,4)=-uu(2*i-1,j,k,4)*kmagE2
           uu(2*i  ,j,k,4)=-uu(2*i  ,j,k,4)*kmagE2
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  PRINT *, 'LAPLACIAN OF PRESSURE:   MAXMINAVG(d^2 p/dx_i dx_i) = '
  PRINT *, MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
  PRINT *, MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
  PRINT *, SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
  IF (mydebug) mycheckers(:,:,:,3)=uu(:,:,:,4)

  IF (mydebug) THEN
     PRINT *, ' '
     PRINT *, '!@#$%^&**&^%$#@! IN MYDEBUGGING !@#$%^&**&^%$#@!'

  !mycheckers(:,:,:,3)=d^2 p/dx_i dx_i
  !mycheckers(:,:,:,2)=d/dx_i[1/rho * dp/dx_i]
  !mycheckers(:,:,:,6)=d/dx_i [rho * dg/dx_i]
  !mycheckers(:,:,:,1)=d^2 g/dx_i dx_i
  !mycheckers(:,:,:,4)=g
  !uu(:,:,:,6)        =p

  DO myindi=1,3
  uu(:,:,:,4)=mycheckers(:,:,:,4) !g
  uu(:,:,:,5)=uu(:,:,:,6) !p
  CALL rtoft(uu(:,:,:,4))
  CALL rtoft(uu(:,:,:,5))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !dg/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
           const          = uu(2*i-1,j,k,5)*kw(myindi,knum) !dp/dx_i
           uu(2*i-1,j,k,5)=-uu(2*i  ,j,k,5)*kw(myindi,knum)
           uu(2*i  ,j,k,5)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  mycheckers(:,:,:,5)=ABS(uu(:,:,:,5)/Rrat(:,:,:)-uu(:,:,:,4)-tempp(myindi))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (1/rho*dp/dx_i)-(dg/dx_i+M_i) for i=',myindi
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))
  END DO
     
     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,1)-mycheckers(:,:,:,3))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (d^2 g/dx_i dx_i) - (d^2 p/dx_i dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

     mycheckers(:,:,:,5)=ABS(Rrat(:,:,:)*mycheckers(:,:,:,1)-mycheckers(:,:,:,3))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (rho*d^2 g/dx_i dx_i) - (d^2 p/dx_i dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,2)-mycheckers(:,:,:,1))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (d^2 g/dx_i dx_i) - (d/dx_i[1/rho * dp/dx_i])= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))
     mycheckers(:,:,:,2)=Rrat(:,:,:)*mycheckers(:,:,:,1)-mycheckers(:,:,:,3)

     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,3)-mycheckers(:,:,:,6))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (d^2 p/dx_i dx_i)-(d/dx_i[rho*dg/dx_i])= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

  uu(:,:,:,5)=0.0_pr
  DO myindi=1,3
  uu(:,:,:,4)=Rrat(:,:,:) !rho
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !drho/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  uu(:,:,:,5)=uu(:,:,:,5) + uu(:,:,:,4)*tempp(myindi)  ! M_i * drho/dx_i
  END DO
  mycheckers(:,:,:,6)=mycheckers(:,:,:,6)+uu(:,:,:,5)
     
     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,3)-mycheckers(:,:,:,6))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (d^2 p/dx_i dx_i)-(d/dx_i[rho*dg/dx_i]+M_i*drho/dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

  uu(:,:,:,5)=0.0_pr
  DO myindi=1,3
  uu(:,:,:,4)=Rrat(:,:,:) !rho
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !drho/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  mycheckers(:,:,:,5)=uu(:,:,:,4)
  uu(:,:,:,4)=mycheckers(:,:,:,4) !g
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !drho/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (dg/dx_i) for i=',myindi
     PRINT *, MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, SQRT(SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))
  uu(:,:,:,5)=uu(:,:,:,5) + mycheckers(:,:,:,5)*(uu(:,:,:,4)+tempp(myindi))  ! M_i * drho/dx_i
  END DO
     
     mycheckers(:,:,:,1)=uu(:,:,:,5)
     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,1))     
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (drho/dx_i dg/dx_i)+(drho/dx_i M_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

  uu(:,:,:,5)=0.0_pr
  DO myindi=1,3
  uu(:,:,:,4)=Rrat(:,:,:) !rho
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !drho/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (drho/dx_i) for i=',myindi
     PRINT *, MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, SQRT(SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))
  mycheckers(:,:,:,5)=uu(:,:,:,4)
  uu(:,:,:,4)=uu(:,:,:,6) !p
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) 
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (dp/dx_i) for i=',myindi
     PRINT *, MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))
     PRINT *, SQRT(SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))
  uu(:,:,:,5)=uu(:,:,:,5) + mycheckers(:,:,:,5)*uu(:,:,:,4)/Rrat(:,:,:) 
  END DO

     mycheckers(:,:,:,3)=uu(:,:,:,5)   
     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,3))     
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (1/rho*drho/dx_i dp/dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,2)+mycheckers(:,:,:,1))     
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (rho*d^2g/dx_idx_i-d^2p/dx_idx_i+dg/dx_i*drho/dx_i+M_i*drho/dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,2)+mycheckers(:,:,:,3))     
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (rho*d^2g/dx_idx_i-d^2p/dx_idx_i+1/rho*drho/dx_i*dp/dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

     mycheckers(:,:,:,5)=ABS(mycheckers(:,:,:,3)-mycheckers(:,:,:,1))     
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (dg/dx_i*drho/dx_i+M_i*drho/dx_i-1/rho*drho/dx_i dp/dx_i)= '
     PRINT *, MAXVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, MINVAL(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))
     PRINT *, SQRT(SUM(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5)**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))

   !OPEN(unit=75,file="gcheck.txt")
   !WRITE(75,*) mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)
   !CLOSE(75)
   !STOP

   DO k=1,Nxyz_init(3)
   DO j=1,Nxyz_init(2)
   DO i=1,Nxyz_init(1)
   !   mycheckers(i,j,k,4)=SIN(30.0_pr*xx(i,1))+COS(2.0_pr*xx(j,2))+SIN(3.0_pr*xx(k,3))
   !   Rrat(i,j,k)=SIN(3.0_pr*xx(i,1))+SIN(5.0_pr*xx(j,2))+COS(8.0_pr*xx(k,3))
   END DO
   END DO
   END DO

  uu(:,:,:,4)=mycheckers(:,:,:,4) !g
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           uu(2*i-1,j,k,4)=-uu(2*i-1,j,k,4)*kmagE2
           uu(2*i  ,j,k,4)=-uu(2*i  ,j,k,4)*kmagE2
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  mycheckers(:,:,:,3)=uu(:,:,:,4)*Rrat(:,:,:) !rho*d^2g/dx_idx_i

  uu(:,:,:,5)=0.0_pr
  DO myindi=1,3
  uu(:,:,:,4)=Rrat(:,:,:) !rho
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !drho/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  mycheckers(:,:,:,5)=uu(:,:,:,4)
  uu(:,:,:,4)=mycheckers(:,:,:,4) !g
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !dg/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  uu(:,:,:,5)=uu(:,:,:,5) + mycheckers(:,:,:,5)*uu(:,:,:,4)  ! dg/dx_i*drho/dx_i
  END DO
  mycheckers(:,:,:,3)=mycheckers(:,:,:,3)+uu(:,:,:,5)

  uu(:,:,:,5)=0.0_pr
  DO myindi=1,3
  uu(:,:,:,4)=mycheckers(:,:,:,4) !g
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum) !dg/dx_i
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  uu(:,:,:,4)=uu(:,:,:,4)*Rrat(:,:,:)  ! rho*dg/dx_i
  CALL rtoft(uu(:,:,:,4))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
           const          = uu(2*i-1,j,k,4)*kw(myindi,knum)
           uu(2*i-1,j,k,4)=-uu(2*i  ,j,k,4)*kw(myindi,knum)
           uu(2*i  ,j,k,4)= const
        END DO
     END DO
  END DO
  CALL ftort(uu(:,:,:,4))
  uu(:,:,:,5)=uu(:,:,:,5) + uu(:,:,:,4)  ! d/dx_i [rho * dg/dx_i]
  END DO
  mycheckers(:,:,:,3)=mycheckers(:,:,:,3)-uu(:,:,:,5)
     PRINT *, 'MAXDIFF,MINDIFF,RMSDIFF (dg/dx_i*drho/dx_i+rho*d^2g/dx_idx_i-d/dx_i[rho*dg/dx_i])= '
     PRINT *, MAXVAL(ABS(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),3)))
     PRINT *, MINVAL(ABS(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),3)))
     PRINT *, SQRT(SUM(ABS(mycheckers(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),3))**2)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3))
     
     PRINT *, '!@#$%^&**&^%$#@!!@#$%^&**&^%$#@!!@#$%^&**&^%$#@!'
     PRINT *, ' '     
  END IF
  END IF
!  STOP !change Rrat back to IN from INOUT
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

  END IF !done reading in file for iter == 1

  IF (  nxyz(1) > Nxyz_init(1)  .or. &
       nxyz(2) > Nxyz_init(2)  .or. &
       nxyz(3) > Nxyz_init(3) ) THEN

     !
     ! we have used all the input data we can so set iter to -1
     ! (which will cause the memory to be deallocated below)
     !
     iter = -1
  ELSE


     !
     ! Calculate the offsets to put the data into the u array
     !

     offset(1:3) = Nxyz_init(1:dim)/nxyz(1:dim)

     ! Save the field into the flat u array that will be used in the rest
     ! of the code

     !Assumes 3-D inital data field
     CALL get_indices_and_coordinates_by_types ( (/0,2**dim-1/), (/0,3**dim-1/), (/1,j_lev/), &
            j_lev, nloc, i_arr, indx_loc,deriv_lev_loc)
     DO k = 1, nloc
        u(i_arr(k),1) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,1)
        u(i_arr(k),2) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,2)
        u(i_arr(k),3) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,3)
        pdel(i_arr(k)) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,6)   
     END DO
  END IF
  PRINT *,' in read_init iter = ', iter
  IF( iter == -1 ) THEN
     DEALLOCATE(uu)
     DEALLOCATE(kw)
     PRINT *,'DEALLOCATE(uu,kw) in u and Y initialization'
  END IF

  END SUBROUTINE randspecUXcomp

  SUBROUTINE randspecUY(Nxyz_init,Lxyz_init,KMAX,iter,u,nlocal,ieq,pdel,Rrat)

  IMPLICIT NONE
  INTEGER :: i, j, k, knum, num, m, myindi, myindj, curp, endp, bp, bpm, totpts, checkpts 
  INTEGER, INTENT (IN), DIMENSION (3)  :: Nxyz_init
  REAL (pr), INTENT (IN), DIMENSION (3)  :: Lxyz_init 
  REAL (pr), INTENT (IN) :: KMAX
  REAL (pr), ALLOCATABLE, DIMENSION (:,:), SAVE :: kw
  REAL (pr), DIMENSION (7) :: sumn
  REAL (pr), DIMENSION (12) :: tempp
  REAL (pr) :: espec 
  REAL (pr), DIMENSION (6) :: Cvals
  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:,:) :: uu
  REAL (pr), DIMENSION (nlocal,ieq), INTENT (INOUT) :: u 
  REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: pdel
  REAL (pr), DIMENSION (Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1), INTENT (IN) :: Rrat
  REAL (pr) ::   pi2, kmagE2, const, r, kmag, volconst, const2
  INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
  INTEGER, INTENT (IN) :: nlocal, ieq
  INTEGER, DIMENSION (3)   :: offset
  INTEGER :: nloc
  INTEGER, DIMENSION(nwlt) ::  i_arr,deriv_lev_loc
  INTEGER, DIMENSION(nwlt,1:dim) ::  indx_loc
  INTEGER, DIMENSION(1) :: SEED
  LOGICAL :: wetru
  pi=4.0_pr*atan(1.0_pr)
  pi2=pi*2.0_pr
  volconst=4.0_pr/3.0_pr*pi

  WRITE(*,'("SPECTRAL INITIALIZATION: velocity for Y-double-delta, iter= ",I5)'),iter
  IF( iter == 1 ) THEN

  IF(ALLOCATED(uu)) DEALLOCATE(uu)
  ALLOCATE(uu(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,6))
  IF(ALLOCATED(kw)) DEALLOCATE(kw)
  ALLOCATE(kw(3,Nxyz_init(1)+2))


     IF(  MOD(MOD(Nxyz_init(1),nxyz(1)),2) /= 0 .or. &
          MOD(MOD(Nxyz_init(2),nxyz(2)),2) /= 0 .or. &
          (dim == 3 .AND. MOD(MOD(Nxyz_init(3),nxyz(3)),2) /= 0 ))  THEN
        PRINT *,'Error in randspec(), mod(mod(Nxyz_init,nxyz)),2) /= 0 '
        PRINT *,' mod(mod(Nxyz_init,nxyz)) =', &
             MOD(MOD(Nxyz_init(1),nxyz(1)),2), &
             MOD(MOD(Nxyz_init(2),nxyz(2)),2), &
             MOD(MOD(Nxyz_init(3),nxyz(3)),2)
        PRINT *,' Exiting ... '
        stop
     END IF
 
  kw(1,:)=0.0_pr
  kw(2,:)=0.0_pr
  kw(3,:)=0.0_pr

  DO i=1,Nxyz_init(1)/2+1
     kw(1,2*i-1)=REAL(i-1,pr)!*pi2/Lxyz_init(1)
     kw(1,2*i)=kw(1,2*i-1)
  END DO
  DO j=1,Nxyz_init(2)/2
     kw(2,j)=REAL(j-1,pr)!*pi2/Lxyz_init(2)
     kw(2,j+Nxyz_init(2)/2+1)=(REAL(j,pr)-REAL(Nxyz_init(2),pr)/2.0_pr)!*pi2/Lxyz_init(2)
  END DO
  kw(2,Nxyz_init(2)/2+1)=REAL(Nxyz_init(2),pr)/2.0_pr!*pi2/Lxyz_init(2)
  IF (dim == 3) THEN
  DO k=1,Nxyz_init(3)/2
     kw(3,k)=REAL(k-1,pr)!*pi2/Lxyz_init(3)
     kw(3,k+Nxyz_init(3)/2+1)=(REAL(k,pr)-REAL(Nxyz_init(3),pr)/2.0_pr)!*pi2/Lxyz_init(3)
  END DO
  kw(3,Nxyz_init(3)/2+1)=REAL(Nxyz_init(3),pr)/2.0_pr!*pi2/Lxyz_init(3)

  END IF

  SEED(1) = rndsd2
  CALL RANDOM_SEED(PUT=SEED(1:1))

  endp=NINT(LOG(REAL(Nxyz_init(1),pr))/LOG(2.0_pr))
  totpts=0
  DO curp=1,endp-1
     checkpts=0
     bp =2**curp
     bpm=2**(curp-1)
     IF (curp.eq.1) bpm=-2
     DO k=1,Nxyz_init(3)+1
        DO j=1,Nxyz_init(2)+1
           DO i=1,Nxyz_init(1)+2
              wetru=(NINT(ABS(kw(1,i))).le.bp .AND. NINT(ABS(kw(2,j))).le.bp .AND. NINT(ABS(kw(3,k))).le.bp) .AND. &
                    (bpm.lt.NINT(ABS(kw(1,i))) .OR. bpm.lt.NINT(ABS(kw(2,j))) .OR. bpm.lt.NINT(ABS(kw(3,k))))
              IF (wetru) THEN
                 checkpts=checkpts+1                 
                 DO m=1,6
                    CALL RANDOM_NUMBER(const)
                    CALL RANDOM_NUMBER(const2)
                    uu(i,j,k,m)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
                 END DO
              END IF
           END DO 
        END DO
     END DO
     IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
     IF (curp.eq.1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim
     IF (curp.eq.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1) - (2**(curp)+2)**dim
     totpts=totpts+checkpts
  END DO
  WRITE(*,'("IN SPECTRAL INITIALIZATION: TOTAL POINTS INITIALIZED:",I12," TOTAL POINTS=",I12)') totpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1)

  CALL init_fft(Nxyz_init(1),Nxyz_init(2),Nxyz_init(3),Lxyz_init(1),Lxyz_init(2),Lxyz_init(3),oddball)

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=(kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2
           uu(2*i-1,j,k,4)=const*kw(1,2*i-1)
           uu(2*i-1,j,k,5)=const*kw(2,j)
           uu(2*i-1,j,k,6)=const*kw(3,k)
           const=(kw(1,2*i)*uu(2*i,j,k,1)+kw(2,j)*uu(2*i,j,k,2)+kw(3,k)*uu(2*i,j,k,3))/kmagE2
           uu(2*i,j,k,4)=const*kw(1,2*i)
           uu(2*i,j,k,5)=const*kw(2,j)
           uu(2*i,j,k,6)=const*kw(3,k)
           uu(2*i,j,k,1)=uu(2*i,j,k,1)-uu(2*i,j,k,4)
           uu(2*i,j,k,2)=uu(2*i,j,k,2)-uu(2*i,j,k,5)
           uu(2*i,j,k,3)=uu(2*i,j,k,3)-uu(2*i,j,k,6)
           uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)-uu(2*i-1,j,k,4)
           uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)-uu(2*i-1,j,k,5)
           uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)-uu(2*i-1,j,k,6)
        END DO
     END DO
  END DO

  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))

  sumn(:)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2
           sumn(2)=sumn(2)+uu(i,j,k,4)**2+uu(i,j,k,5)**2+uu(i,j,k,6)**2
        END DO
     END DO
  END DO
  sumn(:)=sumn(:)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3)
           uu(i,j,k,4:6)=SQRT(1.0_pr/sumn(2))*uu(i,j,k,4:6)
        END DO
     END DO
  END DO

  CALL rtoft(uu(:,:,:,1))
  CALL rtoft(uu(:,:,:,2))
  CALL rtoft(uu(:,:,:,3))
  CALL rtoft(uu(:,:,:,4))
  CALL rtoft(uu(:,:,:,5))
  CALL rtoft(uu(:,:,:,6))

 DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1),pr)+1.0_pr)/2.0_pr),CEILING((REAL(Nxyz_init(2),pr))/2.0_pr),CEILING((REAL(Nxyz_init(3),pr))/2.0_pr))
    r=REAL(knum,pr)
    num=0
    DO m=1,7
       sumn(m)=0.0_pr
    END DO
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              num=num+1
              DO m=1,6
                 sumn(m)=sumn(m)+uu(2*i-1,j,k,m)**2+uu(2*i,j,k,m)**2
              END DO
           END IF
        END DO
     END DO
  END DO
  sumn(1:3)=sumn(1)+sumn(2)+sumn(3)
  sumn(4:6)=sumn(4)+sumn(5)+sumn(6)
  sumn(7)=REAL(num,pr)
  DO m=1,6
     IF (sumn(m)<0.0000001_pr) THEN
        sumn(m)=9999999999.0_pr
     END IF
  END DO
  DO m=1,6
     Cvals(m)=2.0_pr*sumn(7)/(volconst*((r+0.5_pr)**3-(r-0.5_pr)**3)*sumn(m))
  END DO 
  IF (knum==1) THEN
     DO m=1,6
        Cvals(m)=2.0_pr*sumn(7)/(volconst*((1.5_pr)**3)*sumn(m))
     END DO
  END IF
  IF (r>KMAX) THEN
     Cvals(:)=0.0_pr
  END IF
  espec=r**4/kpk**5*EXP(-2*(r/kpk)**2)

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i,j,k,1)=uu(2*i,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i,j,k,2)=uu(2*i,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i,j,k,3)=uu(2*i,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i-1,j,k,4)=uu(2*i-1,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i,j,k,4)=uu(2*i,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i,j,k,5)=uu(2*i,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)*SQRT(ERAT*espec*Cvals(6))
              uu(2*i,j,k,6)=uu(2*i,j,k,6)*SQRT(ERAT*espec*Cvals(6))
           END IF
        END DO
     END DO
  END DO
 END DO


  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))

  uu(:,:,:,1:3)=uu(:,:,:,1:3)+uu(:,:,:,4:6)
  sumn(1)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2
        END DO
     END DO
  END DO
  sumn(1)=sumn(1)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)/2.0_pr/KErand
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3)
        END DO
     END DO
  END DO
 

  tempp(:)=0.0_pr
  uu(:,:,:,4)=0.0_pr
  uu(:,:,:,6)=0.0_pr
  DO myindi=1,3
    DO myindj=1,myindi
       uu(:,:,:,5)=uu(:,:,:,myindi)*uu(:,:,:,myindj)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                   uu(2*i,j,k,5)=uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=-uu(:,:,:,5)/Tconst
       uu(:,:,:,5)=uu(:,:,:,5)/Rrat(:,:,:)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2

                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i,j,k,6)=uu(2*i,j,k,6)+uu(2*i-1,j,k,5)*kw(myindi,knum)/kmagE2     !Mij Imag
                   uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)-uu(2*i,j,k,5)*kw(myindi,knum)/kmagE2     !Mij Real

                   uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                   uu(2*i,j,k,5)=uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                   IF (myindi /= myindj) THEN
                      uu(2*i,j,k,6)=uu(2*i,j,k,6)+uu(2*i-1,j,k,5)*kw(myindj,num)/kmagE2     !Mji Imag
                      uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)-uu(2*i,j,k,5)*kw(myindj,num)/kmagE2     !Mji Real
                   END IF
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF

            END DO
          END DO
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)*Rrat(:,:,:)

       IF (myindi==myindj) THEN
          uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,5)
       ELSE
          uu(:,:,:,4)=uu(:,:,:,4)+2.0_pr*uu(:,:,:,5)
       END IF
    END DO
  END DO 
  tempp(10:12)=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)  !A  

  PRINT *, 'A =   ', tempp(10)
  
  uu(:,:,:,4)=Rrat(:,:,:)
  CALL rtoft(uu(:,:,:,4))
  DO myindj=1,3

       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                uu(2*i,j,k,5)=uu(2*i-1,j,k,4)*kw(myindj,num) 
                uu(2*i-1,j,k,5)=-uu(2*i,j,k,4)*kw(myindj,num)
             END DO
          END DO
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=-uu(:,:,:,5) 
       tempp(9+myindj)=tempp(9+myindj)+SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)  !Cj
 
       PRINT *, 'j=', myindj, 'Cj=', SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)

  END DO

  uu(:,:,:,4)=1.0_pr/Rrat(:,:,:)
  CALL rtoft(uu(:,:,:,4))
  DO myindi=1,3
    DO myindj=1,myindi
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2

                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=uu(2*i-1,j,k,4)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                   uu(2*i,j,k,5)=uu(2*i,j,k,4)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF

             END DO
          END DO
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)*Rrat(:,:,:)
       tempp((myindi-1)*3+myindj)=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3) !Bij

       PRINT *, 'i=',myindi,'j=',myindj,'Bij=',SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)

    END DO
  END DO
  tempp(2)=tempp(4)
  tempp(3)=tempp(7)
  tempp(6)=tempp(8)
  tempp(10:12)=-tempp(10:12)



  const=tempp(4)/tempp(1)
  tempp(5:6)=const*tempp(2:3)-tempp(5:6)
  tempp(11)=const*tempp(10)-tempp(11)
  const=tempp(7)/tempp(1)
  tempp(8:9)=const*tempp(2:3)-tempp(8:9)
  tempp(12)=const*tempp(10)-tempp(12)
  const=tempp(8)/tempp(5)
  tempp(9)=const*tempp(6)-tempp(9)
  tempp(12)=const*tempp(11)-tempp(12)
  tempp(7)=tempp(12)/tempp(9)
  tempp(8)=(tempp(11)-tempp(7)*tempp(6))/tempp(5)
  tempp(9)=(tempp(10)-tempp(7)*tempp(3)-tempp(8)*tempp(2))/tempp(1)
  tempp(1:3)=tempp(7:9)      !Xi

PRINT *, 'Xi =   ',tempp(1:3)

  uu(:,:,:,4)=1.0_pr/Rrat(:,:,:)
  CALL rtoft(uu(:,:,:,4))
  DO myindi=1,3
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2

                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i,j,k,6)=uu(2*i,j,k,6)+uu(2*i-1,j,k,4)*kw(myindi,knum)/kmagE2*tempp(myindi)     !Ni * Xi  Imag
                   uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)-uu(2*i,j,k,4)*kw(myindi,knum)/kmagE2*tempp(myindi)    !Ni * Xi  Real
                ELSE
                   uu(2*i,j,k,6)=0.0_pr
                   uu(2*i-1,j,k,6)=0.0_pr 
                END IF

             END DO
          END DO
       END DO
  END DO

  uu(:,:,:,4)=LOG(Rrat(:,:,:))
  CALL rtoft(uu(:,:,:,4))
  uu(1,1,1,4)=0.0_pr     !Getting [ln(R)]'    i.e.  <ln(R)>=0
  uu(2,1,1,4)=0.0_pr

  CALL ftort(uu(:,:,:,6))    !Mij + Ni*Xi
  CALL ftort(uu(:,:,:,4))    ![ln(R)]'

  PRINT *, 'MAX[abs(Mij+Ni*Xi)] = ',  MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6)))
  PRINT *, 'MAX[abs([ln(R)]'')] = ',  MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)))
  PRINT *, 'MAX[abs((Mij+Ni*Xi)/[ln(R)]'')] = ',  MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6)/uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)))
  PRINT *, 'MIN[[ln(R)]''-(Mij+Ni*Xi)] = ',  MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)-uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))


  uu(:,:,:,6)=uu(:,:,:,6)+uu(:,:,:,4) !Mij + Ni*Xi + [ln(R)]'

  PRINT *, 'RHS MEAN = ',  SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3) 

  uu(:,:,:,5)=EXP(-uu(:,:,:,6))    ! EXP{[ln(rho)]'}
  uu(:,:,:,4)=rhobar*uu(:,:,:,5)/SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))*Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3)
                                                                     !<rho>*EXP{[ln(rho)]'}/<EXP{[ln(rho)]'}>

  PRINT *, 'MAXMIN rho*R',MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)*Rrat(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3))),MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)*Rrat(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3)))
  PRINT *, 'DIFF rho*R',MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)*Rrat(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3)))-MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),4)*Rrat(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3)))


  END IF !done reading in file for iter == 1

  IF (  nxyz(1) > Nxyz_init(1)  .or. &
       nxyz(2) > Nxyz_init(2)  .or. &
       nxyz(3) > Nxyz_init(3) ) THEN

     !
     ! we have used all the input data we can so set iter to -1
     ! (which will cause the memory to be deallocated below)
     !
     iter = -1
  ELSE


     !
     ! Calculate the offsets to put the data into the u array
     !

     offset(1:3) = Nxyz_init(1:dim)/nxyz(1:dim)

     ! Save the field into the flat u array that will be used in the rest
     ! of the code

     !Assumes 3-D inital data field
     CALL get_indices_and_coordinates_by_types ( (/0,2**dim-1/), (/0,3**dim-1/), (/1,j_lev/), &
            j_lev, nloc, i_arr, indx_loc,deriv_lev_loc)
     DO k = 1, nloc
        u(i_arr(k),1) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,1)
        u(i_arr(k),2) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,2)
        u(i_arr(k),3) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,3)
        pdel(i_arr(k)) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,4)   
     END DO
  END IF
  PRINT *,' in read_init iter = ', iter
  IF( iter == -1 ) THEN
     DEALLOCATE(uu)
     DEALLOCATE(kw)
     PRINT *,'DEALLOCATE(uu,kw) in u and Y initialization'
  END IF

  END SUBROUTINE randspecUY


  SUBROUTINE randspecUrhoY(Nxyz_init,Lxyz_init,KMAX,iter,u,nlocal,ieq,pdel,Rrat)

  IMPLICIT NONE
  INTEGER :: i, j, k, knum, num, m, myindi, myindj, bigi , myiter, curp, endp, bp, bpm, totpts, checkpts
  INTEGER, INTENT (IN), DIMENSION (3)  :: Nxyz_init
  REAL (pr), INTENT (IN), DIMENSION (3)  :: Lxyz_init 
  REAL (pr), INTENT (IN) :: KMAX
  REAL (pr), ALLOCATABLE, DIMENSION (:,:), SAVE :: kw
  REAL (pr), DIMENSION (7) :: sumn, mymis, delxn
  REAL (pr), DIMENSION (12) :: tempp
  REAL (pr) :: espec, bigw,smw2
  REAL (pr), DIMENSION (6) :: Cvals
  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:,:) :: uu
  REAL (pr), DIMENSION (nlocal,ieq), INTENT (INOUT) :: u 
  REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: pdel
  REAL (pr), DIMENSION (Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1), INTENT (IN) :: Rrat
  REAL (pr) ::   pi2, kmagE2, const, r, kmag, volconst, const2, iterdiff, mydel, curtau
  INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
  INTEGER, INTENT (IN) :: nlocal, ieq
  INTEGER, DIMENSION (3)   :: offset
  INTEGER :: nloc
  INTEGER, DIMENSION(nwlt) ::  i_arr,deriv_lev_loc
  INTEGER, DIMENSION(nwlt,1:dim) ::  indx_loc
  INTEGER, DIMENSION(1) :: SEED
  LOGICAL :: wetru
  pi=4.0_pr*atan(1.0_pr)
  pi2=pi*2.0_pr
  volconst=4.0_pr/3.0_pr*pi
  bigw=1.0_pr/(1.0_pr/MW_in(1)-1.0_pr/MW_in(2))
  smw2=MW_in(2)

  WRITE(*,'("SPECTRAL INITIALIZATION: velocity for rhoY-double-delta, iter= ",I5)'),iter
  IF( iter == 1 ) THEN

  IF(ALLOCATED(uu)) DEALLOCATE(uu)
  ALLOCATE(uu(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,6))

  IF(ALLOCATED(kw)) DEALLOCATE(kw)
  ALLOCATE(kw(3,Nxyz_init(1)+2))


     IF(  MOD(MOD(Nxyz_init(1),nxyz(1)),2) /= 0 .or. &
          MOD(MOD(Nxyz_init(2),nxyz(2)),2) /= 0 .or. &
          (dim == 3 .AND. MOD(MOD(Nxyz_init(3),nxyz(3)),2) /= 0 ))  THEN
        PRINT *,'Error in randspec(), mod(mod(Nxyz_init,nxyz)),2) /= 0 '
        PRINT *,' mod(mod(Nxyz_init,nxyz)) =', &
             MOD(MOD(Nxyz_init(1),nxyz(1)),2), &
             MOD(MOD(Nxyz_init(2),nxyz(2)),2), &
             MOD(MOD(Nxyz_init(3),nxyz(3)),2)
        PRINT *,' Exiting ... '
        stop
     END IF
 
  kw(1,:)=0.0_pr
  kw(2,:)=0.0_pr
  kw(3,:)=0.0_pr

  DO i=1,Nxyz_init(1)/2+1
     kw(1,2*i-1)=REAL(i-1,pr)!*pi2/Lxyz_init(1)
     kw(1,2*i)=kw(1,2*i-1)

  END DO
  DO j=1,Nxyz_init(2)/2
     kw(2,j)=REAL(j-1,pr)!*pi2/Lxyz_init(2)
     kw(2,j+Nxyz_init(2)/2+1)=(REAL(j,pr)-REAL(Nxyz_init(2),pr)/2.0_pr)!*pi2/Lxyz_init(2)

  END DO
  kw(2,Nxyz_init(2)/2+1)=REAL(Nxyz_init(2),pr)/2.0_pr!*pi2/Lxyz_init(2)

  IF (dim == 3) THEN
  DO k=1,Nxyz_init(3)/2
     kw(3,k)=REAL(k-1,pr)!*pi2/Lxyz_init(3)
     kw(3,k+Nxyz_init(3)/2+1)=(REAL(k,pr)-REAL(Nxyz_init(3),pr)/2.0_pr)!*pi2/Lxyz_init(3)

  END DO
  kw(3,Nxyz_init(3)/2+1)=REAL(Nxyz_init(3),pr)/2.0_pr!*pi2/Lxyz_init(3)

  END IF

  SEED(1) = rndsd2
  CALL RANDOM_SEED(PUT=SEED(1:1))

  endp=NINT(LOG(REAL(Nxyz_init(1),pr))/LOG(2.0_pr))
  totpts=0
  DO curp=1,endp-1
     checkpts=0
     bp =2**curp
     bpm=2**(curp-1)
     IF (curp.eq.1) bpm=-2
     DO k=1,Nxyz_init(3)+1
        DO j=1,Nxyz_init(2)+1
           DO i=1,Nxyz_init(1)+2
              wetru=(NINT(ABS(kw(1,i))).le.bp .AND. NINT(ABS(kw(2,j))).le.bp .AND. NINT(ABS(kw(3,k))).le.bp) .AND. &
                    (bpm.lt.NINT(ABS(kw(1,i))) .OR. bpm.lt.NINT(ABS(kw(2,j))) .OR. bpm.lt.NINT(ABS(kw(3,k))))
              IF (wetru) THEN
                 checkpts=checkpts+1                 
                 DO m=1,6
                    CALL RANDOM_NUMBER(const)
                    CALL RANDOM_NUMBER(const2)
                    uu(i,j,k,m)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
                 END DO
              END IF
           END DO 
        END DO
     END DO
     IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
     IF (curp.eq.1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim
     IF (curp.eq.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1) - (2**(curp)+2)**dim
     totpts=totpts+checkpts
  END DO
  WRITE(*,'("IN SPECTRAL INITIALIZATION: TOTAL POINTS INITIALIZED:",I12," TOTAL POINTS=",I12)') totpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1)

  CALL init_fft(Nxyz_init(1),Nxyz_init(2),Nxyz_init(3),Lxyz_init(1),Lxyz_init(2),Lxyz_init(3),oddball)


  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=(kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2
           uu(2*i-1,j,k,4)=const*kw(1,2*i-1)
           uu(2*i-1,j,k,5)=const*kw(2,j)
           uu(2*i-1,j,k,6)=const*kw(3,k)
           const=(kw(1,2*i)*uu(2*i,j,k,1)+kw(2,j)*uu(2*i,j,k,2)+kw(3,k)*uu(2*i,j,k,3))/kmagE2
           uu(2*i,j,k,4)=const*kw(1,2*i)
           uu(2*i,j,k,5)=const*kw(2,j)
           uu(2*i,j,k,6)=const*kw(3,k)
           uu(2*i,j,k,1)=uu(2*i,j,k,1)-uu(2*i,j,k,4)
           uu(2*i,j,k,2)=uu(2*i,j,k,2)-uu(2*i,j,k,5)
           uu(2*i,j,k,3)=uu(2*i,j,k,3)-uu(2*i,j,k,6)
           uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)-uu(2*i-1,j,k,4)
           uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)-uu(2*i-1,j,k,5)
           uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)-uu(2*i-1,j,k,6)
        END DO
     END DO
  END DO


  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))



  sumn(:)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2
           sumn(2)=sumn(2)+uu(i,j,k,4)**2+uu(i,j,k,5)**2+uu(i,j,k,6)**2
        END DO
     END DO
  END DO
  sumn(:)=sumn(:)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3)
           uu(i,j,k,4:6)=SQRT(1.0_pr/sumn(2))*uu(i,j,k,4:6)
        END DO
     END DO
  END DO

  CALL rtoft(uu(:,:,:,1))
  CALL rtoft(uu(:,:,:,2))
  CALL rtoft(uu(:,:,:,3))
  CALL rtoft(uu(:,:,:,4))
  CALL rtoft(uu(:,:,:,5))
  CALL rtoft(uu(:,:,:,6))

 DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1),pr)+1.0_pr)/2.0_pr),CEILING((REAL(Nxyz_init(2),pr))/2.0_pr),CEILING((REAL(Nxyz_init(3),pr))/2.0_pr))
    r=REAL(knum,pr)
    num=0
    DO m=1,7
       sumn(m)=0.0_pr
    END DO
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              num=num+1
              DO m=1,6
                 sumn(m)=sumn(m)+uu(2*i-1,j,k,m)**2+uu(2*i,j,k,m)**2
              END DO
           END IF
        END DO
     END DO
  END DO
  sumn(1:3)=sumn(1)+sumn(2)+sumn(3)
  sumn(4:6)=sumn(4)+sumn(5)+sumn(6)
  sumn(7)=REAL(num,pr)
  DO m=1,6
     IF (sumn(m)<0.0000001_pr) THEN
        sumn(m)=9999999999.0_pr
     END IF
  END DO

  DO m=1,6
     Cvals(m)=2.0_pr*sumn(7)/(volconst*((r+0.5_pr)**3-(r-0.5_pr)**3)*sumn(m))
  END DO 
  IF (knum==1) THEN
     DO m=1,6
        Cvals(m)=2.0_pr*sumn(7)/(volconst*((1.5_pr)**3)*sumn(m))
     END DO
  END IF
  IF (r>KMAX) THEN
     Cvals(:)=0.0_pr
  END IF

  espec=r**4/kpk**5*EXP(-2*(r/kpk)**2)

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i,j,k,1)=uu(2*i,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i,j,k,2)=uu(2*i,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i,j,k,3)=uu(2*i,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i-1,j,k,4)=uu(2*i-1,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i,j,k,4)=uu(2*i,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i,j,k,5)=uu(2*i,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)*SQRT(ERAT*espec*Cvals(6))
              uu(2*i,j,k,6)=uu(2*i,j,k,6)*SQRT(ERAT*espec*Cvals(6))
           END IF
        END DO
     END DO
  END DO
 END DO

  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))


  uu(:,:,:,1:3)=uu(:,:,:,1:3)+uu(:,:,:,4:6)
  sumn(1)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2
        END DO
     END DO
  END DO
  sumn(1)=sumn(1)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)/2.0_pr/KErand
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3)
        END DO
     END DO
  END DO
 
  tempp(:)=0.0_pr
  sumn(:)=0.0_pr
  mymis(:)=miin
  mymis(1)=miin
  mymis(2)=-miin
  mymis(3)=0.0
  iterdiff=10.0_pr
  mydel=1.0e-8_pr
  myiter=1
  curtau=0.1_pr
 DO WHILE (iterdiff>1.0e-13_pr .OR. myiter<0)
 
 DO bigi=1,4
   sumn(1:3)=mymis(1:3)
   if (bigi.eq.1) sumn(1)=sumn(1)+(mydel) 
   if (bigi.eq.2) sumn(2)=sumn(2)+(mydel) 
   if (bigi.eq.3) sumn(3)=sumn(3)+(mydel) 
 

!************f(M) starts here for given sumn(1:3) resulting sumn(4:6)****************
  uu(:,:,:,4:6)=0.0_pr
  DO myindi=1,3
    DO myindj=1,myindi
       uu(:,:,:,5)=uu(:,:,:,myindi)*uu(:,:,:,myindj)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=-uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2/Tconst !g^
                   uu(2*i,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2/Tconst !g^
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
    END DO
  END DO 
  CALL ftort(uu(:,:,:,5))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,5)=uu(i,j,k,5)+sumn(1)*xx(i,1)+sumn(2)*xx(j,2)+sumn(3)*xx(k,3)  
        END DO
     END DO
  END DO
  uu(:,:,:,5)=EXP(-smw2*uu(:,:,:,5)) !mu

  DO myindi=1,3
     uu(:,:,:,6)=Rrat(:,:,:)/bigw !rhoY/W
     CALL rtoft(uu(:,:,:,6))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                const=uu(2*i-1,j,k,6)*kw(myindi,knum)
                uu(2*i-1,j,k,6)=-uu(2*i,j,k,6)*kw(myindi,knum)
                uu(2*i,j,k,6)=const
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,6))
       uu(:,:,:,6)=uu(:,:,:,6)*uu(:,:,:,5) !mu*Sl
       CALL rtoft(uu(:,:,:,6))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   const=uu(2*i-1,j,k,6)*kw(myindi,knum)/kmagE2 
                   uu(2*i-1,j,k,6)=-uu(2*i,j,k,6)*kw(myindi,knum)/kmagE2
                   uu(2*i,j,k,6)=const
                ELSE
                   uu(2*i-1,j,k,6)=0.0_pr
                   uu(2*i,j,k,6)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,6))
       uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,6) !S~
  END DO

  uu(:,:,:,6)=uu(:,:,:,4)*smw2/uu(:,:,:,5)       
  const=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
  uu(:,:,:,6)=smw2/uu(:,:,:,5)
  const2=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
  uu(:,:,:,4)=uu(:,:,:,5)/smw2/(uu(:,:,:,4)+(1.0_pr-const)/const2)
  DO myindi=1,3
     uu(:,:,:,6)=Rrat(:,:,:)/bigw !rhoY/W
     CALL rtoft(uu(:,:,:,6))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                const=uu(2*i-1,j,k,6)*kw(myindi,knum)
                uu(2*i-1,j,k,6)=-uu(2*i,j,k,6)*kw(myindi,knum)
                uu(2*i,j,k,6)=const
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,6)) !Si
     uu(:,:,:,6)=uu(:,:,:,6)*uu(:,:,:,4)
     sumn(3+myindi) = SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3) !NEW Mi
  END DO
!************f(M) ends here for given sumn(1:3) resulting sumn(4:6)**************** 

  IF (bigi.eq.1) tempp(1:7:3)=sumn(4:6)-sumn(1:3)
  IF (bigi.eq.2) tempp(2:8:3)=sumn(4:6)-sumn(1:3)
  IF (bigi.eq.3) tempp(3:9:3)=sumn(4:6)-sumn(1:3)
  IF (bigi.eq.4) THEN
     tempp(1:3)=(tempp(1:3)-sumn(4)+sumn(1))/(mydel)
     tempp(4:6)=(tempp(4:6)-sumn(5)+sumn(2))/(mydel)
     tempp(7:9)=(tempp(7:9)-sumn(6)+sumn(3))/(mydel)
     tempp(10:12)=-sumn(4:6)+sumn(1:3)
  END IF
 END DO
  const=tempp(4)/tempp(1)
  tempp(5:6)=const*tempp(2:3)-tempp(5:6)
  tempp(11)=const*tempp(10)-tempp(11)
  const=tempp(7)/tempp(1)
  tempp(8:9)=const*tempp(2:3)-tempp(8:9)
  tempp(12)=const*tempp(10)-tempp(12)
  const=tempp(8)/tempp(5)
  tempp(9)=const*tempp(6)-tempp(9)
  tempp(12)=const*tempp(11)-tempp(12)
  tempp(7)=tempp(12)/tempp(9)
  tempp(8)=(tempp(11)-tempp(7)*tempp(6))/tempp(5)
  tempp(9)=(tempp(10)-tempp(7)*tempp(3)-tempp(8)*tempp(2))/tempp(1)
  
  if (myiter.ne.1) curtau = curtau*SUM((delxn(1:3))*(delxn(1:3)-tempp(7:9)))/SUM((delxn(1:3)-tempp(7:9))*(delxn(1:3)-tempp(7:9)))
  delxn(1:3) = tempp(7:9)
  tempp(1:3)=tempp(7:9)*curtau+mymis(1:3)      !Mj(i+1)

  iterdiff=MAXVAL(abs(tempp(7:9)))
  mymis(1:3)=tempp(1:3)
  PRINT *, 'During iter ', myiter, ' max diff = ', iterdiff 
  PRINT *, 'Mi=', mymis(1:3)
  PRINT *, 'tau=',curtau
  myiter=myiter+1
 END DO
 PRINT *,'Mi=',mymis(1:3)
! stop

  sumn(1:3)=mymis(1:3)
  uu(:,:,:,4:6)=0.0_pr
  DO myindi=1,3
    DO myindj=1,myindi
       uu(:,:,:,5)=uu(:,:,:,myindi)*uu(:,:,:,myindj)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=-uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2/Tconst !g^
                   uu(2*i,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2/Tconst !g^
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
    END DO
  END DO 
  CALL ftort(uu(:,:,:,5))
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,5)=uu(i,j,k,5)+sumn(1)*xx(i,1)+sumn(2)*xx(j,2)+sumn(3)*xx(k,3)  
        END DO
     END DO
  END DO
  uu(:,:,:,5)=EXP(-smw2*uu(:,:,:,5)) !mu

  DO myindi=1,3
     uu(:,:,:,6)=Rrat(:,:,:)/bigw !rhoY/W
     CALL rtoft(uu(:,:,:,6))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                const=uu(2*i-1,j,k,6)*kw(myindi,knum)
                uu(2*i-1,j,k,6)=-uu(2*i,j,k,6)*kw(myindi,knum)
                uu(2*i,j,k,6)=const
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,6))
       uu(:,:,:,6)=uu(:,:,:,6)*uu(:,:,:,5) !mu*Sl
       CALL rtoft(uu(:,:,:,6))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   const=uu(2*i-1,j,k,6)*kw(myindi,knum)/kmagE2 
                   uu(2*i-1,j,k,6)=-uu(2*i,j,k,6)*kw(myindi,knum)/kmagE2
                   uu(2*i,j,k,6)=const
                ELSE
                   uu(2*i-1,j,k,6)=0.0_pr
                   uu(2*i,j,k,6)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,6))
       uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,6) !S~
  END DO

  uu(:,:,:,6)=uu(:,:,:,4)*smw2/uu(:,:,:,5) !S~*W2/mu      
  const=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
  uu(:,:,:,6)=smw2/uu(:,:,:,5) !W2/mu
  const2=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
  const=(1.0_pr-const)/const2   !C3

  uu(:,:,:,6)=smw2/uu(:,:,:,5)*(uu(:,:,:,4)+const) !rho


  END IF !done reading in file for iter == 1

  IF (  nxyz(1) > Nxyz_init(1)  .or. &
       nxyz(2) > Nxyz_init(2)  .or. &
       nxyz(3) > Nxyz_init(3) ) THEN

     !
     ! we have used all the input data we can so set iter to -1
     ! (which will cause the memory to be deallocated below)
     !
     iter = -1
  ELSE


     !
     ! Calculate the offsets to put the data into the u array
     !

     offset(1:3) = Nxyz_init(1:dim)/nxyz(1:dim)

     ! Save the field into the flat u array that will be used in the rest
     ! of the code

     !Assumes 3-D inital data field
     CALL get_indices_and_coordinates_by_types ( (/0,2**dim-1/), (/0,3**dim-1/), (/1,j_lev/), &
            j_lev, nloc, i_arr, indx_loc,deriv_lev_loc)
     DO k = 1, nloc
        u(i_arr(k),1) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,1)
        u(i_arr(k),2) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,2)
        u(i_arr(k),3) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,3)
        pdel(i_arr(k)) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,6)   
     END DO
  END IF
  PRINT *,' in read_init iter = ', iter

  IF( iter == -1 ) THEN
     DEALLOCATE(uu)
     DEALLOCATE(kw)
     PRINT *,'DEALLOCATE(uu,kw) in u and rhoY initialization'
  END IF


  END SUBROUTINE randspecUrhoY


  SUBROUTINE randspecUrho(Nxyz_init,Lxyz_init,KMAX,iter,u,nlocal,ieq,pdel,Rrat)

  IMPLICIT NONE
  INTEGER :: i, j, k, knum, num, m, myindi, myindj , curp, endp, bp, bpm, totpts, checkpts
  INTEGER, INTENT (IN), DIMENSION (3)  :: Nxyz_init
  REAL (pr), INTENT (IN), DIMENSION (3)  :: Lxyz_init 
  REAL (pr), INTENT (IN) :: KMAX
  REAL (pr), ALLOCATABLE, DIMENSION (:,:), SAVE :: kw
  REAL (pr), DIMENSION (7) :: sumn
  REAL (pr), DIMENSION (12) :: tempp
  REAL (pr) :: espec, bigw, smw2
  REAL (pr), DIMENSION (6) :: Cvals
  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:,:) :: uu
!  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:) :: ww
  REAL (pr), DIMENSION (nlocal,ieq), INTENT (INOUT) :: u 
  REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: pdel
  REAL (pr), DIMENSION (Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1), INTENT (IN) :: Rrat
  REAL (pr) ::   pi2, kmagE2, const, r, kmag, volconst, const2
  INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
  INTEGER, INTENT (IN) :: nlocal, ieq
  INTEGER, DIMENSION (3)   :: offset
  INTEGER :: nloc
  INTEGER, DIMENSION(nwlt) ::  i_arr,deriv_lev_loc
  INTEGER, DIMENSION(nwlt,1:dim) ::  indx_loc
  INTEGER, DIMENSION(1) :: SEED
  LOGICAL :: wetru
  pi=4.0_pr*atan(1.0_pr)
  pi2=pi*2.0_pr
  volconst=4.0_pr/3.0_pr*pi
  bigw=1.0_pr/(1.0_pr/MW_in(1)-1.0_pr/MW_in(2))
  smw2=MW_in(2)

  WRITE(*,'("SPECTRAL INITIALIZATION: velocity for rho-double-delta, iter= ",I5)'),iter
  IF( iter == 1 ) THEN

  IF(ALLOCATED(uu)) DEALLOCATE(uu)
  ALLOCATE(uu(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,6))

  IF(ALLOCATED(kw)) DEALLOCATE(kw)
  ALLOCATE(kw(3,Nxyz_init(1)+2))

     IF(  MOD(MOD(Nxyz_init(1),nxyz(1)),2) /= 0 .or. &
          MOD(MOD(Nxyz_init(2),nxyz(2)),2) /= 0 .or. &
          (dim == 3 .AND. MOD(MOD(Nxyz_init(3),nxyz(3)),2) /= 0 ))  THEN
        PRINT *,'Error in randspec(), mod(mod(Nxyz_init,nxyz)),2) /= 0 '
        PRINT *,' mod(mod(Nxyz_init,nxyz)) =', &
             MOD(MOD(Nxyz_init(1),nxyz(1)),2), &
             MOD(MOD(Nxyz_init(2),nxyz(2)),2), &
             MOD(MOD(Nxyz_init(3),nxyz(3)),2)
        PRINT *,' Exiting ... '
        stop
     END IF
 
  kw(1,:)=0.0_pr
  kw(2,:)=0.0_pr
  kw(3,:)=0.0_pr

  DO i=1,Nxyz_init(1)/2+1
     kw(1,2*i-1)=REAL(i-1,pr)!*pi2/Lxyz_init(1)
     kw(1,2*i)=kw(1,2*i-1)
  END DO
  DO j=1,Nxyz_init(2)/2
     kw(2,j)=REAL(j-1,pr)!*pi2/Lxyz_init(2)
     kw(2,j+Nxyz_init(2)/2+1)=(REAL(j,pr)-REAL(Nxyz_init(2),pr)/2.0_pr)!*pi2/Lxyz_init(2)
  END DO
  kw(2,Nxyz_init(2)/2+1)=REAL(Nxyz_init(2),pr)/2.0_pr!*pi2/Lxyz_init(2)
  IF (dim == 3) THEN
  DO k=1,Nxyz_init(3)/2
     kw(3,k)=REAL(k-1,pr)!*pi2/Lxyz_init(3)
     kw(3,k+Nxyz_init(3)/2+1)=(REAL(k,pr)-REAL(Nxyz_init(3),pr)/2.0_pr)!*pi2/Lxyz_init(3)
  END DO
  kw(3,Nxyz_init(3)/2+1)=REAL(Nxyz_init(3),pr)/2.0_pr!*pi2/Lxyz_init(3)
  END IF

  SEED(1) = rndsd2
  CALL RANDOM_SEED(PUT=SEED(1:1))

  endp=NINT(LOG(REAL(Nxyz_init(1),pr))/LOG(2.0_pr))
  totpts=0
  DO curp=1,endp-1
     checkpts=0
     bp =2**curp
     bpm=2**(curp-1)
     IF (curp.eq.1) bpm=-2
     DO k=1,Nxyz_init(3)+1
        DO j=1,Nxyz_init(2)+1
           DO i=1,Nxyz_init(1)+2
              wetru=(NINT(ABS(kw(1,i))).le.bp .AND. NINT(ABS(kw(2,j))).le.bp .AND. NINT(ABS(kw(3,k))).le.bp) .AND. &
                    (bpm.lt.NINT(ABS(kw(1,i))) .OR. bpm.lt.NINT(ABS(kw(2,j))) .OR. bpm.lt.NINT(ABS(kw(3,k))))
              IF (wetru) THEN
                 checkpts=checkpts+1                 
                 DO m=1,6
                    CALL RANDOM_NUMBER(const)
                    CALL RANDOM_NUMBER(const2)
                    uu(i,j,k,m)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
                 END DO
              END IF
           END DO 
        END DO
     END DO
     IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
     IF (curp.eq.1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim
     IF (curp.eq.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1) - (2**(curp)+2)**dim
     totpts=totpts+checkpts
  END DO
  WRITE(*,'("IN SPECTRAL INITIALIZATION: TOTAL POINTS INITIALIZED:",I12," TOTAL POINTS=",I12)') totpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1)

  CALL init_fft(Nxyz_init(1),Nxyz_init(2),Nxyz_init(3),Lxyz_init(1),Lxyz_init(2),Lxyz_init(3),oddball)

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (kmagE2<0.00000001_pr) THEN
              kmagE2=9999999999.0_pr
           END IF
           const=(kw(1,2*i-1)*uu(2*i-1,j,k,1)+kw(2,j)*uu(2*i-1,j,k,2)+kw(3,k)*uu(2*i-1,j,k,3))/kmagE2
           uu(2*i-1,j,k,4)=const*kw(1,2*i-1)
           uu(2*i-1,j,k,5)=const*kw(2,j)
           uu(2*i-1,j,k,6)=const*kw(3,k)
           const=(kw(1,2*i)*uu(2*i,j,k,1)+kw(2,j)*uu(2*i,j,k,2)+kw(3,k)*uu(2*i,j,k,3))/kmagE2
           uu(2*i,j,k,4)=const*kw(1,2*i)
           uu(2*i,j,k,5)=const*kw(2,j)
           uu(2*i,j,k,6)=const*kw(3,k)
           uu(2*i,j,k,1)=uu(2*i,j,k,1)-uu(2*i,j,k,4)
           uu(2*i,j,k,2)=uu(2*i,j,k,2)-uu(2*i,j,k,5)
           uu(2*i,j,k,3)=uu(2*i,j,k,3)-uu(2*i,j,k,6)
           uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)-uu(2*i-1,j,k,4)
           uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)-uu(2*i-1,j,k,5)
           uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)-uu(2*i-1,j,k,6)
        END DO
     END DO
  END DO

  CALL ftort(uu(:,:,:,1)) !dui/dxi=0
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4)) !dui/dxi not= 0 
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))

  sumn(:)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2
           sumn(2)=sumn(2)+uu(i,j,k,4)**2+uu(i,j,k,5)**2+uu(i,j,k,6)**2
        END DO
     END DO
  END DO
  sumn(:)=sumn(:)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3) !Average u = 1
           uu(i,j,k,4:6)=SQRT(1.0_pr/sumn(2))*uu(i,j,k,4:6)
        END DO
     END DO
  END DO

  CALL rtoft(uu(:,:,:,1))
  CALL rtoft(uu(:,:,:,2))
  CALL rtoft(uu(:,:,:,3))
  CALL rtoft(uu(:,:,:,4))
  CALL rtoft(uu(:,:,:,5))
  CALL rtoft(uu(:,:,:,6))

 DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1),pr)+1.0_pr)/2.0_pr),CEILING((REAL(Nxyz_init(2),pr))/2.0_pr),CEILING((REAL(Nxyz_init(3),pr))/2.0_pr))
    r=REAL(knum,pr)
    num=0
    DO m=1,7
       sumn(m)=0.0_pr
    END DO
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              num=num+1
              DO m=1,6
                 sumn(m)=sumn(m)+uu(2*i-1,j,k,m)**2+uu(2*i,j,k,m)**2
              END DO
           END IF
        END DO
     END DO
  END DO
  sumn(1:3)=sumn(1)+sumn(2)+sumn(3)
  sumn(4:6)=sumn(4)+sumn(5)+sumn(6)
  sumn(7)=REAL(num,pr)
  DO m=1,6
     IF (sumn(m)<0.0000001_pr) THEN
        sumn(m)=9999999999.0_pr
     END IF
  END DO

  DO m=1,6
     Cvals(m)=2.0_pr*sumn(7)/(volconst*((r+0.5_pr)**3-(r-0.5_pr)**3)*sumn(m))
  END DO 
  IF (knum==1) THEN
     DO m=1,6
        Cvals(m)=2.0_pr*sumn(7)/(volconst*((1.5_pr)**3)*sumn(m))
     END DO
  END IF
  IF (r>KMAX) THEN
     Cvals(:)=0.0_pr
  END IF
  espec=r**4/kpk**5*EXP(-2*(r/kpk)**2)

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              uu(2*i-1,j,k,1)=uu(2*i-1,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i,j,k,1)=uu(2*i,j,k,1)*SQRT(espec*Cvals(1))
              uu(2*i-1,j,k,2)=uu(2*i-1,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i,j,k,2)=uu(2*i,j,k,2)*SQRT(espec*Cvals(2))
              uu(2*i-1,j,k,3)=uu(2*i-1,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i,j,k,3)=uu(2*i,j,k,3)*SQRT(espec*Cvals(3))
              uu(2*i-1,j,k,4)=uu(2*i-1,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i,j,k,4)=uu(2*i,j,k,4)*SQRT(ERAT*espec*Cvals(4))
              uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i,j,k,5)=uu(2*i,j,k,5)*SQRT(ERAT*espec*Cvals(5))
              uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)*SQRT(ERAT*espec*Cvals(6))
              uu(2*i,j,k,6)=uu(2*i,j,k,6)*SQRT(ERAT*espec*Cvals(6))
           END IF
        END DO
     END DO
  END DO
 END DO

  CALL ftort(uu(:,:,:,1))
  CALL ftort(uu(:,:,:,2))
  CALL ftort(uu(:,:,:,3))
  CALL ftort(uu(:,:,:,4))
  CALL ftort(uu(:,:,:,5))
  CALL ftort(uu(:,:,:,6))

  uu(:,:,:,1:3)=uu(:,:,:,1:3)+uu(:,:,:,4:6)
  sumn(1)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           sumn(1)=sumn(1)+uu(i,j,k,1)**2+uu(i,j,k,2)**2+uu(i,j,k,3)**2
        END DO
     END DO
  END DO
  sumn(1)=sumn(1)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3),pr)/2.0_pr/KErand
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           uu(i,j,k,1:3)=SQRT(1.0_pr/sumn(1))*uu(i,j,k,1:3) !average u*u = 2*KE
        END DO
     END DO
  END DO
 
  tempp(:)=0.0_pr
  uu(:,:,:,4:6)=0.0_pr
  uu(:,:,:,4)=-LOG(Rrat(:,:,:))*bigw/smw2
  CALL rtoft(uu(:,:,:,4))
  uu(1,1,1,4) = 0.0_pr !Q^
  uu(2,1,1,4) = 0.0_pr !Q^
  DO myindi=1,3
    DO myindj=1,myindi
       uu(:,:,:,5)=uu(:,:,:,myindi)*uu(:,:,:,myindj)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=-uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2/Tconst*bigw !Uij^
                   uu(2*i,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2/Tconst*bigw !Uij^
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       IF (myindi==myindj) THEN
          uu(:,:,:,4)=uu(:,:,:,4)+uu(:,:,:,5) !U^+Q^ = g
       ELSE
          uu(:,:,:,4)=uu(:,:,:,4)+2.0_pr*uu(:,:,:,5) !U^+Q^ = g
       END IF
    END DO
  END DO 

  DO myindi=1,3
  uu(:,:,:,5)=uu(:,:,:,4) 
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                const=uu(2*i-1,j,k,5)*kw(myindi,knum)
                uu(2*i-1,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)
                uu(2*i,j,k,5)=const !(dg/dxi)^
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)*Rrat(:,:,:) !rho*dg/dxi
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
                IF (kmagE2 > 0.000000001_pr) THEN
                   const=-uu(2*i-1,j,k,5)*kw(myindi,knum)/kmagE2 !V^i = G^i
                   uu(2*i-1,j,k,5)=uu(2*i,j,k,5)*kw(myindi,knum)/kmagE2
                   uu(2*i,j,k,5)=const
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO 
       END DO
       uu(:,:,:,6)=uu(:,:,:,6)+uu(:,:,:,5) !V^ = G^
  END DO 

  DO myindi=1,3
  uu(:,:,:,5)=uu(:,:,:,6) 
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                const=uu(2*i-1,j,k,5)*kw(myindi,knum)
                uu(2*i-1,j,k,5)=-uu(2*i,j,k,5)*kw(myindi,knum)
                uu(2*i,j,k,5)=const
             END DO
          END DO 
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)/Rrat(:,:,:)
       tempp(9+myindi)=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)  !Aj

       PRINT *, 'j= ', myindi, 'Aj= ', tempp(9+myindi)
  END DO 


  DO myindi=1,3
    DO myindj=1,myindi
       uu(:,:,:,5)=Rrat(:,:,:)
       CALL rtoft(uu(:,:,:,5))
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                IF (myindj==1) THEN
                   num=2*i-1
                ELSE IF (myindj==2) THEN
                   num=j
                ELSE
                   num=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2

                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i-1,j,k,5)=uu(2*i-1,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2 !Nij^
                   uu(2*i,j,k,5)=uu(2*i,j,k,5)*kw(myindi,knum)*kw(myindj,num)/kmagE2
                ELSE
                   uu(2*i-1,j,k,5)=0.0_pr
                   uu(2*i,j,k,5)=0.0_pr
                END IF
             END DO
          END DO
       END DO
       CALL ftort(uu(:,:,:,5))
       uu(:,:,:,5)=uu(:,:,:,5)/Rrat(:,:,:)
       tempp((myindi-1)*3+myindj)=SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3) !Bij

       PRINT *, 'i=',myindi,'j=',myindj,'Bij=',SUM(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),5))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)

    END DO
  END DO
  tempp(2)=tempp(4) !B21=B12
  tempp(3)=tempp(7) !B31=B13
  tempp(6)=tempp(8) !B32=B23
  tempp(10:12)=-tempp(10:12) !-(Aj)
  tempp(1)=tempp(1)-1.0_pr !B11-1
  tempp(5)=tempp(5)-1.0_pr !B22-1
  tempp(9)=tempp(9)-1.0_pr !B33-1


  const=tempp(4)/tempp(1)
  tempp(5:6)=const*tempp(2:3)-tempp(5:6)
  tempp(11)=const*tempp(10)-tempp(11)
  const=tempp(7)/tempp(1)
  tempp(8:9)=const*tempp(2:3)-tempp(8:9)
  tempp(12)=const*tempp(10)-tempp(12)
  const=tempp(8)/tempp(5)
  tempp(9)=const*tempp(6)-tempp(9)
  tempp(12)=const*tempp(11)-tempp(12)
  tempp(7)=tempp(12)/tempp(9)
  tempp(8)=(tempp(11)-tempp(7)*tempp(6))/tempp(5)
  tempp(9)=(tempp(10)-tempp(7)*tempp(3)-tempp(8)*tempp(2))/tempp(1)
  tempp(1:3)=tempp(7:9)      !Xi

PRINT *, 'Xi =   ',tempp(1:3)

  
  uu(:,:,:,5)=Rrat(:,:,:)
  CALL rtoft(uu(:,:,:,5))
  DO myindi=1,3
       DO k=1,Nxyz_init(3)
          DO j=1,Nxyz_init(2)
             DO i=1,Nxyz_init(1)/2+1
                IF (myindi==1) THEN
                   knum=2*i-1
                ELSE IF (myindi==2) THEN
                   knum=j
                ELSE
                   knum=k
                END IF
                kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2

                IF (kmagE2 > 0.000000001_pr) THEN
                   uu(2*i,j,k,6)=uu(2*i,j,k,6)-uu(2*i-1,j,k,5)*kw(myindi,knum)/kmagE2*tempp(myindi)     !V^ + Ni^ * Xi  Imag
                   uu(2*i-1,j,k,6)=uu(2*i-1,j,k,6)+uu(2*i,j,k,5)*kw(myindi,knum)/kmagE2*tempp(myindi)     !V^ + Ni^ * Xi  Real
                ELSE
                   uu(2*i,j,k,6)=0.0_pr
                   uu(2*i-1,j,k,6)=0.0_pr 
                END IF
             END DO
          END DO
       END DO
  END DO

  CALL ftort(uu(:,:,:,6))    !V - Ni*Xi = [rhoY]'

  PRINT *, 'MAX[abs(V-Ni*Xi)] = MAX[(rhoY)'']',  MAXVAL(ABS(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),6)))
  PRINT *, '<rhoY> = ', bigw*(1.0_pr-rhobar/smw2)
  uu(:,:,:,6) = uu(:,:,:,6)+bigw*(1.0_pr-rhobar/smw2) 

  END IF !done reading in file for iter == 1

  IF (  nxyz(1) > Nxyz_init(1)  .or. &
       nxyz(2) > Nxyz_init(2)  .or. &
       nxyz(3) > Nxyz_init(3) ) THEN

     !
     ! we have used all the input data we can so set iter to -1
     ! (which will cause the memory to be deallocated below)
     !
     iter = -1
  ELSE


     !
     ! Calculate the offsets to put the data into the u array
     !

     offset(1:3) = Nxyz_init(1:dim)/nxyz(1:dim)

     ! Save the field into the flat u array that will be used in the rest
     ! of the code

     !Assumes 3-D inital data field
     CALL get_indices_and_coordinates_by_types ( (/0,2**dim-1/), (/0,3**dim-1/), (/1,j_lev/), &
            j_lev, nloc, i_arr, indx_loc,deriv_lev_loc)
     DO k = 1, nloc
        u(i_arr(k),1) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,1)
        u(i_arr(k),2) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,2)
        u(i_arr(k),3) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,3)
        pdel(i_arr(k)) = uu(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,6)   
     END DO
  END IF
  PRINT *,' in read_init iter = ', iter
  IF( iter == -1 ) THEN
     DEALLOCATE(uu)
     DEALLOCATE(kw)
     PRINT *,'DEALLOCATE(uu,kw) in u and rho initialization'
  END IF

  END SUBROUTINE randspecUrho


  SUBROUTINE randspecf(Nxyz_init,Lxyz_init,KMAX,iter,u,nlocal,Nseq,alph,mpow,endDiffT,tsteps,mindelt,uu)

  IMPLICIT NONE
  INTEGER :: i, j, k, knum, num, m, curp, endp, bp, bpm, totpts, checkpts
  INTEGER, INTENT (IN), DIMENSION (3)  :: Nxyz_init
  REAL (pr), INTENT (IN), DIMENSION (3)  :: Lxyz_init 
  REAL (pr), INTENT (IN)  :: endDiffT, mindelt
  REAL (pr), INTENT (IN) :: KMAX, alph,mpow
  REAL (pr), ALLOCATABLE,DIMENSION (:,:), SAVE :: kw
  REAL (pr), DIMENSION (7) :: sumn
  REAL (pr) :: espec 
  REAL (pr), DIMENSION (6) :: Cvals
  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:,:) :: uunp
  REAL (pr), DIMENSION(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,Nseq), INTENT (INOUT) :: uu 
  REAL (pr), DIMENSION (nlocal,Nseq), INTENT (INOUT) :: u 
  REAL (pr) ::   pi2, kmagE2, const, r, kmag, volconst, const2, delt, curt, maxdiff
  INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
  INTEGER, INTENT (IN) :: nlocal, Nseq, tsteps
  REAL (pr), DIMENSION (3) :: dell
  INTEGER, DIMENSION (3) :: offset
  INTEGER :: nloc, titer
  INTEGER, DIMENSION(nwlt) ::  i_arr,deriv_lev_loc
  INTEGER, DIMENSION(nwlt,1:dim) ::  indx_loc
  INTEGER, DIMENSION(1) :: SEED
  LOGICAL :: wetru
  pi=4.0_pr*atan(1.0_pr)
  pi2=pi*2.0_pr
  volconst=4.0_pr/3.0_pr*pi

  WRITE(*,'("SPECTRAL INITIALIZATION: double-delta-pdf, iter= ",I5)'),iter
  IF( iter == 1 ) THEN

  IF(ALLOCATED(uunp)) DEALLOCATE(uunp)
  ALLOCATE(uunp(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,Nseq))
  IF(ALLOCATED(kw)) DEALLOCATE(kw)
  ALLOCATE(kw(3,Nxyz_init(1)+2))
 
     IF(  MOD(MOD(Nxyz_init(1),nxyz(1)),2) /= 0 .or. &
          MOD(MOD(Nxyz_init(2),nxyz(2)),2) /= 0 .or. &
          (dim == 3 .AND. MOD(MOD(Nxyz_init(3),nxyz(3)),2) /= 0 ))  THEN
        PRINT *,'Error in randspec(), mod(mod(Nxyz_init,nxyz)),2) /= 0 '
        PRINT *,' mod(mod(Nxyz_init,nxyz)) =', &
             MOD(MOD(Nxyz_init(1),nxyz(1)),2), &
             MOD(MOD(Nxyz_init(2),nxyz(2)),2), &
             MOD(MOD(Nxyz_init(3),nxyz(3)),2)
        PRINT *,' Exiting ... '
        stop
     END IF
 
  kw(1,:)=0.0_pr
  kw(2,:)=0.0_pr
  kw(3,:)=0.0_pr

  DO i=1,Nxyz_init(1)/2+1
     kw(1,2*i-1)=REAL(i-1,pr)!*pi2/Lxyz_init(1)
     kw(1,2*i)=kw(1,2*i-1)
  END DO
  DO j=1,Nxyz_init(2)/2
     kw(2,j)=REAL(j-1,pr)!*pi2/Lxyz_init(2)
     kw(2,j+Nxyz_init(2)/2+1)=(REAL(j,pr)-REAL(Nxyz_init(2),pr)/2.0_pr)!*pi2/Lxyz_init(2)
  END DO
  kw(2,Nxyz_init(2)/2+1)=REAL(Nxyz_init(2),pr)/2.0_pr!*pi2/Lxyz_init(2)
  IF (dim == 3) THEN
  DO k=1,Nxyz_init(3)/2
     kw(3,k)=REAL(k-1,pr)!*pi2/Lxyz_init(3)
     kw(3,k+Nxyz_init(3)/2+1)=(REAL(k,pr)-REAL(Nxyz_init(3),pr)/2.0_pr)!*pi2/Lxyz_init(3)
  END DO
  kw(3,Nxyz_init(3)/2+1)=REAL(Nxyz_init(3),pr)/2.0_pr!*pi2/Lxyz_init(3)
  END IF

  SEED(1) = rndsd1
  CALL RANDOM_SEED(PUT=SEED(1:1))

  endp=NINT(LOG(REAL(Nxyz_init(1),pr))/LOG(2.0_pr))
  totpts=0
  DO curp=1,endp-1
     checkpts=0
     bp =2**curp
     bpm=2**(curp-1)
     IF (curp.eq.1) bpm=-2
     DO k=1,Nxyz_init(3)+1
        DO j=1,Nxyz_init(2)+1
           DO i=1,Nxyz_init(1)+2
              wetru=(NINT(ABS(kw(1,i))).le.bp .AND. NINT(ABS(kw(2,j))).le.bp .AND. NINT(ABS(kw(3,k))).le.bp) .AND. &
                    (bpm.lt.NINT(ABS(kw(1,i))) .OR. bpm.lt.NINT(ABS(kw(2,j))) .OR. bpm.lt.NINT(ABS(kw(3,k))))
              IF (wetru) THEN
                 checkpts=checkpts+1                 
                 DO m=1,Nseq
                    CALL RANDOM_NUMBER(const)
                    CALL RANDOM_NUMBER(const2)
                    uu(i,j,k,m)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
                 END DO
              END IF
           END DO 
        END DO
     END DO
     IF (curp.ne.1 .AND. curp.ne.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim - (2**(curp)+2)**dim
     IF (curp.eq.1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts, (2**(curp+1)+2)**dim
     IF (curp.eq.endp-1) WRITE(*,'("IN SPECTRAL INITIALIZATION: p=",I5," init points=",I12," points=",I12)') curp, checkpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1) - (2**(curp)+2)**dim
     totpts=totpts+checkpts
  END DO
  WRITE(*,'("IN SPECTRAL INITIALIZATION: TOTAL POINTS INITIALIZED:",I12," TOTAL POINTS=",I12)') totpts,(Nxyz_init(1)+2)*(Nxyz_init(2)+1)*(Nxyz_init(3)+1)

  CALL init_fft(Nxyz_init(1),Nxyz_init(2),Nxyz_init(3),Lxyz_init(1),Lxyz_init(2),Lxyz_init(3),oddball)
  DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1),pr)+1.0_pr)/2.0_pr),CEILING((REAL(Nxyz_init(2),pr))/2.0_pr),CEILING((REAL(Nxyz_init(3),pr))/2.0_pr))
    r=REAL(knum,pr)
    num=0
    DO m=1,Nseq
       sumn(m)=0.0_pr
    END DO
  espec=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              num=num+1
              DO m=1,Nseq
                 sumn(m)=sumn(m)+uu(2*i-1,j,k,m)**2+uu(2*i,j,k,m)**2
              END DO
           END IF
        END DO
     END DO
  END DO
  DO m=1,Nseq
     IF (sumn(m)<0.0000001_pr) THEN
        sumn(m)=999999999999.0_pr
     END IF
  END DO
  DO m=1,Nseq
     Cvals(m)=2.0_pr*REAL(num,pr)/(volconst*((r+0.5_pr)**3-(r-0.5_pr)**3)*sumn(m))
  END DO 
  IF (knum==1) THEN
     DO m=1,Nseq
        Cvals(m)=2.0_pr*REAL(num,pr)/(volconst*((1.5_pr)**3)*sumn(m))
     END DO
  END IF
  IF (r>=klo .AND. r<=khi) THEN
     espec=1.0_pr
  ELSE
     espec=0.0_pr
  END IF

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           DO m=1,Nseq
           kmag=SQRT(kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2)
           IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
              uu(2*i-1,j,k,m)=uu(2*i-1,j,k,m)*SQRT(espec*Cvals(m))
              uu(2*i,j,k,m)=uu(2*i,j,k,m)*SQRT(espec*Cvals(m))
           END IF
           END DO
        END DO
     END DO
  END DO
  END DO

  DO m=1,Nseq
  CALL ftort(uu(:,:,:,m))
  END DO 

  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           DO m=1,Nseq
           IF (uu(i,j,k,m)>0.0_pr) THEN
             uu(i,j,k,m)=1.0_pr
           ELSE
             uu(i,j,k,m)=0.0_pr
           END IF
           END DO
        END DO
     END DO
  END DO

  DO m=1,Nseq
  CALL rtoft(uu(:,:,:,m))
  END DO
 
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)/2+1
           DO m=1,Nseq
           kmagE2=kw(1,2*i-1)**2+kw(2,j)**2+kw(3,k)**2
           IF (SQRT(kmagE2)>KMAX) THEN
              uu(2*i-1,j,k,m)=uu(2*i-1,j,k,m)*(KMAX/SQRT(kmagE2))**mpow!0.0_pr
              uu(2*i,j,k,m)=uu(2*i,j,k,m)*(KMAX/SQRT(kmagE2))**mpow!0.0_pr
           END IF
           uu(2*i-1,j,k,m)=EXP(-alph*kmagE2)*uu(2*i-1,j,k,m)
           uu(2*i,j,k,m)=EXP(-alph*kmagE2)*uu(2*i,j,k,m)
           END DO
        END DO
     END DO
  END DO
  DO m=1,Nseq
  CALL ftort(uu(:,:,:,m))
  END DO

  uu(:,:,:,:)=uu(:,:,:,:)*(1.0_pr-2.0_pr*peakchange)+peakchange

  dell(:)=Lxyz_init(:)/REAL(Nxyz_init(:),pr)
  delt=MIN(MAX(dell(1),dell(2),dell(3))**2/6.0_pr,mindelt)
  curt = 0.0_pr
  titer = 0
  maxdiff = 10.0_pr
  DO WHILE (curt<endDiffT .AND. titer<tsteps .AND. maxdiff>DIFFthresh)
  uunp(:,:,:,:)=0.0_pr
  DO k=1,Nxyz_init(3)
     DO j=1,Nxyz_init(2)
        DO i=1,Nxyz_init(1)
           DO m=1,Nseq
             IF (i==1) THEN
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(Nxyz_init(1),j,k,m)+uu(i+1,j,k,m)-2.0_pr*uu(i,j,k,m))/dell(1)**2
             ELSE IF (i==Nxyz_init(1)) THEN
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i-1,j,k,m)+uu(1,j,k,m)-2.0_pr*uu(i,j,k,m))/dell(1)**2
             ELSE
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i-1,j,k,m)+uu(i+1,j,k,m)-2.0_pr*uu(i,j,k,m))/dell(1)**2
             END IF
             IF (j==1) THEN
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i,Nxyz_init(2),k,m)+uu(i,j+1,k,m)-2.0_pr*uu(i,j,k,m))/dell(2)**2
             ELSE IF (j==Nxyz_init(2)) THEN
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i,j-1,k,m)+uu(i,1,k,m)-2.0_pr*uu(i,j,k,m))/dell(2)**2
             ELSE
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i,j-1,k,m)+uu(i,j+1,k,m)-2.0_pr*uu(i,j,k,m))/dell(2)**2
             END IF
             IF (k==1) THEN
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i,j,Nxyz_init(3),m)+uu(i,j,k+1,m)-2.0_pr*uu(i,j,k,m))/dell(3)**2
             ELSE IF (k==Nxyz_init(3)) THEN
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i,j,k-1,m)+uu(i,j,1,m)-2.0_pr*uu(i,j,k,m))/dell(3)**2
             ELSE
               uunp(i,j,k,m)=uunp(i,j,k,m)+(uu(i,j,k-1,m)+uu(i,j,k+1,m)-2.0_pr*uu(i,j,k,m))/dell(3)**2
             END IF
           END DO
        END DO
     END DO
  END DO
  uu(:,:,:,:)=uu(:,:,:,:)+uunp(:,:,:,:)*delt
  curt=curt+delt
  titer = titer + 1
  maxdiff = MAX(peakchange-MINVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),:)),MAXVAL(uu(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),:))-1.0_pr+peakchange)/(1.0_pr-2.0_pr*peakchange)

END DO


   WRITE(*, '("Scalar diffusion iterations:",E12.5 , " Maximum offset from peak:",E12.5)' ) titer,maxdiff    
   WRITE(*, '("DIFFthresh=", E12.5, " peakchange=",E12.5)') DIFFthresh,peakchange

   uunp(:,:,:,:)=uu(:,:,:,:)

  END IF !done reading in file for iter == 1

   uu(:,:,:,:)=uunp(:,:,:,:)

  IF (  nxyz(1) > Nxyz_init(1)  .or. &
       nxyz(2) > Nxyz_init(2)  .or. &
       nxyz(3) > Nxyz_init(3) ) THEN

     !
     ! we have used all the input data we can so set iter to -1
     ! (which will cause the memory to be deallocated below)
     !
     iter = -1
  ELSE


     !
     ! Calculate the offsets to put the data into the u array
     !

     offset(1:3) = Nxyz_init(1:3)/nxyz(1:3)
     ! Save the field into the flat u array that will be used in the rest
     ! of the code

     !Assumes 3-D inital data field

     CALL get_indices_and_coordinates_by_types ( (/0,2**dim-1/), (/0,3**dim-1/), (/1,j_lev/), &
            j_lev, nloc, i_arr, indx_loc,deriv_lev_loc)

     DO k = 1, nloc
       DO m=1,Nseq
        u(i_arr(k),m) = uunp(offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1,m)
       END DO
     END DO
  END IF
  PRINT *,' in read_init iter = ', iter
  IF( iter == -1 ) THEN
     IF(ALLOCATED(uunp)) DEALLOCATE(uunp)
     IF(ALLOCATED(kw)) DEALLOCATE(kw)
     PRINT *,'DEALLOCATE(uunp,kw) in f initialization'
  END IF

  END SUBROUTINE randspecf

  SUBROUTINE myderv(myu,mykw,myindk,myNxyz,mydu,hatin,hatout)

  IMPLICIT NONE
  INTEGER :: i, j, k, knum
  INTEGER, INTENT (IN)  :: myindk, myNxyz(:), hatin, hatout
  REAL (pr), INTENT(IN) :: mykw(:,:)
  REAL (pr), INTENT(INOUT) :: myu(:,:,:)
  REAL (pr), INTENT(OUT) :: mydu(1:myNxyz(1)+2,1:myNxyz(2)+1,1:myNxyz(3)+1)
  REAL (pr) :: const
 
  IF (hatin.eq.0)  CALL rtoft(myu)
     DO k=1,myNxyz(3)
        DO j=1,myNxyz(2)
           DO i=1,myNxyz(1)/2+1
              IF (myindk==1) THEN
                 knum=2*i-1
              ELSE IF (myindk==2) THEN
                 knum=j
              ELSE
                 knum=k
              END IF
              mydu(2*i-1,j,k)=-myu(2*i,j,k  )*mykw(myindk,knum) 
              mydu(2*i,j,k  )= myu(2*i-1,j,k)*mykw(myindk,knum)
           END DO
        END DO 
     END DO
  IF (hatin.eq.0)  CALL ftort(myu)
  IF (hatout.eq.0) CALL ftort(mydu) 

  END SUBROUTINE myderv

END MODULE random_spectra_init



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
  USE random_spectra_init
  !
  ! case specific variables
  !

CONTAINS

  !
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exeact solution exists to compare to during the run.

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
    INTEGER :: i, l
    CHARACTER(LEN=8) :: specnum
    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE: Turbulent mixing '
    PRINT *, '*****************************************************'

    n_integrated = dim + 1 + Nspec 
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0.0_pr
    !n_var_exact = dim + 2

    n_var_pressure  = n_var_time_levels + 1 !pressure

!***********Variable orders, ensure 1:dim+1+Nspec are density, velocity(dim), energy, species(Nspec-1)**************
    IF (ALLOCATED(nvel)) DEALLOCATE(nvel)
    IF (ALLOCATED(nspc)) DEALLOCATE(nspc)

    ALLOCATE(nvel(dim),nspc(Nspec-1))

    nden = 1
    DO i=1,dim 
       nvel(i) = i+1
    END DO
    neng = dim+2
    DO i=1,Nspec-1
       nspc(i) = dim+2+i
    END DO
    nprs = dim+2+Nspec

!    nden = dim+Nspec+1
!    DO i=1,dim 
!       nvel(i) = i
!    END DO
!    neng = dim+Nspec
!    DO i=1,Nspec-1
!       nspc(i) = dim+i
!    END DO
!    nprs = dim+2+Nspec
!******************************************************************************************************************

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
    WRITE (u_variable_names(nden), u_variable_names_fmt) 'Density_rho  '
    WRITE (u_variable_names(nvel(1)), u_variable_names_fmt) 'X-Momentum  '
    WRITE (u_variable_names(nvel(2)), u_variable_names_fmt) 'Y-Momentum  '
    IF (dim.eq.3) WRITE (u_variable_names(nvel(3)), u_variable_names_fmt) 'Z-Momentum  '
    WRITE (u_variable_names(neng), u_variable_names_fmt) 'E_Total  '
    DO l=1,Nspec-1      
       WRITE (specnum,'(I8)') l          
       WRITE (u_variable_names(nspc(l)), u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
    END DO
    WRITE (u_variable_names(nprs), u_variable_names_fmt) 'Pressure  '
    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated+1,0)     = .TRUE. !--Initially adapted variables at first time level
    n_var_adapt(neng,0)                = .FALSE. !no adaptation on energy
    n_var_adapt(1:n_integrated+1,1)     = .TRUE. !--After first time step adapt on 
    n_var_adapt(neng,1)                = .FALSE. !no adaptation on energy

    !n_var_adapt(2:dim+1,0)                = .FALSE. !no adaptation on velocity
    !n_var_adapt(2:dim+1,1)                = .FALSE. !no adaptation on velocity

    !n_var_adapt(1,0)                = .FALSE. !no adaptation on density
    !n_var_adapt(1,1)                = .FALSE. !no adaptation on density

    !n_var_adapt(dim+3,0)                = .FALSE. !no adaptation on scalar
    !n_var_adapt(dim+3,1)                = .FALSE. !no adaptation on scalar

    !n_var_adapt(dim+4,0)                = .FALSE. !no adaptation on pressure
    !n_var_adapt(dim+4,1)                = .FALSE. !no adaptation on pressure


    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_var,0) = .TRUE.  

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize
   ! n_var_exact_soln(1:dim+2,0:1) = .TRUE.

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
!!$    scaleCoeff(5) = 0.1_pr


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

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER :: i, l, m, tsteps, jiter !TEST

! 
! User defined variables
!
    REAL (pr) :: cp, R,gamm0, useme
    INTEGER, DIMENSION (3) :: Nxyz_init
    REAL (pr), DIMENSION (3) :: Lxyz_init
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: myiter, bigi
    REAL (pr) :: KMAX, alph, mpow, endDiffT, mindelt
    REAL (pr), SAVE :: Rbar
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:,:) :: uuY

 IF (IC_restart ) THEN !in the case of restart
    !if restarts - DO NOTHING
 ELSE IF (IC_from_file) THEN  ! Initial conditions read from data file 
    !
    ! Modify appropriate values
    ! 
 ELSE !initialization from random field
  Nxyz_init(1)=mxyz(1)*2**(j_IC-1)
  Nxyz_init(2)=mxyz(2)*2**(j_IC-1)
  Nxyz_init(3)=mxyz(3)*2**(j_IC-1)
  Lxyz_init(1)=xyzlimits(2,1)-xyzlimits(1,1)
  Lxyz_init(2)=xyzlimits(2,2)-xyzlimits(1,2)
  Lxyz_init(3)=xyzlimits(2,3)-xyzlimits(1,3)
  jiter = iter

  IF (ALLOCATED(uuY)) DEALLOCATE(uuY)
  ALLOCATE(uuY(Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1,Nspec))

  IF (myFILT) THEN 
     KMAX=9999999999999.0_pr!3.0_pr*(Nxyz_init(1)/8.0_pr)*SQRT(3.0_pr)!(Nxyz_init(1)/4.0_pr)*SQRT(3.0_pr)
     mpow = 0.0_pr!6.0_pr
     alph = alphcoef*4.0_pr/dim/(Nxyz_init(1))**2
     endDiffT = 0.0_pr 
     tsteps = 0  
     mindelt = 999999999.0_pr
  ELSE
     KMAX=(Nxyz_init(1)/4.0_pr)!*SQRT(3.0_pr)
     mpow = 6.0_pr
     alph = 0.0_pr
     endDiffT = 9999999999.0_pr
     tsteps = 9999999 
     mindelt = 0.001_pr
  END IF
  IF (initmeth.eq.1) THEN
     CALL randspecf(Nxyz_init,Lxyz_init,KMAX,jiter,u(:,nspc(1)),nlocal,Nspec-1,alph,mpow,endDiffT,tsteps,mindelt,uuY(:,:,:,2:Nspec))
     IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)   &
                      =uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),2)*(1.0/MW_in(1)-1.0_pr/MW_in(2))+1.0_pr/MW_in(2) !R
  ELSEIF (initmeth.eq.2) THEN
     CALL randspecf(Nxyz_init,Lxyz_init,KMAX,jiter,u(:,nden),nlocal,Nspec-1,alph,mpow,endDiffT,tsteps,mindelt,uuY(:,:,:,2:Nspec))
     IF (jiter.gt.0 .OR. j_lev.le.J_IC) u(:,nden)=u(:,nden)*(MW_in(1)-MW_in(2))+MW_in(2)
     IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)=uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),2)*(MW_in(1)-MW_in(2))+MW_in(2)
  ELSEIF (initmeth.eq.3) THEN
     CALL randspecf(Nxyz_init,Lxyz_init,KMAX,jiter,u(:,nspc(1)),nlocal,Nspec-1,alph,mpow,endDiffT,tsteps,mindelt,uuY(:,:,:,2:Nspec))
     IF (jiter.gt.0 .OR. j_lev.le.J_IC) u(:,nspc(1))=u(:,nspc(1))*MW_in(1)
     IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)=uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),2)*MW_in(1)
  ELSEIF (initmeth.eq.4) THEN
     CALL randspecf(Nxyz_init,Lxyz_init,KMAX,jiter,u(:,nspc(1)),nlocal,Nspec-1,alph,mpow,endDiffT,tsteps,mindelt,uuY(:,:,:,2:Nspec))
     IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)   &
                      =1.0_pr/(MW_in(2)-uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),2)*(MW_in(2)-MW_in(1))) !R
  ELSEIF (initmeth.eq.5) THEN
     CALL randspecf(Nxyz_init,Lxyz_init,KMAX,jiter,u(:,nspc(1)),nlocal,Nspec-1,alph,mpow,endDiffT,tsteps,mindelt,uuY(:,:,:,2:Nspec))
     IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)   &
                      =1.0_pr/(MW_in(2)-uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),2)*(MW_in(2)-MW_in(1))) !R
     IF (jiter.eq.1) Rbar=SUM(1.0_pr/uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1))/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)  !<1/R>
     IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)=rhobar/uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1)/Rbar  !rho 
     IF (jiter.gt.0 .OR. j_lev.le.J_IC) u(:,nden)=rhobar/(1.0_pr/(MW_in(2)-u(:,nspc(1))*(MW_in(2)-MW_in(1))))/Rbar  !rho
     DO i=1,Nspec-1
        IF (jiter.eq.1) uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1+i)=1.0_pr/&
                         (1.0_pr-MW_in(2)/MW_in(1)*(1.0_pr-1.0_pr/uuY(1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3),1+i))) !Y
        IF (jiter.gt.0 .OR. j_lev.le.J_IC) u(:,nspc(i))=u(:,nden)/(1.0_pr-MW_in(2)/MW_in(1)*(1.0_pr-1.0_pr/u(:,nspc(i))))  !rhoY
     END DO 
  ELSE
     PRINT *,'ERROR with initialization method number: MUST BE 1, 2, 3, 4, or 5... EXITING...'
     STOP
  END IF

  IF (jiter==-1) THEN
     iter = -1
  END IF  

  gamm0=SUM(gamm(1:Nspec))/REAL(Nspec,pr)
  pbar=KE/Ma**2/gamm0*rhobar
  Tconst=pbar/rhobar/(SUM(1.0_pr/MW_in(1:Nspec))/REAL(Nspec,pr))

  PRINT *, 'pbar=', pbar
  PRINT *, 'Tbar=', Tconst

  KMAX = (Nxyz_init(1)/2.0_pr)
  myiter=1
  IF (ReEta .AND. iter.eq.1) myiter=ReEtaIters+1
     DO bigi=1,myiter
       IF (initmeth.eq.1) THEN
           CALL randspecUY(Nxyz_init,Lxyz_init,KMAX,iter,u(:,nvel(1):nvel(dim)),nlocal,dim,u(:,nden),uuY(:,:,:,1))
           IF (iter.gt.0 .OR. j_lev.le.J_IC) THEN
              DO i=1,Nspec-1  
                 u(:,nspc(i)) = u(:,nspc(i))*u(:,nden)
              END DO
           END IF
        ELSEIF (initmeth.eq.2) THEN
           CALL randspecUrho(Nxyz_init,Lxyz_init,KMAX,iter,u(:,nvel(1):nvel(dim)),nlocal,dim,u(:,nspc(1)),uuY(:,:,:,1))
        ELSEIF (initmeth.eq.3) THEN
           CALL randspecUrhoY(Nxyz_init,Lxyz_init,KMAX,iter,u(:,nvel(1):nvel(dim)),nlocal,dim,u(:,nden),uuY(:,:,:,1))
        ELSEIF (initmeth.eq.4) THEN
           CALL randspecUY(Nxyz_init,Lxyz_init,KMAX,iter,u(:,nvel(1):nvel(dim)),nlocal,dim,u(:,nden),uuY(:,:,:,1))
           IF (iter.gt.0 .OR. j_lev.le.J_IC) THEN
              DO i=1,Nspec-1  
                 u(:,nspc(i)) = u(:,nden)/(1.0_pr-MW_in(2)/MW_in(1)*(1.0_pr-1.0_pr/u(:,nspc(i))))
              END DO
           END IF
        ELSEIF (initmeth.eq.5) THEN
           CALL randspecUXcomp(Nxyz_init,Lxyz_init,KMAX,iter,u(:,nvel(1):nvel(dim)),nlocal,dim,u(:,nprs),uuY(:,:,:,1),uuY(:,:,:,2:Nspec))
        ELSE
           PRINT *,'ERROR with initialization method number: MUST BE 1, 2, 3, 4, or 5... EXITING...'
           STOP
        END IF

        IF (iter.gt.0 .OR. j_lev.le.J_IC) THEN
           DO i=1,dim
              u(:,nvel(i))=u(:,nvel(i))*u(:,nden)
           END DO
        END IF
  
        IF (bigi.lt.myiter .AND. iter.eq.1) mystart=.TRUE.
        IF (mystart) CALL user_stats(u,j_mn,1)
        IF (bigi.ne.myiter .AND. initmeth.eq.1) THEN  !must revert back to Y
           IF (iter.gt.0 .OR. j_lev.le.J_IC) THEN
              DO i=1,Nspec-1  
                 u(:,nspc(i)) = u(:,nspc(i))/u(:,nden)
              END DO
           END IF
        END IF
        IF (bigi.ne.myiter .AND. initmeth.eq.4) THEN  !must revert back to X
           IF (iter.gt.0 .OR. j_lev.le.J_IC) THEN
              DO i=1,Nspec-1  
                 u(:,nspc(i)) = 1.0_pr/(1.0_pr-MW_in(1)/MW_in(2)*(1.0_pr-u(:,nden)/u(:,nspc(i))))
              END DO
           END IF
        END IF
     END DO

     IF (ALLOCATED(uuY)) DEALLOCATE(uuY)
     IF (iter.gt.0 .OR. j_lev.le.J_IC) THEN
        DO i=1,nlocal
           cp=u(i,nspc(1))/u(i,nden)*(cp_in(1)-cp_in(2))+cp_in(2)
           R=u(i,nspc(1))/u(i,nden)*(1.0_pr/MW_in(1)-1.0_pr/MW_in(2))+1.0_pr/MW_in(2)
           IF (initmeth.ne.5) u(i,nprs) = u(i,nden)*R*Tconst  
           u(i,neng) = u(i,nprs)*(cp/R-1.0_pr)+0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)/u(i,nden)
           ! Save pressure at initial condition
        END DO
     END IF
  END IF

  WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal

  MAXeta=0.0_pr
  MINeta=9999999.0_pr
  !do i=1,7
  !   WRITE(*,'("MAXMIN values for variable ",I5,": ", E12.5,E12.5)') &
  !                     i, MAXVAL(u(:,i)), MINVAL(u(:,i)) 
  !end do
  !pause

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
    !BC for both 2D and 3D cases
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    !BC for both 2D and 3D cases
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs
    !BC for both 2D and 3D cases
  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u
    !no projection for compressible flow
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
    Laplace_rhs=0.0_pr 
  END FUNCTION Laplace_rhs

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: i, j, l, ie, shift, nstp
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (MAX(ne,dim+Nspec),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: kk, mu, cp, R, bD, curY
    REAL (pr), DIMENSION (ng) :: p!, kk, mu, cp, R

    DO l = 1,Nspec-1
       v(:,dim+1+l) = u_integrated(:,nspc(l))/u_integrated(:,nden)
    END DO
    DO nstp=1,ng
       curY=(1.0_pr-SUM(v(nstp,dim+2:dim+Nspec)))
       cp = curY*cp_in(Nspec)
       R = curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + v(nstp,dim+1+l)*cp_in(l)
          R = R + v(nstp,dim+1+l)/MW_in(l)
       END DO
       p(nstp) = (u_integrated(nstp,neng)-0.5_pr*SUM(u_integrated(nstp,nvel(1):nvel(dim))**2)/u_integrated(nstp,nden))/(cp/R-1.0_pr)! pressure
       v(nstp,dim+1) = p(nstp)/R/u_integrated(nstp,nden)!Temperature
    END DO
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,nden,j) = u_integrated(:,nvel(j)) ! rho*u_j
       DO i = 1, dim
          F(:,nvel(i),j) = u_integrated(:,nvel(i))*u_integrated(:,nvel(j))/u_integrated(:,nden) ! rho*u_i*u_j
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! rho*u_i^2+p
       F(:,neng,j) = ( u_integrated(:,neng) + p(:) )*u_integrated(:,nvel(j))/u_integrated(:,nden) ! (rho*e+p)*u_j
       DO l=1,Nspec-1
          F(:,nspc(l),j) = v(:,dim+1+l)*u_integrated(:,nvel(j)) ! rho*Y*u_j
       END DO  
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v(:,i) = u_integrated(:,nvel(i)) / u_integrated(:,nden) ! u_i
       END DO
       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO nstp=1,ng
          curY=(1.0_pr-SUM(v(nstp,dim+2:dim+Nspec)))
          mu=curY*mu_in(Nspec)
          kk=curY*kk_in(Nspec)
          bD=curY*bD_in(Nspec)
          DO l=1,Nspec-1
             mu=mu+v(nstp,dim+1+l)*mu_in(l)
             kk=kk+v(nstp,dim+1+l)*kk_in(l)
             bD=bD+v(nstp,dim+1+l)*bD_in(l)
          END DO
          DO j = 1, dim
             DO i = 1, dim
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*mu/Re*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )*v(nstp,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
             END DO
                             ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu/Re*p(nstp)*v(nstp,j) - kk/Re/Pra*du(dim+1,nstp,j)! mu(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - 1.0_pr/Re/Sc*u_integrated(nstp,nden)*cp_in(l)*v(nstp,dim+1)*bD*du(dim+1+l,nstp,j)
             END DO
                F(nstp,neng,j) =  F(nstp,neng,j) + &
                        1.0_pr/Re/Sc*u_integrated(nstp,nden)*cp_in(Nspec)*v(nstp,dim+1)*bD*SUM(du(dim+2:dim+Nspec,nstp,j))
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - 1.0_pr/Re/Sc*u_integrated(nstp,nden)*bD*du(dim+1+l,nstp,j)
             END DO
          END DO
       END DO
    END IF
    user_rhs = 0.0_pr
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         DO l=1,Nspec-1
            user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)-1.0_pr/Fr**2*v(:,dim+1+l)*u_integrated(:,nvel(j))*gr_in(l+Nspec*(j-1))
         END DO
         user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)- &
                     1.0_pr/Fr**2*(1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,nvel(j))*gr_in(Nspec+Nspec*(j-1))
      END DO
    END IF
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) 
                ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1
             user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))/Fr**2*u_integrated(:,nspc(l))
          END DO
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - &
                        gr_in(Nspec+Nspec*(j-1))/Fr**2*(u_integrated(:,nden)-SUM(u_integrated(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO

    !---------------- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

  END FUNCTION user_rhs

! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: i, j, l, ie, shift, nstp
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: F
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: v, v_prev ! velocity components + temperature
    REAL (pr) :: mu, R, kk, cp, bD, mu_prev, R_prev, kk_prev, cp_prev, bD_prev,curY,curY_prev
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: p, p_prev
    REAL (pr), DIMENSION (ng) :: scalar
    REAL (pr) :: delta = 1.0e-7_pr

   IF (Drhsdefault) THEN
     user_Drhs = ( user_rhs(u_prev + delta * u,scalar) - user_rhs(u_prev,scalar) ) / delta
   ELSE
    ALLOCATE(du(MAX(ne,dim+Nspec),ng,dim),d2u(MAX(ne,dim+Nspec),ng,dim))
    ALLOCATE(F(ng,n_integrated,dim))
    ALLOCATE(v(ng,dim+Nspec),v_prev(ng,dim+Nspec))
    ALLOCATE(p(ng),p_prev(ng))

    DO l=1,Nspec-1
       v_prev(:,dim+1+l) = u_prev(:,nspc(l))/u_prev(:,nden)
       v(:,dim+1+l) = u(:,nspc(l))/u_prev(:,nden) - u_prev(:,nspc(l))*u(:,nden)/u_prev(:,nden)**2
    END DO
    DO nstp=1,ng
       curY=SUM(v(nstp,dim+2:dim+Nspec))
       curY_prev=SUM(v_prev(nstp,dim+2:dim+Nspec))
       cp = -curY*cp_in(Nspec)
       cp_prev = (1.0_pr-curY_prev)*cp_in(Nspec)
       R_prev = (1.0_pr-curY_prev)/MW_in(Nspec) !gas constant
       R = -curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp=cp+v(nstp,dim+1+l)*cp_in(l)
          cp_prev=cp_prev+v_prev(nstp,dim+1+l)*cp_in(l)
          R_prev = R_prev + v_prev(nstp,dim+1+l)/MW_in(l) !gas constant
          R = R + v(nstp,dim+1+l)/MW_in(l)
       END DO
       p_prev(nstp) = (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)! pressure
       p(nstp) = (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2+&
              (u(nstp,neng)+0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden)**2*u(nstp,nden)-SUM(u_prev(nstp,nvel(1):nvel(dim))*u(nstp,nvel(1):nvel(dim)))/u_prev(nstp,nden))/&
              (cp_prev/R_prev-1.0_pr)
       v_prev(nstp,dim+1) = p_prev(nstp)/R_prev/u_prev(nstp,nden)!Temperature
       v(nstp,dim+1) = 1.0_pr/R_prev/u_prev(nstp,nden)*(p(nstp)-p_prev(nstp)*(R/R_prev+u(nstp,nden)/u_prev(nstp,nden)))!Temperature
    END DO
   !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,nden,j) = u(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = -u_prev(:,nvel(i))*u_prev(:,nvel(j))/u_prev(:,nden)**2*u(:,nden) +(u(:,nvel(i))*u_prev(:,nvel(j))+u_prev(:,nvel(i))*u(:,nvel(j)))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng,j) = ( u(:,neng) + p(:) )*u_prev(:,nvel(j))/u_prev(:,nden) & ! ((e+p)*u_j)'
                    + ( u_prev(:,neng) + p_prev(:) )*(u(:,nvel(j))/u_prev(:,nden)-u_prev(:,nvel(j))/u_prev(:,nden)**2*u(:,nden) )
       DO l=1,Nspec-1
          F(:,nspc(l),j) = v(:,dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u(:,nvel(j))
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v_prev(:,i) = u_prev(:,nvel(i)) / u_prev(:,nden) ! u_i
          v(:,i) = u(:,nvel(i)) / u_prev(:,nden) - u_prev(:,nvel(i)) / u_prev(:,nden)**2 * u(:,1) ! u'_i
       END DO
       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1, dim+Nspec) ! du'_i/dx_j & dT'/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du'_i/dx_i
       END DO

       DO nstp=1,ng
          curY_prev = (1.0_pr-SUM(v_prev(nstp,dim+2:dim+Nspec)))
          kk_prev = curY_prev*kk_in(Nspec) !conductivity
          mu_prev = curY_prev*mu_in(Nspec) !viscosity
          bD_prev = curY_prev*bD_in(Nspec) !diffusivity
          DO l=1,Nspec-1
             kk_prev = kk_prev + v_prev(nstp,dim+1+l)*kk_in(l) !conductivity
             mu_prev = mu_prev + v_prev(nstp,dim+1+l)*mu_in(l) !viscosity
             bD_prev = bD_prev + v_prev(nstp,dim+1+l)*bD_in(l) !diffusivity
          END DO
          DO j = 1, dim
             DO i = 1, dim
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu_prev/Re*(du(i,nstp,j)+du(j,nstp,i))!mu_prev(:)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re   
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr/Re*(mu_prev*p(nstp)) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - mu_prev/Re*(du(i,nstp,j)+du(j,nstp,i))*v_prev(nstp,i)!  
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr/Re*mu_prev*p(nstp)*v_prev(nstp,j) - kk_prev/Re/Pra*du(dim+1,nstp,j)!
             DO l=1,Nspec-1 
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev/Re/Sc*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*cp_in(l)*v_prev(nstp,dim+1)
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev/Re/Sc*u_prev(nstp,nden)*SUM(du(dim+2:dim+Nspec,nstp,j))*cp_in(Nspec)*v_prev(nstp,dim+1)
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - bd_prev/Re/Sc*u_prev(nstp,nden)*du(dim+1+l,nstp,j)
             END DO
          END DO
       END DO

       CALL c_diff_fast(v_prev, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1, dim+Nspec) ! du_i/dx_j & dT/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO nstp=1,ng
          curY=SUM(v(nstp,dim+2:dim+Nspec))
          curY_prev=SUM(v_prev(nstp,dim+2:dim+Nspec))
          kk =  -curY*kk_in(Nspec)  !conductivity
          mu_prev = (1.0_pr-curY_prev)*mu_in(Nspec) !viscosity
          mu =  -curY*mu_in(Nspec)
          bD_prev = (1.0_pr-curY_prev)*bD_in(Nspec) !diffusivity
          bD = -curY*bD_in(Nspec)
          DO l=1,Nspec-1
             kk = kk + v(nstp,dim+1+l)*kk_in(l)
             mu_prev = mu_prev + v_prev(nstp,dim+1+l)*mu_in(l) !viscosity
             mu = mu + v(nstp,dim+1+l)*mu_in(l)
             bD_prev = bD_prev + v_prev(nstp,dim+1+l)*bD_in(l) !diffusivity
             bD = bD + v(nstp,dim+1+l)*bD_in(l)
          END DO
          DO j = 1, dim
             DO i = 1, dim
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu'*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr/Re*mu*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - ( du(i,nstp,j)+du(j,nstp,i) )*(mu_prev*v(nstp,i)+mu*v_prev(nstp,i))/Re 
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr/Re*p(nstp)*(mu_prev*v(nstp,j)+mu*v_prev(nstp,j)) - kk/Re/Pra*du(dim+1,nstp,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - cp_in(l)/Re/Sc*du(dim+1+l,nstp,j)* &
                            (u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev)
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + cp_in(Nspec)/Re/Sc*SUM(du(dim+2:dim+Nspec,nstp,j))* &
                            (u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD)
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - du(dim+1+l,nstp,j)/Re/Sc*(u_prev(nstp,nden)*bD+u(nstp,nden)*bd_prev)
             END DO 
          END DO
       END DO
    END IF
   
   user_Drhs = 0.0_pr
   IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspec-1
            user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng)-gr_in(l+Nspec*(j-1))/Fr**2*(v_prev(:,dim+1+l)*u(:,nvel(j))+v(:,dim+1+l)*u_prev(:,nvel(j)))
         END DO
         user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng)-gr_in(Nspec+Nspec*(j-1))/Fr**2*  &
                        ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u(:,nvel(j))-SUM(v(:,dim+2:dim+Nspec),DIM=2)*u_prev(:,nvel(j)))
      END DO
   END IF
   DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+Nspec+1
          shift=(i-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1        
             user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))/Fr**2*u(:,nspc(l))
          END DO
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - gr_in(Nspec+Nspec*(j-1))/Fr**2*(u(:,nden)-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
    DEALLOCATE(du,d2u)
    DEALLOCATE(F)
    DEALLOCATE(v,v_prev)
    DEALLOCATE(p,p_prev)
   END IF
  END FUNCTION user_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: i, j, l, ll, ie, shift, nstp
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec-1,ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ng, Nspec-1) :: v_prev
    REAL (pr) :: mu_prev, R_prev, kk_prev, cp_prev, bD_prev, curY_prev

! Create u_prev from u_prev_timestep
    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO
    !
    ! Calculate Diagonal derivative term
    !
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    DO l=1,Nspec-1
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y1
    END DO
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,nden,j) = 0.0_pr ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = u_prev(:,nvel(j))/u_prev(:,nden)   !A
       END DO
       DO nstp=1,ng
          curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
          cp_prev = curY_prev*cp_in(Nspec) !specific heat
          R_prev  = curY_prev/MW_in(Nspec) !gas constant
          DO ll=1,Nspec-1
             cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) !specific heat
             R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) !gas constant
          END DO
          F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden)*(1.0_pr-R_prev/(cp_prev-R_prev)) 
                                       ! REPLACED...+ u_prev(nstp,j+1)/u_prev(nstp,1) - u_prev(nstp,j+1)/u_prev(nstp,1)/(cp_prev/R_prev-1.0_pr) 
                                       ! (rho*u_i^2)'+p', first term from convective when i=j    A*,B
          F(nstp,neng,j) = cp_prev/(cp_prev-R_prev)*u_prev(nstp,nvel(j))/u_prev(nstp,nden)   ! D,E
       END DO
       DO l=1,Nspec-1
          F(:,nspc(l),j) = u_prev(:,nvel(j))/u_prev(:,nden)   !H
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       CALL c_diff_fast(v_prev, du(1:Nspec-1,:,:), d2u(1:Nspec-1,:,:), j_lev, ng, meth, 10, Nspec-1, 1, Nspec-1) ! dY_l/dx_j
       DO j = 1, dim
          DO nstp=1,ng
             curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
             cp_prev = curY_prev*cp_in(Nspec) 
             bD_prev = curY_prev*bD_in(Nspec) !diffusivity
             R_prev  = curY_prev/MW_in(Nspec) !gas constant
             DO ll=1,Nspec-1
                cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) 
                bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll) !diffusivity
                R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) !diffusivity
             END DO
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev/Re/Sc*du(l,nstp,j)*(cp_in(l)/(cp_prev-R_prev))   !G
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev/Re/Sc*SUM(du(1:Nspec-1,nstp,j))*(cp_in(Nspec)/(cp_prev-R_prev))  !G
          END DO
       END DO
    END IF
    user_Drhs_diag = 0.0_pr
    DO j = 1, dim
        DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
          IF(NS .AND. NSdiag ) THEN
             IF(i >=nvel(1) .AND. i <= nvel(dim)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + mu_prev/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C
                END DO
             END IF
             IF(i == nvel(j) ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + mu_prev/3.0_pr/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C*
                END DO
             END IF
             IF(i == neng ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   kk_prev = curY_prev*kk_in(Nspec) 
                   cp_prev = curY_prev*cp_in(Nspec) 
                   R_prev  = curY_prev/MW_in(Nspec) !gas constant
                   DO ll=1,Nspec-1
                      kk_prev = kk_prev + v_prev(nstp,ll)*kk_in(ll)
                      cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) 
                      R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) 
                  END DO
                  user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + kk_prev/Re/Pra/u_prev(nstp,nden)/(cp_prev-R_prev)*d2u_diag(nstp,j)   !F
                END DO
             END IF
             IF(i >= nspc(1) .AND. i <= nspc(Nspec-1)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   bD_prev = curY_prev*bD_in(Nspec) 
                   DO ll=1,Nspec-1
                      bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll)
                   END DO
                   user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + bD_prev/Re/Sc*d2u_diag(nstp,j)   !I
                END DO
             END IF
          END IF
       END DO
    END DO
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
!    USE misc_vars
!    USE fft_module
!    USE spectra_module
   USE vector_util_mod
   IMPLICIT NONE
   REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
   INTEGER , INTENT (IN) :: j_mn
   INTEGER , INTENT (IN) :: startup_flag
!   CHARACTER (LEN=256)  :: filename
   ! CHARACTER (LEN=256)             :: file_out
   INTEGER outputfileUNIT, idim
   REAL (pr) :: area !area of domain to normalize dA
   REAL (pr) :: ttke
   INTEGER count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
   LOGICAL , SAVE :: start = .TRUE.
   REAL (pr), DIMENSION (1:nwlt,6) :: S_ij
   REAL (pr), DIMENSION (1:nwlt) :: Smod, nu
   REAL (pr) :: resolved_diss_av, Rek, KE_av, Cf0, nuave
   REAL (pr) :: lambda, uprime, duprime, Ret, t_eddy_turnover, eta, u_eta, t_eta
   REAL (pr), DIMENSION (nwlt,2) :: utst
   REAL (pr), DIMENSION (nwlt,dim) :: uact
   INTEGER :: i
   REAL (pr) :: A, B
   REAL (pr) :: delxyz, Rerat

   !USER may define additional statistics ouutput here.

   IF (mystart .OR. ReMeth.gt.0) THEN 
      IF (abs(ReMeth).eq.1) THEN
         delxyz=maxval((xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_lev-1),pr))  !delxyz=max(L/N)  in every direction
         PRINT *, ' deltaxyz based on j_lev=', j_lev
      ELSEIF (abs(ReMeth).eq.2) THEN
         delxyz=maxval((xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_IC-1),pr))  !delxyz=max(L/N)  in every direction
         PRINT *, ' deltaxyz based on j_IC=', j_IC
      ELSEIF (abs(ReMeth).eq.3) THEN
         delxyz=maxval((xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_IC),pr))  !delxyz=max(L/N)  in every direction
         PRINT *, ' deltaxyz based on j_IC+1=', j_IC+1
      ELSEIF (abs(ReMeth).eq.4) THEN
         delxyz=maxval((xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_mx-1),pr))  !delxyz=max(L/N)  in every direction
         PRINT *, ' deltaxyz based on j_max=', j_mx 
      END IF
   ELSE
      delxyz=maxval((xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_lev-1),pr))  !delxyz=max(L/N)  in every direction
      PRINT *, ' deltaxyz based on j_lev=', j_lev
   END IF

   nu(:)=0.0_pr
   DO i=1,Nspec-1
      nu(:)=nu(:)+u(:,nspc(i))/u(:,nden)**2*mu_in(i)/Re !nu=Y_i*mu_i/rho/Re  , kinematic viscosity
   END DO
   nu(:)=nu(:)+mu_in(Nspec)/u(:,nden)*(1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)/u(:,nden))/Re !mu_Ns/rho*Y_Ns/Re
   nuave = SUM(dA*nu(:))/sumdA !average kinematic viscosity  

   DO idim = 1,dim
      uact(:,idim) = u(:,nvel(idim))/u(:,nden)  !getting just velocities
   END DO

   Smod = 0.0_pr
   DO idim = 1,dim
      Smod = Smod+uact(:,idim)**2  !Smod=u_i u_i
   END DO
   uprime =SQRT(SUM( dA*Smod)/sumdA/3.0_pr) !u'=RMS(|u|)
   KE_av = 0.5_pr*SUM( dA*Smod)/sumdA  !KE_av=<u_i u_i>/2
   CALL Sij( uact(1:nwlt,1:dim) ,nwlt, S_ij(:,1:6), Smod, .TRUE. )   !S_ij=1/2*(du_i/dx_j+du_j/du_i)-<du_l/dx_l>*delta_ij   
                                                                     !last term to make it traceless for variable-density flow (Pope, p.23)
                                                                     !Smod=SQRT(2*S_ij*S_ij)
   resolved_diss_av = SUM( dA*nu(:)*Smod(:)**2 )/sumdA   !Average dissipation = <2 nu S_ij S_ij>

   eta = (nuave**3/resolved_diss_av)**0.25_pr
   u_eta = (resolved_diss_av*nuave)**0.25_pr
   t_eta = (nuave/resolved_diss_av)**0.5_pr
   Rek = u_eta*eta/nuave !should =1
   MAXeta=MAX(MAXeta,eta)
   MINeta=MIN(MINeta,eta)

   Smod = 0.0_pr
   DO idim = 1,dim
      Smod = Smod+S_ij(:,idim)**2 !S_ii^2
   END DO
   duprime =SQRT(SUM( dA*Smod)/sumdA/3.0_pr) !RMS(S_ii)
   lambda = uprime/duprime  !RMS(|u|)/RMS(S_ii)
   Ret = uprime * lambda / nuave   !Taylor-scale Reynolds number
   t_eddy_turnover = uprime**2/resolved_diss_av !large eddy turnover time
   Cf0= 0.5*resolved_diss_av/KE_av

   WRITE(*,'(" ")')
   WRITE(*,'("************************ Turbulence Statistics on the Fly **************************")')
   WRITE(*,'("*  Re_taylor=",E12.5,"          lambda=",E12.5,"    uprime=",E12.5,5x," *")') &
                 Ret,lambda,uprime
   WRITE(*,'("*     Re_eta=",E12.5,"             eta=",E12.5,"     u_eta=",E12.5,5x," *")') &
                 Rek,eta,u_eta
   WRITE(*,'("*         Re=",E12.5,"           delta=",E12.5," delta/eta=",E12.5,5x," *")') &
                 Re,delxyz,delxyz/eta
   WRITE(*,'("*      t_eta=",E12.5," t_eddy_turnover=",E12.5,"         t=",E12.5,5x," *")') &
                 t_eta,t_eddy_turnover,t
   WRITE(*,'("*     <DISS>=",E12.5,"            <KE>=",E12.5,"      <Cf>=",E12.5,5x," *")') &
                 resolved_diss_av, KE_av, Cf0
   WRITE(*,'("*       <nu>=",E12.5,"         eta_max=",E12.5,"   eta_min=",E12.5,5x," *")') &
                 nuave, MAXeta, MINeta
   WRITE(*,'("************************************************************************************")')
   WRITE(*,'(" ")')

   OPEN(unit=55,file=TRIM(stat_filebase)//"_KE_av.txt",position="append")
   WRITE(55,*) KE_av
   CLOSE(55)
   OPEN(unit=65,file=TRIM(stat_filebase)//"_diss.txt",position="append")
   WRITE(65,*) resolved_diss_av
   CLOSE(65)
   OPEN(unit=75,file=TRIM(stat_filebase)//"_time.txt",position="append")
   WRITE(75,*) t
   CLOSE(75)

   IF (ReEta.AND.mystart) THEN
      PRINT *, '......................................................................'
      PRINT *, 'Setting Reynolds number based on delta xyz: OLD Re=', Re
      Rerat=SQRT(nuave**3/resolved_diss_av)*deletarat**2/delxyz**2
      Re=Rerat*Re
      myrat=Rerat
      PRINT *, '                                            NEW Re=', Re
      PRINT *, '......................................................................'
      mystart=.FALSE.
   END IF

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
    IMPLICIT NONE
    LOGICAL :: checkit, same_filename, erase_old
    INTEGER :: myiter
    CHARACTER(LEN=8):: numstrng
    CHARACTER(LEN=64)::stat_filebase_temp

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pr: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')

    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))

    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')
    call input_real ('At',At,'stop',' At: Atwood Number')
    call input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    call input_real ('rhobar',rhobar,'stop',' rhobar: mean density')
    call input_real ('KErand',KErand,'stop',' KErand: Kinetic Energy from random velocity')
    call input_real ('miin',miin,'stop',' miin: initial Mi values')
    call input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    call input_real ('DIFFthresh',DIFFthresh,'stop',' DIFFthresh: do diffusion until thresh from peak')
    call input_real ('alphcoef',alphcoef,'stop', 'alphcoef: alph=alphcoef/kmax')
    call input_real ('deletarat',deletarat,'stop', 'deletarat: eta/deltaxyz for setting Re')
    call input_real ('kpk',kpk,'stop', 'kpk: peak wavenumber of velocity spectrum')
    call input_real ('klo',klo,'stop', 'klo:  low wavenumber for top hat double-delta PDF spectrum')
    call input_real ('khi',khi,'stop', 'khi: high wavenumber for top hat double-delta PDF spectrum')
    call input_real ('ERAT',ERAT,'stop', 'ERAT: ratio of solenoidal velocity to dilatational velocity')

    call input_integer ('initmeth',initmeth,'stop','  initmeth: symmetric initialization method')
    call input_integer ('rndsd1',rndsd1,'stop','  rndsd1: random seed 1')
    call input_integer ('rndsd2',rndsd1,'stop','  rndsd2: random seed 2')
    call input_integer ('ReEtaIters',ReEtaIters,'stop','  ReEtaIters: number of iterations to set Re')
    call input_integer ('ReMeth',ReMeth,'stop','  ReEtaIters: base level for delta xyz - 1=j_lev,2=j_IC,3=j_IC+1,4=j_max')

    call input_string ('stat_filebase',stat_filebase,'stop', 'base filename for statfiles')

    call input_logical ('same_filename',same_filename,'stop', 'logical: T use filegen for stat_filebase')
    call input_logical ('erase_old',erase_old,'stop', 'logical: T write over existing stat_filebase')
    call input_logical ('myFILT',myFILT,'stop', 'myFILT: T to use gaussian filter, F do mpower filter with diffusion')
    call input_logical ('Drhsdefault',Drhsdefault,'stop', 'Drhsdefault: T to use simple defualt Drhs, F do custom Drhs')
    call input_logical ('oddball',oddball,'stop', 'oddball: T to set oddball points in fft to zero, F leave oddball points alone')
    call input_logical ('ReEta',ReEta,'stop', 'ReEta: T to use Re such that eta/deltaxyz<1, F to use input Re')
    call input_logical ('dozeroord',dozeroord,'stop', 'dozeroord: T to use only dilatational velocity from 0th order, F to also impose random velocity')
    call input_logical ('checkdivg',checkdivg,'stop', 'checkdivg: T to check divergences in IC')
    call input_logical ('mydebug',mydebug,'stop', 'mydebug: T to take debugging steps')

    IF (dozeroord) ReEta=.FALSE.  !With a tiny KE, Re will get very large
    IF (mydebug) checkdivg=.TRUE.

    IF (same_filename) THEN
       stat_filebase='stats/'//file_gen(1:LEN_TRIM(file_gen)-1)
    END IF

    IF (erase_old) THEN
       INQUIRE(FILE=TRIM(stat_filebase)//"_KE_av.txt",EXIST=checkit)
       IF (checkit) THEN
          PRINT *, 'REPLACING OLD STAT FILES:', TRIM(stat_filebase)
          OPEN(unit=55,file=TRIM(stat_filebase)//"_KE_av.txt")
          WRITE(55,*) 0.0_pr
          CLOSE(55)
          OPEN(unit=65,file=TRIM(stat_filebase)//"_diss.txt")
          WRITE(65,*) 0.0_pr
          CLOSE(65)
          OPEN(unit=75,file=TRIM(stat_filebase)//"_time.txt")
          WRITE(75,*) 0.0_pr
          CLOSE(75)    
       END IF
    ELSE
       checkit=.TRUE.
       myiter=0
       stat_filebase_temp=stat_filebase
       DO WHILE (checkit)
          INQUIRE(FILE=TRIM(stat_filebase)//"_KE_av.txt",EXIST=checkit)
          IF (checkit) THEN
             myiter=myiter+1
             PRINT *, 'FILE ALREADY EXISTS:  ',TRIM(stat_filebase)//"_KE_av.txt" 
             WRITE (numstrng,'(I8)') myiter
             stat_filebase=TRIM(stat_filebase_temp)//ADJUSTL(TRIM(numstrng))
             PRINT *, 'USING:  ',TRIM(stat_filebase)//"_KE_av.txt"
          END IF
       END DO

       checkit=.TRUE.
       DO WHILE (checkit)
          INQUIRE(FILE=TRIM(stat_filebase)//"_diss.txt",EXIST=checkit)
          IF (checkit) THEN
             myiter=myiter+1
             PRINT *, 'FILE ALREADY EXISTS:  ',TRIM(stat_filebase)//"_diss.txt" 
             WRITE (numstrng,'(I8)') myiter
             stat_filebase=TRIM(stat_filebase_temp)//ADJUSTL(TRIM(numstrng))
             PRINT *, 'USING:  ',TRIM(stat_filebase)//"_diss.txt"
          END IF
       END DO

       checkit=.TRUE.
       DO WHILE (checkit)
          INQUIRE(FILE=TRIM(stat_filebase)//"_time.txt",EXIST=checkit)
          IF (checkit) THEN
             myiter=myiter+1
             PRINT *, 'FILE ALREADY EXISTS:  ',TRIM(stat_filebase)//"_time.txt" 
             WRITE (numstrng,'(I8)') myiter
             stat_filebase=TRIM(stat_filebase_temp)//ADJUSTL(TRIM(numstrng))
             PRINT *, 'USING:  ',TRIM(stat_filebase)//"_time.txt"
          END IF
       END DO

       PRINT *, 'FINAL STAT BASE FILENAME:  ', TRIM(stat_filebase)
    END IF

    PRINT *, 'Effective Atwood number: ', At
    At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))
    PRINT *, 'Applied Atwood number: ', At
    IF (DIFFthresh .LT. 0.0)  DIFFthresh = peakchange/2.0_pr
    gr_in(:) = 0.0_pr
    mu_in(:) = 1.0_pr
    kk_in(:) = 1.0_pr
    bD_in(:) = 1.0_pr
    MW_in(1) = 1.0_pr+At
    MW_in(2) = 1.0_pr-At
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)

    IF (dozeroord) THEN
       KE=1.0e-10_pr
    ELSE
       KE=KErand
    END IF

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
    REAL (pr) :: cp, R
    INTEGER :: l, i
    DO i=1,nwlt
       cp=0.0_pr
       R=0.0_pr
       DO l=1,Nspec-1
          cp = cp+u(i,nspc(l))/u(i,nden)*cp_in(l) !specific heat
          R = R+u(i,nspc(l))/u(i,nden)/MW_in(l) !gas constant
       END DO
       cp = cp + (1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))*cp_in(Nspec)
       R = R + (1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))/MW_in(Nspec)
      
       u(i,nprs) = (u(i,neng)-0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)/u(i,nden))/(cp/R-1.0_pr)! pressure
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
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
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
    REAL (pr) :: floor, tmp
    INTEGER :: ie, ie_index
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN

       PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.e-12_pr
       scl   =1.0_pr
       !
       ! Calculate scl per component
       !
       mean = 0.0_pr
       IF(.TRUE.) THEN
          DO ie=1,ne_local
             IF(l_n_var_adapt(ie)) THEN
                ie_index = l_n_var_adapt_index(ie)
                IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                   mean(ie)= 0.5_pr*(MAXVAL ( u_loc(1:nlocal,ie_index) )-MINVAL ( u_loc(1:nlocal,ie_index) ))
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   mean(ie)= SUM( u_loc(1:nlocal,ie_index) )/nlocal 
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   mean(ie)= SUM( u_loc(1:nlocal,ie_index)*dA )/ sumdA 
                END IF
             END IF
          END DO
       END IF
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SQRT ( SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )/nlocal  )
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SQRT ( SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )/ sumdA  )
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
             WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
             WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                  ie, scl(ie), scaleCoeff(ie)
             
          END IF
       END DO
       !
       ! take appropriate vector norm over scl(1:dim)
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          tmp = MAXVAL(scl(nvel(1):nvel(dim))) !this is statistically equivalent to velocity vector length
          scl(nvel(1):nvel(dim)) = tmp
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          tmp = SQRT(SUM( scl(nvel(1):nvel(dim))**2 ) ) !now velocity vector length, rather than individual component
          scl(nvel(1):nvel(dim)) = tmp
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SQRT(SUM( scl(nvel(1):nvel(dim))**2 ) ) !now velocity vector length, rather than individual component
          scl(nvel(1):nvel(dim)) = tmp
       END IF
       !
       ! Print out new scl
       !
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl = scaleCoeff * scl
             WRITE (6,'("Scaling on vector(1:dim) magnitude")')
             WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                  ie, scl(ie), scaleCoeff(ie)
             WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
       !PRINT *,'TEST scl_old ', scl_old
    END IF ! use default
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
  REAL (pr), DIMENSION (dim) :: cfl
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr
  REAL (pr) :: cp, R, myY(Nspec), gam, c(nwlt)
  INTEGER :: l, nstp
  use_default = .FALSE.

  flor = 1e-12_pr
  cfl_out = flor
  
  CALL get_all_local_h (h_arr)

  DO nstp=1,nwlt
     cp=0.0_pr
     R=0.0_pr
     myY(1:Nspec-1)=ulocal(nstp,nspc(1):nspc(Nspec-1))/ulocal(nstp,nden)
     myY(Nspec)=1.0_pr-SUM(myY(1:Nspec-1))
     DO l=1,Nspec
        cp = cp + myY(l)*cp_in(l)
        R = R + myY(l)/MW_in(l)
     END DO
     gam = cp/(cp-R)
     c(nstp) = SQRT(gam*(gam-1)*(ulocal(nstp,neng)-0.5_pr*SUM(ulocal(nstp,nvel(1):nvel(dim))**2)/ulocal(nstp,nden))/ulocal(nstp,nden))! spd of snd = sqrt(gamma p/rho)
  END DO

  DO i = 1, nwlt
     cfl(1:dim) = ( ABS(ulocal(i,nvel(1):nvel(dim))/u(i,nden))+c(i) ) * dt/h_arr(1:dim,i)
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
  END DO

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

    user_sound_speed(:) = 0.0_pr

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
     
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    
  END SUBROUTINE user_post_process

END MODULE user_case
