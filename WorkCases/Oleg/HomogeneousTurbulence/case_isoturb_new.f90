MODULE random_spectra_init
  USE debug_vars
  USE read_netcdf_mod
  USE wlt_vars
  IMPLICIT NONE
  PRIVATE

  INTEGER, DIMENSION(3) :: Nxyz_init
  REAL (pr), DIMENSION (3) :: Lxyz_init

  CONTAINS

  SUBROUTINE randspecU(k0,KMAX,ERAT,iter,u,nlocal,ieq,pdel,Tconst,Rrat,KE,rhobar)

  USE PRECISION
  USE pde
  USE share_consts
  USE fft_module
  USE ch_resolution
  USE spectra_module
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE util_mod
  USE sizes
  USE io_3D_vars

  IMPLICIT NONE
  INTEGER, INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
  INTEGER, INTENT (IN) :: nlocal, ieq
  REAL (pr), INTENT (IN)  :: k0
  REAL (pr), INTENT (IN) :: ERAT, KMAX, Tconst , KE, rhobar
  REAL (pr), DIMENSION (nlocal,ieq), INTENT (INOUT) :: u 
  REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: pdel
  REAL (pr), DIMENSION (Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1), INTENT (IN) :: Rrat
  REAL (pr), ALLOCATABLE,DIMENSION (:,:) :: kxyz
  REAL (pr), DIMENSION (7) :: sumn
  REAL (pr), DIMENSION (12) :: tempp
  REAL (pr) :: espec 
  REAL (pr), DIMENSION (6) :: Cvals
  REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:,:,:,:) :: uu
  REAL (pr) ::   pi2, kmagE2, const, r, kmag, volconst, const2
  INTEGER :: i, j, k, knum, num, m, myindi, myindj 
  INTEGER, DIMENSION (3)   :: offset
  INTEGER :: nloc, idim
  INTEGER, DIMENSION(nwlt) ::  i_arr,deriv_lev_loc
  INTEGER, DIMENSION(nwlt,1:dim) ::  indx_loc
  INTEGER, DIMENSION(1) :: SEED
  INTEGER, DIMENSION(3) :: ONE
  pi=4.0_pr*atan(1.0_pr)
  pi2=pi*2.0_pr
  volconst=4.0_pr/3.0_pr*pi

  Nxyz_init = 1
  Nxyz_init(1:dim)=mxyz(1:dim)*2**(j_ICdatafile-1)
  Lxyz_init = pi2
  Lxyz_init(1:dim) =   xyzlimits(2,1:dim)-xyzlimits(1,1:dim)

  IF( iter == 1 ) THEN

     ALLOCATE(uu(6,Nxyz_init(1)+2,Nxyz_init(2)+1,Nxyz_init(3)+1))
     ALLOCATE(kxyz(3,MAXVAL(Nxyz_init)+2))

     IF( ANY(MOD(MOD(Nxyz_init(1:dim),nxyz(1:dim)),2*ONE(1:dim))/= 0 ) ) THEN 
        PRINT *,'Error in randspec(), mod(mod(Nxyz_init,nxyz)),2) /= 0 '
        PRINT *,' mod(mod(Nxyz_init,nxyz)) =', MOD(MOD(Nxyz_init(1:dim),nxyz(1:dim)),2*ONE(1:dim))
        PRINT *,' Exiting ... '
        STOP
     END IF
 
     kxyz=0.0_pr
     idim = 1  ! x-direction - real transfrom 
     DO i=1,Nxyz_init(idim)/2+1
        kxyz(idim,2*i-1)=REAL(i-1)!*pi2/Lxyz_init(idim)
        kxyz(idim,2*i)=kxyz(1,2*i-1)
     END DO
     DO idim = 2, 3
        DO j=1,Nxyz_init(idim)/2
           kxyz(idim,j)=REAL(j-1)!*pi2/Lxyz_init(idim)
           kxyz(idim,j+Nxyz_init(idim)/2+1)=(REAL(j)-REAL(Nxyz_init(idim))/2.0_pr)!*pi2/Lxyz_init(idim)
        END DO
        kxyz(idim,Nxyz_init(idim)/2+1)=REAL(Nxyz_init(idim))/2.0_pr!*pi2/Lxyz_init(idim)
     END DO
     
     SEED(1) = 54321
     CALL RANDOM_SEED(PUT=SEED(1:1))

     DO k=1,Nxyz_init(3)+1
        DO j=1,Nxyz_init(2)+1
           DO i=1,Nxyz_init(1)+2
              DO m=1,6
                 CALL RANDOM_NUMBER(const)
                 CALL RANDOM_NUMBER(const2)
                 uu(m,i,j,k)=SQRT(-2.0_pr*LOG(const))*SIN(2.0_pr*pi*const2)
              END DO
           END DO
        END DO
     END DO
      
     CALL init_fft(Nxyz_init(1),Nxyz_init(2),Nxyz_init(3),Lxyz_init(1),Lxyz_init(2),Lxyz_init(3),.FALSE.)
     
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)/2+1
              kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
              IF (kmagE2<0.00000001_pr) THEN
                 kmagE2=9999999999.0_pr
              END IF
              const=(kxyz(1,2*i-1)*uu(1,2*i-1,j,k)+kxyz(2,j)*uu(2,2*i-1,j,k)+kxyz(3,k)*uu(3,2*i-1,j,k))/kmagE2
              uu(4,2*i-1,j,k)=const*kxyz(1,2*i-1)
              uu(5,2*i-1,j,k)=const*kxyz(2,j)
              uu(6,2*i-1,j,k)=const*kxyz(3,k)
              const=(kxyz(1,2*i)*uu(1,2*i,j,k)+kxyz(2,j)*uu(2,2*i,j,k)+kxyz(3,k)*uu(3,2*i,j,k))/kmagE2
              uu(4,2*i,j,k)=const*kxyz(1,2*i)
              uu(5,2*i,j,k)=const*kxyz(2,j)
              uu(6,2*i,j,k)=const*kxyz(3,k)
              uu(1,2*i,j,k)=uu(1,2*i,j,k)-uu(4,2*i,j,k)
              uu(2,2*i,j,k)=uu(2,2*i,j,k)-uu(5,2*i,j,k)
              uu(3,2*i,j,k)=uu(3,2*i,j,k)-uu(6,2*i,j,k)
              uu(1,2*i-1,j,k)=uu(1,2*i-1,j,k)-uu(4,2*i-1,j,k)
              uu(2,2*i-1,j,k)=uu(2,2*i-1,j,k)-uu(5,2*i-1,j,k)
              uu(3,2*i-1,j,k)=uu(3,2*i-1,j,k)-uu(6,2*i-1,j,k)
           END DO
        END DO
     END DO
     
     
     CALL ftort(uu(1,:,:,:))
     CALL ftort(uu(2,:,:,:))
     CALL ftort(uu(3,:,:,:))
     CALL ftort(uu(4,:,:,:))
     CALL ftort(uu(5,:,:,:))
     CALL ftort(uu(6,:,:,:))
     
     
     sumn(:)=0.0_pr
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)
              sumn(1)=sumn(1)+uu(1,i,j,k)**2+uu(2,i,j,k)**2+uu(3,i,j,k)**2
              sumn(2)=sumn(2)+uu(4,i,j,k)**2+uu(5,i,j,k)**2+uu(6,i,j,k)**2
           END DO
        END DO
     END DO
     sumn(:)=sumn(:)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3))
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)
              uu(1:3,i,j,k)=SQRT(1.0_pr/sumn(1))*uu(1:3,i,j,k)
              uu(4:6,i,j,k)=SQRT(1.0_pr/sumn(2))*uu(4:6,i,j,k)
           END DO
        END DO
     END DO
     !  uu(:,Nxyz_init(1)+1,:,:)=0.0_pr
     !  uu(:,Nxyz_init(1)+2,:,:)=0.0_pr
     !  uu(:,:,Nxyz_init(2)+1,:)=0.0_pr
     !  uu(:,:,:,Nxyz_init(3)+1)=0.0_pr
     
     CALL rtoft(uu(1,:,:,:))
     CALL rtoft(uu(2,:,:,:))
     CALL rtoft(uu(3,:,:,:))
     CALL rtoft(uu(4,:,:,:))
     CALL rtoft(uu(5,:,:,:))
     CALL rtoft(uu(6,:,:,:))
     
     DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1))+1.0_pr)/2.0_pr*pi2/Lxyz_init(1)),CEILING((REAL(Nxyz_init(2)))/2.0_pr*pi2/Lxyz_init(2)),CEILING((REAL(Nxyz_init(3)))/2.0_pr*pi2/Lxyz_init(3)))
        r=REAL(knum)
        num=0
        DO m=1,7
           sumn(m)=0.0_pr
        END DO
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)/2+1
                 kmag=SQRT(kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2)
                 IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
                    num=num+1
                    DO m=1,6
                       sumn(m)=sumn(m)+uu(m,2*i-1,j,k)**2+uu(m,2*i,j,k)**2
                    END DO
                 END IF
              END DO
           END DO
        END DO
        sumn(1:3)=sumn(1)+sumn(2)+sumn(3)
        sumn(4:6)=sumn(4)+sumn(5)+sumn(6)
        sumn(7)=REAL(num)
        DO m=1,6
           IF (sumn(m)<0.0000001_pr) THEN
              sumn(m)=9999999999.0_pr
           END IF
        END DO
        !  Ssums(knum)=sumn(7)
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
        !  espec(knum)=32.0_pr/3.0_pr*SQRT(2.0_pr/pi)*r**4/k0**5*EXP(-2*(r/k0)**2)
        espec=r**4/k0**5*EXP(-2*(r/k0)**2)
        !  END DO
        
        !  DO knum = 1,2*MAX(CEILING((REAL(Nxyz_init(1))+1.0_pr)/2.0_pr*pi2/Lxyz_init(1)),CEILING((REAL(Nxyz_init(2)))/2.0_pr*pi2/Lxyz_init(2)),CEILING((REAL(Nxyz_init(3)))/2.0_pr*pi2/Lxyz_init(3)))
        !    r=REAL(knum)
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)/2+1
                 kmag=SQRT(kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2)
                 IF ((knum==1 .AND. kmag<=0.5_pr) .OR. (kmag>r-0.5_pr .AND. kmag<=r+0.5_pr)) THEN
                    uu(1,2*i-1,j,k)=uu(1,2*i-1,j,k)*SQRT(espec*Cvals(1))
                    uu(1,2*i,j,k)=uu(1,2*i,j,k)*SQRT(espec*Cvals(1))
                    uu(2,2*i-1,j,k)=uu(2,2*i-1,j,k)*SQRT(espec*Cvals(2))
                    uu(2,2*i,j,k)=uu(2,2*i,j,k)*SQRT(espec*Cvals(2))
                    uu(3,2*i-1,j,k)=uu(3,2*i-1,j,k)*SQRT(espec*Cvals(3))
                    uu(3,2*i,j,k)=uu(3,2*i,j,k)*SQRT(espec*Cvals(3))
                    uu(4,2*i-1,j,k)=uu(4,2*i-1,j,k)*SQRT(ERAT*espec*Cvals(4))
                    uu(4,2*i,j,k)=uu(4,2*i,j,k)*SQRT(ERAT*espec*Cvals(4))
                    uu(5,2*i-1,j,k)=uu(5,2*i-1,j,k)*SQRT(ERAT*espec*Cvals(5))
                    uu(5,2*i,j,k)=uu(5,2*i,j,k)*SQRT(ERAT*espec*Cvals(5))
                    uu(6,2*i-1,j,k)=uu(6,2*i-1,j,k)*SQRT(ERAT*espec*Cvals(6))
                    uu(6,2*i,j,k)=uu(6,2*i,j,k)*SQRT(ERAT*espec*Cvals(6))
                 END IF
              END DO
           END DO
        END DO
     END DO
     
     
     CALL ftort(uu(1,:,:,:))
     CALL ftort(uu(2,:,:,:))
     CALL ftort(uu(3,:,:,:))
     CALL ftort(uu(4,:,:,:))
     CALL ftort(uu(5,:,:,:))
     CALL ftort(uu(6,:,:,:))
     
     uu(1:3,:,:,:)=uu(1:3,:,:,:)+uu(4:6,:,:,:)
     sumn(1)=0.0_pr
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)
              sumn(1)=sumn(1)+uu(1,i,j,k)**2+uu(2,i,j,k)**2+uu(3,i,j,k)**2
           END DO
        END DO
     END DO
     sumn(1)=sumn(1)/REAL(Nxyz_init(1)*Nxyz_init(2)*Nxyz_init(3))/2.0_pr/KE
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)
              uu(1:3,i,j,k)=SQRT(1.0_pr/sumn(1))*uu(1:3,i,j,k)
           END DO
        END DO
     END DO
     
     CALL rtoft(uu(1,:,:,:))
     CALL rtoft(uu(2,:,:,:))
     CALL rtoft(uu(3,:,:,:))
     
     uu(4,:,:,:)=0.0_pr
     DO m=1,12
        uu(5,:,:,:)=0.0_pr
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)/2+1
                 IF (m==1) THEN
                    uu(5,2*i,j,k) = kxyz(1,2*i-1)*uu(1,2*i-1,j,k) !S11 imag
                    uu(5,2*i-1,j,k) = -kxyz(1,2*i-1)*uu(1,2*i,j,k) !S11 real
                 ELSE IF (m==2) THEN
                    uu(5,2*i,j,k) = kxyz(2,j)*uu(2,2*i-1,j,k) !S22 imag
                    uu(5,2*i-1,j,k) = -kxyz(2,j)*uu(2,2*i,j,k) !S22 real
                 ELSE IF (m==3) THEN
                    uu(5,2*i,j,k) = kxyz(3,k)*uu(3,2*i-1,j,k) !S33 imag
                    uu(5,2*i-1,j,k) = -kxyz(3,k)*uu(3,2*i,j,k) !S33 real
                 ELSE IF (m==4) THEN
                    uu(5,2*i,j,k) = 0.0_pr !R11 imag
                    uu(5,2*i-1,j,k) = 0.0_pr !R11 real
                 ELSE IF (m==5) THEN
                    uu(5,2*i,j,k) = 0.0_pr !R22 imag
                    uu(5,2*i-1,j,k) = 0.0_pr !R22 real
                 ELSE IF (m==6) THEN
                    uu(5,2*i,j,k) = 0.0_pr !R33 imag
                    uu(5,2*i-1,j,k) = 0.0_pr !R33 real
                 ELSE IF (m==7) THEN
                    uu(5,2*i,j,k) = 0.5_pr*(kxyz(1,2*i-1)*uu(2,2*i-1,j,k) + kxyz(2,j)*uu(1,2*i-1,j,k)) !S21 imag
                    uu(5,2*i-1,j,k) = -0.5_pr*(kxyz(1,2*i-1)*uu(2,2*i,j,k) + kxyz(2,j)*uu(1,2*i,j,k)) !S21 real
                 ELSE IF (m==8) THEN
                    uu(5,2*i,j,k) = 0.5_pr*(kxyz(1,2*i-1)*uu(3,2*i-1,j,k) + kxyz(3,k)*uu(1,2*i-1,j,k)) !S31 imag
                    uu(5,2*i-1,j,k) = -0.5_pr*(kxyz(1,2*i-1)*uu(3,2*i,j,k) + kxyz(3,k)*uu(1,2*i,j,k)) !S31 real
                 ELSE IF (m==9) THEN
                    uu(5,2*i,j,k) = 0.5_pr*(kxyz(2,j)*uu(3,2*i-1,j,k) + kxyz(3,k)*uu(2,2*i-1,j,k)) !S32 imag
                    uu(5,2*i-1,j,k) = -0.5_pr*(kxyz(2,j)*uu(3,2*i,j,k) + kxyz(3,k)*uu(2,2*i,j,k)) !S32 real
                 ELSE IF (m==10) THEN
                    uu(5,2*i,j,k) = 0.5_pr*(kxyz(1,2*i-1)*uu(2,2*i-1,j,k) - kxyz(2,j)*uu(1,2*i-1,j,k)) !R21 imag
                    uu(5,2*i-1,j,k) = -0.5_pr*(kxyz(1,2*i-1)*uu(2,2*i,j,k) - kxyz(2,j)*uu(1,2*i,j,k)) !R21 real
                 ELSE IF (m==11) THEN
                    uu(5,2*i,j,k) = 0.5_pr*(kxyz(1,2*i-1)*uu(3,2*i-1,j,k) - kxyz(3,k)*uu(1,2*i-1,j,k)) !R31 imag
                    uu(5,2*i-1,j,k) = -0.5_pr*(kxyz(1,2*i-1)*uu(3,2*i,j,k) - kxyz(3,k)*uu(1,2*i,j,k)) !R31 real
                 ELSE 
                    uu(5,2*i,j,k) = 0.5_pr*(kxyz(2,j)*uu(3,2*i-1,j,k) - kxyz(3,k)*uu(2,2*i-1,j,k)) !R32 imag
                    uu(5,2*i-1,j,k) = -0.5_pr*(kxyz(2,j)*uu(3,2*i,j,k) - kxyz(3,k)*uu(2,2*i,j,k)) !R32 real
                 END IF
                 
              END DO
           END DO
        END DO
        
        CALL ftort(uu(5,:,:,:))
        
        !PRINT *, m, maxval(uu(5,1:Nxyz_init(1),1:Nxyz_init(2),1:Nxyz_init(3)))
        !pause
        
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)
                 IF (m==1 .OR. m==2 .OR. m==3) THEN
                    uu(4,i,j,k)=uu(4,i,j,k)+uu(5,i,j,k)**2
                 ELSE IF (m==4 .OR. m==5 .OR. m==6) THEN
                    uu(4,i,j,k)=uu(4,i,j,k)-uu(5,i,j,k)**2
                 ELSE IF (m==7 .OR. m==8 .OR. m==9) THEN
                    uu(4,i,j,k)=uu(4,i,j,k)+2.0_pr*uu(5,i,j,k)**2
                 ELSE 
                    uu(4,i,j,k)=uu(4,i,j,k)-2.0_pr*uu(5,i,j,k)**2
                 END IF
              END DO
           END DO
        END DO
     END DO
     
     uu(4,:,:,:)=-uu(4,:,:,:)/Tconst
     uu(6,:,:,:)=Rrat(:,:,:)
     
     CALL rtoft(uu(6,:,:,:))
     
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)/2+1
              kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
              uu(6,2*i-1,j,k)=-uu(6,2*i-1,j,k)*kmagE2
              uu(6,2*i,j,k)=-uu(6,2*i,j,k)*kmagE2
           END DO
        END DO
     END DO

     CALL ftort(uu(6,:,:,:))
     uu(4,:,:,:)=uu(4,:,:,:)-uu(6,:,:,:)
     CALL rtoft(uu(4,:,:,:))
     
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)/2+1
              kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
              IF (kmagE2<0.000000001_pr) THEN
                 uu(4,2*i-1,j,k)=0.0_pr
                 uu(4,2*i,j,k)=0.0_pr
              ELSE
                 uu(4,2*i-1,j,k)=-uu(4,2*i-1,j,k)/kmagE2
                 uu(4,2*i,j,k)=-uu(4,2*i,j,k)/kmagE2
              END IF
           END DO
        END DO
     END DO
     
     tempp(:)=0.0_pr
     DO m=1,9
        uu(6,:,:,:)=1.0_pr/Rrat(:,:,:)
        CALL rtoft(uu(6,:,:,:))
        myindi=MOD(INT(REAL(m-1)/3.0_pr),3)+1
        myindj=MOD(m-1,3)+1
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)/2+1
                 kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
                 IF (kmagE2<0.000000001_pr) THEN
                    uu(6,2*i-1,j,k)=0.0_pr
                    uu(6,2*i,j,k)=0.0_pr
                 ELSE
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
                    uu(6,2*i-1,j,k)=uu(6,2*i-1,j,k)/kmagE2*kxyz(myindi,knum)*kxyz(myindj,num)
                    uu(6,2*i,j,k)=uu(6,2*i,j,k)/kmagE2*kxyz(myindi,knum)*kxyz(myindj,num)
                 END IF
              END DO
           END DO
        END DO
        CALL ftort(uu(6,:,:,:))
        uu(6,:,:,:)=uu(6,:,:,:)*Rrat(:,:,:)
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)
                 tempp(m)=tempp(m)+uu(6,i,j,k)
              END DO
           END DO
        END DO
        tempp(m)=tempp(m)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
     END DO
     
     DO myindj=1,3
        uu(5,:,:,:)=0.0_pr
        DO myindi=1,3
           uu(6,:,:,:)=uu(4,:,:,:)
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
                    IF (myindi==1) THEN
                       num=2*i-1
                    ELSE IF (myindi==2) THEN
                       num=j
                    ELSE
                       num=k
                    END IF
                    
                    const=kxyz(myindi,num)*uu(6,2*i-1,j,k)
                    uu(6,2*i-1,j,k)=-kxyz(myindi,num)*uu(6,2*i,j,k)
                    uu(6,2*i,j,k)=const
                 END DO
              END DO
           END DO
           
           CALL ftort(uu(6,:,:,:))
           uu(6,:,:,:)=uu(6,:,:,:)/Rrat(:,:,:)
           CALL rtoft(uu(6,:,:,:))
           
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
                    IF (myindi==1) THEN
                       num=2*i-1
                    ELSE IF (myindi==2) THEN
                       num=j
                    ELSE
                       num=k
                    END IF
                    
                    kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
                    IF (kmagE2<0.00000000001_pr) THEN
                       uu(6,2*i-1,j,k)=0.0_pr
                       uu(6,2*i,j,k)=0.0_pr
                    ELSE
                       uu(6,2*i-1,j,k)=uu(6,2*i-1,j,k)*kxyz(myindj,knum)*kxyz(myindi,num)/kmagE2
                       uu(6,2*i,j,k)=uu(6,2*i,j,k)*kxyz(myindj,knum)*kxyz(myindi,num)/kmagE2
                    END IF
                 END DO
              END DO
           END DO
           
           CALL ftort(uu(6,:,:,:))
           
           uu(5,:,:,:)=uu(5,:,:,:)+uu(6,:,:,:)*Rrat(:,:,:)
        END DO
        
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)
                 
                 tempp(myindj+9)=tempp(myindj+9)+uu(5,i,j,k)
                 
              END DO
           END DO
        END DO
     END DO
     
     tempp(10:12)=tempp(10:12)/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
     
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
     tempp(1:3)=tempp(7:9)
     
     uu(5,:,:,:)=0.0_pr
     DO myindi=1,3
        uu(6,:,:,:)=uu(4,:,:,:)
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)/2+1
                 
                 IF (myindi==1) THEN
                    num=2*i-1
                 ELSE IF (myindi==2) THEN
                    num=j
                 ELSE
                    num=k
                 END IF
                 
                 const=kxyz(myindi,num)*uu(6,2*i-1,j,k)
                 uu(6,2*i-1,j,k)=-kxyz(myindi,num)*uu(6,2*i,j,k)
                 uu(6,2*i,j,k)=const
              END DO
           END DO
        END DO
        
        CALL ftort(uu(6,:,:,:))
        uu(6,:,:,:)=uu(6,:,:,:)/Rrat(:,:,:)
        CALL rtoft(uu(6,:,:,:))
        
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              Do i=1,Nxyz_init(1)/2+1
                 
                 IF (myindi==1) THEN
                    num=2*i-1
                 ELSE IF (myindi==2) THEN
                    num=j
                 ELSE
                    num=k
                 END IF
                 
                 kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
                 IF (kmagE2>0.0000000001_pr) THEN
                    uu(5,2*i,j,k)=uu(5,2*i,j,k)+uu(6,2*i-1,j,k)*kxyz(myindi,num)/kmagE2
                    uu(5,2*i-1,j,k)=uu(5,2*i-1,j,k)-uu(6,2*i,j,k)*kxyz(myindi,num)/kmagE2
                 END IF
              END DO
           END DO
        END DO
     END DO
     
     uu(4,:,:,:)=1/Rrat(:,:,:)
     CALL rtoft(uu(4,:,:,:))
     
     !PRINT *, MAXVAL(uu(4,:,:,:))
     !pause  
     DO myindi=1,3
        DO k=1,Nxyz_init(3)
           DO j=1,Nxyz_init(2)
              DO i=1,Nxyz_init(1)/2+1
                 
                 IF (myindi==1) THEN
                    num=2*i-1
                 ELSE IF (myindi==2) THEN
                    num=j
                 ELSE
                    num=k
                 END IF
                 
                 kmagE2=kxyz(1,2*i-1)**2+kxyz(2,j)**2+kxyz(3,k)**2
                 IF (kmagE2>0.00001_pr) THEN
                    
                    uu(5,2*i,j,k)=uu(5,2*i,j,k)+uu(4,2*i-1,j,k)*kxyz(myindi,num)/kmagE2*tempp(myindi)
                    uu(5,2*i-1,j,k)=uu(5,2*i-1,j,k)-uu(4,2*i,j,k)*kxyz(myindi,num)/kmagE2*tempp(myindi)
                 END IF
              END DO
           END DO
        END DO
     END DO
     
     !PRINT *,MAXVAL(uu(5,:,:,:))
     !pause
     
     !PRINT *, uu(5,1:2,1,1)
     !pause
     
     CALL ftort(uu(5,:,:,:))
     uu(4,:,:,:)=EXP(-uu(5,:,:,:))
     
     const = 0.0_pr
     DO k=1,Nxyz_init(3)
        DO j=1,Nxyz_init(2)
           DO i=1,Nxyz_init(1)
              const = const + uu(4,i,j,k)
           END DO
        END DO
     END DO
     
     const=const/Nxyz_init(1)/Nxyz_init(2)/Nxyz_init(3)
     const=LOG(rhobar/const)
     uu(4,:,:,:)=uu(4,:,:,:)*EXP(const)
     
     !  CALL ftort(uu(4,:,:,:))
     
     CALL ftort(uu(1,:,:,:))
     CALL ftort(uu(2,:,:,:))
     CALL ftort(uu(3,:,:,:))
     
     !PRINT *,MAXVAL(uu(4,:,:,:))
     !pause
     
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
        u(i_arr(k),1) = uu(1,offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1)
        u(i_arr(k),2) = uu(2,offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1)
        u(i_arr(k),3) = uu(3,offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1)
        pdel(i_arr(k)) = uu(4,offset(1)*indx_loc(k,1)+1,offset(2)*indx_loc(k,2)+1,offset(3)*indx_loc(k,3)+1)   
     END DO
  END IF
  PRINT *,' in read_init iter = ', iter
!  PRINT *,'at 1'
!  pause
!  IF( iter == -1 ) THEN
     DEALLOCATE(uu)
!     DEALLOCATE(pp)
!     DEALLOCATE(ppt)
!     DEALLOCATE(Ssums)
!     DEALLOCATE(espec)
!     DEALLOCATE(Cvals)
!     DEALLOCATE(kxyz)
     PRINT *,'DEALLOCATE(uu,Ssums,espec,Cvals) '
!  END IF

!  PRINT *,'at 1'
!  pause


!  WRITE(*,*) ' random u = ',uu

  END SUBROUTINE randspecU

END MODULE random_spectra_init

MODULE user_case
  !
  ! Case isotropic decaying turbulence
  ! Dan Goldstein 11/30/2004
  ! Updated for use with Crank Nicholson time integration format 3/10/2005, Dan Goldstein
  ! Linear forcing 06/26/2007

  USE precision
  USE elliptic_vars
  USE elliptic_mod
  USE field
  USE input_file_reader
  USE io_3D_vars
  USE pde
  USE share_consts
  USE share_kry
  USE sizes
  USE util_mod
  USE util_vars
  USE vector_util_mod
  USE wavelet_filters_mod
  USE wlt_vars
  USE wlt_trns_vars
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE misc_vars
  USE fft_module
  USE spectra_module
  USE SGS_incompressible

  !
  ! case specific variables
  !
  INTEGER n_var_vorticity ! start of vorticity in u array (Must exist)
  INTEGER n_var_pressure  ! start of pressure in u array  (Must exist)

  INTEGER n_var_modvort   ! location of modulus of vorticity
  INTEGER n_var_modSij    ! location of modulus of Sij
  INTEGER n_var_modVel     ! location of velocity magnitude

  LOGICAL   :: adaptMagVort, adaptNormS, adaptMagVel

  REAL (pr) :: Cf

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
    PRINT * ,'CASE ISOTURB '
    PRINT *, '*****************************************************'


    !------------ setting up default values 

    n_integrated = dim ! uvw - # of equations to solve without SGS model
 
    n_integrated = n_integrated + n_var_SGS ! adds additional equations for SGS model
    
    n_time_levels = 1  !--# time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1 !--1 pressure at one time level 

    n_var_exact = 0 !--No exact solution 

    n_var_pressure  = n_integrated + 1 !pressure

    IF( adaptMagVort ) THEN
       n_var_additional = n_var_additional +1
       n_var_modvort    = n_integrated + n_var_additional ! (wi.wi)^0.5vorticity magnitude
    END IF
    IF( adaptNormS ) THEN
       n_var_additional = n_var_additional +1
       n_var_modSij     = n_integrated + n_var_additional ! (SijSij)^0.5
    END IF
    IF( adaptMagVel ) THEN
       n_var_additional = n_var_additional +1
       n_var_modVel     = n_integrated + n_var_additional ! (UiUi)^0.5
    END IF

    n_var = n_var_time_levels + n_var_additional !--Total number of variables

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

                   WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
    IF( dim >= 2 ) WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
    IF( dim >= 3 ) WRITE (u_variable_names(3), u_variable_names_fmt) 'Velocity_w_@t  '
    WRITE (u_variable_names(n_var_pressure), u_variable_names_fmt) 'Pressure  '
    IF( adaptMagVort ) WRITE (u_variable_names(n_var_modvort), u_variable_names_fmt) '|Wij|  '
    IF( adaptNormS )   WRITE (u_variable_names(n_var_modSij), u_variable_names_fmt)  '|Sij|  '
    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !

    !
    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt(1:dim,0) = .TRUE. !--Initially adapt on integrated variables at first time level
    !eventually adapt to mdl variables    n_var_adapt(1:dim+2,1) = .TRUE. !--After first time step adapt on  velocity and Ilm and Imm

    n_var_adapt(1:dim,1) = .TRUE. !--After first time step adapt on  velocity
	 
    IF( adaptMagVort ) n_var_adapt(n_var_modvort,1)  = .TRUE.
    IF( adaptNormS )   n_var_adapt(n_var_modSij,1 )  = .TRUE.
    

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate(1:n_integrated,0) = .TRUE. 

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var_pressure,0) = .TRUE. 
    n_var_interpolate(1:n_var_pressure,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for

    n_var_exact_soln(:,0:1) = .FALSE.

    !
    ! variables required for restart
    !
    n_var_req_restart = .FALSE.
    n_var_req_restart(1:dim)	        = .TRUE. !restart with velocities and pressure to begin with!
    n_var_req_restart(n_var_pressure)	= .TRUE. !

    ! no pressure for restart from initial file
    !n_var_req_restart(n_var_pressure ) = .TRUE.

    !
    ! setup which variables we will save the solution
    !
    n_var_save(1:n_var_pressure) = .TRUE. ! save all for restarting code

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

    Umn = 0.0_pr !set up here if mean quantities anre not zero and used in scales or equation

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
  ! read variables from input file for this user case 
  !
  SUBROUTINE  user_read_input()
    IMPLICIT NONE

  call input_real ('nu',nu,'stop', &
       ' nu: viscosity')

   call input_logical ('adaptMagVort',adaptMagVort,'stop', &
       '  adaptMagVort, Adapt on the magnitude of vorticity')

   call input_logical ('adaptNormS',adaptNormS,'stop', &
       '  adaptNormS, Adapt on the L2 of Sij')

   call input_logical ('adaptMagVel',adaptMagVel,'stop', &
       '  adaptMagVel, Adapt on the magnitude of velocity')

   Cf = 0.0_pr
   call input_real ('Cf',Cf,'default', &
       ' Cf: linear forcing coefficient')

  END SUBROUTINE  user_read_input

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


    ! There is no exact solution



  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local

    INTEGER :: i !TEST

    IF ((IC_restart .OR. (IC_from_file .AND. IC_file_fmt == 0)) ) THEN 
    !
    ! Initial conditions read from DNS data file whos name is supplied in the input file
    ! 
    !u = 0.0_pr !TESTING
     u(:,n_var_pressure) = 1.0_pr

!!$     u(:,1)=(sin(x(:,1))+2.0_pr*COS(16.0_pr*x(:,1)))*cos(8.0_pr*x(:,2))*(COS(2.0_pr*x(:,3)))
!!$     u(:,2)=(COS(x(:,1))+2.0_pr*SIN(16.0_pr*x(:,1)))*cos(4.0_pr*x(:,2))*(SIN(2.0_pr*x(:,3)))
!!$     u(:,3)=(sin(x(:,1))+2.0_pr*COS(16.0_pr*x(:,1)))*SIN(2.0_pr*x(:,2))*(COS(2.0_pr*x(:,3)))

	ELSE
	END IF
  END SUBROUTINE user_initial_conditions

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

    INTEGER :: ie, ii, shift

    !
    ! There are periodic BC conditions
    !

    !default SGS BC, can be explicitely deifined below instead of calling default BCs
    CALL SGS_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth) 

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, ii, shift

    !
    ! There are periodic BC conditions
    !
    
    !default diagonal terms of SGS BC, can be explicitely deifined below instead of calling default BCs
    IF(sgsmodel /=0 ) CALL SGS_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)

  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, ii, shift

    !
    ! There are periodic BC conditions
    !

    !default  SGS BC, can be explicitely deifined below instead of calling default BCs
    IF(sgsmodel /= 0) CALL SGS_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f
    REAL (pr), DIMENSION(ne_local) :: scl_p
    INTEGER, DIMENSION(ne_local) :: clip 

    !--Make u  divergence free
    dp = 0.0_pr
    f = div(u(:,1:dim),nlocal,j_lev,meth+4)
    clip = 1

    scl_p = MAXVAL(scl_global(1:dim)) !scale of pressure increment based on dynamic pressure
    PRINT *, 'scl_p=',scl_p
    CALL Linsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag, SCL=scl_p) !new with scaling 
!    CALL Linsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag)  !old without scaling
    u(:,1:dim) = u(:,1:dim) - grad(dp, nlocal, j_lev, meth+2)
    p = p + dp/dt

  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, meth, meth1, meth2, idim, shift
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth_in + 2
    meth2 = meth_in + 4

    !
    ! Find 1st deriviative of u. 
    !
    CALL c_diff_fast (u, du, d2u(1:ne_local, 1:nlocal, 1:dim), jlev, nlocal, meth1, 10, ne_local, 1, ne_local)


    !
    ! Find 2nd deriviative of u.  d( du ) 
    !
   !
    ! Find 2nd deriviative of u.  d( du ) 
    !
    IF ( TYPE_DB .NE. DB_TYPE_LINES ) THEN
       DO ie = 1, ne_local
          CALL c_diff_fast(du(ie,1:nlocal,1:dim), &
               d2u((ie-1)*dim+1:ie*dim,1:nlocal,1:dim), du_dummy((ie-1)*dim+1:ie*dim,1:nlocal,1:dim), &
               jlev, nlocal, meth2, 10, dim, 1, dim )
       END DO
    ELSE !db_lines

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

    END IF
    ! Now:
    ! d2u(1,:,1) = d^2 U/ dx dx
    ! d2u(1,:,2) = d^2 U/ dy dx
    ! d2u(1,:,3) = d^2 U/ dz dx
    ! d2u(2,:,1) = d^2 V/ dx dy
    ! d2u(2,:,2) = d^2 V/ dy dy
    ! d2u(2,:,3) = d^2 V/ dz dy
    ! d2u(3,:,1) = d^2 W/ dx dz
    ! d2u(3,:,2) = d^2 W/ dy dz
    ! d2u(3,:,3) = d^2 W/ dz dz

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

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth_in + 2
    meth2 = meth_in + 4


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



  FUNCTION user_rhs (u_integrated,p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie, shift, i
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)     :: dp

    !PRINT *,'user_rhs MINMAX(p) ', MINVAL( p), MAXVAL(dp)
     dp(1:ng,1:dim) = grad (p, ng, j_lev, meth+2)

    !PRINT *,'user_rhs MINMAX(dp) ', MINVAL( dp), MAXVAL(dp)
    !PRINT *,'user_rhs MINMAX(u_integrated) ', MINVAL( u_integrated), MAXVAL(u_integrated)

    CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, 1, 11, ne, 1, ne) !derivatives are calculated even for SGS terms

    !PRINT *,'user_rhs MINMAX(du) ', MINVAL( du), MAXVAL(du)

    !--Form right hand side of Navier-Stokes equations
    IF (dim==2) THEN
       PRINT *,'Dim=2 not yet supported in this case...Exiting...'
       STOP
       DO ie = 1, 2
          shift=(ie-1)*ng
          !CALL c_diff_fast(u_integrated(shift+1:shift+ng), du, d2u, j_lev, ng, 1, 11, 1, 1, 1)
          user_rhs(shift+1:shift+ng) = - (u_integrated(:,1)+Umn(1))*du(ie,:,1) - &
               (u_integrated(:,2)+Umn(2))*du(ie,:,2) + nu*SUM(d2u(ie,:,:),2) - dp(:,ie) + Cf*u_integrated(:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng
          !CALL c_diff_fast(u_integrated(shift+1:shift+ng), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
          user_rhs(shift+1:shift+ng) = - (u_integrated(:,1)+Umn(1))*du(ie,:,1) - (u_integrated(:,2)+Umn(2))*du(ie,:,2) - &
               (u_integrated(:,3)+Umn(3))*du(ie,:,3) &
               + nu*SUM(d2u(ie,:,:),2) - dp(:,ie) + Cf*u_integrated(:,ie)

          !PRINT *,'user_rhs ie MINMAX(user_rhs(shift+1:shift+ng))', ie, &
          !  MINVAL( user_rhs(shift+1:shift+ng)), MAXVAL(user_rhs(shift+1:shift+ng))

       END DO

       IF(sgsmodel /= 0) CALL SGS_rhs (user_rhs, u_integrated, du, d2u)

    END IF


    !--Set operator on boundaries
    IF(SUM(nbnd) /= 0) CALL user_algebraic_BC_rhs (user_rhs, ne, ng, j_lev)
  
END FUNCTION user_rhs


  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..

    IF ( TYPE_DB .NE. DB_TYPE_LINES )THEN 
       ! find 1st and 2nd deriviative of u and
       CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 11, ne , 1, ne )

       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast(u_prev, du(ne+1:2*ne,:,:), du_dummy(1:ne,:,:), j_lev, ng, meth, 10, ne , 1, ne )

    ELSE !db_lines

       ! Load u and u_prev_timestep in to db
       ! update the db from u
       ! u(:, mn_var:mx_var) -> db%u(db_offset:mx_var-mn_var+1)
       ! db_offset = 1 
       CALL update_db_from_u(  u       , ng ,ne  , 1, ne, 1  ) !Load u
       CALL update_db_from_u(  u_prev , ng ,ne  , 1, ne, ne+1  ) !Load u_prev offset in db by ne+1

       ! find 1st and 2nd deriviative of u and
       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast_db(du, d2u, j_lev, ng, meth, 11, 2*ne,&
            1,   &  ! MIN(mn_varD,mn_varD2)
            2*ne,&  ! MAX(mx_varD,mx_varD2)
            1,   &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
            2*ne,&  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
            1 ,  &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
            dim   )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.


    END IF
    !CALL c_diff_fast_db(du_b, du_b, j_lev, ng, meth, 10, ne, 1, ne) !find 1st derivative u_b

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng

          !CALL c_diff_fast(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = - (u_prev(:,1)+Umn(1))*du(ie,:,1) - &
               (u_prev(:,2)+Umn(2))*du(ie,:,2) + &
               nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) &
                              + Cf*u(:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng

          !CALL c_diff_fast(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = - (u_prev(:,1)+Umn(1))*du(ie,:,1) - &
               (u_prev(:,2)+Umn(2))*du(ie,:,2) &
               - (u_prev(:,3)+Umn(3))*du(ie,:,3) + nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) &
               - u(:,3)*du(ne+ie,:,3) + Cf*u(:,ie)
       END DO
       
       IF(sgsmodel /= 0) CALL SGS_Drhs (user_Drhs, u, u_prev, du, d2u, meth)

    END IF
  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift,shiftIlm,shiftImm
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.

    CALL c_diff_fast(u_prev_timestep, du_prev_timestep, du_dummy, j_lev, ng, meth, 10, ne, 1, ne)

    !
    ! does not rely on u so we can call it once here
    !
    shift = 0 !tmp
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 11)

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng

          !CALL c_diff_diag(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift+1:shift+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
               (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) + nu*SUM(d2u,2) + Cf

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - du_prev_timestep(ie,:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng
          !PRINT *,'CAlling c_diff_diag from user_Drhs_diag()'
          !CALL c_diff_diag(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift+1:shift+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
               (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) - &
               (u_prev_timestep(2*ng+1:3*ng)+Umn(3))*du(:,3) + nu*SUM(d2u,2) + Cf

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - du_prev_timestep(ie,:,ie)

       END DO
       IF(sgsmodel /= 0) CALL SGS_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    END IF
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
    CHARACTER (LEN=256)  :: filename
    ! CHARACTER (LEN=256)             :: file_out
    INTEGER outputfileUNIT, idim
    REAL (pr) :: area !area of domain to normalize dA
    REAL (pr) :: ttke
    INTEGER count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
    LOGICAL , SAVE :: start = .TRUE.
    REAL (pr), DIMENSION (1:nwlt,6) :: S_ij 
    REAL (pr), DIMENSION (1:nwlt) :: Smod 
    REAL (pr) :: resolved_diss_av, KE_av, Cf0
    REAL (pr) :: lambda, uprime, duprime, Ret, t_eddy_turnover
	REAL (pr), DIMENSION (nwlt,2) :: utst
    REAL (pr), DIMENSION (1:nwlt,dim) :: dv, d2v
	INTEGER :: i
	REAL (pr) :: A, B
  
    
    !USER may define additional statistics ouutput here.

    Smod = 0.0_pr
    DO idim = 1,dim
       Smod = Smod+u(:,idim)**2
    END DO
    uprime =SQRT(SUM( dA*Smod)/sumdA/3.0_pr)
    KE_av = 0.5_pr*SUM( dA*Smod)/sumdA

    CALL Sij( u(1:nwlt,1:dim) ,nwlt, S_ij(:,1:6), Smod, .FALSE. )
    !S_ij=1.0_pr

    resolved_diss_av = SUM( dA*nu* Smod**2 )/sumdA
    Smod = 0.0_pr
    DO idim = 1,dim
       Smod = Smod+S_ij(:,idim)**2
    END DO
    duprime =SQRT(SUM( dA*Smod)/sumdA/3.0_pr)
    lambda = uprime/duprime
    Ret = uprime * lambda / nu
    t_eddy_turnover = uprime**2/resolved_diss_av

    Cf0= 0.5*resolved_diss_av/KE_av
    WRITE(*,'(" ")')
    WRITE(*,'("****************** Turbulence Statistics on the Fly *******************")')
    WRITE(*,'("*  Re_taylor=",E12.5," t_eddy_turnover=",E12.5," t=",E12.5," *")') Ret,t_eddy_turnover,t
    WRITE(*,'("*  <DISS>=",E12.5," <KE>=",E12.5," <Cf>=",E12.5,12x,"*")') resolved_diss_av, KE_av, Cf0
    WRITE(*,'("***********************************************************************")')
    WRITE(*,'(" ")')
    PRINT *, 'Re_taylor=',Ret

    ! Derivative in x
	A=0.0_pr
	B=1.0_pr
	DO idim = 1, dim
      utst(:,1)=A*sin(x(:,idim))+B
	  CALL c_diff_fast (utst(:,1), dv, d2v, j_lev, nwlt ,1, 11, 1, 1, 1)
      WRITE(*,'("idim=",I2," DIFF sin(x)):",$)') idim
	  DO i=1,dim
	     IF(i==idim) THEN
   	        WRITE(*,'(1x,E12.5,$)')  MAXVAL(ABS(dv(:,i)-A*cos(x(:,idim))))
         ELSE
  	        WRITE(*,'(1x,E12.5,$)')  MAXVAL(ABS(dv(:,i)))
         END IF
      END DO
	  WRITE(*,'(" ")')	
      WRITE(*,'("idim=",I2," DIFF2 sin(x)):",$)') idim
	  DO i=1,dim
	     IF(i==idim) THEN
   	        WRITE(*,'(1x,E12.5,$)')  MAXVAL(ABS(d2v(:,i)+A*sin(x(:,idim))))
         ELSE
  	        WRITE(*,'(1x,E12.5,$)')  MAXVAL(ABS(d2v(:,i)))
         END IF
      END DO
	  WRITE(*,'(" ")')	
    END DO
    PAUSE 'in user_stats'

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
    REAL(pr) tmp(nwlt,6) !tmp for vorticity

    
    IF( flag == 1 ) THEN ! only in main time int loop, not initial adaptation
       ! Calculate the magnitude vorticity
       IF( adaptMagVort ) THEN 
          CALL cal_vort (u(:,n0:n0+dim-1), tmp(:,1:3), nwlt)
          u(:,n_var_modvort) = SQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
       END IF

       ! Calculate the magnitude of Sij (sqrt(SijSij) )
       ! s(:,1) = s_11
       ! s(:,2) = s_22
       ! s(:,3) = s_33
       ! s(:,4) = s_12
       ! s(:,5) = s_13
       ! s(:,6) = s_23
       IF( adaptNormS ) THEN
          CALL Sij( u(:,1:dim) ,nwlt, tmp(:,1:6), u(:,n_var_modSij), .TRUE. )
       END IF

       ! Calculate the magnitude of velocity
       IF( adaptMagVel ) THEN 
          u(:,n_var_modvel) = 0.5_pr*(u(:,1)**2.0_pr + u(:,2)**2.0_pr + u(:,3)**2.0_pr )
       END IF

    END IF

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
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) ) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SQRT ( SUM( (u_loc(1:nlocal,ie_index)**2) )/nlocal  )
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SQRT ( SUM( (u_loc(1:nlocal,ie_index)**2)*dA )/ sumdA  )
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
          tmp = MAXVAL(scl(1:dim)) !this is statistically equivalent to velocity vector length
          scl(1:dim) = tmp
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          tmp = SQRT(SUM( scl(1:dim)**2 ) ) !now velocity vector length, rather than individual component
          scl(1:dim) = tmp
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SQRT(SUM( scl(1:dim)**2 ) ) !now velocity vector length, rather than individual component
          scl(1:dim) = tmp
       END IF
       !
       ! Print out new scl
       !
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the nois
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

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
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
    
    DO i = 1, nwlt
       cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i)
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO
    
  END SUBROUTINE user_cal_cfl
  
  SUBROUTINE  user_sgs_force ( u, nlocal)
    IMPLICIT NONE
    
    INTEGER,                         INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u
    
    !default SGS_force, can be explicitely deifined below instead of calling default SGS_force
    IF(sgsmodel /= 0) CALL sgs_force ( u, nlocal)
    
  END SUBROUTINE user_sgs_force

END MODULE user_case





