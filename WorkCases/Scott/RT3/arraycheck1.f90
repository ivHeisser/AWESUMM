        IMPLICIT NONE
        INTEGER :: i, j, k, m, N, t, ts
        REAL (8), ALLOCATABLE, DIMENSION(:,:,:,:) :: myarrayfast, myarrayslow
        REAL (8), ALLOCATABLE, DIMENSION(:,:,:) :: myarray1, myarray2, myarray3
        REAL (4)  :: t1, t2, t3, t4, t5, t6

        N=100
        ts=100
        ALLOCATE(myarrayfast(N,N,N,3))
        ALLOCATE(myarrayslow(3,N,N,N))
        ALLOCATE(myarray1(N,N,N))
        ALLOCATE(myarray2(N,N,N))
        ALLOCATE(myarray3(N,N,N))

        DO i=1,N
          DO j=1,N
             DO k=1,N
               DO m=1,3
                myarrayfast(i,j,k,m)=REAL(m)*REAL(i)/REAL(N)+REAL(j)/REAL(m)*REAL(N)+REAL(k)**(-REAL(m))
               END DO
             END DO
          END DO
        END DO

        DO m=1,3
          myarrayslow(m,:,:,:)=myarrayfast(:,:,:,m)
        END DO
        myarray1(:,:,:)=myarrayfast(:,:,:,1)
        myarray2(:,:,:)=myarrayfast(:,:,:,2)
        myarray3(:,:,:)=myarrayfast(:,:,:,3)


!        PRINT *, MAXVAL(myarray), MAXLOC(myarray), SIZE(myarray)

        CALL CPU_TIME (t1)

        DO t=1,ts
           CALL samplesub(myarrayfast(:,:,:,1),N)
           CALL samplesub(myarrayfast(:,:,:,2),N)
           CALL samplesub(myarrayfast(:,:,:,3),N)
!           PRINT *, t, MAXVAL(myarray), MAXLOC(myarray), SIZE(myarray)
        END DO

        CALL CPU_TIME (t2)

        PRINT *,'CPU TIME fast:  ', t2-t1

        CALL CPU_TIME (t3)

        DO t=1,ts
           CALL samplesub(myarrayslow(1,:,:,:),N)
           CALL samplesub(myarrayslow(2,:,:,:),N)
           CALL samplesub(myarrayslow(3,:,:,:),N)
!           PRINT *, t, MAXVAL(myarray), MAXLOC(myarray), SIZE(myarray)
        END DO

        CALL CPU_TIME (t4)

        PRINT *,'CPU TIME slow:  ', t4-t3

        CALL CPU_TIME (t5)

        DO t=1,ts
           CALL samplesub(myarray1(:,:,:),N)
           CALL samplesub(myarray2(:,:,:),N)
           CALL samplesub(myarray3(:,:,:),N)
        END DO

        CALL CPU_TIME (t6)

        PRINT *,'CPU TIME seperate:  ', t6-t5

        PRINT *, 'MAX ERROR 1:   ', MAXVAL(ABS(myarrayfast(:,:,:,1)-myarrayslow(1,:,:,:)))
        PRINT *, 'MAX ERROR 2:   ', MAXVAL(ABS(myarrayfast(:,:,:,2)-myarrayslow(2,:,:,:)))
        PRINT *, 'MAX ERROR 3:   ', MAXVAL(ABS(myarrayfast(:,:,:,3)-myarrayslow(3,:,:,:)))

        PRINT *, 'MAX ERROR 4:   ', MAXVAL(ABS(myarrayfast(:,:,:,1)-myarray1(:,:,:)))
        PRINT *, 'MAX ERROR 5:   ', MAXVAL(ABS(myarrayfast(:,:,:,2)-myarray2(:,:,:)))
        PRINT *, 'MAX ERROR 6:   ', MAXVAL(ABS(myarrayfast(:,:,:,3)-myarray3(:,:,:)))


        CONTAINS
           SUBROUTINE samplesub(u,nsize)
              INTEGER, INTENT(IN) :: nsize
              REAL (8), DIMENSION(nsize,nsize,nsize), INTENT(INOUT) :: u
              REAL (8), DIMENSION(nsize,nsize,nsize) :: utemp
              INTEGER i, j, k
              DO i=1,N
                DO j=1,N
                   DO k=1,N
                      utemp(i,j,k)=u(k,i,j)+REAL(i)/2.0+REAL(j)/2.0-REAL(k)
                   END DO
                END DO
              END DO
              u=utemp
           END SUBROUTINE samplesub
        END
