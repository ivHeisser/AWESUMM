        IMPLICIT NONE
        INTEGER :: i, j, k, m, N, t, ts
        REAL (8), ALLOCATABLE, DIMENSION(:,:,:,:) :: myarray
        REAL (4)  :: t1, t2

        CALL CPU_TIME (t1)
        N=100
        ts=100
        ALLOCATE(myarray(3,N,N,N))


        DO i=1,N
          DO j=1,N
             DO k=1,N
               DO m=1,3
                myarray(m,i,j,k)=REAL(m)*REAL(i)/REAL(N)+REAL(j)/REAL(m)*REAL(N)+REAL(k)**(-REAL(m))
               END DO
             END DO
          END DO
        END DO

!        PRINT *, MAXVAL(myarray), MAXLOC(myarray), SIZE(myarray)

        DO t=1,ts
           CALL samplesub(myarray(1,:,:,:),N)
           CALL samplesub(myarray(2,:,:,:),N)
           CALL samplesub(myarray(3,:,:,:),N)
!           PRINT *, t, MAXVAL(myarray), MAXLOC(myarray), SIZE(myarray)
        END DO

        CALL CPU_TIME (t2)

        PRINT *,'CPU TIME:  ', t2-t1

        CONTAINS
           SUBROUTINE samplesub(u,nsize)
              INTEGER, INTENT(IN) :: nsize
              REAL (8), DIMENSION(nsize,nsize,nsize), INTENT(INOUT) :: u
              REAL (8), DIMENSION(nsize,nsize,nsize) :: utemp
              INTEGER i, j, k
              DO i=1,N
                DO j=1,N
                   DO k=1,N
                      utemp(i,j,k)=u(k,i,j)
                   END DO
                END DO
              END DO
              u=utemp
           END SUBROUTINE samplesub
        END
