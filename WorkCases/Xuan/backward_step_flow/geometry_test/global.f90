MODULE global
  IMPLICIT NONE
  INTEGER, PARAMETER :: pr = KIND (1.0d0)
  INTEGER, PARAMETER :: dim = 2
  REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: x

  CONTAINS 
  FUNCTION user_mapping (nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping
    INTEGER :: i


    ! forward step params
    COMPLEX (pr), DIMENSION(nlocal) :: z, z1, t, w
    COMPLEX (pr) :: q

    REAL (pr), PARAMETER :: PI = 3.14159265358979323846_pr

    user_mapping(:,1:dim) = x(:,1:dim)

    q = (0.8_pr, 0.0_pr)

!    IF( dim < 2 ) THEN
!       IF(par_rank .EQ. 0) PRINT *, 'User coordinate system requires at least 2D'
!       STOP
!    END IF

    DO i = 1, nlocal
       ! forward step
       z(i) = CMPLX(x(i, 1), x(i, 2))
       z1(i) = EXP(z(i))
       t(i) = SQRT((z1(i) - 1.0_pr)/(z1(i) - q**2))
       !w(i) = ATANH(t(i)) - ATANH(q*t(i))/q
       w(i) = 0.5_pr * ( LOG(1.0_pr + t(i)) - LOG(1.0_pr - t(i)) ) - 0.5_pr * ( LOG(1.0_pr+q*t(i) ) - LOG( 1.0_pr-q*t(i) ))/q
       user_mapping(i, 1) = -REAL(w(i))
       user_mapping(i, 2) = AIMAG(w(i))
    END DO

  END FUNCTION user_mapping
   
END MODULE global
