MODULE print_array
  USE sizes
  USE share_kry
  USE precision
  USE parallel
  USE error_handling

  PUBLIC :: &
    PRINT_MINMAX_ARRAY, &
    PRINT_MINMAX_ARRAY_1D_ANY,       &
    PRINT_MINMAX_ARRAY_2D, &
    PRINT_MINMAX_ARRAY_2D_ANY, &
    CHECK_NAN
CONTAINS
  SUBROUTINE PRINT_MINMAX_ARRAY(A,S)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt):: A
    REAL (pr):: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN):: S
    INTEGER:: i
    MinA = MINVAL(A)
    MaxA = MAXVAL(A)
    CALL parallel_global_sum( REALMINVAL=MinA )
    CALL parallel_global_sum( REALMAXVAL=MaxA )
    IF (par_rank.EQ.0) PRINT*, S
    IF (par_rank.EQ.0) PRINT*, MinA, MaxA
    DO i = 1,nwlt
      IF (ISNAN(A(i)).OR.A(i).EQ.A(i)+1) THEN
        PRINT*,'NAN i=',i, A(i)
        STOP
      END IF
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY

  SUBROUTINE PRINT_MINMAX_ARRAY_1D_ANY(A,S,nrows)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nrows):: A
    REAL (pr):: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN):: S
    INTEGER:: nrows, i, j, shift

    IF (par_rank.EQ.0) PRINT*, S
    DO i = 1, INT(nrows/nwlt)
      shift = (i-1)*nwlt
      MinA = MINVAL(A(shift+1:shift+nwlt))
      MaxA = MAXVAL(A(shift+1:shift+nwlt))
      CALL parallel_global_sum( REALMINVAL=MinA )
      CALL parallel_global_sum( REALMAXVAL=MaxA )
      IF (par_rank.EQ.0) PRINT*, 'ie=',i, ', Min=',MinA,', Max=', MaxA
      DO j = 1,nwlt
        IF (ISNAN(A(shift+j)).OR.A(shift+j).EQ.A(shift+j)+1) THEN
          PRINT*,'NAN column=',i,' row', j ,A(j*i)
          STOP
        END IF
      END DO
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_1D_ANY

  SUBROUTINE PRINT_MINMAX_ARRAY_2D(A,S)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ne):: A
    REAL (pr):: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN):: S
    INTEGER ::i,j

    DO i =1,ne
      MinA = MINVAL(A(:,i))
      MaxA = MAXVAL(A(:,i))
      CALL parallel_global_sum( REALMINVAL=MinA )
      CALL parallel_global_sum( REALMAXVAL=MaxA )
      IF (par_rank.EQ.0) PRINT*, S
      IF (par_rank.EQ.0) PRINT*, i, MinA, MaxA
      DO j = 1,nwlt
        IF (ISNAN(A(j,i)).OR.A(j,i).EQ.A(j,i)+1) THEN
          PRINT*,'NAN j=',j, A(j,i)
          STOP
        END IF
      END DO
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_2D

  SUBROUTINE PRINT_MINMAX_ARRAY_2D_ANY(A,S,ncolumn)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ncolumn):: A
    REAL (pr):: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN):: S
    INTEGER ::i, j, ncolumn
    IF (par_rank.EQ.0) PRINT*, S
    DO i =1,ncolumn
      MinA = MINVAL(A(:,i))
      MaxA = MAXVAL(A(:,i))
      CALL parallel_global_sum( REALMINVAL=MinA )
      CALL parallel_global_sum( REALMAXVAL=MaxA )
      IF (par_rank.EQ.0) PRINT*, i, MinA, MaxA
      DO j = 1,nwlt
        IF (ISNAN(A(j,i)).OR.A(j,i).EQ.A(j,i)+1) THEN
          PRINT*,'NAN j=',j, A(j,i)
          STOP
        END IF
      END DO
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_2D_ANY

  SUBROUTINE CHECK_NAN(A,S)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ne):: A
    CHARACTER(LEN=*), INTENT(IN):: S
    IF (par_rank.EQ.0) PRINT*, S
    IF (ANY(A.EQ.A+1.0_pr)) THEN
      PRINT*,'NAN value in ',S
      STOP
    END IF
  END SUBROUTINE CHECK_NAN
END MODULE print_array
