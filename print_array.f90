MODULE print_array
  USE sizes
  USE wlt_vars
  USE share_kry
  USE precision
  USE parallel
  USE error_handling
  USE variable_mapping
  USE util_mod

  PUBLIC :: &
    PRINT_MINMAX_ARRAY, &
    PRINT_MINMAX_ARRAY_1D_ANY,       &
    PRINT_MINMAX_ARRAY_2D, &
    PRINT_MINMAX_ARRAY_2D_ANY, &
    NO_CHECK_NAN
CONTAINS
  SUBROUTINE PRINT_MINMAX_ARRAY(A, S, MinA_opt, MaxA_opt, NO_CHECK_NAN)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT(IN)              :: A
    REAL (pr),                   INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr) :: MinA, MaxA
    LOGICAL, OPTIONAL, INTENT(IN) :: NO_CHECK_NAN
    CHARACTER(LEN=*), INTENT(IN)  :: S
    CALL MIN_MAX_ARR(A, nwlt, MinA, MaxA)
    IF (PRESENT(MinA_opt)) MinA_opt=MinA
    IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
    IF (par_rank.EQ.0) PRINT*, '    ', S, MinA, MaxA
    IF (NOTPRESENT(NO_CHECK_NAN)) CALL CHECK_NAN_ARR(A)
  END SUBROUTINE PRINT_MINMAX_ARRAY

  SUBROUTINE PRINT_MINMAX_ARRAY_1D_ANY(A, S, nrows, MinA_opt, MaxA_opt, NO_CHECK_NAN)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nrows),           INTENT(IN)              :: A
    REAL (pr), DIMENSION (MAX(1,INT(nrows/nwlt))), INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (MAX(1,INT(nrows/nwlt)))                          :: MinA, MaxA
    CHARACTER(LEN=*),  INTENT(IN) :: S
    INTEGER,           INTENT(IN) :: nrows
    LOGICAL, OPTIONAL, INTENT(IN) :: NO_CHECK_NAN
    INTEGER :: ie, shift, nlocal
    nlocal = MIN(nwlt,nrows)
    IF (par_rank.EQ.0) PRINT*, '    ',S, ' nlocal=', nlocal
    DO ie = 1, INT(nrows/nlocal)
      shift = (ie-1)*nlocal
      CALL MIN_MAX_ARR(A(shift+1:shift+nlocal), nlocal, MinA(ie), MaxA(ie))
      IF (PRESENT(MinA_opt)) MinA_opt=MinA
      IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
      IF (par_rank.EQ.0 .AND. ie.GE.n_integrated) THEN
        WRITE(*,"(4x,i2,2x,A17,A6,E12.5,A6,E12.5)") ie, u_variable_names(ie), 'Min=', MinA(ie), 'Max=', MaxA(ie)
      ELSE
        IF (par_rank.EQ.0) WRITE(*,"(4x,i2,2x,A6,E12.5,A6,E12.5)") ie,  'Min=', MinA(ie), 'Max=', MaxA(ie)
      END IF
      IF (NOTPRESENT(NO_CHECK_NAN)) CALL CHECK_NAN_ARR(A(shift+1:shift+nlocal))
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_1D_ANY

  SUBROUTINE PRINT_MINMAX_ARRAY_2D(A, S, MinA_opt, MaxA_opt, NO_CHECK_NAN)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: A
    REAL (pr), DIMENSION (n_integrated),      INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (n_integrated)                  :: MinA, MaxA
    CHARACTER(LEN=*),  INTENT(IN) :: S
    LOGICAL, OPTIONAL, INTENT(IN) :: NO_CHECK_NAN
    INTEGER ::ie
    IF (par_rank.EQ.0) PRINT*, '    ',S
    DO ie =1,n_integrated
      CALL MIN_MAX_ARR(A(:,ie), nwlt, MinA(ie), MaxA(ie))
      IF (PRESENT(MinA_opt)) MinA_opt=MinA
      IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
      IF (par_rank.EQ.0) WRITE(*,"(4x,i2,2x,A17,A6,E12.5,A6,E12.5)"), ie, u_variable_names(ie), 'Min=', MinA(ie), 'Max=', MaxA(ie)
      IF (NOTPRESENT(NO_CHECK_NAN)) CALL CHECK_NAN_ARR(A(:,ie))
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_2D

  SUBROUTINE PRINT_MINMAX_ARRAY_2D_ANY(A, S, ncolumn, MinA_opt, MaxA_opt, NO_CHECK_NAN)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ncolumn), INTENT(IN)               :: A
    REAL (pr), DIMENSION (ncolumn),      INTENT(INOUT), OPTIONAL  :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (ncolumn) :: MinA, MaxA
    CHARACTER(LEN=*),  INTENT(IN) :: S
    INTEGER,           INTENT(IN) :: ncolumn
    LOGICAL, OPTIONAL, INTENT(IN) :: NO_CHECK_NAN
    INTEGER ::ie
    IF (par_rank.EQ.0) PRINT*, '    ',S
    DO ie =1,ncolumn
      CALL MIN_MAX_ARR(A(:,ie), nwlt, MinA(ie), MaxA(ie))
      IF (PRESENT(MinA_opt)) MinA_opt=MinA
      IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
      IF (par_rank.EQ.0.AND.ncolumn< n_integrated) WRITE(*,"(4x,i2,2x,A6,E12.5,A6,E12.5)"), ie, 'Min=', MinA(ie), 'Max=', MaxA(ie)
      IF (par_rank.EQ.0.AND.ncolumn>=n_integrated) WRITE(*,"(4x,i2,2x,A17,A6,E12.5,A6,E12.5)"), ie, u_variable_names(ie), 'Min=', MinA(ie), 'Max=', MaxA(ie)
      IF (NOTPRESENT(NO_CHECK_NAN)) CALL CHECK_NAN_ARR(A(:,ie))
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_2D_ANY


  SUBROUTINE PRINT_MINMAX_ARRAY_FACE (A, S, ncolumn, MinA_opt, MaxA_opt, NO_CHECK_NAN)
    USE wlt_trns_util_mod
    IMPLICIT NONE
    INTEGER,                             INTENT(IN) :: ncolumn
    CHARACTER(LEN=*),                    INTENT(IN) :: S
    REAL (pr), DIMENSION (nwlt,ncolumn), INTENT(IN) :: A
    REAL (pr), DIMENSION (ncolumn,2*dim),INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (ncolumn,2*dim) :: MinA, MaxA
    LOGICAL, OPTIONAL, INTENT(IN) :: NO_CHECK_NAN
    INTEGER :: face_type, nloc, shift, ie, i
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (dim) :: face
    INTEGER, DIMENSION (nwlt) :: iloc
    INTEGER, DIMENSION (2*dim):: face_exist
    CHARACTER(LEN=10), DIMENSION(6):: name_face = (/'left','right','bottom','top','behind','front'/)
    IF (PRESENT(MinA_opt)) THEN
      MinA = MinA_opt
    ELSE
      MinA=1.0E+20_pr
    END IF

    IF (PRESENT(MaxA_opt)) THEN
      MaxA = MaxA_opt
    ELSE
      MaxA=-1.0E+20_pr
    END IF

    face_exist = 0
    IF (par_rank.EQ.0) PRINT*, '    ',S, ', ncolumns=', ncolumn, ', shape=',SHAPE(A)
    i_p_face(0) = 1
    DO i=1,dim
      i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
      IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
        CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
        DO i=1,2*dim
          IF(face(INT((i+1)/2))==(-1)**i) THEN
            IF (nloc>0) face_exist(i) = 1
            DO ie = 1, ncolumn
              CALL MIN_MAX_ARR(A(iloc(1:nloc),ie), nloc, MinA(ie,i), MaxA(ie,i), isMinMaxDef=.TRUE.)
              IF (ISPRESENT(NO_CHECK_NAN)) CALL CHECK_NAN_ARR(A(iloc(1:nloc),ie))
            END DO
          END IF
        END DO
      END IF
    END DO
    CALL parallel_vector_sum(INTEGER = face_exist, LENGTH = 2*dim)
    DO ie=1,ncolumn
      ! IF(par_rank.EQ.0) PRINT*, '    ie=', ie, u_variable_names(ie)
      DO i=1,2*dim
        IF(par_rank==0.AND.face_exist(i)>0) &
          WRITE(*,"(5x,A20,1x,A6,A1,2x,A6,E12.5,A6,E12.5)") u_variable_names(ie), name_face(i), ':', ' Min=',MinA(ie,i),' Max=',MaxA(ie,i)
      END DO
    END DO

    IF (PRESENT(MinA_opt)) MinA_opt = MinA
    IF (PRESENT(MaxA_opt)) MaxA_opt = MaxA
  END SUBROUTINE PRINT_MINMAX_ARRAY_FACE

  SUBROUTINE NO_CHECK_NAN(A,S)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN):: A
    CHARACTER(LEN=*), INTENT(IN) :: S
    INTEGER :: ie
    IF (par_rank.EQ.0) PRINT*, S
    DO ie=1,n_integrated
      CALL CHECK_NAN_ARR(A(:,ie))
    END DO
  END SUBROUTINE NO_CHECK_NAN

  SUBROUTINE CHECK_NAN_ARR(A)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: A(:)
    INTEGER :: i
    DO i = 1,SIZE(A)
      IF (ISNAN(A(i)) .OR. A(i).EQ.A(i)+1) THEN
        PRINT*,'NAN i=', i, A(i)
        STOP
      END IF
    END DO
  END SUBROUTINE CHECK_NAN_ARR

  SUBROUTINE MIN_MAX_ARR(A, nlocal, MinA, MaxA, isMinMaxDef)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nlocal), INTENT (IN)   :: A
    REAL (pr),                     INTENT (INOUT):: MaxA, MinA
    INTEGER,                       INTENT (IN)   :: nlocal
    LOGICAL, OPTIONAL,             INTENT (IN)   :: isMinMaxDef
    IF (PRESENT(isMinMaxDef)) THEN
      MinA = MIN(MinA, MINVAL(A(:)))
      MaxA = MAX(MaxA, MAXVAL(A(:)))
    ELSE
      MinA = MINVAL(A(:))
      MaxA = MAXVAL(A(:))
    END IF
    ! print*,'A in minmax nlocal=', nlocal,A(:)
    CALL parallel_global_sum( REALMINVAL=MinA )
    CALL parallel_global_sum( REALMAXVAL=MaxA )
  END SUBROUTINE MIN_MAX_ARR

END MODULE print_array
