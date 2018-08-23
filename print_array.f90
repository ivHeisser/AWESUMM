MODULE print_array
  USE sizes
  USE wlt_vars
  USE share_kry
  USE precision
  USE parallel
  USE error_handling
  USE variable_mapping

  PUBLIC :: &
    PRINT_MINMAX_ARRAY, &
    PRINT_MINMAX_ARRAY_1D_ANY,       &
    PRINT_MINMAX_ARRAY_2D, &
    PRINT_MINMAX_ARRAY_2D_ANY, &
    CHECK_NAN
CONTAINS
  SUBROUTINE PRINT_MINMAX_ARRAY(A, S, MinA_opt, MaxA_opt)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT(IN)              :: A
    REAL (pr),                   INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr) :: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN) :: S
    IF (par_rank.EQ.0) PRINT*, S
    CALL MAX_ARR(A, nwlt, MaxA, MinA)
    IF (PRESENT(MinA_opt)) MinA_opt=MinA
    IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
    IF (par_rank.EQ.0) PRINT*, MinA, MaxA
    CALL CHECK_NAN_ARR(A)
  END SUBROUTINE PRINT_MINMAX_ARRAY

  SUBROUTINE PRINT_MINMAX_ARRAY_1D_ANY(A, S, nrows, MinA_opt, MaxA_opt)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nrows),           INTENT(IN)              :: A
    REAL (pr), DIMENSION (INT(nrows/nwlt)), INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (INT(nrows/nwlt))                          :: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN) :: S
    INTEGER,          INTENT(IN) :: nrows
    INTEGER :: ie, shift

    IF (par_rank.EQ.0) PRINT*, S
    DO ie = 1, INT(nrows/nwlt)
      shift = (ie-1)*nwlt
      CALL MAX_ARR(A(shift+1:shift+nwlt), nwlt, MaxA(ie), MinA(ie))
      IF (PRESENT(MinA_opt)) MinA_opt=MinA
      IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
      IF (par_rank.EQ.0) PRINT*, 'ie=', ie, u_variable_names(ie), ', Min=', MinA(ie), ', Max=', MaxA(ie)
      CALL CHECK_NAN_ARR(A(shift+1:shift+nwlt))
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_1D_ANY

  SUBROUTINE PRINT_MINMAX_ARRAY_2D(A, S, MinA_opt, MaxA_opt)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: A
    REAL (pr), DIMENSION (ne),      INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (ne)                  :: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN):: S
    INTEGER ::ie
    IF (par_rank.EQ.0) PRINT*, S
    DO ie =1,ne
      CALL MAX_ARR(A(:,ie), nwlt, MaxA(ie), MinA(ie))
      IF (PRESENT(MinA_opt)) MinA_opt=MinA
      IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
      IF (par_rank.EQ.0) PRINT*, ie, u_variable_names(ie), MinA(ie), MaxA(ie)
      CALL CHECK_NAN_ARR(A(:,ie))
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_2D

  SUBROUTINE PRINT_MINMAX_ARRAY_2D_ANY(A, S, ncolumn, MinA_opt, MaxA_opt)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ncolumn), INTENT(IN) :: A
    REAL (pr), DIMENSION (ncolumn),           INTENT(INOUT), OPTIONAL  :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION (ncolumn) :: MinA, MaxA
    CHARACTER(LEN=*), INTENT(IN) :: S
    INTEGER,          INTENT(IN) ::ncolumn
    INTEGER ::ie
    IF (par_rank.EQ.0) PRINT*, S
    DO ie =1,ncolumn
      CALL MAX_ARR(A(:,ie), nwlt, MaxA(ie), MinA(ie))
      IF (PRESENT(MinA_opt)) MinA_opt=MinA
      IF (PRESENT(MaxA_opt)) MaxA_opt=MaxA
      IF (par_rank.EQ.0.AND.ncolumn< ne) PRINT*, ie, MinA(ie), MaxA(ie)
      IF (par_rank.EQ.0.AND.ncolumn>=ne) PRINT*, ie, u_variable_names(ie), MinA(ie), MaxA(ie)
      CALL CHECK_NAN_ARR(A(:,ie))
    END DO
  END SUBROUTINE PRINT_MINMAX_ARRAY_2D_ANY


  SUBROUTINE PRINT_MINMAX_ARRAY_FACE (A, S, ncolumn, MinA_opt, MaxA_opt)
    USE wlt_trns_util_mod
    IMPLICIT NONE
    INTEGER,                             INTENT(IN) :: ncolumn
    REAL (pr), DIMENSION (nwlt,ncolumn), INTENT(IN) :: A
    CHARACTER(LEN=*),                    INTENT(IN) :: S
    REAL (pr), DIMENSION(ncolumn),       INTENT(INOUT), OPTIONAL :: MinA_opt, MaxA_opt
    REAL (pr), DIMENSION(ncolumn) :: MinA, MaxA
    INTEGER :: face_type, nloc, shift, ie, i
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    IF (par_rank.EQ.0) PRINT*, S, ', ncolumns=', ncolumn, ', shape=',SHAPE(A)
    i_p_face(0) = 1
    DO i=1,dim
      i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO ie = 1, ncolumn
      IF(par_rank.EQ.0) PRINT*, ' ie=', ie, u_variable_names(ie)
      shift = nwlt*(ie-1)
      !--Go through all Boundary points that are specified
      DO face_type = 0, 3**dim - 1
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(par_rank.EQ.0) PRINT*,' nloc=',nloc, 'face_type=',face_type
          IF(nloc > 0 ) THEN
            CALL MAX_ARR(A(iloc(1:nloc),ie), nloc, MaxA(ie), MinA(ie))
            IF(par_rank.EQ.0) PRINT*,'test:',' Min=',MinA(ie),' Max=',MaxA(ie)
            ! CALL MAX_ARR(A(iloc,ie), nloc, MaxA(ie), MinA(ie))

            ! MinA = MINVAL(A(iloc,ie))
            ! MaxA = MAXVAL(A(iloc,ie))
            ! CALL parallel_global_sum( REALMINVAL=MinA(ie) )
            ! CALL parallel_global_sum( REALMAXVAL=MaxA(ie) )
            IF(face(1)==-1) THEN
              IF(par_rank.EQ.0) PRINT*,'    left:',' Min=',MinA(ie),' Max=',MaxA(ie)
            ELSEIF(face(1)== 1) THEN
              IF(par_rank.EQ.0) PRINT*,'    right:',' Min=',MinA(ie),' Max=',MaxA(ie)
            ELSEIF(face(2)==-1) THEN
              IF(par_rank.EQ.0) PRINT*,'    bottom:',' Min=',MinA(ie),' Max=',MaxA(ie)
            ELSEIF(face(2)== 1) THEN
              IF(par_rank.EQ.0) PRINT*,'    top:',' Min=',MinA(ie),' Max=',MaxA(ie)
            ELSEIF(dim.EQ.3) THEN
              IF     (face(3)==-1) THEN
                IF(par_rank.EQ.0) PRINT*,'    behind:',' Min=',MinA(ie),' Max=',MaxA(ie)
              ELSEIF (face(3)== 1) THEN
                IF(par_rank.EQ.0) PRINT*,'    front:',' Min=',MinA(ie),' Max=',MaxA(ie)
              ENDIF
            END IF
          END IF
        END IF
      END DO
    END DO
    IF (PRESENT(MinA_opt)) MinA_opt = MinA
    IF (PRESENT(MaxA_opt)) MaxA_opt = MaxA
  END SUBROUTINE PRINT_MINMAX_ARRAY_FACE

  SUBROUTINE CHECK_NAN(A,S)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ne), INTENT(IN):: A
    CHARACTER(LEN=*), INTENT(IN) :: S
    INTEGER :: ie
    IF (par_rank.EQ.0) PRINT*, S
    DO ie=1,ne
      CALL CHECK_NAN_ARR(A(:,ie))
    END DO
  END SUBROUTINE CHECK_NAN

  SUBROUTINE CHECK_NAN_ARR(A)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: A(:)
    INTEGER :: i
    DO i = 1,SIZE(A)
      IF (ISNAN(A(i)).OR.A(i).EQ.A(i)+1) THEN
        PRINT*,'NAN i=', i, A(i)
        STOP
      END IF
    END DO
  END SUBROUTINE CHECK_NAN_ARR

  SUBROUTINE MAX_ARR(A, nlocal, MaxA, MinA)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: A
    REAL (pr),                     INTENT(OUT):: MaxA, MinA
    INTEGER                                   :: nlocal
    MinA = MINVAL(A(:))
    MaxA = MAXVAL(A(:))
    CALL parallel_global_sum( REALMINVAL=MinA )
    CALL parallel_global_sum( REALMAXVAL=MaxA )
  END SUBROUTINE MAX_ARR

END MODULE print_array
