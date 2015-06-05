PROGRAM test
!!$  USE IEEE_ARITHMETIC
  IMPLICIT NONE
  INTEGER, PARAMETER :: dp =  8 !> double precision 
  INTEGER, PARAMETER :: cp = dp !> computing precision 
  CHARACTER (LEN=*), PARAMETER :: SCREEN = "SCREEN",&
                                  IFMT = '(I10)'

  INTEGER, DIMENSION (1:2), PARAMETER :: ORDER1 = (/ 1, 2 /)
  INTEGER, DIMENSION (1:2), PARAMETER :: ORDER2 = (/ 2, 1 /)
  INTEGER, DIMENSION (1:2), PARAMETER :: SHAPE1 = (/ 4, 2 /)
  INTEGER, DIMENSION (1:2), PARAMETER :: SHAPE2 = (/ 2, 4 /)
  INTEGER :: il_ncol, il_nrow
  REAL(KIND=cp), DIMENSION(:, :), ALLOCATABLE :: rla_D
  REAL(KIND=cp), DIMENSION(4, 2) :: rla_A
  REAL(KIND=cp), DIMENSION(2, 4) :: rla_B, rla_C
  REAL(KIND=cp) :: rl_tmp = 0.012

  rla_A = RESHAPE( (/1, 11, 2, 12, 3, 13, 4, 14/), SHAPE1, ORDER=ORDER2 )
  rla_B = RESHAPE( rla_A, SHAPE2, ORDER=ORDER1)
  rla_C = RESHAPE( rla_A, SHAPE2, ORDER=ORDER2)

  WRITE(*, FMT="(ES12.5E2)") rl_tmp

!!$  PRINT*, 'matrix A : '
!!$  CALL WRITE_MATRIX(rla_A)
!!$  PRINT*, 'matrix B : '
!!$  CALL WRITE_MATRIX(rla_B)
!!$  PRINT*, 'matrix C : '
!!$  CALL WRITE_MATRIX(rla_C)
!!$
!!$  CALL myio_write_matrix('test.dat', rla_A)
!!$  rla_A = 0.0_cp
!!$  CALL myio_read_matrix('test.dat', rla_A)
!!$  PRINT*, 'matrix A : '
!!$  CALL WRITE_MATRIX(rla_A)

!!$  CALL  myio_readInfo('obs.dat', il_nrow, il_ncol)
!!$  PRINT*, 'il_nrow, il_ncol = ', il_nrow, il_ncol
!!$  ALLOCATE( rla_D(il_nrow, il_ncol) )
!!$  CALL myio_read_matrix('obs.dat', rla_D)
!!$  PRINT*, 'matrix D : '
!!$  CALL WRITE_MATRIX(rla_D)

CONTAINS
  SUBROUTINE WRITE_MATRIX(A)
  REAL(KIND=cp), DIMENSION(:,:), INTENT(IN) :: A
  INTEGER :: I, J
  WRITE(*,*)
  DO I = LBOUND(A,1), UBOUND(A,1)
     WRITE(*,*) (A(I,J), J = LBOUND(A,2), UBOUND(A,2))
  END DO
  END SUBROUTINE WRITE_MATRIX

  SUBROUTINE myio_write_matrix(fileName, rda_A)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(IN) :: rda_A
    CHARACTER(LEN=*)         , INTENT(IN) :: fileName
    INTEGER ib_i, ib_j, il_ios
    INTEGER :: ip_fid = 41
    
    IF(fileName==SCREEN) THEN
       ip_fid = 6!standard output
       PRINT*, 'rows count = ', size(rda_A, 1)
       PRINT*, 'columns count = ', size(rda_A, 2)
    ELSE
       ip_fid = 41
       OPEN( UNIT = ip_fid, FILE = fileName, STATUS = 'REPLACE', FORM = 'FORMATTED', IOSTAT = il_ios)
       IF (il_ios /= 0) then
          WRITE(* , *) 'Error creating file', fileName
          STOP;
       END IF
    END IF
    PRINT*, "In writeMatrix", LBOUND(rda_A,1), UBOUND(rda_A,1), LBOUND(rda_A,2), UBOUND(rda_A,2)
    !stop
    WRITE(unit=ip_fid, fmt=IFMT) size(rda_A, 1)
    WRITE(unit=ip_fid, fmt=IFMT) size(rda_A, 2)
    DO ib_j = LBOUND(rda_A,2), UBOUND(rda_A,2)
       DO ib_i = LBOUND(rda_A,1), UBOUND(rda_A,1)
          WRITE(unit=ip_fid, fmt='(E18.8)', advance="no") rda_A(ib_i,ib_j)!$ to avoid end of line
       END DO
       !WRITE(unit=ip_fid, fmt=*)''! just for adding end of line
    END DO
    IF(fileName/=SCREEN) THEN
       CLOSE(ip_fid )
    END IF
  END SUBROUTINE myio_write_matrix
  
  SUBROUTINE myio_read_matrix(fileName, rda_A)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT) :: rda_A
    CHARACTER(LEN=*)         , INTENT(IN)  :: fileName
    CHARACTER(LEN=10)          :: ala_tmp
    INTEGER ib_i, ib_j, il_nbRow, il_nbCol, il_ios
    INTEGER , PARAMETER :: ip_fid =615
    
    OPEN( UNIT = ip_fid, FILE = fileName, IOSTAT = il_ios)
    IF (il_ios /= 0) then
       WRITE(* , *) 'Error opening file', fileName
       STOP;
    END IF
    !stop
    READ(UNIT=ip_fid, FMT=IFMT) il_nbRow
    READ(UNIT=ip_fid, FMT=IFMT) il_nbCol
    PRINT*, "In readMatrix, il_nbRow = ", il_nbRow, "; il_nbCol = ", il_nbCol
    DO ib_j = 1, il_nbCol
       DO ib_i = 1, il_nbRow 
          READ(UNIT=ip_fid, FMT='(E18.8)', advance="no") rda_A(ib_i,ib_j)!$ to avoid going to the next line
          PRINT*, 'row, col', ib_i, ib_j, ' : ', rda_A(ib_i,ib_j)
       END DO
       !READ(unit=ip_fid, fmt='(A1)'), ala_tmp !just to skip the end of line
    END DO
    CLOSE(ip_fid )
  END SUBROUTINE myio_read_matrix
  
  !!read the head of the file: nbRow and nbCol
  SUBROUTINE  myio_readInfo(fileName, id_nbRow, id_nbCol)
    INTEGER , PARAMETER :: ip_fid =616
    CHARACTER(LEN=*)         , INTENT(IN)  :: fileName
    INTEGER, INTENT(OUT) :: id_nbRow, id_nbCol
    INTEGER :: il_ios
    
    OPEN( UNIT = ip_fid, FILE = fileName, IOSTAT = il_ios)
    IF (il_ios /= 0) then
       WRITE(* , *) 'In readInfo : Error opening file', fileName
       STOP;
    END IF
    READ(UNIT=ip_fid, FMT=IFMT) id_nbRow
    READ(UNIT=ip_fid, FMT=IFMT) id_nbCol
    PRINT*, "In readInfo, id_nbRow = ", id_nbRow, "; id_nbCol = ", id_nbCol
    CLOSE(ip_fid )
  END SUBROUTINE myio_readInfo
  
  SUBROUTINE print_obs(iga_obs_coord, rga_uobs)
    INTEGER , DIMENSION(:,:), INTENT(IN) :: iga_obs_coord
    REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rga_uobs
    INTEGER ::  ibj
    
    WRITE(*,*) ' Num  Coord1  Coord2  Value'
    WRITE(*,*) '--------------------------'
    
    DO ibj = 1, SIZE(rga_uobs)
       WRITE(*, '(I5, I8, I8, E10.2)') ibj, iga_obs_coord(:, ibj), rga_uobs(ibj)
    END DO
  END SUBROUTINE print_obs
END PROGRAM test
