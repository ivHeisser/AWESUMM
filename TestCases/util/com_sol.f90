! Result file comparator
! by Alexei Vezolainen
! May 2006
PROGRAM result_file_comparator
  USE com_sol_aux
  IMPLICIT NONE
  
  INTEGER, PARAMETER :: MAXLEN = 256        ! maximum length of command line argument
  
  
  CHARACTER (LEN=MAXLEN) :: fn1, fn2, of1, tmp
  INTEGER :: check_loc, rv, ic, ii, i, v1, v2
  INTEGER :: iargc
  
  IF( iargc() < 4 ) THEN
     WRITE (*,'("Usage: compare_solns in1.res in2.res outputfile L [R] [V1 V2 ... VM U1 U2 ... UM]")')
     WRITE (*,'("  L             -   compare grids (1-yes, 0-no)")')
     WRITE (*,'("  R             -   report verbose level (1-some, 0-minimum)")')
     WRITE (*,'("  V1, U1, etc   -   positions of the variables in the result files to compare, V1 & U1, etc")')
     STOP
  ELSE
     CALL getarg( 1, fn1 )                  ! first result file
     CALL getarg( 2, fn2 )                  ! second result file
     CALL getarg( 3, of1 )                  ! output file for the report
     CALL getarg( 4, tmp )                  ! compare locations
     check_loc = 1
     IF (TRIM(tmp).EQ.'0') check_loc = 0
  END IF
  
  rv = 0                                    ! report verbose level
  ic = 5                                    ! number of the first variable position
  IF (MOD( iargc(), 2 ).NE.0) THEN
     CALL getarg( 5, tmp )
     IF (TRIM(tmp).NE.'0') rv = 1
     ic = 6
  END IF
  
  
  ! read files
  ! open report file
  ! allocate all variables
  CALL read_var (TRIM(fn1),TRIM(fn2),TRIM(of1),rv)
  

  ! if required,
  ! compare grids
  IF (check_loc.NE.0) THEN
     CALL com_loc
  END IF
  
  
  ! if required,
  ! compare variables
  ! for each given pair
  ii = (iargc() - 4) / 2                    ! number of pairs
  DO i=0,ii-1
     CALL getarg( i+ic, tmp )
     READ(UNIT=tmp, FMT='(I5)') v1
     CALL getarg( i+ic+ii, tmp )
     READ(UNIT=tmp, FMT='(I5)') v2
     
     CALL com_var ( v1, v2 )
  END DO
  
  
  ! close report file
  ! deallocate variables
  CALL clean_var
  
  
END PROGRAM result_file_comparator
