!
! module NMP_AUX to be used in program NtoMonP
!
MODULE nmp_aux
  
  PUBLIC :: usage_nmp,             &  ! print usage message
       read_file_type_nmp             ! read command line parameters
  
  
  INTEGER, PRIVATE, PARAMETER :: MAXLEN = 512                      ! maximum length of command line argument
  CHARACTER(LEN=*), PRIVATE, PARAMETER :: NUM_FMT = '(I5)'         ! format for the variable number conversion
  
CONTAINS
  
  ! read command line parameters
  SUBROUTINE read_file_type_nmp (input_base_name, output_base_name, in_proc_num, out_proc_num, verb_level)
#ifdef _MSC_VER
    USE DFLIB         ! getarg()
#endif
    USE parallel      ! par_rank_str
    INTEGER, INTENT(INOUT) :: in_proc_num, out_proc_num, &                    ! number of in/out files
         verb_level
    CHARACTER(LEN=MAXLEN), INTENT(INOUT) :: input_base_name, output_base_name ! in/out base names
    INTEGER, PARAMETER :: MAX_NAMES = 2
    CHARACTER (LEN=MAXLEN) :: tmp, name(1:MAX_NAMES)
    INTEGER :: i, j, name_counter, iargc
    
    ! default values -------
    in_proc_num = 1
    out_proc_num = 1
    verb_level = 0
    ! default values -------

    i = 1
    name_counter = 0
    DO WHILE ( i.LE.iargc() )
       CALL getarg( i, tmp )
       IF ( tmp(1:1).EQ.'-' ) THEN ! ---- parameter
          DO j=2,LEN(TRIM(tmp))
             IF ( tmp(j:j).EQ.'i' ) THEN
                i = i + 1
                CALL getarg( i, tmp )
                READ( UNIT=tmp, FMT=NUM_FMT, ERR=1 ) in_proc_num
             END IF
             IF ( tmp(j:j).EQ.'o' ) THEN
                i = i + 1
                CALL getarg( i, tmp )
                READ( UNIT=tmp, FMT=NUM_FMT, ERR=2 ) out_proc_num
             END IF
             IF ( tmp(j:j).EQ.'v' ) THEN
                i = i + 1
                CALL getarg( i, tmp )
                READ( UNIT=tmp, FMT=NUM_FMT, ERR=3 ) verb_level
             END IF
          END DO
       ELSE ! ---- file name
          name_counter = name_counter + 1
          IF (name_counter.GT.MAX_NAMES) THEN
             WRITE (*,'("Error: too many arguments")')
             WRITE (*,'(" ")')
             CALL usage_nmp
          END IF
          CALL getarg( i, name(name_counter))
       END IF
       i = i + 1
    END DO
    IF (name_counter.EQ.1) THEN
       input_base_name = TRIM(name(1))
       output_base_name = input_base_name
    ELSE IF (name_counter.EQ.2) THEN
       input_base_name = TRIM(name(1))
       output_base_name = TRIM(name(2))
    ELSE
       WRITE (*,'("Error: strange number of arguments")')
       WRITE (*,'(" ")')
       CALL usage_nmp
    END IF
    
    IF (in_proc_num.EQ.out_proc_num) THEN
       WRITE (*,'("number of files is not changing ... done")')
       CALL parallel_finalize
       STOP
    END IF
    IF ((in_proc_num.LE.0).OR.(out_proc_num.LE.0)) THEN
       WRITE (*,'("Error: numbers should be positive")')
       CALL usage_nmp
    END IF
    RETURN
    
1   WRITE (*,'("Error: strange number of input files")')
    WRITE (*,'("")')
    CALL usage_nmp
2   WRITE (*,'("Error: strange number of output files")')
    WRITE (*,'("")')
    CALL usage_nmp
3   WRITE (*,'("Error: strange verbouse level")')
    WRITE (*,'("")')
    CALL usage_nmp
    
  END SUBROUTINE read_file_type_nmp
  ! print usage message
  SUBROUTINE usage_nmp
    USE parallel  ! par_rank
    IF (par_rank.EQ.0) THEN
       WRITE (*,'("Usage: NtoMonP [-v VERB] [-i IN_NUM] IN_FILE [-o OUT_NUM] [OUT_FILE]")')
       WRITE (*,'("  -i IN_NUM           input number of files ( CURRENTLY: IN_NUM==1 only )")')
       WRITE (*,'("  -o OUT_NUM          output number of files")')
       WRITE (*,'("  -v VERB             read/save_solution verbosity level: 0,1,2")')
       WRITE (*,'("  IN_FILE             base input filename (without .res extension)")')
       WRITE (*,'("  OUT_FILE            base output filename (without .res extension)")')
       WRITE (*,'("Example:")')
       WRITE (*,'("  NtoMonP -o 3 in out")')
       WRITE (*,'("    produce files out.p0.res, out.p1.res, out.p2.res from single input file in.res")')
       WRITE (*,'("  NtoMonP -i 2 -o 3 in out")')
       WRITE (*,'("    produce files out.p0.res, out.p1.res, out.p2.res")')
       WRITE (*,'("    from two input files in.p0.res, in.p1.res")')
    END IF
    CALL parallel_finalize
    STOP 1
  END SUBROUTINE usage_nmp
END MODULE nmp_aux
