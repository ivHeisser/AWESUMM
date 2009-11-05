MODULE io_3D_vars
  ! 
  ! Define some handy parameters to make calls more readable
  !
  LOGICAL, PARAMETER :: DO_RESTART_FALSE       = .FALSE.
  LOGICAL, PARAMETER :: DO_RESTART_TRUE        = .TRUE.
  LOGICAL, PARAMETER :: DO_READ_ALL_VARS_FALSE = .FALSE.
  LOGICAL, PARAMETER :: DO_READ_ALL_VARS_TRUE  = .TRUE.
  
  
  LOGICAL   :: IC_restart             ! Restart a previous run (without changing any parameters)  
  LOGICAL   :: IC_from_file           ! Take IC from file IC_filename. If ICrestart=.TRUE. we restart from it if
  !                                   ! it is in restart format. Also, some parameters can be changed and user
  !                                   ! initial conditions can be imposed)
  LOGICAL   :: IC_adapt_grid          ! If .FALSE., no grid addaptation is perfromed
  !                                   ! actiivated only if IC_from_File = .T. and IC_file_fmt = 0
  
  INTEGER, PARAMETER, PRIVATE :: FLEN = 256    ! local length of file names
  
  CHARACTER (LEN=FLEN) :: IC_filename ! Name of the file to restart from
  INTEGER   :: IC_file_fmt            ! Format of restart file
  INTEGER   :: IC_restart_station     ! Station # to use when restarting from a restart file
  INTEGER   :: j_IC                   ! Limits resolution of IC
  
  CHARACTER(LEN=6) ,PARAMETER :: FILE_NUM_FMT = '(i4.4)'  ! format for making file number (some_case.XXXX.res)
  INTEGER   ,PARAMETER :: FILE_NUM_LEN = 4       ! number of digits in saves file #, (MATCH FMT above!)
  
  !                                                 ! file units and names:
  INTEGER, PARAMETER :: UNIT_USER_STATS = 11        ! ..._user_stats
  INTEGER, PARAMETER :: UNIT_LOG  = 12              ! ..._log
  CHARACTER (LEN=FLEN) :: file_name_user_stats
  CHARACTER (LEN=FLEN) :: file_name_log


  ! miscelaneous shared variables, like filenames
  PUBLIC
  CHARACTER (LEN=FLEN)  ::  file_gen, &  ! base of most of the output files, .inp parameter
       file_wlt, &                       ! base of .res filename as defined in io_3d.f90
       file_name, &
       file_geom

  CHARACTER (LEN=4)   ::  it_string !string version of current iteration
  LOGICAL :: datafile_formatted ! set formated vs unformattred writes.
  INTEGER ,PARAMETER :: hdr_buf_len = 1024 !length of ascii solution file header

END MODULE io_3D_vars 
