MODULE io_3D_vars

  LOGICAL   :: IC_restart              ! restart a previous run 
  LOGICAL   :: IC_from_file           ! Take IC from file IC_filename. If ICrestart=.TRUE. we restart from it if
                                      ! it is in restart format.
  CHARACTER (LEN=256) :: IC_filename  
  INTEGER   :: IC_file_fmt            !format of IC file
  INTEGER   :: IC_restart_station     ! Station # to use when restarting from a restart file.
  INTEGER   :: j_ICdatafile           ! if the data used as a IC does nor have its resolution embeded 
 
  LOGICAL   :: flag_timing = .FALSE.   ! add extra timing calls
  CHARACTER(LEN=6) ,PARAMETER :: FILE_NUM_FMT = '(i4.4)'  ! format for making file number
  INTEGER   ,PARAMETER :: FILE_NUM_LEN = 4       ! number of digits in saves file #, (MATCH FMT above!)

  INTEGER :: lowpass_filt_type        ! 0- box-type volume averaged filter
                                      ! 1- trapezoidal volume averaged filter,
  LOGICAL :: tensorial_filt           ! if true, tensoral version of filtering is used, 
                                      ! else volume filter is used

END MODULE io_3D_vars 
