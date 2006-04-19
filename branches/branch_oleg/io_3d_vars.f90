MODULE io_3D_vars

  LOGICAL   :: IC_restart              ! restart a previous run 
  LOGICAL   :: IC_from_file           ! Take IC from file IC_filename. If ICrestart=.TRUE. we restart from it if
                                      ! it is in restart format.
  CHARACTER (LEN=256) :: IC_filename  
  INTEGER   :: IC_file_fmt            !format of IC file
  INTEGER   :: IC_restart_station     ! Station # to use when restarting from a restart file.
  INTEGER   :: j_ICdatafile           ! if the data used as a IC does nor have its resolution embeded 
 
END MODULE io_3D_vars 
