MODULE wlt_trns_vars
  USE wlt_vars

  !=========================== TYPE structure for indx_DB ===============================================================
  TYPE, PUBLIC :: indx_list_DB
     INTEGER :: ixyz ! points to global contracted coordinate on wrk array
     INTEGER :: i    ! location in 1...nwlt index 
	                 ! think how to add pointer to DB here and make it PRIVITE
  END TYPE indx_list_DB
  ! one cell of j_df x FACE x LEVEL x j matrix
  TYPE, PUBLIC :: indx_type_DB 
     TYPE ( indx_list_DB ), POINTER :: p(:)
     INTEGER :: length                           ! used as a counter
     INTEGER :: real_length                      ! real size of the allocated array p(:)
     INTEGER :: shift                            ! used for finding coordinates of bounary points in V cycle, when j < j_lev_DB
  END TYPE indx_type_DB
  TYPE (indx_type_DB), ALLOCATABLE, DIMENSION(:,:,:,:), PUBLIC :: indx_DB
                 
			                                          !indx_DB(j_df,wlt_type,face_type,j) j_df level of derivative
  
  INTEGER ,PARAMETER, PUBLIC :: TYPE_DB = DB_TYPE_WRK ! so main knows which db module is being used.

  INTEGER, DIMENSION (:), ALLOCATABLE :: lv_intrnl
  INTEGER, DIMENSION (:,:,:), ALLOCATABLE :: lv_bnd

END MODULE wlt_trns_vars
