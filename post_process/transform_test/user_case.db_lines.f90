!	This module is required for db_lines.
!	So, you are required to know how many
!	variables are in the file you are processing.
!
!	It is not required for db_wrk.
MODULE user_case_db
  INTEGER , PARAMETER :: n_var_db =  7  ! 7-3D
  INTEGER , PARAMETER :: max_dim  = 3   ! maximum dimension in DB
END MODULE user_case_db
!
!	It is a copy of a file $(CASE).PARAMS.f90
!
