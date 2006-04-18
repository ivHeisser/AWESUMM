MODULE read_netcdf_mod
  IMPLICIT NONE

CONTAINS

! 
!     ------------ 
! 
!     read in netcdf format initial data field 
! 
!     ------------ 
! 
SUBROUTINE read_netcdf_field_real8(field, dim1, dim2, dim3, filename,fieldname,the_viscosity) 

  IMPLICIT NONE 

  !INCLUDE 'netcdf.f90' 
  INTEGER dim1, dim2, dim3 
  REAL*8 field(dim1,dim2,dim3) 

  CHARACTER (*) filename, fieldname 
  REAL*8 the_viscosity

  PRINT *,' ERROR, The netcdf library has not been compiled into this executable'
  PRINT *,' ERROR, please install netcdf libraries and change makefile to include'
  PRINT *,' ERROR, netcdf support. Exiting ...'
  stop
 
END SUBROUTINE read_netcdf_field_real8


SUBROUTINE write_netcdf_error_to_stderr( status , routinename ) 
  INTEGER status 
  CHARACTER (*) routinename 

  INTEGER  error_status
  CHARACTER*80 error_message 

  PRINT *,' ERROR, The netcdf library has not been compiled into this executable'
  PRINT *,' ERROR, please install netcdf libraries and change makefile to include'
  PRINT *,' ERROR, netcdf support. Exiting ...'
  stop
 

 
END SUBROUTINE write_netcdf_error_to_stderr

END MODULE read_netcdf_mod
