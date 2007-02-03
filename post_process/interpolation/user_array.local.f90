! The only purpose of that module is to provide user with
! read_input_array() subroutine, which can be used to read
! from a file the arrays of points to interpolate into:
! xarray(), farray(), which_var()
!
! Check file tree-c/interface.h for a detailed description
! of DB_... subroutines and their parameters.
!
! Check file tree-c/io.h for the description of endian
! independent I/O library (I am using that AWCM_RES_IO format
! for the user provided file. Example of reading
! AWCM_RES_IO format can be found in read_input_array() and
! example of writing - in input_test_only() subroutine.
! Feel free to change read_input_array() if you
! wish to use a different format.
!
! by Alexei Vezolainen
! Jan 2007
MODULE user_array_format
  IMPLICIT NONE
  
  PUBLIC :: read_input_array, &       ! read user provided points to interpolate into
       clean_input_array, &           ! clean the memory
       input_test_only                ! testing subroutine, for developers only
  
  REAL*8, PUBLIC, ALLOCATABLE :: xarray(:,:), farray(:,:)     ! arrays to pass to C subroutines
  INTEGER*4, PUBLIC, ALLOCATABLE :: which_var(:)             ! ...
  INTEGER*4, PUBLIC :: XSIZE, VAR_SIZE                       ! length of arrays to pass to C
  
CONTAINS


  ! read user provided points to interpolate into
  SUBROUTINE read_input_array ( XSIZE, VAR_SIZE, xarray, farray, which_var )

    USE wlt_vars            ! dim
    USE wlt_trns_vars       ! xx
    INTEGER*4, INTENT(OUT) :: XSIZE
    INTEGER*4, INTENT(OUT) :: VAR_SIZE
    REAL*8,    ALLOCATABLE :: xarray(:,:)
    REAL*8,    ALLOCATABLE :: farray(:,:)
    INTEGER*4, ALLOCATABLE :: which_var(:)
    LOGICAL, PARAMETER :: TEST_ONLY = .TRUE.
    
    CALL clean_input_array
    IF (TEST_ONLY.EQ..FALSE.) THEN ! read from user provided file -----------
       
    ELSE                           ! diagonal test --------------------------
       XSIZE = 50
       VAR_SIZE = 1
       ALLOCATE ( xarray(1:dim,XSIZE), farray(1:VAR_SIZE,XSIZE), which_var(1:VAR_SIZE) )
       DO i=1,VAR_SIZE
          which_var(i) = i
       END DO
       DO i=1,XSIZE
          DO j=1,dim ! xx(0:nxyz(:),1:dim)
             xarray(j,i) = xx(0,j) + (xx(nxyz(j),j) - xx(0,j))*(i-1)/(1.0*(XSIZE-1))
          END DO
       END DO
       WRITE (*,*) 'which_var=', which_var
       WRITE (*,*) 'xarray=', xarray
    END IF                         ! ----------------------------------------

  END SUBROUTINE read_input_array




  ! clean the memory
  SUBROUTINE clean_input_array
    IF (ALLOCATED(xarray)) DEALLOCATE (xarray)
    IF (ALLOCATED(farray)) DEALLOCATE (farray)
    IF (ALLOCATED(which_var)) DEALLOCATE (which_var)
  END SUBROUTINE clean_input_array




  ! testing subroutine, for developers only
  SUBROUTINE input_test_only
    
    
  END SUBROUTINE input_test_only
  
END MODULE user_array_format
