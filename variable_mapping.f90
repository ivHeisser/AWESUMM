! Module to automatically generate and an optimized order mapping of variables
! in the solution arrays.  Provides a clean and robust interfaces for multiple
! modules to add variables.


MODULE variable_mapping
  IMPLICIT NONE

  ! Variable register
  TYPE, PRIVATE :: VARIABLE_REGISTER 
    CHARACTER (LEN=u_variable_name_len) :: var_name
    LOGICAL :: integrate
    LOGICAL :: adapt
    LOGICAL :: interpolate
    LOGICAL :: saved
    LOGICAL :: req_restart
  END TYPE VARIABLE_REGISTER

  ! Private variables for registering variables
  VARIABLE_REGISTER, ALLOCATABLE, DIMENSION(:), PRIVATE :: variableRegisterArray
  INTEGER, PRIVATE :: n_vars_registered = 0   ! Number of variables registered in the array
  INTEGER, PRIVATE :: array_size = 0          ! Total allocated array size


  LOGICAL, PRIVATE :: indicesReady = .FALSE.  ! Flag determining the current state of the mapping, if new variables are being accepted

  PUBLIC :: &
    registerVar, &    ! Register a new AWCM variable
    getIndice, &      ! Get the corresponding indice for a variable
    setupMapping      ! Setup the mappings and arrays and lock variable registration

  PRIVATE :: &
    check_size        ! Check the size of the variable register array and re-allocate as necessary
    search_registers  ! search the register array by name for a given variable 

CONTAINS

  ! Register a new AWCM variable
  SUBROUTINE registerVar( var_name, integrated, adapt, interpolate, saved, req_restart )
    IMPLICIT NONE

    ! Ensure that the mapping has not already been set
    IF( indicesReady ) THEN
      IF ( par_rank .EQ. 0 ) PRINT *, 'AWCM variable mappings have already been set, so no new variables can be registered'
      CALL parallel_finalize(); STOP 
    END IF

    IF( search_registers( var_name ) .NE. 0 ) THEN  ! variable name currently not registered
 
      CALL check_size

      ! put a new variable in the register array
      n_vars_registered = n_vars_registered + 1
      variableRegisterArray(n_vars_registered)%var_name    =     var_name 
      variableRegisterArray(n_vars_registered)%integrated  =     integrated
      variableRegisterArray(n_vars_registered)%adapt       =     adapt
      variableRegisterArray(n_vars_registered)%interpolate =     interpolate
      variableRegisterArray(n_vars_registered)%saved       =     saved
      variableRegisterArray(n_vars_registered)%req_restart =     req_restart

    END IF

  END SUBROUTINE registerVar

  ! Get the indice corresponding to a variable
  FUNCTION getIndice( var_name )
    IMPLICIT NONE
    CHARACTER (LEN=u_variable_name_len), INTENT(IN) :: var_name


    ! Ensure that the mapping has been set
    IF( .NOT. indicesReady ) THEN
      IF ( par_rank .EQ. 0 ) PRINT *, 'AWCM variable mappings have not yet been set, so the indices are currently undetermined'
      CALL parallel_finalize(); STOP 
    END IF

  END FUNCTION
 

  ! Setup the mappings and allocate all AWCM adaptation/save arrays
  SUBROUTINE setupMapping()
    IMPLICIT NONE
  
    indicesReady = .TRUE.

  END SUBROUTINE setupMapping

  ! Check the size of the variable register array and re-allocate as necessary
  SUBROUTINE check_size()
    IMPLICIT NONE
    VARIABLE_REGISTER, ALLOCATABLE, DIMENSION(:) :: tmpRegisters
    INTEGER, PARAMETER :: grow_size = 10      ! Number of elements to add when growing array


    ! If the array is full, increase the size
    IF( n_vars_registered .EQ. array_size ) THEN 

      IF( ALLOCATED( variableRegisterArray ) ) THEN
        IF( ALLOCATED( tmpRegisters ) ) DEALLOCATE( tmpRegisters )
        ALLOCATE( tmpRegisters( array_size + grow_size ) )

        tmpRegisters(1:array_size) = variableRegisterArray(1:array_size)


        DEALLOCATE( variableRegisterArray ) 
        ALLOCATE( variableRegisterArray( array_size + grow_size ) )

        variableRegisterArray(1:array_size) =tmpRegisters(1:array_size)
        array_size = array_size + grow_size
      ELSE ! initial allocation
        ALLOCATE( variableRegisterArray( array_size + grow_size ) )
        array_size = array_size + grow_size
      END IF

    END IF

  END SUBROUTINE

  ! search the register array by name for a given variable 
  FUNCTION search_registers( var_name )
    IMPLICIT NONE
    CHARACTER (LEN=u_variable_name_len), INTENT(IN) :: var_name

    INTEGER :: i

    search_registers = 0  ! Default value indicating failure

    ! Do a linear search through all vars
    DO i = 1, n_vars_registered
      IF( var_name == variableRegisterArray(i)%var_name ) THEN  ! TODO: check comparing of strings, and how to deal with whitespace
        search_registers = i
        EXIT
      END IF
    END DO


  END FUNCTION

  ! Diagnostic, to print out the current variable register array
  !     FULL: Print out all array information
  SUBROUTINE print_variable_registers( FULL )
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: FULL
    LOGICAL :: print_full = .FALSE.

    IF ( PRESENT(FULL) ) print_full = FULL

    IF ( par_rank .EQ. 0 ) THEN
      PRINT *, '*************** Variables Registered ***************'
      IF( print_full ) WRITE(*,'(30A, 8A,8A,8A,8A,8A)') 'Name','INTGRT', 'ADPT', 'INTERP', 'SAVED', 'RESTART' 
      DO i = 1,n_vars_registered
        IF( print_full ) THEN     ! TODO: correct format for alignment with fields 
          WRITE (*, u_variable_names_fmt)         &
            variableRegisterArray(i)%var_name,    & 
            variableRegisterArray(i)%integrated,  &  
            variableRegisterArray(i)%adapt,       &       
            variableRegisterArray(i)%interpolate, & 
            variableRegisterArray(i)%saved,       &       
            variableRegisterArray(i)%req_restart
        ELSE
          WRITE (*, u_variable_names_fmt) variableRegisterArray(i)%var_name 
        END IF
      END DO
      PRINT *, '****************************************************'
    END IF

  END SUBROUTINE print_variable_registers( FULL )


END MODULE 


