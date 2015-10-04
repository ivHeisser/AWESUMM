! Module to automatically generate and an optimized order mapping of variables
! in the solution arrays.  Provides a clean and robust interfaces for multiple
! modules to add variables.


MODULE variable_mapping
  USE pde
  USE parallel
  IMPLICIT NONE

  ! Variable register
  TYPE, PRIVATE :: VARIABLE_REGISTER 
    CHARACTER (LEN=u_variable_name_len) :: var_name
    LOGICAL :: integrated
    LOGICAL :: adapt(0:1)
    LOGICAL :: interpolate(0:1)
    LOGICAL :: exact(0:1)
    LOGICAL :: saved
    LOGICAL :: req_restart
    LOGICAL :: front_load          ! Send the variable to the front of its resepected block
  END TYPE VARIABLE_REGISTER

  ! Private variables for registering variables
  TYPE(VARIABLE_REGISTER), ALLOCATABLE, DIMENSION(:), PRIVATE :: variableRegisterArray
  INTEGER, PRIVATE :: n_vars_registered = 0   ! Number of variables registered in the array
  INTEGER, PRIVATE :: array_size = 0          ! Total allocated array size


  LOGICAL, PRIVATE :: indicesReady = .FALSE.  ! Flag determining the current state of the mapping, if new variables are being accepted

  PUBLIC :: &
    registerVar, &    ! Register a new AWCM variable
    getIndice, &      ! Get the corresponding indice for a variable
    setupMapping, &      ! Setup the mappings and arrays and lock variable registration
    print_variable_registers

  PRIVATE :: &
    check_size, &        ! Check the size of the variable register array and re-allocate as necessary
    search_registery, &  ! search the variable registery array by name for a given variable 
    sort_registery       ! sort the registry array for optimized interaction with the database 

CONTAINS

  ! Register a new AWCM variable
  SUBROUTINE registerVar( var_name, integrated, adapt, interpolate, exact, saved, req_restart, FRONT_LOAD )
    IMPLICIT NONE
    CHARACTER (LEN=*), INTENT(IN) :: var_name
    LOGICAL, INTENT(IN) :: integrated, adapt(0:1), interpolate(0:1), exact(0:1), saved, req_restart
    LOGICAL, OPTIONAL, INTENT(IN) :: FRONT_LOAD

    LOGICAL :: do_front_load = .FALSE.

    IF( PRESENT(FRONT_LOAD) ) do_front_load = FRONT_LOAD

    ! Ensure that the mapping has not already been set
    IF( indicesReady ) THEN
      IF ( par_rank .EQ. 0 ) PRINT *, 'AWCM variable mappings have already been set, so no new variables can be registered'
      CALL parallel_finalize(); STOP 
    END IF

    IF( search_registery( var_name ) .EQ. 0 ) THEN  ! variable name currently not registered
 
      CALL check_size

      ! put a new variable in the register array
      ! TODO: make sure that adapted are also interpolated, etc.
      n_vars_registered = n_vars_registered + 1
      variableRegisterArray(n_vars_registered)%var_name         =     var_name 
      variableRegisterArray(n_vars_registered)%integrated       =     integrated
      variableRegisterArray(n_vars_registered)%adapt(0:1)       =     adapt(0:1)
      variableRegisterArray(n_vars_registered)%interpolate(0:1) =     interpolate(0:1)
      variableRegisterArray(n_vars_registered)%exact(0:1)       =     exact(0:1)
      variableRegisterArray(n_vars_registered)%saved            =     saved
      variableRegisterArray(n_vars_registered)%req_restart      =     req_restart
      variableRegisterArray(n_vars_registered)%front_load       =     do_front_load 

    END IF

  END SUBROUTINE registerVar

  ! Get the indice corresponding to a variable
  FUNCTION getIndice( var_name )
    IMPLICIT NONE
    INTEGER :: getIndice
    CHARACTER (LEN=*), INTENT(IN) :: var_name
    

    ! Ensure that the mapping has been set
    IF( .NOT. indicesReady ) THEN
      IF ( par_rank .EQ. 0 ) PRINT *, 'AWCM variable mappings have not yet been set, so the indices are currently undetermined'
      CALL parallel_finalize(); STOP 
    END IF

    getIndice = search_registery( var_name )

  END FUNCTION

  SUBROUTINE sort_registery() 
    IMPLICIT NONE
    TYPE(VARIABLE_REGISTER), ALLOCATABLE, DIMENSION(:) :: sorted_registers
    INTEGER :: i, j, block_start
    INTEGER :: n_var_next, n_var_backfill, n_int, n_interp, n_add
    INTEGER :: block_size(1:3)

    ! Sort the registered variables  ! TODO: make this a stable sort.  The backfilling is reversing the order
    ALLOCATE( sorted_registers( n_vars_registered ) )

    ! Separate integrated from additional
    n_var_next = 1
    n_var_backfill = n_vars_registered
    DO i = 1,n_vars_registered
      IF ( variableRegisterArray(i)%integrated ) THEN
        sorted_registers(n_var_next) = variableRegisterArray(i)  
        n_var_next = n_var_next + 1 
      ELSE
        sorted_registers(n_var_backfill) = variableRegisterArray(i)  
        n_var_backfill = n_var_backfill - 1
      END IF    
    END DO
    n_int = n_var_next - 1 

    variableRegisterArray(1:n_vars_registered) = sorted_registers(1:n_vars_registered)  ! Copy back
    DO i = n_var_next,n_vars_registered
      variableRegisterArray(i) = sorted_registers(n_vars_registered - i + n_var_next)  ! correct order from backfill 
    END DO

    ! sort interpolated from non-interpolated additional
    n_var_backfill = n_vars_registered
    DO i = n_var_next,n_vars_registered
      IF ( COUNT( variableRegisterArray(i)%interpolate(0:1) ) .GT. 0 ) THEN
        sorted_registers(n_var_next) = variableRegisterArray(i)  
        n_var_next = n_var_next + 1 
      ELSE
        sorted_registers(n_var_backfill) = variableRegisterArray(i)  
        n_var_backfill = n_var_backfill - 1
      END IF    
    END DO
    variableRegisterArray(1:n_vars_registered) = sorted_registers(1:n_vars_registered)  ! Copy back
    DO i = n_var_next,n_vars_registered
      variableRegisterArray(i) = sorted_registers(n_vars_registered - i + n_var_next)  ! correct order from backfill 
    END DO
    n_interp = n_var_next - 1 - n_int
    n_add = n_vars_registered - n_var_next + 1

    ! Front load each section by flag
    block_size(1:3) = (/n_int, n_interp, n_add/)
    block_start = 1
    n_var_next = 1
    DO j = 1,3
      DO i = block_start, block_start + block_size(j) - 1
        IF ( variableRegisterArray(i)%front_load ) THEN
          sorted_registers(n_var_next) = variableRegisterArray(i)  
          n_var_next = n_var_next + 1 
        END IF    
      END DO
      DO i = block_start, block_start + block_size(j) - 1
        IF ( .NOT. variableRegisterArray(i)%front_load ) THEN
          sorted_registers(n_var_next) = variableRegisterArray(i)  
          n_var_next = n_var_next + 1 
        END IF    
      END DO
      block_start = block_start + block_size(j)
    END DO
    variableRegisterArray(1:n_vars_registered) = sorted_registers(1:n_vars_registered)  ! Copy back



  END SUBROUTINE sort_registery



  ! Setup the mappings and allocate all AWCM adaptation/save arrays
  SUBROUTINE setupMapping()
    USE util_mod
    IMPLICIT NONE
    INTEGER :: i
     
    CALL sort_registery() 
  

    ! Get counts to allocate mappings and set globals
    n_var = n_vars_registered
    n_integrated = 0
    n_var_additional = 0
    n_var_exact = 0
    DO i = 1,n_vars_registered
      IF ( variableRegisterArray(i)%integrated ) THEN
        n_integrated = n_integrated + 1
      ELSE
        n_var_additional = n_var_additional + 1 
      END IF
      IF ( COUNT( variableRegisterArray(i)%exact(0:1) ) .GT. 0 ) THEN
        n_var_exact = n_var_exact + 1
      END IF
    END DO

    ! Allocate the mappings
    CALL alloc_variable_mappings

    ! Initialize the mappings
    n_var_adapt(:,0:1)          = .FALSE. 
    n_var_interpolate(:,0:1)    = .FALSE.
    n_var_exact_soln(:,0:1)     = .FALSE. 
    n_var_save                  = .FALSE. 
    n_var_req_restart           = .FALSE. 


    DO i = 1,n_vars_registered

       WRITE (u_variable_names(i), u_variable_names_fmt) variableRegisterArray(i)%var_name
       n_var_adapt(i,0:1)          = .FALSE. 
       n_var_interpolate(i,0:1)    = .FALSE.
       n_var_exact_soln(i,0:1)     = .FALSE. 
       n_var_save(i)               = .FALSE. 
       n_var_req_restart(i)        = .FALSE. 

    END DO

    ! Lock in the variables
    indicesReady = .TRUE.

  END SUBROUTINE setupMapping

  ! Check the size of the variable register array and re-allocate as necessary
  SUBROUTINE check_size()
    IMPLICIT NONE
    TYPE(VARIABLE_REGISTER), ALLOCATABLE, DIMENSION(:) :: tmpRegisters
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
  FUNCTION search_registery( var_name )
    IMPLICIT NONE
    CHARACTER (LEN=*), INTENT(IN) :: var_name
    INTEGER :: search_registery

    INTEGER :: i

    search_registery = 0  ! Default value indicating failure
    ! Do a linear search through all vars
    DO i = 1, n_vars_registered
      IF( var_name == variableRegisterArray(i)%var_name ) THEN  ! TODO: check comparing of strings, and how to deal with whitespace
        search_registery = i
        EXIT
      END IF
    END DO


  END FUNCTION

  ! Diagnostic, to print out the current variable register array
  !     FULL: Print out all array information
  SUBROUTINE print_variable_registers( FULL )
    IMPLICIT NONE
    LOGICAL, OPTIONAL, INTENT(IN) :: FULL

    LOGICAL :: print_full = .FALSE.
    INTEGER :: i

    IF ( PRESENT(FULL) ) print_full = FULL

    IF ( par_rank .EQ. 0 ) THEN
      PRINT *, '*************** Variables Registered ***************'
      IF( print_full ) WRITE(*,'(A30, 5A8 )') 'Name','INTGRT', 'ADPT', 'INTERP', 'SAVED', 'RESTART' 
      DO i = 1,n_vars_registered
        IF( print_full ) THEN     ! TODO: correct format for alignment with fields 
          WRITE (*, u_variable_names_fmt,ADVANCE="NO")  variableRegisterArray(i)%var_name
          WRITE (*, '(8L8)') & 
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

  END SUBROUTINE print_variable_registers


END MODULE 


