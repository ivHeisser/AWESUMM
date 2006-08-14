!
! Variables that control debugging and timing
!
MODULE debug_vars
  LOGICAL   :: flag_timing            ! add extra timing calls
  INTEGER   :: debug_level            ! Set debug level for print statements.
                                      ! 0 - no debug statements
									  ! 1 - light debug statements, Things common to all dbs, solvers
									  ! 2 - db specific debug statements, solver specific debug statements

  LOGICAL   :: debug_zero_allocated_mem ! if true, allocated memory is zeroed out, in some places

END MODULE debug_vars
