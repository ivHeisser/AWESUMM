!
! Variables that control debugging and timing
!
MODULE debug_vars

  
  INTEGER, PUBLIC :: debug_level      ! Set debug level for print statements:
  ! it is integer in db_lines:
  !   0  - no debug statements
  !   1  - light debug statements, Things common to all dbs, solvers
  !   2  - db specific debug statements, solver specific debug statements
  ! 
  ! it is a bit flag in db_wrk/db_tree:
  !   1  - print statistics from MAIN
  !   2  - print statistics from vector utilities and sgs_incompressible module
  !   4  - print statistics after each internal subroutine call from ADAPT_GRID
  !   8  - print info inside DB specific subroutines

  
  INTEGER, PUBLIC :: debug_c_diff_fast
  !   0- nothing
  !   1- derivative MIN/MAXVALS are printed in c_diff_fast
  !   2- low level du calculations echoed
  

  LOGICAL, PUBLIC :: flag_timing              ! add extra timing calls
  LOGICAL, PUBLIC :: debug_zero_allocated_mem ! if true, allocated memory is zeroed out, in some places				  
  LOGICAL   ,SAVE ::  debug_zero_db =.FALSE.  ! explicitly zero all db storage between use  

  LOGICAL, PUBLIC :: debug_force_wrk_wlt_order ! sort db_tree wavelets in db_wrk order (slow, use for debugging only)
  
  PUBLIC :: experimental_feature_stop         ! print experimental warning and terminate
  
CONTAINS
  
  !
  ! print warning that the current feature is experimental
  !  and terminate 
  SUBROUTINE experimental_feature_stop (call_parent_name)
    CHARACTER*(*), INTENT(IN) :: call_parent_name
    
    WRITE (*,'("---------------------- WARNING ----------------------")')
    WRITE (*,'("         The current feature is experimental         ")')
    WRITE (*,'("           and to be used at your own risk           ")')
    WRITE (*,'("-----------------------------------------------------")')
    WRITE (*,'(" Called from: ",A)') call_parent_name
    WRITE (*,'("")')
    WRITE (*,'(" Terminating ...")')
    STOP
    
  END SUBROUTINE experimental_feature_stop

END MODULE debug_vars
