MODULE endianness_mod
 IMPLICIT NONE
CONTAINS

!
! small function that returns if the current machine is
! big/small endien 
FUNCTION big_endien()
  logical  big_endien
  big_endien = .FALSE.
END FUNCTION big_endien

END MODULE endianness_mod
 
