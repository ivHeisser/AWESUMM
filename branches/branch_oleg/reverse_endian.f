!
! reverse endian byte ordering
!
      SUBROUTINE reverse_endian( size )
      USE precision
      IMPLICIT NONE
      INTEGER   ,INTENT(IN)    :: size
      CHARACTER                :: tmp(16), tmp2(16)
      INTEGER i

      COMMON /rev_ind/ tmp

      tmp2(1:size) = tmp(1:size)
	!reverse bytes
      DO i = 1, size 
	  tmp(i) = tmp2(size-i+1)
      END DO

      END SUBROUTINE reverse_endian

