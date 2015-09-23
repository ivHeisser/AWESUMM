MODULE mod1
CONTAINS

  FUNCTION disp_message1()
    IMPLICIT NONE
    INTEGER disp_message1

    PRINT *, "From MOD1"
    disp_message1=1
  END FUNCTION disp_message1

END MODULE mod1
