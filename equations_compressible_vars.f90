MODULE equations_compressible_vars
  USE precision
  IMPLICIT NONE
    
  ! Array indices identifying integrated variables within the solution array
  INTEGER, PUBLIC :: &
       n_var_den, &  ! Density
       n_var_eng     ! Total Energy
  INTEGER, ALLOCATABLE, PUBLIC :: &
       n_var_mom(:), & ! Momentum
       n_var_spc(:)    ! Species fractional density

END MODULE equations_compressible_vars
