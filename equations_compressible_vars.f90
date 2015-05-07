MODULE equations_compressible_vars
  USE precision
  IMPLICIT NONE
    
  ! Array indices identifying integrated variables within the solution array
  INTEGER, PUBLIC :: &
       n_var_integrated_compressible, &  ! Density
       n_var_additional_compressible     ! Total Energy
  INTEGER, PUBLIC :: &
       n_var_den, &  ! Density
       n_var_eng     ! Total Energy
  INTEGER, ALLOCATABLE, PUBLIC :: &
       n_var_mom(:), & ! Momentum
       n_var_spc(:)    ! Species mass

  INTEGER, PUBLIC :: Nspec ! Number of species

END MODULE equations_compressible_vars
