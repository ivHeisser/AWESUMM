MODULE equations_compressible_vars
  USE precision
  IMPLICIT NONE
    
  ! Array indices identifying integrated variables within the solution array
  INTEGER, PUBLIC :: &
       n_var_integrated_compressible = 0, &  ! Density
       n_var_additional_compressible = 0     ! Total Energy
  INTEGER, PUBLIC :: &
       n_var_den = 0, &  ! Density
       n_var_eng = 0     ! Total Energy
  INTEGER, ALLOCATABLE, PUBLIC :: &
       n_var_mom(:), & ! Momentum
       n_var_spc(:)    ! Species mass

  INTEGER, PUBLIC :: Nspec ! Number of species

  ! Reference Fluid Properties: Defined by user from user_case 
  REAL (pr), ALLOCATABLE, DIMENSION (:), PUBLIC :: &
       gr_ref, &  ! Gravitational coefficient  TODO: species based, or should be applied to all species based on density?
       bD_ref, &  ! 
       mu_ref, &  ! Dynamic Viscosity
       kk_ref, &  ! Conductivity
       cp_ref, &  ! Heat capacity at constant pressure
       MW_ref, &  ! Molecular weight 
       R_specific_ref, & ! Specific gas constant - derived from above
       cv_ref, &         ! Heat capacity at constant volume - derived from above
       gamm_ref          ! Heat capacity ratio - derived from above  

END MODULE equations_compressible_vars
