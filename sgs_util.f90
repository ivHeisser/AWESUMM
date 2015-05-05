MODULE SGS_util
  USE precision
  IMPLICIT NONE


  INTEGER, PUBLIC :: n_var_SGS       ! number of addittional equations solved for SGS model
  INTEGER, PUBLIC :: n_var_K         ! location of Ksgs  in u array
  
  INTEGER, PUBLIC :: n_var_SGSD      ! Local SGS      Dissipation                ! Spatial Adaptive Epsilon
  INTEGER, PUBLIC :: n_var_RD        ! Local Resolved Dissipation                ! Spatial Adaptive Epsilon
  INTEGER, PUBLIC :: n_var_SCL_SGSD      ! Local Scalar SGS      Dissipation                ! Spatial Adaptive Epsilon
  INTEGER, PUBLIC :: n_var_SCL_RD        ! Local Scalar Resolved Dissipation                ! Spatial Adaptive Epsilon
  LOGICAL, PUBLIC :: saveSGSD                                                    ! Spatial Adaptive Epsilon
  REAL (pr), PUBLIC :: EpsSpatial_Forcing_TimeScale                              ! Spatial Adaptive Epsilon
  
  LOGICAL   :: adaptk, deltaMij
  
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: delta

  ! Variable Thresholding:  sgs_incompressible specific
  REAL (pr) :: nu                                ! kinematic viscosity (1/Re) - need this in this module for clipping 

  !Setup of delta

END MODULE SGS_util
