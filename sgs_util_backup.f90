MODULE SGS_util
  USE precision
  IMPLICIT NONE


  INTEGER, PUBLIC :: n_var_SGS       ! number of addittional equations solved for SGS model
  INTEGER, PUBLIC :: n_var_K         ! location of Ksgs  in u array
  
  INTEGER, PUBLIC :: n_var_SGSD      ! Local SGS      Dissipation                ! Spatial Adaptive Epsilon
  INTEGER, PUBLIC :: n_var_RD        ! Local Resolved Dissipation                ! Spatial Adaptive Epsilon
  LOGICAL, PUBLIC :: saveSGSD                                                    ! Spatial Adaptive Epsilon
  REAL (pr), PUBLIC :: EpsSpatial_Forcing_TimeScale                              ! Spatial Adaptive Epsilon
  
  LOGICAL   :: adaptk, deltaMij
  
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: delta

  ! Variable Thresholding:  sgs_incompressible specific
  REAL (pr) :: nu                                ! kinematic viscosity (1/Re) - need this in this module for clipping 

! Model numbers
  INTEGER, PARAMETER:: sgsmodel_none  = 0  ! 0 - none 
!
! Incompressible SGS models
!
  INTEGER, PARAMETER:: sgsmodel_fixSM = 1  ! 1 - fixed parameter Smagorinsky (fixSM)
  INTEGER, PARAMETER:: sgsmodel_dynSM = 2  ! 2 - local dynamic Smagorinsky model (dynSM)
  INTEGER, PARAMETER:: sgsmodel_GDM   = 3  ! 3 - global dynamic Smagorinsky (GDM), 
  INTEGER, PARAMETER:: sgsmodel_LDM   = 4  ! 4 - Lagrangian dynamic Smagorinsky model (LDM)
  INTEGER, PARAMETER:: sgsmodel_DSM   = 5  ! 5 - dynamic structure model (DSM), 
  INTEGER, PARAMETER:: sgsmodel_LKM   = 6  ! 6 - localized kinetic energy based model (LKM)
  INTEGER, PARAMETER:: sgsmodel_LDKMB = 7  ! 7 - localized dynamic(based on Bardina) kinetic energy based model (LDKMB)
  INTEGER, PARAMETER:: sgsmodel_LDKMG = 8  ! 8 - localized dynamic(based on Germano) kinetic energy based model (LDKMG)
!
! Incompressible URANS models
!
  INTEGER, PARAMETER:: sgsmodel_KEPS  = 9  !  k/epsilon model (KEPS)   NOT READY             
  INTEGER, PARAMETER:: sgsmodel_KOME  = 10 !  k/omega model (KOME)
  INTEGER, PARAMETER:: sgsmodel_KOMET = 11 !  k/tau model (KOMET)      NOT READY
  INTEGER, PARAMETER:: sgsmodel_max   = 20 ! maximum index for incompressible SGS and URANS models
!
! Compressible URANS models (sgsmodel > sgsmodel_max)
!
  INTEGER, PARAMETER:: compressible_KEPS  = sgsmodel_max + 1   !  k/epsilon model (KEPS)   NOT READY             
  INTEGER, PARAMETER:: compressible_KOME  = sgsmodel_max + 2   !  k/omega model (KOME)
  INTEGER, PARAMETER:: compressible_KOMET = sgsmodel_max + 3   !  k/tau model (KOMET)      NOT READY
  INTEGER, PARAMETER:: compressible_SA = sgsmodel_max + 4   !  Spalart-Allmaras model







  !Setup of delta

END MODULE SGS_util
