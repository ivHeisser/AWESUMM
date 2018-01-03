MODULE dualtime_setup_mod
  USE precision
  USE wlt_vars !dim
  USE SGS_util !sgsmodel
  USE equations_compressible
  USE input_file_reader

  IMPLICIT NONE

  INTEGER, PROTECTED   :: &
  pseudo_time_integration_method = 3, & ! pseudo time integgration method to use
  physic_time_integration_scheme = 2    ! physical time integgration scheme to use 
  INTEGER, PROTECTED :: RKtype_pseudo = 3
  REAL (pr), PROTECTED :: dtau_original = 1.0_pr, cflmax_pseudo = 1.0_pr

  INTEGER, PROTECTED   :: &
        n_den_prev = 0, &
        n_eng_prev = 0, &
        n_var_MT_prev = 0, &
        n_den_pprev = 0, &
        n_eng_pprev = 0, &
        n_var_MT_pprev = 0

  INTEGER, ALLOCATABLE, PROTECTED :: n_mom_prev(:), n_mom_pprev(:)

CONTAINS

SUBROUTINE dualtime_read_input()
  IMPLICIT NONE
  call input_integer ('pseudo_time_integration_method',pseudo_time_integration_method, 'default', &
   '  currently only one option: 3=RK ')

  call input_integer ('physic_time_integration_scheme',physic_time_integration_scheme, 'default', &
   '  1=C-N, 2=BDF2 ')

  IF (physic_time_integration_scheme == 1) THEN 
    convcfl = .TRUE.
  ELSE IF (physic_time_integration_scheme == 2) THEN 
    convcfl = .FALSE. !For BDF2, convcfl is initialized as F for the first physical time step using TIME_INT_Crank_Nicolson. From the second time step, convcfl is set T in compressible_cal_cfl.
  END IF

  call input_integer ('RKtype_pseudo',RKtype_pseudo, 'default', '  3=RK3TVD, 4=RK4 ')

  call input_real ('dtau_original',dtau_original, 'default', '  dtau_original: original pseudo delta t')

  call input_real ('cflmax_pseudo',cflmax_pseudo, 'default', '  cflmax_pseudo: cflmax for pseudo time')
END SUBROUTINE dualtime_read_input

SUBROUTINE dualtime_setup
USE variable_mapping
IMPLICIT NONE
      !immediately previous time step
      CALL register_var( 'Density_rho_prev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

      CALL register_var( 'X_Momentum_prev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
      IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum_prev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
      IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum_prev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

      CALL register_var( 'E_Total_prev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

      IF( sgsmodel == compressible_SA ) THEN
        CALL register_var( 'mutil_prev', integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
      END IF

      !second previous time step
      IF (physic_time_integration_scheme == 2) THEN
      CALL register_var( 'Density_rho_pprev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

      CALL register_var( 'X_Momentum_pprev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
      IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum_pprev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
      IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum_pprev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

      CALL register_var( 'E_Total_pprev  ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

      IF( sgsmodel == compressible_SA ) THEN
        CALL register_var( 'mutil_pprev', integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
      END IF
      END IF !IF (physic_time_integration_scheme == 2)

END SUBROUTINE  dualtime_setup

SUBROUTINE dualtime_finalize_setup
  USE variable_mapping
  IMPLICIT NONE

    !immediately previous time step
    IF (ALLOCATED(n_mom_prev)) DEALLOCATE(n_mom_prev)
    ALLOCATE( n_mom_prev(dim) )

    n_den_prev                     = get_index('Density_rho_prev') 
    n_mom_prev(1)                  = get_index('X_Momentum_prev') 
    IF( dim .GE. 2 )n_mom_prev(2)  = get_index('Y_Momentum_prev') 
    IF( dim .GE. 3 )n_mom_prev(3)  = get_index('Z_Momentum_prev') 
    n_eng_prev = get_index('E_Total_prev') 

    IF( sgsmodel == compressible_SA ) &
    n_var_MT_prev = get_index('mutil_prev')

    !second previous time step
    IF (physic_time_integration_scheme == 2) THEN
    IF (ALLOCATED(n_mom_pprev)) DEALLOCATE(n_mom_pprev)
    ALLOCATE( n_mom_pprev(dim) )

    n_den_pprev                     = get_index('Density_rho_pprev') 
    n_mom_pprev(1)                  = get_index('X_Momentum_pprev') 
    IF( dim .GE. 2 )n_mom_pprev(2)  = get_index('Y_Momentum_pprev') 
    IF( dim .GE. 3 )n_mom_pprev(3)  = get_index('Z_Momentum_pprev') 
    n_eng_pprev = get_index('E_Total_pprev') 

    IF( sgsmodel == compressible_SA ) &
    n_var_MT_pprev = get_index('mutil_pprev')
    END IF !IF (physic_time_integration_scheme == 2)

END SUBROUTINE dualtime_finalize_setup

END MODULE dualtime_setup_mod
