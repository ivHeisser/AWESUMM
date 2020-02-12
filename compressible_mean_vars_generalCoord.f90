MODULE compressible_mean_vars  

  USE precision
  USE equations_compressible
  USE pde

  INTEGER,              PROTECTED :: &
    n_den_avg   = 0, &       ! Density Reynolds Average
    n_den_flt   = 0, &       ! Density Reynolds Fluctuation
    n_den_flt_rms   = 0, &   ! Density Reynolds Fluctuation root mean square
    n_eng_avg   = 0, &       ! Energy Reynolds Average
    n_eng_flt   = 0, &       ! Energy Reynolds Fluctuation
    n_eng_flt_rms   = 0, &   ! Energy Reynolds Fluctuation root mean square
    n_prs_avg   = 0, &       ! Pressure Reynolds Average
    n_prs_flt   = 0, &       ! Pressure Reynolds Fluctuation
    n_prs_flt_rms   = 0, &   ! Pressure Reynolds Fluctuation root mean square
    n_temp_avg   = 0, &      ! Temperature Reynolds Average
    n_temp_flt   = 0, &      ! Temperature Reynolds Fluctuation
    n_temp_flt_rms   = 0     ! Temperature Reynolds Fluctuation root mean square
  INTEGER, ALLOCATABLE, PROTECTED :: &
    n_mom_avg(:), &          ! Momentum vector Reynolds Average
    n_mom_flt(:), &          ! Momemtum vector Reynolds Fluctuation components
    n_spc_avg(:), &          ! Species mass fraction array
    n_spc_flt(:), &      ! Species mass fraction array
    n_spc_flt_rms(:), &      ! Species mass fraction array
    n_stress_avg(:)          ! Reynolds stresses

  INTEGER, PROTECTED :: adaptmom_avg = 0
  INTEGER, PRIVATE :: adaptden_avg = 0, adapteng_avg = 0, adaptspc_avg = 0, adaptprs_avg = 0, adapttmp_avg = 0
  INTEGER, PROTECTED :: adaptmom_flt = 0 
  INTEGER, PRIVATE :: adaptden_flt = 0, adapteng_flt = 0, adaptspc_flt = 0, adaptprs_flt = 0, adapttmp_flt = 0      ! these flags for root mean square variables
  INTEGER, PRIVATE :: adaptden_flt_ = 0, adapteng_flt_ = 0, adaptspc_flt_ = 0, adaptprs_flt_ = 0, adapttmp_flt_ = 0 ! these flags for original fluctuating variables
  INTEGER, PRIVATE :: adaptmom_flt_sclcoeff_Spatial = 0, adaptden_flt_sclcoeff_Spatial = 0, adapteng_flt_sclcoeff_Spatial = 0, adaptspc_flt_sclcoeff_Spatial = 0, adaptprs_flt_sclcoeff_Spatial = 0, adapttmp_flt_sclcoeff_Spatial = 0
  INTEGER, ALLOCATABLE, PRIVATE :: adaptstress_avg(:)

  REAL (pr), PRIVATE :: momScale_avg=1.0_pr, denScale_avg=1.0_pr, engScale_avg=1.0_pr, specScale_avg=1.0_pr, prsScale_avg=1.0_pr, tempScale_avg=1.0_pr
  REAL (pr), PRIVATE :: momScale_flt=1.0_pr, denScale_flt=1.0_pr, engScale_flt=1.0_pr, specScale_flt=1.0_pr, prsScale_flt=1.0_pr, tempScale_flt=1.0_pr
  REAL (pr), PRIVATE :: momScale_flt_RANS=1.0_pr, denScale_flt_RANS=1.0_pr, engScale_flt_RANS=1.0_pr, specScale_flt_RANS=1.0_pr, prsScale_flt_RANS=1.0_pr, tempScale_flt_RANS=1.0_pr
  REAL (pr), PRIVATE :: momScale_flt_LES=1.0_pr,  denScale_flt_LES=1.0_pr,  engScale_flt_LES=1.0_pr,  specScale_flt_LES=1.0_pr,  prsScale_flt_LES=1.0_pr,  tempScale_flt_LES=1.0_pr
  REAL (pr), ALLOCATABLE, PRIVATE :: stressScale_avg(:)

  LOGICAL, PROTECTED :: saveReyAvgInt = .FALSE.   ! Save Reynolds averaged integrated variables
  LOGICAL, PROTECTED :: saveReyAvgFlt = .FALSE.   ! Save Reynolds averaged fluctuation variables
  LOGICAL, PROTECTED :: saveReyAvgPrs = .FALSE.   ! Save Reynolds averaged pressure
  LOGICAL, PROTECTED :: saveReyAvgTmp = .FALSE.   ! Save Reynolds averaged temperature
  LOGICAL, PROTECTED :: saveReyStrRsv = .FALSE.   ! Save resolved Reynolds stresses
  LOGICAL, PROTECTED :: saveReyStrMdl = .FALSE.   ! Save modeled Reynolds stresses (used in SGS and URANS modules)
  LOGICAL, PROTECTED :: saveReyAvgRANS = .FALSE.  ! Save Reynolds averaged URANS variables (used in URANS modules)

  REAL (pr), PROTECTED :: avg_timestart = 0.0_pr, avg_timescale
  LOGICAL, PROTECTED   :: restart_ReyAvg = .FALSE., exp_avg = .FALSE.

  INTEGER, PROTECTED :: flt_scale_meth

  LOGICAL, PROTECTED :: IC_prev_scales, IC_prev_scales_write

  LOGICAL, PROTECTED :: restart_ReyFlt

  PRIVATE :: setup_sclcoeff_Spatial

  PUBLIC :: &
    compressible_mean_read_input, &
    compressible_setup_mean, &
    compressible_finalize_setup_mean, &
    compressible_cal_mean, &
    compressible_mean_scales

CONTAINS

  SUBROUTINE compressible_mean_read_input()
    IMPLICIT NONE
    LOGICAL :: fail

    call input_logical ('saveReyAvgInt',saveReyAvgInt,'stop',         'saveReyAvgInt: if T adds and saves Reynolds Averaged Integrated vars')
    call input_logical ('saveReyAvgFlt',saveReyAvgFlt,'stop',         'saveReyAvgFlt: if T adds and saves Reynolds Fluctuation vars')
    call input_logical ('saveReyAvgPrs',saveReyAvgPrs,'stop',         'saveReyAvgPrs: if T adds and saves Reynolds averaged pressure                  ')
    IF (savetmp) call input_logical ('saveReyAvgTmp',saveReyAvgTmp,'stop',         'saveReyAvgTmp: if T adds and saves Reynolds averaged temperature               ')
    call input_logical ('saveReyStrRsv',saveReyStrRsv,'stop',         'saveReyStrRsv: if T adds and saves resolved Reynolds stresses                  ')
    call input_logical ('saveReyStrMdl',saveReyStrMdl,'default',         'saveReyStrMdl: if T adds and saves modeled Reynolds stresses                   ')
    call input_logical ('saveReyAvgRANS',saveReyAvgRANS,'default',      'saveReyAvgRANS: if T adds and saves Reynolds averaged URANS variables           ')

    call input_real    ('avg_timestart',avg_timestart,'stop',       '   avg_timestart: starting time for Reynolds averaging') 
    call input_logical ('restart_ReyAvg',restart_ReyAvg,'stop',       '   restart_ReyAvg: restart Reynolds averaging') 
    call input_logical ('exp_avg',exp_avg,'default',       '   exp_avg: if T uses exponential moving average (Reynolds Avg)')
    IF (exp_avg) call input_real    ('avg_timescale',avg_timescale,'stop',       '   avg_timescale: exponential moving average timescale (Reynolds Avg)')

    restart_ReyFlt = .FALSE.
    call input_logical ('restart_ReyFlt',restart_ReyFlt,'default',       '   restart_ReyFlt: restart Reynolds averaging fluctuations') 

    call input_integer ('adaptden_avg',adaptden_avg,'default',         'adapt on density avg: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptden_flt',adaptden_flt,'default',         'adapt on density flt rms: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptden_flt_',adaptden_flt_,'default',         'adapt on density flt: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptden_flt_sclcoeff_Spatial',adaptden_flt_sclcoeff_Spatial,'default',         'adapt on density flt with sclcoeff_Spatial: 0 - off, 1 - on')
    call input_real    ('denScale_avg',denScale_avg,'default',         '   denScale_avg: scale/coefficient for density avg')
    call input_real    ('denScale_flt',denScale_flt,'default',         '   denScale_flt: scale/coefficient for density flt')
    call input_real    ('denScale_flt_RANS',denScale_flt_RANS,'default',         '   denScale_flt_RANS: scale/coefficient for density flt')
    call input_real    ('denScale_flt_LES',denScale_flt_LES,'default',           '   denScale_flt_LES: scale/coefficient for density flt')

    call input_integer ('adaptmom_avg',adaptmom_avg,'default',         'adapt on momentum avg: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptmom_flt',adaptmom_flt,'default',         'adapt on momentum flt: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptmom_flt_sclcoeff_Spatial',adaptmom_flt_sclcoeff_Spatial,'default',         'adapt on momentum flt with sclcoeff_Spatial: 0 - off, 1 - on')
    call input_real    ('momScale_avg',momScale_avg,'default',         '   momScale_avg: scale/coefficient for momentum avg')
    call input_real    ('momScale_flt',momScale_flt,'default',         '   momScale_flt: scale/coefficient for momentum flt')
    call input_real    ('momScale_flt_RANS',momScale_flt_RANS,'default',         '   momScale_flt_RANS: scale/coefficient for momentum flt')
    call input_real    ('momScale_flt_LES',momScale_flt_LES,'default',           '   momScale_flt_LES: scale/coefficient for momentum flt')

    call input_integer ('adapteng_avg',adapteng_avg,'default',         'adapt on total engery avg: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adapteng_flt',adapteng_flt,'default',         'adapt on total engery flt rms: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adapteng_flt_',adapteng_flt_,'default',         'adapt on total engery flt: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adapteng_flt_sclcoeff_Spatial',adapteng_flt_sclcoeff_Spatial,'default',         'adapt on total engery flt with sclcoeff_Spatial: 0 - off, 1 - on')
    call input_real    ('engScale_avg',engScale_avg,'default',         '   engScale_avg: scale/coefficient for total energy avg')
    call input_real    ('engScale_flt',engScale_flt,'default',         '   engScale_flt: scale/coefficient for total energy flt')
    call input_real    ('engScale_flt_RANS',engScale_flt_RANS,'default',         '   engScale_flt_RANS: scale/coefficient for total energy flt')
    call input_real    ('engScale_flt_LES',engScale_flt_LES,'default',           '   engScale_flt_LES: scale/coefficient for total energy flt')

    call input_integer ('adaptspc_avg',adaptspc_avg,'default',         'adapt on species avg: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptspc_flt',adaptspc_flt,'default',         'adapt on species flt rms: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptspc_flt_',adaptspc_flt_,'default',         'adapt on species flt: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptspc_flt_sclcoeff_Spatial',adaptspc_flt_sclcoeff_Spatial,'default',         'adapt on species flt with sclcoeff_Spatial: 0 - off, 1 - on')
    call input_real   ('spcScale_avg',specScale_avg,'default',         '   specScale_avg: scale/coefficient for species avg')
    call input_real   ('spcScale_flt',specScale_flt,'default',         '   specScale_flt: scale/coefficient for species flt')
    call input_real   ('spcScale_flt_RANS',specScale_flt_RANS,'default',         '   specScale_flt_RANS: scale/coefficient for species flt')
    call input_real   ('spcScale_flt_LES',specScale_flt_LES,'default',           '   specScale_flt_LES: scale/coefficient for species flt')

    call input_integer ('adaptprs_avg',adaptprs_avg,'default',         'adapt on pressure avg: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptprs_flt',adaptprs_flt,'default',         'adapt on pressure flt rms: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptprs_flt_',adaptprs_flt_,'default',         'adapt on pressure flt: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adaptprs_flt_sclcoeff_Spatial',adaptprs_flt_sclcoeff_Spatial,'default',         'adapt on pressure flt with sclcoeff_Spatial : 0 - off, 1 - on')
    call input_real    ('prsScale_avg',prsScale_avg,'default',         '   prsScale_avg: scale/coefficient for pressure avg')
    call input_real    ('prsScale_flt',prsScale_flt,'default',         '   prsScale_flt: scale/coefficient for pressure flt')
    call input_real    ('prsScale_flt_RANS',prsScale_flt_RANS,'default',         '   prsScale_flt_RANS: scale/coefficient for pressure flt')
    call input_real    ('prsScale_flt_LES',prsScale_flt_LES,'default',         '   prsScale_flt_RANS: scale/coefficient for pressure flt')

    call input_integer ('adapttmp_avg',adapttmp_avg,'default',         'adapt on temperature avg: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adapttmp_flt',adapttmp_flt,'default',         'adapt on temperature flt rms: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adapttmp_flt_',adapttmp_flt_,'default',         'adapt on temperature flt: 0 - off, 1 - const scale, 2 - dynamic scale')
    call input_integer ('adapttmp_flt_sclcoeff_Spatial',adapttmp_flt_sclcoeff_Spatial,'default',         'adapt on temperature flt with sclcoeff_Spatial: 0 - off, 1 - on')
    call input_real  ('tempScale_avg',tempScale_avg,'default',         '   tempScale_avg: scale/coefficient for temperature avg')
    call input_real  ('tempScale_flt',tempScale_flt,'default',         '   tempScale_flt: scale/coefficient for temperature flt')
    call input_real  ('tempScale_flt_RANS',tempScale_flt_RANS,'default',         '   tempScale_flt_RANS: scale/coefficient for temperature flt')
    call input_real  ('tempScale_flt_LES',tempScale_flt_LES,'default',         '   tempScale_flt_LES: scale/coefficient for temperature flt')

    IF (ALLOCATED(adaptstress_avg)) DEALLOCATE(adaptstress_avg)
    ALLOCATE( adaptstress_avg(dim*(dim+1)/2) )
    adaptstress_avg(:) = 0

    call input_integer_vector ('adaptstress_avg',adaptstress_avg(1:dim*(dim+1)/2),dim*(dim+1)/2,'default',         'adapt on < u_i u_j >: 0 - off, 1 - const scale, 2 - dynamic scale')

    IF (ALLOCATED(stressScale_avg)) DEALLOCATE(stressScale_avg)
    ALLOCATE( stressScale_avg(dim*(dim+1)/2) )
    stressScale_avg(:) = 1.0_pr

    call input_real_vector ('stressScale_avg',stressScale_avg(1:dim*(dim+1)/2),dim*(dim+1)/2,'default',         'stressScale_avg: scale/coefficient for < u_i u_j > with index order: 11, 12, 22, 13, 23, 33')

    flt_scale_meth = 0
    call input_integer ('flt_scale_meth',flt_scale_meth,'default',         '   flt_scale_meth: Scale method for the fluctuation variables, 0 - defaults to global method, 1 - forces to use Linf')

    IC_prev_scales = .FALSE.
    call input_logical ('IC_prev_scales',IC_prev_scales,'default', 'IC_prev_scales: T to initialize global scales by reading scales input file at restart' )

    IC_prev_scales_write = .TRUE.
    call input_logical ('IC_prev_scales_write',IC_prev_scales_write,'default', 'IC_prev_scales_write: T to write global scales for initial global scales read at restart' )
 

    ! Sanity checks
    fail = .FALSE.
    IF ( adaptden_avg .LT. 0 .OR. adaptden_avg .GT. 2 )     fail = .TRUE. 
    IF ( adaptmom_avg .LT. 0 .OR. adaptmom_avg .GT. 2 )     fail = .TRUE. 
    IF ( adapteng_avg .LT. 0 .OR. adapteng_avg .GT. 2 )     fail = .TRUE. 
    IF ( adaptspc_avg .LT. 0 .OR. adaptspc_avg .GT. 2 )     fail = .TRUE. 
    IF ( adaptprs_avg .LT. 0 .OR. adaptprs_avg .GT. 2 )     fail = .TRUE. 
    IF ( adapttmp_avg .LT. 0 .OR. adapttmp_avg .GT. 2 )     fail = .TRUE. 
    IF ( adaptmom_flt .LT. 0 .OR. adaptmom_flt .GT. 2 )     fail = .TRUE. 
    IF ( adaptden_flt .LT. 0 .OR. adaptden_flt .GT. 2 )     fail = .TRUE. 
    IF ( adapteng_flt .LT. 0 .OR. adapteng_flt .GT. 2 )     fail = .TRUE. 
    IF ( adaptspc_flt .LT. 0 .OR. adaptspc_flt .GT. 2 )     fail = .TRUE. 
    IF ( adaptprs_flt .LT. 0 .OR. adaptprs_flt .GT. 2 )     fail = .TRUE. 
    IF ( adapttmp_flt .LT. 0 .OR. adapttmp_flt .GT. 2 )     fail = .TRUE. 
    IF ( adaptden_flt_ .LT. 0 .OR. adaptden_flt_ .GT. 2 )     fail = .TRUE. 
    IF ( adapteng_flt_ .LT. 0 .OR. adapteng_flt_ .GT. 2 )     fail = .TRUE. 
    IF ( adaptspc_flt_ .LT. 0 .OR. adaptspc_flt_ .GT. 2 )     fail = .TRUE. 
    IF ( adaptprs_flt_ .LT. 0 .OR. adaptprs_flt_ .GT. 2 )     fail = .TRUE. 
    IF ( adapttmp_flt_ .LT. 0 .OR. adapttmp_flt_ .GT. 2 )     fail = .TRUE. 
    IF ( fail ) THEN
       IF (par_rank .EQ. 0) PRINT *, "ERROR: bad value for one of the adapt flags.  Pleach check that all are between 0 and 2.  Exiting..."
       CALL parallel_finalize()
       STOP
    END IF
  END SUBROUTINE compressible_mean_read_input

  SUBROUTINE compressible_setup_mean
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    CHARACTER (LEN=u_variable_name_len) :: specname 
    LOGICAL :: tmp_adapt, tmp_save, tmp2_adapt

    ! Reynolds Averaged integrated variables
    IF (saveReyAvgInt ) THEN

      ! Density AVG
      tmp_adapt = (adaptden_avg .GT. 0) 
      CALL register_var( 'Density_rho_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

      ! Momentum AVG
      tmp_adapt = (adaptmom_avg .GT. 0) .AND. .NOT. adaptvelonly
      CALL register_var( 'X_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
     IF(.NOT. cylindrical_pde) THEN

      IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

     ELSE !cylindrical_pde

      IF( dim .GE. 2 ) CALL register_var( 'R_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      IF( dim .GE. 3 ) CALL register_var( 'T_Momentum_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

     END IF !cylidrical_pde

      ! Energy AVG
      tmp_adapt = (adapteng_avg .GT. 0) .AND. .NOT. adaptengonly
      CALL register_var( 'E_Total_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),    interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

      ! Species AVG
      tmp_adapt = (adaptspc_avg .GT. 0) .AND. .NOT. adaptspconly
      IF (Nspec>1) THEN
        DO l=1,Nspecm      
            WRITE (specnum,'(I8)') l          
            WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_AVG  '
            CALL register_var( specname,  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
                exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        END DO
      END IF

      IF (saveReyAvgFlt ) THEN

        ! Density FLT root mean square
        tmp_adapt = (adaptden_flt .GT. 0) 
        tmp2_adapt= (adaptden_flt_sclcoeff_Spatial .GT. 0) 
        CALL register_var( 'Density_rho_FLT  ',  integrated=.FALSE.,  adapt=(/(adaptden_flt_ .GT. 0),(adaptden_flt_ .GT. 0)/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
        CALL register_var( 'Density_rho_FLT_MS  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )

        ! Momentum FLT
        tmp_adapt = (adaptmom_flt .GT. 0) .AND. .NOT. adaptvelonly
        tmp2_adapt= (adaptmom_flt_sclcoeff_Spatial .GT. 0) .AND. .NOT. adaptvelonly
        CALL register_var( 'X_Momentum_FLT  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
       IF(.NOT. cylindrical_pde) THEN

        IF( dim .GE. 2 ) CALL register_var( 'Y_Momentum_FLT  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
        IF( dim .GE. 3 ) CALL register_var( 'Z_Momentum_FLT  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )

       ELSE !cylindrical_pde

        IF( dim .GE. 2 ) CALL register_var( 'R_Momentum_FLT  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
        IF( dim .GE. 3 ) CALL register_var( 'T_Momentum_FLT  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )

       END IF !cylindrical_pde

        ! Energy FLT root mean square
        tmp_adapt = (adapteng_flt .GT. 0) .AND. .NOT. adaptengonly
        tmp2_adapt= (adapteng_flt_sclcoeff_Spatial .GT. 0) .AND. .NOT. adaptengonly 
        CALL register_var( 'E_Total_FLT  ',  integrated=.FALSE.,  adapt=(/(adapteng_flt_ .GT. 0),(adapteng_flt_ .GT. 0)/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
        CALL register_var( 'E_Total_FLT_MS  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )

        ! Species FLT root mean square
        tmp_adapt = (adaptspc_flt .GT. 0) .AND. .NOT. adaptspconly
        tmp2_adapt= (adaptspc_flt_sclcoeff_Spatial .GT. 0) .AND. .NOT. adaptspconly 
        IF (Nspec>1) THEN
          DO l=1,Nspecm      
              WRITE (specnum,'(I8)') l          
              WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_FLT  '
              CALL register_var( specname,  integrated=.FALSE.,  adapt=(/(adaptspc_flt_ .GT. 0),(adaptspc_flt_ .GT. 0)/),   interpolate=(/.TRUE.,.TRUE./), &
                  exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
              WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_FLT_MS  '
              CALL register_var( specname,  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
                  exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
          END DO
        END IF

      END IF ! saveReyAvgFlt

    END IF ! saveReyAvgInt

    ! <p> - pressrue
    IF (saveReyAvgPrs ) THEN
      ! Pressure AVG
      tmp_adapt = (adaptprs_avg .GT. 0) 
      CALL register_var( 'Pressure_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

      IF (saveReyAvgFlt ) THEN
        ! Pressure FLT mean square
        tmp_adapt = (adaptprs_flt .GT. 0) 
        tmp2_adapt= (adaptprs_flt_sclcoeff_Spatial .GT. 0) 
        CALL register_var( 'Pressure_FLT  ',  integrated=.FALSE.,  adapt=(/(adaptprs_flt_ .GT. 0),(adaptprs_flt_ .GT. 0)/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
        CALL register_var( 'Pressure_FLT_MS  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
      END IF ! saveReyAvgFlt
      
    END IF ! saveReyAvgPrs

    ! <T> - temperature
    IF (savetmp) THEN 
    IF (saveReyAvgTmp ) THEN
      ! Temperature AVG
      tmp_adapt = (adapttmp_avg .GT. 0) 
      CALL register_var( 'Temperature_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )

      IF (saveReyAvgFlt ) THEN
        ! Temperature FLT mean square
        tmp_adapt = (adapttmp_flt .GT. 0) 
        tmp2_adapt= (adapttmp_flt_sclcoeff_Spatial .GT. 0) 
        CALL register_var( 'Temperature_FLT  ',  integrated=.FALSE.,  adapt=(/(adapttmp_flt_ .GT. 0),(adapttmp_flt_ .GT. 0)/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
        CALL register_var( 'Temperature_FLT_MS  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg, adapt_sclcoeff_Spatial=(/tmp2_adapt,tmp2_adapt/) )
      END IF ! saveReyAvgFlt
      
    END IF ! saveReyAvgTmp
    END IF ! savetmp

    ! <rho*u_i*u_j> - Reynolds stresses
    IF (saveReyStrRsv ) THEN
      tmp_adapt = (adaptstress_avg(1) .GT. 0)
      CALL register_var( 'XX_Stress_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      IF( dim .GE. 2 ) THEN
        tmp_adapt = (adaptstress_avg(2) .GT. 0)
        CALL register_var( 'XY_Stress_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        tmp_adapt = (adaptstress_avg(3) .GT. 0)
        CALL register_var( 'YY_Stress_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      END IF
      IF( dim .GE. 3 ) THEN
        tmp_adapt = (adaptstress_avg(4) .GT. 0)
        CALL register_var( 'XZ_Stress_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        tmp_adapt = (adaptstress_avg(5) .GT. 0)
        CALL register_var( 'YZ_Stress_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        tmp_adapt = (adaptstress_avg(6) .GT. 0)
        CALL register_var( 'ZZ_Stress_AVG  ',  integrated=.FALSE.,  adapt=(/tmp_adapt,tmp_adapt/),   interpolate=(/.TRUE.,.TRUE./), &  
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      END IF
    END IF ! saveReyStrRsv

  END SUBROUTINE compressible_setup_mean

  SUBROUTINE compressible_finalize_setup_mean
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    CHARACTER (LEN=u_variable_name_len) :: specname 

    ! Allocate variable indices
    IF (ALLOCATED(n_mom_avg)) DEALLOCATE(n_mom_avg)
    IF (ALLOCATED(n_mom_flt)) DEALLOCATE(n_mom_flt)
    IF (ALLOCATED(n_spc_avg)) DEALLOCATE(n_spc_avg)
    IF (ALLOCATED(n_spc_flt)) DEALLOCATE(n_spc_flt)
    IF (ALLOCATED(n_spc_flt_rms)) DEALLOCATE(n_spc_flt_rms)
    ALLOCATE( n_mom_avg(dim) )
    ALLOCATE( n_mom_flt(dim) )
    IF( Nspec .GT. 1 ) ALLOCATE(n_spc_avg(Nspecm), n_spc_flt(Nspecm), n_spc_flt_rms(Nspecm))  ! Only allocate species fields if the total number of species is greater than one

    ! Integrated Variables - Reynolds averaging 
    n_den_avg                     = get_index('Density_rho_AVG') 
    n_den_flt                     = get_index('Density_rho_FLT') 
    n_den_flt_rms                 = get_index('Density_rho_FLT_MS') 
    n_mom_avg(1)                  = get_index('X_Momentum_AVG') 
   IF(.NOT. cylindrical_pde) THEN
    IF( dim .GE. 2 )n_mom_avg(2)  = get_index('Y_Momentum_AVG') 
    IF( dim .GE. 3 )n_mom_avg(3)  = get_index('Z_Momentum_AVG') 
   ELSE !cylindrical_pde
    IF( dim .GE. 2 )n_mom_avg(2)  = get_index('R_Momentum_AVG') 
    IF( dim .GE. 3 )n_mom_avg(3)  = get_index('T_Momentum_AVG') 
   END IF !cylindrical_pde
    n_mom_flt(1)                  = get_index('X_Momentum_FLT') 
   IF(.NOT. cylindrical_pde) THEN
    IF( dim .GE. 2 )n_mom_flt(2)  = get_index('Y_Momentum_FLT') 
    IF( dim .GE. 3 )n_mom_flt(3)  = get_index('Z_Momentum_FLT') 
   ELSE !cylindrical_pde
    IF( dim .GE. 2 )n_mom_flt(2)  = get_index('R_Momentum_FLT') 
    IF( dim .GE. 3 )n_mom_flt(3)  = get_index('T_Momentum_FLT') 
   END IF !cylindrical_pde
    n_eng_avg = get_index('E_Total_AVG') 
    n_eng_flt = get_index('E_Total_FLT') 
    n_eng_flt_rms = get_index('E_Total_FLT_MS') 
    IF (Nspec>1) THEN
      DO i=1,Nspecm
        WRITE (specnum,'(I8)') l          
        WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_AVG '
        n_spc_avg(i) = get_index(specname) 
        WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_FLT '
        n_spc_flt(i) = get_index(specname) 
        WRITE (specname, u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'_FLT_MS '
        n_spc_flt_rms(i) = get_index(specname) 
      END DO
    END IF

    IF (adaptden_avg .GT. 0) scaleCoeff(n_den_avg)    = denScale_avg
    IF (adaptden_flt_ .GT. 0) scaleCoeff(n_den_flt)    = denScale_flt
    IF (adaptden_flt .GT. 0) scaleCoeff(n_den_flt_rms)    = denScale_flt

    IF (adaptmom_avg .GT. 0) scaleCoeff(n_mom_avg(1:dim))    = momScale_avg
    IF (adaptmom_flt .GT. 0) scaleCoeff(n_mom_flt(1:dim))    = momScale_flt

    IF (adapteng_avg .GT. 0) scaleCoeff(n_eng_avg)    = engScale_avg
    IF (adapteng_flt_ .GT. 0) scaleCoeff(n_eng_flt)    = engScale_flt
    IF (adapteng_flt .GT. 0) scaleCoeff(n_eng_flt_rms)    = engScale_flt

    IF (adaptspc_avg .GT. 0 .AND. Nspec .GT. 1) scaleCoeff(n_spc_avg(1):n_spc_avg(Nspecm)) = specScale_avg
    IF (adaptspc_flt_ .GT. 0 .AND. Nspec .GT. 1) scaleCoeff(n_spc_flt(1):n_spc_flt(Nspecm)) = specScale_flt
    IF (adaptspc_flt .GT. 0 .AND. Nspec .GT. 1) scaleCoeff(n_spc_flt_rms(1):n_spc_flt_rms(Nspecm)) = specScale_flt

    ! Pressure
    n_prs_avg                  = get_index('Pressure_AVG') 
    n_prs_flt                  = get_index('Pressure_FLT') 
    n_prs_flt_rms               = get_index('Pressure_FLT_MS') 
    IF (adaptprs_avg .GT. 0) scaleCoeff(n_prs_avg)    = prsScale_avg
    IF (adaptprs_flt_ .GT. 0) scaleCoeff(n_prs_flt)    = prsScale_flt
    IF (adaptprs_flt .GT. 0) scaleCoeff(n_prs_flt_rms)    = prsScale_flt

    ! Temperature
    n_temp_avg                  = get_index('Temperature_AVG') 
    n_temp_flt                  = get_index('Temperature_FLT') 
    n_temp_flt_rms               = get_index('Temperature_FLT_MS') 
    IF (adapttmp_avg .GT. 0) scaleCoeff(n_temp_avg)    = tempScale_avg
    IF (adapttmp_flt_ .GT. 0) scaleCoeff(n_temp_flt)    = tempScale_flt
    IF (adapttmp_flt .GT. 0) scaleCoeff(n_temp_flt_rms)    = tempScale_flt

    ! Reynolds stresses 
    IF (ALLOCATED(n_stress_avg)) DEALLOCATE(n_stress_avg)
    ALLOCATE( n_stress_avg(dim*(dim+1)/2) )
    n_stress_avg(1)      = get_index('XX_Stress_AVG') 
    IF( dim .GE. 2 )THEN
        n_stress_avg(2)  = get_index('XY_Stress_AVG') 
        n_stress_avg(3)  = get_index('YY_Stress_AVG') 
    END IF
    IF( dim .GE. 3 )THEN
        n_stress_avg(4)  = get_index('XZ_Stress_AVG') 
        n_stress_avg(5)  = get_index('YZ_Stress_AVG') 
        n_stress_avg(6)  = get_index('ZZ_Stress_AVG') 
    END IF

    IF (ANY(adaptstress_avg(:) .GT. 0)) THEN
      scaleCoeff(n_stress_avg(1)) = stressScale_avg(1)
      IF (dim .GE. 2) THEN
      scaleCoeff(n_stress_avg(2)) = stressScale_avg(2)
      scaleCoeff(n_stress_avg(3)) = stressScale_avg(3)
      END IF
      IF (dim .GE. 3) THEN
      scaleCoeff(n_stress_avg(4)) = stressScale_avg(4)
      scaleCoeff(n_stress_avg(5)) = stressScale_avg(5)
      scaleCoeff(n_stress_avg(6)) = stressScale_avg(6)
      END IF
    END IF

    CALL setup_sclcoeff_Spatial()

  END SUBROUTINE compressible_finalize_setup_mean

  SUBROUTINE compressible_cal_mean( t_local, flag )
    USE field
    IMPLICIT NONE

    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    INTEGER :: i
    REAL (pr) :: relax_avg, dt_avg
    LOGICAL, SAVE :: first_call = .TRUE.

    dt_avg = ABS( t_local - avg_timestart )
    IF (exp_avg) THEN
      relax_avg = dt / avg_timescale
    ELSE
      relax_avg = dt / (dt_avg + dt)
    END IF

    ! Reynolds Averaged integrated variables
    IF (saveReyAvgInt ) THEN

      IF( (restart_ReyAvg .OR. IC_restart_mode==0) .AND. first_call ) THEN

        ! Density AVG
        u(:,n_den_avg) = u(:,n_den)
        ! Momentum AVG
        DO i = 1,dim
          u(:,n_mom_avg(i)) = u(:,n_mom(i))
        END DO
        ! Energy AVG
        u(:,n_eng_avg) = u(:,n_eng)
        ! Species AVG
        DO i=1,Nspecm
          u(:,n_spc_avg(i)) = u(:,n_spc(i))
        END DO

      END IF !restart_ReyAvg

      IF (saveReyAvgFlt ) THEN 
        IF ( ( (restart_ReyAvg .OR. IC_restart_mode==0) .OR. restart_ReyFlt ) .AND. first_call) THEN 
        
          ! Density FLT (root mean square)
          u(:,n_den_flt) = 0.0_pr 
          u(:,n_den_flt_rms) = 0.0_pr 
          ! Momentum FLT 
          DO i = 1,dim
            u(:,n_mom_flt(i)) = 0.0_pr !u(:,n_mom(i)) - u(:,n_mom_avg(i))
          END DO
          ! Energy FLT (root mean square)
          u(:,n_eng_flt) = 0.0_pr 
          u(:,n_eng_flt_rms) = 0.0_pr 
          ! Species FLT (root mean square)
          DO i=1,Nspecm
            u(:,n_spc_flt(i)) = 0.0_pr
            u(:,n_spc_flt_rms(i)) = 0.0_pr
          END DO

        END IF
      END IF ! saveReyAvgFlt

      IF(flag == 1) THEN

      ! Density AVG
      u(:,n_den_avg) = ( 1.0_pr - relax_avg ) * u(:,n_den_avg) + ( relax_avg ) * u(:,n_den)

      ! Momentum AVG
      DO i = 1,dim
        u(:,n_mom_avg(i)) = ( 1.0_pr -  relax_avg ) * u(:,n_mom_avg(i)) + ( relax_avg ) * u(:,n_mom(i))
      END DO

      ! Energy AVG
      u(:,n_eng_avg) = ( 1.0_pr -  relax_avg ) * u(:,n_eng_avg) + ( relax_avg ) * u(:,n_eng)

      ! Species AVG
      DO i=1,Nspecm
        u(:,n_spc_avg(i)) = ( 1.0_pr -  relax_avg ) * u(:,n_spc_avg(i)) + ( relax_avg ) * u(:,n_spc(i))
      END DO

      IF (saveReyAvgFlt ) THEN

        ! Density FLT (root mean square)
        u(:,n_den_flt)     = u(:,n_den) - u(:,n_den_avg)
        u(:,n_den_flt_rms) = sqrt( ( 1.0_pr - relax_avg ) * u(:,n_den_flt_rms)**2 + ( relax_avg ) * (u(:,n_den) - u(:,n_den_avg))**2 )

        ! Momentum FLT
        DO i = 1,dim
          u(:,n_mom_flt(i)) = u(:,n_mom(i)) - u(:,n_mom_avg(i))
        END DO

        ! Energy FLT (root mean square)
        u(:,n_eng_flt)     = u(:,n_eng) - u(:,n_eng_avg)
        u(:,n_eng_flt_rms) = sqrt( ( 1.0_pr - relax_avg ) * u(:,n_eng_flt_rms)**2 + ( relax_avg ) * (u(:,n_eng) - u(:,n_eng_avg))**2 )

        ! Species FLT (root mean square)
        DO i=1,Nspecm
          u(:,n_spc_flt(i))     = u(:,n_spc(i)) - u(:,n_spc_avg(i))
          u(:,n_spc_flt_rms(i)) = sqrt( ( 1.0_pr - relax_avg ) * u(:,n_spc_flt_rms(i))**2 + ( relax_avg ) * (u(:,n_spc(i)) - u(:,n_spc_avg(i)))**2 )
        END DO

      END IF ! saveReyAvgFlt

      END IF ! flag

    END IF ! saveReyAvgInt

    ! <p> - pressrue
    IF (saveReyAvgPrs ) THEN

      IF( (restart_ReyAvg .OR. IC_restart_mode==0) .AND. first_call ) THEN
        ! Pressure Reynolds Average
        u(:,n_prs_avg) = u(:,n_prs)
      END IF !restart_ReyAvg

      IF (saveReyAvgFlt ) THEN
        IF ( ( (restart_ReyAvg .OR. IC_restart_mode==0) .OR. restart_ReyFlt ) .AND. first_call) THEN 
          ! Pressure FLT (root mean square)
          u(:,n_prs_flt) = 0.0_pr 
          u(:,n_prs_flt_rms) = 0.0_pr 
        END IF
      END IF ! saveReyAvgFlt

      IF(flag == 1) THEN

      ! Pressure AVG
      u(:,n_prs_avg) = ( 1.0_pr - relax_avg ) * u(:,n_prs_avg) + ( relax_avg ) * u(:,n_prs) 

      IF (saveReyAvgFlt ) THEN
        ! Pressure FLT (root mean square)
        u(:,n_prs_flt)     = u(:,n_prs) - u(:,n_prs_avg)
        u(:,n_prs_flt_rms) = sqrt( ( 1.0_pr - relax_avg ) * u(:,n_prs_flt_rms)**2 + ( relax_avg ) * (u(:,n_prs) - u(:,n_prs_avg))**2 )
      END IF ! saveReyAvgFlt

      END IF ! flag

    END IF ! saveReyAvgPrs

    ! <T> - temperature
    IF (savetmp) THEN 
    IF (saveReyAvgTmp ) THEN

      IF( (restart_ReyAvg .OR. IC_restart_mode==0) .AND. first_call ) THEN
        ! Temperature Reynolds Average
        u(:,n_temp_avg) = u(:,n_temp)
      END IF !restart_ReyAvg

      IF (saveReyAvgFlt ) THEN
        IF ( ( (restart_ReyAvg .OR. IC_restart_mode==0) .OR. restart_ReyFlt ) .AND. first_call) THEN 
          ! Temperature FLT (root mean square)
          u(:,n_temp_flt) = 0.0_pr 
          u(:,n_temp_flt_rms) = 0.0_pr 
        END IF
      END IF ! saveReyAvgFlt
 
      IF(flag == 1) THEN

      ! Temperature AVG
      u(:,n_temp_avg) = ( 1.0_pr - relax_avg ) * u(:,n_temp_avg) + ( relax_avg ) * u(:,n_temp) 

      IF (saveReyAvgFlt ) THEN
        ! Temperature FLT (root mean square)
        u(:,n_temp_flt)     = u(:,n_temp) - u(:,n_temp_avg)
        u(:,n_temp_flt_rms) = sqrt( ( 1.0_pr - relax_avg ) * u(:,n_temp_flt_rms)**2 + ( relax_avg ) * (u(:,n_temp) - u(:,n_temp_avg))**2 )
      END IF ! saveReyAvgFlt

      END IF ! flag
      
    END IF ! saveReyAvgTmp
    END IF ! savetmp

    ! <rho*u_i*u_j> - Reynolds stresses
    IF (saveReyStrRsv ) THEN

      IF( (restart_ReyAvg .OR. IC_restart_mode==0) .AND. first_call ) THEN
        ! Reynolds stresses
          u(:,n_stress_avg(1)) = u(:,n_mom(1))*u(:,n_mom(1))/u(:,n_den)
        IF( dim .GE. 2 ) THEN
          u(:,n_stress_avg(2)) = u(:,n_mom(1))*u(:,n_mom(2))/u(:,n_den)
          u(:,n_stress_avg(3)) = u(:,n_mom(2))*u(:,n_mom(2))/u(:,n_den)
        END IF
        IF( dim .GE. 3 ) THEN
          u(:,n_stress_avg(4)) = u(:,n_mom(1))*u(:,n_mom(3))/u(:,n_den)
          u(:,n_stress_avg(5)) = u(:,n_mom(2))*u(:,n_mom(3))/u(:,n_den)
          u(:,n_stress_avg(6)) = u(:,n_mom(3))*u(:,n_mom(3))/u(:,n_den)
        END IF
      END IF !restart_ReyAvg

      IF(flag == 1) THEN

      ! Reynolds stresses
        u(:,n_stress_avg(1)) =  ( 1.0_pr - relax_avg ) * u(:,n_stress_avg(1)) + ( relax_avg ) * u(:,n_mom(1))*u(:,n_mom(1))/u(:,n_den) 
      IF( dim .GE. 2 ) THEN
        u(:,n_stress_avg(2)) =  ( 1.0_pr - relax_avg ) * u(:,n_stress_avg(2)) + ( relax_avg ) * u(:,n_mom(1))*u(:,n_mom(2))/u(:,n_den) 
        u(:,n_stress_avg(3)) =  ( 1.0_pr - relax_avg ) * u(:,n_stress_avg(3)) + ( relax_avg ) * u(:,n_mom(2))*u(:,n_mom(2))/u(:,n_den) 
      END IF
      IF( dim .GE. 3 ) THEN
        u(:,n_stress_avg(4)) =  ( 1.0_pr - relax_avg ) * u(:,n_stress_avg(4)) + ( relax_avg ) * u(:,n_mom(1))*u(:,n_mom(3))/u(:,n_den) 
        u(:,n_stress_avg(5)) =  ( 1.0_pr - relax_avg ) * u(:,n_stress_avg(5)) + ( relax_avg ) * u(:,n_mom(2))*u(:,n_mom(3))/u(:,n_den) 
        u(:,n_stress_avg(6)) =  ( 1.0_pr - relax_avg ) * u(:,n_stress_avg(6)) + ( relax_avg ) * u(:,n_mom(3))*u(:,n_mom(3))/u(:,n_den) 
      END IF

      END IF ! flag

    END IF ! saveReyStrRsv

    first_call = .FALSE.
  END SUBROUTINE compressible_cal_mean
 
  SUBROUTINE compressible_mean_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin
    INTEGER :: i, ie
    REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL, SAVE :: startup_init = .TRUE.
    LOGICAL :: test_forcewrite, tmpl
    CHARACTER (LEN=u_variable_name_len) , DIMENSION(ne_local) :: u_variable_names_tmp

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() 
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.0e-12_pr
  
      IF (saveReyAvgInt) THEN
        !
        ! take appropriate vector norm over scl(1:dim)
        ! the vector norm method defaults to global Scale_Meth, but can be
        ! overridden by an optional input parameter: vel_vect_scale
        IF( vel_vect_scale == 1 ) THEN ! Use Linf scale
           scl(n_mom_avg(1:dim)) = MAXVAL(scl(n_mom_avg(1:dim)))
        ELSE IF ( vel_vect_scale == 2 ) THEN ! Use L2 scale
           scl(n_mom_avg(1:dim)) = SQRT(SUM(scl(n_mom_avg(1:dim))**2)) !now velocity vector length, rather than individual component
        ELSE IF ( vel_vect_scale == 3 ) THEN ! Use L2 scale using dA
           scl(n_mom_avg(1:dim)) = SQRT(SUM(scl(n_mom_avg(1:dim))**2)) !now velocity vector length, rather than individual component
        END IF

        IF (saveReyAvgFlt) THEN
          IF( Scale_Meth /= 1 .AND. flt_scale_meth ==1 ) THEN ! Use Linf scale for fluctuation varaibles
            DO ie = n_mom_flt(1),n_mom_flt(dim)
              tmpmax=MAXVAL ( u_loc(1:nlocal,ie) )
              tmpmin=MINVAL ( u_loc(1:nlocal,ie) )
              CALL parallel_global_sum(REALMAXVAL=tmpmax)
              CALL parallel_global_sum(REALMINVAL=tmpmin)
              mean(ie)= 0.5_pr*(tmpmax+tmpmin)
              scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie) - mean(ie) ) )
              CALL parallel_global_sum( REALMAXVAL=scl(ie) )
            END DO

            tmpmax=MAXVAL ( u_loc(1:nlocal,n_den_flt) )
            tmpmin=MINVAL ( u_loc(1:nlocal,n_den_flt) )
            CALL parallel_global_sum(REALMAXVAL=tmpmax)
            CALL parallel_global_sum(REALMINVAL=tmpmin)
            mean(n_den_flt)= 0.5_pr*(tmpmax+tmpmin)
            scl(n_den_flt)= MAXVAL ( ABS( u_loc(1:nlocal,n_den_flt) - mean(n_den_flt) ) )
            CALL parallel_global_sum( REALMAXVAL=scl(n_den_flt) )

            tmpmax=MAXVAL ( u_loc(1:nlocal,n_den_flt_rms) )
            tmpmin=MINVAL ( u_loc(1:nlocal,n_den_flt_rms) )
            CALL parallel_global_sum(REALMAXVAL=tmpmax)
            CALL parallel_global_sum(REALMINVAL=tmpmin)
            mean(n_den_flt_rms)= 0.5_pr*(tmpmax+tmpmin)
            scl(n_den_flt_rms)= MAXVAL ( ABS( u_loc(1:nlocal,n_den_flt_rms) - mean(n_den_flt_rms) ) )
            CALL parallel_global_sum( REALMAXVAL=scl(n_den_flt_rms) )

            tmpmax=MAXVAL ( u_loc(1:nlocal,n_eng_flt) )
            tmpmin=MINVAL ( u_loc(1:nlocal,n_eng_flt) )
            CALL parallel_global_sum(REALMAXVAL=tmpmax)
            CALL parallel_global_sum(REALMINVAL=tmpmin)
            mean(n_eng_flt)= 0.5_pr*(tmpmax+tmpmin)
            scl(n_eng_flt)= MAXVAL ( ABS( u_loc(1:nlocal,n_eng_flt) - mean(n_eng_flt) ) )
            CALL parallel_global_sum( REALMAXVAL=scl(n_eng_flt) )

            tmpmax=MAXVAL ( u_loc(1:nlocal,n_eng_flt_rms) )
            tmpmin=MINVAL ( u_loc(1:nlocal,n_eng_flt_rms) )
            CALL parallel_global_sum(REALMAXVAL=tmpmax)
            CALL parallel_global_sum(REALMINVAL=tmpmin)
            mean(n_eng_flt_rms)= 0.5_pr*(tmpmax+tmpmin)
            scl(n_eng_flt_rms)= MAXVAL ( ABS( u_loc(1:nlocal,n_eng_flt_rms) - mean(n_eng_flt_rms) ) )
            CALL parallel_global_sum( REALMAXVAL=scl(n_eng_flt_rms) )

            IF (Nspec > 1) THEN
              DO i = 1,Nspecm
                 tmpmax=MAXVAL ( u_loc(1:nlocal,n_spc_flt(i)) )
                 tmpmin=MINVAL ( u_loc(1:nlocal,n_spc_flt(i)) )
                 CALL parallel_global_sum(REALMAXVAL=tmpmax)
                 CALL parallel_global_sum(REALMINVAL=tmpmin)
                 mean(n_spc_flt(i))= 0.5_pr*(tmpmax+tmpmin)
                 scl(n_spc_flt(i))= MAXVAL ( ABS( u_loc(1:nlocal,n_spc_flt(i)) - mean(n_spc_flt(i)) ) )
                 CALL parallel_global_sum( REALMAXVAL=scl(n_spc_flt(i)) )
                 tmpmax=MAXVAL ( u_loc(1:nlocal,n_spc_flt_rms(i)) )
                 tmpmin=MINVAL ( u_loc(1:nlocal,n_spc_flt_rms(i)) )
                 CALL parallel_global_sum(REALMAXVAL=tmpmax)
                 CALL parallel_global_sum(REALMINVAL=tmpmin)
                 mean(n_spc_flt_rms(i))= 0.5_pr*(tmpmax+tmpmin)
                 scl(n_spc_flt_rms(i))= MAXVAL ( ABS( u_loc(1:nlocal,n_spc_flt_rms(i)) - mean(n_spc_flt_rms(i)) ) )
                 CALL parallel_global_sum( REALMAXVAL=scl(n_spc_flt_rms(i)) )
              END DO
            END IF
            IF (saveReyAvgPrs) THEN
              tmpmax=MAXVAL ( u_loc(1:nlocal,n_prs_flt) )
              tmpmin=MINVAL ( u_loc(1:nlocal,n_prs_flt) )
              CALL parallel_global_sum(REALMAXVAL=tmpmax)
              CALL parallel_global_sum(REALMINVAL=tmpmin)
              mean(n_prs_flt)= 0.5_pr*(tmpmax+tmpmin)
              scl(n_prs_flt)= MAXVAL ( ABS( u_loc(1:nlocal,n_prs_flt) - mean(n_prs_flt) ) )
              CALL parallel_global_sum( REALMAXVAL=scl(n_prs_flt) )
              tmpmax=MAXVAL ( u_loc(1:nlocal,n_prs_flt_rms) )
              tmpmin=MINVAL ( u_loc(1:nlocal,n_prs_flt_rms) )
              CALL parallel_global_sum(REALMAXVAL=tmpmax)
              CALL parallel_global_sum(REALMINVAL=tmpmin)
              mean(n_prs_flt_rms)= 0.5_pr*(tmpmax+tmpmin)
              scl(n_prs_flt_rms)= MAXVAL ( ABS( u_loc(1:nlocal,n_prs_flt_rms) - mean(n_prs_flt_rms) ) )
              CALL parallel_global_sum( REALMAXVAL=scl(n_prs_flt_rms) )
            END IF
            IF (savetmp .AND. saveReyAvgTmp) THEN
              tmpmax=MAXVAL ( u_loc(1:nlocal,n_temp_flt) )
              tmpmin=MINVAL ( u_loc(1:nlocal,n_temp_flt) )
              CALL parallel_global_sum(REALMAXVAL=tmpmax)
              CALL parallel_global_sum(REALMINVAL=tmpmin)
              mean(n_temp_flt)= 0.5_pr*(tmpmax+tmpmin)
              scl(n_temp_flt)= MAXVAL ( ABS( u_loc(1:nlocal,n_temp_flt) - mean(n_temp_flt) ) )
              CALL parallel_global_sum( REALMAXVAL=scl(n_temp_flt) )
              tmpmax=MAXVAL ( u_loc(1:nlocal,n_temp_flt_rms) )
              tmpmin=MINVAL ( u_loc(1:nlocal,n_temp_flt_rms) )
              CALL parallel_global_sum(REALMAXVAL=tmpmax)
              CALL parallel_global_sum(REALMINVAL=tmpmin)
              mean(n_temp_flt_rms)= 0.5_pr*(tmpmax+tmpmin)
              scl(n_temp_flt_rms)= MAXVAL ( ABS( u_loc(1:nlocal,n_temp_flt_rms) - mean(n_temp_flt_rms) ) )
              CALL parallel_global_sum( REALMAXVAL=scl(n_temp_flt_rms) )
            END IF
          END IF !Scale_Meth /= 1 .AND. flt_scale_meth ==1
          IF( vel_vect_scale == 1 ) THEN ! Use Linf scale
             scl(n_mom_flt(1:dim)) = MAXVAL(scl(n_mom_flt(1:dim)))
          ELSE IF ( vel_vect_scale == 2 ) THEN ! Use L2 scale
             scl(n_mom_flt(1:dim)) = SQRT(SUM(scl(n_mom_flt(1:dim))**2)) !now velocity vector length, rather than individual component
          ELSE IF ( vel_vect_scale == 3 ) THEN ! Use L2 scale using dA
             scl(n_mom_flt(1:dim)) = SQRT(SUM(scl(n_mom_flt(1:dim))**2)) !now velocity vector length, rather than individual component
          END IF
        END IF !saveReyAvgFlt

        IF ( adaptden_avg .EQ. 1 ) scl(n_den_avg) = 1.0_pr 
        IF ( adaptmom_avg .EQ. 1 ) THEN
           DO i = 1,dim
              scl(n_mom_avg(i)) = 1.0_pr
           END DO
        END IF
        IF ( adapteng_avg .EQ. 1 ) scl(n_eng_avg) = 1.0_pr 
        IF ( adaptspc_avg .EQ. 1 ) THEN
           DO i = 1,Nspecm
              scl(n_spc_avg(i)) = 1.0_pr
           END DO
        END IF

        IF (saveReyAvgFlt) THEN
          IF ( adaptden_flt .EQ. 1 ) THEN 
             scl(n_den_flt_rms) = 1.0_pr 
          END IF
          IF ( adaptden_flt_ .EQ. 1 ) THEN 
             scl(n_den_flt) = 1.0_pr 
          END IF
          IF ( adaptmom_flt .EQ. 1 ) THEN
             DO i = 1,dim
                scl(n_mom_flt(i)) = 1.0_pr
             END DO
          END IF
          IF ( adapteng_flt .EQ. 1 ) THEN 
             scl(n_eng_flt_rms) = 1.0_pr 
          END IF
          IF ( adapteng_flt_ .EQ. 1 ) THEN 
             scl(n_eng_flt) = 1.0_pr 
          END IF
          IF ( adaptspc_flt .EQ. 1 ) THEN
             DO i = 1,Nspecm
                scl(n_spc_flt_rms(i)) = 1.0_pr
             END DO
          END IF
          IF ( adaptspc_flt_ .EQ. 1 ) THEN
             DO i = 1,Nspecm
                scl(n_spc_flt(i)) = 1.0_pr
             END DO
          END IF
        END IF !saveReyAvgFlt
      END IF !saveReAvgInt

      IF (saveReyAvgPrs) THEN
        IF ( adaptprs_avg .EQ. 1 ) scl(n_prs_avg) = 1.0_pr 
        IF (saveReyAvgFlt) THEN 
          IF ( adaptprs_flt .EQ. 1 ) THEN 
            scl(n_prs_flt_rms) = 1.0_pr 
          END IF
          IF ( adaptprs_flt_ .EQ. 1 ) THEN 
            scl(n_prs_flt) = 1.0_pr 
          END IF
        END IF
      END IF !saveReyAvgPrs

      IF (savetmp) THEN 
      IF (saveReyAvgTmp) THEN
        IF ( adapttmp_avg .EQ. 1 ) scl(n_temp_avg) = 1.0_pr 
        IF (saveReyAvgFlt) THEN 
          IF ( adapttmp_flt .EQ. 1 ) THEN 
            scl(n_temp_flt_rms) = 1.0_pr 
          END IF
          IF ( adapttmp_flt_ .EQ. 1 ) THEN 
            scl(n_temp_flt) = 1.0_pr 
          END IF
        END IF
      END IF !saveReyAvgTmp
      END IF ! savetmp

      !
      ! Print out new scl
      !
      DO ie=1,ne_local
         !IF(l_n_var_adapt(ie)) THEN
         !this is done if one of the variable is exactly zero inorder not to adapt to the noise
         IF(scl(ie) .LE. floor) scl(ie)=1.0_pr 
         tmp = scl(ie)
         ! temporally filter scl
         IF(.NOT. startup_init .AND. flag .EQ. 1 ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
         scl_old(ie) = scl(ie)           !save scl for this time step
         scl(ie) = scaleCoeff(ie) * scl(ie)
         IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
            WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                    ie, scl(ie), scaleCoeff(ie)
            WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
         END IF
         !END IF
      END DO

       IF (IC_restart_mode == 3 .AND. flag .EQ. 0) THEN 
         tmpl = .TRUE.
       ELSE IF (IC_restart_mode > 0 .AND. IC_restart_mode /= 3 .AND. startup_init) THEN
         tmpl = .TRUE.
       ELSE
         tmpl = .FALSE.
       END IF

       IF(IC_prev_scales .AND. tmpl ) THEN
         IF (par_rank.EQ.0) THEN
            OPEN  (UNIT=430, FILE = TRIM(file_gen)//'scales.log', FORM='formatted', STATUS='OLD')
            PRINT *, 'Reading scales of prev IC'
          DO ie=1,ne_local
            READ (430, FMT='(A,E12.5)')   u_variable_names_tmp(ie), scl(ie)
          END DO
            CLOSE (430)
         ELSE
            scl = 0.0_pr
         END IF
         CALL parallel_vector_sum (REAL=scl(1:ne_local), LENGTH=ne_local)
         scl_old(1:ne_local) = scl(1:ne_local)/scaleCoeff(1:ne_local)
       END IF
      
      !scl_old = scl !save scl for this time step
      startup_init = .FALSE.

    END IF !use_default

    IF (par_rank.EQ.0) THEN
       WRITE(*,'("************************ SCALES **************************")')
       DO ie=1,ne_local
          WRITE(*,'("***", A,E12.5,"        ***")') u_variable_names(ie), scl(ie)
       END DO
       WRITE(*,'("**********************************************************")')
    END IF

    !
    !check control file <run name>.forcewrite in working directory,
    !
    INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

    IF ((t  >= twrite .OR. test_forcewrite) .AND. IC_prev_scales_write ) THEN
        !
        ! save Time-Varying grav_coeff
        !
        IF (par_rank.EQ.0) THEN
           OPEN  (UNIT=430, FILE = TRIM(file_gen)//'scales.log', FORM='formatted', STATUS='UNKNOWN')
        DO ie=1,ne_local
           WRITE (430, FMT='(A,E12.5)')   u_variable_names(ie), scl(ie)
        END DO
           CLOSE (430)
        END IF
    END IF

  END SUBROUTINE compressible_mean_scales

  SUBROUTINE setup_sclcoeff_Spatial()
    USE variable_mapping
    IMPLICIT NONE

    IF ( ALLOCATED( sclcoeff_hybrid ) ) DEALLOCATE( sclcoeff_hybrid )
    ALLOCATE(sclcoeff_hybrid(1:n_var,0:1))
    sclcoeff_hybrid = 1.0_pr

    IF (adaptden_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_den_flt,0)    = denScale_flt_RANS
    IF (adaptden_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_den_flt,1)    = denScale_flt_LES
    IF (adaptden_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_den_flt_rms,0)    = denScale_flt_RANS
    IF (adaptden_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_den_flt_rms,1)    = denScale_flt_LES

    IF (adaptmom_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_mom_flt(1:dim),0)    = momScale_flt_RANS
    IF (adaptmom_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_mom_flt(1:dim),1)    = momScale_flt_LES

    IF (adapteng_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_eng_flt,0)    = engScale_flt_RANS
    IF (adapteng_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_eng_flt,1)    = engScale_flt_LES
    IF (adapteng_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_eng_flt_rms,0)    = engScale_flt_RANS
    IF (adapteng_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_eng_flt_rms,1)    = engScale_flt_LES

    IF (adaptspc_flt_sclcoeff_Spatial .GT. 0 .AND. Nspec .GT. 1) sclcoeff_hybrid(n_spc_flt(1:Nspecm),0) = specScale_flt_RANS
    IF (adaptspc_flt_sclcoeff_Spatial .GT. 0 .AND. Nspec .GT. 1) sclcoeff_hybrid(n_spc_flt(1:Nspecm),1) = specScale_flt_LES
    IF (adaptspc_flt_sclcoeff_Spatial .GT. 0 .AND. Nspec .GT. 1) sclcoeff_hybrid(n_spc_flt_rms(1:Nspecm),0) = specScale_flt_RANS
    IF (adaptspc_flt_sclcoeff_Spatial .GT. 0 .AND. Nspec .GT. 1) sclcoeff_hybrid(n_spc_flt_rms(1:Nspecm),1) = specScale_flt_LES

    ! Pressure
    IF (adaptprs_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_prs_flt,0)    = prsScale_flt_RANS
    IF (adaptprs_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_prs_flt,1)    = prsScale_flt_LES
    IF (adaptprs_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_prs_flt_rms,0)    = prsScale_flt_RANS
    IF (adaptprs_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_prs_flt_rms,1)    = prsScale_flt_LES

    ! Temperature
    IF (adapttmp_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_temp_flt,0)    = tempScale_flt_RANS
    IF (adapttmp_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_temp_flt,1)    = tempScale_flt_LES
    IF (adapttmp_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_temp_flt_rms,0)    = tempScale_flt_RANS
    IF (adapttmp_flt_sclcoeff_Spatial .GT. 0) sclcoeff_hybrid(n_temp_flt_rms,1)    = tempScale_flt_LES
  END SUBROUTINE setup_sclcoeff_Spatial

END MODULE compressible_mean_vars
