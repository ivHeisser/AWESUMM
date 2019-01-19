MODULE equations_compressible_thrm_func
! This module is designed to calculate thermodynamic properties of medium
! Here a new model can be added for:
!       * density,
!       * sound speed,
!       * equation of state
  USE precision
  USE sizes
  USE share_kry
  USE pde
  USE variable_mapping
  USE equations_compressible_vars
  USE equations_compressible_utils
  USE print_array
  PUBLIC :: &
    Read_species, &
    Function_EOS, &
    calc_pressure, &
    calc_pressure_drhs, &
    calc_sound_mix, &
    calc_temperature, &
    Density, &
    Density_liq_for_particular_spc, &
    Density_gas_for_particular_spc


CONTAINS
! --****************************************************************************
! Read_species reads
!       * spc_name and spc_EOS (equation of state) from *.inp file
!       * properties from property files in Lib_substance directory
!       * surface tension sigma from Lib_substance/Sigma directory
! Also it counts number of gas Ngas and liquid Nliq components
! --****************************************************************************
  SUBROUTINE Read_species(use_dimensionless_vars)
    USE input_file_reader
    IMPLICIT NONE
    LOGICAL, INTENT (IN) :: use_dimensionless_vars
    CHARACTER(LEN=256) :: numstrng
    REAL (pr)          :: floor = 1.0E-10_pr
    INTEGER            :: i, j
    LOGICAL            :: file_exists

    IF (par_rank.EQ.0) PRINT*, '--***** Reading property files...'
    CALL input_integer ('dominant_spc',dominant_spc,'default', 'dominant_spc: dominant species. Re, Sc and etc. will be related to dominant component. Default is 1')
    CALL input_integer_vector('spc_name',spc_name(1:Nspec),Nspec,'stop',' species name')
    IF(ANY(spc_name.EQ.dominant_spc).EQ..FALSE.) CALL error('dominant component does not contain in the list of species')
    CALL input_integer_vector('spc_EOS',spc_EOS(1:Nspec),Nspec,'default','Equation of state for each component. Default = 1 (ideal gas and linear liquid)')
    IF (ANY(spc_EOS.NE.1)) CALL error ("error in spc_EOS. EOS does not exist")

    DO i=1,Nspec
      IF (spc_name(i).EQ.dominant_spc) dominant_ind = i
    END DO
    IF (.NOT.use_dimensionless_vars) THEN
      CALL input_real ('p0',p0,'stop',' p0: Pressure in Pa')
      CALL input_real ('T0',T0,'stop',' T0: Temperature in Kelvin')
      DO i=1,Nspec
        ! MAT_PROP_LIB_PATH is defined in the main Makefile. It is path to properties files
        WRITE(numstrng,'(A,I2.2,A)') MAT_PROP_LIB_PATH, spc_name(i),'.txt'
        IF (par_rank.EQ.0) PRINT*,'Reading files',numstrng
        OPEN (1, FILE=numstrng, STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
        READ(1,*) spc_full_name(i)
        READ(1,*) spc_phase(i)
        READ(1,*) T_in  (i)  ! Important only for liquids
        READ(1,*) p0_in (i)  ! Important only for liquids
        READ(1,*) MW_in (i)  ! Important only for gases
        READ(1,*) mu_in (i)
        READ(1,*) kk_in (i)
        READ(1,*) bD_in (i)

        IF (spc_phase(i).EQ.1) THEN ! Liquid
          READ(1,*) rho_in(i)
          READ(1,*) C_sound_in(i)
          READ(1,*)  cp_in(i)
          READ(1,*)  alpha_v_in(i)
          !Here can be added additional constants for EOS
          R_in(i)  = 0.0_pr         ! Important only for gases
          cv_in(i) = cp_in(i)
          gamm(i)  = 1.0_pr
        ELSE                       ! Gas
          READ(1,*) gamm(i)
          !Here can be added additional constants for EOS

          R_in (i) = 8.31_pr/MW_in(i)
          cv_in(i) = R_in(i)/(gamm(i)-1.0_pr)
          cp_in(i) = gamm(i)*cv_in(i)
          Eu = 1.0_pr ! Don't delete! It is in Density_gas_for_particular_spc. Before dimensionization. the fucntion will return physical value of density
          rho_in(i)= Density_gas_for_particular_spc(p0, T0, i)     ! Important only for liquids
          C_sound_in(i) = sound_gas_for_particular_spc (p0, T0, i) ! Important only for liquids
          alpha_v_in(i) = 1.0_pr/T0  ! Not important for gases
          ! READ(1,*) rho_in(i)
          ! READ(1,*) C_sound_in(i)
          ! READ(1,*) cp_in(i)
          ! READ(1,*) cv_in(i)
        END IF
        IF ( gamm(i)  .LT. 1.0_pr ) CALL error('Gamma (heat capacity ratio) must be > 1 ')
        IF ( MW_in(i) .LT. 0.0_pr ) CALL error('Molecular weight must be > 0')

        ! Gas 0, Liquid 1
        IF (spc_phase(i) == 0 ) THEN
          Ngas=Ngas+1
        ELSE
          Nliq=Nliq+1
        END IF
        CLOSE(1)
        ! Surface tension sigma
        DO j=1,Nspec
          WRITE(numstrng,'(A,A,I2.2,A,I2.2,A)') MAT_PROP_LIB_PATH, 'Sigma/', spc_name(i),'-', spc_name(j),'.txt'
          IF (par_rank.EQ.0) PRINT*,'Reading Surface tension properties',numstrng
          INQUIRE(FILE=numstrng, EXIST=file_exists)
          IF (file_exists) THEN
            OPEN (1, FILE=numstrng, STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
            READ(1,*) sigma(i,j)
            sigma(j,i) = sigma(i,j)
          END IF
        END DO
      END DO
    ELSE

    END IF
    PRINT*, 'Read_species:sigma=',sigma
    IF (MAXVAL(ABS(sigma)).LE.floor) STOP
    IF (par_rank.EQ.0) PRINT*, '--***** END of reading property files...'
  END SUBROUTINE Read_species




!--******************************************************************
! Functional= SUM (Y_k/rho_k) - 1/rho_m = 0
! which is the result of mathematical identity: sum of volume fraction = 1
! Requirement: Next MUST be calculated before calling this function:
!       * YAll_prev (defined in calc_pressure)
!       * rho_mix (defined in calc_pressure)
!       * Temp_prev (defined in calc_temperature)
!--******************************************************************
  PURE FUNCTION Function_EOS(P, nlocal, is_D) RESULT(F)
    IMPLICIT NONE
    INTEGER                                    :: l
    INTEGER,                       INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: P
    LOGICAL,   OPTIONAL,           INTENT (IN) :: is_D
    REAL (pr), DIMENSION (nlocal)              :: F, one_array
    REAL (pr), DIMENSION (nlocal, Nspec)       :: rho_previous, drho_dP

    F = 0.0_pr
    one_array = 1.0_pr
    rho_previous(:,:) = Density(P, Temp_prev, nlocal, is_gas=.TRUE., is_liq=.TRUE.)
    IF (NOTPRESENT(is_D)) THEN
        F = SUM(YAll_prev(:,:)/rho_previous(:,:), DIM=2) - 1.0_pr/rho_mix
    ELSE
      drho_dP(:,:) = Density(P, Temp_prev, nlocal, is_D=1, is_gas=.TRUE., is_liq=.TRUE.) !returns drho/dP
      F = - SUM(YAll_prev(:,:)*drho_dP/rho_previous(:,:)**2, DIM=2)
    END IF
  END FUNCTION Function_EOS
!--******************************************************************
! calc_pressure calculate pressure of the mix,
! in this function next GLOBAL vars are calc:
!       * rho_mix
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * pressure_prev
! Requirement. Next vars MUST be calculated BEFORE calc_pressure_drhs function:
!       * Temp_prev
!       * pressure_prev: guess value for Newton's iterations
!--******************************************************************

  SUBROUTINE calc_pressure (pressure, ulocal, CALC_YALL_PREV)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)           :: ulocal
    LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL_PREV
    REAL (pr), DIMENSION (nwlt)                            :: b, c
    REAL (pr), DIMENSION (nwlt)                            :: pressure, R_gas_prev
    INTEGER                                                :: iliq, i
    iliq = Ngas+1
    rho_mix = ulocal (:, n_den)
    IF ((case_component.EQ.3 .OR. Nliq.EQ.1) .AND. ANY(spc_EOS.EQ.1)) THEN
      CALL fraction_avg1(R_gas_prev, R_in, YAll_prev, U_LOCAL=ulocal, N_GAS_ONLY_FLAG =.TRUE.)
    END IF

    IF (case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1)) THEN ! only gas
      pressure(:) = rho_mix*R_gas_prev*Temp_prev/Eu       ! ideal gas
    ELSEIF(Nliq.EQ.1 .AND. ANY(spc_EOS.EQ.1)) THEN        ! calc_pressure: 1 linear liquid and ideal gases
      b(:) = (Z_rho(iliq) - Z_T(iliq)*Temp_prev - rho_mix*(YAll_prev(:,iliq) + Z_P(iliq)*Temp_prev*R_gas_prev/Eu))/Z_P(iliq)
      c(:) = (Z_T(iliq)*Temp_prev - Z_rho(iliq))*Temp_prev*R_gas_prev*rho_mix/(Z_P(iliq)*Eu)
      pressure(:) = (-b + SQRT(b**2 - 4.0_pr*c))/2.0_pr
    ELSE
      pressure(:) = NEWTON(Function_EOS, pressure_prev, nwlt, max_iter_EOS, tol_EOS)
      ! pressure(:) = Fixed_point_iteration(Function_EOS, pressure_prev, nwlt, max_iter_EOS, tol_EOS)
    END IF

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_pressure'
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV)
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_p', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev')
      CALL PRINT_MINMAX_ARRAY        (pressure, 'pressure')
      CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_pressure'
    END IF
    pressure_prev = pressure
  END SUBROUTINE calc_pressure
!--******************************************************************
! calc_pressure_drhs calculates:
!       * disturbance of pressure for DRHS function
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * YAll_p    (only if CALC_YALL_P=TRUE)
! Requirement. Next vars MUST be calculated BEFORE calc_pressure_drhs function:
!       * Temp_prev
!       * pressure_prev
!       * Temp_p
!--******************************************************************
  SUBROUTINE calc_pressure_drhs (prs_p, ulocal_prev, ulocal_p, CALC_YALL_PREV, CALC_YALL_P, is_D)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)           :: ulocal_prev, ulocal_p
    LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL_PREV, CALC_YALL_P
    INTEGER,                         INTENT (IN), OPTIONAL :: is_D
    REAL (pr), DIMENSION (nwlt)                            :: prs_p, rho_m_p, R_gas_prev, R_gas_p, dtmp, tmp_dP, tmp_dT
    REAL (pr), DIMENSION (nwlt,Nspec)                      :: drho_dT, drho_dP
    LOGICAL                                                :: simple_model
    simple_model = case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1) !only ideal gas
    rho_mix = ulocal_prev (:, n_den)
    rho_m_p = ulocal_p    (:, n_den)
    IF (ISPRESENT(CALC_YALL_PREV)) CALL calc_YAll(ulocal_prev, YAll_prev)
    IF (ISPRESENT(CALC_YALL_P))    CALL calc_YAll(ulocal_prev, YAll_p, is_p=.TRUE., u_p=ulocal_p)

    IF (simple_model) THEN ! only ideal gases
      CALL fraction_avg1 (R_gas_prev, R_in, YAll_prev, N_GAS_ONLY_FLAG =.TRUE.)
      CALL fraction_avg1 (R_gas_p, R_in, YAll_p, N_GAS_ONLY_FLAG =.TRUE.)
      prs_p(:) = (rho_m_p*R_gas_prev*Temp_prev + rho_mix*R_gas_p*Temp_prev + rho_mix*R_gas_prev*Temp_p)/Eu
    ELSE
      rho_prev = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE.)
      drho_dP  = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE., is_D=1)
      drho_dT  = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE., is_D=2)
      prs_p(:) = SUM(YAll_p/rho_prev,DIM=2) - SUM(YAll_prev*drho_dT/rho_prev**2,DIM=2)*Temp_p + rho_m_p/rho_mix**2/ &
                 SUM(YAll_prev*drho_dP/rho_prev**2,DIM=2)
    END IF

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_pressure_drhs CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV)
      IF (simple_model) THEN
        CALL PRINT_MINMAX_ARRAY        (R_gas_prev, 'R_gas_prev')
        CALL PRINT_MINMAX_ARRAY        (R_gas_p, 'R_gas_p')
      ELSE
        CALL PRINT_MINMAX_ARRAY_2D_ANY (rho_prev(:,:), 'rho_prev', Nspec)
        CALL PRINT_MINMAX_ARRAY_2D_ANY (drho_dP(:,:),  'drho_dP',  Nspec)
        CALL PRINT_MINMAX_ARRAY_2D_ANY (drho_dT(:,:),  'drho_dT',  Nspec)
      END IF
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_p, 'YAll_p', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev')
      CALL PRINT_MINMAX_ARRAY        (Temp_p, 'Temp_p')
      CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
      CALL PRINT_MINMAX_ARRAY        (prs_p, 'prs_p')

      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_pressure_drhs'
    END IF
  END SUBROUTINE calc_pressure_drhs
!--******************************************************************
! calc_pressure_drhs_diag calculates:
!       * diagonal value of pressure
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * YAll_prev  (only if CALC_YALL_PREV=TRUE)
!       * R_gas_prev (only if simple_model=TRUE)
! Requirement. Next vars MUST be calculated BEFORE calc_pressure_drhs function:
!       * Temp_prev
!       * pressure_prev
!       * Temp_p
!--******************************************************************

  SUBROUTINE calc_pressure_drhs_diag (prs_p_diag, ulocal_prev, CALC_YALL_PREV)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)           :: ulocal_prev
    REAL (pr), DIMENSION (nwlt, ne), INTENT (INOUT)        :: prs_p_diag
    LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL_PREV
    REAL (pr), DIMENSION (nwlt)                            :: tmp_dP, tmp_dT, tmp
    REAL (pr), DIMENSION (nwlt,dim)                        :: v
    REAL (pr), DIMENSION (nwlt,Nspec)                      :: drho_dT, drho_dP, Cv_mix_prev
    ! LOGICAL                                                :: simple_model
    INTEGER                                                :: i
    ! simple_model = case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1) !only ideal gas
    rho_mix = ulocal_prev(:,n_den)
    v = ulocal_prev(:,n_mom(1):n_mom(dim))/rho_mix
    IF (ISPRESENT(CALC_YALL_PREV)) CALL calc_YAll(ulocal_prev, YAll_prev)
    CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev)

    rho_prev = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE.)
    drho_dP  = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE., is_D=1)
    drho_dT  = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE., is_D=2)
    tmp      = 1.0_pr/ (rho_mix* Cv_mix_prev)
    tmp_dP   = SUM(YAll_prev*drho_dP/rho_prev**2,DIM=2)
    tmp_dT   = SUM(YAll_prev*drho_dT/rho_prev**2,DIM=2)
    ! dP/drho
    prs_p_diag(:,n_den) =(1.0_pr/rho_mix**2 - SUM(YAll_prev/rho_prev,DIM=2)/rmo_mix - (0.5_pr*SUM(v**2,DIM=2)*tmp)*tmp_dT)/tmp_dP
    ! dP/drhov_i
    DO i=1,dim
      prs_p_diag(:,n_mom(i)) = -( -v(:,i)*tmp )*tmp_dT/tmp_dP
    END DO
    ! dP_e
    prs_p_diag(:,n_eng) = - (  tmp )*tmp_dT/tmp_dP
    ! dP_rhoY^k
    DO i=1,Nspecm
      prs_p_diag(:,n_spc(i)) =(1.0_pr/rho_prev(:,i)/rmo_mix - (  - Temp_prev*tmp*cv_in(i)  )*(  YAll_prev(:,i)*drho_dT(:,i)/rho_prev(:,i)**2)  )/tmp_dP
      ! prs_p_diag(:,n_spc(i)) =(1.0_pr/rho_prev(:,i)/rmo_mix - (  - (ulocal_prev(:,n_eng)-0.5_pr*rho_mix*SUM(v**2,DIM=2)*cv_in(i))/ (rho_mix* Cv_mix_prev(:))**2   )*(  YAll_prev(:,i)*drho_dT(:,i)/rho_prev(:,i)**2)  )/tmp_dP
    END DO


    ! IF (simple_model) THEN !only ideal gas
    !   prs_p(:) = (R_gas_prev/Cv_mix_prev)/Eu
    ! ELSE                          ! gas - liquid
    !   prs_p = - SUM(YAll_prev*drho_dT/rho_prev**2, DIM=2)/(rho_mix*Cv_mix_prev*SUM(YAll_prev*drho_dP/rho_prev**2, DIM=2))
    ! END IF

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_pressure_drhs'
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV), ' CALC_YALL_P=', ISPRESENT(CALC_YALL_P), ' DIAG=',ISPRESENT(CALC_DIAG)
      IF (.NOT.simple_model) CALL PRINT_MINMAX_ARRAY_2D_ANY (rho_prev(:,:), 'rho_prev', Nliq)
      IF (simple_model) CALL PRINT_MINMAX_ARRAY        (R_gas_prev, 'R_gas_prev')
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev')
      CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
      CALL PRINT_MINMAX_ARRAY        (prs_p, 'prs_p')
      IF (NOTPRESENT(CALC_DIAG)) THEN
        IF (simple_model) CALL PRINT_MINMAX_ARRAY        (R_gas_p, 'R_gas_p')
        CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_p, 'YAll_p', Nspec)
      ELSE
        CALL PRINT_MINMAX_ARRAY        (Cv_mix_prev, 'R_gas_p')
      END IF
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_pressure_drhs DIAG=',ISPRESENT(CALC_DIAG)
    END IF
  END SUBROUTINE calc_pressure_drhs_diag

!--******************************************************************
! calc_temperature calculates:
!       * temperature (if perturbation is_p=FALSE or nothing)
!       * disturbance of temperature (if perturbation is_p=TRUE)
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * YAll_p    (only if CALC_YALL_P=TRUE)
!       * Cv_mix_prev (if CALC_CV_PREV=TRUE OR CALC_YALL_PREV=TRUE )
!       * Cv_mix_p    (if CALC_CV_P   =TRUE OR CALC_YALL_P   =TRUE )
! Requirement. Be carefull if you don't ask calculate some vars the function will not do it.
!--******************************************************************
  SUBROUTINE calc_temperature(Temp, ulocal_prev, CALC_CV_PREV, CALC_YALL_PREV, is_p, ULOCAL_P, CALC_CV_P, CALC_YALL_P)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt),     INTENT (INOUT) :: Temp
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)    :: ulocal_prev
    LOGICAL,   OPTIONAL,             INTENT (IN)    :: CALC_CV_PREV, CALC_YALL_PREV ! allow calculate cv and YAll
    LOGICAL,   OPTIONAL,             INTENT (IN)    :: is_p, CALC_CV_P, CALC_YALL_P
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN), OPTIONAL :: ULOCAL_P
    INTEGER :: ind

    rho_mix = ulocal_prev(:,n_den)
    IF (ISPRESENT(CALC_YALL_PREV))   THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev, U_LOCAL=ulocal_prev)
    ELSEIF (ISPRESENT(CALC_CV_PREV)) THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev)
    END IF

    IF (NOTPRESENT(is_p)) THEN
      Temp(:) = ( ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/rho_mix)&
      /(Cv_mix_prev*rho_mix)
      Temp_prev(:) = Temp(:)
    ELSEIF(ISPRESENT(is_p) .AND. PRESENT(ULOCAL_P)) THEN
      IF (ISPRESENT(CALC_YALL_P))   THEN
        CALL fraction_avg1 (Cv_mix_p, cv_in, YAll_p, U_LOCAL=ulocal_prev, U_LOCAL_P=ULOCAL_P)
      ELSEIF (ISPRESENT(CALC_CV_P)) THEN
        CALL fraction_avg1 (Cv_mix_p, cv_in, YAll_p, U_LOCAL_P=ULOCAL_P)
      END IF
      Temp(:) = (ULOCAL_P(:,n_eng)+0.5_pr*(SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/rho_mix**2)*ULOCAL_P(:,n_den)-SUM(ULOCAL_P(:,n_mom(1):n_mom(dim))*ulocal_prev(:,n_mom(1):n_mom(dim)),DIM=2)/rho_mix) &
                / (rho_mix* Cv_mix_prev(:)) & !Temperature' =(E_tot'-0.5rho' v^2-rhovv')/(rho cv_m)-(E_tot-0.5rho v^2)(rho'cv+rho cv')/(rho cv)^2
                  -(ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/rho_mix)*(ULOCAL_P(:,n_den)*Cv_mix_prev(:)+rho_mix*Cv_mix_p(:))/ (rho_mix* Cv_mix_prev(:))**2
      Temp_p(:) = Temp(:)
    ELSE
      CALL error("incorrect use of calc_pressure. did not pass ULOCAL_P")
    END IF
    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_temperature is_p=', ISPRESENT(is_p)
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV), ' CALC_YALL_P=', ISPRESENT(CALC_YALL_P), ' CALC_CV_PREV=',ISPRESENT(CALC_CV_PREV), ' CALC_CV_P=',ISPRESENT(CALC_CV_P), ' ULOCAL_P=', PRESENT(ULOCAL_P)
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Cv_mix_prev, 'Cv_mix_prev')
      CALL PRINT_MINMAX_ARRAY        (Temp, 'Temp')
      IF (ISPRESENT(is_p)) THEN
        CALL PRINT_MINMAX_ARRAY        (YAll_p, 'YAll_p')
        CALL PRINT_MINMAX_ARRAY        (Cv_mix_p, 'Cv_mix_p')
      END IF
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_temperature is_p=', ISPRESENT(is_p)
    END IF
  END SUBROUTINE calc_temperature
!--******************************************************************
! calc_temperature_diag calculates:
!       * diag value of temperature
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * Cv_mix_prev (if CALC_CV_PREV=TRUE OR CALC_YALL_PREV=TRUE )
!       * Temp_prev (if CALC_TEMPERATURE=TRUE)
! Requirement. Next variables must be calculated before:
!--******************************************************************


  SUBROUTINE calc_temperature_diag(Temp_diag, ulocal_prev, CALC_CV_PREV, CALC_YALL_PREV, CALC_TEMPERATURE)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ne), INTENT (INOUT) :: Temp_diag
    REAL (pr), DIMENSION (nwlt,ne), INTENT (IN)    :: ulocal_prev
    LOGICAL,   OPTIONAL,            INTENT (IN)    :: CALC_CV_PREV, CALC_YALL_PREV, CALC_TEMPERATURE ! allow calculate cv, YAll, Temp_prev
    REAL (pr), DIMENSION(nwlt)     :: Cv_mix_prev, tmp
    REAL (pr), DIMENSION(nwlt,dim) :: v

    rho_mix = ulocal_prev(:,n_den)
    v       = ulocal_prev(:,n_mom(1:dim))/ulocal_prev(:,n_den)
    IF (ISPRESENT(CALC_YALL_PREV))   THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev, U_LOCAL=ulocal_prev)
    ELSEIF (ISPRESENT(CALC_CV_PREV)) THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev)
    END IF
    IF (ISPRESENT(CALC_TEMPERATURE)) CALL calc_temperature(Temp_prev, ulocal_prev)
    ! dT_rho
    Temp_diag(:,n_den) = 0.5_pr*SUM(v**2,DIM=2)/ (rho_mix* Cv_mix_prev(:))
    ! dT_rhov_i
    tmp = 1.0_pr/(rho_mix*Cv_mix_prev(:))
    DO i=1,dim
      Temp_diag(:,n_mom(i)) = - v(:,i)*tmp
    END DO
    ! dT_e
    Temp_diag(:,n_eng) = tmp
    ! dT_rhoY^k
    tmp = - Temp_prev*tmp
    ! tmp = - (ulocal_prev(:,n_eng)-0.5_pr*rho_mix*SUM(v**2,DIM=2))*tmp**2
    DO i=1,Nspecm
      Temp_diag(:,n_spc(i)) = tmp**cv_in(i)
    END DO

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_temperature_diag'
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV), ' CALC_CV_PREV=',ISPRESENT(CALC_CV_PREV)
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Cv_mix_prev, 'Cv_mix_prev')
      CALL PRINT_MINMAX_ARRAY_2D_ANY (Temp_diag, 'Temp_diag', ne)
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_temperature_diag '
    END IF
  END SUBROUTINE calc_temperature_diag
!--******************************************************************
! Below densities of liquid and gases are calculated
! Density        finds density for all components and all points
! Density_gas_for_particular_spc  is Elemental function finds density for particular gas    component "l"
! Density_liq_for_particular_spc  is Elemental function finds density for particular liquid component "l"
! Note Elemental functions work equally for scalar values and arrays.
! Above two functions contain physics/properties of the medium
! All of them have the flag is_D. It means density value (nothing is_D) or density derivative value (is_D = 1 or 2)
!
! Requirement:
!       * if you use these functions with the flag is_D
!--******************************************************************

  PURE FUNCTION Density_mix (Press, Temp, YAll, nlocal) RESULT(rho_m)
    IMPLICIT NONE
    INTEGER,                              INTENT(IN) :: nlocal
    REAL (pr), DIMENSION (nlocal),        INTENT(IN) :: Press,   Temp
    REAL (pr), DIMENSION (nlocal, Nspec), INTENT(IN) :: YAll
    REAL (pr), DIMENSION (nlocal)                    :: rho_m
    rho_m = SUM(YAll*Density (Press, Temp, nlocal, is_gas=.TRUE., is_liq=.TRUE.),DIM=2)
  END FUNCTION Density_mix

  PURE FUNCTION Density (Press, Temp, nlocal, is_gas, is_liq, is_D) RESULT(rho)
    IMPLICIT NONE
    INTEGER,                       INTENT(IN) :: nlocal
    REAL (pr), DIMENSION (nlocal, Nspec)      :: rho
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: Press,   Temp
    INTEGER,                       INTENT(IN), OPTIONAL :: is_D
    LOGICAL,                       INTENT(IN), OPTIONAL :: is_gas, is_liq
    INTEGER                                             :: l
    ! IF (.NOT.PRESENT(is_D) .AND. .NOT.PRESENT(is_p)) THEN
    !   IF (Ngas>0) FORALL (l = 1:Ngas)       rho(:,l) = Density_gas_for_particular_spc (Press, Temp, l)
    !   IF (Nliq>0) FORALL (l = Ngas+1:Nspec) rho(:,l) = Density_liq_for_particular_spc (Press, Temp, l)
    ! ELSEIF (PRESENT(is_D)) THEN
    !   IF (Ngas>0) FORALL (l = 1:Ngas)       rho(:,l) = Density_gas_for_particular_spc (Press, Temp, l, is_D)
    !   IF (Nliq>0) FORALL (l = Ngas+1:Nspec) rho(:,l) = Density_liq_for_particular_spc (Press, Temp, l, is_D)
    ! ELSE
    !   CALL error ("error in Density")
    ! END IF
    IF (ISPRESENT(is_gas) .AND. Ngas>0)  FORALL (l = 1:Ngas)       rho(:,l) = Density_gas_for_particular_spc (Press, Temp, l, is_D)
    IF (ISPRESENT(is_liq) .AND. Nliq>0)  FORALL (l = Ngas+1:Nspec) rho(:,l) = Density_liq_for_particular_spc (Press, Temp, l, is_D)
    ! IF (NOTPRESENT(is_gas) .AND. NOTPRESENT(is_liq)) CALL error ("error in Density function. Define is_gas and is_liq!") !delete or comment
  END FUNCTION Density
!--*****************************************************************************
! Density_liq_for_particular_spc calculates density for the liquid "l"
! this function returns:
!       * density: is_D = nothing
!       * drho/dP: is_D = 1
!       * drho/dT: is_D = 2
!--*****************************************************************************

  ELEMENTAL REAL(pr) FUNCTION Density_liq_for_particular_spc(Press, Temp, l, is_D) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: Press, Temp
    INTEGER,   INTENT(IN), OPTIONAL :: is_D
    LOGICAL                         :: fail
    IF (.NOT.PRESENT(is_D)) THEN
      IF (spc_EOS(l) == 1) THEN
        rho = Z_rho(l) + Z_P(l)*Press - Z_T(l)*Temp
      END IF
    ELSEIF (is_D.EQ.1) THEN
      IF (spc_EOS(l) == 1) THEN
        rho =   Z_P(l)
      END IF
    ELSEIF (is_D.EQ.2) THEN
      IF (spc_EOS(l) == 1) THEN
        rho = - Z_T(l)
      END IF
    END IF
  END FUNCTION Density_liq_for_particular_spc
!--*****************************************************************************
! Density_gas_for_particular_spc calculates density for the gas "l"
! this function returns:
!       * density: is_D = nothing
!       * drho/dP: is_D = 1
!       * drho/dT: is_D = 2
!--*****************************************************************************
  ELEMENTAL REAL(pr) FUNCTION Density_gas_for_particular_spc(Press, Temp, l, is_D) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: Press, Temp
    INTEGER,   INTENT(IN), OPTIONAL :: is_D
    LOGICAL                         :: fail
    IF (.NOT.PRESENT(is_D)) THEN
      IF (spc_EOS(l) == 1) THEN
        rho = (Eu/R_in(l))*Press/Temp
      END IF
    ELSEIF (is_D.EQ.1) THEN
      IF (spc_EOS(l) == 1) THEN
        rho = (Eu/R_in(l))/Temp
      END IF
    ELSEIF (is_D.EQ.2) THEN
      IF (spc_EOS(l) == 1) THEN
        rho = - (Eu/R_in(l))*(Press/(Temp**2))
      END IF
    END IF
  END FUNCTION Density_gas_for_particular_spc

!--******************************************************************
! calc_sound_mix calculates speed of sound in gas-liquid medium
!  for gases: c^2 = (gamma*P/rho)*Eu, P=rho*R*T/Eu, R=Cv(gam-1)
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * rho_prev (if liquids exist)
!       * YAll_prev
! Requirement. Next vars MUST be calculated BEFORE calc_sound_mix function:
!       * pressure_prev (if liquids exist)
!       * ulocal (:,n_temp)
!--******************************************************************
  FUNCTION calc_sound_mix (ulocal, nlocal, ne_local) RESULT(sound)
    IMPLICIT NONE
    INTEGER,                               INTENT(IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local),INTENT(IN) :: ulocal
    REAL (pr), DIMENSION (nlocal)       :: sound, Temp
    REAL (pr), DIMENSION (nlocal)       :: a, b, gam
    REAL (pr), DIMENSION (nlocal,2)     :: props_t
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll_tmp, sound_spc, drho_dT, tmp
    Temp = ulocal (:,n_temp)
    rho_mix = ulocal (:,n_den)

    IF (case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1)) THEN
      CALL fraction_avg2(props_t, cv_in, cp_in, YAll_prev, U_LOCAL=ulocal)
      gam(:)   = props_t(:,2)/props_t(:,1)
      sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*props_t(:,1)*Temp)
    ! ELSEIF (ANY(spc_EOS.EQ.1)) THEN
    !   CALL fraction_avg1(props_t(:,1), cv_in, YAll_prev, U_LOCAL=ulocal)         ! props_t(:,1) and YAll_prev are calculated
    !   CALL fraction_avg1(props_t(:,2), R_in,  YAll_prev, N_GAS_ONLY_FLAG=.TRUE.) ! props_t(:,2) R_mix only for gases
    !   ! CALL calc_temperature(Temp, ulocal, CALC_CV_PREV=.FALSE., CALC_YALL_PREV=.FALSE.)
    !   rho_prev(:,:) = Density(pressure_prev, Temp, is_gas=.TRUE., is_liq=.TRUE.)
    !   sound_spc = calc_sound_speed(pressure_prev, Temp, is_gas=.TRUE., is_liq=.TRUE.)
    !   YAll_tmp = YAll_prev*SPREAD(ulocal(:,n_den),DIM=2,NCOPIES=Nspec)/(rho_prev**2) ! here YAll_tmp is not mass fraction: n_i/rho_i^2
    !   a(:) = 1.0_pr + props_t(:,2)/props_t(:,1)
    !   a(:) = a(:) + (pressure_prev/(ulocal(:,n_den)*props_t(:,1)))*MATMUL(YAll_tmp(:,Ngas+1:Nspec),S_l1(Ngas+1:Nspec))
    !   b(:) = ulocal(:,n_den)*MATMUL(YAll_tmp(:,1:Nspec),sound_spc(1:Nspec)**2)
    !   sound(:) = SQRT(a/b)
    ELSE
      CALL fraction_avg1(Cv_mix_prev, cv_in, YAll_prev, U_LOCAL=ulocal)
      sound_spc = calc_sound_speed(pressure_prev, Temp, is_gas=.TRUE., is_liq=.TRUE.)
      rho_prev = Density(pressure_prev, Temp, nlocal, is_gas=.TRUE., is_liq=.TRUE.)
      drho_dT = Density(pressure_prev, Temp, nlocal, is_gas=.TRUE., is_liq=.TRUE., is_D=2)
      tmp = YAll_prev*SPREAD(rho_mix, DIM=2, NCOPIES=Nspec)/rho_prev**2
      sound(:) = SQRT((1.0_pr - (Eu*pressure_prev/(rho_mix*Cv_mix_prev))*SUM(tmp*drho_dT, DIM=2))/(rho_mix*SUM(tmp/sound_spc**2,DIM=2)))
    END IF

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_sound_mix'
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp, 'Temp')
      CALL PRINT_MINMAX_ARRAY        (sound, 'sound')
      IF (case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1)) THEN
        CALL PRINT_MINMAX_ARRAY        (props_t(:,1), 'props_t(:,1): cv_mix')
        CALL PRINT_MINMAX_ARRAY        (props_t(:,2), 'props_t(:,2): cp_mix')
      ELSE
        CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
        CALL PRINT_MINMAX_ARRAY_2D_ANY (rho_prev, 'rho_prev', Nspec)
      END IF
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_sound_mix'
    END IF
  END FUNCTION calc_sound_mix

!--*****************************************************************************
! calc_sound_speed
!--*****************************************************************************
  PURE FUNCTION calc_sound_speed(Press, Temp, is_gas, is_liq) RESULT(sound)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, Nspec)      :: sound
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: Press,   Temp
    LOGICAL,                     INTENT(IN), OPTIONAL :: is_gas, is_liq
    INTEGER                                 :: l

      IF (ISPRESENT(is_gas) .AND. Ngas>0) FORALL (l = 1:Ngas)       sound(:,l) = sound_gas_for_particular_spc (Press, Temp, l)
      IF (ISPRESENT(is_liq) .AND. Nliq>0) FORALL (l = Ngas+1:Nspec) sound(:,l) = sound_liq_for_particular_spc (Press, Temp, l)

  END FUNCTION calc_sound_speed

  ELEMENTAL REAL(pr) FUNCTION sound_gas_for_particular_spc(Press, Temp, l) RESULT(sound)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: Press, Temp
    IF (spc_EOS(l) == 1) THEN ! Ideal gas
      sound = SQRT(gamm(l)*R_in(l)*Temp)
    END IF
  END FUNCTION sound_gas_for_particular_spc

  ELEMENTAL REAL(pr) FUNCTION sound_liq_for_particular_spc(Press, Temp, l) RESULT(sound)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: Press, Temp
    IF (spc_EOS(l) == 1) THEN ! Linear liquid
      sound = C_sound_in(l)
    END IF
  END FUNCTION sound_liq_for_particular_spc



END MODULE equations_compressible_thrm_func
