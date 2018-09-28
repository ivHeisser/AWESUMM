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
  SUBROUTINE Read_species()
    USE input_file_reader
    IMPLICIT NONE
    CHARACTER(LEN=256) :: numstrng
    INTEGER            :: i, j
    LOGICAL            :: file_exists

    IF (par_rank.EQ.0) PRINT*, '--***** Reading property files...'
  ! Allocate and initialize
    ALLOCATE(gr_in(1:Nspec*dim))
    gr_in(:) = 0.0_pr
    ALLOCATE(bD_in(1:Nspec))
    bD_in(:) = 0.0_pr
    ALLOCATE(mu_in(1:Nspec))
    mu_in(:) = 0.0_pr
    ALLOCATE(kk_in(1:Nspec))
    kk_in(:) = 0.0_pr
    ALLOCATE(MW_in(1:Nspec))
    MW_in(:) = 0.0_pr
    ALLOCATE(gamm(1:Nspec))
    gamm(:) = 1.0_pr
    ALLOCATE(cp_in(1:Nspec))
    cp_in(:) = 0.0_pr
    ALLOCATE(cv_in(1:Nspec))
    cv_in = 0.0_pr
    ALLOCATE(R_in (1:Nspec))
    R_in = 0.0_pr
    ALLOCATE(p0_in (1:Nspec))
    p0_in  = 0.0_pr
    ALLOCATE(rho_in (1:Nspec))
    rho_in = 0.0_pr
    ALLOCATE(C_sound_in(1:Nspec))
    C_sound_in = 0.0_pr
    ALLOCATE(spc_name  (1:Nspec))
    spc_name = 1
    ALLOCATE(spc_EOS  (1:Nspec))
    spc_EOS = 1
    ALLOCATE(spc_phase (1:Nspec)) !0 gas, 1 liquid
    spc_phase = 0
    ALLOCATE(spc_full_name(1:Nspec))
    spc_full_name = 'None'
    ALLOCATE(T_in(1:Nspec))
    T_in = 1.0_pr
    ALLOCATE(alpha_v_in(1:Nspec))
    alpha_v_in = 0.0_pr
    ALLOCATE(sigma  (1:Nspec,1:Nspec))
    sigma = 0.0_pr

    Ngas = 0
    Nliq = 0
    CALL input_integer_vector('spc_name',spc_name(1:Nspec),Nspec,'stop',' species name')
    IF(ANY(spc_name.EQ.dominant_spc).EQ..FALSE.) CALL error('dominant component does not contain in the list of species')
    CALL input_integer_vector('spc_EOS',spc_EOS(1:Nspec),Nspec,'default','Equation of state for each component. Default = 1 (ideal gas and linear liquid)')
    IF (ANY(spc_EOS.NE.1)) CALL error ("error in spc_EOS. EOS does not exist")
    DO i=1,Nspec
      ! MAT_PROP_LIB_PATH is defined in the main Makefile. It is path to properties files
      WRITE(numstrng,'(A,I2.2,A)') MAT_PROP_LIB_PATH, spc_name(i),'.txt'
      IF (par_rank.EQ.0) PRINT*,'   Reading files',numstrng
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
        Eu=1.0_pr ! before dimensionization. the fucntion will return physical value of density
        rho_in(i)= Density_gas_for_particular_spc(p0, T0, i)                ! Important only for liquids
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
    ! PRINT*, 'sigma=',sigma
    IF     (Ngas >0 .AND. Nliq >0) THEN
      case_component = 1
    ELSEIF (Ngas==0 .AND. Nliq >0) THEN
      case_component = 2
    ELSEIF (Ngas >0 .AND. Nliq==0) THEN
      case_component = 3
    ELSE
      CALL error('error: case_component is incorrect, because number Nliq or Ngas is negative')
    END IF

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
    rho_previous(:,:) = Density(P, Temp_prev, is_gas=.TRUE., is_liq=.TRUE.)
    IF (NOTPRESENT(is_D)) THEN
        F = SUM(YAll_prev(:,:)/rho_previous(:,:), DIM=2) - 1.0_pr/rho_mix
    ELSE
      drho_dP(:,:) = Density(P, Temp_prev, is_D=1, is_gas=.TRUE., is_liq=.TRUE.) !returns drho/dP
      F = - SUM(YAll_prev(:,:)*drho_dP/rho_previous(:,:)**2, DIM=2)
    END IF
  END FUNCTION Function_EOS
!--******************************************************************
! calc_pressure calculate pressure of the mix,
! in this function next GLOBAL vars are calc:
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

    IF (case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1)) THEN !only gas
      pressure(:) = rho_mix*R_gas_prev*Temp_prev/Eu
      ! print*, 'calc_pressure ideal gases'
    ELSEIF(Nliq.EQ.1 .AND. ANY(spc_EOS.EQ.1)) THEN
      b(:) = (Z_rho(iliq) - Z_T(iliq)*Temp_prev - rho_mix*(YAll_prev(:,iliq) + Z_P(iliq)*Temp_prev*R_gas_prev/Eu))/Z_P(iliq)
      c(:) = (Z_T(iliq)*Temp_prev - Z_rho(iliq))*Temp_prev*R_gas_prev*rho_mix/(Z_P(iliq)*Eu)
      pressure(:) = (-b + SQRT(b**2 - 4.0_pr*c))/2.0_pr
      ! print*, 'calc_pressure: 1 linear liquid and ideal gases'
    ELSE
      ! print*,'calc_pressure Newton iterations'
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
!       * disturbance of pressure (CALC_DIAG=FALSE or nothing) for DRHS function
!       * Auxiliary array to calculate diagonal disturbance of pressure (CALC_DIAG=TRUE) for DRHS_diag function
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * CALC_DIAG=FALSE or nothing:
!           * YAll_p (only if CALC_YALL_P=TRUE)
! Requirement. Next vars MUST be calculated BEFORE calc_pressure_drhs function:
!       * Temp_prev
!       * pressure_prev
!       * Temp_p        (CALC_DIAG=FALSE or nothing)
!       * Cv_mix_prev   (CALC_DIAG=TRUE)
!--******************************************************************
  SUBROUTINE calc_pressure_drhs (prs_p, ulocal_prev, ulocal_p, CALC_YALL_PREV, CALC_YALL_P, CALC_DIAG)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)           :: ulocal_prev, ulocal_p
    LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL_PREV, CALC_YALL_P, CALC_DIAG
    REAL (pr), DIMENSION (nwlt)                            :: prs_p, rho_m_p, R_gas_prev, R_gas_p
    REAL (pr), DIMENSION (nwlt,Nspec)                      :: drho_dT, drho_dP
    LOGICAL                                                :: simple_model
    simple_model = case_component.EQ.3 .AND. ANY(spc_EOS.EQ.1) !only ideal gas
    rho_mix = ulocal_prev (:, n_den)

    IF (ISPRESENT(CALC_YALL_PREV)) CALL calc_YAll(ulocal_prev, YAll_prev)
    IF (simple_model) THEN ! only ideal gas
      CALL fraction_avg1 (R_gas_prev, R_in, YAll_prev, N_GAS_ONLY_FLAG =.TRUE.)
    ELSE
      rho_prev = Density(pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE.)
      drho_dP  = Density(pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE., is_D=1)
      drho_dT  = Density(pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE., is_D=2)
    END IF
    IF (NOTPRESENT(CALC_DIAG)) THEN
      IF (ISPRESENT(CALC_YALL_P)) CALL calc_YAll(ulocal_prev, YAll_p, is_p=.TRUE., u_p=ulocal_p)
      rho_m_p = ulocal_p    (:, n_den)
      IF (simple_model) THEN ! only ideal gases
        CALL fraction_avg1 (R_gas_p, R_in, YAll_p, N_GAS_ONLY_FLAG =.TRUE.)
        prs_p(:) = (rho_m_p*R_gas_prev*Temp_prev + rho_mix*R_gas_p*Temp_prev + rho_mix*R_gas_prev*Temp_p)/Eu
      ELSE
        prs_p(:) = SUM(YAll_p(:,:)/rho_prev(:,:),DIM=2) - SUM(YAll_prev*drho_dT/rho_prev**2,DIM=2)*Temp_p + rho_m_p/rho_mix**2/ &
                   SUM(YAll_prev*drho_dP/rho_prev**2,DIM=2)
      END IF
    ELSE ! Diag value of pressure.
      IF (simple_model) THEN !only ideal gas
        prs_p(:) = (R_gas_prev/Cv_mix_prev)/Eu
      ELSE                          ! gas - liquid
        prs_p = - SUM(YAll_prev*drho_dT/rho_prev**2, DIM=2)/(rho_mix*Cv_mix_prev*SUM(YAll_prev*drho_dP/rho_prev**2, DIM=2))
      END IF
    END IF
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
  END SUBROUTINE calc_pressure_drhs

!--******************************************************************
! calc_temperature calculates:
!       * temperature (if perturbation is_p=FALSE or nothing)
!       * disturbance of temperature (if perturbation is_p=TRUE)
! Next GLOBAL vars are calculated:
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

    IF (ISPRESENT(CALC_YALL_PREV))   THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev, U_LOCAL=ulocal_prev)
    ELSEIF (ISPRESENT(CALC_CV_PREV)) THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev)
    END IF
    IF (ISPRESENT(CALC_YALL_P))   THEN
      CALL fraction_avg1 (Cv_mix_p, cv_in, YAll_p, U_LOCAL=ulocal_prev, U_LOCAL_P=ULOCAL_P)
    ELSEIF (ISPRESENT(CALC_CV_P)) THEN
      CALL fraction_avg1 (Cv_mix_p, cv_in, YAll_p, U_LOCAL_P=ULOCAL_P)
    END IF
    IF (NOTPRESENT(is_p)) THEN
      Temp(:) = ( ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den))&
      /(Cv_mix_prev*ulocal_prev(:,n_den))
      Temp_prev(:) = Temp(:)
    ELSEIF(ISPRESENT(is_p) .AND. PRESENT(ULOCAL_P)) THEN
      Temp(:) = (ULOCAL_P(:,n_eng)+0.5_pr*(SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den)**2)*ULOCAL_P(:,n_den)-SUM(ULOCAL_P(:,n_mom(1):n_mom(dim))*ulocal_prev(:,n_mom(1):n_mom(dim)),DIM=2)/ulocal_prev(:,n_den)) &
                / (ulocal_prev(:,n_den)* Cv_mix_prev(:)) & !Temperature' =(E_tot'-0.5rho' v^2-rhovv')/(rho cv_m)-(E_tot-0.5rho v^2)(rho'cv+rho cv')/(rho cv)^2
                  -(ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den))*(ULOCAL_P(:,n_den)*Cv_mix_prev(:)+ulocal_prev(:,n_den)*Cv_mix_p(:))/ (ulocal_prev(:,n_den)* Cv_mix_prev(:))**2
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
  PURE FUNCTION Density (Press, Temp, is_gas, is_liq, is_D) RESULT(rho)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, Nspec)      :: rho
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: Press,   Temp
    INTEGER,                     INTENT(IN), OPTIONAL :: is_D
    LOGICAL,                     INTENT(IN), OPTIONAL :: is_liq, is_gas
    INTEGER                                           :: l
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
    REAL (pr), DIMENSION (nlocal)       :: sound, Temp, rho_mix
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
      rho_prev = Density(pressure_prev, Temp, is_gas=.TRUE., is_liq=.TRUE.)
      drho_dT = Density(pressure_prev, Temp, is_gas=.TRUE., is_liq=.TRUE., is_D=2)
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
!--*****************************************************************************
! calc_omega calculates surface tension force
! omega = sigma*(|grad Y|*I - grad Y*grad Y/|grad Y|)      (only if is_p = FALSE or nothing)
! To calculate perturbation of omega it needs to remember next fact:
!               df(|x|)/dx = sgn(x)*df(x)/dx
! domega = sigma*(|grad dY|*I - 2*grad Y*grad dY/|grad Y| + grad Y*grad Y*|grad dY|/|grad Y|^2)      (only if is_p = TRUE)
!--*****************************************************************************
  FUNCTION calc_omega(gradY_prev, u_prev, meth, is_p, gradY_p, u_p) RESULT(omega)
    IMPLICIT NONE
    INTEGER,                                INTENT(IN) :: meth
    REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN) :: gradY_prev
    REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN) :: u_prev
    REAL (pr), DIMENSION (Nspecm,nwlt,dim), INTENT(IN), OPTIONAL :: gradY_p
    REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN), OPTIONAL :: u_p
    LOGICAL,                                INTENT(IN), OPTIONAL :: is_p
    INTEGER                                              :: i
    REAL (pr)                                            :: MinA, MaxA
    REAL (pr), DIMENSION (nwlt,dim,dim)                  :: omega, tmp_prev, tmp_p1, tmp_p2
    REAL (pr), DIMENSION (nwlt,Nspecm)                   :: NgradY_prev, NgradY_p
    REAL (pr), DIMENSION (dim,dim)                       :: identity

    identity = 0.0_pr
    FORALL (i = 1:dim) identity(i,i) = 1.0_pr
    DO i=1,Nspecm
      NgradY_prev(:,i) = L2_norm (gradY_prev(i,:,:),2)
    END DO
    tmp_prev = Dyadic_product(gradY_prev(1,:,:), gradY_prev(1,:,:), nwlt, dim)

    IF (NOTPRESENT(is_p)) THEN
      IF (Nspecm==1) THEN
        FORALL (i = 1:nwlt) omega(i,:,:) = sigma(1,2)*(NgradY_prev(i,1)*identity - tmp_prev(i,:,:)/regularization(NgradY_prev(i,1)))
      END IF
    ELSE
      IF (.NOT. PRESENT(gradY_p) .OR. .NOT. PRESENT(u_p)) CALL error ("ERROR: incorrect calling of calc_omega")
      DO i=1,Nspecm
        NgradY_p(:,i) = L2_norm (gradY_p(i,:,:),2)
      END DO

      IF (Nspecm==1) THEN
        tmp_p1 = Dyadic_product(gradY_p(1,:,:), gradY_prev(1,:,:), nwlt, dim)
        tmp_p2 = Dyadic_product(gradY_prev(1,:,:), gradY_p(1,:,:), nwlt, dim)
        FORALL (i = 1:nwlt) omega(i,:,:) = sigma(1,2)*(NgradY_p(i,1)*identity - tmp_p1(i,:,:)/regularization(NgradY_prev(i,1)) - tmp_p2(i,:,:)/regularization(NgradY_prev(i,1)) + tmp_prev(i,:,:)*NgradY_p(i,1)/regularization(NgradY_prev(i,1))**2)
      END IF
    END IF

    print*, 'calc_omega: tmp_prev', minval(tmp_prev), maxval(tmp_prev)
    print*, 'calc_omega: NgradY_prev', minval(NgradY_prev(:,1)), maxval(NgradY_prev(:,1))
    print*, 'calc_omega: NgradY_prev', minval(regularization(NgradY_prev(:,1))), maxval(regularization(NgradY_prev(:,1)))

    print*, '§ MIN MAX val=',minval(omega), maxval(omega), 'NOTPRESENT(is_p)=', NOTPRESENT(is_p)
  END FUNCTION calc_omega

  ELEMENTAL FUNCTION regularization(a) RESULT(b)
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: a
    REAL (pr)             :: b
    b = SQRT(a**2 + (level_set_alpha/level_set_delta)**2* EXP(-level_set_beta*(level_set_delta*a)**2))
  END FUNCTION
!--*****************************************************************************
! calc_sigma calculates surface tension tensor
!
!--*****************************************************************************
  FUNCTION calc_sigma(Temp_prev, u_prev, is_p, Temp_p, u_p) RESULT(surf_tens)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: Temp_prev
    REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_prev
    REAL (pr), DIMENSION (nwlt),    INTENT(IN), OPTIONAL :: Temp_p
    REAL (pr), DIMENSION (nwlt,ne), INTENT(IN), OPTIONAL :: u_p
    LOGICAL,                        INTENT(IN), OPTIONAL :: is_p
    REAL (pr), DIMENSION (nwlt)              :: surf_tens

    IF (NOTPRESENT(is_p)) THEN
      surf_tens = sigma(1,2)
    ELSE
      surf_tens = 0.0_pr
    END IF
  END FUNCTION calc_sigma


END MODULE equations_compressible_thrm_func
