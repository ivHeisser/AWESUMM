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
    FPressure_Linear_Liquid, &
    calc_pressure, &
    calc_pressure_drhs, &
    calc_sound, &
    calc_temperature, &
    Density, &
    Density_gas, &
    Density_liquid, &
    Density_liquid_for_particular_spc, &
    Density_gas_for_particular_spc
CONTAINS
!--******************************************************************
! Functional=sum (Y_k/rho_k) - 1/rho_m = 0
! which is the result of mathematical identity: sum of volume fraction = 1
! Requirement: gas must be ideal, because this
!--******************************************************************
  PURE FUNCTION FPressure_Linear_Liquid(P, is_D) RESULT(F)
    IMPLICIT NONE
    INTEGER       :: l
    REAL (pr), DIMENSION (nwlt), INTENT (IN)    :: P
    LOGICAL,   OPTIONAL,         INTENT (IN)    :: is_D
    REAL (pr), DIMENSION (nwlt)                 :: F
    F = 0.0_pr
    IF (NOTPRESENT(is_D)) THEN
      IF (case_component.NE.3) THEN
        DO l = Ngas+1, Nspec
          F = F + YAll_prev(:,l)/Density_liquid_for_particular_spc (P, Temp_prev,l)
        END DO
      END IF
      IF (case_component.NE.2) THEN
        F = F + Temp_prev*R_gas_prev/P/Eu
      END IF
      F = F - 1.0_pr/rho_mix
    ELSE
      IF (case_component.NE.3) THEN
        DO l = Ngas+1, Nspec
          F = F - (YAll_prev(:,l)/Density_liquid_for_particular_spc (P, Temp_prev, l)**2)*Z_P(l)
        END DO
      END IF
      IF (case_component.NE.2) THEN
        F = F - Temp_prev*R_gas_prev/P**2/Eu
      END IF
    END IF
  END FUNCTION FPressure_Linear_Liquid
!--******************************************************************
! calc_pressure calculate pressure of the mix,
! in this function next GLOBAL vars are calc:
!       * YAll_prev (only if CALC_YALL=TRUE)
!       * R_gas_prev
!       * pressure_prev
! Requirement. Next vars MUST be calculated BEFORE calc_pressure_drhs function:
!       * Temp_prev
!       * pressure_prev: guess value for Newton's iterations
!--******************************************************************

  SUBROUTINE calc_pressure (pressure, ulocal, CALC_YALL)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)           :: ulocal
    LOGICAL,                         INTENT (IN), OPTIONAL :: CALC_YALL
    REAL (pr), DIMENSION (nwlt)                            :: b, c
    REAL (pr), DIMENSION (nwlt)                            :: pressure
    INTEGER                                                :: iliq, i
    iliq = Ngas+1
    rho_mix = ulocal (:, n_den)
    IF (ISPRESENT(CALC_YALL)) THEN
      CALL fraction_avg1(R_gas_prev, R_in, YAll_prev, U_LOCAL=ulocal, N_GAS_ONLY_FLAG =.TRUE.)
    ELSE
      CALL fraction_avg1(R_gas_prev, R_in, YAll_prev, N_GAS_ONLY_FLAG =.TRUE.)
    END IF

    IF (case_component.EQ.3) THEN !only gas
      pressure(:) = rho_mix*R_gas_prev*Temp_prev/Eu
    ELSEIF(Nliq.EQ.1) THEN
      b(:) = (Z_rho(iliq) - Z_T(iliq)*Temp_prev - rho_mix*(YAll_prev(:,iliq) + Z_P(iliq)*Temp_prev*R_gas_prev/Eu))/Z_P(iliq)
      c(:) = (Z_T(iliq)*Temp_prev - Z_rho(iliq))*Temp_prev*R_gas_prev*rho_mix/(Z_P(iliq)*Eu)
      pressure(:) = (-b + SQRT(b**2 - 4.0_pr*c))/2.0_pr
    ELSE
      pressure(:) = NEWTON(FPressure_Linear_Liquid, pressure_prev, max_iter_EOS, tol_EOS)
      ! pressure(:) = IterativeMethod(pressure,FPressure_Linear_Liquid_For_Iterative, R_gas_prev, ulocal, VelT, YAll, nlocal, ne_local, tol_EOS)
    END IF
    pressure_prev = pressure

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_pressure'
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL=', ISPRESENT(CALC_YALL)
      CALL PRINT_MINMAX_ARRAY        (R_gas_prev, 'R_gas_p')
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_p', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev')
      CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_pressure'
    END IF
  END SUBROUTINE calc_pressure
!--******************************************************************
! calc_pressure_drhs calculates:
!       * disturbance of pressure (CALC_DIAG=FALSE or nothing) for DRHS function
!       * Auxiliary array to calculate diagonal disturbance of pressure (CALC_DIAG=TRUE) for DRHS_diag function
! Next GLOBAL vars are calculated:
!       * rho_mix
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * R_gas_prev
!       * CALC_DIAG=FALSE or nothing:
!           * YAll_p (only if CALC_YALL_P=TRUE)
!           * R_gas_p
!           * pressure_p
!           * rho_prev (this feature is not used)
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
    REAL (pr), DIMENSION (nwlt)                            :: prs_p, rho_m_p
    REAL (pr), DIMENSION (nwlt)                            :: Numerator, Denominator
    INTEGER                                                :: flag ! 0 - full derivative, 1 - rho*v_i, 2 - rho*e
    INTEGER                                                :: l
    rho_mix = ulocal_prev (:, n_den)
    rho_m_p = ulocal_p    (:, n_den)

    IF (ISPRESENT(CALC_YALL_PREV)) THEN
      CALL fraction_avg1 (R_gas_prev, R_in, YAll_prev, U_LOCAL=ulocal_prev, N_GAS_ONLY_FLAG =.TRUE.)
    ELSE
      CALL fraction_avg1 (R_gas_prev, R_in, YAll_prev, N_GAS_ONLY_FLAG =.TRUE.)
    END IF

    IF (NOTPRESENT(CALC_DIAG)) THEN
      IF (ISPRESENT(CALC_YALL_P)) THEN
        CALL fraction_avg1 (R_gas_p, R_in, YAll_p, U_LOCAL=ulocal_p, N_GAS_ONLY_FLAG =.TRUE.)
      ELSE
        CALL fraction_avg1 (R_gas_p, R_in, YAll_p, N_GAS_ONLY_FLAG =.TRUE.)
      END IF

      IF (case_component.EQ.3) THEN ! only gas
        prs_p(:) = (rho_m_p*R_gas_prev*Temp_prev + rho_mix*R_gas_p*Temp_prev + rho_mix*R_gas_prev*Temp_p)/Eu
      ELSE                          ! gas - liquid
        rho_prev(:,Ngas+1:Nspec) = Density_liquid(pressure_prev, Temp_prev)
        Numerator(:) = SUM(YAll_p(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)),DIM=2) &
          + MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)**2), Z_T(Ngas+1:Nspec))*Temp_p &
          + (Temp_p*R_gas_prev+Temp_prev*R_gas_p)/(Eu*pressure_prev) &
          + rho_m_p/rho_mix**2
        Denominator(:) = Temp_prev*R_gas_prev/pressure_prev**2/Eu &
          +MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,1:Nliq)**2), Z_p(Ngas+1:Nspec))
        prs_p(:) = Numerator/Denominator
        pressure_p(:) = prs_p(:)
      END IF
    ELSE ! Diag value of pressure.
      IF (case_component.EQ.3) THEN !only gas
        prs_p(:) = (R_gas_prev/Cv_mix_prev)/Eu
      ELSE                          ! gas - liquid
        rho_prev(:,Ngas+1:Nspec) = Density_liquid(pressure_prev, Temp_prev)
        Numerator(:) = MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)**2),Z_T(Ngas+1:Nspec)) &
          + R_gas_prev(:)/pressure_prev(:)/Eu
        Denominator(:) = Temp_prev*R_gas_prev/pressure_prev**2/Eu &
          + MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)**2),Z_P(Ngas+1:Nspec))
        prs_p(:) = Numerator/Denominator/(rho_mix*Cv_mix_prev)
      END IF
    END IF
    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_pressure_drhs'
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV), ' CALC_YALL_P=', ISPRESENT(CALC_YALL_P), ' DIAG=',ISPRESENT(CALC_DIAG)
      CALL PRINT_MINMAX_ARRAY        (R_gas_prev, 'R_gas_prev')
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev')
      CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
      CALL PRINT_MINMAX_ARRAY        (prs_p, 'prs_p')
      IF (case_component.NE.3) CALL PRINT_MINMAX_ARRAY_2D_ANY (rho_prev(:,Ngas+1:Nspec), 'rho_prev', Nliq)
      IF (NOTPRESENT(CALC_DIAG)) THEN
        CALL PRINT_MINMAX_ARRAY        (R_gas_p, 'R_gas_p')
        CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_p, 'YAll_p', Nspec)
      ELSE
        CALL PRINT_MINMAX_ARRAY        (Cv_mix_prev, 'R_gas_p')
      END IF
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_pressure_drhs DIAG=',ISPRESENT(CALC_DIAG)
    END IF
  END SUBROUTINE calc_pressure_drhs
!--******************************************************************
! calc_sound calculates speed of sound in gas-liquid medium
!  for gases: c^2 = (gamma*P/rho)*Eu, P=rho*R*T/Eu, R=Cv(gam-1)
! Next GLOBAL vars are calculated:
!       * rho_prev (if liquids exist)
!       * Temp_prev (takes from prev step (interpolated value))
!       * YAll_prev
! Requirement. Next vars MUST be calculated BEFORE calc_pressure_drhs function:
!       * pressure_prev (if liquids exist)
!       * Temp_p        (CALC_DIAG=FALSE or nothing)
!       * Cv_mix_prev   (CALC_DIAG=TRUE)
!--******************************************************************
  FUNCTION calc_sound (ulocal, nlocal, ne_local) RESULT(sound)
    IMPLICIT NONE
    INTEGER,                               INTENT(IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local),INTENT(IN) :: ulocal
    REAL (pr), DIMENSION (nlocal)       :: sound, Temp_prev
    REAL (pr), DIMENSION (nlocal)       :: a, b, gam
    REAL (pr), DIMENSION (nlocal,2)     :: props_t
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll_tmp
    Temp_prev = ulocal (:,n_temp)

    IF (case_component.EQ.3) THEN
      CALL fraction_avg2(props_t, cv_in, cp_in, YAll_prev, U_LOCAL=ulocal)
      gam(:)   = props_t(:,2)/props_t(:,1)
      sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*props_t(:,1)*Temp_prev)
    ELSE
      CALL fraction_avg1(props_t(:,1), cv_in, YAll_prev, U_LOCAL=ulocal)         ! props_t(:,1) and YAll_prev are calculated
      CALL fraction_avg1(props_t(:,2), R_in,  YAll_prev, N_GAS_ONLY_FLAG=.TRUE.) ! props_t(:,2) R_mix only for gases
      ! CALL calc_temperature(Temp_prev, ulocal, CALC_CV_PREV=.FALSE., CALC_YALL_PREV=.FALSE.)
      rho_prev(:,:) = Density(pressure_prev, Temp_prev)
      YAll_tmp = YAll_prev*SPREAD(ulocal(:,n_den),DIM=2,NCOPIES=Nspec)/(rho_prev**2) ! here YAll_tmp is not mass fraction: n_i/rho_i^2
      a(:) = 1.0_pr + props_t(:,2)/props_t(:,1)
      a(:) = a(:) + (pressure_prev/(ulocal(:,n_den)*props_t(:,1)))*MATMUL(YAll_tmp(:,Ngas+1:Nspec),S_l1(Ngas+1:Nspec))
      b(:) = ulocal(:,n_den)*MATMUL(YAll_tmp(:,1:Nspec),Ma_in(1:Nspec)**2)
      sound(:) = SQRT(a/b)
    END IF

    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_sound'
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev')
      CALL PRINT_MINMAX_ARRAY        (sound, 'sound')
      IF (case_component.NE.3) THEN
        CALL PRINT_MINMAX_ARRAY        (props_t(:,1), 'props_t(:,1): cv_mix')
        CALL PRINT_MINMAX_ARRAY        (props_t(:,2), 'props_t(:,2): cp_mix')
      ELSE
        CALL PRINT_MINMAX_ARRAY        (props_t(:,1), 'props_t(:,1): cv_mix')
        CALL PRINT_MINMAX_ARRAY        (props_t(:,2), 'props_t(:,2): R_gas_mix')
        CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev')
        CALL PRINT_MINMAX_ARRAY_2D_ANY (rho_prev, 'rho_prev', Nspec)
      END IF
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_sound'
    END IF
  END FUNCTION calc_sound
!--******************************************************************
! calc_temperature calculates:
!       * temperature (if is_D=FALSE or nothing)
!       * disturbance of temperature (if is_D=TRUE)
! Next GLOBAL vars are calculated:
!       * YAll_prev (only if CALC_YALL_PREV=TRUE)
!       * YAll_p (only if CALC_YALL_P=TRUE)
!       * Cv_mix_prev (if CALC_CV_PREV=TRUE OR CALC_YALL_PREV=TRUE )
!       * Cv_mix_p    (if CALC_CV_P   =TRUE OR CALC_YALL_P   =TRUE )
! Requirement. Be carefull if you don't ask calculate some vars the function will not do it.
!--******************************************************************
  SUBROUTINE calc_temperature(Temp, ulocal_prev, CALC_CV_PREV, CALC_YALL_PREV, is_D, ULOCAL_P, CALC_CV_P, CALC_YALL_P)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt),     INTENT (INOUT) :: Temp
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)    :: ulocal_prev
    LOGICAL,   OPTIONAL,             INTENT (IN)    :: CALC_CV_PREV, CALC_YALL_PREV ! allow calculate cv and YAll
    LOGICAL,   OPTIONAL,             INTENT (IN)    :: is_D, CALC_CV_P, CALC_YALL_P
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
    IF (NOTPRESENT(is_D)) THEN
      Temp(:) = ( ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den))&
      /(Cv_mix_prev*ulocal_prev(:,n_den))
      Temp_prev(:) = Temp(:)
    ELSE
      Temp(:) = (ULOCAL_P(:,n_eng)+0.5_pr*(SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den)**2)*ULOCAL_P(:,n_den)-SUM(ULOCAL_P(:,n_mom(1):n_mom(dim))*ulocal_prev(:,n_mom(1):n_mom(dim)),DIM=2)/ulocal_prev(:,n_den)) &
                / (ulocal_prev(:,n_den)* Cv_mix_prev(:)) & !Temperature' =(E_tot'-0.5rho' v^2-rhovv')/(rho cv_m)-(E_tot-0.5rho v^2)(rho'cv+rho cv')/(rho cv)^2
                  -(ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den))*(ULOCAL_P(:,n_den)*Cv_mix_prev(:)+ulocal_prev(:,n_den)*Cv_mix_p(:))/ (ulocal_prev(:,n_den)* Cv_mix_prev(:))**2
      Temp_p(:) = Temp(:)
    END IF
    IF (debug_eq_compr) THEN
      IF (par_rank.EQ.0) PRINT*,'<><><> debug calc_temperature is_D=', ISPRESENT(is_D)
      IF (par_rank.EQ.0) PRINT*,'CALC_YALL_PREV=', ISPRESENT(CALC_YALL_PREV), ' CALC_YALL_P=', ISPRESENT(CALC_YALL_P), ' CALC_CV_PREV=',ISPRESENT(CALC_CV_PREV), ' CALC_CV_P=',ISPRESENT(CALC_CV_P), ' ULOCAL_P=', PRESENT(ULOCAL_P)
      CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev', Nspec)
      CALL PRINT_MINMAX_ARRAY        (Cv_mix_prev, 'Cv_mix_prev')
      CALL PRINT_MINMAX_ARRAY        (Temp, 'Temp')
      IF (ISPRESENT(is_D)) THEN
        CALL PRINT_MINMAX_ARRAY        (YAll_p, 'YAll_p')
        CALL PRINT_MINMAX_ARRAY        (Cv_mix_p, 'Cv_mix_p')
      END IF
      IF (par_rank.EQ.0) PRINT*,'<><><> END debug calc_temperature is_D=', ISPRESENT(is_D)
    END IF
  END SUBROUTINE calc_temperature
!--******************************************************************
! Below densities of liquid and gases are calculated
! Density        finds density for all components and all points
! Density_gas    finds density for all gas    components and all points
! Density_liquid finds density for all liquid components and all points

! Density_gas_for_particular_spc     is Elemental function finds density for particular gas    component "l"
! Density_liquid_for_particular_spc  is Elemental function finds density for particular liquid component "l"
! Note Elemental functions work equally for scalar values and arrays.
! Above two functions contain physics/properties of the medium
! All of them have the flag is_D. It means density value or density derivative value
!
! Requirement:
!       * if you use these functions with the flag is_D, you must be sure that you passed Press_p and Temp_p
!--******************************************************************
  PURE FUNCTION Density(Press, Temp, is_D, Press_p, Temp_p) RESULT(rho)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, Nspec)      :: rho
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: Press,   Temp
    REAL (pr), DIMENSION (nwlt), INTENT(IN), OPTIONAL :: Press_p, Temp_p
    LOGICAL,                     INTENT(IN), OPTIONAL :: is_D
    IF (.NOT.PRESENT(is_D)) THEN
      IF (Ngas>0) rho(:,1:Ngas)       = Density_gas    (Press, Temp)
      IF (Nliq>0) rho(:,Ngas+1:Nspec) = Density_liquid (Press, Temp)
    ELSE
      IF (Ngas>0) rho(:,1:Ngas)       = Density_gas    (Press, Temp, is_D, Press_p, Temp_p)
      IF (Nliq>0) rho(:,Ngas+1:Nspec) = Density_liquid (Press, Temp, is_D, Press_p, Temp_p)
    END IF
  END FUNCTION Density

  PURE FUNCTION Density_gas(Press, Temp, is_D, Press_p, Temp_p) RESULT(rho)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, Ngas)       :: rho
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: Press,   Temp
    REAL (pr), DIMENSION (nwlt), INTENT(IN), OPTIONAL :: Press_p, Temp_p
    LOGICAL,                     INTENT(IN), OPTIONAL :: is_D
    INTEGER                                           :: l
    DO l=1,Ngas
      rho(:,l) = Density_gas_for_particular_spc (Press, Temp, l, is_D, Press_p, Temp_p)
    END DO
  END FUNCTION Density_gas

  PURE FUNCTION Density_liquid(Press, Temp, is_D, Press_p, Temp_p) RESULT(rho)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, Nliq)       :: rho
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: Press,   Temp
    REAL (pr), DIMENSION (nwlt), INTENT(IN), OPTIONAL :: Press_p, Temp_p
    LOGICAL,                     INTENT(IN), OPTIONAL :: is_D
    INTEGER                                           :: l
    DO l=Ngas+1,Nspec
      rho(:,l-Ngas) = Density_liquid_for_particular_spc (Press, Temp, l)
    END DO
  END FUNCTION Density_liquid

  ELEMENTAL REAL(pr) FUNCTION Density_liquid_for_particular_spc(Press, Temp, l, is_D, Press_p, Temp_p) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: Press, Temp
    REAL (pr), INTENT(IN), OPTIONAL :: Press_p, Temp_p
    LOGICAL,   INTENT(IN), OPTIONAL :: is_D
    IF (NOTPRESENT(is_D)) THEN
      rho = Z_rho(l) + Z_P(l)*Press - Z_T(l)*Temp
    ELSE
      rho = Z_P(l)*Press_p - Z_T(l)*Temp_p
    END IF
  END FUNCTION Density_liquid_for_particular_spc

  ELEMENTAL REAL(pr) FUNCTION Density_gas_for_particular_spc(Press, Temp, l, is_D, Press_p, Temp_p) RESULT(rho)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: l
    REAL (pr), INTENT(IN) :: Press, Temp
    REAL (pr), INTENT(IN), OPTIONAL :: Press_p, Temp_p
    LOGICAL,   INTENT(IN), OPTIONAL :: is_D
    IF (NOTPRESENT(is_D)) THEN
      rho = Eu*Press/(Temp*R_in(l))
    ELSE
      rho = (Eu/R_in(l))*(Press_p/Temp-Press*Temp_p/(Temp**2))
    END IF
  END FUNCTION Density_gas_for_particular_spc



!--*****************************************************************************
! calc_sigma calculates surface tension tensor
!
!--*****************************************************************************
  ! FUNCTION calc_sigma(Temp_prev, u_prev, is_D, Temp_p, u_p) RESULT(sigma)
  !   IMPLICIT NONE
  !   REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: Temp_prev
  !   REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_prev
  !   REAL (pr), DIMENSION (nwlt),    INTENT(IN), OPTIONAL :: Press_p, Temp_p
  !   REAL (pr), DIMENSION (nwlt,ne), INTENT(IN), OPTIONAL :: u_p
  !   LOGICAL,                        INTENT(IN), OPTIONAL :: is_D
  !   REAL (pr), DIMENSION (nwlt,Nspec,Nspec)              :: sigma
  !
  ! END FUNCTION calc_sigma
!--*****************************************************************************

!--*****************************************************************************
  ! FUNCTION calc_capillary_tensor(Temp_prev, u_prev, is_D, Temp_p, u_p) RESULT(sigma)
  !   IMPLICIT NONE
  !   REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: Temp_prev
  !   REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_prev
  !   REAL (pr), DIMENSION (nwlt),    INTENT(IN), OPTIONAL :: Press_p, Temp_p
  !   REAL (pr), DIMENSION (nwlt,ne), INTENT(IN), OPTIONAL :: u_p
  !   LOGICAL,                        INTENT(IN), OPTIONAL :: is_D
  !   REAL (pr), DIMENSION (nwlt,Nspec,Nspec)              :: sigma
  !
  ! END FUNCTION calc_capillary_tensor
  ! FUNCTION Matrix_of_part_deriv(u_prev, u_p, D_TEMP, D_PRS, D_YALL, D_V)
  !   LOGICAL, OPTIONAL :: D_TEMP, D_PRS, D_YALL, D_V
  !   REAL (pr), DIMENSION (nwlt,ne), INTENT (IN) :: u_prev, u_p
  !   REAL (pr), DIMENSION (nwlt,ne)              :: row
  !   REAL (pr), DIMENSION (nwlt,dim)             :: v, mom_prev
  !   REAL (pr), DIMENSION (nwlt,Nspec)           :: rho_spc
  !   REAL (pr), DIMENSION (nwlt)                 :: E_tot, tempArr
  !   INTEGER                                     :: i, l
  !   Mat_size=0
  !   rho_mix = u_prev(:,n_den)
  !   mom_prev   = u_prev(:,n_mom(1:dim))
  !   v = u_prev(:,n_mom(1:dim))/u_prev(:,n_den)
  !   E_tot = u_prev(:,n_eng)
  !   rho_spc = u_prev(:,n_spc(1:Nspecm))
  !   IF (ISPRESENT(D_V)) THEN
  !     row(:,n_den) = -mom_prev/rho_mix**2
  !     DO i=1,dim
  !       row(:,n_mom(i)) = 1.0_pr/rho_mix
  !     END DO
  !     row(:,n_eng) = 0.0_pr
  !     DO l=1,Nspecm
  !       row(:,n_spc(i)) = 0.0_pr
  !     END DO
  !   END IF
  !
  !   IF (ISPRESENT(D_YALL)) THEN
  !     row(:,n_den) = -rho_spc/rho_mix**2
  !     DO i=1,dim
  !       row(:,n_mom(i)) = 0.0_pr
  !     END DO
  !     row(:,n_eng) = 0.0_pr
  !     DO l=1,Nspecm
  !       row(:,n_spc(i)) = 1.0_pr/rho_mix
  !     END DO
  !   END IF
  !
  !   ! IF (ISPRESENT(D_TEMP)) THEN
  !   !   tempArr = (E_tot - 0.5_pr*rho_mix*SUM(v, DIM=2))/(rho_mix*Cv_mix_prev)**2
  !   !   row(:,n_den) =
  !   !   DO i=1,dim
  !   !     row(:,n_mom(i)) =
  !   !   END DO
  !   !   row(:,n_eng) =
  !   !   DO l=1,Nspecm
  !   !     row(:,n_spc(i)) =
  !   !   END DO
  !   ! END IF
  !
  ! END FUNCTION

END MODULE equations_compressible_thrm_func
