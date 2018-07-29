SUBMODULE (equations_compressible) equations_compressible_smod
  ! Helper function to calculate the pressure from integrated variables
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
  USE user_case, ONLY: user_sound_speed
CONTAINS
  MODULE SUBROUTINE calc_pressure (pressure, ulocal, CALC_YALL)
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
    ! CALL PRINT_MINMAX_ARRAY        (R_gas_prev, 'R_gas_p in calc_pressure')
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_p in calc_pressure', Nspec)
    ! CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev in calc_pressure')
    ! CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev in calc_pressure')
    IF (case_component.EQ.3) THEN !only gas
      pressure(:) = rho_mix*R_gas_prev*Temp_prev/Eu
    ELSEIF(Nliq.EQ.1) THEN
      b(:) = (Z_rho(iliq) -Z_T(iliq)*Temp_prev - rho_mix*(YAll_prev(:,iliq) + Z_P(iliq)*Temp_prev*R_gas_prev/Eu))/Z_P(iliq)
      c(:) = (Z_T(iliq)*Temp_prev-Z_rho(iliq))*Temp_prev*R_gas_prev*rho_mix/(Z_P(iliq)*Eu)
      pressure(:) = (-b+SQRT(b**2-4.0_pr*c))/2.0_pr
    ELSE
      pressure(:) = NEWTON(FPressure_Linear_Liquid, pressure_prev)
      ! pressure(:) = IterativeMethod(pressure,FPressure_Linear_Liquid_For_Iterative, R_gas_prev, ulocal, VelT, YAll, nlocal, ne_local, tol_EOS)
    END IF

    pressure_prev = pressure
  END SUBROUTINE

  MODULE SUBROUTINE calc_pressure_drhs (prs_p, ulocal_prev, ulocal_p, CALC_YALL_PREV, CALC_YALL_P, CALC_DIAG)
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
    ! CALL PRINT_MINMAX_ARRAY        (R_gas_prev, 'R_gas_prev in p_drhs')
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_prev, 'YAll_prev in p_drhs', Nspec)
    IF (NOTPRESENT(CALC_DIAG)) THEN
      IF (ISPRESENT(CALC_YALL_P)) THEN
        CALL fraction_avg1 (R_gas_p, R_in, YAll_p, U_LOCAL=ulocal_p, N_GAS_ONLY_FLAG =.TRUE.)
      ELSE
        CALL fraction_avg1 (R_gas_p, R_in, YAll_p, N_GAS_ONLY_FLAG =.TRUE.)
      END IF
      ! CALL PRINT_MINMAX_ARRAY        (R_gas_p, 'R_gas_p in p_drhs')
      ! CALL PRINT_MINMAX_ARRAY_2D_ANY (YAll_p, 'YAll_p in p_drhs', Nspec)
      ! CALL PRINT_MINMAX_ARRAY        (Temp_prev, 'Temp_prev in p_drhs')
      ! CALL PRINT_MINMAX_ARRAY        (pressure_prev, 'pressure_prev in p_drhs')
      IF (case_component.EQ.3) THEN !only gas
        prs_p(:) = (rho_m_p*R_gas_prev*Temp_prev + rho_mix*R_gas_p*Temp_prev + rho_mix*R_gas_prev*Temp_p)/Eu
      ELSE
        rho_prev(:,Ngas+1:Nspec) = Density_liquid(pressure_prev, Temp_prev)
        Numerator = SUM(YAll_p(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)),DIM=2) &
          + MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)**2), Z_T(Ngas+1:Nspec))*Temp_p &
          + (Temp_p*R_gas_prev+Temp_prev*R_gas_p)/(Eu*pressure_prev) &
          + rho_m_p/rho_mix**2
        Denominator = Temp_prev*R_gas_prev/pressure_prev**2/Eu &
          +MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,1:Nliq)**2), Z_p(Ngas+1:Nspec))
        prs_p(:) = Numerator/Denominator
        pressure_p = prs_p
      END IF
    ELSE !Diag value
      IF (case_component.EQ.3) THEN !only gas
        prs_p = (R_gas_prev/Cv_mix_prev)/Eu
      ELSE
        rho_prev(:,Ngas+1:Nspec) = Density_liquid(pressure_prev, Temp_prev)
        Numerator(:) = MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)**2),Z_T(Ngas+1:Nspec)) &
          + R_gas_prev(:)/pressure_prev(:)/Eu
        Denominator(:) = Temp_prev*R_gas_prev/pressure_prev**2/Eu &
          + MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_prev(:,Ngas+1:Nspec)**2),Z_P(Ngas+1:Nspec))
        prs_p(:) = Numerator/Denominator/(rho_mix*Cv_mix_prev)
      END IF
    END IF
  END SUBROUTINE

  MODULE FUNCTION calc_sound (ulocal, nlocal, ne_local) RESULT(sound)
    IMPLICIT NONE
    INTEGER,                               INTENT(IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local),INTENT(IN) :: ulocal
    REAL (pr), DIMENSION (nlocal)       :: sound, Temp_prev
    REAL (pr), DIMENSION (nlocal)       :: a, b, gam
    REAL (pr), DIMENSION (nlocal,2)     :: props_t
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll_tmp
    LOGICAL :: use_default
    use_default= .TRUE.
    Temp_prev = ulocal (:,n_temp)
    sound(:)  = user_sound_speed(ulocal, nlocal, ne_local, use_default)
    IF(use_default) THEN      ! Calculating speed of sound
      IF (case_component.EQ.3) THEN

        CALL fraction_avg2(props_t, cv_in, cp_in, YAll_prev, U_LOCAL=ulocal)
        gam(:)   = props_t(:,2)/props_t(:,1)
        sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*props_t(:,1)*Temp_prev)! spd of snd = sqrt(gamma p/rho)
      ELSE
        CALL fraction_avg1(props_t(:,1), cv_in, YAll_prev, U_LOCAL=ulocal) !props_t(:,1) and YAll_prev are calculated
        CALL fraction_avg1(props_t(:,2), R_in,  YAll_prev, N_GAS_ONLY_FLAG=.TRUE.)
        ! CALL calc_temperature(Temp_prev, ulocal, CALC_CV_PREV=.FALSE., CALC_YALL_PREV=.FALSE.)
        rho_prev(:,:) = Density(pressure_prev, Temp_prev)
        YAll_tmp = YAll_prev*SPREAD(ulocal(:,n_den),DIM=2,NCOPIES=Nspec)/(rho_prev**2) ! here YAll_tmp is not mass fraction: n_i/rho_i^2

        a = 1.0_pr + props_t(:,2)/props_t(:,1)
        a = a + (pressure_prev/(ulocal(:,n_den)*props_t(:,1)))*MATMUL(YAll_tmp(:,Ngas+1:Nspec),S_l1(Ngas+1:Nspec))
        b = ulocal(:,n_den)*MATMUL(YAll_tmp(:,1:Nspec),Ma_in(1:Nspec)**2)
        sound(:) = SQRT(a/b)
      END IF
    END IF
  END FUNCTION


  ! Helper function to calculate the temperature from integrated variables
  MODULE SUBROUTINE calc_temperature(Temp, ulocal_prev, CALC_CV_PREV, CALC_YALL_PREV, is_D, ULOCAL_P, CALC_CV_P, CALC_YALL_P)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt),     INTENT (INOUT) :: Temp
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN)    :: ulocal_prev
    LOGICAL,   OPTIONAL,             INTENT (IN)    :: CALC_CV_PREV, CALC_YALL_PREV ! allow calculate cv and YAll
    LOGICAL,   OPTIONAL,             INTENT (IN)    :: is_D, CALC_CV_P, CALC_YALL_P
    REAL (pr), DIMENSION (nwlt, ne), INTENT (IN), OPTIONAL :: ULOCAL_P

    IF (ISPRESENT(CALC_YALL_PREV))   THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev, U_LOCAL  =ulocal_prev)
    ELSEIF (ISPRESENT(CALC_CV_PREV)) THEN
      CALL fraction_avg1 (Cv_mix_prev, cv_in, YAll_prev)
    END IF
    IF (ISPRESENT(CALC_YALL_P))   THEN
      CALL fraction_avg1 (Cv_mix_p, cv_in, YAll_p, U_LOCAL=ulocal_prev, U_LOCAL_P=ULOCAL_P)
    ELSEIF (ISPRESENT(CALC_CV_P)) THEN
      CALL fraction_avg1 (Cv_mix_p, cv_in, YAll_p, U_LOCAL_P=ULOCAL_P)
    END IF
    ! CALL PRINT_MINMAX_ARRAY (Cv_mix_prev, 'Cv_mix_prev in calc_temperature')
    ! CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_prev, 'YAll_prev in calc_temperature', Nspec)

    IF (NOTPRESENT(is_D)) THEN
      Temp(:) = ( ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den))&
      /(Cv_mix_prev*ulocal_prev(:,n_den))
    ELSE
      ! CALL PRINT_MINMAX_ARRAY (Cv_mix_p, 'Cv_mix_p in calc_temperature')
      ! CALL PRINT_MINMAX_ARRAY_2D_ANY(YAll_p, 'YAll_p in calc_temperature', Nspec)
      Temp(:) = (ULOCAL_P(:,n_eng)+0.5_pr*(SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den)**2)*ULOCAL_P(:,n_den)-SUM(ULOCAL_P(:,n_mom(1):n_mom(dim))*ulocal_prev(:,n_mom(1):n_mom(dim)),DIM=2)/ulocal_prev(:,n_den)) &
                / (ulocal_prev(:,n_den)* Cv_mix_prev(:)) & !Temperature' =(E_tot'-0.5rho' v^2-rhovv')/(rho cv_m)-(E_tot-0.5rho v^2)(rho'cv+rho cv')/(rho cv)^2
                  -(ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den))*(ULOCAL_P(:,n_den)*Cv_mix_prev(:)+ulocal_prev(:,n_den)*Cv_mix_p(:))/ (ulocal_prev(:,n_den)* Cv_mix_prev(:))**2
    END IF
  END SUBROUTINE calc_temperature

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

END SUBMODULE equations_compressible_smod
