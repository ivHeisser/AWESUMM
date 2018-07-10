SUBMODULE (equations_compressible) equations_compressible_smod
  ! Helper function to calculate the pressure from integrated variables
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
  USE user_case!, ONLY : user_pressure,user_pressure_drhs
CONTAINS
  MODULE FUNCTION calc_pressure (props, VelT, YAll, ulocal, nlocal, ne_local ) RESULT(pressure)
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION (nlocal) :: props, b, c !cp,R,nothing
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelT
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
    REAL (pr)  :: pressure (nlocal)
    INTEGER    :: iliq = 0, i
    LOGICAL:: use_default
    use_default=.TRUE.

    pressure(:) = user_pressure(use_default,props, VelT, YAll, ulocal, nlocal, ne_local, Nspec )
    ! CALL PRINT_MINMAX_ARRAY(props,'p:xi')
    ! CALL PRINT_MINMAX_ARRAY(props,'p:YAll')
    ! CALL PRINT_MINMAX_ARRAY(pressure_prev,'before-pressure_prev')
    IF(use_default) THEN
      IF (case_component.EQ.3) THEN !only gas
        pressure(:) = ulocal(:,n_den)*props*VelT(:,dim+1)/Eu
      ! ELSEIF(Nliq.EQ.1) THEN
      !   ! pressure(:) = 1.0_pr
      !   iliq=Ngas+1
      !   b = ( Z_rho(iliq) -Z_T(iliq)*VelT(:,dim+1) - ulocal(:,n_den)*(YAll(:,iliq) + Z_P(iliq)*VelT(:,dim+1)*props/Eu))/Z_P(iliq)
      !   c = (Z_T(iliq)*VelT(:,dim+1)-Z_rho(iliq))*VelT(:,dim+1)*props*ulocal(:,n_den)/(Z_P(iliq)*Eu)
      !   pressure(:) = (-b+SQRT(b**2-4.0_pr*c))/2.0_pr
      ELSE
        ! pressure(:) = 1.0_pr
        ! pressure(:) = NEWTON(pressure_prev,FPressure_Linear_Liquid,dFPressure_Linear_Liquid, props, ulocal, VelT, YAll, nlocal, ne_local)
        pressure(:) = NEWTON_ARR(pressure_prev,FPressure_Linear_Liquid_Arr,dFPressure_Linear_Liquid_Arr, props, ulocal, VelT, YAll, nlocal, ne_local)
        ! pressure(:) = IterativeMethod(pressure,FPressure_Linear_Liquid_For_Iterative, props, ulocal, VelT, YAll, nlocal, ne_local, tol_EOS)
      END IF
    END IF
    pressure_prev = pressure
    ! CALL PRINT_MINMAX_ARRAY(pressure,'pressure')
    ! print *, 'res_pressure',pressure
    ! print *, 'end res_pressure'
  END FUNCTION

  MODULE FUNCTION calc_pressure_drhs (props, props_prev, VelT, VelT_prev, YAll, YAll_prev, ulocal, ulocal_prev, nlocal, ne_local, flag) RESULT(pressure_p)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN)::ulocal,ulocal_prev
    REAL (pr), DIMENSION (nlocal) :: pressure_p
    REAL (pr), DIMENSION (nlocal) :: props,props_prev
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelT, VelT_prev
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll, YAll_prev
    REAL (pr), DIMENSION (nlocal,Nliq ) :: rho_liq
    REAL (pr), DIMENSION (nlocal)       :: Numerator, Denominator
    INTEGER                             :: flag ! 0 - full derivative, 1 - rho*v_i, 2 - rho*e
    INTEGER                             :: l
    LOGICAL:: use_default
    use_default=.TRUE.
    pressure_p(:) = user_pressure_drhs(use_default, props, props_prev, VelT, VelT_prev, YAll, YAll_prev, ulocal, ulocal_prev, nlocal, ne_local, Nspec)
    ! print*,"props",props, "props_prev",props_prev,"VelT", VelT,"VelT_prev", VelT_prev,"YAll", YAll, "YAll_prev",YAll_prev, "ulocalden",ulocal(:,n_den), "ulocal_prev",ulocal_prev(:,n_den),'nlocal', nlocal,'ne_local', ne_local
    IF(use_default) THEN
      IF (flag.EQ.0) THEN
        IF (case_component.EQ.3) THEN !only gas
          pressure_p = (ulocal(:,n_den)*props_prev*VelT_prev(:,dim+1) + ulocal_prev(:,n_den)*props*VelT_prev(:,dim+1) + ulocal_prev(:,n_den)*props_prev*VelT(:,dim+1))/Eu
        ELSE
          DO l=Ngas+1, Nspec
            rho_liq(:,l-Ngas) = Density_liquid_for_particular_spc(pressure_prev, VelT_prev(:,dim+1), l, ne_local, nlocal)
          END DO
          Numerator = SUM(YAll(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)),DIM=2) &
            + MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2), Z_T(Ngas+1:Nspec)) *VelT(:,dim+1) &
            + (VelT(:,dim+1)*props_prev(:)+VelT_prev(:,dim+1)*props(:))/(Eu*pressure_prev(:)) &
            + ulocal(:,n_den)/ulocal_prev(:,n_den)**2
          Denominator = VelT_prev(:,dim+1)*props_prev/pressure_prev**2/Eu &
            +MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2), Z_p(Ngas+1:Nspec))
          pressure_p = Numerator/Denominator
          ! DO l=1,nlocal
          !   PRINT*, 'drhs', SUM(YAll(l,Ngas+1:Nspec)/(rho_liq(l,1:Nliq)),DIM=1), &
          !      SUM(YAll_prev(l,Ngas+1:Nspec)/(rho_liq(l,1:Nliq)**2)*Z_T(Ngas+1:Nspec)) *VelT(l,dim+1), &
          !      (VelT(l,dim+1)*props_prev(l)+VelT_prev(l,dim+1)*props(l))/(Eu*pressure_prev(l)), &
          !      ulocal(l,n_den)/ulocal_prev(l,n_den)**2
          ! END DO
          ! CALL PRINT_MINMAX_ARRAY(SUM(YAll(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)),DIM=2) ,'dY')
          ! CALL PRINT_MINMAX_ARRAY(MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2), Z_T(Ngas+1:Nspec)) *VelT(:,dim+1) ,'dT')
          ! CALL PRINT_MINMAX_ARRAY((VelT(:,dim+1)*props_prev(:))/(Eu*pressure_prev(:)) ,'dT')
          ! CALL PRINT_MINMAX_ARRAY((VelT_prev(:,dim+1)*props(:))/(Eu*pressure_prev(:)) ,'dxi')
          ! CALL PRINT_MINMAX_ARRAY( ulocal(:,n_den)/ulocal_prev(:,n_den)**2,'drho')
          ! CALL PRINT_MINMAX_ARRAY( Denominator ,'Denominator')
          ! CALL PRINT_MINMAX_ARRAY( pressure_p ,'dP')
        END IF
      ELSEIF(flag.EQ.1) THEN !Coefficient before v_i*d(rho_m v_i). props-cv, props_prev-R
        IF (case_component.EQ.3) THEN !only gas
          pressure_p = (props_prev/props)/Eu
        ELSE
          DO l=Ngas+1, Nspec
            rho_liq(:,l-Ngas) = Density_liquid_for_particular_spc(pressure_prev, VelT_prev(:,dim+1), l, ne_local, nlocal)
          END DO
          Numerator = MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2),Z_T(Ngas+1:Nspec)) &
            + props_prev(:)/pressure_prev(:)/Eu
          Denominator = VelT_prev(:,dim+1)*props_prev/pressure_prev**2/Eu &
            + MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2),Z_P(Ngas+1:Nspec))
          pressure_p = Numerator/Denominator/(ulocal_prev(:,n_den)*props) ! here props is cv
        END IF
      ELSE
        PRINT*, 'Error flag in calc_pressure_drhs'
        STOP
      END IF
    END IF
    ! CALL PRINT_MINMAX_ARRAY(pressure_p, "pressure_p")
  END FUNCTION

  MODULE FUNCTION calc_sound (ulocal, nlocal, ne_local) RESULT(sound)
    IMPLICIT NONE
    INTEGER                       :: nlocal, ne_local, l
    REAL (pr), DIMENSION (nlocal)               :: sound
    REAL (pr), DIMENSION (nlocal,ne_local),INTENT(IN) :: ulocal
    REAL (pr), DIMENSION (nlocal,2) :: props_t !cp,cv
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll, rho
    REAL (pr), DIMENSION (nlocal)       :: a, b, gam, temp
    LOGICAL:: use_default
    use_default=.TRUE.
    sound(:) = 1.0_pr
    sound(:) = user_sound_speed(ulocal, nlocal, ne_local, use_default)
    IF(use_default) THEN
      ! Calculating speed of sound
      IF (case_component.EQ.3) THEN
        CALL fraction_avg1_YAll(props_t(:,1), cv_in, YAll, ulocal)
        CALL fraction_avg1(props_t(:,2), cp_in, YAll)
        gam(:) = props_t(:,2)/props_t(:,1)
        sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ulocal(:,n_den))! spd of snd = sqrt(gamma p/rho), Eu cancels
      ELSE
        CALL fraction_avg1_YAll(props_t(:,1), cv_in, YAll, ulocal)
        CALL fraction_avg1_Ngas_only(props_t(:,2), R_in, YAll)

        temp = (ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ (ulocal(:,n_den)* props_t(:,1))
        IF (Ngas>0) rho(:,1:Ngas)       = Density_gas(pressure_prev, temp, ne, nwlt)
        IF (Nliq>0) rho(:,Ngas+1:Nspec) = Density_liquid(pressure_prev, temp, ne, nwlt)
        YAll = YAll*SPREAD(ulocal(:,n_den),DIM=2,NCOPIES=Nspec)/(rho**2) ! here YAll is not mass fraction: n_i/rho_i^2

        a = 1.0_pr + props_t(:,2)/props_t(:,1)
        a = a + (pressure_prev/(ulocal(:,n_den)*props_t(:,1)))*MATMUL(YAll(:,Ngas+1:Nspec),S_l1(Ngas+1:Nspec))
        b = ulocal(:,n_den)*MATMUL(YAll(:,1:Nspec),Ma_in(1:Nspec)**2)
        sound(:) = SQRT(a/b)
      END IF

    END IF
    !print *,'calc_sound', calc_sound

  END FUNCTION

  ! Helper function to calculate the temperature from integrated variables
  MODULE FUNCTION calc_temperature( ulocal, YAll, cv_field, nlocal, ne_local ) RESULT(temp)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION(nlocal),           INTENT (INOUT) :: cv_field
    REAL (pr), DIMENSION(nlocal)                           :: temp


    CALL fraction_avg1_YAll( cv_field, cv_in, YAll, ulocal ) !YAll, cv_field are calculated in func
    ! temp(:) = 1.0_pr
    temp(:) = ( ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))&
    /(cv_field*ulocal(:,n_den))

  END FUNCTION calc_temperature

  MODULE FUNCTION calc_temperature_drhs( u_p, u_prev, YAll, YAll_prev, cv_field, cv_field_prev, nlocal, ne_local ) RESULT(temp)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: l
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: u_p, u_prev
    REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (IN)    :: YAll_prev
    REAL (pr), DIMENSION(nlocal),           INTENT (IN)    :: cv_field_prev
    REAL (pr), DIMENSION (nlocal,Nspec),    INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION(nlocal),           INTENT (INOUT) :: cv_field
    REAL (pr), DIMENSION(nlocal)                           :: temp

    DO l=1,Nspecm
       YAll     (:,l) = u_p(:,n_spc(l))/u_prev(:,n_den) - u_prev(:,n_spc(l))*u_p(:,n_den)/u_prev(:,n_den)**2
    END DO

    IF (Nspec>1) THEN
      YAll(:,Nspec)      =       -SUM(YAll(:,1:Nspecm),DIM=2)  !Y'_Nspec
    ELSE
      YAll(:,Nspec) = 0.0_pr
    END IF

    CALL fraction_avg1(cv_field, cv_in, YAll)
    ! temp(:) = 0.0_pr
    temp(:) =  (u_p(:,n_eng)+0.5_pr*(SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2)*u_p(:,n_den)-SUM(u_p(:,n_mom(1):n_mom(dim))*u_prev(:,n_mom(1):n_mom(dim)),DIM=2)/u_prev(:,n_den)) &
              / (u_prev(:,n_den)* cv_field_prev(:)) & !Temperature' =(E_tot'-0.5rho' v^2-rhovv')/(rho cv_m)-(E_tot-0.5rho v^2)(rho'cv+rho cv')/(rho cv)^2
                -(u_prev(:,n_eng)-0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den))*(u_p(:,n_den)* cv_field_prev(:)+u_prev(:,n_den)* cv_field(:))/ (u_prev(:,n_den)* cv_field_prev(:))**2

  END FUNCTION calc_temperature_drhs

END SUBMODULE equations_compressible_smod
