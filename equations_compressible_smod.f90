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
    REAL (pr)  :: pressure (nlocal)
    REAL (pr), DIMENSION (nlocal) :: props !cp,R,nothing
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelT
    REAL (pr), DIMENSION (nlocal,Nspec) :: YAll
    LOGICAL:: use_default
    use_default=.TRUE.
    pressure = 1.0_pr
    pressure(:) = user_pressure(use_default,props, VelT, YAll, ulocal, nlocal, ne_local )

    IF(use_default) THEN
      ! IF (case_component.EQ.3) THEN !only gas
      !   pressure(:) = ulocal(:,n_den)*props*VelT(:,dim+1)*F_heat/dens_ratio_l
      ! ELSE
        ! pressure(:) = NEWTON(pressure_prev,FPressure_Linear_Liquid,dFPressure_Linear_Liquid, props, ulocal, VelT, YAll, nlocal, ne_local)
        pressure(:) = NEWTON_ARR(pressure_prev,FPressure_Linear_Liquid_Arr,dFPressure_Linear_Liquid_Arr, props, ulocal, VelT, YAll, nlocal, ne_local)
        ! pressure(:) = IterativeMethod(calc_pressure,FPressure_Linear_Liquid_For_Iterative, props, ulocal, VelT, YAll, nlocal, ne_local, tol_EOS)
    ! END IF
    END IF
    pressure_prev = pressure
    ! print *, 'res_pressure',calc_pressure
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
    pressure_p(:) = user_pressure_drhs(use_default, props, props_prev, VelT, VelT_prev, YAll, YAll_prev, ulocal, ulocal_prev, nlocal, ne_local)
    ! print*,"props",props, "props_prev",props_prev,"VelT", VelT,"VelT_prev", VelT_prev,"YAll", YAll, "YAll_prev",YAll_prev, "ulocalden",ulocal(:,n_den), "ulocal_prev",ulocal_prev(:,n_den),'nlocal', nlocal,'ne_local', ne_local
    IF(use_default) THEN
      IF (flag.EQ.0) THEN
        IF (case_component.EQ.3) THEN !only gas
          pressure_p = (F_heat/dens_ratio_l)*(ulocal(:,n_den)*props_prev*VelT_prev(:,dim+1) + ulocal_prev(:,n_den)*props*VelT_prev(:,dim+1) + ulocal_prev(:,n_den)*props_prev*VelT(:,dim+1))
        ELSE
          DO l=Ngas+1, Nspec
            rho_liq(:,l-Ngas) = rho_in(l)+F_hydra*(1.0_pr/C_sound_in(l))**2*(pressure_prev(:)-1.0_pr) &
                          -F_alpha*rho_in(l)*alpha_v_in(l)*(VelT_prev(:,dim+1)-1)
          END DO
          Numerator = SUM(YAll(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)),DIM=2) &
            - F_alpha*MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2),alpha_v_in(Ngas+1:Nspec)*rho_in(Ngas+1:Nspec))*VelT(:,dim+1) &
            + F_heat*(VelT(:,dim+1)*props_prev(:)+VelT_prev(:,dim+1)*props(:))/pressure_prev(:) &
            + dens_ratio_l*ulocal(:,n_den)/ulocal_prev(:,n_den)**2
          Denominator = F_heat*VelT_prev(:,dim+1)*props_prev/pressure_prev**2 &
            - F_hydra*MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2),1.0_pr/C_sound_in(Ngas+1:Nspec)**2)
          pressure_p = Numerator/Denominator
        END IF
      ELSEIF(flag.EQ.1) THEN !Coefficient before v_i*d(rho_m v_i). props-cv, props_prev-R
        IF (case_component.EQ.3) THEN !only gas
          pressure_p = (F_heat/dens_ratio_l)*(props_prev/props)
        ELSE
          DO l=Ngas+1, Nspec
            rho_liq(:,l-Ngas) = rho_in(l)+F_hydra*(1.0_pr/C_sound_in(l))**2*(pressure_prev(:)-1.0_pr) &
                          -F_alpha*rho_in(l)*alpha_v_in(l)*(VelT_prev(:,dim+1)-1)
          END DO
          Numerator = - F_alpha*MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2),alpha_v_in(Ngas+1:Nspec)*rho_in(Ngas+1:Nspec)) &
            + F_heat*props_prev(:)/pressure_prev(:)
          Denominator = F_heat*VelT_prev(:,dim+1)*props_prev/pressure_prev**2 &
            - F_hydra*MATMUL(YAll_prev(:,Ngas+1:Nspec)/(rho_liq(:,1:Nliq)**2),1.0_pr/C_sound_in(Ngas+1:Nspec)**2)
          pressure_p = Numerator/Denominator/(ulocal_prev(:,n_den)*props)
        END IF
      ELSE
        PRINT*, 'Error flag in calc_pressure_drhs'
        STOP
      END IF
    END IF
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
    sound(:) =user_sound_speed(ulocal, nlocal, ne_local, use_default)
    IF(use_default) THEN
      ! Calculating speed of sound
      IF (case_component.EQ.3) THEN
        CALL fraction_avg1_YAll(props_t(:,1), cv_in, YAll, ulocal)
        CALL fraction_avg1(props_t(:,2), cp_in, YAll)
        gam(:) = props_t(:,2)/props_t(:,1)
        sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ulocal(:,n_den))! spd of snd = sqrt(gamma p/rho), Eu cancels
      ELSE
        CALL fraction_avg1_YAll(props_t(:,1), cv_in, YAll, ulocal)
        temp = (ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ (ulocal(:,n_den)* props_t(:,1))
        IF (Ngas>0) rho(:,1:Ngas) = Density_gas(pressure_prev, temp, ne, nwlt)
        IF (Nliq>0) rho(:,Ngas+1:Nspec) = Density_liquid(pressure_prev, temp, ne, nwlt)
        YAll = YAll*SPREAD(ulocal(:,n_den),DIM=2,NCOPIES=Nspec)/(rho**2) ! here YAll is not mass fraction: n_i/rho_i^2
        a = 0.0_pr
        b = 0.0_pr
        DO l=1,Ngas
          a = a + YAll(:,l)/R_in(l)
        END DO
        b = S_g2*a/temp
        a = S_g1*a*(pressure_prev/temp)**2
        DO l=Ngas+1,Nspec
          a = a + S_l1*YAll(:,l)*alpha_v_in(l)*rho_in(l)
          b = b + S_l2*YAll(:,l)/C_sound_in(l)**2
        END DO
        a = a + props_t(:,1)*ulocal(:,n_den)
        b = b*props_t(:,1)*ulocal(:,n_den)**2
        sound(:) = SQRT(a/b)
      END IF

    END IF
    !print *,'calc_sound', calc_sound

  END FUNCTION

END SUBMODULE equations_compressible_smod
