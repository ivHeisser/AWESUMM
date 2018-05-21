SUBMODULE (equations_compressible) equations_compressible_smod
  ! Helper function to calculate the pressure from integrated variables
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
  USE user_case!, ONLY : user_pressure,user_pressure_drhs
CONTAINS
  MODULE FUNCTION calc_pressure (props, VelT, AllY, ulocal, nlocal, ne_local ) RESULT(pressure)
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr)  :: pressure (nlocal)
    REAL (pr), DIMENSION (nlocal) :: props !cp,R,nothing
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelT
    REAL (pr), DIMENSION (nlocal,Nspec) :: AllY
    LOGICAL:: use_default
    use_default=.TRUE.
    pressure = 1.0_pr
    pressure(:) = user_pressure(use_default,props, ulocal, nlocal, ne_local)

    IF(use_default) THEN
      pressure(:) = NEWTON(pressure_prev,FPressure_Linear_Liquid,dFPressure_Linear_Liquid, props, ulocal, VelT, AllY, nlocal, ne_local, tol_EOS)
      ! calc_pressure(:) = IterativeMethod(calc_pressure,FPressure_Linear_Liquid_For_Iterative, props, ulocal, VelT, AllY, nlocal, ne_local, tol_EOS)
    END IF
    ! print *, 'res_pressure',calc_pressure
    ! print *, 'end res_pressure'
  END FUNCTION

  MODULE FUNCTION calc_pressure_drhs (props, props_prev, VelT, VelT_prev, AllY, AllY_prev, ulocal, ulocal_prev, nlocal, ne_local) RESULT(pressure_p)
    INTEGER, INTENT(IN) :: nlocal,ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)::ulocal,ulocal_prev
    REAL (pr), DIMENSION(nlocal) :: pressure_p
    REAL (pr), DIMENSION (nlocal) :: props,props_prev
    REAL (pr), DIMENSION (nlocal,dim+1) :: VelT, VelT_prev
    REAL (pr), DIMENSION (nlocal,Nspec) :: AllY, AllY_prev
    LOGICAL:: use_default
    use_default=.TRUE.
    pressure_p(:) = user_pressure_drhs(use_default,props, props_prev,ulocal,ulocal_prev,nlocal,ne_local )

    IF(use_default) THEN
      pressure_p(:) = 0.0_pr
    END IF
  END FUNCTION

  MODULE FUNCTION calc_sound (ulocal, PROPS) RESULT(sound)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt) :: sound,gam
    REAL (pr), DIMENSION (nwlt,ne),         INTENT(IN):: ulocal
    REAL (pr), DIMENSION (nwlt,2) ,OPTIONAL,INTENT(IN):: PROPS !cp,cv
    REAL (pr), DIMENSION (nwlt,2) :: props_t !cp,cv
    INTEGER                       :: l
    LOGICAL:: use_default
    use_default=.TRUE.
    sound(:) = 1.0_pr
    sound(:) =user_sound_speed(ulocal, nwlt, ne, use_default)
    IF(use_default) THEN
      ! Calculating speed of sound
      ! ERIC: Scott R's formulation.  Why can't we calc this directly from gamma input array (would simplify the number of intermediate calcs)?
      IF (PRESENT(PROPS).EQ..FALSE.) THEN
        props_t(:,1) = cp_in(Nspec)
        props_t(:,2) = R_in(Nspec)
        IF (Nspec>1) props_t(:,1)  = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*cp_in(Nspec) !cp_Nspec
        IF (Nspec>1) props_t(:,2)  = (1.0_pr-SUM(ulocal(:,n_spc(1):n_spc(Nspecm)),DIM=2)/ulocal(:,n_den))*R_in(Nspec) !R_Nspec
        DO l=1,Nspecm
           props_t(:,1) = props_t(:,1) + ulocal(:,n_spc(l))/ulocal(:,n_den)*cp_in(l) !cp
           props_t(:,2) = props_t(:,2)+ ulocal(:,n_spc(l))/ulocal(:,n_den)*R_in(l) !R
        END DO
        gam(:) = props_t(:,1)/(props_t(:,1)-props_t(:,2))
      ELSE
        gam(:) = PROPS(:,1)/(PROPS(:,1)-PROPS(:,2))
      END IF
      sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ulocal(:,n_den))! spd of snd = sqrt(gamma p/rho), Eu cancels
    ELSE

    END IF
    !print *,'calc_sound', calc_sound
  END FUNCTION


END SUBMODULE equations_compressible_smod
