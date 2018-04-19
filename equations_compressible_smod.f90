SUBMODULE (equations_compressible) equations_compressible_smod
  ! Helper function to calculate the pressure from integrated variables
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
USE user_case!, ONLY : user_pressure,user_pressure_drhs
CONTAINS
  MODULE FUNCTION calc_pressure(props, ulocal, nlocal, ne_local )
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION(nlocal) :: calc_pressure
    REAL (pr), DIMENSION (nlocal,2) :: props !cp,R,nothing
    LOGICAL:: use_default
    use_default=.TRUE.
    calc_pressure(:) =user_pressure(use_default,props, ulocal, nlocal, ne_local)

    IF(use_default) THEN
      calc_pressure(:) = ( ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))*ulocal(:,n_mom(1):n_mom(dim)),DIM=2)/ulocal(:,n_den)) &! Internal Energy
          /(props(:,1)/props(:,2)-1.0_pr) / Eu  !pressure
    END IF
    !print *, calc_pressure
  END FUNCTION calc_pressure

  MODULE FUNCTION calc_pressure_drhs(props, props_prev,ulocal,ulocal_prev,nlocal,ne_local )
    INTEGER, INTENT(IN) :: nlocal,ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)::ulocal,ulocal_prev
    REAL (pr), DIMENSION(nlocal) :: calc_pressure_drhs
    REAL (pr), DIMENSION (nlocal,2) :: props,props_prev
    LOGICAL:: use_default
    use_default=.TRUE.
    calc_pressure_drhs(:) =user_pressure_drhs(use_default,props, props_prev,ulocal,ulocal_prev,nlocal,ne_local )

    IF(use_default) THEN
      calc_pressure_drhs(:) = ( (ulocal_prev(:,n_eng)-0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den)) * (props_prev(:,1)*props(:,2)-props(:,1)*props_prev(:,2)) /  &
           (props_prev(:,1)-props_prev(:,2))**2 +(ulocal(:,n_eng)+0.5_pr*SUM(ulocal_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal_prev(:,n_den)**2*ulocal(:,n_den)-SUM(ulocal_prev(:,n_mom(1):n_mom(dim))*ulocal(:,n_mom(1):n_mom(dim)),DIM=2)/ &
            ulocal_prev(:,n_den)) /  (props_prev(:,1)/props_prev(:,2)-1.0_pr) ) / Eu!pressure
    END IF
    !print *, 'calc_pressure_drhs',calc_pressure_drhs
  END FUNCTION calc_pressure_drhs

  MODULE FUNCTION calc_sound(ulocal, nlocal, ne_local,PROPS )
    IMPLICIT NONE
    INTEGER, INTENT(IN)                    :: nlocal, ne_local
    INTEGER                                :: l
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION(nlocal) :: calc_sound,gam
    REAL (pr), DIMENSION (nlocal,2) ,OPTIONAL,INTENT(IN):: PROPS !cp,R,nothing
    REAL (pr), DIMENSION (nlocal,2) :: props_t !cp,R,nothing
    LOGICAL:: use_default
    use_default=.TRUE.
    calc_sound(:) =user_sound_speed(ulocal, ne_local,nlocal,use_default)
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
      calc_sound(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(ulocal(:,n_eng)-0.5_pr*SUM(ulocal(:,n_mom(1):n_mom(dim))**2,DIM=2)/ulocal(:,n_den))/ulocal(:,n_den))! spd of snd = sqrt(gamma p/rho), Eu cancels
    ELSE

    END IF
    !print *,'calc_sound', calc_sound
  END FUNCTION calc_sound

END SUBMODULE equations_compressible_smod
