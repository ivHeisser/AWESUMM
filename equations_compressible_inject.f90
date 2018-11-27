MODULE equations_compressible_inject
  ! This submodule is devoted to taking into consideration source terms in Navier-Stokes equations
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
  USE error_handling
  USE input_file_reader
  USE equations_compressible_vars
  USE equations_compressible_thrm_func
  USE equations_compressible_utils
  REAL (pr) :: tau_inject, Time_inject, adaptInjectSourceScale=1.0_pr
  INTEGER   :: adaptInjectSource=0
  INTEGER, ALLOCATABLE :: n_fi(:)
  PUBLIC :: &
    inject_read_input,&
    generation_ic_rhs, &
    ! generation_ic_Drhs,&
    ! generation_ic_Drhs_diag,&
    volume_fraction_amplitude
CONTAINS
  SUBROUTINE inject_read_input()
    IMPLICIT NONE

    CALL input_logical ('inject_source_term',inject_source_term,'default', 'inject_source_term: injection terms are added ')
    IF (inject_source_term.EQ..TRUE.) THEN
      CALL input_real    ('tau_inject',tau_inject,'stop',       '   tau_inject: characteristic injection time')
      CALL input_real    ('Time_inject',Time_inject,'stop',       '   Time_inject: Duration of injection time')
      CALL input_integer ('adaptInjectSource',adaptInjectSource,'stop', 'adaptInjectSource: adaptation on source term')
      CALL input_real('adaptInjectSourceScale',adaptInjectSourceScale,'stop', 'adaptInjectSourceScale: Scale for adaptation on source term')
      IF (time_integration_method .NE. TIME_INT_RK) CALL error('choose Runge-Kutta time integration to use Injection module')
    END IF


  END SUBROUTINE inject_read_input

  SUBROUTINE  inject_setup_pde ()
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: l
    CHARACTER(LEN=8) :: specnum
    CHARACTER (LEN=u_variable_name_len) :: specname
    LOGICAL, DIMENSION(2), PARAMETER :: &
    ff = (/.FALSE.,.FALSE./), ft = (/.FALSE.,.TRUE./), tf = (/.TRUE.,.FALSE./), tt = (/.TRUE.,.TRUE./)
    IF (par_rank.EQ.0) THEN
      PRINT * ,''
      PRINT *, '******************* Setting up source terms *********'
      PRINT * ,'            USING INJECTION MODULE                   '
      PRINT *, '*****************************************************'
    END IF

    IF (Nspec>1) THEN
      DO l=1,Nspecm
          WRITE (specnum,'(I8)') l
          WRITE (specname, u_variable_names_fmt) TRIM('fi_inj_'//ADJUSTL(TRIM(specnum)))//'  '
          CALL register_var( specname,  integrated=.FALSE.,  adapt=(/adaptInjectSource.GT.0,.FALSE./),   interpolate=tf, &
              exact=ff,   saved=.FALSE., req_restart=.FALSE.)
      END DO
    END IF
  END SUBROUTINE  inject_setup_pde
  SUBROUTINE inject_finalize_setup_pde()
     INTEGER :: l
     CHARACTER(LEN=8) :: specnum
     CHARACTER (LEN=u_variable_name_len) :: specname
     IF (ALLOCATED(n_fi)) DEALLOCATE(n_fi)
     IF ( Nspecm.GT.0 ) ALLOCATE(n_fi(Nspecm))
     IF (Nspec>1) THEN
       DO l=1,Nspecm
         WRITE (specnum,'(I8)') l
         WRITE (specname, u_variable_names_fmt) TRIM('fi_inj_'//ADJUSTL(TRIM(specnum)))//'  '
         n_fi(l) = get_index(specname)
      END DO
      scaleCoeff(n_fi(:))            = adaptInjectSourceScale
    END IF
  END SUBROUTINE inject_finalize_setup_pde
  SUBROUTINE inject_additional_vars( t_local, flag )
    USE field
    USE variable_mapping
    IMPLICIT NONE
    REAL(pr), INTENT (IN) :: t_local
    INTEGER , INTENT (IN) :: flag ! 0- CALLed during adaption to IC, 1 CALLed during main integration loop
    INTEGER :: l, i, j
    IF (inject_source_term) PRINT*,'u(:,n_fi) should I recalculate in inject_additional_vars?'
  END SUBROUTINE

  SUBROUTINE generation_ic_rhs(user_rhs, ulocal, fi_inj)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_rhs
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: fi_inj
    REAL (pr), DIMENSION (nwlt,Nspec) :: rho_v, YAll_tar
    REAL (pr), DIMENSION (nwlt,Nspecm):: rho_spc, rho_spc_tar
    REAL (pr), DIMENSION (nwlt)       :: rho_m, rho_m_tar, E_tot, E_tot_tar, cv_tar
    REAL (pr), DIMENSION (nwlt, dim)  :: v
    INTEGER :: shift, denshift, engshift, i, l
    denshift = (n_den-1)*nwlt
    engshift = (n_eng-1)*nwlt

    rho_m                = ulocal(:,n_den)
    E_tot                = ulocal(:,n_eng)
    rho_spc (:,1:Nspecm) = ulocal(:,n_spc(1:Nspecm))
    v                    = ulocal(:,n_mom(1:dim))/SPREAD(ulocal(:,n_den), DIM=2,NCOPIES=dim)

    rho_v                    = Density(pressure_prev, Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE.)
    rho_spc_tar (:,1:Nspecm) = rho_v(:,1:Nspecm)*fi_inj(:,1:Nspecm)
    rho_m_tar                = SUM(rho_v*fi_inj, DIM=2)
    YAll_tar                 = rho_v*fi_inj/SPREAD(rho_m_tar(:), DIM=2, NCOPIES=Nspec)
    CALL fraction_avg1 (cv_tar, cv_in, YAll_tar)
    E_tot_tar(:)             = rho_m_tar(:)*(cv_tar*Temp_prev + 0.5_pr*SUM(v**2,DIM=2))


    user_rhs(denshift+1:denshift+nwlt) = user_rhs(denshift+1:denshift+nwlt) - (rho_m-rho_m_tar)/tau_inject
    DO i=1,dim
      shift = (n_mom(i)-1)*nwlt
      user_rhs(shift+1:shift+nwlt) = user_rhs(shift+1:shift+nwlt) - v(:,i)*(rho_m-rho_m_tar)/tau_inject
    END DO

    user_rhs(engshift+1:engshift+nwlt) = user_rhs(engshift+1:engshift+nwlt) - (E_tot-E_tot_tar)/tau_inject

    DO l=1,Nspecm
      shift = (n_spc(l)-1)*nwlt
      user_rhs(shift+1:shift+nwlt) = user_rhs(shift+1:shift+nwlt) - (rho_spc(:,l)-rho_spc_tar(:,l))/tau_inject
    END DO
  END SUBROUTINE generation_ic_rhs

  ! SUBROUTINE generation_ic_Drhs(user_Drhs, u_prev, u_p, fi_inj)
  !   IMPLICIT NONE
  !   REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_Drhs
  !   REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev, u_p
  !   REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: fi_inj
  !   REAL (pr), DIMENSION (nwlt,Nspec) :: rho_v, drho_v, YAll_tar, dYAll_tar
  !   REAL (pr), DIMENSION (nwlt,Nspecm):: drho_spc, drho_spc_tar
  !   REAL (pr), DIMENSION (nwlt)       :: rho_m_tar,  cv_tar
  !   REAL (pr), DIMENSION (nwlt)       :: drho_m, drho_m_tar, dE_tot, dE_tot_tar, dcv_tar
  !   REAL (pr), DIMENSION (nwlt, dim)  :: v, dv, dmom, dmom_tar
  !   INTEGER :: shift, denshift, engshift, i, l
  !   denshift = (n_den-1)*nwlt
  !   engshift = (n_eng-1)*nwlt
  !   rho_mix  = u_prev(:,n_den)
  !   v                     = u_prev(:,n_mom(1:dim))/SPREAD(rho_mix, DIM=2,NCOPIES=dim)
  !
  !   drho_m                = u_p(:,n_den)
  !   dmom                  = u_p(:,n_mom(1:dim))
  !   dE_tot                = u_p(:,n_eng)
  !   drho_spc (:,1:Nspecm) = u_p(:,n_spc(1:Nspecm))
  !   dv                    = dmom/SPREAD(rho_mix, DIM=2,NCOPIES=dim)- u_prev(:,n_mom(1:dim))*SPREAD(drho_m/rho_mix**2, DIM=2,NCOPIES=dim)
  !
  !   rho_v                     = Density (pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE.)
  !   rho_m_tar                 = SUM( rho_v*fi_inj, DIM=2)
  !   YAll_tar                  = rho_v*fi_inj/SPREAD(rho_m_tar(:), DIM=2, NCOPIES=Nspec)
  !   CALL fraction_avg1 (cv_tar, cv_in, YAll_tar)
  !
  !   drho_v                    = Density (pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE., is_D=1)*pressure_p + &
  !                               Density (pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE., is_D=2)*Temp_p
  !   drho_spc_tar (:,1:Nspecm) = drho_v(:,1:Nspecm)*fi_inj(:,1:Nspecm)
  !   drho_m_tar                = SUM(drho_v*fi_inj, DIM=2)
  !   dmom_tar                  = SPREAD(rho_m_tar, DIM=2, NCOPIES=dim)*dv + v*SPREAD(drho_m_tar, DIM=2, NCOPIES=dim)
  !   dYAll_tar                 = fi_inj*(drho_v/SPREAD(rho_m_tar(:), DIM=2, NCOPIES=Nspec)-rho_v*SPREAD(drho_m_tar/rho_m_tar(:)**2, DIM=2, NCOPIES=Nspec))
  !   CALL fraction_avg1 (dcv_tar, cv_in, dYAll_tar)
  !   dE_tot_tar(:)             = drho_m_tar(:)*(cv_tar*Temp_prev + 0.5_pr*SUM(v**2,DIM=2))+&
  !                               rho_m_tar(:)*(dcv_tar*Temp_prev + cv_tar*Temp_p + SUM(v*dv,DIM=2))
  !   user_Drhs(denshift+1:denshift+nwlt) = user_Drhs(denshift+1:denshift+nwlt) - (drho_m-drho_m_tar)/tau_inject
  !   DO i=1,dim
  !     shift = (n_mom(i)-1)*nwlt
  !     user_Drhs(shift+1:shift+nwlt) = user_Drhs(shift+1:shift+nwlt) - (dmom(:,i)-dmom_tar(:,i))/tau_inject
  !   END DO
  !
  !   user_Drhs(engshift+1:engshift+nwlt) = user_Drhs(engshift+1:engshift+nwlt) - (dE_tot-dE_tot_tar)/tau_inject
  !
  !   DO l=1,Nspecm
  !     shift = (n_spc(l)-1)*nwlt
  !     user_Drhs(shift+1:shift+nwlt) = user_Drhs(shift+1:shift+nwlt) - (drho_spc(:,l)-drho_spc_tar(:,l))/tau_inject
  !   END DO
  !   ! IF (par_rank.EQ.0) PRINT*,'tau_inject=',tau_inject
  !   ! CALL PRINT_MINMAX_ARRAY(drho_m,'drho_m')
  !   ! CALL PRINT_MINMAX_ARRAY(dE_tot,'dE_tot')
  !   ! CALL PRINT_MINMAX_ARRAY_2D_ANY(dmom,'dmom',dim)
  !   ! CALL PRINT_MINMAX_ARRAY_2D_ANY(drho_spc,'drho_spc',Nspec)
  !   !
  !   ! CALL PRINT_MINMAX_ARRAY(drho_m_tar,'drho_m_tar')
  !   ! CALL PRINT_MINMAX_ARRAY(dE_tot_tar,'dE_tot_tar')
  !   ! CALL PRINT_MINMAX_ARRAY_2D_ANY(dmom_tar,'dmom_tar',dim)
  !   ! CALL PRINT_MINMAX_ARRAY_2D_ANY(drho_spc_tar,'drho_spc_tar',Nspec)
  !   !
  !   ! CALL PRINT_MINMAX_ARRAY((drho_m-drho_m_tar)/tau_inject,'drho/dt')
  !   ! CALL PRINT_MINMAX_ARRAY((dmom(:,i)-dmom_tar(:,i))/tau_inject,'dmom/dt')
  !   ! CALL PRINT_MINMAX_ARRAY((dE_tot-dE_tot_tar)/tau_inject,'dE_tot/dt')
  !   ! CALL PRINT_MINMAX_ARRAY((drho_spc(:,l)-drho_spc_tar(:,l))/tau_inject,'drhoY/dt')
  ! END SUBROUTINE generation_ic_Drhs
  !
  ! SUBROUTINE generation_ic_Drhs_diag(user_Drhs_diag, u_prev, fi_inj, meth)
  !   IMPLICIT NONE
  !   INTEGER,                           INTENT (IN)    :: meth
  !   REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_Drhs_diag
  !   REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev
  !   REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: fi_inj
  !   REAL (pr), DIMENSION (nwlt,dim)   :: du_diag, d2u_diag
  !   REAL (pr), DIMENSION (nwlt,Nspec) :: rho_v, drho_v, YAll_tar, dYAll_tar
  !   REAL (pr), DIMENSION (nwlt,Nspecm):: rho_spc, drho_spc, rho_spc_tar, drho_spc_tar
  !   REAL (pr), DIMENSION (nwlt)       ::  rho_m,  rho_m_tar,  E_tot,  E_tot_tar,  cv_tar
  !   REAL (pr), DIMENSION (nwlt)       :: drho_m, drho_m_tar, dE_tot, dE_tot_tar, dcv_tar
  !   REAL (pr), DIMENSION (nwlt, dim)  :: v, dv, dmom, mom
  !   INTEGER :: shift, denshift, engshift, spcshift, i, l
  !   denshift = (n_den-1)*nwlt
  !   engshift = (n_eng-1)*nwlt
  !   CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
  !
  !   rho_m                 = u_prev(:,n_den)
  !   mom                   = u_prev(:,n_mom(1:dim))
  !   E_tot                 = u_prev(:,n_eng)
  !   rho_spc (:,1:Nspecm)  = u_prev(:,n_spc(1:Nspecm))
  !   v                     = u_prev(:,n_mom(1:dim))/SPREAD(u_prev(:,n_den), DIM=2,NCOPIES=dim)
  !
  !   ! drho_m                = u_p(:,n_den)
  !   ! dmom                  = u_p(:,n_mom(1:dim))
  !   ! dE_tot                = u_p(:,n_eng)
  !   ! drho_spc (:,1:Nspecm) = u_p(:,n_spc(1:Nspecm))
  !   ! dv                    = u_prev(:,n_mom(1:dim))/SPREAD(u_prev(:,n_den), DIM=2,NCOPIES=dim)
  !
  !   ! rho_v                     = Density (pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE.)
  !   ! rho_spc_tar (:,1:Nspecm)  = rho_v(:,1:Nspecm)*fi_inj(:,1:Nspecm)
  !   ! rho_m_tar                 = SUM( rho_v*fi_inj, DIM=2)
  !   ! YAll_tar                  = rho_v*fi_inj/SPREAD(rho_m_tar(:), DIM=2, NCOPIES=Nspec)
  !   ! CALL fraction_avg1 (cv_tar, cv_in, YAll_tar)
  !   ! E_tot_tar(:)              = rho_m_tar(:)*(cv_tar*Temp_prev + 0.5_pr*SUM(v**2,DIM=2))
  !   !
  !   ! drho_v                    = Density (pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE., is_D=1)*pressure_p + &
  !                               Density (pressure_prev, Temp_prev, is_gas=.TRUE., is_liq=.TRUE., is_D=2)*Temp_p
  !   ! drho_spc_tar (:,1:Nspecm) = drho_v(:,1:Nspecm)*fi_inj(:,1:Nspecm)
  !   ! drho_m_tar                = SUM(drho_v*fi_inj, DIM=2)
  !   ! dmom_tar                  = SPREAD(rho_m_tar, DIM=2, NCOPIES=dim)*dv + v*SPREAD(drho_m_tar, DIM=2, NCOPIES=dim)
  !   ! dYAll_tar                 = fi_inj(drho_v/SPREAD(rho_m_tar(:), DIM=2, NCOPIES=Nspec)-rho_v*SPREAD(drho_m_tar/rho_m_tar(:)**2, DIM=2, NCOPIES=Nspec))
  !   ! CALL fraction_avg1 (dcv_tar, cv_in, dYAll_tar)
  !   ! dE_tot_tar(:)              = drho_m_tar(:)*(cv_tar*Temp_prev + 0.5_pr*SUM(v**2,DIM=2))+&
  !   !                             rho_m_tar(:)*(dcv_tar*Temp_prev + cv_tar*Temp_p + SUM(v*dv,DIM=2))
  !   ! user_Drhs(denshift+1:denshift+nwlt) = user_Drhs(denshift+1:denshift+nwlt) - (drho_m-drho_m_tar)/tau_inject
  !   ! DO i=1,dim
  !   !   shift = (n_mom(i)-1)*nwlt
  !   !   user_Drhs(shift+1:shift+nwlt) = user_Drhs(shift+1:shift+nwlt) - (dmom(:,i)-dmom_tar)/tau_inject
  !   ! END DO
  !   !
  !   ! user_Drhs(engshift+1:engshift+nwlt) = user_Drhs(engshift+1:engshift+nwlt) - (dE_tot-dE_tot_tar)/tau_inject
  !   !
  !   ! DO l=1,Nspecm
  !   !   shift = (n_spc(l)-1)*nwlt
  !   !   user_Drhs(shift+1:shift+nwlt) = user_Drhs(shift+1:shift+nwlt) - (drho_spc(:,l)-drho_spc_tar(:,l))/tau_inject
  !   ! END DO
  ! END SUBROUTINE generation_ic_Drhs_diag

  FUNCTION volume_fraction_amplitude (t_local) RESULT(a)
    IMPLICIT NONE
    REAL (pr) :: a, t_local
    a = MIN(1.0_pr,MAX(0.0_pr,MAX(t_local,0.0_pr)/Time_inject))
  END FUNCTION

END MODULE equations_compressible_inject
