MODULE multi_component_phase_inject
  ! This submodule is devoted to taking into consideration source terms in Navier-Stokes equations
  USE precision
  USE sizes
  USE pde
  USE variable_mapping
  USE error_handling
  USE input_file_reader
  USE multi_component_phase_vars
  USE multi_component_phase_thrm_func
  USE multi_component_phase_utils
  REAL (pr) :: tau_inject, Time_inject, adaptInjectSourceScale=1.0_pr
  INTEGER   :: adaptInjectSource=0
  INTEGER, ALLOCATABLE :: n_Yinj(:)
  PROCEDURE (fun_inj), POINTER :: p_inj
  PUBLIC :: &
    inject_read_input,&
    generation_ic_rhs, &
    generation_ic_Drhs,&
    generation_ic_Drhs_diag,&
    volume_fraction_amplitude,&
    inject_pre_process

  ABSTRACT INTERFACE
    SUBROUTINE fun_inj(Y_inj, t_local, nlocal, Nspec)
      USE precision
      USE wlt_vars
      IMPLICIT NONE
      REAL (pr) :: t_local
      INTEGER, INTENT(IN) :: nlocal, Nspec
      REAL (pr), DIMENSION (nlocal, Nspec) :: Y_inj
    END SUBROUTINE
  END INTERFACE
CONTAINS
  SUBROUTINE inject_read_input()
    IMPLICIT NONE


    IF (inject_source_term) THEN
      CALL input_real    ('tau_inject',            tau_inject,             'stop', 'tau_inject: characteristic injection time')
      CALL input_real    ('Time_inject',           Time_inject,            'stop', 'Time_inject: Duration of injection time')
      CALL input_integer ('adaptInjectSource',     adaptInjectSource,      'stop', 'adaptInjectSource: adaptation on source term')
      CALL input_real    ('adaptInjectSourceScale',adaptInjectSourceScale, 'stop', 'adaptInjectSourceScale: Scale for adaptation on source term')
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
          WRITE (specname, u_variable_names_fmt) TRIM('Y_inj_'//ADJUSTL(TRIM(specnum)))//'  '
          CALL register_var( specname,  integrated=.FALSE.,  adapt=(/adaptInjectSource.GT.0,adaptInjectSource.GT.0/),   interpolate=tt, &
              exact=ff,   saved=.TRUE., req_restart=.TRUE.)
      END DO
    END IF
  END SUBROUTINE  inject_setup_pde
  SUBROUTINE inject_finalize_setup_pde()
     INTEGER :: l
     CHARACTER(LEN=8) :: specnum
     CHARACTER (LEN=u_variable_name_len) :: specname
     IF (ALLOCATED(n_Yinj)) DEALLOCATE(n_Yinj)
     IF ( Nspecm.GT.0 ) ALLOCATE(n_Yinj(Nspecm))
     IF (Nspec>1) THEN
       DO l=1,Nspecm
         WRITE (specnum,'(I8)') l
         WRITE (specname, u_variable_names_fmt) TRIM('Y_inj_'//ADJUSTL(TRIM(specnum)))//'  '
         n_Yinj(l) = get_index(specname)
      END DO
      scaleCoeff(n_Yinj(:))            = adaptInjectSourceScale
    END IF


  END SUBROUTINE inject_finalize_setup_pde
  SUBROUTINE inject_additional_vars( t_local, flag )
    USE field
    USE variable_mapping
    IMPLICIT NONE
    REAL(pr), INTENT (IN) :: t_local
    INTEGER , INTENT (IN) :: flag ! 0- CALLed during adaption to IC, 1 CALLed during main integration loop
    INTEGER :: l, i, j
    IF (inject_source_term) PRINT*,'u(:,n_Yinj) should I recalculate in inject_additional_vars?'

  END SUBROUTINE

! --****************************************************************************
! generation_ic_rhs
!       * add source terms into the governing equations
!       *
!       *
! Requirement:
!       * pressure_prev
!       * Temp_prev
!       * YAll_prev
! --****************************************************************************
  SUBROUTINE generation_ic_rhs(user_rhs, ulocal, Y_inj)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_rhs
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: ulocal
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: Y_inj
    REAL (pr), DIMENSION (nwlt,Nspecm):: rho_spc_tar
    REAL (pr), DIMENSION (nwlt)       :: E_tot_tar
    INTEGER :: shift, denshift, engshift, i, l
    denshift = (n_den-1)*nwlt
    engshift = (n_eng-1)*nwlt


    rho_spc_tar (:,1:Nspecm) = Y_inj(:,1:Nspecm)*SPREAD(rho_inj, DIM=2, NCOPIES=Nspecm)
    E_tot_tar(:)             = MATMUL(Y_inj, cv_in)*rho_inj*Temp_prev

    user_rhs(denshift+1:denshift+nwlt) = user_rhs(denshift+1:denshift+nwlt) - (ulocal(:,n_den)-rho_inj)/tau_inject
    DO i=1,dim
      shift = (n_mom(i)-1)*nwlt
      user_rhs(shift+1:shift+nwlt) = user_rhs(shift+1:shift+nwlt) - ulocal(:,n_mom(i))/tau_inject
    END DO

    user_rhs(engshift+1:engshift+nwlt) = user_rhs(engshift+1:engshift+nwlt) - (ulocal(:,n_eng)-E_tot_tar)/tau_inject

    DO l=1,Nspecm
      shift = (n_spc(l)-1)*nwlt
      user_rhs(shift+1:shift+nwlt) = user_rhs(shift+1:shift+nwlt) - (ulocal(:,n_spc(l))-rho_spc_tar(:,l))/tau_inject
    END DO
  END SUBROUTINE generation_ic_rhs
! --****************************************************************************
! generation_ic_Drhs
!       * calculates and add disturbances of source terms
! Requirement:
!       * pressure_prev
!       * Temp_prev
!       * YAll_prev
! --****************************************************************************
  SUBROUTINE generation_ic_Drhs(user_Drhs, u_prev, u_p, Y_inj)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_Drhs
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev, u_p
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: Y_inj
    INTEGER :: shift, denshift, engshift, i, l
    denshift = (n_den-1)*nwlt
    engshift = (n_eng-1)*nwlt

    user_Drhs(denshift+1:denshift+nwlt) = user_Drhs(denshift+1:denshift+nwlt) - u_p(:,n_den)/tau_inject
    DO i=1,dim
      shift = (n_mom(i)-1)*nwlt
      user_Drhs(shift+1:shift+nwlt) = user_Drhs(shift+1:shift+nwlt) - u_p(:,n_mom(i))/tau_inject
    END DO
    user_Drhs(engshift+1:engshift+nwlt) = user_Drhs(engshift+1:engshift+nwlt) - u_p(:,n_eng)/tau_inject
    DO l=1,Nspecm
      shift = (n_spc(l)-1)*nwlt
      user_Drhs(shift+1:shift+nwlt) = user_Drhs(shift+1:shift+nwlt) - u_p(:,n_spc(l))/tau_inject
    END DO

  END SUBROUTINE generation_ic_Drhs
  ! --****************************************************************************
  ! generation_ic_Drhs_diag
  !       * calculates diagonal values of source terms
  ! Requirement:
  !       * pressure_prev
  !       * Temp_prev
  !       * YAll_prev
  !       * Cv_mix_prev
  ! --****************************************************************************
  SUBROUTINE generation_ic_Drhs_diag(user_Drhs_diag, P_diag, T_diag, u_prev, Y_inj, meth)
    IMPLICIT NONE
    INTEGER,                           INTENT (IN)    :: meth
    REAL (pr), DIMENSION (nwlt*ne),    INTENT (INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev, P_diag, T_diag
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (IN)    :: Y_inj
    INTEGER :: shift, denshift, engshift, i, l
    denshift = (n_den-1)*nwlt
    engshift = (n_eng-1)*nwlt

    user_Drhs_diag(denshift+1:denshift+nwlt) = user_Drhs_diag(denshift+1:denshift+nwlt) - 1.0_pr/tau_inject
    DO i=1,dim
      shift = (n_mom(i)-1)*nwlt
      user_Drhs_diag(shift+1:shift+nwlt) = user_Drhs_diag(shift+1:shift+nwlt) - 1.0_pr/tau_inject
    END DO
    user_Drhs_diag(engshift+1:engshift+nwlt) = user_Drhs_diag(engshift+1:engshift+nwlt) - 1.0_pr/tau_inject
    DO l=1,Nspecm
      shift = (n_spc(l)-1)*nwlt
      user_Drhs_diag(shift+1:shift+nwlt) = user_Drhs_diag(shift+1:shift+nwlt) - 1.0_pr/tau_inject
    END DO
  END SUBROUTINE generation_ic_Drhs_diag

  FUNCTION volume_fraction_amplitude (t_local) RESULT(a)
    IMPLICIT NONE
    REAL (pr) :: a, t_local
    a = MIN(1.0_pr,MAX(t_local/Time_inject,0.0_pr))
  END FUNCTION


  SUBROUTINE  inject_pre_process
    USE variable_mapping
    USE field
    USE multi_component_phase_IC
    IMPLICIT NONE
    REAL (pr) :: scl(1:n_var), scl_fltwt
    REAL (pr) :: tmp_time, tmp_prs

      tmp_time = MAX(t,0.5_pr*dt_original)
      CALL reallocate_vector (Y_inj,   nwlt, Nspec)
      CALL reallocate_scalar (rho_inj, nwlt)

      CALL p_inj(Y_inj, tmp_time, nwlt, Nspec)
      u(:,n_Yinj(1:Nspecm)) = Y_inj(:,1:Nspecm)
      IF (.NOT.IC_loop .AND. inject_source_term) THEN
        scl = 1.0_pr
        scl_fltwt = 0.0_pr
        tmp_prs = ((dim-1.0_pr)*sigma(1,2)/obj_radius/Eu)
        if(par_rank.eq.0) print*, 'analytical pressure', 1.0_pr + volume_fraction_amplitude(tmp_time)*tmp_prs
        u(:,n_prs) = 1.0_pr + (1.0_pr - Y_inj(:,Nspec))*tmp_prs
        ! CALL initial_condition_surface_tension (u, Y_inj, f, nwlt, n_var, t, scl, scl_fltwt, it, delta) ! calculating pressure
        CALL PRINT_MINMAX_ARRAY(u(:,n_prs), 'Pressure Min Max   ')
        CALL PRINT_MINMAX_ARRAY(u(:,n_temp),'Temperature Min Max')
      END IF
    rho_inj = 1.0_pr/SUM(Y_inj/Density(u(:,n_prs), Temp_prev, nwlt, is_gas=.TRUE., is_liq=.TRUE.), DIM=2)
  END SUBROUTINE
END MODULE multi_component_phase_inject
