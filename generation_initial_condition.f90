SUBMODULE (equations_compressible) equations_compressible_source_terms_smod
  ! This submodule is devoted to taking into consideration source terms in Navier-Stokes equations
  USE precision
  USE sizes
  USE pde
  USE variable_mapping

  LOGICAL   :: inject_source_term =.FALSE.
  READ (pr) :: tau_inject, Time_inject

  REAL (pr), ALLOCATABLE, DIMENSION(:) :: fi_inj
CONTAINS
  MODULE SUBROUTINE input_source_terms()
    IMPLICIT NONE

    CALL input_real    ('tau_inject',tau_inject,'stop',       '   tau_inject: characteristic injection time')
    CALL input_real    ('Time_inject',Time_inject,'stop',       '   Time_inject: Duration of injection time')


  END SUBROUTINE input_source_terms

  MODULE SUBROUTINE generation_ic_rhs(user_rhs, Temp, Press, ulocal, nlocal, ne_local)
    IMPLICIT NONE
    INTEGER,                                INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN)    :: ulocal
    REAL (pr), DIMENSION (nlocal),          INTENT(IN)    :: Temp, Press
    REAL (pr), DIMENSION (nlocal,Nspec)                   :: rho_v, rho_spc_tar, rho_spc_tar, YAll_tar
    REAL (pr), DIMENSION (nlocal)      :: rho_m, rho_m_tar, E_tot, E_tot_tar, cv_tar
    REAL (pr), DIMENSION (nlocal, dim) :: v
    INTEGER :: shift, denshift, engshift, spcshift, i, l
    denshift = (n_den-1)*nlocal
    engshift = (n_eng-1)*nlocal

    rho_m(:)     = ulocal(:,n_den)
    E_tot(:)     = ulocal(:,n_eng)
    rho_spc(:,:) = ulocal(:,n_spc(1:Nspecm))
    v      (:,:) = ulocal(:,n_mom(1:dim))/SPREAD(ulocal(:,n_den), DIM=2,NCOPIES=dim)

    rho_v       (:,:) = Density(P, T, nlocal)
    rho_spc_tar (:,:) = rho_v(:,:)*fi_inj(:,:)
    rho_m_tar    (:)  = SUM(rho_spc_tar, DIM=2)
    YAll_tar     (:,:)= rho_v(:,:)*fi_inj(:,:)/SPREAD(rho_m_tar(:), DIM=2, NCOPIES=Nspec)
    CALL fraction_avg1(cv_tar, cv_in, YAll_tar)
    E_tot_tar(:)  =rho_m_tar(:)*(cv_tar*Temp + 0.5_pr*SUM(v**2,DIM=2))


    user_rhs(denshift+1,denshift+nlocal) = user_rhs(denshift+1,denshift+nlocal) - (rho_m-rho_m_tar)/tau_inject
    DO i=1,dim
      shift = (n_mom(i)-1)*nlocal
      user_rhs(shift+1,shift+nlocal) = user_rhs(shift+1,shift+nlocal) - v(:,i)*(rho_m-rho_m_tar)/tau_inject
    END DO

    user_rhs(engshift+1,engshift+nlocal) = user_rhs(engshift+1,engshift+nlocal) - (E_tot-E_tot_tar)/tau_inject

    DO l=1,Nspec
      shift = (n_spc(l)-1)*nlocal
      user_rhs(shift+1,shift+nlocal) = user_rhs(shift+1,shift+nlocal) - (rho_spc(:,l)-rho_spc_tar(:,l))/tau_inject
    END DO
  END SUBROUTINE generation_ic_rhs

  MODULE SUBROUTINE generation_ic_Drhs(user_rhs, mask, u_prev, u_p, nlocal, ne_local)
    IMPLICIT NONE
    INTEGER,                                INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN)    :: u_prev, u_p
    REAL (pr), DIMENSION (nlocal),          INTENT(IN)    :: mask

    


  END SUBROUTINE generation_ic_Drhs

  MODULE SUBROUTINE generation_ic_Drhs_diag(user_rhs, mask, u_prev, u_p, nlocal, ne_local)
    IMPLICIT NONE
    INTEGER,                                INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN)    :: u_prev, u_p
    REAL (pr), DIMENSION (nlocal),          INTENT(IN)    :: mask



  END SUBROUTINE generation_ic_Drhs_diag

  FUNCTION volume_fraction_amplitude() RESULT(a)
    IMPLICIT NONE
    REAL (pr) :: a
    a = MIN(1.0_pr,MAX(0.0_pr,MAX(t,0.0_pr)/Time_inject))
  END FUNCTION



END SUBMODULE source_terms_smod
