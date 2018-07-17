SUBMODULE (equations_compressible) equations_compressible_source_terms_smod
  ! This submodule is devoted to taking into consideration source terms in Navier-Stokes equations
  USE precision
  USE sizes
  USE pde
  USE variable_mapping

CONTAINS
  MODULE SUBROUTINE generation_ic_rhs(user_rhs, mask, ulocal, nlocal, ne_local)
    IMPLICIT NONE
    INTEGER,                                INTENT(IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN)    :: ulocal
    REAL (pr), DIMENSION (nlocal),          INTENT(IN)    :: mask
    REAL (pr), DIMENSION (nlocal) :: rho_m, rho_m_tar, E_tot, E_tot_tar
    REAL (pr), DIMENSION (nlocal, Nspec) :: fi

    fi
    user_rhs(:,n_den) =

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
    a = MIN(1.0_pr,MAX(0.0_pr,t/Time_inject))
  END FUNCTION



END SUBMODULE source_terms_smod
