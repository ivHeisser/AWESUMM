MODULE user_case

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed
  END FUNCTION user_sound_speed

  FUNCTION user_mapping ( xlocal, nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping
  END FUNCTION user_mapping

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal) :: user_chi
  END FUNCTION user_chi

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n) :: user_Drhs_diag
  END FUNCTION user_Drhs_diag

  FUNCTION user_Drhs (u_prime, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n) :: user_Drhs
  END FUNCTION user_Drhs

  FUNCTION user_rhs (u_integrated,p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n) :: user_rhs
  END FUNCTION user_rhs
!------------------------------------------------------------------
  SUBROUTINE  user_setup_pde ( VERB )
    IMPLICIT NONE
  END SUBROUTINE  user_setup_pde

  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln) 
    IMPLICIT NONE
  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
  END SUBROUTINE user_initial_conditions

  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    IMPLICIT NONE
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    IMPLICIT NONE
  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE
  END SUBROUTINE user_project

  SUBROUTINE user_stats ( u, j_mn_local, startup_flag)
    IMPLICIT NONE
  END SUBROUTINE user_stats

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    IMPLICIT NONE
  END SUBROUTINE user_cal_force

  SUBROUTINE user_read_input()
    IMPLICIT NONE
  END SUBROUTINE user_read_input

  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
  END SUBROUTINE user_additional_vars

  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
  END SUBROUTINE user_scalar_vars

  SUBROUTINE user_scales(flag, use_default, u, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    IMPLICIT NONE
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE
  END SUBROUTINE  user_sgs_force

  SUBROUTINE  user_pre_process
    IMPLICIT NONE 
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
  END SUBROUTINE user_post_process


END MODULE user_case