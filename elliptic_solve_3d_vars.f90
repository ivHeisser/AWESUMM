!****************** variables used for elliptic solver
MODULE elliptic_vars
  USE precision
  PUBLIC
  REAL (pr) :: w0, w1, w2, w3, w_penal, w_min, w_max, alph  
  INTEGER :: kry_p, kry_perturb, len_bicgstab, len_iter
  INTEGER :: kry_p_coarse, len_bicgstab_coarse
  LOGICAL :: GMRESflag, BiCGSTABflag, IterMeth, diagnostics_elliptic
  LOGICAL :: Jacoby_correction, multigrid_correction, GMRES_correction
  LOGICAL :: zero_mean ! T- enforce zero mean for 1:dim first variables (velocity usually), F- do nothing
  LOGICAL :: set_to_zero_if_diverged ! T - set the solution of elliptic problem to zero if diverged, F - do not do anything
  LOGICAL :: BC_zone
  LOGICAL :: interpolate_internal = .TRUE. ! T regular, F then uses normal interpolation including boundaries
END MODULE elliptic_vars
