!****************** variables used for elliptic solver
MODULE elliptic_vars
  USE precision
  PUBLIC
  REAL (pr) :: w0, w1, w2, w3, w_min, w_max, alph  
  INTEGER :: kry_p, len_bicgstab, len_iter
  INTEGER :: kry_p_coarse, len_bicgstab_coarse
  LOGICAL :: GMRESflag, BiCGSTABflag, IterMeth, diagnostics_elliptic
  LOGICAL :: zero_mean ! T- enforce zero mean for 1:dim first variables (velocity usually), F- do nothing
END MODULE elliptic_vars
