 !***************************************
MODULE wavelet_filters_vars
  USE precision
  PUBLIC

  LOGICAL :: ExplicitFilter   !apply grid filter as an explicit filter each time step
  LOGICAL :: ExplicitFilterNL !apply grid filter as an explicit filter to the non-linear term
  INTEGER :: mdl_filt_type_grid, mdl_filt_type_test !type of mdl filters (input )
  REAL (pr), DIMENSION (:), ALLOCATABLE :: u_g_mdl_gridfilt_mask, u_g_mdl_testfilt_mask
END MODULE wavelet_filters_vars

