!> \file gradient.f90
!! \brief routines to compute the gradient of a discretized (finite differences) function
!! @author Innocent Souopgui
!! @version 1.0
!<
MODULE gradient
  USE constant
IMPLICIT NONE

  !> \brief interface for gradient approximation using centered differences
  INTERFACE gradient_centered
    MODULE PROCEDURE gradient_ccs_1d!constant spacing
    !MODULE PROCEDURE gradient_cvs_1d!variable spacing
    MODULE PROCEDURE gradient_ccs_2d!constant spacing
    !MODULE PROCEDURE gradient_cvs_2d!variable spacing
  END INTERFACE gradient_centered

  !> \brief interface for gradient approximation using forward differences
  INTERFACE gradient_forward
    MODULE PROCEDURE gradient_fcs_1d!constant spacing
    MODULE PROCEDURE gradient_fvs_1d!variable spacing
    MODULE PROCEDURE gradient_fcs_2d!constant spacing
    !MODULE PROCEDURE gradient_fvs_2d!variable spacing
  END INTERFACE gradient_forward

  !> \brief interface for gradient approximation using backward differences
  INTERFACE gradient_backward
    MODULE PROCEDURE gradient_bcs_1d!constant spacing
    MODULE PROCEDURE gradient_bvs_1d!variable spacing
    MODULE PROCEDURE gradient_bcs_2d!constant spacing
    !MODULE PROCEDURE gradient_bvs_2d!variable spacing
  END INTERFACE gradient_backward
  
  !> \brief interface for square L2 norm
  INTERFACE square_L2_norm
    MODULE PROCEDURE square_L2_norm_1d
    MODULE PROCEDURE square_L2_norm_2d
  END INTERFACE square_L2_norm
  
CONTAINS

  !> \brief Computes the square of the L2 norm of a discretized scalar function of one variable
  !! \param[in] rda_f function whose the L2 norm is requested
  !<
  FUNCTION square_L2_norm_1d(rda_f) RESULT(rl_l2)
    REAL(KIND=cp), DIMENSION(:),   INTENT(IN)  :: rda_f!!scalar field
    REAL(KIND=cp) :: rl_l2

    rl_l2 = SUM(rda_f**2)
  END FUNCTION square_L2_norm_1d

  !> \brief Computes the square of the L2 norm of a discretized scalar function of two variables
  !! \param[in] rda_f function whose the L2 norm is requested
  !<
  FUNCTION square_L2_norm_2d(rda_f) RESULT(rl_l2)
    REAL(KIND=cp), DIMENSION(:, :),   INTENT(IN)  :: rda_f!!scalar field
    REAL(KIND=cp) :: rl_l2

    rl_l2 = SUM(rda_f**2)
  END FUNCTION square_L2_norm_2d

  !> \brief Computes the gradient of a scalar function of one variable, centered differences, constant spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_df gradient
  !! \param[in] rd_dx discretization step
  !! \details gradient of a scalar fields, center diferences on the interior and decentered difference on the boundaries
  !<
  SUBROUTINE gradient_ccs_1d(rda_f, rda_df, rd_dx)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)  :: rda_f !!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:), INTENT(OUT) :: rda_df!!gradient
    REAL(KIND=cp),               INTENT(IN)  :: rd_dx !! dxspace step
    INTEGER :: n

    n = SIZE(rda_f)
    rda_df(2:n-1) = ( rda_f(3:n) - rda_f(1:n-2) )/(2*rd_dx)!interior point, centered diff
    rda_df(1       ) = ( rda_f(2     ) - rda_f(1       ) )/rd_dx!left boundary, forward difference
    rda_df(n    ) = ( rda_f(n  ) - rda_f(n - 1) )/rd_dx!right boundary, backward difference
  END SUBROUTINE gradient_ccs_1d

  !> \brief Computes the gradient of a scalar function of two variables, centered differences, constant spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_fx gradient along the first direction
  !! \param[out] rda_fy gradient along the second direction
  !! \param[in] rd_dx discretization step in the first direction
  !! \param[in] rd_dy discretization step in the second direction
  !! \details gradient of a scalar fields, center diferences on the interior and decentered difference on the boundaries
  !<
  SUBROUTINE gradient_ccs_2d(rda_f, rda_fx, rda_fy, rd_dx, rd_dy)
    REAL(KIND=cp), DIMENSION(:, :), INTENT(IN)  :: rda_f!!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:, :), INTENT(OUT) :: rda_fx, rda_fy!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN)  :: rd_dx, rd_dy!! x(resp. y) space step
    INTEGER :: nx, ny

    nx = SIZE(rda_f, 1)
    ny = SIZE(rda_f, 2)
    !x component
    rda_fx(2:nx-1, :) = ( rda_f(3:nx, :) - rda_f(1:nx-2, :) )/(2*rd_dx)!x : interior point, centered diff
    rda_fx(1        , :) = ( rda_f(2      , :) - rda_f(1        , :) )/rd_dx!left boundary, forward difference
    rda_fx(nx    , :) = ( rda_f(nx  , :) - rda_f(nx - 1, :) )/rd_dx!right boundary, backward difference
    !y component
    rda_fy(:, 2:ny-1) = ( rda_f(:, 3:ny) - rda_f(:, 1:ny-2) )/(2*rd_dy)!y : interior point, centered diff
    rda_fy(:, 1        ) = ( rda_f(:, 2      ) - rda_f(:, 1        ) )/rd_dy!bottom boundary, forward difference
    rda_fy(:, ny    ) = ( rda_f(:, ny  ) - rda_f(:, ny - 1) )/rd_dy!upper boundary, backward difference
  END SUBROUTINE gradient_ccs_2d

  !> \brief Computes the gradient of a scalar function of one variable, forward differences, constant spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_df gradient
  !! \param[in] rd_dx discretization step in the first direction
  !<
  SUBROUTINE gradient_fcs_1d(rda_f, rda_df, rd_dx)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)  :: rda_f !!scalar function which gradient is required
    REAL(KIND=cp), DIMENSION(:), INTENT(OUT) :: rda_df!!gradient
    REAL(KIND=cp),               INTENT(IN)  :: rd_dx !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_f)
    rda_df(1:n-1) = ( rda_f(2:n) - rda_f(1:n-1) )/rd_dx!x : interior point, forward diff
    rda_df(n    ) = ( rda_f(n  ) - rda_f(n - 1) )/rd_dx!right boundary, backward difference
  END SUBROUTINE gradient_fcs_1d

  !> \brief Computes the gradient of a scalar function of one variable, forward differences, variable spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_df gradient
  !! \param[in] rda_x discretization step in the first direction
  !<
  SUBROUTINE gradient_fvs_1d(rda_f, rda_df, rda_x)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)  :: rda_f, rda_x
    REAL(KIND=cp), DIMENSION(:), INTENT(OUT) :: rda_df
    INTEGER :: n

    n = SIZE(rda_f)
    rda_df(1:n-1) = ( rda_f(2:n) - rda_f(1:n-1) )/( rda_x(2:n)-rda_x(1:n-1) )!x : interior point, forward diff
    rda_df(n    ) = ( rda_f(n  ) - rda_f(n - 1) )/( rda_x(n  )-rda_x(n-1  ) )!right bound, back diff
  END SUBROUTINE gradient_fvs_1d

  !> \brief Computes the gradient of a scalar function of two variables, forward differences, constant spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_fx gradient along the first direction
  !! \param[out] rda_fy gradient along the second direction
  !! \param[in] rd_dx discretization step in the first direction
  !! \param[in] rd_dy discretization step in the second direction
  !<
  SUBROUTINE gradient_fcs_2d(rda_f, rda_fx, rda_fy, rd_dx, rd_dy)
    REAL(KIND=cp), DIMENSION(:, :),   INTENT(IN)  :: rda_f!!scalar vector field which gradient is to be computed
    REAL(KIND=cp), DIMENSION(:, :),   INTENT(OUT) :: rda_fx, rda_fy!!x (resp. y) component of the gradient
    REAL(KIND=cp),                    INTENT(IN)  :: rd_dx, rd_dy!! x(resp. y) space step
    INTEGER :: nx, ny

    nx = SIZE(rda_f, 1)
    ny = SIZE(rda_f, 2)
    !x component
    rda_fx(1:nx-1, :) = ( rda_f(2:nx, :) - rda_f(1:nx-1, :) )/rd_dx!x : forward difference
    rda_fx(nx    , :) = ( rda_f(nx  , :) - rda_f(nx - 1, :) )/rd_dx!right boundary, backward difference
    !y component
    rda_fy(:, 1:ny-1) = ( rda_f(:, 2:ny) - rda_f(:, 1:ny-1) )/rd_dy!y : interior point, forward diff
    rda_fy(:, ny    ) = ( rda_f(:, ny  ) - rda_f(:, ny - 1) )/rd_dy!upper boundary, backward difference
  END SUBROUTINE gradient_fcs_2d

  !> \brief Computes the gradient of a scalar function of one variable, backward differences, constant spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_df gradient
  !! \param[in] rd_dx discretization step in the first direction
  !<
  SUBROUTINE gradient_bcs_1d(rda_f, rda_df, rd_dx)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)  :: rda_f !!scalar function which gradient is required
    REAL(KIND=cp), DIMENSION(:), INTENT(OUT) :: rda_df!!gradient
    REAL(KIND=cp),               INTENT(IN)  :: rd_dx !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_f)
    rda_df(1  ) = ( rda_f(2  ) - rda_f(1    ) )/rd_dx!left boundary, forward difference
    rda_df(2:n) = ( rda_f(2:n) - rda_f(1:n-1) )/rd_dx!x : interior point, forward diff
  END SUBROUTINE gradient_bcs_1d

  !> \brief Computes the gradient of a scalar function of one variable, backward differences, variable spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_df gradient
  !! \param[in] rda_x discretization points
  !<
  SUBROUTINE gradient_bvs_1d(rda_f, rda_df, rda_x)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)  :: rda_f, rda_x
    REAL(KIND=cp), DIMENSION(:), INTENT(OUT) :: rda_df
    INTEGER :: n

    n = SIZE(rda_f)
    rda_df(1  ) = ( rda_f(2  ) - rda_f(1    ) )/( rda_x(2  )-rda_x(1    ) )!left bound, forward diff
    rda_df(2:n) = ( rda_f(2:n) - rda_f(1:n-1) )/( rda_x(2:n)-rda_x(1:n-1) )!x : interior point, forward diff
  END SUBROUTINE gradient_bvs_1d

  !> \brief Computes the gradient of a scalar function of two variables, backward differences, constant spacing grid
  !! \param[in] rda_f function whose the gradient is required
  !! \param[out] rda_fx gradient along the first direction
  !! \param[out] rda_fy gradient along the second direction
  !! \param[in] rd_dx discretization step in the first direction
  !! \param[in] rd_dy discretization step in the second direction
  !<
  SUBROUTINE gradient_bcs_2d(rda_f, rda_fx, rda_fy, rd_dx, rd_dy)
    REAL(KIND=cp), DIMENSION(:, :),   INTENT(IN)  :: rda_f!!scalar vector field which gradient is to be computed
    REAL(KIND=cp), DIMENSION(:, :),   INTENT(OUT) :: rda_fx, rda_fy!!x (resp. y) component of the gradient
    REAL(KIND=cp),                    INTENT(IN)  :: rd_dx, rd_dy!! x(resp. y) space step
    INTEGER :: nx, ny

    nx = SIZE(rda_f, 1)
    ny = SIZE(rda_f, 2)
    !x component
    rda_fx(1   , :) = ( rda_f(2   , :) - rda_f(1     , :) )/rd_dx!left boundary, forward difference
    rda_fx(2:nx, :) = ( rda_f(2:nx, :) - rda_f(1:nx-1, :) )/rd_dx!x : backward difference
    !y component
    rda_fy(:, 1   ) = ( rda_f(:, 2   ) - rda_f(:, 1     ) )/rd_dy!bottom boundary, forward difference
    rda_fy(:, 2:ny) = ( rda_f(:, 2:ny) - rda_f(:, 1:ny-1) )/rd_dy!y : interior point, backward diff
  END SUBROUTINE gradient_bcs_2d
  
END MODULE gradient