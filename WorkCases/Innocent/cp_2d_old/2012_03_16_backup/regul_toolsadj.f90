!> \file gradientadj.f90
!! \brief routines to compute the gradient of a discretized (finite differences) function
!! @author Innocent Souopgui
!! @version 1.0
!<
MODULE gradientadj
  USE constant
IMPLICIT NONE

  !> \brief interface for gradient approximation using centered differences
  INTERFACE gradient_centeredAdj
    MODULE PROCEDURE gradient_ccs_1dAdj
    !MODULE PROCEDURE gradient_cvs_1dAdj
    MODULE PROCEDURE gradient_ccs_2dAdj
    !MODULE PROCEDURE gradient_cvs_2dAdj
  END INTERFACE gradient_centeredAdj

  !> \brief interface for gradient approximation using forward differences
  INTERFACE gradient_forwardAdj
    MODULE PROCEDURE gradient_fcs_1dAdj
    MODULE PROCEDURE gradient_fvs_1dAdj
    MODULE PROCEDURE gradient_fcs_2dAdj
    !MODULE PROCEDURE gradient_fvs_2dAdj
  END INTERFACE gradient_forwardAdj

  !> \brief interface for gradient approximation using backward differences
  INTERFACE gradient_backwardAdj
    MODULE PROCEDURE gradient_bcs_1dAdj
    MODULE PROCEDURE gradient_bvs_1dAdj
    MODULE PROCEDURE gradient_bcs_2dAdj
    !MODULE PROCEDURE gradient_bvs_2dAdj
  END INTERFACE gradient_backwardAdj

  !> \brief interface for square L2 norm
  INTERFACE square_L2_normAdj
    MODULE PROCEDURE square_L2_norm_1dAdj
    MODULE PROCEDURE square_L2_norm_2dAdj
  END INTERFACE square_L2_normAdj

CONTAINS

  SUBROUTINE square_L2_norm_1dAdj(rda_f, rda_fad, rl_l2ad)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)    :: rda_f!!scalar field
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_fad!!adjoint scalar field
    REAL(KIND=cp)              , INTENT(INOUT) :: rl_l2ad

    rda_fad = rda_fad + 2.0_cp*rl_l2ad * rda_f
    rl_l2ad = 0.0_dp
  END SUBROUTINE square_L2_norm_1dAdj

  SUBROUTINE square_L2_norm_2dAdj(rda_f, rda_fad, rl_l2ad)
    REAL(KIND=cp), DIMENSION(:, :), INTENT(IN)    :: rda_f!!scalar field
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fad!!adjoint scalar field
    REAL(KIND=cp)                 , INTENT(INOUT) :: rl_l2ad

    rda_fad = rda_fad + 2.0_cp*rl_l2ad * rda_f
    rl_l2ad = 0.0_dp
  END SUBROUTINE square_L2_norm_2dAdj
  
  SUBROUTINE gradient_fcs_1dAdj(rda_fad, rda_dfad, rd_dx)
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_fad !!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_dfad!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN)    :: rd_dx   !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_fad)

    !right boundary
    rda_fad(n  ) = rda_fad(n  ) + rda_dfad(n)/rd_dx
    rda_fad(n-1) = rda_fad(n-1) - rda_dfad(n)/rd_dx
    rda_dfad(n ) = 0.0_dp
    !
    rda_fad (2:n  ) = rda_fad(2:n  ) + rda_dfad(1:n-1)/rd_dx
    rda_fad (1:n-1) = rda_fad(1:n-1) - rda_dfad(1:n-1)/rd_dx
    rda_dfad(1:n-1) = 0.0_dp
  END SUBROUTINE gradient_fcs_1dAdj

  SUBROUTINE gradient_fvs_1dAdj(rda_fad, rda_dfad, rda_x)
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_fad !!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_dfad!!x (resp. y) component of the gradient
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)    :: rda_x   !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_fad)

    !right boundary
    rda_fad (n  ) = rda_fad(n  ) + rda_dfad(n)/( rda_x(n  )-rda_x(n-1  ) )
    rda_fad (n-1) = rda_fad(n-1) - rda_dfad(n)/( rda_x(n  )-rda_x(n-1  ) )
    rda_dfad(n  ) = 0.0_dp
    !
    rda_fad (2:n  ) = rda_fad(2:n  ) + rda_dfad(1:n-1)/( rda_x(2:n)-rda_x(1:n-1) )
    rda_fad (1:n-1) = rda_fad(1:n-1) - rda_dfad(1:n-1)/( rda_x(2:n)-rda_x(1:n-1) )
    rda_dfad(1:n-1) = 0.0_dp
  END SUBROUTINE gradient_fvs_1dAdj

  SUBROUTINE gradient_fcs_2dAdj(rda_fad, rda_fxad, rda_fyad, rd_dx, rd_dy)
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fad!!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fxad, rda_fyad!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN)    :: rd_dx, rd_dy!! x(resp. y) space step
    INTEGER :: nx, ny

    nx = SIZE(rda_fad, 1)
    ny = SIZE(rda_fad, 2)
    
    !y component
    !upper boundary
    rda_fad (:, ny  ) = rda_fad(:, ny  ) + rda_fyad(:, ny)/rd_dy
    rda_fad (:, ny-1) = rda_fad(:, ny-1) - rda_fyad(:, ny)/rd_dy
    rda_fyad(:, ny  ) = 0.0_dp
    !
    rda_fad (:, 2:ny  ) = rda_fad(:, 2:ny  ) + rda_fyad(:, 1:ny-1)/rd_dy
    rda_fad (:, 1:ny-1) = rda_fad(:, 1:ny-1) - rda_fyad(:, 1:ny-1)/rd_dy
    rda_fyad(:, 1:ny-1) = 0.0_dp

    !x component
    !right boundary
    rda_fad(nx  , :) = rda_fad(nx  , :) + rda_fxad(nx, :)/rd_dx
    rda_fad(nx-1, :) = rda_fad(nx-1, :) - rda_fxad(nx, :)/rd_dx
    rda_fxad(nx , :) = 0.0_dp
    !
    rda_fad (2:nx  , :) = rda_fad(2:nx  , :) + rda_fxad(1:nx-1, :)/rd_dx
    rda_fad (1:nx-1, :) = rda_fad(1:nx-1, :) - rda_fxad(1:nx-1, :)/rd_dx
    rda_fxad(1:nx-1, :) = 0.0_dp
  END SUBROUTINE gradient_fcs_2dAdj

  SUBROUTINE gradient_ccs_1dAdj(rda_fad, rda_dfad, rd_dx)
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_fad !!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_dfad!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN)    :: rd_dx   !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_fad)
    
    !right boundary
    rda_fad (n  ) = rda_fad(n  ) + rda_dfad(n)/rd_dx
    rda_fad (n-1) = rda_fad(n-1) - rda_dfad(n)/rd_dx
    rda_dfad(n  ) = 0.0_dp
    !left boundary
    rda_fad (2) = rda_fad(2) + rda_dfad(1)/rd_dx
    rda_fad (1) = rda_fad(1) + rda_dfad(1)/rd_dx
    rda_dfad(1) = 0.0_dp
    !x : interior point
    rda_fad (3:n  ) = rda_fad(3:n  ) + rda_dfad(2:n-1)/(2*rd_dx)!centered diff
    rda_fad (1:n-2) = rda_fad(1:n-2) - rda_dfad(2:n-1)/(2*rd_dx)!centered diff
    rda_dfad(2:n-1) = 0.0_dp
  END SUBROUTINE gradient_ccs_1dAdj

  SUBROUTINE gradient_ccs_2dAdj(rda_fad, rda_fxad, rda_fyad, rd_dx, rd_dy)
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fad!!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fxad, rda_fyad!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN)    :: rd_dx, rd_dy!! x(resp. y) space step
    INTEGER :: nx, ny

    nx = SIZE(rda_fad, 1)
    ny = SIZE(rda_fad, 2)
    
    !y component
    !upper boundary
    rda_fad (:, ny  ) = rda_fad(:, ny  ) + rda_fyad(:, ny)/rd_dy
    rda_fad (:, ny-1) = rda_fad(:, ny-1) - rda_fyad(:, ny)/rd_dy
    rda_fyad(:, ny  ) = 0.0_dp
    !bottom boundary
    rda_fad (:, 2) = rda_fad(:, 2) + rda_fyad(:, 1)/rd_dy
    rda_fad (:, 1) = rda_fad(:, 1) - rda_fyad(:, 1)/rd_dy
    rda_fyad(:, 1) = 0.0_dp
    !y : interior point
    rda_fad (:, 3:ny  ) = rda_fad(:, 3:ny  ) + rda_fyad(:, 2:ny-1)/(2*rd_dy)!centered diff
    rda_fad (:, 1:ny-2) = rda_fad(:, 1:ny-2) - rda_fyad(:, 2:ny-1)/(2*rd_dy)!centered diff
    rda_fyad(:, 2:ny-1) = 0.0_dp
    
    !x component
    !right boundary
    rda_fad(nx  , :) = rda_fad(nx  , :) + rda_fxad(nx, :)/rd_dx
    rda_fad(nx-1, :) = rda_fad(nx-1, :) - rda_fxad(nx, :)/rd_dx
    rda_fxad(nx , :) = 0.0_dp
    !left boundary
    rda_fad(2, :) = rda_fad(2, :) + rda_fxad(1, :)/rd_dx
    rda_fad(1, :) = rda_fad(1, :) + rda_fxad(1, :)/rd_dx
    rda_fxad(1, :)= 0.0_dp
    !x : interior point
    rda_fad (3:nx  , :) = rda_fad(3:nx  , :) + rda_fxad(2:nx-1, :)/(2*rd_dx)!centered diff
    rda_fad (1:nx-2, :) = rda_fad(1:nx-2, :) - rda_fxad(2:nx-1, :)/(2*rd_dx)!centered diff
    rda_fxad(2:nx-1, :) = 0.0_dp
  END SUBROUTINE gradient_ccs_2dAdj

  SUBROUTINE gradient_bcs_1dAdj(rda_fad, rda_dfad, rd_dx)
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_fad !!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_dfad!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN) :: rd_dx   !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_fad)
    !
    rda_fad (2:n  ) = rda_fad(2:n  ) + rda_dfad(2:n)/rd_dx
    rda_fad (1:n-1) = rda_fad(1:n-1) - rda_dfad(2:n)/rd_dx
    rda_dfad(2:n  ) = 0.0_dp
    !left boundary
    rda_fad (2) = rda_fad(2) + rda_dfad(1)/rd_dx
    rda_fad (1) = rda_fad(1) - rda_dfad(1)/rd_dx
    rda_dfad(1) = 0.0_dp
  END SUBROUTINE gradient_bcs_1dAdj

  SUBROUTINE gradient_bvs_1dAdj(rda_fad, rda_dfad, rda_x)
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_fad !!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_dfad!!x (resp. y) component of the gradient
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)    :: rda_x   !! x(resp. y) space step
    INTEGER :: n

    n = SIZE(rda_fad)
    !
    rda_fad (2:n  ) = rda_fad(2:n  ) + rda_dfad(2:n)/( rda_x(2:n)-rda_x(1:n-1) )
    rda_fad (1:n-1) = rda_fad(1:n-1) - rda_dfad(2:n)/( rda_x(2:n)-rda_x(1:n-1) )
    rda_dfad(2:n  ) = 0.0_dp
    !left boundary
    rda_fad (2) = rda_fad(2) + rda_dfad(1)/( rda_x(2  )-rda_x(1    ) )
    rda_fad (1) = rda_fad(1) - rda_dfad(1)/( rda_x(2  )-rda_x(1    ) )
    rda_dfad(1) = 0.0_dp
  END SUBROUTINE gradient_bvs_1dAdj

  SUBROUTINE gradient_bcs_2dAdj(rda_fad, rda_fxad, rda_fyad, rd_dx, rd_dy)
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fad!!scalar vector fieldwhich gradient is to be computed
    REAL(KIND=cp), DIMENSION(:, :), INTENT(INOUT) :: rda_fxad, rda_fyad!!x (resp. y) component of the gradient
    REAL(KIND=cp),                  INTENT(IN)    :: rd_dx, rd_dy!! x(resp. y) space step
    INTEGER :: nx, ny

    nx = SIZE(rda_fad, 1)
    ny = SIZE(rda_fad, 2)

    !y component
    !
    rda_fad (:, 2:ny  ) = rda_fad(:, 2:ny  ) + rda_fyad(:, 2:ny)/rd_dy
    rda_fad (:, 1:ny-1) = rda_fad(:, 1:ny-1) - rda_fyad(:, 2:ny)/rd_dy
    rda_fyad(:, 2:ny  ) = 0.0_dp
    !bottom boundary
    rda_fad (:, 2) = rda_fad(:, 2) + rda_fyad(:, 1)/rd_dy
    rda_fad (:, 1) = rda_fad(:, 1) - rda_fyad(:, 1)/rd_dy
    rda_fyad(:, 1) = 0.0_dp

    !x component
    !
    rda_fad (2:nx  , :) = rda_fad(2:nx  , :) + rda_fxad(2:nx, :)/rd_dx
    rda_fad (1:nx-1, :) = rda_fad(1:nx-1, :) - rda_fxad(2:nx, :)/rd_dx
    rda_fxad(2:nx  , :) = 0.0_dp
    !left boundary
    rda_fad (2, :) = rda_fad(2, :) + rda_fxad(1, :)/rd_dx
    rda_fad (1, :) = rda_fad(1, :) - rda_fxad(1, :)/rd_dx
    rda_fxad(1 , :) = 0.0_dp
  END SUBROUTINE gradient_bcs_2dAdj

END MODULE gradientadj