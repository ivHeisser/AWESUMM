!> \file covariance.f90
!! \brief General module for covariance matrix
!!
!! @author Innocent Souopgui
!!
!! \details This module implements a set of subroutines for the covariance matrix for one and two dimensional problems
!! Using the positive (semi) definiteness of the covariance matrices, the covariance matrix B is diagonalizable
!! and its singular value decomposition is also its diagonalization in a basis of eigenvectors.
!! We consider the case where B is approximated using only the leading eigenvectors, the full case being similar.
!! The covariance matrix is supposed to be given under a factorized forms \f[ B \approx UDU^T \f] where the colums of U are the leading eigenvectors of B and D is the diagonal matrix of the leading eigenvalues of B.
!! For the 2D, we consider the covariance function that factorises as a product of covariance functions
!! in each spatial dimension; so that the covariance matrix B is the kronecker product of the covariance
!! matrices in the single dimensions \f[ B = Kron(Bx,By) \f]. Bx and By are given under their factorized forms
!! \f[ B Kron(Ux,Uy)*Kron(Dx,Dy)*Kron(Ux,Uy)^T \f], where Dx is a diagonal matrix with leading eigenvalues
!! of Bx on the diagonal and Dy is a diagonal matrix with eigenvalues of By on the diagonal
!! Bx = Ux*Dx*Ux^T,  By = Uy*Dy*Uy^T.
!!The 2D covariance matrix applies to a vector that correspond to a discretization of a 2d function (function of two variables) on the same grid as the control variable. The chronecker product factorization depends on the ordering of the dimensions in the discretization as well as the vectorization of the 2D discretized function.
!!Suppose that the covariance function factorizes such that the covariances on the grid are combinations of the covariances in each direction, cov(p1, p2) = cov_x(x1,x2)cov_y(y1,y2) where p1 is the point of coordinates (x1,y1) and p2 (x2,y2). In this case B*f = Kron(B_x,B_y)*f where B_x and B_y are respectively the covariances in the direction x, resp. y.
!! According to the ordering of the discretization points and the vectorization order, that formula may change:
!! Let F be the matrix of a discretized function, and f its vectorized representation.
!!if the first dimension of F corresponds to the x direction (x-leading) then, g=B*f = Kron(B_x,B_y)*f, if f is a row major vectorization (C-prefered ordering); and g=B*f = Kron(B_y,B_x)*f, if f is a column major vectorization (Fortran-prefered ordering).
!!if the first dimension of F corresponds to the y direction (y-leading) then, g=B*f = Kron(B_y,B_x)*f with a row major vectorization (C-prefered ordering) of F; and g=B*f = Kron(B_x,B_y)*f, with a column major vectorization (Fortran-prefered ordering) of F.
!! All the 2D routines in this module supposed either:
!! x-leading and and row major vectorization or
!! y-leading and the column major vectorization
!!
!<
MODULE covariance
  USE general_constant
  USE debug_tools
IMPLICIT NONE

!Forms the Kronecker product of two maxtrix
INTERFACE kron_product
  MODULE PROCEDURE kron_product_full
  MODULE PROCEDURE kron_product_diag
END INTERFACE kron_product

!Check the input for the Kronecker product of two maxtrix
INTERFACE kron_product_check
  MODULE PROCEDURE kron_product_check_full
  MODULE PROCEDURE kron_product_check_diag
END INTERFACE kron_product_check

!> matrix vector multiplication with the matrix given by a Kronecker product of two matrices
INTERFACE kron_matvec
  MODULE PROCEDURE kron_matvec_full ! matrices are full and represented by 2d arrays
  MODULE PROCEDURE kron_matvec_diag ! matrices are diagonal and represented by vectors
END INTERFACE kron_matvec

!> Covariance matrix vector product
INTERFACE cov_mv
  !MODULE PROCEDURE cov_mv_default
  !MODULE PROCEDURE cov_mv_1D
  MODULE PROCEDURE cov_mv_2D
END INTERFACE cov_mv

!> Inverse covariance matrix vector product
INTERFACE cov_inv_mv
  !MODULE PROCEDURE cov_inv_mv_default
  !MODULE PROCEDURE cov_inv_mv_1D
  MODULE PROCEDURE cov_inv_mv_2D
END INTERFACE cov_inv_mv

!> square root covariance matrix vector product
INTERFACE cov_square_mv
  !MODULE PROCEDURE cov_square_mv_default
  !MODULE PROCEDURE cov_square_mv_1D
  MODULE PROCEDURE cov_square_mv_2D
END INTERFACE cov_square_mv

!> square root covariance matrix vector product (adjoint)
INTERFACE cov_square_mvb
  !MODULE PROCEDURE cov_square_mv_default
  !MODULE PROCEDURE cov_square_mv_1D
  MODULE PROCEDURE cov_square_mvb_2D
END INTERFACE cov_square_mvb

!>Inverse square root covariance matrix vector product
INTERFACE cov_square_inv_mv
  !MODULE PROCEDURE cov_square_inv_mv_default
  !MODULE PROCEDURE cov_square_inv_mv_1D
  MODULE PROCEDURE cov_square_inv_mv_2D
END INTERFACE cov_square_inv_mv

!>Checks the parameters for the application of the covariance matrix or its inverse
INTERFACE cov_mv_check
  !MODULE PROCEDURE cov_mv_check_1D
  MODULE PROCEDURE cov_mv_check_2D
END INTERFACE cov_mv_check

!>Check the parameters for the application of the square root of the covariance matrix or its inverse
INTERFACE cov_square_mv_check
  !MODULE PROCEDURE cov_square_mv_check_1D
  MODULE PROCEDURE cov_square_mv_check_2D
END INTERFACE cov_square_mv_check

CONTAINS

  !> \brief Computes the matrix vector product with the matrix given by a Kronecker product of two matrices.
  !! param[in] A first matrix of the kronecker product, size nrA x ncA
  !! param[in] B second matrix of the kronecker product, size nrB x ncB
  !! param[in] f input vector of size ncA*ncB
  !! param[out] g output vector of size nrA*nrB
  !! param[in] trans (optional) says if the transpose of the input matrices should be used instead of those matrices themselves.
  !! computes g = Kron(A,B)f if trans is not present or is set to TRUE, g = Kron(A,B)^Tf = (f^TKron(A,B) )^T if trans is present and set to TRUE
  !<
  SUBROUTINE kron_matvec_full(A, B, f, g, trans)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: A, B
    REAL(cp), DIMENSION(:), INTENT(IN)  :: f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    LOGICAL , INTENT(IN), OPTIONAL :: trans
    !local variables
    REAL(cp), DIMENSION(SIZE(B,1)) :: td!direct computation
    REAL(cp), DIMENSION(SIZE(B,2)) :: tt!transpose computation
    INTEGER :: nrA, ncA, nrB, ncB!number of row of X(nrX), !number of column of X(ncX)
    INTEGER :: iA, jA, if_start, if_end, ig_start, ig_end, nf_predicted, ng_predicted
    LOGICAL ll_trans

    IF( PRESENT(trans) )THEN
      ll_trans = trans
    ELSE
      ll_trans = .FALSE.
    END IF

    IF(ll_trans)THEN
      nf_predicted = SIZE(A,1)*SIZE(B,1)
      ng_predicted = SIZE(A,2)*SIZE(B,2)
    ELSE
      nf_predicted = SIZE(A,2)*SIZE(B,2)
      ng_predicted = SIZE(A,1)*SIZE(B,1)
    END IF
    IF( (SIZE(f)/=nf_predicted).OR.(SIZE(g)/=ng_predicted) )THEN
      CALL debug('Expecting data with following specification, based on the shape of A and B', tag=dALLWAYS)
      CALL debug(nf_predicted, 'f of size :', tag=dALLWAYS)
      CALL debug(ng_predicted, 'g of size :', tag=dALLWAYS)
      CALL debug('For debuging purpose, here are the shapes of Ux and Uy', tag=dALLWAYS)
      CALL debug(SHAPE(A), 'SHAPE(A)', tag=dALLWAYS)
      CALL debug(SHAPE(B), 'SHAPE(B)', tag=dALLWAYS)
      CALL stop_program('stopped from kron_matvec (with full matrices)')
    END IF

    nrA = SIZE(A,1)
    ncA = SIZE(A,2)
    nrB = SIZE(B,1)
    ncB = SIZE(B,2)

    g=0.0_cp
    IF(ll_trans)THEN! used the transposed
      if_start = 1
      if_end   = nrB
      DO iA = 1, nrA
        tt = MATMUL(f(if_start:if_end), B)
        ig_start = 1
        ig_end   = ncB
        DO jA=1,ncA
          g(ig_start:ig_end) = g(ig_start:ig_end) + A(iA,jA)*tt
          ig_start = ig_start + ncB
          ig_end   = ig_end   + ncB
        END DO
        if_start = if_start + nrB
        if_end   = if_end   + nrB
      END DO
    ELSE
      if_start = 1
      if_end   = ncB
      DO jA = 1, ncA
        td = MATMUL(B, f(if_start:if_end))
        ig_start = 1
        ig_end   = nrB
        DO iA=1,nrA
          g(ig_start:ig_end) = g(ig_start:ig_end) + A(iA,jA)*td
          ig_start = ig_start + nrB
          ig_end   = ig_end   + nrB
        END DO
        if_start = if_start + ncB
        if_end   = if_end   + ncB
      END DO
    END IF
  END SUBROUTINE kron_matvec_full

  !> \brief Computes the matrix vector product with the matrix given by a Kronecker product of two matrices
  !! the difference with kron_matvec_full is that the matrices are diagonal and represented by vectors of diagonal elements.
  !! @see kron_matvec_full for the description of parameters
  !<
  SUBROUTINE kron_matvec_diag(A, B, f, g)
    REAL(cp), DIMENSION(:), INTENT(IN) :: A, B, f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    !local variables
    INTEGER :: nA, nB !number of elements of X
    INTEGER :: iA, i_start, i_end, n_predicted


    nA = SIZE(A)
    nB = SIZE(B)
    n_predicted = nA*nB
    IF( (SIZE(f)/=n_predicted).OR.(SIZE(g)/=n_predicted) )THEN
      CALL debug('Expecting data with following specification, based on the shape of A and B', tag=dALLWAYS)
      CALL debug(n_predicted, 'f and g of size :', tag=dALLWAYS)
      CALL debug('For debuging purpose, here are the SIZE of A and B', tag=dALLWAYS)
      CALL debug(SIZE(A), 'SIZE(A)', tag=dALLWAYS)
      CALL debug(SIZE(B), 'SIZE(B)', tag=dALLWAYS)
      CALL stop_program('stopped from kron_matvec_diag')
    END IF

    g=0.0_cp

    i_start = 1
    i_end   = nB
    DO iA = 1, nA
      g(i_start:i_end) = A(iA)*( B*f(i_start:i_end) )
      i_start = i_start + nB
      i_end   = i_end   + nB
    END DO
  END SUBROUTINE kron_matvec_diag

  SUBROUTINE kron_product_check_full(A, B, C)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: A, B, C
    !local variables
    INTEGER :: nrA, ncA, nrB, ncB!number of row of X(nrX), !number of column of X(ncX)

    nrA = SIZE(A,1)
    ncA = SIZE(A,2)
    nrB = SIZE(B,1)
    ncB = SIZE(B,2)
    IF( ( SIZE(C,1)/=nrA*nrB ).OR.( ( SIZE(C,2)/=ncA*ncB ) ) )THEN
      CALL debug('Expecting C with following specification, based on the shape of A and B', tag=dALLWAYS)
      CALL debug((/nrA*nrB, ncA*ncB/), 'expected SHAPE(C)', tag=dALLWAYS)
      CALL debug('Get the following, check and try aigain', tag=dALLWAYS)
      CALL debug(SHAPE(C), 'SHAPE(C)', tag=dALLWAYS)
      CALL debug('For debuging purpose, here are the shapes of A and B', tag=dALLWAYS)
      CALL debug(SHAPE(A), 'SHAPE(A)', tag=dALLWAYS)
      CALL debug(SHAPE(B), 'SHAPE(B)', tag=dALLWAYS)
      CALL stop_program('Bad shape for output matrix in kronecker product')
    END IF
  END SUBROUTINE kron_product_check_full

  SUBROUTINE kron_product_check_diag(A, B, C)
    REAL(cp), DIMENSION(:), INTENT(IN) :: A, B, C
    !local variables
    INTEGER :: nA, nB

    nA = SIZE(A)
    nB = SIZE(B)
    IF( SIZE(C)/=nA*nB )THEN
      CALL debug('Expecting C with following specification, based on the SIZE of A and B', tag=dALLWAYS)
      CALL debug(nA*nB, 'expected SIZE(C)', tag=dALLWAYS)
      CALL debug('Get the following, check and try aigain', tag=dALLWAYS)
      CALL debug(SIZE(C), 'SIZE(C)', tag=dALLWAYS)
      CALL debug('For debuging purpose, here are the SIZEs of A and B', tag=dALLWAYS)
      CALL debug(SIZE(A), 'SIZE(A)', tag=dALLWAYS)
      CALL debug(SIZE(B), 'SIZE(B)', tag=dALLWAYS)
      CALL stop_program('Bad SIZE for output matrix in diagonal kronecker product')
    END IF
  END SUBROUTINE kron_product_check_diag

  !> \brief Forms the Kronecker product of two maxtrix
  !! \param[in] A first matrix in the Kronecker product
  !! \param[in] B second matrix in the Kronecker product
  !! \param[out] C resulting matrix
  !<
  SUBROUTINE kron_product_full(A, B, C)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: A, B
    REAL(cp), DIMENSION(:,:), INTENT(OUT) :: C
    !local variables
    INTEGER :: nrA, ncA, nrB, ncB, nrC, ncC!number of row of X(nrX), !number of column of X(ncX)
    INTEGER :: iA, jA, jB, iC_start, iC_end, jC

    !checking the input parameters
    CALL kron_product_check(A, B, C)
    nrA = SIZE(A,1)
    ncA = SIZE(A,2)
    nrB = SIZE(B,1)
    ncB = SIZE(B,2)
    nrC = SIZE(C,1)
    ncC = SIZE(C,2)

    DO jA=1,ncA
      !computing a bloc of columns of C
      jC = (jA-1)*ncB + 1
      DO jB=1,ncB
        !computing a column of C
        iC_start = 1
        iC_end   = nrB
        DO iA=1,nrA
          C(ic_start:ic_end, jC) = A(iA,jA)*B(:,jB)
          iC_start = iC_start + nrB
          iC_end   = iC_end   + nrB
        END DO
        jC = jC + 1
      END DO
    END DO
  END SUBROUTINE kron_product_full

  !> \brief Forms the Kronecker product of two maxtrix
  !! the difference with kron_matvec_full is that the matrices are diagonal and represented by vectors of diagonal elements.
  !! @see kron_product_full for the description of parameters
  !<
  SUBROUTINE kron_product_diag(A, B, C)
    REAL(cp), DIMENSION(:), INTENT(IN) :: A, B
    REAL(cp), DIMENSION(:), INTENT(OUT) :: C
    !local variables
    INTEGER :: nA, nB
    INTEGER :: iA, iC_start, iC_end

    !checking the input parameters
    CALL kron_product_check(A, B, C)
    nA = SIZE(A)
    nB = SIZE(B)

    iC_start = 1
    iC_end   = nB
    DO iA=1,nA
      C(ic_start:ic_end) = A(iA)*B
      iC_start = iC_start + nB
      iC_end   = iC_end   + nB
    END DO
  END SUBROUTINE kron_product_diag

  !> \brief Checks the parameters for the application of the covariance matrix or its inverse
  !! @see cov_mv_2D for the description of the parameters
  !<
  SUBROUTINE cov_mv_check_2D(Ux, Dx, Uy, Dy, f, g)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy, f
    REAL(cp), DIMENSION(:), INTENT(IN) :: g
    !local variables
    INTEGER :: nx, ny, kx, ky, nf_predict

    nx = SIZE(Ux,1)
    ny = SIZE(Uy,1)
    kx = SIZE(Ux,2)
    ky = SIZE(Uy,2)
    nf_predict = nx*ny
    IF( (SIZE(Dx)/=kx).OR.(SIZE(Dy)/=ky).OR.(SIZE(f)/=nf_predict).OR.(SIZE(g)/=nf_predict) )THEN
      CALL debug('Expecting data with following specification, based on the shape of Ux and Uy', tag=dALLWAYS)
      CALL debug(kx, 'Dx of size :', tag=dALLWAYS)
      CALL debug(ky, 'Dy of size :', tag=dALLWAYS)
      CALL debug(nf_predict, 'f and g of size :', tag=dALLWAYS)
      CALL debug('Get the following, check and try aigain', tag=dALLWAYS)
      CALL debug(SIZE(Dx), 'SIZE(Dx)', tag=dALLWAYS)
      CALL debug(SIZE(Dy), 'SIZE(Dy)', tag=dALLWAYS)
      CALL debug(SIZE(f), 'SIZE(f)', tag=dALLWAYS)
      CALL debug(SIZE(g), 'SIZE(g)', tag=dALLWAYS)
      CALL debug('For debuging purpose, here are the shapes of Ux and Uy', tag=dALLWAYS)
      CALL debug(SHAPE(Ux), 'SHAPE(Ux)', tag=dALLWAYS)
      CALL debug(SHAPE(Uy), 'SHAPE(Uy)', tag=dALLWAYS)
      CALL stop_program('Non consistant input for the application of the covariance matrix or its inverse')
    END IF
  END SUBROUTINE cov_mv_check_2D

  !> \brief multiply a vector by covariance matrix, two physical dimensions problem
  !! param[in] Ux matrix whose columns are the leading eigenvalues vector of the covariance matrix Bx in the direction x, size nx \times kx
  !! param[in] Dx vector of leading eigenvalues in the direction x, size kx
  !! param[in] Uy matrix whose columns are the leading eigenvalues vector of the covariance matrix By in the direction y, size ny \times ky
  !! param[in] Dy vector of leading eigenvalues in the direction y, size ky
  !! param[in] f input vector of size nx*ny (size of the discretization grid)
  !! param[out] g output vector of size nx*ny
  !! \details
  !! computes g = Bf
  !! this routine assumes either :
  !! - the x-leading and and row major vectorization or
  !! - the y-leading and the column major vectorization
  !<
  SUBROUTINE cov_mv_2D(Ux, Dx, Uy, Dy, f, g)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy, f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    !local variables
    REAL(cp), DIMENSION( SIZE(Dx)*SIZE(Dy) ) :: t1, t2

    !checking the input parameters
    CALL cov_mv_check(Ux, Dx, Uy, Dy, f, g)

    CALL kron_matvec(Ux, Uy, f , t1, trans=.TRUE.)
    CALL kron_matvec(Dx, Dy, t1, t2)
    CALL kron_matvec(Ux, Uy, t2, g , trans=.FALSE.)
  END SUBROUTINE cov_mv_2D

  !> \brief multiplies a vector by the inverse of the covariance matrix, two physical dimensions problem
  !! param[in] Ux matrix whose columns are the leading eigenvalues vector of the covariance matrix Bx in the direction x, size nx \times kx
  !! param[in] Dx vector of leading eigenvalues in the direction x, size kx
  !! param[in] Uy matrix whose columns are the leading eigenvalues vector of the covariance matrix By in the direction y, size ny \times ky
  !! param[in] Dy vector of leading eigenvalues in the direction y, size ky
  !! param[in] f input vector of size nx*ny (size of the discretization grid)
  !! param[out] g output vector of size nx*ny
  !! \details
  !! computes g = B^-1 f
  !! this routine assumes either :
  !! - the x-leading and and row major vectorization or
  !! - the y-leading and the column major vectorization
  !<
  SUBROUTINE cov_inv_mv_2D(Ux, Dx, Uy, Dy, f, g)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy, f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    !local variables
    REAL(cp), DIMENSION(SIZE(Dx)) :: DxInv
    REAL(cp), DIMENSION(SIZE(Dy)) :: DyInv
    REAL(cp), DIMENSION( SIZE(Dx)*SIZE(Dy) ) :: t1, t2

    !checking the input parameters
    CALL cov_mv_check(Ux, Dx, Uy, Dy, f, g)

    DxInv = 1.0/Dx
    DyInv = 1.0/Dy
    CALL kron_matvec(Ux, Uy, f , t1, trans=.TRUE.)
    CALL kron_matvec(DxInv, DyInv, t1, t2)
    CALL kron_matvec(Ux, Uy, t2, g , trans=.FALSE.)
  END SUBROUTINE cov_inv_mv_2D

  !> \brief Checks the parameters for the application of the square root of the covariance matrix or its inverse
  !! @see cov_mv_2D for the description of the parameters
  !<
  SUBROUTINE cov_square_mv_check_2D(Ux, Dx, Uy, Dy, f, g, inv)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy, f
    REAL(cp), DIMENSION(:), INTENT(IN) :: g
    LOGICAL, OPTIONAL :: inv
    !local variables
    INTEGER :: nx, ny, kx, ky, nf_predict, ng_predict
    LOGICAL :: ll_inv

    IF( PRESENT(inv) )THEN
      ll_inv = inv
    ELSE
      ll_inv = .FALSE.
    END IF
    nx = SIZE(Ux,1)
    ny = SIZE(Uy,1)
    kx = SIZE(Ux,2)
    ky = SIZE(Uy,2)
    IF(ll_inv)THEN
      nf_predict = nx*ny
      ng_predict = kx*ky
    ELSE
      nf_predict = kx*ky
      ng_predict = nx*ny
    END IF
    IF( (SIZE(Dx)/=kx).OR.(SIZE(Dy)/=ky).OR.(SIZE(f)/=nf_predict).OR.(SIZE(g)/=ng_predict) )THEN
      CALL debug('Expecting data with following specification, based on the shape of Ux and Uy', tag=dALLWAYS)
      CALL debug(kx, 'Dx of size :', tag=dALLWAYS)
      CALL debug(ky, 'Dy of size :', tag=dALLWAYS)
      CALL debug(nf_predict, 'f of size :', tag=dALLWAYS)
      CALL debug(ng_predict, 'g of size :', tag=dALLWAYS)
      CALL debug('Get the following, check and try aigain', tag=dALLWAYS)
      CALL debug(SIZE(Dx), 'SIZE(Dx)', tag=dALLWAYS)
      CALL debug(SIZE(Dy), 'SIZE(Dy)', tag=dALLWAYS)
      CALL debug(SIZE(f), 'SIZE(f)', tag=dALLWAYS)
      CALL debug(SIZE(g), 'SIZE(g)', tag=dALLWAYS)
      CALL debug('For debuging purpose, here are the shapes of Ux and Uy', tag=dALLWAYS)
      CALL debug(SHAPE(Ux), 'SHAPE(Ux)', tag=dALLWAYS)
      CALL debug(SHAPE(Uy), 'SHAPE(Uy)', tag=dALLWAYS)
      IF(ll_inv) CALL debug('The purpose is to compute apply the inverse square root', tag=dALLWAYS)
      CALL stop_program('Non consistant input for the application of the covariance matrix or its inverse')
    END IF
  END SUBROUTINE cov_square_mv_check_2D

  !> \brief multiplies a vector by the square root of the covariance matrix, two physical dimensions problem
  !! param[in] Ux matrix whose columns are the leading eigenvalues vector of the covariance matrix Bx in the direction x, size nx \times kx
  !! param[in] Dx vector of leading eigenvalues in the direction x, size kx
  !! param[in] Uy matrix whose columns are the leading eigenvalues vector of the covariance matrix By in the direction y, size ny \times ky
  !! param[in] Dy vector of leading eigenvalues in the direction y, size ky
  !! param[in] f input vector of size nx*ny (size of the discretization grid)
  !! param[out] g output vector of size nx*ny
  !! \details
  !! computes g = B^0.5 f
  !! this routine assumes either :
  !! - the x-leading and and row major vectorization or
  !! - the y-leading and the column major vectorization
  !<
  SUBROUTINE cov_square_mv_2D(Ux, Dx, Uy, Dy, f, g)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy, f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    !local variables
    REAL(cp), DIMENSION(SIZE(Dx)) :: Dx05
    REAL(cp), DIMENSION(SIZE(Dy)) :: Dy05
    REAL(cp), DIMENSION( SIZE(Dx)*SIZE(Dy) ) :: t

    !checking the input parameters
    CALL cov_square_mv_check_2D(Ux, Dx, Uy, Dy, f, g, inv=.FALSE.)

    Dx05 = SQRT(Dx)
    Dy05 = SQRT(Dy)

    CALL kron_matvec(Dx05, Dy05, f, t)
    CALL kron_matvec(Ux, Uy, t, g , trans=.FALSE.)
  END SUBROUTINE cov_square_mv_2D

  !> adjoint subroutine, used mathmatical formulation of the adjoint with linear operators
  SUBROUTINE cov_square_mvb_2D(Ux, Dx, Uy, Dy, fb, gb)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy
    REAL(cp), DIMENSION(:), INTENT(INOUT) :: gb, fb
    !local variables
    REAL(cp), DIMENSION(SIZE(Dx)) :: Dx05
    REAL(cp), DIMENSION(SIZE(Dy)) :: Dy05
    REAL(cp), DIMENSION( SIZE(Dx)*SIZE(Dy) ) :: tb
    REAL(cp), DIMENSION( SIZE(fb) ) :: tmp

    !checking the input parameters
    CALL cov_square_mv_check_2D(Ux, Dx, Uy, Dy, fb, gb, inv=.FALSE.)
    !initialization

    Dx05 = SQRT(Dx)
    Dy05 = SQRT(Dy)

    CALL kron_matvec( Ux, Uy, gb, tb , trans=.TRUE. )!/!\optimised, knowing that tb is zero
    gb = 0.0_cp
    CALL kron_matvec( Dx05, Dy05, tb, tmp )! No need for transpose with diagonal square matrices
    fb = fb + tmp
    tb = 0.0_cp
  END SUBROUTINE cov_square_mvb_2D

  !> \brief multiplies a vector by the inverse of the square root of the covariance matrix, two physical dimensions problem
  !! param[in] Ux matrix whose columns are the leading eigenvalues vector of the covariance matrix Bx in the direction x, size nx \times kx
  !! param[in] Dx vector of leading eigenvalues in the direction x, size kx
  !! param[in] Uy matrix whose columns are the leading eigenvalues vector of the covariance matrix By in the direction y, size ny \times ky
  !! param[in] Dy vector of leading eigenvalues in the direction y, size ky
  !! param[in] f input vector of size nx*ny (size of the discretization grid)
  !! param[out] g output vector of size nx*ny
  !! \details
  !! computes g = B^-0.5 f
  !! this routine assumes either :
  !! - the x-leading and and row major vectorization or
  !! - the y-leading and the column major vectorization
  !<
  SUBROUTINE cov_square_inv_mv_2D(Ux, Dx, Uy, Dy, f, g)
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: Ux, Uy
    REAL(cp), DIMENSION(:), INTENT(IN)  :: Dx, Dy, f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    !local variables
    REAL(cp), DIMENSION(SIZE(Dx)) :: DxInv
    REAL(cp), DIMENSION(SIZE(Dy)) :: DyInv
    REAL(cp), DIMENSION( SIZE(Dx)*SIZE(Dy) ) :: t

    !checking the input parameters
    CALL cov_square_mv_check_2D(Ux, Dx, Uy, Dy, f, g, inv=.TRUE.)

    DxInv = SQRT(1.0/Dx)
    DyInv = SQRT(1.0/Dy)
    CALL kron_matvec(Ux, Uy, f, t , trans=.TRUE.)
    CALL kron_matvec(DxInv, DyInv, t, g)
  END SUBROUTINE cov_square_inv_mv_2D
END MODULE covariance
