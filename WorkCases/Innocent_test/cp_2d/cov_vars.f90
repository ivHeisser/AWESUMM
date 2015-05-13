!> \file cov_vars.f90
!! \brief Module for covariance matrix variables; @see covariance.f90 for the decomposition of the covariance matrix
!! This module defines the variables representing the covariance matrix and the interface to apply the associated operators to a vector
!! @author Innocent Souopgui
!!
MODULE cov_vars
  USE general_constant
  USE general_tools
  USE covariance
IMPLICIT NONE
  PRIVATE
  INTEGER, PARAMETER :: default_ndim=-1
  REAL(cp), ALLOCATABLE, DIMENSION(:,:), SAVE :: Ux, Uy
  REAL(cp), ALLOCATABLE, DIMENSION(:), SAVE :: Dx, Dy

  INTEGER, SAVE :: im_ndim=default_ndim

  PUBLIC load_covariance, apply_cov, apply_cov_inv, apply_square_cov, apply_square_covb, apply_square_cov_inv, cov_nsv
CONTAINS

  !>\brief returns the number of singular values used to define the approximation of the covariance matrix; This is also the size of the changed state variable
  !! \param[in] [nctl] size of the control vector
  !! If a call to load_covariance has not been done before, the function returns nctl if it is provided, otherwise, the program is stopped.
  !<
  FUNCTION cov_nsv(nctl) RESULT(nsv)
    INTEGER, OPTIONAL, INTENT(IN) :: nctl
    !local variables
    INTEGER :: nsv

    SELECT CASE(im_ndim)
      CASE (1)
        nsv = SIZE(Dx)
      CASE (2)
        nsv = SIZE(Dx)*SIZE(Dy)
      CASE (default_ndim)!default value
        IF( PRESENT(nctl) )THEN
          nsv = nctl
        ELSE
          CALL stop_program( 'In cov_nsv, covarience operators not loaded and nctl not provided' )
        END IF
      CASE DEFAULT
        CALL stop_program( 'In cov_nsv, covariance operations are define only for 1D and 2D' )
    END SELECT
  END FUNCTION cov_nsv

  !> \brief Load the covariace matrix represented by its singular value decomposition
  !! \param[in] dir directory containing the data files
  !!
  !<
  SUBROUTINE load_covariance(dir, ndim, diag, Nx, Kx, Ny, Ky)
    CHARACTER(len=*), INTENT(IN)  :: dir
    INTEGER, INTENT(IN) :: ndim
    LOGICAL, INTENT(IN) :: diag
    INTEGER, INTENT(OUT), OPTIONAL :: Nx, Kx, Ny, Ky
    !local variables
    REAL(cp), ALLOCATABLE, DIMENSION(:,:) :: Tx, Ty
    INTEGER :: il_Nx, il_Kx, il_Ny, il_Ky, ibi

    CALL debug(0, ' load_covariance  ')
    IF(diag)THEN
      SELECT CASE(ndim)
        CASE (1)
          CALL readInfo(TRIM(dir)//'/U.dat', il_Nx, il_Kx)
          !dynamic allocation of memory
          ALLOCATE( Ux(il_Nx, Kx), Dx(il_Kx), Tx(il_Kx, 1)  )
          CALL readMatrix(TRIM(dir)//'/U.dat', Ux)
          CALL readMatrix(TRIM(dir)//'/D.dat', Tx)
          Dx = Tx(:,1)
        CASE (2)
          CALL readInfo(TRIM(dir)//'/Ux.dat', il_Nx, il_Kx)
          CALL readInfo(TRIM(dir)//'/Uy.dat', il_Ny, il_Ky)
          CALL debug(720, ' load_covariance  ')
          !dynamic allocation of memory
          ALLOCATE(&
              Ux(il_Nx, il_Kx), Dx(il_Kx), Tx(il_Kx, 1)&
            , Uy(il_Ny, il_Ky), Dy(il_Ky), Ty(il_Ky, 1)&
          )
          CALL debug(740, ' load_covariance  ')
          CALL readMatrix(TRIM(dir)//'/Ux.dat', Ux)
          CALL debug(750, ' load_covariance  ')
          CALL readMatrix(TRIM(dir)//'/Dx.dat', Tx)
          CALL debug(760, ' load_covariance  ')
          Dx = Tx(:,1)
          CALL debug(770, ' load_covariance  ')
          CALL readMatrix(TRIM(dir)//'/Uy.dat', Uy)
          CALL debug(780, ' load_covariance  ')
          CALL readMatrix(TRIM(dir)//'/Dy.dat', Ty)
          CALL debug(790, ' load_covariance  ')
          Dy = Ty( :,1 )
          CALL debug(800, ' load_covariance  ')
        CASE DEFAULT
          CALL stop_program( 'In load_covariance, covariance operations are define only for 1D and 2D' )
      END SELECT
    ELSE
      SELECT CASE(ndim)
        CASE (1)
          CALL readInfo(TRIM(dir)//'/U.dat', il_Nx, il_Kx)
          !dynamic allocation of memory
          ALLOCATE( Ux(il_Nx, Kx), Dx(il_Kx), Tx(il_Kx, il_Kx)  )
          CALL readMatrix(TRIM(dir)//'/U.dat', Ux)
          CALL readMatrix(TRIM(dir)//'/L.dat', Tx)
          DO ibi=1,il_Kx
            Dx(ibi) = Tx(ibi,ibi)
          END DO
        CASE (2)
          CALL readInfo(TRIM(dir)//'/Ux.dat', il_Nx, il_Kx)
          CALL readInfo(TRIM(dir)//'/Uy.dat', il_Ny, il_Ky)
          !dynamic allocation of memory
          ALLOCATE(&
              Ux(il_Nx, il_Kx), Dx(il_Kx), Tx(il_Kx, il_Kx)&
            , Uy(il_Ny, il_Ky), Dy(il_Ky), Ty(il_Ky, il_Ky)&
          )
          CALL readMatrix(TRIM(dir)//'/Ux.dat', Ux)
          CALL readMatrix(TRIM(dir)//'/Lx.dat', Tx)
          DO ibi=1,il_Kx
            Dx(ibi) = Tx(ibi,ibi)
          END DO

          CALL readMatrix(TRIM(dir)//'/Uy.dat', Uy)
          CALL debug(780, ' load_covariance  ')
          CALL readMatrix(TRIM(dir)//'/Ly.dat', Ty)
          CALL debug(790, ' load_covariance  ')
          DO ibi=1,il_Ky
            Dy(ibi) = Ty(ibi,ibi)
          END DO
          CALL debug(800, ' load_covariance  ')
        CASE DEFAULT
          CALL stop_program( 'In load_covariance, covariance operations are define only for 1D and 2D' )
      END SELECT
    END IF
    CALL debug(900, ' load_covariance  ')

    IF( PRESENT( Nx ) ) Nx = il_Nx
    IF( PRESENT( Kx ) ) Kx = il_Kx
    IF( PRESENT( Ny ) ) Ny = il_Ny
    IF( PRESENT( Ky ) ) Ky = il_Ky
    !!!!!
    im_ndim = ndim
    DEALLOCATE( Tx,Ty )
    CALL debug( 1000, ' load_covariance  ' )
  END SUBROUTINE load_covariance

  !> \brief applies the covariance matrix, g = Bf
  !! \param[in] f input vector
  !! \param[in] g output vector
  !! \param[in] [die] specify the behaviour of the program if the covariance matrix is not loaded. if TRUE, the program stops, otherwise g =f. The user should make sure that f and g have the same size.
  !<
  SUBROUTINE apply_cov(f, g, die)
    REAL(cp), DIMENSION(:), INTENT(IN)  :: f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    LOGICAL, OPTIONAL, INTENT(IN) :: die
    !local variables
    LOGICAL :: ll_die

    IF( PRESENT(die) )THEN
      ll_die = die
    ELSE
      ll_die = .TRUE.
    END IF

    SELECT CASE(im_ndim)
      CASE (1)
        CALL stop_program('apply_cov is not yed defined for 1D')
      CASE (2)
        CALL cov_mv(Ux, Dx, Uy, Dy, f, g)
      CASE (default_ndim)!default value
        IF(ll_die)THEN
          CALL stop_program('In apply_cov covariance matrix is not loaded')
        ELSE
          g=f
        END IF
    END SELECT
  END SUBROUTINE apply_cov

  !> \brief applies the inverse of covariance matrix, g = B^-1 f
  !! \param[in] f input vector
  !! \param[in] g output vector
  !! \param[in] [die] specify the behaviour of the program if the covariance matrix is not loaded. if TRUE, the program stops, otherwise g =f. The user should make sure that f and g have the same size.
  !<
  SUBROUTINE apply_cov_inv(f, g, die)
    REAL(cp), DIMENSION(:), INTENT(IN)  :: f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    LOGICAL, OPTIONAL, INTENT(IN) :: die
    !local variables
    LOGICAL :: ll_die

    IF( PRESENT(die) )THEN
      ll_die = die
    ELSE
      ll_die = .TRUE.
    END IF

    SELECT CASE(im_ndim)
      CASE (1)
        CALL stop_program('apply_cov_inv is not yed defined for 1D')
      CASE (2)
        CALL cov_inv_mv(Ux, Dx, Uy, Dy, f, g)
      CASE (default_ndim)!default value
        IF(ll_die)THEN
          CALL stop_program('In apply_cov covariance matrix is not loaded')
        ELSE
          g=f
        END IF
    END SELECT
  END SUBROUTINE apply_cov_inv

  !> \brief apply the square root of the covariance matrix to the vector f and result g
  !! \param[in] f input vector
  !! \param[in] g output vector
  !! \param[in] [die] specify the behaviour of the program if the covariance matrix is not loaded. if TRUE, the program stops, otherwise g =f, the user should make sure that f and g have the same size.
  !<
  SUBROUTINE apply_square_cov(f, g, die)
    REAL(cp), DIMENSION(:), INTENT(IN)  :: f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    LOGICAL, OPTIONAL, INTENT(IN) :: die
    !local variables
    LOGICAL :: ll_die

    IF( PRESENT(die) )THEN
      ll_die = die
    ELSE
      ll_die = .TRUE.
    END IF

    SELECT CASE(im_ndim)
      CASE (1)
        CALL stop_program('apply_square_cov is not yed defined for 1D')
      CASE (2)
        CALL cov_square_mv(Ux, Dx, Uy, Dy, f, g)
      CASE (default_ndim)!default value
        IF(ll_die)THEN
          CALL stop_program('In apply_cov covariance matrix is not loaded')
        ELSE
          g=f
        END IF
    END SELECT
  END SUBROUTINE apply_square_cov

  !> \brief apply the adjoint of the square root of the covariance matrix to the vector f and result g
  !! \param[in] f input vector
  !! \param[in] g output vector
  !! \param[in] [die] specify the behaviour of the program if the covariance matrix is not loaded. if TRUE, the program stops, otherwise g =f. The user should make sure that f and g have the same size.
  !<
  SUBROUTINE apply_square_covb(fb, gb, die)
    REAL(cp), DIMENSION(:), INTENT(INOUT)  :: fb
    REAL(cp), DIMENSION(:), INTENT(INOUT) :: gb
    LOGICAL, OPTIONAL, INTENT(IN) :: die
    !local variables
    LOGICAL :: ll_die

    IF( PRESENT(die) )THEN
      ll_die = die
    ELSE
      ll_die = .TRUE.
    END IF

    SELECT CASE(im_ndim)
      CASE (1)
        CALL stop_program('apply_square_cov is not yed defined for 1D')
      CASE (2)
        CALL cov_square_mvb(Ux, Dx, Uy, Dy, fb, gb)
      CASE (default_ndim)!default value
        IF(ll_die)THEN
          CALL stop_program('In apply_cov covariance matrix is not loaded')
        ELSE
          fb=fb+gb
          gb=0.0_cp
        END IF
    END SELECT
  END SUBROUTINE apply_square_covb

  !> \brief apply the inverse of the square root of the covariance matrix to the vector f and result g
  !! \param[in] f input vector
  !! \param[in] g output vector
  !! \param[in] [die] specify the behaviour of the program if the covariance matrix is not loaded. if TRUE, the program stops, otherwise g =f. The user should make sure that f and g have the same size.
  !<
  SUBROUTINE apply_square_cov_inv(f, g, die)
    REAL(cp), DIMENSION(:), INTENT(IN)  :: f
    REAL(cp), DIMENSION(:), INTENT(OUT) :: g
    LOGICAL, OPTIONAL, INTENT(IN) :: die
    !local variables
    LOGICAL :: ll_die

    IF( PRESENT(die) )THEN
      ll_die = die
    ELSE
      ll_die = .TRUE.
    END IF

    SELECT CASE(im_ndim)
      CASE (1)
        CALL stop_program('apply_square_cov_inv is not yed defined for 1D')
      CASE (2)
        CALL cov_square_inv_mv(Ux, Dx, Uy, Dy, f, g)
      CASE (default_ndim)!default value
        IF(ll_die)THEN
          CALL stop_program('In apply_cov covariance matrix is not loaded')
        ELSE
          g=f
        END IF
    END SELECT
  END SUBROUTINE apply_square_cov_inv

END MODULE cov_vars