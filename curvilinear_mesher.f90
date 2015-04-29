!*****************************************************
! A curvilinear meshing suite for structured AWCM
! grids
!*****************************************************

MODULE curvilinear_mesher
  use parallel
  use precision
  use nonlinear
  IMPLICIT NONE

  PUBLIC :: elliptic_mesh_generator

  PRIVATE :: Meshing_Poisson2D, Meshing_Poisson2D_diag

  CONTAINS

  ! The elliptic mesher interface
  SUBROUTINE elliptic_mesh_generator( computational_coords, physical_coords, nlocal, tol2, clip )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT(IN)     ::computational_coords
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT(OUT)    :: physical_coords
    INTEGER, DIMENSION(dim),                 INTENT (INOUT) :: clip
    REAL(pr),                                INTENT (IN)    :: tol2
    
    REAL (pr), DIMENSION(1:nlocal, 1:dim) :: f

    IF ( dim .NE. 2 ) THEN
       IF ( par_rank .EQ. 0 ) PRINT *, 'nonlinear mesher only set up for 2D.  Exiting...'
       STOP
    END IF

    physical_coords( 1:nlocal, 1:dim ) = computational_coords( 1:nlocal, 1:dim )


    f(:,:) = 0.0_pr
    CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), f(:,1:dim) , tol2, nlocal, dim, clip, Meshing_Poisson2D, Meshing_Poisson2D_diag, verb=1 )  !


  END SUBROUTINE elliptic_mesh_generator

  FUNCTION Meshing_Poisson2D (jlev_loc, ulocal, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
    REAL (pr), DIMENSION (nlocal*ne_local) :: Meshing_Poisson2D

    INTEGER :: ie, shift, idim
    REAL (pr), DIMENSION (ne_local*ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,ne_local*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal)         :: alpha, beta, gam 

    CALL c_diff_fast (ulocal, du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim)
    alpha(:) = du(1,:,2)**2 + du(2,:,2)**2
    beta(:)  = du(1,:,1)*du(1,:,2) + du(2,:,2)*du(2,:,1)
    gam(:)   = du(1,:,1)**2 + du(2,:,1)**2
    
    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D(shift+1:shift+nlocal) = alpha(:)*d2u(1,:,1) + gam(:)*d2u(1,:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D(shift+1:shift+nlocal) = alpha(:)*d2u(2,:,1) + gam(:)*d2u(2,:,2) 

    DO idim = 1,dim
       du_reshape(:,idim) = du(1,:,idim)
       du_reshape(:,idim+dim) = du(2,:,idim)
    END DO

    CALL c_diff_fast (du_reshape(1:nlocal,1:dim*dim), du(1:dim*dim,1:nlocal,1:dim), d2u(1:dim*dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 10, dim*dim, 1, dim*dim)

    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D(shift+1:shift+nlocal) = Meshing_Poisson2D(shift+1:shift+nlocal) &
                - 2.0_pr * beta(:) * du(1,:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D(shift+1:shift+nlocal) = Meshing_Poisson2D(shift+1:shift+nlocal) &
                - 2.0_pr * beta(:) * du(1+dim,:,2) 


  END FUNCTION Meshing_Poisson2D


  FUNCTION Meshing_Poisson2D_diag (jlev_loc, ulocal, nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Meshing_Poisson2D_diag
 
    REAL (pr), DIMENSION (dim,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (MAX(ne_local,dim*dim),nlocal,dim) :: duSECOND, d2uSECOND
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape_prev

    INTEGER :: ie, shift, idim


    CALL c_diff_diag ( du_diag, d2u_diag, jlev_loc, nlocal, meth, meth, 11)

    !Find batter way to do this!! du_dummy with no storage..
    CALL c_diff_fast ( ulocal, du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim )
    
    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = 2.0_pr * du(1,:,2) * du_diag(:,2) * d2u(1,:,1)+du(1,:,2)**2 *d2u_diag(:,1)  &
                                                   + du(2,:,2)**2 * d2u_diag(:,1) &
                                                   + 2.0_pr*du(1,:,1)*du_diag(:,1)*d2u(1,:,2) + du(1,:,1)**2*d2u_diag(:,2) &
                                                   + du(2,:,1)**2*d2u_diag(:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = du(1,:,2)**2*d2u_diag(:,1) &
                                              + 2.0_pr * du(2,:,2) * du_diag(:,2) * d2u(2,:,1) + du(2,:,2)**2 * d2u_diag(:,1) & 
                                              + du(1,:,1)**2*d2u_diag(:,2) & 
                                              + du(2,:,1)*du_diag(:,1)*d2u(2,:,2)  + du(2,:,1)**2*d2u_diag(:,2)  

    DO idim = 1,dim
       du_reshape(:,idim) = du(1,:,idim)
       du_reshape(:,idim+dim) = du(2,:,idim)
    END DO

    CALL c_diff_fast (du_reshape(1:nlocal,1:dim*dim), duSECOND(1:dim*dim,1:nlocal,1:dim), d2uSECOND(1:dim*dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 10, dim*dim, 1, dim*dim)

    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = Meshing_Poisson2D_diag(shift+1:shift+nlocal) &
                - 2.0_pr * du_diag(:,1)*du(1,:,2) * duSECOND(1,:,2) & 
                - 2.0_pr * du(1,:,1)*du_diag(:,2) * duSECOND(1,:,2) &
                - 2.0_pr * du(1,:,1)*du(1,:,2) * d2u_diag(:,2) &
                - 2.0_pr * du(2,:,2)*du(2,:,1) * d2u_diag(:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = Meshing_Poisson2D_diag(shift+1:shift+nlocal) &
                - 2.0_pr *du(1,:,1)*du(1,:,2) * d2u_diag(:,2) & 
                - 2.0_pr * du_diag(:,2)*du(2,:,1)* duSECOND(1+dim,:,2) &
                - 2.0_pr * du(2,:,2)*du_diag(:,1)* duSECOND(1+dim,:,2) &
                - 2.0_pr * du(2,:,2)*du(2,:,1)* d2u_diag(:,2) 



  END FUNCTION Meshing_Poisson2D_diag





  
END MODULE curvilinear_mesher


