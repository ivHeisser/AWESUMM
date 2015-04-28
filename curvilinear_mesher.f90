!*****************************************************
! A curvilinear meshing suite for structured AWCM
! grids
!*****************************************************

MODULE curvilinear_mesher
  use precision
  IMPLICIT NONE

  PUBLIC :: elliptic_mesh_generator

  PRIVATE :: Meshing_Poisson2D, Meshing_Poisson2D_diag

  ! The elliptic mesher interface
  SUBROUTINE elliptic_mesh_generator( computational_coords, physical_coords, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT(IN) ::computational_coords
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT(OUT) :: physical_coords


    physical_coords( 1:nlocal, 1:dim ) = computational_coords( 1:nlocal, 1:dim )

    CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), f(:,1:ne_local) , tol2, nlocal, dim, clip, Meshing_Poisson2D, Meshing_Poisson2D_diag,METHOD=PSOLVER,SCL=scl_u,verb=1 )  !


  END SUBROUTINE elliptic_mesh_generator

  FUNCTION Meshing_Poisson2D (jlev_loc, ulocal, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
    REAL (pr), DIMENSION (nlocal*ne_local) :: Meshing_Poisson

    INTEGER :: ie, shift, idim
    REAL (pr), DIMENSION (ne_local*ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,ne_local*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal)         :: alpha, beta, gam 

    CALL c_diff_fast (ulocal(1:nlocal,1:dim), du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim)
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


  FUNCTION Meshing_Poisson2D_diag (jlev,  nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Meshing_Poisson_diag
 
    REAL (pr), DIMENSION (MAX(ne,dim*dim),nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (MAX(ne,dim*dim),nlocal,dim) :: du_prev, d2u_prev
    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape_prev
    REAL (pr), DIMENSION (nlocal)         :: alpha, beta, gam 
    REAL (pr), DIMENSION (nlocal)         :: alpha_prev, beta_prev, gam_prev
    INTEGER :: ie, shift, idim
    REAL (pr), DIMENSION (ne  ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..

    CALL c_diff_fast (u_prev_timestep_loc(1:nlocal,1:ne), du_prev(1:ne,1:nlocal,1:dim), d2u_prev(1:ne,1:nlocal,1:dim), j_lev, nlocal, meth, 11, ne, 1, ne)
    alpha_prev(:) = du_prev(1,:,2)**2 + du_prev(2,:,2)**2
    beta_prev(:)  = du_prev(1,:,1)*du_prev(1,:,2) + du_prev(2,:,2)*du_prev(2,:,1)
    gam_prev(:)   = du_prev(1,:,1)**2 + du_prev(2,:,1)**2


    CALL c_diff_fast (u(1:nlocal,1:ne), du(1:ne,1:nlocal,1:dim), d2u(1:ne,1:nlocal,1:dim), j_lev, nlocal, meth, 11, ne, 1, ne)

    alpha(:) = 2.0_pr*du(1,:,2)*du_prev(1,:,2) + 2.0_pr*du(2,:,2)*du_prev(2,:,2)

    beta(:)  = du_prev(1,:,1)*du(1,:,2) + du(1,:,1)*du_prev(1,:,2) + &
                   + du_prev(2,:,1)*du(2,:,2) + du(2,:,1)*du_prev(2,:,2)
    gam(:)   = 2.0_pr*du_prev(1,:,1)*du(1,:,1) + 2.0_pr*du_prev(2,:,1)*du(2,:,1)


    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    user_Drhs(shift+1:shift+nlocal) = alpha(:)*d2u_prev(1,:,1) + alpha_prev(:)*d2u(1,:,1) + gam(:)*d2u_prev(1,:,2) + gam_prev(:)*d2u(1,:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    user_Drhs(shift+1:shift+nlocal) = alpha(:)*d2u_prev(2,:,1) + alpha_prev(:)*d2u(2,:,1) + gam(:)*d2u_prev(2,:,2) + gam_prev(:)*d2u(2,:,2) 

    ie = 1 
    shift = nlocal*(ie-1)
    ie = 2
    shift = nlocal*(ie-1)
    DO idim = 1,dim
       du_reshape(:,idim) = du(1,:,idim)
       du_reshape(:,idim+dim) = du(2,:,idim)
       du_reshape_prev(:,idim) = du_prev(1,:,idim)
       du_reshape_prev(:,idim+dim) = du_prev(2,:,idim)
    END DO

    CALL c_diff_fast (du_reshape(:,1:dim*dim), du(1:dim*dim,:,:), d2u(1:dim*dim,:,:), j_lev, nlocal, meth, 10, dim*dim, 1, dim*dim)
    CALL c_diff_fast (du_reshape_prev(:,1:dim*dim), du_prev(1:dim*dim,:,:), d2u_prev(1:dim*dim,:,:), j_lev, nlocal, meth, 10, dim*dim, 1, dim*dim)

    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    user_Drhs(shift+1:shift+nlocal) = user_Drhs(shift+1:shift+nlocal) &
                - 2.0_pr * beta_prev(:) * du(1,:,2) &
                - 2.0_pr * beta(:)      * du_prev(1,:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    user_Drhs(shift+1:shift+nlocal) = user_Drhs(shift+1:shift+nlocal) &
                - 2.0_pr * beta_prev(:) * du(1+dim,:,2) & 
                - 2.0_pr * beta(:)      * du_prev(1+dim,:,2) 


  END FUNCTION Meshing_Poisson2D_diag





  
END MODULE curvilinear_mesher


