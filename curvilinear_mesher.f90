!*****************************************************
! A curvilinear meshing suite for structured AWCM
! grids
!*****************************************************

MODULE curvilinear_mesher
  USE nonlinear
  USE parallel
  USE precision
  USE wlt_trns_util_mod
  IMPLICIT NONE

  PUBLIC :: elliptic_mesh_generator

  PRIVATE :: Meshing_Poisson2D, Meshing_Poisson2D_diag
  PRIVATE :: LinLaplace, LinLaplace_diag 
  PRIVATE :: Meshing_Poisson2D_diag_old ! TODO: remove

  CONTAINS

  ! The elliptic mesher interface
  SUBROUTINE elliptic_mesh_generator( physical_coords, boundary_values, nlocal, tol, jlev_loc, METHSOLVE )
    USE elliptic_mod
    USE elliptic_vars
    USE sizes 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT (INOUT)   :: physical_coords
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT (INOUT)    :: boundary_values 
    REAL(pr),                                INTENT (IN)    :: tol
    INTEGER,                                 INTENT (IN)    :: jlev_loc
    CHARACTER(len=*),                        INTENT(IN)     :: METHSOLVE 

    INTEGER, DIMENSION(dim) :: clip
    REAL (pr), DIMENSION(dim) :: scale_loc 

    LOGICAL, SAVE :: first_call = .TRUE. 

    IF ( dim .NE. 2 ) THEN
       IF ( par_rank .EQ. 0 ) PRINT *, 'nonlinear mesher only set up for 2D.  Exiting...'
       CALL parallel_finalize
       STOP
    END IF


    clip(:) = 0
    scale_loc(:) = 1.0_pr
   
    IF ( first_call ) THEN  ! Solve a linear laplacian to set a smooth function as IC for the nonlinear elliptic mesh equations
      IF( par_rank .EQ. 0 )  PRINT *, 'Initial linear solve to generate a smooth IC for meshing equation...'
  !    CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , 1.0e-2_pr, nlocal, dim, clip, LinLaplace, LinLaplace_diag, METHOD=METHSOLVE, verb=1 )  !
      
      !CALL Linsolve (  physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , 1.0e-8_pr, nlocal, dim, clip, LinLaplace, LinLaplace_diag, SCL=scale_loc )

      IF( par_rank .EQ. 0 )  PRINT *, '...finished IC generation.'

    END IF

    
    CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , tol, nlocal, dim, clip, Meshing_Poisson2D, Meshing_Poisson2D_diag, METHOD=METHSOLVE, verb=1, SCL=scale_loc )  !
    !CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , tol, nlocal, dim, clip, LinLaplace, LinLaplace_diag, METHOD=METHSOLVE, verb=1 )  !

    IF ( par_rank .EQ. 0 ) WRITE(*,'(A,I,A)') 'Mesh generated for ', nwlt_global, ' points.'


    first_call = .FALSE.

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

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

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

    ! Boundary Conditions
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO
    
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, jlev_loc, nloc, iloc)
          
          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             DO ie = 1,dim
                shift = nlocal*(ie-1)
                IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                                    ! Xmin face, entire face
                   Meshing_Poisson2D(shift+iloc(1:nloc)) = ulocal(shift+iloc(1:nloc))                !Dirichlet conditions
                END IF
             END DO
          END IF
       END IF
    END DO


  END FUNCTION Meshing_Poisson2D

  FUNCTION Meshing_Poisson2D_diag (jlev_loc, ulocal, nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Meshing_Poisson2D_diag
 
    REAL (pr), DIMENSION (nlocal)         :: alpha, beta, gam 

    REAL (pr), DIMENSION (dim,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (MAX(ne_local,dim*dim),nlocal,dim) :: duSECOND, d2uSECOND
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape_prev

    INTEGER :: ie, shift, idim

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc


    CALL c_diff_diag ( du_diag, d2u_diag, jlev_loc, nlocal, meth, meth, 11)
    CALL c_diff_fast (ulocal, du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim)
    alpha(:) = du(1,:,2)**2 + du(2,:,2)**2
    beta(:)  = du(1,:,1)*du(1,:,2) + du(2,:,2)*du(2,:,1)
    gam(:)   = du(1,:,1)**2 + du(2,:,1)**2

    !Find better way to do this!! du_dummy with no storage..
    ! TODO: missing term for -2*beta*u_x_y    
    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = alpha(:)*d2u_diag(:,1) + gam(:)*d2u_diag(:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) =  alpha(:)*d2u_diag(:,1) + gam(:)*d2u_diag(:,2) 

    DO idim = 1,dim
       du_reshape(:,idim) = du(1,:,idim)
       du_reshape(:,idim+dim) = du(2,:,idim)
    END DO

    CALL c_diff_fast (du_reshape(1:nlocal,1:dim*dim), duSECOND(1:dim*dim,1:nlocal,1:dim), d2uSECOND(1:dim*dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 10, dim*dim, 1, dim*dim)

    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = Meshing_Poisson2D_diag(shift+1:shift+nlocal) &
                                           + 2.0_pr * du(1,:,1) * d2u(1,:,1) * du_diag(:,1) &
                                           + 2.0_pr * du(1,:,2) * d2u(1,:,2) * du_diag(:,2) &
                                           - 2.0_pr * duSECOND(1,:,2) * ( du(1,:,1) * du_diag(:,2) + du(1,:,2) * du_diag(:,1) ) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag(shift+1:shift+nlocal) = Meshing_Poisson2D_diag(shift+1:shift+nlocal) &
                                           + 2.0_pr * du(2,:,1) * d2u(2,:,1) * du_diag(:,1) &
                                           + 2.0_pr * du(2,:,2) * d2u(2,:,2) * du_diag(:,2) &
                                           - 2.0_pr * duSECOND(1,:,2) * ( du(1,:,1) * du_diag(:,2) + du(1,:,2) * du_diag(:,1) ) 




    ! Boundary Conditions
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, jlev_loc, nloc, iloc)
          
          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             DO ie = 1,dim
                shift = nlocal*(ie-1)
                IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                                    ! Xmin face, entire face
                   Meshing_Poisson2D_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                END IF
             END DO
          END IF
       END IF
    END DO


  END FUNCTION Meshing_Poisson2D_diag

  FUNCTION Meshing_Poisson2D_diag_old (jlev_loc, ulocal, nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Meshing_Poisson2D_diag_old
 
    REAL (pr), DIMENSION (dim,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (MAX(ne_local,dim*dim),nlocal,dim) :: duSECOND, d2uSECOND
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape
    REAL (pr), DIMENSION (nlocal,dim*dim) :: du_reshape_prev

    INTEGER :: ie, shift, idim

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc


    CALL c_diff_diag ( du_diag, d2u_diag, jlev_loc, nlocal, meth, meth, 11)

    !Find better way to do this!! du_dummy with no storage..
    CALL c_diff_fast ( ulocal, du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim )
    
    ! X
    ie = 1 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag_old(shift+1:shift+nlocal) = 2.0_pr * du(1,:,2) * du_diag(:,2) * d2u(1,:,1)+du(1,:,2)**2 *d2u_diag(:,1)  &
                                                   + du(2,:,2)**2 * d2u_diag(:,1) &
                                                   + 2.0_pr*du(1,:,1)*du_diag(:,1)*d2u(1,:,2) + du(1,:,1)**2*d2u_diag(:,2) &
                                                   + du(2,:,1)**2*d2u_diag(:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag_old(shift+1:shift+nlocal) = du(1,:,2)**2*d2u_diag(:,1) &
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
    Meshing_Poisson2D_diag_old(shift+1:shift+nlocal) = Meshing_Poisson2D_diag_old(shift+1:shift+nlocal) &
                - 2.0_pr * du_diag(:,1)*du(1,:,2) * duSECOND(1,:,2) & 
                - 2.0_pr * du(1,:,1)*du_diag(:,2) * duSECOND(1,:,2) &
                - 2.0_pr * du(1,:,1)*du(1,:,2) * d2u_diag(:,2) &
                - 2.0_pr * du(2,:,2)*du(2,:,1) * d2u_diag(:,2) 

    ! Y
    ie = 2 
    shift = nlocal*(ie-1)
    Meshing_Poisson2D_diag_old(shift+1:shift+nlocal) = Meshing_Poisson2D_diag_old(shift+1:shift+nlocal) &
                - 2.0_pr *du(1,:,1)*du(1,:,2) * d2u_diag(:,2) & 
                - 2.0_pr * du_diag(:,2)*du(2,:,1)* duSECOND(1+dim,:,2) &
                - 2.0_pr * du(2,:,2)*du_diag(:,1)* duSECOND(1+dim,:,2) &
                - 2.0_pr * du(2,:,2)*du(2,:,1)* d2u_diag(:,2) 




    ! Boundary Conditions
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, jlev_loc, nloc, iloc)
          
          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             DO ie = 1,dim
                shift = nlocal*(ie-1)
                IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                                    ! Xmin face, entire face
                   Meshing_Poisson2D_diag_old(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                END IF
             END DO
          END IF
       END IF
    END DO


  END FUNCTION Meshing_Poisson2D_diag_old



  FUNCTION LinLaplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: LinLaplace

    INTEGER :: i, ii, ie, shift, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

   !
   ! Find 2nd deriviative of u. 
   !
   CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)
    
    DO ie = 1, ne_local
       shift=(ie-1)*nlocal

       idim = 1
       LinLaplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u( ie ,1:Nwlt_lev(jlev,0),idim)
       DO idim = 2,dim
          LinLaplace(shift+1:shift+Nwlt_lev(jlev,0)) = LinLaplace(shift+1:shift+Nwlt_lev(jlev,0)) + &
               d2u(ie ,1:Nwlt_lev(jlev,0),idim)
       END DO

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                                    ! Xmin face, entire face
                   LinLaplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
                END IF
             END IF
          END IF
       END DO
    END DO


  END FUNCTION LinLaplace

  FUNCTION LinLaplace_diag (jlev, nlocal, ne_local, meth)
  !FUNCTION LinLaplace_diag (jlev, uio, nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    !REAL (pr), DIMENSION (1:nlocal*ne_local), INTENT(INOUT):: uio 
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: LinLaplace_diag

    INTEGER :: i, ii, ie, shift 
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc


    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 11)
       
       LinLaplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),1)
       DO i=2,dim
          LinLaplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
               LinLaplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) + d2u(1:Nwlt_lev(jlev,0),i)
       END DO


       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)

             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                                    ! Xmin face, entire face
                   LinLaplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                END IF
             END IF
          END IF
       END DO

    END DO

  END FUNCTION LinLaplace_diag
  
END MODULE curvilinear_mesher


