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

  PUBLIC :: elliptic_mesh_generator, elliptic_mesh_input  ! Module interfaces
  PUBLIC :: domain_fitted_omesh  ! Procedural mesh utilities

  ! Meshing equation operators
  PRIVATE :: Meshing_Poisson2D, Meshing_Poisson2D_diag
  PRIVATE :: LinLaplace, LinLaplace_diag 

  ! Configuration Parameters
  CHARACTER(len=64), PRIVATE :: MESH_SOLVER
  LOGICAL, PRIVATE :: Linsolve_IC = .FALSE., Diffsmooth_IC = .FALSE.

  CONTAINS

  ! The elliptic mesher interface
  SUBROUTINE elliptic_mesh_generator( physical_coords, boundary_values, nlocal, tol, jlev_loc )
    USE elliptic_mod
    USE elliptic_vars
    USE sizes 
    USE util_mod 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT (INOUT) :: physical_coords
    REAL (pr), DIMENSION( 1:nlocal, 1:dim ), INTENT (INOUT) :: boundary_values 
    REAL(pr),                                INTENT (IN)    :: tol
    INTEGER,                                 INTENT (IN)    :: jlev_loc

    INTEGER, DIMENSION(dim) :: clip
    REAL (pr), DIMENSION(dim) :: scale_loc 

    INTEGER :: i

    LOGICAL, SAVE :: first_call = .TRUE. 

    IF ( dim .NE. 2 ) THEN
       IF ( par_rank .EQ. 0 ) PRINT *, 'nonlinear mesher only set up for 2D.  Exiting...'
       CALL parallel_finalize
       STOP
    END IF

    ! Use default of no clipping (due to Dirichlet BCs) and the natural nondimensional scale of 1.0
    clip(:) = 0
    scale_loc(:) = 1.0_pr
   
    IF ( first_call ) THEN  ! Solve a linear laplacian to set a smooth function as IC for the nonlinear elliptic mesh equations
      IF( par_rank .EQ. 0 )  PRINT *, ''; PRINT *, 'Setting up additional IC treatments...'
      IF ( Linsolve_IC ) THEN
        IF( par_rank .EQ. 0 )  PRINT *, 'Linear Laplacian solution...'
        CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , 1.0e-2_pr, nlocal, dim, clip, LinLaplace, LinLaplace_diag, METHOD=MESH_SOLVER, verb=1, FORCE_RECTILINEAR=.TRUE. )  !
        !CALL Linsolve (  physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , 1.0e-8_pr, nlocal, dim, clip, LinLaplace, LinLaplace_diag, SCL=scale_loc )
      END IF
      IF ( Diffsmooth_IC ) THEN 
        IF( par_rank .EQ. 0 )  PRINT *, 'Diffsmooth...'
        CALL diffsmooth ( physical_coords(1:nlocal,1:dim ), nlocal, dim, HIGH_ORDER, 01, 0, 0.5_pr, -0.1_pr, 10.0_pr, jlev_loc, jlev_loc, 1, .TRUE., FORCE_RECTILINEAR=.TRUE.)
      END IF
      IF( par_rank .EQ. 0 )  PRINT *, '...finished IC generation.'; PRINT *, ''
    END IF

    
    CALL NONLINEAR_SOLVER ( physical_coords(1:nlocal,1:dim ), boundary_values(:,1:dim) , tol, nlocal, dim, clip, Meshing_Poisson2D, Meshing_Poisson2D_diag, METHOD=MESH_SOLVER, verb=1, SCL=scale_loc, FORCE_RECTILINEAR=.TRUE. )  !

    IF ( par_rank .EQ. 0 ) WRITE(*,'(A,I,A)') 'Mesh generated for ', nwlt_global, ' points.'


    !! Clean up
    first_call = .FALSE.

  END SUBROUTINE elliptic_mesh_generator

  ! Read input file and configure the mesher 
  SUBROUTINE elliptic_mesh_input 
    USE input_file_reader
    IMPLICIT NONE

    WRITE(6,FMT='(A)') '********************************************************************'
    WRITE(6,FMT='(A)') '*  Inputs read by Elliptic Mesh Generator                          *'
    WRITE(6,FMT='(A)') '********************************************************************'

    Linsolve_IC = .FALSE.  
    CALL input_logical('Linsolve_IC', Linsolve_IC, 'default', '# Linsolve_IC: Use the solution of a linear Laplacian to generate smooth ICs for mesher')

    Diffsmooth_IC = .FALSE.  
    CALL input_logical('Diffsmooth_IC', Diffsmooth_IC, 'default', '# Diffsmooth_IC: Perform an initial smoothing upon the solutions prior to meshing')

    MESH_SOLVER="FAS"
    CALL input_string('MESH_SOLVER', MESH_SOLVER,'default','# MESH_SOLVER: Nonlinear solver to use for the meshing equations')

  END SUBROUTINE


  ! Set outer boundary condition for an O-mesh that is fitted to the computational domain 
  ! (O-mesh is mapped to rectilinear boundary).  The inner boundary (y-min) must be specified
  ! externally
  SUBROUTINE domain_fitted_omesh( BC_io, nlocal, ROUNDING_FACTOR )
    USE util_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (1:nlocal,1:dim), INTENT (INOUT)        :: BC_io 
    REAL (pr),                             INTENT (IN), OPTIONAL :: ROUNDING_FACTOR
   
    REAL (pr) :: factor_loc, min_axis, max_axis, x_rounded

    INTEGER :: ii

    INTEGER :: idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc


    ! o-mesh
    REAL (pr) :: perimeter, top_frac, side_frac, break1, break2, break3, slope
    REAL (pr), PARAMETER :: PI = 3.14159265358979323846_pr

    ! Sanity checking
    IF ( prd(1) .NE. 1 .AND. prd(2) .NE. 0 ) THEN
      IF( par_rank .EQ. 0) PRINT *, 'Specified mesh is incompatible with an O-Mesh mapping. Select Periodic-X and Non Periodic-Y.'
      RETURN
    END IF

    ! o-mesh parameters
    perimeter = 2.0_pr * ( ( xyzlimits(2,1) - xyzlimits(1,1) ) + ( xyzlimits(2,2) - xyzlimits(1,2) )  )
    top_frac = ( xyzlimits(2,1) - xyzlimits(1,1) ) / perimeter
    side_frac  = ( xyzlimits(2,2) - xyzlimits(1,2) ) / perimeter
    break1 = xyzlimits(1,1) + top_frac * (( xyzlimits(2,1) - xyzlimits(1,1) ) )
    break2 = break1 + side_frac * (( xyzlimits(2,1) - xyzlimits(1,1) ) )
    break3 = break2 + top_frac * (( xyzlimits(2,1) - xyzlimits(1,1) ) )

    ! Optional rounding factor for xmin and xmax boundaries
    factor_loc = 0.0_pr
    max_axis = 0.0_pr
    min_axis = 0.0_pr
    x_rounded = 0.0_pr
    IF( PRESENT( ROUNDING_FACTOR ) ) THEN
      x_rounded = 1.0_pr
      max_axis = 0.5_pr * ( xyzlimits(2,2) - xyzlimits(1,2) ) 
      min_axis = ROUNDING_FACTOR * max_axis 
      factor_loc = ROUNDING_FACTOR
      factor_loc = MAX( 0.0_pr, factor_loc )
    END IF

    ! Boundary Conditions
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO
    
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          
          IF(nloc > 0 ) THEN ! 2-D & 3-D cases

             ! O-mesh
             IF( face(2) .EQ. 1 ) THEN           ! Ymax : outer surface 
                DO ii = 1,nloc
                  IF( x( iloc(ii), 1 ) .LT. break1 ) THEN 
                    slope = ( xyzlimits(1,1) - xyzlimits(2,1) ) / ( break1 - xyzlimits(1,1) )
                    BC_io(iloc(ii),1) = slope * x( iloc(ii),1) + xyzlimits(1,1) - slope * break1
                    BC_io(iloc(ii),2) = xyzlimits(2,2)   
                  ELSE IF( x( iloc(ii), 1 ) .LT. break2  & 
                      .AND. x( iloc(ii), 1 ) .GE. break1 ) THEN 
                    slope = ( xyzlimits(2,2) - xyzlimits(1,2) ) / ( break1 - break2 ) 
                    BC_io(iloc(ii),1) = xyzlimits(1,1)   
                    BC_io(iloc(ii),2) = slope * x( iloc(ii),1) + xyzlimits(1,2) - slope * break2 
                    ! optional elliptise segment on x-sides
                    BC_io(iloc(ii),1) = BC_io(iloc(ii),1) &
                           + x_rounded * min_axis * COS( PI * ( BC_io(iloc(ii),2) -xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) + 0.5_pr * PI )
                    BC_io(iloc(ii),2) = ( 1.0_pr - x_rounded ) * BC_io(iloc(ii),2) &
                           + x_rounded * max_axis * SIN( PI * ( BC_io(iloc(ii),2) -xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) - 0.5_pr * PI ) &
                           + x_rounded * 0.5_pr * ( xyzlimits(2,2) + xyzlimits(1,2) )
                  ELSE IF( x( iloc(ii), 1 ) .LT. break3  & 
                      .AND. x( iloc(ii), 1 ) .GE. break2 ) THEN 
                    slope = ( xyzlimits(1,1) - xyzlimits(2,1) ) / ( break2 - break3 ) 
                    BC_io(iloc(ii),1) = slope * x( iloc(ii),1) + xyzlimits(2,1) - slope * break3
                    BC_io(iloc(ii),2) = xyzlimits(1,2) 
                  ELSE IF( x( iloc(ii), 1 ) .GE. break3 ) THEN 
                    slope = ( xyzlimits(1,2) - xyzlimits(2,2) ) / ( break3 - xyzlimits(2,1) ) 
                    BC_io(iloc(ii),1) = xyzlimits(2,1)
                    BC_io(iloc(ii),2) = slope * x( iloc(ii),1) + xyzlimits(1,2) - slope * break3
                    ! optional elliptise segment on x-sides
                    BC_io(iloc(ii),1) = BC_io(iloc(ii),1) &
                           + x_rounded * min_axis * COS( PI * ( BC_io(iloc(ii),2) -xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) - 0.5_pr * PI )
                    BC_io(iloc(ii),2) = ( 1.0_pr - x_rounded ) * BC_io(iloc(ii),2) &
                           + x_rounded * max_axis * SIN( PI * ( BC_io(iloc(ii),2) -xyzlimits(1,2) ) / ( xyzlimits(2,2) - xyzlimits(1,2) ) - 0.5_pr * PI ) &
                           + x_rounded * 0.5_pr * ( xyzlimits(2,2) + xyzlimits(1,2) )
                  END IF
                END DO
             END IF
          END IF
       END IF
    END DO

  END SUBROUTINE domain_fitted_omesh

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

    CALL c_diff_fast (ulocal, du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim, FORCE_RECTILINEAR=.TRUE.)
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

    CALL c_diff_fast (du_reshape(1:nlocal,1:dim*dim), du(1:dim*dim,1:nlocal,1:dim), d2u(1:dim*dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 10, dim*dim, 1, dim*dim, FORCE_RECTILINEAR=.TRUE.)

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
 
    ! BC standard approach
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


    CALL c_diff_diag ( du_diag, d2u_diag, jlev_loc, nlocal, meth, meth, 11, FORCE_RECTILINEAR=.TRUE.)
    CALL c_diff_fast (ulocal, du(1:dim,1:nlocal,1:dim), d2u(1:dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 11, dim, 1, dim, FORCE_RECTILINEAR=.TRUE.)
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

    CALL c_diff_fast (du_reshape(1:nlocal,1:dim*dim), duSECOND(1:dim*dim,1:nlocal,1:dim), d2uSECOND(1:dim*dim,1:nlocal,1:dim), jlev_loc, nlocal, meth, 10, dim*dim, 1, dim*dim, FORCE_RECTILINEAR=.TRUE.)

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



  FUNCTION LinLaplace (jlev_loc, ulocal, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: ulocal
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
   CALL c_diff_fast (ulocal, du, d2u, jlev_loc, nlocal, meth, 01, ne_local, 1, ne_local, FORCE_RECTILINEAR=.TRUE.)
    
    DO ie = 1, ne_local
       shift=(ie-1)*nlocal

       idim = 1
       LinLaplace(shift+1:shift+Nwlt_lev(jlev_loc,0)) = d2u( ie ,1:Nwlt_lev(jlev_loc,0),idim)
       DO idim = 2,dim
          LinLaplace(shift+1:shift+Nwlt_lev(jlev_loc,0)) = LinLaplace(shift+1:shift+Nwlt_lev(jlev_loc,0)) + &
               d2u(ie ,1:Nwlt_lev(jlev_loc,0),idim)
       END DO
       !--Boundary points

       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev_loc, nloc, iloc)
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( ANY( ABS( face(1:dim) ) .EQ. 1 )  ) THEN                                    ! Xmin face, entire face
                   LinLaplace(shift+iloc(1:nloc)) = ulocal(shift+iloc(1:nloc))    !Dirichlet conditions
                END IF
             END IF
          END IF
       END DO
    END DO


  END FUNCTION LinLaplace


  !FUNCTION LinLaplace_diag (jlev_loc, nlocal, ne_local, meth)
  FUNCTION LinLaplace_diag (jlev_loc, uio, nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev_loc, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: LinLaplace_diag

    INTEGER :: i, ii, ie, shift 
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc


    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       CALL c_diff_diag ( du, d2u, jlev_loc, nlocal, meth, meth, 11, FORCE_RECTILINEAR=.TRUE.)
       
       LinLaplace_diag(shift+1:shift+Nwlt_lev(jlev_loc,0)) = d2u(1:Nwlt_lev(jlev_loc,0),1)
       DO i=2,dim
          LinLaplace_diag(shift+1:shift+Nwlt_lev(jlev_loc,0)) = &
               LinLaplace_diag(shift+1:shift+Nwlt_lev(jlev_loc,0)) + d2u(1:Nwlt_lev(jlev_loc,0),i)
       END DO

       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

             CALL get_all_indices_by_face (face_type, jlev_loc, nloc, iloc)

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


