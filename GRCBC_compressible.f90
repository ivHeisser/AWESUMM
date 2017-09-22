MODULE GRCBC_compressible
  !
  ! GRCBC (Generalized relaxation charatersitics boundary conditions - Equation (16) in Pirozzoli and Colonius JCP 248 (2013) 109–126) for compressible N-S equations along with URANS turbulence models
  ! Tallahassee, September 2017
  ! 
  USE precision
  USE wlt_trns_mod
  USE wlt_trns_util_mod 
  USE wlt_trns_vars
  USE pde
  USE variable_mapping 
  USE share_consts
  USE share_kry
  USE sizes
  USE util_mod
  USE vector_util_mod
  USE parallel
  USE equations_compressible  
  USE URANS_compressible  
  USE curvilinear
  USE curvilinear_mesh !physical coordinates
  USE field !u
  USE error_handling 
  IMPLICIT NONE

  PUBLIC :: &
    GRCBC_read_input, &
    GRCBC_rhs, &
    GRCBC_Drhs, &
    GRCBC_Drhs_diag, &
    !setup_GRCBC, &
    GRCBC_cal_cfl

  PRIVATE :: & 
    interpolate_bnd_coords, &
    Rx_func

  ! These arrays need to be set up if GRCBC is going to be used
  INTEGER, PUBLIC :: n_profiles ! Number of points of the non-uniform inflow boundary profiles
  REAL (pr), DIMENSION(:,:,:), ALLOCATABLE, PUBLIC :: bnd_profiles ! Non-uniform inflow boundary profiles - defined in the user case file either analytically or numerically (e.g. from data files)
  REAL (pr), DIMENSION(:,:),     ALLOCATABLE, PUBLIC :: uni_profiles ! Uniform inflow/outflow boundary profiles -- defined in the user case file

  LOGICAL, PROTECTED :: use_grcbc

  INTEGER, PRIVATE :: x_dir ! index of stream-wise direction

  !REAL (pr), PRIVATE :: &
  !  coeff_damping, &    ! Damping coefficients (1/timescale) for min/max, direction, variable
  !  coeff_convect       ! Convective coefficients (nondimensional velocity) for min/max, direction, variable


CONTAINS

  SUBROUTINE  GRCBC_read_input()
    USE input_file_reader
    IMPLICIT NONE
    REAL (pr), DIMENSION(2*dim) :: zone_input  ! Temporary storage for parsing inputting zone thickness
    INTEGER :: idim, shift

    use_grcbc = .FALSE.
    call input_logical ('use_grcbc',use_grcbc,'default', 'use_grcbc: use generalized relaxation characteristics boundary conditions')
   
    IF ( use_grcbc ) THEN 
      call input_integer('x_dir',x_dir,'stop',' x_dir: index of the stream-wise direction')
      IF( x_dir .NE. 1) CALL error('Currently GRCBC is ONLY set up for the case that the stream-wise direction is in the x-direction, requires modification')
    END IF


  END SUBROUTINE  GRCBC_read_input

  ! Set up the GRCBC 
  SUBROUTINE setup_grcbc(n_profiles)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_profiles

    IF( n_integrated .LE. 0 .OR. n_var .LE. 0 ) CALL error('Cannot set up GRCBC, since there are no variables or integrated equations set up.  Try calling after setup_mapping')

    IF ( use_grcbc ) THEN
      IF( ALLOCATED(bnd_profiles) ) DEALLOCATE( bnd_profiles )
      ALLOCATE( bnd_profiles(1:n_profiles,1:2,1:n_integrated) ) ! 2nd index - 1: y coords 2: variables
      bnd_profiles = 0.0_pr 

      IF( ALLOCATED(uni_profiles) ) DEALLOCATE( uni_profiles )
      ALLOCATE( uni_profiles(1:n_integrated,1:2) ) ! 2nd index - 1: inflow values 2: outflow values
      uni_profiles = 0.0_pr
    END IF

  END SUBROUTINE setup_grcbc


  ! Replace inviscid flux RHS terms with their incoming and outgoing parts
  SUBROUTINE  GRCBC_rhs( rhs_loc, u_int_loc, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_int_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs_loc
    INTEGER, INTENT(IN) :: meth 

    INTEGER :: i, j, l, ie, shift, tempintd, jshift
    REAL (pr), DIMENSION (n_integrated,nwlt,dim) :: du, d2u, dv
    REAL (pr), DIMENSION (nwlt,n_integrated) :: F1 ! stream-wise inviscid flux
    REAL (pr), DIMENSION (nwlt,n_integrated) :: v  ! primitive variables - rho, u_i, p, nu_tilde
    REAL (pr) :: delta_inv
    REAL (pr), DIMENSION (nwlt) :: p, sos
    REAL (pr), DIMENSION (nwlt,3) :: props
    REAL (pr), DIMENSION (n_integrated,n_integrated) :: Rx !Right eigenvectors matrix of Jacobian matrix dF_i1/d(u_int_loc)
    REAL (pr), DIMENSION (n_integrated) :: Lout !Amplitude time variations of the outgoing characteristic waves - Equation (8) in Pirozzoli and Colonius (2013)
    REAL (pr), DIMENSION (n_integrated) :: Lin  !Amplitude time variations of the incoming characteristic waves - Equation (8) in Pirozzoli and Colonius (2013)
    REAL (pr), DIMENSION (n_integrated) :: Ltotal    !Lout + Lin
    REAL (pr), DIMENSION (n_integrated) :: vg   !Exterior values for primitive variables associated with a particular boundary point
    REAL (pr), DIMENSION (n_integrated) :: tmp_arr 

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER :: wlt_type, k, j_df, imin, i_bnd
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    ! ============= SANITY CHECKS =======================================
    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the GRCBC module is not set up for multiple species, requires modification'
       STOP
    END IF 
    IF( sgsmodel > 0 .AND. sgsmodel /= compressible_SA ) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the GRCBC module is not set up for sgs models other than the S-A model, requires modification'
       STOP
    END IF 
    !===================================================================


    v(:,n_den) = u_int_loc(:,n_den) ! rho
    DO i = 1, dim
       v(:,n_mom(i)) = u_int_loc(:,n_mom(i)) / u_int_loc(:,n_den) ! u_i
    END DO
    props(:,1) = cp_in(Nspec) !cp_Nspec
    props(:,2) = R_in(Nspec) !R_Nspec
    p(:) = (u_int_loc(:,n_eng)-0.5_pr*SUM(u_int_loc(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_int_loc(:,n_den))/(props(:,1)/props(:,2)-1.0_pr)  !pressure u(:,n_prs) * F_compress
    v(:,n_eng) = p(:)  

    IF( sgsmodel == compressible_SA ) THEN
      v(:,n_var_MT) = u_int_loc(:,n_var_MT) / u_int_loc(:,n_den) ! nu_tilde
    END IF

    !Inviscid flux in x direction
    F1(:,:) = 0.0_pr
    F1(:,n_den) = F1(:,n_den) + u_int_loc(:,n_mom(1)) ! rho*u_1
    DO i = 1, dim
      F1(:,n_mom(i)) = F1(:,n_mom(i)) + u_int_loc(:,n_mom(i))*v(:,1) ! rho*u_i*u_1
    END DO
    F1(:,n_mom(1)) = F1(:,n_mom(1)) + p(:) ! rho*u_i^2+p
    F1(:,n_eng) = F1(:,n_eng) + ( u_int_loc(:,n_eng) + p(:) )*v(:,1) ! (rho*e+p)*u_1

    IF( sgsmodel == compressible_SA ) THEN
      F1(:,n_var_MT) = F1(:,n_var_MT) + u_int_loc(:,n_var_MT)*v(:,1) !mu_tilde*u_1
    END IF

    CALL c_diff_fast(F1(:,1:n_integrated), du(1:n_integrated,:,:), d2u(1:n_integrated,:,:), j_lev, nwlt, meth, 10, n_integrated, 1, n_integrated)  ! du(i,:,k)=dF_i1/dx_k

    !Differencing for outgoing waves - using interior grid points
    CALL c_diff_fast(v(:,1:n_integrated), dv(1:n_integrated,:,:), d2u(1:n_integrated,:,:), j_lev, nwlt, meth, 10, n_integrated, 1, n_integrated)  ! dv(i,:,k)=dv_i/dx_k

    ! Calculating speed of sound 
    sos(:) = calc_speed_of_sound( u_int_loc, nwlt, n_integrated )

    CALL get_all_local_h (h_arr)

    IF (dim .GE. 2) THEN
       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow
              IF(prd(1) .EQ. 0 ) THEN
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                         Lout = 0.0_pr
                         Lin = 0.0_pr
                         !Constructing L from Equation (A.16) in Lodato et al. JCP 227 (2008) 5105–5143.
                         !Constructing Lout needed for inflow
                         Lout(n_den)    = (v(i_bnd,n_mom(1))-sos(i_bnd)) * (dv(n_eng,i_bnd,1) - v(i_bnd,n_den)*sos(i_bnd)*dv(n_mom(1),i_bnd,1))

                         imin = MINLOC(ABS(u(i_bnd,n_map(2)) - bnd_profiles(1:n_profiles,1,n_mom(1))), DIM = 1) 
                         DO i=1, dim
                           vg(n_mom(i)) = interpolate_bnd_coords(imin, n_profiles, bnd_profiles(1:n_profiles,1:2,n_mom(i)), u(i_bnd,n_map(2)))
                         END DO
                         IF( sgsmodel == compressible_SA ) THEN
                           imin = MINLOC(ABS(u(i_bnd, n_map(2)) - bnd_profiles(1:n_profiles,1,n_var_MT)), DIM = 1) 
                           vg(n_var_MT) = interpolate_bnd_coords(imin, n_profiles, bnd_profiles(1:n_profiles,1:2,n_var_MT), u(i_bnd, n_map(2)))
                         END IF
                         vg(n_den) = uni_profiles(n_den,1)
                         vg(n_eng) = uni_profiles(n_eng,1)*F_compress

                         IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
                           delta_inv = SQRT( SUM(curvilinear_jacobian(1,1:dim,i_bnd)**2, DIM=1 ) )/h_arr(1,i_bnd)
                         ELSE 
                           delta_inv = 1.0_pr/h_arr(1,i_bnd)
                         END IF

                         !Constructing Lin needed for inflow
                         Lin(n_mom(1)) = (v(i_bnd,n_mom(1)))            * (sos(i_bnd)**2*(v(i_bnd,n_den)-vg(n_den))*delta_inv - (v(i_bnd,n_eng)-vg(n_eng))*delta_inv)
                         !Lin(n_mom(1)) = (v(i_bnd,n_mom(1)))            * ( - (v(i_bnd,n_eng)-vg(n_eng))*delta_inv)
                         DO i = 2,dim
                         Lin(n_mom(i)) = (v(i_bnd,n_mom(1)))            * ((v(i_bnd,n_mom(i))-vg(n_mom(i)))*delta_inv)
                         END DO
                         Lin(n_eng)    = (v(i_bnd,n_mom(1))+sos(i_bnd)) * ((v(i_bnd,n_eng)-vg(n_eng))*delta_inv + v(i_bnd,n_den)*sos(i_bnd)*(v(i_bnd,n_mom(1))-vg(n_mom(1)))*delta_inv)
                         IF( sgsmodel == compressible_SA ) THEN
                         Lin(n_var_MT) = (v(i_bnd,n_mom(1)))            * ((v(i_bnd,n_var_MT)-vg(n_var_MT))*delta_inv)
                         END IF 

                         Ltotal = Lout + Lin
                         
                         !Constructing Rx
                         Rx = Rx_func(v(i_bnd,1:n_integrated),sos(i_bnd))
                         tmp_arr = MATMUL (Rx(1:n_integrated,1:n_integrated),Ltotal(1:n_integrated))

                         DO i = 1, n_integrated 
                            shift=(i-1)*nwlt
                            rhs_loc(shift+i_bnd) = rhs_loc(shift+i_bnd) + du(i,i_bnd,1) - tmp_arr(i)  ! cancel out dF_i1/dx_1 from old rhs_loc and substract newly constructed dF_i1/dx_1
                         END DO
                        
                      END DO
                   END DO
                END DO
              END IF
             ELSE IF( face(1) == 1 .AND. ABS(face(2)) /= 1 ) THEN  !outflow
              IF(prd(1) .EQ. 0 ) THEN
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                         Lout = 0.0_pr
                         Lin = 0.0_pr
                         !Constructing Lout needed for outflow
                         Lout(n_mom(1)) = (v(i_bnd,n_mom(1)))            * (sos(i_bnd)**2*dv(n_den,i_bnd,1) - dv(n_eng,i_bnd,1))
                         DO i = 2,dim
                         Lout(n_mom(i)) = (v(i_bnd,n_mom(1)))            * (dv(n_mom(i),i_bnd,1))
                         END DO
                         Lout(n_eng)    = (v(i_bnd,n_mom(1))+sos(i_bnd)) * (dv(n_eng,i_bnd,1) + v(i_bnd,n_den)*sos(i_bnd)*dv(n_mom(1),i_bnd,1))
                         IF( sgsmodel == compressible_SA ) THEN
                         Lout(n_var_MT) = (v(i_bnd,n_mom(1)))            * (dv(n_var_MT,i_bnd,1))
                         END IF 

                         vg(n_eng) = uni_profiles(n_eng,2) * F_compress

                         IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
                           delta_inv = SQRT( SUM(curvilinear_jacobian(1,1:dim,i_bnd)**2, DIM=1 ) )/h_arr(1,i_bnd)
                         ELSE 
                           delta_inv = 1.0_pr/h_arr(1,i_bnd)
                         END IF

                         !Constructing Lin needed for outflow
                         Lin(n_den)    = (v(i_bnd,n_mom(1))-sos(i_bnd)) * ((vg(n_eng)- v(i_bnd,n_eng))*delta_inv)

                         Ltotal = Lout + Lin
                         
                         !Constructing Rx
                         Rx = Rx_func(v(i_bnd,1:n_integrated),sos(i_bnd))
                         tmp_arr = MATMUL (Rx(1:n_integrated,1:n_integrated),Ltotal(1:n_integrated))

                         DO i = 1, n_integrated 
                            shift=(i-1)*nwlt
                            rhs_loc(shift+i_bnd) = rhs_loc(shift+i_bnd) + du(i,i_bnd,1) - tmp_arr(i)  ! cancel out dF_i1/dx_1 from old rhs_loc and substract newly constructed dF_i1/dx_1
                         END DO
                        
                      END DO
                   END DO
                END DO
              END IF
             END IF
          END DO
       END DO
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

  END SUBROUTINE  GRCBC_rhs

  ! Replace inviscid flux DRHS terms with their incoming and outgoing parts
  SUBROUTINE  GRCBC_Drhs( drhs_loc, u_p_loc, u_prev_loc, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_p_loc, u_prev_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_loc
    INTEGER, INTENT(IN) :: meth 

    INTEGER :: i, j, l, ie, shift, tempintd, jshift
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: usej
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,3) :: props

    ! ============= SANITY CHECKS =======================================
    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the GRCBC module is not set up for multiple species, requires modification'
       STOP
    END IF 
    IF( sgsmodel > 0 .AND. sgsmodel /= compressible_SA ) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the GRCBC module is not set up for sgs models other than the S-A model, requires modification'
       STOP
    END IF 
    !===================================================================

    CALL error('GRCBC_Drhs remains implementing yet')

  END SUBROUTINE  GRCBC_Drhs

  ! Replace inviscid flux DRHS diag terms with their incoming and outgoing parts
  SUBROUTINE  GRCBC_Drhs_diag( drhs_diag_loc, u_prev_loc, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_prev_loc
    REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: drhs_diag_loc
    INTEGER, INTENT(IN) :: meth 

    INTEGER :: i, j, l, ie, shift, tempintd, jshift
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,ne*dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: usej
    REAL (pr), DIMENSION (ng) :: p
    REAL (pr), DIMENSION (ng,3) :: props

    ! ============= SANITY CHECKS =======================================
    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the GRCBC module is not set up for multiple species, requires modification'
       STOP
    END IF 
    IF( sgsmodel > 0 .AND. sgsmodel /= compressible_SA ) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the GRCBC module is not set up for sgs models other than the S-A model, requires modification'
       STOP
    END IF 
    !===================================================================
  
    CALL error('GRCBC_Drhs_diag remains implementing yet')

  END SUBROUTINE  GRCBC_Drhs_diag

  FUNCTION GRCBC_cal_cfl()
    IMPLICIT NONE
    REAL (pr) :: GRCBC_cal_cfl

    REAL (pr) :: flor 
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    INTEGER idim, ibnd

    flor = 1e-12_pr
    GRCBC_cal_cfl = flor 

    IF ( use_GRCBC ) THEN
      ! Calculate the CFL in computational space
      !CALL get_all_local_h (h_arr)
      !DO idim = 1,dim
      !  DO ibnd = 1,2  ! Min/Max faces
      !    GRCBC_cal_cfl = MAX( GRCBC_cal_cfl, MAXVAL( coeff_convect * calc_boundary_support( ibnd, idim ) * dt / h_arr(idim,1:nwlt) ) )
      !  END DO
      !END DO

      !IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      !  delta_inv = SQRT( SUM(curvilinear_jacobian(1,1:dim,i_bnd)**2, DIM=1 ) )/h_arr(1,i_bnd)
      !ELSE 
      !  delta_inv = 1.0_pr/h_arr(1,i_bnd)
      !END IF

      CALL parallel_global_SUM(REALMAXVAL=GRCBC_cal_cfl)
    END IF



  END FUNCTION GRCBC_cal_cfl

  FUNCTION interpolate_bnd_coords (i, n, array, x_coord)
    IMPLICIT NONE
    INTEGER :: i, n
    REAL (pr), DIMENSION (n,2), INTENT(IN) :: array
    REAL (pr), DIMENSION (0:(n+1),2) :: array_
    REAL (pr) :: x_coord, interpolate_bnd_coords
    REAL (pr) :: x1, x2, x3, y1, y2, y3

    IF(prd(1) == 1) THEN !periodicity in x-dir
       array_(0,:) = array(n-1,:)
       array_(n+1,:) = array(2,:)
       array_(1:n,:) = array(1:n,:)
       x1 = array_(i-1,1)
       x2 = array_(i,1)
       x3 = array_(i+1,1)
       y1 = array_(i-1,2)
       y2 = array_(i,2)
       y3 = array_(i+1,2)
    ELSE
       IF (i == 1) THEN
          x1 = array(i,1)
          x2 = array(i+1,1)
          x3 = array(i+2,1)
          y1 = array(i,2)
          y2 = array(i+1,2)
          y3 = array(i+2,2)
       ELSE IF (i == n) THEN
          x1 = array(i-2,1)
          x2 = array(i-1,1)
          x3 = array(i,1)
          y1 = array(i-2,2)
          y2 = array(i-1,2)
          y3 = array(i,2)
       ELSE 
          x1 = array(i-1,1)
          x2 = array(i,1)
          x3 = array(i+1,1)
          y1 = array(i-1,2)
          y2 = array(i,2)
          y3 = array(i+1,2)
       END IF
    END IF
    
    !Lagrange interpolation with degree 2 polynomial
    interpolate_bnd_coords = (x_coord-x2)*(x_coord-x3)/(x1-x2)/(x1-x3)*y1 + (x_coord-x1)*(x_coord-x3)/(x2-x1)/(x2-x3)*y2 + (x_coord-x1)*(x_coord-x2)/(x3-x1)/(x3-x2)*y3
  END FUNCTION interpolate_bnd_coords

  FUNCTION Rx_func(vb, c)
    IMPLICIT NONE
    REAL(pr), DIMENSION(n_integrated), INTENT(IN) :: vb
    REAL(pr), INTENT(IN) :: c
    REAL(pr), DIMENSION(n_integrated,n_integrated):: Rx_func
    INTEGER :: i

    IF (sgsmodel > 0) THEN
      IF (n_integrated .NE. dim+3) CALL error('n_integrated should equal to dim+3 since GRCBC is currently valid only for one-equation RANS models (i.e. the S-A model)')
    END IF

    !Constructing Rx = P * S1. See P and S1 from Equation (A.5) and (A.11) respectively in Lodato et al. JCP 227 (2008) 5105–5143.
    Rx_func = 0.0_pr
    Rx_func(1,1)     = 0.5_pr/c**2
    Rx_func(2,1)     = vb(n_mom(1))*0.5_pr/c**2 - 0.5_pr/c
    DO i=2,dim
    Rx_func(i+1,1)   = vb(n_mom(i))*0.5_pr/c**2 
    END DO
    Rx_func(dim+2,1) = 0.5_pr*SUM(vb(n_mom(1:dim))**2, DIM=1)*0.5_pr/c**2 - vb(n_mom(1))*0.5_pr/c + 0.5_pr*(cp_in(Nspec)/R_in(Nspec)-1.0_pr)
    IF (sgsmodel == compressible_SA) &
    Rx_func(dim+3,1) = vb(n_var_MT)*0.5_pr/c**2

    Rx_func(1,2)     = 1.0_pr/c**2
    DO i=1,dim
    Rx_func(i+1,2)     = vb(n_mom(i))/c**2
    END DO
    Rx_func(dim+2,2) = 0.5_pr*SUM(vb(n_mom(1:dim))**2, DIM=1)/c**2
    IF (sgsmodel == compressible_SA) &
    Rx_func(dim+3,2) = vb(n_var_MT)/c**2

    Rx_func(3,3)     = vb(n_den)
    Rx_func(dim+2,3) = vb(n_den)*vb(n_mom(2)) 

    IF (dim .EQ. 3) THEN
    Rx_func(dim+1,dim+1) = vb(n_den)
    Rx_func(dim+2,dim+1) = vb(n_den)*vb(n_mom(dim))
    END IF

    Rx_func(1,dim+2)     = 0.5_pr/c**2
    Rx_func(2,dim+2)     = vb(n_mom(1))*0.5_pr/c**2 + 0.5_pr/c
    DO i=2,dim
    Rx_func(i+1,dim+2)   = vb(n_mom(i))*0.5_pr/c**2 
    END DO
    Rx_func(dim+2,dim+2) = 0.5_pr*SUM(vb(n_mom(1:dim))**2, DIM=1)*0.5_pr/c**2 + vb(n_mom(1))*0.5_pr/c + 0.5_pr*(cp_in(Nspec)/R_in(Nspec)-1.0_pr)
    IF (sgsmodel == compressible_SA) &
    Rx_func(dim+3,dim+2) = vb(n_var_MT)*0.5_pr/c**2

    IF (sgsmodel == compressible_SA) &
    Rx_func(dim+3,dim+3) = vb(n_den)
  END FUNCTION Rx_func

END MODULE GRCBC_compressible
