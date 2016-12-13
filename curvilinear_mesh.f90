MODULE curvilinear_mesh 
  USE precision
  USE curvilinear
  USE wlt_vars!, ONLY: dim 
  USE sizes!, ONLY: nwlt 
  IMPLICIT NONE

  ! Protected variables
  INTEGER, ALLOCATABLE, PROTECTED :: n_map(:) 
  INTEGER, ALLOCATABLE, PROTECTED :: n_map_prd(:) !index for coordinates periodic perturbation
  !INTEGER, ALLOCATABLE, PROTECTED :: n_map_mon(:) !index for monotonic coordinates in periodic dir, mainly for convenience of visualization
  
  ! Public routines
  PUBLIC :: &
       curv_mesh_setup, &
       curv_mesh_finalize_setup, &
       curv_mesh_read_input, &
       curv_mesh_scales, &
       transform_vector_to_comp, & 
       form_curvilinear_jacobian,  &
       computational_dA,  &
       write_curvilinear_mappings 

  ! Public coordinate mapping helper functions 
  PUBLIC :: &
        channel_tanh, &
        channel_sinh, &
        BL_tanh, &
        cylindrical, &
        const_aspect_cylindrical, &
        spherical    

  REAL (pr), PRIVATE :: coordinate_adapt_scale
  LOGICAL, PRIVATE :: curv_low_asymmetry  

  INTEGER, PRIVATE :: htype_prd(3)

CONTAINS
 
  ! Read parameters from input files 
  SUBROUTINE  curv_mesh_read_input() 
    USE input_file_reader
    USE pde
    IMPLICIT NONE

    transform_dir(:) = 0
    call input_integer_vector ('transform_dir',transform_dir,dim,'default', &
         '  transform_dir(:) (0/1) 0: uniform; 1: case-specified curvilinear mapping')

    coordinate_adapt_scale = 1.0_pr
    call input_real ('coordinate_adapt_scale',coordinate_adapt_scale,'default', &
         '  coordinate_adapt_scale: Scale for adapting on the coordinate map')

    curv_low_asymmetry = .FALSE. 
    call input_logical ('curv_low_asymmetry ',curv_low_asymmetry ,'default', &
         '  curv_low_asymmetry : Use low boundary asymmetry for stencils in conjunction with curvilinear transforms')

    htype_prd(1:dim) = 0
    call input_integer_vector ('htype_prd',htype_prd,dim,'default', &
         '  htype_prd : periodic boundary condition for monotonic (H-type) physical coordinates')

  END SUBROUTINE curv_mesh_read_input 


  SUBROUTINE  curv_mesh_setup () 
    USE parallel
    USE variable_mapping 
    IMPLICIT NONE
    LOGICAL :: adapt_loc
    
    IF (par_rank.EQ.0) THEN
       PRINT *, '************** Setting up Curvilinear Mesh function ****************'
    END IF

    ! If mappings in any direction are used, all are tracked for consistency
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      adapt_loc = transform_dir(1) .EQ. 1
      IF ( prd(1) .EQ. 1 .AND. htype_prd(1) .EQ. 1 ) THEN
        CALL register_var( 'XCoord  ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
        CALL register_var( 'XCoord_prd  ', integrated=.FALSE., adapt=(/adapt_loc,adapt_loc/), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
        !CALL register_var( 'XCoord_mon  ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
        !  exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      ELSE
        CALL register_var( 'XCoord  ', integrated=.FALSE., adapt=(/adapt_loc,adapt_loc/), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      END IF

      adapt_loc = transform_dir(2) .EQ. 1
      IF( dim .GE. 2 ) THEN 
        IF ( prd(2) .EQ. 1 .AND. htype_prd(2) .EQ. 1 ) THEN
          CALL register_var( 'YCoord  ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
          CALL register_var( 'YCoord_prd  ', integrated=.FALSE., adapt=(/adapt_loc,adapt_loc/), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
          !CALL register_var( 'YCoord_mon  ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
          !exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
        ELSE
          CALL register_var( 'YCoord  ', integrated=.FALSE., adapt=(/adapt_loc,adapt_loc/), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
        END IF
      END IF

      adapt_loc = transform_dir(3) .EQ. 1
      IF( dim .GE. 3 ) THEN 
        IF ( prd(3) .EQ. 1 .AND. htype_prd(3) .EQ. 1 ) THEN
          CALL register_var( 'ZCoord  ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
          CALL register_var( 'ZCoord_prd  ', integrated=.FALSE., adapt=(/adapt_loc,adapt_loc/), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
          !CALL register_var( 'ZCoord_mon  ', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
          !exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
        ELSE
          CALL register_var( 'ZCoord  ', integrated=.FALSE., adapt=(/adapt_loc,adapt_loc/), interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
        END IF
      END IF
    END IF

  END SUBROUTINE curv_mesh_setup 

  ! Called after all variables and mappings and counts are established
  SUBROUTINE curv_mesh_finalize_setup 
    USE variable_mapping 
    USE wlt_trns_vars
    IMPLICIT NONE
    INTEGER :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low
    INTEGER :: i
    
    IF (ALLOCATED(n_map)) DEALLOCATE(n_map); ALLOCATE(n_map(dim))
    IF (ALLOCATED(n_map_prd)) DEALLOCATE(n_map_prd); ALLOCATE(n_map_prd(dim))
    !IF (ALLOCATED(n_map_mon)) DEALLOCATE(n_map_mon); ALLOCATE(n_map_mon(dim))
    n_map_prd(1:dim) = 0
    !n_map_mon(1:dim) = 0
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      n_map(1) = get_index('XCoord')
      IF ( prd(1) .EQ. 1 .AND. htype_prd(1) .EQ. 1 ) THEN
        n_map_prd(1) = get_index('XCoord_prd')
        !n_map_mon(1) = get_index('XCoord_mon')
      END IF
      IF( dim .GE. 2 ) THEN 
        n_map(2) = get_index('YCoord')
        IF ( prd(2) .EQ. 1 .AND. htype_prd(2) .EQ. 1 ) THEN 
          n_map_prd(2) = get_index('YCoord_prd')
          !n_map_mon(2) = get_index('YCoord_mon')
        END IF
      END IF
      IF( dim .GE. 3 ) THEN 
        n_map(3) = get_index('ZCoord')
        IF ( prd(3) .EQ. 1 .AND. htype_prd(3) .EQ. 1 ) THEN 
          n_map_prd(3) = get_index('ZCoord_prd')
          !n_map_mon(3) = get_index('ZCoord_mon')
        END IF
      END IF

      scaleCoeff(n_map(1:dim)) = coordinate_adapt_scale

    END IF


   ! Set stencils asymmetry for stability on curvilinear meshes
   ! ERIC: this functionality should really be made into a central function of the trunk
   IF ( ANY( transform_dir(:) .EQ. 1 ) .AND. curv_low_asymmetry ) THEN
     !**************** Predefine maximum assymetry allowed
     !***********************************
     !CALL set_max_assymetry   ! from wlt_vars module

     nd_assym_high        = 0 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
     nd_assym_bnd_high    = 1 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
     nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high
     nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 ! Nd2_assym_bnd_high                                %
     nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low
     nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low
     nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low
     nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low
     !**********************************************************************************

     nd_assym = (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
     nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/)
     nd2_assym = (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
     nd2_assym_bnd = (/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/)

     DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
       n_assym_prdct(:,i)     = 0 !  N_assym_prdct for regualr wavelet transform       %
       n_assym_prdct_bnd(:,i) = 1 !  N_assym_prdct_bnd for regualr wavelet transform   %
       n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
       n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
     END DO
   END IF

  END SUBROUTINE curv_mesh_finalize_setup 

  !
  !************ Calculating Scales ***************************
  !
  ! Note that all of the variables should be passed in 
  ! 
  SUBROUTINE curv_mesh_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    INTEGER :: i, ie

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default .AND.ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       scl(n_map(1:dim)) =  scaleCoeff(n_map(1:dim))
       IF (par_rank.EQ.0) THEN
          WRITE(*,'("*********** CURVILINEAR MAPPING SCALES *******************")')
          DO ie=1,dim
             WRITE(*,'("***", A,E12.5,"        ***")') u_variable_names(n_map(ie)), scl(n_map(ie))
          END DO
          WRITE(*,'("**********************************************************")')
       END IF
    END IF

  END SUBROUTINE curv_mesh_scales

  ! Transform a vector from physical space to computational space
  FUNCTION transform_vector_to_comp( vector )
    IMPLICIT NONE
    REAL (pr), DIMENSION(1:nwlt,1:dim), INTENT (IN) :: vector
    REAL (pr), DIMENSION(1:nwlt,1:dim)              :: transform_vector_to_comp
    INTEGER :: i, imap

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       DO imap = 1, dim
          DO i =1, nwlt
             transform_vector_to_comp(i,imap) = SUM(curvilinear_jacobian(1:dim,imap,i) * vector(i,1:dim) )
          END DO
       END DO
    ELSE
       transform_vector_to_comp(1:nwlt,1:dim) = vector(1:nwlt,1:dim)
    END IF

  END FUNCTION transform_vector_to_comp

  ! Calculates the inverse transform jacobian tensor [ d xi_i/d x_j ] for the user_case specified coordinate mapping 
  ! OUTPUT: curvilinear_jacobian(i,j,1:nwlt) for d xi_i/d x_j
  FUNCTION form_curvilinear_jacobian( x_phys, nlocal)
    USE precision
    USE wlt_trns_mod 
    USE parallel 
    USE curvilinear
    USE error_handling 
    USE util_vars !x(:,1:dim)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN)       :: x_phys 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys_tmp
    INTEGER :: idim
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal)             :: jacobian_det 
    REAL (pr), DIMENSION(1:dim,1:dim,1:nlocal) :: form_curvilinear_jacobian
    INTEGER :: flag

    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

    x_phys_tmp(:,1:dim) = x_phys(:,1:dim)

    !This is only for the periodic direction happens to be in any of the three cartisian directions and the periodic boundaies are straight/flat normal to the periodic dir.
    DO idim = 1,dim
       IF (prd(idim) .EQ. 1 .AND. htype_prd(idim) .EQ. 1) THEN
         x_phys_limits(2,idim) = (x_phys_limits(2,idim)-x_phys_limits(1,idim)) / REAL(nxyz(idim) - 1, pr) * REAL(nxyz(idim), pr) + x_phys_limits(1,idim)
         x_phys_tmp(:, idim) = x_phys(:, idim) - &
         (x_phys_limits(1,idim) + (x_phys_limits(2,idim)-x_phys_limits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim))*(x(:,idim)-xyzlimits(1,idim)))
       END IF
       !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

    !IF(par_rank .EQ. 0) PRINT *, 'SETUP CURVILINEAR JACOBIAN, nlocal = ', nlocal
    !transform_mapping = user_mapping(nlocal, t_local)
    CALL c_diff_fast (x_phys_tmp(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)

    DO idim = 1,dim
       IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
          du(1:dim,:,idim) = 0.0_pr
          du(idim,:,1:dim) = 0.0_pr
          du(idim,:,idim)  = 1.0_pr
       END IF
    END DO

    !This is only for the periodic direction happens to be in any of the three cartisian directions and the periodic boundaies are straight/flat normal to the periodic dir.
    DO idim = 1,dim
       IF (prd(idim) == 1 .AND. htype_prd(idim) .EQ. 1) THEN
         du(idim,:,idim) = du(idim,:,idim) + (x_phys_limits(2,idim)-x_phys_limits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim))
       END IF
    END DO

    IF( dim .EQ. 3) THEN
      jacobian_det(:) =    du(1,:,1) * ( du(2,:,2) * du(3,:,3) - du(2,:,3) * du(3,:,2) ) &
                          - du(1,:,2) * ( du(2,:,1) * du(3,:,3) - du(2,:,3) * du(3,:,1) ) &
                          + du(1,:,3) * ( du(2,:,1) * du(3,:,2) - du(2,:,2) * du(3,:,1) ) 
      flag = 0
      IF ( MINVAL( ABS( jacobian_det ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        jacobian_det(:) = 1.0_pr/jacobian_det(:) 
      END IF

      form_curvilinear_jacobian(1,1,:) =   jacobian_det(:) * (du(2,:,2)*du(3,:,3) - du(2,:,3)*du(3,:,2)) ! d xi / dx
      form_curvilinear_jacobian(2,1,:) = - jacobian_det(:) * (du(2,:,1)*du(3,:,3) - du(2,:,3)*du(3,:,1)) ! d eta / dx
      form_curvilinear_jacobian(3,1,:) =   jacobian_det(:) * (du(2,:,1)*du(3,:,2) - du(2,:,2)*du(3,:,1)) ! d zeta / dx

      form_curvilinear_jacobian(1,2,:) = - jacobian_det(:) * (du(1,:,2)*du(3,:,3) - du(1,:,3)*du(3,:,2)) ! d xi / dy
      form_curvilinear_jacobian(2,2,:) =   jacobian_det(:) * (du(1,:,1)*du(3,:,3) - du(1,:,3)*du(3,:,1)) ! d eta / dy
      form_curvilinear_jacobian(3,2,:) = - jacobian_det(:) * (du(1,:,1)*du(3,:,2) - du(1,:,2)*du(3,:,1)) ! d zeta / dy

      form_curvilinear_jacobian(1,3,:) =   jacobian_det(:) * (du(1,:,2)*du(2,:,3) - du(1,:,3)*du(2,:,2)) ! d xi / dz
      form_curvilinear_jacobian(2,3,:) = - jacobian_det(:) * (du(1,:,1)*du(2,:,3) - du(1,:,3)*du(2,:,1)) ! d eta / dz
      form_curvilinear_jacobian(3,3,:) =   jacobian_det(:) * (du(1,:,1)*du(2,:,2) - du(1,:,2)*du(2,:,1)) ! d zeta / dz
           
    ELSE IF( dim .EQ. 2) THEN

      jacobian_det(:) =    du(1,:,1) * du(2,:,2) &
                         - du(1,:,2) * du(2,:,1) 
      flag = 0
      IF ( MINVAL( ABS( jacobian_det ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        jacobian_det(:) = 1.0_pr/jacobian_det(:) 
      END IF


      form_curvilinear_jacobian(1,1,:) =   jacobian_det(:) * du(2,:,2) ! d xi / dx 
      form_curvilinear_jacobian(2,1,:) = - jacobian_det(:) * du(2,:,1) ! d eta / dx

      form_curvilinear_jacobian(1,2,:) = - jacobian_det(:) * du(1,:,2) ! d xi / dy
      form_curvilinear_jacobian(2,2,:) =   jacobian_det(:) * du(1,:,1) ! d eta / dy

    ELSE IF( dim .EQ. 1) THEN
      flag = 0
      IF ( MINVAL( ABS( du(1,:,1) ) ) .LT. 1.0e-10_pr ) flag = 1
      CALL parallel_global_sum( INTEGERMAXVAL= flag )
      IF ( flag .EQ. 1 ) THEN
        CALL error('Transform Jacobian Determinant is zero.')
      ELSE
        form_curvilinear_jacobian(1,1,:) =    1.0_pr/du(1,:,1)  
      END IF
    ELSE
      CALL error( 'UNKNOWN DIMNSIONALITY (CURVILINEAR JACOBIAN).' )
    END IF
   
  END FUNCTION form_curvilinear_jacobian


  ! Helper function to compute the computational space weights, dA, with checks
  FUNCTION computational_dA( nlocal )
    USE precision
    USE wlt_trns_mod 
    USE parallel 
    USE curvilinear
    USE util_vars
    USE error_handling 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal) :: computational_dA
   
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      computational_dA(:) = dA(:)*calc_jacobian_determinant( curvilinear_jacobian(1:dim,1:dim,1:nlocal), dim, nlocal)
    ELSE
      computational_dA(:) = dA(:)
    END IF
   
  END FUNCTION computational_dA


  ! Routine to write mappings to the u_vector
  SUBROUTINE write_curvilinear_mappings( x_phys )
    USE precision
    USE curvilinear
    USE field
    USE util_vars !x(:,1:dim)
    USE parallel 
    USE wlt_trns_vars !indx_DB
    IMPLICIT NONE
    REAL (pr), DIMENSION(1:nwlt,1:dim), INTENT(IN)       :: x_phys 

    INTEGER :: idim
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    INTEGER :: face_type, wlt_type, j, k, j_df, i
    INTEGER :: i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face

    REAL (pr) :: tmp

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      u(:,n_map(1:dim)) = x_phys

      DO idim = 1,dim
         x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
         x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
         CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
         CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
         !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
      END DO

      !This is only for the periodic direction happens to be in any of the three cartisian directions and the periodic boundaies are straight/flat normal to the periodic dir
      DO idim = 1,dim
         IF (prd(idim) .EQ. 1 .AND. htype_prd(idim) .EQ. 1) THEN
           x_phys_limits(2,idim) = (x_phys_limits(2,idim)-x_phys_limits(1,idim)) / REAL(nxyz(idim) - 1, pr) * REAL(nxyz(idim), pr) + x_phys_limits(1,idim)
           u(:, n_map_prd(idim)) = x_phys(:, idim) - &
           (x_phys_limits(1,idim) + (x_phys_limits(2,idim)-x_phys_limits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim))*(x(:,idim)-xyzlimits(1,idim)))

           !u(:, n_map_mon(idim)) = x_phys(:, idim)

           !DO j = 1, j_lev
           !  i_p_face(0) = 1
           !  DO i=1,dim
           !     i_p_face(i) = i_p_face(i-1)*3
           !  END DO
           !  DO face_type = 0, 3**dim - 1
           !     face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
           !     IF( face(idim) == 1 ) THEN  ! maximum plane in periodic dir
           !       DO wlt_type = MIN(j-1,1),2**dim-1
           !          DO j_df = j, j_lev
           !             PRINT *, 'Active pointers length:', indx_DB(j_df,wlt_type,face_type,j)%length 
           !             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
           !                i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
           !                u(i_bnd,n_map_mon(idim)) = u(i_bnd,n_map(idim)) + (x_phys_limits(2,idim)-x_phys_limits(1,idim))
           !                PRINT *, 'i_bnd = ', i_bnd
           !             END DO
           !          END DO
           !       END DO
           !     END IF
           !  END DO
           !END DO

           !tmp = MAXVAL( u(:,n_map_mon(idim)) )
           !CALL parallel_global_sum (REALMAXVAL = tmp)
           !IF(par_rank .EQ. 0) PRINT *, 'maximum XCoord_mon at periodic outlet = ', tmp

         END IF
         !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
      END DO

    END IF

  END SUBROUTINE write_curvilinear_mappings

  ! Mapping library
  ! These are prepackaged mappings for easy implementations in user case.
  ! Since they are helper functions that do not access global variables, they can be called successively to compound algebraic transforms
  ! Warning: there are no checks for proper use of transform_dir.  This must be performed by the user

  ! A Tanh function for channel flow
  FUNCTION channel_tanh( x_comp, nlocal, mesh_cluster_param, stretch_dir )
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, stretch_dir
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), INTENT(IN) :: mesh_cluster_param
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: channel_tanh         ! Mapped coordinates output
    REAL (pr) :: R1, R2, length

    ! Set up to normalize against 
    R1 = MINVAL( x_comp(:,stretch_dir) )
    R2 = MAXVAL( x_comp(:,stretch_dir) )
    CALL parallel_global_sum(REALMINVAL=R1)
    CALL parallel_global_sum(REALMAXVAL=R2)
    length = R2 - R1

    channel_tanh = x_comp
    IF ( dim .GE. stretch_dir ) THEN 
       channel_tanh(:,stretch_dir) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( x_comp(:,stretch_dir) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr ) 
       channel_tanh(:,stretch_dir) = channel_tanh(:,stretch_dir) * length + R1 
    END IF

  END FUNCTION channel_tanh

  ! A Sinh function for channel flow
  FUNCTION channel_sinh( x_comp, nlocal, mesh_cluster_param, stretch_dir )
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, stretch_dir
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), INTENT(IN) :: mesh_cluster_param
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: channel_sinh         ! Mapped coordinates output
    REAL (pr) :: R1, R2, length

    ! Set up to normalize against 
    R1 = MINVAL( x_comp(:,stretch_dir) )
    R2 = MAXVAL( x_comp(:,stretch_dir) )
    CALL parallel_global_sum(REALMINVAL=R1)
    CALL parallel_global_sum(REALMAXVAL=R2)
    length = R2 - R1

    channel_sinh = x_comp
    IF ( dim .GE. stretch_dir ) THEN 
       channel_sinh(:,stretch_dir) = 0.5_pr + 0.5_pr * SINH( mesh_cluster_param * ( ( x_comp(:,stretch_dir) - R1 ) / length - 0.5_pr  ) ) / ( SINH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr ) 
       channel_sinh(:,stretch_dir) = channel_sinh(:,stretch_dir) * length + R1 
    END IF

  END FUNCTION channel_sinh


  ! A Single-sided Tanh function for boundary layers 
  FUNCTION BL_tanh( x_comp, nlocal, mesh_cluster_param, stretch_dir, bnd )
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  nlocal, &         ! Number of points
                            stretch_dir, &    ! Direction to stretch in
                            bnd               ! Boundary: 1 = min, 2 = max
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), INTENT(IN) :: mesh_cluster_param
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: BL_tanh         ! Mapped coordinates output

    REAL (pr) :: R1, R2, length

    ! Set up to normalize against 
    R1 = MINVAL( x_comp(:,stretch_dir) )
    R2 = MAXVAL( x_comp(:,stretch_dir) )
    CALL parallel_global_sum(REALMINVAL=R1)
    CALL parallel_global_sum(REALMAXVAL=R2)
    length = R2 - R1

    BL_tanh = x_comp
    IF ( dim .GE. stretch_dir ) THEN 

       IF ( bnd .EQ. 1 ) THEN
          BL_tanh(:,stretch_dir) = 1.0_pr * ( 1.0_pr + TANH( mesh_cluster_param * ( ( BL_tanh(:,stretch_dir) - R1 )/length - 1.0_pr ) ) / ( TANH( mesh_cluster_param )+ 1.0e-10_pr ) )
          BL_tanh(:,stretch_dir) = BL_tanh(:,stretch_dir) * length + R1 
       ELSE IF ( bnd .EQ. 2 ) THEN
          BL_tanh(:,stretch_dir) = 1.0_pr * ( 1.0_pr + TANH( mesh_cluster_param * ( ( R2 - BL_tanh(:,stretch_dir) )/length - 1.0_pr ) ) / ( TANH( mesh_cluster_param )+ 1.0e-10_pr ) )
          BL_tanh(:,stretch_dir) = R2 - BL_tanh(:,stretch_dir) * length
       END IF

    END IF

  END FUNCTION BL_tanh

  ! x_computational -> radius
  ! y_computational -> theta 
  FUNCTION cylindrical( x_comp, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: cylindrical ! Mapped coordinates output

    cylindrical = x_comp
    IF ( dim .GE. 2 ) THEN 
       cylindrical(:,1) = x_comp(:,1) * COS(x_comp(:,2)) 
       cylindrical(:,2) = x_comp(:,1) * SIN(x_comp(:,2)) 
    END IF

  END FUNCTION cylindrical 

  ! x_computational -> radius
  ! y_computational -> theta 
  FUNCTION const_aspect_cylindrical( x_comp, nlocal )
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: const_aspect_cylindrical ! Mapped coordinates output

    REAL (pr) :: R1, R2

    IF ( dim .GE. 2 ) THEN 
      R1 = MINVAL( x_comp(:,1) )
      R2 = MAXVAL( x_comp(:,1) )
      CALL parallel_global_sum(REALMINVAL=R1)
      CALL parallel_global_sum(REALMAXVAL=R2)

      ! Stretching to optimize aspect ratio towards 1 everywhere 
      const_aspect_cylindrical = x_comp
      const_aspect_cylindrical(:,1) = R1 * exp( ( x_comp(:,1)-R1 )/( R2-R1) * log(R2/R1) ) 
      const_aspect_cylindrical(:,:) = cylindrical( const_aspect_cylindrical(:,1:dim), nlocal ) 
    END IF

  END FUNCTION const_aspect_cylindrical 

  ! x_computational -> radius
  ! y_computational -> phi 
  ! y_computational -> theta 
  FUNCTION spherical( x_comp, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal,1:dim), INTENT(IN) :: x_comp   ! Current coordinates in
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: spherical ! Mapped coordinates output

    spherical = x_comp
    IF ( dim .GE. 3 ) THEN 
       spherical(:,1) = x_comp(:,1) * COS(x_comp(:,2)) * SIN(x_comp(:,3)) 
       spherical(:,2) = x_comp(:,1) * SIN(x_comp(:,2)) * SIN(x_comp(:,3))
       spherical(:,3) = x_comp(:,1) * COS(x_comp(:,3)) 
    END IF

  END FUNCTION spherical

END MODULE curvilinear_mesh 
