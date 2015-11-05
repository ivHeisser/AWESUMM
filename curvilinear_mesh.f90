MODULE curvilinear_mesh 
  USE precision
  USE curvilinear
  USE wlt_vars, ONLY: dim 
  USE sizes, ONLY: nwlt 
  IMPLICIT NONE

  ! Protected variables
  INTEGER, ALLOCATABLE, PROTECTED :: n_map(:) 
  
  ! Public routines
  PUBLIC :: curv_mesh_setup, curv_mesh_finalize_setup, curv_mesh_read_input, transform_vector_to_comp 

CONTAINS
 
  ! Read parameters from input files 
  SUBROUTINE  curv_mesh_read_input() 
    USE input_file_reader
    USE pde
    IMPLICIT NONE

    transform_dir(:) = 0
    call input_integer_vector ('transform_dir',transform_dir,dim,'default', &
         '  transform_dir(:) (0/1) 0: uniform; 1: case-specified curvilinear mapping')


  END SUBROUTINE curv_mesh_read_input 


  SUBROUTINE  curv_mesh_setup () 
    USE parallel
    USE variable_mapping 
    IMPLICIT NONE
    
    IF (par_rank.EQ.0) THEN
       PRINT *, '************** Setting up Curvilinear Mesh function ****************'
    END IF

    ! If mappings in any direction are used, all are tracked for consistency
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      CALL register_var( 'XCoord  ', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      IF( dim .GE. 2 ) CALL register_var( 'YCoord  ', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      IF( dim .GE. 3 ) CALL register_var( 'ZCoord  ', integrated=.FALSE., adapt=(/.TRUE.,.TRUE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
    END IF

  END SUBROUTINE curv_mesh_setup 

  ! Called after all variables and mappings and counts are established
  SUBROUTINE curv_mesh_finalize_setup 
    USE variable_mapping 
    USE wlt_trns_vars
    IMPLICIT NONE
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low
    INTEGER :: i
    
    IF (ALLOCATED(n_map)) DEALLOCATE(n_map); ALLOCATE(n_map(dim))
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
      n_map(1) = get_index('XCoord')
      IF( dim .GE. 2 ) n_map(2) = get_index('YCoord')
      IF( dim .GE. 3 ) n_map(3) = get_index('ZCoord')
    END IF


   ! Set stencils asymmetry for stability on curvilinear meshes
   ! ERIC: this functionality should really be made into a central function of the trunk
   IF ( ANY( transform_dir(:) .EQ. 1 ) ) THEN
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
       transform_vector_to_comp(i,1:dim) = vector(i,1:dim)
    END IF

  END FUNCTION transform_vector_to_comp


END MODULE curvilinear_mesh 
