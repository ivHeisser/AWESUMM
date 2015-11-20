MODULE SGS_util
  USE precision
  IMPLICIT NONE


  INTEGER, PUBLIC :: n_var_SGS       ! number of addittional equations solved for SGS model
  INTEGER, PUBLIC :: n_var_K         ! location of Ksgs  in u array
  
  INTEGER, PUBLIC :: n_var_SGSD      ! Local SGS      Dissipation                ! Spatial Adaptive Epsilon
  INTEGER, PUBLIC :: n_var_RD        ! Local Resolved Dissipation                ! Spatial Adaptive Epsilon
  LOGICAL, PUBLIC :: saveSGSD                                                    ! Spatial Adaptive Epsilon
  REAL (pr), PUBLIC :: EpsSpatial_Forcing_TimeScale                              ! Spatial Adaptive Epsilon
  
  LOGICAL   :: adaptk, deltaMij
  REAL (pr) :: Mcoeff                                      ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps
  
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: delta

  ! Variable Thresholding:  sgs_incompressible specific
  REAL (pr) :: nu                                ! kinematic viscosity (1/Re) - need this in this module for clipping 

  PUBLIC :: &
    sgs_delta_setup   ! Setup filter width for LES sgs terms

CONTAINS

  !Setup of delta

  !
  ! Intialize filter delta 
  ! This routine is called once in the first
  ! iteration of the main time integration loop.
  ! weights and model filters have been setup for first loop when this routine is called.
  !
  SUBROUTINE sgs_delta_setup( nlocal )
    USE debug_vars
    USE wlt_trns_vars      ! indx_DB 
    USE wlt_trns_mod       ! delta_from_mask
    USE curvilinear
    USE parallel
    USE variable_mapping 
    USE wavelet_filters_vars
    USE wavelet_filters_mod
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER, SAVE        :: nlocal_last = 0
    INTEGER              :: i, k, ii, j, j_df, wlt_type, face_type, idim
    REAL (pr)            :: tmp1, tmp2


    IF( nlocal /= nlocal_last) THEN
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) &
           PRINT *,' Reallocating sgs_mdl_force(1:nlocal) ', nlocal

       IF( ALLOCATED(delta) )          DEALLOCATE( delta )
                                       ALLOCATE(   delta(1:nlocal) )
   
    END IF
    
    !
    ! this part to find grid-filter local width delta(i) for LDM model
    !
    ! this is for uniform mesh, for streched meshes use DB_get_all_local_h
    IF( COUNT(u_g_mdl_gridfilt_mask==1.0_pr) == nwlt ) THEN
       DO j = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      delta(i) = PRODUCT(h(j_df,1:dim))**(1.0_pr/REAL(dim,pr))
                   END DO
                END DO
             END DO
          END DO
       END DO
    ELSE
       CALL delta_from_mask(delta,u_g_mdl_gridfilt_mask,nlocal)
    END IF
    
    IF( ANY(transform_dir(1:dim)>0) ) THEN
       delta = calc_jacobian_determinant( curvilinear_jacobian, dim, nwlt)**(1.0_pr/REAL(dim,pr))*delta
    END IF
    
    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( delta(:) )
       tmp2 = MAXVAL( delta(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX delta  = ', tmp1, tmp2
    END IF
    
    nlocal_last = nlocal

  END SUBROUTINE sgs_delta_setup



END MODULE SGS_util
