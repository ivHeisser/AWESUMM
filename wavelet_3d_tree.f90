!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
#define TREE_NODE_POINTER_STYLE_C
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
#define TREE_NODE_POINTER_STYLE_F
#else
#error Please define correct TREE_VERSION
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!

! tree
MODULE wlt_trns_mod
  USE wlt_trns_vars
  
#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
  USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif

  IMPLICIT NONE
  PRIVATE

  INTEGER :: maxval_nxyz ! defined when nxyz is calculated, Needed because some complier do not support intrinsics in declarations
  LOGICAL :: i_c_init    ! tell significant_wlt() to redefine xx if necessary


  !==========================================================================================================================

  PUBLIC :: adapt_grid, &
       c_diff_diag, &
       !c_diff_diag_bnd, &
       c_diff_fast,  &
       c_diff_fast_db, &
       c_wlt_trns, &
       c_wlt_trns_interp, &
       c_wlt_trns_interp_free, & 
       c_wlt_trns_interp_setup, &
       c_wlt_trns_mask, &
       get_indices_by_coordinate,&
       init_DB, &
       mdl_filt_EPSplus, &
       release_memory_DB, &
       update_db_from_u, &
       update_u_from_db, &
       update_u_from_db_noidices,  &
       weights, &
       wlt_filt, &
       wlt_interpolate, &
       debug_print_u                     ! DEBUG print U values

CONTAINS


  !**************************************************************************
  ! Begin wavelet transform subroutines
  !**************************************************************************
  !
  ! modified to have variable level input-output capability
  !
  !  u_in       1D data array input to be transformed
  !  u_out      1D data array that is the result of the transform
  !  nwlt_in    Number of active points in input 1D array
  !  nwlt_out   Number of active points in output 1D array
  !  j_in       Forward transform is done from level j_in to  1
  !  j_out      Inverse transform is done from level  1 to  j_outc
  !  j_lev_in   Seems to be functionally the same as j_in  ????
  !  j_lev_out  Seems to be functionally the same as j_out ????
  !  wlt_fmly   Wavelet transform family based on order or type, e.g. Sweldens wavelts of differnt order, Haar, etc.
  !  i_coef     If 1 then do forward transform, If -1 then do inverse transform
  !

  !
  ! Top level call to do a forward or inverse wlt transform on
  ! components in u(1:nwlt_in,:)  whose position in mask is .TRUE.
  ! mask_index locates masked vars in uin/u_out
  !
!!!!!!!!!!!!!!!  OLEG:  Need to add vector transform capability
  !??????????????????????????????????????????????????????????????
  !
  SUBROUTINE c_wlt_trns_mask(u_in, u_out, ie, mask, mask2, use_second_mask, old2new, &
       nwlt_in, nwlt_out, j_lev_in, j_lev_out, wlt_fmly, flag, &
       do_update_db_from_u_mask, do_update_u_from_db_mask)
    USE precision
    USE sizes
    USE pde
    USE db_tree
    USE wlt_vars
    USE debug_vars
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt_in, nwlt_out, j_lev_in, j_lev_out, wlt_fmly, flag
    INTEGER, INTENT(IN) ::  ie
    LOGICAL, INTENT(IN) :: mask(1:ie) , mask2(1:ie)! transform elements in u whose position in mask is .TRUE.
    LOGICAL, INTENT(IN) :: use_second_mask, old2new
    LOGICAL, INTENT(IN) :: do_update_db_from_u_mask, do_update_u_from_db_mask
    REAL (pr), DIMENSION (1:nwlt_in,ie), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nwlt_out,ie), INTENT (INOUT) :: u_out
    REAL (pr), DIMENSION (1:nwlt_out,ie) :: u_tmp
    INTEGER :: i, n_var_trns, trnsf_type
    INTEGER, DIMENSION(ie) :: i_var_trns
    LOGICAL :: var_mask(ie)

    !
    ! defaults to 
    ! do_update_db_from_u_mask = .true. , do_update_u_from_db_mask = .true.

    n_var_trns = 0
    DO i = 1,ie
       IF( mask(i) .OR. (use_second_mask .AND. mask2(i)) ) THEN
          n_var_trns = n_var_trns + 1
          i_var_trns(n_var_trns) = n_var_index(i)
       END IF
    END DO
    IF (do_update_db_from_u_mask) CALL  write_DB (u_in(:,i_var_trns(1:n_var_trns)), nwlt_in, 1, n_var_trns, j_lev_in)

#ifdef MULTIPROC
    ! add nodes which are required for the transform inside the current processor
    ! (some of these nodes may belong to other processors)
!!$       WRITE (*,'("=======================================================")')
!!$       PRINT *, 'before adding neighbours in c_wlt_trns_mask at proc', par_rank
!!$       CALL count_DB( MAXLIST=list_gho)
!!$       WRITE (*,'("=======================================================")')
    DO trnsf_type =0, 0
       ! --- WARNING ---
       ! do we have to call it for all transform types ?
       ! --- WARNING ---
       CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_adj)!, TEST=.TRUE.)!, par_rank, par_rank)
    END DO
!!$    IF( BTEST(debug_level,4) ) THEN
!!$       WRITE (*,'("=======================================================")')
!!$       PRINT *, 'after adding neighbours in c_wlt_trns_mask at proc', par_rank
!!$       CALL count_DB( MAXLIST=list_gho)
!!$       WRITE (*,'("=======================================================")')
!!$    END IF
    var_mask = .FALSE.
    var_mask(1:n_var_trns) = .TRUE.
    ! make list and request the required nodes
    ! (provide the mask which variables are required)
    CALL make_list_and_request (var_mask, ie, list_sig, j_mx)
#endif

!!$    IF (par_rank.EQ.0) THEN
!!$       CALL DB_print_info
!!$       CALL count_DB(.TRUE.,2,6, VERB=.TRUE.)
!!$    END IF
!!$    WRITE (*,'("MAXVAL(ABS(u_in(:),",I2,"))=",E12.5)') i, MAXVAL(ABS(u_tmp(:,1)))

    CALL wlt_trns_DB (u_tmp(:,1:n_var_trns), nwlt_out, 1, n_var_trns, j_lev_out, wlt_fmly, flag, .FALSE.) !modify later with flag write_DB ....
    DO i=1,n_var_trns
       u_out(:,i_var_trns(i)) = u_tmp(:,i)
    END DO


!!$    !CALL DB_print_info
!!$    IF (par_rank.EQ.0) THEN
!!$       CALL count_DB(.TRUE.,2,6, VERB=.TRUE.)
!!$    END IF
!!$    WRITE (*,'("MAXVAL(ABS(u_out(:),",I2,"))=",E12.5)') i, MAXVAL(ABS(u_out(:,1)))
!!$    CALL parallel_finalize; STOP

    ! --- WARNING ---
    ! we might not need this cleaning here
    ! --- WARNING ---
#ifdef MULTIPROC
    CALL DB_clean_other_proc_nodes
#endif


!!$    DO i = 1,ie
!!$          IF (do_update_db_from_u_mask) CALL  write_DB (u_in(:,n_var_index(i)), nwlt_in, i, i, j_lev_in)
!!$          !PRINT *, 'j_lev_out=',j_lev_out, 'wlt_fmly=', wlt_fmly
!!$          CALL wlt_trns_DB (u_out(:,n_var_index(i)), nwlt_out, i, i, j_lev_out, wlt_fmly, flag, .FALSE.) !modify later with flag write_DB ....
!!$       END IF
!!$    END DO

  END SUBROUTINE c_wlt_trns_mask

  !
  ! Top level call to do a forward or inverse wlt transform on
  ! components mn_var,mx_var of u_in and put the result in u_out
  !
  !PUBLIC
  !Oleg: the code outside DB does not need to use indx_old, it alwasy does transform on j_lev
  !thus the high-level transfrom syntax is changed to reflect this
  !OLD SYNTAX: c_wlt_trns(u_in, u_out, ie, mn_var,mx_var, indx_in, indx_out,&
  !                       nwlt_in, nwlt_out, j_in, j_out, j_lev_in, j_lev_out, i_coef)
  SUBROUTINE c_wlt_trns (u, ie, mn_var, mx_var, wlt_fmly, flag)
    USE precision
    USE sizes
    USE wlt_vars
    USE db_tree          ! ..._DB
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: wlt_fmly, flag
    INTEGER, INTENT(IN) :: mn_var,mx_var, ie
    REAL (pr), DIMENSION (1:nwlt,ie), INTENT (INOUT) :: u
    INTEGER :: i

    CALL wlt_trns_DB (u(1:nwlt,mn_var:mx_var), nwlt, mn_var, mx_var, j_lev, wlt_fmly, flag, .TRUE.)
    
  END SUBROUTINE c_wlt_trns

  !**************************************************************************
  ! Begin wavelet transform subroutines
  !**************************************************************************
  !PUBLIC
  SUBROUTINE wlt_filt(u, ilow, ihigh, nwlt, j_in, j_filt, regime)
    USE precision
    USE util_vars
    USE db_tree          ! ..._DB
    USE parallel         ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, j_in, j_filt, regime, ilow, ihigh
    REAL (pr), DIMENSION (1:nwlt), INTENT (INOUT) :: u
    INTEGER :: i, j, ii, iwlt, ierr, face_type, wlt_type, ixyz(1:dim), proc
    
#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1           ! (Fortran's native pointer)
#endif

    REAL (pr), DIMENSION (1:ihigh-ilow+1) :: u_clean
    LOGICAL :: in_zone
    
    u_clean = 0.0_pr
    
    IF(regime == 0 .AND. j_filt < j_in ) THEN
       DO proc = 0, par_size-1
          DO j = j_filt+1, j_in
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc, wlt_type,j,face_type,ii,c_pointer,list_sig)
                   IF(ii > 0) THEN
                      
                      DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, u_clean )
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                         c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, u_clean )
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                      
                   END IF
                END DO
             END DO
          END DO
       END DO
       
    ELSE IF(regime == 1 .AND. j_filt < j_in ) THEN ! zonal filtering (filtering outside of the zone)
       DO proc = 0, par_size-1
          DO j = j_filt+1, j_in
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                   IF(ii > 0) THEN
                      
                      DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, iwlt )
                         IF ( COUNT (xyzzone(1,1:dim) > x(iwlt,1:dim)) + &
                              COUNT (xyzzone(2,1:dim) < x(iwlt,1:dim)) .GT. 0 ) &
                              CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, u_clean )
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                         c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                         iwlt = c_pointer%ival( nvarI_nwlt )
                         IF ( COUNT (xyzzone(1,1:dim) > x(iwlt,1:dim)) + &
                              COUNT (xyzzone(2,1:dim) < x(iwlt,1:dim)) .GT. 0 ) &
                              CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, u_clean )
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                      
                   END IF
                END DO
             END DO
          END DO
       END DO
    END IF

  END SUBROUTINE wlt_filt

  SUBROUTINE mdl_filt_EPSplus( filt_mask, u_in, scl, leps, ne_local) 
    USE precision
    USE main_vars
    USE share_consts
    USE pde
    USE sizes
    USE field
    USE db_tree          ! ..._DB
    USE parallel         ! par_size
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local  
    REAL (pr), DIMENSION (1:nwlt,1:ne_local) , INTENT (IN) :: u_in
    REAL (pr), DIMENSION (1:nwlt) , INTENT (INOUT) :: filt_mask
    REAL (pr) , INTENT (IN)   :: scl(1:ne_local)
    REAL (pr) , INTENT (IN)   :: leps ! local epsilon
    INTEGER :: i, iwlt, j, wlt_type, face_type, ii, j_lev_tmp, id, proc
    LOGICAL, DIMENSION(1:ne_local) :: var_array

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1           ! (Fortran's native pointer)
#endif

    
    var_array = .TRUE.
    j_lev_tmp = j_lev
	!OLEG: need to work with ALEXEI to allow setting IDs, but not modifying list
    CALL significant_wlt_DB (scl(1:ne_local)*leps, var_array, 1, ne_local, j_lev_tmp)
    IF (j_lev_tmp.NE.j_lev) THEN
       PRINT *, 'looks like some error: j_lev should not change here.'
       STOP 'in mdl_filt_EPSplus'
    END IF

    CALL adjacent_wlt_DB (ij_adj, adj_type)
    
    CALL reconstr_check_DB (HIGH_ORDER, NORMAL, pos_sig, pos_adj)
    
    DO proc = 0, par_size-1
       DO j = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, iwlt )
                      CALL DB_get_id_by_pointer( c_pointer, id )
                      IF(BTEST(id,pos_sig).OR.BTEST(id,pos_adj)) &
                           filt_mask(iwlt) = 1.0           
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      iwlt = c_pointer%ival( nvarI_nwlt )
                      CALL DB_get_id_by_pointer( c_pointer, id )
                      IF(BTEST(id,pos_sig).OR.BTEST(id,pos_adj)) &
                           filt_mask(iwlt) = 1.0           
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO
    
  END SUBROUTINE mdl_filt_EPSplus
  !
  ! 
  !**************************************************************************
  !
  ! Find spacial derivatives, vector version
  ! Calls the old c_diff_fast for each value in second arg of u
  !
  !
  ! Arguments
  !u, du, d2u, j_in, nlocal, meth, meth1, 
  ! ID Sets which derivative is done 
  !    10 - do first derivative
  !    11 - do first and secont derivative
  !    01 - do second derivative
  !    if ID > 0 then the second derivative is central difference D_central
  !    if ID < 0 then the second derivative is D_upwind followed by D_downwind
  ! meth  - order of the method, high low,
  !
  !  dimensions of u are u(1:nlocal,1:ie) 
  !  derivative is done on  u(1:nlocal,mn_var:mx_var)
  !PUBLIC
  SUBROUTINE c_diff_fast(u, du, d2u, j_in, nlocal, meth, id, ie, mn_var, mx_var )
    USE precision
    USE sizes
    USE wlt_vars    ! dim
    USE db_tree 
    USE debug_vars
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
    INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
    INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
    !  INTEGER, INTENT(IN) ::  mn_varD2, mx_varD2 ! min and max of second index of u that we are doing the 2nd derivatives for.
    INTEGER :: i, idim, wlt_fmly, trnsf_type
    REAL (pr), DIMENSION (1:nlocal, ie), INTENT (IN) :: u
    REAL (pr), DIMENSION (ie, 1:nlocal,dim), INTENT (INOUT) :: du,d2u
    LOGICAL :: var_mask(ie)

    IF( debug_c_diff_fast>=1) THEN
       PRINT *,'    c_diff_fast() enter ===' !debug
       DO i = 1,ie
          WRITE(*,'( "     minmax u(:,",i2.2,") ", 2(G20.12,1X) )') &
               i, MINVAL(u(:,i)),MAXVAL(u(:,i)) !debug 
       END DO
    END IF


    !Need to make  make vector derivative 
!!$     CALL wlt_diff_DB (u, du, d2u, j_in, nlocal, mn_var, mx_var, meth, id)    
    CALL  write_DB (u, nlocal, 1, ie, j_in) ! moved from inside wlt_diff_DB()


!!$#ifdef MULTIPROC
!!$    ! add nodes which are required for the transform inside the current processor
!!$    ! (some of these nodes may belong to other processors)
!!$    WRITE (*,'("=======================================================")')
!!$    PRINT *, 'before adding neighbours in c_wlt_trns_mask at proc', par_rank
!!$    CALL count_DB( MAXLIST=list_gho )
!!$    WRITE (*,'("=======================================================")')
!!$    trnsf_type = 0             ! from inside wlt_diff_DB()
!!$    wlt_fmly = MOD(meth,2)     ! from inside wlt_diff_DB()
!!$    CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_adj)!, TEST=.TRUE.)!, par_rank, par_rank)
!!$    CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_gho, pos_gho)
!!$    WRITE (*,'("=======================================================")')
!!$    PRINT *, 'after adding neighbours in c_wlt_trns_mask at proc', par_rank
!!$    WRITE (*,'("=======================================================")')


!!$    ! the nodes have been already added in init_DB or in adapt_grid
!!$    ! all what we need is value synchronization
!!$    var_mask = .TRUE.
!!$    ! make list and request the required nodes
!!$    ! (provide the mask which variables are required)
!!$    CALL make_list_and_request (var_mask, ie, list_sig, j_in)
!!$    CALL count_DB( MAXLIST=list_gho, FILE=6, VERB=.TRUE.)
!!$#endif
    ! ----- the above portion moved inside wlt_diff_DB -----
    
    CALL wlt_diff_DB (u, du, d2u, j_in, nlocal, 1, ie, meth, id)
    
!!$#ifdef MULTIPROC
!!$    CALL DB_clean_other_proc_nodes
!!$#endif

    
    IF( debug_c_diff_fast>=1) THEN
       DO i = 1,mx_var-mn_var+1
          DO idim = 1,dim
             WRITE(*,'( "     minmax du(",i2.2,":,",i2.2,") ", 2(G20.12,1X) )') &
  	          i,idim,MINVAL(du(i,:,idim)),MAXVAL(du(i,:,idim)) !debug 
          END DO
       END DO
       IF(MOD(id,10) == 1 ) THEN ! du2 was calculated, so print it out also
          DO i = 1,mx_var-mn_var+1
             DO idim = 1,dim
                WRITE(*,'( "     minmax d2u(",i2.2,":,",i2.2,") ", 2(G20.12,1X) )') &
                     i,idim,MINVAL(d2u(i,:,idim)),MAXVAL(d2u(i,:,idim)) !debug 
             ENDDO
          END DO
       END IF
       PRINT *,'    c_diff_fast() exit ===' !debug
    END IF

!!$    IF (MAXVAL(d2u(1,:,1)).GT.0.0_pr) THEN
!!$       PAUSE !'terminating'; CALL parallel_finalize; STOP
!!$    ELSE
!!$       PAUSE
!!$    END IF
!!$    PAUSE


  END SUBROUTINE c_diff_fast
  



  !
  !**************************************************************************
  !
  ! Arguments
  !u, du, d2u, j_in, nlocal, meth, meth1, 
  ! ID Sets which derivative is done 
  !    10 - do first derivative
  !    11 - do first and secont derivative
  !    01 - do second derivative
  !    if ID > 0 then the second derivative is central difference D_central
  !    if ID < 0 then the second derivative is D_upwind followed by D_downwind
  !
  SUBROUTINE c_diff_diag( du, d2u, j_in, nlocal, meth, meth1, ID)
    USE precision
    USE sizes
    USE wlt_vars   ! dim
    USE db_tree
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal, meth, meth1, id
    REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
    REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
    INTEGER :: j
    INTEGER :: ibndr


    !
    !----------------  inverse transform ----------------------
    !
    DO j = 1,MIN(j_in,j_lev) !@
!!$    DO j = MIN(j_in,j_full),MIN(j_in,j_lev) !@
       !
       !----------------- Calculation of first derivative ---------------
       !
       IF(INT(ABS(ID)/10) == 1) THEN
          CALL diff_diag_aux_DB ( du, Nwlt_lev(j,1), j, meth, meth, 1)
       END IF
       !
       !----------------- Calculation of second derivative D^2 ---------------
       !
       IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
          CALL diff_diag_aux_DB ( d2u, Nwlt_lev(j,1), j, meth, meth, 2)
       END IF
       !
       !----------------- Calculation of second derivative DD ---------------
       !
       IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
          CALL diff_diag_aux_DB ( d2u, Nwlt_lev(j,1), j, meth, meth1, 3)
       END IF
    END DO

  END SUBROUTINE c_diff_diag

!!$  !
!!$  !**************************************************************************
!!$  !
!!$  SUBROUTINE c_diff_diag_bnd(du, d2u, j_in, nlocal, meth)
!!$    USE precision
!!$    USE sizes
!!$    USE wlt_vars   ! dim
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT(IN) :: j_in, nlocal, meth
!!$    REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
!!$    REAL (pr), DIMENSION (1:nwlt,dim) :: duh
!!$    INTEGER :: j
!!$    INTEGER :: ibndr, trnsf_type
!!$
!!$
!!$  trnsf_type = 0
!!$
!!$
!!$  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
!!$     !
!!$     !----------------- Calculation of first derivative ---------------
!!$     !
!!$        IF(j < j_in)  CALL diff_diag_bnd_aux (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, lv, nlv, nlvD, nwlt, j, meth)
!!$        IF(j == j_in) CALL diff_diag_bnd_aux (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, lvj, nlvj, nlvjD, nwltj, j, meth)
!!$     !
!!$  END DO
!!$
!!$  du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
!!$  DO ibndr=1,2*dim
!!$     du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
!!$  END DO
!!$
!!$  END SUBROUTINE c_diff_diag_bnd



  !
  !**************************************************************************
  ! trnsf_type = 0 - regular transform
  ! trnsf_type = 1 - internal transform and along boundaries  
  !
  SUBROUTINE wlt_interpolate(u, ie,  mn_var,mx_var, j_in, j_out, nlocal, wlt_fmly, trnsf_type)
    USE precision
    USE sizes
    USE share_consts
    USE db_tree
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, j_in, j_out, wlt_fmly, trnsf_type,ie, mn_var,mx_var
    REAL (pr), DIMENSION (1:nlocal,ie), INTENT (INOUT) :: u
    INTEGER , DIMENSION(6)::  ibch
    INTEGER :: i,j
    INTEGER :: ibndr
    INTEGER :: ishift,jmin,jmax
    INTEGER :: ii ! component being worked on
    LOGICAL :: var_mask(ie)

    var_mask = .TRUE.

!!$    PRINT *,'=== in wlt_interpolate ==='
!!$    CALL count_DB( MAXLIST=list_gho )

!!!!!!!Need to make vector operation
    DO i = 1,ie
       
       IF(j_out > j_in) THEN
          CALL  write_DB (0.0_pr*u(1:Nwlt_lev(j_out,1),i), Nwlt_lev(j_out,1), i, i, j_out)
#ifdef MULTIPROC
          CALL make_list_and_request (var_mask, ie, list_sig, j_out)
#endif
       END IF
       
       ! taken from inside wlt_trns_DB (and setting update_db_from_u flag to FALSE)
       CALL write_DB (u(1:Nwlt_lev(j_in,1),i), Nwlt_lev(j_in,1), i, i, j_in)
#ifdef MULTIPROC
       CALL make_list_and_request (var_mask, ie, list_sig, j_in)
#endif
       CALL wlt_trns_DB (u(1:Nwlt_lev(j_in,1),i), Nwlt_lev(j_in,1), i, i, j_in, wlt_fmly, WLT_TRNS_FWD, .FALSE.)
       CALL wlt_trns_DB (u(1:Nwlt_lev(j_out,1),i), Nwlt_lev(j_out,1), i, i, j_out, wlt_fmly, WLT_TRNS_INV, .FALSE.)
    END DO
    
  END SUBROUTINE wlt_interpolate
  

  !**************************************************************************
  ! Version of  wavelet transform used to do an inverse transform 
  ! from the adapted grid to the whole grid, thus interpolating to a regular grid.
  !**************************************************************************
  !**************************************************************************
  ! Begin wavelet transform subroutines
  ! This routine does an inverse wlt tranform from the c's on the
  ! adapted grid to the full field
  !**************************************************************************
  SUBROUTINE c_wlt_trns_interp (u_out, c,  nxyz_out, nwlt, j_in, j_out, wlt_fmly, leps) 
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt,  j_in, j_out, wlt_fmly, nxyz_out(1:3)
    REAL (pr), DIMENSION (1:nwlt), INTENT (IN) :: c
    REAL (pr), DIMENSION (0:nxyz_out(1)+1,0:nxyz_out(2),0:nxyz_out(3)), INTENT (INOUT) :: u_out
    REAL (pr), INTENT (IN) :: leps
    REAL (pr) :: c_predict
    INTEGER :: i,j,inum,idenom
    INTEGER :: ix,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
    INTEGER :: iy,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
    INTEGER :: iz,iz_even,iz_odd,izp,izpm,iz_l,iz_h

    PRINT *, 'c_wlt_trns_interp() is not ready for db_tree'
    STOP

!!$  jd = 0
!!$  IF(dim == 3) jd = 1
!!$
!!$  u_out = 0.0_pr
!!$  inum=1
!!$  idenom=1
!!$  IF(j_out > j_in) inum=2**(j_out-j_in)
!!$  IF(j_out < j_in) idenom=2**(j_in-j_out)
!!$  iz = 0
!!$  !!PRINT *,'in wlt_trns_interp'
!!$  !!PRINT *,'j_in, j_out ',j_in, j_out
!!$  !!PRINT *,'inum , idenom ', inum , idenom
!!$  !!PRINT *,'nwlt ', nwlt
!!$  !!PRINT *,'nxyz_out ', nxyz_out
!!$  DO i=1,nwlt
!!$     ix = indx(i,1)
!!$     iy = indx(i,2)
!!$     IF(dim == 3) iz = indx(i,3)
!!$     IF (MOD(ix,idenom)==0 .AND. MOD(iy,idenom)==0 .AND. ABS(c(i)) >= leps ) THEN
!!$!!PRINT *, i, ix*inum/idenom,iy*inum/idenom,iz*inum/idenom
!!$        u_out(ix*inum/idenom,iy*inum/idenom,iz*inum/idenom) = c(i)
!!$     END IF
!!$  END DO
!!$
!!$  DO j = 1, j_out-1
!!$
!!$     IF( dim == 3 ) THEN 
!!$        DO iy=0,mxyz(2)*2**(j_out-1)-prd(2),2**(j_out-j-1)
!!$           DO ix=0,mxyz(1)*2**(j_out-1)-prd(1),2**(j_out-j-1)
!!$              DO iz = 0, mxyz(3)*2**(j-1)-prd(3)
!!$                 iz_even = iz*2**(j_out-j)
!!$                 c_predict = 0.0_pr
!!$                 iz_l = - MIN (iz, n_updt(wlt_fmly))
!!$                 iz_h = iz_l + 2*n_updt(wlt_fmly) - 1
!!$                 iz_h = MIN (iz_h, mxyz(3)*2**(j-1)-iz-1)
!!$                 iz_l = iz_h - 2*n_updt(wlt_fmly) + 1
!!$                 iz_l = (1-prd(3))*MAX(iz_l,-iz) + prd(3)*(-n_updt(wlt_fmly))
!!$                 iz_h = (1-prd(3))*MIN(iz_h,mxyz(3)*2**(j-1)-iz-1) + prd(3)*(n_updt(wlt_fmly) - 1)
!!$                 IF  (iz_l+iz_h+1 < 0 .AND. iz_h >= 0 .AND. prd(3) == 0) THEN                               ! the right boundary
!!$                    iz_l = MAX(iz_l,-(iz_h+1)-n_assym_updt(wlt_fmly,0),-iz)
!!$                 ELSE IF  (iz_l+iz_h+1 < 0 .AND. iz_h == -1 .AND. prd(3) == 0) THEN                         ! right on the right boundary
!!$                    iz_l = MAX(iz_l,-1-n_assym_updt_bnd(wlt_fmly,0),-iz)
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l < 0 .AND. prd(3) == 0) THEN                          !  the left boundary
!!$                    iz_h = MIN(iz_h,-iz_l-1+n_assym_updt(wlt_fmly,0),mxyz(3)*2**(j-1)-iz-1)
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l == 0 .AND. prd(3) == 0) THEN                         ! right on the left boundary
!!$                    iz_h = MIN(iz_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(3)*2**(j-1)-iz-1)   
!!$                 END IF
!!$                 DO izpm = iz_l, iz_h
!!$                    izp = (2*(iz+izpm)+1)*2**(j_out-1-j)
!!$                    izp = (1-prd(3))*izp+prd(3)*MOD(izp+3*nxyz_out(3),nxyz_out(3))
!!$                    c_predict = c_predict + wgh_updt_interp(izpm,iz_even,j,wlt_fmly,1,3) * u_out(ix,iy,izp)
!!$                 END DO
!!$                 u_out(ix,iy,iz_even) = u_out(ix,iy,iz_even) - c_predict
!!$              END DO
!!$              DO iz = 1, mxyz(3)*2**(j-1)
!!$                 iz_odd = (2*iz-1)*2**(j_out-1-j)
!!$                 iz_l   = -MIN(iz,n_prdct(wlt_fmly))
!!$                 iz_h   = iz_l+2*n_prdct(wlt_fmly)-1
!!$                 iz_h   = MIN(iz_h,mxyz(3)*2**(j-1)-iz)
!!$                 iz_l   = iz_h-2*n_prdct(wlt_fmly)+1
!!$                 iz_l = (1-prd(3))*MAX(iz_l,-iz) + prd(3)*(-n_prdct(wlt_fmly))
!!$                 iz_h = (1-prd(3))*MIN(iz_h,mxyz(3)*2**(j-1)-iz) + prd(3)*(n_prdct(wlt_fmly) - 1)
!!$                 IF  (iz_l+iz_h+1 < 0 .AND. iz_h >= 0 .AND. prd(3) ==0 ) THEN                             ! the right boundary
!!$                    iz_l = MAX(iz_l,-(iz_h+1)-n_assym_prdct(wlt_fmly,0),-iz)
!!$                 ELSE IF  (iz_l+iz_h+1 < 0 .AND. iz_h == -1 .AND. prd(3) ==0 ) THEN                       ! right on the right boundary
!!$                    iz_l = MAX(iz_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-iz )
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l < 0 .AND. prd(3) ==0 ) THEN                         !  the left boundary
!!$                    iz_h = MIN(iz_h,-iz_l-1+n_assym_prdct(wlt_fmly,0),mxyz(3)*2**(j-1)-iz )
!!$                 ELSE IF  (iz_l+iz_h+1 > 0 .AND. iz_l == 0 .AND. prd(3) ==0 ) THEN                        ! right on the left boundary
!!$                    iz_h = MIN(iz_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(3)*2**(j-1)-iz)   
!!$                 END IF
!!$                 c_predict = 0.0_pr
!!$                 DO izpm = iz_l, iz_h
!!$                    izp = (iz+izpm)*2**(j_out-j)
!!$                    izp = (1-prd(3))*izp+prd(3)*MOD(izp+3*nxyz_out(3),nxyz_out(3))
!!$                    c_predict = c_predict + wgh_prdct_interp(izpm,iz_odd,j,wlt_fmly,1,3) * u_out(ix,iy,izp)
!!$                 END DO
!!$                 u_out(ix,iy,iz_odd) = 2.0_pr*u_out(ix,iy,iz_odd) + c_predict
!!$
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END IF
!!$!
!!$!*********** transform in y-direction *********************
!!$!        
!!$     DO iz=0,mxyz(3)*2**(jd*(j_out-1))-prd(3),2**(j_out-j-1)
!!$        DO ix=0,mxyz(1)*2**(j_out-1)-prd(1),2**(j_out-j-1)
!!$           DO iy = 0, mxyz(2)*2**(j-1)-prd(2)
!!$              iy_even = iy*2**(j_out-j)
!!$              c_predict = 0.0_pr
!!$              iy_l = - MIN (iy, n_updt(wlt_fmly))
!!$              iy_h = iy_l + 2*n_updt(wlt_fmly) - 1
!!$              iy_h = MIN (iy_h, mxyz(2)*2**(j-1)-iy-1)
!!$              iy_l = iy_h - 2*n_updt(wlt_fmly) + 1
!!$              iy_l = (1-prd(2))*MAX(iy_l,-iy) + prd(2)*(-n_updt(wlt_fmly))
!!$              iy_h = (1-prd(2))*MIN(iy_h,mxyz(2)*2**(j-1)-iy-1) + prd(2)*(n_updt(wlt_fmly) - 1)
!!$              IF  (iy_l+iy_h+1 < 0 .AND. iy_h >= 0 .AND. prd(2) ==0) THEN                               ! the right boundary
!!$                 iy_l = MAX(iy_l,-(iy_h+1)-n_assym_updt(wlt_fmly,0),-iy)
!!$              ELSE IF  (iy_l+iy_h+1 < 0 .AND. iy_h == -1 .AND. prd(2) ==0) THEN                         ! right on the right boundary
!!$                 iy_l = MAX(iy_l,-1-n_assym_updt_bnd(wlt_fmly,0),-iy)
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l < 0  .AND. prd(2) ==0) THEN                          !  the left boundary
!!$                 iy_h = MIN(iy_h,-iy_l-1+n_assym_updt(wlt_fmly,0),mxyz(2)*2**(j-1)-iy-1)
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l == 0  .AND. prd(2) ==0) THEN                         ! right on the left boundary
!!$                 iy_h = MIN(iy_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(2)*2**(j-1)-iy-1)   
!!$              END IF
!!$              DO iypm = iy_l, iy_h
!!$                 iyp = (2*(iy+iypm)+1)*2**(j_out-1-j)
!!$                 iyp = (1-prd(2))*iyp+prd(2)*MOD(iyp+3*nxyz_out(2),nxyz_out(2))
!!$                 c_predict = c_predict + wgh_updt_interp(iypm,iy_even,j,wlt_fmly,1,2) * u_out(ix,iyp,iz)
!!$              END DO
!!$              u_out(ix,iy_even,iz) = u_out(ix,iy_even,iz) - c_predict
!!$           END DO
!!$           DO iy = 1, mxyz(2)*2**(j-1)
!!$              iy_odd = (2*iy-1)*2**(j_out-1-j)
!!$              iy_l   = -MIN(iy,n_prdct(wlt_fmly))
!!$              iy_h   = iy_l+2*n_prdct(wlt_fmly)-1
!!$              iy_h   = MIN(iy_h,mxyz(2)*2**(j-1)-iy)
!!$              iy_l   = iy_h-2*n_prdct(wlt_fmly)+1
!!$              iy_l = (1-prd(2))*MAX(iy_l,-iy) + prd(2)*(-n_prdct(wlt_fmly))
!!$              iy_h = (1-prd(2))*MIN(iy_h,mxyz(2)*2**(j-1)-iy) + prd(2)*(n_prdct(wlt_fmly) - 1)
!!$              IF  (iy_l+iy_h+1 < 0 .AND. iy_h >= 0 .AND. prd(2) ==0 ) THEN                             ! the right boundary
!!$                 iy_l = MAX(iy_l,-(iy_h+1)-n_assym_prdct(wlt_fmly,0),-iy)
!!$              ELSE IF  (iy_l+iy_h+1 < 0 .AND. iy_h == -1 .AND. prd(2) ==0 ) THEN                       ! right on the right boundary
!!$                 iy_l = MAX(iy_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-iy )
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l < 0 .AND. prd(2) ==0 ) THEN                         !  the left boundary
!!$                 iy_h = MIN(iy_h,-iy_l-1+n_assym_prdct(wlt_fmly,0),mxyz(2)*2**(j-1)-iy )
!!$              ELSE IF  (iy_l+iy_h+1 > 0 .AND. iy_l == 0 .AND. prd(2) ==0 ) THEN                        ! right on the left boundary
!!$                 iy_h = MIN(iy_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(2)*2**(j-1)-iy)   
!!$              END IF
!!$              c_predict = 0.0_pr
!!$              DO iypm = iy_l, iy_h
!!$                 iyp = (iy+iypm)*2**(j_out-j)
!!$                 iyp = (1-prd(2))*iyp+prd(2)*MOD(iyp+3*nxyz_out(2),nxyz_out(2))
!!$                 c_predict = c_predict + wgh_prdct_interp(iypm,iy_odd,j,wlt_fmly,1,2) * u_out(ix,iyp,iz)
!!$              END DO
!!$              u_out(ix,iy_odd,iz) = 2.0_pr*u_out(ix,iy_odd,iz) + c_predict
!!$           END DO
!!$        END DO
!!$     END DO
!!$!
!!$!*********** transform in x-direction *********************
!!$!        
!!$     DO iz=0,mxyz(3)*2**(jd*(j_out-1))-prd(3),2**(j_out-j-1)
!!$        DO iy=0,mxyz(2)*2**(j_out-1)-prd(2),2**(j_out-j-1)
!!$           DO ix = 0, mxyz(1)*2**(j-1)-prd(1)
!!$              ix_even = ix*2**(j_out-j)
!!$              c_predict = 0.0_pr
!!$              ix_l = - MIN (ix, n_updt(wlt_fmly))
!!$              ix_h = ix_l + 2*n_updt(wlt_fmly) - 1
!!$              ix_h = MIN (ix_h, mxyz(1)*2**(j-1)-ix-1)
!!$              ix_l = ix_h - 2*n_updt(wlt_fmly) + 1
!!$              ix_l = (1-prd(1))*MAX(ix_l,-ix) + prd(1)*(-n_updt(wlt_fmly))
!!$              ix_h = (1-prd(1))*MIN(ix_h,mxyz(1)*2**(j-1)-ix-1) + prd(1)*(n_updt(wlt_fmly) - 1)
!!$              IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(1) == 0) THEN                               ! the right boundary
!!$                 ix_l = MAX(ix_l,-(ix_h+1)-n_assym_updt(wlt_fmly,0),-ix)
!!$              ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(1) == 0) THEN                         ! right on the right boundary
!!$                 ix_l = MAX(ix_l,-1-n_assym_updt_bnd(wlt_fmly,0),-ix)
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(1) == 0) THEN                          !  the left boundary
!!$                 ix_h = MIN(ix_h,-ix_l-1+n_assym_updt(wlt_fmly,0),mxyz(1)*2**(j-1)-ix-1)
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(1) == 0) THEN                         ! right on the left boundary
!!$                 ix_h = MIN(ix_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(1)*2**(j-1)-ix-1)   
!!$              END IF
!!$              DO ixpm = ix_l, ix_h
!!$                 ixp = (2*(ix+ixpm)+1)*2**(j_out-1-j)
!!$                 ixp = (1-prd(1))*ixp+prd(1)*MOD(ixp+3*nxyz_out(1),nxyz_out(1))
!!$                 c_predict = c_predict + wgh_updt_interp(ixpm,ix_even,j,wlt_fmly,1,1) * u_out(ixp,iy,iz)
!!$              END DO
!!$              u_out(ix_even,iy,iz) = u_out(ix_even,iy,iz) - c_predict
!!$           END DO
!!$           DO ix = 1, mxyz(1)*2**(j-1)
!!$              ix_odd = (2*ix-1)*2**(j_out-1-j)
!!$              ix_l   = -MIN(ix,n_prdct(wlt_fmly))
!!$              ix_h   = ix_l+2*n_prdct(wlt_fmly)-1
!!$              ix_h   = MIN(ix_h,mxyz(1)*2**(j-1)-ix)
!!$              ix_l   = ix_h-2*n_prdct(wlt_fmly)+1
!!$              ix_l = (1-prd(1))*MAX(ix_l,-ix) + prd(1)*(-n_prdct(wlt_fmly))
!!$              ix_h = (1-prd(1))*MIN(ix_h,mxyz(1)*2**(j-1)-ix) + prd(1)*(n_prdct(wlt_fmly) - 1)
!!$              IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(1) ==0 ) THEN                             ! the right boundary
!!$                 ix_l = MAX(ix_l,-(ix_h+1)-n_assym_prdct(wlt_fmly,0),-ix)
!!$              ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(1) ==0 ) THEN                       ! right on the right boundary
!!$                 ix_l = MAX(ix_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-ix )
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(1) ==0 ) THEN                         !  the left boundary
!!$                 ix_h = MIN(ix_h,-ix_l-1+n_assym_prdct(wlt_fmly,0),mxyz(1)*2**(j-1)-ix )
!!$              ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(1) ==0 ) THEN                        ! right on the left boundary
!!$                 ix_h = MIN(ix_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(1)*2**(j-1)-ix)   
!!$              END IF
!!$              c_predict = 0.0_pr
!!$              DO ixpm = ix_l, ix_h
!!$                 ixp = (ix+ixpm)*2**(j_out-j)
!!$                 ixp = (1-prd(1))*ixp+prd(1)*MOD(ixp+3*nxyz_out(1),nxyz_out(1))
!!$                 c_predict = c_predict + wgh_prdct_interp(ixpm,ix_odd,j,wlt_fmly,1,1) * u_out(ixp,iy,iz)
!!$              END DO
!!$              u_out(ix_odd,iy,iz) = 2.0_pr*u_out(ix_odd,iy,iz) + c_predict
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END DO
!!$
!!$
!!$  IF( prd(1) == 1 ) u_out(nxyz_out(1),:,:)=u_out(0,:,:);
!!$  IF( prd(2) == 1 ) u_out(:,nxyz_out(2),:)=u_out(:,0,:); 
!!$  IF( prd(3) == 1 ) u_out(:,:,nxyz_out(3))=u_out(:,:,0); 

  END SUBROUTINE c_wlt_trns_interp

  !
  !-------- set weights for wavelet transform
  !
  SUBROUTINE c_wlt_trns_interp_setup(j_out, nxyz_out, max_nxyz_out, xx_out )
    USE precision
    USE wlt_vars   ! dim
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: j_out, nxyz_out(1:3), max_nxyz_out
    REAL (pr) , INTENT(IN) ::  xx_out(0:max_nxyz_out,1:dim)
    INTEGER :: wlt_fmly
    INTEGER :: i, k, ii, j, ix, ix_l, ix_h , ix_odd, ix_even, idim, ixpm

    !------------ arrays used for indx_DB --------------------
    INTEGER :: j_df, j_lv, wlt_type, face_type, ishift, ibndr
    INTEGER :: face_dim, face_val
    INTEGER, DIMENSION(dim) :: wlt, face, ivec
    INTEGER, DIMENSION(0:dim) :: i_p, i_p_face, i_p_wlt
    LOGICAL, DIMENSION(:,:), ALLOCATABLE :: face_assigned
    !---------------------------------------------------------

    PRINT *, 'c_wlt_trns_interp_setup() is not ready for db_tree'
    STOP
!!$!------------ copied from indices, IREG=-1
!!$    !Creating lv_intrnl, lv_bnd, & indx from indx_DB
!!$    i_p(0) = 1
!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$    IF(ALLOCATED(lv_intrnl)) DEALLOCATE(lv_intrnl)
!!$    ALLOCATE(lv_intrnl(0:j_lev))
!!$    face = 0 
!!$    face_type = SUM((face+1)*i_p_face(0:dim-1))
!!$    lv_intrnl(0) = 0
!!$    DO j = 1, j_lev
!!$       lv_intrnl(j) = lv_intrnl(j-1)
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO j_df = j, j_lev
!!$             lv_intrnl(j) = lv_intrnl(j) + indx_DB(j_df,wlt_type,face_type,j)%length  
!!$          END DO
!!$       END DO
!!$    END DO
!!$    nwlt = lv_intrnl(j_lev)
!!$    IF(ALLOCATED(lv_bnd)) DEALLOCATE(lv_bnd) !changed
!!$    ALLOCATE(lv_bnd(0:3,1:2*dim,0:j_lev)) !changed
!!$    IF(ALLOCATED(face_assigned)) DEALLOCATE(face_assigned)
!!$    ALLOCATE(face_assigned(0:3**dim-1,1:j_mx))
!!$    face_assigned = .FALSE.
!!$    face_assigned((3**dim-1)/2,:) = .TRUE. !internal points
!!$    IF( MINVAL(prd(1:dim)) == 0 ) THEN !non-periodic at least in one direction
!!$       DO i=1,2*dim
!!$          ibnd(i) = i
!!$          face_dim = 0
!!$          IF(ibnd(i) == 1 .AND. prd(1) == 0) THEN 
!!$             !left  boundary (xmin)
!!$             face_dim = 1
!!$             face_val =-1
!!$          ELSE IF(ibnd(i) == 2 .AND. prd(1) == 0) THEN 
!!$             !right boundary (xmax)
!!$             face_dim = 1
!!$             face_val = 1
!!$          ELSE IF(ibnd(i) == 3 .AND. prd(2) == 0) THEN 
!!$             !bottom boundary (ymin)
!!$             face_dim = 2
!!$             face_val =-1
!!$          ELSE IF(ibnd(i) == 4 .AND. prd(2) == 0) THEN 
!!$             !top boundary (ymax)
!!$             face_dim = 2
!!$             face_val = 1
!!$          ELSE IF(dim == 3 .and. ibnd(i) == 5 .AND. prd(3) == 0) THEN 
!!$             !bottom boundary (zmin)
!!$             face_dim = 3
!!$             face_val =-1
!!$          ELSE IF(dim == 3 .and. ibnd(i) == 6 .AND. prd(3) == 0) THEN 
!!$             !top boundary (zmax)
!!$             face_dim = 3
!!$             face_val = 1
!!$          END IF
!!$          IF(face_dim /= 0) THEN
!!$             DO j=1,j_lev  !--- the following do-loop changed to set up indicies for multilevel calculations.
!!$                lv_bnd(0,i,j) = nwlt+1 
!!$                lv_bnd(1,i,j) = nwlt   
!!$                DO face_type = 0, 3**dim - 1
!!$                   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$                   IF( face(face_dim) == face_val .AND. .NOT.face_assigned(face_type,j) ) THEN
!!$                      face_assigned(face_type,j) = .TRUE.
!!$                      DO wlt_type = MIN(j-1,1),2**dim-1
!!$                         DO j_df = j, j_lev
!!$                            nwlt = nwlt + indx_DB(j_df,wlt_type,face_type,j)%length
!!$                            lv_bnd(1,i,j) = lv_bnd(1,i,j) + indx_DB(j_df,wlt_type,face_type,j)%length
!!$                         END DO
!!$                      END DO
!!$                   END IF
!!$                END DO
!!$             END DO
!!$          END IF
!!$       END DO
!!$    END IF
!!$    DEALLOCATE(face_assigned)
!!$    ! update the lv_bnd(2:3, , ) 
!!$    ! The 2:3 indices are for mappign the bnd points to the end of a lower level 
!!$    ! in the flat u array. Used in diff_aux()
!!$    DO j=1,j_lev
!!$       i = 1
!!$       lv_bnd(2,i,j) = lv_intrnl(j) + 1
!!$       lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
!!$       DO i=2,2*dim
!!$          lv_bnd(2,i,j) = lv_bnd(3,i-1,j) + 1
!!$          lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
!!$       END DO
!!$    END DO
!!$    IF(ALLOCATED(indx)) DEALLOCATE(indx)
!!$    ALLOCATE(indx(1:nwlt,1:3))
!!$    DO j = 1, j_lev
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO face_type = 0, 3**dim - 1
!!$             DO j_df = j, j_lev
!!$                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
!!$                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
!!$                   indx(i,1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
!!$
!!$!-------------------------------------------------------------
!!$
!!$  IF( ALLOCATED(wgh_updt_interp) ) DEALLOCATE(wgh_updt_interp)
!!$  IF( ALLOCATED(wgh_prdct_interp) ) DEALLOCATE(wgh_prdct_interp)
!!$  ALLOCATE( wgh_updt_interp(-2*MAXVAL(n_updt):2*MAXVAL(n_updt),0:MAXVAL(nxyz_out),j_out-1,0:n_wlt_fmly,1,1:3))
!!$     wgh_updt=0.0_pr
!!$  ALLOCATE( wgh_prdct_interp(-2*MAXVAL(n_prdct):2*MAXVAL(n_prdct),0:MAXVAL(nxyz_out),j_out-1,0:n_wlt_fmly,1,1:3) )   
!!$  !--Initialize arrays
!!$  wgh_updt_interp  = 0.0_pr 
!!$  wgh_prdct_interp = 0.0_pr
!!$
!!$  DO wlt_fmly = 0, n_wlt_fmly
!!$  DO j = 1, j_out-1
!!$     DO idim =1,dim
!!$        DO ix = 1, mxyz(idim)*2**(j-1)
!!$           ix_odd = (2*ix-1)*2**(j_out-1-j)
!!$           ix_l   = -MIN(ix,n_prdct(wlt_fmly))
!!$           ix_h   = ix_l+2*n_prdct(wlt_fmly)-1
!!$           ix_h   = MIN(ix_h,mxyz(idim)*2**(j-1)-ix)
!!$           ix_l   = ix_h-2*n_prdct(wlt_fmly)+1
!!$           ix_l = (1-prd(idim))*MAX(ix_l,-ix) + prd(idim)*(-n_prdct(wlt_fmly))
!!$           ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix) + prd(idim)*(n_prdct(wlt_fmly) - 1)
!!$           IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) ==0 ) THEN! the right boundary
!!$              ix_l = MAX(ix_l,-(ix_h+1)-n_assym_prdct(wlt_fmly,0),-ix)
!!$           ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) ==0 ) THEN! right on the right boundary
!!$              ix_l = MAX(ix_l,-1-n_assym_prdct_bnd(wlt_fmly,0),-ix )
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) ==0 ) THEN!  the left boundary
!!$              ix_h = MIN(ix_h,-ix_l-1+n_assym_prdct(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix)
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) ==0 ) THEN! right on the left boundary
!!$              ix_h = MIN(ix_h,n_assym_prdct_bnd(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix)   
!!$           END IF
!!$           DO ixpm = ix_l, ix_h
!!$              wgh_prdct_interp(ixpm,ix_odd,j,wlt_fmly,1,idim)= &
!!$                   wgh (ixpm, ix_odd, ix_l, ix_h, 2**(j_out-1-j), prd(idim), &
!!$                   nxyz_out(idim), xx_out(0:nxyz_out(idim),idim))
!!$           END DO
!!$        END DO
!!$        DO ix = 0, mxyz(idim)*2**(j-1)-prd(idim) 
!!$           ix_even = ix*2**(j_out-j)
!!$           ix_l = - MIN (ix, n_updt(wlt_fmly))
!!$           ix_h = ix_l + 2*n_updt(wlt_fmly) - 1
!!$           ix_h = MIN (ix_h, mxyz(idim)*2**(j-1)-ix-1)
!!$           ix_l = ix_h - 2*n_updt(wlt_fmly) + 1
!!$           ix_l = (1-prd(idim))*MAX(ix_l,-ix) + prd(idim)*(-n_updt(wlt_fmly))
!!$           ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix-1) + prd(idim)*(n_updt(wlt_fmly) - 1)
!!$           IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) == 0) THEN                               ! the right boundary
!!$              ix_l = MAX(ix_l,-(ix_h+1)-n_assym_updt(wlt_fmly,0),-ix)
!!$           ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) == 0) THEN                        ! right on the right boundary
!!$              ix_l = MAX(ix_l,-1-n_assym_updt_bnd(wlt_fmly,0),-ix)
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) == 0) THEN                          !  the left boundary
!!$              ix_h = MIN(ix_h,-ix_l-1+n_assym_updt(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix-1)
!!$           ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) == 0) THEN                         ! right on the left boundary
!!$              ix_h = MIN(ix_h,n_assym_updt_bnd(wlt_fmly,0),mxyz(idim)*2**(j-1)-ix-1)   
!!$           END IF
!!$           DO ixpm = ix_l, ix_h
!!$              wgh_updt_interp(ixpm,ix_even,j,wlt_fmly,1,idim) = &
!!$                   wgh (ixpm, ix_even, ix_l, ix_h, 2**(j_out-1-j), prd(idim), nxyz_out(idim), xx_out(0:nxyz_out(idim),idim))
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END DO
!!$  END DO


  END SUBROUTINE c_wlt_trns_interp_setup

  !free weights arrays for wavelet interpolation
  SUBROUTINE c_wlt_trns_interp_free()
    USE precision
    IMPLICIT NONE

    PRINT *, 'c_wlt_trns_interp_free() is not ready for db_tree'
    STOP
!!$    DEALLOCATE (wgh_updt_interp, wgh_prdct_interp)

  END SUBROUTINE c_wlt_trns_interp_free


  !***********************************************************
  !* Do grid adaptation 
  ! 
  ! arguments
  ! flag  - 0 = in startup code, 1 in main loop
  !***********************************************************
#define ADAPT_GRIDDEBUG
  SUBROUTINE adapt_grid( flag ,  leps , j_lev_old , j_lev_a, j_mn, j_mx, nxyz_a, ij_adj,&
       adj_type, scl ,new_grid)
    USE precision
    USE share_consts
    USE pde
    USE sizes            ! nwlt
    USE field
    USE db_tree          ! ..._DB
    USE debug_vars
    USE parallel         ! par_size
    IMPLICIT NONE

    INTEGER , INTENT (IN)     :: j_mn, j_mx
    LOGICAL , INTENT (INOUT) :: new_grid
    INTEGER , INTENT (INOUT ) :: j_lev_a , j_lev_old
    INTEGER , INTENT (IN)     :: flag  
    INTEGER , INTENT (INOUT ) , DIMENSION(3) :: nxyz_a
    INTEGER, DIMENSION(-1:1)  , INTENT (IN) :: ij_adj, adj_type
    REAL (pr) , INTENT (IN)   :: leps 
    REAL (pr) , INTENT (IN)   :: scl(1:n_var)
    INTEGER :: wlt_fmly, trnsf_type
    !  LOGICAL :: startup ! true is we are inthe startup part of the code.
    LOGICAL :: mask(1:n_var) ! 
    INTEGER :: i, ii, j, ie, k, nwlt_new
    INTEGER :: wlt_type, face_type, id, id1, proc, ixyz(dim)
#ifdef ADAPT_GRIDDEBUG
    INTEGER, PARAMETER :: DU = 554
#endif

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1           ! (Fortran's native pointer)
#endif

    
    !***********************************************************
    !* Start grid adaptation criteria
    !***********************************************************
#ifdef ADAPT_GRIDDEBUG
    OPEN (UNIT=DU, FILE='debug.adapt_grid'//par_rank_str)
    IF ( BTEST(debug_level,2) ) THEN
       WRITE (DU,*) 'proc=',par_rank
       WRITE (DU,*) 'entering ADAPT_GRID: j_lev=',j_lev,'j_lev_a=',j_lev_a,'j_lev_old=',j_lev_old, 'proc=',par_rank
       WRITE (DU,*) 'nwlt=',nwlt
       WRITE (DU,*) 'n_var_adapt=',n_var_adapt
       CALL count_DB (MAXLIST=list_gho, FILE=DU, VERB=.TRUE.)
    END IF
#endif


    j_lev_old = j_lev
    nwlt_old = nwlt

    CALL significant_wlt_DB (scl(1:n_var)*leps, n_var_adapt(1:n_var,flag), 1, n_var, j_lev_old, par_rank, par_rank)


    !CALL DB_PRINT_INFO
#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after significant ================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev=",I3)') j_lev
       WRITE (DU,'("j_lev_a=",I3)') j_lev_a
       WRITE (DU,'("j_lev_old=",I3)') j_lev_old
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif

    CALL adjacent_wlt_DB (ij_adj, adj_type, par_rank, par_rank)


    !CALL DB_PRINT_INFO
#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after adjacent ===================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev=",I3)') j_lev
       WRITE (DU,'("j_lev_a=",I3)') j_lev_a
       WRITE (DU,'("j_lev_old=",I3)') j_lev_old
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif

    CALL add_nodes_DB (j_lev)


#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after add_nodes ==================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif

    
    IF(BNDzone) THEN
       CALL bnd_zone_DB (j_lev)
       
#ifdef ADAPT_GRIDDEBUG
       IF( BTEST(debug_level,2) ) THEN
          WRITE (DU,'(" ")')
          WRITE (DU,'("==================== after bnd_zones ==================")')
          CALL count_DB (MAXLIST=list_gho, FILE=DU)
          WRITE (DU,'("=======================================================")')
          WRITE (DU,'(" ")')
       END IF
#endif
    END IF

    !***********************************************************
    !* End grid adaptation criteria
    !***********************************************************

    !***********************************************************
    !* Special Grid adaptation criteria within zone
    !***********************************************************

    
    CALL zone_wlt_DB (j_lev,j_mn)
    
    
    !CALL DB_PRINT_INFO
#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after zone_wlt ===================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif
    
    
    
    !------------- Performing a reconstruction check  ----------
    DO trnsf_type =0,n_trnsf_type
       DO wlt_fmly = 0, n_wlt_fmly
          CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_adj)!, par_rank, par_rank)
       END DO
    END DO

    

    
#ifdef MULTIPROC
    ! start from j_mn+1 since j_mn and lower levels has been added anyway in adjacent_DB
    CALL make_list_and_inform (j_mn+1, list_sig, pos_adj)
    ! clean nodes marked as from other processors
    CALL DB_clean_other_proc_nodes
#endif
    
    
    ! indices_tree() will be sweeping through sig list
    ! so, move zero (or old) id from sig_list to ghost
    CALL DB_move_zero_sig_to_gho
    

    !CALL DB_PRINT_INFO
#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after reconstruction_check =======")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev=",I3)') j_lev
       WRITE (DU,'("j_lev_a=",I3)') j_lev_a
       WRITE (DU,'("j_lev_old=",I3)') j_lev_old
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif




    ! Note must call indices again with last arg 1 to initialize deriviatives
    ! for elliptic solver (analytic solution). This needs to be fixed to work
    ! in both cases.

    CALL indices_tree (nwlt_old, nwlt, new_grid, j_lev_old, j_lev, j_mn, j_mx, 1)


#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after indices_tree =======")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)!, VERB=.TRUE.)
       WRITE (DU,*) 'after indices, j_lev    =',j_lev
       WRITE (DU,*) 'after indices, j_lev_a  =',j_lev_a
       WRITE (DU,*) 'after indices, j_lev_old=',j_lev_old
       WRITE (DU,*) 'after indices, new_grid =',new_grid
       WRITE (DU,*) 'nwlt_old=',nwlt_old,'nwlt=',nwlt
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif

    
    ! add ghosts (parallel version requires some preparation and cleaning)
    CALL DB_move_zero_sig_to_gho    
    !CALL DB_PRINT_INFO
#ifdef MULTIPROC
    CALL add_ghost_DB_parallel_antea
#endif
    CALL add_ghost_DB
#ifdef MULTIPROC
    CALL add_ghost_DB_parallel_postea
#endif
    
!!$    IF (par_rank.EQ.1) THEN
!!$       DO proc = 0,0 !0, par_size-1
!!$          DO j = 1, j_mx
!!$             DO wlt_type = MIN(j-1,1),2**dim - 1
!!$                DO face_type = 0, 3**dim - 1
!!$                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_gho)
!!$                   IF(ii > 0) THEN
!!$                      
!!$                      DO WHILE (is_ok(c_pointer))
!!$                         CALL DB_get_coordinates_by_pointer (c_pointer,ixyz)
!!$                         CALL DB_get_id_by_pointer (c_pointer,id)
!!$                         PRINT *,'ixyz(2,1)',ixyz(2),ixyz(1),'id',id
!!$
!!$                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_gho)
!!$                         c_pointer = c_pointer1
!!$                      END DO
!!$                      
!!$                   END IF
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END IF
    !CALL DB_PRINT_INFO

    CALL indices_DB (par_rank, par_rank)


    !CALL DB_PRINT_INFO
#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== after add_ghost ==================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU) !, VERB=.TRUE.)
       WRITE (DU,'("j_lev=",I3)') j_lev
       WRITE (DU,'("j_lev_a=",I3)') j_lev_a
       WRITE (DU,'("j_lev_old=",I3)') j_lev_old
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
#endif
    

    !
    !------------- Performing a reconstruction check  ----------
    !
    DO trnsf_type =0,0
       DO wlt_fmly = 0, n_wlt_fmly   
          CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_gho)!, par_rank, par_rank)
!!$     PRINT *,'wlt_fmly=',wlt_fmly,'trnsf_type=',trnsf_type
!!$     CALL COUNT_DB
       END DO
    END DO


#ifdef MULTIPROC
    ! synchronize ghosts (they may be added to all the lists)
    ! so, search list_all and add required nodes as ghosts
    CALL make_list_and_inform (1, list_all, pos_gho)
    ! clean nodes marked as from other processors
    CALL DB_clean_other_proc_nodes
#endif


#ifdef ADAPT_GRIDDEBUG
    IF ( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("============== after reconstruction_check ghost =======")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev    =",I3)') j_lev
       WRITE (DU,'("j_lev_a  =",I3)') j_lev_a
       WRITE (DU,'("j_lev_old=",I3)') j_lev_old
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
       DO i=1,n_var
          WRITE (DU,'("MAXVAL(u_old/u)=",E17.10,"/",E17.10)') MAXVAL(ABS(u_old(:,i))), MAXVAL(ABS(u(:,i)))
       END DO
       WRITE (DU,'("nwlt/nwlt_old=",I8,"/",I8)') nwlt, nwlt_old
    END IF
#endif
    
    
    
    IF (nwlt /= nwlt_old) THEN
       DEALLOCATE (u)  
       ALLOCATE   (u(1:nwlt,1:n_var)) 
       u = 0.0_pr
       
       IF( flag == 0 ) THEN !adapting to initial condition
          IF( ALLOCATED(f) ) DEALLOCATE (f)  
          ALLOCATE   (f(1:nwlt,1:n_integrated))  !startup case  
          f = 0.0_pr !startup case 
       END IF
    END IF
    
!!$  PRINT *, 'before DB_update_type_level'
!!$  CALL count_DB
    CALL DB_update_type_level
!!$  PRINT *, 'after DB_update_type_level'
!!$  CALL count_DB


    !************ Inverse Wavelet Transform ****************
    ! Do inverse wlt transform on n_var_interpolate variables (logical mask)
    mask = n_var_interpolate(:,flag)

!!$    IF (par_rank.EQ.1) THEN
!!$       PRINT *, '------------------------------ #1 terminated --------------------------------'
!!$       CALL parallel_finalize; STOP
!!$    END IF
!!$    PAUSE

!!$    CALL DB_PRINT_INFO
#ifdef MULTIPROC
    ! add nodes which are required for the transform inside the current processor
    ! (some of these nodes may belong to other processors)
    DO trnsf_type =0, 0
       DO wlt_fmly = 0, n_wlt_fmly
          CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_adj)!, par_rank, par_rank)
       END DO
    END DO
    ! make list and request the required nodes
    ! (provide the mask which variables are required)
    CALL make_list_and_request (n_var_interpolate(1,flag), n_var, list_sig, j_mx)
#endif

!!$    CALL DB_PRINT_INFO
    

#ifdef ADAPT_GRIDDEBUG
    WRITE (DU,*) 'before transform: j_lev=',j_lev,'mask',mask
    DO i=1,n_var
       WRITE (DU,'("MAXVAL(ABS(u_in(:,",I2,")))=",E17.10)') i, MAXVAL(ABS(u(:,i)))
    END DO
#else
    IF ( BTEST(debug_level,2) ) THEN
       PRINT *, 'before transform: j_lev=',j_lev,'mask',mask
       DO i=1,n_var
          WRITE (*,'("MAXVAL(ABS(u_in(:,",I2,")))=",E17.10)') i, MAXVAL(ABS(u(:,i)))
       END DO
    END IF
#endif


    
    DO i = 1,n_var !modify later with flag write_DB ....
       IF( mask(i) ) THEN
          CALL wlt_trns_DB (u(:,n_var_index(i)), nwlt, i, i, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_NOT_UPDATE_DB_FROM_U)
       END IF
    END DO
    


#ifdef ADAPT_GRIDDEBUG
    DO i=1,n_var
       WRITE (DU,'("MAXVAL(ABS(u_out(:,",I2,")))=",E17.10)') i, MAXVAL(ABS(u(:,i)))
    END DO
#else
    IF ( BTEST(debug_level,2) ) THEN
       DO i=1,n_var
          WRITE (*,'("MAXVAL(ABS(u_out(:,",I2,")))=",E17.10)') i, MAXVAL(ABS(u(:,i)))
       END DO
    END IF
#endif
    
    

    IF (n_var_exact > 0) THEN
       IF( ALLOCATED(u_ex) ) DEALLOCATE (u_ex)  
       ALLOCATE   (u_ex(1:nwlt,1:n_var_exact)) 
       u_ex = 0.0_pr
    END IF

    
#ifdef MULTIPROC
    ! clean nodes marked as from other processors
    CALL DB_clean_other_proc_nodes
#endif
    
    


    ! delete nodes with zero id from all link-lists (and from db if possible)       
    CALL DB_update_DB

    ! sweep the given list and set function values to 0 and 0.0_pr  
    CALL clean_DB(list_gho,.TRUE.,.TRUE.)
    
    ! set all id bits to zero excepting pos_old bit
    CALL clean_id_DB(list_gho)
    






    LOOP_J: DO proc = par_rank, par_rank !0, par_size-1
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_id_by_pointer (c_pointer,id)
                      id1=IBSET(id,pos_old)
                      CALL DB_set_id_by_pointer (c_pointer,id1)
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_id_by_pointer (c_pointer,id)
                      id1=IBSET(id,pos_old)
                      CALL DB_set_id_by_pointer (c_pointer,id1)
                      CALL DB_get_next_type_level_node (c_pointer)
#endif      
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO LOOP_J
    

#ifdef ADAPT_GRIDDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== end of adapt_grid ================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev      = ", I6)') j_lev
       WRITE (DU,'("j_lev_a    = ", I6)') j_lev_a
       WRITE (DU,'("j_lev_old  = ", I6)') j_lev_old
       WRITE (DU,*) 'new_grid=', new_grid
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
       !CALL DB_print_info
    END IF
#endif

    ! MOVED in front of DB_update_DB
    IF( BTEST(debug_level,0) ) &            ! set used in main global variable nwlt_p_ghost
         CALL count_DB( OUTPUT=.FALSE. )    ! without printing of output in count_DB
    
    
!!$    ! delete nodes with zero id from all link-lists (and from db if possible)
!!$    ! we need it here to clean ghost list (with all the points' IDs set to zero already)
!!$    CALL DB_update_DB
!!$
!!$    CALL DB_print_info


#ifdef ADAPT_GRIDDEBUG
    CLOSE (DU)
#undef ADAPT_GRIDDEBUG
#endif
    

  END SUBROUTINE adapt_grid



  !
  ! Initialize new Field data base
  !
#define INIT_DBDEBUG
  SUBROUTINE init_DB (nwlt_old_local, nwlt_local, nwltj_old, nwltj, new_grid,&
       j_lev_old, j_lev_a, j_mn_l, j_mx_l, max_nxyz, nxyz_a, IC_from_restart_file)
    USE precision
    USE user_case_db            ! max_dim, n_var_db
    USE pde                     ! n_var, nwlt
    USE share_consts
    USE field
    USE wlt_vars                ! nxyz
    USE io_3D_vars              ! IC_from_file
    USE additional_nodes        ! initialize_additional_nodes
    USE db_tree                 ! ..._DB
    USE parallel                ! par_size
    USE util_vars               ! x
!!$    USE debug_vars ! debug_print_u()


    IMPLICIT NONE
    INTEGER, INTENT (IN) :: j_mn_l, j_mx_l, max_nxyz, nxyz_a(1:3) 
    INTEGER, INTENT (INOUT) :: j_lev_old, nwlt_local, nwlt_old_local, nwltj, nwltj_old, j_lev_a
    LOGICAL, INTENT (INOUT) :: new_grid
    LOGICAL, INTENT (IN)    ::  IC_from_restart_file ! true if restart or IC from restart file
    INTEGER :: wlt_fmly, trnsf_type, ireg, i, j_mn
    LOGICAL :: mask(1:n_var) 
    INTEGER :: ii, j, ie, k
    INTEGER :: flag, wlt_type, face_type, id, id1, proc

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1           ! (Fortran's native pointer)
#endif

    REAL (pr), DIMENSION (n_var) :: c_diff
    INTEGER :: ixyz(dim), nwlt_tmp

#ifdef INIT_DBDEBUG
    INTEGER, PARAMETER :: DU = 553
    OPEN (UNIT=DU, FILE='debug.init_db'//par_rank_str)
#endif

    IF(IC_restart) THEN
       flag = 1
    ELSE
       flag = 0
    END IF
    !
    ! If we are restarting we use j_mn as the lowest level instead of j_mn_init.
    !
    IF((IC_restart .OR. (IC_from_file .AND. IC_file_fmt == 0)) ) THEN
       j_mn = j_mn_l
    ELSE
       j_mn = j_mn_init
    END IF
    
    CALL init_DB_tree( n_var_db ) !use max_dim in the future

    CALL initialize_additional_nodes

    !
    ! Set flag for indices, ireg = 0 normal, or ireg=-1 for restart
    ! IC_file_fmt == 0 means native restart file format
    IF( IC_from_restart_file ) THEN
       ireg=-1
    ELSE
       ireg = 0
    END IF

    CALL indices_tree (nwlt_old_local, nwlt_local, new_grid, j_lev_old, j_lev_a, j_mn, j_mx_l, ireg)

!!$    IF ( IC_restart.OR. &
!!$         (IC_from_file .AND. IC_file_fmt == 0).OR. &
!!$         IC_from_restart_file ) &                               ! case of post-processing call
!!$         CALL rearrange_u (j_lev_old)
!!$    ! this is done insure correct orderiing in u(1:nwlt,:) array
!!$    !   (i) the order of the array is DB dependent
!!$    !  (ii) U is saved in the order specific to database
!!$    ! (iii) it looks like other subroutines assume db_wrk ordering of U


    
    ! add ghosts (parallel version requires some preparation and cleaning)
    CALL DB_move_zero_sig_to_gho
#ifdef MULTIPROC
    CALL add_ghost_DB_parallel_antea
#endif
    CALL add_ghost_DB
#ifdef MULTIPROC
    CALL add_ghost_DB_parallel_postea ( CLEAN=.FALSE. )
#endif
    
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("================= init_DB: after add_ghosts_DB ========")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev=",I3)') j_lev
       WRITE (DU,'(" ")')
    END IF
#endif

    CALL indices_DB (par_rank, par_rank)

    IF( .NOT. IC_from_restart_file )  THEN
       ! If not restarting 
       ! Allocate field variables
       ALLOCATE (  u(1:nwlt_local,1:n_var), f(1:nwlt_local,1:n_integrated))
       f = 0.0_pr ; u = 0.0_pr
       
       IF(n_var_exact > 0) THEN
          ALLOCATE ( u_ex(1:nwlt_local,1:n_var_exact) )
          u_ex = 0.0_pr
       END IF
    ELSE
!!!!!!!!!!!!!!!! OLEG: test if I can onlywrite it to DB while INV transform
       CALL update_db_from_u(  u , nwlt_local ,n_var  , 1, n_var, 1  )
    END IF

    ALLOCATE (   u_old(1:nwlt_local,1:n_var))
    u_old = u ! we start with u_old and then in adapt grid the adapted data will be put in u
    
    

#ifdef MULTIPROC
    ! this is required for c_diff_fast(), which may be called right after
    ! init_DB() in user_initial_conditions(), before adapt_grid()
    !
    ! add nodes which are required for the transform inside the current processor
    ! (some of these nodes may belong to other processors)
    DO trnsf_type =0, 0
       DO wlt_fmly = 0, n_wlt_fmly
          CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_adj)
       END DO
    END DO
    ! value synchronization will be done directly in c_diff_fast(),
    ! after the value of u is known
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,4) ) THEN
       WRITE (DU,'("=======================================================")')
       WRITE (DU,*) 'after adding neighbours in init_DB at proc', par_rank
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'(" ")')
    END IF
#endif
#endif


    !
    ! reconstruction check if restarting or in multiprocessor mode, which is
    ! required for c_diff_fast()
    IF( IC_from_restart_file.OR.par_size.GT.1 ) THEN
       DO trnsf_type =0, 0
          DO wlt_fmly = 0, n_wlt_fmly   
             CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_gho, pos_gho)
          END DO
       END DO
#ifdef MULTIPROC
       ! synchronize ghosts (they may be added to all the lists)
       ! so, search list_all and add required nodes as ghosts
       CALL make_list_and_inform (1, list_all, pos_gho)
!!$       ! clean nodes marked as from other processors
!!$       CALL DB_clean_other_proc_nodes
#endif
    END IF
    
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'("=== init_DB: after indices_DB and reconstruction check ghosts ==")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'("j_lev=",I3)') j_lev
       WRITE (DU,'(" ")')
    END IF
#endif

    CALL DB_update_type_level

#ifdef INIT_DBDEBUG
    IF ( BTEST(debug_level,4) ) THEN
       WRITE (DU,*) 'after DB_update_type_level'
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'(" ")')
    END IF
#endif    
    
    IF(IC_from_restart_file ) THEN ! if restart or IC from restart file
#ifdef MULTIPROC
       ! add nodes which are required for the transform inside the current processor
       ! (some of these nodes may belong to other processors)
       DO trnsf_type =0, 0
          DO wlt_fmly = 0, n_wlt_fmly
             CALL reconstr_check_DB (wlt_fmly, trnsf_type, pos_sig, pos_adj)!, par_rank, par_rank)
          END DO
       END DO
#ifdef INIT_DBDEBUG
       IF( BTEST(debug_level,4) ) THEN
          WRITE (DU,'("=======================================================")')
          WRITE (DU,*) 'after adding neighbours in init_DB at proc', par_rank
          CALL count_DB (MAXLIST=list_gho, FILE=DU)
          WRITE (DU,'(" ")')
       END IF
#endif
       ! make list and request the required nodes
       ! (provide the mask which variables are required)
       CALL make_list_and_request (n_var_interpolate(1,flag), n_var, list_sig, j_mx)
#endif
       !************ Inverse Wavelet Transform ****************
       ! Do inverse wlt transform on n_var_interpolate variables (logical mask)
       ! (use nodes of all the processors (since some were added during the reconstruction
       !  and may belong to other processors)
       mask = n_var_interpolate(:,flag)
       
       IF ( BTEST(debug_level,2) ) THEN
          PRINT *, 'before transform: j_lev=',j_lev,'mask',mask
          DO i=1,n_var
             WRITE (*,'("MAXVAL(ABS(u_in(:,",I2,")))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
          END DO
       END IF
!!$       CALL debug_print_u (u, nwlt_local, n_var)
       
       DO i = 1,n_var !modify later with flag write_DB ....
          IF( mask(i) ) THEN
             CALL wlt_trns_DB (u(:,n_var_index(i)), nwlt_local, i, i, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_NOT_UPDATE_DB_FROM_U)
          END IF
       END DO
    
       IF ( BTEST(debug_level,2) ) THEN
          DO i=1,n_var
             WRITE (*,'("MAXVAL(ABS(u_out(:,",I2,")))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
          END DO
       END IF
!!$       CALL debug_print_u (u, nwlt_local, n_var)
    END IF
    
    
    IF(n_var_exact > 0) THEN
       IF( ALLOCATED(u_ex) ) DEALLOCATE (u_ex)  
       ALLOCATE   (u_ex(1:nwlt_local,1:n_var_exact)) 
       u_ex = 0.0_pr
    END IF
    


!!$    IF( BTEST(debug_level,2) ) THEN
!!$       PRINT *, 'before DB_update_DB'
!!$       CALL count_DB
!!$    END IF
    
    ! delete nodes with zero id from all link-lists (and from db if possible)
    CALL DB_update_DB
    
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,4) ) THEN
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'("after DB_update_DB")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'(" ")')
    END IF
#endif
    
    ! sweep the given list and set function values to 0 and 0.0_pr
    CALL clean_DB(list_gho,.TRUE.,.TRUE.)
    
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,4) ) THEN
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'("after clean_DB")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
    END IF
#endif        
    
    ! set all id bits to zero excepting pos_old bit
    CALL clean_id_DB(list_gho)
    
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,4) ) THEN
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'("after clean_id_DB")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU)
       WRITE (DU,'(" ")')
    END IF
#endif
    
    LOOP_J: DO proc = par_rank, par_rank
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_id_by_pointer (c_pointer,id)
                      id1=IBSET(id,pos_old)
                      CALL DB_set_id_by_pointer (c_pointer,id1)
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_id_by_pointer (c_pointer,id)
                      id1=IBSET(id,pos_old)
                      CALL DB_set_id_by_pointer (c_pointer,id1)
                      CALL DB_get_next_type_level_node (c_pointer)
#endif                      
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO LOOP_J
    
#ifdef INIT_DBDEBUG
    IF( BTEST(debug_level,2) ) THEN
       WRITE (DU,'(" ")')
       WRITE (DU,'("==================== end of init_DB ================")')
       CALL count_DB (MAXLIST=list_gho, FILE=DU, VERB=.TRUE.)
       WRITE (DU,'("j_lev      = ", I6)') j_lev
       WRITE (DU,'("j_lev_a    = ", I6)') j_lev_a
       WRITE (DU,'("j_lev_old  = ", I6)') j_lev_old
       WRITE (DU,*) 'new_grid=', new_grid
       WRITE (DU,'("=======================================================")')
       WRITE (DU,'(" ")')
    END IF
    CLOSE (DU)
#undef INIT_DBDEBUG
#endif
    
    IF( BTEST(debug_level,0) ) &            ! set used in main global variable nwlt_p_ghost
         CALL count_DB( OUTPUT=.FALSE. )    ! without printing of output in count_DB
    
  END SUBROUTINE init_DB
  

  SUBROUTINE indices_tree (nwlt_old_l, nwlt_l, new_grid, j_lev_old, j_lev_a, j_mn_local, j_mx_local, ireg)
    USE precision
    USE wlt_vars          ! dim
    USE user_case_db      ! max_dim, n_var_db
    USE util_vars
    USE share_consts
    USE db_tree
    USE wlt_trns_util_mod
    USE debug_vars
    USE pde
    USE field
    USE parallel          ! par_size
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: j_mn_local, j_mx_local, ireg
    INTEGER, INTENT (INOUT) :: nwlt_l, nwlt_old_l, j_lev_old, j_lev_a
    LOGICAL, INTENT (INOUT) :: new_grid
    LOGICAL :: lchk
    INTEGER :: i,ii,ih,j,k,l,meth,nD,wlt_fmly,trnsf_type
    INTEGER :: ix,ix_l,ix_h,ixpm,ix_even,ix_odd
    INTEGER :: iy,iy_l,iy_h
    INTEGER :: iz,iz_l,iz_h
    INTEGER :: jxyz(dim), jxyz_max, ixyz(dim), ixyz2
    INTEGER , DIMENSION(6)::  ibch
    INTEGER :: idim
    REAL (pr) :: dxyz(dim)
    !------------ arrays used for indx_DB --------------------
    INTEGER :: j_df, j_lv, wlt_type, face_type, ishift, ibndr, proc
    INTEGER :: face_dim, face_val
    INTEGER, DIMENSION(dim) :: wlt, face
    INTEGER, DIMENSION(0:dim) :: i_p, i_p_prd, i_p_face, i_p_wlt
    LOGICAL, DIMENSION(:,:), ALLOCATABLE :: face_assigned
    !-----------   DB specific variables -------------------------------
    INTEGER :: id,ierr, count, i0, cproc

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1           ! (Fortran's native pointer)
#endif

    !------------------------------------------------------------------    
    
    IF (ireg == -1 ) THEN !Restart version

       ! pass through the loaded indx_DB list and insert the nodes
       ! into the database as significant and old
       i_p(0) = 1
       DO i=1,dim
          i_p(i) = i_p(i-1)*(1+nxyz(i))
       END DO 
       count = 0
       DO j = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i             ! nwlt index of the node
                      ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz         ! 1D coordinate of the node
                      ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
                      count = count + 1
                      CALL DB_add_node( ixyz, j_lev, ierr, c_pointer, idp(pos_sig)+idp(pos_old), end_list )

#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_set_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! setting indx for inverse mapping
#elif defined TREE_NODE_POINTER_STYLE_F
                      c_pointer%ival( nvarI_nwlt ) = i
#endif

                   END DO
                END DO
             END DO
          END DO
       END DO
       PRINT *,'nxyz=',nxyz, 'nwlt=',nwlt_l, '#set_id=',count
       
       IF (ALLOCATED(h)) DEALLOCATE (h)
       IF (ALLOCATED(x)) DEALLOCATE (x)
       IF (ALLOCATED(Nwlt_lev)) DEALLOCATE (Nwlt_lev)
       ALLOCATE( h(1:j_lev,1:dim), x(1:nwlt_l,1:dim), Nwlt_lev(1:j_mx_local,0:1) )
       x = 0.0_pr
       h = 0.0_pr

       ! ------------ define new grid coordinates ---------------------------------
       CALL set_xx (xx(0:MAXVAL(nxyz(1:dim)),1:dim),h(1:j_lev,1:dim),nxyz(1:dim),MAXVAL(nxyz(1:dim)),j_lev)
      
       j_lev_old=j_lev
       nwlt_old_l = nwlt_l

    ELSE IF (ireg == 0) THEN !first initialization call

       j_lev = MAX(j_mn_local,j_lev_init) ! set current wavelet transform level to at least minimum level
       j_lev = MIN( j_lev, j_mx_local ) ! set current wavelet transform level to below the max level
       nxyz(1:dim)=mxyz(1:dim)*2**(j_lev-1) !calculate non-adaptive resolution from levels and M
       maxval_nxyz = MAXVAL(nxyz)
       i_p_prd(0) = 1
       i_p_prd(1:dim) = nxyz(1:dim)+1-prd(1:dim)
       DO i =1, dim
          i_p_prd(i)  = i_p_prd(i-1) *i_p_prd(i)
       END DO

       ! add initial regular grid nodes (belonging to the current processor)
       DO i=1,i_p_prd(dim)
          ixyz(1:dim) = INT(MOD(i-1,i_p_prd(1:dim))/i_p_prd(0:dim-1))
          CALL DB_get_proc_by_coordinates (ixyz, j_lev, cproc)
          IF (cproc.EQ.par_rank) &
               CALL set_id (ixyz, j_lev, pos_sig, end_list)
       END DO
       nwlt_l = PRODUCT((1-prd(1:dim)+mxyz(1:dim)*2**(j_lev-1)))
       !------------------ setting id=0 to points that are above j_lev
       id = 0
       proc = par_rank
       DO j = j_lev+1,j_tree_root
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
       
       CALL DB_MOVE_ZERO_SIG_TO_GHO  !moves zero id from sig_list to ghost list
       
       IF (ALLOCATED (Nwlt_lev)) DEALLOCATE (Nwlt_lev)
       ALLOCATE(Nwlt_lev(1:j_mx_local,0:1)) ! allocates only once for all levels up to j_mx_local
       nwlt_old_l=0
       j_lev_old=0
    ELSE
       !????????????????????????? HOW DOES THIS WORK IN OLD VERSION OF THE TREE
       !OLEG: possibley can rearrange this
       j_lev_old = j_lev
       nwlt_old_l = nwlt_l
    END IF
    
    !
    ! ----- Setting nwlt, Nwlt_lev, and inverse mapping ----------------------
    !
    nwlt_l = 0
    Nwlt_lev = 0
    !-------------- ALL internal points 
    face_type = (3**dim - 1)/2
    DO proc = par_rank, par_rank !0, par_size-1
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim-1
             CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
             IF(ii > 0) THEN
                
                DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                   nwlt_l = nwlt_l + 1
                   IF (ireg.NE.-1) CALL DB_set_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, nwlt_l ) ! setting indx for inverse mapping
                   CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                   c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                   nwlt_l = nwlt_l + 1
                   IF (ireg.NE.-1) c_pointer%ival( nvarI_nwlt ) = nwlt_l  ! setting indx for inverse mapping
                   CALL DB_get_next_type_level_node (c_pointer)
#endif
                END DO
                
             END IF
             Nwlt_lev(j,0) = Nwlt_lev(j,0)+ii !internal points only on level j
             Nwlt_lev(j,1) = Nwlt_lev(j,1)+ii !all points on level j
          END DO
       END DO
    END DO
    
    !------------- ALL face (exernal) points
    DO proc = par_rank, par_rank !0, par_size-1
       DO j = 1, j_mx
          DO face_type = 0, 3**dim - 1
             IF( face_type /= (3**dim-1)/2 ) THEN
                DO wlt_type = MIN(j-1,1),2**dim-1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                   IF(ii > 0) THEN
                      
                      DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                         nwlt_l = nwlt_l + 1
                         IF (ireg.NE.-1) CALL DB_set_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, nwlt_l ) ! setting indx for inverse mapping
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                         c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                         nwlt_l = nwlt_l + 1
                         IF (ireg.NE.-1) c_pointer%ival( nvarI_nwlt ) = nwlt_l  ! setting indx for inverse mapping
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                      
                   END IF
                   Nwlt_lev(j,1) = Nwlt_lev(j,1)+ii !all points on level j
                END DO
             END IF
          END DO
       END DO
    END DO
    
    DO j=2, j_mx
       Nwlt_lev(j,:) = Nwlt_lev(j-1,:) + Nwlt_lev(j,:) !points on level j and below, (j,0) - internal, (j,1) - all 
    END DO
    
    nwlt_intrnl = Nwlt_lev(j_lev,0)
    nwlt_bnd = nwlt_l - Nwlt_lev(j_lev,0)

    IF (debug_force_wrk_wlt_order .AND. ireg /= -1 .AND. par_size.EQ.1) THEN
       PRINT *, '-------------------------------------------------------'
       PRINT *, 'WARNING: for testing only'
       PRINT *, '( db_tree wavelet ordering set similar to db_wrk one )'
       PRINT *, '-------------------------------------------------------'
       i_p_prd(0) = 1
       PRINT *, 'nwlt_before=', nwlt_l
       nwlt_l=0
       DO j =1, j_lev
          i_p_prd(1:dim) = mxyz(1:dim)*2**(j-1) + 1-prd(1:dim)
          DO i =1, dim
             i_p_prd(i)  = i_p_prd(i-1) *i_p_prd(i)
          END DO
          PRINT *, 'j=',j,'grid=',mxyz(1:dim)*2**(j-1), 'nxyz=',nxyz,'ip=',i_p_prd(dim)
          DO i=1,i_p_prd(dim)
             ixyz(1:dim) = INT(MOD(i-1,i_p_prd(1:dim))/i_p_prd(0:dim-1))
             IF(MAXVAL(MOD(ixyz(1:dim),2)) == 1 .OR. j==1 ) THEN
                CALL DB_test_node(ixyz(:),j,c_pointer)

                IF (is_ok(c_pointer)) THEN
#ifdef TREE_NODE_POINTER_STYLE_C
                   CALL DB_test_if_in_sig_list_by_pointer( c_pointer, ii )
                   IF (ii.NE.0) THEN
                      nwlt_l=nwlt_l+1
                      !PRINT *, nwlt_l, ixyz(1:dim)*2**(j_lev-j)
                      CALL DB_set_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, nwlt_l ) ! setting indx for inverse mapping
                   END IF
#elif defined TREE_NODE_POINTER_STYLE_F
                   CALL DB_test_if_in_sig_list_by_pointer( c_pointer, ii )
                   IF (ii.NE.0) THEN
                      nwlt_l=nwlt_l+1
                      !PRINT *, nwlt_l, ixyz(1:dim)*2**(j_lev-j)
                      c_pointer%ival( nvarI_nwlt ) = nwlt_l  ! setting indx for inverse mapping
                   END IF
#endif
                END IF

             END IF
          END DO
          PRINT *, 'nwlt_lev=', nwlt_l
       END DO
       PRINT *, 'nwlt_after=', nwlt_l
    END IF
    !
    !-------------- mesh reassignment ---------------------------
    !
    IF(j_lev_old /= j_lev .OR. ireg == 0) THEN 
       nxyz(1:dim)=mxyz(1:dim)*2**(j_lev-1)
       maxval_nxyz = MAXVAL(nxyz)
       IF (ALLOCATED(xx)) DEALLOCATE(xx); ALLOCATE(xx(0:MAXVAL(nxyz),1:dim))
       IF (ALLOCATED(h)) DEALLOCATE(h); ALLOCATE(h(1:j_lev,1:dim) )
       xx=0.0_pr; h = 0.0_pr;
       CALL set_xx (xx,h,nxyz,MAXVAL(nxyz(1:dim)),j_lev)
    END IF

    IF(nwlt_l /= nwlt_old_l ) then
       IF(ALLOCATED(x)) DEALLOCATE(x)
       ALLOCATE(x(1:nwlt_l,1:dim))
       x=0.0_pr  
    END IF

    DO proc = par_rank, par_rank !0, par_size-1
       DO j = 1, j_mx
          DO face_type = 0, 3**dim - 1
             DO wlt_type = MIN(j-1,1),2**dim-1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      DO idim =1,dim
                         x(i,idim) = xx_DB(ixyz(idim),idim)
                      END DO
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      i = c_pointer%ival( nvarI_nwlt )                                     ! indx for inverse mapping
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      DO idim =1,dim
                         x(i,idim) = xx_DB(ixyz(idim),idim)
                      END DO
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    
    ! test if the grid is new
    new_grid = .TRUE.                              ! default case of nwlt_old != nwlt
    IF (nwlt_old_l == nwlt_l .AND. ireg /= 0) THEN     ! otherwise test pos_old bit for each node
       new_grid=.FALSE.
       LOOP_J: DO proc = par_rank, par_rank !0, par_size-1
          DO j = 1, j_mx
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                   IF(ii > 0) THEN
                      
                      DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_id_by_pointer (c_pointer,id)
                         IF(.NOT.BTEST(id,pos_old)) THEN
                            new_grid = .TRUE.
                            EXIT LOOP_J
                         END IF
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                         c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_id_by_pointer (c_pointer,id)
                         IF(.NOT.BTEST(id,pos_old)) THEN
                            new_grid = .TRUE.
                            EXIT LOOP_J
                         END IF
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                      
                   END IF
                END DO
             END DO
          END DO
       END DO LOOP_J
    END IF

    !PRINT *, 'proc=',par_rank,'new_grid=',new_grid
    ! inform other processors about the status of the grid
#ifdef MULTIPROC
    CALL parallel_global_sum (LOGICALOR=new_grid)
#endif


    IF(j_lev > j_mx) THEN
       WRITE(*,'("ERROR: j_lev>j_mx")')
       STOP
    END IF

    j_full=j_mn_local                                                        ! set j_full (for derivative calculations)
    IF (ireg.NE.-1) THEN
       DO j = j_mn_local, j_lev
          IF( Nwlt_lev(j,1) == PRODUCT(mxyz(1:dim)*2**(j-1)+1-prd(1:dim)) )  j_full = j
       END DO
    END IF
    !j_full = 1
    
    
    WRITE (*,'("proc",I3,": ireg=",I2,", j_lev=",I3,", nwlt/old=",I8,"/",I8)') &
         par_rank,ireg, j_lev, nwlt_l, nwlt_old_l
    !PRINT *, 'proc=',par_rank,'Nwlt_lev=',Nwlt_lev
    !CALL check_active_nodes
    !PAUSE
    
  END SUBROUTINE indices_tree

  SUBROUTINE check_active_nodes
    USE precision
    USE util_vars
    USE share_consts
    USE db_tree
    USE parallel
    IMPLICIT NONE
    INTEGER :: i, j, id, ixyz(dim), i_p_prd(0:dim), nproc

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer                  ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer                       ! (Fortran's native pointer)
#endif

    
    PRINT *, 'Checking active nodes'
    i_p_prd(0)=1
    i_p_prd(1:dim) = nxyz(1:dim)+1-prd(1:dim)
    DO i =1, dim
       i_p_prd(i)  = i_p_prd(i-1) *i_p_prd(i)
    END DO
    DO i=1,i_p_prd(dim)
       ixyz(1:dim) = INT(MOD(i-1,i_p_prd(1:dim))/i_p_prd(0:dim-1))
       
       CALL DB_get_proc_by_coordinates (ixyz(:), j_lev, nproc)
       IF (par_rank.EQ.nproc) THEN
          CALL DB_test_node(ixyz(:),j_lev,c_pointer)
          
          IF (is_ok(c_pointer)) THEN
             CALL DB_get_id_by_pointer ( c_pointer, id )
             !IF(.NOT.BTEST(id,3).AND.id/=0) PRINT *, id, ixyz(1:dim)
             !IF(BTEST(id,0) .OR. BTEST(id,1) ) PRINT *, ixyz(1:dim)
             PRINT *, 'id=',id,'ixyz=',ixyz
          END IF
       END IF
    END DO

  END SUBROUTINE check_active_nodes


  !
  ! In this routine we update the values in u from the db
  SUBROUTINE update_db_from_u(  u , nlocal , ie, n_var_min, n_var_max, db_offset )
    USE precision
    USE wlt_vars
    USE db_tree
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: nlocal, ie
    INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset
    REAL (pr), INTENT(IN) :: u(1:nlocal,1:n_var_max-n_var_min+1)

    CALL write_DB (u, nlocal, n_var_min, n_var_max, j_lev)

  END SUBROUTINE update_db_from_u

  SUBROUTINE update_u_from_db(  u , nlocal , ie, n_var_min, n_var_max, db_offset )
    USE precision
    USE wlt_vars
    USE db_tree
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: nlocal, ie
    INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset
    REAL (pr), INTENT(INOUT) :: u(1:nlocal,1:n_var_max-n_var_min+1)

    CALL read_DB (u, nlocal, n_var_min, n_var_max, j_lev)

  END SUBROUTINE update_u_from_db

  !
  ! update_u_from_db_noidices 
  ! In this routine we update the values in u from the db
  ! No indices are changed. Only use this routine if the 
  ! grid has not changed since the last call to update_u_from_db()
  !(This is a dummy routine for wrk version 
  SUBROUTINE update_u_from_db_noidices(  u , nwlt , ie, n_var_min, n_var_max, db_offset )
    USE precision
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: nwlt, ie
    REAL (pr), INTENT(INOUT) :: u(1:nwlt,1:ie)
    INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset

  END SUBROUTINE update_u_from_db_noidices

  !**************************************************************************
  !
  ! Find spacial derivatives of components already in db
  !
  !
  ! Arguments
  !u, du, d2u, j_in, nlocal, meth, meth1, 
  ! ID Sets which derivative is done 
  !    10 - do first derivative
  !    11 - do first and secont derivative
  !    01 - do second derivative
  !    if ID > 0 then the second derivative is central difference D_central
  !    if ID < 0 then the second derivative is D_upwind followed by D_downwind
  ! meth  - order of the method, high low,
  !
  !  dimensions of u are u(1:nlocal,1:ie) 
  !  derivative is done on  u(1:nlocal,mn_var:mx_var)
  !(This is a dummy routine for wrk version
  SUBROUTINE c_diff_fast_db(du, d2u, j_in, nlocal, meth, id, ie, mn_var, mx_var, mn_varD, mx_varD , mn_varD2, mx_varD2)
    USE precision
    USE sizes
    USE wlt_vars   ! dim
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
    INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
    INTEGER, INTENT(IN) ::  mn_var, mx_var ! min and max of second index of u that we are doing the derivatives for.
    INTEGER, INTENT(IN) ::  mn_varD, mx_varD , mn_varD2, mx_varD2 ! min/max extents in db to do 1st/2nd derivative
    REAL (pr), DIMENSION (mn_varD :mx_varD , 1:nlocal,dim), INTENT (INOUT) :: du
    REAL (pr), DIMENSION (mn_varD2:mx_varD2, 1:nlocal,dim), INTENT (INOUT) :: d2u

    PRINT *, 'c_diff_fast_db() is not ready for db_tree'
    STOP

  END SUBROUTINE c_diff_fast_db

  
!#define WEIGHTSDEBUG
  SUBROUTINE weights 
    !--Calculates weights for volume integration based on the Trapezoid
    !--integration rule (second-order accurate).
    USE precision
    USE sizes
    USE wlt_vars
    USE util_vars
    USE pde
    USE db_tree 
    USE wlt_trns_vars             ! indx_DB
    USE parallel
    IMPLICIT NONE

    INTEGER :: i, j, k, m, idim
    INTEGER, DIMENSION(dim) :: ixyz
    INTEGER, DIMENSION(3,2) :: i_k
    REAL (pr), DIMENSION(dim) :: lxyz
    REAL (pr) :: shft(dim,2), dAh, tmp_wgh, sumdAglobal
    INTEGER :: i1(1), ii, jj, j_df, wlt_type, face_type, dir_type, step, step2, iloc, nproc, &
         ierr, i_p(0:dim), i_p_cube(0:dim), &
         iveclocal(dim), dir(dim), ixyz1(dim), wlt(dim), i_l(dim), i_h(dim), &
         ZERO(dim,1), num, proc, size_node, num_recv, nwlt_global

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif
    INTEGER, PARAMETER :: nvarI_wgh = 1               ! position to store dA inside the database
    INTEGER, ALLOCATABLE :: nodebuffer(:)             ! store 1D node index
    REAL(pr), ALLOCATABLE :: valuebuffer(:)           ! values to transfer
    INTEGER, POINTER :: nodebuffer_recv(:)
    REAL(pr), POINTER :: valuebuffer_recv(:)
#ifdef WEIGHTSDEBUG
    INTEGER, PARAMETER :: DU = 553
#endif

#ifdef WEIGHTSDEBUG
    OPEN (UNIT=DU, FILE='debug.weights'//par_rank_str)
    WRITE (DU,*) 'proc=',par_rank
    CALL count_DB (MAXLIST=list_gho, FILE=DU)
#endif
#ifdef MULTIPROC
    ! nullify real entries on other processor nodes
!!$    CALL  DB_clean_other_proc_nodes
    !CALL  DB_clean_all_proc_nodes
    CALL clean_DB(list_sig,.TRUE.,.FALSE.)
#endif
    
#ifdef WEIGHTSDEBUG
    WRITE (DU,*) 'link-list:'
    DO proc = 0, par_size-1
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN
                   DO WHILE (is_ok(c_pointer))
                      CALL DB_get_function_by_pointer( c_pointer, nvarI_wgh, nvarI_wgh, tmp_wgh )
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      CALL DB_get_id_by_pointer ( c_pointer, ii )
                      WRITE (DU,'(A,'//CHAR(ICHAR('0')+dim)//'I3,X,A,E12.5,A,I3)') 'ixyz=', ixyz,', f=', tmp_wgh, ', id=', ii
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                   END DO
                END IF
             END DO
          END DO
       END DO
    END DO
    WRITE (DU,*) 'nonadaptive array:'
    i_p(0) = 1
    DO i =1, dim
       i_p(i) = i_p(i-1)*(mxyz(i)*2**(j_mx-1)+1)
    END DO
    DO i = 1,i_p(dim)
       ixyz = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))
       CALL DB_get_proc_by_coordinates (ixyz, j_mx, nproc)
       CALL DB_test_node (ixyz, j_mx, c_pointer)
       IF (is_ok(c_pointer)) THEN
          CALL DB_get_function_by_pointer( c_pointer, nvarI_wgh, nvarI_wgh, tmp_wgh )
          CALL DB_get_id_by_pointer ( c_pointer, ii )
          WRITE (DU,'(A,'//CHAR(ICHAR('0')+dim)//'I3,X,A,E12.5,A,I3,A,I3)') 'ixyz=', ixyz, ', f=', tmp_wgh, ', id=', ii, ', belongs to',nproc
       END IF
    END DO
    WRITE (DU,'("=======================================================")')
#endif

    !=============================================================================================
    IF( Weights_Meth ==   0  ) THEN ! # Weights_Meth, 0: dA=area/nwlt, 1: normal
       !==========================================================================================
       IF (par_rank.EQ.0) THEN
          WRITE(*,'(A)')  " "
          WRITE(*,'(A)')  "************************************************************"
          WRITE(*,'(A,I3)')  'Setting dA = area/nwlt for Weights Method = ',Weights_Meth
          WRITE(*,'(A)')  "************************************************************"
          WRITE(*,'(A)')  " "
       END IF
       
       nwlt_global = nwlt
#ifdef MULTIPROC
       CALL parallel_global_sum (INTEGER=nwlt_global)
#endif
       dA = PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))/nwlt_global
       dA_level = 0.0_pr
       DO j = 1, j_lev
          nwlt_global = Nwlt_lev(j,1)
#ifdef MULTIPROC
          CALL parallel_global_sum (INTEGER=nwlt_global)
#endif
          dA_level(1:Nwlt_lev(j,1),j) = PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))/nwlt_global
       END DO

       !==========================================================================================
    ELSE
       !==========================================================================================
       ZERO = 0
       dA = 0.0_pr
       i_k = 0
       lxyz(:) = xyzlimits(2,:)-xyzlimits(1,:)
       i_p(0) = 1
       i_p_cube(0) = 1
       DO i=1,dim
          i_p(i) = i_p(i-1)*(1+nxyz(i))
       END DO
       DO i = 1,dim
          iveclocal(i) = dim-i+1
       END DO
#ifdef WEIGHTSDEBUG
       WRITE (DU,*) 'i_p=',i_p
#endif
       !first go through coarse levels and assign areas to coarse levels only
       j = 1
       step = 2**(j_lev-j)
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  

#ifdef TREE_NODE_POINTER_STYLE_C
                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                   c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
#endif

                   CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                   ixyz = ixyz/2**(j_mx-j_lev)
                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                   DO dir_type = 0,2**dim-1
                      dir = 2*IBITS(dir_type,iveclocal(:)-1,1)-1
                      shft = 0.0_pr
                      ixyz1=ixyz+step*dir
                      WHERE(prd(1:dim) == 1 .AND. ixyz1(1:dim) < 0) &
                           shft(1:dim,1)=lxyz(1:dim)                ! left shift for periodic case
                      WHERE(prd(1:dim) == 1 .AND. ixyz1(1:dim) > nxyz(1:dim)-prd(1:dim)) &
                           shft(1:dim,2)=prd(1:dim)*lxyz(1:dim)  ! right shift for periodic case
                      ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim)+prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
                      !checks if subcube is in the domain
                      IF(.NOT.(ANY(ixyz1(1:dim) > nxyz(1:dim) - prd(1:dim)) .OR. ANY(ixyz1(1:dim) < 0)) )  THEN 
                         dAh=1.0_pr
                         DO idim=1,dim
                            dAh=dAh*( REAL(dir(idim),pr)*(xx(ixyz1(idim),idim)-xx(ixyz(idim),idim))+shft(idim,1)+shft(idim,2) )
                         END DO
                         dA(i) = dA(i) + dAh/2**dim
                      END IF
                   END DO
#ifdef WEIGHTSDEBUG
                   WRITE (DU,'(A,I1,A,'//CHAR(ICHAR('0')+dim)//'I3,A,I3,A,E12.5)') 'j=',j,', ixyz=',ixyz*2**(j_mx-j_lev),', i=',i,', dA(i)=',dA(i)
#endif
                END DO
             END DO
          END DO
       END DO

       !--------------------------------------------------------------------------------
       !Use machinerey of reconstruction check procedure
       DO j = 2,j_lev
          step = 2**(j_lev-j)
          step2 = 2*step
          DO wlt_type = MIN(j-1,1),2**dim-1
             wlt(1:dim) = IBITS(wlt_type,iveclocal(1:dim)-1,1)
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  

#ifdef TREE_NODE_POINTER_STYLE_C
                      c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                      c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(k)%nptr
#endif

                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      ixyz = ixyz/2**(j_mx-j_lev)
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      IF(dA(i) /= 0.0_pr) PRINT *, i,'before dA=',dA(i)
                      DO dir_type = 0,2**dim-1
                         dir = 2*IBITS(dir_type,iveclocal(:)-1,1)-1
                         shft = 0.0_pr
                         ixyz1=ixyz+step*dir
                         WHERE(prd(1:dim) == 1 .AND. ixyz1 < 0) &
                              shft(1:dim,1)=lxyz(:)                ! left shift for periodic case
                         WHERE(prd(1:dim) == 1 .AND. ixyz1 > nxyz(1:dim)-prd(1:dim)) &
                              shft(1:dim,2)=prd(1:dim)*lxyz(1:dim)  ! right shift for periodic case
                         ixyz1 = (1-prd(1:dim))*ixyz1+prd(1:dim)*MOD(ixyz1+9*nxyz(1:dim),nxyz(1:dim))
                         !checks if subcube is in the domain
                         IF(.NOT.(ANY(ixyz1 > nxyz(1:dim) - prd(1:dim)) .OR. ANY(ixyz1 < 0)) )  THEN 
                            dAh=1.0_pr
                            DO idim=1,dim
                               dAh=dAh*( REAL(dir(idim),pr)*(xx(ixyz1(idim),idim)-xx(ixyz(idim),idim))+shft(idim,1)+shft(idim,2) )
                            END DO
                            dA(i) = dA(i) + dAh/2**dim
                         END IF
                      END DO
#ifdef WEIGHTSDEBUG
                      WRITE (DU,'(A,I2,A,'//CHAR(ICHAR('0')+dim)//'I4,A,I3,A,E12.5)') &
                           'j=',j,', ixyz=',ixyz*2**(j_mx-j_lev),', i=',i,', dA(i)=',dA(i)
#endif

                      IF(dA(i) <= 0.0_pr) PRINT *, i,'after dA=',dA(i)
                      i_l(:) = MAX(ixyz(:)-step,ZERO(:,1))
                      i_h(:) = MIN(i_l(:)+step2,nxyz(:)) 
                      i_l(:) = MAX(i_h(:)-step2,ZERO(:,1))
                      i_l(:) = (1-prd(:))*i_l(:) + prd(:)*( ixyz - step )
                      i_h(:) = (1-prd(:))*i_h(:) + prd(:)*( ixyz + step )
                      i_l(:) = ixyz(:) + ( i_l(:) - ixyz(:) ) * wlt(:)
                      i_h(:) = ixyz(:) + ( i_h(:) - ixyz(:) ) * wlt(:)
                      !getting i based on location
                      i_p_cube(1:dim) = (i_h-i_l)/step2 + 1
                      DO idim =1, dim
                         i_p_cube(idim) = i_p_cube(idim-1)*i_p_cube(idim)
                      END DO
                      DO m = 1,i_p_cube(dim)
                         ixyz1 = i_l + INT(MOD(m-1,i_p_cube(1:dim))/i_p_cube(0:dim-1))*step2
                         ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(:)+9*nxyz(1:dim),nxyz(1:dim))
                         
                         CALL DB_get_proc_by_coordinates (ixyz1(:), j_lev, nproc)
#ifdef WEIGHTSDEBUG
                         WRITE (DU,'(A,'//CHAR(ICHAR('0')+dim)//'I3,2(A,I3))') 'ixyz1=',ixyz1,', j_lev=',j_lev,', nproc=',nproc
#endif
                         IF (nproc.EQ.par_rank) THEN
                            CALL DB_test_node (ixyz1(:), j_lev, c_pointer)
                            CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i1 )
#ifdef WEIGHTSDEBUG
                            WRITE (DU,*) 'previous tmp_wgh=',dA(i1(1))
                            WRITE (DU,'(A,I3)') 'wrote locally to i1(1)=',i1(1)
#endif
                            IF (is_ok(c_pointer)) THEN ! normal behaviour of a local node
                               dA(i1(1)) = dA(i1(1)) - dA(i)/i_p_cube(dim)
                            ELSE                       ! it would give an error in old code
                               WRITE (*,'(A,'//CHAR(ICHAR('0')+dim)//'I3,A)') 'ixyz1=',ixyz1*2**(j_mx-j_lev),' -- node not present'
                               CALL parallel_finalize; STOP 'in weights'
                            END IF
                         ELSE                          ! node from another processor written to sig list
                            CALL DB_add_node (ixyz1(:), j_lev, ierr, c_pointer, idp(pos_adj), end_list)
                            CALL DB_get_function_by_pointer( c_pointer, nvarI_wgh, nvarI_wgh, tmp_wgh )
#ifdef WEIGHTSDEBUG
                            WRITE (DU,*) 'previous tmp_wgh=',tmp_wgh
#endif
                            tmp_wgh = tmp_wgh - dA(i)/i_p_cube(dim)
                            CALL DB_set_function_by_pointer( c_pointer, nvarI_wgh, nvarI_wgh, tmp_wgh )
#ifdef WEIGHTSDEBUG
                            WRITE (DU,'(A,'//CHAR(ICHAR('0')+dim)//'I3,A,I2,A,E12.5)') '  wrote ',ixyz1*2**(j_mx-j_lev),' to #',nproc,' as', tmp_wgh
#endif
                         END IF
                      END DO
                   END DO
                END DO
             END DO
          END DO
       END DO
       
       ! --- WARNING ---
       ! it is quite similar to make_list_and_request()
       ! so in future we may call that appropriately modified
       ! subroutine instead of the following:
#ifdef MULTIPROC
       ! weights to be substracted from nodes of other processors stored in sig list at nvarI_wgh
       ! count these nodes to inform the other processors
       procbuffer(0:par_size-1) = 0
       DO proc = 0, par_size-1
          IF (proc.NE.par_rank) THEN
             DO j = 1, j_lev
                DO wlt_type = MIN(j-1,1),2**dim - 1
                   DO face_type = 0, 3**dim - 1
                      CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                      IF(ii > 0) THEN
                         DO WHILE (is_ok(c_pointer))
                            procbuffer(proc) = procbuffer(proc) + 1
#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                            c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                            CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                         END DO
                      END IF
                   END DO
                END DO
             END DO
          END IF
       END DO
       ! allocate space and write 1D global index and weights for nodes to send
       size_node = SUM( procbuffer(0:par_size-1) )
       ALLOCATE( nodebuffer(size_node) )
       ALLOCATE( valuebuffer(size_node) )
       i_p(0) = 1
       DO j=1,dim
          i_p(j) = i_p(j-1)*(mxyz(j)*2**(j_mx-1) + 1)
       END DO
!!$          PRINT *, 'i_p=',i_p
       num = 0
       DO proc = 0, par_size-1
          IF (proc.NE.par_rank) THEN
             DO j = 1, j_lev
                DO wlt_type = MIN(j-1,1),2**dim - 1
                   DO face_type = 0, 3**dim - 1
                      CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                      IF(ii > 0) THEN
                         DO WHILE (is_ok(c_pointer))
                            num = num + 1
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                            nodebuffer(num) = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))
!!$                               PRINT *, 'ixyz=',ixyz,'index=',nodebuffer(num)
!!$                               PRINT *, 'back=', INT(MOD(nodebuffer(num)-1,i_p(1:dim))/i_p(0:dim-1))
                            CALL DB_get_function_by_pointer ( c_pointer, nvarI_wgh, nvarI_wgh, valuebuffer(num) )
#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                            c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                            CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                         END DO
                      END IF
                   END DO
                END DO
             END DO
          END IF
       END DO
!!$       PRINT *, 'proc',par_rank,'size=',num,'procbuffer=',procbuffer
!!$       DO j=1,num
!!$          WRITE (*,'(A,2I4,A,E12.5)') &
!!$               'nodebuffer=',INT(MOD(nodebuffer(j)-1,i_p(1:dim))/i_p(0:dim-1)),', valuebuffer=',valuebuffer(j)
!!$       END DO
       ! transfer the data
       ! (nodebuffer_recv(:) and valuebuffer_recv(:) will be allocated inside)
       CALL parallel_comm_wgh (nodebuffer, valuebuffer, procbuffer, num, &
            nodebuffer_recv, valuebuffer_recv, num_recv)
       ! write the obtained values
!!$       PRINT *, 'proc',par_rank,'num_recv=',num_recv
       DO i = 1, num_recv
          ixyz(1:dim) = INT(MOD(nodebuffer_recv(i)-1,i_p(1:dim))/i_p(0:dim-1))
          CALL DB_test_node ( ixyz, j_mx, c_pointer )
          CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, ii )
          IF (ii.NE.0) THEN
!!$             PRINT *, 'adding',ixyz
             dA(ii) = dA(ii) + valuebuffer_recv(i)
          ELSE
             PRINT *, 'proc=',par_rank,': node',ixyz, 'does not exist'
             CALL parallel_finalize; STOP 1
          END IF
       END DO
       ! clean the buffers
       IF (num_recv.NE.0) DEALLOCATE( nodebuffer_recv, valuebuffer_recv)
       DEALLOCATE( nodebuffer, valuebuffer)
!!$       ! clean nodes marked as from other processors
!!$       CALL DB_clean_other_proc_nodes
#endif
       
       
       !----------------- Calculate integration weights by level ----------------------
       DO j = 1,j_lev
          DO jj = 1, j
             DO wlt_type = MIN(jj-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO j_df = jj, j_lev
                      DO ii = 1, indx_DB(j_df,wlt_type,face_type,jj)%length  
                         i = indx_DB(j_df,wlt_type,face_type,jj)%p(ii)%i
                         iloc = indx_DB(j_df,wlt_type,face_type,jj)%p(ii)%i + indx_DB(j,wlt_type,face_type,jj)%shift
                         dA_level(iloc,j)=dA(i)
                      END DO
                   END DO
                END DO
             END DO
          END DO
       END DO
       
#ifdef MULTIPROC
       ! nullify real entries on other processor nodes
       CALL clean_DB(list_sig,.TRUE.,.FALSE.)
#endif
       !==========================================================================================
    END IF !IF( Scale_Meth == 1 .OR. Scale_Meth == 2 ) THEN
    !=============================================================================================
    
    !-------------------------------------------------------------------------------
    !-------------------------------------------------------------------------------
    IF( ANY(dA < 0) ) THEN 
       PRINT *,'WARNING: dA is negative'
       !STOP
    END IF
    
    sumdA = sum(dA)           ! calculate here to use in varies places (local)
    sumdAglobal = sumdA       !                                        (global)
    
#ifdef MULTIPROC
    CALL parallel_global_sum (REAL=sumdAglobal)
#endif
    
#ifdef WEIGHTSDEBUG
    WRITE (DU,*) 'sumdA(local)=',sumdA,'sumdA(global)=',sumdAglobal,PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))
#endif
    DO j = 1, j_lev
       sumdA = sum(dA_level(1:Nwlt_lev(j,1),j)) ! calculate here to use in varies places
       sumdAglobal = sumdA 
#ifdef MULTIPROC
       CALL parallel_global_sum (REAL=sumdAglobal)
#endif
#ifdef WEIGHTSDEBUG
       WRITE (DU,*) 'j=',j,'sumdA(j)(local)=',sumdA,'sumdA(j)(global)=',sumdAglobal,PRODUCT(xyzlimits(2,1:dim)- xyzlimits(1,1:dim))
#endif
    END DO
    
    
    
#ifdef WEIGHTSDEBUG
    WRITE (DU,'("=======================================================")')
    WRITE (DU,*) 'finish calculating weights at proc', par_rank
    CALL count_DB (MAXLIST=list_gho, FILE=DU, VERB=.TRUE.)
    WRITE (DU,'("=======================================================")')
    CLOSE (DU)
#undef WEIGHTSDEBUG
#endif
    !-------------------------------------------------------------------------------
    !-------------------------------------------------------------------------------

  END SUBROUTINE weights
  
  
  !************************** Auxliary functions that are DB specific
  !this subroutine uses working array iwrk.  It is not memory efficient this way, but in actual DBs it is more efficient.
  SUBROUTINE get_indices_by_coordinate(nvec,ixyz_vec,j_vec,i_vec,ireg)
    USE precision
    USE db_tree
    USE wlt_vars   ! dim
    USE parallel
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: nvec,ireg,j_vec
    INTEGER, DIMENSION(dim,nvec), INTENT(IN) :: ixyz_vec !ixyz coordinates for points needed
    INTEGER, DIMENSION(nvec), INTENT(INOUT) :: i_vec       !i_vec is the vector of indices in 

    INTEGER :: i, ii, j, k, kk, j_df, wlt_type, face_type
    INTEGER, DIMENSION(dim) :: ixyz
    INTEGER, DIMENSION(0:dim) :: i_p

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer                  ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer                       ! (Fortran's native pointer)
#endif


    ! ireg = +-1 dummy call for compatibility with wrk_DB
    IF(ireg == 0) THEN !extracting inverse index
       DO i = 1,nvec
          CALL DB_test_node(ixyz_vec(:,i),j_vec,c_pointer)
          
          IF (is_ok(c_pointer)) THEN
             CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i_vec(i) )
          ELSE
             i_vec(i) = 0
          END IF

       END DO
    END IF


  END SUBROUTINE get_indices_by_coordinate

  SUBROUTINE release_memory_DB
    USE precision
    USE field
    IMPLICIT NONE
    
    ! clean the database
    CALL DB_finalize
    
    ! clean database related variables
    IF (ALLOCATED(u)) DEALLOCATE(u)
    IF (ALLOCATED(f)) DEALLOCATE(f)
    IF (ALLOCATED(h)) DEALLOCATE(h)
    IF (ALLOCATED(xx)) DEALLOCATE(xx)
    IF (ALLOCATED(Nwlt_lev)) DEALLOCATE(Nwlt_lev)
    
    !--- WARNING ---
    ! there are still some variables to clean
    ! (it could be nice to have a cleaning inside each module)
    
  END SUBROUTINE release_memory_DB

  !------------------------------------------------------------------------
  ! print U values
  SUBROUTINE debug_print_u (u, nwlt, n_var)
    USE db_tree
    USE wlt_vars                  ! dim
    USE wlt_trns_vars             ! indx_DB, xx
    USE parallel
    INTEGER, INTENT(IN) :: nwlt, n_var
    REAL(pr), INTENT(IN) :: u(1:nwlt,1:n_var)
    INTEGER :: i, ixyz(dim), j, wlt_type, face_type, j_df, k, ii, i_p(0:dim), iwlt
    
    i_p(0) = 1
    DO i=1,dim
       i_p(i) = i_p(i-1)*(1+nxyz(i))
    END DO

    PRINT *,'--------------- proc=', par_rank
    DO j = 1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim - 1
          DO face_type = 0, 3**dim - 1
             DO j_df = 1, j_lev
                DO k=1,indx_DB(j_df,wlt_type,face_type,j)%length
                   iwlt = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz                       ! j_lev
                   ixyz(1:dim) = (INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)))*2**(j_mx-j_lev)  ! j_mx
                   WRITE (*, '("ii=",I4"[",'//CHAR(ICHAR('0')+dim)//'I5"], u=",'//CHAR(ICHAR('0')+n_var)//'E21.14)') &
                        ii, ixyz(1:dim), u(iwlt,1:n_var)
                END DO
             END DO
          END DO
       END DO
    END DO
    PRINT *,'---------------'
    
  END SUBROUTINE debug_print_u
  
END MODULE wlt_trns_mod
!**************************************************************************
! End wavelet transform subroutines
!**************************************************************************



!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!
