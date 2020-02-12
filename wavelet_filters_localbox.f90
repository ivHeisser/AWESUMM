MODULE wavelet_filters_localbox
  USE wavelet_filters_mod
  IMPLICIT NONE

  !x, y, z, min-max limits where local_lowpass_filter is performed inside of the box 
  REAL (pr), DIMENSION (2,3) :: xyzbox_post, xyzbox_pre
  INTEGER, PARAMETER, PRIVATE :: lowpassFilterType_TOPHATPlane = 2

CONTAINS

  SUBROUTINE filters_localbox_read_input()
    USE input_file_reader
    IMPLICIT NONE

    xyzbox_pre(1,:) = -1.0e12 ! default box inside of which the lowpass filter (LPfilter in ExplicitFilter) is performed locally
    xyzbox_pre(2,:) =  1.0e12
    call input_real_vector ('LPfilter_box_min',xyzbox_pre(1,:),dim,'default', &
         '  XMINzone, etc, the low pass filter (LPfilter in ExplicitFilter) performed INSIDE of the box.')
    call input_real_vector ('LPfilter_box_max',xyzbox_pre(2,:),dim,'default', &
         '  XMAXzone, etc, the low pass filter (LPfilter in ExplicitFilter) performed INSIDE of the box.')

    xyzbox_post(1,:) = -1.0e12 ! default box inside of which the lowpass filter (LPfilter in post_process) is performed locally
    xyzbox_post(2,:) =  1.0e12
    call input_real_vector ('LPfilter_post_box_min',xyzbox_post(1,:),dim,'default', &
         '  XMINzone, etc, the low pass filter (LPfilter in post_process) performed INSIDE of the box.')
    call input_real_vector ('LPfilter_post_box_max',xyzbox_post(2,:),dim,'default', &
         '  XMAXzone, etc, the low pass filter (LPfilter in post_process) performed INSIDE of the box.')

  END SUBROUTINE filters_localbox_read_input


  !
  ! Find local low-pass filtered u, vector version
  !
  ! Arguments
  !u, j_in, nlocal
  !  dimensions of u are u(1:nlocal,1:ie) 
  !  filtering is done on  u(1:nlocal,mn_var:mx_var)
  ! u -> comes in unfiltered -> comes out filtered
  !If fitler coefficeints are positive, filter is positive, since it does not use wavelet transform to interpolate to
  !ghost points.
  SUBROUTINE local_lowpass_filt_localbox(u_local, j_in, nlocal, ie, mn_var, mx_var, filter_support, lowpassFilterType, tensorialFilt, flag, dir_plane )
    USE precision
    USE sizes
    USE wlt_vars
    USE wlt_trns_vars
    USE parallel
#ifdef MULTIPROC
    USE wlt_trns_mod
    USE db_tree
#endif
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal
    INTEGER, INTENT(IN) ::   ie  ! number of equations in u
    INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
    REAL (pr), DIMENSION (1:nlocal,ie), INTENT (INOUT) :: u_local
    REAL (pr), DIMENSION (1:nlocal,ie) :: fuh
    INTEGER, INTENT(IN) :: filter_support ! support of low-pass filter -filter_support:filter_support on thelocal scale
    INTEGER, INTENT(IN) :: lowpassFilterType ! 0 - top-hat volume averged, 1 - trapezoidal 
    LOGICAL, INTENT(IN) :: tensorialFilt ! if .TRUE. uses tensorial filter for comparison with lines
    INTEGER, INTENT(IN), OPTIONAL :: flag ! 0 - applied in ExplicitFilter, 1 - applied in post_process
    INTEGER, INTENT(IN), OPTIONAL :: dir_plane ! If top-hat plane averaged
    INTEGER :: flag_local, dir_plane_local
    REAL (pr), DIMENSION (2,3) :: xyzbox
    REAL (pr) :: wf_1d(-filter_support:filter_support, 1:dim)
    REAL (pr) :: wf((2*filter_support+1)**dim), wf_loc((2*filter_support+1)**dim), u_loc((2*filter_support+1)**dim,1:ie)
    INTEGER :: n_lowpassfilt, lowpassfilt_shift 
    INTEGER :: i_p(0:dim), i_p_f(0:dim), i_l(dim), i_h(dim), ixyz(dim), ixyz1(3)
    INTEGER :: step, i, j, k, kk, idim, dir_1, dir_2
    LOGICAL :: mask_loc((2*filter_support+1)**dim)
    INTEGER :: ONE, i1(1), j_df, wlt_type, face_type
    REAL(pr) :: umm(2)

    INTEGER*8 :: ii, i_p_xyz(0:dim)

    INTEGER  :: nxyz_j_mx(dim), ixyzbox(2,dim)  !indeices of local box vertex coords 
    LOGICAL :: check

#ifdef MULTIPROC
    REAL(pr) :: u_tmp(mn_var:mx_var)
    LOGICAL :: var_mask(ie)

!!$    DO i = 1,ie
!!$       umm(1) = MINVAL(u_local(:,i)); umm(2) = MAXVAL(u_local(:,i))
!!$       CALL parallel_global_sum (REALMINVAL=umm(1))
!!$       CALL parallel_global_sum (REALMAXVAL=umm(2))
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'( "     minmax u_local(:,",i2.2,") ", 2(G20.12,1X) )') &
!!$               i, umm
!!$       END IF
!!$    END DO


    CALL  write_DB (u_local, nlocal, mn_var, mx_var, MIN(j_in,j_lev))
    var_mask = .TRUE.
    ! any of them could be used here
    CALL request_known_list (var_mask, ie, list_sig, MIN(j_in,j_lev))
!!$    CALL make_list_and_request (var_mask, ie, list_sig, MIN(j_in,j_lev))
#endif

    flag_local = 0
    IF(PRESENT(flag)) flag_local = flag
    IF(flag_local == 0) THEN
      xyzbox = xyzbox_pre
    ELSE IF(flag_local == 1) THEN
      xyzbox = xyzbox_post
    END IF

    dir_plane_local = 2
    IF(PRESENT(dir_plane)) dir_plane_local = dir_plane

    nxyz_j_mx(1:dim) = mxyz(1:dim)*2**(j_mx-1)
    step = MAX(1,2**(j_mx - j_lev))
    i_p(1:dim) = INT((nxyz_j_mx(:)-prd(:))/step) + 1

    DO idim = 1, dim
      ixyzbox(1,idim) = ceiling( (i_p(idim)-1)* MAX(0.0_pr, (xyzbox(1,idim)-xyzlimits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim)) ) )
      ixyzbox(2,idim) = floor  ( (i_p(idim)-1)* MIN(1.0_pr, (xyzbox(2,idim)-xyzlimits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim)) ) )
    END DO
    IF (par_rank .EQ. 0) write(*,'(A)') 'local top-hat or trapezoidal volume low pass filter performed inside a box with limit indices on level '//CHAR(ICHAR('0')+j_lev)//' : low/high bounds'
    IF (par_rank .EQ. 0) write(*,'(6(1X,I8))') ixyzbox(1,1:dim), ixyzbox(2,1:dim)

    !WRITE (*,'("1 MIN/MAXVAL(u_loc)=",2(E17.10,X))') MINVAL(u_local(:,mn_var:mx_var)), MAXVAL(u_local(:,mn_var:mx_var))

    ONE = 1
    ixyz = 0
    ixyz1 = 0 ! to ensure that it works with i_c(:,:,:), which is always 3-D

    n_lowpassfilt = 2*filter_support+1
    lowpassfilt_shift = filter_support+1

    wf_1d = 0.0_pr
    IF(lowpassFilterType == lowpassFilterType_TRAPEZOIDAL) THEN ! trapezoidal volume averaged filter
       DO ii = -1,1
          wf_1d(ii,1:dim) = 1.0_pr/REAL(2*2**ABS(ii),pr) 
       END DO
    ELSE IF(lowpassFilterType == lowpassFilterType_TOPHATPlane) THEN ! top-hat plane averaged filter
       ! Determine in-plane directions
       idim = 1
       dir_1 = 0
       dir_2 = 0
       DO WHILE ( idim .LE. dim .AND. dir_1 .EQ. 0 ) 
         IF( idim .NE. dir_plane_local ) dir_1 = idim
         idim = idim + 1
       END DO
       DO WHILE ( idim .LE. dim .AND. dir_2 .EQ. 0 )
         IF( idim .NE. dir_plane_local ) dir_2 = idim
         idim = idim + 1
       END DO
       wf_1d(-filter_support:filter_support,dir_1) = 1.0_pr / REAL(n_lowpassfilt,pr)
       wf_1d(-filter_support:filter_support,dir_2) = 1.0_pr / REAL(n_lowpassfilt,pr)
       wf_1d(0,dir_plane_local) = 1.0_pr
    ELSE ! top-hat volume averaged filter with filter support filt_support
       wf_1d(-filter_support:filter_support,1:dim) = 1.0_pr / REAL(n_lowpassfilt,pr)
    END IF

    IF( tensorialFilt ) THEN !tensorial filter
       PRINT *, 'Curently is not implemented'
       PRINT *, 'If you need tensorial filters, then the only way to do it is to do sequantial filtering from i=1:dim'
       CALL parallel_finalize
       STOP
    ELSE    !volume filter
       !--------------- global use ----------------------------------------
       i_p(0) = 1
       i_p_f(0) = 1
       i_p_f(1:dim) = n_lowpassfilt
       DO ii =1, dim
          i_p_f(ii) = i_p_f(ii-1)*i_p_f(ii)
       END DO


       wf = 1.0_pr
       DO ii = 1,i_p_f(dim)
          ixyz(1:dim) = -filter_support + INT(MOD(ii-1,i_p_f(1:dim))/i_p_f(0:dim-1)) 
          DO idim = 1, dim
             wf(ii) = wf(ii)*wf_1d(ixyz(idim),idim)
          END DO
       END DO

       !=============================== new way ==============================================
       i_p_xyz(0) = 1
       DO i=1,dim
          i_p_xyz(i) = i_p_xyz(i-1)*(1+nxyz(i)-prd(i))
       END DO


       !low-pass filtering at j_filt_local level all the points at level of resolution j_filt_local and below
       DO j_df = MIN(j_in,j_lev),  MIN(j_in,j_full), -1 !@
          step = 2**(j_lev-j_df)
          DO j = 1, j_df
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                      ixyz(1:dim) = INT(MOD(ii-1,i_p_xyz(1:dim))/i_p_xyz(0:dim-1))
                      i_l = ixyz(1:dim) - filter_support*step
                      i_h = ixyz(1:dim) + filter_support*step
                      i_l = (1-prd(1:dim)) * MAX(0,i_l) + prd(1:dim) * i_l
                      i_h = (1-prd(1:dim)) * MIN(nxyz(1:dim),i_h) + prd(1:dim) * i_h
                      i_l = ( i_l-ixyz(1:dim) ) / step
                      i_h = ( i_h-ixyz(1:dim) ) / step

                      check = .TRUE.
                      DO idim = 1, dim
                         check = check .AND. ixyzbox(1,idim)<=ixyz(idim) .AND. ixyz(idim) <= ixyzbox(2,idim)  
                      END DO
                      IF(check) THEN ! check = T, ixyz is inside of the xyzbox
                      
                      i_p(1:dim) = (i_h-i_l) + 1
                      DO ii =1, dim
                         i_p(ii) = i_p(ii-1)*i_p(ii)
                      END DO
                      DO ii = 1,i_p(dim)
                         ixyz1(1:dim) = i_l + INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) 
                         kk = 1 + SUM( (filter_support+ixyz1(1:dim))*i_p_f(0:dim-1) ) !how to convert 3-D coordinate to 1-D!
                         ixyz1(1:dim) = ixyz(1:dim)+ step*ixyz1(1:dim)
                         ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
#ifdef MULTIPROC
                         ! u from other processors are in the database, local processor u - in u(nwlt)
                         CALL set_filter_window_values (mn_var, mx_var, ixyz1(1:dim), j_lev, mask_loc(ii), u_tmp(mn_var:mx_var) )
                         u_loc(ii,mn_var:mx_var) = u_tmp(mn_var:mx_var)
#else
                         CALL get_indices_by_coordinate (1, ixyz1(:), j_lev, i1(1), 0)
                         mask_loc(ii) = LOGICAL( i1(1) > 0 )
                         u_loc(ii,mn_var:mx_var)    = u_local(MAX(ONE,i1(1)), mn_var:mx_var) ! if i1 = 0, assign u(1) value, but do not use it in sum
#endif
                         
                         wf_loc(ii)   = wf(kk)
                      END DO
                      DO ii = mn_var, mx_var
                        IF(SUM( wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) ) < 1.0e-12_pr) THEN
                         fuh(i,ii) = u_local(i,ii)
                        ELSE
                         fuh(i,ii) = SUM( u_loc(1:i_p(dim),ii) * wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) ) / &
                              SUM( wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) )
                        END IF
                      END DO

                      ELSE !check

                      fuh(i,mn_var:mx_var)  = u_local(i,mn_var:mx_var)

                      END IF !check
                   END DO
                END DO
             END DO
          END DO
       END DO
    END IF
    
!!$    PRINT *, 'mn_var, mx_var=', mn_var,mx_var
!!$    DO i = 1,ie
!!$       umm(1) = MINVAL(fuh(:,i)); umm(2) = MAXVAL(fuh(:,i))
!!$       CALL parallel_global_sum (REALMINVAL=umm(1))
!!$       CALL parallel_global_sum (REALMAXVAL=umm(2))
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'( "     minmax fuh(:,",i2.2,") ", 2(G20.12,1X) )') &
!!$               i, umm
!!$       END IF
!!$    END DO

!!$    umm(1) = SUM(fuh(:,1))
!!$    CALL parallel_global_sum (REAL=umm(1))
!!$    IF (par_rank.EQ.0) THEN
!!$       WRITE(*,'( "     sum fuh(:,",i2,") ", 2(G20.12,1X) )') &
!!$            1, umm(1)
!!$    END IF

    u_local(:,mn_var:mx_var) = fuh(:,mn_var:mx_var)

    ixyz = 0

  END SUBROUTINE local_lowpass_filt_localbox

  SUBROUTINE local_lowpass_filt_localpoints(u_local, j_in, nlocal, ie, mn_var, mx_var, filter_support, lowpassFilterType, tensorialFilt, filt_crt, n_var_crt, dir_plane )
    USE precision
    USE sizes
    USE wlt_vars
    USE wlt_trns_vars
    USE parallel
#ifdef MULTIPROC
    USE wlt_trns_mod
    USE db_tree
#endif
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal
    INTEGER, INTENT(IN) ::   ie  ! number of equations in u
    INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
    REAL (pr), DIMENSION (1:nlocal,ie), INTENT (INOUT) :: u_local
    REAL (pr), DIMENSION (1:nlocal,ie) :: fuh
    INTEGER, INTENT(IN) :: filter_support ! support of low-pass filter -filter_support:filter_support on thelocal scale
    INTEGER, INTENT(IN) :: lowpassFilterType ! 0 - top-hat volume averged, 1 - trapezoidal 
    LOGICAL, INTENT(IN) :: tensorialFilt ! if .TRUE. uses tensorial filter for comparison with lines
    REAL (pr), DIMENSION (1:2,n_var_crt), INTENT(IN) :: filt_crt ! filter criteria: first index 1/2 is the min/max bounds
    INTEGER, INTENT(IN) :: n_var_crt
    INTEGER, INTENT(IN), OPTIONAL :: dir_plane ! If top-hat plane averaged
    INTEGER :: dir_plane_local
    REAL (pr), DIMENSION (2,3) :: xyzbox
    REAL (pr) :: wf_1d(-filter_support:filter_support, 1:dim)
    REAL (pr) :: wf((2*filter_support+1)**dim), wf_loc((2*filter_support+1)**dim), u_loc((2*filter_support+1)**dim,1:ie)
    INTEGER :: n_lowpassfilt, lowpassfilt_shift 
    INTEGER :: i_p(0:dim), i_p_f(0:dim), i_l(dim), i_h(dim), ixyz(dim), ixyz1(3)
    INTEGER :: step, i, j, k, kk, idim, dir_1, dir_2
    LOGICAL :: mask_loc((2*filter_support+1)**dim)
    INTEGER :: ONE, i1(1), j_df, wlt_type, face_type
    REAL(pr) :: umm(2)

    INTEGER*8 :: ii, i_p_xyz(0:dim)

    INTEGER  :: nxyz_j_mx(dim), ixyzbox(2,dim)  !indeices of local box vertex coords 
    LOGICAL :: check

#ifdef MULTIPROC
    REAL(pr) :: u_tmp(mn_var:mx_var)
    LOGICAL :: var_mask(ie)

!!$    DO i = 1,ie
!!$       umm(1) = MINVAL(u_local(:,i)); umm(2) = MAXVAL(u_local(:,i))
!!$       CALL parallel_global_sum (REALMINVAL=umm(1))
!!$       CALL parallel_global_sum (REALMAXVAL=umm(2))
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'( "     minmax u_local(:,",i2.2,") ", 2(G20.12,1X) )') &
!!$               i, umm
!!$       END IF
!!$    END DO


    CALL  write_DB (u_local, nlocal, mn_var, mx_var, MIN(j_in,j_lev))
    var_mask = .TRUE.
    ! any of them could be used here
    CALL request_known_list (var_mask, ie, list_sig, MIN(j_in,j_lev))
!!$    CALL make_list_and_request (var_mask, ie, list_sig, MIN(j_in,j_lev))
#endif

    dir_plane_local = 2
    IF(PRESENT(dir_plane)) dir_plane_local = dir_plane

    !WRITE (*,'("1 MIN/MAXVAL(u_loc)=",2(E17.10,X))') MINVAL(u_local(:,mn_var:mx_var)), MAXVAL(u_local(:,mn_var:mx_var))

    ONE = 1
    ixyz = 0
    ixyz1 = 0 ! to ensure that it works with i_c(:,:,:), which is always 3-D

    n_lowpassfilt = 2*filter_support+1
    lowpassfilt_shift = filter_support+1

    wf_1d = 0.0_pr
    IF(lowpassFilterType == lowpassFilterType_TRAPEZOIDAL) THEN ! trapezoidal volume averaged filter
       DO ii = -1,1
          wf_1d(ii,1:dim) = 1.0_pr/REAL(2*2**ABS(ii),pr) 
       END DO
    ELSE IF(lowpassFilterType == lowpassFilterType_TOPHATPlane) THEN ! top-hat plane averaged filter
       ! Determine in-plane directions
       idim = 1
       dir_1 = 0
       dir_2 = 0
       DO WHILE ( idim .LE. dim .AND. dir_1 .EQ. 0 ) 
         IF( idim .NE. dir_plane_local ) dir_1 = idim
         idim = idim + 1
       END DO
       DO WHILE ( idim .LE. dim .AND. dir_2 .EQ. 0 )
         IF( idim .NE. dir_plane_local ) dir_2 = idim
         idim = idim + 1
       END DO
       wf_1d(-filter_support:filter_support,dir_1) = 1.0_pr / REAL(n_lowpassfilt,pr)
       wf_1d(-filter_support:filter_support,dir_2) = 1.0_pr / REAL(n_lowpassfilt,pr)
       wf_1d(0,dir_plane_local) = 1.0_pr
    ELSE ! top-hat volume averaged filter with filter support filt_support
       wf_1d(-filter_support:filter_support,1:dim) = 1.0_pr / REAL(n_lowpassfilt,pr)
    END IF

    IF( tensorialFilt ) THEN !tensorial filter
       PRINT *, 'Curently is not implemented'
       PRINT *, 'If you need tensorial filters, then the only way to do it is to do sequantial filtering from i=1:dim'
       CALL parallel_finalize
       STOP
    ELSE    !volume filter
       !--------------- global use ----------------------------------------
       i_p(0) = 1
       i_p_f(0) = 1
       i_p_f(1:dim) = n_lowpassfilt
       DO ii =1, dim
          i_p_f(ii) = i_p_f(ii-1)*i_p_f(ii)
       END DO


       wf = 1.0_pr
       DO ii = 1,i_p_f(dim)
          ixyz(1:dim) = -filter_support + INT(MOD(ii-1,i_p_f(1:dim))/i_p_f(0:dim-1)) 
          DO idim = 1, dim
             wf(ii) = wf(ii)*wf_1d(ixyz(idim),idim)
          END DO
       END DO

       !=============================== new way ==============================================
       i_p_xyz(0) = 1
       DO i=1,dim
          i_p_xyz(i) = i_p_xyz(i-1)*(1+nxyz(i)-prd(i))
       END DO


       !low-pass filtering at j_filt_local level all the points at level of resolution j_filt_local and below
       DO j_df = MIN(j_in,j_lev),  MIN(j_in,j_full), -1 !@
          step = 2**(j_lev-j_df)
          DO j = 1, j_df
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                      ixyz(1:dim) = INT(MOD(ii-1,i_p_xyz(1:dim))/i_p_xyz(0:dim-1))
                      i_l = ixyz(1:dim) - filter_support*step
                      i_h = ixyz(1:dim) + filter_support*step
                      i_l = (1-prd(1:dim)) * MAX(0,i_l) + prd(1:dim) * i_l
                      i_h = (1-prd(1:dim)) * MIN(nxyz(1:dim),i_h) + prd(1:dim) * i_h
                      i_l = ( i_l-ixyz(1:dim) ) / step
                      i_h = ( i_h-ixyz(1:dim) ) / step

                      check = .FALSE.
                      DO idim = 1,n_var_crt
                         check = check .OR. (u_local(i,idim) <= filt_crt(1,idim) .OR. u_local(i,idim) >= filt_crt(2,idim))
                      END DO
                      IF(check) THEN ! check = T, at least one of u_local(i,:) is outside of a limit bound
                      
                      i_p(1:dim) = (i_h-i_l) + 1
                      DO ii =1, dim
                         i_p(ii) = i_p(ii-1)*i_p(ii)
                      END DO
                      DO ii = 1,i_p(dim)
                         ixyz1(1:dim) = i_l + INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) 
                         kk = 1 + SUM( (filter_support+ixyz1(1:dim))*i_p_f(0:dim-1) ) !how to convert 3-D coordinate to 1-D!
                         ixyz1(1:dim) = ixyz(1:dim)+ step*ixyz1(1:dim)
                         ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
#ifdef MULTIPROC
                         ! u from other processors are in the database, local processor u - in u(nwlt)
                         CALL set_filter_window_values (mn_var, mx_var, ixyz1(1:dim), j_lev, mask_loc(ii), u_tmp(mn_var:mx_var) )
                         u_loc(ii,mn_var:mx_var) = u_tmp(mn_var:mx_var)
#else
                         CALL get_indices_by_coordinate (1, ixyz1(:), j_lev, i1(1), 0)
                         mask_loc(ii) = LOGICAL( i1(1) > 0 )
                         u_loc(ii,mn_var:mx_var)    = u_local(MAX(ONE,i1(1)), mn_var:mx_var) ! if i1 = 0, assign u(1) value, but do not use it in sum
#endif
                         
                         wf_loc(ii)   = wf(kk)
                      END DO
                      DO ii = mn_var, mx_var
                         fuh(i,ii) = SUM( u_loc(1:i_p(dim),ii) * wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) ) / &
                              SUM( wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) )
                      END DO

                      ELSE !check

                      fuh(i,mn_var:mx_var)  = u_local(i,mn_var:mx_var)

                      END IF !check
                   END DO
                END DO
             END DO
          END DO
       END DO
    END IF
    
!!$    PRINT *, 'mn_var, mx_var=', mn_var,mx_var
!!$    DO i = 1,ie
!!$       umm(1) = MINVAL(fuh(:,i)); umm(2) = MAXVAL(fuh(:,i))
!!$       CALL parallel_global_sum (REALMINVAL=umm(1))
!!$       CALL parallel_global_sum (REALMAXVAL=umm(2))
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'( "     minmax fuh(:,",i2.2,") ", 2(G20.12,1X) )') &
!!$               i, umm
!!$       END IF
!!$    END DO

    u_local(:,mn_var:mx_var) = fuh(:,mn_var:mx_var)

    ixyz = 0

  END SUBROUTINE local_lowpass_filt_localpoints

  ! wavelet low-pass filter: all wavelet coefficients at levels j>j_lowpass are set to zero
  SUBROUTINE wlt_lowpass_filt_localbox(u,ie,j_lowpass,flag)
    USE wlt_trns_vars      ! indx_DB
    USE parallel
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: ie, j_lowpass
    REAL (pr), DIMENSION (1:nwlt,1:ie) , INTENT (INOUT) :: u
    INTEGER, INTENT(IN), OPTIONAL :: flag ! 0 - applied in ExplicitFilter, 1 - applied in post_process
    INTEGER :: flag_local
    REAL (pr), DIMENSION (2,3) :: xyzbox

    INTEGER :: j, j_df, wlt_type, face_type, k

    INTEGER :: i, idim, step, i_p(0:dim), ixyz(dim)

    INTEGER*8 :: ii, i_p_xyz(0:dim)

    INTEGER  :: nxyz_j_mx(dim), ixyzbox(2,dim)  !indeices of local box vertex coords 
    LOGICAL :: check

    IF (verb_level.GT.0) THEN
       PRINT *,'global_lowpass_filt(), nwlt = ',  nwlt
       PRINT *,'global_lowpass_filt(), ie = ',  ie
    END IF

    flag_local = 0
    IF(PRESENT(flag)) flag_local = flag
    IF(flag_local == 0) THEN
      xyzbox = xyzbox_pre
    ELSE IF(flag_local == 1) THEN
      xyzbox = xyzbox_post
    END IF

    nxyz_j_mx(1:dim) = mxyz(1:dim)*2**(j_mx-1)
    step = MAX(1,2**(j_mx - j_lev))
    i_p(1:dim) = INT((nxyz_j_mx(:)-prd(:))/step) + 1

    DO idim = 1, dim
      ixyzbox(1,idim) = ceiling( (i_p(idim)-1)* MAX(0.0_pr, (xyzbox(1,idim)-xyzlimits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim)) ) )
      ixyzbox(2,idim) = floor  ( (i_p(idim)-1)* MIN(1.0_pr, (xyzbox(2,idim)-xyzlimits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim)) ) )
    END DO
    IF (par_rank .EQ. 0) write(*,'(A)') 'local wavelet low pass filter performed inside a box with limit indices on level '//CHAR(ICHAR('0')+j_lev)//' : low/high bounds'
    IF (par_rank .EQ. 0) write(*,'(6(1X,I8))') ixyzbox(1,1:dim), ixyzbox(2,1:dim)

    CALL c_wlt_trns (u, ie, 1, ie, HIGH_ORDER, WLT_TRNS_FWD)

    i_p_xyz(0) = 1
    DO i=1,dim
       i_p_xyz(i) = i_p_xyz(i-1)*(1+nxyz(i)-prd(i))
    END DO

    DO j = j_lowpass+1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                   ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                   ixyz(1:dim) = INT(MOD(ii-1,i_p_xyz(1:dim))/i_p_xyz(0:dim-1))

                   check = .TRUE.
                   DO idim = 1, dim
                      check = check .AND. ixyzbox(1,idim)<=ixyz(idim) .AND. ixyz(idim) <= ixyzbox(2,idim)  
                   END DO
                   IF(check) THEN ! check = T, ixyz is inside of the xyzbox

                   u(indx_DB(j_df,wlt_type,face_type,j)%p(k)%i,1:ie) = 0.0_pr

                   END IF
                END DO
             END DO
          END DO
       END DO
    END DO

    CALL c_wlt_trns (u,  ie, 1, ie, HIGH_ORDER, WLT_TRNS_INV)

  END SUBROUTINE wlt_lowpass_filt_localbox

END MODULE wavelet_filters_localbox
