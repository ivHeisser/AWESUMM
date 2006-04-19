!
! This module defines the database that contains all collocation points.
! all routines that directly access the data base are contained in this
! module
!
! Daniel Goldstein January 2004
!

MODULE db_mod
  USE  PRECISION
  USE  sizes
  USE pde
  USE user_case_db !defines n_var_db
  USE wlt_trns_util_mod
  USE wlt_vars
  USE wlt_trns_vars
  USE lines_database ! backend for lines db that does actual data base management
  USE util_vars
  USE db_lines_vars

  IMPLICIT NONE




CONTAINS


!
! Initialize a new grid data base
! 
! Points at j_mn and below are markes active to begin with
SUBROUTINE init_lines_db(j_mn , j_mx, restart)
  IMPLICIT NONE
  INTEGER ,INTENT(IN) :: j_mn, j_mx
  LOGICAL ,INTENT(IN) :: restart !true if restarting
  INTEGER i,ix,iy,iz , ixyz_db(1:dim), j


  ! 
  ! check the number of variables in db match n_var
  ! This is temporary until I figure a better way DG
  !
  !IF( n_var_db /= n_var ) THEN
  !   PRINT *, 'Error n_var_db /= n_var ,Exiting ...'
  !   PRINT *, 'n_var_db = ', n_var_db ,' n_var = ', n_var
  !   PRINT *, 'Exiting ...'
  !   stop
  !END IF

  dbmax(1) = mxyz(1)*2**(j_mx-1)
  dbmax(2) = mxyz(2)*2**(j_mx-1)
  dbmax(3) = mxyz(3)*2**( jd*(j_mx-1) ) !jd==0 for dim=2
  j_mx_db = j_mx ! save the highest level represented in db
  j_mn_db = j_mn ! save the lowest  level represented in db



  !
  ! Intitalize DB backend
  !
  db_nwlt =  init_lines_db_backend( &
    mxyz ,&           ! grid at the level 1
    prd  ,&           ! periodic (1), non-periodic (0)
    j_mn+1 ,&           ! minimum level of initialization
    j_mx ,&           ! maximum level
    n_var_db, 0 ,&    ! number of double and integer values inside a node
	dim ,&            ! dimension     
    IBSET( INT(0), ACTIVE ) ,&    ! flag to set initially for internal points
    BND    ,&          ! flag to set  for boundary points
	j_mn+1  )          ! j_deriv_lev_int set to  initial j_lev
 


    

  ! 
  ! setup map between location and level for the idim dimensions
  ! based on internal max db level j_mx_db
  ALLOCATE( lvl_db(0:MAXVAL(dbmax) ))
  DO i=0,MAXVAL(dbmax)
     lvl_db(i) = ij2j(i, j_mx)     
  END DO

!  N_bnd_db = 0

  db_ghost = 0
  db_n_bnd_total = 0
  len_u_ptrs_to_db_bnd = 0


  !
  ! Setup parameters for u_ptrs_to_db array
  len_u_ptrs_to_db = 0 !so it gets allocated in first call to update_u_from_db
 

  
  ! initalize the lines index array 
  ! This is initialized to the maximum possible number of active lines on any face.
  ! This can be done  less brute force later
  ALLOCATE( lines_indx_backend( (MAXVAL(dbmax-prd)+1 )**2) )

 
  !
  ! IF we are restarting we need to add points to DB that are in u on levels jmn+1 to j_lev
  ! 
  IF( restart ) THEN
	DO i = 1,nwlt
		ixyz_db = indx(i,:)*2**(j_mx-j_lev)
		
		IF( MAXVAL(lvl_db(ixyz_db(1:dim)))   > j_mn_db +1 ) THEN
			
			 !
			 ! Add the node to the DB
			 !
			 !  SUBROUTINE add_node_lines_db_backend (3Dlevel, coord, 
			 !  flags, deriv_lev, truncated_deriv_lev, indx)
			 CALL add_node_lines_db_backend ( &
				lvl_db(ixyz_db(1:dim)), &
				ixyz_db, &
				IBSET( INT(0), ACTIVE) ,  &
				0, &
				0, &
				0)
			 db_nwlt = db_nwlt+1
        END IF
     END DO
  END IF

END SUBROUTINE init_lines_db


!
! This routine updates the u array from the db.
!
SUBROUTINE update_u_from_db(  u , nwlt , ie, n_var_min, n_var_max, db_offset, j_mx, j_out, max_nxyz)

  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt , ie
  REAL (pr), DIMENSION (1:nwlt,1:ie) , INTENT (INOUT) :: u
  INTEGER,   INTENT(IN)    ::  n_var_min, n_var_max, db_offset, j_mx,max_nxyz, j_out

  !local vars  
  TYPE (grid_pt) ,POINTER  :: dbpt
  INTEGER :: i,j
  INTEGER :: ibndr
  INTEGER :: curr_pt !current point 
  LOGICAL lchk
  INTEGER :: indx_line !index into current line being processed
  REAL(pr)             :: line_u(db_offset:db_offset+n_var_max-n_var_min,0:max_nxyz) 
  INTEGER              :: line_flags(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER              :: line_coords(0:max_nxyz,dim)
  INTEGER :: n_active_pts_odd,active_pts_odd(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_delete_pts,delete_pts(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
  INTEGER :: idim, ixyz_loc(3), ixyz_db(3)
  INTEGER :: odim(1:dim-1) ! the face coordinates of the dimensions other then idim 
  !  INTEGER :: ln
  INTEGER :: db_scale !scaleing from local to database indexing
  INTEGER :: db_n_bnd_total_save
  INTEGER :: k, ih, l
  integer :: ii 

  INTEGER ::tst1

  REAL(pr) , dimension(:), ALLOCATABLE :: test1
  !------------ arrays used for indx_DB --------------------
  TYPE :: indx_DB_info_type
     INTEGER :: icoord ! points to global contracted coordinate on wrk array
     INTEGER :: wlt_type, face_type, j_deriv   
  END TYPE indx_DB_info_type
  TYPE   (indx_DB_info_type) :: indx_db_info(1:nwlt)

  INTEGER :: j_df, j_lv, wlt_type, face_type, ishift!, ibndr
  INTEGER :: face_dim, face_val, ixyz(1:dim)
  INTEGER, DIMENSION(dim) :: wlt, face, ivec
  INTEGER, DIMENSION(0:dim) :: i_p, i_p_face, i_p_wlt
  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: face_assigned
  LOGICAL :: face_type_mask(0:3**dim-1)
  INTEGER :: face_type_count, bnd_faces(0:2*dim), face_bnd, iibnd
  !---------------------------------------------------------

  n_delete_pts = 0 ! delete points list not used in this routine

  CALL check_db_access( n_var_min, n_var_max, db_offset , "update_u_from_db()")

  db_scale = (2**(j_mx_db-j_lev))
  ! Make correct size u to take new data
  IF( db_nwlt >  nwlt ) THEN
     PRINT *,'ERROR In update_u_from_db, db_nwlt >  nwlt'
     PRINT *,'Exit ...'
     stop

  END IF
  IF( ALLOCATED(indx) ) DEALLOCATE( indx )
  ALLOCATE( indx(1:nwlt,1:3) )  !NOTE needs to be 1:dim when rest of code is updated

  ! realloc u_ptrs_to_db array if its current length is less then the lenght of u
  !  We allocate u_ptrs_to_db as dimension  1:db_nwlt+u_ptrs_to_db_buf so it will not keep getting
  ! reallocated as it grows in small increments
  IF( len_u_ptrs_to_db < nwlt ) THEN
     IF( ALLOCATED(u_ptrs_to_db ) ) DEALLOCATE( u_ptrs_to_db )
     ALLOCATE( u_ptrs_to_db(1:nwlt+u_ptrs_to_db_buf ) )
     len_u_ptrs_to_db = nwlt+u_ptrs_to_db_buf
  END IF

  ! realloc u_ptrs_to_db_bnd array if its current length is less then the lenght of u (bwlt)
  !  We allocate u_ptrs_to_db_bnd as dimension  1:nwlt+u_ptrs_to_db_buf_bnd so it will not keep getting
  ! reallocated as it grows in small increments
  ! NEED A BETTER WAY TO DOTHIS DG.
  !!Print*,'len_u_ptrs_to_db_bnd , db_n_bnd_total',len_u_ptrs_to_db_bnd , db_n_bnd_total
  !!IF( len_u_ptrs_to_db_bnd < nwlt ) THEN
  !!    IF( ALLOCATED(u_ptrs_to_db_bnd ) ) DEALLOCATE( u_ptrs_to_db_bnd )
  !!    len_u_ptrs_to_db_bnd = nwlt+u_ptrs_to_db_buf_bnd
  !!	ALLOCATE( u_ptrs_to_db_bnd(1:len_u_ptrs_to_db_bnd ) )
  !!	
  !!END IF

  db_n_bnd_total_save = db_n_bnd_total !check that we get all the bnd points in the first sweep 
  db_n_bnd_total = 0


  !
  ! indx_DB setup
  !

  ! creating forward and backward mapping, in future has to go thrhough wavelt families and levels to create DB own indx.
  i_p(0) = 1
  i_p_face(0) = 1
  i_p_wlt(0) = 1
  DO i=1,dim
     i_p(i) = i_p(i-1)*(1+nxyz(i))
     i_p_face(i) = i_p_face(i-1)*3
     i_p_wlt(i) = i_p_wlt(i-1)*2
  END DO
  DO i = 1,dim
     ivec(i) = dim-i+1
  END DO


  !----
   !   indx_DB(:,:,:,:)%length = 0
   ! indx_DB(:,:,:,:)%shift  = 1
  IF(.NOT.ALLOCATED(indx_DB)) THEN
     ALLOCATE(indx_DB(1:j_mx_DB,0:2**dim-1,0:3**dim-1,1:j_mx_DB))
     DO j = 1, j_mx_DB
        DO wlt_type = MIN(j-1,1),2**dim - 1
!        DO wlt_type = 0,2**dim - 1
           DO face_type = 0, 3**dim - 1
              DO j_df = 1, j_mx_DB
                 NULLIFY (indx_DB(j_df,wlt_type,face_type,j)%p)
                 indx_DB(j_df,wlt_type,face_type,j)%real_length = 0
                 indx_DB(j_df,wlt_type,face_type,j)%length = 0
				 indx_DB(j_df,wlt_type,face_type,j)%shift = 1
              END DO
           END DO
        END DO
     END DO
     face = 0 
     face_type_internal = SUM((face+1)*i_p_face(0:dim-1))
  END IF

  !
  ! Copy new data to u
  ! It is important that the data is copied in the following order
  ! first internal points by level starting with level 1
  ! then boundary points by level starting with level 1
  ! This ordering is used in the solver part of the code.
  !
  ! In this section following index arrays are updated that are
  ! used in solver part of code.
  ! lv_intrnl  -
  ! indx       - index that associated location in u with domain location
  ! Only if the data base has changed!!!
  !
  !IF ( db_dirty ) THEN

  !
  curr_pt = 0
  !  lv_intrnl = 0

  !---------- go through internal points level by level (Building indx() array )
  ! Field is traversed starting at j=1 up to j=j_lev. Points
  ! picked up on level j are then ignored when they are hit on higher levels.
  ! Boundary points are skipped in this loop. They are done below.
  idim = 1


  !If everything is made frm indx_DB we only need to pull all the points once and
  ! fill indx_DB and then fill u in order afterwards..DG
  !  DO j =1,j_out
  !     lv_intrnl(j) = lv_intrnl(j-1) !WILL BE MADE FROM indx_DB



  CALL get_active_lines_indx( idim, j_out)

  !DO ln = 1, nlines


  !  get all active pts on this line
  line_u = 0.0_pr !We have to zero line_u because we never call put_active_line() in this routine
  line_flags = 0  !We have to zero line_flags because we never call put_active_line() in this routine

  DO WHILE ( get_active_line( idim, j_out, j_lev ,max_nxyz, db_offset,db_offset+n_var_max-n_var_min, &
       line_u, line_flags, line_ptrs, line_coords, odim, &
       active_pts_odd, n_active_pts_odd, &
       active_pts_even, n_active_pts_even,&
       j_above, n_j_above, delete_pts, n_delete_pts, NO_DELETE ,NO_GET_J_ABOVE , LINE_ONE, NO_GHOST_PTS) )  



     DO i=1,n_active_pts_even
        indx_line = active_pts_even(i)

        ixyz_db = line_coords(indx_line,:)
        ixyz_loc  = ixyz_db / db_scale 
        !ixyz_loc(idim)   = indx_line
        !ixyz_db(idim)   = indx_line* db_scale 



        !
        ! for each active point check its level and 
        ! if it is for the current level we are indexing add it to the index
        !


        IF ( BTEST( line_flags(indx_line), ACTIVE ) ) THEN ! NOT NEEDED, TESTING ONLY


           !
           ! Debug check for GHOST pts
           !
           IF( BTEST( line_flags(indx_line), GHOST ) )THEN
              PRINT  *, 'SSupdate_u_from_db error, ghost pt found, ', ixyz_db, char_flags(line_flags(indx_line))
              stop
           END IF

           
           !IF( j == MAXVAL( lvl_db(ixyz_db(1:dim)))  ) THEN

              curr_pt = curr_pt + 1

              ! done in update_u_from_db_noindeces() below  u(curr_pt,n_var_min:n_var_max) = line_u(:,indx_line) 
              indx(curr_pt,1:3) = ixyz_loc


              u_ptrs_to_db(curr_pt)%ptr => line_ptrs(indx_line)%ptr !set ptr back in db 
              u_ptrs_to_db(curr_pt)%ptr%indx = curr_pt !added DG 020405

              !
              ! Save information for ind_DB
              !
			  j = MAXVAL( lvl_db(ixyz_db(1:dim)))
              face = (-1 + 2*INT(ixyz_loc(1:dim)/nxyz(1:dim))+ MIN(1,MOD(ixyz_loc(1:dim),nxyz(1:dim)))) * (1 - prd(1:dim))       
              wlt = MIN(MIN(1,j-1),MOD(ixyz_loc(1:dim),2**(j_lev-j+1)))
              face_type = SUM((face+1)*i_p_face(0:dim-1))
              wlt_type = SUM(wlt(ivec)*i_p_wlt(0:dim-1))

              indx_db_info(curr_pt)%wlt_type  = wlt_type
              indx_db_info(curr_pt)%face_type = face_type
              indx_db_info(curr_pt)%j_deriv   = u_ptrs_to_db(curr_pt)%ptr%deriv_lev
              indx_db_info(curr_pt)%icoord    = 1+SUM(ixyz_db(1:dim)*i_p(0:dim-1)) ! contracted index on j_lev level
              indx_DB(indx_db_info(curr_pt)%j_deriv,wlt_type,face_type,j)%real_length = &
                 indx_DB(indx_db_info(curr_pt)%j_deriv,wlt_type,face_type,j)%real_length + 1
           !END IF
        ELSE ! NOT NEEDED, TESTING ONLY
           PRINT *,'TEST in update_u_from_db() non-active points found, Exiting'  ! NOT NEEDED, TESTING ONLY
           stop  ! NOT NEEDED, TESTING ONLY
        END IF  ! NOT NEEDED, TESTING ONLY
     END DO ! i=1,n_active_pts_even

  END DO

!END DO

! Sanity check
! check that we get all the bnd points in the first sweep 
!!IF(db_n_bnd_total_save /= db_n_bnd_total ) THEN
!!	PRINT *, 'ERROR in update_u_from_db(),  db_n_bnd_total_save /= db_n_bnd_total, Exiting...'
!!	stop
!!END IF



!-----------------------------------
! setup indx_db
! go through indx_DB from 1:nwlt 
! first timne for each family point p the next unused item in indx_list_DB_array
! and then fill info from  indx_db_info (need to save ptr in in indx struct to be able to rebuild
!  u_ptrs_to_db in correct order
curr_pt  = 0 ! use curr_pt to keep track of current first free in indx_list_DB_array
!note indx_list_DB_array realloced to 1:nwlt in indices_db called in adapt_grid
Do i = 1,nwlt
  wlt_type  = indx_db_info(i)%wlt_type 
  face_type = indx_db_info(i)%face_type
  j_df      = indx_db_info(i)%j_deriv 
  j         = MAXVAL( lvl_db(indx(i,1:dim) * db_scale))

  ! if first time for this family then get storage for the indx_list_DB elements
  IF( indx_DB(j_df,wlt_type,face_type,j)%length == 0 ) THEN

     ! point to next free place in indx_list_DB_array
     indx_DB(j_df,wlt_type,face_type,j)%p => indx_list_DB_array(curr_pt+1:curr_pt+indx_DB(j_df,wlt_type,face_type,j)%real_length)

     ! leave room for all the elements of this type in the indx_list_DB_array
     curr_pt = curr_pt + indx_DB(j_df,wlt_type,face_type,j)%real_length
  END IF

  indx_DB(j_df,wlt_type,face_type,j)%length =	&
     indx_DB(j_df,wlt_type,face_type,j)%length + 1

  ! save ptr to node
  indx_DB(j_df,wlt_type,face_type,j)%p( indx_DB(j_df,wlt_type,face_type,j)%length )%DBpointer%ptr &
     => u_ptrs_to_db(i)%ptr

  ! save indx and index into 1:nwlt arrays

  ! save contracted single int coordinate notation
  indx_DB(j_df,wlt_type,face_type,j)%p( indx_DB(j_df,wlt_type,face_type,j)%length )%ixyz = indx_db_info(i)%icoord


END DO


!
! now go through indx_DB, intrnl first (face_type == 0) and then bndry points (face_type > 0 ) 

!
!
face_type_map = -1 
face_type_map(0) = (3**dim-1)/2

!DO i=0,3**dim-1
!   IF(i /= face_type_map(0)) THEN
!      face_type = face_type + 1
!	  face_type_map(face_type) = i
!   END IF
!END DO


!
! Define order of elements in flat representation of u
! Points broken up as:
! Face type (interior points first)
! then within face types they are broken by level, wlt_type, deriv level
!
! NOTE: when lv_bnd is not used infuture this order can be changed to face_type,wlt_type,j	
curr_pt = 0
lv_intrnl = 0
! Internal points
face_type = 0
   DO j = 1, j_lev
!    lv_intrnl(j) = lv_intrnl(j-1) !WILL BE MADE FROM indx_DB
	 DO wlt_type = MIN(j-1,1),2**dim-1 
       DO j_df = j, j_lev

           DO ii= 1,indx_DB(j_df,wlt_type,face_type_map(face_type),j)%length
!              lv_intrnl(j) = lv_intrnl(j)+1 
			  curr_pt = curr_pt +1
              u_ptrs_to_db(curr_pt)%ptr =>  indx_DB(j_df,wlt_type,face_type_map(face_type),j)%p(ii)%DBpointer%ptr

              indx_DB(j_df,wlt_type,face_type_map(face_type),j)%p( ii )%i = curr_pt
           END DO

        END DO
     END DO
  END DO




!Boundary points
face_type_mask = .FALSE.
face_type_mask(face_type_map(0)) = .TRUE.
face_type_count = 0
bnd_faces(0:2*dim) = 0
DO ii=1,2*dim
   idim = INT((ibnd(ii)+1)/2)
   face_bnd = 2*(ibnd(ii)-2*(idim-1)-1)-1
   bnd_faces(ii) = bnd_faces(ii-1)
   DO face_type = 1, 3**dim - 1
	  face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
	  IF( face(idim) == face_bnd .AND. .NOT.face_type_mask(face_type)) THEN
          face_type_count = face_type_count + 1
          bnd_faces(ii) = bnd_faces(ii) + 1
		  face_type_map(face_type_count) = face_type
		  face_type_mask(face_type) = .TRUE.
	  END IF
   END DO
END DO
PRINT *, COUNT(face_type_mask),face_type_count,SUM(bnd_faces)
DO iibnd=1,2*dim
   DO j = 1, j_lev
	  DO face_type = bnd_faces(iibnd-1)+1, bnd_faces(iibnd)
!      lv_intrnl(j) = lv_intrnl(j-1) !WILL BE MADE FROM indx_DB
	     DO wlt_type = MIN(j-1,1),2**dim-1 
            DO j_df = j, j_lev
              DO ii = 1,indx_DB(j_df,wlt_type,face_type_map(face_type),j)%length
!                lv_intrnl(j) = lv_intrnl(j)+1 
		     	  curr_pt = curr_pt +1
                  u_ptrs_to_db(curr_pt)%ptr =>  indx_DB(j_df,wlt_type,face_type_map(face_type),j)%p(ii)%DBpointer%ptr
                  indx_DB(j_df,wlt_type,face_type_map(face_type),j)%p( ii )%i = curr_pt
              END DO
           END DO
        END DO
      END DO
   END DO
END DO

! sanity check
IF( curr_pt == 0 ) THEN
  PRINT *,'Error, no active points to return in update_u_from_db(), Exiting...'
  STOP
END IF

!
! Consistency check
!
IF( curr_pt /= nwlt ) THEN
  PRINT *,' Error, curr_pt /= nwlt in update_u_from_db'
  PRINT *,'curr_pt = ', curr_pt 
  PRINT *,'nwlt = ', nwlt
  PRINT *, 'Exiting ...'
  stop
END IF

!
! update ... from indices from indx_DB
!
CALL update_indices_from_indx_DB(nwlt)
!_____________________________________________________________________________________________________________

!
! Update lv_intrnl, lv_bnd, & indx from indx_DB
!
!SUBROUTINE update_indices_from_indx_DB(nwlt)
!   IMPLICIT NONE
!   INTEGER , INTENT(IN) :: nwlt
!   INTEGER :: i , j , ixyz(1:dim)
!
!  !------------ arrays used for indx_DB --------------------
!  INTEGER :: j_df, j_lv, wlt_type, face_type, ishift, ibndr
!  INTEGER :: face_dim, face_val
!  INTEGER, DIMENSION(dim) :: wlt, face, ivec
!  INTEGER, DIMENSION(0:dim) :: i_p, i_p_face, i_p_wlt
!  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: face_assigned
  !---------------------------------------------------------
!  INTEGER :: nwlt_loc ! for checking



   ! creating forward and backward mapping, in future has to go thrhough wavelt families and levels to create DB own indx.
   i_p(0) = 1
   i_p_face(0) = 1
   i_p_wlt(0) = 1
   DO i=1,dim
     i_p(i) = i_p(i-1)*(1+nxyz(i))
     i_p_face(i) = i_p_face(i-1)*3
     i_p_wlt(i) = i_p_wlt(i-1)*2
   END DO
   DO i = 1,dim
     ivec(i) = dim-i+1
   END DO


    IF(ALLOCATED(lv_intrnl)) DEALLOCATE(lv_intrnl)
    ALLOCATE(lv_intrnl(0:j_lev))
    face = 0 
    face_type = SUM((face+1)*i_p_face(0:dim-1))
    lv_intrnl(0) = 0
    DO j = 1, j_lev
       lv_intrnl(j) = lv_intrnl(j-1)
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO j_df = j, j_lev
             lv_intrnl(j) = lv_intrnl(j) + indx_DB(j_df,wlt_type,face_type,j)%length  
          END DO
       END DO
    END DO
    nwlt_loc = lv_intrnl(j_lev)
    IF(ALLOCATED(lv_bnd)) DEALLOCATE(lv_bnd) !changed
    ALLOCATE(lv_bnd(0:3,1:2*dim,0:j_lev)) !changed
    IF(ALLOCATED(face_assigned)) DEALLOCATE(face_assigned)
    ALLOCATE(face_assigned(0:3**dim-1,1:j_mx))
    face_assigned = .FALSE.
    face_assigned((3**dim-1)/2,:) = .TRUE. !internal points
    IF( MINVAL(prd(1:dim)) == 0 ) THEN !non-periodic at least in one direction
       DO i=1,2*dim
          IF(ibnd(i) == 1 .AND. prd(1) == 0) THEN 
             !left  boundary (xmin)
             face_dim = 1
             face_val =-1
          ELSE IF(ibnd(i) == 2 .AND. prd(1) == 0) THEN 
             !right boundary (xmax)
             face_dim = 1
             face_val = 1
          ELSE IF(ibnd(i) == 3 .AND. prd(2) == 0) THEN 
             !bottom boundary (ymin)
             face_dim = 2
             face_val =-1
          ELSE IF(ibnd(i) == 4 .AND. prd(2) == 0) THEN 
             !top boundary (ymax)
             face_dim = 2
             face_val = 1
          ELSE IF(dim == 3 .and. ibnd(i) == 5 .AND. prd(3) == 0) THEN 
             !bottom boundary (zmin)
             face_dim = 3
             face_val =-1
          ELSE IF(dim == 3 .and. ibnd(i) == 6 .AND. prd(3) == 0) THEN 
             !top boundary (zmax)
             face_dim = 3
             face_val = 1
          END IF
          DO j=1,j_lev  !--- the following do-loop changed to set up indicies for multilevel calculations.
             lv_bnd(0,i,j) = nwlt_loc+1 
             lv_bnd(1,i,j) = nwlt_loc   
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                IF( face(face_dim) == face_val .AND. .NOT.face_assigned(face_type,j) ) THEN
                   face_assigned(face_type,j) = .TRUE.
                   DO wlt_type = MIN(j-1,1),2**dim-1
                      DO j_df = j, j_lev
                         nwlt_loc = nwlt_loc + indx_DB(j_df,wlt_type,face_type,j)%length
                         lv_bnd(1,i,j) = lv_bnd(1,i,j) + indx_DB(j_df,wlt_type,face_type,j)%length
                      END DO
                   END DO
                END IF
             END DO
          END DO
       END DO
    END IF
    DEALLOCATE(face_assigned)




    ! update the lv_bnd(2:3, , ) 
    ! The 2:3 indices are for mappign the bnd points to the end of a lower level 
    ! in the flat u array. Used in diff_aux()
    DO j=1,j_lev
       i = 1
       lv_bnd(2,i,j) = lv_intrnl(j) + 1
       lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
       DO i=2,2*dim
          lv_bnd(2,i,j) = lv_bnd(3,i-1,j) + 1
          lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
       END DO
    END DO


    ! ensures compatibility with the old code
    ! setting shift for internal points to 0
    face = 0 
    face_type = SUM((face+1)*i_p_face(0:dim-1))
    indx_DB(1:j_lev,0:2**dim-1,face_type,1:j_lev)%shift = 0 ! internal points
    DO ibndr=1,2*dim
       DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_lev)
          ixyz(1:dim) = indx(i,1:dim)
          face = (-1 + 2*INT(ixyz(1:dim)/nxyz(1:dim))+ MIN(1,MOD(ixyz(1:dim),nxyz(1:dim)))) * (1 - prd(1:dim))
          j = ixyz2j(ixyz,j_lev)
          wlt = MIN(MIN(1,j-1),MOD(ixyz,2**(j_lev-j+1)))
          face_type = SUM((face+1)*i_p_face(0:dim-1))
          wlt_type = SUM(wlt(ivec)*i_p_wlt(0:dim-1))
          DO j_lv = 1, j_lev ! j_lv - level of resolution for which u is supplied.
             ishift = lv_bnd(2,ibndr,j_lv)-lv_bnd(0,ibndr,1)
             IF(indx_DB(j_lv,wlt_type,face_type,j)%shift == 1) indx_DB(j_lv,wlt_type,face_type,j)%shift = ishift
          END DO
       END DO
    END DO

    !
	! sanity check
	!
	IF( nwlt /= nwlt_loc ) THEN

	    PRINT *,'ERROR in update_indices_from_indx_DB(), nlwt /= nwlt_loc '
		PRINT *,'Exiting...'
		STOP
	END IF
!END SUBROUTINE update_indices_from_indx_DB

!_______________________________________________________________________________________________




! up date the lv_bnd(2:3, , ) 
! the index 2:3 of this array is the mapping needed to put the bnd pnts after level j
! in the flat u array. This is used in diff_aux_db()

!!  DO j=1,j_lev
!!     i = 1
!!     lv_bnd(2,i,j) = lv_intrnl(j) + 1
!!     lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
!!     DO i=2,2*dim
!!        lv_bnd(2,i,j) = lv_bnd(3,i-1,j) + 1
!!        lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
!!     END DO
!!  END DO



IF(ALLOCATED(x)) DEALLOCATE(x)
ALLOCATE(x(1:nwlt,1:dim))
x=0.0_pr  

DO idim =1,dim
  DO i=1,nwlt
     x(i,idim) = xx(indx(i,idim),idim)
  END DO
END DO

!
! Setup arrays that index into flat array structure by derivative level.
!
! NOTE: this should really be done in set_ghost_pts_db() where the derivative levels are defined.
! this way the data is accessed from far memory one less time. DG
! CUrrently this is called before the first call to set_ghost_pts_db() so
! deriv_lev is undefined!!
!
 lv(0) = 0
 DO j = 1, j_lev
    lv(j) = lv(j-1)
    DO i = 1, nwlt
	       ! If the neighborhood contains a point at level j then we add this point to the
       ! list of points for which the derivative will be done at level j
        IF ( u_ptrs_to_db(i)%ptr%deriv_lev == j) THEN ! 
          lv(j) = lv(j)+1  ! keep track of the # of points who's derivative is done at this level
          nlv(1,lv(j)) = i ! add this point to the list of pts who's derivative is done at this level
		  nlv(2:4,lv(j)) =  u_ptrs_to_db(i)%ptr%reg_grid_index / db_scale
       END IF
	END DO
END DO


!
! for each level j (j_in in c_diff_fast ) find all points whos 
! deriviative level is greater or equal to j and whos phsycal 3d level is j or less
!
nwltj = 0
lvj = 0
DO j = 1, j_lev
  DO k  = lv(j-1)+1, lv(j_lev) ! lv(j-1)+1, lv(j) derivative needs to calculated on level j
     i  = nlv(1,k) ! map into the actual u vector
     lchk=.FALSE.
     IF(i <= lv_intrnl(j)) lchk = .TRUE. ! belongs to physcal 3d level j or less
     DO ih=1,2*dim ! check if not on bndry
        IF(lv_bnd(0,ih,1)<= i .AND. i <= lv_bnd(1,ih,j)) lchk = .TRUE.
     END DO
     IF(lchk) nwltj = nwltj + 1 !belongs to my level j
  END DO
  lvj(j) = nwltj
END DO

IF(allocated(nlvj)) DEALLOCATE(nlvj)
ALLOCATE(nlvj(1:4,1:nwltj))
nlvj = 0

!Now we go through and fill nlvj( 1 , l) == index into u
l = 0
DO j = 1, j_lev
  DO k  = lv(j-1)+1, lv(j_lev)
     i  = nlv(1,k)
     lchk=.FALSE.
     IF(i <= lv_intrnl(j)) lchk = .TRUE.
     DO ih=1,2*dim
        IF(lv_bnd(0,ih,1)<= i .AND. i <= lv_bnd(1,ih,j)) lchk = .TRUE.
     END DO
     IF(lchk) THEN 
        l = l + 1
        nlvj(1,l) = i
        nlvj(2:4,l) =  u_ptrs_to_db(i)%ptr%reg_grid_index / db_scale
     END IF
  END DO
END DO


!
! Set j_full
! j_full is used to determine the minimum level for derivatives
j_full=j_lev
DO WHILE(lv(j_full) /= 0 .AND. j_full>1)
  j_full=j_full-1
END DO
! PRINT *,'j_full:',j_full,j_lev
! PRINT *,'lv: ',lv
j_full = MAX(1,j_full-1)
! PRINT *,'j_full:',j_full,j_lev



!*********************************************************************************************
!* Setup indx_DB
!* This part should be the same for all DB types with few modifications related to DB maping *  
!*********************************************************************************************

IF( .NOT. ALLOCATED(Nwlt_lev) )  ALLOCATE(Nwlt_lev(1:j_mx,0:1)) ! allocates only once for all levels up to j_mx

Nwlt_lev(:,:) = 0
DO j = 1, j_lev
  Nwlt_lev(j,0) = lv_intrnl(j)      ! # of internal points on level j and below
  Nwlt_lev(j,1) = lv_bnd(3,2*dim,j) ! # of all points on level j and below
END DO
!
!================== Set up list of pointes based on wlt_type, face_type, j, j_diff, 
!                   where j_diff is the level at which derivative is taken
!
!
!initializing
!
IF(j_lev > j_mx_DB) THEN
  WRITE(*,'("ERROR: j_lev>j_mx_DB")')
  STOP
END IF



!*********************************************************************************************
!* END Setup indx_DB
!*********************************************************************************************

END SUBROUTINE update_u_from_db



!
! update_u_from_db_noidices 
! In this routine we update the values in u from the db
! No indices are changed. Only use this routine if the 
! grid has not changed since the last call to update_u_from_db()
!
SUBROUTINE update_u_from_db_noidices(  u , nwlt , ie, n_var_min, n_var_max , db_offset)
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie
  REAL (pr), INTENT(INOUT) :: u(1:nwlt,1:ie)
  INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset
  INTEGER :: i

  CALL check_db_access( n_var_min, n_var_max, db_offset , "update_u_from_db_noidices()")

  DO i = 1,nwlt
    u(i,n_var_min:n_var_max) = u_ptrs_to_db(i)%ptr%u(db_offset:db_offset+n_var_max-n_var_min)
	u_ptrs_to_db(i)%ptr%indx = i !added DG S  
  END DO
 
 
END SUBROUTINE update_u_from_db_noidices




!
! update_db_from_u 
! In this routine we update the values in db from u 
!
SUBROUTINE update_db_from_u(  u , nwlt , ie, n_var_min, n_var_max, db_offset )
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie
  REAL (pr), INTENT(IN) :: u(1:nwlt,1:ie)
  INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset
  INTEGER :: i

  CALL check_db_access( n_var_min, n_var_max, db_offset , "update_db_from_u()")

  DO i = 1,nwlt
    u_ptrs_to_db(i)%ptr%u(db_offset:db_offset+n_var_max-n_var_min) =  u(i,n_var_min:n_var_max)
	u_ptrs_to_db(i)%ptr%indx = i ! save linear index 
  END DO
 
 
END SUBROUTINE update_db_from_u


! update_db_from_u_mask 
! In this routine we update the values in db from u if they are masked
!
SUBROUTINE update_db_from_u_mask(  u , nwlt , ie, mask, mask2, use_second_mask, db_offset )
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie
  REAL (pr), INTENT(IN) :: u(1:nwlt,1:ie)
  LOGICAL,   INTENT(In) :: mask(1:ie), mask2(1:ie)
  LOGICAL,   INTENT(IN) :: use_second_mask
  INTEGER,   INTENT(IN) :: db_offset
  INTEGER :: i, n_var_min, n_var_max, data_indx(1:ie)

  !
  ! Make integer array to access data
  !
  n_var_min = 1
  n_var_max = 0
  DO i = 1,ie
	IF( mask(i) ) THEN
		n_var_max = n_var_max + 1
		data_indx(n_var_max) = i
	END IF
  END DO

  IF( use_second_mask ) THEN
	DO i = 1,ie
		IF( mask2(i) .AND. .NOT. mask(i) ) THEN
			n_var_max = n_var_max + 1
			data_indx(n_var_max) = i
		END IF
	END DO

  END IF

  CALL check_db_access( n_var_min, n_var_max, db_offset , "update_db_from_u()")

  DO i = 1,nwlt
    u_ptrs_to_db(i)%ptr%u(db_offset:db_offset+n_var_max-n_var_min) =  u(i,data_indx(1:n_var_max))
	u_ptrs_to_db(i)%ptr%indx = i ! save linear index 
  END DO
 
 
END SUBROUTINE update_db_from_u_mask

! update_u_from_db_mask 
! In this routine we update the values in u from db if they are masked
!
SUBROUTINE update_u_from_db_mask(  u , nwlt , ie, mask, mask2, use_second_mask, db_offset )
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie
  REAL (pr), INTENT(INOUT) :: u(1:nwlt,1:ie)
  LOGICAL,   INTENT(In) :: mask(1:ie), mask2(1:ie)
  LOGICAL,   INTENT(IN) :: use_second_mask
  INTEGER,   INTENT(IN) :: db_offset
  INTEGER :: i, n_var_min, n_var_max, data_indx(1:ie)

  !
  ! Make integer array to access data
  !
  n_var_min = 1
  n_var_max = 0
  DO i = 1,ie
	IF( mask(i) ) THEN
		n_var_max = n_var_max + 1
		data_indx(n_var_max) = i
	END IF
  END DO

  IF( use_second_mask ) THEN
	DO i = 1,ie
		IF( mask2(i) .AND. .NOT. mask(i) ) THEN
			n_var_max = n_var_max + 1
			data_indx(n_var_max) = i
		END IF
	END DO

  END IF

  CALL check_db_access( n_var_min, n_var_max, db_offset , "update_db_from_u()")

  DO i = 1,nwlt
    u(i,data_indx(1:n_var_max)) = u_ptrs_to_db(i)%ptr%u(db_offset:db_offset+n_var_max-n_var_min) 
	!u_ptrs_to_db(i)%ptr%indx = i ! save linear index 
  END DO
 
 
END SUBROUTINE update_u_from_db_mask


!
! Make input args:
! lv_intrnl
! lv_bnd
!
! called from wlt_interpolate() in wavelet_3d_lines.f90
!
SUBROUTINE update_db_from_u_interpolate(  u , nlocal , ie, mn_var, mx_var, j_in, j_out )
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nlocal, ie, mn_var, mx_var, j_in, j_out
  REAL (pr), INTENT(IN) :: u(1:nlocal,1:ie)
  INTEGER :: i, ibndr, ishift

  DO i=1,lv_intrnl(j_in)
  		u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) =  u(i,mn_var:mx_var)
		u_ptrs_to_db(i)%ptr%indx = i ! save linear index 
  END DO
  DO ibndr=1,2*dim
     ishift = lv_bnd(2,ibndr,j_in)-lv_bnd(0,ibndr,1)
     DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_in)
  		u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) =  u(i+ishift,mn_var:mx_var)
     END DO
  END DO

  !
  ! Zero out from j_in to j_out
  !
  IF( j_in < j_out ) THEN

	  DO i=lv_intrnl(j_in)+1,lv_intrnl(j_out)
  			u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) =  0.0_pr
	  END DO
	  DO ibndr=1,2*dim
		 DO i=lv_bnd(0,ibndr,j_in)+1,lv_bnd(1,ibndr,j_out)
  			u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) =  0.0_pr
		 END DO
	  END DO

  END IF ! ( j_in < j_out )

END SUBROUTINE update_db_from_u_interpolate


!
! Make input args:
! lv_intrnl
! lv_bnd
!
! called from wlt_interpolate() in wavelet_3d_lines.f90
!
SUBROUTINE update_u_from_db_interpolate(  u , nwlt , ie, mn_var, mx_var, j_in, j_out )
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: nwlt, ie, mn_var, mx_var, j_in, j_out
  REAL (pr), INTENT(INOUT) :: u(1:nwlt,1:ie)
  INTEGER :: i,ibndr, ishift

  DO i=1,lv_intrnl(j_out)

    u(i,mn_var:mx_var) = 	u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) 

  END DO
  DO ibndr=1,2*dim
     ishift = lv_bnd(2,ibndr,j_out)-lv_bnd(0,ibndr,1)
     DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_out)
  
      u(i+ishift,mn_var:mx_var) = 	u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) 

     END DO
  END DO

END SUBROUTINE update_u_from_db_interpolate

!
! check we are using legal values to access db
!
SUBROUTINE check_db_access( n_var_min, n_var_max, db_offset , func_name)
  IMPLICIT NONE
  INTEGER,   INTENT(IN) :: n_var_min, n_var_max, db_offset
  CHARACTER (LEN=*)     :: func_name ! name of function we are called from
  LOGICAL               :: error


  error = .FALSE.
  IF( db_offset > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " db_offset > n_var_db, Exiting..." )') TRIM(func_name)
	 PRINT *, 'db_offset = ', db_offset
	 error = .TRUE.
  END IF
  IF( db_offset+n_var_max-n_var_min > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " db_offset+n_var_max-n_var_min > n_var_db" )') TRIM(func_name)
	 PRINT *, 'db_offset+n_var_max-n_var_min = ', db_offset+n_var_max-n_var_min
	 error = .TRUE.
  END IF
  IF( n_var_min < 0 .OR. n_var_min > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " n_var_min < 0 .OR. n_var_min > n_var_db" )') TRIM(func_name)
	 PRINT *, 'n_var_min = ', n_var_min
	 error = .TRUE.
  END IF
  IF( n_var_max < n_var_min .OR. n_var_max > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " n_var_max < n_var_min .OR. n_var_max > n_var_db" )') TRIM(func_name)
	 PRINT *, 'n_var_min = ', n_var_min
	 PRINT *, 'n_var_max = ', n_var_max
	 error = .TRUE.
  END IF

  IF( error ) THEN
     PRINT *,'n_var_db = ', n_var_db
	 PRINT *,'Exiting..'
     STOP
  END IF
 
END SUBROUTINE check_db_access

!
! Find level based on max level in each direction
! PURE Temporaily not pure so bounds checking works with absoft compiler 
FUNCTION  db_find_lvl_3d( reg_grid)
  IMPLICIT NONE 
  INTEGER, INTENT (IN) :: reg_grid(1:3)
  INTEGER :: db_find_lvl_3d

!PRINT *,reg_grid
  ! check valid grid indices
  IF( reg_grid(1) > dbmax(1)-prd(1) .OR. reg_grid(1) < 0 .OR. & 
      reg_grid(2) > dbmax(2)-prd(2) .OR. reg_grid(2) < 0 .OR. &
      reg_grid(3) > dbmax(3)-prd(3) .OR. reg_grid(3) < 0 )  THEN
      PRINT *, 'Error in db_find_lvl_3d. Incorrect reg_grid.. '
      PRINT *, 'reg_grid = ', reg_grid
      PRINT *, 'Exiting...'
      stop 
   END IF 
 


  db_find_lvl_3d = MAX( lvl_db(reg_grid(1)), lvl_db(reg_grid(2)))
  IF( dim == 3 ) THEN
     db_find_lvl_3d = MAX( db_find_lvl_3d, lvl_db(reg_grid(3)))
  END IF

END FUNCTION  db_find_lvl_3d

!
! This routine returns a list of lines in the idim direction that are
! required for the level j transform that have some active points on them.
!
! (3d level <= j+1)
!
SUBROUTINE get_active_lines_indx( idim, j)
  IMPLICIT NONE 
  INTEGER , INTENT(IN) :: idim, j
  INTEGER :: ixyz_db(1:3), ii,jj, iidim,iiidim


  ! Check we are not called with idim ==3 if we are only doing 2D
  IF( idim > dim ) THEN
     PRINT *,'Error in get_active_lines_indx(), idim > dim, Exiting ...'
     stop
  END IF

  CALL get_active_lines_indx_backend (idim, j, lines_indx_backend, numlines_indx_backend)
  

  !
  ! Reset start_dim_sweep
  ! then the next call to get_active_lines will get the first active line
  !
  lines_indx_current = 0 !zero lines_indx_current counter

END SUBROUTINE get_active_lines_indx


!
! Get the active points on a given line for a given level transform
!
! j - get pts on line associeted with level "j" and below (1D level)
! j_lev_out - current max level in solver (j_lev) which is different then the
!             max level internal to the db. 
! get_del   - ! Flag to define whether to get DELETE points in get_active_line()
!             1 NO_DELETE=0, GET_DEL_PTS=1, GET_DEL_INLST=2 
! get_j_above ! flag to get pts on level above (j+1)
!             ! GET_ABOVE_PTS=0, NO_GET_J_ABOVE=1
! get_odd_even !  LINE_ONE=0, LINE_EVEN_ODD=1
!
! current ln pointer lines_indx_current reset in call to get_active_lines_indx()
!
FUNCTION get_active_line( idim, j, j_lev_out, max_nxyz_out,   mn_var,mx_var, &
     line_u, line_flags, line_ptrs, line_coords, odim,  &
     active_pts_odd, n_active_pts_odd, &
     active_pts_even, n_active_pts_even, &
     j_above, n_j_above, delete_pts, n_delete_pts, get_del , get_j_above, get_odd_even, get_ghost) 
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  max_nxyz_out
  INTEGER , INTENT(IN)   :: idim,mn_var,mx_var, j,j_lev_out
  INTEGER , INTENT(INOUT):: active_pts_odd(max_nxyz_out+1), n_active_pts_odd
  INTEGER , INTENT(INOUT):: active_pts_even(max_nxyz_out+1), n_active_pts_even
  INTEGER , INTENT(INOUT):: delete_pts(max_nxyz_out+1), n_delete_pts
  INTEGER , INTENT(INOUT):: j_above(max_nxyz_out+1), n_j_above
  REAL(pr), INTENT(INOUT):: line_u(mn_var:mx_var,0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_flags(0:max_nxyz_out) 
  INTEGER , INTENT(INOUT):: line_coords(0:max_nxyz_out,dim)  ! coordinates of returned points in terms of j_mx
  INTEGER , INTENT(OUT)  :: odim(1:dim-1) ! the face coordinates of the dimensions other then idim
  INTEGER , INTENT(IN)   :: get_del ! NO_DELETE     - get no pts marked DELETE
  ! GET_DEL_PTS   - put DELETE points in line but not in odd/even pts list (for inverse transform after adapt_grid)
  ! GET_DEL_INLST - put DELETE points in line AND in odd/even pts list (for db_update_grid )
  INTEGER , INTENT(IN)   :: get_j_above  !NO_GET_J_ABOVE=0, GET_ABOVE_PTS=1
  INTEGER , INTENT(IN)   :: get_odd_even ! LINE_ONE=0, LINE_EVEN_ODD=1
  INTEGER , INTENT(IN)   :: get_ghost    ! GET_GHOST_PTS = 0, NO_GHOST_PTS=1
  LOGICAL                :: get_active_line ! return true as long as there is another line to return
  INTEGER :: get_j_above_loc
  TYPE (grid_pt_ptr) , INTENT(INOUT)  :: line_ptrs(0:max_nxyz_out)
  INTEGER :: ix,iy,iz
  INTEGER :: ixyz_db(1:3), ii, i, lvl
  INTEGER ::  ext_indx ! index into this line used external to the db routines
  
  LOGICAL :: get_one_start ,first_pt
  TYPE (grid_pt_ptr) :: curr_node_ptr  !pointer to current node in db 



  n_active_pts_odd  = 0
  n_active_pts_even = 0
  n_j_above         = 0
  n_delete_pts      = 0

  ! check we dont get a level above j_lev_out
  get_j_above_loc = get_j_above
  IF(j+get_j_above > j_lev_out ) THEN
     get_j_above_loc = 0
  END IF



  
  
  !
  ! Return u and flags into  line_u and line_flags. 
  ! ALso return integer array that lists points passed back (and # of points passed back)
  !( then I can use the exisiting logic to build the index arrays I pass back..
  

  !
  !
  ! look at points on level j+get_j_above_loc and below (1D)
  !
  get_one_start = .TRUE. !reset start to get first point on line
  lines_indx_current = lines_indx_current + 1
  IF( lines_indx_current > numlines_indx_backend ) THEN ! check we have more lines to do
     get_active_line = .FALSE. ; RETURN
  END IF


!  PRINT *,'get_active_line face coord', lines_indx_backend(lines_indx_current)%ptr%face_coord
!  PRINT *,'j , face lvl ', j+get_j_above_loc , lvl_db(lines_indx_backend(lines_indx_current)%ptr%face_coord)
!PRINT *,'get_active_line lines_indx_current ',lines_indx_current
  first_pt = .TRUE.
  DO WHILE ( get_1_backend (lines_indx_backend(lines_indx_current), idim, j+get_j_above_loc, curr_node_ptr, get_one_start)  )
     
     
     ixyz_db = curr_node_ptr%ptr%reg_grid_index ! index relative to j_mx_db
     
     !
	 ! Set the face coordinates of the dimensions other then idim
	 !
	 IF( first_pt ) THEN !do once for line
		ii = 1
		DO i = 1,dim
			IF( i /= idim) THEN
				odim(ii) = ixyz_db(i)
				ii = ii+1
			END IF
		END DO
     END IF
	 first_pt = .FALSE.

     lvl = lvl_db( curr_node_ptr%ptr%reg_grid_index(idim)) 
     
     IF( ( IBITS(curr_node_ptr%ptr%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
        (get_del > 0 .AND. BTEST(curr_node_ptr%ptr%flags, DELETE ) ) .OR. &
        (get_ghost == GET_GHOST_PTS .AND. BTEST(curr_node_ptr%ptr%flags, GHOST )) ) &
        !          .AND. lvl <= j+get_j_above_loc &
        ) THEN
        
!PRINT *,'NEW ixyz_db ',   ixyz_db        
        !
        ! Get data for this line to pass back
        ! Data is passed back in a line nxyz(idim) long based on the
        ! current max level j   / (2**(j_mx-j_lev_out))
        ext_indx = ixyz_db(idim)/ (2**(j_mx_db-j_lev_out))
        line_coords(ext_indx,:) = ixyz_db
        
        line_u( mn_var:mx_var, ext_indx ) = curr_node_ptr%ptr%u(mn_var:mx_var)!  u_in(mn_var:mx_var,  db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u_indx ) 
        
        !
        ! Add this point to the appropriat index array
        !
        IF( get_del == GET_DEL_PTS .AND. BTEST(curr_node_ptr%ptr%flags, DELETE ) ) THEN
           !
           ! We add this point to the delete list so it can be cleared in put_active_line()
           !
           n_delete_pts = n_delete_pts +1
           delete_pts(n_delete_pts) = ext_indx
           
        END IF
        
        IF( IBITS(curr_node_ptr%ptr%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
           (get_del == GET_DEL_INLST .AND. BTEST(curr_node_ptr%ptr%flags, DELETE ) ) .OR. &
           (get_ghost == GET_GHOST_PTS .AND. BTEST(curr_node_ptr%ptr%flags, GHOST )) &
           ) THEN
           
           ! use seperate even/ odd points lists
           
           IF( get_odd_even == LINE_EVEN_ODD ) THEN
              IF(  lvl   == j+1 ) THEN
                 n_j_above = n_j_above +1
                 j_above(n_j_above) =  ext_indx
              ELSE IF(  lvl == j ) THEN
                 n_active_pts_odd = n_active_pts_odd +1
                 active_pts_odd(n_active_pts_odd) = ext_indx
              ELSE IF(lvl < j  ) THEN
                 n_active_pts_even = n_active_pts_even +1
                 active_pts_even(n_active_pts_even) = ext_indx
              END IF
           ELSE ! use one line
 
! debug only...             
              IF( n_active_pts_even +1 > max_nxyz_out+1)THEN
                 PRINT *,'ERROR n_active_pts_even +1 > max_nxyz_out+1.. exiting..'
                 stop
              END IF
! end debug only...
              
              ! put all points in the active_pts_even list
			  IF( lvl <= j ) THEN
                 n_active_pts_even = n_active_pts_even +1
                 active_pts_even(n_active_pts_even) = ext_indx
			  ELSE ! must be on level above
                 n_j_above = n_j_above +1
                 j_above(n_j_above) =  ext_indx
			  END IF

           END IF
        END IF
        
        !
        ! Note should the pointer only be saves if this line is in a list (in if block above)
        !
        !
        ! Save pointer to find this point when doing the corresponding 
        ! put_active_line()
        !
        line_ptrs(ext_indx)%ptr => curr_node_ptr%ptr
 IF(.NOT. ASSOCIATED(curr_node_ptr%ptr) ) THEN
 PRINT *,'ERROR .NOT. ASSOCIATED(curr_node_ptr%ptr)'
 stop
 END IF 
 !PRINT *,' curr_node_ptr%ptr%deriv_lev ', curr_node_ptr%ptr%deriv_lev
     
        line_flags(ext_indx) = curr_node_ptr%ptr%flags
        
 !LOOK AT THIS CHECK!!!       !IF( .NOT. BTEST( line_flags(ext_indx), ACTIVE )  ) THEN
        !   PRINT *,'ERROR get_active_line() non-active point found'
        !END IF
        ! PRINT *,'new ext_indx line_flags(ext_indx)',ext_indx,line_flags(ext_indx)
        
     END IF
  END DO
  


  !PRINT *,'LEaving get_active_line ', n_active_pts_odd, n_active_pts_even
  !PRINT *,''

! sort active arrays for debugging only
!DEBUG! CALL sort_pick(active_pts_odd, n_active_pts_odd)
!DEBUG! CALL sort_pick(active_pts_even, n_active_pts_even)
!DEBUG! PRINT *,'Leaving get_active_line Sort_pick for debugging (REMOVE FOR FINAL RUNS) '
!PRINT *,'odd  ', active_pts_odd(1:n_active_pts_odd)
!PRINT *,'even ', active_pts_even(1:n_active_pts_even)
!PRINT *,'---------------------------'
!PRINT *,''
  get_active_line = .TRUE.
  RETURN


END FUNCTION get_active_line

!
! Get the active points on a given line for a given level transform
!
! j - get pts on line associeted with level "j" and below (1D level)
! j_lev_out - current max level in solver (j_lev) which is different then the
!             max level internal to the db. 
! We get delete points in the main lists
! 
! 
! get_odd_even !  LINE_ONE=0, LINE_EVEN_ODD=1
!
! current ln pointer lines_indx_current reset in call to get_active_lines_indx()
!
FUNCTION get_active_line_flags( idim, j, j_lev_out, dbscale, max_nxyz_out,   mn_var,mx_var, &
     line_u, line_flags, line_ptrs, line_coords, odim,  &
     active_pts_odd, n_active_pts_odd, &
     active_pts_even, n_active_pts_even, &
     j_above, n_j_above, delete_pts, n_delete_pts, get_del , get_j_above, get_odd_even, get_ghost) 
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  max_nxyz_out
  INTEGER , INTENT(IN)   :: idim,mn_var,mx_var, j,j_lev_out, dbscale
  INTEGER , INTENT(INOUT):: active_pts_odd(max_nxyz_out+1), n_active_pts_odd
  INTEGER , INTENT(INOUT):: active_pts_even(max_nxyz_out+1), n_active_pts_even
  INTEGER , INTENT(INOUT):: delete_pts(max_nxyz_out+1), n_delete_pts
  INTEGER , INTENT(INOUT):: j_above(max_nxyz_out+1), n_j_above
  REAL(pr), INTENT(INOUT):: line_u(mn_var:mx_var,0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_flags(0:max_nxyz_out) 
  INTEGER , INTENT(INOUT):: line_coords(0:max_nxyz_out,dim)  ! coordinates of returned points in terms of j_mx
  INTEGER , INTENT(INOUT):: odim(1:dim-1) ! the face coordinates of the dimensions other then idim
  INTEGER , INTENT(IN)   :: get_del ! NO_DELETE     - get no pts marked DELETE
  ! GET_DEL_PTS   - put DELETE points in line but not in odd/even pts list (for inverse transform after adapt_grid)
  ! GET_DEL_INLST - put DELETE points in line AND in odd/even pts list (for db_update_grid )
  INTEGER , INTENT(IN)   :: get_j_above  !NO_GET_J_ABOVE=0, GET_ABOVE_PTS=1
  INTEGER , INTENT(IN)   :: get_odd_even ! LINE_ONE=0, LINE_EVEN_ODD=1
  INTEGER , INTENT(IN)   :: get_ghost    ! GET_GHOST_PTS = 0, NO_GHOST_PTS=1
  LOGICAL                :: get_active_line_flags ! return true as long as there is another line to return
  INTEGER :: get_j_above_loc
  TYPE (grid_pt_ptr) , INTENT(INOUT)  :: line_ptrs(0:max_nxyz_out)
  INTEGER :: ix,iy,iz
  INTEGER :: ixyz_db(1:3), ii, i, lvl
  INTEGER ::  ext_indx ! index into this line used external to the db routines
  INTEGER :: curr_node_flags

  LOGICAL :: get_one_start ,first_pt
  TYPE (grid_pt_ptr) :: curr_node_ptr  !pointer to current node in db 

  n_active_pts_odd  = 0
  n_active_pts_even = 0
  n_j_above         = 0
  n_delete_pts      = 0


  !
  ! Return  flags into   line_flags. 
  ! ALso return integer array that lists points passed back (and # of points passed back)
  !( then I can use the exisiting logic to build the index arrays I pass back..
  

  !
  !
  ! look at points on level j+get_j_above_loc and below (1D)
  !
  get_one_start = .TRUE. !reset start to get first point on line
  lines_indx_current = lines_indx_current + 1
  IF( lines_indx_current > numlines_indx_backend ) THEN ! check we have more lines to do
     get_active_line_flags = .FALSE. ; RETURN
  END IF


  DO WHILE ( get_1_backend (lines_indx_backend(lines_indx_current), idim, j, curr_node_ptr, get_one_start)  )
     
     
     ixyz_db         = curr_node_ptr%ptr%reg_grid_index ! index relative to j_mx_db
     curr_node_flags = curr_node_ptr%ptr%flags

     lvl = lvl_db( ixyz_db(idim)) 
     
     IF( ( IBITS(curr_node_flags ,ACTIVE,dim+1 ) /= 0  .OR. &
        (get_del > 0 .AND. BTEST(curr_node_flags, DELETE ) ) .OR. &
        (get_ghost == GET_GHOST_PTS .AND. BTEST(curr_node_flags, GHOST )) ) &
        ) THEN
        !
        ! Get data for this line to pass back
        ! Data is passed back in a line nxyz(idim) long based on the
        ! current max level j   / (2**(j_mx-j_lev_out))
        ext_indx = ixyz_db(idim)/ dbscale
        line_coords(ext_indx,:) = ixyz_db
        
 	    IF(  lvl == j ) THEN
          n_active_pts_odd = n_active_pts_odd +1
          active_pts_odd(n_active_pts_odd) = ext_indx
        ELSE !IF(lvl < j  ) THEN
          n_active_pts_even = n_active_pts_even +1
          active_pts_even(n_active_pts_even) = ext_indx
        END IF
        
        !
        ! Save pointer to find this point when doing the corresponding 
        ! put_active_line()
        !
        line_ptrs(ext_indx)%ptr => curr_node_ptr%ptr     
        line_flags(ext_indx)    =  curr_node_flags
        
        
     END IF
  END DO
  
  get_active_line_flags = .TRUE.
  RETURN


END FUNCTION get_active_line_flags

! debugging routine to sort active lists
SUBROUTINE sort_pick(arr,n)
  IMPLICIT NONE
  INTEGER , INTENT(IN) :: n
  INTEGER , DIMENSION(1:n), INTENT(INOUT) :: arr
  !Sorts an array arr into ascending numerical order, by straight insertion. arr is replaced
  !on output by its sorted rearrangement.
  INTEGER :: i,j
  INTEGER :: a
  
  return

  do j=2,n !Pick out each element in turn.
	a=arr(j)
	do i=j-1,1,-1 !Look for the place to insert it.
		if (arr(i) <= a) exit
		arr(i+1)=arr(i)
	end do
	arr(i+1)=a !Insert it.
  end do

END SUBROUTINE sort_pick
!
! Get the active points on a given line 
! with 1D lvl in idim direction <= j
!
! j_mx - get pts on line associeted with level "j_mx" and below (1D level) .AND.
! j_mn - get points associated with level j_mn and above (1D level)
! j_lev_out - current max level in solver (j_lev) which is different then the
!             max level internal to the db. 

!NOTE so far j_mn arg is not used. 

FUNCTION get_active_line_all_lvl_le_j( idim, j_mn, j_mx, j_lev_out, max_nxyz_out,   mn_var,mx_var, &
     line_u, line_flags,  line_deriv_lev, line_flat_indx ,line_ptrs, line_coords, &
     active_pts, n_active_pts, get_ghost) 
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  max_nxyz_out
  INTEGER , INTENT(IN)   :: idim,mn_var,mx_var, j_mx,j_lev_out,j_mn
  INTEGER , INTENT(INOUT):: active_pts(max_nxyz_out+1), n_active_pts
  REAL(pr), INTENT(INOUT):: line_u(mn_var:mx_var,0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_flags(0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_deriv_lev(0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_flat_indx(0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_coords(0:max_nxyz_out,dim)  ! coordinates of returned points in terms of j_mx
  INTEGER , INTENT(IN)   :: get_ghost    ! GET_GHOST_PTS = 0, NO_GHOST_PTS=1
  LOGICAL                :: get_active_line_all_lvl_le_j ! return true as long as there is another line to return
  LOGICAL :: get_one_start 

  TYPE (grid_pt_ptr) , INTENT(INOUT)  :: line_ptrs(0:max_nxyz_out)
  TYPE (grid_pt_ptr) :: curr_node_ptr  !pointer to current node in db 

  INTEGER :: ix,iy,iz
  INTEGER :: ixyz_db(1:3), ii, i, lvl
  INTEGER ::  ext_indx! index into this line used external to the db routines



!Shouldn't need to do this, But we do for now because we pull deleted points
! into line arrays for inv transform and these are not cleared in put_active_line()
! because they are not in any of the lists (active_odd/even, new_pts, above pts...
! I guess I need another list deleted pts, just to be able to clear them in
! put_active_line()...
!
line_u = 0.0_pr  ! DELETE THIS  

line_flags = 0
n_active_pts=0

!new
  !
  ! look at points on level j+get_j_above_loc and below (1D)
  !
  get_one_start = .TRUE. !reset start to get first point on line
  lines_indx_current = lines_indx_current + 1
  IF( lines_indx_current > numlines_indx_backend ) THEN ! check we have more lines to do
      get_active_line_all_lvl_le_j = .FALSE. ; RETURN
  END IF
!  PRINT *,'get_active_line_all_lvl_le_j face coord', lines_indx_backend(lines_indx_current)%ptr%face_coord
!  PRINT *,'j , face lvl ', j_mx , lvl_db(lines_indx_backend(lines_indx_current)%ptr%face_coord)

  DO WHILE ( get_1_backend (lines_indx_backend(lines_indx_current), idim, j_mx, curr_node_ptr, get_one_start)  )
		 ixyz_db = curr_node_ptr%ptr%reg_grid_index ! index relative to j_mx_db


		 lvl = lvl_db(curr_node_ptr%ptr%reg_grid_index(idim)) 
		 IF(  (IBITS(curr_node_ptr%ptr%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
			   (get_ghost == GET_GHOST_PTS .AND. BTEST(curr_node_ptr%ptr%flags, GHOST )) )  &
			  .AND. lvl >= j_mn .AND. lvl <= j_mx ) THEN
			!
			! Get data for this line to pass back
			! Data is passed back in a line nxyz(idim) long based on the
			! current max level j   / (2**(j_mx-j_lev_out))
			ext_indx = ixyz_db(idim)/ (2**(j_mx_db-j_lev_out))
            line_coords(ext_indx,:) = ixyz_db
 
			IF( ext_indx > max_nxyz_out ) THEN
				PRINT *,'ERROR ext_indx > max_nxyz_out'
				stop
			END IF 
			line_u( mn_var:mx_var, ext_indx ) = curr_node_ptr%ptr%u(mn_var:mx_var)!  u_in(mn_var:mx_var,  db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u_indx ) 



			!
			! add to list of active points being returned
			n_active_pts = n_active_pts +1
			active_pts(n_active_pts) = ext_indx


			!
			! Save pointer to find this point when doing the corresponding 
			! put_active_line()
			!
			line_ptrs(ext_indx)%ptr => curr_node_ptr%ptr

			line_flags(ext_indx) = curr_node_ptr%ptr%flags
			line_deriv_lev( ext_indx ) = curr_node_ptr%ptr%deriv_lev
			line_flat_indx( ext_indx ) = curr_node_ptr%ptr%indx
			
		 END IF

  END DO 






! sort active arrays for debugging only

CALL sort_pick(active_pts, n_active_pts)
!PRINT *,'Leaving get_active_line_all_lvl_le_j '
!PRINT *,'even ', active_pts(1:n_active_pts)
!PRINT *,'---------------------------'
!PRINT *,''
!PRINT *, ''
  get_active_line_all_lvl_le_j = .TRUE.
  RETURN
END FUNCTION get_active_line_all_lvl_le_j

!
! Get the active points on a given line 
! with 1D lvl in idim direction <= j
!
! j - get pts on line associeted with level "j" and below (1D level)
! j_mn -get points associated with level j_mn and above (3D level)
! j_lev_out - current max level in solver (j_lev) which is different then the
!             max level internal to the db. 
FUNCTION get_active_line_flags_deriv_lev( idim, j, j_mn, j_lev_out, max_nxyz_out,    &
      line_flags, line_deriv_lev, line_ptrs, line_coords, &
     active_pts, n_active_pts,get_del , get_ghost) 
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  max_nxyz_out
  INTEGER , INTENT(IN)   :: idim, j,j_lev_out,j_mn
  INTEGER , INTENT(INOUT):: active_pts(max_nxyz_out+1), n_active_pts
 
  INTEGER , INTENT(INOUT):: line_flags(0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_deriv_lev(0:max_nxyz_out)
  INTEGER , INTENT(INOUT):: line_coords(0:max_nxyz_out,dim)  ! coordinates of returned points in terms of j_mx
  INTEGER , INTENT(IN)   :: get_ghost    ! GET_GHOST_PTS = 0, NO_GHOST_PTS=1
  INTEGER , INTENT(IN)   :: get_del ! 0- get no pts marked DELETE
                                    ! 1- put DELETE points in line but not in odd/even pts list (for inverse transform after adapt_grid)
                                    ! 2- put DELETE points in line AND in  pts list 
  LOGICAL                :: get_active_line_flags_deriv_lev ! return true as long as there is another line to return
  LOGICAL :: get_one_start 

  TYPE (grid_pt_ptr) , INTENT(INOUT)  :: line_ptrs(0:max_nxyz_out)
  TYPE (grid_pt_ptr) :: curr_node_ptr  !pointer to current node in db 

  INTEGER :: ix,iy,iz
  INTEGER :: ixyz_db(1:3), ii, i, lvl
  INTEGER ::  ext_indx! index into this line used external to the db routines



!Shouldn't need to do this, But we do for now because we pull deleted points
! into line arrays for inv transform and these are not cleared in put_active_line()
! because they are not in any of the lists (actove_odd/even, new_pts, above pts...
! I guess I need another list deleted pts, just to be able to clear them in
! put_active_line()...
!

line_flags = 0  !DELETE THIS 
n_active_pts=0

!new
  !
  ! look at points on level j+get_j_above_loc and below (1D)
  !
  get_one_start = .TRUE. !reset start to get first point on line
  lines_indx_current = lines_indx_current + 1
  IF( lines_indx_current > numlines_indx_backend ) THEN ! check we have more lines to do
      get_active_line_flags_deriv_leV = .FALSE. ; RETURN
  END IF

!  PRINT *,'get_active_line_flags_deriv_lev face coord', lines_indx_backend(lines_indx_current)%ptr%face_coord
!  PRINT *,'j , face lvl ', j , lvl_db(lines_indx_backend(lines_indx_current)%ptr%face_coord)

  DO WHILE ( get_1_backend (lines_indx_backend(lines_indx_current), idim, j, curr_node_ptr, get_one_start)  )
     
	 ixyz_db = curr_node_ptr%ptr%reg_grid_index ! index relative to j_mx_db


     lvl = lvl_db(curr_node_ptr%ptr%reg_grid_index(idim)) 
     IF(  (IBITS(curr_node_ptr%ptr%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
           (get_del > 0 .AND. BTEST(curr_node_ptr%ptr%flags, DELETE ) ) .OR. &
		   (get_ghost == GET_GHOST_PTS .AND. BTEST(curr_node_ptr%ptr%flags, GHOST )) )  &
!not used		   .AND. db_find_lvl_3d(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%reg_grid_index ) > j_mn &
          .AND. lvl <= j ) THEN

        !
        ! Get data for this line to pass back
        ! Data is passed back in a line nxyz(idim) long based on the
        ! current max level j   / (2**(j_mx-j_lev_out))
        ext_indx = ixyz_db(idim)/ (2**(j_mx_db-j_lev_out))
		line_coords(ext_indx,:) = ixyz_db

		IF( ext_indx > max_nxyz_out ) THEN
			PRINT *,'ERROR ext_indx > max_nxyz_out'
			stop
		END IF 


		!return the active points in the line and include the delete points in pts list
		! if called for
        IF( IBITS(curr_node_ptr%ptr%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
             (get_del == 2 .AND. BTEST(curr_node_ptr%ptr%flags, DELETE ) ) .OR. &
		   (get_ghost == GET_GHOST_PTS .AND. BTEST(curr_node_ptr%ptr%flags, GHOST )) )THEN

			!
			! add to list of active points being returned
			n_active_pts = n_active_pts +1
			active_pts(n_active_pts) = ext_indx

	    END IF

		!
		! Save pointer to find this point when doing the corresponding 
		! put_active_line()
		!
		line_ptrs(ext_indx)%ptr => curr_node_ptr%ptr

		!get values
		line_flags(ext_indx) = curr_node_ptr%ptr%flags
		line_deriv_lev( ext_indx ) = curr_node_ptr%ptr%deriv_lev

    END IF
 END DO

! sort active arrays for debugging only

CALL sort_pick(active_pts, n_active_pts)
!PRINT *,'Leaving get_active_line_flags_deriv_lev '
!PRINT *,'even ', active_pts(1:n_active_pts)
!PRINT *,'---------------------------'
!PRINT *,''
!PRINT *, ''
  get_active_line_flags_deriv_lev = .TRUE.
  RETURN

END FUNCTION get_active_line_flags_deriv_lev



!
! Put the active points on a given line for a given level transform
! This routine will zero out the locations in line that were used so in the
! end the line is all zeros and ready for reuse
!
!

!$$$$$$$$$$$  j not used in args..

SUBROUTINE put_active_line( idim, j, j_lev_out, max_nxyz_out,  mn_var,mx_var, &
     line_u, do_update_u , line_flags, line_ptrs,  &
     active_pts_odd, n_active_pts_odd, &
     active_pts_even, n_active_pts_even, &
     j_above, n_j_above, new_pts, n_new_pts , delete_pts, n_delete_pts, delete_flag ) 
  IMPLICIT NONE
  INTEGER , INTENT(IN)    ::  max_nxyz_out
  INTEGER , INTENT(IN)    :: idim,mn_var,mx_var, j
  INTEGER , INTENT(IN)    :: j_lev_out
  INTEGER , INTENT(IN)    :: active_pts_odd(max_nxyz_out+1), n_active_pts_odd
  INTEGER , INTENT(IN)    :: active_pts_even(max_nxyz_out+1), n_active_pts_even
  INTEGER , INTENT(IN)    :: j_above(max_nxyz_out+1), n_j_above
  INTEGER , INTENT(IN)    :: new_pts(max_nxyz_out+1), n_new_pts
  INTEGER , INTENT(IN)    :: delete_pts(max_nxyz_out+1), n_delete_pts
  INTEGER , INTENT(IN)    :: delete_flag ! DELETE_FROM_DB, or DELETE_ZERO_ONLY, DELETE_UPDATE (used to undelete points)
  REAL(pr), INTENT(INOUT) :: line_u(mn_var:mx_var,0:max_nxyz_out)
  INTEGER , INTENT(INOUT) :: line_flags(0:max_nxyz_out)
!  INTEGER , INTENT(IN)    :: line_coords(0:max_nxyz_out,dim)  ! coordinates of returned points in terms of j_mx
  INTEGER , INTENT(IN)    :: do_update_u

  TYPE (grid_pt_ptr) , INTENT(INOUT)  :: line_ptrs(0:max_nxyz_out)
  INTEGER :: ix,iy,iz
  INTEGER :: ixyz_db(1:3), ii, i, lvl
  INTEGER ::  dbscale ! scale for indices between db and external index

  integer tmp !test

  !
  ! Update active odd points from list
  !
  DO ii=1,n_active_pts_odd



     ! put result back into u
	 IF( do_update_u == UPDATE_U ) THEN
		line_ptrs(active_pts_odd(ii) )%ptr%u(mn_var:mx_var)  = &
          line_u(mn_var:mx_var, active_pts_odd(ii))
     END IF
     line_u(mn_var:mx_var, active_pts_odd(ii)) = 0.0_pr


     ! Update flags
     line_ptrs(active_pts_odd(ii) )%ptr%flags  = &
          line_flags( active_pts_odd(ii) )

     line_flags( active_pts_odd(ii) ) = 0 !zero out (all false) flags

  END DO

  !
  ! Update active even points from list
  !
  DO ii=1,n_active_pts_even

     ! put result back into u
 	 IF( do_update_u == UPDATE_U ) THEN
		line_ptrs(active_pts_even(ii) )%ptr%u(mn_var:mx_var)  = &
          line_u(mn_var:mx_var, active_pts_even(ii))
	END IF
     line_u(mn_var:mx_var, active_pts_even(ii)) = 0.0_pr
     ! Update flags
     line_ptrs(active_pts_even(ii) )%ptr%flags  = &
          line_flags( active_pts_even(ii) )
     line_flags( active_pts_even(ii) ) = 0 !zero out (all false) flags
  END DO

  !
  ! Update active j_above points from list
  !
  DO ii=1,n_j_above


     ! put result back into u
	 IF( do_update_u == UPDATE_U ) THEN
		line_ptrs(j_above(ii) )%ptr%u(mn_var:mx_var)  = &
          line_u(mn_var:mx_var, j_above(ii))
	 END IF
     line_u(mn_var:mx_var, j_above(ii)) = 0.0_pr

     ! Update flags
     line_ptrs(j_above(ii) )%ptr%flags  = &
          line_flags( j_above(ii) )
     line_flags( j_above(ii) ) = 0 !zero out (all false) flags

  END DO

  !
  ! Add any new points on the line
  ! 
  !
  dbscale = (2**(j_mx_db-j_lev_out)) 
  !ixyz_db =  line_indx
  DO ii=1,n_new_pts


     ! index in the direction of idim
     ! new_pts is external (local) indexing so we multiply by dbscale
	 ixyz_db = lines_indx_backend(lines_indx_current)%ptr%face_coord !lines_indx(ln,:)
     ixyz_db(idim) = new_pts(ii) * dbscale


     !
	 ! Add the node to the DB
	 !
	 !  SUBROUTINE add_node_lines_db_backend (3Dlevel, coord, 
     !  flags, deriv_lev, truncated_deriv_lev, indx)
	 CALL add_node_lines_db_backend ( &
		lvl_db(ixyz_db(1:dim)), &
		ixyz_db, &
        line_flags(  new_pts(ii) ),  &
		0, &
		0, &
		0)




! THIS count is temporary, it is really done in update_grid
!     IF( .NOT. BTEST(line_flags(ii), GHOST ) ) THEN
!		db_nwlt = db_nwlt + 1 ! update internal count
!	 END IF

     ! In real DB version we will have to update links from other faces
     ! after adding the point on the current line.


     line_flags( new_pts(ii) ) = 0 !zero out (all false) flags

     line_u(mn_var:mx_var, new_pts(ii)) = 0.0_pr

  END DO

  !
  ! delete old points on the line
  ! 
  !
  DO ii=1,n_delete_pts


	! index in the direction of idim
	! delete_pts is external (local) indexing so we multiply by dbscale
	ixyz_db = lines_indx_backend(lines_indx_current)%ptr%face_coord !lines_indx(ln,:)
	ixyz_db(idim) = delete_pts(ii) * dbscale


		!
		! Keep track of # boundary pts
		! Not sure we need to do this here.
		!
		!IF( ( delete_pts(ii) == 0 .OR. &
		!	delete_pts(ii)* dbscale == dbmax(idim) ) .AND. prd(idim) /= 1) THEN 
		!	db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags = &
		!		IBSET( db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, BND )
		!	db_n_bnd_total = db_n_bnd_total -1 ! keep track of number of active boundary points
		!END IF

	 
	 !IF( delete_flag == DELETE_FROM_DB ) THEN

		!
		! In rel db (V2) the deletion of points is done in   CALL delete_some_backend( IBSET( 0 , DELETE ) )
		! called from update_db()
		!

     !ELSE 
	 IF( delete_flag == DELETE_UPDATE ) THEN ! update flags

		!db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags = line_flags(  delete_pts(ii) )
		line_ptrs(delete_pts(ii) )%ptr%flags = line_flags(  delete_pts(ii) )
	 END IF

     !
     ! for all cases we clear line_flags and line_u for this point.
	 !
     line_flags( delete_pts(ii) ) = 0 !zero out (all false) flags

     line_u(mn_var:mx_var, delete_pts(ii)) = 0.0_pr

  END DO


!if( SUM(line_flags) /= 0 ) THEN
! print *,''
!END IF
END SUBROUTINE put_active_line

!
! Put the active points on a given line for a given level transform
! This routine will zero out the locations in line that were used so in the
! end the line is all zeros and ready for reuse
!
!
SUBROUTINE put_active_line_deriv_lev(  max_nxyz_out, line_deriv_lev, line_ptrs, &
     active_pts, n_active_pts) 
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  max_nxyz_out
  INTEGER , INTENT(INOUT):: active_pts(max_nxyz_out+1), n_active_pts
  INTEGER , INTENT(INOUT):: line_deriv_lev(0:max_nxyz_out)
  TYPE (grid_pt_ptr) , INTENT(INOUT)  :: line_ptrs(0:max_nxyz_out)
  INTEGER :: ii



  DO ii=1,n_active_pts

     ! Update deriv_lev
     line_ptrs(active_pts(ii) )%ptr%deriv_lev  = &
          line_deriv_lev( active_pts(ii) )

     line_deriv_lev( active_pts(ii) ) = 0 !zero out (all false) flags

  END DO



END SUBROUTINE put_active_line_deriv_lev



SUBROUTINE db_update_grid(j_out,j_mn, max_nxyz_out)
  USE precision
  IMPLICIT NONE
  INTEGER, INTENT (IN) ::  j_mn

  INTEGER, INTENT (IN) :: j_out
  INTEGER, INTENT (IN) :: max_nxyz_out
  INTEGER :: i, ie, ii
  INTEGER :: ixyz_db(3),ixyz_loc(3)
  INTEGER :: idim, j_tmp, db_scale
  integer:: ix,iy,iz !test
  ! arguments for db routines (have to allocate these....
  INTEGER :: n_active_pts_odd,n_active_pts_even, n_new_pts, n_j_above, n_delete_pts
  INTEGER :: indx_line !index into current line being processed
  INTEGER :: j_lev_new ! j_lev returned after  deleting nodes..

  !SHOULD BE ON STACK!!!
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: active_pts_odd
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: active_pts_even
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: j_above
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: new_pts
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: delete_pts
  REAL(pr),ALLOCATABLE ,DIMENSION(:,:) :: line_u
  INTEGER ,ALLOCATABLE ,DIMENSION(:,:) :: line_coords
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: line_flags
  TYPE (grid_pt_ptr) ,ALLOCATABLE  ,DIMENSION(:)  :: line_ptrs
  INTEGER :: odim(1:dim-1) ! the face coordinates of the dimensions other then idim 


  db_scale = (2**(j_mx_db-j_out))


  PRINT *,'Entering db_update_grid(), db_nwlt,j_out,max_nxyz_out,j_mn = ', db_nwlt,j_out,max_nxyz_out,j_mn
  !CALL info_check_backend (db_nwlt, db_ghost, IBSET(0,GHOST), j_out)
  !PRINT *,'info_check db_nwlt, db_ghost', db_nwlt, db_ghost
  !CALL info_check_backend (db_nwlt, db_ghost, IBSET(0,DELETE), j_out)
  !PRINT *,'info_check total, delete', db_nwlt, db_ghost

  db_nwlt = 0 
  db_ghost = 0

  ! allocate the arrays used in db access routines
  ALLOCATE( active_pts_odd(max_nxyz_out+1)  )
  ALLOCATE( active_pts_even(max_nxyz_out+1) )
  ALLOCATE( j_above(max_nxyz_out+1) )
  ALLOCATE( new_pts(max_nxyz_out+1)       )
  ALLOCATE( delete_pts(max_nxyz_out+1)    )
  ALLOCATE( line_u(1:n_var,0:max_nxyz_out))
  ALLOCATE( line_flags(0:max_nxyz_out)    )
  ALLOCATE( line_coords(0:max_nxyz_out,dim)   )
  ALLOCATE( line_ptrs(0:max_nxyz_out)     )

  line_u = 0.0_pr ! make sure the line array is zeroed out
  line_flags = 0  ! make sure the line flags array is zeroed out

  n_new_pts = 0 ! we add no new points so we can do this once outside of get_active_line loop
  n_delete_pts = 0 

  !
  ! find deleted wlts (may be able to do in one loop below??
  !
  !  j = j_out-1 ! we want to get all points in this loop, so we get 
            ! points for level j_out (current maximum level)
  idim = 1  ! only look from first dimension here.
  j_tmp = 0  !
  CALL get_active_lines_indx( idim, j_out) !4/18/05 DG changed from j_out+1 to j_out

  !DO ln = 1, nlines

	!
	!  get all active pts on this line
	!  
	!ln = 1 !TEST only
  DO WHILE ( get_active_line( idim, j_out, j_out ,max_nxyz_out,  1, n_var, &
		line_u, line_flags, line_ptrs, line_coords, odim, &
		active_pts_odd, n_active_pts_odd, &
		active_pts_even, n_active_pts_even,&
		j_above, n_j_above, delete_pts, n_delete_pts, GET_DEL_INLST ,NO_GET_J_ABOVE ,&
		LINE_ONE, GET_GHOST_PTS) )

	!ixyz_db(:)  = lines_indx(ln,:)
	!ixyz_loc(:) = ixyz_db(:) /db_scale 


	DO i=1,n_active_pts_even
        indx_line = active_pts_even(i)
		ixyz_db   = line_coords(indx_line,:)
		ixyz_loc  = ixyz_db / db_scale 

        !ixyz_loc(idim) = indx_line
        !ixyz_db(idim)  = ixyz_loc(idim) * db_scale 

        j_tmp = MAX(MAXVAL(lvl_db(ixyz_db(1:dim))),j_tmp)


        !
        ! review points,
		! if ghost clear delete flag
        ! if they are to be deleted then put them in delete list
		! else if they are to be kept then we need to clear all but the ACTIVE flag
		!
        IF( BTEST(line_flags(indx_line), GHOST )  ) THEN

			! ghost points can have delete flag true because they were deleted as active or adjacent
			! but have now become ghost. THis is necessary so these points will get
			! used in the inverse transform done between the adding ghost points and
			! this call to update_grid()
			line_flags(indx_line) = IBCLR( line_flags(indx_line) , DELETE )

			line_u(:,indx_line) = 0.0_pr ! zero out any ghost pts here so they are ready for deriviative.
			db_ghost = db_ghost+1	

	
		ELSE

			IF( BTEST(line_flags(indx_line),DELETE )  .AND. MAXVAL(lvl_db(ixyz_db(1:dim)))> j_mn ) THEN

			    !
				! Add this point to delet list so it will get deleted in put_active_line() below
				!
				n_delete_pts = n_delete_pts + 1
				delete_pts(n_delete_pts) = indx_line

				!
				IF( BTEST(line_flags(indx_line), BND)  ) THEN
					db_n_bnd_total = db_n_bnd_total - 1 ! keep track of number of active boundary points
				END IF



			ELSE

				! keep this point
				! count all none ghost pts
!WRITE(6,'( 3( I3.3 , 1X ) ,"GridPt Flags:", I3.3 )' ) ixyz_db,line_flags(indx_line) 
				IF( .NOT. BTEST(line_flags(indx_line), GHOST ) ) db_nwlt =db_nwlt +1

				!NOTE we can clear all flags except active here is we do not use the bnd flag, but
				! check about ghost pts first.

				line_flags(indx_line) = IBSET( line_flags(indx_line) , ACTIVE )

				!clear the adjacent flags
				line_flags(indx_line) = &
                         IBCLR( line_flags(indx_line) , ADJACENT_X )
				line_flags(indx_line) = &
                         IBCLR( line_flags(indx_line) , ADJACENT_Y )
				IF( dim == 3 ) line_flags(indx_line) = &
                         IBCLR( line_flags(indx_line) , ADJACENT_Z )
				line_flags(indx_line) = &
                         IBCLR( line_flags(indx_line) , DELETE )
				line_flags(indx_line) = &
                         IBCLR( line_flags(indx_line) , SIG_FLAG )
			END IF
		END IF
	END DO


	!
	! put line back and update points that have been deleted
	!
	CALL put_active_line( idim, j_out, j_out, max_nxyz_out, 1,n_var, &
		line_u, UPDATE_U, line_flags, line_ptrs, &
		active_pts_odd, n_active_pts_odd, &
		active_pts_even, n_active_pts_even, &
		j_above, n_j_above, new_pts, n_new_pts, delete_pts, n_delete_pts, DELETE_FROM_DB )

	!ln = ln +1 !TEST only

  END DO !DO ln = 1,nlines

  ! deallocate the arrays used in db access routines
  DEALLOCATE( active_pts_odd )
  DEALLOCATE( active_pts_even)
  DEALLOCATE( j_above        )
  DEALLOCATE( new_pts        )
  DEALLOCATE( delete_pts     )
  DEALLOCATE( line_u         )
  DEALLOCATE( line_flags     )
  DEALLOCATE( line_coords    )
  DEALLOCATE( line_ptrs      )


  !
  ! traverse db and delete all points with delete flag still set.
  !
!NOTE NEED TO FOLD WHAT IS DONE IN SWEEP ABOVE INTO delete_some_backend() dg
  CALL delete_some_backend( IBSET( 0 , DELETE ) , j_lev_new)

  !check
  IF( j_lev_new /= j_out ) THEN
    Print *,' in db_update_grid, j_lev_new /= j_out , Exiting...'
	STOP
  END IF


  PRINT *,'Leaving db_update_grid(), db_nwlt            = ', db_nwlt
  PRINT *,'Leaving db_update_grid(), db_ghost           = ', db_ghost
  PRINT *,'Leaving db_update_grid(), db_ghost + db_nwlt = ', db_ghost + db_nwlt
  PRINT *,'Leaving db_update_grid(), j_out,max_nxyz_out,j_mn = ', j_out,max_nxyz_out,j_mn

  !CALL info_check_backend (db_nwlt, db_ghost, IBSET(0,GHOST), j_out)
  !PRINT *,'info_check db_nwlt, db_ghost', db_nwlt, db_ghost

END SUBROUTINE db_update_grid



!
! This is a utility routine that is used to print the status of the db
! flags for debugging
!
FUNCTION char_flags(flags)
  IMPLICIT NONE
  CHARACTER :: char_flags(0:MAX_FLAG+1)
  INTEGER :: flags,i

  DO i=0,MAX_FLAG
     IF(BTEST( flags, i ) ) THEN
        char_flags(i) = 'T'
     ELSE
        char_flags(i) = 'F'
     END IF
  END DO
char_flags(MAX_FLAG+1) = '.'
END FUNCTION char_flags

END MODULE db_mod
