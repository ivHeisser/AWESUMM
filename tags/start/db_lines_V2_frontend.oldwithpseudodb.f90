!
! This module defines the database that contains all collocation points.
! all routines that directly access the data base are contained in this
! module
!
! Daniel Goldstein January 2004
!

MODULE db_mod
  USE  PRECISION
  USE  share_vars
  USE  sizes
  USE pde
  USE user_case_db !defines n_var_db
  USE wlt_trns_util_mod
  USE lines_database ! backend for liens db that does actual data base management
  IMPLICIT NONE


  LOGICAL, PARAMETER :: CMP_PSEUDO_DB = .FALSE. ! for debugging

  TYPE grid_pt_pseudoDB 
     INTEGER   :: reg_grid_index(1:3)!index in the regular grid of size Nx*Ny*Nz , x,y,z
     REAL(pr) :: u(1:n_var_db) ! values of function at pt 
     INTEGER :: flags ! Flags of grid point See parameters below for states
	 INTEGER :: deriv_lev ! derivative level for this collocation point
	 INTEGER :: truncated_deriv_lev ! truncated derivative level for this collocation point
	 INTEGER :: indx ! linear index from the flat array u (or du d2u)
  END TYPE grid_pt_pseudoDB
  TYPE grid_pt_pseudoDB_ptr
     TYPE (grid_pt_pseudoDB) , POINTER  :: ptr
  END TYPE grid_pt_pseudoDB_ptr
  TYPE (grid_pt_pseudoDB) , DIMENSION(:,:,:) , ALLOCATABLE , TARGET :: db 

  !
  ! This array is pointers from u indexing (1,nwlt) directly into the
  ! database. This array is created/updated in update_u_from_db
  ! and then used in update_db_from_u to return the pts to the db
  TYPE (grid_pt_ptr)   , DIMENSION(:) , ALLOCATABLE :: u_ptrs_to_db
  INTEGER  ,PRIVATE            ::  len_u_ptrs_to_db !length of current u_ptrs_to_db
  INTEGER  ,PRIVATE, PARAMETER :: u_ptrs_to_db_buf = 500 ! length to grow u_ptrs_to_db over db_nwlt when necessary

  !
  ! This array is pointers from u indexing (1,nwlt) directly into the
  ! database. This array is created/updated in update_u_from_db
  ! to keep track of bnd points int he first db sweep.
  TYPE (grid_pt_ptr)   , DIMENSION(:) , ALLOCATABLE :: u_ptrs_to_db_bnd
  INTEGER  :: len_u_ptrs_to_db_bnd !length of current u_ptrs_to_db
  INTEGER  ,PARAMETER :: u_ptrs_to_db_buf_bnd = 50 ! length to grow u_ptrs_to_db over db_nwlt when necessary


  ! flag bit position in grid_pt%flags
  INTEGER ,PARAMETER :: ACTIVE = 0    
  INTEGER ,PARAMETER :: ADJACENT_X = 1  
  INTEGER ,PARAMETER :: ADJACENT_Y = 2  
  INTEGER ,PARAMETER :: ADJACENT_Z = 3  
  INTEGER ,PARAMETER :: SIG_FLAG = 4
  INTEGER ,PARAMETER :: GHOST = 5     
  INTEGER ,PARAMETER :: BND = 6       ! boundary pt (DO WE NEED THIS?..)
    ! INSTEAD just enforce rule that in any line of active points the first two
    ! or less points are BDN points. This way the maximum search for BND points
    ! is checking two points. ANd interior starts after 2nd point
    ! or last point that is a BND point.
  INTEGER ,PARAMETER :: DELETE = 7       ! marked to be deleted 
  INTEGER ,PARAMETER :: MAX_FLAG =  8    ! maximum number fo flag bits
  

  

  ! acceleration indices for use with line by line transform
  TYPE TRNS_ACCEL
     INTEGER :: ix_l
     INTEGER :: ix_h
     INTEGER :: ix_j !ix_j is consecutive from 1 to max pts on this level j
  END TYPE TRNS_ACCEL
  TYPE (TRNS_ACCEL) , DIMENSION(:,:,:,:) , ALLOCATABLE, SAVE :: ix_lh_db! (ix_even,idim,j,type) 

  ! 
  ! Acceleration indeces for finding derivative
  !  ix_lh_diff_db( indx, first/second deriv, deriv_lev, dim, meth) 
  !  indx - index into line in idim dir
  !  first/second deriv - 1:first, 2: second
  !  deriv_lev - 1:j_lev
  !  dim - direction of transform
  !  method 
  ! nlvD_in( 1:2, :, : )  - first derivative in x-dir
  ! nlvD_in( 3:4, :, : )  - first derivative in y-dir
  ! nlvD_in( 5:6, :, : )   - second derivative in x-dir
  ! nlvD_in( 7:8, :, : )  - second derivative in y-dir
  ! nlvD_in( 9:10, :, : )  - first derivative in z-dir
  ! nlvD_in( 11:12, :, : ) - second derivative in z-dir
TYPE DERIV_ACCEL
     INTEGER :: ix_l
     INTEGER :: ix_h
END TYPE DERIV_ACCEL
TYPE (DERIV_ACCEL) , DIMENSION(:,:,:,:,:)   , ALLOCATABLE, SAVE :: ix_lh_diff_db ! 
   
  REAL (pr), DIMENSION ( :,:,:,:,: ) , ALLOCATABLE, SAVE :: wgh_updt_db
  REAL (pr), DIMENSION ( :,:,:,:,: ) , ALLOCATABLE, SAVE  :: wgh_prdct_db


!  INTEGER :: N_bnd_db(1:3)  ! number of current boundary pts, This is updated
!                         ! when a bnd pt is added. 

  INTEGER , DIMENSION(:,:), POINTER :: lines_indx  ! index of lines to do transform  !PSEUD_DB
                                                 ! on. Used in c_wlt_trns_aux_db()
  INTEGER ::  ln   ! current active line to be returned !PSEUD_DB
  INTEGER ::  nlines ! number of active lines indexed in lines_indx !PSEUD_DB


  TYPE (element_of_face_ptr) , DIMENSION(:), POINTER :: lines_indx_backend !  list of active line faces
  INTEGER ::  numlines_indx_backend ! number of active lines indexed in lines_indx_backend
  INTEGER ::  lines_indx_current    ! current active line to be returned 

  !LOGICAL ::  start_dim_sweep       !Reset start_dim_sweep so the next call to get_active_lines will get the first active line

  INTEGER , DIMENSION(:) , ALLOCATABLE, SAVE :: lvl_db !lvl(1:dim,1:MAXVAL(nxyz))
                                                   !map between location and level
  INTEGER :: db_nwlt ! number of active(+adjacent) points in data base
                     ! This is internal to db_mod and wavelet_3d_lines.
                     ! The external count nwlt
                     ! is updated in the call to update_u_from_db()
  INTEGER :: db_nwlt_new ! number of active(+adjacent) points in data base
                     ! that is updated while points are added and deleted in
                     ! db_adjacent_wlt and db_reconstr_check. It is
                     ! set to db_nwlt at the beginning of adapt_grid_lines.
                     ! This is internal to db_mod. The external count nwlt
                     ! is updated in the call to update_u_from_db()
  INTEGER :: db_ghost !number of ghost points
  INTEGER :: db_n_bnd_total ! number of active bnd points
  INTEGER ::  dbmax(1:3) ! maximum dimensions of database
  INTEGER :: j_mx_db  ! highest level represented in db
  INTEGER :: j_mn_db  ! lowest  level represented in db

  ! Flag defined here are used in MODULES db_mod and  db_backend_mod
  ! They need to be defined exactly like this for any version of
  ! db_backend_mod.
  !
  ! Flags to show if we want first intitial point or the next
  ! point when  calling a link list traverse function
  ! 
  INTEGER ,PARAMETER ::  INIT =1, NEXT=2 
  ! Flags to define what boundary we are working on
  INTEGER ,PARAMETER ::  XMINBD=1,XMAXBD=2,YMINBD=3,YMAXBD=4,ZMINBD=5,ZMAXBD=6

  ! Flags to define whether to get DELETE points in get_active_line()
  INTEGER ,PARAMETER ::  NO_DELETE=0, GET_DEL_PTS=1, GET_DEL_INLST=2 
  ! Flags to define whether to get points on level above in get_active_line()
  INTEGER ,PARAMETER ::  NO_GET_J_ABOVE=0, GET_ABOVE_PTS=1
  ! Flags to define whether to get points and return them in even/odd lists in get_active_line()
  INTEGER ,PARAMETER ::  LINE_ONE=0, LINE_EVEN_ODD=1
  ! Flags to define whether to get ghost points  get_active_line()
  INTEGER ,PARAMETER ::    GET_GHOST_PTS = 0, NO_GHOST_PTS=1
  ! Flags for put_active_line
  INTEGER ,PARAMETER ::  IGNORE_U=0, UPDATE_U=1
  INTEGER ,PARAMETER ::  DELETE_FROM_DB=0, DELETE_ZERO_ONLY=1, DELETE_UPDATE=2 

  INTEGER , DIMENSION(6)::   db_nbnd, db_ibc
CONTAINS


!
! Initialize a new grid data base
! This is a version that uses a flat array of possible
! collocation points the size of the maximum field.
! Points at j_mn and below are markes active to begin with
SUBROUTINE init_lines_db(j_mn , j_mx, restart)
  USE  share_vars
  IMPLICIT NONE
  INTEGER ,INTENT(IN) :: j_mn, j_mx
  LOGICAL ,INTENT(IN) :: restart !true if restarting
  INTEGER i,ix,iy,iz , ixyz_db(1:dim), j
  TYPE (grid_pt_pseudoDB) ,POINTER  :: dbpt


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
    2**ACTIVE + 2**BND    )       ! flag to set initially for boundary points
 

    IF( CMP_PSEUDO_DB ) THEN
       PRINT *,'In init_lines_db dbmax ', dbmax
       ALLOCATE( db( 0:dbmax(1)-prd(1),0:dbmax(2)-prd(2),0:dbmax(3)-prd(3) ) )

       !initialize db
       DO iz =0,dbmax(3)-prd(3)
          DO iy =0,dbmax(2)-prd(2)
             DO ix =0,dbmax(1)-prd(1)
                db(ix,iy,iz)%u(:) = 0.0_pr
                db(ix,iy,iz)%reg_grid_index(1:dim) = -1 ! To check
             END DO
          END DO
       END DO
       
       ! Zero out all flags
       db(:,:,:)%flags = 0
    END IF !   IF( CMP_PSEUDO_DB ) THEN
    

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

  IF( CMP_PSEUDO_DB ) THEN
	  ! set up regular (non-adaptive) index associated with each point
	  ! Mark all points for levels up to j_mn active
	  !
	  ! NOTE for link list only the points for level j <= j_mn are
	  ! created here and marked active.
	  !

	  db_nwlt = 0 
	  DO iz =0,dbmax(3)-prd(3)
		 DO iy =0,dbmax(2)-prd(2)
			DO ix =0,dbmax(1)-prd(1)

			   db(ix,iy,iz)%reg_grid_index(1) = ix
			   db(ix,iy,iz)%reg_grid_index(2) = iy
			   db(ix,iy,iz)%reg_grid_index(3) = iz

			   ! Set all points with j <= j_mn to active 


			   IF( db_find_lvl_3d( db(ix,iy,iz)%reg_grid_index ) <= j_mn +1 )THEN
				   db(ix,iy,iz)%flags = IBSET( db(ix,iy,iz)%flags, ACTIVE )
				   db_nwlt =  db_nwlt +1 ! adding one active point
            
					! flag bndry points
					IF( (ix == 0  .AND. prd(1) /= 1)  .OR. &
						(iy == 0  .AND. prd(2) /= 1)  .OR. &
						(iz == 0  .AND. prd(3) /= 1)  .OR. &
						(ix ==  dbmax(1) .AND. prd(1) /= 1) .OR.&
						(iy ==  dbmax(2) .AND. prd(2) /= 1) .OR.&
						(iz ==  dbmax(3) .AND. prd(3) /= 1) ) THEN
							db(ix,iy,iz)%flags = IBSET( db(ix,iy,iz)%flags, BND )
							db_n_bnd_total = db_n_bnd_total + 1
					END IF
				END IF
            
			END DO
		 END DO
	  END DO
	PRINT *,'end init_lines_db db_nwlt = ', db_nwlt

  END IF



  !
  ! Setup parameters for u_ptrs_to_db array
  len_u_ptrs_to_db = 0 !so it gets allocated in first call to update_u_from_db
 

  
  ! initalize the lines index array 
  ! This is initialized to the maximum possible number of active lines on any face.
  ! This can be done  less brute force later
  IF( CMP_PSEUDO_DB ) ALLOCATE( lines_indx( (MAXVAL(dbmax)-prd(3)+1 )**2 ,1:3) )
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
  USE  share_vars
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
Print*,'len_u_ptrs_to_db_bnd , db_n_bnd_total',len_u_ptrs_to_db_bnd , db_n_bnd_total
IF( len_u_ptrs_to_db_bnd < nwlt ) THEN
    IF( ALLOCATED(u_ptrs_to_db_bnd ) ) DEALLOCATE( u_ptrs_to_db_bnd )
    len_u_ptrs_to_db_bnd = nwlt+u_ptrs_to_db_buf_bnd
	ALLOCATE( u_ptrs_to_db_bnd(1:len_u_ptrs_to_db_bnd ) )
	
END IF

db_n_bnd_total_save = db_n_bnd_total !check that we get all the bnd points in the first sweep 
db_n_bnd_total = 0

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
  lv_intrnl = 0

  !---------- go through internal points level by level (Building indx() array )
  ! Field is traversed starting at j=1 up to j=j_lev. Points
  ! picked up on level j are then ignored when they are hit on higher levels.
  ! Boundary points are skipped in this loop. They are done below.
  idim = 1

  DO j =1,j_out
     lv_intrnl(j) = lv_intrnl(j-1)



	CALL get_active_lines_indx( idim, j)

	!DO ln = 1, nlines


	 !  get all active pts on this line
	 line_u = 0.0_pr !We have to zero line_u because we never call put_active_line() in this routine
	 line_flags = 0  !We have to zero line_flags because we never call put_active_line() in this routine

    DO WHILE ( get_active_line( idim, j, j_lev ,max_nxyz, db_offset,db_offset+n_var_max-n_var_min, &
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

 
        IF ( BTEST( line_flags(indx_line), ACTIVE ) ) THEN


!
! Debug check for GHOST pts
!
IF( BTEST( line_flags(indx_line), GHOST ) )THEN
   PRINT  *, 'SSupdate_u_from_db error, ghost pt found, ', ixyz_db, char_flags(line_flags(indx_line))
   stop
END IF

			!IF( j == db_find_lvl_3d( ixyz_db  ) ) THEN
			IF( j == MAXVAL( lvl_db(ixyz_db(1:dim)))  ) THEN

				IF(  BTEST( line_flags(indx_line), BND ) ) THEN
					!
				    ! save boundary points 
					!
					db_n_bnd_total = db_n_bnd_total + 1 
!PRINT *,'in update_u_from_db db_n_bnd_total', db_n_bnd_total
					u_ptrs_to_db_bnd(db_n_bnd_total )%ptr => line_ptrs(indx_line)%ptr !set ptr back in db
				ELSE

					curr_pt = curr_pt + 1
!PRINT *,ixyz_db, line_flags(indx_line), curr_pt, 'TESTPT add new'

					u(curr_pt,n_var_min:n_var_max) = line_u(:,indx_line) 
					indx(curr_pt,1:3) = ixyz_loc

					lv_intrnl(j) = lv_intrnl(j)+1
 
					u_ptrs_to_db(curr_pt)%ptr => line_ptrs(indx_line)%ptr !set ptr back in db 
					u_ptrs_to_db(curr_pt)%ptr%indx = curr_pt !added DG 020405
				END IF
			END IF
       ELSE
	      PRINT *,'TEST in update_u_from_db() non-active points found, Exiting'
		  stop
	  END IF
     END DO ! i=1,n_active_pts_even

  END DO
  
END DO

! Sanity check
! check that we get all the bnd points in the first sweep 
!!IF(db_n_bnd_total_save /= db_n_bnd_total ) THEN
!!	PRINT *, 'ERROR in update_u_from_db(),  db_n_bnd_total_save /= db_n_bnd_total, Exiting...'
!!	stop
!!END IF

! sanity check
IF( curr_pt == 0 ) THEN
    PRINT *,'Error, no active points to return in update_u_from_db(), Exiting...'
	STOP
END IF

  !
  !
  !---------- go through boundary points (Building indx() array )
  lv_bnd = 0 !TEST
  DO i=1,2*dim
     lchk=.FALSE.
     nbnd(ibnd(i))=0
     DO j=1,j_out  !---
        lv_bnd(0,i,j) = nwlt+1 
        lv_bnd(1,i,j) = nwlt   
        IF(ibnd(i) == 1 .AND. prd(1) == 0) THEN 
           !traverse left  boundary (xmin) 
           ibndr = XMINBD
           lchk=.TRUE.
        ELSE IF(ibnd(i) == 2 .AND. prd(1) == 0) THEN 
           !traverse right boundary (xmax)
           ibndr = XMAXBD
           lchk=.TRUE.
        ELSE IF(ibnd(i) == 3 .AND. prd(2) == 0) THEN 
           !traverse bottom boundary (ymin)
           ibndr = YMINBD
           lchk=.TRUE.
        ELSE IF(ibnd(i) == 4 .AND. prd(2) == 0) THEN 
           !traverse top boundary (ymax)
           ibndr = YMAXBD
           lchk=.TRUE.
        ELSE IF(dim == 3 .and. ibnd(i) == 5 .AND. prd(3) == 0) THEN 
           !traverse bottom boundary (zmin)
           ibndr = ZMINBD
           lchk=.TRUE.
        ELSE IF(dim == 3 .and. ibnd(i) == 6 .AND. prd(3) == 0) THEN 
           !traverse top boundary (zmax)
           ibndr = ZMAXBD
           lchk=.TRUE.
        END IF

        IF( lchk ) THEN
           !
           !  Go through the list of boundary points we saved above
           !

           DO ii = 1,db_n_bnd_total
			  ixyz_db = u_ptrs_to_db_bnd(ii)%ptr%reg_grid_index
              IF ( j == MAXVAL( lvl_db(ixyz_db(1:dim))) ) THEN


				 if( i == 1 ) THEN !only first time through
					 curr_pt = curr_pt + 1
					 u(curr_pt,n_var_min:n_var_max) = u_ptrs_to_db_bnd(ii)%ptr%u(db_offset:db_offset+n_var_max-n_var_min)
					 u_ptrs_to_db(curr_pt)%ptr =>  u_ptrs_to_db_bnd(ii)%ptr !set ptr back in db 
					 u_ptrs_to_db(curr_pt)%ptr%indx = curr_pt !added DG 020405
					 indx(curr_pt,1:3) = &
						  u_ptrs_to_db_bnd(ii )%ptr%reg_grid_index(1:3)/ (2**(j_mx-j_lev))
				 END IF
                 nbnd(ibnd(i))= nbnd(ibnd(i))+1
                 lv_bnd(1,i,j) = lv_bnd(1,i,j) +1
 
              END IF

           END DO
        END IF
     END DO
  END DO



  ! up date the lv_bnd(2:3, , ) 
  ! the index 2:3 of this array is the mapping needed to put the bnd pnts after level j
  ! in the flat u array. This is used in diff_aux_db()

  DO j=1,j_lev
     i = 1
     lv_bnd(2,i,j) = lv_intrnl(j) + 1
     lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
     DO i=2,2*dim
        lv_bnd(2,i,j) = lv_bnd(3,i-1,j) + 1
        lv_bnd(3,i,j) = lv_bnd(2,i,j) + lv_bnd(1,i,j)-lv_bnd(0,i,1)
     END DO
  END DO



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
  USE  share_vars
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
  USE  share_vars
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


  IF( db_offset > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " db_offset > n_var_db, Exiting..." )') TRIM(func_name)
	 STOP
  END IF
  IF( db_offset+n_var_max-n_var_min > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " db_offset+n_var_max-n_var_min > n_var_db, Exiting..." )') TRIM(func_name)
	 STOP
  END IF
  IF( n_var_min < 0 .OR. n_var_min > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " n_var_min < 0 .OR. n_var_min > n_var_db, Exiting..." )') TRIM(func_name)
	 STOP
  END IF
  IF( n_var_max < n_var_min .OR. n_var_max > n_var_db ) THEN
	 WRITE( * ,'( "Error in ", A , " n_var_min < 0 .OR. n_var_min > n_var_db, Exiting..." )') TRIM(func_name)
	 STOP
  END IF
END SUBROUTINE check_db_access

!
! Find level based on max level in each direction
! PURE Temporaily not pure so bounds checking works with absoft compiler 
FUNCTION  db_find_lvl_3d( reg_grid)
  USE  share_vars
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

  IF( CMP_PSEUDO_DB ) THEN
	  nlines = 0
         ln = 0 ! reset current line number to zero (will get incremented at top of each call to get_active_line_[]
	  ixyz_db(idim) = 0
	  iidim = MOD(idim,3)+1
	  iiidim = MOD(idim+1,3)+1

	  jj = 0
	  DO WHILE (jj <= dbmax(iiidim)-prd(iiidim) )
		ii = 0
		DO WHILE ( ii <= dbmax(iidim)-prd(iidim) )
 
			ixyz_db(iidim ) = ii
			ixyz_db(iiidim ) = jj ! 

			!IF( db_find_lvl_3d( db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%reg_grid_index ) &
			!     <= j+1 ) THEN
			IF(	 MAXVAL( lvl_db(ixyz_db(1:dim))) <= j+1  ) THEN
			   nlines = nlines + 1
			   lines_indx( nlines ,:) = ixyz_db 

			END IF
			ii = ii+1
		 END DO
		 jj = jj+1
	  END DO
  END IF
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

  INTEGER :: active_pts_odd_pseudoDB(max_nxyz_out+1), n_active_pts_odd_pseudoDB
  INTEGER :: active_pts_even_pseudoDB(max_nxyz_out+1), n_active_pts_even_pseudoDB
  INTEGER :: delete_pts_pseudoDB(max_nxyz_out+1), n_delete_pts_pseudoDB
  INTEGER :: j_above_pseudoDB(max_nxyz_out+1), n_j_above_pseudoDB
  REAL(pr):: line_u_pseudoDB(mn_var:mx_var,0:max_nxyz_out)
  INTEGER :: line_flags_pseudoDB(0:max_nxyz_out) 
  TYPE (grid_pt_pseudoDB_ptr) :: line_ptrs_pseudoDB(0:max_nxyz_out)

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
  
  IF( CMP_PSEUDO_DB ) THEN
     
     
  !
     ! increment current lines counter
     ! 
     ln = ln + 1
     
     ! make sure there are still lines to look at
     !PRINT *,'nlines , ln ',nlines , ln
     IF( ln > nlines ) THEN
        get_active_line = .FALSE.
        RETURN
     END IF
     n_active_pts_odd_pseudoDB  = 0
     n_active_pts_even_pseudoDB = 0
     n_j_above_pseudoDB         = 0
     n_delete_pts_pseudoDB      = 0
     
     ixyz_db = db(lines_indx(ln,1),lines_indx(ln,2),lines_indx(ln,3))%reg_grid_index ! save location of bnd element for this line
     
     !
     ! look at points on level j+get_j_above_loc and below (1D)
     !
     DO ii=0,dbmax(idim)-prd(idim),2**(j_mx_db-(j+get_j_above_loc)) 
        ixyz_db(idim) = ii ! index in the direction of idim


        lvl = lvl_db(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%reg_grid_index(idim)) 

        IF( ( IBITS(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
             (get_del > 0 .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, DELETE ) ) .OR. &
             (get_ghost == GET_GHOST_PTS .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, GHOST )) ) &
                                !          .AND. lvl <= j+get_j_above_loc &
             ) THEN
           
!PRINT *,'OLD ixyz_db ',   ixyz_db         
           !
           ! Get data for this line to pass back
           ! Data is passed back in a line nxyz(idim) long based on the
           ! current max level j   / (2**(j_mx-j_lev_out))
           ext_indx = ii/ (2**(j_mx_db-j_lev_out))

           line_u_pseudoDB( mn_var:mx_var, ext_indx ) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u(mn_var:mx_var)!  u_in(mn_var:mx_var,  db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u_indx ) 
           
           !
           ! Add this point to the appropriat index array
           !
           IF( get_del == GET_DEL_PTS .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, DELETE ) ) THEN
              !
              ! We add this point to the delete list so it can be cleared in put_active_line()
              !
              n_delete_pts_pseudoDB = n_delete_pts_pseudoDB +1
              delete_pts_pseudoDB(n_delete_pts_pseudoDB) = ext_indx

           END IF
           
           IF( IBITS(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
                (get_del == GET_DEL_INLST .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, DELETE ) ) .OR. &
                (get_ghost == GET_GHOST_PTS .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, GHOST )) &
                ) THEN
              
              ! use seperate even/ odd points lists

              IF( get_odd_even == LINE_EVEN_ODD ) THEN
                 IF(  lvl   == j+1 ) THEN
                    n_j_above_pseudoDB = n_j_above_pseudoDB +1
                    j_above_pseudoDB(n_j_above_pseudoDB) =  ext_indx
                 ELSE IF(  lvl == j ) THEN
                    n_active_pts_odd_pseudoDB = n_active_pts_odd_pseudoDB +1
                    active_pts_odd_pseudoDB(n_active_pts_odd_pseudoDB) = ext_indx
                 ELSE IF(lvl < j  ) THEN
                    n_active_pts_even_pseudoDB = n_active_pts_even_pseudoDB +1
                    active_pts_even_pseudoDB(n_active_pts_even_pseudoDB) = ext_indx
                 END IF
              ELSE

                 IF( n_active_pts_even_pseudoDB +1 > max_nxyz_out+1)THEN
                    PRINT *,'ERROR n_active_pts_even_pseudoDB +1 > max_nxyz_out+1.. exiting..'
                    stop
                 END IF

                 ! put all points in the active_pts_even list
                 n_active_pts_even_pseudoDB = n_active_pts_even_pseudoDB +1
                 active_pts_even_pseudoDB(n_active_pts_even_pseudoDB) = ext_indx
              END IF
           END IF
           
           !
           ! Note should the pointer only be saved if this line is in a list (in if block above)
           !
           !
           ! Save pointer to find this point when doing the corresponding 
           ! put_active_line()
           !
           !line_ptrs(ext_indx)%ptr => &
           !	 db(ixyz_db(1),ixyz_db(2),ixyz_db(3))

           line_flags_pseudoDB(ext_indx) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags
           ! PRINT *,'old ext_indx line_flags(ext_indx)',ext_indx,line_flags(ext_indx)

        END IF
     END DO
  END IF
  
  !new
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
  

  
IF( CMP_PSEUDO_DB ) THEN 
  !
  ! Debugging compare output
  !
  IF( n_active_pts_odd_pseudoDB /= n_active_pts_odd ) &
  PRINT *, 'Error n_active_pts_odd_pseudoDB /= n_active_pts_odd', n_active_pts_odd_pseudoDB,n_active_pts_odd
  DO i=1,n_active_pts_odd
     !IF( active_pts_odd_pseudoDB(i) /= active_pts_odd(i) ) PRINT *, 'Error active_pts_odd_pseudoDB(i) /= active_pts_odd(i), i= ', i
     
     IF( line_u_pseudoDB(1,active_pts_odd_pseudoDB(i)) /= line_u(1,active_pts_odd_pseudoDB(i)) ) THEN
        PRINT *, 'Error line_u_pseudoDB(1,active_pts_odd(i)) /= line_u(1,active_pts_odd(i)), active_pts_odd(i)= ',&
		   active_pts_odd(i)
     ENDIF
     IF( line_flags_pseudoDB(active_pts_odd_pseudoDB(i)) /= line_flags(active_pts_odd_pseudoDB(i)) ) THEN
        PRINT *, 'Error line_flags_pseudoDB(active_pts_odd(i)) /= line_flags(active_pts_odd(i)), active_pts_odd(i)= ',&
		   active_pts_odd(i)
     ENDIF
  END DO
  
  IF( n_active_pts_even_pseudoDB /= n_active_pts_even ) &
  PRINT *, 'Error n_active_pts_even_pseudoDB /= n_active_pts_even', n_active_pts_even_pseudoDB,n_active_pts_even
  DO i=1,n_active_pts_even
     !  PRINT *,'active_pts_even_pseudoDB(i) , active_pts_even(i)',active_pts_even_pseudoDB(i) , active_pts_even(i)
     !IF( active_pts_even_pseudoDB(i) /= active_pts_even(i) ) 
	 !PRINT *, 'Error active_pts_even_pseudoDB(i) /= active_pts_even(i), i= ', i
     
     IF( line_u_pseudoDB(1,active_pts_even_pseudoDB(i)) /= line_u(1,active_pts_even_pseudoDB(i)) ) THEN
		PRINT *, 'Error line_u_pseudoDB(1,active_pts_even_pseudoDB(i)) /= line_u(1,active_pts_even_pseudoDB(i)), &
		  &active_pts_even(i)= ', active_pts_even(i)
     ENDIF
     IF( line_flags_pseudoDB(active_pts_even_pseudoDB(i)) /= line_flags(active_pts_even_pseudoDB(i)) ) THEN
		PRINT *, 'Error line_flags_pseudoDB(active_pts_even_pseudoDB(i)) /= line_flags(active_pts_even_pseudoDB(i)),&
		  &active_pts_even(i)= ', active_pts_even(i)
     ENDIF
  END DO
  
  IF( n_delete_pts_pseudoDB /= n_delete_pts ) &
  PRINT *, 'Error n_delete_pts_pseudoDB /= n_delete_pts', n_delete_pts_pseudoDB,n_delete_pts
  DO i=1,n_delete_pts
     !IF( delete_pts_pseudoDB(i) /= delete_pts(i) ) PRINT *, 'Error delete_pts_pseudoDB(i) /= delete_pts(i), i= ', i
     
     IF( line_u_pseudoDB(1,delete_pts_pseudoDB(i)) /= line_u(1,delete_pts_pseudoDB(i)) ) THEN
		PRINT *, 'Error line_u_pseudoDB(1,delete_pts_pseudoDB(i)) /= line_u(1,delete_pts_pseudoDB(i)), delete_pts(i)= ',&
		 delete_pts(i)
     ENDIF
     IF( line_flags_pseudoDB(delete_pts_pseudoDB(i)) /= line_flags(delete_pts_pseudoDB(i)) ) THEN
		PRINT *, 'Error line_flags_pseudoDB(delete_pts_pseudoDB(i)) /= line_flags(delete_pts_pseudoDB(i)), delete_pts(i)= ',&
		  delete_pts(i)
     ENDIF
  END DO
  
  IF( n_j_above_pseudoDB /= n_j_above ) &
  PRINT *, 'Error n_j_above_pseudoDB /= n_j_above', n_j_above_pseudoDB,n_j_above
  DO i=1,n_j_above
     !IF( j_above_pseudoDB(i) /= j_above(i) ) PRINT *, 'Error j_above_pseudoDB(i) /= j_above(i), i= ', i
     
     IF( line_u_pseudoDB(1,j_above_pseudoDB(i)) /= line_u(1,j_above_pseudoDB(i)) ) THEN
		PRINT *, 'Error line_u_pseudoDB(1,j_above_pseudoDB(i)) /= line_u(1,j_above_pseudoDB(i)), j_above(i)= ',&
		 j_above(i)
     ENDIF
     IF( line_flags_pseudoDB(j_above_pseudoDB(i)) /= line_flags(j_above_pseudoDB(i)) ) THEN
		PRINT *, 'Error line_flags_pseudoDB(j_above_pseudoDB(i)) /= line_flags(j_above_pseudoDB(i)), j_above(i)= ',&
		 j_above(i)
     ENDIF
  END DO
  
END IF  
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

!if CMP_PSEUDO_DB
  INTEGER :: active_pts_pseudoDB(max_nxyz_out+1), n_active_pts_pseudoDB
  REAL(pr):: line_u_pseudoDB(mn_var:mx_var,0:max_nxyz_out)
  INTEGER :: line_flags_pseudoDB(0:max_nxyz_out)
  INTEGER :: line_deriv_lev_pseudoDB(0:max_nxyz_out)
  INTEGER :: line_flat_indx_pseudoDB(0:max_nxyz_out)
! end if CMP_PSEUDO_DB

!Shouldn't need to do this, But we do for now because we pull deleted points
! into line arrays for inv transform and these are not cleared in put_active_line()
! because they are not in any of the lists (active_odd/even, new_pts, above pts...
! I guess I need another list deleted pts, just to be able to clear them in
! put_active_line()...
!
line_u = 0.0_pr  ! DELETE THIS  

line_flags = 0
n_active_pts=0

  IF( CMP_PSEUDO_DB ) THEN

        !
        ! increment current lines counter
        ! 
        ln = ln + 1

        ! make sure there are still lines to look at
        IF( ln > nlines ) THEN
        get_active_line_all_lvl_le_j = .FALSE.
	   RETURN
        END IF


	n_active_pts_pseudoDB  = 0
        ixyz_db = db(lines_indx(ln,1),lines_indx(ln,2),lines_indx(ln,3))%reg_grid_index ! save location of bnd element for this line


  

	  !
	  ! look at points on level j below (1D)
	  !
	  DO ii=0,dbmax(idim)-prd(idim),2**(j_mx_db-j_mx) 
  
		 ixyz_db(idim) = ii ! index in the direction of idim


		 lvl = lvl_db(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%reg_grid_index(idim)) 
		 IF(  (IBITS(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
			   (get_ghost == GET_GHOST_PTS .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, GHOST )) )  &
			  .AND. lvl >= j_mn .AND. lvl <= j_mx ) THEN
			!
			! Get data for this line to pass back
			! Data is passed back in a line nxyz(idim) long based on the
			! current max level j   / (2**(j_mx-j_lev_out))
			ext_indx = ii/ (2**(j_mx_db-j_lev_out))

			IF( ext_indx > max_nxyz_out ) THEN
				PRINT *,'ERROR ext_indx > max_nxyz_out'
				stop
			END IF 
			line_u_pseudoDB( mn_var:mx_var, ext_indx ) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u(mn_var:mx_var)!  u_in(mn_var:mx_var,  db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u_indx ) 



			!
			! add to list of active points being returned
			n_active_pts_pseudoDB = n_active_pts_pseudoDB +1
			active_pts_pseudoDB(n_active_pts_pseudoDB) = ext_indx


			!
			! Save pointer to find this point when doing the corresponding 
			! put_active_line()
			!
			!line_ptrs_pseudoDB(ext_indx)%ptr => &
			!	 db(ixyz_db(1),ixyz_db(2),ixyz_db(3))

			line_flags_pseudoDB(ext_indx) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags
			line_deriv_lev_pseudoDB( ext_indx ) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%deriv_lev
			line_flat_indx_pseudoDB( ext_indx ) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%indx
			
		 END IF
	  END DO

  END IF !IF( CMP_PSEUDO_DB )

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



 IF( CMP_PSEUDO_DB ) THEN
!
! Debugging compare output
!
IF( n_active_pts_pseudoDB /= n_active_pts ) &
   PRINT *, 'Error n_active_pts_pseudoDB /= n_active_pts', n_active_pts_pseudoDB,n_active_pts
DO i=1,n_active_pts
  !IF( active_pts_pseudoDB(i) /= active_pts(i) ) PRINT *, 'Error active_pts_pseudoDB(i) /= active_pts(i), i= ', i
  
  IF( line_u_pseudoDB(1,active_pts_pseudoDB(i)) /= line_u(1,active_pts_pseudoDB(i)) ) &
       PRINT *, 'Error line_u_pseudoDB(1,active_pts(i)) /= line_u(1,active_pts(i)), active_pts(i)= ', active_pts(i)

  IF( line_flags_pseudoDB(active_pts_pseudoDB(i)) /= line_flags(active_pts_pseudoDB(i)) ) &
       PRINT *, 'Error line_flags_pseudoDB(active_pts(i)) /= line_flags(active_pts(i)), active_pts(i)= ', active_pts(i)

END DO
END IF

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


  INTEGER :: active_pts_pseudoDB(max_nxyz_out+1), n_active_pts_pseudoDB
 
  INTEGER :: line_flags_pseudoDB(0:max_nxyz_out)
  INTEGER :: line_deriv_lev_pseudoDB(0:max_nxyz_out)

!Shouldn't need to do this, But we do for now because we pull deleted points
! into line arrays for inv transform and these are not cleared in put_active_line()
! because they are not in any of the lists (actove_odd/even, new_pts, above pts...
! I guess I need another list deleted pts, just to be able to clear them in
! put_active_line()...
!

line_flags = 0  !DELETE THIS 
n_active_pts=0


  IF( CMP_PSEUDO_DB ) THEN

        !
        ! increment current lines counter
        ! 
        ln = ln + 1

        ! make sure there are still lines to look at
        IF( ln > nlines ) THEN
          get_active_line_flags_deriv_lev = .FALSE.
	      RETURN
        END IF


	n_active_pts_pseudoDB  = 0
        ixyz_db = db(lines_indx(ln,1),lines_indx(ln,2),lines_indx(ln,3))%reg_grid_index ! save location of bnd element for this line



  DO ii=0,dbmax(idim)-prd(idim) 
     ixyz_db(idim) = ii ! index in the direction of idim


     lvl = lvl_db(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%reg_grid_index(idim)) 
     IF(  (IBITS(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
           (get_del > 0 .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, DELETE ) ) .OR. &
		   (get_ghost == GET_GHOST_PTS .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, GHOST )) )  &
!not used		   .AND. db_find_lvl_3d(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%reg_grid_index ) > j_mn &
          .AND. lvl <= j ) THEN

        !
        ! Get data for this line to pass back
        ! Data is passed back in a line nxyz(idim) long based on the
        ! current max level j   / (2**(j_mx-j_lev_out))
        ext_indx = ii/ (2**(j_mx_db-j_lev_out))

		IF( ext_indx > max_nxyz_out ) THEN
			PRINT *,'ERROR ext_indx > max_nxyz_out'
			stop
		END IF 


		!return the active points in the line and include the delete points in pts list
		! if called for
        IF( IBITS(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags ,ACTIVE,dim+1 ) /= 0  .OR. &
             (get_del == 2 .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, DELETE ) ) .OR. &
		   (get_ghost == GET_GHOST_PTS .AND. BTEST(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, GHOST )) )THEN

			!
			! add to list of active points being returned
			n_active_pts_pseudoDB = n_active_pts_pseudoDB +1
			active_pts_pseudoDB(n_active_pts_pseudoDB) = ext_indx

	    END IF

		!
		! Save pointer to find this point when doing the corresponding 
		! put_active_line()
		!
		!line_ptrs_pseudoDB(ext_indx)%ptr => &
		!	 db(ixyz_db(1),ixyz_db(2),ixyz_db(3))

		!get values
		line_flags_pseudoDB(ext_indx) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags
		line_deriv_lev_pseudoDB( ext_indx ) = db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%deriv_lev

    END IF
  END DO
 END  IF !( CMP_PSEUDO_DB ) THEN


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

 IF( CMP_PSEUDO_DB ) THEN
!
! Debugging compare output
!
IF( n_active_pts_pseudoDB /= n_active_pts ) &
   PRINT *, 'Error n_active_pts_pseudoDB /= n_active_pts', n_active_pts_pseudoDB,n_active_pts
DO i=1,n_active_pts
  !IF( active_pts_pseudoDB(i) /= active_pts(i) ) PRINT *, 'Error active_pts_pseudoDB(i) /= active_pts(i), i= ', i
  
  IF( line_deriv_lev_pseudoDB(active_pts_pseudoDB(i)) /= line_deriv_lev(active_pts_pseudoDB(i)) ) &
       PRINT *, 'Error line_deriv_lev_pseudoDB(active_pts(i)) /= line_deriv_lev(active_pts(i)), active_pts(i)= ',&
	    active_pts(i)

  IF( line_flags_pseudoDB(active_pts_pseudoDB(i)) /= line_flags(active_pts_pseudoDB(i)) ) &
       PRINT *, 'Error line_flags_pseudoDB(active_pts(i)) /= line_flags(active_pts(i)), active_pts(i)= ', active_pts(i)

END DO
END IF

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
! Return the face coordinate for the current active line.
! ie. the line last returned by get_active_line_[]
!
!FUNCTION get_active_line_face_coord()
!  IMPLICIT NONE
!  INTEGER :: get_active_line_face_coord(1:dim-1)
!
!  get_active_line_face_coord = lines_indx_backend(lines_indx_current)%odim
!
!END FUNCTION get_active_line_face_coord

!
! Put the active points on a given line for a given level transform
! This routine will zero out the locations in line that were used so in the
! end the line is all zeros and ready for reuse
!
!
SUBROUTINE put_active_line( idim, j, j_lev_out, max_nxyz_out,  mn_var,mx_var, &
     line_u, do_update_u , line_flags, line_ptrs, line_coords, &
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
  INTEGER , INTENT(IN)    :: line_coords(0:max_nxyz_out,dim)  ! coordinates of returned points in terms of j_mx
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


 IF( CMP_PSEUDO_DB ) THEN
	!sanity check
	 IF( db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags /= 0 ) THEN
	   PRINT *,'ERROR in put_active_line, attempt to put point over active point'
	   PRINT *,'ixyz_db , db%flags new flags', ixyz_db , char_flags(db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags),&
		char_flags(line_flags(  new_pts(ii) ) )
	   PRINT *,'Exiting...'
	   stop
	END IF

     db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags = line_flags(  new_pts(ii) )
     db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%u = 0.0_pr !ensure

     IF( ( new_pts(ii) == 0 .OR. &
          new_pts(ii)* dbscale == dbmax(idim) ) .AND. prd(idim) /= 1) THEN 
        db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags = &
             IBSET( db(ixyz_db(1),ixyz_db(2),ixyz_db(3))%flags, BND )
        db_n_bnd_total = db_n_bnd_total +1 ! keep track of number of active boundary points
     END IF
END IF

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
  USE share_vars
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
		line_u, UPDATE_U, line_flags, line_ptrs, line_coords, &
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
