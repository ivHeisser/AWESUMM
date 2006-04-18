
MODULE wlt_trns_mod

  USE  PRECISION
  USE  share_vars
  USE  sizes
  USE  db_mod
  USE  wlt_trns_util_mod
  IMPLICIT NONE
  

  INTEGER ,PARAMETER :: TYPE_DB = DB_TYPE_LINES ! so main knows which db module is being used.

CONTAINS

!
! Initialize a new field data base
!
  SUBROUTINE init_field( j_mn , j_mx)
    IMPLICIT NONE
    INTEGER ,INTENT(IN) :: j_mn, j_mx
    INTEGER i,j ,ix,iy,iz
    TYPE (grid_pt) ,POINTER  :: dbpt 
    

    !
    ! Initialize the field data base
    !
    CALL init_lines_db(j_mn , j_mx )

    !
    ! initialize the acceleration indices
    !
    ! 

    ! 
    ! Initialize wavelet transform weights
    !
    !CALL init_wlt_weights()

    nwlt = db_nwlt
    j_lev = j_mn + 1 ! set current wavelet transform level to atleast minimum level
    j_lev = MIN( j_lev, j_mx ) ! set current wavelet transform level to below the max level


    nxyz(1:2)=mxyz(1:2)*2**(j_lev-1) !calculate non-adaptive resolution from levels and M
    nxyz(3)=mxyz(3)*2**(jd*(j_lev-1)) !calculate non-adaptive resolution from levels and M
	maxval_nxyz = MAXVAL(nxyz)

  END SUBROUTINE init_field


!
! setup global indices used in transpose routines
! These are line by indices based on j_mx. This routine is 
! called once at the begining.
!

  SUBROUTINE accel_indices_db( ix_lh_db , & 
       mxyz,n_prdct,n_updt,&
       n_assym_prdct,n_assym_updt,n_assym_prdct_bnd,n_assym_updt_bnd,& !changed
       prd,ibc,jd,dim, max_nxyz) 
    USE precision
	USE share_consts
    IMPLICIT NONE
    INTEGER, INTENT (IN) ::  n_prdct,n_updt,  max_nxyz
    INTEGER, INTENT (IN) ::  n_assym_prdct(0:1),n_assym_updt(0:1)
    INTEGER, INTENT (IN) ::  n_assym_prdct_bnd(0:1),n_assym_updt_bnd(0:1)
    INTEGER , DIMENSION(3), INTENT (IN) ::  mxyz,prd
    INTEGER , DIMENSION(6), INTENT (IN) ::  ibc
    TYPE(TRNS_ACCEL) , DIMENSION (0:max_nxyz,1:3,j_mx_db,0:1), INTENT (INOUT) :: ix_lh_db
    INTEGER, INTENT (IN) :: jd,dim
    INTEGER :: i,j, ix_j
    INTEGER :: ix,ix_l,ix_h,ixp,ixpm,ix_even,ix_odd, type

    INTEGER , DIMENSION(6) ::  ibch
    INTEGER :: idim
    INTEGER :: nxyz_out(3)
    INTEGER :: nD, meth
    REAL (pr)  :: xx_db(0:max_nxyz ,1:dim)! xx_db i used to calculate quantities based on the j_mx resolution.
    REAL (pr)  :: dxyz(1:dim)

    nxyz_out(1:2) = mxyz(1:2)*2**(j_mx_db-1)
    nxyz_out(3) = mxyz(3)*2**(jd*(j_mx_db-1))
 
    ALLOCATE(wgh_updt_db(-2*n_updt:2*n_updt,   0:max_nxyz,j_mx_db-1,0:1,1:3))
    ALLOCATE(wgh_prdct_db(-2*n_prdct:2*n_prdct,0:max_nxyz,j_mx_db-1,0:1,1:3) )

	
    

    
    ALLOCATE( ix_lh_diff_db(0:max_nxyz, 2, j_mx_db, dim, 0:n_df  ) )



    ! calculate xx_db for each dim
    !  xx_db(i,1), xx_db(i,2), xx_db(i,3) is the real space coordinates of point i 
	! at the maximum non-adaptive grid resolution (based on j_mx).
	!  xx() calculated in indices_db is the same for the current resolution based on j_lev
    DO idim = 1,dim
       IF(grid(idim) == 0) THEN !regular grid
          !dxyz_db(idim)=(xyzlimits(2,idim)-xyzlimits(1,idim))/REAL(nxyz(idim),pr)
          DO i=0,nxyz_out(idim)
             xx_db(i,idim)=xyzlimits(1,idim)+&
                  (xyzlimits(2,idim)-xyzlimits(1,idim))/REAL(nxyz_out(idim),pr)*REAL(i,pr)
          END DO
       ELSE !chebechev grid
          dxyz(idim)=0.5_pr*(xyzlimits(2,idim)-xyzlimits(1,idim))
          DO i=0,nxyz(idim)
             xx_db(i,idim)=xyzlimits(1,idim)+dxyz(idim)*(1.0_pr-COS(pi&
                  &*REAL(i,pr)/REAL(nxyz(idim),pr)) )
          END DO
       END IF
    END DO


    !
    !----  Setting the points for wavelet transform at different levels
    !
    DO type = 0,1

    ibch = 0
    IF(type == 1) ibch = ibc

    DO j = 1,j_mx_db-1

       !
       !*********** transform in idim-direction *********************
       ! 
       DO idim = 1,dim
          DO ix_j = 1, mxyz(idim)*2**(j-1)
             ! ix_j is consecutive from 1 to max pts on this level j
             ix_odd = (2*ix_j-1)*2**(j_mx_db-1-j) 
             ! ix_odd is the actual index of the point in the unadapted array

             ix_l   = -MIN(ix_j-ibch(2*dim-1),n_prdct)
             ix_h   = ix_l+2*n_prdct-1
             ix_h   = MIN(ix_h,mxyz(idim)*2**(j-1)-ix_j-ibch(2*idim))
             ix_l   = ix_h-2*n_prdct+1
             ix_l = (1-prd(idim))*MAX(ix_l,-ix_j+ibch(idim)) + prd(idim)*(-n_prdct)
             ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix_j-ibch(2*idim)) + prd(idim)*(n_prdct - 1)
             IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) ==0 ) THEN      ! the right boundary
                ix_l = MAX(ix_l,-(ix_h+1)-n_assym_prdct(type),-ix_j+ibch(1))
             ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) ==0 ) THEN!right on the right bndry
                ix_l = MAX(ix_l,-1-n_assym_prdct_bnd(type),-ix_j+ibch(idim))
             ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(1) ==0 ) THEN  !  the left boundary
                ix_h = MIN(ix_h,-ix_l-1+n_assym_prdct(type),mxyz(idim)*2**(j-1)-ix_j-ibch(2*idim) )
             ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) ==0 ) THEN !right on the left bndry
                ix_h = MIN(ix_h,n_assym_prdct_bnd(type),mxyz(idim)*2**(j-1)-ix_j-ibch(2*idim))   
             END IF
             ix_lh_db(ix_odd,idim,j,type)%ix_l =ix_l
             ix_lh_db(ix_odd,idim,j,type)%ix_h =ix_h
             ix_lh_db(ix_odd,idim,j,type)%ix_j =ix_j

          END DO
          DO ix_j = ibch(idim), mxyz(idim)*2**(j-1)-prd(idim) - ibch(2*idim)
             ix_even = ix_j*2**(j_mx_db-j)
             ix_l = - MIN (ix_j, n_updt)
             ix_h = ix_l + 2*n_updt - 1
             ix_h = MIN (ix_h, mxyz(idim)*2**(j-1)-ix_j-1)
             ix_l = ix_h - 2*n_updt + 1
             ix_l = (1-prd(idim))*MAX(ix_l,-ix_j) + prd(idim)*(-n_updt)
             ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix_j-1) + prd(idim)*(n_updt - 1)
             IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) ==0 ) THEN      ! the right boundary
                ix_l = MAX(ix_l,-(ix_h+1)-n_assym_updt(type),-ix_j)
             ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) ==0 ) THEN!right on the right bndry
                ix_l = MAX(ix_l,-1-n_assym_updt_bnd(type),-ix_j)
             ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) ==0 ) THEN  !  the left boundary
                ix_h = MIN(ix_h,-ix_l-1+n_assym_updt(type),mxyz(idim)*2**(j-1)-ix_j-1)
             ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) ==0 ) THEN ! right on the left bndry
                ix_h = MIN(ix_h,n_assym_updt_bnd(type),mxyz(idim)*2**(j-1)-ix_j-1)   
             END IF
             ix_lh_db(ix_even,idim,j,type)%ix_l =ix_l
             ix_lh_db(ix_even,idim,j,type)%ix_h =ix_h
             ix_lh_db(ix_even,idim,j,type)%ix_j =ix_j

          END DO
       END DO
    END DO ! j = 1,j_mx_db-1
    END DO



    !
    !-------- setting weights for wavelet transform
    !
    DO type = 0,1
       IF(type == 1) THEN
          ibch = ibc
       ELSE
          ibch = 0
       END IF
       DO j = 1, j_mx_db-1
          DO idim =1,dim
             DO ix = 1, mxyz(idim)*2**(j-1)
                ix_odd = (2*ix-1)*2**(j_mx_db-1-j)
                ix_l   = -MIN(ix-ibch(2*idim-1),n_prdct)
                ix_h   = ix_l+2*n_prdct-1
                ix_h   = MIN(ix_h,mxyz(idim)*2**(j-1)-ix-ibch(2*idim))
                ix_l   = ix_h-2*n_prdct+1
                ix_l = (1-prd(idim))*MAX(ix_l,-ix+ibch(2*idim-1)) + prd(idim)*(-n_prdct)
                ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix-ibch(2*idim)) + prd(idim)*(n_prdct - 1)
                IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) ==0 ) THEN        ! the right boundary
                   ix_l = MAX(ix_l,-(ix_h+1)-n_assym_prdct(type),-ix+ibch(2*idim-1))
                ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) ==0 ) THEN  ! right on the right boundary
                   ix_l = MAX(ix_l,-1-n_assym_prdct_bnd(type),-ix+ibch(2*idim-1) )
                ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) ==0 ) THEN    !  the left boundary
                   ix_h = MIN(ix_h,-ix_l-1+n_assym_prdct(type),mxyz(idim)*2**(j-1)-ix-ibch(2*idim) )
                ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) ==0 ) THEN   ! right on the left boundary
                   ix_h = MIN(ix_h,n_assym_prdct_bnd(type),mxyz(idim)*2**(j-1)-ix-ibch(2*idim))   
                END IF
                DO ixpm = ix_l, ix_h
                   wgh_prdct_db(ixpm,ix_odd,j,type,idim)= &
                        wgh (ixpm, ix_odd, ix_l, ix_h, 2**(j_mx_db-1-j), prd(idim), &
                           nxyz_out(idim), xx_db(0:nxyz_out(idim),idim))
                END DO
             END DO
             DO ix = ibch(2*idim-1), mxyz(idim)*2**(j-1)-prd(idim) - ibch(2*idim)
                ix_even = ix*2**(j_mx_db-j)
                ix_l = - MIN (ix, n_updt)
                ix_h = ix_l + 2*n_updt - 1
                ix_h = MIN (ix_h, mxyz(idim)*2**(j-1)-ix-1)
                ix_l = ix_h - 2*n_updt + 1
                ix_l = (1-prd(idim))*MAX(ix_l,-ix) + prd(idim)*(-n_updt)
                ix_h = (1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ix-1) + prd(idim)*(n_updt - 1)
                IF  (ix_l+ix_h+1 < 0 .AND. ix_h >= 0 .AND. prd(idim) == 0) THEN                               ! the right boundary
                   ix_l = MAX(ix_l,-(ix_h+1)-n_assym_updt(type),-ix)
                ELSE IF  (ix_l+ix_h+1 < 0 .AND. ix_h == -1 .AND. prd(idim) == 0) THEN                        ! right on the right boundary
                   ix_l = MAX(ix_l,-1-n_assym_updt_bnd(type),-ix)
                ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l < 0 .AND. prd(idim) == 0) THEN                          !  the left boundary
                   ix_h = MIN(ix_h,-ix_l-1+n_assym_updt(type),mxyz(idim)*2**(j-1)-ix-1)
                ELSE IF  (ix_l+ix_h+1 > 0 .AND. ix_l == 0 .AND. prd(idim) == 0) THEN                         ! right on the left boundary
                   ix_h = MIN(ix_h,n_assym_updt_bnd(type),mxyz(idim)*2**(j-1)-ix-1)   
                END IF
                DO ixpm = ix_l, ix_h
                   wgh_updt_db(ixpm,ix_even,j,type,idim) = &
                        wgh (ixpm, ix_even, ix_l, ix_h, 2**(j_mx_db-1-j), prd(idim), &
                           nxyz_out(idim), xx_db(0:nxyz_out(idim),idim))
                END DO
             END DO
          END DO
       END DO
    END DO
    !
    !-------- END setting weights for wavelet transform
    !


    !
    !----  Setting the ix_l and ix_h points for deriviative at different levels
    !
  DO idim = 1,dim
   DO j = 1, j_mx_db
     DO ix = 0,nxyz_out(idim)
        DO meth = 0, n_df
           IF(meth == 0) THEN 
              nD=1
           ELSE IF(meth == 1) THEN 
              nD=n_diff
           ELSE IF(meth == 2) THEN 
              nD=1
           ELSE IF(meth == 3) THEN 
              nD=n_diff
           ELSE IF(meth == 4) THEN 
              nD=1
           ELSE IF(meth == 5) THEN 
              nD=n_diff
           END IF
           !---------------------- 1-st derivative in idim-direction ---------------
            
           ix_l =-MIN(ix/2**(j_mx_db-j),nD)
           ix_h = ix_l+2*nD
           ix_h = MIN(ix_h, (nxyz_out(idim)-ix)/2**(j_mx_db-j))
           ix_l=ix_h-2*nD
             ix_l=(1-prd(idim))*MAX(MIN(ix_l,0),-ix/2**(j_mx_db-j)) + prd(idim)*(-nD)
             ix_h=(1-prd(idim))*MIN(MAX(ix_h,0),(nxyz_out(idim)-ix)/2**(j_mx_db-j)) + prd(idim)*(nD)
             IF       (ix_l+ix_h == 0) THEN                                        ! the middle of the domain
                ix_l = ix_l+downwind(meth)
                ix_h = ix_h-upwind(meth)
             ELSE IF  (ix_l+ix_h < 0 .AND. upwind(meth)==1 .AND. ix_h > 0) THEN    ! the right boundary
                ix_l = MAX(ix_l,-ix_h-nd_assym(meth),-ix/2**(j_mx_db-j))
             ELSE IF  (ix_l+ix_h < 0 .AND. downwind(meth)==1 .AND. ix_h > 0) THEN  !  the right boundary
                ix_l = MAX(-ix_h+1,-ix/2**(j_mx_db-j))
             ELSE IF  (ix_l+ix_h < 0 .AND. ix_h == 0) THEN                         ! right on the right boundary
                ix_l = MAX(ix_l,-nd_assym_bnd(meth),-ix/2**(j_mx_db-j))
             ELSE IF  (ix_l+ix_h > 0 .AND. upwind(meth)==1 .AND. ix_l < 0) THEN    !  the left boundary
                ix_h = MIN(-ix_l-1,(nxyz_out(idim)-ix)/2**(j_mx_db-j))
             ELSE IF  (ix_l+ix_h > 0 .AND. downwind(meth)==1 .AND. ix_l < 0 ) THEN !  the left boundary
                ix_h = MIN(ix_h,-ix_l+nd_assym(meth),(nxyz_out(idim)-ix)/2**(j_mx_db-j))
             ELSE IF  (ix_l+ix_h > 0 .AND. ix_l == 0 ) THEN                        ! right on the left boundary
                ix_h = MIN(ix_h,nd_assym_bnd(meth),(nxyz_out(idim)-ix)/2**(j_mx_db-j))                      !comment if do not want reduce the order of derivative 
             END IF
           ix_lh_diff_db(ix,1,j,idim,meth)%ix_l = ix_l
           ix_lh_diff_db(ix,1,j,idim,meth)%ix_h = ix_h
            
           !---------------------- 2-nd derivative in x-direction ---------------
           ix_l =-MIN(ix/2**(j_mx_db-j),nD)
           ix_h = ix_l+2*nD
           ix_h = MIN(ix_h, (nxyz_out(idim)-ix)/2**(j_mx_db-j))
           ix_l=ix_h-2*nD
           IF (ix_l > -nD) ix_h = ix_h+1
           IF (ix_h <  nD) ix_l = ix_l-1
           ix_l = (1-prd(idim))*MAX(ix_l,-ix/2**(j_mx_db-j)) + prd(idim)*(-nD)
           ix_h = (1-prd(idim))*MIN(ix_h,(nxyz_out(idim)-ix)/2**(j_mx_db-j)) + prd(idim)*(nD)
           IF(ix_l+ix_h<0) ix_l = MAX(ix_l,-ix_h-nd2_assym(meth))
           IF(ix_l+ix_h>0) ix_h = MIN(ix_h,-ix_l+nd2_assym(meth))
           IF(ix_l+ix_h < 0 .AND. ix_h == 0 ) ix_l = MAX(ix_l,-nd2_assym_bnd(meth),-ix/2**(j_mx_db-j))
           IF(ix_l+ix_h > 0 .AND. ix_l == 0 ) ix_h = MIN(ix_h,nd2_assym_bnd(meth),(nxyz_out(idim)-ix)/2**(j_mx_db-j))
           ix_lh_diff_db(ix,2,j,idim,meth)%ix_l = ix_l
           ix_lh_diff_db(ix,2,j,idim,meth)%ix_h = ix_h
		   ! add ghost pts from min pt on left needed by 1st or 2nd deriviative to
		   !  max pt on right needed by 1st or 2nd deriviative
           !DO ixpm = MIN(nlvD_in(1,l,meth),nlvD_in(5,l,meth)),MAX(nlvD_in(2,l,meth),nlvD_in(6,l,meth))
           !   ixp = (1-prd(idim))*(ix+ixpm*2**(j_mx_db-j))+prd(idim)*MOD(ix+ixpm*2**(j_mx_db-j)+9*nxyz_out(idim),nxyz_out(idim))
           !   i_d(ixp,iy,iz) = .TRUE.
          END DO

        END DO
     END DO
  END DO

    !
    !----  END Setting the points for deriviative at different levels
    !


    !
    !-------- setting weights for derivitives
    !
    !
    !-------- END setting weights for derivitives
    !

!!$  print *,'j_lev=',j_lev
!!$  PRINT *,'lvx_odd:  ',lvx_odd
!!$  PRINT *,'lvx_even: ',lvx_even
!!$  PRINT *,'lvy_odd:  ',lvy_odd

END SUBROUTINE accel_indices_db


SUBROUTINE set_ghost_pts_db( j_out,j_mn, nxyz_out, max_nxyz)
  USE precision
  USE share_vars  
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: j_out,j_mn, nxyz_out(1:3) ,max_nxyz
  INTEGER              :: line_flags(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  REAL(pr)             :: line_u(1:1 ,0:max_nxyz) !ignored in this routine


  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
  INTEGER :: new_pts(max_nxyz+1), n_new_pts
  INTEGER :: idim, ln, i, ixpm, ixp,  j_deriv_idim, ii
  INTEGER :: ix_l, ix_h, indx_line,indx_line_db, meth
  INTEGER ::   deriv_lev 
  LOGICAL :: lchk
INTEGER :: db_scale , ixyz_loc(3), ixyz_db(3),ixyz_dbtmp(3) !test
 INTEGER ix,iy,iz, itst, db_ghost2 !TEST
 logical tstflg


Print *,'Entering set_ghost(), j_out ', j_out
  db_scale = (2**(j_mx_db-j_out)) !test

n_j_above = 0 ! not used
n_active_pts_even = 0 ! not used

 !
 !----  Find level for derivative calculation at each point
 !



 !      ixyz(1:3)=db_indx(i,1:3) ! point for which we will check neighborhood
       !ixyz(1:dim)=db_indx(i,1:dim) ! point for which we will check neighborhood
       !jxyz(1:2) = j_lev+1 ! set to max level
       !jxyz(3) = jd*(j_lev+1) ! set to max level

       lv = 0 ! zero out # points at each deriv level
 DO idim = 1,dim 

	CALL get_active_lines_indx( idim, j_out)

	DO ln = 1, nlines



	 CALL get_active_line_flags_deriv_lev( idim, j_out , 0 , j_out ,max_nxyz,   &
                line_flags, line_deriv_lev, line_ptrs, lines_indx(ln,:), &
                active_pts, n_active_pts, NO_DELETE, NO_GHOST_PTS)   

		ixyz_db(:) = lines_indx(ln,:) !TEST
		ixyz_loc(:) = ixyz_db(:) /db_scale  !TEST
		DO i=1,n_active_pts
			indx_line = active_pts(i)
			ixyz_loc(idim) = indx_line  !TEST
			ixyz_db(idim)  = ixyz_loc(idim) * db_scale  !TEST

!IF( ixyz_db(1) == 20 .and. ixyz_db(2) == 28 .and. ixyz_db(3) == 0  ) THEN
! !092404 
! PRINT *,'test', nbhd
!END IF


		  j_deriv_idim = j_out+1 !set to max level
          lchk =.TRUE.
!          indx_line = ixyz(idim)
          ! check  neighborhood of point ixyx(:) for presence of the scale j_deriv_idim in idim-dir
          ! find the closet point to this point and then find out what level it is at.
		  ! This is done on the line based on local (1-j_out) indexing.
		  !
          DO WHILE(lchk .AND.  j_deriv_idim  > 1)
             j_deriv_idim = j_deriv_idim -1
             ix_l = (1-prd(idim))*&
                  MAX(0,&
                  indx_line-nbhd*2**(j_out-j_deriv_idim)) + prd(idim)*(indx_line-nbhd*2**(j_out-j_deriv_idim))
             ix_h = (1-prd(idim))*&
                  MIN(nxyz_out(idim), &
                  indx_line+nbhd*2**(j_out-j_deriv_idim)) + prd(idim)*(indx_line+nbhd*2**(j_out-j_deriv_idim))
             DO ixpm=ix_l,ix_h,2**(j_out-j_deriv_idim)
                ii  = (1-prd(idim))*ixpm+prd(idim)*MOD(ixpm+9*nxyz_out(idim),nxyz_out(idim))
                ! if this point is active(or marked adj)  and this point is not the point ii
				!   that we are looking at we add it if it is nto already in db

                IF(  IBITS(line_flags(ii),ACTIVE,SIG_FLAG+1) /=0 .AND.  .NOT. BTEST(line_flags(ii),DELETE ) &
					.AND. ii /=indx_line) THEN
					 lchk = .FALSE. 
					 EXIT
			     END IF

!TEST
IF( BTEST(line_flags(ii),DELETE ) ) THEN
  PRINT *,' Delete point being seen '
  stop
ENDIF

			    
             END DO
          END DO
 
		  !update the deriviative level for this direction at this point
		  IF( idim == 1) THEN
			 line_deriv_lev(indx_line) =  j_deriv_idim
			 !lv(j_deriv_idim) = lv(j_deriv_idim) + 1 !keep track of # of pts at this deriv lev

	      ELSE
			 line_deriv_lev(indx_line) =  MAX(j_deriv_idim,line_deriv_lev(indx_line))
	      END IF

!IF( idim == 3 ) THEN !TEST
!  
!	 PRINT *,' ixyz_loc line_deriv_lev (db) ', ixyz_loc , line_deriv_lev(indx_line)
!  
!END IF !TEST

 		END DO ! i=1,n_active_pts_even


		!
		! Put_active_line here
		!
        CALL put_active_line_deriv_lev(  max_nxyz, line_deriv_lev, line_ptrs, &
		    active_pts, n_active_pts) 

   END DO !ln = 1, nlines
 END DO !idim = 1,dim 

!PRINT *,'TEST 6 COUNT(i_c) ',  COUNT(i_c), nwlt

 
! ---------------Add ghost points to db --------------------!
!NOTE the GHOST flag is cleared in the first loop of db_adjacent_wlt()
!
!IF(.FALSE.)THEN !test

IF( db_ghost /= 0  ) THEN
   PRINT *,'Entering set_ghost_pts_db, db_ghost /= 0 , exiting...'
   stop
END IF



DO idim = 1,dim 

	CALL get_active_lines_indx( idim, j_out)

	DO ln = 1, nlines

	 CALL get_active_line_flags_deriv_lev( idim, j_out , 0 , j_out ,max_nxyz,   &
                line_flags, line_deriv_lev, line_ptrs, lines_indx(ln,:), &
                active_pts, n_active_pts, GET_DEL_INLST, GET_GHOST_PTS)   

		ixyz_db(:) = lines_indx(ln,:)
		ixyz_loc(:) = ixyz_db(:) /db_scale 


       n_new_pts = 0
		DO i=1,n_active_pts
			indx_line = active_pts(i)
			ixyz_loc(idim) = indx_line  !TEST
			ixyz_db(idim)  = ixyz_loc(idim) * db_scale  !TEST
			indx_line_db = indx_line * (2**(j_mx_db-j_out)) !find index relative to db coordinates

 IF( ixyz_db(1) == 24 .and. ixyz_db(2) == 4 .and. ixyz_db(3) == 0  ) THEN
   !092404 PRINT *,'test 24 4 0'
 END IF
!IF( BTEST(line_flags(indx_line), GHOST )) THEN
!   PRINT *,'Ghost in top loop of set_ghost..' 
!  stop
!END IF
!IF( db_find_lvl_3d(ixyz_db)<= j_mn ) THEN
!   PRINT *,'Ghost in top loop of set_ghost with db_find_lvl_3d(ixyz_db)<= j_mn..ixyz_db' ,ixyz_db
!  STOP
!END IF


			IF(   .NOT. BTEST(line_flags(indx_line), GHOST ) .AND. &
			      .NOT. BTEST(line_flags(indx_line), DELETE )  ) THEN 
			   ! we have to do this for each derivative method
				DO meth = 0, n_df
	!PRINT *,''
	!PRINT *,'meth,idim ', meth,idim 
	!PRINT *,'indx_line ,line_deriv_lev(indx_line), ixl/h ', indx_line ,line_deriv_lev(indx_line), &
	!	MINVAL(ix_lh_diff_db(indx_line_db,1:2,line_deriv_lev(indx_line) ,idim,meth)%ix_l),&
	!	MAXVAL(ix_lh_diff_db(indx_line_db,1:2,line_deriv_lev(indx_line) ,idim,meth)%ix_h)

!092404 
!051004 PRINT *,'lk ghost around:', ixyz_db, db_find_lvl_3d(ixyz_db), char_flags(line_flags(indx_line))
!051004 PRINT *,'meth = ' , meth , line_deriv_lev(indx_line)

!					DO deriv_lev = db_find_lvl_3d(ixyz_db), line_deriv_lev(indx_line)
					DO deriv_lev = MAXVAL(lvl_db(ixyz_db(1:dim))), line_deriv_lev(indx_line)
				   ! add ghost pts from min pt on left needed by 1st or 2nd deriviative to
				   !  max pt on right needed by 1st or 2nd deriviative
				   !DO ixpm = MIN(nlvD_in(1,l,meth),nlvD_in(5,l,meth)),MAX(nlvD_in(2,l,meth),nlvD_in(6,l,meth))
					DO ixpm = MINVAL(ix_lh_diff_db(indx_line_db,1:2,deriv_lev ,idim,meth)%ix_l), &
							  MAXVAL(ix_lh_diff_db(indx_line_db,1:2,deriv_lev ,idim,meth)%ix_h)

					  ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_out-deriv_lev))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_out-deriv_lev)+9*nxyz_out(idim),nxyz_out(idim))

					  ! if this point was not active (or already added as an adjacent)
					  ! then put it on new points list.
					  ! check flag bits ACTIVE, ADJACENT_X,ADJACENT_Y,ADJACENT_Z
 ixyz_dbtmp = ixyz_db
 ixyz_dbtmp(idim)  = ixp * db_scale

 !092404 
 !051004 PRINT *,'lkset_ghost ixpm', ixpm, ixp, ixyz_dbtmp
 !051004 PRINT *,'3dlvl flags  ',db_find_lvl_3d(ixyz_dbtmp), char_flags(line_flags(ixp))
!092404 
!051004 PRINT *,'--- line_deriv lev j, j_lev ', deriv_lev, j_out
!092404 
!051004 PRINT *,''

!IF( ixyz_dbtmp(1) == 20 .and. ixyz_dbtmp(2) == 28 .and. ixyz_dbtmp(3) == 4 .and. &
!   ixyz_db(1) == 20 .and. ixyz_db(2) == 28 .and. ixyz_db(3) == 0 ) THEN
!   print *,'test',char_flags(line_flags(ixp))
!END IF
!IF( ixyz_dbtmp(1) == 2 .and. ixyz_dbtmp(2) == 2 .and. ixyz_dbtmp(3) == 4  ) THEN
!   print *,'test',char_flags(line_flags(ixp))
!END IF
!  print *,'before adding ghost pt ixyz_dbtmp', ixyz_dbtmp, char_flags(line_flags(ixp))
 
					  IF(  IBITS(line_flags(ixp), ACTIVE, dim+1) == 0 .AND. &
						   .NOT. BTEST(line_flags(ixp), SIG_FLAG) .AND. &
						   .NOT. BTEST(line_flags(ixp), GHOST )  .AND. &
						   MAXVAL(lvl_db(ixyz_dbtmp(1:dim))) > j_mn  ) THEN  !XXXXwe shouldn't need this last check because all j_mn are active??
!						   db_find_lvl_3d(ixyz_dbtmp) > j_mn  ) THEN  !XXXXwe shouldn't need this last check because all j_mn are active??
					  ! this pt is not currently active and it has not
					  ! already been added as a ghost pt.

!IF( db_find_lvl_3d(ixyz_dbtmp) <=  j_mn ) THEN
!  PRINT *,'ERROR ghost db_find_lvl_3d(ixyz_db) <=  j_mn in set_ghost, ixyz_dbtmp',ixyz_dbtmp ,char_flags(line_flags(ixp))
!  stop
!END IF

!IF(.false.)then !TEST
						 ! we check the delete bit to see if this point is still physically in the db
						 IF(  BTEST(line_flags(ixp), DELETE ) ) THEN
							line_flags(ixp) = IBSET( line_flags(ixp), GHOST )

							! line_flags(ixp) = IBCLR( line_flags(ixp) , DELETE)   
							! we don't zero out values because this pt could have a value from being
							! previously active and this value is needed in the reverse trns.
!TEST that this point is in the list of points
!tstflg = .FALSE. 
!DO itst=1,n_active_pts
!   IF( itst == ixp) tstflg = .TRUE.
!END DO
!IF( .NOT. tstflg )THEN
!    PRINT *,'set_ghost error'
!	stop
!END IF 
	
						 ELSE
							n_new_pts = n_new_pts +1
							new_pts(n_new_pts) = ixp 
							!line_u(:,indx_line) = 0.0_pr 
							line_flags(ixp) = IBSET( 0, GHOST )  
							
							
						 END IF
!end if !test

						
						
						!
						!XX! line_flags(ixp) = IBCLR( line_flags(ixp), ACTIVE ) !NOTE TO ME. SHOULD THIS BE HERE
						db_ghost = db_ghost + 1 !we increment counter 
!PRINT *,'Add ghost pt ixyz_db flags ', ixyz_dbtmp ,char_flags(line_flags(ixp))
					  END IF
					END DO ! ixpm = ...
					END DO ! 
				END DO !meth = 0, n_df
			END IF
		END DO !i=1,n_active_pts

		
           !
           ! Put the transform result back into the data base
           ! 
           !
           CALL put_active_line( idim, j_out, j_out, max_nxyz, 1,1, &
                line_u, IGNORE_U, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts, n_active_pts, &
                active_pts_even, n_active_pts_even, &
                j_above, n_j_above, new_pts, n_new_pts )   

db_ghost2 = 0
!TEST count ghost
  DO iz =0,dbmax(3)-prd(3)
     DO iy =0,dbmax(2)-prd(2)
        DO ix =0,dbmax(1)-prd(1)
			  IF( BTEST( db(ix,iy,iz)%flags, GHOST )  ) THEN
				db_ghost2 = db_ghost2 +1	
			  END IF
		END DO
	END DO
 END DO
!IF( db_ghost /= db_ghost2 ) THEN
!	PRINT *,'TEST db_ghost, db_ghost2 = ', db_ghost, db_ghost2 
!END IF

	END DO ! ln = 1, nlines
END DO !idim = 1,dim
!END IF ! (.FALSE.)THEN !test


! ---------------END Add ghost points to db --------------------!
PRINT *,'set_ghost_pts_db(),  db_ghost           = ', db_ghost 

!TEST
!  DO iz =0,dbmax(3)-prd(3)
!     DO iy =0,dbmax(2)-prd(2)
!        DO ix =0,dbmax(1)-prd(1)
!			  IF( BTEST( db(ix,iy,iz)%flags, GHOST ) .AND. BTEST( db(ix,iy,iz)%flags, ACTIVE ) ) THEN
!					PRINT *,'ZZset_ghost_pts_db active and ghost  ', ix,iy,iz ,char_flags(db(ix,iy,iz)%flags)
!					stop
!			  END IF
!		END DO
!	END DO
! END DO
 
END SUBROUTINE set_ghost_pts_db



!!$SUBROUTINE init_wlt_weights(j_mx)
!!$    USE precision
!!$    IMPLICIT NONE
!!$    INTEGER , INTENT(IN) :: j_mx
!!$
!!$
!!$    ALLOCATE(wgh_updt_db(-2*n_updt:2*n_updt,0:MAXVAL(dbmax),j_mx-1,0:1,1:3))
!!$    ALLOCATE(wgh_prdct_db(-2*n_prdct:2*n_prdct,0:MAXVAL(dbmax),j_mx-1,0:1,1:3) )
!!$    ALLOCATE(wgh_df_db(-2*n_diff-1:2*n_diff+1,0:MAXVAL(dbmax),j_mx,0:n_df,1:3))
!!$    ALLOCATE(wgh_d2f_db(-2*n_diff-1:2*n_diff+1,0:MAXVAL(dbmax),j_mx,0:n_df,1:3) )
!!$END SUBROUTINE init_wlt_weights

!**************************************************************************
! Begin wavelet transform subroutines
!**************************************************************************
!
! modified to have variable level input-output capability
!
!  u          field  values to be transposed
! npts        number of active collocation points
!             npts=nwlt for tranform
!             npts=nwlt+nghostpts for c_diff inv trns part
!  ie  number first dimension of u_in
!  j_lev_mx_active      Forward transform is done from level j_lev_mx_active to  1
!             Inverse transform is done from level 1 to j_lev_mx_active
!  j_mx       MAximum number of levels (db is stored based on this maximum)
!  i_coef     If 1 then do forward transform, If -1 then do inverse transform
!
SUBROUTINE c_wlt_trns_db(   npts, ie,  mn_var,mx_var, max_nxyz,&
      j_out, j_mx,  i_coef )
  USE precision
  USE share_vars
  USE sizes
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: npts,ie, mn_var,mx_var, max_nxyz
  INTEGER, INTENT(INOUT) :: j_out
  INTEGER, INTENT(IN) :: j_mx, i_coef
  INTEGER :: j
!  TYPE(TRNS_ACCEL) , DIMENSION (0:max_nxyz,1:3,j_mx_db), INTENT (IN) :: ix_lh_db
!  REAL (pr) :: c_predict
!  INTEGER :: i,j,k,inum,idenom,ibndr,type,idim
!  INTEGER :: ix,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
!  INTEGER :: iy,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
!  INTEGER :: iz
!  INTEGER :: ixyz(3),ixyzp(3), ixyz2
  INTEGER :: type

 integer :: ix_j,ix_odd,idim




  type = 0 !order of method, used in wgh_ arrays
 
  IF (i_coef == WLT_TRNS_FWD) THEN       ! forward transform


     ! do transform from j_out-1 to 1 levels
     DO j = j_out-1, 1, -1
!PRINT *,'&&& Call c_wlt_trns_aux_db fwd , j = ', j,'j_out = ', j_out
        !
        ! Do the wlt transform for level j
        !
        call c_wlt_trns_aux_db(npts, ie,  mn_var, mx_var, max_nxyz, &
              j, j_out, &
             n_prdct, n_updt ,type, jd, prd,i_coef )

     END DO


  ELSE IF (i_coef < 0) THEN  !  inverse transform
 
     DO j = 1, j_out-1
!XX! PRINT *,'&&& Call c_wlt_trns_aux_db inv , j = ', j ,'j_out = ', j_out

 !XX!  PRINT *,'QQQ before wlt_trns_aux char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)  ',&
 !XX!   char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)
 
        !
        ! Do the wlt transform for level j
        !
        call c_wlt_trns_aux_db(npts, ie,  mn_var, mx_var, max_nxyz,&
              j, j_out, &
             n_prdct, n_updt, type, jd, prd,i_coef )

!  PRINT *,'QQQ after wlt_trns_aux char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)  ',&
!   char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)
  

     END DO
   END IF
END SUBROUTINE c_wlt_trns_db

!
! Top level call to do a forward or inverse wlt transform on
! components mn_var,mx_var of u_in and put the result in u_out
!
SUBROUTINE c_wlt_trns(u_in, u_out, ie, mn_var,mx_var, indx_in, indx_out, nwlt_in, nwlt_out, j_in, j_out, j_lev_in, j_lev_out, i_coef)
  USE precision
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nwlt_in, nwlt_out, j_in, j_out,  j_lev_out, i_coef
  INTEGER, INTENT(INOUT) :: j_lev_in
  INTEGER, INTENT(IN) :: mn_var,mx_var, ie
  REAL (pr), DIMENSION (1:nwlt_in), INTENT (INOUT) :: u_in(1:nwlt_in,ie)
  REAL (pr), DIMENSION (1:nwlt_out), INTENT (INOUT) :: u_out(1:nwlt_out,ie)
  INTEGER, DIMENSION (1:nwlt_in,1:3), INTENT(IN) :: indx_in
  INTEGER, DIMENSION (1:nwlt_out,1:3), INTENT(IN) :: indx_out

  INTEGER :: i

  call c_wlt_trns_db(nwlt_in, ie ,mn_var,mx_var , MAXVAL(nxyz),&
                     j_lev_in, j_mx_db,  i_coef )

END SUBROUTINE c_wlt_trns

!
! Top level call to do a forward or inverse wlt transform on
! components in u(1:nwlt_in,:)  whose position in mask is .TRUE.
! mask_index locates masked vars in uin/u_out
! 
!
SUBROUTINE c_wlt_trns_mask(u_in, u_out, ie, mask, indx_in, indx_out, nwlt_in, nwlt_out, j_in, j_out, j_lev_in, j_lev_out, i_coef)
  USE precision
  USE share_vars
  USE sizes
  USE pde
  USE db_mod
  USE field
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nwlt_in, nwlt_out, j_in, j_out,  j_lev_out, i_coef
  INTEGER, INTENT(INOUT) :: j_lev_in
  INTEGER, INTENT(IN) ::  ie
  LOGICAL, INTENT(IN) :: mask(1:ie) ! transform elements in u whose position in mask is .TRUE.
  REAL (pr), DIMENSION (1:nwlt_in,ie), INTENT (INOUT) :: u_in
  REAL (pr), DIMENSION (1:nwlt_out,ie), INTENT (INOUT) :: u_out
  INTEGER, DIMENSION (1:nwlt_in,1:3), INTENT(IN) :: indx_in
  INTEGER, DIMENSION (1:nwlt_out,1:3), INTENT(IN) :: indx_out

  INTEGER :: i

  !
  ! Put value of u into db
  ! (TODO)We pack variables into db from 1:COUNT(n_var_adapt(:,0) .OR. n_var_interpolate(:,0))

  CALL update_db_from_u(  u , nwlt ,n_var  , 1, n_var, 1  )

  CALL c_wlt_trns_db(nwlt_in, ie ,1,n_var , MAXVAL(nxyz),&
                     j_lev_in, j_mx_db,  i_coef )




END SUBROUTINE c_wlt_trns_mask


!
! do a forward wlt transform for dim dimensions at level j
! 
! dim , 
! npts  -  first subscript of u_in, this will equal nwlt for the normal tranform but it
!          will be nwlt_n for the inv trns in c_diff_fast.
! ie    - number of variables in u_in (second subscript)
! u_in,    the actual u that will be searched in db searches. (For 
!          inv_trns from c_diff this will have to include ghost points
! mx_var  - transform is done across n vars from mn_var to mx_var
! mn_var  - so mn_var=1, mx_var=nvar does the transform for all the variables..
! ix_lh_db - lookup table for the support of the transform at a level 
! j,  
! j_mx,  
! dbmax,  
! nn_prdct,  
! nn_updt,   
! wgh_prdct,  
! wgh_updt,  
! type,   
! jd,  
! prd,   
! i_coef
! 
! NOTE: arg ie not used
SUBROUTINE c_wlt_trns_aux_db(npts, ie, mn_var,mx_var, max_nxyz, &
      j, j_out, &
     nn_prdct, nn_updt,  type, jd, prd,  i_coef )
  USE precision
  !USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: npts,ie, mn_var,mx_var, max_nxyz
  INTEGER, INTENT(IN) :: j , type,i_coef , jd
  INTEGER, INTENT(INOUT) :: j_out
  !  INTEGER, DIMENSION (0:j_lev,1:3), INTENT (IN) :: lvxyz_odd,c_diff_fastlvxyz_even
  !  INTEGER, DIMENSION (1:6,1:3,*), INTENT (IN) :: nlvxyz_odd,nlvxyz_even
!TYPE(TRNS_ACCEL) , DIMENSION (0:max_nxyz,1:3,j_mx_db), INTENT (IN) :: ix_lh_db

  INTEGER, DIMENSION(3) , INTENT (IN) ::  prd
  INTEGER,  INTENT (IN) :: nn_prdct, nn_updt
  INTEGER :: ix,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h, ix_j
  INTEGER :: indx_line !index into current line being processed
  INTEGER :: n_active_pts_odd,active_pts_odd(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
  INTEGER :: new_pts(max_nxyz+1), n_new_pts
  INTEGER :: iy, iz
!  INTEGER :: ixyz(3),ixyzp(3), ixyz2
  INTEGER :: idim, i,ii, ln
  REAL (pr) :: c_predict(n_var)

  REAL (4) :: t0, t1
  REAL(pr)             :: line_u(mn_var:mx_var ,0:max_nxyz)
  INTEGER              :: line_flags(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: ixyz_loc(3) !test
  INTEGER :: nxyz_out(3)
  INTEGER :: dbscale, ixyz_db(1:dim)
  INTEGER :: inv_use_ghost ! flag for  get_active_line() set from i_coeff
integer :: jtmp !TEST
  nxyz_out(1:2) = mxyz(1:2)*2**(j_out-1)
  nxyz_out(3) = mxyz(3)*2**(jd*(j_out-1))


!TEST
IF( max_nxyz /= MAXVAL( nxyz_out ) ) THEN
 PAUSE
END IF


  dbscale = (2**(j_mx_db-j_out))
  line_u = 0.0_pr ! make sure the line array is zeroed out
  n_new_pts = 0 ! we will not add new db points from this routine
  
  !set whether to do inv transform with or without ghost points
  IF( i_coef == WLT_TRNS_INV )        inv_use_ghost = NO_GHOST_PTS
  IF( i_coef == WLT_TRNS_INV_wGHOST ) inv_use_ghost = GET_GHOST_PTS 

  ! Do real to wlt transform
  IF( i_coef == WLT_TRNS_FWD ) THEN

     ! NOTE FOR FUTURE PARALLELIZATION
     ! WE CAN GET ALL THE LINES IN THE 3 DIRECTIONS HERE. tHAT DISTRIBUTES
     ! ALL THE ACTIVE POINTS FOR THIS LEVEL TRANSFORM TO THE N-PROCESSORS.
     ! THEN BELOW BETWEEN CHANGING DIRECTIONS (DO idim = 1,dim) THE 
     ! PROCESSORS CAN EXCANGE THE ACTIVE NODES TO GET THE CORRECT LINES FOR THE
     ! NEXT DIRECTION. THIS IS ESSNETIALLY A SPARSE MATRIX TRANSPOSE OPERATION.
     ! LOOK AT HOW PARALLEL BLAIS ROUTINES DO THIS! dg 16/01/2004


     !
     !*********** transform in idim -direction *********************
     !       
     DO idim = 1,dim


        ! Get index of lines that we need to transform for this direction.
        ! Return lines and nlines as the number of active lines
        ! If lines is not allocated or it is not large enough
        ! it will be (re)allocated.
        ! This routine puts the result in the global array: lines_indx
        CALL get_active_lines_indx( idim, j)
!!$PRINT *, '##########'
!!$PRINT *, 'lines_inx for idim = ', idim
!!$DO ln = 1,nlines
!!$  PRINT *, ln , db(lines_indx(ln))%reg_grid_index 
!!$END DO
!!$PRINT *, '##########'

        !
        ! Do predict and then update for each active line.
        ! PARALLIZE this loop! such that nlines is broken accross 
        ! N processors
        DO ln = 1,nlines


!XX! PRINT *, ''
!XX! PRINT *, 'dbfwdidim, j',idim, j

          ! for now get one line at a time
           ! line is the actual data line, active points are the
           ! indices of the active collocation points 
           CALL get_active_line( idim, j+1, j_out, max_nxyz, mn_var, mx_var, &
                line_u, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even ,&
                j_above, n_j_above, NO_DELETE ,NO_GET_J_ABOVE , LINE_EVEN_ODD, NO_GHOST_PTS)   
!!$           IF( j == 3 ) PRINT *, 'n_active_pts_odd', n_active_pts_odd
!!$           IF( j == 3 ) PRINT *, 'active_pts_odd', active_pts_odd(1:n_active_pts_odd)
!!$           IF( j == 3 ) PRINT *, 'n_active_pts_even', n_active_pts_even
!!$           IF( j == 3 ) PRINT *, 'active_pts_even', active_pts_even(1:n_active_pts_even)


           !!CALL CPU_TIME (t0)
           ! do predict stage for odd points


           DO i=1,n_active_pts_odd
              indx_line = active_pts_odd(i)
!!$IF( indx_line > dbmax(idim) )THEN
!!$ PRINT *,' ERROR ERROR indx_line idim ',indx_line ,idim
!!$stop
!!$END IF
!ix_j = (indx_line+1)/2**(j_out-j)
!!ix_j = (indx_line+2**(j_out-j-1))/2**(j_out-j)
!PRINT *,' ix_j (2*ix_j-1)*2**(j_mx_db-1-j) indx_line indx_line*dbscale',&
!     ix_j , (indx_line+1)/2**(j_out-j), (2*ix_j-1)*2**(j_mx_db-1-j), indx_line, indx_line*dbscale

              ix_l=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_l ! # support points lower
              ix_h=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_h ! # support points higher 
              ix_j=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_j ! indx consecutive from 1 to max pts on this level 
!PRINT *,' (2*ix_j-1)*2**(j_mx_db-1-j) indx_line indx_line*dbscale',&
!     (2*ix_j-1)*2**(j_mx_db-1-j), indx_line, indx_line*dbscale

              c_predict(mn_var:mx_var) = 0.0_pr
              !fUTURE, this can be optimized by calculating all points that support each predicted point in the c_wlt_trns_aux _db() routine.

!              PRINT *,'odd indx_line line', indx_line, line_u(mn_var:mx_var,indx_line)
!!$IF( j == 3 ) THEN
!!$PRINT *, ' '
!!$PRINT *, 'indx_line, idim,j',indx_line, idim,j
!!$END IF
!!$IF( j == 3 ) PRINT *, 'ix_lh_db(indx_line, idim,j',ix_lh_db(indx_line, idim,j,type)
!PRINT *, 'ix_l',  ix_l
!PRINT *, 'ix_h',  ix_h
!PRINT *, 'ix_j',  ix_j
!ix_l=-3
!ix_h=2
!XX! PRINT *, 'oddfwd ix_l ix_h',  ix_l,ix_h
              DO ixpm = ix_l, ix_h
                 ii = (ix_j+ixpm)*2**(j_out-j)
                 !ii = indx_line+(1+2*ixpm)*2**(j_out-j-1)
                 ii = (1-prd(idim))*ii+prd(idim)*MOD(ii+9*nxyz_out(idim),nxyz_out(idim))
                 c_predict(mn_var:mx_var) = c_predict(mn_var:mx_var) + &
                      wgh_prdct_db(ixpm,indx_line*dbscale,j,type,idim) * line_u(mn_var:mx_var,ii)
!!$PRINT *,'dbixpm,indx_line,j,type,idim',ixpm,indx_line,j,type,idim
!!$WRITE(*,'("fwddbodd  ii ",I5.5 ," wgh_prdct ",e15.6,", line_u(indx)",e15.6 )')&
!!$     ii, wgh_prdct(ixpm,indx_line,j,type,idim), line_u(1,ii)

              END DO
              line_u(mn_var:mx_var,indx_line) = 0.5_pr*&
                   (line_u(mn_var:mx_var,indx_line) - c_predict(mn_var:mx_var))
!!$WRITE(*,'(" line_u(,",i3.3,") ", e15.6, " c_predict ", e15.6 )' ) &
!!$      indx_line, line_u(mn_var:mx_var,indx_line),c_predict(mn_var:mx_var)
!!$PRINT *, ' '

           END DO


           !$OMP END PARALLEL DO
           !!CALL CPU_TIME (t1)
           !!PRINT *, 'c_wlt_trns_aux fwd trns elapse time ODD,  j: ', t1-t0,  j
           !!CALL CPU_TIME (t0)
           !do update for even points
           !$OMP PARALLEL DO SHARED(lvxyz_even,nlvxyz_even,prd,dbmax,wrk) PRIVATE(i,ixyz,ixyz2,ix_l,ix_h,ixpm,ixyzp,c_predict)

           DO i=1,n_active_pts_even
              indx_line = active_pts_even(i)
              ix_l=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_l ! # support points lower
              ix_h=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_h ! # support points higher 
              ix_j=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_j ! indx consecutive from 1 to max pts on this lev
              c_predict(mn_var:mx_var) = 0.0_pr

 !             PRINT *,'even indx_line line', indx_line, line_u(mn_var:mx_var,indx_line)
!PRINT *, 'ix_l',  ix_l
!PRINT *, 'ix_h',  ix_h
!PRINT *, 'ix_j',  ix_j
!XX! PRINT *, 'evenfwd ix_l ix_h',  ix_l,ix_h
              DO ixpm = ix_l, ix_h
                 ii = (2*( ix_j+ixpm)+1)*2**(j_out-1-j)
                 ii = (1-prd(idim))*ii+prd(idim)*MOD(ii+9*nxyz_out(idim),nxyz_out(idim))
                 c_predict(mn_var:mx_var) = c_predict(mn_var:mx_var) + &
                      wgh_updt_db(ixpm,indx_line*dbscale,j,type,idim) * line_u(mn_var:mx_var,ii)

!!$WRITE(*,'("fwddbeven indx ",I3.3 ," wgh_upt ",e15.6,", line(indx)",e15.6 )')&
!!$     ii, wgh_updt(ixpm,indx_line,j,type,idim), line_u(mn_var:mx_var,ii)
              END DO
              line_u(mn_var:mx_var,indx_line) = line_u(mn_var:mx_var,indx_line) + &
                   c_predict(mn_var:mx_var)
!!$WRITE(*,'(" line(,",i3.3,") ", e15.6 , "c_predict ", e15.6 )' ) &
!!$      indx_line,line_u(mn_var:mx_var,indx_line),c_predict(mn_var:mx_var)
!!$PRINT *, ' '
           END DO

           !
           ! Put the transform result back into the data base
           ! 
           !
           CALL put_active_line( idim, j, j_out, max_nxyz, mn_var,mx_var, &
                line_u, UPDATE_U, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even, &
                j_above, n_j_above, new_pts, n_new_pts )   

        END DO
        !$OMP END PARALLEL DO
        !!CALL CPU_TIME (t1)
        !!PRINT *, 'c_wlt_trns_aux fwd trns elapse time EVEN,  j: ', t1-t0,  j 
     END DO

  ELSE IF (i_coef < 0) THEN ! Do wlt to real transform
     !!CALL CPU_TIME (t0)

     DO idim = dim,1,-1
!XX! PRINT *, '%%%%dbinv dim ,j  ', idim,j 

        ! Get index of lines that we need to transform for this direction.
        ! Return lines and nlines as the number of active lines
        ! If lines is not allocated or it is not large enough
        ! it will be (re)allocated.
        ! This routine puts the result in the global array: lines_indx
        CALL get_active_lines_indx( idim, j)

!XX! PRINT*,'Get Lines ' 
!XX! DO ln = 1,nlines
!XX!    PRINT *,'  ln, lines_indx(ln,:)', ln, lines_indx(ln,:)
!XX! END DO
!XX! PRINT *,'  '

        !
        ! Do predict and then update for each active line.
        ! PARALLIZE this loop! such that nlines is broken accross 
        ! N processors
        DO ln = 1,nlines

!PRINT *, ''
!PRINT *, 'dbidim, j',idim, j

           ! for now get one line at a time
           ! line is the actual data line, active points are the
           ! indices of the active collocation points 
           ! (get deleted points in the line (but not in the list of odd/even points
           ! to act on)
!!THIS J MAY HAVE TO BE J+1 CHECK IT....
           CALL get_active_line( idim, j+1, j_out, max_nxyz, mn_var,mx_var, &
                line_u, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even , &
                j_above, n_j_above, GET_DEL_PTS,NO_GET_J_ABOVE, LINE_EVEN_ODD, inv_use_ghost)  

       !XX! PRINT *, '  j+1, j_out, max_nxyz,', j+1, j_out, max_nxyz
            !PRINT *, 'active_pts_odd', active_pts_odd(1:n_active_pts_odd)
           !PRINT *, 'n_active_pts_even', n_active_pts_even
           !PRINT *, 'active_pts_even', active_pts_even(1:n_active_pts_even)

           !!CALL CPU_TIME (t0)

		   ixyz_db = lines_indx(ln,:)

		   !*****************************************
		   ! Zero out ghost points 
		   ! This logic does rezero ghost points multiple time before they are used.
		   ! but it seems not to be a problem and it is cheaper than more logic. DG
		   !
		   IF(  i_coef == WLT_TRNS_INV_wGHOST ) THEN !idim == dim .AND. 
			   DO i=1,n_active_pts_odd
				  indx_line = active_pts_odd(i)
				  ixyz_db(idim) = indx_line * dbscale 

				  IF( BTEST(line_flags(indx_line), GHOST )  .AND.  &
					(idim==dim .OR. MAXVAL(lvl_db( ixyz_db(idim+1:dim))) < j ) ) THEN

!!IF( MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) /= 99999999.0_pr ) THEN
!!		PRINT *,' aaerror odd in zeroing ghost j lvl ixyz_db,idim', j,  &
!!			lvl_db( ixyz_db(1)),&
!!            lvl_db( ixyz_db(2)),&
!!			lvl_db( ixyz_db(3)),ixyz_db,idim ,MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) !MAXVAL(lvl_db( ixyz_db(idim+1:dim))) !,lvl_db( ixyz_db(idim+1:dim)),ixyz_db(idim+1:dim)
!else

!	PRINT *,' odd zeroing ghost j lvl ixyz_db,idim', j,  &
!			lvl_db( ixyz_db(1)),&
!            lvl_db( ixyz_db(2)),&
!			lvl_db( ixyz_db(3)),ixyz_db,idim,MAXVAL(ABS(line_u(mn_var:mx_var,indx_line)))
!!END IF
				     
					 !IF( ixyz_db(1) == 0 .AND. ixyz_db(2) == 12 .AND. ixyz_db(3) == 4 ) THEN
					 !   PRINT *,'test'
					 !END IF
					 line_u(mn_var:mx_var,indx_line) = 0.0_pr

                  ENDIF

				    

			   END DO 
!IF( .false.) THEN
			   DO i=1,n_active_pts_even
				  indx_line = active_pts_even(i)
				  ixyz_db(idim) = indx_line * dbscale 

				  IF( BTEST(line_flags(indx_line), GHOST )  .AND. &
					 MAXVAL(lvl_db(ixyz_db(1:idim))) == j+1  .AND.  &
					 (idim==dim .OR. MAXVAL(lvl_db( ixyz_db(idim+1:dim))) < j ) ) THEN

!!IF( MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) /= 99999999.0_pr ) THEN
!!		PRINT *,' aaerror even in zeroing ghost j lvl ixyz_db,idim', j,  &
!!			lvl_db( ixyz_db(1)),&
!!            lvl_db( ixyz_db(2)),&
!!			lvl_db( ixyz_db(3)),ixyz_db,idim,MAXVAL(ABS(line_u(mn_var:mx_var,indx_line)))
!!ENDIF

				     line_u(mn_var:mx_var,indx_line) = 0.0_pr
				     
                  END IF

			   END DO 
            END IF ! i_coef == WLT_TRNS_INV_wGHOST
!END IF


!TESTTEST
!IF(.FALSE.) THEN
!			   DO i=1,n_active_pts_odd
!				  indx_line = active_pts_odd(i)
!				  ixyz_db(idim) = indx_line * dbscale 
!						IF( BTEST(line_flags(indx_line), GHOST ) .and. MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) == 99999999.0_pr ) THEN
!							PRINT *,' aaerror odd didnt zero ghost j lvl ixyz_db idim ', j,  &
!								lvl_db( ixyz_db(1)),&
!								lvl_db( ixyz_db(2)),&
!								lvl_db( ixyz_db(3)),ixyz_db, idim 
!						END IF
!			   END DO
!IF(.FALSE.) THEN
!			   DO i=1,n_active_pts_even
!				  indx_line = active_pts_even(i)
!				  ixyz_db(idim) = indx_line * dbscale 
!						IF( BTEST(line_flags(indx_line), GHOST ) .and. MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) == 99999999.0_pr ) THEN
!							PRINT *,' aaerror even didnt zero ghost j lvl ixyz_db idim ', j,  &
!								lvl_db( ixyz_db(1)),&
!								lvl_db( ixyz_db(2)),&
!								lvl_db( ixyz_db(3)),ixyz_db, idim 
!						END IF
!				END DO
!
!END IF

					!IF( MINVAL(lvl_db(ixyz_db(1:dim-1)) < j   ) THEN

					!IF( MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) /= 9999999999.0_pr ) THEN
					!	PRINT *,' aaerror in zeroing ghost j lvl ixyz_db', j,  &
				!			lvl_db( ixyz_db(1)),&
                !            lvl_db( ixyz_db(2)),&
				!			lvl_db( ixyz_db(3)),ixyz_db
				!	ENDIF
				!		line_u(mn_var:mx_var,indx_line) = 0.0_pr
!
!				  ELSE IF( MAXVAL(ABS(line_u(mn_var:mx_var,indx_line))) == 9999999999.0_pr ) THEN
!						PRINT *,' aaerror didnt zero ghost j lvl ixyz_db dim ', j,  &
!							lvl_db( ixyz_db(1)),&
 !                           lvl_db( ixyz_db(2)),&
!							lvl_db( ixyz_db(3)),ixyz_db, db( ixyz_db(1), ixyz_db(2),dim 
!				  END IF
			
           !do update for even points

           DO i=1,n_active_pts_even
             indx_line = active_pts_even(i)
 
!XX!  ixyz_loc = lines_indx(ln,:)/dbscale !conv global to local
!XX!  ixyz_loc(idim) = indx_line
!XX!  PRINT *,'Do inv pt even = ', ixyz_loc
!XX!  IF(   ixyz_loc(1) == 2 .and. ixyz_loc(2) == 2 .and. ixyz_loc(3) == 2  ) THEN !pt 0 0 0
!XX!     PRINT *,'QXQX'
!XX!  END IF
              ix_l=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_l ! # support points lower
              ix_h=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_h ! # support points higher 
              ix_j=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_j ! indx consecutive from 1 to max pts on this lev
              c_predict(mn_var:mx_var) = 0.0_pr
!XX! PRINT *, 'even ix_l ix_h',  ix_l,ix_h
!XX! IF( idim == 2 .and. j == 1 .and. ixyz_loc(1) == 0 .and. ixyz_loc(2) == 0 .and. ixyz_loc(3) == 4 ) THEN
!XX!   PRINT *,'HERE'
!XX! END IF
             DO ixpm = ix_l, ix_h
                 ii = (2*(ix_j+ixpm)+1)*2**(j_out-1-j)
                 ii = (1-prd(idim))*ii+prd(idim)*MOD(ii+9*nxyz_out(idim),nxyz_out(idim))
                 c_predict(mn_var:mx_var) = c_predict(mn_var:mx_var) + &
                      wgh_updt_db(ixpm,indx_line*dbscale,j,type,idim) * line_u(mn_var:mx_var,ii)
!XX! WRITE(*,'("invdbeven , ii ",I3.3 ," wgh_upt ",e15.6,", line_u(indx_line)",e20.10 )')&
!XX!      ii, wgh_updt_db(ixpm,indx_line,j,type,idim), line_u(1,ii)
!XX! IF( ABS(line_u(1,ii)) > .0000001 ) PRINT *,'XCXC'
              END DO

!test
!!$ixyz = lines_indx(ln,:)
!!$ixyz(idim) = indx_line
!!$IF( idim ==3  ) PRINT *, '!#!c_wlt_trns_aux_db inv ixyz, wrk(ixyz), new wrk(ixyz) ',&
!!$     ixyz,line_u(1,indx_line),line_u(1,indx_line) - &
!!$                   c_predict(1)
!end test

              line_u(mn_var:mx_var,indx_line) = line_u(mn_var:mx_var,indx_line) - &
                   c_predict(mn_var:mx_var)
!XX! WRITE(*,'(" line_u(,",i3.3,") ", e15.6 , "c_predict ", e15.6 )' ) &
!XX!       indx_line,line_u(1,indx_line),c_predict(1)
!XX! IF( line_u(1,indx_line) > .0000001 ) PRINT *,'XCXC'
!XX! PRINT *, ' '
           END DO

           ! do predict stage for odd points

           DO i=1,n_active_pts_odd
              indx_line = active_pts_odd(i)
 !XX!  ixyz_loc = lines_indx(ln,:)/dbscale !conv global to local ! test
 !XX! ixyz_loc(idim) = indx_line !test
 !XX! PRINT *,'Do inv pt odd = ', ixyz_loc
 !XX! IF(   ixyz_loc(1) == 2 .and. ixyz_loc(2) == 2 .and. ixyz_loc(3) == 2  ) THEN !pt 0 0 0
 !XX!   PRINT *,'QXQX'
 !XX! 
 !XX! END IF
              ix_l=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_l ! # support points lower
              ix_h=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_h ! # support points higher 
              ix_j=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_j ! indx consecutive from 1 to max pts on this level 
              c_predict(mn_var:mx_var) = 0.0_pr
              !fUTURE, this can be optimized by calculating all points that support each predicted point in the c_wlt_trns_aux _db() routine.
!XX!  PRINT *, 'odd ix_l ix_h',  ix_l,ix_h

!PRINT *, 'ix_j',  ix_j
             DO ixpm = ix_l, ix_h
                 ii = (ix_j+ixpm)*2**(j_out-j)
                 ii = (1-prd(idim))*ii+prd(idim)*MOD(ii+9*nxyz_out(idim),nxyz_out(idim))
                 c_predict(mn_var:mx_var) = c_predict(mn_var:mx_var) + &
                      wgh_prdct_db(ixpm,indx_line*dbscale,j,type,idim) * line_u(mn_var:mx_var,ii)
!XX! WRITE(*,'("invdbodd  indx ",I3.3 ," wgh_prdct ",e15.6,", line_u(indx)",e15.6 )')&
!XX!       ii, wgh_prdct_db(ixpm,indx_line,j,type,idim), line_u(1,ii)
              END DO
!test
!!$ixyz = lines_indx(ln,:)
!!$ixyz(idim) = indx_line
!!$IF( idim ==3  ) PRINT *, '!##!c_wlt_trns_aux_db inv ixyz, wrk(ixyz), new wrk(ixyz) ',&
!!$     ixyz,2.0_pr*line_u(mn_var:mx_var,indx_line) &
!!$                   + c_predict(mn_var:mx_var)
!end test

              line_u(mn_var:mx_var,indx_line) = 2.0_pr*line_u(mn_var:mx_var,indx_line) &
                   + c_predict(mn_var:mx_var)
!XX! WRITE(*,'(" line_u(,",i3.3,") ", e15.6, " c_predict ", e15.6 )' ) &
 !XX!      indx_line, line_u(1,indx_line),c_predict(1)
!XX!  IF( ABS(line_u(1,indx_line)) > .0000001 ) PRINT *,'XCXC'
!XX!  PRINT *, ' '
          END DO

           !
           ! Put the transform result back into the data base
           ! n_new_pts = 0 so j_out will not be changed in this routine
           !
           CALL put_active_line( idim, j, j_out, max_nxyz, mn_var,mx_var, &
                line_u, UPDATE_U,line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even, &
                j_above, n_j_above, new_pts, n_new_pts )   


        END DO

     END DO
     !! CALL CPU_TIME (t1)
     !!PRINT *, 'c_wlt_trns_aux inv trns elapse time,  j: ', t1-t0,  j 


  ELSE
     print *,'ERROR, c_wlt_trns_aux_db() called with i_coeff = ', i_coef
     print *,'ERROR  Correct values are 1 -fwd trns or -1 inv trns. Exiting ....'
     stop
  ENDIF
 !XX! PRINT *,'LEAVING Entering c_wlt_trns_aux'


END SUBROUTINE c_wlt_trns_aux_db



!
!************ Calculating Adjacent wavelets ***************************
!
! This routine makes adjacent points true on the i_c logical mask
! 
! leps  - theshold
! nwlt - number of wavalets
! ij_adj(-1,0,1)   - Number of adjacent wavelets to retain in level below, current, and above 
! adj_type(-1,0,1) - for level below,current,above (0 - less conservative, 1 - more conservative)
! j_in             - j_lev, the current max level when called
! j_out            - j_out is the new j_lev if it changed during this call
! j_mn             - All pts retained on levels jmn and below
! j_mx             - j_mx The highest level allowed for this run
!
!
! 
SUBROUTINE db_adjacent_wlt ( leps, scl, &
     l_n_var_adapt, l_n_var_adapt_index,  ij_adj, adj_type, &
     j_out, j_mn, j_mx,nxyz_out)
  USE precision
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT (IN) ::  j_mn, j_mx

  INTEGER, INTENT (INOUT) :: j_out
  INTEGER, DIMENSION (-1:1) :: ij_adj, adj_type
  INTEGER, DIMENSION(3), INTENT (INOUT) :: nxyz_out
  !  INTEGER :: inum,idenom,j,ij_step
  INTEGER :: i, ie
  INTEGER :: ix_l,ix_h!,iy_l,iy_h,iz_l,iz_h
  !  INTEGER :: lx,lxh,ly,lyh,lz,lzh
  !  INTEGER :: ix_shift,iy_shift,iz_shift
  !  INTEGER :: ix,iy,iz
  !  INTEGER :: jx,jy,jz
  INTEGER :: ixyz_db(3), ixyz_loc(3)
  INTEGER :: idim, ipm,ixp, ln,j, j_out_new, j_in
  INTEGER :: j_adj,ij_step, i_l,i_h
  REAL (pr), DIMENSION (1:n_var), INTENT (IN) :: scl
  REAL (pr), INTENT (IN) :: leps
  REAL (pr):: eps_bnd, epsh
  LOGICAL :: check
  LOGICAL , INTENT (IN) :: l_n_var_adapt(1:n_var)
  INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:n_var)
  ! arguments for db routines (have to allocate these....
  INTEGER :: n_active_pts_odd,n_active_pts_even, n_new_pts, n_j_above
  INTEGER :: indx_line !index into current line being processed
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: active_pts_odd
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: active_pts_even
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: j_above
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: new_pts
  REAL(pr),ALLOCATABLE ,DIMENSION(:,:) :: line_u
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: line_flags
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: line_deriv_lev
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: line_flat_indx
  TYPE (grid_pt_ptr) ,ALLOCATABLE  ,DIMENSION(:)  :: line_ptrs
  LOGICAL significant
  INTEGER :: max_l_n_var_adapt
  INTEGER :: nxyz_out_new(3)
  INTEGER :: iidim, iiidim
  INTEGER :: db_scale !scaleing from local to database indexing
!  INTEGER :: min_l_n_var_adapt! defined somewhere?  max_l_n_var_adapt
  INTEGER :: ixyztmp(3), n_del !test only

  INTEGER ::ix,iy,iz ,tmp, n_sig !test

  db_nwlt_new =0
  
 n_active_pts_odd =0
 n_active_pts_even=0
 n_new_pts=0
 n_j_above=0

 PRINT *,'Entering db_adjacent_wlt(), db_nwlt_new = ', db_nwlt_new, j_mn,j_mx,j_out_new,nxyz_out

  j_in = j_out !save input value of j_out
  !
  ! Find significant. Look at levels up to j_in
  !
  nxyz_out_new(1:2) = mxyz(1:2)*2**(j_in-1)
  nxyz_out_new(3) = mxyz(3)*2**(jd*(j_in-1))

  db_scale = (2**(j_mx_db-j_in))

  ! find highest/lowest TRUE index of l_n_var_adapt
  ! do this once in setup_pde ??
  !!max_l_n_var_adapt = 1
  !!DO WHILE ( l_n_var_adapt(max_l_n_var_adapt ) )
  !!   max_l_n_var_adapt = max_l_n_var_adapt + 1
  !!END DO
  !!max_l_n_var_adapt = max_l_n_var_adapt - 1
  !!min_l_n_var_adapt = 1
  !!DO WHILE ( .NOT. l_n_var_adapt(max_l_n_var_adapt ) )
  !!   min_l_n_var_adapt = min_l_n_var_adapt + 1
  !!END DO
  !min_l_n_var_adapt = min_l_n_var_adapt - 1

  ! allocate the arrays used in db access routines
  ALLOCATE( active_pts_odd(MAXVAL(nxyz_out_new)+1)  )
  ALLOCATE( active_pts_even(MAXVAL(nxyz_out_new)+1) )
  ALLOCATE( j_above(MAXVAL(nxyz_out_new)+1) )
  ALLOCATE( new_pts(MAXVAL(nxyz_out_new)+1)       )
  ALLOCATE( line_u(1:n_var ,0:MAXVAL(nxyz_out_new))  )
  ALLOCATE( line_flags(0:MAXVAL(nxyz_out_new))    )
  ALLOCATE( line_ptrs(0:MAXVAL(nxyz_out_new))     )
  ALLOCATE( line_deriv_lev(0:MAXVAL(nxyz_out_new)) )
  ALLOCATE( line_flat_indx(0:MAXVAL(nxyz_out_new)) )


  line_u = 0.0_pr ! make sure the line array is zeroed out
  line_flags = 0  ! zero flags

  n_sig = 0

  

  n_del = 0 !number being deleted

   !
   ! LOOK FOR POINTS THAT ARE NO LONGER SIGNIFICANT
   !
 

   idim = 1
   j_out_new = 1 ! j_mn !set j_in_new to lowest possible level

  CALL get_active_lines_indx( idim, j_in)
       
	       
  DO ln = 1,nlines
   n_new_pts = 0

!
!  get all active pts on this line
!  
!
  CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_in  ,MAXVAL(nxyz_out_new),  &
     1, n_var , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts_even, n_active_pts_even, GET_GHOST_PTS  )  
	 
  ixyz_db(:) = lines_indx(ln,:)
  ixyz_loc(:) = ixyz_db(:) /db_scale 

   !
   ! Mark significant points only in idim ==1 direction
   ! for even points
   !



              !XX! PRINT *,'n_active_pts_even dim ==1,j ', n_active_pts_even,j
              DO i=1,n_active_pts_even
                 indx_line = active_pts_even(i)
                 ixyz_loc(idim) = indx_line
                 ixyz_db(idim)  = ixyz_loc(idim) * db_scale 


				 !Clear GHOST flag.
				 IF(  BTEST(line_flags(indx_line), GHOST ) ) THEN
					line_flags(indx_line) = IBCLR( line_flags(indx_line), GHOST )
					

!IF( db_find_lvl_3d(ixyz_db) <=  j_mn ) THEN
!  PRINT *,'ERROR ghost db_find_lvl_3d(ixyz_db) <=  j_mn in db_adj, ixyz_db',ixyz_db 
!  stop
!END IF

						!line_flags(indx_line) = IBCLR( line_flags(indx_line), ACTIVE )
!IF( line_flags(indx_line) /= 0 ) THEN
!    IF( BTEST(line_flags(indx_line), BND)  ) THEN
!		PRINT *,'ghost check ixyz_db line_flags(indx_line) ', ixyz_db, char_flags(line_flags(indx_line))
!		stop
!	END IF
!END IF
					!TEST	line_flags(indx_line) = IBSET( line_flags(indx_line) , DELETE ) 

					!need to clear value at old ghost pt.

                    !TSTNOZERO line_u(min_l_n_var_adapt:max_l_n_var_adapt,indx_line) = 0.0_pr 
					              
					db_ghost = db_ghost -1 
                 ELSE
                 !FIND SIGNIFICANT
                 !IF( idim ==1 ) THEN
!!$PRINT *,' db_find_lvl_3d(ixyz),  j_mn', db_find_lvl_3d(ixyz),  j_mn
!IF( ixyz_db(1) == 1 .AND. ixyz_db(2) == 1 .AND. ixyz_db(3) == 1 ) THEN
!   PRINT *,' pt 111 '
!END IF
                    !IF( db_find_lvl_3d(ixyz_db)>  j_mn ) THEN ! limit to j_mn and above (USE ARG TO GET LINES!!)
                       ! find points that are currently active on level
                       ! j_mn +1 to j_in_new, If there are >= eps then we retain them
                       ! if they are < eps we markt them for possible future deletion
                       significant = .FALSE.
                       DO ie=1,n_var

                          IF( l_n_var_adapt(ie) )THEN
                             

                             IF( ( ABS( line_u(l_n_var_adapt_index(ie),indx_line) ) >= &
                                  leps*scl(ie)) )THEN
                                significant = .TRUE.
								j_out_new = MAX(j_out_new, MAXVAL(lvl_db(ixyz_db(1:dim)))) !track current highest level
!								j_out_new = MAX(j_out_new, db_find_lvl_3d(ixyz_db)) !track current highest level
                                !XX!PRINT *,'significant even ixyz_loc, ixyz_db , lvl',ixyz_loc, ixyz_db, lvl_db(ixyz_db(1)),&
                                !XX!     lvl_db(ixyz_db(2)),lvl_db(ixyz_db(3))
                                exit
                             END IF
                          END IF
                       END DO

                       IF( significant )THEN
						  n_sig = n_sig+1
						  line_flags(indx_line) = &
                               IBSET( line_flags(indx_line) , SIG_FLAG ) 
                          db_nwlt_new = db_nwlt_new +1 
!IF( BTEST(line_flags(indx_line),DELETE ) ) THEN
!  stop
!END IF
!PRINT *, ixyz_loc , line_u(l_n_var_adapt_index(ie),indx_line), ie, ' ln'

                       ELSE IF( MAXVAL(lvl_db(ixyz_db(1:dim)))>  j_mn .AND. &
!                       ELSE IF( db_find_lvl_3d(ixyz_db)>  j_mn .AND. &
						IBITS(line_flags(indx_line),ADJACENT_X,ADJACENT_X+dim-1 ) ==0 )THEN
						!.AND. &
						!BTEST(line_flags(indx_line), ACTIVE ) ) THEN
!WHYWHY did I add this check for active???
                          line_flags(indx_line) = &
                               IBSET( line_flags(indx_line) , DELETE )                 
                          line_flags(indx_line) = &
                               IBCLR( line_flags(indx_line) , ACTIVE )
                          n_del = n_del +1!test

!PRINT *,'del sig pt ixyz_db flags lvl 3d', ixyz_db ,char_flags(line_flags(ixp)),db_find_lvl_3d(ixyz_db) 

                          !XX! PRINT *,'Mark Del,ixyz_loc , ixyz_db ,flags =',  ixyz_loc, ixyz_db ,char_flags(line_flags(indx_line) )
                       END IF
				END IF
                    !update_gridEND IF
                 !END IF !IF( idim ==1 ) THEN
              END DO
           

	       !
		   ! Put active line back into db
		   ! we at level j_in and we will only update flags int he db here
		   !
		   CALL put_active_line( idim, j_in, j_in, MAXVAL(nxyz_out_new),  1, n_var, &
                line_u, UPDATE_U, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even, &
                j_above, n_j_above, new_pts, n_new_pts )   
  END DO ! ln = 1,nlines

  !      END IF ! END LOOK FOR SIGNIFICANT

PRINT *,' After db_significant, j_out_new = ', j_out_new
PRINT *,' After db_significant, n_sig = ', n_sig

PRINT *,' After db_significant, db_ghost = ', db_ghost
PRINT *,' After db_significant, n_del = ', n_del


    ! deallocate arrays not needed anymore
	DEALLOCATE( line_deriv_lev  )
	DEALLOCATE( line_flat_indx       )
	
	  !
  ! Find adjacent wlts 
  !
 
  ! set level one more then current max significant level  
  ! (j_out_new) 
  !
  j_out = MIN(j_out_new+1,j_mx_db)
  !do this below. j_out = MAX(j_out,j_mn-1) 

  IF( j_out /= j_in) THEN

	nxyz_out_new(1:2) = mxyz(1:2)*2**(j_out-1)
	nxyz_out_new(3) = mxyz(3)*2**(jd*(j_out-1))

	db_scale = (2**(j_mx_db-j_out))

	! re-allocate the arrays used in db access routines
	DEALLOCATE( active_pts_odd  )
	DEALLOCATE( active_pts_even )
	DEALLOCATE( j_above         )
	DEALLOCATE( new_pts         )
	DEALLOCATE( line_u          )
	DEALLOCATE( line_flags      )
	DEALLOCATE( line_ptrs       )


	ALLOCATE( active_pts_odd(MAXVAL(nxyz_out_new)+1)  )
	ALLOCATE( active_pts_even(MAXVAL(nxyz_out_new)+1) )
	ALLOCATE( j_above(MAXVAL(nxyz_out_new)+1) )
	ALLOCATE( new_pts(MAXVAL(nxyz_out_new)+1)       )
	ALLOCATE( line_u(1:n_var ,0:MAXVAL(nxyz_out_new))  ) !we use ignore_u for this second part
	ALLOCATE( line_flags(0:MAXVAL(nxyz_out_new))    )
	ALLOCATE( line_ptrs(0:MAXVAL(nxyz_out_new))     )


 END IF !IF( j_out /= j_out_new )

 ! here j_out_new is the max significant level
 ! j_out is one more than the max significant level (if < <= j_mx) to allow for possible
 ! addition of adjacent points in then level above.

PRINT *,' Begin db_adj, j_out_new = ', j_out_new


  !
  ! We loop from j_out to j_mn-1 
  ! or in the case of conservative we loop over level j_out also
  !
  DO j=MIN(j_mx_db,j_out+adj_type(0)),j_mn-1,-1 ! j_lev -> j_mn (TESTING IF THIS SHOULD BE j_mn-1 or J_MN ..)

     DO idim =1,dim
        CALL get_active_lines_indx( idim, j-1) !changed from j-1 (I think this should be j )
        !XX! PRINT *,'#### j, idim, nlines', j,idim,nlines
        !XX! DO ln = 1,nlines
        !XX!    PRINT *,'# lines_indx(',ln,',:) ',lines_indx(ln,:) 
        !XX! END DO
        DO ln = 1,nlines
           n_new_pts = 0

           ! get one line at a time
           ! line is the actual data line, active points are the
           ! indices of the active collocation points 
           ! we get all variable from 1:Nparam_var and then use the 
           ! logical array:  l_n_var_adapt_index(: ) to decide which
           ! variables we will adapt to.

           CALL get_active_line( idim, j, j_out  ,MAXVAL(nxyz_out_new),  &
                1, n_var, &
                line_u, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even ,  &
                j_above, n_j_above, GET_DEL_INLST ,GET_ABOVE_PTS , LINE_EVEN_ODD , NO_GHOST_PTS)    


           ixyz_db(:) = lines_indx(ln,:)
           ixyz_loc(:) = ixyz_db(:) /db_scale

           ! we do this for the even points if atleast one of the other idim directions
           ! is at level j (ie all the points are associated with this level so we need
           ! to do adjacent zone for them at this level.
           !
           iidim = MOD(idim,3)+1
           iiidim = MOD(idim+1,3)+1

!!$           PRINT *,'ixyz ', ixyz 
!!$          PRINT *,'even adj zone, idim, iidim,iiidim,j,lvl_db(ixyz(iidim)) lvl_db(ixyz(iiidim))', &
!!$                idim, iidim,iiidim, j,lvl_db(ixyz(iidim)) ,lvl_db(ixyz(iiidim))

!           IF( lvl_db(ixyz_db(iidim)) >= j .OR. &
!                lvl_db(ixyz_db(iiidim)) >= j ) THEN



!ONLY LOOK FOR ADJACENT AROUND POINTS OF LEVEL >=  J_MN -1 

           ! Find adjacent points EVEN
           IF( lvl_db(ixyz_db(iidim)) >= j .OR. &
                lvl_db(ixyz_db(iiidim)) >= j ) THEN

              !XX! PRINT *,'n_active_pts_even dim ==1,j ', n_active_pts_even,j
              DO i=1,n_active_pts_even
                 indx_line = active_pts_even(i)
                 ixyz_loc(idim) = indx_line
                 ixyz_db(idim)  = ixyz_loc(idim) * db_scale
                 !
                 ! Find adjacent points
                 !
IF(  BTEST(line_flags(indx_line), GHOST ) ) THEN
  PRINT *,'ERROR Ghost in adj loop'
   stop
END IF

                 ! we process this point if it is active or in the case of 
                 ! conservative adjacent zone (adj_type(0) == 1)we process this point if
                 ! active or it was flaged as an adjacent zone coeff in any previous
                 ! direction sweep.


                 IF(  BTEST(line_flags(indx_line), SIG_FLAG ) .OR. &
                      ( adj_type(0) == 1 .AND. &
                      IBITS(line_flags(indx_line),ADJACENT_X,ADJACENT_X+idim-1 )>0) &
                      ) THEN
                    !XX!PRINT *,'evencheck active pt ixyz_db,indx_line,j , lvl_db pp', ixyz_db,indx_line,&
                     !XX!    j , lvl_db(indx_line),char_flags(line_flags(indx_line))
                    DO j_adj=0,0 !CURRENT + FINER LEVEL
                       ij_step    = MIN(MAX(1,2**(j_out-(j)-j_adj)),2**(j_out-1))
                       !PRINT *,'evenlook at ,ixyz_loc, j_adj,ij_step, j  = ',ixyz_loc, j_adj, ij_step,j
                       !XX!PRINT *,'evenlook at ,ixyz_db, j_adj,ij_step, j  = ',ixyz_db, j_adj, ij_step,j
                       !MAX ensures it does not go above j_out, index is integer)
                       i_l = ixyz_loc(idim)-ij_adj(j_adj)*ij_step
                       i_h = ixyz_loc(idim)+ij_adj(j_adj)*ij_step
                       ! account for boundary in periodic or non-periodic case
                       i_l = (1-prd(idim))*MAX(0,i_l                ) + prd(idim)*i_l
                       i_h = (1-prd(idim))*MIN(  i_h, nxyz_out_new(idim)) + prd(idim)*i_h
                       DO ipm = i_l, i_h, ij_step
                          ixp =(1-prd(idim))*ipm + prd(idim)* &
                               MOD(ipm+9*nxyz_out_new(idim),nxyz_out_new(idim))

!IF( BTEST(line_flags(ixp), 8 ) )THEN !TEST
!   print *,'flag 8', char_flags(line_flags(ixp) )
!end if

IF( ixp /= ixyz_loc(idim) ) THEN

                          ixyztmp=ixyz_db
                          ixyztmp(idim) = ixp*db_scale 
                          !XX! PRINT *,'evenline ixyztmp, ixp = ',ixyztmp, ixp, char_flags(line_flags(ixp) )
                          !
                          ! if this point was not active (or already added as an adjacent)
                          ! then put it on new points list.
                          ! check flag bits ACTIVE, ADJACENT_X,ADJACENT_Y,ADJACENT_Z
                          ! we check the delete bit to see if this point is still physically in the db
!PRINT *,'lookadj even pt ixyz_db flags ', ixyztmp ,char_flags(line_flags(ixp))
                          IF(  IBITS(line_flags(ixp), ACTIVE, SIG_FLAG+1) == 0 .AND. &
                               .NOT. BTEST(line_flags(ixp), DELETE ) ) THEN
                             !line_flags(ixp)= IBSET( 0 , ADJACENT_X+idim-1 )
                             n_new_pts = n_new_pts +1
                             new_pts(n_new_pts) = ixp
                             n_sig = n_sig +1 !we increment counter!test
							 db_nwlt_new = db_nwlt_new +1!test

                             !XX!PRINT *,'evenn_new_pt,ixyztmp,idim,flags =',  ixyztmp,idim,char_flags(line_flags(ixp) )
                             !XX!PRINT *,'evenn_new_ptXdb_find_lvl_3d(ixyztmp) ',db_find_lvl_3d(ixyztmp)
                             !
                             ! keep track whether we add any points on the j_out level
                             !
                             j_out_new = MAX(j_out_new,MAXVAL(lvl_db(ixyztmp(1:dim))) )
!                             j_out_new = MAX(j_out_new,db_find_lvl_3d(ixyztmp) )
                          END IF
                          line_flags(ixp)= IBSET( line_flags(ixp), ADJACENT_X+idim-1 )
                          IF(BTEST(line_flags(ixp), DELETE ) ) THEN
							 n_del = n_del -1!test
                             n_sig = n_sig +1 !we increment counter!test
							 db_nwlt_new = db_nwlt_new +1!test
						  END IF

                          line_flags(ixp) = IBCLR( line_flags(ixp) , DELETE)
!PRINT *,'Add adj even pt ixyz_db idim, flags ', ixyztmp ,idim ,char_flags(line_flags(ixp))

                          !XX! PRINT *,'even after IF( IBITS char_flags(line_flags(ixp)', char_flags(line_flags(ixp) )
                          !i_c(ixyzp(1),ixyzp(2),ixyzp(3),idim)=.TRUE.
                          ! last index (bit in your case) index indicates 
                          !                      0   - for significant point
                          !                      1:3 - for appropriate directions
END IF
                       END DO
                    END DO ! DO j_adj=0,1 !CURRENT + FINER LEVEL
                 END IF !end find adjacent

              END DO !DO i=1,n_active_pts_even
           END IF! Find adjacent points EVEN

           !XX! PRINT *,'adjloop n_active_pts_odd idim ', n_active_pts_odd, idim



           ! Find adjacent points odd
           DO i=1,n_active_pts_odd
              indx_line = active_pts_odd(i)

              ixyz_loc(idim) = indx_line
              ixyz_db(idim)  = ixyz_loc(idim) * db_scale 

              !
              ! Find adjacent points
              !
IF(  BTEST(line_flags(indx_line), GHOST ) ) THEN
  PRINT *,'ERROR Ghost in adj loop'
END IF

              ! we process this point if it is active or in the case of 
              ! conservative adjacent zone (adj_type(0) == 1)we process this point if
              ! active or it was flaged as an adjacent zone coeff in any previous
              ! direction sweep.
              !!IF(db_find_lvl_3d(ixyz)==j) then
              IF(  BTEST(line_flags(indx_line), SIG_FLAG ) .OR. &
                   ( adj_type(0) == 1 .AND. &
                   IBITS(line_flags(indx_line),ADJACENT_X,ADJACENT_X+idim-1 )>0) &
                   ) THEN
                 !XX! PRINT *,'check active pt ixyz_db, indx_line,j , lvl_db pp', ixyz_db,indx_line,j ,&
                 !XX!      lvl_db(indx_line),char_flags(line_flags(indx_line))
                 DO j_adj=0,MIN(1,j_mx_db-j) !CURRENT + FINER LEVEL

                    ij_step    = MIN(MAX(1,2**(j_out-(j)-j_adj)),2**(j_out-1))

                    
                    !XX! PRINT *,'oddlook at ,ixyz_db, j_adj,ij_step, j  = ',ixyz_db, j_adj, ij_step,j
                    !MAX ensures it does not go above j_out, index is integer)

                    i_l = ixyz_loc(idim)-ij_adj(j_adj)*ij_step
                    i_h = ixyz_loc(idim)+ij_adj(j_adj)*ij_step
                    ! account for boundary in periodic or non-periodic case
                    i_l = (1-prd(idim))*MAX(0,i_l                ) + prd(idim)*i_l
                    i_h = (1-prd(idim))*MIN(  i_h, nxyz_out_new(idim)) + prd(idim)*i_h
                    DO ipm = i_l, i_h, ij_step
                       ixp =(1-prd(idim))*ipm + prd(idim)* &
                            MOD(ipm+9*nxyz_out_new(idim),nxyz_out_new(idim))
!IF( BTEST(line_flags(ixp), 8 ) )THEN !TEST
!   print *,'flag 8', char_flags(line_flags(ixp) )
!end if

IF( ixp /= ixyz_loc(idim) ) THEN


                       ixyztmp=ixyz_db
                       ixyztmp(idim) = ixp*db_scale
                       !XX! PRINT *,'oddline ixyztmp, ixp = ',ixyztmp, ixp, char_flags(line_flags(ixp) )
                       !
                       ! if this point was not active (or already added as an adjacent)
                       ! then put it on new points list.
                       ! check flag bits ACTIVE, ADJACENT_X,ADJACENT_Y,ADJACENT_Z
                       ! we check the delete bit to see if this point is still physically in the db
!PRINT *,'lookadj odd  pt ixyz_db flags ', ixyztmp ,char_flags(line_flags(ixp))
                       IF(  IBITS(line_flags(ixp), ACTIVE, SIG_FLAG+1) == 0 .AND. &
                            .NOT. BTEST(line_flags(ixp), DELETE ) ) THEN  

                          !line_flags(ixp)= IBSET( 0 , ADJACENT_X+idim-1 )
                          n_new_pts = n_new_pts +1
                          new_pts(n_new_pts) = ixp
                          n_sig = n_sig +1 !we increment counter !test
						  db_nwlt_new = db_nwlt_new +1!test

                          !XX! PRINT *,'n_new_pt,ixyztmp,idim,flags =',  &
                          !XX!      ixyztmp,idim,char_flags(line_flags(ixp) )
                          !XX! PRINT *,'n_new_ptXdb_find_lvl_3d(ixyztmp) ',db_find_lvl_3d(ixyztmp)
                          !
                          ! keep track whether we add any points on the j_out level
                          !
                          !
						  j_out_new = MAX(j_out_new,MAXVAL(lvl_db(ixyztmp(1:dim))) )
!						  j_out_new = MAX(j_out_new,db_find_lvl_3d(ixyztmp) )
                       END IF
                       line_flags(ixp)= IBSET( line_flags(ixp), ADJACENT_X+idim-1 )
					   IF(BTEST(line_flags(ixp), DELETE ) ) THEN
							 n_del = n_del -1!test
                             n_sig = n_sig +1 !we increment counter!test
							 db_nwlt_new = db_nwlt_new +1!test
						END IF

                      
                       line_flags(ixp) = IBCLR( line_flags(ixp) , DELETE)
                          n_sig = n_sig +1 !we increment counter
						  db_nwlt_new = db_nwlt_new +1
!PRINT *,'Add adj odd pt ixyz_db ,idim flags ', ixyztmp ,idim ,char_flags(line_flags(ixp))

                       !i_c(ixyzp(1),ixyzp(2),ixyzp(3),idim)=.TRUE.
                       ! last index (bit in your case) index indicates 
                       !                      0   - for significant point
                       !                      1:3 - for appropriate directions
END IF
                    END DO
                 END DO ! DO j_adj=0,1 !CURRENT + FINER LEVEL
              END IF
              !END IF
           END DO ! DO i=1,n_active_pts_odd






           !SET FLAG TO SEE IF ANYTHING CHANGED>>>
           !
           ! put line back and update new adjacent points
           !
           ! NOTE: we call  put_active_line() with mn_var=mx_var=1 because we have not
           ! changed the actual field values.
           ! 
           !
           !XX! PRINT *,'db_adj before put_active_line j_out ',j_out
           CALL put_active_line( idim, j, j_out, MAXVAL(nxyz_out_new),  1, n_var , &
                line_u, IGNORE_U, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even, &
                j_above, n_j_above, new_pts, n_new_pts )   

        END DO !DO ln = 1,nlines
     END DO !DO idim =1,dim
  END DO !DO j=j_out-1,j_mn,-1 ! j_lev -> j_mn
  PRINT *,'leaving db_adj  n_sig (+adj) = ', n_sig

! deallocate the arrays used in db access routines
  DEALLOCATE( active_pts_odd  )
  DEALLOCATE( active_pts_even )
  DEALLOCATE( j_above         )
  DEALLOCATE( new_pts         )
  DEALLOCATE( line_u          )
  DEALLOCATE( line_flags      )
  DEALLOCATE( line_ptrs       )


!j_out = MIN(j_mx_db,j_out_new) !set new max active level %This doesn't seem to match wrk version

  j_out = MAX(j_out,j_mn) ! make sure that j_out is not less then j_mn  
  !update nxyz_out to the level of j_out
  nxyz_out(1:2) = mxyz(1:2)*2**(j_out-1)
  nxyz_out(3) = mxyz(3)*2**(jd*(j_out-1))

  



  !
  ! End find adjacent wlts 
  !


  !
  ! Adding extra points around boundary if we are at a non-periodic boundary
  ! and BNDzone = TRUE in the input file
  !
!!$  IF(BNDzone) THEN !--- Adding boundary points, modify this subroutine later
!!$
!!$  IF( dim == 3 ) THEN
!!$     PRINT *, ' Code to do BNDzone is not updated for 3D yet. Dan G. 5/22/03 Exiting ...'
!!$  ENDIF
!!$
!!$     DO j = 1, j_out
!!$        IF(prd(1) == 0) THEN
!!$           DO ly = 0, nxyz_out(2) - prd(2), 2**(j_out-j)
!!$              ! left boundary
!!$              check = .FALSE.
!!$              DO lx = 0, MIN(n_prdct*2**(j_out-j),nxyz_out(1)), 2**(j_out-j)
!!$                 IF(i_c(lx,ly,iz)) check=.TRUE.
!!$              END DO
!!$              IF(check) THEN
!!$                 DO lx = 0, MIN(n_prdct*2**(j_out-j),nxyz_out(1)), 2**(j_out-j)
!!$                    i_c(lx,ly,iz) =.TRUE.
!!$              END DO
!!$              END IF
!!$              ! right boundary
!!$              check = .FALSE.
!!$              DO lx = nxyz_out(1), MAX(nxyz_out(1)-n_prdct*2**(j_out-j),0),-2**(j_out-j)
!!$                 IF(i_c(lx,ly,iz)) check=.TRUE.
!!$              END DO
!!$              IF(check) THEN
!!$                 DO lx = nxyz_out(1), MAX(nxyz_out(1)-n_prdct*2**(j_out-j),0),-2**(j_out-j)
!!$                    i_c(lx,ly,iz) =.TRUE.
!!$                 END DO
!!$              END IF
!!$           END DO
!!$        END IF
!!$        IF(prd(2) == 0) THEN
!!$           DO lx = 0, nxyz_out(1) - prd(1), 2**(j_out-j)
!!$              ! bottom boundary
!!$              check = .FALSE.
!!$              DO ly = 0, MIN(n_prdct*2**(j_out-j),nxyz_out(2)), 2**(j_out-j)
!!$                 IF(i_c(lx,ly,iz)) check=.TRUE.
!!$              END DO
!!$              IF(check) THEN
!!$                 DO ly = 0, MIN(n_prdct*2**(j_out-j),nxyz_out(2)), 2**(j_out-j)
!!$                    i_c(lx,ly,iz) =.TRUE.
!!$                 END DO
!!$              END IF
!!$              ! upper boundary
!!$              check = .FALSE.
!!$              DO ly = nxyz_out(2), MAX(nxyz_out(2)-n_prdct*2**(j_out-j),0),-2**(j_out-j)
!!$                 IF(i_c(lx,ly,iz)) check=.TRUE.
!!$              END DO
!!$              IF(check) THEN
!!$                 DO ly = nxyz_out(2), MAX(nxyz_out(2)-n_prdct*2**(j_out-j),0),-2**(j_out-j)
!!$                    i_c(lx,ly,iz) =.TRUE.
!!$                 END DO
!!$              END IF
!!$           END DO
!!$        END IF
!!$     END DO
!!$  END IF



  !MUST DEFINE NEW GRID COORDS HERE
!!     IF(j_out /= j_lev) THEN
!!        DEALLOCATE(xx) 
!!        !note we allocate the third dim as 0:0 in the case of 2D
!!        ALLOCATE(xx(0:MAXVAL(nxyz_out),1:dim)) 
!!        ! ------------ define new grid coordinates ---------------------------------
!!        DO idim = 1,dim
!!           IF(grid(idim) == 0) THEN
!!              dx=(xyzlimits(2,idim)-xyzlimits(1,idim))/REAL(nxyz_out(idim),pr)
!!              DO i=0,nxyz_out(idim)
 !!                xx(i,idim)=xyzlimits(1,idim)+dx*REAL(i,pr)
!!              END DO
!!           ELSE
!!              dx=0.5_pr*(xyzlimits(2,idim)-xyzlimits(1,idim))
!!              DO i=0,nxyz_out(idim)
!!                 xx(i,idim)=xyzlimits(1,idim)+dx*(1.0_pr-COS(pi*REAL(i,pr)/REAL(nxyz_out(idim),pr)) )
!!              END DO
!!           END IF
!!        END DO
!!     END IF

  

  PRINT *, 'leaving db_adjacent_wlt() db_nwlt_new ',db_nwlt_new
  PRINT *, 'leaving db_adjacent_wlt() n_del = ', n_del
  PRINT *, 'leaving db_adjacent_wlt() j_out = ', j_out
!  PRINT *,'leaving db_adjacent_wlt() char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)  ',&
!   char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)

!PRINT *,'leaving db_adjacent_wlt() COUNT(i_c), ', COUNT(i_c)
END SUBROUTINE db_adjacent_wlt



SUBROUTINE  db_reconstr_check(   max_nxyz, j_out,type, new_pt_type )
  USE precision
  !USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  max_nxyz
  INTEGER, INTENT(IN) :: type
  INTEGER, INTENT(IN) :: new_pt_type !GHOST_PT or ACTIVE_PT
  INTEGER, INTENT(IN) :: j_out

  INTEGER :: ix,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h, ix_j
  INTEGER :: indx_line !index into current line being processed
  INTEGER :: n_active_pts_odd,active_pts_odd(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
  INTEGER :: new_pts(max_nxyz+1), n_new_pts
  INTEGER :: iy, iz, j
  INTEGER :: nxyz_out(1:3) !should use global one
!  INTEGER :: ixyz(3),ixyzp(3), ixyz2
  INTEGER :: idim, i,ii, ln
  INTEGER :: active_line_flag !set whether or not to get ghost points based on new_pt_type
  INTEGER :: get_del_flag     !set whether or not to get delete points based on new_pt_type
  REAL (4) :: t0, t1
  REAL(pr)             :: line_u(1:1,0:max_nxyz) !change so we don't get any u data!!!
  INTEGER              :: line_flags(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
!  INTEGER :: ixyz_loc(3) !test
 ! INTEGER :: nxyz_out(3)
  INTEGER :: dbscale, ixyz_loc(3), ixyz_db(3), ixyztmp(3)

!integer :: jtmp !TEST
  nxyz_out(1:2) = mxyz(1:2)*2**(j_out-1)
  nxyz_out(3) = mxyz(3)*2**(jd*(j_out-1))

  dbscale = (2**(j_mx_db-j_out))
  line_u = 0.0_pr ! make sure the line array is zeroed out

  
	PRINT *,'db_reconstr_check() db_nwlt_new j_out', db_nwlt_new,j_out
  
	! check that we were passed a legal value for new_pt_type
	IF( .NOT. (new_pt_type == ACTIVE .OR. new_pt_type == GHOST ) ) THEN
		PRINT *,'Error in db_reconstr_check, Illegal value passed for new_pt_type.'
		PRINT *,'Legal value for new_pt_type are ACTIVE or HOST.'
		PRINT *,'new_pt_type = ',new_pt_type
		PRINT *,'Exiting...'
		STOP
	ENDIF

! we need to get all the points in the list (including delete) because currently
! that is the only way to ensure that if a delete point is modified it will be updated int he db in put_active.
! I might make another list that is just to pass back to put_active_pts() .
!
get_del_flag = GET_DEL_INLST

	!set whether or not to get ghost points based on new_pt_type
!	IF( new_pt_type == ACTIVE) THEN
!		active_line_flag = NO_GHOST_PTS
!		get_del_flag = GET_DEL_INLST ! should be only GET_DEL_PTS??
!	ELSE
!		active_line_flag = GET_GHOST_PTS
!		get_del_flag = GET_DEL_INLST
!	ENDIF


  DO j = j_out-1, 1, -1
     !
     !*********** transform in idim -direction *********************
     !       
     DO idim = 1,dim


        ! Get index of lines that we need to transform for this direction.
        ! Return lines and nlines as the number of active lines
        ! If lines is not allocated or it is not large enough
        ! it will be (re)allocated.
        ! This routine puts the result in the global array: lines_indx
        CALL get_active_lines_indx( idim, j)

        !
        ! Do predict and then update for each active line.
        ! PARALLIZE this loop! such that nlines is broken accross 
        ! N processors
        DO ln = 1,nlines

			n_new_pts = 0 ! 

             CALL get_active_line( idim, j+1, j_out, max_nxyz, 1, 1, &
                line_u, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even ,&
                j_above, n_j_above, get_del_flag ,NO_GET_J_ABOVE , LINE_EVEN_ODD, active_line_flag)   

			!CALL get_active_line( idim, j , 0 , j_out ,max_nxyz,  1,1, & !new
            !    line_u, line_flags, line_ptrs, lines_indx(ln,:), &
            !    active_pts_odd, n_active_pts_odd, &
            !    active_pts_even, n_active_pts_even,&
            !    j_above, n_j_above, GET_DEL_INLST ,NO_GET_J_ABOVE , LINE_ONE, GET_GHOST_PTS)   


		ixyz_db(:) = lines_indx(ln,:) !TEST
		ixyz_loc(:) = ixyz_db(:) /dbscale  !TEST


           DO i=1,n_active_pts_odd

              indx_line = active_pts_odd(i)



              ! We need to get the points with DELETE flag marked because ghost points can have delete 
			  !flag marked also. This is done so that there value will be left intact to be used in the inverse
			  ! transofrm back to the new grid. Then if they are not GHOST points the DELETE points
			  ! get deleted in update_grid
			  IF( .NOT. BTEST(line_flags(indx_line), DELETE ) .OR. BTEST(line_flags(indx_line), GHOST ) )THEN 

 ixyz_loc(idim) = indx_line !TEST
 ixyz_db(idim)  = ixyz_loc(idim) * dbscale !TEST
 
 !PRINT *,'look around pt ixyz_db flags lvl idim', ixyz_db ,char_flags(line_flags(indx_line)), &
!	lvl_db(ixyz_db(1)), lvl_db(ixyz_db(2)), lvl_db(ixyz_db(3)), idim 

              ix_l=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_l ! # support points lower
              ix_h=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_h ! # support points higher 
              ix_j=ix_lh_db(indx_line*dbscale, idim,j,type)%ix_j ! indx consecutive from 1 to max pts on this level 

             DO ixpm = ix_l, ix_h
                 ii = (ix_j+ixpm)*2**(j_out-j)
                 
                 ii = (1-prd(idim))*ii+prd(idim)*MOD(ii+9*nxyz_out(idim),nxyz_out(idim))
 
 ixyztmp=ixyz_db
 ixyztmp(idim) = ii*dbscale 

!PRINT *,'look reconst pt ixyz_db flags  lvl', ixyztmp ,char_flags(line_flags(ii)), &
!	lvl_db(ixyztmp(1)), lvl_db(ixyztmp(2)), lvl_db(ixyztmp(3)) 
				  
                 !
                 ! if this point was not active (or already added as an adjacent)
                 ! then put it on new points list.
				 ! check flag bits ACTIVE, ADJACENT_X,ADJACENT_Y,ADJACENT_Z
				 ! we check the delete bit to see if this point is still physically in the db
				 IF(  IBITS(line_flags(ii), ACTIVE, SIG_FLAG+1) == 0 .AND. &
					   .NOT. BTEST(line_flags(ii), DELETE ) .AND. &
					   .NOT. ( new_pt_type == GHOST .AND. BTEST(line_flags(ii), GHOST ) ) ) THEN
					 
					 n_new_pts = n_new_pts +1

					 new_pts(n_new_pts) = ii

					 db_nwlt_new = db_nwlt_new +1

!PRINT *,'add new reconst pt ixyz_db flags lvl_3d', ixyztmp ,char_flags(line_flags(ii)), db_find_lvl_3d(ixyz_db)

!IF( BTEST(line_flags(ii), GHOST ) ) THEN
! PRINT *,'pla'
!END IF
					! add point of type new_pt_type (ACTIVE or GHOST )
					line_flags(ii)= IBSET( line_flags(ii),  new_pt_type )

				 

			     ! set new_pt_type and unset delete
				 ! If new_pt_type == GHOST we only want to set it if this point is not active
				 ELSE IF(  IBITS(line_flags(ii), ACTIVE, SIG_FLAG+1) == 0 ) THEN
					! add point of type new_pt_type (ACTIVE or GHOST )
					line_flags(ii)= IBSET( line_flags(ii),  new_pt_type )

					! We do not want to clear DELETE if this is a ghost point
					IF( new_pt_type /= GHOST ) THEN
						line_flags(ii) = IBCLR( line_flags(ii) , DELETE)
				    END IF
					db_nwlt_new = db_nwlt_new +1
!PRINT *,'add old reconst pt ixyz_db flags lvl_3d', ixyztmp ,char_flags(line_flags(ii)), db_find_lvl_3d(ixyz_db)

                 !ELSE if the point is already active we do nothing 
				 END IF
				
              END DO
END IF !  .NOT. BTEST(line_flags(indx_line), DELETE ) ) 
            END DO
          !
           ! Put the transform result back into the data base
           ! 
           !
           CALL put_active_line( idim, j, j_out, MAXVAL(nxyz_out), 1,1, &
                line_u, IGNORE_U, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even, &
                j_above, n_j_above, new_pts, n_new_pts )   



		END DO
	END DO
  END DO
  PRINT *,'LEAVING db_reconstr_check() db_nwlt_new ', db_nwlt_new

END SUBROUTINE  db_reconstr_check 


SUBROUTINE db_update_grid(j_out,j_mn, max_nxyz_out)
  USE precision
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT (IN) ::  j_mn

  INTEGER, INTENT (IN) :: j_out
  INTEGER, INTENT (IN) :: max_nxyz_out
  INTEGER :: i, ie, ii
  INTEGER :: ixyz_db(3),ixyz_loc(3), ln
  INTEGER :: idim, j_tmp, db_scale
  integer:: ix,iy,iz !test
  ! arguments for db routines (have to allocate these....
  INTEGER :: n_active_pts_odd,n_active_pts_even, n_new_pts, n_j_above
  INTEGER :: indx_line !index into current line being processed

  !SHOULD BE ON STACK!!!
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: active_pts_odd
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: active_pts_even
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: j_above
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: new_pts
  REAL(pr),ALLOCATABLE ,DIMENSION(:,:) :: line_u
  INTEGER ,ALLOCATABLE ,DIMENSION(:) :: line_flags
  TYPE (grid_pt_ptr) ,ALLOCATABLE  ,DIMENSION(:)  :: line_ptrs

integer tmptmp

  db_scale = (2**(j_mx_db-j_out))


  
  !PRINT *,'Entering db_update_grid() char_flags(db(8,0,0)%flags),db(8,0,0)%u(1)  ',&
  ! char_flags(db(8,0,0)%flags),db(8,0,0)%u(1)

PRINT *,'Entering db_update_grid(), db_nwlt,j_out,max_nxyz_out,j_mn = ', db_nwlt,j_out,max_nxyz_out,j_mn

db_nwlt = 0 
db_ghost = 0
tmptmp = 0
PRINT *,'Entering2 db_update_grid(), db_nwlt,j_out,max_nxyz_out,j_mn = ', db_nwlt,j_out,max_nxyz_out,j_mn
!TEST count ghost
!  DO iz =0,dbmax(3)-prd(3)
!     DO iy =0,dbmax(2)-prd(2)
!        DO ix =0,dbmax(1)-prd(1)
!			  IF( BTEST( db(ix,iy,iz)%flags, GHOST )  ) THEN
!				db_ghost = db_ghost +1	
!			  END IF
!		END DO
!	END DO
 !END DO
!PRINT *,'TEST db_ghost = ', db_ghost 
db_ghost = 0





!!$    DO iz =0,dbmax(3)-prd(3)
!!$     DO iy =0,dbmax(2)-prd(2)
!!$        DO ix =0,dbmax(1)-prd(1)
!!$           PRINT *, db_find_lvl_3d( db(ix,iy,iz)%reg_grid_index), char_flags(db(ix,iy,iz)%flags) , &
!!$                db(ix,iy,iz)%reg_grid_index,ix,iy,iz
!!$        END DO
!!$     END DO
!!$  END DO

  ! allocate the arrays used in db access routines
  ALLOCATE( active_pts_odd(max_nxyz_out+1)  )
  ALLOCATE( active_pts_even(max_nxyz_out+1) )
  ALLOCATE( j_above(max_nxyz_out+1) )
  ALLOCATE( new_pts(max_nxyz_out+1)       )
  ALLOCATE( line_u(1:n_var,0:max_nxyz_out)  )
  ALLOCATE( line_flags(0:max_nxyz_out)    )
  ALLOCATE( line_ptrs(0:max_nxyz_out)     )

  line_u = 0.0_pr ! make sure the line array is zeroed out

  n_new_pts = 0 ! we add no new points

!
! find deleted wlts (may be able to do in one loop below??
!
!  j = j_out-1 ! we want to get all points in this loop, so we get 
            ! points for level j_out (current maximum level)
  idim = 1  ! only look from first dimension here.
  j_tmp = 0  !
  CALL get_active_lines_indx( idim, j_out)

  DO ln = 1, nlines

!!$DO ii =1,15
!!$PRINT *,' char_flags(db(i,0,0)%flags) ', ii*(2**(j_mx_db-j_out)), &
!!$     char_flags(db(ii*(2**(j_mx_db-j_out)),0,0)%flags)
!!$END DO


!  get all active pts on this line
!  
!
!  CALL get_active_line_all_lvl_le_j( idim, j_out ,0,j_out  ,MAXVAL(max_nxyz_out),  &
!     1, n_var , &
!     line_u, line_flags, line_ptrs, lines_indx(ln,:), &
!     active_pts_even, n_active_pts_even  )  
	 
     ! get one line at a time
     ! line is the actual data line, active points are the
     
!PRINT *,'db_update_grid Get a line nlines', nlines
     CALL get_active_line( idim, j_out, j_out ,max_nxyz_out,  1, n_var, &
                line_u, line_flags, line_ptrs, lines_indx(ln,:), &
                active_pts_odd, n_active_pts_odd, &
                active_pts_even, n_active_pts_even,&
                j_above, n_j_above, GET_DEL_INLST ,NO_GET_J_ABOVE , LINE_ONE, GET_GHOST_PTS)   

     ixyz_db(:)  = lines_indx(ln,:)
     ixyz_loc(:) = ixyz_db(:) /db_scale 


     DO i=1,n_active_pts_even
        indx_line = active_pts_even(i)
        ixyz_loc(idim) = indx_line
        ixyz_db(idim)  = ixyz_loc(idim) * db_scale 


        j_tmp = MAX(MAXVAL(lvl_db(ixyz_db(1:dim))),j_tmp)
!        j_tmp = MAX(db_find_lvl_3d(ixyz_db),j_tmp)
        !
        ! find points that are marked for deletion and 
        ! delete them
        ! 
!XX! PRINT *,'db_update_grid consider(even) ixyz_loc, ixyz_db  flags db_find_lvl_3d(ixyz_db) ', &
!XX!      ixyz_loc, ixyz_db, char_flags(line_flags(indx_line) ), db_find_lvl_3d(ixyz_db)
!PRINT *,'inloop db_update_grid() char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)  ',&
!   char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)
       IF( BTEST(line_flags(indx_line), GHOST ) ) THEN

		  ! ghost points can have delete flag true because they were deleted as active or adjacent
		  ! but have now become ghost. THis is necessary so these points will get
		  ! used in the inverse transform done between the adding ghost points and
		  ! this call to update_grid()
		  line_flags(indx_line) = &
                         IBCLR( line_flags(indx_line) , DELETE )
!IF( db_find_lvl_3d(ixyz_db)<= j_mn ) THEN
!  PRINT *,'ERROR db_find_lvl_3d(ixyz_db)<= j_mn  for ghost in update_grid '
!  STOP
!END IF
!IF( IBITS(line_flags(indx_line),ADJACENT_X, dim-1 ) /= 0 ) THEN
!  PRINT *,'ERROR   IBITS(line_flags(indx_line),ADJACENT_X, dim ) >0 for ghost in update_grid '
!  STOP

!END IF
			line_u(:,indx_line) = 0.0_pr ! zer0 out any ghost pts here so there are ready for deriviative.
			db_ghost = db_ghost+1
	   ELSE

tmptmp = tmptmp+1

! IF( BTEST(line_flags(indx_line),DELETE )  .AND. db_find_lvl_3d(ixyz_db)<= j_mn .AND. &
!		.NOT. BTEST(line_flags(indx_line), GHOST ) ) THEN
!         PRINT *,'TESTTEST ', char_flags(line_flags(indx_line) ), &
!		   lvl_db(ixyz_db(1)), lvl_db(ixyz_db(2)), lvl_db(ixyz_db(3)) 
!END IF


        IF( BTEST(line_flags(indx_line),DELETE )  .AND. MAXVAL(lvl_db(ixyz_db(1:dim)))> j_mn ) THEN
!        IF( BTEST(line_flags(indx_line),DELETE )  .AND. db_find_lvl_3d(ixyz_db)> j_mn ) THEN
           !db_nwlt = db_nwlt-1
!XX! PRINT *,'deleting even ixyz_loc db_nwlt ', ixyz_loc, db_nwlt
! NEED TO CALL PROPER DELETE ROUTINE (Make delete list for put_active() )
			IF( BTEST(line_flags(indx_line), BND)  ) THEN
				db_n_bnd_total = db_n_bnd_total - 1 ! keep track of number of active boundary points
            END IF

           line_flags(indx_line) = 0
           line_u(:,indx_line) = 0.0_pr 

        ELSE
		  ! keep this point
		  ! count all none ghose pts
		  IF( .NOT. BTEST(line_flags(indx_line), GHOST ) ) db_nwlt =db_nwlt +1
!PRINT *,'keeping ixyz_loc ', ixyz_loc
           !IF( IBITS(line_flags(indx_line),ADJACENT_X, dim ) /= 0 ) THEN
!NOTE we can clear all flags except active here is we do not use the bnd flag, but
! check about ghost pts first.

           line_flags(indx_line) = IBSET( line_flags(indx_line) , ACTIVE )

! PRINT *,'keeping ixyz set active bit', ixyz_loc, char_flags(line_flags(indx_line))
          !END IF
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



  ! put line back and update points that have been deleted
  !
  ! NOTE: we call  put_active_line() with mn_var=mx_var=1 because we have not
  ! changed the actual field values.
  ! 
  !
  ! This should be a different routine that just deletes points.
  !   (Then we only get flags and then request deletion if needed..
  !  Int he case of a routine that just deletes we do not need to pass u vals back


! ADD FLAG TO put_active_line to actually delete any points with delete flag from DB here..

  CALL put_active_line( idim, j_out, j_out, max_nxyz_out, 1,n_var, &
       line_u, UPDATE_U, line_flags, line_ptrs, lines_indx(ln,:), &
       active_pts_odd, n_active_pts_odd, &
       active_pts_even, n_active_pts_even, &
       j_above, n_j_above, new_pts, n_new_pts )
 
! PRINT *,'after put_acvi db_update_grid() char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)  ',&
!   char_flags(db(4,0,0)%flags),db(4,0,0)%u(1)


!!$DO ii =1,15
!!$PRINT *,' char_flags(db(i,0,0)%flags) ', ii*(2**(j_mx_db-j_out)), &
!!$     char_flags(db(ii*(2**(j_mx_db-j_out)),0,0)%flags)
!!$END DO




  END DO !DO ln = 1,nlines

  !
  ! Check if the current highest level after deleting points is still 
  ! j_out
  !IF( j_tmp < j_out ) THEN
  !   PRINT *,'In db_update_grid, Resetting j_lev from ', j_out ,' to ', j_tmp
   !  j_out = j_tmp
   !   nxyz_out(1:2) = mxyz(1:2)*2**(j_out-1)
   !   nxyz_out(3) = mxyz(3)*2**(jd*(j_out-1))
	  
  !END IF

!!$    DO iz =0,dbmax(3)-prd(3)
!!$     DO iy =0,dbmax(2)-prd(2)
!!$        DO ix =0,dbmax(1)-prd(1)
!!$           PRINT *, db_find_lvl_3d( db(ix,iy,iz)%reg_grid_index), char_flags(db(ix,iy,iz)%flags) , &
!!$                db(ix,iy,iz)%reg_grid_index,ix,iy,iz
!!$        END DO
!!$     END DO
!!$  END DO

  ! deallocate the arrays used in db access routines
  DEALLOCATE( active_pts_odd )
  DEALLOCATE( active_pts_even)
  DEALLOCATE( j_above        )
  DEALLOCATE( new_pts        )
  DEALLOCATE( line_u         )
  DEALLOCATE( line_flags     )
  DEALLOCATE( line_ptrs      )

PRINT *,'Leaving db_update_grid(), db_nwlt            = ', db_nwlt
PRINT *,'Leaving db_update_grid(), db_ghost           = ', db_ghost
PRINT *,'Leaving db_update_grid(), db_ghost + db_nwlt = ', db_ghost + db_nwlt
PRINT *,'Leaving db_update_grid(), j_out,max_nxyz_out,j_mn = ', j_out,max_nxyz_out,j_mn


END SUBROUTINE db_update_grid

!***********************************************************
!* Do grid adaptation 
! 
! arguments
! flag  -  0 = in startup code, 1 in main loop
!***********************************************************
SUBROUTINE adapt_grid( flag , leps , j_lev_old, j_out, j_mn, j_mx, nxyz_out, ij_adj,&
     adj_type, scl,new_grid )
  USE precision
  USE share_vars
  USE share_consts
  USE pde
  USE sizes
  USE field
  IMPLICIT NONE
  INTEGER , INTENT (IN)     :: flag , j_mn, j_mx
  LOGICAL , INTENT (INOUT) :: new_grid
  INTEGER , INTENT (INOUT ) ::  j_out , j_lev_old
  INTEGER , INTENT (INOUT ), DIMENSION(3) :: nxyz_out
  INTEGER, DIMENSION(-1:1) , INTENT (IN) :: ij_adj, adj_type
  REAL (pr) , INTENT (IN)   :: leps 
  REAL (pr) , INTENT (IN)   :: scl(1:n_var)
  INTEGER :: ie, type

  INTEGER :: j_tmp, nxyz_tmp(3)
  REAL(pr)  , DIMENSION (:,:), POINTER  :: u_db !test
integer ix,iy,iz !test

!!$  CALL update_db_from_u(  u , nwlt ,n_var  , 1, 3 )
!!$
!!$  CALL c_wlt_trns_db(nwlt, n_var ,1 ,3 , MAXVAL(nxyz_out),&
!!$       ix_lh_db, j_lev, j_mx,  1 )

  ! reset db_nwlt_new to the number of wlt coefficents always saved
  ! on leves 1-j_mn, then 
  ! it will be updated in db_abjacent_wlt and
  ! zone_wlt,reconstr_check as active wavelets are added (or retained)
!  db_nwlt_new =   mxyz(1)*2**(j_mn-1) * &
 !!                 mxyz(2)*2**(j_mn-1) * &
 !                 mxyz(3)*2**(j_mn-1)

!PRINT *,'In adapt_grid_lines(), setting db_nwlt_new = (only levels 1-j_mn) ', db_nwlt_new

  !
  ! Here we will set j_out to one level higher then j_in (if we can)
  ! Then at the end of this routine we will reset j_out to the
  ! correct new j_lev value
  !
  j_tmp = j_out ! save original value of j_lev as passed into this routine

  nxyz_tmp = nxyz



  !***********************************************************
  !* Start grid adaptation criteria
  !***********************************************************
  ! j_out is updated to reflect any new _pts added
PRINT *,'Calling db_adjacent_wlt: nxyz,nxyz_out,nxyz_tmp, j_out, j_tmp,j_lev,nwlt ',&
     nxyz,  nxyz_out,nxyz_tmp, j_out, j_tmp,j_lev,nwlt
  CALL db_adjacent_wlt ( leps, scl, &
     n_var_adapt(:,flag), n_var_index(:),  ij_adj, adj_type, &
     j_tmp, j_mn, j_mx, nxyz_tmp)
PRINT *,'After Calling db_adjacent_wlt: nxyz,nxyz_out,nxyz_tmp, j_out, j_tmp,j_lev,nwlt ',&
     nxyz,nxyz_out,nxyz_tmp, j_out, j_tmp,j_lev,nwlt

  !***********************************************************
  !* End grid adaptation criteria
  !***********************************************************

  !***********************************************************
  !* Special Grid adaptation criteria within zone
  !***********************************************************
!!$
PRINT *,' zone_wlt() not implemented DG. '
!!$  CALL zone_wlt (i_c,  nxyz_a, j_lev_a, j_mn)
!!$   IF (wlog) WRITE (6,'("After zone_wlt , ", I12," active wlts" )') COUNT(i_c)
!!$  !
!!$  !------------- Performing a reconstruction check  ----------
!!
!! In recontruction check we mark any pts with adj_xyz flag set to active, and clear
!! the adj flags.
!!
DO type =0,1
    CALL db_reconstr_check(   MAXVAL(mxyz)*2**(j_tmp-1) , j_tmp,type , ACTIVE )
     !IF (wlog) WRITE (6,'("After db_reconstr_check , ", I12," active wlts" )') 
	 
END DO

!test
!ALLOCATE(u_db(1:db_nwlt,1:n_var) ) !test
!PRINT *,'AFTER db adj '
!CALL update_u_from_db(  u_db , db_nwlt  ,n_var , 1, n_var  ,j_mn,j_mx) !test
!print *, 'MAXVAL(ABS(u_db-u)) = ', MAXVAL(ABS(u_db(1:db_nwlt,1:dim)-u(1:db_nwlt,1:dim)))!test
!print *, 'MAXVAL(u(1:db_nwlt,1)), MAXVAL(u_db(1:db_nwlt,1)) = ', MAXVAL(u(1:db_nwlt,1)), MAXVAL(u_db(1:db_nwlt,1))
!print *, 'MINVAL(u(1:db_nwlt,1)), MINVAL(u_db(1:db_nwlt,1)) = ', MINVAL(u(1:db_nwlt,1)), MINVAL(u_db(1:db_nwlt,1))
!print *, 'SUM(u(1:db_nwlt,1)), SUM(u_db(1:db_nwlt,1)) = ', SUM(u(1:db_nwlt,1)), SUM(u_db(1:db_nwlt,1))
!DEALLOCATE(u_db ) !test

! Find ghost new ghost pts
!!@!
CALL set_ghost_pts_db( j_tmp,j_mn, nxyz_tmp, MAXVAL(mxyz)*2**(j_tmp-1))
!end test

!! In recontruction check for ghost points
!!
DO type =0,1
!!@!
    CALL db_reconstr_check(   MAXVAL(mxyz)*2**(j_tmp-1) , j_tmp,type , GHOST )
	 
END DO

!!  DO iz =0,dbmax(3)-prd(3)
!!     DO iy =0,dbmax(2)-prd(2)
!!        DO ix =0,dbmax(1)-prd(1)
!!			IF(  SUM( db(ix,iy,iz)%u ) /= 0.0_pr ) THEN
!!			    PRINT *,'dbdump   ', ix,iy,iz ,char_flags(db(ix,iy,iz)%flags), db(ix,iy,iz)%u
!!		    END IF
!!		END DO
!!	END DO
!! END DO

  !do inverse wlt trns here.
  ! some points are marked active and delete.
  ! the inverse trns uses these points.
  ! 
  ! The variables in the db are those marked (n_var_adapt(:,0) .OR. n_var_interpolate(:,0))
  ! The inverse transform is done on these points  1:COUNT(n_var_adapt(:,0) .OR. n_var_interpolate(:,0))
  !

  CALL c_wlt_trns_db(nwlt, n_var ,1 ,n_var ,  MAXVAL(mxyz)*2**(j_tmp-1) ,&
        j_tmp, j_mx, WLT_TRNS_INV )

PRINT *,'after c_wlt_trns_db(-1) j_tmp, j_mn, nxyz_tmp',j_tmp, j_mn, nxyz_tmp
!test
!ALLOCATE(u_db(1:db_nwlt,1:n_var) ) !test
!PRINT *,'AFTER  c_wlt_trns_db(-1) '
!CALL update_u_from_db(  u_db , db_nwlt  ,n_var , 1, n_var  ,j_mn,j_mx) !test
!print *, 'MAXVAL(ABS(u_db-u)) = ', MAXVAL(ABS(u_db(1:db_nwlt,1:dim)-u(1:db_nwlt,1:dim)))!test
!print *, 'MAXVAL(u(1:db_nwlt,1)), MAXVAL(u_db(1:db_nwlt,1)) = ', MAXVAL(u(1:db_nwlt,1)), MAXVAL(u_db(1:db_nwlt,1))
!print *, 'MINVAL(u(1:db_nwlt,1)), MINVAL(u_db(1:db_nwlt,1)) = ', MINVAL(u(1:db_nwlt,1)), MINVAL(u_db(1:db_nwlt,1))
!print *, 'SUM(u(1:db_nwlt,1)), SUM(u_db(1:db_nwlt,1)) = ', SUM(u(1:db_nwlt,1)), SUM(u_db(1:db_nwlt,1))
!DEALLOCATE(u_db ) !test

 
!end test

!TEST
!  DO iz =0,dbmax(3)-prd(3)
!     DO iy =0,dbmax(2)-prd(2)
!        DO ix =0,dbmax(1)-prd(1)
!			  IF( BTEST( db(ix,iy,iz)%flags, GHOST ) .AND. BTEST( db(ix,iy,iz)%flags, ACTIVE ) ) THEN
!					PRINT *,'XXset_ghost_pts_db active and ghost  ', ix,iy,iz ,char_flags(db(ix,iy,iz)%flags)
!					stop
!			  END IF
!		END DO
!	END DO
! END DO
  ! 
  ! Finish updating the grid.
  ! This routine deletes pts marked to be deleted. And updates the
  ! current max level (j_out), It is called with the old max level (before significant, adjacent and recontruction).
  ! so it accesses all points that need to be deleted..
  !
  CALL db_update_grid(MAX(j_out,j_tmp), j_mn, MAXVAL(mxyz)*2**(MAX(j_out,j_tmp)-1) )

  ! Now that grid is updated the new max level is not j_tmp
  j_out = j_tmp

!  DO iz =0,dbmax(3)-prd(3)
 !    DO iy =0,dbmax(2)-prd(2)
!        DO ix =0,dbmax(1)-prd(1)
!			  IF( BTEST( db(ix,iy,iz)%flags, GHOST ) .AND. BTEST( db(ix,iy,iz)%flags, ACTIVE ) ) THEN
!					PRINT *,'YYset_ghost_pts_db active and ghost  ', ix,iy,iz ,char_flags(db(ix,iy,iz)%flags)
!					stop
!			  END IF
!		END DO
!	END DO
! END DO


 nwlt = db_nwlt !assign current number of points in data base to the global nwlt
 j_lev = j_out
  

	IF( nwlt /= nwlt_old ) THEN
		DEALLOCATE(u)
		ALLOCATE (  u(1:nwlt,1:n_var) )
	END IF
	if(n_var_exact > 0) THEN
		IF( ALLOCATED(u_ex) ) DEALLOCATE (u_ex)  
		ALLOCATE   (u_ex(1:nwlt,1:n_var_exact)) 
		u_ex = 0.0_pr
	END IF

 !
 ! Update indices
 !
  CALL indices_db (nwlt_old, nwlt, nwltMbc, nwltj_old, nwltj, new_grid, j_lev_old, j_lev, j_mn, j_mx, 1)


 ! 
 ! restore values into u from the db for variable we adapted to new grid...)
 ! (Should only need to do this for variable we adapted to new grid...)
 !
 
 CALL update_u_from_db(  u , nwlt ,n_var  , 1, n_var , 1, j_mx, j_lev, MAXVAL(nxyz) )

END SUBROUTINE adapt_grid

!
! 
!**************************************************************************
!
! Find spacial derivatives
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
SUBROUTINE c_diff_fast(u, du, d2u, j_in, nlocal, meth, id, ie, mn_var, mx_var )
  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
  INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
  INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
!  INTEGER, INTENT(IN) ::  mn_varD2, mx_varD2 ! min and max of second index of u that we are doing the 2nd derivatives for.

  REAL (pr), DIMENSION (1:nlocal, mn_var:mx_var), INTENT (IN) :: u
  REAL (pr), DIMENSION (mx_var-mn_var+1, 1:nlocal,dim), INTENT (INOUT) :: du,d2u

  ! update the db from u
  ! u(:, mn_var:mx_var) -> db%u(db_offset:mx_var-mn_var+1)
  ! db_offset = 1 
  CALL update_db_from_u(  u , nlocal ,ie  , mn_var, mx_var, 1  )

  CALL c_diff_fast_db(du, d2u, j_in, nlocal, meth, id, ie,  mn_var, mx_var, &
	mn_var, mx_var, mn_var, mx_var )

END SUBROUTINE c_diff_fast

!
! 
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
SUBROUTINE c_diff_fast_db(du, d2u, j_in, nlocal, meth, id, ie, mn_var, mx_var, mn_varD, mx_varD , mn_varD2, mx_varD2)
  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, id
  INTEGER, INTENT(IN) :: ie ! number of dimensions of u(:,1:ie)  we are doing derivative for (forced to 1 for now)
  INTEGER, INTENT(IN) ::  mn_var, mx_var ! min and max of second index of u that we are doing the derivatives for.
  INTEGER, INTENT(IN) ::  mn_varD, mx_varD , mn_varD2, mx_varD2 ! min/max extents in db to do 1st/2nd derivative
  REAL (pr), DIMENSION (mn_varD :mx_varD , 1:nlocal,dim), INTENT (INOUT) :: du
  REAL (pr), DIMENSION (mn_varD2:mx_varD2, 1:nlocal,dim), INTENT (INOUT) :: d2u
  REAL (pr), DIMENSION (mn_varD :mx_varD , 1:nwlt,dim) :: duh
  REAL (pr), DIMENSION (mn_varD2:mx_varD2, 1:nwlt,dim) :: d2uh
  INTEGER :: i,j,k,idim
  INTEGER :: ixyz(3),ixyzp(3), ixyz2

  INTEGER :: ibndr, istep, ishift, type
  
!  INTEGER :: n_deriv_var 

!  n_deriv_var = mx_var-mn_var+1

  !
  ! sanity check
  !
  IF( mn_var-mx_var+1 > ie ) THEN
	PRINT *,' ERROR in c_diff_fast(), ie <  mn_var-mx_var+1, Exiting...'
	STOP
  END IF
   
  

  type = 0


!
!---------- forward transform -----------------------------
!
  DO j = MIN(j_in,j_lev)-1,  MIN(j_in,j_full), -1
     !
     ! Do the wlt transform for level j
     !
 
     call c_wlt_trns_aux_db(nlocal, ie,  mn_var, mx_var, MAXVAL(nxyz), &
              j, j_lev, &
             n_prdct, n_updt ,type, jd, prd, WLT_TRNS_FWD )
  END DO



!
!----------------  inverse transform ----------------------
!
  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)


     !
     ! calculate some of the derivatives at each level as we do the inverse transform
     !

	 IF( ABS(id) == 11 ) THEN 
     !----------------- Calculation of first and second derivative ---------------

		! calculate derivative at this level if there are points to be done at this level
		IF(j < j_in .AND. lv(j_in-1)+1 <= lv(j_in))  THEN
			CALL diff_aux_D1andD2_db (MAXVAL(nxyz), duh, d2uh, wgh_df, wgh_d2f, j, meth, 1, 2, mn_var, mx_var, &
				mn_varD, mx_varD , mn_varD2, mx_varD2)
		END IF
        
		!calculate finest level derivative if there are points to be done at this level
		IF(j == j_in .AND. lvj(j_in-1)+1 <= lvj(j_in))  THEN
			 CALL diff_aux_D1andD2_finest_lev_db (MAXVAL(nxyz), duh, d2uh, wgh_df, wgh_d2f, j, meth, 1, 2, mn_var, mx_var, &
				mn_varD, mx_varD , mn_varD2, mx_varD2)
		END IF
	 ELSE

		 !----------------- Calculation of first derivative ---------------
		 !
		 IF(INT(id/10) == 1 ) THEN
			! calculate derivative at this level if there are points to be done at this level
			IF(j < j_in .AND. lv(j_in-1)+1 <= lv(j_in))  THEN
			  CALL diff_aux_db (MAXVAL(nxyz), duh, wgh_df, j, meth, 1, mn_varD, mx_varD) 
			END IF

			!calculate finest level derivative if there are points to be done at this level
			IF(j == j_in .AND. lvj(j_in-1)+1 <= lvj(j_in))  THEN
			  CALL diff_aux_finest_lev_db (MAXVAL(nxyz), duh, wgh_df, j, meth, 1, mn_varD, mx_varD)
			END IF
		 END IF
		 !
		 !----------------- Calculation of second derivative ---------------
		 !
		 IF(MOD(id,10) == 1 ) THEN
			! calculate derivative at this level if there are points to be done at this level
			IF(j < j_in .AND. lv(j_in-1)+1 <= lv(j_in))  THEN
			  CALL diff_aux_db (MAXVAL(nxyz), d2uh, wgh_d2f, j, meth, 2, mn_varD2, mx_varD2)
			END IF

			!calculate finest level derivative if there are points to be done at this level
			IF(j == j_in .AND. lvj(j_in-1)+1 <= lvj(j_in))  THEN
			  CALL diff_aux_finest_lev_db (MAXVAL(nxyz), d2uh, wgh_d2f, j, meth, 2, mn_varD2, mx_varD2)
			END IF
		 END IF
     END IF



     !
     !*********** inverse transform  *********************
     !  
	      
     IF( j < j_in ) THEN

		call c_wlt_trns_aux_db(nlocal, ie,  mn_var, mx_var, MAXVAL(nxyz), &
              j, j_lev, &
             n_prdct, n_updt ,type, jd, prd,  WLT_TRNS_INV_wGHOST )

     END IF
	 
  END DO



  !put result of the deriviative calculations into du and d2u
!COPY ONLY 
  IF(INT(id/10) == 1 ) THEN
     du(mn_varD:mx_varD, 1:lv_intrnl(j_in),1:dim)=duh(mn_varD:mx_varD, 1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        du(mn_varD:mx_varD, lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = &
			duh(mn_varD:mx_varD, lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
  IF(MOD(id,10) == 1 ) THEN
     d2u(mn_varD2:mx_varD2, 1:lv_intrnl(j_in),1:dim)=d2uh(mn_varD2:mx_varD2, 1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        d2u(mn_varD2:mx_varD2, lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = &
			d2uh(mn_varD2:mx_varD2, lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF


END SUBROUTINE c_diff_fast_db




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
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, meth1, id
  REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
  REAL (pr) :: c_predict
  INTEGER :: i,j,k
  INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: ibndr, istep, ishift, type

PRINT *, 'entering c_diff_diag '
!PRINT *, 'lv', lv
!PRINT *, 'nlv', nlv
!!PRINT *, 'lvj', lvj
!PRINT *, 'nlvj', nlvj

  type = 0
!PRINT *,'In c_diff_diag, j_in, j_lev, j_full,', j_in, j_lev, j_full
!PRINT *,'In c_diff_diag,lv_intrn ',lv_intrnl
!PRINT *,'In c_diff_diag,lv_bnd', lv_bnd
!duh = 0.0_pr !TEST
!d2uh = 0.0_pr !TEST
!
!----------------  inverse transform ----------------------
!
  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
     !
     !----------------- Calculation of first derivative ---------------
     !
     IF(INT(ABS(ID)/10) == 1) THEN
        IF(j < j_in)  THEN
			CALL diff_diag_aux (MAXVAL(nxyz), duh, wgh_df, lv, nlv,  nwlt, j, meth, meth, 1)
!PRINT *,'In c_diff_diag after diff_diag_aux 1 wgh_df', MINVAL(wgh_df),MAXVAL(wgh_df)
!PRINT *,'In c_diff_diag after diff_diag_aux 1 nlv lv, ', nlv, lv
!PRINT *,'In c_diff_diag after diff_diag_aux 1', MINVAL( duh(1:lv_intrnl(j_in),1:dim)), MAXVAL(duh(1:lv_intrnl(j_in),1:dim))
        ENDIF

        IF(j == j_in) THEN
!PRINT *,'In c_diff_diag before diff_diag_aux  2 j_in, lv_intrnl(j_in) ', j_in, lv_intrnl(j_in)
!PRINT *,'In c_diff_diag before diff_diag_aux  2 lvj ', lvj
!PRINT *,'In c_diff_diag before diff_diag_aux  2 nlvj ', nlvj

			CALL diff_diag_aux (MAXVAL(nxyz), duh, wgh_df, lvj, nlvj,  nwltj, j, meth, meth, 1)
!PRINT *,'In c_diff_diag after diff_diag_aux 2', MINVAL( duh(1:lv_intrnl(j_in),1:dim)), MAXVAL(duh(1:lv_intrnl(j_in),1:dim))
       END IF
     END IF
     !
     !----------------- Calculation of second derivative D^2 ---------------
     !
     IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
        IF(j < j_in)  THEN
			CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_d2f, lv, nlv,  nwlt, j, meth, meth, 2)
!PRINT *,'In c_diff_diag after diff_diag_aux 3', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF

        IF(j == j_in) THEN
			CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_d2f, lvj, nlvj,  nwltj, j, meth, meth, 2)
!PRINT *,'In c_diff_diag after diff_diag_aux 4', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
     END IF
     !
     !----------------- Calculation of second derivative DD ---------------
     !
     IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
        IF(j < j_in)  THEN
			CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_df, lv, nlv,  nwlt, j, meth, meth1, 3)
!PRINT *,'In c_diff_diag after diff_diag_aux 5', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
        IF(j == j_in) THEN
			CALL diff_diag_aux (MAXVAL(nxyz), d2uh, wgh_df, lvj, nlvj,  nwltj, j, meth, meth1, 3)
!PRINT *,'In c_diff_diag after diff_diag_aux 6', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
     END IF
  END DO

  IF(INT(ABS(ID)/10) == 1 ) THEN
     du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
  IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
     d2u(1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        d2u(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
  IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
     d2u(1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        d2u(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
PRINT *,'In c_diff_diag end', MINVAL( duh(1:lv_intrnl(j_in),1:dim)), MAXVAL(duh(1:lv_intrnl(j_in),1:dim))
PRINT *,'In c_diff_diag end', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
PRINT *,'Leaving c_diff_diag'

END SUBROUTINE c_diff_diag

!
!**************************************************************************
!
SUBROUTINE c_diff_diag_bnd(u, du, d2u, j_in, nlocal, meth)
  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth
  REAL (pr), DIMENSION (1:nlocal), INTENT (IN) :: u
  REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
  REAL (pr) :: c_predict
  INTEGER :: i,j,k
  INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: ibndr, istep, ishift, type


  type = 0


  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
     !
     !----------------- Calculation of first derivative ---------------
     !
        IF(j < j_in)  CALL diff_diag_bnd_aux (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, lv, nlv,  nwlt, j, meth)
        IF(j == j_in) CALL diff_diag_bnd_aux (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, lvj, nlvj,  nwltj, j, meth)
     !
  END DO

  du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
  DO ibndr=1,2*dim
     du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
  END DO

END SUBROUTINE c_diff_diag_bnd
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
SUBROUTINE c_diff_diag_OLD(u, du, d2u, j_in, nlocal, meth, meth1, ID)
  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth, meth1, id
  REAL (pr), DIMENSION (1:nlocal), INTENT (IN) :: u
  REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
  REAL (pr) :: c_predict
  INTEGER :: i,j,k
  INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: ibndr, istep, ishift, type

  type = 0
duh = 0.0_pr !TEST
d2uh = 0.0_pr !TEST
!PRINT *,'In c_diff_diag, j_in, j_lev, j_full,', j_in, j_lev, j_full
!PRINT *,'In c_diff_diag,lv_intrn ',lv_intrnl
!PRINT *,'In c_diff_diag,lv_bnd', lv_bnd

!
!----------------  inverse transform ----------------------
!
  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
     !
     !----------------- Calculation of first derivative ---------------
     !
     IF(INT(ABS(ID)/10) == 1) THEN
        IF(j < j_in)  THEN
			CALL diff_diag_aux_db_OLD (MAXVAL(nxyz), duh, wgh_df, j, meth, meth, 1)
!PRINT *,'In c_diff_diag after diff_diag_aux 1 wgh_df', MINVAL(wgh_df),MAXVAL(wgh_df)
!PRINT *,'In c_diff_diag after diff_diag_aux 1 nlv lv, ', nlv, lv
!PRINT *,'In c_diff_diag after diff_diag_aux 1', MINVAL( duh(1:lv_intrnl(j_in),1:dim)), MAXVAL(duh(1:lv_intrnl(j_in),1:dim))
       END IF
        IF(j == j_in) THEN
!PRINT *,'In c_diff_diag after diff_diag_aux before 2 j_in, lv_intrnl(j_in) ', j_in, lv_intrnl(j_in)
			CALL diff_diag_aux_db_OLD (MAXVAL(nxyz), duh, wgh_df, j, meth, meth, 1)
!PRINT *,'In c_diff_diag after diff_diag_aux 2', MINVAL( duh(1:lv_intrnl(j_in),1:dim)), MAXVAL(duh(1:lv_intrnl(j_in),1:dim))
       END IF
     END IF
     !
     !----------------- Calculation of second derivative D^2 ---------------
     !
     IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
        IF(j < j_in)  THEN
			CALL diff_diag_aux_db_OLD (MAXVAL(nxyz), d2uh, wgh_d2f, j, meth, meth, 2)
!PRINT *,'In c_diff_diag after diff_diag_aux 3', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
        IF(j == j_in) THEN
			CALL diff_diag_aux_db_OLD (MAXVAL(nxyz), d2uh, wgh_d2f, j, meth, meth, 2)
!PRINT *,'In c_diff_diag after diff_diag_aux 4', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
     END IF
     !
     !----------------- Calculation of second derivative DD ---------------
     !
     IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
        IF(j < j_in)  THEN
			CALL diff_diag_aux_db_OLD (MAXVAL(nxyz), d2uh, wgh_df, j, meth, meth1, 3)
!PRINT *,'In c_diff_diag after diff_diag_aux 5', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
       IF(j == j_in) THEN
			CALL diff_diag_aux_db_OLD (MAXVAL(nxyz), d2uh, wgh_df, j, meth, meth1, 3)
!PRINT *,'In c_diff_diag after diff_diag_aux 6', MINVAL( d2uh(1:lv_intrnl(j_in),1:dim)), MAXVAL(d2uh(1:lv_intrnl(j_in),1:dim))
       END IF
     END IF
  END DO

  IF(INT(ABS(ID)/10) == 1 ) THEN
     du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
  IF(MOD(ID,10) == 1 .AND. ID > 0) THEN
     d2u(1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        d2u(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
  IF(MOD(-ID,10) == 1 .AND. ID < 0) THEN
     d2u(1:lv_intrnl(j_in),1:dim)=d2uh(1:lv_intrnl(j_in),1:dim)
     DO ibndr=1,2*dim
        d2u(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim) = d2uh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
     END DO
  END IF
!PRINT *,'In c_diff_diag end', MINVAL( duh), MAXVAL(duh)
!PRINT *,'In c_diff_diag end', MINVAL( d2uh), MAXVAL(d2uh)

END SUBROUTINE c_diff_diag_OLD

!
!**************************************************************************
!
SUBROUTINE c_diff_diag_bnd_OLD(u, du, d2u, j_in, nlocal, meth)
  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, nlocal, meth
  REAL (pr), DIMENSION (1:nlocal), INTENT (IN) :: u
  REAL (pr), DIMENSION (1:nlocal,dim), INTENT (INOUT) :: du,d2u
  REAL (pr), DIMENSION (1:nwlt,dim) :: duh,d2uh
  REAL (pr) :: c_predict
  INTEGER :: i,j,k
  INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: ibndr, istep, ishift, type


  type = 0


  DO j = MIN(j_in,j_full),MIN(j_in,j_lev)
     !
     !----------------- Calculation of first derivative ---------------
     !
        IF(j < j_in)  CALL diff_diag_bnd_aux_db_OLD (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, j, meth)
        IF(j == j_in) CALL diff_diag_bnd_aux_db_OLD (MAXVAL(nxyz), duh, wgh_df, wgh_d2f, j, meth)
     !
  END DO

  du(1:lv_intrnl(j_in),1:dim)=duh(1:lv_intrnl(j_in),1:dim)
  DO ibndr=1,2*dim
     du(lv_bnd(2,ibndr,j_in):lv_bnd(3,ibndr,j_in),1:dim)  = duh(lv_bnd(0,ibndr,1):lv_bnd(1,ibndr,j_in),1:dim)
  END DO

END SUBROUTINE c_diff_diag_bnd_OLD


!
!
! Do derivative at level j for mn_var to mx_var variables in db
! Result is put in du from 1:mx_var-mn_var+1
!
!
SUBROUTINE diff_aux_db (max_nxyz,du, wghd_in, j_in, meth, order, mn_var, mx_var)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  j_in, meth, order,max_nxyz, mn_var, mx_var
  REAL (pr), DIMENSION (mn_var:mx_var ,1:nwlt,dim),   INTENT (INOUT) :: du
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in
  INTEGER :: i,k,ix,iy,iz,ixp,ixpm,iyp,iypm,izp,izpm,iD 
  
  INTEGER :: iD3d

  INTEGER :: idim, ln  , indx_line, indx_line_db
  REAL(pr)             :: line_u(mn_var:mx_var ,0:max_nxyz) 

  INTEGER              :: line_flags(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  INTEGER              :: line_flat_indx(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
!!  INTEGER :: ixyz_loc(1:3),ixyz_loctmp(1:3), ixyz_db(1:3)!test
  INTEGER :: db_scale!, ie

  !ie = mx_var-mn_var+1 !number of variables we are doing diff for

!ADD THIS: IF( lv_in(j_in-1)+1 < lv_in(j_in) ) THEN !we have some points on this level to do



  db_scale = (2**(j_mx_db-j_lev)) !test
!  du = 0.0_pr

!!PRINT *,'diff_aux_db j_in =', j_in
!!PRINT*,'TEST db '

DO idim = 1,dim 

	! Get lines for 3d level <= j_in+1
	CALL get_active_lines_indx( idim, j_in)

	DO ln = 1, nlines


	 !CALL get_active_line_flags_deriv_lev( idim, j_in , 0 , j_in ,max_nxyz,   &
     !           line_flags, line_deriv_lev, line_ptrs, lines_indx(ln,:), &
     !           active_pts, n_active_pts, GET_DEL_INLST, GET_GHOST_PTS)   
 
  ! get points on line at 1D level j_in and below
  CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_lev  ,max_nxyz ,  &
      mn_var, mx_var , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts, n_active_pts, GET_GHOST_PTS  )  


!!		ixyz_db(:) = lines_indx(ln,:) !test
!!		ixyz_loc(:) = ixyz_db(:) /db_scale !test


		DO i=1,n_active_pts
			indx_line = active_pts(i)


			! find deriviative if this point has the current deriv_lev
			IF( j_in == line_deriv_lev(indx_line) .AND. .NOT. BTEST(line_flags(indx_line),GHOST ) ) THEN
			
				du(mn_var:mx_var, line_flat_indx(indx_line),idim  ) = 0.0_pr

!!IF( idim > 1 .AND. du( line_flat_indx(indx_line),idim ) /= 0.0_pr ) THEN
!! print *,'error du not zero '
!! end if

				!!ixyz_loc(idim) = indx_line  !TEST
				!!ixyz_db(idim)  = ixyz_loc(idim) * db_scale  !TEST
				indx_line_db = indx_line * (2**(j_mx_db-j_lev)) !find index relative to db coordinates

				DO ixpm = ix_lh_diff_db(indx_line_db,order,j_in ,idim,meth)%ix_l, &
						ix_lh_diff_db(indx_line_db,order,j_in ,idim,meth)%ix_h

					ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_lev-j_in))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_lev-j_in)+9*nxyz(idim),nxyz(idim))
!du(i,1)=du(i,1)+wghd_in(ixpm,ix,j_in,meth,idim)*wrk(ixp,iy,iz)
					du(mn_var:mx_var, line_flat_indx(indx_line),idim ) = du(mn_var:mx_var, line_flat_indx(indx_line),idim ) + &
						wghd_in(ixpm,indx_line,j_in,meth,idim)*line_u( mn_var:mx_var, ixp)

!!	 ixyz_loctmp = ixyz_loc
!!	 ixyz_loctmp(idim)  = ixp
!!	IF( idim ==3 ) THEN
!!							WRITE (*, '( 4(i5," ") ,  3( es15.7, " " ) )' ) &
!!								 ixyz_loc,ixp , line_u(1,ixp ),wghd_in(ixpm,indx_line,j_in,meth,idim),&
!!								 du( line_flat_indx(indx_line),idim )
!!	END IF
				END DO ! ixpm = 
			END IF
		END DO ! i=1,n_active_pts
	END DO !ln = 1, nlines
END DO ! idim = 1,dim 



END SUBROUTINE diff_aux_db


!
! Do derivative at level j for mn_var to mx_var variables in db
! Result is put in du from 1:mx_var-mn_var+1
!
! Only done if deriviative level is greater or equal to j and  physical 3d level is j or less
!
SUBROUTINE diff_aux_finest_lev_db (max_nxyz,du, wghd_in, j_in, meth, order, mn_var, mx_var)
  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  j_in, meth, order,max_nxyz, mn_var, mx_var
  REAL (pr), DIMENSION (mx_var-mn_var+1,1:nwlt,dim),   INTENT (INOUT) :: du
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in
  INTEGER :: i,k,ix,iy,iz,ixp,ixpm,iyp,iypm,izp,izpm,iD 
  INTEGER :: iD3d
  INTEGER :: idim, ln  , indx_line, indx_line_db
  REAL(pr)             :: line_u(mn_var:mx_var ,0:max_nxyz) !
  INTEGER              :: line_flags(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  INTEGER              :: line_flat_indx(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
!!  INTEGER :: ixyz_loctmp(1:3),  !test
  INTEGER :: ixyz_loc(1:3), ixyz_db(1:3)
  INTEGER :: db_scale !, ie

!	ie = mx_var-mn_var+1 !number of variables we are doing diff for

!ADD THIS: IF( lv_in(j_in-1)+1 < lv_in(j_in) ) THEN !we have some points on this level to do



   db_scale = (2**(j_mx_db-j_lev)) !test


DO idim = 1,dim 

	! Get lines for 3d level <= j_lev+1
	CALL get_active_lines_indx( idim, j_in)
	!was CALL get_active_lines_indx( idim, j_lev)
!NOTE last arg should be j_in I think. see below..


	DO ln = 1, nlines



 
  ! get points on line at 1D level j_in and below
  CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_lev  ,max_nxyz ,  &
      mn_var, mx_var , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts, n_active_pts, GET_GHOST_PTS  )  

!NOTE we need ghost points but they should not be in active_pts list!!

		ixyz_db(:) = lines_indx(ln,:) !test
		ixyz_loc(:) = ixyz_db(:) /db_scale !test


		DO i=1,n_active_pts
			indx_line = active_pts(i)

			ixyz_loc(idim) = indx_line  
			ixyz_db(idim)  = ixyz_loc(idim) * db_scale  

			! find deriviative if 
			! deriviative level is greater or equal to j and  phsycal 3d level is j or less
			IF( j_in <= line_deriv_lev(indx_line) .AND. & !db_find_lvl_3d( ixyz_db  ) <= j_in .AND. &
				   .NOT. BTEST(line_flags(indx_line),BND ) .AND. &
				   .NOT. BTEST(line_flags(indx_line),GHOST ) ) THEN
			
				du( mn_var:mx_var,line_flat_indx(indx_line),idim ) = 0.0_pr

!!IF( idim > 1 .AND. du( line_flat_indx(indx_line),idim ) /= 0.0_pr ) THEN
!! print *,'error du not zero '
!! end if


				indx_line_db = indx_line * (2**(j_mx_db-j_lev)) !find index relative to db coordinates

				DO ixpm = ix_lh_diff_db(indx_line_db,order,j_in ,idim,meth)%ix_l, &
						ix_lh_diff_db(indx_line_db,order,j_in ,idim,meth)%ix_h

					ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_lev-j_in))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_lev-j_in)+9*nxyz(idim),nxyz(idim))
!du(i,1)=du(i,1)+wghd_in(ixpm,ix,j_in,meth,idim)*wrk(ixp,iy,iz)
					du( mn_var:mx_var,line_flat_indx(indx_line),idim ) = du( mn_var:mx_var,line_flat_indx(indx_line),idim ) + &
						wghd_in(ixpm,indx_line,j_in,meth,idim)*line_u( mn_var:mx_var, ixp)

!!	 ixyz_loctmp = ixyz_loc
!!	 ixyz_loctmp(idim)  = ixp
!!	IF( idim ==3 ) THEN
!!							WRITE (*, '( 4(i5," ") ,  3( es15.7, " " ) )' ) &
!!								 ixyz_loc,ixp , line_u(1,ixp ),wghd_in(ixpm,indx_line,j_in,meth,idim),&
!!								 du( line_flat_indx(indx_line),idim )
!!	END IF
				END DO ! ixpm = 
			END IF
		END DO ! i=1,n_active_pts
	END DO !ln = 1, nlines
END DO ! idim = 1,dim 



END SUBROUTINE diff_aux_finest_lev_db

!
!
! Do 1st and second derivative at level j for mn_var to mx_var variables in db
! Result is put in du from 1:mx_var-mn_var+1
!
!
SUBROUTINE diff_aux_D1andD2_db (max_nxyz,du, d2u, wghd_in, wghd2_in, j_in, meth, orderD1, orderD2,  mn_var, mx_var, &
   mn_varD, mx_varD , mn_varD2, mx_varD2)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  j_in, meth, orderD1, orderD2,max_nxyz, mn_var, mx_var, mn_varD, mx_varD , mn_varD2, mx_varD2
  REAL (pr), DIMENSION (mn_varD :mx_varD , 1:nwlt,dim), INTENT (INOUT) :: du
  REAL (pr), DIMENSION (mn_varD2:mx_varD2, 1:nwlt,dim), INTENT (INOUT) :: d2u
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in, wghd2_in
  INTEGER :: i,k,ix,iy,iz,ixp,ixpm,iyp,iypm,izp,izpm,iD 
  
  INTEGER :: iD3d

  INTEGER :: idim, ln  , indx_line, indx_line_db
  REAL(pr)             :: line_u(mn_var:mx_var ,0:max_nxyz) 

  INTEGER              :: line_flags(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  INTEGER              :: line_flat_indx(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
!!  INTEGER :: ixyz_loc(1:3),ixyz_loctmp(1:3), ixyz_db(1:3)!test
  INTEGER :: db_scale!, ie

  !ie = mx_var-mn_var+1 !number of variables we are doing diff for

!ADD THIS: IF( lv_in(j_in-1)+1 < lv_in(j_in) ) THEN !we have some points on this level to do



  db_scale = (2**(j_mx_db-j_lev)) !test
!  du = 0.0_pr

!!PRINT *,'diff_aux_db j_in =', j_in
!!PRINT*,'TEST db '

DO idim = 1,dim 

	! Get lines for 3d level <= j_in+1
	CALL get_active_lines_indx( idim, j_in)

	DO ln = 1, nlines


 
  ! get points on line at 1D level j_in and below
  CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_lev  ,max_nxyz ,  &
      mn_var, mx_var , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts, n_active_pts, GET_GHOST_PTS  )  


		DO i=1,n_active_pts
			indx_line = active_pts(i)


			! find deriviative if this point has the current deriv_lev
			IF( j_in == line_deriv_lev(indx_line) .AND. .NOT. BTEST(line_flags(indx_line),GHOST ) ) THEN
			
				du( mn_varD :mx_varD , line_flat_indx(indx_line),idim  ) = 0.0_pr
				d2u(mn_varD2:mx_varD2, line_flat_indx(indx_line),idim  ) = 0.0_pr


				indx_line_db = indx_line * (2**(j_mx_db-j_lev)) !find index relative to db coordinates

				!1st deriviatve
				DO ixpm = ix_lh_diff_db(indx_line_db,orderD1,j_in ,idim,meth)%ix_l, &
						ix_lh_diff_db(indx_line_db,orderD1,j_in ,idim,meth)%ix_h

					ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_lev-j_in))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_lev-j_in)+9*nxyz(idim),nxyz(idim))

					du(mn_varD:mx_varD, line_flat_indx(indx_line),idim ) = du(mn_varD:mx_varD, line_flat_indx(indx_line),idim ) + &
						wghd_in(ixpm,indx_line,j_in,meth,idim)*line_u( mn_varD:mx_varD, ixp)
					
				END DO ! ixpm = 

				!2nd deriviative
				DO ixpm = ix_lh_diff_db(indx_line_db,orderD2,j_in ,idim,meth)%ix_l, &
						ix_lh_diff_db(indx_line_db,orderD2,j_in ,idim,meth)%ix_h

					ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_lev-j_in))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_lev-j_in)+9*nxyz(idim),nxyz(idim))

					d2u(mn_varD2:mx_varD2, line_flat_indx(indx_line),idim ) = d2u(mn_varD2:mx_varD2, line_flat_indx(indx_line),idim ) + &
						wghd2_in(ixpm,indx_line,j_in,meth,idim)*line_u( mn_varD2:mx_varD2, ixp)

				END DO ! ixpm = 
			END IF
		END DO ! i=1,n_active_pts
	END DO !ln = 1, nlines
END DO ! idim = 1,dim 



END SUBROUTINE diff_aux_D1andD2_db


!
! Do derivative at level j for mn_var to mx_var variables in db
! Result is put in du from 1:mx_var-mn_var+1
!
! Only done if deriviative level is greater or equal to j and  physical 3d level is j or less
!
SUBROUTINE diff_aux_D1andD2_finest_lev_db (max_nxyz,du, d2u, wghd_in, wghd2_in, j_in, meth, orderD1, orderD2, mn_var, mx_var, &
   mn_varD, mx_varD , mn_varD2, mx_varD2)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  j_in, meth, orderD1, orderD2,max_nxyz, mn_var, mx_var, mn_varD, mx_varD , mn_varD2, mx_varD2
  REAL (pr), DIMENSION (mn_varD :mx_varD , 1:nwlt,dim), INTENT (INOUT) :: du
  REAL (pr), DIMENSION (mn_varD2:mx_varD2, 1:nwlt,dim), INTENT (INOUT) :: d2u
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in, wghd2_in
  INTEGER :: i,k,ix,iy,iz,ixp,ixpm,iyp,iypm,izp,izpm,iD 
  INTEGER :: iD3d
  INTEGER :: idim, ln  , indx_line, indx_line_db
  REAL(pr)             :: line_u(mn_var:mx_var ,0:max_nxyz) !
  INTEGER              :: line_flags(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  INTEGER              :: line_flat_indx(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
!!  INTEGER :: ixyz_loctmp(1:3),  !test
  INTEGER :: ixyz_loc(1:3), ixyz_db(1:3)
  INTEGER :: db_scale !, ie


   db_scale = (2**(j_mx_db-j_lev)) !test

IF( j_in < j_lev ) THEN
 PAUSE
END IF

DO idim = 1,dim 

	! Get lines for 3d level <= j_lev+1
	CALL get_active_lines_indx( idim, j_in)
	!was CALL get_active_lines_indx( idim, j_lev)

	DO ln = 1, nlines



 
  ! get points on line at 1D level j_in and below
  CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_lev  ,max_nxyz ,  &
      mn_var, mx_var , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts, n_active_pts, GET_GHOST_PTS  )  


		ixyz_db(:) = lines_indx(ln,:) !test
		ixyz_loc(:) = ixyz_db(:) /db_scale !test


		DO i=1,n_active_pts
			indx_line = active_pts(i)

			ixyz_loc(idim) = indx_line  
			ixyz_db(idim)  = ixyz_loc(idim) * db_scale  

			! find deriviative if 
			! deriviative level is greater or equal to j and  phsycal 3d level is j or less
			IF( j_in <= line_deriv_lev(indx_line) .AND. & ! db_find_lvl_3d( ixyz_db  ) <= j_in .AND. &
				   .NOT. BTEST(line_flags(indx_line),BND ) .AND. &
				   .NOT. BTEST(line_flags(indx_line),GHOST ) ) THEN
			
				du( mn_varD :mx_varD , line_flat_indx(indx_line),idim  ) = 0.0_pr
				d2u(mn_varD2:mx_varD2, line_flat_indx(indx_line),idim  ) = 0.0_pr


				indx_line_db = indx_line * (2**(j_mx_db-j_lev)) !find index relative to db coordinates

				!1st deriviatve
				DO ixpm = ix_lh_diff_db(indx_line_db,orderD1,j_in ,idim,meth)%ix_l, &
						ix_lh_diff_db(indx_line_db,orderD1,j_in ,idim,meth)%ix_h

					ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_lev-j_in))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_lev-j_in)+9*nxyz(idim),nxyz(idim))
					
					du( mn_varD:mx_varD,line_flat_indx(indx_line),idim ) = du( mn_varD:mx_varD,line_flat_indx(indx_line),idim ) + &
						wghd_in(ixpm,indx_line,j_in,meth,idim)*line_u( mn_varD:mx_varD, ixp)

				END DO ! ixpm = 

				!2nd deriviative
				DO ixpm = ix_lh_diff_db(indx_line_db,orderD2,j_in ,idim,meth)%ix_l, &
						ix_lh_diff_db(indx_line_db,orderD2,j_in ,idim,meth)%ix_h

					ixp = (1-prd(idim))*(indx_line+ixpm*2**(j_lev-j_in))+ &
						prd(idim)*MOD(indx_line+ixpm*2**(j_lev-j_in)+9*nxyz(idim),nxyz(idim))

					!2nd deriviative
					d2u( mn_varD2:mx_varD2,line_flat_indx(indx_line),idim ) = d2u( mn_varD2:mx_varD2,line_flat_indx(indx_line),idim ) + &
						wghd2_in(ixpm,indx_line,j_in,meth,idim)*line_u( mn_varD2:mx_varD2, ixp)

				END DO ! ixpm = 
			END IF
		END DO ! i=1,n_active_pts
	END DO !ln = 1, nlines
END DO ! idim = 1,dim 



END SUBROUTINE diff_aux_D1andD2_finest_lev_db


SUBROUTINE diff_diag_aux (max_nxyz, du, wghd_in, lv_in, nlv_in,  len_nlv, j_in, meth, meth1, order)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: len_nlv, j_in, meth, meth1, order, max_nxyz
  INTEGER, DIMENSION (0:j_lev), INTENT (IN) :: lv_in
  INTEGER, DIMENSION (1:4,1:len_nlv), INTENT (IN) :: nlv_in
  REAL (pr), DIMENSION (1:nwlt,dim),   INTENT (INOUT) :: du
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in
  INTEGER :: i,k,ix,iy,iz,ixp,ixpm,iyp,iypm,iD,nD,idim 
  INTEGER :: ih,ix_l,ix_h,iy_l,iy_h,l,nxj,nyj,ixl,iyl
  REAL (pr) :: dum


  iD=0
  IF(ORDER == 2) iD=4

  IF(ORDER < 3) THEN
     DO k = lv_in(j_in-1)+1, lv_in(j_in)
        i = nlv_in(1,k)
        ix   = nlv_in(2,k)
        iy   = nlv_in(3,k)
        iz   = nlv_in(4,k)
        du(i,1) = wghd_in(0,ix,j_in,meth,1)
        du(i,2) = wghd_in(0,iy,j_in,meth,2)
        IF(dim==3) du(i,3) = wghd_in(0,iz,j_in,meth,3)

     END DO
  ELSE IF(ORDER == 3) THEN
     nD=n_diff
 
     DO k = lv_in(j_in-1)+1, lv_in(j_in)
        i = nlv_in(1,k)
        ix   = nlv_in(2,k)
        iy   = nlv_in(3,k)
        iz   = nlv_in(4,k)

        DO idim = 1,dim
           nxj = mxyz(idim)*2**(j_in-1)

           ! some weight are zero by definition in [-2nD-1,2nD+1]
           ih   = ix/2**(j_lev-j_in)
           ix_l=(1-prd(idim))*MAX(-2*nD-1,-ih) + prd(idim)*(-2*nD-1)
           ix_h=(1-prd(idim))*MIN(2*nD+1,nxj-ih) + prd(idim)*(2*nD+1)
           du(i,idim) = 0.0_pr
           DO l = ix_l, ix_h
              ixl = ix+l*2**(j_lev-j_in)
              ixl = (1-prd(idim))*ixl + prd(idim)*MOD(ixl+9*nxyz(idim),nxyz(idim))
              du(i,idim) = du(i,idim)+ wghd_in(l,ix,j_in,meth,idim)*wghd_in(-l,ixl,j_in,meth1,idim)
           END DO
        END DO

     END DO
  END IF
 
END SUBROUTINE diff_diag_aux

!
!
!
! apply the weights to the wlt coefficients to calculate a derivative.
!
SUBROUTINE diff_diag_bnd_aux (max_nxyz, du, wghd_in, wghd2_in, lv_in, nlv_in,  len_nlv, j_in, meth)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: len_nlv, j_in, meth,max_nxyz
  INTEGER, DIMENSION (0:j_lev), INTENT (IN) :: lv_in
  INTEGER, DIMENSION (1:4,1:len_nlv), INTENT (IN) :: nlv_in
!  INTEGER, DIMENSION (1:4*dim,1:len_nlv,0:n_df), INTENT (IN) :: nlvD_in
  REAL (pr), DIMENSION (1:nwlt,dim),   INTENT (INOUT) :: du
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in, wghd2_in
  INTEGER :: i,k,ixp,ixpm,iyp,iypm,iD,nD,idim 
  INTEGER :: ih,ix_l,ix_h,iy_l,iy_h,l,nxj,nyj,ixl,iyl
  INTEGER ::ixyz(3)
  REAL (pr) :: dum

 
  DO k = lv_in(j_in-1)+1, lv_in(j_in)
     i = nlv_in(1,k)
     ixyz(1:3) = nlv_in(2:4,k)

     DO idim = 1,dim
        IF(ixyz(idim) > 0 .AND. ixyz(idim) < nxyz(idim)) THEN
           ix_l=MIN(ixyz(idim)/2**(j_lev-j_in),2*n_diff+1)
           ix_h=MIN((nxyz(idim)-ixyz(idim))/2**(j_lev-j_in),2*n_diff+1)
           du(i,idim) = -wghd2_in(-ix_l,ixyz(idim),j_in,meth,idim)* &
                wghd_in(ix_l,0,j_in,meth,idim)/wghd_in(0,0,j_in,meth,idim) &
                -wghd2_in(ix_h,ixyz(idim),j_in,meth,idim)* &
                wghd_in(-ix_h,nxyz(idim),j_in,meth,idim)/wghd_in(0,nxyz(idim),j_in,meth,idim)
        ELSE
           du(i,idim) = 0.0_pr
        END IF
     END DO

  END DO
  
END SUBROUTINE diff_diag_bnd_aux


!
SUBROUTINE diff_diag_aux_db_OLD (max_nxyz, du, wghd_in, j_in, meth, meth1, order)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: j_in, meth, meth1, order, max_nxyz
!  INTEGER, DIMENSION (0:j_lev), INTENT (IN) :: lv_in
!  INTEGER, DIMENSION (1:4,1:len_nlv), INTENT (IN) :: nlv_in
!  INTEGER, DIMENSION (1:4*dim,1:len_nlv,0:n_df), INTENT (IN) :: nlvD_in
  REAL (pr), DIMENSION (1:nwlt,dim),   INTENT (INOUT) :: du
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in
  INTEGER :: i,k,ix,iy,iz,ixp,ixpm,iyp,iypm,iD,nD 
  INTEGER :: ih,ix_l,ix_h,iy_l,iy_h,l,nxj,nyj,ixl,iyl
  REAL (pr) :: dum

  INTEGER :: idim, ln  , indx_line, indx_line_db
  REAL(pr)             :: line_u(1:1 ,0:max_nxyz) !

  INTEGER              :: line_flags(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  INTEGER              :: line_flat_indx(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
  INTEGER :: ixyz_loc(1:3),ixyz_loctmp(1:3), ixyz_db(1:3)
  INTEGER :: db_scale


  db_scale = (2**(j_mx_db-j_lev)) !test
!  du = 0.0_pr


  iD=0
  IF(ORDER == 2) iD=4


!PRINT *,'diff_aux_db j_in ,max_nxyz ORDER ', j_in,max_nxyz,ORDER

!!PRINT*,'TEST db '

DO idim = 1,dim 

	CALL get_active_lines_indx( idim, j_in)

	DO ln = 1, nlines


    CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_lev  ,max_nxyz ,  &
      1, 1 , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts, n_active_pts, GET_GHOST_PTS  )  


		ixyz_db(:) = lines_indx(ln,:)
		ixyz_loc(:) = ixyz_db(:) /db_scale 


		DO i=1,n_active_pts
			indx_line = active_pts(i)


			! find deriviative if this point has the current deriv_lev
			IF( j_in == line_deriv_lev(indx_line) .AND. .NOT. BTEST(line_flags(indx_line),GHOST ) ) THEN
			
				du( line_flat_indx(indx_line),idim ) = 0.0_pr


				ixyz_loc(idim) = indx_line  !TEST
				!!ixyz_db(idim)  = ixyz_loc(idim) * db_scale  !TEST
				indx_line_db = indx_line * (2**(j_mx_db-j_lev)) !find index relative to db coordinates


				IF(ORDER < 3) THEN

				   du(line_flat_indx(indx_line),idim) = wghd_in(0,indx_line,j_in,meth,idim)
!PRINT *, ixyz_loc, 'du = wghd_in ', idim, wghd_in(0,indx_line,j_in,meth,idim)						
				ELSE IF(ORDER == 3) THEN
				   nD=n_diff
					 
				   nxj = mxyz(idim)*2**(j_in-1)

				   ! some weight are zero by definition in [-2nD-1,2nD+1]
				   ih   = indx_line/2**(j_lev-j_in)
				   ix_l=(1-prd(idim))*MAX(-2*nD-1,-ih) + prd(idim)*(-2*nD-1)
				   ix_h=(1-prd(idim))*MIN(2*nD+1,nxj-ih) + prd(idim)*(2*nD+1)
				   du(line_flat_indx(indx_line),idim) = 0.0_pr
				   DO l = ix_l, ix_h
					  ixl = indx_line+l*2**(j_lev-j_in)
					  ixl = (1-prd(idim))*ixl + prd(idim)*MOD(ixl+9*nxyz(idim),nxyz(idim))
					  du(line_flat_indx(indx_line),idim) = &
						du(line_flat_indx(indx_line),idim)+ wghd_in(l,indx_line,j_in,meth,idim)*wghd_in(-l,ixl,j_in,meth1,idim)
				   END DO
						
				  END IF


			END IF
		END DO ! i=1,n_active_pts
	END DO !ln = 1, nlines
END DO ! idim = 1,dim 


!OLD


 
END SUBROUTINE diff_diag_aux_db_OLD

!
!
!
! apply the weights to the wlt coefficients to calculate a derivative.
!
SUBROUTINE diff_diag_bnd_aux_db_OLD (max_nxyz, du, wghd_in, wghd2_in, j_in, meth)

  USE precision
  USE sizes
  USE share_vars
  IMPLICIT NONE
  INTEGER, INTENT(IN) ::  j_in, meth,max_nxyz
  REAL (pr), DIMENSION (1:nwlt,dim),   INTENT (INOUT) :: du
  REAL (pr), DIMENSION (-2*n_diff-1:2*n_diff+1,0:max_nxyz,j_lev,0:n_df,1:3), INTENT (IN) :: wghd_in, wghd2_in
  INTEGER :: i,k,ixp,ixpm,iyp,iypm,iD,nD
  INTEGER :: ih,ix_l,ix_h,iy_l,iy_h,l,nxj,nyj,ixl,iyl
  INTEGER ::ixyz(3)
  REAL (pr) :: dum

   INTEGER :: idim, ln  , indx_line, indx_line_db
  REAL(pr)             :: line_u(1:1 ,0:max_nxyz) !

  INTEGER              :: line_flags(0:max_nxyz)
  INTEGER              :: line_deriv_lev(0:max_nxyz)
  INTEGER              :: line_flat_indx(0:max_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:max_nxyz)
  INTEGER :: n_active_pts,active_pts(max_nxyz+1)
  INTEGER :: n_active_pts_even,active_pts_even(max_nxyz+1)
  INTEGER :: n_j_above,j_above(max_nxyz+1)
  INTEGER :: ixyz_loc(1:3),ixyz_db(1:3)
  INTEGER :: db_scale


  db_scale = (2**(j_mx_db-j_lev)) !test
!  du = 0.0_pr

!!PRINT *,'diff_aux_db j_in =', j_in
!!PRINT*,'TEST db '

DO idim = 1,dim 

	CALL get_active_lines_indx( idim, j_in)

	DO ln = 1, nlines


	 !CALL get_active_line_flags_deriv_lev( idim, j_in , 0 , j_in ,max_nxyz,   &
     !           line_flags, line_deriv_lev, line_ptrs, lines_indx(ln,:), &
     !           active_pts, n_active_pts, GET_DEL_INLST, GET_GHOST_PTS)   

  CALL get_active_line_all_lvl_le_j( idim, 0 ,j_in ,j_lev  ,max_nxyz ,  &
      1, 1 , &
     line_u, line_flags,  line_deriv_lev, line_flat_indx, line_ptrs, lines_indx(ln,:), &
     active_pts, n_active_pts, GET_GHOST_PTS  )  


		ixyz_db(:) = lines_indx(ln,:)
		ixyz_loc(:) = ixyz_db(:) /db_scale 


		DO i=1,n_active_pts
			indx_line = active_pts(i)


			! find deriviative if this point has the current deriv_lev
			IF( j_in == line_deriv_lev(indx_line) .AND. .NOT. BTEST(line_flags(indx_line),GHOST ) ) THEN
			
				
				ixyz_loc(idim) = indx_line  !TEST
				!ixyz_db(idim)  = ixyz_loc(idim) * db_scale  !TEST
				!indx_line_db = indx_line * (2**(j_mx_db-j_lev)) !find index relative to db coordinates

                IF(ixyz_loc(idim) > 0 .AND. ixyz_loc(idim) < nxyz(idim)) THEN
					ix_l=MIN(ixyz_loc(idim)/2**(j_lev-j_in),2*n_diff+1)
					ix_h=MIN((nxyz(idim)-ixyz_loc(idim))/2**(j_lev-j_in),2*n_diff+1)
					du(line_flat_indx(indx_line),idim) = -wghd2_in(-ix_l,ixyz_loc(idim),j_in,meth,idim)* &
						wghd_in(ix_l,0,j_in,meth,idim)/wghd_in(0,0,j_in,meth,idim) &
						-wghd2_in(ix_h,ixyz_loc(idim),j_in,meth,idim)* &
						wghd_in(-ix_h,nxyz(idim),j_in,meth,idim)/wghd_in(0,nxyz(idim),j_in,meth,idim)
				ELSE
					du(line_flat_indx(indx_line),idim) = 0.0_pr
				END IF

				
				
			END IF
		END DO ! i=1,n_active_pts
	END DO !ln = 1, nlines
END DO ! idim = 1,dim 

  
END SUBROUTINE diff_diag_bnd_aux_db_OLD



!
!**************************************************************************
! type = 0 - regular transform
! type = 1 - internal transform and along boundaries  
!
SUBROUTINE wlt_interpolate(u, ie,  mn_var,mx_var, j_in, j_out, nlocal, type)
  USE precision
  USE sizes
  USE share_vars
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: nlocal, j_in, j_out, type,ie, mn_var,mx_var
  REAL (pr), DIMENSION (1:nlocal,ie), INTENT (INOUT) :: u
  REAL (pr) :: c_predict
  INTEGER , DIMENSION(6)::  ibch
  INTEGER :: i,j,k,kk
  INTEGER :: ix,nx_l,nx_h,ix_even,ix_odd,ixp,ixpm,ix_l,ix_h
  INTEGER :: iy,ny_l,ny_h,iy_even,iy_odd,iyp,iypm,iy_l,iy_h
  INTEGER :: iz,nz_l,nz_h,iz_even,iz_odd,izp,izpm,iz_l,iz_h
  INTEGER :: ibndr, istep
  INTEGER :: ishift,jmin,jmax,idim


  !PRINT *, 'wlt_interpolate_db j_in, j_out, nlocal',  j_in, j_out, nlocal
  !PRINT *,''

  
  ibch = 0
  IF(type == 1) ibch = ibc

  DO i=1,lv_intrnl(j_in)
     !wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i)
  		u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) =  u(i,mn_var:mx_var)
		u_ptrs_to_db(i)%ptr%indx = i ! save linear index 
  END DO
  DO ibndr=1,2*dim
     ishift = lv_bnd(2,ibndr,j_in)-lv_bnd(0,ibndr,1)
     DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_in)
        !wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i+ishift)
  		u_ptrs_to_db(i+ishift)%ptr%u(mn_var:mx_var) =  u(i+ishift,mn_var:mx_var)
		!do not think we need to do this here DG. u_ptrs_to_db(i+ishift)%ptr%indx = i+ishift ! save linear index 
     END DO
  END DO

  !
  ! Zero out from j_in to j_out
  !
  IF( j_in < j_out ) THEN

	  DO i=lv_intrnl(j_in)+1,lv_intrnl(j_out)
		 !wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i)
  			u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) =  0.0_pr
			!u_ptrs_to_db(i)%ptr%indx = i ! save linear index 
	  END DO
	  DO ibndr=1,2*dim
		 ishift = lv_bnd(2,ibndr,j_out)-lv_bnd(0,ibndr,j_in)
		 DO i=lv_bnd(0,ibndr,j_in)+1,lv_bnd(1,ibndr,j_out)
			!wrk(indx(i,1),indx(i,2),indx(i,3)) = u(i+ishift)
  			u_ptrs_to_db(i+ishift)%ptr%u(mn_var:mx_var) =  0.0_pr
			!do not think we need to do this here DG. u_ptrs_to_db(i+ishift)%ptr%indx = i+ishift ! save linear index 
		 END DO
	  END DO

  END IF ! ( j_in < j_out )
   !db(:,:,:)%u(1) = 0.0_pr !TEST ONly 
   !db(:,:,:)%u(2) = 0.0_pr !TEST ONly 
   !db(:,:,:)%u(3) = 0.0_pr !TEST ONly 
  !CALL update_db_from_u_lev(  u , nlocal ,ie  , mn_var,mx_var , j_in )

  jmin = MIN(j_in,j_out)
  jmax = MAX(j_in,j_out)
!
!---------- forward transform -----------------------------
!
  DO j = j_in-1, jmin, -1
       !call c_wlt_trns_aux(MAXVAL(nxyz), dim , j, j_lev, nxyz,lvxyz_odd(:,:,type), nlvxyz_odd(:,:,:,type), &
       !      lvxyz_even(:,:,type), nlvxyz_even(:,:,:,type), &
       !      n_prdct , n_updt , wgh_prdct, wgh_updt,type,  wrk ,jd, prd,1 )

			         
		call c_wlt_trns_aux_db(nlocal, ie,  mn_var, mx_var, MAXVAL(nxyz), &
              j, j_lev, &
             n_prdct, n_updt ,type, jd, prd, WLT_TRNS_FWD )
  END DO

!
!----------------  inverse transform ----------------------
!
  DO j = jmin, j_out-1
        !call c_wlt_trns_aux(MAXVAL(nxyz), dim , j, j_lev, nxyz,lvxyz_odd(:,:,type), nlvxyz_odd(:,:,:,type), &
        !     lvxyz_even(:,:,type), nlvxyz_even(:,:,:,type), &
        !    n_prdct , n_updt , wgh_prdct, wgh_updt,type,  wrk ,jd, prd, -1 )

		call c_wlt_trns_aux_db(nlocal, ie,  mn_var, mx_var, MAXVAL(nxyz), &
              j, j_lev, &
             n_prdct, n_updt ,type, jd, prd, WLT_TRNS_INV )

  END DO

  

!END IF

  DO i=1,lv_intrnl(j_out)
  !   u(i) = wrk(indx(i,1),indx(i,2),indx(i,3)) 
    u(i,mn_var:mx_var) = 	u_ptrs_to_db(i)%ptr%u(mn_var:mx_var) 

  END DO
  DO ibndr=1,2*dim
     ishift = lv_bnd(2,ibndr,j_out)-lv_bnd(0,ibndr,1)
     DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_out)
  !      u(i+ishift) = wrk(indx(i,1),indx(i,2),indx(i,3))  
      u(i+ishift,mn_var:mx_var) = 	u_ptrs_to_db(i+ishift)%ptr%u(mn_var:mx_var) 

     END DO
  END DO

  !
  !******************** Cleaning wrk ***************************************
  !
  !DO i=1,lv_intrnl(jmax)
  !   wrk(indx(i,1),indx(i,2),indx(i,3)) = 0.0_pr
  !END DO
  !DO ibndr=1,2*dim
  !   DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,jmax)
  !      wrk(indx(i,1),indx(i,2),indx(i,3)) = 0.0_pr
  !   END DO
  !END DO
  !**************************************************************************
END SUBROUTINE wlt_interpolate


SUBROUTINE indices_db (nwlt_old, nwlt, nwltMbc, nwltj_old, nwltj, new_grid, j_lev_old, j_lev_new, j_mn, j_mx, ireg)
  USE precision
  USE share_vars  
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: j_mn, j_mx, ireg
  INTEGER, INTENT (INOUT) :: j_lev_new, j_lev_old, nwlt, nwltMbc, nwlt_old, nwltj, nwltj_old
  LOGICAL, INTENT (INOUT) :: new_grid
  LOGICAL :: lchk,check1,check2
  INTEGER :: i,ii,ih,j,k,l,meth,nD,type,iup,idwn
  INTEGER :: ix,ix_l,ix_h,ixpm,ix_even,ix_odd
  INTEGER :: iy,iy_l,iy_h
  INTEGER :: iz,iz_l,iz_h
  INTEGER :: jxyz(3), ixyz(3), ixyz2
  INTEGER , DIMENSION(6)::  ibch
  INTEGER :: iuph, idwnh
  INTEGER :: idim
  REAL (pr) :: dxyz(dim)

 IF (ireg == -1 ) THEN !Restart version
    nwltj=2*nwlt
    !
!NDB!    ALLOCATE(indx_old(1:nwlt,1:3))

!NDB!    ALLOCATE(nlvj(1:4,1:nwltj), lvj(0:j_lev))
!NDB!    ALLOCATE(lvxyz_odd(0:j_lev,1:3,0:1),       lvxyz_even(0:j_lev,1:3,0:1))
!NDB!    ALLOCATE(nlvxyz_odd(1:5,1:3,1:2*nwlt,0:1),nlvxyz_even(1:5,1:3,1:2*nwlt,0:1))
!NDB!    ALLOCATE(lvdxyz_odd(0:j_lev,1:3),       lvdxyz_even(0:j_lev,1:3))
!NDB!    ALLOCATE(nlvdxyz_odd(1:6,1:3,1:4*nwlt),nlvdxyz_even(1:6,1:3,1:4*nwlt))
    ALLOCATE(x(1:nwlt,1:dim))
    ALLOCATE(h(1:j_lev,1:dim))
!NDB!	wrk(0:nxyz(1),0:nxyz(2),0:jd*nxyz(3)))
!NDB!    ALLOCATE(wgh_updt(-2*n_updt:2*n_updt,0:MAXVAL(nxyz),j_lev-1,0:1,1:3))
!NDB!    ALLOCATE(wgh_prdct(-2*n_prdct:2*n_prdct,0:MAXVAL(nxyz),j_lev-1,0:1,1:3) )
    ALLOCATE(wgh_df(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz),j_lev,0:n_df,1:3))
    ALLOCATE(wgh_d2f(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz),j_lev,0:n_df,1:3) )
    wgh_df = 0.0_pr; wgh_d2f = 0.0_pr
    !
!NDB!    indx_old = 0; nlv = 0
!NDB!    nlvD = 0; lv = 0
!NDB!   lvxyz_odd = 0; lvxyz_even = 0
!NDB!    lvdxyz_odd = 0; lvdxyz_even = 0
!NDB!    i_c = .FALSE.; i_d = .FALSE.
!NDB!    DO i=1,nwlt
!NDB!       IF(dim==3) THEN
!NDB!          i_c(indx(i,1),indx(i,2),indx(i,3)) = .TRUE. 
!NDB!       ELSE IF (dim==2) THEN
!NDB!          i_c(indx(i,1),indx(i,2),:) = .TRUE.
!NDB!       ELSE
!NDB!          PRINT*, "error of dimension..."
!NDB!       END IF
 !NDB!   END DO
    x=0.0_pr;  h = 0.0_pr
    nwlt_old=0
    j_lev_old=0
    j_lev_new=j_lev
    !DG CHANGE TO RESTART WITH DIFFERENT Mxyz:   j_lev_old=j_lev ! here j_lev  is the j_lev read from the restart file. DG
 
!NDB!    indx_old = 0
    nwltj_old =0
 ELSE IF (ireg == 0) THEN !first initialization call
    j_lev = j_mn + 1 ! set current wavelet transform level to atleast minimum level
    j_lev = MIN( j_lev, j_mx ) ! set current wavelet transform level to below the max level
!NDB!    nwlt=(1-prd(1)+mxyz(1)*2**(j_lev-1))*(1-prd(2)+mxyz(2)*2**(j_lev-1))
!NDB!PRINT *,'TESTEST nwlt in wrk ver = ', nwlt
!NDB!    if( dim == 3 ) nwlt=nwlt*(1-prd(3)+mxyz(3)*2**(j_lev-1))  
    nwltj=2*nwlt 
    nxyz(1:2)=mxyz(1:2)*2**(j_lev-1) !calculate non-adaptive resolution from levels and M
    nxyz(3)=mxyz(3)*2**(jd*(j_lev-1)) !calculate non-adaptive resolution from levels and M
	maxval_nxyz = MAXVAL(nxyz)
!NDB!    ALLOCATE(indx(1:nwlt,1:3),indx_old(1:nwlt,1:3))
    ALLOCATE(nlv(1:4,1:nwlt) )
	ALLOCATE(lv(0:j_mx_db))
!DG010205!    ALLOCATE(nlvj(1:4,1:nwltj) )
    !DG not needed during intial grid adaptation.   ALLOCATE(nlvjD(1:4*dim,1:nwltj,0:n_df)
    ALLOCATE(lvj(0:j_mx_db)) !WWWWWWW
    ALLOCATE(lv_intrnl(0:j_lev),lv_bnd(0:3,1:2*dim,0:j_lev)) !changed
!NDB!    ALLOCATE(lvxyz_odd(0:j_lev,1:3,0:1),       lvxyz_even(0:j_lev,1:3,0:1) )
!NDB!    ALLOCATE(nlvxyz_odd(1:5,1:3,1:2*nwlt,0:1),nlvxyz_even(1:5,1:3,1:2*nwlt,0:1))
!NDB!    ALLOCATE(lvdxyz_odd(0:j_lev,1:3),       lvdxyz_even(0:j_lev,1:3))
    !DG not needed during intial grid adaptation.  ALLOCATE(nlvdxyz_odd(1:6,1:3,1:4*nwlt),nlvdxyz_even(1:6,1:3,1:4*nwlt))
!TEST!    ALLOCATE(x(1:nwlt,1:dim))
!NDB!    ALLOCATE(i_c(0:nxyz(1),0:nxyz(2),0:jd*nxyz(3)),i_d(0:nxyz(1),0:nxyz(2),0:jd*nxyz(3)))
    ALLOCATE(xx(0:MAXVAL(nxyz),1:dim),h(1:j_lev,1:dim) )
!NDB!	,wrk(0:nxyz(1),0:nxyz(2),0:jd*nxyz(3)))
!NDB!    ALLOCATE(wgh_updt(-2*n_updt:2*n_updt,0:MAXVAL(nxyz),j_lev-1,0:1,1:3))
!NDB!    ALLOCATE(wgh_prdct(-2*n_prdct:2*n_prdct,0:MAXVAL(nxyz),j_lev-1,0:1,1:3) )
    ALLOCATE(wgh_df(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz),j_lev,0:n_df,1:3))
    ALLOCATE(wgh_d2f(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz),j_lev,0:n_df,1:3) )
    wgh_df = 0.0_pr; wgh_d2f = 0.0_pr

    !
!NDB!    indx = 0; indx_old = 0; nlv = 0
!NDB!    lvxyz_odd = 0; lvxyz_even = 0; 
 !NDB!   lvdxyz_odd = 0; lvdxyz_even = 0; 
 !NDB!   i_c = .FALSE.; i_c(0:nxyz(1)-prd(1),0:nxyz(2)-prd(2),0:nxyz(3)-prd(3)) = .TRUE.; i_d = .FALSE.
!TEST!    x=0.0_pr;
    xx=0.0_pr;  h = 0.0_pr
    nwlt_old=0
    j_lev_old=0
    j_lev_new=j_lev
!NDB!    indx_old = 0
!NDB!    nwltj_old =0
 ELSE
!NDB!    j_lev_old = j_lev

    !
    ! Allocate large index arrays on the first time step. 
    ! (This was moved from the inititlaization call (ireg == 0) above
    !
!NDB!    IF( .NOT.  ALLOCATED(nlvjD)) ALLOCATE(nlvjD(1:4*dim,1:nwltj,0:n_df) )
!NDB!    IF( .NOT.  ALLOCATED(nlvdxyz_odd )) ALLOCATE(nlvdxyz_odd(1:6,1:3,1:4*nwlt) )
!NDB!    IF( .NOT.  ALLOCATED(nlvdxyz_even )) ALLOCATE(nlvdxyz_even(1:6,1:3,1:4*nwlt))
!NDB!    IF(nwlt /= nwlt_old ) then
!NDB!       IF(allocated(indx_old)) DEALLOCATE(indx_old)
!NDB!       ALLOCATE(indx_old(1:nwlt,1:3))
!NDB!       indx_old = 0
 !NDB!   END IF
 
 !NDB!   indx_old(1:nwlt_old,1:dim) = indx(1:nwlt_old,1:dim)
    j_lev = j_lev_new
PRINT *,'TEST 1 nwlt, nwlt_old ', nwlt, nwlt_old 
!NDB!    nwlt = COUNT( &
!NDB!         i_c(0:mxyz(1)*2**(j_lev - 1) - prd(1),0:mxyz(2)*2**(j_lev - 1) - prd(2),0:mxyz(3)*2**(jd*(j_lev - 1)) - prd(3)))
PRINT *,'TEST 1.5 nwlt, nwlt_old ', nwlt, nwlt_old ,&
     mxyz(1)*2**(j_lev - 1) - prd(1),mxyz(2)*2**(j_lev - 1) - prd(2),&
     mxyz(3)*2**(jd*(j_lev - 1)) - prd(3)

    IF(nwlt /= nwlt_old ) then
!NDB!        IF(allocated(indx)) DEALLOCATE(indx)
        IF(allocated(nlv)) DEALLOCATE(nlv)
!DG010205!        IF(allocated(nlvj)) DEALLOCATE(nlvj)
!NDB!        IF(allocated(nlvD)) DEALLOCATE(nlvD)
		ALLOCATE(nlv(1:4,1:nwlt))
!DG010205!		ALLOCATE(nlvj(1:4,1:nwltj))
!NDB!       indx = 0; nlv = 0
!DG010205!        nlvj = 0
    END IF



    IF( j_lev /= j_lev_old ) then
       IF(allocated(lv_intrnl)) DEALLOCATE(lv_intrnl) !changed
       IF(allocated(lv_bnd)) DEALLOCATE(lv_bnd) !changed
       ALLOCATE(lv_intrnl(0:j_lev),lv_bnd(0:3,1:2*dim,0:j_lev)) !changed
    END IF
 END IF
 
 

!
!-------------- mesh reassignment ---------------------------
!
!!$PRINT *,'TEST j_lev_old j_lev = ', j_lev_old ,j_lev
 IF(j_lev_old /= j_lev .OR. ireg == 0) THEN 
!!$PRINT *,'TEST doing mesh reasignment '
    nxyz(1:2)=mxyz(1:2)*2**(j_lev-1)
    nxyz(3)=mxyz(3)*2**(jd*(j_lev-1))
	maxval_nxyz = MAXVAL(nxyz)
    !
    IF (ALLOCATED(xx)) DEALLOCATE(xx)
    IF (ALLOCATED(h)) DEALLOCATE(h)
!NDB!     IF (ALLOCATED(lv)) DEALLOCATE(lv)
!NDB!     IF (ALLOCATED(lvj)) DEALLOCATE(lvj)
!NDB!     IF (ALLOCATED(lvxyz_odd)) DEALLOCATE(lvxyz_odd)
!NDB!     IF (ALLOCATED(lvxyz_even)) DEALLOCATE(lvxyz_even)
!NDB!     IF (ALLOCATED(lvdxyz_odd)) DEALLOCATE(lvdxyz_odd)
!NDB!     IF (ALLOCATED(lvdxyz_even)) DEALLOCATE(lvdxyz_even)
!    DEALLOCATE(wgh_updt,wgh_prdct,wgh_df,wgh_d2f)
!NDB!    IF (ALLOCATED(wgh_updt)) DEALLOCATE(wgh_updt)
!NDB!    IF (ALLOCATED(wgh_prdct)) DEALLOCATE(wgh_prdct)
    IF (ALLOCATED(wgh_df)) DEALLOCATE(wgh_df)
    IF (ALLOCATED(wgh_d2f)) DEALLOCATE(wgh_d2f) 
    ALLOCATE(xx(0:MAXVAL(nxyz),1:dim),h(1:j_lev,1:dim) )
!NDB!     ALLOCATE(wrk(0:nxyz(1),0:nxyz(2),0:jd*nxyz(3)))
!NDB!     ALLOCATE(lv(0:j_lev))
!NDB!     ALLOCATE(lvj(0:j_lev))
!NDB!    ALLOCATE(wgh_updt(-2*n_updt:2*n_updt,0:MAXVAL(nxyz),j_lev-1,0:1,1:3))
!NDB!    ALLOCATE(wgh_prdct(-2*n_prdct:2*n_prdct,0:MAXVAL(nxyz),j_lev-1,0:1,1:3) )
    ALLOCATE(wgh_df(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz),j_lev,0:n_df,1:3))
    ALLOCATE(wgh_d2f(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz),j_lev,0:n_df,1:3) )
!NDB!     ALLOCATE(lvxyz_odd(0:j_lev,1:3,0:1), lvxyz_even(0:j_lev,1:3,0:1))
!NDB!     ALLOCATE(lvdxyz_odd(0:j_lev,1:3), lvdxyz_even(0:j_lev,1:3))
    wgh_df = 0.0_pr; wgh_d2f = 0.0_pr
!NDB!     lvxyz_odd = 0; lvxyz_even = 0; 
!NDB!     lvdxyz_odd = 0; lvdxyz_even = 0; 
    xx=0.0_pr; wrk=0.0_pr; h = 0.0_pr; lv =0

    ! calculate dx and xx for each dim
    ! dx is delta x and xx(i,1), xx(i,2), xx(i,3) is the real space coordinates of point i
    DO idim = 1,dim
       IF(grid(idim) == 0) THEN !regular grid
          dxyz(idim)=(xyzlimits(2,idim)-xyzlimits(1,idim))/REAL(nxyz(idim),pr)
          DO i=0,nxyz(idim)
             xx(i,idim)=xyzlimits(1,idim)+dxyz(idim)*REAL(i,pr)
          END DO
       ELSE !chebechev grid
          dxyz(idim)=0.5_pr*(xyzlimits(2,idim)-xyzlimits(1,idim))
          DO i=0,nxyz(idim)
             xx(i,idim)=xyzlimits(1,idim)+dxyz(idim)*(1.0_pr-COS(pi&
                  &*REAL(i,pr)/REAL(nxyz(idim),pr)) )
          END DO
       END IF
    END DO

!PRINT *,'TEST 3 COUNT(i_c) ',  COUNT(i_c), nwlt

    ! real space distance to the next point on the next coarser level
    DO i=1,dim
       DO j=1,j_lev
          h(j,i)=(xyzlimits(2,i)-xyzlimits(1,i))/REAL(mxyz(i),pr)/2.0e0_pr**(j-1)
       END DO
    END DO


    !
    !-------- setting weights for derivatives calculation
    !
    DO meth =0, n_df
       IF(meth == 0) THEN 
          nD=1
       ELSE IF(meth == 1) THEN 
          nD=n_diff
       ELSE IF(meth == 2) THEN 
          nD=1
       ELSE IF(meth == 3) THEN 
          nD=n_diff
       ELSE IF(meth == 4) THEN 
          nD=1
       ELSE IF(meth == 5) THEN 
          nD=n_diff
       END IF
       DO j = 1, j_lev
          DO idim =1,dim
             DO ih = 0,  mxyz(idim)*2**(j-1)-prd(idim)
                ix=ih*2**(j_lev-j)
                ix_l =-MIN(ih,nD)
                ix_h = ix_l+2*nD
                ix_h = MIN(ix_h,  mxyz(idim)*2**(j-1)-ih)
                ix_l=ix_h-2*nD
                ix_l=(1-prd(idim))*MAX(MIN(ix_l,0),-ih) + prd(idim)*(-nD)
                ix_h=(1-prd(idim))*MIN(MAX(ix_h,0),mxyz(idim)*2**(j-1)-ih) + prd(idim)*(nD)
                IF       (ix_l+ix_h == 0) THEN                                        ! the middle of the domain
                   ix_l = ix_l+downwind(meth)
                   ix_h = ix_h-upwind(meth)
                ELSE IF  (ix_l+ix_h < 0 .AND. upwind(meth)==1 .AND. ix_h > 0) THEN    ! the right boundary
                   ix_l = MAX(ix_l,-ix_h-nd_assym(meth),-ih)
                ELSE IF  (ix_l+ix_h < 0 .AND. downwind(meth)==1 .AND. ix_h > 0) THEN  !  the right boundary
                   ix_l = MAX(-ix_h+1,-ih)
                ELSE IF  (ix_l+ix_h < 0 .AND. ix_h == 0) THEN                         ! right on the right boundary
                   ix_l = MAX(ix_l,-nd_assym_bnd(meth),-ih)
                ELSE IF  (ix_l+ix_h > 0 .AND. upwind(meth)==1 .AND. ix_l < 0) THEN    !  the left boundary
                   ix_h = MIN(-ix_l-1,mxyz(idim)*2**(j-1)-ih)
                ELSE IF  (ix_l+ix_h > 0 .AND. downwind(meth)==1 .AND. ix_l < 0 ) THEN !  the left boundary
                   ix_h = MIN(ix_h,-ix_l+nd_assym(meth),mxyz(idim)*2**(j-1)-ih)
                ELSE IF  (ix_l+ix_h > 0 .AND. ix_l == 0 ) THEN                        ! right on the left boundary
                   ix_h = MIN(ix_h,nd_assym_bnd(meth),mxyz(idim)*2**(j-1)-ih)             !comment if do not want reduce the order of derivative 
                END IF
                DO ixpm = ix_l, ix_h
                   wgh_df(ixpm,ix,j,meth,idim) = &
                        diff_wgh(ixpm, ix, ix_l, ix_h, 2**(j_lev-j), prd(idim), nxyz(idim), xx(0:nxyz(idim),idim), h(j,idim))
                END DO
             END DO
          END DO
          DO idim =1,dim
             DO ih = 0,  mxyz(idim)*2**(j-1)-prd(idim)
                ix=ih*2**(j_lev-j)
                ix_l =-MIN(ih,nD)
                ix_h = ix_l+2*nD
                ix_h = MIN(ix_h,  mxyz(idim)*2**(j-1)-ih)
                ix_l=ix_h-2*nD
                IF (ix_l > -nD) ix_h = ix_h+1
                IF (ix_h <  nD) ix_l = ix_l-1
                ix_l=(1-prd(idim))*MAX(ix_l,-ih) + prd(idim)*(-nD)
                ix_h=(1-prd(idim))*MIN(ix_h,mxyz(idim)*2**(j-1)-ih) + prd(idim)*(nD)
                IF(ix_l+ix_h<0) ix_l = MAX(ix_l,-ix_h-nd2_assym(meth))
                IF(ix_l+ix_h>0) ix_h = MIN(ix_h,-ix_l+nd2_assym(meth))
                IF(ix_l+ix_h < 0 .AND. ix_h == 0 ) ix_l = MAX(ix_l,-nd2_assym_bnd(meth),-ih)
                IF(ix_l+ix_h > 0 .AND. ix_l == 0 ) ix_h = MIN(ix_h,nd2_assym_bnd(meth),mxyz(idim)*2**(j-1)-ih)
                DO ixpm = ix_l, ix_h
                   wgh_d2f(ixpm,ix,j,meth,idim) = &
                        diff2_wgh(ixpm, ix, ix_l, ix_h, 2**(j_lev-j), prd(idim), nxyz(idim), xx(0:nxyz(idim),idim), h(j,idim))
                END DO
             END DO
          END DO
       END DO
    END DO
 END IF
 


 IF(nwlt == nwlt_old ) then
   new_grid = .FALSE.
 END IF
nwlt_old = nwlt
END SUBROUTINE indices_db

!
! Initialize new Field data base
!
SUBROUTINE init_DB (nwlt_old, nwlt, nwltMbc, nwltj_old, nwltj, new_grid,&
          & j_lev_old, j_lev_a, j_mn_init, j_mn, j_mx, max_nxyz, nxyz_a)
  USE precision
  USE share_vars  
  USE pde
  USE share_consts
  USE field
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: j_mn, j_mx, j_mn_init, max_nxyz, nxyz_a(1:3) 
  INTEGER, INTENT (INOUT) :: j_lev_old, nwlt, nwltMbc, nwlt_old, nwltj, nwltj_old, j_lev_a
  LOGICAL, INTENT (INOUT) :: new_grid
  INTEGER :: type




  not_ICrestart: IF( .NOT. ICrestart )  THEN
		! If not restarting 


		!Initialize new Field data base 
		CALL init_field( j_mn_init, j_mx)

		ALLOCATE( ix_lh_db(0:MAXVAL(mxyz)*2**(j_mx-1),1:3,j_mx,0:1) )
       
		CALL indices_db (nwlt_old, nwlt, nwltMbc, nwltj_old, nwltj, new_grid,&
			& j_lev_old, j_lev_a, j_mn_init, j_mx, 0)

		CALL accel_indices_db( ix_lh_db(:,:,:,:) , & 
            mxyz,n_prdct,n_updt,&
            n_assym_prdct(:),n_assym_updt(:),&
            n_assym_prdct_bnd(:),n_assym_updt_bnd(:),& 
            prd,ibc,jd,dim, MAXVAL(mxyz)*2**(j_mx-1)) 
   
 
 !Allocate field variables
		ALLOCATE (  u(1:nwlt,1:n_var),f(1:nwlt,1:n_integrated))
		f = 0.0_pr ; u = 0.0_pr
		IF(n_var_exact > 0) THEN
		    ALLOCATE ( u_ex(1:nwlt,1:n_var_exact) )
			u_ex = 0.0_pr
        END IF
		
		

	
		!
		! first call after init_field is always update_u_from_db
		! to initialize all internal indices
		! If ICrestart then this was already done in adapt_grid()
		CALL update_u_from_db( u ,nwlt ,n_var ,1 ,n_var, 1, j_mx, j_lev, MAXVAL(nxyz))

	END IF not_ICrestart 

END SUBROUTINE init_DB



SUBROUTINE weights (n_wlt )
  !--Calculates weights for volume integration based on the Trapezoid
  !--integration rule (second-order accurate).
  USE precision
  USE share_vars
  USE pde
  IMPLICIT NONE
 
  INTEGER , INTENT(IN) ::n_wlt

  INTEGER :: idim, iidim, ln  ,  indx_line, indx_flat, i, ii, iii, iiwrap, ii2, iiwrap2, j, j_curr_3d
  INTEGER :: ixyz_loc(3), ixyz_db(3)
  REAL(pr)             :: line_u(1:1 ,0:maxval_nxyz) !

  INTEGER              :: line_flags(0:maxval_nxyz)
  INTEGER              :: line_deriv_lev(0:maxval_nxyz)
  INTEGER              :: line_flat_indx(0:maxval_nxyz)
  TYPE (grid_pt_ptr)   :: line_ptrs(0:maxval_nxyz)
  INTEGER :: n_active_pts,active_pts(maxval_nxyz+1)

  

  
! weights_lev dimensioned based on  first index is total number if permuations for 1:dim directions,
! j_mn_db (module db_mod) , j_lev (module share_vars),nwlt (module sizes)
  LOGICAL (KIND = 1)   :: weights_lev(   0:2**(dim) -2, j_mn_db-1:j_lev, 1:nwlt ) 
  LOGICAL (KIND = 1)   :: found(1:nwlt,1:2**dim) !marked true if a cube is found for this location that is whole
  INTEGER              :: perm(1:dim-1,1:2**(dim-1))
  INTEGER              :: rl, prev
  REAL (pr)            :: dir(0:1) 
  integer              :: weights_lev_indx(1:2,0:dim-1)
  REAL (pr)            :: db_scale, dAh
  REAL (pr)            :: lxyz(1:dim), shft(1:2)

 
    dir(0) = -1.0_pr  !used in looking at points positive or negative from a point
	dir(1) = 1.0_pr 

	db_scale = (2**(j_mx_db-j_lev))

    dA = 0.0_pr !
	lxyz(:) = xyzlimits(2,:)-xyzlimits(1,:)
    found = .FALSE.

    weights_lev(   0, :, :)             = .TRUE.  !need to set first permuation to true to start search
    weights_lev(   1:2**(dim) -2, :, :) = .FALSE. !

	! make indexing array for weight_lev

	weights_lev_indx(1,0) = 0
	weights_lev_indx(2,0) = 0
	DO i=1,dim-1
		weights_lev_indx(1,i) = 2**i -1
		weights_lev_indx(2,i) = 2**(i+1)-2
	END DO

    !make permutations for accessing previous idim directions below.
	ii = 2**(dim-1) /2 
	iii = 1
	DO idim = 1,dim-1
	  DO i = 1,2**(dim-1) 
	     IF( MOD(i-1 , ii) == 0 ) THEN
			iii = -1 * iii 
         END IF
		 perm(idim,i) = iii
		 
	  END DO
	  ii = ii/2
    END DO
		
    DO idim = 1,dim

		CALL get_active_lines_indx( idim, j_lev)

		DO ln = 1, nlines

			!
			! Get the active points on a given line 
			! with 1D lvl in idim direction <= j
			!
			! j_mx - get pts on line associeted with level "j_mx" and below (1D level) .AND.
			! j_mn - get points associated with level j_mn and above (1D level)
			! j_lev_out - current max level in solver (j_lev) which is different then the
			!             max level internal to the db. 
			CALL get_active_line_all_lvl_le_j( idim, 1, j_lev, j_lev, maxval_nxyz,   1,1, &
     			line_u, line_flags,  line_deriv_lev, line_flat_indx ,line_ptrs, lines_indx(ln,:), &
     			active_pts, n_active_pts, NO_GHOST_PTS ) 


			ixyz_db(:) = lines_indx(ln,:) 
			ixyz_loc(:) = ixyz_db(:) /db_scale 

	 

			DO i=1,n_active_pts
                 indx_line = active_pts(i)
                 indx_flat = line_flat_indx(indx_line) !index into weights_lev, dA (same as ordering of u )

				 ixyz_loc(idim) = indx_line  
				 ixyz_db(idim)  = ixyz_loc(idim) * db_scale

				 
				 ! 3D level of current point
				 !j_curr_3d = db_find_lvl_3d(ixyz_db)
				 j_curr_3d = MAXVAL(lvl_db(ixyz_db(1:dim)))
				 j = j_lev !start at j_lev

				 DO WHILE (j >= j_curr_3d ) ! j_mn_db-1) !
					
					DO rl = 0,1 !look right and left (pos/neg) from this point

						!find location of point to the right/left on this level
						ii = indx_line+dir(rl)*2**(j_lev-j) !offset in positive or negative direction

						iiwrap = (1-prd(idim))*ii+prd(idim)*MOD(ii+9*nxyz(idim),nxyz(idim)) !wrap around if periodic


						IF( iiwrap >= 0 .AND. iiwrap <= nxyz(idim ) - prd(idim) )THEN !check we are in domain

							! check point to right/left on this level is active
							IF( BTEST(line_flags(iiwrap), ACTIVE ) )THEN
														
								! check previous dimensions from this point
								DO prev = 1,2**(idim-1)
								!weights_lev_indx(1,idim-1), weights_lev_indx(2,idim-1)
																	!
									IF( weights_lev( prev+weights_lev_indx(1,idim-1)-1, j, indx_flat          ) .AND. & !from current point
										weights_lev( prev+weights_lev_indx(1,idim-1)-1, j, line_flat_indx(iiwrap) ) &       !from r/l point
																				  ) THEN

										!if this point/plane/cube... exists
										!we are done so find dA
										IF( idim == dim ) THEN
											IF(  .NOT. found(indx_flat,rl*(2**(idim-1)) +prev ) ) THEN 
												!
												!calculate dA
												!
												dAh=1.0_pr
!IF(line_flat_indx(indx_line) == 9 ) THEN
! WRITE(*, '( "dAh = ", f30.25 )' ) dAh

!ENDIF
												!
												! do dim == idim
												!
												iidim = dim
												shft = 0.0_pr
												IF(prd(iidim) == 1 .AND. ii < 0) shft(1)=lxyz(iidim) ! for finding size in periodic case
												IF(prd(iidim) == 1 .AND. ii > nxyz(iidim)-prd(iidim)) shft(2)=lxyz(iidim)

												dAh=dAh*( dir(rl)*(xx(iiwrap,iidim)-xx(indx_line,iidim))+shft(1)+shft(2) )
!IF(line_flat_indx(indx_line) == 9 ) THEN
! WRITE(*, '( "dir(rl)*(xx(iiwrap,iidim)-xx(indx_line,iidim)) = ", f30.25 )' ) &
!	dir(rl)*(xx(iiwrap,iidim)-xx(indx_line,iidim))
!WRITE(*, '( "dir(rl)*(xx(iiwrap,iidim)-xx(indx_line,iidim))+shft(1)+shft(2) = ", f30.25 )' ) &
!	dir(rl)*(xx(iiwrap,iidim)-xx(indx_line,iidim))+shft(1)+shft(2)
!WRITE(*, '( "lxyz(iidim) = ", f30.25 )' )lxyz(iidim)
!WRITE(*, '( "shft(idim,1) = ", f30.25 )' ) shft(1)
!WRITE(*, '( "shft(idim,2) = ", f30.25 )' ) shft(2)
! WRITE(*, '( "dAh = ", f30.25 )' ) dAh

!ENDIF


												!
												! now do iidim = 1:dim-1
												!
												DO iidim = 1,dim -1

													!find location of point to the right/left on this level in previous dimensions
													ii2 = indx_line+perm(iidim, prev)*2**(j_lev-j) !offset in positive or negative direction
													iiwrap2 = (1-prd(iidim))*ii2+prd(iidim)*MOD(ii2+9*nxyz(iidim),nxyz(iidim)) !wrap around if periodic
!IF(line_flat_indx(indx_line) == 9 ) THEN
! WRITE(*, '( "dAh = ", f30.25 )' ) dAh

!ENDIF													
													shft = 0.0_pr
													IF(prd(iidim) == 1 .AND. ii2 < 0) shft(1)=lxyz(iidim) ! for finding size in periodic case
													IF(prd(iidim) == 1 .AND. ii2 > nxyz(iidim)-prd(iidim)) shft(2)=lxyz(iidim)

													dAh=dAh*( REAL(perm(iidim, prev),pr)*(xx(iiwrap2,iidim)-xx(indx_line,iidim))+shft(1)+shft(2) )

!IF(line_flat_indx(indx_line) == 9 ) THEN
!WRITE(*, '( "REAL(perm(iidim, prev),pr) = ", f30.25 )' ) &
!	REAL(perm(iidim, prev),pr) 
!WRITE(*, '( "xx(iiwrap2,iidim) = ", f30.25 )' ) &
!	xx(iiwrap2,iidim)
!WRITE(*, '( "xx(indx_line,iidim) = ", f30.25 )' ) &
!	xx(indx_line,iidim)
 
!WRITE(*, '( "REAL(perm(iidim, prev),pr)*(xx(iiwrap2,iidim)-xx(indx_line,iidim))+shft(1)+shft(2)  = ", f30.25 )' ) &
!	REAL(perm(iidim, prev),pr)*(xx(iiwrap2,iidim)-xx(indx_line,iidim))+shft(1)+shft(2) 
!WRITE(*, '( "shft(idim,1) = ", f30.25 )' ) shft(1)
!WRITE(*, '( "shft(idim,2) = ", f30.25 )' ) shft(2)
! WRITE(*, '( "dAh = ", f30.25 )' ) dAh

!ENDIF
												
												END DO

												dA(indx_flat ) = dA(indx_flat ) + dAh/2.0_pr**dim
!IF(line_flat_indx(indx_line) == 9 ) THEN
! WRITE(*, '( "dA(9) = ", f30.25 )' ) dA(indx_flat )

!ENDIF

												
												!dA(indx_flat) = dA(indx_flat) + 1.0_pr

												found(indx_flat,rl*(2**(idim-1)) +prev ) = .TRUE. !mark this plane/cube... found
											END IF
										ELSE !mark this found for next dimension

											weights_lev( weights_lev_indx(1,idim) + rl*(2**(idim-1)) +prev-1 , j, indx_flat ) = .TRUE.
										END IF

										!found = .TRUE.
									END IF
								END DO
								
							END IF ! check point to right/left on this level is active
						END IF  !( ii > 0 .AND. ii < nxyz(idim ) THEN !check we are in domain
											
					END DO !look R and L					
					j = j - 1
                 END DO ! 
				 
			END DO ! i=1,n_active_pts

		END DO ! ln = 1, nlines		

	END DO ! idim = 1,dim 

!DO i = 1,nwlt 
!ixyz_db(1:3)  = indx(i,1:3) * db_scale
!PRINT * ,i , dA(i)
!WRITE (*, '( i10," " ,   es15.4, " "  )' ) i , dA(i)
!END DO


!COMMENTED OUT TO TEST
!PRINT  *,' NO weights for testing.. !!!!'
!  dA = 1.0_pr/nwlt

 sumdA = sum(dA) ! calculate here to use in varies places

END SUBROUTINE weights


!
END MODULE wlt_trns_mod
