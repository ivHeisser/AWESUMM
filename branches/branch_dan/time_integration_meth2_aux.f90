!note that this module still usel lv_bnd
MODULE time_int_meth2_aux_mod
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE vector_util_mod
  USE elliptic_mod
  IMPLICIT NONE

CONTAINS 


FUNCTION nl(u1, u2, nlocal, jlev, meth, itype)
  USE precision
  USE pde
  USE util_mod
  !phasing this out  USE sgs_models
  IMPLICIT NONE

  INTEGER                             :: nlocal, jlev, meth,itype
  REAL (pr), DIMENSION (nlocal,dim)   :: u1, u2
  REAL (pr), DIMENSION (nlocal,dim)   :: nl

  INTEGER                             :: idim
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3)) :: w
  REAL (pr), DIMENSION (nlocal,dim)   :: du, d2u
  REAL (pr), DIMENSION (nlocal,dim)   :: u1_loc, u2_loc



  u1_loc = u1
  u2_loc = u2
    
  IF( ExplicitFilterNL ) THEN
     PRINT *,' NL = u_grid u_grid'
     CALL wlt_filt_wmask(u1_loc(:,dim) ,dim,u_g_mdl_gridfilt_mask)
     CALL wlt_filt_wmask(u2_loc(:,dim) ,dim,u_g_mdl_gridfilt_mask)
  
  END IF


  IF (itype == 0) THEN !--Standard form
     DO idim = 1, dim
        CALL c_diff_fast (u2_loc(:,idim), du, d2u, jlev, nlocal,meth, 10, 1, 1, 1)
        nl(:,idim) = (u1_loc(:,1) + Umn(1)) * du(:,1) + (u1_loc(:,2) +Umn(2)) * du(:,2) 
        IF (dim==3) nl(:,idim) = nl(:,idim) + (u1_loc(:,3) +Umn(3)) * du(:,3)

     END DO
  ELSE IF (itype == 1) THEN !--Rotational form
     w = curl (u2_loc, nlocal, jlev, meth)
     IF(dim==2) THEN
        nl(:,1) = -(u1_loc(:,2)+Umn(2)) * w(:,1) 
        nl(:,2) =  (u1_loc(:,1)+Umn(1)) * w(:,1)
     ELSE IF(dim==3) THEN
        nl = cross_prod(w,u1_loc,nlocal)
     END IF
  ELSE IF (itype == 2) THEN !--Conservation form
     DO idim = 1, dim
        du(:,1) = (u1_loc(:,1)+Umn(1))*(u2_loc(:,idim)+Umn(idim))
        du(:,2) = (u1_loc(:,2)+Umn(2))*(u2_loc(:,idim)+Umn(idim))
        IF(dim==3)  du(:,3) = (u1_loc(:,3)+Umn(3))*(u2_loc(:,idim)+Umn(idim))
        nl(:,idim) = div(du,nlocal,jlev,meth+4)
     END DO
  END IF 


END FUNCTION nl


!--**********************************
!--Begin subroutines to solve Lu(u)=f
!--**********************************

FUNCTION Ltime1 (jlev, u, nlocal, ne, meth, clip)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
  INTEGER :: i, ii, ie, shift
  REAL (pr), DIMENSION (nlocal*ne) :: u
  REAL (pr), DIMENSION (nlocal*ne) :: Ltime1
  REAL (pr), DIMENSION (nlocal,dim) :: du, d2u


  DO ie = 1, ne
     shift = (ie-1) * nlocal
     CALL c_diff_fast (u(shift+1:shift+nlocal), du, d2u, jlev, nlocal, meth, 11, 1, 1, 1)
     Ltime1(shift+1:shift+Nwlt_lev(jlev,0)) = u(shift+1:shift+Nwlt_lev(jlev,0)) * (1.0_pr/dt + penal(1:Nwlt_lev(jlev,0))) &
          - nu * SUM(d2u(1:Nwlt_lev(jlev,0),:),2)
!SUM along second dim, CHECK...

     !--Boundary points
     IF(SUM(nbnd) /= 0) THEN
        DO ii = 1, 2*dim
           IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
              Ltime1(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary  (x==xmax)
              Ltime1(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary (y==ymin)
              Ltime1(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary  (y==ymax)
              Ltime1(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
              Ltime1(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) - &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))
           ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
              Ltime1(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) + &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))
           END IF
        END DO
     END IF
  END DO
END FUNCTION Ltime1

FUNCTION Ltime1_diag (jlev, u, nlocal, ne, meth, clip)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
  INTEGER :: i, ii, ie, j, jj, k, shift
  REAL (pr), DIMENSION (nlocal*ne) :: u
  REAL (pr), DIMENSION (nlocal*ne) :: Ltime1_diag
  REAL (pr), DIMENSION (nlocal,dim) :: du, d2u



  DO ie = 1, ne
     shift = nlocal * (ie-1)
     CALL c_diff_diag (du, d2u, jlev, nlocal, meth, meth, 11)
     Ltime1_diag(shift+1:shift+Nwlt_lev(jlev,0)) = 1.0_pr/dt  + penal(1:Nwlt_lev(jlev,0)) - nu*SUM(d2u(1:Nwlt_lev(jlev,0),:),2)

     !--Boundary points
     IF(SUM(nbnd) /= 0) THEN
        DO ii = 1, 2*dim
           IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
              Ltime1_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary (x==xmax)
              Ltime1_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary (y==ymin)
              Ltime1_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary (y==ymax)
              Ltime1_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
              Ltime1_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)-1.0_pr
           ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary(z==zmax)
              Ltime1_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)+1.0_pr
           END IF
        END DO
     END IF
  END DO
END FUNCTION Ltime1_diag

FUNCTION Ltime2 (jlev, u, nlocal, ne, meth, clip)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
  INTEGER :: i, ii, ie, shift
  REAL (pr), DIMENSION (nlocal*ne) :: u
  REAL (pr), DIMENSION (nlocal*ne) :: Ltime2
  REAL (pr), DIMENSION (nlocal,dim) :: du, d2u



  DO ie = 1, ne
     shift = (ie-1) * nlocal
     CALL c_diff_fast (u(shift+1:shift+nlocal), du, d2u, jlev, nlocal, meth, 11, 1, 1, 1)
     Ltime2(shift+1:shift+Nwlt_lev(jlev,0)) = u(shift+1:shift+Nwlt_lev(jlev,0)) * (1.5_pr/dt + penal(1:Nwlt_lev(jlev,0))) &
          - nu * SUM(d2u(1:Nwlt_lev(jlev,0),:),2)
     !--Boundary points
     IF(SUM(nbnd) /= 0) THEN
        DO ii = 1, 2*dim
           IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary   (x==xmin)
              Ltime2(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))!for wall BC

           ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary (x==xmax)
              Ltime2(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))!for wall BC

           ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary(y==ymin)
              Ltime2(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = & 
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary (y==ymax)
              Ltime2(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
              Ltime2(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev),3) - &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))
           ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
              Ltime2(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev),3) + &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))
           END IF
        END DO
     END IF
  END DO
END FUNCTION Ltime2

FUNCTION Ltime2_diag (jlev, u, nlocal, ne, meth, clip)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
  INTEGER :: i, ii, ie, j, jj, k, shift
  REAL (pr), DIMENSION (nlocal*ne) :: u
  REAL (pr), DIMENSION (nlocal*ne) :: Ltime2_diag
  REAL (pr), DIMENSION (nlocal,dim) :: du, d2u



  DO ie = 1, ne
     shift = nlocal * (ie-1)
     CALL c_diff_diag (du, d2u, jlev, nlocal, meth, meth, 11)
     Ltime2_diag(shift+1:shift+Nwlt_lev(jlev,0)) = 1.5_pr/dt + penal(1:Nwlt_lev(jlev,0)) - nu*SUM(d2u(1:Nwlt_lev(jlev,0),:),2)

     !--Boundary points
     IF(SUM(nbnd) /= 0) THEN
        DO ii = 1, 2*dim
           IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
              Ltime2_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary (x==xmax)
              Ltime2_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary (y==ymin)
              Ltime2_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary (y==ymax)
              Ltime2_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr !for wall BC

           ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
              Ltime2_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)-1.0_pr
           ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
              Ltime2_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)+1.0_pr
           END IF
        END DO
     END IF
  END DO
END FUNCTION Ltime2_diag

FUNCTION Ltime3 (jlev, u, nlocal, ne, meth, clip)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
  INTEGER :: i, ii, ie, shift
  REAL (pr), DIMENSION (nlocal*ne) :: u
  REAL (pr), DIMENSION (nlocal*ne) :: Ltime3
  REAL (pr), DIMENSION (nlocal,dim)  :: dd, vel, du, d2u, u_loc




  !--Semi-implicit nonlinear term
  DO ie = 1, dim
     shift = (ie-1) * nlocal
     vel(:,ie) = u(shift+1:shift+nlocal)
  END DO
  u_loc(1:Nwlt_lev(jlev,0),1:dim) = u_star(1:Nwlt_lev(jlev,0),1:dim)
  DO ii = 1, 2*dim
     u_loc(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),1:dim)  = u_star(lv_bnd(0,ii,1):lv_bnd(1,ii,jlev),1:dim)
  END DO


  dd = nl(u_loc, vel, nlocal, jlev, meth, inl)


  DO ie = 1, ne
     shift = (ie-1) * nlocal
     CALL c_diff_fast (u(shift+1:shift+nlocal), du, d2u, jlev, nlocal, meth, 11, 1, 1, 1)
     Ltime3(shift+1:shift+Nwlt_lev(jlev,0)) = u(shift+1:shift+Nwlt_lev(jlev,0)) * (1.5_pr/dt + penal(1:Nwlt_lev(jlev,0))) &
          - nu * SUM(d2u(1:Nwlt_lev(jlev,0),:),2) + dd(1:Nwlt_lev(jlev,0),ie)
     !--Boundary points
     IF(SUM(nbnd) /= 0) THEN
        DO ii = 1, 2*dim
           IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
              Ltime3(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary (x==xmax)
              Ltime3(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary (y==ymin)
              Ltime3(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary (y==ymax)
              Ltime3(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
              Ltime3(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) !for wall BC

           ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
              Ltime3(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3) + &
                   u(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev))
           END IF
        END DO
     END IF
  END DO

END FUNCTION Ltime3

FUNCTION Ltime3_diag (jlev, u, nlocal, ne, meth, clip)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: jlev, nlocal, ne, meth, clip
  INTEGER :: i, ii, ie, j, jj, k, shift
  REAL (pr), DIMENSION (nlocal*ne) :: u
  REAL (pr), DIMENSION (nlocal*ne) :: Ltime3_diag
  REAL (pr), DIMENSION (nlocal,dim) :: du, d2u



  DO ie = 1, ne
     shift = nlocal * (ie-1)
     CALL c_diff_diag (du, d2u, jlev, nlocal, meth, meth, 11)
     Ltime3_diag(shift+1:shift+Nwlt_lev(jlev,0)) = 1.5_pr/dt + penal(1:Nwlt_lev(jlev,0)) - nu*SUM(d2u(1:Nwlt_lev(jlev,0),:),2)

     !--Boundary points
     IF(SUM(nbnd) /= 0) THEN
        DO ii = 1, 2*dim
           IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN      !--Left boundary  (x==xmin)
              Ltime3_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr  !for wall BC

           ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN !--Right boundary (x==xmax)
              Ltime3_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr  !for wall BC

           ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN !--Bottom boundary  (y==ymin)
              Ltime3_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr  !for wall BC

           ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN !--Top boundary (y==ymax)
              Ltime3_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = 1.0_pr  !for wall BC

           ELSE IF(ibnd(ii) == 5 .AND. ibc(5)==1 .AND. dim==3) THEN !--Front boundary (z==zmin)
              Ltime3_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)-1.0_pr
           ELSE IF(ibnd(ii) == 6 .AND. ibc(6)==1 .AND. dim==3) THEN !--Behind boundary (z==zmax)
              Ltime3_diag(shift+lv_bnd(2,ii,jlev):shift+lv_bnd(3,ii,jlev)) = du(lv_bnd(2,ii,jlev):lv_bnd(3,ii,jlev),3)+1.0_pr
           END IF
        END DO
     END IF
  END DO
END FUNCTION Ltime3_diag


!--**********************************
!--End subroutines for Lu(u)=f solver
!--**********************************
END MODULE time_int_meth2_aux_mod
