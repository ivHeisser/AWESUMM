MODULE pde_mod 
  USE wlt_trns_mod
  !USE time_int_meth2_mod
CONTAINS
!--******************************** 
!--Subroutines defining PDE
!--********************************






!--********************************  
! Arguments
! u         - field on adaptive grid
! nwlt      - number of active points
! ieq       - number of equations
! t         - current time
! ireg      - 0 initial conditions, 1 - boundary conditions, -1 - ???
!
! Global variables used
! ifn       - number of equations
! x()
! xO
! y0
!--******************************** 
SUBROUTINE BC  (u, nwlt, ieq, t_local)
  USE precision
  USE share_vars
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt, ieq
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  INTEGER :: i,ii,ix,iy,ib
  REAL (pr) ::   xloc,yloc,zloc !used in 3D angular convection

 


  IF (ifn == -1) THEN ! Poisson equation
     IF(SUM(nbnd) > 0) THEN
        nb=nwlt - SUM(nbnd)
        IF(BCtype==0 .OR. BCtype ==2) THEN !Dirichlet BC
           IF( dim == 2 ) THEN
              u(nb+1:nwlt,1) = 1.0_pr+exp(-0.5_pr/nu*( (x(nb+1:nwlt,1)-x0)**2 + &
                   (x(nb+1:nwlt,2)-y0)**2 ) ) 
           ELSE  IF( dim == 3 ) THEN
              u(nb+1:nwlt,1) = 1.0_pr+exp(-0.5_pr/nu*( (x(nb+1:nwlt,1)-x0)**2 + &
                   (x(nb+1:nwlt,2)-y0)**2 + (x(nb+1:nwlt,3)-z0)**2 ) )
              IF ( n_integrated == 2 ) THEN
                 u(nb+1:nwlt,2) = 1.0_pr+exp(-0.5_pr/nu1*( (x(nb+1:nwlt,1)-x1)**2 + &
                      (x(nb+1:nwlt,2)-y1)**2 + (x(nb+1:nwlt,3)-z1)**2 ) )
              END IF
           END IF

!!$              u(nb+1:nwlt,2) = 1.0_pr+exp(-0.5_pr/nu1*( (x(nb+1:nwlt,1)-x1)**2 + (x(nb+1:nwlt,2)-y1)**2 ) )
!!$              u(nb+1:nwlt,1) = COS(pi*nu*(x(nb+1:nwlt,1)-x0))*COS(pi*nu*(x(nb+1:nwlt,2)-y0)) 
!!$              u(nb+1:nwlt,2) = COS(pi*nu1*(x(nb+1:nwlt,1)-x1))*COS(pi*nu1*(x(nb+1:nwlt,2)-y1)) 
!!$              u(nb+1:nwlt,1) = exp(-0.5_pr/nu *( (SIN(pi*(x(nb+1:nwlt,1)-x0)))**2 + (SIN(pi*(x(nb+1:nwlt,2)-y0)))**2 ) ) 
!!$              u(nb+1:nwlt,2) = exp(-0.5_pr/nu1*( (SIN(pi*(x(nb+1:nwlt,1)-x1)))**2 + (SIN(pi*(x(nb+1:nwlt,2)-y1)))**2 ) ) 
        ELSE IF(BCtype==1) THEN  !Neuman BC 
           u(nb+1:nwlt,1) = 0.0_pr
!!$              u(nb+1:nwlt,2) = 0.0_pr
        END IF
        IF(BCtype==2) THEN  !Mixed BC 
           DO ii=1,2*dim
              IF(ibnd(ii) == 1 .AND. ibc(1)==1) THEN 
                 !left:
                 u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.0_pr
!!$                    u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2) = 0.0_pr
              ELSE IF(ibnd(ii) == 2 .AND. ibc(2)==1) THEN 
                 !right boundary
                 u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.0_pr
!!$                    u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2) = 0.0_pr
              ELSE IF(ibnd(ii) == 3 .AND. ibc(3)==1) THEN 
                 !bottom boundary
                 u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.0_pr
!!$                    u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2) = 0.0_pr
              ELSE IF(ibnd(ii) == 4 .AND. ibc(4)==1) THEN 
                 !top boundary
!!$                    u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),1) = 0.0_pr
!!$                    u(lv_bnd(2,ii,j_lev):lv_bnd(3,ii,j_lev),2) = 0.0_pr
              END IF
           END DO
        END IF
     END IF
  ELSE IF (ifn == 0) THEN
     nub = nu
     nb=nwlt - SUM(nbnd)
     DO ib=1,2*dim
        IF(ibnd(ib) == 1 .AND. ibc(1)==1) THEN 
           !left:
           DO i=nb+1,nb+nbnd(1)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
        ELSE IF(ibnd(ib) == 2 .AND. ibc(2)==1) THEN 
           !right boundary
           DO i=nb+1,nb+nbnd(2)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
        ELSE IF(ibnd(ib) == 3 .AND. ibc(3)==1) THEN 
           !bottom boundary
           DO i=nb+1,nb+nbnd(3)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
        ELSE IF(ibnd(ib) == 4 .AND. ibc(4)==1) THEN 
           !top boundary
           DO i=nb+1,nb+nbnd(4)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
        END IF
        nb=nb+nbnd(ibnd(ib))
     END DO
  ELSE IF (ifn == 1  ) THEN !use same bc for linear convection
     nb=nwlt - SUM(nbnd)
     DO ib=1,2*dim
        IF(ibnd(ib) == 1 .AND. ibc(1)==1) THEN 
           !left:
           u(nb+1:nb+nbnd(1),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(1),1)-x0-u0*COS (theta)*t_local)**2 + &
                (x(nb+1:nb+nbnd(1),2)-y0-u0*SIN (theta)*t_local)**2 ) )
        ELSE IF(ibnd(ib) == 2 .AND. ibc(2)==1) THEN 
           !right boundary
           u(nb+1:nb+nbnd(2),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(2),1)-x0-u0*COS (theta)*t_local)**2 + &
                (x(nb+1:nb+nbnd(2),2)-y0-u0*SIN (theta)*t_local)**2 ) )
        ELSE IF(ibnd(ib) == 3 .AND. ibc(3)==1) THEN 
           !bottom boundary
           u(nb+1:nb+nbnd(3),1) =exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(3),1)-x0-u0*COS (theta)*t_local)**2 + &
                (x(nb+1:nb+nbnd(3),2)-y0-u0*SIN (theta)*t_local)**2 ) )
        ELSE IF(ibnd(ib) == 4 .AND. ibc(4)==1) THEN 
           !top boundary
           u(nb+1:nb+nbnd(4),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(4),1)-x0-u0*COS (theta)*t_local)**2 + &
                (x(nb+1:nb+nbnd(4),2)-y0-u0*SIN (theta)*t_local)**2 ) )
        END IF
        nb=nb+nbnd(ibnd(ib))
     END DO
  ELSE IF (ifn == 2) THEN
     nb=nwlt - SUM(nbnd)
     DO ib=1,2*dim
        IF(ibnd(ib) == 1 .AND. ibc(1)==1) THEN 
           !left:
           nub = nu
           DO i=nb+1,nb+nbnd(1)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
           nub = nu1
           DO i=nb+1,nb+nbnd(1)
              u(i,2) = u_burgers (x(i,1) * COS (theta1) + x(i,2) * SIN (theta1), t_local)
           END DO
        ELSE IF(ibnd(ib) == 2 .AND. ibc(2)==1) THEN 
           !right boundary
           nub = nu
           DO i=nb+1,nb+nbnd(2)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
           nub = nu1
           DO i=nb+1,nb+nbnd(2)
              u(i,2) = u_burgers (x(i,1) * COS (theta1) + x(i,2) * SIN (theta1), t_local)
           END DO
        ELSE IF(ibnd(ib) == 3 .AND. ibc(3)==1) THEN 
           !bottom boundary
           nub = nu
           DO i=nb+1,nb+nbnd(3)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
           nub = nu1
           DO i=nb+1,nb+nbnd(3)
              u(i,2) = u_burgers (x(i,1) * COS (theta1) + x(i,2) * SIN (theta1), t_local)
           END DO
        ELSE IF(ibnd(ib) == 4 .AND. ibc(4)==1) THEN 
           !top boundary
           nub = nu
           DO i=nb+1,nb+nbnd(4)
              u(i,1) = u_burgers (x(i,1) * COS (theta) + x(i,2) * SIN (theta), t_local)
           END DO
           nub = nu1
           DO i=nb+1,nb+nbnd(4)
              u(i,2) = u_burgers (x(i,1) * COS (theta1) + x(i,2) * SIN (theta1), t_local)
           END DO
        END IF
        nb=nb+nbnd(ibnd(ib))
     END DO
  ELSE IF (ifn == 3 ) THEN !use same bc for angular convection
     nb=nwlt - SUM(nbnd)
     DO ib=1,2*dim
        IF(ibnd(ib) == 1 .AND. ibc(1)==1) THEN 
           !left:
           u(nb+1:nb+nbnd(1),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(1),1)-u0* theta*t_local)**2 +&
                (x(nb+1:nb+nbnd(1),2)-u0*(-theta)*t_local)**2 ) )
        ELSE IF(ibnd(ib) == 2 .AND. ibc(2)==1) THEN 
           !right boundary
           u(nb+1:nb+nbnd(2),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(2),1)-u0* theta*t_local)**2 +&
                (x(nb+1:nb+nbnd(2),2)-u0*(-theta)*t_local)**2 ) )
        ELSE IF(ibnd(ib) == 3 .AND. ibc(3)==1) THEN 
           !bottom boundary
           u(nb+1:nb+nbnd(3),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(3),1)-u0* theta*t_local)**2 +&
                (x(nb+1:nb+nbnd(3),2)-u0*(-theta)*t_local)**2 ) )
        ELSE IF(ibnd(ib) == 4 .AND. ibc(4)==1) THEN 
           !top boundary
           u(nb+1:nb+nbnd(4),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(4),1)-u0* theta*t_local)**2 +&
                (x(nb+1:nb+nbnd(4),2)-u0*(-theta)*t_local)**2 ) )
        END IF
        nb=nb+nbnd(ibnd(ib))
     END DO
  ELSE IF (ifn == 4  ) THEN !  bc for 3D linear convection
!!$        nb=nwlt - SUM(nbnd)
!!$        DO ib=1,4
!!$           IF(ibnd(ib) == 1 .AND. ibc(1)==1) THEN 
!!$              !left:
!!$              u(nb+1:nb+nbnd(1),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(1),1)-x0-u0*COS (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(1),2)-y0-u0*SIN (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(1),3)-z0-u0*SIN (theta)*t)**2 ) )
!!$           ELSE IF(ibnd(ib) == 2 .AND. ibc(2)==1) THEN 
!!$              !right boundary
!!$              u(nb+1:nb+nbnd(2),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(2),1)-x0-u0*COS (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(2),2)-y0-u0*SIN (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(2),3)-z0-u0*SIN (theta)*t)**2 ) )
!!$           ELSE IF(ibnd(ib) == 3 .AND. ibc(3)==1) THEN 
!!$              !bottom boundary
!!$              u(nb+1:nb+nbnd(3),1) =exp(-0.5_pr/nu*(  (x(nb+1:nb+nbnd(3),1)-x0-u0*COS (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(3),2)-y0-u0*SIN (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(3),3)-z0-u0*SIN (theta)*t)**2 ) )
!!$           ELSE IF(ibnd(ib) == 4 .AND. ibc(4)==1) THEN 
!!$              !top boundary
!!$              u(nb+1:nb+nbnd(4),1) = exp(-0.5_pr/nu*( (x(nb+1:nb+nbnd(4),1)-x0-u0*COS (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(4),2)-y0-u0*SIN (theta)*t)**2 + &
!!$                                                      (x(nb+1:nb+nbnd(4),3)-z0-u0*SIN (theta)*t)**2 ) )
!!$           END IF
!!$           nb=nb+nbnd(ibnd(ib))
!!$        END DO
  ELSE IF (ifn == 5 ) THEN !3D angular convection
     nb=nwlt - SUM(nbnd)

     xloc = -r0*COS(omega*(t_local-t00))*SIN(phi) - r0*SIN(omega*(t_local-t00))*SIN(theta)*COS(phi) +&
          S*COS(theta)*COS(phi)
     yloc =  r0*COS(omega*(t_local-t00))*COS(phi) - r0*SIN(omega*(t_local-t00))*SIN(theta)*SIN(phi) +&
          S*COS(theta)*SIN(phi)
     zloc = r0*SIN(omega*(t_local-t00))*COS(theta) + S*SIN(theta)


     DO ib=1,2*dim
        IF(ibnd(ib) == 1 .AND. ibc(1)==1) THEN 
           !left: x = xmin
           u(nb+1:nb+nbnd(1),1) = A/(t_local + (nu1/nu))**(3/2) * &
                exp(( (x(nb+1:nb+nbnd(1),1)-xloc)**2 + (x(nb+1:nb+nbnd(1),2)-yloc)**2 + &
                (x(nb+1:nb+nbnd(1),3)-zloc)**2 )/(-4*(nu1-nu*t_local)) )
        ELSE IF(ibnd(ib) == 2 .AND. ibc(2)==1) THEN 
           !right boundary x = xmax
           u(nb+1:nb+nbnd(2),1) = A/(t_local + (nu1/nu))**(3/2) * &
                exp(( (x(nb+1:nb+nbnd(2),1)-xloc)**2 + (x(nb+1:nb+nbnd(2),2)-yloc)**2 + &
                (x(nb+1:nb+nbnd(2),3)-zloc)**2 )/(-4*(nu1-nu*t_local)) )
        ELSE IF(ibnd(ib) == 3 .AND. ibc(3)==1) THEN 
           !bottom boundary y = ymin
           u(nb+1:nb+nbnd(3),1) = A/(t_local + (nu1/nu))**(3/2) * &
                exp(( (x(nb+1:nb+nbnd(3),1)-xloc)**2 + (x(nb+1:nb+nbnd(3),2)-yloc)**2 + &
                (x(nb+1:nb+nbnd(3),3)-zloc)**2 )/(-4*(nu1-nu*t_local)) )
        ELSE IF(ibnd(ib) == 4 .AND. ibc(4)==1) THEN 
           !top boundary  y = ymax
           u(nb+1:nb+nbnd(4),1) = A/(t_local + (nu1/nu))**(3/2) * &
                exp(( (x(nb+1:nb+nbnd(4),1)-xloc)**2 + (x(nb+1:nb+nbnd(4),2)-yloc)**2 + &
                (x(nb+1:nb+nbnd(4),3)-zloc)**2 )/(-4*(nu1-nu*t_local)) )
        ELSE IF(ibnd(ib) == 5 .AND. ibc(5)==1) THEN 
           !bottom boundary z = zmin
           u(nb+1:nb+nbnd(5),1) = A/(t_local + (nu1/nu))**(3/2) * &
                exp(( (x(nb+1:nb+nbnd(5),1)-xloc)**2 + (x(nb+1:nb+nbnd(5),2)-yloc)**2 + &
                (x(nb+1:nb+nbnd(5),3)-zloc)**2 )/(-4*(nu1-nu*t_local)) )
        ELSE IF(ibnd(ib) == 6 .AND. ibc(6)==1) THEN 
           !top boundary  z = zmax
           u(nb+1:nb+nbnd(6),1) = A/(t_local + (nu1/nu))**(3/2) * &
                exp(( (x(nb+1:nb+nbnd(6),1)-xloc)**2 + (x(nb+1:nb+nbnd(6),2)-yloc)**2 + &
                (x(nb+1:nb+nbnd(6),3)-zloc)**2 )/(-4*(nu1-nu*t_local)) )
        END IF
        nb=nb+nbnd(ibnd(ib))
     END DO
  END IF

END SUBROUTINE BC


!--********************************  
! Arguments
! u         - field on adaptive grid
! nwlt      - number of active points
! ieq       - number of equations
! t         - current time
!
! Global variables used
! ifn       -  equation to use
! x()
! xO
! y0
!--********************************
SUBROUTINE elliptic_rhs(u, nwlt, ieq, t_local)
  USE precision
  USE share_vars
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt, ieq
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  INTEGER :: i,ii,ix,iy,ib
  REAL (pr) ::   xloc,yloc,zloc !used in 3D angular convection


  IF (ifn == -1) THEN ! force on rhs of poisson equation
     IF( dim == 2 ) THEN
        u(:,1) =-(2.0_pr-(x(:,1)-x0)**2/nu - (x(:,2)-y0)**2/nu )/nu* &           
             exp(-0.5_pr/nu*( (x(:,1)-x0)**2 + (x(:,2)-y0)**2 ) ) 
     ELSE IF (dim == 3 ) THEN
        u(:,1) =-(3.0_pr-(x(:,1)-x0)**2/nu - (x(:,2)-y0)**2/nu - (x(:,3)-z0)**2/nu )/nu* &
             exp(-0.5_pr/nu*( (x(:,1)-x0)**2 + (x(:,2)-y0)**2 + (x(:,3)-z0)**2  ) ) 
        IF ( n_integrated == 2 ) THEN
           u(:,2) =-(3.0_pr-(x(:,1)-x1)**2/nu1 - (x(:,2)-y1)**2/nu1 -(x(:,3)-z1)**2/nu1 )/nu1* &
                exp(-0.5_pr/nu1*( (x(:,1)-x1)**2 + (x(:,2)-y1)**2 + (x(:,3)-z1)**2  ) ) 
        END IF
     END IF
!!$        u(:,2) =-(2.0_pr-(x(:,1)-x1)**2/nu1 - (x(:,2)-y1)**2/nu1 )/nu1* &
!!$                 exp(-0.5_pr/nu1*( (x(:,1)-x1)**2 + (x(:,2)-y1)**2 ) )
!!$        u(:,1) =-2.0_pr*(pi*nu )**2*cos(pi*nu*(x(:,1)-x0))*cos(pi*nu*(x(:,2)-y0))
!!$        u(:,2) =-2.0_pr*(pi*nu1)**2*cos(pi*nu1*(x(:,1)-x1))*cos(pi*nu1*(x(:,2)-y1))
!!$        u(:,1) = -pi**2/nu *( COS(2.0_pr*pi*(x(:,1)-x0)) - 0.25_pr/nu *(SIN(2.0_pr*pi*(x(:,1)-x0)))**2      &
!!$                             +COS(2.0_pr*pi*(x(:,2)-y0)) - 0.25_pr/nu *(SIN(2.0_pr*pi*(x(:,2)-y0)))**2 )    &
!!$                             *EXP(-0.5_pr/nu *( (SIN(pi*(x(:,1)-x0)))**2 + (SIN(pi*(x(:,2)-y0)))**2 ) ) 
!!$        u(:,2) = -pi**2/nu1*( COS(2.0_pr*pi*(x(:,1)-x1)) - 0.25_pr/nu1*(SIN(2.0_pr*pi*(x(:,1)-x1)))**2      &
!!$                             +COS(2.0_pr*pi*(x(:,2)-y1)) - 0.25_pr/nu1*(SIN(2.0_pr*pi*(x(:,2)-y1)))**2 )    &
!!$                             *EXP(-0.5_pr/nu1*( (SIN(pi*(x(:,1)-x1)))**2 + (SIN(pi*(x(:,2)-y1)))**2 ) ) 
  END IF



END SUBROUTINE elliptic_rhs

! find Right Hand Side of the problem
FUNCTION rhs (u, t_local)
  USE precision
  USE sizes
  USE pde
  USE share_kry
  IMPLICIT NONE
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (ng,ne) :: u
  REAL (pr), DIMENSION (nwlt,ne) :: uh
  REAL (pr), DIMENSION (nwlt,dim) :: du, duxy, d2u
  REAL (pr), DIMENSION (n) :: rhs
  INTEGER :: i, ix, iy
  


  uh(1:ng,1:ne)=u(1:ng,1:ne)
  CALL BC  (uh, nwlt, ne, t_local)
 
  IF (ifn == 0) THEN
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     CALL c_diff_fast (du(:,1), duxy, d2u, j_lev, nwlt, 1, 10)
     rhs(1:ng) = - uh(1:ng,1) * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2)) + &
          nu * (COS (theta)**2 * d2u(1:ng,1) + SIN (2.0_pr * theta) * duxy(1:ng,2) + SIN (theta)**2 * d2u(1:ng,2))
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, uSINg nbnd and ibnd arrays
     !
  ELSE IF (ifn == 1) THEN
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     rhs(1:ng) = - u0 * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2)) 
!     rhs(1:ng) = - u0 * (COS (theta) * COS (theta1) * du(1:ng,1) + COS (theta)* SIN (theta1) * du(1:ng,2+ SIN (theta) * du(1:ng,3) )) 
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, uSINg nbnd and ibnd arrays
     !
  ELSE IF (ifn == 2) THEN
       !
       !------- 1-st equation
       !
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     CALL c_diff_fast (du(:,1), duxy, d2u, j_lev, nwlt, 1, 10)
     rhs(1:ng) = - uh(1:ng,1) * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2)) + &
                 nu * (COS (theta)**2 * d2u(1:ng,1) + SIN (2.0_pr * theta) * duxy(1:ng,2) + &
                                                      SIN (theta)**2 * d2u(1:ng,2))
       !
       !------- 2-nd equation
       !
     CALL c_diff_fast (uh(:,2), du, d2u, j_lev, nwlt, 1, 11)
     CALL c_diff_fast (du(:,2), duxy, d2u, j_lev, nwlt, 1, 10)
     rhs(ng+1:2*ng) = - uh(1:ng,2) * (COS (theta1) * du(1:ng,2) + SIN (theta1) * du(1:ng,2)) + &
                 nu * (COS (theta1)**2 * d2u(1:ng,2) + SIN (2.0_pr * theta1) * duxy(1:ng,2) + &
                                                       SIN (theta1)**2 * d2u(1:ng,2))
       !
       !  if different evolution equations need to be specified at different boundaries, 
       !  they can be added analogously to hte subroutne BC, uSINg nbnd and ibnd arrays
       !
  ELSE IF (ifn == 3) THEN ! angular convection
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     rhs(1:ng) = - u0 * ( -theta * x(1:ng,2) * du(1:ng,1) +  theta * x(1:ng,1) * du(1:ng,2)) 
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, uSINg nbnd and ibnd arrays
     !
  ELSE IF (ifn == 4) THEN ! 3D linear convection
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     rhs(1:ng) = - u0 * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2) &
          + SIN (theta) * du(1:ng,3))

     IF ( n_integrated == 2 ) THEN
        CALL c_diff_fast (uh(:,2), du, d2u, j_lev, nwlt, 1, 11)
        rhs(ng+1:2*ng) = - u0 * (COS (theta1) * du(1:ng,1) + SIN (theta1) * du(1:ng,2) &
             + SIN (theta1) * du(1:ng,3))
          
     END IF

     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, uSINg nbnd and ibnd arrays
     !
   ELSE IF (ifn == 5) THEN ! 3D angular convection
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     
     rhs(1:ng) = &
          - ( x(1:ng,2)*omega*SIN(theta) - x(1:ng,3)*omega*COS(theta)*SIN(phi)  ) * du(1:ng,1) &
          - ( x(1:ng,3)*omega*COS(theta)*COS(phi) - x(1:ng,1)*omega*SIN(theta)  )* du(1:ng,2) &
          - ( x(1:ng,1)*omega*COS(theta)*SIN(phi) - x(1:ng,2)*omega*COS(theta)*COS(phi)  ) * du(1:ng,3) &
          + nu *( d2u(1:ng,1) + d2u(1:ng,2) + d2u(1:ng,3) )
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, uSINg nbnd and ibnd arrays
     !
 END IF
END FUNCTION rhs

!
!
! Linearized version of rhs()
! u   - current solution
! u_b -solution from previous tiem step
! t   - time
!
! example
! rhs(u,v) = u**2 - v**4
! Drhs(u,v,U,V) = u*D(rhs(U,V),U)- v*D(rhs(U,V),V) =  - u*U - 4*v*V**3
! where U,V are the solution from the previous time step 
! 
FUNCTION Drhs (u, u_b, t_local)
  USE precision
  USE sizes
  USE pde
  USE share_consts
  USE share_kry
  IMPLICIT NONE
  INTEGER :: i, ix, iy
  REAL (pr) :: t_local
  REAL (pr), DIMENSION (ng,ne) :: u, u_b
  REAL (pr), DIMENSION (nwlt,ne) :: uh, uh_b
  REAL (pr), DIMENSION (nwlt,dim) :: du, duxy, d2u
  REAL (pr), DIMENSION (nwlt,dim) :: du_b, d2u_b
  REAL (pr), DIMENSION (n) :: Drhs

  !************* Calculate derivatives *******

  uh(1:ng,1:ne)=u(1:ng,1:ne)
  uh_b(1:ng,1:ne)=u_b(1:ng,1:ne)
  IF(nwltMbc < nwlt) uh(nwltMbc+1:nwlt,1:ne)=0.0_pr
  CALL BC (uh_b, nwlt, ne, told)

  IF (ifn == 0) THEN
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     CALL c_diff_fast (du(:,1), duxy, d2u, j_lev, nwlt, 1, 10)
     CALL c_diff_fast (uh_b(:,1), du_b, d2u_b, j_lev, nwlt, 1, 10)
     Drhs(1:ng) = - uh(1:ng,1) * (COS (theta) * du_b(1:ng,1) + SIN (theta) * du_b(1:ng,2)) &
            - uh_b(1:ng,1) * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2)) &
            + nu * (COS (theta)**2 * d2u(1:ng,1) + SIN (2.0_pr * theta) * duxy(1:ng,2) + SIN (theta)**2 * d2u(1:ng,2))
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, using nbnd and ibnd arrays
     !
  ELSE IF (ifn == 1) THEN
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     Drhs(1:ng) = - u0 * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2)) 
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, using nbnd and ibnd arrays
     !
   ELSE IF (ifn == 2) THEN
       !
       !------- 1-st equation
       !
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     CALL c_diff_fast (du(:,1), duxy, d2u, j_lev, nwlt, 1, 10)
     CALL c_diff_fast (uh_b(:,1), du_b, d2u_b, j_lev, nwlt, 1, 10)
     Drhs(1:ng) = - uh(1:ng,1) * (COS (theta) * du_b(1:ng,1) + SIN (theta) * du_b(1:ng,2)) &
            - uh_b(1:ng,1) * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2)) &
            + nu * (COS (theta)**2 * d2u(1:ng,1) + SIN (2.0_pr * theta) * duxy(1:ng,2) +&
            SIN (theta)**2 * d2u(1:ng,2))

       !
       !------- 2-nd equation
       !
     CALL c_diff_fast (uh(:,2), du, d2u, j_lev, nwlt, 1, 11)
     CALL c_diff_fast (du(:,2), duxy, d2u, j_lev, nwlt, 1, 10)
     CALL c_diff_fast (uh_b(:,2), du_b, d2u_b, j_lev, nwlt, 1, 10)
     Drhs(ng+1:2*ng) = - uh(1:ng,2) * (COS (theta1) * du_b(1:ng,2) + SIN (theta1) * du_b(1:ng,2)) &
            - uh_b(1:ng,2) * (COS (theta1) * du(1:ng,2) + SIN (theta1) * du(1:ng,2)) &
            + nu * (COS (theta1)**2 * d2u(1:ng,2) + SIN (2.0_pr * theta1) * duxy(1:ng,2) + SIN (theta1)**2 * d2u(1:ng,2))
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, using nbnd and ibnd arrays
     !
  ELSE IF (ifn == 3) THEN !angular convection
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     Drhs(1:ng) = - u0 * ( -theta * x(1:ng,2) * du(1:ng,1) +  theta * x(1:ng,1) * du(1:ng,2))
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, using nbnd and ibnd arrays
     !
   ELSE IF (ifn == 4) THEN ! 3D linear convection
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     Drhs(1:ng) = - u0 * (COS (theta) * du(1:ng,1) + SIN (theta) * du(1:ng,2) &
          + SIN (theta) * du(1:ng,3))

     IF ( n_integrated == 2 ) THEN
        CALL c_diff_fast (uh(:,2), du, d2u, j_lev, nwlt, 1, 11)
        Drhs(ng+1:2*ng) = - u0 * (COS (theta1) * du(1:ng,1) + SIN (theta1) * du(1:ng,2) &
             + SIN (theta1) * du(1:ng,3))
          
     END IF
    !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, using nbnd and ibnd arrays
     !
   ELSE IF (ifn == 5) THEN ! 3D angular convection
     CALL c_diff_fast (uh(:,1), du, d2u, j_lev, nwlt, 1, 11)
     
     Drhs(1:ng) = &
          - ( x(1:ng,2)*omega*SIN(theta) - x(1:ng,3)*omega*COS(theta)*SIN(phi)  ) * du(1:ng,1) &
          - ( x(1:ng,3)*omega*COS(theta)*COS(phi) - x(1:ng,1)*omega*SIN(theta)  )* du(1:ng,2) &
          - ( x(1:ng,1)*omega*COS(theta)*SIN(phi) - x(1:ng,2)*omega*COS(theta)*COS(phi)  ) * du(1:ng,3) &
          + nu *( d2u(1:ng,1) + d2u(1:ng,2) + d2u(1:ng,3) )
     !
     !  if different evolution equations need to be specified at different boundaries, 
     !  they can be added analogously to hte subroutne BC, using nbnd and ibnd arrays
     !
 END IF
END FUNCTION Drhs

FUNCTION u_burgers (x, t_local)
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  REAL (pr), INTENT (IN) :: x, t_local
  REAL (pr) :: u_burgers
  INTEGER, PARAMETER :: ngauss = 501
  INTEGER, SAVE :: i, intg, iweight 

  REAL (pr), DIMENSION (ngauss), SAVE :: bb, qx, qw
  REAL (pr) :: alpha, lbeta, intgr1, intgr2
!  REAL (4) :: endpts
  REAL (pr) :: endpts(2)

  IF (intg == 0) THEN
     iweight = 4
     alpha   = 0.0_pr
     lbeta    = 0.0_pr
     CALL gaussq (iweight, ngauss, alpha, lbeta, 0, endpts, bb, qx, qw)
     intg = 1
  END IF
  intgr1 = 0.0_pr
  intgr2 = 0.0_pr
  DO i = 1, ngauss
     intgr1 = intgr1 + SIN(pi*(x-2.0_pr*SQRT (nub*t)*qx(i))) * & 
          EXP (-u0*COS(pi*(x-2.0_pr*SQRT(nub*t_local)*qx(i)))/2.0_pr/pi/nub) * qw(i) 
     intgr2 = intgr2 + EXP (-u0*COS(pi*(x-2.0_pr*SQRT(nub*t_local)*qx(i)))/2.0_pr/pi/nub) * qw(i)
  END DO
  u_burgers = -u0 * intgr1/intgr2
END FUNCTION u_burgers


END MODULE pde_mod
!--********************************
!--End subroutines defining PDE
!--********************************

