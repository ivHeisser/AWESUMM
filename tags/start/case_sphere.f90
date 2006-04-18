MODULE user_case


CONTAINS
! setup anything
! specific to the case being run
! called from setup_pde_meth2( )
!
! This is where we setup general parameters in the begining of a run
!
SUBROUTINE  user_setup_pde () 
  USE precision
  USE share_consts
  USE pde
  IMPLICIT NONE

PRINT * ,''
PRINT * ,'Setting up intital variables in user_setup_pde()'
PRINT * ,''


  ! setup which components we have an exact solution for
  n_var_exact_soln(1:n_var,0:1) = .FALSE.

  ! setup which components we will base grid adaptation on.
  ! Adapt on the 3 velocity components
  n_var_adapt(1:2,0) = .TRUE. !--Initially adapt on integrated variables at first time level
  n_var_adapt(1:2,1) = .TRUE. !--After first time step adapt on 
                                         !--integrated variables at first time level

  ! setup which variables we will save the solution
  n_var_save(1:n_var) = .TRUE. ! save all for restarting code

END SUBROUTINE  user_setup_pde

!
! Set the exact solution for comparison to the simulated solution
!
! u          - array to fill in the exact solution
! nwlt       - number of active wavelets   
! ieq        - total number of equations
! t          - time of current time step 
! l_n_var_exact_soln_index - index into the elements of u for which we need to 
!                            find the exact solution
SUBROUTINE  user_exact_soln (u, nwlt,  t_local, l_n_var_exact_soln_index)  
  USE precision
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt
  REAL (pr), INTENT (IN) ::  t_local
  REAL (pr), DIMENSION (nwlt,n_var_exact), INTENT (INOUT) :: u
  INTEGER :: l_n_var_exact_soln_index(n_var)
  INTEGER :: i

  
END SUBROUTINE  user_exact_soln

SUBROUTINE user_IC (u, nwlt, ieq, t_local)
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN) :: t_local
  character (LEN = 256) :: filename 

  INTEGER :: fmt , idim

  !
  ! Flow around a sphere
  
  u(:,1) = user_chi( nwlt, t_local) 
  DO idim = 2,dim
     u(:,idim) =  u(:,1)
  END DO

END SUBROUTINE user_IC 

!
! make the penelization mask
FUNCTION user_chi ( nwlt, t_local )
  USE precision
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (nwlt) :: user_chi
  REAL (pr), INTENT (IN) :: t_local
  REAL (pr) :: r
  INTEGER :: i

     DO i = 1, nwlt
        IF( dim == 2 ) THEN
           PRINT *, 'ifn = 20 models a sphere, so it souhld be model in 3d'
        ELSE IF( dim == 3 ) THEN
           r = SQRT ((x(i,1)-Xo(1))**2 + (x(i,2)-Xo(2))**2 + (x(i,3)-Xo(3))**2)
        END IF
        IF (r <= rho) THEN
           user_chi(i) = 1.0_pr/eta
        ELSE 
           user_chi(i) = 1.0e-12_pr
        END IF
     END DO

  !NOTE this can be sped up by using something like
  ! chi = merge( 1.0_pr/eta,1.0e-12_pr, SQRT ((x(i,1)-Xo(1))**2 + (x(i,2)-Xo(2))**2 + (x(i,3)-Xo(3))**2) <= rho )
  ! but I have to test this line. Dan G.


END FUNCTION user_chi


!
! Calculate any statitics
!
SUBROUTINE user_stats ( u , filename ,j_mn)
  USE precision
  USE pde
  USE sizes
  USE fft_module
  USE spectra_module
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: u
  CHARACTER (LEN=*) , INTENT (IN) :: filename
! CHARACTER (LEN=256)             :: file_out
  INTEGER :: j_mn 

END SUBROUTINE user_stats

SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift, itype)
  !--Calculates drag and lift on obstacle using penalization formula
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: itype, n
  REAL (pr), INTENT (IN) :: t_local
  REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
  REAL (pr), INTENT (OUT) :: drag, lift
  REAL (pr), DIMENSION (n,dim) :: u

  INTEGER   :: i, idim
  REAL (pr) :: norm, vol


 
  norm = pi*rho**2 * DOT_PRODUCT(Umn,Umn)/2.0_pr !--Sphere
  
  IF (itype == 0) THEN !--Penalization formula
     DO idim = 1, dim
        force(idim) = SUM(penal*dA*(u(:,idim)+Umn(idim)-Uo(idim)))
!!$        force(idim) = Integrate(penal*(u(:,idim)+Umn(idim)-Uo(idim)),n)
     END DO
     drag = ( force(1) * COS (theta) + force(2) * SIN (theta)) / norm
     lift = (-force(1) * SIN (theta) + force(2) * COS (theta)) / norm
  ELSE
     WRITE (6,'("INCORRECT FORCE CALCULATION TYPE")')
  END IF

  !--Test weights routine
  WRITE (6,'("Calculated volume with weights    = ",es11.4)') SUM(penal*dA*eta)

  vol = 4.0_pr/3.0_pr*pi*rho**3
 
  WRITE (6,'("Actual volume                     = ",es11.4)') vol
  WRITE (6,'("Calculated volume with integrate  = ",es11.4)') Integrate(eta*penal,n)
END SUBROUTINE user_cal_force



END MODULE user_case
