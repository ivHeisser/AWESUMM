MODULE user_case

CONTAINS

!
! This is empty user case routines.
! This file is used for linking when no user case subroutines
! are used. Or to  define a new user case file. 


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

!!$PRINT * ,''
!!$PRINT * ,'Setting up intital variables in user_setup_pde()'
!!$PRINT * ,''
!!$
!!$
!!$  ! setup which components we have an exact solution for
!!$  n_var_exact_soln(1:n_var,0:1) = .FALSE.
!!$
!!$  ! setup which components we will base grid adaptation on.
!!$  ! Adapt on the 3 velocity components
!!$  n_var_adapt(1:n_integrated,0) = .TRUE. !--Initially adapt on integrated variables at first time level
!!$  n_var_adapt(1:n_integrated,1) = .TRUE. !--After first time step adapt on 
!!$                                         !--integrated variables at first time level
!!$
!!$  ! setup which variables we will save the solution
!!$  n_var_save(1:n_var) = .TRUE. ! save all for restarting code
!!$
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

!!$  DO i=1,n_var
!!$     IF( l_n_var_exact_soln_index(i) > 0 .AND. l_n_var_exact_soln_index(i) <= n_var ) THEN
!!$        SELECT CASE (l_n_var_exact_soln_index(i))
!!$           CASE (1) ! u component of velocity
!!$              u(:,i) = 0.0_pr
!!$           CASE (2) ! v component of velocity
!!$              u(:,i) = 0.0_pr
!!$           CASE (3) ! w component of velocity
!!$              u(:,i) = 0.0_pr
!!$           !CASE(4) ! some other integrated variable
!!$              ! u(:,i) = 
!!$           END SELECT
!!$        END IF
!!$     END DO
END SUBROUTINE  user_exact_soln

SUBROUTINE user_IC (u, nwlt, ieq, t_local)
  USE precision
  USE pde
  USE share_consts
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt, ieq
  REAL (pr), DIMENSION (nwlt,ieq), INTENT (INOUT) :: u
  REAL (pr), INTENT (IN) :: t_local

  
!!$  call read_intial_data( u, nwlt , ieq)
END SUBROUTINE user_IC 

! make the penelization mask
FUNCTION user_chi ( nwlt, t_local )
  USE precision
  USE pde
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (nwlt) :: user_chi
  REAL (pr), INTENT (IN) :: t_local

  user_chi = 0.0_pr
  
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
END SUBROUTINE user_cal_force

END MODULE user_case
