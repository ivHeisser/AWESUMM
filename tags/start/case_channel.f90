 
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
  n_var_adapt(1:n_integrated,0) = .TRUE. !--Initially adapt on integrated variables at first time level
  n_var_adapt(1:n_integrated,1) = .TRUE. !--After first time step adapt on 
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

  DO i=1,n_var
     IF( l_n_var_exact_soln_index(i) > 0 .AND. l_n_var_exact_soln_index(i) <= n_var ) THEN
        SELECT CASE (l_n_var_exact_soln_index(i))
           CASE (1) ! u component of velocity
              u(:,i) = 0.0_pr
           CASE (2) ! v component of velocity
              u(:,i) = 0.0_pr
           CASE (3) ! w component of velocity
              u(:,i) = 0.0_pr
           !CASE(4) ! some other integrated variable
              ! u(:,i) = 
           END SELECT
        END IF
     END DO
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

  INTEGER :: fmt 

  
  ! file format 
  ! 1 - netcdf file
  ! 2 - alan wrays file format in fourier space
  !

  filename = '/home/dan/data/CBC-3.11.256.res  '
  fmt = 2
  call read_intial_data( u, nwlt , ieq, 256, 256, 256, filename, fmt)



END SUBROUTINE user_IC 

!
! Calculate any statitics
!
SUBROUTINE user_stats ( u , filename ,j_mn,it_local)
  USE precision
  USE pde
  USE sizes
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: u
  CHARACTER (LEN=*) , INTENT (IN) :: filename
  CHARACTER (LEN=256)             :: file_out
  INTEGER :: j_mn 
  INTEGER :: it_local !iteration
  REAL (pr), DIMENSION (0:mxyz(1)*2**(j_mn-1),1:2) ::  yprofile
  REAL (pr) :: Ucenter , Ubulk, hh
  REAL (pr) ::  len_yp, yp_indx1(0:nxyz(1)), ypi
  INTEGER :: i,j
  INTEGER :: ibndr, ishift


  !IF( ifn == 20 ) THEN 
     ! print y+ stats for channel case
     yprofile = 0.0_pr
     len_yp = mxyz(1)*2**(j_mn-1)

     ! make in index from indx(i,1) => the first dim in yprofile
     j = 0
     DO i = 0,nxyz(1) ,2**(j_lev -j_mn)
        yp_indx1(i) = j
        j = j+1
     END DO

     DO i=1,lv_intrnl(j_mn)
        ypi = yp_indx1(indx(i,1))
        yprofile(ypi , 1 ) = yprofile(ypi , 1 ) +  u(i,2)!value
        yprofile(ypi , 2 ) = yprofile(ypi , 2 ) + 1      !counter
     END DO
     DO ibndr=1,2*dim
        ishift = lv_bnd(2,ibndr,j_mn)-lv_bnd(0,ibndr,1)
        DO i=lv_bnd(0,ibndr,1),lv_bnd(1,ibndr,j_mn)
           ypi = yp_indx1(indx(i,1))
!should this be u(i+ ishift,2) Look at the top of c_diff_fast 
           yprofile(ypi , 1 ) = yprofile(ypi , 1 ) +  u(i,2)!value
           yprofile(ypi , 2 ) = yprofile(ypi , 2 ) + 1      !counter
        END DO
     END DO

     DO i = 0,len_yp
        IF(  yprofile(i,2) .ne. 0.0_pr ) THEN
             yprofile(i,1) = yprofile(i,1) / yprofile(i,2) !divide by counter
        END IF
     END DO

     CALL clean_write (nxyz(1)+1, yprofile(:,1), 1.0e-12_pr)
     file_out=TRIM(filename)//'yprofile'

     IF( it_local == 0 ) THEN
        OPEN (1, FILE=file_out, STATUS='REPLACE',FORM='FORMATTED')
        WRITE (1,'( "% Mean yprofile , first line is y values" )') 
        DO i = 0,nxyz(1) ,2**(j_lev -j_mn)
           !WRITE (1,'(E12.5,1X)',ADVANCE='NO') (1.0_pr/nu)*(1.0_pr - ABS(xx(i,1)))
           WRITE (1,'(E12.5,1X)',ADVANCE='NO') xx(i,1)
        END DO
        WRITE (1,'("")',ADVANCE='YES') 
     ELSE
!        OPEN (1, FILE=file_out, STATUS='OLD',POSITION='APPEND',FORM='FORMATTED')
        OPEN (1, FILE=file_out, STATUS='UNKNOWN',POSITION='APPEND',FORM='FORMATTED')
     ENDIF

     DO i = 0,len_yp
        WRITE (1,'(E12.5,1X)',ADVANCE='NO') yprofile(i,1)
     END DO
     WRITE (1,'("")',ADVANCE='YES')

     CLOSE(1)


     ! Print out stats
     Ucenter = yprofile( len_yp/2,1) ! center line velocity
     Ubulk = (3.0_pr/2.0_pr) * Ucenter ! Bulk velocity LAMINAR CASE ONLY!!! FIX THIS
     hh = 0.5_pr * (xx(nxyz(1),1) - xx(0,1)) ! Half channel width

     PRINT *,'*********************************************************************'
     PRINT *,'Flow Statistics '
     PRINT *,'h                     = ', hh
     PRINT *,'Umax                  = ', Ucenter
     PRINT *,'Viscosity             = ', nu
     PRINT *,'Re_c                  = ', Ucenter/nu
     PRINT *,'Laminar Bulk Velocity = ',  Ubulk
     PRINT *,'Laminar RE            = ',  2.0_pr * hh * Ubulk/ nu
     PRINT *,'*********************************************************************'

  !END IF
END SUBROUTINE user_stats 
