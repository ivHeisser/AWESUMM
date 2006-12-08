MODULE wlt_FWH

  USE precision
  USE wlt_vars
  USE wlt_trns_mod
  USE util_vars
  USE additional_nodes
  USE misc_vars
  
  REAL (pr) :: gamma !this variable is used by user_case module

CONTAINS

  !  Qianlong, modify these subroutnes acordingly

  SUBROUTINE FWH_stats ( u , nlocal, n_var_local, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, n_var_local, startup_flag
    REAL (pr), DIMENSION (nlocal,1:n_var_local), INTENT (IN) :: u
    INTEGER, DIMENSION(dim,1) :: ZERO
    INTEGER :: i1(1), ipatch
  CHARACTER (LEN=4) :: string
!
! Generate statisitics with variables previously defined in this module
!

    IF( additional_nodes_initialized  ) THEN
       DO ipatch = 1,n_additional_patches
          WRITE(string,'(I4.4)') ipatch
          OPEN(UNIT=100+(2*ipatch-1), FILE = 'results/'//TRIM(file_gen)//'/patch'//string//'.dat', STATUS = 'UNKNOWN', form="FORMATTED")
          OPEN(UNIT=100+2*ipatch    , FILE = 'results/'//TRIM(file_gen)//'/grid'//string//'.dat', STATUS = 'UNKNOWN', form="FORMATTED")
       END DO

       ZERO = 0
       CALL get_indices_by_coordinate(1,ZERO,i1,1) !preparing iwrk
       
       CALL FWH_save_time(u,nlocal, n_var_local, startup_flag)
    END IF

  END SUBROUTINE FWH_stats

  SUBROUTINE FWH_save_time (u, nlocal, n_var_local, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, n_var_local, startup_flag
    REAL (pr), DIMENSION (nlocal,1:n_var_local), INTENT (IN) :: u

    INTEGER, DIMENSION(n_additional_nodes) :: i_patches

    INTEGER :: j,i, k, l  , ipatch, unit
    CHARACTER (LEN=4) :: string

    
    IF (startup_flag > 0) THEN
       
       IF( additional_nodes_initialized  ) THEN
          
          CALL get_indices_by_coordinate(n_additional_nodes,ixyz_additional_nodes(1:2,1:n_additional_nodes),i_patches,0)
          
! for field property history
          l = 0
          !ipatch - patch
          DO ipatch = 1,n_additional_patches
             write(string,'(I4.4)') ipatch
             DO k = l+1, l+n_patch(ipatch)
                i = i_patches(k)
				unit = 	100+(2*ipatch-1)
                write(unit,'(4(E20.12))') u(i,1), &
                     (gamma-1.0_pr)*(u(i,4)-0.5_pr*u(i,1) &
                     *((u(i,2)/u(i,1))**2 &
                     +(u(i,3)/u(i,1))**2)),&
                     u(i,2)/u(i,1),&
                     u(i,3)/u(i,1)
              END DO
          END DO


! for fixed contour at every timestep
! only need to store once
          l = 0
          !ipatch - patch
          DO ipatch = 1,n_additional_patches
             write(string,'(I4.4)') ipatch
             DO k = l+1, l+n_patch(ipatch)
                i = i_patches(k)
                unit = 	100+2*ipatch				
                write(unit,'(2(E20.12))') x(i,1), x(i,2)
             END DO
             CLOSE(unit)
          END DO


          
       END IF
       
    END IF
  END SUBROUTINE FWH_save_time

END MODULE wlt_FWH
