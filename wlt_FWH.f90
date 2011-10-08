MODULE wlt_FWH

  
  USE precision
  USE wlt_vars
  USE wlt_trns_mod
  USE util_vars
  USE additional_nodes
  USE io_3D_vars
  USE pde

  REAL (pr) :: gamma !this variable is used by user_case module

CONTAINS

  !  Qianlong, modify these subroutnes acordingly

  SUBROUTINE FWH_stats ( u , nlocal, n_var_local, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, n_var_local, startup_flag

    INTEGER :: oldfile_flag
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
          


          !queary flow variable files
          INQUIRE(FILE = TRIM(res_path)//TRIM(file_gen)//'/patch'//string//'.dat', OPENED=oldfile_flag )
          IF(oldfile_flag == 0) THEN !first run, clear file - either all patch files are new or all are old

             OPEN(UNIT=100+(2*ipatch-1), FILE = TRIM(res_path)//TRIM(file_gen)//'/patch'//string//'.dat', STATUS = 'REPLACE', form="FORMATTED") !flow variable files
          ELSE !append to current file
             OPEN(UNIT=100+(2*ipatch-1), FILE = TRIM(res_path)//TRIM(file_gen)//'/patch'//string//'.dat', STATUS = 'UNKNOWN', form="FORMATTED") !flow variable files
          END IF

          OPEN(UNIT=100+2*ipatch    , FILE = TRIM(res_path)//TRIM(file_gen)//'/grid'//string//'.dat', STATUS = 'UNKNOWN', form="FORMATTED")
       END DO

       ZERO = 0
       
       CALL FWH_save_time(u,nlocal, n_var_local, startup_flag)
    END IF

  END SUBROUTINE FWH_stats

  SUBROUTINE FWH_save_time (u, nlocal, n_var_local, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, n_var_local, startup_flag

    REAL (pr), DIMENSION (nlocal,1:n_var_local), INTENT (IN) :: u


    INTEGER, DIMENSION(n_additional_nodes) :: i_patches
    INTEGER :: numpts,filesize
    INTEGER :: j,i, k, l  , ipatch, unit
    CHARACTER (LEN=4) :: string




    IF (startup_flag > 0) THEN
       
       IF( additional_nodes_initialized  ) THEN
          
          CALL get_indices_by_coordinate(n_additional_nodes,ixyz_additional_nodes(1:2,1:n_additional_nodes),j_lev,i_patches,0)
          

          !----------WRITE PATCH FILE------

             !write log of actual save times
             OPEN(UNIT=75    , FILE = TRIM(res_path)//TRIM(file_gen)//'/twrite_log.dat', STATUS = 'UNKNOWN', form="FORMATTED")
             WRITE(75,'(F12.10)')t
!!$             CLOSE(75)

             

             l = 0

             !ipatch - patch
             DO ipatch = 1,n_additional_patches
                write(string,'(I4.4)') ipatch
                unit = 	100+(2*ipatch-1)  !NOTE: moved up from following DO loop (also done for grid file writing)

                INQUIRE(unit, SIZE=filesize)
                IF (filesize<10) THEN ! this is the inital write
                   numpts = n_patch(ipatch) !number of points, used in the header



                   write(unit,'(I4,E20.12,E20.12)') numpts, t_begin, t_end  !write the header, which has the timing information


                END IF
                
                write(unit,'(E20.12)') t !write the time of the record
                !WRITE NEW DATA
                DO k = l+1, l+n_patch(ipatch)
                   i = i_patches(k)
!!$				unit = 	100+(2*ipatch-1)
                   write(unit,'(4(E20.12))') u(i,1), &  !Variables written:
                        (gamma-1.0_pr)*(u(i,4)-0.5_pr*u(i,1) &
                        *((u(i,2)/u(i,1))**2 &
                        +(u(i,3)/u(i,1))**2)),&
                        u(i,2)/u(i,1),&
                        u(i,3)/u(i,1)
                END DO
             END DO


!!$          END IF
          !-----WRITE GRID FILE-----

          ! for fixed contour at every timestep
          ! only need to store once
          l = 0
          !ipatch - patch
          DO ipatch = 1,n_additional_patches !Write file for each patch
             write(string,'(I4.4)') ipatch
             unit = 	100+2*ipatch				
             numpts = n_patch(ipatch) !number of points, used in the header
             write(unit,'(I4)') numpts  !write the number of points as the file header

             DO k = l+1, l+n_patch(ipatch) !write points in each patch
                i = i_patches(k)
                
                write(unit,'(2(E20.12))') x(i,1), x(i,2)
             END DO

             CLOSE(unit)
          END DO  


     
       END IF
       
    END IF
  END SUBROUTINE FWH_save_time

END MODULE wlt_FWH
