MODULE wlt_FWH

  
  USE precision
  USE wlt_vars
  USE wlt_trns_mod
  USE util_vars
  USE additional_nodes
  USE io_3D_vars
  USE pde
  USE parallel

!  REAL (pr) :: gamma !this variable is used by user_case module

CONTAINS

  !  Qianlong, modify these subroutnes acordingly

  SUBROUTINE FWH_stats ( u_limited , nlocal, n_limited_var, dtau, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, n_limited_var, startup_flag
    REAL (pr), DIMENSION (nlocal,1:n_limited_var), INTENT (IN) :: u_limited
    REAL (pr), INTENT(IN) :: dtau
    INTEGER :: oldfile_flag
    INTEGER, DIMENSION(dim,1) :: ZERO
    INTEGER :: i1(1), ipatch
    CHARACTER (LEN=4) :: string

!
! Generate statisitics with variables previously defined in this module
!
    IF( additional_nodes_initialized) THEN
       IF(par_rank .EQ.0) THEN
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
       END IF
       ZERO = 0

       CALL FWH_save_time(u_limited,nlocal, n_limited_var, dtau,startup_flag)
    END IF

  END SUBROUTINE FWH_stats



  SUBROUTINE FWH_save_time (u_limited, nlocal, n_limited_var, dtau, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, n_limited_var, startup_flag
    REAL (pr), DIMENSION (nlocal,1:n_limited_var), INTENT (IN) :: u_limited
    REAL (pr), INTENT(IN) :: dtau


    INTEGER, DIMENSION(n_additional_nodes) :: i_patches
    INTEGER :: numpts,filesize,npts_total
    INTEGER :: j,i, k, l ,m , ipatch, unit
    CHARACTER (LEN=4) :: string

    INTEGER, DIMENSION(dim) :: ixyz_dum
    INTEGER, DIMENSION(n_additional_nodes) :: cproc, i_FWH_local
    INTEGER, DIMENSION(dim,n_additional_nodes) :: ixyz_add_local
    REAL(pr), DIMENSION(n_additional_nodes,dim) :: x_FWH
    REAL(pr), DIMENSION(n_additional_nodes,n_limited_var) :: u_FWH
    REAL(pr), DIMENSION(n_additional_nodes*par_size,n_limited_var) :: u_FWH_long
    REAL(pr), DIMENSION(n_additional_nodes*par_size,dim) :: x_FWH_long
    REAL(pr), DIMENSION(n_additional_nodes,par_size) :: u_FWH_wide
    REAL(pr), DIMENSION(n_additional_nodes,par_size) :: x_FWH_wide

    IF (startup_flag > 0) THEN
       IF( additional_nodes_initialized  ) THEN

          IF(dim .NE. 2)PRINT *, 'WARNING: FWH stats only for 2D'
          
          !Prepare grid and flow variables
          !Vectors formed for x,u progressing counterclockwise around patches
          !Will need to be separated
          
          !------------------------------------
          !Arrange indices for points on process
          ixyz_dum(:) = 0
          DO i = 1, n_additional_nodes
             CALL DB_get_proc_by_coordinates( ixyz_additional_nodes(1:dim,i), j_lev, cproc(i) )
             IF(cproc(i) .EQ. par_rank) ixyz_dum(:) = ixyz_additional_nodes(1:dim,i) 
          END DO
          DO i=1,dim
             WHERE(cproc .EQ. par_rank)
                ixyz_add_local(i,:) = ixyz_additional_nodes(i,:)
             ELSEWHERE
                ixyz_add_local(i,:) = ixyz_dum(i)
             END WHERE
          END DO


          CALL get_indices_by_coordinate(n_additional_nodes,ixyz_add_local(1:dim,1:n_additional_nodes),j_lev,i_FWH_local,0)
          
          WHERE(cproc .NE. par_rank)
             i_FWH_local = 1  
          END WHERE
        
          !initailizd FWH stats vectors
          x_FWH  = 0.0_pr
          u_FWH = 0.0_pr
          DO i = 1,n_additional_nodes
             x_FWH(i,:) = x(i_FWH_local(i),:)
             u_FWH(i,:) = u_limited(i_FWH_local(i),:)      
          END DO
          
          !zero out false indices for global sum
          DO i=1,dim
             WHERE(cproc .NE. par_rank)
                x_FWH(:,i) = 0.0_pr
                !following are for debugging and not used anywhere else in FWH stats
                i_FWH_local = 0  
                ixyz_add_local(i,:) = 0
             END WHERE
          END DO
          
          DO i=1,n_limited_var
             WHERE(cproc .NE. par_rank)
                u_FWH(:,i) = 0.0_pr
             END WHERE
          END DO
          
          DO i=1,dim
             CALL parallel_gather(x_FWH(:,i),x_FWH_long(:,i),n_additional_nodes)
             x_FWH_wide=RESHAPE(x_FWH_long(:,i),(/n_additional_nodes,par_size/))
             x_FWH(:,i) = SUM(x_FWH_wide,DIM=2)
          END DO
          
          DO i=1,n_limited_var
             CALL parallel_gather(u_FWH(:,i),u_FWH_long(:,i),n_additional_nodes)
             u_FWH_wide=RESHAPE(u_FWH_long(:,i),(/n_additional_nodes,par_size/))
             u_FWH(:,i) = SUM(u_FWH_wide,DIM=2)
          END DO
          !---------------------------------------------------------
          IF (par_rank.EQ.0) THEN   !Write files using process 0
             !startup flag old location
             !         IF( additional_nodes_initialized  ) THEN
             IF(n_limited_var .NE. 4) PRINT *, 'WARNING: incorrect number of variables, please check calls for FWH stats'
             !   CALL get_indices_by_coordinate(n_additional_nodes,ixyz_additional_nodes(1:2,1:n_additional_nodes),j_lev,i_patches,0)         
             
             !----------WRITE PATCH FILE------
             
             !write log of actual save times
             OPEN(UNIT=75    , FILE = TRIM(res_path)//TRIM(file_gen)//'/twrite_log.dat', STATUS = 'UNKNOWN', form="FORMATTED")
             WRITE(75,'(F12.10)')t
             
             l = 0
             !ipatch - patch
             DO ipatch = 1,n_additional_patches  !write a separate file for each patch
                WRITE(string,'(I4.4)') ipatch  
                unit = 	100+(2*ipatch-1)               
                INQUIRE(unit, SIZE=filesize)
                IF (filesize<5) THEN ! this is the inital write, write a header
                   numpts = n_patch(ipatch)               
                   WRITE(unit,'(2(I4.4) ,2(E20.12))') numpts, n_limited_var, (t_end-t_begin)/dtau, dtau !write the header, which has the timing information           
                END IF                
                !Append flow data in file
                DO k = l+1, l+n_patch(ipatch)
            !       i = i_patches(k)
                   l = l+1
                   WRITE(unit,'(4(E20.12))') u_FWH(k,1), u_FWH(k,2), u_FWH(k,3), u_FWH(k,4)
                END DO
             END DO
                          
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
!!$                   i = i_patches(k)
                   
                   write(unit,'(2(E20.12))') x_FWH(k,1), x_FWH(k,2)
                   l = l+1
                END DO
                
                CLOSE(unit)
             END DO
          END IF
       END IF
    END IF
  END SUBROUTINE FWH_save_time

END MODULE wlt_FWH
