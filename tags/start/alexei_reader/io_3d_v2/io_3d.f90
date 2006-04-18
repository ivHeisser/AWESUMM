MODULE io_3D
  USE wlt_trns_mod
  USE endianness_mod

CONTAINS

!--************************************************************************
!--Begin input/output routines
!--************************************************************************
SUBROUTINE clean_write (n, f, tol)
  USE PRECISION
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: n
  REAL (pr), INTENT (IN) :: tol   
  REAL (pr), DIMENSION (n), INTENT (INOUT) :: f

  INTEGER :: i

  WHERE (ABS(f) < tol) f = 0.0_pr   
  
END SUBROUTINE clean_write


!
SUBROUTINE open_file (filename, it, unit, isec, form, append)
  IMPLICIT NONE
  INTEGER, INTENT (IN) :: it, unit, isec
  LOGICAL form !true for formatted output
  LOGICAL append ! true is we want to append to file
  CHARACTER (LEN=*), INTENT (IN) :: filename
  CHARACTER (LEN=LEN(filename)) :: file_out
  CHARACTER (LEN=4) :: it_string  
  
  IF (isec == 1) THEN
	 write(it_string,'(I4.4)') it
	 file_out=TRIM(filename)//it_string//'.res'
  ELSE IF(isec == 0) THEN
     file_out=TRIM(filename)//'.res'
  END IF

!print *, 'open_file it  :',it
!print *, 'open_file opening file :', file_out
  IF( form ) THEN 
     IF( append ) THEN
        OPEN (UNIT, FILE=FILE_OUT, STATUS='UNKNOWN',FORM='FORMATTED',&
             POSITION='append')
     ELSE 
        OPEN (UNIT, FILE=FILE_OUT, STATUS='UNKNOWN',FORM='FORMATTED')
     END IF
  ELSE
     IF( append ) THEN
        OPEN (UNIT, FILE=FILE_OUT, STATUS='UNKNOWN',FORM='UNFORMATTED',&
             POSITION='append')
     ELSE 
        OPEN (UNIT, FILE=FILE_OUT, STATUS='UNKNOWN',FORM='UNFORMATTED')
     END IF
  END IF
END SUBROUTINE open_file


SUBROUTINE  save_solution(nwlt,ieq, u, save_vort,w,scl , it_local)
  USE PRECISION
  USE share_consts
  USE pde
  IMPLICIT NONE
  INTEGER , INTENT (IN) :: nwlt,ieq
  REAL (pr), DIMENSION (1:nwlt,1:ieq) , INTENT (INOUT) :: u
  INTEGER :: save_vort !if 1 we save vorticity in the file, else 0
  REAL (pr), DIMENSION (1:nwlt,1:3-MOD(dim,3)) , INTENT (IN) :: w
  REAL (pr), DIMENSION (1:n_var) , INTENT (IN) :: scl
  INTEGER , INTENT (IN) :: it_local !current iteration

  INTEGER :: idim, ie, ii

  REAL, PARAMETER :: marge = 1e-3_pr
  CHARACTER (LEN=u_variable_name_len ) :: tmpname
  CHARACTER (LEN=hdr_buf_len) :: header !file header with ascii info


  IF( datafile_formatted ) THEN!formatted
     CALL clean_write (dim*(MAXVAL(nxyz)+1), xx(0:MAXVAL(nxyz)&
       &,1:dim), 1.0e-12_pr)


     CALL clean_write (nwlt*ieq, u(1:nwlt,1:ieq), 1.0e-12_pr)
  END IF

  CALL open_file (file_cwlt, it_local, 1, 1,datafile_formatted,.FALSE.)

 !make header
 ! data starts with @ so header must not contain @ except as its 
 ! last  character DG.
 header = ' '

IF( big_endien() ) THEN
   header = 'ENDIENNESS=BIG  '
ELSE
   header = 'ENDIENNESS=SMALL  '
ENDIF

  

IF(datafile_formatted) THEN !save as formatted file
  header = header(1:INDEX(header,' '))//' FORMAT=FORMATTED @'
  WRITE (1,'(1(A))') header(1:INDEX(header,'@')+2)
  WRITE (1,'(1(I8,1X))') dim
  WRITE (1,'(2(I8,1X))') n_prdct, n_updt, n_assym_prdct(0),&
       & n_assym_updt(0),n_assym_prdct_bnd(0)&
       &,n_assym_updt_bnd(0), COUNT(n_var_save), save_vort

  WRITE (1,'(3(I8,1X))') nxyz(1:3), mxyz(1:3),&
       & prd(1:3), grid(1:3)
  
  WRITE (1,'(2(I8,1X))') j_lev, nwlt, it, iwrite,n_var, n_integrated, n_time_levels
  WRITE (1,'(2(I8,1X))') t, dt
  WRITE (1,'(4(I8,1X))') lv_intrnl(0:j_lev) 
  WRITE (1,'(4(I8,1X))') lv_bnd(0:1,1:2*dim,1:j_lev)

  DO idim = 1,dim 
     WRITE (1,'(10(E12.5,1X))') xx(0:nxyz(idim),idim)
  END DO

  DO idim = 1,dim
     WRITE (1,'(10(I8,1X))')    indx(:,idim)
  END DO

  !save the scale array for this time step.
  WRITE (1,'(10(E12.5,1X))') scl(1:n_var)


  ! save variables based on n_var_save_index
  DO ie = 1,n_var
     IF( n_var_save_index(ie) > 0 .AND. &
          n_var_save_index(ie) <= n_var ) THEN
        WRITE (1,u_variable_names_fmt) u_variable_names( ie )
        WRITE (1,'(10(E12.5,1X))') u(1:nwlt, n_var_save_index(ie))
     END IF
  END DO

  ! write vorticity if save_vort is 1
  IF( save_vort == 1 ) THEN
     DO ie = 1,3-MOD(dim,3)
        ! blank out u_variable_names(ie)
        u_variable_names(ie)(1:LEN(u_variable_names(ie))) = ' '
        
        IF( ie == 1 ) WRITE (1, u_variable_names_fmt) 'Vorticity_u '
        IF( ie == 2 ) WRITE (1, u_variable_names_fmt) 'Vorticity_v '
        IF( ie == 3 ) WRITE (1, u_variable_names_fmt) 'Vorticity_w '
        WRITE (1,'(10(E12.5,1X))') w(1:nwlt,ie)
        PRINT *,'min/max wlt coeff vorticity in svsoln:', MINVAL(w(:,ie)),MAXVAL(w(:,ie))
     END DO
  END IF
   CLOSE (1)


ELSE !save unformated file
  header = header(1:INDEX(header,' '))//' FORMAT=UNFORMATTED @'
PRINT *,'WRITING HEADER: ', header(1:INDEX(header,'@'))
  WRITE (1) header(1:INDEX(header,'@'))
  WRITE (1) dim, &
          n_prdct, n_updt, n_assym_prdct(0),&
          n_assym_updt(0),n_assym_prdct_bnd(0),&
          n_assym_updt_bnd(0), COUNT(n_var_save), save_vort, &
          nxyz(1:3), mxyz(1:3),&
          prd(1:3), grid(1:3),&
          j_lev, nwlt, it, iwrite,&
          n_var, n_integrated, n_time_levels
   WRITE (1) t, dt
  !DG we shouldn't have to save this   WRITE (1) n_var_save_index
  WRITE (1) lv_intrnl(0:j_lev) , lv_bnd(0:1,1:2*dim,1:j_lev)
  DO idim = 1,dim
     WRITE (1) xx(0:nxyz(idim),idim) 
  END DO

  DO idim = 1,dim
     WRITE (1)    indx(:,idim)
  END DO

  !save the scale array for this time step.
  WRITE (1) scl(1:n_var)


  ! save variables based on n_var_save_index
  DO ie = 1,n_var
     IF( n_var_save_index(ie) > 0 .AND. &
          n_var_save_index(ie) <= n_var ) THEN
        WRITE (1) u_variable_names( ie )
        WRITE (1) u(1:nwlt, n_var_save_index(ie))
     END IF
  END DO

  ! write vorticity if save_vort is 1
  IF( save_vort == 1 ) THEN
     DO ie = 1,3-MOD(dim,3)
       IF( ie == 1 )  WRITE( tmpname , '( A )') 'Vorticity_u '
       IF( ie == 2 )  WRITE( tmpname , '( A )') 'Vorticity_v '
       IF( ie == 3 )  WRITE( tmpname , '( A )') 'Vorticity_w '
       WRITE (1) tmpname
       WRITE (1) w(1:nwlt,ie)
     END DO
  END IF
  CLOSE (1)
END IF
  !-----


END SUBROUTINE save_solution


!
! Read in solution file. Used for restarting 
! and in seperate post_processing codes
!
SUBROUTINE  read_solution(u, scl, filename_base, station_num  , do_restart )
  USE PRECISION
  USE share_consts
  USE pde
  USE sizes
  IMPLICIT NONE
  REAL (pr), DIMENSION (:,:),  POINTER :: u
  CHARACTER (LEN=*) , INTENT(IN) ::  filename_base
  INTEGER  , INTENT(IN) :: station_num !station # in saved solution file name
  !ie test_iso_0001.res is stattion_num = 1
  REAL (pr) ,  DIMENSION (:), POINTER :: scl
  LOGICAL   , INTENT (IN) :: do_restart !true if are called for restart

  CHARACTER (LEN=4) ::  name
  CHARACTER , DIMENSION(:), ALLOCATABLE  :: header2
  INTEGER   ::  hdr_len !length of actual header in the file
  INTEGER   :: card_n_var_save !number of field variables saved in file
  INTEGER   ::  save_vort !if 1 we saved vorticity in the file, else 0
  INTEGER   :: idim, ie,i
  INTEGER   ::  u_slot, len_uvars, num_found
  INTEGER   :: mxyz_tmp(1:3)
  LOGICAL   :: ok_flag, form, done, found

  len_uvars = SIZE(u_variable_names( :))
  !PRINT *,'len_uvars ', len_uvars


  WRITE (name, '(i4.4)') station_num
  PRINT *, '**********************************************'
  PRINT *, 'Reading Solution file:','results/c'//TRIM(filename_base)//name//'.res'
  !read in header and see if this file is formatted or unformatted.
  OPEN (10, FILE = 'results/c'//TRIM(filename_base)//name//'.res', FORM='formatted', STATUS='old')


  !
  !-- Read in the ascii header
  CALL read_solution_hdr(10,form, hdr_len)
 
  IF( form ) THEN !formatted data


     PRINT *,'FORMATTED NOT FINISHED...'
     stop
  ELSE !unformatted

     CLOSE(10)

     OPEN (10, FILE = 'results/c'//TRIM(filename_base)//name//'.res', FORM='unformatted', STATUS='old')

     ! This is an unformatted file so the record started after the 4 byte
     ! record header
     hdr_len = hdr_len -4
     PRINT *,'READING Data file header, hdr_len = ', hdr_len
     ALLOCATE(header2(hdr_len))
     READ (10) header2
     !PRINT *,'Data file header: '
     !PRINT *, header2

     READ (10) dim, &
          n_prdct, n_updt, n_assym_prdct(0),&
          n_assym_updt(0),n_assym_prdct_bnd(0),&
          n_assym_updt_bnd(0), card_n_var_save, save_vort, &
          nxyz(1:3), mxyz_tmp(1:3),&
          prd(1:3), grid(1:3),&
          j_lev, nwlt, it, iwrite,&
          n_var, n_integrated, n_time_levels

     IF( do_restart .AND. (mxyz_tmp(1) /= mxyz(1) .OR. &
           mxyz_tmp(2) /= mxyz(2) .OR. &
           mxyz_tmp(3) /= mxyz(3))  ) THEN
        PRINT *, 'Error, Attempt to restart with Mxyz different from '
        PRINT *, 'restart file.'
        PRINT *, 'Mxyz from input file:' ,mxyz
        PRINT *, 'Mxyz from restart file:' ,mxyz_tmp
        PRINT *, 'This is not currently supported. No reason'
        PRINT *, 'it can''t be supported in the future. DG. Exiting ...'
        stop
     END IF
     mxyz(1:3) =  mxyz_tmp(1:3)
!DG CHANGE TO RESTART WITH DIFFERENT Mxyz:     !if we are doing restart we want to use the Mxyz values from the inp file
!DG CHANGE TO RESTART WITH DIFFERENT Mxyz:     IF(.NOT. do_restart ) mxyz(1:3) = mxyz_tmp(1:3)

     READ (10) t, dt
     IF(ALLOCATED(lv_intrnl) ) DEALLOCATE(lv_intrnl)
     IF(ALLOCATED(lv_bnd) ) DEALLOCATE(lv_bnd)
     ALLOCATE (lv_intrnl(0:j_lev),lv_bnd(0:3,1:2*dim,0:j_lev))
     lv_bnd = 0
     IF(ALLOCATED(xx) ) DEALLOCATE(xx)
     IF(ALLOCATED(indx) ) DEALLOCATE(indx)
     ALLOCATE (xx(0:nxyz(1),1:dim), indx(1:nwlt,1:3))
     IF(ASSOCIATED(u) ) DEALLOCATE(u)
     IF( do_restart ) THEN
        ALLOCATE (u(1:nwlt,1:n_var)) 
     ELSE 
        IF( len_uvars <= card_n_var_save )THEN
           ALLOCATE (u(1:nwlt,1:len_uvars))
        ELSE
           PRINT *,'Error in read_solution(). Number of requested variables(',len_uvars,')'
           PRINT *,'is greater then number of variables saved in this data'
           PRINT *,'file (',card_n_var_save,'). Exiting ...' 
           stop
        END IF
     END IF
     u = 0.0_pr 

     READ (10) lv_intrnl(0:j_lev) , lv_bnd(0:1,1:2*dim,1:j_lev)
     DO idim = 1,dim
        READ (10) xx(0:nxyz(idim),idim)
     END DO

     DO idim = 1,dim
        READ (10)    indx(:,idim)
     END DO

     !read the scl array for this time step
     ALLOCATE ( scl(1:n_var) )
     READ (10)  scl(1:n_var)

     WRITE(*,'( " Reading in iteration:", I3 ,",  t = ", E12.5 )') it, t

     IF(do_restart ) THEN
        ! To restart we need all the velocities from the last
        ! n_time_levels
        DO ie = 1,  n_time_levels*n_integrated
           READ (10) tmp_name_str
           !PRINT *, 'Reading var: ', tmp_name_str 

           IF(INDEX(u_variable_names( ie ), &
                TRIM(ADJUSTL(tmp_name_str)) ) == 0 ) THEN
              PRINT *, 'Error restarting, variable: '//u_variable_names( ie ) ,&
                   ' was not found in restart file.', &
                   ' n_time_levels*n_integrated velocities are needed to restart. Exiting ... '
              stop
           END IF

           READ (10) u(1:nwlt,ie)
        END DO

        ! read in pressure
        ie = n_time_levels*n_integrated +1
        ok_flag = .FALSE.
        IF( ie <= card_n_var_save  ) THEN
           READ (10) tmp_name_str
           IF( INDEX(tmp_name_str,'Pressure') /= 0 ) THEN
              PRINT *, 'Restart reading var: ',tmp_name_str
              READ (10) u(1:nwlt,ie)
              ok_flag = .TRUE.
           END IF
        END IF
        IF( .not. ok_flag  )  THEN
           PRINT *, 'Error restarting, Pressure was not found in restart file.', &
                'Currently pressure is needed to restart. Exiting ... '
           stop
        END IF

     ELSE !not restart
        IF( len_uvars > n_time_levels*n_integrated +1 ) THEN
           PRINT *,'ERROR to many variables names in u_variable_names.'
           DO ie=1,len_uvars
              PRINT *,' u_variable_names(',ie,') =',u_variable_names(ie)
           END DO
           PRINT *,'Exiting ...'
           stop
        END IF

        done = .FALSE.
        num_found = 0 !number of variables found
        ie = 1
!PRINT *,' card_n_var_save ', card_n_var_save
        ! if we saved vorticity then add dim to card_n_var_save 
        if( save_vort == 1 ) card_n_var_save = card_n_var_save + dim
        DO WHILE ( ie <= card_n_var_save .AND. .NOT. done )
           READ (10) tmp_name_str
           !PRINT *, 'Read var name header: ', tmp_name_str 
           !find if this variable is requested in u_variable_names
           i=1; found = .FALSE.
           DO WHILE ( .NOT. found .AND. i <= len_uvars ) 
              !PRINT *,' cmp ', u_variable_names( i ), tmp_name_str
              IF( INDEX(u_variable_names( i ), &
                   TRIM(ADJUSTL(tmp_name_str)) ) /= 0 ) THEN
                 found = .TRUE. 
                 num_found = num_found+1
              ELSE
                 i = i+1
              END IF
              !PRINT *,' found i', found, i
           END DO

           IF( found ) THEN
              u_slot = i !put var in same palce as its name in u_variable_names
              PRINT *, 'Reading var: ', tmp_name_str , i
           ELSE
              !Not found so we need to read over this var
              !
              u_slot = len_uvars
              PRINT *, 'Skipping var: ', tmp_name_str
           END IF
           READ (10) u(1:nwlt,u_slot)

           IF( num_found == len_uvars ) THEN
              done = .TRUE.
           ELSE
              ie = ie +1
           END IF
!PRINT *,' ie ', ie
!PRINT *,' done ', done
!PRINT *,' num_found ', num_found
!PRINT *,' len_uvars ', len_uvars

        END DO

        !check that we got all the variables requested
        IF( .NOT. done ) THEN
           PRINT *,'Error in reading in some variables. Exiting ...'
           stop
        END IF
     END IF

     CLOSE(10)

  END IF

END SUBROUTINE  read_solution


! Read in solution file. Used for restarting 
! and in seperate post_processing codes
!
SUBROUTINE  read_solution_dim( filename_base, station_num)
  USE PRECISION
  USE share_consts
  USE pde
  USE sizes
  IMPLICIT NONE
  CHARACTER (LEN=*) , INTENT(IN) ::  filename_base
  INTEGER  , INTENT(IN) :: station_num !station # in saved solution file name
  CHARACTER , DIMENSION(:), ALLOCATABLE  :: header2
  CHARACTER (LEN=4) ::  name
  LOGICAL   ::  form
  INTEGER   ::  hdr_len !length of actual header in the file

  WRITE (name, '(i4.4)') station_num
  PRINT *, '**********************************************'
  PRINT *, 'Reading Solution file dimension:','results/c'//TRIM(filename_base)//name//'.res'
  !read in header and see if this file is formatted or unformatted.
  OPEN (10, FILE = 'results/c'//TRIM(filename_base)//name//'.res', FORM='formatted', STATUS='old')


  !
  !-- Read in the ascii header
  CALL read_solution_hdr(10,form, hdr_len)

  IF( form) THEN
     READ (10,'(1(I8,1X))') dim
  ELSE
     CLOSE(10)

     OPEN (10, FILE = 'results/c'//TRIM(filename_base)//name//'.res', FORM='unformatted', STATUS='old')

     ! This is an unformatted file so the record started after the 4 byte
     ! record header
     hdr_len = hdr_len -4
     PRINT *,'READING Data file header, hdr_len = ', hdr_len
     ALLOCATE(header2(hdr_len))
     READ (10) header2

     READ (10) dim
  END IF
  CLOSE(10)
END SUBROUTINE  read_solution_dim
!
! Read in solution file. Used for restarting 
! and in seperate post_processing codes
!
SUBROUTINE  read_solution_hdr(funit, form, hdr_len)
  USE PRECISION
  USE share_consts
  USE pde
  USE sizes
  IMPLICIT NONE
  INTEGER   :: funit !inout file unit
  LOGICAL   , INTENT(INOUT) ::  form
  CHARACTER (LEN=hdr_buf_len) :: header !file header with ascii info
  INTEGER   ::  hdr_len !length of actual header in the file

  ! read in ascii header
  READ (funit,'(A)') header
  IF(INDEX(header,'FORMAT=UNFORMATTED') /= 0  )THEN
     form = .FALSE.
  ELSEIF(INDEX(header,'FORMAT=FORMATTED') /= 0  )THEN
     form = .TRUE.
  ELSE
     PRINT*,'Corrupt data file header, The header should have one of the '
     PRINT*,'following two strings at the beginning:'
     PRINT*,' ''FORMAT=UNFORMATTED'' or ''FORMAT=FORMATTED'' '
     PRINT*,'Exiting...'
     stop
  END IF

  hdr_len =  0
  PRINT *,'Data file header: '
  IF( INDEX(header,'@') /= 0 ) THEN
     !multiline header, keep reading until we hit a line with the @
     DO WHILE ( INDEX(header,'@') == 0 )
        IF( .NOT. form  .AND. hdr_len == 0 ) THEN
           ! do not print record header
           PRINT *, header(5:hdr_buf_len)
        ELSE
           PRINT *, header
        END IF
        hdr_len = hdr_len + hdr_buf_len ! XXXX
        READ (funit,'(A)') header
     END DO
  END IF
  hdr_len = hdr_len + INDEX(header,'@')

  IF( .NOT. form ) THEN
     !print from record header  to @ sign
     PRINT *, header(5:INDEX(header,'@'))
  ELSE
     PRINT *, header(1:INDEX(header,'@'))
  END IF

END SUBROUTINE  read_solution_hdr

!
! Read input from "case_name"_wlt.inp file
! 
SUBROUTINE read_input(file_input,eps_init,eps_run,eps_adapt_steps, &
     scl_fltwt,tbeg, &
     tend,cfl,dtwrite,  &
     j_mn, j_mx,j_mn_init,j_ICdatafile, IC_file_fmt,IC_filename, &
     j_filt,ij_adj, adj_type )
  USE PRECISION
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE reader
  IMPLICIT NONE
  CHARACTER (LEN=256) , INTENT (INOUT) :: file_input,IC_filename
  REAL (pr) , INTENT (INOUT) :: eps_init,eps_run,scl_fltwt,tbeg, tend,cfl,dtwrite
  INTEGER   , INTENT (INOUT) :: eps_adapt_steps 
  INTEGER   , INTENT (INOUT) :: j_mn, j_mx,j_mn_init,j_ICdatafile, j_filt
  INTEGER   , INTENT (INOUT) :: IC_file_fmt
  INTEGER   , INTENT (INOUT), DIMENSION(-1:1) :: ij_adj, adj_type
  REAL (pr) :: diameter !diameter of an obstacle MV TO USER_INPUT

  INTEGER ::  nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low 
  INTEGER ::  nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high 
  INTEGER   :: i_l, i_h


100 FORMAT (D16.7,T26, A) !format to echo real data
101 FORMAT (I10,T26, A) !format to echo integer data
102 FORMAT (L3,T26, A) !format to echo logical data
103 FORMAT (A,'  ', A) !format to echo logical data

  PRINT*,'Reading input file:',TRIM(file_input)//'_wlt.inp'
  PRINT*,'********************************************************************'
  call start_reader(TRIM(file_input)//'_wlt.inp')      ! initialize general file reader
  
  call input_string ('file_gen',file_gen,'stop', &
       '  base file name')

  call input_integer ('dimension',dim,'stop', &
       '  dim (2,3), # of dimensions')

  call input_logical ('ICrestart',ICrestart,'stop', &
       '  ICRestart')

  call input_integer ('it_start',it_start,'stop', &
       '  It_start, restart file number to use (NOT iteration!)')

  call input_logical ('Data_file_format',datafile_formatted,'stop', &
       '  T-formatted data file, F- unformatted data file')

  call input_real_vector ('coord_min',xyzlimits(1,:),dim,'stop', &
       '  XMIN, YMIN, ZMIN, etc')
  call input_real_vector ('coord_max',xyzlimits(2,:),dim,'stop', &
       '  XMAX, YMAX, ZMAX, etc')

  call input_real_vector ('coord_zone_min',xyzzone(1,:),dim,'stop', &
       '  XMINzone, etc')
  call input_real_vector ('coord_zone_max',xyzzone(2,:),dim,'stop', &
       '  XMAXzone, etc')

  call input_real ('eps_init',eps_init,'stop', &
       '  EPS used to adapt initial grid')

  call input_real ('eps_run',eps_run,'stop', &
       '  EPS used in run')

  call input_integer ('eps_adapt_steps',eps_adapt_steps,'stop', &
       ' how many time steps to adapt from eps_init to eps_run')

  call input_integer ('Scale_Meth',Scale_Meth,'stop', &
       ' Scale_Meth !1- Linf, 2-L2')

  call input_real ('scl_fltwt',scl_fltwt,'stop', &
       ' scl temporal filter weight, scl_new = scl_fltwt*scl_old + ( 1-scl_fltwt)*scl_new')

  call input_integer ('j_mn_init',j_mn_init,'stop', &
       ' J_mn_init, force J_mn == J_INIT while adapting to inital conditions')

  call input_integer ('j_ICdatafile',j_ICdatafile,'stop', &
       ' J_ICdatafile if the IC data does not have dimensions in it then mxyz(:)*2^(j_ICdatafile-1) is used')

  call input_integer ('J_MN',j_mn,'stop', &
       ' J_MN')

  call input_integer ('J_MX',j_mx,'stop', &
       ' J_MX')

  call input_integer ('J_FILT',j_filt,'stop', &
       ' J_FILT')
  
  call input_integer_vector ('M_vector',mxyz,dim,'stop', &
       '  Mx, etc')

  call input_integer_vector ('periodic',prd,dim,'stop', &
       '  prd(:) (0/1) 0: non-periodic; 1: periodic')

  call input_integer_vector ('uniform',grid,dim,'stop', &
       '  grid(:) (0/1) 0: uniform; 1: non-uniform')

  call input_integer ('i_h',i_h,'stop', &
       ' order of boundaries (1-xmin,2-xmax,3-ymin,4-ymax,5-zmin,6-zmax)')
  
  call input_integer ('i_l',i_l,'stop', &
       ' algebraic/evolution (1/0) BC order: (lrbt)')

  call input_integer ('N_predict',n_prdct,'stop', &
       ' N_predict')

  call input_integer ('N_update',n_updt,'stop', &
       ' N_update')

  call input_integer ('N_diff',n_diff,'stop', &
       ' N_diff')

  call input_integer_vector ('IJ_ADJ',ij_adj(-1:1),3,'stop', &
       ' IJ_ADJ(-1:1) = (coarser level), (same level), (finer level)')

  call input_integer_vector ('ADJ_type',adj_type(-1:1),3,'stop', &
       '  ADJ_type(-1:1) = (coarser level), (same level), (finer level) # (0 - less conservative, 1 - more conservative)')

  call input_logical ('BNDzone',BNDzone,'stop', &
       ' BNDzone')

  call input_integer ('BCtype',BCtype,'stop', &
       ' BCtype (0 - Dirichlet, 1 - Neuman, 2 - Mixed)')

  call input_integer ('ICtype',ICtype,'stop', &
       ' ICtype (0 - analytical IC, 1 - solve linear system to get IC,2 IC from a data file)')

  call input_integer ('IC_file_fmt',IC_file_fmt,'stop', &
       ' IC file format (1-netcdf, 2-A.Wray in fourier space, 3-simple binary) next line is IC filename')

  call input_string ('IC_filename',IC_filename,'stop', &
       ' IC filename')

  call input_integer ('ifn',ifn,'stop', &
       " ifn #(-1=Poisson, 0=Burger's, 1=linear advection, 2-2-Burgers eqs, 3 angular convection, 3D linear convection, 4 linear convection on x-y planes, 5 3D angular convection)")

  call input_real ('tbeg',tbeg,'stop', &
       ' tbeg')

  call input_real ('tend',tend,'stop', &
       ' tend')

  call input_real ('dt',dt,'stop', &
       ' dt')

  call input_real ('dtmax',dtmax,'stop', &
       ' dtmax')

  call input_real ('dtmin',dtmin,'stop', &
       ' dtmin-if dt < dtmin then exection stops(likely blowing up)')

  call input_real ('dtwrite',dtwrite,'stop', &
       ' dtwrite')

  call input_real ('cfl',cfl,'stop', &
       ' cfl')

  call input_real ('nu',nu,'stop', &
       ' nu: viscosity')

  call input_real ('u0',u0,'stop', &
       ' u0 :  imposed mean flow')

  call input_real ('eta',eta,'stop', &
       ' eta ')

  call input_real ('theta',theta,'stop', &
       ' thet ')
  
  call input_real ('nu1',nu1,'stop', &
       ' nu1 ')

  call input_real ('theta1',theta1,'stop', &
       ' theta1 (in degrees) (angle of 2D Burgers equation)')

  call input_logical ('GMRESflag',GMRESflag,'stop', &
       ' GMRESflag')
  
  call input_logical ('BiCGSTABflag',BiCGSTABflag,'stop', &
       ' BiCGSTABflag ')

  call input_integer ('kry_p',kry_p,'stop', &
       ' kry_p')

  call input_integer ('kry_p_coarse',kry_p_coarse,'stop', &
       ' kry_p_coars')
  
  call input_integer ('len_bicgstab',len_bicgstab,'stop', &
       ' len_bicgstab')
  
  call input_integer ('len_bicgstab_coarse',len_bicgstab_coarse,'stop', &
       ' len_bicgstab_coarse')
  
  call input_integer ('len_iter',len_iter,'stop', &
       ' len_iter ')
  
  call input_real ('W0',w0 ,'stop', &
       ' w0 !underrelaxation factor for inner V-cycle')
  
  call input_real ('W1',w1 ,'stop', &
       ' w1 !underrelaxation factor on the finest level')

  call input_real ('W2',w2 ,'stop', &
       ' w2 !underrelaxation factor for weighted Jacoby (inner points)')

  call input_real ('W3',w3 ,'stop', &
       ' !underrelaxation factor for weighted Jacoby (boundary points)')

  call input_real ('W4',w4 ,'stop', &
       ' !underrelaxation factor for weighted Jacoby (boundary points)')
  ! flags/inputs added for meth2
  ! Add for running with an obstacle 
  call input_logical ('obstacle',imask_obstacle,'stop', &
       ' imask_obstacle! TRUE - there is an obstacle defined')
  
  call input_integer ('itime',itime,'stop', &
       ' itime ! 0- Euler first-order, 1- Rotational first-order, 2- Second-order, 3-Semi-implicit second-order')

  call input_real_vector ('obstacle_X',Xo(1:dim),dim,'stop', &
       ' Xo(:) ! Location of obstacle')

  call input_real_vector ('obstacle_U',Uo(1:dim),dim,'stop', &
       ' Uo(:) ! Velocity of obstacle')

  call input_integer_vector ('obstacle_move',imv(1:dim),dim,'stop', &
       ' imv(1) ! 1- Obstacle allowed to move in that direction, else == 0')

  call input_real ('diameter',diameter,'stop', &
       ' diameter')

  call input_real ('k_star',k_star,'stop', &
       ' k_star')

  call input_real ('m_star',m_star,'stop', &
       ' m_star')

  call input_real ('b_star',b_star,'stop', &
       ' b_star')
  
  call input_real ('tol1',tol1,'stop', &
       '  tol1    ! used to set tolerence for non-solenoidal half-step')
  
  call input_real ('tol2',tol2,'stop', &
       ' ! used to set tolerence for solenoidal half-step')
  
  call input_logical ('wlog',wlog,'stop', &
       ' wlog: If T log wavelet stats')

  call input_real ('dtforce',dtforce,'stop', &
       '  dtforce ! time interval for calculating the lift force')
  
  call input_real_vector ('Pressure_force',Pforce(1:dim),dim,'stop', &
       ' Pforce(1) !pressure forcing term in x,y,z-dir')

  call input_integer ('SGS_model',sgsmodel,'stop', &
       ' sgsmodel  !0=no model, >0 chooses a sgs model')

  call input_real ('SGS_model_coef1',sgsmodel_coef1,'stop', &
       ' sgsmodel_coef1 ! first model coefficient for model set by sgsmodel (see above)')

  call input_integer ('mdl_filt_type_grid', mdl_filt_type_grid, 'stop', &
       ' mdl_filt_type_grid ! dyn mdl grid filter (defined in make_mdl_filts() )')

  call input_integer ('mdl_filt_type_test', mdl_filt_type_test, 'stop', &
       ' mdl_filt_type_test ! dyn mdl test filter(defined in make_mdl_filts() )')

  call input_real ('Mcoeff', Mcoeff, 'stop', &
       ' Mcoeff ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps')

  call input_logical ('clip_nu_nut', clip_nu_nut, 'stop', &
       ' clip_nu_nut ! clip nu+ nu_t if true')

  call input_logical ('clip_Cs', clip_Cs, 'stop', &
       ' clip_Cs ! clip Cs if true')

  call input_logical ('Lijtraceless', Lijtraceless, 'stop', &
       ' Lijtraceless ! make Lij traceless in dyn sgs model')

  call input_logical ('Mijtraceless', Mijtraceless, 'stop', &
       ' Mijtraceless ! make Mij traceless in dyn sgs model')

  call input_logical ('ExplicitFilter', ExplicitFilter, 'stop', &
       ' ExplicitFilter !apply grid filter as an explicit filter each time step')

  call input_logical ('ExplicitFilterNL', ExplicitFilterNL, 'stop', &
       ' ExplicitFilterNL !apply grid filter as an explicit filter to the non-linear term')

  call input_logical ('DynSmodGridFilt', DynSmodGridFilt, 'stop', &
       ' DynSmodGridFilt !if true |S| is based on grid filt in nu_t=Cdyn|S|')

  call input_logical ('DynMdlFiltLijLast', DynMdlFiltLijLast, 'stop', &
       ' ! if true Lij=(ugrid ugrid - u_test u_test )_test ! else  Lij=(ugrid ugrid)_test - u_test u_test')
                            
  call stop_reader           ! clean reader's memory

  PRINT*,'********************************************************************'
  PRINT*,'Done Reading input file:',TRIM(file_input)//'_wlt.inp'
  PRINT*,''
  PRINT*,''
!**************** Predefeine maximum assymetry allowed ***********************************
  n_assym_prdct(0)     = 2*n_prdct+3 !  N_assym_prdct for regualr wavelet transform       %
  n_assym_prdct_bnd(0) = 2*n_prdct+3 !  N_assym_prdct_bnd for regualr wavelet transform   % 
  n_assym_updt(0)      = 2*n_updt +3 !  N_assym_updt for regualr wavelet transform        %
  n_assym_updt_bnd(0)  = 2*n_updt +3 !  N_assym_updt_bnd for regualr wavelet transform    %
  n_assym_prdct(1)     = 2*n_prdct+3 !  N_assym_prdct for internal wavelet transform      %
  n_assym_prdct_bnd(1) = 2*n_prdct+3 !  N_assym_prdct_bnd for internal wavelet transform  %
  n_assym_updt(1)      = 2*n_updt +3 !  N_assym_updt for internal wavelet transform       %
  n_assym_updt_bnd(1)  = 2*n_updt +3 !  N_assym_updt_bnd for internal wavelet transform   %
  nd_assym_high        = 2*n_diff +3 !  Nd_assym_high                                     %
  nd_assym_bnd_high    = 2*n_diff +3 !  Nd_assym_bnd_high                                 %
  nd2_assym_high       = 2*n_diff +3 !  Nd2_assym_high                                    %
  nd2_assym_bnd_high   = 2*n_diff +3 !  Nd2_assym_bnd_high                                %
  nd_assym_low         = 2*n_diff +3 !  Nd_assym_low                                      %
  nd_assym_bnd_low     = 2*n_diff +3 !  Nd_assym_bnd_low                                  %
  nd2_assym_low        = 2*n_diff +3 !  Nd2_assym_low                                     %
  nd2_assym_bnd_low    = 2*n_diff +3 !  Nd2_assym_bnd_low                                 %
!**********************************************************************************

  nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
  nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/) 
  nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
  nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/) 

nbnd = 0
  ibnd=imp6(i_h)
  ibc=imp6(i_l)
  PRINT *,'ibnd:',ibnd,'ibc:',ibc
  tol =MAX(1.e-3_pr*eps_run,1.e-12_pr)
  IF(prd(1) == 1) THEN
     ibc(1)=0
     ibc(2)=0
     grid(1)=0
  END IF
  IF(prd(2) == 1) THEN
     ibc(3)=0
     ibc(4)=0
     grid(2)=0
  END IF
  IF(prd(3) == 1) THEN
     ibc(5)=0
     ibc(6)=0
     grid(3)=0
  END IF


END SUBROUTINE read_input
!--************************************************************************
!--End input/output routines
!--************************************************************************


END MODULE io_3D

