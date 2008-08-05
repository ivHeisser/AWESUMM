!
! program NtoMonP
!
! Convert N *.res files into M *.res files while running on P processors
! (currently P=1)
!
#ifndef MULTIPROC
#error NtoMonP has to be compiled in parallel mode only
#endif

PROGRAM NMP
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod              ! init_DB(), c_wlt_trns_mask()
  USE wlt_trns_vars             ! indx_DB, xx
  USE field                     ! u
  USE io_3D                     ! read_solution_dim()
  USE io_3D_vars                ! DO_READ_ALL_VARS_TRUE
  USE wlt_vars                  ! dim, j_lev, j_mx
  USE nmp_aux
  USE debug_vars                ! debug_level
  USE parallel                  ! MPI related subroutines

#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
    USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif

  IMPLICIT NONE
  
  REAL (pr), DIMENSION (:), POINTER :: scl               ! used in READ_SOLUTION
  TYPE (indx_type_DB), ALLOCATABLE, DIMENSION(:,:,:,:) :: indx_DB_tmp
  REAL(pr), ALLOCATABLE :: u_tmp(:,:)
  INTEGER :: nwlt_tmp, length

  INTEGER   :: out_num, i, iargc,           &
       j, wlt_type, face_type, j_df, k,     &
       ii
  INTEGER, ALLOCATABLE :: i_p(:), i_pt(:), ixyz(:)
  
  INTEGER, PARAMETER :: MAXLEN = 512                         ! maximum length of command line argument
  CHARACTER(LEN=MAXLEN) :: input_base_name, &                ! file names
       output_base_name, tmp_name
  INTEGER :: in_proc_num, out_proc_num,                    & ! number of in/out files
       itmp,                                               & ! temporal variable
       verb_level                                            ! 0,1,2 - read/save solution verbouse level
  CHARACTER (LEN=par_LENSTR1) :: in_str, out_str, tmp_str    ! string representation

  
  debug_level = 0 !15
!!$  IC_restart = .FALSE. ! global, it is used directly in new read_solution_aux...
!!$  !                    !  in old read_solution it has to be passed as an argument

  
  CALL parallel_init

  ! Read command line arguments
  IF( iargc() < 1 ) THEN
     CALL usage_nmp
  ELSE
     CALL read_file_type_nmp (input_base_name, output_base_name, in_proc_num, out_proc_num, verb_level)
     IF ((in_proc_num.NE.1).OR.(par_size.NE.1)) THEN
        PRINT *, 'input number of files > 1 is not supported yet'
        CALL parallel_finalize; STOP 1
     END IF
  END IF
  
  
  ! SINGLE PROCESSOR MODE
  in_str = ''
  IF (in_proc_num.GT.1) THEN
     WRITE( tmp_str,'(I'//CHAR(ICHAR('0')+par_LENSTR1)//')') in_proc_num
     in_str = '.p'//TRIM(ADJUSTL(tmp_str))
  END IF
  
!!$  j_mx      = 0    ! must be zero so that in read_solution if it is still zero it will be
!!$  !                ! set to j_mx_read (from .res file) for post processing code.
  
  ! read input file, the data to spread are in
  ! u(1:nwlt,1:n_var) and indx_DB()%p()%{i, ixyz}
  CALL read_solution( scl, TRIM(input_base_name)//TRIM(in_str)//'.res', &
       DO_READ_ALL_VARS_TRUE, VERBLEVEL=verb_level, EXACT=.TRUE., APPEND=.FALSE. )

  
  ! decompose domain for given number of processors: write par_proc_tree(:)
  par_rank = 0
  par_size = out_proc_num
  j_tree_root = j_mn
  CALL parallel_domain_decompose( VERB=(par_rank.EQ.0) )

  
  ! copy indx_DB() up to j_lev
  ALLOCATE( indx_DB_tmp(1:j_lev,0:2**dim-1,0:3**dim-1,1:j_lev) )
  DO j = 1, j_lev
     DO wlt_type = MIN(j-1,1),2**dim - 1
        DO face_type = 0, 3**dim - 1
           DO j_df = 1, j_lev
              length = indx_DB(j_df,wlt_type,face_type,j)%length
              indx_DB_tmp(j_df,wlt_type,face_type,j)%length = length
              ALLOCATE( indx_DB_tmp(j_df,wlt_type,face_type,j)%p(length) )
              DO k=1,length
                 indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%i =    indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                 indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%ixyz = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
              END DO
           END DO
        END DO
     END DO
  END DO
  ! copy u
  ALLOCATE( u_tmp(1:nwlt,1:n_var) )
  u_tmp(1:nwlt,1:n_var) = u(1:nwlt,1:n_var)

!!$  OPEN(UNIT=333,FILE='nmp_rdebug'//par_rank_str)
!!$  DO j = 1, j_lev
!!$     DO wlt_type = MIN(j-1,1),2**dim-1
!!$        DO face_type = 0, 3**dim - 1
!!$           DO j_df = j, j_lev
!!$              DO k=1,indx_DB_tmp(j_df,wlt_type,face_type,j)%length
!!$                 !WRITE (333,'(4(I3,X),I4,",",I6,", ",E12.5)') j,wlt_type,face_type,j_df,num_4, &
!!$                 WRITE (333,*) indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%ixyz, &
!!$                      u(indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%i,:)
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END DO
!!$  END DO
!!$  CLOSE(333)
  
  ! 1D coordinate conversion
  ALLOCATE (i_p(0:dim), i_pt(0:dim), ixyz(1:dim))
  i_p(0) = 1
  i_pt(0) = 1
  DO i=1,dim
     i_p(i) = i_p(i-1)*(1+nxyz(i))                             ! global ixyz 1D coord
     i_pt(i) = i_pt(i-1)*(1-prd(i)+mxyz(i)*2**(j_tree_root-1)) ! coord in array of trees
  END DO


  ! miscellanious variables required by save_solution
  ALLOCATE (n_var_save(1:n_var), n_var_index(1:n_var))
  n_var_save = .TRUE.
  DO i=1,n_var
     n_var_index(i) = i
  END DO

  
  DO out_num = 0, out_proc_num-1
     ! for each output file find local nwlt and arrange u() and indx_DB() for writing
     nwlt_tmp = 0
     DO j = 1, j_lev
        DO wlt_type = MIN(j-1,1),2**dim-1
           DO face_type = 0, 3**dim - 1
              DO j_df = j, j_lev
                 
                 length = 0                                                   ! length of p() to be written
                 
                 DO k=1,indx_DB_tmp(j_df,wlt_type,face_type,j)%length
                    ii = indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%ixyz     ! 1D coordinate (at j_lev)
                    ixyz(1:dim) = (INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))) &
                         / 2**(j_lev-j_tree_root)
                    ii = 1+SUM(ixyz(1:dim)*i_pt(0:dim-1))                     ! 1D coordinate (at j_mn)
                    
                    IF (par_proc_tree(ii).EQ.out_num) THEN                    ! this node to be written
                       nwlt_tmp = nwlt_tmp + 1
                       u(nwlt_tmp,1:n_var) = u_tmp( indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%i, 1:n_var )
                       length = length + 1
                       indx_DB(j_df,wlt_type,face_type,j)%p(length)%i    = nwlt_tmp
                       indx_DB(j_df,wlt_type,face_type,j)%p(length)%ixyz = indx_DB_tmp(j_df,wlt_type,face_type,j)%p(k)%ixyz
                    END IF
                 END DO
                 indx_DB(j_df,wlt_type,face_type,j)%length = length

              END DO
           END DO
        END DO
     END DO
     
!!$     OPEN(UNIT=333,FILE='nmp_rdebug-0'//par_rank_str)
!!$     DO j = 1, j_lev
!!$        DO wlt_type = MIN(j-1,1),2**dim-1
!!$           DO face_type = 0, 3**dim - 1
!!$              DO j_df = j, j_lev
!!$                 DO k=1,indx_DB(j_df,wlt_type,face_type,j)%length
!!$                    !WRITE (333,'(4(I3,X),I4,",",I6,", ",E12.5)') j,wlt_type,face_type,j_df,num_4, &
!!$                    WRITE (333,*) indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz, &
!!$                         u(indx_DB(j_df,wlt_type,face_type,j)%p(k)%i,:)
!!$                 END DO
!!$              END DO
!!$           END DO
!!$        END DO
!!$     END DO
!!$     CLOSE(333)
!!$     STOP

     ! save output file
     out_str = ''
     WRITE( tmp_str,'(I'//CHAR(ICHAR('0')+par_LENSTR1)//')') out_num
     out_str = '.p'//TRIM(ADJUSTL(tmp_str))
     tmp_name = TRIM(output_base_name)//TRIM(out_str)//'.res'
     CALL save_solution (nwlt_tmp, n_var, scl, iwrite, VERB=verb_level, NAME=tmp_name, EXACT=.TRUE.)
  END DO
  
  
  ! clear the memory after READ_SOLUTION and main
  IF ( ALLOCATED(u_variable_names) ) DEALLOCATE(u_variable_names)
  IF ( ASSOCIATED(scl) ) DEALLOCATE(scl)
  IF ( ASSOCIATED(scl_global) ) DEALLOCATE(scl_global)
  IF ( ALLOCATED(n_var_wlt_fmly) ) DEALLOCATE(n_var_wlt_fmly)
  IF ( ALLOCATED(xx) ) DEALLOCATE(xx)
  IF ( ALLOCATED(u) ) DEALLOCATE(u)

  DO j = 1, j_lev
     DO wlt_type = MIN(j-1,1),2**dim - 1
        DO face_type = 0, 3**dim - 1
           DO j_df = 1, j_lev
              IF (ASSOCIATED(indx_DB_tmp(j_df,wlt_type,face_type,j)%p)) &
                   DEALLOCATE( indx_DB_tmp(j_df,wlt_type,face_type,j)%p )
              IF (ASSOCIATED(indx_DB(j_df,wlt_type,face_type,j)%p)) &
                   DEALLOCATE( indx_DB(j_df,wlt_type,face_type,j)%p )
           END DO
        END DO
     END DO
  END DO
  DEALLOCATE(i_p, i_pt, ixyz, n_var_save, n_var_index, indx_DB_tmp, indx_DB, u_tmp)

  CALL parallel_finalize

END PROGRAM NMP



