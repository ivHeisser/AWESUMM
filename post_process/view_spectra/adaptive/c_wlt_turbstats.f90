
PROGRAM wavelet_interpolation
  USE precision
  USE share_consts
  USE pde
  USE sizes
  USE wlt_trns_mod
  USE field
  USE turbulence_statistics
  USE io_3D
  USE ft_aux
  USE util_mod
  IMPLICIT NONE

  !--Wavelet transform variables
  REAL (pr), DIMENSION (:), POINTER :: scl
  REAL (pr), SAVE ::  eps_post, eps_sim, dx, dy
  INTEGER   ::  j_out!,frm 
  INTEGER   ::  nxyz_out(1:3) !, nxyz(1:3)
  INTEGER   :: i, j, k,  ie ,llc
  REAL (pr), DIMENSION (:,:), ALLOCATABLE, SAVE ::  xx_out
  INTEGER :: ix,jx,ix_l,ix_h,ixp,ixpm,ix_even,ix_odd,iz
  INTEGER :: iy,jy,iy_l,iy_h,iyp,iypm,iy_even,iy_odd
  CHARACTER (LEN=10)    :: epsname  
  CHARACTER (LEN=256)  :: outputfile
  INTEGER   :: idim
  INTEGER   :: begin_station_num, end_station_num
  INTEGER   :: station_num !station # in saved solution file name
  !ie. test_iso_0001.res is station_num = 1
  INTEGER :: n_var_saved ! number of vars saved
  INTEGER :: saved_vort  ! 1 if we saved vorticity in this file
  INTEGER , DIMENSION(6)::  ibounds
  REAL (pr), DIMENSION (6) :: bounds
  REAL(pr)       :: pi2
  REAL(pr)       :: the_tke,the_tdiss
  REAL(pr)       :: viscosity
  CHARACTER(LEN=FILE_NUM_LEN) :: file_num_str
  INTEGER :: wlt_fmly
  
  ! shell average spectrum will be computed in bins
  ! (bin parameters are considered as hints)
  INTEGER, PARAMETER :: NUMBER_OF_BINS = 40                                ! power of two or so
  REAL(pr), PARAMETER :: PERCENT_OF_POINTS_PER_BIN_TO_USE = 10.0_pr         ! 10% looks OK
  INTEGER, PARAMETER :: MIN_POINTS_PER_BIN = 5                             ! 10 or so looks OK
  INTEGER, PARAMETER :: MAX_POINTS_PER_BIN = 50000                           ! big
  
  ! inverse wavelet transform things
  CHARACTER (LEN=64)  ::  file_gen_old
  LOGICAL :: new_grid
  INTEGER :: j_lev_old, j_mn_init, eps_adapt_steps, j_filt
  INTEGER, DIMENSION(-1:1) :: ij_adj, adj_type
  REAL (pr) ::  scl_fltwt, eps_run, eps_init, tend, cflmax, cflmin, dtwrite

!!$  ! DEBUG
!!$  INTEGER :: i_p(0:3), xyz(1:3), k_size, ie_arr(1:3), ii
!!$  INTEGER, ALLOCATABLE :: u_out(:,:)
!!$  COMPLEX, ALLOCATABLE :: res(:,:)

  j_lev_old = 0
  j_mn_init = 0
  scl_fltwt = 0.0_pr
  eps_run = 0.0_pr

!!$  ! READ ARGUMENTS from stdin
!!$  !----------- inputs
!!$  PRINT *,'Base input file name:'
!!$  READ (*,'(A64)')    file_gen
!!$  PRINT *,'begin_station_num:'
!!$  READ (*,*)   begin_station_num
!!$  PRINT *,'end_station_num:'
!!$  READ (*,*)   end_station_num
!!$  PRINT *,'eps_post:'
!!$  READ (*,*)   eps_post
!!$  PRINT *,'eps_sim:'
!!$  READ (*,*)   eps_sim
!!$  PRINT *,'viscosity'
!!$  READ (*,*)   viscosity

  ! DEBUG
  file_gen='small2'
  !file_gen='tst669.gdm.db_wrk'
  begin_station_num=0
  end_station_num=0
  eps_post=0.0
  eps_sim=0.1
  viscosity=0.1

  PRINT *, 'file_gen: ',file_gen
  PRINT *, 'eps_sim',eps_sim 
  PRINT *, 'eps_post',eps_post 

  !-------------------------------------------------------------------------------------------------
  !--  inverse wavelet transform things
  !-------------------------------------------------------------------------------------------------
  
  file_gen_old = TRIM(file_gen)
  
  file_name='1.inp'
  CALL read_input(eps_init,eps_run,eps_adapt_steps, &
       scl_fltwt, &
       tend,cflmax,cflmin,dtwrite,  &
       j_mn, j_mx,j_mn_init, &
       j_filt,ij_adj, adj_type  )
  
  CALL check_inputs(scl_fltwt, eps_run,j_mn, j_mx,j_mn_init )
  
  n_integrated = 3
  n_var_additional = 0 
  n_var = 3
  CALL alloc_variable_mappings
  CALL map_veloc_timesteps
  
  file_gen = TRIM(file_gen_old)
  
  IF (ALLOCATED(u_variable_names)) DEALLOCATE(u_variable_names)
  ALLOCATE (u_variable_names(1:3) )
  u_variable_names(:) = ' '
  
  ! make format for reading u_variable_names_fmt
  WRITE(u_variable_names_fmt,  '( ''( A'', I3.3 , '')'' )') u_variable_name_len
  
  ! In integrated variables (3D)
  WRITE (u_variable_names(1), u_variable_names_fmt) 'Velocity_u_@t  '
  WRITE (u_variable_names(2), u_variable_names_fmt) 'Velocity_v_@t  '
  IF( dim == 3 ) WRITE (u_variable_names(3), u_variable_names_fmt) 'Velocity_w_@t  '
  IC_restart = .TRUE.
  IC_filename = ''!../../post_process/view_spectra/results/ctst669.gdm.db_wrk.0000.res'
  
  IF (ASSOCIATED(scl_global)) DEALLOCATE (scl_global)
  IF (ALLOCATED(n_var_wlt_fmly)) DEALLOCATE (n_var_wlt_fmly)
  !-------------------------------------------------------------------------------------------------
  !--  inverse wavelet transform things
  !-------------------------------------------------------------------------------------------------

 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !Oleg: need to update this to deal with wlt_fmly
  wlt_fmly = 1 !temporarily fix, need to be read form the input variables
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
 
  !
  !-- Loop through each data file 
  !
  DO station_num = begin_station_num, end_station_num
     PRINT *, 'Process station_num ',station_num
    !--------------------

     WRITE(file_num_str,FILE_NUM_FMT) station_num 	  
     CALL read_solution( scl, .FALSE., &
          'results/c'//file_gen(1:INDEX(file_gen//' ' , ' ')-1)//'.'//file_num_str//'.res',&
	  DO_READ_ALL_VARS_FALSE )
     n_var = SIZE(u_variable_names(:))

     !Oleg: possible error with '..'
     ! set j_out (the max level in the inverse transform) to j_lev 
     ! (the max level of the simulation)
     j_out = j_lev! MIN(j_out,j_lev)
     nxyz_out(1)=mxyz(1)*2**(j_out-1)
     nxyz_out(2)=mxyz(2)*2**(j_out-1)
     IF( dim == 3 ) THEN
        nxyz_out(3)=mxyz(3)*2**(j_out-1)
     ELSE
        nxyz_out(3) = 0
     END IF

     ALLOCATE( xx_out(0:MAXVAL(nxyz_out),1:dim) )

     !
     !-- set the real space coordinates for the interpolated field
     !
     DO idim = 1,dim
        DO i=0,nxyz_out(idim)
           xx_out(i,idim)=xx(i*2**(j_lev-j_out),idim)
        END DO
     END DO

     !
     !-------- defining bounds for the regions to be plotted 
     !
     DO idim = 1,dim
        ibounds(2*idim-1) = 0
        DO WHILE (xx_out(ibounds(2*idim-1),dim) < bounds(2*idim-1) .AND. ibounds(2*idim-1) < nxyz_out(idim))
           ibounds(2*idim-1) = ibounds(2*idim-1)+1
        END DO
        ibounds(2*idim) = nxyz_out(idim)
        DO WHILE (xx_out(ibounds(2*idim),dim) > bounds(2*idim) .AND. ibounds(2*idim) > 0)
           ibounds(2*idim) = ibounds(2*idim)-1
        END DO
     END DO

     PRINT *,' MAXVAL(ABS(u(1:nwlt,1))) = ', MAXVAL(ABS(u(1:nwlt,1)))
     PRINT *,' MAXVAL(ABS(u(1:nwlt,2))) = ', MAXVAL(ABS(u(1:nwlt,2)))
     PRINT *,' MAXVAL(ABS(u(1:nwlt,3))) = ', MAXVAL(ABS(u(1:nwlt,3)))


     ! initialize fft's and internal i_p array
     CALL init_fft

     !
     !-- Set output file name. If the results were wavelet filtered above (eps_post > eps_sim(ulation) )
     ! this filter eps_post is added to the file name.
     !
     IF( eps_post == 0.0 ) THEN
        outputfile = 'results/'//TRIM(file_gen)//'.'
     ELSE
        WRITE (epsname, '(f10.6)') eps_post
        ! WRITE leaves initial blanks if the non-decimal part is not big
        !enough. So we first use INDEX to find where the real number begins
        llc = INDEX(epsname,' ',BACK=.TRUE.)+1; 
        outputfile = 'results/'//TRIM(file_gen)//'filt.eps'//epsname(llc:LEN(epsname))//'_st.'
     END IF
     
     ! print spectra and dissipation into a file
     CALL print_spectra2( TRIM(outputfile)//file_num_str//'.spectra' , the_tke, the_tdiss, &
          NUMBER_OF_BINS, PERCENT_OF_POINTS_PER_BIN_TO_USE, MIN_POINTS_PER_BIN, MAX_POINTS_PER_BIN )

     !write log file
     OPEN(1,FILE=outputfile(1:INDEX(outputfile,' ')-1)//'post.turbstats',&
          STATUS='UNKNOWN',POSITION='APPEND')
     WRITE(1,'("% time tke total_diss u_scaled_eps v_scaled_eps w_scaled_eps")')
     WRITE(1,'( 6(E12.5,1X) )') t, the_tke, the_tdiss ,scl(1)*eps_post,scl(2)*eps_post,scl(3)*eps_post
     CLOSE(1)
     WRITE(*,'("% time tke total_diss u_scaled_eps v_scaled_eps w_scaled_eps")')
     WRITE(*,'( 6(E12.5,1X) )') t, the_tke, the_tdiss ,scl(1)*eps_post,scl(2)*eps_post,scl(3)*eps_post

     !-------------------------------------------------------------------------------------------------
     !--  inverse wavelet transform things
     !-------------------------------------------------------------------------------------------------     
     CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
          j_lev_old, j_lev, j_mn_init, j_mn, j_mx , MAXVAL(nxyz) , nxyz, &
          .TRUE. )
     
     CALL set_weights()

     n_var_interpolate(1:dim,0) = .TRUE.
     n_var_adapt(1:dim,0) = .TRUE.
     CALL c_wlt_trns_mask (u, u, n_var, n_var_interpolate(:,0), n_var_adapt(:,0), .TRUE., .FALSE.,&
          nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_INV, DO_UPDATE_DB_FROM_U, DO_NOT_UPDATE_U_FROM_DB)
     !-------------------------------------------------------------------------------------------------
     !--  inverse wavelet transform things
     !-------------------------------------------------------------------------------------------------
     
     PRINT *,' MAXVAL(ABS(u_out(1:nwlt,1))) = ', MAXVAL(ABS(u(1:nwlt,1)))
     PRINT *,' MAXVAL(ABS(u_out(1:nwlt,2))) = ', MAXVAL(ABS(u(1:nwlt,2)))
     PRINT *,' MAXVAL(ABS(u_out(1:nwlt,3))) = ', MAXVAL(ABS(u(1:nwlt,3)))
     
     !calculate turbulent stats
     CALL trb_stats( viscosity, scl, eps_post, eps_sim, &
          outputfile(1:INDEX(outputfile,' ')-1)//'turbstats', .TRUE.)
     IF (ALLOCATED(xx_out)) DEALLOCATE (xx_out)
     IF (ALLOCATED(xx)) DEALLOCATE (xx)
     IF (ALLOCATED(u)) DEALLOCATE (u)
     CALL ft_clean_var_2

  END DO !loop through stations
END PROGRAM wavelet_interpolation



