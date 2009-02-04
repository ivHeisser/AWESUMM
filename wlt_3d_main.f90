!***********************************************************************   
!*                                                                     *
!*              3-D PDE SOLVER BASED on                                *
!*              SECOND GENERATION WAVELET TRANSFORM                    *
!*                                                Ver. on 10/19/2001   *
!*                                                                     *
!*                                                                     *
!*  Authors:  OLEG V. VASILYEV (University of Colorado-Boulder )       *
!*            Oleg.Vasilyev@coloraro.edu                               *
!*            http://multiscalemodeling.colorado.edu/                  *
!*            NICHOLAS KEVLAHAN (McMaster University)                  *
!*            kevlahan@mcmaster.ca                                     *
!*            http://icarus.math.mcmaster.ca/kevla/                    *
!*            DAN GOLDSTEIN     (University of Colorado-Boulder )      *
!*            dan@cora.nwra.com (current e-mail)                       *
!*            ALEXEI VEZOLAINEN  (University of Colorado-Boulder )     *
!*            Alexei.Vezolainen@colorado.edu                           *
!*                                                                     *
!*  $Revision: 1.11 $  $Date: 2008/09/05 14:00:00                      *
!***********************************************************************

PROGRAM wavelet_transform
  USE precision
  USE main_vars
  USE debug_vars
  USE wlt_vars
  USE util_vars
  USE wavelet_filters_mod
  USE wavelet_filters_vars
  USE elliptic_vars
  USE misc_vars
  USE wlt_trns_mod
  USE share_kry
  USE pde
  USE share_consts
  USE sizes
  USE user_case
  USE SGS_incompressible
  USE hyperbolic_solver
  !  USE wlt_trns_mod

  !  USE fft_module !testing only DG


  USE io_3D
  USE io_3D_vars                    ! UNIT_LOG, file_name_log
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE kry_mod
  USE read_init_mod
  USE util_mod
  USE elliptic_mod
!!$! Oleg: next two lines commentd because they use lv_*
!!$! need to be uncommented and modified accordingly to be DB independent
!!$  USE time_int_meth2_mod
!!$  USE time_int_meth2_aux_mod
  USE time_int_cn_mod
  USE read_netcdf_mod
  USE field
  USE default_mod
  USE parallel              ! MPI related subroutines
  !USE db_tree !TEST ONLY
  !the following directive is necessary on unpatched absoft compiler so it will release memory.
  ! See also call release_cache() at end of main loop

  !DIR$ NAME (release_cache="_f90a_free_all")

  !  USE test_routines


  IMPLICIT NONE

  LOGICAL, PARAMETER :: DEBUG_TS = .FALSE.!.TRUE.


  !--Wavelet transform variables

  REAL (pr), DIMENSION (:), POINTER :: scl
  REAL (pr) ::  scl_fltwt !weight for temporal filter on scl
  REAL (pr), ALLOCATABLE :: du(:,:,:), d2u(:,:,:), u_tmp(:,:)
  REAL (pr) ::  error, area, eps_init, eps_run
  INTEGER   :: eps_adapt_steps 
  INTEGER   :: j_lev_a,  j_lev_new, j_lev_old, j_filt

  INTEGER, DIMENSION(3) :: nxyz_a
  INTEGER   :: i, j, k,  ix, iy, idim ! dummy variables
  INTEGER   :: ie, ih, ixh, iyh, type
  INTEGER   :: iii,meth2,iter_lev,iter_grid 
  INTEGER   ::  n_l, n_h, iter, iter_max, inum, idenom

  LOGICAL :: new_grid
  LOGICAL :: first_time_integration_iter ! flag to track when we are in first iteration of main time iteration loop
  LOGICAL :: test_forcewrite



  !--Time integration variables
  INTEGER   :: i_exact, ii
  REAL (4)  :: t0, t1, t2, t3, t4, t5, t6
  REAL (pr) :: dl,dl1, cfl, cflmax, cflmin,  ddt, dtwrite, t12, t12_global
  LOGICAL   :: dt_changed=.FALSE.
  REAL (pr) :: drag, lift
  REAL (pr), DIMENSION (:), ALLOCATABLE :: force

  REAL, PARAMETER :: marge=1e-3_pr
  REAL (pr) :: sumUU(1:3) !debugging only
  
  REAL  (pr) :: tmp1, tmp2 ! parallel debug info
!!$  CHARACTER (LEN=64) :: Nom_fichier
  CHARACTER (10)             :: name

  INTEGER :: card_n_var_save,  nwlt_read, save_vort
  LOGICAL :: form, ok_flag

  INTEGER :: io_status
  !  REAL (pr) :: pi2 !testing only DG

  INTEGER :: ixyz(3) !test 
!!$  INTEGER :: iix,iiy,iiz ,adddeltst, idtst(6) , methtst !test 
!!$  LOGICAL :: foundtst !TEST
  INTEGER :: i1(1), num1_tmp, flag, &
       nwlt_tmp, &                    ! counter
       nwlt_p_ghost_global            ! nwlt_p_ghost across all the processors
  
!!$  !------------ arrays used for indx_DB --------------------
!!$  INTEGER :: j_df, wlt_type, face_type
!!$  INTEGER, DIMENSION(0:3) :: i_p
!!$  REAL (pr), ALLOCATABLE :: u_test(:,:)
!!$  !-----------   DB specific variables -------------------------------
!!$  
!!$  REAL (pr) :: r1, r2, ar1(3), ar2(3)
!!$  r1 = SQRT(2.0_pr)
!!$  r2 = 0.5_pr * r1
!!$
!!$  WRITE(*,'(E30.20)') r1-2.0_pr*r2
!!$
!!$  
!!$  ar1 = SQRT(2.0_pr)
!!$  ar2 = ar1 * 0.5_pr
!!$  
!!$  WRITE(*,'(10E30.20)') ar1-2.0_pr*ar2
!!$  
!!$  
!!$  
!!$  STOP

  
  ! initialize parallel module
  CALL parallel_init
  
  ! initialize variables
  j_lev_old = 0
  j_lev_a   = 0
  j_mx      = 0    ! must be zero so that in read_solution if it is still zero it will be
  !                ! set to j_mx_read (from .res file) for post processing code.
  !                ! THE ACTUAL REASON IS:
  !                !  in read_input  j_mn_evol is set as j_mn_evol=j_mn
  !                !   DO WE NEED THIS ?
  j_mn      = 0    !   <--

 


  ! Read in command line arguments
#ifdef USE_USER_CLI
  CALL user_read_command_line_input !OLEG: this is an option for CMA optimization
#else
  CALL read_command_line_input      !      this is normal usage
#endif
  
  
  

  !
  ! Echo debug status
  !
  IF(debug_zero_db) WRITE(*,'(/,A,/)') " >>>>>>>>>>>>>>>debug_zero_db = TRUE <<<<<<<<<<<<<<<<<<<<"
  
  ! Read .inp input parameters file
  ! (use optional argument VERB for verbose reading)
  CALL read_input(eps_init,eps_run,eps_adapt_steps, &
       scl_fltwt, &
       cflmax,cflmin,dtwrite,  &
       j_mn, j_mx, &
       j_filt,ij_adj, adj_type, VERB=(par_rank.EQ.0) )

  
  ! Read in any input variables needed by the user case module
  IF (par_rank.EQ.0) THEN
     PRINT *, ' '
     PRINT *, '********************************************************************'
     PRINT *, '*  Inputs read by user case                                        *'
     PRINT *, '********************************************************************'
  END IF
  CALL user_read_input		                    

  ! read inputs for SGS model
  IF(sgsmodel > 0) CALL SGS_read_input
  ! read inputs for hyperbolic module
  IF(hypermodel > 0) CALL hyper_read_input


  ! Finalize reading of inputs
  CALL read_input_finalize(eps_init,eps_run,eps_adapt_steps, &
       scl_fltwt, &
       cflmax,cflmin,dtwrite,  &
       j_mn, j_mx, &
       j_filt,ij_adj, adj_type, VERB=(par_rank.EQ.0) )

  !
  !check inputs
  ! 
  CALL check_inputs(scl_fltwt, eps_run,j_mn, j_mx )

  iwrite = 0 ! initially set iwrite to 0, will be reset is needed below


  !
  ! Setup any parameters specific to the pde being solved 
  !
  IF (sgsmodel == 0) THEN
     n_var_SGS = 0
  ELSE
     CALL SGS_setup(0)
  END IF
  IF(hypermodel /= 0) THEN
     CALL hyper_setup(0)
  END IF

  CALL user_setup_pde( VERB=(par_rank.EQ.0) )

  IF(sgsmodel /=0) THEN
     CALL SGS_setup(1)
  END IF
  IF(hypermodel /= 0) THEN
     CALL hyper_setup(1)
  END IF



  IF (DEBUG_TS) THEN
     debug_level = 0
     PRINT *, '----------------------------------------------'
     PRINT *, 'WARNING, debug_level reset to zero in main:229'
     PRINT *, '----------------------------------------------'
  END IF


  !
  ! Do some sanity checks to see that the code can solve the pde defined by the user
  !
  CALL check_setup_pde

  !
  ! setup intial mapping for location of variables in field array u
  !
  CALL map_veloc_timesteps

  !
  ! IF scaleCoeff was not allocated and set in user_setup_pde we alocate it and set to 1.0_pr here
  !
  IF( .not. ALLOCATED(scaleCoeff) ) THEN
     ALLOCATE ( scaleCoeff(1:n_var), STAT=io_status )
     CALL test_alloc( io_status, 'scaleCoeff in main', n_var )
     scaleCoeff = 1.0_pr
  END IF

  iter = 0
  IF (IC_restart) &                   ! for pure restart we don't
       j_IC = j_mx                    ! want to change anything, so j_IC := j_mx

  j_mx_adj = MIN(j_IC,j_mx)
  
  
  !
  ! Initialize tree and compute the domain decomposition (we have already read all input parameters)
  !
  CALL pre_init_DB
  
  
  !--Timing
  CALL CPU_TIME (t1)

  !
  ! We either restart, take restart file as initial condition or do a clean fresh start.
  !
  IF ((IC_restart .OR. (IC_from_file .AND. IC_file_fmt == 0)) ) THEN !--Restart with
     IF( IC_restart .AND. par_rank.EQ.0 ) THEN 
        PRINT *, '********************** RESTART ************************'
        PRINT *, 'Restarting from file:', TRIM(IC_filename)
        PRINT *, 'Next station number after restart will be: ', IC_restart_station
     END IF
     IF(IC_restart) THEN
        flag = 1
     ELSE
        flag = 0
     END IF
     !
     ! Read in restart data
     ! data is read in field u(,)
     ! in wlt space.
     CALL read_solution( scl, IC_filename, DO_READ_ALL_VARS_FALSE )
     

     !j_lev_old = j_lev ! added DG I think this is correct
     
     IF( IC_restart .AND. par_rank.EQ.0 ) THEN 
        PRINT *,' *******************************************************'
        PRINT *,' '
     END IF
     
     
     !********* Open _user_stats file*******************
     IF( par_rank.EQ.0 ) THEN
        OPEN  (UNIT=UNIT_USER_STATS, FILE = file_name_user_stats, FORM='formatted', STATUS='old', IOSTAT=io_status) 
        IF( io_status /= 0 ) OPEN  (UNIT=UNIT_USER_STATS, FILE = file_name_user_stats, FORM='formatted', STATUS='new', IOSTAT=io_status)
        IF( io_status /= 0 ) CALL error_opening(file_name_user_stats)
        CLOSE (UNIT_USER_STATS)
     END IF
     !********* Open _log file*******************
     IF (par_rank.EQ.0) THEN
        OPEN  (UNIT=UNIT_LOG, FILE=file_name_log, FORM='formatted', STATUS='old', IOSTAT=io_status) 
        IF( io_status /= 0 ) OPEN  (UNIT=UNIT_LOG, FILE=file_name_log, FORM='formatted', STATUS='new', IOSTAT=io_status)
        IF( io_status /= 0 ) CALL error_opening(file_name_log)
        CLOSE (UNIT_LOG)
     END IF
     
     
     !
     ! Initialize the field database
     !
     j_lev_a = j_lev ! j_lev taken from restart file

     CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
          j_lev_old, j_lev_a, j_mn, j_mx , MAXVAL(nxyz) , nxyz, &
          (IC_restart .OR. (IC_from_file .AND. IC_file_fmt == 0)) )

     
!!$        ! DEBUG -----------------------------
!!$        IF (ALLOCATED(u_tmp)) DEALLOCATE (u_tmp); ALLOCATE (u_tmp(nwlt,n_var))
!!$        IF (ALLOCATED(du)) DEALLOCATE (du); ALLOCATE (du(n_var,nwlt,dim))
!!$        IF (ALLOCATED(d2u)) DEALLOCATE (d2u); ALLOCATE (d2u(n_var,nwlt,dim))
!!$        u_tmp = u
!!$        PRINT *, 'c_diff_fast(10)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 10, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 1) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = du(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'du, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 1+i)   ! dU
!!$        END DO
!!$        u = u_tmp
!!$        PRINT *, 'c_diff_fast(11)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 11, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 10) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = du(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'du, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 10+2*i-1)   ! dU
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = d2u(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'd2u, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 10+2*i)     ! d2U
!!$        END DO
!!$        PRINT *, 'c_diff_fast(01)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 01, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 100) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = d2u(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'd2u, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 100+i) ! d2U
!!$        END DO
!!$        
!!$        u = u_tmp; DEALLOCATE(u_tmp,du,d2u)
!!$        CALL update_db_from_u(  u , nwlt ,n_var  , 1, n_var , 1 )
!!$        DO i=1,n_var
!!$           WRITE (*,'("MAXVAL(ABS(u_out(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
!!$        END DO
!!$        PAUSE 'finished writing after INIT_DB (restart)'
!!$        ! DEBUG -----------------------------



     !--Set weights for area/volume associated with each wlt collocation point
     CALL set_weights()

     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
     END DO

     IF (imask_obstacle) THEN  ! Oleg: integrate later with the obstacle mask
        !--Set up mask
        IF(ALLOCATED(penal)) DEALLOCATE (penal)
        ALLOCATE ( penal(1:nwlt), STAT=io_status )
        CALL test_alloc( io_status, 'penal in main', nwlt )
        penal = user_chi(nwlt,0.0_pr)
     END IF

     CALL user_pre_process
     !
     ! WE call user_initial_conditions here, In user_initial_conditions we can see if we are doing a retart
     ! by looking at the logical flag IC_restart
     ! We use u_old (set to u in init_DB on restart) because below adapt_grid starts with u_old and puts new adapted data in u.
     CALL user_initial_conditions( u, nwlt, n_var, t, scl, scl_fltwt, iter)
     IF(sgsmodel /= 0) CALL SGS_initial_conditions (u, nwlt, n_var, t, scl, scl_fltwt)

     CALL user_post_process

     IF(flag == 1 .AND. sgsmodel /= 0) THEN
        PRINT *,'Finding mdl filter masks '
        CALL make_mdl_filts( u(1:nwlt,n0:n0+n_integrated-1), n_integrated, scl, &
             mdl_filt_type_grid, mdl_filt_type_test ) 
        PRINT *,'In main() '
        PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
        PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
        PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
        CALL sgs_model_setup( nwlt )
        CALL user_sgs_force ( u, nwlt) !calculating SGS values for SGS_stats
     END IF
     IF(print_SGS_stats .OR. sgsmodel /= 0) CALL SGS_stats ( u ,j_mn, flag)
     CALL user_stats(u, j_mn, flag)

     !debug
     IF (par_rank.EQ.0) PRINT *,'Field var stats, After user_initial_conditions'
     DO i=1,n_var
        tmp1 = MINVAL(u(:,i)); tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF (par_rank.EQ.0) WRITE(*,'(" MINMAX(u_i) ", A, 2(es22.15,1X) )' ) u_variable_names(i), tmp1, tmp2
        IF (par_rank.EQ.0) WRITE(*,'(" ")' )
     END DO
     !end debug 

     IF(n_var_exact > 0) THEN
        PRINT *,''
        PRINT *,'===================================================='
        PRINT *,'== Before adapting grid                           =='
        CALL Check_Exact_Soln(u,  u_ex,  t, scl,(n_var_exact_soln(:,flag) .AND. n_var_interpolate(:,flag)) )
     END IF
     
     !
     !============ Additional variables to base grid adaptation
     ! 
     !
     
     IF( n_var_additional > 0 ) CALL user_additional_vars(t, flag ) 
     IF( hypermodel /= 0 ) THEN
        !NOTE: arrays allocation could be modified, once the stuctrue of the code reorganized such that
        !      there is no mutual use of hyperbolic and user_case modules
        IF(ALLOCATED(c_sound))DEALLOCATE(c_sound) 
        ALLOCATE ( c_sound(1:nwlt), STAT=io_status )
        CALL test_alloc( io_status, 'c_sound in main', nwlt )
        c_sound = user_sound_speed(u(1:nwlt,1:n_integrated),n_integrated,nwlt)
        CALL hyper_additional_vars(u,nwlt,c_sound,0)
     END IF
     
     CALL user_scalar_vars( flag ) !update any user defined scalar variables
     
     CALL scales(flag,u, nwlt, n_var, n_var_adapt(:,flag),&
          n_var_index(:), scl, scl_fltwt)

     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u_in(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
     END DO

     CALL c_wlt_trns_mask (u, u, n_var, n_var_interpolate(:,flag), n_var_adapt(:,flag), .TRUE., .FALSE.,&
          nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_FWD, DO_UPDATE_DB_FROM_U, DO_UPDATE_U_FROM_DB)

     DO i=1,n_var
        WRITE (*,'("MAXVAL(ABS(u_out(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
     END DO
     
     !
     ! re-allocate u_old array  (for wrk version)
     !
     IF ( TYPE_DB == DB_TYPE_WRK ) THEN
        IF( nwlt /= nwlt_old ) THEN
           IF( ASSOCIATED(u_old) ) DEALLOCATE (u_old)
           ALLOCATE ( u_old(1:nwlt,1:n_var), STAT=io_status )
           CALL test_alloc( io_status, 'u_old in main', nwlt*n_var )
           u_old = 0.0_pr
        END IF
        u_old = u
     END IF

     !***********************************************************
     !* Start grid adaptation criteria
     !***********************************************************

     !
     ! Adapt to grid based on j_mn_init from the input file and j_lev from the
     ! restart file
     !
     j_lev_old = j_lev
     j_mn = j_mn_init
     CALL adapt_grid( 1  ,eps , j_lev_old, j_lev_a, j_mn_init, j_mx, nxyz_a, ij_adj,&
          adj_type, scl ,new_grid)


     IF (par_rank.EQ.0) PRINT *,'Field var stats, After grid adaptation. (Interpolation to new grid)'
     IF (par_rank.EQ.0) PRINT *, 'nwlt=',nwlt
     DO i=1,n_var
        tmp1 = MINVAL(u(:,i)); tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        !WRITE(*,'(" ||u_i||L2   ", A, es15.8)' ) u_variable_names(i), SQRT ( SUM( (u(:,i)**2)*dA )/ sumdA  )
        IF (par_rank.EQ.0) WRITE(*,'(" MINMAX(u_i) ", A, 2(es22.15,1X) )' ) u_variable_names(i), tmp1, tmp2
        IF (par_rank.EQ.0) WRITE(*,'(" ")' )
     END DO
     
     !--Set weights for area/volume associated with each wlt collocation point
     CALL set_weights()

     !
     !Check Exact Solution if it exists
     !
     ! We only compare the actual variable that are being adapted to (those being interpolated to new grid each time though 
     ! this loop)
     !
     IF(n_var_exact > 0) THEN
        IF( par_rank.EQ.0 ) THEN
           PRINT *,''
           PRINT *,'===================================================='
           PRINT *,'== After adapting grid                            =='
        END IF
        CALL Check_Exact_Soln(u,  u_ex,  t, scl,(n_var_exact_soln(:,flag) .AND. n_var_interpolate(:,flag)) )
        !PRINT *, MAXVAL(u-u_ex), MINVAL(u-u_ex)
     END IF

  ELSE
     ALLOCATE ( scl(1:n_var), scl_global(1:n_var), STAT=io_status )
     CALL test_alloc( io_status, 'scl, scl_global in main', n_var*2 )
     scl =1.0_pr; scl_global = scl
  END IF

  
  !********* Write header for stats _log file*******************
  IF( par_rank.EQ.0 ) THEN
     OPEN (UNIT=UNIT_LOG, FILE=file_name_log,  FORM='formatted', STATUS='replace', IOSTAT=io_status)
     IF( io_status.NE.0 ) CALL error_opening (file_name_log)
     WRITE (UNIT=UNIT_LOG, ADVANCE='NO', &
          FMT='("% t, dt, loop_cpu_time , j_lev, nwlt, nxyz(1), nxyz(2), nxyz(3), eps ")')
     DO i = 1,j_mx
        WRITE(name ,FMT='( i3.3 )' ) i
        WRITE (UNIT=UNIT_LOG, ADVANCE='NO', FMT='(", active_pts_3dlvl_", A, " ")') TRIM(name)
     END DO
     CLOSE (UNIT_LOG)
  END IF
  

  IF( .NOT. IC_restart ) THEN !--Fresh start (possibly with a restart file as the IC )
     

     IF( par_rank.EQ.0 ) THEN
        OPEN  (UNIT=UNIT_USER_STATS, FILE=file_name_user_stats, FORM='formatted', STATUS='replace', IOSTAT=io_status)
        IF( io_status.NE.0 ) CALL error_opening (file_name_user_stats)
        CLOSE (UNIT_USER_STATS)
     END IF

     
     !     OPEN  (13, FILE = 'results/'//TRIM(file_gen)//'_comp_rate', FORM='formatted', STATUS='replace') ; CLOSE (13)

     !OLD INIT_GRID     !-------------------------------------------------------------
     IF (par_rank.EQ.0) THEN
        PRINT *,'at indices'
        PRINT *,'nwlt_old', nwlt_old
        PRINT *,'nwlt', nwlt
        PRINT *,' nwltj_old', nwltj_old
        PRINT *,' nwltj', nwltj
        !PRINT *,' new_grid', new_grid
        PRINT *,' j_lev_old',  j_lev_old
        PRINT *,'j_lev_a ,',j_lev_a
        PRINT *,' j_mn_init', j_mn_init
        PRINT *,' j_mx', j_mx
     END IF
     !
     ! Initialize the field database if we are not using a native restart file for the IC
     !
     IF( .NOT. (IC_from_file .AND. IC_file_fmt == 0)  ) THEN
        CALL init_DB( nwlt_old, nwlt, nwltj_old, nwltj, new_grid,&
             j_lev_old, j_lev_a, j_mn, j_mx , MAXVAL(nxyz) , nxyz_a,&
             (IC_restart .OR. (IC_from_file .AND. IC_file_fmt == 0)))
     ENDIF
     !*****************************************************************
     !*        Adapt wavelet grid to initial conditions               *
     !*****************************************************************

     iter = 0 ; iter_max = 100 ; new_grid = .TRUE. ; it = 0 ; t = t_begin 
     !--- Analytical Initial Conditions or IC from a data file

     !--Set weights for area/volume associated with each wlt collocation point
     CALL set_weights()

     num1_tmp = 0     ! DEBUG number of adapt_grid calls
 
     DO WHILE (new_grid .AND. iter <= j_lev+2 .AND. iter /= -1)
        iter = iter+1

        IF(iter == 1) THEN
           j_mn = j_mn_init ! use j_mn_init during the first iteration
        ELSE
           j_mn = j_mn_evol ! use j_mn_evol afterward
        END IF

        IF( IC_from_file .AND. IC_file_fmt /= 0 )THEN !IC from data file other then native restart format

           !
           ! read in initial data to a buffer on the first call (iter==1)
           ! then read_initial_data() is called with iter==-1 below to deallocate and
           ! clear buffer once the intitial adapted grid is formed.
           !
           CALL read_initial_data( u, nwlt , n_var, &
                IC_filename, IC_file_fmt, iter,j_IC)

        END IF
        
        IF (imask_obstacle) THEN  ! Oleg: integrate later with the obstacle mask
           !--Set up mask
           IF(ALLOCATED(penal)) DEALLOCATE (penal)
           ALLOCATE ( penal(1:nwlt), STAT=io_status )
           CALL test_alloc( io_status, 'penal in main', nwlt )
           penal = user_chi(nwlt,t)
        END IF

        CALL user_pre_process
        !
        ! we always need to call user_initial_conditions so even when adapting to  intital data the other variables
        !   get filled in DG
        !
        CALL user_initial_conditions( u, nwlt, n_var, t, scl, scl_fltwt, iter)

        IF(sgsmodel /= 0) CALL SGS_initial_conditions (u, nwlt, n_var, t, scl, scl_fltwt)

        CALL user_post_process
        !
        ! CAll case specific statistics routine
        ! Last arg 0 for adapting to IC then 1 for main integration loop
        !
        !CALL resolved_stats(u, j_mn, 0)

        ! what about the scales no model or cvs cases.. we still want the run time stats..
        IF(print_SGS_stats .OR. sgsmodel /= 0) CALL SGS_stats ( u ,j_mn, 0)
        CALL user_stats(u, j_mn, 0)


        !
        ! Check Exact Solution if it exists before adapting grid. This will always show zero in the case  
        ! where the IC is defined by the same analytical equations as the exact solution
        !
        ! We only compare the actual variable that are being adapted to (those being interpolated to new grid each time though 
        ! this loop)
        !
        IF(n_var_exact > 0) THEN
           IF (par_rank.EQ.0) THEN
              PRINT *,''
              PRINT *,'===================================================='
              PRINT *,'== Before adapting grid                           =='
           END IF
           CALL Check_Exact_Soln(u,  u_ex,  t, scl,(n_var_exact_soln(:,0) .AND. n_var_interpolate(:,0)) )
        END IF

        !
        !============ Additional variables to base grid adaptation
        ! 
        !

        IF( n_var_additional > 0 ) CALL user_additional_vars(t, 0 ) 
        IF( hypermodel /= 0 ) THEN
  	       !NOTE: arrays allocation could be modified, once the stuctrue of the code reorganized such that
		   !      there is no mutual use of hyperbolic and user_case modules
           IF(ALLOCATED(c_sound))DEALLOCATE(c_sound)
           ALLOCATE ( c_sound(1:nwlt), STAT=io_status )
           CALL test_alloc( io_status, 'c_sound in main', nwlt )
           c_sound = user_sound_speed(u(1:nwlt,1:n_integrated),n_integrated,nwlt)
           CALL hyper_additional_vars(u,nwlt,c_sound,0)
        END IF

        CALL user_scalar_vars( 0 ) !update any user defined scalar variables
        
        ! --- WARNING ---
        ! do we have to have global scales(:) ?
        ! --- WARNING ---
        CALL scales (0, u, nwlt, n_var, n_var_adapt(:,0), n_var_index(:), scl, scl_fltwt)



!!$        ! DEBUG -----------------------------
!!$        IF (ALLOCATED(u_tmp)) DEALLOCATE (u_tmp); ALLOCATE (u_tmp(nwlt,n_var))
!!$        IF (ALLOCATED(du)) DEALLOCATE (du); ALLOCATE (du(n_var,nwlt,dim))
!!$        IF (ALLOCATED(d2u)) DEALLOCATE (d2u); ALLOCATE (d2u(n_var,nwlt,dim))
!!$        u_tmp = u
!!$        PRINT *, ''; PRINT *, 'c_diff_fast(10)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 10, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 1) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = du(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'du, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 1+i)   ! dU
!!$        END DO
!!$        u = u_tmp
!!$        PRINT *, ''; PRINT *, 'c_diff_fast(11)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 11, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 10) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = du(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'du, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 10+2*i-1)   ! dU
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = d2u(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'd2u, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 10+2*i)     ! d2U
!!$        END DO
!!$        u = u_tmp
!!$        PRINT *, ''; PRINT *, 'c_diff_fast(01)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 01, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 100) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = d2u(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'd2u, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 100+i) ! d2U
!!$        END DO
!!$
!!$        u = u_tmp; DEALLOCATE(u_tmp,du,d2u)
!!$        CALL update_db_from_u(  u , nwlt ,n_var  , 1, n_var , 1 )
!!$        DO i=1,n_var
!!$           WRITE (*,'("MAXVAL(ABS(u_out(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
!!$        END DO
!!$        PAUSE 'finished writing before forward transform in MAIN'
!!$        ! DEBUG -----------------------------




        !
        !************ Forward Wavelet Transform ****************
        ! we do fwd transform on interpolate and adapt variables
        !
        !debugging
!!$        u = 0.0_pr
!!$        DO i=1,dim
!!$           WRITE(*,'("ixyz(",I1,")=",$)') i
!!$           READ *, ixyz(i)
!!$        END DO
!!$        ixyz = 1
!!$        PRINT *, ixyz(1:dim)
!!$        CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,i1(1), 0)
!!$
!!$        PRINT *, x(i1(1),:)
!!$        u(i1(1),1)=1.0_pr
!
!        !TEST
!        DO i = 1,n_var
!        tmp = SUM(u(:,i)*u(:,i))
!        IF( tmp > 0.0_pr) WRITE(*,'( "before trns u(:,",i1,") ",es30.20 )') i, SQRT(tmp)
!        END DO
!        !END TEST
!!$        CALL update_db_from_u(  u , nwlt ,n_var  , 1, n_var , 1 )
!!$        DO i=1,n_var
!!$           WRITE (*,'("MAXVAL(ABS(u_in(:),",I2,"))=",E12.5)') i, MAXVAL(ABS(u(:,i)))
!!$        END DO        
!!$        CALL count_DB(.TRUE.,2,6, VERB=.TRUE.)


        CALL c_wlt_trns_mask (u, u, n_var, n_var_interpolate(:,0), n_var_adapt(:,0), .TRUE., .FALSE.,&
             nwlt, nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_FWD, DO_UPDATE_DB_FROM_U, DO_NOT_UPDATE_U_FROM_DB)

        
        DO i=1,n_var
           WRITE (*,'("MAXVAL(ABS(u_out(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
        END DO

!!$        !        PRINT *, 'error=',MAXVAL(ABS(u-u_ex))
!!$        !TEST
!!$        CALL update_u_from_db(  u_ex , nwlt ,n_var  , 1, n_var , 1 )
!!$
!!$		PRINT *, MAXVAL(ABS(u-u_ex))
!!$        DO i = 1, n_var
!!$        tmp = SUM(u(:,i)*u(:,i))
!!$        IF( tmp > 0.0_pr) WRITE(*,'( "after trns u(:,",i1,") ",es30.20 )') i, SQRT(tmp)
!!$        END DO
!!$        STOP
!!$        !END TEST

        !
        ! DEBUGGING, Place a single point in wlt space
        ! 
        !        CALL place_pt_wlt_space(j_mx)

        !
        ! re-allocate u_old array  (for wrk version)
        !
        IF ( TYPE_DB == DB_TYPE_WRK ) THEN
           IF( nwlt /= nwlt_old ) THEN
              IF( ASSOCIATED(u_old) ) DEALLOCATE (u_old)
              ALLOCATE ( u_old(1:nwlt,1:n_var), STAT=io_status )
              CALL test_alloc( io_status, 'u_old in main', nwlt )
              u_old = 0.0_pr
           END IF
           u_old = u
        END IF


        !--Save the solution at the most recent time step
        CALL save_solution(nwlt, n_var, scl, 0)






        !************ Analyzing wavelet coefficients ***************
        !*        Start grid adaptation criteria                   *
        !*    Coefficients below EPS threshold are set to zero     *
        !*                                                         *
        !***********************************************************


        j_lev_old = j_lev ! Save j_lev to see if we need to update grid indices

        !
        ! adapt to new grid with values of u still in db from above
        ! inverse trans at end of adapt grid and get values back into u
        !

        CALL adapt_grid( 0  ,eps , j_lev_old, j_lev_a, j_mn, j_mx, nxyz_a, ij_adj,&
                adj_type, scl ,new_grid)
        
!!$        ! DEBUG -----------------------------
!!$        IF (ALLOCATED(u_tmp)) DEALLOCATE (u_tmp); ALLOCATE (u_tmp(nwlt,n_var))
!!$        IF (ALLOCATED(du)) DEALLOCATE (du); ALLOCATE (du(n_var,nwlt,dim))
!!$        IF (ALLOCATED(d2u)) DEALLOCATE (d2u); ALLOCATE (d2u(n_var,nwlt,dim))
!!$        u_tmp = u
!!$        PRINT *, ''; PRINT *, 'c_diff_fast(10)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 10, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 1) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = du(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'du, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 1+i)   ! dU
!!$        END DO
!!$        u = u_tmp
!!$        PRINT *, ''; PRINT *, 'c_diff_fast(11)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 11, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 10) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = du(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'du, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 10+2*i-1)   ! dU
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = d2u(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'd2u, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 10+2*i)     ! d2U
!!$        END DO
!!$        u = u_tmp
!!$        PRINT *, ''; PRINT *, 'c_diff_fast(01)'
!!$        CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 01, n_var, 1, n_var)
!!$        CALL save_solution(nwlt, n_var, scl, 100) ! U
!!$        DO i=1,dim
!!$           DO ii=1,n_var
!!$              u(1:nwlt,ii) = d2u(ii,1:nwlt,i)
!!$           END DO
!!$           PRINT *, 'd2u, dim=', i
!!$           CALL save_solution(nwlt, n_var, scl, 100+i) ! d2U
!!$        END DO
!!$
!!$        u = u_tmp; DEALLOCATE(u_tmp,du,d2u)
!!$        CALL update_db_from_u(  u , nwlt ,n_var  , 1, n_var , 1 )
!!$        DO i=1,n_var
!!$           WRITE (*,'("MAXVAL(ABS(u_out(:),",I2,"))=",E22.15)') i, MAXVAL(ABS(u(:,i)))
!!$        END DO
!!$        PAUSE 'finished writing after ADAPT_GRID'
!!$        ! DEBUG -----------------------------


        IF( BTEST(debug_level,0) ) THEN        ! print statistics from MAIN
           num1_tmp = num1_tmp + 1             ! number of adapt_grid calls
           nwlt_p_ghost_global = nwlt_p_ghost
#ifdef MULTIPROC
           CALL parallel_global_sum (INTEGER=nwlt_p_ghost_global)
#endif

           IF (par_rank.EQ.0) THEN
              WRITE (6, '(" ")')
              WRITE (6, '("********************************************************************************")')
              WRITE (6, &
                   '("* j_lev = ", i3, " nwlt  = ", i10,"(% = ", f10.4, ") nxyz = (",i6,",",i6,",",i6,")")') &
                   j_lev, nwlt_global, wlt_comp(nwlt_global), nxyz(1:3)
              WRITE (6, &
                   '("*    nwlt + nghost  = ", i10,"(% = ", f10.4, ")" )') &
                   nwlt_p_ghost_global, wlt_comp(nwlt_p_ghost_global)
              WRITE (6, '("********************************************************************************")')
              WRITE (6, '(" ")')
           END IF
        END IF


        !-- Update weights for area/volume associated with each wlt collocation point
        CALL set_weights()


        !DO i=1,n_var
        !   WRITE(*,'("before Check_Exact_Soln MAXVAL(ABS(u(1:",i6,",",i2,")) = ", f15.7 )' ) nwlt, i, MAXVAL(ABS(u(1:nwlt,i)))
        !END DO
        !PRINT *,'before Check_Exact_Soln MAXVAL(ABS(u)) ',MAXVAL(ABS(u)) 
        IF(n_var_exact > 0.AND.par_rank.EQ.0) PRINT *,'before Check_Exact_Soln MAXVAL(ABS(u_ex)) ',MAXVAL(ABS(u_ex)) 

        !
        !Check Exact Solution if it exists
        !
        ! We only compare the actual variable that are being adapted to (those being interpolated to new grid each time though 
        ! this loop)
        !


        IF(n_var_exact > 0) THEN
           IF (par_rank.EQ.0) THEN
              PRINT *,''
              PRINT *,'===================================================='
              PRINT *,'== After adapting grid                            =='
           END IF
           CALL Check_Exact_Soln(u,  u_ex,  t, scl,(n_var_exact_soln(:,0) .AND. n_var_interpolate(:,0)) )
           !PRINT *, MAXVAL(u-u_ex), MINVAL(u-u_ex)
        END IF

        
        !
        ! Write to log file during initial adaptation
        !
        IF (par_rank.EQ.0) THEN
           OPEN (UNIT=UNIT_LOG, FILE=file_name_log, FORM='formatted', STATUS='UNKNOWN', POSITION='append', IOSTAT=io_status)
           IF (io_status.NE.0) CALL error_opening (file_name_log)
        END IF
        ! IF you change what is written to the log file MAKE SURE you change the log file 
        ! header above. (Search up for LogFileHeader)
        IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', &
             FMT='(i3,1x,  2(es10.4,1x),i2,1x,i7,1x,3(i8,1x),es10.4 )') &
             -iter, 0.0, 0.0 , j_lev, nwlt_global, nxyz(1), nxyz(2), nxyz(3), eps
        !
        ! save # of active pts on each level
        !
        nwlt_tmp = Nwlt_lev(1,1); CALL parallel_global_sum (INTEGER=nwlt_tmp)
        IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') nwlt_tmp
        DO i = 2,j_lev
           nwlt_tmp = Nwlt_lev(i,1)- Nwlt_lev(i-1,1); CALL parallel_global_sum (INTEGER=nwlt_tmp)
           IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') nwlt_tmp
        END DO
        IF (par_rank.EQ.0) THEN
           DO i = j_lev+1,j_mx
              WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') 0
           END DO
           WRITE (UNIT=UNIT_LOG,ADVANCE='YES', FMT='( 1x)')
           CLOSE(UNIT_LOG)
        END IF
        
        
        IF(.NOT.(new_grid .AND. iter <= j_lev+2 .AND. iter /= -1) .AND. j_mx_adj < j_mx .AND. IC_adapt_grid) THEN
           new_grid = .TRUE.
           iter = 1
           j_mx_adj = j_mx
        END IF
        
        IF (.NOT.DEBUG_TS) THEN
           IF( BTEST(debug_level,0) ) PAUSE
        END IF

     END DO
     
     IF( BTEST(debug_level,0).AND.par_rank.EQ.0 ) &                    ! print statistics from MAIN
          PRINT *, 'DEBUG: number of adapt_grid call is ', num1_tmp    !
!!$     PAUSE
     
     !
     ! release memory of initial data buffer if it hasn't already been done
     ! If iter=-1 then it was set this way in read_initial_data() to tell us that the buffer is already deallocated.
     !
     IF( IC_from_file .AND. IC_file_fmt /= 0 .AND. iter /= -1) THEN
        iter = -1
        CALL read_initial_data( u, nwlt , dim, &
             IC_filename, IC_file_fmt, iter ,j_IC)
     END IF

     IF( iter /= -1) THEN
        iter = -1
        CALL user_initial_conditions( u, nwlt, n_var, t, scl, scl_fltwt, iter)
     END IF
  END IF ! from IC or restart
  j_mn = j_mn_evol ! resets j_mn to the right value of j_mn after IC\
  j_mx_adj = j_mx
  IF (par_rank.EQ.0) PRINT *,'End of Initial Conditions'

!!$  PAUSE; CALL parallel_finalize; STOP

  CALL CPU_TIME (t2)
  
  t12 = t2 - t1
  t12_global = t12
#ifdef MULTIPROC
  CALL parallel_global_sum (REAL=t12_global)
#endif
  IF (par_rank.EQ.0) &
       WRITE (6,'("CPU TIME (USING CPU_TIME) at #0:", es12.5,", sum:",es12.5)') &
       t12, t12_global

  !*****************************************************************
  !*  End of Adapt wavelet grid to initial conditions section      *
  !*****************************************************************

  !
  ! Ensure that the data array is zero for variables that were not adapted to in initial conditions section
  ! or in the case of restart we will zero out vars that will not be adapted to in main time integration loop
  !
  DO ie = 1,n_var
     IF( IC_restart) THEN
        IF( .NOT. (n_var_interpolate(ie,1) .OR. n_var_adapt(ie,1)) ) u(:,ie) = 0.0_pr
     ELSE
        IF( .NOT. (n_var_interpolate(ie,0) .OR. n_var_adapt(ie,0)) ) u(:,ie) = 0.0_pr
     END IF
  END DO
  
  t5 = 0.0 ! initialize timer

  
  !********* Save stats to _log file after last adapt, before first time integration loop *******************
  IF (par_rank.EQ.0) THEN
     OPEN  (UNIT=UNIT_LOG, FILE=file_name_log, FORM='formatted', STATUS='UNKNOWN', POSITION='append', IOSTAT=io_status)
     IF (io_status.NE.0) CALL error_opening (file_name_log)
  END IF
  ! IF you change what is written to the log file MAKE SURE you change the log file 
  ! header above. (Search up for LogFileHeader)
  IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG, ADVANCE='NO', &
       FMT='(3(es10.4,1x),i2,1x,i7,1x,3(i8,1x),es10.4  )') &
       t, dt, t5 , j_lev, nwlt_global, nxyz(1), nxyz(2), nxyz(3), eps
  !
  ! save # of active pts on each level
  !
  nwlt_tmp = Nwlt_lev(1,1); CALL parallel_global_sum (INTEGER=nwlt_tmp)
  IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') nwlt_tmp
  DO i = 2,j_lev
     nwlt_tmp = Nwlt_lev(i,1)- Nwlt_lev(i-1,1); CALL parallel_global_sum (INTEGER=nwlt_tmp)
     IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') nwlt_tmp
  END DO
  IF (par_rank.EQ.0) THEN
     DO i = j_lev+1,j_mx
        WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') 0
     END DO
     WRITE (UNIT=UNIT_LOG,ADVANCE='YES', FMT='( 1x)')      
     CLOSE(UNIT_LOG)
  END IF
  
  
  !*************************************************************
  !  BEGIN TIME INTEGRATION LOOP
  !*************************************************************
  IF (par_rank.EQ.0) WRITE (6,'("Start Time Integration"/)')
  new_grid = .TRUE.

  !PAUSE 
  !*********** Initial Conditions ************
  IF(IC_restart) THEN
     iwrite = IC_restart_station !write next file # as one plus the restart file #
     twrite = t 
     first_loop_after_restart = .TRUE.
  ELSE
     iwrite = 1
     it = 0 ; t = t_begin ; twrite = t_begin + dtwrite;
     first_loop_after_restart = .FALSE.
  END IF
  first_time_integration_iter = .TRUE.
  dt_original = dt
  ALLOCATE ( force(1:dim), STAT=io_status )
  CALL test_alloc( io_status, 'force in main', dim )
  force = 0.0_pr

  !--Timing
  CALL CPU_TIME (t1)

  ! TEST ONLY!!!
  ! for testign Cylinder case..
  !  u(:,1:dim) = 0.0_pr
  !  PRINT *,'TEST SETTING u(:,1:dim) = 0.0 at beginning of time stepping'

  !--Set weights for area/volume associated with each wlt collocation point
  CALL set_weights()
  
  !PAUSE
  CALL CPU_TIME (t6) ! for timing written to _log file
  DO WHILE (t < t_end)
     CALL CPU_TIME (t3)
     it = it + 1
     IF (par_rank.EQ.0) THEN
        WRITE (*,'(" ")')
        WRITE (*,'(" ")')
        WRITE (*,'(A,I10)') 'Begin Iteration ',it
     END IF

     write(it_string,'(I4.4)') it
     
     !debug
     IF (par_rank.EQ.0) WRITE (*,'(A)') 'Field var stats, begining of time step'
     DO i=1,n_var
        tmp1 = MINVAL(u(:,i)); tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        !WRITE(*,'(" ||u_i||L2   ", A, es15.8)' ) u_variable_names(i), SQRT ( SUM( (u(:,i)**2)*dA )/ sumdA  )
        IF (par_rank.EQ.0) WRITE(*,'(" MINMAX(u_i) ", A, 2(es15.8,1X) )' ) u_variable_names(i), tmp1, tmp2
        IF (par_rank.EQ.0) WRITE(*,'(" ")' )
     END DO
     !end debug   
     
     !
     ! set eps from eps_init and eps_run
     !
     IF( ABS(eps - eps_run) > 1.0D-10 ) THEN
        eps = eps + (eps_run - eps_init)/ eps_adapt_steps
     END IF
     PRINT *,'eps = ', eps



     IF (DEBUG_TS) THEN
        debug_level = 31
        PRINT *, '--------------------------------------------'
        PRINT *, 'WARNING, debug_level reset to 31 in main:899'
        PRINT *, '--------------------------------------------'
     END IF

     !
     ! Setup up any model filter masks needed 
     !
     IF(  sgsmodel >= 1 .OR. ExplicitFilter .OR. ExplicitFilterNL ) THEN
        PRINT *,'Finding mdl filter masks '
        CALL make_mdl_filts( u(1:nwlt,n0:n0+n_integrated-1), n_integrated, scl, &
             mdl_filt_type_grid, mdl_filt_type_test ) 

        PRINT *,'In main() '
        PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
        PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
        PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)

     END IF

     !
     ! Apply grid filter if an explicit filter is called for 
     !
     IF ( ExplicitFilter ) THEN
        PRINT *,'Apply grid filter as an explicit filter'
        CALL mdl_filt_by_type(u(1:nwlt,n0:n0+n_integrated-1),n_integrated,GRIDfilter)
        IF(GRIDfilter == MDL_FILT_LPlocal) THEN
           WRITE(*,'("WARNING: low pass filter is not a projection filter and should not be used to explicitly filter u")')
        END IF
     END IF
     !
     ! Calculate any SGS model forcing
     ! 
     IF(sgsmodel /= 0) THEN
        !-- SGS model step
        PRINT *,'--------------- SGS model step ---------------------'
        CALL sgs_model_setup( nwlt )

        IF(SGS_TimeIntegrationType /= 1 ) THEN
           CALL user_sgs_force(u, nwlt) 
        ELSE IF(SGS_TimeIntegrationType == 1 .AND.  N_SGS_TimeIntegration < n_integrated ) THEN
           CALL user_sgs_force(u, nwlt) 
           sgs_mdl_force(:,1:N_SGS_TimeIntegration) = 0.0_pr
        END IF

     END IF

     !
     ! Calculate hyperbolic module variables
     ! 
     IF(hypermodel /= 0) THEN
        !NOTE: arrays allocation could be modified, once the stuctrue of the code reorganized such that
        !      there is no mutual use of hyperbolic and user_case modules
        IF(ALLOCATED(c_sound))DEALLOCATE(c_sound)
        ALLOCATE ( c_sound(1:nwlt), STAT=io_status )
        CALL test_alloc( io_status, 'c_sound in main', nwlt )
        c_sound = user_sound_speed(u(1:nwlt,1:n_integrated),n_integrated, nwlt)
        CALL hyper_pre_process(u,nwlt,n_var,c_sound)
     END IF

     IF (imask_obstacle) THEN  
        !--Set up mask
        IF(ALLOCATED(penal) ) THEN
           IF(size(penal) /= nwlt) THEN 
              DEALLOCATE(penal)
              ALLOCATE ( penal(nwlt), STAT=io_status )
              CALL test_alloc( io_status, 'penal in main', nwlt )
           END IF
        ELSE
           ALLOCATE ( penal(nwlt), STAT=io_status )
           CALL test_alloc( io_status, 'penal in main', nwlt )
        END IF
        penal = user_chi(nwlt,t)
     END IF


!!$     PRINT *, '!'
!!$     PRINT *, '!  WARNING !'
!!$     PRINT *, '!  U has been rounded ro REAL*4'
!!$     PRINT *, '!'
!!$     u(:,:) = 1.0_pr*REAL(u(:,:),4)

     CALL user_pre_process
     
     !
     !  time advancement 
     !
     IF( time_integration_method == TIME_INT_Meth2  ) THEN

!!$! Oleg: next  line commentd because the code uses lv_*
!!$! need to be uncommented and modified accordingly to be DB independent
!!$        CALL time_adv_meth2(u,nwlt,it,cfl,t)

     ELSE IF( time_integration_method == TIME_INT_Krylov ) THEN

        CALL kry_time_step (u(1:nwlt,1:n_integrated), u(1:nwlt,n_var_pressure), nwlt, dt, t)

     ELSE IF( time_integration_method == TIME_INT_Crank_Nicholson ) THEN

        CALL time_adv_cn (u(1:nwlt,1:n_integrated), u(1:nwlt,n_var_pressure), nwlt, t)

     ELSE
        PRINT *,' Unsupported Time Integration Method: time_integration_method = ', time_integration_method
        PRINT *,' Exiting ...'
        stop

     END IF

     CALL user_post_process

!!$     PRINT *, '!'
!!$     PRINT *, '!  WARNING !'
!!$     PRINT *, '!  U has been rounded ro REAL*4'
!!$     PRINT *, '!'
!!$     u(:,:) = 1.0_pr*REAL(u(:,:),4)
     
     !debug
     IF (par_rank.EQ.0) PRINT *,'Field var stats, After time advancement'
     DO i=1,n_var
        tmp1 = MINVAL(u(:,i)); tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        !WRITE(*,'(" ||u_i||L2   ", A, es15.8)' ) u_variable_names(i), SQRT ( SUM( (u(:,i)**2)*dA )/ sumdA  )
        IF (par_rank.EQ.0) WRITE(*,'(" MINMAX(u_i) ", A, 2(es15.8,1X) )' ) u_variable_names(i), tmp1, tmp2
        IF (par_rank.EQ.0) WRITE(*,'(" ")' )
     END DO
     !end debug  

     !--Calculate cfl
     CALL cal_cfl (u(:,1:n_integrated), cfl)
     PRINT *,'CFL = ', cfl
     IF (cfl>cflmax) THEN !--Limit time step
        PRINT *,'WARNING: dt being limited by cfl>cflmax: dt, dt_new',dt , dt * cflmax/cfl
     
        dt = MIN(dtmax,dt * cflmax/cfl)
        !OLEG. I have commented this out because I want to dump every time step, without limiting dt by dt_write..
        ! we will come up with an input flag for this as soona s I can. D.G.
        !IF( dt >= dtwrite ) THEN
        !   dt = dtwrite !limit dt based on dtwrite
        !   PRINT *,'WARNING: dt being limited by dtwrite, setting dt = dtwrite '
        !END IF
        cfl = cflmax
		dt_changed = .TRUE.
	 ELSE IF( dt_changed .AND. t-t_begin<=t_adapt) THEN 
	    dt = MIN(1.5_pr*dt, dt_original, dt * cflmax/cfl)
		PRINT *, 'dt is increased toward original: dt=',dt
		IF( dt == dt_original) dt_changed = .FALSE.
     END IF

     !
     !============ Additional variables to base grid adaptation put here, e.g. u(1:nwlt,ie+1)
     !

     IF( n_var_additional > 0 ) CALL user_additional_vars( t, 1 ) 
     IF ( hypermodel > 0 ) CALL hyper_additional_vars(u(1:nwlt,1:n_var),nwlt,u(1:nwlt,1)*0.0_pr,1)

     CALL user_scalar_vars( 1) !update any user defined scalar variables

     CALL scales(1,u(1:nwlt,1:n_var) , nwlt, n_var, n_var_adapt(:,1),  &
          n_var_index(:),scl, scl_fltwt)

     DO i=1,n_var
        WRITE (*,'(I4,A,F15.5,A,3(F15.5,1X) )') &
             i,' scl=',scl(i),' Uminmax=',MINVAL(u(1:nwlt,i)),MAXVAL(u(1:nwlt,i)),MAXVAL(ABS(u(1:nwlt,i)))
     END DO
!     PAUSE 'in main 1050'

     !WRITE(6,'("It = ",i6," t = ",e12.5," nwlt = ",i8, " (% = ", f10.4 ,")" )') &
     !     it,timescl*t,nwlt , wlt_comp()  !to stdout



     !
     IF (t >= twrite) THEN      
        WRITE (6, '("iwrite=", i4, " twrite=", es9.2, " t=", es9.2, " eps=",es9.2)') iwrite,  &
             timescl*twrite,  timescl*t, eps
     END IF



     !
     ! Calculate any statitics
     !
     !CALL resolved_stats(u, j_mn, 0)
     IF(print_SGS_stats .OR. sgsmodel /= 0) CALL SGS_stats ( u ,j_mn, 0)
     CALL user_stats(u ,j_mn, 1)


     !************ Forward Wavelet Transform ****************
     ! fwd wlt transform is done on adapted, interpolated and saved variables (if we are saving this time step)
     ! The inverse wlt transform at the end of the loop is only done on the interpolated variables
     ! 
     CALL c_wlt_trns_mask(u, u, n_var, n_var_interpolate(:,1), (n_var_adapt(:,1) .OR. (t > twrite .AND. n_var_save )), .TRUE. ,&
          .FALSE., nwlt, &
          nwlt, j_lev, j_lev, HIGH_ORDER, WLT_TRNS_FWD, DO_UPDATE_DB_FROM_U, DO_NOT_UPDATE_U_FROM_DB)


     !
     ! This print out of wavelet coefficients is only for wrk version,
     ! because in db versions the wlt coeffients are not restored to u at this point.
     ! (See lart arg of c_wlt_trns_mask() in call above: DO_NOT_UPDATE_U_FROM_DB
     !
     IF ( TYPE_DB == DB_TYPE_WRK .AND. BTEST(debug_level,0) ) THEN
        DO i=1,n_var
           WRITE (*,'(I4,A,F15.5,A,3(F15.5,1X) )') &
                i,' scl=',scl(i),' COEFminmax=',MINVAL(u(1:nwlt,i)),MAXVAL(u(1:nwlt,i)),MAXVAL(ABS(u(1:nwlt,i)))
        END DO
     END IF
     !
     ! re-allocate u_old array  (for wrk version)
     !	
     IF ( TYPE_DB == DB_TYPE_WRK ) THEN
        IF( nwlt /= nwlt_old .OR. first_loop_after_restart ) THEN
           IF( ASSOCIATED(u_old) ) DEALLOCATE (u_old)
           ALLOCATE   (u_old(1:nwlt,1:n_var), STAT=io_status )
           CALL test_alloc( io_status, 'u-old in main', nwlt*n_var )
           u_old = 0.0_pr
        END IF
        u_old = u
     END IF

     !
     !check control file <run name>.forcewrite in working directory,
     !
     PRINT *,'Checking for forcewrite file:',TRIM(file_gen)//'forcewrite' 
     INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)
     IF( test_forcewrite ) PRINT *,'Forcing write of data'

     IF (t  >= twrite .OR. test_forcewrite ) THEN  


        !--Save the solution
        CALL save_solution(nwlt, n_var, scl, iwrite)

        !--Save the solution in wavelet space
        !        IF (INT (t/dtwrite) > 0 .AND. ABS (t - INT (t/dtwrite)*dtwrite) < dt) THEN  
        IF (wlog) WRITE (6,*) "Saving data ..."
        twrite = twrite + dtwrite
        iwrite = iwrite + 1 !uncommented DanG. 6/16/2003
     END IF

     CALL CPU_TIME (t5)
     
     
     !********* Save stats to _log file*******************
     IF (par_rank.EQ.0) THEN
        OPEN  (UNIT=UNIT_LOG, FILE=file_name_log,  FORM='formatted', STATUS='UNKNOWN', POSITION='append',IOSTAT=io_status)
        IF (io_status.NE.0) CALL error_opening (file_name_log)
     END IF
     ! IF you change what is written to the log file MAKE SURE you change the log file 
     ! header above. (Search up for LogFileHeader)
     ! time is since top of main loop for first iteration,
     ! then for iter>1 it is the real loop time from this point.
     !
     IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', &
          FMT='(3(es10.4,1x),i2,1x,i7,1x,3(i8,1x),es10.4 )') &
          t, dt, t5-t3, j_lev, nwlt_global, nxyz(1), nxyz(2), nxyz(3),eps
     !
     ! save # of active pts on each level
     !
     nwlt_tmp = Nwlt_lev(1,1); CALL parallel_global_sum (INTEGER=nwlt_tmp)
     IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') nwlt_tmp
     DO i = 2,j_lev
        nwlt_tmp = Nwlt_lev(i,1)- Nwlt_lev(i-1,1); CALL parallel_global_sum (INTEGER=nwlt_tmp)
        IF (par_rank.EQ.0) WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') nwlt_tmp
     END DO
     IF (par_rank.EQ.0) THEN
        DO i = j_lev+1,j_mx
           WRITE (UNIT=UNIT_LOG,ADVANCE='NO', FMT='( 1x,i15,1x)') 0
        END DO
        WRITE (UNIT=UNIT_LOG,ADVANCE='YES', FMT='( 1x)')
        CLOSE (UNIT_LOG)
     END IF
     
     
     CALL CPU_TIME (t6)
     
     !************ Analyzing wavelet coefficients ***************
     !*        Start grid adaptation criteria                   *
     !*    Coefficients below EPS threshold are set to zero     *
     !*                                                         *
     !***********************************************************

     !DG1206 adapt to new grid with values of u stil in db from above
     !DG1206 inverse trans at end of adapt grid and get values back into u


     CALL adapt_grid( 1  ,eps , j_lev_old, j_lev_a, j_mn, j_mx, nxyz_a, ij_adj,&
          adj_type, scl ,new_grid)


     IF (par_rank.EQ.0) PRINT *,'Field var stats, After grid adaptation. (Interpolation to new grid)'
     DO i=1,n_var
        tmp1 = MINVAL(u(:,i)); tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        !WRITE(*,'(" ||u_i||L2   ", A, es15.8)' ) u_variable_names(i), SQRT ( SUM( (u(:,i)**2)*dA )/ sumdA  )
        IF (par_rank.EQ.0) WRITE(*,'(" MINMAX(u_i) ", A, 2(es15.8,1X) )' ) u_variable_names(i), tmp1, tmp2
        IF (par_rank.EQ.0) WRITE(*,'(" ")' )
     END DO


     CALL CPU_TIME (t4)

     IF (wlog) WRITE (6, '("t= ", es8.2, " dt= ", es8.2, " cpu= ", es8.2, " j_lev= ", i2, " nwlt= ", i10/)') &
          t, dt, t4-t3, j_lev, nwlt


     IF( BTEST(debug_level,0) ) THEN        ! print statistics from MAIN
        nwlt_p_ghost_global = nwlt_p_ghost
        CALL parallel_global_sum (INTEGER=nwlt_p_ghost_global)
        IF (par_rank.EQ.0) THEN
           PRINT *,''
           WRITE (6, '("********************************************************************************")')
           WRITE (6, '("* It          = ",i6     )') it  
           WRITE (6, '("* t           = ", es9.2 )') timescl*t
           WRITE (6, '("* dt          = ", es9.2 )') timescl*dt
           WRITE (6, '("* j_lev       = ", i2    )') j_lev
           WRITE (6, '("* nwlt        = ", i10," (% = ",f10.4, ")" )')  nwlt_global, wlt_comp(nwlt_global)
           WRITE (6, '("* nwlt+nghost = ", i10," (% = ",f10.4, ")" )') &
                nwlt_p_ghost, wlt_comp(nwlt_p_ghost)
           WRITE (6, '("* nxyz        = (", i4,",",i4,",",i4,")")') nxyz(1:3)
           WRITE (6, '("* cpu         = ", es8.2 )') t4-t3
           WRITE (6, '("* cpu/nwlt    = ", es8.2 )') (t4-t3) / real(nwlt_global)
           WRITE (6, '("* cpu/nwlt+nghost = ", es8.2 )') (t4-t3) / real(nwlt_p_ghost)
           WRITE (6, '("********************************************************************************")')
           PRINT *,''
        END IF
     END IF


     !--Update weights for area/volume associated with each wlt collocation point
     CALL set_weights()

     !
     !--Calculate error
     !
     ! Check Exact Solution if it exists
     IF(n_var_exact > 0) THEN
        PRINT *,''
        PRINT *,'===================================================='
        CALL Check_Exact_Soln(u,  u_ex,  t, scl,n_var_exact_soln(:,1))
     END IF

     !
     ! Check is either dt < dtmin or
     ! cfl < cflmin
     !
     IF( dt < dtmin ) THEN
        PRINT *,'Error, dt < dtmin, Exiting main loop...'
        EXIT !exit main loop
     END IF

     IF (cfl < cflmin) THEN
        PRINT *,'Error, cfl < cflmin, Exiting main loop...'
        EXIT !exit main loop
     END IF

     first_loop_after_restart = .FALSE. ! reset flag
     first_time_integration_iter = .FALSE. ! reset flag
     
     IF( BTEST(debug_level,0) ) THEN        ! print statistics from MAIN
        PAUSE
     END IF
     !
     ! The following call is needed on unpatched absoft compiler to make it release memory
     !
#ifdef COMPILER_UNPATCHED_ABSOFT
     call release_cache()
#endif 


!!$     PRINT *, '!'
!!$     PRINT *, '!  WARNING !'
!!$     PRINT *, '!  U has been rounded ro REAL*4'
!!$     PRINT *, '!'
!!$     u(:,:) = 1.0_pr*REAL(u(:,:),4)
     

  END DO
  !*************************************************************
  !  END TIME INTEGRATION LOOP
  !*************************************************************

  CLOSE(3)

  CALL CPU_TIME (t2)
  
  t12 = t2 - t1
  t12_global = t12
  CALL parallel_global_sum (REAL=t12_global)
  IF (par_rank.EQ.0) &
       WRITE (6,'("CPU TIME (USING CPU_TIME) at #0:", es12.5,", sum:",es12.5)') &
       t12, t12_global
  

  CALL user_stats(u, j_mn, -1) ! final user defiend sttistics output

  
  ! clean alocated in main:
  IF (ALLOCATED(scaleCoeff)) DEALLOCATE(scaleCoeff)
  IF (ASSOCIATED(scl)) DEALLOCATE(scl)
  IF (ASSOCIATED(scl_global)) DEALLOCATE(scl_global)
  IF (ALLOCATED(force)) DEALLOCATE(force)
  
  IF (ALLOCATED(penal)) DEALLOCATE(penal)                      ! IF (imask_obstacle)
  IF (ALLOCATED(c_sound)) DEALLOCATE(c_sound)                  ! IF( hypermodel /= 0 )
  IF (ASSOCIATED(u_old)) DEALLOCATE(u_old)                     ! IF ( TYPE_DB == DB_TYPE_WRK )


  CALL release_memory_DB
  CALL parallel_finalize

END PROGRAM wavelet_transform


!* CVS Log
!* $Log: wlt_3d_main.f90,v $
!* Revision 1.11  2006/04/18 22:23:30  dan
!* fixed writing of _log file
!*
!* Revision 1.10  2006/04/12 23:55:57  dan
!* Added new program compare_results for testing
!*
!* Revision 1.9  2006/04/11 23:40:56  dan
!* Dan G.
!*
!* Revision 1.8  2006/03/20 20:20:18  dan
!* Fixed some write statements with a comma before the first argument, (IBM compiler didn't like this)
!*
!* Revision 1.7  2006/02/21 22:25:32  dan
!* Add writing file that track number of wavelets per level
!* Change some PRINT to WRITE to facilitate debugging
!*
!* Revision 1.6  2006/01/04 20:36:56  dan
!* Added argument t (time ) to calls to
!* user_additional_vars(t, 0 )
!*
!* Revision 1.5  2005/12/20 16:06:39  dan
!* *** empty log message ***
!*
!* Revision 1.4  2005/11/15 23:35:09  dan
!* working on optimizinf db_lines This version works so far..
!*
!* Revision 1.3  2005/11/05 21:11:32  dan
!* working on optimizinf db_lines This version works so far..
!*
!* Revision 1.2  2005/10/29 22:52:34  dan
!* *** empty log message ***
!*
!* Revision 1.1  2005/10/26 16:54:35  dan
!* New head for wavelet code with both tree and lines dbs
!*
!* Revision 1.38  2005/07/08 02:05:35  dan
!* -- inputs,
!*    I now read inputs from read_input() in io.f90 and then from this read call user_read_input() in case file.
!*    The input file name is now opened exactly as it is given on the command line (no _wlt.inp added )
!*    I deleted the unused routine user_read_geometry()
!*
!* -- added global scaleCoeff that is set in user_setup_pde (or by default it is setup as scaleCoeff = 1.0 in main)
!*    so scl = scaleCoeff * scl
!*    If scaleCoeff < 1 then more points are added in adapting for a particular variable
!*
!* -- fixed logical error that caused scales to not be called for the first initial adaptation step
!* --   needed to call weights  before scales on restart
!* -- I made a subroutine set_weights in util_3d.f90 to call weights and print diagnostics.
!* -- added code in read_solution to resart with n_var > n_var in the restart file (WITH A WARNING MESSAGE)
!*     This is usefull int he case of adding an additonal variable
!*
!* Revision 1.37  2005/06/15 22:33:59  dan
!* --Added post_process/convert_output  and manual and results (empty) directories
!*
!* Revision 1.36  2005/06/13 16:10:03  dan
!* -- FIxed bugs in passing arrays that showed up with two extra scalar equations being used.
!*
!* Revision 1.35  2005/06/06 16:49:54  dan
!* -- merging in Giuliano's local dynamic model case.
!*
!* Revision 1.34  2005/06/02 20:24:49  dan
!* -- in main,  changed it to calculate grid and test mask if sgsmodel >= 1
!*    was >1 (this is safer because const Cs needs filter in some cases..)
!*
!*      !
!*      ! Setup up any model filter masks needed
!*      !
!*      IF(  sgsmodel >= 1 .OR. ExplicitFilter .OR. ExplicitFilterNL ) THEN
!*
!* -- moved sgs_model routines into the case file. The routine  user_sgs_force()
!*    is called at the beginning of the time step from time_adv_cn().
!*
!* -- moved usitlity routines
!*
!* -- main, for restart, initial inverse transform now done in adapt_grid.
!*    Also u_old wasn't allocated correctly for restart in wrk version.
!*    I fixed this.
!*    BUT there is still a problem with restart for the case_isoturb..?
!*
!* -- wavelet_3d_wrk.f90
!*    changed adapt_grid() for correct restart. Now all of routine is
!*    used in restart.
!*
!* -- moved sij() to vector_util.f90
!*
!* -- moved wlt_filt_wmask(), make_mdl_filts(),mdl_filt() to util_3d.f90
!*
!* -- added global logical  first_loop_after_restart which is set true for the
!*    first loop after restart. I thought this might be needed for solver on
!*    restart. But not sure yet.
!*
!* -- added routine reverse_endian.f used in reversing byte ordering.
!*    This is currently not used yet.
!*
!* Revision 1.33  2005/05/25 15:42:28  dan
!* -- wlt_3d_main.f90
!*    In initial adaptation loop now j_mn_init is used for the first
!*    adaptation. THen for subsequent adapations to get the iniatial grid
!*    j_mn is used.
!*   changed print statement of test - filt grid to filt grid - test grid
!*
!* -- sgs_models.f90
!*     changed print statement of test - filt grid to filt grid - test grid
!*
!* -- updated makefile.globals to correctly compile isoturb statistics program
!*
!*  turb_stats.f90 fixed line that was too long for absoft compiler
!*
!* Revision 1.32  2005/05/24 20:35:27  dan
!* -- rewrote special versionof get_active_line (called get_active_line_flags() )
!*   that is called from db_reconstruct_check.
!*
!* Revision 1.31  2005/05/20 15:21:48  dan
!* -partially implemented  little-big endian swapping in read_init.f90
!*
!* -fixed bug in wavelet_3d_lines.f90 and db_lines_V2_frontend.f90
!* new array lines_coords was not deallocated in some routines.
!*
!* -default_util.f90 Check exeact solution now prints relative error
!*  (This is not good when exact soln is near zero (say 1e-15) and soln is
!*   1e-8. THe relative error is then huge. Need to fix this...
!*
!* -update_u_from_db changed args  INTENT(INOUT) :: nwlt , ie
!* to  INTENT(IN) :: nwlt , ie
!*
!* -db_lines_V2_backend.f90  wrote new delete_some_backend()
!*   nullified all pointers in type declarations
!*
!* Revision 1.30  2005/05/10 16:28:26  dan
!* db_reconstruction check. Added if to cut down on points being looked at multiple times
!*
!* Revision 1.29  2005/04/26 18:09:33  dan
!* fixed new adjacent code for db_lines. Now cons and non-cons work!
!*
!* Revision 1.28  2005/04/22 21:24:13  dan
!* fixed restart for dblines, must test for wrk and dblines_pseudoDB
!*
!* Revision 1.27  2005/04/19 22:23:48  dan
!* -added input variable t_adapt used in time integration cn method.
!*  if t > t_adapt then adaptive time step is used...
!*
!* Revision 1.26  2005/04/18 18:37:41  dan
!* - changed all calls to get_active_lines_indx(), internally I did <= j+1 so I changed
!* it to <= j. THen I changed calls that needed changing to get_active_lines_indx(). Now it is
!* consistent and it doesn't get extra unused lines anymore.
!*
!* - db_update_grid moved from wavelet_3d_lines.f90 to db_lines.f90 and db_linesV2_frontend.f90
!*   It is now DB specific...
!*
!* Revision 1.25  2005/04/10 13:08:36  dan
!* - wavelet_3d_wrk.f90, indices()
!*
!*    !DG I BELEIVE THIS IS A BUG 04/08/2005	   IF( dim ==3) ixyz(dim) = 0
!*    ! I beleive this should be:
!*        IF( jd == 0 ) ixyz(dim) = 0  ! THIS DOES NEED TO BE CLEANED UP!!
!*
!* - wavelet_3d_lines.f90
!*    moved back to old adjacent_wlt()
!*    Old routine works for non-cons. New routine still not working.
!*    SHould match for adj_type 011, needs more testing.
!*
!* Revision 1.24  2005/03/30 22:14:39  dan
!* -Updated how error from exact solution is printed in main()
!* -MOdified wavelety_3d_wrk.f90 to compile and run with new versions of
!* deriviatives. The code compiles and adapts but the time integration has a
!* bug in the working array version
!*
!* -wavelet_3d_lines.f90
!*   -added a list for deleted points to get/put_active lines
!*   -changed to zero out line_u and line_flags at top of routines instead
!*    of in lower level get_active_line
!*   - in process of modifiying adjacent zone code to work with conservative
!*     adjacent zone
!*
!* - fixed type on makefile (gmake was added twice on the line in two places..)
!*
!* - made prettier printing in check_exect_soln() in default_util.f90
!*
!* - db_lines.f90
!*    -added a list for deleted points to get/put_active lines
!*
!* - case_vortex_timeint_cn.f90 updated to work correctly with tine_int_cn
!*   time integration
!*
!* - case_isoturb_timeint_cn.f90 added code to do derivatives differently
!*   for TYPE_WRK vs TYPE_LINES data bases
!*
!* - added source files db_lines_V2_frontend.f90 and
!*    db_lines_V2_backend.f90 This will be the new real lines db
!*    The backend module is written by Alexei  Vezolainen
!*
!* Revision 1.23  2005/03/15 22:11:39  dan
!* fix c_wlt_trns() in wavelet_3d_lines.f90 (It was nto putting data in db first
!*
!* Revision 1.22  2005/03/10 17:06:45  dan
!* Zero out all variables in u that are not true in n_var_adapt(:,0) or n_var_interpolate(:,0)  before
!* main integration loop.
!* This way we only do initial adaption correctlyon n_var_adapt(:,0) and n_var_interpolate(:,0)
!* variables.
!*
!* Revision 1.21  2005/03/08 22:49:18  dan
!* modifications so only n_var_interpolate and n_var_adapt and n_var_saved variables are fwn transformed
!* in main loop and then in adapt_grid only
!* n_var_interpolate variables are inverse transformed.
!* Updated c_wlt_trns_mask so it calles update_db_from_u_mask().
!*
!* Revision 1.20  2005/03/08 15:57:47  dan
!* *** empty log message ***
!*
!* Revision 1.19  2005/02/25 17:40:45  dan
!* -- Changes merged from Oleg, 2/24/2005
!*
!*  - case_vortex_timeint_cn.f90 updated to better variable names, ne-> nelocal ...
!*
!*
!* - wlt_3d_main.f90
!*    made calculation on area general for any dim
!*
!* Revision 1.18  2005/02/14 18:16:40  dan
!* Added inpuit flag Zero_Mean
!*  if true a zero mean is imposed for first three variables (currently velocity).
!* This is only applied to time_int_cn method for now.
!*
!* Fixed error in interpolate that didn't zero out db for levels j_in to j_out if
!* j_in < j_out . This only effects db_lines version
!*
!* Added diff_aux2_db to do derivative in case j==j_in from c_diff_fast (db_lines version)
!*
!* Revision 1.17  2005/02/02 16:18:16  dan
!* working on new wavelet_lines weights() routine
!* I had to rename nwtl to nwlt_in in many routines becasue it confliced with
!* global nwlt. This needs to be changed to just use the global version (from shar_vars)
!*
!* Revision 1.16  2005/01/25 19:56:10  dan
!* additional variables calculated in user_additional_vars() in real space!
!* They are then transformed at the top of the main time integration  loop if needed.
!*
!* Revision 1.15  2005/01/25 18:58:44  dan
!*  fixed small typo in c_wlt_inter.f90
!*  updated m files to be unix/windows independent
!*
!*  fix error that caused additional variables not to be calculated
!*   and transformed into wlt space correctly when they are saved (for
!*   example vorticity )
!*
!* Revision 1.14  2005/01/13 21:22:14  dan
!* putting in  new crank nicholson time integration routine.
!*  -used new version of krlov module from Nicholas
!*  -went to new modules and did away with INTERFACE blocks
!*  -Laplace and Laplace_diag are now in case file (is this correct??)
!*
!*  Added scale method with correct L2 norm based on dA
!*  IF( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
!* 			   scl(ie)= SQRT ( SUM( (u(1:nwlt,ie_index)**2)*dA )/ sumdA  )
!*
!*
!*  Added logging of error with exeact solution in file: "run_name".err.exact.soln
!*
!* Revision 1.13  2004/12/10 18:02:19  dan
!* vortex array test case works for db lines and wkr arrays now!!
!*
!* Revision 1.12  2004/12/10 01:26:43  dan
!* working on lines db routines
!*
!* Revision 1.11  2004/11/29 23:50:40  dan
!* added alexei's input file reading routine. It currently does not
!* de-allocate its memory though!!
!*
!* I also commented otu the last ifn's in the code.
!* I added the global variable time_integration_method
!* that is read in to set which time integration method is used.. DG.
!*
!* Revision 1.10  2004/11/19 00:50:34  dan
!* moving routines
!* made rhs and Drhs as arguments (pass the function pointer)
!*  to krylov time step.
!*
!* Revision 1.9  2004/11/18 22:41:30  dan
!* moving routines
!* created default_mod for routines that have a user version
!*
!* Revision 1.8  2004/11/18 17:35:21  dan
!* -made u_ex only allocated if n_var_exeact > 0
!*
!* moving routines into user cases
!*
!* Revision 1.7  2004/11/17 11:14:10  dan
!* Combined adapt_grid
!* and post_adapt_grid
!*
!* Revision 1.6  2004/11/17 01:14:19  dan
!* update_timesteps_maps changed to one call to
!* map_veloc_timesteps that only updated n_var_index
!*
!* Added routines
!* user_additional_vars() user_scalar_vars()
!* ALso now the vorticity is calculated (on a case specific basis)
!* in user_additional_vars()
!*
!* Revision 1.5  2004/11/16 06:48:55  dan
!* Updated mapping arrays.
!* Added n_var_interpolate for variables that are interpolated to new grid.
!*
!* Revision 1.4  2004/11/16 01:03:57  dan
!* Moving around calls to clean up main.
!*
!* Revision 1.3  2004/11/13 21:02:17  dan
!* Combined calls to map_veloc_timesteps into new routine update_timesteps_maps()
!* in module time_int_meth2_mod
!*
!* Combined init_DB1 and init_DB2 into one routine init_DB
!* Renamed internal routine module db_mod init_db() -> init_lines_db()
!*
!* Revision 1.1  2004/11/11 16:51:35  dan
!* Version 2.
!* This version is the starting point for merging Dan's changes with those of Oleg.
!* This verison will do multiple data structures
!* Dan G.
!*
