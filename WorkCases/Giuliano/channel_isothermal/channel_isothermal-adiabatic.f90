!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$

MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
  USE wlt_trns_mod
  USE wlt_trns_vars
  USE wlt_trns_util_mod
  USE io_3d_vars
  USE util_mod
  USE util_vars
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE vector_util_mod
  USE field
  USE input_file_reader
  USE parallel
  USE hyperbolic_solver
  USE equations_compressible
  USE compressible_mean_vars

  !
  ! case specific variables
  !
  REAL (pr), PROTECTED :: Re, Pra, Sc, Fr, Ma

  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Lxyz
  INTEGER :: n_var_pressure  ! start of pressure in u array
  INTEGER, PRIVATE :: n_var_wallS = 0
  INTEGER :: nmsk,n_util
  LOGICAL ::  saveUtil
  LOGICAL ::  saveWallS 
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: modczn

  REAL (pr) :: grav_coeff, grav_coeff_min, grav_coeff_max
  LOGICAL :: dynamic_gravity

  INTEGER, PARAMETER :: n_hist = 20 
  REAL (pr), DIMENSION(n_hist) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target                                   !spatio-temporal averaged values
  REAL (pr) :: n_hist_float = FLOAT(n_hist)

  INTEGER :: correct_thermo = -1
  LOGICAL :: correct_bulk

  LOGICAL :: use_os_ic 
  LOGICAL :: use_smooth_noise_ic

  REAL (pr) :: mesh_cluster_param 
  REAL (pr) :: van_driest_damping 

  INTEGER :: h_phys_opt ! options flag for h_phys calculation

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field

  LOGICAL :: add_extract_planes = .FALSE.

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    USE sgs_compressible 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l

 
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Compressible Channel Flow '
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variables 
    CALL compressible_setup_pde
    CALL compressible_setup_mean
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_setup_pde

    IF (imask_obstacle) THEN
        CALL register_var( 'Mask',       integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF ( saveUtil) THEN 
        CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
    END IF

    IF ( saveWallS ) THEN 
        CALL register_var( 'S_12',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
    END IF

    CALL setup_mapping() 
    scaleCoeff = 1.0_pr

    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_finalize_setup_pde


    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
      n_var_mom_hyper(1:dim) = n_mom(1:dim)
      n_var_den_hyper = n_den
    END IF

    nmsk = get_index('Mask') 
    n_util = get_index('Utility') 
    n_var_wallS = get_index('S_12') 
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(n_den) = .TRUE.
       n_var_hyper(n_mom(1:dim)) = .TRUE.
       n_var_hyper(n_eng) = .TRUE.
       IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(n_den) = .TRUE.
!       n_var_hyper_active(n_eng) = .TRUE.
       n_var_hyper_active = .TRUE.
       IF( sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) n_var_hyper_active(n_var_k) = .FALSE.  ! Do not smooth the ksgs field 

    END IF


    IF (par_rank.EQ.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 

       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF



  END SUBROUTINE  user_setup_pde


  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u          - array to fill in the exact solution
  ! nlocal       - number of active wavelets   
  ! ne_local        - total number of equations
  ! t          - time of current time step 
  ! l_n_var_exact_soln_index - index into the elements of u for which we need to 
  !                            find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    USE variable_mapping
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE variable_mapping
    USE penalization
    USE parallel 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, k
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr), DIMENSION(nlocal) :: h_phys_max
    REAL (pr) :: delta_min, dy_min, dy_max

    REAL (pr) :: u_max, u_min, v_max, v_min, w_max, w_min
    REAL (pr), DIMENSION(nlocal,1) :: forcing
    REAL (pr), DIMENSION(nlocal) :: p
    REAL (pr), DIMENSION(nlocal) :: x_rndm
    REAL (pr), DIMENSION(nlocal) :: rand_array
    REAL (pr), DIMENSION(nlocal,2) :: loc_support, Dloc_support

    REAL (pr) :: r_max, v_mean
    REAL (pr) :: fourier_coeff1, fourier_coeff2,fourier_coeff3,L_x, L_y, L_z, x_mid, y_mid, z_mid
    REAL (pr) :: a_rndm, b_rndm, c_rndm
    REAL (pr) :: y_pos, width
    REAL (pr), DIMENSION(nlocal) :: u_r
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    INTEGER :: n_cycles
    REAL (pr) :: phase_loc
    REAL (pr), DIMENSION(18) :: fourier_coeffs 
    REAL (pr), DIMENSION(nlocal) :: signal, d_signal
    !REAL (pr), DIMENSION(2049) :: eigenfcn_real, eigenfcn_imag 
    !REAL (pr), DIMENSION(nlocal) :: u_pert
    !INTEGER, DIMENSION(nlocal) :: iy_loc 
    !REAL (pr), DIMENSION(1,nlocal,dim) :: du, d2u 

    REAL (pr) :: volume_total 
       volume_total = SUM(dA)
       CALL parallel_global_sum(REAL    = volume_total               )   
       IF(par_rank .EQ. 0) PRINT *, 'INITIAL CONDITIONS VOLUME: ', volume_total


    x_phys(:,:) = user_mapping( x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

  CALL determine_delta_min(nlocal, delta_min)
  IF (par_rank == 0) print *, 'delta_min=', REAL(delta_min)

  ! Determine minimum/maximum phys mesh spacing in the wall-normal direction
  CALL determine_dy_minmax(nlocal, dy_min, dy_max)
  IF (par_rank == 0) print *, 'dy_min=', REAL(dy_min), 'dy_max=', REAL(dy_max)

  ! Determine maximum phys mesh spacing for each grid cell
  !CALL determine_h_phys_max(nlocal, h_phys_max)

  IF ( IC_restart_mode > 0 ) THEN !in the case of restart ( IC_restart_mode = 1 when do_Sequential_run = T )
     !do nothing

    IF ( correct_thermo .EQ. 1 .OR. correct_thermo .EQ. 2 ) THEN

      ! Store current pressure and velocity field
      p(:) = calc_pressure( u, nlocal, ne_local ) 
      DO idim = 1,dim
        u(:,n_mom(idim)) = u(:,n_mom(idim))/u(:,n_den)
      END DO  

      IF ( correct_thermo .EQ. 1) THEN ! For Ma = 1.5 case
        IF( ABS( Ma - 1.5_pr ) .GT. 1.0e-6_pr ) CALL error(' Thermo correction does not match mach number' )
        u(:,n_den) = 4.8_pr * x_phys(:,2)* x_phys(:,2) - 7.2_pr * ABS(x_phys(:,2)) + 3.4_pr
        WHERE( ABS(x_phys(:,2)) .LT. 0.75_pr )
          u(:,n_den) = 0.7_pr 
        END WHERE
      ELSE IF ( correct_thermo .EQ. 2 ) THEN ! For Ma = 3.0 case
        IF( ABS( Ma - 3.0_pr ) .GT. 1.0e-6_pr ) CALL error(' Thermo correction does not match mach number' )
        u(:,n_den) = 6.88888_pr * x_phys(:,2)* x_phys(:,2) - 9.6444444_pr * ABS(x_phys(:,2)) + 3.755555_pr
        WHERE( ABS(x_phys(:,2)) .LT. 0.7_pr )
          u(:,n_den) = 0.38_pr 
        END WHERE
      END IF

      CALL renormalize_density( u, nlocal, ne_local )

      DO idim = 1,dim
        u(:,n_mom(idim)) =  u(:,n_den) * u(:,n_mom(idim))
      END DO  
    
      p(:) = p(:)/(R_in(Nspec))/u(:,n_den) ! Calculate temperature ERIC: single species
      u(:,n_eng)              = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * p(:) 

    END IF  ! correct_thermo

    ! re-normalizing density and streamwwise velocity (in this order)
    IF ( correct_bulk ) THEN
      CALL renormalize_density( u, nlocal, ne_local )
      CALL renormalize_x_velocity( u, nlocal, ne_local )
    END IF  ! correct_bulk

     !!! restart with smooth noise 
     !IF ( use_smooth_noise_ic ) THEN
     !IF ( par_rank .EQ. 0 ) THEN 
     !   PRINT*, ' ***** restart with smooth noise initial condition *****'
     !END IF
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     !!!CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 233, DEFINE_Y = 0.20_pr )
     !!!CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 3389, DEFINE_Y = -0.20_pr )
     !IF( dim .EQ. 3 ) THEN
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 423, DEFINE_Z = 1.0_pr )
     !  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 42673, DEFINE_Z = -1.0_pr )
     !!!  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 3987983, DEFINE_Y = 0.20_pr )
     !!!  CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 9234, DEFINE_Y = -0.20_pr )
     !END IF
     !END IF

  ELSE IF (IC_restart_mode .EQ. 0) THEN
     !Set Density
     u(:,n_den)              = 1.0_pr

     !Set Background Momentum
     DO i=1,dim
        u(:,n_mom(i)) = 0.0_pr
     END DO


          !parameters
        u(:,n_mom(1)) = 1.5_pr*(1.0_pr-x_phys(:,2)**2) !background flow

     IF ( use_os_ic ) THEN
        !******** Orr - Sommerfeld Solution from fourier modes *************

        !DO k = 1,2049
        !   READ(20,'(E12.5)') eigenfcn_real(k) 
        !END DO
        !DO k = 1,2049
        !   READ(20,'(E12.5)') eigenfcn_imag(k) 
        !END DO


        ! eigenfunction indice, valid on all j_level <= j_mx (where ny = 2049 at j_mx), ERIC: needs to be reconciled as a more general expression, rather than point-by-point lookup
        !iy_loc = INT((x(:,2)-xyzlimits(1,2))/(xyzlimits(2,2)-xyzlimits(1,2))*2048.0_pr) + 1  


        !u_pert(:) = eigenfcn_real(iy_loc)*COS(-x(:,1)) - eigenfcn_imag(iy_loc)*SIN(-x(:,1))
        !CALL c_diff_fast(u_pert(:), du(:,:,:), d2u(:,:,:), j_lev, nlocal, 1, 10, 1, 1, 1)
        !u(:,n_mom(1)) = u(:,n_mom(1)) + 0.085_pr*du(1,:,2)    ! %8.5 turbulence level
        !u(:,n_mom(2)) = 0.085_pr*eigenfcn_real(iy_loc)*SIN(-x(:,1)) + 0.085_pr*eigenfcn_imag(iy_loc)*COS(-x(:,1))
        n_cycles = 0
        IF ( par_rank .EQ. 0 ) THEN 
           PRINT*, ' ***** Orr-Sommerfeld solution from Fourier modes at Re=3000 *****'
           OPEN (20, FILE='SPECTRA_OS_eigenfunction_R3000.dat', STATUS='OLD', FORM='FORMATTED', ACTION='READ', POSITION='REWIND')
!           PRINT*, ' ***** Orr-Sommerfeld solution from Fourier modes at Re=4500 *****'
!           OPEN (20, FILE='SPECTRA_OS_eigenfunction_R4500.dat', STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
           READ(20,'(I20)') n_cycles
        END IF
        CALL parallel_global_sum( INTEGER = n_cycles )
        !PRINT *, 'cycles', n_cycles
        d_signal(:) = 0.0_pr
        ! Real Part
        DO i = 0,n_cycles - 1
                fourier_coeffs(:) = 0.0_pr
                IF ( par_rank .EQ. 0 ) READ(20,'(18(E20.12))') fourier_coeffs(:)
                CALL parallel_vector_sum( REAL = fourier_coeffs(1:18), LENGTH = 18 )
                phase_loc = fourier_coeffs(18);
                signal(:) = 0.0_pr
                signal = signal + fourier_coeffs(1);
                !PRINT *, 'a_0', fourier_coeffs(1);
                DO j = 1,8
                        signal   = signal   + fourier_coeffs( 2 * j     )                 * COS( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal - fourier_coeffs( 2 * j     ) * j * phase_loc * SIN( j * phase_loc * x_phys(:,2)) * COS(- x_phys(:,1));
                        signal   = signal   + fourier_coeffs( 2 * j + 1 )                 * SIN( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal + fourier_coeffs( 2 * j + 1 ) * j * phase_loc * COS( j * phase_loc * x_phys(:,2)) * COS(- x_phys(:,1));
                END DO
                u(:,n_mom(2)) = u(:,n_mom(2)) + 0.02_pr*signal(:)*SIN(- x_phys(:,1)) 
        END DO
        ! Imaginary Part
        DO i = 0,n_cycles - 1
                fourier_coeffs(:) = 0.0_pr
                IF ( par_rank .EQ. 0 ) READ(20,'(18(E20.12))') fourier_coeffs(:)
                CALL parallel_vector_sum( REAL = fourier_coeffs(1:18), LENGTH = 18 )
                phase_loc = fourier_coeffs(18);
                signal(:) = 0.0_pr
                signal = signal + fourier_coeffs(1);
                !PRINT *, 'a_0', fourier_coeffs(1);
                DO j = 1,8
                        signal   = signal   + fourier_coeffs( 2 * j     )                 * COS( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal - fourier_coeffs( 2 * j     ) * j * phase_loc * SIN( j * phase_loc * x_phys(:,2)) * ( -1.0_pr )*SIN(- x_phys(:,1));
                        signal   = signal   + fourier_coeffs( 2 * j + 1 )                 * SIN( j * phase_loc * x_phys(:,2));
                        d_signal = d_signal + fourier_coeffs( 2 * j + 1 ) * j * phase_loc * COS( j * phase_loc * x_phys(:,2)) * ( -1.0_pr )*SIN(- x_phys(:,1));
                END DO
                u(:,n_mom(2)) = u(:,n_mom(2)) + 0.02_pr*signal(:)*COS(- x_phys(:,1))
        END DO
        u(:,n_mom(1)) = u(:,n_mom(1)) + 0.02_pr * d_signal(:)    ! %8.5 turbulence level
        IF( par_rank .EQ. 0 )CLOSE(20)
        !******** Orr - Sommerfeld Solution *************

     END IF

     IF ( use_smooth_noise_ic ) THEN
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 50, 0.010_pr, 23423, DEFINE_Y = 0.20_pr ) ! - Xuan
     CALL add_smooth_noise( u(:,n_mom(1)), nlocal, 50, 0.010_pr, 234463, DEFINE_Y = -0.20_pr ) !- Xuan
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 233, DEFINE_Y = 0.20_pr )
     CALL add_smooth_noise( u(:,n_mom(2)), nlocal, 50, 0.010_pr, 3389, DEFINE_Y = -0.20_pr )
     IF( dim .EQ. 3 ) THEN
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 3987983, DEFINE_Y = 0.20_pr )
        CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 50, 0.010_pr, 9234, DEFINE_Y = -0.20_pr )
     !   CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 423, DEFINE_Z = 1.0_pr )
     !   CALL add_smooth_noise( u(:,n_mom(3)), nlocal, 100, 0.02_pr, 42673, DEFINE_Z = -1.0_pr )
     END IF
     END IF

     !Set Energy for constant temperature (T = 1)
     u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + u(:,n_den)*cv_in(Nspec) * F_compress * 1.0_pr 
     !Set species
     IF (Nspec>1) u(:,n_spc(1)) = 0.0_pr

     DO i = 1,dim + 2
        tmp1 = MINVAL(u(:,i))
        tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF(par_rank .EQ. 0) PRINT *, 'Initialize var', i, tmp1,tmp2
     END DO
             
     !introduce boundary conditions so that the code will adapt on IC's if
     !necessary
     DO ie = 1, ne_local
        !--Go through all Boundary points that are specified
        i_p_face(0) = 1
        DO i=1,dim
           i_p_face(i) = i_p_face(i-1)*3
        END DO
        DO face_type = 0, 3**dim - 1
           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
           IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
              CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
              IF(nloc > 0 ) THEN 
                 IF( face(2) == -1 ) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      u(iloc(1:nloc),ie) = 0.0_pr  !no-slip
                   ELSE IF(ie == n_eng) THEN
                      IF ( .NOT. adiabaticBtm ) & 
                      u(iloc(1:nloc),ie) = u(iloc(1:nloc),n_den)*cv_in(Nspec)*F_compress * 1.0_pr !constant temperature
                   END IF
                 ELSE IF( face(2) == 1 ) THEN  ! upper wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      u(iloc(1:nloc),ie) = 0.0_pr  !no-slip
                   ELSE IF(ie == n_eng) THEN
                      u(iloc(1:nloc),ie) = u(iloc(1:nloc),n_den)*cv_in(Nspec)*F_compress * 1.0_pr !constant temperature
                   END IF
                 END IF
              END IF
           END IF
        END DO
     END DO

     nwlt_max = nwlt
     CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
     IF(par_rank .EQ. 0 ) PRINT *, 'nwlt_max:', nwlt_max, 'adiabaticBtm =', adiabaticBtm


  END IF

  nwlt_total = nwlt
  CALL parallel_global_sum(INTEGER=nwlt_total) 
  IF (par_rank .EQ. 0) THEN
        PRINT *, '********************************************'
        PRINT *, '* j_lev = ',j_lev,        '  *' 
        PRINT *, '* nwlt  = ', nwlt_total,  '  *' 
        PRINT *, '********************************************'
  END IF

 
END SUBROUTINE user_initial_conditions

  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal      - number of active points
  ! ne_local       - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! xO
  ! y0
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u_loc, nlocal, ne_local, jlev, meth)
    USE sgs_compressible 
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u_loc

    INTEGER :: ie, i, shift, denshift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du_comp

    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   
!    INTEGER :: lowvar, highvar
 
    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)

    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: URANS-LES_compressible not set up for multiple species'
       STOP
    END IF 

    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF


    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
!!$    CALL c_diff_fast (u_loc, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    IF (adiabaticBtm) CALL c_diff_fast (u_loc, du_comp, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local, FORCE_RECTILINEAR=.TRUE.)
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)


    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(2) == -1 ) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u_loc(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                     IF ( .NOT. adiabaticBtm ) THEN 
                        Lu(shift+iloc(1:nloc)) = u_loc(shift+iloc(1:nloc)) - u_loc(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     !Dirichlet conditions - Isothermal, no slip
                     ELSE
                        Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)   !Neumann condition
                     END IF
                   ELSE IF(ie == n_den) THEN
                     IF (adiabaticBtm) Lu(shift+iloc(1:nloc)) = du_comp(ie,iloc(1:nloc),2)   !Neumann condition
                   ELSE IF(ie .EQ. n_var_k .AND. sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
                      Lu(shift+iloc(1:nloc)) = u_loc(shift+iloc(1:nloc)) 
                   END IF
                ELSE IF( face(2) == 1  ) THEN  ! upper wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u_loc(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu(shift+iloc(1:nloc)) = u_loc(shift+iloc(1:nloc)) - u_loc(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   ELSE IF(ie .EQ. n_var_k .AND. sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
                      Lu(shift+iloc(1:nloc)) = u_loc(shift+iloc(1:nloc)) 
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    USE sgs_compressible 
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, shift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,dim) :: du_prev, d2u, du_comp

    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
!    INTEGER :: lowvar, highvar


    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF

    !if Neuman BC are used, need to call 
    IF (adiabaticBtm) CALL c_diff_diag ( du_comp, d2u, jlev, nlocal, meth, meth, 10, FORCE_RECTILINEAR=.TRUE.)
    !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)
    !CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

    !denshift = nlocal*(n_den-1)
    !velshift  = nlocal*(n_mom(1:dim)-1)
    !eshift    = nlocal*(n_eng-1)

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(2) == -1  ) THEN  ! lower wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                     IF ( .NOT. adiabaticBtm ) THEN
                       Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet condition
                     ELSE
                       Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)   !Neumann condition
                     END IF
                   ELSE IF(ie == n_den) THEN
                     IF ( adiabaticBtm ) Lu_diag(shift+iloc(1:nloc)) = du_comp(iloc(1:nloc),2)   !Neumann condition
                   ELSE IF(ie .EQ. n_var_k .AND. sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                ELSE IF( face(2) == 1 ) THEN  ! upper wall
                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie .EQ. n_var_k .AND. sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !varibale thresholding for evolution eps
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC_diag (Lu_diag, du_diag, nlocal, ne_local, jlev, meth) 

  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    USE sgs_compressible 
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, shift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  
!    REAL (pr) :: p_bc
!    INTEGER :: lowvar, highvar

!    p_bc = 1.0_pr  !pressure defined for outflow boundary conditions

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 

                 IF( face(2) == -1  ) THEN  ! lower wall
                   IF(ie == n_mom(1)) THEN
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      IF ( .NOT. adiabaticBtm ) THEN
                        rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                      ELSE
                        rhs(shift+iloc(1:nloc)) = 0.0_pr
                      END IF 
                   ELSE IF(ie == n_den) THEN
                      IF ( adiabaticBtm ) rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF(ie .EQ. n_var_k .AND. sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   END IF
                 ELSE IF( face(2) == 1  ) THEN  ! upper wall
                   IF(ie == n_mom(1)) THEN
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   ELSE IF(ie .EQ. n_var_k .AND. sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   END IF
                 END IF

             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs

  FUNCTION user_chi (nlocal, t_local)
    USE parallel
    USE threedobject
    IMPLICIT NONE
    INTEGER,          INTENT (IN) :: nlocal
    REAL (pr),        INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    REAL (pr), DIMENSION (nlocal) :: dist_loc
    REAL(pr), DIMENSION(nlocal,1) :: forcing
    REAL(pr) :: smooth_coeff

    user_chi = 0.0_pr

  END FUNCTION user_chi

  FUNCTION user_mapping (  xlocal, nlocal, t_local )
    USE curvilinear
    USE curvilinear_mesh
    USE error_handling 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping

    user_mapping(:,1:dim) = xlocal(:,1:dim)

    ! channel boundary layer stretching 
    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN 
       user_mapping(:,:) = channel_tanh( xlocal, nlocal, mesh_cluster_param, 2 )
    END IF

!    IF( transform_dir(1) .NE. 0 &
!        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
!       CALL error( 'Incorrect transform directions for channel flow.  Check transform_dir()' )
!    END IF

  END FUNCTION user_mapping
  
  FUNCTION user_rhs (u_integrated,scalar)
    USE sgs_compressible 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    !REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    INTEGER, PARAMETER :: meth=1

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_rhs ( user_rhs, u_integrated, meth) 


    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
    USE sgs_compressible 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs
    !REAL (pr), DIMENSION (2*ne,ng,dim) :: du
    !REAL (pr), DIMENSION (ne,ng,dim)   :: d2u

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_Drhs ( user_Drhs, u_p, u_prev, meth ) 


    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic(u_p,ng,user_Drhs)
    END IF

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    USE sgs_compressible 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    !REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy
    !REAL (pr), DIMENSION (ng,dim)    :: du_diag, d2u_diag 
    INTEGER :: ie, shift
    !REAL (pr), DIMENSION(ng) :: hyper_mask

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )
    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_Drhs_diag(user_Drhs_diag,u_prev,meth )

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF

  END FUNCTION user_Drhs_diag


  ! taken from TransonicBump.f90
  SUBROUTINE user_project (ulocal, p, nlocal, meth)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: ulocal
    REAL (pr), DIMENSION (nlocal) :: temp
    REAL (pr), DIMENSION (1:3, nlocal, dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
!    REAL (pr), DIMENSION (nlocal,dim) :: normal_vec
!    REAL (pr), DIMENSION (dim, nlocal, dim) :: dux, dun
!    REAL (pr), DIMENSION (dim, nlocal, dim) :: dux_dummy, dun_dummy

    INTEGER :: i, j
    INTEGER :: face_type
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: wlt_type, k, j_df, imin, i_bnd, idim

    LOGICAL, SAVE :: header_flag_btm = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm
    INTEGER, SAVE :: n_coords_btm = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    IF (adiabaticBtm) THEN
       temp = calc_temperature(ulocal, nwlt, n_integrated)
       CALL print_extrema(temp,nwlt,'calc_temperature function check in  user_project')

       !Calculate temperature gradient
       CALL c_diff_fast (temp(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
       CALL c_diff_diag (du_diag, d2u_diag, j_lev, nlocal, meth, meth, 10)

!       !NOTE: this jobcobian matrix dux = dx_i/dxi_i is incorrect for H-type periodic boundary condition
!       CALL c_diff_fast (u(1:nlocal, n_map(1:dim)), dux(1:dim,1:nlocal,1:dim), dux_dummy, j_lev, nlocal, meth, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
!       DO idim = 1, dim
!         IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
!           dux(1:dim,:,idim) = 0.0_pr
!           dux(idim,:,1:dim) = 0.0_pr
!           dux(idim,:,idim)  = 1.0_pr
!         END IF
!       END DO
    END IF !adiabaticBtm

    IF (dim .GE. 2) THEN
     !Imposing adiabatic boundary condition at the bottom wall
     IF (adiabaticBtm) THEN

        !IF (header_flag_btm) THEN
        !  CALL bnd_coords_input(R1, R2, n_coords_btm, bnd_coords_btm, 'bnd_coords_btm')
        !  header_flag_btm = .FALSE.
        !END IF

        DO j = 1, j_lev
           i_p_face(0) = 1
           DO i=1,dim
              i_p_face(i) = i_p_face(i-1)*3
           END DO
           DO face_type = 0, 3**dim - 1
              face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
              IF( face(2) == -1 ) THEN                !adiabatic bottom wall
                 DO wlt_type = MIN(j-1,1),2**dim-1
                    DO j_df = j, j_lev
                       DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                            normal_dir = 0.0_pr
                            tang_dir = 0.0_pr
!                            !imin = MINLOC(ABS(u(i_bnd,n_map(1)) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
!                            !normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0)
!                            tang_dir(1) = dux(1,i_bnd,1)/sqrt(dux(1,i_bnd,1)**2+dux(2,i_bnd,1)**2) !normalized dx/dxi
!                            tang_dir(2) = dux(2,i_bnd,1)/sqrt(dux(1,i_bnd,1)**2+dux(2,i_bnd,1)**2) !normalized dy/dxi

                            tang_dir(1) = 1.0_pr     !plane channel bottom wall

                            normal_dir(1) = - tang_dir(2)
                            normal_dir(2) =   tang_dir(1)

                            !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=0. It assumes that diagonal term is correct and there is no coupling
                            temp(i_bnd) = temp(i_bnd) - (normal_dir(1)*du(1,i_bnd,1) + normal_dir(2)*du(1,i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))
                            ulocal(i_bnd,n_eng) = temp(i_bnd) * cv_in(Nspec) * F_compress * ulocal(i_bnd,n_den) !Calculate wall total energy with no-slip BC

                       END DO
                    END DO
                 END DO
              END IF
           END DO
        END DO
        CALL print_extrema(temp,nwlt,'calc_temperature function check out user_project')

     END IF !adiabaticBtm

    ELSE
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

    !no projection for compressible flow
  END SUBROUTINE user_project


  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u, j_mn_local, startup_flag)
    USE parallel
    USE penalization
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn_local 
    INTEGER , INTENT (IN) :: startup_flag
    REAL (pr), DIMENSION(nwlt,1:dim) :: x_phys 

    INTEGER :: i
    INTEGER, DIMENSION (:), ALLOCATABLE :: plane_ids 
    CHARACTER (LEN=u_variable_name_len), DIMENSION(:), ALLOCATABLE  :: var_names 

    IF ( (startup_flag .EQ. 1) .AND. add_extract_planes ) THEN
      x_phys(:,:) = user_mapping( x, nwlt, t )

      ALLOCATE(plane_ids(n_additional_planes-2), var_names(n_var) )

      DO i = 1, n_additional_planes-2
          plane_ids(i) = i + 2
      END DO
      DO i = 1,n_var
        var_names(i) = u_variable_names(i)
      END DO
      CALL extract_planes ( u, x_phys, VAR_NAMES, n_var, n_additional_planes-2, plane_ids )

      DEALLOCATE(plane_ids, var_names )
    END IF

  END SUBROUTINE user_stats

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
    !
    ! There is no obstacle in flow
    !

  END SUBROUTINE user_cal_force

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    USE sgs_compressible 
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: YR, gammR  ! temporary calculation quantities 

    CALL sgs_compress_read_input()
    CALL compressible_read_input()
    CALL compressible_mean_read_input()

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

    !Correct thermo averages
    correct_thermo = -1
    call input_integer ('correct_thermo',correct_thermo,'default',' Correct thermodynamic average profiles: 0-none, 1-Ma=1.5, 2-Ma=3' ) 
    IF (correct_thermo .GT. 2) CALL error( 'Unknown selection to correct channel thermodynamics')

    !Correct bulk averages
    correct_bulk = .FALSE.
    call input_logical ('correct_bulk',correct_bulk,'default','correct_bulk: correct bulk density and streamwise velocity') 

    call input_logical ('use_os_ic',use_os_ic,'stop', 'use_os_ic: use Orr-Sommerfeld solution from file for initial condition') 
    use_smooth_noise_ic = .FALSE.
    call input_logical ('use_smooth_noise_ic',use_smooth_noise_ic,'default', 'use_smooth_noise_ic: use smooth Gaussian perturbations for initial condition') 

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    filter_field = .FALSE.
    call input_logical ('filter_field',filter_field,'default', 'filter_field: pre_process stabilization of field by applying lowpass filter once')


    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')

    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )
    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for body forcing')

    grav_coeff_min = 1.0e-8_pr
    call input_real ('grav_coeff_min',grav_coeff_min,'default', 'grav_coeff_min: min coefficient for body forcing')
    grav_coeff_max = 1.0e-2_pr
    call input_real ('grav_coeff_max',grav_coeff_max,'default', 'grav_coeff_max: max coefficient for body forcing')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 

    ! Channel-flow specific variable
    call input_logical ('saveWallS',saveWallS,'stop', 'saveWallS: Save wall normal strain rate for channel flow (S_12)') 
   
    ! channel clow mesh stretchin
    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers')

    h_phys_opt = 0
    call input_integer ('h_phys_opt',h_phys_opt,'default','h_phys_opt: 0 - get h_phys using curvilinear jacobian; 1 - get h_phys using non-adaptive indices')

    ! LES van driest damping parameter
    call input_real ('van_driest_damping',van_driest_damping,'stop',' van_driest_damping: Van Driest number for scaling the eddy viscosity damping function' ) 

    ! Extract additional planes for statistics 
    call input_logical ('add_extract_planes',add_extract_planes,'default', 'add_extract_planes: extract field values on additional planes')

    ! Taking into account that p_ref = rho_ref R_ref T_ref = rho_ref * (vel_ref)^2 * F_compress
    IF (par_rank.EQ.0) THEN
       PRINT *, 'Using Re=', Re     
       PRINT *, 'set_F_compress at=',  1.0_pr/Ma**2 / gamm(1)     
    END IF

    CALL set_F_compress( 1.0_pr/Ma**2 / gamm(1) )
    ! Set properties
    DO i = 1, Nspec
       IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       ! All molecular weights set equal
       !CALL set_thermo_props( 1.0_pr, 1.0_pr/MW_in(i) * gamm_loc(i)/(gamm_loc(i)-1.0_pr), gamm_loc(i), i )  ! To consistantly initialize derived thermo properties 
       CALL set_thermo_props( 1.0_pr/MW_in(i) * gamm(i)/(gamm(i)-1.0_pr), 1.0_pr/MW_in(i), i )  ! To consistantly initialize derived thermo properties 
    END DO

    ! Intermediate quantities for calculating diffusivity
    IF( ALLOCATED( YR ) ) DEALLOCATE( YR )
    IF( ALLOCATED( gammR ) ) DEALLOCATE( gammR )
    ALLOCATE( YR(1:Nspec), gammR(1:Nspec) )
    YR(:) = MW_in(:) / SUM(MW_in(1:Nspec))                                   
    IF( Nspec .GT. 1 ) YR(Nspec) = 1.0_pr - SUM(YR(1:Nspecm)) ! higher accuracy
    gammR = SUM(cp_in(:)*YR(:))/( SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)) )   
    DO i = 1, Nspec
       CALL set_dynamic_viscosity( 1.0_pr/Re, i )
       CALL set_conductivity( 1.0_pr/Re/Pra*gammR(i)/(gammR(i)-1.0_pr), i )   
       CALL set_diffusivity( 1.0_pr/Re/Sc, i )
    END DO
    DEALLOCATE( YR )
    DEALLOCATE( gammR )



    grav_coeff_hist = grav_coeff
    Re_bulk_hist = Re
    Re_tau_hist = Re_tau_target 
    
     IF (.NOT.(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))

     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)


  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    USE variable_mapping 
    USE sgs_compressible 
    USE penalization
    USE parallel

    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm,2)) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU


    INTEGER :: face_type, nloc, wlt_type, k, j_df
    INTEGER :: ie, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    INTEGER, DIMENSION(nwlt)  :: iloc
    REAL (pr) :: a_total, rho_wav, rho_m, volume_total, vel_bulk, flow_bulk
    REAL (pr) :: rho_wav_btm, Re_tau_btm     ! rho_wav & Re_tau for top wall
    REAL (pr), DIMENSION(2) :: tau_wall
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v
    INTEGER :: j_wall    !minimum j_level at the wall

    REAL (pr) :: y_plus_mx, y_plus_mx_btm, delta_min, tmp1, tmp2, total_KE
    REAL (pr) :: tot_COMP_WORK, tot_DISS
    REAL (pr), DIMENSION(nwlt) :: temp, local_sutherland

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod, p, mu_local

    LOGICAL, SAVE :: header_flag = .TRUE.
 
    LOGICAL :: test_forcewrite

    IF (saveUtil) u(:,n_util) = 0.0_pr  ! dummy field 
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )
    CALL compressible_cal_mean( t_local, flag )
    IF ( par_rank .EQ. 0 )  PRINT *, 'compressible_cal_mean'

    !!!! to be deleted  !!!!
!    IF (saveReyAvgInt) THEN
!       tmp1 = MINVAL( u(:,n_mom_avg(1))/u(:,n_den_avg) )
!       tmp2 = MAXVAL( u(:,n_mom_avg(1))/u(:,n_den_avg) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF ( par_rank .EQ. 0 )  PRINT *, 'cal_mean: MINMAX (dU)_avg/d_avg = ', tmp1, tmp2      
!
!       tmp1 = MINVAL( u(:,n_mom(1))/u(:,n_den) )
!       tmp2 = MAXVAL( u(:,n_mom(1))/u(:,n_den) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF ( par_rank .EQ. 0 )  PRINT *, 'cal_mean: MINMAX (dU)/d = ', tmp1, tmp2      
!
!       tmp1 = MINVAL( u(:,n_mom_flt(1))/u(:,n_den) )
!       tmp2 = MAXVAL( u(:,n_mom_flt(1))/u(:,n_den) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF ( par_rank .EQ. 0 )  PRINT *, 'cal_mean: MINMAX (dU)_flt/d = ', tmp1, tmp2      
!    ENDIF
    !!!! to be deleted  !!!!



    IF(flag .EQ. 1) THEN
    !Wall averaging:

    j_wall = j_mn
    IF(additional_planes_active) j_wall = j_additional_planes

    ! velocity field
    DO i = 1,dim
       v(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 

    IF (saveWallS ) u(:,n_var_wallS) = s_ij(:,dim+1) 

    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij


    !IF(MOD(it,21)==0   ) THEN
    IF(.TRUE.   ) THEN
       ! variable viscosity
       IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
          temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) 
          ! mu_in*(1.0_pr+sutherland_const)/(temp(:)+sutherland_const)*(temp(:))**(1.5_pr)
          local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nwlt, sutherland_const )
       END IF
       tau_wall(:)     = 0.0_pr
       a_total         = 0.0_pr
       pts_total(:)    = 0
       rho_wav         = 0.0_pr
       rho_wav_btm     = 0.0_pr
       y_plus_mx       = 0.0_pr
       y_plus_mx_btm   = 0.0_pr
       CALL determine_delta_min(nwlt, delta_min) !assuming delta_min equals to the nearest wall-normal grid spacing for y_plus calc
       IF ( dim .EQ. 3 ) THEN
          DO j = 1, j_wall
             i_p_face(0) = 1
             DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                IF( face(2) == -1  ) THEN                                    !bottom wall
                   DO wlt_type = MIN(j-1,1),2**dim-1
                      DO j_df = j, j_lev
                         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                            tau_wall(1)  = tau_wall(1) + S_ij(i_bnd,4)
                            tmp1 = SQRT(u(i_bnd,n_den)*ABS(S_ij(i_bnd,4))/(mu_in(Nspec)*local_sutherland(i_bnd) ) ) * delta_min   ! possible reverse flow
                            IF (tmp1 .GT. y_plus_mx_btm) y_plus_mx_btm = tmp1
                            rho_wav_btm  = rho_wav_btm + u(i_bnd,n_den) 
                            pts_total(1) = pts_total(1) + 1
                            a_total      = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn    
                         END DO
                      END DO
                   END DO
                ELSE IF( face(2) == 1  ) THEN                                 !top wall
                   DO wlt_type = MIN(j-1,1),2**dim-1
                      DO j_df = j, j_lev
                         DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                            i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                            tau_wall(2)  = tau_wall(2) + S_ij(i_bnd,4)
                            tmp1 = SQRT(u(i_bnd,n_den)*ABS(S_ij(i_bnd,4))/(mu_in(Nspec)*local_sutherland(i_bnd) ) ) * delta_min   ! possible reverse flow
                            IF (tmp1 .GT. y_plus_mx) y_plus_mx = tmp1
                            rho_wav      = rho_wav + u(i_bnd,n_den) 
                            pts_total(2) = pts_total(2) + 1
                            a_total      = a_total + h(j_wall,1)*h(j_wall,3)   !y-norm area based on j_mn    
                         END DO
                      END DO
                   END DO
                END IF
             END DO
          END DO
       END IF
       !Bulk averaged values
       rho_m        = SUM(u(:,n_den)*dA)
       volume_total = SUM(dA)
       vel_bulk     = SUM(u(:,n_mom(1))/u(:,n_den)*dA) 
       flow_bulk    = SUM(u(:,n_mom(1))*dA) 
   
       !PRINT *, 'summing on proc', par_rank
       !sum across processors
       CALL parallel_vector_sum(REAL    = tau_wall(1:2), LENGTH = 2  )
       CALL parallel_global_sum(REAL    = rho_wav_btm                )   
       CALL parallel_global_sum(REAL    = rho_wav                    )   
       CALL parallel_global_sum(REAL    = rho_m                      )   
       CALL parallel_global_sum(REAL    = volume_total               )   
       CALL parallel_global_sum(REAL    = vel_bulk                   )   
       CALL parallel_global_sum(REAL    = flow_bulk                  )   
       CALL parallel_vector_sum(INTEGER = pts_total(1:2), LENGTH = 2 )  !equal sized area samples
       CALL parallel_global_sum(REAL    = a_total                    )    !area_check
       CALL parallel_global_sum(REALMAXVAL = y_plus_mx )
       CALL parallel_global_sum(REALMAXVAL = y_plus_mx_btm )

       !SANITY CHECK
       IF(pts_total(1) .NE. pts_total(2) .AND. par_rank ==0) THEN
          PRINT *, 'WARNING: Total points on top and bottom walls do not agree', pts_total(1), pts_total(2)
       END IF

       !Wall averaging
       tau_wall(1:2) = tau_wall(1:2)/REAL(pts_total(1:2),pr)
       !rho_wav       = rho_wav/REAL( SUM(pts_total)  ,pr) 
       rho_wav_btm   = rho_wav_btm/REAL( pts_total(1)  ,pr) 
       rho_wav       = rho_wav    /REAL( pts_total(2)  ,pr) 
       !Re_tau        = SQRT(rho_wav * (tau_wall(1)-tau_wall(2))/2.0_pr * Re)
       Re_tau_btm    = SQRT(rho_wav_btm * ( tau_wall(1)) * Re)     
       Re_tau        = SQRT(rho_wav * (-tau_wall(2)) * Re)       !top wall

       !Bulk Averaging
       rho_m    = rho_m/volume_total
       vel_bulk = vel_bulk/volume_total
       flow_bulk = flow_bulk/volume_total
       Re_bulk   = flow_bulk*Re
 
       !Temporal averaging
       !wall
       Re_tau_hist(MOD(it,n_hist)+1)  = Re_tau
       !bulk
       Re_bulk_hist(MOD(it,n_hist)+1) = Re_bulk

       !grav_coeff_hist(MOD(it,n_hist)+1) = !Re_tau_target**2.0_pr/Re**2.0_pr/rho_m/rho_wav !with target of Re_tau = 200
       !grav_coeff_hist(MOD(it,n_hist)+1) = !grav_coeff_hist(MOD(it,n_hist)+1)*(5.0_pr*(Re_tau_target-Re_tau)/Re_tau_target + 1.2_pr) !adaptive forcing to hasten convergence
       !IF(Re_bulk .GT. 2.0_pr*Re) grav_coeff_hist(MOD(it,n_hist)+1) = grav_coeff/2.0_pr  !upper limiter to avoid high Re during transition
       !grav_coeff = SUM(grav_coeff_hist)/n_hist_float
       
       IF ( dynamic_gravity ) THEN
!          grav_coeff = grav_coeff + 0.01_pr*grav_coeff*(Re_tau_target-Re_tau)/Re_tau_target
          grav_coeff = grav_coeff*(1.0_pr + (1.0 - flow_bulk)*0.10_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target flux
          grav_coeff = MIN(grav_coeff_max,MAX(grav_coeff,grav_coeff_min)) !limiting
          grav_coeff_hist(MOD(it,n_hist)+1) = grav_coeff 
       END IF
 
         ! ERIC: how to set gravity? 
         DO i = 1, Nspec
            IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
         END DO
         !IF (GRAV) gr_in(1+Nspec:Nspec*2) = 0.05_pr  !lateral forcing to re-energize the boundary layer

       !
       !check control file <run name>.forcewrite in working directory,
       !
       INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

       IF (t  >= twrite .OR. test_forcewrite ) THEN
           !
           ! save Time-Varying grav_coeff
           !
           IF (par_rank.EQ.0 .AND. dynamic_gravity) THEN
              OPEN  (UNIT=430, FILE = TRIM(res_path)//TRIM(file_gen)//'grav_coeff.log', FORM='formatted', STATUS='UNKNOWN',POSITION="APPEND")
              !WRITE (430, FMT='(A,I12,A,E14.7)')   'This is the last grav_coeff which was calculated at station number (iwrite)=',iwrite,'.  Grav_coeff=',grav_coeff
              WRITE (430, FMT='(I12,2X,E14.7,2X,E14.7,2X,E14.7)') iwrite, grav_coeff, rho_m*grav_coeff, REAL((tau_wall(1)-tau_wall(2))/(2.0_pr*Re))
              CLOSE (430)
           END IF

       END IF

       tmp1 = MINVAL(u(:,n_den))
       tmp2 = MAXVAL(u(:,n_den))
       CALL parallel_global_sum( REALMINVAL = tmp1 )
       CALL parallel_global_sum( REALMAXVAL = tmp2 )

       CALL calc_total_KE( u(:,n_mom(1:3)), u(:,n_den), total_KE, nwlt )
       
       ! evaluate total compression work
       p(:) = calc_pressure( u(:,1:n_integrated), nwlt, n_integrated )
       ! jlev = 11
       CALL calc_tot_COMP_WORK( v(:,1:3), p(:), tot_COMP_WORK, nwlt, 11, meth)
       mu_local = calc_dynamic_viscosity(u)
       CALL calc_tot_DISS( v(:,1:3), mu_local(:), smod(:), tot_DISS, nwlt, 11, meth)
 
       IF(par_rank == 0) THEN 
             PRINT *, '*********************************************************'
             PRINT *, 'VOLUME        ', REAL(volume_total),        'Re_bulk       ', REAL(Re_bulk)
             PRINT *, 'WALL PTS (TOP)', REAL(pts_total(2)),        'WALL AREA     ', REAL(a_total)
             PRINT *, 'RHO WAV       ', REAL(rho_wav),             'TAU WAV       ', REAL((tau_wall(1)-tau_wall(2))/2.0_pr)
             PRINT *, 'TAU WAV(1)    ', REAL(tau_wall(1)),         'TAU WAV(2)    ', REAL(tau_wall(2))
             PRINT *, 'Re_tau        ', REAL(Re_tau),              'Re_tau_btm    ', REAL(Re_tau_btm)
             PRINT *, 'RHO WAV       ', REAL(rho_wav),             'RHO WAV_btm   ', REAL(rho_wav_btm)
             PRINT *, 'utau          ', REAL(SQRT(ABS(tau_wall(2))/rho_wav))
             PRINT *, 'utau_btm      ', REAL(SQRT(ABS(tau_wall(1))/rho_wav_btm))
             PRINT *, 'Grav_coeff    ', REAL(grav_coeff),          'Bulk Mass Flow', REAL(flow_bulk)
             PRINT *, 'rho min       ', REAL(tmp1),                'rho max       ', REAL(tmp2)
             PRINT *, 'RHO_bulk      ', REAL(rho_m),               'Bulk vel      ', REAL(vel_bulk)
             PRINT *, 'y_plus_mx     ', REAL(y_plus_mx),           'delta_min     ', REAL(delta_min)
             PRINT *, 'y_plus_mx_btm ', REAL(y_plus_mx_btm),       'total_KE      ', REAL(total_KE)
             PRINT *, 'Re_m (tmp avg)', SUM(Re_bulk_hist)/n_hist_float,  'Re_tau (tmp avg)', SUM(Re_tau_hist)/n_hist_float
             PRINT *, 'tot_comp_WORK ', REAL(tot_comp_WORK),       'tot_DISS      ', REAL(tot_DISS)
             PRINT *, '*********************************************************'
            
             IF(header_flag) THEN
                OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
!!                WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
!!                '% t              Re_bulk        Re_tau_top     vel_bulk       flow_bulk      rho_bulk       rho_wav_top    tau_wav        &
!!                 tau_wall_btm   tau_wall_top   Re_tau_btm     rho_wav_btm    total_KE       tot_comp_WORK  tot_DISS       ext_POWER'
!!                '  %t             Re_bulk        Re_tau         vel_bulk       flow_bulk      rho_bulk       rho_wav        tau_wav        Re_bulk_hst    Re_tau_hst'
                header_flag = .FALSE.
             END IF 

             OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'OLD', form="FORMATTED", POSITION="APPEND")
             WRITE(431,'(16(E15.7))') t, Re_bulk, Re_tau, vel_bulk, flow_bulk, rho_m, rho_wav, 0.5_pr*(tau_wall(1)-tau_wall(2)), &
                                       tau_wall(1), -tau_wall(2), Re_tau_btm, rho_wav_btm, total_KE, tot_comp_WORK, tot_DISS, flow_bulk*grav_coeff
             !WRITE(431,'(8(E20.12))') t, Re_bulk, Re_tau, vel_bulk, flow_bulk, rho_m, rho_wav, 0.5_pr*(tau_wall(1)-tau_wall(2))
!!             WRITE(431,'(10(E15.7))') t, Re_bulk, Re_tau, vel_bulk, flow_bulk, rho_m, rho_wav, 0.5_pr*(tau_wall(1)-tau_wall(2)), &
!!                                         SUM(Re_bulk_hist) / n_hist_float, SUM(Re_tau_hist) / n_hist_float 

          END IF
       END IF
       Re_bulk    = SUM(Re_bulk_hist   ) / n_hist_float
       Re_tau     = SUM(Re_tau_hist    ) / n_hist_float
    END IF


       IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_additional_vars( t_local, flag )


       IF (modczn) THEN
          IF (t>tczn) THEN
             modczn=.FALSE.
             xyzzone(1,1) = czn_min
             xyzzone(2,1) = czn_max            
            IF (par_rank.EQ.0 .AND. verb_level>0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'FINALIZING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',xyzzone(1,1),',',xyzzone(2,1),']'
             PRINT *, 'TIME: ', t
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
          END IF
       ELSE  
          IF (tfacczn>0.0_pr .AND. itfacczn>0.0_pr .AND. t>itczn) THEN
             itczn=t_end*10.0_pr
             czn_min = xyzzone(1,1)
             czn_max = xyzzone(2,1)
             xyzzone(1,1) = -Lczn
             xyzzone(2,1) =  Lczn
             cczn = MINVAL(SQRT(gamm/MW_in/Ma**2))
             tczn = MAXVAL(ABS(xyzlimits(:,1)))/cczn*tfacczn
            IF (par_rank.EQ.0 .AND. verb_level>0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'APPLYING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
             PRINT *, 'MINIMUM WAVE SPEED: ', cczn
             PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
             PRINT *, 'TIME: ', t
             PRINT *, 'STARTING TIME FOR COORD_ZONE: ', itczn
             PRINT *, 'TIME SAFETY FACTOR: ', tfacczn
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
             IF (t<tczn) THEN
                modczn = .TRUE.
             ELSE
                IF (par_rank.EQ.0) PRINT *, '!!!TOO LATE TO START COORD_ZONE: t>tczn!!!'
             END IF
          END IF  
       END IF


  END SUBROUTINE user_additional_vars

  SUBROUTINE nearest_wall_dist(nlocal, distance)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal
    INTEGER :: idim

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,dim)       :: x_phys_limits
    REAL (pr), DIMENSION(nlocal)      :: distance

    x_phys = user_mapping(x, nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       !IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)
    END DO

    ! Nearest wall distance field

    IF(DIM .GE. 2) THEN
      !distance(:) = SQRT( SUM( x_phys(:,1:dim)**2, DIM=2 ) ) - xyzlimits(1,1) ! Xuan - only works for circular cylinder geometry!

      distance(:) = MIN ( ABS(x_phys(:,2) - x_phys_limits(1,2)), ABS(x_phys(:,2) - x_phys_limits(2,2)) ) ! Xuan - only works for channel flow geometry!

      !distance(:) = 1.0_pr !test

    ELSE
      CALL error( 'Wall distance is only applicable to DIM = 2 or 3.' )
    END IF
  END SUBROUTINE nearest_wall_dist

  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE curvilinear_mesh
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    LOGICAL  , SAVE :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       CALL compressible_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       CALL compressible_mean_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       CALL curv_mesh_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, scl, scl_fltwt) 
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal

!    INTEGER                    :: i, idim
!    REAL (pr), DIMENSION(nwlt,dim) :: cfl
!    REAL (pr), DIMENSION(nwlt,dim) :: v 
!    REAL (pr) :: min_h
    REAL (pr) :: min_u, max_u
    REAL (pr) :: min_v, max_v
    REAL (pr) :: min_w, max_w


!   wall-normal distance (to be used for hybridcfl)
    IF(ALLOCATED(distw_t)) DEALLOCATE(distw_t)
    ALLOCATE(distw_t(1:nwlt))
    CALL nearest_wall_dist(nwlt, distw_t)
    CALL print_extrema ( distw_t(:), nwlt, 'user_cal_cfl: distw_t' )

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)
    IF(par_rank==0) print*,'user_cal_cfl: cfl_out=', cfl_out

    IF(dim .EQ. 3) THEN

       min_u = MINVAL(ulocal(:,n_mom(1))/ulocal(:,n_den))
       max_u = MAXVAL(ulocal(:,n_mom(1))/ulocal(:,n_den))
       CALL parallel_global_sum(REALMINVAL=min_u)
       CALL parallel_global_sum(REALMAXVAL=max_u)

       min_v = MINVAL(ulocal(:,n_mom(2))/ulocal(:,n_den))
       max_v = MAXVAL(ulocal(:,n_mom(2))/ulocal(:,n_den))
       CALL parallel_global_sum(REALMINVAL=min_v)
       CALL parallel_global_sum(REALMAXVAL=max_v)

       min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)

      IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       !PRINT *, 'BL pts = ', 1.0_pr/((Re)**0.5_pr*min_h)
       PRINT *, 'Re_tau = ', Re_tau
       PRINT *, 'min/max_u = ',min_u, max_u
       PRINT *, 'min/max_v = ',min_v, max_v
       PRINT *, 'min/max_w = ',min_w, max_w
       PRINT *, '**********************************************************'
      END IF

    END IF

  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    USE variable_mapping
    USE sgs_compressible 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

    IF( sgsmodel_compress .NE. sgsmodel_compress_none ) CALL sgs_compress_force( u_loc(1:nwlt,1:n_integrated),nlocal)

  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    user_sound_speed(:) = calc_speed_of_sound( u, nwlt, neq )

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    USE variable_mapping
    USE sgs_compressible 
    IMPLICIT NONE

    ! Random noise
    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    LOGICAL, SAVE :: add_noise=.TRUE.

    REAL (pr), DIMENSION(1:nwlt,1:n_integrated) :: u_tmp 
    INTEGER :: i, l
    REAL (pr), DIMENSION(nwlt) :: mu_loc, kappa_loc, Temperature
!    REAL (pr), DIMENSION(nwlt) :: Pressure 
    REAL (pr)                  :: a0_in, cv_loc
    REAL (pr)                  :: tmp1, tmp2, tmp3
    REAL (pr)                  :: rho_m_before, rho_m_after 

    LOGICAL, SAVE :: first_skip = .TRUE.   !  Skip the first iteration - for sgs_calc_forcing control to allow restart.  Forcing needs to be called in wlt_3d_main once compressible variables and properties are set up
    LOGICAL, SAVE :: filter_field_flag = .TRUE.

    CALL compressible_pre_process() 

    ! Use a damping function for constant coefficient smagorinsky
    IF( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN
      rand_array(:) = 1.0_pr - EXP( -(1.0_pr - ABS(x(:,2)) )*Re_tau/van_driest_damping ) 

      ! Modify the eddy viscosity
      mu_turb(:) = mu_turb(:) * rand_array(:) * rand_array(:) 
      kk_turb(:) = kk_turb(:) * rand_array(:) * rand_array(:) 
      IF(Nspec>1)bD_turb(:) = bD_turb(:) * rand_array(:) * rand_array(:) 

    END IF 

!    IF(add_noise .AND. t<dt) THEN  ! only call during initial run to avoid wiping out solution
!    !IF(add_noise) THEN  ! only call during initial run to avoid wiping out solution
!        call RANDOM_SEED(SIZE=iseedsize)  
!        ALLOCATE(seed(iseedsize))
!        seed(:)=1234
!        call RANDOM_SEED(PUT=seed)
!        DEALLOCATE(seed)
!        !generate random coefficient
!        call RANDOM_NUMBER(rand_array)


!        IF(par_rank ==0) PRINT *, 'Random noise added to z-momentum'
!        u(:,n_mom(3)) = 0.01_pr*(rand_array - 0.5_pr)
    
!        add_noise = .FALSE.
!     END IF


    !IF(par_rank ==0) PRINT *, 'user_pre_process'

    IF ( filter_field .AND. filter_field_flag ) THEN
       IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING FIELD FOR STABILIZATION (INITIALLY)'
       rho_m_before        = SUM(u(:,n_den)*dA)
       CALL parallel_global_sum(REAL    = rho_m_before   )   
       u_tmp(1:nwlt,1:n_integrated) = u(1:nwlt,1:n_integrated)
       CALL local_lowpass_filt( u_tmp(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
             lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       u(1:nwlt,1:n_integrated) = 0.75_pr*u(1:nwlt,1:n_integrated) + 0.25_pr*u_tmp(1:nwlt,1:n_integrated) ! To avoid zero coefficients
       ! maintain total mass
       rho_m_after        = SUM(u(:,n_den)*dA)
       CALL parallel_global_sum(REAL    = rho_m_after    )   
       u(:,n_den) = u(:,n_den) * rho_m_before / rho_m_after

       filter_field_flag = .FALSE.
    END IF  
    !IF(compressible_SCALES ) CALL SGS_compressible_pre_process(u(:,1:n_integrated),n_integrated,nwlt)
    !IF(compressible_SCALES .AND. .NOT.( first_skip ) .AND. it > 0) THEN 
    !!!!!IF(compressible_SCALES ) THEN 
    !   cv_loc = (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)
    !   !calculate mu (dynamic) 
    !   !Pressure    = (u(:,n_eng)-0.5_pr*SUM(u(:,n_mom(1):n_mom(dim))**2,DIM=2)/u(:,n_den))/( cp_in(Nspec) /(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)-1.0_pr) 
    !   !Temperature = u(:,n_prs)/(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/u(:,n_den)  !Temperature
    !   Temperature = (u(:,n_eng) - 0.5_pr*SUM(u(:,n_mom(1):n_mom(dim))**2.0_pr,DIM=2)/u(:,n_den)) /cv_loc /u(:,n_den) !Temperature
    !   mu_loc      = mu_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !mu_loc - dynamic viscosity
    !   kappa_loc   = kk_in(Nspec) * (1.0_pr+S1)/(Temperature +S1)*(Temperature)**(1.5_pr)  !kappa_loc - dynamic conductivity 
    !   !Sanity check
    !   IF (verb_level.GT.0 ) THEN
    !      tmp1 = SUM(Temperature*dA)
    !      tmp2 = SUM(mu_loc*dA)
    !      tmp3 = SUM(dA)
    !      CALL parallel_global_sum(REAL = tmp1)
    !      CALL parallel_global_sum(REAL = tmp2)
    !      CALL parallel_global_sum(REAL = tmp3)
    !      IF(par_rank .EQ. 0) PRINT *, 'usr_pre_process: preparing to call sgs_compressible_model_setup and _model_force'
    !      IF(par_rank .EQ. 0) PRINT *, 'SANITY CHECK: nondimensional, volume-averaged TEMPERATURE/MU:', tmp1/tmp3, tmp2/tmp3
    !   END IF
    !
    !   a0_in = 1.0_pr/Ma          !nondimensional based on freestream velocity      
    !   ! if it < = 0, this performs initialization
    !   CALL sgs_compressible_force ( u, nwlt, mu_loc, kappa_loc, cv_loc, a0_in, MW_in(Nspec), 1.0_pr/MW_in(Nspec)/Ma**2.0_pr )  !ERIC: double check c_v
    !END IF 

    !IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    !CALL user_pre_process__VT
  
    first_skip = .FALSE.
 

  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

    CALL compressible_post_process() 
    !IF(compressible_SCALES .AND. it > 0) CALL SGS_compressible_post_process(u(:,1:n_integrated),n_integrated,nwlt)

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 


  END SUBROUTINE user_post_process

  FUNCTION initial_velocity_spectra( nloc, k0, direction, RNDM_OFFSET_SEED ) 
    IMPLICIT NONE
    INTEGER,                      INTENT(IN) :: k0, direction, nloc
    INTEGER, OPTIONAL,            INTENT(IN) :: RNDM_OFFSET_SEED 
    REAL (pr), DIMENSION(nloc)               :: initial_velocity_spectra

    INTEGER :: k      ! Iterators
    INTEGER :: nyquist      ! nyquist wavenumber 

    REAL (pr)                           :: offset, spectra
    INTEGER                             :: iseedsize
    INTEGER, ALLOCATABLE, DIMENSION(:)  :: seed
    
    IF( direction < 1 .OR. direction > dim ) THEN
      PRINT *, 'Cannot compute spectra for invalid direction', direction, 'of', dim
      STOP
    END IF
    
    IF( PRESENT(RNDM_OFFSET_SEED)) THEN 
      CALL RANDOM_SEED(SIZE=iseedsize)  
      ALLOCATE(seed(iseedsize))
      seed(:) = RNDM_OFFSET_SEED
      CALL RANDOM_SEED(PUT=seed)
      DEALLOCATE(seed)
    END IF

    initial_velocity_spectra = 0.0_pr

    offset = 0.0_pr
    nyquist = (mxyz(direction)*2**(j_mx - 1) + 1 - prd(direction))/2
    DO k = 0, nyquist/4
      ! Energy spectra
      spectra = ( REAL(k,pr)/REAL(k0,pr) )**4 * EXP( -2.0_pr *  ( REAL(k,pr)/REAL(k0,pr) )**2 )
      IF( PRESENT(RNDM_OFFSET_SEED)) call RANDOM_NUMBER(offset)
      !IF(par_rank .EQ. 0)PRINT *, 'spectra with offset', spectra, offset
      initial_velocity_spectra = initial_velocity_spectra + &
        spectra * SIN( 2.0_pr * PI * REAL(k,pr) * ( x(:,direction) / (xyzlimits(2,direction) - xyzlimits(1,direction) )+ offset + ( 0.25_pr - 0.25_pr*REAL(MOD(k,2),pr) )   ) )
    END DO



  END FUNCTION initial_velocity_spectra


  !! ADD_SMOOTH_NOISE:  Adds gaussian perturbations at random locations to the
  !given field
  ! field       - field to add noise to
  ! nloc        - number of points in the field
  ! number_points - number of noise perturbations to add
  ! scale       - height of the perturbations
  ! seed_input  - random seed for reproducability across initial adaptation cycles
  ! OPTIONAL ARGUMENTS:
  ! DEFINE_X    - specify perturbation locations on the x plane
  ! DEFINE_Y    - specify perturbation locations on the y plane
  ! DEFINE_Z    - specify perturbation locations on the z plane
  SUBROUTINE add_smooth_noise( field, nloc, number_points, scale, seed_input, DEFINE_X, DEFINE_Y, DEFINE_Z )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nloc, number_points, seed_input
    REAL (pr), DIMENSION(nloc), INTENT(INOUT) :: field
    REAL (pr), INTENT (IN) :: scale
    REAL (pr), OPTIONAL, INTENT (IN) :: DEFINE_X, DEFINE_Y, DEFINE_Z

    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    REAL (pr), DIMENSION(3) :: x_loc

    INTEGER :: ipoint, idim, iloc



    CALL RANDOM_SEED(SIZE=iseedsize)  
    
    ALLOCATE(seed(iseedsize))
    seed(:) = seed_input 
    CALL RANDOM_SEED(PUT=seed)
    DEALLOCATE(seed)

       
    DO ipoint = 1,number_points
      ! generate random point
      call RANDOM_NUMBER(x_loc)
      IF( par_rank .EQ. 0 ) THEN 
        x_loc(1:dim) = x_loc(1:dim) * (xyzlimits(2,1:dim) - xyzlimits(1,1:dim)) + xyzlimits(1,1:dim)
        !PRINT *, 'NOISE:', par_rank, INT( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * ipoint, x_loc(1), x_loc(2), x_loc(3)    
      ELSE
        x_loc = 0.0_pr
      END IF  
      CALL parallel_vector_sum( REAL=x_loc, LENGTH=3)
  
      IF( PRESENT(DEFINE_X) ) x_loc(1) = DEFINE_X
      IF( PRESENT(DEFINE_Y) ) x_loc(2) = DEFINE_Y
      IF( PRESENT(DEFINE_Z) ) x_loc(3) = DEFINE_Z

      ! Scale and generate point
      DO iloc = 1,nloc
        field(iloc) = field(iloc) + ( 1.0_pr - 2.0_pr * MODULO(ipoint, 2 )) * scale * EXP( - (SUM( ( x(iloc,1:dim) - x_loc(1:dim))**2 ))/ ( 2.0_pr*MINVAL(h(1,1:dim)/2.0_pr**(j_mx - 1)))   )
      END DO
    END DO

  END SUBROUTINE add_smooth_noise

  ! Total dissipation
  SUBROUTINE calc_tot_DISS( velocity, viscosity, smod, result, nloc, jlev, meth )
    IMPLICIT NONE
    INTEGER ,                       INTENT(IN)  :: nloc, jlev, meth
    REAL (pr), DIMENSION(nloc,dim), INTENT(IN)  :: velocity
    REAL (pr), DIMENSION(nloc),     INTENT(IN)  :: viscosity, smod
    REAL (pr),                      INTENT(OUT) :: result
    REAL (pr), DIMENSION(nloc)                  :: diver
    diver(:) = div ( velocity, nloc, jlev, meth )
    result = SUM(  viscosity(:)*( smod(:)**2 - 2.0_pr/3.0_pr*diver(:)**2 ) * dA(:) )
    CALL parallel_global_sum( REAL=result )
  END SUBROUTINE calc_tot_DISS

  ! Total compression-work
  SUBROUTINE calc_tot_COMP_WORK( velocity, pressure, result, nloc, jlev, meth )
    IMPLICIT NONE
    INTEGER ,                       INTENT(IN)  :: nloc, jlev, meth
    REAL (pr), DIMENSION(nloc,dim), INTENT(IN)  :: velocity
    REAL (pr), DIMENSION(nloc),     INTENT(IN)  :: pressure 
    REAL (pr),                      INTENT(OUT) :: result 
    REAL (pr), DIMENSION(nloc)                  :: diver 
    diver(:) = div( velocity, nloc, jlev, meth ) 
    result = SUM(  pressure(:) * diver(:) * dA(:) )
    CALL parallel_global_sum( REAL=result )
  END SUBROUTINE calc_tot_COMP_WORK

  ! Total kinetic-energy
  SUBROUTINE calc_total_KE( momentum, density, total_KE, nloc )
    IMPLICIT NONE
    INTEGER,                        INTENT(IN)  :: nloc
    REAL (pr), DIMENSION(nloc,dim), INTENT(IN)  :: momentum
    REAL (pr), DIMENSION(nloc),     INTENT(IN)  :: density 
    REAL (pr),                      INTENT(OUT) :: total_KE 
    INTEGER   :: idim
    total_KE = SUM(  0.5_pr * momentum(:,1) * momentum(:,1) * dA(:) / density(:) )
    DO idim = 2,dim
      total_KE = total_KE + SUM(  0.5_pr * momentum(:,idim) * momentum(:,idim) * dA(:) / density(:) )
    END DO
    CALL parallel_global_sum( REAL=total_KE )
  END SUBROUTINE calc_total_KE

  ! Renormalize density based on the bulk density
  SUBROUTINE renormalize_density( u, nlocal, ne_local ) 
    IMPLICIT NONE
    INTEGER,                        INTENT(IN)  :: nlocal, ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT)  :: u

    REAL (pr) :: rho_m, volume_total

    INTEGER   :: idim

    !Bulk averaged values
    rho_m        = SUM(u(:,n_den)*dA)
    volume_total = SUM(dA)
   
    CALL parallel_global_sum(REAL    = rho_m                      )   
    CALL parallel_global_sum(REAL    = volume_total               )   

    !Bulk Averaging
    rho_m    = rho_m/volume_total

    u(:,n_den) = u(:,n_den) / rho_m

  END SUBROUTINE renormalize_density 

 ! Renormalize streamwise velocity based on the bulk velocity with unchanged density
  SUBROUTINE renormalize_x_velocity( u, nlocal, ne_local )
    IMPLICIT NONE
    INTEGER,                        INTENT(IN)  :: nlocal, ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT)  :: u

    REAL (pr) :: xvel_bulk, volume_total

    INTEGER   :: idim

    !Bulk averaged values
    xvel_bulk    = SUM(dA*u(:,n_mom(1))/u(:,n_den))
    volume_total = SUM(dA)
  
    CALL parallel_global_sum(REAL    = xvel_bulk                  )
    CALL parallel_global_sum(REAL    = volume_total               )

    !Bulk Averaging
    xvel_bulk    = xvel_bulk/volume_total

    u(:,n_mom(1)) = u(:,n_mom(1)) / xvel_bulk

  END SUBROUTINE renormalize_x_velocity

  !
  ! Calculate plane statistics
  !
  ! u_plane: variables to extract on the planes 
  ! abscissa: abscissa to plot against, for generality
  ! var_names: variable names to include in files
  ! plane_ids: vector of plane ids to extract (allows subset)
  !
  SUBROUTINE extract_planes ( u_plane, abscissa, var_names, n_var_loc, n_planes_loc, plane_ids )
    USE precision
    USE db_tree
    USE wlt_vars
    USE vector_util_mod
    USE parallel            ! par_size
    USE variable_mapping 
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: n_var_loc, n_planes_loc
    REAL (pr), DIMENSION (nwlt,1:n_var_loc), INTENT (IN) :: u_plane
    REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: abscissa 
    INTEGER, DIMENSION (n_planes_loc), INTENT (IN) :: plane_ids 
    CHARACTER (LEN=u_variable_name_len), DIMENSION(n_var_loc)  :: var_names 
    CHARACTER (LEN=256)  :: plane_filename

    INTEGER :: i_var, i_loc, ii
    INTEGER :: next_dim1, next_dim2 

    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: extracted_vars, extracted_coords 

    !================= PLANE STATS ====================
    INTEGER, DIMENSION(dim) :: plane_size
    REAL (pr) TMPij(nwlt,2*dim), tmp(nwlt)  !tmp for Sij

    INTEGER, DIMENSION(:), ALLOCATABLE :: momN, momSHIFT, dir_line
    INTEGER :: dir_homog, inwlt(1)
    INTEGER :: i_plane, j_plane, i_line, proc
    INTEGER :: i, idim, step, ixyz(1:dim), ixyz_plane(1:dim)
    LOGICAL , SAVE :: start = .TRUE.
    !==============================================

    INTEGER, PARAMETER :: LOCAL_UNIT = 9324

    !--Calculate statistics on the additional planes
    IF (additional_planes_active .AND. dim .EQ. 3 ) THEN
       IF (par_rank.EQ.0) WRITE(*,'("STATISTICS ON THE ADDITIONAL PLANES")')

       IF (par_rank.EQ.0) PRINT*, 'ODD NUMBER OF PLANES PARALLEL TO THE WALLS', n_planes_loc
       DO ii = 1,n_planes_loc
         i_plane = plane_ids(ii)
         xyz_planes(1:dim,i_plane) = 0.0_pr       
         dir_planes(i_plane) = 2      
       END DO
       DO ii = 1,n_planes_loc/2 
         i_plane = plane_ids(ii)
         xyz_planes(2,i_plane) = 1.0_pr - REAL(i_plane-3)*2.0_pr/REAL(n_planes_loc-1)       
         xyz_planes(2,n_planes_loc-i_plane+5) = -1.0_pr*xyz_planes(2,i_plane)       
         !IF (par_rank.EQ.0) PRINT*, i_plane, n_planes_loc-i_plane+5, REAL(xyz_planes(2,i_plane)), REAL(xyz_planes(2,n_planes_loc-i_plane+5))
       END DO

       j_plane = MIN(j_additional_planes,j_lev)
       step = MAX(1,2**(j_lev-j_plane))
       DO idim = 1,dim
         next_dim1 = MOD(idim,dim) + 1
         next_dim2 = MOD(idim+1,dim) + 1
         plane_size(idim) =  (nxyz(next_dim1)/step+1-prd(next_dim1)) * (nxyz(next_dim2)/step+1-prd(next_dim2))
       END DO
       ALLOCATE( extracted_vars(n_var_loc,MAXVAL(plane_size)), extracted_coords(dim,MAXVAL(plane_size))  )
       ALLOCATE( momN(n_additional_planes),momSHIFT(n_additional_planes),dir_line(n_additional_planes) )

       IF (par_rank.EQ.0) PRINT*, 'PLANES avg mu_turb', SUM(u_plane(:,n_var_loc-3)*dA)/SUM(dA)
       IF (par_rank.EQ.0) PRINT*, 'PLANES avg kk_turb', SUM(u_plane(:,n_var_loc-2)*dA)/SUM(dA)
       IF (par_rank.EQ.0) PRINT*, 'PLANES avg mu_ratio', SUM(u_plane(:,n_var_loc-1)*dA)/SUM(dA)
       IF (par_rank.EQ.0) PRINT*, 'PLANES avg kk_ratio', SUM(u_plane(:,n_var_loc  )*dA)/SUM(dA)

       DO ii = 1,n_planes_loc   !n_additional_planes

          i_plane = plane_ids(ii)
          IF ( i_plane .LT. 1 .OR. i_plane .GT. n_additional_planes ) THEN
             CALL error('Invalid plane ID in EXTRACT_PLANES')
          END IF

!          HOMOG_LOOP: DO idim=1,dim
!             IF(prd(idim) == 1 .AND. idim .NE. dir_planes(i_plane)) THEN
!                dir_homog = idim
!                !dir_homog = 3 
!                EXIT HOMOG_LOOP
!             END IF
!          END DO HOMOG_LOOP
          !---------- directly imposing spanwise direction as homogeneous (to be checked) ------------------
          dir_homog = 3

          !IF(prd(dir_planes(i_plane)) /= 1) THEN
          IF(.TRUE.) THEN

             DO idim=1,dim
                IF(idim /= dir_homog .AND. idim /= dir_planes(i_plane)) dir_line(i_plane)=idim
             END DO
             i=0
             DO WHILE (xx(i*STEP,dir_line(i_plane)) <= xyzzone(1,dir_line(i_plane)) .AND. xx(i*STEP,dir_line(i_plane)) < xyzlimits(2,dir_line(i_plane)) )
                i=i+1
             END DO
             momSHIFT(i_plane)=i-1
             i=nxyz(dir_line(i_plane))/STEP
             DO WHILE (xx(i*STEP,dir_line(i_plane)) >= xyzzone(2,dir_line(i_plane)) .AND. xx(i*STEP,dir_line(i_plane)) > xyzlimits(1,dir_line(i_plane)) )
                i=i-1
             END DO
             momN(i_plane)=i-momSHIFT(i_plane)
             !---------- artificially treating streamwise direction as non-homogeneous (to be checked) ------------------
             momN(i_plane)=momN(i_plane)-1

             DO idim = 1, dim
                ixyz_plane(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_planes(idim,i_plane)), DIM = 1  ) - 1 )*step
             END DO

             !---------- go through all points on the plane for  j <= j_plane ------------------
             extracted_vars = 0.0_pr
             extracted_coords = 0.0_pr
             ixyz(dir_planes(i_plane)) = ixyz_plane(dir_planes(i_plane))
             i_loc = 0
             DO i_line = 1 ,momN(i_plane)
                ixyz(dir_line(i_plane)) = (momSHIFT(i_plane)+i_line)*STEP
                DO i=0,nxyz(dir_homog)-prd(dir_homog),STEP
                   ixyz(dir_homog) = i
                   i_loc = i_loc + 1
                   CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
                   IF (proc.EQ.par_rank) THEN
                      CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)
                      !IF (inwlt(1).EQ.0) PRINT*, 'ACHTUNG! inwlt(1)=', inwlt(1)
                      DO i_var = 1,n_var_loc
                         extracted_vars(i_var,i_loc) = u_plane(inwlt(1),i_var)
                      END DO
                      DO i_var = 1,dim
                         extracted_coords(i_var,i_loc) = abscissa(inwlt(1),i_var)
                      END DO
                   END IF
                END DO
             END DO
             CALL parallel_vector_sum( REAL=extracted_vars, LENGTH=(plane_size(dir_planes(i_plane))*n_var_loc) )
             CALL parallel_vector_sum( REAL=extracted_coords, LENGTH=(plane_size(dir_planes(i_plane))*dim) )

             CALL print_extrema ( extracted_coords(1,:), plane_size(dir_planes(i_plane)) , 'extracted coords X' )
             CALL print_extrema ( extracted_coords(2,:), plane_size(dir_planes(i_plane)) , 'extracted coords Y' )
             CALL print_extrema ( extracted_coords(3,:), plane_size(dir_planes(i_plane)) , 'extracted coords Z' )

             IF (par_rank.EQ.0)  THEN
                !---------- write output file for time-average ------------------
                PRINT*,'STATS on plane',i_plane,n_var_loc,plane_size(dir_planes(i_plane))
                WRITE(plane_filename,'(A,I4.4,A,I4.4,A)') TRIM(res_path)//TRIM(file_gen),iwrite,'_plane_', i_plane,'.dat'
                ! Overwrite plane file
                OPEN (LOCAL_UNIT , FILE = plane_filename, FORM='formatted', STATUS='unknown')

!!!                WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(A1,A11,A2,A12,A2,A12,A2)' ) '%','X',', ','Y ',', ', 'Z',', '
!!!                DO i_var = 1,n_var_loc-1
!!!                   WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(A12,A2)' ) var_names(i_var), ', ' 
!!!                END DO
!!!                WRITE(LOCAL_UNIT ,ADVANCE='YES', FMT='(A12)' ) var_names(n_var_loc) 

                DO i_loc = 1,plane_size(dir_planes(i_plane))
                  DO i_var = 1,dim
                     WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(E12.5,2X)' ) extracted_coords(i_var,i_loc) 
                     !WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(E12.5)' ) extracted_coords(i_var,i_loc) 
                     !WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(A2)' ) ', ' 
                     !WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(A2)' ) '  ' 
                  END DO
                  DO i_var = 1,n_var_loc-1
                     WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(E12.5,2X)' ) extracted_vars(i_var,i_loc) 
                     !WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(E12.5)' ) extracted_vars(i_var,i_loc) 
                     !WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(A2)' ) ', ' 
                     !WRITE(LOCAL_UNIT ,ADVANCE='NO', FMT='(A2)' ) '  ' 
                  END DO
                  WRITE(LOCAL_UNIT ,ADVANCE='YES', FMT='(E12.5)' ) extracted_vars(n_var_loc,i_loc) 
                END DO
                CLOSE (LOCAL_UNIT)
             END IF

          END IF

       END DO

       DEALLOCATE( extracted_vars, extracted_coords )
       DEALLOCATE( momN, momSHIFT, dir_line )

    END IF

  END SUBROUTINE extract_planes 
 

 ! calculate maximum delta of local grid points
  SUBROUTINE determine_h_phys_max (nlocal, h_phys_max)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr), DIMENSION(1:nlocal)       :: h_phys_max
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: h_phys

    CALL get_local_h_phys (nlocal, h_phys)
    h_phys_max(:) = MAXVAL(h_phys(:,1:dim), DIM=2)

    CALL print_extrema ( h_phys_max(:), nlocal, 'h_phys_max' )
    
  END SUBROUTINE determine_h_phys_max

 
  ! calculate minimum delta in the wall normal direction
  SUBROUTINE determine_delta_min (nlocal, deltamin)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    REAL (pr)            :: deltamin
    REAL (pr), DIMENSION(nlocal) :: deltamin_local
    
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: h_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    !CALL get_all_local_h (h_arr)
    CALL get_local_h_phys (nlocal, h_phys)
    deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)

    !IF( COUNT(u_g_mdl_gridfilt_mask==1.0_pr) == nwlt ) THEN
       !IF(ANY(transform_dir(:) .EQ. 1)) THEN
       !  deltamin_local(:) = MINVAL(h_phys(:,1:dim), DIM=2)
       !ELSE
       !  deltamin_local(:) = MINVAL(h_arr(1:dim,:), DIM=1)
       !END IF
    !ELSE
    !   CALL deltamin_from_mask(deltamin_local,u_g_mdl_gridfilt_mask,nlocal)
    !END IF

    !IF( ANY(transform_dir(1:dim)>0) ) THEN
    !   deltamin_local = calc_jacobian_determinant( curvilinear_jacobian, dim, nwlt)**(-1.0_pr/REAL(dim,pr))*deltamin_local
    !END IF
    
    deltamin = MINVAL( deltamin_local(:) )
    CALL parallel_global_sum( REALMINVAL=deltamin )
    
  END SUBROUTINE determine_delta_min

 
  ! calculate minmax delta in the wall normal direction
  SUBROUTINE determine_dy_minmax (nlocal, dymin, dymax)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: h_phys
    REAL (pr) :: dymin, dymax

    CALL get_local_h_phys (nlocal, h_phys)
    
    dymin = MINVAL( h_phys(:,2) )
    CALL parallel_global_sum( REALMINVAL=dymin )
    
    dymax = MAXVAL( h_phys(:,2) )
    CALL parallel_global_sum( REALMAXVAL=dymax )

  END SUBROUTINE determine_dy_minmax


  SUBROUTINE get_local_h_phys(nlocal, h_phys)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER              :: i, ii, k, j, j_df, wlt_type, face_type, idim, iidim
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    
    INTEGER, DIMENSION (dim)   :: ixyz, ixyz_l, ixyz_r
    REAL (pr), DIMENSION (dim)   :: xx_phys, xx_phys_l, xx_phys_r
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys, h_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr
    REAL (pr) :: R1, R2, length

    ! Set up to normalize against 
    R1 = MINVAL( x(:,2) )
    R2 = MAXVAL( x(:,2) )
    CALL parallel_global_sum(REALMINVAL=R1)
    CALL parallel_global_sum(REALMAXVAL=R2)
    length = R2 - R1

    CALL get_all_local_h (h_arr)

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

    IF (h_phys_opt .EQ. 0) THEN
      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) / SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) ) 
      END DO
    ELSE IF (h_phys_opt .EQ. 1) THEN
      i_p(0) = 1
      DO i=1,dim
         i_p(i) = i_p(i-1)*(1+nxyz(i))
      END DO
      DO j = 1, j_lev
         DO wlt_type = MIN(j-1,1),2**dim-1
            DO face_type = 0, 3**dim - 1
               DO j_df = j, j_lev
                  DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                     ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                     ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1))
                     i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                     DO idim = 1, dim

                        ixyz_l = ixyz
                        ixyz_r = ixyz
                        ixyz_l(idim) = MAX(ixyz(idim)-2**(j_lev-j_df),0)
                        ixyz_r(idim) = MIN(ixyz(idim)+2**(j_lev-j_df),nxyz(idim))
                        DO iidim = 1, dim
                          xx_phys(iidim)   = xx(ixyz(iidim),iidim)
                          xx_phys_l(iidim) = xx(ixyz_l(iidim),iidim)
                          xx_phys_r(iidim) = xx(ixyz_r(iidim),iidim)
                        END DO
                        xx_phys(2) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( xx(ixyz(2),2) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr )
                        xx_phys(2) = xx_phys(2) * length + R1 
                        xx_phys_l(2) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( xx(ixyz_l(2),2) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr )
                        xx_phys_l(2) = xx_phys_l(2) * length + R1 
                        xx_phys_r(2) = 0.5_pr + 0.5_pr * TANH( mesh_cluster_param * ( ( xx(ixyz_r(2),2) - R1 ) / length - 0.5_pr  ) ) / ( TANH( 0.5_pr * mesh_cluster_param  ) + 1.0e-10_pr )
                        xx_phys_r(2) = xx_phys_r(2) * length + R1 
                        h_phys(i, idim) = MAX(SQRT(SUM((xx_phys(:)-xx_phys_l(:))**2)),SQRT(SUM((xx_phys(:)-xx_phys_r(:))**2)))
                        
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
    END IF !h_phys_opt

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir

    !x_phys(:,:) = user_mapping(x, nlocal, t )
    !h_phys = 0.0_pr
    !CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
    !  DO idim = 1, dim
    !    IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
    !      du(1:dim,:,idim) = 0.0_pr
    !      du(idim,:,1:dim) = 0.0_pr
    !      du(idim,:,idim)  = 1.0_pr
    !    END IF
    !  END DO
    !
    ! DO j = 1, j_lev
    !    DO wlt_type = MIN(j-1,1),2**dim-1
    !       DO face_type = 0, 3**dim - 1
    !          DO j_df = j, j_lev
    !             DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
    !                i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
    !                DO ii = 1,dim
    !                  !h_phys(i,:) = h_phys(i,:) + du(:,i,ii)*h(j_df,ii)
    !                  h_phys(i,:) = h_phys(i,:) + du(:,i,ii)*h_arr(ii,i)
    !                END DO
    !                h_phys(i,:) = ABS(h_phys(i,:))
    !             END DO
    !          END DO
    !       END DO
    !    END DO
    ! END DO

  END SUBROUTINE get_local_h_phys


END MODULE user_case
