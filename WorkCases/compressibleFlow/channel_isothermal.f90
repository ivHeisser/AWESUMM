!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$

MODULE user_case_vars
  USE precision
  !!!INTEGER :: Nspec, Nspecm, methpd
  INTEGER, ALLOCATABLE :: nmap(:) 

  REAL (pr) :: xw, wa ! Wedge
  REAL (pr) :: xsp, ysp, rsp ! Sphere
  ! Spheres
  REAL (pr), DIMENSION(:), ALLOCATABLE :: xsps, ysps, rsps
  INTEGER :: Nsp
  !!!REAL (pr) :: Re,S1!, Pra, Sc, Fr, Ma, At
  REAL (pr) :: delta_conv, delta_diff, shift_conv, shift_diff
  REAL (pr) :: xwall
  REAL (pr) :: deltadel_loc
  LOGICAL :: smooth_dist
  
  REAL (pr) :: eta_b, eta_c
  REAL (pr) :: visc_factor_d,visc_factor_n  !parameters for viscous zone around penalized obstacle
  INTEGER :: delta_pts, IB_pts


END MODULE user_case_vars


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
  USE user_case_vars
  USE user_case_vars
  USE equations_compressible_vars 
  USE equations_compressible

  !
  ! case specific variables
  !

  !!!REAL (pr) :: MAreport, CFLreport, CFLconv, CFLacou, maxsos, mydt_orig
  !!!REAL (pr) :: peakchange, maxMa
  REAL (pr) :: Tconst, Pint, gammR, Y_Xhalf
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma, YR
  REAL (pr) :: e0top, e0bot, e0right,e0left, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot ,velleft  !used anymore?
  REAL (pr) ::  e0,rho0
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot, Lxyz
  REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  INTEGER :: n_var_pressure  ! start of pressure in u array
  !!!REAL (pr) ::  Pra, Sc, Fr, Ma, At
  INTEGER :: ndpx, nboy, nbRe, ndom, nton, BCver,ICver,nmsk,nutil
  LOGICAL :: BC_perturb, IC_blasius, perturb_forcing 
  !!!INTEGER, ALLOCATABLE :: nspc(:), nvon(:), nson(:) 
  LOGICAL :: brinkman_penal, vp  !penalization type flags
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL :: GRAV, adaptAt
  LOGICAL :: adaptbuoy, savebuoys
  LOGICAL ::  saveMagVort, adaptComVort, saveComVort, adaptMagVel, saveMagVel, saveNormS, adaptGradY, saveGradY, saveUtil  !4extra - this whole line
  INTEGER :: adaptvel 
  INTEGER :: adaptMagVort, adaptNormS
  REAL (pr) :: MagVortScale, NormSScale
  REAL (pr) :: VelScale 
  INTEGER :: nmvt, ncvt(3), nmvl, nnms !4extra - this whole line
  INTEGER, ALLOCATABLE :: ngdy(:) !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: boundY, modczn, splitFBpress, stepsplit, savepardom
  REAL (pr) ::  tempscl, specscl
  LOGICAL ::  adaptden, adapteng, adaptspc, adaptprs 
  LOGICAL :: adaptvelonly, adaptspconly, adapttmp
  LOGICAL :: convcfl, strainratecfl, vorticityCFL

  REAL (pr) :: porosity
  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity
  REAL (pr), DIMENSION(20) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target                                                !spatio-temporal averaged values

  REAL (pr) :: mesh_cluster_param 
  LOGICAL :: use_OS_IC 

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    USE curvilinear
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l, n_next   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    INTEGER :: n_int_comp, n_add_comp
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    !IF(compressible_SCALES) CALL SGS_compressible_setup (0)
 
 
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Compressible Channel Flow '
       PRINT *, '*****************************************************'
    END IF

    ! Set up compressible equation variable counts
    CALL compressible_setup_pde_count( n_int_comp, n_add_comp )
    n_integrated = n_int_comp
    n_additional = n_add_comp

    IF(do_Adp_Eps_Spatial_Evol) n_integrated = n_integrated +1  ! Variable thresholding 

    n_integrated = n_integrated !+ n_var_SGS                    ! LES

    ! Set up variable epsilon: where to put it? after compressible variables
    IF( do_Adp_Eps_Spatial_Evol ) THEN
       n_var_EpsilonEvol = n_int_comp + 1
    END IF
    
    IF (imask_obstacle) THEN
       n_var_additional = n_var_additional + 1
       nmsk = n_integrated + n_var_additional
    END IF

    IF ( saveUtil) THEN 
       n_var_additional = n_var_additional + 1
       nutil = n_integrated + n_var_additional
    END IF

    IF (ALLOCATED(nmap)) DEALLOCATE(nmap); ALLOCATE(nmap(dim))
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       DO idim = 1,dim
          n_var_additional = n_var_additional + 1
          nmap(idim) = n_integrated + n_var_additional
       END DO
    END IF


    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial==.TRUE. .OR. do_Adp_Eps_Spatial_Evol==.TRUE. ) THEN
        n_var_additional = n_var_additional + 4  ! n_var_SGSD  &  n_var_RD But they will be set in    SUBROUTINE SGS_setup
    END IF

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0

    IF(hypermodel .NE. 0 ) n_var_mom(1:dim) = nvel(1:dim)

!******************************************************************************************************************
    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings
    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the call to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    IF (imask_obstacle) WRITE (u_variable_names(nmsk), u_variable_names_fmt) 'Mask  '
    IF ( saveUtil) WRITE (u_variable_names(nUtil), u_variable_names_fmt) 'Utility  '

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       WRITE (u_variable_names(nmap(1)), u_variable_names_fmt) 'Xcoord  '
       IF ( dim .GE. 2 ) WRITE (u_variable_names(nmap(2)), u_variable_names_fmt) 'Ycoord  '
       IF ( dim .EQ. 3 ) WRITE (u_variable_names(nmap(3)), u_variable_names_fmt) 'Zcoord  '
    END IF

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !
    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    IF( imask_obstacle ) n_var_adapt(nmsk,:)                  = .TRUE.


    !--integrated variables at first time level
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:nprs,:) = .TRUE.  
    IF(imask_obstacle) n_var_interpolate(nmsk,:) = .TRUE.

    IF( imask_obstacle    ) n_var_interpolate(nmsk,:)    = .TRUE.
    IF( saveUtil    ) n_var_interpolate(nUtil,:)    = .TRUE.
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       DO idim = 1,dim
          n_var_interpolate(nmap(idim),:)    = .TRUE.
       END DO
    END IF
 
    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 

    IF( imask_obstacle    ) n_var_save(nmsk)    = .TRUE.
    IF( saveUtil    ) n_var_save(nUtil)    = .TRUE.
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       DO idim = 1,dim
          n_var_save(nmap(idim))    = .TRUE.
       END DO
    END IF

    !n_var_req_restart = n_var_save !does not require hyperbolic module viscosity for restart
    n_var_req_restart = .FALSE. 
    n_var_req_restart(1:n_integrated) = .TRUE.
    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
       DO idim = 1,dim
          n_var_req_restart(nmap(idim)) = .TRUE.
       END DO
    END IF


    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array if we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(nden) = .TRUE.
       n_var_hyper(nvel(1:dim)) = .TRUE.
       n_var_hyper(neng) = .TRUE.
       IF ( adaptMagVort .NE. 0) n_var_hyper(nmvt) = .TRUE.
       !n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(nden) = .TRUE.
!       n_var_hyper_active(neng) = .TRUE.
       n_var_hyper_active = .TRUE.

    END IF

    ! Setup all of the compressible equation variable indices
    CALL compressible_setup_pde_map( 1, n_integrated + 1 ) 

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

    !Use variable thresholding
    !IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    !CALL user_setup_pde__VT

   !IF(compressible_SCALES)  CALL SGS_compressible_setup (1)

   ! Set stencils asymmetry for stability on curvilinear meshes
   IF ( ANY( transform_dir(:) .EQ. 1 ) ) THEN
     !**************** Predefine maximum assymetry allowed
     !***********************************
     !CALL set_max_assymetry   ! from wlt_vars module

     nd_assym_high        = 0 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
     nd_assym_bnd_high    = 1 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
     nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high
     nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 ! Nd2_assym_bnd_high                                %
     nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low
     nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low
     nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low
     nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low
     !**********************************************************************************

     nd_assym = (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
     nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/)
     nd2_assym = (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
     nd2_assym_bnd = (/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/)

     DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
       n_assym_prdct(:,i)     = 0 !  N_assym_prdct for regualr wavelet transform       %
       n_assym_prdct_bnd(:,i) = 1 !  N_assym_prdct_bnd for regualr wavelet transform   %
       n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
       n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
     END DO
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
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE penalization
    USE parallel 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(nlocal,1:dim) :: x_phys 
    REAL (pr), DIMENSION(2,1:dim) :: x_phys_limits

    REAL (pr) :: u_max, u_min, v_max, v_min, w_max, w_min
    REAL (pr), DIMENSION(nlocal,1) :: forcing
    !REAL (pr), DIMENSION(nlocal) :: p
    REAL (pr), DIMENSION(nlocal) :: x_rndm
    REAL (pr), DIMENSION(nlocal) :: rand_array
    REAL (pr), DIMENSION(nlocal,2) :: loc_support, Dloc_support

    REAL (pr) :: r_max, PI,v_mean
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


    x_phys(:,:) = user_mapping(nlocal, t )
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
  ELSE IF (IC_restart_mode .EQ. 0) THEN
     !Set Density
     u(:,nden)              = 1.0_pr

     !Set Background Momentum
     DO i=1,dim
        u(:,nvel(i)) = 0.0_pr
     END DO


          !parameters
        u(:,nvel(1)) = 1.5_pr*(1.0_pr-x_phys(:,2)**2) !background flow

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
        !u(:,nvel(1)) = u(:,nvel(1)) + 0.085_pr*du(1,:,2)    ! %8.5 turbulence level
        !u(:,nvel(2)) = 0.085_pr*eigenfcn_real(iy_loc)*SIN(-x(:,1)) + 0.085_pr*eigenfcn_imag(iy_loc)*COS(-x(:,1))
        n_cycles = 0
        IF ( par_rank .EQ. 0 ) THEN 
           OPEN (20, FILE='SPECTRA_OS_eigenfunction_R3000.dat', STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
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
                u(:,nvel(2)) = u(:,nvel(2)) + 0.02_pr*signal(:)*SIN(- x_phys(:,1)) 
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
                u(:,nvel(2)) = u(:,nvel(2)) + 0.02_pr*signal(:)*COS(- x_phys(:,1))
        END DO
        u(:,nvel(1)) = u(:,nvel(1)) + 0.02_pr * d_signal(:)    ! %8.5 turbulence level
        IF( par_rank .EQ. 0 )CLOSE(20)
        !******** Orr - Sommerfeld Solution *************

     END IF

     !CALL add_smooth_noise( u(:,nvel(1)), nlocal, 100, 0.02_pr, 23423, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,nvel(1)), nlocal, 100, 0.02_pr, 234463, DEFINE_Z = -1.0_pr )
     !CALL add_smooth_noise( u(:,nvel(2)), nlocal, 100, 0.02_pr, 233, DEFINE_Z = 1.0_pr )
     !CALL add_smooth_noise( u(:,nvel(2)), nlocal, 100, 0.02_pr, 235173, DEFINE_Z = -1.0_pr )
     CALL add_smooth_noise( u(:,nvel(2)), nlocal, 50, 0.010_pr, 233, DEFINE_Y = 0.20_pr )
     CALL add_smooth_noise( u(:,nvel(2)), nlocal, 50, 0.010_pr, 3389, DEFINE_Y = -0.20_pr )
     IF( dim .EQ. 3 ) THEN
        CALL add_smooth_noise( u(:,nvel(3)), nlocal, 50, 0.010_pr, 3987983, DEFINE_Y = 0.20_pr )
        CALL add_smooth_noise( u(:,nvel(3)), nlocal, 50, 0.010_pr, 9234, DEFINE_Y = -0.20_pr )
     !  CALL add_smooth_noise( u(:,nvel(3)), nlocal, 100, 0.02_pr, 423, DEFINE_Z = 1.0_pr )
     !  CALL add_smooth_noise( u(:,nvel(3)), nlocal, 100, 0.02_pr, 42673, DEFINE_Z = -1.0_pr )
     END IF

     !Set Energy for constant temperature
     u(:,neng)              = 0.5_pr*SUM(u(:,nvel(1:dim))**2.0_pr, DIM=2)/u(:,nden) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst
     !u(:,neng)              =
     !u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*((1.5_pr-1.0_pr)/(xyzlimits(1,2)-xyzlimits(2,2))*(x(:,2)-xyzlimits(1,2))+1.5_pr    )  ! temperature differential
     !u(:,neng)              = 0.5_pr*u(:,nvel(1))**2.0_pr/u(:,nden) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst  !couette flow
      !add acoustic perturbation
    ! u(:,nden) = 1.0_pr +1.0e-3_pr*EXP( -LOG(2.0_pr) * ((x(:,1))**2.0_pr + SUM(x(:,2:dim)**2.0_pr,DIM=2)) / 0.004_pr )! gaussian centered on x,y = 0
    ! u(:,neng)              = u(:,neng) + 1.0e-3_pr*EXP( -LOG(2.0_pr) * ((x(:,1))**2.0_pr + SUM(x(:,2:dim)**2.0_pr,DIM=2)) / 0.004_pr )/(MW_in(Nspec)-1.0_pr)
     !Set species
     IF (Nspec>1) u(:,nspc(1)) = 0.0_pr

     DO i = 1,dim + 2
        tmp1 = MINVAL(u(:,i))
        tmp2 = MAXVAL(u(:,i))
        CALL parallel_global_sum( REALMINVAL=tmp1 )
        CALL parallel_global_sum( REALMAXVAL=tmp2 )
        IF(par_rank .EQ. 0) PRINT *, 'Initialize var', i, tmp1,tmp2
     END DO
             
     !Modify ICs for steady mean flow
     !u(:,nvel(1))       = 1.0_pr
     !u(:,neng)              = u(:,nvel(1))**2.0_pr/(2.0_pr*u(:,nden)) + u(:,nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst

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
                 IF( ABS(face(2)) == 1  ) THEN  !Left and Right - Full
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN  !Momentums
                      u(iloc(1:nloc),ie)              =  0.0_pr  !no-slip
                   ELSE IF(ie == neng) THEN
                      u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),nden)*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*Tconst !temperatures
                   END IF

                 END IF
              END IF
           END IF
        END DO
     END DO
     


     nwlt_max = nwlt
     CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
     IF(par_rank .EQ. 0 ) PRINT *, 'nwlt_max:', nwlt_max


  END IF

  !variable thresholding
  !IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
  !     CALL user_initial_conditions__VT(u, nlocal, ne_local)!, t_local, scl, scl_fltwt, iter)
  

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
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   
    INTEGER :: lowvar, highvar
 
    !shift markers for BC implementation
    denshift  = nlocal*(nden-1)
    DO i = 1,dim
       velshift(i) = nlocal*(nvel(i)-1)
    END DO
    eshift    = nlocal*(neng-1)


    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF


    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
!!$    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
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
                IF( face(2) == 1  ) THEN  !Left and Right - Full
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
                ELSE IF( face(2) == -1  ) THEN  !Left and Right - Full
                   IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   !Dirichlet conditions
                   ELSE IF(ie == nvel(1) ) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !-     u(denshift+iloc(1:nloc))   !Dirichlet conditions  - additional for couette flow
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) -0.5_pr*u(denshift+iloc(1:nloc))  - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !variable thresholding if Evolution eps is used, penalization generally uses interpolation
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC (Lu, u, du, nlocal, ne_local, jlev, meth)

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    denshift = nlocal*(nden-1)


    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF

    !if Neuman BC are used, need to call 
!!$    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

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
                IF( ABS(face(2)) == 1  ) THEN 
                 
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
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
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift, denshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  
    REAL (pr) :: p_bc
    INTEGER :: lowvar, highvar

    p_bc = 1.0_pr  !pressure defined for outflow boundary conditions

    denshift=nlocal*(nden-1)

    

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
                IF( ABS(face(2)) == 1  ) THEN              
                   IF(ie == nvel(1)) THEN
                      !IF(BC_perturb) THEN
                      !   rhs(shift+iloc(1:nloc)) =  (0.25_pr+ 0.1_pr*SIN(t))*EXP( -x(iloc(1:nloc),1)**2.0_pr/(4.0_pr/36.0_pr) - x(iloc(1:nloc),3)**2.0_pr/(4.0_pr/36.0_pr) ) 
                      !ELSE
                         rhs(shift+iloc(1:nloc)) = 0.0_pr 
                      !END IF  
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

    !variable thresholding for evolution eps
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !     CALL VT_algebraic_BC_rhs(rhs, ne_local, nlocal, jlev) 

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
     !WHERE ( SQRT( (x(:,1)- SIGN(2.5_pr/3.0_pr,x(:,2)))**2.0_pr + (ABS(x(:,2)) - 0.7_pr )**2.0_pr) <= 0.2_pr )
     !   user_chi = 1.0_pr
     !ELSEWHERE
     !   user_chi = 0.0_pr
     !END WHERE

  END FUNCTION user_chi

  FUNCTION user_mapping (nlocal, t_local )
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping

    user_mapping(:,1:dim) = x(:,1:dim)

    ! Cylindrical - 2D
    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN 
       user_mapping(:,2) = 1.0_pr * ( 0.0_pr + TANH( mesh_cluster_param * 0.5_pr * x(:,2)  ) / TANH( mesh_cluster_param / 2.0_pr ) )
    END IF

    IF( transform_dir(1) .NE. 0 &
        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
       PRINT *, 'Incorrect transform directions for channel flow.  Check transform_dir()'
       PRINT *, 'EXITING...'
       STOP
    END IF

  END FUNCTION user_mapping

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    INTEGER, PARAMETER :: meth=1

    !REAL (pr), DIMENSION(ng) :: hyper_mask
    CALL compressible_rhs ( user_rhs, u_integrated, meth) 

    !IF( do_Adp_Eps_Spatial_Evol )  THEN 
    !   CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, meth, 11, ne, 1, ne)
    !   CALL user_rhs__VT (user_rhs, u_integrated, du, d2u) ! Cf: OPTIONAL
    !END IF

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF

  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du
    REAL (pr), DIMENSION (ne,ng,dim)   :: d2u
    !REAL (pr), DIMENSION(ng) :: hyper_mask

    CALL compressible_Drhs ( user_Drhs, u__p, u_prev, meth ) 

    !IF( do_Adp_Eps_Spatial_Evol ) THEN
    !   CALL c_diff_fast(u_prev, du(ne+1:2*ne,:,:), d2u, j_lev, ng, meth, 10, ne, 1, ne)
    !   CALL c_diff_fast(u_p,    du(1:ne,:,:)     , d2u, j_lev, ng, meth, 11, ne, 1, ne)
    !   CALL user_Drhs__VT (user_Drhs, u_p, u_prev, du(1:2*ne,:,:), d2u, meth)
    !END IF

    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic(u_p,ng,user_Drhs)
    END IF

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy
    REAL (pr), DIMENSION (ng,dim)    :: du_diag, d2u_diag 
    INTEGER :: ie, shift
    !REAL (pr), DIMENSION(ng) :: hyper_mask

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )

    !IF( do_Adp_Eps_Spatial_Evol ) THEN
    !   CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth,  meth, 11) 
    !   CALL user_Drhs_diag__VT (user_Drhs_diag, du_dummy, du_diag, d2u_diag, meth)
    !END IF
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF


  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 
    !no projection for compressible flow
  END SUBROUTINE user_project

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag

    INTEGER :: i,n

    REAL(pr) :: num_nodes_added

    REAL(pr),DIMENSION(nwlt,2+dim) :: u_FWH

    !surface integration variables
    INTEGER, DIMENSION(1) :: int_var

    REAL(pr) :: integral
    REAL(pr), DIMENSION(n_var,nwlt,dim) :: du,temp
    REAL(pr), DIMENSION(dim,nwlt) :: h_arr
    REAL(pr) :: hhx, hhy, area_reconstruction,pi,circ_recon
    REAL(pr), DIMENSION(2) :: F_surf, F_chi

    CHARACTER (LEN=4) :: string,string2
    CHARACTER (LEN=60) :: sformat




    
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
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    INTEGER :: myiter
    LOGICAL :: checkit 

    CALL compressible_read_input()

    call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')
    call input_integer ('BCver',BCver,'stop','  BCver: version for BC')
    call input_integer ('ICver',ICver,'stop','  ICver: version for IC')

    call input_logical ('use_OS_IC',use_OS_IC,'stop', 'use_OS_IC: Use the Orr-Sommerfield solution from file for the IC')

    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers')

    call input_logical ('BC_perturb',BC_perturb,'stop', 'Boundary perturbation to aid transition')
    call input_logical ('IC_blasius',IC_blasius,'stop', 'pseudo-blasius BL IC')
    call input_logical ('perturb_forcing',perturb_forcing,'stop', 'volume forcing at unstable frequency')

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    filter_field = .FALSE.
    call input_logical ('filter_field',filter_field,'default', 'filter_field: pre_process stabilization of field by applying lowpass filter once')


    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')



    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )

    call input_logical ('strainratecfl',strainratecfl,'stop', 'strainratecfl: T to use mod of strain rate |S| as timescale in cfl condition')
    call input_logical ('vorticitycfl', vorticitycfl,'stop', 'vorticitycfl: T to use mod of vorticity |omega| as timescale in cfl condition')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
    IF (imask_obstacle) THEN
       !Type of obstacle
       call input_logical ('brinkman_penal',brinkman_penal,'stop','Brinkman penalization to be used')
       call input_logical ('vp',vp,'stop','volume penalization to be used')
       
       !obstacle inputs for distance function
       call input_real ('xw',xw,'stop', 'wedge apex')
       call input_real ('wa',wa,'stop', 'wedge angle (degree)')
       call input_real ('xsp',xsp,'stop', 'sphere center x')
       call input_real ('ysp',ysp,'stop', 'sphere center y')
       call input_real ('rsp',rsp,'stop', 'sphere radius')
       
       call input_real ('xwall',xwall,'stop', 'wall position')
       
       ! multiple spheres parameters
       call input_integer ('Nsp',Nsp,'stop', 'Number of spheres')
       IF (.NOT. ALLOCATED(xsps)) ALLOCATE(xsps(Nsp))
       IF (.NOT. ALLOCATED(ysps)) ALLOCATE(ysps(Nsp))
       IF (.NOT. ALLOCATED(rsps)) ALLOCATE(rsps(Nsp))
       call input_real_vector ('xsps',xsps(1:Nsp),Nsp,'stop', 'sphere centers x')
       call input_real_vector ('ysps',ysps(1:Nsp),Nsp,'stop', 'sphere centers y')
       call input_real_vector ('rsps',rsps(1:Nsp),Nsp,'stop', 'spheres radii')

       smooth_dist = .FALSE. ! default value
       call input_logical ('smooth_dist',smooth_dist,'default','T smoothes distance function prior finding the normal')
    
       deltadel_loc = 1.0_pr
       call input_real ('deltadel_loc',deltadel_loc,'default', 'sets final diffusion thickness using spatial resolution (dx, dy, or dz), number of points across final thickness')


       !brinkman parameters
       call input_real ('eta_b',eta_b,'stop',' penalization parameter') !also for volume penalization
       call input_real ('eta_c',eta_c,'stop',' penalization parameter for adiabatic conditions') !also for volume penalization
       
       call input_real ('porosity',porosity,'stop',' porosity for brinkman')



       !eric's support parameters
       call input_integer ('delta_pts',delta_pts,'stop', 'Number of points to transition from convection to diffusion')
       call input_integer ('IB_pts',IB_pts,'stop', 'Number of points (distance) for convection inside of the immersed boundary')
       !Nurlybek's support parameters
       call input_real ('delta_conv',delta_conv,'stop', 'transition thickness of the convective penalization zone')
       call input_real ('delta_diff',delta_diff,'stop', 'transition thickness of the diffusion penalization zone')
       call input_real ('shift_conv',shift_conv,'stop', 'thickness when convections is off')
       call input_real ('shift_diff',shift_diff,'stop', 'thickness of the diffusion is on')

       call input_real ('visc_factor_n',visc_factor_n,'stop','visc_factor_n: multiplier on numerical viscosity for penalization stability on neumann terms')
       call input_real ('visc_factor_d',visc_factor_d,'stop','visc_factor_d: multiplier on numerical viscosity for penalization stability on dirichlet terms')
    END IF
 
    ! ERIC: how to define the body forcing?
    gr_in(:) = 0.0_pr  !g's by species, then dimension
    !IF (GRAV) gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
    grav_coeff_hist = grav_coeff
    Re_bulk_hist = Re
    Re_tau_hist = Re_tau_target 
    
     IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))

     IF (NOT(ALLOCATED(Y0top))) ALLOCATE(Y0top(1:Nspec))
     IF (NOT(ALLOCATED(Y0bot))) ALLOCATE(Y0bot(1:Nspec))
     IF (NOT(ALLOCATED(rhoYtopBC))) ALLOCATE(rhoYtopBC(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYbotBC))) ALLOCATE(rhoYbotBC(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYtop))) ALLOCATE(rhoYtop(1:Nspecm))
     IF (NOT(ALLOCATED(rhoYbot))) ALLOCATE(rhoYbot(1:Nspecm))

     !pi=4.0_pr*ATAN(1.0_pr)
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)

    !variable thresholding
    !CALL user_read_input__VT
    !IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) nu = 1.0_pr/Re   ! to be used as timescale for eps_forcing

    !CALL SGS_compressible_read_input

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
    USE penalization
    USE curvilinear 
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm,2)) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU


    REAL (pr), DIMENSION(nwlt) :: a_wall
    INTEGER :: face_type, nloc, wlt_type, k, j_df
    INTEGER :: ie, i_bnd
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    INTEGER, DIMENSION(nwlt)  :: iloc
    REAL (pr) :: a_total, rho_wav, rho_m, volume_total, vel_bulk
    REAL (pr), DIMENSION(2) :: tau_wall
    INTEGER,   DIMENSION(2) :: pts_total
    REAL (pr), DIMENSION(nwlt,dim) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v
    INTEGER :: j_wall    !minimum j_level at the wall

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.
 
    IF (saveUtil) u(:,n_util) = 0.0_pr  ! dummy field 
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) u(:,nmap(1:dim)) = user_mapping(nwlt, t )

    IF(flag .EQ. 1) THEN
    !Wall averaging:

    j_wall = j_mn
    IF(additional_planes_active) j_wall = j_additional_planes

    DO i = 1,dim
       v(:,i) = u(:,nvel(i))/u(:,nden)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    !IF(MOD(it,21)==0   ) THEN
    IF(.TRUE.   ) THEN
       tau_wall(:)     = 0.0_pr
       a_total         = 0.0_pr
       pts_total(:)    = 0
       rho_wav         = 0.0_pr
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
                            rho_wav      = rho_wav + u(i_bnd,nden) 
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
                            rho_wav      = rho_wav + u(i_bnd,nden) 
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
       rho_m        = SUM(u(:,nden)*dA)
       volume_total = SUM(dA)
       !vel_bulk     = SUM(SQRT(SUM( u(:,nvel(1:dim))**2.0_pr, DIM=2)/u(:,nden)**2.0_pr)*dA)
       vel_bulk     =  SUM(u(:,nvel(1))/u(:,nden)*dA) 
   
       !PRINT *, 'summing on proc', par_rank
       !sum across processors
       CALL parallel_vector_sum(REAL    = tau_wall(1:2), LENGTH = 2  )
       CALL parallel_global_sum(REAL    = rho_wav                    )   
       CALL parallel_global_sum(REAL    = rho_m                      )   
       CALL parallel_global_sum(REAL    = volume_total               )   
       CALL parallel_global_sum(REAL    = vel_bulk                   )   
       CALL parallel_vector_sum(INTEGER = pts_total(1:2), LENGTH = 2 )  !equal sized area samples
       CALL parallel_global_sum(REAL    = a_total                    )    !area_check

       !SANITY CHECK
       IF(pts_total(1) .NE. pts_total(2) .AND. par_rank ==0) THEN
          PRINT *, 'WARNING: Total points on top and bottom walls do not agree', pts_total(1), pts_total(2)
       END IF

       !Wall averaging
       tau_wall(1:2) = tau_wall(1:2)/REAL(pts_total(1:2),pr)
       rho_wav       = rho_wav/REAL( SUM(pts_total)  ,pr) 
       Re_tau        = SQRT(rho_wav * (tau_wall(1)-tau_wall(2))/2.0_pr * Re)

       !Bulk Averaging
       rho_m    = rho_m/volume_total
       vel_bulk = vel_bulk/volume_total

 
        !Temporal averaging
       !wall
       Re_tau_hist(MOD(it,20)+1)     = Re_tau
       !bulk
       Re_bulk_hist(MOD(it,20)+1)    = vel_bulk*Re 
       Re_bulk                        = vel_bulk*Re 
       !grav_coeff_hist(MOD(it,20)+1) = !Re_tau_target**2.0_pr/Re**2.0_pr/rho_m/rho_wav !with target of Re_tau = 200
       !grav_coeff_hist(MOD(it,20)+1) = !grav_coeff_hist(MOD(it,20)+1)*(5.0_pr*(Re_tau_target-Re_tau)/Re_tau_target + 1.2_pr) !adaptive forcing to hasten convergence
       !IF(Re_bulk .GT. 2.0_pr*Re) grav_coeff_hist(MOD(it,20)+1) = grav_coeff/2.0_pr  !upper limiter to avoid high Re during transition
       !grav_coeff = SUM(grav_coeff_hist)/20.0_pr
       
       !grav_coeff = grav_coeff + 0.01_pr*grav_coeff*(Re_tau_target-Re_tau)/Re_tau_target

       IF ( dynamic_gravity ) THEN
          grav_coeff = grav_coeff*(1.0_pr + (1.0 - vel_bulk)*0.03_pr)  !0.01 means it will take 100 steps to adjust F by % delta in target velocity
          grav_coeff = MIN(0.02_pr,MAX(grav_coeff,0.0_pr)) !limiting in case timescale of grav_coeff is too much faster than vel_bulk

          grav_coeff_hist(MOD(it,20)+1) = grav_coeff 
       END IF
  
         IF (GRAV) gr_in(1:Nspec) = -grav_coeff  !sign change for forcing in the positive x-direction
         !IF (GRAV) gr_in(1+Nspec:Nspec*2) = 0.05_pr  !laterla forcing to re-energize the boundary layer

         IF(par_rank == 0) THEN 
             PRINT *, '*********************************************************'
             PRINT *, 'WALL PTS (TOP)', pts_total(2),               'WALL AREA       ', a_total
            ! PRINT *, 'DEN WAV       ', rho_wav,                    'TAU WAV         ', (tau_wall(2)-tau_wall(1))/2.0_pr 
            ! PRINT *, 'TAU WAV(1)    ', tau_wall(1),                'TAU WAV (2)     ', tau_wall(2) 
             PRINT *, 'VOLUME        ', volume_total,               'RHO_M           ', rho_m
             PRINT *, 'Re_m (tmp avg)', SUM(Re_bulk_hist)/20.0_pr, 'Re_tau (tmp avg)', SUM(Re_tau_hist)/20.0_pr
             PRINT *, 'Re_m          ', Re_bulk,                    'Re_tau          ', Re_tau
             PRINT *, 'Grav_coeff    ', grav_coeff,                 'Bulk Vel        ', vel_bulk 
             PRINT *,'**********************************************************'
            
             IF(header_flag) THEN
                OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
                WRITE(431,  ADVANCE='YES', FMT='( a )' ) &
                  '%t      Re_bulk             Re_tau           vel_bulk'
                header_flag = .FALSE.
             END IF 

             OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_wall.stat', STATUS = 'OLD', form="FORMATTED", POSITION="APPEND")
             WRITE(431,'(4(E20.12))') t, Re_bulk, Re_tau, vel_bulk 
          END IF
       END IF
       Re_bulk    = SUM(Re_bulk_hist   )/20.0_pr
       Re_tau     = SUM(Re_tau_hist    )/20.0_pr
    END IF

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
             cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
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
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       CALL compressible_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE curvilinear
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
    INTEGER                    :: i, imap, idim
    REAL (pr)                  :: flor
    REAL (pr), DIMENSION(nwlt,dim) :: cfl, cfl_conv, cfl_acou, visc_timescale
    REAL (pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: S_ij 
    REAL (pr), DIMENSION(nwlt)     :: Smod 
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr)                  :: min_h
    REAL (pr), DIMENSION(nwlt) :: gam, sos
    INTEGER :: l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt
    REAL (pr) :: min_w, max_w
    REAL (pr) :: viscStability, inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)

    ! Strain rate timescale
    cfl_vortex = 1.0e-12_pr 
    IF( strainrateCFL .OR. vorticityCFL ) THEN
       DO idim = 1,dim
          v(:,idim) = ulocal(:,nvel(idim)) / ulocal(:,nden)
       END DO
       CALL calc_inv_vortex_timescales( v, nwlt, inv_vortex_timescale ) 
       cfl_vortex = inv_vortex_timescale * dt  

       CALL parallel_global_sum( REALMAXVAL=cfl_vortex )
       cfl_out = MAX( cfl_vortex, cfl_out )
    END IF



    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,nvel(3))/ulocal(:,nden))
       max_w = MAXVAL(ulocal(:,nvel(3))/ulocal(:,nden))
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
       PRINT *, 'CFLvortex = ', cfl_vortex
       !PRINT *, 'BL pts = ', 1.0_pr/((Re)**0.5_pr*min_h)
       !PRINT *, 'Re_tau = ', Re_tau
       IF(dim .EQ.3)PRINT *, 'min/max w = ',min_w, max_w
       PRINT *, '**********************************************************'
       
    END IF
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc
  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    !user_sound_speed(:) = SQRT( gamm(1)*(gamm(1)-1.0_pr)*(u(:,neng)-0.5_pr*SUM(u(:,nvel(1:dim))**2,DIM=2)/u(:,nden))) ! pressure
    !PRINT *, "c = ", MINVAL(user_sound_speed), MAXVAL(user_sound_speed), "nden = ", nden, MINVAL(u(:, nden)), MAXVAL(u(:, nden))

    gam(:) = cp_in(Nspec)
    user_sound_speed(:) = SQRT(gam(:)*(gam(:)-1.0_pr)*(u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/u(:,nden))! spd of snd = sqrt(gamma p/rho)

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE

    ! Random noise
    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    INTEGER, SAVE :: add_noise=.TRUE.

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
!        u(:,nvel(3)) = 0.01_pr*(rand_array - 0.5_pr)
    
!        add_noise = .FALSE.
!     END IF


    !IF(par_rank ==0) PRINT *, 'user_pre_process'

    IF ( filter_field .AND. filter_field_flag ) THEN
       IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING FIELD FOR STABILIZATION'
       rho_m_before        = SUM(u(:,nden)*dA)
       u_tmp(1:nwlt,1:n_integrated) = u(1:nwlt,1:n_integrated)
       CALL local_lowpass_filt( u_tmp(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
             lowpassfilt_support, lowpass_filt_type, tensorial_filt)
       u(1:nwlt,1:n_integrated) = 0.75_pr*u(1:nwlt,1:n_integrated) + 0.25_pr*u_tmp(1:nwlt,1:n_integrated) ! To avoid zero coefficients
       ! maintain total mass
       rho_m_after        = SUM(u(:,nden)*dA)
       CALL parallel_global_sum(REAL    = rho_m_before   )   
       CALL parallel_global_sum(REAL    = rho_m_after    )   
       u(:,nden) = u(:,nden) * rho_m_before / rho_m_after

       filter_field_flag = .FALSE.
    END IF  
    !IF(compressible_SCALES ) CALL SGS_compressible_pre_process(u(:,1:n_integrated),n_integrated,nwlt)
    !IF(compressible_SCALES .AND. .NOT.( first_skip ) .AND. it > 0) THEN 
    !!!!!IF(compressible_SCALES ) THEN 
    !   cv_loc = (cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)
    !   !calculate mu (dynamic) 
    !   !Pressure    = (u(:,neng)-0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2,DIM=2)/u(:,nden))/( cp_in(Nspec) /(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)-1.0_pr) 
    !   !Temperature = u(:,nprs)/(1.0_pr/MW_in(Nspec)/Ma**2.0_pr)/u(:,nden)  !Temperature
    !   Temperature = (u(:,neng) - 0.5_pr*SUM(u(:,nvel(1):nvel(dim))**2.0_pr,DIM=2)/u(:,nden)) /cv_loc /u(:,nden) !Temperature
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
    IMPLICIT NONE

    CALL compressible_post_process() 
    !IF(compressible_SCALES .AND. it > 0) CALL SGS_compressible_post_process(u(:,1:n_integrated),n_integrated,nwlt)

    !variable thresholding
    !IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
    !CALL user_post_process__VT(n_var_SGSD)    ! n_var_ExtraAdpt_Der    ! n_var_Epsilon   ! n_var_RSGSD         ! Cf: OPTIONAL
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
    
    REAL (pr), PARAMETER :: PI = 3.14159265358979323846    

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

  SUBROUTINE calc_inv_vortex_timescales( velocity, nlocal, inv_vortex_timescale )
    USE vector_util_mod
    IMPLICIT NONE
    INTEGER,                        INTENT(IN)  :: nlocal
    REAL (pr), DIMENSION(nlocal,dim), INTENT(IN)  :: velocity
    REAL (pr),                      INTENT(OUT) :: inv_vortex_timescale

    REAL (pr), DIMENSION ( dim, 1:nlocal, dim ) ::du, d2u
    REAL (pr), DIMENSION ( 1:nlocal )           :: smod, wmod
    INTEGER, PARAMETER                          :: meth=1 ! used meth=1 to match calc_vort()

    ! Default to very low value, indicates very slow/long timescale
    inv_vortex_timescale = 1.0e-12_pr

    IF ( strainrateCFL .OR. vorticityCFL ) THEN
       ! dui/dxj
       CALL c_diff_fast ( velocity, du, d2u, j_lev, nlocal ,meth, 10, dim, 1, dim)  

       IF ( strainrateCFL ) THEN
          CALL modSij_velgrad( du, nlocal, smod, .TRUE. )
          inv_vortex_timescale = MAX( inv_vortex_timescale, MAXVAL(smod) )
       END IF
       IF ( vorticityCFL ) THEN
          CALL cal_magvort_velgrad ( du, wmod, nlocal)
          inv_vortex_timescale = MAX( inv_vortex_timescale, MAXVAL(wmod) )
       END IF
    END IF

  END SUBROUTINE calc_inv_vortex_timescales


END MODULE user_case
