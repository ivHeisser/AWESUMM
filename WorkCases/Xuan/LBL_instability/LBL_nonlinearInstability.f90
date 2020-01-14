!!$!****************************************************************************
!!$!* Module for modelling Compressible Boundary Layer equations *
!!$!*  -Only valid for single species 10/30/2017                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
 !-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
#define TREE_NODE_POINTER_STYLE_C
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
#define TREE_NODE_POINTER_STYLE_F
#else
#error Please define correct TREE_VERSION
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!

MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE wavelet_filters_localbox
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
  USE freundBC 
  USE compressible_mean_vars 
  USE VT                      ! Spatial Adaptive Epsilon

  !
  ! case specific variables
  !
  REAL (pr), PROTECTED :: Re, Pra, Sc, Fr, Ma

  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Lxyz
  INTEGER :: n_var_pressure  ! start of pressure in u array
  INTEGER :: nmsk,n_util
  LOGICAL ::  saveUtil  !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: modczn

  REAL (pr) :: grav_coeff
  LOGICAL :: dynamic_gravity
  REAL (pr), DIMENSION(20) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist    !vectors with spatially averaged values for the previous 1000 steps
  REAL (pr) :: Re_tau, Re_bulk, Re_tau_target                                                !spatio-temporal averaged values

  INTEGER :: correct_thermo = -1

  LOGICAL :: use_OS_IC 

  REAL (pr) :: mesh_cluster_param 
  REAL (pr) :: height

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field

  LOGICAL :: saveCf
  INTEGER :: n_cf    = 0                 ! location of Cf field in u array (acutally surface field - only non-zero at walls)
  INTEGER :: n_yPlus = 0                 ! location of y_plus field in u array (acutally surface field - only non-zero at walls)
  INTEGER :: n_cf_avg, n_yPlus_avg 

  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: h_phys ! grid spacing in the physical domain

  REAL (pr), PRIVATE :: momScaleU=1.0_pr, momScaleV = 1.0_pr, momScaleW = 1.0_pr
  LOGICAL, PRIVATE :: adapt_mom_vary = .FALSE.

  LOGICAL, PROTECTED :: mom_Avg_vary = 0, mom_flt_vary = 0, mom_init_vary = 0
  REAL (pr), PRIVATE :: mom_Avg_ScaleU = 1.0_pr, mom_Avg_ScaleV = 1.0_pr, mom_Avg_ScaleW = 1.0_pr
  REAL (pr), PRIVATE :: mom_flt_ScaleU = 1.0_pr, mom_flt_ScaleV = 1.0_pr, mom_flt_ScaleW = 1.0_pr
  REAL (pr), PRIVATE :: mom_init_ScaleU = 1.0_pr, mom_init_ScaleV = 1.0_pr, mom_init_ScaleW = 1.0_pr

 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  REAL (pr) :: Ma_inp    != 1.60_pr !.299979_pr
  REAL (pr) :: gamma_inp != 1.4_pr
  REAL (pr) :: Rel0_inp  != 450.00_pr !460.00_pr
  REAL (pr) :: eta_inlet
  REAL (pr) :: t0_perturb    != 0.0_pr
  REAL (pr) :: perturb_amp, &!= 0.0001_pr, &
               perturb_freq  != 0.0385876_pr   !450 Hz converted to non dim variables for angular speed
  REAL (pr), DIMENSION(82) ::temp_image,temp_real
  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: inflow_aux
  REAL (pr), DIMENSION(:), ALLOCATABLE :: local_scl
  !REAL (pr), DIMENSION(82,5) :: Fpert
  !REAL (pr), DIMENSION(82,5) :: Ipert
  REAL (pr), DIMENSION(909,4) :: Finp
  LOGICAL :: tvInflow= .FALSE.,adapt_BL_solution=.FALSE., IC_with_Avg = .FALSE., use_mean_freund = .FALSE.,pressure_correction=.FALSE.,inflow_mean = .TRUE.
  LOGICAL :: wlt_filtering=.FALSE.,enforce_BL_inflow=.FALSE.,IC_with_TS=.FALSE.,modified_inflow_TS=.FALSE. !time varying inflow
  LOGICAL :: blasius_mean = .FALSE., outflow_pressure_mean = .FALSE., Su_Bl_flag = .FALSE.
  REAL (pr), DIMENSION(2,3) :: x_phys_limits
  REAL (pr) :: den_BL_scale = 1.0_pr,U_BL_scale = 1.0_pr,V_BL_scale = 1.0_pr!!0.9999952482_pr !0.999999_pr!1.000_pr!!0.9996_pr
  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: p_corrected
  INTEGER, PROTECTED :: n_BL_den = 0, n_BL_y = 0
  INTEGER, ALLOCATABLE, PROTECTED :: n_BL_vel(:)     ! Momentum vector
  REAL (pr),DIMENSION(:), ALLOCATABLE :: T_wall
  REAL (pr) :: T_recover !! the recovery wall temeprature: calculate it in user_preprocess
  INTEGER :: j_filtBL
  REAL (pr) :: eps_filt, su_bl_center = 0.0_pr, sigma_inp = 0.0_pr,su_bl_halfwidth
  REAL (pr), DIMENSION(:), ALLOCATABLE :: uwall
  !REAL (pr), DIMENSION(:,:), ALLOCATABLE :: BL_fields
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  INTEGER :: n_den_init, n_eng_init, n_var_MT_init
  INTEGER, ALLOCATABLE :: n_mom_init(:)

  LOGICAL :: inflow_LODI, inflow_NS, inflow_BL, init_NS, init_BL, NeumannOut


CONTAINS

  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp
    INTEGER :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low
    
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Compressible Boundary Layer flow '
       PRINT *, '*****************************************************'
    END IF
    
    ! Set up compressible equation variables 
    CALL compressible_setup_pde
    CALL compressible_setup_mean
    
    IF ( saveUtil) THEN 
       CALL register_var( 'Utility',       integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF (inflow_BL) THEN
    ! Blasius Density
      CALL register_var( 'Blasius_rho',  integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )

    ! Blasius Velocity
      CALL register_var( 'Blasius_U',  integrated=.FALSE.,  adapt=(/.TRUE., .TRUE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
      CALL register_var( 'Blasius_V',  integrated=.FALSE.,  adapt=(/.TRUE., .TRUE./),   interpolate=(/.TRUE.,.TRUE./), &  
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE. )
    END IF

    IF (inflow_NS) THEN
        CALL register_var( 'Density_rho_init', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        CALL register_var( 'X_Momentum_init',  integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        IF (dim .GE. 2) CALL register_var( 'Y_Momentum_init', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        IF (dim .GE. 3) CALL register_var( 'Z_Momentum_init', integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
        CALL register_var( 'E_total_init',     integrated=.FALSE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./),   exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
    END IF

    IF (saveCf) THEN 
      CALL register_var( 'Cf', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      CALL register_var( 'Yplus', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      IF (saveReyAvgInt) THEN 
         CALL register_var( 'Cf_AVG', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
                      exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
        CALL register_var( 'Yplus_AVG', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), &
                             exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.NOT.restart_ReyAvg )
      END IF
    END IF

    !Use variable thresholding
    CALL setup_VT

    CALL setup_mapping() 
    CALL finalize_setup_VT
    scaleCoeff = 1.0_pr
    
    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean

    n_util = get_index('Utility') 

    IF (ALLOCATED(n_BL_vel)) DEALLOCATE(n_BL_vel)
    ALLOCATE(n_BL_vel(2))

    n_BL_den                   = get_index('Blasius_rho') 
    n_BL_vel(1)                = get_index('Blasius_U') 
    IF( dim .GE. 2 )n_BL_vel(2)= get_index('Blasius_V') 

    n_den_init = get_index('Density_rho_init')
    IF (ALLOCATED(n_mom_init)) DEALLOCATE(n_mom_init)
    ALLOCATE( n_mom_init(dim) )
    n_mom_init(1)                  = get_index('X_Momentum_init') 
    IF( dim .GE. 2 )n_mom_init(2)  = get_index('Y_Momentum_init') 
    IF( dim .GE. 3 )n_mom_init(3)  = get_index('Z_Momentum_init') 
    n_eng_init = get_index('E_total_init')

    IF (saveCf) THEN 
       n_cf = get_index('Cf           ' )
       n_yPlus = get_index('Yplus           ' )
       IF ( saveReyAvgInt ) THEN
          n_cf_avg = get_index('Cf_AVG')
          n_yPlus_avg = get_index('Yplus_AVG')
       END IF
    END IF
    

    IF (adaptmom .GT. 0 .AND. adapt_mom_vary) THEN
       IF (adaptmom .AND. dim >= 1) scaleCoeff(n_mom(1))    = momScaleU
       IF (adaptmom .AND. dim >= 2) scaleCoeff(n_mom(2))    = momScaleV
       IF (adaptmom .AND. dim >  2) scaleCoeff(n_mom(dim))  = momScaleW
    END IF

    IF (adaptmom_avg .GT. 0 .AND. mom_Avg_vary) THEN
       scaleCoeff(n_mom_avg(1))    = mom_Avg_ScaleU
       IF (dim .GE. 2) scaleCoeff(n_mom_avg(2))      = mom_Avg_ScaleV
       IF (dim .GT. 2) scaleCoeff(n_mom_avg(dim))    = mom_Avg_ScaleW
    END IF

    IF (adaptmom_flt .GT. 0 .AND. mom_flt_vary) THEN
       scaleCoeff(n_mom_flt(1))    = mom_flt_ScaleU
       IF (dim .GE. 2) scaleCoeff(n_mom_flt(2))      = mom_flt_ScaleV
       IF (dim .GT. 2) scaleCoeff(n_mom_flt(dim))    = mom_flt_ScaleW
    END IF

    IF (inflow_NS .AND. mom_init_vary) THEN
       scaleCoeff(n_mom_init(1))    = mom_init_ScaleU
       IF (dim .GE. 2) scaleCoeff(n_mom_init(2))      = mom_init_ScaleV
       IF (dim .GT. 2) scaleCoeff(n_mom_init(dim))    = mom_init_ScaleW
    END IF

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
       n_var_mom_hyper(1:dim) = n_mom(1:dim)
       n_var_den_hyper = n_den
    END IF
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       n_var_hyper(n_mom(1:dim)) = .TRUE.
       n_var_hyper(n_eng) = .TRUE.
       IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved
       
       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
       n_var_hyper_active = .TRUE.
       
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
    

!!$!================ Assymetry is put here to ensure that the same assymery is used all the time whetehr curvilinbear module is used or not
!!$
!!$     !**************** Predefine maximum assymetry allowed
!!$     !***********************************
!!$     CALL set_max_assymetry   ! from wlt_vars module
!!$
!!$     nd_assym_high        = 1 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
!!$     nd_assym_bnd_high    = 2 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
!!$     nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high
!!$     nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 ! Nd2_assym_bnd_high                                %
!!$     nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low
!!$     nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low
!!$     nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low
!!$     nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low
!!$     !**********************************************************************************
!!$
!!$     nd_assym = (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
!!$     nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/)
!!$     nd2_assym = (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
!!$     nd2_assym_bnd = (/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/)
!!$
!!$     DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
!!$       n_assym_prdct(:,i)     = 1 !  N_assym_prdct for regualr wavelet transform       %
!!$       n_assym_prdct_bnd(:,i) = 2 !  N_assym_prdct_bnd for regualr wavelet transform   %
!!$       n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
!!$       n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
!!$     END DO

  END SUBROUTINE  user_setup_pde
  

! Set the exact solution for comparison to the simulated solution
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
    USE db_tree
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j, idim, l, ie, ii, k, io, proc
    INTEGER :: iseedsize, jx, jy, jz, sprt
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION(nlocal,dim) :: x_phys 
    !REAL (pr), DIMENSION(2,dim) :: x_phys_limits

    REAL (pr) :: u_max, u_min, v_max, v_min, w_max, w_min
    REAL (pr), DIMENSION(nlocal,1) :: forcing
    REAL (pr), DIMENSION(nlocal) :: p
    REAL (pr), DIMENSION(nlocal) :: x_rndm
    REAL (pr), DIMENSION(nlocal) :: rand_array
    REAL (pr), DIMENSION(nlocal,2) :: loc_support, Dloc_support

    REAL (pr) :: r_max, PI,v_mean
    REAL (pr) :: fourier_coeff1, fourier_coeff2,fourier_coeff3,L_x, L_y, L_z, x_mid, y_mid, z_mid
    REAL (pr) :: a_rndm, b_rndm, c_rndm
    REAL (pr) :: y_pos, width
    !REAL (pr), DIMENSION(nlocal) :: u_r
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed

    REAL (pr) :: tmp1, tmp2 
    REAL (pr) :: d_thick, delta_trans 
    INTEGER :: nwlt_total, nwlt_max

    INTEGER :: n_cycles
    REAL (pr) :: phase_loc
    REAL (pr), DIMENSION(18) :: fourier_coeffs 
    REAL (pr), DIMENSION(nlocal) :: signal, d_signal
    REAL (pr) :: volume_total

!!$$$$$$$$$$$ Related to the BL problem only

    REAL (pr), DIMENSION(nlocal) :: eta_temp,tmp_rho
    !REAL (pr), DIMENSION(81) :: lociy, p_r, u_r, v_r, T_r,temp_imag
    INTEGER :: jj,iii
    REAL (pr) :: lambda0,lambda1,lambda2,lambda3,lambda4,tmpMaxval,tmpxphys,edge_shift,maxval_v
    REAL (pr) :: Coef_tot0,Coef_tot1,Coef_tot2,Coef_tot3,Coef_tot4
!!$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$

    LOGICAL, SAVE :: init_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: xx_phys ! 2D external coords w/ number of grid points equals to nxyz(1:2) at j_mx. 
    INTEGER, SAVE :: nxyz_j_mx(1:2)
    INTEGER :: nxyz0(1:2), ixyz(dim), step, inwlt(1), n_int_soln
    INTEGER              :: j_df, wlt_type 

#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    volume_total = SUM(dA)
    CALL parallel_global_sum(REAL = volume_total)   
    IF(par_rank .EQ. 0) PRINT *, 'INITIAL CONDITIONS VOLUME: ', volume_total
       
    x_phys(:,:) = user_mapping(x, nlocal, t)
    
    DO idim = 1,dim
       x_phys_limits(1,idim) = MINVAL( x_phys(:,idim) )
       x_phys_limits(2,idim) = MAXVAL( x_phys(:,idim) )
       CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
       CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
       IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', x_phys_limits(1,idim), 'max = ',x_phys_limits(2,idim)      
    END DO

    IF(init_flag) THEN
       !IF ( par_rank .EQ. 0 ) THEN
       OPEN (251, FILE='inflow.dat')
           DO ii = 1,909
              READ(251,*)  Finp(ii,1),Finp(ii,2),Finp(ii,3),Finp(ii,4) !! 1-y 2-u 3-v 4-T
              !WRITE(*,*) Finp(ii,1) 
           END DO
       CLOSE(251)
       !END IF
    END IF

       !OPEN (31, FILE='high_res_blasius.dat')
       !DO i = 1,2261
       !   READ(31,*)  Finp(i,1),Finp(i,2),Finp(i,3),Finp(i,4) !! 1-y 2-u 3-v 5-T
       !END DO
       !CLOSE(31)

 !!!!!!!!!! ************************** FRESH START for BL problem ******************* !!!!!!!!!!!!!!!!!!
      IF (IC_restart_mode .EQ. 0 ) THEN !in the case of restart

        IF ( inflow_NS ) THEN 

          IF (dim .EQ. 3) THEN
            n_int_soln = n_integrated - 1
          ELSE IF (dim .EQ. 2) THEN
            n_int_soln = n_integrated
          END IF

          IF (init_flag) THEN
             nxyz_j_mx(1:2) = mxyz(1:2)*2**(j_mx-1)
             ALLOCATE(xx_phys((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)),n_int_soln))
             xx_phys=0.0_pr

             IF (par_rank .EQ. 0) THEN 
                OPEN(537, FILE='solutions_2d.dat', STATUS='OLD', FORM='UNFORMATTED', READONLY, POSITION='REWIND', IOSTAT=io)
                IF (io /= 0) THEN
                   print *, 'io = ', io
                   CALL error( 'Error occurs when opening coords_2d.dat' ) 
                END IF
                READ(537) nxyz0(1:2)
                print *, 'Reading 2D solutions ...'
                print *, 'nxyz0(1:2): ', nxyz0(1:2), 'nxyz(1:2)+1-prd(1:2) at j_mx: ', nxyz_j_mx(1:2)+1-prd(1:2)
                IF (nxyz0(1)/=(nxyz_j_mx(1)+1-prd(1)) .OR. nxyz0(2)/=(nxyz_j_mx(2)+1-prd(2))) &
                      CALL error( 'Number of external grid points should be consistent with nxyz(j_mx).' )

                print *, 'n_int_soln ', n_int_soln
                DO ie = 1,n_int_soln
                  READ(537)((xx_phys(i+(nxyz_j_mx(1)+1-prd(1))*(j-1),ie),i=1,(nxyz_j_mx(1)+1-prd(1))),j=1,(nxyz_j_mx(2)+1-prd(2)))
                END DO
                CLOSE(537, STATUS='KEEP')

             END IF
             DO ie = 1,n_int_soln
               CALL parallel_vector_sum( REAL = xx_phys(1:((nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2))),ie), LENGTH = (nxyz_j_mx(1)+1-prd(1))*(nxyz_j_mx(2)+1-prd(2)) )
             END DO

          END IF !init_flag

          DO proc = par_rank, par_rank !0, par_size-1
             DO j = 1, j_mx
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO face_type = 0, 3**dim - 1
                      CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                      IF(ii > 0) THEN

                         DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                            u(i,n_den_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                            u(i,n_mom_init(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                            IF (dim .EQ. 3) u(i,n_mom_init(3))   = 0.0_pr 
                            u(i,n_eng_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                            CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                            c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                            i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                            u(i,n_den_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),1) !ixyz are in j_mx units!
                            u(i,n_mom_init(1:2)) = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),2:3) 
                            IF (dim .EQ. 3) u(i,n_mom_init(3))   = 0.0_pr 
                            u(i,n_eng_init)      = xx_phys((ixyz(1)+1)+(nxyz_j_mx(1)+1-prd(1))*(ixyz(2)),4) 
                            CALL DB_get_next_type_level_node (c_pointer)
#endif
                         END DO

                      END IF
                   END DO
                END DO
             END DO
          END DO

          IF (init_NS) THEN
            !Save initial fields, usually solutions from external computations
            !Then they can be used as Freund target fields for the inflow.
            u(:,n_den) =    u(:,n_den_init)
            DO i=1,dim
            u(:,n_mom(i)) = u(:,n_mom_init(i))
            END DO
            u(:,n_eng) =    u(:,n_eng_init)
          END IF ! init_NS

        END IF ! inflow_NS


        IF ( inflow_BL ) THEN 

          maxval_v = MAXVAL(Finp(:,3))
          CALL parallel_global_sum( REALMAXVAL=maxval_v )
          IF(par_rank .EQ. 0) PRINT *, 'maxval_v', maxval_v

          !! Similarity solution for boundary layer   
          DO jj=1,nlocal
             
             !! Fix for the intel freund non-F BC
             tmpxphys = x_phys(jj,1)             
             !IF (tmpxphys .LE. 0.0_pr) tmpxphys = 0.0_pr
             edge_shift  = Rel0_inp**2/Re !! x0/delta* or the initial non-dim streamwise location        
             
             eta_temp(jj) = SQRT(Re)*x_phys(jj,2)/SQRT(tmpxphys + edge_shift)
             !eta_temp(jj) = 1.76075028666_pr*x_phys(jj,2)/SQRT(1.0_pr + tmpxphys/edge_shift)
             
             !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)  
             IF (eta_temp(jj) .LE. 20.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
                !DO ii=3,2259   
	         DO ii=3,907
                   IF (eta_temp(jj) > Finp(ii-1,1) .AND. eta_temp(jj) < Finp(ii,1)) THEN !!! other points
                      
                      Coef_tot0 = (Finp(ii-2,1) - Finp(ii-1  ,1))*(Finp(ii-2,1) - Finp(ii  ,1))*(Finp(ii-2,1) - Finp(ii+1,1))*(Finp(ii-2,1) - Finp(ii+2,1));
                      Coef_tot1 = (Finp(ii-1,1) - Finp(ii-2  ,1))*(Finp(ii-1,1) - Finp(ii  ,1))*(Finp(ii-1,1) - Finp(ii+1,1))*(Finp(ii-1,1) - Finp(ii+2,1));
                      Coef_tot2 = (Finp(ii  ,1) - Finp(ii-2  ,1))*(Finp(ii,1  ) - Finp(ii-1,1))*(Finp(ii,1  ) - Finp(ii+1,1))*(Finp(ii  ,1) - Finp(ii+2,1));
                      Coef_tot3 = (Finp(ii+1,1) - Finp(ii-2  ,1))*(Finp(ii+1,1) - Finp(ii-1,1))*(Finp(ii+1,1) - Finp(ii  ,1))*(Finp(ii+1,1) - Finp(ii+2,1));
                      Coef_tot4 = (Finp(ii+2,1) - Finp(ii-2  ,1))*(Finp(ii+2,1) - Finp(ii-1,1))*(Finp(ii+2,1) - Finp(ii  ,1))*(Finp(ii+2,1) - Finp(ii+1,1));
                      
                      lambda0 =         (eta_temp(jj) - Finp(ii-1,1));
		      lambda0 = lambda0*(eta_temp(jj) - Finp(ii  ,1));
                      lambda0 = lambda0*(eta_temp(jj) - Finp(ii+1,1));
                      lambda0 = lambda0*(eta_temp(jj) - Finp(ii+2,1));

                      lambda1 =         (eta_temp(jj) - Finp(ii-2,1));
                      lambda1 = lambda1*(eta_temp(jj) - Finp(ii  ,1));
                      lambda1 = lambda1*(eta_temp(jj) - Finp(ii+1,1));
                      lambda1 = lambda1*(eta_temp(jj) - Finp(ii+2,1));
                      
                      lambda2 =         (eta_temp(jj) - Finp(ii-2,1));
                      lambda2 = lambda2*(eta_temp(jj) - Finp(ii-1,1));
                      lambda2 = lambda2*(eta_temp(jj) - Finp(ii+1,1));
                      lambda2 = lambda2*(eta_temp(jj) - Finp(ii+2,1));
                      
                      lambda3 =         (eta_temp(jj) - Finp(ii-2,1));
                      lambda3 = lambda3*(eta_temp(jj) - Finp(ii-1,1));
                      lambda3 = lambda3*(eta_temp(jj) - Finp(ii  ,1));
                      lambda3 = lambda3*(eta_temp(jj) - Finp(ii+2,1));
                      
                      lambda4 =         (eta_temp(jj) - Finp(ii-2,1));
                      lambda4 = lambda4*(eta_temp(jj) - Finp(ii-1,1));
                      lambda4 = lambda4*(eta_temp(jj) - Finp(ii  ,1));
                      lambda4 = lambda4*(eta_temp(jj) - Finp(ii+1,1));
                      
                      lambda0 = lambda0/Coef_tot0;
                      lambda1 = lambda1/Coef_tot1;
                      lambda2 = lambda2/Coef_tot2;
                      lambda3 = lambda3/Coef_tot3;
                      lambda4 = lambda4/Coef_tot4;
                      

                      u(jj,n_BL_vel(1)) = lambda0*Finp(ii-2,2) + lambda1*Finp(ii-1,2) + lambda2*Finp(ii,2) + lambda3*Finp(ii+1,2) + lambda4*Finp(ii+2,2)
                      u(jj,n_BL_vel(2)) = lambda0*Finp(ii-2,3) + lambda1*Finp(ii-1,3) + lambda2*Finp(ii,3) + lambda3*Finp(ii+1,3) + lambda4*Finp(ii+2,3)
                      u(jj,n_BL_den)    = lambda0*Finp(ii-2,4) + lambda1*Finp(ii-1,4) + lambda2*Finp(ii,4) + lambda3*Finp(ii+1,4) + lambda4*Finp(ii+2,4) !! Temperature
                      
                      EXIT
                   END IF
                END DO
                !! Set the initial points
                IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN !!! INITIAL points
                   !!ii = 3 change index for interpolation
                   iii = 2

                   Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*(Finp(iii-1,1) - Finp(iii+1,1))*(Finp(iii-1,1) - Finp(iii+2,1));
                   Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*(Finp(iii,1  ) - Finp(iii+1,1))*(Finp(iii  ,1) - Finp(iii+2,1));
                   Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*(Finp(iii+1,1) - Finp(iii  ,1))*(Finp(iii+1,1) - Finp(iii+2,1));
                   Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*(Finp(iii+2,1) - Finp(iii  ,1))*(Finp(iii+2,1) - Finp(iii+1,1));
                   
                   lambda1 =         (eta_temp(jj) - Finp(iii  ,1));
                   lambda1 = lambda1*(eta_temp(jj) - Finp(iii+1,1));
                   lambda1 = lambda1*(eta_temp(jj) - Finp(iii+2,1));
                   
                   lambda2 =         (eta_temp(jj) - Finp(iii-1,1));
                   lambda2 = lambda2*(eta_temp(jj) - Finp(iii+1,1));
                   lambda2 = lambda2*(eta_temp(jj) - Finp(iii+2,1));
                   
                   lambda3 =         (eta_temp(jj) - Finp(iii-1,1));
                   lambda3 = lambda3*(eta_temp(jj) - Finp(iii  ,1));
                   lambda3 = lambda3*(eta_temp(jj) - Finp(iii+2,1));
                   
                   lambda4 =         (eta_temp(jj) - Finp(iii-1,1));
                   lambda4 = lambda4*(eta_temp(jj) - Finp(iii  ,1));
                   lambda4 = lambda4*(eta_temp(jj) - Finp(iii+1,1));
                   
                   lambda1 = lambda1/Coef_tot1;
                   lambda2 = lambda2/Coef_tot2;
                   lambda3 = lambda3/Coef_tot3;
                   lambda4 = lambda4/Coef_tot4;
                   
                   u(jj,n_BL_vel(1)) = lambda1*Finp(iii-1,2) + lambda2*Finp(iii,2) + lambda3*Finp(iii+1,2) + lambda4*Finp(iii+2,2)
                   u(jj,n_BL_vel(2)) = lambda1*Finp(iii-1,3) + lambda2*Finp(iii,3) + lambda3*Finp(iii+1,3) + lambda4*Finp(iii+2,3)
                   u(jj,n_BL_den)    = lambda1*Finp(iii-1,4) + lambda2*Finp(iii,4) + lambda3*Finp(iii+1,4) + lambda4*Finp(iii+2,4) !! Temperature
                   
                END IF
                IF (eta_temp(jj) > Finp(907,1) .AND. eta_temp(jj) < Finp(909,1)) THEN !!! FINAL points
                !iii = 2259
                 iii = 907

                   Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*(Finp(iii-1,1) - Finp(iii+1,1))*(Finp(iii-1,1) - Finp(iii+2,1));
                   Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*(Finp(iii,1  ) - Finp(iii+1,1))*(Finp(iii  ,1) - Finp(iii+2,1));
                   Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*(Finp(iii+1,1) - Finp(iii  ,1))*(Finp(iii+1,1) - Finp(iii+2,1));
                   Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*(Finp(iii+2,1) - Finp(iii  ,1))*(Finp(iii+2,1) - Finp(iii+1,1));
                   
                   lambda1 =         (eta_temp(jj) - Finp(iii  ,1));
                   lambda1 = lambda1*(eta_temp(jj) - Finp(iii+1,1));
                   lambda1 = lambda1*(eta_temp(jj) - Finp(iii+2,1));
                   
                   lambda2 =         (eta_temp(jj) - Finp(iii-1,1));
                   lambda2 = lambda2*(eta_temp(jj) - Finp(iii+1,1));
                   lambda2 = lambda2*(eta_temp(jj) - Finp(iii+2,1));
                   
                   lambda3 =         (eta_temp(jj) - Finp(iii-1,1));
                   lambda3 = lambda3*(eta_temp(jj) - Finp(iii  ,1));
                   lambda3 = lambda3*(eta_temp(jj) - Finp(iii+2,1));
                   
                   lambda4 =         (eta_temp(jj) - Finp(iii-1,1));
                   lambda4 = lambda4*(eta_temp(jj) - Finp(iii  ,1));
                   lambda4 = lambda4*(eta_temp(jj) - Finp(iii+1,1));
                   
                   lambda1 = lambda1/Coef_tot1;
                   lambda2 = lambda2/Coef_tot2;
                   lambda3 = lambda3/Coef_tot3;
                   lambda4 = lambda4/Coef_tot4;
                   
                   u(jj,n_BL_vel(1)) = lambda1*Finp(iii-1,2) + lambda2*Finp(iii,2) + lambda3*Finp(iii+1,2) + lambda4*Finp(iii+2,2)
                   u(jj,n_BL_vel(2)) = lambda1*Finp(iii-1,3) + lambda2*Finp(iii,3) + lambda3*Finp(iii+1,3) + lambda4*Finp(iii+2,3)
                   u(jj,n_BL_den)    = lambda1*Finp(iii-1,4) + lambda2*Finp(iii,4) + lambda3*Finp(iii+1,4) + lambda4*Finp(iii+2,4) !! Temperature

                END IF

                IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
                   u(jj,n_BL_vel(1)) = Finp(1,2) 
                   u(jj,n_BL_vel(2)) = Finp(1,3)
                   u(jj,n_BL_den)    = Finp(1,4) !! Temperature
                END IF

             ELSE !! Free stream points
               IF(inviscidTop) THEN
                tmp1 = MIN(1.0_pr, ( x_phys_limits(2,2) - x_phys(jj,2) ) / (height*0.5_pr) )  ! distance from the boundary edge, normalized and unsigned
                tmp2 = tmp1 * tmp1 * ( 2.0_pr * tmp1 - 3.0_pr ) + 1.0_pr
               ELSE
                tmp2 = 0.0_pr
               END IF
                u(jj,n_BL_vel(1)) = 1.0_pr
                u(jj,n_BL_vel(2)) = maxval_v*(1.0_pr - tmp2)
                u(jj,n_BL_den) = 1.0_pr !! Temperature
                
             END IF
             
             !! check to see if U is not greater than one:
             u(jj,n_BL_vel(1)) = MIN(u(jj,n_BL_vel(1)),1.0_pr)

             !! Rescale V according to the BL specifications
	     u(jj,n_BL_vel(2)) = u(jj,n_BL_vel(2))/SQRT(tmpxphys + edge_shift)/SQRT(Re)
             
             !! We find the temperature not the density
             u(jj,n_BL_den) = 1.0_pr/u(jj,n_BL_den) !! Desnity BECUASE it is: pressure(=1.0)/temperature
             
          END DO

          IF (init_BL) THEN
            !! Initialize everything with zero
            u(:,n_den:n_eng) = 0.0_pr
	    !!!!! Find the conservative variables based on the BL similarity solutino
            u(:,n_den)    = u(:,n_BL_den)
            u(:,n_mom(1)) = u(:,n_BL_vel(1))*u(:,n_den)
            u(:,n_mom(2)) = u(:,n_BL_vel(2))*u(:,n_den)
            IF(dim .EQ. 3) u(:,n_mom(dim)) = 0.0_pr
            u(:,n_eng)    = 1.0_pr/(gamma_inp-1.0_pr)*F_compress + &
                            0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den)
          END IF ! init_BL

        END IF ! inflow_BL

     END IF !IC_restart_mode

     ! Initialize Cf and Yplus fields
     IF ( saveCf) THEN
       u(:, n_cf) = 0.0_pr
       u(:, n_yPlus) = 0.0_pr
     END IF

!! Read the F and I perturbations from the file and map it to the finest level of Res.

!!$          Fpert(:,:) = 0.0_pr
!!$          Ipert(:,:) = 0.0_pr
!!$
!!$          OPEN(20,FILE='inflow_eigen_edited.dat') !! pressure fixed file
!!$          DO i = 1,82
!!$             READ(20,*)  Fpert(i,1),Fpert(i,2),Ipert(i,2),Fpert(i,3),Ipert(i,3),Fpert(i,4),Ipert(i,4),temp_real(i),temp_image(i),Fpert(i,5),Ipert(i,5)
!!$          END DO
!!$          CLOSE(20)
!!$          !! Location Y need modification to comply with the current length scale:
!!$          Fpert(:,1) = Fpert(:,1)*0.00101097/len_scl !0.000373322_pr/len_scl
!!$          !! Pressure need the F_compress to be normalized based on the current formulation.
!!$          Fpert(:,2) = Fpert(:,2)/F_compress
!!$          Ipert(:,2) = Ipert(:,2)/F_compress
!!$	  
!!$	  !! MAXIMUM VALUE Of U to normalize velocity to one
!!$	  tmpMaxval = MAXVAL(ABS(Fpert(:,3)))
!!$
!!$          CALL parallel_global_sum( REALMAXVAL=tmpMaxval )
!!$
!!$          !! pressure
!!$          !tmpMaxval = MAXVAL(ABS(Fpert(:,2)))
!!$          Fpert(:,2) = Fpert(:,2)/tmpMaxval
!!$          !! u vel
!!$          Fpert(:,3) = Fpert(:,3)/tmpMaxval
!!$          !! v vel
!!$          !tmpMaxval = MAXVAL(ABS(Fpert(:,4)))
!!$          Fpert(:,4) = Fpert(:,4)/tmpMaxval!*0.1_pr
!!$          !! Temperature
!!$          !tmpMaxval = MAXVAL(ABS(Fpert(:,5)))
!!$          Fpert(:,5) = Fpert(:,5)/tmpMaxval
!!$
!!$          !! pressure
!!$          !tmpMaxval = MAXVAL(ABS(Ipert(:,2)))
!!$          Ipert(:,2) = Ipert(:,2)/tmpMaxval
!!$          !! u vel
!!$          !tmpMaxval = MAXVAL(ABS(Ipert(:,3)))
!!$          Ipert(:,3) = Ipert(:,3)/tmpMaxval
!!$          !! v vel
!!$          !tmpMaxval = MAXVAL(ABS(Ipert(:,4)))
!!$          Ipert(:,4) = Ipert(:,4)/tmpMaxval!*0.1_pr
!!$          !! Temperature
!!$          !tmpMaxval = MAXVAL(ABS(Ipert(:,5)))
!!$          Ipert(:,5) = Ipert(:,5)/tmpMaxval
!!$
!!$          Fpert(82,1) = x_phys_limits(2,2) 
!!$          
!!$# --^^-- Parameters used for normalizatons --^^--
!!$#  Mach number       = 0.299979
!!$#  Length scale      = 0.000373322 meter 
!!$#  Velocity scale    = 104.149 m/sec 
!!$#  Temperature scale = 300 degree K
!!$#  Density scale     = 0.190815 Kg/m^3
!!$#  Reynolds number   = 401.792
!!$#  Viscosity         = 1.846e-05 Kg/ (m sec) 
!!$#  Prandtl number    = 0.72
!!$# ------------------------------------------------
!! Normalize them WRT to the current problem

          
!!!!!!!!!!!!!!! %%%%%%%%%%%%%%% This is to restart from mean %%%%%%%%%%%%% !!!!!!!!!!!!!!!
!!$	  IF (IC_restart_mode .NE. 0 .AND. IC_with_Avg) THEN !in the case of restart
!!$             
!!$ 	        u(:,n_den)    = u(:,n_den_avg)
!!$                u(:,n_mom(1:dim)) = u(:,n_mom_avg(1:dim))
!!$                u(:,n_eng)    = u(:,n_eng_avg)
!!$                u(:,n_temp) = u(:,n_temp_avg)
!!$
!!$          CALL compressible_cal_mean( t_local, 0 )
!!$            IF (par_rank .EQ. 0) THEN
!!$               PRINT*, '********The Averaged (mean) quantities are used for the initial condition *******'
!!$            END IF
!!$	 END IF
!!$         
!!$         IF (IC_restart_mode .NE. 0 .AND. IC_with_TS) THEN !in the case of restart
!!$         !IF (IC_with_TS) THEN !in the case of restart
!!$
!!$              tmp_rho(:) = (map_perturb_inflow(2) - u(:,n_den)*map_perturb_inflow(5))/u(:,n_temp)
!!$
!!$!               tmp_rho(:) = u(:,n_den)*(map_perturb_inflow(2) - u(:,n_den)*map_perturb_inflow(5))
!!$
!!$                u(:,n_mom(1)) = u(:,n_mom(1))/u(:,n_den) 
!!$                u(:,n_mom(2)) = u(:,n_mom(2))/u(:,n_den) 
!!$ 		
!!$ 	        u(:,n_den)    = u(:,n_den) + tmp_rho(:)
!!$           
!!$                u(:,n_mom(1)) = (u(:,n_mom(1)) + map_perturb_inflow(3))*u(:,n_den) 
!!$                u(:,n_mom(2)) = (u(:,n_mom(2)) + map_perturb_inflow(4))*u(:,n_den) 
!!$ 
!!$                u(:,n_eng) = u(:,n_den)*(u(:,n_temp) + map_perturb_inflow(5))/(gamma_inp - 1.0_pr)*F_compress + 0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)
!!$
!!$                !u(:,n_eng)    = (1.0_pr + map_perturb_inflow(2))/(gamma_inp - 1.0_pr)*F_compress + 0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)
!!$
!!$            IF (par_rank .EQ. 0) THEN
!!$               PRINT*, '********The Averaged (mean) quantities are used for the initial condition *******'
!!$            END IF
!!$         END IF
         !PRINT*, n_den,n_mom(1:dim),n_eng,n_prs
         !PRINT*, n_den_avg,n_mom_avg(1:dim),n_eng_avg,n_prs_avg

 !!!!!!!!!!!!!!! %%%%%%%%%%%%%%%%%%%%%%%%%%%% !!!!!!!!!!!!!!!

          ! Initialize Freund zone ====> For top freestream and Outflow BCs
          ! Regions are ordered as following:
          ! (1,1) Xmin (1,2) Ymin (2,1) Xmax (2,2) Ymax
         
!!END IF	 
          IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()
          
          IF ( use_freund_damping ) THEN
             
             freund_damping_active = .FALSE.
             !! ******** XMAX Region: OUTFLOW ******* !!
             !! Deactive density, momentum damping for outflow (2,1) regions: XMAX
             !freund_damping_active(2,1,n_den) = .FALSE.
             !freund_damping_active(2,1,n_mom(1:dim)) = .FALSE.
             freund_damping_active(2,1,n_eng) = .TRUE.
             
             !! ******** XMIN Region: INFLOW ******* !!
             !freund_damping_active(1,1,n_den:n_eng) = .FALSE.
             
             !! ******** YMIN Region: WALL ******* !!
             !freund_damping_active(1,2,:) = .FALSE.
             
             !! ******** YMAX Region: Free stream ******* !!
             freund_damping_active(2,2,n_den) = .TRUE.
             freund_damping_active(2,2,n_mom(1:dim)) = .TRUE.
             freund_damping_active(2,2,n_eng) = .TRUE.
             !freund_damping_active(2,2,:) = .TRUE.
             
          END IF
          
          IF ( use_freund_convect ) THEN 
             freund_convect_active = .FALSE.
             !! ******** XMIN Region: INFLOW ******* !!
	     freund_convect_active(1,1,:) = .FALSE.
	     !freund_convect_active(1,1,n_den) = .TRUE.
             !! ******** YMIN Region: WALL ******* !!
             freund_convect_active(1,2,:) = .FALSE.
             !! ******** XMAX Region: OUTFLOW ******* !!
             freund_convect_active(2,1,:) = .TRUE.
             !freund_convect_active(2,1,n_eng) = .TRUE.
             !! ******** YMAX Region: Free stream ******* !!
             freund_convect_active(2,2,:) = .TRUE.
          END IF


  !variable thresholding
  IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) &
       CALL user_initial_conditions__VT(u, nlocal, ne_local)!, t_local, scl, scl_fltwt, iter)

       IF( .NOT. ALLOCATED(local_scl) ) ALLOCATE( local_scl(1:n_var) )

       nwlt_total = nwlt
       CALL parallel_global_sum(INTEGER=nwlt_total) 
       IF (par_rank .EQ. 0) THEN
          PRINT *, '********************************************'
          PRINT *, '* j_lev = ',j_lev,        '  *' 
          PRINT *, '* nwlt  = ', nwlt_total,  '  *' 
          PRINT *, '********************************************'
       END IF
       
       init_flag = .FALSE.
 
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
    INTEGER, DIMENSION (dim) :: velshift,velBshift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   
    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd

    INTEGER :: lowvar, highvar
    !!-- Aux. vars for BL problem
    REAL (pr), DIMENSION (nlocal) :: ppert,f_rho,f_v,f_u,S_eng

    REAL(pr) :: tmp, den_tmp
    REAL(pr), DIMENSION (nlocal) :: sos, Ma_loc
    REAL (pr), DIMENSION(nlocal, ne_local) :: u_integrated

    !REAL (pr), DIMENSION (nlocal) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho
 
    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)

    !DO i = 1,2
    !   velBshift(i) = nlocal*(n_BL_vel(i)-1)
    !END DO

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       u_integrated(1:nlocal,ie) = u(shift+1:shift+nlocal)
    END DO

    !IF (inflow_LODI) THEN
    !speed of sound
    sos(:) = calc_speed_of_sound( u_integrated, nlocal, ne_local )
    Ma_loc = SQRT(SUM(u_integrated(:,n_mom(1:dim))**2,DIM=2)/u_integrated(:,n_den)**2)/sos(:)
    !END IF
      
    IF(time_integration_method == TIME_INT_RK) THEN
      f_rho(:) = inflow_aux(:,1)
      f_u(:)   = inflow_aux(:,2)!u(:,n_mom_avg(1))/u(:,n_den_avg)
      f_v(:)   = inflow_aux(:,3)!u(:,n_mom_avg(2))/u(:,n_den_avg)
      S_eng(:) = inflow_aux(:,4)/inflow_aux(:,1)!u(:,n_temp_avg)
    END IF
    
!!$    eigen_p = 0.0_pr
!!$    eigen_u = 0.0_pr
!!$    eigen_v = 0.0_pr
!!$    eigen_T = 0.0_pr
!!$    eigen_rho = 0.0_pr
!!$
!!$     IF (tvInflow) THEN
!!$       !! Eigen functions are stored in f_Variable
!!$       !eigen_p(1:nwlt) = map_perturb_inflow(2) !! Pressure
!!$       eigen_u(1:nwlt) = map_perturb_inflow(3) !! U velocity
!!$       eigen_v(1:nwlt) = map_perturb_inflow(4) !! V velocity
!!$       eigen_T(1:nwlt) = map_perturb_inflow(5) !! Temprature
!!$       !! calculate density prime from temperature and pressure	
!!$       !eigen_rho = S_eng(:)*(eigen_p - S_eng(:)*eigen_T(:))
!!$       !eigen_rho = S_eng(:)/p_corrected(:)*(eigen_p - S_eng(:)*eigen_T(:))
!!$
!!$       S_eng(:) = S_eng(:) + eigen_T(:)
!!$       f_u(:)  = f_u(:) + eigen_u(:)
!!$       f_v(:)  = f_v(:) + eigen_v(:)
!!$    END IF

    !BC for both 2D and 3D cases

    IF (NeumannOut) THEN
    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    END IF

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                         !For RK, u(:) is varying at diff stages
                         IF(time_integration_method == TIME_INT_RK) THEN
                           IF(inflow_LODI) THEN
                             tmp = 0.5_pr*(1.0_pr + tanh(200.0_pr*(Ma_loc(i_bnd) - 1.0_pr)))
                             den_tmp = u(denshift+i_bnd)*(1.0_pr - tmp) + f_rho(i_bnd)*tmp
                           ELSE
                             den_tmp = f_rho(i_bnd)
                           END IF

                           ! assign conservative variables
                           Lu(denshift+i_bnd)    = u(denshift+i_bnd) - den_tmp 
                           Lu(velshift(1)+i_bnd) = u(velshift(1)+i_bnd) - den_tmp * f_u(i_bnd)                          !Dirichlet conditions
                           Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd) - den_tmp * f_v(i_bnd)                          !Dirichlet conditions
                           IF (dim .EQ. 3) THEN 
                             Lu(velshift(3)+i_bnd) = u(velshift(3)+i_bnd) - 0.0_pr                                      !Dirichlet conditions
                           END IF
                           Lu(eshift+i_bnd) = u(eshift+i_bnd) - (cv_in(Nspec) * F_compress * den_tmp * S_eng(i_bnd) &
                                            + 0.5_pr*den_tmp*(f_u(i_bnd)**2 + f_v(i_bnd)**2))    !Dirichlet conditions
                         END IF

                         !For CN, u is actually u' when this subroutine is called by Lcn. So the way like RK does above is wrong for CN.
                         IF(time_integration_method == TIME_INT_Crank_Nicholson) THEN
                           ! assign conservative variables
                           Lu(denshift+i_bnd)    = u(denshift+i_bnd) 
                           Lu(velshift(1)+i_bnd) = u(velshift(1)+i_bnd)                          !Dirichlet conditions
                           Lu(velshift(2)+i_bnd) = u(velshift(2)+i_bnd)                          !Dirichlet conditions
                           IF (dim .EQ. 3) THEN 
                             Lu(velshift(3)+i_bnd) = u(velshift(3)+i_bnd)                        !Dirichlet conditions
                           END IF
                           Lu(eshift+i_bnd) = u(eshift+i_bnd)                                    !Dirichlet conditions
                         END IF
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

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
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!!! Left Boundary or X_min: Inflow boundary conidtions [Similarity Solution given initial thickness]
                !IF( face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN
 		!   IF(ie == n_den) THEN  !density
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - inflow_aux(iloc(1:nloc),1) 
                !   ELSE IF(ie == n_mom(1)) THEN  !Momentums
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*f_u(iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie == n_mom(2)) THEN  !Momentums
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*f_v(iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(dim .EQ. 3 .AND. ie == n_mom(dim)) THEN  !Momentums
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*(S_eng(iloc(1:nloc))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2))       !Dirichlet conditions - Isothermal, no slip
                !         !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                !   END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
		!!! Right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                !IF( face(1) == 1  ) THEN 
 		!   IF(ie == n_den) THEN  !density
                !      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                !      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                !      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - 0.5_pr*(u(velshift(1)+iloc(1:nloc))**2 + u(velshift(2)+iloc(1:nloc))**2)/u(denshift+iloc(1:nloc)) &
                !      !                       - p_corrected(iloc(1:nloc),1)/(gamma_inp - 1.0_pr)*F_compress
                !   END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM WALL  or Y_MIN
                IF( face(2) == -1) THEN
 		   IF(ie == n_den) THEN  !density
                   ELSE IF(ie == n_mom(1)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_mom(2)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  - u(denshift+iloc(1:nloc))*uwall(iloc(1:nloc))
                   ELSE IF(dim .EQ. 3 .AND. ie == n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN   
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamma_inp - 1.0_pr)*F_compress*T_recover !! T_wall(iloc(1:nloc))    !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!!! TOP Free-stream Condition or Y_MAX
                !!IF( face(2) == 1 .AND. face(1) /= -1) THEN 
		!IF( face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN 
 		!   IF(ie == n_den) THEN  !density
                !      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)       !Neumann conditions
                !   ELSE IF(ie == n_mom(1)) THEN  !Momentums
		!      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)       !Neumann conditions
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*BL_fields(iloc(1:nloc),2)  !Dirichlet conditions
                !   ELSE IF(ie == n_mom(2)) THEN  !Momentums
                !      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)       !Neumann conditions
		!      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*BL_fields(iloc(1:nloc),3)  !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                !      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)       !Neumann conditions
                !      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - 0.5_pr*u(denshift+iloc(1:nloc))*(u(velBshift(1) + iloc(1:nloc))**2 + u(velBshift(2) + iloc(1:nloc))**2)     !Dirichlet conditions - Isothermal, no slip
                !   END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
!!$		!! Inflow + Wall nodes
                !IF( face(2) == -1 .AND. face(1) == -1) THEN
 		!   IF(ie == n_den) THEN  !density
                !!      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
 		 !  ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                 !     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) 
                 !  ELSE IF(ie == n_eng) THEN
                 !     Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamma_inp - 1.0_pr)*F_compress*Twall_inp !Dirichlet conditions - Isothermal, no slip
                     !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                 !  END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
!!$		!! Inflow + Top nodes
                !IF( face(2) == 1 .AND. face(1) == -1) THEN 
 		!   IF(ie == n_den) THEN  !density
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
             END IF
          END IF
       END DO
    END DO

    !variable thresholding if Evolution eps is used, penalization generally uses interpolation
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC (Lu, u, du, nlocal, ne_local, jlev, meth)

    !Supersonic outflow boundary conditions - using Neumann BC approximation
    IF (NeumannOut) THEN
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
                IF( face(1) == 1 .AND. face(2) /= -1 ) THEN  ! outlet points excluding lower wall points 
                  WHERE(Ma_loc(iloc(1:nloc)) .GE. 1.0_pr)
                    Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) ! du/d_xi = 0 for all unknowns
                  END WHERE
                END IF
             END IF
          END IF
       END DO
    END DO
    END IF

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd

    !BC for both 2D and 3D cases
    INTEGER :: lowvar, highvar

    REAL(pr), DIMENSION (nlocal) :: sos, Ma_loc

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)

    !speed of sound
    sos(:) = calc_speed_of_sound( u(:,1:n_integrated), nlocal, ne_local )
    Ma_loc = SQRT(SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den)**2)/sos(:)

    IF (NeumannOut) THEN
    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)
    END IF

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           Lu_diag(denshift+i_bnd) = 1.0_pr                                     !Dirichlet conditions
                           Lu_diag(velshift(1)+i_bnd) = 1.0_pr                                  !Dirichlet conditions
                           Lu_diag(velshift(2)+i_bnd) = 1.0_pr                                  !Dirichlet conditions
                           Lu_diag(eshift+i_bnd) = 1.0_pr                                       !Dirichlet conditions
                           IF (dim .EQ. 3) Lu_diag(velshift(dim)+i_bnd) = 1.0_pr                !Dirichlet conditions
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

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
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!!! Left Boundary or X_min: Inflow boundary considtions [Similarity Solution given initial thickness]
                !IF(face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN 
                !   IF(ie == n_den) THEN  !density
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!!! Right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
 		!IF(face(1) == 1) THEN 
                !   IF(ie == n_den) THEN  !density
                !      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                !      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                !      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! BOTTOM WALL or Y_MIN
 		IF(face(2) == -1) THEN 
                   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr!du_diag(iloc(1:nloc),2) !1.0_pr  !Dirichlet conditions
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!!! TOP Free-stream Condition or Y_MAX
 		!!IF(face(2) == 1 .AND. face(1) /= -1) THEN 
		!IF(face(2) == 1 .AND. ABS(face(1)) /= 1 ) THEN 
                !   IF(ie == n_den) THEN  !density
                !      !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
                !   ELSE IF(ie == n_mom(1)) THEN
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !Dirichlet conditions !du_diag(iloc(1:nloc),2)
                !   ELSE IF(ie == n_mom(2)) THEN                                 
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr !Dirichlet conditions !du_diag(iloc(1:nloc),2)
                !   ELSE IF(ie == n_eng) THEN
                !      !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)! 1.0_pr !du_diag(iloc(1:nloc),2) !Dirichlet conditions
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! Inflow + Wall nodes
 		!IF(face(2) == -1 .AND. face(1) == -1) THEN 
                !  IF(ie == n_den) THEN  !density
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
 		!   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
	!		Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
        !           ELSE IF(ie == n_eng) THEN
        !              Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
        !           END IF
        !        END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! Inflow + top nodes
 		!IF(face(2) == 1 .AND. face(1) == -1) THEN 
                !   IF(ie == n_den) THEN  !density
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

             END IF
          END IF
       END DO
    END DO

    !varibale thresholding for evolution eps
    !IF ( do_Adp_Eps_Spatial_Evol ) &
    !CALL VT_algebraic_BC_diag (Lu_diag, du_diag, nlocal, ne_local, jlev, meth) 

    !Supersonic outflow boundary conditions - using Neumann BC approximation
    IF (NeumannOut) THEN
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
                IF( face(1) == 1 .AND. face(2) /= -1 ) THEN  ! outlet points excluding lower wall points 
                  WHERE(Ma_loc(iloc(1:nloc)) .GE. 1.0_pr)
                    Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) ! du/d_xi = 0 for all unknowns
                  END WHERE
                END IF
             END IF
          END IF
       END DO
    END DO
    END IF
 
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    USE variable_mapping
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  
    REAL (pr) :: p_bc,Inflow_time
    INTEGER :: lowvar, highvar

    INTEGER :: wlt_type, j, k, j_df, imin, imin2, i_bnd

    !!-- Aux. vars for BL problem
    REAL (pr), DIMENSION (nlocal) :: ppert,f_rho,f_v,f_u,S_eng

    REAL(pr) :: tmp, den_tmp
    REAL(pr), DIMENSION (nlocal) :: sos, Ma_loc

    !REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)

    !IF(inflow_LODI) THEN
    !speed of sound
    sos(:) = calc_speed_of_sound( u(:,1:n_integrated), nlocal, ne_local )
    Ma_loc = SQRT(SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den)**2)/sos(:)
    !END IF

    IF(time_integration_method == TIME_INT_Crank_Nicholson) THEN
      f_rho(:) = inflow_aux(:,1)
      f_u(:)   = inflow_aux(:,2)
      f_v(:)   = inflow_aux(:,3)
      S_eng(:) = inflow_aux(:,4)/inflow_aux(:,1)
    END IF

    !'Hard' profiles at the inflow
    IF (dim .GE. 2) THEN
       DO j = 1, jlev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                        IF(time_integration_method == TIME_INT_Crank_Nicholson) THEN
                           IF(inflow_LODI) THEN
                             tmp = 0.5_pr*(1.0_pr + tanh(200.0_pr*(Ma_loc(i_bnd) - 1.0_pr)))
                             den_tmp = u(i_bnd,n_den)*(1.0_pr - tmp) + f_rho(i_bnd)*tmp
                           ELSE
                             den_tmp = f_rho(i_bnd)
                           END IF

                           ! assign conservative variables
                           rhs(denshift+i_bnd)    = den_tmp 
                           rhs(velshift(1)+i_bnd) = den_tmp * f_u(i_bnd)                          !Dirichlet conditions
                           rhs(velshift(2)+i_bnd) = den_tmp * f_v(i_bnd)                          !Dirichlet conditions
                           IF (dim .EQ. 3) THEN 
                             rhs(velshift(3)+i_bnd) = 0.0_pr                                      !Dirichlet conditions
                           END IF
                           rhs(eshift+i_bnd) = (cv_in(Nspec) * F_compress * den_tmp * S_eng(i_bnd) &
                                            + 0.5_pr*den_tmp*(f_u(i_bnd)**2 + f_v(i_bnd)**2))    !Dirichlet conditions
                        END IF

                        IF(time_integration_method == TIME_INT_RK) THEN
                           ! assign conservative variables
                           rhs(denshift+i_bnd)    = 0.0_pr 
                           rhs(velshift(1)+i_bnd) = 0.0_pr                          !Dirichlet conditions
                           rhs(velshift(2)+i_bnd) = 0.0_pr                          !Dirichlet conditions
                           IF (dim .EQ. 3) THEN 
                             rhs(velshift(3)+i_bnd) = 0.0_pr                                      !Dirichlet conditions
                           END IF
                           rhs(eshift+i_bnd) = 0.0_pr    !Dirichlet conditions
                        END IF
                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
    ELSE 
      CALL error('Dimension is invalid. It should be either 2D or 3D')
    END IF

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
                !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !!! !! Left Boundary or X_min: Inflow boundary considtions [Similarity Solution given initial thickness]
                !IF(face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN
		!  IF(ie == n_den) THEN  !density
                !     rhs(shift + iloc(1:nloc)) = 0.0_pr!!  S_eng(iloc(1:nloc))  + eigen_rho(iloc(1:nloc))

                !  ELSE IF(ie == n_mom(1)) THEN
                !     rhs(shift + iloc(1:nloc)) = 0.0_pr!! f_u(iloc(1:nloc))*S_eng(iloc(1:nloc)) + eigen_rho(iloc(1:nloc))*f_u(iloc(1:nloc)) + eigen_u(iloc(1:nloc))*S_eng(iloc(1:nloc))

                !  ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                !     rhs(shift + iloc(1:nloc)) = 0.0_pr!! f_v(iloc(1:nloc))*S_eng(iloc(1:nloc)) + eigen_rho(iloc(1:nloc))*f_v(iloc(1:nloc)) + eigen_v(iloc(1:nloc))*S_eng(iloc(1:nloc)) 

                !  ELSE IF(ie == n_eng) THEN
                !     rhs(shift+iloc(1:nloc)) = 0.0_pr !(p_corrected(iloc(1:nloc)) + eigen_p(iloc(1:nloc)))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2)*S_eng(iloc(1:nloc)) &
                !                             !!+  0.5_pr*eigen_rho(iloc(1:nloc))*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2) &
                !                             !!+  S_eng(iloc(1:nloc))*(f_u(iloc(1:nloc))*eigen_u(iloc(1:nloc)) + f_v(iloc(1:nloc))*eigen_v(iloc(1:nloc)))
     		!  END IF
  	        !END IF
  !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!!! Right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                !IF(face(1) == 1 ) THEN
                !   IF(ie == n_den) THEN  !density
                !      !rhs(shift + iloc(1:nloc)) = 0.0_pr
                !      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                !   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                !      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                !   ELSE IF(ie == n_eng) THEN
                !      !rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM WALL or Y_MIN
                IF( face(2) == -1) THEN
                   IF(ie == n_den) THEN  !density
  		   !! DO nothing
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                END IF
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !!! TOP Free-stream Condition or Y_MAX
                !!IF(face(2) == 1 .AND. face(1) /= -1) THEN
  		!IF(face(2) == 1 .AND. ABS(face(1)) /= 1) THEN
                !   IF(ie == n_den) THEN  !density
                !      !rhs(shift + iloc(1:nloc)) = 0.0_pr!p_corrected(iloc(1:nloc),1) !! outgoing charactrestic: 0th order approximation
                !   ELSE IF(ie == n_mom(1)) THEN
                !      rhs(shift+iloc(1:nloc)) = 0.0_pr !p_corrected(iloc(1:nloc),1)*p_corrected(iloc(1:nloc),2) !! outgoing charactrestic: 0th order approximation
                !   ELSE IF(ie == n_mom(2)) THEN
                !      rhs(shift+iloc(1:nloc)) = 0.0_pr !p_corrected(iloc(1:nloc),1)*p_corrected(iloc(1:nloc),3) !! BC it is V from blasius times density   
                !   ELSE IF(ie == n_eng) THEN
                !      !rhs(shift+iloc(1:nloc)) = 0.0_pr! 1.0_pr/(gamma_inp-1.0_pr)*F_compress ! 1.0_pr*p_corrected(iloc(1:nloc),1)/(gamma_inp-1.0_pr)*F_compress + & 
                !      !                          0.5_pr*p_corrected(iloc(1:nloc),1)*(p_corrected(iloc(1:nloc),2)**2 + p_corrected(iloc(1:nloc),3)**2)     !! outgoing charactrestic: 0th order approximation
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! Inflow + Wall nodes
              !  IF(face(2) == -1 .AND. face(1) == -1) THEN
              !     IF(ie == n_den) THEN  !density
              !         rhs(shift + iloc(1:nloc)) = S_eng(iloc(1:nloc))!1.0_pr/Twall_inp!S_eng(iloc(1:nloc))
 	!	   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
	           !ELSE IF(ie == n_mom(1)) THEN
         !             rhs(shift+iloc(1:nloc)) = 0.0_pr 
         !          ELSE IF(ie == n_eng) THEN
         !             rhs(shift+iloc(1:nloc)) = 0.0_pr!1.0_pr/(gamma_inp - 1.0_pr)*F_compress			
         !          END IF
         !       END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! Inflow + Top nodes
                !IF(face(2) == 1 .AND. face(1) == -1) THEN
                !   IF(ie == n_den) THEN  !density
                !      rhs(shift + iloc(1:nloc)) = 1.0_pr/(gamma_inp - 1.0_pr)/S_eng(iloc(1:nloc))
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             END IF
          END IF
       END DO
    END DO

    !Supersonic outflow boundary conditions - using Neumann BC approximation
    IF (NeumannOut) THEN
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
                IF( face(1) == 1 .AND. face(2) /= -1 ) THEN  ! outlet points excluding lower wall points 
                  WHERE(Ma_loc(iloc(1:nloc)) .GE. 1.0_pr)
                    rhs(shift+iloc(1:nloc)) = 0.0_pr ! du/d_xi = 0 for all unknowns 
                  END WHERE
                END IF
             END IF
          END IF
       END DO
    END DO
    END IF

  END SUBROUTINE user_algebraic_BC_rhs

FUNCTION user_mapping (xlocal, nlocal, t_local )
    USE curvilinear
    USE curvilinear_mesh
!   USE error_handling 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping
    !!REAL (pr), DIMENSION (dim,nwlt) :: h_arr
    REAL (pr) :: tempval, R1, R2, R3, R4, frac
    INTEGER :: i
    
    user_mapping(:,1:dim) = xlocal(:,1:dim)

    ! BL TANH boundary layer stretching 
    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN
       R1 = xyzlimits(1,2)
       R2 = xyzlimits(2,2)

       R3 =  0.0_pr
       R4 =  height

       DO i = 1,nlocal
         frac = (user_mapping(i,2) - R1) / (R2 - R1)
         user_mapping(i,2) = (1.0_pr + TANH( mesh_cluster_param * ( frac - 1.0_pr  ) ) / ( TANH( mesh_cluster_param ) + 1.0e-10_pr )) * (R4 - R3) + R3
       END DO
       
       !!! HARD CODED TANGENT HYPERBOLIC 
       !user_mapping(:,:) = BL_tanh( xlocal, nlocal, mesh_cluster_param, 2 , 1 ) !! (2,1) means second direction and minimum boundary
       
       !!! SIN HYPERBOLIC-BASED
       !user_mapping(:,2) = xyzlimits(1,2) + (xyzlimits(2,2) - xyzlimits(1,2))*SINH(mesh_cluster_param*(xlocal(:,2) - xyzlimits(1,2))/(xyzlimits(2,2) - xyzlimits(1,2)))/SINH(mesh_cluster_param)
       
       !!! COS HYPERBOLIC-BASED
       !user_mapping(:,2) = xyzlimits(1,2) + (xlocal(:,2) - xyzlimits(1,2))*COSH(mesh_cluster_param*(xlocal(:,2) - xyzlimits(1,2))/(xyzlimits(2,2) - xyzlimits(1,2)))/COSH(mesh_cluster_param)
       
       !! FROM LASTRACE PSE CODE
       !user_mapping(:,2) = mesh_cluster_param*xlocal(:,2)/xyzlimits(2,2)/(1.0_pr + mesh_cluster_param/xyzlimits(2,2) - xlocal(:,2)/xyzlimits(2,2))
       
       !!!! BOUNDARY LAYER PROFILE FORM TANHILL
       !user_mapping(:,2) = (mesh_cluster_param + 1.0_pr) - (mesh_cluster_param - 1.0_pr)*((mesh_cluster_param + 1.0_pr)/(mesh_cluster_param - 1.0_pr))**(1.0_pr - xlocal(:,2)/xyzlimits(2,2))
       !user_mapping(:,2) = xyzlimits(2,2)*user_mapping(:,2)/(((mesh_cluster_param + 1.0_pr)/(mesh_cluster_param - 1.0_pr))**(1.0_pr - xlocal(:,2)/xyzlimits(2,2)) + 1.0_pr)
       !PRINT*, user_mapping(:,2)
    END IF
    
    IF( transform_dir(1) .NE. 0 &
        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
       CALL error( 'Incorrect transform directions for channel flow.  Check transform_dir()' )
    END IF

  END FUNCTION user_mapping

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!! ****** Right Hand Side ******!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  FUNCTION user_rhs (u_integrated,scalar)
    USE shared_gradU
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER :: ie,shift
    REAL (pr), DIMENSION (4,ng,dim) :: duF, d2u
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ng,ne) :: u_integrated_aux
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    INTEGER :: face_type, nloc, meth_local,i
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,f_P,f_rho!,fp_u,fp_T,fp_P,fp_rho
    REAL (pr), DIMENSION (ng,4) :: aux_var
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    u_integrated_aux = u_integrated

    CALL compressible_primitive(u_integrated_aux, meth) 

    !!$! Modify fresstream wall values based on zero stress conditions
    !!$CALL freestream_pre_project_BC(u_integrated_aux, meth, 1) ! 1 means the top boundary

    !!$!Redo primitive variables and their gradients calculations because u_integrated_aux is modified in freestream_pre_project_BC
    !!$CALL compressible_primitive(u_integrated_aux, meth) 

    CALL compressible_rhs ( user_rhs, u_integrated_aux, meth) 

!!$    f_u(:) = inflow_aux(:,2)
!!$    f_v(:) = inflow_aux(:,3)
!!$    f_T(:) = inflow_aux(:,4)/inflow_aux(:,1)
!!$    f_P(:) = inflow_aux(:,4)
!!$
!!$    !! fluctuations based on the time derivatives 
!!$    IF(tvInflow) THEN
!!$       fp_u(:) = map_perturb_inflow(3,.TRUE.)
!!$       fp_T(:) = map_perturb_inflow(5,.TRUE.)
!!$       fp_P(:) = map_perturb_inflow(2,.TRUE.)
!!$       fp_rho(:) = 1.0_pr/f_T(:)*(fp_P(:) - f_P(:)/f_T(:)*fp_T(:))
!!$    END IF
!!$
!!$    !! Calculate the speed of sounds
!!$    !sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution or mean flow
!!$    sos(:) = SQRT(F_compress*gamma_inp/u(1:nwlt,n_BL_den))! Speed of sounds based on Blasius solution or mean flow
!!$
!!$    !! calculate the pressure 
!!$    press(:) = calc_pressure( u_integrated, nwlt, ne ) 
!!$    !! Calcualte the U velocity
!!$    Uvel = u_integrated(:,n_mom(1))/u_integrated(:,n_den)
!!$
!!$    aux_var(:,1) = Uvel(:) - f_u(:)
!!$    aux_var(:,2) = press(:) - f_P(:)
!!$    aux_var(:,3) = u_integrated(:,n_mom(2)) - f_v(:)/f_T(:)*f_P(:)
!!$
!!$    !! contribution from the v components in the density equation:
!!$    ! USE of a variables to calculate the perturbation in density
!!$    Uvel(:) = 1.0_pr/f_T(:)*(map_perturb_inflow(2) - f_P(:)/f_T(:)*map_perturb_inflow(5))
!!$    aux_var(:,4) = inflow_aux(:,3)*Uvel(:) + inflow_aux(:,1)*map_perturb_inflow(4)
!!$
!!$    !! Forward derivative
!!$    CALL c_diff_fast( aux_var(:,1:4), duF(1:4,1:nwlt,1:dim), d2u(1:4,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 4, 1, 4) !! derivatives are low order downwind or forward-biased
    !CALL c_diff_fast( aux_var(:,3), duF(3,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 1, 1, 1) !! derivatives are low order downwind or forward-biased
!--Go through all Boundary points that are specified

    !PRINT*, 'U-C maximum is: ', MAXVAL(Uvel(:) - sos(:))

!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$    DO face_type = 0, 3**dim - 1
!!$       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$          IF( face(1) == -1) THEN  ! Xmin face (internal points) 
!!$             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$             IF(nloc > 0 ) THEN 
!!$                shift = ng*(n_den-1)
!!$                !!! - Xuan: A bug in the next line??? Why is it u_integrated(iloc(1:nloc),n_BL_den), not u(iloc(1:nloc),n_BL_den) or u_integrated(iloc(1:nloc),n_den)???
!!$                user_rhs(shift+iloc(1:nloc)) = - gamma_inp*(u(iloc(1:nloc),n_BL_vel(1)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(duF(2,iloc(1:nloc),1)*F_compress - u_integrated(iloc(1:nloc),n_BL_den)*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),1))  & !! the X mom term
!!$                                             - duF(3,iloc(1:nloc),2)
!!$            END IF
!!$          END IF
!!$       END IF
!!$    END DO

!! Charactrestic BC for the WALL
    !i_p_face(0) = 1
    !DO i=1,dim
    !   i_p_face(i) = i_p_face(i-1)*3
    !END DO
    !DO face_type = 0, 3**dim - 1
    !   face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
    !   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
    !      IF( face(2) == -1) THEN  ! Ymin face (internal points) 
    !         CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
    !         IF(nloc > 0 ) THEN 
    !            shift = ng*(n_den-1)
    !            user_rhs(shift+iloc(1:nloc)) = - 1.0_pr/sos(iloc(1:nloc))*(duF(2,iloc(1:nloc),2)*F_compress + u_integrated(iloc(1:nloc),n_den)*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),2)) 		
    !        END IF
    !      END IF
    !   END IF
    !END DO

!--------------------------------------------------------------------------------------------------------------
!--------------------------------------------------LODI NSCBC--------------------------------------------------
!--------------------------------------------------------------------------------------------------------------

  IF(inflow_LODI) THEN

    f_rho(:) = inflow_aux(:,1)
    f_u(:)   = inflow_aux(:,2)
    f_v(:)   = inflow_aux(:,3)
    f_T(:)   = inflow_aux(:,4)/inflow_aux(:,1)
    f_P(:)   = inflow_aux(:,4)

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamm(1)*R_in(Nspec)*f_T(:))! Speed of sounds based on mean flow
    !! calculate the pressure 
    press(:) = calc_pressure( u_integrated_aux, ng, ne ) 
    !! Calcualte the U velocity
    Uvel(:) = u_integrated_aux(:,n_mom(1))/u_integrated_aux(:,n_den)

    !PRINT*, 'U-C maximum is: ', MAXVAL(Uvel(:) - sos(:))

    aux_var(:,1) = Uvel(:)  - f_u(:) ! u fluctuation
    aux_var(:,2) = press(:) - f_P(:) ! p fluctuation
    IF (inflow_mean) THEN
      aux_var(:,3) = u_integrated_aux(:,n_mom(2)) - u(:,n_mom_avg(2))  ! Y mom fluctuation
      IF(dim .EQ. 3) &
      aux_var(:,4) = u_integrated_aux(:,n_mom(dim)) - u(:,n_mom_avg(3))  ! Z mom fluctuation
    ELSE IF (init_NS) THEN
      aux_var(:,3) = u_integrated_aux(:,n_mom(2)) - u(:,n_mom_init(2))  ! Y mom fluctuation
      IF(dim .EQ. 3) &
      aux_var(:,4) = u_integrated_aux(:,n_mom(dim))                                   ! Z mom fluctuation
    ELSE IF (init_BL) THEN
      aux_var(:,3) = u_integrated_aux(:,n_mom(2)) - u(:,n_BL_den)*u(:,n_BL_vel(2))  ! Y mom fluctuation
      IF(dim .EQ. 3) &
      aux_var(:,4) = u_integrated_aux(:,n_mom(dim))                                   ! Z mom fluctuation
    END IF

    !! Forward derivative
    CALL c_diff_fast( aux_var(:,1:4), duF(1:4,1:ng,1:dim), d2u(1:4,1:ng,1:dim), j_lev, ng, 1, 10, 4, 1, 4) !! derivatives are low order downwind or forward-biased at the boundary

!--Go through all Boundary points that are specified
    shift = ng*(n_den-1)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
         !IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points
          IF( face(1) == -1 ) THEN  !inflow 
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                user_rhs(shift+iloc(1:nloc)) = - gamm(1)*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2 &
                                               * (duF(2,iloc(1:nloc),1)*F_compress - f_rho(iloc(1:nloc))*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),1))  & !! the X mom term
                                               - duF(3,iloc(1:nloc),2)
                IF(dim .EQ. 3) THEN
                  user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) - duF(4,iloc(1:nloc),3)
                END IF
             END IF
          END IF
       END IF
    END DO

  END IF !inflow_LODI
!--------------------------------------------------------------------------------------------------------------
!--------------------------------------------------LODI NSCBC--------------------------------------------------
!--------------------------------------------------------------------------------------------------------------


    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradConserv(u_integrated_aux, ng, ne, 0, .TRUE., .FALSE.) 
    ELSE
    ! dual_diff_flag = F, return phys diffs only
    CALL compressible_gradConserv(u_integrated_aux, ng, ne, 0, .FALSE., .FALSE.)
    END IF
    END IF

    !!! Freund buffer layer
    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated_aux ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated_aux, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated_aux,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF


  END FUNCTION user_rhs

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!! ****** D-Right Hand Side ******!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  FUNCTION user_Drhs (u_p, u_prev, meth)
    USE shared_gradU
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs
    !REAL (pr), DIMENSION (2*ne,ng,dim) :: du
    REAL (pr), DIMENSION (dim+3,ng,dim)   :: d2u

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    INTEGER :: face_type, nloc, meth_local,i,shift
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,f_P,f_rho!,fp_u,fp_T,fp_P,fp_rho
    REAL (pr), DIMENSION(nwlt) :: p_prev,p,Uvelp,Uvel_prev,DUvel
    REAL (pr), DIMENSION (ng,dim+3) :: aux_var
    REAL (pr), DIMENSION (dim+3,ng,dim) :: duF
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    CALL compressible_primitive_pert(u_p, u_prev, meth)

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 

  IF(inflow_LODI) THEN

    f_rho(:) = inflow_aux(:,1)
    f_u(:)   = inflow_aux(:,2)
    f_v(:)   = inflow_aux(:,3)
    f_T(:)   = inflow_aux(:,4)/inflow_aux(:,1)
    f_P(:)   = inflow_aux(:,4)

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution

    p(:) = (u_p(:,n_eng) &
         + 0.5_pr*SUM(u_prev(:,n_mom(1:dim))**2,DIM=2)/u_prev(:,n_den)**2*u_p(:,n_den) &
         - SUM(u_prev(:,n_mom(1:dim))*u_p(:,n_mom(1:dim)),DIM=2)/u_prev(:,n_den))*(gamma_inp - 1.0_pr)/F_compress

    Uvel_prev(:) = u_prev(:,n_mom(1))/u_prev(:,n_den)
    DUvel(:)     = (u_p(:,n_mom(1)) - u_p(:,n_den)*Uvel_prev(:))/u_prev(:,n_den)

    aux_var(:,1) = p(:)          ! p'
    aux_var(:,2) = Uvel_prev(:)  ! u
    aux_var(:,3) = DUvel(:)      ! u'
    IF(dim .EQ. 2) THEN
      aux_var(:,dim+2) = u_p(:,n_mom(2))  ! (rho v)'
      aux_var(:,dim+3) = f_u(:)           ! <u>
    ELSE IF(dim .EQ. 3) THEN
      aux_var(:,dim+1) = f_u(:)           ! <u>
      aux_var(:,dim+2) = u_p(:,n_mom(2))  ! (rho v)'
      aux_var(:,dim+3) = u_p(:,n_mom(dim))  ! (rho w)'
    END IF

    CALL c_diff_fast( aux_var(:,1:dim+3), duF(1:dim+3,1:nwlt,1:dim), d2u(1:dim+3,1:nwlt,1:dim), j_lev, nwlt, 1, 10, dim+3, 1, dim+3) !! derivatives are low order downwind or forward-biased

!--Go through all Boundary points that are specified!
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
         !IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points 
          IF( face(1) == -1 ) THEN  !inflow 
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                shift = ng*(n_den-1)
                user_Drhs(shift+iloc(1:nloc)) = -gamma_inp*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(F_compress*duF(1,iloc(1:nloc),1) & 
                                              - sos(iloc(1:nloc))*f_rho(iloc(1:nloc))*duF(3,iloc(1:nloc),1)) &
                                              - duF(dim+2,iloc(1:nloc),2)
                IF(dim .EQ. 3) THEN
                  user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) - duF(dim+3,iloc(1:nloc),3)
                END IF
             END IF
          END IF
       END IF
    END DO

  END IF !inflow_LODI

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradConserv(u_p, ng, ne, 0, .TRUE., .FALSE.)
    ELSE
    ! dual_diff_flag = F, return phys diffs only
    CALL compressible_gradConserv(u_p, ng, ne, 0, .FALSE., .FALSE.)
    END IF
    END IF

    IF ( use_freund_damping ) CALL freund_damping_drhs( user_Drhs, u_p, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs( user_Drhs, u_p, u_prev, j_lev ) 


    IF (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic(u_p,ng,user_Drhs)
    END IF

  END FUNCTION user_Drhs

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!! ****** D-Right Hand Side diag  ******!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy
    REAL (pr), DIMENSION (ng,dim)    :: du_diag, d2u_diag 
    INTEGER :: ie, shift
    !REAL (pr), DIMENSION(ng) :: hyper_mask
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    INTEGER :: face_type, nloc, meth_local,i
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(nwlt) :: p_diag
    REAL (pr), DIMENSION (ng,3) :: aux_var
    REAL (pr), DIMENSION (3,ng,dim) :: duF
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,f_P,f_rho!,fp_u,fp_T
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )

  IF(inflow_LODI) THEN

    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)


    p_diag(:) = 0.5_pr*SUM(u_prev(:,n_mom(1:dim))**2,DIM=2)/u_prev(:,n_den)**2*(gamma_inp - 1.0_pr)/F_compress

    
    f_rho(:) = inflow_aux(:,1)
    f_u(:)   = inflow_aux(:,2)
    f_v(:)   = inflow_aux(:,3)
    f_T(:)   = inflow_aux(:,4)/inflow_aux(:,1)
    f_P(:)   = inflow_aux(:,4)

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution

    !aux_var(:,1) = f_u(:)
    !aux_var(:,2) = u_prev(:,n_mom(1))/u_prev(:,n_den)

    !CALL c_diff_fast( aux_var(:,1:2), duF(1:2,1:nwlt,1:dim), du_dummy(1:2,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 2, 1, 2) !! derivatives are low order downwind or forward-biased

!--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
         !IF( face(1) == -1 .AND. face(2) /= -1 ) THEN  !inflow except wall corner points 
          IF( face(1) == -1 ) THEN  !inflow 
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                shift = ng*(n_den-1)
                user_Drhs_diag(shift+iloc(1:nloc)) = -gamma_inp*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2 & 
                                                   * (F_compress*du_diag(iloc(1:nloc),1)*p_diag(iloc(1:nloc)) & 
                                                   - sos(iloc(1:nloc))*(- f_rho(iloc(1:nloc))*u_prev(iloc(1:nloc),n_mom(1))/u_prev(iloc(1:nloc),n_den)**2*du_diag(iloc(1:nloc),1)))
             END IF
          END IF
       END IF
    END DO

  END IF !inflow_LODI

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 
    
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF


  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (ulocal, p, nlocal, meth)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: ulocal

    REAL (pr), DIMENSION (nlocal) :: temp !, v_t, pres
    REAL (pr), DIMENSION(dim+1, nlocal, dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,dim) :: normal_vec
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag

    INTEGER :: i, j
    INTEGER :: face_type
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: wlt_type, k, j_df, imin, i_bnd, idim

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    REAL (pr) :: floor, tmp1, tmp2, tmp1_old, tmp2_old

!!$    !no projection for compressible flow

    IF (inviscidTop) THEN
       temp(1:nlocal) = (ulocal(1:nlocal,n_eng) - 0.5_pr*SUM(ulocal(1:nlocal,n_mom(1:dim))**2,DIM=2)/ulocal(1:nlocal,n_den))/cv_in(Nspec)/F_compress/ulocal(1:nlocal,n_den)

       !Calculate temperature gradients
       CALL c_diff_fast (temp(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
       CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nlocal, meth, meth, 10)

       !Calculate density gradient
       CALL c_diff_fast (ulocal(:,n_den), du(2,:,:), d2u(2,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)

       DO j = 1, j_lev
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             !IF( face(2) == 1 .AND. face(1) /= -1 ) THEN                                 !top wall (slip BC) except the inflow points
             IF( face(2) == 1 ) THEN                                 !top wall (slip BC) 
                DO wlt_type = MIN(j-1,1),2**dim-1
                   DO j_df = j, j_lev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           tang_dir(1) = 1.0_pr
                           tang_dir(2) = 0.0_pr
                           normal_dir(1) =   tang_dir(2)
                           normal_dir(2) = - tang_dir(1)

                           !Correct wall velocity algebraically by imposing no-penetration boundary condition.
                           tmp1 = ulocal(i_bnd,n_mom(1))*tang_dir(1)+ulocal(i_bnd,n_mom(2))*tang_dir(2) !ut_mag = u_vec*t_vec, magnitude of the tangential velocity
                           ulocal(i_bnd,n_mom(1)) = tmp1*tang_dir(1) ! ut_mag*t1 Dirichlet conditions
                           ulocal(i_bnd,n_mom(2)) = tmp1*tang_dir(2) ! ut_mag*t2 Dirichlet conditions

                           !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=0. It assumes that diagonal term is correct and there is no coupling
                           temp(i_bnd) = temp(i_bnd) - (normal_dir(1)*du(1,i_bnd,1) + normal_dir(2)*du(1,i_bnd,2))/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))

                           !!Correct wall density algebraically
                           !Correct wall density algebraically by imposing drho/dn = 0
                           ulocal(i_bnd,n_den) = ulocal(i_bnd,n_den) - (normal_dir(1)*du(2,i_bnd,1) + normal_dir(2)*du(2,i_bnd,2)) &
                                       /(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2)) 

                           !Correct total energy algebraically
                           ulocal(i_bnd,n_eng) = temp(i_bnd) * cv_in(Nspec) * F_compress * ulocal(i_bnd,n_den) + 0.5_pr*SUM(ulocal(i_bnd,n_mom(1:dim))**2,DIM=1)/ulocal(i_bnd,n_den) !Calculate total energy

                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO

    END IF !inviscidTop
  END SUBROUTINE user_project

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    USE penalization
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (INOUT) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag
    REAL (pr), DIMENSION(nwlt,2) :: integrand_tke
    REAL (pr), DIMENSION(dim) :: sum_tke

    INTEGER :: ie, i, ii, j, jj, idim, step, ixyz(1:dim), ixyz_line(1:dim), i_line, nx_plane, ny_plane
    INTEGER :: j_line_loc, proc, inwlt(1)

    REAL (pr), DIMENSION(1:nwlt,1:dim) :: x_phys
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: result_tmp                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID
    REAL (pr), ALLOCATABLE, DIMENSION(:,:,:) :: x_phys_out                  ! First two indices represents non-adaptive index along X and Y direction, third index represents ID of vars

    LOGICAL :: test_forcewrite

    LOGICAL, SAVE :: first_call = .TRUE.

    x_phys(:,:) = user_mapping(x, nwlt, t )

    !
    ! There is no obstacle in flow
    !

    !PRINT*, 'is allocated: ',ALLOCATED(local_scl)
    !local_scl(n_eng) = local_scl(n_den)
    IF(wlt_filtering) CALL wlt_threshold_filt(u(:,1:n_integrated),local_scl(1:n_integrated),n_integrated,eps_filt)

    !CALL wlt_lowpass_filt(u,n_integrated,j_filtBL)

    IF( additional_lines_active ) THEN

    IF(.NOT. first_call) THEN

    ! 2D case with no need of span-wise average
    IF( dim .EQ. 2 ) THEN

      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      nx_plane = nxyz(1)/step+1-prd(1)
      ny_plane = nxyz(2)/step+1-prd(2)

      IF (ALLOCATED(x_phys_out)) DEALLOCATE(x_phys_out)
      ALLOCATE(x_phys_out(nx_plane, ny_plane,dim))
      IF (ALLOCATED(result_tmp)) DEALLOCATE(result_tmp)
      !ALLOCATE(result_tmp(nx_plane, ny_plane,n_integrated))
      ALLOCATE(result_tmp(nx_plane, ny_plane,n_var))

      x_phys_out = 0.0_pr
      result_tmp = 0.0_pr

      jj = 0
      DO j=0,nxyz(2)-prd(2),STEP
        jj = jj + 1
        ii = 0
        DO i=0,nxyz(1)-prd(1),STEP
          ii = ii + 1
          ixyz(1) = i
          ixyz(2) = j

          CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
          IF (proc.EQ.par_rank) THEN
            CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

            DO idim = 1, dim
                x_phys_out(ii,jj,idim) = x_phys(inwlt(1),idim)
            END DO

            DO ie = 1, n_var
              result_tmp(ii,jj,ie) = u(inwlt(1),ie)
            END DO
            !overwrite 1:n_integrated by mean variables
            result_tmp(ii,jj,1) = u(inwlt(1),n_den_avg)
            result_tmp(ii,jj,1+1:1+dim) = u(inwlt(1),n_mom_avg(1:dim))
            result_tmp(ii,jj,dim+2) = u(inwlt(1),n_eng_avg)

          END IF
          CALL parallel_vector_sum( REAL=x_phys_out(ii,jj,1:dim), LENGTH=dim)
          CALL parallel_vector_sum( REAL=result_tmp(ii,jj,1:n_var), LENGTH=n_var)
        END DO
      END DO

      !
      !check control file <run name>.forcewrite in working directory,
      !
      INQUIRE (FILE = TRIM(file_gen)//'forcewrite',  EXIST=test_forcewrite)

      IF (t  >= twrite .OR. test_forcewrite ) THEN

         IF (par_rank .EQ. 0) THEN 
            !IF (IC_restart_mode .NE. 0) THEN

            OPEN(536, FILE='xy_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')
            OPEN(537, FILE='solutions_2d.dat', STATUS='UNKNOWN', FORM='UNFORMATTED')

            WRITE(536) nx_plane, ny_plane
            WRITE(537) nx_plane, ny_plane

            DO idim = 1,dim
              WRITE(536)((x_phys_out(i,j,idim),i=1,nx_plane),j=1,ny_plane)
            END DO
            DO ie = 1,n_integrated
              WRITE(537)((result_tmp(i,j,ie),i=1,nx_plane),j=1,ny_plane)
            END DO

            CLOSE(536, STATUS='KEEP')
            CLOSE(537, STATUS='KEEP')

           !END IF ! IC_restart_mode

         END IF ! par_rank .EQ. 0

      END IF ! t >= twrite

    END IF !dim .EQ. 2 

    END IF !first_call

    END IF !additional_lines_active

    !PRINT*, 'I am outside!'

    first_call = .FALSE.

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
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: YR, gammR  ! temporary calculation quantities 

    CALL compressible_read_input()
    CALL compressible_mean_read_input()
    CALL freund_read_input() 

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')

    Rel0_inp  = 450.00_pr
    call input_real ('Rel0_inp', Rel0_inp, 'default', 'Rel0_inp: inlet Reynolds Number based on the similarity length scale')

    perturb_amp  = 0.0001_pr
    call input_real ('perturb_amp', perturb_amp, 'default', 'perturb_amp: input perturbation amplitude')

    perturb_freq = 0.0385876_pr ! 450 Hz converted to non dim variables for angular speed
    call input_real ('perturb_freq', perturb_freq, 'default', 'perturb_freq: input perturbation frequency')  

    call input_real    ('den_BL_scale',den_BL_scale,'default','den_BL_scale: scale/coefficient for density Blasius')
    call input_real    ('U_BL_scale',U_BL_scale,'default', 'U_BL_scale: scale/coefficient for U Blasius')
    call input_real    ('V_BL_scale',V_BL_scale,'default', 'V_BL_scale: scale/coefficient for v Blasius')

    eps_filt = 1E-10
    call input_real    ('eps_filt',eps_filt,'default', 'eps_filt: threshold for wlt_threshold_filt')

    outflow_pressure_mean = .FALSE.
    call input_logical ('outflow_pressure_mean',outflow_pressure_mean,'default', 'outflow_pressure_mean: T to use average pressure at outflow ' )

    blasius_mean = .FALSE.
    call input_logical ('blasius_mean',blasius_mean,'default', 'blasius_mean: T to use blasius profile at the inflow for mean u, v and T ' )

    modified_inflow_TS = .FALSE.
    call input_logical ('modified_inflow_TS',modified_inflow_TS,'default', 'modified_inflow_TS: modify the inflow according to the new TS formulation' )  

    wlt_filtering = .FALSE.
    call input_logical ('wlt_filtering',wlt_filtering,'default', 'wlt_filtering: filter wavelet coef on jmax' )

    IC_with_Avg = .FALSE.
    call input_logical ('IC_with_Avg',IC_with_Avg,'default', 'IC_with_Avg: USE Rey Avg values for Initial Condition')

    IC_with_TS = .FALSE.
    call input_logical ('IC_with_TS',IC_with_TS,'default', 'IC_with_TS: Add TS waves on top of the intial condition' )

    enforce_BL_inflow = .FALSE.
    call input_logical ('enforce_BL_inflow',enforce_BL_inflow,'default', 'enforce_BL_inflow: enforce blasius solution at the left (inflow) boundary' )

    inflow_mean = .FALSE.
    call input_logical ('inflow_mean',inflow_mean,'default', 'inflow_mean: T to use mean profiles for inflow BC' )

    inflow_LODI = .TRUE.
    call input_logical ('inflow_LODI',inflow_LODI,'default', 'inflow_LODI: T to use LODI conditions for inflow BC below the sonic line' )

    inflow_NS = .FALSE.
    call input_logical ('inflow_NS',inflow_NS,'default', 'inflow_NS: T to use N-S profiles for inflow BC' )

    inflow_BL = .FALSE.
    call input_logical ('inflow_BL',inflow_BL,'default', 'inflow_BL: T to use B.L. profiles for inflow BC' )

    init_NS = .FALSE.
    call input_logical ('init_NS',init_NS,'default', 'init_NS: T to use N-S solutions for initial fields' )

    init_BL = .FALSE.
    call input_logical ('init_BL',init_BL,'default', 'init_BL: T to use B.L. solutions for initial fields' )

    NeumannOut = .FALSE.
    call input_logical ('NeumannOut',NeumannOut,'default', 'NeumannOut: T to use Neumann BCs at outlet for all unknowns' )

    tvInflow = .FALSE.
    call input_logical ('tvInflow',tvInflow,'default', 'tvInflow: T to use time varying inflow profiles' )
    
    t0_perturb= 0.0_pr
    call input_real ('t0_perturb',t0_perturb,'default',' Initial time to start the perurbation') 

   j_filtBL = j_mx + 1
   call input_integer ('j_filtBL',j_filtBL,'default','  j_filtBL: maximum resolution when filtering is applied')

    pressure_correction = .FALSE.
    call input_logical ('pressure_correction',pressure_correction,'default', 'pressure_correction: T to modify pressure term' )

    adapt_BL_solution = .FALSE.
    call input_logical ('adapt_BL_solution',adapt_BL_solution,'default', 'adapt_BL_solution: adapt to the solution of BL problem' )


    use_mean_freund = .FALSE.
    call input_logical ('use_mean_freund',use_mean_freund,'default', 'use_mean_freund: T to make damping term the mean for inflow BC' )

    !call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

  !!!!!!%%%%%%%%%% SUCTION AND BLOWING %%%%%%%%%%%%%%%%%%%%%%%
    Su_Bl_flag = .FALSE.
    call input_logical ('Su_Bl_flag',Su_Bl_flag,'default', ' Su_Bl_flag: Flag to use Suction and Blowing or not!' )

    su_bl_center = -10.0_pr
    call input_real ('su_bl_center',su_bl_center,'default',' su_bl_center: Suction-Blowing Center')

    su_bl_halfwidth = 0.0_pr
    call input_real ('su_bl_halfwidth',su_bl_halfwidth,'default',' su_bl_halfwidth: Suction-Blowing half width')

    call input_real ('sigma_inp',sigma_inp,'default',' sigma_inp: constant for suction and blowing')


    call input_logical ('adapt_mom_vary',adapt_mom_vary,'stop', ' adapt_mom_vary: if T uses different scale coefficients for differnet momentum components:')

    call input_real    ('momScaleU',momScaleU,'stop',         ' momScaleU: scale/coefficient for U')
    call input_real    ('momScaleV',momScaleV,'stop',         ' momScaleV: scale/coefficient for V')
    call input_real    ('momScaleW',momScaleW,'stop',         ' momScaleW: scale/coefficient for W')  

    call input_logical ('mom_Avg_vary',mom_AVG_vary,'stop',         ' mom_AVG_vary: if T uses different scale coefficients for Average momentum components')
    call input_logical ('mom_flt_vary',mom_flt_vary,'stop',         ' mom_flt_vary: if T uses different scale coefficients for Fluctuation momentum components')
    call input_logical ('mom_init_vary',mom_init_vary,'stop',         ' mom_initvary: if T uses different scale coefficients for Initial momentum components')
    
    call input_real    ('mom_Avg_ScaleU',mom_Avg_ScaleU,'default',       ' U Momentum Average Scale') 
    call input_real    ('mom_Avg_ScaleV',mom_Avg_ScaleV,'default',       ' V Momentum Average Scale') 
    call input_real    ('mom_Avg_ScaleW',mom_Avg_ScaleW,'default',       ' W Momentum Average Scale') 

    call input_real    ('mom_flt_ScaleU',mom_flt_ScaleU,'default',       ' U Momentum Fluctuation Scale') 
    call input_real    ('mom_flt_ScaleV',mom_flt_ScaleV,'default',       ' V Momentum Fluctuation Scale') 
    call input_real    ('mom_flt_ScaleW',mom_flt_ScaleW,'default',       ' W Momentum Fluctuation Scale') 

    call input_real    ('mom_init_ScaleU',mom_init_ScaleU,'default',       ' Initial U Momentum Scale') 
    call input_real    ('mom_init_ScaleV',mom_init_ScaleV,'default',       ' Initial V Momentum Scale') 
    call input_real    ('mom_init_ScaleW',mom_init_ScaleW,'default',       ' Initial W Momentum Scale') 

    call input_integer ('hyper_it_limit',hyper_it_limit,'stop','  hyper_it_limit: number of iterations to apply the hyperbolic viscosity to smooth local instabilities.  hyper_it_limit < 0 for all iterations')
 
    filter_field = .FALSE.
    call input_logical ('filter_field',filter_field,'default', 'filter_field: pre_process stabilization of field by applying lowpass filter once')

    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')

    call input_real ('grav_coeff',grav_coeff,'stop', 'grav_coeff: coefficient for gravity forcing')
    call input_logical ('dynamic_gravity',dynamic_gravity,'stop', 'dynamic_gravity: use dynamic volume forcing to maintain some bulk flow quantity' )

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('saveUtil',saveUtil,'stop', 'saveUtil: saveUtil: save utility variable') 
   
     
    ! channel flow mesh stretchin
    call input_real ('mesh_cluster_param', mesh_cluster_param, 'stop',' mesh_cluster_param: Mesh clustering parameter for curvilinear stretching in boundary layers') 

    call input_real ('height', height, 'stop',' height: wall-normal height of the domain') 

    saveCf = .FALSE.
    call input_logical ('saveCf',saveCf,'default','saveCf: if T adds and saves Cf and yPlus fields')

    IF (par_rank.EQ.0) THEN
       PRINT *, 'Using Re=', Re     
    END IF

    CALL set_F_compress( 1.0_pr/Ma**2 / gamm(1) )
    !CALL set_F_compress( 1.0_pr )
    ! Set properties
    DO i = 1, Nspec
       IF (GRAV) CALL set_body_force(-grav_coeff, i, 1 )  !sign change for forcing in the positive x-direction
       ! All molecular weights set equal
       !CALL set_thermo_props( 1.0_pr, 1.0_pr/MW_in(i) * gamm_loc(i)/(gamm_loc(i)-1.0_pr), gamm_loc(i), i )  ! To consistantly initialize derived thermo properties 
       CALL set_thermo_props( 1.0_pr/MW_in(i) * gamm(i)/(gamm(i)-1.0_pr), 1.0_pr/MW_in(i), i )  ! To consistantly initialize derived thermo properties 
       !CALL set_thermo_props( gamm(i)/(gamm(i)-1.0_pr), 1.0_pr, i )  ! To consistantly initialize derived thermo properties 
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
       !CALL set_conductivity( 1.0_pr/Re/Pra, i ) 
       CALL set_diffusivity( 1.0_pr/Re/Sc, i )
    END DO
    DEALLOCATE( YR )
    DEALLOCATE( gammR )

    grav_coeff_hist = grav_coeff
    Re_bulk_hist = Re
    Re_tau_hist = Re_tau_target 
    
     IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))

     !pi=4.0_pr*ATAN(1.0_pr)
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
     !PRINT*, 'n_var is: ', n_integrated

    gamma_inp = gamm(1)

    ! USE the Recovery temperature
    T_recover = 1.0_pr + SQRT(Pra)*(gamm(1)-1.0_pr)/2.0_pr*Ma*Ma;

    !variable thresholding
    CALL user_read_input__VT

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
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j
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
    INTEGER :: j_line    !minimum j_level at the wall

    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod

    LOGICAL, SAVE :: first_call = .TRUE.

    REAL (pr) :: dt_avg, relax_avg

    REAL (pr) :: y_plus_mx, delta_min, tmp1, tmp2, tmp1_old, tmp2_old
    REAL (pr) :: p_min, p_max, T_min, T_max

 
    IF (saveUtil) u(:,n_util) = 0.0_pr  ! dummy field 
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )

    !CALL print_extrema(u(:,n_mom_avg(1)),nwlt,'this is the exterma before: ')
    CALL compressible_cal_mean( t_local, flag )
    !CALL print_extrema(u(:,n_mom_avg(1)),nwlt,'this is the exterma after: ')

    IF ( saveCf) THEN 
       CALL u_tau_y_plus_sfield(nwlt, u(:, n_cf), u(:, n_yPlus)) 
    END IF

    dt_avg = ABS( t_local - avg_timestart )
    IF (exp_avg) THEN
      relax_avg = dt / avg_timescale
    ELSE
      relax_avg = dt / (dt_avg + dt)
    END IF

    IF (saveReyAvgInt ) THEN
      IF( (restart_ReyAvg .OR. IC_restart_mode==0) .AND. first_call ) THEN

        IF (saveCf) THEN 
        u(:,n_cf_avg) = u(:,n_cf)
        u(:,n_yPlus_avg) = u(:,n_yPlus)
        END IF

      END IF

      IF(flag == 1) THEN

      IF (saveCf) THEN 
      u(:,n_cf_avg) =    ( 1.0_pr - relax_avg ) * u(:,n_cf_avg)    + ( relax_avg ) * u(:,n_cf) 
      u(:,n_yPlus_avg) = ( 1.0_pr - relax_avg ) * u(:,n_yPlus_avg) + ( relax_avg ) * u(:,n_yPlus)
      END IF
      
      END IF !flag

    END IF !saveReyAvgInt

      IF(flag == 1) THEN

         p_min = MINVAL(u(:,n_prs)); tmp1_old = p_min
         p_max = MAXVAL(u(:,n_prs)); tmp2_old = p_max
         CALL parallel_global_sum( REALMINVAL = p_min )
         CALL parallel_global_sum( REALMAXVAL = p_max )

         IF (tmp1_old == p_min) THEN
           i = MINLOC( u(:,n_prs), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'p min at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, T', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_temp)
         END IF

         IF (tmp2_old == p_max) THEN
           i = MAXLOC( u(:,n_prs), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'p max at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, T', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_temp)
         END IF

         T_min = MINVAL(u(:,n_temp)); tmp1_old = T_min
         T_max = MAXVAL(u(:,n_temp)); tmp2_old = T_max
         CALL parallel_global_sum( REALMINVAL = T_min )
         CALL parallel_global_sum( REALMAXVAL = T_max )

         IF (tmp1_old == T_min) THEN
           i = MINLOC( u(:,n_temp), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'T min at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, P', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_prs)
         END IF

         IF (tmp2_old == T_max) THEN
           i = MAXLOC( u(:,n_temp), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'T max at', u(i, n_map(1:dim)), ' w/ distw, mom, rho, P', distw_t(i), u(i,n_mom(:)), u(i,n_den), u(i,n_prs)
         END IF

         tmp1 = MINVAL(u(:,n_den)); tmp1_old = tmp1
         tmp2 = MAXVAL(u(:,n_den)); tmp2_old = tmp2
         CALL parallel_global_sum( REALMINVAL = tmp1 )
         CALL parallel_global_sum( REALMAXVAL = tmp2 )

         IF (tmp1_old == tmp1) THEN
           i = MINLOC( u(:,n_den), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'rho min at', u(i, n_map(1:dim)), ' w/ distw, mom, P, T', distw_t(i), u(i,n_mom(:)), u(i,n_prs), u(i,n_temp)
         END IF

         IF (tmp2_old == tmp2) THEN
           i = MAXLOC( u(:,n_den), DIM=1)
           WRITE(*, '(A, '//CHAR(ICHAR('0')+dim)//'(1x, es12.4), A, 7(1x, es12.4))'), &
                'rho max at', u(i, n_map(1:dim)), ' w/ distw, mom, P, T', distw_t(i), u(i,n_mom(:)), u(i,n_prs), u(i,n_temp)
         END IF


         IF(par_rank == 0 ) THEN 
             PRINT *, '*********************************************************'
             PRINT *, 'rho min       ', tmp1,                       'rho max        ', tmp2 
             PRINT *, 'p   min       ', p_min,                      'p   max        ', p_max
             PRINT *, 'T   min       ', T_min,                      'T   max        ', T_max
             PRINT *,'**********************************************************'
         END IF

       END IF ! flag

    first_call = .FALSE.
        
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

       IF (adapt_BL_solution) THEN
           scl(n_BL_den) = den_BL_scale
	   scl(n_BL_vel(1)) = U_BL_scale !1.0E-5
           scl(n_BL_vel(2)) = V_BL_scale !100.0
       END IF
       
    END IF

    !IF( .NOT. ALLOCATED(local_scl) ) ALLOCATE( local_scl(1:ne_local) )
    local_scl(1:ne_local) = scl(1:ne_local)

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

    INTEGER                    :: i, idim
    REAL (pr), DIMENSION(nwlt,dim) :: cfl
    REAL (pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr)                  :: min_h
    REAL (pr) :: min_w, max_w
    REAL (pr) :: inv_vortex_timescale, cfl_vortex

    use_default = .FALSE.
    CALL compressible_cal_cfl (use_default, ulocal, cfl_out)
    IF ( ( use_freund_damping .OR. use_freund_convect) .AND. time_integration_method == TIME_INT_RK ) THEN
       cfl_out = MAX( cfl_out, freund_cal_cfl() )
    END IF
    
    IF(dim .EQ. 3) THEN
       min_w = MINVAL(ulocal(:,n_mom(dim))/ulocal(:,n_den))
       max_w = MAXVAL(ulocal(:,n_mom(dim))/ulocal(:,n_den))
       CALL parallel_global_sum(REALMINVAL=min_w)
       CALL parallel_global_sum(REALMAXVAL=max_w)
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, '**********************************************************'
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
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc
  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam

    user_sound_speed(:) = calc_speed_of_sound( u, nwlt, neq )

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process(flag)
    USE variable_mapping
    USE shared_gradU
    IMPLICIT NONE
    INTEGER , INTENT(IN), OPTIONAL :: flag ! 0- called during adaption to IC, 1 called during main integration loop

    REAL (pr), DIMENSION(1:nwlt,1:n_integrated) :: u_tmp 
    INTEGER :: i, l
    REAL (pr), DIMENSION(nwlt) :: mu_loc, Uvel, Temperature
!    REAL (pr), DIMENSION(nwlt) :: Pressure 
    REAL (pr)                  :: a0_in, cv_loc
    REAL (pr)                  :: tmp1, tmp2, tmp3
    REAL (pr)                  :: rho_m_before, rho_m_after,Inflow_time
    
    !! for inflow BL
    REAL (pr), DIMENSION (nwlt) :: f_v,f_u,f_rho,eta_temp!,p_correctedF
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys
    REAL (pr), DIMENSION(4,nwlt,dim) :: duF,d2u 

    REAL (pr), DIMENSION (nwlt,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used

    REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho
    REAL (pr), DIMENSION (nwlt) :: distance_t

    REAL(pr), DIMENSION (nwlt) :: sos, Ma_loc, pres

    x_phys(:,:) = user_mapping(x,nwlt,t)

    CALL compressible_pre_process()

    IF (use_freund_convect .OR. (hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) ) THEN
    IF (hypermodel .NE. 0) THEN
    ! dual_diff_flag = T, return both comp and phys diffs.
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .TRUE., .FALSE.)
    ELSE
    ! dual_diff_flag = F, return phys diffs only.
    CALL compressible_gradU_pre_process(nwlt, n_integrated, .FALSE., .FALSE.)
    END IF
    END IF

    distance_t(:) = u(:,n_map(2))
    IF( ALLOCATED(distw_t) )       DEALLOCATE( distw_t )
    ALLOCATE( distw_t(1:nwlt) )
    distw_t = MAX(distance_t, 1.0e-12) !pass true wall distance to URANS module 
 
    CALL get_local_h_phys (nwlt)

    !IF( ALLOCATED(BL_fields) )       DEALLOCATE( BL_fields )
    !ALLOCATE( BL_fields(1:nwlt,3) )
    !BL_fields(:,1)= u(:,n_BL_den)   
    !BL_fields(:,2)= u(:,n_BL_vel(1))
    !BL_fields(:,3)= u(:,n_BL_vel(2))    

    !!!!!!! WALL correction for Adiabatic WALL
    !IF( ALLOCATED(T_wall) ) DEALLOCATE( T_wall )
    !ALLOCATE( T_wall(nwlt) )
    !T_wall = 1.0_pri



     IF( ALLOCATED(uwall) ) DEALLOCATE( uwall )
     ALLOCATE( uwall(1:nwlt) )
     
     uwall = 0.0_pr
     eta_temp(:) = 0.0_pr

     IF(Su_Bl_flag) THEN
        !!! CREATE the domain for Suction and Blowing
        WHERE     (x_phys(:,1) .GE. (su_bl_center - su_bl_halfwidth) .AND. x_phys(:,1) .LE. su_bl_center) 
           
           eta_temp(:) = (x_phys(:,1) - (su_bl_center - su_bl_halfwidth))/su_bl_halfwidth

           uwall(:) = 15.1875_pr*eta_temp**5 - 35.4375_pr*eta_temp**4 + 20.25_pr*eta_temp**3
       
        ELSEWHERE (x_phys(:,1) .LE. (su_bl_center + su_bl_halfwidth) .AND. x_phys(:,1) .GE. su_bl_center)
           
           eta_temp(:) = ((su_bl_center + su_bl_halfwidth) - x_phys(:,1))/su_bl_halfwidth

           uwall(:)    = -1.0_pr*(15.1875_pr*eta_temp**5 - 35.4375_pr*eta_temp**4 + 20.25_pr*eta_temp**3)
       
        ENDWHERE
        
        
!!$       uwall(1:nwlt) = EXP(-(x_phys(:,1) - su_bl_center)**2/2.0_pr/sigma_inp)*perturb_amp*SIN(perturb_freq*(t - t0_perturb))    
        uwall(1:nwlt) = uwall(1:nwlt)*perturb_amp*SIN(perturb_freq*(t - t0_perturb))
        uwall(1:nwlt) = uwall(1:nwlt)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr))/(PI/perturb_freq/2.0_pr)))
        !PRINT*, 'maximum of U wall is: ', su_bl_center 
     END IF


    !!! DETERMINE THE WALL TEMPERATURE FOR ADIABATIC WALL
    !!IF(ALLOCATED(T_wall)) DEALLOCATE(T_wall)
    !!ALLOCATE(T_wall(nwlt))

!!$    T_wall = calc_temperature( u(1:nwlt,1:n_integrated), nwlt, n_integrated )
!!$    CALL c_diff_fast( T_wall, duF(1,1:nwlt,1:dim), d2u(1,1:nwlt,1:dim), j_lev,nwlt, 4, 10, 1, 1, 1)
!!$    CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nwlt, 4, 1, 10)
!!$    T_wall(:) = T_wall(:) - 1.0_pr/du_diag(:,2)*duF(1,1:nwlt,2)
!!$    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!



    !edge_shift  = SQRT(Rel0_inp**2/Re)

    IF( ALLOCATED(inflow_aux) ) DEALLOCATE( inflow_aux )
    ALLOCATE( inflow_aux(nwlt,dim+2) )

    !! Calculate mean u, v, pressure and temperature
    IF(.NOT. saveReyAvgInt) CALL error('The inflow_aux requires the time-averaged conserative variables')

   !IF (inflow_mean) THEN
   !	inflow_aux(:,1) = u(1:nwlt,n_den_avg)
   !	inflow_aux(:,2) = u(1:nwlt,n_mom_avg(1))/u(1:nwlt,n_den_avg)
   !	inflow_aux(:,3) = u(1:nwlt,n_mom_avg(2))/u(1:nwlt,n_den_avg)
   !	inflow_aux(:,4) = u(1:nwlt,n_prs_avg)
   !ELSE !! USE blasius solution
   !    inflow_aux(:,1) = u(1:nwlt,n_BL_den)
   !	inflow_aux(:,2) = u(1:nwlt,n_BL_vel(1))
   !	inflow_aux(:,3) = u(1:nwlt,n_BL_vel(2))
   !	inflow_aux(:,4) = 1.0_pr
   !END IF

    IF (inflow_mean) THEN

       inflow_aux(:,1) = u(:,n_den_avg)
       inflow_aux(:,2) = u(:,n_mom_avg(1)) / u(:,n_den_avg)
       inflow_aux(:,3) = u(:,n_mom_avg(2)) / u(:,n_den_avg)
    IF(n_prs_avg .EQ. 0) THEN
       inflow_aux(:,4) =(u(:,n_eng_avg) - 0.5_pr*SUM(u(:,n_mom_avg(1:dim))**2,DIM=2)/u(:,n_den_avg))/(cv_in(Nspec)/R_in(Nspec)*F_compress)
    ELSE
       inflow_aux(:,4) = u(:,n_prs_avg)
    END IF

    ELSE IF (init_NS) THEN

       inflow_aux(:,1) = u(:,n_den_init)
       inflow_aux(:,2) = u(:,n_mom_init(1))/u(:,n_den_init)
       inflow_aux(:,3) = u(:,n_mom_init(2))/u(:,n_den_init)
       inflow_aux(:,4) =(u(:,n_eng_init) - 0.5_pr*SUM(u(:,n_mom_init(1:2))**2,dim=2)/u(:,n_den_init))/(cv_in(Nspec)/R_in(Nspec)*F_compress)

    ELSE IF (init_BL) THEN

       inflow_aux(:,1) = u(:,n_BL_den)
       inflow_aux(:,2) = u(:,n_BL_vel(1))
       inflow_aux(:,3) = u(:,n_BL_vel(2))
       inflow_aux(:,4) = 1.0_pr

    END IF 



  !Prescribing freund_damping_target_varying fields
  IF (use_freund_damping) THEN

    IF( ALLOCATED(freund_damping_target_varying) ) DEALLOCATE( freund_damping_target_varying )
    ALLOCATE( freund_damping_target_varying(nwlt,2,dim,n_integrated) )
    freund_damping_target_varying = 0.0_pr 

    !! USE mean for the inflow or Blasius (Default)
    IF (use_mean_freund) THEN
       freund_damping_target_varying(1:nwlt,1,1,n_den) = u(1:nwlt,n_den_avg)
       freund_damping_target_varying(1:nwlt,1,1,n_mom(1:dim)) = u(1:nwlt,n_mom_avg(1:dim))
       freund_damping_target_varying(1:nwlt,1,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) & 
                                                       + u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress 
    ELSE IF (init_NS) THEN
       freund_damping_target_varying(1:nwlt,1,1,n_den) = u(:,n_den_init)
       freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = u(:,n_mom_init(1))
       freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = u(:,n_mom_init(2))
       freund_damping_target_varying(1:nwlt,1,1,n_eng) = u(:,n_eng_init)
      !freund_damping_target_varying(1:nwlt,1,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
      !                                                + inflow_aux(:,4)/(gamma_inp - 1.0_pr)*F_compress 
    ELSE IF (init_BL) THEN
       !CALL map_freund_inflow(freund_damping_target_varying(1:nwlt,1,1,n_den:n_mom(2)), nwlt, 3)
       freund_damping_target_varying(1:nwlt,1,1,n_den) = u(:,n_BL_den)
       freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = u(:,n_BL_den)*u(:,n_BL_vel(1))
       freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = u(:,n_BL_den)*u(:,n_BL_vel(2))
       freund_damping_target_varying(1:nwlt,1,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                       + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress
       !freund_damping_target_varying(1:nwlt,1,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_BL_vel(1):n_BL_vel(dim))**2.0_pr, DIM=2)*u(1:nwlt,n_BL_den) &
       !                                                + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress
    END IF

       !! ************ YMAX Region: free stream ********* !!
       freund_damping_target_varying(1:nwlt,2,2,n_den)    = freund_damping_target_varying(1:nwlt,1,1,n_den) 
       freund_damping_target_varying(1:nwlt,2,2,n_mom(1)) = freund_damping_target_varying(1:nwlt,1,1,n_mom(1))!/freund_damping_target_varying(1:nwlt,1,1,n_den)*u(1:nwlt,n_den) 
       freund_damping_target_varying(1:nwlt,2,2,n_mom(2)) = freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) 
       freund_damping_target_varying(1:nwlt,2,2,n_eng)    = freund_damping_target_varying(1:nwlt,1,1,n_eng)   
       
!! ************ XMAX Region: Outflow stream ********* !!
       !outflow target fields: no density or momentum

       !speed of sound & local Ma
       sos(:) = calc_speed_of_sound( u(:,1:n_integrated), nwlt, n_integrated )
       Ma_loc = SQRT(SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den)**2)/sos(:)

       IF (outflow_pressure_mean) THEN
          pres(:) = u(1:nwlt,n_prs_avg)
         !freund_damping_target_varying(1:nwlt,2,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
         !                                                + u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
       ELSE IF (init_NS) THEN
          pres(:) = inflow_aux(:,4)
         !freund_damping_target_varying(1:nwlt,2,1,n_eng) = u(:,n_eng_init)
         !freund_damping_target_varying(1:nwlt,2,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) & 
         !                                                + inflow_aux(:,4)/(gamma_inp - 1.0_pr)*F_compress 
       ELSE IF (init_BL) THEN
          pres(:) = 1.0_pr
         !freund_damping_target_varying(1:nwlt,2,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
         !                                               !+ u(1:nwlt,n_prs)/(gamma_inp - 1.0_pr)*F_compress !!+ u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
         !                                                + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress !!+ u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
       END IF

       WHERE(Ma_loc(1:nwlt) .GE. 1.0_pr)
         freund_damping_target_varying(1:nwlt,2,1,n_eng) = u(1:nwlt,n_eng)
       ELSE WHERE(Ma_loc(1:nwlt) .LT. 1.0_pr) ! Below the sonic line, i.e. in the subsonic region, back pressure is imposed
         freund_damping_target_varying(1:nwlt,2,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) & 
                                                         + pres(1:nwlt)/(gamma_inp - 1.0_pr)*F_compress 
       END WHERE
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!!! This is used for derivative calculation in the convective part for the max zones
!!! - Xuan: Why is it use_freund_convect??? And why is it the freund target field in the YMIN region (at the wall)???
!!$    IF (use_freund_convect) THEN
!!$       freund_damping_target_varying(1:nwlt,1,2,n_den) = u(:,n_BL_den)
!!$       freund_damping_target_varying(1:nwlt,1,2,n_mom(1)) = u(:,n_BL_den)*u(:,n_BL_vel(1))
!!$       freund_damping_target_varying(1:nwlt,1,2,n_mom(2)) = u(:,n_BL_den)*u(:,n_BL_vel(2))
!!$       freund_damping_target_varying(1:nwlt,1,2,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_BL_vel(1):n_BL_vel(2))**2.0_pr,DIM=2)*u(1:nwlt,n_BL_den) &
!!$                                                       + 1.0_pr/(gamma_inp -1.0_pr)*F_compress
!!$
!!$!       freund_damping_target_varying(1:nwlt,1,2,1:n_integrated) = freund_damping_target_varying(1:nwlt,1,1,1:n_integrated)
!!$    END IF

  END IF !use_freund_damping


!!$    IF( ALLOCATED(p_corrected) ) DEALLOCATE( p_corrected )
!!$    ALLOCATE( p_corrected(nwlt,1) )
!!$    !MAXVAL(x_phys(:,1))
!!$    !CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
!!$
!!$    !p_corrected(:,1) = 1.0_pr - p_drop/1000.0_pr*SQRT(x_phys(:,1))
!!$     p_corrected(:,1) = 1.0_pr
!!$
!!$!! Incoming charactrestics calculated from inside using 0th order extrapolation
!!$    !
!!$    !p_corrected(:,1) = calc_pressure( u , nwlt, n_integrated ) 
!!$
!!$    !p_corrected(1:nwlt,1) = u(1:nwlt,n_den   ) !! Density field
!!$    !p_corrected(1:nwlt,2) = u(1:nwlt,n_mom(1))/u(1:nwlt,n_den) !! U velocity 
!!$    !p_corrected(1:nwlt,3) = u(1:nwlt,n_mom(2))/u(1:nwlt,n_den) !! V Velocity from Blasius
!!$    !p_corrected(1:nwlt,4) = u(1:nwlt,n_temp ) !! Temperature field
!!$
!!$    !! zeroth order approximation for the top region for rho, rho U, and Temp
!!$    !CALL c_diff_fast( p_corrected, duF(1,1:nwlt,1:dim), d2u(1,1:nwlt,1:dim), j_lev, nwlt, 2, 10, 1, 1, 1)
!!$    !CALL c_diff_diag( du_diag, d2u_diag, j_lev, nwlt, 2, 1, 10)
!!$
!!$    !p_corrected(1:nwlt,1) = - p_corrected(1:nwlt,1) + 1.0_pr/du_diag(:,1)*duF(1,1:nwlt,1) 
!!$    !p_corrected(1:nwlt,2) = p_corrected(1:nwlt,2) - 1.0_pr/du_diag(:,2)*duF(2,1:nwlt,2)  
!!$    !p_corrected(1:nwlt,3) = p_corrected(1:nwlt,3) - 1.0_pr/du_diag(:,2)*duF(3,1:nwlt,2)   
    
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
    IMPLICIT NONE

!!!!!!!!!!!!!!!!!1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   
    INTEGER :: ie,i
    !!-- Aux. vars for BL problem
    REAL (pr), DIMENSION (nwlt) :: f_v,f_u,S_eng
!!!!!!

    CALL compressible_post_process() 
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 

IF(enforce_BL_inflow) THEN
    f_u(:)   = u(:,n_BL_vel(1)) !! U velocity
    f_v(:)   = u(:,n_BL_vel(2)) !! U velocity
    S_eng(:) = 1.0_pr/u(:,n_BL_den) !! U velocity

   DO ie = 1, n_integrated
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
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! Left Boundary or X_min: Inflow boundary conidtions [Similarity Solution given initial thickness]
                IF( face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN
                   IF(ie == n_mom(1)) THEN  !Momentums
                      u(iloc(1:nloc),ie) = u(iloc(1:nloc),n_den)*f_u(iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_mom(2)) THEN  !Momentums
                      u(iloc(1:nloc),ie) = u(iloc(1:nloc),n_den)*f_v(iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(dim == 3 .AND. ie == n_mom(dim)) THEN  !Momentums
                      u(iloc(1:nloc),ie) = 0.0_pr                                        !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      u(iloc(1:nloc),ie) = u(iloc(1:nloc),n_den)*(S_eng(iloc(1:nloc))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2))       !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
             END IF
          END IF
       END DO
    END DO
END IF

    !variable thresholding
    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN 
      IF (uni_base) CALL user_post_process__VT(1) !VT with uniform base field. Used for inviscid BC.
    END IF

  END SUBROUTINE user_post_process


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

!!S  FUNCTION  map_initial_inflow(type_u)
!!S    USE variable_mapping
!!S    IMPLICIT NONE
!!S    INTEGER, INTENT (IN) :: type_u !! type_u is either 2,3 or 5
!!S    !INTEGER,INTENT (IN),DIMENSION(nwlt) :: iloc
!!S    INTEGER :: ii,jj,iii
!!S    
!!S    REAL (pr), DIMENSION (nwlt) :: map_initial_inflow,eta_temp
!!S    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4
!!S    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,edge_shift,maxval_v
!!S    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 
!!S
!!S    x_phys(:,:) = user_mapping(x, nwlt, t)
!!S        
!!S    IF (type_u /=2 .AND. type_u /=3 .AND. type_u /=5) THEN
!!S       PRINT*, 'There is a problem in type_u for inflow BC'
!!S       STOP(-1)
!!S    END IF
!!S
!!S    maxval_v = MAXVAL(Finp(:,3))
!!S    CALL parallel_global_sum( REALMAXVAL=maxval_v )
!!S	
!!S    edge_shift  = Rel0_inp**2/Re
!!S    
!!S    map_initial_inflow(:) = 0.0_pr	
!!S    
!!S    DO jj=1,nwlt
!!S
!!S      !IF (x_phys(jj,1) < 1.0_pr) THEN !! only do for negative x
!!S
!!S       !eta_temp(jj) = x_phys(jj,2)/(x_phys(jj,1) + edge_shift)*SQRT(Re)*SQRT(edge_shift +x_phys(jj,1))
!!S       
!!S       eta_temp(jj) = x_phys(jj,2)*SQRT(Re)/SQRT(edge_shift + x_phys(jj,1))
!!S       !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)
!!S       
!!S       IF (eta_temp(jj) .LE. 40.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
!!S          DO ii=2,99
!!S             IF(ABS(eta_temp(jj) -  Finp(ii,1)) .LE. 1e-6) THEN !!! Exactly equal
!!S                
!!S                map_initial_inflow(jj) = Finp(ii,type_u) 
!!S                EXIT
!!S             ELSEIF (eta_temp(jj) > Finp(ii,1) .AND. eta_temp(jj) < Finp(ii+1,1)) THEN !!! other points                
!!S
!!S                Coef_tot1 = (Finp(ii-1,1) - Finp(ii  ,1))*(Finp(ii-1,1) - Finp(ii+1,1))*(Finp(ii-1,1) - Finp(ii+2,1));
!!S                Coef_tot2 = (Finp(ii,1  ) - Finp(ii-1,1))*(Finp(ii,1  ) - Finp(ii+1,1))*(Finp(ii  ,1) - Finp(ii+2,1));
!!S                Coef_tot3 = (Finp(ii+1,1) - Finp(ii-1,1))*(Finp(ii+1,1) - Finp(ii  ,1))*(Finp(ii+1,1) - Finp(ii+2,1));
!!S                Coef_tot4 = (Finp(ii+2,1) - Finp(ii-1,1))*(Finp(ii+2,1) - Finp(ii  ,1))*(Finp(ii+2,1) - Finp(ii+1,1));
!!S                
!!S                lambda1 =         (eta_temp(jj) - Finp(ii  ,1));
!!S                lambda1 = lambda1*(eta_temp(jj) - Finp(ii+1,1));
!!S                lambda1 = lambda1*(eta_temp(jj) - Finp(ii+2,1));
!!S                
!!S                lambda2 =         (eta_temp(jj) - Finp(ii-1,1));
!!S                lambda2 = lambda2*(eta_temp(jj) - Finp(ii+1,1));
!!S                lambda2 = lambda2*(eta_temp(jj) - Finp(ii+2,1));
!!S                
!!S                lambda3 =         (eta_temp(jj) - Finp(ii-1,1));
!!S                lambda3 = lambda3*(eta_temp(jj) - Finp(ii  ,1));
!!S                lambda3 = lambda3*(eta_temp(jj) - Finp(ii+2,1));
!!S                
!!S                lambda4 =         (eta_temp(jj) - Finp(ii-1,1));
!!S                lambda4 = lambda4*(eta_temp(jj) - Finp(ii  ,1));
!!S                lambda4 = lambda4*(eta_temp(jj) - Finp(ii+1,1));
!!S                
!!S                lambda1 = lambda1/Coef_tot1;
!!S                lambda2 = lambda2/Coef_tot2;
!!S                lambda3 = lambda3/Coef_tot3;
!!S                lambda4 = lambda4/Coef_tot4;
!!S                
!!S                map_initial_inflow(jj) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
!!S                
!!S                EXIT
!!S             END IF
!!S          END DO
!!S          !! Set the initial points
!!S          IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN !!! INITIAL points
!!S             !!ii = 3 change index for interpolation
!!S             iii = 2
!!S             Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*(Finp(iii-1,1) - Finp(iii+1,1))*(Finp(iii-1,1) - Finp(iii+2,1));
!!S             Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*(Finp(iii,1  ) - Finp(iii+1,1))*(Finp(iii  ,1) - Finp(iii+2,1));
!!S             Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*(Finp(iii+1,1) - Finp(iii  ,1))*(Finp(iii+1,1) - Finp(iii+2,1));
!!S             Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*(Finp(iii+2,1) - Finp(iii  ,1))*(Finp(iii+2,1) - Finp(iii+1,1));
!!S             
!!S             lambda1 =         (eta_temp(jj) - Finp(iii  ,1));
!!S             lambda1 = lambda1*(eta_temp(jj) - Finp(iii+1,1));
!!S             lambda1 = lambda1*(eta_temp(jj) - Finp(iii+2,1));
!!S             
!!S             lambda2 =         (eta_temp(jj) - Finp(iii-1,1));
!!S             lambda2 = lambda2*(eta_temp(jj) - Finp(iii+1,1));
!!S             lambda2 = lambda2*(eta_temp(jj) - Finp(iii+2,1));
!!S             
!!S             lambda3 =         (eta_temp(jj) - Finp(iii-1,1));
!!S             lambda3 = lambda3*(eta_temp(jj) - Finp(iii  ,1));
!!S             lambda3 = lambda3*(eta_temp(jj) - Finp(iii+2,1));
!!S             
!!S             lambda4 =         (eta_temp(jj) - Finp(iii-1,1));
!!S             lambda4 = lambda4*(eta_temp(jj) - Finp(iii  ,1));
!!S             lambda4 = lambda4*(eta_temp(jj) - Finp(iii+1,1));
!!S             
!!S             lambda1 = lambda1/Coef_tot1;
!!S             lambda2 = lambda2/Coef_tot2;
!!S             lambda3 = lambda3/Coef_tot3;
!!S             lambda4 = lambda4/Coef_tot4;
!!S
!!S
!!S             map_initial_inflow(jj) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!S                        
!!S          END IF
!!S          IF (eta_temp(jj) > Finp(100,1) .AND. eta_temp(jj) < Finp(101,1)) THEN !!! FINAL points
!!S             !!ii = 100 change index for interpolation
!!S             iii = 99
!!S             Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*(Finp(iii-1,1) - Finp(iii+1,1))*(Finp(iii-1,1) - Finp(iii+2,1));
!!S             Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*(Finp(iii,1  ) - Finp(iii+1,1))*(Finp(iii  ,1) - Finp(iii+2,1));
!!S             Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*(Finp(iii+1,1) - Finp(iii  ,1))*(Finp(iii+1,1) - Finp(iii+2,1));
!!S             Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*(Finp(iii+2,1) - Finp(iii  ,1))*(Finp(iii+2,1) - Finp(iii+1,1));
!!S             
!!S             lambda1 =         (eta_temp(jj) - Finp(iii  ,1));
!!S             lambda1 = lambda1*(eta_temp(jj) - Finp(iii+1,1));
!!S             lambda1 = lambda1*(eta_temp(jj) - Finp(iii+2,1));
!!S             
!!S             lambda2 =         (eta_temp(jj) - Finp(iii-1,1));
!!S             lambda2 = lambda2*(eta_temp(jj) - Finp(iii+1,1));
!!S             lambda2 = lambda2*(eta_temp(jj) - Finp(iii+2,1));
!!S             
!!S             lambda3 =         (eta_temp(jj) - Finp(iii-1,1));
!!S             lambda3 = lambda3*(eta_temp(jj) - Finp(iii  ,1));
!!S             lambda3 = lambda3*(eta_temp(jj) - Finp(iii+2,1));
!!S             
!!S             lambda4 =         (eta_temp(jj) - Finp(iii-1,1));
!!S             lambda4 = lambda4*(eta_temp(jj) - Finp(iii  ,1));
!!S             lambda4 = lambda4*(eta_temp(jj) - Finp(iii+1,1));
!!S             
!!S             lambda1 = lambda1/Coef_tot1;
!!S             lambda2 = lambda2/Coef_tot2;
!!S             lambda3 = lambda3/Coef_tot3;
!!S             lambda4 = lambda4/Coef_tot4;
!!S
!!S             map_initial_inflow(jj) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!S          END IF
!!S
!!S       IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
!!S                   map_initial_inflow(jj) = Finp(1,type_u)
!!S       END IF
!!S
!!S       ELSE !! Free stream points
!!S
!!S          IF (type_u .EQ. 2) THEN
!!S             map_initial_inflow(jj) = 1.0_pr
!!S          ELSE IF (type_u .EQ. 3) THEN
!!S             map_initial_inflow(jj) = maxval_v !0.00101390_pr
!!S          ELSE
!!S             map_initial_inflow(jj) = 1.0_pr
!!S          END IF
!!S          
!!S       END IF
!!S
!!S       IF (type_u .EQ. 2) THEN
!!S          map_initial_inflow(jj) = MIN(map_initial_inflow(jj),1.0_pr)
!!S       ELSE IF (type_u .EQ. 3) THEN
!!S          !map_initial_inflow(jj) =  map_initial_inflow(jj)*SQRT(Re*0.698_pr/0.00138643_pr)/SQRT(Re*0.698_pr/0.00138643_pr)
!!S          map_initial_inflow(jj) =  map_initial_inflow(jj)*100.0_pr/SQRT(Re)/SQRT(x_phys(jj,1) + edge_shift) 
!!S       ELSE
!!S          map_initial_inflow(jj) = 1.0_pr/map_initial_inflow(jj) !! change Tepmerature to density 
!!S       END IF
!!S
!!S    !END IF !! TEST
!!S
!!S    END DO
!!S
!!S  END FUNCTION map_initial_inflow

!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!!$  SUBROUTINE  map_freund_inflow(u_freund, nlocal, ne_local)
!!$    USE variable_mapping
!!$    IMPLICIT NONE
!!$    INTEGER :: type_u !! type_u is either 2,3 or 5
!!$    INTEGER, INTENT (IN) :: nlocal
!!$    INTEGER, INTENT (IN) :: ne_local
!!$    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT)  :: u_freund
!!$
!!$    INTEGER :: ii,jj,iii
!!$    
!!$    REAL (pr), DIMENSION (nwlt) :: eta_temp
!!$    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4,tmpxyz
!!$    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,edge_shift,maxval_v
!!$    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 
!!$
!!$    x_phys(:,:) = user_mapping(x, nwlt, t)
!!$        
!!$    !IF (type_u /=2 .AND. type_u /=3 .AND. type_u /=5) THEN
!!$    !   PRINT*, 'There is a problem in type_u for inflow BC'
!!$    !   STOP(-1)
!!$    !END IF
!!$
!!$    maxval_v = MAXVAL(Finp(:,3))
!!$    CALL parallel_global_sum( REALMAXVAL=maxval_v )	
!!$    edge_shift  = Rel0_inp**2/Re	
!!$    
!!$    DO jj=1,nlocal
!!$
!!$       !! Find the similarity length (at x=0)       
!!$       !eta_temp(jj) = x_phys(jj,2)*SQRT(Re)/SQRT(edge_shift)
!!$       tmpxyz = x_phys(jj,1)
!!$       !IF(tmpxyz .LE. 0.0_pr) tmpxyz = 0.0_pr
!!$
!!$          eta_temp(jj) = x_phys(jj,2)*SQRT(Re)/SQRT(edge_shift + tmpxyz)
!!$       
!!$          IF (eta_temp(jj) .LE. 16.92_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
!!$             DO ii=2,99
!!$                IF(ABS(eta_temp(jj) -  Finp(ii,1)) .LE. 1e-8) THEN !!! Exactly equal
!!$                
!!$		   type_u = 2
!!$                   u_freund(jj,type_u) = Finp(ii,type_u) 
!!$		   type_u = 3
!!$                   u_freund(jj,type_u) = Finp(ii,type_u)
!!$		   type_u = 5
!!$                   u_freund(jj,1) = Finp(ii,type_u)
!!$
!!$                   EXIT
!!$                ELSEIF (eta_temp(jj) > Finp(ii,1) .AND. eta_temp(jj) < Finp(ii+1,1)) THEN !!! other points
!!$                
!!$                   Coef_tot1 = (Finp(ii-1,1) - Finp(ii  ,1))*(Finp(ii-1,1) - Finp(ii+1,1))*(Finp(ii-1,1) - Finp(ii+2,1));
!!$                   Coef_tot2 = (Finp(ii,1  ) - Finp(ii-1,1))*(Finp(ii,1  ) - Finp(ii+1,1))*(Finp(ii  ,1) - Finp(ii+2,1));
!!$                   Coef_tot3 = (Finp(ii+1,1) - Finp(ii-1,1))*(Finp(ii+1,1) - Finp(ii  ,1))*(Finp(ii+1,1) - Finp(ii+2,1));
!!$                   Coef_tot4 = (Finp(ii+2,1) - Finp(ii-1,1))*(Finp(ii+2,1) - Finp(ii  ,1))*(Finp(ii+2,1) - Finp(ii+1,1));
!!$                
!!$                   lambda1 =         (eta_temp(jj) - Finp(ii  ,1));
!!$                   lambda1 = lambda1*(eta_temp(jj) - Finp(ii+1,1));
!!$                   lambda1 = lambda1*(eta_temp(jj) - Finp(ii+2,1));
!!$                
!!$                   lambda2 =         (eta_temp(jj) - Finp(ii-1,1));
!!$                   lambda2 = lambda2*(eta_temp(jj) - Finp(ii+1,1));
!!$                   lambda2 = lambda2*(eta_temp(jj) - Finp(ii+2,1));
!!$                
!!$                   lambda3 =         (eta_temp(jj) - Finp(ii-1,1));
!!$                   lambda3 = lambda3*(eta_temp(jj) - Finp(ii  ,1));
!!$                   lambda3 = lambda3*(eta_temp(jj) - Finp(ii+2,1));
!!$                
!!$                   lambda4 =         (eta_temp(jj) - Finp(ii-1,1));
!!$                   lambda4 = lambda4*(eta_temp(jj) - Finp(ii  ,1));
!!$                   lambda4 = lambda4*(eta_temp(jj) - Finp(ii+1,1));
!!$                
!!$                   lambda1 = lambda1/Coef_tot1;
!!$                   lambda2 = lambda2/Coef_tot2;
!!$                   lambda3 = lambda3/Coef_tot3;
!!$                   lambda4 = lambda4/Coef_tot4;
!!$                
!!$		   type_u = 2
!!$                   u_freund(jj,type_u) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
!!$		   
!!$		   type_u = 3
!!$                   u_freund(jj,type_u) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
!!$		   
!!$		   type_u = 5
!!$                   u_freund(jj,1) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
!!$                
!!$                   EXIT
!!$                END IF
!!$             END DO
!!$          !! Set the initial points
!!$             IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN !!! INITIAL points
!!$                !!ii = 3 change index for interpolation
!!$                iii = 2
!!$                Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*(Finp(iii-1,1) - Finp(iii+1,1))*(Finp(iii-1,1) - Finp(iii+2,1));
!!$                Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*(Finp(iii,1  ) - Finp(iii+1,1))*(Finp(iii  ,1) - Finp(iii+2,1));
!!$                Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*(Finp(iii+1,1) - Finp(iii  ,1))*(Finp(iii+1,1) - Finp(iii+2,1));
!!$                Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*(Finp(iii+2,1) - Finp(iii  ,1))*(Finp(iii+2,1) - Finp(iii+1,1));
!!$             
!!$                lambda1 =         (eta_temp(jj) - Finp(iii  ,1));
!!$                lambda1 = lambda1*(eta_temp(jj) - Finp(iii+1,1));
!!$                lambda1 = lambda1*(eta_temp(jj) - Finp(iii+2,1));
!!$             
!!$                lambda2 =         (eta_temp(jj) - Finp(iii-1,1));
!!$                lambda2 = lambda2*(eta_temp(jj) - Finp(iii+1,1));
!!$                lambda2 = lambda2*(eta_temp(jj) - Finp(iii+2,1));
!!$             
!!$                lambda3 =         (eta_temp(jj) - Finp(iii-1,1));
!!$                lambda3 = lambda3*(eta_temp(jj) - Finp(iii  ,1));
!!$                lambda3 = lambda3*(eta_temp(jj) - Finp(iii+2,1));
!!$             
!!$                lambda4 =         (eta_temp(jj) - Finp(iii-1,1));
!!$                lambda4 = lambda4*(eta_temp(jj) - Finp(iii  ,1));
!!$                lambda4 = lambda4*(eta_temp(jj) - Finp(iii+1,1));
!!$             
!!$                lambda1 = lambda1/Coef_tot1;
!!$                lambda2 = lambda2/Coef_tot2;
!!$                lambda3 = lambda3/Coef_tot3;
!!$                lambda4 = lambda4/Coef_tot4;
!!$
!!$
!!$                type_u = 2
!!$                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!$	        type_u = 3
!!$                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!$	        type_u = 5
!!$                u_freund(jj,1) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!$                        
!!$             END IF
!!$             IF (eta_temp(jj) > Finp(100,1) .AND. eta_temp(jj) < Finp(101,1)) THEN !!! FINAL points
!!$                !!ii = 100 change index for interpolation
!!$                iii = 99
!!$                Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*(Finp(iii-1,1) - Finp(iii+1,1))*(Finp(iii-1,1) - Finp(iii+2,1));
!!$                Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*(Finp(iii,1  ) - Finp(iii+1,1))*(Finp(iii  ,1) - Finp(iii+2,1));
!!$                Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*(Finp(iii+1,1) - Finp(iii  ,1))*(Finp(iii+1,1) - Finp(iii+2,1));
!!$                Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*(Finp(iii+2,1) - Finp(iii  ,1))*(Finp(iii+2,1) - Finp(iii+1,1));
!!$             
!!$                lambda1 =         (eta_temp(jj) - Finp(iii  ,1));
!!$                lambda1 = lambda1*(eta_temp(jj) - Finp(iii+1,1));
!!$                lambda1 = lambda1*(eta_temp(jj) - Finp(iii+2,1));
!!$             
!!$                lambda2 =         (eta_temp(jj) - Finp(iii-1,1));
!!$                lambda2 = lambda2*(eta_temp(jj) - Finp(iii+1,1));
!!$                lambda2 = lambda2*(eta_temp(jj) - Finp(iii+2,1));
!!$             
!!$                lambda3 =         (eta_temp(jj) - Finp(iii-1,1));
!!$                lambda3 = lambda3*(eta_temp(jj) - Finp(iii  ,1));
!!$                lambda3 = lambda3*(eta_temp(jj) - Finp(iii+2,1));
!!$             
!!$                lambda4 =         (eta_temp(jj) - Finp(iii-1,1));
!!$                lambda4 = lambda4*(eta_temp(jj) - Finp(iii  ,1));
!!$                lambda4 = lambda4*(eta_temp(jj) - Finp(iii+1,1));
!!$             
!!$                lambda1 = lambda1/Coef_tot1;
!!$                lambda2 = lambda2/Coef_tot2;
!!$                lambda3 = lambda3/Coef_tot3;
!!$                lambda4 = lambda4/Coef_tot4;
!!$
!!$	        type_u = 2
!!$                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!$	        type_u = 3
!!$                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!$	        type_u = 5
!!$                u_freund(jj,1) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
!!$
!!$             END IF
!!$
!!$             IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
!!$                type_u = 2
!!$                u_freund(jj,type_u) = Finp(1,type_u)
!!$                type_u = 3
!!$                u_freund(jj,type_u) = Finp(1,type_u)
!!$                type_u = 5
!!$                u_freund(jj,1) = Finp(1,type_u)
!!$             END IF
!!$
!!$          ELSE !! Free stream points
!!$
!!$             type_u = 2
!!$             u_freund(jj,type_u) = 1.0_pr
!!$
!!$             type_u = 3
!!$             u_freund(jj,type_u) = maxval_v
!!$
!!$             type_u = 5
!!$             u_freund(jj,1) = 1.0_pr
!!$          
!!$         END IF
!!$         !! FIX the density	
!!$         type_u = 5
!!$         u_freund(jj,1) = 1.0_pr/u_freund(jj,1)
!!$         !! FIX the U velocity and make it momentum	
!!$         type_u = 2
!!$         u_freund(jj,type_u) = MIN(u_freund(jj,type_u),1.0_pr)
!!$         u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u) 
!!$         !! USE the right scaling for V	
!!$         type_u = 3
!!$         u_freund(jj,type_u) = u_freund(jj,type_u)*100.0_pr/SQRT(Re)/SQRT(tmpxyz + edge_shift)
!!$         u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u) 
!!$       
!!$   END DO
!!$
!!$  END SUBROUTINE map_freund_inflow

!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!!$  FUNCTION  map_perturb_inflow(type_p,time_derv)
!!$    USE variable_mapping
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: type_p !! type_u is either 2,3 or 5
!!$    INTEGER :: ii,jj,iii
!!$    LOGICAL (pr), INTENT (IN), OPTIONAL :: time_derv
!!$    REAL (pr), DIMENSION (nwlt) :: map_perturb_inflow,eta_temp,perturb_I,perturb_R
!!$    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4,temp_t
!!$    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,k_wave_num
!!$    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 
!!$
!!$    x_phys(:,:) = user_mapping(x, nwlt, t)
!!$        
!!$    IF (type_p /=2 .AND. type_p /=3 .AND. type_p /=4 .AND. type_p /= 5) THEN
!!$       PRINT*, 'There is a problem in type_u for inflow'
!!$       STOP  'error' 
!!$    END IF
!!$    
!!$    perturb_R(:) = 0.0_pr
!!$    perturb_I(:) = 0.0_pr
!!$    
!!$    DO jj=1,nwlt
!!$       
!!$       eta_temp(jj) = x_phys(jj,2)
!!$
!!$       IF (eta_temp(jj) .LT. Fpert(2,1)) THEN
!!$          ii=1  
!!$	  temp_t = (eta_temp(jj) - Fpert(ii,1))/(Fpert(ii+1,1) - Fpert(ii,1))
!!$
!!$          Coef_tot1 = 2.0_pr*temp_t**3 - 3.0_pr*temp_t**2 + 1.0_pr
!!$          Coef_tot2 = temp_t**3 - 2.0_pr*temp_t**2 + temp_t
!!$          Coef_tot3 = -2.0_pr*temp_t**3 + 3.0_pr*temp_t**2
!!$          Coef_tot4 = temp_t**3 - temp_t**2
!!$                
!!$          lambda1 = (Fpert(ii+1,type_p) - Fpert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$          lambda2 = 0.5_pr*( (Fpert(ii+2,type_p) - Fpert(ii+1,type_p))/(Fpert(ii+2,1) - Fpert(ii+1,1)) + (Fpert(ii+1,type_p) - Fpert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)))
!!$
!!$          lambda3 = (Ipert(ii+1,type_p) - Ipert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)) 
!!$          lambda4 = 0.5_pr*( (Ipert(ii+2,type_p) - Ipert(ii+1,type_p))/(Fpert(ii+2,1) - Fpert(ii+1,1)) + (Ipert(ii+1,type_p) - Ipert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)))
!!$
!!$          perturb_R(jj) = Coef_tot1*Fpert(ii,type_p) + Coef_tot2*lambda1*(Fpert(ii+1,1) - Fpert(ii  ,1)) + Coef_tot3*Fpert(ii+1,type_p) + Coef_tot4*lambda2*(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$          perturb_I(jj) = Coef_tot1*Ipert(ii,type_p) + Coef_tot2*lambda3*(Fpert(ii+1,1) - Fpert(ii  ,1)) + Coef_tot3*Ipert(ii+1,type_p) + Coef_tot4*lambda4*(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$
!!$       ELSE IF (eta_temp(jj) .GE. Fpert(81,1)) THEN
!!$          ii=81
!!$          temp_t = (eta_temp(jj) - Fpert(ii,1))/(Fpert(ii+1,1) - Fpert(ii,1))
!!$
!!$          Coef_tot1 = 2.0_pr*temp_t**3 - 3.0_pr*temp_t**2 + 1.0_pr
!!$          Coef_tot2 = temp_t**3 - 2.0_pr*temp_t**2 + temp_t
!!$          Coef_tot3 = -2.0_pr*temp_t**3 + 3.0_pr*temp_t**2
!!$          Coef_tot4 = temp_t**3 - temp_t**2
!!$                
!!$          lambda1 = 0.5_pr*( (Fpert(ii+1,type_p) - Fpert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)) + (Fpert(ii  ,type_p) - Fpert(ii-1,type_p))/(Fpert(ii  ,1) - Fpert(ii-1,1)))
!!$          lambda2 = (Fpert(ii+1,type_p) - Fpert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$
!!$          lambda3 = 0.5_pr*( (Ipert(ii+1,type_p) - Ipert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)) + (Ipert(ii  ,type_p) - Ipert(ii-1,type_p))/(Fpert(ii  ,1) - Fpert(ii-1,1)))
!!$          lambda4 = (Ipert(ii+1,type_p) - Ipert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$
!!$          perturb_R(jj) = Coef_tot1*Fpert(ii,type_p) + Coef_tot2*lambda1*(Fpert(ii+1,1) - Fpert(ii  ,1)) + Coef_tot3*Fpert(ii+1,type_p) + Coef_tot4*lambda2*(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$          perturb_I(jj) = Coef_tot1*Ipert(ii,type_p) + Coef_tot2*lambda3*(Fpert(ii+1,1) - Fpert(ii  ,1)) + Coef_tot3*Ipert(ii+1,type_p) + Coef_tot4*lambda4*(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$ 
!!$       ELSE 
!!$          DO ii=2,80
!!$             IF (eta_temp(jj) .GE. Fpert(ii,1) .AND. eta_temp(jj) .LE. Fpert(ii+1,1)) THEN !!! other points
!!$                
!!$	        temp_t = (eta_temp(jj) - Fpert(ii,1))/(Fpert(ii+1,1) - Fpert(ii,1))
!!$
!!$                Coef_tot1 = 2.0_pr*temp_t**3 - 3.0_pr*temp_t**2 + 1.0_pr
!!$                Coef_tot2 = temp_t**3 - 2.0_pr*temp_t**2 + temp_t
!!$                Coef_tot3 = -2.0_pr*temp_t**3 + 3.0_pr*temp_t**2
!!$                Coef_tot4 = temp_t**3 - temp_t**2
!!$                
!!$                lambda1 = 0.5_pr*( (Fpert(ii+1,type_p) - Fpert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)) + (Fpert(ii  ,type_p) - Fpert(ii-1,type_p))/(Fpert(ii  ,1) - Fpert(ii-1,1)))
!!$	        lambda2 = 0.5_pr*( (Fpert(ii+2,type_p) - Fpert(ii+1,type_p))/(Fpert(ii+2,1) - Fpert(ii+1,1)) + (Fpert(ii+1,type_p) - Fpert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)))
!!$		IF (lambda1*lambda2 .LE. 0.0_pr) THEN
!!$		   lambda1 = 0.0_pr
!!$		   lambda2 = 0.0_pr
!!$	        END IF
!!$
!!$                lambda3 = 0.5_pr*( (Ipert(ii+1,type_p) - Ipert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)) + (Ipert(ii  ,type_p) - Ipert(ii-1,type_p))/(Fpert(ii  ,1) - Fpert(ii-1,1)))
!!$                lambda4 = 0.5_pr*( (Ipert(ii+2,type_p) - Ipert(ii+1,type_p))/(Fpert(ii+2,1) - Fpert(ii+1,1)) + (Ipert(ii+1,type_p) - Ipert(ii  ,type_p))/(Fpert(ii+1,1) - Fpert(ii  ,1)))
!!$		IF (lambda3*lambda4 .LE. 0.0_pr) THEN
!!$		   lambda3 = 0.0_pr
!!$		   lambda4 = 0.0_pr
!!$	        END IF
!!$                perturb_R(jj) = Coef_tot1*Fpert(ii,type_p) + Coef_tot2*lambda1*(Fpert(ii+1,1) - Fpert(ii  ,1)) + Coef_tot3*Fpert(ii+1,type_p) + Coef_tot4*lambda2*(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$                perturb_I(jj) = Coef_tot1*Ipert(ii,type_p) + Coef_tot2*lambda3*(Fpert(ii+1,1) - Fpert(ii  ,1)) + Coef_tot3*Ipert(ii+1,type_p) + Coef_tot4*lambda4*(Fpert(ii+1,1) - Fpert(ii  ,1))
!!$
!!$                EXIT
!!$             END IF
!!$          END DO
!!$       END IF
!!$       IF(ABS(eta_temp(jj) - Fpert(1,1)) .LE. 1.0_pr*1E-6) THEN !!! y~0 points
!!$          perturb_R(jj) = Fpert(1,type_p)
!!$          perturb_I(jj) = Ipert(1,type_p)
!!$       END IF
!!$    
!!$       IF(eta_temp(jj) .GE. Fpert(82,1)) THEN !!! Free stream points
!!$          perturb_R(jj) = Fpert(82,type_p)
!!$          perturb_I(jj) = Ipert(82,type_p)
!!$       END IF
!!$    
!!$    END DO
!!$
!!$
!!$!!!!!!!!!!! TIME FUNCTIONS: !!!!!!!!!!!!!!!!!!!!
!!$    IF (PRESENT(time_derv)) THEN
!!$	   !! Forcing time derivative multiply by the control function
!!$           map_perturb_inflow(:) =                         perturb_R(:)*perturb_amp*perturb_freq*SIN(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
!!$           map_perturb_inflow(:) = map_perturb_inflow(:) + perturb_I(:)*perturb_amp*perturb_freq*COS(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
!!$           map_perturb_inflow(:) = map_perturb_inflow(:)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr))/(PI/perturb_freq/2.0_pr)))
!!$           !! the control func. time derivative:
!!$           !eta_temp(:) =               perturb_R(:)*perturb_amp*COS(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
!!$           !eta_temp(:) = eta_temp(:) - perturb_I(:)*perturb_amp*SIN(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
!!$           !eta_temp(:) = eta_temp(:)*(0.5_pr*3.0_pr/(PI/perturb_freq/2.0_pr)*(1.0_pr - TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr)))**2))
!!$           !! Sum them up
!!$           !map_perturb_inflow(:) = map_perturb_inflow(:) + eta_temp(:) 
!!$	ELSE
!!$           map_perturb_inflow(:) =                         perturb_R(:)*perturb_amp*COS(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
!!$           map_perturb_inflow(:) = map_perturb_inflow(:) - perturb_I(:)*perturb_amp*SIN(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
!!$           map_perturb_inflow(:) = map_perturb_inflow(:)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr))/(PI/perturb_freq/2.0_pr)))
!!$        END IF 
!!$!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!$  END FUNCTION map_perturb_inflow



!!$  SUBROUTINE user_disturbance_target(u_loc)
!!$  USE variable_mapping
!!$  USE sizes
!!$  USE compressible_mean_vars
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt,n_var), INTENT(IN) :: u_loc
!!$  REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho
!!$  
!!$  !! Eigen functions are stored in f_Variable
!!$  eigen_p(1:nwlt) = map_perturb_inflow(2) !! Pressure
!!$  eigen_u(1:nwlt) = map_perturb_inflow(3) !! U velocity
!!$  eigen_v(1:nwlt) = map_perturb_inflow(4) !! V velocity
!!$  eigen_T(1:nwlt) = map_perturb_inflow(5) !! Temprature
!!$  !! calculate density prime from temperature and pressure	
!!$  eigen_rho = (eigen_p - u_loc(:,n_den)*eigen_T)/u_loc(:,n_temp)
!!$
!!$  !! User defined Target values for disturbance band section:
!!$  u_target(:,1) = eigen_rho(:) + u_loc(:,n_den_avg)
!!$
!!$  u_target(:,n_mom(1)) = eigen_u(:) + u_loc(:,n_mom_avg(1))/u_loc(:,n_den_avg)
!!$
!!$  u_target(:,n_mom(2)) = eigen_v(:) + u_loc(:,n_mom_avg(2))/u_loc(:,n_den_avg)
!!$
!!$  u_target(:,dim+2) = eigen_T(:) + u_loc(:,n_temp_avg)
!!$
!!$
!!$  END SUBROUTINE user_disturbance_target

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

  SUBROUTINE get_local_h_phys(nlocal)
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER              :: i, ii, k, j, j_df, wlt_type, face_type, idim, iidim, imin
    INTEGER*8, DIMENSION(0:dim) :: i_p                                     
    
    INTEGER, DIMENSION (dim,3)   :: ixyz ! ixyz(idim,2) and ixyz(idim, 3) are the left and right active point indices to a point with indices ixyz(idim, 1) in direction idim
    REAL (pr), DIMENSION (dim,3)   :: xx_phys !xx_phys(idim,2) and xx_phys(idim,3) are the left and right active points to xx_phys(idim,1) in direction idim
    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 
    !REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr

    REAL (pr) :: frac, R1, R2, R5, R6
    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords
    INTEGER, SAVE :: n_coords = 0
    REAL (pr), SAVE :: R3=0.0_pr, R4=0.0_pr

    REAL (pr) :: btm_local

    IF( ALLOCATED(h_phys) )       DEALLOCATE( h_phys )
    ALLOCATE( h_phys(1:nlocal,1:dim) )

    CALL get_all_local_h (h_arr)

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      !h_phys (:, i) = h_arr(i, :) / SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) )
      h_phys (:, i) = h_arr(i, :) * SQRT( SUM(curvilinear_coordgrad(1:dim,:,i)**2, DIM=1 ) )
      END DO

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir


  END SUBROUTINE get_local_h_phys

  !calculate surface fields of cf and y_plus
  SUBROUTINE u_tau_y_plus_sfield(nlocal, cf, y_plus)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nlocal
    INTEGER :: face_type, wlt_type, j, k, j_df, i, imin, ii
    INTEGER, DIMENSION(dim,dim) :: ij2k
    INTEGER :: i_bnd, idim
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim)   :: face
    REAL (pr), DIMENSION(nlocal,dim) :: v
    REAL (pr), DIMENSION(nlocal) :: cf, y_plus, temp

    REAL (pr) :: y_plus_mx, y_plus_mn, y_plus_sum, delta_min, tmp1, tmp2

    REAL (pr), DIMENSION(nlocal,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nlocal)               :: smod

    LOGICAL, SAVE :: header_flag = .TRUE.
    !REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_coords_btm
    INTEGER, SAVE :: n_coords_btm = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr), DIMENSION (dim, nlocal, dim) :: dux
    REAL (pr), DIMENSION (dim, nlocal, dim) :: dux_dummy

    REAL (pr), DIMENSION(dim) :: normal_dir !inward unit normal vector at a certain points of bnd_coords
    REAL (pr), DIMENSION(dim) :: tang_dir   !unit tangential vector in flow direction at a certain points of bnd_coords

    LOGICAL, SAVE :: forcewrite_flag = .TRUE.

    temp(:) = calc_pressure(u(:,1:n_integrated), nwlt, n_integrated ) / u(:,n_den) / R_in(Nspec) ! temperature

    DO i = 1,dim
       v(:,i) = u(:,n_mom(i))/u(:,n_den)
    END DO
    CALL Sij( v, nlocal, s_ij, smod, .TRUE.) 
    s_ij = s_ij*2.0_pr  !S_ij -> tau_ij

    ! mapping from (i,j) to 1:nS                                                         
    k = dim                                                                              
    DO i = 1, dim                                                                        
       ij2k(i,i) = i 
       DO j = i+1, dim                                                                   
          k = k+1
          ij2k(i,j) = k 
          ij2k(j,i) = k                                                                  
       END DO
    END DO  

    !y_plus_mx=0.0_pr
    !y_plus_mn=100.0_pr
    !delta_min=2.0_pr
    IF(dim .GE. 2) THEN
       DO j = 1, j_lev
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

                         normal_dir = 0.0_pr
                         tang_dir = 0.0_pr
                         !imin = MINLOC(ABS(u(i_bnd,n_map(1)) - bnd_coords_btm(1:n_coords_btm,1)), DIM = 1)
                         !normal_dir(1:2) = normal_dir_bnd_coords(imin, n_coords_btm, bnd_coords_btm, 0)
                         !tang_dir(1) = normal_dir(2)
                         !tang_dir(2) = - normal_dir(1)
                         tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
                         tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
                         normal_dir(1) = - tang_dir(2)
                         normal_dir(2) =   tang_dir(1)

                         tmp1 = u(i_bnd, n_den) * Re / ((1.0_pr + sutherland_const)/(temp(i_bnd) + sutherland_const)*temp(i_bnd)**1.5_pr)
                         tmp2 = 0.0_pr
                         DO ii=1,dim
                             tmp2 = tmp2 + SUM (S_ij(i_bnd,ij2k(ii,1:dim))*normal_dir(1:dim), DIM=1 ) * tang_dir(ii)
                         END DO

                         cf(i_bnd) = 2.0_pr*tmp2/Re * ((1.0_pr + sutherland_const)/(temp(i_bnd) + sutherland_const)*temp(i_bnd)**1.5_pr)! tmp2 < 0 for separation
                         y_plus(i_bnd) = tmp1 * SQRT( ABS(tmp2 / tmp1) ) * h_phys(i_bnd, 2)
                         !IF ( delta_min .GT. h_phys(i_bnd, 2)) delta_min = h_phys(i_bnd, 2)
                         !IF ( y_plus_mx .LT. y_plus(i_bnd)) y_plus_mx = y_plus(i_bnd)
                         !IF ( y_plus_mn .GT. y_plus(i_bnd)) y_plus_mn = y_plus(i_bnd)

                      END DO
                   END DO
                END DO
             END IF
          END DO
       END DO
    ELSE
      CALL error( 'Dimension is invalid. It should be either 2D or 3D' )
    END IF

  END SUBROUTINE u_tau_y_plus_sfield
  
  FUNCTION user_set_ixyz_cls(ixyz_w, flag)
    USE wlt_vars!, ONLY: dim 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag
    INTEGER  :: j_plane_loc, step
    INTEGER, DIMENSION (dim), INTENT (IN) :: ixyz_w
    INTEGER, DIMENSION (dim) :: user_set_ixyz_cls

    user_set_ixyz_cls = ixyz_w

  END FUNCTION user_set_ixyz_cls

  !!$SUBROUTINE freestream_pre_project_BC(u_integrated, meth, flag)
  !!$  IMPLICIT NONE
  !!$  INTEGER, INTENT(IN) :: meth, flag
  !!$  REAL (pr), DIMENSION (ng,ne), INTENT(INOUT) :: u_integrated
  !!$  INTEGER :: face_type, wlt_type, j, k, j_df, i, idim, i_bnd
  !!$  INTEGER, DIMENSION(0:dim) :: i_p_face
  !!$  INTEGER, DIMENSION(dim)   :: face

  !!$  REAL (pr), DIMENSION(1:dim)                    :: normal_dir, tang_dir
  !!$  REAL (pr), DIMENSION(1:nwlt,1:dim)             :: du_diag, d2u_diag
  !!$  REAL (pr), DIMENSION(1:dim)                    :: u_w, tau_w_vec
  !!$  REAL (pr) :: tmp1, tmp2, tmp1_old, tmp2_old, gradT_w, T_tmp

  !!$  !Impose zero stress conditions on the freestream boundary
  !!$  tau_w_vec = 0.0_pr
  !!$  gradT_w   = 0.0_pr
  !!$  CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nwlt, meth, meth, 10)
  !!$  DO j = 1, j_lev
  !!$     i_p_face(0) = 1
  !!$     DO i=1,dim
  !!$        i_p_face(i) = i_p_face(i-1)*3
  !!$     END DO
  !!$     DO face_type = 0, 3**dim - 1
  !!$        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
  !!$        IF( face(2) == flag ) THEN                ! if flag = -1, then bottom wall; if flag = 1, then top wall
  !!$           DO wlt_type = MIN(j-1,1),2**dim-1
  !!$              DO j_df = j, j_lev
  !!$                 DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
  !!$                    i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

  !!$                      normal_dir = 0.0_pr
  !!$                      tang_dir = 0.0_pr
  !!$                      tang_dir(1) = curvilinear_coordgrad(1,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dx/dxi
  !!$                      tang_dir(2) = curvilinear_coordgrad(2,i_bnd,1)/sqrt(curvilinear_coordgrad(1,i_bnd,1)**2+curvilinear_coordgrad(2,i_bnd,1)**2) !normalized dy/dxi
  !!$                      normal_dir(1) = flag * tang_dir(2)
  !!$                      normal_dir(2) =-flag *  tang_dir(1)

  !!$                      !Correct wall velocity algebraically by imposing tau_ij*n_j = tau_w_i = 0
  !!$                      CALL tau_w_to_u_w(u_w(1:dim), tau_w_vec(1:dim), u_integrated(i_bnd,n_mom(1:dim))/u_integrated(i_bnd,n_den), gradVprim(1:dim,i_bnd,1:dim), du_diag(i_bnd, 1:dim), normal_dir(1:dim))

  !!$                      !Correct wall temperature algebraically by imposing nx*dT/dx+ny*dT/dy=gradT_w=0. It assumes that diagonal term is correct and there is no coupling
  !!$                      T_tmp = Vprim(i_bnd,dim+1) - (normal_dir(1)*gradVprim(dim+1,i_bnd,1) + normal_dir(2)*gradVprim(dim+1,i_bnd,2) - gradT_w)/(normal_dir(1)*du_diag(i_bnd,1) + normal_dir(2)*du_diag(i_bnd,2))

  !!$                      !Relaxation operation (soft BC) for the primitive wall values
  !!$                      Vprim(i_bnd,1:dim)       = u_w(1:dim) !velocity
  !!$                      Vprim(i_bnd,dim+1)       = T_tmp      !temperature
  !!$                      !Vprim(i_bnd,dim+Nspec+1) = p_w(i_bnd) !pressure

  !!$                      u_integrated(i_bnd,n_den) = Vprim(i_bnd,dim+Nspec+1)/R_in(Nspec)/Vprim(i_bnd,dim+1)
  !!$                      u_integrated(i_bnd,n_mom(1:dim)) = u_integrated(i_bnd,n_den)*Vprim(i_bnd,1:dim)
  !!$                      u_integrated(i_bnd,n_eng) = 0.5_pr*u_integrated(i_bnd,n_den)*SUM(Vprim(i_bnd,1:dim)**2) + Vprim(i_bnd,dim+1) * cv_in(Nspec) * F_compress * u_integrated(i_bnd,n_den) !Calculate total energy 

  !!$                 END DO
  !!$              END DO
  !!$           END DO
  !!$        END IF
  !!$     END DO
  !!$  END DO

  !!$END SUBROUTINE freestream_pre_project_BC

  !!$SUBROUTINE tau_w_to_u_w(u_w, tau_w, u_old, du_old, du_diag, n_vec)
  !!$  IMPLICIT NONE
  !!$  REAL(pr), DIMENSION(1:dim), INTENT(IN)       :: tau_w, u_old, du_diag, n_vec
  !!$  REAL(pr), DIMENSION(1:dim,1:dim), INTENT(IN) :: du_old
  !!$  REAL(pr), DIMENSION(1:dim)                   :: u_w, tau_ij_n_j, f_tmp
  !!$  REAL(pr), DIMENSION(1:dim,1:dim)             :: du, tau_ij, Au, Au_inv
  !!$  REAL(pr) :: div, det
  !!$  INTEGER :: i, j, flag

  !!$  u_w = 0.0_pr
  !!$  !velocity gradients in terms of zero wall velocity u_w
  !!$  DO j = 1,dim
  !!$    DO i = 1,dim
  !!$      du(i,j) = du_old(i,j) - du_diag(j)*u_old(i) + du_diag(j)*u_w(i)
  !!$    END DO
  !!$  END DO

  !!$  !velocity divergence in terms of zero wall velocity u_w
  !!$  div = 0.0_pr
  !!$  DO i = 1,dim
  !!$    div = div + du(i,i)
  !!$  END DO

  !!$  !stress tensor components (without mu) in terms of zero wall velocity u_w
  !!$  DO j = 1,dim
  !!$    DO i = 1,dim
  !!$      tau_ij(i,j) = du(i,j) + du(j,i)
  !!$      IF(i == j) THEN
  !!$        tau_ij(i,j) = tau_ij(i,j) - 2.0_pr/3.0_pr*div
  !!$      END IF
  !!$    END DO
  !!$  END DO

  !!$  DO i = 1,dim
  !!$    tau_ij_n_j(i) = SUM(tau_ij(i,1:dim)*n_vec(1:dim), DIM=1)
  !!$  END DO

  !!$IF(dim .EQ. 2) THEN

  !!$  !coefficients of matrix operator A for A*u_w = tau_w - tau_ij*n_j(u_w=0) (recasted from tau_ij*n_j = tau_w). Note n_vec(3) is 0.
  !!$  Au(1,1) =  4.0_pr/3.0_pr*n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)
  !!$  Au(1,2) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(2) + n_vec(2)*du_diag(1)
  !!$  Au(2,1) =                n_vec(1)*du_diag(2) - 2.0_pr/3.0_pr*n_vec(2)*du_diag(1)
  !!$  Au(2,2) =                n_vec(1)*du_diag(1) + 4.0_pr/3.0_pr*n_vec(2)*du_diag(2)

  !!$  f_tmp(1:dim) = tau_w(1:dim) - tau_ij_n_j(1:dim)
  !!$  
  !!$  !find inverse of A for A*u_w = tau_w - tau_ij*n_j(u_w=0)
  !!$  det =    Au(1,1) * ( Au(2,2) ) &
  !!$         - Au(1,2) * ( Au(2,1) ) 
  !!$  flag = 0
  !!$  IF ( ABS( det ) .LT. 1.0e-10_pr ) flag = 1
  !!$  IF ( flag .EQ. 1 ) THEN
  !!$    PRINT *, 'Determinant of A for A*u_w = tau_w - tau_ij*n_j(u_w=0) is zero.'
  !!$  ELSE
  !!$    det = 1.0_pr/det
  !!$  END IF

  !!$  Au_inv(1,1) =   det * (Au(2,2)) 
  !!$  Au_inv(2,1) = - det * (Au(2,1)) 

  !!$  Au_inv(1,2) = - det * (Au(1,2)) 
  !!$  Au_inv(2,2) =   det * (Au(1,1)) 

  !!$ELSE IF(dim .EQ. 3) THEN

  !!$  !coefficients of matrix operator A for A*u_w = tau_w - tau_ij*n_j(u_w=0) (recasted from tau_ij*n_j = tau_w). Note n_vec(3) is 0.
  !!$  Au(1,1) =  4.0_pr/3.0_pr*n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)
  !!$  Au(1,2) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(2) + n_vec(2)*du_diag(1)
  !!$  Au(1,3) = -2.0_pr/3.0_pr*n_vec(1)*du_diag(3)
  !!$  Au(2,1) =                n_vec(1)*du_diag(2) - 2.0_pr/3.0_pr*n_vec(2)*du_diag(1)
  !!$  Au(2,2) =                n_vec(1)*du_diag(1) + 4.0_pr/3.0_pr*n_vec(2)*du_diag(2)
  !!$  Au(2,3) =                                    - 2.0_pr/3.0_pr*n_vec(2)*du_diag(3)
  !!$  Au(3,1) =                n_vec(1)*du_diag(3) 
  !!$  Au(3,2) =                                      n_vec(2)*du_diag(3) 
  !!$  Au(3,3) =                n_vec(1)*du_diag(1) + n_vec(2)*du_diag(2)

  !!$  f_tmp(1:dim) = tau_w(1:dim) - tau_ij_n_j(1:dim)
  !!$  
  !!$  !find inverse of A for A*u_w = tau_w - tau_ij*n_j(u_w=0)
  !!$  det =    Au(1,1) * ( Au(2,2) * Au(3,3) - Au(2,3) * Au(3,2) ) &
  !!$         - Au(1,2) * ( Au(2,1) * Au(3,3) - Au(2,3) * Au(3,1) ) &
  !!$         + Au(1,3) * ( Au(2,1) * Au(3,2) - Au(2,2) * Au(3,1) ) 
  !!$  flag = 0
  !!$  IF ( ABS( det ) .LT. 1.0e-10_pr ) flag = 1
  !!$  IF ( flag .EQ. 1 ) THEN
  !!$    PRINT *, 'Determinant of A for A*u_w = tau_w - tau_ij*n_j(u_w=0) is zero.'
  !!$  ELSE
  !!$    det = 1.0_pr/det
  !!$  END IF

  !!$  Au_inv(1,1) =   det * (Au(2,2)*Au(3,3) - Au(2,3)*Au(3,2)) 
  !!$  Au_inv(2,1) = - det * (Au(2,1)*Au(3,3) - Au(2,3)*Au(3,1)) 
  !!$  Au_inv(3,1) =   det * (Au(2,1)*Au(3,2) - Au(2,2)*Au(3,1)) 

  !!$  Au_inv(1,2) = - det * (Au(1,2)*Au(3,3) - Au(1,3)*Au(3,2)) 
  !!$  Au_inv(2,2) =   det * (Au(1,1)*Au(3,3) - Au(1,3)*Au(3,1)) 
  !!$  Au_inv(3,2) = - det * (Au(1,1)*Au(3,2) - Au(1,2)*Au(3,1)) 

  !!$  Au_inv(1,3) =   det * (Au(1,2)*Au(2,3) - Au(1,3)*Au(2,2)) 
  !!$  Au_inv(2,3) = - det * (Au(1,1)*Au(2,3) - Au(1,3)*Au(2,1)) 
  !!$  Au_inv(3,3) =   det * (Au(1,1)*Au(2,2) - Au(1,2)*Au(2,1)) 

  !!$END IF ! dim
  !!$         
  !!$  DO i = 1,dim
  !!$    u_w(i)  = SUM(Au_inv(i,1:dim) * f_tmp(1:dim), DIM=1)
  !!$  END DO

  !!$END SUBROUTINE tau_w_to_u_w 
  
END MODULE user_case


