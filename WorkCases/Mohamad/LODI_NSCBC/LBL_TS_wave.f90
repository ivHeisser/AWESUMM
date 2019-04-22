!!$!****************************************************************************
!!$!* Module for modelling Compressible Boundary Layer equations *
!!$!*  -Only valid for single species 10/30/2017                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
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
  USE freundBC 
  USE compressible_mean_vars 
  USE disturbance_func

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

  INTEGER :: hyper_it = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  INTEGER :: hyper_it_limit = 0  ! for temporary hyperbolic solver application - often used to smooth local instabilities
  LOGICAL :: filter_field
  

 !! THESE variables are for distrubance band function

 !REAL (pr), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: disturbance_band_source
 !LOGICAL ::  use_disturbance_band = .FALSE.
 !REAL (pr), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: disturbance_band_rhs, disturbance_band_Drhs, disturbance_band_Drhs_diag
 !REAL (pr), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: u_target
 !REAL (pr) :: sigma_sq = 0.159155_pr,pert_center = 25.0_pr
 
 !PUBLIC :: disturbance_band_setup, disturbance_band_func

 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  REAL (pr) :: Ma_inp = 0.299979_pr
  REAL (pr) :: Ue = 104.149_pr
  REAL (pr) :: gamma_inp = 1.4_pr
  REAL (pr) :: Re_inp = 1586.0155795259 
  REAL (pr) :: Rel0_inp = 867.252691018
  REAL (pr) :: Twall_inp = 1.01527351_pr
  REAL (pr) :: eta_inlet,len_scl = 0.001473233310618_pr
  REAL (pr) :: t0_perturb = 78.0_pr
  REAL (pr) :: perturb_amp = 0.001_pr, perturb_freq = 0.0399952861_pr   !450 Hz converted to non dim variables for angular speed
  REAL (pr) :: r_wave_num = 0.1263_pr
  REAL (pr), DIMENSION(82) ::temp_image,temp_real
  REAL (pr), DIMENSION(:), ALLOCATABLE :: p_corrected
  REAL (pr), DIMENSION(:,:), ALLOCATABLE :: meanflow_aux
  REAL (pr), DIMENSION(82,5) :: Fpert
  REAL (pr), DIMENSION(82,5) :: Ipert
  REAL (pr), DIMENSION(101,6) :: Finp
  LOGICAL :: tvInflow= .FALSE.,pressure_pulse=.FALSE., IC_with_Avg = .FALSE., use_mean_freund = .FALSE.,pressure_correction=.FALSE.,inflow_mean = .TRUE.,wlt_filtering=.FALSE.,enforce_BL_inflow=.FALSE.,IC_with_TS=.FALSE.,modified_inflow_TS=.FALSE. !time varying inflow
  LOGICAL :: blasius_mean = .FALSE., outflow_pressure_mean = .FALSE.
  REAL (pr), DIMENSION(2,2) :: x_phys_limits
  REAL (pr) :: p_drop = 1.0_pr!!0.9999952482_pr !0.999999_pr!1.000_pr!!0.9996_pr
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
    
    
    CALL setup_mapping() 
    scaleCoeff = 1.0_pr
    
    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean
    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module
    IF(hypermodel .NE. 0 ) THEN
       n_var_mom_hyper(1:dim) = n_mom(1:dim)
       n_var_den_hyper = n_den
    END IF
    
    n_util = get_index('Utility') 
    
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
    

!================ Assymetry is put here to ensure that the same assymery is used all the time whetehr curvilinbear module is used or not

     !**************** Predefine maximum assymetry allowed
     !***********************************
     CALL set_max_assymetry   ! from wlt_vars module

     nd_assym_high        = 1 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
     nd_assym_bnd_high    = 2 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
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
       n_assym_prdct(:,i)     = 1 !  N_assym_prdct for regualr wavelet transform       %
       n_assym_prdct_bnd(:,i) = 2 !  N_assym_prdct_bnd for regualr wavelet transform   %
       n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
       n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
     END DO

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

       !IF ( par_rank .EQ. 0 ) THEN
       OPEN (30, FILE='fieldx0.dat')
       DO i = 1,101
          READ(30,*)  Finp(i,1),Finp(i,2),Finp(i,3),Finp(i,4),Finp(i,5),Finp(i,6) !! 1-y 2-u 3-v 4-w 5-T 6-P
       END DO
       CLOSE(30)
       ! END IF

       maxval_v = MAXVAL(Finp(:,3))
       CALL parallel_global_sum( REALMAXVAL=maxval_v )

       IF (IC_restart_mode .EQ. 0 ) THEN !in the case of restart

          !! Initialize everything with zero
          u(:,n_den:n_eng) = 0.0_pr
          !! Similarity solution for boundary layer   
          DO jj=1,nlocal
             
             !! Fix for the intel freund non-F BC
             tmpxphys = x_phys(jj,1)
             
             !IF (tmpxphys .LE. 0.0_pr) tmpxphys = 0.0_pr
             
             edge_shift  = Rel0_inp**2/Re_inp !! x0/delta* or the initial non-dim streamwise location        
             
             eta_temp(jj) = x_phys(jj,2)*SQRT(Re_inp)/SQRT(edge_shift +tmpxphys)
             
             !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)  
             IF (eta_temp(jj) .LE. 16.92_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
                DO ii=3,99
!!! The rest of the points
                   IF(ABS(eta_temp(jj) - Finp(ii,1)) .LE. 1e-6) THEN !!! Exactly equal
                      u(jj,n_mom(1)) = Finp(ii,2) 
                      u(jj,n_mom(2)) = Finp(ii,3)
                      u(jj,n_eng)    = Finp(ii,5)
                      EXIT
                      
                   ELSEIF (eta_temp(jj) > Finp(ii-1,1) .AND. eta_temp(jj) < Finp(ii,1)) THEN !!! other points
                      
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
                      

                      u(jj,n_mom(1)) = lambda0*Finp(ii-2,2) + lambda1*Finp(ii-1,2) + lambda2*Finp(ii,2) + lambda3*Finp(ii+1,2) + lambda4*Finp(ii+2,2)
                      u(jj,n_mom(2)) = lambda0*Finp(ii-2,3) + lambda1*Finp(ii-1,3) + lambda2*Finp(ii,3) + lambda3*Finp(ii+1,3) + lambda4*Finp(ii+2,3)
                      u(jj,n_eng)    = lambda0*Finp(ii-2,5) + lambda1*Finp(ii-1,5) + lambda2*Finp(ii,5) + lambda3*Finp(ii+1,5) + lambda4*Finp(ii+2,5)
                      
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
                   
                   u(jj,n_mom(1)) = lambda1*Finp(iii-1,2) + lambda2*Finp(iii,2) + lambda3*Finp(iii+1,2) + lambda4*Finp(iii+2,2)
                   u(jj,n_mom(2)) = lambda1*Finp(iii-1,3) + lambda2*Finp(iii,3) + lambda3*Finp(iii+1,3) + lambda4*Finp(iii+2,3)
                   u(jj,n_eng)    = lambda1*Finp(iii-1,5) + lambda2*Finp(iii,5) + lambda3*Finp(iii+1,5) + lambda4*Finp(iii+2,5)
                   
                END IF
                IF (eta_temp(jj) > Finp(99,1) .AND. eta_temp(jj) < Finp(101,1)) THEN !!! FINAL points
                iii = 99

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
                   
                   u(jj,n_mom(1)) = lambda1*Finp(iii-1,2) + lambda2*Finp(iii,2) + lambda3*Finp(iii+1,2) + lambda4*Finp(iii+2,2)
                   u(jj,n_mom(2)) = lambda1*Finp(iii-1,3) + lambda2*Finp(iii,3) + lambda3*Finp(iii+1,3) + lambda4*Finp(iii+2,3)
                   u(jj,n_eng)    = lambda1*Finp(iii-1,5) + lambda2*Finp(iii,5) + lambda3*Finp(iii+1,5) + lambda4*Finp(iii+2,5)
                END IF

                IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
                   u(jj,n_mom(1)) = Finp(1,2) 
                   u(jj,n_mom(2)) = Finp(1,3)
                   u(jj,n_eng)    = Finp(1,5)
                END IF

             ELSE !! Free stream points
                
                u(jj,n_mom(1)) = 1.0_pr
                u(jj,n_mom(2)) = maxval_v !!0.00879183_pr 
                u(jj,n_eng)    = 1.0_pr !! Density
                
             END IF
             
             u(jj,n_mom(1)) = MIN(u(jj,n_mom(1)),1.0_pr)
             !u(jj,n_mom(2)) = u(jj,n_mom(2))*SQRT(Re_inp*0.698_pr/0.00138643_pr)/SQRT(Re_inp*x_phys(jj,1)+Re_inp*0.698_pr/0.00138643_pr)

             !u(jj,n_mom(2)) = u(jj,n_mom(2))*SQRT(edge_shift)/SQRT(tmpxphys + edge_shift) 
	     u(jj,n_mom(2)) = u(jj,n_mom(2))*100.0_pr/SQRT(Re_inp)/SQRT(tmpxphys + edge_shift) 
             !u(jj,n_mom(2)) = u(jj,n_mom(2))*SQRT(edge_shift)/SQRT(tmpxphys + edge_shift)
             
             !IF(u(jj,n_eng) < 1E-8 ) PRINT*, 'the index is:', jj
             
             u(jj,n_eng) = 1.0_pr/u(jj,n_eng) !! Desnity BECUASE it is pressure(which is 1)/temperature

             IF (1.0_pr/u(jj,n_eng) < 1e-6) THEN
                PRINT*, 'jj is:', jj, 'eta is: ' ,eta_temp(jj), 'density is', u(jj,n_eng),'location is', x_phys(jj,2)
                STOP 'there is an error in initial condition!'
             END IF
             
          END DO

!!!!! Make everything conservative
          u(:,n_den)    = u(:,n_eng)
          u(:,n_mom(1)) = u(:,n_mom(1))*u(:,n_den)
          u(:,n_mom(2)) = u(:,n_mom(2))*u(:,n_den)
          u(:,n_eng)    = 1.0_pr/(gamma_inp-1.0_pr)*F_compress + &
                          0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)
          
	  END IF

!! Read the F and I perturbations from the file and map it to the finest level of Res.

          Fpert(:,:) = 0.0_pr
          Ipert(:,:) = 0.0_pr

          OPEN(20,FILE='inflow_eigen_edited.dat') !! pressure fixed file
          DO i = 1,82
             READ(20,*)  Fpert(i,1),Fpert(i,2),Ipert(i,2),Fpert(i,3),Ipert(i,3),Fpert(i,4),Ipert(i,4),temp_real(i),temp_image(i),Fpert(i,5),Ipert(i,5)
          END DO
          CLOSE(20)
          !! Location Y need modification to comply with the current length scale:
          Fpert(:,1) = Fpert(:,1)*0.000373322_pr/len_scl
          !! Pressure need the F_compress to be normalized based on the current formulation.
          Fpert(:,2) = Fpert(:,2)/F_compress
          Ipert(:,2) = Ipert(:,2)/F_compress
	  
	  !! MAXIMUM VALUE Of U to normalize velocity to one
	  tmpMaxval = MAXVAL(ABS(Fpert(:,3)))

          CALL parallel_global_sum( REALMAXVAL=tmpMaxval )

          !! pressure
          !tmpMaxval = MAXVAL(ABS(Fpert(:,2)))
          Fpert(:,2) = Fpert(:,2)/tmpMaxval
          !! u vel
          Fpert(:,3) = Fpert(:,3)/tmpMaxval
          !! v vel
          !tmpMaxval = MAXVAL(ABS(Fpert(:,4)))
          Fpert(:,4) = Fpert(:,4)/tmpMaxval!*0.1_pr
          !! Temperature
          !tmpMaxval = MAXVAL(ABS(Fpert(:,5)))
          Fpert(:,5) = Fpert(:,5)/tmpMaxval

          !! pressure
          !tmpMaxval = MAXVAL(ABS(Ipert(:,2)))
          Ipert(:,2) = Ipert(:,2)/tmpMaxval
          !! u vel
          !tmpMaxval = MAXVAL(ABS(Ipert(:,3)))
          Ipert(:,3) = Ipert(:,3)/tmpMaxval
          !! v vel
          !tmpMaxval = MAXVAL(ABS(Ipert(:,4)))
          Ipert(:,4) = Ipert(:,4)/tmpMaxval!*0.1_pr
          !! Temperature
          !tmpMaxval = MAXVAL(ABS(Ipert(:,5)))
          Ipert(:,5) = Ipert(:,5)/tmpMaxval

          Fpert(82,1) = x_phys_limits(2,2) 
          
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
	  IF (IC_restart_mode .NE. 0 .AND. IC_with_Avg) THEN !in the case of restart
             
 	        u(:,n_den)    = u(:,n_den_avg)
                u(:,n_mom(1:dim)) = u(:,n_mom_avg(1:dim))
                u(:,n_eng)    = u(:,n_eng_avg)
                u(:,n_temp) = u(:,n_temp_avg)

          CALL compressible_cal_mean( t_local, 0 )
            IF (par_rank .EQ. 0) THEN
               PRINT*, '********The Averaged (mean) quantities are used for the initial condition *******'
            END IF
	 END IF
         
         IF (IC_restart_mode .NE. 0 .AND. IC_with_TS) THEN !in the case of restart
         !IF (IC_with_TS) THEN !in the case of restart

              tmp_rho(:) = (map_perturb_inflow(2) - u(:,n_den)*map_perturb_inflow(5))/u(:,n_temp)

!               tmp_rho(:) = u(:,n_den)*(map_perturb_inflow(2) - u(:,n_den)*map_perturb_inflow(5))

                u(:,n_mom(1)) = u(:,n_mom(1))/u(:,n_den) 
                u(:,n_mom(2)) = u(:,n_mom(2))/u(:,n_den) 
 		
 	        u(:,n_den)    = u(:,n_den) + tmp_rho(:)
           
                u(:,n_mom(1)) = (u(:,n_mom(1)) + map_perturb_inflow(3))*u(:,n_den) 
                u(:,n_mom(2)) = (u(:,n_mom(2)) + map_perturb_inflow(4))*u(:,n_den) 
 
                u(:,n_eng) = u(:,n_den)*(u(:,n_temp) + map_perturb_inflow(5))/(gamma_inp - 1.0_pr)*F_compress + 0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)

                !u(:,n_eng)    = (1.0_pr + map_perturb_inflow(2))/(gamma_inp - 1.0_pr)*F_compress + 0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)

            IF (par_rank .EQ. 0) THEN
               PRINT*, '********The Averaged (mean) quantities are used for the initial condition *******'
            END IF
         END IF

         PRINT*, n_den,n_mom(1:dim),n_eng,n_prs
         PRINT*, n_den_avg,n_mom_avg(1:dim),n_eng_avg,n_prs_avg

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
             freund_damping_active(2,1,n_den) = .FALSE.
             freund_damping_active(2,1,n_mom(1:dim)) = .FALSE.
             freund_damping_active(2,1,n_eng) = .FALSE.
             
             !! ******** XMIN Region: INFLOW ******* !!
             freund_damping_active(1,1,n_den:n_eng) = .FALSE.
             
             !! ******** YMIN Region: WALL ******* !!
             freund_damping_active(1,2,:) = .FALSE.
             
             !! ******** YMAX Region: Free stream ******* !!
             freund_damping_active(2,2,n_den:n_eng) = .FALSE.
             freund_damping_active(2,2,n_den) = .TRUE.
             freund_damping_active(2,2,n_mom(1)) = .TRUE.
             freund_damping_active(2,2,n_eng) = .TRUE.
             !	  freund_damping_active(2,2,:) = .TRUE.
             
          END IF
          
          IF ( use_freund_convect ) THEN 
             freund_convect_active = .TRUE.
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
          
       IF ( use_disturbance_band ) CALL disturbance_band_setup()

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
    !!-- Aux. vars for BL problem
    REAL (pr), DIMENSION (nlocal) :: ppert,f_v,f_u,S_eng

    REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho
 
    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)

    IF(inflow_mean .AND. .NOT. blasius_mean) THEN
       f_u(:)   = meanflow_aux(:,2)!u(:,n_mom_avg(1))/u(:,n_den_avg)
       f_v(:)   = meanflow_aux(:,3)!u(:,n_mom_avg(2))/u(:,n_den_avg)
       S_eng(:) = meanflow_aux(:,4)/meanflow_aux(:,1)!u(:,n_temp_avg)
    ELSE
       f_u(:)   = map_initial_inflow(2) !! U velocity
       f_v(:)   = map_initial_inflow(3) !! V velocity
       S_eng(:) = 1.0_pr/map_initial_inflow(5) !! Temperature
    ENDIF
    
    eigen_p = 0.0_pr
    eigen_u = 0.0_pr
    eigen_v = 0.0_pr
    eigen_T = 0.0_pr
    eigen_rho = 0.0_pr

     IF (tvInflow) THEN
       !! Eigen functions are stored in f_Variable
       !eigen_p(1:nwlt) = map_perturb_inflow(2) !! Pressure
       eigen_u(1:nwlt) = map_perturb_inflow(3) !! U velocity
       eigen_v(1:nwlt) = map_perturb_inflow(4) !! V velocity
       eigen_T(1:nwlt) = map_perturb_inflow(5) !! Temprature
       !! calculate density prime from temperature and pressure	
       !eigen_rho = S_eng(:)*(eigen_p - S_eng(:)*eigen_T(:))
       !eigen_rho = S_eng(:)/p_corrected(:)*(eigen_p - S_eng(:)*eigen_T(:))

       S_eng(:) = S_eng(:) + eigen_T(:)
       f_u(:)  = f_u(:) + eigen_u(:)
       f_v(:)  = f_v(:) + eigen_v(:)
    END IF

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    !CALL c_diff_fast (u, du, d2u, jlev, nlocal, 0, 10, ne_local, 1, ne_local)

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
		!! Left Boundary or X_min: Inflow boundary conidtions [Similarity Solution given initial thickness]
                IF( face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN
 		   IF(ie == n_den) THEN  !density
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(eshift+iloc(1:nloc))/(S_eng(iloc(1:nloc))/(gamma_inp - 1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2))      !Dirichlet conditions
                   ELSE IF(ie == n_mom(1)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*f_u(iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_mom(2)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*f_v(iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*(S_eng(iloc(1:nloc))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2))       !Dirichlet conditions - Isothermal, no slip
                         !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                IF( face(1) == 1  ) THEN 
 		   IF(ie == n_den) THEN  !density
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - 0.5_pr*u(velshift(1)+iloc(1:nloc))**2.0_pr/u(denshift+iloc(1:nloc)) &
                      !                                               - 1.0_pr/gamma_inp/(gamma_inp - 1.0_pr)
                   END IF
		END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM WALL  or Y_MIN
                IF( face(2) == -1 ) THEN !.AND. face(1) /= 1) THEN
 		   IF(ie == n_den) THEN  !density
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN   
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamma_inp - 1.0_pr)*F_compress*Twall_inp     !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!$		!! TOP Free-stream Condition or Y_MAX
                !IF( face(2) == 1 .AND. face(1) /= -1) THEN 
		IF( face(2) == 1) THEN 
 		   IF(ie == n_den) THEN  !density
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
		   !ELSE IF(ie == n_mom(1)) THEN  !Momentums
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
		      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2) !u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) !Dirichlet conditions - Isothermal, no slip
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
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

    denshift = nlocal*(n_den-1)

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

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
		!! Left Boundary or X_min: Inflow boundary considtions [Similarity Solution given initial thickness]
                IF(face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN 
                   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
 		IF(face(1) == 1) THEN 
                   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! BOTTOM WALL or Y_MIN
 		IF(face(2) == -1 .AND. face(1) /= -1) THEN ! .AND. face(1) /= 1) THEN 
                   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr!du_diag(iloc(1:nloc),2) !1.0_pr  !Dirichlet conditions
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! TOP Free-stream Condition or Y_MAX
 		!IF(face(2) == 1 .AND. face(1) /= -1) THEN 
		IF(face(2) == 1) THEN 
                   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		   !ELSE IF(ie == n_mom(1)) THEN
                     !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)! 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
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
    REAL (pr) :: p_bc,Inflow_time
    INTEGER :: lowvar, highvar

    !!-- Aux. vars for BL problem
    REAL (pr), DIMENSION (nlocal) :: ppert,f_v,f_u,S_eng

    REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho


    !IF(.NOT. use_mean_freund) THEN !! Blasius
    !   f_u(:)   = map_initial_inflow(2) !! U velocity
    !   f_v(:)   = map_initial_inflow(3) !! V velocity
    !   S_eng(:) = map_initial_inflow(5) !! Density
    !ELSE !! USE Avg Field
    !   f_u(:)   = u(:,n_mom_avg(1))/u(:,n_den_avg)! map_initial_inflow(2) !! U velocity
    !   f_v(:)   = u(:,n_mom_avg(2))/u(:,n_den_avg) !! V velocity
    !   S_eng(:) = u(:,n_den_avg) !! Density
    !   p_corrected(:) = (u(:,n_eng_avg)-0.5_pr*SUM(u(:,n_mom_avg(1):n_mom_avg(dim))*u(:,n_mom_avg(1):n_mom_avg(dim)),DIM=2)/u(:,n_den_avg)) &! Internal Energy
    !    *(gamma_inp-1.0_pr) / F_compress  !pressure
    !END IF
    
    !! Pressure correction
    !IF (pressure_correction)  S_eng(:) = p_corrected(:)*S_eng(:)    

    !eigen_p = 0.0_pr
    !eigen_u = 0.0_pr
    !eigen_v = 0.0_pr
    !eigen_T = 0.0_pr
    !eigen_rho = 0.0_pr

     !IF (tvInflow) THEN
       !! Eigen functions are stored in f_Variable
     !  eigen_p(1:nwlt) = map_perturb_inflow(2) !! Pressure
     !  eigen_u(1:nwlt) = map_perturb_inflow(3) !! U velocity
     !  eigen_v(1:nwlt) = map_perturb_inflow(4) !! V velocity
     !  eigen_T(1:nwlt) = map_perturb_inflow(5) !! Temprature
       !! calculate density prime from temperature and pressure	
       !eigen_rho = S_eng(:)*(eigen_p - S_eng(:)*eigen_T(:))
     !  eigen_rho = S_eng(:)/p_corrected(:)*(eigen_p - S_eng(:)*eigen_T(:))
    !END IF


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
                !! !! Left Boundary or X_min: Inflow boundary considtions [Similarity Solution given initial thickness]
                IF(face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN
		  IF(ie == n_den) THEN  !density
                     !rhs(shift + iloc(1:nloc)) = 0.0_pr!!  S_eng(iloc(1:nloc))  + eigen_rho(iloc(1:nloc))

                  ELSE IF(ie == n_mom(1)) THEN
                     rhs(shift + iloc(1:nloc)) = 0.0_pr!! f_u(iloc(1:nloc))*S_eng(iloc(1:nloc)) + eigen_rho(iloc(1:nloc))*f_u(iloc(1:nloc)) + eigen_u(iloc(1:nloc))*S_eng(iloc(1:nloc))

                  ELSE IF(ie == n_mom(2)) THEN
                     rhs(shift + iloc(1:nloc)) = 0.0_pr!! f_v(iloc(1:nloc))*S_eng(iloc(1:nloc)) + eigen_rho(iloc(1:nloc))*f_v(iloc(1:nloc)) + eigen_v(iloc(1:nloc))*S_eng(iloc(1:nloc)) 

                  ELSE IF(ie == n_eng) THEN
                     rhs(shift+iloc(1:nloc)) = 0.0_pr !(p_corrected(iloc(1:nloc)) + eigen_p(iloc(1:nloc)))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2)*S_eng(iloc(1:nloc)) &
                                             !!+  0.5_pr*eigen_rho(iloc(1:nloc))*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2) &
                                             !!+  S_eng(iloc(1:nloc))*(f_u(iloc(1:nloc))*eigen_u(iloc(1:nloc)) + f_v(iloc(1:nloc))*eigen_v(iloc(1:nloc)))
     		  END IF
  	        END IF
  !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                IF(face(1) == 1 ) THEN
                   IF(ie == n_den) THEN  !density
                      !rhs(shift + iloc(1:nloc)) = 0.0_pr
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM WALL or Y_MIN
                IF( face(2) == -1 .AND. face(1) /= -1 ) THEN !.AND. face(1) /= 1) THEN
                   IF(ie == n_den) THEN  !density
  		   !! DO nothing
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                END IF
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! TOP Free-stream Condition or Y_MAX
                !IF(face(2) == 1 .AND. face(1) /= -1) THEN
  		IF(face(2) == 1) THEN
                   IF(ie == n_den) THEN  !density
                      !rhs(shift + iloc(1:nloc)) = 1.0_pr
                   !ELSE IF(ie == n_mom(1)) THEN
                      !rhs(shift+iloc(1:nloc)) = Ma_inp !0.0_pr 
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		   !ELSE IF(ie == n_mom(1)) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      !rhs(shift+iloc(1:nloc)) = 1.0_pr/gamma_inp/(gamma_inp - 1.0_pr) + MA_inp**2/2.0_pr
                   END IF
                END IF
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
    REAL (pr) :: tempval
    
    user_mapping(:,1:dim) = xlocal(:,1:dim)

    
    ! BL TANH boundary layer stretching 
    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN 
       user_mapping(:,:) = BL_tanh( xlocal, nlocal, mesh_cluster_param, 2 , 1 ) !! (2,1) means second direction and minimum boundary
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
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER :: ie,shift
    REAL (pr), DIMENSION (3,ng,dim) :: duF, d2u
    INTEGER, PARAMETER :: meth=1
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    INTEGER :: face_type, nloc, meth_local,i
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,fp_u,fp_T,f_P,fp_P,fp_rho
    REAL (pr), DIMENSION (ng,3) :: aux_var
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 

    !!!! for disturbance band RHS function       
    IF (use_disturbance_band) THEN
       CALL disturbance_band_calc_rhs(u_integrated)
       CALL disturbance_band_func(user_rhs,0)
    END IF

    IF (inflow_mean) THEN
	f_u(:) = meanflow_aux(:,2)
        f_v(:) = meanflow_aux(:,3)
        f_T(:) = meanflow_aux(:,4)/meanflow_aux(:,1)
	f_P(:) = meanflow_aux(:,4)
    ELSE
       !! Blasius
       f_u(:)   = map_initial_inflow(2) !! U velocity
       f_v(:)   = map_initial_inflow(3) !! V velocity
       f_T(:) = 1.0_pr/map_initial_inflow(5) !! Temperature
       f_P(:) = 1.0_pr !! pressure
    END IF

    !! fluctuations based on the time derivatives 
    IF(tvinflow) THEN
       fp_u(:) = map_perturb_inflow(3,.TRUE.)
       fp_T(:) = map_perturb_inflow(5,.TRUE.)
       fp_P(:) = map_perturb_inflow(2,.TRUE.)
       fp_rho(:) = 1.0_pr/f_T(:)*(fp_P(:) - f_P(:)/f_T(:)*fp_T(:))
    END IF

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution or mean flow
    !! calculate the pressure 
    press(:) = calc_pressure( u_integrated, nwlt, ne ) 
    !! Calcualte the U velocity
    Uvel = u_integrated(:,n_mom(1))/u_integrated(:,n_den)

    aux_var(:,1) = Uvel(:) - f_u(:)
    aux_var(:,2) = press(:) - f_P(:)
    aux_var(:,3) = u_integrated(:,n_mom(2)) - f_v(:)/f_T(:)*f_P(:)

    !! Forward derivative
    CALL c_diff_fast( aux_var(:,1:3), duF(1:3,1:nwlt,1:dim), d2u(1:3,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 3, 1, 3) !! derivatives are low order downwind or forward-biased
    !CALL c_diff_fast( aux_var(:,3), duF(3,1:nwlt,1:dim), d2u(:,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 1, 1, 1) !! derivatives are low order downwind or forward-biased
!--Go through all Boundary points that are specified

    !PRINT*, 'U-C maximum is: ', MAXVAL(Uvel(:) - sos(:))

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          IF( face(1) == -1) THEN  ! Xmin face (internal points) 
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                shift = ng*(n_den-1)
                user_rhs(shift+iloc(1:nloc)) = - gamma_inp*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(duF(2,iloc(1:nloc),1)*F_compress - u_integrated(iloc(1:nloc),n_den)*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),1))  & !! the X mom term
                                             - duF(3,1:nwlt,2)
                !user_rhs(shift+iloc(1:nloc)) = - (f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/F_compress/f_T(iloc(1:nloc))*(duF(2,iloc(1:nloc),1)*F_compress - u_integrated(iloc(1:nloc),n_den)*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),1))
		IF(tvinflow .AND. .NOT. modified_inflow_TS)  user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) - u_integrated(iloc(1:nloc),n_den)*(fp_T(iloc(1:nloc))/f_T(iloc(1:nloc)) - gamma_inp/sos(iloc(1:nloc))*fp_u(iloc(1:nloc))) 
		IF(tvinflow .AND. modified_inflow_TS)  user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) + fp_rho(iloc(1:nloc))  &
                                                                                    - r_wave_num/perturb_freq*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(fp_P(iloc(1:nloc)) - u_integrated(iloc(1:nloc),n_den)*sos(iloc(1:nloc))*fp_u(iloc(1:nloc)))

            END IF
          END IF
       END IF
    END DO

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



    !!! Freund buffer layer
    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
      !hyper_mask = set_hyper_mask(ng) 
       CALL hyperbolic(u_integrated,ng,user_rhs)
       IF( par_rank .EQ. 0 ) PRINT *, 'Using Hyperbolic Module'
    END IF


  END FUNCTION user_rhs

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!! ****** D-Right Hand Side ******!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  FUNCTION user_Drhs (u_p, u_prev, meth)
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
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,fp_u,fp_T,f_P,fp_P,fp_rho
    REAL (pr), DIMENSION(nwlt) :: p_prev,p,Uvelp,Uvel_prev,DUvel
    REAL (pr), DIMENSION (ng,dim+3) :: aux_var
    REAL (pr), DIMENSION (dim+3,ng,dim) :: duF
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 

   !!!! for disturbance band RHS function       
    IF (use_disturbance_band) THEN
       CALL disturbance_band_calc_Drhs(u_p, u_prev)
       CALL disturbance_band_func(user_Drhs,1)
    END IF

    IF (inflow_mean) THEN
	f_u(:) = meanflow_aux(:,2)
        f_v(:) = meanflow_aux(:,3)
        f_T(:) = meanflow_aux(:,4)/meanflow_aux(:,1)
	f_P(:) = meanflow_aux(:,4)
    ELSE
       f_u(:)   = map_initial_inflow(2) !! U velocity
       f_v(:)   = map_initial_inflow(3) !! V velocity
       f_T(:) = 1.0_pr/map_initial_inflow(5) !! Temperature
       f_P(:) = 1.0_pr !! pressure
    END IF

    IF(tvinflow) THEN
       fp_u(:) = map_perturb_inflow(3,.TRUE.)
       fp_T(:) = map_perturb_inflow(5,.TRUE.)
       !fp_P(:) = map_perturb_inflow(2,.TRUE.)
       !fp_rho(:) = 1.0_pr/f_T(:)*(fp_P(:) - f_P(:)/f_T(:)*fp_T(:))
    END IF

    p(:) = (u_p(:,n_eng) &
         + 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2*u_p(:,n_den) &
         - SUM(u_prev(:,n_mom(1):n_mom(dim))*u_p(:,n_mom(1):n_mom(dim)),DIM=2)/u_prev(:,n_den))*(gamma_inp - 1.0_pr)/F_compress

    Uvel_prev(:) = u_prev(:,n_mom(1))/u_prev(:,n_den)
    DUvel(:)     = (u_p(:,n_mom(1)) - u_p(:,n_den)*Uvel_prev(:))/u_prev(:,n_den)

    aux_var(:,1) = p(:)
    aux_var(:,2) = Uvel_prev(:) 
    aux_var(:,3) = DUvel(:)
    aux_var(:,4) = u_p(:,n_mom(2))
    aux_var(:,5) = f_u(:)

    CALL c_diff_fast( aux_var(:,1:dim+3), duF(1:dim+3,1:nwlt,1:dim), d2u(1:dim+3,1:nwlt,1:dim), j_lev, nwlt, 1, 10, dim+3, 1, dim+3) !! derivatives are low order downwind or forward-biased

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution

!--Go through all Boundary points that are specified!
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          IF( face(1) == -1  ) THEN  ! Xmin face (internal points) 
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                shift = ng*(n_den-1)
                user_Drhs(shift+iloc(1:nloc)) = -gamma_inp*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(F_compress*duF(1,iloc(1:nloc),1) & 
                                              - sos(iloc(1:nloc))*(u_p(iloc(1:nloc),n_den)*(duF(2,iloc(1:nloc),1) - duF(5,iloc(1:nloc),1)) + u_prev(iloc(1:nloc),n_den)*duF(3,iloc(1:nloc),1))) &
                                              - duF(4,iloc(1:nloc),2)
                IF(tvinflow .AND. .NOT. modified_inflow_TS)  user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) - (fp_T(iloc(1:nloc))/f_T(iloc(1:nloc)) - gamma_inp/sos(iloc(1:nloc))*fp_u(iloc(1:nloc)))*u_p(iloc(1:nloc),n_den)
                IF(tvinflow .AND. modified_inflow_TS)        user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) + r_wave_num/perturb_freq*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))*u_p(iloc(1:nloc),n_den)*fp_u(iloc(1:nloc))
                                              
            END IF
          END IF
       END IF
    END DO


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
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,f_P,fp_u,fp_T
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )

   !!!! for disturbance band RHS function       
    IF (use_disturbance_band)  THEN
       CALL disturbance_band_calc_Drhs_diag(u_prev)
       CALL disturbance_band_func(user_Drhs_diag,2)
    END IF 


    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)


    p_diag(:) = 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2*(gamma_inp - 1.0_pr)/F_compress

    IF (inflow_mean) THEN
	f_u(:) = meanflow_aux(:,2)
        !f_v(:) = meanflow_aux(:,3)
        f_T(:) = meanflow_aux(:,4)/meanflow_aux(:,1)
	f_P(:) = meanflow_aux(:,4)
    ELSE
       f_u(:)   = map_initial_inflow(2) !! U velocity
       !f_v(:)   = map_initial_inflow(3) !! V velocity
       f_T(:) = 1.0_pr/map_initial_inflow(5) !! Temperature
       f_P(:) = 1.0_pr !! pressure
    END IF

    IF(tvinflow) THEN
       fp_u(:) = map_perturb_inflow(3,.TRUE.)
       fp_T(:) = map_perturb_inflow(5,.TRUE.)
    END IF


    aux_var(:,1) = f_u(:)
    aux_var(:,2) = u_prev(:,n_mom(1))/u_prev(:,n_den)

    CALL c_diff_fast( aux_var(:,1:2), duF(1:2,1:nwlt,1:dim), du_dummy(1:2,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 2, 1, 2) !! derivatives are low order downwind or forward-biased

    !! Calculate the speed of sounds
    sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution

!--Go through all Boundary points that are specified
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          IF( face(1) == -1  ) THEN  ! Xmin face (internal points) 
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                shift = ng*(n_den-1)
                user_Drhs_diag(shift+iloc(1:nloc)) = -gamma_inp*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2 & 
                                                   *(F_compress*du_diag(iloc(1:nloc),1)*p_diag(iloc(1:nloc)) & 
                                                   - sos(iloc(1:nloc))*(duF(2,iloc(1:nloc),1) - duF(1,iloc(1:nloc),1) - u_prev(iloc(1:nloc),n_mom(1))/u_prev(iloc(1:nloc),n_den)*du_diag(iloc(1:nloc),1)))

                IF(tvinflow .AND. .NOT. modified_inflow_TS) user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) - fp_T(iloc(1:nloc))/f_T(iloc(1:nloc)) + gamma_inp/sos(iloc(1:nloc))*fp_u(iloc(1:nloc))
		IF(tvinflow .AND. modified_inflow_TS)       user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) + r_wave_num/perturb_freq*(f_u(iloc(1:nloc)) - sos(iloc(1:nloc)))/sos(iloc(1:nloc))*fp_u(iloc(1:nloc))
 
            END IF
          END IF
       END IF
    END DO

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 
    
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
      !hyper_mask = set_hyper_mask(ng) 
      CALL hyperbolic_diag(user_Drhs_diag, ng)
    END IF


  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    USE variable_mapping
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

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
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag
    REAL (pr), DIMENSION(nwlt,2) :: integrand_tke
    REAL (pr), DIMENSION(dim) :: sum_tke
    INTEGER :: i,idim 

    !
    ! There is no obstacle in flow
    !

  !PRINT*, 'I am outside!'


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


    outflow_pressure_mean = .FALSE.
    call input_logical ('outflow_pressure_mean',outflow_pressure_mean,'default', 'outflow_pressure_mean: T to use average pressure at outflow ' )

    blasius_mean = .FALSE.
    call input_logical ('blasius_mean',blasius_mean,'default', 'blasius_mean: T to use blasius profile at the inflow for mean u, v and T ' )

    modified_inflow_TS = .FALSE.
    call input_logical ('modified_inflow_TS',modified_inflow_TS,'default', 'modified_inflow_TS: modify the inflow according to the new TS formulation' )  

    wlt_filtering = .FALSE.
    call input_logical ('wlt_filtering',wlt_filtering,'default', 'wlt_filtering: filter wavelet coef on jmax' )



    IC_with_TS = .FALSE.
    call input_logical ('IC_with_TS',IC_with_TS,'default', 'IC_with_TS: Add TS waves on top of the intial condition' )

    enforce_BL_inflow = .FALSE.
    call input_logical ('enforce_BL_inflow',enforce_BL_inflow,'default', 'enforce_BL_inflow: enforce blasius solution at the left (inflow) boundary' )

    inflow_mean = .FALSE.
    call input_logical ('inflow_mean',inflow_mean,'default', 'inflow_mean: T to use mean profiles for inflow BC' )

    tvInflow = .FALSE.
    call input_logical ('tvInflow',tvInflow,'default', 'tvInflow: T to use time varying inflow profiles' )
    IF (tvInflow) call input_real ('t0_perturb',t0_perturb,'default',' Initial time to start the perurbation')


    pressure_correction = .FALSE.
    call input_logical ('pressure_correction',pressure_correction,'default', 'pressure_correction: T to modify pressure term' )

    pressure_pulse = .FALSE.
    

    use_mean_freund = .FALSE.
    call input_logical ('use_mean_freund',use_mean_freund,'default', 'use_mean_freund: T to make damping term the mean for inflow BC' )

    !call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

    !Correct thermo averages
    correct_thermo = -1
    call input_integer ('correct_thermo',correct_thermo,'default',' Correct thermodynamic average profiles: 0-none, 1-Ma=1.5, 2-Ma=3' ) 
    IF (correct_thermo .GT. 2) CALL error( 'Unknown selection to correct channer thermodynamics')

    call input_logical ('use_OS_IC',use_OS_IC,'stop', 'use_OS_IC: Use the Orr-Sommerfield solution from file for the IC')

    IC_with_Avg = .FALSE.
    call input_logical ('IC_with_Avg',IC_with_Avg,'stop', 'IC_with_Avg: USE Rey Avg values for Initial Condition')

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

    LOGICAL, SAVE :: header_flag = .TRUE.
 
    IF (saveUtil) u(:,n_util) = 0.0_pr  ! dummy field 
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )

    !CALL print_extrema(u(:,n_mom_avg(1)),nwlt,'this is the exterma before: ')
    CALL compressible_cal_mean( t_local, flag )
    !CALL print_extrema(u(:,n_mom_avg(1)),nwlt,'this is the exterma after: ')
        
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
       min_w = MINVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
       max_w = MAXVAL(ulocal(:,n_mom(3))/ulocal(:,n_den))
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

  SUBROUTINE  user_pre_process
    USE variable_mapping
    IMPLICIT NONE

    ! Random noise
    INTEGER :: iseedsize
    REAL (pr), DIMENSION(nwlt) :: rand_array
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
    INTEGER, SAVE :: add_noise=.TRUE.

    REAL (pr), DIMENSION(1:nwlt,1:n_integrated) :: u_tmp 
    INTEGER :: i, l
    REAL (pr), DIMENSION(nwlt) :: mu_loc, Uvel, Temperature
!    REAL (pr), DIMENSION(nwlt) :: Pressure 
    REAL (pr)                  :: a0_in, cv_loc
    REAL (pr)                  :: tmp1, tmp2, tmp3
    REAL (pr)                  :: rho_m_before, rho_m_after,Inflow_time

    LOGICAL, SAVE :: first_skip = .TRUE.   !  Skip the first iteration
    LOGICAL, SAVE :: filter_field_flag = .TRUE.
    
    !! for inflow BL
    REAL (pr), DIMENSION (nwlt) :: f_v,f_u,f_rho,p_correctedF
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys
    REAL (pr), DIMENSION(2,nwlt,dim) :: duF,d2u 

    REAL (pr), DIMENSION (nwlt,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used

    REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho

    x_phys(:,:) = user_mapping(x,nwlt,t)

    CALL compressible_pre_process()

    !! FREUND user_preprcocesing for Varying internal/external flows
    IF( ALLOCATED(freund_damping_target_varying) ) DEALLOCATE( freund_damping_target_varying )
    ALLOCATE( freund_damping_target_varying(nwlt,2,dim,n_integrated) )
    freund_damping_target_varying = 0.0_pr 

    !! USE mean for the inflow or Blasius (Default)
    IF (use_mean_freund) THEN
       freund_damping_target_varying(1:nwlt,1,1,n_den:n_mom(dim)) = u(1:nwlt,n_den_avg:n_mom_avg(dim))
       freund_damping_target_varying(1:nwlt,1,1,n_eng) = u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress + & 
                                                         0.5_pr*SUM(u(1:nwlt,n_mom_avg(1):n_mom_avg(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den_avg)

    ELSE !!! THEN Specify the energy term
       CALL map_freund_inflow(freund_damping_target_varying(1:nwlt,1,1,n_den:n_mom(2)), nwlt, 3)
       freund_damping_target_varying(1:nwlt,1,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                       + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress
    END IF


    !! Pressure correction for algebraic BC
    IF( ALLOCATED(p_corrected) ) DEALLOCATE( p_corrected )
    ALLOCATE( p_corrected(nwlt) )
    p_corrected = 1.0_pr 

    IF( ALLOCATED(meanflow_aux) ) DEALLOCATE( meanflow_aux )
    ALLOCATE( meanflow_aux(nwlt,dim+2) )
    meanflow_aux(:,1) = u(1:nwlt,n_den_avg)
    meanflow_aux(:,2) = u(1:nwlt,n_mom_avg(1))/u(1:nwlt,n_den_avg)
    meanflow_aux(:,3) = u(1:nwlt,n_mom_avg(2))/u(1:nwlt,n_den_avg)
    meanflow_aux(:,4) = u(1:nwlt,n_prs_avg)

    IF(pressure_correction) THEN
        p_corrected = calc_pressure( u(1:nwlt,1:n_integrated), nwlt, n_integrated ) 
    END IF

    IF (use_freund_damping) THEN

       !! ************ YMAX Region: free stream ********* !!
       freund_damping_target_varying(1:nwlt,2,2,n_den)    = freund_damping_target_varying(1:nwlt,1,1,n_den) 
       freund_damping_target_varying(1:nwlt,2,2,n_mom(1)) = freund_damping_target_varying(1:nwlt,1,1,n_mom(1))!/freund_damping_target_varying(1:nwlt,1,1,n_den)*u(1:nwlt,n_den) 
       freund_damping_target_varying(1:nwlt,2,2,n_mom(2)) = freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) 

       freund_damping_target_varying(1:nwlt,2,2,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                       + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress

       !! ************ XMIN Region: Inflow stream ********* !! -------> Pressure corrected if needed	
       ! Calculate the velocities
       f_u   = freund_damping_target_varying(1:nwlt,1,1,n_mom(1))/freund_damping_target_varying(1:nwlt,1,1,n_den)				        
       f_v   = freund_damping_target_varying(1:nwlt,1,1,n_mom(2))/freund_damping_target_varying(1:nwlt,1,1,n_den)

       ! recalculate the modiefied density
       freund_damping_target_varying(1:nwlt,1,1,n_den) = p_corrected(:)*freund_damping_target_varying(1:nwlt,1,1,n_den)
       ! recalculate the modified momentum terms
       freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = freund_damping_target_varying(1:nwlt,1,1,n_den)*f_u
       freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = freund_damping_target_varying(1:nwlt,1,1,n_den)*f_v
       
!! ************ XMAX Region: Outflow stream ********* !!
       !outflow target fields: no density or momentum
       IF (outflow_pressure_mean) THEN
           freund_damping_target_varying(1:nwlt,2,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                           + u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
       ELSE
            freund_damping_target_varying(1:nwlt,2,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                            + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress !!+ u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
       END IF
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!!! This is used for derivative calculation in the convective part for the max zones
    IF (use_freund_convect) THEN
       freund_damping_target_varying(1:nwlt,1,2,1:n_integrated) = freund_damping_target_varying(1:nwlt,1,1,1:n_integrated)
    END IF

  END IF


   IF(wlt_filtering) CALL wlt_lowpass_filt(u,n_integrated,j_mx-1)

   IF (use_disturbance_band) THEN
      CALL disturbance_band_setup()
      CALL user_disturbance_target(u(1:nwlt,1:n_var))
   END IF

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


    f_u(:)   = map_initial_inflow(2) !! U velocity
    f_v(:)   = map_initial_inflow(3) !! V velocity
    S_eng(:) = 1.0_pr/map_initial_inflow(5) !! Temperature
!!!!!!

    CALL compressible_post_process() 
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 
    
IF(enforce_BL_inflow) THEN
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
                   ELSE IF(ie == n_eng) THEN
                      u(iloc(1:nloc),ie) = u(iloc(1:nloc),n_den)*(S_eng(iloc(1:nloc))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2))       !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
             END IF
          END IF
       END DO
    END DO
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

  FUNCTION  map_initial_inflow(type_u)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: type_u !! type_u is either 2,3 or 5
    !INTEGER,INTENT (IN),DIMENSION(nwlt) :: iloc
    INTEGER :: ii,jj,iii
    
    REAL (pr), DIMENSION (nwlt) :: map_initial_inflow,eta_temp
    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4
    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,edge_shift,maxval_v
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 

    x_phys(:,:) = user_mapping(x, nwlt, t)
        
    IF (type_u /=2 .AND. type_u /=3 .AND. type_u /=5) THEN
       PRINT*, 'There is a problem in type_u for inflow BC'
       STOP(-1)
    END IF

    maxval_v = MAXVAL(Finp(:,3))
    CALL parallel_global_sum( REALMAXVAL=maxval_v )
	
    edge_shift  = Rel0_inp**2/Re_inp
    
    map_initial_inflow(:) = 0.0_pr	
    
    DO jj=1,nwlt

      !IF (x_phys(jj,1) < 1.0_pr) THEN !! only do for negative x

       !eta_temp(jj) = x_phys(jj,2)/(x_phys(jj,1) + edge_shift)*SQRT(Re_inp)*SQRT(edge_shift +x_phys(jj,1))
       
       eta_temp(jj) = x_phys(jj,2)*SQRT(Re_inp)/SQRT(edge_shift + x_phys(jj,1))
       !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)
       
       IF (eta_temp(jj) .LE. 16.92_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
          DO ii=2,99
             IF(ABS(eta_temp(jj) -  Finp(ii,1)) .LE. 1e-6) THEN !!! Exactly equal
                
                map_initial_inflow(jj) = Finp(ii,type_u) 
                EXIT
             ELSEIF (eta_temp(jj) > Finp(ii,1) .AND. eta_temp(jj) < Finp(ii+1,1)) THEN !!! other points                

                Coef_tot1 = (Finp(ii-1,1) - Finp(ii  ,1))*(Finp(ii-1,1) - Finp(ii+1,1))*(Finp(ii-1,1) - Finp(ii+2,1));
                Coef_tot2 = (Finp(ii,1  ) - Finp(ii-1,1))*(Finp(ii,1  ) - Finp(ii+1,1))*(Finp(ii  ,1) - Finp(ii+2,1));
                Coef_tot3 = (Finp(ii+1,1) - Finp(ii-1,1))*(Finp(ii+1,1) - Finp(ii  ,1))*(Finp(ii+1,1) - Finp(ii+2,1));
                Coef_tot4 = (Finp(ii+2,1) - Finp(ii-1,1))*(Finp(ii+2,1) - Finp(ii  ,1))*(Finp(ii+2,1) - Finp(ii+1,1));
                
                lambda1 =         (eta_temp(jj) - Finp(ii  ,1));
                lambda1 = lambda1*(eta_temp(jj) - Finp(ii+1,1));
                lambda1 = lambda1*(eta_temp(jj) - Finp(ii+2,1));
                
                lambda2 =         (eta_temp(jj) - Finp(ii-1,1));
                lambda2 = lambda2*(eta_temp(jj) - Finp(ii+1,1));
                lambda2 = lambda2*(eta_temp(jj) - Finp(ii+2,1));
                
                lambda3 =         (eta_temp(jj) - Finp(ii-1,1));
                lambda3 = lambda3*(eta_temp(jj) - Finp(ii  ,1));
                lambda3 = lambda3*(eta_temp(jj) - Finp(ii+2,1));
                
                lambda4 =         (eta_temp(jj) - Finp(ii-1,1));
                lambda4 = lambda4*(eta_temp(jj) - Finp(ii  ,1));
                lambda4 = lambda4*(eta_temp(jj) - Finp(ii+1,1));
                
                lambda1 = lambda1/Coef_tot1;
                lambda2 = lambda2/Coef_tot2;
                lambda3 = lambda3/Coef_tot3;
                lambda4 = lambda4/Coef_tot4;
                
                map_initial_inflow(jj) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
                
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


             map_initial_inflow(jj) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
                        
          END IF
          IF (eta_temp(jj) > Finp(100,1) .AND. eta_temp(jj) < Finp(101,1)) THEN !!! FINAL points
             !!ii = 100 change index for interpolation
             iii = 99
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

             map_initial_inflow(jj) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
          END IF

       IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
                   map_initial_inflow(jj) = Finp(1,type_u)
       END IF

       ELSE !! Free stream points

          IF (type_u .EQ. 2) THEN
             map_initial_inflow(jj) = 1.0_pr
          ELSE IF (type_u .EQ. 3) THEN
             map_initial_inflow(jj) = maxval_v !0.00101390_pr
          ELSE
             map_initial_inflow(jj) = 1.0_pr
          END IF
          
       END IF

       IF (type_u .EQ. 2) THEN
          map_initial_inflow(jj) = MIN(map_initial_inflow(jj),1.0_pr)
       ELSE IF (type_u .EQ. 3) THEN
          !map_initial_inflow(jj) =  map_initial_inflow(jj)*SQRT(Re_inp*0.698_pr/0.00138643_pr)/SQRT(Re_inp*0.698_pr/0.00138643_pr)
          map_initial_inflow(jj) =  map_initial_inflow(jj)*100.0_pr/SQRT(Re_inp)/SQRT(x_phys(jj,1) + edge_shift) 
       ELSE
          map_initial_inflow(jj) = 1.0_pr/map_initial_inflow(jj) !! change Tepmerature to density 
       END IF

    !END IF !! TEST

    END DO

  END FUNCTION map_initial_inflow

!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  SUBROUTINE  map_freund_inflow(u_freund, nlocal, ne_local)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER :: type_u !! type_u is either 2,3 or 5
    INTEGER, INTENT (IN) :: nlocal
    INTEGER, INTENT (IN) :: ne_local
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(INOUT)  :: u_freund

    INTEGER :: ii,jj,iii
    
    REAL (pr), DIMENSION (nwlt) :: eta_temp
    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4,tmpxyz
    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,edge_shift,maxval_v
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 

    x_phys(:,:) = user_mapping(x, nwlt, t)
        
    !IF (type_u /=2 .AND. type_u /=3 .AND. type_u /=5) THEN
    !   PRINT*, 'There is a problem in type_u for inflow BC'
    !   STOP(-1)
    !END IF

    maxval_v = MAXVAL(Finp(:,3))
    CALL parallel_global_sum( REALMAXVAL=maxval_v )	
    edge_shift  = Rel0_inp**2/Re_inp	
    
    DO jj=1,nlocal

       !! Find the similarity length (at x=0)       
       !eta_temp(jj) = x_phys(jj,2)*SQRT(Re_inp)/SQRT(edge_shift)
       tmpxyz = x_phys(jj,1)
       !IF(tmpxyz .LE. 0.0_pr) tmpxyz = 0.0_pr

          eta_temp(jj) = x_phys(jj,2)*SQRT(Re_inp)/SQRT(edge_shift + tmpxyz)
       
          IF (eta_temp(jj) .LE. 16.92_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
             DO ii=2,99
                IF(ABS(eta_temp(jj) -  Finp(ii,1)) .LE. 1e-8) THEN !!! Exactly equal
                
		   type_u = 2
                   u_freund(jj,type_u) = Finp(ii,type_u) 
		   type_u = 3
                   u_freund(jj,type_u) = Finp(ii,type_u)
		   type_u = 5
                   u_freund(jj,1) = Finp(ii,type_u)

                   EXIT
                ELSEIF (eta_temp(jj) > Finp(ii,1) .AND. eta_temp(jj) < Finp(ii+1,1)) THEN !!! other points
                
                   Coef_tot1 = (Finp(ii-1,1) - Finp(ii  ,1))*(Finp(ii-1,1) - Finp(ii+1,1))*(Finp(ii-1,1) - Finp(ii+2,1));
                   Coef_tot2 = (Finp(ii,1  ) - Finp(ii-1,1))*(Finp(ii,1  ) - Finp(ii+1,1))*(Finp(ii  ,1) - Finp(ii+2,1));
                   Coef_tot3 = (Finp(ii+1,1) - Finp(ii-1,1))*(Finp(ii+1,1) - Finp(ii  ,1))*(Finp(ii+1,1) - Finp(ii+2,1));
                   Coef_tot4 = (Finp(ii+2,1) - Finp(ii-1,1))*(Finp(ii+2,1) - Finp(ii  ,1))*(Finp(ii+2,1) - Finp(ii+1,1));
                
                   lambda1 =         (eta_temp(jj) - Finp(ii  ,1));
                   lambda1 = lambda1*(eta_temp(jj) - Finp(ii+1,1));
                   lambda1 = lambda1*(eta_temp(jj) - Finp(ii+2,1));
                
                   lambda2 =         (eta_temp(jj) - Finp(ii-1,1));
                   lambda2 = lambda2*(eta_temp(jj) - Finp(ii+1,1));
                   lambda2 = lambda2*(eta_temp(jj) - Finp(ii+2,1));
                
                   lambda3 =         (eta_temp(jj) - Finp(ii-1,1));
                   lambda3 = lambda3*(eta_temp(jj) - Finp(ii  ,1));
                   lambda3 = lambda3*(eta_temp(jj) - Finp(ii+2,1));
                
                   lambda4 =         (eta_temp(jj) - Finp(ii-1,1));
                   lambda4 = lambda4*(eta_temp(jj) - Finp(ii  ,1));
                   lambda4 = lambda4*(eta_temp(jj) - Finp(ii+1,1));
                
                   lambda1 = lambda1/Coef_tot1;
                   lambda2 = lambda2/Coef_tot2;
                   lambda3 = lambda3/Coef_tot3;
                   lambda4 = lambda4/Coef_tot4;
                
		   type_u = 2
                   u_freund(jj,type_u) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
		   
		   type_u = 3
                   u_freund(jj,type_u) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
		   
		   type_u = 5
                   u_freund(jj,1) = lambda1*Finp(ii-1,type_u) + lambda2*Finp(ii,type_u) + lambda3*Finp(ii+1,type_u) + lambda4*Finp(ii+2,type_u)
                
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


                type_u = 2
                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
	        type_u = 3
                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
	        type_u = 5
                u_freund(jj,1) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
                        
             END IF
             IF (eta_temp(jj) > Finp(100,1) .AND. eta_temp(jj) < Finp(101,1)) THEN !!! FINAL points
                !!ii = 100 change index for interpolation
                iii = 99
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

	        type_u = 2
                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
	        type_u = 3
                u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)
	        type_u = 5
                u_freund(jj,1) = lambda1*Finp(iii-1,type_u) + lambda2*Finp(iii,type_u) + lambda3*Finp(iii+1,type_u) + lambda4*Finp(iii+2,type_u)

             END IF

             IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
                type_u = 2
                u_freund(jj,type_u) = Finp(1,type_u)
                type_u = 3
                u_freund(jj,type_u) = Finp(1,type_u)
                type_u = 5
                u_freund(jj,1) = Finp(1,type_u)
             END IF

          ELSE !! Free stream points

             type_u = 2
             u_freund(jj,type_u) = 1.0_pr

             type_u = 3
             u_freund(jj,type_u) = maxval_v

             type_u = 5
             u_freund(jj,1) = 1.0_pr
          
         END IF
         !! FIX the density	
         type_u = 5
         u_freund(jj,1) = 1.0_pr/u_freund(jj,1)
         !! FIX the U velocity and make it momentum	
         type_u = 2
         u_freund(jj,type_u) = MIN(u_freund(jj,type_u),1.0_pr)
         u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u) 
         !! USE the right scaling for V	
         type_u = 3
         u_freund(jj,type_u) = u_freund(jj,type_u)*100.0_pr/SQRT(Re_inp)/SQRT(tmpxyz + edge_shift)
         u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u) 
       
!!      ELSE !! if outside of the FREUND zone
!!            u_freund(jj,1) = 0.0_pr
!!	    u_freund(jj,2) = 0.0_pr
!!           u_freund(jj,3) = 0.0_pr
!!      END IF

   END DO

  END SUBROUTINE map_freund_inflow

!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  FUNCTION  map_perturb_inflow(type_p,time_derv)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: type_p !! type_u is either 2,3 or 5
    INTEGER :: ii,jj,iii
    LOGICAL (pr), INTENT (IN), OPTIONAL :: time_derv
    REAL (pr), DIMENSION (nwlt) :: map_perturb_inflow,eta_temp,perturb_I,perturb_R
    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4
    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,k_wave_num
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 

    x_phys(:,:) = user_mapping(x, nwlt, t)
        
    IF (type_p /=2 .AND. type_p /=3 .AND. type_p /=4 .AND. type_p /= 5) THEN
       PRINT*, 'There is a problem in type_u for inflow'
       STOP  'error' 
    END IF
    
    perturb_R(:) = 0.0_pr
    perturb_I(:) = 0.0_pr
    
    DO jj=1,nwlt
       
       eta_temp(jj) = x_phys(jj,2)
       
       IF (eta_temp(jj) .GE. 0.0_pr .AND. eta_temp(jj) .LT. Fpert(82,1)) THEN
          DO ii=2,79
             IF(eta_temp(jj) .EQ. Fpert(ii,1)) THEN !!! Exactly equal
                
                perturb_R(jj) = Fpert(ii,type_p) 
                perturb_I(jj) = Ipert(ii,type_p)
                EXIT
                
             ELSEIF (eta_temp(jj) .GE. Fpert(ii,1) .AND. eta_temp(jj) .LE. Fpert(ii+1,1)) THEN !!! other points
                
                Coef_tot1 = (Fpert(ii-1,1) - Fpert(ii  ,1))*(Fpert(ii-1,1) - Fpert(ii+1,1))*(Fpert(ii-1,1) - Fpert(ii+2,1));
                Coef_tot2 = (Fpert(ii,1  ) - Fpert(ii-1,1))*(Fpert(ii,1  ) - Fpert(ii+1,1))*(Fpert(ii  ,1) - Fpert(ii+2,1));
                Coef_tot3 = (Fpert(ii+1,1) - Fpert(ii-1,1))*(Fpert(ii+1,1) - Fpert(ii  ,1))*(Fpert(ii+1,1) - Fpert(ii+2,1));
                Coef_tot4 = (Fpert(ii+2,1) - Fpert(ii-1,1))*(Fpert(ii+2,1) - Fpert(ii  ,1))*(Fpert(ii+2,1) - Fpert(ii+1,1));
                
                lambda1 =         (eta_temp(jj) - Fpert(ii  ,1));
                lambda1 = lambda1*(eta_temp(jj) - Fpert(ii+1,1));
                lambda1 = lambda1*(eta_temp(jj) - Fpert(ii+2,1));
                
                lambda2 =         (eta_temp(jj) - Fpert(ii-1,1));
                lambda2 = lambda2*(eta_temp(jj) - Fpert(ii+1,1));
                lambda2 = lambda2*(eta_temp(jj) - Fpert(ii+2,1));
                
                lambda3 =         (eta_temp(jj) - Fpert(ii-1,1));
                lambda3 = lambda3*(eta_temp(jj) - Fpert(ii  ,1));
                lambda3 = lambda3*(eta_temp(jj) - Fpert(ii+2,1));
                
                lambda4 =         (eta_temp(jj) - Fpert(ii-1,1));
                lambda4 = lambda4*(eta_temp(jj) - Fpert(ii  ,1));
                lambda4 = lambda4*(eta_temp(jj) - Fpert(ii+1,1));
                
                lambda1 = lambda1/Coef_tot1;
                lambda2 = lambda2/Coef_tot2;
                lambda3 = lambda3/Coef_tot3;
                lambda4 = lambda4/Coef_tot4;
                
                perturb_R(jj) = lambda1*Fpert(ii-1,type_p) + lambda2*Fpert(ii,type_p) + lambda3*Fpert(ii+1,type_p) + lambda4*Fpert(ii+2,type_p)
                perturb_I(jj) = lambda1*Ipert(ii-1,type_p) + lambda2*Ipert(ii,type_p) + lambda3*Ipert(ii+1,type_p) + lambda4*Ipert(ii+2,type_p)

                EXIT
             END IF
          END DO
          !! Set the initial points
          IF (eta_temp(jj) > Fpert(1,1) .AND. eta_temp(jj) < Fpert(2,1)) THEN !!! INITIAL points
             !!ii = 2 change index for interpolation
             iii = 2
             Coef_tot1 = (Fpert(iii-1,1) - Fpert(iii  ,1))*(Fpert(iii-1,1) - Fpert(iii+1,1))*(Fpert(iii-1,1) - Fpert(iii+2,1));
             Coef_tot2 = (Fpert(iii,1  ) - Fpert(iii-1,1))*(Fpert(iii,1  ) - Fpert(iii+1,1))*(Fpert(iii  ,1) - Fpert(iii+2,1));
             Coef_tot3 = (Fpert(iii+1,1) - Fpert(iii-1,1))*(Fpert(iii+1,1) - Fpert(iii  ,1))*(Fpert(iii+1,1) - Fpert(iii+2,1));
             Coef_tot4 = (Fpert(iii+2,1) - Fpert(iii-1,1))*(Fpert(iii+2,1) - Fpert(iii  ,1))*(Fpert(iii+2,1) - Fpert(iii+1,1));
             
             lambda1 =         (eta_temp(jj) - Fpert(iii  ,1));
             lambda1 = lambda1*(eta_temp(jj) - Fpert(iii+1,1));
             lambda1 = lambda1*(eta_temp(jj) - Fpert(iii+2,1));
             
             lambda2 =         (eta_temp(jj) - Fpert(iii-1,1));
             lambda2 = lambda2*(eta_temp(jj) - Fpert(iii+1,1));
             lambda2 = lambda2*(eta_temp(jj) - Fpert(iii+2,1));
             
             lambda3 =         (eta_temp(jj) - Fpert(iii-1,1));
             lambda3 = lambda3*(eta_temp(jj) - Fpert(iii  ,1));
             lambda3 = lambda3*(eta_temp(jj) - Fpert(iii+2,1));
             
             lambda4 =         (eta_temp(jj) - Fpert(iii-1,1));
             lambda4 = lambda4*(eta_temp(jj) - Fpert(iii  ,1));
             lambda4 = lambda4*(eta_temp(jj) - Fpert(iii+1,1));
             
             lambda1 = lambda1/Coef_tot1;
             lambda2 = lambda2/Coef_tot2;
             lambda3 = lambda3/Coef_tot3;
             lambda4 = lambda4/Coef_tot4;


             perturb_R(jj) = lambda1*Fpert(iii-1,type_p) + lambda2*Fpert(iii,type_p) + lambda3*Fpert(iii+1,type_p) + lambda4*Fpert(iii+2,type_p)
             perturb_I(jj) = lambda1*Ipert(iii-1,type_p) + lambda2*Ipert(iii,type_p) + lambda3*Ipert(iii+1,type_p) + lambda4*Ipert(iii+2,type_p)
                        
          END IF
          IF (eta_temp(jj) > Fpert(80,1) .AND. eta_temp(jj) < Fpert(81,1)) THEN !!! FINAL points
             !!ii = 100 change index for interpolation
             iii = 81
             Coef_tot1 = (Fpert(iii-1,1) - Fpert(iii  ,1))*(Fpert(iii-1,1) - Fpert(iii+1,1))
             Coef_tot2 = (Fpert(iii,1  ) - Fpert(iii-1,1))*(Fpert(iii,1  ) - Fpert(iii+1,1))
             Coef_tot3 = (Fpert(iii+1,1) - Fpert(iii-1,1))*(Fpert(iii+1,1) - Fpert(iii  ,1))
             
             lambda1 =         (eta_temp(jj) - Fpert(iii  ,1));
             lambda1 = lambda1*(eta_temp(jj) - Fpert(iii+1,1));
             
             lambda2 =         (eta_temp(jj) - Fpert(iii-1,1));
             lambda2 = lambda2*(eta_temp(jj) - Fpert(iii+1,1));
             
             lambda3 =         (eta_temp(jj) - Fpert(iii-1,1));
             lambda3 = lambda3*(eta_temp(jj) - Fpert(iii  ,1));

             lambda1 = lambda1/Coef_tot1;
             lambda2 = lambda2/Coef_tot2;
             lambda3 = lambda3/Coef_tot3;
             
             perturb_R(jj) = lambda1*Fpert(iii-1,type_p) + lambda2*Fpert(iii,type_p) + lambda3*Fpert(iii+1,type_p)
             perturb_I(jj) = lambda1*Ipert(iii-1,type_p) + lambda2*Ipert(iii,type_p) + lambda3*Ipert(iii+1,type_p)

          END IF
          IF (eta_temp(jj) > Fpert(81,1) .AND. eta_temp(jj) < Fpert(82,1)) THEN !!! FINAL points
             !!ii = 100 change index for interpolation
             iii = 81
             Coef_tot1 = Fpert(iii+1,1) - Fpert(iii  ,1)
	     Coef_tot2 = Fpert(iii,1  ) - Fpert(iii+1,1)
             
             lambda1 = eta_temp(jj) - Fpert(iii,1);
             lambda2 = eta_temp(jj) - Fpert(iii+1,1);
            
             lambda1 = lambda1/Coef_tot1;
             lambda2 = lambda2/Coef_tot2;
             
             perturb_R(jj) = lambda1*Fpert(iii+1,type_p) + lambda2*Fpert(iii,type_p)
             perturb_I(jj) = lambda1*Ipert(iii+1,type_p) + lambda2*Ipert(iii,type_p)

          END IF

          IF(ABS(eta_temp(jj) - Fpert(1,1)) .LE. 1e-6) THEN !!! y~0 points
                   perturb_R(jj) = Fpert(1,type_p)
	           perturb_I(jj) = Ipert(1,type_p)
          END IF

       ELSE !! Free stream points

          perturb_R(jj) = Fpert(82,type_p)
          perturb_I(jj) = Ipert(82,type_p)
          
       END IF
          
    END DO

	!k_wave_num = r_wave_num
        !IF(PRESENT(u_convect)) k_wave_num = perturb_freq/u_convect
	
	!map_perturb_inflow(:) =                         perturb_R(:)*perturb_amp*COS(k_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
        !map_perturb_inflow(:) = map_perturb_inflow(:) - perturb_I(:)*perturb_amp*SIN(k_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
	!IF(PRESENT(u_convect)) THEN
        !   map_perturb_inflow(:) = map_perturb_inflow(:)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (x_phys(:,1) - pert_center)/u_convect -  (t0_perturb + PI/perturb_freq/10.0_pr))/(PI/perturb_freq/10.0_pr)))
	!ELSE
	!   map_perturb_inflow(:) = map_perturb_inflow(:)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/10.0_pr))/(PI/perturb_freq/10.0_pr)))
	!END IF

	IF (PRESENT(time_derv)) THEN
	   !! Forcing time derivative multiply by the control function
           map_perturb_inflow(:) =                         perturb_R(:)*perturb_amp*perturb_freq*SIN(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
           map_perturb_inflow(:) = map_perturb_inflow(:) + perturb_I(:)*perturb_amp*perturb_freq*COS(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
           map_perturb_inflow(:) = map_perturb_inflow(:)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr))/(PI/perturb_freq/2.0_pr)))
           !! the control func. time derivative:
           eta_temp(:) =               perturb_R(:)*perturb_amp*COS(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
           eta_temp(:) = eta_temp(:) - perturb_I(:)*perturb_amp*SIN(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
           eta_temp(:) = eta_temp(:)*(0.5_pr*3.0_pr/(PI/perturb_freq/2.0_pr)*(1.0_pr - TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr)))**2))
           !! Sum them up
           map_perturb_inflow(:) = map_perturb_inflow(:) + eta_temp(:) 
	ELSE
           map_perturb_inflow(:) =                         perturb_R(:)*perturb_amp*COS(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
           map_perturb_inflow(:) = map_perturb_inflow(:) - perturb_I(:)*perturb_amp*SIN(r_wave_num*(x_phys(:,1) - pert_center) - perturb_freq*(t - t0_perturb))
           map_perturb_inflow(:) = map_perturb_inflow(:)*(0.5_pr + 0.5_pr*TANH(3.0_pr*(t - (t0_perturb + PI/perturb_freq/2.0_pr))/(PI/perturb_freq/2.0_pr)))
        END IF 
    
  END FUNCTION map_perturb_inflow

!!$
!!$  SUBROUTINE disturbance_band_setup()
!!$  USE variable_mapping
!!$  USE sizes
!!$  IMPLICIT NONE
!!$
!!$  IF ( use_disturbance_band ) THEN
!!$     IF( ALLOCATED(disturbance_band_source) ) DEALLOCATE( disturbance_band_source )
!!$     ALLOCATE( disturbance_band_source(nwlt,n_integrated) )
!!$     disturbance_band_source = 0.0_pr 
!!$
!!$     IF( ALLOCATED(disturbance_band_rhs) ) DEALLOCATE( disturbance_band_rhs )
!!$     ALLOCATE( disturbance_band_rhs(nwlt,n_integrated) )
!!$     disturbance_band_rhs = 0.0_pr 
!!$
!!$     IF( ALLOCATED(disturbance_band_Drhs) ) DEALLOCATE( disturbance_band_Drhs )
!!$     ALLOCATE( disturbance_band_Drhs(nwlt,n_integrated) )
!!$     disturbance_band_Drhs = 0.0_pr 
!!$
!!$     IF( ALLOCATED(disturbance_band_Drhs_diag) ) DEALLOCATE( disturbance_band_Drhs_diag )
!!$     ALLOCATE( disturbance_band_Drhs_diag(nwlt,n_integrated) )
!!$     disturbance_band_Drhs_diag = 0.0_pr 
!!$
!!$     IF( ALLOCATED(u_target) ) DEALLOCATE( u_target )
!!$     ALLOCATE( u_target(nwlt,dim+2) )
!!$     u_target = 0.0_pr
!!$
!!$  END IF
!!$
!!$  END SUBROUTINE disturbance_band_setup
!!$
!!$
!!$  SUBROUTINE disturbance_band_func(rhs_loc,id)
!!$  USE variable_mapping
!!$  USE sizes
!!$  USE compressible_mean_vars
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: rhs_loc
!!$  INTEGER, INTENT(IN) :: id !! id=0 for rhs, id=1 for Drhs, and id=2 for Drhs_diag
!!$  REAL (pr), PARAMETER :: PI = 3.14159265358979323846
!!$  REAL (pr), DIMENSION (nwlt) :: pert_zone
!!$  
!!$  INTEGER :: ie,shift
!!$
!!$  !! User deinfed Perturbation zone defined as following:
!!$  pert_zone(1:nwlt) = 1.0_pr/SQRT(2.0_pr*PI*sigma_sq)*EXP(-(x(1:nwlt,1)- pert_center)**2/2.0_pr/sigma_sq)
!!$
!!$  SELECT CASE (id)
!!$     CASE (0)
!!$        disturbance_band_source(1:nwlt,1:n_integrated) = disturbance_band_rhs(1:nwlt,1:n_integrated)
!!$     CASE (1)
!!$        disturbance_band_source(1:nwlt,1:n_integrated) = disturbance_band_Drhs(1:nwlt,1:n_integrated) 
!!$     CASE (2)
!!$        disturbance_band_source(1:nwlt,1:n_integrated) = disturbance_band_Drhs_diag(1:nwlt,1:n_integrated)
!!$  END SELECT
!!$
!!$  DO ie=1, n_integrated
!!$     shift = (ie-1)*nwlt
!!$        rhs_loc(shift+1:shift+nwlt) = rhs_loc(shift+1:shift+nwlt) +  pert_zone(1:nwlt) * disturbance_band_source(1:nwlt,ie)  
!!$  END DO
!!$
!!$  END SUBROUTINE disturbance_band_func
!!$
!!$
  SUBROUTINE user_disturbance_target(u_loc)
  USE variable_mapping
  USE sizes
  USE compressible_mean_vars
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,n_var), INTENT(IN) :: u_loc
  REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho
  
  !! Eigen functions are stored in f_Variable
  eigen_p(1:nwlt) = map_perturb_inflow(2) !! Pressure
  eigen_u(1:nwlt) = map_perturb_inflow(3) !! U velocity
  eigen_v(1:nwlt) = map_perturb_inflow(4) !! V velocity
  eigen_T(1:nwlt) = map_perturb_inflow(5) !! Temprature
  !! calculate density prime from temperature and pressure	
  eigen_rho = (eigen_p - u_loc(:,n_den)*eigen_T)/u_loc(:,n_temp)

  !! User defined Target values for disturbance band section:
  u_target(:,1) = eigen_rho(:) + u_loc(:,n_den_avg)

  u_target(:,n_mom(1)) = eigen_u(:) + u_loc(:,n_mom_avg(1))/u_loc(:,n_den_avg)

  u_target(:,n_mom(2)) = eigen_v(:) + u_loc(:,n_mom_avg(2))/u_loc(:,n_den_avg)

  u_target(:,dim+2) = eigen_T(:) + u_loc(:,n_temp_avg)


  END SUBROUTINE user_disturbance_target
!!$
!!$  SUBROUTINE disturbance_band_calc_rhs(u_loc)
!!$  USE variable_mapping
!!$  USE sizes
!!$  USE compressible_mean_vars
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_loc
!!$  REAL (pr), DIMENSION (nwlt) :: press,temp
!!$
!!$  press(:) = (u_loc(:,n_eng)-0.5_pr*SUM(u_loc(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_loc(:,n_den))/(1.0_pr/(gamm(1)-1.0_pr)) / F_compress  !pressure
!!$ 
!!$  temp(:) = press(:)/u_loc(:,n_den)  !Temperature
!!$
!!$  disturbance_band_rhs(:,:) = 0.0_pr
!!$
!!$ !! *** Set the goal first *** !!
!!$
!!$!! Density
!!$  disturbance_band_rhs(1:nwlt,n_den) = u_target(:,n_den)*u_target(:,n_mom(1))
!!$ 
!!$!! U mom
!!$  disturbance_band_rhs(1:nwlt,n_mom(1)) = disturbance_band_rhs(1:nwlt,n_den)*u_target(:,n_mom(1))
!!$  
!!$!! V mom
!!$  disturbance_band_rhs(1:nwlt,n_mom(2)) = disturbance_band_rhs(1:nwlt,n_den)*u_target(:,n_mom(2))
!!$
!!$!! Energy
!!$  disturbance_band_rhs(1:nwlt,n_eng) = disturbance_band_rhs(1:nwlt,n_den)*u_target(:,dim+2)*F_compress/(gamm(1) - 1.0_pr)
!!$
!!$!! *** goal minus the inst. part *** !!
!!$  disturbance_band_rhs(1:nwlt,n_den) = disturbance_band_rhs(1:nwlt,n_den) - u_loc(:,n_mom(1)) 
!!$
!!$  disturbance_band_rhs(1:nwlt,n_mom(1)) = disturbance_band_rhs(1:nwlt,n_mom(1)) - u_loc(:,n_mom(1))*u_loc(:,n_mom(1))/u_loc(:,n_den)   
!!$
!!$  disturbance_band_rhs(1:nwlt,n_mom(2)) = disturbance_band_rhs(1:nwlt,n_mom(2)) - u_loc(:,n_mom(1))*u_loc(:,n_mom(2))/u_loc(:,n_den)  
!!$
!!$  disturbance_band_rhs(1:nwlt,n_eng) = disturbance_band_rhs(1:nwlt,n_eng) - u_loc(:,n_mom(1))*temp(:)*F_compress/(gamm(1) - 1.0_pr)
!!$
!!$  !! *** Kinetic terms for energy Eq. *** !!
!!$  disturbance_band_rhs(1:nwlt,n_eng) = disturbance_band_rhs(1:nwlt,n_eng) & 
!!$                                        + SUM(u_loc(:,n_mom(1):n_mom(dim))*disturbance_band_rhs(1:nwlt,n_mom(1):n_mom(dim)),DIM=2)/u_loc(:,n_den) &
!!$                                        - SUM(u_loc(:,n_mom(1):n_mom(dim))**2,DIM=2)*disturbance_band_rhs(1:nwlt,n_den)/u_loc(:,n_den)**2/2.0_pr
!!$
!!$  END SUBROUTINE disturbance_band_calc_rhs 
!!$
!!$  SUBROUTINE disturbance_band_calc_Drhs(u_p, u_prev)
!!$  USE variable_mapping
!!$  USE sizes
!!$  USE compressible_mean_vars
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt,n_var), INTENT(IN) :: u_p,u_prev
!!$
!!$  REAL (pr), DIMENSION (nwlt) :: p,p_prev,temp,temp_prev
!!$  REAL (pr), DIMENSION (nwlt,dim) :: vel,vel_prev
!!$  REAL (pr), DIMENSION (nwlt,dim+1) :: rhs_prev
!!$  INTEGER :: idim  	
!!$
!!$  !! Density
!!$  rhs_prev(1:nwlt,n_den) = u_target(:,n_den)*u_target(:,n_mom(1))
!!$  !! U mom
!!$  rhs_prev(1:nwlt,n_mom(1)) = rhs_prev(1:nwlt,n_den)*u_target(:,n_mom(1))  
!!$  !! V mom
!!$  rhs_prev(1:nwlt,n_mom(2)) = rhs_prev(1:nwlt,n_den)*u_target(:,n_mom(2))
!!$
!!$!! *** goal minus the inst. part *** !!
!!$  rhs_prev(1:nwlt,n_den) = rhs_prev(1:nwlt,n_den) - u_prev(:,n_mom(1)) 
!!$
!!$  rhs_prev(1:nwlt,n_mom(1)) = rhs_prev(1:nwlt,n_mom(1)) - u_prev(:,n_mom(1))*u_prev(:,n_mom(1))/u_prev(:,n_den)   
!!$
!!$  rhs_prev(1:nwlt,n_mom(2)) = rhs_prev(1:nwlt,n_mom(2)) - u_prev(:,n_mom(1))*u_prev(:,n_mom(2))/u_prev(:,n_den)  
!!$
!!$
!!$  p_prev(:) = (u_prev(:,n_eng) - 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den))/(1.0_pr/(gamm(1)-1.0_pr)) / F_compress  !pressure
!!$
!!$  p(:) = (u_p(:,n_eng) + 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2*u_p(:,n_den) - SUM(u_prev(:,n_mom(1):n_mom(dim))*u_p(:,n_mom(1):n_mom(dim)),DIM=2)/u_prev(:,n_den)) /  &
!!$         (1.0_pr/(gamm(1)-1.0_pr) ) / F_compress
!!$
!!$  temp_prev(:) = p_prev(:)/u_prev(:,n_den)  !Temperature
!!$    
!!$  temp(:) = (p(:) - p_prev(:)*(u_p(:,n_den)/u_prev(:,n_den)))/u_prev(:,n_den)  !Temperature
!!$
!!$
!!$  DO idim=1,dim      
!!$     vel_prev(:,idim) = u_prev(:,n_mom(idim))/u_prev(:,n_den)
!!$
!!$     vel(:,idim) = 1.0_pr/u_prev(:,n_den)*(u_p(:,n_mom(idim)) - vel_prev(:,idim)*u_p(:,n_den))
!!$  END DO
!!$
!!$  disturbance_band_Drhs(nwlt,:) = 0.0_pr
!!$
!!$  disturbance_band_Drhs(1:nwlt,n_den) = - u_p(:,n_mom(1)) 
!!$
!!$  disturbance_band_Drhs(1:nwlt,n_mom(1)) = vel_prev(:,1)**2*u_p(:,n_den) - 2.0_pr*vel_prev(:,1)*u_p(:,n_mom(1)) 
!!$
!!$  disturbance_band_Drhs(1:nwlt,n_mom(2)) = vel_prev(:,1)*vel_prev(:,2)*u_p(:,n_den) & 
!!$                                         - vel_prev(:,2)*u_p(:,n_mom(1)) - vel_prev(:,1)*u_p(:,n_mom(2))   
!!$
!!$
!!$  !! Temperature terms
!!$  disturbance_band_Drhs(1:nwlt,n_eng) = - F_compress/(gamm(1) - 1.0_pr)*(temp_prev(:)*u_p(:,n_mom(1)) + u_prev(:,n_mom(1))*temp(:))
!!$  !! Kinetic Terms
!!$  disturbance_band_Drhs(1:nwlt,n_eng) =	disturbance_band_Drhs(1:nwlt,n_eng) & 
!!$                                      + vel_prev(:,1)*disturbance_band_Drhs(1:nwlt,n_mom(1)) + vel_prev(:,2)*disturbance_band_Drhs(1:nwlt,n_mom(2)) &
!!$                                      + rhs_prev(1:nwlt,n_mom(1))*vel(:,1) + rhs_prev(1:nwlt,n_mom(2))*vel(:,2) &
!!$                                      - disturbance_band_Drhs(1:nwlt,n_den)/2.0_pr*(vel_prev(:,1)**2 + vel_prev(:,2)**2) &
!!$                                      - rhs_prev(1:nwlt,n_den)*(vel_prev(:,1)*vel(:,1) + vel_prev(:,2)*vel(:,2))
!!$ 
!!$
!!$  END SUBROUTINE disturbance_band_calc_Drhs 
!!$
!!$  SUBROUTINE disturbance_band_calc_Drhs_diag( u_prev)
!!$  USE variable_mapping
!!$  USE sizes
!!$  USE compressible_mean_vars
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt,n_var), INTENT(IN) :: u_prev
!!$  	
!!$ !! *** Set the goal first *** !!
!!$  disturbance_band_Drhs_diag(:,:) = 0.0_pr
!!$!! Density
!!$  disturbance_band_Drhs_diag(1:nwlt,n_den) = 0.0_pr
!!$ 
!!$!! U mom
!!$  disturbance_band_Drhs_diag(1:nwlt,n_mom(1)) = -2.0_pr*u_prev(:,n_mom(1))/u_prev(:,n_den)
!!$  
!!$!! V mom
!!$  disturbance_band_Drhs_diag(1:nwlt,n_mom(2)) = - u_prev(:,n_mom(1))/u_prev(:,n_den)
!!$
!!$!! Energy
!!$  disturbance_band_Drhs_diag(1:nwlt,n_eng) = - u_prev(:,n_mom(1))/u_prev(:,n_den)
!!$
!!$
!!$  END SUBROUTINE disturbance_band_calc_Drhs_diag


! Length integration (physical space) across an additional_line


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
  
  
END MODULE user_case


