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
  
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  REAL (pr) :: Ma_inp = 0.3_pr
  REAL (pr) :: Ue = 104.149_pr
  REAL (pr) :: gamma_inp = 1.4_pr
  REAL (pr) :: Re_inp = 1492.16_pr ! 
  REAL (pr) :: Rel0_inp = 867.133!
  REAL (pr) :: Twall_inp = 1.01527351_pr
  REAL (pr) :: eta_inlet
  REAL (pr) :: perturb_amp = 0.001_pr, perturb_freq = 0.03763875_pr   !450 Hz converted to non dim variables
  REAL (pr), DIMENSION(81) ::temp_image
  REAL (pr), DIMENSION(81,5) :: Fpert
  REAL (pr), DIMENSION(81,5) :: Ipert
  REAL (pr), DIMENSION(101,6) :: Finp
  LOGICAL :: tvInflow,inflow_perturbed,pressure_pulse !time varying inflow
  REAL (pr), DIMENSION(2,2) :: x_phys_limits
  REAL (pr) :: p_drop = 1.000_pr!!0.9996_pr
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

CONTAINS

  SUBROUTINE  user_setup_pde ( VERB ) 
    USE variable_mapping
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, idim, l
    INTEGER :: n_int_comp, n_add_comp
    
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

    REAL (pr), DIMENSION(nlocal) :: eta_temp
    !REAL (pr), DIMENSION(81) :: lociy, p_r, u_r, v_r, T_r,temp_imag
    INTEGER :: jj,iii
    REAL (pr) :: lambda1,lambda2,lambda3,lambda4,tmpMaxval,tmpxphys,edge_shift,maxval_v
    REAL (pr) :: Coef_tot1,Coef_tot2,Coef_tot3,Coef_tot4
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

	IF (IC_restart_mode .EQ. 0 ) THEN !in the case of restart

       !! Initialize everything with zero
       u(:,n_den:n_eng) = 0.0_pr
       !! Similarity solution for boundary layer   
       DO jj=1,nlocal

          !! Fix for the intel freund non-F BC
          tmpxphys = x_phys(jj,1)
          
          IF (tmpxphys .LE. 0.0_pr) THEN
             tmpxphys = 0.0_pr
          END IF

	  edge_shift  = Rel0_inp/1.7208_pr !! x0/delta* or the initial non-dim streamwise location        

          eta_temp(jj) = x_phys(jj,2)*SQRT(Re_inp)/SQRT(edge_shift +tmpxphys)

          !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)  
          IF (eta_temp(jj) .LE. 16.92_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
             DO ii=2,99
                !!! The rest of the points
                IF(ABS(eta_temp(jj) - Finp(ii,1)) .LE. 1e-6) THEN !!! Exactly equal
                   u(jj,n_mom(1)) = Finp(ii,2) 
                   u(jj,n_mom(2)) = Finp(ii,3)
                   u(jj,n_eng)    = Finp(ii,5)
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
                   
                   u(jj,n_mom(1)) = lambda1*Finp(ii-1,2) + lambda2*Finp(ii,2) + lambda3*Finp(ii+1,2) + lambda4*Finp(ii+2,2)
                   u(jj,n_mom(2)) = lambda1*Finp(ii-1,3) + lambda2*Finp(ii,3) + lambda3*Finp(ii+1,3) + lambda4*Finp(ii+2,3)
                   u(jj,n_eng)    = lambda1*Finp(ii-1,5) + lambda2*Finp(ii,5) + lambda3*Finp(ii+1,5) + lambda4*Finp(ii+2,5)
                   
                   EXIT
                END IF
             END DO
             !! Set the initial points
             IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN !!! INITIAL points
                   !!ii = 3 change index for interpolation
                   iii = 3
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
	     u(jj,n_mom(2)) = u(jj,n_mom(2))*100.0_pr/Rel0_inp 
             !u(jj,n_mom(2)) = u(jj,n_mom(2))*SQRT(edge_shift)/SQRT(tmpxphys + edge_shift)
             
             !IF(u(jj,n_eng) < 1E-8 ) PRINT*, 'the index is:', jj
             
             u(jj,n_eng) = 1.0_pr/u(jj,n_eng) !! Desnity

             IF (1.0_pr/u(jj,n_eng) < 1e-6) THEN
                PRINT*, 'jj is:', jj, 'eta is: ' ,eta_temp(jj), 'density is', u(jj,n_eng),'location is', x_phys(jj,2)
                STOP 'there is an error in initial condition!'
             END IF
             
          END DO

!!!!! Make everything conservative
          u(:,n_den)    = u(:,n_eng)
          u(:,n_mom(1)) = u(:,n_mom(1))*u(:,n_den)
          u(:,n_mom(2)) = u(:,n_mom(2))*u(:,n_den)
          u(:,n_eng)    = (1.0_pr - x_phys(:,1)/x_phys_limits(2,1)*(1.0_pr - p_drop))/(gamma_inp-1.0_pr)*F_compress + &
                          0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)

!! This reads in the initial data for PSE case
!!          OPEN (20, FILE='eigenfunc_450hz_xc=0.7.dat')

          END IF

          Fpert(:,:) = 0.0_pr
          Ipert(:,:) = 0.0_pr

          OPEN(20,FILE='inflow_eigen_edited.dat') !! pressure fixed file
          DO i = 1,81
             READ(20,*)  Fpert(i,1),Fpert(i,2),Ipert(i,2),Fpert(i,3),Ipert(i,3),Fpert(i,4),Ipert(i,4),temp_image(i),temp_image(i),Fpert(i,5),Ipert(i,5)
          END DO
          CLOSE(20)
          !! Location Y need modification to comply with the current length scale:
          Fpert(:,1) = Fpert(:,1)/0.00138643_pr*0.000373322_pr
          !! Pressure need the F_compress to be normalized based on the current formulation.
          Fpert(:,2) = Fpert(:,2)/F_compress
          Ipert(:,2) = Ipert(:,2)/F_compress

          !! pressure
          tmpMaxval = MAXVAL(ABS(Fpert(:,2)))
          Fpert(:,2) = Fpert(:,2)/tmpMaxval
          !! u vel
          tmpMaxval = MAXVAL(ABS(Fpert(:,3)))
          Fpert(:,3) = Fpert(:,3)/tmpMaxval
          !! v vel
          tmpMaxval = MAXVAL(ABS(Fpert(:,4)))
          Fpert(:,4) = Fpert(:,4)/tmpMaxval!*0.1_pr
          !! Temperature
          tmpMaxval = MAXVAL(ABS(Fpert(:,5)))
          Fpert(:,5) = Fpert(:,5)/tmpMaxval

          !! pressure
          tmpMaxval = MAXVAL(ABS(Ipert(:,2)))
          Ipert(:,2) = Ipert(:,2)/tmpMaxval
          !! u vel
          tmpMaxval = MAXVAL(ABS(Ipert(:,3)))
          Ipert(:,3) = Ipert(:,3)/tmpMaxval
          !! v vel
          tmpMaxval = MAXVAL(ABS(Ipert(:,4)))
          Ipert(:,4) = Ipert(:,4)/tmpMaxval!*0.1_pr
          !! Temperature
          tmpMaxval = MAXVAL(ABS(Ipert(:,5)))
          Ipert(:,5) = Ipert(:,5)/tmpMaxval
          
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
             freund_damping_active(2,1,n_eng) = .TRUE.
             
             !! ******** XMIN Region: INFLOW ******* !!
             freund_damping_active(1,1,n_den:n_eng) = .TRUE.
             
             !! ******** YMIN Region: WALL ******* !!
             freund_damping_active(1,2,:) = .FALSE.
             
             !! ******** YMAX Region: Free stream ******* !!
             freund_damping_active(2,2,n_den) = .FALSE.
             freund_damping_active(2,2,n_mom(1:dim)) = .FALSE.
             freund_damping_active(2,2,n_eng) = .TRUE.
             !	  freund_damping_active(2,2,:) = .TRUE.
             
          END IF
          
          IF ( use_freund_convect ) THEN 
             freund_convect_active = .TRUE.
             !! ******** XMIN Region: INFLOW ******* !!
             freund_convect_active(1,1,:) = .TRUE.
             !! ******** YMIN Region: WALL ******* !!
             freund_convect_active(1,2,:) = .FALSE.
             !! ******** XMAX Region: OUTFLOW ******* !!
             freund_convect_active(2,1,:) = .TRUE.
             !! ******** YMAX Region: Free stream ******* !!
             freund_convect_active(2,2,:) = .TRUE.
          END IF
          
!introduce boundary conditions so that the code will adapt on IC's if
!necessary
!!$     DO ie = 1, ne_local
!!$        !--Go through all Boundary points that are specified
!!$        i_p_face(0) = 1
!!$        DO i=1,dim
!!$           i_p_face(i) = i_p_face(i-1)*3
!!$        END DO
!!$        DO face_type = 0, 3**dim - 1
!!$           face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$           IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$              CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$              IF(nloc > 0 ) THEN 
!!$                 IF( ABS(face(2)) == 1  ) THEN  !Left and Right - Full
!!$                   IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
!!$                      u(iloc(1:nloc),ie)              =  0.0_pr  !no-slip
!!$                   ELSE IF(ie == n_eng) THEN
!!$                      !u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*cv_in(Nspec)*Tconst/Ma**2 !temperatures
!!$                      u(iloc(1:nloc),ie)              =  u(iloc(1:nloc),n_den)*cv_in(Nspec)*F_compress * 1.0_pr !temperatures
!!$                   END IF
!!$
!!$                 END IF
!!$              END IF
!!$           END IF
!!$        END DO
!!$     END DO

!!$       nwlt_max = nwlt
!!$       CALL parallel_global_sum(INTEGERMAXVAL=nwlt_max)
!!$       IF(par_rank .EQ. 0 ) PRINT *, 'nwlt_max:', nwlt_max

       !!END IF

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
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)


    !IF(sgsmodel_compressible == sgsmodel_compressible_LDKM) THEN 
    !   lowvar = n_var_k
    !   highvar = n_var_k
    !   IF (lagrangian_avg .EQ. 1) highvar = n_var_compressible_Inn
    !END IF
 

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, 0, 10, ne_local, 1, ne_local)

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
                IF( face(1) == -1 .AND. face(2) /= -1) THEN
 		   IF(ie == n_den) THEN  !density
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions - Isothermal, no slip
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
                IF( face(2) == -1 .AND. face(1) /= -1) THEN
 		   IF(ie == n_den) THEN  !density
                      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2) !u(shift+iloc(1:nloc))     !Dirichlet conditions
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu(shift+iloc(1:nloc)) = du(n_eng,iloc(1:nloc),2) !u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/gamma_inp/(gamma_inp - 1.0_pr)   !- 1.0_pr/gamma_inp/(gamma_inp - 1.0_pr)  ! u(denshift+iloc(1:nloc))*cv_in(Nspec) * F_compress * 1.0_pr    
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
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
		       Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2) !u(shift+iloc(1:nloc))       !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) !Dirichlet conditions - Isothermal, no slip
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
!!$		!! Inflow + Wall nodes
                IF( face(2) == -1 .AND. face(1) == -1) THEN 
 		   IF(ie == n_den) THEN  !density
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
 		   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) 
                   ELSE IF(ie == n_eng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamma_inp - 1.0_pr)*F_compress*Twall_inp !Dirichlet conditions - Isothermal, no slip
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   END IF
		END IF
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
                IF(face(1) == -1 .AND. face(2) /= -1 ) THEN 
                   IF(ie == n_den) THEN  !density
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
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
 		IF(face(2) == -1 .AND. face(1) /= -1) THEN 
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
                     Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)! 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! Inflow + Wall nodes
 		IF(face(2) == -1 .AND. face(1) == -1) THEN 
                   IF(ie == n_den) THEN  !density
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
 		   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
			Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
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
    !REAL (pr), DIMENSION(nlocal,dim) :: x_phys 

    !x_phys(:,:) = user_mapping(x, nlocal, t)

    f_u(:)   = map_initial_inflow(2) !! U velocity
    f_v(:)   = map_initial_inflow(3) !! V velocity
    S_eng(:) = map_initial_inflow(5) !! Density
    ppert(:) = 0.0_pr

    !f_u(:) = f_u(:)*S_eng(:)
    !f_v(:) = f_v(:)*S_eng(:)

    !! FIND the perturbation for the inflow and add to the mean flow
    IF (inflow_perturbed) THEN
       
       ppert(:) = map_perturb_inflow(2) !! Pressure
       S_eng(:) = S_eng(:) +  (ppert(:) - map_perturb_inflow(5)*S_eng(:))*S_eng(:)  !! Density mean + perturbation 

       !S_eng(:) = ( (1.0_pr + ppert(:) )/( map_perturb_inflow(5) + 1.0_pr/S_eng(:) )  !! Density mean + perturbation 

       f_u(:) = (f_u(:) + map_perturb_inflow(3))*S_eng(:) !! U velocity mean + perturbation 
       f_v(:) = (f_v(:) + map_perturb_inflow(4))*S_eng(:) !! V velocity mean + perturbation
    ELSE
       ppert(:) = 0.0_pr
       f_u(:) = f_u(:)*S_eng(:) !! U velocity mean + perturbation 
       f_v(:) = f_v(:)*S_eng(:) !! V velocity mean + perturbation
    END IF
    
    !!!!! Make everything conservative
!!$    u(:,n_den)    = u(:,n_eng)
!!$    u(:,n_mom(1)) = u(:,n_mom(1))*u(:,n_den)
!!$    u(:,n_mom(2)) = u(:,n_mom(2))*u(:,n_den)
!!$    u(:,n_eng)    = 1.0_pr/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)
    
    
!!################ Inflow time 
     !Inflow_time = 1.0_pr
     !IF (tvInflow .AND. t .LE. 20.0_pr) THEN !! time varying inflow conditions
     !   Inflow_time = 0.5_pr + 0.5_pr*TANH(3.0_pr*(t/20.0_pr - 0.5_pr))/TANH(0.5_pr*3.0_pr)
     !END IF
!!################################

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
                IF( face(1) == -1 .AND. face(2) /= -1) THEN
		   IF(ie == n_den) THEN  !density
!!$        !rhs(shift + iloc(1:nloc)) = 0.0_pr!map_perturbations(iloc,nloc,1)*perturb_amp*COS(perturb_freq*t)
!!$        !rhs(shift + iloc(1:nloc)) = rhs(shift + iloc(1:nloc)) + 1.0_pr/(gamma_inp - 1.0_pr)/S_eng(iloc(1:nloc))!/gamma_inp
!!$        !rhs(shift + iloc(1:nloc)) = rhs(shift + iloc(1:nloc))*Inflow_time + 1.0_pr*(1.0_pr - Inflow_time)
                     rhs(shift + iloc(1:nloc)) = S_eng(iloc(1:nloc))
        
                  ELSE IF(ie == n_mom(1)) THEN
!!$                      rhs(shift+iloc(1:nloc)) = 0.0_pr!map_perturbations(iloc,nloc,2)*perturb_amp*COS(perturb_freq*t)
!!$                      rhs(shift+iloc(1:nloc)) = rhs(shift + iloc(1:nloc)) +  1.0_pr/(gamma_inp - 1.0_pr)/S_eng(iloc(1:nloc))*f_u(iloc(1:nloc))
!!$                      rhs(shift + iloc(1:nloc)) = rhs(shift + iloc(1:nloc))*Inflow_time
                     rhs(shift + iloc(1:nloc)) = f_u(iloc(1:nloc))
                  ELSE IF(ie == n_mom(2)) THEN
!!$                      rhs(shift+iloc(1:nloc)) = 0.0_pr!map_perturbations(iloc,nloc,3)*perturb_amp*COS(perturb_freq*t)
!!$                      rhs(shift+iloc(1:nloc)) = rhs(shift + iloc(1:nloc)) +  1.0_pr/(gamma_inp - 1.0_pr)/S_eng(iloc(1:nloc))*f_v(iloc(1:nloc)) 
!!$                      rhs(shift + iloc(1:nloc)) = rhs(shift + iloc(1:nloc))*Inflow_time
                     rhs(shift + iloc(1:nloc)) = f_v(iloc(1:nloc))
                  ELSE IF(ie == n_eng) THEN
!!$                     rhs(shift+iloc(1:nloc)) = 0.0_pr!map_perturbations(iloc,nloc,4)*perturb_amp*COS(perturb_freq*t)
!!$                     rhs(shift+iloc(1:nloc)) = rhs(shift + iloc(1:nloc)) + & 
!!$                          1.0_pr/(gamma_inp - 1.0_pr)/S_eng(iloc(1:nloc))*f_u(iloc(1:nloc))*f_u(iloc(1:nloc))/2.0_pr + &
!!$                          1.0_pr/(gamma_inp - 1.0_pr)/S_eng(iloc(1:nloc))*f_v(iloc(1:nloc))*f_v(iloc(1:nloc))/2.0_pr + &
!!$                          1.0_pr/(gamma_inp - 1.0_pr)*F_compress

                     rhs(shift+iloc(1:nloc)) = (1.0_pr + ppert(iloc(1:nloc)))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2)/S_eng(iloc(1:nloc))
        !rhs(shift+iloc(1:nloc)) = rhs(shift + iloc(1:nloc))*Inflow_time + 1.0_pr/(gamma_inp - 1.0_pr)/gamma_inp*(1.0_pr - Inflow_time)
        
        !PRINT*, 'I am at the left Xmin boundary: ', MAXVAL(rhs(shift+iloc(1:nloc)))
	!IF (t > 2) PRINT*, ppert(iloc(1:nloc)



     END IF
  END IF
  !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                IF(face(1) == 1 ) THEN
                   IF(ie == n_den) THEN  !density
                      !rhs(shift + iloc(1:nloc)) = 0.0_pr
                   ELSE IF(ie == n_mom(1)) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM WALL or Y_MIN
                IF( face(2) == -1 .AND. face(1) /= -1) THEN
                   IF(ie == n_den) THEN  !density
                      !rhs(shift + iloc(1:nloc)) = 0.0_pr!1.0_pr/Twall_inp/(gamma_inp - 1.0_pr)  !0.0_pr
                   !ELSE IF(ie == n_mom(1)) THEN
                   !   rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr! (1.0_pr + Pra*(gamma_inp-1.0_pr)/2.0_pr*Ma_inp**2)/(gamma_inp - 1.0_pr)/(gamma_inp - 1.0_pr)  !1.0_pr/gamma_inp/(gamma_inp - 1.0_pr)!0.0_pr !define temp in algebraic BC
		      !PRINT*, 'The wall temperature is:', (1.0_pr + Pra*(gamma_inp-1.0_pr)/2.0_pr*Ma_inp**2)/(gamma_inp - 1.0_pr)/(gamma_inp - 1.0_pr)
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
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      !rhs(shift+iloc(1:nloc)) = 1.0_pr/gamma_inp/(gamma_inp - 1.0_pr) + MA_inp**2/2.0_pr
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! Inflow + Wall nodes
                IF(face(2) == -1 .AND. face(1) == -1) THEN
                   IF(ie == n_den) THEN  !density
                       rhs(shift + iloc(1:nloc)) = S_eng(iloc(1:nloc))!1.0_pr/Twall_inp!S_eng(iloc(1:nloc))
 		   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr!1.0_pr/(gamma_inp - 1.0_pr)*F_compress			
                   END IF
                END IF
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

!!$    CALL get_all_local_h (h_arr)
!!$    PRINT*, MINVAL(h_arr(:,:))
    
    ! channel boundary layer stretching 
    IF ( dim .GE. 2 .AND. transform_dir(2) .EQ. 1 ) THEN 
       !user_mapping(:,:) = channel_tanh( xlocal, nlocal, mesh_cluster_param, 2 )
       user_mapping(:,:) = BL_tanh( xlocal, nlocal, mesh_cluster_param, 2 , 1 ) !! (2,1) means second direction and minimum boundary
    END IF

!!$    tempval = MINVAL(user_mapping(:,2), 1,MASK=user_mapping(:,2) > 1e-6)
!!$    CALL parallel_global_sum(REALMINVAL=tempval)
!!$    PRINT*, 'min is ',tempval
!!$
!!$    
!!$    tempval = MAXVAL(user_mapping(:,2))
!!$    tempval = MAXVAL(user_mapping(:,2), 1,MASK=user_mapping(:,2) < tempval)
!!$    CALL parallel_global_sum(REALMAXVAL=tempval)
!!$    PRINT*, 'max is ' ,60 - tempval
!!$    STOP 
    
    IF( transform_dir(1) .NE. 0 &
        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
       CALL error( 'Incorrect transform directions for channel flow.  Check transform_dir()' )
    END IF

  END FUNCTION user_mapping

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs

    !REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    INTEGER, PARAMETER :: meth=1

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 
    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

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
    !REAL (pr), DIMENSION (2*ne,ng,dim) :: du
    !REAL (pr), DIMENSION (ne,ng,dim)   :: d2u

    CALL compressible_Drhs ( user_Drhs, u_p, u_prev, meth ) 
    IF ( use_freund_damping ) CALL freund_damping_drhs( user_Drhs, u_p, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs( user_Drhs, u_p, u_prev, j_lev ) 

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
    !REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy
    !REAL (pr), DIMENSION (ng,dim)    :: du_diag, d2u_diag 
    INTEGER :: ie, shift
    !REAL (pr), DIMENSION(ng) :: hyper_mask

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO

    CALL compressible_Drhs_diag(user_Drhs_diag,u_prev,meth )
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

  

  IF(additional_lines_active) THEN
  integrand_tke(:,1) = u(:,n_TKE_avg)
  integrand_tke(:,2) = u(:,n_TKE_derv(2)) 
     IF( dim .EQ. 2 ) CALL integrate_additional_line( sum_tke, integrand_tke, 1,  nwlt, 2 ) !! integrate_additional_line( result_out, integrand, 1,  nwlt, ne_local ) 

     IF (par_rank .EQ. 0) THEN
        OPEN(UNIT=431, FILE = TRIM(res_path)//TRIM(file_gen)//'_tke.stat', STATUS = 'UNKNOWN', form="FORMATTED", POSITION="APPEND")
        WRITE( UNIT=431, ADVANCE='NO',FMT='((E20.12),A)') t, ','
        DO idim = 1,dim-1
           WRITE( UNIT=431, ADVANCE='NO', FMT='((E20.12),A)') sum_tke(idim), ','
        END DO
        WRITE( UNIT=431, ADVANCE='YES', FMT='(E20.12)') sum_tke(dim)
     END IF

	PRINT*, '*********************************'
	PRINT*, 'I am inside!' 
	PRINT*, '*********************************' 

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

    tvInflow = .FALSE.
    call input_logical ('tvInflow',tvInflow,'default', 'tvInflow: T to use time varying inflow profiles' )

    pressure_pulse = .FALSE.
    call input_logical ('pressure_pulse',pressure_pulse,'default', 'pressure_pulse: T to make a pressure pulse' )

    inflow_perturbed = .FALSE.
    call input_logical ('inflow_perturbed',inflow_perturbed,'default', 'inflow_perturbed: to perturb the inflow or not' )
    
    !call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

    !Correct thermo averages
    correct_thermo = -1
    call input_integer ('correct_thermo',correct_thermo,'default',' Correct thermodynamic average profiles: 0-none, 1-Ma=1.5, 2-Ma=3' ) 
    IF (correct_thermo .GT. 2) CALL error( 'Unknown selection to correct channer thermodynamics')

    call input_logical ('use_OS_IC',use_OS_IC,'stop', 'use_OS_IC: Use the Orr-Sommerfield solution from file for the IC')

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
    REAL (pr), DIMENSION(nwlt) :: mu_loc, kappa_loc, Temperature
!    REAL (pr), DIMENSION(nwlt) :: Pressure 
    REAL (pr)                  :: a0_in, cv_loc
    REAL (pr)                  :: tmp1, tmp2, tmp3
    REAL (pr)                  :: rho_m_before, rho_m_after,Inflow_time

    LOGICAL, SAVE :: first_skip = .TRUE.   !  Skip the first iteration
    LOGICAL, SAVE :: filter_field_flag = .TRUE.
    LOGICAL :: inflow_perturbed_freund = .FALSE.
    
    !! for inflow BL
    REAL (pr), DIMENSION (nwlt) :: f_v,f_u,S_eng,ppert
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 


    x_phys(:,:) = user_mapping(x,nwlt,t)

    CALL compressible_pre_process()

    IF ( pressure_pulse) THEN 
     tmp1 = 0.1_pr
     f_v = 5.0e-2_pr * EXP( - ((x_phys(:,1) - 12.0_pr)**2 + (x_phys(:,2) - 2.0_pr)**2) / ( 2.0_pr * tmp1 * tmp1 ) )
     f_v = f_v*((TANH((t-2.0_pr)*100.0_pr) + 1.0_pr)/2.0_pr - (TANH((t-2.0_pr+0.01_pr)*100.0_pr) + 1.0_pr)/2.0_pr)

     f_u = u(:,n_eng) - 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) 
     f_u = f_u/F_compress*(gamma_inp - 1.0_pr) !! pressure
     f_u = f_u - f_v

     u(:,n_eng) = 0.5_pr*SUM(u(:,n_mom(1:dim))**2.0_pr, DIM=2)/u(:,n_den) + F_compress *f_u/(gamma_inp - 1.0_pr)	
    END IF

    f_v(:) = 0.0_pr
    f_u(:) = 0.0_pr

!!$    IF ( filter_field .AND. filter_field_flag ) THEN
!!$       IF( par_rank .EQ. 0 ) PRINT *, 'FILTERING FIELD FOR STABILIZATION'
!!$       rho_m_before        = SUM(u(:,n_den)*dA)
!!$       u_tmp(1:nwlt,1:n_integrated) = u(1:nwlt,1:n_integrated)
!!$       CALL local_lowpass_filt( u_tmp(:,1:n_integrated), j_lev, nwlt, n_integrated, 1, n_integrated,&
!!$            3, 1, .FALSE.)
!!$       u(1:nwlt,1:n_integrated) = 0.75_pr*u(1:nwlt,1:n_integrated) + 0.25_pr*u_tmp(1:nwlt,1:n_integrated) ! To avoid zero coefficients
!!$       ! maintain total mass
!!$       rho_m_after        = SUM(u(:,n_den)*dA)
!!$       CALL parallel_global_sum(REAL    = rho_m_before   )   
!!$       CALL parallel_global_sum(REAL    = rho_m_after    )   
!!$       u(:,n_den) = u(:,n_den) * rho_m_before / rho_m_after
!!$       
!!$       !filter_field_flag = .FALSE.
!!$       !PRINT*, 'Im here***************************************************'
!!$       !STOP 'hey I am here!'
!!$    END IF

    !f_u(:)   = map_initial_inflow(2)
    !f_v(:)   = map_initial_inflow(3)
    !S_eng(:) = map_initial_inflow(5)

    !PRINT*, f_v
    !f_u(:) = f_u(:)*S_eng(:)
    !f_v(:) = f_v(:)*S_eng(:)

    !! FIND the perturbation for the inflow and add to the mean flow
    !IF (inflow_perturbed .AND. inflow_perturbed_freund) THEN
       
    !   ppert(:) = map_perturb_inflow(2) !! Pressure
    !   S_eng(:) = ((1.0_pr + ppert(:)) - map_perturb_inflow(5)*S_eng(:))*S_eng(:)  !! Density mean + perturbation 
    
    !   f_u(:) = (f_u(:) + map_perturb_inflow(3))*S_eng(:) !! U velocity mean + perturbation 
    !   f_v(:) = (f_v(:) + map_perturb_inflow(4))*S_eng(:) !! V velocity mean + perturbation
    !ELSE
    !   ppert(:) = 0.0_pr
    !   f_u(:) = f_u(:)*S_eng(:)
    !   f_v(:) = f_v(:)*S_eng(:)
    !END IF

    !f_u(:) = f_u(:)*S_eng(:)
    !f_v(:) = f_v(:)*S_eng(:)
    
! Velocity profiles consistent with the inflow BC. 

!!################ Inflow time 
     !Inflow_time = 1.0_pr
     !IF (tvInflow .AND. t .LE. 20.0_pr) THEN !! time varying inflow conditions
     !   Inflow_time = 0.5_pr + 0.5_pr*TANH(3.0_pr*(t/20.0_pr - 0.5_pr))/TANH(0.5_pr*3.0_pr)
     !END IF
!!################################

      !! FREUND user_preprcocesing for Varying internal/external flows
      IF( ALLOCATED(freund_damping_target_varying) ) DEALLOCATE( freund_damping_target_varying )
      ALLOCATE( freund_damping_target_varying(nwlt,2,dim,n_integrated) )
      freund_damping_target_varying = 0.0_pr 

      !! ************ XMAX Region: Outflow stream ********* !!
      !outflow target fields: no density or momentum
      freund_damping_target_varying(1:nwlt,2,1,n_eng)    = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                         + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress

       !! ************ XMIN Region: Inflow stream ********* !!                                                 
      ! Inflow hard BC target fields9
            !inflow target fields
      !freund_damping_target_varying(1:nwlt,1,1,n_den)    = map_perturbations(iloc,nloc,1)*perturb_amp*COS(perturb_freq*t) & 
      !                                                   + 1.0_pr/(gamma_inp - 1.0_pr)/S_eng(1:nwlt)/gamma_inp

      !freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = 1.0_pr/(gamma_inp - 1.0_pr)/S_eng(1:nwlt)/gamma_inp*f_u(1:nwlt) & 
      ! 							 + map_perturbations(iloc,nloc,2)*perturb_amp*COS(perturb_freq*t)

      !freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = 1.0_pr/(gamma_inp - 1.0_pr)/S_eng(1:nwlt)/gamma_inp*f_v(1:nwlt) & 
      !						         + map_perturbations(iloc,nloc,3)*perturb_amp*COS(perturb_freq*t)

      !freund_damping_target_varying(1:nwlt,1,1,n_eng)    = 0.5_pr*SUM(freund_damping_target_varying(1:nwlt,1,1,n_mom(1:dim))**2.0_pr, DIM=2)/freund_damping_target_varying(1:nwlt,1,1,n_den) &
      !                                                   + 1.0_pr/gamma_inp/(gamma_inp-1.0_pr)

      !! Pay attention to the inflow time variable

      CALL map_freund_inflow(freund_damping_target_varying(1:nwlt,1,1,n_den:n_mom(2)), nwlt, 3)

      !freund_damping_target_varying(1:nwlt,1,1,n_den) = S_eng(:)
      
      !freund_damping_target_varying(1:nwlt,1,1,n_den) = Inflow_time*freund_damping_target_varying(1:nwlt,1,1,n_den) + (1.0_pr - Inflow_time)*1.0_pr
                                                         
      !freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = f_u(:)
      
      !freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = Inflow_time*freund_damping_target_varying(1:nwlt,1,1,n_mom(1))
      							 
      !freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = f_v(:)
      
      !freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = Inflow_time*freund_damping_target_varying(1:nwlt,1,1,n_mom(2))
       						         
      freund_damping_target_varying(1:nwlt,1,1,n_eng)    = 0.5_pr*SUM(freund_damping_target_varying(1:nwlt,1,1,n_mom(1:dim))**2.0_pr, DIM=2)/freund_damping_target_varying(1:nwlt,1,1,n_den) &
                                                         + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress
      
      !freund_damping_target_varying(1:nwlt,1,1,n_eng) = Inflow_time*freund_damping_target_varying(1:nwlt,1,1,n_eng) + (1.0_pr - Inflow_time)*1.0_pr/gamma_inp/(gamma_inp - 1.0_pr)

      !! ******** YMAX Region: FREE Stream ******* !!
      !! (2,2) regions: YMAX 

!!$      f_v(1:nwlt) = Ma_inp*(cfit2(1)*eta_BL(1:nwlt) + cfit2(2)*eta_BL(1:nwlt)**2 + cfit2(3)*eta_BL(1:nwlt)**3 + cfit2(4)*eta_BL(1:nwlt)**4) / & 
!!$			   (cfit2(5)                + cfit2(6)*eta_BL(1:nwlt)    + cfit2(7)*eta_BL(1:nwlt)**2 + cfit2(8)*eta_BL(1:nwlt)**3 + eta_BL(1:nwlt)**4)
!!$
!!$      f_v(1:nwlt) = f_v(1:nwlt)/SQRT(2.0_pr)/SQRT(Rel0_inp**2 + x_phys(1:nwlt,1)*Rel0_inp)
         
      !freund_damping_target_varying(1:nwlt,2,2,n_den)    = 1.0_pr 
      !freund_damping_target_varying(1:nwlt,2,2,n_mom(1:dim)) = 0.0_pr 
      !freund_damping_target_varying(1:nwlt,2,2,n_mom(1)) = Ma_inp*1.0_pr 
      !freund_damping_target_varying(1:nwlt,2,2,n_mom(2)) = f_v(1:nwlt)*1.0_pr  

      !ppert(1:nwlt) = 0.0_pr
      !ppert(1:nwlt) = (TANH(100.0_pr*x_phys(1:nwlt,1)) + 1.0_pr)/2.0_pr *x_phys(1:nwlt,1)/(x_phys_limits(2,1) + 1E-6)
      
      !ppert(1:nwlt) = ppert(1:nwlt)*(-TANH(100.0_pr*(x_phys(1:nwlt,1) + 50.0_pr - x_phys_limits(2,1))) + 1.0_pr)/2.0_pr

      !ppert(1:nwlt) = (1.0_pr - p_drop)*ppert(1:nwlt) + (1.0_pr - p_drop)*(TANH(100.0_pr*(x_phys(1:nwlt,1) + 50.0_pr - x_phys_limits(2,1))) + 1.0_pr)/2.0_pr

      freund_damping_target_varying(1:nwlt,2,2,n_eng)    = 0.5_pr*SUM(u(1:nwlt,n_mom(1:dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                         + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress

!0.5_pr*SUM(freund_damping_target_varying(1:nwlt,2,2,n_mom(1:dim))**2.0_pr, DIM=2)/freund_damping_target_varying(1:nwlt,2,2,n_den) &
!      							 + 1.0_pr/gamma_inp/(gamma_inp - 1.0_pr)
      
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    USE variable_mapping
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
    edge_shift = Rel0_inp/1.7208_pr
    map_initial_inflow(:) = 0.0_pr	
    
    DO jj=1,nwlt

      !IF (x_phys(jj,1) < 1.0_pr) THEN !! only do for negative x

       !eta_temp(jj) = x_phys(jj,2)/(x_phys(jj,1) + edge_shift)*SQRT(Re_inp)*SQRT(edge_shift +x_phys(jj,1))
       
       eta_temp(jj) = x_phys(jj,2)/edge_shift*SQRT(Re_inp)*SQRT(edge_shift)
       !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)
       
       IF (eta_temp(jj) .LE. 16.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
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
          map_initial_inflow(jj) =  map_initial_inflow(jj)*100.0_pr/Rel0_inp 
       ELSE
          map_initial_inflow(jj) = 1.0_pr/map_initial_inflow(jj)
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
    
    REAL (pr), DIMENSION (nwlt) :: map_initial_inflow,eta_temp
    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4
    REAL (pr) :: lambda1, lambda2, lambda3, lambda4,edge_shift,maxval_v
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 

    x_phys(:,:) = user_mapping(x, nwlt, t)
        
    !IF (type_u /=2 .AND. type_u /=3 .AND. type_u /=5) THEN
    !   PRINT*, 'There is a problem in type_u for inflow BC'
    !   STOP(-1)
    !END IF

    maxval_v = MAXVAL(Finp(:,3))	
    edge_shift = Rel0_inp/1.7208_pr
    map_initial_inflow(:) = 0.0_pr	
    
    DO jj=1,nwlt

       !! Find the similarity length (at x=0)       
       eta_temp(jj) = x_phys(jj,2)/edge_shift*SQRT(Re_inp)*SQRT(edge_shift)
       
       IF (eta_temp(jj) .LE. 16.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
          DO ii=2,99
             IF(ABS(eta_temp(jj) -  Finp(ii,1)) .LE. 1e-6) THEN !!! Exactly equal
                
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

       type_u = 5
       u_freund(jj,1) = 1.0_pr/u_freund(jj,1)

       type_u = 2
       u_freund(jj,type_u) = MIN(u_freund(jj,type_u),1.0_pr)
       u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u) 

       type_u = 3
       u_freund(jj,type_u) = u_freund(jj,type_u)*100.0_pr/Rel0_inp
       u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u) 
       

    END DO

  END SUBROUTINE map_freund_inflow

!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  
  FUNCTION  map_perturb_inflow(type_p)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: type_p !! type_u is either 2,3 or 5
    INTEGER :: ii,jj,iii
    
    REAL (pr), DIMENSION (nwlt) :: map_perturb_inflow,eta_temp,perturb_I,perturb_R
    REAL (pr) :: Coef_tot1, Coef_tot2, Coef_tot3, Coef_tot4
    REAL (pr) :: lambda1, lambda2, lambda3, lambda4
    REAL (pr), DIMENSION(nwlt,dim) :: x_phys 

    x_phys(:,:) = user_mapping(x, nwlt, t)
        
    IF (type_p /=2 .AND. type_p /=3 .AND. type_p /=4 .AND. type_p /= 5) THEN
       PRINT*, 'There is a problem in type_u for inflow'
       STOP  'error' 
    END IF
    
    perturb_R(:) = 0.0_pr
    perturb_I(:) = 0.0_pr
    
    DO jj=1,nwlt
       
       eta_temp(jj) = x_phys(jj,2) !/(0.698_pr/0.00138643_pr)*SQRT(Re_inp)*SQRT(0.698_pr/0.00138643_pr)
       !PRINT*, 'jj', jj, 'eta is: ',eta_temp(jj)
       
       IF (eta_temp(jj) .LE. 22.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
          DO ii=2,79
!!! The rest of the points
             IF(eta_temp(jj) .EQ. Fpert(ii,1)) THEN !!! Exactly equal
                
                perturb_R(jj) = Fpert(ii,type_p) 
                perturb_I(jj) = Ipert(ii,type_p)
                EXIT
                
             ELSEIF (eta_temp(jj) > Fpert(ii,1) .AND. eta_temp(jj) < Fpert(ii+1,1)) THEN !!! other points
                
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
          IF (eta_temp(jj) > Fpert(79,1) .AND. eta_temp(jj) < Fpert(81,1)) THEN !!! FINAL points
             !!ii = 100 change index for interpolation
             iii = 79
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

             !!map_perturb_inflow(jj) = 0.0_pr!1.0_pr*1E-6
             perturb_R(jj) = lambda1*Fpert(iii-1,type_p) + lambda2*Fpert(iii,type_p) + lambda3*Fpert(iii+1,type_p) + lambda4*Fpert(iii+2,type_p)
             perturb_I(jj) = lambda1*Ipert(iii-1,type_p) + lambda2*Ipert(iii,type_p) + lambda3*Ipert(iii+1,type_p) + lambda4*Ipert(iii+2,type_p)

             !map_perturb_inflow(jj) = 1.0_pr*1E-6

          END IF

          IF(ABS(eta_temp(jj) - Fpert(1,1)) .LE. 1e-6) THEN !!! y=0 points
                   perturb_R(jj) = Fpert(1,type_p)
	           perturb_I(jj) = Ipert(1,type_p)
          END IF

       ELSE !! Free stream points

          perturb_R(jj) = Fpert(81,type_p)
          perturb_I(jj) = Ipert(81,type_p)

          !IF (type_p .EQ. 2) THEN
          !   perturb_R(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !   perturb_I(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !ELSE IF (type_p .EQ. 3) THEN
          !   perturb_R(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !   perturb_I(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !ELSE IF (type_p .EQ. 4) THEN
          !   perturb_R(jj) = 1.0_pr*1E-6!1.0_pr*1E-8 
          !   perturb_I(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !ELSE
          !   perturb_R(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !   perturb_I(jj) = 1.0_pr*1E-6!1.0_pr*1E-8
          !END IF
          
       END IF
          
    END DO

    !IF (t > 10.0_pr) THEN
       !map_perturb_inflow(:) =  map_perturb_inflow(:)*perturb_amp*COS(perturb_freq*(t - 10.0_pr))
    !ELSE
       !map_perturb_inflow(:) = 0.0_pr
    !END IF
	map_perturb_inflow(:) =                         perturb_R(:)*perturb_amp*COS(perturb_freq*(t))
        map_perturb_inflow(:) = map_perturb_inflow(:) - perturb_I(:)*perturb_amp*SIN(perturb_freq*(t))
        map_perturb_inflow(:) = map_perturb_inflow(:)*(TANH((t - 2.0_pr)) + 1.0_pr)/2.0_pr
    !PRINT*, map_perturb_inflow
    
!!!!! Make everything conservative
!!$    u(:,n_den)    = u(:,n_eng)
!!$    u(:,n_mom(1)) = u(:,n_mom(1))*u(:,n_den)
!!$    u(:,n_mom(2)) = u(:,n_mom(2))*u(:,n_den)
!!$    u(:,n_eng)    = 1.0_pr/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(u(:,n_mom(1))**2 + u(:,n_mom(2))**2)/u(:,n_den)
    
  END FUNCTION map_perturb_inflow
! Length integration (physical space) across an additional_line

  SUBROUTINE integrate_additional_line( result_out, integrand, i_line,  nlocal, ne_local ) 
    USE parallel
    USE curvilinear
    IMPLICIT NONE
    INTEGER,                               INTENT(IN)  :: nlocal, ne_local  ! Number of points and number of fields to integrate
    INTEGER,                               INTENT(IN)  :: i_line 
    REAL (pr), DIMENSION(nlocal,ne_local), INTENT(IN)  :: integrand         ! Field to be integrated
    REAL (pr), DIMENSION(ne_local),        INTENT(OUT) :: result_out        ! Vector of results, reduced across all ranks

    REAL (pr), DIMENSION(1:dim,1:nlocal,1:dim) :: du, du_dummy 

    INTEGER :: ie, i, j, idim, step, ixyz(1:dim), ixyz_line(1:dim)
    INTEGER :: j_line_loc, proc
    INTEGER :: inwlt(1)
    REAL (pr), DIMENSION(1:nlocal,1:dim)       :: x_phys 

    REAL (pr) :: da_line, h_phys

    result_out = 0.0_pr

    ! Only valid in 3 dimensions
    IF( dim .GE. 2 .AND. additional_lines_active .AND. i_line .LE. n_additional_lines ) THEN

      !x_phys(:,:) = user_mapping(nlocal, t )
      x_phys(:,:) = user_mapping(x, nlocal, t)
      CALL c_diff_fast (x_phys(1:nlocal, 1:dim), du(1:dim,1:nlocal,1:dim), du_dummy, j_lev, nlocal, HIGH_ORDER, 10, dim, 1, dim, FORCE_RECTILINEAR = .TRUE.)
      DO idim = 1, dim
        IF( transform_dir(idim) .NE. 1 ) THEN  ! account for non-transformed directions
          du(1:dim,:,idim) = 0.0_pr
          du(idim,:,1:dim) = 0.0_pr
          du(idim,:,idim)  = 1.0_pr
        END IF
      END DO

      j_line_loc = MIN(j_additional_lines,j_lev)
      step = MAX(1,2**(j_lev-j_line_loc))

      !---------- go through all points on the line for  j <= j_line ------------------
      DO idim = 1, dim
        ixyz_line(idim) = (MINLOC( ABS(xx(0:nxyz(idim)-prd(idim):step,idim) - xyz_lines(idim,i_line)), DIM = 1  ) - 1 )*step
      END DO

      ! Determine in-line direction

      ixyz(1:dim) = ixyz_line(1:dim)
      DO i=0,nxyz(dir_lines(i_line))-prd(dir_lines(i_line)),STEP
        ixyz(dir_lines(i_line)) = i

        CALL DB_get_proc_by_coordinates (ixyz, j_lev, proc)
        IF (proc.EQ.par_rank) THEN
          CALL get_indices_by_coordinate(1,ixyz(1:dim),j_lev,inwlt(1), 0)

          ! Calculate discrete area
          da_line = h(j_line_loc,dir_lines(i_line))
          IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN
            h_phys = 0.0_pr
            DO idim = 1,dim 
              !h_phys = h_phys + curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))* curvilinear_jacobian(dir_lines(i_line),idim,inwlt(1))
              h_phys = h_phys + du(idim,inwlt(1),dir_lines(i_line)) * du(idim,inwlt(1),dir_lines(i_line)) 
            END DO
            da_line = SQRT(1.0_pr/h_phys) * h(j_line_loc,dir_lines(i_line)) 
!print *, 'ERIC: area',h(j_line_loc,dir_lines(i_line)), da_line 
          END IF

          DO ie = 1, ne_local
            result_out(ie) = result_out(ie) + integrand(inwlt(1),ie)* da_line
          END DO

        END IF
      END DO

      CALL parallel_vector_sum( REAL=result_out, LENGTH=ne_local)

    END IF 

  END SUBROUTINE integrate_additional_line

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


