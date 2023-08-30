!!!*********************************************************
!!! Module for modelling stationary Blasius 2d profile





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
    !USE disturbance_func

    !
    ! case specific variables
    !
    REAL (pr) :: Twall_inp = 1.015_pr
    REAL (pr) :: t0_perturb = 0.0_pr
    REAL (pr) :: mesh_cluster_param, eps_filt, Lczn, grav_coeff
    REAL (pr) :: tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
    REAL (pr), PROTECTED :: Re, Pra, Sc, Fr, Ma
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: Lxyz
    REAL (pr) :: Re_tau, Re_bulk, Re_tau_target
    INTEGER :: n_var_pressure, n_var_temp, nmsk, n_util

    REAL (pr), DIMENSION(:), ALLOCATABLE :: local_scl, p_corrected
    REAL (pr), DIMENSION(:,:), ALLOCATABLE :: inflow_aux

    INTEGER, PROTECTED :: n_BL_den = 0
    INTEGER, ALLOCATABLE, PROTECTED :: n_BL_vel(:)
    REAL (pr), DIMENSION(2,2) :: x_phys_limits
    REAL (pr), DIMENSION(7000, 4) :: Finp   
    REAL (pr), DIMENSION(20) :: Re_tau_hist, Re_bulk_hist, grav_coeff_hist

    LOGICAL :: tvInflow = .FALSE., IC_with_TS=.FALSE., use_mean_freund=.FALSE., filter_field
    LOGICAL :: use_disturbance_band = .FALSE., enforce_BL_inflow=.FALSE., inflow_mean = .TRUE.
    LOGICAL :: blasius_mean = .FALSE., pressure_correction=.FALSE., IC_with_Avg=.FALSE.
    LOGICAL :: outflow_pressure_mean = .FALSE., adapt_BL_solution=.FALSE., dynamic_gravity
    LOGICAL :: modified_inflow_TS = .FALSE., wlt_filtering=.FALSE., use_OS_IC, saveUtil

    REAL (pr) :: Ma_inp = 0.299979_pr
    REAL (pr) :: Ue = 104.149_pr
    REAL (pr) :: gamma_inp = 1.4_pr
    REAL (pr) :: Rel0_inp = 2304.87_pr !1004.67_pr
    REAL (pr) :: p_drop = 1.0_pr, den_BL_scale = 1.0_pr,U_BL_scale = 1.0_pr,V_BL_scale = 1.0_pr

    INTEGER :: hyper_it = 0, j_filtBL
    INTEGER :: hyper_it_limit = 0, correct_thermo = -1

CONTAINS

    SUBROUTINE user_setup_pde ( VERB )
        USE variable_mapping
        IMPLICIT NONE
        LOGICAL, OPTIONAL :: VERB
        INTEGER :: i, idim, l

        IF (par_rank.EQ.0) THEN
            PRINT *, ''
            PRINT *, '**************Setting up PDE****************'
            PRINT *, 'CASE: Blasius stationary profile '
            PRINT *, '********************************************'
        END IF

        CALL compressible_setup_pde
        CALL compressible_setup_mean

        ! Blasius density
        CALL register_var('Blasius_rho', integrated=.FALSE., adapt=(/.TRUE., .TRUE./), &
                        interpolate=(/.TRUE., .TRUE./), exact=(/.FALSE., .FALSE./), &
                        saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE.)
        CALL register_var('Blasius_u', integrated=.FALSE., adapt=(/.TRUE., .TRUE./), &
                        interpolate=(/.TRUE., .TRUE./), exact=(/.FALSE., .FALSE./), &
                        saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE.)
        CALL register_var('Blasius_v', integrated=.FALSE., adapt=(/.TRUE., .TRUE./), &
                        interpolate=(/.TRUE., .TRUE./), exact=(/.FALSE., .FALSE./), &
                        saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE.)

        CALL setup_mapping()
        scaleCoeff = 1.0_pr

        CALL compressible_finalize_setup_pde
        CALL compressible_finalize_setup_mean

        IF(hypermodel.NE.0) THEN
            n_var_mom_hyper(1:dim) = n_mom(1:dim)
            n_var_den_hyper = n_den
        END IF

        IF(hypermodel.NE.0) THEN
            IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
            ALLOCATE(n_var_hyper(1:n_var))
            n_var_hyper = .FALSE.
            n_var_hyper(n_mom(1:dim)) = .TRUE.
            n_var_hyper(n_eng) = .TRUE.

            IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
            ALLOCATE(n_var_hyper_active(1:n_integrated))
            n_var_hyper_active = .FALSE.
            n_var_hyper_active = .TRUE.
        END IF

        IF (ALLOCATED(n_BL_vel)) DEALLOCATE(n_BL_vel)
        ALLOCATE(n_BL_vel(dim))

        n_BL_den = get_index('Blasius_rho')
        n_BL_vel(1) = get_index('Blasius_u')
        n_BL_vel(2) = get_index('Blasius_v')

        IF (par_rank.EQ.0) THEN
            PRINT *, 'n_integrated = ', n_integrated
            PRINT *, 'n_var = ', n_var
            PRINT *, 'n_var_exact = ', n_var_exact
            PRINT *, '**************Variable Names*************'
            DO i = 1,n_var
                WRITE (*, u_variable_names_fmt) u_variable_names(i)
            END DO
            PRINT *, '*****************************************'
        END IF

    END SUBROUTINE user_setup_pde

    SUBROUTINE user_exact_soln (u, nlocal, t_local, l_n_var_exact_soln)
        USE variable_mapping
        IMPLICIT NONE
        INTEGER, INTENT (IN) :: nlocal
        REAL (pr), INTENT (IN) :: t_local
        REAL (pr), DIMENSION (nlocal, n_var_exact), INTENT (INOUT) :: u
        LOGICAL, INTENT (IN) :: l_n_var_exact_soln(n_var)
        INTEGER :: i

    END SUBROUTINE user_exact_soln


    SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
        USE variable_mapping
        USE penalization
        USE parallel
        IMPLICIT NONE
        INTEGER, INTENT (IN) :: nlocal, ne_local
        REAL (pr), DIMENSION (nlocal, ne_local), INTENT (INOUT) :: u
        REAL (pr) :: scl(1:n_var), scl_fltwt
        REAL (pr), INTENT (IN) :: t_local
        INTEGER, INTENT (INOUT) :: iter
        INTEGER :: i, j, idim, l, ie, ii, k, jj, iii
        INTEGER :: iseedsize, jx, jy, jz, sprt
        INTEGER :: face_type, nloc
        INTEGER, DIMENSION(0:dim) :: i_p_face
        INTEGER, DIMENSION(dim) :: face
        INTEGER, DIMENSION(nwlt) :: iloc
        INTEGER :: nwlt_total

        REAL (pr) :: maxval_v
        REAL (pr), DIMENSION(nlocal,dim) :: x_phys
        REAL (pr), DIMENSION(nlocal) :: eta_temp, tmp_rho
        REAL (pr) :: u_min, u_max, v_min, v_max

        REAL (pr) :: lambda0,lambda1,lambda2,lambda3,lambda4,tmpxphys,edge_shift
        REAL (pr) :: Coef_tot0,Coef_tot1,Coef_tot2,Coef_tot3,Coef_tot4

        !!!!!!!!!!!!!!!!!!

        x_phys(:,:) = user_mapping(x, nlocal, t)

        DO idim = 1,dim
            x_phys_limits(1,idim) = MINVAL(x_phys(:,idim))
            x_phys_limits(2,idim) = MAXVAL(x_phys(:,idim))
            CALL parallel_global_sum( REALMINVAL=x_phys_limits(1,idim) )
            CALL parallel_global_sum( REALMAXVAL=x_phys_limits(2,idim) )
            IF ( par_rank .EQ. 0 )  PRINT *, idim,'X_phys min = ', &
                x_phys_limits(1,idim), 'max = ', x_phys_limits(2,idim)
        END DO

        OPEN (33, FILE='Y.bin', &
              FORM="UNFORMATTED", STATUS="UNKNOWN", ACTION="READ", ACCESS='STREAM')
        !DO i = 1,7000
        READ(33) Finp(:,1)
        !END DO
        CLOSE(33)

        OPEN (33, FILE='U.bin', &
              FORM="UNFORMATTED", STATUS="UNKNOWN", ACTION="READ", ACCESS='STREAM')
        !DO i = 1,7000
        READ(33) Finp(:,2)
        !END DO
        CLOSE(33)

        OPEN (33, FILE='V.bin', &
              FORM="UNFORMATTED", STATUS="UNKNOWN", ACTION="READ", ACCESS='STREAM')
        !DO i = 1,7000
        READ(33) Finp(:,3)
        !END DO
        CLOSE(33)

        OPEN (33, FILE='T.bin', &
               FORM="UNFORMATTED", STATUS="UNKNOWN", ACTION="READ", ACCESS='STREAM')
        !DO i = 1,7000
        READ(33) Finp(:,4)
        !END DO
        CLOSE(33)

        maxval_v = MAXVAL(Finp(:,3))
        CALL parallel_global_sum(REALMAXVAL=maxval_v)


        !!! Fresh start
        IF (IC_restart_mode .EQ. 0) THEN
            DO jj=1,nlocal
                tmpxphys = x_phys(jj,1)

                edge_shift = Rel0_inp**2 / Re
                !eta_temp(jj) = (1.760754438354233**4)*x_phys(jj,2)/SQRT(1.0_pr + tmpxphys/edge_shift)
                eta_temp(jj) = x_phys(jj,2)*SQRT(Re)/SQRT(edge_shift+tmpxphys)
                                !SQRT(0.00147)
                !eta_temp(jj) = x_phys(jj,2)*Re / Rel0_inp / SQRT(tmpxphys)
               
                IF (eta_temp(jj).LE.10.00_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN
                    DO ii = 3,6998

                        IF (eta_temp(jj) >= Finp(ii-1,1) .AND. eta_temp(jj) < Finp(ii,1)) THEN !!! other points

                            Coef_tot0 = (Finp(ii-2,1) - Finp(ii-1  ,1))*&
                                        (Finp(ii-2,1) - Finp(ii  ,1))*&
                                        (Finp(ii-2,1) - Finp(ii+1,1))*&
                                        (Finp(ii-2,1) - Finp(ii+2,1));
                            Coef_tot1 = (Finp(ii-1,1) - Finp(ii-2  ,1))*&
                                        (Finp(ii-1,1) - Finp(ii  ,1))*&
                                        (Finp(ii-1,1) - Finp(ii+1,1))*&
                                        (Finp(ii-1,1) - Finp(ii+2,1));
                            Coef_tot2 = (Finp(ii  ,1) - Finp(ii-2  ,1))*&
                                        (Finp(ii,1  ) - Finp(ii-1,1))*&
                                        (Finp(ii,1  ) - Finp(ii+1,1))*&
                                        (Finp(ii  ,1) - Finp(ii+2,1));
                            Coef_tot3 = (Finp(ii+1,1) - Finp(ii-2  ,1))*&
                                        (Finp(ii+1,1) - Finp(ii-1,1))*&
                                        (Finp(ii+1,1) - Finp(ii  ,1))*&
                                        (Finp(ii+1,1) - Finp(ii+2,1));
                            Coef_tot4 = (Finp(ii+2,1) - Finp(ii-2  ,1))*&
                                        (Finp(ii+2,1) - Finp(ii-1,1))*&
                                        (Finp(ii+2,1) - Finp(ii  ,1))*&
                                        (Finp(ii+2,1) - Finp(ii+1,1));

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

                            u(jj,n_BL_vel(1)) = lambda0*Finp(ii-2,2) + &
                                                lambda1*Finp(ii-1,2) + &
                                                lambda2*Finp(ii,2) + &
                                                lambda3*Finp(ii+1,2) + &
                                                lambda4*Finp(ii+2,2)
                            u(jj,n_BL_vel(2)) = lambda0*Finp(ii-2,3) + &
                                                lambda1*Finp(ii-1,3) + &
                                                lambda2*Finp(ii,3) + &
                                                lambda3*Finp(ii+1,3) + &
                                                lambda4*Finp(ii+2,3)
                            u(jj,n_BL_den)    = lambda0*Finp(ii-2,4) + &
                                                lambda1*Finp(ii-1,4) + &
                                                lambda2*Finp(ii,4) + &
                                                lambda3*Finp(ii+1,4) + &
                                                lambda4*Finp(ii+2,4) !! Temperature
                            EXIT
                        END IF
                    END DO
                    IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN !!! INITIAL points
                        !!ii = 3 change index for interpolation
                        iii = 2

                        Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*&
                                    (Finp(iii-1,1) - Finp(iii+1,1))*&
                                    (Finp(iii-1,1) - Finp(iii+2,1));
                        Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*&
                                    (Finp(iii,1  ) - Finp(iii+1,1))*&
                                    (Finp(iii  ,1) - Finp(iii+2,1));
                        Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*&
                                    (Finp(iii+1,1) - Finp(iii  ,1))*&
                                    (Finp(iii+1,1) - Finp(iii+2,1));
                        Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*&
                                    (Finp(iii+2,1) - Finp(iii  ,1))*&
                                    (Finp(iii+2,1) - Finp(iii+1,1));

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

                        u(jj,n_BL_vel(1)) = lambda1*Finp(iii-1,2) + &
                                            lambda2*Finp(iii,2) + &
                                            lambda3*Finp(iii+1,2) + &
                                            lambda4*Finp(iii+2,2)
                        u(jj,n_BL_vel(2)) = lambda1*Finp(iii-1,3) + &
                                            lambda2*Finp(iii,3) + &
                                            lambda3*Finp(iii+1,3) + &
                                            lambda4*Finp(iii+2,3)
                        u(jj,n_BL_den)    = lambda1*Finp(iii-1,4) + &
                                            lambda2*Finp(iii,4) + &
                                            lambda3*Finp(iii+1,4) + &
                                            lambda4*Finp(iii+2,4) !! Temperature
                    END IF
                    !! Set the initial points
                    IF (eta_temp(jj) .GE. Finp(6998,1) .AND. eta_temp(jj) .LE. Finp(7000,1)) THEN !!! FINAL points
                        iii = 6998

                        Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*&
                                    (Finp(iii-1,1) - Finp(iii+1,1))*&
                                    (Finp(iii-1,1) - Finp(iii+2,1));
                        Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*&
                                    (Finp(iii,1  ) - Finp(iii+1,1))*&
                                    (Finp(iii  ,1) - Finp(iii+2,1));
                        Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*&
                                    (Finp(iii+1,1) - Finp(iii  ,1))*&
                                    (Finp(iii+1,1) - Finp(iii+2,1));
                        Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*&
                                    (Finp(iii+2,1) - Finp(iii  ,1))*&
                                    (Finp(iii+2,1) - Finp(iii+1,1));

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

                        u(jj,n_BL_vel(1)) = lambda1*Finp(iii-1,2) + &
                                            lambda2*Finp(iii,2) + &
                                            lambda3*Finp(iii+1,2) + &
                                            lambda4*Finp(iii+2,2)
                        u(jj,n_BL_vel(2)) = lambda1*Finp(iii-1,3) + &
                                            lambda2*Finp(iii,3) + &
                                            lambda3*Finp(iii+1,3) + &
                                            lambda4*Finp(iii+2,3)
                        u(jj,n_BL_den)    = lambda1*Finp(iii-1,4) + &
                                            lambda2*Finp(iii,4) + &
                                            lambda3*Finp(iii+1,4) + &
                                            lambda4*Finp(iii+2,4) !! Temperature
                    END IF

                    IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-3) THEN !!! y=0 points
                        u(jj,n_BL_vel(1)) = Finp(1,2)
                        u(jj,n_BL_vel(2)) = Finp(1,3)
                        u(jj,n_BL_den)    = Finp(1,4) !! Temperature
                    END IF

                ELSE !! Free stream points

                    u(jj,n_BL_vel(1)) = 1.0_pr
                    u(jj,n_BL_vel(2)) = maxval_v
                    u(jj,n_BL_den) = 1.0_pr !! Temperature

                END IF

             u(jj,n_BL_vel(1)) = MIN(u(jj,n_BL_vel(1)),1.0_pr)

             !u(jj,n_BL_vel(2)) = 0.5_pr*u(jj,n_BL_vel(2))/Rel0_inp/&
             !                   SQRT(1.0_pr + tmpxphys/edge_shift)
             u(jj,n_BL_vel(2)) = u(jj,n_BL_vel(2))/SQRT(1.0_pr + tmpxphys / edge_shift)/Rel0_inp

             u(jj,n_BL_den) = 1.0_pr /u(jj,n_BL_den) 
                        !! Desnity BECUASE it is: pressure(=1.0)/temperature

            END DO

            !! Initialize everything with zero
            u(:,n_den:n_eng) = 0.0_pr
            !!!!! Make everything conservative
            u(:,n_den)    = u(:,n_BL_den)
            u(:,n_mom(1)) = u(:,n_BL_vel(1))*u(:,n_den)
            u(:,n_mom(2)) = u(:,n_BL_vel(2))*u(:,n_den)
            u(:,n_eng)    = 1.0_pr/(gamma_inp-1.0_pr)*F_compress + &
                          0.5_pr*SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den)

        END IF

        IF (use_freund_damping .OR. use_freund_convect) CALL setup_freund()

        IF (use_freund_damping) THEN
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
            !    freund_damping_active(2,2,:) = .TRUE.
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

        !IF ( use_disturbance_band ) CALL disturbance_band_setup()

        IF( .NOT. ALLOCATED(local_scl) ) ALLOCATE( local_scl(1:n_var) )

        nwlt_total = nwlt
        CALL parallel_global_sum(INTEGER=nwlt_total)
        IF (par_rank .EQ. 0) THEN
            PRINT *, '********************************************'
            PRINT *, '* j_lev = ',j_lev,        '  *'
            PRINT *, '* nwlt  = ', nwlt_total,  '  *'
            PRINT *, '********************************************'
        END IF

    END SUBROUTINE user_initial_conditions

    SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
        IMPLICIT NONE
        INTEGER, INTENT (IN) :: jlev, meth, ne_local, nlocal
        REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
        REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN) :: u

        INTEGER :: ie, i, ii, shift, denshift, eshift
        INTEGER, DIMENSION (dim) :: velshift
        REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du, d2u
        REAL (pr), DIMENSION (1, nlocal, dim) :: du_prev

        INTEGER :: face_type, nloc
        INTEGER, DIMENSION(0:dim) :: i_p_face
        INTEGER, DIMENSION(dim) :: face
        INTEGER, DIMENSION(nwlt) :: iloc

        INTEGER :: lowvar, highvar
        REAL (pr), DIMENSION (nlocal) :: f_u, f_v, S_eng
        REAL (pr), DIMENSION (nwlt) :: eigen_p, eigen_u, eigen_v, eigen_T, eigen_rho

        denshift = nlocal * (n_den - 1)
        DO i = 1,dim
            velshift(i) = nlocal*(n_mom(i)-1)
        END DO
        eshift = nlocal * (n_eng - 1)

        f_u(:) = inflow_aux(:,2)
        f_v(:) = inflow_aux(:,3)
        S_eng(:) = inflow_aux(:,4) / inflow_aux(:,1)

        !eigen_p = 0.0_pr
        !eigen_u = 0.0_pr
        !eigen_v = 0.0_pr
        !eigen_T = 0.0_pr
        !eigen_rho = 0.0_pr

        !IF (tvInflow) THEN
        !    eigen_u(1:nwlt) = map_perturb_inflow(3)
        !    eigen_v(1:nwlt) = map_perturb_inflow(4)
        !    eigen_T(1:nwlt) = map_perturb_inflow(5)
        !END IF

        DO ie = 1, ne_local
            shift = nlocal*(ie-1)
            i_p_face(0) = 1
            DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
            END DO

            DO face_type = 0, 3**dim-1
                face = INT(MOD(face_type, i_p_face(1:dim))/i_p_face(0:dim-1))-1
                IF (ANY(face(1:dim) /= 0)) THEN
                    CALL get_all_indices_by_face(face_type, jlev, nloc, iloc)
                    IF (nloc > 0) THEN
                        ! Left Boundary or X_min: Inflow boundary conidtions 
                        ![Similarity Solution given initial thickness]
                        IF (face(1) == -1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie == n_mom(1)) THEN
                                Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*f_u(iloc(1:nloc))
                                !PRINT *, 'u =', f_u(iloc(1:nloc))
                            ELSE IF (ie == n_mom(2)) THEN
                                Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*f_v(iloc(1:nloc))
                            ELSE IF (ie == n_eng) THEN
                                Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*(S_eng(iloc(1:nloc))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2))
                            END IF
                        END IF
                        ! right boundary or X_max : Outflow condition 
                        ![Non-reflecting boundary conditions Freund]
                        IF (face(1) == 1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                                !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                            ELSE IF (ie == n_eng) THEN
                                !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                            END IF
                        END IF
                        ! BOTTOM WALL or Y_MIN
                        IF (face(2) == -1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                                Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                            ELSE IF (ie == n_eng) THEN
                                Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamma_inp - 1.0_pr)*F_compress*Twall_inp
                            END IF
                        END IF
                        ! TOP Free-Stream cond, Y_MAX
                        IF (face(2) == 1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                                !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                            ELSE IF (ie == n_eng) THEN
                                !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                            END IF                       
                        END IF


                    END IF
                END IF
            END DO
        END DO

    END SUBROUTINE user_algebraic_BC

    SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)

    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift

    REAL (pr), DIMENSION (nlocal, dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(1, nlocal, dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    denshift = nlocal * (n_den - 1)

    CALL c_diff_diag(du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

    DO ie = 1, ne_local
        shift = nlocal * (ie-1)
        i_p_face(0) = 1
        DO i=1,dim
            i_p_face(i) = i_p_face(i-1) * 3
        END DO

        DO face_type = 0, 3**dim-1
            face = INT(MOD(face_type, i_p_face(1:dim))/i_p_face(0:dim-1))-1
            IF (ANY(face(1:dim) /= 0)) THEN
                CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
                IF (nloc > 0) THEN
                    ! Left Boundary or X_min: Inflow BC
                    ! [Similarity Solution given initial thickness]
                    IF (face(1) == -1) THEN
                        IF (ie == n_den) THEN !density
                        ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                            Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        ELSE IF (ie == n_eng) THEN
                            Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        END IF
                    END IF

                    ! right boundary or X_max: outflow condition
                    ! [Non-reflecting boundary conditions Freund]
                    IF (face(1) == 1) THEN
                        IF (ie == n_den) THEN !density
                        ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                            !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        ELSE IF (ie == n_eng) THEN
                            !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        END IF 
                    END IF

                    ! Bottom wall or Y_MIN
                    IF (face(2)==-1 .AND. face(1) /= -1) THEN
                        IF (ie == n_den) THEN !density
                        ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                            Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        ELSE IF (ie == n_eng) THEN
                            Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        END IF
                    END IF

                    ! TOP free-stream condition or Y_MAX
                    IF (face(2) == 1) THEN
                        IF (ie == n_den) THEN !density
                        ELSE IF (ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                            !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        ELSE IF (ie == n_eng) THEN
                            !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                        END IF 
                    END IF

                END IF
            END IF
        END DO
    END DO

    END SUBROUTINE user_algebraic_BC_diag

    SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)

        IMPLICIT NONE
        INTEGER, INTENT (IN) :: ne_local, nlocal, jlev
        REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

        INTEGER :: ie, i, ii, shift, denshift
        INTEGER, PARAMETER :: meth=1
        INTEGER :: face_type, nloc
        INTEGER, DIMENSION(0:dim) :: i_p_face
        INTEGER, DIMENSION(dim) :: face
        INTEGER, DIMENSION(nwlt) :: iloc
        REAL (pr), DIMENSION (ne_local, nlocal, dim) :: duall, d2uall
        REAL (pr), DIMENSION (1, nlocal, dim) :: du_prev, du, d2u
        REAL (pr) :: p_bc, Inflow_time

        DO ie = 1, ne_local
            shift = nlocal * (ie-1)
            i_p_face(0) = 1
            DO i=1,dim
                i_p_face(i) = i_p_face(i-1)*3
            END DO

            DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                IF (ANY(face(1:dim) /= 0)) THEN

                    CALL get_all_indices_by_face(face_type, jlev, nloc, iloc)
                    IF (nloc > 0) THEN
                        ! left boundary
                        IF (face(1) == -1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie == n_mom(1)) THEN
                                rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_mom(2)) THEN
                                rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_eng) THEN
                                rhs(shift+iloc(1:nloc)) = 0.0_pr
                            END IF
                        END IF
                        !right boundary
                        IF (face(1) == 1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie == n_mom(1)) THEN
                                !rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_mom(2)) THEN
                                !rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_eng) THEN
                                !rhs(shift+iloc(1:nloc)) = 0.0_pr
                            END IF
                        END IF
                        ! bottom wall or Y_MIN
                        IF (face(2) == -1 .AND. face(1) /= -1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie == n_mom(1)) THEN
                                rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_mom(2)) THEN
                                rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_eng) THEN
                                rhs(shift+iloc(1:nloc)) = 0.0_pr
                            END IF 
                        END IF
                        ! top free-stream condition or Y_MAX
                        IF (face(2) == 1) THEN
                            IF (ie == n_den) THEN !density
                            ELSE IF (ie == n_mom(1)) THEN
                                !rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_mom(2)) THEN
                                !rhs(shift+iloc(1:nloc)) = 0.0_pr
                            ELSE IF (ie == n_eng) THEN
                                !rhs(shift+iloc(1:nloc)) = 0.0_pr
                            END IF                        
                        END IF


                    END IF
                END IF

            END DO

        END DO

    END SUBROUTINE user_algebraic_BC_rhs

    FUNCTION user_mapping(xlocal, nlocal, t_local)
        USE curvilinear
        USE curvilinear_mesh
        USE error_handling
        IMPLICIT NONE
        INTEGER, INTENT (IN) :: nlocal
        REAL (pr), INTENT (IN) :: t_local
        REAL (pr), DIMENSION (nlocal, dim), INTENT (IN) :: xlocal
        REAL (pr), DIMENSION (nlocal, dim) :: user_mapping
        REAL (pr) :: tempval
        
        !CALL error('HEREEE')

        user_mapping(:,1:dim) = xlocal(:,1:dim)

        IF (dim .GE. 2 .AND. transform_dir(2) .EQ. 1) THEN

            user_mapping(:,2) = xyzlimits(1,2) + &
                            (xlocal(:,2) - xyzlimits(1,2))*&
                        COSH(mesh_cluster_param*(xlocal(:,2) - xyzlimits(1,2))/&
                            (xyzlimits(2,2) - xyzlimits(1,2)))/COSH(mesh_cluster_param)

        END IF

        IF (transform_dir(1) .NE. 0 &
            .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
            CALL error('Check transform dir, incorrect transform directions')
        END IF

    END FUNCTION user_mapping

    FUNCTION user_rhs (u_integrated, scalar)
        IMPLICIT NONE
        REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
        REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
        REAL (pr), DIMENSION (ng*ne) :: user_rhs
        INTEGER :: ie,shift
        REAL (pr), DIMENSION (4,ng,dim) :: duF, d2u
        INTEGER, PARAMETER :: meth=1
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        INTEGER :: face_type, nloc, meth_local,i
        INTEGER, DIMENSION(0:dim) :: i_p_face
        INTEGER, DIMENSION(dim) :: face
        INTEGER, DIMENSION(nwlt) :: iloc
        REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,fp_u,fp_T,f_P,fp_P,fp_rho
        REAL (pr), DIMENSION (ng,4) :: aux_var

        CALL compressible_rhs(user_rhs, u_integrated, meth)

        f_u(:) = inflow_aux(:,2)
        f_v(:) = inflow_aux(:,3)
        f_T(:) = inflow_aux(:,4)/inflow_aux(:,1)
        f_P(:) = inflow_aux(:,4)
        ! speeds of sound
        !sos(:) = SQRT(F_compress*gamma_inp/u(1:nwlt,n_BL_den))
        sos(:) = SQRT(F_compress*gamma_inp/inflow_aux(:,1))
        ! pressure
        press(:) = calc_pressure( u_integrated, nwlt, ne )
        !! Calcualte the U velocity
        Uvel = u_integrated(:,n_mom(1))/u_integrated(:,n_den)

        aux_var(:,1) = Uvel(:) - f_u(:)
        aux_var(:,2) = press(:) - f_P(:)
        aux_var(:,3) = u_integrated(:,n_mom(2)) - f_v(:)/f_T(:)*f_P(:)
        !! contribution from the v components in the density equation:
        ! USE of a variables to calculate the perturbation in density
        Uvel(:) = 0.0_pr !1.0_pr/f_T(:)*(map_perturb_inflow(2) - f_P(:)/f_T(:)*map_perturb_inflow(5))
        aux_var(:,4) = 0.0_pr !inflow_aux(:,3)*Uvel(:) + inflow_aux(:,1)*map_perturb_inflow(4)

        !! Forward derivative
        CALL c_diff_fast( aux_var(:,1:4), duF(1:4,1:nwlt,1:dim), d2u(1:4,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 4, 1, 4)
        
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
                        !u(iloc(1:nloc),n_BL_vel(1))
                        user_rhs(shift+iloc(1:nloc)) = &
                            - gamma_inp*(inflow_aux(iloc(1:nloc),2) - &
                            sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(&
                            duF(2,iloc(1:nloc),1)*F_compress - &
                            u_integrated(iloc(1:nloc),n_den)*sos(iloc(1:nloc))*duF(1,iloc(1:nloc),1))  & !! the X mom term
                                - duF(3,1:nwlt,2)
                    END IF
                END IF
            END IF
        END DO

        !!! Freund buffer layer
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
        REAL (pr), DIMENSION (dim+3, ng,dim) :: d2u

        INTEGER :: face_type, nloc, meth_local, i, shift
        INTEGER, DIMENSION(0:dim) :: i_p_face
        INTEGER, DIMENSION(dim) :: face
        INTEGER, DIMENSION(nwlt) :: iloc
        REAL (pr), DIMENSION(nwlt) :: sos, press, Uvel, f_u,f_v,f_T,fp_u,fp_T,f_P,fp_P,fp_rho
        REAL (pr), DIMENSION(nwlt) :: p_prev,p,Uvelp,Uvel_prev,DUvel
        REAL (pr), DIMENSION (ng,dim+3) :: aux_var
        REAL (pr), DIMENSION (dim+3,ng,dim) :: duF

        CALL compressible_Drhs (user_Drhs, u_p, u_prev, meth)

        f_u(:) = inflow_aux(:,2)
        f_v(:) = inflow_aux(:,3)
        f_T(:) = inflow_aux(:,4)/inflow_aux(:,1)
        f_P(:) = inflow_aux(:,4)

        p(:) = (u_p(:,n_eng) &
         + 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2*u_p(:,n_den) &
         - SUM(u_prev(:,n_mom(1):n_mom(dim))*u_p(:,n_mom(1):n_mom(dim)),DIM=2)&
         / u_prev(:,n_den))*(gamma_inp - 1.0_pr)/F_compress

        Uvel_prev(:) = u_prev(:,n_mom(1))/u_prev(:,n_den)
        DUvel(:)     = (u_p(:,n_mom(1)) - u_p(:,n_den)*Uvel_prev(:))/u_prev(:,n_den)

        aux_var(:,1) = p(:)
        aux_var(:,2) = Uvel_prev(:)
        aux_var(:,3) = DUvel(:)
        aux_var(:,4) = u_p(:,n_mom(2))
        aux_var(:,5) = f_u(:)

        CALL c_diff_fast( aux_var(:,1:dim+3), &
                        duF(1:dim+3,1:nwlt,1:dim), &
                        d2u(1:dim+3,1:nwlt,1:dim), &
                        j_lev, nwlt, 1, 10, dim+3, 1, dim+3)
        ! speeds of sound
        sos(:) = SQRT(F_compress*gamma_inp/u(1:nwlt,n_BL_den))

        i_p_face(0) = 1
        DO i=1,dim
            i_p_face(i) = i_p_face(i-1) * 3
        END DO

        DO face_type = 0, 3**dim - 1
            face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
            IF (ANY( face(1:dim) /= 0)) THEN
                IF (face(1) == -1) THEN
                    CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                    IF (nloc > 0) THEN
                        shift = ng*(n_den-1)
                        ! u(iloc(1:nloc),n_BL_vel(1))
                        user_Drhs(shift+iloc(1:nloc)) = &
                                    -gamma_inp*(f_u(iloc(1:nloc)) &
                                    - sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2*(&
                                    F_compress*duF(1,iloc(1:nloc),1) &
                                    - sos(iloc(1:nloc))*(u_p(iloc(1:nloc),n_den)*(&
                                    duF(2,iloc(1:nloc),1) - duF(5,iloc(1:nloc),1)) &
                                    + u_prev(iloc(1:nloc),n_den)*duF(3,iloc(1:nloc),1))) &
                                    - duF(4,iloc(1:nloc),2)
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

        DO ie = 1, ne
            shift=(ie-1)*ng
            u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
        END DO

        CALL compressible_Drhs_diag(user_Drhs_diag, u_prev, meth)

        CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)

        p_diag(:) = 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2*(gamma_inp - 1.0_pr)/F_compress

        f_u(:) = inflow_aux(:,2)
        f_v(:) = inflow_aux(:,3)
        f_T(:) = inflow_aux(:,4)/inflow_aux(:,1)
        f_P(:) = inflow_aux(:,4)

        aux_var(:,1) = f_u(:)
        aux_var(:,2) = u_prev(:,n_mom(1))/u_prev(:,n_den)

        CALL c_diff_fast( aux_var(:,1:2), duF(1:2,1:nwlt,1:dim), du_dummy(1:2,1:nwlt,1:dim), j_lev, nwlt, 1, 10, 2, 1, 2) !! derivatives are low order downwind or forward-biased

        !! Calculate the speed of sounds
        !sos(:) = SQRT(F_compress*gamma_inp*f_T(:))! Speed of sounds based on Blasius solution
        sos(:) = SQRT(F_compress*gamma_inp/u(1:nwlt,n_BL_den))! Speed of sounds based on Blasius solution or mean flow

        i_p_face(0) = 1
        DO i=1,dim
            i_p_face(i) = i_p_face(i-1)*3
        END DO

        DO face_type = 0, 3**dim - 1
            face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
            IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
                IF( face(1) == -1  ) THEN  ! Xmin face (internal points)
                    CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                    IF (nloc > 0) THEN
                        shift = ng*(n_den-1)
                        user_Drhs_diag(shift+iloc(1:nloc)) = &
                            -gamma_inp*(f_u(iloc(1:nloc)) - &
                            sos(iloc(1:nloc)))/sos(iloc(1:nloc))**2 &
                            *(F_compress*du_diag(iloc(1:nloc),1)*p_diag(iloc(1:nloc)) &
                            - sos(iloc(1:nloc))*(duF(2,iloc(1:nloc),1) - &
                            duF(1,iloc(1:nloc),1) - u_prev(iloc(1:nloc),n_mom(1))/&
                            u_prev(iloc(1:nloc),n_den)*du_diag(iloc(1:nloc),1)))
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

    SUBROUTINE user_stats ( u ,j_mn, startup_flag)
        USE parallel
        USE penalization
        USE variable_mapping
        !USE wavelet_filters_mod
        IMPLICIT NONE
        REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (INOUT) :: u
        INTEGER , INTENT (IN) :: j_mn
        INTEGER , INTENT (IN) :: startup_flag
        REAL (pr), DIMENSION(nwlt,2) :: integrand_tke
        REAL (pr), DIMENSION(dim) :: sum_tke
        INTEGER :: i,idim

        !
        ! There is no obstacle in flow
        !
       !PRINT*, 'is allocated: ',ALLOCATED(local_scl)
       !local_scl(n_eng) = local_scl(n_den)
       !IF(wlt_filtering) CALL wlt_threshold_filt(u(:,1:n_integrated),local_scl(1:n_integrated),n_integrated,eps_filt)
       !CALL wlt_lowpass_filt(u,n_integrated,j_filtBL)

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

        call input_real    ('den_BL_scale',den_BL_scale,'default','den_BL_scale: scale/coefficient for density Blasius')
        call input_real    ('U_BL_scale',U_BL_scale,'default', 'U_BL_scale: scale/coefficient for U Blasius')
        call input_real    ('V_BL_scale',V_BL_scale,'default', 'V_BL_scale: scale/coefficient for v Blasius')

        eps_filt = 1E-10
        call input_real    ('eps_filt',eps_filt,'default', 'eps_filt: scale/coefficient for v Blasius')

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

       j_filtBL = j_mx + 1
       call input_integer ('j_filtBL',j_filtBL,'default','  j_filtBL: maximum resolution when filtering is applied')

        pressure_correction = .FALSE.
        call input_logical ('pressure_correction',pressure_correction,'default', 'pressure_correction: T to modify pressure term' )

        adapt_BL_solution = .FALSE.
        call input_logical ('adapt_BL_solution',adapt_BL_solution,'default', 'adapt_BL_solution: adapt to the solution of BL problem' )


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
         !PRINT*, 'n_var is: ', n_integrated

    END SUBROUTINE user_read_input

    SUBROUTINE user_additional_vars (t_local, flag)
        USE penalization
        IMPLICIT NONE
        REAL (pr), INTENT (IN) :: t_local
        INTEGER, INTENT (IN) :: flag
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

SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE user_scalar_vars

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

    SUBROUTINE user_pre_process
        USE variable_mapping
        IMPLICIT NONE

        INTEGER :: iseedsize
        REAL (pr), DIMENSION (nwlt) :: rand_array
        INTEGER, ALLOCATABLE, DIMENSION(:) :: seed
        INTEGER, SAVE :: add_noise=.TRUE.

        REAL (pr), DIMENSION (1:nwlt, 1:n_integrated) :: u_tmp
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
           !CALL map_freund_inflow(freund_damping_target_varying(1:nwlt,1,1,n_den:n_mom(2)), nwlt, 3)
           freund_damping_target_varying(1:nwlt,1,1,n_den) = u(:,n_BL_den)
           freund_damping_target_varying(1:nwlt,1,1,n_mom(1)) = u(:,n_BL_den)*u(:,n_BL_vel(1))
           freund_damping_target_varying(1:nwlt,1,1,n_mom(2)) = u(:,n_BL_den)*u(:,n_BL_vel(2))
           freund_damping_target_varying(1:nwlt,1,1,n_eng) = 0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                                                           + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress
        END IF

        !! Pressure correction for algebraic BC
        IF( ALLOCATED(p_corrected) ) DEALLOCATE( p_corrected )
        ALLOCATE( p_corrected(nwlt) )
        p_corrected = 1.0_pr

        IF( ALLOCATED(inflow_aux) ) DEALLOCATE( inflow_aux )
        ALLOCATE( inflow_aux(nwlt,dim+2) )
        IF (inflow_mean .AND. .NOT. blasius_mean) THEN
            inflow_aux(:,1) = u(1:nwlt,n_den_avg)
            inflow_aux(:,2) = u(1:nwlt,n_mom_avg(1))/u(1:nwlt,n_den_avg)
            inflow_aux(:,3) = u(1:nwlt,n_mom_avg(2))/u(1:nwlt,n_den_avg)
            inflow_aux(:,4) = u(1:nwlt,n_prs_avg)
        ELSE !! USE blasius solution
            inflow_aux(:,1) = u(1:nwlt,n_BL_den)
            inflow_aux(:,2) = u(1:nwlt,n_BL_vel(1))
            inflow_aux(:,3) = u(1:nwlt,n_BL_vel(2))
            inflow_aux(:,4) = 1.0_pr
        END IF

        IF (use_freund_damping) THEN

            !! ************ YMAX Region: free stream ********* !!
            freund_damping_target_varying(1:nwlt,2,2,n_den) = &
                            freund_damping_target_varying(1:nwlt,1,1,n_den)
            freund_damping_target_varying(1:nwlt,2,2,n_mom(1)) = &
                            freund_damping_target_varying(1:nwlt,1,1,n_mom(1))!/freund_damping_target_varying(1:nwlt,1,1,n_den)*u(1:nwlt,n_den) 
            freund_damping_target_varying(1:nwlt,2,2,n_mom(2)) = &
                            freund_damping_target_varying(1:nwlt,1,1,n_mom(2))
            freund_damping_target_varying(1:nwlt,2,2,n_eng) = &
                            0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                            + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress

            !! ************ XMAX Region: Outflow stream ********* !!
            !outflow target fields: no density or momentum
            IF (outflow_pressure_mean) THEN
                freund_damping_target_varying(1:nwlt,2,1,n_eng) = &
                    0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                    + u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
            ELSE
                freund_damping_target_varying(1:nwlt,2,1,n_eng) = &
                    0.5_pr*SUM(u(1:nwlt,n_mom(1):n_mom(dim))**2.0_pr, DIM=2)/u(1:nwlt,n_den) &
                    + 1.0_pr/(gamma_inp - 1.0_pr)*F_compress !!+ u(1:nwlt,n_prs_avg)/(gamma_inp - 1.0_pr)*F_compress
            END IF

            IF (use_freund_convect) THEN
                freund_damping_target_varying(1:nwlt,1,2,1:n_integrated) = &
                        freund_damping_target_varying(1:nwlt,1,1,1:n_integrated)
            END IF

        END IF

        !IF (use_disturbance_band) THEN
        !    CALL disturbance_band_setup()
        !    CALL user_disturbance_target(u(1:nwlt,1:n_var))
        !END IF

    END SUBROUTINE user_pre_process

    SUBROUTINE user_post_process
        USE variable_mapping
        IMPLICIT NONE

        INTEGER :: face_type, nloc
        INTEGER, DIMENSION(0:dim) :: i_p_face
        INTEGER, DIMENSION(dim) :: face
        INTEGER, DIMENSION(nwlt) :: iloc

        INTEGER :: ie,i
        !!-- Aux. vars for BL problem
        REAL (pr), DIMENSION (nwlt) :: f_v,f_u,S_eng

        f_u(:)   = u(:,n_BL_vel(1)) !! U velocity
        f_v(:)   = u(:,n_BL_vel(2)) !! U velocity
        S_eng(:) = 1.0_pr/u(:,n_BL_den) !! U velocity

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

    FUNCTION map_initial_inflow(type_u)
        USE variable_mapping
        IMPLICIT NONE
        INTEGER, INTENT (IN) :: type_u
        INTEGER :: ii, jj, iii

        REAL (pr), DIMENSION (nwlt) :: map_initial_inflow, eta_temp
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
        
        edge_shift  = Rel0_inp**2/Re

        map_initial_inflow(:) = 0.0_pr

        DO jj=1,nwlt
            eta_temp(jj) = x_phys(jj,2)*SQRT(Re) / SQRT(edge_shift + x_phys(jj,1))
            IF (eta_temp(jj) .LE. 10.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN

                DO ii=2,99
                    IF(ABS(eta_temp(jj) -  Finp(ii,1)) .LE. 1e-3) THEN !!! Exactly equal
                        map_initial_inflow(jj) = Finp(ii,type_u)
                        EXIT
                    ELSE IF (eta_temp(jj) >= Finp(ii,1) .AND. eta_temp(jj) < Finp(ii+1,1)) THEN 
                        !!! other points
                        Coef_tot1 = (Finp(ii-1,1) - Finp(ii  ,1))*&
                                    (Finp(ii-1,1) - Finp(ii+1,1))*&
                                    (Finp(ii-1,1) - Finp(ii+2,1));
                        Coef_tot2 = (Finp(ii,1  ) - Finp(ii-1,1))*&
                                    (Finp(ii,1  ) - Finp(ii+1,1))*&
                                    (Finp(ii  ,1) - Finp(ii+2,1));
                        Coef_tot3 = (Finp(ii+1,1) - Finp(ii-1,1))*&
                                    (Finp(ii+1,1) - Finp(ii  ,1))*&
                                    (Finp(ii+1,1) - Finp(ii+2,1));
                        Coef_tot4 = (Finp(ii+2,1) - Finp(ii-1,1))*&
                                    (Finp(ii+2,1) - Finp(ii  ,1))*&
                                    (Finp(ii+2,1) - Finp(ii+1,1));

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

                        map_initial_inflow(jj) = lambda1*Finp(ii-1,type_u) + &
                                                lambda2*Finp(ii,type_u) + &
                                                lambda3*Finp(ii+1,type_u) + &
                                                lambda4*Finp(ii+2,type_u)
                        EXIT

                    END IF
                END DO

             IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN !!! INITIAL points
                 !!ii = 3 change index for interpolation
                 iii = 2
                 Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*&
                            (Finp(iii-1,1) - Finp(iii+1,1))*&
                            (Finp(iii-1,1) - Finp(iii+2,1));
                 Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*&
                            (Finp(iii,1  ) - Finp(iii+1,1))*&
                            (Finp(iii  ,1) - Finp(iii+2,1));
                 Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*&
                            (Finp(iii+1,1) - Finp(iii  ,1))*&
                            (Finp(iii+1,1) - Finp(iii+2,1));
                 Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*&
                            (Finp(iii+2,1) - Finp(iii  ,1))*&
                            (Finp(iii+2,1) - Finp(iii+1,1));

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


                 map_initial_inflow(jj) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
            END IF

            IF (eta_temp(jj) > Finp(100,1) .AND. eta_temp(jj) < Finp(101,1)) THEN !!! FINAL points
                 !!ii = 100 change index for interpolation
                 iii = 99
                 Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*&
                            (Finp(iii-1,1) - Finp(iii+1,1))*&
                            (Finp(iii-1,1) - Finp(iii+2,1));
                 Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*&
                            (Finp(iii,1  ) - Finp(iii+1,1))*&
                            (Finp(iii  ,1) - Finp(iii+2,1));
                 Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*&
                            (Finp(iii+1,1) - Finp(iii  ,1))*&
                            (Finp(iii+1,1) - Finp(iii+2,1));
                 Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*&
                            (Finp(iii+2,1) - Finp(iii  ,1))*&
                            (Finp(iii+2,1) - Finp(iii+1,1));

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

                 map_initial_inflow(jj) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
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
            !map_initial_inflow(jj) =  map_initial_inflow(jj)*SQRT(Re*0.698_pr/0.00138643_pr)/SQRT(Re*0.698_pr/0.00138643_pr)
            !map_initial_inflow(jj) =  map_initial_inflow(jj)*&
            !        100.0_pr/SQRT(Re)/SQRT(x_phys(jj,1) + edge_shift)
            map_initial_inflow(jj) = map_initial_inflow(jj) / SQRT(1.0_pr + x_phys(jj,1)/edge_shift)/SQRT(Re)
        ELSE
            map_initial_inflow(jj) = 1.0_pr/map_initial_inflow(jj) !! change Tepmerature to density 
        END IF

        END DO

    END FUNCTION map_initial_inflow

    SUBROUTINE map_freund_inflow(u_freund, nlocal, ne_local)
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

        maxval_v = MAXVAL(Finp(:,3))
        CALL parallel_global_sum( REALMAXVAL=maxval_v ) 
        edge_shift  = Rel0_inp**2/Re

        DO jj=1,nlocal

            tmpxyz = x_phys(jj,1)
            eta_temp(jj) = x_phys(jj,2)*SQRT(Re)/SQRT(edge_shift + tmpxyz)

            IF (eta_temp(jj) .LE. 10.0_pr .AND. eta_temp(jj) .GE. 0.0_pr) THEN

                DO ii=2,99

                    IF (ABS(eta_temp(jj) - Finp(ii,1)) .LE. 1e-3) THEN !!! Exactly equal
                        type_u = 2
                        u_freund(jj,type_u) = Finp(ii,type_u)
                        type_u = 3
                        u_freund(jj,type_u) = Finp(ii,type_u)
                        type_u = 5
                        u_freund(jj,1) = Finp(ii,type_u)
                        EXIT
                    ELSEIF (eta_temp(jj) > Finp(ii,1) .AND. eta_temp(jj)<Finp(ii+1,1)) THEN
                        Coef_tot1 = (Finp(ii-1,1) - Finp(ii  ,1))*&
                                    (Finp(ii-1,1) - Finp(ii+1,1))*&
                                    (Finp(ii-1,1) - Finp(ii+2,1));
                        Coef_tot2 = (Finp(ii,1  ) - Finp(ii-1,1))*&
                                    (Finp(ii,1  ) - Finp(ii+1,1))*&
                                    (Finp(ii  ,1) - Finp(ii+2,1));
                        Coef_tot3 = (Finp(ii+1,1) - Finp(ii-1,1))*&
                                    (Finp(ii+1,1) - Finp(ii  ,1))*&
                                    (Finp(ii+1,1) - Finp(ii+2,1));
                        Coef_tot4 = (Finp(ii+2,1) - Finp(ii-1,1))*&
                                    (Finp(ii+2,1) - Finp(ii  ,1))*&
                                    (Finp(ii+2,1) - Finp(ii+1,1));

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
                        u_freund(jj,type_u) = lambda1*Finp(ii-1,type_u) + &
                                            lambda2*Finp(ii,type_u) + &
                                            lambda3*Finp(ii+1,type_u) + &
                                            lambda4*Finp(ii+2,type_u)
        
                        type_u = 3
                        u_freund(jj,type_u) = lambda1*Finp(ii-1,type_u) + &
                                            lambda2*Finp(ii,type_u) + &
                                            lambda3*Finp(ii+1,type_u) + &
                                            lambda4*Finp(ii+2,type_u)

                        type_u = 5
                        u_freund(jj,1) = lambda1*Finp(ii-1,type_u) + &
                                        lambda2*Finp(ii,type_u) + &
                                        lambda3*Finp(ii+1,type_u) + &
                                        lambda4*Finp(ii+2,type_u)

                        EXIT
                    END IF
                END DO
                IF (eta_temp(jj) .GE. Finp(1,1) .AND. eta_temp(jj) .LE. Finp(2,1)) THEN

                    !!ii = 3 change index for interpolation
                    iii = 2
                    Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*&
                                (Finp(iii-1,1) - Finp(iii+1,1))*&
                                (Finp(iii-1,1) - Finp(iii+2,1));
                    Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*&
                                (Finp(iii,1  ) - Finp(iii+1,1))*&
                                (Finp(iii  ,1) - Finp(iii+2,1));
                    Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*&
                                (Finp(iii+1,1) - Finp(iii  ,1))*&
                                (Finp(iii+1,1) - Finp(iii+2,1));
                    Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*&
                                (Finp(iii+2,1) - Finp(iii  ,1))*&
                                (Finp(iii+2,1) - Finp(iii+1,1));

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
                    u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
                    type_u = 3
                    u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
                    type_u = 5
                    u_freund(jj,1) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
                END IF
                IF (eta_temp(jj) > Finp(100,1) .AND. eta_temp(jj) < Finp(101,1)) THEN 
                    !!! FINAL points
                    !!ii = 100 change index for interpolation

                    iii = 99
                    Coef_tot1 = (Finp(iii-1,1) - Finp(iii  ,1))*&
                                (Finp(iii-1,1) - Finp(iii+1,1))*&
                                (Finp(iii-1,1) - Finp(iii+2,1));
                    Coef_tot2 = (Finp(iii,1  ) - Finp(iii-1,1))*&
                                (Finp(iii,1  ) - Finp(iii+1,1))*&
                                (Finp(iii  ,1) - Finp(iii+2,1));
                    Coef_tot3 = (Finp(iii+1,1) - Finp(iii-1,1))*&
                                (Finp(iii+1,1) - Finp(iii  ,1))*&
                                (Finp(iii+1,1) - Finp(iii+2,1));
                    Coef_tot4 = (Finp(iii+2,1) - Finp(iii-1,1))*&
                                (Finp(iii+2,1) - Finp(iii  ,1))*&
                                (Finp(iii+2,1) - Finp(iii+1,1));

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
                    u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
                    type_u = 3
                    u_freund(jj,type_u) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)
                    type_u = 5
                    u_freund(jj,1) = lambda1*Finp(iii-1,type_u) + &
                                        lambda2*Finp(iii,type_u) + &
                                        lambda3*Finp(iii+1,type_u) + &
                                        lambda4*Finp(iii+2,type_u)

                END IF

                IF(ABS(eta_temp(jj) - Finp(1,1)) .LE. 1e-6) THEN !!! y=0 points
                    type_u = 2
                    u_freund(jj,type_u) = Finp(1,type_u)
                    type_u = 3
                    u_freund(jj,type_u) = Finp(1,type_u)
                    type_u = 5
                    u_freund(jj,1) = Finp(1,type_u)
                END IF

            ELSE !!! Free stream points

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
            !u_freund(jj,type_u) = u_freund(jj,type_u)*100.0_pr/SQRT(Re)/SQRT(tmpxyz + edge_shift)
            u_freund(jj,type_u) = u_freund(jj,type_u)/SQRT(1.0_pr+tmpxyz/edge_shift)/SQRT(Re)
            u_freund(jj,type_u) = u_freund(jj,1)*u_freund(jj,type_u)

        END DO

    END SUBROUTINE map_freund_inflow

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
