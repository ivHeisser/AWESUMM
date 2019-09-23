!$!****************************************************************************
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

 !!!!!!!!! for Ducros Filter onyl !!!!!!!!!!!!!!!!!!
 INTEGER, PUBLIC :: n_ducros
 !REAL (pr), DIMENSION (:), ALLOCATABLE :: ducros_val
 LOGICAL, PUBLIC :: ducros_filter = .FALSE.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
LOGICAL, PUBLIC :: wlt_filtering
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 !! inputs associated with the hypersonic BL !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  REAL (pr) :: Ma_inp = 2.0_pr !! shock's Mach Number
  REAL (pr), DIMENSION(:), ALLOCATABLE :: local_scl
  REAL (pr), DIMENSION(2,2) :: x_phys_limits
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Twall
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

    IF (ducros_filter) THEN
       CALL register_var( 'ducros_val   ', .FALSE., adapt=(/.FALSE.,.FALSE./), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.FALSE. )
    END IF


    CALL setup_mapping() 
    scaleCoeff = 1.0_pr
    
    ! Finalize setup of compressible equations 
    CALL compressible_finalize_setup_pde
    CALL compressible_finalize_setup_mean
 
    
    IF (ducros_filter) THEN
        n_ducros = get_index('ducros_val')
    END IF

    n_var_pressure  = n_prs  ! redundant, but required by code.  Unused in this module

    IF(hypermodel .NE. 0 ) THEN
       n_var_mom_hyper(1:dim) = n_mom(1:dim)
       n_var_den_hyper = n_den
       IF (ducros_filter) THEN
       	ducros_filter_hyper = .TRUE.
	n_var_ducros_hyper = n_ducros
       END IF
    END IF
    
    n_util = get_index('Utility') 
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       
       !n_var_hyper(n_mom(1:dim)) = .TRUE.
       n_var_hyper(n_prs) = .TRUE.
       n_var_hyper(n_den) = .TRUE.
       IF ( n_mvort .GT. 0) n_var_hyper(n_mvort) = .TRUE.  ! Then the magnitude of vorticity is being tracked and saved

       !IF (ducros_filter) THEN
       !   n_var_hyper(n_ducros) = .FALSE.
       !END IF

       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
       !! activate all eqs.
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

     nd_assym_high        = 2 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
     nd_assym_bnd_high    = 3 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
     nd2_assym_high       = 2 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high
     nd2_assym_bnd_high   = 3 !n_diff+2 !MAX(2,n_diff)   !1 ! Nd2_assym_bnd_high                                %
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
       n_assym_prdct(:,i)     = 2 !  N_assym_prdct for regualr wavelet transform       %
       n_assym_prdct_bnd(:,i) = 3 !  N_assym_prdct_bnd for regualr wavelet transform   %
       n_assym_updt(:,i)      = 2 !  N_assym_updt for regualr wavelet transform        %
       n_assym_updt_bnd(:,i)  = 3 !  N_assym_updt_bnd for regualr wavelet transform    %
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
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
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
	
    CALL get_all_local_h (h_arr)

    IF (IC_restart_mode .EQ. 0 ) THEN !in the case of restart


      !! Initialize everything with zero
      u(:,n_den:n_eng) = 0.0_pr  
      !!!!! Make everything conservative
      
      !! THE LEFT STATE: Quiscient Air (-X state)
      DO jj=1,nlocal 
          !IF(x_phys(jj,1) .LT. 0.0_pr) THEN
            u(jj,n_den)   = 120.0_pr + 0.5_pr*(TANH(1.0_pr*x_phys(jj,1)/MINVAL(h_arr)) + 1.0_pr)*(1.2_pr - 120.0_pr)
            u(jj,n_mom(1:dim)) = 0.0_pr
            u(jj,n_eng) = u(jj,n_den)/gamm(1)/(gamm(1)-1.0_pr)*F_compress 
      END DO

   END IF

   IF ( use_freund_damping .OR. use_freund_convect ) CALL setup_freund()
          
       IF ( use_freund_damping ) THEN       
           freund_damping_active = .FALSE.

       END IF
          
       IF ( use_freund_convect ) THEN 
            freund_convect_active = .FALSE.
       END IF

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

  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal      - number of active points
  ! ne_local       - number of equations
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
 
    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)

    !shift markers for BC implementation
    denshift  = nlocal*(n_den-1)
    DO i = 1,dim
       velshift(i) = nlocal*(n_mom(i)-1)
    END DO
    eshift    = nlocal*(n_eng-1)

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
		!! LEFT and RIGHT BOUNDARIES
                IF( ABS(face(1)) == 1 .OR. face(2) == -1 ) THEN !.AND. face(2) /= 1) THEN
 		   IF(ie == n_den) THEN  !density
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF(ie == n_eng) THEN
                      Lu(shift+iloc(1:nloc)) =  u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamm(1) - 1.0_pr)*F_compress*Twall(iloc(1:nloc))! &  
!!                    Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - du(n_den,iloc(1:nloc),1)*F_compress*Twall(iloc(1:nloc))/(gamm(1) - 1.0_pr)! &                                        
                      !- 0.5_pr*(u(velshift(1)+iloc(1:nloc))**2 + u(velshift(1)+iloc(1:nloc))**2)/u(denshift+iloc(1:nloc))
                   END IF
		END IF
!!  BOTTOM WALL
!!$                IF( face(2) == -1 ) THEN !.AND. face(2) /= -1) THEN
!!$ 		   IF(ie == n_den) THEN  !density
!!$                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
!!$                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
!!$                   ELSE IF(ie == n_eng) THEN
!!$                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamm(1) - 1.0_pr)*F_compress*Twall(iloc(1:nloc))
!!$                      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2) - du(n_den,iloc(1:nloc),2)*F_compress*Twall(iloc(1:nloc))/(gamm(1) - 1.0_pr)               
!!$                   END IF
!!$		END IF

		!! TOP BOUNDARIES
                IF( face(2) == 1 .AND. ABS(face(1)) /= 1) THEN
 		   IF(ie == n_den) THEN  !density
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF(ie == n_mom(1)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   ELSE IF(ie == n_mom(2)) THEN  !Momentums
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF(ie == n_eng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)
                   END IF
		END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                !IF( face(1) == 1  ) THEN 
 		!   IF(ie == n_den) THEN  !density
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - 0.5_pr*u(velshift(1)+iloc(1:nloc))**2.0_pr/u(denshift+iloc(1:nloc)) &
                      !                                               - 1.0_pr/gamma_inp/(gamma_inp - 1.0_pr)
                !   END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM WALL  or Y_MIN
                !IF( face(2) == -1) THEN
 		!   IF(ie == n_den) THEN  !density
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN   
                !      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))/(gamm(1) - 1.0_pr)*F_compress*1.0_pr !(iloc(1:nloc))    !Dirichlet conditions - Isothermal, no slip
                !   END IF
		!END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!!$		!! TOP Free-stream Condition or Y_MAX
                !IF( face(2) == 1 .AND. face(1) /= -1) THEN 
		!IF( face(2) == 1 .AND. face(1) /= -1 ) THEN 
 		!   IF(ie == n_den) THEN  !density
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN  !Momentums
		   !ELSE IF(ie == n_mom(1)) THEN  !Momentums
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))       !Dirichlet conditions
		      !Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2) !u(shift+iloc(1:nloc))       !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) !Dirichlet conditions - Isothermal, no slip
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))   - u(denshift+iloc(1:nloc))*(cp_in(Nspec)-1.0_pr/MW_in(Nspec)/Ma**2.0_pr)*1.0_pr     !Dirichlet conditions - Isothermal, no slip
                   !END IF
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
                !IF(face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN 
                !   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                !      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
 		!IF(face(1) == 1) THEN 
                !   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! LEFT/RIGHT WALL
 		IF(ABS(face(1)) == 1 .OR. face(2) == -1) THEN! .AND. face(2) /= -1) THEN 
                   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr!du_diag(iloc(1:nloc),1)! 1.0_pr
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! BOTTOM WALL
!!$ 		IF( face(2) == -1) THEN 
!!$                   IF(ie == n_den) THEN  !density
!!$                      !Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
!!$                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
!!$                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                   ELSE IF(ie == n_eng) THEN
!!$                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
!!$                      !!Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)! 1.0_pr                                                                               
!!$                   END IF
!!$                END IF

                !! TOP BC
 		IF(face(2) == 1 .AND. ABS(face(1)) /= 1) THEN 
                   IF(ie == n_den) THEN  !density
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
                   ELSE IF(ie >= n_mom(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
		   ELSE IF(ie == n_mom(2)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == n_eng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),2)
                   END IF
                END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! TOP Free-stream Condition or Y_MAX
 		!IF(face(2) == 1 .AND. face(1) /= -1) THEN 
		!IF(face(2) == 1 .AND. face(1) /= -1 ) THEN 
                !   IF(ie == n_den) THEN  !density
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr
                !   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		   !ELSE IF(ie == n_mom(1)) THEN
                     !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr!du_diag(iloc(1:nloc),2)! 1.0_pr  !Dirichlet conditions
                !   ELSE IF(ie == n_eng) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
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
                !IF(face(1) == -1 ) THEN !.AND. face(2) /= -1) THEN
		!  IF(ie == n_den) THEN  !density
                     !rhs(shift + iloc(1:nloc)) = 0.0_pr!!  S_eng(iloc(1:nloc))  + eigen_rho(iloc(1:nloc))

                !  ELSE IF(ie == n_mom(1)) THEN
                !     rhs(shift + iloc(1:nloc)) = 0.0_pr!! f_u(iloc(1:nloc))*S_eng(iloc(1:nloc)) + eigen_rho(iloc(1:nloc))*f_u(iloc(1:nloc)) + eigen_u(iloc(1:nloc))*S_eng(iloc(1:nloc))

                !  ELSE IF(ie == n_mom(2)) THEN
                !     rhs(shift + iloc(1:nloc)) = 0.0_pr!! f_v(iloc(1:nloc))*S_eng(iloc(1:nloc)) + eigen_rho(iloc(1:nloc))*f_v(iloc(1:nloc)) + eigen_v(iloc(1:nloc))*S_eng(iloc(1:nloc)) 

                !  ELSE IF(ie == n_eng) THEN
                !     rhs(shift+iloc(1:nloc)) = 0.0_pr !(p_corrected(iloc(1:nloc)) + eigen_p(iloc(1:nloc)))/(gamma_inp-1.0_pr)*F_compress + 0.5_pr*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2)*S_eng(iloc(1:nloc)) &
                                             !!+  0.5_pr*eigen_rho(iloc(1:nloc))*(f_u(iloc(1:nloc))**2 + f_v(iloc(1:nloc))**2) &
                                             !!+  S_eng(iloc(1:nloc))*(f_u(iloc(1:nloc))*eigen_u(iloc(1:nloc)) + f_v(iloc(1:nloc))*eigen_v(iloc(1:nloc)))
     		!  END IF
  	        !END IF
  !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! right boundary or X_max : Outflow condition [Non-reflecting boundary conditions Freund] 
                !IF(face(1) == 1 ) THEN
                !   IF(ie == n_den) THEN  !density
                      !rhs(shift + iloc(1:nloc)) = 0.0_pr
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                !   ELSE IF(ie >= n_mom(2) .AND. ie <= n_mom(dim)) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr 
                !   ELSE IF(ie == n_eng) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr !define temp in algebraic BC
                !   END IF
                !END IF
!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		!! BOTTOM, RIGHT and LEFT WALL
                IF( ABS(face(1)) == 1 .OR. face(2) == -1) THEN
                   IF(ie == n_den) THEN  !density
  		       !DO NOTHING
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                END IF

!!$                IF( face(2) == -1) THEN !! .OR. ABS(face(2)) == 1) THEN
!!$                   IF(ie == n_den) THEN  !density
!!$  		       !DO NOTHING
!!$                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
!!$		      rhs(shift+iloc(1:nloc)) = 0.0_pr 
!!$                   ELSE IF(ie == n_eng) THEN
!!$                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
!!$                   END IF
!!$                END IF
!!$
                IF( face(2) == 1 .AND. ABS(face(1)) /= 1) THEN
                   IF(ie == n_den) THEN  !density
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF(ie >= n_mom(1) .AND. ie <= n_mom(dim)) THEN
		      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == n_eng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                END IF
 !! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                !! TOP Free-stream Condition or Y_MAX
                !IF(face(2) == 1 .AND. face(1) /= -1) THEN
  		!IF(face(2) == 1 .AND. face(1) /= -1) THEN
                !   IF(ie == n_den) THEN  !density
                      !rhs(shift + iloc(1:nloc)) = p_corrected(iloc(1:nloc),1) !! outgoing charactrestic: 0th order approximation
                !   ELSE IF(ie == n_mom(1)) THEN
                      !rhs(shift+iloc(1:nloc)) = p_corrected(iloc(1:nloc),1)*p_corrected(iloc(1:nloc),2) !! outgoing charactrestic: 0th order approximation
                !   ELSE IF(ie == n_mom(2)) THEN
		   !ELSE IF(ie == n_mom(1)) THEN
                      !rhs(shift+iloc(1:nloc)) = p_corrected(iloc(1:nloc),1)*p_corrected(iloc(1:nloc),3) !! BC it is V from blasius times density   
                !   ELSE IF(ie == n_eng) THEN
                      !rhs(shift+iloc(1:nloc)) = 1.0_pr*p_corrected(iloc(1:nloc),1)/(gamma_inp-1.0_pr)*F_compress + & 
                      !                          0.5_pr*p_corrected(iloc(1:nloc),1)*(p_corrected(iloc(1:nloc),2)**2 + p_corrected(iloc(1:nloc),3)**2)     !! outgoing charactrestic: 0th order approximation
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
    IF ( dim .GE. 2 .AND. ANY(transform_dir(1:dim) .EQ. 1) ) THEN 
    
       user_mapping(:,:) = BL_tanh( xlocal, nlocal, mesh_cluster_param, 2 , 1 ) 

    END IF
    
!!$    IF( transform_dir(1) .NE. 0 &
!!$        .OR. ( transform_dir(3) .NE. 0 .AND. dim .GE. 3  )  ) THEN
!!$       CALL error( 'Incorrect transform directions for channel flow.  Check transform_dir()' )
!!$    END IF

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
    REAL (pr), DIMENSION (4,ng,dim) :: duF, d2u
    INTEGER, PARAMETER :: meth=1
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    INTEGER :: face_type, nloc, meth_local,i
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(nwlt) :: sos, press,Uvel,f_u,f_v,f_T,fp_u,fp_T,f_P,fp_P,fp_rho
    REAL (pr), DIMENSION (ng,4) :: aux_var
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    CALL compressible_rhs ( user_rhs, u_integrated, meth) 

    !!! Freund buffer layer
    IF ( use_freund_damping ) CALL freund_damping_rhs( user_rhs, u_integrated ) 
    IF ( use_freund_convect ) CALL freund_convect_rhs( user_rhs, u_integrated, j_lev ) 

    
    IF(IMEXswitch .LE. 0 .AND. hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0) ) THEN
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

    IF ( use_freund_damping ) CALL freund_damping_drhs( user_Drhs, u_p, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs( user_Drhs, u_p, u_prev, j_lev ) 

    IF (IMEXswitch .LE. 0 .AND. hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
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

    IF ( use_freund_damping ) CALL freund_damping_drhs_diag( user_Drhs_diag, u_prev )  
    IF ( use_freund_convect ) CALL freund_convect_drhs_diag( user_Drhs_diag, u_prev, j_lev ) 
    
    IF(IMEXswitch .LE. 0 .AND. hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit .OR. hyper_it_limit < 0)) THEN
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

    
    !!IF(wlt_filtering) CALL wlt_lowpass_filt(u,n_integrated,j_lev-1) !wlt_threshold_filt(u(:,1:n_integrated),local_scl(1:n_integrated),n_integrated,eps_filt)
    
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
    INTEGER :: i,idim 

    !
    ! There is no obstacle in flow
    !
   !PRINT*, 'is allocated: ',ALLOCATED(local_scl)
   !local_scl(n_eng) = local_scl(n_den)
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

    call input_logical ('ducros_filter', ducros_filter,'default','apply ducros-based filtering of the equations or not!')

    !call input_real    ('den_BL_scale',den_BL_scale,'default','den_BL_scale: scale/coefficient for density Blasius')
    !call input_real    ('U_BL_scale',U_BL_scale,'default', 'U_BL_scale: scale/coefficient for U Blasius')
    !call input_real    ('V_BL_scale',V_BL_scale,'default', 'V_BL_scale: scale/coefficient for v Blasius')

    !eps_filt = 1E-10
    !call input_real    ('eps_filt',eps_filt,'default', 'eps_filt: scale/coefficient for v Blasius')

    !outflow_pressure_mean = .FALSE.
    !call input_logical ('outflow_pressure_mean',outflow_pressure_mean,'default', 'outflow_pressure_mean: T to use average pressure at outflow ' )

    !blasius_mean = .FALSE.
    !call input_logical ('blasius_mean',blasius_mean,'default', 'blasius_mean: T to use blasius profile at the inflow for mean u, v and T ' )

    !modified_inflow_TS = .FALSE.
    !call input_logical ('modified_inflow_TS',modified_inflow_TS,'default', 'modified_inflow_TS: modify the inflow according to the new TS formulation' )  

    wlt_filtering = .FALSE.
    call input_logical ('wlt_filtering',wlt_filtering,'default', 'wlt_filtering: filter wavelet coef on jmax' )

    !IC_with_TS = .FALSE.
    !call input_logical ('IC_with_TS',IC_with_TS,'default', 'IC_with_TS: Add TS waves on top of the intial condition' )

    !enforce_BL_inflow = .FALSE.
    !call input_logical ('enforce_BL_inflow',enforce_BL_inflow,'default', 'enforce_BL_inflow: enforce blasius solution at the left (inflow) boundary' )

    !inflow_mean = .FALSE.
    !call input_logical ('inflow_mean',inflow_mean,'default', 'inflow_mean: T to use mean profiles for inflow BC' )

    !tvInflow = .FALSE.
    !call input_logical ('tvInflow',tvInflow,'default', 'tvInflow: T to use time varying inflow profiles' )
    !IF (tvInflow) call input_real ('t0_perturb',t0_perturb,'default',' Initial time to start the perurbation')

   !j_filtBL = j_mx + 1
   !call input_integer ('j_filtBL',j_filtBL,'default','  j_filtBL: maximum resolution when filtering is applied')

    !pressure_correction = .FALSE.
    !call input_logical ('pressure_correction',pressure_correction,'default', 'pressure_correction: T to modify pressure term' )

    !adapt_BL_solution = .FALSE.
    !call input_logical ('adapt_BL_solution',adapt_BL_solution,'default', 'adapt_BL_solution: adapt to the solution of BL problem' )


    !use_mean_freund = .FALSE.
    !call input_logical ('use_mean_freund',use_mean_freund,'default', 'use_mean_freund: T to make damping term the mean for inflow BC' )

    !call input_real ('Re_tau_target',Re_tau_target,'stop',' Re_tau_target: Target Wall Reynolds Number')

    !Correct thermo averages
    correct_thermo = -1
    call input_integer ('correct_thermo',correct_thermo,'default',' Correct thermodynamic average profiles: 0-none, 1-Ma=1.5, 2-Ma=3' ) 
    IF (correct_thermo .GT. 2) CALL error( 'Unknown selection to correct channer thermodynamics')

    !call input_logical ('use_OS_IC',use_OS_IC,'stop', 'use_OS_IC: Use the Orr-Sommerfield solution from file for the IC')

    !IC_with_Avg = .FALSE.
    !call input_logical ('IC_with_Avg',IC_with_Avg,'stop', 'IC_with_Avg: USE Rey Avg values for Initial Condition')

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
    USE util_vars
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
    REAL (pr), DIMENSION(nwlt,dim+2) :: v
    REAL (pr), DIMENSION(dim,nwlt,dim) :: dv, d2v
    INTEGER :: j_line,idim    !minimum j_level at the wall

    REAL (pr), DIMENSION(dim) :: hh
    REAL (pr), DIMENSION(dim,nwlt)               :: h_arr

    LOGICAL, SAVE :: header_flag = .TRUE.
 
    REAL (pr) :: eps_ducros

    IF (saveUtil) u(:,n_util) = 0.0_pr  ! dummy field 
    IF (imask_obstacle) u(:,nmsk) = penal

    CALL compressible_additional_vars( t_local, flag )

    !CALL print_extrema(u(:,n_mom_avg(1)),nwlt,'this is the exterma before: ')
    CALL compressible_cal_mean( t_local, flag )
    
    !CALL print_extrema(u(:,n_mom_avg(1)),nwlt,'this is the exterma after: ')
    IF(ducros_filter) THEN
       CALL get_all_local_h (h_arr)
       DO i=1,dim
          hh(i) = MINVAL(h_arr(i,:))
          CALL parallel_global_sum( REALMINVAL=hh(i) )
       END DO

       eps_ducros = 4.0_pr*MINVAL(hh(1:dim))

       !! setting up v for ducros filter modified 
       v(:,1) = u(:,n_den)
       DO idim=1,dim
          v(:,idim+1) = u(:,n_mom(idim))/u(:,n_den)
       END DO
       v(:,dim+2) = u(:,n_temp)

       !u(1:nwlt,n_ducros) = ducros_sensor_modified(v(:,1:dim), nwlt, j_lev, meth,eps_ducros)

       !! setting up v for ducros filter (old version)                                                                                                                                                                                                                            
!!$       v(:,1) = u(:,n_den)
!!$       DO idim=1,dim
!!$          v(:,idim+1) = u(:,n_mom(idim))/u(:,n_den)
!!$       END DO
!!$       v(:,dim+2) = u(:,n_temp)
!!$
!!$       u(1:nwlt,n_ducros) = ducros_sensor_modified(v(:,1:dim), nwlt, j_lev, meth,eps_ducros)

       !PRINT*, 'max of ducros is: ', MAXVAL(u(:,n_ducros))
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

       !IF (adapt_BL_solution) THEN
       !    scl(n_BL_den) = den_BL_scale
!	   scl(n_BL_vel(1)) = U_BL_scale !1.0E-5
 !          scl(n_BL_vel(2)) = V_BL_scale !100.0
  !     END IF
       
    END IF

    IF (ducros_filter) scl(n_ducros) = 1.0_pr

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

  SUBROUTINE  user_pre_process
    USE variable_mapping
    USE vector_util_mod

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


    REAL (pr), DIMENSION (nwlt) :: eigen_p,eigen_u,eigen_v,eigen_T,eigen_rho

    INTEGER :: ie, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 

    REAL (pr), DIMENSION (1,nwlt,dim) :: du_prev
    INTEGER :: my_meth

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION(4,nwlt,dim) :: duF,d2u 
    REAL (pr), DIMENSION (nwlt,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used

!    INTEGER :: my_meth, i

    x_phys(:,:) = user_mapping(x,nwlt,t)

    CALL compressible_pre_process()
    
    !no projection for compressible flow
    !! Tangential velocity correction for algebraic BC                                                                                                                                             
    IF( ALLOCATED(Twall) ) DEALLOCATE(Twall )
    ALLOCATE( Twall(nwlt) )

!    PRINT*, 'before the temperarure'
!!$    Twall = (u(1:nwlt,n_eng) - SUM(u(:,n_mom(1:dim))**2,DIM=2)/u(:,n_den))*(gamm(1) - 1.0_pr)/u(:,n_den)/F_compress
    Twall = u(1:nwlt,n_temp)
!    PRINT*, 'after the temperature'

    my_meth = HIGH_ORDER
 
    !To correct the no-slip wall                                                                                                                                                                  
    CALL c_diff_fast( Twall, duF(1,1:nwlt,1:dim), d2u(1,1:nwlt,1:dim), j_lev, nwlt, my_meth, 10, 1, 1, 1)
    CALL c_diff_diag ( du_diag, d2u_diag, j_lev, nwlt, my_meth, 1, 10)

!!$    !--Go through all Boundary points that are specified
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
             IF(ABS(face(1)) == 1) THEN !! .AND. ABS(face(2)) /= 1) THEN
                Twall(iloc(1:nloc)) = Twall(iloc(1:nloc)) - 1.0_pr/du_diag(iloc(1:nloc),1)*duF(1,iloc(1:nloc),1)
             END IF
             IF(ABS(face(2)) == 1 .AND. ABS(face(1)) /= 1) THEN
                Twall(iloc(1:nloc)) = Twall(iloc(1:nloc)) - 1.0_pr/du_diag(iloc(1:nloc),2)*duF(1,iloc(1:nloc),2)
             END IF
!!$             IF(ABS(face(1)) == 1 .AND. ABS(face(2)) == 1) THEN                                                                                                 
!!$                 Twall(iloc(1:nloc)) = Twall(iloc(1:nloc)) - 0.5_pr/du_diag(iloc(1:nloc),2)*duF(1,iloc(1:nloc),2) & 
!!$                                                           - 0.5_pr/du_diag(iloc(1:nloc),1)*duF(1,iloc(1:nloc),1)
!!$             END IF
          END IF
       END IF
    END DO
 
  !!!! This is to test the Ducros sensor for hyperbolic module !!!
  
   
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

    CALL compressible_post_process() 
    IF(hypermodel .NE. 0 .AND. ( hyper_it .LT. hyper_it_limit ) ) hyper_it = hyper_it + 1 
    IF(wlt_filtering) CALL wlt_lowpass_filt(u,n_integrated,j_lev-1) !wlt_threshold_filt(u(:,1:n_integrated),local_scl(1:n_integrated),n_integrated,eps_filt)                                                
    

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


