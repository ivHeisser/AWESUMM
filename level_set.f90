! This module provides Stabilized Conservative Level Set (SCLS) methodology.

MODULE Level_Set
  
  USE precision
  USE parallel
  USE wlt_vars
  USE sizes
  USE wlt_trns_util_mod
  USE vector_util_mod
  USE variable_mapping
  USE hyperbolic_solver

  PRIVATE

  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: normal_vec
  REAL (pr), PUBLIC :: LS_delta   !Geometry information
  INTEGER, PUBLIC :: LS_dir, LS_high, LS_low, dtauprint
  REAL (pr), PUBLIC :: LS_gamma, LS_CFL, LS_alpha, LS_beta,LS_hom_diff_scl
  INTEGER, PUBLIC :: N_corr_steps, N_corr_steps_init  !Number of correction steps
  LOGICAL, PUBLIC :: LS_precond_diag,LS_conv_upwind,LS_filter_phi, LS_visc_sensor
  REAL (pr) :: CFL_diff, CFL_precond = 1.0_pr
  PUBLIC :: level_set_correction, level_set_input, level_set_correction_rhs


CONTAINS

  SUBROUTINE level_set_input
    USE input_file_reader
    IMPLICIT NONE

    call input_real ('LS_gamma',LS_gamma,'stop',' gamma = interface thickness / deltax')

    LS_alpha = 1.0E-3_pr
    call input_real ('LS_alpha',LS_alpha,'default',' LS_alpha parameter controlling the flatness of the m vector')
    
    LS_beta = 10.0_pr
    call input_real ('LS_beta',LS_beta,'default',' LS_beta parameter in the m-vecotr calculations')
    
    call input_integer ('LS_dir'       ,LS_dir      ,'stop',' LS_dir      : normal to the interface diffusion (high  order)')
    call input_integer ('LS_high' ,LS_high,'stop',' LS_corr_high: correction diffusion away from the interface and high order')
    
    call input_integer ('LS_low'  ,LS_low ,'stop',' LS_corr_low : correction diffusion away from the interface and low order')
    
    !call input_integer ('LS_high'  ,LS_hom_high ,'stop',' LS_hom_high : correction diffusion everywhere and high order')

    call input_real ('LS_CFL',LS_CFL,'stop',' LS_CFL')

    call input_real ('CFL_diff',CFL_diff,'stop',' CFL_diff')

    LS_hom_diff_scl = 1.0_pr
    call input_real ('LS_hom_diff_scl',LS_hom_diff_scl,'default','LS_hom_diff_scl')

    CFL_precond = 1.0_pr
    call input_real ('CFL_precond',CFL_precond,'default','CFL_precond to control the precondition')
 
    call input_integer ('N_corr_steps',N_corr_steps,'stop',' N_corr_steps: Number of correction steps')

    LS_precond_diag = .FALSE.
    call input_logical ('LS_precond_diag',LS_precond_diag,'default',' LS_precond_diag:Add diagonal preconditioning')
   LS_conv_upwind = .FALSE. 
   call input_logical ('LS_conv_upwind',LS_conv_upwind,'default',' LS_conv_upwind: upwinding the convective term')
   LS_filter_phi = .FALSE.
   call input_logical ('LS_filter_phi',LS_filter_phi,'default',' LS_filter_phi: filtering phi after time integration')
   
   LS_visc_sensor = .FALSE.
   call input_logical ('LS_visc_sensor',LS_visc_sensor,'default',' LS_visc_sensor: Viscous sensor for low order diff')

    N_corr_steps_init = N_corr_steps
    call input_integer ('N_corr_steps_init',N_corr_steps_init,'default',' N_corr_steps_init: Number of correction steps in initial condition')

  END SUBROUTINE level_set_input
  
  SUBROUTINE level_set_correction(u_level_set, LS_steps,LS_A_local, LS_B_local, LS_C_local,u_normals,LS_error)
    USE parallel
    USE wavelet_filters_mod
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT(INOUT) :: u_level_set
    REAL (pr), DIMENSION (nwlt,dim), INTENT(OUT) :: u_normals
    REAL (pr), DIMENSION (nwlt), INTENT(OUT) :: LS_error
    INTEGER, INTENT(IN) :: LS_A_local, LS_B_local, LS_C_local
    INTEGER , INTENT(IN) :: LS_steps
    
    REAL (pr), DIMENSION (nwlt) :: u_tar
    REAL (pr), DIMENSION (nwlt) :: scl_fact, scl_fact2, f_local, f_local_star, u_level_set_star
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    REAL (pr), DIMENSION (nwlt, dim) :: du, d2u

    REAL (pr) :: dtau, hmin, eta_frac
    INTEGER :: i,j, sudo_int,idim,nloc
    INTEGER :: meth_central,meth_backward,meth_forward

    !Derivatives
    meth_central  = HIGH_ORDER + BIASING_NONE
    meth_backward = HIGH_ORDER + BIASING_BACKWARD
    meth_forward  = HIGH_ORDER + BIASING_FORWARD   

    !! calculates the LS_delta
    !CALL get_all_local_h (h_arr)
    !LS_delta = MINVAL(h_arr)
    !CALL parallel_global_sum( REALMINVAL=LS_delta )
    LS_delta = LS_gamma*MINVAL(h(1,1:dim))
    LS_delta = LS_delta/2.0_pr**(j_mx - 1)
    CALL parallel_global_sum( REALMINVAL=LS_delta )
    !delta(i) = PRODUCT(h(j_df,1:dim))**(2.0_pr/REAL(dim,pr))
    !LS_delta = LS_delta*LS_gamma
    
    !PRINT*, 'delta = ', LS_delta    
    
           
    IF(ALLOCATED(normal_vec)) DEALLOCATE(normal_vec)
    ALLOCATE(normal_vec(nwlt,1:dim))
    
    CALL c_diff_fast(u_level_set, du, d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)

    scl_fact(:) = SQRT(LS_delta**2*SUM(du(:,1:dim)**2,DIM=2)+LS_alpha**2*EXP(-LS_beta*LS_delta**2*SUM(du(:,1:dim)**2,DIM=2)))

    DO idim=1,dim
       normal_vec(:,idim)= LS_delta*du(:,idim) / scl_fact(:)
       
       !! save normal vector in an array
       u_normals(:,idim) = normal_vec(:,idim)
    END DO

    !! USE of a variable
    scl_fact(:) = 1.0_pr - SUM(normal_vec(:,1:dim)**2,DIM=2)

    !! The following can probably be more rigurous?
    dtau = LS_CFL*LS_delta

    DO j=1,LS_steps

       !PRINT*, 'n_step_levelset is: ', j
       !--Pseudo time integration method
       sudo_int = 1
       IF (sudo_int == 1) THEN
          
          !Explicit Euler Scheme
	  !! Calls the levelset function
          f_local = f_level_set(u_level_set, scl_fact,LS_A_local, LS_B_local, LS_C_local)

          
          IF(LS_hyper .AND. it .GE. 1) THEN
             u_tar(:) = u_level_set(:)
             CALL hyperbolic(u_tar(:),nwlt,f_local(:))
             PRINT*, 'Using hyperbolic module in the LS module'
          END IF
          
          

           IF (LS_filter_phi) THEN
          !!! FILTERING PHI
             u_tar(:)  = f_local(:)
	     CALL wlt_lowpass_filt(u_tar(:),1,j_mx - 1)
             !CALL local_lowpass_filt (u_tar(:), j_lev, nwlt, 1, 1, 1, 2, 0, .FALSE. )
             f_local(:) = u_tar(:)!f_local(:)*(1.0_pr - scl_fact(:)) + u_tar(:)*scl_fact(:)          
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          END IF

          u_level_set(:) =  u_level_set(:) + dtau*f_local(:)

          !! Temp: calcualte the sum of residuals: 
          LS_error(:) = f_local(:)
          !PRINT*, 'L_2 error is: ', SQRT(SUM(f_local(:)**2*(1.0_pr - scl_fact(:)))/REAL(nwlt,pr))
          
          !!
          
       ELSE IF (sudo_int == 2) THEN

          ! 2nd order Explicit Runge-Kutta scheme
          f_local = f_level_set(u_level_set, scl_fact,LS_A_local, LS_B_local, LS_C_local)
          u_level_set_star(:) =  u_level_set(:) + (dtau*f_local(:) )
          f_local_star = f_level_set(u_level_set_star, scl_fact,LS_A_local, LS_B_local, LS_C_local)
          u_level_set(:) =  u_level_set(:) + 0.5_pr*dtau*(f_local(:)+ f_local_star(:))

          LS_error = f_local(:) 
          !PRINT*, 'L_inf error is: ', dtau*MAXVAL(ABS(f_local(:)))
          
       END IF

    END DO

  END SUBROUTINE Level_set_correction



  FUNCTION f_level_set(u_level_set, scl_fact,LS_A_local, LS_B_local, LS_C_local)
    USE wlt_trns_vars
    IMPLICIT NONE

    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: u_level_set
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: scl_fact
    REAL (pr), DIMENSION (nwlt) :: f_level_set,f_level_set_conv,f_level_set_diag,ls_precond,norm,visc_sens

    REAL (pr), DIMENSION (nwlt,dim) :: f_convective
    REAL (pr), DIMENSION (nwlt,dim) :: f_dir_diff
    REAL (pr), DIMENSION (nwlt,dim) :: f_hom_diff

    REAL (pr), DIMENSION (dim,nwlt,dim) :: dv, d2v,dvFD,dvBD
    REAL (pr), DIMENSION (nwlt,dim) :: du, d2u, v_back, v_for, vTemp, duFD, duBD, d2u_dummy,du_diag,d2u_diag
    INTEGER  , INTENT(IN) :: LS_A_local, LS_B_local, LS_C_local

    INTEGER :: i, nloc,face_type,ie, shift,j
    INTEGER :: meth_central, meth_backward,meth_forward, meth_backward_low,meth_forward_low
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (nwlt) :: iloc
    INTEGER, DIMENSION (dim) :: face
    INTEGER :: k,j_df, wlt_type
    REAL (pr) :: dtau,LS_delta
    !Derivatives
    meth_central  = HIGH_ORDER + BIASING_NONE
    meth_backward = HIGH_ORDER + BIASING_BACKWARD
    meth_forward  = HIGH_ORDER + BIASING_FORWARD
    
    meth_backward_low = LOW_ORDER + BIASING_BACKWARD
    meth_forward_low  = LOW_ORDER + BIASING_FORWARD  
    
    LS_delta = LS_gamma*MINVAL(h(1,1:dim))
    LS_delta = LS_delta/2.0_pr**(j_mx - 1)
    CALL parallel_global_sum(REALMINVAL = LS_delta)
    
    dtau = LS_CFL*LS_delta
    ls_precond(:) = 1.0_pr
!!!!!!!!!!!!!*******************************
    IF(LS_precond_diag) THEN
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, nwlt, meth_central, meth_central, -11)
       
       f_level_set_diag(:) = REAL(LS_A_local,pr)*LS_delta*(SUM(du_diag(:,1:dim)*normal_vec(:,1:dim),DIM=2))**2 & 
            + REAL(LS_B_local,pr)*(1.0_pr + REAL(LS_A_local,pr)*(LS_hom_diff_scl*scl_fact(:) - 1.0_pr))*LS_delta*SUM(d2u_diag(:,1:dim),DIM=2)
       
       IF(.NOT. LS_conv_upwind) THEN
          DO i = 1, dim
             f_level_set_diag(:) = f_level_set_diag(:) - du_diag(:,i)*(1.0_pr - 2.0_pr*u_level_set(:))*normal_vec(:,i)
          END DO
       ELSE
          CALL c_diff_diag(duBD(1:nwlt,1:dim),d2u(1:nwlt,1:dim),j_lev,nwlt,meth_backward,meth_backward,10) 
          CALL c_diff_diag(duFD(1:nwlt,1:dim),d2u(1:nwlt,1:dim),j_lev,nwlt,meth_forward,meth_forward,10)
          
          DO i = 1, dim
             !norm(:) = normal_vec(:,i)*(1.0_pr - 2.0_pr*u_level_set(:))
             !f_level_set_diag(:) = f_level_set_diag(:) -  0.5_pr*(duBD(:, i)*(norm(:) + ABS(norm(:))) + duFD(:, i)*(norm(:) - ABS(norm(:))))
             
             f_level_set_diag(:) = f_level_set_diag(:) -  0.5_pr*((u_level_set(:)*duFD(:, i) + (1.0_pr - u_level_set(:))*duBD(:,i))*(normal_vec(:,i) + ABS(normal_vec(:,i))) &
                  + (u_level_set(:)*duBD(:, i) + (1.0_pr - u_level_set(:))*duFD(:,i))*(normal_vec(:,i) - ABS(normal_vec(:,i))))*(1.0_pr - 2.0_pr*u_level_set(:))
             
          END DO
       END IF
       !--Low order Diffusion
       IF(LS_C_LOCAL .EQ. 1) THEN
          
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          
          DO i=1,dim
             vTemp(1:nwlt,i) = 1.0_pr + REAL(LS_A_local,pr)*(LS_hom_diff_scl*scl_fact(:) - 1.0_pr)
          END DO
          
          CALL shift_by_LS(vTemp, v_for, nwlt, 1)
          v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
          !v_for(1:nwlt,1:dim) = (vTemp(1:nwlt,1:dim) + v_for(1:nwlt,1:dim))/2.0_pr
          CALL shift_by_LS(vTemp, v_back, nwlt, -1)
          v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)
          !v_for(1:nwlt,1:dim) = (vTemp(1:nwlt,1:dim) + v_for(1:nwlt,1:dim))/2.0_pr
          
          CALL c_diff_diag(duBD(1:nwlt,1:dim),d2u(1:nwlt,1:dim),j_lev,nwlt,meth_backward_low,meth_backward_low,10) 
          CALL c_diff_diag(duFD(1:nwlt,1:dim),d2u(1:nwlt,1:dim),j_lev,nwlt,meth_forward_low,meth_forward_low,10) 
          
          d2u = 0.0_pr
          
          !--Go through all Boundary points that are specified
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   d2u(iloc(1:nloc),i) = d2u(iloc(1:nloc),i) +  LS_delta * (1.0_pr-ABS( REAL(face(i),pr)))*& 
                        (v_for(iloc(1:nloc),i)*duFD(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(iloc(1:nloc),i))
                END DO
             END IF
          END DO
          f_level_set_diag(:) = f_level_set_diag(:) + SUM(d2u(:,1:dim),DIM=2)
          
       END IF !! for low order method in Homo. diffusion term
       
       ls_precond(:) = 1.0_pr/(1.0_pr - CFL_precond*dtau*f_level_set_diag(:))
    ELSE IF(.FALSE.) THEN
       DO j  = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      ls_precond(i) = MIN(2.0_pr**(2.0_pr*(j_lev-j_df)) - 1.0_pr,CFL_diff/LS_CFL/LS_gamma**2)
                   END DO
                END DO
             END DO
          END DO
       END DO
    END IF
!!!!!!!!!!!!!*******************************
    
    !! 1- Calculate the CENTRAL derivative of Phi
    CALL c_diff_fast(u_level_set(:), du, d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)
    
    !! 2- Add the convective part (first term) + Interface zone diffusion (second term)
    f_level_set(:)= REAL(LS_A_local,pr)*LS_delta*SUM(du(:,1:dim)*normal_vec(:,1:dim),DIM=2)
	

    !! 3- Multiply the normal vector by the first and second term + Homogenous diffusion (LS_C* ... ) + third term in level set equation (high order method) 
    DO i=1,dim
       !--All terms are high order
      d2u(:,i)= f_level_set(:)*normal_vec(:,i) + REAL(LS_B_local,pr)*(1.0_pr + REAL(LS_A_local,pr)*(LS_hom_diff_scl*scl_fact(:) - 1.0_pr))*LS_delta*du(:,i) 

      !! ************************************* Just for checking
      !f_hom_difffusion(:,i) = REAL(LS_B_local,pr)*(1.0_pr + REAL(LS_A_local,pr)*(scl_fact(:) - 1.0_pr))*LS_delta*du(:,i) 
      !!************************************

    END DO

    
    !! 4- Take the derivative of the flux, central again.
    CALL c_diff_fast(d2u(:,1:dim), dv, d2v, j_lev, nwlt, meth_central, 10, dim, 1, dim)

    f_level_set(:) = dv(1,:,1)
    DO i = 2, dim
       f_level_set(:) = f_level_set(:) + dv(i,:,i)
    END DO
    f_level_set(:) = f_level_set(:)*ls_precond(:)
!!!!!!!!!!!!!!!!!!!! Convective part ...
    f_level_set_conv(:)= -u_level_set(:)*(1.0_pr - u_level_set(:))
    DO i=1,dim
       !--All terms are high order
      d2u(:,i)= f_level_set_conv(:)*normal_vec(:,i)
    END DO
    
    !! 4- Take the derivative of the flux, central again
    IF(.NOT. LS_conv_upwind) THEN
       CALL c_diff_fast(d2u(:,1:dim), dv, d2v, j_lev, nwlt, meth_central, 10, dim, 1, dim)
       DO i = 1, dim
          f_level_set(:) = f_level_set(:) + dv(i,:,i)*ls_precond(:)
       END DO
    ELSE
       CALL c_diff_fast(d2u(:,1:dim), dvBD, d2v, j_lev, nwlt, meth_backward, 10, dim, 1, dim)
       CALL c_diff_fast(d2u(:,1:dim), dvFD, d2v, j_lev, nwlt, meth_forward , 10, dim, 1, dim)
       
       DO i = 1, dim
          !norm(:) = SIGN(1.0_pr,normal_vec(:,i)*(1.0_pr - 2.0_pr*u_level_set(:)))
          norm(:) = SIGN(1.0_pr,normal_vec(:,i))
          !f_level_set(:) = f_level_set(:) +  0.5_pr*(dvBD(i, :, i)*(norm(:) + ABS(norm(:))) - dvFD(i, :, i)*(norm(:) - ABS(norm(:))))*ls_precond(:)
          f_level_set(:) = f_level_set(:) +  0.5_pr*((u_level_set(:)*dvFD(i, :, i) + (1.0_pr - u_level_set(:))*dvBD(i,:,i))*(norm(:) + ABS(norm(:))) &
               - (u_level_set(:)*dvBD(i, :, i) + (1.0_pr - u_level_set(:))*dvFD(i,:,i))*(norm(:) - ABS(norm(:))))*ls_precond(:)
          
       END DO
    END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !! 5- This is low order difffusion term for the homogenous diffusion term only
    !--Low order Diffusion
    IF(LS_C_LOCAL .EQ. 1) THEN

       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       visc_sens = 1.0_pr
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       
       IF (LS_visc_sensor) THEN
       !! Calculate the new form of sensor:
          visc_sens = 0.0_pr
          CALL c_diff_fast(normal_vec(:,1:dim), dv, d2v, j_lev, nwlt, meth_central, 10, dim, 1, dim)
          DO i=1,dim
             visc_sens = visc_sens + SUM(dv(i,:,1:dim)**2,DIM=2)
          END DO
          visc_sens = 1000.0_pr*visc_sens*LS_delta**3
       END IF
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       
       DO i=1,dim
          vTemp(1:nwlt,i) = visc_sens + REAL(LS_A_local,pr)*(LS_hom_diff_scl*scl_fact(:) - 1.0_pr)
       END DO

       CALL shift_by_LS(vTemp, v_for, nwlt, 1)
       v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
       !v_for(1:nwlt,1:dim) = (vTemp(1:nwlt,1:dim) + v_for(1:nwlt,1:dim))/2.0_pr
       CALL shift_by_LS(vTemp, v_back, nwlt, -1)
       v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)
       !v_for(1:nwlt,1:dim) = (vTemp(1:nwlt,1:dim) + v_for(1:nwlt,1:dim))/2.0_pr

       CALL c_diff_fast(u_level_set(:), duBD, d2u_dummy, j_lev, nwlt, meth_backward_low, 10, 1, 1, 1)
       CALL c_diff_fast(u_level_set(:), duFD, d2u_dummy, j_lev, nwlt, meth_forward_low, 10, 1, 1, 1)

       d2u = 0.0_pr
       
       !--Go through all Boundary points that are specified
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             DO i = 1, dim
                d2u(iloc(1:nloc),i) = d2u(iloc(1:nloc),i) +  LS_delta * (1.0_pr-ABS( REAL(face(i),pr)))*& 
                                      (v_for(iloc(1:nloc),i)*duFD(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(iloc(1:nloc),i))
             END DO
          END IF
       END DO
       f_level_set(:) = f_level_set(:) + SUM(d2u(:,1:dim),DIM=2)*ls_precond(:)

    END IF !! for low order method in Homo. diffusion term

!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Upwindding routine %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% !!
!!   CALL c_diff_fast(brink_var(:,1:2*dim), du_diff(1:2*dim, :, :), d2u_brink(1:2*dim, :, :), j_lev, ng, meth_central, 01, 2*dim, 1, 2*dim)
!!       IF(.NOT. meth_vect_diff ) THEN
!!          CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffBD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_backward, 10, n_deriv, 1, n_deriv)
!!          CALL c_diff_fast(u_diff(:,1:n_deriv), du_diffFD(1:n_deriv, :, :), d2u_diff(1:n_deriv, :, :), j_lev, ng, meth_forward,  10, n_deriv, 1, n_deriv)
!!       ELSE
!!          meth_vector(1) = meth_backward
!!          meth_vector(2) = meth_forward
!!          uh_vector(1:ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
!!         uh_vector(ng+1:2*ng,1:n_deriv) = u_diff(1:ng,1:n_deriv)
!!          CALL c_diff_fast_vector(uh_vector(:,1:n_deriv), du_vector(1:n_deriv, :, :), d2u_vector(1:n_deriv, :, :), j_lev, 2*ng, 2 ,meth_vector, 10, n_deriv, 1, n_deriv)
!!          du_diffBD(1:n_deriv,:,:) = du_vector(1:n_deriv,1:ng,:)
!!          du_diffFD(1:n_deriv,:,:) = du_vector(1:n_deriv,1+ng:2*ng,:)
!!       END IF
!!       IF(no_slip) THEN  !verify that tangential derivatives are zero
!!          du_diffBD((ne+1):(ne+dim),:,:) = 0.0_pr
!!          du_diffFD((ne+1):(ne+dim),:,:) = 0.0_pr
!!          du_diffBD((ne+1)+prev_shift:(ne+dim)+prev_shift,:,:) = 0.0_pr
!!          du_diffFD((ne+1)+prev_shift:(ne+dim)+prev_shift,:,:) = 0.0_pr
!!       END IF

       !PRINT *, 'duFD_drho:', MINVAL(du_diffFD(neng,:,1)*penal), MAXVAL(du_diffFD(neng,:,1)*penal)
       !PRINT *, 'duBD_drho:', MINVAL(du_diffBD(neng,:,1)*penal), MAXVAL(du_diffBD(neng,:,1)*penal)


       !Set normal derivatives upwind
!!       DO j = 1,n_deriv
!!          dudn(j,:) = 0.5_pr*SUM( du_diffBD(j, :, :)*(norm(:,:) + ABS(norm(:,:))) + du_diffFD(j, :, :)*(norm(:,:) - ABS(norm(:,:))) ,DIM=2)
!!       END DO

!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  END FUNCTION f_level_set

  
  FUNCTION level_set_correction_rhs(u_level_set,LS_A_local, LS_B_local, LS_C_local)
    USE parallel
    USE wlt_trns_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT(IN) :: u_level_set
    REAL (pr), DIMENSION (nwlt) :: level_set_correction_rhs
    INTEGER, INTENT(IN) :: LS_A_local, LS_B_local, LS_C_local
    
    REAL (pr), DIMENSION (nwlt) :: u_tar,ls_precond
    REAL (pr), DIMENSION (nwlt) :: scl_fact, scl_fact2, f_local, f_local_star, u_level_set_star
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    REAL (pr), DIMENSION (nwlt, dim) :: du, d2u

    REAL (pr) :: dtau, hmin, eta_frac
    INTEGER :: i,j, sudo_int,idim
    INTEGER :: meth_central,meth_backward,meth_forward
    INTEGER :: k,j_df, wlt_type, face_type
    !Derivatives
    meth_central  = HIGH_ORDER + BIASING_NONE
    meth_backward = HIGH_ORDER + BIASING_BACKWARD
    meth_forward  = HIGH_ORDER + BIASING_FORWARD   

    !! calculates the LS_delta
    !CALL get_all_local_h (h_arr)
    !LS_delta = MINVAL(h_arr)
    !CALL parallel_global_sum( REALMINVAL=LS_delta )
    LS_delta = LS_gamma*MINVAL(h(1,1:dim))
    LS_delta = LS_delta/2**(j_mx - 1)
    
    CALL parallel_global_sum( REALMINVAL=LS_delta )
           
    IF(ALLOCATED(normal_vec)) DEALLOCATE(normal_vec)
    ALLOCATE(normal_vec(nwlt,1:dim))
    
    CALL c_diff_fast(u_level_set, du, d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)

    scl_fact(:) = SQRT(LS_delta**2*SUM(du(:,1:dim)**2,DIM=2)+LS_alpha**2*EXP(-LS_beta*LS_delta**2*SUM(du(:,1:dim)**2,DIM=2)))

    DO idim=1,dim
       normal_vec(:,idim)= LS_delta*du(:,idim) / scl_fact(:)
    END DO

    !! USE of a variable
    scl_fact(:) = 1.0_pr - SUM(normal_vec(:,1:dim)**2,DIM=2)

    Level_set_correction_rhs = f_level_set(u_level_set, scl_fact,LS_A_local, LS_B_local, LS_C_local)

      
  END FUNCTION Level_set_correction_rhs
  
  SUBROUTINE shift_by_LS (phiFlux, newPhi, n, dir) !--Maintain Monotonicity
    IMPLICIT NONE
    INTEGER, INTENT (IN)  :: n, dir
    REAL (pr), DIMENSION (n, dim), INTENT (IN) :: phiFlux
    REAL (pr), DIMENSION (n, dim), INTENT (OUT) :: newPhi
    REAL (pr), DIMENSION (n,dim) :: du, d2u
    INTEGER :: i
    REAL (pr), DIMENSION(dim,n) :: h_arr

    CALL get_all_local_h (h_arr)

    ! Shift in positive direction
    IF ( dir == 1) THEN
       DO i=1,dim
          CALL c_diff_fast(phiFlux(:,i), du(:,:), d2u(:,:), j_lev, n, 4, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE. )
          newPhi(:,i) = phiFlux(:,i) + h_arr(i,:)*du(:,i)
       END DO
    ELSE IF ( dir == -1 ) THEN
       DO i=1,dim
          CALL c_diff_fast(phiFlux(:,i), du(:,:), d2u(:,:), j_lev, n, 2, 10, 1, 1, 1, FORCE_RECTILINEAR=.TRUE. )
          newPhi(:,i) = phiFlux(:,i) - h_arr(i,:)*du(:,i)
       END DO
    ELSE
       newPhi = phiFlux
    END IF

  END SUBROUTINE shift_by_LS
  
END MODULE Level_Set
