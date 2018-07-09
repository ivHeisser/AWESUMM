! This module provides Stabilized Conservative Level Set (SCLS) methodology.
!-- By Navid 1.7.2016.
!-- Completed for public use on Jan.10.2017. Enjoy! :)
MODULE Level_Set
  USE precision
  USE parallel
  USE wlt_vars
  USE sizes
  USE wlt_trns_util_mod
  USE vector_util_mod
  USE variable_mapping

  PRIVATE

  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: normal_vec
  REAL (pr), PUBLIC :: LS_eps   !Geometry information
  REAL (pr), PUBLIC :: LS_A, LS_B, LS_C, dtauprint
  REAL (pr) :: LS_delta, LS_CFL, LS_alph
  INTEGER, PUBLIC :: N_corr_steps, N_corr_steps_init  !Number of correction steps

  PUBLIC :: level_set_correction, level_set_input



CONTAINS

  SUBROUTINE level_set_input
    USE input_file_reader
    IMPLICIT NONE

    call input_real ('LS_delta',LS_delta,'stop',' delta: used in the additional variable')

    call input_real ('LS_A',LS_A,'stop',' LS_A: used in the')

    call input_real ('LS_B',LS_B,'stop',' LS_B: used in the')

    call input_real ('LS_C',LS_C,'stop',' LS_C: used in the')

    call input_real ('LS_CFL',LS_CFL,'stop',' LS_CFL')

    LS_alph = 1.0E-3_pr
    call input_real ('LS_alph',LS_alph,'default',' LS_alph')

    call input_integer ('N_corr_steps',N_corr_steps,'stop',' N_corr_steps: Number of correction steps')

    N_corr_steps_init = N_corr_steps
    call input_integer ('N_corr_steps_init',N_corr_steps_init,'default',' N_corr_steps_init: Number of correction steps in initial condition')

  END SUBROUTINE level_set_input
  SUBROUTINE level_set_correction(u_level_set, LS_steps, LS_A_local, LS_B_local, LS_C_local,u_normals)
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT(inout) :: u_level_set
    REAL (pr), DIMENSION (nwlt,dim), INTENT(OUT) :: u_normals
    REAL (pr), DIMENSION (nwlt) :: u_tar
    REAL (pr), DIMENSION (nwlt) :: scl_fact, scl_fact2, f_local, f_local_star, u_level_set_star
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    REAL (pr), DIMENSION (nwlt, dim) :: du, d2u

    REAL (pr), INTENT(in) :: LS_A_local, LS_B_local, LS_C_local
    INTEGER, INTENT(in) :: LS_steps

    REAL (pr) :: dtau, hmin, eta_frac
    INTEGER :: i, meth_central, j, Nwlt_intrnl, sudo_int

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE
    Nwlt_intrnl = Nwlt_lev(j_lev,0)

!!  LS_eps =LS_delta*MINVAL(h(1,1:dim))/2.0_pr**(j_mx-1) !! Why do we choose this for epsilon? LS_delta*H/2^2(Jmax-1)

    CALL get_all_local_h (h_arr)
    LS_eps =LS_delta*MINVAL(h_arr(1:dim,1:nwlt)) !!

    PRINT*, 'delta = ', LS_eps    

    IF(ALLOCATED(normal_vec) .AND. size(normal_vec,DIM=1) /= nwlt)  DEALLOCATE(normal_vec)
    IF(.NOT.ALLOCATED(normal_vec)) ALLOCATE(normal_vec(nwlt,1:dim))
    
    CALL c_diff_fast(u_level_set, du, d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)

    scl_fact = SQRT(LS_eps**2*SUM(du(:,1:dim)**2,DIM=2)+LS_alph**2*exp(-10.0_pr*LS_eps**2*SUM(du(:,1:dim)**2,DIM=2)))

    DO i=1,dim
       normal_vec(:,i)= LS_eps*du(:,i) / scl_fact(:)  
    END DO
    u_normals(:,1) = normal_vec(:,1)
    IF(dim .GE. 2) u_normals(:,2) = normal_vec(:,2)
    IF(dim .GE. 3) u_normals(:,3) = normal_vec(:,3)

    scl_fact = 1.0_pr-SUM(normal_vec(:,1:dim)**2,DIM=2)

    u_tar(:) = 0.5_pr*(1.0_pr+sign(1.0_pr, u_level_set(:)-0.5_pr))

    !LS_CFL=min(LS_CFL,1.0_pr/(1.0_pr+6.0_pr*LS_delta))
    dtau = LS_CFL*LS_eps
    dtauprint=dtau
    eta_frac=  0.0_pr !LS_CFL

    IF(par_rank == 0) then
!!$       print*,'!--Level Set Parameters'    
!!$       print*,'dx         =', MINVAL(h(:,:))    
!!$       print*,'j_lev      =', j_lev
!!$       print*,'LS_eps     =', LS_eps
!!$       print*,'eta_LS     =', dtau/eta_frac 
!!$       print*,'dtau       =', dtau 
!!$       print*,'pseudo CFL =', LS_CFL
!!$       print*,'!---'  
    END IF

    u_level_set(Nwlt_intrnl+1:Nwlt) = 0.0_pr
    DO j=1,LS_steps

       ! hmin = MINVAL(h_arr(1:dim,:))
       ! CALL parallel_global_sum( REALMINVAL=hmin )

       !--Pseudo time integration method
       sudo_int=1
       IF (sudo_int==1) THEN

          !Explicit Euler
	  !! Calls the levelset function
          f_local = f_level_set(u_level_set, scl_fact, LS_A_local, LS_B_local, LS_C_local)
          
	  !! MOhamad: what is the second term on the next line of this? Scl_fact2 is never defined
	  !u_level_set(1:Nwlt_intrnl) =  u_level_set(1:Nwlt_intrnl) + (dtau*f_local(1:Nwlt_intrnl) &
          !     -eta_frac*scl_fact2(1:Nwlt_intrnl)*(u_level_set(1:Nwlt_intrnl)-u_tar(1:Nwlt_intrnl)) )/(1.0_pr+eta_frac*scl_fact2(1:Nwlt_intrnl))

          u_level_set(:) =  u_level_set(:) + dtau*f_local(:) 

       ELSE IF (sudo_int==2) THEN
          ! TVD Runge-Kutta scheme
          f_local = f_level_set(u_level_set, scl_fact, LS_A_local, LS_B_local, LS_C_local)
          u_level_set_star(1:Nwlt_intrnl) =  u_level_set(1:Nwlt_intrnl) + (dtau*f_local(1:Nwlt_intrnl) )
          f_local_star = f_level_set(u_level_set_star, scl_fact, LS_A_local, LS_B_local, LS_C_local)
          u_level_set(1:Nwlt_intrnl) =  u_level_set(1:Nwlt_intrnl) + (dtau/2.0_pr*(f_local(1:Nwlt_intrnl)+ f_local_star(1:Nwlt_intrnl)))
       END IF

    END DO

  END SUBROUTINE Level_set_correction

  FUNCTION f_level_set(u_level_set, scl_fact, LS_A_local, LS_B_local, LS_C_local)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt), INTENT(in) :: u_level_set
    REAL (pr), DIMENSION (nwlt), INTENT(in) :: scl_fact
    REAL (pr), DIMENSION (nwlt) :: f_level_set
    REAL (pr), DIMENSION (dim,nwlt,dim) :: dv, d2v
    REAL (pr), DIMENSION (nwlt,dim) :: du, d2u, v_back, v_for, vTemp, duFD, duBD, d2u_dummy
    REAL (pr), INTENT(in) :: LS_A_local, LS_B_local, LS_C_local

    INTEGER :: i, meth_central, nloc,face_type,ie, meth_backward, meth_forward  , shift
    INTEGER, DIMENSION (0:dim) :: i_p_face
    INTEGER, DIMENSION (nwlt) :: iloc
    INTEGER, DIMENSION (dim) :: face

    meth_backward = low_ORDER + BIASING_BACKWARD
    meth_forward  = low_ORDER + BIASING_FORWARD

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE

    !! 1- Calculate the CENTRAL derivative of Phi
    CALL c_diff_fast(u_level_set(:), du, d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)

    !! 2- Add the convective part (first term) + Interface zone diffusion (second term)  {in SCLS paper LS_eps is delta = gamma*h}
    f_level_set(:)= -u_level_set(:)*(1.0_pr-u_level_set(:)) + LS_A_local* LS_eps*SUM(du(:,1:dim)*normal_vec(:,1:dim),DIM=2)

    !! 3- Multiply the normal vector by the first and second term + Homogenous diffusion (LS_C* ... ) + third term in level set equation (high order method) 
    DO i=1,dim
       !--Conservative
       d2u(:,i)= f_level_set(:) * normal_vec(:,i) +  LS_C_local* LS_eps * du(:,i)  + (LS_B_local * scl_fact(:) + LS_C_local)* LS_eps * du(:,i)
    END DO

    !! 4- Take the derivative of the flux, central again.
    CALL c_diff_fast(d2u(:,1:dim), dv, d2v, j_lev, nwlt, meth_central, 10, dim, 1, dim)

    f_level_set = dv(1,:,1)
    DO i = 2, dim
       f_level_set(:) = f_level_set(:) + dv(i,:,i)
    END DO

    !! 5- This is low order difffusion term for the third term only.

    !--Low order Diffusion
    IF(LS_B_LOCAL .EQ. 0) THEN

       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       DO i=1,dim
          vTemp(1:nwlt,i) = scl_fact
       END DO

       CALL shift_by(vTemp, v_for, nwlt, 1)
       v_for(1:nwlt,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, nwlt, -1)
       v_back(1:nwlt,1:dim) = MAX(vTemp, v_back)

       CALL c_diff_fast(u_level_set(:), duBD, d2u_dummy, j_lev, nwlt, meth_backward, 10, 1, 1, 1)
       CALL c_diff_fast(u_level_set(:), duFD, d2u_dummy, j_lev, nwlt, meth_forward, 10, 1, 1, 1)

       d2u = 0.0_pr
       DO ie = 1, 1 
          shift = nwlt*(ie-1)
          !--Go through all Boundary points that are specified
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   d2u(iloc(1:nloc),i) = d2u(iloc(1:nloc),i) +  LS_eps * (1.0_pr-ABS( REAL(face(i),pr)))*& 
                        (v_for(iloc(1:nloc),i)*duFD(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duBD(iloc(1:nloc),i))
                END DO
             END IF
          END DO
       END DO
       f_level_set(:) = f_level_set(:) + SUM(d2u(:,1:dim),DIM=2)

    END IF




!! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Unwindding routine %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% !!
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

  SUBROUTINE shift_by (phiFlux, newPhi, n, dir) !--Maintain Monotonicity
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

  END SUBROUTINE shift_by
  
END MODULE Level_Set
