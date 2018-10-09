MODULE disturbance_func
  USE precision
  USE wlt_trns_vars
  USE wlt_vars
  USE util_vars
  USE pde
  USE sizes 
  USE input_file_reader
#ifdef CYLINDRICAL
  USE equations_comp_cyl
  USE compressible_mean_vars_cyl
#else
  USE equations_compressible
  USE compressible_mean_vars 
#endif

  IMPLICIT NONE

!!! ************* Manual for disturbance_func ********* !!!
!! To use this module properly you need to:
!! 1- Define a subroutine in user_case like "SUBROUTINE user_disturbance_target()" to define u_target = <u> + u'.
!!    Note that u_target are primitive variables, i.e. rho, u_i, T (and turbulent equation varibales if applicable).

!! 2- Add the following to the user_rhs:    
!!    IF (use_disturbance_band) THEN
!!       CALL disturbance_band_calc_rhs(u_integrated)
!!       CALL disturbance_band_func(user_rhs,0)
!!    END IF
 
!! 3- Add the following to the user_drhs: 
!!  IF (use_disturbance_band) THEN
!!       CALL disturbance_band_calc_Drhs(u_p, u_prev)
!!       CALL disturbance_band_func(user_Drhs,1)
!!    END IF

!! 4- Add the following to the user_drhs_diag:   
!!    IF (use_disturbance_band)  THEN
!!       CALL disturbance_band_calc_Drhs_diag(u_prev)
!!       CALL disturbance_band_func(user_Drhs_diag,2)
!!    END IF

!! 5- Add the following to the user_pre_process 
!! IF (use_disturbance_band) THEN
!!   CALL disturbance_band_setup()
!!   CALL user_disturbance_target()
!! END IF

!! 6- Define the followings in the user inpute file (.inp)
!! use_disturbance_band = T   #to use or F not to use disturbance function
!! sigma_sq = 0.1 # controls the width of the perturbation function --> The default function is a Gaussian 
!! pert_center = 25.0 # perturbation location

!!! ************* ********* ********* !!!

  !! THESE variables are for distrubance band function

  PUBLIC :: disturbance_band_setup, &
            disturbance_band_func, &  
            disturbance_band_calc_rhs, & 
            disturbance_band_calc_Drhs, &
            disturbance_band_calc_Drhs_diag

  REAL (pr), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: u_target
  REAL (pr), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: disturbance_band_rhs, disturbance_band_Drhs, disturbance_band_Drhs_diag

  REAL (pr), DIMENSION(:,:), ALLOCATABLE, PRIVATE :: disturbance_band_source
  REAL (pr), DIMENSION(:), ALLOCATABLE, PRIVATE :: pert_zone

  LOGICAL, PUBLIC ::  use_disturbance_band = .FALSE.
  REAL (pr) :: sigma_sq = 0.159155_pr,pert_center = 25.0_pr
 
CONTAINS

SUBROUTINE disturbance_band_setup()
     USE variable_mapping
     USE sizes
     IMPLICIT NONE

     IF ( use_disturbance_band ) THEN
  	IF( ALLOCATED(disturbance_band_source) ) DEALLOCATE( disturbance_band_source )
        ALLOCATE( disturbance_band_source(nwlt,n_integrated) )
        disturbance_band_source = 0.0_pr 

     IF( ALLOCATED(disturbance_band_rhs) ) DEALLOCATE( disturbance_band_rhs )
        ALLOCATE( disturbance_band_rhs(nwlt,n_integrated) )
        disturbance_band_rhs = 0.0_pr 

     IF( ALLOCATED(disturbance_band_Drhs) ) DEALLOCATE( disturbance_band_Drhs )
        ALLOCATE( disturbance_band_Drhs(nwlt,n_integrated) )
        disturbance_band_Drhs = 0.0_pr 

     IF( ALLOCATED(disturbance_band_Drhs_diag) ) DEALLOCATE( disturbance_band_Drhs_diag )
        ALLOCATE( disturbance_band_Drhs_diag(nwlt,n_integrated) )
        disturbance_band_Drhs_diag = 0.0_pr 

     IF( ALLOCATED(u_target) ) DEALLOCATE( u_target )
        ALLOCATE( u_target(nwlt,n_integrated) )
        u_target = 0.0_pr

     IF( ALLOCATED(pert_zone) ) DEALLOCATE( pert_zone )
        ALLOCATE( pert_zone(nwlt) )
        pert_zone = 0.0_pr

     END IF

  END SUBROUTINE disturbance_band_setup


SUBROUTINE  disturbance_read_input()
    USE input_file_reader
    USE error_handling
    IMPLICIT NONE
    INTEGER :: idim, shift

    use_disturbance_band = .FALSE.
    call input_logical ('use_disturbance_band',use_disturbance_band,'default', 'use_disturbance_band: perturb the flow at inflow' )

    call input_real ('sigma_sq',sigma_sq,'default', 'In Gaussian function this is the square of sigma which controls the width of perturbation zone' )

    call input_real ('pert_center',pert_center,'default', 'In Gaussian function this is the X(streamwise) location where disturbance is added to the flow' )


END SUBROUTINE  disturbance_read_input


  SUBROUTINE disturbance_band_func(tmp_loc,id)
  USE variable_mapping
  USE sizes
  USE util_vars 
  USE wlt_vars
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt*n_integrated), INTENT(INOUT) :: tmp_loc ! could be rhs, Drhs, Drhs_diag
  INTEGER, INTENT(IN) :: id !! id=0 for rhs, id=1 for Drhs, and id=2 for Drhs_diag
  REAL (pr), PARAMETER :: PI = 3.14159265358979323846
  INTEGER :: ie,shift

  !! User deinfed Perturbation zone defined as following:
  pert_zone(1:nwlt) = 1.0_pr/SQRT(2.0_pr*PI*sigma_sq)*EXP(-(x(1:nwlt,1)- pert_center)**2/2.0_pr/sigma_sq)

  SELECT CASE (id)
     CASE (0)
        disturbance_band_source(1:nwlt,1:n_integrated) = disturbance_band_rhs(1:nwlt,1:n_integrated)
     CASE (1)
        disturbance_band_source(1:nwlt,1:n_integrated) = disturbance_band_Drhs(1:nwlt,1:n_integrated) 
     CASE (2)
        disturbance_band_source(1:nwlt,1:n_integrated) = disturbance_band_Drhs_diag(1:nwlt,1:n_integrated)
  END SELECT

  DO ie=1, n_integrated
     shift = (ie-1)*nwlt
        tmp_loc(shift+1:shift+nwlt) = tmp_loc(shift+1:shift+nwlt) +  pert_zone(1:nwlt) * disturbance_band_source(1:nwlt,ie)  
  END DO

  END SUBROUTINE disturbance_band_func


  SUBROUTINE disturbance_band_calc_rhs(u_loc)
  USE variable_mapping
  USE sizes
  USE util_vars 
  USE wlt_vars
  USE wlt_trns_mod
  
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_loc
  REAL (pr), DIMENSION (nwlt) :: press,temp
  INTEGER :: idim,ii

  ! ============= SANITY CHECKS =======================================
  IF(Nspec > 1) THEN
     IF (par_rank.EQ.0) PRINT*,'ERROR: the disturbance force module is not set up for multiple species, requires modification'
     STOP
  END IF 
  !===================================================================

  press(:) = (u_loc(:,n_eng)-0.5_pr*SUM(u_loc(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_loc(:,n_den))/(1.0_pr/(gamm(1) - 1.0_pr))/F_compress  !pressure
 
  temp(:) = press(:)/u_loc(:,n_den)  !Temperature

  disturbance_band_rhs(:,:) = 0.0_pr

 !! *** Set the goal first *** !!

  !! ATTENSION THIS IS BASED ON MEANFLOW IN x-DIRECTION

  !! Density
  disturbance_band_rhs(1:nwlt,n_den) = u_target(:,n_den)*u_target(:,n_mom(1))

  !! Momentum
  DO ii=1,dim
     disturbance_band_rhs(1:nwlt,n_mom(ii)) = disturbance_band_rhs(1:nwlt,n_den)*u_target(:,n_mom(ii))   
  END DO
    
  !! Energy
  disturbance_band_rhs(1:nwlt,n_eng) = disturbance_band_rhs(1:nwlt,n_den)*u_target(:,n_eng)*F_compress/(gamm(1) - 1.0_pr)

  !! *** goal minus the inst. part *** !!
  disturbance_band_rhs(1:nwlt,n_den) = disturbance_band_rhs(1:nwlt,n_den) - u_loc(:,n_mom(1)) 

  DO ii=1,dim
     disturbance_band_rhs(1:nwlt,n_mom(ii)) = disturbance_band_rhs(1:nwlt,n_mom(ii)) - u_loc(:,n_mom(1))*u_loc(:,n_mom(ii))/u_loc(:,n_den) 
  END DO
  
  disturbance_band_rhs(1:nwlt,n_eng) = disturbance_band_rhs(1:nwlt,n_eng) - u_loc(:,n_mom(1))*temp(:)*F_compress/(gamm(1) - 1.0_pr)

  !! *** Kinetic terms for energy Eq. *** !!
  disturbance_band_rhs(1:nwlt,n_eng) = disturbance_band_rhs(1:nwlt,n_eng) & 
                                        + SUM(u_loc(:,n_mom(1):n_mom(dim))*disturbance_band_rhs(1:nwlt,n_mom(1):n_mom(dim)),DIM=2)/u_loc(:,n_den) &
                                        - SUM(u_loc(:,n_mom(1):n_mom(dim))**2,DIM=2)*disturbance_band_rhs(1:nwlt,n_den)/u_loc(:,n_den)**2/2.0_pr

  END SUBROUTINE disturbance_band_calc_rhs 

  SUBROUTINE disturbance_band_calc_Drhs(u_p, u_prev)
  USE variable_mapping
  USE sizes
  USE util_vars 
  USE wlt_vars
  USE wlt_trns_mod
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_p,u_prev

  REAL (pr), DIMENSION (nwlt) :: p,p_prev,temp,temp_prev
  REAL (pr), DIMENSION (nwlt,dim) :: vel,vel_prev
  REAL (pr), DIMENSION (nwlt,dim+1) :: rhs_prev
  INTEGER :: idim  	

  !! Density
  rhs_prev(1:nwlt,n_den) = u_target(:,n_den)*u_target(:,n_mom(1))
  !! U mom
  !rhs_prev(1:nwlt,n_mom(1)) = rhs_prev(1:nwlt,n_den)*u_target(:,n_mom(1))  
  !! V mom
  !rhs_prev(1:nwlt,n_mom(2)) = rhs_prev(1:nwlt,n_den)*u_target(:,n_mom(2))

  DO idim=1,dim
     rhs_prev(1:nwlt,n_mom(idim)) = rhs_prev(1:nwlt,n_den)*u_target(:,n_mom(idim))
  END DO

!! *** goal minus the inst. part *** !!
  rhs_prev(1:nwlt,n_den) = rhs_prev(1:nwlt,n_den) - u_prev(:,n_mom(1)) 

  DO idim=1,dim
     rhs_prev(1:nwlt,n_mom(idim)) = rhs_prev(1:nwlt,n_mom(idim)) - u_prev(:,n_mom(1))*u_prev(:,n_mom(idim))/u_prev(:,n_den)  
  END DO


  p_prev(:) = (u_prev(:,n_eng) - 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den))/(1.0_pr/(gamm(1)-1.0_pr)) / F_compress  !pressure

  p(:) = (u_p(:,n_eng) + 0.5_pr*SUM(u_prev(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_prev(:,n_den)**2*u_p(:,n_den) - SUM(u_prev(:,n_mom(1):n_mom(dim))*u_p(:,n_mom(1):n_mom(dim)),DIM=2)/u_prev(:,n_den)) /  &
         (1.0_pr/(gamm(1)-1.0_pr) ) / F_compress

  temp_prev(:) = p_prev(:)/u_prev(:,n_den)  !Temperature
    
  temp(:) = (p(:) - p_prev(:)*(u_p(:,n_den)/u_prev(:,n_den)))/u_prev(:,n_den)  !Temperature


  DO idim=1,dim      
     vel_prev(:,idim) = u_prev(:,n_mom(idim))/u_prev(:,n_den)
     vel(:,idim) = 1.0_pr/u_prev(:,n_den)*(u_p(:,n_mom(idim)) - vel_prev(:,idim)*u_p(:,n_den))
  END DO

  disturbance_band_Drhs(nwlt,:) = 0.0_pr

  !! Start the DRHS terms

  disturbance_band_Drhs(1:nwlt,n_den) = - u_p(:,n_mom(1)) 

  DO idim=1,dim
     disturbance_band_Drhs(1:nwlt,n_mom(idim)) = - vel_prev(:,1)*u_p(:,n_mom(idim)) - vel(:,1)*u_prev(:,n_mom(idim))     
  END DO

  !! Temperature terms
  disturbance_band_Drhs(1:nwlt,n_eng) = - F_compress/(gamm(1) - 1.0_pr)*(temp_prev(:)*u_p(:,n_mom(1)) + u_prev(:,n_mom(1))*temp(:))

  !! Kinetic Terms
  disturbance_band_Drhs(1:nwlt,n_eng) = disturbance_band_Drhs(1:nwlt,n_eng) & 
                                      + SUM(vel_prev(:,1:dim)*disturbance_band_Drhs(1:nwlt,n_mom(1:dim)),DIM=2) &
                                      + SUM(rhs_prev(1:nwlt,n_mom(1:dim))*vel(:,1:dim),DIM=2) &
                                      - disturbance_band_Drhs(1:nwlt,n_den)/2.0_pr*SUM(vel_prev(:,1:dim)**2,DIM=2) &
                                      - rhs_prev(1:nwlt,n_den)*SUM(vel_prev(:,1:dim)*vel(:,1:dim),DIM=2)
 
  END SUBROUTINE disturbance_band_calc_Drhs 

  SUBROUTINE disturbance_band_calc_Drhs_diag( u_prev)
  USE variable_mapping
  USE sizes
  USE util_vars 
  USE wlt_vars
  USE wlt_trns_mod
  IMPLICIT NONE
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT(IN) :: u_prev
  INTEGER :: ii
 
  disturbance_band_Drhs_diag(:,:) = 0.0_pr

  !! Start the DRHS_diag terms
  !! Density
  disturbance_band_Drhs_diag(1:nwlt,n_den) = - u_prev(:,n_mom(1))/u_prev(:,n_den)
  !! Momentum terms
  DO ii=1,dim
     disturbance_band_Drhs_diag(1:nwlt,n_mom(ii)) = - u_prev(:,n_mom(1))/u_prev(:,n_den)
  END DO
  !! FIX the U mom term
  disturbance_band_Drhs_diag(1:nwlt,n_mom(1)) = disturbance_band_Drhs_diag(1:nwlt,n_mom(1)) - u_prev(:,n_mom(1))/u_prev(:,n_den)
  
  !! Energy
  disturbance_band_Drhs_diag(1:nwlt,n_eng) = - u_prev(:,n_mom(1))/u_prev(:,n_den)

  END SUBROUTINE disturbance_band_calc_Drhs_diag

END MODULE disturbance_func
