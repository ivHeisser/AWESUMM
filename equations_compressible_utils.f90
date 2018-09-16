! Utility functions for compressible flow cases.
! This library contains common functionality that is useful for
!   a variety of Navier-Stokes and Euler sims
! This module contains functions that work for any substance property

MODULE equations_compressible_utils
  USE precision
  USE equations_compressible_vars
  USE util_mod
  USE parallel
  USE error_handling
  USE print_array
  IMPLICIT NONE

  PUBLIC :: &
    add_smooth_noise, &   ! Add gaussian perturbations at random locations to a field
    calc_nondim_sutherland_visc, &
    set_body_force, &
    set_thermo_props, &
    set_dynamic_viscosity, &
    set_conductivity, &
    set_diffusivity, &
    set_sigma, &
    calc_YAll, &
    fraction_avg1, &
    fraction_avg2, &
    fraction_avg3, &
    Read_species, &
    sort_properties, &
    Define_dimensionless_vars, &
    Print_dimensionless, &
    MIN_ARR, &
    renormalize_Array, &
    L2_norm, &
    Random_center
CONTAINS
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
    USE parallel
    USE sizes
    USE util_vars
    USE wlt_vars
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

  ! Helper function to calculate the nondimensionalized sutherland viscosity coefficient
  PURE FUNCTION calc_nondim_sutherland_visc( Temp, nlocal, s_const )
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT(IN)                           :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT (IN)    :: Temp
    REAL (pr), INTENT (IN)                        :: s_const
    REAL (pr), DIMENSION(nlocal) :: calc_nondim_sutherland_visc

    calc_nondim_sutherland_visc(:) = (1.0_pr+s_const)/(Temp +s_const)*(Temp)**(1.5_pr)

  END FUNCTION calc_nondim_sutherland_visc


  ! Accessor to set the body force coefficient
  SUBROUTINE set_body_force( coeff, species, direction )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species, direction
    REAL (pr), INTENT(IN) :: coeff

    IF ( species .LE. Nspec .AND. direction .LE. dim  ) THEN
       gr_in( species + Nspec * (direction-1) ) = coeff
    ELSE
      CALL error("out of bounds setting of body force coeff")
    END IF

  END SUBROUTINE set_body_force

  ! Accessor to set the thermodynamic properties
  SUBROUTINE set_thermo_props( cp_loc, R_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: cp_loc, R_loc

    IF ( species .LE. Nspec ) THEN
       cp_in( species ) = cp_loc
       R_in( species ) = R_loc
       cv_in(species) = cp_loc - R_loc

       ! ERIC: are these consistency checks valid?
       !IF( ABS( gamm(species) - cp_in(species)/(cv_in(species)) ) .GT. 1.0e-12_pr ) CALL error("Nondimensionalized thermo properties not consistent")
    ELSE
      CALL error("out of bounds setting of thermo_props")
    END IF
  END SUBROUTINE set_thermo_props

  ! Accessor to set the dynamic viscosity
  SUBROUTINE set_dynamic_viscosity( mu_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: mu_loc
    IF ( species .LE. Nspec ) THEN
       mu_in( species ) = mu_loc
       IF(mu_in(species) .LE. 0.0_pr ) CALL error("Dynamic viscosity must be >= 0")
    ELSE
      CALL error("out of bounds setting of mu")
    END IF
  END SUBROUTINE set_dynamic_viscosity

  ! Accessor to set the conductivity
  SUBROUTINE set_conductivity( kappa_loc, species )
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: kappa_loc
    IF ( species .LE. Nspec ) THEN
       kk_in( species ) = kappa_loc
       IF(kk_in(species) .LE. 0.0_pr ) CALL error("Conductivity must be >= 0")
    ELSE
      CALL error("out of bounds setting of kappa")
    END IF
  END SUBROUTINE set_conductivity

  ! Accessor to set the diffusivity
  SUBROUTINE set_diffusivity(diff_loc, species)
    USE error_handling
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: diff_loc
    IF ( species .LE. Nspec ) THEN
       bD_in( species ) = diff_loc
       IF(bD_in(species) .LE. 0.0_pr ) CALL error("Diffusivity must be >= 0")
    ELSE
      CALL error("out of bounds setting of diffusivity")
    END IF
  END SUBROUTINE set_diffusivity

  ! Accessor to set the sigma: surface tension
  SUBROUTINE set_sigma(sigma_loc, species)
    USE error_handling
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: species
    REAL (pr), INTENT(IN) :: sigma_loc (1:Nspec)
    IF ( species .LE. Nspec ) THEN
      sigma(species,:) = sigma_loc(:)
      IF(ANY(sigma(species,:).LE.0.0_pr)) CALL error("Sigma: surface tension must be >= 0")
    ELSE
      CALL error("out of bounds setting of sigma: surface tension")
    END IF
  END SUBROUTINE set_sigma

  SUBROUTINE calc_YAll(u_prev, YAll, is_D, u_p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN)    :: u_prev
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN), OPTIONAL :: u_p
    LOGICAL,                           INTENT (IN), OPTIONAL :: is_D
    INTEGER                                                  :: l
    IF (NOTPRESENT(is_D)) THEN
      IF(Nspec>1) THEN
        DO l = 1,Nspecm
           YAll(:,l) = u_prev(:,n_spc(l))/u_prev(:,n_den) !Y_l = rho_i f_i/rho_whole
        END DO
        YAll(:,Nspec) = (1.0_pr-SUM(YAll(:,1:Nspecm),DIM=2))  !Y_Nspec
      ELSE
        YAll(:,Nspec) = 1.0_pr
      END IF
    ELSE
      IF (Nspec>1) THEN
        DO l=1,Nspecm
           YAll (:,l) = u_p(:,n_spc(l))/u_prev(:,n_den) - u_prev(:,n_spc(l))*u_p(:,n_den)/u_prev(:,n_den)**2
        END DO
        YAll (:,Nspec) = -SUM(YAll(:,1:Nspecm),DIM=2)  !Y'_Nspec
      ELSE
        YAll (:,Nspec) = 0.0_pr
      END IF
    END IF
  END SUBROUTINE calc_YAll

  ! Routines for species averaging. If ulocal is send then YAll will be calculated
  ! Add N_GAS_ONLY_FLAG if it is TRUE
  SUBROUTINE fraction_avg1 (avg, qty_in1, YAll, U_LOCAL, N_GAS_ONLY_FLAG, U_LOCAL_P)
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt),       INTENT (INOUT):: avg
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT):: YAll
    REAL (pr), DIMENSION (Nspec),      INTENT (IN)   :: qty_in1
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN), OPTIONAL :: U_LOCAL, U_LOCAL_P
    LOGICAL,                           INTENT (IN), OPTIONAL :: N_GAS_ONLY_FLAG
    INTEGER :: l

    IF (PRESENT(U_LOCAL))   CALL calc_YAll(U_LOCAL, YAll)
    IF (PRESENT(U_LOCAL_P)) CALL calc_YAll(U_LOCAL, YAll, is_D=.TRUE., u_p=U_LOCAL_P)

    IF (ISPRESENT(N_GAS_ONLY_FLAG)) THEN
      avg(:) = MATMUL(YAll(:,1:Ngas),qty_in1(1:Ngas))
    ELSE
      avg(:) = MATMUL(YAll,qty_in1)
    END IF
  END SUBROUTINE fraction_avg1




  SUBROUTINE fraction_avg2(avg, qty_in1, qty_in2, YAll, U_LOCAL, U_LOCAL_P)
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (Nspec),      INTENT (IN)    :: qty_in1, qty_in2
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION (nwlt,3),     INTENT (INOUT) :: avg
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN), OPTIONAL :: U_LOCAL, U_LOCAL_P
    INTEGER :: l
    IF (PRESENT(U_LOCAL))   CALL calc_YAll(U_LOCAL, YAll)
    IF (PRESENT(U_LOCAL_P)) CALL calc_YAll(U_LOCAL, YAll, is_D=.TRUE., u_p=U_LOCAL_P)

    avg(:,1) = MATMUL(YAll,qty_in1)
    avg(:,2) = MATMUL(YAll,qty_in2)
  END SUBROUTINE fraction_avg2

  SUBROUTINE fraction_avg3(avg, qty_in1, qty_in2, qty_in3, YAll, U_LOCAL, U_LOCAL_P)
    USE variable_mapping
    IMPLICIT NONE
    REAL (pr), DIMENSION (Nspec),      INTENT (IN)    :: qty_in1, qty_in2, qty_in3
    REAL (pr), DIMENSION (nwlt,Nspec), INTENT (INOUT) :: YAll
    REAL (pr), DIMENSION (nwlt,3),     INTENT (INOUT) :: avg
    REAL (pr), DIMENSION (nwlt,ne),    INTENT (IN), OPTIONAL :: U_LOCAL, U_LOCAL_P
    INTEGER :: l

    IF (PRESENT(U_LOCAL))   CALL calc_YAll(U_LOCAL, YAll)
    IF (PRESENT(U_LOCAL_P)) CALL calc_YAll(U_LOCAL, YAll, is_D=.TRUE., u_p=U_LOCAL_P)

    avg(:,1) = MATMUL(YAll,qty_in1)
    avg(:,2) = MATMUL(YAll,qty_in2)
    avg(:,3) = MATMUL(YAll,qty_in3)
  END SUBROUTINE fraction_avg3

  SUBROUTINE Read_species()
    USE input_file_reader
    IMPLICIT NONE
    CHARACTER(LEN=256) :: numstrng
    INTEGER            :: i, j
    LOGICAL            :: file_exists

    IF (par_rank.EQ.0) PRINT*, '--***** Reading property files...'
! Allocate and initialize
    ALLOCATE(gr_in(1:Nspec*dim))
    gr_in(:) = 0.0_pr
    ALLOCATE(bD_in(1:Nspec))
    bD_in(:) = 0.0_pr
    ALLOCATE(mu_in(1:Nspec))
    mu_in(:) = 0.0_pr
    ALLOCATE(kk_in(1:Nspec))
    kk_in(:) = 0.0_pr
    ALLOCATE(MW_in(1:Nspec))
    MW_in(:) = 0.0_pr
    ALLOCATE(gamm(1:Nspec))
    gamm(:) = 1.0_pr
    ALLOCATE(cp_in(1:Nspec))
    cp_in(:) = 0.0_pr
    ALLOCATE(cv_in(1:Nspec))
    cv_in = 0.0_pr
    ALLOCATE(R_in (1:Nspec))
    R_in = 0.0_pr
    ALLOCATE(p0_in (1:Nspec))
    p0_in  = 0.0_pr
    ALLOCATE(rho_in (1:Nspec))
    rho_in = 0.0_pr
    ALLOCATE(C_sound_in(1:Nspec))
    C_sound_in = 0.0_pr
    ALLOCATE(spc_name  (1:Nspec))
    spc_name = 1
    ALLOCATE(spc_phase (1:Nspec)) !0 gas, 1 liquid
    spc_phase = 0
    ALLOCATE(spc_full_name(1:Nspec))
    spc_full_name = 'None'
    ALLOCATE(T_in(1:Nspec))
    T_in = 1.0_pr
    ALLOCATE(alpha_v_in(1:Nspec))
    alpha_v_in=0.0_pr
    ALLOCATE(sigma  (1:Nspec,1:Nspec))
    sigma = 0.0_pr

    Ngas = 0
    Nliq = 0
    CALL input_integer_vector('spc_name',spc_name(1:Nspec),Nspec,'stop',' species name')
    IF(ANY(spc_name.EQ.dominant_spc).EQ..FALSE.) CALL error('dominant component does not contain in the list of species')
    DO i = 1,Nspec
      ! MAT_PROP_LIB_PATH is defined in the main Makefile. It is path to properties files
      WRITE(numstrng,'(A,I2.2,A)') MAT_PROP_LIB_PATH, spc_name(i),'.txt'
      IF (par_rank.EQ.0) PRINT*,'   Reading files',numstrng
      OPEN (1, FILE=numstrng, STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
      READ(1,*) spc_full_name(i)
      READ(1,*) spc_phase(i)
      READ(1,*) T_in  (i)  ! Important only for liquids
      READ(1,*) p0_in (i)  ! Important only for liquids
      READ(1,*) MW_in (i)  ! Important only for gases
      READ(1,*) mu_in (i)
      READ(1,*) kk_in (i)
      READ(1,*) bD_in (i)

      IF (spc_phase(i).EQ.1) THEN ! Liquid
        READ(1,*) rho_in(i)
        READ(1,*) C_sound_in(i)
        READ(1,*)  cp_in(i)
        READ(1,*)  alpha_v_in(i)
        R_in(i)  = 0.0_pr
        cv_in(i) = cp_in(i)
        gamm(i)  = 1.0_pr
      ELSE                       ! Gas
        READ(1,*) gamm(i)

        R_in (i) = 8.31_pr/MW_in(i)
        cv_in(i) = R_in(i)/(gamm(i)-1.0_pr)
        cp_in(i) = gamm(i)*cv_in(i)

        rho_in(i)= p0/(R_in(i)*T0)
        C_sound_in(i) = SQRT(gamm(i)*p0/rho_in(i))
        alpha_v_in(i) = 1.0_pr/T0  ! Not important for gases
        ! READ(1,*) rho_in(i)
        ! READ(1,*) C_sound_in(i)
        ! READ(1,*) cp_in(i)
        ! READ(1,*) cv_in(i)
      END IF
      IF ( gamm(i)  .LT. 1.0_pr ) CALL error('Gamma (heat capacity ratio) must be > 1 ')
      IF ( MW_in(i) .LT. 0.0_pr ) CALL error('Molecular weight must be > 0')

      ! Gas 0, Liquid 1
      IF (spc_phase(i) == 0 ) THEN
        Ngas=Ngas+1
      ELSE
        Nliq=Nliq+1
      END IF
      CLOSE(1)
! Surface tension sigma
      DO j=1,Nspec
        WRITE(numstrng,'(A,A,I2.2,A,I2.2,A)') MAT_PROP_LIB_PATH, 'Sigma/', spc_name(i),'-', spc_name(j),'.txt'
        IF (par_rank.EQ.0) PRINT*,'Reading Surface tension properties',numstrng
        INQUIRE(FILE=numstrng, EXIST=file_exists)
        IF (file_exists) THEN
          OPEN (1, FILE=numstrng, STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND')
          READ(1,*) sigma(i,j)
          sigma(j,i) = sigma(i,j)
        END IF
      END DO
    END DO
    ! PRINT*, 'sigma=',sigma
    IF     (Ngas >0 .AND. Nliq >0) THEN
      case_component = 1
    ELSEIF (Ngas >0 .AND. Nliq==0) THEN
      case_component = 2
    ELSEIF (Ngas==0 .AND. Nliq >0) THEN
      case_component = 4
    ELSE
      CALL error('error: case_component is incorrect, because number Nliq or Ngas is negative')
    END IF
    IF (par_rank.EQ.0) PRINT*, '--***** END of reading property files...'
  END SUBROUTINE Read_species

  SUBROUTINE sort_properties()
    IMPLICIT NONE
    REAL (pr), DIMENSION(Nspec) :: mu_loc, kk_loc, cp_loc, cv_loc, R_loc, MW_loc, gamm_loc
    REAL (pr), DIMENSION(Nspec) :: bD_loc, gr_loc, spc_name_loc, spc_phase_loc, rho_loc, C_sound_loc
    REAL (pr), DIMENSION(Nspec,Nspec)  :: sigma_loc
    CHARACTER(LEN=20),DIMENSION(Nspec) :: spc_full_name_loc
    INTEGER :: i, j, l

    IF (par_rank.EQ.0) PRINT*, "--***** Sorting of Components, first gases, then liquids"

    l = 0
    DO i = 1,Nspec
      IF (spc_phase(i) == 0) THEN ! Gases are first
        l=l+1
        rho_loc(l)  = rho_in(i)
        mu_loc(l)   = mu_in(i)
        kk_loc(l)   = kk_in(i)
        cp_loc(l)   = cp_in(i)
        cv_loc(l)   = cv_in(i)
        R_loc(l)    = R_in(i)
        MW_loc(l)   = MW_in(i)
        gamm_loc(l) = gamm(i)
        bD_loc(l)   = bD_in(i)
        gr_loc(l)   = gr_in(i)
        C_sound_loc(l) = C_sound_in(i)
        spc_name_loc(l)  = spc_name(i)
        spc_phase_loc(l) = spc_phase(i)
        spc_full_name_loc(l) = spc_full_name(i)
        DO j=1,Nspec
          sigma_loc(l,j)=sigma(i,j)
          sigma_loc(j,l)=sigma(j,i)
        END DO
      END IF
    END DO

    DO i = 1,Nspec
      IF (spc_phase(i) == 1) THEN ! Liquids are next
        l=l+1
        rho_loc(l)  = rho_in(i)
        mu_loc(l)   = mu_in(i)
        kk_loc(l)   = kk_in(i)
        cp_loc(l)   = cp_in(i)
        cv_loc(l)   = cv_in(i)
        R_loc(l)    = R_in(i)
        MW_loc(l)   = MW_in(i)
        gamm_loc(l) = gamm(i)
        bD_loc(l)   = bD_in(i)
        gr_loc(l)   = gr_in(i)
        C_sound_loc(l) = C_sound_in(i)
        spc_name_loc(l)  = spc_name(i)
        spc_phase_loc(l) = spc_phase(i)
        spc_full_name_loc(l) = spc_full_name(i)
        DO j=1,Nspec
          sigma_loc(l,j)=sigma(i,j)
          sigma_loc(j,l)=sigma(j,i)
        END DO
      END IF
    END DO
    rho_in= rho_loc
    mu_in = mu_loc
    kk_in = kk_loc
    cp_in = cp_loc
    cv_in = cv_loc
    R_in  = R_loc
    MW_in = MW_loc
    gamm  = gamm_loc
    bD_in = bD_loc
    gr_in = gr_loc
    C_sound_in = C_sound_loc
    spc_name   = spc_name_loc
    spc_phase  = spc_phase_loc
    spc_full_name = spc_full_name_loc
    sigma = sigma_loc
    IF (par_rank.EQ.0) THEN
      PRINT*,'    ORDER OF SPECIES: ',spc_full_name
      PRINT*,'    Ngas = ', Ngas, ' Nliq = ', Nliq
      CALL Print_dimensionless(REAL(spc_phase,pr),'spc_phase')
      CALL Print_dimensionless(gamm,'gamm')
      PRINT*,' below is before dimensionization:'
    END IF

    CALL Print_dimensionless(rho_in,'rho_in, kg/m3')
    CALL Print_dimensionless(C_sound_in,'C_sound_in, m/s')
    CALL Print_dimensionless(alpha_v_in,'alpha_v_in, 1/K')

    CALL Print_dimensionless(cp_in,'Cp_in, J/(kg K)')
    CALL Print_dimensionless(cv_in,'Cv_in, J/(kg K)')
    CALL Print_dimensionless(R_in, 'R_in,  J/(kg K)')
    CALL Print_dimensionless(mu_in,'mu_in, Pa s')
    CALL Print_dimensionless(kk_in,'kk_in, W/(K m)')
    CALL Print_dimensionless(bD_in,'bD_in, m^2/s')
    DO i=1,Nspec
      CALL Print_dimensionless(sigma(i,:), 'sigma, N/m')
    END DO
    IF (par_rank.EQ.0) PRINT*, "--***** END of sorting of Components, first gases, then liquids"
  END SUBROUTINE

  SUBROUTINE Define_dimensionless_vars()
    IMPLICIT NONE
    INTEGER :: i, j
    REAL(pr):: mu_0, cp_0, cv_0, R_0, kk_0, bD_0, gr_0, C_sound_0, rho_0, alpha_v0, v0
    REAL(pr):: floor, ceil
    IF (par_rank.EQ.0) PRINT*, "--***** Defining dimensionless variables..."
    floor = 10.0_pr**(-20)
    ceil  = 10.0_pr**( 20)
! Dimensionless numbers for all species
    ALLOCATE(Re_in(1:Nspec))
    ALLOCATE(Ec_cp_in(1:Nspec))
    ALLOCATE(Ec_cv_in(1:Nspec))
    ALLOCATE(Ec_R_in(1:Nspec))
    ALLOCATE(Sc_in(1:Nspec))
    ALLOCATE(Pr_in(1:Nspec))
    ALLOCATE(Ma_in(1:Nspec))
    ALLOCATE(Fr_in(1:Nspec))
    ALLOCATE(Ca_in(1:Nspec,1:Nspec))
    ALLOCATE(dens_ratio(1:Nspec))
    ALLOCATE(Z_rho(1:Nspec))
    ALLOCATE(Z_P(1:Nspec))
    ALLOCATE(Z_T(1:Nspec))
    ALLOCATE(S_l1(1:Nspec))
    S_l1 = 0.0_pr
    ! ALLOCATE(S_l2(1:Nspec))
    ! ALLOCATE(S_g1(1:Nspec))
    ! ALLOCATE(S_g2(1:Nspec))

    Z_P   = 0.0_pr
    Z_T   = 0.0_pr
    Z_rho = 0.0_pr
    DO i=1,Nspec
      IF (dominant_spc.EQ.spc_name(i)) THEN
        dominant_ind = i
        Print*, '   dominant_spc is ', spc_full_name(i), 'dominant index is', dominant_ind
        rho_0     = rho_in(i)
        mu_0      = mu_in(i)
        kk_0      = kk_in(i)
        bD_0      = bD_in(i)
        gr_0      = gr_in (i)
        C_sound_0 = C_sound_in(i)
        cp_0      = cp_in(i)      !
        cv_0      = cv_in(i)
        R_0       = R_in(i)

        v0        = Ma*C_sound_0
        Eu        = p0/(rho_0*v0**2)
        Ec_cp     = v0**2/(cp_0*T0)
        Ec_cv     = v0**2/(cv_0*T0)
        Ec_R      = v0**2/((R_0+floor)*T0)
        IF (ABS(R_in(i))< floor) THEN ! For liquids
          Ec_R = 1.0_pr
        END IF
      END IF
    END DO

    DO i=1,Nspec
      Re_in(i)     = Re*mu_0/mu_in(i)
      Ma_in(i)     = Ma*C_sound_0/C_sound_in(i)

      Sc_in(i)     = mu_in(i)/(rho_0*bD_in(i))
      Pr_in(i)     = mu_in(i)*cp_in(i)/kk_in(i)
      dens_ratio(i)= rho_in(i)/rho_0
      Ec_cp_in(i)  = v0**2/(cp_in(i)*T0)
      Ec_cv_in(i)  = v0**2/(cv_in(i)*T0)
      IF (ABS(R_in(i))>floor) THEN ! For gases
        Ec_R_in(i) = v0**2/( R_in(i)*T0)
      ELSE                         ! For liquids
        Ec_R_in(i) = ceil
      END IF
      IF (ABS(gr_in(i))>floor) THEN
        Fr_in(i)   = Fr*gr_0/gr_in(i)
      ELSE
        Fr_in(i)   = 1.0_pr
      END IF
      DO j=1,Nspec
        Ca_in(i,j)=mu_in(i)*v0/sigma(i,j)
      END DO
    END DO

    DO i=Ngas+1,Nspec
      Z_P(i)   = Eu*Ma_in(i)**2
      Z_T(i)   = alpha_v_in(i)*T0*dens_ratio(i)
      Z_rho(i) = rho_in(i)/rho_0 -Z_P(i)*p0_in(i)/p0 + Z_T(i)*T_in(i)/T0
      S_l1(i)  = Eu*Z_T(i)
    END DO

    Print*, '   Eu = ', Eu
    Print*, '   v0 = ', v0
    CALL Print_dimensionless(Re_in,'Re')
    CALL Print_dimensionless(Re*(mu_0/rho_0)/(mu_in/rho_in),'Re_real')
    CALL Print_dimensionless(Ma_in,'Ma')
    CALL Print_dimensionless(Ec_cp_in,'Ec_cp_in')
    CALL Print_dimensionless(Ec_cv_in,'Ec_cv_in')
    CALL Print_dimensionless(Ec_R_in,'Ec_R_in')
    CALL Print_dimensionless(Sc_in,'Sc_in')
    CALL Print_dimensionless(mu_in/(rho_in*bD_in),'Sc_in_real')
    CALL Print_dimensionless(Pr_in,'Pr_in')
    CALL Print_dimensionless(Fr_in,'Fr_in')
    CALL Print_dimensionless(dens_ratio,'dens_ratio')
    CALL Print_dimensionless(Z_P,'Z_P')
    CALL Print_dimensionless(Z_T,'Z_T')
    CALL Print_dimensionless(Z_rho,'Z_rho')
    CALL Print_dimensionless(S_l1,'S_l1')

    rho_in     = rho_in/rho_0
    p0_in      = p0_in/p0
    T_in       = T_in/T0
    C_sound_in = C_sound_in/C_sound_0
    alpha_v_in = alpha_v_in*T0

    DO i = 1, Nspec
      !gas 0, liquid 1
      IF (spc_phase(i) == 0) THEN  ! for gases
        CALL set_thermo_props( 1.0_pr/Ec_cp_in(i), 1.0_pr/Ec_R_in(i), i )
      ELSE                         ! for liquids
        CALL set_thermo_props( 1.0_pr/Ec_cp_in(i), 0.0_pr           , i )
      END IF
      CALL set_diffusivity( 1.0_pr/Re_in(i)/Sc_in(i), i )
      CALL set_dynamic_viscosity( 1.0_pr/Re_in(i), i )
      CALL set_conductivity( 1.0_pr/Ec_cp_in(i)/Pr_in(i)/Re_in(i), i )
      IF (GRAV) CALL set_body_force(-grav_coeff/Fr_in(i), i, 1 )  !sign change for forcing in the positive x-direction
      IF (SURF_TENSION) CALL set_sigma(1.0_pr/(Re_in(i)*Ca_in(i,:)), i )
    END DO
    CALL Print_dimensionless(R_in,'R_in_')
    CALL Print_dimensionless(cp_in,'cp_in_')
    CALL Print_dimensionless(cv_in,'cv_in_')
    CALL Print_dimensionless(bD_in,'bD_in_')
    CALL Print_dimensionless(mu_in,'mu_in_')
    CALL Print_dimensionless(kk_in,'kk_in_')
    CALL Print_dimensionless(gr_in,'gr_in_')

    CALL Print_dimensionless(rho_in,'rho_in')
    CALL Print_dimensionless(C_sound_in,'C_sound_in')
    CALL Print_dimensionless(alpha_v_in,'alpha_v_in')
    CALL Print_dimensionless(gamm,'gamm')
    DO i=1,Nspec
      CALL Print_dimensionless(sigma(i,:),'sigma')
    END DO
    IF (par_rank.EQ.0) PRINT*, "--***** END of defining dimensionless variables..."
  END SUBROUTINE Define_dimensionless_vars

  SUBROUTINE Print_dimensionless(A,S)
    REAL (pr), DIMENSION (Nspec):: A
    CHARACTER(LEN=*), INTENT(IN):: S
    CHARACTER(LEN=20)           :: SL
    INTEGER :: i
    IF (par_rank.EQ.0) THEN
      SL=ADJUSTL(S)
      WRITE(*,"(4x,A20,':',\)") SL
      DO i=1,Nspec
        WRITE(*,"(E12.6,\)") A(i)
      END DO
      WRITE(*,*)
    END IF
  END SUBROUTINE

  FUNCTION MIN_ARR(A, nlocal) RESULT(A_new)
    IMPLICIT NONE
    INTEGER       :: l
    INTEGER,   INTENT(IN):: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(IN):: A
    REAL (pr), DIMENSION (nlocal)            :: A_new

    WHERE (A<0.0_pr)
      A_new = 0.0_pr
    END WHERE

  END FUNCTION MIN_ARR

  SUBROUTINE renormalize_Array( Arr, nlocal )
    IMPLICIT NONE
    INTEGER,                            INTENT(IN)  :: nlocal
    REAL (pr), DIMENSION(nlocal,Nspec), INTENT(INOUT)  :: Arr
    REAL (pr), DIMENSION(nlocal)     :: Arr_sum
    !Bulk averaged values
    WHERE (Arr<0.0_pr)
      Arr=0.0_pr
    END WHERE
    Arr_sum  = SUM(Arr(:,:),DIM=2)
    Arr(:,:) = Arr(:,:) / SPREAD(Arr_sum(:),DIM=2,NCOPIES=Nspec)
    ! IF(MINVAL(Arr)<0.0_pr) CALL error('error! renormilize array has negative value')
  END SUBROUTINE renormalize_Array


  FUNCTION L2_norm(A,idim) RESULT(L2)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: idim
    REAL (pr), INTENT(IN) :: A (nwlt,dim)
    REAL (pr)             :: L2(nwlt)
      L2 = SQRT(SUM(A(:,:)**2,DIM=idim))
  END FUNCTION L2_norm

  FUNCTION Random_center (number_of_centers, min_length, coord_min, coord_max, x_phys_limits) RESULT(coord)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: number_of_centers
    REAL (pr), INTENT(IN) :: min_length
    REAL (pr)             :: normalized_min_length
    REAL (pr), DIMENSION (dim) :: coord_min, coord_max, coord_expand
    REAL (pr), DIMENSION (dim,number_of_centers) :: coord
    REAL (pr), DIMENSION (2,dim) :: x_phys_limits
    INTEGER,   DIMENSION (number_of_centers)  :: seed
    INTEGER :: i, j, iter
    CALL RANDOM_SEED(size = dim)
    seed = 1
    CALL RANDOM_SEED(PUT = seed)
    CALL RANDOM_NUMBER(coord(:,1)) !between 0 and 1

    coord_expand = ABS(coord_max-coord_min)
    normalized_min_length = min_length/SQRT(SUM(coord_expand**2))
    i=2
    iter = 0
    DO WHILE(i.LE.number_of_centers.AND.i.GT.1)
      iter = iter + 1
      CALL RANDOM_NUMBER(coord(:,i))
      DO j=1,i-1
        IF (SQRT(SUM((coord(:,i)-coord(:,j))**2))<normalized_min_length) THEN !.OR.ANY(coord(:,i)-normalized_min_length.LE.x_phys_limits(1,:)).OR.ANY(coord(:,i)+normalized_min_length.GE.x_phys_limits(2,:))
          IF (iter>10**6) THEN
            PRINT*, 'iteration more than 10^6, choose less min_length'
            STOP
          END IF
          i =i - 1
          EXIT
        END IF
      END DO
      i=i+1
    END DO
    coord = SPREAD(coord_expand, DIM=2, NCOPIES=number_of_centers)*coord + SPREAD(coord_min, DIM=2, NCOPIES=number_of_centers)

  END FUNCTION

END MODULE equations_compressible_utils
