! A module containing the compressible flow equations (Navier-Stokes and Euler) and variable setups
! TODO:
!   1) limit check functions on input_file_reader
!   2) adapt without save?
!   2) add verb messages for diagnostic levels
!   3) VERIFY!!!!!
!   4) possibly separate thermo and chem

MODULE equations_compressible
  USE equations_compressible_vars
  USE debug_vars
  USE parallel
  USE pde                
  USE precision
  USE util_vars
  USE wlt_trns_vars      ! TYPE_DB
  IMPLICIT NONE
  
  ! Array indices identifying additional variables within the solution array
  INTEGER, PUBLIC :: &
       n_var_prs, &        ! Thermodynamic pressure
       n_var_magvort, &    ! Magnitude of vorticity
       n_var_strainnorm, &  ! Magnitude of strain rate tensor
       n_var_temperature, & ! Temperature
       n_var_qcrit          ! Vortex identifier ( Q-criterion )
  INTEGER, ALLOCATABLE, PUBLIC :: &
       n_var_vel(:), & ! Velocity components
       n_var_spcfrac(:), & ! Species mass fraction (rho*phi/phi)
       n_var_vort(:)   ! Vorticity components
  
  
  ! Function lists - All functions must be explicitly listed either public or
  ! private for clarity
  PUBLIC :: &
       compressible_setup_pde, &
       compressible_rhs, &
       compressible_Drhs, &
       compressible_Drhs_diag, &
       compressible_read_input_and_initialize, &
       compressible_scales, &
       calc_avg_visc
  
  PRIVATE :: &
       calc_avg_visc_const, &
       calc_avg_visc_sutherland, &
       initialize_fluid_properties, &
       read_variable_setup_flags

  ! Adaptation and save flags
  INTEGER, PRIVATE :: &
       adapt_den, &
       adapt_mom, &
       adapt_eng, &
       adapt_spc, &
       adapt_prs, &
       adapt_magvort, &
       adapt_strainnorm, &
       adapt_temperature, &
       adapt_vel, &
       adapt_spcfrac, &
       adapt_vort    
  
  LOGICAL, PRIVATE :: &
       save_magvort, &
       save_strainnorm, &
       save_temperature, &
       save_vel, &
       save_spcfrac, &
       save_vort, &
       save_qcrit
  
  REAL(pr), PRIVATE :: &
       den_scale, &
       mom_scale, &
       eng_scale, &
       spc_scale, &
       prs_scale, &
       magvort_scale, &
       strainnorm_scale, &
       temperature_scale, &
       vel_scale, &
       spcfrac_scale, &
       vort_scale    
  
CONTAINS

  ! Setup the pde: call from user_setup_pde
  !   ireg - flag for portion of setup routine to call
  !   TODO: coherent, consistent, flexible scheme for establishing variable orderings
  SUBROUTINE compressible_setup_pde( ireg )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ireg
    CHARACTER(LEN=8) :: specnum
    INTEGER :: i, idim
    INTEGER :: n_next

    IF ( ireg .EQ. 0 ) THEN
       n_var_integrated_compressible = dim + 2 + ( Nspec - 1 )  ! Density, momentum(1:dim), energy, species - 1
       n_var_additional_compressible = 1 ! Pressure

       IF ( adapt_magvort .GT. 0 .OR. save_magvort ) THEN
          n_var_additional_compressible = n_var_additional_compressible + 1
       END IF
       IF ( adapt_strainnorm .GT. 0 .OR. save_strainnorm ) THEN
          n_var_additional_compressible = n_var_additional_compressible + 1
       END IF       
       IF ( adapt_temperature .GT. 0 .OR. save_temperature ) THEN
          n_var_additional_compressible = n_var_additional_compressible + 1
       END IF
       IF ( adapt_vel .GT. 0 .OR. save_vel ) THEN
          n_var_additional_compressible = n_var_additional_compressible + dim
       END IF
       IF ( ( adapt_spcfrac .GT. 0 .OR. save_spcfrac ) .AND. Nspec > 1 )THEN
          n_var_additional_compressible = n_var_additional_compressible + Nspec - 1
       END IF
       IF ( adapt_vort .GT. 0 .OR. save_vort ) THEN
          IF( dim .EQ. 2 ) n_var_additional_compressible = n_var_additional_compressible + 1
          IF( dim .EQ. 3 ) n_var_additional_compressible = n_var_additional_compressible + 3
       END IF
       IF ( save_qcrit ) THEN
          n_var_additional_compressible = n_var_additional_compressible + 1
       END IF
    ELSE

       ! Integrated Variables

       n_var_den = 1

       IF ( ALLOCATED( n_var_mom ) ) DEALLOCATE( n_var_mom )
       ALLOCATE( n_var_mom(1:dim) )
       DO idim = 1,dim 
          n_var_mom(idim) = idim + 1
       END DO

       n_var_eng = dim + 2

       IF ( ALLOCATED( n_var_spc ) ) DEALLOCATE( n_var_spc )
       IF( Nspec .GT. 1 ) ALLOCATE( n_var_spc(1:Nspec-1) )
       IF ( Nspec > 1 ) THEN
          DO i = 1,Nspec-1
             n_var_spc(i) = dim + 2 + i
          END DO
       END IF

       ! Additional variables
       n_next = n_integrated + 1      ! Additional compressible vars immediately follow the integrated vars

       n_var_prs = n_var_eng + Nspec  ! Always include pressure
       n_next = n_next + 1

       ! Realizability (based on dimensionality or Nspecies) is determined in input
       IF ( adapt_magvort .GT. 0 .OR. save_magvort ) THEN
          n_var_magvort = n_next
          n_next = n_next + 1
       END IF
       IF ( adapt_strainnorm .GT. 0 .OR. save_strainnorm ) THEN
          n_var_strainnorm = n_next
          n_next = n_next + 1
       END IF       
       IF ( adapt_temperature .GT. 0 .OR. save_temperature ) THEN
print *, 'n_var_temperature ', n_var_temperature
          n_var_temperature = n_next
          n_next = n_next + 1
       END IF
       IF ( adapt_vel .GT. 0 .OR. save_vel ) THEN
          IF ( ALLOCATED( n_var_vel ) ) DEALLOCATE( n_var_vel )
          ALLOCATE( n_var_vel(1:dim) )
          DO idim = 1,dim 
             n_var_vel(idim) = n_next
             n_next = n_next + 1
          END DO
       END IF
       IF ( ( adapt_spcfrac .GT. 0 .OR. save_spcfrac ) .AND. Nspec > 1 ) THEN
          IF ( ALLOCATED( n_var_spcfrac ) ) DEALLOCATE( n_var_spcfrac )
          ALLOCATE( n_var_spcfrac(1:Nspec - 1) )
          DO i = 1,Nspec - 1
             n_var_spcfrac(i) = n_next
             n_next = n_next + 1
          END DO
       END IF
       IF ( adapt_vort .GT. 0 .OR. save_vort ) THEN
          IF ( ALLOCATED( n_var_vort ) ) DEALLOCATE( n_var_vort )
          IF( dim .EQ. 2 ) THEN
             ALLOCATE( n_var_vort(1) )
             n_var_vort(1) = n_next
             n_next = n_next + 1
          END IF
          IF( dim .EQ. 3 ) THEN 
             ALLOCATE( n_var_vort(1:dim) )
             DO idim = 1,dim
                n_var_vort(idim) = n_next
                n_next = n_next + 1
             END DO
          END IF
       END IF
       IF ( save_qcrit ) THEN
          n_var_qcrit = n_next
          n_next = n_next + 1
       END IF       
       
       ! Fill in variable names 
       WRITE ( u_variable_names(n_var_den), u_variable_names_fmt) 'Density  '
       WRITE ( u_variable_names(n_var_mom(1)), u_variable_names_fmt) 'XMomentum  '
       IF ( dim .GE. 2) WRITE (u_variable_names(n_var_mom(2)), u_variable_names_fmt) 'YMomentum  '
       IF ( dim .EQ. 3) WRITE (u_variable_names(n_var_mom(3)), u_variable_names_fmt) 'ZMomentum  '
       WRITE (u_variable_names(n_var_eng), u_variable_names_fmt) 'Energy  '
       IF ( Nspec > 1) THEN
          DO i = 1,Nspec - 1     
             WRITE ( specnum,'(I8)') i          
             WRITE (u_variable_names(n_var_spc(i)), u_variable_names_fmt) TRIM('Spec_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
          END DO
       END IF
       WRITE (u_variable_names(n_var_prs), u_variable_names_fmt) 'Pressure  '
    
       IF ( adapt_temperature .GT. 0 .OR. save_temperature ) WRITE (u_variable_names(n_var_temperature), u_variable_names_fmt) 'Temperature  '
       IF ( adapt_vel .GT. 0 .OR. save_vel ) THEN
          WRITE (u_variable_names(n_var_vel(1)), u_variable_names_fmt) 'XVelocity  '
          IF ( dim .GE. 2 ) WRITE (u_variable_names(n_var_Vel(2)), u_variable_names_fmt) 'YVelocity  '
          IF ( dim .EQ. 3 ) WRITE (u_variable_names(n_var_vel(3)), u_variable_names_fmt) 'ZVelocity  '
       END IF
       IF ( ( adapt_spcfrac .GT. 0 .OR. save_spcfrac ) .AND. Nspec > 1) THEN
          DO i = 1,Nspec - 1     
             WRITE (specnum,'(I8)') i           
             WRITE (u_variable_names(n_var_spcfrac(i)), u_variable_names_fmt) TRIM('Mass_Frac_'//ADJUSTL(TRIM(specnum)))//'  '
          END DO
       END IF

       IF( adapt_magvort .GT. 0 .OR. save_magvort ) WRITE (u_variable_names(n_var_magvort), u_variable_names_fmt) 'MagVorticity  '
       IF( adapt_vort .GT. 0 .OR. save_vort ) THEN
          IF( dim .EQ. 2 ) THEN
             WRITE (u_variable_names(n_var_vort(1)), u_variable_names_fmt) 'Vorticity  '
          ELSE IF( dim .EQ. 3 ) THEN
             WRITE (u_variable_names(n_var_vort(1)), u_variable_names_fmt) 'XVorticity  '
             WRITE (u_variable_names(n_var_vort(2)), u_variable_names_fmt) 'YVorticity  '
             WRITE (u_variable_names(n_var_vort(3)), u_variable_names_fmt) 'ZVorticity  '
          END IF
       END IF
       IF( adapt_strainnorm .GT. 0   .OR. save_strainnorm   )  WRITE ( u_variable_names(n_var_strainnorm), u_variable_names_fmt) 'NormSij  '
       
       IF ( save_qcrit ) WRITE (u_variable_names(n_var_qcrit), u_variable_names_fmt) 'Q_criterion  '
       
       !
       ! setup logical variable mapping arrays
       ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
       ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
       !
       !
       ! setup which components we will base grid adaptation on.
       !
       IF ( adapt_den .GT. 0 ) THEN 
          n_var_adapt(n_var_den,:)   = .TRUE.
          scaleCoeff(n_var_den)      = den_scale  
       END IF
       IF ( adapt_mom .GT. 0 ) THEN
          n_var_adapt(n_var_mom(1):n_var_mom(dim),:)   = .TRUE.
          scaleCoeff(n_var_mom(1):n_var_mom(dim))      = mom_scale  
       END IF
       IF ( adapt_eng .GT. 0 ) THEN
          n_var_adapt(n_var_eng,:)                     = .TRUE.
          scaleCoeff(n_var_eng)                        = eng_scale  
       END IF
       IF ( adapt_spc .GT. 0 .AND. Nspec > 1 ) THEN
          n_var_adapt(n_var_spc(1):n_var_spc(Nspec-1),:)    = .TRUE.
          scaleCoeff(n_var_spc(1):n_var_spc(Nspec-1) )      = spc_scale  
       END IF
       
       IF ( adapt_prs .GT. 0 ) THEN
          n_var_adapt(n_var_prs,:)                     = .TRUE.
          scaleCoeff(n_var_prs)                        = prs_scale  
       END IF

       IF ( adapt_temperature .GT. 0 ) THEN
          n_var_adapt(n_var_temperature,:)                  = .TRUE.
          scaleCoeff(n_var_temperature)                     = temperature_scale  
       END IF

       IF ( adapt_vel .GT. 0 ) THEN
          n_var_adapt(n_var_vel(1):n_var_vel(dim),:)     = .TRUE.
          scaleCoeff(n_var_vel(1):n_var_vel(dim))        = vel_scale  
       END IF

       IF ( adapt_spcfrac .GT. 0 .AND. Nspec > 1) THEN
          n_var_adapt(n_var_spcfrac(1):n_var_spcfrac(Nspec-1),:) = .TRUE.
          scaleCoeff(n_var_spcfrac(1):n_var_spcfrac(Nspec-1))   = spcfrac_scale  
       END IF

       IF( adapt_MagVort .GT. 0 ) THEN
          n_var_adapt(n_var_magvort,:)                  = .TRUE.
          scaleCoeff(n_var_magvort)                     = magvort_scale  
       END IF
       IF( adapt_Vort .GT. 0 ) THEN 
          IF( dim .EQ. 2 ) THEN
             n_var_adapt(n_var_vort(1):n_var_vort(1),:)       = .TRUE. 
             scaleCoeff(n_var_vort(1):n_var_vort(1))          = vort_scale  
          ELSE IF( dim .EQ. 3 ) THEN
             n_var_adapt(n_var_vort(1):n_var_vort(3),:)       = .TRUE.
             scaleCoeff(n_var_vort(1):n_var_vort(3))          = vort_scale  
          END IF
       END IF

       IF( adapt_strainnorm .GT. 0 ) THEN
          n_var_adapt(n_var_strainnorm,:)                  = .TRUE.
          scaleCoeff(n_var_strainnorm)                     = strainnorm_scale  
       END IF


       !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
       !Variables that need to be interpoleted to new adapted grid at each time step

       ! Default interpolate variables
       n_var_interpolate (n_var_den,:)                     = .TRUE.
       n_var_exact_soln (n_var_den,:)                      = .FALSE.
       n_var_save (n_var_den)                              = .TRUE.
       n_var_req_restart (n_var_den)                              = .TRUE.

       n_var_interpolate (n_var_mom(1):n_var_mom(dim),:)   = .TRUE.
       n_var_exact_soln (n_var_mom(1):n_var_mom(dim),:)    = .FALSE.
       n_var_save (n_var_mom(1):n_var_mom(dim))            = .TRUE.
       n_var_req_restart (n_var_mom(1):n_var_mom(dim))            = .TRUE.

       n_var_interpolate (n_var_eng,:)                     = .TRUE.
       n_var_exact_soln (n_var_eng,:)                      = .FALSE.
       n_var_save (n_var_eng)                              = .TRUE.
       n_var_req_restart (n_var_eng)                              = .TRUE.

       IF( Nspec > 1) THEN
          n_var_interpolate (n_var_spc(1):n_var_spc(Nspec-1),:)   = .TRUE.
          n_var_exact_soln (n_var_spc(1):n_var_spc(Nspec-1),:)    = .FALSE.
          n_var_save (n_var_spc(1):n_var_spc(Nspec-1))          = .TRUE.
          n_var_req_restart (n_var_spc(1):n_var_spc(Nspec-1))          = .TRUE.
       END IF

       n_var_interpolate(n_var_prs,:)                         = .TRUE.  ! Pressure is saved by default
       n_var_exact_soln(n_var_prs,:)                          = .FALSE.  ! Pressure is saved by default
       n_var_save(n_var_prs)                                = .TRUE.  ! Pressure is saved by default
       n_var_req_restart(n_var_prs)                                = .TRUE.  ! Pressure is saved by default


       IF ( adapt_temperature .GT. 0 .OR. save_temperature ) THEN
          n_var_interpolate(n_var_temperature,:)              = .TRUE.
          n_var_exact_soln(n_var_temperature,:)               = .FALSE.
          n_var_save(n_var_temperature)                     = .TRUE.
          n_var_req_restart(n_var_temperature)                     = .TRUE.
       END IF

       IF ( adapt_vel .GT. 0 .OR. save_vel ) THEN
          n_var_interpolate(n_var_vel(1):n_var_vel(dim),:)    = .TRUE.
          n_var_exact_soln(n_var_vel(1):n_var_vel(dim),:)     = .FALSE.
          n_var_save(n_var_vel(1):n_var_vel(dim))           = .TRUE.
          n_var_req_restart(n_var_vel(1):n_var_vel(dim))           = .TRUE.
       END IF

       IF ( ( adapt_spcfrac .GT. 0 .OR. save_spcfrac ) .AND. Nspec > 1) THEN
          n_var_interpolate(n_var_spcfrac(1):n_var_spcfrac(Nspec-1),:) = .TRUE.
          n_var_exact_soln(n_var_spcfrac(1):n_var_spcfrac(Nspec-1),:)  = .FALSE.
          n_var_save(n_var_spcfrac(1):n_var_spcfrac(Nspec-1))        = .TRUE.
          n_var_req_restart(n_var_spcfrac(1):n_var_spcfrac(Nspec-1))        = .TRUE.
       END IF

       IF( adapt_MagVort .GT. 0 .OR. save_magvort ) THEN
          n_var_interpolate(n_var_magvort,:)                       = .TRUE.
          n_var_exact_soln(n_var_magvort,:)                        = .FALSE.
          n_var_save(n_var_magvort)                              = .TRUE.
          n_var_req_restart(n_var_magvort)                              = .TRUE.
       END IF

       IF ( adapt_Vort .GT. 0 .OR. save_vort ) THEN 
          IF( dim .EQ. 2 ) THEN
             n_var_interpolate(n_var_vort(1):n_var_vort(1),:)      = .TRUE.
             n_var_exact_soln(n_var_vort(1):n_var_vort(1),:)       = .FALSE.
             n_var_save(n_var_vort(1):n_var_vort(1))             = .TRUE.
             n_var_req_restart(n_var_vort(1):n_var_vort(1))             = .TRUE.
          ELSE IF( dim .EQ. 3 ) THEN
             n_var_interpolate(n_var_vort(1):n_var_vort(3),:)      = .TRUE.
             n_var_exact_soln(n_var_vort(1):n_var_vort(3),:)       = .FALSE.
             n_var_save(n_var_vort(1):n_var_vort(3))             = .TRUE.
             n_var_req_restart(n_var_vort(1):n_var_vort(3))             = .TRUE.
          END IF
       END IF

       IF( adapt_strainnorm .GT. 0 .OR. save_strainnorm ) THEN
          n_var_interpolate(n_var_strainnorm,:)                 = .TRUE.
          n_var_exact_soln(n_var_strainnorm,:)                  = .FALSE.
          n_var_save(n_var_strainnorm)                        = .TRUE.
          n_var_req_restart(n_var_strainnorm)                        = .TRUE.
       END IF

       IF( save_qcrit ) THEN 
          n_var_interpolate(n_var_qcrit,:)                 = .TRUE.
          n_var_exact_soln(n_var_qcrit,:)                  = .FALSE.
          n_var_save(n_var_qcrit)                        = .TRUE.
          n_var_req_restart(n_var_qcrit)                        = .TRUE.
       END IF

    END IF ! ireg .EQ. 0

  END SUBROUTINE compressible_setup_pde
  
  SUBROUTINE compressible_rhs()
    IMPLICIT NONE
  END SUBROUTINE compressible_rhs

  SUBROUTINE compressible_Drhs()
    IMPLICIT NONE
  END SUBROUTINE compressible_Drhs

  SUBROUTINE compressible_Drhs_diag()
    IMPLICIT NONE
  END SUBROUTINE compressible_Drhs_diag

  SUBROUTINE compressible_read_input_and_initialize()
    USE input_file_reader
    IMPLICIT NONE
    
    ! ****** Fluid Species Properties *******
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    CALL check_lowlimit_int( 'Nspec', Nspec , 1, 'Specify Nspec >= 1 in input file' )

    CALL initialize_fluid_properties( Nspec )  ! Allocate and default initialization of fluid properties

    CALL read_variable_setup_flags( Nspec )  ! Read adapt/save inputs for compressible variables
    
  END SUBROUTINE compressible_read_input_and_initialize

  ! Allocate and default initialization of fluid properties
  SUBROUTINE initialize_fluid_properties( nspec_loc )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nspec_loc
    IF ( ALLOCATED ( gr_ref ) ) DEALLOCATE( gr_ref ); ALLOCATE ( gr_ref(1:nspec_loc*dim) ) 
    gr_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( bD_ref ) ) DEALLOCATE( bD_ref ); ALLOCATE ( bD_ref(1:nspec_loc) )
    bD_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( mu_ref ) ) DEALLOCATE( mu_ref ); ALLOCATE ( mu_ref(1:nspec_loc) )
    mu_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( kk_ref ) ) DEALLOCATE( kk_ref ); ALLOCATE ( kk_ref(1:nspec_loc) )
    kk_ref(:) = 0.0_pr
     
    IF ( ALLOCATED ( cp_ref ) ) DEALLOCATE( cp_ref ); ALLOCATE ( cp_ref(1:nspec_loc) )
    cp_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( MW_ref ) ) DEALLOCATE( MW_ref ); ALLOCATE ( MW_ref(1:nspec_loc) ) 
    MW_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( R_specific_ref ) ) DEALLOCATE( R_specific_ref ); ALLOCATE ( R_specific_ref(1:nspec_loc) )
    R_specific_ref(:) = 0.0_pr

    IF ( ALLOCATED ( cv_ref ) ) DEALLOCATE( cv_ref ); ALLOCATE ( cv_ref(1:nspec_loc) )
    cv_ref(:) = 0.0_pr

    IF ( ALLOCATED ( gamm_ref ) ) DEALLOCATE( gamm_ref ); ALLOCATE ( gamm_ref(1:nspec_loc) ) 
    gamm_ref(:) = 0.0_pr

  END SUBROUTINE initialize_fluid_properties

  ! Read input for variable adaptation and save
  !  nspec_loc - number of species
  SUBROUTINE read_variable_setup_flags( nspec_loc )
    USE input_file_reader
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nspec_loc
    
    adapt_den = 2
    CALL input_integer ('adapt_den', adapt_den,'default','  adapt_den: Adapt on density; 0 - none, 1 - const (scaleCoeff), 2 - dynamic' )
    CALL check_lowlimit_int( 'adapt_den', adapt_den, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_den', adapt_den, 2, 'Input file value between 0 and 2' )
    IF ( adapt_den .GT. 0 ) THEN
       CALL input_real ('den_scale', den_scale,'stop','  den_scale: Scale to use for density adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'den_scale', den_scale, 0.0_pr, 'Make input file value positive' )
    END IF
    
    adapt_mom = 2
    CALL input_integer ('adapt_mom',adapt_mom,'default','  adapt_mom: Adapt on momentum; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    CALL check_lowlimit_int( 'adapt_mom', adapt_mom, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_mom', adapt_mom, 2, 'Input file value between 0 and 2' )
    IF ( adapt_mom .GT. 0 ) THEN
       CALL input_real ('mom_scale', mom_scale,'stop','  mom_scale: Scale to use for momentum adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'mom_scale', mom_scale, 0.0_pr, 'Make input file value positive' )
    END IF
    
    adapt_eng = 2
    CALL input_integer ('adapt_eng',adapt_eng,'default','  adapt_eng: Adapt on energy; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    CALL check_lowlimit_int( 'adapt_eng', adapt_eng, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_eng', adapt_eng, 2, 'Input file value between 0 and 2' )
    IF ( adapt_eng .GT. 0 ) THEN
       CALL input_real ('eng_scale', eng_scale,'stop','  eng_scale: Scale to use for engergy adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'eng_scale', eng_scale, 0.0_pr, 'Make input file value positive' )
    END IF

    IF ( nspec_loc .GT. 1 ) THEN
       adapt_spc = 2
       CALL input_integer ('adapt_spc',adapt_spc,'default','  adapt_spc: Adapt on species ; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
       CALL check_lowlimit_int( 'adapt_spc', adapt_spc, 0, 'Input file value between 0 and 2' )
       CALL check_highlimit_int( 'adapt_spc', adapt_spc, 2, 'Input file value between 0 and 2' )
       IF ( adapt_spc .GT. 0 ) THEN
          CALL input_real ('spc_scale', spc_scale,'stop','  spc_scale: Scale to use for species  adaptation (scaleCoeff for dynamic)' )
          CALL check_lowlimit_real( 'spc_scale', spc_scale, 0.0_pr, 'Make input file value positive' )
       END IF
    ELSE
       adapt_spc = 0
    END IF
    
    adapt_prs = 0
    CALL input_integer ('adapt_prs',adapt_prs,'default','  adapt_prs: Adapt on pressure; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    CALL check_lowlimit_int( 'adapt_prs', adapt_prs, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_prs', adapt_prs, 2, 'Input file value between 0 and 2' )
    IF ( adapt_prs .GT. 0 ) THEN
       CALL input_real ('prs_scale', prs_scale,'stop','  prs_scale: Scale to use for pressure adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'prs_scale', prs_scale, 0.0_pr, 'Make input file value positive' )
    END IF
    
    ! TODO: throw a warning or an error?
    adapt_magvort = 0
    save_magvort = .FALSE.
    IF ( dim .GT. 1 ) THEN
       CALL input_integer ('adapt_magvort',adapt_magvort,'default','  adapt_magvort: Adapt on magnitude of vorticity; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
       CALL check_lowlimit_int( 'adapt_magvort', adapt_magvort, 0, 'Input file value between 0 and 2' )
       CALL check_highlimit_int( 'adapt_magvort', adapt_magvort, 2, 'Input file value between 0 and 2' )
       IF ( adapt_magvort .GT. 0 ) THEN
          CALL input_real ('magvort_scale', magvort_scale,'stop','  magvort_scale: Scale to use for vorticity magnitude adaptation (scaleCoeff for dynamic)' )
          CALL check_lowlimit_real( 'magvort_scale', magvort_scale, 0.0_pr, 'Make input file value positive' )
       END IF
       CALL input_logical ('save_magvort', save_magvort,'default','  save_magvort: save magnitude of vorticity')
    END IF

    adapt_strainnorm = 0
    CALL input_integer ('adapt_strainnorm',adapt_strainnorm,'default','  adapt_strainnorm: Adapt on strain rate tensor norm; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    CALL check_lowlimit_int( 'adapt_strainnorm', adapt_strainnorm, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_strainnorm', adapt_strainnorm, 2, 'Input file value between 0 and 2' )
    IF ( adapt_strainnorm .GT. 0 ) THEN
       CALL input_real ('strainnorm_scale', strainnorm_scale,'stop','  strainnorm_scale: Scale to use for strain rate tensor norm adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'strainnorm_scale', strainnorm_scale, 0.0_pr, 'Make input file value positive' )
    END IF
    save_strainnorm = .FALSE.
    CALL input_logical ('save_strainnorm', save_strainnorm,'default','  save_strainnorm: save strain rate tensor norm')

    adapt_temperature = 0
    CALL input_integer ('adapt_temperature',adapt_temperature,'default','  adapt_temperature: Adapt on temperature; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    CALL check_lowlimit_int( 'adapt_temperature', adapt_temperature, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_temperature', adapt_temperature, 2, 'Input file value between 0 and 2' )
    IF ( adapt_temperature .GT. 0 ) THEN
       CALL input_real ('temperature_scale', temperature_scale,'stop','  temperature_scale: Scale to use for temperature adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'temperature_scale', temperature_scale, 0.0_pr, 'Make input file value positive' )
    END IF
    save_temperature = .FALSE.
    CALL input_logical ('save_temperature', save_temperature,'default','  save_temperature: save temperature')
    
    adapt_vel = 0
    CALL input_integer ('adapt_vel',adapt_vel,'default','  adapt_vel: Adapt on velocity; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    CALL check_lowlimit_int( 'adapt_vel', adapt_vel, 0, 'Input file value between 0 and 2' )
    CALL check_highlimit_int( 'adapt_vel', adapt_vel, 2, 'Input file value between 0 and 2' )
    IF ( adapt_vel .GT. 0 ) THEN
       CALL input_real ('vel_scale', vel_scale,'stop','  vel_scale: Scale to use for velocity adaptation (scaleCoeff for dynamic)' )
       CALL check_lowlimit_real( 'vel_scale', vel_scale, 0.0_pr, 'Make input file value positive' )
    END IF
    save_vel = .FALSE.
    CALL input_logical ('save_vel', save_vel,'default','  save_vel: save velocity components')
    
    adapt_spcfrac = 0
    save_spcfrac = .FALSE.
    IF ( Nspec > 1 ) THEN
       CALL input_integer ('adapt_spcfrac',adapt_spcfrac,'default','  adapt_spcfrac: Adapt on species fraction; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
       CALL check_lowlimit_int( 'adapt_spcfrac', adapt_spcfrac, 0, 'Input file value between 0 and 2' )
       CALL check_highlimit_int( 'adapt_spcfrac', adapt_spcfrac, 2, 'Input file value between 0 and 2' )
       IF ( adapt_spcfrac .GT. 0 ) THEN
          CALL input_real ('spcfrac_scale', spcfrac_scale,'stop','  spcfrac_scale: Scale to use for species fraction adaptation (scaleCoeff for dynamic)' )
          CALL check_lowlimit_real( 'spcfrac_scale', spcfrac_scale, 0.0_pr, 'Make input file value positive' )
       END IF
       CALL input_logical ('save_spcfrac', save_spcfrac,'default','  save_spcfrac: save species fraction')
    END IF

    adapt_vort = 0
    save_vort = .FALSE.
    IF( dim .GT. 1 ) THEN
       CALL input_integer ('adapt_vort',adapt_vort,'default','  adapt_vort: Adapt on vorticity; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
       CALL check_lowlimit_int( 'adapt_vort', adapt_vort, 0, 'Input file value between 0 and 2' )
       CALL check_highlimit_int( 'adapt_vort', adapt_vort, 2, 'Input file value between 0 and 2' )
       IF ( adapt_vort .GT. 0 ) THEN
          CALL input_real ('vort_scale', vort_scale,'stop','  vort_scale: Scale to use for pressure adaptation (scaleCoeff for dynamic)' )
          CALL check_lowlimit_real( 'vort_scale', vort_scale, 0.0_pr, 'Make input file value positive' )
       END IF
       CALL input_logical ('save_vort', save_vort,'default','  save_vort: save vorticity components')
       IF( ALLOCATED( n_var_vort ) ) DEALLOCATE( n_var_vort )
    END IF

    save_qcrit = .FALSE.
    CALL input_logical ('save_qcrit', save_qcrit,'default','  save_qcrit: save Q-criterion for vortex identification')
    
  END SUBROUTINE read_variable_setup_flags

    

  !
  !************ Calculating Scales on Compressible quantities ***************************
  ! flag - 0 during initial adaptation, then 1 during time advancement
  ! use_default - use the default scales 
  SUBROUTINE compressible_scales( flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER,                                    INTENT (IN)     :: flag 
    LOGICAL ,                                   INTENT(INOUT)   :: use_default
    INTEGER,                                    INTENT (IN)     :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN)     :: u_loc
    LOGICAL ,                                   INTENT (IN)     :: l_n_var_adapt(ne_local)
    INTEGER ,                                   INTENT (IN)     :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local),          INTENT (INOUT)  :: scl
    REAL (pr), DIMENSION (1:ne_local)                           :: mean
    REAL (pr) ,                                 INTENT(IN)      :: scl_fltwt !weight for temporal filter on scl
    REAL (pr)                                                   :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER                                                     :: i, ie, ie_index, tmpint
    REAL (pr), SAVE, ALLOCATABLE, DIMENSION (:)                 :: scl_old
    LOGICAL, SAVE                                               :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.0e-12_pr
       scl   =1.0_pr
       !
       ! Calculate scl per component
       !
       mean = 0.0_pr
       IF(.TRUE.) THEN
          DO ie=1,ne_local
             IF(l_n_var_adapt(ie)) THEN
                ie_index = l_n_var_adapt_index(ie)
                IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                   tmpmax=MAXVAL ( u_loc(1:nlocal,ie_index) )
                   tmpmin=MINVAL ( u_loc(1:nlocal,ie_index) )
                   CALL parallel_global_sum(REALMAXVAL=tmpmax)
                   CALL parallel_global_sum(REALMINVAL=tmpmin)
                   mean(ie)= 0.5_pr*(tmpmax+tmpmin)
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   tmpsum=SUM( u_loc(1:nlocal,ie_index) )
                   tmpint=nlocal
                   CALL parallel_global_sum(REAL=tmpsum)
                   CALL parallel_global_sum(INTEGER=tmpint)
                   mean(ie)= tmpsum/REAL(tmpint,pr)
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   tmpsum=SUM( u_loc(1:nlocal,ie_index)*dA )
                   CALL parallel_global_sum(REAL=tmpsum)
                   mean(ie)= tmpsum/ sumdA_global 
                END IF
             END IF
          END DO
       END IF
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(ie)=SQRT(scl(ie)/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=SQRT(scl(ie)/sumdA_global)
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
        !     IF (par_rank.EQ.0) THEN
        !        WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
        !        WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
        !             ie, scl(ie), scaleCoeff(ie)
        !     END IF
          END IF
       END DO
       !
       ! take appropriate vector norm over scl(1:dim)
       IF (adapt_vel) THEN
          IF( Scale_Meth == 1 ) THEN ! Use Linf scale
             scl(n_var_vel(1):n_var_vel(dim)) = MAXVAL(scl(n_var_vel(1):n_var_vel(dim)))  ! TODO: take vector norm before finding scale
          ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
             scl(n_var_vel(1):n_var_vel(dim)) = SQRT(SUM(scl(n_var_vel(1):n_var_vel(dim))**2))
          ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
             scl(n_var_vel(1):n_var_vel(dim)) = SQRT(SUM(scl(n_var_vel(1):n_var_vel(dim))**2))
          END IF
       END IF
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          scl(n_var_mom(1):n_var_mom(dim)) = MAXVAL(scl(n_var_mom(1):n_var_mom(dim)))
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          scl(n_var_mom(1):n_var_mom(dim)) = SQRT(SUM(scl(n_var_mom(1):n_var_mom(dim))**2)) !now velocity vector length, rather than individual component
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          scl(n_var_mom(1):n_var_mom(dim)) = SQRT(SUM(scl(n_var_mom(1):n_var_mom(dim))**2)) !now velocity vector length, rather than individual component
       END IF

       ! Set scales to unity for constant scale, based on the coefficient
       IF ( adapt_den         .EQ. 1 ) scl( n_var_den ) = 1.0_pr
       IF ( adapt_mom         .EQ. 1 ) scl( n_var_mom(1:dim) ) = 1.0_pr
       IF ( adapt_eng         .EQ. 1 ) scl( n_var_eng ) = 1.0_pr
       IF ( adapt_spc         .EQ. 1 ) scl( n_var_spc ) = 1.0_pr
       IF ( adapt_prs         .EQ. 1 ) scl( n_var_prs )  = 1.0_pr
       IF ( adapt_magvort     .EQ. 1 ) scl( n_var_magvort ) = 1.0_pr
       IF ( adapt_strainnorm  .EQ. 1 ) scl( n_var_strainnorm ) = 1.0_pr
       IF ( adapt_temperature .EQ. 1 ) scl( n_var_temperature ) = 1.0_pr
       IF ( adapt_vel         .EQ. 1 ) scl( n_var_vel(1:dim) ) = 1.0_pr
       IF ( adapt_vort        .EQ. 1 ) scl( n_var_vort(1:dim) ) = 1.0_pr
       

       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl_old(ie) = scl(ie) !save scl for this time step
             scl(ie) = scaleCoeff(ie) * scl(ie)
             IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
                WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
             END IF
          END IF
       END DO
       
       startup_init = .FALSE.
    END IF

  END SUBROUTINE compressible_scales



  ! Calculate the mass averaged viscosity based upon the currently used
  ! viscosity model: makes the viscosity available to all modules 
  FUNCTION calc_avg_visc( temperature, mass_fractions, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( nlocal ), INTENT(IN) :: temperature, mass_fractions
    REAL (pr), DIMENSION( nlocal ) :: calc_avg_visc

    calc_avg_visc(:) = 0.0_pr
  END FUNCTION calc_avg_visc

  ! Calculate the mass averaged viscosity as a constant with respect to
  ! temperature
  FUNCTION calc_avg_visc_const( mass_fractions, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( nlocal ), INTENT(IN) :: mass_fractions
    REAL (pr), DIMENSION( nlocal ) :: calc_avg_visc_const
    calc_avg_visc_const(:) = 0.0_pr
  END FUNCTION calc_avg_visc_const

  ! Calculate the mass averaged viscosity using Sutherland's law
  FUNCTION calc_avg_visc_Sutherland( temperature, mass_fractions, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( nlocal ), INTENT(IN) :: temperature, mass_fractions
    REAL (pr), DIMENSION( nlocal ) :: calc_avg_visc_Sutherland
    
    calc_avg_visc_Sutherland(:) = 0.0_pr

  END FUNCTION calc_avg_visc_Sutherland

END MODULE equations_compressible
