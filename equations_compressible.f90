! A module containing the compressible flow equations (Navier-Stokes and Euler) and variable setups
! TODO:
!   2) add verb messages for diagnostic levels
!   3) VERIFY!!!!!

MODULE equations_compressible
  USE equations_compressible_vars
  USE precision
  IMPLICIT NONE
  
  ! Array indices identifying additional variables within the solution array
  INTEGER, PUBLIC :: &
       n_var_prs, &        ! Thermodynamic pressure
       n_var_magvort, &    ! Magnitude of vorticity
       n_var_strainnorm, &  ! Magnitude of strain rate tensor
       n_var_temperature   ! Temperature
  INTEGER, ALLOCATABLE, PUBLIC :: &
       n_var_vel(:), & ! Velocity components
       n_var_vort(:)   ! Vorticity components
  
  INTEGER, PUBLIC :: Nspec ! Number of species
  
  ! Reference Fluid Properties: Defined by user from user_case 
  REAL (pr), ALLOCATABLE, DIMENSION (:), PUBLIC :: &
       gr_ref, &  ! Gravitational coefficient  TODO: species based, or should be applied to all species based on density?
       bD_ref, &  ! 
       mu_ref, &  ! Dynamic Viscosity
       kk_ref, &  ! Conductivity
       cp_ref, &  ! Heat capacity at constant pressure
       MW_ref, &  ! Molecular weight 
       R_specific_ref, & ! Specific gas constant - derived from above
       cv_ref, &         ! Heat capacity at constant volume - derived from above
       gamm_ref          ! Heat capacity ratio - derived from above  
  
  ! Function lists - All functions must be explicitly listed either public or
  ! private for clarity
  PUBLIC :: &
       compressible_setup_pde, &
       compressible_rhs, &
       compressible_Drhs, &
       compressible_Drhs_diag, &
       compressible_read_input_and_setup, &
       compressible_scales, &
       calc_avg_visc
  
  PRIVATE :: &
       calc_avg_visc_const, &
       calc_avg_visc_sutherland, &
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
       adapt_vort    
  
  LOGICAL, PRIVATE :: &
       save_magvort, &
       save_strainnorm, &
       save_temperature, &
       save_vel, &
       save_vort
  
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
       vort_scale    
  
  CONTAINS

  SUBROUTINE compressible_setup_pde()
    IMPLICIT NONE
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

  SUBROUTINE compressible_read_input_and_setup()
    IMPLICIT NONE
    
    ! ****** Fluid Species Properties *******
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    Nspec=MAX(Nspec,1)

    IF ( ALLOCATED ( gr_ref ) ) DEALLOCATE( gr_ref )
    ALLOCATE ( gr_ref(1:Nspec*dim) )  ! TODO: should this really be species-specific
    gr_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( bD_ref ) ) DEALLOCATE( bD_ref )
    ALLOCATE ( bD_ref(1:Nspec) )
    bD_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( mu_ref ) ) DEALLOCATE( mu_ref )
    ALLOCATE ( mu_ref(1:Nspec) )
    mu_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( kk_ref ) ) DEALLOCATE( kk_ref )
    ALLOCATE ( kk_ref(1:Nspec) )
    kk_ref(:) = 0.0_pr
     
    IF ( ALLOCATED ( cp_ref ) ) DEALLOCATE( cp_ref )
    ALLOCATE ( cp_ref(1:Nspec) )
    cp_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( MW_ref ) ) DEALLOCATE( MW_ref )
    ALLOCATE ( MW_ref(1:Nspec) ) 
    MW_ref(:) = 0.0_pr
    
    IF ( ALLOCATED ( R_specific_ref ) ) DEALLOCATE( R_specific_ref )
    ALLOCATE ( R_specific_ref(1:Nspec) )
    R_specific_ref(:) = 0.0_pr

    IF ( ALLOCATED ( cv_ref ) ) DEALLOCATE( cv_ref )
    ALLOCATE ( cv_ref(1:Nspec) )
    cv_ref(:) = 0.0_pr

    IF ( ALLOCATED ( gamm_ref ) ) DEALLOCATE( gamm_ref )
    ALLOCATE ( gamm_ref(1:Nspec) ) 
    gamm_ref(:) = 0.0_pr

    CALL read_variable_setup_flags( Nspec )  ! Read adapt/save inputs for compressible variables
    
  END SUBROUTINE compressible_read_input_and_setup

  ! Read input for variable adaptation and save
  !  nspec_loc - number of species
  SUBROUTINE read_variable_setup_flags( nspec_loc )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nspec_loc
    
    adapt_den = 2
    CALL input_integer ('adapt_den', adapt_den,'default','  adapt_den: Adapt on density; 0 - none, 1 - const (scaleCoeff), 2 - dynamic' )
    IF ( adapt_den .GT. 0 ) THEN
       den_scale = 1.0_pr
       CALL input_real ('den_scale', den_scale,'default','  den_scale: Scale to use for density adaptation (scaleCoeff for dynamic)' )
    END IF
    
    adapt_mom = 2
    CALL input_integer ('adapt_mom',adapt_mom,'default','  adapt_den: Adapt on momentum; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_mom .GT. 0 ) THEN
       mom_scale = 1.0_pr
       CALL input_real ('mom_scale', mom_scale,'default','  mom_scale: Scale to use for momentum adaptation (scaleCoeff for dynamic)' )
    END IF
    
    adapt_eng = 2
    CALL input_integer ('adapt_eng',adapt_eng,'default','  adapt_den: Adapt on energy; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_eng .GT. 0 ) THEN
       eng_scale = 1.0_pr
       CALL input_real ('eng_scale', eng_scale,'default','  eng_scale: Scale to use for engergy adaptation (scaleCoeff for dynamic)' )
    END IF

    IF ( nspec_loc .GT. 1 ) THEN
       adapt_spc = 2
       CALL input_integer ('adapt_spc',adapt_spc,'default','  adapt_den: Adapt on species mass fraction; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
       IF ( adapt_spc .GT. 0 ) THEN
          spc_scale = 1.0_pr
          CALL input_real ('spc_scale', spc_scale,'default','  spc_scale: Scale to use for species fraction adaptation (scaleCoeff for dynamic)' )
       END IF
    ELSE
       adapt_spc = 0
    END IF
    
    adapt_prs = 0
    CALL input_integer ('adapt_prs',adapt_prs,'default','  adapt_prs: Adapt on pressure; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_prs .GT. 0 ) THEN
       prs_scale = 1.0_pr
       CALL input_real ('prs_scale', prs_scale,'default','  prs_scale: Scale to use for pressure adaptation (scaleCoeff for dynamic)' )
    END IF
    
    adapt_magvort = 0
    CALL input_integer ('adapt_magvort',adapt_magvort,'default','  adapt_magvort: Adapt on magnitude of vorticity; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_magvort .GT. 0 ) THEN
       magvort_scale = 1.0_pr
       CALL input_real ('magvort_scale', magvort_scale,'default','  magvort_scale: Scale to use for vorticity magnitude adaptation (scaleCoeff for dynamic)' )
    END IF
    save_magvort = .FALSE.
    CALL input_logical ('save_magvort', save_magvort,'default','  save_magvort: save magnitude of vorticity')

    adapt_strainnorm = 0
    CALL input_integer ('adapt_strainnorm',adapt_strainnorm,'default','  adapt_strainnorm: Adapt on strain rate tensor norm; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_strainnorm .GT. 0 ) THEN
       strainnorm_scale = 1.0_pr
       CALL input_real ('strainnorm_scale', strainnorm_scale,'default','  strainnorm_scale: Scale to use for strain rate tensor norm adaptation (scaleCoeff for dynamic)' )
    END IF
    save_strainnorm = .FALSE.
    CALL input_logical ('save_strainnorm', save_strainnorm,'default','  save_strainnorm: save strain rate tensor norm')

    adapt_temperature = 0
    CALL input_integer ('adapt_temperature',adapt_temperature,'default','  adapt_temperature: Adapt on temperature; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_temperature .GT. 0 ) THEN
       temperature_scale = 1.0_pr
       CALL input_real ('temperature_scale', temperature_scale,'default','  temperature_scale: Scale to use for temperature adaptation (scaleCoeff for dynamic)' )
    END IF
    save_temperature = .FALSE.
    CALL input_logical ('save_temperature', save_temperature,'default','  save_temperature: save temperature')
    
    adapt_vel = 0
    CALL input_integer ('adapt_vel',adapt_vel,'default','  adapt_vel: Adapt on velocity; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_vel .GT. 0 ) THEN
       vel_scale = 1.0_pr
       CALL input_real ('vel_scale', vel_scale,'default','  vel_scale: Scale to use for velocity adaptation (scaleCoeff for dynamic)' )
    END IF
    save_vel = .FALSE.
    CALL input_logical ('save_vel', save_vel,'default','  save_vel: save velocity components')
    
    adapt_vort = 0
    CALL input_integer ('adapt_vort',adapt_vort,'default','  adapt_vort: Adapt on vorticity; 0 - none, 1 - const (scaleCoeff), 2 - dynamic')
    IF ( adapt_vort .GT. 0 ) THEN
       vort_scale = 1.0_pr
       CALL input_real ('vort_scale', vort_scale,'default','  vort_scale: Scale to use for pressure adaptation (scaleCoeff for dynamic)' )
    END IF
    save_vort = .FALSE.
    CALL input_logical ('save_vort', save_vort,'default','  save_vort: save vorticity components')
    
    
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
       IF (adaptvelonly) THEN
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
  END FUNCTION calc_avg_visc()

  ! Calculate the mass averaged viscosity as a constant with respect to
  ! temperature
  FUNCTION calc_avg_visc_const( mass_fractions, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( nlocal ), INTENT(IN) :: mass_fractions
    REAL (pr), DIMENSION( nlocal ) :: calc_avg_visc_const
  END FUNCTION calc_avg_visc_const

  ! Calculate the mass averaged viscosity using Sutherland's law
  FUNCTION calc_avg_visc_Sutherland( temperature, mass_fractions, nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION( nlocal ), INTENT(IN) :: temperature, mass_fractions
    REAL (pr), DIMENSION( nlocal ) :: calc_avg_visc_Sutherland
  END FUNCTION calc_avg_visc_Sutherland

END MODULE equations_compressible
