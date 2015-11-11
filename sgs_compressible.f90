!
! SGS models for compressible flows
!

MODULE SGS_compressible

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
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
  USE input_file_reader
  USE equations_compressible 
  USE sgs_util 

  PUBLIC :: &
    sgs_compress_read_input, &
    sgs_compress_setup_pde, &              ! Set up the variable counts
    sgs_compress_finalize_setup_pde, &     ! Set up the pde variable mappings (adapt, interpolate, save, etc.)
    sgs_compress_model_setup, &
    sgs_compress_rhs, &
    sgs_compress_drhs, &
    sgs_compress_drhs_diag, &
    sgs_compress_additional_vars, &
    sgs_compress_force

  PRIVATE :: &
    calc_fixed_eddy_viscosity              ! Calculate fixed coefficient smagorinsky eddy viscosity 

  INTEGER, PRIVATE :: adaptk_compress

  ! Eddy viscosity
  LOGICAL, PRIVATE :: save_eddy_visc
  INTEGER, PRIVATE :: n_var_mu_t  

  ! Constant Coefficient Smagorinsky
  REAL (pr), PRIVATE :: pr_turb, sc_turb, cs_input

! Model numbers
  INTEGER, PROTECTED :: sgsmodel_compress = 0
  INTEGER, PARAMETER :: sgsmodel_compress_none  = 0 ! 0 - none 
  INTEGER, PARAMETER :: sgsmodel_compress_fixSM = 1 ! 1 - fixed parameter Smagorinsky (fixSM)
  INTEGER, PARAMETER :: sgsmodel_compress_ksgs  = 2 ! 2 - Dynamic k-equation (Chai 2012) 

CONTAINS

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE sgs_compress_read_input()
    USE error_handling
    IMPLICIT NONE

    sgsmodel_compress = 0
    call input_integer ('sgsmodel_compress',sgsmodel_compress,'default',' sgsmodel_compress: Selection of compressible SGS model to use.  See sgs_compressible.f90 for options.') 

    IF ( dim .LT. 3 .AND. sgsmodel_compress .NE. sgsmodel_compress_none ) CALL error("Cannot use compressible LES models for dimensionality other than 3")

    IF ( sgsmodel_compress .GT. 0 ) THEN
      IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN
        call input_real ('pr_turb',pr_turb,'stop',' pr_turb: Fixed turbulent Prandtl number' ) 
        call input_real ('sc_turb',sc_turb,'stop',' sc_turb: Fixed turbulent Schmidt number' ) 
        call input_real ('cs_input',cs_input,'stop',' cs_input: Fixed Smagorinsky coefficient' ) 
      END IF
      IF ( sgsmodel_compress .EQ. sgsmodel_compress_ksgs  ) THEN
          call input_integer ('adaptk_compress',adaptk_compress,'stop',' adaptk_compress: adapt on the compressible rho*ksgs variable') 
      END IF

      IF( use_comp_eddy_visc ) THEN 
        call input_logical ('save_eddy_visc',save_eddy_visc,'stop','save_eddy_visc: save the eddy viscosity (mu_T)') 
      END IF

    END IF
  END SUBROUTINE sgs_compress_read_input

   !  Setup the compressible pde equations, registering all of the variables
   SUBROUTINE  sgs_compress_setup_pde () 
      USE variable_mapping
      IMPLICIT NONE
      
      IF (par_rank.EQ.0) THEN
        PRINT * ,''
         PRINT *, '******************* Setting up PDE ******************'
         PRINT * ,'            USING COMPRESSIBLE SCALES MODEL'
         PRINT *, '*****************************************************'
      END IF

      ! Set flag from compressible equations module over whether to use the eddy viscosity ERIC: is there a more elegant way to deal with this?
      IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM .OR. & 
            sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
        use_comp_eddy_visc = .TRUE.
      END IF

      IF( use_comp_eddy_visc .AND. save_eddy_visc ) THEN 
        CALL register_var( 'Mu_turb',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.FALSE.,.FALSE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.FALSE. )
      END IF

      IF ( sgsmodel_compress .EQ. sgsmodel_compress_ksgs ) THEN
        ! k_sgs 
        CALL register_var( 'Rho_Ksgs',  integrated=.TRUE.,  adapt=(/adaptk_compress .GT. 0,adaptk_compress .GT. 0/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
      END IF

   END SUBROUTINE  sgs_compress_setup_pde



   !  Setup the compressible pde equations: set mappings (indices, adapt, interpolate, save)
   !    start_integrated: indice in u-array to start the contiguous block of integrated compressible equations 
   !    start_additional: indice in u-array to start the contiguous block of additional compressible variables 
   SUBROUTINE  sgs_compress_finalize_setup_pde()
      USE variable_mapping
      IMPLICIT NONE

      n_var_mu_t = get_index('Mu_turb')
      n_var_K = get_index('Rho_Ksgs')
   
   END SUBROUTINE  sgs_compress_finalize_setup_pde

    !
    ! Intialize sgs model
    ! This routine is called once in the first
    ! iteration of the main time integration loop.
    ! weights and model filters have been setup for first loop when this routine is called.
    !
  SUBROUTINE sgs_compress_model_setup( nlocal )
    USE wlt_trns_vars      ! indx_DB 
    USE wlt_trns_mod       ! delta_from_mask
    USE curvilinear
    USE parallel
    USE equations_compressible_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER, SAVE        :: nlocal_last = 0
    INTEGER              :: i, k, ii, j, j_df, wlt_type, face_type, idim
    REAL (pr)            :: tmp1, tmp2

    ! Allocate eddy viscosity terms in the compressible equations
    IF ( use_comp_eddy_visc .AND. nlocal /= nlocal_last) THEN

      IF( ALLOCATED(mu_turb) )         DEALLOCATE( mu_turb )
                                       ALLOCATE(   mu_turb(1:nlocal) )

      IF( ALLOCATED(kk_turb) )         DEALLOCATE( kk_turb )
                                       ALLOCATE(   kk_turb(1:nlocal) )

      IF( ALLOCATED(bD_turb) )         DEALLOCATE( bD_turb )
      IF( Nspec > 1          )         ALLOCATE(   bD_turb(1:nlocal) )
                                 
    END IF
    
    ! Setup filter widths 
    CALL sgs_delta_setup( nlocal )
    
    nlocal_last = nlocal
  END SUBROUTINE  sgs_compress_model_setup


  SUBROUTINE sgs_compress_rhs(sgs_rhs,u_integrated, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_rhs
    INTEGER, INTENT(IN) :: meth 

  END SUBROUTINE sgs_compress_rhs


  SUBROUTINE sgs_compress_Drhs(sgs_Drhs, u_p, u_prev, meth )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_Drhs

  END SUBROUTINE sgs_compress_Drhs

  SUBROUTINE sgs_compress_Drhs_diag(sgs_diag,u_prev,meth)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

  END SUBROUTINE sgs_compress_Drhs_diag

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE sgs_compress_additional_vars( t_local, flag )
    USE field
    USE equations_compressible_vars
    IMPLICIT NONE

    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

    IF( use_comp_eddy_visc .AND. save_eddy_visc ) THEN 
      u(:,n_var_mu_t) = mu_turb(:) 
    END IF

  END SUBROUTINE sgs_compress_additional_vars


  ! Pre processing: any calculation of terms or coefficients static for the whole timestep
  SUBROUTINE  sgs_compress_force ( u_in, nlocal)
    USE util_vars        ! dA
    USE parallel
    USE variable_mapping 
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in

    IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN 
      CALL calc_fixed_eddy_viscosity(u_in)
    END IF

  END SUBROUTINE sgs_compress_force


  ! Constant Ceofficient Smagorinsky 
  SUBROUTINE calc_fixed_eddy_viscosity( u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    USE error_handling 
    USE equations_compressible_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in

    REAL(pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod
    INTEGER :: i,l


    ! Calculate modulus of strain rate
    DO i = 1,dim
       v(1:nwlt,i) = u_in(1:nwlt,n_mom(i)) / u_in(1:nwlt,n_den)
    END DO
    CALL Sij( v, nwlt, s_ij, smod, .TRUE.) 

    ! Calculate the eddy viscosity
    mu_turb(:) = u_in(:,n_den) * ( delta(:) * cs_input )**2 * smod(:)

    
    ! Calculation of conductivity. Reuse of smod
    smod(:) = cp_in(Nspec) !cp_Nspec 
    IF (Nspec>1) smod(:) = (1.0_pr-SUM(u_in(:,n_spc(1):n_spc(Nspecm)),DIM=2)/u_in(:,n_den))*cp_in(Nspec) !cp_Nspec
    DO l=1,Nspecm
       smod(:) = smod(:) + u_in(:,n_spc(l))/u_in(:,n_den)*cp_in(l) !cp
    END DO

    kk_turb(:) = smod(:) * mu_turb(:) / pr_turb
    IF(Nspec>1) bD_turb(:) = mu_turb(:) / sc_turb

    CALL print_extrema ( mu_turb, nwlt, "mu_turb" )
    CALL print_extrema ( kk_turb, nwlt, "kk_turb" )
    IF(Nspec>1)CALL print_extrema ( bD_turb, nwlt, "bd_turb" )

  END SUBROUTINE calc_fixed_eddy_viscosity

END MODULE SGS_compressible
