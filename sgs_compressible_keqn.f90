!
! SGS models for compressible flows
!

MODULE SGS_compressible_keqn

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
  USE error_handling

  PUBLIC :: &
    keqn_compress_read_input, &
    keqn_compress_setup_pde, &              ! Set up the variable counts
    keqn_compress_finalize_setup_pde, &     ! Set up the pde variable mappings (adapt, interpolate, save, etc.)
    keqn_compress_model_setup, &
    keqn_compress_rhs, &
    keqn_compress_drhs, &
    keqn_compress_drhs_diag, &
    calc_keqn_eddy_visc

  INTEGER, PRIVATE :: adaptk_compress
  REAL (pr), PRIVATE :: ksgs_compress_scale

  ! Constant Smagorinsky Coefficients
  REAL (pr), PRIVATE :: &
    Cs_in           = 0.0_pr, &
    Ciso_in         = 0.0_pr, &
    Pra_t_in        = 0.0_pr, &
    Sc_t_in         = 0.0_pr, & 
    C_f_in          = 0.0_pr, &
    C_diss_sol_in   = 0.0_pr, &
    C_diss_dilat_in = 0.0_pr, &
    C_pi_in         = 0.0_pr

  ! Ksgs-based model
  REAL (pr), DIMENSION(:), ALLOCATABLE, PRIVATE :: Cs, Pra_t, C_f, C_diss_sol, C_diss_dilat, C_pi

  REAL (pr), DIMENSION(1:2), PRIVATE :: &
    Cs_limit           = (/0.0_pr,0.0_pr/), &
    Ciso_limit         = (/0.0_pr,0.0_pr/), &
    Pra_t_limit        = (/0.0_pr,0.0_pr/), &
    Sc_t_limit         = (/0.0_pr,0.0_pr/), & 
    C_f_limit          = (/0.0_pr,0.0_pr/), &
    C_diss_sol_limit   = (/0.0_pr,0.0_pr/), &
    C_diss_dilat_limit = (/0.0_pr,0.0_pr/), &
    C_pi_limit        = (/0.0_pr,0.0_pr/)

  INTEGER, PRIVATE :: &
    Cs_type           = 0, &
    Pra_t_type        = 0, & 
    q_coeff_type      = 1, & 
    Sc_t_type         = 0, & 
    C_f_type          = 0, & 
    C_diss_sol_type   = 0, & 
    C_diss_dilat_type = 0, & 
    C_pi_type        = 0

  LOGICAL, PRIVATE :: filt_C, preclip_K

CONTAINS

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE keqn_compress_read_input()
    IMPLICIT NONE

    call input_integer ('adaptk_compress',adaptk_compress,'stop',' adaptk_compress: adapt on the compressible rho*ksgs variable') 
    ! ERIC: make sure these scales are added
    call input_real ('ksgs_compress_scale',ksgs_compress_scale,'stop','ksgs_compress_scale: Scale coefficient if ksgs is to be adapted on')

    ! Coefficient types
    call input_integer ('Cs_type',Cs_type,'stop', &
      ' Cs_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
    IF(Cs_type .LT. 0 .OR. Cs_type .GT. 3) CALL error('Invalid selection for Cs_type')

    call input_integer ('Pra_t_type',Pra_t_type,'stop', &
      ' Pra_t_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
    IF(Pra_t_type.LT. 0 .OR. Pra_t_type .GT. 3) CALL error('Invalid selection for Pra_t_type')

    call input_integer ('q_coeff_type',q_coeff_type,'stop', &
      ' q_coeff_type ! 1 - 3, coefficient for turbulent heat flux model (Pra_t,1/Pra_t, kappa_s)')
    IF(q_coeff_type .LT. 1 .OR. q_coeff_type.GT. 3) CALL error('Invalid selection for q_coeff_type')

    call input_integer ('Sc_t_type',Sc_t_type,'stop', &
      ' Sc_t_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
    IF( Sc_t_type.LT. 0 .OR. Sc_t_type .GT. 1) CALL error('Invalid selection for Sc_t_type (0-off or 1-const)')

    call input_integer ('C_f_type',C_f_type,'stop', &
      ' C_f_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient, 10 for DSM')
    IF(C_f_type.LT. 0 .OR. C_f_type .GT. 3) CALL error('Invalid selection for C_f_type')

    call input_integer ('C_diss_sol_type',C_diss_sol_type,'stop', &
      ' C_diss_sol_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
    IF(C_diss_sol_type .LT. 0 .OR. C_diss_sol_type .GT. 3) CALL error('Invalid selection for C_diss_sol_type')

    call input_integer ('C_diss_dilat_type',C_diss_dilat_type,'stop', &
      ' C_diss_dilat_type ! 0 - 5, Type (off, constant, dynamic/clipped, dynamic) of coefficient')
    IF(C_diss_dilat_type.LT. 0 .OR. C_diss_dilat_type .GT. 3) CALL error('Invalid selection for C_diss_dilat_type')

    call input_integer ('C_pi_type',C_pi_type,'stop', &
      ' C_pi_type ! 0 - 3, Type (off, constant, dynamic/clipped, dynamic) of coefficient, 10 for YBIII')
    IF(C_pi_type .LT. 0 .OR. C_pi_type .GT. 3) CALL error('Invalid selection for c_pi_type')

    ! Fixed coefficients
    call input_real ('Cs_in',Cs_in,'stop', &
      ' Cs_in ! Eddy viscosity coefficient (for set coefficient)')

    call input_real ('Ciso_in',Ciso_in,'stop', &
      ' Ciso_in ! Eddy viscosity coefficient for modeled isotropic part (for set coefficient)')

    call input_real ('Pra_t_in',Pra_t_in,'stop', &
      ' Pra_t_in ! Turbulent Prandtl number (for set coefficient)')

    call input_real ('Sc_t_in',Sc_t_in,'stop', &
      ' Sc_t_in ! Turbulent Schmidt number (for set coefficient)')

    call input_real ('C_f_in',C_f_in,'stop', &
      ' C_f_in ! SGS transport coefficient (for set coefficient)')

    call input_real ('C_diss_sol_in',C_diss_sol_in,'stop', &
      ' C_diss_sol_in ! SGS dissipation coefficient (for set coefficient)')

    call input_real ('C_diss_dilat_in',C_diss_dilat_in,'stop', &
      ' C_diss_dilat_in ! SGS dilatational dissipation coefficient (for set coefficient)')

    call input_real ('C_pi_in',C_pi_in,'stop', &
      ' C_pi_in ! SGS pressure dilatation coefficient (for set coefficient)')
          
    ! Limits on dynamic coefficients
    call input_real_vector ('Cs_limit',           Cs_limit(1:2),2,'stop',           ' Cs_limit: limits on the dynamic coefficient Cs')  
    call input_real_vector ('Ciso_limit',         Ciso_limit(1:2),2,'stop',         ' Ciso_limit: limits on the dynamic coefficient Ciso')  
    call input_real_vector ('Pra_t_limit',        Pra_t_limit(1:2),2,'stop',        ' Pra_t_limit: limits on the dynamic coefficient Pra_t')  
    call input_real_vector ('Sc_t_limit',         Sc_t_limit(1:2),2,'stop',         ' Sc_t_limit: limits on the dynamic coefficient Sc_t')  
    call input_real_vector ('C_f_limit',          C_f_limit(1:2),2,'stop',          ' C_f_limit: limits on the dynamic coefficient C_f')  
    call input_real_vector ('C_diss_sol_limit',   C_diss_sol_limit(1:2),2,'stop',   ' C_diss_sol_limit: limits on the dynamic coefficient C_diss_sol')  
    call input_real_vector ('C_diss_dilat_limit', C_diss_dilat_limit(1:2),2,'stop', ' C_diss_dilat_limit: limits on the dynamic coefficient C_diss_dilat')  
    call input_real_vector ('C_pi_limit',         C_pi_limit(1:2),2,'stop',         ' C_pi_limit: limits on the dynamic coefficient C_pi')  

    IF ( Cs_limit(1) .GT. Cs_limit(2) ) CALL error('Invalid limits on Cs')
    IF ( Ciso_limit(1) .GT. Ciso_limit(2) )  CALL error('Invalid limits on C_iso')
    IF ( Pra_t_limit(1) .GT. Pra_t_limit(2) ) CALL error('Invalid limits on Pra_t')
    IF ( Sc_t_limit(1) .GT. Sc_t_limit(2) ) CALL error('Invalid limits on Sc_t')
    IF ( C_f_limit(1) .GT. C_f_limit(2) )  CALL error('Invalid limits on C_f')
    IF ( C_diss_sol_limit(1) .GT. C_diss_sol_limit(2) ) CALL error('Invalid limits on C_diss_sol')
    IF ( C_diss_dilat_limit(1) .GT. C_diss_dilat_limit(2) ) CALL error('Invalid limits on C_diss_dilat')
    IF ( C_pi_limit(1) .GT. C_pi_limit(2) ) CALL error('Invalid limits on C_pi')


    call input_logical ('filt_C', filt_C, 'stop', &
      ' filt_C ! use lowpass filtering for pseudo-volume averaging of coefficients')

    call input_logical ('preclip_K', preclip_K, 'stop', &
      ' preclip_K ! clip Ksgs to positive values in pre-processing')

    call input_logical ('deltaMij',deltaMij,'stop', &
      '  deltaMij, Mij definition including delta^2')

  END SUBROUTINE keqn_compress_read_input

   !  Setup the compressible pde equations, registering all of the variables
   SUBROUTINE  keqn_compress_setup_pde () 
      USE variable_mapping
      IMPLICIT NONE
      
      IF (par_rank.EQ.0) THEN
        PRINT * ,''
         PRINT *, '******************* Setting up PDE ******************'
         PRINT * ,'            USING COMPRESSIBLE K-EQN LES MODEL'
         PRINT *, '*****************************************************'
      END IF

      CALL register_var( 'Rho_Ksgs',  integrated=.TRUE.,  adapt=(/adaptk_compress .GT. 0,adaptk_compress .GT. 0/),   interpolate=(/.TRUE.,.TRUE./), &
          exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )

   END SUBROUTINE  keqn_compress_setup_pde



   !  Setup the compressible pde equations: set mappings (indices, adapt, interpolate, save)
   !    start_integrated: indice in u-array to start the contiguous block of integrated compressible equations 
   !    start_additional: indice in u-array to start the contiguous block of additional compressible variables 
   SUBROUTINE  keqn_compress_finalize_setup_pde()
      USE variable_mapping
      IMPLICIT NONE

      n_var_K = get_index('Rho_Ksgs')
   
   END SUBROUTINE  keqn_compress_finalize_setup_pde

    !
    ! Intialize sgs model
    ! This routine is called once in the first
    ! iteration of the main time integration loop.
    ! weights and model filters have been setup for first loop when this routine is called.
    !
  SUBROUTINE keqn_compress_model_setup( nlocal )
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

    ! Set up Ksgs model: ERIC: some of these might not be needed since we have turb dissipation
    IF ( nlocal /= nlocal_last) THEN
      IF( ALLOCATED(Cs) )             DEALLOCATE( Cs )
                                      ALLOCATE(   Cs(1:nlocal) )

      IF( ALLOCATED(Pra_t) )          DEALLOCATE( Pra_t )
                                      ALLOCATE(   Pra_t(1:nlocal) )

      IF( ALLOCATED(C_f) )            DEALLOCATE( C_f )
                                      ALLOCATE(   C_f(1:nlocal) )

      IF( ALLOCATED(C_diss_sol) )     DEALLOCATE( C_diss_sol )
                                      ALLOCATE(   C_diss_sol(1:nlocal) )

      IF( ALLOCATED(C_diss_dilat) )   DEALLOCATE( C_diss_dilat )
                                      ALLOCATE(   C_diss_dilat(1:nlocal) )

      IF( ALLOCATED(C_pi) )           DEALLOCATE( C_pi )
                                      ALLOCATE(   C_pi(1:nlocal) )
    END IF

    nlocal_last = nlocal
  END SUBROUTINE  keqn_compress_model_setup


  SUBROUTINE keqn_compress_rhs(sgs_rhs,u_integrated, meth )
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_rhs
    INTEGER, INTENT(IN) :: meth 

  END SUBROUTINE keqn_compress_rhs


  SUBROUTINE keqn_compress_Drhs(sgs_Drhs, u_p, u_prev, meth )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_Drhs

  END SUBROUTINE keqn_compress_Drhs

  SUBROUTINE keqn_compress_Drhs_diag(sgs_diag,u_prev,meth)
    USE variable_mapping
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: sgs_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

  END SUBROUTINE keqn_compress_Drhs_diag

  ! Keqn based eddy viscosity 
  FUNCTION calc_keqn_eddy_visc( u_in ) 
    USE equations_compressible 
    USE variable_mapping 
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u_in

    REAL(pr), DIMENSION(nwlt,dim) :: v 
    REAL (pr), DIMENSION(nwlt,dim*(dim+1)/2) :: s_ij
    REAL (pr), DIMENSION(nwlt)               :: smod
    REAL (pr), DIMENSION(nwlt)               :: calc_keqn_eddy_visc
    INTEGER :: i,l

    ! Calculate the eddy viscosity
    calc_keqn_eddy_visc(:) = 0.0_pr 

  END FUNCTION calc_keqn_eddy_visc

END MODULE SGS_compressible_keqn

