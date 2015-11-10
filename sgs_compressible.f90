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

  PUBLIC :: &
    sgs_compress_read_input, &
    sgs_compress_setup_pde, &              ! Set up the variable counts
    sgs_compress_finalize_setup_pde, &     ! Set up the pde variable mappings (adapt, interpolate, save, etc.)
    sgs_compress_pre_process, & 
    sgs_compress_post_process, &
    sgs_compress_rhs, &
    sgs_compress_drhs, &
    sgs_compress_drhs_diag, &
    sgs_compress_additional_vars, &


  INTEGER, PRIVATE :: adaptk_compress

! Model numbers
  INTEGER, PROTECTED :: sgsmodel_compress = 0
  INTEGER, PARAMETER:: sgsmodel_compress_none  = 0 ! 0 - none 
  INTEGER, PARAMETER:: sgsmodel_compress_fixSM = 1 ! 1 - fixed parameter Smagorinsky (fixSM)
  INTEGER, PARAMETER:: sgsmodel_compress_ksgs  = 2 ! 2 - Dynamic k-equation (Chai 2012) 

  LOGICAL, PUBLIC :: use_comp_eddy_viscosity = .FALSE. 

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

    IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN
    END IF
    IF ( sgsmodel_compress .EQ. sgsmodel_compress_ksgs  ) THEN
        call input_integer ('adaptk_compress',adaptk_compress,'stop',' adaptk_compress: adapt on the compressible rho*ksgs variable') 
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

      IF ( sgsmodel_compress .EQ. sgsmodel_compress_fixSM ) THEN
        ! k_sgs 
        CALL register_var( 'Rho_Ksgs',  integrated=.TRUE.,  adapt=(/adaptk_compress .GT. 0,adaptk_compress .GT. 0/),   interpolate=(/.TRUE.,.TRUE./), &
            exact=(/.FALSE.,.FALSE./),   saved=.TRUE., req_restart=.TRUE. )
      END IF

   END SUBROUTINE  sgs_compress_setup_pde () 



   !  Setup the compressible pde equations: set mappings (indices, adapt, interpolate, save)
   !    start_integrated: indice in u-array to start the contiguous block of integrated compressible equations 
   !    start_additional: indice in u-array to start the contiguous block of additional compressible variables 
   SUBROUTINE  sgs_compress_finalize_setup_pde()
      USE variable_mapping
      IMPLICIT NONE

      n_var_K = get_index('Rho_Ksgs')
   
    END SUBROUTINE  sgs_compress_finalize_setup_pde

  SUBROUTINE  sgs_compress_pre_process
    USE field
    IMPLICIT NONE
  END SUBROUTINE  sgs_compress_pre_process

  SUBROUTINE  sgs_compress_post_process
    USE field
    IMPLICIT NONE
  END SUBROUTINE sgs_compress_post_process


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
    IMPLICIT NONE

    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE sgs_compress_additional_vars




END MODULE SGS_compressible
