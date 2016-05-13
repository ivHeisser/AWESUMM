MODULE URANS_compressible
  ! URANS models for compressible turbulence
  ! Boulder, 10 May 2016
  
  USE precision
  USE input_file_reader
  USE io_3D_vars
  USE pde
  USE variable_mapping 
  USE share_consts
  USE share_kry
  USE util_mod
  USE vector_util_mod
  USE wavelet_filters_vars
  USE wavelet_filters_mod
  USE spectra_module
  USE SGS_util 
  USE equations_compressible 


  INTEGER, PROTECTED :: n_var_KD                 ! location of Kdiss/Komeg in u array
  INTEGER, PROTECTED :: URANS_TimeIntegrationType, N_URANS_TimeIntegration
  INTEGER   :: SGS_Homogeneity                   ! 0 - Incompressible Homogeneous Isotropic Turbulence,   1 - Incompressible External Flow 

  INTEGER   :: Prod_index                        ! 0 - SS (unaltered), 1 - SW (Kato-Launder) , 2 - WW (Menter)
  INTEGER   :: mdl_form

  LOGICAL   :: adaptKD, lowRe_flag
  LOGICAL   :: print_URANS_stats                   ! if true SGS stats will be printed

  REAL (pr) :: C_nu_art_k
  REAL (pr) :: total_resolved_diss, total_sgs_diss
  REAL (pr) :: total_Ksgs, Ksgs_init, total_Kdiss, Kdiss_init, Ksgs_min, Kdiss_min, delta_n
  REAL (pr) :: C0_RANS, C1_RANS, C2_RANS, C3_RANS, C4_RANS, C5_RANS, C6_RANS     ! constant parameters

  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nuK
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: ASTAR, BSTAR, CSTAR            
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nutK 

! Adaptive eps
!  LOGICAL :: model_rescale   ! if .TRUE. - rescale model
  REAL(pr):: Psgs_diss                 ! Percent SGS dissipation

CONTAINS

  
  SUBROUTINE  URANS_compressible_setup ()
  ! In SGS_setup() we setup all the varaibles necessary for SGS 
  ! The following variables must be setup in this routine: n_var_SGS
    USE parallel
    IMPLICIT NONE
    
    !register_var( var_name, integrated, adapt, interpolate, exact, saved, req_restart, FRONT_LOAD )

    IF( sgsmodel == compressible_KEPS ) THEN
      n_var_SGS = 2 ! two scalars Ksgs, Kdiss
      CALL register_var( 'Ksgs        ', .TRUE., adapt=(/.FALSE.,adaptK/), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      CALL register_var( 'Kdiss       ', .TRUE., adapt=(/.FALSE.,adaptKD/), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
    ELSE IF( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      n_var_SGS = 2 ! two scalars Ksgs, Komeg
      CALL register_var( 'Ksgs        ', .TRUE., adapt=(/.FALSE.,adaptK/), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
      CALL register_var( 'Komeg       ', .TRUE., adapt=(/.FALSE.,adaptKD/), interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE. )
    ELSE
      n_var_SGS = 0
    END IF    
    
  END SUBROUTINE URANS_compressible_setup

  ! get the indices alloted to sgs variables
  SUBROUTINE  URANS_compressible_finalize_setup ()
    USE parallel
    IMPLICIT NONE
    INTEGER :: i

    IF( sgsmodel == compressible_KEPS) THEN
      n_var_K = get_index('Ksgs           ' )
      n_var_KD = get_index('Kdiss           ' )
    ELSE IF( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      n_var_K = get_index('Ksgs           ' )
      n_var_KD = get_index('Komeg           ' )
    END IF

    IF( sgsmodel == compressible_KEPS .OR. sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
      scaleCoeff(n_var_K)  = 1.0_pr
      scaleCoeff(n_var_KD)  = 1.0_pr
    END IF

    ! set up semi-implicit integration: TODO: get Oleg's sign off
    ! this index is used for updating velocity in time integration procedure when SGS force is NOT treated EXPLICITLY
    IF( sgsmodel == compressible_KEPS )  THEN
      N_URANS_TimeIntegration = get_index('Kdiss           ' ) ! the last variable with non-zero sgs_force
    ELSE IF( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET )  THEN
      N_URANS_TimeIntegration = get_index('Komeg           ' ) ! the last variable with non-zero sgs_force
    ELSE
      N_URANS_TimeIntegration = n_integrated
    END IF

    IF (par_rank.EQ.0) THEN
       PRINT * ,''; PRINT * ,''
       PRINT *, 'PRINT   from   SUBROUTINE SGS_setup'
       PRINT *, '************** Setting up SGS module ****************'
       PRINT * ,' SGS module'
       PRINT *, '*****************************************************'
       PRINT *, 'n_var_SGS         = ',  n_var_SGS
       PRINT *, '- - - - - - - - - - - - - - - - - -'
       PRINT *, 'n_integrated      = ',n_integrated 
!       PRINT *, 'n_time_levels     = ',n_time_levels !no longer in use, left for backward compatibility        
!       PRINT *, 'n_var_time_levels = ',n_var_time_levels !no longer in use, left for backward compatibility        
       PRINT *, 'n_var_additional  = ',n_var_additional   
       PRINT *, 'n_var             = ',n_var 
       PRINT *, 'n_var_exact       = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
       PRINT *, 'N_URANS_TimeIntegration = ',N_URANS_TimeIntegration 
    END IF

  
  END SUBROUTINE URANS_compressible_finalize_setup



  SUBROUTINE  URANS_compressible_read_input()
  !
  ! read variables from input file for this user case 
  !
     USE parallel
     IMPLICIT NONE

     INTEGER   :: io_status, eps_status
     REAL (pr) :: tmp_eps     

     REAL (pr) :: Re
     
     call input_real ('Re',Re,'stop',' Re: Reynolds Number')

     print_URANS_stats = .FALSE.
     call input_logical ('print_URANS_stats', print_URANS_stats, 'default', &
        ' !if true SGS statisitics will be printed')

     call input_integer ('SGS_mdl_form',mdl_form,'stop', &
        ' SGS_mdl_form,  only relevant to sgsmodel > 3')

     call input_integer ('URANS_TimeIntegrationType',URANS_TimeIntegrationType,'stop', &
        ' URANS_TimeIntegrationType of URANS term: 0 - explicit 1st order, 1 - semi-implicit 1st order, 2 - semi-implicit 2nd order')

     SGS_Homogeneity = 1
     call input_integer ('SGS_Homogeneity', SGS_Homogeneity, 'stop', ' SGS_Homogeneity (SGS problem type):  0 - Incompressible HIT,   1 - Incompressible External Flow')

     adaptK = .FALSE.
     call input_logical ('adaptK',adaptK,'default', &
                         'adaptK, Adapt on sgs kinetic energy Ksgs')

     adaptKD = .FALSE.
     call input_logical ('adaptKD',adaptKD,'default', &
                         'adaptKD, Adapt on Kdiss/Komeg')

     Prod_index = 0
     call input_integer ('Prod_index',Prod_index,'default', &
                         'Index for turbulence production (0:SS,1:SW,2:WW)')

     lowRe_flag = .FALSE.
     call input_logical ('lowRe_flag',lowRe_flag,'default', &
                         'lowRe_flag, low-Reynolds formulation for wall bounded turbulence')

     C_nu_art_k = 0.0_pr
     call input_real ('C_nu_art_k',C_nu_art_k,'default', &
                      'C_nu_art_k, ksgs artificial dissipation coefficient')

     IF( sgsmodel == compressible_KEPS ) THEN

      Ksgs_init = 0.00015_pr
      call input_real ('Ksgs_init_KEPS',Ksgs_init,'default', &
                       'Ksgs_init, initial positive value for Ksgs')

      Ksgs_min = 0.000000001_pr
      call input_real ('Ksgs_min_KEPS',Ksgs_min,'default', &
                       'Ksgs_min, minimum value for Ksgs')

      Kdiss_init = 0.00001_pr
      call input_real ('Kdiss_init_KEPS',Kdiss_init,'default', &
                       'Kdiss_init, initial positive value for Kdiss')

      Kdiss_min = 0.000000001_pr
      call input_real ('Kdiss_min_KEPS',Kdiss_min,'default', &
                       'Kdiss_min, minimum value for Kdiss')

      C0_RANS = 0.09_pr
      call input_real ('C0_RANS_KEPS',C0_RANS,'default', &
                       'C0_RANS, constant parameter for nu_t definition')

      C1_RANS = 1.44_pr
      call input_real ('C1_RANS_KEPS',C1_RANS,'default', &
                       'C1_RANS, first constant parameter at RHS of Kdiss equation')

      C2_RANS = 1.92_pr
      call input_real ('C2_RANS_KEPS',C2_RANS,'default', &
                       'C2_RANS, second constant parameter at RHS of Kdiss equation')

      C3_RANS = 1.0_pr
      call input_real ('C3_RANS_KEPS',C3_RANS,'default', &
                       'C3_RANS, constant parameter for turbulent diffusion of Ksgs')

      C4_RANS = 1.0_pr/1.3_pr
      call input_real ('C4_RANS_KEPS',C4_RANS,'default', &
                       'C4_RANS, constant parameter for turbulent diffusion of Kdiss')

     ELSEIF( sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN

      Ksgs_init = 0.0000015_pr
      call input_real ('Ksgs_init_KOME',Ksgs_init,'default', &
        '  Ksgs_init, initial positive value for Ksgs')

      Ksgs_min = 0.000000001_pr
      call input_real ('Ksgs_min_KOME',Ksgs_min,'default', &
                       'Ksgs_min, minimum value for Ksgs')

      Kdiss_init = 0.00001_pr
      call input_real ('Kdiss_init_KOME',Kdiss_init,'default', &
                       'Kdiss_init, initial positive value for Komeg')

      Kdiss_min = 0.0001_pr
      call input_real ('Kdiss_min_KOME',Kdiss_min,'default', &
                       'Kdiss_min, minimum value for Komeg')

      delta_n = MINVAL(h(J_MX,:))
      call input_real ('delta_n',delta_n,'default', &
                       'delta_n: minimum wall-normal spacing')

      C0_RANS = 9.0_pr/100.0_pr
      call input_real ('C0_RANS_KOME',C0_RANS,'default', &
                       'C0_RANS, constant parameter for nu_t definition')

      C1_RANS = 5.0_pr/9.0
      call input_real ('C1_RANS_KOME',C1_RANS,'default', &
                       'C1_RANS, first constant parameter at RHS of Komeg equation')

      C2_RANS = 3.0_pr/40.0_pr
      call input_real ('C2_RANS_KOME',C2_RANS,'default', &
                       'C2_RANS, second constant parameter at RHS of Komeg equation')

      C3_RANS = 0.5_pr
      call input_real ('C3_RANS_KOME',C3_RANS,'default', &
                       'C3_RANS, constant parameter for turbulent diffusion of Ksgs')

      C4_RANS = 0.5_pr
      call input_real ('C4_RANS_KOME',C4_RANS,'default', &
                       'C4_RANS, constant parameter for turbulent diffusion of Komeg')

      C5_RANS = 0.5_pr
      call input_real ('C5_RANS_KOME',C5_RANS,'default', &
                       'C5_RANS, constant parameter for cross-diffusion of Komeg')
      C6_RANS = 8.0_pr/9.0_pr
      call input_real ('C6_RANS_KOME',C6_RANS,'default', &
                       'C6_RANS, turbulent Prandtl number')

     END IF


   END SUBROUTINE  URANS_compressible_read_input





  SUBROUTINE URANS_compressible_initial_conditions (u_in, nlocal, ne_local, t_local, scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u_in
    REAL (pr)                                              :: scl(1:n_var),scl_fltwt
    REAL (pr),                              INTENT (IN)    :: t_local


    ! 
    ! Initialize scalars if we are starting from a file, but this is not a restart from a restart file.
    !
    IF ( sgsmodel == compressible_KEPS .AND. IC_restart_mode.EQ.3 ) THEN
!       u_in(:,n_var_K) = Ksgs_init
!       u_in(:,n_var_KD) = Kdiss_init
    ELSE IF ( sgsmodel == compressible_KOME .AND. IC_restart_mode.EQ.3 ) THEN
!       u_in(:,n_var_K) = Ksgs_init
!       u_in(:,n_var_KD) = Kdiss_init
    ELSE IF ( sgsmodel == compressible_KOMET .AND. IC_restart_mode.EQ.3 ) THEN
!       u_in(:,n_var_K) = Ksgs_init
!       u_in(:,n_var_KD) = Kdiss_init
    END IF
!    model_rescale = .FALSE. ! set it to .FALSE. during initial condition or restart, 
                        ! and to .TRUE. during time integartion

  END SUBROUTINE URANS_compressible_initial_conditions



  SUBROUTINE URANS_algebraic_BC (Lu, u_in, nlocal, ne_local, jlev, meth)
    !--Defines default SGS boundary conditions for the URANS eqns
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u_in

  END SUBROUTINE URANS_algebraic_BC

  SUBROUTINE URANS_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines default SGS boundary conditions for the URANS eqns
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

  END SUBROUTINE URANS_algebraic_BC_diag

  SUBROUTINE URANS_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Defines default SGS boundary conditions for the URANS eqns
    IMPLICIT NONE
    INTEGER,                                INTENT (IN)    :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

  END SUBROUTINE URANS_algebraic_BC_rhs



  SUBROUTINE URANS_compressible_rhs ( int_rhs, u_integrated, meth )

    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs
    INTEGER, INTENT(IN) :: meth 

    INTEGER :: i, j, k, l, idim, ie, shift, tempintd, jshift
    REAL (pr), DIMENSION (ne*dim,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,2*dim) :: F
    REAL (pr), DIMENSION (1:ng,dim*(dim+1)/2) :: S_ij, S0_ij, tau_ij
    REAL (pr), DIMENSION (1:ng) :: Smod

    INTEGER, DIMENSION(dim,dim) :: ij2k
    INTEGER :: dimp1, dimp2, dimp3, nS
    REAL (pr), DIMENSION (ng,dim+2) :: v               ! velocity components + k + omega

    REAL (pr), DIMENSION (ng) :: cross, prod

    ! ============= SANITY CHECKS =======================================
    IF(Nspec > 1) THEN
       IF (par_rank.EQ.0) PRINT*,'ERROR: the URANS module is not set up for multple species, requires modification'
       STOP
    END IF 
    IF(MAXVAL(ABS(int_rhs(n_eng*ng+1:ne*ng))) > 0.0_pr) THEN
      IF(par_rank .EQ. 0) PRINT *,'ERROR URANS compressible rhs: int_rhs /= 0'
      STOP
    END IF
    !===================================================================

    PRINT *, 'URANS rhs'
    PAUSE

    dimp1 = dim + 1
    dimp2 = dim + 2
    dimp3 = dim + 3
    nS = dim*(dim+1)/2

    !
    !-- Form right hand side of the two URANS equations
    !

    DO i = 1, dim
       v(:,i) = u_integrated(:,n_mom(i)) / u_integrated(:,n_den)        ! u_i
    END DO
    v(:,dimp1) = (u_integrated(:,n_eng)-0.5_pr*SUM(u_integrated(:,n_mom(1):n_mom(dim))**2,DIM=2)/u_integrated(:,n_den))/(cp_in(Nspec)-R_in(Nspec))/u_integrated(:,n_den)  !Temperature
    v(:,dimp2) = u_integrated(:,n_var_K) / u_integrated(:,n_den)        ! k
    v(:,dimp3) = u_integrated(:,n_var_KD) / u_integrated(:,n_den)       ! omega

    CALL c_diff_fast( v(:,1:dimp3), du(1:dimp3,:,:), d2u(1:dimp3,:,:), j_lev, ng, meth, 10, dimp3, 1, dimp3 )  

    cross(:) = C5_RANS*MAX(0.0_pr,SUM(du(dimp2,:,1:dim)*du(dimp3,:,1:dim),DIM=2))*u_integrated(:,n_den)/v(:,dimp3)

    CALL Sij_velgrad( du(1:dim,:,1:dim), ng, S_ij,  Smod, .FALSE.)
    CALL Sij_velgrad( du(1:dim,:,1:dim), ng, S0_ij, Smod, .TRUE.)

    prod(:) = 2.0_pr*u_integrated(:,n_var_K)/v(:,dimp3)
    DO idim = 1,nS
       tau_ij(:,idim) = prod(:)*S0_ij(:,idim)
    END DO
    DO idim = 1, dim	
       tau_ij(:,idim) = tau_ij(:,idim) - 2.0_pr/REAL(dim,pr)*u_integrated(:,n_var_K)
    END DO

    prod(:) = SUM( tau_ij(:,1:dim)*S_ij(:,1:dim), DIM=2) + 2.0_pr*SUM( tau_ij(:,dim+1:nS)*S_ij(:,dim+1:nS), DIM=2)
          
    k = dim
    DO i = 1, dim
       ij2k(i,i) = i 
       DO j = i+1, dim
          k= k + 1
          ij2k(i,j)=k
          ij2k(j,i)=k
       END DO
    END DO
    DO i = 1, dim
       DO j = 1, dim
          PRINT *, i,j, ij2k(i,j)
       END DO
    END DO
    PAUSE
    

!!$    F(:,:) = 0.0_pr
!!$    DO j = 1, dim
!!$       jshift=ne*(j-1)
!!$       DO i = 1, dim
!!$          F(:,n_mom(i)+jshift) = tau_ij(:,ij2k(i,j)) !rho*tau_turb_ij 
!!$       END DO
!!$       F(:,n_eng+jshift) =  cp_in(Nspec)/R_in(Nspec)*u_integrated(:,n_var_K)/v(:,dimp3)/C6_RANS*du(dimp1,:,j)  !  Cp/R mu_t/Pr_t*dT/dx_j
!!$F(:,n_eng+jshift) + 2.0_pr/3.0_pr*props(:,1)*p(:)*v(:,j) * d2u(j,:,j) - F_compress * props(:,2)*du(dim+1,:,j) * d2u(2,:,j)  
!!$       F(:,n_var_K+jshift) = ( mu_in(Nspec)*u_integrated(:,n_den) + C3_RANS*u_integrated(:,n_var_K)/v(:,dimp2) ) * du(dimp1,:,j)                        
!!$       F(:,n_var_KD+jshift) = (  mu_in(Nspec)*u_integrated(:,n_den) + C4_RANS*u_integrated(:,n_var_K)/v(:,dimp2) ) * du(dimp2,:,j)                        
!!$    END DO

    tempintd=2*dim
    CALL c_diff_fast(F(:,1:tempintd), du(1:tempintd,:,:), d2u(1:tempintd,:,:), j_lev, ng, meth, 10, tempintd, 1, tempintd)  !du(i,:,k)=dF_ij/dx_k

    DO j = 1, dim
       jshift=ne*(j-1)
       DO i = 1, ne
          shift=(i-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + du(i+jshift,:,j)        ! dF_ij/dx_j
       END DO
    END DO

    shift=(n_var_K-1)*ng
    int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + prod(:) - C0_RANS*u_integrated(:,n_var_K)*v(:,dimp2)                                                             

    shift=(n_var_KD-1)*ng
    int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + C1_RANS*prod(:)*v(:,dimp2)/v(:,dimp1)- C2_RANS*u_integrated(:,n_var_KD)*v(:,dimp2) + cross(:)                                                           

  END SUBROUTINE URANS_compressible_rhs















  SUBROUTINE OLD_URANS_compressible_rhs (user_rhs, u_integrated, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated   ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER            :: ie, shift
    INTEGER, PARAMETER :: meth=1

    REAL (pr) :: tmp1, tmp2

    !Note: derivatives are passed to take adantage of vector wavelet transform.  They can be done in this subroutine as well.
    
    !adds SGS force into the equations
    DO ie = 1, dim
!    DO ie = 1, n_integrated-n_var_SGS
       shift=(ie-1)*ng
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + sgs_mdl_force(:,ie)
    END DO

    IF ( par_rank == 0 ) PRINT*,'....in URANS_compressible_rhs '

    IF( sgsmodel == compressible_KEPS ) THEN
       CALL compressible_KEPS_rhs (user_rhs, u_integrated, du, d2u)
    ELSE IF( sgsmodel == compressible_KOME ) THEN
       CALL compressible_KOME_rhs (user_rhs, u_integrated, du, d2u)
    ELSE IF( sgsmodel == compressible_KOMET ) THEN
       CALL compressible_KOMET_rhs (user_rhs, u_integrated, du, d2u)
    END IF

  END SUBROUTINE OLD_URANS_compressible_rhs



  SUBROUTINE OLD_URANS_compressible_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc
    IMPLICIT NONE
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du         ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u        ! 2nd derivatives for u 
    INTEGER,                            INTENT(IN)    :: meth

    IF ( par_rank == 0 ) PRINT*,'....in URANS_compressible_Drhs '

    !--Form right hand side of Navier--Stokes equations
    IF( sgsmodel == compressible_KEPS ) THEN
       CALL compressible_KEPS_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    ELSE IF( sgsmodel == compressible_KOME ) THEN
       CALL compressible_KOME_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    ELSE IF( sgsmodel == compressible_KOMET ) THEN
       CALL compressible_KOMET_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    END IF

  END SUBROUTINE OLD_URANS_compressible_Drhs



  SUBROUTINE OLD_URANS_compressible_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
    IMPLICIT NONE
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT) :: du, d2u
    INTEGER,                          INTENT (IN)   :: meth

    INTEGER :: ie, shift

    IF ( par_rank == 0 ) PRINT*,'....in URANS_compressible_Drhs_diag '
    
    IF( sgsmodel == compressible_KEPS ) THEN
       CALL compressible_KEPS_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    ELSE IF( sgsmodel == compressible_KOME ) THEN
       CALL compressible_KOME_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    ELSE IF( sgsmodel == compressible_KOMET ) THEN
       CALL compressible_KOMET_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    END IF

  END SUBROUTINE OLD_URANS_compressible_Drhs_diag





  SUBROUTINE URANS_compressible_stats ( u_in ,j_mn, startup_flag)
    USE util_vars        ! dA
    USE parallel
    USE io_3D_vars
   !USE fft_module
   !USE spectra_module
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u_in
    INTEGER ,                            INTENT (IN) :: j_mn, startup_flag 
    
    CHARACTER (LEN=256)  :: filename
   !CHARACTER (LEN=256)  :: file_out
    INTEGER              :: outputfileUNIT
    INTEGER :: n_var_mask   ! variable for penalization mask 
    INTEGER              :: count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
    REAL (pr)            :: ttke, tmp1
    LOGICAL , SAVE       :: start = .TRUE.

    
    ! only proc 0 writes the file
    IF (par_rank.EQ.0) THEN
       filename = TRIM(res_path)//TRIM(file_gen)//'case_turb.log'
      !PRINT *,' SGS_stats, logging at proc #0 to : ', filename
    END IF

    ! Find the TKE and ... if the dA weights have been allocated (and it is
    ! assumed that if they are allocated they have been calculated)

    IF( ALLOCATED(dA) ) THEN

       !
       ! volume-averaged resolved kinetic energy
       !
       ttke = 0.5_pr * SUM( dA(:)*SUM(u_in(:,1:dim)**2,DIM=2) ) /sumdA_global
       CALL parallel_global_sum( REAL=ttke )
 
       !
       ! volume-averaged Ksgs and Kdiss (fluid domain)
       !
       IF( sgsmodel == compressible_KEPS .OR. sgsmodel == compressible_KOME .OR. sgsmodel == compressible_KOMET ) THEN
          IF (imask_obstacle) THEN
             n_var_mask      = get_index('Mask    ')  
!             IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *,' n_var_mask = ', n_var_mask, sumdA_global
             total_Ksgs = SUM(dA(:)*u_in(:,n_var_K)*(1.0_pr-u_in(:,n_var_mask)))/(sumdA_global-5.0_pr)   !should be sumdA_global-height*length 
             CALL parallel_global_sum( REAL=total_Ksgs )
             total_Kdiss = SUM(dA(:)*u_in(:,n_var_KD)*(1.0_pr-u_in(:,n_var_mask)))/(sumdA_global-5.0_pr)   !should be sumdA_global-height*length
             CALL parallel_global_sum( REAL=total_Kdiss )
          END IF
       ELSE
          total_Ksgs          = 0.0_pr
          total_Kdiss         = 0.0_pr
       END IF
       
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *,' SGS_STATS'
          PRINT *,'***********************************************'
          WRITE(*,'(" (Approximate) TKE =",E12.5)')  ttke
          IF(sgsmodel >= compressible_KEPS .AND. sgsmodel <= compressible_KOMET) &
               WRITE(*,'(" (Approximate) TKsgs =",E12.5," TKsgs/TKE=",E12.5)')  total_Ksgs, total_Ksgs/ttke
          PRINT *,' total_resolved_diss = ',total_resolved_diss
          PRINT *,' total_sgs_diss = ',total_sgs_diss
       END IF
       
       !
       ! percentage of SGS dissipation
       !
       IF((total_resolved_diss+total_sgs_diss) /= 0.0) THEN
          Psgs_diss = 100._pr*total_sgs_diss/(total_resolved_diss+total_sgs_diss)
       ENDIF

       !
       ! active points on masks
       !
       IF( ALLOCATED(u_g_mdl_gridfilt_mask ) ) THEN
          tmp1 = SUM(u_g_mdl_gridfilt_mask)
          CALL parallel_global_sum( REAL=tmp1 )
          count_u_g_mdl_gridfilt_mask = INT( tmp1 )
       ELSE
          count_u_g_mdl_gridfilt_mask = -1
       ENDIF

       IF( ALLOCATED(u_g_mdl_testfilt_mask ) ) THEN
          tmp1 = SUM(u_g_mdl_testfilt_mask)
          CALL parallel_global_sum( REAL=tmp1 )
          count_u_g_mdl_testfilt_mask = INT( tmp1 )
       ELSE
          count_u_g_mdl_testfilt_mask = -1
       ENDIF

       IF (verb_level.GT.0 .AND. par_rank.EQ.0) THEN
          PRINT *,' # points on grid filt mask = ', count_u_g_mdl_gridfilt_mask
          PRINT *,' # points on test filt mask = ', count_u_g_mdl_testfilt_mask
          PRINT *,'***********************************************'
          PRINT *,''
       END IF

       !
       ! output on file (only proc 0 writes the file)
       !
       IF (par_rank.EQ.0) THEN
          outputfileUNIT = 157
          OPEN (UNIT = outputfileUNIT, FILE =filename, STATUS='unknown',&
               POSITION='APPEND')
         !PRINT *,'SGS_stats(), start = ', start 
          IF( start ) THEN
             write(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( a )' ) &
             '%Time       avg_tke            0             ttl_res_diss   ttl_sgs_diss   gridfilt_mask  testfilt_mask  Psgs_diss     avg_Ksgs       eps      ttl_neg_sgs_diss  backscatter_frac  ttl_Leonard_diss  ttl_residual_diss  avg_Kdiss'
          END IF
          start = .FALSE.
          write(UNIT=outputfileUNIT,ADVANCE='YES' , &
               FMT='(  5(e14.7 , '' '') , 2(i14 , '' ''), 8(e14.7 , '' ''))' ) &
               t, ttke, 0.0_pr, total_resolved_diss, total_sgs_diss, &
               count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask, Psgs_diss, total_Ksgs, eps, 0.0_pr, &
               0.0_pr, 0.0_pr, 0.0_pr, total_Kdiss
          CLOSE(UNIT = outputfileUNIT)
       END IF

    END IF

  END SUBROUTINE URANS_compressible_stats


  !
  ! Intialize sgs model
  ! This routine is called once in the first
  ! iteration of the main time integration loop.
  ! weights and model filters have been setup for first loop when this routine is called.
  !
  SUBROUTINE URANS_compressible_model_setup( nlocal )
    USE wlt_trns_vars      ! indx_DB 
    USE wlt_trns_mod       ! delta_from_mask
    USE curvilinear
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    
    INTEGER, SAVE        :: nlocal_last = 0
    INTEGER              :: i, k, ii, j, j_df, wlt_type, face_type, idim
    REAL (pr)            :: tmp1, tmp2

!    model_rescale = .TRUE.  ! set it to .TRUE. during time integartion 
                            ! and to .FALSE. during initial condition or restart,

    IF( nlocal /= nlocal_last) THEN

       IF (verb_level.GT.0 .AND. par_rank.EQ.0) &
           PRINT *,' Reallocating sgs_mdl_force(1:nlocal, n_integrated) ', nlocal,n_integrated

       IF( ALLOCATED(sgs_mdl_force) )  DEALLOCATE( sgs_mdl_force )
                                       ALLOCATE(   sgs_mdl_force(1:nlocal, n_integrated) )
   
       IF( ALLOCATED(delta) )       DEALLOCATE( delta )
                                    ALLOCATE(   delta(1:nlocal) )

       IF( ALLOCATED(nutK) )        DEALLOCATE( nutK )
                                    ALLOCATE(   nutK(1:nlocal) ); nutK = 0.0_pr

       IF( ALLOCATED(nuK) )         DEALLOCATE( nuK )
                                    ALLOCATE(   nuK(1:nlocal) ); nuK = 0.0_pr

       IF( ALLOCATED(ASTAR) )       DEALLOCATE( ASTAR )
                                    ALLOCATE(   ASTAR(1:nlocal) ); ASTAR = 1.0_pr

       IF( ALLOCATED(BSTAR) )       DEALLOCATE( BSTAR )
                                    ALLOCATE(   BSTAR(1:nlocal) ); BSTAR = 1.0_pr

       IF( ALLOCATED(CSTAR) )       DEALLOCATE( CSTAR )
                                    ALLOCATE(   CSTAR(1:nlocal) ); CSTAR = 1.0_pr

    END IF

    sgs_mdl_force = 0.0_pr ! setting SGS force to zero for different SGS_TimeIntegrationType
    
    !
    ! this part to find grid-filter local width delta(:)
    !
    ! this is for uniform mesh, for streched meshes use DB_get_all_local_h
    
    IF( COUNT(u_g_mdl_gridfilt_mask==1.0_pr) == nwlt ) THEN
       DO j = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                      delta(i) = PRODUCT(h(j_df,1:dim))**(1.0_pr/REAL(dim,pr))
                   END DO
                END DO
             END DO
          END DO
       END DO
    ELSE
       CALL delta_from_mask(delta,u_g_mdl_gridfilt_mask,nlocal)
    END IF
    
    IF( ANY(transform_dir(1:dim)>0) ) THEN
       delta = calc_jacobian_determinant( curvilinear_jacobian, dim, nwlt)**(1.0_pr/REAL(dim,pr))*delta
    END IF
    
    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( delta(:) )
       tmp2 = MAXVAL( delta(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX delta  = ', tmp1, tmp2
    END IF
    
    nlocal_last = nlocal

  END SUBROUTINE URANS_compressible_model_setup



  !
  ! calculate sgs model forcing term
  ! user_sgs_force is called int he beginning of each times step in time_adv_cn().
  ! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
  ! where nlocal should be nwlt.
  ! 
  ! Accesses u from field module, 
  !          j_lev from wlt_vars module,
  !
  SUBROUTINE  URANS_compressible_force ( u_in, nlocal, Re_number )
    USE util_vars        ! dA
    USE parallel
    IMPLICIT NONE

    INTEGER,                                    INTENT (IN)    :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in

    INTEGER                              :: idim, i, j, k,  ie, deriv_meth_sgs
    REAL (pr), DIMENSION (dim*(dim+1)/2,nlocal,dim)  :: du, d2u
    REAL (pr), DIMENSION (1:nlocal,dim*(dim+1)/2)    :: tau_ij 
    REAL (pr), DIMENSION (nlocal)        :: nu_t !turbulent eddy viscosity 
    REAL(pr)                             :: tmp1, tmp2, Re_number
    LOGICAL,   SAVE                      :: init_flag = .TRUE. !true if we are initializing the model

    
    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          WRITE(*,'(A)') "  "
          WRITE(*,'(A)') "Debug In sgs_force()" 
       END IF
       DO i=1,n_integrated
          tmp1 = MINVAL(u_in(:,i))
          tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(u_in(:,i)) = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          WRITE(*,'(A)') "END Debug In sgs_force()"
          WRITE(*,'(A)') "  "
       END IF
    ENDIF


    !OLEG: functionality, lit IC_init flag needs to be added here, so we can initialise these
!    IF(  IC_restart .OR. IC_from_file) init_flag = .FALSE. !if the same model is used for IC_from_file
    IF(  IC_restart) init_flag = .FALSE.
    deriv_meth_sgs = 1  ! define deriviative method to use (see c_diff_fast )

    !This is commented out to restart from non LDM case...  
    ! IF( IC_restart )  init_flag = .FALSE. ! use save Ilm Imm if we restarted..
    IF(  IC_restart_mode .EQ. 3 ) init_flag = .FALSE.

    !
    ! Find total resolved diss even if we are not using a model
    !

    CALL Sij( u_in(1:nlocal,1:dim) ,nlocal, tau_ij(:,1:dim*(dim+1)/2), nu_t, .TRUE. )
    ! for now:    tau_ij = S_ij    and   nu_t = SQRT( twoSijSij )

    total_resolved_diss = nu*SUM( dA*nu_t**2 )
    CALL parallel_global_sum( REAL=total_resolved_diss )
    IF (par_rank.EQ.0) PRINT *,'total resolved dissipation', total_resolved_diss

    IF (verb_level.GT.0 .AND. par_rank.EQ.0) &
        PRINT *,'eddy viscosity SGS model = ', sgsmodel
    
    !find nu_t turbulent eddy viscosity
    nu = 1.0_pr/Re_number
    SELECT CASE (sgsmodel)
    CASE (compressible_KEPS)      
       CALL URANS_compressible_KEPS_model ( u_in, tau_ij, nu_t,  nlocal, init_flag, lowRe_flag, nu ) 
    CASE (compressible_KOME)     
       CALL URANS_compressible_KOME_model ( u_in, tau_ij, nu_t,  nlocal, init_flag, lowRe_flag, nu ) 
    CASE (compressible_KOMET)   
       CALL URANS_compressible_KOMET_model ( u_in, tau_ij, nu_t,  nlocal, init_flag, lowRe_flag, nu ) 
    CASE DEFAULT
       IF (par_rank.EQ.0) PRINT *, 'Error, Unknown model type in sgs_mdl_force(), sgsmodel = ', sgsmodel
       IF (par_rank.EQ.0) PRINT *,' Exiting ...'
       CALL parallel_finalize; STOP
    END SELECT

    !find d(tau_ij)/dx_j
    CALL c_diff_fast(tau_ij(:,1:dim*(dim+1)/2), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, dim*(dim+1)/2, 1, dim*(dim+1)/2)
    sgs_mdl_force(:,1:dim) = 0.0_pr
    k = 0
    DO i = 1, dim
       sgs_mdl_force(:,i) = sgs_mdl_force(:,i) + du(i,:,i)                                 ! d tau_ii/dx_i
       DO j = i+1, dim
          k = k+1
          sgs_mdl_force(:,i) = sgs_mdl_force(:,i) + du(dim+k,:,j)                          ! d tau_ij/dx_j
          sgs_mdl_force(:,j) = sgs_mdl_force(:,j) + du(dim+k,:,i)                          ! d tau_ji/dx_i= d tau_ij/dx_i  
       END DO
    END DO

    init_flag = .FALSE.

  END SUBROUTINE URANS_compressible_force



  !****************************************************************************************
  !*                                 KOMET Model (13:KOMET)
  !****************************************************************************************

  SUBROUTINE compressible_KOMET_rhs (user_rhs, u_integrated, du, d2u)
    !--Form rhs for both k and ktau equations
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)                   :: duk

    INTEGER            :: shift, shift1, idim
    INTEGER, PARAMETER :: meth=1

    REAL (pr)  :: tmp1, tmp2

    ! Note: derivatives are passed to take adantage of vector wavelet transform
    ! They can be done in this subroutine as well

    ! evaluating nu_t = Ksgs*Ktau
    nutK(:) = u_integrated(:,n_var_K)*u_integrated(:,n_var_KD)

    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_K) inKOMET_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_KD) inKOMET_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( u_integrated(:,n_var_K) )
!       tmp2 = MAXVAL( u_integrated(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_Ksgs(:) inKOMET_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( u_integrated(:,n_var_KD) )
!       tmp2 = MAXVAL( u_integrated(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_Komeg(:) inKOMET_rhs=', tmp1, tmp2
       tmp1 = MINVAL( nutK(:) )
       tmp2 = MAXVAL( nutK(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_nutK(:) inKOMET_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( nuK(:) )
!       tmp2 = MAXVAL( nuK(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_nuK(:)/nu inKOMET_rhs=', tmp1/nu, tmp2/nu
    END IF

     ! Ksgs equation
     shift=(n_var_K-1)*ng
     DO idim = 1, dim
        duk(:,idim) = nutK(:)*du(n_var_K,:,idim)*C3_RANS 
     END DO
     user_rhs(shift+1:shift+ng) = -SUM(u_integrated(:,1:dim)*du(n_var_K,:,1:dim),DIM=2) &
                                + ( nu + nuK(:) )*SUM(d2u(n_var_K,:,:),2) &
                                + div(duk,ng,j_lev,meth)

     ! Ktau equation
     shift1=(n_var_KD-1)*ng
     DO idim = 1, dim
        duk(:,idim) = nutK(:)*du(n_var_KD,:,idim)*C4_RANS
     END DO
     user_rhs(shift1+1:shift1+ng) = -SUM(u_integrated(:,1:dim)*du(n_var_KD,:,1:dim),DIM=2) &
                                  + ( nu + nuK(:) )*SUM(d2u(n_var_KD,:,:),2) &
                                  + div(duk,ng,j_lev,meth) 

     IF( mdl_form == 0 ) THEN  ! Frozen forcing

      ! sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*u_in(:,n_var_K)/u_in(:,n_var_KD) 
      ! sgs_mdl_force(:,n_var_KD) = - C1_RANS*smod2(:)*u_in(:,n_var_KD)**2 + C2_RANS                    

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + sgs_mdl_force(:,n_var_K)
       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD)

     ELSEIF ( mdl_form == 1 ) THEN  ! Frozen strain-rate

       ! sgs_mdl_force(:,n_var_K) = smod2(:)
       ! sgs_mdl_force(:,n_var_KD) = smod2(:)

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
                                  + nutK(:)*sgs_mdl_force(:,n_var_K) &
                                  - C0_RANS*u_integrated(:,n_var_K)/u_integrated(:,n_var_KD)

       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) &
                                    - C1_RANS*sgs_mdl_force(:,n_var_KD)*u_integrated(:,n_var_KD)**2 + C2_RANS

    END IF

    ! additional diffusion term for Ktau equation (Kok 2000)
    nutK(:) = SUM(du(n_var_KD,:,1:dim)*du(n_var_KD,:,1:dim),DIM=2)
    user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) - 2.0_pr*(nu/u_integrated(:,n_var_KD)+C4_RANS*u_integrated(:,n_var_K))*nutK(:)

    ! cross-diffusion term for Ktau equation (Kok 2000)
    nutK(:) = SUM(du(n_var_K,:,1:dim)*du(n_var_KD,:,1:dim),DIM=2)
    user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) + C5_RANS*MIN(0.0_pr,nutK(:))*u_integrated(:,n_var_KD)

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( nutK(:) )
       tmp2 = MAXVAL( nutK(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_cross(:) inKOMET_rhs=', tmp1, tmp2
    END IF


  END SUBROUTINE compressible_KOMET_rhs


  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  SUBROUTINE compressible_KOMET_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    !--Form Drhs for both k and ktau equations
    IMPLICIT NONE
    INTEGER,                            INTENT(IN)    ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du     ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u    ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ng,dim)                     :: duk
    REAL (pr), DIMENSION (1:ng)                       :: nut_prev

    INTEGER            :: ie, shift, shift1, idim

    REAL (pr)  :: tmp1, tmp2

    ! evaluating nu_t = Ksgs*Ktau at previous time
    nut_prev(:) = u_prev(:,n_var_K)*u_prev(:,n_var_KD)
    ! evaluating nu_t variation 
    nutK(:) = u(:,n_var_K)*u_prev(:,n_var_KD)+u(:,n_var_KD)*u_prev(:,n_var_K)

    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_K) inKOME_Drhs=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_KD) inKOME_Drhs=', tmp1, tmp2
       tmp1 = MINVAL( nut_prev(:) )
       tmp2 = MAXVAL( nut_prev(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX nut_prev(:) inKOME_Drhs=', tmp1, tmp2
!       tmp1 = MINVAL( nutK(:) )
!       tmp2 = MAXVAL( nutK(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX nutK(:) inKOME_Drhs=', tmp1, tmp2
    END IF

     shift=(n_var_K-1)*ng
     ie = n_var_K
     DO idim = 1, dim
        duk(:,idim) = ( nut_prev(:)*du(ie,:,idim) + nutK(:)*du(ne+ie,:,idim) )*C3_RANS
     END DO
     user_Drhs(shift+1:shift+ng) = - SUM(u_prev(:,1:dim)*du(ie,:,1:dim),DIM=2) - SUM(u(:,1:dim)*du(ne+ie,:,1:dim),DIM=2) & 
                                   + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) + div(duk,ng,j_lev,meth)

     shift1=(n_var_KD-1)*ng
     ie = n_var_KD
     DO idim = 1, dim
        duk(:,idim) = ( nut_prev(:)*du(ie,:,idim) + nutK(:)*du(ne+ie,:,idim) )*C4_RANS
     END DO
     user_Drhs(shift1+1:shift1+ng) = - SUM(u_prev(:,1:dim)*du(ie,:,1:dim),DIM=2) - SUM(u(:,1:dim)*du(ne+ie,:,1:dim),DIM=2) & 
                                     + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) + div(duk,ng,j_lev,meth)

     IF( mdl_form == 0 ) THEN  ! Frozen forcing

       ! sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*u_in(:,n_var_K)/u_in(:,n_var_KD) 
       ! sgs_mdl_force(:,n_var_KD) = - C1_RANS*smod2(:)*u_in(:,n_var_KD)**2 + C2_RANS                    

     ELSEIF ( mdl_form == 1 ) THEN  ! Frozen strain-rate

       ! sgs_mdl_force(:,n_var_K) = smod2(:)
       ! sgs_mdl_force(:,n_var_KD) = smod2(:)

       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) & 
                                   + nutK(:)*sgs_mdl_force(:,n_var_K) &
                                   - C0_RANS*( u(:,n_var_K)*u_prev(:,n_var_KD) - u_prev(:,n_var_K)*u(:,n_var_KD) )/u_prev(:,n_var_KD)**2

       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng) & 
                                     - C1_RANS*sgs_mdl_force(:,n_var_KD)*2.0_pr*u_prev(:,n_var_KD)*u(:,n_var_KD)

     END IF

    ! additional diffusion term for Ktau equation (Kok 2000)

    user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng)  &
       - 2.0_pr*(C4_RANS*nutK(:)*SUM(du(ne+n_var_KD,:,1:dim)*du(ne+n_var_KD,:,1:dim),DIM=2)  &
       + 2.0_pr*(nu+C4_RANS*nut_prev(:))*SUM(du(ne+n_var_KD,:,1:dim)*du(n_var_KD,:,1:dim),DIM=2)  &
       - (nu+C4_RANS*nut_prev(:))*SUM(du(ne+n_var_KD,:,1:dim)*du(ne+n_var_KD,:,1:dim),DIM=2)*u(:,n_var_KD)/u_prev(:,n_var_KD))/u_prev(:,n_var_KD)

    ! cross-diffusion term for Ktau equation (Kok 2000)

    nutK(:) = SUM(du(ne+n_var_K,:,1:dim)*du(ne+n_var_KD,:,1:dim),DIM=2)

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( nutK(:) )
       tmp2 = MAXVAL( nutK(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_cross(:) inKOME_Drhs=', tmp1, tmp2
    END IF

    WHERE ( nutK(:) < 0.0_pr )  & 
       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng)  &
       + C5_RANS*(SUM(du(ne+n_var_KD,:,1:dim)*du(n_var_K,:,1:dim),DIM=2) + SUM(du(n_var_KD,:,1:dim)*du(ne+n_var_K,:,1:dim),DIM=2))*u_prev(:,n_var_KD)  &
       + C5_RANS*nutK(:)*u(:,n_var_KD)

  END SUBROUTINE compressible_KOMET_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE compressible_KOMET_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    !--Form Drhs_diag for both k and ktau equations
    IMPLICIT NONE
    INTEGER,                          INTENT(IN)    :: meth
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)                   :: duk

    INTEGER :: ie, shift, shift1, idim

    REAL (pr)  :: tmp1, tmp2

    shift=(n_var_K-1)*ng
    shift1=(n_var_KD-1)*ng

    ! evaluating nu_t at prev_timestep = Ksgs*Ktau
    nutK(:) = u_prev_timestep(shift+1:shift+ng)*u_prev_timestep(shift1+1:shift1+ng)

    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_K) inKOME_Drhs_diag=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_KD) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( nutK(:) )
       tmp2 = MAXVAL( nutK(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_nutK(:) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_K,:,1) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_K,:,1) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_K,:,1) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_K,:,2) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_K,:,2) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_K,:,2) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_KD,:,1) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_KD,:,1) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_KD,:,1) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_KD,:,2) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_KD,:,2) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_KD,:,2) inKOME_Drhs_diag=', tmp1, tmp2
    ENDIF

    CALL c_diff_diag(du, duk, j_lev, ng, meth, meth, -01)
    DO idim = 1, dim
       duk(:,idim) = nutK(:)*duk(:,idim)*C3_RANS
    END DO
    user_Drhs_diag(shift+1:shift+ng) = ( nu + nuK(:) )*SUM(d2u,2) + SUM(duk(:,1:dim),DIM=2)

    duk = duk*C4_RANS/C3_RANS   ! the diagonal form is the same up to the constant multiplier
    user_Drhs_diag(shift1+1:shift1+ng) =  ( nu + nuK(:) )*SUM(d2u,2) + SUM(duk(:,1:dim),DIM=2)

    DO idim = 1, dim
        user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - u_prev_timestep((idim-1)*ng+1:idim*ng)*du(:,idim) 
        user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) - u_prev_timestep((idim-1)*ng+1:idim*ng)*du(:,idim) 
    END DO

    IF( mdl_form == 0 ) THEN  ! Frozen forcing

       ! sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*u_in(:,n_var_K)/u_in(:,n_var_KD) 
       ! sgs_mdl_force(:,n_var_KD) = - C1_RANS*smod2(:)*u_in(:,n_var_KD)**2 + C2_RANS                    

    ELSEIF ( mdl_form == 1 ) THEN  ! Frozen strain-rate

       ! sgs_mdl_force(:,n_var_K) = smod2(:)
       ! sgs_mdl_force(:,n_var_KD) = smod2(:)

       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  &
                                        + sgs_mdl_force(:,n_var_K)*u_prev_timestep(shift1+1:shift1+ng)  & 
                                        - C0_RANS/u_prev_timestep(shift1+1:shift1+ng) 

       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng)  &
                                          - C1_RANS*sgs_mdl_force(:,n_var_KD)*2.0_pr*u_prev_timestep(shift1+1:shift1+ng) 

    END IF

    ! additional diffusion term for Ktau equation (Kok 2000)

    user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng)  &
      -2.0_pr*(C4_RANS*u_prev_timestep(shift+1:shift+ng)*SUM(du_prev_timestep(n_var_KD,:,1:dim)*du_prev_timestep(n_var_KD,:,1:dim),DIM=2)  &
      +2.0_pr*(nu+C4_RANS*nutK(:))*SUM(du_prev_timestep(n_var_KD,:,1:dim)*du(:,1:dim),DIM=2)  &
      -(nu+C4_RANS*nutK(:))*SUM(du_prev_timestep(n_var_KD,:,1:dim)*du_prev_timestep(n_var_KD,:,1:dim),DIM=2)/u_prev_timestep(shift1+1:shift1+ng))/u_prev_timestep(shift1+1:shift1+ng)

    ! cross-diffusion term for Ktau equation (Kok 2000)
    nutK(:) = SUM(du_prev_timestep(n_var_K,:,1:dim)*du_prev_timestep(n_var_KD,:,1:dim),DIM=2)

!    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( nutK(:) )
!       tmp2 = MAXVAL( nutK(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_cross(:) inKOME_Drhs_diag=', tmp1, tmp2
!    END IF

    WHERE ( nutK(:) < 0.0_pr )  &
         user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng)  &
         + C5_RANS*SUM(du_prev_timestep(n_var_K,:,1:dim)*du(:,1:dim),DIM=2)*u_prev_timestep(shift1+1:shift1+ng)  &
         + C5_RANS*nutK(:)

  END SUBROUTINE compressible_KOMET_Drhs_diag


  !
  ! In this routine we calculate nu_t (k-omega model) based on the current values of Ksgs and Komeg
  ! and calculate the RHS forcing for the convection of Ksgs and Komeg for the next time step.
  ! init_flag - true if we are initializing the model
  !
  ! INPUT:  tau_ij = Sij (based on u>eps+adj)   and    nu_t = Smod = sqrt(2SijSij)
  !
  SUBROUTINE URANS_compressible_KOMET_model( u_in, tau_ij, nu_t, nlocal, init_flag, lowRe_flag, nu )
    USE util_vars        ! dA 
    USE parallel
    IMPLICIT NONE
    INTEGER,                                    INTENT (IN)    :: nlocal
    LOGICAL,                                    INTENT (IN)    :: init_flag  ! true if we are initializing the model
    LOGICAL,                                    INTENT (IN)    :: lowRe_flag ! true if low-Reynolds correction
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,dim*(dim+1)/2), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal),            INTENT (INOUT) :: nu_t

    REAL (pr), DIMENSION (1:nlocal,3-MOD(dim,3))  :: W
    REAL (pr), DIMENSION (1:nlocal)    :: smod2, Wmod, Re_t
    REAL (pr)                          :: tmp1, tmp2, nu
    INTEGER                            :: i, ie

    !constant parameters for damping functions (low-Re correction)
    REAL (pr)  :: RB = 8.0_pr, RK = 6.0_pr, RW = 2.61_pr
    !constant parameter for stress-limiter = sqrt(0.09)*8/7 (Wilcox)
    REAL (pr)  :: Clim = 0.34285714_pr
    REAL (pr)  :: Clim2 = 10.0_pr

    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_KOMET_model()" 
       END IF
       DO i=1,n_integrated
          tmp1 = MINVAL(u_in(:,i)); tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(u_in(:,i)) = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_KOMET_model()"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF

    IF(sgsmodel /= compressible_KOMET ) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'sgsmodel should be 13 to call sgs_KOMET_model()'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF

    IF( init_flag ) THEN
       u_in(:,n_var_K) = Ksgs_init
       u_in(:,n_var_KD) = Kdiss_init
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *, 'Initialized Ksgs and Ktau at...', Ksgs_init, Kdiss_init
    END IF

    !
    ! save Smod^2 (input nu_t was Smod)
    !
    smod2(:) = nu_t(:)**2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( smod2(:) )
       tmp2 = MAXVAL( smod2(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX input smod2(:)=', tmp1, tmp2
    END IF

    !
    ! artificial diffusion coefficient for Ksgs & Ktau evolution
    !
    nuK(:) = C_nu_art_k*delta(:)**2*SQRT(smod2(:))

    !
    ! inferior limits for Ksgs & Ktau
    !
    u_in(:,n_var_K) = MAX(u_in(:,n_var_K),0.0_pr)
    u_in(:,n_var_KD) = MAX(u_in(:,n_var_KD),Kdiss_min)

    !
    ! superior limit for Ktau
    !
    u_in(:,n_var_KD) = MIN(u_in(:,n_var_KD),Clim/SQRT(smod2(:)))

    !
    ! Low-Reynolds formulation: apply wall damping as a function of Re_t = Ksgs/(nu*Komeg)
    !
!    IF ( lowRe_flag ) THEN
!      Re_t(:) = u_in(:,n_var_K)*u_in(:,n_var_KD)/nu
!      ASTAR(:) = ( C2_RANS/3.0_pr +  Re_t(:)/RK     ) / ( 1.0_pr +  Re_t(:)/RK ) 
!      BSTAR(:) = ( C2_RANS*100.0_pr/27.0_pr + (Re_t(:)/RB)**4 ) / ( 1.0_pr + (Re_t(:)/RB)**4 ) 
!      CSTAR(:) = ( 1.0_pr/9.0_pr +  Re_t(:)/RW     ) / ( 1.0_pr +  Re_t(:)/RW ) 
!    END IF

    !
    ! find turbulent eddy viscosity nu_t = Ksgs*Ktau with stress limiter (Wilcox)
    !
!    nu_t(:) = u_in(:,n_var_K)*u_in(:,n_var_KD)
    nu_t(:) = u_in(:,n_var_K)*MIN(u_in(:,n_var_KD),Clim/SQRT(smod2(:)))

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( nu_t(:) )
       tmp2 = MAXVAL( nu_t(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX nu_t=', tmp1, tmp2, '  MINMAX Re_t = nu_t/nu=', tmp1/nu, tmp2/nu
    END IF

    !
    ! calculate total dissipations
    !
    total_resolved_diss = nu * SUM( dA * smod2 )
    CALL parallel_global_sum( REAL=total_resolved_diss )
    total_sgs_diss = SUM( dA * nu_t * smod2 )
    CALL parallel_global_sum( REAL=total_sgs_diss )
    IF (par_rank.EQ.0) PRINT *,'total diss: sgs, res, res/sgs', total_sgs_diss, total_resolved_diss, total_resolved_diss/total_sgs_diss

    !
    ! find (-)Reynolds stresses (tau_ij was S_ij in input)
    !
    DO ie = 1, dim*(dim+1)/2
       tau_ij(:,ie) = 2.0_pr * nu_t(:) * tau_ij(:,ie)
    END DO
    DO ie = 1, dim
       tau_ij(:,ie) = tau_ij(:,ie) - 2.0_pr/3.0_pr*u_in(:,n_var_K)
!       tau_ij(:,ie) = tau_ij(:,ie) - 2.0_pr/REAL(dim,pr)*MAX(0.0_pr,u_in(:,n_var_K))
    END DO

    !
    ! Kato-Launder (1) or Menter (2) modification of the production term
    ! Wmod = SQRT( twoWijWij )
    !
    IF ( Prod_index == 1 .OR. Prod_index == 2) THEN
       CALL Wij( u_in(1:nlocal,1:dim) ,nlocal, W, Wmod )
       smod2(:) = sqrt(smod2(:))**(2-Prod_index) * Wmod(:)**Prod_index
       IF (verb_level.GT.0) THEN
          tmp1 = MINVAL( smod2(:) )
          tmp2 = MAXVAL( smod2(:) )
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) PRINT *,'MINMAX altered smod2(:)=', tmp1, tmp2
       END IF
    ENDIF

    !     
    ! Set RHS forcing for evolution of model scalars Ksgs and Ktau based on current variables
    !
    IF( mdl_form == 0 ) THEN    !Frozen forcing

       sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*u_in(:,n_var_K)/u_in(:,n_var_KD) 
       sgs_mdl_force(:,n_var_KD) = - C1_RANS*smod2(:)*u_in(:,n_var_KD)**2 + C2_RANS                    

    ELSEIF( mdl_form == 1 ) THEN    !Frozen strain-rate

       sgs_mdl_force(:,n_var_K) = smod2(:)
       sgs_mdl_force(:,n_var_KD) = smod2(:)

    END IF

    ! Controlled decay for external flows (Menter)     
    sgs_mdl_force(:,n_var_K) = sgs_mdl_force(:,n_var_K) + C0_RANS*Ksgs_init/Kdiss_init
    sgs_mdl_force(:,n_var_KD) = sgs_mdl_force(:,n_var_KD) + C1_RANS*smod2(:)*Kdiss_init**2

    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( delta(:)**2*SQRT(smod2(:)) )
!       tmp2 = MAXVAL( delta(:)**2*SQRT(smod2(:)) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX delta2S/nu in KOMET_model=', tmp1/nu, tmp2/nu
!       IF (par_rank.EQ.0) PRINT *,'MINMAX nuK/nu in KOMET_model=', C_nu_art_k*tmp1/nu, C_nu_art_k*tmp2/nu
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_K) in KOMET_model=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_KD) in KOMET_model=', tmp1, tmp2
!       tmp1 = MINVAL( ASTAR(:) )
!       tmp2 = MAXVAL( ASTAR(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_ASTAR(:) inKOMET_model=', tmp1, tmp2
!       tmp1 = MINVAL( BSTAR(:) )
!       tmp2 = MAXVAL( BSTAR(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_BSTAR(:) inKOMET_model=', tmp1, tmp2
!       tmp1 = MINVAL( CSTAR(:) )
!       tmp2 = MAXVAL( CSTAR(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_CSTAR(:) inKOMET_model=', tmp1, tmp2
       tmp1 = MINVAL( u_in(:,n_var_K) )
       tmp2 = MAXVAL( u_in(:,n_var_K) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_K(:) inKOMET_model=', tmp1, tmp2
       tmp1 = MINVAL( u_in(:,n_var_KD) )
       tmp2 = MAXVAL( u_in(:,n_var_KD) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_KTAU(:) inKOMET_model=', tmp1, tmp2
    END IF

  END SUBROUTINE URANS_compressible_KOMET_model

  !****************************************************************************************
  !*                                   END of KOMET model                                  *
  !****************************************************************************************



  !****************************************************************************************
  !*                                 KOME Model (12:KOME)
  !****************************************************************************************

  SUBROUTINE compressible_KOME_rhs (user_rhs, u_integrated, du, d2u)
    !--Form rhs for both k and omega equations
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)                   :: duk

    INTEGER            :: shift, shift1, idim
    INTEGER, PARAMETER :: meth=1
    !constant parameter for stress-limiter 7/8 * sqrt(100/9) (Wilcox)
    REAL (pr)  :: Clim = 2.91666667_pr

    REAL (pr)  :: tmp1, tmp2

    ! Note: derivatives are passed to take adantage of vector wavelet transform
    ! They can be done in this subroutine as well

    ! evaluating nu_t = ASTAR*Ksgs/Komeg
    nutK(:) = ASTAR(:)*u_integrated(:,n_var_K)/u_integrated(:,n_var_KD)

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( du(:,:,:) )
       tmp2 = MAXVAL( du(:,:,:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du inKOME_rhs=', tmp1, tmp2
       tmp1 = MINVAL( d2u(:,:,:) )
       tmp2 = MAXVAL( d2u(:,:,:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_d2u inKOME_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_K) inKOME_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_KD) inKOME_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( u_integrated(:,n_var_K) )
!       tmp2 = MAXVAL( u_integrated(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_Ksgs(:) inKOME_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( u_integrated(:,n_var_KD) )
!       tmp2 = MAXVAL( u_integrated(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_Komeg(:) inKOME_rhs=', tmp1, tmp2
!       tmp1 = MINVAL( nutK(:) )
!       tmp2 = MAXVAL( nutK(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_nutK(:) inKOME_rhs=', tmp1, tmp2
    END IF

     ! Ksgs equation
     shift=(n_var_K-1)*ng
     DO idim = 1, dim
        duk(:,idim) = nutK(:)*du(n_var_K,:,idim)*C3_RANS 
     END DO
     user_rhs(shift+1:shift+ng) = -SUM(u_integrated(:,1:dim)*du(n_var_K,:,1:dim),DIM=2) &
                                + ( nu + nuK(:) )*SUM(d2u(n_var_K,:,:),2) &
                                + div(duk,ng,j_lev,meth)

     ! Komeg equation
     shift1=(n_var_KD-1)*ng
     DO idim = 1, dim
        duk(:,idim) = nutK(:)*du(n_var_KD,:,idim)*C4_RANS
     END DO
     user_rhs(shift1+1:shift1+ng) = -SUM(u_integrated(:,1:dim)*du(n_var_KD,:,1:dim),DIM=2) &
                                  + ( nu + nuK(:) )*SUM(d2u(n_var_KD,:,:),2) &
                                  + div(duk,ng,j_lev,meth) 

     IF( mdl_form == 0 ) THEN  ! Frozen forcing

      ! sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*BSTAR(:)*u_in(:,n_var_K)*u_in(:,n_var_KD)
      ! sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:) - C2_RANS*u_in(:,n_var_KD)**2

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + sgs_mdl_force(:,n_var_K)
       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD)

     ELSEIF ( mdl_form == 1 ) THEN  ! Frozen strain-rate

       ! sgs_mdl_force(:,n_var_K) = smod2(:)
       ! sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:)

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
                                  + nutK(:)*sgs_mdl_force(:,n_var_K) &
                                  - C0_RANS*BSTAR(:)*u_integrated(:,n_var_K)*u_integrated(:,n_var_KD)

       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) &
                                    + sgs_mdl_force(:,n_var_KD) - C2_RANS*u_integrated(:,n_var_KD)**2

    END IF

    ! cross-diffusion term for Komeg equation (Wilcox 2008)
    !
    nutK(:) = SUM(du(n_var_K,:,1:dim)*du(n_var_KD,:,1:dim),DIM=2)
    user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) + C5_RANS*MAX(0.0_pr,nutK(:))/u_integrated(:,n_var_KD)

  END SUBROUTINE compressible_KOME_rhs


  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  SUBROUTINE compressible_KOME_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    !--Form Drhs for both k and omega equations
    IMPLICIT NONE
    INTEGER,                            INTENT(IN)    ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du     ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u    ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ng,dim)                     :: duk
    REAL (pr), DIMENSION (1:ng)                       :: nut_prev

    INTEGER            :: ie, shift, shift1, idim

    REAL (pr)  :: tmp1, tmp2

    ! evaluating nu_t = ASTAR*Ksgs/Komeg
    nut_prev(:) = ASTAR(:)*u_prev(:,n_var_K)/u_prev(:,n_var_KD)
    ! evaluating nu_t variation 
    nutK(:) = ASTAR(:)*(u(:,n_var_K)*u_prev(:,n_var_KD)-u(:,n_var_KD)*u_prev(:,n_var_K))/u_prev(:,n_var_KD)**2

!     IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_K) inKOME_Drhs=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_KD) inKOME_Drhs=', tmp1, tmp2
!       tmp1 = MINVAL( nut_prev(:) )
!       tmp2 = MAXVAL( nut_prev(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX nut_prev(:) inKOME_Drhs=', tmp1, tmp2
!       tmp1 = MINVAL( nutK(:) )
!       tmp2 = MAXVAL( nutK(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX nutK(:) inKOME_Drhs=', tmp1, tmp2
!     END IF

     shift=(n_var_K-1)*ng
     ie = n_var_K
     DO idim = 1, dim
        duk(:,idim) = ( nut_prev(:)*du(ie,:,idim) + nutK(:)*du(ne+ie,:,idim) )*C3_RANS
     END DO
     user_Drhs(shift+1:shift+ng) = - SUM(u_prev(:,1:dim)*du(ie,:,1:dim),DIM=2) - SUM(u(:,1:dim)*du(ne+ie,:,1:dim),DIM=2) & 
                                   + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) + div(duk,ng,j_lev,meth)

     shift1=(n_var_KD-1)*ng
     ie = n_var_KD
     DO idim = 1, dim
        duk(:,idim) = ( nut_prev(:)*du(ie,:,idim) + nutK(:)*du(ne+ie,:,idim) )*C4_RANS
     END DO
     user_Drhs(shift1+1:shift1+ng) = - SUM(u_prev(:,1:dim)*du(ie,:,1:dim),DIM=2) - SUM(u(:,1:dim)*du(ne+ie,:,1:dim),DIM=2) & 
                                     + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) + div(duk,ng,j_lev,meth)

     IF( mdl_form == 0 ) THEN  ! Frozen forcing

       ! sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*BSTAR(:)*u_in(:,n_var_K)*u_in(:,n_var_KD)
       ! sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:) - C2_RANS*u_in(:,n_var_KD)**2

     ELSEIF ( mdl_form == 1 ) THEN  ! Frozen strain-rate

       ! sgs_mdl_force(:,n_var_K) = smod2(:)
       ! sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:)

       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) & 
                                   + nutK(:)*sgs_mdl_force(:,n_var_K) &
                                   - C0_RANS*BSTAR(:)*( u(:,n_var_K)*u_prev(:,n_var_KD) + u_prev(:,n_var_K)*u(:,n_var_KD) )

       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng) & 
                                     - C2_RANS*2.0_pr*u_prev(:,n_var_KD)*u(:,n_var_KD)

     END IF

    ! cross-diffusion term for Komeg equation (Wilcox 2008)
    !
    nutK(:) = SUM(du(ne+n_var_K,:,1:dim)*du(ne+n_var_KD,:,1:dim),DIM=2)

    WHERE ( nutK(:) > 0.0_pr )  & 
       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng)  &
                       + C5_RANS*(SUM(du(ne+n_var_KD,:,1:dim)*du(n_var_K,:,1:dim),DIM=2) + SUM(du(n_var_KD,:,1:dim)*du(ne+n_var_K,:,1:dim),DIM=2))/u_prev(:,n_var_KD)  &
                       - C5_RANS*u(:,n_var_KD)*nutK(:)/u_prev(:,n_var_KD)**2 

  END SUBROUTINE compressible_KOME_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE compressible_KOME_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    !--Form Drhs_diag for both k and omega equations
    IMPLICIT NONE
    INTEGER,                          INTENT(IN)    :: meth
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)                   :: duk

    INTEGER :: ie, shift, shift1, idim

    REAL (pr)  :: tmp1, tmp2

    shift=(n_var_K-1)*ng
    shift1=(n_var_KD-1)*ng

    ! evaluating nu_t_prev_timestep = ASTAR*Ksgs/Komeg
    nutK(:) = ASTAR(:)*u_prev_timestep(shift+1:shift+ng)/u_prev_timestep(shift1+1:shift1+ng)

    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_K) inKOME_Drhs_diag=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_sgs_mdl_force(:,n_var_KD) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_K,:,1) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_K,:,1) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_K,:,1) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_K,:,2) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_K,:,2) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_K,:,2) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_KD,:,1) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_KD,:,1) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_KD,:,1) inKOME_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( du_prev_timestep(n_var_KD,:,2) )
       tmp2 = MAXVAL( du_prev_timestep(n_var_KD,:,2) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_du_prev_timestep(n_var_KD,:,2) inKOME_Drhs_diag=', tmp1, tmp2
    ENDIF

    CALL c_diff_diag(du, duk, j_lev, ng, meth, meth, -01)
    DO idim = 1, dim
       duk(:,idim) = nutK(:)*duk(:,idim)*C3_RANS
    END DO
    user_Drhs_diag(shift+1:shift+ng) = ( nu + nuK(:) )*SUM(d2u,2) + SUM(duk(:,1:dim),DIM=2)

    duk = duk*C4_RANS/C3_RANS   ! the diagonal form is the same up to the constant multiplier
    user_Drhs_diag(shift1+1:shift1+ng) =  ( nu + nuK(:) )*SUM(d2u,2) + SUM(duk(:,1:dim),DIM=2)

    DO idim = 1, dim
        user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - u_prev_timestep((idim-1)*ng+1:idim*ng)*du(:,idim) 
        user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) - u_prev_timestep((idim-1)*ng+1:idim*ng)*du(:,idim) 
    END DO

    IF( mdl_form == 0 ) THEN  ! Frozen forcing

      ! sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*BSTAR(:)*u_in(:,n_var_K)*u_in(:,n_var_KD)
      ! sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:) - C2_RANS*u_in(:,n_var_KD)**2

    ELSEIF ( mdl_form == 1 ) THEN  ! Frozen strain-rate

       ! sgs_mdl_force(:,n_var_K) = smod2(:)
       ! sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:)

       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)  &
                                        + ASTAR(:)*sgs_mdl_force(:,n_var_K)/u_prev_timestep(shift1+1:shift1+ng)  & 
                                        - C0_RANS*BSTAR(:)*u_prev_timestep(shift1+1:shift1+ng) 

       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng)  &
                                          - C2_RANS*2.0_pr*u_prev_timestep(shift1+1:shift1+ng) 

    END IF

    ! cross-diffusion term for Komeg equation (Wilcox 2008)
    !
    nutK(:) = SUM(du_prev_timestep(n_var_K,:,1:dim)*du_prev_timestep(n_var_KD,:,1:dim),DIM=2)
    WHERE ( nutK(:) > 0.0_pr )  &
       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng)  &
                                          + C5_RANS*SUM(du_prev_timestep(n_var_K,:,1:dim)*du(:,1:dim),DIM=2)/u_prev_timestep(shift1+1:shift1+ng)  &
                                          - C5_RANS*nutK(:)/u_prev_timestep(shift1+1:shift1+ng)**2 

  END SUBROUTINE compressible_KOME_Drhs_diag


  !
  ! In this routine we calculate nu_t (k-omega model) based on the current values of Ksgs and Komeg
  ! and calculate the RHS forcing for the convection of Ksgs and Komeg for the next time step.
  ! init_flag - true if we are initializing the model
  !
  ! INPUT:  tau_ij = Sij (based on u>eps+adj)   and    nu_t = Smod = sqrt(2SijSij)
  !
  SUBROUTINE URANS_compressible_KOME_model( u_in, tau_ij, nu_t, nlocal, init_flag, lowRe_flag, nu )
    USE util_vars        ! dA 
    USE parallel
    IMPLICIT NONE
    INTEGER,                                    INTENT (IN)    :: nlocal
    LOGICAL,                                    INTENT (IN)    :: init_flag  ! true if we are initializing the model
    LOGICAL,                                    INTENT (IN)    :: lowRe_flag ! true if low-Reynolds correction
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,dim*(dim+1)/2), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal),            INTENT (INOUT) :: nu_t

    REAL (pr), DIMENSION (1:nlocal,3-MOD(dim,3))  :: W
    REAL (pr), DIMENSION (1:nlocal)    :: smod2, Wmod, Re_t
    REAL (pr)                          :: tmp1, tmp2, nu
    INTEGER                            :: i, ie

    !constant parameters for damping functions (low-Re correction)
    REAL (pr)  :: RB = 8.0_pr, RK = 6.0_pr, RW = 2.61_pr
    !constant parameter for stress-limiter 7/8 * sqrt(100/9) (Wilcox)
    REAL (pr)  :: Clim = 2.91666667_pr
    REAL (pr)  :: Clim2 = 10.0_pr

    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_KOME_model()" 
       END IF
       DO i=1,n_integrated
          tmp1 = MINVAL(u_in(:,i)); tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(u_in(:,i)) = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_KOME_model()"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF

    IF(sgsmodel /= compressible_KOME ) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'sgsmodel should be 12 to call sgs_KOME_model()'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF

    IF( init_flag ) THEN
       u_in(:,n_var_K) = Ksgs_init
       u_in(:,n_var_KD) = Kdiss_init
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *, 'Initialized Ksgs and Komeg at...', Ksgs_init, Kdiss_init
    END IF

    !
    ! find deviatoric part of Sij ( input tau_ij )
    !
     smod2(:) = SUM(tau_ij(:,1:dim), DIM=2)/REAL(dim,pr)    ! trace
     DO ie = 1, dim
        tau_ij(:,ie) = tau_ij(:,ie) - smod2(:)              ! makes it traceless
     END DO
     smod2(:) = SQRT( 2.0_pr*SUM( tau_ij(:,1:dim)**2, DIM=2) + &
                      4.0_pr*SUM( tau_ij(:,dim+1:dim*(dim+1)/2)**2, DIM=2) )

    !
    ! save Smod^2 (input nu_t was Smod)
    !
!    smod2(:) = nu_t(:)**2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( smod2(:) )
       tmp2 = MAXVAL( smod2(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX input smod2(:)=', tmp1, tmp2
       IF (par_rank.EQ.0) PRINT *,'MINMAX Clim|S|=', Clim*SQRT(tmp1), Clim*SQRT(tmp2), 80.0_pr*nu/delta_n**2
    END IF

    !
    ! inferior limits for Ksgs & Komeg
    !
    u_in(:,n_var_K) = MAX(u_in(:,n_var_K),0.0_pr)
    u_in(:,n_var_KD) = MAX(u_in(:,n_var_KD),MAX(Kdiss_min,Clim*SQRT(smod2(:))))

    !
    ! superior limit for Komeg
    !
    u_in(:,n_var_KD) = MIN(u_in(:,n_var_KD),80.0_pr*nu/delta_n**2)

    !
    ! Low-Reynolds formulation: apply wall damping as a function of Re_t = Ksgs/(nu*Komeg)
    !
    IF ( lowRe_flag ) THEN
      Re_t(:) = u_in(:,n_var_K)/(nu*u_in(:,n_var_KD))
      ASTAR(:) = ( C2_RANS/3.0_pr +  Re_t(:)/RK     ) / ( 1.0_pr +  Re_t(:)/RK ) 
      BSTAR(:) = ( C2_RANS*100.0_pr/27.0_pr + (Re_t(:)/RB)**4 ) / ( 1.0_pr + (Re_t(:)/RB)**4 ) 
      CSTAR(:) = ( 1.0_pr/9.0_pr +  Re_t(:)/RW     ) / ( 1.0_pr +  Re_t(:)/RW ) 
    END IF

    !
    ! find turbulent eddy viscosity nu_t = ASTAR*Ksgs/Komeg with stress limiter (Wilcox)
    !
    nu_t(:) = u_in(:,n_var_K)/MAX(Clim*SQRT(smod2(:)),u_in(:,n_var_KD))

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( nu_t(:) )
       tmp2 = MAXVAL( nu_t(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX nu_t=', tmp1, tmp2, '  MINMAX Re_t = nu_t/nu=', tmp1/nu, tmp2/nu
    END IF

!    nu_t(:) = ASTAR(:)*u_in(:,n_var_K)/MAX(Clim*SQRT(smod2(:)),u_in(:,n_var_KD))

!    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( nu_t(:) )
!       tmp2 = MAXVAL( nu_t(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'lowRe MINMAX nu_t=', tmp1, tmp2, '  lowRe MINMAX Re_t = nu_t/nu=', tmp1/nu, tmp2/nu
!    END IF

    !
    ! artificial diffusion coefficient for Ksgs & Komeg evolution
    !
    nuK(:) = C_nu_art_k*delta(:)**2*SQRT(smod2(:))

    !
    ! calculate total dissipations
    !
    total_resolved_diss = nu * SUM( dA * smod2 )
    CALL parallel_global_sum( REAL=total_resolved_diss )
    total_sgs_diss = SUM( dA * nu_t * smod2 )
    CALL parallel_global_sum( REAL=total_sgs_diss )
    IF (par_rank.EQ.0) PRINT *,'total diss: sgs, res, res/sgs', total_sgs_diss, total_resolved_diss, total_resolved_diss/total_sgs_diss

    !
    ! find (-)Reynolds stresses (tau_ij was S_ij in input)
    !
    DO ie = 1, dim*(dim+1)/2
       tau_ij(:,ie) = 2.0_pr * nu_t(:) * tau_ij(:,ie)
    END DO
    DO ie = 1, dim
       tau_ij(:,ie) = tau_ij(:,ie) - 2.0_pr*u_in(:,n_var_K)/3.0_pr
!       tau_ij(:,ie) = tau_ij(:,ie) - 2.0_pr/REAL(dim,pr)*MAX(0.0_pr,u_in(:,n_var_K))
    END DO

    !
    ! Kato-Launder (1) or Menter (2) modification of the production term
    ! Wmod = SQRT( twoWijWij )
    !
    IF ( Prod_index == 1 .OR. Prod_index == 2) THEN
       CALL Wij( u_in(1:nlocal,1:dim) ,nlocal, W, Wmod )
       smod2(:) = sqrt(smod2(:))**(2-Prod_index) * Wmod(:)**Prod_index
       IF (verb_level.GT.0) THEN
          tmp1 = MINVAL( smod2(:) )
          tmp2 = MAXVAL( smod2(:) )
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) PRINT *,'MINMAX altered smod2(:)=', tmp1, tmp2
       END IF
    ENDIF

    !     
    ! Set RHS forcing for evolution of model scalars Ksgs and Komeg based on current variables
    !
    IF( mdl_form == 0 ) THEN    !Frozen forcing

       sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - C0_RANS*BSTAR(:)*u_in(:,n_var_K)*u_in(:,n_var_KD) 
       sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:) - C2_RANS*u_in(:,n_var_KD)**2
       ! Production limiter (Menter)     
!       sgs_mdl_force(:,n_var_K) = MIN(sgs_mdl_force(:,n_var_K), (Clim2-1.0_pr)*C0_RANS*BSTAR(:)*u_in(:,n_var_K)*u_in(:,n_var_KD))
!       sgs_mdl_force(:,n_var_KD) = MIN(sgs_mdl_force(:,n_var_KD), (Clim2*C0_RANS*BSTAR(:)*C1_RANS*CSTAR(:)/ASTAR(:)-C2_RANS*u_in(:,n_var_KD)**2)

    ELSEIF( mdl_form == 1 ) THEN    !Frozen strain-rate

       sgs_mdl_force(:,n_var_K) = smod2(:)
       sgs_mdl_force(:,n_var_KD) = C1_RANS*CSTAR(:)*smod2(:)
       ! Production limiter (Menter)     
!       sgs_mdl_force(:,n_var_KD) = MIN(sgs_mdl_force(:,n_var_KD),CSTAR(:)*Clim2*(C0_RANS*BSTAR(:)/ASTAR(:))*u_in(:,n_var_KD)**2)

    END IF

    ! Controlled decay for external flows (Menter)     
    sgs_mdl_force(:,n_var_K) = sgs_mdl_force(:,n_var_K) + C0_RANS*BSTAR(:)*Ksgs_init*Kdiss_init
    sgs_mdl_force(:,n_var_KD) = sgs_mdl_force(:,n_var_KD) + C2_RANS*Kdiss_init**2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( nuK(:) )
       tmp2 = MAXVAL( nuK(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX nuK/nu in KOME_model=', tmp1/nu, tmp2/nu
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_K) in KOME_model=', tmp1, tmp2
!       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
!       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(:,n_var_KD) in KOME_model=', tmp1, tmp2
!       tmp1 = MINVAL( ASTAR(:) )
!       tmp2 = MAXVAL( ASTAR(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_ASTAR(:) inKOME_model=', tmp1, tmp2
!       tmp1 = MINVAL( BSTAR(:) )
!       tmp2 = MAXVAL( BSTAR(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_BSTAR(:) inKOME_model=', tmp1, tmp2
!       tmp1 = MINVAL( CSTAR(:) )
!       tmp2 = MAXVAL( CSTAR(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX_CSTAR(:) inKOME_model=', tmp1, tmp2
       tmp1 = MINVAL( u_in(:,n_var_K) )
       tmp2 = MAXVAL( u_in(:,n_var_K) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_K(:) inKOME_model=', tmp1, tmp2
       tmp1 = MINVAL( u_in(:,n_var_KD) )
       tmp2 = MAXVAL( u_in(:,n_var_KD) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX_KOMEG(:) inKOME_model=', tmp1, tmp2
    END IF

  END SUBROUTINE URANS_compressible_KOME_model

  !****************************************************************************************
  !*                                   END of KOMEGA model                                  *
  !****************************************************************************************





  !****************************************************************************************
  !*                                 KEPS Model (11:KEPS)
  !****************************************************************************************

  SUBROUTINE compressible_KEPS_rhs (user_rhs, u_integrated, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)                   :: duk

    INTEGER            :: ie, shift, shift1, i, idim
    INTEGER, PARAMETER :: meth=1

    REAL (pr)            :: tmp1, tmp2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(K) inKEPS_rhs=', tmp1, tmp2
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(KD) inKEPS_rhs=', tmp1, tmp2
    END IF

    !
    !Note: derivatives are passed to take adantage of vector wavelet transform
    !They can be done in this subroutine as well
    !

    shift=(n_var_K-1)*ng
    shift1=(n_var_KD-1)*ng

    ! evaluating nu_t = C0*Ksgs^2/Kdiss for the turbulent diffusion term
    nutK(:) = C0_RANS*u_integrated(:,n_var_K)**2/u_integrated(:,n_var_KD)

    ! Ksgs evolution: common part
    ie = n_var_K
    DO idim = 1, dim
       duk(:,idim) = nutK(:)*du(ie,:,idim)*C3_RANS 
    END DO
    user_rhs(shift+1:shift+ng) = -SUM(u_integrated(:,1:dim)*du(ie,:,1:dim),DIM=2) &
                                 + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) &
                                 + div(duk,ng,j_lev,meth)
       
    ! Kdiss evolution: common part
    !
    ie = n_var_KD
    DO idim = 1, dim
       duk(:,idim) = nutK(:)*du(ie,:,idim)*C4_RANS
    END DO
    user_rhs(shift1+1:shift1+ng) = -SUM(u_integrated(:,1:dim)*du(ie,:,1:dim),DIM=2) &
                                 + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) &
                                 + div(duk,ng,j_lev,meth)

    ! Ksgs & Kdiss evolution: part depending on sgs_mdl_force definition
    !
    IF ( mdl_form == 0 .OR. mdl_form == 1 ) THEN  ! explicit formulation (1: Chien version)         

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + sgs_mdl_force(:,n_var_K)
       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD)

    ELSE IF( mdl_form == 2 ) THEN  ! semi-implicit formulation

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
                                  + sgs_mdl_force(:,n_var_K) - u_integrated(:,n_var_KD)         
!                                  + C0_RANS*AUX(:)*u_integrated(:,n_var_K)**2/u_integrated(:,n_var_KD) - u_integrated(:,n_var_KD)         
       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) &
                                    + sgs_mdl_force(:,n_var_KD) - C2_RANS*u_integrated(:,n_var_KD)**2/u_integrated(:,n_var_K)
!                                    + C0_RANS*AUX(:)*C1_RANS*u_integrated(:,n_var_K) - C2_RANS*u_integrated(:,n_var_KD)**2/u_integrated(:,n_var_K)

    ELSE IF( mdl_form == 3 ) THEN  ! SHIH 1994

       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) &
                                  + sgs_mdl_force(:,n_var_K) - u_integrated(:,n_var_KD)         
       user_rhs(shift1+1:shift1+ng) = user_rhs(shift1+1:shift1+ng) &
                                    + sgs_mdl_force(:,n_var_KD)*u_integrated(:,n_var_KD) &
                                    - C2_RANS*u_integrated(:,n_var_KD)**2/(u_integrated(:,n_var_K)+SQRT(nu*u_integrated(:,n_var_KD)))

    END IF


  END SUBROUTINE compressible_KEPS_rhs



  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  SUBROUTINE compressible_KEPS_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    IMPLICIT NONE
    INTEGER,                            INTENT(IN)    ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne),       INTENT(IN)    :: u, u_prev
    REAL (pr), DIMENSION (n),           INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du     ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u    ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ng,dim)                     :: duk
    REAL (pr), DIMENSION (ng)                         :: nutK_prev

    INTEGER :: ie, shift, shift1,  idim

    REAL (pr)            :: tmp1, tmp2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(K) inKEPS_Drhs=', tmp1, tmp2
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(KD) inKEPS_Drhs=', tmp1, tmp2
    END IF

    shift=(n_var_K-1)*ng
    shift1=(n_var_KD-1)*ng

    ! evaluating nu_t prev = C0*Ksgs^2/Komeg for the turbulent diffusion term
    nutK_prev(:) = C0_RANS*u_prev(:,n_var_K)**2/u_prev(:,n_var_KD)
    ! evaluating nu_t variation
    nutK(:) = C0_RANS*(2.0_pr*u(:,n_var_K)*u_prev(:,n_var_K)/u_prev(:,n_var_KD)-u(:,n_var_KD)*(u_prev(:,n_var_K)/u_prev(:,n_var_KD))**2)

    ! Ksgs evolution: common part
    !
    ie = n_var_K
    DO idim = 1, dim
       duk(:,idim) = ( nutK_prev(:)*du(ie,:,idim) + nutK(:)*du(ne+ie,:,idim) )*C3_RANS
    END DO
    user_Drhs(shift+1:shift+ng) = - SUM(u_prev(:,1:dim)*du(ie,:,1:dim),DIM=2) - SUM(u(:,1:dim)*du(ne+ie,:,1:dim),DIM=2) & 
                                     + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) &
                                     +  div(duk,ng,j_lev,meth)

    ! Kdiss evolution: common part
    !
    ie = n_var_KD
    DO idim = 1, dim
       duk(:,idim) = ( nutK_prev(:)*du(ie,:,idim) + nutK(:)*du(ne+ie,:,idim) )*C4_RANS
    END DO
    user_Drhs(shift1+1:shift1+ng) = - SUM(u_prev(:,1:dim)*du(ie,:,1:dim),DIM=2) - SUM(u(:,1:dim)*du(ne+ie,:,1:dim),DIM=2) & 
                                     + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) &
                                     + div(duk,ng,j_lev,meth)

    ! Ksgs & Kdiss evolution: part depending on sgs_mdl_force definition
    !
    IF ( mdl_form == 0 .OR. mdl_form == 1 ) THEN  ! explicit formulation (1: Chien version)         

!       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + 0.0_pr
!       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng) + 0.0_pr

    ELSE IF( mdl_form == 2 ) THEN  ! semi-implicit formulation

       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,n_var_KD)
       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng) &
                                     - C2_RANS*(2.0_pr*u(:,n_var_KD)*u_prev(:,n_var_KD)/u_prev(:,n_var_K)-u(:,n_var_K)*(u_prev(:,n_var_KD)/u_prev(:,n_var_K))**2)

    ELSE IF( mdl_form == 3 ) THEN  ! SHIH 1994

!       nutK_prev(:) = u_prev(:,n_var_K)+SQRT(nu*u_prev(:,n_var_KD))
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,n_var_KD)
       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD)*u(:,n_var_KD)
!       user_Drhs(shift1+1:shift1+ng) = user_Drhs(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD)*u(:,n_var_KD) &                 
!                                     + C2_RANS*u(:,n_var_K)*(u_prev(:,n_var_KD)/nutK_prev(:))**2 &
!                                     - C2_RANS*u(:,n_var_KD)*( 2.0_pr*u_prev(:,n_var_KD)/nutK_prev(:) - 0.5_pr*u_prev(:,n_var_KD)**1.5_pr*nu**0.5_pr/nutK_prev(:)**2 )

    END IF

  END SUBROUTINE compressible_KEPS_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE compressible_KEPS_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    IMPLICIT NONE
    INTEGER,                          INTENT(IN)    :: meth
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)                   :: duk

    INTEGER :: ie, shift, idim, shift1

    REAL (pr)            :: tmp1, tmp2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(K) inKEPS_Drhs_diag=', tmp1, tmp2
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(KD) inKEPS_Drhs_diag=', tmp1, tmp2
    END IF

    shift=(n_var_K-1)*ng
    shift1=(n_var_KD-1)*ng

    ! evaluating nu_t = C0*Ksgs^2/Kdiss for the turbulent diffusion term
    nutK(:) = C0_RANS*u_prev_timestep(shift+1:shift+ng)**2/u_prev_timestep(shift1+1:shift1+ng)

    ! Kdiss evolution: common part
    !
    ie = n_var_K
    CALL c_diff_diag(du, duk, j_lev, ng, meth, meth, -01)
    DO idim = 1, dim
       duk(:,idim) = nutK(:)*duk(:,idim)*C3_RANS
    END DO
    user_Drhs_diag(shift+1:shift+ng) = ( nu + nuK(:) )*SUM(d2u,2) + SUM(duk(:,1:dim),DIM=2)
    DO idim = 1, dim
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - u_prev_timestep((idim-1)*ng+1:idim*ng)*du(:,idim) 
    END DO

    ! Kdiss evolution: common part
    !
    ie = n_var_KD
    duk = duk*C4_RANS/C3_RANS   ! the diagonal form is the same up to the constant multiplier
    user_Drhs_diag(shift1+1:shift1+ng) =  ( nu + nuK(:) )*SUM(d2u,2) + SUM(duk(:,1:dim),DIM=2)
    DO idim = 1, dim
       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) - u_prev_timestep((idim-1)*ng+1:idim*ng)*du(:,idim) 
    END DO

    ! Ksgs & Kdiss evolution: part depending on sgs_mdl_force definition
    !
    IF ( mdl_form == 0 .OR. mdl_form == 1 ) THEN  ! explicit formulation (1: Chien version)         

!       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + 0.0_pr
!       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) + 0.0_pr

    ELSE IF( mdl_form == 2 ) THEN  ! semi-implicit formulation

!       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) &
!                                        + C0_RANS*AUX(:)*2.0_pr*u_prev_timestep(shift+1:shift+ng)/u_prev_timestep(shift1+1:shift1+ng)                         
       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) &
                                          - C2_RANS*2.0_pr*u_prev_timestep(shift1+1:shift1+ng)/u_prev_timestep(shift+1:shift+ng)

    ELSE IF( mdl_form == 3 ) THEN  ! SHIH 1994

!    nutK(:) = u_prev_timestep(shift+1:shift+ng)+SQRT(nu*u_prev_timestep(shift1+1:shift1+ng))
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) + 0.0_pr
       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD)
!       user_Drhs_diag(shift1+1:shift1+ng) = user_Drhs_diag(shift1+1:shift1+ng) + sgs_mdl_force(:,n_var_KD) &                 
!                                     - C2_RANS*( 2.0_pr*u_prev_timestep(shift1+1:shift1+ng)/nutK(:)  &
!                                     - 0.5_pr*u_prev_timestep(shift1+1:shift1+ng)**1.5_pr*nu**0.5_pr/nutK(:)**2 ) 

    END IF

  END SUBROUTINE compressible_KEPS_Drhs_diag


  !
  ! In this routine we calculate nu_t (k-epsilon model) based on the current values of Ksgs and Kdiss
  ! and calculate the RHS forcing for the convection of Ksgs and Kdiss for the next time step.
  ! init_flag - true if we are initializing the model
  !
  ! INPUT:  tau_ij = Sij (based on u>eps+adj)   and    nu_t = Smod = sqrt(2SijSij)
  !
  SUBROUTINE URANS_compressible_KEPS_model(u_in, tau_ij, nu_t, nlocal, init_flag, lowRe_flag, nu    )
    USE util_vars        ! dA 
    USE parallel
    IMPLICIT NONE
    INTEGER,                                    INTENT (IN)    :: nlocal
    LOGICAL,                                    INTENT (IN)    :: init_flag  ! true if we are initializing the model
    LOGICAL,                                    INTENT (IN)    :: lowRe_flag ! true if low-Reynolds correction
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,dim*(dim+1)/2), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal),            INTENT (INOUT) :: nu_t

!    REAL (pr), DIMENSION (nlocal,2)    :: ddplus          ! Chien version (2015)       

    REAL (pr), DIMENSION (1:nlocal,3-MOD(dim,3))  :: W
    REAL (pr), DIMENSION (1:nlocal)    :: smod2, Wmod, f2_chien, eta
    REAL (pr)                          :: tmp1, tmp2, nu
    INTEGER                            :: i, ie

    !debug
    IF( BTEST(debug_level,1) ) THEN
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
          IF (par_rank.EQ.0) WRITE(*,'(A)') "Debug In sgs_KEPS_model()" 
       END IF
       DO i=1,n_integrated
          tmp1 = MINVAL(u_in(:,i)); tmp2 = MAXVAL(u_in(:,i))
          CALL parallel_global_sum (REALMINVAL=tmp1)
          CALL parallel_global_sum (REALMAXVAL=tmp2)
          IF (par_rank.EQ.0) WRITE(*,'(A,2(e15.7,1x))') "MINMAXVAL(u_in(:,i)) = ", tmp1, tmp2
       END DO
       IF (par_rank.EQ.0) THEN
          IF (par_rank.EQ.0) WRITE(*,'(A)') "END Debug In sgs_KEPS_model()"
          IF (par_rank.EQ.0) WRITE(*,'(A)') "  "
       END IF
    ENDIF

    IF(sgsmodel /= compressible_KEPS ) THEN !problem
       IF (par_rank.EQ.0) PRINT *,'sgsmodel should be 11 to call sgs_KEPS_model()'
       IF (par_rank.EQ.0) PRINT *, 'Exiting...'
       CALL parallel_finalize; STOP
    END IF

    IF( init_flag ) THEN
       u_in(:,n_var_K) = Ksgs_init
       u_in(:,n_var_KD) = Kdiss_init
       IF (verb_level.GT.0 .AND. par_rank.EQ.0) PRINT *, 'Initialized Ksgs and Kdiss at...', Ksgs_init, Kdiss_init
    END IF

    !
    ! save Smod^2 (nu_t was Smod)
    !
    smod2(:) = nu_t(:)**2

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( smod2(:) )
       tmp2 = MAXVAL( smod2(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'INPUT MINMAX Smod2=', tmp1, tmp2
    END IF

    !
    ! inferior limits for Ksgs & Kdiss
    !
    u_in(:,n_var_K) = MAX(u_in(:,n_var_K),Ksgs_min)
    u_in(:,n_var_KD) = MAX(u_in(:,n_var_KD),Kdiss_min)
!    u_in(:,n_var_K) = MAX(u_in(:,n_var_K),0.0_pr)
!    u_in(:,n_var_KD) = MAX(u_in(:,n_var_KD),0.0_pr)

    !
    ! find turbulent eddy viscosity
    !
    nu_t(:) = C0_RANS*u_in(:,n_var_K)**2/u_in(:,n_var_KD)

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( nu_t(:) )
       tmp2 = MAXVAL( nu_t(:) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX nu_t=', tmp1, tmp2, '  MINMAX nu_t/nu=', tmp1/nu, tmp2/nu
    END IF

    !
    ! apply wall damping
    !
!    IF ( lowRe_flag ) THEN
!      nu_t(:) = nu_t(:)*exp( -2.5_pr / ( 1.0_pr + 0.02_pr*u_in(:,n_var_K)**2/(nu*u_in(:,n_var_KD)) ) )
!      nu_t(:) = nu_t(:)*exp( -3.4_pr / ( 1.0_pr + 0.02_pr*u_in(:,n_var_K)**2/(nu*u_in(:,n_var_KD)) )**2 )
!    IF ( mdl_form == 1 ) nu_t(:) = (1.0_pr-exp(-0.0115_pr*ddplus(:,2))) * nu_t(:)         ! CHIEN
!    END IF

!    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( nu_t(:) )
!       tmp2 = MAXVAL( nu_t(:) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX altered nu_t=', tmp1, tmp2, '  MINMAX nu_t/nu=', tmp1/nu, tmp2/nu
!    END IF

    !
    ! calculate total SGS diss
    !
    total_sgs_diss = SUM( dA * nu_t * smod2 )
    CALL parallel_global_sum( REAL=total_sgs_diss )

    !
    ! find (-)Reynolds stresses (tau_ij was S_ij)
    !
    DO ie = 1, dim*(dim+1)/2
       tau_ij(:,ie) = 2.0_pr * nu_t(:) * tau_ij(:,ie)
    END DO
    DO ie = 1, dim
       tau_ij(:,ie) = tau_ij(:,ie) - 2.0_pr/3.0_pr*u_in(:,n_var_K)
!       tau_ij(:,ie) = tau_ij(:,ie) - 2.0_pr/REAL(dim,pr)*MAX(0.0_pr,u_in(:,n_var_K))
    END DO

    !
    ! Kato-Launder (1) or Menter (2) modification of the production term
    ! Wmod = SQRT( twoWijWij )
    !
    IF ( Prod_index == 1 .OR. Prod_index == 2) THEN
       CALL Wij( u_in(1:nlocal,1:dim) ,nlocal, W, Wmod )
       smod2(:) = sqrt(smod2(:))**(2-Prod_index) * Wmod(:)**Prod_index
       IF (verb_level.GT.0) THEN
          tmp1 = MINVAL( smod2(:) )
          tmp2 = MAXVAL( smod2(:) )
          CALL parallel_global_sum( REALMINVAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          IF (par_rank.EQ.0) PRINT *,'MINMAX altered Prod=', tmp1, tmp2
       END IF
    ENDIF

    !     
    ! Set RHS forcing for evolution of model scalars Ksgs and Kdiss based on current vaiables
    !
    IF( mdl_form == 0 ) THEN

      sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - u_in(:,n_var_KD)                               
      sgs_mdl_force(:,n_var_KD) = C1_RANS*C0_RANS*smod2(:)*u_in(:,n_var_K) - C2_RANS*u_in(:,n_var_KD)**2/u_in(:,n_var_K) 

    ELSE IF ( mdl_form == 1 ) THEN         ! CHIEN
       
!      ! wall damping factor
!      f2_chien(:) = 1.0_pr - 0.22_pr * exp ( -1.0_pr * ( u_in(:,n_var_K)**2/(6.0_pr*nu*u_in(:,n_var_KD)) )**2 )
!
!      ! as if nu_t were constant, while explicitly treating Ksgs and Kdiss,
!      sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:) - u_in(:,n_var_KD) - 2.0_pr*nu*u_in(:,n_var_K)/ddplus(:,1)**2                               
!      sgs_mdl_force(:,n_var_KD) = u_in(:,n_var_KD)/u_in(:,n_var_K)*(C1_RANS*nu_t(:)*smod2(:)-C2_RANS*f2_chien(:)*u_in(:,n_var_KD)) &
!                                           - exp(-0.5_pr*ddplus(:,2))*2.0_pr*nu*u_in(:,n_var_KD)/ddplus(:,1)**2 

    ELSE IF ( mdl_form == 2 ) THEN
      
      sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:)
      sgs_mdl_force(:,n_var_KD) = C1_RANS*C0_RANS*smod2(:)*u_in(:,n_var_K)

    ELSE IF ( mdl_form == 3 ) THEN         ! SHIH 1994
      
      sgs_mdl_force(:,n_var_K) = nu_t(:)*smod2(:)
      eta(:) = SQRT(smod2(:))*u_in(:,n_var_K)/u_in(:,n_var_KD)  
      sgs_mdl_force(:,n_var_KD) = MAX(0.43_pr,eta(:)/(5.0_pr+eta(:)))*SQRT(smod2(:))

    END IF

!    IF (verb_level.GT.0) THEN
!       tmp1 = MINVAL( ddplus(:,1) )
!       tmp2 = MAXVAL( ddplus(:,1) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX kepsd=', tmp1, tmp2
!       tmp1 = MINVAL( ddplus(:,2) )
!       tmp2 = MAXVAL( ddplus(:,2) )
!       CALL parallel_global_sum( REALMINVAL=tmp1 )
!       CALL parallel_global_sum( REALMAXVAL=tmp2 )
!       IF (par_rank.EQ.0) PRINT *,'MINMAX kepsdplus', tmp1, tmp2
!    END IF

    IF (verb_level.GT.0) THEN
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_K) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_K) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(K)=', tmp1, tmp2
       tmp1 = MINVAL( sgs_mdl_force(:,n_var_KD) )
       tmp2 = MAXVAL( sgs_mdl_force(:,n_var_KD) )
       CALL parallel_global_sum( REALMINVAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       IF (par_rank.EQ.0) PRINT *,'MINMAX sgs_mdl_force(KD)=', tmp1, tmp2
    END IF
 
  END SUBROUTINE URANS_compressible_KEPS_model


  !****************************************************************************************
  !*                                   END of KEPS model                                  *
  !****************************************************************************************



END MODULE URANS_compressible


