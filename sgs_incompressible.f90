MODULE SGS_incompressible
  !
  ! SGS models for isotropic decaying turbulence
  ! Oleg Vasilyev 08/17/2006

  USE precision
  USE input_file_reader
  USE io_3D_vars
  USE pde
  USE share_consts
  USE share_kry
  USE util_mod
  USE vector_util_mod
  USE wavelet_filters_mod
  USE spectra_module

  INTEGER, PUBLIC :: n_var_SGS       ! number of addittional equations solved for SGS model
  INTEGER, PUBLIC :: n_var_Ilm       ! location of Ilm  in u array
  INTEGER, PUBLIC :: n_var_Imm       ! location of Imm  in u array
  INTEGER, PUBLIC :: n_var_K         ! location of Ksgs  in u array

  INTEGER :: SGS_TimeIntegrationType, N_SGS_TimeIntegration
  REAL (pr) :: nu ! kinematic viscosity (1/Re) - need this in this module for clipping 
  REAL (pr) :: Cs ! smagorinski model coefficient
  INTEGER :: mdl_form
  REAL (PR) :: sgsmodel_coef1 ! first model coefficient for model set by sgsmodel (see above)
  REAL (pr) :: LDMtheta !time constant for Langrangian model
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: delta, nuI, one_T
  REAL (pr), DIMENSION (:) , ALLOCATABLE :: nuK, kprod_coeff
  REAL (pr) :: CI !CI, langrangian model diffusion scale coefficient
  REAL (pr) :: C_eps_sgs, C_nu_art_k
  LOGICAL :: adaptIlm, adaptImm, adaptk, SpaceTimeAvg, deltaMij
  LOGICAL :: LijLowPassFilter  ! .T. - low pass, .F. - wavelet threshold filter
  INTEGER :: lowpass_filt_type ! 0 - volume averged, 1 - trapezoidal
  LOGICAL :: tensorial_filt    !if .TRUE. uses tensorial filter for comparison with lines
  REAL (pr) :: alpha_k         ! portion of the SGS kinetic energy

!------------------ GDM  --------------------------------------------------------
  REAL (pr) :: total_resolved_diss, total_sgs_diss
  REAL (pr) :: Mcoeff ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps
  LOGICAL :: clip_nu_nut ! if true clip nu + nu_t  in the sgs modeling
  LOGICAL :: clip_Cs ! if true clip  in the sgs modeling
  LOGICAL :: Lijtraceless,Mijtraceless ! make Lij and Mij traceless in Dyn model
  LOGICAL :: DynSmodGridFilt !if true |S| is based on grid filt in nu_t=Cdyn|S|
  LOGICAL :: DynSmodGridFiltS !if true S is based on grid filt in tauij = -2 nu_t Sij
  LOGICAL :: DynMdlFiltLijLast ! if true Lij=(ugrid ugrid - u_test u_test )_test
                             ! else  Lij=(ugrid ugrid)_test - u_test u_test 
!------------------------------------------------------------------------------------------------

! Adaptive eps
  LOGICAL :: do_const_diss   ! implement constant SGS dissipation
  LOGICAL :: do_const_k      ! implement constant k_SGS
  REAL(pr):: Psgs_diss       ! Percent SGS dissipation
  REAL(pr):: Psgs_diss_goal  ! Goal for percent SGS dissipation read from input file
  REAL(PR):: q_eps           ! temporal filtering factor for eps change
  REAL(PR):: eps_min,eps_max !Allowable range for eps to change 
  REAL(PR):: sgs_gain       ! gain for modifying nu_t
  REAL(PR):: Ilm_gain        ! gain for modifying Ilm
  REAL(PR):: max_eps_scale   ! max change in (eps/eps_old)**2 -1.0

! Model numbers
  INTEGER, PARAMETER:: sgsmodel_none  = 0 ! 0 - none 
  INTEGER, PARAMETER:: sgsmodel_fixSM = 1 ! 1 - fixed parameter Smagorinski
  INTEGER, PARAMETER:: sgsmodel_dynSM = 2 ! 2 - dynamic Smagorinski model
  INTEGER, PARAMETER:: sgsmodel_GDM   = 3 ! 3 - global dynamic Smagorinsky (GDM), 
  INTEGER, PARAMETER:: sgsmodel_LDM   = 4 ! 4 - Lagrangian dynamic model (LDM)
  INTEGER, PARAMETER:: sgsmodel_DSM   = 5 ! 5 - dynamic structure model (DSM), 
  INTEGER, PARAMETER:: sgsmodel_LKM   = 6 ! 6 - localized kinetic energy based model (LKM)
  INTEGER, PARAMETER:: sgsmodel_LDKMB = 7 ! 7 - localized dynamic(based on Bardina) kinetic energy based model (LDKMB)
  INTEGER, PARAMETER:: sgsmodel_LDKMG = 8 ! 8 - localized dynamic(based on Germano) kinetic energy based model (LDKMG)


CONTAINS

  !
  ! In SGS_setup() we setup all the varaibles necessary for SGS 
  !
  ! The following variables must be setup in this routine:
  !
  !
  ! n_var_SGS        ! 
  !
  !
  !
  !
  SUBROUTINE  SGS_setup (ireg) 
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ireg

    PRINT * ,''
    PRINT *, '************** Setting up SGS module ****************'
    PRINT * ,' SGS module'
    PRINT *, '*****************************************************'

    IF(ireg == 0) THEN
       IF(sgsmodel <= sgsmodel_GDM) mdl_form = 0 
       IF( sgsmodel == sgsmodel_LDM ) THEN
          n_var_SGS = 2 ! two scalars Ilm, Imm
          n_var_Ilm       = n_integrated + 1
          n_var_Imm       = n_integrated + 2       
       ELSE IF( sgsmodel_DSM <= sgsmodel  .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
          n_var_SGS = 1 ! additional equation for Ksgs
          n_var_K = n_integrated + 1
       ELSE
          n_var_SGS = 0
       END IF
       !no point to use 1-st order semi-implicit with LDM model with implicit calculation of Ilm and Imm forcing
       IF(sgsmodel == sgsmodel_LDM .AND. mdl_form > 1 )  THEN
          N_SGS_TimeIntegration = n_integrated
       ELSE IF( sgsmodel_LKM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG .AND. mdl_form >= 1 )  THEN
          N_SGS_TimeIntegration = n_integrated
       ELSE
          N_SGS_TimeIntegration = n_integrated + n_var_SGS
       END IF
          
    ELSE      
       IF( sgsmodel == sgsmodel_LDM )   THEN
          WRITE (u_variable_names(n_var_Ilm), u_variable_names_fmt) 'Ilm            '
          WRITE (u_variable_names(n_var_Imm), u_variable_names_fmt) 'Imm            '
       ELSE IF( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
          WRITE (u_variable_names(n_var_K), u_variable_names_fmt) 'SGS energy K   '
       END IF
       !
       ! setup logical variable mapping arrays
       ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
       ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
       !
       IF( sgsmodel == sgsmodel_LDM .AND. adaptIlm  ) n_var_adapt(n_var_Ilm ,1)  = .TRUE. !adapt on Ilm
       IF( sgsmodel == sgsmodel_LDM .AND. adaptImm  ) n_var_adapt(n_var_Imm ,1)  = .TRUE. !adapt on Imm
       IF( ( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG) .AND. adaptK ) n_var_adapt(n_var_K ,1)  = .TRUE. !adapt on k too
       
       ! if we are doign the lagrangian model then we want to restart with the Ilm and Imm scalars,
       ! but if we are starting  from an IC file we do nto want to require Ilm Imm from that file
       IF( sgsmodel == sgsmodel_LDM .AND. IC_restart ) THEN
          n_var_req_restart(n_var_Ilm)	= .TRUE. 
          n_var_req_restart(n_var_Imm)	= .TRUE. 
       END IF
       IF( ( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG) .AND. IC_restart ) THEN
          n_var_req_restart(n_var_K)	= .TRUE. 
       END IF

       !
       ! setup which variables we will save the solution
       !
          
       ! Setup a scaleCoeff array of we want to tweak the scaling of a variable
       ! ( if scaleCoeff < 1.0 then more points will be added to grid 
       !
       IF(  sgsmodel == sgsmodel_LDM)   THEN
          scaleCoeff(n_var_Ilm)  = 0.1_pr
          scaleCoeff(n_var_Imm)  = 0.1_pr
       ELSE IF( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
          scaleCoeff(n_var_K)  = 0.1_pr
       END IF
       
    END IF
    
  END SUBROUTINE SGS_setup

  !
  ! read variables from input file for this user case 
  !
  SUBROUTINE  SGS_read_input()
    IMPLICIT NONE

   call input_integer ('SGS_mdl_form',mdl_form,'stop', &
       ' SGS_mdl_form,  only relevant to sgsmodel > 3')

   call input_integer ('SGS_TimeIntegrationType',SGS_TimeIntegrationType,'stop', &
       ' SGS_TimeIntegrationType of SGS term: 0 - explicit 1st order, 1 - semi-implicit 1st order, 2 - semi-implicit 2nd order')

   call input_integer ('mdl_filt_type_grid', mdl_filt_type_grid, 'stop', &
       ' mdl_filt_type_grid ! dyn mdl grid filter (defined in make_mdl_filts() )')

   call input_integer ('mdl_filt_type_test', mdl_filt_type_test, 'stop', &
       ' mdl_filt_type_test ! dyn mdl test filter(defined in make_mdl_filts() )')

   call input_logical ('Lijtraceless', Lijtraceless, 'stop', &
       ' Lijtraceless ! make Lij traceless in dyn sgs model')

   call input_logical ('Mijtraceless', Mijtraceless, 'stop', &
       ' Mijtraceless ! make Mij traceless in dyn sgs model')

   call input_logical ('DynSmodGridFilt', DynSmodGridFilt, 'stop', &
       ' DynSmodGridFilt !if true |S| is based on grid filt in nu_t=Cdyn|S|')

   call input_logical ('DynSmodGridFiltS', DynSmodGridFiltS, 'stop', &
       ' DynSmodGridFiltS !if true S is based on grid filt in tauij = -2 nu_t Sij')

   call input_logical ('DynMdlFiltLijLast', DynMdlFiltLijLast, 'stop', &
       ' ! if true Lij=(ugrid ugrid - u_test u_test )_test ! else  Lij=(ugrid ugrid)_test - u_test u_test')

   call input_real ('Mcoeff', Mcoeff, 'stop', &
        ' Mcoeff ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps')
        ! also used is LDKMB and LDKMG models 

   call input_logical ('LijLowPassFilter',LijLowPassFilter,'stop', &
        '  LijLowPassFilter, .T. - low pass, .F. wavelet is used to constract Lij')
   
   call input_integer ('lowpass_filt_type', lowpass_filt_type, 'stop', &
        ' lowpass_filt_type: 0 - volume averged, 1 - trapezoidal ')
   
   call input_logical ('tensorial_filt',tensorial_filt,'stop', &
        ' tensorial_filt: if .TRUE. uses tensorial filter for comparison with lines')
   
   do_const_diss = .FALSE. !default
   call input_logical ('do_const_diss',do_const_diss,'default', &
       ' Adjust eps for constant dissipation')

   do_const_k = .FALSE. !default
   call input_logical ('do_const_k',do_const_k,'default', &
       ' Adjust eps for constant k_SGS')

   !**************** variables specific to GDM model ******************************
   IF( sgsmodel <= sgsmodel_GDM) THEN 

      call input_real ('SGS_model_coef1',sgsmodel_coef1,'stop', &
           ' sgsmodel_coef1 ! first model coefficient for model set by sgsmodel (see above)')

      call input_logical ('clip_nu_nut', clip_nu_nut, 'stop', &
       ' clip_nu_nut ! clip nu+ nu_t if true')
      
      call input_logical ('clip_Cs', clip_Cs, 'stop', &
           ' clip_Cs ! clip Cs if true')

   END IF
   !**************** variables specific to LDM model ******************************
   IF( sgsmodel == sgsmodel_LDM) THEN 

      call input_real ('LDMtheta', LDMtheta, 'stop', &
           ' LDMtheta, langrangian model time scale coefficient')

      call input_real ('CI', CI, 'stop', &
           ' CI, langrangian model diffusion scale coefficient')

      call input_logical ('adaptIlm',adaptIlm,'stop', &
           '  adaptIlm, Adapt on the Ilm')

      call input_logical ('adaptImm',adaptImm,'stop', &
           '  adaptImm, Adapt on the Imm')

      call input_logical ('SpaceTimeAvg',SpaceTimeAvg,'stop', &
           '  SpaceTimeAvg, Lagrangian spatial filter')

      call input_logical ('deltaMij',deltaMij,'stop', &
           '  deltaMij, Mij definition including delta^2')

   END IF
   !************* variables specific to DSM, LKM, LDKMB, & LDKMG  models ****************

   IF( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
      call input_logical ('adaptK',adaptK,'stop', &
           '  adaptK, Adapt on sgs kinetic energy k')
      
      call input_real ('C_eps_sgs',C_eps_sgs,'stop', &
           '  C_eps_sgs, ksgs dissipation prescribed coefficient')

      call input_real ('C_nu_art_k',C_nu_art_k,'stop', &
           '  C_nu_art_k, ksgs artificial dissipation coefficient')

      call input_real ('alpha_k', alpha_k, 'stop', &
           ' alpha_k, portion of the SGS kinetic energy')

   END IF

   !************** variables specific to const disipation or k-SGS strategy **************

   IF( do_const_diss .OR. do_const_k) THEN
      Psgs_diss_goal = 0.0 !default
      call input_real ('Psgs_diss_goal', Psgs_diss_goal, 'default', &
           ' Psgs_diss_goal')
      
      q_eps = 1.0 !default
      call input_real ('q_eps', q_eps, 'default', &
           ' Temporal filtering factor for eps change ')
      
      eps_min = 0.0 !default
      call input_real ('eps_min', eps_min, 'default', &
           ' Allowable lower range for eps to change ')
      
      eps_max = 1.0 !default
      call input_real ('eps_max', eps_max, 'default', &
           ' Allowable upper range for eps to change ')
      
      sgs_gain = 1.0 !default
      call input_real ('sgs_gain', sgs_gain, 'default', &
           ' Gain factor for modifying nu_t ')
      
      Ilm_gain = 1.0 !default
      call input_real ('Ilm_gain', Ilm_gain, 'default', &
           ' Gain factor for modifying Ilm and Ilm forcing ')
      
      max_eps_scale = 1.0 !default
      call input_real ('max_eps_scale', max_eps_scale, 'default', &
           ' max chang in (eps/eps_old)**2 -1.0 ')

   END IF

 END SUBROUTINE  SGS_read_input

  SUBROUTINE SGS_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local

    ! 
    ! Initialize scalars if we are starting from a file, but this is not a restart from a restart file.
    !
    IF( sgsmodel == sgsmodel_LDM .AND. .NOT. IC_restart .AND. IC_from_file) THEN
       u(:,n_var_Ilm) = 0.0_pr
       u(:,n_var_Imm) = 0.0_pr
    ELSE IF( ( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) .AND. .NOT. IC_restart .AND. IC_from_file) THEN
       u(:,n_var_K) = 0.0_pr
    END IF

  END SUBROUTINE SGS_initial_conditions

!******************** Boundary conditions for additional SGS equations  *****************
  SUBROUTINE SGS_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines default SGS boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, ii, shift

    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE SGS_algebraic_BC

  SUBROUTINE SGS_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines default SGS boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, ii, shift

    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE SGS_algebraic_BC_diag

  SUBROUTINE SGS_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for default SGS boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, ii, shift

    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE SGS_algebraic_BC_rhs

  SUBROUTINE SGS_rhs (user_rhs, u_integrated, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift, i
    INTEGER, PARAMETER :: meth=1

    !Note: derivatives are passed to take adantage of vector wavelet transform.  They can be done in this subroutine as well.

    IF( sgsmodel == sgsmodel_LDM ) THEN
       CALL LDM_rhs (user_rhs, u_integrated, du, d2u)
    ELSE IF( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
       CALL Ksgs_rhs (user_rhs, u_integrated, du, d2u)
    END IF

  END SUBROUTINE SGS_rhs


  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  SUBROUTINE SGS_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u, u_prev
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u ! 2nd derivatives for u 

    INTEGER :: ie, shift
    !--Form right hand side of Navier--Stokes equations
    IF( sgsmodel == sgsmodel_LDM ) THEN
       CALL LDM_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    ELSE IF(  sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
       CALL Ksgs_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    END IF

  END SUBROUTINE SGS_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE SGS_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift,shiftIlm,shiftImm
    
    IF( sgsmodel == sgsmodel_LDM ) THEN
       CALL LDM_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    ELSE IF( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
       CALL Ksgs_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    END IF

  END SUBROUTINE SGS_Drhs_diag

  SUBROUTINE SGS_stats ( u ,j_mn, startup_flag)
!    USE misc_vars
!    USE fft_module
!    USE spectra_module
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag
    CHARACTER (LEN=256)  :: filename
    ! CHARACTER (LEN=256)             :: file_out
    INTEGER outputfileUNIT
    REAL (pr) :: area !area of domain to normalize dA
    REAL (pr) :: ttke
    INTEGER count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
    LOGICAL , SAVE :: start = .TRUE.

    filename = 'results/'//TRIM(file_gen)//'case_isoturb.log'
    PRINT *,' SGS_stats, logging to :', filename

    IF( ALLOCATED(dA) ) THEN
       area =  (xyzlimits(2,1)- xyzlimits(1,1)) * &
            (xyzlimits(2,2)- xyzlimits(1,2)) * &
            (xyzlimits(2,3)- xyzlimits(1,3)) 

       ttke = 0.5_pr * SUM( (dA(:)/area)*(u(:,1)**2 + u(:,2)**2 + u(:,3)**2 ))

       IF( ALLOCATED(u_g_mdl_gridfilt_mask ) ) THEN
          count_u_g_mdl_gridfilt_mask = INT( SUM(u_g_mdl_gridfilt_mask) )
       ELSE
          count_u_g_mdl_gridfilt_mask = -1
       ENDIF

       IF( ALLOCATED(u_g_mdl_testfilt_mask ) ) THEN
          count_u_g_mdl_testfilt_mask = INT(  SUM(u_g_mdl_testfilt_mask) )
       ELSE
          count_u_g_mdl_testfilt_mask = -1
       ENDIF

       ! Find the TKE if the dA weights have been allocated (and it is
       ! assumed that if they are allocated they have been calculated)
       PRINT *,' SGS_STATS'
       PRINT *,'***********************************************'
       PRINT *,' (Approximate) TKE =', ttke
       IF(sgsmodel <= sgsmodel_LDM) PRINT *,' Smagorinski Mdl. Coeff. Cs = ', Cs
       PRINT *,' total_resolved_diss = ',total_resolved_diss
       PRINT *,' total_sgs_diss = ',total_sgs_diss

       PRINT *,' # points on grid filt mask = ', count_u_g_mdl_gridfilt_mask
       PRINT *,' # points on test filt mask = ', count_u_g_mdl_testfilt_mask
       PRINT *,'***********************************************'
       PRINT *,''

       outputfileUNIT = 157
       OPEN (UNIT = outputfileUNIT, FILE =filename, STATUS='unknown',&
            POSITION='APPEND')
       PRINT *,'SGS_stats(), start = ', start 
	   IF( start ) THEN
       write(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( a )' ) &
            '% Time tke Cs total_resolved_diss total_sgs_diss count_u_g_mdl_gridfilt_mask count_u_g_mdl_testfilt_mask '
            
	   END IF
	   start = .FALSE.
	   write(UNIT=outputfileUNIT,ADVANCE='YES' , &
            FMT='(  5(e15.7 , '' '') , 2(i15 , '' ''))' ) &
            t, ttke, Cs  , total_resolved_diss , total_sgs_diss ,&
            count_u_g_mdl_gridfilt_mask, count_u_g_mdl_testfilt_mask
       CLOSE(UNIT = outputfileUNIT)
    END IF

  END SUBROUTINE SGS_stats

!!$!
!!$! Calculate any statitics
!!$!
!!$SUBROUTINE other_stats_XXX ( u , filename ,j_mn)
!!$  USE fft_module
!!$  USE spectra_module
!!$  IMPLICIT NONE
!!$  REAL (pr), DIMENSION (nwlt,1:dim), INTENT (IN) :: u
!!$  CHARACTER (LEN=*) , INTENT (IN) :: filename
!!$!  CHARACTER (LEN=256)             :: file_out
!!$  INTEGER :: j_mn 
!!$!  INTEGER :: it_local !iteration
!!$
!!$  LOGICAL , SAVE :: start = .TRUE.
!!$  REAL (pr) ::  pi2
!!$  REAL (pr) :: field(nxyz(1)+2,nxyz(2)+1,nxyz(3)+1,3)
!!$  REAL (pr) :: the_tke, the_int_length,total_diss
!!$  INTEGER   :: i, io_status
!!$  !CHARACTER (LEN=LEN(filename))  :: filename2
!!$
!!$  !* Initialize fft's on the first call
!!$  pi2 = 8.0D0 *atan(1.0D0 )
!!$
!!$  IF( start ) THEN
!!$     print *,' In user_stats  initializing fft''s '
!!$     CALL init_fft(nxyz(1),nxyz(2),nxyz(3),pi2,pi2,pi2, .true. )
!!$  END IF
!!$
!!$  !CALL test_fft()
!!$  !stop
!!$
!!$  ! Save the  flat u array  into the field 
!!$  field = 0.0_pr
!!$  DO i=1,nwlt
!!$     field(indx(i,1)+1,indx(i,2)+1,indx(i,3)+1,1) = u(i,1)
!!$  END DO
!!$  DO i=1,nwlt
!!$     field(indx(i,1)+1,indx(i,2)+1,indx(i,3)+1,2) = u(i,2)
!!$  END DO
!!$  DO i=1,nwlt
!!$     field(indx(i,1)+1,indx(i,2)+1,indx(i,3)+1,3) = u(i,3)
!!$  END DO
!!$
!!$  CALL rtoft(field(:,:,:,1))
!!$  CALL rtoft(field(:,:,:,2))
!!$  CALL rtoft(field(:,:,:,3))
!!$
!!$  CALL print_spectra2(field(:,:,:,1),field(:,:,:,2),field(:,:,:,3),&
!!$       TRIM(filename)//"it"//it_string//'.spectra',nxyz(1),nxyz(2),nxyz(3),the_tke,total_diss )
!!$
!!$!  CALL tke( field(:,:,:,1),field(:,:,:,2),field(:,:,:,3), the_tke, the_int_length )
!!$  PRINT *,' '
!!$  PRINT *,'******************* Turbulent statistics ******************* '
!!$  PRINT *,'* TKE                = ', the_tke
!!$  PRINT *,'* TKE real space     = ', SUM( Da*(u(:,1)**2 +u(:,2)**2 + u(:,3)**2) )
!!$
!!$  PRINT *,'* Total Dissipation  = ', total_diss
!!$  PRINT *,'******************* End Turbulent statistics *************** '
!!$  PRINT *,' '
!!$
!!$  ! make sure that any log files exist, and if not create them.
!!$  !filename2 = TRIM(filename)//'.turb.stats'
!!$  CALL open_file(TRIM(filename)//'.turb.stats', it, 13, 1, .TRUE., .TRUE.)
!!$
!!$  IF( start ) WRITE(13,'("% time iteration tke total_dissipation ")')
!!$
!!$  WRITE(13,'(E12.5,1x,I10,1x,3(E12.5,1x) )') t,it,the_tke,total_diss
!!$  CLOSE (13)
!!$     
!!$  start = .FALSE.
!!$
!!$END SUBROUTINE other_stats_XXX

  !******************************************************************************************
  !************************************* SGS MODEL ROUTINES *********************************
  !******************************************************************************************


  !
  ! Intialize sgs model
  ! This routine is called once in the first
  ! iteration of the main time integration loop.
  ! weights and model filters have been setup for first loop when this routine is called.
  !
  SUBROUTINE sgs_model_setup( nlocal )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    INTEGER, SAVE :: nlocal_last = 0
    INTEGER :: i, k, ii, j, j_df, wlt_type, face_type, idim

    IF( nlocal /= nlocal_last) THEN
       IF( ALLOCATED(sgs_mdl_force) ) DEALLOCATE(sgs_mdl_force)
       ALLOCATE(sgs_mdl_force(1:nlocal, n_integrated))
       sgs_mdl_force = 0.0_pr
       PRINT *,' Reallocating sgs_mdl_force(1:nlocal, n_integrated) ', nlocal,n_integrated
       IF( ALLOCATED(delta) ) DEALLOCATE(delta)
       ALLOCATE( delta(1:nlocal) )
       IF(sgsmodel == sgsmodel_LDM) THEN
          IF( ALLOCATED(nuI) ) DEALLOCATE( nuI )
          ALLOCATE( nuI(1:nlocal) )
          IF( ALLOCATED(one_T) ) DEALLOCATE( one_T )
          ALLOCATE( one_T(1:nlocal) )
       END IF
       IF( sgsmodel_DSM <= sgsmodel .AND. sgsmodel <= sgsmodel_LDKMG ) THEN
          IF( ALLOCATED(nuK) ) DEALLOCATE( nuK )
          ALLOCATE( nuK(1:nlocal) )
          IF ( ALLOCATED(kprod_coeff)) DEALLOCATE(kprod_coeff)
          ALLOCATE( kprod_coeff(1:nlocal) )
       END IF
    END IF

    !
    ! this part to find grid-filter local width delta(i) for LDM model
    !
    ! this is for uniform mesh, for streched meshes use DB_get_all_local_h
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
    PRINT *,'MINMAX delta', MINVAL( delta(:) ), MAXVAL( delta(:) )

    nlocal_last = nlocal

  END SUBROUTINE sgs_model_setup

  !
  ! calculate sgs model forcing term
  ! user_sgs_force is called int he beginning of each times step in time_adv_cn().
  ! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
  ! where nlocal should be nwlt.
  ! 
  ! Accesses u from field module, 
  !          j_lev from wlt_vars module,
  !
  SUBROUTINE  sgs_force ( u, nlocal)
    IMPLICIT NONE

    INTEGER,                         INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u

    INTEGER                                      :: idim, i, ie, deriv_meth_sgs
    REAL (pr), DIMENSION (1,nlocal,dim)          :: du, d2u
    REAL (pr), DIMENSION (1:nlocal,6) :: tau_ij 
    REAL (pr), DIMENSION (nlocal)     :: nu_t !turbulent eddy viscosity 
    LOGICAL,   SAVE :: init_flag = .TRUE. !true if we are initializing the model

    IF(  IC_restart ) init_flag = .FALSE.

    deriv_meth_sgs = 1  ! define deriviative method to use (see c_diff_fast )

    !This is commented out to restart from non LDM case...  
    ! IF( IC_restart )  init_flag = .FALSE. ! use save Ilm Imm if we restarted..

    !
    ! Find total resolved diss even if we are not using a model
    !

    CALL Sij( u(1:nlocal,1:dim) ,nlocal, tau_ij(:,1:6) )
    !now tau_ij -> S_ij

    DO i=1,nlocal 
       nu_t(i) =  2.0_pr *(  tau_ij(i,1)*tau_ij(i,1) + tau_ij(i,2)*tau_ij(i,2) + tau_ij(i,3)*tau_ij(i,3) ) + &
            4.0_pr *( tau_ij(i,4)*tau_ij(i,4) + tau_ij(i,5)*tau_ij(i,5) + tau_ij(i,6)*tau_ij(i,6) )
       ! nu_t - twoSijSij
    END DO

    total_resolved_diss = SUM( dA*nu* nu_t )

    PRINT *,'SGS model = ', sgsmodel
    
    !find nu_t turbulent eddy viscosity
    SELECT CASE (sgsmodel)
    CASE(sgsmodel_fixSM:sgsmodel_GDM) !constant(1) and dynamic(2-3) coefficient Smagorinski
       CALL sgs_GDM_model( u(1:nlocal,1:dim), tau_ij, nu_t,  nlocal) ! I am passing the tensor, since there is no need to calculate it again. 
       ! output: tau_ij <- tau_ij, 
       !         nu_t <- nu_t
    CASE (sgsmodel_LDM) !Lagrangian dynamic coefficient Smagorinski (LDM)
       CALL sgs_LDM_model ( u, tau_ij, nu_t,  nlocal, init_flag ) 
    CASE (sgsmodel_DSM) !Dynamic Structure Function (DSM)
       CALL sgs_DSM_model ( u, tau_ij, nu_t,  nlocal, init_flag ) 
    CASE (sgsmodel_LKM) !"static" k-based eddy-viscosity model (LKM)
       CALL sgs_LKM_model ( u, tau_ij, nu_t,  nlocal, init_flag ) 
    CASE (sgsmodel_LDKMB) !dynamic k-based eddy-viscosity model based Bardina scaling (LDKMB)
       CALL sgs_LDKMB_model ( u, tau_ij, nu_t,  nlocal, init_flag ) 
    CASE (sgsmodel_LDKMG) !dynamic k-based eddy-viscosity model based on Geramno identity (LDKMG)
       CALL sgs_LDKMG_model ( u, tau_ij, nu_t,  nlocal, init_flag ) 
    CASE DEFAULT
       PRINT *, 'Error, Unknown model type in sgs_mdl_force(), sgsmodel = ', sgsmodel
       PRINT *, 'Exiting...'
       STOP
    END SELECT

    !find d(tau_ij)/dx_j
    CALL c_diff_fast(tau_ij(:,1), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, 1, 1, 1) !d tau_11/dx_i
    sgs_mdl_force(:,1) = du(1,:,1)!d tau_11/dx_1
    CALL c_diff_fast(tau_ij(:,2), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, 1, 1, 1) !d tau_22/dx_i
    sgs_mdl_force(:,2) = du(1,:,2)!d tau_22/dx_2
    CALL c_diff_fast(tau_ij(:,3), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, 1, 1, 1) !d tau_33/dx_i
    sgs_mdl_force(:,3) = du(1,:,3)!d tau_33/dx_3
    CALL c_diff_fast(tau_ij(:,4), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, 1, 1, 1) !d tau_12/dx_i
    sgs_mdl_force(:,1) =  sgs_mdl_force(:,1) + du(1,:,2) ! d tau_11/dx_1 + d tau_12/dx_2
    sgs_mdl_force(:,2) =  sgs_mdl_force(:,2) + du(1,:,1) ! d tau_22/dx_2 + d tau_21/dx_1
    CALL c_diff_fast(tau_ij(:,5), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, 1, 1, 1) !d tau_13/dx_i
    sgs_mdl_force(:,1) =  sgs_mdl_force(:,1) + du(1,:,3) ! d tau_11/dx_1 + d tau_12/dx_2 + d tau_13/dx_3
    sgs_mdl_force(:,3) =  sgs_mdl_force(:,3) + du(1,:,1) ! d tau_33/dx_3 + d tau_31/dx_1
    CALL c_diff_fast(tau_ij(:,6), du, d2u, j_lev, nlocal, deriv_meth_sgs, 10, 1, 1, 1) !d tau_23/dx_i
    sgs_mdl_force(:,2) =  sgs_mdl_force(:,2) + du(1,:,3) ! d tau_22/dx_2 + d tau_21/dx_1 + d tau_23/dx_3
    sgs_mdl_force(:,3) =  sgs_mdl_force(:,3) + du(1,:,2) ! d tau_33/dx_3 + d tau_31/dx_1 + d tau_32/dx_2
    
!!$    DO ie=1, n_integrated
!!$       WRITE(*,'("MinMaxVal sgs_mdl_force(:,",i2,"): ",E12.5,1x,E12.5)')  ie, MINVAL(sgs_mdl_force(:,ie)), MAXVAL(sgs_mdl_force(:,ie))
!!$    END DO
        
    init_flag = .FALSE.
    
  END  SUBROUTINE sgs_force

  SUBROUTINE Ksgs_init(u_filt, Ksgs, ttke, nlocal)  
  
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,6), INTENT (INOUT) :: u_filt
    REAL (pr), DIMENSION (nlocal), INTENT (INOUT) :: Ksgs

    REAL (pr) :: ttke, ttKsgs

    ! calculating Ksgs based on grid and test filter quantities
    Ksgs(:) = u_filt(:,4)**2+u_filt(:,5)**2+u_filt(:,6)**2
    IF (LijLowPassFilter) THEN
       !explicit test lowpass_filtering 
       CALL local_lowpass_filt( Ksgs(:), j_lev, nlocal, 1, 1, 1, &
            lowpass_filt_type, tensorial_filt )
    ELSE
       !explicit test twoeps_wlt_filtering
       CALL wlt_filt_wmask(Ksgs(:),1,u_g_mdl_testfilt_mask) !testfilt Lij
    END IF
    Ksgs(:) = 0.5_pr*( Ksgs(:) - (u_filt(:,1)**2+u_filt(:,2)**2+u_filt(:,3)**2) ) 
    IF(Mcoeff > 1.0_pr)  Ksgs(:) = Ksgs(:)/ ( Mcoeff**(2.0_pr/3.0_pr) -1.0_pr )
    PRINT *,'no.times Ksgs<0', COUNT(Ksgs(:) < 0.0_pr)
    Ksgs(:) = ABS( Ksgs(:) )
    ttKsgs = SUM( (dA(:)/sumdA)*Ksgs(:) )
    print *, 'total Ksgs =', ttKsgs, ttKsgs/ttke
    IF( alpha_k > 0.0_pr) THEN 
       !rescaling, so Ksgs has prescribed value
       IF(ttKsgs > 0.0_pr) THEN
          Ksgs(:) = Ksgs(:)*( alpha_k*ttke/((1._pr-alpha_k)*ttKsgs) )
       ELSE
          PRINT *, 'ERROR: total Ksgs=0'
          STOP
       END IF
    END IF
    PRINT *, '....... initialized Ksgs to a its average'
    ttKsgs = SUM(dA*Ksgs(:))/sumdA
    print *, 'average Ksgs=', ttKsgs, ttKsgs/ttke
    
  END SUBROUTINE Ksgs_init

  SUBROUTINE const_SGS_dissipation (rescale_tau_ij, eps_scale)

    IMPLICIT NONE
    REAL (pr), INTENT(OUT) :: rescale_tau_ij
    REAL (pr), INTENT(OUT) :: eps_scale
    REAL (pr) :: eps_old

    !
    ! try const SGS dissipation, after initial adaptation
    !
    Psgs_diss = total_sgs_diss/(total_resolved_diss+total_sgs_diss)
    WRITE(*,'(A)') 'Adapting epsilon for constant SGS diss '
    WRITE(*,'(A, e15.5 )') 'total_resolved_diss:', total_resolved_diss
    WRITE(*,'(A, e15.5 )') 'total_sgs_diss     :', total_sgs_diss
    WRITE(*,'(A, e15.5 )') '% SGS diss         :', Psgs_diss
    WRITE(*,'(A, e15.5 )') '% SGS diss (Goal)  :', Psgs_diss_goal
    WRITE(*,'(A, e15.5 )') 'Current Epsilon    :', eps
    eps_old = eps !save eps old
    eps = SQRT(eps_old**2 * (Psgs_diss_goal/(1-Psgs_diss_goal)) * &
         (total_resolved_diss/total_sgs_diss) )
    eps =  eps_old + q_eps * ( eps-eps_old)
       
    WRITE(*,'(A, e15.5 )') 'New Epsilon        :', eps
    WRITE(*,'(A, 2(e15.5,1x) )') 'Clip eps between eps min/max', eps_min, eps_max
    eps = MAX( eps_min, MIN(eps_max, eps) )
    WRITE(*,'(A, e15.5 )') 'New Epsilon (Clipped):', eps
    eps_scale = (eps / eps_old)**2
    WRITE(*,'(A, e15.5 )') 'eps**2/eps_old**2 :', eps_scale
    ! limit eps_scale
    eps_scale =  1.0_pr + SIGN( MIN( ABS(eps_scale - 1.0_pr ), max_eps_scale),eps_scale - 1.0_pr)
    WRITE(*,'(A, e15.5 )') 'limited eps_scale :', eps_scale
    rescale_tau_ij = sgs_gain*(eps_scale -1.0_pr ) + 1.0_pr
    PRINT*,'sgs_gain = ',sgs_gain
    PRINT*,'rescale_tau_ij = sgs_gain(eps_scale -1.0_pr ) + 1.0_pr ',rescale_tau_ij

  END SUBROUTINE const_SGS_dissipation


  !****************************************************************************************
  !*                           Global Dynamic Smagorinsky Model (GDM)                     *
  !****************************************************************************************
  !!
  ! find turbulent eddy viscosity for dynamic smagorinski  model
  !
  ! dynCs -result 
  ! s_ij  - sij based on u>eps+adj
  ! nwlt
  ! u_in - u on current adaptive grid (u>eps+adj)
  !
  ! Globals accessed
  !  sgsmodel ! 2 averaged Dynamic coeff, 3 non-averaged,else error
  !  Cs - Cs = the Averaged Dynamic Coeff (For either sgsmodel case)
  !  sgsmodel_coef1 - Cs is multiplied by sgsmodel_coef1 (if sgsmodel_coef1 /= 0.0)
  !
  SUBROUTINE sgs_GDM_model( u_in, tau_ij, nu_t,  nlocal) 
    !comiing in: tau_ij <- Sij, nu_t <- twoSijSij
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (1:nlocal,dim), INTENT (IN) :: u_in
    REAL (pr), DIMENSION (1:nlocal,6), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient
    REAL (pr), DIMENSION (1:nlocal,6) :: S_ij
    REAL (pr), DIMENSION (1:nlocal) :: Smod, Smod2, trace
    REAL (pr), DIMENSION (1:nlocal,6) :: SSijgeps,SM, L 
    REAL (pr) :: rescale_tau_ij, eps_scale
    INTEGER :: i, ie

    IF( dim /= 3 ) THEN
       PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       PRINT *, 'Exiting...'
       stop
    END IF

    IF(sgsmodel > sgsmodel_GDM ) THEN !problem
       PRINT *,'sgsmodel should be <4 to call sgs_GDM_model()'
       STOP
    END IF

    PRINT *,'In sgs_GDM_model() '
    PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
    PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
    PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
    
    IF(mdl_filt_type_grid ==0) THEN
       !Sij are alredy calculated if no additional filtering is done
       S_ij = tau_ij
       Smod(:)=nu_t(:)
    ELSE
       !
       ! grid filter u_in, Save it in L(:,4:6)
       !
       L(:,4:6) = u_in(:,1:3)  
       CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)
       
       ! find Sij (based on grid filtered u)
       CALL Sij( L(:,4:6),nlocal, s_ij )
       
       ! find  ||S_gridfilt||
       DO i=1,nlocal
          Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
       END DO
    END IF

    IF(sgsmodel == sgsmodel_fixSM ) THEN
       Cs = sgsmodel_coef1
    ELSE IF(sgsmodel == sgsmodel_dynSM .OR. sgsmodel == sgsmodel_GDM) THEN
       ! find ||S_gridfilt|| Sij_gridfilt (6 components)
       DO i=1,6
          tau_ij(:,i) =  Smod(:) * s_ij(:,i)
       END DO
       !
       ! test filter ||S_gridfilt|| Sij_gridfilt 
       !
       CALL wlt_filt_wmask(tau_ij,6,u_g_mdl_testfilt_mask)
       
       ! now tau_ij == ( ||S_gridfilt|| Sij_gridfilt )_testfilt
       
       ! 
       !  test filter u and save in L(:,1:3)
       ! 
       L(:,1:3) = u_in(:,1:3)
       CALL wlt_filt_wmask(L(:,1:3) ,3,u_g_mdl_testfilt_mask) 
       
       ! find Sij based on the test filtered  u
       CALL Sij( L(:,1:3) ,nlocal, SM )
       ! now SM is S_ij
       
       ! find  ||S>2eps|| (store it in Smod2 )
       DO i=1,nlocal
          Smod2(i) =  SQRT( &
               2.0_pr *(  SM(i,1)*SM(i,1) + SM(i,2)*SM(i,2) + SM(i,3)*SM(i,3) ) + &
               4.0_pr *( SM(i,4)*SM(i,4) + SM(i,5)*SM(i,5) + SM(i,6)*SM(i,6) ) )
       END DO
       
       ! find ||S>2eps|| Sij>2eps (6 components)
       DO i=1,6
          SM(:,i) = Smod2(:) * SM(:,i)
       END DO
       !now SM == ||S>2eps|| Sij>2eps
       
       !
       ! find Mij
       DO i=1,6
          PRINT *,' Mij =',Mcoeff ,'* |S>2eps| Sij>2eps - (|S|Sij )>2eps '
          SM(:,i) = Mcoeff* SM(:,i) - tau_ij(:,i)
       END DO
       
       !
       ! Subtract trace for Mij (in SM)
       ! only makes sense in dim=3 case
       !
       trace(:) = (SM(:,1) + SM(:,2) + SM(:,3)) 
       IF( Mijtraceless ) THEN
          DO i=1,nlocal
             trace(i) =  trace(i)/3.0_pr
             SM(i,1:3) = SM(i,1:3) - trace(i)
          END DO
          trace(:) = (SM(:,1) + SM(:,2) + SM(:,3)) 
       END IF
       
       !
       ! find u_gridfilt u_gridfilt
       !note   L(:,4:6) = u_in(:,1:3)_gridfilt
       tau_ij(:,1) = L(:,4) * L(:,4) !u_in(:,1) * u_in(:,1)
       tau_ij(:,2) = L(:,5) * L(:,5) !u_in(:,2) * u_in(:,2)
       tau_ij(:,3) = L(:,6) * L(:,6) !u_in(:,3) * u_in(:,3)
       tau_ij(:,4) = L(:,4) * L(:,5) !u_in(:,1) * u_in(:,2)
       tau_ij(:,5) = L(:,4) * L(:,6) !u_in(:,1) * u_in(:,3)
       tau_ij(:,6) = L(:,5) * L(:,6) !u_in(:,2) * u_in(:,3)
       
       !
       ! The first version is Lij = (ugrid ugrid)_test - u_test u_test
       !
       IF( .NOT. DynMdlFiltLijLast ) THEN
          CALL wlt_filt_wmask(tau_ij(:,1:6) ,6,u_g_mdl_testfilt_mask) !testfilt Lij 
       END IF
       
       !
       ! find Lij, Note that u_test is in L(:,1:3)
       ! so the order is important here.
       !
       L(:,4) = tau_ij(:,4) - L(:,1) * L(:,2)
       L(:,5) = tau_ij(:,5) - L(:,1) * L(:,3)
       L(:,6) = tau_ij(:,6) - L(:,2) * L(:,3)
       L(:,1) = tau_ij(:,1) - L(:,1) * L(:,1)
       L(:,2) = tau_ij(:,2) - L(:,2) * L(:,2)
       L(:,3) = tau_ij(:,3) - L(:,3) * L(:,3)
       
       !
       ! The second  version is Lij = (ugrid ugrid - u_test u_test )_test
       !
       IF(  DynMdlFiltLijLast ) THEN
          CALL wlt_filt_wmask(L(:,1:6) ,6,u_g_mdl_testfilt_mask) !testfilt Lij 
       END IF
       
       !
       ! Subtract trace for Lij (in SM)
       ! only makes sense in dim=3 case
       !
       trace(:) = (L(:,1) + L(:,2) + L(:,3)) 
       IF( Lijtraceless ) THEN
          DO i=1,nlocal
             trace(i) =  trace(i)/3.0_pr
             L(i,1:3) = L(i,1:3) - trace(i)
          END DO
          trace(:) = (L(:,1) + L(:,2) + L(:,3)) 
       END IF
       !
       ! find find LijMij and MijMij
       ! (store LijMij in tau_ij(:,1) and
       ! store MijMij in tau_ij(:,2)
       !
       tau_ij(:,1) = L(:,1)*SM(:,1) + L(:,2)*SM(:,2) + L(:,3)*SM(:,3) + &
            2.0_pr *( L(:,4)*SM(:,4) + L(:,5)*SM(:,5) + L(:,6)*SM(:,6))
       
       tau_ij(:,2) = SM(:,1)*SM(:,1) + SM(:,2)*SM(:,2) + SM(:,3)*SM(:,3) + &
            2.0_pr *( SM(:,4)*SM(:,4) + SM(:,5)*SM(:,5) + SM(:,6)*SM(:,6))
       !
       ! find dynCs = <LijMij>/<MijMij> 
       ! 
       ! in either case calculate the averaged value of Cs
       ! to be logged in __.case_isoturb.log
       
       !possible different weigting delta(:)^(-n) to put more weight where small scales are, i.e. where dissipation is.
       Cs = - 0.5* SUM(dA*tau_ij(:,1)) / SUM(dA*tau_ij(:,2))
       IF( sgsmodel_coef1 /= 0.0_pr ) THEN 
          Cs =  Cs * sgsmodel_coef1 !damping of global dynamic coefficient
          PRINT *, 'sgs_GDM_model() Setting  Cs =  Cs * sgsmodel_coef1 '
       END IF
       IF( clip_Cs ) THEN
          Cs =  MAX(Cs , 0.0_pr )
          PRINT *, 'Cs =  MAX(Cs , 0.0_pr ) '
       END IF
    END IF

    !
    ! here we need |S_(on adaptive grid)|
    ! if we need |S| with Sij based on u_in
    ! IF( mdl_filt_type_grid == 0 ) then Smod has what we need from
    ! above. If not we use already calculated one.
    IF( mdl_filt_type_grid /= 0 .AND. .NOT. DynSmodGridFilt ) THEN
       Smod(:) = nu_t(:)
    END IF

    ! Now calculate nu_t
    !  Cs * ||S||
    IF( sgsmodel == sgsmodel_fixSM .OR. sgsmodel == sgsmodel_dynSM ) THEN 
       nu_t(:) =  Cs * Smod(:)
    ELSE IF( sgsmodel == sgsmodel_GDM ) THEN !find local Cs
       nu_t(:) = - 0.5 *tau_ij(:,1)/ tau_ij(:,2)
       IF( sgsmodel_coef1 /= 0.0_pr ) THEN
          nu_t(:) =   nu_t(:) * sgsmodel_coef1
          PRINT *, 'sgs_GDM_model() Setting  Clocal(:) =  Clocal(:) * sgsmodel_coef1 '
       END IF
       IF( clip_Cs ) THEN
          PRINT *, ' Number of points in Clocal to be clipped:',COUNT( nu_t(:) < 0.0_pr )
          nu_t(:) =  MAX( nu_t(:) , 0.0_pr )
          PRINT *, 'Cs_local =  MAX(Cs_local , 0.0_pr ) '
       END IF
       nu_t(:) =  nu_t(:) * Smod(:)
       PRINT *, 'nu_t before clipping: MINMAXVAL (nu_t(:) ) ', MINVAL (nu_t(:) ), MAXVAL (nu_t(:) )
       PRINT *,'Dynamic Smagorinski Coeff = ', Cs
       
       ! clip nu + nu_t(:) if called for
       !
       IF( clip_nu_nut ) THEN
          PRINT *, 'Dyn_Smag number of points of (nu +  nu_t(:)) < 0.0 =',&
               COUNT( nu + nu_t(:) < 0.0_pr )
          nu_t(:) =  MAX( nu_t(:), -nu )
          PRINT *, 'nu_t after clipping: MINMAXVAL (nu_t(:) ) ', MINVAL (nu_t(:) ), MAXVAL (nu_t(:) )
       END IF
    ENDIF

    DO ie = 1, 6
       tau_ij(:,ie) = 2.0_pr * nu_t(:) * S_ij(:,ie) !SGS stress
    END DO

    !
    ! find SGS dissipation: -tauij Sij and store in smod2(:)
    !
    smod2(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
         2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))

    ! calculate total SGS diss
    total_sgs_diss = SUM( dA* smod2 ) 

    IF( do_const_diss ) THEN
       CALL const_SGS_dissipation (rescale_tau_ij, eps_scale)
       WRITE(*,'(A)') 'Rescaling nu_t & tau_ij'
       nu_t(:) = rescale_tau_ij * nu_t(:)
       tau_ij = rescale_tau_ij * tau_ij
       !
       ! find SGS dissipation: -tauij Sij and store in smod2(:)
       !
       smod2(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
            2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))
       
       ! calculate total SGS diss
       total_sgs_diss = SUM( dA* smod2 ) 
       WRITE(*,'(A, e15.5 )') 'Re-Calculate total_sgs_diss:', total_sgs_diss
       WRITE(*,'(A, e15.5 )') '% SGS diss (new)           :', &
            total_sgs_diss/(total_resolved_diss+total_sgs_diss)
     END IF

  END SUBROUTINE sgs_GDM_model

  !========================================================================================
  !=                                    END of GDM                                        =
  !========================================================================================


  !****************************************************************************************
  !*                    Lagrangian Dynamic Smagorinsky Model (LDM)                        *
  !****************************************************************************************
  ! LDM Model form
  ! 0 - pure convection of Ilm & Imm
  ! 1 - explicit integration of Ilm & Imm
  ! 2 - implicit (except for 1/T, LijMij and MijMij which are calculated once explicitly)
  ! 3 - implicit (except for LijMij and MijMij which are calculated once explicitly)


  SUBROUTINE LDM_rhs (user_rhs, u_integrated, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift, i
    INTEGER, PARAMETER :: meth=1

    !Note: derivatives are passed to take adantage of vector wavelet transform.  
    !They can be done in this subroutine as well.

    IF( mdl_form == 0 ) THEN        !pure convection of Ilm and Imm
       !
       ! Ilm
       !
       shift=(n_var_Ilm-1)*ng
       ie = n_var_Ilm
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3)  + nuI(:)*SUM(d2u(n_var_Ilm,:,:),2) 
       !
       ! Imm
       !
       shift=(n_var_Imm-1)*ng
       ie = n_var_Imm
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3)  + nuI(:)*SUM(d2u(n_var_Imm,:,:),2) 
    ELSE IF( mdl_form == 1 ) THEN  !EXPLICIT
       !
       ! Ilm
       !
       shift=(n_var_Ilm-1)*ng
       ie = n_var_Ilm
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) + sgs_mdl_force(:,ie)  + nuI(:)*SUM(d2u(ie,:,:),2) 
       !
       ! Imm
       !
       shift=(n_var_Imm-1)*ng
       ie = n_var_Imm
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) + sgs_mdl_force(:,ie) + nuI(:)*SUM(d2u(ie,:,:),2) 
    ELSE IF ( mdl_form == 2 ) THEN  !implicit with 1/T=const 
       ! sgs_mdl_force(:,n_var_Ilm) == LijMij
       ! sgs_mdl_force(:,n_var_Imm) == MijMi
       ! one_T(:) = 1/(delta^(1/4) *theta) * (Ilm Imm )^1/8 ( = 1/T ) for deltaMij=.FALSE.
       ! one_T(:) = 1/(delta*theta) * (Ilm Imm )^1/8 ( = 1/T )        for deltaMij=.TRUE.
       !
       ! Ilm
       !
       shift=(n_var_Ilm-1)*ng
       ie = n_var_Ilm
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) +  &
            one_T(:) * (sgs_mdl_force(:,ie) - u_integrated(:,ie) ) + nuI(:)*SUM(d2u(ie,:,:),2) 
       !
       ! Imm
       !
       shift=(n_var_Imm-1)*ng
       ie = n_var_Imm
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) +  &
            one_T(:) * (sgs_mdl_force(:,ie) - u_integrated(:,ie) ) + nuI(:)*SUM(d2u(ie,:,:),2) 
    ELSE IF ( mdl_form == 3 ) THEN  !implicit with 1/T variable
       ! sgs_mdl_force(:,n_var_Ilm) == LijMij
       ! sgs_mdl_force(:,n_var_Imm) == MijMij
       ! one_T(:) = 1/(delta^(1/4) *theta)  or  = 1/(delta*theta)
       !
       ! Ilm
       !
       shift=(n_var_Ilm-1)*ng
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(n_var_Ilm,:,1) - u_integrated(:,2)*du(n_var_Ilm,:,2) - &
            u_integrated(:,3)*du(n_var_Ilm,:,3) +  &
            one_T(:) * MAX(0.0_pr, u_integrated(:,n_var_Ilm)*u_integrated(:,n_var_Imm) ) ** (0.125_pr) * &
            (sgs_mdl_force(:,n_var_Ilm) - u_integrated(:,n_var_Ilm) ) + nuI(:)*SUM(d2u(n_var_Ilm,:,:),2) 
       !
       ! Imm
       !
       shift=(n_var_Imm-1)*ng
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(n_var_Imm,:,1) - u_integrated(:,2)*du(n_var_Imm,:,2) - &
            u_integrated(:,3)*du(n_var_Imm,:,3) +  &
            one_T(:) * MAX(0.0_pr,u_integrated(:,n_var_Ilm)*u_integrated(:,n_var_Imm) ) ** (0.125_pr) * &
            (sgs_mdl_force(:,n_var_Imm) - u_integrated(:,n_var_Imm) ) + nuI(:)*SUM(d2u(n_var_Imm,:,:),2)
    END IF

  END SUBROUTINE LDM_rhs

  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  SUBROUTINE LDM_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u, u_prev
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u ! 2nd derivatives for u 

    INTEGER :: ie, shift
    !--Form right hand side of Navier--Stokes equations

    IF( mdl_form == 0 .OR. mdl_form == 1  ) THEN
       !
       ! Ilm
       !
       shift=(n_var_Ilm-1)*ng
       ie = n_var_Ilm
       ! Drhs = 
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(ie,:,1) - u_prev(:,2)*du(ie,:,2) &
            - u_prev(:,3)*du(ie,:,3) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) - u(:,3)*du(ne+ie,:,3) &
            + nuI(:)*SUM(d2u(n_var_Ilm,:,:),2)
       !
       ! Imm
       !
       shift=(n_var_Imm-1)*ng
       ie = n_var_Imm
       ! Drhs = 
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(ie,:,1) - u_prev(:,2)*du(ie,:,2) &
            - u_prev(:,3)*du(ie,:,3) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) - u(:,3)*du(ne+ie,:,3)&
            + nuI(:)*SUM(d2u(n_var_Imm,:,:),2)
    ELSE IF ( mdl_form == 2 ) THEN  !implicit
       ! sgs_mdl_force(:,n_var_Ilm) == LijMij
       ! sgs_mdl_force(:,n_var_Imm) == MijMij
       ! one_T(:) = 1/(delta^(1/4) *theta) * (Ilm Imm )^1/8 or
       ! one_T(:) = 1/(delta*theta) * (Ilm Imm )^1/8
       !
       ! Drhs(Ilm) = - u_prev d Ilm/dx_i - u dIlm_prev/ Dx_i 
       !   + ( IlmImm)^(1/8)  /( 8*theta*delta^(1/4) )  &
       !   * ( LijMij*( Ilm/Ilm_prev + Imm/Imm_prev) - 9*Ilm - Ilm_prev*Imm/Imm_prev )         
       !
       ! where, _prev is value from prev time step and all non_prev are perterbations
       ! du(ne+ie,:,1) is du_prev(ie)/dx_1
       
       shift=(n_var_Ilm-1)*ng
       
       ! Drhs = 
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(n_var_Ilm,:,1) - u_prev(:,2)*du(n_var_Ilm,:,2) &
            - u_prev(:,3)*du(n_var_Ilm,:,3) &
            - u(:,1)*du(ne+n_var_Ilm,:,1) - u(:,2)*du(ne+n_var_Ilm,:,2) &
            - u(:,3)*du(ne+n_var_Ilm,:,3) - one_T(:) * u(:,n_var_Ilm) &
            + nuI(:)*SUM(d2u(n_var_Ilm,:,:),2)
       !
       ! Drhs(Imm) = - u_prev d Imm/dx_i - u dImm_prev/ Dx_i 
       !   + Imm*( Imm_prev Imm_prev)^(1/8)  /( 8*theta*delta^(1/4) )  &
       !   * ( 2.0*MijMij/Imm_prev - 10 )         
       !
       ! where, _prev is value from prev time step and all non_prev are perterbations
       ! du(ne+ie,:,1) is du_prev(ie)/dx_1
       shift=(n_var_Imm-1)*ng
       ! Drhs = 
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(n_var_Imm,:,1) - u_prev(:,2)*du(n_var_Imm,:,2) &
            - u_prev(:,3)*du(n_var_Imm,:,3) &
            - u(:,1)*du(ne+n_var_Imm,:,1) - u(:,2)*du(ne+n_var_Imm,:,2) &
            - u(:,3)*du(ne+n_var_Imm,:,3) - one_T(:) * u(:,n_var_Imm) &
            + nuI(:)*SUM(d2u(n_var_Imm,:,:),2)
    ELSE IF ( mdl_form == 3 ) THEN  !implicit
       ! sgs_mdl_force(:,n_var_Ilm) == LijMij
       ! sgs_mdl_force(:,n_var_Imm) == MijMij
       ! one_T(:) = 1/(delta^(1/4) *theta) or 1/(delta*theta)  
       !
       ! Drhs(Ilm) = - u_prev d Ilm/dx_i - u dIlm_prev/ Dx_i 
       !   + ( IlmImm)^(1/8)  /( 8*theta*delta^(1/4) )  &
       !   * ( LijMij*( Ilm/Ilm_prev + Imm/Imm_prev) - 9*Ilm - Ilm_prev*Imm/Imm_prev )         
       !
       ! where, _prev is value from prev time step and all non_prev are perterbations
       ! du(ne+ie,:,1) is du_prev(ie)/dx_1
       shift=(n_var_Ilm-1)*ng
       ! Drhs = 
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(n_var_Ilm,:,1) - u_prev(:,2)*du(n_var_Ilm,:,2) &
            - u_prev(:,3)*du(n_var_Ilm,:,3) &
            - u(:,1)*du(ne+n_var_Ilm,:,1) - u(:,2)*du(ne+n_var_Ilm,:,2) &
            - u(:,3)*du(ne+n_var_Ilm,:,3) &
            + one_T(:)/8.0_pr*MAX(0.0_pr,u_prev(:,n_var_Ilm)*u_prev(:,n_var_Imm))**(0.125_pr) &
            * (  sgs_mdl_force(:,n_var_Ilm)*( u(:,n_var_Ilm)/u_prev(:,n_var_Ilm) + u(:,n_var_Imm)/u_prev(:,n_var_Imm) ) &
            - 9.0_pr * u(:,n_var_Ilm) - u_prev(:,n_var_Ilm) * u(:,n_var_Imm)/u_prev(:,n_var_Imm) ) &
            + nuI(:)*SUM(d2u(n_var_Ilm,:,:),2)
       !
       ! Drhs(Imm) = - u_prev d Imm/dx_i - u dImm_prev/ Dx_i 
       !   + Imm*( Imm_prev Imm_prev)^(1/8)  /( 8*theta*delta^(1/4) )  &
       !   * ( 2.0*MijMij/Imm_prev - 10 )         
       !
       ! where, _prev is value from prev time step and all non_prev are perterbations
       ! du(ne+ie,:,1) is du_prev(ie)/dx_1
       shift=(n_var_Imm-1)*ng
       ! Drhs = 
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(n_var_Imm,:,1) - u_prev(:,2)*du(n_var_Imm,:,2) &
            - u_prev(:,3)*du(n_var_Imm,:,3) &
            - u(:,1)*du(ne+n_var_Imm,:,1) - u(:,2)*du(ne+n_var_Imm,:,2) &
            - u(:,3)*du(ne+n_var_Imm,:,3) &
            + one_T(:)/8.0_pr*MAX(0.0_pr, u_prev(:,n_var_Ilm)*u_prev(:,n_var_Imm))**(0.125_pr)  &
            * (  sgs_mdl_force(:,n_var_Imm)*( u(:,n_var_Ilm)/u_prev(:,n_var_Ilm) + u(:,n_var_Imm)/u_prev(:,n_var_Imm) ) &
            - 9.0_pr * u(:,n_var_Imm) - u_prev(:,n_var_Imm) * u(:,n_var_Ilm)/u_prev(:,n_var_Ilm) ) &
            + nuI(:)*SUM(d2u(n_var_Imm,:,:),2)
    END IF
  END SUBROUTINE LDM_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE LDM_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift,shiftIlm,shiftImm
    
    IF( mdl_form == 0 .OR. mdl_form == 1 ) THEN
       !
       ! Ilm
       !
       shift=(n_var_Ilm-1)*ng
       ie = n_var_Ilm
       ! Drhs = 
       user_Drhs_diag(shift+1:shift+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) + nuI(:)*SUM(d2u,2)
       !
       ! Imm
       !
       shift=(n_var_Imm-1)*ng
       ie = n_var_Imm
       ! Drhs = 
       user_Drhs_diag(shift+1:shift+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) + nuI(:)*SUM(d2u,2)
    ELSE IF ( mdl_form == 2 ) THEN  !explicit
       ! sgs_mdl_force(:,n_var_Ilm) == LijMij
       ! sgs_mdl_force(:,n_var_Imm) == MijMij
       ! one_T(:) = 1/(delta^(1/4) *theta) * (Ilm Imm )^1/8
       shiftIlm=(n_var_Ilm-1)*ng
       shiftImm=(n_var_Imm-1)*ng
       !
       ! Ilm
       !
       user_Drhs_diag(shiftIlm+1:shiftIlm+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) - one_T(:)	+ nuI(:)*SUM(d2u,2)
       !
       ! Ilm
       !
       user_Drhs_diag(shiftImm+1:shiftImm+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) - one_T(:) + nuI(:)*SUM(d2u,2)
    ELSE IF ( mdl_form == 3 ) THEN  !explicit
       ! sgs_mdl_force(:,n_var_Ilm) == LijMij
       ! sgs_mdl_force(:,n_var_Imm) == MijMij
       ! one_T(:) = 1/(delta^(1/4) *theta) 
       shiftIlm=(n_var_Ilm-1)*ng
       shiftImm=(n_var_Imm-1)*ng
       !
       ! Ilm
       !
       ! -u_i*d_diag + 1/(8*theta*delta^1/4) (IlmImm)^1/8(LijMij/Ilm - 9 )
       !
       user_Drhs_diag(shiftIlm+1:shiftIlm+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) &
            + one_T(:)/8.0_pr &
            *MAX(0.0_pr, u_prev_timestep(shiftIlm+1:shiftIlm+ng)*u_prev_timestep(shiftImm+1:shiftImm+ng))**(0.125_pr)  &
            * (  sgs_mdl_force(:,n_var_Ilm)/u_prev_timestep(shiftIlm+1:shiftIlm+ng)  - 9.0_pr ) &
            + nuI(:)*SUM(d2u,2)
       !
       ! Ilm
       !
       ! -u_i*d_diag + 1/(8*theta*delta^1/4) (IlmImm)^1/8( 2 MijMij/Imm - 10 )
       !
       user_Drhs_diag(shiftImm+1:shiftImm+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) &
            + one_T(:)/8.0_pr &
            *MAX(0.0_pr, u_prev_timestep(shiftIlm+1:shiftIlm+ng)*u_prev_timestep(shiftImm+1:shiftImm+ng))**(0.125_pr)  &
            * (  sgs_mdl_force(:,n_var_Imm)/u_prev_timestep(shiftImm+1:shiftImm+ng)  - 9.0_pr ) &
            + nuI(:)*SUM(d2u,2)
    END IF
  END SUBROUTINE LDM_Drhs_diag

  !
  ! find turbulent eddy viscosity for dynamic smagorinski  model using 
  ! Meneveau's langrangian model avereraging
  !
  ! In this routine we calculate nu_t based on the current value of Ilm, Imm which are convected scalars
  ! and calculate the RHS forcing for the convection of Ilm, Imm for the next time step.
  !
  ! dynCs -result 
  ! s_ij  - sij based on u>eps+adj
  ! nwlt
  ! init_flag - true if we are initializing the model
  !
  ! Globals accessed
  !  sgsmodel ! 2 averaged Dynamic coeff, 3 non-averaged,else error
  !  Cs - Cs = the Averaged Dynamic Coeff (For either sgsmodel case)
  !  sgsmodel_coef1 - Cs is multiplied by sgsmodel_coef1 (if sgsmodel_coef1 /= 0.0)
  !  u(:,n_var) field variables, uvw, Ilm, Imm, pressure
  !
  SUBROUTINE sgs_LDM_model(u_in,  tau_ij, nu_t,  nlocal, init_flag ) 
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nlocal
    LOGICAL, INTENT (IN) :: init_flag !true if we are initializing the model
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,6), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient

    REAL (pr), DIMENSION (1:nlocal,6) :: s_ij 
    REAL (pr), DIMENSION (1:nlocal) :: Smod, Smod2, trace
    REAL (pr), DIMENSION (1:nlocal,6) :: SM, L 
    REAL (pr) :: rescale_tau_ij, eps_scale, rescale_Ilm
    INTEGER :: i, ie, k, ii, j, j_df, wlt_type, face_type, idim

    IF( dim /= 3 ) THEN
       PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       PRINT *, 'Exiting...'
       stop
    END IF

    IF(sgsmodel /= sgsmodel_LDM ) THEN !problem
       PRINT *,'sgsmodel should be 4 to call sgs_LDM_model()'
       STOP
    END IF

    PRINT *,'sgs_LDM_model(), LDMtheta = ', LDMtheta
    PRINT *,'In sgs_LDM_model() '
    PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
    PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
    PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
 
    IF(mdl_filt_type_grid ==0) THEN
       !Sij are alredy calculated if no additional filtering is done
       S_ij = tau_ij
       Smod(:)=nu_t(:)
    ELSE
       !
       ! grid filter u_in, Save it in L(:,4:6)
       !
       L(:,4:6) = u_in(:,1:3)  
       CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)
       
       ! find Sij (based on grid filtered u)
       CALL Sij( L(:,4:6),nlocal, s_ij )
       
       ! find  ||S_gridfilt||
       DO i=1,nlocal
          Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
       END DO
    END IF

    ! find ||S_gridfilt|| Sij_gridfilt (6 components)
    DO i=1,6
       tau_ij(:,i) =  Smod(:) * s_ij(:,i)
    END DO
    !
    ! test filter ||S_gridfilt|| Sij_gridfilt 
    !
    CALL wlt_filt_wmask(tau_ij,6,u_g_mdl_testfilt_mask)

    ! now tau_ij == ( ||S_gridfilt|| Sij_gridfilt )_testfilt

    ! 
    !  test filter u and save in L(:,1:3)
    ! 
    L(:,1:3) = u_in(:,1:3)
    CALL wlt_filt_wmask(L(:,1:3) ,3,u_g_mdl_testfilt_mask) 

    ! find Sij based on the test filtered  u
    CALL Sij( L(:,1:3) ,nlocal, SM )
    ! now SM is S_ij

    ! find  ||S_testfilt|| (store it in Smod2 )
    DO i=1,nlocal
       Smod2(i) =  SQRT( &
            2.0_pr *(  SM(i,1)*SM(i,1) + SM(i,2)*SM(i,2) + SM(i,3)*SM(i,3) ) + &
            4.0_pr *( SM(i,4)*SM(i,4) + SM(i,5)*SM(i,5) + SM(i,6)*SM(i,6) ) )
    END DO

    ! find ||S>2eps|| Sij>2eps (6 components)
    DO i=1,6
       SM(:,i) = Smod2(:) * SM(:,i)
    END DO
    !now SM == ||S>2eps|| Sij>2eps

    !
    ! find Mij
    DO i=1,6
       PRINT *,' Mij =',Mcoeff ,'*  (|S|Sij )>2eps - |S>2eps| Sij>2eps '
       SM(:,i) =  tau_ij(:,i) - Mcoeff* SM(:,i) 
    END DO

    !
    ! Subtract trace for Mij (in SM)
    ! only makes sense in dim=3 case
    !
    trace(:) = (SM(:,1) + SM(:,2) + SM(:,3)) 
    IF( Mijtraceless ) THEN
       DO i=1,nlocal
          trace(i) =  trace(i)/3.0_pr
          SM(i,1:3) = SM(i,1:3) - trace(i)
       END DO
       trace(:) = (SM(:,1) + SM(:,2) + SM(:,3)) 
    END IF

    !
    ! find u_gridfilt u_gridfilt
    !note   L(:,4:6) = u_in(:,1:3)_gridfilt
    tau_ij(:,1) = L(:,4) * L(:,4) !u_in(:,1) * u_in(:,1)
    tau_ij(:,2) = L(:,5) * L(:,5) !u_in(:,2) * u_in(:,2)
    tau_ij(:,3) = L(:,6) * L(:,6) !u_in(:,3) * u_in(:,3)
    tau_ij(:,4) = L(:,4) * L(:,5) !u_in(:,1) * u_in(:,2)
    tau_ij(:,5) = L(:,4) * L(:,6) !u_in(:,1) * u_in(:,3)
    tau_ij(:,6) = L(:,5) * L(:,6) !u_in(:,2) * u_in(:,3)

    !
    ! The first version is Lij = (ugrid ugrid)_test - u_test u_test
    !
    IF( .NOT. DynMdlFiltLijLast ) THEN
       CALL wlt_filt_wmask(tau_ij(:,1:6) ,6,u_g_mdl_testfilt_mask) !testfilt Lij 
    END IF

    !
    ! find Lij, Note that u_test is in L(:,1:3)
    ! so the order is important here.
    !
    L(:,4) = tau_ij(:,4) - L(:,1) * L(:,2)
    L(:,5) = tau_ij(:,5) - L(:,1) * L(:,3)
    L(:,6) = tau_ij(:,6) - L(:,2) * L(:,3)
    L(:,1) = tau_ij(:,1) - L(:,1) * L(:,1)
    L(:,2) = tau_ij(:,2) - L(:,2) * L(:,2)
    L(:,3) = tau_ij(:,3) - L(:,3) * L(:,3)

    !
    ! The second  version is Lij = (ugrid ugrid - u_test u_test )_test
    !
    IF(  DynMdlFiltLijLast ) THEN
       CALL wlt_filt_wmask(L(:,1:6) ,6,u_g_mdl_testfilt_mask) !testfilt Lij 
    END IF

    !
    ! Subtract trace for Lij (in SM)
    ! only makes sense in dim=3 case
    !
    trace(:) = (L(:,1) + L(:,2) + L(:,3)) 
    PRINT *,'Lij(), MINMAXVAL(trace(Lij)) =', MINVAL(trace),MAXVAL(trace)
    IF( Lijtraceless ) THEN
       DO i=1,nlocal
          trace(i) =  trace(i)/3.0_pr
          L(i,1:3) = L(i,1:3) - trace(i)
       END DO
       trace(:) = (L(:,1) + L(:,2) + L(:,3)) 
       PRINT *,'Lij()_traceless, MINMAXVAL(trace(Lij)) =', MINVAL(trace),MAXVAL(trace)
    END IF
    !
    ! find find LijMij and MijMij
    ! (store LijMij in tau_ij(:,1) and
    ! store MijMij in tau_ij(:,2)
    !
    trace(:) =  L(:,1)*SM(:,1) + L(:,2)*SM(:,2) + L(:,3)*SM(:,3) + &
         2.0_pr *( L(:,4)*SM(:,4) + L(:,5)*SM(:,5) + L(:,6)*SM(:,6))

    L(:,1) = trace(:)

    L(:,2) = SM(:,1)*SM(:,1) + SM(:,2)*SM(:,2) + SM(:,3)*SM(:,3) + &
         2.0_pr *( SM(:,4)*SM(:,4) + SM(:,5)*SM(:,5) + SM(:,6)*SM(:,6))

    !  print *,'no.times LijMij<0', count( L:,1) < 0.0_pr)
    !  PRINT *,'MINMAX LijMij', MINVAL( L(:,1) ), MAXVAL( L(:,1) )
    !  PRINT *,'clipping LijMij < 0.0 to 0.0 '
    !  L(:,1) = MAX( L(:,1) , 0.0_pr )


    !
    ! Mij definition including delta^2
    !
    IF ( deltaMij ) THEN
       L(:,1) = delta(:)**2 * L(:,1)
       L(:,2) = delta(:)**4 * L(:,2)
    END IF

    !
    ! initialize Ilm = LijMij and Imm = MijMij
    !
    IF( init_flag ) THEN
       u_in(:,n_var_Ilm) = L(:,1) !initialize Ilm = LijMij only to calculate Cs average for first time step
       ! below Ilm is set to Ilm = Cs * Imm 
       PRINT *, '....... initialized Imm to a its average'
!       u_in(:,n_var_Imm) = L(:,2) ! initialize Imm = MijMij
       u_in(:,n_var_Imm) = SUM(dA*L(:,2))/sumdA ! initialize Imm to a its average
    END IF

    !
    ! find dynCs = Ilm/ Imm 
    ! 
    ! in either case calculate the averaged value of Cs
    ! to be logged in __.case_isoturb.log

    ! In first iteration this is really LijMij/MijMij
    ! but in subsequent iteration it will be Ilm/Imm
    Cs =  0.5* SUM(dA*u_in(:,n_var_Ilm) ) / SUM(dA*u_in(:,n_var_Imm))

    IF( sgsmodel_coef1 /= 0.0_pr ) THEN
       Cs =  Cs * sgsmodel_coef1
       PRINT *, 'sgs_GDM_model() Setting  Cs =  Cs * sgsmodel_coef1 '
    END IF

    IF( clip_Cs ) THEN
       Cs =  MAX(Cs , 0.0_pr )
       PRINT *, 'Cs =  MAX(Cs , 0.0_pr ) '
    END IF

    IF( init_flag ) Then
       ! initialize Ilm = Cseps^2 * Imm 
       u_in(:,n_var_Ilm) = 2.0_pr* Cs * u_in(:,n_var_Imm)
       !TEST
       !Cs_tmp =  0.5* SUM(dA*u_in(:,n_var_Ilm) ) / SUM(dA*u_in(:,n_var_Imm))
       !PRINT *,'Dynamic Smagorinski Coeff, based on  u_in(:,n_var_Ilm) = Cs * u_in(:,n_var_Imm) = ', Cs_tmp
    END IF

    !
    ! clipping Ilm < 0.0 to 0.0
    !
    PRINT *,'MINMAX Ilm', MINVAL( u_in(:,n_var_Ilm) ), MAXVAL( u_in(:,n_var_Ilm) )
    PRINT *,'MINMAX Imm', MINVAL( u_in(:,n_var_Imm) ), MAXVAL( u_in(:,n_var_Imm) )
    print *, 'no.times Ilm<0', count(u_in(:,n_var_Ilm) < 0.0_pr)
    print *, 'no.times Imm<0', count(u_in(:,n_var_Imm) < 0.0_pr)

    !
    ! here we need |S_(on adaptive grid)|
    ! if we need |S| with Sij based on u_in
    ! IF( mdl_filt_type_grid == 0 ) then Smod has what we need from
    ! above. If not we use already calculated one.
    IF( mdl_filt_type_grid /= 0 .AND. .NOT. DynSmodGridFilt ) THEN
       Smod(:) = nu_t(:)
    END IF

    !  PRINT *,'clipping Ilm < 0.0 to 0.0 '
    !  u_in(:,n_var_Ilm) = MAX( u_in(:,n_var_Ilm) , 0.0_pr ) ! clip all LijMij < 0.0 to 0.0 

    nu_t(:) =  0.5 * u_in(:,n_var_Ilm)/ u_in(:,n_var_Imm) !- is different from GDM since definition of Mij is different
    !       IF( sgsmodel_coef1 /= 0.0_pr ) THEN
    !          nu_t(:) =   nu_t(:) * sgsmodel_coef1
    !          PRINT *, 'sgs_GDM_model() Setting  Clocal(:) =  Clocal(:) * sgsmodel_coef1 '
    !       END IF
    IF( clip_Cs ) THEN
       PRINT *, ' Number of points in Clocal to be clipped:',COUNT( nu_t(:) < 0.0_pr )
       nu_t(:) =  MAX( nu_t(:) , 0.0_pr )
       PRINT *, 'Cs_local =  MAX(Cs_local , 0.0_pr ) '
    END IF
    

    ! Now calculate nu_t
    !  Cs * ||S||
    IF( init_flag ) Then
       PRINT * ,'>>>Averaged Cs used<<<'
       nu_t(:) =  Cs * Smod(:) !averaged nu_t
       IF( deltaMij ) nu_t(:) =  delta(:)**2 * nu_t(:)
    ELSE
       ! only for output
       Cs = SUM(dA*nu_t(:)) / sumdA; print *, 'Averaged Cs=', Cs
       
       ! non-averaged Cs case
       PRINT * ,'>>>Local Cs used<<<'
       nu_t(:) =  nu_t(:) * Smod(:)
       IF( deltaMij ) nu_t(:) =  delta(:)**2 * nu_t(:)
    END IF
    
    !
    ! clip nu + nu_t(:) if called for
    !
    IF( clip_nu_nut ) THEN
       PRINT *, 'Dyn_Smag number of points of (nu +  nu_t(:)) < 0.0 =',&
            COUNT( nu + nu_t(:) < 0.0_pr )
       nu_t(:) =  MAX( nu_t(:), -nu )
       PRINT *, 'nu_t after clipping: MINMAXVAL (nu_t(:) ) ', MINVAL (nu_t(:) ), MAXVAL (nu_t(:) )
    END IF

    DO ie = 1, 6
       tau_ij(:,ie) = 2.0_pr * nu_t(:) * S_ij(:,ie) !SGS stress
    END DO

    !
    ! find SGS dissipation: -tauij Sij and store in smod2(:)
    !
    smod2(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
         2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))

    ! calculate total SGS diss
    total_sgs_diss = SUM( dA* smod2 ) 

    IF( do_const_diss ) THEN
       CALL const_SGS_dissipation (rescale_tau_ij, eps_scale)
       WRITE(*,'(A)') 'Rescaling nu_t & tau_ij'
       nu_t(:) = rescale_tau_ij * nu_t(:)
       tau_ij = rescale_tau_ij * tau_ij
       !
       ! find SGS dissipation: -tauij Sij and store in smod2(:)
       !
       smod2(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
            2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))
       
       ! calculate total SGS diss
       total_sgs_diss = SUM( dA* smod2 ) 
       WRITE(*,'(A, e15.5 )') 'Re-Calculate total_sgs_diss:', total_sgs_diss
       WRITE(*,'(A, e15.5 )') '% SGS diss (new)           :', &
            total_sgs_diss/(total_resolved_diss+total_sgs_diss)
       rescale_Ilm = Ilm_gain*(eps_scale -1.0_pr ) + 1.0_pr
       PRINT*,'Ilm_gain = ',Ilm_gain
       PRINT*,'rescale_Ilm = Ilm_gain(eps_scale -1.0_pr ) + 1.0_pr ',rescale_Ilm
       
       ! rescale Ilm
       WRITE(*,'(A)') 'Rescaling u_in(:,n_var_Ilm)'
       u_in(:,n_var_Ilm) = rescale_Ilm * u_in(:,n_var_Ilm)
          

       WRITE(*,'(A)') 'Rescaling sgs_mdl_force(:,n_var_Ilm)'
       sgs_mdl_force(:,n_var_Ilm) = rescale_Ilm * sgs_mdl_force(:,n_var_Ilm)
     END IF

    !
    ! artificial viscosity for Ilm & Imm evolution
    !
    nuI(:) = CI*delta(:)**2*Smod(:)
    PRINT *,'MINMAX nuI', MINVAL( nuI(:) ), MAXVAL( nuI(:) )


    ! find 1/T = 1/(delta^(1/4)*theta) or ...  (store in delta)
    IF ( deltaMij ) THEN
       one_T(:) =  1.0_pr/(LDMtheta*delta(:))
    ELSE
       one_T(:) =  1.0_pr/(LDMtheta*delta(:)**0.25_pr)
    END IF
    PRINT *,'MINMAX 1/T', MINVAL( one_T(:) ), MAXVAL( one_T(:) )

    !************************
    !     
    ! Set RHS forcing for evolution of model scalars Ilm Imm based on current LijMij and MijMij
    !
    IF( mdl_form == 1 ) THEN

       ! RHS( Ilm ) = 1/(delta^(1/4) *theta) *(Ilm Imm)^(1/8) (LijMij - Ilm)
       !
       sgs_mdl_force(:,n_var_Ilm) =  one_T(:) * &
            (MAX(u_in(:,n_var_Ilm)*u_in(:,n_var_Imm),0.0_pr))**(0.125_pr) *( L(:,1)-u_in(:,n_var_Ilm))
       
       ! RHS( Imm ) = 1/(delta^(1/4)*theta) *(Imm Imm)^(1/8)  (MijMij - Imm)
       !
       sgs_mdl_force(:,n_var_Imm) = one_T(:) * &
            (MAX(u_in(:,n_var_Ilm)*u_in(:,n_var_Imm),0.0_pr))**(0.125_pr) *( L(:,2)-u_in(:,n_var_Imm))
       
    ELSE IF ( mdl_form == 2 ) THEN
       
       ! 1/(delta^(1/4) *theta) * (Ilm Imm )^1/8
       one_T(:) = one_T(:) * MAX(0.0_pr,u_in(:,n_var_Ilm)*u_in(:,n_var_Imm))**(0.125_pr)
       
       WRITE(*,'("(atg set RHS forcing) minmaxval delta ",2(e15.7 , 1X))' ) &
            MINVAL( one_T(:) ), MAXVAL( one_T(:) )
       
       sgs_mdl_force(:,n_var_Ilm) = tau_ij(:,1) ! LijMij
       sgs_mdl_force(:,n_var_Imm) = tau_ij(:,2) ! MijMij
       WHERE( u_in(:,n_var_Ilm) <= 0.0_pr ) sgs_mdl_force(:,n_var_Ilm) = MAX(0.0_pr,sgs_mdl_force(:,n_var_Ilm))
       
       IF(SpaceTimeAvg) THEN
          PRINT *,'------------------------- Before Filtering -----------------------------------'
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Ilm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Ilm) ), MAXVAL( sgs_mdl_force(:,n_var_Ilm) )
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Imm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Imm) ), MAXVAL( sgs_mdl_force(:,n_var_Imm) )
          PRINT *,'------------------------------------------------------------------------------'; PRINT *,''
          CALL local_lowpass_filt(sgs_mdl_force(:,n_var_Ilm:n_var_Imm), j_lev, nlocal, 2, 1, 2, &
                                  lowpass_filt_type, tensorial_filt )
          PRINT *,'------------------------- After  Filtering -----------------------------------'
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Ilm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Ilm) ), MAXVAL( sgs_mdl_force(:,n_var_Ilm) )
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Imm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Imm) ), MAXVAL( sgs_mdl_force(:,n_var_Imm) )
          PRINT *,'------------------------------------------------------------------------------'; PRINT *,''
       END IF
    ELSE IF ( mdl_form == 3 ) THEN
       sgs_mdl_force(:,n_var_Ilm) = tau_ij(:,1) ! LijMij
       sgs_mdl_force(:,n_var_Imm) = tau_ij(:,2) ! MijMij
       WHERE( u_in(:,n_var_Ilm) <= 0.0_pr ) sgs_mdl_force(:,n_var_Ilm) = MAX(0.0_pr,sgs_mdl_force(:,n_var_Ilm))
       
       IF(SpaceTimeAvg) THEN
          PRINT *,'------------------------- Before Filtering -----------------------------------'
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Ilm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Ilm) ), MAXVAL( sgs_mdl_force(:,n_var_Ilm) )
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Imm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Imm) ), MAXVAL( sgs_mdl_force(:,n_var_Imm) )
          PRINT *,'------------------------------------------------------------------------------'; PRINT *,''
          CALL local_lowpass_filt(sgs_mdl_force(:,n_var_Ilm:n_var_Imm), j_lev, nlocal, 2, 1, 2, &
                                  lowpass_filt_type, tensorial_filt )
          PRINT *,'------------------------- After  Filtering -----------------------------------'
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Ilm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Ilm) ), MAXVAL( sgs_mdl_force(:,n_var_Ilm) )
          PRINT *,'MINMAX sgs_mdl_force(:,n_var_Imm): ', &
               MINVAL( sgs_mdl_force(:,n_var_Imm) ), MAXVAL( sgs_mdl_force(:,n_var_Imm) )
          PRINT *,'------------------------------------------------------------------------------'; PRINT *,''
       END IF
    END IF
 
  END SUBROUTINE sgs_LDM_model
  !****************************************************************************************
  !*                                   END of LDM                                         *
  !****************************************************************************************

  !****************************************************************************************
  !*                Kintetic Energy Based Models (DSM, LKM, LDKMB, LDKMG)                 *
  !****************************************************************************************

  ! Common subroutines:
  SUBROUTINE Ksgs_rhs (user_rhs, u_integrated, du, d2u)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift, i
    INTEGER, PARAMETER :: meth=1

    !Note: derivatives are passed to take adantage of vector wavelet transform.  
    !They can be done in this subroutine as well.

    ie = n_var_K
    shift=(n_var_K-1)*ng

    IF( mdl_form == 0 ) THEN  ! explicit formulation
       ! sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - tauijsij(:) ) 
       ! Ksgs
       !
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) + nu*SUM(d2u(ie,:,:),2) + sgs_mdl_force(:,ie) 
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       ! sgs_mdl_force(:,n_var_k) =  0.0_pr 
       ! Ksgs
       !
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) + nu*SUM(d2u(ie,:,:),2) - &
            C_eps_sgs/delta(:)*MAX(0.0_pr,u_integrated(:,ie))**(1.5_pr) - kprod_coeff(:)*u_integrated(:,ie)
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       ! sgs_mdl_force(:,n_var_k) =  tauijsij(:)
       ! Ksgs
       !
       user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - &
            u_integrated(:,3)*du(ie,:,3) + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) - &
            C_eps_sgs/delta(:)*MAX(0.0_pr,u_integrated(:,ie))**(1.5_pr) + sgs_mdl_force(:,ie)
    END IF

  END SUBROUTINE Ksgs_rhs

  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  SUBROUTINE Ksgs_Drhs (user_Drhs, u, u_prev, du, d2u, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u, u_prev
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim), INTENT(INOUT) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim), INTENT(INOUT) :: d2u ! 2nd derivatives for u 

    INTEGER :: ie, shift
    !--Form right hand side of Navier--Stokes equations

    ie = n_var_K
    shift=(n_var_K-1)*ng

    IF( mdl_form == 0 ) THEN  ! explicit formulation
       ! sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - tauijsij(:) ) 
       ! Ksgs
       !
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(ie,:,1) - u_prev(:,2)*du(ie,:,2) &
            - u_prev(:,3)*du(ie,:,3) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) - u(:,3)*du(ne+ie,:,3) &
            + nu*SUM(d2u(ie,:,:),2)
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       ! sgs_mdl_force(:,n_var_k) =  0.0_pr 
       ! Ksgs
       !
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(ie,:,1) - u_prev(:,2)*du(ie,:,2) &
            - u_prev(:,3)*du(ie,:,3) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) - u(:,3)*du(ne+ie,:,3) &
            + nu*SUM(d2u(ie,:,:),2) - kprod_coeff(:) * u(:,n_var_k) &
            - 1.5_pr*C_eps_sgs/delta(:)*MAX(0.0_pr,u_prev(:,n_var_k))**(1.0_pr/2.0_pr) * u(:,n_var_k)
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       ! sgs_mdl_force(:,n_var_k) =  tauijsij(:)
       ! Ksgs
       !
       user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(ie,:,1) - u_prev(:,2)*du(ie,:,2) &
            - u_prev(:,3)*du(ie,:,3) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) - u(:,3)*du(ne+ie,:,3) &
            + ( nu + nuK(:) )*SUM(d2u(ie,:,:),2) &
            - 1.5_pr*C_eps_sgs/delta(:)*MAX(0.0_pr,u_prev(:,n_var_k))**(1.0_pr/2.0_pr) * u(:,n_var_k)
    END IF

  END SUBROUTINE Ksgs_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  SUBROUTINE Ksgs_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim), INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift,shiftIlm,shiftImm
    
    ie = n_var_K
    shift=(n_var_K-1)*ng

   IF( mdl_form == 0 ) THEN  ! explicit formulation
       ! sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - tauijsij(:) ) 
       ! Ksgs
       !
      user_Drhs_diag(shift+1:shift+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
           - u_prev_timestep(2*ng+1:3*ng)*du(:,3) + nu*SUM(d2u,2)
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       ! sgs_mdl_force(:,n_var_k) =  0.0_pr 
       ! Ksgs
       !
       user_Drhs_diag(shift+1:shift+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) + nu*SUM(d2u,2) &
            - 1.5_pr*C_eps_sgs/delta(:)*MAX(0.0_pr,u_prev_timestep(shift+1:shift+ng))**(1.0_pr/2.0_pr) - kprod_coeff(:)
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       ! sgs_mdl_force(:,n_var_k) =  tauijsij(:)
       ! Ksgs
       !
       user_Drhs_diag(shift+1:shift+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) &
            - u_prev_timestep(2*ng+1:3*ng)*du(:,3) + ( nu + nuK(:) )*SUM(d2u,2) &
            - 1.5_pr*C_eps_sgs/delta(:)*MAX(0.0_pr,u_prev_timestep(shift+1:shift+ng))**(1.0_pr/2.0_pr)
    END IF

  END SUBROUTINE Ksgs_Drhs_diag


  !****************************************************************************************
  !*    SGS Dynamic Structure k-based model (DSM)  with artificial diffusion for Ksgs     *
  !****************************************************************************************

  SUBROUTINE sgs_DSM_model(u_in,  tau_ij, nu_t,  nlocal, init_flag ) 
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nlocal
    LOGICAL, INTENT (IN) :: init_flag !true if we are initializing the model
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,6), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient
    REAL (pr), DIMENSION (1:nlocal,6) :: s_ij, L 
    REAL (pr), DIMENSION (1:nlocal) :: Smod, trace, eps_sgs
    REAL (pr) :: rescale_tau_ij, eps_scale
    REAL (pr) :: ttke, trace_ave
    INTEGER :: i, ie, k, ii, j, j_df, wlt_type, face_type, idim

    IF( dim /= 3 ) THEN
       PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       PRINT *, 'Exiting...'
       stop
    END IF

    IF(sgsmodel /= sgsmodel_DSM ) THEN !problem
       PRINT *,'sgsmodel should be 5 to call sgs_DSM_model()'
       STOP
    END IF

    PRINT *,'In sgs_DSM_model() '
    PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
    PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
    PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
 
    L(:,4:6) = u_in(:,1:3)  
    IF(mdl_filt_type_grid ==0) THEN
       !Sij are alredy calculated if no additional filtering is done
       S_ij = tau_ij
       Smod(:)=nu_t(:)
    ELSE
       !
       ! grid filter u_in, Save it in L(:,4:6)
       !
       CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)
       
       ! find Sij (based on grid filtered u)
       CALL Sij( L(:,4:6),nlocal, s_ij )
       
       ! find  ||S_gridfilt||
       DO i=1,nlocal
          Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
       END DO
    END IF

    !
    ! artificial diffusion coefficient for k evolution
    !
    nuK(:) = C_nu_art_k*delta(:)**2*Smod(:)
    PRINT *,'MINMAX nuK', MINVAL( nuK(:) ), MAXVAL( nuK(:) )

    ! 
    ! test filter u and save in L(:,1:3)
    ! 
    L(:,1:3) = L(:,4:6) 

    IF ( LijLowPassFilter ) THEN 
       !explicit test lowpass_filtering (does it work as test filter?) 
       CALL local_lowpass_filt( L(:,1:3), j_lev, nlocal, 3, 1, 3, &
                                  lowpass_filt_type, tensorial_filt )
    ELSE
       !explicit test twoeps_wlt_filtering
       CALL wlt_filt_wmask( L(:,1:3), 3, u_g_mdl_testfilt_mask ) 
    END IF
    
    !
    ! kinetic energy (based on unfiltered u_in)
    !
    ttke = 0.5_pr * SUM( (dA(:)/sumdA)*(u_in(:,1)**2+u_in(:,2)**2+u_in(:,3)**2) )
    print *, 'resolved KE =', ttke

    !
    ! initialization for k (uniform in space)
    !
    IF( init_flag ) THEN
       CALL Ksgs_init(L,  u_in(:,n_var_k), ttke, nlocal) 
    END IF

    !
    ! Now find Lij using grid_filtered velocity 
    !
    tau_ij(:,1) = L(:,4) * L(:,4) !u_in(:,1) * u_in(:,1)
    tau_ij(:,2) = L(:,5) * L(:,5) !u_in(:,2) * u_in(:,2)
    tau_ij(:,3) = L(:,6) * L(:,6) !u_in(:,3) * u_in(:,3)
    tau_ij(:,4) = L(:,4) * L(:,5) !u_in(:,1) * u_in(:,2)
    tau_ij(:,5) = L(:,4) * L(:,6) !u_in(:,1) * u_in(:,3)
    tau_ij(:,6) = L(:,5) * L(:,6) !u_in(:,2) * u_in(:,3)

    !
    ! The first version is Lij = (ugrid ugrid)_test - u_test u_test
    !
    IF( .NOT. DynMdlFiltLijLast ) THEN
       IF (LijLowPassFilter) THEN
          !explicit test lowpass_filtering 
          CALL local_lowpass_filt( tau_ij(:,1:6), j_lev, nlocal, 6, 1, 6, &
                                  lowpass_filt_type, tensorial_filt )
       ELSE
          !explicit test twoeps_wlt_filtering
          CALL wlt_filt_wmask(tau_ij(:,1:6),6,u_g_mdl_testfilt_mask) !testfilt Lij
       END IF
    END IF
    
    !
    ! find Lij, Note that u_test is in L(:,1:3)
    ! so the order is important here
    !
    L(:,4) = tau_ij(:,4) - L(:,1) * L(:,2)
    L(:,5) = tau_ij(:,5) - L(:,1) * L(:,3)
    L(:,6) = tau_ij(:,6) - L(:,2) * L(:,3)
    L(:,1) = tau_ij(:,1) - L(:,1) * L(:,1)
    L(:,2) = tau_ij(:,2) - L(:,2) * L(:,2)
    L(:,3) = tau_ij(:,3) - L(:,3) * L(:,3)

    !
    ! The second version is Lij = (ugrid ugrid - u_test u_test )_test
    !
    IF ( DynMdlFiltLijLast ) THEN
       PRINT *, 'STOPPING!'; STOP
       IF (LijLowPassFilter) THEN !testfilter Lij
          CALL local_lowpass_filt( L(:,1:6), j_lev, nlocal, 6, 1, 6, &
                                  lowpass_filt_type, tensorial_filt )
       ELSE
          CALL wlt_filt_wmask(L(:,1:6),6,u_g_mdl_testfilt_mask) !testfilt Lij
       END IF
    END IF
    
    !
    ! Subtract trace for Lij (in tau_ij)
    ! only makes sense in dim=3 case
    !
    trace(:) = L(:,1) + L(:,2) + L(:,3) 
    PRINT *,'Lii(), MINMAXVAL(trace(Lij)) =', MINVAL(trace), MAXVAL(trace)
    PRINT *,'no.times trace<0', COUNT(trace(:) < 0.0_pr)
    trace_ave = SUM(dA*trace(:))/sumdA
    print *, 'trace_ave=', trace_ave


    nu_t(:) = 0.0_pr

    !
    ! modelling sgs stresses (-tau_ij) with DS model
    ! find  kprod_coeff = (2LijSij)/Lmm   or   (2LijSij)/|L|
    !
    !
    ! DS model based upon |L| or trace or TKE_test (old values)
    !
    DO i = 1, nlocal
       IF (trace(i) .le. 0.0_pr) THEN
         tau_ij(i,:) =  0.0_pr
       ELSE
         tau_ij(i,:) = -2.0_pr*u_in(i,n_var_k)*L(i,:)/trace(i)
       ENDIF  
    ENDDO

    !
    ! find SGS dissipation: -tauij Sij and store in smod(:)
    !
    smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
         2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))

    PRINT *,'MINMAX tauij^*sij', MINVAL( smod(:) ), MAXVAL( smod(:)  )
    ! calculate total SGS diss
    total_sgs_diss = SUM( dA* smod ) 

    IF( do_const_diss ) THEN
       CALL const_SGS_dissipation (rescale_tau_ij, eps_scale)
       WRITE(*,'(A)') 'Rescaling Ksgs & tau_ij'
       nu_t(:) = rescale_tau_ij * nu_t(:)
       tau_ij = rescale_tau_ij * tau_ij
       !
       ! find SGS dissipation: -tauij Sij and store in smod(:)
       !
       smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
            2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))
       
       ! calculate total SGS diss
       total_sgs_diss = SUM( dA* smod ) 
       WRITE(*,'(A, e15.5 )') 'Re-Calculate total_sgs_diss:', total_sgs_diss
       WRITE(*,'(A, e15.5 )') '% SGS diss (new)           :', &
            total_sgs_diss/(total_resolved_diss+total_sgs_diss)
       ! rescale Ksgs
       WRITE(*,'(A)') 'Rescaling u_in(:,n_var_K)'
       u_in(:,n_var_k) = rescale_tau_ij**2 * u_in(:,n_var_k)
     END IF

    !     
    ! Set RHS forcing for evolution of model scalar k based on current values
    ! modelling sgs energy dissipation, clipping ON/OFF?
    !
    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *, 'no.times k<0', COUNT(u_in(:,n_var_k) < 0.0_pr), 'C_eps_sgs=', C_eps_sgs
    eps_sgs(:) = C_eps_sgs*(MAX(0.0_pr,u_in(:,n_var_k))**(1.5_pr))/delta(:)

    IF( mdl_form == 0 ) THEN  ! explicit formulation
       sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - smod(:) ) 
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       sgs_mdl_force(:,n_var_k) =  0.0_pr 
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       sgs_mdl_force(:,n_var_k) =  smod(:)
    END IF

    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *,'MINMAX sgs_mdl_force(:,n_var_k)', MINVAL( sgs_mdl_force(:,n_var_k) ), MAXVAL( sgs_mdl_force(:,n_var_k) )


   END SUBROUTINE sgs_DSM_model

  !****************************************************************************************
  !*    SGS Dynamic eddy-viscosity model based on Ksgs scaling  ("static" coeffcients)    *
  !****************************************************************************************

  SUBROUTINE sgs_LKM_model(u_in,  tau_ij, nu_t,  nlocal, init_flag ) 
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nlocal
    LOGICAL, INTENT (IN) :: init_flag !true if we are initializing the model
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,6), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient
    REAL (pr), DIMENSION (1:nlocal,6) :: s_ij, L 
    REAL (pr), DIMENSION (1:nlocal) :: Smod, trace, eps_sgs
    REAL (pr) :: rescale_tau_ij, eps_scale
    REAL (pr) :: ttke, trace_ave
    INTEGER :: i, ie, k, ii, j, j_df, wlt_type, face_type, idim

    IF( dim /= 3 ) THEN
       PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       PRINT *, 'Exiting...'
       stop
    END IF

    IF(sgsmodel /= sgsmodel_LKM ) THEN !problem
       PRINT *,'sgsmodel should be 6 to call sgs_LKM_model()'
       STOP
    END IF

    PRINT *,'In sgs_LKM_model() '
    PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
    PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
    PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
 
    L(:,4:6) = u_in(:,1:3)  
    IF(mdl_filt_type_grid ==0) THEN
       !Sij are alredy calculated if no additional filtering is done
       S_ij = tau_ij
       Smod(:)=nu_t(:)
    ELSE
       !
       ! grid filter u_in, Save it in L(:,4:6)
       !
       CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)
       
       ! find Sij (based on grid filtered u)
       CALL Sij( L(:,4:6),nlocal, s_ij )
       
       ! find  ||S_gridfilt||
       DO i=1,nlocal
          Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
       END DO
    END IF

    !
    ! artificial diffusion coefficient for k evolution
    !
    nuK(:) = C_nu_art_k*delta(:)**2*Smod(:)
    PRINT *,'MINMAX nuK', MINVAL( nuK(:) ), MAXVAL( nuK(:) )

    !
    ! kinetic energy (based on unfiltered u_in)
    !
    ttke = 0.5_pr * SUM( (dA(:)/sumdA)*(u_in(:,1)**2+u_in(:,2)**2+u_in(:,3)**2) )
    print *, 'resolved KE =', ttke

    !
    ! initialization for k (non-uniform in space)
    !
    IF( init_flag ) THEN
       ! 
       ! test filter u and save in L(:,1:3)
       ! 
       L(:,1:3) = L(:,4:6) 
       
       IF ( LijLowPassFilter ) THEN 
          !explicit test lowpass_filtering (does it work as test filter?) 
          CALL local_lowpass_filt( L(:,1:3), j_lev, nlocal, 3, 1, 3, &
               lowpass_filt_type, tensorial_filt )
       ELSE
          !explicit test twoeps_wlt_filtering
          CALL wlt_filt_wmask( L(:,1:3), 3, u_g_mdl_testfilt_mask ) 
       END IF

       CALL Ksgs_init(L,  u_in(:,n_var_k), ttke, nlocal) 
    END IF

    nu_t(:) = 0.075_pr*delta(:)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)))
    DO i = 1, nlocal
      tau_ij(i,:) = 2.0_pr*nu_t(i)*s_ij(i,:)
    ENDDO

    !
    ! find SGS dissipation: -tauij Sij and store in smod(:)
    !
    smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
         2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))

    PRINT *,'MINMAX tauij^*sij', MINVAL( smod(:) ), MAXVAL( smod(:)  )
    ! calculate total SGS diss
    total_sgs_diss = SUM( dA* smod ) 

    IF( do_const_diss ) THEN
       CALL const_SGS_dissipation (rescale_tau_ij, eps_scale)
       WRITE(*,'(A)') 'Rescaling Ksgs & tau_ij'
       nu_t(:) = rescale_tau_ij * nu_t(:)
       tau_ij = rescale_tau_ij * tau_ij
       !
       ! find SGS dissipation: -tauij Sij and store in smod(:)
       !
       smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
            2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))
       
       ! calculate total SGS diss
       total_sgs_diss = SUM( dA* smod ) 
       WRITE(*,'(A, e15.5 )') 'Re-Calculate total_sgs_diss:', total_sgs_diss
       WRITE(*,'(A, e15.5 )') '% SGS diss (new)           :', &
            total_sgs_diss/(total_resolved_diss+total_sgs_diss)
       ! rescale Ksgs
       WRITE(*,'(A)') 'Rescaling u_in(:,n_var_K)'
       u_in(:,n_var_k) = rescale_tau_ij**2 * u_in(:,n_var_k)
     END IF

    !     
    ! Set RHS forcing for evolution of model scalar k based on current values
    ! modelling sgs energy dissipation, clipping ON/OFF?
    !
    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *, 'no.times k<0', COUNT(u_in(:,n_var_k) < 0.0_pr), 'C_eps_sgs=', C_eps_sgs
    eps_sgs(:) = C_eps_sgs*(MAX(0.0_pr,u_in(:,n_var_k))**(1.5_pr))/delta(:)

    IF( mdl_form == 0 ) THEN  ! explicit formulation
       sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - smod(:) ) 
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       sgs_mdl_force(:,n_var_k) =  0.0_pr 
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       sgs_mdl_force(:,n_var_k) =  smod(:)
    END IF

    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *,'MINMAX sgs_mdl_force(:,n_var_k)', MINVAL( sgs_mdl_force(:,n_var_k) ), MAXVAL( sgs_mdl_force(:,n_var_k) )

   END SUBROUTINE sgs_LKM_model

  !****************************************************************************************
  !*    SGS Dynamic eddy-viscosity model based on Ksgs scaling  (dynamic coeffcients)     *
  !*    Dynamic model is Based on Bardina-like scaling arguments (LDKMB)                  *
  !****************************************************************************************

  SUBROUTINE sgs_LDKMB_model(u_in,  tau_ij, nu_t,  nlocal, init_flag ) 
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nlocal
    LOGICAL, INTENT (IN) :: init_flag !true if we are initializing the model
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,6), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient
    REAL (pr), DIMENSION (1:nlocal,6) :: s_ij, L, sigma_ij 
    REAL (pr), DIMENSION (1:nlocal) :: Smod, trace, eps_sgs
    REAL (pr) :: rescale_tau_ij, eps_scale
    REAL (pr) :: ttke, ttKsgs, trace_ave
    INTEGER :: i, ie, k, ii, j, j_df, wlt_type, face_type, idim

    IF( dim /= 3 ) THEN
       PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       PRINT *, 'Exiting...'
       stop
    END IF

    IF(sgsmodel /= sgsmodel_LDKMB ) THEN !problem
       PRINT *,'sgsmodel should be 6 to call sgs_LDKMB_model()'
       STOP
    END IF

    PRINT *,'In sgs_LDKMB_model() '
    PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
    PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
    PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
 
    L(:,4:6) = u_in(:,1:3)  
    IF(mdl_filt_type_grid ==0) THEN
       !Sij are alredy calculated if no additional filtering is done
       S_ij = tau_ij
       Smod(:)=nu_t(:)
    ELSE
       !
       ! grid filter u_in, Save it in L(:,4:6)
       !
       CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)
       
       ! find Sij (based on grid filtered u)
       CALL Sij( L(:,4:6),nlocal, s_ij )
       
       ! find  ||S_gridfilt||
       DO i=1,nlocal
          Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
       END DO
    END IF

    !
    ! artificial diffusion coefficient for k evolution
    !
    nuK(:) = C_nu_art_k*delta(:)**2*Smod(:)
    PRINT *,'MINMAX nuK', MINVAL( nuK(:) ), MAXVAL( nuK(:) )

    ! 
    ! test filter u and save in L(:,1:3)
    ! 
    L(:,1:3) = L(:,4:6) 
    IF ( LijLowPassFilter ) THEN 
       !explicit test lowpass_filtering (does it work as test filter?) 
       CALL local_lowpass_filt( L(:,1:3), j_lev, nlocal, 3, 1, 3, &
            lowpass_filt_type, tensorial_filt )
    ELSE
       !explicit test twoeps_wlt_filtering
       CALL wlt_filt_wmask( L(:,1:3), 3, u_g_mdl_testfilt_mask ) 
    END IF
    
    !
    ! find rate-of-strain (based on test filtered u)
    !
    CALL Sij( L(:,1:3), nlocal, sigma_ij )

    !
    ! kinetic energy (based on unfiltered u_in)
    !
    ttke = 0.5_pr * SUM( (dA(:)/sumdA)*(u_in(:,1)**2+u_in(:,2)**2+u_in(:,3)**2) )
    print *, 'resolved KE =', ttke

    !
    ! initialization for k (non-uniform in space)
    !
    IF( init_flag ) THEN
       CALL Ksgs_init(L,  u_in(:,n_var_k), ttke, nlocal) 
    END IF

    !
    ! Now find Lij using grid_filtered velocity 
    !
    tau_ij(:,1) = L(:,4) * L(:,4) !u_in(:,1) * u_in(:,1)
    tau_ij(:,2) = L(:,5) * L(:,5) !u_in(:,2) * u_in(:,2)
    tau_ij(:,3) = L(:,6) * L(:,6) !u_in(:,3) * u_in(:,3)
    tau_ij(:,4) = L(:,4) * L(:,5) !u_in(:,1) * u_in(:,2)
    tau_ij(:,5) = L(:,4) * L(:,6) !u_in(:,1) * u_in(:,3)
    tau_ij(:,6) = L(:,5) * L(:,6) !u_in(:,2) * u_in(:,3)

    !
    ! The first version is Lij = (ugrid ugrid)_test - u_test u_test
    !
    IF( .NOT. DynMdlFiltLijLast ) THEN
       IF (LijLowPassFilter) THEN
          !explicit test lowpass_filtering 
          CALL local_lowpass_filt( tau_ij(:,1:6), j_lev, nlocal, 6, 1, 6, &
                                  lowpass_filt_type, tensorial_filt )
       ELSE
          !explicit test twoeps_wlt_filtering
          CALL wlt_filt_wmask(tau_ij(:,1:6),6,u_g_mdl_testfilt_mask) !testfilt Lij
       END IF
    END IF
    
    !
    ! find Lij, Note that u_test is in L(:,1:3)
    ! so the order is important here
    !
    L(:,4) = tau_ij(:,4) - L(:,1) * L(:,2)
    L(:,5) = tau_ij(:,5) - L(:,1) * L(:,3)
    L(:,6) = tau_ij(:,6) - L(:,2) * L(:,3)
    L(:,1) = tau_ij(:,1) - L(:,1) * L(:,1)
    L(:,2) = tau_ij(:,2) - L(:,2) * L(:,2)
    L(:,3) = tau_ij(:,3) - L(:,3) * L(:,3)

    !
    ! The second version is Lij = (ugrid ugrid - u_test u_test )_test
    !
    IF ( DynMdlFiltLijLast ) THEN
       PRINT *, 'STOPPING!'; STOP
       IF (LijLowPassFilter) THEN !testfilter Lij
          CALL local_lowpass_filt( L(:,1:6), j_lev, nlocal, 6, 1, 6, &
                                  lowpass_filt_type, tensorial_filt )
       ELSE
          CALL wlt_filt_wmask(L(:,1:6),6,u_g_mdl_testfilt_mask) !testfilt Lij
       END IF
    END IF
    
    trace(:) = L(:,1) + L(:,2) + L(:,3) 
    !
    ! find sigma_ij (based on test filtered S_ij)
    !
    DO i = 1, nlocal
       ! \hat{\Delta} = Mcoeff \Delta
       sigma_ij(i,:) = -Mcoeff*delta(i)*SQRT(0.5_pr*MAX(0.0_pr,trace(i)))*sigma_ij(i,:)
    END DO

    !
    ! Subtract trace for Lij (in tau_ij)
    ! only makes sense in dim=3 case
    IF( Lijtraceless ) THEN
       DO i=1,nlocal
          trace(i) =  trace(i)/3.0_pr
          L(i,1:3) = L(i,1:3) - trace(i)
       END DO
       trace(:) = L(:,1) + L(:,2) + L(:,3) 
       PRINT *,'Lii(), MINMAXVAL(trace(Lij)) =', MINVAL(trace), MAXVAL(trace)
    END IF
    trace_ave = SUM(dA*trace(:))/sumdA
    print *, 'trace_ave=', trace_ave

    !
    ! find  = sigma_ij sigma_ij
    !
    tau_ij(:,1) = sigma_ij(:,1)*sigma_ij(:,1) + sigma_ij(:,2)*sigma_ij(:,2) + &
                  sigma_ij(:,3)*sigma_ij(:,3) + 2.0_pr *( sigma_ij(:,4)*sigma_ij(:,4) + &
                  sigma_ij(:,5)*sigma_ij(:,5) + sigma_ij(:,6)*sigma_ij(:,6))
    PRINT *, 'MINMAXVAL(sigma) =', MINVAL(tau_ij(:,1)), MAXVAL(tau_ij(:,1))
    PRINT *, 'sigma_ave=', SUM(dA*tau_ij(:,1))/sumdA

    !
    ! find Lij^*Sij and store in C_nu(:), then 1/2 C_nu/(sigma_ij sigma_ij)
    !
    tau_ij(:,2) = L(:,1)*sigma_ij(:,1) + L(:,2)*sigma_ij(:,2) + L(:,3)*sigma_ij(:,3) + &
          2.0_pr*(L(:,4)*sigma_ij(:,4) + L(:,5)*sigma_ij(:,5) + L(:,6)*sigma_ij(:,6))

    WHERE( tau_ij(1:nlocal,1) == 0.0_pr )
       nu_t(1:nlocal) = 0.0_pr
    ELSEWHERE
       nu_t(1:nlocal) = 0.5_pr* tau_ij(1:nlocal,2)/ tau_ij(1:nlocal,1)
    END WHERE
    !nu_t is C_nu now
    PRINT *, 'C_nu', MINVAL(  nu_t(:) ), MAXVAL(  nu_t(:) )
    print *, 'C_nu_ave=', SUM(dA* nu_t(:))/sumdA


    nu_t(:) = nu_t(:)*delta(:)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)))
    DO i = 1, nlocal
      tau_ij(i,:) = 2.0_pr*nu_t(i)*s_ij(i,:)
    ENDDO


    !
    ! find SGS dissipation: -tauij Sij and store in smod(:)
    !
    smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
         2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))

    PRINT *,'MINMAX tauij^*sij', MINVAL( smod(:) ), MAXVAL( smod(:)  )
    ! calculate total SGS diss
    total_sgs_diss = SUM( dA* smod ) 

    IF( do_const_diss ) THEN
       CALL const_SGS_dissipation (rescale_tau_ij, eps_scale)
       WRITE(*,'(A)') 'Rescaling Ksgs & tau_ij'
       tau_ij = rescale_tau_ij * tau_ij
       !
       ! find SGS dissipation: -tauij Sij and store in smod(:)
       !
       smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
            2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))
       
       ! calculate total SGS diss
       total_sgs_diss = SUM( dA* smod ) 
       WRITE(*,'(A, e15.5 )') 'Re-Calculate total_sgs_diss:', total_sgs_diss
       WRITE(*,'(A, e15.5 )') '% SGS diss (new)           :', &
            total_sgs_diss/(total_resolved_diss+total_sgs_diss)
       ! rescale Ksgs
       WRITE(*,'(A)') 'Rescaling u_in(:,n_var_K)'
       u_in(:,n_var_k) = rescale_tau_ij**2 * u_in(:,n_var_k)
     END IF

    !     
    ! Set RHS forcing for evolution of model scalar k based on current values
    ! modelling sgs energy dissipation, clipping ON/OFF?
    !
    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *, 'no.times k<0', COUNT(u_in(:,n_var_k) < 0.0_pr), 'C_eps_sgs=', C_eps_sgs
    eps_sgs(:) = C_eps_sgs*(MAX(0.0_pr,u_in(:,n_var_k))**(1.5_pr))/delta(:)

    IF( mdl_form == 0 ) THEN  ! explicit formulation
       sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - smod(:) ) 
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       sgs_mdl_force(:,n_var_k) =  0.0_pr 
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       sgs_mdl_force(:,n_var_k) =  smod(:)
    END IF

    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *,'MINMAX sgs_mdl_force(:,n_var_k)', MINVAL( sgs_mdl_force(:,n_var_k) ), MAXVAL( sgs_mdl_force(:,n_var_k) )

   END SUBROUTINE sgs_LDKMB_model

  !****************************************************************************************
  !*    SGS Dynamic eddy-viscosity model based on Ksgs scaling  (dynamic coeffcients)     *
  !*    Dynamic model is Based on Germano-identity dynamic procedure (LDKMG)              *
  !****************************************************************************************

  SUBROUTINE sgs_LDKMG_model(u_in,  tau_ij, nu_t,  nlocal, init_flag ) 
    IMPLICIT NONE
    INTEGER,    INTENT (IN) :: nlocal
    LOGICAL, INTENT (IN) :: init_flag !true if we are initializing the model
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_in
    REAL (pr), DIMENSION (1:nlocal,6), INTENT (INOUT) :: tau_ij
    REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient
    REAL (pr), DIMENSION (1:nlocal,6) :: s_ij, L, sigma_ij 
    REAL (pr), DIMENSION (1:nlocal) :: Smod, trace, eps_sgs
    REAL (pr) :: rescale_tau_ij, eps_scale
    REAL (pr) :: ttke, ttKsgs, trace_ave
    INTEGER :: i, ie, k, ii, j, j_df, wlt_type, face_type, idim

    IF( dim /= 3 ) THEN
       PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
       PRINT *, 'Exiting...'
       stop
    END IF

    IF(sgsmodel /= sgsmodel_LDKMG ) THEN !problem
       PRINT *,'sgsmodel should be 6 to call sgs_LDKMG_model()'
       STOP
    END IF

    PRINT *,'In sgs_LDKMG_model() '
    PRINT *,'SUM(u_g_mdl_gridfilt_mask) ', SUM(u_g_mdl_gridfilt_mask)
    PRINT *,'SUM(u_g_mdl_testfilt_mask) ', SUM(u_g_mdl_testfilt_mask)
    PRINT *,'SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)',SUM(u_g_mdl_gridfilt_mask-u_g_mdl_testfilt_mask)
 
    L(:,4:6) = u_in(:,1:3)  
    IF(mdl_filt_type_grid ==0) THEN
       !Sij are alredy calculated if no additional filtering is done
       S_ij = tau_ij
       Smod(:)=nu_t(:)
    ELSE
       !
       ! grid filter u_in, Save it in L(:,4:6)
       !
       CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)
       
       ! find Sij (based on grid filtered u)
       CALL Sij( L(:,4:6),nlocal, s_ij )
       
       ! find  ||S_gridfilt||
       DO i=1,nlocal
          Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
       END DO
    END IF

    !
    ! artificial diffusion coefficient for k evolution
    !
    nuK(:) = C_nu_art_k*delta(:)**2*Smod(:)
    PRINT *,'MINMAX nuK', MINVAL( nuK(:) ), MAXVAL( nuK(:) )

    ! 
    ! test filter u and save in L(:,1:3)
    ! 
    L(:,1:3) = L(:,4:6) 
    IF ( LijLowPassFilter ) THEN 
       !explicit test lowpass_filtering (does it work as test filter?) 
       CALL local_lowpass_filt( L(:,1:3), j_lev, nlocal, 3, 1, 3, &
            lowpass_filt_type, tensorial_filt )
    ELSE
       !explicit test twoeps_wlt_filtering
       CALL wlt_filt_wmask( L(:,1:3), 3, u_g_mdl_testfilt_mask ) 
    END IF
    
    !
    ! find rate-of-strain (based on test filtered u)
    !
    CALL Sij( L(:,1:3), nlocal, sigma_ij )

    !
    ! kinetic energy (based on unfiltered u_in)
    !
    ttke = 0.5_pr * SUM( (dA(:)/sumdA)*(u_in(:,1)**2+u_in(:,2)**2+u_in(:,3)**2) )
    print *, 'resolved KE =', ttke

    !
    ! initialization for k (non-uniform in space)
    !
    IF( init_flag ) THEN
       CALL Ksgs_init(L,  u_in(:,n_var_k), ttke, nlocal) 
    END IF

    !
    ! Now find Lij using grid_filtered velocity 
    !
    tau_ij(:,1) = L(:,4) * L(:,4) !u_in(:,1) * u_in(:,1)
    tau_ij(:,2) = L(:,5) * L(:,5) !u_in(:,2) * u_in(:,2)
    tau_ij(:,3) = L(:,6) * L(:,6) !u_in(:,3) * u_in(:,3)
    tau_ij(:,4) = L(:,4) * L(:,5) !u_in(:,1) * u_in(:,2)
    tau_ij(:,5) = L(:,4) * L(:,6) !u_in(:,1) * u_in(:,3)
    tau_ij(:,6) = L(:,5) * L(:,6) !u_in(:,2) * u_in(:,3)

    !
    ! The first version is Lij = (ugrid ugrid)_test - u_test u_test
    !
    IF( .NOT. DynMdlFiltLijLast ) THEN
       IF (LijLowPassFilter) THEN
          !explicit test lowpass_filtering 
          CALL local_lowpass_filt( tau_ij(:,1:6), j_lev, nlocal, 6, 1, 6, &
                                  lowpass_filt_type, tensorial_filt )
       ELSE
          !explicit test twoeps_wlt_filtering
          CALL wlt_filt_wmask(tau_ij(:,1:6),6,u_g_mdl_testfilt_mask) !testfilt Lij
       END IF
    END IF
    
    !
    ! find Lij, Note that u_test is in L(:,1:3)
    ! so the order is important here
    !
    L(:,4) = tau_ij(:,4) - L(:,1) * L(:,2)
    L(:,5) = tau_ij(:,5) - L(:,1) * L(:,3)
    L(:,6) = tau_ij(:,6) - L(:,2) * L(:,3)
    L(:,1) = tau_ij(:,1) - L(:,1) * L(:,1)
    L(:,2) = tau_ij(:,2) - L(:,2) * L(:,2)
    L(:,3) = tau_ij(:,3) - L(:,3) * L(:,3)

    !
    ! The second version is Lij = (ugrid ugrid - u_test u_test )_test
    !
    IF ( DynMdlFiltLijLast ) THEN
       PRINT *, 'STOPPING!'; STOP
       IF (LijLowPassFilter) THEN !testfilter Lij
          CALL local_lowpass_filt( L(:,1:6), j_lev, nlocal, 6, 1, 6, &
                                  lowpass_filt_type, tensorial_filt )
       ELSE
          CALL wlt_filt_wmask(L(:,1:6),6,u_g_mdl_testfilt_mask) !testfilt Lij
       END IF
    END IF
    
    trace(:) = L(:,1) + L(:,2) + L(:,3) 
    !
    ! find sigma_ij (based on test filtered S_ij)
    !
    DO i = 1, nlocal
       ! \hat{\Delta} = Mcoeff \Delta
       sigma_ij(i,:) = -Mcoeff*delta(i)*SQRT(0.5_pr*MAX(0.0_pr,trace(i)))*sigma_ij(i,:)
    END DO

    !
    ! Subtract trace for Lij (in tau_ij)
    ! only makes sense in dim=3 case
    IF( Lijtraceless ) THEN
       DO i=1,nlocal
          trace(i) =  trace(i)/3.0_pr
          L(i,1:3) = L(i,1:3) - trace(i)
       END DO
       trace(:) = L(:,1) + L(:,2) + L(:,3) 
       PRINT *,'Lii(), MINMAXVAL(trace(Lij)) =', MINVAL(trace), MAXVAL(trace)
    END IF
    trace_ave = SUM(dA*trace(:))/sumdA
    print *, 'trace_ave=', trace_ave

    !
    ! find  = sigma_ij sigma_ij
    !
    tau_ij(:,1) = sigma_ij(:,1)*sigma_ij(:,1) + sigma_ij(:,2)*sigma_ij(:,2) + &
                  sigma_ij(:,3)*sigma_ij(:,3) + 2.0_pr *( sigma_ij(:,4)*sigma_ij(:,4) + &
                  sigma_ij(:,5)*sigma_ij(:,5) + sigma_ij(:,6)*sigma_ij(:,6))
    PRINT *, 'MINMAXVAL(sigma) =', MINVAL(tau_ij(:,1)), MAXVAL(tau_ij(:,1))
    PRINT *, 'sigma_ave=', SUM(dA*tau_ij(:,1))/sumdA

    !
    ! find Lij^*Sij and store in C_nu(:), then 1/2 C_nu/(sigma_ij sigma_ij)
    !
    tau_ij(:,2) = L(:,1)*sigma_ij(:,1) + L(:,2)*sigma_ij(:,2) + L(:,3)*sigma_ij(:,3) + &
          2.0_pr*(L(:,4)*sigma_ij(:,4) + L(:,5)*sigma_ij(:,5) + L(:,6)*sigma_ij(:,6))

    WHERE( tau_ij(1:nlocal,1) == 0.0_pr )
       nu_t(1:nlocal) = 0.0_pr
    ELSEWHERE
       nu_t(1:nlocal) = 0.5_pr* tau_ij(1:nlocal,2)/ tau_ij(1:nlocal,1)
    END WHERE
    !nu_t is C_nu now
    PRINT *, 'C_nu', MINVAL(  nu_t(:) ), MAXVAL(  nu_t(:) )
    print *, 'C_nu_ave=', SUM(dA* nu_t(:))/sumdA


    nu_t(:) = nu_t(:)*delta(:)*SQRT(MAX(0.0_pr,u_in(:,n_var_k)))
    DO i = 1, nlocal
      tau_ij(i,:) = 2.0_pr*nu_t(i)*s_ij(i,:)
    ENDDO


    !
    ! find SGS dissipation: -tauij Sij and store in smod(:)
    !
    smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
         2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))

    PRINT *,'MINMAX tauij^*sij', MINVAL( smod(:) ), MAXVAL( smod(:)  )
    ! calculate total SGS diss
    total_sgs_diss = SUM( dA* smod ) 

    IF( do_const_diss ) THEN
       CALL const_SGS_dissipation (rescale_tau_ij, eps_scale)
       WRITE(*,'(A)') 'Rescaling Ksgs & tau_ij'
       tau_ij = rescale_tau_ij * tau_ij
       !
       ! find SGS dissipation: -tauij Sij and store in smod(:)
       !
       smod(:) =  tau_ij(:,1)*s_ij(:,1) + tau_ij(:,2)*s_ij(:,2) + tau_ij(:,3)*s_ij(:,3) + &
            2.0_pr *( tau_ij(:,4)*s_ij(:,4) + tau_ij(:,5)*s_ij(:,5) + tau_ij(:,6)*s_ij(:,6))
       
       ! calculate total SGS diss
       total_sgs_diss = SUM( dA* smod ) 
       WRITE(*,'(A, e15.5 )') 'Re-Calculate total_sgs_diss:', total_sgs_diss
       WRITE(*,'(A, e15.5 )') '% SGS diss (new)           :', &
            total_sgs_diss/(total_resolved_diss+total_sgs_diss)
       ! rescale Ksgs
       WRITE(*,'(A)') 'Rescaling u_in(:,n_var_K)'
       u_in(:,n_var_k) = rescale_tau_ij**2 * u_in(:,n_var_k)
     END IF

    !     
    ! Set RHS forcing for evolution of model scalar k based on current values
    ! modelling sgs energy dissipation, clipping ON/OFF?
    !
    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *, 'no.times k<0', COUNT(u_in(:,n_var_k) < 0.0_pr), 'C_eps_sgs=', C_eps_sgs
    eps_sgs(:) = C_eps_sgs*(MAX(0.0_pr,u_in(:,n_var_k))**(1.5_pr))/delta(:)

    IF( mdl_form == 0 ) THEN  ! explicit formulation
       sgs_mdl_force(:,n_var_k) = - ( eps_sgs(:) - smod(:) ) 
    ELSE IF( mdl_form == 1 ) THEN  ! implicit formulation
       sgs_mdl_force(:,n_var_k) =  0.0_pr 
    ELSE IF ( mdl_form == 2 ) THEN  ! hybrid formulation (implicitly only eps_sgs) + artificial diffusion
       sgs_mdl_force(:,n_var_k) =  smod(:)
    END IF

    PRINT *,'MINMAX k', MINVAL( u_in(:,n_var_k) ), MAXVAL( u_in(:,n_var_k) )
    PRINT *,'MINMAX sgs_mdl_force(:,n_var_k)', MINVAL( sgs_mdl_force(:,n_var_k) ), MAXVAL( sgs_mdl_force(:,n_var_k) )

  END SUBROUTINE sgs_LDKMG_model

  !****************************************************************************************
  !*                END of Kintetic Energy Based Models (DSM, LKM, LDKMB, LDKMG)          *
  !****************************************************************************************


END MODULE SGS_incompressible





