!$
!!$!****************************************************************************
!!$!* Module for adding Brinkman Penalization terms onto the full NS equations *
!!$!*  -Only valid for single species 10/7/2011                                *
!!$!*  -R is scaled to 1.0
!!$!****************************************************************************
!!$
!!$
!!$MODULE Brinkman
!!$  USE precision
!!$  USE wlt_vars
!!$  USE wavelet_filters_mod
!!$  USE elliptic_mod
!!$  USE elliptic_vars
!!$  USE wlt_trns_mod
!!$  USE wlt_trns_vars
!!$  USE wlt_trns_util_mod 
!!$  USE io_3d_vars
!!$  USE util_mod
!!$  USE util_vars
!!$  USE share_consts
!!$  USE pde
!!$  USE sizes
!!$  USE share_kry
!!$  USE vector_util_mod
!!$  USE field
!!$  USE input_file_reader
!!$  USE additional_nodes
!!$  USE penalization
!!$
!!$  REAL (pr) :: eta !penalization parameter
!!$
!!$
!!$CONTAINS
!!$
!!$
!!$  SUBROUTINE Brinkman_rhs (user_rhs, u_integrated,gamma)
!!$    IMPLICIT NONE
!!$    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_rhs
!!$    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
!!$    REAL (pr), INTENT(IN) :: gamma
!!$
!!$    INTEGER :: ie, shift,i
!!$    INTEGER :: nrho, neng
!!$    INTEGER, DIMENSION (dim) :: nvel
!!$    REAL (pr), DIMENSION (ng,dim)     :: dp
!!$!
!!$! User defined variables
!!$!
!!$!    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
!!$
!!$    REAL (pr), DIMENSION (ng,ne) :: uh
!!$    REAL (pr), DIMENSION (ng) ::  rho, e,press, TT
!!$    
!!$    REAL (pr), DIMENSION (ng,dim) ::vel
!!$    
!!$    nrho = 1
!!$    DO i = 1,dim
!!$       nvel(i) = i+nrho
!!$    END DO
!!$    neng = nvel(dim) + 1
!!$    
!!$    uh(1:ng,1:ne)=u_integrated(1:ng,1:ne)
!!$    rho(1:ng) = uh(1:ng,nrho)
!!$    DO i = 1,dim
!!$       vel(1:ng,i) = uh(1:ng,nvel(i))/rho(1:ng)
!!$    END DO
!!$    e(1:ng)   = uh(1:ng,neng)
!!$    
!!$    press(1:ng)   = (gamma-1.0_pr)*(e-0.5_pr*rho*SUM(vel(:,1:dim)**2,DIM=2))
!!$    
!!$    TT(1:ng)  = press/(rho*1.0_pr)  !Ideal gas, where R scaled to 1
!!$    
!!$
!!$  END SUBROUTINE Brinkman_rhs
!!$
!!$
!!$
!!$! find Jacobian of Right Hand Side of the problem
!!$  SUBROUTINE  Brinkman_Drhs (user_Drhs, u, u_prev,gamma, meth)
!!$    USE penalization
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
!!$    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
!!$    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs
!!$    REAL (pr), INTENT(IN) :: gamma
!!$
!!$    INTEGER :: ie, shift,i
!!$    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
!!$    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
!!$    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
!!$    !Find batter way to do this!! du_dummy with no storage..
!!$!
!!$! User defined variables
!!$!
!!$!    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
!!$
!!$    INTEGER :: nrho, neng
!!$    INTEGER, DIMENSION (dim) :: nvel
!!$    
!!$    REAL (pr), DIMENSION (ng,ne) :: uh, uh_b
!!$    REAL (pr), DIMENSION (ng) ::  rho_b, e_b, press_b,TT_b
!!$    REAL (pr), DIMENSION (ng) ::  rho, e, press, TT
!!$    REAL (pr), DIMENSION (ng,dim) ::vel, vel_b, vel_tmp
!!$    REAL (pr), DIMENSION (ng) ::  Fx
!!$    REAL (pr), DIMENSION (ng,2) :: dFx, dDum
!!$    REAL (pr), DIMENSION (ng,2) :: dUx_b, dUy_b  
!!$    
!!$
!!$    nrho = 1
!!$    DO i = 1,dim
!!$       nvel(i) = i+nrho
!!$    END DO
!!$    neng = nvel(dim) + 1
!!$    
!!$  
!!$  IF ( TYPE_DB .NE. DB_TYPE_LINES ) THEN
!!$     ! find 1st and 2nd deriviative of u and
!!$     CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 11, ne , 1, ne )
!!$     !du(1:ne,:,:) = dub(1:ne,:,:) 
!!$     ! find only first deriviative  u_prev_timestep
!!$     CALL c_diff_fast(u_prev, du(ne+1:2*ne,:,:), du_dummy(1:ne,:,:), j_lev, ng, meth, 10, ne , 1, ne )
!!$     
!!$  ELSE !db_lines
!!$     ! Load u and u_prev_timestep in to db
!!$     ! update the db from u
!!$     ! u(:, mn_var:mx_var) -> db%u(db_offset:mx_var-mn_var+1)
!!$     ! db_offset = 1 
!!$     CALL update_db_from_u(  u       , ng ,ne  , 1, ne, 1  ) !Load u
!!$     CALL update_db_from_u(  u_prev , ng ,ne  , 1, ne, ne+1  ) !Load u_prev offset in db by ne+1
!!$     
!!$     ! find 1st and 2nd deriviative of u and
!!$     ! find only first deriviativ e  u_prev_timestep
!!$     CALL c_diff_fast_db(du, d2u, j_lev, ng, meth, 11, 2*ne,&
!!$          1,   &  ! MIN(mn_varD,mn_varD2)
!!$          2*ne,&  ! MAX(mx_varD,mx_varD2)
!!$          1,   &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
!!$          2*ne,&  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
!!$          1 ,  &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
!!$          dim   )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.
!!$     
!!$     
!!$  END IF
!!$  !CALL c_diff_fast_db(du_b, du_b, j_lev, ng, meth, 10, ne, 1, ne) !find 1st derivative u_b
!!$  
!!$    uh(1:ng,1:ne)=u(1:ng,1:ne)
!!$    uh_b(1:ng,1:ne)=u_prev(1:ng,1:ne)
!!$
!!$
!!$    rho_b(1:ng) = uh_b(1:ng,nrho)
!!$    DO i = 1,dim
!!$       vel_b(1:ng,i) = uh_b(1:ng,nvel(i))/rho_b(1:ng)
!!$    END DO
!!$    
!!$    e_b(1:ng)   = uh_b(1:ng,neng)
!!$    press_b(1:ng)   = (gamma-1.0_pr)*(e_b-0.5_pr*rho_b*SUM(vel_b(:,1:dim)**2,DIM=2))
!!$    TT_b(1:ng)  = press_b/(rho_b*1.0_pr)
!!$    
!!$    !-----------
!!$    rho(1:ng) = uh(1:ng,nrho)
!!$    DO i = 1,dim
!!$       vel(1:ng,i) = (uh( 1:ng,nvel(i) ) - rho(:)*vel_b(:,i) ) / rho_b(1:ng)
!!$    END DO  
!!$    e(1:ng)   = uh(1:ng,neng)
!!$
!!$    DO i = 1,dim!(Ux_b*Ux+Uy_b*Uy)
!!$       vel_tmp(:,i) = vel_b(:,i)*vel(:,i)
!!$    END DO
!!$
!!$    press(1:ng)   = (gamma-1.0_pr)*(e-0.5_pr*rho*SUM(vel(:,1:dim)**2,DIM=2))-rho_b(1:ng)*SUM(vel_tmp(:,1:dim),DIM=2)
!!$    TT(1:ng)  = 1/(1.0_pr)*(press/rho_b-press_b*rho/rho_b**2)   
!!$    
!!$    
!!$
!!$
!!$   END SUBROUTINE Brinkman_Drhs
!!$
!!$  !
!!$  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
!!$  !
!!$  SUBROUTINE  Brinkman_Drhs_diag (user_Drhs_diag, gamma,meth)
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: meth
!!$    REAL (pr), DIMENSION (n), INTENT(INOUT) :: user_Drhs_diag
!!$    REAL (pr), INTENT(IN) ::gamma
!!$    INTEGER :: ie, shift,i
!!$    REAL (pr), DIMENSION (ng,dim) :: du, du2
!!$    REAL (pr), DIMENSION (ne,ng,dim) :: dux,duy,duz, d2u
!!$    REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
!!$!
!!$! User defined variables
!!$!
!!$    INTEGER :: nrho, neng
!!$    INTEGER, DIMENSION (dim) :: nvel
!!$    REAL (pr), DIMENSION (ng,ne) :: u_prev
!!$
!!$    nrho = 1
!!$    DO i = 1,dim
!!$       nvel(i) = i+1
!!$    END DO
!!$    neng = nvel(dim) + 1
!!$   
!!$    DO ie = 1, ne
!!$       shift=(ie-1)*ng
!!$       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
!!$    END DO
!!$    
!!$    !--Form right hand side of Navier--Stokes equations
!!$    
!!$    
!!$    DO i = 1,dim
!!$       user_Drhs_diag((nvel(i)-1)*ng+1:nvel(i)*ng) = user_Drhs_diag((nvel(i)-1)*ng+1:nvel(i)*ng) -penal/eta/u_prev(1:ng,1)
!!$    END DO
!!$    user_Drhs_diag((neng-1)*ng+1:neng*ng) = user_Drhs_diag((neng-1)*ng+1:neng*ng)- gamma*(gamma-1.0_pr)*penal/eta/u_prev(1:ng,1)
!!$    
!!$  END SUBROUTINE Brinkman_Drhs_diag
!!$
!!$END MODULE Brinkman
!!$
!!$


MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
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
  USE field
  USE input_file_reader
  USE parallel
  USE wlt_FWH
  USE hyperbolic_solver
  !
  ! case specific variables
  !

  REAL (pr) :: MAreport,  maxsos, mydt_orig
  REAL (pr) :: peakchange, maxMa
  REAL (pr) :: Tconst, Pint, gammR, Y_Xhalf
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma, YR
  REAL (pr) :: e0top, e0bot, e0right,e0left, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot ,velleft  !used anymore?
  REAL (pr) ::  e0,rho0
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot, Lxyz
  REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0, gammBC
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: bndvals
  REAL (pr), DIMENSION (5) :: buffRed, buffRef, buffcvd, buffcvf, buffbfd, buffbff
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) :: Re, Rebnd, Pra, Sc, Fr, Ma, At
  REAL (pr) :: FWHdt
  INTEGER :: Nspec, Nspecm, methpd
  INTEGER :: nden, BCver,ICver,nmsk,ncvtU
  LOGICAL :: IC_gauss
  LOGICAL :: brinkman, vp  !penalization type flags
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  INTEGER :: nspc_lil, nspc_big
  LOGICAL :: GRAV, adaptAt
  LOGICAL :: evolBC, buffBC, cnvtBC
  LOGICAL :: polybuffRe, polybuff, pertchar, usedP0, polyconv, dozeroFlux, pBrink
  INTEGER :: globFlux, dervFlux, PLpinf 
  REAL (pr) :: buffBeta, buffU0, buffSig, buffDomFrac, buffOff, buffFac, pBcoef, pBsig
  LOGICAL :: saveUcvt  !4extra - this whole line
  LOGICAL :: FWHstats,aero_stats
  INTEGER :: surf_pts
  INTEGER :: nmvt, ncvt(3), nmvl, nnms !4extra - this whole line
  INTEGER, ALLOCATABLE :: ngdy(:) !4extra - this whole line
  REAL (pr) :: Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: boundY, modczn, splitFBpress, stepsplit, savepardom
  REAL (pr) :: waitrat, maskscl, tempscl, specscl
  INTEGER :: LODIit, locnvar
  LOGICAL :: dobuffRe, buffRe, adaptbuffRe, buffRewait, LODIset, LODIslipeasy, adaptden, adaptvel, adapteng, adaptspc, adaptprs 
  LOGICAL :: adaptvelonly, adaptspconly, adapttmp, doassym,vpcfl

  LOGICAL :: obstacle, chi_smooth
  REAL (pr) :: eta,eta_conv, porosity
  REAL (pr) :: heatflux, vp_conduct,vp_temp !volume penalization parameters
  REAL (pr) :: vpn,vpd  !coefficients for volume penalization BC's
  REAL (pr) :: k_conduct !coefficient for parabolic eqn

  REAL (pr) :: buff_thick  !thickness of buffer region
  LOGICAL :: bias_diff
  INTEGER :: delta_pts
CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

 
    locnvar = dim + 1
 
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: 1D diffusion'
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 1       
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)


    
    n_var_additional = 0

    IF (obstacle) THEN
       n_var_additional = n_var_additional + 1
       nmsk = n_var_time_levels + n_var_additional
    END IF
    IF ( saveUcvt) THEN 
       n_var_additional = n_var_additional + 1
       ncvtU = n_var_time_levels + n_var_additional
    END IF


    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0


!***********Variable orders, ensure 1:dim+1+Nspec are density, velocity(dim), energy, species(Nspecm)**************


    nden = 1




!******************************************************************************************************************
    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings
    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the call to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    WRITE (u_variable_names(nden), u_variable_names_fmt) 'Rho  '

    IF (obstacle) WRITE (u_variable_names(nmsk), u_variable_names_fmt) 'Mask  '
    IF ( saveUcvt) WRITE (u_variable_names(ncvtU), u_variable_names_fmt) 'ConvectZone  '



    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !
    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
     n_var_adapt(nden,:)                  = .TRUE.
    IF( obstacle ) n_var_adapt(nmsk,:)                  = .TRUE.

  
    !--integrated variables at first time level
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(nden,:) = .TRUE.  
    IF(obstacle) n_var_interpolate(nmsk,:) = .TRUE.

    IF( obstacle    ) n_var_interpolate(nmsk,:)    = .TRUE.
    IF( saveUcvt    ) n_var_interpolate(ncvtU,:)    = .TRUE.

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(nden) = .TRUE. ! save all for restarting code
!    IF(hypermodel .NE. 0) n_var_save(nprs+1) = .TRUE.

    IF( obstacle    ) n_var_save(nmsk)    = .TRUE.
    IF( saveUcvt    ) n_var_save(ncvtU)    = .TRUE.

    n_var_req_restart = n_var_save !does not require hyperbolic module viscosity for restart
    

    !
    !--Time level counters for NS integration
    !   Used for integration meth2
    ! n0 is current time step
    ! n1 is t_n-1 time step
    ! n2 is t_n-2 time step
    !
    n0 = 1
    n1 = n0+dim
    n2 = n1+dim

    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array if we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr
 
    IF (doassym) THEN
       !**************** Predefine maximum assymetry allowed ***********************************
       !CALL set_max_assymetry   ! from wlt_vars module
    
       nd_assym_high        = 0 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high                                     %
       nd_assym_bnd_high    = 1 !n_diff+1 !MAX(1,n_diff)!1 !1 !  Nd_assym_bnd_high                                 %
       nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high                                    %
       nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 !  Nd2_assym_bnd_high                                %
       nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low                                      %
       nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low                                  %
       nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low                                     %
       nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low                                 %
       !**********************************************************************************
    
       nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
       nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/) 
       nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
       nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/) 

       DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
          n_assym_prdct(:,i)     = 0 !  N_assym_prdct for regualr wavelet transform       %
          n_assym_prdct_bnd(:,i) = 1 !  N_assym_prdct_bnd for regualr wavelet transform   %
          n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
          n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
       END DO
    END IF    
    
    IF(hypermodel .NE. 0) THEN
       IF(ALLOCATED(n_var_hyper)) DEALLOCATE(n_var_hyper)
       ALLOCATE(n_var_hyper(1:n_var))
       n_var_hyper = .FALSE.
       !n_var_hyper(nden) = .TRUE.
       n_var_hyper = .TRUE.


       IF(ALLOCATED(n_var_hyper_active)) DEALLOCATE(n_var_hyper_active)
       ALLOCATE(n_var_hyper_active(1:n_integrated))
       n_var_hyper_active = .FALSE.
      ! n_var_hyper_active(nden) = .TRUE.
       n_var_hyper_active = .TRUE.

    END IF

    IF (par_rank.EQ.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 
       PRINT *, 'n_time_levels = ',n_time_levels
       PRINT *, 'n_var_time_levels = ',n_var_time_levels 
       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF
  END SUBROUTINE  user_setup_pde


  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u          - array to fill in the exact solution
  ! nlocal       - number of active wavelets   
  ! ne_local        - total number of equations
  ! t          - time of current time step 
  ! l_n_var_exact_soln_index - index into the elements of u for which we need to 
  !                            find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, l,ie

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

    REAL(pr), DIMENSION(nlocal,1) :: forcing

  IF (IC_restart_mode > 0 ) THEN !in the case of restart
     !do nothing
  ELSE IF (IC_restart_mode .EQ. 0) THEN
     !Set Density

     u(:,nden) = 0.0_pr

     DO ie = 1, ne_local
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN 

                IF( face(1) == -1  ) THEN             !Dirichlet BC's on the left      
                   u(iloc(1:nloc),nden) = 1.0_pr 
                END IF

             END IF

          END IF
       END DO
    END DO

 

     
 END IF

  
  IF(ALLOCATED(bndvals)) DEALLOCATE(bndvals)
  ALLOCATE(bndvals(ne_local,dim*2))  !integrated variables,number of boundaries
  
  !quiescent boundary for Freund
  bndvals(:,:)                  = 0.0_pr 
  bndvals(nden,:)               =  0.0_pr
 
END SUBROUTINE user_initial_conditions


  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal      - number of active points
  ! ne_local       - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! xO
  ! y0
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, i, ii, shift, denshift,eshift
    INTEGER, DIMENSION (dim) :: velshift 
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !shift markers for BC implementation

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 

                IF( face(1) == -1  ) THEN             !Dirichlet BC's on the left      
                   Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                ELSE IF( face(1) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF (BCver ==1) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(BCver==2) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                      Lu(shift+iloc(1:nloc)) = du(ie,shift+iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(BCver==3) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) +du(ie,shift+iloc(1:nloc),1) !Robin conditions
                   END IF
                END IF

             END IF

          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift, denshift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases


    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 



                IF( face(1) == -1 ) THEN                        ! Ymin face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                !Dirichlet conditions
                ELSE IF( face(1) == 1  ) THEN                    ! Ymax face (entire face) 
                   IF(BCver == 1) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr              !Dirichlet conditions
                   ELSE IF(BCver == 2) THEN
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr              !Dirichlet conditions
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(shift+iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(BCver == 3) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr + du_diag(shift+iloc(1:nloc),1)          !Robin conditions
                   END IF
                END IF



             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift, denshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  
    REAL (pr) :: p_bc


    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 

                IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   rhs(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                ELSE IF( face(1) == 1 ) THEN                ! Ymax face (entire face) 
                   IF(BCver == 1) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                   ELSE IF(BCver == 2) THEN
                      !rhs(shift+iloc(1:nloc)) = 0.0_pr  !Dirichlet conditions
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Neuman conditions
                   ELSE IF(BCver == 3) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !Robin conditions
                   END IF
                END IF
           
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC_rhs





  SUBROUTINE user_convectzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE

    !SUBROUTINE only for single species flow
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, d2u  !derivatives of native variables
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer



    CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth, 10, myne_loc, 1, myne_loc) 

!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
       CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)

       DO j = 1,dim
          DO ie=1,myne_loc
             shift = (ie-1)*mynloc   

                myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - ( bigU(:,2*j) )*buffU0*du(ie,:,j) 
          END DO
       END DO


  END SUBROUTINE user_convectzone_BC_rhs 

  SUBROUTINE user_convectzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, d2u
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU



    CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth, 10, myne_loc, 1, myne_loc) 


!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
       CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)
       DO j = 1,dim
          DO ie=1,myne_loc
             shift = (ie-1)*mynloc   
                Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - (bigU(:,2*j) )*buffU0*du(ie,:,j)   
          END DO
       END DO
  END SUBROUTINE user_convectzone_BC_Drhs 



  SUBROUTINE user_convectzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    INTEGER :: ie, i,j, shift
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    CALL c_diff_diag(du_diag_local, d2u_diag_local, j_lev, mynloc, mymeth, mymeth, 10)
!!$    CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)


    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   

             Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - ( bigU(:,2*j) )*buffU0*du_diag_local(:,j) 

       END DO
    END DO
  END SUBROUTINE user_convectzone_BC_Drhs_diag 

  SUBROUTINE user_bufferfunc_eric (bigU, mynloc, buffd,locpoly)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc,2*dim), INTENT(INOUT) :: bigU
    REAL (pr), DIMENSION (5), INTENT(IN) :: buffd
    LOGICAL, INTENT(IN) :: locpoly

    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU2
    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr) :: slope, offset

    bigU(:,:)=0.0_pr
    bigU2(:,:)=0.0_pr

!Establish buffer functions for each direction - boundary order for bigU: xmin, xmax, ymin, ymax, zmin, zmax

    !slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(buff_thick) !same algorithm as for volume penalization
    slope  =  ( ATANH(  (10.0_pr**-3.0_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    ) / -buff_thick
    offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance

    DO j = 1,dim
       bigU(:,2*j-1) = MAX(0.5_pr - 10.0_pr**-3.0_pr - 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(1,j) + offset) )) , 0.0_pr )
       bigU(:,2*j) = MAX(0.5_pr - 10.0_pr**-3.0_pr + 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(2,j) - offset) )) , 0.0_pr )
    END DO


  END SUBROUTINE user_bufferfunc_eric 

  SUBROUTINE user_bufferfunc (bigU, mynloc, buffd,locpoly)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc,2*dim), INTENT(INOUT) :: bigU
    REAL (pr), DIMENSION (5), INTENT(IN) :: buffd
    LOGICAL, INTENT(IN) :: locpoly

    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU2
    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr) :: topbnd, botbnd, buffsize, maxu, minu

    bigU(:,:)=0.0_pr
    bigU2(:,:)=0.0_pr

!Establish buffer functions for each direction - boundary order for bigU: xmin, xmax, ymin, ymax, zmin, zmax
    DO j = 1,dim
       buffsize=buffd(2)
       botbnd=xyzlimits(1,j)+buffd(1)
       topbnd=xyzlimits(2,j)-buffd(1)
       IF (buffsize>0.0_pr) THEN
          IF (locpoly) THEN
             bigU(:,2*j-1)=((botbnd-MIN(botbnd,MAX(botbnd-buffd(2),x(:,j))))/buffsize)**buffBeta
             bigU(:,2*j  )=((MAX(topbnd,MIN(topbnd+buffd(2),x(:,j)))-topbnd)/buffsize)**buffBeta
          ELSE
             bigU(:,2*j-1)=(TANH(((botbnd - MIN(botbnd,MAX(botbnd-buffd(2),x(:,j))))/buffsize - buffOff)*buffFac) + 1.0_pr)/2.0_pr
             bigU(:,2*j  )=(TANH(((MAX(topbnd,MIN(topbnd+buffd(2),x(:,j)))-topbnd)/buffsize - buffOff)*buffFac) + 1.0_pr)/2.0_pr
          END IF
          maxu=MAXVAL(bigU(:,2*j-1))
          minu=MINVAL(bigU(:,2*j-1))
          CALL parallel_global_sum (REALMAXVAL=maxu)
          CALL parallel_global_sum (REALMINVAL=minu)
          bigU(:,2*j-1)=(bigU(:,2*j-1)-minu)/(maxu-minu)
          maxu=MAXVAL(bigU(:,2*j))
          minu=MINVAL(bigU(:,2*j))
          CALL parallel_global_sum (REALMAXVAL=maxu)
          CALL parallel_global_sum (REALMINVAL=minu)
          bigU(:,2*j)=(bigU(:,2*j)-minu)/(maxu-minu)
       ELSEIF (botbnd>xyzlimits(1,j)) THEN
          bigU(:,2*j-1:2*j)=1.0_pr
          bigU(:,2*j-1)=(SIGN(bigU(:,j  ),botbnd-x(:,j)) + 1.0_pr)/2.0_pr
          bigU(:,2*j  )=(SIGN(bigU(:,j+1),x(:,j)-topbnd) + 1.0_pr)/2.0_pr 
       END IF
       buffsize=buffd(4)
       botbnd=xyzlimits(1,j)+(buffd(1)-buffd(2)-buffd(3))
       topbnd=xyzlimits(2,j)-(buffd(1)-buffd(2)-buffd(3))
       IF (buffsize>0.0_pr) THEN
          IF (locpoly) THEN
             bigU2(:,2*j-1)=((buffd(4)-(botbnd-MIN(botbnd,MAX(botbnd-buffd(4),x(:,1*j)))))/buffsize)**buffBeta - 1.0_pr
             bigU2(:,2*j  )=((buffd(4)-(MAX(topbnd,MIN(topbnd+buffd(4),x(:,1*j)))-topbnd))/buffsize)**buffBeta - 1.0_pr
          ELSE
             bigU2(:,2*j-1)=(TANH(-((botbnd-MIN(botbnd,MAX(botbnd-buffd(4),x(:,1*j))))/buffsize - buffOff)*buffFac) - 1.0_pr)/2.0_pr
             bigU2(:,2*j  )=(TANH(-((MAX(topbnd,MIN(topbnd+buffd(4),x(:,1*j)))-topbnd)/buffsize - buffOff)*buffFac) - 1.0_pr)/2.0_pr
          END IF
          maxu=MAXVAL(bigU2(:,2*j-1))
          minu=MINVAL(bigU2(:,2*j-1))
          CALL parallel_global_sum (REALMAXVAL=maxu)
          CALL parallel_global_sum (REALMINVAL=minu)
          bigU2(:,2*j-1)=(bigU2(:,2*j-1)-minu)/(maxu-minu)-1.0_pr
          maxu=MAXVAL(bigU2(:,2*j))
          minu=MINVAL(bigU2(:,2*j))
           CALL parallel_global_sum (REALMAXVAL=maxu)
          CALL parallel_global_sum (REALMINVAL=minu)
          bigU2(:,2*j)=(bigU2(:,2*j)-minu)/(maxu-minu)-1.0_pr
       ELSEIF (botbnd>xyzlimits(1,j)) THEN
          bigU2(:,2*j-1:2*j)=1.0_pr
          bigU2(:,2*j-1)=-(SIGN(bigU2(:,j  ),botbnd-x(:,1*j)) + 1.0_pr)/2.0_pr
          bigU2(:,2*j  )=-(SIGN(bigU2(:,j+1),x(:,1*j)-topbnd) + 1.0_pr)/2.0_pr 
       END IF
       bigU(:,2*j-1:2*j) = bigU(:,2*j-1:2*j) + bigU2(:,2*j-1:2*j)


    END DO



  END SUBROUTINE user_bufferfunc 

  SUBROUTINE user_bndfunc (bndonly, mynloc, myjl)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc, myjl
    REAL (pr), DIMENSION (mynloc), INTENT(INOUT) :: bndonly
    INTEGER :: i
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    bndonly(:) = 0.0_pr
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                bndonly(iloc(1:nloc)) = 1.0_pr
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_bndfunc 

  SUBROUTINE volume_penalization_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    USE penalization
    IMPLICIT NONE

    !SUBROUTINE only for single species flow
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j,k, shift
    INTEGER :: meth_central,meth_backward,meth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: duF, d2uF,  duC, d2uC, duB, d2uB, du, d2u !derivatives of native variables
    REAL (pr), DIMENSION (myne_loc*dim,mynloc,dim) :: du_2, d2u_2  !derivatives used for laplacian calculation
    REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer
    REAL (pr), DIMENSION (mynloc,dim) :: obs_norm !obstacle interior normals
    REAL (pr), DIMENSION (mynloc,myne_loc*dim) :: grad_core !vp*gradient(ie)
    REAL (pr), DIMENSION (mynloc) :: vp_core, vp_boundary !support functions

    REAL (pr) :: delta_jmx, min_h, slope, offset
    REAL (pr) , DIMENSION(mynloc):: bias
    REAL (pr) , DIMENSION(2,mynloc,dim):: bias_mask
    REAL (pr) , DIMENSION(mynloc):: dist

    meth_central  = mymeth + BIASING_NONE
    meth_backward = mymeth + BIASING_BACKWARD
    meth_forward  = mymeth + BIASING_FORWARD

    CALL distance(mynloc,dist,obs_norm,bias,bias_mask)


    !Set up core/boundary support equations 

    min_h = MINVAL(h(j_mx,1:dim))
    IF (mymeth == 0)delta_jmx = 1.0_pr*min_h
    IF (mymeth == 1)delta_jmx = 2.0_pr*min_h

    slope = (ATANH( (0.5_pr-10.0_pr**-5.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-5.0_pr)/0.5_pr))/(delta_pts*min_h)
    offset = 8.0_pr*min_h - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-5.0_pr)/0.5_pr )

    !IF(par_rank .EQ. 0)PRINT *, 'VP support slope/offset', slope, offset 
    vp_boundary = MIN(0.5_pr + 10.0_pr**-5.0_pr - 0.5_pr*TANH(slope*(dist - offset)) , 1.0_pr )*penal
    vp_core = MAX(0.5_pr - 10.0_pr**-5.0_pr + 0.5_pr*TANH(slope*(dist - offset- 1.0_pr*min_h)) , 0.0_pr )*penal

 

    !Take derivatives -  ERIC: possibly take these outside in user_rhs function
    CALL c_diff_fast(ulc, duC, d2uC, myjl, mynloc, meth_central, 11, myne_loc, 1, myne_loc) 
    CALL c_diff_fast(ulc, duB, d2uB, myjl, mynloc, meth_backward, 10, myne_loc, 1, myne_loc) 
    CALL c_diff_fast(ulc, duF, d2uF, myjl, mynloc, meth_forward, 10, myne_loc, 1, myne_loc) 
 

    !for organization, create upwind differencing
    DO i = 1,dim
       DO j = 1,myne_loc
!!$          du(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
!!$          d2u(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)

          du(j,:,i) = duC(j,:,i)
          d2u(j,:,i) = d2uC(j,:,i)
       END DO
    END DO



    !remove constitutive eqn from inside the obstacle
   ! DO i = 1,dim  
       !myrhs_loc((i-1)*ng+1:i*ng) = myrhs_loc((i-1)*ng+1:i*ng)*(1.0_pr-penal)
   ! END DO


   !density
       myrhs_loc((nden-1)*mynloc+1:nden*mynloc) = myrhs_loc((nden-1)*mynloc+1:nden*mynloc) &
           -penal*(&
           vpn*1.0_pr/eta_conv*(SUM(obs_norm(:,:)*du(nden,:,:),DIM=2) )+ &
           vpd*1.0_pr/eta*(u(:,nden)-0.0_pr)&
           )
       

 
    
!*********v d^2u/dx^2**********************
!!$    myrhs_loc((nden-1)*mynloc+1:nden*mynloc) = myrhs_loc((nden-1)*mynloc+1:nden*mynloc)+penal*vp_core*4.0_pr*min_h*SUM(d2uC(nden,:,:),DIM=2)  !add on core diffusive term 
!!$    DO j = 1,dim
!!$       myrhs_loc((nvel(j)-1)*mynloc+1:nvel(j)*mynloc) = myrhs_loc((nvel(j)-1)*mynloc+1:nvel(j)*mynloc)+penal*3.0_pr*min_h*SUM(d2uC(nvel(j),:,:),DIM=2)  !add on diffusive 
!!$    END DO
   

  END SUBROUTINE volume_penalization_rhs 

  SUBROUTINE volume_penalization_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    USE penalization
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j,k, shift
    INTEGER :: meth_central,meth_backward,meth_forward
    INTEGER :: prev_shift_v, prev_shift_tau  !shift between _p and _prev values
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: duF, d2uF,  duC, d2uC, duB, d2uB, du, d2u !derivatives of native variables
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: duF_prev, d2uF_prev,  duB_prev, d2uB_prev, du_prev, d2u_prev !derivatives of native variables_previous

    REAL (pr), DIMENSION (2*dim,mynloc,dim) :: du_2,d2u_2
    REAL (pr), DIMENSION (mynloc,dim) :: obs_norm
    REAL (pr), DIMENSION (mynloc,2*dim) :: grad_core
    REAL (pr), DIMENSION (mynloc) :: vp_core, vp_boundary !support functions

    REAL (pr) :: delta_jmx,min_h,slope,offset
    REAL (pr) , DIMENSION(mynloc):: bias
    REAL (pr) , DIMENSION(2,mynloc,dim):: bias_mask
    REAL (pr) , DIMENSION(mynloc):: dist

    meth_central  = mymeth + BIASING_NONE
    meth_backward = mymeth + BIASING_BACKWARD
    meth_forward  = mymeth + BIASING_FORWARD

    CALL distance(mynloc,dist,obs_norm,bias,bias_mask)


    !Set up core/boundary support equations  
    min_h = MINVAL(h(j_mx,1:dim))
    IF (mymeth == 0)delta_jmx = 1.0_pr*min_h
    IF (mymeth == 1)delta_jmx = 2.0_pr*min_h

    slope = (ATANH( (0.5_pr-10.0_pr**-5.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-5.0_pr)/0.5_pr))/(delta_pts*min_h)
    offset = 8.0_pr*min_h - 1.0_pr/slope*ATANH( (-0.5_pr+10.0_pr**-5.0_pr)/0.5_pr )


    vp_boundary = MIN(0.5_pr + 10.0_pr**-5.0_pr - 0.5_pr*TANH(slope*(dist - offset)) , 1.0_pr )*penal
    vp_core = MAX(0.5_pr - 10.0_pr**-5.0_pr + 0.5_pr*TANH(slope*(dist - offset- 1.0_pr*min_h)) , 0.0_pr )*penal



    
    CALL c_diff_fast(ulc, duC, d2uC, myjl, mynloc, meth_central, 11, myne_loc, 1, myne_loc) 
    CALL c_diff_fast(ulc, duB, d2uB, myjl, mynloc, meth_backward, 10, myne_loc, 1, myne_loc) 
    CALL c_diff_fast(ulc, duF, d2uF, myjl, mynloc, meth_forward, 10, myne_loc, 1, myne_loc) 
  
    DO i = 1,dim
       DO j = 1,myne_loc
!!$          du(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*duF(j,:,i)
!!$          d2u(j,:,i) = (1.0_pr+SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uB(j,:,i) + (1.0_pr-SIGN(1.0_pr,obs_norm(:,i)))/2.0_pr*d2uF(j,:,i)

          du(j,:,i) = duC(j,:,i)
          d2u(j,:,i) = d2uC(j,:,i)
       END DO
    
    END DO


    !DO i = 1,dim  !remove constitutive eqn from inside the obstacle
       !Dmyrhs_loc((i-1)*ng+1:i*ng) = Dmyrhs_loc((i-1)*ng+1:i*ng)*(1.0_pr-penal)
    !END DO

   !density
       Dmyrhs_loc((nden-1)*mynloc+1:nden*mynloc) = Dmyrhs_loc((nden-1)*mynloc+1:nden*mynloc) &
           -penal*(&
           vpn*1.0_pr/eta_conv*(SUM(obs_norm(:,:)*du(nden,:,:),DIM=2))+ &
           vpd*1.0_pr/eta*(u(:,nden))&
           )


    !add core diffusion
!*********v d^2u/dx^2**********************
!!$    Dmyrhs_loc((nden-1)*mynloc+1:nden*mynloc) = Dmyrhs_loc((nden-1)*mynloc+1:nden*mynloc)+penal*vp_core*4.0_pr*min_h*SUM(d2uC(nden,:,:),DIM=2)    
!!$    DO j = 1,dim
!!$          Dmyrhs_loc((nvel(j)-1)*mynloc+1:nvel(j)*mynloc) = Dmyrhs_loc((nvel(j)-1)*mynloc+1:nvel(j)*mynloc)+penal*3.0_pr*min_h*SUM(d2uC(nvel(j),:,:),DIM=2)      
!!$    END DO

  END SUBROUTINE volume_penalization_Drhs 



  SUBROUTINE volume_penalization_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    INTEGER :: ie, i,j, shift
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

    PRINT *, 'Volume Penalization not set up for Crank-Nicolson'
    STOP
  END SUBROUTINE volume_penalization_Drhs_diag 

  SUBROUTINE distance(myn_loc,dist,norm,border_zone,bias_mask)
    USE penalization
    USE parallel
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myn_loc
    REAL (pr) , DIMENSION(myn_loc), INTENT(INOUT):: dist
    REAL (pr) , DIMENSION(myn_loc,dim), INTENT(INOUT):: norm
    REAL (pr) , DIMENSION(2,myn_loc,dim), INTENT(INOUT):: bias_mask

    REAL (pr) , PARAMETER :: zone_width=1.0_pr, bias_trans=1.0_pr

    
    REAL (pr) :: bias_delta,minh
    REAL (pr) , DIMENSION(myn_loc), INTENT(INOUT):: border_zone
    REAL (pr) , DIMENSION(myn_loc,dim):: dist_vector
    INTEGER :: i
    !PRINT *, par_rank,myn_loc,'nter distance'

    !distance function and norm for a circle with radius r = 0.5 centered about (0,0,0)
    dist = x(:,1)

    norm(:,:) = 0.0_pr
    norm(:,1) = 1.0_pr
!!$    DO i = 1,dim  
!!$       norm(:,i) =  -x(:,i)/((x(:,1)**2.0_pr+x(:,2)**2.0_pr)**0.5_pr+1.0e-14_pr) !inward pointing normal - last term added to avoid NaN in the center
!!$    END DO

    !establish biasing mask
    minh = MINVAL(h(j_mx,1:dim))

    bias_delta = (zone_width+1.0_pr)*minh
    
    border_zone =  MIN(MAX((dist+bias_delta),0.0_pr)/(bias_trans*minh),1.0_pr)*(1.0_pr-penal)  !the exterior zone within bias_delta of the obstacle-gradual transition
    DO i = 1,dim
       bias_mask(1,:,i) =  MIN(MAX(dist/(norm(:,i) + 1.0e-14_pr) + bias_delta,0.0_pr)/(bias_trans*minh),1.0_pr)* &
            (1.0_pr+SIGN(1.0_pr,norm(:,i)))/2.0_pr*(1.0_pr-penal) !backward
       bias_mask(2,:,i) =  MIN((MIN(dist/(norm(:,i) + 1.0e-14_pr) - bias_delta,0.0_pr)*-1.0_pr)/(bias_trans*minh),1.0_pr)* & 
            (1.0_pr-SIGN(1.0_pr,norm(:,i)))/2.0_pr*(1.0_pr-penal) !forward
    END DO
    
 
    
   
!!$    DO i = 1,dim
!!$       bias_mask(1,:,i) = border_zone*REAL(CEILING(MAX(norm(:,i),0.0_pr)),pr)   !behind the obstacle
!!$       bias_mask(2,:,i) = border_zone*REAL(CEILING(-1.0_pr*MIN(norm(:,i),0.0_pr)),pr) !in front of the obstacle 
!!$    END DO
    

!!$    OPEN(UNIT=1330, FILE = TRIM(res_path)//'biasmask.stat', STATUs='REPLACE', form="FORMATTED")
!!$    WRITE(1330,'(I)') myn_loc
!!$    WRITE(1330,'(2(E20.12))') x(:,1),x(:,2)
!!$    WRITE(1330,'(E20.12)') dist
!!$    WRITE(1330,'(E20.12)') border_zone
!!$    WRITE(1330,'(4(E20.12))') bias_mask(1,:,1),bias_mask(2,:,1),bias_mask(1,:,2),bias_mask(2,:,2)
!!$    CLOSE(1330)

    !PRINT *, 'border_zone', MAXVAL(border_zone), MINVAL(border_zone)
    !PRINT *, par_rank, 'exit distance'
  END SUBROUTINE distance


  FUNCTION user_chi (nlocal, t_local)
    USE parallel
    USE threedobject
    IMPLICIT NONE
    INTEGER,          INTENT (IN) :: nlocal
    REAL (pr),        INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    REAL(pr), DIMENSION(nlocal,1) :: forcing
    REAL(pr) :: smooth_coeff

    user_chi = 0.0_pr
    IF(read_geometry) THEN
       CALL CADtest(nlocal,.FALSE.,user_chi)
    ELSE
       WHERE (x(:,1) .GE. 0.0_pr )
          user_chi(:) = 1.0_pr
       END WHERE
    END IF
    
    IF(chi_smooth .AND. t<9.0_pr .AND. IC_restart_mode .NE.3) THEN
    !IF(chi_smooth) THEN
      ! forcing(:,1)           = 0.0_pr
       smooth_coeff = -0.05_pr * (tanh(t-7.0_pr)-1.0_pr)/2.0_pr
       CALL diffsmooth (user_chi,nlocal,1,0,01,0,0.9_pr,smooth_coeff,4.0_pr,-2,j_lev,1,.FALSE.)
    END IF

!!$square obstacle
!!$   user_chi = 0.5_pr*(tanh((x(:,1)-0.4_pr))-tanh((x(:,1)-0.6_pr))) &
!!$              * 0.5_pr*(tanh((x(:,2)-0.4_pr))-tanh((x(:,2)-0.6_pr))) 


  END FUNCTION user_chi

  SUBROUTINE user_bufferzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

!!$    CALL user_bufferfunc(bigU, mynloc, buffbfd, polybuff)
    CALL user_bufferfunc_eric(bigU, mynloc, buffbfd, polybuff)

!!$    stri=1
!!$    stpi=myne_loc
!!$    IF (pBrink) THEN

!!$    END IF

    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   
          myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*((bigU(:,2*j))*ulc(:,ie)-bigU(:,2*j)*bndvals(ie,2*j))
       END DO
    END DO



  END SUBROUTINE user_bufferzone_BC_rhs 

  SUBROUTINE user_bufferzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

!!$    CALL user_bufferfunc(bigU, mynloc, buffbfd, polybuff)
    CALL user_bufferfunc_eric(bigU, mynloc, buffbfd, polybuff)

!!$    stri=1
!!$    stpi=myne_loc
!!$    IF (pBrink) THEN

!!$    END IF
    DO j = 1,dim
       DO ie = 1,myne_loc
          shift = (ie-1)*mynloc   
          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - buffSig*(bigU(:,2*j))*ulc(:,ie)
       END DO
    END DO

  END SUBROUTINE user_bufferzone_BC_Drhs 

  SUBROUTINE user_bufferzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    INTEGER :: ie, i, j, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU

!!$    CALL user_bufferfunc(bigU, mynloc, buffbfd, polybuff)
    CALL user_bufferfunc_eric(bigU, mynloc, buffbfd, polybuff)

!!$    stri=1
!!$    stpi=myne_loc


    DO j = 1,dim
       DO ie=1,myne_loc
          shift = (ie-1)*mynloc   
          Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - buffSig*(bigU(:,2*j))
       END DO
    END DO
  END SUBROUTINE user_bufferzone_BC_Drhs_diag 

  SUBROUTINE internal_rhs (int_rhs,u_integrated)
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs


    INTEGER :: i, j, l, ie, shift, zeroFlux, tempintd, jshift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    !REAL (pr), DIMENSION (ne,ng,dim) :: duC, d2uC,duF, d2uF,duB, d2uB,duL, d2uL    !forward and backwards differencing ERIC: apply to derivatives in interior domain

    INTEGER :: meth_central,meth_backward,meth_forward



    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD



    CALL c_diff_fast(u_integrated, du(:,:,:), d2u(:,:,:), j_lev, ng, meth_central, 11, ne, 1,ne) ! du_i/dx_j & dT/dx_j & dY_l/dx_j

    int_rhs = 0.0_pr

    DO i = 1,dim
       int_rhs((nden-1)*ng+1:nden*ng) = int_rhs((nden-1)*ng+1:nden*ng) + k_conduct*d2u(nden,:,i)
    END DO


  END SUBROUTINE internal_rhs

  SUBROUTINE internal_Drhs (int_Drhs, u_p, u_prev, meth)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs

    INTEGER :: i, j, l, ie, shift, zeroFlux, vshift, jshift, tempintd
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    !REAL (pr), DIMENSION (ne,ng,dim) :: duC, d2uC,duF, d2uF,duB, d2uB,duL, d2uL    !forward and backwards differencing

    INTEGER :: meth_central,meth_backward,meth_forward


    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD


    CALL c_diff_fast(u_p(:,:), du(:,:,:), d2u(:,:,:), j_lev, ng, meth_central, 11, ne, 1, ne) ! du'_i/dx_j & dT'/dx_j

    int_Drhs = 0.0_pr

    DO i = 1,dim
       int_Drhs((nden-1)*ng+1:nden*ng) = int_Drhs((nden-1)*ng+1:nden*ng) + k_conduct*d2u(nden,:,i)
    END DO

   
  END SUBROUTINE internal_Drhs

  SUBROUTINE internal_Drhs_diag (int_diag,u_prev,meth)
    USE penalization
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

    INTEGER :: i, j, l, ll, ie, shift, zeroFlux
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (MAX(Nspec,dim),ng,dim) :: du, d2u


    PRINT *, 'CN method not supported'
    STOP
        
  END SUBROUTINE internal_Drhs_diag

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER, PARAMETER :: meth=1
    
    CALL internal_rhs(user_rhs,u_integrated)

    IF (cnvtBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth) !add artificial convection to bufferzone/obstacle
    IF (buffBC) CALL user_bufferzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (obstacle .AND. vp) CALL volume_penalization_rhs (user_rhs, u_integrated, ne, ng, j_lev, 0)
    IF(hypermodel .NE. 0) CALL hyperbolic(u_integrated,ng,user_rhs)
  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
!!$    USE Brinkman
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL internal_Drhs(user_Drhs,u_p,u_prev,meth)

    IF (cnvtBC) CALL user_convectzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth) !add artificial convection to bufferzone/obstacle
    IF (buffBC) CALL user_bufferzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    IF (obstacle .AND. vp) CALL volume_penalization_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, 0)
    IF (hypermodel .NE. 0 ) CALL hyperbolic(u_p,ng,user_Drhs)

  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
!!$    USE Brinkman
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    INTEGER :: ie, shift



    CALL internal_Drhs_diag(user_Drhs_diag,u_prev,meth)

    IF (cnvtBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (buffBC) CALL user_bufferzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (obstacle .AND. vp) CALL volume_penalization_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, 0)
    IF(hypermodel .NE. 0 ) CALL hyperbolic_diag(user_Drhs_diag, ng)

  END FUNCTION user_Drhs_diag



  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 
    !no projection for compressible flow
  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    Laplace=0.0_pr
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    Laplace_diag=0.0_pr
  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    Laplace_rhs = 0.0_pr 
  END FUNCTION Laplace_rhs

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    USE penalization
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag

    INTEGER :: i,n

    REAL(pr) :: num_nodes_added

    REAL(pr),DIMENSION(nwlt,2+dim) :: u_FWH

    !surface integration variables
    INTEGER, DIMENSION(1) :: int_var
    INTEGER, DIMENSION(dim,surf_pts) :: nearest_ixyz
    INTEGER, DIMENSION(surf_pts) :: cproc,i_x_interpolate
    

    REAL(pr), DIMENSION(dim,surf_pts) :: x_interpolate, x_interp_local
    REAL(pr), DIMENSION(1,surf_pts) :: u_interpolate,u_interp_local  !interpolated values
    REAL(pr) :: integral,twrite_loc,dtwrite_loc
    REAL(pr), DIMENSION(n_var,nwlt,dim) :: du,temp
    REAL(pr), DIMENSION(dim,nwlt) :: h_arr
    REAL(pr) :: hhx, hhy, area_reconstruction,pi,circ_recon
    REAL(pr), DIMENSION(2) :: F_surf, F_chi
    INTEGER :: wcount = 0
    CHARACTER (LEN=4) :: string,string2,wcount_string
    CHARACTER (LEN=60) :: sformat
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU


    
  END SUBROUTINE user_stats

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
    !
    ! There is no obstacle in flow
    !

  END SUBROUTINE user_cal_force

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    IMPLICIT NONE
    INTEGER :: i, j, ind
    CHARACTER(LEN=8):: numstrng, procnum
    INTEGER :: myiter
    LOGICAL :: checkit 
    REAL (pr) :: halfdomsize

 
    call input_integer ('BCver',BCver,'stop','  BCver: version for BC')
    call input_integer ('ICver',ICver,'stop','  ICver: version for IC')
    call input_logical ('IC_gauss',IC_gauss,'stop', 'IC_gauss: T/F - Include gaussian in density')


 
    Nspec=MAX(Nspec,1)
  
    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(pureX(1:Nspec), pureY(1:Nspec), pureR(1:Nspec), pureg(1:Nspec), puregamma(1:Nspec), YR(1:Nspec))
    
    call input_real_vector ('buffRed',buffRed(1:5),5,'stop', 'buffRed: buffRe distances')
    call input_real_vector ('buffRef',buffRef(1:5),5,'stop', 'buffRef: buffRe distance fractions')
    call input_real_vector ('buffcvd',buffcvd(1:5),5,'stop', 'buffcvd: convect zone distances')
    call input_real_vector ('buffcvf',buffcvf(1:5),5,'stop', 'buffcvf: convect zone distance fractions')
    call input_real_vector ('buffbfd',buffbfd(1:5),5,'stop', 'buffbfd: buffer zone distances')
    call input_real_vector ('buffbff',buffbff(1:5),5,'stop', 'buffbff: buffer zone distance fractions')

    call input_real ('buff_thick',buff_thick,'stop',' buff_thick: thickness of freund buffer region')


    call input_real ('maskscl',maskscl,'stop', 'maskscl: scale for mask, set < 0 for default')

    call input_logical ('evolBC',evolBC,'stop', 'evolBC: T to use evol BCs, F to use algebraic BCs')
    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')
    call input_logical ('polybuff',polybuff,'stop', 'polybuff: T to use polynomials for buff zone BCs,  F to use tanh')
    call input_logical ('polybuffRe',polybuffRe,'stop', 'polybuffRe: T to use polynomials for buffRe,  F to use tanh')
    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')
    call input_logical ('polyconv',polyconv,'stop', 'polyconv: T to use polynomials for conv zone BCs,  F to use tanh')
    call input_logical ('pertchar',pertchar,'stop', 'pertchar: T to do characteristics on perturbed p and rho')
  
    call input_logical ('adaptden',adaptden,'stop', 'adapt on density')
    call input_logical ('adaptvel',adaptvel,'stop', 'adapt on momentum')
 


    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
 
    call input_logical ('saveUcvt',saveUcvt,'stop', 'saveUcvt: save U and damping support for Freund NRBCs to debug')
   
    FWHstats = .FALSE.
    aero_stats = .FALSE.
    call input_logical ('FWHstats',FWHstats,'stop', 'FWHstats: save FWH stats for use in aeroacoustic analogy')
    call input_logical ('aero_stats',aero_stats,'stop', 'calculate and save aerodynamic stats for Cp,Cd,Cl')
    surf_pts = 20
    call input_integer ('surf_pts',surf_pts,'stop', 'Number of surface points to use for calculating aerodynamic forces')

    call input_real ('FWHdt',FWHdt,'stop',' FWHdt: timestep for FWH variables')

    obstacle = .FALSE. ! default value
    call input_logical ('obstacle',obstacle,'default',' for brinlman penalization method')
    !Type of obstacle
    call input_logical ('brinkman',brinkman,'stop','Brinkman penalization to be used')
    call input_logical ('vp',vp,'stop','volume penalization to be used')

    !brinkman parameters
    call input_real ('eta',eta,'stop',' penalization parameter') !also for volume penalization
    call input_real ('eta_conv',eta_conv,'stop',' penalization parameter for adiabatic conditions') !also for volume penalization

    call input_real ('porosity',porosity,'stop',' porosity for brinkman')
    call input_logical ('chi_smooth',chi_smooth,'stop','chi_smooth: smoothing of the Brinkman mask')
    
    !volume penalization parameters
    call input_real ('vp_conduct',vp_conduct,'stop','conduction strength for Robin BCs on obstacle - volume penalization')
    call input_real ('vp_temp',vp_temp,'stop','target temperature for Robin/Diriclet conditions - volume penalization')
    call input_real ('heatflux',heatflux,'stop','heat flux for obstacle Neuman conditions - volume penalization')

    call input_real ('vpn',vpn,'stop','vpn: neumann condition coefficient - 0 to deactivate')
    call input_real ('vpd',vpd,'stop','vpd: dirichlet condition coefficient - o to deactivate')
    call input_real ('k_conduct',k_conduct,'stop','k_conduct: coefficient for parabolic equation')

    call input_integer ('delta_pts',delta_pts,'stop', 'Number of points to transition from convection to diffusion')



    call input_logical ('vpcfl',vpcfl,'stop', 'vpcfl: T to use volume penalization cfl, F to use acoustic cfl')



    call input_logical ('bias_diff',bias_diff,'stop', 'use biased differencing around penalized obstacle')

 


    halfdomsize = (xyzlimits(2,1)-xyzlimits(1,1))/2.0_pr
    IF (buffRed(1)<0.0_pr) THEN
       buffRed(1)=halfdomsize*buffRef(1)
    ELSE
       buffRef(1)=buffRed(1)/halfdomsize
    END IF
    IF (ANY(buffRed(2:4)<0.0_pr)) THEN
       buffRef(2)=MAX(0.0_pr,MIN(1.0_pr,buffRef(2)))
       buffRef(3)=MAX(0.0_pr,MIN(1.0_pr-buffRef(2),buffRef(3)))
       buffRef(4)=MAX(0.0_pr,MIN(1.0_pr-SUM(buffRef(2:3)),buffRef(4)))
       buffRef(5)=MAX(0.0_pr,    1.0_pr-SUM(buffRef(2:4)))
       buffRed(2:5)=buffRef(2:5)*buffRed(1)
    ELSE
       buffRed(2)=MIN(buffRed(2),buffRed(1))
       buffRed(3)=MIN(buffRed(3),buffRed(1)-buffRed(2))
       buffRed(4)=MIN(buffRed(4),buffRed(1)-SUM(buffRed(2:3)))
       buffRed(5)=MAX(0.0_pr  ,buffRed(1)-SUM(buffRed(2:4)))
       buffRef(2:5)=buffRed(2:5)/buffRed(1)
    END IF
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffRed=', buffRed
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffRef=', buffRef

    IF (buffcvd(1)<0.0_pr) THEN
       buffcvd(1)=halfdomsize*buffcvf(1)
    ELSE
       buffcvf(1)=buffcvd(1)/halfdomsize
    END IF
    IF (ANY(buffcvd(2:4)<0.0_pr)) THEN
       buffcvf(2)=MAX(0.0_pr,MIN(1.0_pr,buffcvf(2)))
       buffcvf(3)=MAX(0.0_pr,MIN(1.0_pr-buffcvf(2),buffcvf(3)))
       buffcvf(4)=MAX(0.0_pr,MIN(1.0_pr-SUM(buffcvf(2:3)),buffcvf(4)))
       buffcvf(5)=MAX(0.0_pr,    1.0_pr-SUM(buffcvf(2:4)))
       buffcvd(2:5)=buffcvf(2:5)*buffcvd(1)
    ELSE
       buffcvd(2)=MIN(buffcvd(2),buffcvd(1))
       buffcvd(3)=MIN(buffcvd(3),buffcvd(1)-buffcvd(2))
       buffcvd(4)=MIN(buffcvd(4),buffcvd(1)-SUM(buffcvd(2:3)))
       buffcvd(5)=MAX(0.0_pr  ,buffcvd(1)-SUM(buffcvd(2:4)))
       buffcvf(2:5)=buffcvd(2:5)/buffcvd(1)
    END IF
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffcvd=', buffcvd
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffcvf=', buffcvf

    IF (buffbfd(1)<0.0_pr) THEN
       buffbfd(1)=halfdomsize*buffbff(1)
    ELSE
       buffbff(1)=buffbfd(1)/halfdomsize
    END IF
    IF (ANY(buffbfd(2:4)<0.0_pr)) THEN
       buffbff(2)=MAX(0.0_pr,MIN(1.0_pr,buffbff(2)))
       buffbff(3)=MAX(0.0_pr,MIN(1.0_pr-buffbff(2),buffbff(3)))
       buffbff(4)=MAX(0.0_pr,MIN(1.0_pr-SUM(buffbff(2:3)),buffbff(4)))
       buffbff(5)=MAX(0.0_pr,    1.0_pr-SUM(buffbff(2:4)))
       buffbfd(2:5)=buffbff(2:5)*buffbfd(1)
    ELSE
       buffbfd(2)=MIN(buffbfd(2),buffbfd(1))
       buffbfd(3)=MIN(buffbfd(3),buffbfd(1)-buffbfd(2))
       buffbfd(4)=MIN(buffbfd(4),buffbfd(1)-SUM(buffbfd(2:3)))
       buffbfd(5)=MAX(0.0_pr  ,buffbfd(1)-SUM(buffbfd(2:4)))
       buffbff(2:5)=buffbfd(2:5)/buffbfd(1)
    END IF
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffbfd=', buffbfd
    IF (verb_level>0 .AND. par_rank==0) PRINT *,'FOR bufferfunc, buffbff=', buffbff

    buffDomFrac = MIN(buffcvf(1),buffbff(1))

    IF (ALLOCATED(bndvals)) DEALLOCATE(bndvals)
    ALLOCATE(bndvals(dim+Nspec+3,2*dim))  ! 1-flow variable, 2-boundary

  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    USE penalization
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,MAX(dim,Nspecm)) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION(nwlt,dim*2) :: bigU



    CALL user_bufferfunc_eric(bigU, nwlt, buffcvd, polyconv)
    IF(saveUcvt) u(:,ncvtU) = SUM(bigU(:,:),DIM=2)


    IF (obstacle) u(:,nmsk) = penal

   


  END SUBROUTINE user_additional_vars

  SUBROUTINE bonusvars_vel(velvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: velvec(nwlt,dim) !velocity
    REAL (pr) :: tmp(nwlt,2*dim) !tmp for vorticity
    INTEGER :: i

    
  END SUBROUTINE bonusvars_vel

  SUBROUTINE bonusvars_spc(spcvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: spcvec(nwlt,Nspecm) !species
    REAL (pr), DIMENSION(Nspecm,nwlt,dim) :: du, d2u    
    INTEGER :: i
    INTEGER, PARAMETER :: meth=1

   
  END SUBROUTINE bonusvars_spc

  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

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
                   mean(ie)= 0.5_pr*(tmpmax-tmpmin)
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

!!$       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
!!$          scl(nden) = MAXVAL(scl(nden))
!!$       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
!!$          scl(nden) = SQRT(SUM(scl(nden)**2)) !now velocity vector length, rather than individual component
!!$       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
!!$          scl(nden) = SQRT(SUM(scl(nden)**2)) !now velocity vector length, rather than individual component
!!$       END IF
       !
       ! Print out new scl
       !
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl = scaleCoeff * scl
             IF (par_rank.EQ.0 .AND. verb_level .GT. 0) THEN
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
                WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
             END IF
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
    INTEGER                    :: i
    REAL (pr)                  :: flor
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr)                  :: CFLvp,CFLheat,min_h
    REAL (pr), DIMENSION(nwlt) :: gam, sos
    INTEGER :: l, mynwlt_global, fullnwlt, maxnwlt, minnwlt, avgnwlt


    use_default = .FALSE.

    flor = 1e-12_pr
    cfl_out = flor

    CALL get_all_local_h (h_arr)

    sos(:) = 1.0_pr

 



    CFLvp     = ( 1.0_pr/eta_conv ) * dt/MINVAL(h_arr(:,:))
    CFLheat     =  dt/(MINVAL(h_arr(:,:)))**2.0_pr
 
    CALL parallel_global_sum(REALMAXVAL=CFLvp)
    CALL parallel_global_sum(REALMAXVAL=CFLheat)
    min_h = MINVAL(h)
    CALL parallel_global_sum(REALMINVAL=min_h)
    mynwlt_global = nwlt
    fullnwlt = PRODUCT(mxyz(1:dim)*2**(j_lev-1) + 1 - prd(:))
    CALL parallel_global_sum (INTEGER=mynwlt_global)
    avgnwlt = mynwlt_global/par_size 
    maxnwlt = nwlt
    minnwlt = -nwlt
    CALL parallel_global_sum(INTEGERMAXVAL=maxnwlt)
    CALL parallel_global_sum(INTEGERMAXVAL=minnwlt)
    minnwlt=-minnwlt
    MAreport = maxMa

    IF (vpcfl) THEN
       cfl_out = MAX(cfl_out, CFLvp,CFLheat)      
    ELSE
       cfl_out = MAX(cfl_out,CFLheat)      
    END IF

!!$    IF (t > 3.0_pr .AND. hypermodel .NE.0) THEN  !Reduce shock-capturing to density after impulsive transients dissipate
!!$       n_var_hyper = .FALSE.
!!$       !n_var_hyper(nden) = .TRUE.
!!$       n_var_hyper_active = .FALSE.
!!$       !n_var_hyper_active(nden) = .TRUE.
!!$    END IF

    IF (par_rank.EQ.0 .AND. MOD(it,1000) .EQ. 0) THEN
       PRINT *, '**********************************************************'
       PRINT *, 'case:    ', file_gen(1:LEN_TRIM(file_gen)-1)
       PRINT *, 'CFL    = ', cfl_out
       PRINT *, 'it     = ', it,             '  t       = ', t
       PRINT *, 'iwrite = ', iwrite-1,       '  dt      = ', dt 
       PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
       PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
       PRINT *, 'nwlt_g = ', mynwlt_global,  '  cpu     = ', timer_val(2)
       PRINT *, 'n_all  = ', fullnwlt,       '  n%      = ', REAL(mynwlt_global,pr)/REAL(fullnwlt,pr)
       PRINT *, 'nwlt   = ', nwlt,           '  eps     = ', eps
       PRINT *, 'nwlt_mx= ', maxnwlt,        '  nwlt_av = ', avgnwlt
       PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
       PRINT *, 'nwlt_mn= ', minnwlt,        '  p_size  = ', par_size
       PRINT *, '**********************************************************'
       
    END IF
  END SUBROUTINE user_cal_cfl

  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE
  END SUBROUTINE user_init_sgs_model

  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc
  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed,gam


    user_sound_speed(:) = 1.0_pr! spd of snd = sqrt(gamma p/rho)

  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    INTEGER :: i, l
    
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    CALL user_pre_process
  END SUBROUTINE user_post_process


SUBROUTINE diffsmooth (smoothu,nlocal,ne_local,methdiff,IDdiff,diffdir,Dfac_loc,delta_loc,deltadel_loc,j_sm_in,j_st_in,BCtype,boundit)
    !diffsmooth uses explicit solver of the diffusion eqn to smooth fields
    !written by Scott Reckinger
    !
    !PARAMETERS:
    !   smoothu      - Both input and output of field that will be smoothed
    !   forcingu     - Forcing function for brinkman penalization (compactly supported)
    !   nlocal       - field size (number of points in smoothu)
    !   ne_local     - number of variables in smoothu
    !   methdiff     - meth for c_diff_fast (0 or 1 for central, 2 or 3 for backward, 4 or 5 for forward; even for low order, odd for high order)
    !   IDdiff       - ID for c_diff_fast (+/- [10, 01, or 11])
    !   diffdir      - direction of diffusion (0 = all directions, [1, 2, or 3] = diffuse only in that direction)
    !   Dfac_loc     - factor applied to stability requirement for dt (1 = at stability requirement, 0.1 = one tenth of stability requirement)
    !   delta_loc    - approximate post-smoothing diffusion thickness for and input step function, used to set total diffusion time; set <0 to use deltadel_loc
    !   deltadel_loc - sets final diffusion thickness using spatial resolution (dx, dy, or dz), number of points across final thickness, used to set total diffusion time; only if delta_loc<0
    !   j_sm_in      - level to set dx, dy, and dz for smoothing; only used for deltadel_loc; set =-1 to use j_lev, set =-2 to use j_mx, set =-3 to use j_mx-1
    !   j_st_in      - level to set dx, dy, and dz for stability
    !   BCtype       - type of boundary treatment; 1=Dirichlet (use input boundary values), 2=Neumann (not implemented yet), 3=Diffuse parallel to boundary only
    !   boundit      - set .TRUE. to bound the fields by the input max and min values during diffusion smoothing
    !
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, j_sm_in, j_st_in
    !REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: forcingu
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(INOUT) :: smoothu
    INTEGER, INTENT(IN) :: methdiff, IDdiff, BCtype !1=Dirichlet, 2=Neumann, 3=Diffuse in parallel direction to boundary
    INTEGER, INTENT(IN) :: diffdir !0=diff all direction, 1,2,3=diff direction
    LOGICAL, INTENT(IN) :: boundit !TRUE to bound solution by initial max and min
    REAL(pr), INTENT(IN) :: Dfac_loc, delta_loc, deltadel_loc
    REAL (pr) :: diffdt, difft, curt, mydelta
    REAL (pr), DIMENSION (ne_local) :: umax,umin
    REAL (pr), DIMENSION (dim) :: delxyz_sm, delxyz_st
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    INTEGER :: Nt, tstp, i, ii, j_sm, j_st
    INTEGER, PARAMETER :: meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

    !PRINT *, 'penalized wlts (diffsmooth)', SUM(penal)
    !PRINT *, 'eta (diffsmooth)', eta


       IF (boundit) THEN
          DO i=1,ne_local
             umax(i)=MAXVAL(smoothu(:,i))
             umin(i)=MINVAL(smoothu(:,i))
             CALL parallel_global_sum (REALMAXVAL=umax(i))
             CALL parallel_global_sum (REALMINVAL=umin(i))
          END DO
       END IF
       j_sm=j_sm_in
       j_st=j_st_in
       IF (j_sm==-1) j_sm=j_lev
       IF (j_sm==-2) j_sm=j_mx
       IF (j_sm==-3) j_sm=j_mx-1
       delxyz_st(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_st-1),pr)  !delxyz_st = L/N in every direction on j_st (for stability)
       delxyz_sm(1:dim)=(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))/REAL(mxyz(1:dim)*2**(j_sm-1),pr)  !delxyz_sm = L/N in every direction on j_sm (for smoothing)
       IF (diffdir .EQ. 0) THEN
          diffdt=Dfac_loc/2.0_pr/(SUM(1.0_pr/delxyz_st(:)**2))
       ELSE
          diffdt=Dfac_loc/2.0_pr*delxyz_st(diffdir)**2
       END IF
       mydelta=delta_loc
       IF (mydelta .LT. 0.0_pr) mydelta=deltadel_loc*delxyz_sm(1)
       difft=mydelta**2/4.0_pr/pi
       Nt=CEILING(difft/diffdt)
       tstp=0
       curt=0.0_pr
       DO WHILE(curt.lt.difft)
          curt=curt+diffdt
          tstp=tstp+1
          CALL c_diff_fast(smoothu(:,1:ne_local), du(1:ne_local,:,:), d2u(1:ne_local,:,:), j_lev, nlocal, methdiff, IDdiff, ne_local, 1, ne_local)

          DO i=1,ne_local
             i_p_face(0) = 1
             DO ii=1,dim
                i_p_face(ii) = i_p_face(ii-1)*3
             END DO
             DO face_type = 0, 3**dim - 1
                face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
                IF(nloc > 0 ) THEN
                   IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
                      IF (BCtype .EQ. 3) THEN !diffuse parallel to boundaries
                         IF (diffdir .EQ. 0) THEN
                            smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*(SUM(d2u(i,iloc(1:nloc),:),DIM=2))! -penal/porosity*(smoothu(iloc(1:nloc),i)-forcingu(iloc(1:nloc),i)))
                         ELSE
                            smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*(d2u(i,iloc(1:nloc),diffdir))!  -penal/porosity*(smoothu(iloc(1:nloc),i)-forcingu(iloc(1:nloc),i)))
                         END IF
                         DO ii=1,dim
                            IF ( (ABS(face(ii))==1) .AND. (diffdir==0 .OR. diffdir==ii) ) smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)-diffdt*(d2u(i,iloc(1:nloc),ii))! -penal/porosity*(smoothu(iloc(1:nloc),i)-forcingu(iloc(1:nloc),i)))
                         END DO
                      ELSE IF (BCtype .EQ. 2) THEN !Nuemann BCs

                      END IF !IF BCtype==1, Dirichlet conditions require nothing to be done on boundaries
                   ELSE
                      IF (diffdir .EQ. 0) THEN
                         smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*(SUM(d2u(i,iloc(1:nloc),:),DIM=2))! -penal/porosity*(smoothu(iloc(1:nloc),i)-forcingu(iloc(1:nloc),i)))
                      ELSE
                         smoothu(iloc(1:nloc),i)=smoothu(iloc(1:nloc),i)+diffdt*(d2u(i,iloc(1:nloc),diffdir))! -penal/porosity*(smoothu(iloc(1:nloc),i)-forcingu(iloc(1:nloc),i)))
                      END IF
                   END IF
                END IF
             END DO
          END DO
          IF (boundit) THEN
             DO i=1,ne_local
                DO ii=1,nlocal
                   smoothu(ii,i) = MIN(umax(i),MAX(umin(i),smoothu(ii,i)))
                END DO
             END DO
          END IF
       END DO
  END SUBROUTINE diffsmooth



END MODULE user_case
