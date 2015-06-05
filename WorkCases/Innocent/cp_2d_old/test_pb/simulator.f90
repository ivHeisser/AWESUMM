!>
!<
PROGRAM assim_main
  USE com_tools
IMPLICIT NONE


  INTEGER, PARAMETER ::  &
       M1QN3_DIRECT   = 0,& !> direct communication in M1QN3, used for parameter reverse
       M1QN3_REVERSE  = 1,& !> reverse communication in M1QN3, used for parameter reverse
       M1QN3_NOTHING  = 1,& !> nothing required by M1QN3, used for parameter indic
       M1QN3_COSTGRAD = 4   !> M1QN3 requires cost function and its gradient, used for parameter indic

!variables for the minimization algorithm
!!$  !> brief Name of the subroutine that provide the cost function and its gradient in direct communication
!!$  !! \detail In direct communication, simul is the name of the simulator inside m1qn3.
!!$  !! The simulator is the subroutine that computes the value of the (cost) function f and
!!$  !! the value of its gradient g at the current iterate. When m1qn3 needs these values, it executes the instruction
!!$  !! call simulator (...)
!!$  !! In reverse communication, the empty subroutine simul_rc, provided in the standard distribution can be used
!!$  !! EXTERNAL simul_rc
!!$  !<
!!$  EXTERNAL simulator
!!$  !> \brief Calling name of the subroutine that computes the inner product <u, v> of two vectors u and v of Rn.
!!$  !! \detail This subroutine is supposed to have the following declaration statement:
!!$  !! subroutine prosca (n, u, v, ps, izs, rzs, dzs).
!!$  !<
!!$  EXTERNAL prosca
!!$  !> \brief Calling name of the subroutine that makes the change of variable
!!$  !! \detail This subroutine is used only in DIS mode. It is supposed to have the following declaration statement:
!!$  !!   subroutine ctonb (n, x, y, izs, rzs, dzs).
!!$  !<
!!$  EXTERNAL ctonb
!!$  !> \brief Calling name of the subroutine that does the operation reverse to the one done by ctonb
!!$  !! \detail This subroutine is used only in DIS mode. It is supposed to have the following declaration statement:
!!$  !!  subroutine ctcab (n, y, x, izs, rzs, dzs).
!!$  !<
!!$  EXTERNAL ctcab
  !> \brief Positive integer variable that gives the numbers of vector pairs used to approximate the Hessian.
  !! \detail
  !<
  INTEGER :: ig_npairs = 2
  !> \brief Positive integer variable that gives the size of the control vector or the dimension of the problem.
  !! \detail
  !<
  INTEGER :: ig_nctl
  !> \brief Control vector
  !! \detail It must be an array of dimension ig_nctl. On entry, it is supposed to be the initial value.
  !! On return, it is the value of the final point calculated by m1qn3.
  !<
  REAL(KIND=cp), DIMENSION(:), ALLOCATABLE  :: rga_ctl
  
  !> \brief
  !! \detail On entry, it is supposed to be the value of the cost function evaluated at the initial value of the control variable
  !! On return, it is the value of f at the final point.
  !<
  REAL(KIND=cp) :: rg_cost
  
  !> \brief Array variable for the gradient of the cost function
  !! \detail On entry, it is supposed to be the value of the gradient of the cost function at the initial control variable.
  !! On return with omode = 1 (see below), it is the value of the gradient of the cost function at the final point.
  !! For other output modes, its value is undetermined.
  !<
  REAL(KIND=cp), DIMENSION(:), ALLOCATABLE  :: rga_grad
  
  !> \brief Resolution in the control vector for the l∞ norm (positive)
  !! \detail two points whose distance in the sup-norm is less than dxmin will be considered as indistinguishable by the optimizer.
  !<
  REAL(KIND=cp) :: rg_xmin
  
  !> \brief Estimation of the expected decrease in the cost function during the first iteration (positive)
  !! \detail
  !<
  REAL(KIND=cp) :: rg_df1
  
  !> \brief Stopping criterion that is based on the norm of the gradient of the cost function
  !! \detail value range is ]0, 1[
  !!
  !<
  REAL(KIND=cp) :: rg_epsg
  
  !> \brief norm that is used to test optimality (see the argument rg_epsg).
  !! \detail It can be one of the following strings:
  !! - !two" denotes the Euclidean or ℓ2 norm
  !! - !sup" denotes the sup or ℓ∞ norm
  !! - !dfn" denotes the norm k associated with the scalar product defined in the user-supplied subroutine prosca
  !<
  CHARACTER(LEN=3) :: aga_norm
  
  !> \brief variable that controls the outputs on channel io
  !! \detail
  !! 0 : No print.
  !! >= 1 Initial and final printouts, error messages.
  !! >= 3 One line of printout per iteration that gives: the index k of the iteration going from the point xk to the point xk+1
  !!      the number of time the simulator has been called, the value f(xk) of the objective function and the directional derivative
  !! >= 4 Print outs from mlis3 during the line-search: see the write-up on mlis3 in modulopt library.
  !! >= 5 Some more printouts at the end of iteration k (see m1qn3 doc for details)
  !<
  INTEGER :: ig_impres
  
  !> \brief variable that will be taken as the channel number for the outputs
  !! \detail
  !<
  INTEGER :: ig_m1qn3io
  
  !> \brief  Input mode of m1qn3 that tunes its behavior.
  !! \detail Integer array of dimension 3 with the following values are meaningful.
  !! imode(1) determines the scaling mode of m1qn3.
  !!   - M1qn3 will run in DIS (recommended) mode if imode(1) = 0
  !!   - M1qn3 will run in SIS mode if imode(1) = 1
  !! imode(2) specifies the starting mode of m1qn3.
  !!   - A cold start is performed if imode(2) = 0: the first descent direction is then −g1.
  !!   - A warm start is performed if imode(2) = 1: the first descent direction is −W1g1 (W1 Hessian approx)
  !! imode(3) specifies in direct communication when the simulator has to be called with indic = 1 or
  !!   similarly in reverse communication, when m1qn3 returns to the calling subroutine with indic = 1.
  !!   When imode(3) = 0, the simulator is never called with indic = 1
  !!   When imode(3) > 0, the simulator is called with indic = 1 every imode(3) iteration(s), starting at iteration 1.
  !<
  INTEGER, DIMENSION(3) :: iga_imode
  
  !> \brief output mode of m1qn3
  !! \detail Meaningful values
  !! = 0: The simulator asks to stop by returning the value indic = 0.
    !! = 1: This is the normal way of stopping for m1qn3: the test on the gradient is satisfied (see the meaning of rg_epsg).
  !! = 2: One of the input arguments is not well initialized. This can be:
  !!  - n <= 0, niter <= 0, nsim <= 0, dxmin <= 0.0 or epsg mot in ]0, 1[,
  !!  - ndz < 5n + 1 (in SIS mode) or ndz < 6n + 1 (in DIS mode): not enough storage in memory
  !!  - the contents of iz is not correct for a warm restart,
  !!  - the starting point is almost optimal (the norm of the initial gradient is less than 10−20).
  !! = 3: The line-search is blocked on tmax = 1020 (see section 4.4 and then documentation on mlis3 in modulopt library).
  !! = 4: The maximal number of iterations is reached.
  !! = 5: The maximal number of simulations is reached.
  !! = 6: Stop on dxmin during the line-search (see section 4.4 of m1qn3 doc).
  !! = 7: Either hg, di is nonnegative or hy, si is nonpositive (see section 4.4 of m1qn3 doc).
  !! For additional information and comments, see section 4  of m1qn3 doc.
  !<
  INTEGER :: ig_omode
  
  !> \brief Maximal number of iterations accepted from m1qn3.
  !! \detail m1qn3 uses this variable to return the number of iterations really done
  !<
  INTEGER :: ig_niter
  
  !> \brief Maximal number of simulations accepted from m1qn3.
  !! \detail m1qn3 uses this variable to return the number of simulations really done
  !<
  INTEGER :: ig_nsimul
  
  !> \brief working array for m1qn3
  !! \detail
  !<
  INTEGER, DIMENSION(5) :: iga_iz
  
  !> \brief working array for m1qn3
  !! \detail this array is of size ndz
  !<
  REAL(KIND = dp), DIMENSION(:), ALLOCATABLE :: rga_dz
  
  !> \brief Size of the working array rga_dz for m1qn3
  !! \detail In SIS mode, m1qn3 needs a working area formed of at least 3 vectors of
  !! dimension n (dk, gk and an auxiliary vector) and it needs for each update (Hessian approx)
  !! one scalar and two vectors. Therefore, if m is the desired number of updates for forming the matrix Wk(Hessian approx),
  !! it is necessary to have: ig_ndz >= 3n +m(2n + 1). m1qn3 based its calculation on this value to determine m.
  !!  if ndz is less than 5n + 1, m1qn3 stops with omode = 2.
  !! In DIS mode, m1qn3 needs an additional vector of dimension n for storing Dk. So, take ig_ndz >= 4n + m(2n + 1) and m >= 1.
  !<
  INTEGER :: ig_ndz
  
  !> \brief Specify whether direct or reverse communication is desired for m1qn3
  !! \detail In reverse communication, it is used to communicate with the call loop
  !! values :
  !! < 0: implies that m1qn3 will stop immediately using the instruction stop, to prevent entering an infinite call loop in reverse communication,
  !!      due to the fact that the calling program has not left the call loop when m1qn3 returns a negative value;
  !! = 0: indicates that m1qn3 has to work in direct communication;
  !! = 1: indicates that m1qn3 has to work in reverse communication.
  !! it is used by m1qn3 on return to send informations to the calling loop, values
  !! < 0: when m1qn3 has terminated, in which case the call loop must be interrupted;
  !! = 1: the call loop must be pursued.
  !<
  INTEGER :: ig_reverse
  
  !> \brief Indicates the state of the computation required by m1qn3
  !! \detail values
  !! < 0: the computation of f and g required by m1qn3 on its last return was not possible at the given control variable
    !!      this indicates to m1qn3 to adjust the step-size;
  !! = 0: m1qn3 has to stop, for example because some events that m1qn3 cannot understand (not in the field of optimization) has occurred;
  !! > 0: the required computation has been done.
  !! m1qn3 also uses this variable to send information to the calling loo (reverse mode) or simulator (direct mode)
  !! values :
  !! = 1: means that the calling program can do anything except changing the values of indic, n, x, f, and g;
  !!      this value of indic is used by m1qn3 every imode(3) iteration(s), when imode(3) > 0, and never, when imode(3) = 0;
  !! = 4: means that the calling program has to compute f and g, to put them in f and g, and to call back m1qn3.
  !<
  INTEGER :: ig_indic
  
  !> \brief Integer working array for simulator, prosca, ctonb, and ctcab
  !! \detail not used in practice
    !<
  INTEGER, DIMENSION(2)  :: iga_wa !(izs in m1qn3
  
  !> \brief Real working array for simulator, prosca, ctonb, and ctcab
  !! \detail not used in practice
  !<
  REAL, DIMENSION(sp)  :: rga_wa !(rzs in m1qn3)
  
  !> \brief Real working array for simulator, prosca, ctonb, and ctcab
  !! \detail not used in practice
  !<
  REAL(KIND=dp), DIMENSION(2)  :: dga_wa !(dzs in m1qn3)
  !ctl check
  REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: &
       rga_ctl_lb,&!>lower bound of acceptable values for the control variable
       rga_ctl_ub  !>upper bound of acceptable values for the control variable
  LOGICAL , DIMENSION(:), ALLOCATABLE :: &
       lga_check_ctl_lb,&!>Check lower bound of acceptable values for the control variable
       lga_check_ctl_ub  !>Check upper bound of acceptable values for the control variable
  !Observations information, observation locations are supposed to be regular in space and time
  INTEGER :: ig_nobs  ,& !> Total observation count
             ig_nobs_x,& !> observation count in space
             ig_nobs_t   !> observation count in time dimension, to be loaded from input file
  
  LOGICAL :: lg_amplitude           ,& !>
             lg_location            ,& !>
             lg_sigma                  !>
  CHARACTER(LEN=ip_snl)   :: aga_action, aga_solver_path, aga_paramf_path

  REAL(cp) :: rg_mu, rg_sigma, rg_v0, rg_omega, rg_alpha
  TYPE(exchange_param) :: tg_ep


  CALL load_namelist("main_namelist")
  !CALL print_namelist_variables()
  !PAUSE

  SELECT CASE(aga_action)
    CASE (RUN_ASSIM) !data assimilation experiment
       CALL init_assim()
       OPEN(UNIT=ip_ctl_out, FILE='runtime_ctl_evolution.dat', STATUS='REPLACE',FORM='FORMATTED')
       OPEN(UNIT=ip_grad_out,FILE='runtime_grad_evolution.dat',STATUS='REPLACE',FORM='FORMATTED')
       CALL m1qn3_reverse_driver()
       !CALL m1qn3_direct_driver()
       CLOSE(ip_ctl_out)
       CLOSE(ip_grad_out)
       CALL clean_assim()
       CALL debug('', 'After clean_assim ')
    CASE (RUN_COST) !cost function recquired
       WRITE(*, *) 'nothing to do for <'//TRIM(tg_ep%aa_action)//'>'
    CASE (RUN_GRADIENT) !gradient of the cost function recquired
       WRITE(*, *) 'nothing to do for <'//TRIM(tg_ep%aa_action)//'>'
    CASE (MAKE_OBS) !make observations for twin experiments
       tg_ep%aa_action=MAKE_OBS
       CALL run_solver(tg_ep)
    CASE (RUN_DIRECT) ! direct model run recquired 
       tg_ep%aa_action=RUN_DIRECT
       CALL run_solver(tg_ep)
    CASE (RUN_ADJOINT)! adjoint model run recquired
       tg_ep%aa_action=RUN_ADJOINT
       CALL run_solver(tg_ep)
    CASE DEFAULT
      WRITE(*, *) 'Unknow action <'//TRIM(tg_ep%aa_action)//'>'
      STOP
  END SELECT
  CALL free_ep(tg_ep)
  WRITE(*, *) 'End of the main program @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@'
  !STOP
  !PAUSE
CONTAINS
  
  SUBROUTINE load_namelist(fileName)
    INTEGER, PARAMETER           :: ip_numnam = 68
    CHARACTER(LEN=*), INTENT(IN) :: fileName
    INTEGER                      :: il_max_ctl, il_nobs_x, il_nobs_t
    REAL(cp), DIMENSION(:), ALLOCATABLE :: &
         rla_ctlt, rla_b_ctl, rla_sigma_ctl,&
         rla_ctl_lb, rla_ctl_ub

    LOGICAL , DIMENSION(:), ALLOCATABLE :: &
       lla_check_ctl_lb,&!>Check lower bound of acceptable values for the control variable
       lla_check_ctl_ub  !>Check upper bound of acceptable values for the control variable
    REAL(cp) :: rl_sigmaR, rl_mu, rl_sigma, rl_v0, rl_omega
    LOGICAL  :: ll_amplitude, ll_location, ll_sigma
    CHARACTER(LEN=ip_snl) ::obs_fileName, obsgap_fileName

    NAMELIST/NAM_general/&
      aga_action     ,&
      il_max_ctl     ,&
      aga_solver_path,&
      aga_paramf_path,&
      obs_fileName   ,&
      obsgap_fileName

    NAMELIST/NAM_m1qn3/& 
      rg_xmin   ,&
      rg_epsg   ,&
      aga_norm  ,&
      ig_impres ,&
      ig_m1qn3io,&
      iga_imode ,&
      ig_niter  ,&
      ig_nsimul ,&
      ig_npairs

    NAMELIST/NAM_obs/&
      il_nobs_x,&
      il_nobs_t,&
      rl_sigmaR

    NAMELIST/NAM_control/&
      ig_nctl      ,&
      rla_ctlt     ,&
      rla_b_ctl    ,&
      rla_sigma_ctl,&
      ll_amplitude ,&
      ll_location  ,&
      ll_sigma     ,&
      rla_ctl_lb   ,&
      rla_ctl_ub   ,&
      lla_check_ctl_lb,&
      lla_check_ctl_ub

    NAMELIST/NAM_model/&
      rl_mu   ,&
      rl_sigma,&
      rl_v0   ,&
      rl_omega
    
    OPEN(ip_numnam, FILE=fileName, FORM='FORMATTED', STATUS='OLD')
    !If one is going to read many blocs in the same file, it is recommended to rewind
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_general)!reading the block NAM_general
    ALLOCATE(rla_ctlt(il_max_ctl),&
             rla_b_ctl(il_max_ctl),&
             rla_sigma_ctl(il_max_ctl),&
             rla_ctl_lb(il_max_ctl),&
             rla_ctl_ub(il_max_ctl),&
             lla_check_ctl_lb(il_max_ctl),&
             lla_check_ctl_ub(il_max_ctl)&
    )
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_m1qn3  )!reading the block NAM_m1qn3
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_obs    )!reading the block NAM_obs
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_control)!reading the block NAM_control
    IF(ig_nctl>il_max_ctl)THEN
       WRITE(*, *) 'In load_namelist : '
       WRITE(*, *) 'ig_nctl>il_max_ctl, ', ig_nctl, ' > ', il_max_ctl
       STOP
    END IF
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_model  )!reading the block NAM_model

    CLOSE(ip_numnam)
    
    ALLOCATE(tg_ep%ra_ctl(ig_nctl), tg_ep%ra_grad(ig_nctl),&
             tg_ep%ra_b_ctl(ig_nctl), tg_ep%ra_sigma_ctl(ig_nctl)&
             rga_ctl_lb(ig_nctl), rga_ctl_ub(ig_nctl),&
             lga_check_ctl_lb(ig_nctl), lga_check_ctl_ub(ig_nctl)&
    )

    rga_ctl_lb           = rla_ctl_lb(1:ig_nctl)
    rga_ctl_ub           = rla_ctl_ub(1:ig_nctl)
    lga_check_ctl_lb     = lla_check_ctl_lb(1:ig_nctl)
    lga_check_ctl_ub     = lla_check_ctl_ub(1:ig_nctl)

    tg_ep%r_mu           = rl_mu
    tg_ep%r_sigma        = rl_sigma
    tg_ep%r_v0           = rl_v0
    tg_ep%r_omega        = rl_omega
    tg_ep%l_amplitude    = ll_amplitude
    tg_ep%l_location     = ll_location
    tg_ep%l_sigma        = ll_sigma
    tg_ep%i_nobs_x       = il_nobs_x
    tg_ep%i_nobs_t       = il_nobs_t
    tg_ep%r_sigmaR       = rl_sigmaR
    tg_ep%i_nctl         = ig_nctl
    tg_ep%r_cost         = 0.0_cp
    tg_ep%ra_ctl         = 0.0_cp
    tg_ep%ra_grad        = 0.0_cp
    tg_ep%ra_b_ctl       = rla_b_ctl(1:ig_nctl)
    tg_ep%ra_sigma_ctl   = rla_sigma_ctl(1:ig_nctl)
    CALL set_runtime_fileNames(tg_ep, obs_fileName, obsgap_fileName)
  END SUBROUTINE load_namelist

  SUBROUTINE print_namelist_variables()
    CHARACTER(LEN=ip_snl)   :: array_rformat, array_iformat
    array_rformat = "(A,"//TRIM( NUM2STR(ig_nctl) )//RFORMAT//")"
    array_iformat = "(A,"//TRIM( NUM2STR(ig_nctl) )//IFORMAT//")"

    WRITE(*,                 *) 'Print_namelist_variables------------------'
    WRITE(*,                 *) ' NAM_general *****************************'
    WRITE(*, FMT=DEBUG_AFORMAT) '   aga_action      = ', aga_action
    WRITE(*, FMT=DEBUG_AFORMAT) '   aga_solver_path = ', aga_solver_path 
    WRITE(*, FMT=DEBUG_AFORMAT) '   aga_paramf_path = ', aga_paramf_path
    WRITE(*,                 *) ' NAM_m1qn3 *******************************'
    WRITE(*, FMT=DEBUG_RFORMAT) '   rg_xmin   = ', rg_xmin
    WRITE(*, FMT=DEBUG_RFORMAT) '   rg_epsg   = ', rg_epsg
    WRITE(*, FMT=DEBUG_AFORMAT) '   aga_norm  = ', aga_norm
    WRITE(*, FMT=DEBUG_IFORMAT) '   ig_impres = ', ig_impres 
    WRITE(*, FMT=DEBUG_IFORMAT) '   ig_m1qn3io= ', ig_m1qn3io 
    WRITE(*, FMT=array_iformat) '   iga_imode = ', iga_imode
    WRITE(*, FMT=DEBUG_IFORMAT) '   ig_niter  = ', ig_niter
    WRITE(*, FMT=DEBUG_IFORMAT) '   ig_nsimul = ', ig_nsimul
    WRITE(*, FMT=DEBUG_IFORMAT) '   ig_npairs = ', ig_npairs
    WRITE(*,                 *) ' NAM_obs *********************************'
    !WRITE(*, FMT=DEBUG_IFORMAT) '   ig_nobs_x = ', ig_nobs_x
    !WRITE(*, FMT=DEBUG_IFORMAT) '   ig_nobs_t = ', ig_nobs_t
    !WRITE(*, FMT=DEBUG_RFORMAT) '   rg_sigmaR = ', rg_sigmaR
    WRITE(*,                 *) ' NAM_control *****************************'
    WRITE(*, FMT=DEBUG_IFORMAT) '   ig_nctl       = ', ig_nctl
    !WRITE(*, FMT=array_rformat) '   rga_ctlt      = ', rga_ctlt
    !WRITE(*, FMT=array_rformat) '   rga_b_ctl     = ', rga_b_ctl
    !WRITE(*, FMT=array_rformat) '   rga_sigma_ctl = ', rga_sigma_ctl
    !WRITE(*, FMT=DEBUG_LFORMAT) '   lg_amplitude  = ', lg_amplitude
    !WRITE(*, FMT=DEBUG_LFORMAT) '   lg_location   = ', lg_location
    !WRITE(*, FMT=DEBUG_LFORMAT) '   lg_sigma      = ', lg_sigma
    WRITE(*,                 *) ' NAM_model *******************************'
    !WRITE(*, FMT=DEBUG_RFORMAT) '   rg_mu    = ', rg_mu
    !WRITE(*, FMT=DEBUG_RFORMAT) '   rg_sigma = ', rg_sigma
    !WRITE(*, FMT=DEBUG_RFORMAT) '   rg_v0    = ', rg_v0
    !WRITE(*, FMT=DEBUG_RFORMAT) '   rg_omega = ', rg_omega
    WRITE(*,                 *) 'End of print_namelist_variables ##########'
  END SUBROUTINE print_namelist_variables

  !> Computes initial condition in direct mode, this is the system state at initial time
  !!
  !! \detail here this routine is used as the driver for the minimizer algorithm
  !! It runs m1qn3 in direct  mode
  !<
  SUBROUTINE m1qn3_direct_driver()

    ig_indic = M1QN3_COSTGRAD
    CALL simulator(ig_indic, ig_nctl, rga_ctl, rg_cost, rga_grad, iga_wa, rga_wa, dga_wa )
    rg_df1 = rg_cost*0.75_cp
    
    ig_reverse = M1QN3_DIRECT
    CALL m1qn3(simulator, prosca, ctonb, ctcab, ig_nctl, rga_ctl, rg_cost, rga_grad,&
            rg_xmin, rg_df1, rg_epsg, aga_norm, ig_impres, ig_m1qn3io,&
            iga_imode, ig_omode, ig_niter, ig_nsimul, iga_iz, rga_dz, ig_ndz,&
            ig_reverse, ig_indic, iga_wa, rga_wa, dga_wa &
            )

    CALL m1qn3_print_stat(ig_omode, ig_niter, ig_nsimul)
  END SUBROUTINE m1qn3_direct_driver


  !> Computes initial condition in reverse mode, this is the system state at initial time
  !!
  !! \detail here this routine is used as the driver for the minimizer algorithm
  !! It runs m1qn3 in reverse mode
  !<
  SUBROUTINE m1qn3_reverse_driver ()
    IMPLICIT NONE
    !local variable
    INTEGER ibi !loop counter for m1qn3 loop call
    INTEGER il_stat
    
    !initialization
    !CALL make_twin_obs(u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)

    !1 - computing or loading the initial control variable
    
    !2 - computing the cost function and its gradient at the initial control variable
    !CALL init_assim

    ig_indic = M1QN3_COSTGRAD
    PRINT*, 'In M1QN3_driver'

    CALL simulator(ig_indic, ig_nctl, rga_ctl, rg_cost, rga_grad, iga_wa, rga_wa, dga_wa )
    rg_df1 = rg_cost*0.75_cp

    !Setting the communication mode
    ig_reverse = M1QN3_REVERSE !set reverse communication on
    DO WHILE (ig_reverse == M1QN3_REVERSE)
       CALL m1qn3(&
            simulator, prosca, ctonb, ctcab, ig_nctl, rga_ctl, rg_cost, rga_grad,&
            rg_xmin, rg_df1, rg_epsg, aga_norm, ig_impres, ig_m1qn3io,&
            iga_imode, ig_omode, ig_niter, ig_nsimul, iga_iz, rga_dz, ig_ndz,&
            ig_reverse, ig_indic, iga_wa, rga_wa, dga_wa &
       )
       IF (ig_reverse == M1QN3_REVERSE) THEN
          SELECT CASE (ig_indic)
          CASE (M1QN3_NOTHING) !anything except changing the values of ig_indic, ig_nctl, rga_ctl, rg_cost and rga_grad
          CASE (M1QN3_COSTGRAD)
             !compute the cost function and its gradient
             CALL simulator(ig_indic, ig_nctl, rga_ctl, rg_cost, rga_grad, iga_wa, rga_wa, dga_wa )
             !if impossible to compute the cost function or its gradient then set ig_indic to -1 for the next call
             !if cost function and its gradient computed, then set ig_indic to 1 for the next call
          CASE DEFAULT
             !exception, unexpected value of ig_indic
             WRITE(*, '(A, I5)') 'In m1qn3_driver : unexpected value of indic from m1qn3 : ', ig_indic
          END SELECT
          
          !if something that m1qn3 can not understand happens, set ig_indic to 0 to force m1qn3 stop.
       END IF
    END DO
    CALL m1qn3_print_stat(ig_omode, ig_niter, ig_nsimul)
    !post processing
  END SUBROUTINE m1qn3_reverse_driver

  SUBROUTINE m1qn3_print_stat(id_omode, id_niter, id_nsim)
    INTEGER, INTENT(IN) :: id_omode, id_niter, id_nsim
    WRITE(*,*) 'm1qn3_print_stat:: output from m1qn3 $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$'
    WRITE(*, FMT=DEBUG_IFORMAT) '  **Number of iterations = ', id_niter
    WRITE(*, FMT=DEBUG_IFORMAT) '  **Number of simulations = ', id_nsim
    WRITE(*, FMT=DEBUG_IFORMAT) '  **M1QN3 ends with output mode = ', id_omode
    SELECT CASE(id_omode)
    CASE (0)
       WRITE(*,*) '  The simulator ask to stop by returning the value indic = 0'
    CASE (1)
       WRITE(*,*) '  Normal way of stopping for m1qn3: the test on the gradient is satisfied'
    CASE (2)
       WRITE(*,*) '  One of the input arguments is not well initialized. This can be:'
       WRITE(*,*) '    - n <= 0, niter <= 0, nsim <= 0, dxmin <= 0.0 or epsg mot in ]0, 1[;'
       WRITE(*,*) '    - ndz < 5n + 1 (in SIS mode) or ndz < 6n + 1 (in DIS mode)'
       WRITE(*,*) '    - the contents of iz is not correct for a warm restart,'
       WRITE(*,*) '    - the starting point is almost optimal'
    CASE (3)
       WRITE(*,*) '  The line search is blocked on tmax'
    CASE (4)
       WRITE(*,*) '  The maximal number of iterations is reached'
    CASE (5)
       WRITE(*,*) '  The maximal number of simulation is reached'
    CASE (6)
       WRITE(*,*) '  Stop on dxmin during the line-search'
    CASE (7)
       WRITE(*,*) '  Non negative dot product <g,d> or <y,s>'
    CASE DEFAULT
       WRITE(*,*) '  Unknown output mode'
    END SELECT
    WRITE(*,*) 'm1qn3_print_stat:: $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$'
  END SUBROUTINE m1qn3_print_stat

  !> \brief Computes the cost function and its gradient
  !! \param [in,out] id_indic Indicates what is required from the simulator
  !! \param [in] id_ctl size of the control vector
  !! \param [in,out] rda_ctl control vector
  !! \param [in,out] rda_grad Gradient of the cost function
  !! \param [in,out] rd_cost value of the cost function,
  !! \param [in] ida_wa Integer working array for simulator
  !! \param [in] rda_wa Simple precision working array for simulator
  !! \param [in] dda_wa Double precision working array for simulator
  !! \detail parameter id_indic has the following meaningful values
  !! - 4 : compute the cost function and its gradient
  !! - 1 : informes the simulator that the minimizer is moving to the next iteration
  !<
  SUBROUTINE simulator(id_indic, id_ctl, rda_ctl, rd_cost, rda_grad, ida_wa, rda_wa, dda_wa)
    IMPLICIT NONE
    !parameters for m1qn3 simulator
    INTEGER, INTENT(INOUT) :: id_indic
    INTEGER, INTENT(IN)    :: id_ctl
    REAL(KIND=cp),DIMENSION(id_ctl),INTENT(INOUT) :: rda_ctl
    REAL(KIND=cp),DIMENSION(id_ctl),INTENT(INOUT) :: rda_grad
    REAL(KIND=cp),INTENT(INOUT) :: rd_cost
    !*V [idr]da_wa : working array inustite (contrainte modulopt)
    INTEGER,DIMENSION(2),INTENT(IN) :: ida_wa
    REAL(KIND=sp), DIMENSION(2),INTENT(IN) :: rda_wa
    REAL(KIND=dp), DIMENSION(2),INTENT(IN) :: dda_wa
    !local variables
    REAL(KIND=cp) :: rl_costb, rl_tmp
    CHARACTER(LEN=80)   :: array_format
    
    array_format = "("//TRIM( NUM2STR(id_ctl) )//RFORMAT//")"
    !PRINT*, 'Entering Simulator ---------------------------------'
    IF ( id_indic == M1QN3_COSTGRAD) THEN !required : cost function and its gradient
       !** initializing exchange parameters
       tg_ep%i_nctl = id_ctl
       tg_ep%ra_ctl = rda_ctl
       !**   1. Computing the cost function
       !PRINT*, 'integrating direct '

       tg_ep%aa_action=RUN_COST
       CALL run_solver(tg_ep)
       WRITE(ip_ctl_out, *)rda_ctl+tg_ep%ra_b_ctl, tg_ep%r_cost !WRITE(ip_ctl_out, FMT=array_format)rda_ctl
       
       !**   2. computing the gradient
       tg_ep%aa_action=RUN_GRADIENT
       CALL run_solver(tg_ep)

       id_indic = M1QN3_NOTHING
       !** Setting variables from exchange parameters
       rd_cost  = tg_ep%r_cost
       rda_grad = tg_ep%ra_grad
       WRITE(ip_grad_out, *)rda_grad!WRITE(ip_grad_out, FMT=array_format)rda_grad
    ELSE! m1qn3 is moving to the next iteration
       !nothing
    END IF

    !PRINT*, 'Exiting Simulator -----------------------------'
  END SUBROUTINE simulator
  
  !> \brief Initializes variables for data assimilation
  !<
  SUBROUTINE init_assim()
    IMPLICIT NONE
    !INTEGER, INTENT(IN) :: id_nctl
    !LOGICAL, DIMENSION(3) :: lla_param
    !REAL(cp), DIMENSION(:, :), ALLOCATABLE :: rla_obs
    !INTEGER :: il_nbCol
    
    CALL debug('', 'Entering init_assim')
    
    IF(ig_nctl==0)THEN
       WRITE(*,*) ' In init_assim : zero size control vector'
       STOP
    END IF
    ig_ndz = 4*ig_nctl + ig_npairs*( 2*ig_nctl + 1 )
    CALL debug('', ' In init_assim : allocating space for optimization process')
    ALLOCATE(&
         rga_ctl (ig_nctl),&
         rga_grad(ig_nctl),&
         rga_dz  (ig_ndz )&
    )
    
    rga_ctl = tg_ep%ra_ctl
    
    CALL debug('', 'Exiting init_assim ')
  END SUBROUTINE init_assim
  
  SUBROUTINE clean_assim()
    CALL debug('', ' In clean_assim : deallocating assim variables')
    DEALLOCATE(rga_ctl, rga_grad, rga_dz)
  END SUBROUTINE clean_assim

  SUBROUTINE run_solver(td_ep)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    CHARACTER(LEN=ip_fnl):: ala_command

    CALL write_ep(td_ep)
    CALL debug('', 'Calling the solver with action = <'//TRIM(td_ep%aa_action)//'>')
    ala_command = TRIM(aga_solver_path)!'echo '//TRIM(aga_solver_path)//' '//TRIM(aga_paramf_path)
    CALL SYSTEM(ala_command)
    CALL read_ep(td_ep)
    CALL debug('', 'Resuming run_direct')
  END SUBROUTINE run_solver
  
  SUBROUTINE prosca(id_ctl, rda_u, rda_v, rd_ps, ida_wa, rda_wa, dda_wa)
    INTEGER , INTENT(IN) :: id_ctl
    REAL(cp), DIMENSION(id_ctl), INTENT(IN) :: rda_u, rda_v
    REAL(cp), INTENT(OUT) :: rd_ps
    INTEGER,DIMENSION(2),INTENT(IN) :: ida_wa
    REAL(KIND=sp), DIMENSION(2),INTENT(IN) :: rda_wa
    REAL(KIND=dp), DIMENSION(2),INTENT(IN) :: dda_wa
    
    rd_ps = DOT_PRODUCT(rda_u, rda_v)
  END SUBROUTINE prosca
  
  SUBROUTINE ctonb(id_ctl, rda_x, rda_y, ida_wa, rda_wa, dda_wa)
    INTEGER , INTENT(IN) :: id_ctl
    REAL(cp), DIMENSION(id_ctl), INTENT(IN) :: rda_x
    REAL(cp), DIMENSION(id_ctl), INTENT(OUT) :: rda_y
    INTEGER,DIMENSION(2),INTENT(IN) :: ida_wa
    REAL(KIND=sp), DIMENSION(2),INTENT(IN) :: rda_wa
    REAL(KIND=dp), DIMENSION(2),INTENT(IN) :: dda_wa
     
    rda_y = rda_x
  END SUBROUTINE ctonb
  
  SUBROUTINE ctcab(id_ctl, rda_y, rda_x, ida_wa, rda_wa, dda_wa)
    INTEGER , INTENT(IN) :: id_ctl
    REAL(cp), DIMENSION(id_ctl), INTENT(IN) :: rda_y
    REAL(cp), DIMENSION(id_ctl), INTENT(OUT) :: rda_x
    INTEGER,DIMENSION(2),INTENT(IN) :: ida_wa
    REAL(KIND=sp), DIMENSION(2),INTENT(IN) :: rda_wa
    REAL(KIND=dp), DIMENSION(2),INTENT(IN) :: dda_wa
     
    rda_x = rda_y
  END SUBROUTINE ctcab
END PROGRAM assim_main
