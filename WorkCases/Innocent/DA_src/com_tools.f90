!>file com_tools.f90
!!\brief global communication tools
!<
MODULE com_tools
  USE general_constant
  USE general_tools
  USE debug_tools
IMPLICIT NONE

  INTEGER, PARAMETER :: INT_COORD  = 301,& !> integer coordinates
                        REAL_COORD = 310,& !> real coordinates
                        BOTH_COORD = 311   !> both integer and real coordinates
                        
  !enumeration for the type of files
  !todo this should be turn into enumeration type
  INTEGER, PARAMETER :: &
      CTL_DATA  = 711,&
      BCTL_DATA = 712,&!>background ctl
      ACTL_DATA = 713,&!>analysed ctl
      DCTL_DATA = 714,&!>Delta ctl (increment to add to the background to get the value of the ctl)
      TCTL_DATA = 715,&!>true ctl (increment to add to the background to get the value of the ctl)
      OBS_DATA  = 731,&
      AOBS_DATA = 732,&
      TOBS_DATA = 733,&!>true observation
      DMT_DATA  = 741,&
      ADMT_DATA = 742,&!>analysed direct model trajectory
      BDMT_DATA = 742,&!>background direct model trajectory
      TDMT_DATA = 743,&!>true direct model trajectory
      OGAP_DATA = 750,&   
      EP_DATA   = 760,&
      COST_DATA = 770,&
      GRAD_DATA = 780,&
      CTL_BOUND_DATA = 718,&
      CTL_ALL_DATA   = 719 !>All data about the control vector including ctl, background and bounds
  !enumeration for the status or usage of files
  !todo this should be turn into enumeration type
  INTEGER, PARAMETER :: &
      INPUT_FILE  = 381,& !> input file
      OUTPUT_FILE = 382,& !> output file
      RTIME_FILE  = 383,& !> run time file
      BASE_FILE   = 384   !> base file name (no path)

  INTEGER, PARAMETER ::&
       ip_ctl_out  = 43,&!>id of the output file for the gradientcontrol vector
       ip_grad_out = 47  !>id of the output file for the gradient
  !CHARACTER (LEN=*), PARAMETER :: &    !> Screen file name for output
  !                                OBS_FILE = 'obs.dat',& !> Observation file name
  !                                OBS_GAP_FILE = 'obsgap.dat' !> Obs gap file name

  !> \brief action value for make obs simulation
  !<
  CHARACTER(LEN=*), PARAMETER :: MAKE_OBS= "OBS"
  CHARACTER(LEN=*), PARAMETER :: MAKE_AOBS= "AOBS"!analysed observation
  CHARACTER(LEN=*), PARAMETER :: MAKE_TOBS= "TOBS"!true observation
  !> \brief action value for make obs simulation, given coordinates
  !<
  CHARACTER(LEN=*), PARAMETER :: MAKE_OBS_FROM_COORD= "OBS_FROM_COORD"
  !> \brief action value for data assimilation
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_ASSIM   = "ASSIM"
  !> \brief Action value for direct simulation
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_DIRECT  = "DIRECT"
  !> \brief Action value for adjoint simulation
  !! The meaning of this variable depends on the context:
  !!   - in the solver, it means solving only the adjoint model,
  !!     the obs gap is supposed to be saved from previous computation
  !!   - in the minimization driver, it means computing the cost function (direct model) followed by the adjoint
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_ADJOINT = "ADJOINT"
  !> \brief Action value for the computation of the cost function (this is direct followed by cost)
  !! used only by the solver
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_COST = "COST"
  !> \brief action value for the computation of the gradient of the cost function (this is adjoint followed by g)
  !! used only by the solver
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_GRADIENT = "GRAD"
  !> \brief Action value for the computation of the cost function and the gradient simultaneously
  !!  used only by the solver that support this feature
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_COSTGRAD = "COST_GRAD"
  !> \brief Action value to tell the solver that m1qn3 is moving to the next iteratio
  !! used by the solver to save some data (restart files ...)
  !<
  CHARACTER(LEN=*), PARAMETER :: RUN_NOTHING = "NOTHING"
  !> \brief action value for the generation of a control vector
  !! used only by the solver
  !<
  CHARACTER(LEN=*), PARAMETER :: MAKE_CTL = "CTL"
  !> \brief action value for the generation of a background control vector
  !! used only by the solver
  !<
  CHARACTER(LEN=*), PARAMETER :: MAKE_BG = "BG"
  !> \brief action value for the generation of a background control vector from pseu inversion of observation
  !!
  !<
  CHARACTER(LEN=*), PARAMETER :: OBS_TO_BG = "OBS2BG"
  !> \brief action value for the generation of analysed model trajectory
  !! used only by the solver
  !<
  CHARACTER(LEN=*), PARAMETER :: MAKE_DMT = "DMT"!>direct model trajectory
  CHARACTER(LEN=*), PARAMETER :: MAKE_ADMT = "ADMT"!>analysed model trajectory
  CHARACTER(LEN=*), PARAMETER :: MAKE_TDMT = "TDMT"!>true model trajectory

  
  !> \brief Maximum size for the action variable
  !<
  INTEGER, PARAMETER :: IP_ACTION_LEN = 15

  !> \brief User defined type for exchanging parameters between programs
  !! Defines parameters to be exchanged between the solver and the minimization driver
  !<
  TYPE exchange_param
     CHARACTER(LEN=ip_snl), PRIVATE ::&
        ep_fName   = "ep.dat"   ,&
        cost_fName = "cost.dat" ,&
        grad_fName = "grad.dat" ,&
        ctl_fName  = "ctl.dat"  ,&
        bctl_fName = "b_ctl.dat",&
        obs_fName  = "obs.dat"  ,&
        dmt_fName  = "dmt.dat"  ,&
        ogap_fName = "obsgap.dat",&
        ctl_all_fName="ctl_all.dat",&
        ctl_bound_fName="ctl_bound.dat"
     CHARACTER(LEN=ip_snl), PRIVATE :: rt_dir     = "rt"!>runtime directory, temporary runtime data are saved in this directory
     CHARACTER(LEN=ip_snl), PRIVATE :: input_dir  = "." !>input directory, input data are read from this directory
     CHARACTER(LEN=ip_snl), PRIVATE :: output_dir = "." !>output directory, output data are saved in this directory
     CHARACTER(LEN=IP_ACTION_LEN)   :: &
        aa_solver_action,&! solver action
        aa_simul_action! simul action
     CHARACTER(LEN=ip_snl)          :: aa_solver_path = "nothing" !>solver path for extenal solver
     CHARACTER(LEN=ip_snl) :: restart_fileName = "rt_restart" !> restart file name for the solver
     CHARACTER(LEN=ip_snl) :: restart_candidate= "rt_restart_cand" !> candidate file for the restart
     CHARACTER(LEN=ip_snl) :: direct_fileName  = "rt_direct" !> direct solution file, used for the adjoint
     !solver control variables
     LOGICAL :: l_simul_diverged !Says if the simulation has diverged or not, to be used with solvers that support this feature
     LOGICAL :: l_restart_from_previous!restart th solver from the result of the previous iteration
     LOGICAL :: l_first_simul ! says if this is the first call to simulator
     LOGICAL :: l_run_from_ctl! says ifthe solver should run from ctl
     !some model parameters
     REAL(cp) :: r_mu
     REAL(cp) :: r_sigma
     REAL(cp) :: r_v0
     REAL(cp) :: r_omega
     
     !regularization weighting parameters
     LOGICAl  :: l_useGD !use Generalized diffusion projection?
     REAL(cp) :: r_wGD   !weighting parameter for the GD term
     REAL(cp) :: r_wb    !background weighting parameter
     REAL(cp) :: r_wGrad !weighting parameter for gradient regularization

     !informations on control parameters
     LOGICAl :: l_amplitude !>
     LOGICAl :: l_location  !>
     LOGICAl :: l_sigma     !>

     !observation parameters
     INTEGER  :: i_obs_level !> observation level
     INTEGER  :: i_nobs_x !> obs count in the space direction
     INTEGER  :: i_nobs_t !> obs count in the time direction
     REAL(cp) :: r_sigmaR
     
     !CS parameters
     REAL(cp) :: r_max_coef !> max value for randomly generated coefficients
     REAL(cp) :: r_nz_ratio !> ratio of nonzero coefficients for randomly andomly generated control vector
     REAL(cp) :: r_mes_fact !> multiplicative factor between the number of measurements and the nomber of nonzero (nb_mes = rl_mes_fact*nb_nz)
     REAL(cp) :: r_cs_reg   !> regularization parameter

     !control parameters
     INTEGER, PRIVATE  :: i_nctl=0 !> size of the control vector
     REAL(cp) :: r_cost    !> value of the cost function at ctl
     INTEGER  :: i_ctl_lev !>level of ctl when using wavelet model
     REAL(cp), DIMENSION(:), POINTER :: ra_ctl       => NULL()!> control vector
     REAL(cp), DIMENSION(:), POINTER :: ra_grad      => NULL()!> grad of the cost function at the control vector
     REAL(cp), DIMENSION(:), POINTER :: ra_b_ctl     => NULL()!> background control vector
     REAL(cp), DIMENSION(:), POINTER :: ra_sigma_ctl => NULL()!> standard deviation of errors in the b_ctl
     REAL(cp), DIMENSION(:), POINTER :: ra_Bm1       => NULL()!> covariance of errors in the b_ctl

     !checking parameters
     REAL(cp) :: r_nothing! use to avoid non used warning in some generic subroutines
     REAL(cp), DIMENSION(:), POINTER :: &
          ra_ctl_lb => NULL(),& !>lower bound of acceptable values for the control variable
          ra_ctl_ub => NULL()   !>upper bound of acceptable values for the control variable
     LOGICAl , DIMENSION(:), POINTER :: &
          la_check_ctl_lb => NULL(),& !>Check lower bound of acceptable values for the control variable
          la_check_ctl_ub => NULL()   !>Check upper bound of acceptable values for the control variable
  END TYPE exchange_param


  !> \brief User defined type for observations at runtime
  !<
  TYPE obs_structure
     CHARACTER(LEN=ip_snl) :: obs_fName, ogap_fName
     !> maximum number of observations, usefull when the totalnumber of observations
     !! to be used is less than the total number of observation in the file
     !<
     INTEGER, PRIVATE :: i_max_nobs = 0
     INTEGER, PRIVATE :: i_nb_dim = 0 !> number of dimensions for the problem
     INTEGER, PRIVATE :: i_nobs   = 0 !> \brief total number of observations
     !> \brief real coordinates
     !! this logical field says if real-type coordinates are presents.  Real coordinates are the coordinates in the physical domain
     !<
     LOGICAL, PRIVATE :: l_rcoord = .FALSE.
     !> \brief integer coordinates
     !! this logical field says if integer-type coordinates are presents. Integer coordinates are the indices in a vector. They are usefull when observations correspond to a subsampling of the state variable
     !<
     LOGICAL, PRIVATE :: l_icoord = .FALSE.
     !> \brief Allocation status of the integer coordinates array.
     !! this logical field says if there is a proper array allocated for the given obs_structure variable. For a time dependent problem, the location of observation can be the same for every observation time. In such case, only one array of coordinates can be allocated for all observation time in order to save memory space. The variable l_icoord_allocated is use to manage memory deallocation in this case.
     !<
     LOGICAL, PRIVATE :: l_icoord_allocated = .FALSE.
     !> \brief Allocation status of the real coordinates array. See l_icoord_allocated for details
     LOGICAL, PRIVATE :: l_rcoord_allocated = .FALSE.
     REAL(cp), DIMENSION(:), POINTER :: ra_obs    => NULL()!> observation data
     REAL(cp), DIMENSION(:), POINTER :: ra_sigma  => NULL()!> standard deviation of observation error
     REAL(cp), DIMENSION(:), POINTER :: ra_Rm1    => NULL()!> inverse covariance (diag matrix)
     REAL(cp), DIMENSION(:), POINTER :: ra_obsgap => NULL()!> obsgap, this is gap between obs and model output

     !wavelet related variables
     INTEGER :: i_obs_level = 0!> observation level, this variable changes the interpretation of integer coordinates
     INTEGER, DIMENSION(3) :: ia_M_vector = (/0, 0, 0/)!>wavelet grid at the coarsest scale (level =1)
     !> \brief Observation coordinates, indices in the discretization grid
     !! This array gives the indices of the observations in the full grid at observation level.
     !! It is to be differentiated from the indices in the adapted grid that must be computed at each time
     !<
     INTEGER, DIMENSION(:,:), POINTER :: ia_icoord => NULL()
     !> \brief Observation coordinates, real coordinates in the computation domain
     !<
     REAL(cp), DIMENSION(:,:), POINTER :: ra_rcoord => NULL()
  END TYPE obs_structure

  !> \brief Debug routines, used to print values of variables with a predefined comment
  !! The goal is to make it possible to activate or deactivate the printing with a global flag
  !<
  INTERFACE set_obs
     MODULE PROCEDURE set_obs_with_icoord
     MODULE PROCEDURE set_obs_data
  END INTERFACE
  
  !private functions and subroutines
  PRIVATE write_obs_info, read_obs_info, write_obs_coord, read_obs_coord

CONTAINS

  !
  !********************** Exchange parameter routines ************
  !
  
  !> \brief make file name according to the usage
  !! \param[in] td_ep, exchange parameter structure
  !! \param[in] id_dType data type (CTL_DATA, )
  !! \param[in] id_status file status (input, output, or runtime)
  !! \detail this function builds the appropriate file name(relative path and base name) giving the data type to be store in the file and its usage
  !<
  FUNCTION make_fileName(td_ep, id_dType, id_status)RESULT(ala_fName)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_dType, id_status
    !local variables
    CHARACTER(len=ip_snl) :: ala_fName, ala_dir, ala_prefix, ala_baseName
    
    SELECT CASE(id_dType)
      CASE (CTL_DATA)
        ala_baseName = td_ep%ctl_fName
      CASE (BCTL_DATA)
        ala_baseName = td_ep%bctl_fName
      CASE (ACTL_DATA)
        ala_baseName = 'a_'//TRIM(td_ep%ctl_fName)
      CASE (DCTL_DATA)
        ala_baseName = 'd_'//TRIM(td_ep%ctl_fName)
      CASE (TCTL_DATA)
        ala_baseName = 't_'//TRIM(td_ep%ctl_fName)
      CASE (CTL_BOUND_DATA)
        ala_baseName = td_ep%ctl_bound_fName
      CASE (CTL_ALL_DATA)
        ala_baseName = td_ep%ctl_all_fName
      CASE (OBS_DATA)
        ala_baseName = td_ep%obs_fName
      CASE (AOBS_DATA)
        ala_baseName = 'a_'//TRIM(td_ep%obs_fName)
      CASE (TOBS_DATA)
        ala_baseName = 't_'//TRIM(td_ep%obs_fName)
      CASE (DMT_DATA)
        ala_baseName = td_ep%dmt_fName
      CASE (ADMT_DATA)
        ala_baseName = 'a_'//TRIM(td_ep%dmt_fName)
      CASE (TDMT_DATA)
        ala_baseName = 't_'//TRIM(td_ep%dmt_fName)
      CASE (OGAP_DATA)
        ala_baseName = td_ep%ogap_fName
      CASE (EP_DATA)
        ala_baseName = td_ep%ep_fName
      CASE (COST_DATA)
        ala_baseName = td_ep%cost_fName
      CASE (GRAD_DATA)
        ala_baseName = td_ep%grad_fName
      CASE DEFAULT
        WRITE(*,*) 'In make_fileName; bad data type :', id_dType
        WRITE(*,*) '  Stopping the program ...'
        STOP
    END SELECT
    
    SELECT CASE(id_status)
      CASE (INPUT_FILE)
        ala_dir = td_ep%input_dir
        ala_prefix = '/'
      CASE (OUTPUT_FILE)
        ala_dir = td_ep%output_dir
        ala_prefix = '/'
      CASE (RTIME_FILE)
        ala_dir = './'
        ala_prefix = 'rt_'
      CASE (BASE_FILE)
        ala_dir = ''
        ala_prefix = ''
      CASE DEFAULT
        WRITE(*,*) 'In make_fileName; bad file status :', id_status
        WRITE(*,*) '  Stopping the program ...'
        STOP
    END SELECT
    ala_fName = TRIM(ala_dir)//TRIM(ala_prefix)//TRIM(ala_baseName)
  END FUNCTION make_fileName
  
  !> \brief get the size of the control vector
  !! \param[in] td_ep, exchange parameter structure
  !<
  FUNCTION get_ctlSize(td_ep) RESULT(il_nctl)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER :: il_nctl
    
    il_nctl = td_ep%i_nctl
  END FUNCTION get_ctlSize
  
  !> \brief set single file name in exchange parameter
  !! \param[in] td_ep, exchange parameter
  !! \param[in] ada_fName file name
  !! \param[in] id_dType data type (CTL_DATA, )
  !<
  SUBROUTINE set_fileName(td_ep, id_dType, ada_fName)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_dType
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    
    SELECT CASE(id_dType)
      CASE (CTL_DATA)
        td_ep%ctl_fName  = ADJUSTL(ada_fName)
      CASE (BCTL_DATA)
        td_ep%bctl_fName = ADJUSTL(ada_fName)
      CASE (CTL_BOUND_DATA)
        td_ep%ctl_bound_fName = ADJUSTL(ada_fName)
      CASE (CTL_ALL_DATA)
        td_ep%ctl_all_fName   = ADJUSTL(ada_fName)
      CASE (OBS_DATA)
        td_ep%obs_fName  = ADJUSTL(ada_fName)
      CASE (DMT_DATA)
        td_ep%dmt_fName  = ADJUSTL(ada_fName)
      CASE (OGAP_DATA)
        td_ep%ogap_fName = ADJUSTL(ada_fName)
      CASE (EP_DATA)
        td_ep%ep_fName   = ADJUSTL(ada_fName)
      CASE (COST_DATA)
        td_ep%cost_fName = ADJUSTL(ada_fName)
      CASE (GRAD_DATA)
        td_ep%grad_fName = ADJUSTL(ada_fName)
      CASE DEFAULT
        WRITE(*,*) 'In set_fileName; bad data type or no field defined :', id_dType
        WRITE(*,*) '  Stopping the program ...'
        STOP
    END SELECT
  END SUBROUTINE set_fileName
  
  !> \brief set the name of the data files
  !! \param[in] td_ep, exchange parameter
  !<
  SUBROUTINE set_data_fileNames(td_ep, ada_ctl_fName, ada_bctl_fName,&
                                ada_obs_fName, ada_dmt_fName, ada_ogap_fName&
  )
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    CHARACTER(LEN=*), INTENT(IN) :: ada_ctl_fName, ada_bctl_fName, ada_obs_fName,&
                                    ada_dmt_fName, ada_ogap_fName
    
    CALL set_fileName(td_ep, CTL_DATA , ada_ctl_fName)
    CALL set_fileName(td_ep, BCTL_DATA, ada_bctl_fName)
    CALL set_fileName(td_ep, OBS_DATA , ada_obs_fName)
    CALL set_fileName(td_ep, DMT_DATA , ada_dmt_fName)
    CALL set_fileName(td_ep, OGAP_DATA, ada_ogap_fName)
  END SUBROUTINE set_data_fileNames

  !> \brief set the data directories
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] ada_input_dir input directory
  !! \param[in] ada_output_dir output directory
  !! \detail empty path is replaced by local directory
  !<
  SUBROUTINE set_data_dir(td_ep, ada_input_dir, ada_output_dir)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    CHARACTER(LEN=*), INTENT(IN) :: ada_input_dir, ada_output_dir
    !local variables
    INTEGER :: il_sepPos, il_trimSize
    
    CALL debug('', 'Entering set_data_dir ***********************')
    !input dir
    il_trimSize = LEN_TRIM(ada_input_dir)
    il_sepPos   = INDEX(ada_input_dir, '/', BACK = .TRUE.)! Last occurence
    IF ( (il_sepPos > 0).AND.(il_sepPos == il_trimSize) )THEN !Rrailing separator
       td_ep%input_dir = ADJUSTL( ada_input_dir(:il_sepPos-1) )
    ELSE
       td_ep%input_dir = ADJUSTL( ada_input_dir )
    END IF
    IF (LEN_TRIM(td_ep%input_dir)==0) td_ep%input_dir = '.' !Replace empty string by working dir

    !output dir
    il_trimSize = LEN_TRIM(ada_output_dir)
    il_sepPos   = INDEX(ada_output_dir, '/', BACK = .TRUE.) !last occurence
    IF ( (il_sepPos > 0).AND.(il_sepPos == il_trimSize) )THEN !trailing separator
       td_ep%output_dir = ADJUSTL( ada_output_dir(:il_sepPos-1) )
    ELSE
       td_ep%output_dir = ADJUSTL( ada_output_dir )
    END IF
    IF (LEN_TRIM(td_ep%output_dir)==0)THEN !empty directory path
       td_ep%output_dir = '.'! replace empty string by working dir
    ELSE
       CALL SYSTEM('mkdir -p '//td_ep%output_dir) ! create the directory if it does not exist
    END IF
    
!!$    td_ep%input_dir  = 'input/'//ADJUSTL(ada_data_dir)
!!$    td_ep%output_dir = 'results/'//ADJUSTL(ada_data_dir)
    CALL debug(td_ep%input_dir, 'td_ep%input_dir = ')
    CALL debug(td_ep%output_dir, 'td_ep%output_dir = ')
    CALL debug('', 'Exiting set_data_dir  ***********************')
  END SUBROUTINE set_data_dir

  !> \brief get the input directory
  !! \param[in] td_ep, exchange parameter structure
  !<
  FUNCTION get_input_dir(td_ep) RESULT(ala_dir)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    CHARACTER(LEN=ip_snl) :: ala_dir
    
    ala_dir = td_ep%input_dir
  END FUNCTION get_input_dir

  !> \brief Returns the number of elements of the control vector that are out of bounds
  !! \param[in] td_ep, exchange parameter
  !<
  FUNCTION get_nb_outOfBound(td_ep) RESULT(il_nb_outOfBound)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER :: il_nb_outOfBound
    
    il_nb_outOfBound = COUNT(&
         ( td_ep%la_check_ctl_lb.AND.(td_ep%ra_b_ctl+td_ep%ra_ctl <= td_ep%ra_ctl_lb) ).OR.&
         ( td_ep%la_check_ctl_ub.AND.(td_ep%ra_b_ctl+td_ep%ra_ctl >= td_ep%ra_ctl_ub) )&
    )
  END FUNCTION get_nb_outOfBound
  
  !>resize the array variables, control parameters
  !! \param[in, out] td_ep exchange parameter
  !! \param[in] id_nctl size of the control vector
  !! \detail this procedure set the boolean parameters to .FALSE.
  !<
  SUBROUTINE set_ctlsize(td_ep, id_nctl)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_nctl
    !if the current size is different from the required size, reallocate
    IF(td_ep%i_nctl/=id_nctl)THEN
      !if currently allocated, deallocate
      IF(td_ep%i_nctl>0)THEN
        DEALLOCATE(td_ep%ra_ctl         , td_ep%ra_grad        ,&
                   td_ep%ra_b_ctl       , td_ep%ra_sigma_ctl   ,&
                   td_ep%ra_ctl_lb      , td_ep%ra_ctl_ub      ,&
                   td_ep%la_check_ctl_lb, td_ep%la_check_ctl_ub,&
                   td_ep%ra_Bm1&
        )
      END IF
      !if the required size is greater than zero, allocate
      IF(id_nctl > 0) THEN
        ALLOCATE(td_ep%ra_ctl(id_nctl)   , td_ep%ra_grad(id_nctl)        ,&
                 td_ep%ra_b_ctl(id_nctl) , td_ep%ra_sigma_ctl(id_nctl)   ,&
                 td_ep%ra_ctl_lb(id_nctl), td_ep%la_check_ctl_lb(id_nctl),&
                 td_ep%ra_ctl_ub(id_nctl), td_ep%la_check_ctl_ub(id_nctl),&
                 td_ep%ra_Bm1(id_nctl)&
        )
      END IF
    END IF
    !set the new size and set the fields to the default values
    td_ep%i_nctl = id_nctl
    CALL set_default_ctl_param(td_ep)
  END SUBROUTINE set_ctlsize
  
  SUBROUTINE set_default_ctl_param(td_ep)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    
    IF(td_ep%i_nctl>0)THEN
      td_ep%ra_ctl          = 0.0_cp
      td_ep%ra_grad         = -999.0_cp
      td_ep%ra_b_ctl        = 0.0_cp
      td_ep%la_check_ctl_lb = .FALSE.
      td_ep%la_check_ctl_ub = .FALSE.
      td_ep%ra_ctl_lb       = 0.0_cp
      td_ep%ra_ctl_ub       = 0.0_cp
      td_ep%ra_sigma_ctl    = 1.0_cp
    END IF
  END SUBROUTINE set_default_ctl_param
  
  !> \brief write ctl in the friendly-plot format
  !! \param[in] rda_data vector to be saved
  !<
  SUBROUTINE write_vector_for_plot(rda_data, ada_fName)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_data
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    !local variables
    INTEGER :: ibi, il_nb
    TYPE(dyn_rVector), DIMENSION(2) :: tla_save
    il_nb = SIZE(rda_data)
    tla_save(1) = REAL( (/(ibi, ibi=1,il_nb)/), cp )
    tla_save(2) = rda_data
    
    CALL save_trj( tla_save, TRIM( make_pFileName(ada_fName) ), ld_column = .TRUE. )
    CALL reset_drv_array( tla_save )
  END SUBROUTINE write_vector_for_plot
  
  !> \brief read exchange parameters between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter, contains the name of the file as input
  !!     and the read params as output
  !! \param[in] id_fileId file identifier of the data file
  !! \detail the file is supposed to be opened and the associated identifier store in the variable id_fileId;
  !<
  SUBROUTINE read_ep_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    REAL(KIND=cp):: rl_sigmaR
    REAL(KIND=cp):: rl_max_coef, rl_nz_ratio, rl_mes_fact, rl_cs_reg
    REAL(cp) :: rl_wGD, rl_wb, rl_wGrad !regularization weighting parameters
    LOGICAL :: ll_amplitude, ll_location, ll_sigma, ll_first_simul, ll_restart_from_previous, ll_run_from_ctl, ll_useGD
    INTEGER :: il_obs_level, il_nobs_x, il_nobs_t
    CHARACTER(LEN=ip_snl) :: cost_fName, grad_fName, ctl_fName, bctl_fName, obs_fName, dmt_fName,&
                             ogap_fName, ctl_all_fName, ctl_bound_fName, input_dir, output_dir

    CHARACTER(LEN=IP_ACTION_LEN)   :: ala_action
    CHARACTER(LEN=ip_snl)          :: ala_solver_path
    
    NAMELIST/NAM_info/ala_action,ala_solver_path,cost_fName,grad_fName,ctl_fName,bctl_fName,obs_fName,dmt_fName,&
                      ogap_fName,ctl_all_fName,ctl_bound_fName,input_dir,output_dir
        
    NAMELIST/NAM_general/&
      ll_amplitude,&
      ll_location ,&
      ll_sigma    ,&
      ll_first_simul          ,&
      ll_run_from_ctl         ,&
      ll_restart_from_previous

    NAMELIST/NAM_obs/&
      il_obs_level,&
      il_nobs_x   ,&
      il_nobs_t   ,&
      rl_sigmaR

    NAMELIST/NAM_regul/&
      ll_useGD,&
      rl_wGD  ,&
      rl_wb   ,&
      rl_wGrad

    NAMELIST/NAM_CS/&
      rl_max_coef,&
      rl_nz_ratio,&
      rl_mes_fact,&
      rl_cs_reg
    
    CALL read_ctl_size_internal(td_ep, id_fileId)
    !If one is going to read many blocs in the same file, it is recommended to rewind
    REWIND(id_fileId)
    READ(id_fileId, NAM_info)!reading the info block
    REWIND(id_fileId)
    READ(id_fileId, NAM_general)!reading the general block
    REWIND(id_fileId)
    READ(id_fileId, NAM_obs)!reading the obs block
    REWIND(id_fileId)
    READ(id_fileId, NAM_regul)!reading the regul block
    REWIND(id_fileId)
    READ(id_fileId, NAM_CS)!reading the CS block
    !reading other blocs
    CALL read_ctl_all_internal(td_ep, id_fileId)
    CALL read_cost_internal(td_ep, id_fileId)
    CALL read_grad_internal(td_ep, id_fileId)
    !assigning file name informations
    td_ep%aa_solver_action       = ala_action
    td_ep%aa_solver_path  = ala_solver_path
    td_ep%cost_fName      = cost_fName
    td_ep%grad_fName      = grad_fName
    td_ep%ctl_fName       = ctl_fName
    td_ep%bctl_fName      = bctl_fName
    td_ep%obs_fName       = obs_fName
    td_ep%dmt_fName       = dmt_fName
    td_ep%ogap_fName      = ogap_fName
    td_ep%ctl_all_fName   = ctl_all_fName
    td_ep%ctl_bound_fName = ctl_bound_fName
    td_ep%input_dir       = input_dir
    td_ep%output_dir      = output_dir
    !assigning general informations
    td_ep%l_amplitude = ll_amplitude
    td_ep%l_location  = ll_location
    td_ep%l_sigma     = ll_sigma
    td_ep%l_first_simul           = ll_first_simul
    td_ep%l_run_from_ctl          = ll_run_from_ctl
    td_ep%l_restart_from_previous = ll_restart_from_previous
    !observation parameters
    td_ep%i_obs_level = il_obs_level
    td_ep%i_nobs_x    = il_nobs_x
    td_ep%i_nobs_t    = il_nobs_t
    td_ep%r_sigmaR    = rl_sigmaR
    !compressive sensing informations
    td_ep%r_max_coef  = rl_max_coef
    td_ep%r_nz_ratio  = rl_nz_ratio
    td_ep%r_mes_fact  = rl_mes_fact
    td_ep%r_cs_reg    = rl_cs_reg    
    !regularization
    td_ep%l_useGD = ll_useGD
    td_ep%r_wGD   = rl_wGD
    td_ep%r_wb    = rl_wb
    td_ep%r_wGrad = rl_wGrad
  END SUBROUTINE read_ep_internal

  !> \brief write exchange parameters between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter, contains the name of the file as input
  !!  and the read params as output
  !! \param[in] id_fileId file identifier of the data file
  !! \detail the file is supposed to be opened and the associated identifier store in the variable id_fileId;
  !<
  SUBROUTINE write_ep_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    REAL(KIND=cp):: rl_sigmaR
    REAL(KIND=cp):: rl_max_coef, rl_nz_ratio, rl_mes_fact, rl_cs_reg!CS parameters
    REAL(cp) :: rl_wGD, rl_wb, rl_wGrad !regularization weighting parameters
    LOGICAL :: ll_amplitude, ll_location, ll_sigma, ll_first_simul, ll_restart_from_previous, ll_run_from_ctl, ll_useGD
    INTEGER :: il_obs_level, il_nobs_x, il_nobs_t
    CHARACTER(LEN=ip_snl) :: cost_fName, grad_fName, ctl_fName, bctl_fName, obs_fName, dmt_fName,&
                             ogap_fName, ctl_all_fName, ctl_bound_fName, input_dir, output_dir
                             
    CHARACTER(LEN=IP_ACTION_LEN)   :: ala_action
    CHARACTER(LEN=ip_snl)          :: ala_solver_path
    
    NAMELIST/NAM_info/ala_action,ala_solver_path,cost_fName,grad_fName,ctl_fName,bctl_fName,obs_fName,dmt_fName,&
                      ogap_fName,ctl_all_fName,ctl_bound_fName,input_dir,output_dir
        
    NAMELIST/NAM_general/&
      ll_amplitude,&
      ll_location ,&
      ll_sigma    ,&
      ll_first_simul          ,&
      ll_run_from_ctl         ,&
      ll_restart_from_previous

    NAMELIST/NAM_obs/&
      il_obs_level,&
      il_nobs_x   ,&
      il_nobs_t   ,&
      rl_sigmaR

    NAMELIST/NAM_regul/&
      ll_useGD,&
      rl_wGD  ,&
      rl_wb   ,&
      rl_wGrad

    NAMELIST/NAM_CS/&
      rl_max_coef,&
      rl_nz_ratio,&
      rl_mes_fact,&
      rl_cs_reg

    !assigning file name informations
    ala_action      = SD//TRIM(td_ep%aa_solver_action)//SD
    ala_solver_path = SD//TRIM(td_ep%aa_solver_path)//SD
    cost_fName      = SD//TRIM(td_ep%cost_fName)//SD
    grad_fName      = SD//TRIM(td_ep%grad_fName)//SD
    ctl_fName       = SD//TRIM(td_ep%ctl_fName)//SD
    bctl_fName      = SD//TRIM(td_ep%bctl_fName)//SD
    obs_fName       = SD//TRIM(td_ep%obs_fName)//SD
    dmt_fName       = SD//TRIM(td_ep%dmt_fName)//SD
    ogap_fName      = SD//TRIM(td_ep%ogap_fName)//SD
    ctl_all_fName   = SD//TRIM(td_ep%ctl_all_fName)//SD
    ctl_bound_fName = SD//TRIM(td_ep%ctl_bound_fName)//SD
    input_dir       = SD//TRIM(td_ep%input_dir)//SD
    output_dir      = SD//TRIM(td_ep%output_dir)//SD
    !assigning general informations
    ll_amplitude = td_ep%l_amplitude
    ll_location  = td_ep%l_location
    ll_sigma     = td_ep%l_sigma
    ll_first_simul           = td_ep%l_first_simul
    ll_run_from_ctl          = td_ep%l_run_from_ctl
    ll_restart_from_previous = td_ep%l_restart_from_previous
    !observation parameters
    il_obs_level = td_ep%i_obs_level
    il_nobs_x    = td_ep%i_nobs_x
    il_nobs_t    = td_ep%i_nobs_t
    rl_sigmaR    = td_ep%r_sigmaR
    !compressive sensing informations
    rl_max_coef  = td_ep%r_max_coef
    rl_nz_ratio  = td_ep%r_nz_ratio
    rl_mes_fact  = td_ep%r_mes_fact
    rl_cs_reg    = td_ep%r_cs_reg
    !regul parameters
    ll_useGD     = td_ep%l_useGD
    rl_wGD        = td_ep%r_wGD
    rl_wb        = td_ep%r_wb
    rl_wGrad     = td_ep%r_wGrad
    
    WRITE(id_fileId, NAM_info)!writing the info block
    WRITE(id_fileId, NAM_general)!writing the general block
    WRITE(id_fileId, NAM_obs)!writing the obs block
    WRITE(id_fileId, NAM_regul)!writing the regul block
    WRITE(id_fileId, NAM_CS)!writing the info block
    CALL write_ctl_all_internal(td_ep, id_fileId)
    CALL write_cost_internal(td_ep, id_fileId)
    CALL write_grad_internal(td_ep, id_fileId)
  END SUBROUTINE write_ep_internal

  !> \brief internal subroutine to read the simulation state
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !<
  SUBROUTINE read_simulation_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    LOGICAL :: ll_simul_diverged

    NAMELIST/NAM_simulation/ll_simul_diverged

    REWIND(id_fileId)
    READ(id_fileId, NAM_simulation)!reading the size block
    !assigning size
    td_ep%l_simul_diverged = ll_simul_diverged
  END SUBROUTINE read_simulation_internal
  
  !> \brief internal subroutine to read the ctl size, this subroutine allocates space for dynamic fields
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !<
  SUBROUTINE read_ctl_size_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    INTEGER :: il_nctl, il_ctl_lev
    
    NAMELIST/NAM_size/il_nctl,il_ctl_lev
    
    REWIND(id_fileId)
    READ(id_fileId, NAM_size)!reading the size block
    !assigning size
    CALL set_ctlsize(td_ep, il_nctl)
    td_ep%i_ctl_lev = il_ctl_lev
  END SUBROUTINE read_ctl_size_internal
  
  !>\brief internal subroutine to read the cost function between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE read_cost_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables   
    REAL(KIND=cp):: rl_cost
    
    NAMELIST/NAM_cost/rl_cost
    
    REWIND(id_fileId)    
    READ(id_fileId, NAM_cost)!reading the cost block
    td_ep%r_cost = rl_cost
  END SUBROUTINE read_cost_internal

  !>\brief internal subroutine to read the gradient of the cost function between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE read_grad_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables   
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_grad
    
    NAMELIST/NAM_grad/rla_grad
    
    rla_grad => td_ep%ra_grad
    REWIND(id_fileId)
    READ(id_fileId, NAM_grad)!reading the grad block
  END SUBROUTINE read_grad_internal
  
  !>\brief internal subroutine to read ctl data
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !! this routine set the background and zeroe the increment
  !<
  SUBROUTINE read_ctl_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables  
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_ctl
    
    NAMELIST/NAM_ctl/rla_ctl
    
    rla_ctl => td_ep%ra_b_ctl
    td_ep%ra_ctl = 0.0_cp
    
    REWIND(id_fileId)
    READ(id_fileId, NAM_ctl)!reading the ctl block
  END SUBROUTINE read_ctl_internal
  
  !>\brief internal subroutine to read ctl data (ctl increment or delta ctl)
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !! the true CTL is obtained by addind the background and the increment
  !<
  SUBROUTINE read_dctl_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables  
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_dctl
    
    NAMELIST/NAM_dctl/rla_dctl
    
    rla_dctl => td_ep%ra_ctl
    REWIND(id_fileId)
    READ(id_fileId, NAM_dctl)!reading the grad block
  END SUBROUTINE read_dctl_internal
  
  !>\brief internal subroutine to read backgroung ctl data and associated informations
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; the pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE read_bctl_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables  
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_b_ctl, rla_sigma_ctl
    
    NAMELIST/NAM_b_ctl/rla_b_ctl,rla_sigma_ctl
    
    rla_b_ctl     => td_ep%ra_b_ctl
    rla_sigma_ctl => td_ep%ra_sigma_ctl
    
    REWIND(id_fileId)
    READ(id_fileId, NAM_b_ctl)!reading the grad block
    
    td_ep%ra_Bm1         = 0.0_cp
    WHERE( td_ep%ra_sigma_ctl > 0.0_cp ) td_ep%ra_Bm1 = 1.0_cp/rla_sigma_ctl**2
  END SUBROUTINE read_bctl_internal
  
  !>\brief internal subroutine to read ctl bounds and associated informations
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE read_ctl_bound_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_ctl_lb, rla_ctl_ub
    LOGICAL, DIMENSION(:), POINTER :: lla_check_ctl_lb, lla_check_ctl_ub
    
    NAMELIST/NAM_ctl_bound/rla_ctl_lb,rla_ctl_ub,lla_check_ctl_lb,lla_check_ctl_ub
    
    rla_ctl_lb       => td_ep%ra_ctl_lb
    rla_ctl_ub       => td_ep%ra_ctl_ub
    lla_check_ctl_lb => td_ep%la_check_ctl_lb
    lla_check_ctl_ub => td_ep%la_check_ctl_ub
    READ(id_fileId, NAM_ctl_bound)!reading the block
  END SUBROUTINE read_ctl_bound_internal
  
  !>\brief internal subroutine to read all the ctl informations
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE read_ctl_all_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    
    CALL read_dctl_internal(td_ep, id_fileId)
    CALL read_bctl_internal(td_ep, id_fileId)
    CALL read_ctl_bound_internal(td_ep, id_fileId)
  END SUBROUTINE read_ctl_all_internal

  !> \brief internal routine to write the cost function between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE write_cost_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    REAL(KIND=cp):: rl_cost
    
    NAMELIST/NAM_cost/rl_cost
    
    rl_cost  =  td_ep%r_cost
    WRITE(id_fileId, NAM_cost)!writing the cost block
  END SUBROUTINE write_cost_internal

  !> \brief write the gradient of the cost function between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_status file status (input, output, or runtime)
  !<
  SUBROUTINE write_grad_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables    
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_grad
    
    NAMELIST/NAM_grad/rla_grad
    
    rla_grad => td_ep%ra_grad
    WRITE(id_fileId, NAM_grad)!writing the grad block
  END SUBROUTINE write_grad_internal
  
  !>\brief internal subroutine to write ctl data
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE write_ctl_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables  
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_ctl
    
    NAMELIST/NAM_ctl/rla_ctl
    ALLOCATE( rla_ctl(td_ep%i_nctl) )
    rla_ctl = td_ep%ra_ctl + td_ep%ra_b_ctl
    WRITE(id_fileId, NAM_ctl)!writing the grad block
    DEALLOCATE(rla_ctl)
  END SUBROUTINE write_ctl_internal
  
  !>\brief internal subroutine to write backgroung ctl data and associated informations
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE write_bctl_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables  
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_b_ctl, rla_sigma_ctl
    
    NAMELIST/NAM_b_ctl/rla_b_ctl,rla_sigma_ctl
    
    rla_b_ctl     => td_ep%ra_b_ctl
    rla_sigma_ctl => td_ep%ra_sigma_ctl
    WRITE(id_fileId, NAM_b_ctl)!reading the grad block
  END SUBROUTINE write_bctl_internal
  
  !>\brief internal subroutine to write the increment of ctl data
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE write_dctl_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables  
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_dctl
    
    NAMELIST/NAM_dctl/rla_dctl
    
    rla_dctl => td_ep%ra_ctl
    WRITE(id_fileId, NAM_dctl)!reading the grad block
  END SUBROUTINE write_dctl_internal
  
  !>\brief internal subroutine to write ctl bounds and associated informations
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE write_ctl_bound_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    !local variables
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_ctl_lb, rla_ctl_ub
    LOGICAL, DIMENSION(:), POINTER :: lla_check_ctl_lb, lla_check_ctl_ub
    
    NAMELIST/NAM_ctl_bound/rla_ctl_lb,rla_ctl_ub,lla_check_ctl_lb,lla_check_ctl_ub
    
    rla_ctl_lb       => td_ep%ra_ctl_lb
    rla_ctl_ub       => td_ep%ra_ctl_ub
    lla_check_ctl_lb => td_ep%la_check_ctl_lb
    lla_check_ctl_ub => td_ep%la_check_ctl_ub
    WRITE(id_fileId, NAM_ctl_bound)!writing the block
  END SUBROUTINE write_ctl_bound_internal
  
  !>\brief internal subroutine to write all the ctl informations
  !! \param[in, out] td_ep, exchange parameter
  !! \param[in] id_fileId file identifier of the data file
  !!\detail the file is supposed to be opened and the associated identifier store in the variable id_fileId; The pointer fields in td_ep are supposed to be associated and the allocatable fields allocated
  !<
  SUBROUTINE write_ctl_all_internal(td_ep, id_fileId)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_fileId
    
    CALL write_dctl_internal(td_ep, id_fileId)
    CALL write_bctl_internal(td_ep, id_fileId)
    CALL write_ctl_bound_internal(td_ep, id_fileId)
  END SUBROUTINE write_ctl_all_internal
  
  !> \brief read the ctl size from the given file and allocates space for dynamic fields
  !! \param[in] td_ep, exchange parameter structure
  !! \param[in] ada_fName file name
  !<
  SUBROUTINE read_ctl_size(td_ep, ada_fName)
    INTEGER, PARAMETER:: ip_numnam = 67
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    CHARACTER(LEN=ip_snl), INTENT(IN)   :: ada_fName
    
    OPEN(ip_numnam, FILE=ada_fName, FORM=FILE_FORMATTED, STATUS=FILE_OLD)
    CALL read_ctl_size_internal(td_ep, ip_numnam)
    CLOSE(ip_numnam)
  END SUBROUTINE read_ctl_size
  
  !> \brief read exchange parameter data to file
  !! \param[in] td_ep, exchange parameter structure
  !! \param[in] id_dType data type (CTL_DATA, )
  !! \param[in] id_status file status (input, or runtime)
  !! \detail the status information is used to choose the input directory
  !<
  SUBROUTINE read_ep_data(td_ep, id_dType, id_status)
    INTEGER, PARAMETER:: ip_numnam = 67
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    INTEGER, INTENT(IN) :: id_dType, id_status
    !local variables
    CHARACTER(LEN=ip_snl) :: ala_fName
    
    ala_fName = make_fileName(td_ep, id_dType, id_status)
    OPEN(ip_numnam, FILE=ala_fName, FORM=FILE_FORMATTED, STATUS=FILE_OLD)
    !processing simulation state when needed
    SELECT CASE(id_dType)
      CASE(EP_DATA, COST_DATA, GRAD_DATA)
        CALL read_simulation_internal(td_ep, ip_numnam)
      CASE DEFAULT
        !nothing
    END SELECT
    SELECT CASE(id_dType)
      CASE (CTL_DATA, ACTL_DATA, TCTL_DATA)
        CALL read_ctl_internal(td_ep, ip_numnam)
      CASE (BCTL_DATA)
        CALL read_bctl_internal(td_ep, ip_numnam)
      CASE (DCTL_DATA)
        CALL read_dctl_internal(td_ep, ip_numnam)
      CASE (CTL_BOUND_DATA)
        CALL read_ctl_bound_internal(td_ep, ip_numnam)
      CASE (CTL_ALL_DATA)
        CALL read_ctl_internal(td_ep, ip_numnam)
      CASE (EP_DATA)
        CALL read_ep_internal(td_ep, ip_numnam)
      CASE (COST_DATA)
        CALL read_cost_internal(td_ep, ip_numnam)
      CASE (GRAD_DATA)
        CALL read_grad_internal(td_ep, ip_numnam)
      CASE DEFAULT
        WRITE(*,*) 'In read_ep_data; bad data type :', id_dType
        WRITE(*,*) '  Stopping the program ...'
        STOP
    END SELECT
    CLOSE(ip_numnam)
  END SUBROUTINE read_ep_data
  
  !> \brief write exchange parameter data to file
  !! \param[in] td_ep, exchange parameter structure
  !! \param[in] id_dType data type (CTL_DATA, )
  !! \param[in] id_status file status (output, or runtime)
  !! \param[in] ada_text text description of the action that created the information to be saved
  !! \detail the status information is used to choose the output directory
  !! the size of the control vector is automatically saved
  !<
  SUBROUTINE write_ep_data(td_ep, id_dType, id_status, ada_text)
    INTEGER, PARAMETER:: ip_numnam = 68
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER, INTENT(IN) :: id_dType, id_status
    CHARACTER(LEN=*), INTENT(IN) :: ada_text
    !local variables
    INTEGER :: il_nctl, il_ctl_lev
    LOGICAL :: ll_simul_diverged
    CHARACTER(LEN=ip_fnl) :: ala_history, ala_fName
    REAL(cp), DIMENSION(:), POINTER:: rla_plot_data
    
    NAMELIST/NAM_size/il_nctl,il_ctl_lev
    NAMELIST/NAM_simulation/ll_simul_diverged
    NAMELIST/NAM_history/ala_history
    
    !assigning the size
    il_nctl           = td_ep%i_nctl
    il_ctl_lev        = td_ep%i_ctl_lev
    ll_simul_diverged = td_ep%l_simul_diverged
    !initializing dynamic space
    rla_plot_data => NULL()
    !initializing history
    ala_history = make_history(ada_text)
    
    ala_fName = make_fileName(td_ep, id_dType, id_status)
    OPEN(ip_numnam, FILE=ala_fName, FORM=FILE_FORMATTED, STATUS=FILE_REPLACE)
    WRITE(ip_numnam, NAM_size)!writing the size block
    WRITE(ip_numnam, NAM_history)! writing the history block
    !processing simulation state when needed
    SELECT CASE(id_dType)
      CASE(EP_DATA, COST_DATA, GRAD_DATA)
        WRITE(ip_numnam, NAM_simulation)!writing the size block !CALL read_simulation_internal(td_ep, id_fileId)
      CASE DEFAULT
        !nothing
    END SELECT
    SELECT CASE(id_dType)
      CASE (CTL_DATA, ACTL_DATA, TCTL_DATA)
        CALL write_ctl_internal(td_ep, ip_numnam)
        ALLOCATE( rla_plot_data(td_ep%i_nctl) )
        rla_plot_data = td_ep%ra_ctl + td_ep%ra_b_ctl
      CASE (BCTL_DATA)
        CALL write_bctl_internal(td_ep, ip_numnam)
        rla_plot_data => td_ep%ra_b_ctl
      CASE (DCTL_DATA)
        CALL write_dctl_internal(td_ep, ip_numnam)
        rla_plot_data => td_ep%ra_ctl
      CASE (CTL_BOUND_DATA)
        CALL write_ctl_bound_internal(td_ep, ip_numnam)
      CASE (CTL_ALL_DATA)
        CALL write_ctl_all_internal(td_ep, ip_numnam)
      CASE (EP_DATA)
        CALL write_ep_internal(td_ep, ip_numnam)
      CASE (COST_DATA)
        CALL write_cost_internal(td_ep, ip_numnam)
      CASE (GRAD_DATA)
        CALL write_grad_internal(td_ep, ip_numnam)
        rla_plot_data => td_ep%ra_grad
      CASE DEFAULT
        WRITE(*,*) 'In write_ep_data; bad data type or no adequate routine :', id_dType
        WRITE(*,*) '  Stopping the program ...'
        STOP
    END SELECT
    CLOSE(ip_numnam)
    
    IF( ASSOCIATED(rla_plot_data) )THEN
      CALL write_vector_for_plot(rla_plot_data, ala_fName)
      SELECT CASE(id_dType)
        CASE (CTL_DATA, ACTL_DATA)
          DEALLOCATE( rla_plot_data )
        CASE DEFAULT
          !nothing
      END SELECT
    END IF
    
  END SUBROUTINE write_ep_data

  !> \brief Print the control vector and its bounds
  !! \param[in] td_ep, exchange parameter
  !<
  SUBROUTINE print_ctl_bound(td_ep)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    INTEGER :: ibi
    
    WRITE(*,*)"print_ctl_bound: control vector and its bounds"
    WRITE(*,*)"  idx left_bound control_val right_bound"
    WRITE(*,*)"--------------------------------------------"
    DO ibi = 1, SIZE(td_ep%ra_ctl)
       WRITE(*, FMT=IFORMAT, ADVANCE='NO') ibi
       IF( td_ep%la_check_ctl_lb(ibi) )THEN
          WRITE(*, FMT=RFORMAT, ADVANCE='NO') td_ep%ra_ctl_lb(ibi)
       ELSE
          WRITE(*, FMT=AFORMAT, ADVANCE='NO') '     -      '
       END IF
       WRITE(*, FMT=RFORMAT, ADVANCE='NO') td_ep%ra_b_ctl(ibi) + td_ep%ra_ctl(ibi)
       IF( td_ep%la_check_ctl_ub(ibi) )THEN
          WRITE(*, FMT=RFORMAT) td_ep%ra_ctl_ub(ibi)
       ELSE
          WRITE(*, FMT=AFORMAT) '     -      '
       END IF
    END DO
    WRITE(*,*)"--------------------------------------------"
  END SUBROUTINE print_ctl_bound
  
  !>\brief print exchange parameters for diagnostics
  SUBROUTINE print_ep(td_ep)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    CHARACTER(LEN=80)   :: array_rformat
    array_rformat = "(A,"//TRIM( NUM2STR(td_ep%i_nctl) )//RFORMAT//")"
    
    WRITE(*,                 *) 'com_tools::print_ep : exchange_param-----------------------'
    CALL print_var(td_ep%aa_solver_action     , '  Action to be taken (action)    = ')
    CALL print_var(td_ep%aa_solver_path, '  Path to the external solver    = ')
    CALL print_var(td_ep%input_dir     , '  Input directory .............. = ')
    CALL print_var(td_ep%output_dir    , '  Output directory ............  = ')
    CALL print_var(td_ep%dmt_fName     , '  Direct model output file name. = ')
    CALL print_var(td_ep%obs_fName     , '  Observation file name......... = ')
    CALL print_var(td_ep%ogap_fName    , '  Obsgap file Name ............. = ')
    CALL print_var(td_ep%ctl_fName     , '  CTL file Name ................ = ')
    CALL print_var(td_ep%bctl_fName    , '  background ctl file name...... = ')
    CALL print_var(td_ep%r_mu          , '  Diffusion coefficient (mu)     = ')
    CALL print_var(td_ep%r_sigma       , '  Bell shape sigma      (sigma)  = ')
    CALL print_var(td_ep%r_v0          , '  Vvelocity parameter    (v0)    = ')
    CALL print_var(td_ep%r_omega       , '  Velocity oscillation  (omega)  = ')
    CALL print_var(td_ep%l_amplitude   , '  Bell shape amplitude (amplitu) = ')
    CALL print_var(td_ep%l_location    , '  Bell shape location (location) = ')
    CALL print_var(td_ep%l_sigma       , '  B. shape sigma control?        = ')
    CALL print_var(td_ep%i_obs_level   , '  Observation level              = ')
    CALL print_var(td_ep%i_nobs_x      , '  Obs count along x direction    = ')
    CALL print_var(td_ep%i_nobs_t      , '  Obs count along time direction = ')
    CALL print_var(td_ep%r_sigmaR      , '  Obs standard deviation(sigmaR) = ')
    CALL print_var(td_ep%i_nctl        , '  Size of the control vector     = ')
    CALL print_var(td_ep%r_cost        , '  Value of the cost function     = ')
    CALL print_var(td_ep%r_max_coef    , '  max value for rand coef        = ')
    CALL print_var(td_ep%r_nz_ratio    , '  ratio of nonzero coef          = ')
    CALL print_var(td_ep%r_mes_fact    , '  mult fact for measurements     = ')
    CALL print_var(td_ep%r_cs_reg      , '  regularization parameter       = ')    
    CALL print_var(td_ep%ra_ctl        , '  Control vector           (ctl) = ')
    CALL print_var(td_ep%ra_grad       , '  Gradient of the cost fnc(grad) = ')
    CALL print_var(td_ep%ra_b_ctl      , '  Background of C.vector (b_ctl) = ')
    CALL print_var(td_ep%ra_sigma_ctl  , '  ctl STD            (sigma_ctl) = ')
    
    
    CALL print_var(td_ep%l_first_simul , ' First simulation?              = ')
    CALL print_var(td_ep%l_run_from_ctl ,' Run from CTL?                  = ')
    CALL print_var(td_ep%l_restart_from_previous , ' Restart from previous simulation?              = ')
    CALL print_var(td_ep%l_simul_diverged , ' Did the simulation diverged?              = ')
  END SUBROUTINE print_ep
  
  !dddd
  !********************************** observation !!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  
  !> \brief get the size of the control vector
  !! \param[in] td_obs, obstructure structure
  !<
  FUNCTION get_obsSize(td_obs) RESULT(il_nobs)
    TYPE(obs_structure), INTENT(IN) :: td_obs
    INTEGER :: il_nobs
    
    il_nobs = td_obs%i_nobs
  END FUNCTION get_obsSize
  
  !> \brief set observation data with integer coordinates
  !! \param[in,out] td_obs, obstructure structure
  !! \param[in] ada_fName observation file name
  !<
  SUBROUTINE set_obs_fName(td_obs, ada_fName)
    TYPE(obs_structure), INTENT(INOUT) :: td_obs
    CHARACTER(len=*), INTENT(IN) :: ada_fName
    !local variables
    
    td_obs%obs_fName = ada_fName
  END SUBROUTINE set_obs_fName
  
  !> \brief set observation data assuming that the coordinates are already set
  !! \param[in,out] td_obs, obstructure structure
  !! \param[in] rda_data observation data
  !<
  SUBROUTINE set_obs_data(td_obs, rda_data)
    TYPE(obs_structure), INTENT(INOUT) :: td_obs
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_data
    
    td_obs%ra_obs = rda_data
  END SUBROUTINE set_obs_data
  
  !> \brief set observation data with integer coordinates
  !! \param[in,out] td_obs, obstructure structure
  !! \param[in] rda_data observation data
  !! \param[in] ida_coord coordinates
  !<
  SUBROUTINE set_obs_with_icoord(td_obs, rda_data, ida_coord)
    TYPE(obs_structure), INTENT(INOUT) :: td_obs
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_data
    INTEGER , DIMENSION(:, :), INTENT(IN) :: ida_coord
    !local variables
    td_obs%ra_obs = rda_data
    td_obs%ia_icoord = ida_coord
  END SUBROUTINE set_obs_with_icoord
  
  SUBROUTINE set_default_obs(td_os)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    
    IF( (td_os%i_nobs>0).AND.(td_os%i_nb_dim>0) )THEN
      td_os%ra_obs    = 0.0_cp
      td_os%ra_sigma  = 1.0_cp
      td_os%ra_Rm1    = 1.0_cp
      td_os%ra_obsgap = 0.0_cp
      
      IF(td_os%l_icoord) td_os%ia_icoord = -1
      IF(td_os%l_rcoord ) td_os%ra_rcoord = -1.0_cp
    END IF
  END SUBROUTINE set_default_obs
  
  !> \brief Allocates space for observation
  !! \param[in] td_os, observation structure
  !! \param[in] id_nobs total number of observations
  !! \param[in] id_coord_ndim number of dimension (for coordinates)
  !! \param[in] ld_icoord says if integer coordinates are presents
  !! \param[in] ld_rcoord says if real coordinates are presents
  !<
  SUBROUTINE set_obsSize(td_os, id_nobs, id_coord_ndim, ld_icoord, ld_rcoord)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    INTEGER, INTENT(IN) :: id_nobs, id_coord_ndim
    LOGICAL, INTENT(IN) :: ld_icoord, ld_rcoord

    !if the current size or dimensionality are different from the required ones, reallocate
    IF( (td_os%i_nobs /= id_nobs).OR.(td_os%i_nb_dim /= id_coord_ndim).OR.&
        (td_os%l_icoord .NEQV. ld_icoord).OR.(td_os%l_rcoord .NEQV. ld_rcoord) )THEN
      !if the current size and dimensionality are nonzero, then deallocate
      IF( (td_os%i_nobs>0).AND.(td_os%i_nb_dim>0) )THEN
        DEALLOCATE(td_os%ra_obs, td_os%ra_sigma, td_os%ra_Rm1, td_os%ra_obsgap)
        
        IF(td_os%l_rcoord)DEALLOCATE(td_os%ra_rcoord)
        IF(td_os%l_icoord )DEALLOCATE(td_os%ia_icoord)
      END IF
      !if the required size and dimensionality are nonzero, then allocate
      IF( (id_nobs>0).AND.(id_coord_ndim>0) )THEN
        ALLOCATE( td_os%ra_obs(id_nobs)  , td_os%ra_obsgap(id_nobs),&
                  td_os%ra_sigma(id_nobs), td_os%ra_Rm1(id_nobs)    &
        )
        
        IF(ld_icoord)  ALLOCATE( td_os%ia_icoord (id_coord_ndim, id_nobs) )
        IF(ld_rcoord) ALLOCATE( td_os%ra_rcoord(id_coord_ndim, id_nobs) )
        td_os%i_nobs   = id_nobs
        td_os%i_nb_dim = id_coord_ndim
        td_os%l_rcoord = ld_rcoord
        td_os%l_icoord = ld_icoord
      END IF
    END IF
    !CALL set_default_obs(td_os)
  END SUBROUTINE set_obsSize

  !> \brief read observations coordinates from file
  !! \param[in] td_os, observation structure
  !! \param[in] id_fileId file identifier, that has been obtaine by call to OPEN
  !!  td_os contains the name of the file and the dimension (type) of the problem as input
  !!  and the read params as output. This subroutine must be called after a call to read_obs_info
  !!  this subroutine is used by read_obs and read_obsgap
  !<
  SUBROUTINE read_obs_coord(td_os, id_fileId)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    INTEGER , INTENT(IN) :: id_fileId
    REAL(cp), DIMENSION(:,:), POINTER :: rla_real_coord
    INTEGER , DIMENSION(:,:), POINTER :: ila_int_coord

    NAMELIST/NAM_real_coord/rla_real_coord
    NAMELIST/NAM_int_coord/ila_int_coord

    IF( (.NOT.(td_os%l_rcoord.OR.td_os%l_icoord)).OR.(td_os%i_nb_dim==0) ) THEN
       WRITE(*,*) 'In read_obs_coord: no coordinate or dimensions; check the observation file'
       CALL print_var(td_os%l_rcoord, '  td_os%l_rcoord = ')
       CALL print_var(td_os%l_icoord , '  td_os%l_icoord  = ')
       CALL print_var(td_os%i_nb_dim    , '  td_os%i_nb_dim     = ')
       WRITE(*,*) '  Stopping the program ...'
       STOP
    END IF

    !real coordinates
    IF(td_os%l_rcoord)THEN
       REWIND(id_fileId)
       rla_real_coord => td_os%ra_rcoord
       READ(id_fileId, NAM_real_coord)!reading real coordinate block
    END IF

    !integer coordinates
    IF(td_os%l_icoord)THEN
       REWIND(id_fileId)
       ila_int_coord => td_os%ia_icoord
       READ(id_fileId, NAM_int_coord)!reading integer coordinate block
    END IF
  END SUBROUTINE read_obs_coord
  
  !> \brief read observations informations from file
  !! \param[inout] td_os, observation structure
  !! \param[in] id_fileId file identifier, that has been obtained by a call to OPEN
  !!  the file must already be opened and the identifier passed to this routine.
  !!  This subroutine is used by read_obs and read_obsgap
  !<
  SUBROUTINE read_obs_info(td_os, id_fileId)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    INTEGER, INTENT(IN) :: id_fileId
    INTEGER :: il_max_nobs, il_nobs, il_nb_dim, il_obs_level
    LOGICAL :: ll_rcoord, ll_icoord
    INTEGER, DIMENSION(3) :: ila_M_vector

    NAMELIST/NAM_info/&
         il_max_nobs  ,&
         il_nobs      ,&
         il_nb_dim    ,&
         ll_rcoord,&
         ll_icoord ,&
         ila_M_vector ,&
         il_obs_level
    
    REWIND(id_fileId)
    READ(id_fileId, NAM_info)!reading the information block
    CALL set_obsSize(td_os, il_nobs, il_nb_dim, ll_icoord, ll_rcoord)
    td_os%i_max_nobs   = il_max_nobs
    td_os%i_obs_level  = il_obs_level
    td_os%ia_M_vector  = ila_M_vector
  END SUBROUTINE read_obs_info
  
  !> \brief read observations from file
  !! \param[in, out] td_os, observation structure, 
  !! contains the name of the file and the dimension (type) of the problem as input and the read params as output
  !<
  SUBROUTINE read_obs(td_os)
    INTEGER, PARAMETER :: ip_numnam = 69
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_obs_data, rla_obs_sigma

    NAMELIST/NAM_data/rla_obs_data, rla_obs_sigma
    
    
    OPEN(ip_numnam, FILE=td_os%obs_fName, FORM=FILE_FORMATTED, STATUS=FILE_OLD)
    CALL read_obs_info(td_os, ip_numnam)
    ALLOCATE( rla_obs_data(td_os%i_max_nobs), rla_obs_sigma(td_os%i_max_nobs) )
    rla_obs_data  => td_os%ra_obs
    rla_obs_sigma => td_os%ra_sigma
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_data)!reading the data block
    td_os%ra_Rm1 = 0.0_cp
    WHERE( rla_obs_sigma > 0.0_cp ) td_os%ra_Rm1 = 1/rla_obs_sigma**2
    !reading coordinates
    CALL read_obs_coord(td_os, ip_numnam)
    !WRITE(*,*) 'In read_obs : td_os%ra_times = ', td_os%ra_times
    CLOSE(ip_numnam)
    !WRITE(*,*) 'In read_obs: end of reading'
  END SUBROUTINE read_obs
  
  !> \brief read obsgap from file
  !! \param[in, out] td_os, observation structure, 
  !! contains the name of the file and the dimension (type) of the problem as input
  !! and the read params as output
  !<
  SUBROUTINE read_obsgap(td_os)
    INTEGER, PARAMETER :: ip_numnam = 69
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_obsgap, rla_Rm1
    NAMELIST/NAM_data/rla_obsgap, rla_Rm1   
    
    OPEN(ip_numnam, FILE=td_os%ogap_fName, FORM=FILE_FORMATTED, STATUS=FILE_OLD)
    CALL read_obs_info(td_os, ip_numnam)
    rla_obsgap => td_os%ra_obsgap
    rla_Rm1    => td_os%ra_Rm1
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_data)!reading the data block
    !reading coordinates
    CALL read_obs_coord(td_os, ip_numnam)
    !closing the file
    CLOSE(ip_numnam)
    !WRITE(*,*) 'In read_obsgap: td_os%ra_obsgap = ', td_os%ra_obsgap
    !WRITE(*,*) 'In read_obsgap: td_os%ra_Rm1    = ', td_os%ra_Rm1
  END SUBROUTINE read_obsgap
  
  !> \brief write observations coordinates to file
  !! \param[in] td_os, observation structure
  !! \param[in] id_fileId file identifier, that has been obtaine by call to OPEN
  !! the file must already be opened and the identifier passed to this routine
  !!  this subroutine is used by write_obs and write_obsgap
  !<
  SUBROUTINE write_obs_coord(td_os, id_fileId)
    TYPE(obs_structure), INTENT(IN) :: td_os
    INTEGER, INTENT(IN) :: id_fileId
    REAL(cp), DIMENSION(:,:), POINTER :: rla_real_coord
    INTEGER , DIMENSION(:,:), POINTER :: ila_int_coord

    NAMELIST/NAM_real_coord/rla_real_coord
    NAMELIST/NAM_int_coord/ila_int_coord

    IF( (.NOT.(td_os%l_rcoord.OR.td_os%l_icoord)).OR.(td_os%i_nb_dim==0) ) THEN
       WRITE(*,*) 'In write_obs_coord: no coordinate or dimensions or no observation'
       CALL print_var(td_os%l_rcoord, '  td_os%l_rcoord = ')
       CALL print_var(td_os%l_icoord , '  td_os%l_icoord  = ')
       CALL print_var(td_os%i_nb_dim    , '  td_os%i_nb_dim     = ')
       CALL print_var('',  '  Stopping the program ...')
       STOP
    END IF

    !real coordinates
    IF(td_os%l_rcoord)THEN
       IF( ALL( SHAPE(td_os%ra_rcoord)==(/td_os%i_nb_dim, td_os%i_nobs/) ) )THEN
          rla_real_coord => td_os%ra_rcoord
          WRITE(id_fileId, NAM_real_coord)!reading real coordinate block
       ELSE
          CALL print_var('', 'In write_obs_coord: non conformant real coordinates')
          CALL print_var(SHAPE(td_os%ia_icoord), '  SHAPE(td_os%ia_icoord) = ')
          CALL print_var((/td_os%i_nb_dim, td_os%i_nobs/), '  (/td_os%i_nb_dim, td_os%i_nobs/) =')
          STOP
       END IF
    END IF

    !integer coordinates
    IF(td_os%l_icoord)THEN
       IF( ALL( SHAPE(td_os%ia_icoord)==(/td_os%i_nb_dim, td_os%i_nobs/) ) )THEN
          ila_int_coord => td_os%ia_icoord
          WRITE(id_fileId, NAM_int_coord)!reading real coordinate block
       ELSE
          CALL print_var('', 'In write_obs_coord: non conformant integer coordinates')
          CALL print_var(SHAPE(td_os%ia_icoord), '  SHAPE(td_os%ia_icoord) = ')
          CALL print_var((/td_os%i_nb_dim, td_os%i_nobs/), '  (/td_os%i_nb_dim, td_os%i_nobs/) =')
          STOP
       END IF
    END IF
    
  END SUBROUTINE write_obs_coord
  
  !> \brief write observations informations to file
  !! \param[in] td_os, observation structure
  !! \param[in] id_fileId file identifier, that has been obtained by a call to OPEN
  !!  the file must already be opened and the identifier passed to this routine.
  !!  This subroutine is used by write_obs and write_obsgap
  !<
  SUBROUTINE write_obs_info(td_os, id_fileId)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    INTEGER, INTENT(IN) :: id_fileId
    INTEGER :: il_max_nobs, il_nobs, il_nb_dim, il_obs_level
    LOGICAL :: ll_rcoord, ll_icoord
    INTEGER, DIMENSION(3) :: ila_M_vector
    INTEGER :: il_ndim_real, il_ndim_int

    NAMELIST/NAM_info/&
         il_max_nobs ,&
         il_nobs     ,&
         il_nb_dim   ,&
         ll_rcoord,&
         ll_icoord ,&
         ila_M_vector,&
         il_obs_level

    IF(td_os%l_rcoord) THEN
       il_ndim_real = SIZE(td_os%ra_rcoord, 1)
       !checking conformance with data
       IF(SIZE(td_os%ra_rcoord, 2)/=td_os%i_nobs)THEN
          CALL print_var('write_obs_info: Non conformance between real coord array and data array','')
          CALL print_var(td_os%i_nobs, 'The number of data is....: ')
          CALL print_var(il_ndim_real, 'There are coordinates for: ')
          STOP
       END IF
    ELSE
       il_ndim_real = 0
    END IF

    IF(td_os%l_icoord) THEN
       il_ndim_int = SIZE(td_os%ia_icoord, 1)
       !CALL print_var(SHAPE(td_os%ia_icoord), 'write_obs_info: SHAPE(td_os%ia_icoord) = ')
       !checking conformance with data
       IF(SIZE(td_os%ia_icoord, 2)/=td_os%i_nobs)THEN
          CALL print_var('write_obs_info: Non conformance between int coord array and data array','')
          CALL print_var(td_os%i_nobs, 'The number of data is....: ')
          CALL print_var(il_ndim_int , 'There are coordinates for: ')
          STOP
       END IF
    ELSE
       il_ndim_int = 0
    END IF
    !checking conformance of coordinates arrays
    IF( ( (il_ndim_real==il_ndim_int).AND.(il_ndim_real/=0)             ).OR.&! both equal and different from zero
        ( (il_ndim_real/=il_ndim_int).AND.(il_ndim_real*il_ndim_int==0) )&!different and one equal to zero
    )THEN
       td_os%i_nb_dim = MAX(il_ndim_real,il_ndim_int)
    ELSE
       CALL print_var('write_obs_info: non conformance between int and real coord arrays','')
       CALL print_var(il_ndim_real, ' The number of dims in real coord is: ')
       CALL print_var(il_ndim_int , ' The number of dims in int  coord is: ')
       STOP       
    END IF

    il_nb_dim    = td_os%i_nb_dim
    il_nobs      = td_os%i_nobs
    il_max_nobs  = td_os%i_nobs
    il_nb_dim    = td_os%i_nb_dim
    ll_rcoord    = td_os%l_rcoord
    ll_icoord    = td_os%l_icoord
    il_obs_level = td_os%i_obs_level
    ila_M_vector = td_os%ia_M_vector

    WRITE(id_fileId, NAM_info)!writing the information block
  END SUBROUTINE write_obs_info
  
  !> \brief write observations in the friendly-plot format
  !! \param[in] td_os, observation structure
  !<
  SUBROUTINE write_obs_for_plot(td_os)
    INTEGER, PARAMETER :: ip_numnam = 79
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    TYPE(dyn_rVector), DIMENSION(2) :: tla_save
    
    IF(td_os%l_icoord)THEN
      tla_save(1) = REAL(td_os%ia_icoord(1, :), cp)
    ELSE
      tla_save(1) = td_os%ra_rcoord(1, :)
    END IF
    tla_save(2) = td_os%ra_obs
    
    CALL save_trj( tla_save, TRIM( make_pFileName(td_os%obs_fName) ), ld_column = .TRUE. )
    CALL reset_drv_array( tla_save )
  END SUBROUTINE write_obs_for_plot
  
  !> \brief write observations to file
  !! \param[in] td_os, observation structure
  !<
  SUBROUTINE write_obs(td_os)
    INTEGER, PARAMETER :: ip_numnam = 69
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_obs_data, rla_obs_sigma

    NAMELIST/NAM_data/rla_obs_data,rla_obs_sigma
    OPEN(ip_numnam, FILE=td_os%obs_fName, FORM=FILE_FORMATTED, STATUS='REPLACE')
    td_os%i_nobs  = SIZE(td_os%ra_obs)!important
    CALL write_obs_info(td_os, ip_numnam)
    rla_obs_data  => td_os%ra_obs
    rla_obs_sigma => td_os%ra_sigma
    WRITE(ip_numnam, NAM_data)!writing the data block
    !writing coordinates
    CALL write_obs_coord(td_os, ip_numnam)
    CLOSE(ip_numnam)
    !writing obs to the friendly plotting format
    CALL write_obs_for_plot(td_os)
  END SUBROUTINE write_obs
  
  !> \brief write observations to file
  !! \param[in] td_os, observation structure
  !<
  SUBROUTINE write_obsgap(td_os)
    INTEGER, PARAMETER :: ip_numnam = 69
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    REAL(KIND=cp), DIMENSION(:), POINTER :: rla_obsgap, rla_Rm1

    NAMELIST/NAM_data/rla_obsgap,rla_Rm1
    
    OPEN(ip_numnam, FILE=td_os%ogap_fName, FORM=FILE_FORMATTED, STATUS='REPLACE')
    td_os%i_nobs  = SIZE(td_os%ra_obsgap)!important
    CALL write_obs_info(td_os, ip_numnam)
    rla_obsgap => td_os%ra_obsgap
    rla_Rm1    => td_os%ra_Rm1
    !WRITE(*,*) 'In write_obsgap, writing NAM_data'
    WRITE(ip_numnam, NAM_data)!writing the data block
    !writing coordinates
    !WRITE(*,*) 'In write_obsgap, calling write_obs_coord'
    CALL write_obs_coord(td_os, ip_numnam)
    CLOSE(ip_numnam)

  END SUBROUTINE write_obsgap
  
  
  SUBROUTINE print_os_info(td_os)
    TYPE(obs_structure), INTENT(IN) :: td_os
    
    CALL print_var(td_os%i_nobs      , '  total number of observations    = ')
    IF( ASSOCIATED(td_os%ra_rcoord) )&
         CALL print_var(td_os%ra_rcoord, '  real coordinates               = ') 
    IF( ASSOCIATED(td_os%ia_icoord) )&
         CALL print_var(td_os%ia_icoord, '  realint coordinates            = ') 
  END SUBROUTINE print_os_info

  !>\brief print observation for diagnostics
  SUBROUTINE print_os(td_os)
    TYPE(obs_structure), INTENT(IN) :: td_os
    
    WRITE(*,                 *) 'com_tools::print_obs : obs_structure-----------------------'
    CALL print_var(td_os%obs_fName, '  Observation file name.......... = ')
    CALL print_os_info(td_os)
    CALL print_var(td_os%ra_obs      , '  observation data............... = ')
    CALL print_var(td_os%ra_sigma    , '  standard deviation in obs error = ')
  END SUBROUTINE print_os

  !>\brief print obsgap for diagnostics
  SUBROUTINE print_os_gap(td_os)
    TYPE(obs_structure), INTENT(IN) :: td_os
    
    WRITE(*,                 *) 'com_tools::print_obs : obs_structure-----------------------'
    CALL print_var(td_os%ogap_fName, '  Obs gap file name...... = ')
    CALL print_os_info(td_os)
    CALL print_var(td_os%ra_obsgap   , '  observation data.......... = ')
    CALL print_var(td_os%ra_Rm1      , '  diagonal of the cov matrix = ')
  END SUBROUTINE print_os_gap

END MODULE com_tools
