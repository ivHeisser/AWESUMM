!> \file general_tools.f90
!! \brief general tools definition
!! @author Innocent Souopgui
!! \details
!! 1D dynamic array, 2D dynamic array. The 2D Dynamic arrays look like java 2D, it is a 1D array of 1D array.
!<
MODULE general_tools
    USE general_constant
    USE debug_tools
IMPLICIT NONE
  !enumeration for the type of files
  !todo this should be turn into enumeration type
  !in the future, XDMT should be turned into XMT as there is no confusion
  INTEGER, PARAMETER :: &
      CTL_DATA  = 711,&
      BCTL_DATA = 712,&!>background ctl
      ACTL_DATA = 713,&!>analysed ctl
      DCTL_DATA = 714,&!>Delta ctl (increment to add to the background to get the value of the ctl)
      TCTL_DATA = 715,&!>true ctl (increment to add to the background to get the value of the ctl)
      COORD_DATA= 716,& !> coordinate data (for the cordinates of the CTL in the physical space)
      OBS_DATA  = 731,&
      AOBS_DATA = 732,&
      TOBS_DATA = 733,&!>true observation
      DMT_DATA  = 741,&!>direct model trajectory
      ADMT_DATA = 742,&!> analysed direct model trajectory
      AMT_DATA  = 742,&!> analysed model trajectory, same thing as ADMT_DATA, prefer AMT_DATA
      BDMT_DATA = 743,&!> background direct model trajectory
      BMT_DATA  = 743,&!> background model trajectory, same thing as BDMT_DATA, prefer BMT_DATA
      TDMT_DATA = 744,&!> true direct model trajectory
      TMT_DATA  = 744,&!> true model trajectory, same thing as TDMT_DATA, prefer TMT_DATA
      SMT_DATA  = 745,&!> simulation model trajectory (temporary file used during minimization)
      DMS_DATA  = 746,&!> direct model state
      AMS_DATA  = 747,&!> analysed model state
      BMS_DATA  = 748,&!> background model state
      TMS_DATA  = 749,&!> true model state
      OGAP_DATA = 750,&
      EP_DATA   = 760,&
      COST_DATA = 770,&
      GRAD_DATA = 780,&
      CTL_SIZE  = 717,&
      CTL_BOUND_DATA = 718,&
      CTL_ALL_DATA   = 719,& !>All data about the control vector including ctl, background and bounds
      PCTL_DATA = 720,& !> preconditionned delta ctl
      IMS_DATA  = 791,& !> initial model state
      BIMS_DATA = 792,& !> background initial model state
      AIMS_DATA = 793,& !> analysed initial model state
      TIMS_DATA = 794,& !> analysed initial model state
      BC_DATA   = 801,& !> boundary condition
      OTHER_DATA= 901   !> Other data, for non defined purposes


  !enumeration for the status or usage of files
  !todo this should be turn into enumeration type
  INTEGER, PARAMETER :: &
      INPUT_FILE  = 381,& !> input file
      OUTPUT_FILE = 382,& !> output file
      RTIME_FILE  = 383,& !> run time file
      BASE_FILE   = 384   !> base file name (no path)

  INTERFACE make_pFileName
    MODULE PROCEDURE make_pFileName_from_scalar
    MODULE PROCEDURE make_pFileName_from_fName
  END INTERFACE make_pFileName

  INTERFACE search_pos_inc
    MODULE PROCEDURE search_inc_int
    MODULE PROCEDURE search_inc_dp_real
  END INTERFACE search_pos_inc

  INTERFACE search_pos_dec
    !MODULE PROCEDURE search_dec_int
    MODULE PROCEDURE search_dec_dp_real
  END INTERFACE search_pos_dec

  !> \brief sort routines, selection
  !<
  INTERFACE select_sort
    MODULE PROCEDURE select_sort_int
    !MODULE PROCEDURE select_sort_sp_real
    !MODULE PROCEDURE select_sort_dp_real
  END INTERFACE
  !> \brief switch routines
  !<
  INTERFACE switch
    MODULE PROCEDURE switch_int
    !MODULE PROCEDURE switch_sp_real
    !MODULE PROCEDURE switch_dp_real
  END INTERFACE
  !> \brief integer convertion
  !<
  INTERFACE INT
    MODULE PROCEDURE logical2int
  END INTERFACE INT

  !INTERFACE for saving vectors for plot
  INTERFACE write_vector_for_plot
    MODULE PROCEDURE write_vector_for_plot_default
    MODULE PROCEDURE write_vector_for_plot_1D_icoord
    MODULE PROCEDURE write_vector_for_plot_1D_rcoord
    MODULE PROCEDURE write_vector_for_plot_ND_rcoord
    MODULE PROCEDURE write_vector_for_plot_domain
  END INTERFACE write_vector_for_plot

  !> \brief used to sample obvservation from the state vector
  INTERFACE subsample
    MODULE PROCEDURE sample_1D_direct_obs !> sample from 1D array to 1D array
    MODULE PROCEDURE subsample_2D_to_1D !> sample from 2D array to 1D array
  END INTERFACE subsample

  INTERFACE ASSIGNMENT(=)
    MODULE PROCEDURE assign_drv_vector!> assign 1D array to drv
    MODULE PROCEDURE assign_div_vector!> assign 1D array to div
    MODULE PROCEDURE assign_dsv_vector!> assign 1D array to dcv
    MODULE PROCEDURE assign_2DdrA_vector!> assign 1D array to d2Da
    MODULE PROCEDURE assign_2DdrA_2DA!> assign 2D array to d2Da
  END INTERFACE

  INTERFACE allocate_dv
    MODULE PROCEDURE allocate_drv_array !>real
    MODULE PROCEDURE allocate_div_array !>Integer
  END INTERFACE allocate_dv

  INTERFACE deallocate_dv
    MODULE PROCEDURE deallocate_drv_array !>real
    MODULE PROCEDURE deallocate_div_array !>Integer
  END INTERFACE deallocate_dv

  !> \brief interface for MAVAL ADJOINT
  INTERFACE MAXVALADJ
    MODULE PROCEDURE MAXVALADJ_1d!1d
    MODULE PROCEDURE MAXVALADJ_2d !2d
!     MODULE PROCEDURE MAXVALADJ_3d !3d
  END INTERFACE MAXVALADJ

!      INTERFACE MINVAL
!         MODULE PROCEDURE d2DrA_minval!> minval in dynamic 2D real vector
!         MODULE PROCEDURE drv_minval!> minval in dynamic 1D real vector
!         MODULE PROCEDURE drv_array_minval!> minval of an array of dynamic 1D real vector
!      END INTERFACE MINVAL
!
!      INTERFACE MAXVAL
!         MODULE PROCEDURE d2DrA_maxval!> maxval in dynamic 2D real vector
!         MODULE PROCEDURE drv_maxval!> maxval in dynamic 1D real vector
!         MODULE PROCEDURE drv_array_maxval!> minval of an array of dynamic 1D real vector
!      END INTERFACE MAXVAL

     !INTERFACE NULLIFY
     !   MODULE PROCEDURE drv_nullify!> nullify dynamic real vector
     !   MODULE PROCEDURE dov_nullify!> nullify dynamic observation vector
     !END INTERFACE NULLIFY

    INTEGER, PARAMETER :: OBS_FIELD = 0!> constant for data field of dynamic observation vector
    INTEGER, PARAMETER :: OBS_CMAT  = 1!> constant for covariance matrix field of dynamic observation vector
    INTEGER, PARAMETER :: OBS_XIDX  = 2!> constant for H field of dynamic observation vector

  !> \brief User defined type for environmental exchanged parameters between programs
  !! this data structure defines a set of file names and directory used for data assimilation purpose
  !! To keep coherence, each independant program should have only one copy of this data structure.
  !<
  TYPE environmental_exchange_param
     CHARACTER(LEN=ip_snl) ::& !, PRIVATE (removed for compatibility with old compilers)
        ep_fName   = "ep.nc"   ,&
        cost_fName = "cost.nc" ,&
        grad_fName = "grad.nc" ,&
        ctl_fName  = "ctl.nc"  ,&
        bctl_fName = "b_ctl.nc",&
        obs_fName  = "obs.nc"  ,&
        bc_fName   = "bc.nc"   ,&
        dmt_fName  = "dmt.nc"  ,&
        ims_fName  = "ims.nc"  ,&
        dms_fName  = "dms.nc"  ,&
        ogap_fName = "obsgap.nc",&
        ctl_all_fName  ="ctl_all.nc"  ,&
        ctl_bound_fName="ctl_bound.nc",&
        rt_dir     = "rt",&!>runtime directory, temporary runtime data are saved in this directory
        input_dir  = "." ,& !>input directory, input data are read from this directory
        output_dir = "."   !>output directory, output data are saved in this directory
  END TYPE environmental_exchange_param

!   !>interface of functions used to build data assimilation file names
!   INTERFACE make_fileName
!     MODULE PROCEDURE make_fileName_old
!     MODULE PROCEDURE make_fileName_new
!   END INTERFACE make_fileName
!
!   !>interface of functions used to delete runtime files
!   INTERFACE delete_rtFile
!     MODULE PROCEDURE delete_rtFile_old
!     MODULE PROCEDURE delete_rtFile_new
!   END INTERFACE delete_rtFile
!
!   !>interface of functions used to set single file name in exchange parameter
!   INTERFACE set_fileName
!     MODULE PROCEDURE set_fileName_old
!     MODULE PROCEDURE set_fileName_new
!   END INTERFACE set_fileName
!
!   !>interface of functions used to set the name of the data files
!   INTERFACE set_data_fileNames
!     MODULE PROCEDURE set_data_fileNames_old
!     MODULE PROCEDURE set_data_fileNames_new
!   END INTERFACE set_data_fileNames
!
!   !>interface of functions used to set the name of the data files
!   INTERFACE set_data_dir
!     MODULE PROCEDURE set_data_dir_old
!     MODULE PROCEDURE set_data_dir_new
!   END INTERFACE set_data_dir

  TYPE(environmental_exchange_param), SAVE :: tg_eep

    !> \brief dynamic real vector
    TYPE dyn_rVector
        REAL(KIND=cp), DIMENSION(:), POINTER :: dat => NULL()
    END TYPE dyn_rVector

    !> \brief dynamic integer vector
    TYPE dyn_iVector
        INTEGER, DIMENSION(:), POINTER :: dat => NULL()
    END TYPE dyn_iVector

    !> \brief character vector
    TYPE dyn_sVector
        CHARACTER(LEN=ip_snl), DIMENSION(:), POINTER :: dat => NULL()
    END TYPE dyn_sVector

    !> \brief 2D dynamic real array (array of arrays), java style 2D array
    TYPE dyn_2DrArray
        TYPE(dyn_rVector), DIMENSION(:), POINTER :: dat => NULL()
    END TYPE dyn_2DrArray

    !> \brief 2D dynamic integer array (array of arrays), java style 2D array
    TYPE dyn_2DiArray
        TYPE(dyn_iVector), DIMENSION(:), POINTER :: dat => NULL()
    END TYPE dyn_2DiArray

    !> \brief observation vector at a given date
    !!
    !<
    TYPE dyn_oVector
        INTEGER :: ts !> time step
        LOGICAL :: H_allocated = .FALSE. !> is memory space allocated for idx!, PRIVATE
        LOGICAL :: Rm1_allocated = .FALSE. !> is memory space allocated for Rm1!, PRIVATE
        REAL(KIND=cp), DIMENSION(:), POINTER :: dat  => NULL() !> observation data
        INTEGER      , DIMENSION(:), POINTER :: H => NULL()!> observation operator, indexes of obs data in the spatial grid
        !> inverse of the observation diagonal covariance matrix, can be extended to full matrix with covariates components
        !<
        REAL(KIND=cp), DIMENSION(:), POINTER :: Rm1    => NULL()
    END TYPE dyn_oVector

CONTAINS

  !
  !**********************General routines*********************
  !

  !> \brief print environmental exchange parameters
  !<
  SUBROUTINE print_eep()
    CALL debug('', 'environmental exchange parameters data structure--------', tag=dALLWAYS)
    CALL debug(tg_eep%ep_fName,        'ep_fName        = ', tag=dALLWAYS)
    CALL debug(tg_eep%cost_fName,      'cost_fName      = ', tag=dALLWAYS)
    CALL debug(tg_eep%grad_fName,      'grad_fName      = ', tag=dALLWAYS)
    CALL debug(tg_eep%ctl_fName,       'ctl_fName       = ', tag=dALLWAYS)
    CALL debug(tg_eep%bctl_fName,      'bctl_fName      = ', tag=dALLWAYS)
    CALL debug(tg_eep%obs_fName,       'obs_fName       = ', tag=dALLWAYS)
    CALL debug(tg_eep%bc_fName,        'bc_fName        = ', tag=dALLWAYS)
    CALL debug(tg_eep%dmt_fName,       'dmt_fName       = ', tag=dALLWAYS)
    CALL debug(tg_eep%ims_fName,       'ims_fName       = ', tag=dALLWAYS)
    CALL debug(tg_eep%dms_fName,       'dms_fName       = ', tag=dALLWAYS)
    CALL debug(tg_eep%ogap_fName,      'ogap_fName      = ', tag=dALLWAYS)
    CALL debug(tg_eep%ctl_all_fName,   'ctl_all_fName   = ', tag=dALLWAYS)
    CALL debug(tg_eep%ctl_bound_fName, 'ctl_bound_fName = ', tag=dALLWAYS)
    CALL debug(tg_eep%rt_dir,          'rt_dir          = ', tag=dALLWAYS)
    CALL debug(tg_eep%input_dir,       'input_dir       = ', tag=dALLWAYS)
    CALL debug(tg_eep%output_dir,      'output_dir      = ', tag=dALLWAYS)
    CALL debug('', '--------------------------------------------------------', tag=dALLWAYS)
  END SUBROUTINE print_eep

  !> \brief make file name according to the usage
  !! \param[in] id_dType type of content of the file (CTL_DATA, etc.)
  !! \param[in] id_status file status (input, output, or runtime)
  !! \param[in] prefix (optional) prefix of the filename
  !! \param[in] basename (optional) basename of the filename, used when the content type is OTHER_DATA
  !! \detail this function builds the appropriate file name(relative path and base name) giving the data type to be store in the file and its usage. If prefix is given, it is used as prefix for the filename. The prefix comes after the single letter prefix (a, t, d).
  !<
  FUNCTION make_fileName(id_dType, id_status, prefix, basename)RESULT(ala_fName)
    INTEGER, INTENT(IN) :: id_dType, id_status
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: prefix, basename
    !local variables
    CHARACTER(len=ip_snl) :: ala_fName, ala_dir, ala_extra, ala_baseName, ala_prefix

    !processing the one-time prefix
    IF( PRESENT(prefix) )THEN
      ala_prefix = TRIM( ADJUSTL(prefix) )
    ELSE
      ala_prefix = ""
    END IF

    IF(LEN_TRIM(ala_prefix)>0) ala_prefix = TRIM(ala_prefix)//'_'

    SELECT CASE(id_dType)
      CASE (CTL_DATA)
        ala_baseName = tg_eep%ctl_fName
      CASE (BCTL_DATA)
        ala_baseName = tg_eep%bctl_fName
      CASE (ACTL_DATA)
        ala_baseName = 'a_'//TRIM(tg_eep%ctl_fName)
      CASE (DCTL_DATA)
        ala_baseName = 'd_'//TRIM(tg_eep%ctl_fName)
      CASE (TCTL_DATA)
        ala_baseName = 't_'//TRIM(tg_eep%ctl_fName)
      CASE (CTL_BOUND_DATA)
        ala_baseName = tg_eep%ctl_bound_fName
      CASE (CTL_ALL_DATA)
        ala_baseName = tg_eep%ctl_all_fName
      CASE (OBS_DATA)
        ala_baseName = tg_eep%obs_fName
      CASE (AOBS_DATA)
        ala_baseName = 'a_'//TRIM(tg_eep%obs_fName)
      CASE (TOBS_DATA)
        ala_baseName = 't_'//TRIM(tg_eep%obs_fName)
      CASE (BC_DATA)
        ala_baseName = tg_eep%bc_fName
      CASE (DMT_DATA)
        ala_baseName = tg_eep%dmt_fName
      CASE (AMT_DATA)
        ala_baseName = 'a_'//TRIM(tg_eep%dmt_fName)
      CASE (TMT_DATA)
        ala_baseName = 't_'//TRIM(tg_eep%dmt_fName)
      CASE (SMT_DATA)
        ala_baseName = 's_'//TRIM(tg_eep%dmt_fName)
      CASE (IMS_DATA)
        ala_baseName = tg_eep%ims_fName
      CASE (BIMS_DATA)
        ala_baseName = 'b_'//TRIM(tg_eep%ims_fName)
      CASE (AIMS_DATA)
        ala_baseName = 'a_'//TRIM(tg_eep%ims_fName)
      CASE (TIMS_DATA)
        ala_baseName = 't_'//TRIM(tg_eep%ims_fName)
      CASE (DMS_DATA)
        ala_baseName = tg_eep%dms_fName
      CASE (AMS_DATA)
        ala_baseName = 'a_'//TRIM(tg_eep%dms_fName)
      CASE (BMS_DATA)
        ala_baseName = 'b_'//TRIM(tg_eep%dms_fName)
      CASE (TMS_DATA)
        ala_baseName = 't_'//TRIM(tg_eep%dms_fName)
      CASE (OGAP_DATA)
        ala_baseName = tg_eep%ogap_fName
      CASE (EP_DATA)
        ala_baseName = tg_eep%ep_fName
      CASE (COST_DATA)
        ala_baseName = tg_eep%cost_fName
      CASE (GRAD_DATA)
        ala_baseName = tg_eep%grad_fName
      CASE (OTHER_DATA)
        IF( PRESENT(basename) )THEN
          ala_baseName = basename
        ELSE
          CALL stop_program("In make_fileName: basename is requiredwhen DATA type is OTHER_DATA")
        END IF
      CASE DEFAULT
        CALL stop_program(id_dType, 'In make_fileName; bad data type: ')
    END SELECT

    SELECT CASE(id_status)
      CASE (INPUT_FILE)
        ala_dir = tg_eep%input_dir
        ala_extra = '/'
      CASE (OUTPUT_FILE)
        ala_dir = tg_eep%output_dir
        ala_extra = '/'
      CASE (RTIME_FILE)
        ala_dir = './'
        ala_extra = 'rt_'
      CASE (BASE_FILE)
        ala_dir = ''
        ala_extra = ''
      CASE DEFAULT
        CALL stop_program(id_status, 'In make_fileName; file status: ')
    END SELECT
    ala_fName = TRIM(ala_dir)//TRIM(ala_extra)//TRIM(ala_prefix)//TRIM(ala_baseName)
  END FUNCTION make_fileName

  !> \brief delete a runtime file
  !! \param[in] id_dType type of content of the file (CTL_DATA, etc.)
  !<
  SUBROUTINE delete_rtFile(id_dType)
    INTEGER, INTENT(IN) :: id_dType
    !local variables
    CHARACTER(len=ip_snl) :: ala_fName

    ala_fName = make_fileName(id_dType, RTIME_FILE)
    CALL system( 'rm -f '//ala_fName )
  END SUBROUTINE delete_rtFile

  !> \brief set single file name in exchange parameter
  !! \param[in] ada_fName file name
  !! \param[in] id_dType data type (CTL_DATA, )
  !<
  SUBROUTINE set_fileName(id_dType, ada_fName)
    INTEGER, INTENT(IN) :: id_dType
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName

    SELECT CASE(id_dType)
      CASE (CTL_DATA)
        tg_eep%ctl_fName  = ADJUSTL(ada_fName)
      CASE (BCTL_DATA)
        tg_eep%bctl_fName = ADJUSTL(ada_fName)
      CASE (CTL_BOUND_DATA)
        tg_eep%ctl_bound_fName = ADJUSTL(ada_fName)
      CASE (CTL_ALL_DATA)
        tg_eep%ctl_all_fName   = ADJUSTL(ada_fName)
      CASE (OBS_DATA)
        tg_eep%obs_fName  = ADJUSTL(ada_fName)
      CASE (BC_DATA)
        tg_eep%bc_fName  = ADJUSTL(ada_fName)
      CASE (DMT_DATA)
        tg_eep%dmt_fName  = ADJUSTL(ada_fName)
      CASE (DMS_DATA)
        tg_eep%dms_fName  = ADJUSTL(ada_fName)
      CASE (IMS_DATA)
        tg_eep%ims_fName  = ADJUSTL(ada_fName)
      CASE (OGAP_DATA)
        tg_eep%ogap_fName = ADJUSTL(ada_fName)
      CASE (EP_DATA)
        tg_eep%ep_fName   = ADJUSTL(ada_fName)
      CASE (COST_DATA)
        tg_eep%cost_fName = ADJUSTL(ada_fName)
      CASE (GRAD_DATA)
        tg_eep%grad_fName = ADJUSTL(ada_fName)
      CASE DEFAULT
        WRITE(*,*) 'In set_fileName; bad data type or no field defined :', id_dType
        WRITE(*,*) '  Stopping the program ...'
        STOP
    END SELECT
  END SUBROUTINE set_fileName

  !> \brief set the name of the data files
  !<
  SUBROUTINE set_data_fileNames(ada_ctl_fName, ada_bctl_fName,&
                                ada_obs_fName, ada_dmt_fName, ada_ims_fName, ada_ogap_fName&
  )
    CHARACTER(LEN=*), INTENT(IN) :: ada_ctl_fName, ada_bctl_fName, ada_obs_fName,&
                                    ada_dmt_fName, ada_ims_fName , ada_ogap_fName

    CALL set_fileName(CTL_DATA , ada_ctl_fName)
    CALL set_fileName(BCTL_DATA, ada_bctl_fName)
    CALL set_fileName(OBS_DATA , ada_obs_fName)
    CALL set_fileName(DMT_DATA , ada_dmt_fName)
    CALL set_fileName(IMS_DATA , ada_ims_fName)
    CALL set_fileName(OGAP_DATA, ada_ogap_fName)
    !CALL set_fileName(BC_DATA , ada_bc_fName)
  END SUBROUTINE set_data_fileNames

  !> \brief set the data directories
  !! \param[in] ada_input_dir input directory
  !! \param[in] ada_output_dir output directory
  !! \detail empty path is replaced by local directory
  !<
  SUBROUTINE set_data_dir(ada_input_dir, ada_output_dir)
    CHARACTER(LEN=*), INTENT(IN) :: ada_input_dir, ada_output_dir
    !local variables
    INTEGER :: il_sepPos, il_trimSize

    CALL debug('', 'Entering set_data_dir ***********************')
    !input dir
    il_trimSize = LEN_TRIM(ada_input_dir)
    il_sepPos   = INDEX(ada_input_dir, '/', BACK = .TRUE.)! Last occurence
    IF ( (il_sepPos > 0).AND.(il_sepPos == il_trimSize) )THEN !Rrailing separator
       tg_eep%input_dir = ADJUSTL( ada_input_dir(:il_sepPos-1) )
    ELSE
       tg_eep%input_dir = ADJUSTL( ada_input_dir )
    END IF
    IF (LEN_TRIM(tg_eep%input_dir)==0) tg_eep%input_dir = '.' !Replace empty string by working dir

    !output dir
    il_trimSize = LEN_TRIM(ada_output_dir)
    il_sepPos   = INDEX(ada_output_dir, '/', BACK = .TRUE.) !last occurence
    IF ( (il_sepPos > 0).AND.(il_sepPos == il_trimSize) )THEN !trailing separator
       tg_eep%output_dir = ADJUSTL( ada_output_dir(:il_sepPos-1) )
    ELSE
       tg_eep%output_dir = ADJUSTL( ada_output_dir )
    END IF
    IF (LEN_TRIM(tg_eep%output_dir)==0)THEN !empty directory path
       tg_eep%output_dir = '.'! replace empty string by working dir
    ELSE
       CALL SYSTEM('mkdir -p '//tg_eep%output_dir) ! create the directory if it does not exist
    END IF
    CALL debug(tg_eep%input_dir, 'tg_eep%input_dir = ')
    CALL debug(tg_eep%output_dir, 'tg_eep%output_dir = ')
    CALL debug('', 'Exiting set_data_dir  ***********************')
  END SUBROUTINE set_data_dir

  !> \brief make directory name associated to an experiment
  !! \param[in] id_num numerical identification of the experiment
  !! \param[out] prefix prefix of the directory name
  !! \param[in] dirName directory name
  !! this subroutine make string that can be used for the directory name in a multi experiment
  !<
  SUBROUTINE make_DirName(id_num, prefix, dirName)
    INTEGER, INTENT(IN) :: id_num
    CHARACTER(LEN=*), INTENT(IN) :: prefix
    CHARACTER(LEN=*), INTENT(INOUT) :: dirName
    IF(id_num<0) THEN
      WRITE(dirName, FMT='(A,I4.3)') TRIM(ADJUSTL(prefix)), id_num
    ELSE
      WRITE(dirName, FMT='(A,I4.4)') TRIM(ADJUSTL(prefix)), id_num
    END IF
  END SUBROUTINE make_DirName

  !> \brief get the data directory
  !! \param[in] id_status file status (input, output, or runtime)
  !<
  FUNCTION get_data_dir(id_status) RESULT(ala_dir)
    INTEGER, INTENT(IN)   :: id_status
    CHARACTER(LEN=ip_snl) :: ala_dir


    SELECT CASE(id_status)
      CASE (INPUT_FILE)
        ala_dir = tg_eep%input_dir
      CASE (OUTPUT_FILE)
        ala_dir = tg_eep%output_dir
      CASE (RTIME_FILE)
        ala_dir = './'
      CASE DEFAULT
        CALL stop_program(id_status, 'In make_fileName; file status: ')
    END SELECT
  END FUNCTION get_data_dir

  !> \brief generates history string for namelist data file
  !<
  FUNCTION make_history(ada_text) RESULT(ala_history)
    CHARACTER(LEN=*), INTENT(IN) :: ada_text
    !local variables
    CHARACTER(LEN=ip_fnl) :: ala_history
    CHARACTER(LEN=8)  :: date
    CHARACTER(LEN=10) :: time
    CHARACTER(LEN=5)  :: zone


    CALL date_and_time(date, time, zone)
    WRITE(ala_history, *)&
      SD, 'Automatically generated by ', TRIM(ada_text)&
      , ' on ', date(1:4)//'/'//date(5:6)//'/'//date(7:8)&
      , ' at ', time(1:2)//':'//time(3:4)//':'//time(5:6)//time(7:10), ' GMT', zone, SD
  END FUNCTION make_history

  !>\brief make a plot file name from a data file name
  !<
  FUNCTION make_pFileName_from_fName(ada_fName) RESULT(ala_pFName)
    CHARACTER(LEN=*), PARAMETER :: apa_suff = '_plot.dat'
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    !local variables
    INTEGER :: il_idx
    CHARACTER(LEN=ip_fnl) :: ala_pFName

    il_idx = INDEX(ada_fName, '.dat')
    IF(il_idx <= 1) il_idx = INDEX(ada_fName, '.nc')
    IF(il_idx <= 1)THEN
      ala_pFName = apa_suff
    ELSE
      ala_pFName = TRIM( ada_fName(:il_idx-1) )//apa_suff
    END IF
  END FUNCTION make_pFileName_from_fName

  !>\brief make a plot file name from a data file description
  !! \param[in] id_dType type of content of the file (CTL_DATA, etc.)
  !! \param[in] id_status file status (input, output, or runtime)
  !! \param[in] prefix (optional) prefix of the filename
  !! \param[in] basename (optional) basename of the filename, used when the content type is OTHER_DATA
  !<
  FUNCTION make_pFileName_from_scalar(id_dType, id_status, prefix, basename) RESULT(ala_pFName)
    INTEGER, INTENT(IN) :: id_dType, id_status
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: prefix, basename
    !local variables
    CHARACTER(LEN=ip_fnl) :: ala_pFName

    ala_pFName = make_pFileName_from_fName( make_fileName(id_dType, id_status, prefix, basename) )
  END FUNCTION make_pFileName_from_scalar

  !> \brief converting a string to uppercase
  !! From Dr. David G. Simpson web page
  !<
  SUBROUTINE uppercase(str)
    CHARACTER(LEN=*), INTENT(IN OUT) :: str
    !local var
    INTEGER :: I, DEL

    DEL = IACHAR('a') - IACHAR('A')
    DO I = 1, LEN_TRIM(str)
        IF (LGE(str(I:I),'a') .AND. LLE(str(I:I),'z')) THEN
          str(I:I) = ACHAR(IACHAR(str(I:I)) - DEL)
        END IF
    END DO
    RETURN
  END SUBROUTINE uppercase

  !> \brief converting a string to uppercase
  !<
  FUNCTION toUpper(str)RESULT(str_upper)
    CHARACTER(LEN=*), INTENT(IN) :: str
    !local var
    CHARACTER(LEN=LEN(str)) :: str_upper
    INTEGER :: I, DEL

    str_upper = str
    DEL = IACHAR('a') - IACHAR('A')
    DO I = 1, LEN(str)
        IF (LGE(str(I:I),'a') .AND. LLE(str(I:I),'z')) THEN
          str_upper(I:I) = ACHAR(IACHAR(str(I:I)) - DEL)
        END IF
    END DO
    RETURN
  END FUNCTION toUpper

  !> \brief converting a string to lowercase
  !! \param[in, out] str string to be converted
  !! From Dr. David G. Simpson web page
  !<
  SUBROUTINE lowercase(str)
    CHARACTER(LEN=*), INTENT(IN OUT) :: str
    !local variable
    INTEGER :: I, DEL

    DEL = IACHAR('a') - IACHAR('A')

    DO I = 1, LEN_TRIM(str)
        IF (LGE(str(I:I),'A') .AND. LLE(str(I:I),'Z')) THEN
          str(I:I) = ACHAR(IACHAR(str(I:I)) + DEL)
        END IF
    END DO
    RETURN
  END SUBROUTINE lowercase

  !> \brief converting a string to lowercase
  !! \param[in, out] str string to be converted
  !<
  FUNCTION toLower(str)RESULT(str_lower)
    CHARACTER(LEN=*), INTENT(IN) :: str
    !local variable
    CHARACTER(LEN=LEN(str)) :: str_lower
    INTEGER :: I, DEL

    str_lower = str
    DEL = IACHAR('a') - IACHAR('A')
    DO I = 1, LEN_TRIM(str)
        IF (LGE(str(I:I),'A') .AND. LLE(str(I:I),'Z')) THEN
          str_lower(I:I) = ACHAR(IACHAR(str(I:I)) + DEL)
        END IF
    END DO
    RETURN
  END FUNCTION toLower

  FUNCTION logical2int(ld_logical) RESULT(il_int)
    LOGICAL, INTENT(IN) :: ld_logical
    INTEGER :: il_int

    IF (ld_logical)THEN
      il_int = 1
    ELSE
      il_int = 0
    END IF
  END FUNCTION logical2int

  FUNCTION int2l(id_int) RESULT(ll_logical)
    INTEGER, INTENT(IN) :: id_int
    LOGICAL :: ll_logical

    ll_logical = ( id_int.GT.0 )
  END FUNCTION int2l

  SUBROUTINE select_sort_int(ida_x)
    INTEGER, DIMENSION(:), INTENT(INOUT) :: ida_x
    INTEGER :: ibi, ibj, il_min_idx, il_size

    il_size = SIZE(ida_x)
    DO ibi = 1, il_size-1
      il_min_idx = ibi
      DO ibj = ibi+1, il_size
        IF( ida_x(ibj)<ida_x(il_min_idx) ) il_min_idx = ibj
      END DO
      IF(ibi /= il_min_idx) THEN
        CALL switch( ida_x(ibi), ida_x(il_min_idx) )
      END IF
    END DO
  END SUBROUTINE select_sort_int

  SUBROUTINE switch_int(id_a, id_b)
    INTEGER, INTENT(INOUT) :: id_a, id_b
    !local variables
    INTEGER :: il_tmp

    il_tmp = id_a
    id_a = id_b
    id_b = il_tmp
  END SUBROUTINE switch_int

  !> \brief Search the position of an integer value in an ordered 1D array using dichotomial search
  !! \param[in] ida_vec input vector in which the search is performed
  !! \param[in] id_val value to search
  !! the array is supposed to be sorted in increasing order
  !! The position of the largest element inferior or equal to val is returned; if the searched value is less than the smallest element of the array 1 is returned
  !<
  FUNCTION search_inc_int(id_val, ida_vec, ntry )RESULT(il_pos)
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_vec
    INTEGER, INTENT(IN) :: id_val
    INTEGER, OPTIONAL, INTENT(OUT) :: ntry
    INTEGER :: il_pos, il_left, il_right, il_mid, il_ntry

    il_ntry = 0
    il_left = 1
    il_right = SIZE(ida_vec)
    DO WHILE(il_left<il_right)
      il_mid = (il_left + il_right + 1)/2
      IF( id_val < ida_vec(il_mid) ) THEN
        il_right = il_mid-1
      ELSE
        il_left = il_mid
      END IF
      il_ntry = il_ntry + 1
    END DO
    il_pos = il_left
    IF ( PRESENT(ntry) ) ntry = il_ntry
  END FUNCTION search_inc_int

  !> \brief Search the position of a value in an ordered 1D array using dichotomial search (Double precision version)
  !! \param[in] rda_vec input vector in which the search is performed
  !! \param[in] rd_val value to search
  !! the array is supposed to be sorted in increasing order
  !! The position of the largest element inferior or equal to val is returned; if the searched value is less than the smallest element of the array 1 is returned
  !<
  FUNCTION search_inc_dp_real(rd_val, rda_vec, ntry )RESULT(il_pos)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_vec
    REAL(KIND=cp), INTENT(IN) :: rd_val
    INTEGER, OPTIONAL, INTENT(OUT) :: ntry
    INTEGER :: il_pos, il_left, il_right, il_mid, il_ntry

    il_ntry = 0
    il_left = 1
    il_right = SIZE(rda_vec)
    DO WHILE(il_left<il_right)
      il_mid = (il_left + il_right + 1)/2
      IF( rd_val < rda_vec(il_mid) ) THEN
        il_right = il_mid-1
      ELSE
        il_left = il_mid
      END IF
      il_ntry = il_ntry + 1
    END DO
    il_pos = il_left
    IF ( PRESENT(ntry) ) ntry = il_ntry
  END FUNCTION search_inc_dp_real

  !> \brief Search the position of a value in an ordered 1D array using dichotomial search
  !! \param[in] rda_vec input vector in which the search is performed
  !! \param[in] rd_val value to search
  !! the array is supposed to be sorted in decreasing order
  !! The position of the largest element superior or equal to val is returned; if the searched value is less than the smallest element of the array, SIZE(array) is returned
  !<
  FUNCTION search_dec_dp_real(rd_val, rda_vec, ntry )RESULT(il_pos)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_vec
    REAL(KIND=cp), INTENT(IN) :: rd_val
    INTEGER, OPTIONAL, INTENT(OUT) :: ntry
    INTEGER :: il_pos, il_left, il_right, il_mid, il_ntry

    il_ntry = 0
    il_left = 1
    il_right = SIZE(rda_vec)
    DO WHILE(il_left<il_right)
      il_mid = (il_left + il_right + 1)/2
      IF( rd_val > rda_vec(il_mid) ) THEN
        il_right = il_mid-1
      ELSE
        il_left = il_mid
      END IF
      il_ntry = il_ntry + 1
    END DO
    il_pos = il_left
    IF ( PRESENT(ntry) ) ntry = il_ntry
  END FUNCTION search_dec_dp_real

  !> \brief write vector in the friendly-plot format
  !! \param[in] rda_data vector to be saved
  !! \param[in] ada_fName file name
  !<
  SUBROUTINE write_vector_for_plot_default(rda_data, ada_fName)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_data
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    !local variables
    REAL(cp), DIMENSION( SIZE(rda_data) ) :: rla_x
    INTEGER :: ibi, il_nb
    il_nb = SIZE(rda_data)
    rla_x = REAL( (/(ibi, ibi=1,il_nb)/), cp )

    CALL write_vector_for_plot_1D_rcoord(ada_fName, rda_data, rla_x)
  END SUBROUTINE write_vector_for_plot_default

  !> \brief write vector in the friendly-plot format
  !! \param[in] rda_data vector to be saved
  !! \param[in] ada_fName file name
  !! \param[in] rd_xmin min coordinate
  !! \param[in] rd_xmax max coordinate
  !! the vector is supposed to contain the values of a function at regularly spaced points between rd_xmin and rd_xmax (inclusive).
  !<
  SUBROUTINE write_vector_for_plot_domain(rda_data, ada_fName, rd_xmin, rd_xmax)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_data
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    REAL(cp), INTENT(IN) :: rd_xmin, rd_xmax
    !local variables
    REAL(cp), DIMENSION( SIZE(rda_data) ) :: rla_x
    INTEGER :: ibi, il_nb
    il_nb = SIZE(rda_data)
    rla_x = REAL( (/(ibi, ibi=0,il_nb-1)/), cp )/(rd_xmax-rd_xmin) + rd_xmin

    CALL write_vector_for_plot_1D_rcoord(ada_fName, rda_data, rla_x)
  END SUBROUTINE write_vector_for_plot_domain

  !> \brief write vector in the friendly-plot format
  !! \param[in] rda_f vector to be saved
  !! \param[in] ada_fName file name
  !! the vector is supposed to contain the values of a function at given points. Those points can be given as an integer vector or a real vector.
  !<
  SUBROUTINE write_vector_for_plot_1D_icoord(ada_fName, rda_f, ida_x)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_f
    INTEGER , DIMENSION(:), INTENT(IN) :: ida_x
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    !local variables
    REAL(cp), DIMENSION( SIZE(rda_f) ) :: rla_x

    rla_x = REAL( ida_x, cp )
    CALL write_vector_for_plot_1D_rcoord(ada_fName, rda_f, rla_x)
  END SUBROUTINE write_vector_for_plot_1D_icoord

  !> \brief write vector in the friendly-plot format
  !! \param[in] rda_f vector to be saved
  !! \param[in] ada_fName file name
  !! the vector is supposed to contain the values of a function at given points. Those points can be given as an integer vector or a real vector.
  !<
  SUBROUTINE write_vector_for_plot_1D_rcoord(ada_fName, rda_f, rda_x)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_f, rda_x
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    !local variables
    INTEGER :: il_nb
    TYPE(dyn_rVector), DIMENSION(2) :: tla_save
    il_nb = SIZE(rda_f)
    tla_save(1) = rda_x
    tla_save(2) = rda_f

    CALL save_trj( tla_save, TRIM( make_pFileName(ada_fName) ), ld_column = .TRUE. )
    CALL debug(TRIM( make_pFileName(ada_fName) ), ' in write_vector_for_plot_1D_rcoord -->', tag=dALLWAYS)
    CALL reset_drv_array( tla_save )
  END SUBROUTINE write_vector_for_plot_1D_rcoord

  !> \brief write vector in the friendly-plot format
  !! \param[in] rda_f vector to be saved
  !! \param[in] rda_x 2D array of coordinates (the first dimension gives the number of coordinates per component)
  !! \param[in] ada_fName file name
  !! the vector is supposed to contain the values of a function at given points. Those points can be given as an integer vector or a real vector.
  !<
  SUBROUTINE write_vector_for_plot_ND_rcoord(ada_fName, rda_f, rda_x)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_f
    REAL(cp), DIMENSION(:,:), INTENT(IN) :: rda_x
    CHARACTER(LEN=*), INTENT(IN) :: ada_fName
    !local variables
    INTEGER :: il_nb, ibi
    TYPE(dyn_rVector), DIMENSION(SIZE(rda_x,1)+1) :: tla_save
    il_nb = SIZE(rda_f)
    IF(SIZE(rda_x,2)/=il_nb)THEN
      CALL debug('the number of row in x should be equal to the size of f',tag=dALLWAYS)
      CALL stop_program()
    END IF
    DO ibi=1, SIZE(rda_x,1)
      tla_save(ibi) = rda_x(ibi, :)
    END DO
    tla_save(SIZE(rda_x,1)+1) = rda_f

    CALL save_trj( tla_save, TRIM( make_pFileName(ada_fName) ), ld_column = .TRUE. )
    CALL reset_drv_array( tla_save )
  END SUBROUTINE write_vector_for_plot_ND_rcoord

  !> \brief assign observation data to a dynamic observation vector
  !! \param[in, out] td_dra dynamic observation vector (structure)
  !! \param[in] rda_data observation data
  !! \param[in] ida_H indexes of observation data in spatial grid
  !! \param[in] rda_Rm1 diagonal matrix, inverse of the observation's covariance error (can be extended to 2D)
  !! \details ida_idx and rda_Rm1 are optional since they can be identic for all observation date in time
  !<
  SUBROUTINE assign_dov_vector(td_dov, rda_data, rda_Rm1, ida_H)
      TYPE(dyn_oVector), INTENT(INOUT)        :: td_dov
      REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_data
      REAL(KIND=cp), DIMENSION(:), OPTIONAL, INTENT(IN) :: rda_Rm1
      INTEGER,       DIMENSION(:), OPTIONAL, INTENT(IN) :: ida_H
      LOGICAL :: ll_idx, ll_Rm1

      IF( PRESENT(ida_H) )THEN
          ll_idx = .TRUE.
      ELSE
          ll_idx = .FALSE.
      END IF
      IF( PRESENT(rda_Rm1) )THEN
          ll_Rm1 = .TRUE.
      ELSE
          ll_Rm1 = .FALSE.
      END IF
      CALL reset_dov(td_dov, SIZE(rda_data), ll_idx, ll_Rm1)
      td_dov%dat = rda_data
      IF(ll_idx) td_dov%H = ida_H
      IF(ll_Rm1) td_dov%Rm1 = rda_Rm1
  END SUBROUTINE assign_dov_vector

  !> \brief nullify pointer component of dynamic observation vector
  !! \param[in, out] td_dov observation vector to be nullify
  !<
  SUBROUTINE dov_nullify(td_dov)
      TYPE(dyn_oVector), INTENT(INOUT) :: td_dov

      td_dov%dat => NULL()
      td_dov%Rm1 => NULL()
      td_dov%Rm1_allocated = .FALSE.
      td_dov%H => NULL()
      td_dov%H_allocated = .FALSE.
  END SUBROUTINE dov_nullify

  !< \brief Sample observation from the state variable
  !! \param[in] rda_x state variable
  !! \param[in] ida_idx indices of values to extract
  !! \param[in, out] rda_yo observation variable
  !! \param[in] error additive error (same shape as rda_yo) to be added to the observation
  !>
  SUBROUTINE sample_1D_direct_obs(rda_x, ida_idx, rda_yo, error)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN)           :: rda_x
    INTEGER, DIMENSION(:), INTENT(IN)                 :: ida_idx
    REAL(KIND=cp), DIMENSION(:), INTENT(INOUT)        :: rda_yo
    REAL(KIND=cp), DIMENSION(:), OPTIONAL, INTENT(IN) :: error
    INTEGER :: ibi

    DO ibi = 1, SIZE(rda_yo)
        rda_yo(ibi) = rda_x( ida_idx(ibi) )
    END DO
    IF (PRESENT(error)) rda_yo = rda_yo + error
  END SUBROUTINE sample_1D_direct_obs


  !< \brief Sample observation from the state variable
  !! \param[in] rda_state state variable
  !! \param[in] ida_coord indices of values to extract
  !! \param[in, out] rda_obs observation variable
  !! \param[in] error additive error (same shape as rda_yo) to be added to the observation
  !>
  SUBROUTINE subsample_2D_to_1D(rda_state, ida_coord, rda_obs, error)
    REAL(dp), DIMENSION(:,:), INTENT(IN) :: rda_state
    REAL(dp), DIMENSION(:), INTENT(INOUT) :: rda_obs
    INTEGER , DIMENSION(:,:), INTENT(IN) :: ida_coord
    REAL(KIND=cp), DIMENSION(:), OPTIONAL, INTENT(IN) :: error
    INTEGER :: ibi

    DO ibi = 1, SIZE(ida_coord, 2)
      rda_obs(ibi) = rda_state( ida_coord(1, ibi), ida_coord(2, ibi) )
    END DO
    IF (PRESENT(error)) rda_obs = rda_obs + error
  END SUBROUTINE subsample_2D_to_1D

  !>resize the observation vector structure
  !! \param[in, out] td_dov observation vector to be resized
  !! \param[in] id_size new size of the observation vector
  !! \param[in] ld_Rm1 says if the field R (covariance) need to be allocated, default is .FALSE.
  !! \param[in] ld_H says if the field H (projection obs operator) need to be allocated, default is .FALSE.
  !<
  SUBROUTINE reset_dov(td_dov, id_size, ld_Rm1, ld_H)
      TYPE(dyn_oVector), INTENT(INOUT) :: td_dov
      INTEGER, INTENT(IN) :: id_size
      LOGICAL, INTENT(IN), OPTIONAL :: ld_Rm1, ld_H
      LOGICAL :: ll_Rm1, ll_H

      IF ( PRESENT(ld_Rm1) ) THEN
          ll_Rm1 = ld_Rm1
      ELSE
          ll_Rm1 = .FALSE.
      END IF
      IF ( PRESENT(ld_H) ) THEN
          ll_H = ld_H
      ELSE
          ll_H = .FALSE.
      END IF

      !dat field
      CALL reset_dov_field(td_dov, id_size, OBS_FIELD)
      !R field
      IF(ll_Rm1)THEN
          CALL reset_dov_field(td_dov, id_size, OBS_CMAT)
      ELSE
          CALL reset_dov_field(td_dov, 0, OBS_CMAT)!resize to zero
      END IF
      !H field
      IF(ll_H)THEN
          CALL reset_dov_field(td_dov, id_size, OBS_XIDX)
      ELSE
          CALL reset_dov_field(td_dov, 0, OBS_XIDX)!resize to zero
      END IF
  END SUBROUTINE reset_dov

  !>resize a field of the observation vector structure
  !! \param[in, out] td_dov observation vector to be resized
  !! \param[in] id_size new size of the observation vector
  !! \param[in] id_field identificator for the field to be resized. accepted values : OBS_FIELD (for data field), OBS_CMAT (for covariance matrix), OBS_XIDX (for x indices)
  !!
  !<
  SUBROUTINE reset_dov_field(td_dov, id_size, id_field)
      TYPE(dyn_oVector), INTENT(INOUT) :: td_dov
      INTEGER, INTENT(IN) :: id_size, id_field
      INTEGER :: il_cSize

      !dat field
      IF( ASSOCIATED(td_dov%dat) )THEN
          il_cSize = SIZE(td_dov%dat)
      ELSE
          il_cSize = 0
      END IF

      SELECT CASE (id_field)
          CASE (OBS_FIELD)
              IF (il_cSize /= id_size) THEN !current size different from required size
                  IF(il_cSize > 0) THEN !current size greater than zero
                      DEALLOCATE(td_dov%dat)
                      NULLIFY(td_dov%dat)
                  END IF
                  IF(id_size>0)THEN!required size greater than zero
                      ALLOCATE( td_dov%dat(id_size) )
                      td_dov%dat = 0.0_cp
                  END IF
              END IF
          CASE (OBS_CMAT)
              IF(td_dov%Rm1_allocated)THEN!R has been allocated
                  IF (il_cSize /= id_size) THEN!current size different from required size
                      IF(il_cSize > 0) THEN!current size greater than zero
                          DEALLOCATE(td_dov%Rm1)
                          NULLIFY(td_dov%Rm1)
                          td_dov%Rm1_allocated = .FALSE.
                      END IF
                      IF(id_size>0)THEN!required size greater than zero
                          ALLOCATE( td_dov%Rm1(id_size) )
                          td_dov%Rm1 = 0.0_cp
                          td_dov%Rm1_allocated = .TRUE.
                      END IF
                  END IF
              ELSE!R has not been allocated
                  NULLIFY(td_dov%Rm1)
                  IF(id_size>0)THEN!required size greater than zero
                      ALLOCATE( td_dov%Rm1(id_size) )
                      td_dov%Rm1 = 0.0_cp
                      td_dov%Rm1_allocated = .TRUE.
                  END IF
              END IF
          CASE (OBS_XIDX)
              IF(td_dov%H_allocated)THEN!H has been allocated
                  IF (il_cSize /= id_size) THEN!current size different from required size
                      IF(il_cSize > 0) THEN!current size greater than zero
                          DEALLOCATE(td_dov%H)
                          NULLIFY(td_dov%H)
                          td_dov%H_allocated = .FALSE.
                      END IF
                      IF(id_size>0)THEN!required size greater than zero
                          ALLOCATE( td_dov%H(id_size) )
                          td_dov%H = 0
                          td_dov%H_allocated = .TRUE.
                      END IF
                  END IF
              ELSE!H has not been allocated
                  NULLIFY(td_dov%H)
                  IF(id_size>0)THEN!required size greater than zero
                      ALLOCATE( td_dov%H(id_size) )
                      td_dov%H = 0
                      td_dov%H_allocated = .TRUE.
                  END IF
              END IF
      END SELECT
  END SUBROUTINE reset_dov_field

  SUBROUTINE assign_drv_vector(td_dra, rd_data)
      TYPE(dyn_rVector), INTENT(INOUT) :: td_dra
      REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rd_data

      CALL reset_drv(td_dra, SIZE(rd_data))
      td_dra%dat = rd_data
  END SUBROUTINE assign_drv_vector

  !> \brief nullify pointer component of dynamic real vector
  !! \param[in, out] td_drv dynamic real vector to be nullify
  !<
  SUBROUTINE drv_nullify(td_drv)
      TYPE(dyn_rVector), INTENT(INOUT) :: td_drv

      NULLIFY(td_drv%dat)
  END SUBROUTINE drv_nullify

  !> \brief Allocate space for array (pointer) of integer dynamic vectors
  !! \param tda_div array pointer to be allocated
  !! \param[in] id_size size to be allocated
  !! All the element of tda_div are nullified
  !<
  SUBROUTINE allocate_div_array(tda_div, id_size)
    TYPE(dyn_iVector), POINTER, DIMENSION(:) :: tda_div
    INTEGER, INTENT(IN) :: id_size
    !local variables
    INTEGER :: ibi

    IF (id_size>0)THEN
      ALLOCATE( tda_div(id_size) )
      DO ibi=1,id_size
        NULLIFY( tda_div(ibi)%dat )
      END DO
    ELSE
      NULLIFY(tda_div)
    END IF
  END SUBROUTINE allocate_div_array

  !> \brief Allocate space for array (pointer) of real dynamic vectors
  !! \param tda_drv array pointer to be allocated
  !! \param[in] id_size size to be allocated
  !! All the element of tda_drv are nullified
  !<
  SUBROUTINE allocate_drv_array(tda_drv, id_size)
    TYPE(dyn_rVector), POINTER, DIMENSION(:) :: tda_drv
    INTEGER, INTENT(IN) :: id_size
    !local variables
    INTEGER :: ibi

    IF (id_size>0)THEN
      ALLOCATE( tda_drv(id_size) )
      DO ibi=1,id_size
        NULLIFY( tda_drv(ibi)%dat )
      END DO
    ELSE
      NULLIFY(tda_drv)
    END IF
  END SUBROUTINE allocate_drv_array

  !> \brief Deallocate space used by an array (pointer) of dynamic vectors
  !! \param tda_div array pointer to be allocated
  !! if tda_div is associated, all its elements are deallocated if associated and nullified prior to the deallocation of tda_div
  !<
  SUBROUTINE deallocate_div_array(tda_div)
    TYPE(dyn_iVector), POINTER, DIMENSION(:) :: tda_div
    !local variables
    INTEGER :: ibi

    IF(ASSOCIATED(tda_div))THEN
      DO ibi=1,SIZE(tda_div)
        CALL reset_div( tda_div(ibi), 0 )
      END DO
      DEALLOCATE(tda_div)
    END IF
    NULLIFY(tda_div)
  END SUBROUTINE deallocate_div_array

  !> \brief Deallocate space used by an array (pointer) of dynamic vectors
  !! \param tda_drv array pointer to be allocated
  !! \param[in] id_size size to be allocated
  !! if tda_drv is associated, all its elements are deallocated if associated and nullified prior to the deallocation of tda_drv
  !<
  SUBROUTINE deallocate_drv_array(tda_drv)
    TYPE(dyn_rVector), POINTER, DIMENSION(:) :: tda_drv
    !local variables
    INTEGER :: ibi

    IF(ASSOCIATED(tda_drv))THEN
      DO ibi=1,SIZE(tda_drv)
        CALL reset_drv( tda_drv(ibi), 0 )
      END DO
      DEALLOCATE(tda_drv)
    END IF
    NULLIFY(tda_drv)
  END SUBROUTINE deallocate_drv_array

  SUBROUTINE reset_drv_array(tda_drv)
    TYPE(dyn_rVector), DIMENSION(:), INTENT(INOUT) :: tda_drv
    !local variables
    INTEGER :: ibi

    DO ibi=1,SIZE(tda_drv)
      CALL reset_drv( tda_drv(ibi), 0 )
    END DO
  END SUBROUTINE reset_drv_array

  SUBROUTINE reset_drv(td_dra, id_size, id_lb)
      TYPE(dyn_rVector), INTENT(INOUT) :: td_dra
      INTEGER, INTENT(IN) :: id_size
      INTEGER, INTENT(IN), OPTIONAL :: id_lb!lower bound in the array if needed
      INTEGER :: il_lb, il_stat
      LOGICAL :: ll_allocate

      IF ( PRESENT(id_lb) ) THEN
          il_lb = id_lb
      ELSE
          il_lb = 1
      END IF

      IF( ASSOCIATED(td_dra%dat) )THEN
          IF( (id_size==SIZE(td_dra%dat)).AND.(il_lb == LBOUND(td_dra%dat, 1) ) )THEN
              ll_allocate = .FALSE.
              !PRINT*, '--------------------- 1'
          ELSE
              DEALLOCATE(td_dra%dat)
              NULLIFY(td_dra%dat)
              ll_allocate = .TRUE.
              !PRINT*, '--------------------- 2'
          END IF
      ELSE
          ll_allocate = .TRUE.
          !PRINT*, '--------------------- 3'
      END IF
      il_stat=0
      IF(ll_allocate.AND.(id_size>0))ALLOCATE( td_dra%dat(il_lb:il_lb+id_size-1))!, STAT = il_stat)
      IF(il_stat/=0)THEN
          PRINT*, 'In reset_drv, ALLOCATE fails, STAT = ',il_stat
          CALL ABORT
      END IF
  END SUBROUTINE reset_drv

  SUBROUTINE assign_div_vector(td_dia, id_data)
      TYPE(dyn_iVector), INTENT(INOUT) :: td_dia
      INTEGER, DIMENSION(:), INTENT(IN) :: id_data

      CALL reset_div(td_dia, SIZE(id_data))
      td_dia%dat = id_data
  END SUBROUTINE assign_div_vector

  SUBROUTINE reset_div(td_dia, id_size, id_lb)
      TYPE(dyn_iVector), INTENT(INOUT) :: td_dia
      INTEGER, INTENT(IN) :: id_size
      INTEGER, INTENT(IN), OPTIONAL :: id_lb!lower bound in the array if needed
      INTEGER :: il_lb, il_stat
      LOGICAL :: ll_allocate

      IF ( PRESENT(id_lb) ) THEN
          il_lb = id_lb
      ELSE
          il_lb = 1
      END IF

      IF( ASSOCIATED(td_dia%dat) )THEN
          IF( (id_size==SIZE(td_dia%dat)).AND.(il_lb == LBOUND(td_dia%dat, 1) ) )THEN
              ll_allocate = .FALSE.
          ELSE
              DEALLOCATE(td_dia%dat)
              NULLIFY(td_dia%dat)
              ll_allocate = .TRUE.
          END IF
      ELSE
          ll_allocate = .TRUE.
      END IF
      il_stat=0
      IF(ll_allocate.AND.(id_size>0))ALLOCATE( td_dia%dat(il_lb:il_lb+id_size-1))!, STAT = il_stat)
      IF(il_stat/=0)THEN
          PRINT*, 'In reset_div, ALLOCATE fails, STAT = ',il_stat
          CALL ABORT
      END IF
  END SUBROUTINE reset_div

  SUBROUTINE assign_dsv_vector(td_dsa, ada_data)
      TYPE(dyn_sVector), INTENT(INOUT) :: td_dsa
      CHARACTER(LEN=*), DIMENSION(:), INTENT(IN) :: ada_data
      INTEGER :: ibi, il_size

      il_size = SIZE(ada_data)
      CALL reset_dsv(td_dsa, il_size)
      DO ibi = 1, il_size
          td_dsa%dat(ibi) = ada_data(ibi)
      END DO
  END SUBROUTINE assign_dsv_vector

  FUNCTION dsv_maxLen(td_dsa) RESULT(il_max)
      TYPE(dyn_sVector), INTENT(IN) :: td_dsa
      INTEGER :: il_max, il_tmp, ibi
      il_max = LEN_TRIM( td_dsa%dat( LBOUND(td_dsa%dat,1) ) )
      DO ibi = LBOUND(td_dsa%dat,1)+1, UBOUND(td_dsa%dat,1)
          il_tmp = LEN_TRIM( td_dsa%dat(ibi) )
          IF (il_max < il_tmp) il_max = il_tmp
      END DO
  END FUNCTION dsv_maxLen

  SUBROUTINE reset_dsv(td_dsa, id_size, id_lb)
      TYPE(dyn_sVector), INTENT(INOUT) :: td_dsa
      INTEGER, INTENT(IN) :: id_size
      INTEGER, INTENT(IN), OPTIONAL :: id_lb!lower bound in the array if needed
      INTEGER :: il_lb, il_stat
      LOGICAL :: ll_allocate

      IF ( PRESENT(id_lb) ) THEN
          il_lb = id_lb
      ELSE
          il_lb = 1
      END IF

      IF( ASSOCIATED(td_dsa%dat) )THEN
          IF( (id_size==SIZE(td_dsa%dat)).AND.(il_lb == LBOUND(td_dsa%dat, 1) ) )THEN
              ll_allocate = .FALSE.
          ELSE
              DEALLOCATE(td_dsa%dat)
              NULLIFY(td_dsa%dat)
              ll_allocate = .TRUE.
          END IF
      ELSE
          ll_allocate = .TRUE.
      END IF
      il_stat = 0
      IF(ll_allocate.AND.(id_size>0))ALLOCATE( td_dsa%dat(il_lb:il_lb+id_size-1))!, STAT = il_stat)
      IF(il_stat/=0)THEN
          PRINT*, 'In reset_dsv, ALLOCATE fails, STAT = ',il_stat
          CALL ABORT
      END IF
  END SUBROUTINE reset_dsv

  !< \brief assign 1D array data to a 2D dynamic vector, the second dimension of the dynamic array is resize to 1
  !! \param[in, out] td_dd 2D dynamic array to wich one wants to assign a 1D array
  !! \param[in] rd_data array data to be assigned
  !! \todo overload assignment operator
  !>
  SUBROUTINE assign_2DdrA_vector(td_dd, rda_data)
      TYPE(dyn_2DrArray), INTENT(INOUT) :: td_dd
      REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_data

      CALL reset_d2DrA(td_dd, 1)
      td_dd%dat(1) = rda_data
  END SUBROUTINE assign_2DdrA_vector

  !< \brief assign 2D array data to a 2D dynamic array
  !! \param[in, out] td_dd 2D dynamic array to wich one wants to assign a 2D array
  !! \param[in] rd_data array data to be assigned
  !! \todo overload assignment operator
  !! \details each element of td_dd receives a column of rda_data, recall that 2D dynamic array is a java style 2D array
  !! column major assumption
  !>
  SUBROUTINE assign_2DdrA_2DA(td_dd, rda_data)
      TYPE(dyn_2DrArray), INTENT(INOUT) :: td_dd
      REAL(KIND=cp), DIMENSION(:, :), INTENT(IN) :: rda_data
      INTEGER :: ibi

      CALL reset_d2DrA(td_dd, size(rda_data, 2))
      DO ibi = LBOUND(td_dd%dat,1), UBOUND(td_dd%dat,1)
          td_dd%dat(ibi) = rda_data(:, ibi)
      END DO
  END SUBROUTINE assign_2DdrA_2DA

  !< \brief assign 1D array data to an element of a 2D dynamic array
  !! recall that, a 2D dynamic array is like java 2D array
  !! \param[in, out] td_dd 2D dynamic array to wich one wants to put a 1D vector
  !! \param[in] rd_data vector data to be assigned
  !! \param[in] id_idx index of the 1D vector in td_dd, recall that 2D dynamic array is a java style 2D array
  !! \details
  !! \remark call to this routine can causes segmentation fault
  !! if the first dimension of the td_dd is less than id_idx
  !>
  SUBROUTINE put_2DdrA_vector(td_dd, id_idx, rda_data)
      TYPE(dyn_2DrArray), INTENT(INOUT) :: td_dd
      INTEGER, INTENT(IN)               :: id_idx
      REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_data

      td_dd%dat(id_idx) = rda_data
  END SUBROUTINE put_2DdrA_vector

  !< \brief get a 1D array data from a 2D dynamic array
  !! recall that, a 2D dynamic array is like java 2D array
  !! \param[in] td_dd 2D dynamic array from wich one wants to get a 1D vector
  !! \param[out] rda_data vector data to be get from td_dd
  !! \param[in] id_idx index of the 1D vector in td_dd, recall that 2D dynamic array is a java style 2D array
  !! \details
  !! \remark call to this routine can cause segmentation fault
  !! if the first dimension of the td_dd is less than id_idx
  !! also make sure that rl_data has the same size as
  !>
  SUBROUTINE get_2DdrA_vector(td_dd, id_idx, rda_data)
      TYPE(dyn_2DrArray), INTENT(IN) :: td_dd
      INTEGER, INTENT(IN)            :: id_idx
      REAL(KIND=cp), DIMENSION(:), INTENT(INOUT) :: rda_data

      rda_data = td_dd%dat(id_idx)%dat
  END SUBROUTINE get_2DdrA_vector

  SUBROUTINE reset_d2DrA(td_dd, id_size, id_lb)
      TYPE(dyn_2DrArray), INTENT(INOUT) :: td_dd
      INTEGER, INTENT(IN) :: id_size
      INTEGER, INTENT(IN), OPTIONAL :: id_lb!lower bound of the first dimension if needed
      INTEGER :: il_lb, ibi
      IF ( PRESENT(id_lb) ) THEN
          il_lb = id_lb
      ELSE
          il_lb = 1
      END IF

      IF(ASSOCIATED(td_dd%dat)) THEN
          DO ibi = LBOUND(td_dd%dat,1), UBOUND(td_dd%dat,1)
              CALL reset_drv(td_dd%dat(ibi), 0)
          END DO
          DEALLOCATE(td_dd%dat)
          NULLIFY(td_dd%dat)
      END IF
      IF(id_size>0)THEN
          ALLOCATE( td_dd%dat(il_lb:il_lb+id_size-1) )
          DO ibi = LBOUND(td_dd%dat,1), UBOUND(td_dd%dat,1)
              NULLIFY(td_dd%dat(ibi)%dat)
          END DO
      END IF
  END SUBROUTINE reset_d2DrA

  !1D dynamic array minval
  FUNCTION drv_minval(td_dd) RESULT(rl_min)
      TYPE(dyn_rVector), INTENT(IN) :: td_dd
      REAL(cp) :: rl_min

      rl_min = MINVAL(td_dd%dat)
  END FUNCTION drv_minval

  !array of 1D dynamic array minval
  FUNCTION drv_array_minval(tda_dd) RESULT(rl_min)
      TYPE(dyn_rVector), DIMENSION(:), INTENT(IN) :: tda_dd
      REAL(cp) :: rl_min, rl_temp
      INTEGER :: ibi

      rl_min = MINVAL(tda_dd(1)%dat)
      DO ibi = 2, SIZE(tda_dd)
          rl_temp = MINVAL(tda_dd(ibi)%dat)
          IF(rl_min>rl_temp) rl_min = rl_temp
      END DO
  END FUNCTION drv_array_minval

  !2D dynamic array minval
  FUNCTION d2DrA_minval(td_dd) RESULT(rl_min)
      TYPE(dyn_2DrArray), INTENT(IN) :: td_dd
      REAL(cp) :: rl_min, rl_temp
      INTEGER :: ibi, il_lb, il_ub

      il_lb = LBOUND(td_dd%dat,1)
      il_ub = UBOUND(td_dd%dat,1)
      rl_min = MINVAL(td_dd%dat( il_lb )%dat)
      DO ibi = il_lb+1, il_ub
          rl_temp = MINVAL(td_dd%dat(ibi)%dat)
          IF(rl_min>rl_temp) rl_min = rl_temp
      END DO
  END FUNCTION d2DrA_minval

  !1D dynamic array maxval
  FUNCTION drv_maxval(td_dd) RESULT(rl_max)
      TYPE(dyn_rVector), INTENT(IN) :: td_dd
      REAL(cp) :: rl_max

      rl_max = MAXVAL(td_dd%dat)
  END FUNCTION drv_maxval

  !array of 1D dynamic array maxval
  FUNCTION drv_array_maxval(tda_dd) RESULT(rl_max)
      TYPE(dyn_rVector), DIMENSION(:), INTENT(IN) :: tda_dd
      REAL(cp) :: rl_max, rl_temp
      INTEGER :: ibi

      rl_max = MAXVAL(tda_dd(1)%dat)
      DO ibi = 2, SIZE(tda_dd)
          rl_temp = MAXVAL(tda_dd(ibi)%dat)
          IF(rl_max<rl_temp) rl_max = rl_temp
      END DO
  END FUNCTION drv_array_maxval

  !< 2D dynamic array maxval
  FUNCTION d2DrA_maxval(td_dd) RESULT(rl_max)
      TYPE(dyn_2DrArray), INTENT(IN) :: td_dd
      REAL(cp) :: rl_max, rl_temp
      INTEGER :: ibi, il_lb, il_ub

      il_lb = LBOUND(td_dd%dat,1)
      il_ub = UBOUND(td_dd%dat,1)
      rl_max = MAXVAL(td_dd%dat( il_lb )%dat)
      DO ibi = il_lb+1, il_ub
          rl_temp = MAXVAL(td_dd%dat(ibi)%dat)
          IF(rl_max<rl_temp) rl_max = rl_temp
      END DO
  END FUNCTION d2DrA_maxval

  !> \brief compute the number of regularly-spaced coordinates
  !! \param[in] ida_max maximum coordinates that can be generate in each dimension
  !! \param[in] shifts optional minimum coordinates that can be generate in each dimension, default is 1 for each dimension. They give the lowest coordinates.
  !! \param[in] steps step between successive coordinates in each dimension
  !! \param[out] ncoords optional coordinates count in each dimension
  !! \detail Asumming that dim_count is the number of dimensions of the problem, steps, ida_max [, shifts] [and ncoords]  are one-dimensional arrays of size dim_count each. This subroutine also compute the number of regularly-spaced coordinates in each dimension of the problem, see the optional argument ncoords
  !! \todo add a version for real coordinates and use the overloading, rename this as regular_int_coord_count
  !<
  FUNCTION regular_coord_count(ida_max, shifts, steps, ncoords) RESULT(il_count)
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_max
    INTEGER, DIMENSION(:), OPTIONAL, INTENT(IN)  :: shifts, steps
    INTEGER, DIMENSION(:), OPTIONAL, INTENT(OUT) :: ncoords
    INTEGER, DIMENSION(SIZE(ida_max)) :: ila_shift, ila_step, ila_count
    INTEGER :: il_count

    IF( PRESENT(shifts) ) THEN
      ila_shift = shifts
    ELSE
      ila_shift = 1
    END IF
    IF( PRESENT(steps) ) THEN
      ila_step = steps
    ELSE
      ila_step = 1
    END IF
    ila_count = 1 + (ida_max - ila_shift)/ila_step
    il_count = PRODUCT(ila_count)
    IF( PRESENT(ncoords) ) ncoords = ila_count
  END FUNCTION regular_coord_count

  !> \brief build regularly-spaced coordinates of type integer
  !! \param[out] ida_coord regularly-spaced coordinates generated by the subroutine
  !! \param[in] ncoords optional array giving the number of coordinates in each dimension
  !! \param[in] max_coords optional array giving the maximum coordinate in each dimension
  !! \param[in] shifts optional array giving the shift from zero in each dimension. Default is 1 to conform to one-base indexation in fortran.
  !! \param[in] steps optional array giving the step between successive coordinates in each dimension. Default is 1.
  !! \detail At least one of ncoords and max_coords must be provided. If ncoords is provided, max_coords is not necessary. Asumming that coord_count is the total number of coordinates to generate and dim_count is the number of dimensions of the problem, ida_coord is of shape (dim_count, coord_count). The second dimension can be larger than coord_count but not less. ida_step, ida_max and ida_min (if provided) are one-dimensional array of size dim_count.
  !! This routine is used to build regularly-spaced coordinates for twin observation. The coordinates are 1-based indexed for fortran default indexation. The integer coordinates can easilly be converted to real-value coordinates if uniformly-spaced mesh is used. Shift to 0-based index and multiply by the space step (each dimension separately if the space step if different for each), then add the real-coordinates of the origin if not 0.
  !<
  SUBROUTINE build_regular_int_coord(ida_coord, ncoords, max_coords, shifts, steps)
    INTEGER, DIMENSION(:,:), INTENT(INOUT) :: ida_coord
    INTEGER, DIMENSION(:), OPTIONAL, INTENT(IN)  :: max_coords, shifts, steps, ncoords
    INTEGER, DIMENSION(SIZE(ida_coord,1)) :: ila_shift, ila_step, ila_ncoord, ila_prodinf
    INTEGER :: il_ncoord, ibi, il_idx, il_ndim, il_val

    IF( PRESENT(shifts) ) THEN
      ila_shift = shifts
    ELSE
      ila_shift = 1
    END IF
    IF( PRESENT(steps) ) THEN
      ila_step = steps
    ELSE
      ila_step = 1
    END IF
    IF( PRESENT(ncoords) ) THEN
      ila_ncoord = ncoords
    ELSE IF ( PRESENT(max_coords) )THEN
      !PRINT*, 'Calling regular_coord_count'
      il_ncoord = regular_coord_count(max_coords, ila_shift, ila_step, ila_ncoord)
    END IF
    !PRINT*, 'checking PRESENT(ncoords).OR.PRESENT(max_coords)'
    IF( PRESENT(ncoords).OR.PRESENT(max_coords) ) THEN
      il_ndim = SIZE(ida_coord,1)
      il_ncoord = PRODUCT(ila_ncoord)
      !the index i of  variable ila_prodinf stores the product of the (i-1) first elts of il_ncoord, ila_obs actually give the shape of the non vectorized obs array
      ila_prodinf(1) = 1
      DO ibi = 2,il_ndim
        ila_prodinf(ibi) = ila_prodinf(ibi-1)*ila_ncoord(ibi-1)
      END DO
      !PRINT*, 'starting loop'
      !PRINT*, 'ila_ncoord   = ', ila_ncoord
      !PRINT*, 'ila_step     = ', ila_step
      !PRINT*, 'ila_shift    = ', ila_shift
      !PRINT*, 'ila_prodinf  = ', ila_prodinf
      DO il_idx = 1,il_ncoord
        !PRINT*, 'il_idx = ', il_idx
        il_val = il_idx-1 !compute zero-based coordinates
        DO ibi = il_ndim,2,-1
          !PRINT*, '        ibi = ', ibi
          !PRINT*, 'SHAPE(ida_coord) = ', SHAPE(ida_coord)

          !shift to one-based coordinated with appropriate shift
          ida_coord(ibi, il_idx) = il_val/ila_prodinf(ibi)*ila_step(ibi) + ila_shift(ibi)
          !PRINT*, 'here  '
          il_val = mod( il_val, ila_prodinf(ibi) )
          !PRINT*, 'ending nested loop = '
        END DO
        ida_coord(1, il_idx) = il_val*ila_step(ibi) + ila_shift(ibi)
          !PRINT*, 'ending outside loop = '
      END DO
    ELSE
      ida_coord = -999
    END IF
  END SUBROUTINE build_regular_int_coord

  !> \brief Builds regularly spaced indices
  !! \param[in, out] ida_idx array of builded indices
  !! \param[in] id_idxMin minimal value for idx
  !! \param[in] id_idxMax maximal value for idx
  !! \param[in] id_obsDist distance between two observations
  !! \remark: this subroutine was previously named build_regular_idx
  !>
  SUBROUTINE build_regular_idx(ida_idx, id_idxMin, id_idxMax, id_obsDist)
      INTEGER, DIMENSION(:), INTENT(INOUT) :: ida_idx
      INTEGER, INTENT(IN) :: id_idxMin, id_idxMax, id_obsDist
      INTEGER :: ibi, ibj

      ibj = 1
      DO ibi = id_idxMin, id_idxMax, id_obsDist
          ida_idx(ibj) = ibi
          ibj = ibj + 1
      END DO
  END SUBROUTINE build_regular_idx

  !> \brief check if a value exist in a vector and return his index
  !! \param[in] ida_vec vector to consider
  !! \param[in] id_val value to search for
  !! \param[out] id_idx index of the firs value of the element in the vector, -1 if the element does not exist in the vector
  !!
  !<
  FUNCTION find(ida_vec, id_val, id_idx) RESULT(ll_find)
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_vec
    INTEGER, INTENT(IN)  :: id_val!index of the time step of interest
    INTEGER, INTENT(OUT) :: id_idx! Index of the particular obs relative to the numbers of obs
    LOGICAL              :: ll_find
    INTEGER              :: ibi

    id_idx  = -1 !
    ll_find = .FALSE.
    DO ibi = SIZE(ida_vec),1,-1
        IF( id_val == ida_vec(ibi)) THEN
          !PRINT*, 'In obsexist : id_val =', id_val
          id_idx = ibi
          ll_find = .TRUE.
          !PRINT*, 'In obsexist ', id_numobs, 'at time ', id_n
        END IF
    END DO
  END FUNCTION find

  !> \brief Save 1D trajectory in ascii file
  !! \param[in] tda_trj the trajectory to be saved
  !! \param[in] ada_fileName, name of the file in wich date should be saved
  !! \param[in] id_lb (optional) lower bound of the interresting part of data to be saved at each time step
  !! \param[in] id_ub (optional) upper bound of the interresting part of data to be saved at each time step
  !! \param[in] ld_interpolate (optional) says if interpolation is needed. This is the case if one need all data to be saved at the same location
  !! \param[in] ld_column (optional) says if each element of the trajectory should be considered as a column(usefull for gnuplot)
  !! \details Data are saved time step by time step : old the date from the first time step, then the second time step and so on.
  !! parameters id_lb, id_ub are useful in the case where one do not want to save everything, for exemple, the extension of the state variable for boundary condition
  !! Interpolation suppose that the variable is computed between grid point, the goal is to interpolate to grid point before saving. In this case, id_lb, id_ub are the bound of the computed variable.
  !<
  SUBROUTINE save_trj(tda_trj, ada_fileName, id_lb, id_ub, ld_interpolate, ld_column)
    INTEGER, PARAMETER :: ip_fid = 41
    !> \brief format to print real
    !<
    CHARACTER(LEN=*), PARAMETER :: WFORMAT = "(ES14.6E2)"
    TYPE(dyn_rVector), DIMENSION(:), INTENT(IN) :: tda_trj
    CHARACTER(LEN=*), INTENT(IN) :: ada_fileName
    INTEGER, OPTIONAL, INTENT(IN) :: id_lb, id_ub
    LOGICAL, OPTIONAL, INTENT(IN) :: ld_interpolate
    LOGICAL, OPTIONAL, INTENT(IN) :: ld_column
    !local variables
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_tmp
    INTEGER :: ibk, ibj, il_lb, il_ub, il_ios, il_nbcol
    LOGICAL :: ll_interpolate, ll_column
    CHARACTER(LEN=80)   :: array_format

    !Checking optional argument
    IF( PRESENT(id_lb) ) THEN
        il_lb = id_lb
    ELSE
        il_lb = LBOUND( tda_trj(1)%dat, 1)
    END IF
    IF( PRESENT(id_ub) ) THEN
        il_ub = id_ub
    ELSE
        il_ub = UBOUND( tda_trj(1)%dat, 1)
    END IF
    IF( PRESENT(ld_interpolate) ) THEN
        ll_interpolate = ld_interpolate
    ELSE
        ll_interpolate = .FALSE.
    END IF
    IF( PRESENT(ld_column) ) THEN
        ll_column = ld_column
    ELSE
        ll_column = .FALSE.
    END IF

    OPEN( UNIT = ip_fid, FILE = ada_fileName, STATUS = FILE_REPLACE, FORM = FILE_FORMATTED, IOSTAT = il_ios)
    IF(il_ios/=0) CALL stop_program('In save_uTrj :: error creating the file '//ada_fileName)

    IF (ll_column) THEN
      il_nbcol = SIZE(tda_trj)
      ALLOCATE( rla_tmp( il_nbcol ) )
      array_format = "("//TRIM( NUM2STR(il_nbcol) )//WFORMAT//")"
      !save the first row
      DO ibj =1, il_nbcol
        rla_tmp(ibj) = tda_trj(ibj)%dat(il_lb)
      END DO
      WRITE(UNIT = ip_fid, FMT=array_format) rla_tmp
      !save intermediate rows
      DO ibk = il_lb+1, il_ub
        DO ibj =1, il_nbcol
          IF( ll_interpolate ) THEN
            rla_tmp(ibj) = (tda_trj(ibj)%dat(ibk-1) + tda_trj(ibj)%dat(ibk) ) / 2.0_cp !interpolation
          ELSE
            rla_tmp(ibj) = tda_trj(ibj)%dat(ibk)
          END IF
        END DO
        WRITE(UNIT = ip_fid, FMT=array_format) rla_tmp
      END DO
      !save the last row
      IF( ll_interpolate ) THEN
        DO ibj =1, il_nbcol
          rla_tmp(ibj) = tda_trj(ibj)%dat(il_ub)
        END DO
        WRITE(UNIT = ip_fid, FMT=array_format) rla_tmp
      END IF
    ELSE
      IF( ll_interpolate ) THEN
        ALLOCATE( rla_tmp(il_lb:il_ub+1) )
      ELSE
        ALLOCATE( rla_tmp(il_lb:il_ub) )
      END IF
      il_nbcol = SIZE(rla_tmp)
      array_format = "("//TRIM( NUM2STR(il_nbcol) )//WFORMAT//")"

      DO ibk = 1, SIZE(tda_trj)
        IF (ll_interpolate) THEN ! interpolation
            rla_tmp(il_lb) = tda_trj(ibk)%dat(il_lb)
            rla_tmp(il_lb+1:il_ub) = ( tda_trj(ibk)%dat(il_lb:il_ub-1) + tda_trj(ibk)%dat(il_lb+1:il_ub) ) / 2.0_cp
            rla_tmp(il_ub+1) = tda_trj(ibk)%dat(il_ub)
        ELSE
            rla_tmp = tda_trj(ibk)%dat(il_lb:il_ub)
        END IF
        WRITE(UNIT = ip_fid, FMT=array_format) rla_tmp
      END DO
    END IF

    CLOSE(ip_fid)
    !PRINT*, 'SIZE(rla_tmp) = ', SIZE(rla_tmp)
    DEALLOCATE(rla_tmp)
  END SUBROUTINE save_trj


  !to be replaced by RESHAPE
  SUBROUTINE bloc2vec(rda_f,id_i1, id_j1, id_isize, id_jsize, rda_x)
    !Column major storage assumption
    !
    !** Vectorize le bloc de la matrice rda_f(id_i1 : id_i1 + id_isize -1, id_j1 : id_j1 + id_jsize - 1) dans rda_x(1 : id_isize * id_jsize)
    !   Column wise
    INTEGER, INTENT(IN) :: id_i1, id_j1, id_isize, id_jsize
    REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1), INTENT(IN) :: rda_f
    REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize), INTENT(OUT) :: rda_x
    INTEGER ibi, ibj, il_idx

    il_idx = 0
    DO ibj = id_j1, id_j1 + id_jsize - 1
        DO ibi = id_i1, id_i1 + id_isize - 1
          il_idx = il_idx + 1
          rda_x(il_idx) = rda_f(ibi,ibj)
        ENDDO
    ENDDO

  END SUBROUTINE bloc2vec

  !to be replaced by RESHAPE
  SUBROUTINE vec2bloc(rda_x,id_i1, id_j1, id_isize, id_jsize, rda_f)
    !Column major storage assumption
    !
    !** Distribue le vecteur rda_x dans le bloc de la matrice
    !   rda_f(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1)
    !   /!\ PAR LIGNES
    INTEGER, INTENT(IN) :: id_i1, id_j1, id_isize, id_jsize
    REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1), INTENT(OUT) :: rda_f
    REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize), INTENT(IN) :: rda_x
    INTEGER ibi, ibj, il_idx

    il_idx = 0
    DO ibj = id_j1, id_j1 + id_jsize - 1
        DO ibi = id_i1, id_i1 + id_isize - 1
          il_idx = il_idx + 1
          rda_f(ibi,ibj) = rda_x(il_idx)
        ENDDO
    ENDDO

  END SUBROUTINE vec2bloc

  !to be replaced by RESHAPE
  SUBROUTINE bloc2vec2(rda_f,id_i1, id_j1, id_isize, id_jsize, rda_x)
    !Row major storage assumption for images processing
    !
    !** Vectorize le bloc de la matrice rda_f(id_i1 : id_i1 + id_isize -1, id_j1 : id_j1 + id_jsize - 1) dans rda_x(1 : id_isize * id_jsize)
    !   PAR LIGNES
    INTEGER, INTENT(IN) :: id_i1, id_j1, id_isize, id_jsize
    REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1), INTENT(IN) :: rda_f
    REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize), INTENT(OUT) :: rda_x
    INTEGER ibi, ibj, il_idx

    il_idx = 0
    DO ibi = id_i1, id_i1 + id_isize - 1
        DO ibj = id_j1, id_j1 + id_jsize - 1
          il_idx = il_idx + 1
          rda_x(il_idx) = rda_f(ibi,ibj)
        ENDDO
    ENDDO

  END SUBROUTINE bloc2vec2

  !to be replaced by RESHAPE
  SUBROUTINE vec2bloc2(rda_x,id_i1, id_j1, id_isize, id_jsize, rda_f)
    !Row major storage assumption for images processing
    !
    !** Distribue le vecteur rda_x dans le bloc de la matrice
    !   rda_f(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1)
    !   /!\ PAR LIGNES
    INTEGER, INTENT(IN) :: id_i1, id_j1, id_isize, id_jsize
    REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1), INTENT(OUT) :: rda_f
    REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize), INTENT(IN) :: rda_x
    INTEGER ibi, ibj, il_idx

    il_idx = 0
    DO ibi = id_i1, id_i1 + id_isize - 1
        DO ibj = id_j1, id_j1 + id_jsize - 1
          il_idx = il_idx + 1
          rda_f(ibi,ibj) = rda_x(il_idx)
        ENDDO
    ENDDO

  END SUBROUTINE vec2bloc2

   SUBROUTINE bloc2vec_3d(rda_f,id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize, rda_x)
      !Column major storage assumption for images processing
      !
      !** Vectorize le bloc de la matrice rda_f(id_i1 : id_i1 + id_isize -1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1)
      !   dans rda_x(1 : id_isize * id_jsize * id_ksize)
      !   PAR LIGNES
      INTEGER, INTENT(IN) :: id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize
      REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1),&
                                          INTENT(IN) :: rda_f
      REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize * id_ksize), INTENT(OUT) :: rda_x
      INTEGER ibi, ibj, ibk, il_idx

      il_idx = 0
            DO ibk = id_k1, id_k1 + id_ksize - 1
         DO ibj = id_j1, id_j1 + id_jsize - 1
      DO ibi = id_i1, id_i1 + id_isize - 1
               il_idx = il_idx + 1
               rda_x(il_idx) = rda_f(ibi,ibj,ibk)
            ENDDO
         ENDDO
      ENDDO

   END SUBROUTINE bloc2vec_3d

   SUBROUTINE vec2bloc_3d(rda_x,id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize, rda_f)
      !Column major storage assumption for images processing
      !
      !** Distribue le vecteur rda_x dans le bloc de la matrice
      !   rda_f(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1)
      !   /!\ PAR LIGNES
      INTEGER, INTENT(IN) :: id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize
      REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1), &
                          INTENT(OUT) :: rda_f
      REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize * id_ksize), INTENT(IN) :: rda_x
      INTEGER ibi, ibj, ibk, il_idx

      il_idx = 0
            DO ibk = id_k1, id_k1 + id_ksize - 1
         DO ibj = id_j1, id_j1 + id_jsize - 1
      DO ibi = id_i1, id_i1 + id_isize - 1
               il_idx = il_idx + 1
               rda_f(ibi,ibj,ibk) = rda_x(il_idx)
            ENDDO
         ENDDO
      ENDDO

   END SUBROUTINE vec2bloc_3d

   SUBROUTINE bloc2vec_img_3d(rda_f,id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize, rda_x)
      ! 2D equivalent of bloc2vec2
      !Row major storage assumption for images processing
      !
      !** Vectorize le bloc de la matrice rda_f(id_i1 : id_i1 + id_isize -1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1)
      !   dans rda_x(1 : id_isize * id_jsize * id_ksize)
      !   PAR LIGNES
      INTEGER, INTENT(IN) :: id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize
      REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1),&
                                          INTENT(IN) :: rda_f
      REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize * id_ksize), INTENT(OUT) :: rda_x
      INTEGER ibi, ibj, ibk, il_idx

      il_idx = 0
      DO ibi = id_i1, id_i1 + id_isize - 1
         DO ibj = id_j1, id_j1 + id_jsize - 1
            DO ibk = id_k1, id_k1 + id_ksize - 1
               il_idx = il_idx + 1
               rda_x(il_idx) = rda_f(ibi,ibj,ibk)
            ENDDO
         ENDDO
      ENDDO

   END SUBROUTINE bloc2vec_img_3d

   SUBROUTINE vec2bloc_img_3d(rda_x,id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize, rda_f)
      ! 2D equivalent of vec2bloc2
      !Row major storage assumption for images processing
      !
      !** Distribue le vecteur rda_x dans le bloc de la matrice
      !   rda_f(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1)
      !   /!\ PAR LIGNES
      INTEGER, INTENT(IN) :: id_i1, id_j1, id_k1, id_isize, id_jsize, id_ksize
      REAL(KIND=dp), DIMENSION(id_i1 : id_i1 + id_isize - 1, id_j1 : id_j1 + id_jsize - 1, id_k1 : id_k1 + id_ksize - 1), &
                          INTENT(OUT) :: rda_f
      REAL(KIND=dp), DIMENSION(1 : id_isize * id_jsize * id_ksize), INTENT(IN) :: rda_x
      INTEGER ibi, ibj, ibk, il_idx

      il_idx = 0
      DO ibi = id_i1, id_i1 + id_isize - 1
         DO ibj = id_j1, id_j1 + id_jsize - 1
            DO ibk = id_k1, id_k1 + id_ksize - 1
               il_idx = il_idx + 1
               rda_f(ibi,ibj,ibk) = rda_x(il_idx)
            ENDDO
         ENDDO
      ENDDO
   END SUBROUTINE vec2bloc_img_3d

  !> \brief (pseudo) Adjoint of MAXVAL function
  !! \param[in] rda_A original vector
  !! \param[in,out] rda_Aad adjoint vector
  !! \param[in, out] rd_maxad
  !<
  SUBROUTINE MAXVALADJ_1d(rda_A, rda_Aad, rd_maxad)
    !     Purpose: adjoint de MAXVAL, avec une matrice en parametre
    !     --------
    !     Interface : rda_A : matrice originale
    !                 rda_A : matrice adjointe
    !     ----------
    !     History:
    !     --------
    !      Version    Programmer      Date         Description
    !      -------    ----------      ----         -----------
    !       1.0        Innocent       04/09         Creation
    !*-----------------------------------------------------------------

    REAL(KIND=dp), DIMENSION(:), INTENT(IN)   :: rda_A
    REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)  :: rda_Aad
    REAL(KIND=dp)              , INTENT(INOUT)  :: rd_maxad
    INTEGER :: il_imax, ib_i

    il_imax = LBOUND(rda_A, 1)

    DO ib_i = LBOUND(rda_A, 1), UBOUND(rda_A, 1)
      IF( rda_A(il_imax) < rda_A(ib_i) ) THEN
        il_imax = ib_i
      END IF
    END DO
    rda_Aad(il_imax) = rda_Aad(il_imax) + rd_maxad
    rd_maxad = 0.0_cp
  END SUBROUTINE MAXVALADJ_1d

  SUBROUTINE MAXVALADJ_2d(rda_A, rda_Aad, rd_maxad)
    !     Purpose: adjoint de MAXVAL, avec une matrice en param�tre
    !     --------
    !     Interface : rda_A : matrice originale
    !                 rda_A : matrice adjointe
    !     ----------
    !     History:
    !     --------
    !      Version    Programmer      Date         Description
    !      -------    ----------      ----         -----------
    !       1.0        Innocent       04/09         Creation
    !*-----------------------------------------------------------------

    REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)   :: rda_A
    REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)  :: rda_Aad
    REAL(KIND=dp)                 , INTENT(INOUT)  :: rd_maxad
    INTEGER                               :: il_imax, il_jmax, ib_i, ib_j

    il_imax = LBOUND(rda_A, 1)
    il_jmax = LBOUND(rda_A, 2)

    DO ib_j = LBOUND(rda_A, 2), UBOUND(rda_A, 2)
      DO ib_i = LBOUND(rda_A, 1), UBOUND(rda_A, 1)
        IF( rda_A(il_imax, il_jmax) < rda_A(ib_i, ib_j) ) THEN
          il_imax = ib_i
          il_jmax = ib_j
        END IF
      END DO
    END DO
    rda_Aad(il_imax, il_jmax) = rda_Aad(il_imax, il_jmax) + rd_maxad
    rd_maxad = 0.0_cp
  END SUBROUTINE MAXVALADJ_2d
! Compute the value of Whittaker function W_{(\alpha-1)/2, 1/2}
   ! For the cases alpha = 1 or alpha = 3 only
   ! /!\ Need to be completed by a general formula for all alpha
   ! see Gradshteyn, I.S., Ryshik, I.M. 1980, Tables of Integrals, Academic Press
!    FUNCTION whittaker_olivier( r )
!       IMPLICIT NONE
!       REAL*8, INTENT( IN ) :: r
!       REAL*8               :: whittaker
!       REAL*8               :: w1, w3
!       ! (alpha = 1) non-isolated vortex (gaussian velocity profile)
!       ! Warning : w1 does not reach its min and max values at r = pprvm !
!       IF ( ABS(r) <= 1E-16 ) THEN
!          w1 = 0.0
!       ELSE
!          w1 = rg_vm * rg_rvm * (1.0 - exp( -0.5 * ( r / rg_rvm ) ** 2 ) ) / r
!       END IF
!
!       ! (alpha = 3) isolated vortex (gaussian h profile)
!       IF( ABS(r) <= 1E-16 ) THEN
!          w3 = 0.0
!       ELSE
!          w3 = rg_vm * exp( 0.5 ) * ( r / rg_rvm ) * exp( -0.5 * ( r / rg_rvm )** 2 )
!       END IF
!
!       ! Choose either w1 or w3 depending if the vortex is  isolated (w3) or non-isolated (w1)
!       whittaker = w3
!
!    END FUNCTION whittaker_olivier

  !> \brief Compute the value of Whittaker function W_{(\alpha-1)/2, 1/2}.
  !! \param[in] r distance betwen the center and the point where the function is evaluated
  !! \param[in] rd_vm maximum azimuthal velocity
  !! \param[in] rd_rvm radius of maximum azimuthal velocity
  !! \detail The Whittaker function as defined here is for the cases alpha = 1 or alpha = 3 only
  !! /!\ Need to be completed by a general formula for all alpha
  !! see Gradshteyn, I.S., Ryshik, I.M. 1980, Tables of Integrals, Academic Press
  !<
  FUNCTION whittaker( r, rd_vm, rd_rvm )
    !!CALL as xx = whittaker (r, tg_swp%r_vm, tg_swp%r_rvm)
    IMPLICIT NONE
    REAL(KIND=dp), INTENT( IN ) :: r, rd_vm, rd_rvm
    REAL(KIND=dp)               :: whittaker
    REAL(KIND=dp)               :: w1, w3
    ! (alpha = 1) non-isolated vortex (gaussian velocity profile)
    ! Warning : w1 does not reach its min and max values at r = pprvm !
    IF ( ABS(r) <= 1d-16 ) THEN
        w1 = 0.0_dp
    ELSE
        w1 = rd_vm * rd_rvm * (1.0 - exp( -0.5_cp * ( r / rd_rvm ) ** 2 ) ) / r
    END IF

    ! (alpha = 3) isolated vortex (gaussian h profile)
    IF( ABS(r) <= 1d-16 ) THEN
        w3 = 0.0_dp
    ELSE
        w3 = rd_vm * exp( 0.5_cp) * ( r / rd_rvm ) * exp( -0.5_cp * ( r / rd_rvm )** 2 )
    END IF

    ! Choose either w1 or w3 depending if the vortex is  isolated (w3) or non-isolated (w1)
    whittaker = w3

  END FUNCTION whittaker

  !> \brief Computes the value of the u component (x axis) of the initial velocity of the vortex at (x,y)
  !! \param[in] x x-coordinate of the point where the velocity is evaluated
  !! \param[in] y y-coordinate of the point where the velocity is evaluated
  !! \param[in] rd_xvc x-coordinate of the center of the vortex
  !! \param[in] rd_yvc y-coordinate of the center of the vortex
  !! \param[in] rd_vm maximum azimuthal velocity
  !! \param[in] rd_rvm radius of maximum azimuthal velocity
  !! Uses whittaker function
  !<
  FUNCTION u_init( x, y, rd_xvc, rd_yvc, rd_vm, rd_rvm)
    !!Call as xx = u_init(x, y, tg_swp%r_xvc, tg_swp%r_yvc, tg_swp%r_rvm)
    IMPLICIT NONE
    REAL(KIND=dp), INTENT( IN ) :: x, y, rd_xvc, rd_yvc, rd_rvm, rd_vm
    REAL(KIND=dp)               :: r
    REAL(KIND=dp)               :: u_init

    r = SQRT( ( x - rd_xvc ) ** 2 + ( y - rd_yvc ) ** 2 )

    IF( ABS(r) < 1d-16 ) THEN
        u_init = 0.0_dp
    ELSE
        u_init =  - ( y - rd_yvc ) * whittaker( r, rd_vm, rd_rvm ) / r
    END IF

    !* Simulation de l'initialisation par agitation dans un cylindre
    !* que l'on retire par la suite
    !IF( ( ABS(r) < 1E-16 ) .OR. ( ABS(r) > 5 * rd_rvm ) ) THEN
    !   u_init = 0.0
    !ELSE
    !   u_init =  - ( y - rd_yvc ) * whittaker( r ) / r
    !END IF

  END FUNCTION u_init

  !> \brief Computes the value of the v component (y axis) of the initial velocity of the vortex at (x,y)
  !! \param[in] x x-coordinate of the point where the velocity is evaluated
  !! \param[in] y y-coordinate of the point where the velocity is evaluated
  !! \param[in] rd_xvc x-coordinate of the center of the vortex
  !! \param[in] rd_yvc y-coordinate of the center of the vortex
  !! \param[in] rd_vm maximum azimuthal velocity
  !! \param[in] rd_rvm radius of maximum azimuthal velocity
  !! Uses whittaker function
  !<
  FUNCTION v_init( x, y, rd_xvc, rd_yvc, rd_vm, rd_rvm )
    !!Call as xx = v_init(x, y, tg_swp%r_xvc, tg_swp%r_yvc, tg_swp%r_rvm)
    IMPLICIT NONE
    REAL(KIND=dp), INTENT( IN ) :: x, y, rd_xvc, rd_yvc, rd_rvm, rd_vm
    REAL(KIND=dp)               :: r
    REAL(KIND=dp)               :: v_init

    r = SQRT( ( x - rd_xvc ) ** 2 + ( y - rd_yvc ) ** 2 )

    IF ( ABS(r) <= 1d-16 ) THEN
        v_init = 0.0_dp
    ELSE
        v_init =  ( x - rd_xvc ) * whittaker( r, rd_vm, rd_rvm ) / r
    END IF

    !* Simulation de l'initialisation par agitation dans un cylindre
    !* que l'on retire par la suite
    ! IF( ( ABS(r) <= 1E-16 ) .OR. ( ABS(r) > 5 * rd_rvm ) ) THEN
    !    v_init = 0.0
    ! ELSE
    !    v_init =  ( x - rd_xvc ) * whittaker( r ) / r
    ! END IF

  END FUNCTION v_init

  !!!! Integration


  !> \brief Compute the approximation of the integral using trapezoidal rule on a regularly spaced grid
  !! \param[in] rda_data 1D array of samples of the function that the integral is needed, sample are given at regularly spaced grid points.
  !! \param[in] ida_pt 1D array of the same size as rda_data. Gives for each sample number of dimensions in which the data point is external. ida_pt takes integer values between zero and ndim
  !! \param[in] delta_x gives the space step in each dimension
  !! \details for example, in dimension 2 with physical domain defined by [a,b]x[c,d]
  !! - points (a,c), (a,d), (b,c) and (b,d) are external in two dimension, the associated face is 2
  !! - points (a,y), (b,y), (x,c) and (x,d) with a<x<b and c<y<d are external in one dimension, the associated face is 1
  !! - all other points (x,y) with  a<x<b and c<y<d are external in zero dimension the associated face is 0
  !<
  FUNCTION trapeze_regular(rda_data, ida_pt, delta_x)RESULT(rl_trap)
    REAL(cp), DIMENSION(:), INTENT(IN) :: rda_data, delta_x
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_pt
    !local variables
    REAL(cp) :: rl_trap

    rl_trap = PRODUCT(delta_x) * SUM( rda_data/2**ida_pt )
  END FUNCTION trapeze_regular

  SUBROUTINE print_matrix(rd_mat)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(IN) :: rd_mat
    INTEGER :: ibi!, ibj
    character(len=50) ala_format, ala_nb

    write (ala_nb,'(I10)') SIZE(rd_mat, 2)
    ala_format = '('//TRIM(ala_nb)//'(X,E10.3))'
    !PRINT*,''
    DO ibi = 1, SIZE(rd_mat, 1)
      !DO ibj = 1, SIZE(rd_mat, 2)
        WRITE(*,ala_format) rd_mat(ibi, :)
      !END DO
    END DO
  END SUBROUTINE print_matrix


  SUBROUTINE writeMatrix(fileName, rda_A)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(IN) :: rda_A
    CHARACTER(len=*)         , INTENT(IN) :: fileName
    INTEGER ib_i, ib_j, il_ios
    INTEGER :: ip_fid = 41

    IF(fileName==SCREEN) THEN
      ip_fid = 6!standard output
      PRINT*, 'rows count = ', size(rda_A, 1)
      PRINT*, 'columns count = ', size(rda_A, 2)
    ELSE
      ip_fid = 41
      OPEN( UNIT = ip_fid, FILE = fileName, STATUS = 'REPLACE', FORM = 'FORMATTED', IOSTAT = il_ios)
      IF (il_ios /= 0) CALL stop_program( 'In writeMatrix : Error creating file'//fileName )
    END IF
    PRINT*, "In writeMatrix", LBOUND(rda_A,1), UBOUND(rda_A,1), LBOUND(rda_A,2), UBOUND(rda_A,2)
    !stop
    WRITE(unit=ip_fid, fmt=IFMT) size(rda_A, 1)
    WRITE(unit=ip_fid, fmt=IFMT) size(rda_A, 2)
    DO ib_j = LBOUND(rda_A,2), UBOUND(rda_A,2)
      DO ib_i = LBOUND(rda_A,1), UBOUND(rda_A,1)
        WRITE(unit=ip_fid, fmt='(E18.8, $)') rda_A(ib_i,ib_j)!$ to avoid end of line
      END DO
      WRITE(unit=ip_fid, fmt=*)''! just for adding end of line
    END DO
    IF(fileName/=SCREEN) THEN
      CLOSE(ip_fid )
    END IF
  END SUBROUTINE writeMatrix

  SUBROUTINE readMatrix(fileName, rda_A)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT) :: rda_A
    CHARACTER(len=*)         , INTENT(IN)  :: fileName
    INTEGER ib_j, il_nbRow, il_nbCol, il_ios!, ib_i
    INTEGER , PARAMETER :: ip_fid =615

    OPEN( UNIT = ip_fid, FILE = fileName, IOSTAT = il_ios)
    IF (il_ios /= 0) CALL stop_program( 'In readMatrix : Error opening file '//fileName )
!
    READ(UNIT=ip_fid, FMT=IFMT) il_nbRow
    READ(UNIT=ip_fid, FMT=IFMT) il_nbCol
    IF((SIZE(rda_A, 1)/=il_nbRow).OR.(SIZE(rda_A, 2)/=il_nbCol))THEN
      CALL debug('In readMatrix, bad shape of matrix parameter, based on the file data shape:', tag=dALLWAYS)
      CALL debug((/il_nbRow, il_nbCol/), 'expected shape :', tag=dALLWAYS)
      CALL debug(SHAPE(rda_A), 'provided shape :', tag=dALLWAYS)
      CALL stop_program()
    END IF
    !CALL debug( (/il_nbRow,il_nbCol/), "In readMatrix("//TRIM(fileName)//"), (il_nbRow, il_nbCol) = ")
    DO ib_j = 1, il_nbCol
      READ(UNIT=ip_fid, FMT=*)rda_A(:,ib_j)
!       DO ib_i = 1, il_nbRow
!         PRINT*, "In readMatrix, ib_j = ", ib_j, "; ib_i = ", ib_i
!         READ(UNIT=ip_fid, FMT='(E18.8, $)') rda_A(ib_i,ib_j)!$ to avoid going to the next line
!       END DO
!       READ(unit=ip_fid, fmt=*) !just to skip the end of line
    END DO
    CLOSE(ip_fid )
  END SUBROUTINE readMatrix

  !!read the head of the file: nbRow and nbCol
  SUBROUTINE readInfo(fileName, id_nbRow, id_nbCol)
    INTEGER , PARAMETER :: ip_fid =616
    CHARACTER(len=*), INTENT(IN)  :: fileName
    INTEGER, INTENT(OUT) :: id_nbRow, id_nbCol
    INTEGER :: il_ios

    OPEN( UNIT = ip_fid, FILE = fileName, IOSTAT = il_ios)
    IF (il_ios /= 0) CALL stop_program( 'In readInfo : Error opening file '//fileName )
    READ(UNIT=ip_fid, FMT=IFMT) id_nbRow
    READ(UNIT=ip_fid, FMT=IFMT) id_nbCol
    CALL debug( (/id_nbRow,id_nbCol/), "In readInfo("//TRIM(fileName)//"), (il_nbRow, il_nbCol) = ")
    CLOSE(ip_fid )
  END SUBROUTINE readInfo

!   !> \brief Ensures that a matrix contained in a file has a given shape or stop the program
!   !! \brief
!   !<
!   SUBROUTINE ensure_matrixShape_orDie(fileName, nrow, ncol)
!     CHARACTER*(ip_fnl), INTENT(IN) :: fileName
!     INTEGER, OPTIONAL, INTENT(IN)  :: nrows, ncols
!     !local variables
!     INTEGER :: il_nrow, il_ncol, il_f_nrow, il_f_ncol
!
!     IF
!     CALL readInfo(fileName, il_f_nrow, il_f_ncol)
!
!   END SUBROUTINE ensure_matrixSize_orDie

  !> \brief Says if a time step is (to be) saved accordind to subsampling parameters
  !! \param[id_n] time step num
  !! \param[id_n] id_trjSub subsampling parameter, this parameter gives the number of time steps between two successive records in file
  !! \param[id_n] id_numInFile record number
  !! \param[id_n] shift (optional) gives the time step from wich the saving starts.
  !!If the function returns TRUE, id_numInFile contains the record number in the nc file
  !!If shift is present, no time step before shift is saved
  !<
  FUNCTION savedstep(id_n, id_trjSub, id_numInFile, shift)RESULT(ll_res)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_n !!time step index
    INTEGER, INTENT(IN) :: id_trjSub !! sampling parameter, time steps count before a save
    INTEGER, INTENT(OUT):: id_numInFile !! record number in the (netcdf) file
    INTEGER, OPTIONAL, INTENT(IN) :: shift
    !local variables
    LOGICAL             :: ll_res
    INTEGER :: il_num

    IF( PRESENT(shift) )THEN
      il_num = id_n - shift
    ELSE
      il_num = id_n
    END IF

    IF ( (il_num>=0).AND.(MOD(il_num, id_trjSub) == 0) ) THEN
      id_numInFile = (il_num)/id_trjSub+1
      ll_res = .TRUE.
    ELSE
      id_numInFile = -1 !
      ll_res = .FALSE.
    END IF
  END FUNCTION savedstep

END MODULE general_tools
