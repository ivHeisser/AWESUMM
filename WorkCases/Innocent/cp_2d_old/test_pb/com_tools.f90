!>
!!
!<
MODULE com_tools
IMPLICIT NONE

  INTEGER, PARAMETER :: sp = KIND(1.0),&
                        dp = KIND(1D0),&
                        cp = dp
  LOGICAL, PARAMETER :: LP_DEBUG = .TRUE.
  INTEGER, PARAMETER :: INT_COORD  = 301,& !> integer coordinates
                        REAL_COORD = 310,& !> real coordinates
                        BOTH_COORD = 311   !> both integer and real coordinates
!!$  INTEGER, PARAMETER :: PB_0D_NO_TIME   = 100,& !> zero spatial dimension, time independant problem
!!$                        PB_1D_NO_TIME   = 110,& !> one spatial dimension, time independant problem
!!$                        PB_2D_NO_TIME   = 120,& !> two spatial dimension, time independant problem
!!$                        PB_3D_NO_TIME   = 130,& !> three spatial dimensions, time independant problem
!!$                        PB_0D_PLUS_TIME = 101,& !> zero spatial dimension plus time
!!$                        PB_1D_PLUS_TIME = 111,& !> one spatial dimension plus time
!!$                        PB_2D_PLUS_TIME = 121,& !> two spatial dimensions plus time
!!$                        PB_3D_PLUS_TIME = 131,& !> three spatial dimensions plus time
!!$                        DIM_TIME = 1000,& !> time coordinate indicator
!!$                        DIM_X1   = 1001,& !> first spatial dimension indicator
!!$                        DIM_X2   = 1002,& !> second spatial dimension indicator
!!$                        DIM_X3   = 1003   !> third spatial dimension indicator

  !> \brief Strings length, used for short file name or other short string variables
  !<
  INTEGER, PARAMETER :: ip_snl = 80
  !> \brief maximum length of the string representation of common constants
  !<
  INTEGER, PARAMETER :: ip_ccl = 20
  !> \brief Strings length, used for full file name or other short string variables
  !<
  INTEGER, PARAMETER :: ip_fnl = 255
  INTEGER, PARAMETER ::&
       ip_ctl_out  = 43,&!>id of the output file for the gradientcontrol vector
       ip_grad_out = 47  !>id of the output file for the gradient
  CHARACTER (LEN=*), PARAMETER :: SCREEN = "SCREEN",&    !> Screen file name for output
                                  OBS_FILE = 'obs.dat',& !> Observation file name
                                  OBS_GAP_FILE = 'obsgap.dat' !> Obs gap file name

  !> \brief format to print integer
  !<
  CHARACTER(LEN=*), PARAMETER :: IFORMAT = "(I5)"
  CHARACTER(LEN=*), PARAMETER :: IFMT = IFORMAT
  !> \brief format to print real
  !<
  CHARACTER(LEN=*), PARAMETER :: RFORMAT = "(E10.2)"
  !> \brief format to print integer with comment, debug
  !<
  CHARACTER(LEN=*), PARAMETER :: DEBUG_IFORMAT = "(A,"//IFORMAT//")"
  !> \brief format to print logical value with comment, debug
  !<
  CHARACTER(LEN=*), PARAMETER :: DEBUG_LFORMAT = "(A,L)"
  !> \brief format to print character value with comment, debug
  !<
  CHARACTER(LEN=*), PARAMETER :: DEBUG_AFORMAT = "(A,A)"
  !> \brief format to print real with comment, debug
  !<
  CHARACTER(LEN=*), PARAMETER :: DEBUG_RFORMAT = "(A,"//RFORMAT//")"
  !> \brief status for file input/output
  !<
  CHARACTER(LEN=*), PARAMETER :: FILE_REPLACE = 'REPLACE'
  !> \brief format for file input/output
  !<
  CHARACTER(LEN=*), PARAMETER :: FILE_FORMATTED = 'FORMATTED'

  !> \brief action value for make obs simulation
  !<
  CHARACTER(LEN=*), PARAMETER :: MAKE_OBS= "OBS"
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

  
  !> \brief Maximum size for the action variable
  !<
  INTEGER, PARAMETER :: IP_ACTION_LEN = 10

  !> \brief User defined type for exchanging parameters between programs
  !! Defines parameters to be exchanged between the solver and the minimization driver
  !<
  TYPE exchange_param
     CHARACTER(LEN=ip_snl), PRIVATE :: fileName = "runtime_exchange_namelist"
     CHARACTER(LEN=ip_snl), PRIVATE :: obs_fileName = "runtime_obs.dat"
     CHARACTER(LEN=ip_snl), PRIVATE :: obsgap_fileName = "runtime_obsgap.dat"
     CHARACTER(LEN=ip_snl), PRIVATE :: savedep_fileName = "runtime_saved_ep.dat"!unused
     CHARACTER(LEN=IP_ACTION_LEN)   :: aa_action
     REAL(KIND=cp) :: r_mu
     REAL(KIND=cp) :: r_sigma
     REAL(KIND=cp) :: r_v0
     REAL(KIND=cp) :: r_omega

     !informations on control parameters
     LOGICAl :: l_amplitude !>
     LOGICAl :: l_location  !>
     LOGICAl :: l_sigma     !>

     !observation parameters
     INTEGER :: i_nobs_x !> obs count in the space direction
     INTEGER :: i_nobs_t !> obs count in the time direction
     REAL(KIND=cp) :: r_sigmaR

     !control parameters
     INTEGER :: i_nctl       !> size of the control vector
     REAL(KIND=cp) :: r_cost !> value of the cost function at ctl
     REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_ctl      !> control vector
     REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_grad     !> grad of the cost function at the control vector
     REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_b_ctl    !> background control vector
     REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_sigma_ctl!> standard deviation of errors in the b_ctl
     REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_Bm1      !> covariance of errors in the b_ctl

  END TYPE exchange_param


  !> \brief User defined type for exchanging parameters between programs observations
  !<
  TYPE obs_structure
     CHARACTER(LEN=ip_snl) :: obs_fileName, obsgap_fileName
     !> maximum number of observations, usefull when the totalnumber of observations
     !! to be used is less than the total number of observation in the file
     !<
     INTEGER, PRIVATE :: i_max_nobs
     INTEGER :: i_nb_dim !> number of dimensions for the problem
     INTEGER :: i_nobs   !> \brief total number of observations
     LOGICAL, PRIVATE :: l_real_coord !> says if real type coordinates are presents
     REAL(cp), DIMENSION(:), ALLOCATABLE :: ra_obs  !> observation data
     REAL(cp), DIMENSION(:), ALLOCATABLE :: ra_sigma !> standard deviation of observation error
     REAL(cp), DIMENSION(:), ALLOCATABLE :: ra_Rm1   !> inverse covariance (diag matrix)
     REAL(cp), DIMENSION(:), ALLOCATABLE :: ra_obsgap!> obsgap, this is gap between obs and model output

     !wavelet related variables
     LOGICAL, PRIVATE :: l_int_coord !> says if integer type coordinates are presents
     INTEGER :: i_obs_level = 0!> observation level
     INTEGER, DIMENSION(3) :: ia_M_vector = (/0, 0, 0/)!>wavelet grid at the coarsest scale (level =1)
     !> \brief Observation coordinates, indices in the discretization grid
     !! This array gives the indices of the observations in the full grid at observation level.
     !! It is to be differentiated from the indices in the adapted grid that must be computed at each time
     !<
     INTEGER, DIMENSION(:,:), ALLOCATABLE :: ia_int_coord
     !> \brief Observation coordinates, real coordinates in the computation domain
     !<
     REAL(cp), DIMENSION(:,:), ALLOCATABLE :: ra_real_coord
  END TYPE obs_structure

  INTERFACE NUM2STR
     MODULE PROCEDURE itoa!> Integer to ASCII
     MODULE PROCEDURE rtoa!> Real single precision to ASCII
     MODULE PROCEDURE dtoa!> Real double precision to ASCII
  END INTERFACE
  
  !> \brief Debug routines, used to print values of variables with a predefined comment
  !! The goal is to make it possible to activate or deactivate the printing with a global flag
  !<
  INTERFACE DEBUG
     MODULE PROCEDURE debug_string
     MODULE PROCEDURE debug_integer
     MODULE PROCEDURE debug_sp_real
     MODULE PROCEDURE debug_dp_real
     MODULE PROCEDURE debug_logical
     MODULE PROCEDURE debug_integer_array1D
     MODULE PROCEDURE debug_integer_array2D
     MODULE PROCEDURE debug_sp_real_array1D
     MODULE PROCEDURE debug_sp_real_array2D
     MODULE PROCEDURE debug_dp_real_array1D
     MODULE PROCEDURE debug_dp_real_array2D
  END INTERFACE
  
  !> \brief Print value of variables with a predefined description
  !<
  INTERFACE PRINT_VAR
     MODULE PROCEDURE print_string
     MODULE PROCEDURE print_integer
     MODULE PROCEDURE print_sp_real
     MODULE PROCEDURE print_dp_real
     MODULE PROCEDURE print_logical
     MODULE PROCEDURE print_integer_array1D
     MODULE PROCEDURE print_integer_array2D
     MODULE PROCEDURE print_sp_real_array1D
     MODULE PROCEDURE print_sp_real_array2D
     MODULE PROCEDURE print_dp_real_array1D
     MODULE PROCEDURE print_dp_real_array2D
  END INTERFACE

  !private functions and subroutines
  PRIVATE write_obs_info, read_obs_info, write_obs_coord, read_obs_coord, allocate_obs_coord

CONTAINS
  
  FUNCTION itoa(id_val) RESULT(ala_val)
    INTEGER, INTENT(IN) :: id_val
    CHARACTER(LEN=ip_snl)   :: ala_val
    
    WRITE(ala_val, *) id_val
    ala_val = ADJUSTL(ala_val)
  END FUNCTION itoa
  
  FUNCTION rtoa(rd_val) RESULT(ala_val)
    REAL(sp), INTENT(IN) :: rd_val
    CHARACTER(LEN=ip_snl)   :: ala_val
    
    WRITE(ala_val, *) rd_val
    ala_val = ADJUSTL(ala_val)
  END FUNCTION rtoa
  
  !>
  FUNCTION dtoa(rd_val) RESULT(ala_val)
    REAL(dp), INTENT(IN) :: rd_val
    CHARACTER(LEN=ip_snl)   :: ala_val
    
    WRITE(ala_val, *) rd_val
    ala_val = ADJUSTL(ala_val)
  END FUNCTION dtoa

  !> \brief get the name of the runtime observation file
  !! \param[in] td_os, observation structure
  !<
  FUNCTION get_obs_fileName(td_ep) RESULT(ala_fileName)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    CHARACTER(LEN=ip_snl) :: ala_fileName
    
    ala_fileName = td_ep%obs_fileName
  END FUNCTION get_obs_fileName

  !> \brief get the name of the runtime obs gap file
  !! \param[in] td_os, observation structure
  !<
  FUNCTION get_obsgap_fileName(td_ep) RESULT(ala_fileName)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    CHARACTER(LEN=ip_snl) :: ala_fileName
    
    ala_fileName = td_ep%obsgap_fileName
  END FUNCTION get_obsgap_fileName

  !> \brief get the name of the runtime obs gap file
  !! \param[in] td_os, observation structure
  !<
  SUBROUTINE set_runtime_fileNames(td_ep, ada_obs_fileName, ada_obsgap_fileName)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    CHARACTER(LEN=ip_snl) :: ada_obs_fileName, ada_obsgap_fileName
    
    td_ep%obs_fileName    = ada_obs_fileName
    td_ep%obsgap_fileName = ada_obsgap_fileName
  END SUBROUTINE set_runtime_fileNames
  
  !> \brief Allocates space for observation coordinates
  !! \param[in] td_os, observation structure
  !! \param[in] id_nobs total number of observations
  !! \param[in] id_ndim number of dimension (for coordinates)
  !! \param[in] id_type Type of coordinates,
  !!   INT_COORD for integer, REAL_COORD for real and BOTH_COORD for integer and real
  !<
  SUBROUTINE allocate_obs_coord(td_os, id_nobs, id_ndim, id_type)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    INTEGER , INTENT(IN) :: id_nobs, id_ndim, id_type
    LOGICAL :: ll_int, ll_real

    ll_int = .FALSE.
    ll_real= .FALSE.
    SELECT CASE(id_type)
       CASE (INT_COORD)
          ll_int = .TRUE.
       CASE (REAL_COORD)
          ll_real = .TRUE.
       CASE (BOTH_COORD)
          ll_int = .TRUE.
          ll_real = .TRUE.
       CASE DEFAULT
          CALL print_var(id_type, 'In allocate_obs_coord: unknown coordinate type: ')
          WRITE(*,*) '  Stopping the program ...'
          STOP
    END SELECT
    td_os%l_real_coord = ll_real
    td_os%l_int_coord  = ll_int
    IF(ll_int)  ALLOCATE( td_os%ia_int_coord (id_ndim, id_nobs) )
    IF(ll_real) ALLOCATE( td_os%ra_real_coord(id_ndim, id_nobs) )
  END SUBROUTINE allocate_obs_coord
  
  !> \brief Allocates space for observation
  !! \param[in] td_os, observation structure
  !! \param[in] id_nobs total number of observations
  !! \param[in] id_coord_ndim number of dimension (for coordinates)
  !! \param[in] id_coord_type Type of coordinates,
  !!   INT_COORD for integer, REAL_COORD for real and BOTH_COORD for integer and real
  !<
  SUBROUTINE allocate_obs(td_os, id_nobs, id_coord_ndim, id_coord_type)
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    INTEGER , INTENT(IN) :: id_nobs, id_coord_ndim, id_coord_type
    
    IF(id_nobs*id_coord_ndim>=0)THEN
       td_os%i_nobs   = id_nobs
       td_os%i_nb_dim = id_coord_ndim
       ALLOCATE( td_os%ra_obs(id_nobs), td_os%ra_sigma(id_nobs) )
       CALL allocate_obs_coord(td_os, id_nobs, id_coord_ndim, id_coord_type)
    ELSE
       CALL print_var('', 'In allocate_obs: zero obs count or number of dimensions: ')
       CALL print_var(id_nobs      , 'The total number of observation is: ')
       CALL print_var(id_coord_ndim, 'The total number of dimension is..: ')
       WRITE(*,*) '  Stopping the program ...'
       STOP
    END IF
  END SUBROUTINE allocate_obs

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
    REAL(cp), DIMENSION(:,:), ALLOCATABLE :: rla_real_coord
    INTEGER , DIMENSION(:,:), ALLOCATABLE :: ila_int_coord

    NAMELIST/NAM_real_coord/rla_real_coord
    NAMELIST/NAM_int_coord/ila_int_coord

    IF( (.NOT.(td_os%l_real_coord.OR.td_os%l_int_coord)).OR.(td_os%i_nb_dim==0) ) THEN
       WRITE(*,*) 'In read_obs_coord: no coordinate or dimensions; check the observation file'
       CALL print_var(td_os%l_real_coord, '  td_os%l_real_coord = ')
       CALL print_var(td_os%l_int_coord , '  td_os%l_int_coord  = ')
       CALL print_var(td_os%i_nb_dim    , '  td_os%i_nb_dim     = ')
       WRITE(*,*) '  Stopping the program ...'
       STOP
    END IF

    !real coordinates
    IF(td_os%l_real_coord)THEN
       IF( ALLOCATED(td_os%ra_real_coord) )  DEALLOCATE(td_os%ra_real_coord)
       ALLOCATE(&
            rla_real_coord     (td_os%i_nb_dim, td_os%i_nobs),&
            td_os%ra_real_coord(td_os%i_nb_dim, td_os%i_nobs) &
       )
       REWIND(id_fileId)
       READ(id_fileId, NAM_real_coord)!reading real coordinate block
       td_os%ra_real_coord = rla_real_coord
    END IF

    !integer coordinates
    IF(td_os%l_int_coord)THEN
       IF( ALLOCATED(td_os%ia_int_coord) )  DEALLOCATE(td_os%ia_int_coord)
       ALLOCATE(&
            ila_int_coord     (td_os%i_nb_dim, td_os%i_nobs),&
            td_os%ia_int_coord(td_os%i_nb_dim, td_os%i_nobs) &
       )
       REWIND(id_fileId)
       READ(id_fileId, NAM_int_coord)!reading integer coordinate block
       td_os%ia_int_coord = ila_int_coord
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
    LOGICAL :: ll_real_coord, ll_int_coord
    INTEGER, DIMENSION(3) :: ila_M_vector

    NAMELIST/NAM_info/&
         il_max_nobs  ,&
         il_nobs      ,&
         il_nb_dim    ,&
         ll_real_coord,&
         ll_int_coord ,&
         ila_M_vector ,&
         il_obs_level
    
    REWIND(id_fileId)
    READ(id_fileId, NAM_info)!reading the information block
    td_os%i_nobs       = il_nobs
    td_os%i_max_nobs   = il_max_nobs
    td_os%i_nb_dim     = il_nb_dim
    td_os%l_real_coord = ll_real_coord
    td_os%l_int_coord  = ll_int_coord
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
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_obs_data, rla_obs_sigma

    NAMELIST/NAM_data/rla_obs_data, rla_obs_sigma
    
    
    OPEN(ip_numnam, FILE=td_os%obs_fileName, FORM='FORMATTED', STATUS='OLD')
    CALL read_obs_info(td_os, ip_numnam)
    ALLOCATE( rla_obs_data(td_os%i_max_nobs), rla_obs_sigma(td_os%i_max_nobs) )
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_data)!reading the data block
    IF( ALLOCATED(td_os%ra_obs) )  DEALLOCATE(td_os%ra_obs)
    IF( ALLOCATED(td_os%ra_sigma) ) DEALLOCATE(td_os%ra_sigma)
    IF( ALLOCATED(td_os%ra_Rm1) ) DEALLOCATE(td_os%ra_Rm1)
    IF( ALLOCATED(td_os%ra_obsgap) ) DEALLOCATE(td_os%ra_obsgap)!Initializes obsgap variable
    ALLOCATE( td_os%ra_obs(td_os%i_nobs), td_os%ra_sigma (td_os%i_nobs),&
              td_os%ra_Rm1 (td_os%i_nobs) , td_os%ra_obsgap(td_os%i_nobs)&
    )
    td_os%ra_obs  = rla_obs_data(1:td_os%i_nobs)
    td_os%ra_sigma = rla_obs_sigma(1:td_os%i_nobs)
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
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_obsgap, rla_Rm1
    NAMELIST/NAM_data/rla_obsgap, rla_Rm1   
    
    OPEN(ip_numnam, FILE=td_os%obsgap_fileName, FORM='FORMATTED', STATUS='OLD')
    CALL read_obs_info(td_os, ip_numnam)
     ALLOCATE( rla_obsgap(td_os%i_max_nobs))
    !WRITE(*,*) 'In read_obsgap: td_os%i_nobs = ', td_os%i_nobs
    IF( ALLOCATED(td_os%ra_obsgap) )  DEALLOCATE(td_os%ra_obsgap)
    IF( ALLOCATED(td_os%ra_Rm1)    )  DEALLOCATE(td_os%ra_Rm1   )
    ALLOCATE( td_os%ra_obsgap(td_os%i_nobs),&
              rla_Rm1   (td_os%i_nobs), td_os%ra_Rm1   (td_os%i_nobs) &
    )
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_data)!reading the data block
    td_os%ra_obsgap = rla_obsgap(1:td_os%i_nobs)
    td_os%ra_Rm1    = rla_Rm1(1:td_os%i_nobs)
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
    INTEGER :: il_nobs, il_nb_dim
    REAL(cp), DIMENSION(:,:), ALLOCATABLE :: rla_real_coord
    INTEGER , DIMENSION(:,:), ALLOCATABLE :: ila_int_coord

    NAMELIST/NAM_real_coord/rla_real_coord
    NAMELIST/NAM_int_coord/ila_int_coord

    IF( (.NOT.(td_os%l_real_coord.OR.td_os%l_int_coord)).OR.(td_os%i_nb_dim==0) ) THEN
       WRITE(*,*) 'In write_obs_coord: no coordinate or dimensions or no observation'
       CALL print_var(td_os%l_real_coord, '  td_os%l_real_coord = ')
       CALL print_var(td_os%l_int_coord , '  td_os%l_int_coord  = ')
       CALL print_var(td_os%i_nb_dim    , '  td_os%i_nb_dim     = ')
       CALL print_var('',  '  Stopping the program ...')
       STOP
    END IF

    !real coordinates
    IF(td_os%l_real_coord)THEN
       IF( ALL( SHAPE(td_os%ra_real_coord)==(/td_os%i_nb_dim, td_os%i_nobs/) ) )THEN
          ALLOCATE( rla_real_coord(td_os%i_nb_dim, td_os%i_nobs) )
          rla_real_coord = td_os%ra_real_coord
          WRITE(id_fileId, NAM_real_coord)!reading real coordinate block
       ELSE
          CALL print_var('', 'In write_obs_coord: non conformant real coordinates')
          CALL print_var(SHAPE(td_os%ia_int_coord), '  SHAPE(td_os%ia_int_coord) = ')
          CALL print_var((/td_os%i_nb_dim, td_os%i_nobs/), '  (/td_os%i_nb_dim, td_os%i_nobs/) =')
          STOP
       END IF
    END IF

    !integer coordinates
    IF(td_os%l_int_coord)THEN
       IF( ALL( SHAPE(td_os%ia_int_coord)==(/td_os%i_nb_dim, td_os%i_nobs/) ) )THEN
          ALLOCATE( ila_int_coord(td_os%i_nb_dim, td_os%i_nobs) )
          ila_int_coord = td_os%ia_int_coord
          WRITE(id_fileId, NAM_int_coord)!reading real coordinate block
       ELSE
          CALL print_var('', 'In write_obs_coord: non conformant integer coordinates')
          CALL print_var(SHAPE(td_os%ia_int_coord), '  SHAPE(td_os%ia_int_coord) = ')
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
    LOGICAL :: ll_real_coord, ll_int_coord
    INTEGER, DIMENSION(3) :: ila_M_vector
    INTEGER :: il_ndim_real, il_ndim_int

    NAMELIST/NAM_info/&
         il_max_nobs ,&
         il_nobs     ,&
         il_nb_dim   ,&
         ll_real_coord,&
         ll_int_coord ,&
         ila_M_vector,&
         il_obs_level

    IF(ALLOCATED(td_os%ra_real_coord)) THEN
       td_os%l_real_coord = .TRUE.
       il_ndim_real = SIZE(td_os%ra_real_coord, 1)
       !checking conformance with data
       IF(SIZE(td_os%ra_real_coord, 2)/=td_os%i_nobs)THEN
          CALL print_var('write_obs_info: Non conformance between real coord array and data array','')
          CALL print_var(td_os%i_nobs, 'The number of data is....: ')
          CALL print_var(il_ndim_real, 'There are coordinates for: ')
          STOP
       END IF
    ELSE
       td_os%l_real_coord = .FALSE.
       il_ndim_real = 0
    END IF

    IF(ALLOCATED(td_os%ia_int_coord)) THEN
       td_os%l_int_coord = .TRUE.
       il_ndim_int = SIZE(td_os%ia_int_coord, 1)
       CALL print_var(SHAPE(td_os%ia_int_coord), 'write_obs_info: SHAPE(td_os%ia_int_coord) = ')
       !checking conformance with data
       IF(SIZE(td_os%ia_int_coord, 2)/=td_os%i_nobs)THEN
          CALL print_var('write_obs_info: Non conformance between int coord array and data array','')
          CALL print_var(td_os%i_nobs, 'The number of data is....: ')
          CALL print_var(il_ndim_int , 'There are coordinates for: ')
          STOP
       END IF
    ELSE
       td_os%l_int_coord = .FALSE.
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

    il_nb_dim     = td_os%i_nb_dim
    il_nobs       = td_os%i_nobs
    il_max_nobs   = td_os%i_nobs
    il_nb_dim     = td_os%i_nb_dim
    ll_real_coord = td_os%l_real_coord
    ll_int_coord  = td_os%l_int_coord
    il_obs_level  = td_os%i_obs_level
    ila_M_vector  = td_os%ia_M_vector

    WRITE(id_fileId, NAM_info)!writing the information block
  END SUBROUTINE write_obs_info
  
  !> \brief write observations to file
  !! \param[in] td_os, observation structure
  !<
  SUBROUTINE write_obs(td_os)
    INTEGER, PARAMETER :: ip_numnam = 69
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_obs_data, rla_obs_sigma

    NAMELIST/NAM_data/rla_obs_data,rla_obs_sigma
    
    OPEN(ip_numnam, FILE=td_os%obs_fileName, FORM='FORMATTED', STATUS='REPLACE')
    td_os%i_nobs  = SIZE(td_os%ra_obs)!important
    CALL write_obs_info(td_os, ip_numnam)
    ALLOCATE( rla_obs_data(td_os%i_nobs), rla_obs_sigma(td_os%i_nobs) )
    rla_obs_data  = td_os%ra_obs
    rla_obs_sigma = td_os%ra_sigma
    WRITE(ip_numnam, NAM_data)!writing the data block
    !writing coordinates
    CALL write_obs_coord(td_os, ip_numnam)
    CLOSE(ip_numnam)

  END SUBROUTINE write_obs
  
  !> \brief write observations to file
  !! \param[in] td_os, observation structure
  !<
  SUBROUTINE write_obsgap(td_os)
    INTEGER, PARAMETER :: ip_numnam = 69
    TYPE(obs_structure), INTENT(INOUT) :: td_os
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_obsgap, rla_Rm1

    NAMELIST/NAM_data/rla_obsgap,rla_Rm1
    
    OPEN(ip_numnam, FILE=td_os%obsgap_fileName, FORM='FORMATTED', STATUS='REPLACE')
    td_os%i_nobs  = SIZE(td_os%ra_obsgap)!important
    CALL write_obs_info(td_os, ip_numnam)
    ALLOCATE( rla_obsgap(td_os%i_nobs), rla_Rm1(td_os%i_nobs) )
    rla_obsgap = td_os%ra_obsgap
    rla_Rm1    = td_os%ra_Rm1
    !WRITE(*,*) 'In write_obsgap, writing NAM_data'
    WRITE(ip_numnam, NAM_data)!writing the data block
    !writing coordinates
    !WRITE(*,*) 'In write_obsgap, calling write_obs_coord'
    CALL write_obs_coord(td_os, ip_numnam)
    CLOSE(ip_numnam)

  END SUBROUTINE write_obsgap
  
  SUBROUTINE free_ep(td_ep)
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    WRITE(*, *) 'In free_ep : deallocating exchange parameter structure'
    IF( ALLOCATED(td_ep%ra_ctl) )       DEALLOCATE(td_ep%ra_ctl)
    IF( ALLOCATED(td_ep%ra_grad) )      DEALLOCATE(td_ep%ra_grad)
    IF( ALLOCATED(td_ep%ra_b_ctl) )     DEALLOCATE(td_ep%ra_b_ctl)
    IF( ALLOCATED(td_ep%ra_sigma_ctl) ) DEALLOCATE(td_ep%ra_sigma_ctl)
  END SUBROUTINE free_ep

  !> \brief read exchange parameters between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter, contains the name of the file as input
  !!     and the read params as output
  !<
  SUBROUTINE read_ep(td_ep)
    INTEGER, PARAMETER:: ip_numnam = 68
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    REAL(KIND=cp):: rl_mu,rl_sigma, rl_v0, rl_omega, rl_sigmaR, rl_cost
    LOGICAL :: ll_amplitude, ll_location, ll_sigma
    INTEGER :: il_nobs_x, il_nobs_t, il_nctl
    CHARACTER(LEN=ip_snl) :: obs_fileName, obsgap_fileName
    CHARACTER(LEN=IP_ACTION_LEN)   :: ala_action
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_ctl, rla_grad, rla_b_ctl, rla_sigma_ctl
    
    NAMELIST/NAM_info/il_nctl,obs_fileName,obsgap_fileName

    NAMELIST/NAM_ep/&
      ala_action  ,&
      rl_mu       ,&
      rl_sigma    ,&
      rl_v0       ,&
      rl_omega    ,&
      ll_amplitude,&
      ll_location ,&
      ll_sigma    ,&
      il_nobs_x   ,&
      il_nobs_t   ,& 
      rl_sigmaR   ,&
      rl_cost     ,&
      rla_ctl     ,&
      rla_grad    ,&
      rla_b_ctl   ,&
      rla_sigma_ctl
    
    OPEN(ip_numnam, FILE=td_ep%fileName, FORM='FORMATTED', STATUS='OLD')
    !If one is going to read many blocs in the same file, it is recommended to rewind
    READ(ip_numnam, NAM_info)!reading the info block
    ALLOCATE( rla_ctl(il_nctl), rla_grad(il_nctl), rla_b_ctl(il_nctl), rla_sigma_ctl(il_nctl) )
    REWIND(ip_numnam)
    READ(ip_numnam, NAM_ep)!reading the block
    CLOSE(ip_numnam)

    IF( ALLOCATED(td_ep%ra_ctl) )       DEALLOCATE(td_ep%ra_ctl)
    IF( ALLOCATED(td_ep%ra_grad) )      DEALLOCATE(td_ep%ra_grad)
    IF( ALLOCATED(td_ep%ra_b_ctl) )     DEALLOCATE(td_ep%ra_b_ctl)
    IF( ALLOCATED(td_ep%ra_sigma_ctl) ) DEALLOCATE(td_ep%ra_sigma_ctl)
    IF( ALLOCATED(td_ep%ra_Bm1) )       DEALLOCATE(td_ep%ra_Bm1)
    ALLOCATE( td_ep%ra_ctl(il_nctl), td_ep%ra_grad(il_nctl),&
              td_ep%ra_b_ctl(il_nctl), td_ep%ra_sigma_ctl(il_nctl),&
              td_ep%ra_Bm1(il_nctl)&
    )
    
    td_ep%aa_action      = ala_action
    td_ep%obs_fileName   = obs_fileName
    td_ep%obsgap_fileName= obsgap_fileName
    td_ep%r_mu           = rl_mu
    td_ep%r_sigma        = rl_sigma
    td_ep%r_v0           = rl_v0
    td_ep%r_omega        = rl_omega
    td_ep%l_amplitude    = ll_amplitude
    td_ep%l_location     = ll_location
    td_ep%l_sigma        = ll_sigma
    td_ep%i_nobs_x       = il_nobs_x
    td_ep%i_nobs_t       = il_nobs_t
    td_ep%r_sigmaR       = rl_sigmaR
    td_ep%i_nctl         = il_nctl
    td_ep%r_cost         = rl_cost
    td_ep%ra_ctl         = rla_ctl
    td_ep%ra_grad        = rla_grad
    td_ep%ra_b_ctl       = rla_b_ctl
    td_ep%ra_sigma_ctl   = rla_sigma_ctl
    td_ep%ra_Bm1         = 0.0_cp
    WHERE( rla_sigma_ctl > 0.0_cp ) td_ep%ra_Bm1 = 1.0_cp/rla_sigma_ctl**2
  END SUBROUTINE read_ep

  !> \brief write exchange parameters between the solver and the minimization driver
  !! \param[in, out] td_ep, exchange parameter, contains the name of the file as input
  !!  and the read params as output
  !<
  SUBROUTINE write_ep(td_ep)
    INTEGER, PARAMETER:: ip_numnam = 68
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    REAL(KIND=cp):: rl_mu,rl_sigma, rl_v0, rl_omega, rl_sigmaR, rl_cost
    LOGICAL :: ll_amplitude, ll_location, ll_sigma
    INTEGER :: il_nobs_x, il_nobs_t, il_nctl, il_lb
    CHARACTER(LEN=ip_snl) :: obs_fileName, obsgap_fileName

    CHARACTER(LEN=IP_ACTION_LEN)   :: ala_action
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: rla_ctl, rla_grad, rla_b_ctl, rla_sigma_ctl
    
    NAMELIST/NAM_info/il_nctl,obs_fileName,obsgap_fileName
    
    NAMELIST/NAM_ep/&
      ala_action  ,&
      rl_mu       ,&
      rl_sigma    ,&
      rl_v0       ,&
      rl_omega    ,& 
      ll_amplitude,&
      ll_location ,&
      ll_sigma    ,&
      il_nobs_x   ,&
      il_nobs_t   ,&
      rl_sigmaR   ,&
      rl_cost     ,&
      rla_ctl     ,&
      rla_grad    ,&
      rla_b_ctl   ,&
      rla_sigma_ctl
    
    il_nctl = td_ep%i_nctl
    ALLOCATE( rla_ctl(il_nctl), rla_grad(il_nctl), rla_b_ctl(il_nctl), rla_sigma_ctl(il_nctl) )
    ala_action     = td_ep%aa_action
    obs_fileName   = td_ep%obs_fileName
    obsgap_fileName=td_ep%obsgap_fileName
    rl_mu          = td_ep%r_mu
    rl_sigma       = td_ep%r_sigma
    rl_v0          = td_ep%r_v0
    rl_omega       = td_ep%r_omega
    ll_amplitude   = td_ep%l_amplitude
    ll_location    = td_ep%l_location
    ll_sigma       = td_ep%l_sigma
    il_nobs_x      = td_ep%i_nobs_x
    il_nobs_t      = td_ep%i_nobs_t
    rl_sigmaR      = td_ep%r_sigmaR
    rl_cost        = td_ep%r_cost
    rla_ctl        = td_ep%ra_ctl
    rla_grad       = td_ep%ra_grad
    rla_b_ctl      = td_ep%ra_b_ctl
    rla_sigma_ctl  = td_ep%ra_sigma_ctl

    OPEN(ip_numnam, FILE=td_ep%fileName, FORM='FORMATTED', STATUS='REPLACE')
    !If one is going to read many blocs in the same file, it is recommended to rewind
    !REWIND(ip_numnam)
    il_nctl = td_ep%i_nctl
    WRITE(ip_numnam, NAM_info)!reading the block

    WRITE(ip_numnam, NAM_ep)!reading the block
    CLOSE(ip_numnam)

  END SUBROUTINE write_ep
  
  !>\brief print exchange parameters for diagnostics
  SUBROUTINE print_ep(td_ep)
    TYPE(exchange_param), INTENT(IN) :: td_ep
    CHARACTER(LEN=80)   :: array_rformat
    array_rformat = "(A,"//TRIM( NUM2STR(td_ep%i_nctl) )//RFORMAT//")"
    
    WRITE(*,                 *) 'Mytools::print_ep : exchange_param-----------------------'
    CALL print_var(td_ep%aa_action      , '  Action to be taken (action)    = ')
    CALL print_var(td_ep%obs_fileName   , '  Observation file name......... = ')
    CALL print_var(td_ep%obsgap_fileName, '  Obsgap file Name .......... = ')
    CALL print_var(td_ep%r_mu           , '  Diffusion coefficient (mu)     = ')
    CALL print_var(td_ep%r_sigma        , '  Bell shape sigma      (sigma)  = ')
    CALL print_var(td_ep%r_v0           , '  Vvelocity parameter    (v0)    = ')
    CALL print_var(td_ep%r_omega        , '  Velocity oscillation  (omega)  = ')
    CALL print_var(td_ep%l_amplitude    , '  Bell shape amplitude (amplitu) = ')
    CALL print_var(td_ep%l_location     , '  Bell shape location (location) = ')
    CALL print_var(td_ep%l_sigma        , '  B. shape sigma control?        = ')
    CALL print_var(td_ep%i_nobs_x       , '  Obs count along x direction    = ')
    CALL print_var(td_ep%i_nobs_t       , '  Obs count along time direction = ')
    CALL print_var(td_ep%r_sigmaR       , '  Obs standard deviation(sigmaR) = ')
    CALL print_var(td_ep%i_nctl         , '  Size of the control vector     = ')
    CALL print_var(td_ep%r_cost         , '  Value of the cost function     = ')
    CALL print_var(td_ep%ra_ctl         , '  Control vector           (ctl) = ')
    CALL print_var(td_ep%ra_grad        , '  Gradient of the cost fnc(grad) = ')
    CALL print_var(td_ep%ra_b_ctl       , '  Background of C.vector (b_ctl) = ')
    CALL print_var(td_ep%ra_sigma_ctl   , '  ctl STD            (sigma_ctl) = ')
  END SUBROUTINE print_ep
  
  SUBROUTINE print_os_info(td_os)
    TYPE(obs_structure), INTENT(IN) :: td_os
    
    CALL print_var(td_os%i_nobs      , '  total number of observations    = ')
    IF( ALLOCATED(td_os%ra_real_coord) )&
         CALL print_var(td_os%ra_real_coord, '  real coordinates               = ') 
    IF( ALLOCATED(td_os%ia_int_coord) )&
         CALL print_var(td_os%ia_int_coord, '  realint coordinates            = ') 
  END SUBROUTINE print_os_info

  !>\brief print observation for diagnostics
  SUBROUTINE print_os(td_os)
    TYPE(obs_structure), INTENT(IN) :: td_os
    
    WRITE(*,                 *) 'com_tools::print_obs : obs_structure-----------------------'
    CALL print_var(td_os%obs_fileName, '  Observation file name.......... = ')
    CALL print_os_info(td_os)
    CALL print_var(td_os%ra_obs      , '  observation data............... = ')
    CALL print_var(td_os%ra_sigma    , '  standard deviation in obs error = ')
  END SUBROUTINE print_os

  !>\brief print obsgap for diagnostics
  SUBROUTINE print_os_gap(td_os)
    TYPE(obs_structure), INTENT(IN) :: td_os
    
    WRITE(*,                 *) 'com_tools::print_obs : obs_structure-----------------------'
    CALL print_var(td_os%obsgap_fileName, '  Obs gap file name...... = ')
    CALL print_os_info(td_os)
    CALL print_var(td_os%ra_obsgap   , '  observation data.......... = ')
    CALL print_var(td_os%ra_Rm1      , '  diagonal of the cov matrix = ')
  END SUBROUTINE print_os_gap
  
  
  !>\brief Write 2D array to file
  !<
  SUBROUTINE myio_write_matrix(fileName, rda_A)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(IN) :: rda_A
    CHARACTER(LEN=*)         , INTENT(IN) :: fileName
    INTEGER ib_i, ib_j, il_ios
    INTEGER :: ip_fid = 41

    IF(fileName==SCREEN) THEN
      ip_fid = 6!standard output
      PRINT*, 'rows count = ', size(rda_A, 1)
      PRINT*, 'columns count = ', size(rda_A, 2)
    ELSE
      ip_fid = 41
      OPEN( UNIT = ip_fid, FILE = fileName, STATUS = 'REPLACE', FORM = 'FORMATTED', IOSTAT = il_ios)
      IF (il_ios /= 0) then
        WRITE(* , *) 'Error creating file', fileName
        STOP;
      END IF
    END IF
    PRINT*, "In writeMatrix", LBOUND(rda_A,1), UBOUND(rda_A,1), LBOUND(rda_A,2), UBOUND(rda_A,2)
    !stop
    WRITE(unit=ip_fid, fmt=IFMT) size(rda_A, 1)
    WRITE(unit=ip_fid, fmt=IFMT) size(rda_A, 2)
    DO ib_j = LBOUND(rda_A,2), UBOUND(rda_A,2)
    	DO ib_i = LBOUND(rda_A,1), UBOUND(rda_A,1)
        WRITE(unit=ip_fid, fmt='(E18.8)', advance="no") rda_A(ib_i,ib_j)!"no" to avoid end of line
      END DO
      !WRITE(unit=ip_fid, fmt=*)''! just for adding end of line
    END DO
    IF(fileName/=SCREEN) THEN
      CLOSE(ip_fid )
    END IF
  END SUBROUTINE myio_write_matrix

  SUBROUTINE myio_read_matrix(fileName, rda_A)
    REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT) :: rda_A
    CHARACTER(LEN=*)         , INTENT(IN)  :: fileName
    INTEGER ib_i, ib_j, il_nbRow, il_nbCol, il_ios
    INTEGER , PARAMETER :: ip_fid =615
      
    OPEN( UNIT = ip_fid, FILE = fileName, IOSTAT = il_ios)
    IF (il_ios /= 0) then
      WRITE(* , *) 'Error opening file', fileName
      STOP;
    END IF
    !stop
    READ(UNIT=ip_fid, FMT=IFMT) il_nbRow
    READ(UNIT=ip_fid, FMT=IFMT) il_nbCol
    PRINT*, "In readMatrix, il_nbRow = ", il_nbRow, "; il_nbCol = ", il_nbCol
    DO ib_j = 1, il_nbCol
       DO ib_i = 1, il_nbRow 
          READ(UNIT=ip_fid, FMT='(E18.8)', advance="no") rda_A(ib_i,ib_j)!"no" to avoid going to the next line
          PRINT*, 'row, col', ib_i, ib_j, ' : ', rda_A(ib_i,ib_j)
       END DO
       !READ(unit=ip_fid, fmt=*) !just to skip the end of line
    END DO
    CLOSE(ip_fid )
  END SUBROUTINE myio_read_matrix

  !!read the head of the file: nbRow and nbCol
  SUBROUTINE  myio_readInfo(fileName, id_nbRow, id_nbCol)
    INTEGER , PARAMETER :: ip_fid =616
    CHARACTER(LEN=*)         , INTENT(IN)  :: fileName
    INTEGER, INTENT(OUT) :: id_nbRow, id_nbCol
    INTEGER :: il_ios
    
    OPEN( UNIT = ip_fid, FILE = fileName, IOSTAT = il_ios)
    IF (il_ios /= 0) then
      WRITE(* , *) 'In readInfo : Error opening file', fileName
      STOP;
    END IF
    READ(UNIT=ip_fid, FMT=IFMT) id_nbRow
    READ(UNIT=ip_fid, FMT=IFMT) id_nbCol
    PRINT*, "In readInfo, id_nbRow = ", id_nbRow, "; id_nbCol = ", id_nbCol
    CLOSE(ip_fid )
  END SUBROUTINE myio_readInfo
  
!print_var routines
  SUBROUTINE print_string(ada_val, ada_description)
    CHARACTER(LEN=*), INTENT(IN) :: ada_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    WRITE(*, FMT=DEBUG_AFORMAT) ada_description,ada_val
  END SUBROUTINE print_string
  
  SUBROUTINE print_integer(id_val, ada_description)
    INTEGER, INTENT(IN) :: id_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    WRITE(*, FMT=DEBUG_IFORMAT) ada_description, id_val
  END SUBROUTINE print_integer
  
  SUBROUTINE print_sp_real(rd_val, ada_description)
    REAL(sp), INTENT(IN) :: rd_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    WRITE(*, FMT=DEBUG_RFORMAT) ada_description, rd_val
  END SUBROUTINE print_sp_real
  
  SUBROUTINE print_dp_real(rd_val, ada_description)
    REAL(dp), INTENT(IN) :: rd_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    WRITE(*, FMT=DEBUG_RFORMAT) ada_description, rd_val
  END SUBROUTINE print_dp_real
  
  SUBROUTINE print_logical(ld_val, ada_description)
    LOGICAL, INTENT(IN) :: ld_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    WRITE(*, FMT=DEBUG_LFORMAT) ada_description, ld_val
  END SUBROUTINE print_logical
  
  SUBROUTINE print_integer_array1D(ida_val, ada_description)
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    CHARACTER(LEN=80)   :: array_format

    array_format = "(A,"//TRIM( NUM2STR(SIZE(ida_val)) )//IFORMAT//")"
    
    WRITE(*, FMT=array_format) ada_description, ida_val
  END SUBROUTINE print_integer_array1D
  
  SUBROUTINE print_sp_real_array1D(rda_val, ada_description)
    REAL(sp), DIMENSION(:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    CHARACTER(LEN=80)   :: array_format

    array_format = "(A,"//TRIM( NUM2STR(SIZE(rda_val)) )//RFORMAT//")"
    
    WRITE(*, FMT=array_format) ada_description, rda_val
  END SUBROUTINE print_sp_real_array1D
  
  SUBROUTINE print_dp_real_array1D(rda_val, ada_description)
    REAL(dp), DIMENSION(:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    CHARACTER(LEN=80)   :: array_format

    array_format = "(A,"//TRIM( NUM2STR(SIZE(rda_val)) )//RFORMAT//")"
    
    WRITE(*, FMT=array_format) ada_description, rda_val
  END SUBROUTINE print_dp_real_array1D
  
  SUBROUTINE print_integer_array2D(ida_val, ada_description)
    INTEGER, DIMENSION(:,:), INTENT(IN) :: ida_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    CHARACTER(LEN=80)   :: array_format
    INTEGER :: ibi

    array_format = "(A,"//TRIM( NUM2STR(SIZE(ida_val,2)) )//IFORMAT//")"
    WRITE(*,*)ada_description
    DO ibi = 1, SIZE(ida_val,1)
       WRITE(*, FMT=array_format)'', ida_val(ibi, :)
    END DO
  END SUBROUTINE print_integer_array2D
  
  SUBROUTINE print_sp_real_array2D(rda_val, ada_description)
    REAL(sp), DIMENSION(:,:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    CHARACTER(LEN=80)   :: array_format
    INTEGER :: ibi

    array_format = "(A,"//TRIM( NUM2STR(SIZE(rda_val,2)) )//RFORMAT//")"
    WRITE(*,*)ada_description
    DO ibi = 1, SIZE(rda_val,1)
       WRITE(*, FMT=array_format)'', rda_val(ibi, :)
    END DO
  END SUBROUTINE print_sp_real_array2D
  
  SUBROUTINE print_dp_real_array2D(rda_val, ada_description)
    REAL(dp), DIMENSION(:,:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    CHARACTER(LEN=80)   :: array_format
    INTEGER :: ibi

    array_format = "(A,"//TRIM( NUM2STR(SIZE(rda_val,2)) )//RFORMAT//")"
    WRITE(*,*)ada_description
    DO ibi = 1, SIZE(rda_val,1)
       WRITE(*, FMT=array_format)'', rda_val(ibi, :)
    END DO
  END SUBROUTINE print_dp_real_array2D
!debug routines
  SUBROUTINE debug_string(ada_val, ada_description)
    CHARACTER(LEN=*), INTENT(IN) :: ada_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_string(ada_val, ada_description)
  END SUBROUTINE debug_string
  
  SUBROUTINE debug_integer(id_val, ada_description)
    INTEGER, INTENT(IN) :: id_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_integer(id_val, ada_description)
  END SUBROUTINE debug_integer
  
  SUBROUTINE debug_sp_real(rd_val, ada_description)
    REAL(sp), INTENT(IN) :: rd_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_sp_real(rd_val, ada_description)
  END SUBROUTINE debug_sp_real
  
  SUBROUTINE debug_dp_real(rd_val, ada_description)
    REAL(dp), INTENT(IN) :: rd_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_dp_real(rd_val, ada_description)
  END SUBROUTINE debug_dp_real
  
  SUBROUTINE debug_logical(ld_val, ada_description)
    LOGICAL, INTENT(IN) :: ld_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_logical(ld_val, ada_description)
  END SUBROUTINE debug_logical
  
  SUBROUTINE debug_integer_array1D(ida_val, ada_description)
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description

    IF(LP_DEBUG) CALL print_integer_array1D(ida_val, ada_description)
  END SUBROUTINE debug_integer_array1D
  
  SUBROUTINE debug_sp_real_array1D(rda_val, ada_description)
    REAL(sp), DIMENSION(:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_sp_real_array1D(rda_val, ada_description)
  END SUBROUTINE debug_sp_real_array1D
  
  SUBROUTINE debug_dp_real_array1D(rda_val, ada_description)
    REAL(dp), DIMENSION(:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_dp_real_array1D(rda_val, ada_description)
  END SUBROUTINE debug_dp_real_array1D
  
  SUBROUTINE debug_integer_array2D(ida_val, ada_description)
    INTEGER, DIMENSION(:,:), INTENT(IN) :: ida_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description

    IF(LP_DEBUG) CALL print_integer_array2D(ida_val, ada_description)
  END SUBROUTINE debug_integer_array2D
  
  SUBROUTINE debug_sp_real_array2D(rda_val, ada_description)
    REAL(sp), DIMENSION(:,:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description

    IF(LP_DEBUG) CALL print_sp_real_array2D(rda_val, ada_description)
  END SUBROUTINE debug_sp_real_array2D
  
  SUBROUTINE debug_dp_real_array2D(rda_val, ada_description)
    REAL(dp), DIMENSION(:,:), INTENT(IN) :: rda_val
    CHARACTER(LEN=*), INTENT(IN) :: ada_description
    
    IF(LP_DEBUG) CALL print_dp_real_array2D(rda_val, ada_description)
  END SUBROUTINE debug_dp_real_array2D

END MODULE com_tools
