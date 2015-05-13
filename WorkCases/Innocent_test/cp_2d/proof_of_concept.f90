!> \brief Module user_case, allows user to describe its case by writing th body of subroutines used by the solver.
!! \detail User should provide body of routines defined here. These routines are named user_xxx and are call by the solver.
!! many variables imported from included modules are availaible as global variables.
!! - ne number of equation defining the problems, this is usually equal to the numbers of unknowns variable to solve
!! - ng number of discrete values defining each single unknown variable
!! - dim dimension of the physical space in which the problem is being solved
!! - t current integration time
!! -
!! -
!! -
!! -
!! -
!! -
!! -
!! -
!! -
!! -
!! -
!!
!<
MODULE user_case
  !
  ! Case elliptic poisson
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
  USE debug_tools
  USE randmod
  USE com_tools
  USE gd_tools
  USE gd_toolsadj
  USE regul_tools
  USE regul_toolsadj


  !constants
  !
  ! case specific variables
  !
  INTEGER n_var_vorticity ! start of vorticity in u array
  INTEGER n_var_pressure  ! start of pressure in u array

!!!!!!!!!!!!!!!!!!!
  CHARACTER( LEN=ip_snl ) :: aga_cand_filename, aga_restart_filename, aga_direct_fileName,&
       aga_restart_com_fName, aga_direct_com_fName, aga_cand_com_fName
  REAL(pr) :: rg_costb
  INTEGER, PARAMETER, PRIVATE ::&
    ip_gd_niter = 50,&!!Number of ieteration of the generalized diffusion projection
    ip_log_fId  = 41 !!id of the log file
  !! predefined values
  INTEGER, PARAMETER, PRIVATE ::&
    VARIABLE = 0, COORDINATE = 1, POINT_TYPE = 2, SIGMA = 3&
    , REAL_TYPE = 0, INT_TYPE = 1

  REAL( pr ), PRIVATE ::&
    rg_sigma, rg_v0, rg_omega, rg_alpha, rg_umin&
    , rg_wb& !weighting parameter for the background term of the cost function
    , rg_wg& !weighting parameter for the gradient term of the cost function
    , rg_obs_scale&!> this is a parameter that is used to scale the obsgap over the time dimension with exp(-rg_obs_scale*t)
    , rg_bg_scale&!this is a parameter that is used to scale the axact control variable to define a background
    , rg_nothing! used for debugging and syncronization through parallel_global_sum
  INTEGER :: j_mx_adjoint,&!>maximul level for adjoint model
             j_ctl       ,&!>level for the control vector
             ig_av_config,&  !>configuration of the advection velocity
             ne_direct   ,& !> number of equations in the direct model
             ne_adjoint  ,&     !> number of equations in the adjoint model
             ig_meth!derrivative method
  !INTEGER , PRIVATE, DIMENSION(3) :: iga_Mvector !> Wavelets count at coarse scale
  LOGICAL :: lg_direct ,& !> running the direct model
             lg_adjoint,& !> running the direct model
             lg_restart,& !> says if initial value is read from file
             lg_adapt_on_adjoint,& !> says if the grid should be adapted based on the adjoint variables when solving adjoint problem
             lg_adapt_on_direct,&  !> says if the grid should be adapted based on the direct variables when solving adjoint problem
             lg_interpolation !flag for interpolation in the cost function and adjoint forcing

  REAL(pr), PRIVATE, DIMENSION(3) :: rga_x0
  !>size of the ctl vector in each dimension of the physical space
  !!this var is used for regularization and change of variable
  !<
  INTEGER , PRIVATE, DIMENSION(3) :: iga_nxyzctl

  REAL(pr), PRIVATE, ALLOCATABLE, DIMENSION(:) ::&
    rga_ctl&!the variable rga_ctl is introduced for the purpose of the change of variable
    , rga_ctlb !adjoint
  REAL(pr), PRIVATE, ALLOCATABLE, DIMENSION(:,:) :: rga_forcing ! forcing term of the adjoint equation interpolated to the level of resolution
  INTEGER , PRIVATE, ALLOCATABLE, DIMENSION(:) :: &
    iga_obs_idx& !> observation indices
    , iga_obs_pt  !> observation point type (number of coordinate for wich the obs point is external or at the boundary)
  REAL(pr), PRIVATE :: rg_dxyz_obs
  INTEGER , PRIVATE, ALLOCATABLE, DIMENSION(:) :: iga_ctl_idx !> indices of the control vector (initial condition), these are indices in the vectorized system state (trajectory)
  INTEGER , PRIVATE, ALLOCATABLE, DIMENSION(:, :) :: iga_ctl_coord !> Coordinates of the control vector (initial condition); these are coordinated in the grid (non adaptive)

  TYPE(exchange_param) :: tg_ep !> exchange parameter structure, used to exchange informations between the minimizer and the solver
  TYPE(obs_structure)  :: tg_obs

  !
  ! local variables
  !
  REAL(pr)  :: nu


  LOGICAL :: divgrad

  ! debug flag to be read from .inp file to test database independent interpolation
  LOGICAL, PRIVATE :: test_interpolate
  LOGICAL :: doassym

  INTEGER :: INCLUDE_OBS_BOUNDARIES=0 !0 -> not to include boundary points, 1 -> include them


  !====================================================================================
  !====================================================================================
  !Interface for subroutines in the part of the code that requires algorithmic adjoint

  !!Interface for the broadcast routine, call the MPI broadcast routine
  INTERFACE broadcast
    MODULE PROCEDURE broadcast_real
    MODULE PROCEDURE broadcast_int_vector
    MODULE PROCEDURE broadcast_real_vector
  END INTERFACE broadcast

  !!Interface for the gather routine, call the MPI gather routine
  INTERFACE gather
    MODULE PROCEDURE gather_int
  END INTERFACE gather

  !> Gathering of variable size vectors by the process of rank zero
  !! Interface for the gather routine, call the MPI_gatherv routine
  !! The total number of values to be gathered is known, only the number of values from each process is unknown
  !<
  INTERFACE gatherv
    MODULE PROCEDURE gatherv_int
    MODULE PROCEDURE gatherv_real
  END INTERFACE gatherv

  !******************** Adjoint subroutines ***********************
  !!Interface for the broadcast routine, call the MPI broadcast routine
  INTERFACE broadcastb
    MODULE PROCEDURE broadcastb_real
    MODULE PROCEDURE broadcastb_real_vector
  END INTERFACE broadcastb

  !> Gathering of variable size vectors by the process of rank zero
  !! Interface for the gather routine, call the MPI_gatherv routine
  !! The total number of values to be gathered is known, only the number of values from each process is unknown
  !<
  INTERFACE gathervb
    MODULE PROCEDURE gathervb_real
  END INTERFACE gathervb
  !====================================================================================
  !====================================================================================

CONTAINS

!===========================!
! PARALLEL MODE SUBROUTINES !
!===========================!
#ifdef MULTIPROC
  !> \brief Broadcasts of a real value by the process of rank zero
  !! \param[IN,OUT] id_var value to be broadcasted (for rank zero) and variable to be set (other process)
  !<
  SUBROUTINE broadcast_real(rd_var)
    USE parallel
    IMPLICIT NONE
    REAL(pr), INTENT(INOUT) :: rd_var
    !local variables
    INTEGER :: il_ierr

    CALL MPI_BCAST( rd_var, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_BCAST(CHOICE BUFFER,INTEGER COUNT,INTEGER DATATYPE,INTEGER ROOT, INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE broadcast_real

  !> \brief Adjoint subroutine. See broadcast_real
  !<
  SUBROUTINE broadcastb_real(rd_varb)
    USE parallel
    IMPLICIT NONE
    REAL(pr), INTENT(INOUT) :: rd_varb
    !local variables
    REAL(pr):: rl_tmp
    INTEGER :: il_ierr

    CALL MPI_REDUCE(rd_varb, rl_tmp, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_REDUCE(CHOICE SENDBUF,CHOICE RECVBUF,INTEGER COUNT, INTEGER DATATYPE,INTEGER OP,INTEGER ROOT,INTEGER COMM, INTEGER IERROR)
    rd_varb = 0.0_pr
    IF(par_rank==0) rd_varb = rd_varb + rl_tmp
  END SUBROUTINE broadcastb_real

  !> \brief Broadcasts of a real vector by the process of rank zero
  !! \param[IN,OUT] ida_var vector to be broadcasted (for rank zero) or to be set (other process)
  !<
  SUBROUTINE broadcast_int_vector(ida_var)
    USE parallel
    IMPLICIT NONE
    INTEGER, DIMENSION(:), INTENT(INOUT) :: ida_var
    !local variables
    INTEGER :: il_ierr

    CALL MPI_BCAST( ida_var, SIZE(ida_var), MPI_INTEGER, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_BCAST(CHOICE BUFFER,INTEGER COUNT,INTEGER DATATYPE,INTEGER ROOT, INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE broadcast_int_vector

  !> \brief Broadcasts of a real vector by the process of rank zero
  !! \param[IN,OUT] rd_var vector to be broadcasted (for rank zero) or to be set (other process)
  !<
  SUBROUTINE broadcast_real_vector(rda_var)
    USE parallel
    IMPLICIT NONE
    REAL(pr), DIMENSION(:), INTENT(INOUT) :: rda_var
    !local variables
    INTEGER :: il_ierr

    CALL MPI_BCAST( rda_var, SIZE(rda_var), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_BCAST(CHOICE BUFFER,INTEGER COUNT,INTEGER DATATYPE,INTEGER ROOT, INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE broadcast_real_vector

  !> \brief Broadcasts of a real vector by the process of rank zero
  !! \param[IN,OUT] rd_var vector to be broadcasted (for rank zero) or to be set (other process)
  !<
  SUBROUTINE broadcastb_real_vector(rda_varb)
    USE parallel
    IMPLICIT NONE
    REAL(pr), DIMENSION(:), INTENT(INOUT) :: rda_varb
    !local variables
    REAL(pr), DIMENSION( SIZE(rda_varb) ):: rla_tmp
    INTEGER :: il_ierr

    CALL MPI_REDUCE(rda_varb, rla_tmp, SIZE(rda_varb), MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_REDUCE(CHOICE SENDBUF,CHOICE RECVBUF,INTEGER COUNT, INTEGER DATATYPE,INTEGER OP,INTEGER ROOT,INTEGER COMM, INTEGER IERROR)
    rda_varb = 0.0_pr
    IF(par_rank==0) rda_varb = rda_varb + rla_tmp
  END SUBROUTINE broadcastb_real_vector

  !> \brief Gathering of a single integer value from each process by the process of rank zero
  !! \param[IN] id_var value to send to the process of rank zero
  !! \param[OUT] ida_recvbuf vector to be set with gathered values (meaningful only for rank zero)
  !<
  SUBROUTINE gather_int(id_var, ida_recvbuf)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_var
    INTEGER, DIMENSION(par_size), INTENT(OUT):: ida_recvbuf
    !local variables
    INTEGER :: il_ierr

    CALL MPI_GATHER (id_var, 1, MPI_INTEGER, ida_recvbuf, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_GATHER(CHOICE SENDBUF,INTEGER SENDCOUNT,INTEGER SENDTYPE, CHOICE RECVBUF,INTEGER RECVCOUNT,INTEGER RECVTYPE,INTEGER ROOT, INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE gather_int

  !>Computes the environment used by gatherv
  !! \param[IN] id_sendcnt number of element to be send
  !! \param[OUT] ila_recvcnt vector of number of elements to be received from each process
  !! \param[OUT] ida_displs vector of displacements of data from each process
  !<
  SUBROUTINE gatherv_prepare(id_sendcnt, ida_recvcnt, ida_displs)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_sendcnt
    INTEGER, DIMENSION(par_size), INTENT(OUT) :: ida_recvcnt, ida_displs
    !local variables
    INTEGER :: ibi

    !Gathering the size to be received from each process
    ida_recvcnt = 0
    ida_displs  = 0
    CALL gather_int(id_sendcnt, ida_recvcnt)
    !computing the displacement
    ida_displs(1) = 0
    DO ibi=2, par_size
      ida_displs(ibi) = SUM( ida_recvcnt(1:ibi-1) )! ida_displs(ibi-1) + ida_recvcnt(ibi-1)
    END DO
  END SUBROUTINE gatherv_prepare

  !> \brief Gathering of a variable size integer vectors from processes in the communicator by the process of rank zero
  !! \param[IN] ida_sendbuf vector to send to the process of rank zero
  !! \param[OUT] ida_recvbuf vector to be set with gathered values (meaningful only for rank zero)
  !! The total number of values to be gathered is known, only the number of values from each process is unknown
  !<
  SUBROUTINE gatherv_int(ida_sendbuf, ida_recvbuf)
    USE parallel
    IMPLICIT NONE
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_sendbuf
    INTEGER, DIMENSION(:), INTENT(OUT):: ida_recvbuf
    !local variables
    INTEGER, DIMENSION(par_size) :: ila_recvcnt, ila_displs
    INTEGER :: il_ierr, il_sendcnt

    il_sendcnt = SIZE(ida_sendbuf)
    !prepare environment for the gathering
    CALL gatherv_prepare(il_sendcnt, ila_recvcnt, ila_displs)
    !Gathering the subvectors
    CALL MPI_GATHERV(ida_sendbuf, il_sendcnt, MPI_INTEGER, ida_recvbuf, ila_recvcnt, ila_displs, MPI_INTEGER , 0, MPI_COMM_WORLD, il_ierr)
    !MPI_GATHERV(CHOICE SENDBUF,INTEGER SENDCOUNT,INTEGER SENDTYPE, CHOICE RECVBUF,INTEGER RECVCOUNTS(*),INTEGER DISPLS(*), INTEGER RECVTYPE,INTEGER ROOT,INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE gatherv_int

  !> \brief Gathering of a variable size real vectors from processes in the communicator by the process of rank zero
  !! \param[IN] rda_sendbuf vector to send to the process of rank zero
  !! \param[OUT] ida_recvbuf vector to be set with gathered values (meaningful only for rank zero)
  !! The total number of values to be gathered is known, only the number of values from each process is unknown
  !<
  SUBROUTINE gatherv_real(rda_sendbuf, rda_recvbuf)
    USE parallel
    IMPLICIT NONE
    REAL(pr), DIMENSION(:), INTENT(IN) :: rda_sendbuf
    REAL(pr), DIMENSION(:), INTENT(OUT):: rda_recvbuf
    !local variables
    INTEGER, DIMENSION(par_size) :: ila_recvcnt, ila_displs
    INTEGER :: il_ierr, il_sendcnt

    il_sendcnt = SIZE(rda_sendbuf)
    !prepare environment for the gathering
    CALL gatherv_prepare(il_sendcnt, ila_recvcnt, ila_displs)
    !Gathering the subvectors
    CALL MPI_GATHERV(rda_sendbuf, il_sendcnt, MPI_DOUBLE_PRECISION, rda_recvbuf, ila_recvcnt, ila_displs, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, il_ierr)
    !MPI_GATHERV(CHOICE SENDBUF,INTEGER SENDCOUNT,INTEGER SENDTYPE, CHOICE RECVBUF,INTEGER RECVCOUNTS(*),INTEGER DISPLS(*), INTEGER RECVTYPE,INTEGER ROOT,INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE gatherv_real

  !> \brief Adjoint routine, se the forward one
  SUBROUTINE gathervb_real(rda_sendbufb, rda_recvbufb)
    USE parallel
    IMPLICIT NONE
    REAL(pr), DIMENSION(:), INTENT(INOUT) :: rda_sendbufb
    REAL(pr), DIMENSION(:), INTENT(INOUT):: rda_recvbufb
    !local variables
    INTEGER, DIMENSION(par_size) :: ila_sendcnt, ila_displs
    REAL(pr), DIMENSION(par_size) :: rda_tmp
    INTEGER :: il_ierr, il_recvcnt

    il_recvcnt = SIZE(rda_sendbufb)
    !prepare environment for the gathering
    !for MPI_SCATTERV, SENDCOUNTS plays a role equivalent to RECVCOUNTS in MPI_GATHERV
    CALL gatherv_prepare(il_recvcnt, ila_sendcnt, ila_displs)
    !scattering the vector
    CALL MPI_SCATTERV(rda_recvbufb, ila_sendcnt, ila_displs, MPI_DOUBLE_PRECISION, rda_tmp, il_recvcnt, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, il_ierr)
    IF(par_rank==0) rda_recvbufb = 0.0_pr
    rda_sendbufb = rda_sendbufb + rda_tmp
    !MPI_SCATTERV(CHOICE SENDBUF,INTEGER SENDCOUNTS(*),INTEGER DISPLS(*), INTEGER SENDTYPE,CHOICE RECVBUF,INTEGER RECVCOUNT,INTEGER RECVTYPE, INTEGER ROOT,INTEGER COMM,INTEGER IERROR)
  END SUBROUTINE gathervb_real

!=============================!
! SEQUENTIAL MODE SUBROUTINES !
!=============================!
#else
  SUBROUTINE broadcast_real(rd_var)
    REAL(pr), INTENT(INOUT) ::  rd_var
  END SUBROUTINE broadcast_real

  SUBROUTINE broadcastb_real(rd_varb)
    REAL(pr), INTENT(INOUT) :: rd_varb
  END SUBROUTINE broadcastb_real

  SUBROUTINE broadcast_int_vector(ida_var)
    INTEGER, DIMENSION(:), INTENT(INOUT) ::  ida_var
  END SUBROUTINE broadcast_int_vector

  SUBROUTINE broadcast_real_vector(rda_var)
    REAL(pr), DIMENSION(:), INTENT(INOUT) ::  rda_var
  END SUBROUTINE broadcast_real_vector

  SUBROUTINE broadcastb_real_vector(rda_varb)
    REAL(pr), DIMENSION(:), INTENT(INOUT) :: rda_varb
  END SUBROUTINE broadcastb_real_vector

  SUBROUTINE gather_int(id_var, ida_recvbuf)
    INTEGER, INTENT(IN) ::  id_var
    INTEGER, DIMENSION(:), INTENT(OUT):: ida_recvbuf

    ida_recvbuf(1)=id_var
  END SUBROUTINE gather_int

  SUBROUTINE gatherv_int(ida_sendbuf, ida_recvbuf)
    INTEGER, DIMENSION(:), INTENT(IN) ::  ida_sendbuf
    INTEGER, DIMENSION(:), INTENT(OUT)::  ida_recvbuf

    ida_recvbuf( 1:SIZE(ida_sendbuf) ) = ida_sendbuf
  END SUBROUTINE gatherv_int

  SUBROUTINE gatherv_real(rda_sendbuf, rda_recvbuf)
    REAL(pr), DIMENSION(:), INTENT(IN) ::  rda_sendbuf
    REAL(pr), DIMENSION(:), INTENT(OUT)::  rda_recvbuf

    rda_recvbuf( 1:SIZE(rda_sendbuf) ) = rda_sendbuf
  END SUBROUTINE gatherv_real

  SUBROUTINE gathervb_real(rda_sendbufb, rda_recvbufb)
    REAL(pr), DIMENSION(:), INTENT(INOUT) :: rda_sendbufb
    REAL(pr), DIMENSION(:), INTENT(INOUT):: rda_recvbufb

    rda_sendbufb = rda_sendbufb + rda_recvbufb( 1:SIZE(rda_sendbufb) )
    rda_recvbufb( 1:SIZE(rda_sendbufb) ) = 0.0_pr
  END SUBROUTINE gathervb_real
#endif

  !
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exeact solution exists to compare to during the run.
  ! We also set the variable names that are used when the result files are written.
  !
  ! The following variables must be setup in this routine:
  !
  !
  ! n_integrated     ! first n_integrated eqns will be acted on for time integration
  ! n_var_additional !
  ! n_var
  !
  !
  !
  !
  SUBROUTINE  user_setup_pde ( VERB )
!     USE wlt_vars
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    LOGICAL :: do_verb
    INTEGER :: i, ibi
    CHARACTER(LEN=50) :: ala_tmp

!     INTEGER :: trnsf_type, &
!          nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low, &
!          nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high

    do_verb = .TRUE.
    IF (PRESENT(VERB)) do_verb = VERB

    IF (do_verb) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE Elliptic '
       PRINT *, '*****************************************************'
    END IF

    n_integrated = 2 ! dim

    n_var_additional = dim-1 !advection velocity, physical space only

    n_var = n_integrated + n_var_additional !--Total number of variables

    n_var_exact = 0 ! 0 <--> No exact solution

    n_var_pressure  = n_integrated + 1 ! ! no pressure

    !DATA ASSIMILATION
    ne_direct  = 1 ! number of variables in the direct model
    ne_adjoint = 1 ! number of variables in the adjoint model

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
    WRITE (u_variable_names(1), u_variable_names_fmt)  'u'
    WRITE (u_variable_names(2), u_variable_names_fmt)  'p'
    !Advection velocity
    DO ibi = 1, dim-1
       ala_tmp = ""
       WRITE( ala_tmp, FMT="(A,I1)") 'w', ibi
       WRITE (u_variable_names(n_integrated + ibi), u_variable_names_fmt) TRIM(ala_tmp)
    END DO
    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! Setup which components we will base grid adaptation on.    !
    !** Adaption strategy
    !** Always adapt on direct variables when solving the direct problem
    !** Adjoint variable, adapt on adjoint variable only when solving the adjoint problem
    !**** CASE 1 : solving direct and adjoint problems separately
    !****** CASE 1.1 adjoint run on new mesh, adapt only on adjoint variable
    !******** lg_adapt_on_adjoint = T
    !******** lg_adapt_on_direct  = F
    !****** CASE 1.2 adjoint run on old mesh, adapt only on direct variable
    !******** lg_adapt_on_adjoint = F
    !******** lg_adapt_on_direct  = T, direct variable loaded from file
    !****** CASE 1.3 adjoint run on mixte mesh, adapt on both adjoint and direct variables
    !******** lg_adapt_on_adjoint = T
    !******** lg_adapt_on_direct  = T, direct variable loaded from file
    !**** CASE 2 : solving direct and adjoint problems simultaneously, always adapt on direct variables
    !****** CASE 2.1 Adaption on adjoint variable
    !******** lg_adapt_on_adjoint = T
    !****** CASE 2.2 No adaption on adjoint variable
    !******** lg_adapt_on_adjoint = F

    !We adapt on adjoint var when solving the adjoint problem and when explicitely asked to do so.
    !We adapt on direct  var when solving the direct  problem or  when explicitely asked to do so or if no adaption is explicitely set
    !Initial adaption at first time level
    n_var_adapt(1,0) = (lg_direct .OR. lg_adapt_on_direct )
    n_var_adapt(2,0) = (lg_adjoint.AND.lg_adapt_on_adjoint)
    !--After first time step adapt on
    n_var_adapt(1,1) = (lg_direct .OR. lg_adapt_on_direct ).OR.(.NOT.lg_adapt_on_adjoint)
    n_var_adapt(2,1) = (lg_adjoint.AND.lg_adapt_on_adjoint)
    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate(1:n_var,0) = .TRUE.

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var,1) = .TRUE.

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln(:,0:1) = .TRUE.



    !
    ! setup which variables we will save the solution
    !
    n_var_save(:) = .TRUE. ! save all for restarting code


    ! Setup which variables are required on restart
    !
    n_var_req_restart = .FALSE.
    n_var_req_restart(1:n_integrated) = .TRUE.


    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = 0 ! MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array of we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid
    !
    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    IF (do_verb) THEN
       PRINT *, 'n_integrated = ',n_integrated
       PRINT *, 'n_var = ',n_var
       PRINT *, 'n_var_exact = ',n_var_exact
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF


!     IF (doassym) THEN
!        !**************** Predefine maximum assymetry allowed ***********************************
!        !CALL set_max_assymetry   ! from wlt_vars module
!
!        nd_assym_high        = 2 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high                                     %
!        nd_assym_bnd_high    = 3 !n_diff+1 !MAX(1,n_diff)!1 !1 !  Nd_assym_bnd_high                                 %
!        nd2_assym_high       = 2 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high                                    %
!        nd2_assym_bnd_high   = 4 !n_diff+2 !MAX(2,n_diff)   !1 !  Nd2_assym_bnd_high                                %
!        nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low                                      %
!        nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low                                  %
!        nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low                                     %
!        nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low                                 %
!        !**********************************************************************************
!
!        nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
!        nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/)
!        nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
!        nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/)
!
!        DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
!           n_assym_prdct(:,i)     = 2 !  N_assym_prdct for regualr wavelet transform       %
!           n_assym_prdct_bnd(:,i) = 3 !  N_assym_prdct_bnd for regualr wavelet transform   %
!           n_assym_updt(:,i)      = 2 !  N_assym_updt for regualr wavelet transform        %
!           n_assym_updt_bnd(:,i)  = 3 !  N_assym_updt_bnd for regualr wavelet transform    %
!        END DO
!     END IF

  END SUBROUTINE  user_setup_pde

  !> \brief read input variables from input file ("case_name"_pde.inp)
  !!
  !! \detail
  !! Read input from "case_name"_pde.inp file
  !! case_name is in string file_name read from command line
  !! in read_command_line_input()
  !! \note Make sure that the variable file_gen is not overwritten unintentionally after call to this routine.
  !<
  SUBROUTINE user_read_input()
    USE io_3d_vars
    USE parallel                      ! par_size
    IMPLICIT NONE
    INTEGER il_dim, il_ctlSize, il_obs_level
    CHARACTER(LEN=255) :: ala_command, ala_restart_fName
    CHARACTER (LEN=4) :: p_string
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: rla_ctl_tmp
    lg_restart = .FALSE.
    CALL debug(par_rank, 'Entering user_read_input, process ', tag=dTRACE)

    j_mx_adjoint = j_mx
    call input_integer ('j_mx_adjoint',j_mx_adjoint,'default', ' j_mx_adjoint: j_IC is set to j_mx_adjoint')
    !call input_real ('nu',nu,'stop', ' nu: viscosity coefficient')
    call input_logical ('lg_adapt_on_adjoint', lg_adapt_on_adjoint, 'stop', ' : adap grid based on adjoint var when solving adjoint pb?')
    call input_logical ('lg_adapt_on_direct',  lg_adapt_on_direct,  'stop', ' : adap grid based on direct var when solving adjoint pb?')
    call input_logical ('lg_interpolation', lg_interpolation, 'stop', ' : interpole for cost function and adjoint forcing?')
    call input_real ('rg_alpha', rg_alpha, 'stop', ' : amplitude of the bell shape')
    call input_real ('rg_omega', rg_omega, 'stop', ' : 2*PI')
    call input_real ('rg_obs_scale', rg_obs_scale, 'stop', ' : obsgap scale factor')
    call input_real ('rg_bg_scale', rg_bg_scale, 'stop', ' : background scale factor')
    call input_real ('rg_wb', rg_wb, 'stop', ' : background regularization weighting term')
    call input_real ('rg_wg', rg_wg, 'stop', ' : gradient regularization weighting term')
    call input_integer ('j_obs_sample', il_obs_level, 'stop', ' : observations sampling level')
    rg_umin = 0.0_pr!to be read from input file if necessary
    !Parameters relative to the dimentionality of the problem
    SELECT CASE(dim)
       CASE (2)
          CALL input_real_vector ('rga_x0_2d', rga_x0, dim, 'stop', ' : location of the center of the bell shape')
          call input_real ('rg_v0_2d',    rg_v0,    'stop', ' : advection velocity factor')
          call input_real ('rg_sigma_2d', rg_sigma, 'stop', ' : std deviation of the Gaussian function')
          call input_real ('nu_2d', nu, 'stop', ' : diffusion coef')
          call input_integer ('ig_av_config_2d',ig_av_config,'default', ' ig_av_config: configuration of the advection velocity')
       CASE (3)
          CALL input_real_vector ('rga_x0_3d', rga_x0, dim, 'stop', ' : location of the center of the bell shape')
          call input_real ('rg_v0_3d',    rg_v0,    'stop', ' : advection velocity factor')
          call input_real ('rg_sigma_3d', rg_sigma, 'stop', ' : std deviation of the Gaussian function')
          call input_real ('nu_3d', nu, 'stop', ' : diffusion coef')
          call input_integer ('ig_av_config_3d',ig_av_config,'default', ' ig_av_config: configuration of the advection velocity')
    END SELECT
    CALL debug(par_rank, '  all input read...., par_rank= ')
    j_ctl = min(j_zn,j_mx)
    iga_nxyzctl(1:dim) = Mxyz(1:dim)*2**(j_zn-1)+1-prd(1:dim)

    !call input_real ('', , 'stop', ' : obs error standard deviation')
    !CALL input_real_vector ('', , , 'stop', ' : control params')!model

    CALL read_ep_data(tg_ep, EP_DATA, RTIME_FILE)
    CALL debug(par_rank, '  exchange parameters read...., par_rank= ',tag=dALLWAYS)
    IF(par_rank==0)THEN
      CALL debug(tg_ep%aa_solver_action, '  tg_ep%aa_solver_action = ',tag=dALLWAYS)
      CALL debug('  ================================================ ',tag=dALLWAYS)
      CALL debug('  ================================================ ',tag=dALLWAYS)
      CALL debug('  ================================================ ',tag=dALLWAYS)
      CALL debug('  ================================================ ',tag=dALLWAYS)
      CALL debug('  ================================================ ',tag=dALLWAYS)
    END IF
    CALL parallel_global_sum(real=rg_nothing)
    il_ctlSize = get_ctlSize(tg_ep)
    ALLOCATE( rga_ctl(il_ctlSize) )
    IF( par_size ==1 )THEN !sequential mode
       aga_restart_filename = TRIM(res_path)//TRIM(tg_ep%restart_filename)//'.res'
       aga_cand_filename    = TRIM(res_path)//TRIM(tg_ep%restart_candidate)//'.res'
       aga_direct_fileName  = TRIM(res_path)//TRIM(tg_ep%direct_fileName)//'.res'
    ELSE!=> parallel mode
       WRITE(p_string, '(I4)') par_rank
       p_string = ADJUSTL(p_string)
       aga_restart_filename = TRIM(res_path)//TRIM(tg_ep%restart_filename)//'.p'//TRIM( p_string )//'.res'
       aga_restart_com_fName= TRIM(res_path)//TRIM(tg_ep%restart_filename)//'.com.res'
       aga_cand_filename    = TRIM(res_path)//TRIM(tg_ep%restart_candidate)//'.p'//TRIM( p_string )//'.res'
       aga_cand_com_fName   = TRIM(res_path)//TRIM(tg_ep%restart_candidate)//'.com.res'
       aga_direct_fileName  = TRIM(res_path)//TRIM(tg_ep%direct_fileName)//'.p'//TRIM( p_string )//'.res'
       aga_direct_com_fName = TRIM(res_path)//TRIM(tg_ep%direct_fileName)//'.com.res'
    END IF

    rga_ctl = tg_ep%ra_dctl

    !!!!!!!!!!!!!!!!!!!!!!
    IF ( tg_ep%aa_solver_action == MAKE_ADMT ) THEN
       !saving ctl
       ALLOCATE( rla_ctl_tmp( get_ctlSize(tg_ep) ) )
       rla_ctl_tmp  = tg_ep%ra_dctl
       tg_ep%ra_dctl = rga_ctl
       CALL write_ep_data( tg_ep, ACTL_DATA, OUTPUT_FILE, 'Solver, CTL for ADMT' )
       !restauring CTL
       tg_ep%ra_dctl = rla_ctl_tmp
    END IF
    !!!!!!!!!!!!!!!!!!!!!!!!!
    tg_obs%obs_fName  = make_fileName(OBS_DATA,  INPUT_FILE)
    tg_obs%ogap_fName = make_fileName(OGAP_DATA, RTIME_FILE)

    IF(par_rank==0) CALL debug(500, '  here....  ')

    lg_direct  = .FALSE.
    lg_adjoint = .FALSE.
    SELECT CASE(tg_ep%aa_solver_action)
    CASE (RUN_NOTHING)!Nothing to do, the minimizer is moving to the next iteration
       !copy the candidate restart file to the restart file
       IF(par_rank==0) CALL debug('', 'In user_read_input: copying the restart file here')
       !replaces the restart file only if there was a single simulation in the DA iteration.
       !In this case, we are sure that we have a good approximation of the solution.
       !Otherwise, we are not even sure if the last simulation was successful;
       !in which case, the solver should be run with the CTL provided by the DA driver to provide the good restart, this is time consumming
       !in any case, the first restart file is saved at the initialization of the DA process with the background.
       !so that we are always sure that there is a good restart file.
       IF(tg_ep%i_nsimul_in_iter<=1)THEN
          ala_command = 'cp -p '//TRIM(aga_cand_filename)//' '//TRIM(aga_restart_filename)
          IF( (par_size>1).AND.(par_rank==0) ) THEN
              CALL SYSTEM( 'cp -p '//TRIM(aga_cand_com_fName)//' '//TRIM(aga_restart_com_fName) )
          END IF
          !IF(par_rank==0) CALL debug(ala_command, 'Running: ')
          CALL SYSTEM( ala_command )
       END IF
       !IF(par_rank==0) CALL debug('', 'Done')
       IF(par_rank==0) CALL debug('', 'In user_read_input: minimizer moving to the next iteration',tag=dALLWAYS)
       !this is fine. When running for nothing, we only want the solver to save the restart file and stop
       CALL parallel_finalize
       STOP
    CASE (RUN_COSTGRAD) !cost function and its gradient recquired simultaneously
       lg_direct  = .TRUE.
       lg_adjoint = .TRUE.
       CALL init_costgrad()
       file_gen = TRIM(file_gen)//'costgrad.'
    CASE (RUN_COST) !cost function recquired
       lg_direct = .TRUE.
       CALL init_cost()
       file_gen = TRIM(file_gen)//'cost.'
    CASE (RUN_GRADIENT) !gradient of the cost function recquired
       lg_adjoint = .TRUE.
       CALL init_grad()
       CALL adjoint_zeroing()
       file_gen = TRIM(file_gen)//'grad.'
    CASE (MAKE_OBS) !make observations for twin experiments
       lg_direct = .TRUE.
       CALL init_twin_obs(il_obs_level, oob=.FALSE.)
       file_gen = TRIM(file_gen)//'obs.'
    CASE (MAKE_CTL)! generates a control vector, the true trajectory and the true obs
      CALL make_zero_ctl(tg_ep)
      CALL parallel_finalize
      STOP
    CASE (MAKE_BG)! generates and saves a zero background control vector
      CALL make_zero_bg(tg_ep)
      !CALL make_bg_from_ctl(tg_ep, 0.8)
      CALL parallel_finalize
      STOP
    CASE (RUN_DIRECT) ! direct model run recquired
       lg_direct = .TRUE.
       file_gen = TRIM(file_gen)//'direct.'
       !IF(par_rank==0) CALL debug(TRIM(tg_ep%aa_solver_action), 'In user_read_input: nothing to do for: '
    CASE (MAKE_ADMT) ! analysed direct model trajectory, after minimization
       lg_direct = .TRUE.
       file_gen = TRIM(file_gen)//'analysis.'
       !IF(par_rank==0) CALL debug(TRIM(tg_ep%aa_solver_action), 'In user_read_input: nothing to do for: '
    CASE (RUN_ADJOINT)! adjoint model run recquired
       lg_adjoint = .TRUE.
       !CALL init_adjoint()
       !CALL adjoint(...)
       file_gen = TRIM(file_gen)//'adjoint.'
       !IF(par_rank==0) CALL debug(TRIM(tg_ep%aa_solver_action), 'In user_read_input: nothing to do for: ')
    CASE DEFAULT
       IF(par_rank==0) CALL debug(TRIM(tg_ep%aa_solver_action), 'In user_read_input: nothing to do for: ')
       CALL parallel_finalize
       STOP
    END SELECT

    IF(.not.lg_direct .AND. lg_adjoint) j_IC = MAX(j_zn,j_mx_adjoint)

    SELECT CASE(tg_ep%aa_solver_action)
      CASE(RUN_COST,RUN_COSTGRAD, MAKE_ADMT)
        IF( tg_ep%l_restart_from_previous.AND.(.NOT.tg_ep%l_first_simul) )THEN
          ala_restart_fName = tg_ep%restart_fileName
          lg_restart = .TRUE.
        END IF
      CASE (RUN_GRADIENT, RUN_ADJOINT) !gradient of the cost function recquired
        ala_restart_fName = tg_ep%direct_fileName
        lg_restart = .TRUE.
      CASE DEFAULT
      !nothing to do
    END SELECT

    IF(lg_restart)THEN
      !setting the initialization from the previous run
      !set the restarts parameters
      IC_restart_mode = 3! restart from IC
      IC_restart_station = 0! should set other value to keep trace of the evolution
      IF( par_size == 1 )THEN !sequential mode
          IC_filename = TRIM(res_path)//TRIM(ala_restart_fName)//'.res'!
      ELSE
          IC_filename = TRIM(res_path)//TRIM(ala_restart_fName)//'.p0.res'!
      END IF
       !--------------------------- RESETTING PARAMETERS ASSOCIATED WITH ic_restart_mode  -------------------
       ! for transition to IC_restart_mode
       IC_restart = .FALSE.
       IC_from_file = .FALSE.
       IF (IC_restart_mode /= -1) THEN ! IC_restart_mode is not used in .inp file
          IF (par_rank.EQ.0) THEN
             PRINT *, ' '
             PRINT *, 'Thank you for using IC_restart_mode instead of IC_restart/IC_restart_from_file'
             PRINT *, ' '
          END IF
          SELECT CASE (IC_restart_mode)
          CASE (1:2)                          ! hard/soft restart
             IC_restart = .TRUE.
          CASE (3)                            ! restart from IC
             IC_from_file = .TRUE.
          END SELECT
       END IF
       IF (IC_restart.OR.IC_from_file) THEN
          IC_file_fmt = 0
          IC_adapt_grid = .TRUE.
          IC_SINGLE_LOOP = .FALSE.
          IC_filename = ADJUSTL(IC_filename)
       END IF
    END IF
!     doassym = .FALSE.
!     call input_logical ('doassym',doassym,'default', 'doassym: T to modify assym parameters in user_code')
    IF(par_rank==0) CALL debug(par_rank, 'Exiting user_read_input ***********************************', tag=dTRACE)
  END SUBROUTINE user_read_input

  !> Set the exact solution for comparison to the simulated solution
  !!
  !! \param[in,out] u state variable for exact solution, array to fill in the exact solution
  !! \param[in] nlocal number of active wavelets
  !! \param[in] ne_local total number of equations
  !! \param[in] t time of current time step
  !! \param[in] l_n_var_exact_soln_index index into the elements of u for which we need to find the exact solution
  !<
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)

!      u=1.0_pr/(SQRT(1.0_pr+2.0_pr*nu*t/sigma**2))
  END SUBROUTINE  user_exact_soln

  !< \brief Computes initial condition for the first variable of the direct problem
  !! \param[in] id_ng size of the state vector
  !! \details
  !! uses the global variables x and rg_sigma
  !>
  SUBROUTINE direct_initial_condition(rda_u)
    IMPLICIT NONE
    REAL(KIND=pr), INTENT(INOUT), DIMENSION(:) :: rda_u
    INTEGER :: idim
    REAL(KIND=pr), DIMENSION(nwlt) :: dummy
    CALL extract_ctl_idx(j_lev)
    IF(.NOT.lg_restart)THEN
       IF(tg_ep%l_run_from_ctl)THEN
          !IF(par_rank==0) CALL debug(10, 'In direct_initial_condition: here ...... ')
          WHERE(iga_ctl_idx > 0)
             rda_u(iga_ctl_idx) = rga_ctl + tg_ep%ra_b_ctl
          END WHERE
          !IF(par_rank==0) CALL debug(20, 'In direct_initial_condition: here ...... ')
       ELSE
          dummy = 0.0_pr
          DO idim = 1, dim-1
             dummy = dummy + ( x(:, idim) - rga_x0(idim) )**2
          END DO
          WHERE(iga_ctl_idx > 0)
             rda_u(iga_ctl_idx) = rg_umin + rg_alpha*exp(-dummy(iga_ctl_idx)/(2.0_pr * rg_sigma**2) )
          END WHERE
       END IF
    END IF
  END SUBROUTINE direct_initial_condition

  !> Computes initial condition, this is the system state at initial
  ! time
  !! \param[in, out] u sytem state
  !! \param[in] nlocal number of grid point in each single variable
  !!  of the system state
  !! \param[in] ne_local number of equation in the system of PDE
  !! \param[in] t_local time associated to the initial condition
  !! \param[in] scl [to be specified]
  !! \param[in] scl_fltwt [to be specified]
  !! \param[in, out] iter [to be specified]
  !!
  !! \detail here this routine is used as the driver for the
  !!  minimizer algorithm
  !<
  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local,&
       & scl, scl_fltwt, iter)
    USE parallel
    IMPLICIT NONE
    INTEGER  , INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while
    !  adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    REAL (pr), INTENT (IN)   :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(ne_local) :: scl_u
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: eq1, eq2, il_neq!number of equations to be solve, just
    ! for test purposes.
    LOGICAL, SAVE :: ll_fisrtCall = .TRUE.

    CALL debug('', 'Entering user_initial_conditions  *******************************', tag=dALLWAYS)
    clip = 0 !no clipping for Dirichlet BC
    IF (ll_fisrtCall.AND. (.NOT.lg_restart)) THEN
       CALL direct_initial_condition( u(:, 1) )
       u(:, 2) = 0.0_pr
    END IF
    ll_fisrtCall = .FALSE.
    scl_u = 1.0_pr

    f = 0.0_pr
    f = Laplace_rhs (u, nlocal, ne_local, HIGH_ORDER)

    IF(lg_direct .AND. lg_adjoint)THEN  !both direct and adjoint
       ! simulation required
       eq1 = 1
       eq2 = 2
    ELSE IF(lg_direct)THEN !only direct simulation required, when
       ! called by the routine <cost>
       eq1 = 1
       eq2 = 1
    ELSE IF(lg_adjoint) THEN !only adjoint required, when called by the routine <costb>
       eq1 = 2
       eq2 = 2
       scl_u = 100.0_pr
    ELSE
       IF(par_rank==0) CALL debug('', 'Nothing to do********************************')
       CALL parallel_finalize
       STOP
    END IF

    il_neq = eq2 - eq1 + 1
    IF(par_rank==0)THEN
      CALL debug('', 'In user_initial_conditions : calling Linsolve ***2')
      CALL debug(scl, '    scl = ')
      CALL debug(SHAPE(u), '  SHAPE(u) = ', tag=dALLWAYS)
      CALL debug(SHAPE(u(:, eq1:eq2)), '  SHAPE(u(:, eq1:eq2)) = ', tag=dALLWAYS)
      CALL debug(SHAPE(f), '  SHAPE(f) = ', tag=dALLWAYS)
      CALL debug(SHAPE(f(:, eq1:eq2)), '  SHAPE(f(:, eq1:eq2)) = ', tag=dALLWAYS)
      CALL debug(nlocal, '  nlocal  = ', tag=dALLWAYS)
      CALL debug(il_neq, '  il_neq  = ', tag=dALLWAYS)
    END IF
    !tol2 = 1.0d-9
    IF(par_rank==0) CALL debug(tol2, 'In user_initial_conditions tol2 = ', tag=dALLWAYS)
    CALL Linsolve ( u(:, eq1:eq2), f(:, eq1:eq2), tol2, nlocal,&
         & il_neq, clip, Laplace, Laplace_diag, SCL=scl_u )  !
    IF(par_rank==0) CALL debug(tol2, 'In user_initial_conditions tol2 = ', tag=dALLWAYS)
    IF(par_rank==0) CALL debug('', 'In user_initial_conditions : after Linsolve ***')

     IF(par_rank==0) CALL debug('', 'Exiting user_initial_conditions  *******************************', tag=dALLWAYS)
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

    INTEGER :: ie, ii, shift
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    !
    ! There are periodic BC conditions
    !


  END SUBROUTINE user_algebraic_BC

  !> \brief
  !!
  !<
  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev,&
       & meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE user_algebraic_BC_diag

  !> \brief
  !!
  !<
  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, ii, shift
    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE user_algebraic_BC_rhs

  !> \brief
  !!
  !<
  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    !------------ not used in this case

  END SUBROUTINE user_project

  !> \brief Computes the advection velocity
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] id_nlocal
  !! \detail computes the advection velocity field on the grid
  !!  associate to jlev wavelet decomposition
  !<
  FUNCTION advection_velocity(id_jlev, id_nlocal)RESULT(rla_v)
    USE general_constant
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_jlev
    INTEGER, INTENT(IN) :: id_nlocal
    REAL (pr), DIMENSION ( id_nlocal, dim-1 ) :: rla_v !spatial
    ! advection velocity field. No component in the time direction,
    !  to be adapted according to the number of spatial dimensions
    INTEGER :: ibi, face_type, nloc, j, wlt_type, j_df, k, i, ii, id,&
         & vshift
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL(KIND=pr) :: rl_omega, rl_rvm, rl_tmp, r0_tmp, r_del
    REAL(KIND=pr), DIMENSION(dim) :: rla_vc!cordinate of the vortex center

    rl_omega = 2.0_pr*rp_pi

    i_p_face(0) = 1
    DO ibi=1,dim
       i_p_face(ibi) = i_p_face(ibi-1)*3
    END DO
    SELECT CASE (ig_av_config)
       CASE (2,3)
          rla_vc = ( xyzlimits(1,:) + xyzlimits(2,:) )/2.0_pr
          rl_rvm = SQRT( ( xyzlimits(2,1) - xyzlimits(1,1) )**2 + ( xyzlimits(2,2) - xyzlimits(1,2) )**2 )/10.0_pr
       CASE DEFAULT

    END SELECT
    !computing advection velocity
    DO j = 1, id_jlev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             !face = INT(MOD(face_type,i_p_face(1:dim))
             !/i_p_face(0:dim-1))-1
             DO j_df = j, j_lev
                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                   ii = i+ indx_DB(id_jlev,wlt_type,face_type,j)%shift
                   id = 1
                   vshift=(id-1)*id_nlocal
                   SELECT CASE(ig_av_config)
                      CASE(1)
                         rla_v(vshift+ii, :) = rg_v0*sin( rl_omega&
                              &*x(i,dim) )
                      CASE (2)!vortex for 2D+time
                         IF(dim==3) THEN
                            rla_v(vshift+ii, 1) = u_init( x(i,1), x(i,2), rla_vc(1), rla_vc(2), rg_v0, rl_rvm)
                            rla_v(vshift+ii, 2) = v_init( x(i,1), x(i,2), rla_vc(1), rla_vc(2), rg_v0, rl_rvm)
                         ELSE
                            IF(par_rank==0) CALL debug('In advection_velocity: vortex configuration of advection velocity defined only for 2D+time')
                            CALL parallel_finalize
                            STOP
                         END IF
                      CASE (3)!rotation for 2D+time
                         IF(dim==3) THEN
                            r0_tmp = MINVAL(( xyzlimits(2,1:dim-1) - xyzlimits(1,1:dim-1) )/2.0_pr)
                            r0_tmp = MAX(0.5_pr*r0_tmp,r0_tmp-8.0_pr*MINVAL(h(j_lev,1:dim-1)))
                            r_del = 4.0_pr*MINVAL(h(j_lev,1:dim-1))
                            rl_tmp = SQRT((  x(i,2) -  rla_vc(2) )**2 + ( x(i,1) -  rla_vc(1) )**2)
                            rl_tmp = 0.5_pr*(1.0_pr- TANH((rl_tmp-r0_tmp)/r_del))
                            rla_v(vshift+ii, 1) = -( x(i,2) -  rla_vc(2) )*rl_omega*rl_tmp
                            rla_v(vshift+ii, 2) =  ( x(i,1) -  rla_vc(1) )*rl_omega*rl_tmp
                         ELSE
                            IF(par_rank==0) CALL debug('In advection_velocity: rotation configuration of advection velocity defined only for 2D+time')
                            CALL parallel_finalize
                            STOP
                         END IF
                      CASE DEFAULT
                         IF(par_rank==0) CALL debug('In advection_velocity : Undefined configuration for advection velocity')
                         CALL parallel_finalize
                         STOP
                   END SELECT
                END DO
             END DO
          END DO
       END DO
    END DO
  END FUNCTION advection_velocity

  !> \brief direct model equation
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] rda_u state variable
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION direct(id_jlev, rda_u, id_ng, id_neq, id_meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION ( id_ng*id_neq ), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION ( id_ng*id_neq ) :: direct
    REAL (pr), DIMENSION ( id_ng, dim-1 ) :: rla_v!spatial advection velocity field. No component in the time direction, to be adapted according to the number of spatial dimensions

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_neq,id_ng, dim) :: dub, du, d2u
    REAL (pr), DIMENSION (id_neq,id_ng, dim) :: du_dummy! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !IF(par_rank==0) CALL debug('', ' direct starting <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<')
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_fast (rda_u, dub, du_dummy, id_jlev, id_ng, meth_backward, 10, id_neq, 1, id_neq)!first order derivatives for direct model, for time dimension

    CALL c_diff_fast (rda_u, du , d2u     , id_jlev, id_ng, meth_central , 11, id_neq, 1, id_neq)!first order der and laplacian for spatial dimensions
    rla_v = advection_velocity(id_jlev, id_ng)
    !****first equation of the  direct model
    ie = 1
    shift=(ie-1)*id_ng
    direct(shift+1:shift+Nwlt_lev(id_jlev,1)) = dub(ie, 1:Nwlt_lev(id_jlev,1), dim) !time dimension
    DO idim = 1, dim-1
       direct(shift+1:shift+Nwlt_lev(id_jlev,1)) = direct(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            - nu*d2u(ie, 1:Nwlt_lev(id_jlev,1), idim)&
            + rla_v( 1:Nwlt_lev(id_jlev,1), idim )*du( ie ,1:Nwlt_lev(id_jlev,1),idim)
    END DO

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1

       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! D + t = dim
             IF( .NOT.(SUM(ABS(face(1:dim-1))) == 0))THEN ! BC only
                direct(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))    !Boundaries conditions
             ELSE IF( SUM(ABS(face(1:dim-1))) == 0 .AND. face(dim) == -1 )THEN ! IC only
                direct(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))    !Initial Conditions, no boundary points
             END IF
          END IF

       END IF
    END DO
    !IF(par_rank==0) CALL debug('', ' direct ending <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<')
  END FUNCTION direct

  !> \brief adjoint model equation
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] rda_u state variable
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION adjoint(id_jlev, rda_u, id_ng, id_neq, id_meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION ( id_ng*id_neq ), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION ( id_ng*id_neq ) :: adjoint
    REAL (pr), DIMENSION ( id_ng, dim-1 ) :: rla_v!spatial advection velocity field. No component in the time direction, to be adapted according to the number of spatial dimensions

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_neq,id_ng, dim) :: duf, du, d2u
    REAL (pr), DIMENSION (dim-1, id_ng, dim) :: dv!
    REAL (pr), DIMENSION (dim-1, id_ng, dim) :: du_dummy! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !IF(par_rank==0) CALL debug('', ' adjoint starting vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv ')
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_fast (rda_u, duf, du_dummy, id_jlev, id_ng, meth_forward , 10, id_neq, 1, id_neq)!first order derivatives for adjoint model, for time dimension
    CALL c_diff_fast (rda_u, du , d2u     , id_jlev, id_ng, meth_central , 11, id_neq, 1, id_neq)!first order der and laplacian for spatial dimensions

    rla_v = advection_velocity(id_jlev, id_ng)

    CALL c_diff_fast (rla_v, dv,  du_dummy, id_jlev, id_ng, meth_central , 10, dim-1, 1, dim-1)

    !****first equation of the adjoint model
    ie = 1
    shift=(ie-1)*id_ng
    adjoint(shift+1:shift+Nwlt_lev(id_jlev,1)) = duf(ie, 1:Nwlt_lev(id_jlev,1), dim) !time dimension
    DO idim = 1, dim-1
       adjoint(shift+1:shift+Nwlt_lev(id_jlev,1)) = adjoint(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            + nu*d2u(ie, 1:Nwlt_lev(id_jlev,1), idim)&
            + rla_v( 1:Nwlt_lev(id_jlev,1), idim )*du( ie ,1:Nwlt_lev(id_jlev,1),idim)&
            + rda_u(shift+1:shift+Nwlt_lev(id_jlev,1))*dv( idim, 1:Nwlt_lev(id_jlev,1), idim)
    END DO
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1

       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! D + t = dim
             IF( .NOT.(SUM(ABS(face(1:dim-1))) == 0))THEN ! BC only
                adjoint(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))  !Boundaries conditions
             ELSE IF( SUM(ABS(face(1:dim-1))) == 0 .AND. face(dim) == 1 )THEN ! final condition only
                adjoint(shift+iloc(1:nloc)) = rda_u(shift+iloc(1:nloc))  !Initial Conditions, no boundary points
             END IF
          END IF

       END IF
    END DO
    !IF(par_rank==0) CALL debug('', ' adjoint ending vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv ')
  END FUNCTION adjoint

  !> \brief Computes the left hand side of time indepemdent problem written as F(u) = 0
  !! \param[in] jlev level of computation, level refers to wavelet decomposition
  !! \param[in] u state variable
  !! \param[in] nlocal size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] ne_local number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION ( nlocal*ne_local ), INTENT (INOUT) :: u
    REAL (pr), DIMENSION ( nlocal*ne_local ) :: Laplace
    INTEGER :: il_dshift, il_ashift

    il_dshift = -nlocal
!     IF(par_rank==0)THEN
!       CALL debug('', 'Entering Laplace  *******************************', tag=dTRACE)
!     END IF
    IF(lg_direct)THEN
       il_dshift = 0
       Laplace(il_dshift+1:il_dshift+nlocal) = direct(jlev, u(il_dshift+1:il_dshift+nlocal), nlocal, 1, meth)
    ELSE
       il_dshift = -nlocal
    END IF

    !adjoint model
    IF(lg_adjoint)THEN
       il_ashift = il_dshift + nlocal
       Laplace(il_ashift+1:il_ashift+nlocal) = adjoint(jlev, u(il_ashift+1:il_ashift+nlocal), nlocal, 1, meth)
    END IF

    !IF(par_rank==0) CALL debug('', 'Exiting Laplace ************************************************', tag=dALLWAYS)
  END FUNCTION Laplace

  !> \brief Computes the diagonal part of direct model equations
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION direct_diag(id_jlev, id_ng, id_neq, id_meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (1:id_ng*id_neq) :: direct_diag
    REAL (pr), DIMENSION ( id_ng, dim-1 ) :: rla_v

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_ng,dim) :: dub, du, d2u, du_dummy
!    REAL (pr), DIMENSION (:, :), POINTER :: du_dummy ! passed when only calculating 1st derivative.

    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !IF(par_rank==0) CALL debug('', ' direct_diag starting >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>')
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_diag (dub, du_dummy, id_jlev, id_ng, meth_backward, meth_backward, 10)
    CALL c_diff_diag (du , d2u     , id_jlev, id_ng, meth_central , meth_central , 11)

    rla_v = advection_velocity(id_jlev, id_ng)

    !****first equation : direct model
    ie = 1
    shift=(ie-1)*id_ng
    direct_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = dub(1:Nwlt_lev(id_jlev,1),dim)
    DO idim = 1,dim-1
       direct_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = direct_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            - nu*d2u(1:Nwlt_lev(id_jlev,1),idim)&
            + rla_v( shift+1:shift+Nwlt_lev(id_jlev,1), idim )*du( 1:Nwlt_lev(id_jlev,1), idim)
    END DO
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! D + t = dim
             IF( .NOT.(SUM(ABS(face(1:dim-1))) == 0))THEN ! BC only
                direct_diag(shift+iloc(1:nloc)) = 1.0_pr    !Boundaries conditions
             ELSE IF( SUM(ABS(face(1:dim-1))) == 0 .AND. face(dim) == -1 )THEN ! IC only
                direct_diag(shift+iloc(1:nloc)) = 1.0_pr    !Initial Conditions, no boundary points
             END IF
          END IF
       END IF
    END DO

    !IF(par_rank==0) CALL debug('', ' Ending direct_diag >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>')
  END FUNCTION direct_diag

  !> \brief Computes the diagonal part of adjoint model equations
  !! \param[in] id_jlev level of computation, level refers to wavelet decomposition
  !! \param[in] id_ng size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] id_neq number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] id_meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION adjoint_diag(id_jlev, id_ng, id_neq, id_meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_jlev, id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (id_ng*id_neq) :: adjoint_diag
    REAL (pr), DIMENSION ( id_ng, dim-1 ) :: rla_v

    INTEGER :: i, ii, ie, shift, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_ng,dim) :: duf_diag, du_diag, d2u_diag, du_dummy
    REAL (pr), DIMENSION (dim-1 ,id_ng, dim) :: dv!

    INTEGER :: face_type, nloc, j, wlt_type, j_df, k
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER :: ibi

    !IF(par_rank==0) CALL debug('', ' adjoint_diag starting ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^')
    meth_central  = id_meth + BIASING_NONE
    meth_backward = id_meth + BIASING_BACKWARD
    meth_forward  = id_meth + BIASING_FORWARD

    CALL c_diff_diag (duf_diag, du_dummy, id_jlev, id_ng, meth_forward, meth_forward, 10)!first order derivatives for adjoint model
    CALL c_diff_diag (du_diag, d2u_diag     , id_jlev, id_ng, meth_central, meth_central, 11)

    rla_v = advection_velocity(id_jlev, id_ng)
    CALL c_diff_fast (rla_v, dv,  du_dummy, id_jlev, id_ng, meth_central , 10, dim-1, 1, dim-1)
    !****second equation : adjoint model
    ie = 1
    shift=(ie-1)*id_ng
    adjoint_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = duf_diag(1:Nwlt_lev(id_jlev,1),dim) !time dimension
    DO idim = 1,dim-1
       adjoint_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) = adjoint_diag(shift+1:shift+Nwlt_lev(id_jlev,1)) &
            + nu*d2u_diag(1:Nwlt_lev(id_jlev,1),idim)&
            + rla_v( 1:Nwlt_lev(id_jlev,1), idim )*du_diag( 1:Nwlt_lev(id_jlev,1), idim)&
            + dv( idim, 1:Nwlt_lev(id_jlev,1), idim)
            !+ du_diag(1:Nwlt_lev(id_jlev,1), idim)
    END DO
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

          CALL get_all_indices_by_face (face_type, id_jlev, nloc, iloc)

          IF(nloc > 0 ) THEN ! D + t = dim
             IF( .NOT.(SUM(ABS(face(1:dim-1))) == 0))THEN ! BC only
                adjoint_diag(shift+iloc(1:nloc)) = 1.0_pr   !Boundaries conditions
             ELSE IF( SUM(ABS(face(1:dim-1))) == 0 .AND. face(dim) == 1 )THEN ! IC only
                adjoint_diag(shift+iloc(1:nloc)) = 1.0_pr    !Initial Conditions, t=t_end
             END IF
          END IF
       END IF
    END DO

    !IF(par_rank==0) CALL debug('', ' Ending adjoint_diag ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^')
  END FUNCTION adjoint_diag

  !> \brief Computes the diagonal of the left hand side of time indepemdent problem written as F(u) = 0
  !! \param[in] jlev level of computation, level refers to wavelet decomposition
  !! \param[in] nlocal size of a algebraic component of the state vector, this is the number of grid point (discretization)
  !! \param[in] ne_local number of algebraic variables in the system state, this is also the number of equations in the direct model
  !! \param[in] meth method to use for computing derivatives
  !! \detail the goal is to separate direct and adjoint model so that each can be checked separately
  !<
  FUNCTION Laplace_diag (jlev, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Laplace_diag
    INTEGER :: il_dshift, il_ashift

    !IF(par_rank==0) CALL debug(ne_local, 'Entering Laplace_diag ***************************** ne_local = ')
    il_dshift = -nlocal

    !direct model
    IF(lg_direct)THEN
       il_dshift = 0
       Laplace_diag(il_dshift+1:il_dshift+nlocal) = direct_diag (jlev, nlocal, 1, meth)
    END IF

    !adjoint model
    IF(lg_adjoint)THEN
       il_ashift = il_dshift + nlocal
       Laplace_diag(il_ashift+1:il_ashift+nlocal) = adjoint_diag(jlev, nlocal, 1, meth)
    END IF

   !IF(par_rank==0) CALL debug('', 'Ending Laplace_diag ************************************************')
  END FUNCTION Laplace_diag

!/!\attention, u is the full size u of size nlocal*ne_local
  FUNCTION direct_rhs(rda_u, id_ng, id_neq, id_meth)
    USE penalization
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (id_ng* id_neq), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION (id_ng) :: direct_rhs

    INTEGER :: i, ii, ie, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_ng, dim) :: Xdel
    REAL (pr), DIMENSION (id_neq, id_ng, dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !IF(par_rank==0) CALL debug('', ' Entering direct_rhs  *******************************')

    direct_rhs  = 0.0_pr
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)

          IF(nloc > 0 ) THEN ! D + t = dim
             IF( .NOT.(SUM(ABS(face(1:dim-1))) == 0))THEN ! BC only
                direct_rhs(iloc(1:nloc)) = 0.0_pr    !Boundaries conditions
             ELSE IF( SUM(ABS(face(1:dim-1))) == 0 .AND. face(dim) == -1 )THEN ! IC only
                direct_rhs(iloc(1:nloc)) = 0.0_pr
                DO idim=1,dim-1
                    direct_rhs(iloc(1:nloc)) = direct_rhs(iloc(1:nloc)) + (x(iloc(1:nloc), idim) - rga_x0(idim))**2
                END DO
                direct_rhs(iloc(1:nloc)) = rg_alpha*exp( - direct_rhs(iloc(1:nloc))/(2.0_pr * rg_sigma**2) )!Initial Conditions, no boundary points
             END IF
          END IF
       END IF
    END DO
    !when runing from ctl
    IF(tg_ep%l_run_from_ctl)THEN
      CALL extract_ctl_idx(j_lev)
      WHERE(iga_ctl_idx > 0)
        direct_rhs(iga_ctl_idx) = rga_ctl + tg_ep%ra_b_ctl
      END WHERE
    END IF
    !IF(par_rank==0) CALL debug('', ' Ending direct_rhs  *******************************')
  END FUNCTION direct_rhs


  FUNCTION adjoint_rhs(rda_u, id_ng, id_neq, id_meth)
    USE penalization
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: id_ng, id_neq, id_meth
    REAL (pr), DIMENSION (id_ng* id_neq), INTENT (INOUT) :: rda_u
    REAL (pr), DIMENSION (id_ng) :: adjoint_rhs

    INTEGER :: i, ii, ie, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (id_ng, dim) :: Xdel
    REAL (pr), DIMENSION (id_neq, id_ng, dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER, DIMENSION(0:dim) :: i_p_sample
    INTEGER, DIMENSION(dim) :: ixyz
    LOGICAL, SAVE :: first_entry = .TRUE.
    REAL(pr) :: error_force, rl_start, rl_end

    IF(par_rank==0) CALL debug('', ' Entering adjoint_rhs  *******************************', tag=dTRACE)
    !initialization

    adjoint_rhs = 0.0_pr
    CALL cpu_time(rl_start)
    IF( par_rank==0 ) CALL debug('', ' Forcing term based on obs gap', tag=dALLWAYS)
    IF( tg_ep%aa_solver_action==RUN_COSTGRAD )THEN
      IF( lg_interpolation ) THEN
        CALL compute_obsgap()! compute_obsgap makes call to compute_obs_idx
      ELSE
        CALL compute_obsgap_2()! compute_obsgap makes call to compute_obs_idx
      END IF
    ELSE!!the obsgap is read from file
      IF( par_rank==0 ) CALL debug( '', '   Computing compute_obs_idx', tag=dALLWAYS )
      CALL compute_obs_idx()
    END IF

    !Continuous forcing
    IF( lg_interpolation ) THEN
      CALL interpolate_forcing()

      adjoint_rhs = rga_forcing(1:nwlt,1)
    ELSE
      WHERE( iga_obs_idx>0 )
        adjoint_rhs( iga_obs_idx ) = tg_obs%ra_obsgap!*rg_dxyz_obs !*tg_obs%ra_Rm1
      END WHERE
      CALL debug(rg_dxyz_obs, 'in adjoint_rhs: rg_dxyz_obs = ', tag=dALLWAYS)
      CALL debug(COUNT(iga_obs_idx>0), 'in adjoint_rhs: COUNT(iga_obs_idx>0) = ', tag=dALLWAYS)
      CALL debug(tg_obs%ra_obsgap(1:100), 'in adjoint_rhs: tg_obs%ra_obsgap(1:100) = ', tag=dALLWAYS)
      !CALL dpause()
    END IF
    CALL cpu_time(rl_end)
    IF(par_rank==0)THEN
      CALL debug('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% profiling adjoint forcing %%%%%%%%%%%%', tag=dALLWAYS)
      CALL debug(rl_end-rl_start, '  Running time in seconds = ', tag=dALLWAYS )
      CALL debug('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% end of profiling adjoint forcing %%%%%', tag=dALLWAYS)
    END IF

!    IF( par_rank==0 ) CALL debug( COUNT(iga_obs_idx>0), ' COUNT(iga_obs_idx>0) = ', tag=dALLWAYS )
!    IF( par_rank==0 ) CALL debug( j_lev, ' j_lev = ', tag=dALLWAYS )


    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO

    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)

          IF(nloc > 0 ) THEN ! D + t = dim
             IF( .NOT.(SUM(ABS(face(1:dim-1))) == 0))THEN ! BC only
                adjoint_rhs(iloc(1:nloc)) = 0.0_pr      !Boundary conditions
!                rga_forcing(iloc(1:nloc),1) = 0.0_pr
             ELSE IF( SUM(ABS(face(1:dim-1))) == 0 .AND. face(dim) == 1 )THEN ! IC at at t=t_end
                adjoint_rhs(iloc(1:nloc)) = 0.0_pr      !Initial conditions at t=t_end
!                rga_forcing(iloc(1:nloc),1) = 0.0_pr
             END IF
          END IF
       END IF
    END DO

!    DO i = 1, nwlt
!       error_force = adjoint_rhs(i)-rga_forcing(i,1)
!       IF(ABS(error_force) > 1e-15) PRINT *, i,' error=', error_force, ' x=',x(i,1:dim)
!    END DO
!    PRINT *, 'DONE adjoint_rhs'
!    PAUSE

    IF( par_rank==0 ) CALL debug( '', ' Exiting adjoint_rhs  *******************************', tag=dTRACE )
  END FUNCTION adjoint_rhs

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth_in)
    USE penalization
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal, ne_local) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward
    REAL (pr), DIMENSION (nlocal,dim) :: Xdel
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL(pr) :: r(nlocal), Q(nlocal)
    REAL (pr), DIMENSION(dim) :: x0
    !saving the method for cost function, need to get it using other method
    ig_meth = meth_in

    Laplace_rhs = 0.0_pr
    IF(par_rank==0)THEN
      CALL debug('', 'Entering Laplace_rhs  *******************************', tag=dTRACE)
      CALL debug(SHAPE(Laplace_rhs), '  SHAPE(Laplace_rhs) = ', tag=dTRACE)
      CALL debug(SHAPE(u), '  SHAPE(u) = ', tag=dTRACE)
      CALL debug(nlocal    , '  nlocal     = ', tag=dTRACE)
      CALL debug(ne_local  , '  ne_local   = ', tag=dTRACE)
      CALL debug(lg_direct , '  lg_direct  = ', tag=dTRACE)
      CALL debug(lg_adjoint, '  lg_adjoint = ', tag=dTRACE)
    END IF

    IF(lg_direct ) Laplace_rhs(:, 1) = direct_rhs(u, nlocal, 1, meth_in)
    IF(lg_adjoint)THEN
      Laplace_rhs(:, 2) = adjoint_rhs(u, nlocal, 1, meth_in)
      IF(par_rank==0) CALL debug_minmax(Laplace_rhs(:, 2), 'Laplace_rhs(:, 2) = ')
    END IF
    IF(par_rank==0) CALL debug('', 'Exiting Laplace_rhs *********************************', tag=dTRACE)
  END FUNCTION Laplace_rhs

  !> \brief Compute the right hand side of the PDE
  !!
  !<
  FUNCTION user_rhs (u_integrated, p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)    :: dp

    user_rhs = 0.0_pr
    !--Set operator on boundaries
!!$    IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) &
!!$         CALL user_algebraic_BC_rhs (user_rhs, ne, ng, j_lev)

  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..

    user_Drhs = 0.0_pr
  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: ie, shift
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.

    user_Drhs_diag = 0.0_pr
  END FUNCTION user_Drhs_diag

  !>
  !!
  !<
  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
  END FUNCTION user_chi



  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC, then 1 in main integration loop
  !
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u

    !local vars
    TYPE(exchange_param)  :: tl_ep
    CHARACTER(LEN=ip_snl) :: ala_filename, ala_com_fName, vtk_filename
    CHARACTER(LEN=ip_fnl) :: ala_resToVis
    CHARACTER (LEN=4) :: it_string, p_string
    INTEGER :: il_direct_NaNCount, il_direct_InfCount, il_adjoint_NaNCount, il_adjoint_InfCount,&
               il_gradient_NaNCount, il_gradient_InfCount, ibi, ibj, il_tmp
    LOGICAL :: ll_cost_diverged


    IF(par_rank==0) CALL debug('', 'Entering user_stats ++++++++++++++++++++++++++++', tag=dALLWAYS)
    ! debug: test database independent interpolation
    IF (test_interpolate) CALL user_interpolate (u)
    !initialization of local variables
    il_direct_NaNCount   = 0
    il_direct_InfCount   = 0
    il_adjoint_NaNCount  = 0
    il_adjoint_InfCount  = 0
    il_gradient_NaNCount = 0
    il_gradient_InfCount = 0
    ll_cost_diverged     = .FALSE.
    IF(startup_flag==-1)THEN

       WRITE(it_string,'(I4.4)') (iwrite-1)
       !get the filename
       vtk_filename = TRIM(res_path)//TRIM(file_gen)
       IF( par_size == 1 )THEN !sequential mode
          ala_filename = TRIM(res_path)//TRIM(file_gen)//it_string//'.res'
       ELSE
          WRITE(p_string, '(I4)') par_rank
          p_string = ADJUSTL(p_string)
          ala_filename = TRIM(res_path)//TRIM(file_gen)//it_string//'.p'//TRIM( p_string )//'.res'
          ala_com_fName= TRIM(res_path)//TRIM(file_gen)//it_string//'.com.res'
       END IF
       vtk_filename = TRIM(res_path)//TRIM(file_gen)
       il_tmp = LEN_TRIM(vtk_filename)
       IF( vtk_filename(il_tmp:il_tmp).EQ.'.' )vtk_filename = vtk_filename(1:il_tmp-1)

       ala_resToVis = './res2vis_db_tree_proof_of_concept.out -tvdgP ' // TRIM(ala_filename) // ' ' // TRIM(vtk_filename)

       !Computing the cost function or the gradient
       SELECT CASE(tg_ep%aa_solver_action)
       CASE (RUN_COSTGRAD)! cost and grad simultaneously
          CALL cost(tg_ep%ra_dctl, tg_ep%r_cost)
          CALL adjoint_zeroing()
          CALL costb(tg_ep%ra_dctl, tg_ep%ra_grad, rg_costb)
          CALL compute_grad()
       CASE (RUN_COST) !cost function required
          CALL cost(tg_ep%ra_dctl, tg_ep%r_cost)
       CASE (RUN_GRADIENT) !gradient of the cost function required
          CALL adjoint_zeroing()
          CALL costb(tg_ep%ra_dctl, tg_ep%ra_grad, rg_costb)
          CALL compute_grad()
       CASE (MAKE_OBS) !make observations for twin experiments
          CALL make_twin_obs()
       CASE (RUN_DIRECT) ! direct model run required
          IF(par_rank==0) CALL debug('<'//TRIM(tg_ep%aa_solver_action)//'>', 'In user_post_process: nothing to do for: ')
       CASE (MAKE_ADMT) ! direct model run required
          IF(par_rank==0) CALL debug('<'//TRIM(tg_ep%aa_solver_action)//'>', 'In user_post_process: nothing to do for: ')
       CASE (RUN_ADJOINT)! adjoint model run required
          IF(par_rank==0) CALL debug('<'//TRIM(tg_ep%aa_solver_action)//'>', 'In user_post_process: nothing to do for: ')
       CASE DEFAULT
          IF(par_rank==0) CALL debug('<'//TRIM(tg_ep%aa_solver_action)//'>', 'In user_post_process: Unknown action: ')
          IF(par_rank==0) CALL debug('', '  aborting')
          CALL parallel_finalize
          STOP
       END SELECT
       !End of computing

       !Checking the result for NaN and Inf values
       IF(lg_direct)THEN
          il_direct_NaNCount = NaNCount( u(:,1) )
          il_direct_InfCount = InfCount( u(:,1) )
       END IF

       IF(lg_adjoint)THEN
          il_adjoint_NaNCount = NaNCount( u(:,2) )
          il_adjoint_InfCount = InfCount( u(:,2) )
       END IF
       SELECT CASE(tg_ep%aa_solver_action)
          CASE(RUN_COST)
             ll_cost_diverged = isNaN(tg_ep%r_cost).OR.isInf(tg_ep%r_cost)

             !save the direct solution for the adjoint
             IF(par_rank==0) CALL debug('', 'In user_stat: copying the solution of the direct model')
             CALL SYSTEM( 'cp -p '//TRIM(ala_filename)//' '//TRIM(aga_direct_fileName) )
             IF( (par_size>1).AND.(par_rank==0) ) THEN
                CALL SYSTEM( 'cp -p '//TRIM(ala_com_fName)//' '//TRIM(aga_direct_com_fName) )
             END IF
          CASE(RUN_GRADIENT)
             il_gradient_NaNCount = NaNCount(tg_ep%ra_grad)
             il_gradient_InfCount = InfCount(tg_ep%ra_grad)
          CASE(RUN_COSTGRAD)
             il_gradient_NaNCount = NaNCount(tg_ep%ra_grad)
             il_gradient_InfCount = InfCount(tg_ep%ra_grad)
             ll_cost_diverged = isNaN(tg_ep%r_cost).OR.isInf(tg_ep%r_cost)
          CASE DEFAULT
             !nothing to do with other cases
       END SELECT
       !Note : the variable diverged is provided by the solver
       tg_ep%l_simul_diverged = (&
          diverged& !solver diverged
          .OR.(il_direct_NaNCount > 0).OR.(il_direct_InfCount  >0)& !NaN or Inf values in the solution of direct pb
          .OR.(il_adjoint_NaNCount> 0).OR.(il_adjoint_InfCount >0)& !NaN or Inf values in the solution of adjoint pb
          .OR.(il_gradient_NaNCount>0).OR.(il_gradient_InfCount>0)& !NaN or Inf values in the gradient
          .OR.ll_cost_diverged &!The cost function is NaN or Inf
       )
       !End of checking the result for NaN and Inf values
       !Processing alternate variables and temporary files depending on the solution
       IF(tg_ep%l_simul_diverged)THEN !
          !debugging messages
          IF(par_rank==0) CALL debug('+-+-+-+-+-+**************+-+-+-+-+-############-+-+-+-+-+-+-+',tag=dOVF)
          IF(par_rank==0)&
            CALL debug('In user_stats: Simulation was impossible at this point of the control vector',tag=dOVF)
          IF(diverged)                 CALL debug(' - The solver diverged'                            ,tag=dOVF)
          IF(ll_cost_diverged)         CALL debug(tg_ep%r_cost, ' - The value of the cost function = ',tag=dOVF)
          IF(il_direct_NaNCount   > 0) CALL debug(' - <NaN> values in the direct trajectory variable',tag=dOVF)
          IF(il_direct_InfCount   > 0)&
            CALL debug(il_direct_InfCount, ' - <Inf> values in the direct trajectory variable:',tag=dOVF)
          IF(il_adjoint_NaNCount  > 0) CALL debug(' - <NaN> values in the adjoint trajectory variable',tag=dOVF)
          IF(il_adjoint_InfCount  > 0) CALL debug(' - <Inf> values in the adjoint trajectory variable',tag=dOVF)
          IF(il_gradient_NaNCount > 0) CALL debug(' - <NaN> values in the gradient variable'          ,tag=dOVF)
          IF(il_gradient_InfCount > 0) CALL debug(' - <Inf> values in the gradient variable'          ,tag=dOVF)
          IF(par_rank==0) CALL debug('+-+-+-+-+-+-*************+-+-+-+-+-############+-+-+-+-+-+-+',tag=dOVF)
       ELSE!(tg_ep%l_simul_diverged)

          !update the candidate restart file and save the initial condition(boundary at time t=0)
          IF(tg_ep%l_first_simul)THEN !copy directly to the restart
            IF(par_rank==0)THEN
              CALL debug('', 'In user_stat: 1st simul, copying the solution to the restart file', tag=dTRACE)
              CALL debug(ala_filename, '  - ala_filename = ', tag=dTRACE)
              CALL debug(aga_restart_filename, '  - aga_restart_filename = ', tag=dTRACE)
            END IF
            CALL SYSTEM( 'cp -p '//TRIM(ala_filename)//' '//TRIM(aga_restart_filename) )
            CALL SYSTEM( 'cp -p '//TRIM(ala_filename)//' '//TRIM(aga_cand_filename) )
            IF( (par_size>1).AND.(par_rank==0) ) THEN
                CALL SYSTEM( 'cp -p '//TRIM(ala_com_fName)//' '//TRIM(aga_restart_com_fName) )
                CALL SYSTEM( 'cp -p '//TRIM(ala_com_fName)//' '//TRIM(aga_cand_com_fName) )
            END IF
          ELSE!(tg_ep%l_first_simul)
            IF(par_rank==0)THEN
              CALL debug('', 'In user_stat: copying the solution to the candidate restart file', tag=dTRACE)
              CALL debug(ala_filename, '  - ala_filename = ', tag=dTRACE)
              CALL debug(aga_cand_filename, '  - aga_cand_filename = ', tag=dTRACE)
              CALL SYSTEM( 'cp -p '//TRIM(ala_filename)//' '//TRIM(aga_cand_filename) )
              IF(par_size>1) CALL SYSTEM( 'cp -p '//TRIM(ala_com_fName)//' '//TRIM(aga_cand_com_fName) )
            END IF
          END IF !(tg_ep%l_first_simul)

          IF(lg_direct)THEN
             !Extracting and saving the initial condition when running from scalar parameters
             !Think of the parallel distribution
             IF(par_rank==0) CALL debug('', 'In user_stats: preparing to save the initial condition', tag=dTRACE)
             IF (.NOT.tg_ep%l_run_from_ctl) THEN
                IF ( (j_lev >= j_zn) )THEN !
                   IF(par_rank==0) CALL debug('', 'In user_stats: preparing to save the initial condition', tag=dTRACE)
                   IF(par_rank==0) CALL debug(j_lev, '  CALL extract_ctl_idx at level ', tag=dTRACE)
                   CALL extract_ctl_idx(j_lev)!extracting ctl indices
                   WRITE(*,FMT="('user_stats: par_rank = ',i3, ' Nonzero elements in iga_ctl_idx ', i5)")par_rank, COUNT(iga_ctl_idx > 0)
                   WRITE(*,FMT="('user_stats: par_rank = ',i3, ' CALL set_ctlsize with ', i5)")par_rank, SIZE(iga_ctl_idx)
                   !CALL stop_program()
                   CALL set_ctlsize(tl_ep, SIZE(iga_ctl_idx), ndim=dim-1, npctl=SIZE(iga_ctl_idx) )
                   CALL eval_from_db(iga_ctl_idx, expr=VARIABLE, num=1, real_samples=tl_ep%ra_dctl)

                    CALL debug('Extracting ctl coordinate', tag=dTRACE)
                    CALL extract_ctl_idx(j_lev)
                    DO ibi = 1,dim-1
                      IF(par_rank==0) CALL debug(ibi, 'user_stats ra_rcoord ', tag=dTRACE)
                      CALL debug( SHAPE(tl_ep%ra_rcoord), 'SHAPE(tl_ep%ra_rcoord) = ', tag=dTRACE )
                      CALL eval_from_db(iga_ctl_idx, expr=COORDINATE, num=ibi, real_samples=tl_ep%ra_rcoord(ibi, :))
                    END DO
                    CALL debug('Extracting ctl coordinate, ..... done', tag=dTRACE)

                   !CALL make_default_bg(tl_ep)
                   IF( par_rank==0 ) THEN
                      CALL debug('', 'saving true ctl', tag=dTRACE)
                      CALL write_ep_data(tl_ep, CTL_DATA, OUTPUT_FILE, 'CTL from scalar parameters', prefix='t' )
                      !
                      CALL debug('', 'saving default b_ctl with user defined scaling', tag=dTRACE)
                      tl_ep%ra_b_ctl = rg_bg_scale*tl_ep%ra_dctl
                      CALL write_ep_data(tl_ep, BCTL_DATA, OUTPUT_FILE, 'B_CTL from scalar parameters' )!prefix
                      !
                      CALL debug('', 'saving b_ctl = half the truth', tag=dTRACE)
                      tl_ep%ra_b_ctl = 0.5_pr*tl_ep%ra_dctl
                      CALL write_ep_data(tl_ep, BCTL_DATA, OUTPUT_FILE, 'B_CTL = half the truth from scalar parameters', prefix='half' )!prefix
                      !
                      CALL debug('', 'saving zero b_ctl', tag=dTRACE)
                      tl_ep%ra_b_ctl = 0.0_pr
                      CALL write_ep_data(tl_ep, BCTL_DATA, OUTPUT_FILE, 'B_CTL (zero b_ctl)', prefix='zero' )!prefix
                   END IF
                END IF
             ELSE
             END IF
          END IF !(lg_direct)
       END IF!(tg_ep%l_simul_diverged)

       !saving data for the simulator
       IF(par_rank==0) THEN
          SELECT CASE(tg_ep%aa_solver_action)
             CASE (RUN_COSTGRAD) !cost function and its gradient  required
                CALL write_ep_data(tg_ep, COST_DATA, RTIME_FILE, tg_ep%aa_solver_action)
                CALL write_ep_data(tg_ep, GRAD_DATA, RTIME_FILE, tg_ep%aa_solver_action)
             CASE (RUN_COST) !cost function required
                CALL write_ep_data(tg_ep, COST_DATA, RTIME_FILE, tg_ep%aa_solver_action)
             CASE (RUN_GRADIENT) !gradient of the cost function required
                CALL write_ep_data(tg_ep, GRAD_DATA, RTIME_FILE, tg_ep%aa_solver_action)
             CASE DEFAULT
                !nothing to do
          END SELECT
       END IF
       !End of saving data for the simulator
       !IF(par_rank==0) CALL debug( ala_resToVis, tag=dALLWAYS )
       IF(par_rank==0) CALL SYSTEM( TRIM(ala_resToVis) )

       !End of processing
       IF(par_rank==0) CALL debug( '', 'Exiting user_stats', tag=dTRACE )
       !CALL FLUSH!for output to be written to file
    END IF!(startup_flag==-1)
  END SUBROUTINE user_stats

  !
  ! calculate any additional variables
  !
  ! arg
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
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
  ! calculate any additional variables
  !
  ! arg
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop


    ! Calculate the vorticity if we are in the main integration loop and we
    ! are saving the solution
    !
    ! NOTE we do not calculate vorticity in initial adaptation because
    ! derivatives are not setup yet (to save memmory)
    ! This shoild be changed eventually DG

    u(:, n_integrated+1:n_integrated+dim-1 ) = advection_velocity(j_lev, nwlt) !rg_v0*sin( rg_omega*x(:,2) )

  END SUBROUTINE user_additional_vars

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
  SUBROUTINE user_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE precision
    USE pde
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .TRUE.
    !
    ! NOTE: For a parallel run, synchronize scl(:) across the processors in user_scales.
    !       Use the subroutine scales of default_util.f90 as an example,
    !       subroutine parallel_global_sum of parallel.f90 may be helpful.
    !       Already synchronized: sumdA_global
    !
  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    USE precision
    USE sizes
    USE pde
    USE parallel
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u

    INTEGER                    :: i
    REAL (pr)                  :: floor
    REAL (pr), DIMENSION (dim) :: cfl
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr

    use_default = .FALSE.

    floor = 1e-12_pr
    cfl_out = floor

    CALL get_all_local_h (h_arr)

    DO i = 1, nwlt
       cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i)
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO
    CALL parallel_global_sum( REALMAXVAL=cfl_out )

  END SUBROUTINE user_cal_cfl

  !******************************************************************************************
  !************************************* SGS MODEL ROUTINES *********************************
  !******************************************************************************************

  !
  ! Intialize sgs model
  ! This routine is called once in the first
  ! iteration of the main time integration loop.
  ! weights and model filters have been setup for first loop when this routine is called.
  !
  SUBROUTINE user_init_sgs_model( )
    IMPLICIT NONE


    ! LDM: Giuliano

    ! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
    ! where nlocal should be nwlt.


    !          print *,'initializing LDM ...'
    !          CALL sgs_mdl_force( u(:,1:n_integrated), nwlt, j_lev, .TRUE.)


  END SUBROUTINE user_init_sgs_model

  !
  ! calculate sgs model forcing term
  ! user_sgs_force is called int he beginning of each times step in time_adv_cn().
  ! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
  ! where nlocal should be nwlt.
  !
  ! Accesses u from field module,
  !          j_lev from wlt_vars module,
  !
  SUBROUTINE  user_sgs_force (u_loc, nlocal)
    IMPLICIT NONE

    INTEGER,                         INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

  END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure
    user_sound_speed = 0.0_pr

  END FUNCTION user_sound_speed



  !-----------------------------------------------------------------------------------
  SUBROUTINE user_interpolate ( u )
    ! This is an example of database independent interpolation subroutine usage;
    ! predefined number of points and stack allocation has been used for that example.
    ! Read also the info inside subroutine interpolate of module wavelet_filters_mod
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, n_var), INTENT (IN) :: u
    REAL (pr), DIMENSION (n_var, nwlt, dim) :: du, d2u
    INTEGER, PARAMETER :: x_size = 5000                  ! number of points to interpolate into
    REAL(pr) :: points(dim,x_size)
    INTEGER :: var(1:n_var)                           ! interpolate for all variables
    REAL (pr) :: res(1:n_var,1:x_size)                ! result of the interpolation
    INTEGER :: i, j, interpolation_order, var_size
    LOGICAL, SAVE :: BEEN_HERE = .FALSE.              ! file initialization flag
    INTEGER, PARAMETER :: iunit = 91                  ! ...
    INTEGER, SAVE :: set_counter = 0
    REAL(pr), PARAMETER :: MARGIN = 0.3_pr            ! margin
    REAL (4)  :: t0(0:2), t1(0:2)
    INTEGER :: cproc, ixyz(1:dim)

    BEEN_HERE = .FALSE. ! force overwriting

    ! set output file for debugging
    IF (BEEN_HERE) THEN
       ! open file for appending
       OPEN (UNIT=iunit, FILE='int'//TRIM(par_rank_str)//'.agr', FORM='formatted', STATUS='old', POSITION='append', ERR=1)
    ELSE
       ! create new file
       ! and write XMGR header
       OPEN (UNIT=iunit, FILE='int'//TRIM(par_rank_str)//'.agr', FORM='formatted', STATUS='unknown', ERR=1)
       WRITE (iunit,'("@g0 hidden false")')
       BEEN_HERE = .TRUE.
    END IF


    ! compute first derivatives to be passed to interpolate()
    ! for 2.5 order interpolation
    CALL c_diff_fast (u, du, d2u, j_lev, nwlt, HIGH_ORDER, 10, n_var, 1, n_var)
    DO i=1,n_var
       WRITE (*,'("   MAXVAL(ABS(u(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(u(1:nwlt,i)))
       WRITE (*,'("   MAXVAL(ABS(du(1:nwlt,",I2,"))) = ",E17.10)') i, MAXVAL(ABS(du(i,1:nwlt,1:dim)))
    END DO


    ! interpolate for all n_var variables,
    ! set var_size and var(:) respectively
    var_size = n_var
    DO i=1,n_var
       var(i) = i
    END DO


    ! predefine points to interpolate into
    ! diagonal has been used for that example
    DO i=1,x_size
       DO j=1,dim ! xx(0:nxyz(:),1:dim)
          points(j,i) = MARGIN + xx(0,j) + (xx(nxyz(j),j) - xx(0,j) - 2*MARGIN)*(i-1)/(1.0*(x_size-1))
       END DO
    END DO


    ! perform interpolation for different orders
    ! and write XMGR file ordered by the first coordinate
    DO interpolation_order = 1,1 !0,2 !0,2
       CALL CPU_TIME( t0(interpolation_order) )
       CALL interpolate( u, du, nwlt, n_var, &
            x_size, points, interpolation_order, var_size, var, &
            res, &                                    ! output interpolation result
            VERB = .TRUE.)                            ! show interpolation tree statistics (default T)
       CALL CPU_TIME( t1(interpolation_order) )
!!$       DO j=1, n_var
!!$          DO i=1,x_size
!!$             ixyz(1:dim) = INT( (points(1:dim,i)-xx(0,1:dim))/(xx(nxyz(j),j) - xx(0,j))*nxyz(1:dim) )
!!$             CALL DB_get_proc_by_coordinates (ixyz, j_lev, cproc)
!!$             IF (cproc.EQ.par_rank) &
!!$                  WRITE (iunit,'(2(E12.5,1X))') points(1,i), res(j,i)
!!$          END DO
!!$          WRITE (iunit,'("&")')
!!$       END DO
    END DO
    set_counter = set_counter + 1


    ! close XMGR file
    CLOSE (iunit)
    WRITE (*, '("   DEBUG: 0,1,3 order interpolation sets written ",I5," times")') set_counter
    DO interpolation_order = 0,2
       WRITE (*, '("CALL interpolate (USING CPU_TIME) = ", es12.5)') t1(interpolation_order) - t0(interpolation_order)
    END DO
    IF (set_counter.EQ.2) THEN
       CALL parallel_finalize
       STOP
    END IF


    ! error handling
    RETURN
1   PRINT *, 'ERROR while opening XMGR file'
    STOP 'in user_interpolate'

  END SUBROUTINE user_interpolate

  SUBROUTINE  user_pre_process
    IMPLICIT NONE

  END SUBROUTINE user_pre_process

!
  SUBROUTINE  user_post_process
    IMPLICIT NONE
  END SUBROUTINE user_post_process

!!Data assimilation routines

  !> \brief Computes the indices of the control vector (initial condition)
  !! \details This subroutine comoputes the indices of the control vector component in the vecorized state variable (trajectory)
  !! It uses the global variable iga_ctl_coord to compute and store the coordinates of the control vector.
  !! These are the dim-dimensional index of the control vector (initial condition) on the non-adaptive mesh at j_face level of resolution
  !<
  SUBROUTINE extract_ctl_idx(jlev_in)
    USE wlt_trns_vars
    USE parallel

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: jlev_in
    INTEGER, DIMENSION(0:dim) :: i_p_face, i_p_xyz, i_p_face_xyz
    INTEGER, DIMENSION(dim) :: face, ixyz, ixyz_face
    INTEGER :: i, j, k, ii, j_df, j_face, iface, face_type, wlt_type, il_count, il_idxsize, il_current_size, cproc
    INTEGER :: NUMERATOR, DENOMINATOR

    j_face = min(j_zn,j_mx)
    !IF(par_rank==0) CALL debug( (/j_face, jlev_in, j_zn,  j_mx/), 'In extract_ctl_idx, j_face, jlev_in, j_zn,  j_mx = ')
    il_idxsize = PRODUCT( mxyz(1:dim-1)*2**(j_face-1)+1-prd(1:dim-1) )
    IF(.NOT.ALLOCATED(iga_ctl_idx))THEN
       il_current_size = -1
    ELSE
       il_current_size = SIZE(iga_ctl_idx)
    END IF

    IF(il_current_size /= il_idxsize)THEN
       IF(il_current_size > 0) DEALLOCATE(iga_ctl_idx)
       ALLOCATE( iga_ctl_idx(il_idxsize) )
    END IF
    iga_ctl_idx = 0

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    i_p_xyz(0) = 1
    DO i=1,dim
       i_p_xyz(i) = i_p_xyz(i-1)*(1+nxyz(i))
    END DO
    i_p_face_xyz(0) = 1
    DO i=1,dim
       i_p_face_xyz(i) = i_p_face_xyz(i-1)*( mxyz(i)*2**(j_face-1)+1-prd(i) )
    END DO

    il_count = 0

    IF(jlev_in >= j_face) THEN!!!(jlev_in >= j_face)
       NUMERATOR = 1
       DENOMINATOR = 2**(jlev_in-j_face)!!!DENOMINATOR = 2**(j_lev-j_face)
    ELSE
       NUMERATOR = 2**(j_face-jlev_in)!!!NUMERATOR = 2**(j_face-j_lev)
       DENOMINATOR = 1
    END IF
    !WRITE(*, FMT="(A6,X,2A11,X,2A8,X,A6,X,A6)") 'ixyz', (/'ixyz_face1', 'ixyz_face2'/), (/'iface1', 'iface2'/), 'il_count', 'i'
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF(face(dim) == -1) THEN
          DO j = 1, MIN(jlev_in,j_face)!!!!DO j = 1, MIN(jlev_in,j_face)
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = j, j_lev!!!!DO j_df = j, j_lev
                   DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                      i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i   ! i is 1...nwlt index on the adapted mesh
                      ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz ! 1-D index on non-adapted mesh
                      ixyz(1:dim) = INT(MOD(ii-1,i_p_xyz(1:dim))/i_p_xyz(0:dim-1)) ! dim-dimensional index on the non-adapted mesh at jlev_in level of resolution
!Innocent: the only way I found to compile this routine with db_wrk was to check for parallel mode
!there maybe a more appropriate variable to check this
#ifdef MULTIPROC
                      CALL DB_get_proc_by_coordinates (ixyz, jlev_in, cproc)!get the id of the proc on which the node is stored
                      IF (cproc.EQ.par_rank) THEN !check if the node is store on the local processor
#endif
                         ixyz_face(1:dim) = ixyz(1:dim)*NUMERATOR/DENOMINATOR ! dim-dimensional index on the non-adapted mesh at j_face level of resolution
                         iface = 1+SUM(ixyz_face(1:dim-1)*i_p_face_xyz(0:dim-2))
                         !il_count = il_count + 1
                         !WRITE(*, FMT="(I6,X,2I11,X,2I8,X,I6,X,I6)") ixyz, ixyz_face, iface, il_count, i
                         iga_ctl_idx(iface) = i + indx_DB(jlev_in,wlt_type,face_type,j)%shift
#ifdef MULTIPROC
                      END IF
#endif
                   END DO
                END DO
             END DO
          END DO
       END IF
    END DO
  END SUBROUTINE extract_ctl_idx


  !> initializes the environment for the computation of the cost function and the gradient simultaneously
  SUBROUTINE init_costgrad()
    IMPLICIT NONE
    INTEGER :: il_nobs
    !initialization

    CALL init_cost()
    il_nobs = get_obsSize(tg_obs)
  END SUBROUTINE init_costgrad

  !> initializes the environment for the computation of the cost function
  SUBROUTINE init_cost()
    IMPLICIT NONE

    CALL read_obs(tg_obs)
    rg_dxyz_obs = PRODUCT( tg_obs%ra_dx(1:dim) )
    CALL allocate_cost()
    IF (tg_obs%i_obs_level > J_MN)THEN
       CALL debug('', 'In init_cost: warning; obs_level greater than J_MIN', tag=dALLWAYS)
       CALL debug(tg_obs%i_obs_level, '  obs_level = ', tag=dALLWAYS)
       CALL debug(J_MN              , '  J_MN      = ', tag=dALLWAYS)
       CALL debug('', ' forcing J_MIN to obs_level to ensure that observation points are always on the grid', tag=dALLWAYS)
       J_MN = tg_obs%i_obs_level
    END IF
  END SUBROUTINE init_cost

  SUBROUTINE allocate_cost()
    IMPLICIT NONE
    INTEGER :: il_nobs
    !initialization
    il_nobs = get_obsSize(tg_obs)

    IF( ALLOCATED(iga_obs_idx) ) DEALLOCATE(iga_obs_idx)
    ALLOCATE(&
         iga_obs_idx(il_nobs) &
         , iga_obs_pt(il_nobs) &
    )
  END SUBROUTINE allocate_cost

  !> initializes the environment for the computation of the gradient of the cost function
  SUBROUTINE init_grad()
    IMPLICIT NONE
    INTEGER :: il_nobs
    !initialization
    il_nobs = get_obsSize(tg_obs)

    CALL read_obsgap(tg_obs)
    rg_dxyz_obs = PRODUCT( tg_obs%ra_dx(1:dim) )
    IF( ALLOCATED( rga_ctlb ) ) DEALLOCATE( rga_ctlb )
    ALLOCATE( rga_ctlb( SIZE(rga_ctl) ) )
    !ALL print_os_gap(tg_obs)
    CALL allocate_cost()
  END SUBROUTINE init_grad

  !> zeroing adjoint variables
  SUBROUTINE adjoint_zeroing()
    IMPLICIT NONE
    tg_ep%ra_grad = 0.0_pr
    rga_ctlb      = 0.0_pr
    rg_costb      = 1.0_pr
  END SUBROUTINE adjoint_zeroing

  !> \brief Computes the cost funtion
  !! \param[in] rda_ctl control vector
  !! \param[out] rd_cost contains the value of the cost function
  !<
  SUBROUTINE cost(rda_ctl, rd_cost)
    USE parallel
    IMPLICIT NONE
    !parameters for the cost function
    REAL(KIND=pr), DIMENSION(:), INTENT(IN) :: rda_ctl
    REAL(KIND=pr), INTENT(OUT)              :: rd_cost
    !local variables
    REAL(KIND=pr), DIMENSION( SIZE(rda_ctl) ) :: rla_temp
    REAL(KIND=pr) :: rl_ocost, rl_bcost, rl_gcost, rl_start, rl_end
    INTEGER :: il_nctl, il_nobs, ibi
    INTEGER , DIMENSION(dim) ::ila_nobs

    REAL (pr), DIMENSION (1,nwlt, dim) :: du, d2u
    INTEGER :: meth_central, meth_backward, meth_forward


    !IF(par_rank==0) CALL debug('', ' direct starting <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<')
    !statements
    IF(par_rank==0) CALL debug('', 'Entering cost ++++++++++++++++++++++++++++', tag=dTRACE)
    IF(par_rank==0) CALL debug(100, '  in cost -- ')
    CALL extract_ctl_idx(j_lev)!computes iga_ctl_idx
    il_nctl = SIZE( iga_ctl_idx) !
    il_nobs = get_obsSize(tg_obs)
    rl_ocost         = 0.0_pr
    rl_bcost         = 0.0_pr
    IF(par_rank==0) CALL debug( 200, '  in cost -- ', tag=dTRACE)

    !observation term
    CALL cpu_time(rl_start)
    IF( lg_interpolation ) THEN
      CALL compute_obsgap()!each process has access to the full vector of obsgap
      CALL interpolate_forcing( cost_func = rl_ocost )
    ELSE
      CALL compute_obsgap_2()!each process has access to the full vector of obsgap
      rl_ocost = trapeze_regular( tg_obs%ra_obsgap**2, iga_obs_pt, (/rg_dxyz_obs/) )
      !CALL parallel_global_sum( REAL=rl_ocost )
    END IF
    CALL cpu_time(rl_end)
    IF(par_rank==0)THEN
      CALL debug('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% profiling obs cost %%%%%%%%%%%%%%%%%%%', tag=dALLWAYS)
      CALL debug(rl_end-rl_start, '  Running time in seconds = ', tag=dALLWAYS )
      CALL debug('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% end of profiling obs cost %%%%%%%%%%%%', tag=dALLWAYS)
    END IF
    CALL parallel_global_sum(real=rg_nothing)! synchronization for debugging
    !background term
    IF( rg_wb>EPSILON(1.0_pr) )THEN
      WHERE (iga_ctl_idx>0)
        rla_temp = rda_ctl**2 * dA(iga_ctl_idx)
      ELSE WHERE
        rla_temp=0.0_pr
      END WHERE
      rl_bcost  = 0.5_pr*SUM( rla_temp )*REAL(2*nxyz(dim),pr) !tg_ep%ra_Bm1*
      WRITE(*,FMT="('cost: par_rank= ',i3,' * non zero iga_ctl_idx = ',i5,' * rl_bcost = ',ES13.5E2)")&
        par_rank, COUNT(iga_ctl_idx>0),rl_bcost
      CALL parallel_global_sum( REAL=rl_bcost )
    ELSE
      rl_bcost = 0.0_pr
    END IF

    !gradient term
    IF(rg_wg>EPSILON(1.0_pr))THEN
      meth_central  = ig_meth + BIASING_NONE
      meth_backward = ig_meth + BIASING_BACKWARD
      meth_forward  = ig_meth + BIASING_FORWARD
      CALL c_diff_fast (u, du, d2u, j_lev, nwlt, meth_central, 10, 1, 1, 1)!first order derivatives spatial dimensions
      rl_gcost = SUM( SUM(du(1,iga_ctl_idx,1:dim-1)**2,DIM=2) * dA(iga_ctl_idx) )*REAL(2*nxyz(dim),pr)
      CALL parallel_global_sum( REAL=rl_gcost )

      !!!!!!
      WHERE (iga_ctl_idx>0)
        rla_temp = SUM(du(1,iga_ctl_idx,1:dim-1)**2,DIM=2) * dA(iga_ctl_idx)
      ELSE WHERE
        rla_temp=0.0_pr
      END WHERE
      rl_gcost  = 0.5_pr*SUM( rla_temp )*REAL(2*nxyz(dim),pr) !tg_ep%ra_Bm1*
      WRITE(*,FMT="('cost: par_rank= ',i3,' * non zero iga_ctl_idx = ',i5,' * rl_gcost = ',ES13.5E2)")&
        par_rank, COUNT(iga_ctl_idx>0),rl_gcost
      CALL parallel_global_sum( REAL=rl_gcost )
    ELSE
      rl_gcost = 0.0_pr
    END IF

    rd_cost  = rl_ocost&
        + rg_wb*rl_bcost&
        + rg_wg*rl_gcost

    !Computation of the cost function by the MASTER process
    IF(par_rank==0)THEN
      WRITE(*,FMT="(A,ES13.5E2)")              'rd_cost          => ', rd_cost
      WRITE(*,FMT="(A,ES13.5E2)")              ' = rl_ocost      => ', rl_ocost
      IF(rg_wb>EPSILON(1.0_pr))THEN
        WRITE(*,FMT="(A,ES13.5E2,A,ES13.5E2)") ' + r_wb*rl_bcost => ', rg_wb,' *', rl_bcost
      END IF
      IF(rg_wg>EPSILON(1.0_pr))THEN
        WRITE(*,FMT="(A,ES13.5E2,A,ES13.5E2)") ' + r_wb*rl_bcost => ', rg_wg,' *', rl_gcost
      END IF
    END IF
    IF(par_rank==0) CALL debug('', 'Exiting  cost ++++++++++++++++++++++++++++', tag=dTRACE)
  END SUBROUTINE cost

  !> \brief Computes the index of the observations points in the database and stores them in the global variable iga_obs_idx
  !> \detail This subroutine assumes that the integer coordinates of the observation points are already computed and stored in tg_obs%ia_icoord
  SUBROUTINE compute_obs_idx
    USE parallel
    IMPLICIT NONE
    !local variables
    INTEGER :: il_nobs, cproc, ibi
    INTEGER, DIMENSION(dim) :: ixyz
    !initialization
    il_nobs = get_obsSize(tg_obs)
    !statements
    CALL get_indices_by_coordinate(&
         il_nobs, 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_icoord, j_lev, iga_obs_idx, 0&
    )! 0 for Extraction, 1 for initialization and -1 for cleaning
    !Zeroing the indexes that are not stored on the local processor

!Innocent: the only way I found to compile this routine with db_wrk was to check for parallel mode
!there maybe a more appropriate variable to check this
#ifdef MULTIPROC
    IF(par_rank==0) CALL debug(999, 'In compute_obs_idx', tag=dTRACE)
    DO ibi=1,il_nobs
       ixyz = 2**(j_lev-tg_obs%i_obs_level)*tg_obs%ia_icoord(:, ibi)
       CALL DB_get_proc_by_coordinates (ixyz, j_lev, cproc)!get the id of the proc on which the node is stored
       IF (cproc /= par_rank) THEN !check if the node is not store on the local processor
          iga_obs_idx(ibi) = 0
       END IF
    END DO
#endif

  END SUBROUTINE compute_obs_idx

  !> \brief Computes the departure of the solution from the observations
  !<
  SUBROUTINE compute_obsgap()
    USE parallel
    IMPLICIT NONE
    !local variables
    INTEGER :: il_nobs, cproc, ibi
    INTEGER, DIMENSION(dim) :: ixyz
    !initialization
    il_nobs = get_obsSize(tg_obs)
    !statements
    IF(par_rank==0) CALL debug('', 'Entering compute_obsgap ++++++++++++++++++++++++++++', tag=dTRACE)
    CALL compute_obs_idx()
    !IF(par_rank==0) CALL debug(iga_obs_idx, '  iga_obs_idx = ')
    WHERE(iga_obs_idx>0)
       tg_obs%ra_obsgap = u(iga_obs_idx, 1) - tg_obs%ra_obs
    ELSEWHERE
       tg_obs%ra_obsgap = 0.0_pr
    END WHERE
    IF(par_rank==0) CALL debug(200, '  -- ')
    !Gathering informations from every processes, this approach is time consumming, a gather is better
    DO ibi=1,SIZE(iga_obs_idx)
       CALL parallel_global_sum( REAL=tg_obs%ra_obsgap(ibi) )
    END DO
    IF(par_rank==0) CALL debug(300, '  -- ')
    !saving by the MASTER processor
    IF( par_rank==0 ) THEN
       CALL write_obsgap(tg_obs)
    END IF

    !/!\ WHERE statement to be used when each process computes a part of the cost function
    WHERE(iga_obs_idx<=0)
       tg_obs%ra_obsgap = 0.0_pr
    END WHERE
    IF(par_rank==0) CALL debug('', 'Exiting  compute_obsgap++++++++++++++++++++++++++++', tag=dTRACE)
  END SUBROUTINE compute_obsgap

  !> \brief Computes the cost funtion
  !! \param[in] rda_ctl control vector
  !! \param[out] rd_cost contains the value of the cost function
  !! alternative implementation with the subroutine eval_from_db
  !<
  SUBROUTINE compute_obsgap_2()
    USE parallel
    IMPLICIT NONE
    !local variables
    REAL(pr), DIMENSION(:), ALLOCATABLE :: rla_HX !! equivalent of observation given by the model
    INTEGER :: ibi, il_nobs
    INTEGER , DIMENSION(dim) ::ila_nobs
    !statements
    IF(par_rank==0)CALL debug('', 'Entering compute_obsgap ++++++++++++++++++++++++++++', tag=dTRACE)
    CALL compute_obs_idx()
    il_nobs = get_obsSize( tg_obs )
    ALLOCATE( rla_HX(il_nobs) )
    IF(par_rank==0) CALL debug(100, '  -- ')
    CALL eval_from_db(iga_obs_idx, expr=VARIABLE, num=1, real_samples=rla_HX)
    IF(par_rank==0) CALL debug(200, '  -- ')
    CALL eval_from_db(iga_obs_idx, expr=POINT_TYPE, num=0, int_samples=iga_obs_pt )

    rg_dxyz_obs = PRODUCT( tg_obs%ra_dx(1:dim) )
!     CALL debug( (/0, COUNT(iga_obs_pt==0)/), '  (/ibi, COUNT(iga_obs_pt==ibi)/) = ', tag=dTRACE)
!     DO ibi = 1, dim
!       CALL debug( (/ibi, COUNT(iga_obs_pt==ibi)/), '  (/ibi, COUNT(iga_obs_pt==ibi)/) = ', tag=dTRACE)
!     END DO
!     CALL debug(tg_obs%ia_nobs(1:dim), '  tg_obs%ia_nobs(1:dim) = ', tag=dTRACE)
!     CALL debug(tg_obs%ra_dx(1:dim), '  tg_obs%ra_dx(1:dim) = ', tag=dTRACE)
!     CALL debug(tg_obs%i_obs_level, '  tg_obs%i_obs_level = ', tag=dTRACE)
!     CALL debug(rg_dxyz_obs, '  rg_dxyz_obs = ', tag=dTRACE)

    tg_obs%ra_obsgap = rla_HX - tg_obs%ra_obs

    IF(par_rank==0) CALL debug(300, '  -- ')
    !saving by the MASTER process
    IF( par_rank==0 ) THEN
       CALL write_obsgap(tg_obs)
    END IF
    IF( par_rank==0 )CALL debug( '', 'Exiting  compute_obsgap++++++++++++++++++++++++++++', tag=dTRACE)

  END SUBROUTINE compute_obsgap_2

  !> \brief Interpolates obsgap from obs_level to the computation level
  !! uses the grobal variables tg_obs%ra_obsgap and . The result is stored in the global variable rga_forcing
  !! trnsf_type = 0 = NORMAL - regular transform
  !! trnsf_type = 1 = INTERNAL - internal transform and along boundaries
  !! wlt_interpolate(u, ie,  mn_var,mx_var, j_in, j_out, nlocal, wlt_fmly, trnsf_type)
  !! f(1:nwlt,1:ne) - forcing (input on level j_sample, output on level j_mx, ne - # number of varibles
  !! j_sample - level of resolution at what the data are sampled
  !! nwlt - # of active wavelet on each processor
  !<
  SUBROUTINE interpolate_forcing(cost_func)
    USE parallel
    REAL(pr), OPTIONAL, INTENT(OUT) :: cost_func
    REAL(pr) :: rl_ocost
    INTEGER ::i, ii, j, jj, j_df, wlt_type, face_type, j_sample, i_count, i_sample
    INTEGER, DIMENSION(nwlt) :: iloc
    INTEGER, DIMENSION(0:dim) :: i_p, i_p_sample
    INTEGER, DIMENSION(1:dim) :: ixyz, ixyz_sample
    INTEGER, SAVE :: ne=1, n_entry = 0, n_alloc=0
    LOGICAL, SAVE :: first_entry=.TRUE.

    IF(par_rank==0) CALL debug('', 'Entering interpolate_forcing *************************************', tag=dTRACE)
    IF(par_rank==0) CALL debug('================================', tag=dTRACE)
    IF(par_rank==0) CALL debug('================================', tag=dTRACE)
    IF(par_rank==0) CALL debug('================================', tag=dTRACE)
    CALL parallel_global_sum(real=rg_nothing)
!    ii = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))  ! mapx ixyz index to 1-D index
!    !ixyz start from zero
!    ixyz(1:dim) = INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) !maps 1-D index to ixyz index
!    !!!!!!!!!
    n_entry = n_entry+1
    IF(first_entry)THEN
      first_entry = .FALSE.
      !CALL debug((/n_entry,n_alloc/), 'In interp_forcing, first entry, (/n_entry,n_alloc/)',tag=dALLWAYS)
      !CALL debug((/nwlt,ne/), '(/nwlt,ne/) = ',tag=dALLWAYS)
      ALLOCATE( rga_forcing(nwlt,ne) )
      n_alloc = n_alloc+1
    ELSE
      first_entry = .FALSE.
      !CALL debug((/n_entry,n_alloc/), 'In interp_forcing, other entry, (/n_entry,n_alloc/) = ',tag=dALLWAYS)
      !CALL debug(SHAPE(rga_forcing), 'SHAPE(rga_forcing)',tag=dALLWAYS)
      !CALL debug((/nwlt,ne/), '(/nwlt,ne/) = ',tag=dALLWAYS)
      IF( ANY(SHAPE(rga_forcing)/=(/nwlt,ne/) ) )THEN
        DEALLOCATE(rga_forcing)
        ALLOCATE( rga_forcing(nwlt,ne) )
        n_alloc=n_alloc+1
      END IF
    END IF

    j_sample = tg_obs%i_obs_level
    i_p(0) = 1
    DO i=1,dim
      i_p(i) = i_p(i-1)*(mxyz(i)*2**(j_mx-1) + 1)
    END DO
    i_p_sample(0)= 1
    DO i=1,dim
       i_p_sample(i)=i_p_sample(i-1)*tg_obs%ia_nobs(i)
    END DO

    rga_forcing = 0.0_pr
    i_count = 0
    DO j = 1, j_sample
      DO wlt_type = MIN(j-1,1),2**dim-1
        DO face_type = 0, 3**dim - 1
          DO j_df = j, j_lev
            DO ii = 1, indx_DB(j_df,wlt_type,face_type,j)%length
              i = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%i
              iloc = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%i + indx_DB(j_sample,wlt_type,face_type,j)%shift  ! index on 1-D array on j_sample level
              ixyz(1:dim) = INT(MOD(indx_DB(j_df,wlt_type,face_type,j)%p(ii)%ixyz-1,i_p(1:dim))/i_p(0:dim-1)) ! 3-D index on j_mx level
              ixyz_sample(1:dim) = ixyz(1:dim)/2**(j_mx-j_sample)
              IF(ALL(ixyz_sample(1:dim-1)>=1-INCLUDE_OBS_BOUNDARIES) .AND. &
                 ALL(ixyz_sample(1:dim-1)<=tg_obs%ia_nobs(1:dim-1)-INCLUDE_OBS_BOUNDARIES) .AND. &
                 ixyz_sample(dim) > 0 ) THEN
                 i_count = i_count + 1
                 ixyz_sample(1:dim-1) = ixyz_sample(1:dim-1) - (1-INCLUDE_OBS_BOUNDARIES)
                 ixyz_sample(dim) = ixyz_sample(dim) - 1
                 i_sample = 1+SUM(ixyz_sample(1:dim)*i_p_sample(0:dim-1))  ! mapx ixyz index to 1-D index
!                 PRINT *, i_count, 'ixyz_sample=', ixyz_sample!,' i_sample=',i_sample
                 rga_forcing(iloc,ne) = tg_obs%ra_obsgap( i_sample )
              END IF
            END DO
          END DO
        END DO
      END DO
    END DO

!!!!! check why cost is different for non-adaptive

    IF( PRESENT(cost_func) ) THEN
       rl_ocost = 0.5_pr*SUM(rga_forcing(1:Nwlt_lev(j_sample,1),1)**2*dA_level(1:Nwlt_lev(j_sample,1),j_sample))
       WRITE(*,FMT="('interpolate_forcing: par_rank= ',i3,' * icount = ',i5,' * rl_ocost = ',ES13.5E2)")&
        par_rank, i_count, rl_ocost
       CALL parallel_global_sum( REAL=rl_ocost )
       cost_func = rl_ocost
       !old j_sample=j_mx
       !rl_ocost = 0.5_pr*SUM( tg_obs%ra_obsgap(:)**2*dA(iga_obs_idx) )
       !CALL parallel_global_sum( REAL=rl_ocost )
    ELSE
       CALL wlt_interpolate( rga_forcing(1:nwlt,1:ne), ne, 1, ne, j_sample, j_lev, nwlt, HIGH_ORDER, INTERNAL )
       ! INTERNAL - inerpolates only internal points: potential problem at t=t_end boundary, sinece on it only interpolation along the boundary
       ! NORMAL interpolation can also be tried: at the boundary cost function is assumed to be zero
    END IF
    IF(par_rank==0) CALL debug('', 'Exiting interpolate_forcing *************************************', tag=dTRACE)
    CALL parallel_global_sum(real=rg_nothing)
  END SUBROUTINE interpolate_forcing


  !> \brief compute the gradient of the cost funtion
  !<
  SUBROUTINE costb(rda_ctl, rda_ctlb, rd_costb)
    USE parallel
    IMPLICIT NONE
    REAL(KIND=pr),DIMENSION(:),INTENT(IN)    :: rda_ctl
    REAL(KIND=pr),DIMENSION(:),INTENT(INOUT) :: rda_ctlb
    REAL(KIND=pr),INTENT(INOUT)              :: rd_costb
    !local variables
    REAL(KIND=pr), DIMENSION( SIZE(rda_ctl) ) :: rla_temp
    REAL(KIND=pr) :: t_size
    INTEGER :: ibi

    REAL (pr), DIMENSION (1,nwlt, dim) :: du, d2u
    INTEGER :: meth_central, meth_backward, meth_forward

    !statements
    IF(par_rank==0) CALL debug('', 'Entering costb *************************************', tag=dTRACE)
    !recomputing
    CALL extract_ctl_idx(j_lev)!computes iga_ctl_idx
    !end of recomputing

    t_size= xyzlimits(2,dim)-xyzlimits(1,dim)
    !background term
    IF( rg_wb>EPSILON(1.0_pr) )THEN
      rda_ctlb = rda_ctlb+rg_wb*t_size*rda_ctl
    END IF

    !gradient term
    IF(rg_wg>EPSILON(1.0_pr))THEN
      meth_central  = ig_meth + BIASING_NONE
      meth_backward = ig_meth + BIASING_BACKWARD
      meth_forward  = ig_meth + BIASING_FORWARD
      CALL c_diff_fast (u, du, d2u, j_lev, nwlt, meth_central, 01, 1, 1, 1)!second order derivatives spatial dimensions

      WHERE (iga_ctl_idx>0)
        rla_temp = SUM(d2u(1,iga_ctl_idx,1:dim-1),DIM=2)
      ELSE WHERE
        rla_temp = 0.0_pr
      END WHERE
      DO ibi=1,SIZE(rla_temp)
        CALL parallel_global_sum( REAL=rla_temp(ibi) )
      END DO
      rda_ctlb = rda_ctlb + rg_wg*t_size*rla_temp
    END IF
    rd_costb = 0.0_pr

    IF(par_rank==0) CALL debug('', 'Exiting  costb *************************************', tag=dTRACE)
  END SUBROUTINE costb

  !> This routine is the adjoint of a part of user_read_input (the part that compute the change of variable) and user_initial_condition
  !! It computes the gradient of the cost function by adding the term issued from costb(regularization, ...) and the adjoint at time zero
  !<
  SUBROUTINE compute_grad()
    USE parallel
    IMPLICIT NONE
    REAL(pr), DIMENSION(:), ALLOCATABLE :: rla_x0b

    INTEGER :: ibi, il_count
    CALL extract_ctl_idx(j_lev)!computes iga_ctl_idx
!     DO ibi = 1, SIZE(iga_ctl_idx)
!       IF(iga_ctl_idx(ibi)>0) PRINT*, 'ibi = ' , ibi, 'x = ', x(iga_ctl_idx(ibi),1:dim)
!     END DO
    !PRINT*, 'j_lev = ', j_lev
    !PAUSE
    ALLOCATE( rla_x0b(SIZE( iga_ctl_idx) ) )

    CALL eval_from_db(iga_ctl_idx, expr=VARIABLE, num=2, real_samples=rla_x0b)
    !/!\ just for test. to be removed
    !rla_x0b = 22.0_pr*rla_x0b
    IF( par_rank==0 ) THEN
      tg_ep%ra_grad = tg_ep%ra_grad - rla_x0b
      rla_x0b = 0.0_pr
    END IF
  END SUBROUTINE compute_grad

  !> \brief Evaluates predefined expressions based on the variables and the coordinates present in the database; the expression is evaluated at given indices.
  !! \param[IN] ida_val_idx indices in the adaptive grid (database) of the location where the expression is evaluated
  !! \param[OUT] real_samples values of the expressions at indices
  !! \param[IN] expr Expression to be evaluated. This is an integer with the following predefined values and meanings: VARIABLE for variables, COORDINATE for coordinates, SIGMA standard deviation of errors, POINT_TYPE, the number of dimensions in which the point is external (boundary)
  !! \param[IN] num Ordinal number of the variable or coordinate in the database: n means u_n or x_n. In the case of predefined expression, num defined the choice.
  !! \param[out] int_samples optional integer array used when output data is of type integer
  !! This subroutine is suppose to be a general purpose tool for the user. For now, it allows simple expressions like variable, coordinates and hard-coded expressions at given indices.
  SUBROUTINE eval_from_db(ida_val_idx, expr, num, real_samples, int_samples)
    USE parallel
    IMPLICIT NONE
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_val_idx
    REAL(pr), DIMENSION(:), OPTIONAL, INTENT(OUT) :: real_samples
    INTEGER , DIMENSION(:), OPTIONAL, INTENT(OUT) :: int_samples
    INTEGER, INTENT(IN) :: expr, num
    !local variables
    INTEGER, DIMENSION(:), ALLOCATABLE :: ila_all_idx,& !! indices of data in the ordered data vector. From the vector of gathered data, each elt should be transfered to the corresponding index
      ila_local_idx,& !!idx of data present on the local process
      ila_debug !!debugging vector, used to check the presence of data at multiple locations
    REAL(pr), DIMENSION(:), ALLOCATABLE :: rla_local_data, rla_all_data!! local and all data
    INTEGER, DIMENSION(:), ALLOCATABLE :: ila_local_data, ila_all_data, ila_idx, iloc!!
    INTEGER :: il_nData, il_idx, ibi, il_local_count, il_pos, il_dcount, il_bad_count, il_var_idx
    INTEGER :: data_type
    !face processing variables
    INTEGER :: i, face_type, nloc, il_pType, il_idx_size
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER :: i_coord, nfound
    LOGICAL :: not_found


    !initialization
    il_nData = SIZE(ida_val_idx)
    !statements
    IF(par_rank==0) CALL debug('', 'Entering eval_from_db ++++++++++++++++++++++++++++', tag=dTRACE)
    IF((par_rank==0).AND.(PRESENT(real_samples) ) )&
      CALL debug(SIZE(real_samples), 'SIZE(real_samples)= ', tag=dTRACE)
    IF((par_rank==0).AND.(PRESENT(int_samples) ) )CALL debug(SIZE(int_samples), 'SIZE(int_samples)= ', tag=dTRACE)
    IF(par_rank==0) CALL debug(100, 'eval_from_db ', tag=dTRACE)
    !Checking the input parameters
    SELECT CASE (expr)
      CASE(VARIABLE)
        IF( (num<1).OR.(num>n_var) )THEN
          IF(par_rank==0) CALL debug(num, '  In eval_from_db; variable not defined in the db, num = ', tag=dTRACE)
          CALL stop_program()
        END IF
        data_type = REAL_TYPE
      CASE(COORDINATE)
        IF( (num<1).OR.(num>dim) )THEN
          IF(par_rank==0) CALL debug(num, '  In eval_from_db; variable not defined in the db, num = ', tag=dTRACE)
          CALL stop_program()
        END IF
        data_type = REAL_TYPE
      CASE(SIGMA)
        data_type = REAL_TYPE
      CASE(POINT_TYPE)
        data_type = INT_TYPE
      CASE DEFAULT
        IF(par_rank==0) CALL debug(expr, "  In eval_from_db; unknown expression:", tag=dTRACE)
        CALL stop_program()
    END SELECT

    IF(par_rank==0) CALL debug(200, 'eval_from_db ', tag=dTRACE)
    !local processing
    il_local_count = COUNT( ida_val_idx>0 )
    SELECT CASE( data_type )
      CASE( REAL_TYPE )
        ALLOCATE( ila_local_idx(il_local_count),  rla_local_data(il_local_count) )
      CASE(INT_TYPE)
        ALLOCATE( ila_local_idx(il_local_count),  rla_local_data(il_local_count) )
    END SELECT
    ila_local_idx = -1
    IF(expr/=POINT_TYPE)THEN

      rla_local_data = 0.0_pr
      il_pos = 1
      DO ibi=1,il_nData
        il_idx = ida_val_idx(ibi)
        IF( il_idx>0 )THEN
          ila_local_idx(il_pos) = ibi
          SELECT CASE (expr)
          CASE (VARIABLE)
            rla_local_data(il_pos) = u(il_idx, num)
          CASE (COORDINATE)
            rla_local_data(il_pos) = x(il_idx, num)
          CASE (SIGMA)
            rla_local_data(il_pos) = exp(rg_obs_scale*x(il_idx,dim))! replace this expression by a user-defined function
          CASE(POINT_TYPE)
            !see below for the processing
          END SELECT
          il_pos = il_pos + 1
        END IF
      END DO

    ELSE ! Processing the POINT_TYPE request
      IF(par_rank==0) CALL debug(300, 'eval_from_db ', tag=dTRACE)
    ! Computing the face values
      ALLOCATE( ila_idx( il_nData ), ila_local_data(il_local_count), iloc(nwlt) )
      ila_idx = ida_val_idx
      i_p_face(0) = 1
      DO i=1,dim
        i_p_face(i) = i_p_face(i-1)*3
      END DO
      ila_local_data = 0
      il_pos = 1
      DO face_type = 0, 3**dim - 1!Go through all the types of face
        face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
        il_pType = SUM( ABS(face) )
        nfound = 0
          !IF( par_rank==0 ) CALL debug(face_type, "face_type = ", tag=dALLWAYS)
          !IF( par_rank==0 ) CALL debug(face, "face = ", tag=dALLWAYS)
        IF( il_pType > 0 ) THEN ! Process only external faces (boundary points)
          !IF( par_rank==0 ) CALL debug(face, "processing face = ", tag=dALLWAYS)
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          !CALL debug( (/il_pType, nloc/), '(/il_pType, nloc/) = ', tag=dALLWAYS)
          !CALL debug( iloc(1:nloc), 'iloc(1:nloc) = ', tag=dALLWAYS)
          IF( nloc > 0 ) THEN ! D + t = dim ----iloc(1:nloc)
            DO ibi=1,il_nData ! Go through all data points that have not been marked
              IF( ila_idx(ibi)>0 ) THEN
                !search if the index is in the considered face
                not_found = .TRUE.
                i_coord = 0
                DO WHILE ( (i_coord < nloc).AND.not_found )
                  i_coord = i_coord + 1
                  IF( ila_idx(ibi)== iloc(i_coord) )THEN
                    not_found = .FALSE.
                    ila_idx(ibi)= -1 !Marking: dot not search for it next time
                    ila_local_idx(il_pos)  = ibi
                    ila_local_data(il_pos) = il_pType
                    il_pos = il_pos + 1
                    nfound = nfound + 1
                  END IF
                END DO!while
              END IF
            END DO
          END IF
        ELSE
!           CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!           CALL debug( (/il_pType, nloc/), '(/il_pType, nloc/) = ', tag=dALLWAYS)
!           CALL debug( iloc(1:nloc), 'iloc(1:nloc) = ', tag=dALLWAYS)
        END IF
!         CALL debug( nfound, 'nfound             = ', tag=dALLWAYS)
      END DO

    END IF

    !communication and cooperation
    IF(par_rank==0)THEN
      SELECT CASE(data_type)
        CASE(REAL_TYPE)
          ALLOCATE( ila_all_idx(il_nData), rla_all_data(il_nData), ila_debug(il_nData) )
        CASE(INT_TYPE)
          ALLOCATE( ila_all_idx(il_nData), ila_all_data(il_nData), ila_debug(il_nData) )
      END SELECT
    END IF
    !Gathering the indices
    IF(par_rank==0)ila_all_idx = -1
    CALL gatherv( ila_local_idx, ila_all_idx )
    SELECT CASE(data_type)
      CASE(REAL_TYPE)
        IF(par_rank==0) CALL debug(800, 'eval_from_db ', tag=dTRACE)
        !Gathering the data
        real_samples = 0.0_pr
        CALL gatherv( rla_local_data, rla_all_data )
        !processing the Data
        !CALL debug(iga_ctl_idx, 'iga_ctl_idx =', tag=dALLWAYS)
        !CALL debug(ila_all_idx, 'ila_all_idx =', tag=dALLWAYS)
        IF(par_rank==0)real_samples( ila_all_idx ) = rla_all_data
        !broadcasting the data
        CALL broadcast(real_samples)
      CASE(INT_TYPE)
        IF(par_rank==0) CALL debug(850, 'eval_from_db ', tag=dTRACE)
        !Gathering the data
        int_samples = 0
        CALL gatherv( ila_local_data, ila_all_data )
        !processing the Data
        IF(par_rank==0)THEN
        WHERE(ila_all_idx>0) int_samples( ila_all_idx ) = ila_all_data
        END IF
        !broadcasting the data
        CALL broadcast(int_samples)
!         IF(par_rank==0)THEN
!           CALL debug(ida_val_idx   , 'ida_val_idx    = ', tag=dALLWAYS)
!           CALL debug(ila_local_idx , 'ila_local_idx  = ', tag=dALLWAYS)
!           CALL debug(ila_local_data, 'ila_local_data = ', tag=dALLWAYS)
!           CALL debug(ila_all_idx   , 'ila_all_idx    = ', tag=dALLWAYS)
!           CALL debug(ila_all_data  , 'ila_all_data   = ', tag=dALLWAYS)
!           CALL debug(int_samples, 'int_samples  = ', tag=dALLWAYS)
!         END IF
    END SELECT

    !Debugging
    IF(par_rank==0)THEN
      DO ibi=1,il_nData
        il_pos = ila_all_idx(ibi)
        IF(il_pos>0) ila_debug(il_pos) = ila_debug(il_pos) + 1
      END DO
      ila_debug = 0
      DO ibi=1,il_nData
        il_pos = ila_all_idx(ibi)
        IF(il_pos>0) ila_debug(il_pos) = ila_debug(il_pos) + 1
      END DO
      il_bad_count = COUNT(ila_all_idx<=0)
      WRITE(ip_log_fId, *), "************************ non filled data *************************"
      WRITE(ip_log_fId, *), " The total number of non filled data is: ", il_bad_count
      WRITE(ip_log_fId, *), "******************************************************************"
      il_dcount = COUNT(ila_debug>1)
      IF(il_dcount>0)THEN !/!\if this happens, then there is a dupplication of data
        WRITE(ip_log_fId, *), "***************** Duplicated data accross processes **************"
        WRITE(ip_log_fId, *), " The total number of duplicated data is: ", il_dcount
        WRITE(ip_log_fId, *), "******************************************************************"
      END IF
    END IF
    !End of debugging code
    IF(par_rank==0) CALL debug('', 'Exiting eval_from_db ++++++++++++++++++++++++++++', tag=dTRACE)
  END SUBROUTINE eval_from_db

  !> \computes default trust function for generalized diffusion
  !! \param[in,out] rda_phi
  !! \details the default trus function is based on the obs position at time 0
  !<
  SUBROUTINE default_phi_1d(rda_phi)
    IMPLICIT NONE
    REAL(KIND=pr), DIMENSION(:), INTENT(INOUT)  :: rda_phi
    !local var
    REAL(KIND=pr), DIMENSION( SIZE(rda_phi) ) :: rla_tmp, rla_tphi
    REAL(KIND=pr) :: rl_dx
    INTEGER :: il_obs_level, il_nobs_x, ibi, il_gd_niter
    INTEGER, ALLOCATABLE, DIMENSION(:) :: ila_obs_pos

    rda_phi = 1.0_pr
!!$    il_obs_level = tg_obs%i_obs_level
!!$    il_nobs_x = Mxyz(1)*2**(il_obs_level-1) - 1
!!$    ALLOCATE( ila_obs_pos(il_nobs_x) )
!!$    ila_obs_pos = ( 2**(j_zn-il_obs_level) )*(/(ibi, ibi=1, il_nobs_x)/)-2
!!$    rda_phi = 0.20_pr
!!$    rda_phi( ila_obs_pos ) = 0.9_pr
!!$    rla_tmp = 0.20_pr
!!$    rla_tmp( ila_obs_pos ) = 0.8_pr
!!$    rla_tphi = 0.0_pr
!!$    rla_tphi( ila_obs_pos )= 1.0_pr
!!$    rl_dx = 1.0_pr
!!$    il_gd_niter = 2**(j_zn-il_obs_level)
!!$    CALL gd_projection(rla_tmp, rda_phi, rla_tphi, rl_dx, ip_gd_niter)
!!$    CALL debug('','In default_phi ================================== ')
!!$    IF(par_rank==0) CALL debug(il_obs_level, 'il_obs_level = ')
!!$    IF(par_rank==0) CALL debug(ila_obs_pos,'In default_phi, ila_obs_pos = ')
  END SUBROUTINE default_phi_1d

  !> \computes default trust function for generalized diffusion
  !! \param[in,out] rda_phi
  !! \details the default trus function is based on the obs position at time 0
  !<
  SUBROUTINE default_phi_2d(rda_phi)
    IMPLICIT NONE
    REAL(KIND=pr), DIMENSION(:,:), INTENT(INOUT)  :: rda_phi
    !local var
    !REAL(KIND=pr), DIMENSION( SIZE(rda_phi,1), SIZE(rda_phi,2) ) :: rla_tmp, rla_tphi
    !REAL(KIND=pr) :: rl_dx, rl_dy
    !INTEGER :: il_obs_level, ibi, il_gd_niter
    !INTEGER, DIMENSION(dim) :: ila_nobs
    !INTEGER, ALLOCATABLE, DIMENSION(:) :: ila_obs_pos

    rda_phi = 1.0_pr
  END SUBROUTINE default_phi_2d

  !> \brief change of variable
  !! \param[in] rda_u original variable (old basis)
  !! \param[out] rda_gd variable in the new basis
  !! \detail this subroutine is just an interface to gd_projection
  !<
  SUBROUTINE gd_var_change(rda_u, rda_gd)
    IMPLICIT NONE
    REAL(KIND=pr), DIMENSION(:),            INTENT(IN)  :: rda_u
    REAL(KIND=pr), DIMENSION( SIZE(rda_u) ),INTENT(OUT) :: rda_gd
    !local variables
    REAL(KIND=pr), DIMENSION( SIZE(rda_u) ) :: rla_phi
    REAL(KIND=pr), DIMENSION( :, : ), ALLOCATABLE :: rla_u2d, rla_gd2d, rla_phi2d
    REAL(KIND=pr) :: rl_dx, rl_dy

    rl_dx = 1.0_pr!make it simple for now
    rl_dy = 1.0_pr!make it simple for now
    SELECT CASE (dim)
    CASE(2)!1D + time
       CALL default_phi_1d(rla_phi)!make it simple for now
       CALL gd_projection(rda_u, rda_gd, rla_phi, rl_dx, ip_gd_niter)
    CASE (3)!2D+time
       ALLOCATE( rla_u2d  ( iga_nxyzctl(1),iga_nxyzctl(2) ),&
                 rla_gd2d ( iga_nxyzctl(1),iga_nxyzctl(2) ),&
                 rla_phi2d( iga_nxyzctl(1),iga_nxyzctl(2) ) &
            )
       rla_u2d = RESHAPE( rda_u, iga_nxyzctl(1:2) )
       CALL default_phi_2d(rla_phi2d)!make it simple for now
       CALL gd_projection(rla_u2d, rla_gd2d, rla_phi2d, rl_dx, rl_dy, ip_gd_niter)
       rda_gd = RESHAPE( rla_gd2d, SHAPE(rda_gd) )
    END SELECT
  END SUBROUTINE gd_var_change

  !> \brief Compute GD regularization term
  !! \param[in] rda_u vector for wich the GD regularization term is recquired
  !<
  SUBROUTINE gd_regulb(rda_u, rda_ub, rd_regb)
    IMPLICIT NONE
    REAL(KIND=pr),DIMENSION(:),INTENT(IN) :: rda_u
    REAL(KIND=pr),DIMENSION(:),INTENT(INOUT) :: rda_ub
    REAL(KIND=pr),INTENT(INOUT) :: rd_regb
    !local variables
    REAL(KIND=pr), DIMENSION( SIZE(rda_u) ) :: rla_gd
    REAL(KIND=pr), DIMENSION( SIZE(rda_u) ) :: rla_gdb, rla_resb!adjoint variables
    !recomputing
    CALL gd_var_change(rda_u, rla_gd)
    !End of recomputing
    !zeroing local adjoint variables
    rla_gdb = 0.0_pr
    rla_resb = 0.0_pr
    !End of zeroing
    rla_resb = rla_resb + rd_regb
    rd_regb = 0.0_pr
    rda_ub = rda_ub + rda_u*rla_resb
    rla_gdb= rla_gdb-rla_gd*rla_resb
    rla_resb = 0.0_pr
    CALL gd_var_changeb(rda_u, rda_ub, rla_gdb)

  END SUBROUTINE gd_regulb

  !>
  !<
  SUBROUTINE gd_var_changeb(rda_u, rda_ub, rda_gdb)
    USE parallel
    IMPLICIT NONE
    REAL(KIND=pr),DIMENSION(:),INTENT(IN) :: rda_u
    REAL(KIND=pr),DIMENSION(:),INTENT(INOUT) :: rda_ub, rda_gdb
    !local variables
    REAL(KIND=pr), DIMENSION( SIZE(rda_u) ) :: rla_phi
    REAL(KIND=pr), DIMENSION( :, : ), ALLOCATABLE :: rla_u2d, rla_gd2d, rla_phi2d
    REAL(KIND=pr), DIMENSION( :, : ), ALLOCATABLE :: rla_u2db, rla_gd2db
    REAL(KIND=pr) :: rl_dx, rl_dy
    !recomputing
    IF(par_rank==0) CALL debug('100','In gd_var_changeb --- ', tag=dTRACE)
    rl_dx = 1.0_pr!make it simple for now
    rl_dy = 1.0_pr!make it simple for now
    !End of recomputing

    SELECT CASE (dim)
    CASE(2)!1D + time
       !recomputing
       CALL default_phi_1d(rla_phi)!make it simple for now
       !end of recomputing
       CALL gd_projectionadj(rda_u, rda_ub, rda_gdb, rla_phi, rl_dx, ip_gd_niter)
    CASE (3)!2D+time
       ALLOCATE( rla_u2d  ( iga_nxyzctl(1),iga_nxyzctl(2) ), rla_u2db  ( iga_nxyzctl(1),iga_nxyzctl(2) ),&
                 rla_gd2d ( iga_nxyzctl(1),iga_nxyzctl(2) ), rla_gd2db ( iga_nxyzctl(1),iga_nxyzctl(2) ),&
                 rla_phi2d( iga_nxyzctl(1),iga_nxyzctl(2) ) &
            )
       !zeroing local adjoint variables
       rla_u2db  = 0.0_pr
       rla_gd2db = 0.0_pr
       !end of zeroing
       !recomputing
       IF(par_rank==0) CALL debug('500','In gd_var_changeb --- ', tag=dTRACE)
       rla_u2d = RESHAPE( rda_u, iga_nxyzctl(1:2) )
       IF(par_rank==0) CALL debug('600','In gd_var_changeb --- ', tag=dTRACE)
       CALL default_phi_2d(rla_phi2d)!make it simple for now
       IF(par_rank==0) CALL debug('700','In gd_var_changeb --- ', tag=dTRACE)
       !end of recomputing
       rla_gd2db = rla_gd2db + RESHAPE( rda_gdb, SHAPE(rla_gd2db) )
       rda_gdb   = 0.0_pr
       IF(par_rank==0) CALL debug('800','In gd_var_changeb --- ', tag=dTRACE)
       CALL gd_projectionadj(rla_u2d, rla_u2db, rla_gd2db, rla_phi2d, rl_dx, rl_dy, ip_gd_niter)
       IF(par_rank==0) CALL debug('900','In gd_var_changeb --- ', tag=dTRACE)
       rda_ub   = rda_ub + RESHAPE( rla_u2db, SHAPE(rda_ub) )
       IF(par_rank==0) CALL debug('950','In gd_var_changeb --- ', tag=dTRACE)
       rla_u2db = 0.0_pr
    END SELECT
  END SUBROUTINE gd_var_changeb

  !> \brief initialize environment for twin obs
  !! \param[IN] (LOGICAL) says if observations should be sampled on the boundaries. This is very important since observations should not be sampled on the boundaries if Dirichlet is used for example.
  !! \param[IN] j_obs_sample level at which observationsm are sampled
  !<
  SUBROUTINE init_twin_obs(j_obs_sample, oob)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_obs_sample
    LOGICAL, INTENT(IN) :: oob
    !local variables
    INTEGER  :: i, ibi, il_val, il_idx, il_nobs
    CHARACTER(LEN=ip_fnl) :: ala_obsFName, ala_mtFName
    INTEGER , DIMENSION(:,:), ALLOCATABLE :: ila_idx
    INTEGER , DIMENSION(dim) :: ila_prodinf!local variable used for computation
    INTEGER , DIMENSION(dim) :: ixyz
    INTEGER, DIMENSION(0:dim) :: i_p
    IF(par_rank==0) CALL debug('', 'Entering init_twin_obs *********************', tag=dTRACE)
    SELECT CASE(tg_ep%aa_solver_action)
      CASE (MAKE_OBS)
        ala_obsFName = make_fileName(OBS_DATA, OUTPUT_FILE)
        ala_mtFName  = make_fileName(DMT_DATA, OUTPUT_FILE)
      CASE (MAKE_TOBS)
        ala_obsFName = make_fileName(TOBS_DATA, OUTPUT_FILE)
        ala_mtFName  = make_fileName(TDMT_DATA, OUTPUT_FILE)
    END SELECT
    !compute obs locations and dates
    IF( j_obs_sample > J_MN )THEN
      IF(par_rank==0)THEN
        CALL debug('', '+-+-+-+-+-+-************+-+-+-+-+-###########+-+-+-+-+-+-+-+', tag=dALLWAYS)
        CALL debug('', 'In init_twin_obs: error; obs_level greater than J_MN', tag=dALLWAYS)
        CALL debug(j_obs_sample, '  obs_level = ', tag=dALLWAYS)
        CALL debug(J_MN             , '  J_MIN     = ', tag=dALLWAYS)
        CALL debug('', '  obs_level < J_MIN ensures that all observation points are on the grid', tag=dALLWAYS)
        CALL debug('', ' Check input and run again, do not forget to set J_MN_init')
        CALL debug('', '+-+-+-+-+-+-+-+***********+-+-+-+-+-############+-+-+-+-+-+-+', tag=dALLWAYS)
      END IF
       CALL parallel_finalize
       STOP
    END IF
    tg_obs%ia_nobs(1:dim) = Mxyz(1:dim)*2**(j_obs_sample-1) + 1 - prd(1:dim) !Including boundary points
    tg_obs%ia_nobs(1:dim-1) = tg_obs%ia_nobs(1:dim-1) - 2 * ( 1 - prd( 1:dim-1 ) )*(1-INCLUDE_OBS_BOUNDARIES) !Removes the boundaries in all but the time
    tg_obs%ia_nobs(dim)=tg_obs%ia_nobs(dim)-1 ! do not includ IC points

    i_p(0)= 1
    DO i=1,dim
       i_p(i)=i_p(i-1)*tg_obs%ia_nobs(i)
    END DO
    il_nobs   = i_p(dim)

    IF(par_rank==0) CALL debug( tg_obs%ia_nobs(1:dim), '  tg_obs%ia_nobs(1:dim) ... = ', tag=dTRACE )
    IF(par_rank==0) CALL debug( il_nobs , '  il_nobs  ... = ' , tag=dTRACE)

    CALL set_obsSize( tg_obs, il_nobs, dim, .TRUE., .TRUE. )!Integer coord, no real coord
    CALL set_default_obs( tg_obs )
    CALL set_obs_fName( tg_obs, TRIM(ala_obsFName) )
    tg_obs%i_obs_level = j_obs_sample
    ALLOCATE( iga_obs_idx(il_nobs) )
    !/!\ the next part (up to the end of the subrountine) must be replaced by call to build_regular_int_coord
    !CALL build_regular_int_coord(tg_obs%ia_icoord, ncoords=tg_obs%ia_nobs(1:dim))

    !the index i of  variable ila_prodinf stores the product of the (i-1) first elts of tg_obs%ia_nobs(1:dim), tg_obs%ia_nobs(1:dim) actually gives the shape of the non vectorized obs array

    DO il_idx = 1,il_nobs
       ixyz(1:dim) = INT(MOD(il_idx-1,i_p(1:dim))/i_p(0:dim-1)) ! 3-D index on j_mx level
       tg_obs%ia_icoord(1:dim-1, il_idx) = ixyz(1:dim-1)+(1-INCLUDE_OBS_BOUNDARIES)
       tg_obs%ia_icoord(dim, il_idx) = ixyz(dim)+1
    END DO

    IF(par_rank==0)THEN
      CALL debug(tg_obs%ia_nobs(1:dim), ' tg_obs%ia_nobs(1:dim) = ', tag=dTRACE)
      CALL debug('', 'Exiting init_twin_obs *********************', tag=dTRACE)
    END IF
    CALL extract_obs_info()
  END SUBROUTINE init_twin_obs

  !> \brief Extracts sampling information from the observation data (tg_obs)
  !! This subrountine should be called after the observations have been loaded.
  !! It is assumed that the INTEGER coordinates ( @see the definition of obs structure ) are presents
  !! This subrountine makes sure that the observations are regularly spaced otherwise, the program is terminated
  !<
  SUBROUTINE extract_obs_info()
    USE parallel
    IMPLICIT NONE
    INTEGER, DIMENSION(dim)::&
       ila_min& !min indice of observation in each dimension
      ,ila_max& !max indice of observation in each dimension
      ,ila_nb&  !number of samples in each dimension
      ,ila_nstep& !number of steps between sucessive samples in each dimension
      ,ila_hyp  !Number of observations in the observation hyper-plan defined by a fixed value of each dimension
    INTEGER :: ibi, ibj, il_nobs

    il_nobs = get_obsSize(tg_obs)
    DO ibi=1,dim
      ila_min(ibi)   = MINVAL(tg_obs%ia_icoord(ibi, :))
      ila_max(ibi)   = MAXVAL(tg_obs%ia_icoord(ibi, :))
      ila_hyp(ibi)   = COUNT( tg_obs%ia_icoord(ibi, :)==ila_min(ibi) )
      ila_nb(ibi)    = il_nobs/ila_hyp(ibi)
      ila_nstep(ibi) = ( ila_max(ibi) - ila_min(ibi) )/( ila_nb(ibi)-1 )
    END DO

    !Ensures that the product of the number of samples per dimension equal the total number of observation
    !this is the basic check
    IF (PRODUCT(ila_nb)/=il_nobs)THEN
      IF(par_rank==0)THEN
        CALL debug('In extract_obs_info; Observations not regularly spaced',tag=dALLWAYS)
        CALL debug('     PRODUCT(ila_nb)/=il_nobs',tag=dALLWAYS)
      END IF
      CALL parallel_finalize
    END IF
    DO ibi=1,dim
      DO ibj= ila_min(ibi), ila_max(ibi), ila_nstep(ibi)
      END DO
    END DO

    IF(par_rank==0)THEN
      CALL debug('', 'In extract_obs_info ----------------------------------------', tag=dALLWAYS)
      CALL debug(ila_nb, ' ila_nb = ', tag=dALLWAYS)
      CALL debug('', '------------------------------------------------------------', tag=dALLWAYS)
    END IF
  END SUBROUTINE extract_obs_info

  !> \brief Makes twin obs for twin experiments in data assimilation
  !!
  !<
  SUBROUTINE make_twin_obs()
    USE parallel
    IMPLICIT NONE
    INTEGER :: ibi
    INTEGER, DIMENSION(dim) :: ixyz
    INTEGER, DIMENSION(:), ALLOCATABLE :: ila_pt
    !initialization
    IF(par_rank==0) CALL debug('', 'Entering make_twin_obs *********************', tag=dTRACE)
    CALL compute_obs_idx()
    CALL eval_from_db(iga_obs_idx, expr=VARIABLE  , num=1, real_samples=tg_obs%ra_obs  )
    CALL eval_from_db(iga_obs_idx, expr=SIGMA     , num=0, real_samples=tg_obs%ra_sigma)
    ALLOCATE( ila_pt( SIZE(tg_obs%ra_sigma) ) )
    IF(par_rank==0) CALL debug('', 'computing *****', tag=dTRACE)
    CALL eval_from_db(iga_obs_idx, expr=POINT_TYPE, num=0, int_samples=ila_pt          )
    !Extracts physical coordinates
    DO ibi=1,dim
      CALL eval_from_db( iga_obs_idx, expr=COORDINATE, num=ibi, real_samples=tg_obs%ra_rcoord(ibi, :) )
      tg_obs%ra_dx(ibi) =&
        (MAXVAL(tg_obs%ra_rcoord(ibi, :)) - MINVAL(tg_obs%ra_rcoord(ibi, :)) ) / REAL(tg_obs%ia_nobs(ibi)-1,pr)
    END DO
    tg_obs%l_rcoord = .TRUE.
    !CALL debug(iga_obs_idx, 'iga_obs_idx = ', tag=dTRACE)
    !CALL debug(nwlt, 'nwlt = ', tag=dTRACE)
    !saving observation by the MASTER processor
    IF( par_rank==0 ) THEN
       CALL write_obs(tg_obs)
       CALL debug('', '  In make_twin_obs, obs contains :', tag=dTRACE)
       DO ibi=1,dim
        CALL debug(ibi, '-------------------------------dim ', tag=dTRACE)
        CALL debug(MINVAL(tg_obs%ra_rcoord(ibi, :)), 'MINVAL(tg_obs%ra_rcoord) = ', tag=dTRACE)
        CALL debug(MAXVAL(tg_obs%ra_rcoord(ibi, :)), 'MAXVAL(tg_obs%ra_rcoord) = ', tag=dTRACE)
       END DO
        !CALL debug(MINVAL(x), 'MINVAL(x) = ', tag=dTRACE)
        !CALL debug(MAXVAL(x), 'MAXVAL(x) = ', tag=dTRACE)
        !CALL debug(ila_pt, 'in make_twin_obs, ila_pt = ', tag=dTRACE)
!        DO ibi = 1,dim
!         CALL debug(tg_obs%ia_icoord(ibi, :), 'tg_obs%ia_icoord(ibi, :) = ', tag=dTRACE)
!        END DO
!        DO ibi = 1,dim
!         CALL debug(tg_obs%ra_rcoord(ibi, :), 'tg_obs%ra_rcoord(ibi, :) = ', tag=dALLWAYS)
!        END DO
!!$    CALL print_os(tg_obs)
       CALL debug('', 'Exiting make_twin_obs *********************', tag=dTRACE)
    END IF
  END SUBROUTINE make_twin_obs

  !> \brief Generates a zero  control vector
  !! \param[inout] td_ep exchange parameter
  !<
  SUBROUTINE make_zero_ctl(td_ep)
    USE parallel
    IMPLICIT NONE
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    !local variables
    INTEGER :: il_nctl

    il_nctl = PRODUCT( mxyz(1:dim-1)*2**(j_zn-1)+1-prd(1:dim-1) )
    CALL set_ctlsize(td_ep, il_nctl, ndim=dim-1, npctl=il_nctl )
    td_ep%ra_dctl = 0.0_pr
    td_ep%ra_pctl = 0.0_pr
    !saving by the MASTER processor
    IF( par_rank==0 ) THEN
       CALL write_ep_data(td_ep, TCTL_DATA, OUTPUT_FILE, 'make_default_ctl' )
    END IF
  END SUBROUTINE make_zero_ctl

  !> \brief Generates a default background control vector
  !! \param[inout] td_ep exchange parameter
  !! this subroutine does not save data
  !<
  SUBROUTINE make_default_bg(td_ep)
    USE parallel
    IMPLICIT NONE
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    !local var
    INTEGER :: idim, ibi
    REAL(KIND=pr), DIMENSION(dim)  :: rla_mid, rla_pos, rla_frac
    REAL(KIND=pr), DIMENSION(nwlt) :: dummy

    IF(par_rank==0) CALL debug('', 'Entering make_default_bg *******************************', tag=dTRACE)
    CALL extract_ctl_idx(j_lev)
    rla_mid = ( xyzlimits(1,:) + xyzlimits(2,:) )/2.0_pr
    rla_frac = ABS( xyzlimits(1,:) - xyzlimits(2,:) )/7.0_pr
    dummy = 0.0_pr
    WHERE( ABS( rga_x0-rla_mid ).GT.rla_frac )
       rla_pos = rla_mid - (rga_x0-rla_mid)
    ELSEWHERE
       rla_pos = rla_mid - SIGN( rla_frac, rga_x0-rla_mid )
    END WHERE

    DO idim = 1, dim-1
       dummy = dummy + ( x(:, idim) - rla_pos(idim) )**2
    END DO
    td_ep%ra_b_ctl = 0.0_pr
    td_ep%ra_sigma_ctl = REAL(10**10, pr)
    WHERE(iga_ctl_idx > 0)
       td_ep%ra_b_ctl = 0.5*rg_alpha*exp(-dummy(iga_ctl_idx)/(2.0_pr * rg_sigma**2) )
    END WHERE
    !Gathering informations from every processes, this approach is time consumming
    DO ibi=1,SIZE(iga_ctl_idx)
       CALL parallel_global_sum( REAL=td_ep%ra_b_ctl(ibi) )
    END DO
    IF(par_rank==0) CALL debug('', 'Exiting make_default_bg  *******************************', tag=dTRACE)
  END SUBROUTINE make_default_bg

  !> \brief Generates a zero background control vector
  !! \param[inout] td_ep exchange parameter
  !<
  SUBROUTINE make_zero_bg(td_ep)
    USE parallel
    IMPLICIT NONE
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    !local variables
    INTEGER :: il_nctl

    IF(par_rank==0) CALL debug('', 'Entering make_zero_bg *******************************', tag=dTRACE)
    il_nctl = PRODUCT( mxyz(1:dim-1)*2**(j_zn-1)+1-prd(1:dim-1) )
    CALL set_ctlsize(td_ep, il_nctl, ndim=dim-1, npctl=il_nctl )
    td_ep%ra_sigma_ctl = REAL(10**10, pr)!very large value
    td_ep%ra_b_ctl        = 0.0_pr
    !saving by the MASTER processor
    IF( par_rank==0 ) THEN
       CALL write_ep_data(td_ep, BCTL_DATA, OUTPUT_FILE, 'make_zero_bg' )
    END IF
    IF(par_rank==0) CALL debug('', 'Exiting make_zero_bg  *******************************', tag=dTRACE)
  END SUBROUTINE make_zero_bg

  !> \brief compute a background by scaling the ctl
  !! \param[inout] td_ep exchange parameter
  !! \param[in] rd_scale scale factor
  !<
  SUBROUTINE make_bg_from_ctl(td_ep, rd_scale)
    USE parallel
    IMPLICIT NONE
    TYPE(exchange_param), INTENT(INOUT) :: td_ep
    REAL(pr), INTENT(IN) :: rd_scale
    !local vars
    INTEGER :: il_nctl
    !REAL(pr), INTENT(IN) :: rda_scale

    IF(par_rank==0) CALL debug('', 'Entering make_bg_from_ctl *******************************', tag=dTRACE)
    il_nctl = PRODUCT( mxyz(1:dim-1)*2**(j_zn-1)+1-prd(1:dim-1) )
    CALL set_ctlsize(td_ep, il_nctl, ndim=dim-1, npctl=il_nctl )
    CALL read_ep_data(td_ep, CTL_DATA, INPUT_FILE)
    td_ep%ra_sigma_ctl = 1.0_pr
    td_ep%ra_b_ctl = rd_scale*td_ep%ra_dctl !+ td_ep%rl_sigmaB
    !saving by the MASTER processor
    IF( par_rank==0 ) THEN
       CALL write_ep_data(td_ep, BCTL_DATA, OUTPUT_FILE, 'make_bg_from_ctl' )
    END IF
    IF(par_rank==0) CALL debug('', 'Exiting make_zero_bg  *******************************', tag=dTRACE)
  END SUBROUTINE make_bg_from_ctl

  SUBROUTINE print_obs(ida_obs_coord, rda_uobs)
    USE parallel
    IMPLICIT NONE
    INTEGER , DIMENSION(:,:), INTENT(IN) :: ida_obs_coord
    REAL(pr), DIMENSION(:), INTENT(IN) :: rda_uobs
    INTEGER ::  ibj

    !print by the MASTER processor
    IF( par_rank==0 ) THEN
       WRITE(*,*) ' Num  Coord1  Coord2  Value'
       WRITE(*,*) '--------------------------'

       DO ibj = 1, SIZE(rda_uobs)
          WRITE(*, '(I5, I8, I8, E10.2)') ibj, ida_obs_coord(:, ibj), rda_uobs(ibj)
       END DO
    END IF
  END SUBROUTINE print_obs
!!!!!!!!!!!!!!!!!!!!
END MODULE user_case
