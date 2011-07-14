!!$MODULE CMA_input
!!$
!!$  USE precision
!!$  IMPLICIT NONE
!!$  PRIVATE
!!$
!!$  INTEGER :: N_Q, N_input_names, N_output_names
!!$  REAL(pr), DIMENSION(:), ALLOCATABLE :: Q 
!!$  CHARACTER (LEN=256), DIMENSION(:), ALLOCATABLE ::  input_name_array, output_name_array
!!$  LOGICAL :: CMA_active=.FALSE., CMA_test=.FALSE.
!!$  
!!$
!!$  PUBLIC :: N_Q, N_input_names, N_output_names, Q, input_name_array, output_name_array
!!$  PUBLIC :: read_CMA_input, CMA_active, CMA_test
!!$
!!$  CONTAINS
!!$    
!!$    SUBROUTINE read_CMA_input(iarg)
!!$      USE precision
!!$      USE input_file_reader
!!$#ifdef _MSC_VER
!!$      USE DFLIB
!!$#endif
!!$      IMPLICIT NONE
!!$
!!$	  INTEGER :: iarg
!!$#ifdef _MSC_VER
!!$      INTEGER(2) :: i
!!$#else
!!$      INTEGER(4) :: i
!!$#endif
!!$      CHARACTER (LEN=256) ::  inputline
!!$      INTEGER :: rec_len, Nrec, rec_beg, rec_end, rec_beg_n, rec_beg_p, next_rec, Nparams, k, itmp
!!$      
!!$    
!!$    ! Use the first argument as the input file name if is exists
!!$
!!$      !input line arguments tested
!!$      !n=2p=2p=-.5n=2p=test.inpp=test1.inpn=0
!!$
!!$      i=iarg
!!$      CALL getarg( i, inputline )
!!$      
!!$      PRINT *,'inputline:', inputline
!!$      
!!$      rec_len = LEN(TRIM(inputline))
!!$      rec_end = 0
!!$      Nrec = 0
!!$            
!!$      DO WHILE(rec_end < rec_len) 
!!$         rec_beg=INDEX(inputline(rec_end+1:rec_len),'n=')
!!$         !PRINT *, 'test:',INDEX(inputline(rec_end+rec_beg:MIN(rec_end+rec_beg+1,rec_len)),'n=')
!!$         IF(rec_beg>0) THEN
!!$            Nrec = Nrec + 1  
!!$            rec_end = rec_end + rec_beg + 1 
!!$            rec_beg=INDEX(inputline(rec_end+1:rec_len),'p=')-1
!!$            IF(rec_beg == -1) rec_beg = rec_len - rec_end
!!$            !PRINT *,'Nparamsline:', inputline(rec_end+1:rec_end+rec_beg)
!!$            READ(UNIT=inputline(rec_end+1:rec_end+rec_beg),FMT='(I4)') Nparams       ! transform to integer
!!$            rec_end = rec_end + rec_beg 
!!$            IF(Nrec == 1) THEN
!!$               N_Q = Nparams
!!$               IF(ALLOCATED(Q)) DEALLOCATE(Q); IF(Nparams>0) ALLOCATE(Q(1:Nparams))
!!$            ELSE IF(Nrec == 2) THEN
!!$               N_input_names = Nparams
!!$               IF(ALLOCATED(input_name_array)) DEALLOCATE(input_name_array); IF(Nparams>0) ALLOCATE(input_name_array(1:Nparams))
!!$            ELSE IF(Nrec == 3) THEN
!!$               N_output_names = Nparams
!!$               IF(ALLOCATED(output_name_array)) DEALLOCATE(output_name_array); IF(Nparams>0) ALLOCATE(output_name_array(1:Nparams))
!!$            END IF
!!$		    next_rec=rec_end+INDEX(inputline(rec_end+1:rec_len),'n=')-1
!!$            IF(next_rec == rec_end-1) next_rec = rec_len+1
!!$			IF(Nparams==0) rec_end=next_rec-1
!!$            DO k=1,Nparams
!!$               rec_beg=INDEX(inputline(rec_end+1:rec_len),'p=')
!!$               IF(rec_beg==0) THEN
!!$                  WRITE(*,'("INPUT ERROR: no record p= is found")') 
!!$                  WRITE(*,'("PROGRAM is TERMINATED")')
!!$                  STOP
!!$               END IF
!!$               rec_end = rec_end + rec_beg+1
!!$               rec_beg_p=INDEX(inputline(rec_end+1:rec_len),'p=')
!!$               rec_beg_n=INDEX(inputline(rec_end+1:rec_len),'n=')
!!$               IF(MIN(rec_beg_p,rec_beg_n)/=0 ) THEN
!!$                  rec_beg = MIN(rec_beg_p,rec_beg_n)-1
!!$               ELSE IF(MIN(rec_beg_p,rec_beg_n)==0 .AND. MAX(rec_beg_p,rec_beg_n) /=0) THEN
!!$                  rec_beg = MAX(rec_beg_p,rec_beg_n)-1
!!$               ELSE
!!$                  rec_beg = rec_len - rec_end
!!$               END IF
!!$               IF(rec_beg <= 0 .OR. rec_end >= next_rec) THEN
!!$                  WRITE(*,'("INPUT ERROR: # of parematers in input line is ",I4," out of ",I4)') k-1, Nparams
!!$                  WRITE(*,'("PROGRAM is TERMINATED")')
!!$                  STOP
!!$               END IF
!!$               !PRINT *,'line:', inputline(rec_end+1:rec_end+rec_beg)
!!$               IF(Nrec == 1) THEN
!!$			      IF( INDEX(inputline(rec_end+1:rec_end+rec_beg),'.') > 0)  THEN
!!$                    READ(UNIT=inputline(rec_end+1:rec_end+rec_beg),FMT='(E14.8)') Q(k) ! read floaign point format
!!$                  ELSE
!!$			        READ(UNIT=inputline(rec_end+1:rec_end+rec_beg),FMT='(I8)') itmp    ! read integer format
!!$					Q(k) = REAL(itmp,pr)
!!$                  END IF	
!!$				  PRINT *, k,'Q=',Q(k)
!!$               ELSE IF(Nrec == 2) THEN
!!$                  READ(UNIT=inputline(rec_end+1:rec_end+rec_beg),FMT='(A256)') input_name_array(k) ! transform to CHAR*256
!!$               ELSE IF(Nrec == 3) THEN
!!$                  READ(UNIT=inputline(rec_end+1:rec_end+rec_beg),FMT='(A256)') output_name_array(k) ! transform to CHAR*256
!!$               END IF
!!$               rec_end = rec_end + rec_beg 
!!$            END DO
!!$            IF(Nrec == 1)  PRINT *,'Nparams=',Nparams, ' Q=',Q
!!$            IF(Nrec == 2)  THEN 
!!$               DO k = 1, Nparams
!!$                  PRINT *, 'k=',k,' input_name_array=',TRIM(input_name_array(k))
!!$               END DO
!!$            END IF
!!$            IF(Nrec == 3)  THEN 
!!$               DO k = 1, Nparams
!!$                  PRINT *, 'k=',k,' output_name_array=',TRIM(output_name_array(k))
!!$               END DO
!!$            END IF
!!$         ELSE
!!$            rec_end = rec_end + rec_beg  
!!$         END IF
!!$      END DO
!!$      
!!$    END SUBROUTINE read_CMA_input
!!$
!!$END MODULE CMA_input



MODULE user_case
  !
  ! Case non-hydrostatic primitive equations
  USE precision
  USE elliptic_vars
  USE elliptic_mod
  USE field
  USE input_file_reader
  USE io_3D_vars
  USE pde
  USE share_consts
  USE share_kry
  USE sizes
  USE util_mod
  USE util_vars
  USE vector_util_mod
  USE wavelet_filters_mod
  USE wlt_vars
  USE wlt_trns_vars
  USE wlt_trns_mod
  USE wlt_trns_util_mod
  USE fft_module
  USE SGS_incompressible
  !
  ! case specific variables
  !
  INTEGER n_var_eta       ! start of eta variable in u array 
  INTEGER n_var_vorticity ! start of vorticity in u array (Must exist)
  INTEGER n_var_pressure  ! start of pressure in u array  (Must exist)

!!$  INTEGER n_var_modvort   ! location of modulus of vorticity
!!$  INTEGER n_var_modSij    ! location of modulus of Sij
!!$  INTEGER n_var_modVel    ! location of velocity magnitude
  INTEGER :: n_var_mask   ! variable for penalization mask 
  INTEGER :: n_var_force  ! variable for wind forcing


!!$  LOGICAL :: adaptMagVort, adaptNormS, adaptMagVel
!!$  LOGICAL :: saveMagVort, saveNormS

  INTEGER  :: Nprms
  REAL(pr) :: Fr, t_force_adapt, delta_i, delta_m, delta_s, Pl, A_LH, tol_ex
  REAL(pr) :: R_obst, Q_obst
  REAL(pr) :: Ftop, Htop
  REAL(pr) :: Rfloor, eta_eta, W_eta, c_s, c_z
  REAL (pr), DIMENSION(:), ALLOCATABLE :: grav
  REAL(pr), DIMENSION(:), ALLOCATABLE :: xyz_floor
  REAL(pr), DIMENSION(:), ALLOCATABLE :: Rxyz_obst, grad_P
  REAL (pr) :: t_av, tau_av, t_decision, drag_max
  REAL (pr) :: x_sponge(0:1), del_sponge(0:1), eta_sponge
  LOGICAL :: sponge_active, pressure_BC_implicit, dynamic_pressure
  LOGICAL :: divergence_correction
  REAL(pr), DIMENSION(:), ALLOCATABLE :: chi_sponge 
  LOGICAL :: divgrad
CONTAINS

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
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i

    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE Non-hydrostatic Primitive Equations'
    PRINT *, '*****************************************************'


    !------------ setting up default values 

    n_integrated = dim+1 ! uvw - # of equations to solve without SGS model
    n_var_eta = dim + 1  ! eta variable
 
    n_integrated = n_integrated + n_var_SGS ! adds additional equations for SGS model
    
    n_time_levels = 1  !--# time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 2 !--1 pressure at one time level, 3 wind forcing

    IF (imask_obstacle) THEN
       n_var_additional = n_var_additional + 1 ! +1  mask function
       n_var_mask       = n_integrated + n_var_additional !mask function
    ELSE
       n_var_mask       = 0 !mask
    END IF

    n_var_pressure  = n_integrated + 1 !pressure
    n_var_force     = n_integrated + 2 !wind forcing

!!$    IF( adaptMagVort .or. saveMagVort ) THEN
!!$       n_var_additional = n_var_additional +1
!!$       n_var_modvort    = n_integrated + n_var_additional ! (wi.wi)^0.5vorticity magnitude
!!$    END IF
!!$    IF( adaptNormS .OR. saveNormS) THEN
!!$       n_var_additional = n_var_additional +1
!!$       n_var_modSij     = n_integrated + n_var_additional ! (SijSij)^0.5
!!$    END IF
!!$    IF( adaptMagVel ) THEN
!!$       n_var_additional = n_var_additional +1
!!$       n_var_modVel     = n_integrated + n_var_additional ! (UiUi)^0.5
!!$    END IF

    n_var = n_var_time_levels + n_var_additional !--Total number of variables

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

                   WRITE (u_variable_names(1), u_variable_names_fmt) 'U    '
    IF( dim >= 2 ) WRITE (u_variable_names(2), u_variable_names_fmt) 'V    '
    IF( dim >= 3 ) WRITE (u_variable_names(3), u_variable_names_fmt) 'W    '
    WRITE (u_variable_names(n_var_eta), u_variable_names_fmt)        'eta  '
    WRITE (u_variable_names(n_var_pressure), u_variable_names_fmt)   'P    '
    WRITE (u_variable_names(n_var_force), u_variable_names_fmt)      'wind '
    IF( n_var_mask /= 0 ) WRITE (u_variable_names(n_var_mask), u_variable_names_fmt) 'Mask  '
!!$    IF( adaptMagVort .OR. saveMagVort) WRITE (u_variable_names(n_var_modvort), u_variable_names_fmt) 'modWij'
!!$    IF( adaptNormS .OR. saveNormS)   WRITE (u_variable_names(n_var_modSij), u_variable_names_fmt)  'modSij'

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !

    !
    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt = .TRUE. !--Initially adapt on integrated variables at first time level
    n_var_adapt(n_var_eta,0) = .TRUE. !--Do not adapt on eta
    n_var_adapt(n_var_pressure,0) = .TRUE. !-- adapt on pressure
    n_var_adapt(n_var_force,0) = .TRUE. !-- adapt on wind forcing
    n_var_adapt(1:dim,0) = .TRUE. !--After first time step adapt on  velocity
    IF( n_var_mask /= 0 ) n_var_adapt(n_var_mask,0) = .TRUE.

    !eventually adapt to mdl variables    n_var_adapt(1:dim+2,1) = .TRUE. !--After first time step adapt on  velocity and Ilm and Imm

    n_var_adapt(1:dim,1) = .TRUE. !--After first time step adapt on  velocity
!n_var_adapt(dim,1) = .FALSE. !--After first time step adapt on  velocity
    n_var_adapt(n_var_eta,1) = .TRUE. !--Do not adapt on eta
    n_var_adapt(n_var_pressure,1) = .TRUE. !-- adapt on pressure
    n_var_adapt(n_var_force,1) = .TRUE. !-- adapt on wind forcing
    IF( n_var_mask /= 0 ) n_var_adapt(n_var_mask,1) = .TRUE. !--Adapt on mask
 
!!$    IF( adaptMagVort ) n_var_adapt(n_var_modvort,1)  = .TRUE.
!!$    IF( adaptNormS )   n_var_adapt(n_var_modSij,1 )  = .TRUE.
    

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate(1:n_integrated,0) = .TRUE. 
    n_var_interpolate(1:n_integrated,1) = .TRUE. 

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var_pressure,0) = .TRUE. 
    n_var_interpolate(1:n_var_pressure,1) = .TRUE. 

!!$    IF( saveMagVort ) n_var_interpolate(n_var_modvort,:) = .TRUE. 
!!$    IF( saveNormS )   n_var_interpolate(n_var_modSij,:) = .TRUE.
    !
    ! setup which components we have an exact solution for

    n_var_exact_soln(:,0:1) = .FALSE.

    !
    ! variables required for restart
    !
    n_var_req_restart = .FALSE.
    n_var_req_restart(1:dim)	        = .TRUE. !restart with velocities and pressure to begin with!
    n_var_req_restart(n_var_eta)        = .TRUE. !restart with eta to begin with!
    n_var_req_restart(n_var_pressure)	= .TRUE. !

    ! no pressure for restart from initial file
    !n_var_req_restart(n_var_pressure ) = .TRUE.

    !
    ! setup which variables we will save the solution
    !
    n_var_save(1:n_integrated) = .TRUE. ! all integrated variables are saved
    n_var_save(n_var_pressure) = .TRUE.
    n_var_save(n_var_force) = .TRUE.
    IF( n_var_mask /= 0 ) n_var_save(n_var_mask) = .TRUE. ! save all for restarting code
!!$    IF( saveMagVort ) n_var_save(n_var_modvort)  = .TRUE.
!!$    IF( saveNormS )   n_var_save(n_var_modSij)  = .TRUE.
    
    !
    !--Time level counters for NS integration
    !   Used for integration meth2
    ! n0 is current time step
    ! n1 is t_n-1 time step
    ! n2 is t_n-2 time step
    !
    n0 = 1; n1 = n0+dim; n2 = n1+dim


    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )


    !
	! Setup a scaleCoeff array of we want to tweak the scaling of a variable
	! ( if scaleCoeff < 1.0 then more points will be added to grid 
	!
   
    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    Umn = 0.0_pr !set up here if mean quantities anre not zero and used in scales or equation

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



  END SUBROUTINE  user_setup_pde

!!$  SUBROUTINE  user_read_command_line_input
!!$ 	USE share_consts
!!$    !USE CMA_input
!!$	IMPLICIT NONE
!!$    INTEGER:: i
!!$
!!$    !***************************************************************
!!$    !CALL read_CMA_input(1) !input parameter is the # of the argument 
!!$    !***************************************************************
!!$
!!$    file_name = TRIM(input_name_array(1))
!!$	CMA_active = .TRUE.
!!$
!!$
!!$  END SUBROUTINE 
!!$
!!$  !
  ! read variables from input file for this user case 
  !
  SUBROUTINE  user_read_input()
    USE share_consts
    !USE CMA_input
    IMPLICIT NONE
    INTEGER:: i
    CHARACTER (LEN=4) :: id_string
    
    call input_real ('Fr',Fr,'stop', ' Fr: Froude number') 
    
    call input_real ('t_force_adapt',t_force_adapt,'stop', ' Fr: Froude number') 
    
!!$    call input_logical ('adaptMagVort',adaptMagVort,'stop', &
!!$         '  adaptMagVort, Adapt on the magnitude of vorticity')
!!$    
!!$    call input_logical ('adaptNormS',adaptNormS,'stop', &
!!$         '  adaptNormS, Adapt on the L2 of Sij')
!!$    
!!$    call input_logical ('adaptMagVel',adaptMagVel,'stop', &
!!$         '  adaptMagVel, Adapt on the magnitude of velocity')
!!$
!!$    saveMagVort = .FALSE.
!!$    call input_logical ('saveMagVort',saveMagVort,'default', &
!!$         '  if .TRUE. adds and saves magnitude of vorticity')
!!$    
!!$    saveNormS = .FALSE.
!!$    call input_logical ('saveNormS',saveNormS,'default', &
!!$         '  if .TRUE. adds and saves magnitude of strain rate')
!!$    
!!$    !================= Joint-flat plate parameters =================
!!$    call input_integer ('Nprms',Nprms,'stop',' Nplate: number of plate segments')
!!$    
!!$    call input_real ('R_obst',R_obst,'stop', ' R_obst: radius of sphere (in fraction of half width)')
!!$    call input_real ('Q_obst',Q_obst,'stop', ' Q_obst: angle (DEG) of the first principal axis')
!!$    pi = 2.0_pr*ASIN(1.0_pr)
!!$    
!!$    ALLOCATE(Rxyz_obst(dim))
!!$    Rxyz_obst = R_obst
!!$    call input_real_vector ('Rxyz_obst',Rxyz_obst(1:dim-1),dim-1,'default', &
!!$         '  Principal axes (measured in fraction of half width)')
!!$   
!!$    t_av = 0.0_pr
!!$    call input_real ('t_av',t_av,'default', ' t_av: time after which the averaging starts')
!!$    
!!$    t_decision = t_begin + 0.2_pr*(t_end-t_begin)
!!$    call input_real ('t_decision',t_decision,'default', ' t_decision: time after which the code stops if drag is too large')
!!$    
!!$    drag_max = 10.0_pr
!!$    call input_real ('drag_max',drag_max,'default', ' drag_max: sets up drag-av to drag_max is after t_decision drag_av is reached drag_max')
!!$    
!!$    tau_av = 0.1_pr*(t_end-t_av)
!!$    
!!$    tau_av = 0.1_pr*(t_end-t_av)
!!$    call input_real ('tau_av',tau_av,'default', ' tau_av: exponential time average constant')
!!$    
!!$    IF(CMA_active) THEN
!!$       IF(Nprms /= N_Q) THEN
!!$          PRINT *, 'ERROR: Nprms/=N_Q, Nprms=',Nprms, ' N_Q=',N_Q
!!$          STOP
!!$       END IF
!!$       Q_obst       = Q(1)
!!$       Rxyz_obst(1) = Q(2)
!!$       Rxyz_obst(2) = R_obst**2/Rxyz_obst(1) 
!!$       
!!$       PRINT *, 'read from CMA line input: Q_obst=',Q_obst,' Rxyz_obst=',Rxyz_obst
!!$       
!!$       WRITE(id_string,'(I4.4)') INT(Q(N_Q))
!!$       file_gen = TRIM(output_name_array(1)) // '.id' // id_string // '.' 
!!$       OPEN(UNIT=17,FILE='results/' // TRIM(file_gen) // 'geom', STATUS='UNKNOWN')
!!$       WRITE(17,'("Geometry (Q,Ro,Rxyz): ",I2,1x,10(F10.5,1x))') Nprms,Q_obst,R_obst,Rxyz_obst
!!$       CLOSE(17)
!!$       
!!$    END IF
!!$    
!!$    Q_obst = Q_obst / 180_pr * pi ! angle in radians
!!$    
    sponge_active = .FALSE.
    call input_logical ('sponge_active',sponge_active,'default', &
         '  if .TRUE. adds sponge layer to dump velocity fluctuations')
!!$    
    IF(sponge_active) THEN
       
       x_sponge = 1.0E+14_pr
       call input_real_vector('x_sponge', x_sponge, 2, 'default',&
            ' x_sponge: (xmin,xmax) location of sponge layer to dump velocity fluctuations')
       
       del_sponge = 1.0_pr
       call input_real_vector ('del_sponge', del_sponge, 2, 'default', &
            ' del_sponge: width of sponge layers at xsponge(0:1) locations')
       
       eta_sponge = 1.0_pr
       call input_real ('eta_sponge',eta_sponge,'default', &
            ' eta_sponge: characteristic dumping time of sponge layer')
    END IF
    


    call input_real ('Ftop',Ftop,'stop', ' Ftop: magnitude of distributed force at the top layer')
    call input_real ('Htop',Htop,'stop', ' Htop: height of distributed force at the top layer')
    eta_eta = 0.1_pr
    call input_real ('eta_eta',eta_eta,'default', ' eta_eta: parameter for vertical diffusion of eta')
    
    W_eta = 0.0_pr
    call input_real ('W_eta',W_eta,'default', ' W_eta <=0: parameter for vertical convection of eta')
    
    Rfloor = 2.0_pr*(xyzlimits(2,dim)-xyzlimits(1,dim))
    call input_real ('Rfloor',Rfloor,'default', ' Rfloor: radius of the ocean floor')
    
    ALLOCATE(xyz_floor(dim))
    xyz_floor = 0.0_pr
    xyz_floor(dim) = xyzlimits(1,dim)+0.1*(xyzlimits(2,dim)-xyzlimits(1,dim))+Rfloor
    call input_real_vector('xyz_floor', xyz_floor, dim, 'default',&
         'xyz_floor: coordinate of the center of the circle representing the ocena floor')
    
    pressure_BC_implicit = .TRUE. 
    call input_logical ('pressure_BC_implicit',pressure_BC_implicit,'default', &
         '  if T - decomposition P = p + eta is used.  Otherwise solved for P')

    dynamic_pressure = .TRUE. 
    call input_logical ('dynamic_pressure',dynamic_pressure,'default', &
         '  if T - solve for dynamic pressure Pd, P = Pd - z/Fr^2, achieved by imposing grad_P = (0,0,-1)/Fr^2')
    
    divergence_correction = .FALSE. 
    call input_logical ('divergence_correction',divergence_correction,'default', &
         '  if T, additional projection is perfromed to ensure that the velcity on interpolated mesh is div-free')

    call input_real ('c_s',c_s,'stop', ' c_s:  time to stop integrating')
    call input_real ('c_z',c_z,'stop', ' c_z:  to set time step delta tao = c_z delta z')

    call input_real ('Fr',Fr,'stop', ' Fr: Froude number')

    call input_real ('delta_i',delta_i,'stop', ' delta_i: Charney boundary layer scale')

    call input_real ('delta_m',delta_m,'stop', ' delta_m: Munk boundary layer scale')

    call input_real ('delta_s',delta_s,'stop', ' delta_s: Bottom drag coefficient')

    call input_real ('Pl',Pl,'stop', ' Pl: Planetary number')
    
    call input_real ('A_LH',A_LH,'stop', ' A_LH: Ratio of horizontal to depth length scales (and velocity scales)')

    call input_real ('tol_ex',tol_ex,'stop', ' tol_ex:  to set stop integration if error is less than tol_ex')

    IF(ALLOCATED(grav)) DEALLOCATE(grav)
    ALLOCATE(grav(dim))
    grav = 0.0_pr
    grav(dim) = -(delta_i**2)/(Fr**2)

    ALLOCATE(grad_P(dim))
    grad_P = 0.0_pr
!!$    grad_P(1) = -1.0_pr
    call input_real_vector ('grad_P',grad_P,dim,'default', &
         '  grad_P: mean pressure gradient')

    IF(dynamic_pressure) THEN
       grad_P = grad_P + grav
    END IF
   
 END SUBROUTINE  user_read_input

  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u          - array to fill in the exact solution
  ! nlocal       - number of active wavelets   
  ! ne_local        - total number of equations
  ! t          - time of current time step s
  ! l_n_var_exact_soln_index - index into the elements of u for which we need to 
  !                            find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i


    ! There is no exact solution

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local

    INTEGER :: i,ie !TEST

    INTEGER, DIMENSION(2) :: SEED
    REAL (pr) ::   Uprime=0.0e-3_pr
    REAL (pr) ::   Umean,U2mean

	!add or overtise teh values in the fileds
    IF (IC_restart_mode==3 ) THEN !in the case of restart
	   !if restarts - DO NOTHING
    ELSE IF (IC_restart_mode==2) THEN  ! Initial conditions read from data file 
       !
	   ! Modify appropriate values
       ! 
       !u(:,n_var_pressure) = 1.0_pr
    ELSE IF (IC_restart_mode==1) THEN !initialization from random field
!!$       CALL randspecU(iter)

    ELSE IF (IC_restart_mode==0) THEN

       u(:,dim) = 1e-10_pr
       u(:,n_var_pressure) = 1e-10_pr
       u(:,n_var_eta) = 1.0e-10_pr  !0.0_pr   !1.0_pr !e-10 
       !u(:,n_var_eta) = 1.0_pr+0.001_pr*exp(-log(2.0_pr)*((x(:,1)-0.5_pr)**2)/0.004_pr)                !1D Gaussian
       !u(:, n_var_eta) = sin(PI*x(:, 2))*(cos(PI*(2.0_pr*x(:, 1)+1.0_pr))+1.0_pr)
       !u(:, 1) = -cos(PI*x(:, 2))*(cos(PI*(2.0_pr*x(:, 1)+1.0_pr))+1.0_pr)
       !u(:, 2) = -2.0_pr*PI*sin(PI*x(:, 2))*sin(PI*(2.0_pr*x(:, 1)+1.0_pr))


    END IF

  END SUBROUTINE user_initial_conditions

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
    USE penalization
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u
    REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du
    REAL (pr), DIMENSION (ne_local, nlocal, dim) :: d2u

    INTEGER :: i, ie, ie1, ii, shift
    !REAL (pr), DIMENSION (ne_nlocal,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !PRINT *, 'bc beg', MINVAL(Lu), MAXVAL(Lu)
    !PAUSE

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
                 IF(ie <= dim) THEN 
                   IF( ABS(face(ie)) == 1 .AND. .NOT.(ie == dim .AND. face(dim) == 1) )THEN ! all sides except W on top
                   !IF( ABS(face(ie)) == 1) THEN ! all sides 
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !no penetration: Vnormal = 0
                   ELSE IF( ie == dim .AND. face(dim) == 1 .AND. .NOT.ALL(face(1:dim-1) == 0 ) ) THEN ! W on top; edges only
                      Lu(shift+iloc(1:nloc)) = 0.0_pr
                      DO ie1 = 1, (dim-1)    
                         Lu(shift+iloc(1:nloc)) =  Lu(shift+iloc(1:nloc))+ face(ie1)*du(ie,iloc(1:nloc),ie1)  !dw/dn=0 on horizontal plane            
                      END DO
                   ELSE IF( ABS(face(ie)) == 0 ) THEN
                      IF(imask_obstacle) THEN
                         Lu(shift+iloc(1:nloc)) = penal(iloc(1:nloc))*u(shift+iloc(1:nloc))
                         DO ie1 = 1, dim !no stress: du/dn=0, n - normal
                            Lu(shift+iloc(1:nloc)) =  Lu(shift+iloc(1:nloc)) &
                                                   + (1.0_pr-penal(iloc(1:nloc)))*face(ie1)*du(ie,iloc(1:nloc),ie1)  
                         END DO
                      ELSE
                         Lu(shift+iloc(1:nloc)) = 0.0_pr
                         DO ie1 = 1, dim !no stress: du/dn=0, n - normal
                            Lu(shift+iloc(1:nloc)) =  Lu(shift+iloc(1:nloc)) + face(ie1)*du(ie,iloc(1:nloc),ie1)  
                         END DO
                      END IF
                   END IF
                
                    IF( ABS(face(1)) == 1  ) THEN                          ! E, W faces
                       IF(ie == 2) THEN !V
                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions (no slip)
                       END IF
                    END IF
                 END IF


!!$                 IF(ie <= dim) THEN 
!!$                    IF( face(dim) == 1  ) THEN                      ! top face
!!$                       IF(ie == 1) THEN !U
!!$                          Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          
!!$                       END IF
!!$                    ELSE IF( face(dim) == -1  ) THEN                      ! bottom face
!!$                       IF(ie == 1) THEN !U
!!$                          Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions (no slip)
!!$                       END IF
!!$                    ELSE IF( ABS(face(1)) == 1  ) THEN                          ! E, W faces
!!$                       IF(ie == 1) THEN !U
!!$                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions (no slip)
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions (no slip)
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions (no slip)
!!$                       END IF
!!$                    ELSE IF( ABS(face(dim-1)) == 1  ) THEN                          ! N, S faces
!!$                       IF(ie == 1) THEN !U
!!$                          Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)  !Neuman conditions
!!$                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                       ELSE IF(ie == 3) THEN !W
!!$                          Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                       END IF
!!$                    END IF
!!$                 END IF
                !--- BCs for eta
                IF(ie == dim+1) THEN
                   IF(face(dim) == -1 ) THEN ! Zmin face (entire face ) 
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),dim)   !Neuman conditions
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions   
                   END IF
                END IF
             END IF

          END IF
       END DO
    END DO
    !PRINT *, 'bc end', MINVAL(Lu), MAXVAL(Lu)
    !PAUSE
    !default SGS BC, can be explicitely deifined below instead of calling default BCs
    !CALL SGS_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth) 

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    USE penalization
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    INTEGER :: i, ie, ie1, ii, shift
    ! REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !PRINT *, 'bc_diag beg', MINVAL(Lu_diag), MAXVAL(Lu_diag)
    !PAUSE

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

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

                IF(ie <= dim) THEN
                   IF( ABS(face(ie)) == 1 .AND. .NOT.(ie == dim .AND. face(dim) == 1 ) ) THEN ! ALL side faces, except W on top 
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !no penetration: Vnormal = 0
                   ELSE IF( ie == dim .AND. face(dim) == 1 .AND. .NOT.ALL(face(1:dim-1) == 0) )THEN ! W on top; edges only
                      Lu_diag(shift+iloc(1:nloc)) = 0.0_pr
                      DO ie1 = 1, (dim-1) !no stress: du/dn=0, n - normal
                         Lu_diag(shift+iloc(1:nloc)) =  Lu_diag(shift+iloc(1:nloc)) + face(ie1)*du(iloc(1:nloc),ie1)  !dw/dn=0 on horizontal plane             
                      END DO
                   ELSE IF( ABS(face(ie)) == 0  )THEN
                      IF(imask_obstacle) THEN
                         Lu_diag(shift+iloc(1:nloc)) = penal(iloc(1:nloc))
                         DO ie1 = 1, dim !no stress: du/dn=0, n - normal
                            Lu_diag(shift+iloc(1:nloc)) =  Lu_diag(shift+iloc(1:nloc)) &
                                 + (1.0_pr-penal(iloc(1:nloc)))*face(ie1)*du(iloc(1:nloc),ie1)  
                         END DO
                      ELSE
                         Lu_diag(shift+iloc(1:nloc)) = 0.0_pr
                         DO ie1 = 1, dim !no stress: du/dn=0, n - normal
                            Lu_diag(shift+iloc(1:nloc)) =  Lu_diag(shift+iloc(1:nloc)) + face(ie1)*du(iloc(1:nloc),ie1)  
                         END DO
                      END IF
                   END IF
                   IF( ABS(face(1)) == 1  ) THEN                          ! E, W faces
                        IF(ie == 2) THEN !V
                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions (no slip)
                       END IF
                    END IF

                 END IF
!!$                IF(ie <= dim) THEN 
!!$                    IF( face(dim) == 1  ) THEN                      ! top face
!!$                       IF(ie == 1) THEN !U
!!$                          Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          
!!$                       END IF
!!$                    ELSE IF( face(dim) == -1  ) THEN                      ! bottom face
!!$                       IF(ie == 1) THEN !U
!!$                          Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),dim)  !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),dim) !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions (no slip)
!!$                       END IF
!!$                    ELSE IF( ABS(face(1)) == 1  ) THEN                          ! E, W faces
!!$                       IF(ie == 1) THEN !U
!!$                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions (no slip)
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions (no slip)
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions (no slip)
!!$                       END IF
!!$                    ELSE IF( ABS(face(dim-1)) == 1  ) THEN                          ! N, S faces
!!$                       IF(ie == 1) THEN !U
!!$                          Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
!!$                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                       ELSE IF(ie == 3) THEN !W
!!$                          Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!!$                       END IF
!!$                    END IF
!!$                 END IF
                !--- BCs for eta
                IF(ie == dim +1) THEN
                   IF( face(dim) == -1 ) THEN ! Zmin face (face internal points) 
                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),dim)   !Neuman conditions
                      !Lu_diag(shift+iloc(1:nloc)) = 1.0_pr                       !Dirichlet conditions !no slip
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO
    
    !PRINT *, 'bc_diag end', MINVAL(Lu_diag), MAXVAL(Lu_diag)
    !PAUSE

    !default diagonal terms of SGS BC, can be explicitely deifined below instead of calling default BCs
    IF(sgsmodel /=0 ) CALL SGS_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)

  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: i, ie, ie1, ii, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !PRINT *, 'bc_rhs', MINVAL(rhs), MAXVAL(rhs)
    !PAUSE

    !BC for both 2D and 3D cases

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


                !--- BCs for velocity
                IF(ie <= dim) THEN
                   IF( ABS(face(ie)) == 1 .AND. .NOT.(ie == dim .AND. face(dim) == 1 ) ) THEN ! ALL side faces, except W on top 
                      rhs(shift+iloc(1:nloc)) = 0.0  !no penetration: Vnormal = 0
                   ELSE IF( ie == dim .AND. face(dim) == 1 .AND. .NOT.ALL(face(1:dim-1) == 0) )THEN ! W on top
                      rhs(shift+iloc(1:nloc)) = 0.0_pr  !no penetration: Vnormal = 0
                      
                   ELSE IF( ABS(face(ie)) == 0 )THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   ELSE IF( ABS(face(1)) == 1  ) THEN                          ! E, W faces
                      IF(ie == 2) THEN !V                  ELSE 
                         rhs(shift+iloc(1:nloc)) = 0.0_pr
                      END IF
                   END IF
                END IF

!!$                IF(ie <= dim) THEN 
!!$                    IF( face(dim) == 1  ) THEN                      ! top face
!!$                       IF(ie == 1) THEN !U
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          !rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       END IF
!!$                    ELSE IF( face(dim) == -1  ) THEN                      ! bottom face
!!$                       IF(ie == 1) THEN !U
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       END IF
!!$                    ELSE IF( ABS(face(1)) == 1  ) THEN                          ! E, W faces
!!$                       IF(ie == 1) THEN !U
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF (ie == 3) THEN !W
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       END IF
!!$                    ELSE IF( ABS(face(dim-1)) == 1  ) THEN                          ! N, S faces
!!$                       IF(ie == 1) THEN !U
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF(ie == 2) THEN !V
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       ELSE IF(ie == 3) THEN !W
!!$                          rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
!!$                       END IF
!!$                    END IF
!!$                 END IF

                !--- BCs for eta
                IF(ie == dim +1) THEN
                   IF(face(dim) == -1 ) THEN ! Zmin face (face internal points) 
                      rhs(shift+iloc(1:nloc)) = 0.0_pr   !Neuman conditions
                   END IF
                END IF

             END IF
          END IF
       END DO
    END DO

    !default  SGS BC, can be explicitely deifined below instead of calling default BCs

    IF(sgsmodel /= 0) CALL SGS_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !PRINT *, 'bc_rhs end', MINVAL(rhs), MAXVAL(rhs)
    !PAUSE

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    USE penalization
    USE parallel
    !--Makes u divergence free
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: meth, nlocal
    INTEGER :: meth_central, meth_backward, meth_forward, i
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: dp
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    REAL (pr), DIMENSION(ne_local) :: scl_p
    INTEGER, DIMENSION(ne_local) :: clip 
    REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du, d2u
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: t_ex, t_stop, delta_t_ex, delta_z, LHSerr

    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    IF(pressure_BC_implicit) THEN ! Correct for the vertically non-uniform eta
       u(:,1:dim) = u(:,1:dim) + 0.5_pr*(delta_i**2)/(Fr**2)*dt*grad(u(:, n_var_eta), nlocal, j_lev, meth_central) 
       CALL eta_vetical_correction
       u(:,1:dim) = u(:,1:dim) - 0.5_pr*(delta_i**2)/(Fr**2)*dt*grad(u(:, n_var_eta), nlocal, j_lev, meth_central) 
    END IF

    !--Make u  divergence free
    dp = 0.0_pr 
    f = Laplace_rhs (u(:,1:dim+1), p, dt, nlocal, dim+1, meth)
    !clip = MINVAL(prd(1:dim))
    clip=0

    scl_p = MAXVAL(scl_global(1:dim)) !scale of pressure increment based on dynamic pressure
    !PRINT *, 'scl_p=',scl_p
!    CALL WLinsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag, Laplace_Wdiag, SCL=scl_p) !new with scaling 
!PRINT *, 'before linsolve'
!PAUSE
    CALL Linsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag, SCL=scl_p) !new with scaling 
!    CALL Linsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag)  !old without scaling

    u(:,1:dim) = u(:,1:dim) - grad(dp, nlocal, j_lev, meth_forward)
    p = p + 2.0_pr*(Fr**2)/dt/(delta_i**2)*dp(:,1)
!PRINT *, 'after linsolve'
!PAUSE

  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, ie1, meth, idim, shift
    INTEGER :: meth_central, meth_backward, meth_forward, meth1, meth2
    REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du, d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (dim, nlocal, dim)      :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth_central  = meth_in + BIASING_NONE
    meth_backward = meth_in + BIASING_BACKWARD
    meth_forward  = meth_in + BIASING_FORWARD

    divgrad = .TRUE.
    meth1 = meth_in + 2
    meth2 = meth_in + 4

    IF(divgrad) THEN  !-------------- div(grad) option
       !
       ! Find 1st deriviative of u. 
       !
       CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
       !
       ! Find 2nd deriviative of u.  d( du ) 
       !
       IF ( TYPE_DB .NE. DB_TYPE_LINES ) THEN 
          d2u_divgrad = 0.0_pr
          CALL c_diff_fast(du, d2u_divgrad, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )
          
       ELSE !db_lines
          ! Load du  into db
          DO ie=1,ne_local		
             CALL update_db_from_u(  du(ie,1:nlocal,1:dim)  , nlocal ,dim  , 1, dim, 1+(ne_local-1)*dim  ) !Load du	    
          END DO
          ! find  2nd deriviative of u (so we first derivative of du/dx)
          CALL c_diff_fast_db(d2u_divgrad, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim,&
               1,         &  ! MIN(mn_varD,mn_varD2)
               ne_local*dim,    &  ! MAX(mx_varD,mx_varD2)
               1,         &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
               ne_local*dim,    &  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
               0 ,        &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
               0     )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.
       END IF
       ! Now:
       ! d2u_divgrad(1,:,1) = d^2 U/ d^2 x
       ! d2u_divgrad(1,:,2) = d^2 U/ d^2 y
       ! d2u_divgrad(1,:,3) = d^2 U/ d^2 z
       ! d2u_divgrad(2,:,1) = d^2 V/ d^2 x
       ! d2u_divgrad(2,:,2) = d^2 V/ d^2 y
       ! d2u_divgrad(2,:,3) = d^2 V/ d^2 z
       ! d2u_divgrad(3,:,1) = d^2 W/ d^2 x
       ! d2u_divgrad(3,:,2) = d^2 W/ d^2 y
       ! d2u_divgrad(3,:,3) = d^2 W/ d^2 z
    ELSE ! simple Laplacial option
       !
       ! Find 2nd deriviative of u. 
       !
!!$       CALL c_diff_fast (x(:,2)**2, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)
!!$       PRINT *,'Laplace ', MINVAL(ABS(d2u(1,:,2))), MAXVAL(ABS(d2u(1,:,2))), SQRT(SUM(ABS(d2u(1,:,2))*ABS(d2u(1,:,2))))!TESTDG
!!$       PAUSE
   
       CALL c_diff_fast (u, du, d2u(1:ne_local, 1:nlocal, 1:dim), jlev, nlocal, meth_in, 11, ne_local, 1, ne_local)
    END IF

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       !--- Internal points
       !CALL c_diff_fast(du(ie,1:nlocal,1:dim), d2u(1:dim, 1:nlocal, 1:dim), du_dummy(1:dim, 1:nlocal, 1:dim), &
       !     jlev, nlocal, meth_backward, 10, dim, 1, dim )
       !--- div(grad)
       IF(divgrad) THEN  !-------------- div(grad) option
          !--- Internal points
          !--- div(grad)
          idim = 1
          Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u_divgrad( (ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),1)
          DO idim = 2,dim
             Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace(shift+1:shift+Nwlt_lev(jlev,0)) + &
                  d2u_divgrad((ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),idim)
          END DO
       ELSE
          idim = 1
          Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u( ie ,1:Nwlt_lev(jlev,0),idim)
          DO idim = 2,dim
             Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace(shift+1:shift+Nwlt_lev(jlev,0)) + &
                  d2u(ie ,1:Nwlt_lev(jlev,0),idim)
          END DO
       END IF
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN ! ANY dimension
                IF( face(dim) == 1 .AND. ALL(face(1:dim-1) == 0)  ) THEN ! Zmax face (inernal points only) 
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  ! P=...

!!$                   Laplace(shift+iloc(1:nloc)) = 0.0_pr
!!$                   DO ie1 = 1, dim !no stress: du/dn=0, n - normal (no derivative in z-direction)
!!$                      Laplace(shift+iloc(1:nloc)) =  Laplace(shift+iloc(1:nloc)) + face(ie1)*du(ie,iloc(1:nloc),ie1)
!!$                   END DO

                ELSE IF( face(dim) == 1 .AND. .NOT.ALL(face(1:dim-1) == 0)  ) THEN ! Zmax edges (corners) 
                   Laplace(shift+iloc(1:nloc)) = 0.0_pr
                   DO ie1 = 1, dim-1 !no stress: du/dn=0, n - normal (no derivative in z-direction)
                      Laplace(shift+iloc(1:nloc)) =  Laplace(shift+iloc(1:nloc)) + face(ie1)*du(ie,iloc(1:nloc),ie1)
                   END DO
                ELSE IF( face(dim) == -1 .AND. .NOT.ALL(face(1:dim-1) == 0)  ) THEN ! Zmin edges (corners) 
                   Laplace(shift+iloc(1:nloc)) = 0.0_pr   !!!(1:dim)-> dp/dx+dp/z, (1:dim-1)-> dp/dx, (dim-1:dim)->dp/dy
                   DO ie1 = 1, dim !no stress: du/dn=0, n - normal (no derivative in z-direction)
                      Laplace(shift+iloc(1:nloc)) =  Laplace(shift+iloc(1:nloc)) + face(ie1)*du(ie,iloc(1:nloc),ie1)
                   END DO
                ELSE 
                   Laplace(shift+iloc(1:nloc)) = 0.0_pr
                   DO ie1 = 1, dim !no stress: du/dn=0, n - normal
                      Laplace(shift+iloc(1:nloc)) =  Laplace(shift+iloc(1:nloc)) + face(ie1)*du(ie,iloc(1:nloc),ie1)  
                   END DO
                END IF
             END IF
          END IF
       END DO

!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
!!$             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
!!$                IF( face(1) == -1  ) THEN                                 ! Xmin face, entire face
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$                ELSE IF( face(1) == 1 ) THEN                              ! Xmax face, entire face
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!                   Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)    !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!                   Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!                   Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN  ! Zmin face, no edges no cornres
!!$!                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$                   Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN   ! Zmax face, no edges no cornres
!!$!                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$                   Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    !Neuman conditions
!!$                END IF
!!$             END IF
!!$          END IF
!!$       END DO

    END DO
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, ie1, idim, shift
    INTEGER :: meth_central, meth_backward, meth_forward, meth1, meth2 
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth_central  = meth_in + BIASING_NONE
    meth_backward = meth_in + BIASING_BACKWARD
    meth_forward  = meth_in + BIASING_FORWARD

    divgrad = .TRUE.
    meth1 = meth_in + 2
    meth2 = meth_in + 4

    !CALL c_diff_diag ( du, d2u, jlev, nlocal, meth_backward, meth_forward, -11)

    !PRINT *,'IN Laplace_diag, ne_local = ', ne_local

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal

       IF(divgrad) THEN  !-------------- div(grad) option
          CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -11)
       ELSE
          !ERROR while entering the subroutine'
          CALL c_diff_diag ( du, d2u, jlev, nlocal, meth_in, meth_in, 11)
       END IF
       !--- div(grad)
       !PRINT *,'CAlling c_diff_diag from Laplace_diag() '
       !PRINT *,'--- jlev, nlocal, meth1, meth2', jlev, nlocal, meth1, meth2

       idim = 1
       Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),idim)
       DO idim = 2,dim
          Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) + &
               d2u(1:Nwlt_lev(jlev,0),idim)
       END DO
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN ! ANY dimension
                IF( face(dim) == 1 .AND. ALL(face(1:dim-1) == 0)  ) THEN ! Zmax face (inernal points only) 
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr  !no penetration: Vnormal = 0
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 0.0_pr
!!$                   DO ie1 = 1, dim !no stress: du/dn=0, n - normal (no derivative in z-direction)
!!$                      Laplace_diag(shift+iloc(1:nloc)) =  Laplace_diag(shift+iloc(1:nloc)) + face(ie1)*du(iloc(1:nloc),ie1)  
!!$                   END DO
                ELSE IF( face(dim) == 1 .AND. .NOT.ALL(face(1:dim-1) == 0)  ) THEN ! Zmax edges (corners) 
                   Laplace_diag(shift+iloc(1:nloc)) = 0.0_pr
                   DO ie1 = 1, dim-1 !no stress: du/dn=0, n - normal (no derivative in z-direction)
                      Laplace_diag(shift+iloc(1:nloc)) =  Laplace_diag(shift+iloc(1:nloc)) + face(ie1)*du(iloc(1:nloc),ie1)  
                   END DO
                ELSE IF( face(dim) == -1 .AND. .NOT.ALL(face(1:dim-1) == 0)  ) THEN ! Zmin edges (corners) 
                   Laplace_diag(shift+iloc(1:nloc)) = 0.0_pr !!!(1:dim)-> dp/dx+dp/z, (1:dim-1)-> dp/dx, (dim-1:dim)->dp/dy
                   DO ie1 = 1, dim !no stress: du/dn=0, n - normal (no derivative in z-direction)
                      Laplace_diag(shift+iloc(1:nloc)) =  Laplace_diag(shift+iloc(1:nloc)) + face(ie1)*du(iloc(1:nloc),ie1)  
                   END DO
                ELSE 
                   Laplace_diag(shift+iloc(1:nloc)) = 0.0_pr
                   DO ie1 = 1, dim !no stress: du/dn=0, n - normal
                      Laplace_diag(shift+iloc(1:nloc)) =  Laplace_diag(shift+iloc(1:nloc)) + face(ie1)*du(iloc(1:nloc),ie1)  
                   END DO
                END IF
             END IF
          END IF
       END DO

!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$
!!$             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
!!$
!!$             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
!!$                IF( face(1) == -1  ) THEN                                    ! Xmin face, entire face
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                ELSE IF( face(1) == 1 ) THEN                                 ! Xmax face, entire face
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!                   Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN                 ! Ymin face, edges || to X only, no corners
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!                   Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN                  ! Ymax face, edges || to X only, no corners
!!$                  Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!                  Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN     ! Zmin face, no edges no cornres
!!$!                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                   Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)  !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN      ! Zmax face, no edges no cornres
!!$!                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                   Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)  !Neuman conditions
!!$                END IF
!!$             END IF
!!$          END IF
!!$       END DO


    END DO

   END FUNCTION Laplace_diag

!!$  FUNCTION Laplace_Wdiag (jlev,  nlocal, ne_local, meth_in)
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
!!$    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_Wdiag
!!$
!!$    INTEGER :: i, ii, ie, ie1, idim, nch
!!$    INTEGER :: meth_central, meth_backward, meth_forward 
!!$    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
!!$    INTEGER, DIMENSION(0:dim) :: i_p_face
!!$    INTEGER, DIMENSION(dim) :: face
!!$    INTEGER, DIMENSION (ne_local) :: shift
!!$    INTEGER, DIMENSION (dim)   :: ixyz
!!$    INTEGER :: k, j, j_df, wlt_type, face_type
!!$    INTEGER, DIMENSION(0:dim) :: i_p
!!$    
!!$    meth_central  = meth_in + BIASING_NONE
!!$    meth_backward = meth_in + BIASING_BACKWARD
!!$    meth_forward  = meth_in + BIASING_FORWARD
!!$
!!$    DO ie = 1, ne_local
!!$       shift(ie)=(ie-1)*nlocal
!!$    END DO
!!$
!!$    i_p(0) = 1
!!$    DO i=1,dim
!!$       i_p(i) = i_p(i-1)*(1+nxyz(i))
!!$    END DO
!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$
!!$    nch = 0
!!$    DO j = 1, jlev
!!$       DO wlt_type = MIN(j-1,1),2**dim-1
!!$          DO face_type = 0, 3**dim - 1
!!$             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$             DO j_df = j, j_lev
!!$                nch = nch + indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
!!$                   i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i + indx_DB(jlev,wlt_type,face_type,j)%shift
!!$                   IF( ALL( face(1:dim) == 0) ) THEN ! goes only through internal points
!!$                      Laplace_Wdiag(shift(:)+i) = 2.0_pr**(2.5_pr*j) 
!!$                   ELSE ! goes only through boundary points
!!$                      IF( face(dim) == 1 ) THEN ! Zmax face (entire face) 
!!$                         Laplace_Wdiag(shift(:)+i) = 1.0_pr          !Dirichlet conditions
!!$                      ELSE IF( face(1) == -1  ) THEN                          ! Xmin face (entire face) 
!!$                         Laplace_Wdiag(shift(:)+i) = 2.0_pr**(j) 
!!$                      ELSE IF( face(1) == 1  ) THEN                      ! Xmax face (entire face) !
!!$                         Laplace_Wdiag(shift(:)+i) = 2.0_pr**(j) 
!!$                      ELSE IF(  ALL(face(1:dim-1) == 0).AND. face(dim) == -1 ) THEN ! Zmin face (face internal points)  
!!$                         Laplace_Wdiag(shift(:)+i) = 2.0_pr**(j) 
!!$                      END IF
!!$                   END IF
!!$                END DO
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
!!$    
!!$   END FUNCTION Laplace_Wdiag

  FUNCTION Laplace_rhs(u, p, dt, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: p
    REAL (pr), INTENT (IN) :: dt
    REAL (pr), DIMENSION (nlocal,1) :: Laplace_rhs

    INTEGER :: i, ii, ie, ie1, meth, idim
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth_central  = meth_in + BIASING_NONE
    meth_backward = meth_in + BIASING_BACKWARD
    meth_forward  = meth_in + BIASING_FORWARD

    CALL c_diff_fast(u(:,1:dim), du(1:dim,:,:), d2u(1:dim,:,:), j_lev, nlocal, 1, 10, dim, 1, dim) !derivatives are calculated even for SGS terms

    Laplace_rhs(:,1) = du(1,:,1) ! div(u)
    DO i=2,dim
       Laplace_rhs(:,1) = Laplace_rhs(:,1) + du(i,:,i)
    END DO

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF( face(dim) == 1 .AND. ALL(face(1:dim-1) == 0)  ) THEN ! Zmax face (inernal points only) 
                IF(pressure_BC_implicit) THEN
                   !use partial pressure p, P=p+eta
                   Laplace_rhs(iloc(1:nloc),1) = 0.0_pr   !(nu*du(dim,iloc(1:nloc),dim)- p(iloc(1:nloc)))*dt 
                ELSE 
                   !use full pressure P, P=p+eta !Oleg using the way you normalized the equations, since you put delta_i^2/Fr^2 in front of P, which is by itself is strange.
                   Laplace_rhs(iloc(1:nloc),1) = u(iloc(1:nloc),dim+1) !+nu*du(dim,iloc(1:nloc),dim)- p(iloc(1:nloc))*dt
                END IF
             ELSE IF( face(dim) == 1 .AND. .NOT.ALL(face(1:dim-1) == 0)  ) THEN ! Zmax edges (corners) 
                Laplace_rhs(iloc(1:nloc),1) = 0.0_pr
             ELSE IF( face(dim) == -1 .AND. .NOT.ALL(face(1:dim-1) == 0)  ) THEN ! Zmin edges (corners) 
                Laplace_rhs(iloc(1:nloc),1) = 0.0_pr
             ELSE 
                Laplace_rhs(iloc(1:nloc),1) = 0.0_pr
             END IF
          END IF
       END IF
    END DO

!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
!!$                IF( face(1) == -1  ) THEN                                 ! Xmin face, entire face
!!$                   Laplace_rhs(iloc(1:nloc),1) = 1.0_pr    !Dirichlet conditions
!!$                ELSE IF( face(1) == 1 ) THEN                              ! Xmax face, entire face
!!$                   Laplace_rhs(iloc(1:nloc),1) = 1.0_pr    !Dirichlet conditions
!!$!                   Laplace_rhs(iloc(1:nloc),1) = 0.0_pr    !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
!!$                   Laplace_rhs(iloc(1:nloc),1) = 1.0_pr    !Dirichlet conditions
!!$!                   Laplace_rhs(iloc(1:nloc),1) = 0.0_pr    !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
!!$                   Laplace_rhs(iloc(1:nloc),1) = 1.0_pr    !Dirichlet conditions
!!$!                   Laplace_rhs(iloc(1:nloc),1) = 0.0_pr    !Neuman conditions
!!$                END IF
!!$             END IF
!!$          END IF!!$       END DO
!!$    
  END FUNCTION Laplace_rhs


  FUNCTION user_rhs (u_integrated,p)
    USE penalization
    USE parallel
    USE elliptic_vars
    USE wlt_vars
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie, ie1, shift, i
    INTEGER :: meth_central, meth_backward, meth_forward 
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u, duf
    REAL (pr), DIMENSION (ng,dim)     :: dp
    REAL (pr), DIMENSION (ng)     :: w_av, mask_wav
    REAL (pr) :: tmp1
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !PRINT *, 'user_rhs beg', MINVAL(user_rhs), MAXVAL(user_rhs)
    !PAUSE

    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    !PRINT *,'user_rhs MINMAX(p) ', MINVAL( p), MAXVAL(dp)
     dp(1:ng,1:dim) = grad(p, ng, j_lev, meth_forward)

     dp(1:ng,1:dim-1) = (delta_i**2/(Fr**2))*dp(1:ng,1:dim-1)
     dp(1:ng,dim) = (delta_i**2/(Fr**2))*dp(1:ng,dim)
     grad_P(1:dim-1) = (delta_i**2/(Fr**2))*grad_P(1:dim-1)
     grad_P(dim) = (delta_i**2/(Fr**2))*grad_P(dim)

    !PRINT *,'user_rhs MINMAX(dp) ', MINVAL( dp), MAXVAL(dp)
    !PRINT *,'user_rhs MINMAX(u_integrated) ', MINVAL( u_integrated), MAXVAL(u_integrated)

    CALL c_diff_fast(u_integrated, duf, d2u, j_lev, ng, meth_forward, 10, ne, 1, ne) !forward biased derivative

    CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, meth_central, 11, ne, 1, ne) !derivatives are calculated 

    !PRINT *,'user_rhs MINMAX(du) ', MINVAL(grav), MAXVAL(grav)

    !--Form right hand side of Navier-Stokes equations
    DO ie = 1, dim
       shift=(ie-1)*ng
       user_rhs(shift+1:shift+ng) = (delta_m**3)*(SUM(d2u(ie,:,1:(dim-1)),2) + d2u(ie,:,dim)) - dp(:,ie) - grad_P(ie) + grav(ie)
       !PRINT *, 'user_rhs here1', MINVAL(user_rhs), MAXVAL(user_rhs)
       !PAUSE 
       DO ie1 = 1,dim
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - (delta_i**2)*(u_integrated(:,ie1))*du(ie,:,ie1) 
       END DO
       !PRINT *, 'user_rhs here2', MINVAL(user_rhs), MAXVAL(user_rhs)
       !PAUSE
       IF(pressure_BC_implicit) THEN
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - (delta_i**2)/(Fr**2)*du(dim+1,:,ie)
       END IF
       !PRINT *, 'user_rhs here3', MINVAL(user_rhs), MAXVAL(user_rhs)
       !PAUSE
       !Coriolis
       IF (dim==3) THEN
          IF (ie==1) THEN
             user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + ((1.0_pr/Pl)+x(:, 2))*u_integrated(:, 2)     !  +fv
          ELSEIF (ie==2) THEN
             user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - ((1.0_pr/Pl)+x(:, 2))*u_integrated(:, 1)     !  -fu
          ENDIF
       ENDIF
    END DO
    !PRINT *, 'user_rhs here4', MINVAL(user_rhs), MAXVAL(user_rhs)
    !PAUSE
!!!Calculate w_av

    !mask that picks out top surface points
    WHERE (x(:,dim) .EQ. xyzlimits(2,dim))
	mask_wav = 1.0_pr
    ELSEWHERE
	mask_wav = 0.0_pr
    END WHERE

    !w_av=SUM(mask_wav*u_integrated(:,dim)*dA)/SUM(mask_wav*dA)
    !w_av=0.0_pr
    
!!!!!For open/free surface

    !--Horizontal convection of eta
    ie = dim + 1
    shift=(ie-1)*ng
    user_rhs(shift+1:shift+ng) = (delta_i**2)*u_integrated(:,dim) !- w_av
    DO ie1 = 1,dim-1
       user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - (delta_i**2)*u_integrated(:,ie1)*du(ie,:,ie1) 
    END DO
!!$    PRINT *, 'user_rhs here5', MINVAL(user_rhs), MAXVAL(user_rhs)
    !PAUSE
    !--Vertical diffusion of eta
    !ie = dim + 1
    !shift=(ie-1)*ng
    !OLEG: the line overwrites equation for evolutin of eta on the surface, thus makes it wrong.  For that reason the evolution equation for eta on the surface should be overwritten below
    !Vertical convection of eta and diffusion
    !user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + (-W_eta*duf(ie,:,dim) + SUM(d2u(ie,:,:),2))/eta_eta 
    !--Go through all Boundary points that are specified
!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$    DO face_type = 0, 3**dim - 1
!!$       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$          IF(nloc > 0 ) THEN 
!!$             IF( face(dim) == 1 ) THEN  ! Zmax face (entire face) 
!!$                !--Horizontal convection of eta at the top layer 
!!$                !OLEG: we need this to ensure the right evolution equation of eta, because it was overwritten above
!!$                ie = dim + 1
!!$                shift=(ie-1)*ng
!!$                user_rhs(shift+iloc(1:nloc)) = (delta_i**2)*u_integrated(iloc(1:nloc),dim) !- w_av
!!$                DO ie1 = 1,dim-1
!!$                   user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) &
!!$                                                -(delta_i**2)*u_integrated(iloc(1:nloc),ie1)*du(ie,iloc(1:nloc),ie1) 
!!$                END DO
!!$             ELSE IF( face(dim) == 0 ) THEN  ! Sides
!!$                !--Vertical diffusion of eta on the side surface or edge (no vertical diffusion)
!!$                ie = dim + 1
!!$                shift=(ie-1)*ng
!!$                user_rhs(shift+iloc(1:nloc)) = -W_eta*duf(ie,iloc(1:nloc),dim)/eta_eta 
!!$                DO ie1 = 1,dim
!!$                   user_rhs(shift+iloc(1:nloc)) = user_rhs(shift+iloc(1:nloc)) &
!!$                                                + (1.0_pr- ABS(face(ie1)))*d2u(ie,iloc(1:nloc),dim)/eta_eta 
!!$                END DO
!!$             END IF
!!$          END IF
!!$       END IF
!!$    END DO
!!$    PRINT *, 'user_rhs here6', MINVAL(user_rhs), MAXVAL(user_rhs)
!!$    !PAUSE
!!$!eta=0  for closed lid
!!$    ie = dim + 1
!!$    shift=(ie-1)*ng
!!$    user_rhs(shift+1:shift+ng) = 0.0_pr    
!!$    

    IF(imask_obstacle) THEN
       DO ie = 1, dim
          shift=(ie-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - penal/eta_chi*(u_integrated(:,ie))
       END DO
    END IF
    !PRINT *, 'user_rhs here7', MINVAL(user_rhs), MAXVAL(user_rhs)
    !PAUSE
    IF(sponge_active) THEN
       DO ie = 2, MIN(2,dim) !dump only vertical velocity
          shift=(ie-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - chi_sponge/eta_sponge*(u_integrated(:,ie))
       END DO
    END IF
    !PRINT *, 'wind', par_rank, MINVAL(Ftop*exp(-((x(1:ng,dim)-xyzlimits(2,dim))/Htop)**2)*SIN(2.0_pr*pi*(x(1:ng,1)-0.5_pr*(xyzlimits(2,1)+xyzlimits(1,1)))/(xyzlimits(2,1)-xyzlimits(1,1)))), MAXVAL(Ftop*exp(-((x(1:ng,dim)-xyzlimits(2,dim))/Htop)**2)*SIN(2.0_pr*pi*(x(1:ng,1)-0.5_pr*(xyzlimits(2,1)+xyzlimits(1,1)))/(xyzlimits(2,1)-xyzlimits(1,1))))
    !PAUSE

    !-- Wind Forcing
    DO ie = 1, 1 ! x-direction only
       shift=(ie-1)*ng
       IF (dim==2) THEN
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) + Ftop*exp(-((x(1:ng,dim)-xyzlimits(2,dim))/Htop)**2)  !&
       ELSEIF (dim==3) THEN
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - exp(-((x(1:ng,dim)-xyzlimits(2,dim))/Htop)**2)  &
                                      *(1.0_pr/pi)*COS(pi*(x(:,2)))
       ENDIF
    !PRINT *, 'user_rhs here8', MINVAL(user_rhs), MAXVAL(user_rhs)
    !PAUSE
            
       !user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - Ftop*((x(1:ng,dim)-xyzlimits(2,dim))/Htop)*exp(-((x(1:ng,dim)-xyzlimits(2,dim))/Htop)**2)&
       !                            *SIN(2.0_pr*pi*(x(1:ng,1)-0.5_pr*(xyzlimits(2,1)+xyzlimits(1,1)))/(xyzlimits(2,1)-xyzlimits(1,1))
    END DO

    !PRINT *, 'user_rhs end', MINVAL(user_rhs), MAXVAL(user_rhs)
    !PAUSE


  END FUNCTION user_rhs


  ! find Jacobian of Right Hand Side of the problem
  ! u_prev == u_prev_timestep_loc

  FUNCTION user_Drhs (u, u_prev, meth)
    USE penalization
    USE elliptic_vars
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: i, ie, ie1, shift
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du, duf  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !REAL (pr), DIMENSION(dim) :: Uav_prev, Uav
    REAL (pr) :: tmp1, tmp2
    !Find batter way to do this!! du_dummy with no storage..

    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !PRINT *, 'user_Drhs beg',  MINVAL(user_Drhs), MAXVAL(user_Drhs)
    !PAUSE

    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD
    !PRINT *, 'here0', MINVAL(u), MAXVAL(u)
    !PAUSE
    ! find 1st and 2nd deriviative of u and
    CALL c_diff_fast(u, duf(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth_forward, 10, ne, 1, ne )
    !PRINT *, 'here1', MINVAL(duf(1:ne,:,:)), MAXVAL(duf(1:ne,:,:))
    !PAUSE

    CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth_central, 11, ne , 1, ne )
    !PRINT *, 'here2', MINVAL(du(1:ne,:,:)), MAXVAL(du(1:ne,:,:)), MINVAL(d2u(1:ne,:,:)), MAXVAL(d2u(1:ne,:,:))
    !PAUSE
    
    ! find only first deriviativ e  u_prev_timestep
    CALL c_diff_fast(u_prev, du(ne+1:2*ne,:,:), du_dummy(1:ne,:,:), j_lev, ng, meth_central, 10, ne , 1, ne )
    !PRINT *, 'here3', MINVAL(du(ne+1:2*ne,:,:)), MAXVAL(du(ne+1:2*ne,:,:))
    !PAUSE

    !--Form right hand side of Navier--Stokes equations
    DO ie = 1, dim
       shift=(ie-1)*ng
       user_Drhs(shift+1:shift+ng) =  (delta_m**3)*(SUM(d2u(ie,:,1:(dim-1)),2)+d2u(ie, :, dim))
       DO ie1 = 1, dim
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - (delta_i**2)*(u_prev(:,ie1))*du(ie,:,ie1) & 
                                      - (delta_i**2)*(u(:,ie1))*du(ne+ie,:,ie1) 
       END DO
       IF(pressure_BC_implicit) THEN
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - (delta_i**2)/(Fr**2)*du(dim+1,:,ie)
       END IF
      !Coriolis
      IF (dim==3) THEN
         IF (ie==1) THEN
            user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + ((1.0_pr/Pl)+x(:, 2))*u(:, 2)     !  +fv
         ELSEIF (ie==2) THEN
            user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - ((1.0_pr/Pl)+x(:, 2))*u(:, 1)     !  -fu
         ENDIF
      ENDIF

    END DO
    !PRINT *, 'here4',  MINVAL(user_Drhs), MAXVAL(user_Drhs)
    !PAUSE

!!For open/free surface

    !--Horizontal convection of eta
    ie = dim + 1
    shift=(ie-1)*ng
    user_Drhs(shift+1:shift+ng) = u(:,dim)
    DO ie1 = 1,dim-1
       user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - (delta_i**2)*u_prev(:,ie1)*du(ie,:,ie1) & 
                                                                 - (delta_i**2)*u(:,ie1)*du(ne+ie,:,ie1) 
    END DO

!!$    !PRINT *, 'here5',  MINVAL(user_Drhs), MAXVAL(user_Drhs)
!!$    !PAUSE
    !--Vertical diffusion of eta
!!$    ie = dim + 1
!!$    shift=(ie-1)*ng
!!$    user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) + (-W_eta*duf(ie,:,dim)+SUM(d2u(ie,:,:),2))/eta_eta 
!!$    !--Go through all Boundary points that are specified
!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$    DO face_type = 0, 3**dim - 1
!!$       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$          IF(nloc > 0 ) THEN 
!!$             IF( face(dim) == 1 ) THEN  ! Zmax face (entire face) 
!!$                !--Horizontal convection of eta at the top layer
!!$                ie = dim + 1
!!$                shift=(ie-1)*ng
!!$                user_Drhs(shift+iloc(1:nloc)) = (delta_i**2)*u(iloc(1:nloc),dim)
!!$                DO ie1 = 1,dim-1
!!$                      user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) &
!!$                                                    - (delta_i**2)*u_prev(iloc(1:nloc),ie1)*du(ie,iloc(1:nloc),ie1) & 
!!$                                                    - (delta_i**2)*u(iloc(1:nloc),ie1)*du(ne+ie,iloc(1:nloc),ie1) 
!!$                END DO
!!$             ELSE IF( face(dim) == 0 ) THEN  ! Zmax face (entire face) 
!!$                !--Vertical diffusion of eta on the side surface or edge (no vertical diffusion)
!!$                ie = dim + 1
!!$                shift=(ie-1)*ng
!!$                user_Drhs(shift+iloc(1:nloc)) = -W_eta*duf(ie,iloc(1:nloc),dim)/eta_eta 
!!$                DO ie1 = 1,dim
!!$                   user_Drhs(shift+iloc(1:nloc)) = user_Drhs(shift+iloc(1:nloc)) &
!!$                                                + (1.0_pr- ABS(face(ie1)))*d2u(ie,iloc(1:nloc),dim)/eta_eta 
!!$                END DO
!!$             END IF
!!$          END IF
!!$       END IF
!!$    END DO
    !PRINT *, 'here6',  MINVAL(user_Drhs), MAXVAL(user_Drhs)
    !PAUSE
!!$!For closed lid
!!$    ie = dim + 1
!!$    shift=(ie-1)*ng
!!$    user_Drhs(shift+1:shift+ng) = 0.0_pr
    
    IF(imask_obstacle) THEN
       DO ie = 1, dim
          shift=(ie-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - penal/eta_chi*(u(:,ie))
       END DO
    END IF

    IF(sponge_active) THEN
       DO ie = 2, MIN(2,dim) !dump only vertical velocity
          shift=(ie-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - chi_sponge/eta_sponge*(u(:,ie))
       END DO
    END IF

    !PRINT *, 'user_Drhs end',  MINVAL(user_Drhs), MAXVAL(user_Drhs)
    !PAUSE
    
  END FUNCTION user_Drhs


  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    USE penalization
    USE parallel
	USE elliptic_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: i, ie, ie1, shift, shift1, shiftIlm,shiftImm
    INTEGER :: meth_central, meth_backward, meth_forward 
    REAL (pr), DIMENSION (ng,dim) :: du, d2u, duf
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !REAL (pr), DIMENSION(dim) :: Uav_prev
    REAL (pr) :: tmp1
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !PRINT *, 'user_Drhs_diag beg',  MINVAL(user_Drhs_diag), MAXVAL(user_Drhs_diag)
    !PAUSE

    meth_central  = meth + BIASING_NONE
    meth_backward = meth + BIASING_BACKWARD
    meth_forward  = meth + BIASING_FORWARD

    CALL c_diff_fast(u_prev_timestep, du_prev_timestep, du_dummy, j_lev, ng, meth_central, 10, ne, 1, ne)

    !
    ! does not rely on u so we can call it once here
    !
    shift = 0 !tmp
    CALL c_diff_diag(duf, d2u, j_lev, ng, meth_central, meth_central, 10)
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth_central, 11)

    !--Form right hand side of Navier--Stokes equations
    DO ie = 1, dim
       shift=(ie-1)*ng
       user_Drhs_diag(shift+1:shift+ng) = (delta_m**3)*(SUM(d2u(:, 1:(dim-1)),2)+d2u(:, dim) ) - (delta_i**2)*du_prev_timestep(ie,:,ie)
       DO ie1 = 1, dim
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - (delta_i**2)*(u_prev_timestep((ie1-1)*ng+1:ie1*ng))*du(:,ie1)
       END DO
    END DO

!For open/free surface

    !--Horizontal convection of eta
    ie = dim + 1
    shift=(ie-1)*ng
    user_Drhs_diag(shift+1:shift+ng) = 0.0_pr
    DO ie1 = 1,dim-1
       user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) -(delta_i**2)*u_prev_timestep((ie1-1)*ng+1:ie1*ng)*du(:,ie1)
    END DO
!!$    !--Vertical diffusion of eta
!!$    ie = dim + 1
!!$    shift=(ie-1)*ng
!!$    user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng)+ (-W_eta*du(:,dim)+SUM(d2u(:,:),2))/eta_eta 
!!$    !--Go through all Boundary points that are specified
!!$    i_p_face(0) = 1
!!$    DO i=1,dim
!!$       i_p_face(i) = i_p_face(i-1)*3
!!$    END DO
!!$    DO face_type = 0, 3**dim - 1
!!$       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
!!$          IF(nloc > 0 ) THEN 
!!$             IF( face(dim) == 1 ) THEN  ! Zmax face (entire face) 
!!$                !--Horizontal convection of eta at the top layer
!!$                ie = dim + 1
!!$                shift=(ie-1)*ng
!!$                user_Drhs_diag(shift+iloc(1:nloc)) = 0.0_pr
!!$                DO ie1 = 1,dim-1
!!$                   user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) &
!!$                                                    - (delta_i**2)*u_prev_timestep((ie1-1)*ng+iloc(1:nloc))*du(iloc(1:nloc),ie1)
!!$                END DO
!!$            ELSE IF( face(dim) == 0 ) THEN  ! Zmax face (entire face) 
!!$                !--Vertical diffusion of eta on the side surface or edge (no vertical diffusion)
!!$                ie = dim + 1
!!$                shift=(ie-1)*ng
!!$                user_Drhs_diag(shift+iloc(1:nloc)) = -W_eta*du(iloc(1:nloc),dim)/eta_eta 
!!$                DO ie1 = 1,dim
!!$                   user_Drhs_diag(shift+iloc(1:nloc)) = user_Drhs_diag(shift+iloc(1:nloc)) &
!!$                                                + (1.0_pr- ABS(face(ie1)))*d2u(iloc(1:nloc),dim)/eta_eta 
!!$                END DO
!!$             END IF
!!$          END IF
!!$       END IF
!!$    END DO

!!$!For closed lid
!!$    ie = dim + 1
!!$    shift=(ie-1)*ng
!!$    user_Drhs_diag(shift+1:shift+ng) = 0.0_pr
    
    IF(sgsmodel /= 0) CALL SGS_Drhs_diag (user_Drhs_diag, du_prev_timestep, du, d2u, meth)

    IF(imask_obstacle) THEN
       DO ie = 1, dim
          shift=(ie-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - penal/eta_chi
       END DO
    END IF

    IF(sponge_active) THEN
       DO ie = 2, MIN(2,dim) !dump only vertical velocity
          shift=(ie-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - chi_sponge/eta_sponge
       END DO
    END IF

    !PRINT *, 'user_Drhs_diag end',  MINVAL(user_Drhs_diag), MAXVAL(user_Drhs_diag)
    !PAUSE

  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local)
    IMPLICIT NONE
    INTEGER,          INTENT (IN) :: nlocal
    REAL (pr),        INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
    INTEGER :: i
    !--Defines mask for sphere (3d) or cylinder (2d)

!   cylinder
!    user_chi = 0.5_pr*(1.0_pr+SIGN(1.0_pr, R_obst**2-SUM(x**2,DIM=2)))

!    user_chi  = 0.5_pr*(1.0_pr+SIGN(1.0_pr, (x(:,1)-xyz_floor(1))**2+(x(:,2)-xyz_floor(2))**2-Rfloor**2))

    WHERE ((x(:,dim).LE. -1.0))
	user_chi = 1.0
    ELSEWHERE
	user_chi = 0.0
    END WHERE

  END FUNCTION user_chi

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  !
  SUBROUTINE user_stats (u , j_mn, startup_flag)
!    USE fft_module
!    USE spectra_module
    USE wlt_vars
    USE vector_util_mod
    !USE CMA_input
    USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag
    CHARACTER (LEN=256)  :: filename

    !================= OBSTACLE ====================
    REAL (pr), SAVE             :: drag, drag_av, drag_exp_av
    REAL (pr), SAVE             :: lift, lift_av, lift_exp_av, q_av
    REAL (pr), DIMENSION (dim)  :: force
    INTEGER, SAVE               :: N_av
    !==============================================
    
    !USER may define additional statistics ouutput here.

!!$    IF(startup_flag /= -1) THEN !statistics accumulation
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'(" ")')
!!$          WRITE(*,'("****************** Statistics on the Fly *******************")')
!!$       END IF
!!$       
!!$       IF (imask_obstacle) THEN !--Calculate force
!!$          CALL user_cal_force (u(:,1:dim), nwlt, t, force, drag, lift)
!!$          !--- calculating time averaged quantities ---------
!!$          IF(t <= t_av) THEN
!!$             N_av = 1
!!$             lift_av = lift
!!$             lift_exp_av = lift
!!$             drag_av = drag
!!$             drag_exp_av = drag
!!$          ELSE
!!$             lift_av = (lift_av*REAL(N_av,pr)+lift)/REAL(N_av+1,pr)
!!$             drag_av = (drag_av*REAL(N_av,pr)+drag)/REAL(N_av+1,pr)
!!$             N_av = N_av+1
!!$             q_av = dt/tau_av
!!$             lift_exp_av = (1.0_pr - q_av)*lift_exp_av + q_av*lift
!!$             drag_exp_av = (1.0_pr - q_av)*drag_exp_av + q_av*drag
!!$          END IF
!!$          IF (par_rank.EQ.0) THEN
!!$             WRITE (6,'(" Drag = ", es9.2, 1x, "Drag_av = ", es9.2, 1x, "Drag_exp_av = ", es9.2)') drag, drag_av, drag_exp_av
!!$             WRITE (6,'(" Lift = ", es9.2, 1x, "Lift_av = ", es9.2, 1x, "Lift_exp_av = ", es9.2)') lift, lift_av, lift_exp_av
!!$             OPEN  (UNIT=UNIT_USER_STATS, FILE = file_name_user_stats, FORM='formatted', STATUS='old', POSITION='append')
!!$             IF( startup_flag == 0 ) THEN
!!$                WRITE(UNIT=UNIT_USER_STATS,ADVANCE='YES', FMT='( a )' ) &
!!$                     '%Time            Drag            Drag_av         Drag_exp_av     Lift            Lift_av         Lift_exp_av'
!!$             END IF
!!$             WRITE (UNIT_USER_STATS,'(7(es15.8,1x))') t, drag, drag_av, drag_exp_av, lift, lift_av, lift_exp_av
!!$             CLOSE (UNIT=UNIT_USER_STATS)
!!$          END IF
!!$       END IF
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'("***********************************************************************")')
!!$          WRITE(*,'(" ")')
!!$       END IF
!!$    ELSE !output for very last line in the code: used in CMA optimization procedure
!!$       WRITE(*,'("AVERAGED DRAG")')
!!$       IF(drag_av < 0.0_pr) THEN
!!$          WRITE(*,'(E12.5)') drag_max
!!$       ELSE
!!$          WRITE(*,'(E12.5)') drag_av
!!$       END IF
!!$    END IF
!!$    IF(t > t_decision .AND. ( drag_av > drag_max .OR. drag_av < 0.0_pr) ) THEN
!!$       IF (par_rank.EQ.0) THEN
!!$          WRITE(*,'("The drag is too large and t_decision is reached.")')
!!$          WRITE(*,'("MAX DRAG")')
!!$          WRITE(*,'(E12.5)') MAX(drag_av,drag_max)
!!$       END IF
!!$       CALL parallel_finalize; STOP 'in user_stats'
!!$    END IF

  END SUBROUTINE user_stats

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    !--Calculates drag and lift on obstacle using penalization formula
    USE penalization
    USE parallel
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    INTEGER :: ie
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim), INTENT(IN) :: u
    REAL (pr) :: A
    REAL (pr) :: tmp1, tmp2, tmp3
    REAL (pr), DIMENSION(dim) :: U_av

!!$    IF(dim == 3) THEN
!!$       A = pi*(R_obst*0.5_pr*MINVAL(xyzlimits(2,1:dim)-xyzlimits(1,1:dim)))**2
!!$    ELSE IF(dim == 2) THEN
!!$       A = R_obst*MINVAL(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))
!!$    ELSE
!!$       A = 1.0_pr
!!$    END IF
!!$   
!!$    DO ie = 1, dim
!!$       tmp1 = SUM(penal/eta_chi*(u(:,ie)+Umn(ie))*dA) 
!!$       tmp2 = SUM(u(:,ie)*dA) 
!!$       CALL parallel_global_sum( REAL=tmp1 )
!!$       CALL parallel_global_sum( REAL=tmp2 )
!!$       force(ie) = tmp1
!!$       U_av(ie) = tmp2/sumdA
!!$    END DO
!!$
    drag = 0.0_pr
    lift = 0.0_pr
    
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
    REAL(pr) tmp(nwlt,2*dim) !tmp for vorticity
    INTEGER :: i

    IF(t_local < t_force_adapt) THEN
       scaleCoeff(n_var_force) = 1.0_pr
    ELSE
       scaleCoeff(n_var_force) = 1.0_pr
    END IF

    u(:,n_var_force) = 0.0_pr! Ftop*exp(-((x(1:ng,dim)-xyzlimits(2,dim))/Htop)**2)&  ! defines wind force
                           !*SIN(2.0_pr*pi*(x(1:ng,1)-0.5_pr*(xyzlimits(2,1)+xyzlimits(1,1)))/(xyzlimits(2,1)-xyzlimits(1,1)))
    IF( n_var_mask /= 0 ) u(:,n_var_mask) = user_chi (nwlt, t_local) !--Defines mask for sphere (3d) or cylinder (2d)
    
!!$    IF( flag == 1 .OR. adaptMagVort .OR. saveMagVort .OR. adaptNormS .OR. saveNormS) THEN ! only in main time int loop, not initial adaptation
!!$       ! Calculate the magnitude vorticity
!!$       IF( adaptMagVort .OR. saveMagVort ) THEN 
!!$          CALL cal_vort (u(:,n0:n0+dim-1), tmp(:,1:3-MOD(dim,3)), nwlt)
!!$          IF (dim==2) THEN
!!$             u(:,n_var_modvort) = tmp(:,1)
!!$          ELSE
!!$             u(:,n_var_modvort) = SQRT(SUM(tmp(:,1:3-MOD(dim,3))**2, 2))
!!$          END IF
!!$       END IF

       ! Calculate the magnitude of Sij (sqrt(SijSij) )
       ! s(:,1) = s_11
       ! s(:,2) = s_22
       ! s(:,3) = s_33
       ! s(:,4) = s_12
       ! s(:,5) = s_13
       ! s(:,6) = s_23

!!$       IF( adaptNormS .OR. saveNormS) THEN
!!$          CALL Sij( u(:,1:dim) ,nwlt, tmp(:,1:2*dim), u(:,n_var_modSij), .TRUE. )
!!$       END IF
!!$
!!$       ! Calculate the magnitude of velocity
!!$       IF( adaptMagVel ) THEN 
!!$          u(:,n_var_modvel) = 0.5_pr*SUM(u(:,1:dim)**2.0_pr,DIM=2)
!!$       END IF

!!$    END IF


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
!!$  SUBROUTINE user_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
!!$       scl, scl_fltwt) !add
!!$    USE parallel
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
!!$    LOGICAL , INTENT(INOUT) :: use_default
!!$    INTEGER, INTENT (IN) :: nlocal, ne_local
!!$    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
!!$    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
!!$    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
!!$    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
!!$    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
!!$    REAL (pr) :: floor, tmp
!!$    INTEGER :: ie, ie_index, itmp
!!$    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
!!$    LOGICAL  ,save :: startup_init = .TRUE.
!!$    
!!$
!!$    !
!!$    ! Ignore the output of this routine and use default scales routine
!!$    !
!!$    use_default = .FALSE. 
!!$
!!$    !
!!$    ! NOTE: For a parallel run, synchronize scl(:) across the processors in user_scales.
!!$    !       Use the subroutine scales of default_util.f90 as an example,
!!$    !       subroutine parallel_global_sum of parallel.f90 may be helpful.
!!$    !       Already synchronized: sumdA_global
!!$    !
!!$    IF( .NOT. use_default ) THEN
!!$       
!!$       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
!!$       !
!!$       ! ALLOCATE scl_old if it was not done previously in user_scales
!!$       !
!!$       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
!!$          ALLOCATE( scl_old(1:ne_local) )
!!$          scl_old = 0.0_pr
!!$       END IF
!!$       
!!$       floor = 1.e-12_pr
!!$       scl   =1.0_pr
!!$       !
!!$       ! Calculate scl per component
!!$       !
!!$       DO ie=1,ne_local
!!$          IF(l_n_var_adapt(ie)) THEN
!!$             ie_index = l_n_var_adapt_index(ie)
!!$             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
!!$                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) ) )
!!$                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
!!$                
!!$             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
!!$                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)**2) )
!!$                itmp = nlocal
!!$                CALL parallel_global_sum( REAL=scl(ie) )
!!$                CALL parallel_global_sum( INTEGER=itmp )
!!$                scl(ie) = SQRT ( scl(ie)/itmp  )
!!$                
!!$             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
!!$                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)**2)*dA )
!!$                CALL parallel_global_sum( REAL=scl(ie) )
!!$                scl(ie)= SQRT ( scl(ie) / sumdA_global  )
!!$                
!!$             ELSE
!!$                IF (par_rank.EQ.0) THEN
!!$                   !PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
!!$                   !PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
!!$                   !PRINT *, 'Exiting ...'
!!$                END IF
!!$                CALL parallel_finalize; STOP
!!$             END IF
!!$             
!!$             IF (par_rank.EQ.0) THEN
!!$                !WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
!!$                !WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
!!$                !     ie, scl(ie), scaleCoeff(ie)
!!$             END IF
!!$             
!!$          END IF
!!$       END DO
!!$       !
!!$       ! take appropriate vector norm over scl(1:dim)
!!$       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
!!$          tmp = MAXVAL(scl(1:dim)) !this is statistically equivalent to velocity vector length
!!$          scl(1:dim) = tmp
!!$       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
!!$          tmp = SQRT(SUM( scl(1:dim)**2 ) ) !now velocity vector length, rather than individual component
!!$          scl(1:dim) = tmp
!!$       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
!!$          tmp = SQRT(SUM( scl(1:dim)**2 ) ) !now velocity vector length, rather than individual component
!!$          scl(1:dim) = tmp
!!$       END IF
!!$       !
!!$       ! Print out new scl
!!$       !
!!$       DO ie=1,ne_local
!!$          IF(l_n_var_adapt(ie)) THEN
!!$             !this is done if one of the variable is exactly zero inorder not to adapt to the nois
!!$             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
!!$             tmp = scl(ie)
!!$             ! temporally filter scl
!!$             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
!!$             scl = scaleCoeff * scl
!!$             IF (par_rank.EQ.0) THEN
!!$                !WRITE (6,'("Scaling on vector(1:dim) magnitude")')
!!$                !WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
!!$                !     ie, scl(ie), scaleCoeff(ie)
!!$                !WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
!!$             END IF
!!$          END IF
!!$       END DO
!!$       
!!$       scl_old = scl !save scl for this time step
!!$       startup_init = .FALSE.
!!$       !PRINT *,'TEST scl_old ', scl_old
!!$    END IF ! use default
!!$    
!!$    
!!$  END SUBROUTINE user_scales

  SUBROUTINE user_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local):: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp
    INTEGER :: ie, ie_index, itmp
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    !
    ! NOTE: For a parallel run, synchronize scl(:) across the processors in user_scales.
    !       Use the subroutine scales of default_util.f90 as an example,
    !       subroutine parallel_global_sum of parallel.f90 may be helpful6
    !       Already synchronized: sumdA_global
    !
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
       !scl(n_var_U(dim)) = 0.0_pr
       !
       ! Calculate scl per component
       !
      !Scale_Meth=2
      mean = 0.0_pr
      IF (.TRUE.) THEN
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                mean(ie)= 0.5_pr* ( MAXVAL ( u_loc(1:nlocal,ie_index)) - MINVAL ( u_loc(1:nlocal, ie_index)) )
                CALL parallel_global_sum( REALMAXVAL=mean(ie) )
                
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                mean(ie)= SUM( (u_loc(1:nlocal,ie_index)**2) )
                itmp = nlocal
                CALL parallel_global_sum( REAL=mean(ie) )
                CALL parallel_global_sum( INTEGER=itmp )
                mean(ie) = SQRT ( mean(ie)/itmp  )
                
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                mean(ie)= SUM( (u_loc(1:nlocal,ie_index)**2)*dA )
                CALL parallel_global_sum( REAL=mean(ie) )
                mean(ie)= mean(ie) / sumdA_global
             ELSE
                IF (par_rank.EQ.0) THEN
                   !PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                   !PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                   !PRINT *, 'Exiting ...'
                END IF
                CALL parallel_finalize; STOP
             END IF
             
             IF (par_rank.EQ.0) THEN
                !WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
                !WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                !     ie, scl(ie), scaleCoeff(ie)             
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
                scl(ie)= SUM( ((u_loc(1:nlocal,ie_index)-mean(ie))**2) )
                itmp = nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum( INTEGER=itmp )
                scl(ie) = SQRT ( scl(ie)/itmp  )
                
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( ((u_loc(1:nlocal,ie_index)-mean(ie))**2)*dA )
                CALL parallel_global_sum( REAL=scl(ie) )
                scl(ie)= SQRT ( scl(ie) / sumdA_global  )
                
             ELSE
                IF (par_rank.EQ.0) THEN
                   !PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                   !PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                   !PRINT *, 'Exiting ...'
                END IF
                CALL parallel_finalize; STOP
             END IF
             
             IF (par_rank.EQ.0) THEN
                !WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
                !WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                !     ie, scl(ie), scaleCoeff(ie)             
             END IF
          END IF
       END DO
!PRINT *, 'check scl here', scl, 'something', l_n_var_adapt
!PAUSE
       !
      IF (.TRUE.) THEN
       ! take appropriate vector norm over scl(1:dim)
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          tmp = MAXVAL(scl(1:dim)) !this is statistically equivalent to velocity vector length
          scl(1:dim) = tmp
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          tmp = SQRT(SUM( scl(1:dim)**2 ) ) !now velocity vector length, rather than individual component
          scl(1:dim) = tmp
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SQRT(SUM( scl(1:dim)**2 )) !now velocity vector length, rather than individual component
          scl(1:dim) = tmp
       END IF
      END IF
!PRINT *,'check scl indices', scl(n_var_U(1:dim)), n_var_U(1:dim)
!STOP
!       scl(n_var_U(dim)) = tmp
!       scl(2:dim) = 1.0_pr
!PRINT *, 'SCL = ', scl, 'Scale_meth', Scale_Meth
!PAUSE
       !
       ! Print out new scl
       !
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the nois
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl = scaleCoeff * scl
             !WRITE (6,'("Scaling on vector(1:dim) magnitude")')
             !WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
             !     ie, scl(ie), scaleCoeff(ie)
             !WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
!       PRINT *,'TEST scl_old ', scl_old
!       PAUSE
    END IF ! use default
    
  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    USE parallel
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u
    
    INTEGER                    :: i
    REAL (pr)                  :: floor
    REAL (pr), DIMENSION (dim) :: cfl
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    INTEGER :: mynwlt_global
    
    use_default = .FALSE.
    
    floor = 1e-12_pr
    cfl_out = floor
    
    CALL get_all_local_h (h_arr)
    
    DO i = 1, nwlt
       !cfl(1:dim) = ABS (u(i,1:dim)) * dt/h_arr(1:dim,i)
       cfl(1:dim) = (ABS ((delta_i**2)*u(i,1:dim))+(delta_i**2)/Fr) * dt/h_arr(1:dim,i)  !gravity CFL  c=sqrt(gH)/U 
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO
    CALL parallel_global_sum( REALMAXVAL=cfl_out )


    mynwlt_global = nwlt
    CALL parallel_global_sum (INTEGER=mynwlt_global)
    IF (par_rank.EQ.0) PRINT *, 'CFL    = ', cfl_out
    IF (par_rank.EQ.0) PRINT *, 'it     = ', it,             '  t       = ', t
    IF (par_rank.EQ.0) PRINT *, 'iwrite = ', iwrite,         '  dt      = ', dt
    IF (par_rank.EQ.0) PRINT *, 'j_mx   = ', j_mx,           '  dt_orig = ', dt_original
    IF (par_rank.EQ.0) PRINT *, 'j_lev  = ', j_lev,          '  twrite  = ', twrite
    IF (par_rank.EQ.0) PRINT *, 'nwlt   = ', mynwlt_global,  '  cpu     = ', timer_val(2)
    

    
  END SUBROUTINE user_cal_cfl
  
  SUBROUTINE  user_sgs_force ( u, nlocal)
    IMPLICIT NONE
    
    INTEGER,                         INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u
    
    !default SGS_force, can be explicitely deifined below instead of calling default SGS_force
    IF(sgsmodel /= 0) CALL sgs_force ( u, nlocal)
    
  END SUBROUTINE user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

    user_sound_speed(:) = 0.0_pr

  END FUNCTION user_sound_speed

  SUBROUTINE  eta_vetical_correction
    USE parallel
    USE elliptic_vars
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER :: meth_central, meth_backward, meth_forward 
    INTEGER :: i
    REAL (pr), DIMENSION (ne_local, nwlt, dim) :: du, d2u
    REAL (pr) :: t_ex, t_stop, delta_t_ex, delta_z, LHSerr
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    meth_central  = HIGH_ORDER + BIASING_NONE
    meth_backward = HIGH_ORDER + BIASING_BACKWARD
    meth_forward  = HIGH_ORDER + BIASING_FORWARD
    
    t_ex = 0.0_pr
    t_stop = c_s*(xyzlimits(2, dim) - xyzlimits(1, dim))
    delta_z = (xyzlimits(2, dim) - xyzlimits(1, dim))/REAL(mxyz(dim)*2**(j_lev-1), pr)
    delta_t_ex = c_z*delta_z
    LHSerr = 1.0_pr

    !Integrate deta/dz=0
    DO WHILE (LHSerr.GT.tol_ex)    
!    DO WHILE ((t_ex < t_stop) .AND. (LHSerr.GT.tol_ex))    
       CALL c_diff_fast (u(:, n_var_eta), du, d2u, j_lev, nwlt, meth_forward, 10, ne_local, 1, ne_local)
           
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
                IF( face(dim) == 1 ) THEN  ! Zmax face (entire face) 
                   du(1,iloc(1:nloc), dim) = 0.0_pr
                END IF
             END IF
          END IF
       END DO
       
       u(:, n_var_eta)=(delta_t_ex)*du(1, :, dim) + u(:, n_var_eta)
       t_ex = t_ex + delta_t_ex
       LHSerr = MAXVAL(ABS(du(1, :, dim)))
       CALL parallel_global_sum( REALMAXVAL=LHSerr )
       !PRINT *, 'max of LHS_eta', LHSerr
    END DO

  END SUBROUTINE eta_vetical_correction

  SUBROUTINE  user_pre_process
    USE parallel
    USE elliptic_vars
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER :: meth_central, meth_backward, meth_forward 
    !REAL (pr), DIMENSION(dim) :: Uav
    REAL (pr) :: tmp1
    INTEGER :: i, ie
    REAL (pr), DIMENSION (nwlt,ne_local) :: dp
    REAL (pr), DIMENSION (nwlt,ne_local) :: f
    REAL (pr), DIMENSION(ne_local) :: scl_p
    INTEGER, DIMENSION(ne_local) :: clip 
    REAL (pr), DIMENSION (ne_local, nwlt, dim) :: du, d2u
    REAL (pr) :: t_ex, t_stop, delta_t_ex, delta_z, LHSerr
    INTEGER :: face_type, nloc, meth_local
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    IF(divergence_correction) THEN
       PRINT *, '**********************************************************************'
       PRINT *, '*                       divergence correction                        *'
       PRINT *, '**********************************************************************'
       meth_central  = HIGH_ORDER + BIASING_NONE
       meth_backward = HIGH_ORDER + BIASING_BACKWARD
       meth_forward  = HIGH_ORDER + BIASING_FORWARD

       !--Make u  divergence free
       dp = 0.0_pr 
       f = Laplace_rhs (u(:,1:dim+1), dp, 0.0_pr, nwlt, dim+1, HIGH_ORDER)
       !clip = MINVAL(prd(1:dim))
       clip = 0
       
       scl_p = MAXVAL(scl_global(1:dim)) !scale of pressure increment based on dynamic pressure
       !PRINT *, 'scl_p=',scl_p
       !    CALL WLinsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag, Laplace_Wdiag, SCL=scl_p) !new with scaling 
       !dp = 0.0_pr
       CALL Linsolve (dp, f , tol2, nwlt, ne_local, clip, Laplace, Laplace_diag, SCL=scl_p) !new with scaling 
       
       !    CALL Linsolve (dp, f , tol2, nlocal, ne_local, clip, Laplace, Laplace_diag)  !old without scaling
       u(:,1:dim) = u(:,1:dim) - grad(dp, nwlt, j_lev, meth_forward)
       !u(:, n_var_pressure) = 0.0_pr
    END IF

    CALL eta_vetical_correction

!!$    IF( zero_mean ) THEN
!!$       DO ie = 1, dim
!!$          tmp1 = SUM(u(:,ie)*dA)
!!$          CALL parallel_global_sum( REAL=tmp1 )
!!$          u(:,ie) = u(:,ie) - tmp1/sumdA_global
!!$       END DO
!!$    END IF

    IF(sponge_active) THEN
       IF(ALLOCATED(chi_sponge)) DEALLOCATE(chi_sponge)
       ALLOCATE(chi_sponge(nwlt))
       chi_sponge = 0.0_pr
       DO i = -prd(1), prd(1)
          chi_sponge = chi_sponge + &
               0.5_pr * ( tanh( ( x(:,1)-x_sponge(0)+REAL(i,pr)*(xyzlimits(2,1)-xyzlimits(1,1)) )/del_sponge(0) )    &
               -tanh( ( x(:,1)-x_sponge(1)+REAL(i,pr)*(xyzlimits(2,1)-xyzlimits(1,1)) )/del_sponge(1) ) ) 
       END DO
    END IF
    
  END SUBROUTINE user_pre_process





  SUBROUTINE  user_post_process
    USE parallel
    USE elliptic_vars
    IMPLICIT NONE
    !REAL (pr), DIMENSION(dim) :: Uav
    REAL (pr) :: tmp1
    INTEGER :: i, ie

!!$    IF( zero_mean ) THEN
!!$       DO ie = 1, dim
!!$          tmp1 = SUM(u(:,ie)*dA)
!!$          CALL parallel_global_sum( REAL=tmp1 )
!!$          u(:,ie) = u(:,ie) - tmp1/sumdA_global
!!$       END DO
!!$    END IF

    
  END SUBROUTINE user_post_process


END MODULE user_case






