MODULE util_mod
 USE wlt_vars
 USE wlt_filt_mask
 USE misc_vars
 USE wlt_trns_mod
 IMPLICIT NONE

CONTAINS

!  
! do some basic checks on input values 
!
SUBROUTINE check_inputs(scl_fltwt, leps,j_mn, j_mx,j_mn_init)
  USE precision
  USE share_consts
  USE pde
  IMPLICIT NONE
  REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
  REAL (pr) , INTENT (IN) :: leps
  INTEGER   , INTENT (IN) ::j_mn, j_mx,j_mn_init
  INTEGER :: idim
  LOGICAL :: badinp
  REAL (pr) :: ZERO

  ZERO = 1.0e-10
 badinp = .FALSE.
!PRINT  *,' TEST in check_inputs, dim = ', dim
 DO idim =1,dim
    IF( (xyzlimits(2,idim) - xyzlimits(1,idim) ) <= ZERO ) THEN
       WRITE(*,'( ''Error: xyzlimits(2,'', I4 , '') - xyzlimits(1,'',I4,'') ) <= ZERO'')') &
            xyzlimits(2,idim) , xyzlimits(1,idim) 
       badinp = .TRUE.
    END IF
  END DO

 IF( badinp ) THEN
    PRINT*, 'Exiting due to bad input values '
    stop
 END IF

 !check that j_mn <= j_mn_init  <= j_mx  
 IF( j_mn > j_mx) THEN
     PRINT*, 'Error: j_mn > j_mx '
     PRINT*, 'Exiting...'
     stop
  END IF
  IF( j_mn > j_mn_init) THEN
     PRINT*, 'Error: j_mn > j_mn_init '
     PRINT*, 'Exiting...'
     stop
  END IF
  IF( j_mn_init > j_mx) THEN
     PRINT*, 'Error: j_mn_init > j_mx '
     PRINT*, 'Exiting...'
     stop
  END IF

 !check temporal filter weight for scl
 IF( scl_fltwt > 1.0 .OR. scl_fltwt < 0.0 ) THEN
     PRINT*, 'Error: temporal filter weight for scl, scl_fltwt = ', scl_fltwt
     PRINT*, 'But scl_fltwt needs to be between 0.0 and 1.0 '
     PRINT*, 'If scl_fltwt = 0.0 no temporal filtering of scl will be done '
     PRINT*, 'Exiting...'
    stop
  END IF
 
 !check tolerances for time integration meth 2
  IF( tol1 < 0.0 ) THEN
     IF( Scale_Meth == 1 ) THEN !Linf
        PRINT * ,'**************************************************'
        PRINT * ,'*Autosetting tol1,  tol1 in inputfile is < 0:  ', tol1 
        PRINT * ,'* Scales method is Linf'
        tol1 = MAX(leps* 0.01_pr, 0.0001_pr);
        PRINT * ,'*Use tol1 = MAX(leps* 0.01_pr, 1e-4) = ', tol1
        PRINT * ,'**************************************************'
     ELSE IF(Scale_Meth == 2 ) THEN !L2
        PRINT * ,'**************************************************'
        PRINT * ,'*Autosetting tol1,  tol1 in inputfile is < 0:  ', tol1 
        PRINT * ,'* Scales method is L2'
        tol1 = MAX(leps* 0.001_pr, 0.0001_pr);
        PRINT * ,'*Use tol1 = MAX(leps* 0.001_pr, 1e-4) = ', tol1
        PRINT * ,'**************************************************'

     ELSE
        PRINT *, 'Error in check_inputs(), Unknown Scale_Meth type: ', Scale_Meth
        PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
        PRINT *, 'Exiting ...'
        stop
     END IF
  END IF
  IF( tol2 < 0.0 ) THEN
     IF( Scale_Meth == 1 ) THEN !Linf
        PRINT * ,'**************************************************'
        PRINT * ,'*Autosetting tol2,  tol2 in inputfile is < 0:  ', tol2 
        PRINT * ,'* Scales method is Linf'
        tol2 = MAX(leps , 0.0001_pr);
        PRINT * ,'*Use tol2 = MAX(leps, 1e-4) = ', tol2
        PRINT * ,'**************************************************'
     ELSE IF(Scale_Meth == 2 ) THEN !L2
        PRINT * ,'**************************************************'
        PRINT * ,'*Autosetting tol2,  tol2 in inputfile is < 0:  ', tol2 
        PRINT * ,'* Scales method is L2'
        tol2 = MAX(leps*0.1_pr , 0.0001_pr);
        PRINT * ,'*Use tol2 = MAX(leps*0.1_pr, 1e-4) = ', tol2
        PRINT * ,'**************************************************'

     ELSE
        PRINT *, 'Error in check_inputs(), Unknown Scale_Meth type: ', Scale_Meth
        PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
        PRINT *, 'Exiting ...'
        stop
     END IF
  END IF

  !
  ! Make minumum number of scaling functions = 2
  !
  mxyz(1:3)=MAX(mxyz(1:3),2)

  !
  !
  !
  IF(n_updt == 0) THEN
     n_assym_updt = 0
     n_assym_updt_bnd = 0
  END IF

  !
  ! check dimensions
  !
  IF( dim == 1 .OR. dim > 3 ) THEN
     PRINT *, ' ERROR Dimensionality other then 2 or 3. Dimension input as : ', dim
     PRINT *, ' Exiting ... '
     STOP
  ENDIF

  !
  !set up some things for doing 2D
  !
  jd = 1
  IF(dim==2) THEN
     mxyz(3) = 1
     prd(3) = 1
     jd = 0 
  END IF

  !
  ! Set time scale to 1.0. This might get reset in case specific user_pde()
  !
  timescl=1.0_pr

  !
  ! Set default Mean flow
  !
  Umn = 0.0_pr

  !*********** Shared constants *********************************
  pi = 2.0_pr * ASIN (1.0_pr) 


END SUBROUTINE check_inputs



SUBROUTINE echo_inputs(file_input)
  IMPLICIT NONE
  CHARACTER (LEN=256) :: file_input
  CHARACTER (LEN=256) :: buf
  INTEGER :: io_stat

  OPEN (1, FILE=file_input, STATUS='OLD')

  PRINT *, 'Input file used for this run '
  PRINT *, '######################################################################'
  DO 
     READ (UNIT=1,FMT='(A256)',IOSTAT=io_stat) buf
     IF( io_stat < 0 ) THEN !eof has been reached
        WRITE(*,*) TRIM(buf)
        exit !exit loop
     ELSE IF( io_stat > 0 ) THEN ! error condition other then eof
        PRINT *, 'Error in echo_inputs, io_stat = ', io_stat
        stop
     END IF
     WRITE(*,*) TRIM(buf)
  END DO

  PRINT *, 'End of Input File'
  PRINT *, '######################################################################'
  PRINT *, ''
END SUBROUTINE

!
! Calculate the current wlt compression
!
FUNCTION wlt_comp(nlocal)
  USE sizes
  IMPLICIT NONE
  INTEGER , INTENT(IN) :: nlocal
  REAL (pr) :: wlt_comp
  REAL (pr) :: den
  INTEGER :: idim
 
  den = 1.0_pr
  DO idim = 1,dim
     den = den * (nxyz(idim)+(1-prd(idim)))
  ENDDO

  wlt_comp  = 100.0_pr * (REAL(nlocal)/den)

END FUNCTION wlt_comp





! Map the actual locations of the velocity time steps.
! the index is from 1:n_var
!      
!
! If we are using integration method 2 then we must remap the first dim velocity
! vector indices in n_var_index to reflect there current position.
! This is done because the actual location of the most recent time step will 
! vary. For instance at a given time step the order of the first elements of
! u could be
! u_tn-1, v_tn-1, w_tn-1, u_t, v_t, w_t, u_t-2, v_tn-2, w_tn-2
!
! This mapping is also used to determine the most recent time steps to write
! out the solution for.
SUBROUTINE  map_veloc_timesteps
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER :: i
  INTEGER :: n, nbase

  IF( time_integration_method == TIME_INT_Meth2  ) THEN ! using meth 2 so we must map the velocities
     n_var_index= 0 ! if 0 we will not do anything with this index of u
     DO i=1,n_var
        IF( i <= dim )  THEN
           n = n0-1 ; nbase = 0
        ELSE IF( dim+1 <= i .and. i <= dim*2 ) THEN
           n = n1-1 ; nbase = dim
        ELSE IF( 2*dim+1 <= i .and. i <= dim*3 )  THEN
           n = n2-1 ; nbase = 2*dim
        ELSE 
           n = 0 ; nbase = 0
        ENDIF
        
        n_var_index(i) = n+(i-nbase)                  
     END DO

  ELSE ! we do not need to map the velocities for other methods

     DO i=1,n_var        
        n_var_index(i) = i        
     END DO

  END IF


END SUBROUTINE map_veloc_timesteps



SUBROUTINE alloc_variable_mappings
  USE pde
  IMPLICIT NONE

  ALLOCATE (n_var_adapt(1:n_var,0:1))
  ALLOCATE (n_var_interpolate(1:n_var,0:1))
  ALLOCATE (n_var_exact_soln(1:n_var,0:1))
  ALLOCATE (n_var_save(1:n_var))
  ALLOCATE (n_var_index(1:n_var))
  ALLOCATE (n_var_req_restart(1:n_var))
  n_var_adapt = .FALSE. ;n_var_interpolate = .FALSE. ; n_var_exact_soln = .FALSE. ; n_var_save = .FALSE.
  n_var_req_restart = .TRUE. ! require all by default
  n_var_index = 0 
  ALLOCATE (u_variable_names(1:n_var) )
  u_variable_names(:) = ' '
  
  ! make format for writing 
  WRITE(u_variable_names_fmt,  '( ''( A'', I3.3 , '')'' )') u_variable_name_len

END SUBROUTINE alloc_variable_mappings




!
! same thing but for integers 
! Need sepearate routine to define the INTERFACE for integer argument
!
!in progress! SUBROUTINE reverse_endian_real( buff, n )
!in progress!   USE precision
!in progress!   IMPLICIT NONE
!in progress!   INTEGER   ,INTENT(IN)     :: n
!in progress!   REAL(pr)   ,INTENT(INOUT) :: buff(1:n)
!in progress!   INTEGER                   :: the_real, size, i
!in progress! 
!in progress!   COMMON /rev_ind/ the_real
!in progress! 
!in progress!   size = pr ! get size of REAL in bytes
!in progress!      
!in progress!   DO i = 1, n
!in progress!       the_real = buff(i)
!in progress!       CALL reverse_endian(size)  !swaps bytes in COMMON BLOCK
!in progress! 	  buff(i) = the_real
!in progress!   END DO
!in progress! END SUBROUTINE reverse_endian_real

!
! same thing but for integers 
! Need sepearate routine to define the INTERFACE for integer argument
!
!in progress! SUBROUTINE reverse_endian_int( buff, n )
!in progress!   USE precision
!in progress!   IMPLICIT NONE
!in progress!   INTEGER   ,INTENT(IN)    :: n
!in progress!   INTEGER   ,INTENT(INOUT) :: buff(1:n)
!in progress!   INTEGER                  :: the_int, size, i
!in progress! 
!in progress!   COMMON /rev_ind/ the_int
!in progress! 
!in progress!   size = BIT_SIZE(the_int)/8 ! get size of int in bytes
!in progress! 
!in progress!   DO i = 1, n
!in progress!       the_int = buff(i)
!in progress!       CALL reverse_endian(size)  !swaps bytes in COMMON BLOCK
!in progress! 	  buff(i) = the_int
!in progress!   END DO
!in progress! END SUBROUTINE reverse_endian_int


!
! wlt filter u with the mask
! u is passed in real space
!
SUBROUTINE wlt_filt_wmask(u,ie,mask)
  USE pde
  USE sizes
  USE wlt_trns_mod
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: ie
  REAL (pr), DIMENSION (1:nwlt,1:ie) , INTENT (INOUT) :: u
  REAL (PR), DIMENSION (1:nwlt)      ,INTENT (IN) :: mask

  INTEGER i

PRINT *,'wlt_filt_wmask(), nwlt = ',  nwlt
PRINT *,'wlt_filt_wmask(), ie = ',  ie
PRINT *,'wlt_filt_wmask(), sum(mask) = ',  sum(mask)

  CALL c_wlt_trns (u, ie, 1, ie, 1)

  DO i = 1, ie
     u(:,i) = u(:,i)*mask
  END DO
     
  CALL c_wlt_trns (u,  ie, 1, ie, -1)

END SUBROUTINE wlt_filt_wmask
!
! setup the model filter masks. (only called if we are using a sgs model)
! u - filed components in wlt space
! nwlt number of active wlts
!
! u
! scl
! type_grid   - type of grid filter
! type_test   _ type of test filter
!   - defined types: 
!         MDL_FILT_NONE - 0: no filter (mask all 1.0_pr)
!         MDL_FILT_EPS  - 1:  u > eps filter
!         MDL_FILT_2EPS - 2:  u > 2eps filter
!         MDL_FILT_jm1  - 3:  retain all collocation pts up to level j-1 (LES)
!
! 
SUBROUTINE  make_mdl_filts( u , scl , type_grid, type_test) 
  USE precision
  USE pde
  USE sizes
  USE wlt_trns_mod
  IMPLICIT NONE
  REAL (pr), DIMENSION (1:nwlt,1:dim) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:n_var), INTENT (IN) :: scl
  INTEGER  , INTENT(IN) :: type_grid, type_test

  INTEGER ie,i
  REAL (pr), DIMENSION (1:nwlt,1)  :: utmp
  INTEGER ,SAVE :: nwlt_saved = -1 ! set to -1 so masks get allocated on first call

PRINT *,' top make_mdl_filts nwlt =' , nwlt

  !
  ! Allocate masks if necessary
  !
  IF( nwlt /= nwlt_saved ) THEN
     IF( ALLOCATED(u_g_mdl_gridfilt_mask)) DEALLOCATE(u_g_mdl_gridfilt_mask)
     IF( ALLOCATED(u_g_mdl_testfilt_mask)) DEALLOCATE(u_g_mdl_testfilt_mask)
     ALLOCATE(u_g_mdl_gridfilt_mask(1:nwlt))
     ALLOCATE(u_g_mdl_testfilt_mask(1:nwlt))
     nwlt_saved = nwlt
  END IF


u_g_mdl_gridfilt_mask = 0.0_pr
u_g_mdl_testfilt_mask = 0.0_pr

!
! NOTE this should be changed so one call to c_wlt_trns does 1:dim transform. Much faster
!

PRINT *,'make_mdl_filts 2'
  DO ie = 1, dim
PRINT *,'make_mdl_filts 3'
     utmp(:,1) = u(:,ie) !save a tmp copy of u
PRINT *,'make_mdl_filts 4'
     CALL c_wlt_trns (utmp(1:nwlt,1), 1, 1, 1, 1)

 PRINT *,'make_mdl_filts 5'
    ! grid filter
      
      CALL mdl_filt( u_g_mdl_gridfilt_mask, utmp(1:nwlt,1) , scl(ie) , type_grid )

PRINT *,'make_mdl_filts 6'
      ! test filter
       
      CALL mdl_filt( u_g_mdl_testfilt_mask, utmp(1:nwlt,1) , scl(ie) , type_test )

  END DO
PRINT *,'make_mdl_filts 7'
 
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_gridfilt_mask) = ', SUM(u_g_mdl_gridfilt_mask(1:nwlt))
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_testfilt_mask) = ', SUM(u_g_mdl_testfilt_mask(1:nwlt))
PRINT *, 'nwlt, nwlt_saved',nwlt, nwlt_saved

END SUBROUTINE  

!
! set the mdl filt mask
! u - in wlt space
! scl
! type - type of filter
!
SUBROUTINE mdl_filt( filt_mask, u , scl , type) 
  USE precision
  USE pde
  USE sizes
  USE wlt_trns_mod
  USE wlt_trns_util_mod

  IMPLICIT NONE
  REAL (pr), DIMENSION (1:nwlt,1) , INTENT (IN) :: u
  REAL (pr), INTENT (IN) :: scl
  REAL (pr), DIMENSION (1:nwlt) , INTENT (INOUT) :: filt_mask
  INTEGER  , INTENT(IN) :: type

  REAL (pr) m
  INTEGER ie,i, j_out 



  ! no filter
  IF( type == 0 ) THEN
     filt_mask(:) = 1.0_pr 
  ! eps or 2eps filter
  ELSE IF( type == 1 .or. type == 2 ) THEN
     IF( type == 1 ) THEN 
        m = eps*scl
        PRINT *,'m = eps*scl = ', m
     ELSE IF( type == 2 )  THEN 
        m = 2.0_pr * eps*scl
        PRINT *,'m = 2.0_pr * eps*scl = ', m
     END IF
     DO i= 1,nwlt
        ! I am not sure why I had this in IF:   .AND. filt_mask(i) /= 1.0_pr 
        IF( ABS(u(i,1)) >= m ) filt_mask(i) = 1.0_pr !added ABS to fix bug 7/12/04
     END DO
  ELSE IF( type == 3 ) THEN
  ! LES level filter at j-1
     DO i= 1,nwlt
        j_out = MAX (ij2j(indx(i,1),j_lev), ij2j(indx(i,2),j_lev))
        IF( dim == 3 ) j_out = MAX (j_out, ij2j(indx(i,3),j_lev) )
        IF( j_out <= j_lev -1 ) filt_mask(i) = 1.0_pr
 
!WRITE(*,'("XLES levfilt i=",I5," J_lev=",I1," J_out=",I5," ij2j = ",I1,",",I1,",",I1,"filt_mask(i) = ",f12.5)')  i, j_lev,j_out, ij2j(indx(i,1),j_lev), ij2j(indx(i,2),j_lev),ij2j(indx(i,3),j_lev), filt_mask(i)
     END DO
  ELSE IF( type == 4 ) THEN
  ! LES level filter at j-2
     DO i= 1,nwlt
        j_out = MAX (ij2j(indx(i,1),j_lev), ij2j(indx(i,2),j_lev))
        IF( dim == 3 ) j_out = MAX (j_out, ij2j(indx(i,3),j_lev) )
        IF( j_out <= j_lev -2 ) filt_mask(i) = 1.0_pr
      END DO
  ELSE
  ! ERROR
     PRINT *,' Error in mdl_filt(), unknown filt type :', type
     PRINT *,' Exiting....'
     stop
   END IF
 
END SUBROUTINE mdl_filt


SUBROUTINE set_weights()
  USE precision
  USE pde
  USE sizes
  USE wlt_trns_mod
  IMPLICIT NONE

    !--Set weights for area/volume associated with each wlt collocation point
    IF(ALLOCATED(dA)) DEALLOCATE (dA)
    ALLOCATE (dA(1:nwlt))
    CALL weights(nwlt)

    PRINT *,'TEST sum dA = ', sum(dA)
    PRINT *,'TEST area = ', PRODUCT(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))
    PRINT *,'TEST sum dA/area = ', sum(dA)/PRODUCT(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))

END SUBROUTINE set_weights


END MODULE util_mod
