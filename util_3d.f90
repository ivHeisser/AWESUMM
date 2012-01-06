MODULE util_mod
  USE wlt_vars
  USE wavelet_filters_vars
  USE wlt_trns_mod
  IMPLICIT NONE

CONTAINS




  !OLD! SUBROUTINE echo_inputs(file_input)
  !OLD!  IMPLICIT NONE
  !OLD!  CHARACTER (LEN=256) :: file_input
  !OLD! CHARACTER (LEN=256) :: buf
  !OLD! INTEGER :: io_stat

  !OLD!  OPEN (1, FILE=file_input, STATUS='OLD')

  !OLD!  PRINT *, 'Input file used for this run '
  !OLD!  PRINT *, '######################################################################'
  !OLD!  DO 
  !OLD!     READ (UNIT=1,FMT='(A256)',IOSTAT=io_stat) buf
  !OLD!    IF( io_stat < 0 ) THEN !eof has been reached
  !OLD!       WRITE(*,*) TRIM(buf)
  !OLD!        exit !exit loop
  !OLD!     ELSE IF( io_stat > 0 ) THEN ! error condition other then eof
  !OLD!        PRINT *, 'Error in echo_inputs, io_stat = ', io_stat
  !OLD!        stop
  !OLD!    END IF
  !OLD!     WRITE(*,*) TRIM(buf)
  !OLD!  END DO
  !OLD!
  !OLD!  PRINT *, 'End of Input File'
  !OLD!  PRINT *, '######################################################################'
  !OLD!  PRINT *, ''
  !OLD!END SUBROUTINE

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
    USE debug_vars
    IMPLICIT NONE

    IF(hypermodel /= 0) THEN
       n_var_additional = n_var_additional + 1
       n_var = n_var_time_levels + n_var_additional !--Total number of variables
    END IF

    ! Spatial Adaptive Epsilon
    IF (verb_level.GT.1) THEN
       PRINT *, 'n_var               (( alloc_variable_mappings  )) ::::  ',    n_var 
       PRINT *, 'n_var_additional    (( alloc_variable_mappings  )) ::::  ',    n_var_additional 
       PRINT *, 'n_var_Epsilon       (( alloc_variable_mappings  )) ::::  ',    n_var_Epsilon 
       !PRINT *, 'n_var_pressure     (( alloc_variable_mappings  )) ::::  ',    n_var_pressure 
       PRINT *, 'do_Adp_Eps_Spatial  (( alloc_variable_mappings  )) ::::  ',    do_Adp_Eps_Spatial 
    END IF
    
    ! Spatial Adaptive Epsilon
    IF ( do_Adp_Eps_Spatial ) THEN 
       IF   ( n_var_additional >= 1 ) THEN 
                                            n_var_additional   = n_var_additional + 1                  ! Epsilon &  Others
       ELSE                                
                                            n_var_additional   = 1                                     ! Just Epsilon 
       END IF
        
       n_var          = n_var + 1                                            
       n_var_Epsilon  = n_var_time_levels + n_var_additional                                                            
      !n_var_Epsilon  = n_var_time_levels + 1  !n_var_time_levels + n_var_additional                  !n_var_time_levels + 1
       
    END IF

    IF (verb_level.GT.1) THEN
       PRINT *, 'n_var               (( alloc_variable_mappings  )) ::::  ',    n_var 
       PRINT *, 'n_var_additional    (( alloc_variable_mappings  )) ::::  ',    n_var_additional 
       PRINT *, 'n_var_Epsilon       (( alloc_variable_mappings  )) ::::  ',    n_var_Epsilon 
       !PRINT *, 'n_var_pressure     (( alloc_variable_mappings  )) ::::  ',    n_var_pressure 
       PRINT *, 'do_Adp_Eps_Spatial  (( alloc_variable_mappings  )) ::::  ',    do_Adp_Eps_Spatial 
    END IF





    ALLOCATE (n_var_adapt(1:n_var,0:1))
    ALLOCATE (n_var_interpolate(1:n_var,0:1))
    ALLOCATE (n_var_exact_soln(1:n_var,0:1))
    ALLOCATE (n_var_save(1:n_var))
    ALLOCATE (n_var_index(1:n_var))
    ALLOCATE (n_var_req_restart(1:n_var))
    ALLOCATE (n_var_wlt_fmly(1:n_var))
    n_var_wlt_fmly = 0
    n_var_adapt = .FALSE. ;n_var_interpolate = .FALSE. ; n_var_exact_soln = .FALSE. ; n_var_save = .FALSE.
    n_var_req_restart = .TRUE. ! require all by default
    n_var_index = 0 
    ALLOCATE (u_variable_names(1:n_var) )
    u_variable_names(:) = ' '

    ! make format for writing 
    WRITE(u_variable_names_fmt,  '( ''( A'', I3.3 , '')'' )') u_variable_name_len




    ! Spatial Adaptive Epsilon
    IF ( do_Adp_Eps_Spatial )  THEN

    
        ! Fill in variable-name for Epsilon 
         WRITE (u_variable_names(n_var_Epsilon),   u_variable_names_fmt)  'Epsilon  '


        !Adapt on  Additional Variable(n_var_epsilon)   
        !                 at each time step
        ! and also        at initial grid adaptation
        !n_var_adapt(n_var_Epsilon,:)   = .TRUE. 
        
        
        ! Allocate Logical map  for  spatial-variable-thresholding
        ALLOCATE (n_var_adapt_eps(1:n_var,0:1))
        !n_var_adapt_eps = .TRUE.


        !Additional Variable(n_var_epsilon)   needs to be interpoleted to   new adapted grid 
        !                 at each time step
        ! and also        at initial grid adaptation
        !n_var_interpolate(n_var_Epsilon,:)   = .TRUE. 
        !! if  user set       n_var_interpolate = .FALSE.     in  SUBROUTINE  user_setup_pde    then  this will not work; so,
        !! it is better to NOT set  n_var_interpolate(n_var_Epsilon,:)   = .TRUE.   here

        

    END IF



   ! Spatial Adaptive Epsilon   Evolution
    IF( do_Adp_Eps_Spatial_Evol ) THEN
    
        ! Fill in variable-name for Epsilon_Evolution 
!!$         WRITE (u_variable_names(n_var_EpsilonEvol),   u_variable_names_fmt)  'EpsilonEvolution  '
         WRITE (u_variable_names(n_var_EpsilonEvol),   u_variable_names_fmt)  'Evolution  '
         IF (verb_level.GT.1) &
              PRINT *, 'n_var_EpsilonEvol   (( alloc_variable_mappings  )) ::::  ',    n_var_EpsilonEvol 


        !Adapt on  Additional Variable(n_var_EpsilonEvol)   
        !                 at each time step
        ! and also        at initial grid adaptation
        !n_var_adapt(n_var_EpsilonEvol,:)   = .TRUE. 
        
        
        ! Allocate Logical map  for  spatial-variable-thresholding
        IF( .not. ALLOCATED(n_var_adapt_eps) ) & 
        ALLOCATE (n_var_adapt_eps(1:n_var,0:1))
        !n_var_adapt_eps = .TRUE.


        !Additional Variable(n_var_EpsilonEvol)   needs to be interpoleted to   new adapted grid 
        !                 at each time step
        ! and also        at initial grid adaptation
        !n_var_interpolate(n_var_EpsilonEvol,:)   = .TRUE. 
        !! if  user set       n_var_interpolate = .FALSE.     in  SUBROUTINE  user_setup_pde    then  this will not work; so,
        !! it is better to NOT set  n_var_interpolate(n_var_Epsilon,:)   = .TRUE.   here
        

    END IF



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




  SUBROUTINE set_weights()
    USE precision
    USE pde
    USE sizes
    USE util_vars
    USE wlt_trns_mod
    USE debug_vars
    USE parallel
    IMPLICIT NONE
    INTEGER :: j
    REAL(pr) :: sum_dA_tmp, sum_dA_level_tmp
    


    !--Set weights for area/volume associated with each wlt collocation point
    IF(ALLOCATED(dA)) DEALLOCATE (dA)
    ALLOCATE (dA(1:nwlt))
    IF(ALLOCATED(dA_level)) DEALLOCATE (dA_level)
    ALLOCATE (dA_level(1:nwlt,1:j_lev))
    
    CALL weights
    
    
    
    ! debugging weight information
    IF (verb_level.GT.1) THEN
       
       sum_dA_tmp = SUM(dA)
       CALL parallel_global_sum (REAL=sum_dA_tmp)
       IF (par_rank.EQ.0) PRINT *,'TEST sum dA = ', sum_dA_tmp
       
       DO j =1, j_lev
          sum_dA_level_tmp = SUM(dA_level(1:Nwlt_lev(j,1),j))
          CALL parallel_global_sum (REAL=sum_dA_level_tmp)
          IF (par_rank.EQ.0) WRITE(*,'(" TEST sum dA_(",I2,")=",E12.5)') j, sum_dA_level_tmp
       END DO
       IF (par_rank.EQ.0) THEN
          PRINT *,'TEST area = ', PRODUCT(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))
          PRINT *,'TEST sum dA/area = ', sum_dA_tmp/PRODUCT(xyzlimits(2,1:dim)-xyzlimits(1,1:dim))
       END IF

    END IF


    !TEST ONLY
    !write(it_string,'(I4.4)') it
    !file_out=TRIM(file_wlt)//it_string//'.dA'
    !OPEN (111, FILE=file_out, STATUS='UNKNOWN',FORM='FORMATTED')
    !do j=1,nwlt
    !   WRITE(111,'(I5,1X,F30.20)') j,dA(j)
    !end do
    !CLOSE(111)
    !TEST ONLY
    !write(it_string,'(I4.4)') it
    !file_out=TRIM(file_wlt)//it_string//'.dA_low'
    !OPEN (111, FILE=file_out, STATUS='UNKNOWN',FORM='FORMATTED')
    !do j=1,nwlt
    !   WRITE(111,'(I5,1X,F20.8)') j,dA(j)
    !end do
    !CLOSE(111)
  END SUBROUTINE set_weights

!!$  SUBROUTINE resolved_stats ( u ,j_mn, startup_flag)
!!$    IMPLICIT NONE
!!$    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
!!$    INTEGER , INTENT (IN) :: j_mn 
!!$    INTEGER , INTENT (IN) :: startup_flag
!!$    CHARACTER (LEN=256)  :: filename
!!$    INTEGER outputfileUNIT
!!$    REAL (pr) :: area !area of domain to normalize dA
!!$    REAL (pr) :: ttke
!!$	REAL (pr), DIMENSION (1:nlocal,6) :: S_ij 
!!$    REAL (pr), DIMENSION (nlocal)     :: twoSijSij !turbulent eddy viscosity 
!!$    REAL (pr) :: total_resolved_diss_loc
!!$	LOGICAL , SAVE :: start = .TRUE.
!!$
!!$    filename = TRIM(res_path)//TRIM(file_gen)//'resolved.stats'
!!$    PRINT *,' resolved_stats, logging to :', filename
!!$
!!$    IF( ALLOCATED(dA) ) THEN
!!$       area =  (xyzlimits(2,1)- xyzlimits(1,1)) * &
!!$            (xyzlimits(2,2)- xyzlimits(1,2)) * &
!!$            (xyzlimits(2,3)- xyzlimits(1,3)) 
!!$
!!$       ttke = 0.5_pr * SUM( (dA(:)/area)*(u(:,1)**2 + u(:,2)**2 + u(:,3)**2 ))
!!$       
!!$ 
!!$    CALL Sij( u(1:nlocal,1:dim) ,nlocal, S_ij(:,1:6), twoSijSij, .TRUE. )
!!$ 
!!$
!!$    total_resolved_diss_loc = SUM( dA*nu* twoSijSij**2 )
!!$
!!$       ! Find the TKE if the dA weights have been allocated (and it is
!!$       ! assumed that if they are allocated they have been calculated)
!!$       PRINT *,' Resolved Field Stats'
!!$       PRINT *,'***********************************************'
!!$      WRITE(*,'(" (Approximate) TKE =",E12.5)')  ttke
!!$       PRINT *,' total_resolved_diss = ',total_resolved_diss
!!$       PRINT *,'***********************************************'
!!$       PRINT *,''
  
!!$       outputfileUNIT = 157
!!$       OPEN (UNIT = outputfileUNIT, FILE =filename, STATUS='unknown',&
!!$            POSITION='APPEND')
!!$ 
!!$	   IF( start ) THEN
!!$       write(UNIT=outputfileUNIT,ADVANCE='YES', FMT='( a )' ) &
!!$            '% Time tke Cs total_resolved_diss_loc '
!!$            
!!$	   END IF
!!$	   start = .FALSE.
!!$	   write(UNIT=outputfileUNIT,ADVANCE='YES' , &
!!$            FMT='(  3(e15.7 , '' '') )' ) &
!!$            t, ttke , total_resolved_diss 
!!$       CLOSE(UNIT = outputfileUNIT)
!!$    END IF
  
!!$ END SUBROUTINE resolved_stats

END MODULE util_mod
