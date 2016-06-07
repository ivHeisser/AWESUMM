! Level set user case
MODULE user_case
  ! CASE 2/3 D channel periodic in x-direction and if dim=3 in z-derection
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
  USE debug_vars
  USE hyperbolic_solver
  USE variable_mapping
  USE Level_Set
  !
  ! case specific variables
  !
  INTEGER n_var_pressure  ! start of pressure in u array
  INTEGER n_var_ctrl
  INTEGER n_var_phi

  REAL (pr) :: nu     ! kinematic viscosity (1/Re)heat conduction
  REAL (pr) :: T_0    ! Temperature of the top wall + initial temperature
  REAL (pr) :: T_1    ! Temperature of the lower wall
  !--Geometry and Evolution
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: vel_field    ! Velocity field for evolution
  REAL (pr) :: omega                                      ! Angular velocity
  INTEGER :: N_loop                                      ! Angular velocity
  REAL (pr) :: x0, y0, d                                  ! Geometry information
  INTEGER, PARAMETER :: Tdim = 1
  !--Level Set
  REAL (pr), DIMENSION (:,:), ALLOCATABLE :: normal_vec   ! Normal vector
  !--Freund Boundary Condition
  LOGICAL ::  buffBC, cnvtBC, upwind_cnvtBC, diffBC
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: bndvals
  REAL (pr), ALLOCATABLE, DIMENSION(:) :: buff_thick      ! Thickness of buffer region
  REAL (pr), DIMENSION (5) :: buffcvd
  LOGICAL ::  polyconv
  REAL (pr) :: buffU0
  REAL (pr) :: buff_visc

  LOGICAL :: doassym

CONTAINS
  ! In user_setup_pde() we setup how many variables are integrated, which are interpolated
  ! to the next times step and if any exact solution exists to compare to during the run.
  ! We also set the variable names that are used when the result files are written.
  !

  FUNCTION user_mapping (nlocal, t_local)
    USE curvilinear
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal, DIM) :: user_mapping
    user_mapping(:, 1:dim)=x(:, 1:dim)
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint FUNCTION user_mapping'
       CLOSE(1)
    END IF
    !--
  END FUNCTION user_mapping

  SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    IF (verb_level.GT.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: incompressible Poiseulle - Couette flow channel flow '
       PRINT *, '*****************************************************'
    END IF


    CALL register_var( var_name='phi', integrated=.TRUE., adapt=(/.TRUE.,.TRUE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE.   )
    CALL register_var( var_name='ctrl', integrated=.FALSE., adapt=(/.FALSE.,.FALSE./),interpolate=(/.TRUE.,.TRUE./), exact=(/.FALSE.,.FALSE./), saved=.TRUE., req_restart=.TRUE., FRONT_LOAD=.TRUE.   )

    CALL setup_mapping()

    n_var_phi = get_index('phi')
    n_var_ctrl = get_index('ctrl')

    ALLOCATE ( Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    Umn = 0.0_pr !set up here if mean quantities are not zero and used in scales or equation

    IF (verb_level.GT.0) THEN
       PRINT *, 'n_integrated = ',n_integrated 
       PRINT *, 'n_var = ',n_var 
       PRINT *, 'n_var_exact = ',n_var_exact 
       PRINT *, '*******************Variable Names*******************'
       DO i = 1,n_var
          WRITE (*, u_variable_names_fmt) u_variable_names(i)
       END DO
       PRINT *, '****************************************************'
    END IF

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
          n_assym_prdct(:,i)     = 2 !  N_assym_prdct for regualr wavelet transform       %
          n_assym_prdct_bnd(:,i) = 3 !  N_assym_prdct_bnd for regualr wavelet transform   %
          n_assym_updt(:,i)      = 2 !  N_assym_updt for regualr wavelet transform        %
          n_assym_updt_bnd(:,i)  = 3 !  N_assym_updt_bnd for regualr wavelet transform    %
       END DO
    END IF

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_setup_pde'
       CLOSE(1)
    END IF
    !--



  END SUBROUTINE user_setup_pde
  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u                           - Array to fill in the exact solution
  ! nlocal                      - Number of active wavelets   
  ! ne_local                    - Total number of equations
  ! t                           - Time of current time step 
  ! l_n_var_exact_soln_index    - Index into the elements of u for which we need to 
  !                               find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    REAL (pr) :: t_zero
    INTEGER :: i
    DOUBLE PRECISION :: DERF
    EXTERNAL :: DERF

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    DO i =1, nlocal
       u(i,1) = T_1 - (T_1 - T_0)*DERF( (x(i,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*(t_local+t_zero)) ) &
            /DERF( (xyzlimits(2,Tdim) - xyzlimits(1,Tdim))/SQRT(4.0_pr*nu*t_local) )
    END DO

    !WRITE( *,'( "in user_exact_soln t_local, nwlt " , f30.20, 1x , i8.8 )' ) t_local , nlocal

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_exact_soln'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: up
    REAL (pr)  :: scl(1:n_var), scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION(nlocal,4):: df
    REAL (pr), DIMENSION(nlocal):: del
    REAL (pr) :: t_zero, x1, x2, x3, x4, y1, y2, y3, y4, x_cent, y_cent, r
    REAL (pr) :: l1, l2, l3, dumtau
    INTEGER :: i, ie
    DOUBLE PRECISION :: DERF
    REAL (pr), DIMENSION (dim,nwlt) :: h_arr

    REAL (pr), SAVE             :: area

    EXTERNAL :: DERF

    !-- Initial value for First variable


    x0 = (xyzlimits(2,1) + xyzlimits(1,1))/2.0_pr
    y0 = (xyzlimits(2,2) + xyzlimits(1,2))/2.0_pr
    d  = (xyzlimits(2,2)-xyzlimits(1,2))
    t_zero = 0.0_pr

    IF(t_local == 0) t_zero = 1.0e-12_pr

    IF (IC_restart_mode == 0 ) THEN  ! If we want to restart and countinue from a res file, it shouldn't read the initial condition. 

       !-- circle disk
       ! DO i =1, nlocal
       !    u(i,1)= 0.5_pr*(tanh((0.15_pr-sqrt((x(i,1)-x0)**2+(x(i,2)-(y0+0.25_pr))**2))/(2.0_pr*LS_eps))+1.0_pr)
       ! END DO

       ! u(:,n_var_ctrl) = u(:,1)

       !-- Zalesak's Disk

       r = 0.15_pr
       x_cent = x0
       y_cent = y0 + 0.25_pr

       x1 = x_cent - 0.025_pr
       x2 = x1
       x3 = x_cent + 0.025_pr
       x4 = x3

       y1 = y_cent - (sqrt(r**2 - (0.025_pr)**2))
       y2 = y_cent + 0.10_pr
       y3 = y2
       y4 = y1

       l1 = SQRT((x2-x1)**2+(y2-y1)**2) 
       l2 = SQRT((x3-x2)**2+(y3-y2)**2) 
       l3 = SQRT((x4-x3)**2+(y4-y3)**2) 

       !-- for line 1
       DO  i =1, nlocal
          IF ((x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .LE. 1.0_pr & 
               .AND. (x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .GE. 0.0_pr) THEN
             df(i,1)= ABS( (x(i,1)-x1)*(y2-y1) + (x(i,2)-y1)*(x1-x2) )/l1
          ELSEIF ((x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .LT. 0.0_pr) THEN
             df(i,1)= SQRT((x(i,1)-x1)**2+(x(i,2)-y1)**2)
          ELSEIF ((x(i,1)-(x1))*(x2-x1)/l1**2 + (x(i,2)-(y1))*(y2-y1)/l1**2 .GT. 1.0_pr) THEN
             df(i,1)= SQRT((x(i,1)-x2)**2+(x(i,2)-y2)**2)
          END IF
       END DO

       !-- for line 2
       DO  i =1, nlocal
          IF ((x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .LE. 1.0_pr & 
               .AND. (x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .GE. 0.0_pr) THEN
             df(i,2)= ABS( (x(i,1)-x2)*(y3-y2) + (x(i,2)-y2)*(x2-x3) )/l2
          ELSEIF ((x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .LT. 0.0_pr) THEN
             df(i,2)= SQRT((x(i,1)-x2)**2+(x(i,2)-y2)**2)
          ELSEIF ((x(i,1)-(x2))*(x3-x2)/l2**2 + (x(i,2)-(y2))*(y3-y2)/l2**2 .GT. 1.0_pr) THEN
             df(i,2)= SQRT((x(i,1)-x3)**2+(x(i,2)-y3)**2)
          END IF
       END DO

       !-- for line 3
       DO  i =1, nlocal
          IF ((x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .LE. 1.0_pr & 
               .AND. (x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .GE. 0.0_pr) THEN
             df(i,3)= ABS( (x(i,1)-x3)*(y4-y3) + (x(i,2)-y3)*(x3-x4) )/l3
          ELSEIF ((x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .LT. 0.0_pr) THEN
             df(i,3)= SQRT((x(i,1)-x3)**2+(x(i,2)-y3)**2)
          ELSEIF ((x(i,1)-(x3))*(x4-x3)/l3**2 + (x(i,2)-(y3))*(y4-y3)/l3**2 .GT. 1.0_pr) THEN
             df(i,3)= SQRT((x(i,1)-x4)**2+(x(i,2)-y4)**2)
          END IF
       END DO

       !-- for circle
       DO i =1, nlocal
          df(i,4)=(r-(SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2)))
          IF (ABS((x_cent-x(i,1))/(y_cent-x(i,2))) .LT. (x_cent-x1)/(y_cent-y1) .and. x(i,2) .lt. y_cent) THEN
             df(i,4) = MIN(SQRT((x1-x(i,1))**2+(y1-x(i,2))**2),SQRT((x4-x(i,1))**2+(y4-x(i,2))**2))
          END IF
       END DO

       DO i =1, nlocal
          del(i)= min(ABS(df(i,1)), ABS(df(i,2)), ABS(df(i,3)), ABS(df(i,4)))
          IF (x(i,1) .Lt. x3 .and. x(i,1) .gt. x2 .and. x(i,2) .gt. y1 .and. x(i,2) .lt. y2) then
             del(i)=-del(i)
          else if (SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2) .gt. r) then
             del(i)=-del(i)
          else if (SQRT((x(i,1)-x_cent)**2+(x(i,2)-(y_cent))**2) .le. r .and. x(i,2) .le. y1) then
             del(i)=-del(i)
          end if
       END DO


       CALL get_all_local_h (h_arr)

       DO i =1, nlocal
          u(i,1)= 0.5_pr*(tanh(del(i)/(2.0_pr*LS_eps))+1.0_pr)
       END DO

       u(:,n_var_ctrl) = u(:,1)

       !-- Freund Boundary Condition
       IF(ALLOCATED(bndvals)) DEALLOCATE(bndvals)
       ALLOCATE(bndvals(ne_local,dim*2))  !integrated variables,number of boundaries
       bndvals(n_integrated,:)                  =  1.0_pr 
       !--

       !--Smoothing IC with LS equations
       ! CALL level_set_correction(u(:,1), N_corr_steps_init, 0.0_pr, 0.0_pr, 1.0_pr)

       !--
       ! CALL area_calc (u, area)
       ! IF (par_rank==0) THEN
       !    OPEN(UNIT=1,FILE="LS_stats.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       !    WRITE (UNIT=1, FMT=* ), area, t
       !    CLOSE(1)
       ! END IF
       ! DO i=1,N_loop
       ! CALL level_set_correction(u(:,1), N_corr_steps_init, 1.0_pr, 1.0_pr, 0.0_pr)
       !    dumtau=1.0E-2_pr+N_corr_steps_init*dtauprint*i
       !    CALL area_calc (u, area)
       !    IF (par_rank==0) THEN
       !       OPEN(UNIT=1,FILE="LS_stats.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       !       WRITE (UNIT=1, FMT=* ), area, dumtau
       !       CLOSE(1)
       !    END IF
       ! END DO
       ! IF (par_rank==0) THEN
       !    OPEN(UNIT=1,FILE="LS_stats.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       !    WRITE (UNIT=1, FMT=* ), '-------------'
       !    CLOSE(1) 
       ! END IF
       !--

    END IF
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_initial_conditions'
       CLOSE(1)
    END IF
    !--

    ! PRINT *, 'minmaxval(u):', MINVAL(u(:,1)),MAXVAL(u(:,1))
    ! PAUSE


  END SUBROUTINE user_initial_conditions

  !--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal    - number of active points
  ! ne_local  - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! x0        - center of coordinate zone in X direction
  ! y0        - center of coordinate zone in Y direction
  ! d         - side of the square zone
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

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
                IF( face(1) == 1  ) THEN                          ! Ymax face (entire face) 
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)     !Neuman conditions
                ELSE IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)     !Neuman conditions
                ELSE IF( face(2) == -1  ) THEN                    ! Xmin face (entire face) 
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)     !Neuman conditions
                ELSE IF( face(2) == 1  ) THEN                     ! Xmax face (entire face)
                   Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_algebraic_BC'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: i, ie, ii, shift
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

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
                IF( face(1) == 1 ) THEN                           ! Ymax face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)   !Neuman conditions
                ELSE IF( face(1) == -1 ) THEN                     ! Ymin face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)   !Neuman conditions
                ELSE IF( face(2) == -1  ) THEN                    ! Xmin face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)   !Neuman conditions
                ELSE IF( face(2) == 1  ) THEN                     ! Xmax face (entire face) 
                   Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)   !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_algebraic_BC_diag'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: i, ie, ii, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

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
                IF( face(1) == 1  ) THEN                          ! Ymax face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0                 
                ELSE IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0                 
                ELSE IF( face(2) == -1 ) THEN                     ! Xmin face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0
                ELSE IF( face(2) == 1 ) THEN                      ! Xmax face (entire face) 
                   rhs(shift+iloc(1:nloc)) = T_0
                END IF
             END IF
          END IF
       END DO
    END DO
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_algebraic_BC_rhs'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f

    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_project'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_project

  FUNCTION user_rhs (u_integrated,p)	 
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng, ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs
    REAL (pr), DIMENSION (ne , ng, dim) :: du, d2u
    REAL (pr), DIMENSION (dim, ng, dim) :: dv, d2v

    INTEGER :: meth_central, i, ie, shift

    meth_central  = HIGH_ORDER + BIASING_NONE   

    user_rhs = 0.0_pr

    IF (IMEXswitch .LE. 0) THEN

    END IF
    IF (IMEXswitch .GE. 0) THEN

       DO ie = 1, 1

          do i=1,dim
             !--Conservative 
             d2u(ie,:,i)= -u_integrated(:,ie)*vel_field(:,i)
          end do

          CALL c_diff_fast(d2u(ie,:,1:dim), dv, d2v, j_lev, ng, meth_central, 10, dim, 1, dim)

          shift = ng*(ie-1)
          DO i = 1, dim
             user_rhs(shift+1:shift+ng) =  user_rhs(shift+1:shift+ng) + dv(i,:,i)
          END DO

       END DO
       !-- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

       !-- Freund BC, add artificial convection to bufferzone/obstacle
       IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, HIGH_ORDER) 

    END IF

    ! user_rhs = 0.0_pr

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint FUNCTION user_rhs'
       CLOSE(1)
    END IF
    !--
  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng , ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs
    REAL (pr), DIMENSION (ne , ng, dim) :: du, d2u ! passed when only calculating 1st derivative.
    REAL (pr), DIMENSION (dim, ng, dim) :: dv, d2v
    INTEGER :: meth_central, i, ie, shift

    !order is set in calling function
    meth_central  = HIGH_ORDER + BIASING_NONE 

    user_Drhs = 0.0_pr

    IF (IMEXswitch .LE. 0) THEN

    END IF
    IF (IMEXswitch .GE. 0) THEN

       DO ie = 1, 1

          do i=1,dim
             !--Conservative
             d2u(ie,:,i)= -u(:,ie)*vel_field(:,i)
          end do

          CALL c_diff_fast(d2u(ie,:,1:dim), dv, d2v, j_lev, ng, meth_central, 10, dim, 1, dim)

          shift = ng*(ie-1)
          DO i = 1, dim
             user_Drhs(shift+1:shift+ng) =  user_Drhs(shift+1:shift+ng) + dv(i,:,i)
          END DO

       END DO

       !--Freund BC, add artificial convection to bufferzone/obstacle
       IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_Drhs (user_Drhs, u, u_prev_timestep_loc, ne, ng, j_lev, HIGH_ORDER) 

    END IF

    ! user_Drhs = 0.0_pr

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint FUNCTION user_Drhs'
       CLOSE(1)
    END IF
    !--
  END FUNCTION user_Drhs
  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng, ne) :: u_p, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng, dim) :: du, d2u
    ! REAL (pr), DIMENSION (ne, ng, dim) :: du_prev_timestep
    INTEGER :: i, meth_central, ie, shift

    !order is set in calling function
    meth_central  = high_ORDER + BIASING_NONE   

    ! sign_time=1.0_pr-t
    user_Drhs_diag = 0.0_pr

    IF (IMEXswitch .LE. 0) THEN

    END IF
    IF (IMEXswitch .GE. 0) THEN

       DO ie = 1, ne
          shift=(ie-1)*ng
          u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
       END DO
       !
       ! does not rely on u so we can call it once here
       !
       CALL c_diff_diag(du, d2u, j_lev, ng, meth_central, meth_central, -11)

       DO ie = 1, 1

          shift = ng*(ie-1)
          !--Conservative 
          user_Drhs_diag(shift+1:shift+ng) = -SUM(du(:,1:dim)* vel_field(:,1:dim),DIM=2)

       END DO

       !--Freund BC
       IF (cnvtBC .OR. diffBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, HIGH_ORDER)

    END IF
    ! user_Drhs_diag = 1.0_pr
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint FUNCTION user_Drhs_diag'
       CLOSE(1)
    END IF
    !--
  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint FUNCTION user_chi'
       CLOSE(1)
    END IF
    !--
  END FUNCTION user_chi


  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    USE parallel
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn 
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    !  REAL (pr)::l                

    !===============================
    REAL (pr), SAVE             :: area
    !==============================================
    ! Weight function area calculator:
    ! Call user_cal_LS_area (u, area)
    !-

    CALL area_calc (u, area)

    IF (par_rank==0) then
       OPEN(UNIT=1,FILE="Zalesak_200.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), area, t!,l
       CLOSE(1)
    end if

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_stats'
       CLOSE(1)
    END IF
    !--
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
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_cal_force'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_cal_force

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    IMPLICIT NONE

    call input_real ('nu',nu,'stop', &
         ' nu: heat conduction coefficient')

    call input_real ('T_0',T_0,'stop', &
         ' T_0: initial temperature')

    call input_real ('T_1',T_1,'stop', &
         ' T_1: temperature at Xmin')

    call input_real ('omega',omega,'stop', &
         ' omega: angular velocity')

    call input_integer ('N_loop',N_loop,'stop',' N_loop: Number of correction loops')

    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')

    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')

    call input_real_vector ('buffcvd',buffcvd(1:5),5,'stop', 'buffcvd: convect zone distances')

    call input_real ('buffU0',buffU0,'stop', 'buffU0: scale for convect BC')

    call input_logical ('polyconv',polyconv,'stop', 'polyconv: T to use polynomials for conv zone BCs,  F to use tanh')

    IF(ALLOCATED(buff_thick)) DEALLOCATE(buff_thick)
    ALLOCATE(buff_thick(2*dim))
    call input_real_vector ('buff_thick',buff_thick(1:2*dim),2*dim,'stop',' buff_thick: thickness of freund buffer region')

    call input_real ('buff_visc',buff_visc,'stop', 'buff_visc: coefficient for diffusion in buffer zone')

    upwind_cnvtBC = .FALSE.
    IF(cnvtBC) call input_logical ('upwind_cnvtBC',upwind_cnvtBC,'stop', &
         'upwind_cnvtBC: T to use upwind differencing for convection zone BCs (Freund), F to use central')

    diffBC = .FALSE.
    IF(buffBC .OR. cnvtBC) call input_logical ('diffBC',diffBC,'stop', &
         'diffBC: T to use diffusive zone damping BCs, F to use algebraic BCs')

    doassym = .FALSE.
    call input_logical ('doassym',doassym,'default', 'doassym: T to modify assym parameters in user_code')

    CALL level_set_input

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_read_input'
       CLOSE(1)
    END IF
    !--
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
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,dim) :: du
    REAL (pr), DIMENSION (n_var,nwlt,dim) :: d2u
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: t_zero
    INTEGER :: i, meth_central
    DOUBLE PRECISION :: DERF
    REAL (pr), DIMENSION (dim,nwlt) :: h_arr
    EXTERNAL :: DERF

    meth_central  = HIGH_ORDER + BIASING_NONE     !to allow for constant flux testing

    ! CALL get_all_local_h (h_arr)

    ! CALL c_diff_fast(u(1:nwlt,1), du, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)

    t_zero = 0.0_pr
    IF(t_local == 0) t_zero = 1.0e-12_pr
    ! DO i =1, nwlt
    !    u(i,n_var_ctrl) = 10.0_pr
    ! END DO

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_additional_vars'
       CLOSE(1)
    END IF
    !--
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

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_scalar_vars'
       CLOSE(1)
    END IF
    !--

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag, use_default, u, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u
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
    !       use the subroutine scales of default_util.f90 as an example,
    !       subroutine parallel_global_sum of parallel.f90 may be helpful.
    !       Already synchronized: sumdA_global
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_scales'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_scales

  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    USE precision
    USE sizes
    USE pde
    IMPLICIT NONE
    LOGICAL , INTENT(INOUT) :: use_default
    REAL (pr),                                INTENT (INOUT) :: cfl_out
    REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: u
    INTEGER                    :: i
    REAL (pr)                  :: floor
    REAL (pr), DIMENSION (dim) :: cfl
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), dimension(nwlt,dim) :: u_conv

    use_default = .FALSE.
    floor = 1e-12_pr
    cfl_out = floor

    CALL get_all_local_h (h_arr)


    ! u_conv(:,1) = -(x(:,2)-y0)*omega
    ! u_conv(:,2) =  (x(:,1)-x0)*omega

    u_conv(:,1) = vel_field(:,1)
    u_conv(:,2) = vel_field(:,2)

    DO i = 1, nwlt
       cfl(1:dim) = ABS (u_conv(i,1:dim) ) * dt/h_arr(1:dim,i)
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO

    ! cfl_out = 1.0_pr ! no CFL condition
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_cal_cfl'
       CLOSE(1)
    END IF
    !--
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

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_init_sgs_model'
       CLOSE(1)
    END IF
    !--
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
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_sgs_force'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    INTEGER :: i, meth_central, meth_backward, meth_forward

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint FUNCTION user_sound_speed'
       CLOSE(1)
    END IF
    !--
  END FUNCTION user_sound_speed

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    INTEGER :: i,n,f
    REAL (pr):: dtr, myT
    REAL (pr), DIMENSION (dim,nwlt) :: h_arr
    INTEGER :: meth_central, meth_backward, meth_forward
    do i=1,N_loop
       CALL level_set_correction(u(:,1), N_corr_steps, LS_A, LS_B, LS_C)
    end do

    !--Conservative Rotation
    IF(ALLOCATED(vel_field) .AND. size(vel_field,DIM=1) /= nwlt)  DEALLOCATE(vel_field)
    IF(.NOT.ALLOCATED(vel_field)) ALLOCATE(vel_field(nwlt,1:dim))

    myT=3.4_pr
    vel_field(:,1)=  -2.0_pr*pi*(x(:,2)-y0) !  2.0_pr*(sin(pi*(x(:,1)-xyzlimits(1,1))))**2*sin(pi*(x(:,2)))*cos(pi*(x(:,2)))*cos(pi*t/myT) ! -2.0_pr*pi*(x(:,2)-y0) ! 0.0_pr 
    vel_field(:,2)=   2.0_pr*pi*(x(:,1)-x0) ! -2.0_pr*(sin(pi*(x(:,2)-xyzlimits(1,2))))**2*sin(pi*(x(:,1)))*cos(pi*(x(:,1)))*cos(pi*t/myT) !  2.0_pr*pi*(x(:,1)-x0) ! 0.0_pr 

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_pre_process'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_pre_process

  SUBROUTINE user_post_process
    IMPLICIT NONE
    ! REAL (pr) ::  dumtau

    ! REAL (pr), SAVE             :: area
    ! INTEGER :: i

    ! !--
    ! CALL area_calc (u, area)
    ! IF (par_rank==0) THEN
    !    OPEN(UNIT=1,FILE="LS_stats.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
    !    WRITE (UNIT=1, FMT=* ), area, t
    !    CLOSE(1)
    ! END IF
    ! DO i=1,N_loop
    !    CALL level_set_correction(u(:,1), N_corr_steps, 1.0_pr, 1.0_pr, 0.0_pr)
    !    dumtau=1.0E-2_pr+N_corr_steps*dtauprint*i
    !    CALL area_calc (u, area)
    !    IF (par_rank==0) THEN
    !       OPEN(UNIT=1,FILE="LS_stats.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
    !       WRITE (UNIT=1, FMT=* ), area, dumtau
    !       CLOSE(1)
    !    END IF
    ! END DO
    ! IF (par_rank==0) THEN
    !    OPEN(UNIT=1,FILE="LS_stats.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
    !    WRITE (UNIT=1, FMT=* ), '-------------'
    !    CLOSE(1) 
    ! END IF
    ! !--

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_post_process'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_post_process

  SUBROUTINE user_convectzone_BC_rhs (myrhs_loc, ulc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE

    !SUBROUTINE only for single species flow
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u  !derivatives of native variables
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    !REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
    mymeth_backward = mymeth + BIASING_BACKWARD
    mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)


    IF(diffBC) THEN  
       buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       DO i=1,dim
          vTemp(1:mynloc,i) = buffzone(1:mynloc) 
       END DO

       CALL shift_by(vTemp, v_for, mynloc, 1)
       v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, mynloc, -1)
       v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   

       !convective zone terms
       IF(cnvtBC) THEN  !ERIC: adjust sign for upwinding inflow/outflow
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
!!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                     - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )  ) &
                     + bigU(:,2*j)      * 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )  )     )*buffU0
             END DO
          ELSE   !use central differencing
             DO j = 1,dim
!!$       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) &
                     - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j) 
             END DO
          END IF
       END IF
       IF(diffBC) THEN !include diffusion in Freund Zone 
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   myrhs_loc(shift+iloc(1:nloc)) = myrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) ))*buff_visc&
                        *(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )  
                END DO
             END IF
          END DO
       END IF
    END DO
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_convectzone_BC_rhs'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_convectzone_BC_rhs

  SUBROUTINE user_convectzone_BC_Drhs (Dmyrhs_loc, ulc, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc, ulc_prev

    INTEGER :: ie, i, j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, duF, duB, d2u
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
    mymeth_backward = mymeth + BIASING_BACKWARD
    mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC))CALL c_diff_fast(ulc, du, d2u, myjl, mynloc, mymeth_central, 10, myne_loc, 1, myne_loc) 
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_fast(ulc, duF, d2u, myjl, mynloc, mymeth_forward, 10, myne_loc, 1, myne_loc) 
       CALL c_diff_fast(ulc, duB, d2u, myjl, mynloc, mymeth_backward, 10, myne_loc, 1, myne_loc) 
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)


    IF(diffBC) THEN  
       buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))

       DO i=1,dim
          vTemp(1:mynloc,i) = buffzone(1:mynloc) 
       END DO

       CALL shift_by(vTemp, v_for, mynloc, 1)
       v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, mynloc, -1)
       v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF


    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   

       !convective zone terms
       IF(cnvtBC) THEN
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
                Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                     - ( - bigU(:,2*j-1)* 0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   )    &
                     + bigU(:,2*j)*  0.5_pr*(duF(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j))-1.0_pr  )+duB(ie,:,j)*(SIGN(1.0_pr,buff_thick(2*j)) +1.0_pr )   )  )*buffU0 
             END DO
          ELSE
             DO j = 1,dim
!!$          Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
                Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc)&
                     - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du(ie,:,j)   
             END DO
          END IF
       END IF

       IF(diffBC) THEN !include diffusion in Freund Zone 
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   Dmyrhs_loc(shift+iloc(1:nloc)) = Dmyrhs_loc(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc&
                        *(v_for(iloc(1:nloc),i)*duF(ie,iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*duB(ie,iloc(1:nloc),i) )
                END DO
             END IF
          END DO
       END IF
    END DO

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_convectzone_BC_Drhs'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_convectzone_BC_Drhs

  SUBROUTINE user_convectzone_BC_Drhs_diag (Drhs_diag_local, ulc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: ulc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, du_diag_localF, du_diag_localB, d2u_diag_local
    INTEGER :: ie, i,j, shift
    INTEGER :: mymeth_central, mymeth_backward, mymeth_forward
    REAL (pr), DIMENSION (mynloc,2*dim) :: bigU
    REAL (pr), DIMENSION(mynloc) :: buffzone
    REAL (pr) :: delta_Jmx
    REAL (pr), DIMENSION(mynloc, dim) :: v_back, v_for, vTemp

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    mymeth_central  = mymeth + BIASING_NONE     !to allow for constant flux testing
    mymeth_backward = mymeth + BIASING_BACKWARD
    mymeth_forward  = mymeth + BIASING_FORWARD

    IF(cnvtBC .AND. .NOT.(upwind_cnvtBC)) CALL c_diff_diag(du_diag_local, d2u_diag_local, myjl, mynloc, mymeth_central, mymeth, 10)
    IF(diffBC .OR. upwind_cnvtBC) THEN
       CALL c_diff_diag(du_diag_localF, d2u_diag_local, myjl, mynloc, mymeth_forward, mymeth_forward, 10)
       CALL c_diff_diag(du_diag_localB, d2u_diag_local, myjl, mynloc, mymeth_backward, mymeth_backward, 10)
    END IF
!!$       CALL user_bufferfunc(bigU, mynloc, buffcvd, polyconv)
    CALL user_bufferfunc_eric(bigU, mynloc, buffcvd, polyconv)

    IF(diffBC) THEN  
       buffzone = SUM(bigU(:,:),DIM=2)   !ERIC: increased in the corners
       delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
       DO i=1,dim
          vTemp(1:mynloc,i) = buffzone(1:mynloc)
       END DO

       CALL shift_by(vTemp, v_for, mynloc, 1)
       v_for(1:mynloc,1:dim) = MAX(vTemp, v_for)
       CALL shift_by(vTemp, v_back, mynloc, -1)
       v_back(1:mynloc,1:dim) = MAX(vTemp, v_back)
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       !convective zone terms
       IF(cnvtBC) THEN
          IF(upwind_cnvtBC) THEN  !use upwinding in Freund Zone
             DO j = 1,dim
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                     - ( - bigU(:,2*j-1)* 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1))+1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j-1)) -1.0_pr )   ) &
                     + bigU(:,2*j)      * 0.5_pr*(du_diag_localF(:,j)*(SIGN(1.0_pr,buff_thick(2*j))  -1.0_pr )+du_diag_localB(:,j)*(SIGN(1.0_pr,buff_thick(2*j))   +1.0_pr )   )   )*buffU0
             END DO
          ELSE
             DO j = 1,dim
!!$                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du_diag_local(:,1)
                Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) &
                     - ( - SIGN(1.0_pr,buff_thick(2*j-1))*bigU(:,2*j-1) + SIGN(1.0_pr,buff_thick(2*j))*bigU(:,2*j) )*buffU0*du_diag_local(:,j) 
             END DO
          END IF
       END IF
       IF(diffBC) THEN
          !--Go through all Boundary points that are specified
          i_p_face(0) = 1
          DO i=1,dim
             i_p_face(i) = i_p_face(i-1)*3
          END DO
          DO face_type = 0, 3**dim - 1
             face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
             CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
             IF(nloc > 0 ) THEN 
                DO i = 1, dim
                   Drhs_diag_local(shift+iloc(1:nloc)) = Drhs_diag_local(shift+iloc(1:nloc)) + (1.0_pr-ABS( REAL(face(i),pr) )) *buff_visc &
                        *(v_for(iloc(1:nloc),i)*du_diag_localF(iloc(1:nloc),i) - v_back(iloc(1:nloc),i)*du_diag_localB(iloc(1:nloc),i) )
                END DO
             END IF
          END DO
       END IF
    END DO
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_convectzone_BC_Drhs_diag'
       CLOSE(1)
    END IF
    !--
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
    REAL (pr) :: delta_Jmx 
    REAL (pr) :: penal_obs 

    !    penal_obs = 0.0_pr 
    !    IF(imask_obstacle) penal_obs = 1.0_pr    !ERIC: ? 
    bigU(:,:)=0.0_pr
    bigU2(:,:)=0.0_pr
    delta_Jmx = MINVAL(h(1,1:dim)/2.0_pr**(REAL(j_mx,pr) - 1.0_pr))
    !Establish buffer functions for each direction - boundary order for bigU: xmin, xmax, ymin, ymax, zmin, zmax

    !slope = (ATANH( (0.5_pr-10.0_pr**-3.0_pr)/0.5_pr)- ATANH( (-0.5_pr+10.0_pr**-3.0_pr)/0.5_pr))/(buff_thick) !same algorithm as for volume penalization
    DO j = 1,dim
       IF(ABS(buff_thick(2*j-1)) .LE. delta_Jmx/2.0_pr ) THEN 
          bigU(:,2*j-1) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j-1)) 
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j-1) = MAX(0.5_pr - 10.0_pr**-1.85_pr - 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(1,j) + offset) )) , 0.0_pr )
       END IF

       IF(ABS(buff_thick(2*j)) .LE. delta_Jmx/2.0_pr )  THEN 
          bigU(:,2*j) = 0.0_pr
       ELSE
          slope  =  ( ATANH(  (10.0_pr**-1.85_pr - 0.5_pr  )/0.5_pr)- ATANH(0.49_pr/0.5_pr)    )/-ABS(buff_thick(2*j))  
          offset =  ATANH(0.49_pr/0.5_pr)/slope !offste distance
          bigU(:,2*j) = MAX(0.5_pr - 10.0_pr**-1.85_pr + 0.5_pr*TANH(slope*( x(:,j) - (xyzlimits(2,j) - offset) )) , 0.0_pr )
       END IF
    END DO

    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_bufferfunc_eric'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_bufferfunc_eric

  SUBROUTINE user_cal_LS_area (u, area)
    !--Calculates level set shape area
    USE parallel
    IMPLICIT NONE

    REAL (pr), DIMENSION (nwlt) :: area_nodes
    REAL (pr), INTENT (OUT) :: area
    REAL (pr), DIMENSION (nwlt) :: area_n
    REAL (pr), DIMENSION (nwlt,n_var), INTENT (IN)  :: u

    area_nodes(:)=0.5_pr+0.5_pr*sign(1.0_pr,(u(:,1)-0.5_pr))

    area_n(:)=dA(:)*area_nodes(:)

    area = SUM(area_n(:))
    CALL parallel_global_sum( REAL=area )    
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE user_cal_LS_area'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE user_cal_LS_area

  SUBROUTINE area_calc(u, area)
    !   USE parallel
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,n_var), INTENT (IN)  :: u
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: D1, D2, D3, D4
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: C1, C2, C3, C4

    REAL (pr), INTENT (OUT) :: area
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER, DIMENSION (dim, 4) :: ixyz
    INTEGER, DIMENSION (4) :: ind_vec
    INTEGER :: i, ii, j, step, n_res
    REAL (pr):: s

    CALL get_all_local_h (h_arr)

    n_res=100

    !--bilinear stuff
    IF(ALLOCATED(D1)) DEALLOCATE(D1)
    ALLOCATE ( D1(n_res+1,n_res+1) )
    IF(ALLOCATED(D2)) DEALLOCATE(D2)
    ALLOCATE ( D2(n_res+1,n_res+1) )
    IF(ALLOCATED(D3)) DEALLOCATE(D3)
    ALLOCATE ( D3(n_res+1,n_res+1) )
    IF(ALLOCATED(D4)) DEALLOCATE(D4)
    ALLOCATE ( D4(n_res+1,n_res+1) )

    CALL pre_calc_bilinear(D1, D2, D3, D4, n_res)
    !--

    !--bicubic stuff
    ! IF(ALLOCATED(C1)) DEALLOCATE(C1)
    ! ALLOCATE ( C1(n_res+1) )
    ! IF(ALLOCATED(C2)) DEALLOCATE(C2)
    ! ALLOCATE ( C2(n_res+1) )
    ! IF(ALLOCATED(C3)) DEALLOCATE(C3)
    ! ALLOCATE ( C3(n_res+1) )
    ! IF(ALLOCATED(C4)) DEALLOCATE(C4)
    ! ALLOCATE ( C4(n_res+1) )

    ! CALL pre_calc_cubic(C1, C2, C3, C4, n_res)
    !--

    area=0.0_pr !initialization
    ixyz = 0 ! initialization

    step = 1  !OLEG: you are going through j_lev level, ixyz is indexed on j_lev

    DO i = 0, nxyz(1) - 1, step !OLEG: it should be 0
       DO j = 0, nxyz(2) - 1, step !OLEG: it should be 0
          ixyz(1,1) = i
          ixyz(1,2) = i+step
          ixyz(1,3) = i
          ixyz(1,4) = i+step
          ixyz(2,1) = j
          ixyz(2,2) = j
          ixyz(2,3) = j+step
          ixyz(2,4) = j+step

          !OLEG: treatment of periodic case, wrapping up indeices
          DO ii = 1, 4
             ixyz(1:dim,ii) = (1-prd(1:dim))*ixyz(1:dim,ii) + prd(1:dim)*MOD(ixyz(1:dim,ii)+9*nxyz(1:dim),nxyz(1:dim))
          END DO

          CALL get_indices_by_coordinate(4, ixyz, j_lev, ind_vec, 0)

          !--ind_vec indices: 1=i00, 2=i10, 3=i01, 4=i11

          IF (MINVAL(u(ind_vec(1:4),1)) .GE. 0.5_pr) THEN !OLEG 0.5 level should be included
             area=area+1.0_pr
          ELSE IF (MAXVAL(u(ind_vec(1:4),1)) .LT. 0.5_pr) THEN
          ELSE
             !--uncomment bicubic stuff when calling bicubic
             ! CALL bicubic (s, ind_vec(1), ind_vec(2), ind_vec(3), ind_vec(4), C1, C2, C3, C4, n_res)
             CALL bilinear (s, ind_vec(1), ind_vec(2), ind_vec(3), ind_vec(4), D1, D2, D3, D4, n_res)
             area=area+s
          END IF
       END DO
    END DO
    area=area*MINVAL(h_arr(1,:))*MINVAL(h_arr(2,:))
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE area_calc'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE area_calc

  SUBROUTINE bilinear (s, i00, i10, i01, i11, D1, D2, D3, D4, n_res) 
    IMPLICIT NONE

    INTEGER , INTENT (IN)  :: i00, i10, i01, i11, n_res
    REAL (pr), DIMENSION (n_res+1,n_res+1), INTENT (IN) :: D1, D2, D3, D4
    REAL (pr), INTENT (out)  :: s

    REAL (pr), DIMENSION (n_res+1,n_res+1) :: f

    REAL (pr), DIMENSION (2, 2) :: Q
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i, j

    CALL get_all_local_h (h_arr)

    DO j = 1, n_res+1
       f(:,j)=u(i00,1)*D1(:,j)+u(i10,1)*D2(:,j)+u(i01,1)*D3(:,j)+u(i11,1)*D4(:,j)
    END DO

    s=0.0_pr
    DO j=1, n_res
       DO i=1, n_res

          !--bilnear on psi
          ! s=s+max(0.0_pr,sign(1.0_pr,(MIN(MINVAL(f(i:i+1,j)),MINVAL(f(i:i+1,j+1)))-0.5_pr)))
          s=s+max(0.0_pr,sign(1.0_pr,(MIN(f(i,j),f(i+1,j),f(i,j+1),f(i+1,j+1)) -0.5_pr)))
          ! IF (MIN(f(i,j),f(i+1,j),f(i,j+1),f(i+1,j+1)) .GT. 0.5_pr) then
          !--bilnear on phi
          ! IF (MIN(f(i,j),f(i+1,j),f(i,j+1),f(i+1,j+1)) .GT. 0.0_pr) then
          !    s=s+1.0_pr  
          ! END IF
       END DO
    END DO
    s=s/REAL(n_res**2,pr)
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE bilinear'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE bilinear

  SUBROUTINE pre_calc_bilinear(D1, D2, D3, D4, n_res)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: n_res
    REAL (pr), DIMENSION (n_res+1,n_res+1), INTENT (OUT) :: D1, D2, D3, D4
    REAL (pr), DIMENSION (n_res+1) :: t1
    INTEGER :: i, j

    DO i=1,n_res+1
       t1(i)=REAL(i-1)/REAL(n_res)
    END DO

    DO j = 1, n_res+1
       D1(:,j)= (1-t1(:))*(1-t1(j))   ! u(i00,1)*
       D2(:,j)= (t1(:))*(1-t1(j))     ! u(i10,1)*
       D3(:,j)= (1-t1(:))*(t1(j))     ! u(i01,1)*
       D4(:,j)= (t1(:))*(t1(j))       ! u(i11,1)*
    END DO
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE pre_calc_bilinear'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE pre_calc_bilinear

  SUBROUTINE bicubic (s, i00, i10, i01, i11, C1, C2, C3, C4, n_res)
    IMPLICIT NONE

    INTEGER , INTENT (IN)  :: i00, i10, i01, i11, n_res
    REAL (pr), INTENT (out)  :: s
    REAL (pr)  :: sudo_dx, sudo_dy, xa, xb, ya, yb, x1, y1
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: f_vec
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: u1, u2, dy1, dy2, t1
    REAL (pr), DIMENSION (n_res+1), INTENT (IN) :: C1, C2, C3, C4
    REAL (pr), DIMENSION (nwlt, dim) :: du, dxy
    REAL (pr), DIMENSION (n_var, nwlt, dim) :: d2u

    REAL (pr), DIMENSION (2, 2) :: Q
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i, j, meth_central

    meth_central  = HIGH_ORDER + BIASING_NONE   
    !--du(:,1), du(:,1) 
    CALL c_diff_fast(u(:,1), du, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)
    !--dxy(:,2)
    CALL c_diff_fast(du(:,1), dxy, d2u, j_lev, nwlt, meth_central, 10, n_integrated, 1, n_integrated)

    CALL get_all_local_h (h_arr)

    IF(ALLOCATED(t1)) DEALLOCATE(t1)
    ALLOCATE ( t1(n_res+1) )
    IF(ALLOCATED(u1)) DEALLOCATE(u1)
    ALLOCATE ( u1(n_res+1) )
    IF(ALLOCATED(u2)) DEALLOCATE(u2)
    ALLOCATE ( u2(n_res+1) )
    IF(ALLOCATED(dy1)) DEALLOCATE(dy1)
    ALLOCATE ( dy1(n_res+1) )
    IF(ALLOCATED(dy2)) DEALLOCATE(dy2)
    ALLOCATE ( dy2(n_res+1) )

    IF(ALLOCATED(f_vec)) DEALLOCATE(f_vec)
    ALLOCATE ( f_vec(n_res+1,n_res+1) )

    CALL cubic(u1, u(i00,1), u(i10,1), du(i00,1), du(i10,1), n_res, C1, C2, C3, C4)
    CALL cubic(u2, u(i01,1), u(i11,1), du(i01,1), du(i11,1), n_res, C1, C2, C3, C4)

    CALL cubic(dy1, du(i00,2), du(i10,2), dxy(i00,2), dxy(i10,2), n_res, C1, C2, C3, C4)
    CALL cubic(dy2, du(i01,2), du(i11,2), dxy(i01,2), dxy(i11,2), n_res, C1, C2, C3, C4)

    DO i=1,n_res+1

       CALL cubic(f_vec(:,i), u1(i), u2(i), dy1(i), dy2(i), n_res, C1, C2, C3, C4)

    END DO

    s=0.0_pr
    DO j=1, n_res
       DO i=1, n_res

          ! s=s+max(0.0_pr,sign(1.0_pr,(MIN(MINVAL(f_vec(i:i+1,j)),MINVAL(f_vec(i:i+1,j+1)))-0.5_pr)))
          s=s+max(0.0_pr,sign(1.0_pr,(MIN(f_vec(i,j),f_vec(i+1,j),f_vec(i,j+1),f_vec(i+1,j+1))-0.5_pr)))

       END DO
    END DO
    s=s/REAL(n_res**2,pr)
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE bicubic'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE bicubic

  SUBROUTINE pre_calc_cubic(C1, C2, C3, C4, n_res)
    IMPLICIT NONE
    REAL (pr), DIMENSION (n_res+1), INTENT (OUT) :: C1, C2, C3, C4

    INTEGER , INTENT (IN) :: n_res
    REAL (pr), DIMENSION (n_res+1) :: t1
    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i

    CALL get_all_local_h (h_arr)

    DO i=1,n_res+1
       t1(i)=REAL(i-1)/REAL(n_res)
    END DO

    C1(:)= (2.0_pr*t1(:)**3-3.0_pr*t1(:)**2+1)                    !      *u1
    C2(:)= (t1(:)**3-2.0_pr*t1(:)**2+t1(:))*MINVAL(h_arr(1,:))    !      *du1! &
    C3(:)= (-2.0_pr*t1(:)**3+3.0_pr*t1(:)**2)                     !      *u2
    C4(:)= (t1(:)**3-t1(:)**2)*MINVAL(h_arr(1,:))                 !      *du2
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE pre_calc_cubic'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE pre_calc_cubic


  SUBROUTINE cubic(f_vec, u1, u2, du1, du2, n_res, C1, C2, C3, C4)
    IMPLICIT NONE

    REAL (pr), INTENT (IN) :: u1, u2, du1, du2
    INTEGER , INTENT (IN) :: n_res
    REAL (pr), DIMENSION (n_res+1), INTENT (OUT) :: f_vec
    REAL (pr), DIMENSION (n_res+1), INTENT (IN) :: C1, C2, C3, C4

    REAL (pr), DIMENSION (dim, nwlt) :: h_arr
    INTEGER :: i

    CALL get_all_local_h (h_arr)

    f_vec(:)= C1(:)*u1 + C2(:)*du1 + C3(:)*u2 + C4(:)*du2
    !--Delete me
    IF (par_rank==0) THEN
       OPEN(UNIT=1,FILE="CheckPoints.txt",FORM="FORMATTED",STATUS="UNKNOWN",ACTION="WRITE",position="append")
       WRITE (UNIT=1, FMT=* ), 'CheckPoint SUBROUTINE cubic'
       CLOSE(1)
    END IF
    !--
  END SUBROUTINE cubic

END MODULE user_case
