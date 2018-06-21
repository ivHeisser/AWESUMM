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
  USE variable_mapping
  !
  ! case specific variables
  !
  INTEGER n_var_scalar
  INTEGER n_var_vorticity ! start of vorticity in u array
  INTEGER n_var_pressure  ! start of pressure in u array
  INTEGER :: BCtype

  !
  ! local variables
  !
  REAL(pr)  :: nu
  REAL(pr)  :: theta_loc(1:3)   !oriantation of axis for ellipsoid
  REAL(pr)  :: nu_loc(0:3)      ! scales for principal axis of ellipsiod
  REAL(pr)  :: x1_loc(1:3), x0_loc(1:3)
  !  REAL(pr)  :: xp

  LOGICAL :: divgrad

  ! debug flag to be read from .inp file to test database independent interpolation
  LOGICAL, PRIVATE :: test_interpolate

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
    USE wlt_vars
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    LOGICAL :: do_verb
    INTEGER :: i
    INTEGER :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low

    do_verb = .TRUE.
    IF (PRESENT(VERB)) do_verb = VERB

    IF (do_verb) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE Elliptic '
       PRINT *, '*****************************************************'
    END IF

    CALL register_var( 'Scalar_1 ',  integrated=.TRUE.,  adapt=(/.TRUE.,.TRUE./),   interpolate=(/.TRUE.,.TRUE./), &
        exact=(/.TRUE.,.TRUE./),   saved=.TRUE., req_restart=.TRUE. )
!!$    CALL register_var( 'Xh ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.FALSE.,.FALSE./), &
!!$        exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )
!!$    CALL register_var( 'Yh ',  integrated=.FALSE.,  adapt=(/.FALSE.,.FALSE./),   interpolate=(/.FALSE.,.FALSE./), &
!!$        exact=(/.FALSE.,.FALSE./),   saved=.FALSE., req_restart=.FALSE. )

    CALL setup_mapping()
    CALL print_variable_registery( FULL=.TRUE.)

    n_var_scalar = get_index('Scalar_1')
    n_var_pressure  = n_var_scalar

    ALLOCATE ( Umn(1:n_var) )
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

!================ Assymetry is put here to ensure that the same assymery is used all the time whetehr curvilinbear module is used or not

     !**************** Predefine maximum assymetry allowed
     !***********************************
     !CALL set_max_assymetry   ! from wlt_vars module

     nd_assym_high        = 0 !n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high
     nd_assym_bnd_high    = 1 !n_diff+1 !MAX(1,n_diff)!1 !1 ! Nd_assym_bnd_high                                 %
     nd2_assym_high       = 0 !n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high
     nd2_assym_bnd_high   = 2 !n_diff+2 !MAX(2,n_diff)   !1 ! Nd2_assym_bnd_high                                %
     nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low
     nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low
     nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low
     nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low
     !**********************************************************************************

     nd_assym = (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
     nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/)
     nd2_assym = (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
     nd2_assym_bnd = (/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/)

     DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
       n_assym_prdct(:,i)     = 0 !  N_assym_prdct for regualr wavelet transform       %
       n_assym_prdct_bnd(:,i) = 1 !  N_assym_prdct_bnd for regualr wavelet transform   %
       n_assym_updt(:,i)      = 0 !  N_assym_updt for regualr wavelet transform        %
       n_assym_updt_bnd(:,i)  = 1 !  N_assym_updt_bnd for regualr wavelet transform    %
     END DO

  END SUBROUTINE  user_setup_pde

  !
  ! read variables from input file for this user case
  !
  SUBROUTINE  user_read_input()
    IMPLICIT NONE


!!$  ! examples of reading
!!$  !  call input_real ('Mcoeff', Mcoeff, 'stop', &
!!$  !     ' Mcoeff ! Mij = Mcoeff * |S>2eps| Sij>2eps - (|S|Sij )>2eps')
!!$
!!$
!!$  ! call input_integer ('mdl_filt_type_grid', mdl_filt_type_grid, 'stop', &
!!$       ' mdl_filt_type_grid ! dyn mdl grid filter (defined in make_mdl_filts() )')
!!$
!!$   call input_logical ('clip_Cs', clip_Cs, 'stop', &
!!$       ' clip_Cs ! clip Cs if true')

    test_interpolate = .FALSE.
    call input_logical ('debug_test_interpolation',test_interpolate,'default', &
         ' test database independent interpolation inside usercase')

   call input_integer ('BCtype', BCtype, 'stop',' BCtype: 0 - Dirichlet, 1 - Neuman')



  END SUBROUTINE  user_read_input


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



    REAL(pr) :: xp(nlocal,1:dim)

    !set variables by hand
    IF(dim == 1) THEN
       theta_loc(1:dim) = (/ -45.0_pr /)/1.8e2_pr*pi   !oriantation of axis for ellipsoid
       nu_loc(0:dim)    = (/ 0.01_pr , 0.04_pr   /)  ! scales for principal axis of ellipsiod
       x0_loc(1:dim)    = (/-0.4_pr  /)
       x1_loc(1:dim)    = (/ 0.1_pr  /)
    ELSE IF(dim == 2) THEN
       theta_loc(1:dim) = (/ -45.0_pr , -30.0_pr /)/1.8e2_pr*pi   !oriantation of axis for ellipsoid
       nu_loc(0:dim)    = (/ 0.01_pr , 0.04_pr  , 0.01_pr /)  ! scales for principal axis of ellipsiod
       x0_loc(1:dim)    = (/-0.4_pr , -0.6_pr /)
       x1_loc(1:dim)    = (/ 0.1_pr ,  0.15_pr /)
    ELSE
       theta_loc(1:dim) = (/ 45.0_pr , -45.0_pr , 30.0_pr /)/1.8e2_pr*pi   !oriantation of axis for ellipsoid
       nu_loc(0:dim)    = (/ 0.05_pr , 0.05_pr  , 0.02_pr , 0.5_pr /)  ! scales for principal axis of ellipsiod
       x0_loc(1:dim)    = (/ -0.5_pr , -0.5_pr  ,-0.5_pr /)
       x1_loc(1:dim)    = (/ 0.2_pr  , 0.15_pr  , 0.1_pr /)
    END IF
    ! set Initial Conditions
    IF( dim == 1) THEN
       xp(:,1) =  (x(:,1)-x1_loc(1))
    ELSE IF( dim == 2) THEN
       xp(:,1) =  (x(:,1)-x1_loc(1)) * COS(theta_loc(1))+ (x(:,2)-x1_loc(2)) * SIN(theta_loc(1))
       xp(:,2) = -(x(:,1)-x1_loc(1)) * SIN(theta_loc(1))+ (x(:,2)-x1_loc(2)) * COS(theta_loc(1))
    ELSE
       xp(:,1) = ( COS(theta_loc(3))*COS(theta_loc(2))*COS(theta_loc(1))-SIN(theta_loc(3))*SIN(theta_loc(1)))*(x(:,1)-x1_loc(1)) &
            + ( COS(theta_loc(3))*COS(theta_loc(2))*SIN(theta_loc(1))+SIN(theta_loc(3))*SIN(theta_loc(1)))*(x(:,2)-x1_loc(2)) &
            -   COS(theta_loc(3))*SIN(theta_loc(2))*(x(:,3)-x1_loc(3))
       xp(:,2) = (-SIN(theta_loc(3))*COS(theta_loc(2))*COS(theta_loc(1))-COS(theta_loc(3))*SIN(theta_loc(1)))*(x(:,1)-x1_loc(1)) &
            + (-SIN(theta_loc(3))*COS(theta_loc(2))*SIN(theta_loc(1))+COS(theta_loc(3))*COS(theta_loc(1)))*(x(:,2)-x1_loc(2)) &
            +   SIN(theta_loc(3))*SIN(theta_loc(2))*(x(:,3)-x1_loc(3))
       xp(:,3) =   SIN(theta_loc(2))*COS(theta_loc(1))*(x(:,1)-x1_loc(1)) &
            +   SIN(theta_loc(2))*SIN(theta_loc(1))*(x(:,2)-x1_loc(2)) &
            +   COS(theta_loc(2))*(x(:,3)-x1_loc(3))
    END IF

    IF( dim == 1 ) THEN
       u(:,1) = 1.0_pr + exp(-0.5_pr*(x(:,1)-x0_loc(1))**2/nu_loc(0))&
            +exp(-0.5_pr*xp(:,1)**2/nu_loc(1))
    ELSE IF( dim == 2 ) THEN
       u(:,1) = 1.0_pr + exp(-0.5_pr*((x(:,1)-x0_loc(1))**2+(x(:,2)-x0_loc(2))**2)/nu_loc(0)) &
            +exp(-0.5_pr*(xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2)))
    ELSE IF( dim == 3 ) THEN
       u(:,1) = 1.0_pr +exp(-0.5_pr*((x(:,1)-x0_loc(1))**2+(x(:,2)-x0_loc(2))**2+  (x(:,3)-x0_loc(3))**2)/nu_loc(0))&
            +exp(-0.5_pr*(xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2)+xp(:,3)**2/nu_loc(3)))
    END IF

    !WRITE (*, '("in user_exact_soln min/max U:", E12.5,X,E12.5)')  MINVAL(u), MAXVAL(u)

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    INTEGER  , INTENT (INOUT) :: iter ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal,ne_local) :: f, f_ex
    REAL (pr), DIMENSION (nlocal,dim) :: x_loc
    REAL (pr), INTENT (IN)   :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    REAL(pr) :: xp(nlocal,1:dim)
    REAL (pr), DIMENSION(ne_local) :: scl_u

    INTEGER :: i, nb, idim !TEST
    INTEGER, DIMENSION(ne_local) :: clip

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

!!$    INTEGER :: seed(2)
!!$    seed(1)=123456789; seed(2)=987654321
!!$    RETURN

    clip = 0.0_pr  !REAL(1-MIN(1,BCtype),pr) !BCtype !no clipping for Dirichlet BC
    scl_u = 1.0_pr
    !
    ! Set Mean flow
    !
    Umn = 0.0_pr

    x_loc = user_mapping(x, nlocal, t_local)

    !set variables by hand
    IF(dim == 1) THEN
       theta_loc(1:dim) = (/ -45.0_pr /)/1.8e2_pr*pi   !oriantation of axis for ellipsoid
       nu_loc(0:dim)    = (/ 0.01_pr , 0.04_pr   /)  ! scales for principal axis of ellipsiod
       x0_loc(1:dim)    = (/-0.4_pr  /)
       x1_loc(1:dim)    = (/ 0.1_pr  /)
    ELSE IF(dim == 2) THEN
       theta_loc(1:dim) = (/ -45.0_pr , -30.0_pr /)/1.8e2_pr*pi   !oriantation of axis for ellipsoid
       nu_loc(0:dim)    = (/ 0.01_pr , 0.04_pr  , 0.01_pr /)  ! scales for principal axis of ellipsiod
       x0_loc(1:dim)    = (/-0.5_pr , -0.4_pr /)
       x1_loc(1:dim)    = (/ 0.35_pr ,  0.35_pr /)
    ELSE
       theta_loc(1:dim) = (/ 45.0_pr , -45.0_pr , 30.0_pr /)/1.8e2_pr*pi   !oriantation of axis for ellipsoid
       nu_loc(0:dim)    = (/ 0.05_pr , 0.05_pr  , 0.02_pr , 0.5_pr /)  ! scales for principal axis of ellipsiod
       x0_loc(1:dim)    = (/ -0.5_pr , -0.5_pr  ,-0.5_pr /)
       x1_loc(1:dim)    = (/ 0.2_pr  , 0.15_pr  , 0.1_pr /)
    END IF

    ! set Initial Conditions
    IF( dim == 1) THEN
       xp(:,1) =  (x_loc(:,1)-x1_loc(1))
    ELSE IF( dim == 2) THEN
       xp(:,1) =  (x_loc(:,1)-x1_loc(1)) * COS(theta_loc(1))+ (x_loc(:,2)-x1_loc(2)) * SIN(theta_loc(1))
       xp(:,2) = -(x_loc(:,1)-x1_loc(1)) * SIN(theta_loc(1))+ (x_loc(:,2)-x1_loc(2)) * COS(theta_loc(1))
    ELSE IF( dim == 3) THEN
       xp(:,1) = ( COS(theta_loc(3))*COS(theta_loc(2))*COS(theta_loc(1))-SIN(theta_loc(3))*SIN(theta_loc(1)))*(x_loc(:,1)-x1_loc(1)) &
            + ( COS(theta_loc(3))*COS(theta_loc(2))*SIN(theta_loc(1))+SIN(theta_loc(3))*SIN(theta_loc(1)))*(x_loc(:,2)-x1_loc(2)) &
            -   COS(theta_loc(3))*SIN(theta_loc(2))*(x_loc(:,3)-x1_loc(3))
       xp(:,2) = (-SIN(theta_loc(3))*COS(theta_loc(2))*COS(theta_loc(1))-COS(theta_loc(3))*SIN(theta_loc(1)))*(x_loc(:,1)-x1_loc(1)) &
            + (-SIN(theta_loc(3))*COS(theta_loc(2))*SIN(theta_loc(1))+COS(theta_loc(3))*COS(theta_loc(1)))*(x_loc(:,2)-x1_loc(2)) &
            +   SIN(theta_loc(3))*SIN(theta_loc(2))*(x_loc(:,3)-x1_loc(3))
       xp(:,3) =   SIN(theta_loc(2))*COS(theta_loc(1))*(x_loc(:,1)-x1_loc(1)) &
            +   SIN(theta_loc(2))*SIN(theta_loc(1))*(x_loc(:,2)-x1_loc(2)) &
            +   COS(theta_loc(2))*(x_loc(:,3)-x1_loc(3))
    END IF

    !---------- internal forcing -------------------
    IF( dim == 1 ) THEN
       f(:,n_var_scalar) = ((x_loc(:,1)-x0_loc(1))**2/nu_loc(0)**2-1.0_pr/nu_loc(0) ) &
            * exp(-0.5_pr*(x_loc(:,1)-x0_loc(1))**2/nu_loc(0) )&
            + (xp(:,1)**2/nu_loc(1)**2-1.0_pr/nu_loc(1)) &
            * exp(-0.5_pr*xp(:,1)**2/nu_loc(1) )
    ELSE IF (dim == 2 ) THEN
       f(:,n_var_scalar) =0.0_pr * ((x_loc(:,1)-x0_loc(1))**2/nu_loc(0)**2+(x_loc(:,2)-x0_loc(2))**2/nu_loc(0)**2-2.0_pr/nu_loc(0) ) &
            * exp(-0.5_pr*((x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2)/nu_loc(0) )&
            + (xp(:,1)**2/nu_loc(1)**2+xp(:,2)**2/nu_loc(2)**2-1.0_pr/nu_loc(1)-1.0_pr/nu_loc(2)) &
            * exp(-0.5_pr*( xp(:,1)**2/nu_loc(1) + xp(:,2)**2/nu_loc(2) ) )
    ELSE IF (dim == 3 ) THEN
       f(:,n_var_scalar) = ((x_loc(:,1)-x0_loc(1))**2/nu_loc(0)**2+(x_loc(:,2)-x0_loc(2))**2/nu_loc(0)**2+(x_loc(:,3)-x0_loc(3))**2/nu_loc(0)**2-3.0_pr/nu_loc(0) ) &
            * exp(-0.5_pr*((x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2+  (x_loc(:,3)-x0_loc(3))**2)/nu_loc(0)) &
            + (xp(:,1)**2/nu_loc(1)**2+xp(:,2)**2/nu_loc(2)**2+xp(:,3)**2/nu_loc(3)**2-1.0_pr/nu_loc(1)-1.0_pr/nu_loc(2)-1.0_pr/nu_loc(3) ) &
            * exp(-0.5_pr*( xp(:,1)**2/nu_loc(1) + xp(:,2)**2/nu_loc(2)  + xp(:,3)**2/nu_loc(3)) )
    END IF
    !--------- exact --------------------
    IF( dim == 1 ) THEN
       f_ex(:,n_var_scalar) =  REAL(1-MIN(1,BCtype),pr)*( 1.0_pr + exp(-0.5_pr* (x_loc(:,1)-x0_loc(1))**2/nu_loc(0) ) &
               + exp(-0.5_pr*xp(:,1)**2/nu_loc(1) ) )
    ELSE IF( dim == 2 ) THEN
       f_ex(:,n_var_scalar) =  REAL(1-MIN(1,BCtype),pr)*( 1.0_pr + exp(-0.5_pr*( (x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2 )/nu_loc(0) ) &
               + exp(-0.5_pr*( xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2) ) ) )
    ELSE IF( dim == 3 ) THEN
       f_ex(:,n_var_scalar) =  REAL(1-MIN(1,BCtype),pr)*( 1.0_pr + exp(-0.5_pr*( (x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2+ (x_loc(:,3)-x0_loc(3))**2 )/nu_loc(0) ) &
            + exp(-0.5_pr*( xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2)+xp(:,3)**2/nu_loc(3) ) ) )
    END IF

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
          IF(nloc > 0 ) THEN ! 2-D & 3-D cases
             !BCtype = 0 - Dirichlet BC, BCtype = 1 - Neuman BC
             IF( face(1) == 1 .OR. ABS(face(2)) == 1 ) THEN
                f(iloc(1:nloc),n_var_scalar) = f_ex(iloc(1:nloc),n_var_scalar)
             ELSE IF( face(1) == -1 ) THEN
                IF(BCtype == 0) THEN
                   f(iloc(1:nloc),n_var_scalar) = f_ex(iloc(1:nloc),n_var_scalar)
                ELSE IF(BCtype ==1) THEN
                   f(iloc(1:nloc),n_var_scalar) = 0.0_pr
                ELSE IF(BCtype ==2) THEN
                   f(iloc(1:nloc),n_var_scalar) = 0.0_pr
                END IF
             ELSE IF( ABS(face(3)) == 1) THEN
                   f(iloc(1:nloc),n_var_scalar) = f_ex(iloc(1:nloc),n_var_scalar)
             END IF
          END IF
       END IF
    END DO

    CALL Linsolve (u(:,1:ne_local), f(:,1:ne_local) , tol2, nlocal, 1, clip, Laplace, Laplace_diag, SCL=scl_u)  !

!!$    IF( dim == 1 ) THEN
!!$       u(:,1) = 1.0_pr + exp(-0.5_pr*(x_loc(:,1)-x0_loc(1))**2/nu_loc(0))&
!!$            +exp(-0.5_pr*xp(:,1)**2/nu_loc(1))
!!$    ELSE IF( dim == 2 ) THEN
!!$       u(:,1) = 1.0_pr + exp(-0.5_pr*((x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2)/nu_loc(0)) &
!!$            +exp(-0.5_pr*(xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2)))
!!$    ELSE IF( dim == 3 ) THEN
!!$       u(:,1) = 1.0_pr +exp(-0.5_pr*((x_loc(:,1)-x0_loc(1))**2+(x_loc(:,2)-x0_loc(2))**2+  (x_loc(:,3)-x0_loc(3))**2)/nu_loc(0))&
!!$            +exp(-0.5_pr*(xp(:,1)**2/nu_loc(1)+xp(:,2)**2/nu_loc(2)+xp(:,3)**2/nu_loc(3)))
!!$    END IF
!!$    PRINT *, '-----------------------------------------------------------'
!!$    PRINT *, '-- WARNING: Linsolve NOT USED in user_initial_conditions --'
!!$    PRINT *, '-----------------------------------------------------------'
!!$    u = 0.0_pr
!!$    CALL RANDOM_SEED(PUT=seed)
!!$    DO i=1,nlocal
!!$       CALL RANDOM_NUMBER(u(i,ne_local))
!!$       IF (u(i,ne_local).GT.0.9) THEN
!!$          !PRINT *, 'U===',u(i,ne_local)
!!$          u(i,ne_local) = 100*(u(i,1)-0.5_pr)
!!$       END IF
!!$    END DO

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

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    !
    ! There are periodic BC conditions
    !

  END SUBROUTINE user_algebraic_BC_diag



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

  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    !------------ not used in this case

  END SUBROUTINE user_project

  !==================================================================
!!$  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
!!$    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
!!$    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace
!!$
!!$    INTEGER :: i, ii, ie, meth1, meth2, idim, shift
!!$    REAL (pr), DIMENSION (ne_local, nlocal, dim) :: du
!!$    REAL (pr), DIMENSION (MAX(ne_local,dim), nlocal, dim)      :: d2u
!!$    REAL (pr), DIMENSION (MAX(ne_local,dim), nlocal, dim)      :: du_dummy ! passed when only calculating 1st derivative.
!!$    INTEGER :: face_type, nloc
!!$    INTEGER, DIMENSION(0:dim) :: i_p_face
!!$    INTEGER, DIMENSION(dim) :: face
!!$    INTEGER, DIMENSION(nwlt) :: iloc
!!$
!!$    meth1 = meth + 2
!!$    meth2 = meth + 4
!!$    !
!!$    ! Find 2nd deriviative of u.
!!$    !
!!$    CALL c_diff_fast (u, du, d2u(1:ne_local, 1:nlocal, 1:dim), jlev, nlocal, meth, 01, ne_local, 1, ne_local)
!!$    !PRINT *,'Laplace du', MINVAL(du), MAXVAL(du)
!!$
!!$    DO ie = 1, ne_local
!!$       shift = nlocal*(ie-1)
!!$       !--- Internal points
!!$       idim = 1
!!$       Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = d2u( ie ,1:Nwlt_lev(jlev,0),idim)
!!$       DO idim = 2,dim
!!$          Laplace(shift+1:shift+Nwlt_lev(jlev,0)) = Laplace(shift+1:SHIFT+Nwlt_lev(jlev,0)) + &
!!$               d2u(ie ,1:Nwlt_lev(jlev,0),idim)
!!$       END DO
!!$       !--Boundary points
!!$       i_p_face(0) = 1
!!$       DO i=1,dim
!!$          i_p_face(i) = i_p_face(i-1)*3
!!$       END DO
!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
!!$             IF(nloc > 0 ) THEN
!!$                IF( face(1) == -1  ) THEN                                 ! Xmin face, entire face
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$                ELSE IF( face(1) == 1 ) THEN                              ! Xmax face, entire face
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)    !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN  ! Zmin face, no edges no cornres
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN   ! Zmax face, no edges no cornres
!!$                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))    !Dirichlet conditions
!!$!!!$                Laplace(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    !Neuman conditions
!!$                END IF
!!$             END IF
!!$          END IF
!!$       END DO
!!$    END DO
!!$  END FUNCTION Laplace
!!$
!!$  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
!!$    IMPLICIT NONE
!!$    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
!!$    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag
!!$
!!$    INTEGER :: i, ii, ie, meth1, meth2, shift
!!$    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
!!$    INTEGER :: face_type, nloc
!!$    INTEGER, DIMENSION(0:dim) :: i_p_face
!!$    INTEGER, DIMENSION(dim) :: face
!!$    INTEGER, DIMENSION(nwlt) :: iloc
!!$
!!$    meth1 = meth + 2
!!$    meth2 = meth + 4
!!$
!!$    !PRINT *,'IN Laplace_diag, ne_local = ', ne_local
!!$
!!$    DO ie = 1, ne_local
!!$       shift = nlocal*(ie-1)
!!$       CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, 11)
!!$
!!$       Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),1) + d2u(1:Nwlt_lev(jlev,0),2)
!!$       IF (dim==3) Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
!!$            Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0))+d2u(1:Nwlt_lev(jlev,0),3)
!!$
!!$       !--Boundary points
!!$       i_p_face(0) = 1
!!$       DO i=1,dim
!!$          i_p_face(i) = i_p_face(i-1)*3
!!$       END DO
!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
!!$             IF(nloc > 0 ) THEN ! 3-D case only
!!$                IF( face(1) == -1  ) THEN                                    ! Xmin face, entire face
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$                ELSE IF( face(1) == 1 ) THEN                                 ! Xmax face, entire face
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN                 ! Ymin face, edges || to X only, no corners
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
!!$                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN                  ! Ymax face, edges || to X only, no corners
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN     ! Zmin face, no edges no cornres
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)  !Neuman conditions
!!$                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN      ! Zmax face, no edges no cornres
!!$                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!$!!!$                Laplace_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),3)  !Neuman conditions
!!$                END IF
!!$             END IF
!!$          END IF
!!$       END DO
!!$    END DO
!!$
!!$  END FUNCTION Laplace_diag
!!$
!!$!==================================================================
!!$

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim, jdim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u, du_comp, d2u_comp
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    REAL (pr), DIMENSION (nlocal,dim) :: norm

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    divgrad = .TRUE.
    meth1 = meth + BIASING_BACKWARD
    meth2 = meth + BIASING_FORWARD

    norm = 0.0_pr
    norm(:,1) = COS(PI*x(1:nlocal,2))
    norm(:,2) = SIN(PI*x(1:nlocal,2))

!!$    du = 0.0_pr
!!$    d2u = 0.0_pr

    IF(divgrad) THEN  !-------------- div(grad) option
       !
       ! Find 1st deriviative of u.
       !
       CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
       !
       ! Find 2nd deriviative of u.  d( du )
       !
       d2u_divgrad = 0.0_pr
       CALL c_diff_fast(du, d2u_divgrad, du_dummy, jlev, nlocal, meth2, 10, ne_local*dim, 1, ne_local*dim )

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

       !definition of the normal vector
    ELSE ! simple Laplacial option
       !
       ! Find 2nd deriviative of u.
       !
!!$       CALL c_diff_fast (x(:,2)**2, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)
!!$       PRINT *,'Laplace ', MINVAL(ABS(d2u(1,:,2))), MAXVAL(ABS(d2u(1,:,2))), SQRT(SUM(ABS(d2u(1,:,2))*ABS(d2u(1,:,2))))!TESTDG
!!$       PAUSE

       CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)
    END IF
    DO ie = 1, ne_local
       shift=(ie-1)*nlocal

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

       IF(BCtype > 0) CALL c_diff_fast (u, du_comp, d2u_comp, jlev, nlocal, meth, 11, ne_local, 1, ne_local, FORCE_RECTILINEAR=.TRUE.)
!!$       PRINT *,'Laplace: ', MINVAL(ABS(Laplace)), MAXVAL(ABS(Laplace))
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                !BCtype = 0 - Dirichlet BC, BCtype = 1 - Neuman BC
                IF( face(1) == 1 .OR. ABS(face(2)) == 1 ) THEN
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                ELSE IF( face(1) == -1 .OR. ABS(face(2)) == 1) THEN
                   IF(BCtype == 0) THEN
                      Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                   ELSE IF(BCtype ==1) THEN
!!$                      Laplace(shift+iloc(1:nloc)) = face(1)*(COS(PI*x(iloc(1:nloc),2))*du(ie,iloc(1:nloc),1)+SIN(PI*x(iloc(1:nloc),2))*du(ie,iloc(1:nloc),2))
                      Laplace(shift+iloc(1:nloc)) = face(1)*du_comp(ie,iloc(1:nloc),1)
                   ELSE IF(BCtype ==2) THEN
                      Laplace(shift+iloc(1:nloc)) = SUM(d2u_comp(ie,iloc(1:nloc),2:dim),DIM=2)
                   END IF
                ELSE IF( ABS(face(3)) == 1) THEN
                   Laplace(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))
                END IF
             END IF
          END IF
       END DO
    END DO
!!$    PRINT *,'Laplace_BC: ', MINVAL(ABS(Laplace)), MAXVAL(ABS(Laplace))

!!$    Laplace = 0.0_pr

  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (1:nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim, jdim
    REAL (pr), DIMENSION (nlocal,dim) :: du_meth1, d2u, du_meth2, du_comp, d2u_comp
    REAL (pr), DIMENSION (nlocal,dim) :: norm

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + BIASING_BACKWARD
    meth2 = meth + BIASING_FORWARD

    norm = 0.0_pr
    norm(:,1) = COS(PI*x(1:nlocal,2))
    norm(:,2) = SIN(PI*x(1:nlocal,2))

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       IF(divgrad) THEN  !-------------- div(grad) option
          CALL c_diff_diag ( du_meth2, d2u, jlev, nlocal, meth2, meth1, 10)
          CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth1, meth2, -11)
       ELSE
          !ERROR while entering the subroutine'
          CALL c_diff_diag ( du_meth1, d2u, jlev, nlocal, meth, meth, 11)
       END IF

       Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = d2u(1:Nwlt_lev(jlev,0),1)
       DO i=2,dim
          Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) = &
               Laplace_diag(shift+1:shift+Nwlt_lev(jlev,0)) + d2u(1:Nwlt_lev(jlev,0),i)
       END DO


       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO

       IF(BCtype > 0) CALL c_diff_diag ( du_comp, d2u_comp, jlev, nlocal, meth, meth, 11, FORCE_RECTILINEAR=.TRUE.)

       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points

             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)

             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( face(1) == 1 .OR. ABS(face(2)) == 1 ) THEN                                    ! Xmin face, entire face
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
                ELSE IF( face(1) == -1 ) THEN                                 ! Xmax face, entire face
                   IF(BCtype == 0) THEN
                      Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
                   ELSE IF(BCtype ==1) THEN
!!$                      Laplace_diag(shift+iloc(1:nloc)) = face(1)*(COS(PI*x(iloc(1:nloc),2))*du_meth1(iloc(1:nloc),1)+SIN(PI*x(iloc(1:nloc),2))*du_meth1(iloc(1:nloc),2))
                      Laplace_diag(shift+iloc(1:nloc)) = face(1)*du_comp(iloc(1:nloc),1)
                   ELSE IF(BCtype ==2) THEN
                      Laplace_diag(shift+iloc(1:nloc)) = SUM(d2u_comp(iloc(1:nloc),2:dim),DIM=2)
                   END IF
                ELSE IF( ABS(face(3)) == 1) THEN
                   Laplace_diag(shift+iloc(1:nloc)) = 1.0_pr
                END IF
             END IF
          END IF
       END DO

    END DO


!!$    PRINT *, 'Laplace_diag internal:', MINVAL(ABS(Laplace_diag(1:Nwlt_lev(jlev,0)))), MAXVAL(ABS(Laplace_diag(1:Nwlt_lev(jlev,0))))
!!$    PRINT *, 'Laplace_diag all:     ', MINVAL(ABS(Laplace_diag)), MAXVAL(ABS(Laplace_diag))

  END FUNCTION Laplace_diag

  FUNCTION user_rhs (u_integrated,p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie, shift
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)    :: dp

    dp = grad (p, ng, j_lev, meth+2)

    CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, 1, 11, ne, 1, ne)

    !--Form right hand side of Navier-Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng
          !CALL c_diff_fast(u_integrated(shift+1:shift+ng), du, d2u, j_lev, ng, 1, 11, 1, 1, 1)
          user_rhs(shift+1:shift+ng) = - (u_integrated(:,2)+Umn(1))*du(ie,:,1) - &
               (u_integrated(:,2)+Umn(2))*du(ie,:,2) + nu*SUM(d2u(ie,:,:),2) - dp(:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng
          !CALL c_diff_fast(u_integrated(shift+1:shift+ng), du, d2u, j_lev, nwlt, 1, 11, 1, 1, 1)
          user_rhs(shift+1:shift+ng) = - (u_integrated(:,1)+Umn(1))*du(ie,:,1) - (u_integrated(:,2)+Umn(2))*du(ie,:,2) - &
               (u_integrated(:,3)+Umn(3))*du(ie,:,3) &
               + nu*SUM(d2u(ie,:,:),2) - dp(:,ie)
       END DO
    END IF

    !--Set operator on boundaries
    IF( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) ) &
         CALL user_algebraic_BC_rhs (user_rhs, ne, ng, j_lev)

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

    IF ( TYPE_DB .NE. DB_TYPE_LINES )THEN
       ! find 1st and 2nd deriviative of u and
       CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 11, ne , 1, ne )

       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast(u_prev_timestep_loc, du(ne+1:2*ne,:,:), du_dummy(1:ne,:,:), j_lev, ng, meth, 10, ne , 1, ne )

    ELSE !db_lines

       ! Load u and u_prev_timestep in to db
       ! update the db from u
       ! u(:, mn_var:mx_var) -> db%u(db_offset:mx_var-mn_var+1)
       ! db_offset = 1
       CALL update_db_from_u(  u       , ng ,ne  , 1, ne, 1  ) !Load u
       CALL update_db_from_u(  u_prev_timestep_loc , ng ,ne  , 1, ne, ne+1  ) !Load u_prev_timestep_loc offset in db by ne+1

       ! find 1st and 2nd deriviative of u and
       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast_db(du, d2u, j_lev, ng, meth, 11, 2*ne,&
            1,   &  ! MIN(mn_varD,mn_varD2)
            2*ne,&  ! MAX(mx_varD,mx_varD2)
            1,   &  ! mn_varD  :   min variable in db that we are doing the 1st derivatives for.
            2*ne,&  ! mn_varD  :   max variable in db that we are doing the 1st derivatives for.
            1 ,  &  ! mn_varD2 :   min variable in db that we are doing the 2nd derivatives for.
            dim   )  ! mn_varD2 :   max variable in db that we are doing the 2nd derivatives for.


    END IF
    !CALL c_diff_fast_db(du_b, du_b, j_lev, ng, meth, 10, ne, 1, ne) !find 1st derivative u_b

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng

          !CALL c_diff_fast(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = - (u_prev_timestep_loc(:,1)+Umn(1))*du(ie,:,1) - &
               (u_prev_timestep_loc(:,2)+Umn(2))*du(ie,:,2) + &
               nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng

          !CALL c_diff_fast(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = - (u_prev_timestep_loc(:,1)+Umn(1))*du(ie,:,1) - &
               (u_prev_timestep_loc(:,2)+Umn(2))*du(ie,:,2) &
               - (u_prev_timestep_loc(:,3)+Umn(3))*du(ie,:,3) + nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) &
               - u(:,3)*du(ne+ie,:,3)
       END DO
    END IF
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
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.

    CALL c_diff_fast(u_prev_timestep, du_prev_timestep, du_dummy, j_lev, ng, meth, 10, ne, 1, ne)

    !
    ! does not rely on u so we can call it once here
    !
    shift = 0 !tmp
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 11)

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift=(ie-1)*ng

          !CALL c_diff_diag(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift+1:shift+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
               (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - du_prev_timestep(ie,:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift=(ie-1)*ng
          !PRINT *,'CAlling c_diff_diag from user_Drhs_diag()'
          !CALL c_diff_diag(u(shift+1:shift+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift+1:shift+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
               (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) - &
               (u_prev_timestep(2*ng+1:3*ng)+Umn(3))*du(:,3) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift+1:shift+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - du_prev_timestep(ie,:,ie)
       END DO
    END IF
  END FUNCTION user_Drhs_diag


  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
  END FUNCTION user_chi


  FUNCTION user_mapping ( xlocal, nlocal, t_local )
    USE curvilinear
    USE wlt_vars!, ONLY: dim
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal,dim), INTENT(IN) :: xlocal
    REAL (pr), DIMENSION (nlocal,dim) :: user_mapping, xh
    REAL (pr), DIMENSION (nlocal) :: RR, theta, CSN, SN, scale_factor
    REAL (pr) :: R1, R2
    REAL (pr) :: a = -0.5_pr                ! MUST BE -1 < a < 3
    CHARACTER (LEN=32) :: mapping_type
    REAL (pr) :: AA, BB, Xc
    INTEGER :: idim

    user_mapping(:,1:dim) = xlocal(:,1:dim)

!!$    mapping_type = ' rectangular '
    mapping_type = ' disk '
!!$    mapping_type = ' square '
!!$    mapping_type = ' ellipse '

    IF( ANY(transform_dir(1:dim)>0) ) THEN

       IF(TRIM(ADJUSTL(mapping_type)) == TRIM(ADJUSTL('rectangular'))) THEN
          DO idim = 1,dim
             user_mapping(:,idim) =  -1.0_pr+2.0_pr*(xlocal(:,idim)-xyzlimits(1,idim))/(xyzlimits(2,idim)-xyzlimits(1,idim))
          END DO

       ELSE IF(TRIM(ADJUSTL(mapping_type)) == TRIM(ADJUSTL('disk'))) THEN
          PI = 2.0_pr*ASIN(1.0_pr)

          R1 = xyzlimits(1,1)
          R2 = xyzlimits(2,1)
          RR(:) = (xlocal(:,1)-R1)/(R2-R1)          ! 0 <= RR <= 1

          user_mapping(:,1) =  COS(PI*xlocal(:,2)) * R1 * exp( ( (1.0_pr+a)*RR(:) - 2.0_pr*a*RR(:)**2 + a*RR(:)**3) * log(R2/R1) )
          user_mapping(:,2) =  SIN(PI*xlocal(:,2)) * R1 * exp( ( (1.0_pr+a)*RR(:) - 2.0_pr*a*RR(:)**2 + a*RR(:)**3) * log(R2/R1) )

       ELSE IF(TRIM(ADJUSTL(mapping_type)) == TRIM(ADJUSTL('square'))) THEN

          PI = 2.0_pr*ASIN(1.0_pr)
          BB = 5.0_pr
          AA = 0.5_pr/BB*LOG((1.0_pr+EXP(BB))/(1.0_pr+EXP(-BB)))
          theta =  PI*(0.25_pr+0.5_pr*(INT((4.0_pr+xlocal(:,2)-0.25_pr)/0.5_pr)-8)+0.25_pr*(1.0_pr+SINH(BB*(2.0_pr*MOD(4.0_pr+xlocal(:,2)-0.25_pr,0.5_pr)-AA))/SINH(BB*AA)))

!!$       user_mapping(:,1) =  xlocal(:,1)*COS(PI*xlocal(:,2))
!!$       user_mapping(:,2) =  xlocal(:,1)*SIN(PI*xlocal(:,2))

          R1 = xyzlimits(1,1)
          R2 = xyzlimits(2,1)
          RR(:) = (xlocal(:,1)-R1)/(R2-R1)          ! 0 <= RR <= 1

          user_mapping(:,1) =  COS(theta) * (1.0_pr-RR+RR/MAX(ABS(COS(theta)),ABS(SIN(theta)))) * R1 * exp( ( (1.0_pr+a)*RR(:) - 2.0_pr*a*RR(:)**2 + a*RR(:)**3) * log(R2/R1) )
          user_mapping(:,2) =  SIN(theta) * (1.0_pr-RR+RR/MAX(ABS(COS(theta)),ABS(SIN(theta)))) * R1 * exp( ( (1.0_pr+a)*RR(:) - 2.0_pr*a*RR(:)**2 + a*RR(:)**3) * log(R2/R1) )

       ELSE IF(TRIM(ADJUSTL(mapping_type)) == TRIM(ADJUSTL('ellipse'))) THEN

          PI = 2.0_pr*ASIN(1.0_pr)
          R1 = xyzlimits(1,1)
          R2 = xyzlimits(2,1)
          RR(:) = (xlocal(:,1)-R1)/(R2-R1)          ! 0 <= RR <= 1
          BB = 4.0_pr
          AA = 0.5_pr/BB*LOG((1.0_pr+EXP(BB))/(1.0_pr+EXP(-BB)))
          theta =  PI*SINH(BB*(0.5_pr*(xlocal(:,2)+1.0_pr)-AA))/SINH(BB*AA)
          CSN = COS(theta)
          SN  = SIN(theta)
          XC = 2.0_pr*R1
          AA = 3.0_pr*R1
          BB = 1.25_pr*R1
          scale_factor = (Xc*CSN+SQRT((AA*CSN)**2+(AA**2-XC**2)*(AA/BB*SN)**2))/(CSN**2+(AA*SN/BB)**2)/R1


          user_mapping(:,1) =  CSN * (1.0_pr-RR+RR*scale_factor) * R1 * exp( ( (1.0_pr+a)*RR(:) - 2.0_pr*a*RR(:)**2 + a*RR(:)**3) * log(R2/R1) )
          user_mapping(:,2) =   SN * (1.0_pr-RR+RR*scale_factor) * R1 * exp( ( (1.0_pr+a)*RR(:) - 2.0_pr*a*RR(:)**2 + a*RR(:)**3) * log(R2/R1) )

       END IF

    END IF

  END FUNCTION user_mapping

  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER , INTENT (IN) :: j_mn
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u

    ! debug: test database independent interpolation
    IF (test_interpolate) CALL user_interpolate (u)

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
    !
!!$    IF (flag == 1 .AND. t  > twrite ) THEN
!!$       CALL cal_vort (u(:,1:dim), u(:,n_var_vorticity:n_var_vorticity+3-MOD(dim,3)-1), nwlt)
!!$    END IF
!!$    PRINT * ,'Calc Vort '

!!$    u(:,2:dim+1) = x(:,1:dim)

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
       DO j=1, n_var
          DO i=1,x_size
             ixyz(1:dim) = INT( (points(1:dim,i)-xx(0,1:dim))/(xx(nxyz(j),j) - xx(0,j))*nxyz(1:dim) )
             CALL DB_get_proc_by_coordinates (ixyz, j_lev, cproc)
             IF (cproc.EQ.par_rank) &
                  WRITE (iunit,'(2(E12.5,1X))') points(1,i), res(j,i)
          END DO
          WRITE (iunit,'("&")')
       END DO
    END DO
    set_counter = set_counter + 1


    ! close XMGR file
    CLOSE (iunit)
    WRITE (*, '("   DEBUG: 0,1,3 order interpolation sets written ",I5," times")') set_counter
    DO interpolation_order = 0,2
       WRITE (*, '("CALL interpolate (USING CPU_TIME) = ", es12.5)') t1(interpolation_order) - t0(interpolation_order)
    END DO
    !PAUSE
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

  SUBROUTINE  user_post_process
    IMPLICIT NONE

  END SUBROUTINE user_post_process


  ! FUNCTION user_sound_speed (u, neq, nwlt)
  !   IMPLICIT NONE
  !   INTEGER, INTENT(IN) :: nwlt, neq
  !   REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
  !   REAL (pr), DIMENSION (nwlt) :: user_sound_speed
  !
  !   !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
  !   !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure
  !   user_sound_speed = 0.0_pr
  !
  ! END FUNCTION user_sound_speed

  ! Here is the model parameters
    FUNCTION user_sound_speed (ulocal, ne_local,nlocal,use_default)
      IMPLICIT NONE
      INTEGER, INTENT(IN)                    :: nlocal, ne_local
      REAL (pr), DIMENSION (nlocal,ne_local), INTENT (IN)    :: ulocal
      REAL (pr), DIMENSION(nlocal) :: user_sound_speed
      LOGICAL, INTENT(INOUT),OPTIONAL:: use_default
      use_default=.TRUE.

      user_sound_speed = 1.0_pr
    END FUNCTION user_sound_speed

    FUNCTION user_pressure (use_default,props, VelT, AllY, ulocal, nlocal, ne_local, nspec )
     IMPLICIT NONE
     INTEGER, INTENT(IN) :: nlocal, ne_local, nspec
     REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: ulocal
     REAL (pr), DIMENSION (nlocal,dim+1) :: VelT
     REAL (pr), DIMENSION (nlocal,Nspec) :: AllY
     REAL (pr), DIMENSION (nlocal) :: user_pressure,sound
     REAL (pr), DIMENSION (nlocal) :: props !cp,cv
     LOGICAL, INTENT(INOUT) :: use_default
     use_default=.TRUE.

     user_pressure = 1.0_pr
    END FUNCTION user_pressure

    FUNCTION user_pressure_drhs (use_default,props, props_prev, VelT, VelT_prev, YAll, YAll_prev, ulocal, ulocal_prev, nlocal, ne_local, nspec)
     IMPLICIT NONE
     INTEGER, INTENT(IN) :: nlocal, ne_local, nspec
     REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: ulocal,ulocal_prev
     REAL (pr), DIMENSION (nlocal) :: user_pressure_drhs
     REAL (pr), DIMENSION (nlocal) :: props,props_prev
     REAL (pr), DIMENSION (nlocal,dim+1) :: VelT, VelT_prev
     REAL (pr), DIMENSION (nlocal,Nspec) :: YAll, YAll_prev
     LOGICAL, INTENT(INOUT)  :: use_default
     use_default=.TRUE.

     user_pressure_drhs = 0.0_pr
    END FUNCTION user_pressure_drhs

END MODULE user_case
