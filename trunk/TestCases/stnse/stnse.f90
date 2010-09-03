!#define SOLVE
MODULE user_case
!
! Case MG_FAS_AWCM
  USE PRECISION
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
  USE nonlinear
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
!  use default_mod
  implicit none
  
  integer, parameter, private :: CENTRAL_LOW = 0
  integer, parameter, private :: CENTRAL_HIGH = 1
  integer, parameter, private :: BACKWARD_LOW = 2
  integer, parameter, private :: BACKWARD_HIGH = 3
  integer, parameter, private :: FORWARD_LOW = 4
  integer, parameter, private :: FORWARD_HIGH = 5

  ! Defant's model parameters
  real(pr), private :: kxyz(1:3) ! omega,kx,0
  ! Defant's model parameters

  real (pr), private :: peta!=0.0e0_pr

  !Switch between Neumann or Dirichlet BC
  logical, parameter, private :: NEUMANN = .FALSE.
  logical, parameter, private :: DIRICHLET = .TRUE.
  ! Point-wise residual on the boundary is larger than that on internal points
  ! This is true for both BC. Global L2 error seems OK even with Neuman BC.
  !
  ! read SOLVER from input file to switch solver.
  ! FAS, JFNK, NJACOBI, LINSOLVE
  character(len=64), private ::SOLVER, IC_METHOD
  !
  ! case specific variables
  !
  INTEGER n_var_vorticity ! start of vorticity in u array
  INTEGER n_var_pressure  ! start of pressure in u array
  integer, private :: n_var_u, n_var_v, n_var_w, n_var_C

  
  ! local variables
  !
  Real (pr), dimension(:), allocatable :: ReInv, sigma, corf
  REAL(pr), private  :: nu, tt0, tt1
  REAL(pr), private  :: theta_loc(1:3)   !oriantation of axis for ellipsoid 
  REAL(pr), private  :: nu_loc(0:3)      ! scales for principal axis of ellipsiod
  REAL(pr), private  :: x1_loc(1:3), x0_loc(1:2)
  REAL(pr),dimension(:,:), allocatable, private :: xp
  integer, private      :: io_statas
  logical, private      :: check_residue

  integer, dimension(:), allocatable, private   :: shift

  REAL(pr), PARAMETER, private :: aa = 0.0_pr
  LOGICAL, private :: divgrad
  real(pr), private                   :: betta != 0.02_pr
  integer,  parameter, private :: kk    = 1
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
    LOGICAL :: do_verb
    INTEGER :: i, ie
    
    call cpu_time(tt0)
    
    do_verb = .TRUE.
    IF (PRESENT(VERB)) do_verb = VERB
    
    IF (do_verb) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE Nonlinear solver '
       PRINT *, '*****************************************************'
    end IF

    n_var_u=1
    n_var_v=4
    n_var_C=3
    n_var_w=2

    n_integrated = n_var_w ! number of equations
!!$    n_integrated = n_var_C ! number of equations

    n_time_levels = 1  !--# time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 0 !only doing elliptic solver !
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = n_integrated


    n_var_pressure  = n_var_time_levels ! ! no pressure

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
    DO ie=1,n_var
       SELECT CASE(ie)
       CASE(1)
          WRITE (u_variable_names(ie), u_variable_names_fmt)  'vx   '
       CASE(2)
          WRITE (u_variable_names(ie), u_variable_names_fmt)  'vz   '
       CASE(3)
          WRITE (u_variable_names(ie), u_variable_names_fmt)  'C   '
       CASE(4)
          WRITE (u_variable_names(ie), u_variable_names_fmt)  'vy   '
       CASE default
       END SELECT
    END DO

    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !


    !
    ! setup which components we will base grid adaptation on.
    ! Adapt on the 3 velocity components
    !
    n_var_adapt(1:n_integrated,0) = .TRUE. !--Initially adapt on integrated variables at first time level
    n_var_adapt(1:n_integrated,1) = .TRUE. !--After first time step adapt on 

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate(1:n_integrated,0) = .TRUE. 

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_integrated,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln(:,0:1) = .TRUE.
 


    !
    ! setup which variables we will save the solution
    !
    n_var_save = .TRUE. ! save all for restarting code

	! Setup which variables are required on restart
	!
    n_var_req_restart = .FALSE.
    n_var_req_restart(1:n_integrated) = .TRUE.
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
    !
	! Setup a scaleCoeff array of we want to tweak the scaling of a variable
	! ( if scaleCoeff < 1.0 then more points will be added to grid 
	!
    ALLOCATE ( scaleCoeff(1:n_var), Umn(1:n_var) )
    scaleCoeff = 1.0_pr

    !Allocate case dependent arrays
    if(allocated(shift))deallocate(shift)
    allocate(shift(1:n_integrated))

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

  !
  ! read variables from input file for this user case 
  !
  SUBROUTINE  user_read_input()
    IMPLICIT NONE


    SOLVER=""
    call input_string('SOLVER',SOLVER,'default','SOLVER CHOICE')

    IC_METHOD="SOLVE"
    call input_string('IC_METHOD',IC_METHOD,'default','IC_METHOD CHOICE')

    peta=0.0_pr
    call input_real('peta', peta,'default','Pressure penelization')

    betta=1.0_pr
    call input_real('betta', betta,'default','betta')

    if(allocated(ReInv))deallocate(ReInv)
    allocate(ReInv(1:2))
    ReInv=1.0e0_pr
    CALL input_real_vector ('ReInv',ReInv(1:2),2,'default', &
         'ReInv')

    sigma = 0.0_pr
    if(allocated(sigma))deallocate(sigma)
    allocate(sigma(1:4))
    CALL input_real_vector ('sigma',sigma(1:4),4,'default', &
         'sigma')

    corf = 0.0_pr
    if(allocated(corf))deallocate(corf)
    allocate(corf(1:4))
    CALL input_real_vector ('corf',corf(1:4),4,'default', &
         'corf')

    x0_loc=0.5_pr
    CALL input_real_vector ('x0_loc',x0_loc(1:dim-1),2,'default', &
         ' vortex location ')
    CALL input_real_vector ('nu_vector',nu_loc(1:dim),3,'stop', &
         ' scales for pricipal axes ')
    check_residue = .false.
    call input_logical ('check_residue', check_residue, 'default', &
         ' check_residue using exact solution')

!!$    CALL input_integer('nfirst',nfirst,'stop','nfirst')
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
  SUBROUTINE  user_exact_soln (uio, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: uio
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: ie, stag, i

    real (pr) :: tau, tbeg
    REAL (pr), DIMENSION (1:nlocal) :: r2,xx,yy

    ! work in progress, J. Alam Aug, 2010
    xx =  x(:,1)-x0_loc(1) 
    yy =  x(:,2)-x0_loc(2) 
    
    r2(1:nlocal) =  xx**2 +  yy**2
    
    uio(:,n_var_u) = 1.0_pr/(x(:,3)+1.0_pr)*exp(-sign(1.0_pr,ReInv(n_var_u))*r2/(4.0_pr*(1.0_pr+x(:,3))*ReInv(n_var_u)))
    uio(:,n_var_w) = 1.0_pr/(x(:,3)+1.0_pr)*exp(-sign(1.0_pr,ReInv(n_var_w))*r2/(4.0_pr*(1.0_pr+x(:,3))*ReInv(n_var_w)))
  END SUBROUTINE  user_exact_soln
  

  SUBROUTINE user_initial_conditions (uio, nlocal, neq, ti, scl, scl_fltwt,iter)
    USE input_file_reader
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, neq
    INTEGER, INTENT (IN) :: iter
    REAL (pr), DIMENSION (nlocal,neq), INTENT (INOUT) :: uio
    REAL (pr), INTENT (IN)   :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: ti
    !local variables
    real (pr), dimension(nlocal,neq) :: fio, res, tmp
    real (pr), dimension(nlocal) :: pp
    INTEGER, DIMENSION(neq) :: clip
    integer               :: i
    real (pr) :: cp0, cp1
    
    if(iter==1) then
       do i=1,dim
          kxyz(i)=2.0_pr*pi/(xyzlimits(2,i)-xyzlimits(1,i))
       end do
    end if
    select case(IC_METHOD)
       !Define on all space-time boundaries, and
       !initial guess on internal points.
    case('FLIPNSOLVE')
       ! chose IC_METHOD = FLIPNSOLVE in input file
       ! define/edit SPACE_TIME_PROFILE for IC/BC
       call SPACE_TIME_PROFILE (tmp, nlocal, neq)  
       call user_space_time_bc_rhs (uio, tmp, neq, nlocal, j_lev)
    case('SOLVE')
       ! chose IC_METHOD = SOLVE in input file
       ! if ReInv is positive, a forward problem is solved
       ! if ReInv is negative, a backward problem is solved
       ! load the entire space-time solution in "tmp"
       call SPACE_TIME_PROFILE (tmp, nlocal, neq)
       ! only the space-time boundary of tmp is passed to fio.
       !call user_space_time_bc_rhs (fio, tmp, neq, nlocal, j_lev)
       ! above call is implemented below, for code mergin purposes, J. Alam 19, Aug, 2010
       fio = reshape(user_nrhs (nlocal, neq, tmp,pp),(/nlocal,neq/))
       if (iter == 1) uio=0.0_pr
       clip=0
!!$       uio = 0.0_pr
!!$       uio = fio 
       call cpu_time(cp0)
       CALL NONLINEAR_SOLVER (uio, fio, tol2, nlocal, neq, clip, Lu, Lu_diag, METHOD=SOLVER, SCL=scl,verb=1)  !
       call cpu_time(cp1)
       if(par_rank == 0) write(6,'("CPU_TIME taken by the solver: ",es14.5)') cp1-cp0
!      call user_space_time_bc_rhs (uio, fio, neq, nlocal, j_lev)
       res = fio - reshape( Lu (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/) )

       if(par_rank == 0) then 
          print*,'Display residual at t=0 and t=T'
          do i=1,neq
             call print_u_by_face(res,nlocal,neq,3,i,1)
             call print_u_by_face(res,nlocal,neq,3,i,-1)
          end do
          call print_u_by_face(uio,nlocal,neq,3,1,-1)
          call print_u_by_face(uio,nlocal,neq,3,1,1)
       end if
       t_end=t_begin ! do not go to flip-n-solve
    case default
    end select
  END SUBROUTINE user_initial_conditions

  SUBROUTINE  SPACE_TIME_PROFILE (uio, nlocal, neq)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, neq
    REAL (pr), DIMENSION (nlocal,neq), INTENT (INOUT) :: uio

    real (pr) :: tau, tbeg
    REAL (pr), DIMENSION (1:nlocal) :: r2,xx,yy
    integer  :: ie

    xx =  x(:,1)-x0_loc(1) 
    yy =  x(:,2)-x0_loc(2) 
    
    r2(1:nlocal) =  xx**2 +  yy**2
    
    uio(:,n_var_u) = 1.0_pr/(x(:,3)+1.0_pr)*exp(-sign(1.0_pr,ReInv(n_var_u))*r2/(4.0_pr*(1.0_pr+x(:,3))*ReInv(n_var_u)))
    uio(:,n_var_w) = 1.0_pr/(x(:,3)+1.0_pr)*exp(-sign(1.0_pr,ReInv(n_var_w))*r2/(4.0_pr*(1.0_pr+x(:,3))*ReInv(n_var_w)))

       !Lamb-Oseen
       do ie=1, 2
          tau=4.0_pr*nu_loc(ie)
          uio(:,ie) = -sign(1,1-ie)*(x(:,2/ie)-x0_loc(2/ie))/(2.0_pr*pi*r2)&
                  *(1.0_pr-exp(-r2/tau))
          where(r2==0.0_pr) uio(:,ie)=0.0_pr

       end do
  end SUBROUTINE SPACE_TIME_PROFILE
  
  FUNCTION Lu (jlev, uio, nlocal, neq, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*neq) :: Lu

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (neq,nlocal,dim) :: dudt, du, d2u
    REAL (pr), DIMENSION (neq,nlocal,dim) :: mdu, md2u ! mixed derivatives
    REAL (pr), DIMENSION (neq*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (neq*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (nlocal,neq) :: uu
    REAL (pr), DIMENSION (nlocal) :: pp
    REAL (pr), DIMENSION (nlocal) :: phai,divu
    REAL (pr), DIMENSION (nlocal,dim) :: gradp

    !TODO: forced to low order stencil, work in progress: J. Alam Aug, 2010

    DO ie = 1, neq
       shift(ie)=(ie-1)*nlocal
    end DO

    if(sign(1.0_pr,ReInv(1))==1.0_pr ) then
       CALL c_diff_fast (uio, dudt, d2u, jlev, nlocal, BACKWARD_LOW, 10, neq, 1, neq)
    end if
    if(sign(1.0_pr,ReInv(1))==-1.0_pr) then
       CALL c_diff_fast (uio, dudt, d2u, jlev, nlocal, FORWARD_LOW, 10, neq, 1, neq)
    end if
    CALL c_diff_fast (uio, du, d2u, jlev, nlocal, CENTRAL_LOW, 11, neq, 1, neq)
    CALL c_diff_fast (uio, mdu, md2u, jlev, nlocal, BACKWARD_LOW, 10, neq, 1, neq)

!!$    !comment in to
!!$    divu=0.0_pr
!!$    do idim=1,dim-1
!!$       divu=divu+du(idim,:,idim)
!!$    end do
!!$
!!$    gradp = grad(divu, nlocal, jlev, central_low)

    DO ie = 1, neq
       ! du/dt
       idim = 3
       Lu(shift(ie)+1:shift(ie)+nlocal) = dudt(ie,1:nlocal,idim)
       ! laplacian
       DO idim = 1,dim-1
          Lu(shift(ie)+1:shift(ie)+nlocal) = Lu(shift(ie)+1:shift(ie)+nlocal) &
               -ReInv(ie)*d2u(ie,1:nlocal,idim)
       END DO
       ! nonlinear part of the operator: N(u)
       do idim=1,dim-1
          Lu(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,1)) = &
               Lu(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,1)) + &
               sign(1.0_pr,ReInv(ie))*&
               uio(shift(idim)+1:shift(idim)+Nwlt_lev(jlev,1))*&
               du(ie,1:Nwlt_lev(jlev,1),idim)
       end do

    END DO !ie

    call Dirichlet_BC (Lu, uio, nlocal, neq, jlev, 0)

  END FUNCTION Lu


  FUNCTION Lu_diag (jlev, uio, nlocal, neq, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*neq) :: Lu_diag

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (nlocal,dim) :: dudt, du, d2u
    ! JA:           need uxx and uyy as well
    REAL (pr), DIMENSION (neq,nlocal,dim) :: du_dummy, d2u_dummy

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    divgrad = .false.
    meth1 = 0*backward_low !meth + 2
    meth2 = 0*forward_low !meth + 4

    if(sign(1.0_pr,ReInv(1))==1.0_pr) then
       CALL c_diff_diag (dudt, d2u_dummy, jlev, nlocal, backward_low, forward_low, -11)
    end if
    if(sign(1.0_pr,ReInv(1))==-1.0_pr) then
       CALL c_diff_diag (dudt, d2u_dummy, jlev, nlocal, forward_low, backward_low, -11)
    end if

    CALL c_diff_diag (du, d2u, jlev, nlocal, central_low, central_low, 11)
    CALL c_diff_fast (uio, du_dummy, d2u_dummy, jlev, nlocal, central_low, 10, neq, 1, neq)

    DO ie = 1, neq
       shift(ie)=(ie-1)*nlocal

       ! principal part: Lu
       idim=3
       Lu_diag(shift(ie)+1:shift(ie)+nlocal) = dudt(1:nlocal,idim) 

       DO idim=1,dim-1
          Lu_diag(shift(ie)+1:shift(ie)+nlocal) = &
               Lu_diag(shift(ie)+1:shift(ie)+nlocal)&
               - ReInv(ie)*d2u(1:nlocal,idim)
               !- sign(1.0_pr,ReInv(ie))*ReInv(ie)*d2u(1:nlocal,idim)
       END DO
       ! nonlinear part:  N(u)

       Lu_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,1)) = &
            Lu_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,1)) + &
            sign(1.0_pr,ReInv(ie))*du_dummy(ie,1:Nwlt_lev(jlev,1),ie)
    END DO

    call Dirichlet_BC_diag (Lu_diag, uio, nlocal, neq, jlev, 0)
  END FUNCTION Lu_diag

  SUBROUTINE Dirichlet_BC (Lu, uio, nlocal, neq, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, neq, nlocal
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN)    :: uio

    INTEGER :: i, ie, ii
    REAL (pr), DIMENSION (nlocal,neq) :: du, dudt, d2u


    INTEGER :: face_type, nloc

    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    DO ie = 1, neq
       shift(ie)=(ie-1)*nlocal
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
                IF( ALL( face == (/-1,0,0/) ) ) THEN
                   !Dirichlet conditions
                   Lu(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN
                   !Dirichlet conditions
                   Lu(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN
                   ! Ymin face, edges || to Y only, no corners
                   !Dirichlet conditions
                   Lu(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN
                   ! Ymax face, edges || to Y only, no corners
                   !Dirichlet conditions
                   Lu(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))
                ELSE IF( face(3) == -1 ) THEN  
                   !Dirichlet conditions
                   ! entire Zmin face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      Lu(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))
                   else
                      !Do nothing
                   end if
                ELSE IF( face(3) == 1 ) THEN  
                   !Dirichlet conditions
                   ! entire Zmax face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      !Do nothing
                   else
                      Lu(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))
                   end if
                END IF
             END IF
          END IF
       END DO
    end DO

  end SUBROUTINE Dirichlet_BC

  SUBROUTINE Dirichlet_BC_diag (Lu_diag, uio, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: uio

    INTEGER :: i, ie, ii
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal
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
                IF( ALL( face == (/-1,0,0/) ) ) THEN
                   !Dirichlet conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN
                   !Dirichlet conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN
                   ! Ymin face, edges || to X only, no corners
                   !Dirichlet conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN
                   ! Ymax face, edges || to X only, no corners
                   !Dirichlet conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                ELSE IF( face(3) == -1 ) THEN  
                   !Dirichlet conditions
                   ! entire Zmin face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                   else
                      !Do nothing
                   end if
                ELSE IF( face(3) == 1 ) THEN  
                   !Dirichlet conditions
                   ! entire Zmin face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      !Do nothing
                   else
                      Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                   end if
                END IF
             END IF
          END IF
       END DO
    end DO

  end SUBROUTINE Dirichlet_BC_diag

  ! calculate right hand side (rhs) of the space time system
  FUNCTION user_nrhs (nlocal, neq, ui,p)
    IMPLICIT NONE
    integer, intent(in) :: nlocal, neq
    REAL (pr), DIMENSION (nlocal,neq), INTENT(IN) :: ui
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: p
    REAL (pr), DIMENSION (nlocal*neq) :: user_nrhs
    ! local declarations
    INTEGER :: i, ie
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    ! define the RHS of the system
    user_nrhs = 0.0_pr
    ! space-time BC for flip-n-solve method
    ! ui is the entire space-time solution, which is passed 
    ! into user_nrhs as a boundary condition in space-time domain
    !call user_space_time_bc_rhs (user_nrhs, ui, neq, nlocal, j_lev)
    DO ie = 1, neq
       shift(ie) = (ie-1)*nlocal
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
                IF( ALL( face == (/-1,0,0/) ) ) THEN
                   ! Xmin face only
                   user_nrhs(shift(ie)+iloc(1:nloc)) = 0.0_pr*ui(iloc(1:nloc),ie) 
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN
                   ! Xmax face only
                   user_nrhs(shift(ie)+iloc(1:nloc)) = 0.0_pr*ui(iloc(1:nloc),ie) 
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN
                   ! Ymin face, edges || to Y only, no corners
                   user_nrhs(shift(ie)+iloc(1:nloc)) = 0.0_pr*ui(iloc(1:nloc),ie) 
                   !Dirichlet conditions
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN
                   ! Ymax face, edges || to Y only, no corners
                   user_nrhs(shift(ie)+iloc(1:nloc)) = 0.0_pr
                ELSE IF( face(3) == -1 ) THEN  
                   ! entire Zmin face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      user_nrhs(shift(ie)+iloc(1:nloc)) = ui(iloc(1:nloc),ie)
                   else
                      user_nrhs(shift(ie)+iloc(1:nloc)) = 0.0_pr
                   end if
                ELSE IF( face(3) == 1 ) THEN  
                   ! entire Zmax face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      user_nrhs(shift(ie)+iloc(1:nloc)) = 0.0_pr
                   else
                      user_nrhs(shift(ie)+iloc(1:nloc)) = ui(iloc(1:nloc),ie)
                   end if
                END IF
             END IF
          END IF
       END DO
    END DO

  END FUNCTION user_nrhs

  SUBROUTINE user_space_time_bc_rhs (rhs, ui, neq, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: neq, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: rhs
    REAL (pr), DIMENSION (nlocal,neq), INTENT (IN) :: ui

    INTEGER :: i, ie
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    rhs = 0.0_pr
    DO ie = 1, neq
       shift(ie) = (ie-1)*nlocal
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
                IF( ALL( face == (/-1,0,0/) ) ) THEN
                   ! Xmin face only
                   rhs(shift(ie)+iloc(1:nloc)) = 0.0_pr*ui(iloc(1:nloc),ie) 
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN
                   ! Xmax face only
                   rhs(shift(ie)+iloc(1:nloc)) = 0.0_pr*ui(iloc(1:nloc),ie) 
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN
                   ! Ymin face, edges || to Y only, no corners
                   rhs(shift(ie)+iloc(1:nloc)) = 0.0_pr*ui(iloc(1:nloc),ie) 
                   !Dirichlet conditions
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN
                   ! Ymax face, edges || to Y only, no corners
                   rhs(shift(ie)+iloc(1:nloc)) = 0.0_pr
                ELSE IF( face(3) == -1 ) THEN  
                   ! entire Zmin face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      rhs(shift(ie)+iloc(1:nloc)) = ui(iloc(1:nloc),ie)
                   else
                      rhs(shift(ie)+iloc(1:nloc)) = 0.0_pr
                   end if
                ELSE IF( face(3) == 1 ) THEN  
                   ! entire Zmax face
                   if(sign(1.0_pr,ReInv(ie)) == 1.0_pr) then
                      rhs(shift(ie)+iloc(1:nloc)) = 0.0_pr
                   else
                      rhs(shift(ie)+iloc(1:nloc)) = ui(iloc(1:nloc),ie)
                   end if
                END IF
             END IF
          END IF
       END DO
    END DO

  end SUBROUTINE user_space_time_bc_rhs

  ! This routin is used for d
  SUBROUTINE user_solve_space_time (uio, nlocal, neq, jlev, scl, iter)
    USE input_file_reader
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, neq, jlev
    INTEGER, INTENT (IN) :: iter
    REAL (pr), DIMENSION (nlocal,neq), INTENT (INOUT) :: uio
    REAL (pr), INTENT (IN)   :: scl(1:neq)
    INTEGER, DIMENSION(neq) :: clip
    
    REAL (pr), DIMENSION (nlocal,neq) :: res, fio, tmp
    integer :: i, n_tmp, ii
    real(pr) :: alpha
    
    ! calculate fio, which is the right hand side
    fio=0.0_pr
    call PERIODIC_PROFILE (tmp, nlocal, neq)  
    call user_space_time_bc_rhs (fio, tmp, neq, nlocal, jlev)
    print*,'******** w2 ****', w2
    clip=1; uio=fio
    ! try FAS or JFNK
    CALL NONLINEAR_SOLVER (uio, fio, tol2, nlocal, neq, clip, Lu, Lu_diag, METHOD='JFNK', SCL=scl,verb=1)  !

    res = fio - reshape( Lu (jlev, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/) )

    call print_u_by_face(res,nlocal,neq,3,1,1)
    call print_u_by_face(res,nlocal,neq,3,2,1)
    call print_u_by_face(res,nlocal,neq,3,1,-1)
    call print_u_by_face(res,nlocal,neq,3,2,-1)
    print*,'residue:', maxval(res(1:Nwlt_lev(jlev,0),1:2))
    print*, '--check error at t=T-----'
    tmp=tmp-uio
    call print_u_by_face(tmp,nlocal,neq,3,1,1)
!!$    w2=0.25_pr*w2
  end SUBROUTINE user_solve_space_time

  SUBROUTINE  PERIODIC_PROFILE (uio, nlocal, neq)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal, neq
    REAL (pr), DIMENSION (nlocal,neq), INTENT (INOUT) :: uio

    integer :: ie
    real (pr), parameter :: TG=2.0_pr

    do ie=1,neq
       select case(ie)
       case (1)
          uio(:,n_var_u) = -COS(kxyz(1)*x(:,1))*SIN(kxyz(2)*x(:,2))*EXP(-x(:,3)*(kxyz(1)**2+kxyz(2)**2)*sign(1.0_pr,ReInv(n_var_u))*ReInv(n_var_u))
       case(2)
          uio(:,n_var_w) =  SIN(kxyz(1)*x(:,1))*COS(kxyz(2)*x(:,2))*EXP(-x(:,3)*(kxyz(1)**2+kxyz(2)**2)*sign(1.0_pr,ReInv(n_var_w))*ReInv(n_var_w))
       case (3)
          uio(:,n_var_C) = 2.0_pr * pi * COS(kxyz(1)*x(:,1))*COS(kxyz(2)*x(:,2))*EXP(-2.0_pr*x(:,3)*kxyz(3)**2*ReInv(n_var_v))
!!$          uio(:,n_var_C) = exp(-(x(:,2)**2*1.0e3))
       case(4)
          uio(:,n_var_v) = 2.0_pr * pi * COS(kxyz(1)*x(:,1))*COS(kxyz(2)*x(:,2))*EXP(-2.0_pr*x(:,3)*kxyz(3)**2*ReInv(n_var_v))
       case(5)
          uio(:,n_var_vorticity) =2.0_pr * pi * COS(TG*pi*x(:,1))*COS(TG*pi*x(:,2))*EXP(-2.0_pr*x(:,3)*(TG*pi)**2*ReInv(n_var_v))
       case (6)
          uio(:,n_var_pressure) = -1.0_pr/(4.0_pr)*(cos(kxyz(1)*x(:,1))+cos(kxyz(2)*x(:,2)))*exp(-4.0_pr*(kxyz(1)**2+kxyz(2)**2)*x(:,3)*ReInv(n_var_u))
       end select
    end do
  END SUBROUTINE  PERIODIC_PROFILE



  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    REAL (pr), DIMENSION (nlocal,ne_local) :: ff
    REAL (pr), DIMENSION (1:nlocal) :: r2,xx,yy
    INTEGER :: i, ie, ii, nb, stag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    real (pr), parameter :: gam=1.0_pr
    real (pr) :: tau, tbeg


    !
    ff=0.0_pr

    DO ie = 1, ne_local
       shift(ie) = (ie-1)*nlocal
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
                IF( face(1) == -1  ) THEN! Ymin face (entire face) 
                   rhs(shift(ie)+iloc(1:nloc)) = ff(iloc(1:nloc),ie)     
                ELSE IF( face(1) == 1 ) THEN! Ymax face (entire face) 
                   rhs(shift(ie)+iloc(1:nloc)) = ff(iloc(1:nloc),ie)
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN
                   ! Ymin face, edges || to X only, no corners
                   if(ie==n_var_C) then
                      rhs(shift(ie)+iloc(1:nloc)) = cos(x(iloc(1:nloc),2))*sin(x(iloc(1:nloc),1))
                   end if
                      
                   !Dirichlet conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               
                   ! Ymax face, edges || to X only, no corners
                   rhs(shift(ie)+iloc(1:nloc)) = ff(iloc(1:nloc),ie)    !Dirichlet conditions
                ELSE IF( ALL( face == (/0,0,-1/) ) ) THEN              
                   ! Zmin face, no edges, no corners
                   rhs(shift(ie)+iloc(1:nloc)) = ff(iloc(1:nloc),ie)    !Dirichlet conditions

                ELSE IF( ALL( face == (/0,0,1/) ) ) THEN               
                   ! Zmax face, no edges, no corners
                   rhs(shift(ie)+iloc(1:nloc)) = ff(iloc(1:nloc),ie)    !Dirichlet conditions

                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs


  SUBROUTINE Neumann_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u


    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 11, ne_local, 1, ne_local)

    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal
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
                IF( face(1) == -1  ) THEN ! Xmin face, entire face
                   !Neumann conditions
                   Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)    
                ELSE IF( face(1) == 1 ) THEN ! Xmax face, entire face
                   !Neumann conditions
                   Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)    
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN 
                   ! Ymin face, edges || to X only, no corners
                   !Neumann conditions
                   Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN
                   ! Ymax face, edges || to X only, no corners
                   !Neumann conditions
                   Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN
                   ! Zmin face, no edges no cornres
                   !Neumann conditions
                   Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN
                   ! Zmax face, no edges no cornres
                   !Neumann conditions
                   Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    
                END IF
             END IF
          END IF
       END DO
    end DO

  end SUBROUTINE Neumann_BC

  SUBROUTINE Neumann_BC_diag (Lu_diag, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: i, ie, ii
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    CALL c_diff_diag (du, d2u, jlev, nlocal, meth, meth, 11)

    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal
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
                IF( face(1) == -1  ) THEN
                   ! Xmin face, entire face
                   !Neumann conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),1)    
                ELSE IF( face(1) == 1 ) THEN
                   ! Xmax face, entire face
                   !Neumann conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),1)    
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN
                   ! Ymin face, edges || to X only, no corners
                   !Neumann conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),2)    
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN
                   ! Ymax face, edges || to X only, no corners
                   !Neumann conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),2)    
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN
                   ! Zmin face, no edges no cornres
                   !Neumann conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),3)    
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN
                   ! Zmax face, no edges no cornres
                   !Neumann conditions
                   Lu_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),3)    
                END IF
             END IF
          END IF
       END DO
    end DO

  end SUBROUTINE Neumann_BC_diag


  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag, use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    USE PRECISION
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
    integer :: ie,j
    !
    ! Threshold wavelet coefficient such that
    ! max(|c_k^j|) > eps*scl
    !
    select case(Scale_Meth)
    case(1)
       do ie=1,ne_local
          scl(ie)= maxval(abs(u_loc(1:nlocal,ie)))
          print*,'scale ',ie, scl(ie)
       end do
       use_default = .FALSE.
    case(2)
       do ie=1,ne_local
          scl(ie)= sqrt(SUM( (u_loc(1:nlocal,ie)**2)))
          print*,'scale ',ie, scl(ie)
       end do
       use_default = .FALSE.
    case(3)
       do ie=1,ne_local
          scl(ie)= sqrt(SUM( (u_loc(1:nlocal,ie)-sum(u_loc(1:nlocal,ie))/nlocal)**2) )
          print*,'scale ',ie, scl(ie)
       end do
       use_default = .FALSE.
    case default
       ! Ignore the output of this routine and 
       ! use default scales routine
       !
       use_default = .TRUE.
       Scale_Meth=1
    end select
  END SUBROUTINE user_scales

  ! temporay fix for time_step routine
  FUNCTION Lw (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lw

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: mdu, md2u ! mixed derivatives
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    divgrad = .FALSE.
    meth1 = meth + 2
    meth2 = meth + 4

    IF(divgrad) THEN  !-------------- div(grad) option
       !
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
       CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 11, ne_local, 1, ne_local)

    END IF

    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal
    end DO
    DO ie = 1, ne_local
       ! principal part of the operator: Lw
       idim = 1
       Lw(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = -d2u( ie ,1:Nwlt_lev(jlev,0),idim)
       DO idim = 2,dim
          Lw(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = Lw(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) - &
               d2u(ie ,1:Nwlt_lev(jlev,0),idim)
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
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( face(1) == -1  ) THEN                                 ! Xmin face, entire face
                   Lw(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                ELSE IF( face(1) == 1 ) THEN                              ! Xmax face, entire face
                   Lw(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
                   Lw(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
                   Lw(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN  ! Zmin face, no edges no cornres
                   Lw(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN   ! Zmax face, no edges no cornres
                   Lw(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                END IF
             END IF
          END IF
       END DO
    END DO


  END FUNCTION Lw


  FUNCTION Lw_diag (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lw_diag

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    ! JA:           need uxx and uyy as well
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du_dummy, d2u_dummy

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    divgrad = .false.
    meth1 = meth + 2
    meth2 = meth + 4

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
    end DO
    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal
       IF(divgrad) THEN  !-------------- div(grad) option
          CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -11)
       ELSE

          CALL c_diff_fast (u, du_dummy, d2u_dummy, jlev, nlocal, 1, 01, ne_local, 1, ne_local)
          CALL c_diff_diag (du, d2u, jlev, nlocal, meth, meth, 11)

       END IF

       ! principal part: Lw
       idim=1
       Lw_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = -d2u(1:Nwlt_lev(jlev,0),1) 

       DO idim=2,dim
          Lw_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = Lw_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) - d2u(1:Nwlt_lev(jlev,0),idim)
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

             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( face(1) == -1  ) THEN                                    ! Xmin face, entire face
                   Lw_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( face(1) == 1 ) THEN                                 ! Xmax face, entire face
                   Lw_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN                 ! Ymin face, edges || to X only, no corners
                   Lw_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN                  ! Ymax face, edges || to X only, no corners
                   Lw_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN     ! Zmin face, no edges no cornres
                   Lw_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN      ! Zmax face, no edges no cornres
                   Lw_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                END IF
             END IF
          END IF
       END DO

    END DO

  END FUNCTION Lw_diag

  subroutine print_u_by_face(uio,nlocal,neq,iface,ie,dir)
    implicit none

    integer, intent(in) :: nlocal, neq,iface,ie,dir
    real(pr), dimension(1:nlocal,1:neq), intent(in) :: uio

    integer :: i
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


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

                IF( face(iface) == dir ) THEN
                   !print*,uio(iloc(1:nloc),ie)
                   write(6,'(2x,"eq.",i2," face",i2," direction",i2,es14.5)'), ie,iface,dir, maxval(abs(uio(iloc(1:nloc),ie)))
                end IF
             END IF
          END IF
       END DO
!!$    end do

  end subroutine print_u_by_face

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
    if(par_rank .eq. 0) then
       if(sign(1.0_pr,ReInv(1))==1.0_pr) then
          write(6,'(5x,"<--------FORWARD PROBLEM--------->")')
          write(6,'(/)')
       else if(sign(1.0_pr,ReInv(1))==-1.0_pr) then
          write(6,'(5x,"<--------BACKWARD PROBLEM--------->")')
          write(6,'(/)')
       end if
    end if
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    if(t > t_begin) then
       ReInv = -ReInv
    end if

  END SUBROUTINE user_post_process

  subroutine user_clip(uclip,neq)
    implicit none
    integer,                   intent(in)     :: neq
    integer, dimension(1:neq), intent(inout)  :: uclip

    integer                                   :: ie

    do ie=1,neq
       select case(ie)
       case(1)
          uclip(ie)=1
       case(2)
          uclip(ie)=1
       case default
       end select
    end do

  end subroutine user_clip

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

    integer               :: ie

    select case(startup_flag)
    case(0)
    case(1)
    case(2)

       do ie=1,size(u,2)
          write(6,'(2x,"point wise resudual error= ",es14.4," for equation:",i4)') maxval(abs(u(1:Nwlt_lev(j_mn,0),ie))),ie
       end do
       write(6,'("")')
!!$       call print_u_by_face(u,size(u,1),size(u,2))
       write(6,'("")')

    case default
    end select
  END SUBROUTINE user_stats


  !--the code below is not necessary for the nonlinear solver but still we need to keep 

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

    INTEGER :: i, ie, ii
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases
    !--set the Lu on boundary points

    DO ie = 1, ne_local
       shift(ie) = nlocal*(ie-1)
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
                IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   Lu(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))                 
                ELSE IF( face(1) == 1 ) THEN                ! Ymax face (entire face) 
                   Lu(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
                   Lu(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
                   Lu(shift(ie)+iloc(1:nloc)) = u(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    INTEGER :: i, ie, ii
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases
    !--set the Lu on boundary points

    DO ie = 1, ne_local
       shift(ie) = nlocal*(ie-1)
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
                IF( face(1) == -1  ) THEN                    ! Ymin face (entire face) 
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                ELSE IF( face(1) == 1 ) THEN                ! Ymax face (entire face) 
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr    !Dirichlet conditions
!!!$                Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
                   Lu_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr    !Dirichlet conditions
!!!$                Lu(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_diag


  SUBROUTINE user_project (u, p, nlocal, meth)
    !--Makes u divergence free
    IMPLICIT NONE

    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    !------------ not used in this case

  END SUBROUTINE user_project


  FUNCTION Laplace (jlev, uio, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u_divgrad
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    divgrad = .FALSE.
    meth1 = meth + 2
    meth2 = meth + 4

    ! Find 1st deriviative of u. 
       !
       !CALL c_diff_fast (uio, du, d2u, jlev, nlocal, meth1, 10, ne_local, 1, ne_local)
       !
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
       !
       !
       CALL c_diff_fast (uio, du, d2u, jlev, nlocal, meth, 01, ne_local, 1, ne_local)


    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal

       IF(divgrad) THEN  !-------------- div(grad) option
          !--- Internal points
          !--- div(grad)
          idim = 1
          Laplace(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = d2u_divgrad( (ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),1)
          DO idim = 2,dim-1
             Laplace(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = Laplace(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) + &
                  d2u_divgrad((ie-1)*dim+idim ,1:Nwlt_lev(jlev,0),idim)
          END DO
       ELSE
          idim = 1
          Laplace(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = -d2u( ie ,1:Nwlt_lev(jlev,0),idim)
          DO idim = 2,dim
             Laplace(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = Laplace(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) - &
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
             IF(nloc > 0 ) THEN ! 2-D & 3-D cases
                IF( face(1) == -1  ) THEN                                 ! Xmin face, entire face
                   Laplace(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
                ELSE IF( face(1) == 1 ) THEN                              ! Xmax face, entire face
                   Laplace(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Laplace(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)    !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN              ! Ymin face, edges || to X only, no corners
                   Laplace(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Laplace(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN               ! Ymax face, edges || to X only, no corners
                   Laplace(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Laplace(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),2)    !Neuman conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN  ! Zmin face, no edges no cornres
                   Laplace(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Laplace(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    !Neuman conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN   ! Zmax face, no edges no cornres
                   Laplace(shift(ie)+iloc(1:nloc)) = uio(shift(ie)+iloc(1:nloc))    !Dirichlet conditions
!!!$                Laplace(shift(ie)+iloc(1:nloc)) = du(ie,iloc(1:nloc),3)    !Neuman conditions
                END IF
             END IF
          END IF
       END DO
    END DO


  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u

    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    meth1 = meth + 2
    meth2 = meth + 4

    DO ie = 1, ne_local
       shift(ie)=(ie-1)*nlocal
       IF(divgrad) THEN  !-------------- div(grad) option
          CALL c_diff_diag ( du, d2u, jlev, nlocal, meth1, meth2, -11)
       ELSE
          !ERROR while entering the subroutine'
          CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 11)
       END IF

       Laplace_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = -d2u(1:Nwlt_lev(jlev,0),1) - d2u(1:Nwlt_lev(jlev,0),2)
       IF (dim==3) Laplace_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0)) = &
            Laplace_diag(shift(ie)+1:shift(ie)+Nwlt_lev(jlev,0))+d2u(1:Nwlt_lev(jlev,0),3)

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
                IF( face(1) == -1  ) THEN                                    ! Xmin face, entire face
                   Laplace_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
                ELSE IF( face(1) == 1 ) THEN                                 ! Xmax face, entire face
                   Laplace_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!!$                Laplace_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),1)  !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN                 ! Ymin face, edges || to X only, no corners
                   Laplace_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!!$                Laplace_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN                  ! Ymax face, edges || to X only, no corners
                   Laplace_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!!$                Laplace_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,-1/) ) ) THEN     ! Zmin face, no edges no cornres
                   Laplace_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!!$                Laplace_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),3)  !Neuman conditions
                ELSE IF( dim == 3 .AND. ALL( face == (/0,0,1/) ) ) THEN      ! Zmax face, no edges no cornres
                   Laplace_diag(shift(ie)+iloc(1:nloc)) = 1.0_pr                 !Dirichlet conditions
!!!$                Laplace_diag(shift(ie)+iloc(1:nloc)) = du(iloc(1:nloc),3)  !Neuman conditions
                END IF
             END IF
          END IF
       END DO

    END DO

  END FUNCTION Laplace_diag

  FUNCTION user_rhs (u_integrated,p)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: p
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: ie
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (ne,ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ng,dim)    :: dp


    CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, 1, 11, ne, 1, ne)

    !--Form right hand side of Navier-Stokes equations
    DO ie = 1, 2
       shift(ie)=(ie-1)*ng
       user_rhs(shift(ie)+1:shift(ie)+ng) = SUM(d2u(ie,:,:),2)
    END DO

    !--Set operator on boundaries
    IF(SUM(nbnd) /= 0) CALL user_algebraic_BC_rhs (user_rhs, ne, ng, j_lev)
  END FUNCTION user_rhs

  ! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev_timestep_loc, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    !u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev_timestep_loc
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: ie
    REAL (pr), DIMENSION (2*ne,ng,dim) :: du  ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim) :: d2u ! 2nd derivatives for u 
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.
    !Find batter way to do this!! du_dummy with no storage..

    IF ( TYPE_DB == DB_TYPE_WRK )THEN 
       ! find 1st and 2nd deriviative of u and
       CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 11, ne , 1, ne )

       ! find only first deriviativ e  u_prev_timestep
       CALL c_diff_fast(u_prev_timestep_loc, du(ne+1:2*ne,:,:), du_dummy(1:ne,:,:), j_lev, ng, meth, 10, ne , 1, ne )

    ELSE !db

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
          shift(ie)=(ie-1)*ng

          !CALL c_diff_fast(u(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift(ie)+1:shift(ie)+ng) = SUM(d2u(ie,:,:),2)
!!$          user_Drhs(shift(ie)+1:shift(ie)+ng) = - (u_prev_timestep_loc(:,1)+Umn(1))*du(ie,:,1) - &
!!$			 (u_prev_timestep_loc(:,2)+Umn(2))*du(ie,:,2) + &
!!$			 nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift(ie)+1:shift(ie)+ng) = user_Drhs(shift(ie)+1:shift(ie)+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) 
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift(ie)=(ie-1)*ng

          !CALL c_diff_fast(u(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 11, 1, 1, 1)
          user_Drhs(shift(ie)+1:shift(ie)+ng) = - (u_prev_timestep_loc(:,1)+Umn(1))*du(ie,:,1) - &
               (u_prev_timestep_loc(:,2)+Umn(2))*du(ie,:,2) &
               - (u_prev_timestep_loc(:,3)+Umn(3))*du(ie,:,3) + nu*SUM(d2u(ie,:,:),2)

          !CALL c_diff_fast(u_prev_timestep(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs(shift(ie)+1:shift(ie)+ng) = user_Drhs(shift(ie)+1:shift(ie)+ng) - u(:,1)*du(ne+ie,:,1) - u(:,2)*du(ne+ie,:,2) &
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

    INTEGER :: ie
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.


!!$    CALL c_diff_fast(u_prev_timestep, du_prev_timestep, du_dummy, j_lev, ng, meth, 10, ne, 1, ne)

    !
    ! does not rely on u so we can call it once here
    !
    shift(ie) = 0 !tmp
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 11)

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift(ie)=(ie-1)*ng

          !CALL c_diff_diag(u(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift(ie)+1:shift(ie)+ng) = SUM(d2u,2)

!!$          user_Drhs_diag(shift(ie)+1:shift(ie)+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
!!$			(u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          !          user_Drhs_diag(shift(ie)+1:shift(ie)+ng) = user_Drhs_diag(shift(ie)+1:shift(ie)+ng) - du_prev_timestep(ie,:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift(ie)=(ie-1)*ng
          !PRINT *,'CAlling c_diff_diag from user_Drhs_diag()'
          !CALL c_diff_diag(u(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diag(shift(ie)+1:shift(ie)+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
               (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) - &
               (u_prev_timestep(2*ng+1:3*ng)+Umn(3))*du(:,3) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diag(shift(ie)+1:shift(ie)+ng) = user_Drhs_diag(shift(ie)+1:shift(ie)+ng) - du_prev_timestep(ie,:,ie)
       END DO
    END IF
  END FUNCTION user_Drhs_diag

  FUNCTION user_Drhs_diagn (u, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diagn
    REAL (pr), DIMENSION (ng,ne) :: u

    INTEGER :: ie
    REAL (pr), DIMENSION (ng,dim) :: du, d2u
    REAL (pr), DIMENSION (ne,ng,dim) :: du_prev_timestep
    REAL (pr), DIMENSION (ne  ,ng,dim) :: du_dummy ! passed when only calculating 1st derivative.


!!$    CALL c_diff_fast(u_prev_timestep, du_prev_timestep, du_dummy, j_lev, ng, meth, 10, ne, 1, ne)

    !
    ! does not rely on u so we can call it once here
    !
    shift(ie) = 0 !tmp
    CALL c_diff_diag(du, d2u, j_lev, ng, meth, meth, 11)

    !--Form right hand side of Navier--Stokes equations
    IF (dim==2) THEN
       DO ie = 1, 2
          shift(ie)=(ie-1)*ng

          !CALL c_diff_diag(u(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) = SUM(d2u,2)

!!$          user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
!!$			(u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          !          user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) = user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) - du_prev_timestep(ie,:,ie)
       END DO
    ELSE IF (dim==3) THEN
       DO ie = 1, 3
          shift(ie)=(ie-1)*ng
          !PRINT *,'CAlling c_diff_diag from user_Drhs_diagn()'
          !CALL c_diff_diag(u(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, meth, 11)
          user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) = - (u_prev_timestep(1:ng)+Umn(1))*du(:,1) -&
               (u_prev_timestep(ng+1:2*ng)+Umn(2))*du(:,2) - &
               (u_prev_timestep(2*ng+1:3*ng)+Umn(3))*du(:,3) + nu*SUM(d2u,2)

          !CALL c_diff_fast(u_prev_timestep(shift(ie)+1:shift(ie)+ng), du, d2u, j_lev, ng, meth, 10, 1, 1, 1)
          user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) = user_Drhs_diagn(shift(ie)+1:shift(ie)+ng) - du_prev_timestep(ie,:,ie)
       END DO
    END IF
  END FUNCTION user_Drhs_diagn


  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi

    user_chi = 0.0_pr
  END FUNCTION user_chi



  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift, itype)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: itype, n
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
!!$       CALL cal_vort (u(:,n0:n0+dim-1), u(:,n_var_vorticity:n_var_vorticity+3-MOD(dim,3)-1), nwlt)
!!$    END IF
!!$    PRINT * ,'Calc Vort '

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


  SUBROUTINE user_cal_cfl (use_default, u, cfl_out)
    USE PRECISION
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

    use_default = .FALSE.

    floor = 1e-12_pr
    cfl_out = floor

    CALL get_all_local_h (h_arr)

    DO i = 1, nwlt
       !cfl(1:dim) = ABS (u(i,1:dim)+Umn(1:dim)) * dt/h_arr(1:dim,i) todo -- JA
       cfl(1:dim) = MAXVAL(ABS (u(i,1:n_integrated))) * dt/(h_arr(1:dim,i))
       cfl_out = MAX (cfl_out, MAXVAL(cfl))
    END DO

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


  FUNCTION sphere(x,y,z)
    IMPLICIT NONE
    REAL(pr), INTENT(in) :: x,y,z
    REAL(pr)             :: sphere

    sphere = EXP(-(x**2+y**+z**2)/0.01_pr)
  END FUNCTION sphere


  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    user_sound_speed(:) = 0.0_pr
!!$    user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
!!$           ( u(:,n_var_energy)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

  END FUNCTION user_sound_speed

  !-----------------------------------------------------------------------------------
  SUBROUTINE user_interpolate ( u )
    ! This is an example of database independent interpolation subroutine usage;
    ! predefined number of points and stack allocation has been used for that example
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt, n_var), INTENT (IN) :: u
    REAL (pr), DIMENSION (n_var, nwlt, dim) :: du, d2u
    INTEGER, PARAMETER :: x_size = 50000                  ! number of points to interpolate into
    REAL(pr) :: points(dim,x_size)
    INTEGER :: var(1:n_var)                           ! interpolate for all variables
    REAL (pr) :: res(1:n_var,1:x_size)                ! result of the interpolation
    INTEGER :: i, j, interpolation_order, var_size
    LOGICAL, SAVE :: BEEN_HERE = .FALSE.              ! file initialization flag
    INTEGER, PARAMETER :: iunit = 91                  ! ...
    CHARACTER*(*), PARAMETER :: filename = 'int.agr'  ! ...
    INTEGER, SAVE :: set_counter = 0
    REAL(pr), PARAMETER :: MARGIN = 0.3_pr            ! margin
    REAL (4)  :: t0(0:2), t1(0:2)

    ! set output file for debugging
    IF (BEEN_HERE) THEN
       ! open file for appending
       OPEN (UNIT=iunit, FILE=filename, FORM='formatted', STATUS='old', POSITION='append', ERR=1)
    ELSE
       ! create new file
       ! and write XMGR header
       OPEN (UNIT=iunit, FILE=filename, FORM='formatted', STATUS='unknown', ERR=1)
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
    DO interpolation_order = 0,2
       CALL CPU_TIME( t0(interpolation_order) )
       CALL interpolate( u, du, nwlt, n_var, &
            x_size, points, interpolation_order, var_size, var, res )
       CALL CPU_TIME( t1(interpolation_order) )
       DO j=1, n_var
          DO i=1,x_size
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
    PAUSE


    ! error handling
    RETURN
1   PRINT *, 'ERROR while opening file:', filename
    STOP 'in user_interpolate'

  END SUBROUTINE user_interpolate


END MODULE user_case
