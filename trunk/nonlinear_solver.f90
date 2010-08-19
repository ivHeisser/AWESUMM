!--AUTHOR: Jahrul Alam
!  Dec 2006
!
! NONLINEAR_FASJ:  The algorithm was developed in
!
!        A SPACE-TIME WAVELET METHOD FOR TURBULENCE
!        PhD thesis by Jahrul Alam (2006)
!        McMaster University, Canada.
!
! NONLINEAR_FAS:   The above algorithm was modified using a pseudo-krylov method.
!
!        A multilevel adaptive wavelet method for nonlinear boundary value problem
!        Computer methods in applied mechanics and engineering (submitted)
!        Jahrul Alam, Nicholas Kevlahan, and Oleg Vasilyev
! 
!--------------------
! TEST cases: CASE nonlinear4 is a steady state Helmholtz system. 
!  cases of time dependent examples with Boussinesq approximation
!  are being tested
!
! 
! There are some boundary condition issues, particularly with non-homogeneous case
! Neumann BC converges for some test cases.
!
!#define LINSOLVE_TEST
!
MODULE nonlinear
  USE debug_vars  
  USE wlt_trns_mod
  USE wlt_vars
  USE elliptic_vars
  use util_vars, only : dA, sumdA
  use pde, only : wlog
  use input_file_reader
  use parallel
  implicit none

  ! UPDATE 
  ! is a smoother that implements local Newton's method 
  ! in such a way that if the problem is linear that UPDATE becomes JACOBI iteration.

  ! NONLINEAR_JACOBI 
  ! is the FAS solver that uses UPDATE for smoothing and coarse grid solution
  ! 
  ! JFNK_SMOOTHER
  ! This is a PSEUDO-KRYLOV relaxation method. 
  !

  private :: &
  NONLINEAR_FASJ,& ! outer FAS solver with local Newton's method
  NJACOBI_FAS,&    ! inner FAS solver with local Newton's method
  UPDATE,&         ! local Newton's method => Jacobi smoother for linear case

  NONLINEAR_FAS,& ! outer FAS solver with pseudo-krylov smoother
  FAS,&           ! inner FAS solver with pseudo-krylov smoother
  JFNK_SMOOTHER,& ! pseudo-krylov smoother

  ! Frechet derivative
  JACOBIAN,&
  FU,& ! F(u):= f-L(u)

#ifdef LINSOLVE_TEST
  ! A copy of LINSOVE for test purposes
  LINSOLVE,&
  gmres,&
  jacoby,&
  correction_factor,&
  BiCGSTAB,&
  !
#endif
  ! These line search algorithms worked with older version of the nonlinear solver.
  ! These routines may be used in the future, if necessary for convergence
  !
  FAS_LINE_SEARCH_CORRECTION,&
  LINE_SEARCH_CORRECTION,&

  ! old function: may also be defined else where. 
  ! If i_clip is globally available, this should be removed from this module.
  I_CLIP

  integer, private :: nsearch
  LOGICAL, private :: OLEG_CHANGE = .FALSE.
  
  ! key input parameters for the nonlinear solver. 
  ! to be read by nonlinear_solver_input
  public
  integer, private :: presmooth, postsmooth, mgmax, gama, kryp

  !only two public routines
  public :: NONLINEAR_SOLVER_INPUT, NONLINEAR_SOLVER

CONTAINS
  !
  subroutine nonlinear_solver_input()
    implicit none
    !presmooth, postsmooth, and mgmax are added for nonlinear solver. --J. Alam, Dec, 2006
    kryp = 3
    call input_integer ('kry_p',kryp,'default', &
         ' kryp for JFNK')

    gama = 0
    call input_integer ('gama',gama,'default', &
         ' gama')
    if(gama < 0 .or. gama > 2) stop 'ERROR: invalid choice of gama.'
    presmooth = 2
    call input_integer ('presmooth',presmooth,'default', &
         ' presmooth ')
    
    postsmooth = 2
    call input_integer ('postsmooth',postsmooth,'default', &
         ' postsmooth ')
    
    mgmax = 10
    call input_integer ('mgmax',mgmax,'default', &
         ' mgmax ')
  end subroutine nonlinear_solver_input
  !
  ! This is the main solver that should be called for both linear and nonlinear problems.
  ! For linear problems, this should use extra storage for FAS and 
  ! exctra calculation for Frechet derivative
  !


  subroutine NONLINEAR_SOLVER (uio, fio, tol, nlocal, neq,&
       ! Lulocal is the approximation of L(u)
       ! Lulocal_diag is the diagonal part of J(u) := d(L(u_i))/d(u_i)
       ! Lulocal_diag takes u as argument e.g. see the interface below
       !
       clip, Lulocal, Lulocal_diag,&
       !optional
       METHOD,SCL,verb)
    USE pde, only : tol1,tol2
    implicit none

    integer, intent (IN)                                 :: nlocal, neq
    integer, dimension(neq),intent (inout)               :: clip
    real (pr),                        intent (IN)        :: tol
    real (pr), dimension (nlocal,neq), intent (INOUT)    :: uio
    real (pr), dimension (nlocal,neq), intent (INOUT)    :: fio
    real (pr), dimension (neq), intent (in), optional    :: SCL
    integer,                 intent (IN),optional        :: verb
    character(len=*),                 optional           :: METHOD

    real (pr), parameter                                 :: wess = 1.0e-0_pr
    !e.g. Wesseling 1992 p.169. 

    integer             :: jmin, jmax, m, ie, j
    real (pr), dimension (nlocal,neq,j_lev) :: res
    real (pr), dimension (neq)              :: error, scl_u, scl_f, scl_local, tolh
    real (pr)                                    :: floor_rhs
    real (pr)                                    :: reduction
    real (pr), dimension (nlocal,neq,j_lev) :: ulocal, rhs
    integer, parameter                           :: min_level = 1
    REAL(pr) :: cpu0, cpu1
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE
    real (pr) :: tmp1, tmp2

!!$    call cpu_time(cpu0)
    floor_rhs = 1.e-12_pr
    !
    do ie = 1, neq !L2-norm
       tmp1=sum(fio(:,ie)**2*dA)
       tmp2=sum(uio(:,ie)**2*dA)
       call parallel_global_sum(REAL=tmp1)
       call parallel_global_sum(REAL=tmp2)
       scl_f(ie) = sqrt(tmp1)
       scl_u(ie) = sqrt(tmp2)
    end do
    scl_local = max(scl_u,scl_f)
    if( present(SCL) ) scl_local = max(scl_local,SCL)
    where( scl_local < floor_rhs ) scl_local = 1.0_pr ! 
    tolh = tol * scl_local 
!!$tolh = tol
    ! appropriate pointers should be used instead of this
!!$    ulocal(1:nlocal,1:neq,j_lev) = uio(1:nlocal,1:neq)
!!$    rhs(1:nlocal,1:neq,j_lev) = fio(1:nlocal,1:neq)
    
    if(par_rank == 0) then
       print*,'NONLINEAR SOLVER: Solving L(u) = f on levels ',j_mn, j_lev
       
       print*, 'tolh=',tolh,'tol=',tol
       print*, 'scl_local=',scl_local

       ! Added initial error : -- JA Apr 1, 2009
!!$       res(:,:,j_lev) = fio - reshape (Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
!!$       
!!$       do ie=1,neq
!!$          write(6,'("error:",1x,i1,1x,es11.4,1x,"tolh:",1x,es11.4,1x,"scl_local:",es11.4)') ie, SQRT(SUM(res(:,ie,j_lev)**2*dA)/sumdA) , tolh(ie), scl_local(ie)
!!$       end do
    end if
    
    if(.not. present(METHOD).or.len(trim(METHOD))==0) METHOD="FAS"
    
    select case(METHOD)
    case('HELP')
       if(par_rank==0) then
          write(6,'("USAGE:")')
          write(6,'(5x,"HELP: THIS MESSAGE")')
          write(6,'(5x,"FAS: NONLINEAR AWCM-FAS SOLVER")')
          write(6,'(5x,"NJACOBI: NONLINEAR AWCM-FAS WITH JACOBI SMOOTHING")')
          write(6,'(5x,"JFNK: NEWTON KRYLOV SMOTHER")')
       end if
       stop'----SELECT THE APPROPRIATE SOLVER----------'
       
    case('FAS')
       ! Latest nonlinear solver
       nsearch = 0
       call NONLINEAR_FAS (uio, fio, tolh, j_lev, min_level, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL=scl_local,verb=1)

    case('JFNK')
       ! We can check how the smoother works on a test case.
       ! If FAS does not work, we should first check JFNK
       ! e.g switch SOLVER='FAS' or 'JFNK' in nonlinear4.inp
       !
       CALL JFNK_SMOOTHER (uio, fio, j_lev, nlocal, neq, 1500, HIGH_ORDER, clip, Lulocal, Lulocal_diag,minval(tolh),VERB=1)
    
    case('FASJ')
       !
       ! Recursive routine like NONLINEAR_FAS but UPDATE is used for smoothing.
       !
       call NONLINEAR_FASJ (uio, fio, tolh, j_lev, 1, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL=scl_local,verb=1)
       
    case('UPDATE')
       ! test the local Newton's method
       call Update(uio, fio, j_lev, nlocal, neq, 500, LOW_ORDER, clip, Lulocal, Lulocal_diag,verb=1)

#ifdef LINSOLVE_TEST
    case('LINSOLVE')
       ! This is how we can test Linsolve, but this is not well tested.
       ! I tested with some cases to justify if nonlinear_solver(....) 
       ! workes with linear problems.
       call LINSOLVE (uio, fio, tol1, nlocal, neq, clip, Lulocal, Lulocal_diag, SCL=scl_local)
#endif
    end select
!!$    call cpu_time(cpu1)
!!$    if(par_rank==0)&
!!$         write (6,'(5x,"V-cycle iterations used",i2," line searching, cpu time=",es11.4/)') nsearch, cpu1-cpu0
  end subroutine NONLINEAR_SOLVER
  !
  ! Nonlinear solver: (2009 March 17) --J.Alam
  !                 FAS is implemented using a krylov type approach
  !                 for smoothing with higher order stencil
  !
  subroutine NONLINEAR_FAS (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL,verb)
    implicit none
    integer,                          intent (IN)    :: nlocal, neq
    integer,                          intent (IN)    :: jmin, jmax
    integer, dimension(neq),     intent (inout) :: clip
    real (pr), dimension(neq),     intent (IN)    :: tolh
    real (pr), dimension (nlocal,neq), intent (INOUT) :: uio
    real (pr), dimension (nlocal,neq), intent (INOUT) :: fio
    real (pr), dimension (neq), intent (in), optional :: SCL
    integer, optional :: verb
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE
    integer :: ii, ie, k, j, m, shift
    integer, dimension(neq) :: noclip
    real(pr),dimension(neq) :: error, error0, scl_local, scl_u, scl_f
    real(pr), dimension(nlocal,neq) :: res, v, ulocal, rhs
    real(pr), dimension(nlocal,neq) :: res_tmp
    real(pr)        :: reduction, reduction0, cpu0,cpu1
    integer,   dimension (jmax)                 :: iclip
    real (pr) :: tmp1, tmp2, u_clip
    
    if( present(SCL) ) then 
       scl_local = SCL
    else
       do ie = 1, neq
          tmp1 = sum(fio(:,ie)**2*dA)
          tmp2 = sum(uio(:,ie)**2*dA)
          call parallel_global_sum(REAL=tmp1)
          call parallel_global_sum(REAL=tmp2)
          scl_f(ie) = sqrt(tmp1)
          scl_u(ie) = sqrt(tmp2)
       end do
       scl_local = max(scl_u,scl_f)
       !if( present(SCL) ) scl_local = max(scl_local,SCL)
       where(scl_local < 1.0e-12_pr) scl_local = 1.0_pr
    end if
    
    if(present(VERB) .and. VERB==1 .and. jmax==j_lev) then
       if(par_rank==0) then
          write(6,'(/)')
          write(6,'(15x,"NONLINEAR_FAS")')
          write(6,'(7x,"Iteration",5x,"Residual",8x,"Relative Res.",3x,"reduction factor")')
       end if
    end if
    k=0
    res = fio - reshape (Lulocal (jmax, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
    do ie=1,neq
       tmp1=SUM(res(:,ie)**2*dA)
       call parallel_global_sum(REAL=tmp1)
       error0(ie) = SQRT(tmp1/sumdA)
       !print*,error0(ie)
    end do

    reduction0=0.0_pr
    do 
       k=k+1
       call FAS (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL=scl_local,verb=0)

       res = fio - reshape (Lulocal (jmax, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
       DO ie=1, neq
          !clipping the solution for ie variable
          IF(clip(ie)==1) then
             u_clip = res(1,ie)
             call parallel_broadcast(REAL=u_clip)
             res(1:nlocal,ie)= res(1:nlocal,ie)-u_clip
          end IF
       END DO
       do ie=1,neq
          !Apr 10, 2009
          !Neumann BC issue: 
          !converges on internal points only
          tmp1=SUM(res(1:Nwlt_lev(jmax,1),ie)**2*dA)/sumdA
          tmp2=SUM(res(1:Nwlt_lev(jmax,0),ie)**2*dA)/sumdA
          call parallel_global_sum(REAL=tmp1)
          call parallel_global_sum(REAL=tmp2)
          if(SQRT(tmp1) > SQRT(tmp2)) then
          
             error(ie) = SQRT(tmp2)
          else
             error(ie) = SQRT(tmp1)
          end if
          !print*,error(ie)
       end do

       reduction = sqrt(sum(error0**2))/sqrt(sum(error**2))
       if(par_rank==0) write (6,'(5x, i5, 2(8x, es11.4), 5x, es9.2)') k, maxval(error), maxval(error/maxval(scl_local)), reduction
       if(sum(error)/neq <= sum(tolh)/neq) exit
       !july 4, 2009
       if(1.0_pr/reduction <= minval(tolh)) then
!!$       if(any(1.0_pr/reduction <= tolh)) then
          if(par_rank==0) write(6,'(5x, "WARNNING: reduction < tolerance")')
          exit
       end if
       if(k > mgmax) then
          if(par_rank==0) write(6,'(5x, "WARNNING: residual > tolerance")')
          exit
       end if
       if(reduction0 >= reduction) then
          ! line search algorithm should used in this case
          !
          if(par_rank==0) write(6,'(5x, "WARNNING: residual is not reduced")')
          exit
       end if
       reduction0=reduction
    end do
  END subroutine NONLINEAR_FAS
  !
  recursive subroutine FAS (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL,verb)
    implicit none
    integer,                          intent (IN)    :: nlocal, neq
    integer,                          intent (IN)    :: jmin, jmax
    integer, dimension(neq),     intent (inout) :: clip
    real (pr), dimension(neq),     intent (IN)    :: tolh
    real (pr), dimension (nlocal,neq), intent (INOUT) :: uio
    real (pr), dimension (nlocal,neq), intent (INOUT) :: fio
    real (pr), dimension (neq), intent (in), optional :: SCL
    integer, optional :: verb
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE
    !integer, parameter :: gama = 2 ! 1 V-cycle, 2 W-cycle (1 is faster for now)
    integer :: ii, ie, k, j, m, shift
    real(pr),dimension(neq) :: error, error0
    real(pr), dimension(nlocal,neq) :: res, v, rhs, ulocal

    if(jmax == jmin) then
       CALL JFNK_SMOOTHER (uio, fio, jmax, nlocal, neq, 10, HIGH_ORDER, clip, Lulocal, Lulocal_diag,tol=5.0e-9_pr,VERB=0)
    else

       if(presmooth>0) then
          CALL JFNK_SMOOTHER (uio, fio, jmax, nlocal, neq, presmooth, HIGH_ORDER, clip, Lulocal, Lulocal_diag,tol=maxval(tolh),VERB=0)
       end if
       res = fio - reshape (Lulocal (jmax, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
       
       v = uio
       j=jmax-1
       call wlt_interpolate(res(1:nlocal,1:neq), neq, 1, neq, jmax, j, nlocal, LOW_ORDER, internal)
       call wlt_interpolate(v(1:nlocal,1:neq), neq, 1, neq, jmax, j, nlocal, LOW_ORDER, internal)
       m  = Nwlt_lev(j,1)
       
       rhs(1:m,1:neq) = res(1:m,1:neq) + reshape (Lulocal (j, v(1:m,1:neq), m, neq, HIGH_ORDER), (/m,neq/) )

       !save restricted solution
       ulocal(1:m,1:neq)=v(1:m,1:neq)
       
       if(gama==0) then
          CALL JFNK_SMOOTHER (v(1:m,1:neq), rhs(1:m,1:neq), j, m, neq, 2, HIGH_ORDER, clip, Lulocal, Lulocal_diag,tol=1.0e-7_pr,VERB=0)
       else
          do ii=1,gama
             call FAS (v(1:m,1:neq), rhs(1:m,1:neq), tolh, j, jmin, m, neq, clip, Lulocal, Lulocal_diag,SCL,verb=0)
          end do
       end if
       !error = computed - restricted
       v(1:m,1:neq) = v(1:m,1:neq) - ulocal(1:m,1:neq)

       call wlt_interpolate(v(:,1:neq), neq, 1, neq, j, jmax, nlocal, LOW_ORDER, normal)
       
       m  = Nwlt_lev(jmax,1)
       
       uio(1:m,1:neq) = uio(1:m,1:neq) + w2 * v(1:m,1:neq)

       if(postsmooth > 0) then
          CALL JFNK_SMOOTHER (uio, fio, jmax, m, neq, postsmooth, HIGH_ORDER, clip, Lulocal, Lulocal_diag,tol=maxval(tolh),VERB=0)
       end if
       
       
    end if

  END subroutine FAS
  !
  SUBROUTINE JFNK_SMOOTHER (psi, b_loc, jlev, nlocal, neq, kry, meth, clip, Lulocal, Lulocal_diag, tol, VERB)
    !--Smooths a nonlinear system of the form L(u) = b, using a Krylov method
    USE precision
    USE elliptic_vars
    USE pde
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, kry, nlocal, neq, meth
    INTEGER, DIMENSION(neq), INTENT(IN):: clip
    INTEGER :: i, j, info, kryh, ntotal, ie, shift
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN) :: b_loc
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: psi
    real (pr), intent(in) :: tol
    integer, intent(in), optional :: VERB

    !integer, parameter :: kryp = 8
    REAL (pr), DIMENSION (nlocal*neq) :: w, res
    REAL (pr), DIMENSION (nlocal*neq, kryp+1) :: v 
    REAL (pr), DIMENSION (nlocal*neq) :: sk, bb
    REAL (pr), DIMENSION (kryp+1, kryp) :: hess
    REAL (pr)                         :: hess_last
    REAL (pr), DIMENSION (kryp+1) :: e1
    REAL (pr) :: beta_loc, scl_local
    REAL (pr), DIMENSION (kryp+(kryp+1)*32) :: work
    REAL (pr), DIMENSION (nlocal*neq) :: JAC_diag ! local result of Lulocal_diag
    INTEGER :: iclip,ii,k
    INTEGER :: nlocal_global
    REAL(pr) :: tmp1, tmp2, tmp3, u_clip

    REAL (pr), DIMENSION (nlocal*neq) :: JAC
    real (pr) :: err0, ak

    INTERFACE 
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    if(par_rank==0) then
       if(present(VERB) .and. VERB==1) then
          write(6,'(/)')
          write(6,'(15x,"NEWTON KRYLOV SMOOTHER",1x,"LEVEL=",i1)') jlev
          write(6,'(7x,"Iteration",5x,"Residual",5x,"Relative Res.")')
       end if
    end if
    ! Solve J(uk)v=f-L(uk)
    ! Let bb := b-A(u)
    ii=0

    bb = Fu (Lulocal, jlev, psi, b_loc, nlocal, neq, meth)

    err0=maxval(abs(bb))

    do !while(maxval(abs(bb))/maxval(abs(b_loc)) > tol)
       ii=ii+1
       ! Solve linear model: J*s_k = bb
       ! Newton error
!!$       sk = 0.0_pr
       ! RHS of linear model
       bb = Fu (Lulocal, jlev, psi, b_loc, nlocal, neq, meth)

       iclip = i_clip(jlev)
       DO ie=1, neq
          shift=(ie-1)*nlocal
          !      This clipping is up-to-date as of Jan, 31st, 2008.
          IF(clip(ie) == 1) then
             u_clip = bb(shift+iclip)
             call parallel_broadcast(REAL=u_clip)
             bb(shift+1:ie*nlocal)= bb(shift+1:ie*nlocal)-u_clip
          end IF
       END DO

       if(par_rank == 0) then
          if(present(VERB) .and. VERB==1) then
             write(6,'(7x,i5,2(5x,es11.4))') ii,maxval(abs(bb)),maxval(abs(bb))/maxval(abs(b_loc))
!!$             write(6,'(" ")')
!!$             do ie=1,neq
!!$                shift=(ie-1)*nlocal
!!$                write(6,'(7x,i1,5x,es11.4)',advance='no')ie, maxval(abs(bb(shift+1:shift+nlocal)))
!!$             end do
!!$             write(6,'(" ")')
!!$             write(6,'(" ")')
          end if
       end if
       sk = 0.0_pr
       if(ii > kry) exit

       if(maxval(abs(bb))/maxval(abs(b_loc)) < tol) exit
       if(maxval(abs(bb)) < tol) exit

       DO ie=1, neq
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          IF(clip(ie) == 1) then
             !      This clipping is up-to-date as of Jan, 31st, 2008.
             !  checked on Aug 17, 2009 for pressure solver with NBC.
             u_clip = bb(shift+iclip) 
             call parallel_broadcast(REAL=u_clip) 
             bb(shift+1:ie*nlocal)= bb(shift+1:ie*nlocal)-u_clip
          end IF
       END DO

       nlocal_global = nlocal
       tmp1 = SUM(sk(:)**2)
       tmp2 = SUM(bb(:)**2)
#ifdef MULTIPROC
       CALL parallel_global_sum( INTEGER=nlocal_global )
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
#endif

       scl_local =  MAX(SQRT(tmp1/REAL(nlocal_global*neq,pr)),SQRT(tmp2/REAL(nlocal_global*neq,pr)),1.e-12_pr)

       ! The implementation of the algorithm below is underway. 
       ! Currently, an approach similar to GMRESS method is used.
       ! There are two issues with the following implementation:
       ! (1) cost is higher than theoretical estimate
       ! (2) implementation of boundary conditions are case dependent
       !     both Dirichlet and Neumann BC fail within the following code.
       !
       ntotal = nlocal*neq
       kryh = kryp !(=2)
       hess_last = HUGE(hess_last) !set hass_last to max possile value
       !
       !
       JAC_diag = Lulocal_diag(jlev, psi, nlocal, neq, meth)
       !
       res = 0.0_pr
       !
       JAC = Jacobian (Lulocal, jlev, psi, sk, nlocal, neq, meth)
       res = ( bb - JAC ) / Lulocal_diag(jlev, psi, nlocal, neq, meth) !JAC_diag
       !
       tmp1 = DOT_PRODUCT (res, res)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
#endif
       beta_loc = SQRT ( tmp1 )
       !
       hess = 0.0_pr
       w    = 0.0_pr
       v    = 0.0_pr
       v(:,1) = res / MAX(beta_loc,1.0e-24_pr) 
       j = 1 
       !
       DO WHILE( j <= kryh ) 
          !
          w = Jacobian (Lulocal, jlev, psi, v(:,j), nlocal, neq, meth) / JAC_diag
          !
          !
          DO i = 1, j
             hess (i,j) = DOT_PRODUCT (v(:,i), w)
#ifdef MULTIPROC
             CALL parallel_global_sum( REAL=hess (i,j) )
#endif
             !             
             w = w - v(:,i) * hess(i,j) 
          END DO

          tmp1 = DOT_PRODUCT (w, w)
#ifdef MULTIPROC
          CALL parallel_global_sum( REAL=tmp1 )
#endif
          hess(j+1,j) = SQRT ( tmp1 )

          IF(hess(j+1,j) > tol_gmres * scl_local .AND. .NOT. ( tol_gmres_stop_if_larger .AND. hess(j+1,j) > hess_last)  )  THEN
             v(:,j+1) = w / hess (j+1,j)
          ELSE
             IF( hess(j+1,j) > hess_last ) then
                if (par_rank==0) PRINT *,'Exiting iteration hess(j+1,j) > hess_last'
             end IF
             v(:,j+1) = 0.0_pr
             kryh=j
          END IF
          hess_last = hess(j+1,j) ! save last error criterion

          IF(present(VERB) .and. VERB==11.and. par_rank==0) WRITE (*,'("Krylov it = ",I4 ," Err = ",  es21.11 )') j, hess(j+1,j)
          j = j+1

       END DO
       e1 = 0.0_pr ; e1(1) = beta_loc

       !
       CALL DGELS ('N', kryh+1, kryh, 1, hess, kryp+1, e1, kryp+1, work, kryp+(kryp+1)*32, info)


       IF (info /=0 .and. par_rank==0) WRITE (6,'(i3)') info

       ! find the vector Sk - search direction
       sk = sk + MATMUL (v(1:nlocal*neq,1:kryh), e1(1:kryh))
       DO ie=1, neq
          shift=(ie-1)*nlocal
          ! ensure Dirichelet BC
          !sk(shift+Nwlt_lev(jlev,0)+1:shift+Nwlt_lev(jlev,1)) = -psi(shift+Nwlt_lev(jlev,0)+1:shift+Nwlt_lev(jlev,1)) + b_loc(shift+Nwlt_lev(jlev,0)+1:shift+Nwlt_lev(jlev,1))
          !print*, maxval(abs(sk(shift+Nwlt_lev(jlev,0)+1:shift+Nwlt_lev(jlev,1))))
          ! Work in progress
          ! Dirichlet BC must be ensured from the above krylov iteration.
          ! This loop must be commented out for Neumann BC
          ! TODO - this must be a bug, may be in the case file.
          !        the algorithm enusures BC without this loop
       end DO

       if(present(VERB) .and. VERB==10) then
          if(par_rank==0)&
               print*,'Error of linear model', maxval(abs(bb - Jacobian (Lulocal, jlev, psi, sk, nlocal, neq, meth)))
       end if

       !Newton correction
       ak=1.0_pr
       ! ak must be calculated from a line search algorithm.
       ! e.g. the wolfe condition or the goldstein condition
       ! the following call is incosistent with latest solver.
       !call LINE_SEARCH_CORRECTION(psi, b_loc, sk, nlocal, neq, Lulocal)
       DO ie=1, neq
          shift=(ie-1)*nlocal
          psi(shift+1:shift+Nwlt_lev(jlev,1)) = psi(shift+1:shift+Nwlt_lev(jlev,1)) + ak*sk(shift+1:shift+Nwlt_lev(jlev,1))
       END DO
       ! J. Alam: Aug 2010. BC has been checked. 
       !          Mathematical analysis indicates that correct BC 
       !          should be the result of above algorithm. 
       !          This does not happen, which "may" be a bug, 
       !          though there is a little chance that BC is broken
       !          by the Krylov method. 
       !          Should retain the following code.
       ! A temporary solution: J. Alam Dec 2009
       ! Use one step of inexact local Newton's method. 
       ! This should result in right boundary values in the case of Dirichlet BC.
       psi = psi + (b_loc - Lulocal (jlev, psi, nlocal, neq, meth))/Lulocal_diag(jlev, psi, nlocal, neq, meth)
       
       !March 22, 2009:
       ! the following cliping introduces small error in the boundary for case nonlinear4 with DBC
       DO ie=1, neq
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
       END DO
    end do

  END SUBROUTINE JFNK_SMOOTHER
  !

  !
  FUNCTION Jacobian (Lulocal, jlev, uio, vv, nlocal, neq, meth)
    USE sizes
    use wlt_trns_util_mod
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: vv
    REAL (pr), DIMENSION (nlocal*neq) :: Jacobian

    REAL (pr), DIMENSION (nlocal*neq) :: v_local
    real (pr)                         :: epsJ != 1.0e-8_pr
    interface
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
    end interface

    integer,dimension(neq) :: shift
    INTEGER :: i, ie, ii, nb, stag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal*neq) :: Luloc, vvloc

    ! epsJ can be calculated dynamically e.g. Knoll and Keyes (JCP 193(2) 2004)
    ! epsJ is about sqrt(C*machine precision), where C is found from some measure of error.
    ! TODO: an individual epsJ for individual component of uio.
    if(maxval(abs(uio))==0.0_pr) then
       epsJ=1.0e-8_pr
    else
       epsJ=max(1.0e-11_pr,sum(1.0e-8_pr*abs(uio))/nlocal/dot_product(uio,uio))
    end if

!!$    print*, epsJ; pause
    !epsJ = 1.0e-8_pr ! use a default value

    Jacobian = - Lulocal (jlev, uio, nlocal, neq, meth)/epsJ
    v_local = uio + epsJ*vv
    Jacobian = Jacobian + Lulocal (jlev, v_local, nlocal, neq, meth)/epsJ
    
    ! J. Alam: Dec 2009
    ! the problem with Neumann condition is related to the following code
    ! for the latest solver, which is under development
    ! Work in progress..... J. Alam 08162010.
    ! Want to solve    L(u)=f -- internal
    !                  B(u)=g -- boundary,
    ! where L is nonlinear and B is linear.
    ! The linear model reads: J(uk)v=f-L(uk) -- internal
    !                         B(v) = g-B(uk) -- boundary
    ! J(uk)v is calculated above e.g. JFNK method.
    ! Want to implement J(uk)v=L(v) on a boundary
    ! This would result in
    !                   L(uk+1)=L(uk)+L(v)=L(uk)+f-L(v)=f
    ! since             J(uk)v=f-L(uk) is solved for v
    ! Calculate L(uk) for the use on boundaries.
    !           L(uk) = uk for Dirichlet BC
    !           L(uk) = B(uk) for Neumann BC
    Luloc = Lulocal (jlev, vv, nlocal, neq, meth)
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
                   ! Ymin face (entire face) 
                   !Dirichlet conditions
                   Jacobian(shift(ie)+iloc(1:nloc)) = Luloc(shift(ie)+iloc(1:nloc)) 
                ELSE IF( ALL( face == (/1,0,0/) ) ) THEN

                   ! Ymax face (entire face) 
                   !Dirichlet conditions
                   Jacobian(shift(ie)+iloc(1:nloc)) = Luloc(shift(ie)+iloc(1:nloc)) 
                ELSE IF( ALL( face(2:dim) == (/-1,0/) ) ) THEN
                   ! ?Xmin face, edges || to X only, no corners
                   !Dirichlet conditions
                   Jacobian(shift(ie)+iloc(1:nloc)) = Luloc(shift(ie)+iloc(1:nloc)) 
                ELSE IF( ALL( face(2:dim) == (/1,0/) ) ) THEN
                   ! ?Xmax face, edges || to X only, no corners
                   !Dirichlet conditions
                   Jacobian(shift(ie)+iloc(1:nloc)) = Luloc(shift(ie)+iloc(1:nloc)) 
                ELSE IF( face(3) == -1 ) THEN  
                   ! Zmin face, no edges, no corners
                   !Dirichlet conditions
                   Jacobian(shift(ie)+iloc(1:nloc)) = Luloc(shift(ie)+iloc(1:nloc)) 
                ELSE IF( face(3) == 1 ) THEN  
                   ! Zmax face, no edges, no corners
                   !Dirichlet conditions
                   Jacobian(shift(ie)+iloc(1:nloc)) = Luloc(shift(ie)+iloc(1:nloc)) 
                END IF
             END IF
          END IF
       END DO
    END DO


  END FUNCTION Jacobian

  FUNCTION Fu (Lulocal, jlev, uio, vv, nlocal, neq, meth)
    USE sizes
    use wlt_trns_util_mod
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: uio ! u for L(u)
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN) :: vv ! f for L(u)=f
    REAL (pr), DIMENSION (nlocal*neq) :: Fu

    REAL (pr), DIMENSION (nlocal*neq) :: v_local
    real (pr), parameter  :: epsJ = 1.0e-5_pr
    interface
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
    end interface

    integer,dimension(neq) :: shift
    INTEGER :: i, ie, ii, nb, stag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    real (pr), parameter :: gam=1.0_pr
    real (pr) :: tau, tbeg
    REAL (pr), DIMENSION (nlocal*neq) :: uu

    Fu = vv - Lulocal (jlev, uio, nlocal, neq, meth)

    !J. Alam (Aug 2010)
    !      Fu should be g-B(uk) on a boundary, where
    !      B(u)=g is the boundary condition.
    !      TODO: the following code can be removed safely!!
    !
    ! work in progress: inconsistent with non-homogeneous BC
!!$    DO ie = 1, neq
!!$       shift(ie) = (ie-1)*nlocal
!!$       !--Go through all Boundary points that are specified
!!$       i_p_face(0) = 1
!!$       DO i=1,dim
!!$          i_p_face(i) = i_p_face(i-1)*3
!!$       END DO
!!$       DO face_type = 0, 3**dim - 1
!!$          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
!!$             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
!!$             IF(nloc > 0 ) THEN 
!!$                IF( face(1) == -1  ) THEN
!!$                   ! Ymin face (entire face) 
!!$                   !Dirichlet conditions
!!$                   Fu(shift(ie)+iloc(1:nloc)) = 0.0_pr
!!$                ELSE IF( face(1) == 1 ) THEN
!!$                   ! Ymax face (entire face) 
!!$                   !Dirichlet conditions
!!$                   Fu(shift(ie)+iloc(1:nloc)) = 0.0_pr
!!$                ELSE IF( ALL( face(1:2) == (/0,-1/) ) ) THEN
!!$                   ! ?Xmin face, edges || to X only, no corners
!!$                   !Dirichlet conditions
!!$                   Fu(shift(ie)+iloc(1:nloc)) = 0.0_pr
!!$                ELSE IF( ALL( face(1:2) == (/0,1/) ) ) THEN
!!$                   ! ?Xmax face, edges || to X only, no corners
!!$                   !Dirichlet conditions
!!$                   Fu(shift(ie)+iloc(1:nloc)) =  0.0_pr
!!$                ELSE IF( ALL( face == (/0,0,-1/) ) ) THEN
!!$                   ! Zmin face, no edges, no corners
!!$                   !Dirichlet conditions
!!$                   Fu(shift(ie)+iloc(1:nloc)) = 0.0_pr
!!$                ELSE IF( ALL( face == (/0,0,1/) ) ) THEN
!!$                   ! Zmax face, no edges, no corners
!!$                   !Dirichlet conditions
!!$                   Fu(shift(ie)+iloc(1:nloc)) = 0.0_pr
!!$                END IF
!!$             END IF
!!$          END IF
!!$       END DO
!!$    END DO


  END FUNCTION Fu

  ! Nonlinear solver: (2009 March 17) --JA
  !   FAS is implemented using a local Newton method
  !       for smoothing with higher order stencil
  !                 
  subroutine NONLINEAR_FASJ (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL,verb)
    implicit none
    integer,                          intent (IN)    :: nlocal, neq
    integer,                          intent (IN)    :: jmin, jmax
    integer, dimension(neq),     intent (inout) :: clip
    real (pr), dimension(neq),     intent (IN)    :: tolh
    real (pr), dimension (nlocal,neq), intent (INOUT) :: uio
    real (pr), dimension (nlocal,neq), intent (INOUT) :: fio
    real (pr), dimension (neq), intent (in), optional :: SCL
    integer, optional :: verb
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE
    integer :: ii, ie, k, j, m, shift
    integer, dimension(neq) :: noclip
    real(pr),dimension(neq) :: error, error0, scl_local, scl_u, scl_f
    real(pr), dimension(nlocal,neq) :: res, v, ulocal, rhs
    real(pr), dimension(nlocal,neq) :: res_tmp
    real(pr)        :: reduction, reduction0, cpu0,cpu1
    integer,   dimension (jmax)                 :: iclip

    
    do ie = 1, neq
       scl_f(ie) = maxval(abs(fio(:,ie)))!sqrt(sum(fio(:,ie)**2*dA))
       scl_u(ie) = maxval(abs(uio(:,ie)))!sqrt(sum(uio(:,ie)**2*dA))
    end do
    scl_local = max(scl_u,scl_f)
    if( present(SCL) ) scl_local = max(scl_local,SCL)
    where(scl_local < 1.0e-12_pr) scl_local = 1.0_pr

    if(present(VERB) .and. VERB==1 .and. jmax==j_lev) then
       write(6,'(/)')
       write(6,'(15x,"NONLINEAR_FASJ")')
       write(6,'(7x,"Iteration",5x,"Residual",8x,"Relative Res.",3x,"reduction factor")')
    end if
    k=0
    res = fio - reshape (Lulocal (jmax, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
    do ie=1,neq
       error0(ie) = SQRT(SUM(res(:,ie)**2*dA)/sumdA)
       !print*,error0(ie)
    end do

    reduction0=0.0_pr
    do 
       k=k+1
       call NJACOBI_FAS (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL=scl_local,verb=0)

       res = fio - reshape (Lulocal (jmax, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
       DO ie=1, neq
          !clipping the solution for ie variable
          IF(clip(ie)==1) res(1:nlocal,ie)= res(1:nlocal,ie)-res(1,ie)
       END DO
       do ie=1,neq
          error(ie) = SQRT(SUM(res(:,ie)**2*dA)/sumdA)
          !print*,error(ie)
       end do

       reduction = sqrt(sum(error0**2))/sqrt(sum(error**2))
       write (6,'(5x, i5, 2(8x, es11.4), 5x, i10)') k, maxval(error), maxval(error/maxval(scl_local)), floor(reduction)
       if(sum(error)/neq <= sum(tolh)/neq) exit
       if(1.0_pr/reduction <= minval(tolh)) then
!!$       if(any(1.0_pr/reduction <= tolh)) then
          if(par_rank==0) write(6,'(5x, "WARNNING: reduction < tolerance")')
          exit
       end if
       if(k > mgmax) then
          write(6,'(5x, "WARNNING: residual > tolerance")')
          exit
       end if
       if(reduction0 >= reduction) then
          write(6,'(5x, "WARNNING: residual is not reduced")')
          exit
       end if
       reduction0=reduction
    end do
  END subroutine NONLINEAR_FASJ
  !
  ! FAS with nonlinear Jacobi as smoother
  recursive subroutine NJACOBI_FAS (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL,verb)
    implicit none
    integer,                          intent (IN)    :: nlocal, neq
    integer,                          intent (IN)    :: jmin, jmax
    integer, dimension(neq),     intent (inout) :: clip
    real (pr), dimension(neq),     intent (IN)    :: tolh
    real (pr), dimension (nlocal,neq), intent (INOUT) :: uio
    real (pr), dimension (nlocal,neq), intent (INOUT) :: fio
    real (pr), dimension (neq), intent (in), optional :: SCL
    integer, optional :: verb
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE
    integer, parameter :: gama = 1
    integer :: ii, ie, k, j, m, shift
    integer, dimension(neq) :: noclip
    real(pr),dimension(neq) :: error, error0!, tolh!, scl_local
    real(pr), dimension(nlocal,neq) :: res, v, ulocal, rhs
    real(pr), dimension(nlocal,neq) :: res_tmp
    real(pr)        :: reduction, cpu0,cpu1
    integer,   dimension (jmax)                 :: iclip

    if(jmax == jmin) then
       CALL UPDATE(uio, fio, jmax, nlocal, neq, 10, HIGH_ORDER, clip, Lulocal, Lulocal_diag, VERB=0)
    else

       if(presmooth>0) then
          CALL UPDATE(uio, fio, jmax, nlocal, neq, presmooth, HIGH_ORDER, clip, Lulocal, Lulocal_diag, VERB=0)
       end if
       res = fio - reshape (Lulocal (jmax, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
       
       v = uio
       j=jmax-1
       call wlt_interpolate(res(1:nlocal,1:neq), neq, 1, neq, jmax, j, nlocal, LOW_ORDER, internal)
       call wlt_interpolate(v(1:nlocal,1:neq), neq, 1, neq, jmax, j, nlocal, LOW_ORDER, internal)
       m  = Nwlt_lev(j,1)
       
       rhs(1:m,1:neq) = res(1:m,1:neq) + reshape (Lulocal (j, v(1:m,1:neq), m, neq, HIGH_ORDER), (/m,neq/) )
       
       !save restricted solution
       ulocal(1:m,1:neq)=v(1:m,1:neq)
       
       do ii=1,gama
          call NJACOBI_FAS (v(1:m,1:neq), rhs(1:m,1:neq), tolh, j, jmin, m, neq, clip, Lulocal, Lulocal_diag,SCL,verb=0)
          !CALL JFNK_SMOOTHER (v(1:m,1:neq), rhs(1:m,1:neq), j, m, neq, 2, HIGH_ORDER, clip, Lulocal, Lulocal_diag,tol=maxval(tolh),VERB=1)
       end do
       
       !error = computed - restricted
       v(1:m,1:neq) = v(1:m,1:neq) - ulocal(1:m,1:neq)

       call wlt_interpolate(v(:,1:neq), neq, 1, neq, j, jmax, nlocal, LOW_ORDER, normal)
       
       m  = Nwlt_lev(jmax,1)
       
       uio(1:m,1:neq) = uio(1:m,1:neq) + w2 * v(1:m,1:neq)

       if(postsmooth > 0) then
          CALL UPDATE(uio, fio, jmax, m, neq, postsmooth, HIGH_ORDER, clip, Lulocal, Lulocal_diag, VERB=0)
       end if
       
       
    end if

  END subroutine NJACOBI_FAS

  subroutine UPDATE(uio, fio, jlev, nlocal, neq, len, meth, clip, Lulocal, Lulocal_diag, verb)
    use precision
    use sizes
    use elliptic_vars
    use share_consts
    use pde, only : tol1
    implicit none
    integer, intent(IN)                                         :: nlocal
    integer, intent(IN)                                         :: neq
    integer, intent(IN)                                         :: jlev
    integer, intent(IN)                                         :: len
    integer, intent(IN)                                         :: meth
    integer, dimension (neq), intent (in)                  :: clip
    integer, intent(IN), optional                               :: verb
    real (pr), dimension (1:nlocal*neq), intent (INOUT)    :: uio
    real (pr), dimension (1:nlocal*neq), intent (IN)       :: fio

    !--Local vaiables
    real (pr) :: u_clip
    integer :: ie, k, shift, i, iclip
    real (pr), dimension (1:nlocal*neq)                    :: res
    real (pr)                                                   :: tol
    real (pr)                                                   :: error, error0, ratio
    REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag_save
    logical            :: BND
    interface
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    end interface

    iclip = i_clip(jlev)
    Lulocal_diag_save = Lulocal_diag (jlev, uio, nlocal, neq, meth)
    tol = 5.e-09_pr
    tol = max(tol,tol1)

    DO ie=1, neq
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) then 
          u_clip = uio(shift+iclip)
          call parallel_broadcast(REAL=u_clip)
          uio(shift+1:ie*nlocal)= uio(shift+1:ie*nlocal)-u_clip
       end IF
    END DO

    BND = (Nwlt_lev(jlev,1) > Nwlt_lev(jlev,0))

    k=1
    res = fio - Lulocal (jlev, uio, nlocal, neq, meth)

    error0 = SQRT(dot_product(res,res)/nlocal/neq)
!!$  error0 = maxval(abs(res))/nlocal/neq
    error=error0

    error = 100.0_pr
    do while(error > tol .and. k <= len)

       ! updating booundary points
       IF(BND) THEN
          Lulocal_diag_save = Lulocal_diag (jlev, uio, nlocal, neq, meth)
          
          res = ( fio - Lulocal (jlev, uio, nlocal, neq, meth) ) / Lulocal_diag_save
          
          DO ie=1, neq
             shift=(ie-1)*nlocal
             ! updating boundary points
             uio(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=uio(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w3*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
          END DO
          
          DO ie=1, neq
             shift=(ie-1)*nlocal
             !clipping the solution for ie variable
             IF(clip(ie) == 1) uio(shift+1:ie*nlocal)= uio(shift+1:ie*nlocal)-uio(shift+iclip) 
          END DO
          
          
       END IF
       
       Lulocal_diag_save = Lulocal_diag (jlev, uio, nlocal, neq, meth)
       res = ( fio - Lulocal (jlev, uio, nlocal, neq, meth) ) / Lulocal_diag_save
       
       DO ie=1, neq
          shift=(ie-1)*nlocal
          ! updating internal points
          uio(shift+1:shift+Nwlt_lev(jlev,0))=uio(shift+1:shift+Nwlt_lev(jlev,0)) + w2*res(shift+1:shift+Nwlt_lev(jlev,0))
          END DO

    DO ie=1, neq
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) then 
          u_clip = uio(shift+iclip)
          call parallel_broadcast(REAL=u_clip)
          uio(shift+1:ie*nlocal)= uio(shift+1:ie*nlocal)-u_clip
       end IF
    END DO

       res = ( fio - Lulocal (jlev, uio, nlocal, neq, meth) ) 
     error = SQRT(dot_product(res,res)/nlocal/neq)
!!$       error = maxval(abs(res))/nlocal/neq
       if (SQRT(DOT_PRODUCT(res,res)/nlocal) <= tol) then
          if(present(verb) .and. verb == 1) print*, k
          exit
       end if
       if(present(verb) .and. verb == 1) then
          write (6,'("Update",1x, i5, 5x, es11.4, 5x, i6,"%")') k, error, int((error0-error)/error0*100.0_pr)
       end if
       error0=error
       k=k+1
    END DO

  end subroutine UPDATE
#ifdef ORIGINAL
  subroutine UPDATE(uio, fio, jlev, nlocal, neq, len, meth, clip, Lulocal, Lulocal_diag, verb)
    use precision
    use sizes
    use elliptic_vars
    use share_consts
    use pde, only : tol1
    implicit none
    integer, intent(IN)                                         :: nlocal
    integer, intent(IN)                                         :: neq
    integer, intent(IN)                                         :: jlev
    integer, intent(IN)                                         :: len
    integer, intent(IN)                                         :: meth
    integer, dimension (neq), intent (in)                  :: clip
    integer, intent(IN), optional                               :: verb
    real (pr), dimension (1:nlocal*neq), intent (INOUT)    :: uio
    real (pr), dimension (1:nlocal*neq), intent (IN)       :: fio

    !--Local vaiables
    real (pr) :: u_clip
    integer :: ie, k, shift, i, iclip
    real (pr), dimension (1:nlocal*neq)                    :: res
    real (pr)                                                   :: tol
    real (pr)                                                   :: error, error0, ratio
    REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag_save
    logical            :: BND
    interface
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    end interface

    iclip = i_clip(jlev)
    Lulocal_diag_save = Lulocal_diag (jlev, uio, nlocal, neq, meth)
    tol = 5.e-09_pr
    tol = max(tol,tol1)

    DO ie=1, neq
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) then 
          u_clip = uio(shift+iclip)
          call parallel_broadcast(REAL=u_clip)
          uio(shift+1:ie*nlocal)= uio(shift+1:ie*nlocal)-u_clip
       end IF
    END DO

    BND = (Nwlt_lev(jlev,1) > Nwlt_lev(jlev,0))

    k=1
    res = fio - Lulocal (jlev, uio, nlocal, neq, meth)

    error0 = SQRT(dot_product(res,res)/nlocal/neq)
!!$  error0 = maxval(abs(res))/nlocal/neq
    error=error0

    error = 100.0_pr
    do while(error > tol .and. k <= len)

       ! updating booundary points
       IF(BND) THEN
          Lulocal_diag_save = Lulocal_diag (jlev, uio, nlocal, neq, meth)
          
          res = ( fio - Lulocal (jlev, uio, nlocal, neq, meth) ) / Lulocal_diag_save
          
          DO ie=1, neq
             shift=(ie-1)*nlocal
             ! updating boundary points
             uio(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=uio(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w3*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
          END DO
          
          DO ie=1, neq
             shift=(ie-1)*nlocal
             !clipping the solution for ie variable
             IF(clip(ie) == 1) uio(shift+1:ie*nlocal)= uio(shift+1:ie*nlocal)-uio(shift+iclip) 
          END DO
          
          
       END IF
       
       Lulocal_diag_save = Lulocal_diag (jlev, uio, nlocal, neq, meth)
       res = ( fio - Lulocal (jlev, uio, nlocal, neq, meth) ) / Lulocal_diag_save
       
       DO ie=1, neq
          shift=(ie-1)*nlocal
          ! updating internal points
          uio(shift+1:shift+Nwlt_lev(jlev,0))=uio(shift+1:shift+Nwlt_lev(jlev,0)) + w2*res(shift+1:shift+Nwlt_lev(jlev,0))
          END DO

    DO ie=1, neq
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) then 
          u_clip = uio(shift+iclip)
          call parallel_broadcast(REAL=u_clip)
          uio(shift+1:ie*nlocal)= uio(shift+1:ie*nlocal)-u_clip
       end IF
    END DO

       res = ( fio - Lulocal (jlev, uio, nlocal, neq, meth) ) 
     error = SQRT(dot_product(res,res)/nlocal/neq)
!!$       error = maxval(abs(res))/nlocal/neq
       if (SQRT(DOT_PRODUCT(res,res)/nlocal) <= tol) then
          if(present(verb) .and. verb == 1) print*, k
          exit
       end if
       if(present(verb) .and. verb == 1) then
          write (6,'("Update",1x, i5, 5x, es11.4, 5x, i6,"%")') k, error, int((error0-error)/error0*100.0_pr)
       end if
       error0=error
       k=k+1
    END DO

  end subroutine UPDATE
#endif
  !
  SUBROUTINE GCR_SMOOTHER (psi, b_loc, jlev, nlocal, neq, kry, meth, clip, Lulocal, Lulocal_diag, tol, VERB)
    !--Smooths a nonlinear system of the form L(u) = b, using a Krylov method
    USE precision
    USE elliptic_vars
    USE pde
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, kry, nlocal, neq, meth
    INTEGER, DIMENSION(neq), INTENT(IN):: clip
    INTEGER :: i, j, info, kryh, ntotal, ie, shift
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN) :: b_loc
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: psi
    real (pr), intent(in) :: tol
    integer, intent(in), optional :: VERB

    integer, parameter :: kryp = 2
    REAL (pr), DIMENSION (nlocal*neq) :: w, res
    REAL (pr), DIMENSION (nlocal*neq, kryp+1) :: v 
    REAL (pr), DIMENSION (nlocal*neq) :: sk, bb
    REAL (pr), DIMENSION (kryp+1, kryp) :: hess
    REAL (pr)                         :: hess_last
    REAL (pr), DIMENSION (kryp+1) :: e1
    REAL (pr) :: beta_loc, scl_local
    REAL (pr), DIMENSION (kryp+(kryp+1)*32) :: work
    REAL (pr), DIMENSION (nlocal*neq) :: JAC_diag ! local result of Lulocal_diag
    INTEGER :: iclip,ii,k
    INTEGER :: nlocal_global
    REAL(pr) :: tmp1, tmp2, tmp3

    REAL (pr), DIMENSION (nlocal*neq) :: JAC
    real (pr) :: err0, ak

    INTERFACE 
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    if(par_rank==0) then
       if(present(VERB) .and. VERB==1) then
          write(6,'(/)')
          write(6,'(15x,"NEWTON GCR SMOOTHER",1x,"LEVEL=",i1)') jlev
          write(6,'(7x,"Iteration",5x,"Residual",5x,"Relative Res.")')
       end if
    end if
    ! Solve A(u)=b
    ! Let bb := b-A(u)
    ii=0

    bb = Fu (Lulocal, jlev, psi, b_loc, nlocal, neq, meth)

    err0=maxval(abs(bb))

    do !while(maxval(abs(bb))/maxval(abs(b_loc)) > tol)
       ii=ii+1
       ! Solve linear model: J*s_k = -bb
       ! Newton error
       sk = 0.0_pr
       ! RHS of linear model
       bb = -Fu (Lulocal, jlev, psi, b_loc, nlocal, neq, meth)

       iclip = i_clip(jlev)
       DO ie=1, neq
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !TODO: find a suitable strategy to ensure uniqueness of solution
          !      for Neumann and Periodic boundary conditions
          !
          !CURRENT solution: 
          !      the following cliping is essential for convergence with Periodic BC
          !      without this cliping, JFNK solver DOES NOT converge
          !      FAS solver DOES converge without this because of similar cliping
          !      within the FAS routine.
          !      This solution is up-to-date as of Jan, 31st, 2008.
          IF(clip(ie) == 1) bb(shift+1:ie*nlocal)= bb(shift+1:ie*nlocal)-bb(shift+iclip) 
       END DO

       if(par_rank == 0) then
          if(present(VERB) .and. VERB==1) then
             write(6,'(7x,i5,5x,es11.4,5x,es11.4)') ii,maxval(abs(bb)),maxval(abs(bb))/maxval(abs(b_loc))
          end if
       end if
       if(ii > kry) exit

       if(maxval(abs(bb))/maxval(abs(b_loc)) < tol) exit


       DO ie=1, neq
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          IF(clip(ie) == 1) sk(shift+1:ie*nlocal)= sk(shift+1:ie*nlocal)-sk(shift+iclip) 
          IF(clip(ie) == 1) bb(shift+1:ie*nlocal)= bb(shift+1:ie*nlocal)-bb(shift+iclip) !jan 31, try this
       END DO



       ! find sk











       if(present(VERB) .and. VERB==10) then
          print*,'Error of linear model', maxval(abs(bb - Jacobian (Lulocal, jlev, psi, sk, nlocal, neq, meth)))
       end if

       !Newton correction
       ak=1.0_pr
       ! ak must be calculated from a line search algorithm.
       ! e.g. the wolfe condition or the goldstein condition
       ! the following call is incosistent with latest solver.
       !call LINE_SEARCH_CORRECTION(psi, b_loc, sk, nlocal, neq, Lulocal)
       DO ie=1, neq
          shift=(ie-1)*nlocal
          psi(shift+1:shift+Nwlt_lev(jlev,1)) = psi(shift+1:shift+Nwlt_lev(jlev,1)) + ak*sk(shift+1:shift+Nwlt_lev(jlev,1))
       END DO

       !March 22, 2009:
       ! the following cliping introduces small error in the boundary for case nonlinear4 with DBC
       DO ie=1, neq
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
       END DO
    end do
  END SUBROUTINE GCR_SMOOTHER
  !
  !
  subroutine FAS_LINE_SEARCH_CORRECTION(uio, fio, vio, nlocal, neq, jlev, Lulocal)
    implicit none
    INTEGER,   INTENT (IN)    :: nlocal, neq, jlev
    REAL (pr), DIMENSION (nlocal, neq), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal, neq), INTENT (IN) :: fio
    REAL (pr), DIMENSION (nlocal, neq), INTENT (IN) :: vio
    INTERFACE
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
    end INTERFACE
    real(pr) :: c1, c2, w
    REAL (pr), DIMENSION (nlocal, neq) :: uu, res1, res0
    integer :: i

    w = 1.0_pr
    uu = uio + w*vio
    res1 = fio-reshape(Lulocal(jlev, uu, nlocal, neq, HIGH_ORDER),(/nlocal,neq/))
    res0 = fio-reshape(Lulocal(jlev, uio, nlocal, neq, HIGH_ORDER),(/nlocal,neq/))

    do while(dot_product(sum(res1(1:nlocal,1:neq),DIM=2),sum(res1(1:nlocal,1:neq),DIM=2)) > dot_product(sum(res0(1:nlocal,1:neq),DIM=2),sum(res0(1:nlocal,1:neq),DIM=2)))
       c2 = 0.5_pr*(dot_product(res1(1:nlocal,1),res0(1:nlocal,1))/dot_product(res0(1:nlocal,1),res0(1:nlocal,1)) + dot_product(res1(1:nlocal,2),res0(1:nlocal,2))/dot_product(res0(1:nlocal,2),res0(1:nlocal,2)))
       
       w = 2.0_pr/c2 * (dot_product(sum(res1(1:nlocal,1:neq),DIM=2),sum(res1(1:nlocal,1:neq),DIM=2))/dot_product(sum(res0(1:nlocal,1:neq),DIM=2),sum(res0(1:nlocal,1:neq),DIM=2)) - 1.0_pr)

       uu = uio + w*vio
       res1 = fio-reshape(Lulocal(jlev, uu, nlocal, neq, HIGH_ORDER),(/nlocal,neq/))
       nsearch = nsearch + 1
    end do

    uio = uio + w * vio
  end subroutine FAS_LINE_SEARCH_CORRECTION

  subroutine LINE_SEARCH_CORRECTION(uio, fio, vio, nlocal, neq, Lulocal)
    implicit none
    INTEGER,   INTENT (IN)    :: nlocal, neq
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN) :: fio
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN) :: vio
    INTERFACE
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
    end INTERFACE
    real(pr) :: c1, c2, w
    REAL (pr), DIMENSION (nlocal*neq) :: uu, res1, res0
    integer :: i

    w = 1.0_pr
    uu = uio + w*vio
    res1 = fio-Lulocal(j_lev, uu, nlocal, neq, HIGH_ORDER)
    res0 = fio-Lulocal(j_lev, uio, nlocal, neq, HIGH_ORDER)

    do while(dot_product(res1,res1) > dot_product(res0,res0))
       

       c2 = dot_product(res1,res0)/dot_product(res0,res0)
       
       w = min(6.0e-1_pr,2.0_pr/c2 * (dot_product(res1,res1)/dot_product(res0,res0) - 1.0_pr))

       uu = uio + w*vio
       res1 = fio-Lulocal(j_lev, uu, nlocal, neq, HIGH_ORDER)
       nsearch = nsearch + 1
       write(6,'(5x,"LINE SEARCH",1x,i3,1x,"alpha=",es7.0,1x,"residual=",es7.0)') nsearch, w, maxval(abs(res1))
    end do

    uio = uio + w * vio
  end subroutine LINE_SEARCH_CORRECTION
  !

  subroutine NONLINEAR_FAS_MPI (uio, fio, tol, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,METHOD,SCL,verb)
    implicit none
    integer,                          intent (IN)    :: nlocal, neq
    integer,                          intent (IN)    :: jmin, jmax
    integer, dimension(neq),     intent (inout) :: clip
    real (pr),     intent (IN)    :: tol
    real (pr), dimension (nlocal,neq), intent (INOUT) :: uio
    real (pr), dimension (nlocal,neq), intent (INOUT) :: fio
    real (pr), dimension (neq), intent (in), optional :: SCL
    integer, optional :: verb
    character(len=*),                 optional           :: METHOD
    real (pr), dimension(neq) :: tolh, scl_local
    INTERFACE
       FUNCTION Lulocal (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE
    real (pr), dimension (nlocal,neq,j_lev) :: res
    integer :: ie

    tolh = tol
    if(par_rank == 0) then
       print*,'NONLINEAR SOLVER: Solving L(u) = f on levels ',j_mn, j_lev
       
       print*, 'tolh=',tolh,'tol=',tol
       print*, 'scl_local=',scl_local

       ! Added initial error : -- JA Apr 1, 2009
       res(:,:,j_lev) = fio - reshape (Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal,neq/))
       
!!$       do ie=1,neq
!!$          write(6,'("error:",1x,i1,1x,es11.4,1x,"tolh:",1x,es11.4,1x,"scl_local:",es11.4)') ie, SQRT(SUM(res(:,ie,j_lev)**2*dA)/sumdA) , tolh(ie), scl_local(ie)
!!$       end do
    end if

    if(.not. present(METHOD).or.len(trim(METHOD))==0) METHOD="FAS"
    
    select case(METHOD)
    case('HELP')
       if(par_rank==0) then
          write(6,'("USAGE:")')
          write(6,'(5x,"HELP: THIS MESSAGE")')
          write(6,'(5x,"FAS: NONLINEAR AWCM-FAS SOLVER")')
          write(6,'(5x,"NJACOBI: NONLINEAR AWCM-FAS WITH JACOBI SMOOTHING")')
          write(6,'(5x,"JFNK: NEWTON KRYLOV SMOTHER")')
       end if
          stop'----SELECT THE APPROPRIATE SOLVER----------'
    case('FAS')
       CALL NONLINEAR_FAS (uio, fio, tolh, jmax, jmin, nlocal, neq, clip, Lulocal, Lulocal_diag,SCL,verb)
    end select
  end subroutine NONLINEAR_FAS_MPI


  SUBROUTINE JFNK_SMOOTHER_MPI (psi, b_loc, jlev, nlocal, neq, kry, meth, clip, Lulocal, Lulocal_diag, tol, VERB)
    implicit none
    INTEGER, INTENT (IN) :: jlev, kry, nlocal, neq, meth
    INTEGER, DIMENSION(neq), INTENT(IN):: clip
    INTEGER :: i, j, info, kryh, ntotal, ie, shift
    REAL (pr), DIMENSION (nlocal*neq), INTENT (IN) :: b_loc
    REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: psi
    real (pr), intent(in) :: tol
    integer, intent(in), optional :: VERB
    INTERFACE 
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    call JFNK_SMOOTHER (psi, b_loc, jlev, nlocal, neq, kry, meth, clip, Lulocal, Lulocal_diag, tol, VERB)
  end SUBROUTINE JFNK_SMOOTHER_MPI

#ifdef LINSOLVE_TEST
  SUBROUTINE LINSOLVE (uio, fio, tol, nlocal, neq, clip, Lulocal, Lulocal_diag, SCL)
    !--Solves equation Lu(u) = f for u.
    USE util_vars       ! dA
    USE pde             ! tol_gmres
    USE parallel
    IMPLICIT NONE

    INTEGER,                          INTENT (IN)    :: nlocal, neq
    INTEGER, DIMENSION(neq),           INTENT (IN)    :: clip
    REAL (pr),                        INTENT (IN)    :: tol
    REAL (pr), DIMENSION (nlocal, neq), INTENT (INOUT) :: uio
    REAL (pr), DIMENSION (nlocal, neq), INTENT (INOUT) :: fio
    REAL (pr), DIMENSION (neq), INTENT (IN), OPTIONAL :: SCL


    INTEGER, DIMENSION(neq)                           :: noclip
    INTEGER, PARAMETER                     :: j_up = 0, j_down = 1
    INTEGER             :: j, jmin, jmax, k, m, ie, repeart_corrections, ii
    INTEGER,   DIMENSION (j_lev)           :: iclip
    REAL (pr), DIMENSION (nlocal, neq,j_lev) :: res, v
    REAL (pr), DIMENSION (neq)              :: error, error0, scl_u, scl_f, scl_local, tolh
    REAL (pr)                              :: floor_rhs
    REAL (pr), DIMENSION (neq) :: w_correction
    INTERFACE
       FUNCTION Lulocal (jlev, u_local, nlocal, neq, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, neq, meth
         REAL (pr), DIMENSION (nlocal*neq), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*neq) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    INTEGER ::nlocal_global, m_global
    REAL(pr) :: tmp1, tmp2, tmp3
    real(pr)        :: reduction

    IF(diagnostics_elliptic) THEN
       PRINT *,' '
       PRINT *,'------------------------'
       PRINT *,'Linsolve: solve Lu(u)=f '
    END IF

!!$   IF(OLEG_CHANGE) THEN
!!$      CALL insert_BC_zone(u_local, u_local, j_lev, nlocal, neq, -1)
!!$   END IF

    v = 0.0_pr
    res = 0.0_pr

    noclip = 0
    floor_rhs = 1.e-12_pr
    
    !--Clipping
    DO j = 1, j_lev
       iclip(j) = i_clip(j)
    END DO

    !  
    !--Solve problem Lu(u)=f
    DO ie = 1, neq  !L2-norm
       tmp1 = SUM(fio(:,ie)**2*dA)
       tmp2 = SUM(uio(:,ie)**2*dA)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
#endif
       scl_f(ie) =  SQRT( tmp1 )
       scl_u(ie) =  SQRT( tmp2 )
    END DO
    scl_local = MAX(scl_u,scl_f)

    IF( PRESENT(SCL) ) scl_local = MAX(scl_local, SCL)
    WHERE( scl_local < floor_rhs ) scl_local = 1.0_pr ! if scl_local is small, it becomes absolute error
    
    tolh = tol * scl_local
    
    !---------- Standard multigrid strategy ------------------------
    jmin = 1
    jmax = j_lev
    
    IF(diagnostics_elliptic) THEN
       PRINT *,'Initial iterative solver'
       PRINT *, jmax, kry_p, nlocal, neq, HIGH_ORDER, clip
       PRINT *, MINVAL(uio), MAXVAL(uio), MINVAL(fio), MAXVAL(fio)
       !PAUSE  'in Linsolve before gmres'
    END IF

    CALL gmres (jmax, kry_p, nlocal, neq, HIGH_ORDER, clip, uio, fio, Lulocal, Lulocal_diag)

    IF(diagnostics_elliptic) THEN
       PRINT *, 'after gmres MIN/MAX(u)=', MINVAL(uio), MAXVAL(uio), &
	                        'MIN/MAX(f)=', MINVAL(fio), MAXVAL(fio)
       !PAUSE  'in Linsolve after gmres'
    END IF
    
    res(:,:,j_lev) = fio - RESHAPE( Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal, neq/) ) 


    
    IF(diagnostics_elliptic) THEN
       nlocal_global = nlocal
       tmp1 = SUM(SUM(res(:,:,j_lev)**2,DIM=2))
       tmp2 = MAXVAL(ABS(res(:,:,j_lev)))
       tmp3 = SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)
#ifdef MULTIPROC
       CALL parallel_global_sum( INTEGER=nlocal_global )
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REALMAXVAL=tmp2 )
       CALL parallel_global_sum( REAL=tmp3 )
#endif
       PRINT *, 'after exactsolver: ||res||=', SQRT( tmp1/REAL(nlocal_global*neq,pr) ), &
            tmp2, SQRT( tmp3/sumdA_global )
    END IF

    


    DO ie = 1, neq
       tmp1 = SUM(res(:,ie,j_lev)**2*dA)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
#endif

       error(ie) = SQRT( tmp1/sumdA_global ) !--l2 error
!!$     error(ie) = MAXVAL(ABS(res(:,ie,j_lev))) !L_infty error
    END DO

    k = 1
    repeart_corrections = 0

    IF (wlog) WRITE (6,'("Initial error = ", es21.10)') error
    IF (wlog) WRITE (6,'("scl_local = ", es21.10)') scl_local
    IF (wlog) WRITE (6,'("absolute tol = ", es21.10," (stopping criteria)")') tolh

    if (wlog) write(6,*)
       write(6,'(15x,"LINSOLVE")')
    if (wlog) write (6,'(5x, "Iteration", 2x, "Residual", 3x, "Relative Residual", 3x, "Ratio")')
    if (wlog) write (6,'("   ========================")')

    IF(diagnostics_elliptic) THEN
       PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
	            'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
       !PAUSE  'in Linsolve before V-cycle'
    END IF

    error0=error
    DO WHILE ( ANY(error > tolh) .AND. k <= 50 )  !Oleg:  I do not like fixing # of iterations
!       IF (wlog) WRITE (6,'("----------------------- V-cycle Iteration ", i3, " (",i1,") -----------------------")') k, repeart_corrections 
       !-- Down V-cycle ----------------------------------------------------------------------------------------------------
       IF(diagnostics_elliptic) PRINT *,'Down V-cycle'

       DO j = jmax, jmin+1, -1
          m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
          v(1:m,1:neq,j) = 0.0_pr
          
          IF(OLEG_CHANGE) THEN
             DO ii=1, len_iter
                BC_zone = .TRUE.
                CALL BiCGSTAB (j, m, neq, len_bicgstab_coarse, LOW_ORDER, clip, tol_gmres, v(1:m,1:neq,j), res(1:m,1:neq,j), Lulocal, Lulocal_diag, SCL=scl_local)
                BC_zone = .FALSE.
                CALL Jacoby(v(1:m,1:neq,j), res(1:m,1:neq,j), j, m, neq, 1, LOW_ORDER, clip, Lulocal, Lulocal_diag)
             END DO
          ELSE
             CALL Jacoby(v(1:m,1:neq,j), res(1:m,1:neq,j), j, m, neq, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)
          END IF
          
          res(1:m,1:neq,j-1) = res(1:m,1:neq,j) - RESHAPE (Lulocal (j, v(1:m,1:neq,j), m, neq, LOW_ORDER), (/m, neq/) ) 
          
          !PRINT *, 'res1:', MINVAL(ABS(res(1:m,1:neq,j-1))), MAXVAL(ABS(res(1:m,1:neq,j-1)))
          
          IF(diagnostics_elliptic) THEN
             m_global = m
             tmp1 = SUM(SUM(res(1:m,1:neq,j-1)**2,DIM=2))
             tmp2 = MAXVAL (ABS(res(1:m,1:neq,j-1)))
             CALL parallel_global_sum( INTEGER=m_global )
             CALL parallel_global_sum( REAL=tmp1 )
             CALL parallel_global_sum( REALMAXVAL=tmp2 )
   
             PRINT *, 'j=',j,' ||res||=', SQRT( tmp1/REAL(m_global*neq,pr) ), tmp2
          END IF
          
!!$        IF(diagnostics_elliptic) PRINT *, 'Low pass filtering'
!!$        CALL local_lowpass_filt(res(1:m,1:neq,j-1), j, m, neq, 1, neq )
!!$          IF(diagnostics_elliptic) PRINT *, 'j=',j,' ||res||=',SQRT(SUM(SUM(res(1:m,1:neq,j-1)**2,DIM=2))/REAL(m*neq,pr)), MAXVAL (ABS(res(1:m,1:neq,j-1)))
!!$          IF(diagnostics_elliptic) PRINT *, 'j=',j, &
!!$               'res=',res(1:nlocal,1:neq,j-1), 'neq/nlocal=', neq, nlocal
!!$          PRINT *,'SIZE(res)=',SIZE(res)
          
          CALL wlt_interpolate(res(1:nlocal,1:neq,j-1), neq,  1, neq, j, j-1, nlocal, LOW_ORDER, INTERNAL) !original 
!!$        CALL wlt_interpolate(res(1:nlocal,1:neq,j-1), neq,  1, neq, j, j-1, nlocal, LOW_ORDER, NORMAL) 
          
          IF(diagnostics_elliptic) PRINT *, 'after wlt_interpolate() MIN/MAX(res(:,:,j-1))=', &
               MINVAL(res(1:nlocal,1:neq,j-1)), MAXVAL(res(1:nlocal,1:neq,j-1))
          
       END DO
       
       !-- Coarsest level ----------------------------------------------------------------------------------------------------
       j = jmin
       m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
       v(1:m,1:neq,j) = 0.0_pr
       
       IF(diagnostics_elliptic) PRINT *,'Coarsest Level iterative Solver'
!!$     CALL BiCGSTAB (j, m, neq, len_bicgstab_coarse, low_order, clip, tol_gmres, v(1:m,1:neq,j), res(1:m,1:neq,j), Lulocal, Lulocal_diag, SCL=scl_local)
!!$     CALL Jacoby (v(1:m,1:neq,j), res(1:m,1:neq,j), j, m, neq, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)
       
       !PRINT *, j, kry_p_coarse, 'm/neq=',m, neq, LOW_ORDER, clip, v(1:m,1:neq,j), res(1:m,1:neq,j)

       CALL gmres (j, kry_p_coarse, m, neq, LOW_ORDER, clip, v(1:m,1:neq,j), res(1:m,1:neq,j), Lulocal, Lulocal_diag)
       
       
       IF(diagnostics_elliptic) THEN
          res(1:m,1:neq,j) = res(1:m,1:neq,j) - RESHAPE (Lulocal (j, v(1:m,1:neq,j), m, neq, LOW_ORDER), (/m, neq/) )
          m_global = m
          tmp1 = SUM(SUM(res(1:m,1:neq,j)**2,DIM=2))
          tmp2 = MAXVAL (ABS(res(1:m,1:neq,j)))
          CALL parallel_global_sum( INTEGER=m_global )
          CALL parallel_global_sum( REAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          
          PRINT *, 'j=',j,' ||res||=', SQRT( tmp1/REAL(m_global*neq,pr) ), tmp2
       END IF

       !-- Up V-cycle ------------------
       IF(diagnostics_elliptic) THEN
          PRINT *,'Up V-cycle'
          DO j = jmin+1, jmax
             PRINT *, 'j, Nwlt_lev(j,1), nlocal', j, Nwlt_lev(j,1), nlocal
          END DO
!!$          PRINT *, 'interpolate here1:', 'res',v(:,1:neq,:)
!!$          DO j = 1, j_lev
!!$             print *, 'before:', j, MINVAL(v(:,1:neq,j)), MAXVAL(v(:,1:neq,j))
!!$          END DO
!!$          PRINT *, '=================================================='
       END IF
       
       DO j = jmin+1, jmax
          m  = Nwlt_lev(j,1) ! OLEG: modified to be DB neutral
          IF(diagnostics_elliptic) &
               PRINT * ,'before wlt_interp MIN/MAX(v(:,1:neq,j-1))=', &
               MINVAL(v(:,1:neq,j-1)), MAXVAL(v(:,1:neq,j-1))

          CALL wlt_interpolate(v(:,1:neq,j-1), neq, 1, neq, j-1, j, nlocal, LOW_ORDER, NORMAL)
          
          IF(diagnostics_elliptic) THEN
             PRINT * ,'UPV after interp j = ', j
             PRINT * ,'MIN/MAX(v(:,1:neq,j-1))=', MINVAL(v(:,1:neq,j-1)), MAXVAL(v(:,1:neq,j-1))
             PRINT * ,'--------------------'
          END IF
          
          !PRINT *,'before Jacoby: j=', j, 'jmin=', jmin
          !PRINT *,'before Jacoby: v(1:m,1:neq,j-1)=', v(1:m,1:neq,j-1)
          
          v(1:m,1:neq,j) = v(1:m,1:neq,j) + w0 * v(1:m,1:neq,j-1)
          
          IF(Jacoby_correction) THEN
             res(1:m,1:neq,j-1) = res(1:m,1:neq,j) - RESHAPE (Lulocal (j, v(1:m,1:neq,j), m, neq, LOW_ORDER), (/m, neq/) )
             IF(diagnostics_elliptic) PRINT *, 'Up V-cycle'
             CALL correction_factor (res(1:m,1:neq,j), res(1:m,1:neq,j-1), dA_level(1:m,j), w_min*w0, w0, w_correction, m, neq)
             DO ie =1, neq
                v(1:m,1:neq,j) = v(1:m,1:neq,j) + (w_correction(ie)-w0) * v(1:m,1:neq,j-1)
             END DO
!!$           mh = Nwlt_lev(j,0)
!!$           !internal points
!!$           IF(diagnostics_elliptic) PRINT *, 'internal points'
!!$           mh = Nwlt_lev(j,0)
!!$           CALL correction_factor (res(1:mh,1:neq,j), res(1:mh,1:neq,j-1), dA_level(1:mh,j), w_min*w0, w0, w_correction, mh, neq)
!!$           DO ie =1, neq
!!$              v(1:mh,1:neq,j) = v(1:mh,1:neq,j) + (w_correction(ie)-w0) * v(1:mh,1:neq,j-1)
!!$           END DO
!!$           !boundary points
!!$           IF(diagnostics_elliptic) PRINT *, 'boundary points'
!!$           IF( mh < m) THEN
!!$              CALL correction_factor (res(mh+1:m,1:neq,j), res(mh+1:m,1:neq,j-1), dA_level(mh+1:m,j), w_min*w0, w0, w_correction, m-mh, neq)
!!$              DO ie =1, neq
!!$                 v(mh+1:m,1:neq,j) = v(mh+1:m,1:neq,j) + (w_correction(ie)-w0) * v(mh+1:m,1:neq,j-1)
!!$              END DO
!!$           END IF
          END IF


          IF(diagnostics_elliptic) &
               PRINT *,'before Jacoby: v=', MINVAL(v(1:m,1:neq,j)), MAXVAL(v(1:m,1:neq,j)), &
               'res=', MAXVAL(res(1:m,1:neq,j)), MINVAL(res(1:m,1:neq,j))
          
          IF(OLEG_CHANGE) THEN
             DO ii=1, len_iter
                BC_zone = .TRUE.
                CALL BiCGSTAB (j, m, neq, len_bicgstab_coarse, LOW_ORDER, clip, tol_gmres, v(1:m,1:neq,j), res(1:m,1:neq,j), Lulocal, Lulocal_diag, SCL=scl_local)
                BC_zone = .FALSE.
                CALL Jacoby(v(1:m,1:neq,j), res(1:m,1:neq,j), j, m, neq, 1, LOW_ORDER, clip, Lulocal, Lulocal_diag)
             END DO
          ELSE
             CALL Jacoby (v(1:m,1:neq,j), res(1:m,1:neq,j), j, m, neq, len_iter, LOW_ORDER, clip, Lulocal, Lulocal_diag)
          END IF
          IF(diagnostics_elliptic) &
               PRINT *,'after Jacoby: v=', MINVAL(v(1:m,1:neq,j)), MAXVAL(v(1:m,1:neq,j)), &
               'res=', MAXVAL(res(1:m,1:neq,j)), MINVAL(res(1:m,1:neq,j))
          
          
!!!!!!!!!!!! need to add correction here
          
          res(1:m,1:neq,j) = res(1:m,1:neq,j) - RESHAPE (Lulocal (j, v(1:m,1:neq,j), m, neq, LOW_ORDER), (/m, neq/) )

          IF(diagnostics_elliptic) THEN
             m_global = m
             tmp1 = SUM(SUM(res(1:m,1:neq,j)**2,DIM=2))
             tmp2 = MAXVAL (ABS(res(1:m,1:neq,j)))
             CALL parallel_global_sum( INTEGER=m_global )
             CALL parallel_global_sum( REAL=tmp1 )
             CALL parallel_global_sum( REALMAXVAL=tmp2 )
             
             PRINT *, 'j=', j, ' ||res||=', SQRT( tmp1/REAL(m_global*neq,pr) ), &
                  tmp2, ' m=', m
          END IF
          
       END DO

       
       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
		           'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve after V-cycle 1'
       END IF

       IF(multigrid_correction) res(:,:,j_lev-1) = fio - RESHAPE(Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/m, neq/) )
       
       uio = uio + w1 * v(:,:,jmax) 

       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
		           'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve after V-cycle 2'
       END IF
       
       IF(multigrid_correction) THEN
          res(:,:,j_lev) = fio - RESHAPE(Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/m, neq/) )

          IF(diagnostics_elliptic) PRINT *, 'update after multi-grid'
          CALL correction_factor (res(1:m,:,j_lev-1), res(1:m,:,j_lev), dA_level(1:m,j_lev), w_min*w1, w_max*w1, w_correction, m, neq)


          DO ie =1, neq
             uio(1:m,ie) = uio(1:m,ie) + (w_correction(ie)-w1) * v(1:m,ie,jmax) 
          END DO
!!$        mh = Nwlt_lev(j_lev,0)
!!$        !internal points
!!$        IF(diagnostics_elliptic) PRINT *, 'internal points'
!!$        CALL correction_factor (res(1:mh,:,j_lev-1), res(1:mh,:,j_lev), dA_level(1:mh,j_lev), w_min*w1, w_max*w1, w_correction, mh, neq)
!!$        DO ie =1, neq
!!$           uio(1:mh,ie) = uio(1:mh,ie) + (w_correction(ie)-w1) * v(1:mh,ie,jmax) 
!!$        END DO
!!$        !boundary points
!!$        IF(diagnostics_elliptic) PRINT *, 'boundary points'
!!$        IF( mh < m) THEN
!!$           CALL correction_factor (res(mh+1:m,:,j_lev-1), res(mh+1:m,:,j_lev), dA_level(mh+1:m,j_lev), w_min*w1, w_max*w1, w_correction, m-mh, neq)
!!$           DO ie =1, neq
!!$              uio(mh+1:m,ie) = uio(mh+1:m,ie) + (w_correction(ie)-w1) * v(mh+1:m,ie,jmax) 
!!$           END DO
!!$        END IF
       END IF

       res(:,:,j_lev) = fio - RESHAPE(Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal, neq/) )


!!$       DO ie = 1, neq
!!$          PRINT *,res(:,ie,j_lev)
!!$          PRINT *,dA
!!$          PRINT *,sumdA
!!$       END DO
       
       DO ie = 1, neq
          tmp1 = SUM(res(:,ie,j_lev)**2*dA)
#ifdef MULTIPROC
          CALL parallel_global_sum( REAL=tmp1 )
#endif
          error(ie) = SQRT( tmp1/sumdA_global )     !--l2 error
!!$        error(ie) = MAXVAL(ABS(res(:,ie,j_lev))) !L_infty error
       END DO

       IF(diagnostics_elliptic) THEN
          nlocal_global = nlocal
          tmp1 = SUM(SUM(res(:,:,j_lev)**2,DIM=2))
          tmp2 = MAXVAL (ABS(res(:,:,j_lev)))
          tmp3 = SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)
          CALL parallel_global_sum( INTEGER=nlocal_global )
          CALL parallel_global_sum( REAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          CALL parallel_global_sum( REAL=tmp3 )

          PRINT *, 'before exact solver: ||res||=', &
               SQRT( tmp1/REAL(nlocal_global*neq,pr) ), tmp2, &
               SQRT( tmp3/sumdA_global )
       END IF
       

       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
		           'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve before exact solver'
       END IF

       !--------- Exact Solver ---------
       
       IF(diagnostics_elliptic) PRINT *,'Exact iterative Solver, kry_p=', kry_p
       IF(GMRES_correction .AND. kry_p > 0  )  THEN
          v(:,:,j_lev) = uio         
          res(:,:,j_lev-1 ) = res(:,:,j_lev ) 
       END IF

       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio),  &
	               'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve before GMRES correction 0'
       END IF

       IF( kry_p > 0) THEN
          CALL gmres (j_lev, kry_p, nlocal, neq, HIGH_ORDER, clip, uio, fio, Lulocal, Lulocal_diag)
       END IF

       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
	               'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve before GMRES correction 1'
       END IF


       res(:,:,j_lev) = fio - RESHAPE(Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal, neq/) )

       IF(diagnostics_elliptic) THEN
          nlocal_global = nlocal
          tmp1 = SUM(SUM(res(:,:,j_lev)**2,DIM=2))
          tmp2 = MAXVAL (ABS(res(:,:,j_lev)))
          tmp3 = SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)
          CALL parallel_global_sum( INTEGER=nlocal_global )
          CALL parallel_global_sum( REAL=tmp1 )
          CALL parallel_global_sum( REALMAXVAL=tmp2 )
          CALL parallel_global_sum( REAL=tmp3 )
          
          PRINT *, 'After exact solver: ||res||=', &
               SQRT( tmp1/REAL(nlocal_global*neq,pr) ), tmp2, &
               SQRT( tmp3/sumdA_global )
       END IF

       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
	               'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve before GMRES correction'
       END IF

       IF(GMRES_correction) THEN
          IF(diagnostics_elliptic) PRINT *, 'GMRES correction'
          CALL correction_factor (res(:,:,j_lev-1), res(:,:,j_lev), dA_level(:,j_lev),w_min, w_max, w_correction, nlocal, neq)
          IF(diagnostics_elliptic) PRINT *, 'w_correction=',w_correction
          DO ie =1, neq
             uio(:,ie) = v(:,ie,j_lev) + w_correction(ie) * (uio(:,ie)-v(:,ie,j_lev)) 
          END DO
!!$        mh = Nwlt_lev(j_lev,0)
!!$        m=nlocal
!!$        !internal points
!!$        IF(diagnostics_elliptic) PRINT *, 'internal points'
!!$        CALL correction_factor (res(1:mh,:,j_lev-1), res(1:mh,:,j_lev), dA_level(1:mh,j_lev), w_min, w_max, w_correction, nlocal, neq)
!!$        DO ie =1, neq
!!$           uio(1:mh,ie) = v(1:mh,ie,j_lev) + w_correction(ie) * (uio(1:mh,ie)-v(:,ie,j_lev)) 
!!$        END DO
!!$        !boundary points
!!$        IF(diagnostics_elliptic) PRINT *, 'boundary points'
!!$        IF( mh < m) THEN
!!$           CALL correction_factor (res(mh+1:m,:,j_lev-1), res(mh+1:m,:,j_lev), dA_level(mh+1:m,j_lev), w1, w1, w_correction, nlocal-mh, neq)
!!$           DO ie =1, neq
!!$              uio(mh+1:m,ie) = v(mh+1:m,ie,j_lev) + w_correction(ie) * (uio(mh+1:m,ie)-v(mh+1:m,ie,j_lev)) 
!!$           END DO
!!$        END IF
          res(:,:,j_lev) = fio - RESHAPE(Lulocal (j_lev, uio, nlocal, neq, HIGH_ORDER), (/nlocal, neq/) )

          IF(diagnostics_elliptic) THEN
             tmp1 = SUM(SUM(res(:,:,j_lev)**2,DIM=2))
             tmp2 = MAXVAL (ABS(res(:,:,j_lev)))
             tmp3 = SUM(SUM(res(:,:,j_lev)**2,DIM=2)*dA)
             CALL parallel_global_sum( REAL=tmp1 )
             CALL parallel_global_sum( REALMAXVAL=tmp2 )
             CALL parallel_global_sum( REAL=tmp3 )
             
             PRINT *, 'After GMRES correction: ||res||=', &
                  SQRT( tmp1/REAL(nlocal_global*neq,pr) ), tmp2, &
                  SQRT( tmp3/sumdA_global )
          END IF
          
          IF (ALL(w_correction==w_min) ) THEN
             repeart_corrections = repeart_corrections + 1
          ELSE
             repeart_corrections = 0
          END IF
#ifdef MULTIPROC
          CALL parallel_global_sum( INTEGERMAXVAL=repeart_corrections )
#endif

       END IF

       IF(diagnostics_elliptic) THEN
          PRINT *, 'MIN/MAX(u)=',MINVAL(uio), MAXVAL(uio), &
	               'MIN/MAX(f)=',MINVAL(fio), MAXVAL(fio)
          !PAUSE  'in Linsolve after GMRES correction'
       END IF

       !OLEG: I put this change to stabilize solutoin when f = 0 and initial guess is 0
       DO ie = 1, neq  !L2-norm
          tmp1 = SUM(uio(:,ie)**2*dA)
#ifdef MULTIPROC
          CALL parallel_global_sum( REAL=tmp1 )
#endif
          scl_u(ie) =  SQRT( tmp1 )
       END DO
       scl_local = MAX(scl_u,scl_f)
       IF( PRESENT(SCL) ) scl_local = MAX(scl_local, SCL)
       WHERE( scl_local < floor_rhs ) scl_local = 1.0_pr ! if scl_local is small, it becomes absolute error
       tolh = tol * scl_local
       
       IF(diagnostics_elliptic) THEN
          PRINT *, 'scl_u=',scl_u
          PRINT *, 'scl_f=',scl_f
          IF( PRESENT(SCL) ) PRINT *, 'SCL=',SCL
          PRINT *, 'scl_local=',scl_local
       END IF
       
       DO ie = 1, neq
          tmp1 = SUM(res(:,ie,j_lev)**2*dA)
#ifdef MULTIPROC
          CALL parallel_global_sum( REAL=tmp1 )
#endif
          error(ie) = SQRT( tmp1/sumdA_global )     !--l2 error
!!$        error(ie) = MAXVAL(ABS(res(:,ie,j_lev))) !L_infty error
       END DO
       reduction = sum((error0-error)/maxval(abs(error0)))*100.0_pr/neq
       if (wlog) write (6,'(5x, i5, 2(5x, es11.4), 5x, f6.2,"%")') k, maxval(error), maxval(error/maxval(SCL)), reduction
       error0=error
!!$       IF (wlog) WRITE (6,'("      After V-cycle", i4, ": relative L2 residue = ",20(es21.11,1x))') k,error/scl_local !was es11.4 format DG
!!$       IF (wlog) WRITE (6,'("      After V-cycle", i4, ": absolute L2 residue = ",20(es21.11,1x))') k, error
       k = k+1
       IF( repeart_corrections > 4) THEN
          WRITE(*,'("WARNING: the iterations stopped converging, and started diverging")')
          k =k + 100
       END IF

!!$       PAUSE 'in Linsolve'
    END DO

    IF (wlog) WRITE (6,'(" ")')
  end SUBROUTINE LINSOLVE
  !
  SUBROUTINE correction_factor (res_old, res_new, dA_local, w_min, w_max, w_correction, nlocal, ne_local)
    !-- correction factor for U_new = U_old  + w * dU
    USE precision
    USE parallel
    IMPLICIT NONE

    INTEGER,                          INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal, ne_local), INTENT (IN) :: res_old, res_new
    REAL (pr), DIMENSION (nlocal), INTENT (IN) :: dA_local
    REAL (pr), INTENT (IN) :: w_min, w_max
    REAL (pr), DIMENSION (ne_local), INTENT (INOUT) :: w_correction
    REAL (pr), DIMENSION (nlocal, ne_local) :: del_res
    REAL (pr) :: Rold_Rold, Rnew_Rnew, dR_dR, dR_Rold, sumdA_local
	REAL (pr) :: Emax_old, Emax_new, Emax_corrected
    INTEGER :: ie

!!$    sumdA_local = SUM(dA_local)
    IF(diagnostics_elliptic) PRINT *, '    correction_factor()'!: sum dA=',sumdA_local
    del_res = res_new - res_old
    DO ie =1, ne_local
       dR_dR = DOT_PRODUCT(del_res(:,ie),del_res(:,ie))
       dR_Rold = DOT_PRODUCT(del_res(:,ie),res_old(:,ie))
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=dR_dR )
       CALL parallel_global_sum( REAL=dR_Rold )
#endif
       IF(diagnostics_elliptic) THEN
          Rold_Rold = DOT_PRODUCT(res_old(:,ie),res_old(:,ie))
          Rnew_Rnew = DOT_PRODUCT(res_new(:,ie),res_new(:,ie))
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=Rold_Rold )
       CALL parallel_global_sum( REAL=Rnew_Rnew )
#endif
       END IF
!!$     dR_dR = DOT_PRODUCT(del_res(:,ie),del_res(:,ie)*dA_local(:))/sumdA_local
!!$     dR_Rold = DOT_PRODUCT(del_res(:,ie),res_old(:,ie)*dA_local(:))/sumdA_local
!!$     IF(diagnostics_elliptic) THEN
!!$        Rold_Rold = DOT_PRODUCT(res_old(:,ie),res_old(:,ie)*dA_local(:))/sumdA_local
!!$        Rnew_Rnew = DOT_PRODUCT(res_new(:,ie),res_new(:,ie)*dA_local(:))/sumdA_local
!!$     END IF
       w_correction(ie) = -dR_Rold/dR_dR
       IF(diagnostics_elliptic) THEN
          WRITE(*,'("     w_correction=",E12.5," res: ",3(E12.5,1x))') &
               w_correction(ie), SQRT(Rold_Rold), SQRT(Rnew_Rnew), &
               SQRT(ABS(Rold_Rold+2.0_pr*w_correction(ie)*dR_Rold+w_correction(ie)**2*dR_dR)) 
       END IF
       w_correction(ie) = MIN(w_max,MAX(w_min, -dR_Rold/dR_dR ))
       IF(diagnostics_elliptic) THEN
          WRITE(*,'("     w_correction=",E12.5," res: ",3(E12.5,1x))') &
               w_correction(ie), SQRT(Rold_Rold), SQRT(Rnew_Rnew), &
               SQRT(ABS(Rold_Rold+2.0_pr*w_correction(ie)*dR_Rold+w_correction(ie)**2*dR_dR)) 
       END IF
    END DO

  END SUBROUTINE correction_factor
  !
  SUBROUTINE BiCGSTAB (jlev, nlocal, ne_local, len, meth, clip, tol, u_local, f_local, Lulocal, Lulocal_diag, SCL)
    !--Solves the linear equation L(u) = f using Bi-CGSTAB algorithm (van der Vorst 1992)
    !--This is a conjugate gradient type algorithm
    USE precision
    USE elliptic_vars
    USE util_vars         ! dA
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN)        :: jlev, nlocal, ne_local, len, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN):: clip
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN) :: f_local
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u_local
    REAL (pr), DIMENSION (ne_local), INTENT (IN), OPTIONAL :: SCL
    REAL (pr), INTENT (IN)  :: tol

    INTEGER :: i, ie, shift
    REAL (pr) :: alpha, b1, error, error_scale, omega1, ro, ro_old, floor
    REAL (pr) :: minmax_error_scale(0:1) 
    REAL (pr), DIMENSION (nlocal*ne_local) :: diag, p, res, res0, s1, t_local, v
    INTEGER :: iclip
    REAL(pr) :: tmp1, tmp2, tmp3
    LOGICAL :: tmpl

    INTERFACE
       FUNCTION Lulocal (jlev, u_local, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

    floor = 1.e-12_pr


    ! DO itmp=0, ne_local-1
    !   PRINT *,' MINMAX(f) itmp+1 ', MINVAL(f_local(itmp*nlocal+1:(1+itmp)*nlocal)),MAXVAL(f_local(itmp*nlocal+1:(1+itmp)*nlocal))
    !   PRINT *,' MINMAX(u) itmp+1 ', MINVAL(u_local(itmp*nlocal+1:(1+itmp)*nlocal)),MAXVAL(u_local(itmp*nlocal+1:(1+itmp)*nlocal))
    !END DO

    IF(diagnostics_elliptic) THEN
       PRINT *, 'calling Lulocal_diag() from BiCGSTAB(), meth = ', meth
       PRINT *,'MINMAX(f)',MINVAL(f_local),MAXVAL(f_local)
       PRINT *,'MINMAX(u)',MINVAL(u_local),MAXVAL(u_local)
    END IF

    diag = Lulocal_diag(jlev, u_local, nlocal, ne_local, meth)
    
    IF(diagnostics_elliptic) PRINT *, 'MINMAX(diag)=', MINVAL(ABS(diag)), MINVAL(diag), MAXVAL(diag)
    
    
    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u_local(shift+1:ie*nlocal)= u_local(shift+1:ie*nlocal)-u_local(shift+iclip) 
    END DO
    
    res = 0.0_pr
    IF(diagnostics_elliptic) PRINT *, jlev, MINVAL(u_local), MAXVAL(u_local), nlocal, ne_local, meth

    res = (f_local - Lulocal (jlev, u_local, nlocal, ne_local, meth) )/diag

    IF(diagnostics_elliptic) PRINT *,'MINMAX(res)',MINVAL(res),MAXVAL(res)
    !PAUSE ' in BiCGSTAB after Lcn'
    


    res0 = res

    ro   = 1.0_pr
    alpha = 1.0_pr
    omega1 = 1.0_pr

    v     = 0.0_pr
    p     = 0.0_pr

    i = 0
    DO
       !--------------------- checking the error --------------------
       error = 0.0_pr
       minmax_error_scale = (/ 1.E24_pr, 0.0_pr /)

       DO ie = 1, ne_local
          shift = (ie-1) * nlocal
          !original    error = error + SUM((diag(shift+1:shift+nlocal)*res(shift+1:shift+nlocal))**2*dA)
!!$        error_scale = MAX( SUM((f_local(shift+1:shift+nlocal))**2*dA), SUM((diag(shift+1:shift+nlocal)*u_local(shift+1:shift+nlocal))**2*dA) )

          tmp1 = SUM( u_local(shift+1:shift+nlocal)**2*dA )
          CALL parallel_global_sum( REAL=tmp1 )
          error_scale = tmp1/sumdA_global
          
          !use of optional scaling argument.  Need to ensure since one variable can be exactly zer like in Poiseulle flow
          IF( PRESENT(SCL) ) error_scale = MAX(error_scale, SCL(ie)**2)
          minmax_error_scale(0) = MIN(minmax_error_scale(0),error_scale)
          minmax_error_scale(1) = MAX(minmax_error_scale(1),error_scale)
!!$        error = error + SUM((diag(shift+1:shift+nlocal)*res(shift+1:shift+nlocal))**2*dA)/ error_scale
          !note res is already normalized by diag, so it measures error in u
          tmp1 = SUM(res(shift+1:shift+nlocal)**2*dA)
          CALL parallel_global_sum( REAL=tmp1 )
          error = error + tmp1/ error_scale 
          
       END DO
       
       error = SQRT( error/REAL(ne_local) )
       
       !PRINT *,'Using Relative Error'
       
       IF(diagnostics_elliptic) &
            WRITE (6,'("BICGSTAB iteration ",i3,1x," l2 error = ",es11.4," min_error_scale= ",es11.4," max_error_scale= ",es11.4)') &
            i, error, minmax_error_scale
       !PAUSE
       
       !IF ( ALL( errors(1:ne_local) <= tol * error_scales(1:ne_local) ) .OR. i==len) EXIT
       ! tmpl == do continue
       tmpl = .NOT.( (error <= tol .OR. i==len) .AND. (i > 0 .OR. len == 0) )
       CALL parallel_global_sum( LOGICALOR=tmpl )
       IF ( .NOT.tmpl ) EXIT
       !-------------------------------------------------------------

       i = i+1

       ro_old = ro
       !PRINT *,'MINMAX(res0(1:nlocal) ', MINVAL(res0(1:nlocal)), MAXVAL(res0(1:nlocal))
       !PRINT *,'MINMAX(res0(nlocal+1:2*nlocal) ', MINVAL(res0(nlocal+1:2*nlocal)), MAXVAL(res0(nlocal+1:2*nlocal))
       !PRINT *,'MINMAX(res0(2*nlocal+1:3*nlocal) ', MINVAL(res0(2*nlocal+1:3*nlocal)), MAXVAL(res0(2*nlocal+1:3*nlocal))
       !PRINT *,'MINMAX(res0(3*nlocal+1:4*nlocal) ', MINVAL(res0(3*nlocal+1:4*nlocal)), MAXVAL(res0(3*nlocal+1:4*nlocal))
       !PRINT *,'MINMAX(res0(4*nlocal+1:5*nlocal) ', MINVAL(res0(4*nlocal+1:5*nlocal)), MAXVAL(res0(4*nlocal+1:5*nlocal))
       !PRINT *,'MINMAX(res(1:nlocal) ', MINVAL(res(1:nlocal)), MAXVAL(res(1:nlocal))
       !PRINT *,'MINMAX(res(nlocal+1:2*nlocal) ', MINVAL(res(nlocal+1:2*nlocal)), MAXVAL(res(nlocal+1:2*nlocal))
       !PRINT *,'MINMAX(res(2*nlocal+1:3*nlocal) ', MINVAL(res(2*nlocal+1:3*nlocal)), MAXVAL(res(2*nlocal+1:3*nlocal))
       !PRINT *,'MINMAX(res(3*nlocal+1:4*nlocal) ', MINVAL(res(3*nlocal+1:4*nlocal)), MAXVAL(res(3*nlocal+1:4*nlocal))
       !PRINT *,'MINMAX(res(4*nlocal+1:5*nlocal) ', MINVAL(res(4*nlocal+1:5*nlocal)), MAXVAL(res(4*nlocal+1:5*nlocal))
       !PRINT *,'MINMAX(res0 ', MINVAL(res0), MAXVAL(res0)
       !PRINT *,'MINMAX(res ', MINVAL(res), MAXVAL(res)

       !PRINT *,'DOT_PRODUCT (res0(1:nlocal), res(1:nlocal)) ', DOT_PRODUCT (res0(1:nlocal), res(1:nlocal))
       !PRINT *,'DOT_PRODUCT (res0(nlocal+1:2*nlocal), res(nlocal+1:2*nlocal)) ', &
       !         DOT_PRODUCT (res0(nlocal+1:2*nlocal), res(nlocal+1:2*nlocal))
       !PRINT *,'DOT_PRODUCT (res0(2*nlocal+1:3*nlocal), res(2*nlocal+1:3*nlocal)) ', &
       !         DOT_PRODUCT (res0(2*nlocal+1:3*nlocal), res(2*nlocal+1:3*nlocal))
       !PRINT *,'DOT_PRODUCT (res0(3*nlocal+1:4*nlocal), res(3*nlocal+1:4*nlocal)) ', &
       !         DOT_PRODUCT (res0(3*nlocal+1:4*nlocal), res(3*nlocal+1:4*nlocal))
       !PRINT *,'DOT_PRODUCT (res0(4*nlocal+1:5*nlocal), res(4*nlocal+1:5*nlocal)) ', &
       !         DOT_PRODUCT (res0(4*nlocal+1:5*nlocal), res(4*nlocal+1:5*nlocal))


       ro = DOT_PRODUCT (res0, res) 
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=ro )
#endif
!!$       PRINT *,'ro ', ro

       !!DO itmp=1,n
       !!   ro = ro + res(itmp) * res0(itmp)
       !!   print *, itmp, ro
       !!END DO

       b1 = (ro/ro_old) * (alpha/omega1)
       !PRINT *,'b1',b1

       p = res + b1 * (p - omega1 * v)
!!$       PRINT *,'MINMAX(p)',MINVAL(p),MAXVAL(p)

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) p(shift+1:ie*nlocal)= p(shift+1:ie*nlocal)-p(shift+iclip) 
       END DO

       v = Lulocal (jlev, p, nlocal, ne_local, meth)/diag
!!$       PRINT *, 'MINMAX(v)=', MINVAL(v), MAXVAL(v)
       !PAUSE 'in BiCGSTAB after Lcn'

       !**** note if v = 0, then p is null space of operator Lulocal
       !PRINT *,'MINMAX(v)',MINVAL(v),MAXVAL(v)

       tmp1 = DOT_PRODUCT (res0, v)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
#endif
       alpha = ro / tmp1
!!$       PRINT *,'alpha ', alpha

       s1 = res - alpha * v
!!$       PRINT *,'MINMAX(s1)',MINVAL(s1),MAXVAL(s1)
!!$       PRINT *,'MINMAX(res)',MINVAL(res),MAXVAL(res)
!!$       PRINT *,'MINMAX(v)',MINVAL(v),MAXVAL(v)
       !PRINT *,'MINMAX(s1(1:nlocal) ', MINVAL(s1(1:nlocal)), MAXVAL(s1(1:nlocal))
       !PRINT *,'MINMAX(s1(nlocal+1:2*nlocal) ', MINVAL(s1(nlocal+1:2*nlocal)), MAXVAL(s1(nlocal+1:2*nlocal))
       !PRINT *,'MINMAX(s1(2*nlocal+1:3*nlocal) ', MINVAL(s1(2*nlocal+1:3*nlocal)), MAXVAL(s1(2*nlocal+1:3*nlocal))
       !PRINT *,'MINMAX(s1(3*nlocal+1:4*nlocal) ', MINVAL(s1(3*nlocal+1:4*nlocal)), MAXVAL(s1(3*nlocal+1:4*nlocal))
       !PRINT *,'MINMAX(s1(4*nlocal+1:5*nlocal) ', MINVAL(s1(4*nlocal+1:5*nlocal)), MAXVAL(s1(4*nlocal+1:5*nlocal))
       !PAUSE

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) s1(shift+1:ie*nlocal)= s1(shift+1:ie*nlocal)-s1(shift+iclip) 
       END DO

       t_local = Lulocal (jlev, s1, nlocal, ne_local, meth)/diag
!!$       PRINT *,'MINMAX(t_local)',MINVAL(t_local),MAXVAL(t_local)
       !PAUSE

       tmpl = (MAXVAL(ABS(t_local)) >= floor)
#ifdef MULTIPROC
       CALL parallel_global_sum( LOGICALOR=tmpl )
#endif
       IF (tmpl) THEN
          tmp1 = DOT_PRODUCT (t_local, s1)
          tmp2 = DOT_PRODUCT (t_local, t_local)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
       CALL parallel_global_sum( REAL=tmp2 )
#endif
          omega1 = tmp1 / tmp2
       ELSE
          omega1 = 0.0_pr
       END IF
!!$       PRINT *,'omega1 ',omega1

       u_local = u_local + alpha*p + omega1*s1
!!$       PRINT *,'MINMAX(u_local)',MINVAL(u_local),MAXVAL(u_local)
       res = s1 - omega1 * t_local
    END DO

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u_local(shift+1:ie*nlocal)= u_local(shift+1:ie*nlocal)-u_local(shift+iclip) 
    END DO


  END SUBROUTINE BiCGSTAB
!
  SUBROUTINE gmres (jlev, kry, nlocal, ne_local, meth, clip, psi, b_loc, Lulocal, Lulocal_diag)
    !--Solves a linear system of the form Apsi = b, using initial guess psi0 
    USE precision
    USE elliptic_vars
    USE pde
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, kry, nlocal, ne_local, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN):: clip
    INTEGER :: i, j, info, kryh, ntotal, ie, shift
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN) :: b_loc
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: psi
    REAL (pr), DIMENSION (nlocal*ne_local) :: w, res
    REAL (pr), DIMENSION (nlocal*ne_local, kry+1) :: v 
    REAL (pr), DIMENSION (kry+1, kry) :: hess
    REAL (pr)                         :: hess_last
    REAL (pr), DIMENSION (kry+1) :: e1
    REAL (pr) :: beta_loc, scl_local
    REAL (pr), DIMENSION (kry+(kry+1)*32) :: work
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag_tmp ! local result of Lulocal_diag
    !  REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_tmp ! temp array
    INTEGER :: iclip
    INTEGER :: nlocal_global
    REAL(pr) :: tmp1, tmp2, tmp3

    INTERFACE 
       FUNCTION Lulocal (jlev, u_local, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 0: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    PRINT *,'nlocal=',nlocal,'ne_local=',ne_local,'iclip=',iclip,'clip=',clip
#endif

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO
    
#ifdef DEBUG_GMRES
    PRINT *, 'gmres 1: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
#endif

    nlocal_global = nlocal
    tmp1 = SUM(psi(:)**2)
    tmp2 = SUM(b_loc(:)**2)
#ifdef MULTIPROC
    CALL parallel_global_sum( INTEGER=nlocal_global )
    CALL parallel_global_sum( REAL=tmp1 )
    CALL parallel_global_sum( REAL=tmp2 )
#endif
    
    scl_local =  MAX(SQRT(tmp1/REAL(nlocal_global*ne_local,pr)),SQRT(tmp2/REAL(nlocal_global*ne_local,pr)),1.e-12_pr)
    
    ntotal = nlocal*ne_local
    !kryh = MIN(kry,ntotal)
    kryh = kry
    hess_last = HUGE(hess_last) !set hass_last to max possile value
    
    
#ifdef DEBUG_GMRES
    PRINT *, '=========== gmres==============='
    PRINT *, 'scl_local=',scl_local,'kryh=',kryh,'hess_last=',hess_last
#endif

    !
    ! Call Lulocal_diag once and store result 
    !
    Lulocal_diag_tmp = Lulocal_diag(jlev, psi, nlocal, ne_local, meth)



#ifdef DEBUG_GMRES
    !  Lulocal_tmp = Lulocal (jlev, psi, nlocal, ne_local, meth) !TEST
    !Lulocal_diag_tmp = 1.0_pr
    PRINT *,'gmres Lulocal_diag_tmp', MINVAL(Lulocal_diag_tmp), MAXVAL(Lulocal_diag_tmp)
    !, SQRT(SUM(Lulocal_diag_tmp*Lulocal_diag_tmp))!TESTDG
    !PRINT *,'gmres ', MINVAL(Lulocal_tmp), MAXVAL(Lulocal_tmp), SQRT(SUM(Lulocal_tmp*Lulocal_tmp))!TESTDG
    PRINT *,'gmres b_loc', MINVAL(b_loc), MAXVAL(b_loc) !, SQRT(SUM(b_loc*b_loc))!TESTDG
    PRINT *, 'gmres 1.1: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    !PRINT *, 'calling Lulocal_diag() from gmres(), meth = ', meth
    !PRINT *, 'MINMAX(b_loc=)', MINVAL(b_loc), MAXVAL(b_loc)
#endif


    res = 0.0_pr

    res = ( b_loc - Lulocal (jlev, psi, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

	IF (debug_level > 0) PRINT *, 'res:', MINVAL(res), MAXVAL(res), MINVAL(ABS(res)), MAXVAL(ABS(res))


#ifdef DEBUG_GMRES
    !PRINT *, res
    !PAUSE 'in gmres'
    !PRINT *, b_loc
    PRINT *,'gmres res=', MINVAL(res), MAXVAL(res)!, SQRT(SUM(res*res))!TESTDG
    PRINT *, 'gmres 2: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    !TESTDG  PRINT *,'TEST L2norm psi(:,ie) (real space, in gmres )1 ' , SUM( psi(:)**2 )
    !PRINT *,'gmres ', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG
#endif



    tmp1 = DOT_PRODUCT (res, res)
#ifdef MULTIPROC
    CALL parallel_global_sum( REAL=tmp1 )
#endif
    beta_loc = SQRT ( tmp1 )


#ifdef DEBUG_GMRES
    WRITE(*,'("beta_loc = ", e21.11 )') beta_loc !TESTDG
#endif


    hess = 0.0_pr
    w    = 0.0_pr
    v    = 0.0_pr
    v(:,1) = res / MAX(beta_loc,1.0e-24_pr) 
    j = 1 

    DO WHILE( j <= kryh ) 

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) v(shift+1:ie*nlocal,j)= v(shift+1:ie*nlocal,j)-v(shift+iclip,j) 
       END DO
       !PRINT *, 'calling Lulocal_diag() 2 from gmres(), meth = ', meth


       w = Lulocal(jlev, v(:,j), nlocal, ne_local, meth) / Lulocal_diag_tmp


#ifdef DEBUG_GMRES
       PRINT *,'    gmres w', MINVAL(w), MAXVAL(w), SQRT(SUM(w*w))!TESTDG
       !PRINT *,'TEST gmres j, w', j,w
#endif


       DO i = 1, j
          hess (i,j) = DOT_PRODUCT (v(:,i), w)
#ifdef MULTIPROC
          CALL parallel_global_sum( REAL=hess (i,j) )
#endif

#ifdef DEBUG_GMRES
          PRINT *,'    TEST gmres i, v(:,i)',i, MINVAL(v(:,i)), MAXVAL(v(:,i))
#endif
          
          w = w - v(:,i) * hess(i,j) 
       END DO
       
       tmp1 = DOT_PRODUCT (w, w)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
#endif
       hess(j+1,j) = SQRT ( tmp1 )

       !OLD IF(hess(j+1,j) > 1.e-12_pr )  THEN
       IF(hess(j+1,j) > tol_gmres * scl_local .AND. .NOT. ( tol_gmres_stop_if_larger .AND. hess(j+1,j) > hess_last)  )  THEN
          v(:,j+1) = w / hess (j+1,j)
       ELSE
          IF( hess(j+1,j) > hess_last ) PRINT *,'Exiting gmres iteration hess(j+1,j) > hess_last'
          v(:,j+1) = 0.0_pr
          kryh=j
       END IF
       hess_last = hess(j+1,j) ! save last error criterion

       IF(diagnostics_elliptic) WRITE (*,'("GMRES it = ",I4 ," Err = ",  es21.11 )') j, hess(j+1,j)
       j = j+1

    END DO
    e1 = 0.0_pr ; e1(1) = beta_loc
    
    
#ifdef DEBUG_GMRES
    !PRINT *,'gmres before DGLES kryh, info', kryh, info
    !PRINT *,'    gmres before DGLES hess ', hess
    !PRINT *,'    gmres before DGLES e1 ', e1
    !PRINT *,'    gmres before DGLES work ', par_rank, MINVAL(work), MAXVAL(work)
#endif

    
    CALL DGELS ('N', kryh+1, kryh, 1, hess, kry+1, e1, kry+1, work, kry+(kry+1)*32, info)

    
#ifdef DEBUG_GMRES
    PRINT *,'    gmres after  DGLES e1(1:kryh) ,', e1(1:kryh)
#endif



    IF (info /=0) WRITE (6,'(i3)') info

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 3: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    PRINT *, 'gmres 3: MIN/MAX(v)=',MINVAL(v),MAXVAL(v)
    PRINT *, 'gmres 3: MIN/MAX(e1)=',MINVAL(e1),MAXVAL(e1)
#endif

    psi = psi + MATMUL (v(1:nlocal*ne_local,1:kryh), e1(1:kryh))

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 4: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    PRINT *, 'gmres 3: MIN/MAX(v)=',MINVAL(v),MAXVAL(v)
    PRINT *, 'gmres 3: MIN/MAX(e1)=',MINVAL(e1),MAXVAL(e1)
#endif

    
    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO
#ifdef DEBUG_GMRES
    PRINT *, 'gmres 5: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
#endif

  END SUBROUTINE gmres
#ifdef DEBUG_GMRES
#undef DEBUG_GMRES
#endif

  !
  !**************************************************************************
  !
  SUBROUTINE Jacoby(u_local, f_local, jlev, nlocal, ne_local, len, meth, clip, Lulocal, Lulocal_diag)
    USE precision
    USE sizes
    USE elliptic_vars
    USE share_consts
    USE parallel
    IMPLICIT NONE
!!$     END IF
    INTEGER, INTENT(IN) :: nlocal, ne_local, jlev, len, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN) :: clip
    REAL (pr), DIMENSION (1:nlocal*ne_local), INTENT (INOUT) :: u_local
    REAL (pr), DIMENSION (1:nlocal*ne_local), INTENT (IN) :: f_local
    REAL (pr), DIMENSION (1:nlocal*ne_local)              :: res
    INTEGER :: i,k,ie,shift, len_h
    INTEGER :: iclip
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag_tmp
    LOGICAL, PARAMETER :: print_diag_Jacoby = .FALSE.
    LOGICAL :: update_bnd_points
    INTERFACE
!!$     SUBROUTINE wlt_projection(u_local, j_in, j_out, nlocal, type)
!!$       USE precision
!!$       USE sizes
!!$       USE elliptic_vars
!!$       USE share_consts
!!$       IMPLICIT NONE
!!$       INTEGER, INTENT(IN) :: nlocal, j_in, j_out, type
!!$       REAL (pr), DIMENSION (1:nlocal), INTENT (INOUT) :: u_local
!!$     END SUBROUTINE wlt_projection
       FUNCTION Lulocal (jlev, u_local, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev, u, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

#ifdef DEBUG_JACOBY
    WRITE (*,'( "Entering Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u_local) , MAXVAL(u_local)
    WRITE (*,'( "Entering Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f_local) , MAXVAL(f_local)
!!$    PRINT *, 'u=', u
#endif

    !
    ! call Lulocal_diag once anc save result
    !
    Lulocal_diag_tmp = 0.0_pr
    Lulocal_diag_tmp = Lulocal_diag (jlev, u_local, nlocal, ne_local, meth)
!!$    Lulocal_diag_tmp = 1.0_pr
    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) u_local(shift+1:ie*nlocal)= u_local(shift+1:ie*nlocal)-u_local(shift+iclip) 
    END DO

    
#ifdef DEBUG_JACOBY
    PRINT *, 'nlocal=',nlocal,'len=',len
    PRINT *, 'u0:', MINVAL(ABS(u_local)), MAXVAL(ABS(u_local))
    PRINT *, 'MINMAX_diag', jlev, nlocal, Nwlt_lev(jlev,1),MINVAL(ABS(Lulocal_diag_tmp)),MAXVAL(ABS(Lulocal_diag_tmp))
    WRITE (*,'( "1 MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u_local) , MAXVAL(u_local)
#endif


    DO k = 1,len


       !PRINT *, 'calling Lulocal_diag() 2 from Jacoby(), meth = ', meth
       res = ( f_local - Lulocal (jlev, u_local, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

!!$       PRINT *, 'f0:', MINVAL(ABS(f)), MAXVAL(ABS(f_local))
       !PRINT *, 'Lulocal0:', MINVAL(ABS(Lulocal (jlev, u_local, nlocal, ne_local, meth))), MAXVAL(ABS(Lulocal (jlev, u_local, nlocal, ne_local, meth)))
!!$       PRINT *, 'f0:', MINVAL(ABS(Lulocal_diag_tmp)), MAXVAL(ABS(Lulocal_diag_tmp))
!!$       PRINT *, 'res0:', MINVAL(ABS(res)), MAXVAL(ABS(res))
       
       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          ! updating internal points
          u_local(shift+1:shift+Nwlt_lev(jlev,0))=u_local(shift+1:shift+Nwlt_lev(jlev,0)) + w2*res(shift+1:shift+Nwlt_lev(jlev,0))
       END DO


!!$       WRITE (*,'( "k=",I3,", MinMAxVAL u ", 2(es15.7), " " )') k,MINVAL(u_local) , MAXVAL(u_local)

#ifdef DEBUG_JACOBY
       PRINT *, 'Nwlt_lev(j_lev,0:1)=',Nwlt_lev(j_lev,0:1)
#endif

       ! updating boundary points
       update_bnd_points = ( Nwlt_lev(j_lev,1) >  Nwlt_lev(j_lev,0) )
#ifdef MULTIPROC
       CALL parallel_global_sum ( LOGICALOR=update_bnd_points )
#endif
       IF( update_bnd_points .AND. .NOT.OLEG_CHANGE) THEN
          DO i = 1, 2
             !PRINT *, 'calling Lulocal_diag() 1 from Jacoby(), meth = ', meth

             !PRINT *, 'f:', MINVAL(ABS(f_local)), MAXVAL(ABS(f_local))
             !PRINT *, jlev, nlocal, ne_local, meth, size(u_local)

             res = ( f_local - Lulocal (jlev, u_local, nlocal, ne_local, meth) ) / Lulocal_diag_tmp
!!$
!!$             PRINT *, 'f1:', MINVAL(ABS(f_local)), MAXVAL(ABS(f_local))
!!$             PRINT *, 'u1:', MINVAL(ABS(u_local)), MAXVAL(ABS(u_local))
!!$             PRINT *, 'Lulocal1:', MINVAL(ABS(Lulocal (jlev, u_local, nlocal, ne_local, meth))), MAXVAL(ABS(Lulocal (jlev, u_local, nlocal, ne_local, meth)))
!!$             PRINT *, 'f1:', MINVAL(ABS(Lulocal_diag_tmp)), MAXVAL(ABS(Lulocal_diag_tmp))
!!$             PRINT *, 'res1:', MINVAL(ABS(res)), MAXVAL(ABS(res))
       
             DO ie=1, ne_local
                shift=(ie-1)*nlocal
                ! updating boundary points
                u_local(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)=u_local(shift+Nwlt_lev(jlev,0)+1:ie*nlocal) + w3*res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal)
             END DO
!!$             PRINT *, 'u:', MINVAL(ABS(u_local)), MAXVAL(ABS(u_local))

             DO ie=1, ne_local
                shift=(ie-1)*nlocal
                !clipping the solution for ie variable
                IF(clip(ie) == 1) u_local(shift+1:ie*nlocal)= u_local(shift+1:ie*nlocal)-u_local(shift+iclip) 
             END DO

#ifdef DEBUG_JACOBY
             IF(print_diag_Jacoby) THEN
                PRINT *, 'k,i=',k,i
                DO ie=1, ne_local
                   shift=(ie-1)*nlocal
                   PRINT *, 'Internal: ie = ',ie
                   WRITE(*,'("  ||res||_inf=",E12.5," ||res||_2=",E12.5)') MAXVAL(ABS(res(shift+1:shift+Nwlt_lev(jlev,0)))),&
                        SQRT(DOT_PRODUCT(res(shift+1:shift+Nwlt_lev(jlev,0)),res(shift+1:shift+Nwlt_lev(jlev,0)))/nlocal)
                   PRINT *, 'Boundary: '
                   WRITE(*,'("  ||res||_inf=",E12.5," ||res||_2=",E12.5)') MAXVAL(ABS(res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal))),&
                        SQRT(DOT_PRODUCT(res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal),res(shift+Nwlt_lev(jlev,0)+1:ie*nlocal))/nlocal)
                   PRINT *,' '
                END DO
             END IF
#endif

          END DO
       END IF


!!$     IF(.TRUE.) THEN 
!!$        DO ie=1, ne_local
!!$           CALL wlt_projection(u_local((ie-1)*nlocal+1:ie*nlocal), jlev, jlev, nlocal, NORMAL)
!!$       END DO
!!$     END IF

    END DO

#ifdef DEBUG_JACOBY
    WRITE (*,'( "LEAVING Jacoby MinMAxVAL u ", 2(es15.7), " " )') MINVAL(u_local) , MAXVAL(u_local)
    WRITE (*,'( "LEAVING Jacoby MinMAxVAL f ", 2(es15.7), " " )') MINVAL(f_local) , MAXVAL(f_local)
!!$    PRINT *, 'U=', u
#undef DEBUG_JACOBY
#endif
    
  END SUBROUTINE Jacoby

  !
  ! Purpose: test only for nonlinear systems.
  SUBROUTINE NGMRES (jlev, kry, nlocal, ne_local, meth, clip, psi, b_loc, Lulocal, Lulocal_diag)
    !--Solves a linear system of the form Apsi = b, using initial guess psi0 
    USE precision
    USE elliptic_vars
    USE pde
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, kry, nlocal, ne_local, meth
    INTEGER, DIMENSION(ne_local), INTENT(IN):: clip
    INTEGER :: i, j, info, kryh, ntotal, ie, shift
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN) :: b_loc
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: psi
    REAL (pr), DIMENSION (nlocal*ne_local) :: w, res
    REAL (pr), DIMENSION (nlocal*ne_local, kry+1) :: v 
    REAL (pr), DIMENSION (kry+1, kry) :: hess
    REAL (pr)                         :: hess_last
    REAL (pr), DIMENSION (kry+1) :: e1
    REAL (pr) :: beta_loc, scl_local
    REAL (pr), DIMENSION (kry+(kry+1)*32) :: work
    REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag_tmp ! local result of Lulocal_diag
    !  REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_tmp ! temp array
    INTEGER :: iclip
    INTEGER :: nlocal_global
    REAL(pr) :: tmp1, tmp2, tmp3

    INTERFACE 
       FUNCTION Lulocal (jlev, u_local, nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u_local
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal
       END FUNCTION Lulocal
       FUNCTION Lulocal_diag (jlev,  nlocal, ne_local, meth)
         USE precision
         USE sizes
         USE pde
         IMPLICIT NONE
         INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
         REAL (pr), DIMENSION (nlocal*ne_local) :: Lulocal_diag
       END FUNCTION Lulocal_diag
    END INTERFACE

    iclip = i_clip(jlev)

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 0: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    PRINT *,'nlocal=',nlocal,'ne_local=',ne_local,'iclip=',iclip,'clip=',clip
#endif

    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 1: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
#endif

    nlocal_global = nlocal
    tmp1 = SUM(psi(:)**2)
    tmp2 = SUM(b_loc(:)**2)
#ifdef MULTIPROC
    CALL parallel_global_sum( INTEGER=nlocal_global )
    CALL parallel_global_sum( REAL=tmp1 )
    CALL parallel_global_sum( REAL=tmp2 )
#endif

    scl_local =  MAX(SQRT(tmp1/REAL(nlocal_global*ne_local,pr)),SQRT(tmp2/REAL(nlocal_global*ne_local,pr)),1.e-12_pr)

    ntotal = nlocal*ne_local
    !kryh = MIN(kry,ntotal)
    kryh = kry
    hess_last = HUGE(hess_last) !set hass_last to max possile value


#ifdef DEBUG_GMRES
    PRINT *, '=========== gmres==============='
    PRINT *, 'scl_local=',scl_local,'kryh=',kryh,'hess_last=',hess_last
#endif

    !
    ! Call Lulocal_diag once and store result 
    !
    Lulocal_diag_tmp = Lulocal_diag(jlev, nlocal, ne_local, meth)



#ifdef DEBUG_GMRES
    !  Lulocal_tmp = Lulocal (jlev, psi, nlocal, ne_local, meth) !TEST
    !Lulocal_diag_tmp = 1.0_pr
    PRINT *,'gmres Lulocal_diag_tmp', MINVAL(Lulocal_diag_tmp), MAXVAL(Lulocal_diag_tmp)
    !, SQRT(SUM(Lulocal_diag_tmp*Lulocal_diag_tmp))!TESTDG
    !PRINT *,'gmres ', MINVAL(Lulocal_tmp), MAXVAL(Lulocal_tmp), SQRT(SUM(Lulocal_tmp*Lulocal_tmp))!TESTDG
    PRINT *,'gmres b_loc', MINVAL(b_loc), MAXVAL(b_loc) !, SQRT(SUM(b_loc*b_loc))!TESTDG
    PRINT *, 'gmres 1.1: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    !PRINT *, 'calling Lulocal_diag() from gmres(), meth = ', meth
    !PRINT *, 'MINMAX(b_loc=)', MINVAL(b_loc), MAXVAL(b_loc)
#endif


    res = 0.0_pr

    res = ( b_loc - Lulocal (jlev, psi, nlocal, ne_local, meth) ) / Lulocal_diag_tmp

    IF (debug_level > 0) PRINT *, 'res:', MINVAL(res), MAXVAL(res), MINVAL(ABS(res)), MAXVAL(ABS(res))


#ifdef DEBUG_GMRES
    !PRINT *, res
    !PAUSE 'in gmres'
    !PRINT *, b_loc
    PRINT *,'gmres res=', MINVAL(res), MAXVAL(res)!, SQRT(SUM(res*res))!TESTDG
    PRINT *, 'gmres 2: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    !TESTDG  PRINT *,'TEST L2norm psi(:,ie) (real space, in gmres )1 ' , SUM( psi(:)**2 )
    !PRINT *,'gmres ', MINVAL(res), MAXVAL(res), SQRT(SUM(res*res))!TESTDG
#endif



    tmp1 = DOT_PRODUCT (res, res)
#ifdef MULTIPROC
    CALL parallel_global_sum( REAL=tmp1 )
#endif
    beta_loc = SQRT ( tmp1 )


#ifdef DEBUG_GMRES
    WRITE(*,'("beta_loc = ", e21.11 )') beta_loc !TESTDG
#endif


    hess = 0.0_pr
    w    = 0.0_pr
    v    = 0.0_pr
    v(:,1) = res / MAX(beta_loc,1.0e-24_pr) 
    j = 1 

    DO WHILE( j <= kryh ) 

       DO ie=1, ne_local
          shift=(ie-1)*nlocal
          !clipping the solution for ie variable
          !Oleg: this feature seem to cause problem with convergence, since it changes the orthogolanilzation
          !IF(clip(ie) == 1) v(shift+1:ie*nlocal,j)= v(shift+1:ie*nlocal,j)-v(shift+iclip,j) 
       END DO
       !PRINT *, 'calling Lulocal_diag() 2 from gmres(), meth = ', meth


       w = Lulocal(jlev, v(:,j), nlocal, ne_local, meth) / Lulocal_diag_tmp


#ifdef DEBUG_GMRES
       PRINT *,'    gmres w', MINVAL(w), MAXVAL(w), SQRT(SUM(w*w))!TESTDG
       !PRINT *,'TEST gmres j, w', j,w
#endif


       DO i = 1, j
          hess (i,j) = DOT_PRODUCT (v(:,i), w)
#ifdef MULTIPROC
          CALL parallel_global_sum( REAL=hess (i,j) )
#endif

#ifdef DEBUG_GMRES
          PRINT *,'    TEST gmres i, v(:,i)',i, MINVAL(v(:,i)), MAXVAL(v(:,i))
#endif

          w = w - v(:,i) * hess(i,j) 
       END DO

       tmp1 = DOT_PRODUCT (w, w)
#ifdef MULTIPROC
       CALL parallel_global_sum( REAL=tmp1 )
#endif
       hess(j+1,j) = SQRT ( tmp1 )

       !OLD IF(hess(j+1,j) > 1.e-12_pr )  THEN
       IF(hess(j+1,j) > tol_gmres * scl_local .AND. .NOT. ( tol_gmres_stop_if_larger .AND. hess(j+1,j) > hess_last)  )  THEN
          v(:,j+1) = w / hess (j+1,j)
       ELSE
          IF( hess(j+1,j) > hess_last ) PRINT *,'Exiting gmres iteration hess(j+1,j) > hess_last'
          v(:,j+1) = 0.0_pr
          kryh=j
       END IF
       hess_last = hess(j+1,j) ! save last error criterion

       IF(diagnostics_elliptic) WRITE (*,'("GMRES it = ",I4 ," Err = ",  es21.11 )') j, hess(j+1,j)
       j = j+1

    END DO
    e1 = 0.0_pr ; e1(1) = beta_loc


#ifdef DEBUG_GMRES
    !PRINT *,'gmres before DGLES kryh, info', kryh, info
    !PRINT *,'    gmres before DGLES hess ', hess
    !PRINT *,'    gmres before DGLES e1 ', e1
    !PRINT *,'    gmres before DGLES work ', par_rank, MINVAL(work), MAXVAL(work)
#endif


    CALL DGELS ('N', kryh+1, kryh, 1, hess, kry+1, e1, kry+1, work, kry+(kry+1)*32, info)


#ifdef DEBUG_GMRES
    PRINT *,'    gmres after  DGLES e1(1:kryh) ,', e1(1:kryh)
#endif



    IF (info /=0) WRITE (6,'(i3)') info

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 3: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    PRINT *, 'gmres 3: MIN/MAX(v)=',MINVAL(v),MAXVAL(v)
    PRINT *, 'gmres 3: MIN/MAX(e1)=',MINVAL(e1),MAXVAL(e1)
#endif

    psi = psi + MATMUL (v(1:nlocal*ne_local,1:kryh), e1(1:kryh))

#ifdef DEBUG_GMRES
    PRINT *, 'gmres 4: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
    PRINT *, 'gmres 3: MIN/MAX(v)=',MINVAL(v),MAXVAL(v)
    PRINT *, 'gmres 3: MIN/MAX(e1)=',MINVAL(e1),MAXVAL(e1)
#endif


    DO ie=1, ne_local
       shift=(ie-1)*nlocal
       !clipping the solution for ie variable
       IF(clip(ie) == 1) psi(shift+1:ie*nlocal)= psi(shift+1:ie*nlocal)-psi(shift+iclip) 
    END DO
#ifdef DEBUG_GMRES
    PRINT *, 'gmres 5: MIN/MAX(psi)=',MINVAL(psi),MAXVAL(psi)
#endif

  END SUBROUTINE NGMRES
  !
#endif ! LINSOLVE_TEST
  !
  !
  PURE FUNCTION i_clip (j) 
    IMPLICIT NONE 
    INTEGER, INTENT (IN):: j
    INTEGER :: i_clip

    IF (MINVAL(prd) == 1) THEN  ! all directions periodic 
       i_clip = 1
    ELSE ! atleast one direction is non-periodic
       i_clip = Nwlt_lev(j,0) + 1 + mxyz(2)/2
    END IF


  END FUNCTION i_clip

END MODULE nonlinear

