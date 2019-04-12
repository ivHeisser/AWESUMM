module init_setups
  USE precision
  implicit none
  integer, public :: npt
  integer, public :: n_order   !order of derivative schemes = 2 * n_order
  real(pr), public :: length_ode, h_ode
  integer, public :: curv_flag !curvilinear mapping flag: 0 - off, 1 - on
  real(pr), public :: length_curv_ode, mesh_param_ode
  real(pr), allocatable, dimension(:), public :: xx_ode ! uniform computational grids
  real(pr), allocatable, dimension(:), public :: x_ode  ! physical grids with clustering
  real(pr), allocatable, dimension(:), public :: curv_jac ! curvilinear jacobian -- analytical here
  real(pr), allocatable, dimension(:,:), protected :: wgh_df_ode, wgh_d2f_ode
  integer, allocatable, dimension(:,:,:), protected :: lh_diff_ode
 
contains

subroutine read_input_ransode()
#ifndef TESTMODE
  USE parallel
  USE input_file_reader
#endif
  implicit none
  integer :: i

#ifdef TESTMODE
  !npt = 11
  write(*,*) 'Please enter no. of grid points'
  read(*,*) npt
#else
  call input_integer ('npt_odes',npt,'stop', 'npt_odes: number of grid points for the RANS ODEs')
#endif

  n_order = 1
  !-----SANITY CHECK-----
  if(n_order .ne. 1) then
#ifdef TESTMODE
     print *, 'ERROR: the current solver for RANS ODEs should only use second order centered finite difference derivatives'
#else
     if(par_rank .eq. 0) print *, 'ERROR: the current solver for RANS ODEs should only use second order centered finite difference derivatives'
     call parallel_finalize
#endif
     stop
  end if

  length_ode = 1.0_pr
  h_ode = length_ode/(real(npt,pr)-1.0_pr)

#ifdef TESTMODE
  write(*,*) 'Please enter curv_flag: 0 - off, 1 - on '
  read(*,*) curv_flag
#else
  call input_integer ('curv_flag',curv_flag,'stop', 'curv_flag: options for the curvilinear mesh for the RANS ODEs, 0 - off, 1 - on')
#endif

  if(allocated(xx_ode)) deallocate(xx_ode)
  allocate(xx_ode(npt))
  if(allocated(x_ode)) deallocate(x_ode)
  allocate(x_ode(npt))

  do i = 1,npt
    xx_ode(i) = 0.0_pr + (i-1)*h_ode
  end do

  if(curv_flag == 1) then
#ifdef TESTMODE
    !length_curv_ode = 8.0_pr*atan(1.0_pr)
    !mesh_param_ode = 0.5_pr
    write(*,*) 'Please enter length_curv_ode'
    read(*,*) length_curv_ode
    write(*,*) 'Please enter mesh_param_ode'
    read(*,*) mesh_param_ode
#else
    call input_real ('length_curv_ode',length_curv_ode,'stop', 'length_curv_ode: curvilinear domain length of the RANS ODEs')
    call input_real ('mesh_param_ode',mesh_param_ode,'stop', 'mesh_param_ode: curvilinear mesh clustering parameter for the RANS ODEs')
#endif


    if(allocated(curv_jac)) deallocate(curv_jac)
    allocate(curv_jac(npt))

    x_ode(:) = xx_ode(:)
    x_ode(:) = 1.0_pr + tanh( mesh_param_ode * ( ( x_ode(:) - 0.0_pr )/length_ode - 1.0_pr ) ) / tanh( mesh_param_ode )
    x_ode(:) = x_ode(:) * length_curv_ode
    curv_jac(:) = length_curv_ode*mesh_param_ode/length_ode/tanh( mesh_param_ode ) * (1.0_pr - (tanh( mesh_param_ode * ( ( xx_ode(:) - 0.0_pr )/length_ode - 1.0_pr ) ))**2)
    curv_jac(:) = 1.0_pr/(curv_jac(:)+1.0e-12_pr)

    !do i = 1,npt
    ! write(*,'(I4, 3(es15.7))'), i, xx_ode(i), x_ode(i), curv_jac(i)
    !end do
  else
    x_ode(:) = xx_ode(:)
  end if
#ifdef TESTMODE
  PRINT *, 'dx_ode(1) ', x_ode(2) - x_ode(1)
#else
  IF (par_rank .EQ. 0) PRINT *, 'dx_ode(1) ', x_ode(2) - x_ode(1)
#endif
end subroutine read_input_ransode

subroutine setup_lh_bounds()
  implicit none
  integer :: k, i, ii_l, ii_h, i_l(1:2), i_h(1:2), nd_assym, nd_assym_bnd, nd2_assym, nd2_assym_bnd
  interface 
     function wgh_ddy(i,n_l,n_h,h)
       USE precision
       integer :: k, n_l, n_h
       real(pr) :: wgh_ddy, h
     end function
     function wgh_d2dy(i,n_l,n_h,h)
       USE precision
       integer :: k, n_l, n_h
       real(pr) :: wgh_d2dy, h
     end function
  end interface

  nd_assym = 2*n_order+1
  nd_assym_bnd = 2*n_order+1
  nd2_assym = 2*n_order+2
  nd2_assym_bnd = 2*n_order+2

  IF (.NOT.ALLOCATED(lh_diff_ode) ) &
       ALLOCATE(lh_diff_ode(1:2,0:1,0:npt-1))
       ALLOCATE(wgh_df_ode(-2*n_order-1:2*n_order+1,0:npt-1))
       ALLOCATE(wgh_d2f_ode(-2*n_order-1:2*n_order+1,0:npt-1))

  DO i = 0,npt-1
    !---------------------- 1-st derivative in x-direction ---------------
    ii_l =-MIN(i,n_order)
    ii_h = ii_l+2*n_order
    ii_h = MIN(ii_h, (npt-1-i))
    ii_l = ii_h-2*n_order
    ii_l = MAX(MIN(ii_l,0),-i)
    ii_h = MIN(MAX(ii_h,0),(npt-1-i))
    IF ( ii_l+ii_h == 0) THEN                                          ! the middle of the domain
       ii_l = ii_l
       ii_h = ii_h
    ELSEIF (ii_l+ii_h < 0 .AND. ii_h > 0) THEN        ! the right boundary
       !swapping the backward_bias <-> forward_bias 
       ii_l = MIN(MAX(ii_l,-ii_h-nd_assym,-i),ii_h-1)           
    ELSEIF (ii_l+ii_h < 0 .AND. ii_h == 0) THEN                         ! right on the right boundary 
       ii_l = MIN(MAX(ii_l,-nd_assym_bnd,-i),ii_h-1)
    ELSEIF (ii_l+ii_h > 0 .AND. ii_l < 0 ) THEN       !  the left boundary
       ii_h = MAX(MIN(ii_h,-ii_l+nd_assym,(npt-1-i)),ii_l+1)
    ELSEIF (ii_l+ii_h > 0 .AND. ii_l == 0 ) THEN                        ! right on the left boundary 
       ii_h = MAX(MIN(ii_h,nd_assym_bnd,(npt-1-i)),ii_l+1)    !comment if do not want reduce the order of derivative 
    END IF
    IF(ii_l >= ii_h) THEN
       PRINT *, 'ii_l >= ii_h'
    END IF
    
    lh_diff_ode(1,0,i) = ii_l
    lh_diff_ode(1,1,i) = ii_h

    !---------------------- 2-nd derivative in x-direction ---------------
    ii_l =-MIN(i,n_order)
    ii_h = ii_l+2*n_order
    ii_h = MIN(ii_h, (npt-1-i))
    ii_l = ii_h-2*n_order
    IF( ii_l > -n_order ) ii_h = ii_h+1
    IF( ii_h < n_order ) ii_l = ii_l-1
    ii_l = MAX(ii_l,-i) 
    ii_h = MIN(ii_h,(npt-1-i)) 
    IF(ii_l+ii_h<0) &
         ii_l = MIN(MAX(ii_l,-ii_h-nd2_assym),ii_h-2)
    IF(ii_l+ii_h>0) &
         ii_h = MAX(MIN(ii_h,-ii_l+nd2_assym),ii_l+2)
    IF(ii_l+ii_h < 0 .AND. ii_h == 0 ) &
         ii_l = MIN(MAX(ii_l,-nd2_assym_bnd,-i),ii_h-2)
    IF(ii_l+ii_h > 0 .AND. ii_l == 0 ) &
         ii_h = MAX(MIN(ii_h,nd2_assym_bnd,(npt-1-i)),ii_l+2)
    lh_diff_ode(2,0,i) = ii_l
    lh_diff_ode(2,1,i) = ii_h

    !write(*, '(5(I4, 1X))'), i, lh_diff_ode(1,0:1,i), lh_diff_ode(2,0:1,i)
  END DO

  DO i = 0,npt-1
    i_l(1)  = lh_diff_ode(1,0,i)
    i_h(1)  = lh_diff_ode(1,1,i)

    DO k = i_l(1),i_h(1)
       wgh_df_ode(k,i)  = wgh_ddy(k, i_l(1), i_h(1), h_ode)
       if(curv_flag == 1) then
         wgh_df_ode(k,i) = wgh_df_ode(k,i)*curv_jac(i+1)
       end if
    END DO

    i_l(2)  = lh_diff_ode(2,0,i)
    i_h(2)  = lh_diff_ode(2,1,i)

    DO k = i_l(2),i_h(2)
       wgh_d2f_ode(k,i) = wgh_d2dy(k, i_l(2), i_h(2), h_ode)
       if(curv_flag == 1) then
         wgh_d2f_ode(k,i) = wgh_d2f_ode(k,i)*curv_jac(i+1)**2
       end if
    END DO
    !write(*,'(I4, 10(es15.7))') i, wgh_df_ode(i_l(1):i_h(1),i), wgh_d2f_ode(i_l(2):i_h(2),i) 
  END DO

end subroutine setup_lh_bounds

end module init_setups
