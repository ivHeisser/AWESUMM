module patches

  implicit none

  FLOATS, parameter :: PI = 3.141592653589793d0
  FLOATS, parameter :: gamma = 1.4d0
  FLOATS, parameter :: RHOo = 1.d0
  FLOATS, parameter :: Po = 1.d0/gamma
  FLOATS, parameter :: ZERO = 0.d0
  FLOATS, parameter :: UNITY = 1.d0

  logical solid_surface          ! F=>flow through, T=>solid surface
  logical use_patch_list         ! T=> read fwh3d.list = list of patches
  integer, allocatable, dimension(:) :: usable_patches
                                 ! List of patches to use
  integer npatches_used          ! number of patches in above list
  integer npatches               ! number of patches
  integer ntblocks               ! number of temporal blocks of size nsamples
  FLOATS overlap                 ! overlap in each of the blocks
  integer window                 ! windowing (0->none, 1->hanning, 2->hamming,
                                 ! 3-> hanning with 1 in the middle)
  integer nsamples               ! number of temporal samples for each point
  integer domain                 ! 0-> input data is in the time domain
                                 ! 1-> input data is in the freq domain AND
                                 ! assumed to be from linear equations

  integer debug                  ! 0->not degug
                                 ! 1->dump normal information
                                 ! 2->dump time domain source info
                                 ! 3->dump freq domain source info
                                 ! 11->dump everything


   
  FLOATS sum_win_coeff           ! Window factor - the sum of the window coef^2
  FLOATS, allocatable, dimension(:) :: window_coeff 
                                 ! window coefficients
  FLOATS domega                  ! omega = n * domega where n is the freq index
                                 ! and domega is the fundamental frequency
  FLOATS tmax                    ! duration of the time samples for 1 block
  FLOATS tmax_tot                ! duration of the time samples for ALL blocks
  FLOATS dt                      ! delta time between samples

  integer clockwise              ! if clockwise = -1, data is ccw, 1->cw,
                                 ! and 0 means use the source locations.
                                 ! 2 means use the sign of xsource.
  FLOATS, allocatable, dimension(:) :: xsource, ysource
                                 ! location of the source 
                                 ! used to calculate the outward normal

  FLOATS U1, U2                  ! Mean Velocity (1=x, 2=y)

  ! patch information
  integer npoints             ! number of spatial points in the patch

  ! xy is npoints x 2 (x is 1 and y is 2)

  FLOATS, dimension(:,:), pointer :: xy

  ! q is nsamples x npoints x 4
  ! q(:,:,1) is total rho
  ! q(:,:,2) is total p
  ! q(:,:,3) is total u
  ! q(:,:,4) is total v

  FLOATS, dimension(:,:,:), pointer :: q

  ! Data for the thickness and loading components
  FLOATS, dimension(:,:), pointer :: fx, fy, thick, f

  ! Data for the arclength
  FLOATS, dimension(:), pointer :: s
 
  ! Normals to the surface
  FLOATS, allocatable, dimension(:) :: normal_x, normal_y

  ! FFT coeffs

  FLOATS, dimension(:), allocatable :: fftcoeff

  ! Convenience pointers
  FLOATS, dimension(:), pointer :: x, y
  FLOATS, dimension(:,:), pointer :: rho, p, u, v

  save


contains


  subroutine init_patches()

    implicit none

    integer npatch, i

    ! NO SOLID SURFACES by default

    solid_surface = .false.

    ! Calulate dt and domega

    dt = tmax / nsamples

    domega = 2.d0 * PI / tmax

    ! Initialize fft coeff array

    allocate( fftcoeff( nsamples * 2 + 16 ) )
    call rffti(nsamples,fftcoeff)

    ! Allocate the window coefficients

    allocate( window_coeff(nsamples) )

    if(window <= 0 .or. window > 3) then      !Rectangular window
       do i=1,nsamples
          window_coeff(i)=1.d0
       enddo
    endif

    if(window == 1) then                      !Hanning window
       do i=1,nsamples
          window_coeff(i)=0.5d0-0.5d0*cos(2.0*PI*dble(i-1)/dble(nsamples))
       enddo
    endif

    if(window == 2) then                      !Hamming window
       do i=1,nsamples
          window_coeff(i)=0.54d0-0.46d0*cos(2.0*PI*dble(i-1) &
               / dble(nsamples))
       enddo
    endif

    if(window == 3) then                      !Hanning on ends, boxcar middle
       do i=1,nsamples
          window_coeff(i) = 1.d0
       enddo
       do i=1,nsamples/8
          window_coeff(i)=0.5d0-0.5d0*cos(8.0*PI*dble(i-1)/dble(nsamples))
       enddo
       do i=2,nsamples/8
          window_coeff(nsamples-i+2) = window_coeff(i)
       enddo
    endif

    ! Calculate the correction factor for using a window

    sum_win_coeff = 0.e0
    do i = 1, nsamples
       sum_win_coeff = sum_win_coeff + window_coeff(i)**2
    enddo
    sum_win_coeff = sqrt(sum_win_coeff / dble(nsamples))

    ! Put the scaling factor sum_win_coeff into the window coefficients

    window_coeff = window_coeff / sum_win_coeff

  end subroutine init_patches


  subroutine freq_domain( npatch )
    ! Calculates the frequency domain versions of the forcing terms in the 
    ! 2D Ffowcs Williams and Hawkings eqn from time histories of the 
    ! rho, p, u, v. npatch is the number of the patch that is processed.

    implicit none

    integer npatch

    integer i, n, err
    FLOATS u_n, Um_n
    FLOATS f1, f2, thickness

    ! Variables
    ! u_n = u dot n where u is the flow velocity vector and n the unit normal
    ! Um_n = U dot n where U is the mean velocity vector and n the unit normal
    ! a,b  = temp storage
    ! fx_avg, fy_avg, thick_avg = average value of the forcing term in time
    ! normal_x, normal_y = unit normals at each grid point


    call get_normals(npatch)

    if( solid_surface ) then
       return
    end if

    ! Loop over all of the points in space
    do i = 1, npoints

       ! Normal component of the mean velocity
       Um_n = U1 * normal_x(i) + U2 * normal_y(i)

       ! Loop over each of the times
       do n = 1, nsamples

          ! Normal component of the flow velocity
          u_n = u(n,i) * normal_x(i) + v(n,i) * normal_y(i)
          
          ! LINEARIZED, Velocities are perturbations with mean flow          
          
          f1 = p(n,i) * normal_x(i) &
               + (RHOo*u(n,i) - rho(n,i) * U1) * Um_n - RHOo * U1 * u_n
          f2 = p(n,i) * normal_y(i) &
               + (RHOo*v(n,i) - rho(n,i) * U2) * Um_n - RHOo * U2 * u_n
          thickness = RHOo * u_n + rho(n,i) * Um_n
          
          fx(n,i) = f1
          fy(n,i) = f2
          thick(n,i) = thickness
          
!          write(100+n+10*(npatch-1),'(16(1x,E15.9))') x(i), y(i), fx(n,i), &
!               fy(n,i), thick(n,i), &
!               p(n,i), u(n,i), v(n,i), rho(n,i)
          
       end do ! nsamples

    end do ! npoints

  end subroutine freq_domain


  subroutine get_normals(npatch)

    implicit none

    integer npatch
    FLOATS dx, dy, a, b, norm, s0, dir
    integer i

    ! norm = magnitude of the normal vector
    ! s0 = distance along the space curve
    ! dir = direction - used when an interior pt is specified
    ! dx, dy = distances between adjacent grid points
    ! normal_x, normal_y = unit normals at each grid point

    ! Allocate arclength

    allocate( s(npoints) )

    call assign_pointers( npatch )

    s0 = ZERO
    do i = 1, npoints

       ! Calculate the distance between points to estimate the arclength
       ! We could also use ds = Sqrt( (dx/dxi)^2 + (dy/dxi)^2 ) dxi, but
       ! this would require the derivatives to be evaluated at the cell centers

       if( i < npoints ) then
          dy = (x(i+1) - x(i))
          dx = (y(i+1) - y(i))
       end if

       ! Find the unit normal using a three-point deriviatve
       if( i .eq. npoints ) then
          normal_x(i) = 0.5d0 * y(i-2) - 2.d0 * y(i-1) + 1.5d0 * y(i)
          normal_y(i) = -(0.5d0 * x(i-2) - 2.d0 * x(i-1) + 1.5d0 * x(i))
       else if( i .eq. 1 ) then
          normal_x(i) = -0.5d0 * y(i+2) + 2.d0 * y(i+1) - 1.5d0 * y(i)
          normal_y(i) = -(-0.5d0 * x(i+2) + 2.d0 * x(i+1) - 1.5d0 * x(i))
       else
          normal_x(i) = 0.5d0 * (y(i+1) - y(i-1))
          normal_y(i) = -0.5d0 * (x(i+1) - x(i-1))
       end if

       a = normal_x(i) * normal_x(i)
       b = normal_y(i) * normal_y(i)
       norm = sqrt( a + b )

       ! Make sure we have an outward pointing normal

       if ( clockwise == 0 ) then
          ! Use the input source locations
          dir = (x(i) - xsource(npatch)) * normal_x(i) &
               + (y(i)-ysource(npatch)) * normal_y(i)
          dir = dir / abs(dir)

          normal_x(i) = dir * normal_x(i) / norm
          normal_y(i) = dir * normal_y(i) / norm
       else if( clockwise == 1 ) then
          ! Input data is clockwise
          normal_x(i) = - normal_x(i) / norm
          normal_y(i) = - normal_y(i) / norm
       else if( clockwise == -1 ) then
          ! Input data is counter clockwise
          normal_x(i) = normal_x(i) / norm
          normal_y(i) = normal_y(i) / norm
       else 
          ! Input data is clockwise/counter clockwise dependent on the sign
          ! of xsource for each individual patch
          normal_x(i) = -normal_x(i) / norm * sign(UNITY, xsource(npatch))
          normal_y(i) = -normal_y(i) / norm * sign(UNITY, xsource(npatch))
       end if

       ! increment the arclength
       s(i) = s0
       s0 = s0 + sqrt(dx*dx + dy*dy)

       ! Write out data about the arclength, surface x,y normals

       if( debug == 1 .or. debug > 10 ) then
          write(10+npatch,'(I4, 5(1x,E15.9))') &
               i, s(i), x(i), y(i), normal_x(i), normal_y(i)
       end if

    end do
    close(10+npatch)

  end subroutine get_normals

  subroutine time_domain( npatch )
    ! Calculates the frequency domain versions of the forcing terms in the 
    ! 2D Ffowcs Williams and Hawkings eqn from time histories of the 
    ! rho, p, u, v. npatch is the number of the patch that is processed.

    implicit none

    integer npatch

    integer i, n, err
    FLOATS u_n, Um_n, pp, rp, num
    FLOATS fx_avg, fy_avg, thick_avg
    FLOATS f1, f2, thickness

    ! Variables
    ! u_n = u dot n where u is the flow velocity vector and n the unit normal
    ! Um_n = U dot n where U is the mean velocity vector and n the unit normal
    ! pp = p' = p - Po
    ! rp = rho' = rho - RHOo
    ! fx_avg, fy_avg, thick_avg = average value of the forcing term in time
    ! dx, dy = distances between adjacent grid points
    ! normal_x, normal_y = unit normals at each grid point

    call get_normals(npatch)

    if( solid_surface ) then

       ! We just need the fft of p. For the solid surface case, only one
       ! var is stored in q, and that is p. fx => q(:,:,1), so fx is p
       ! upon entering this routine.

       ! Loop over all of the points in space
       do i = 1, npoints
          fx_avg = ZERO
          do n = 1, nsamples
             fx_avg = fx_avg + fx(n,i)
          end do

          if( window .ne. 0 ) then
             fx_avg = fx_avg / dble(nsamples)
             do n = 1, nsamples
                fx(n,i) = (fx(n,i) - fx_avg) * window_coeff(n)
                if( debug == 2 .or. debug > 10 ) then
                   if (mod(i,40) == 0) then
                      write(100+50*(npatch-1)+i/40,'(2(1x,E15.9))') &
                           (n-1.d0) * dt,  fx(n,i)
                   end if
                end if
             end do
          else if( debug == 2 .or. debug > 10 ) then
             do n = 1, nsamples
                if (mod(i,40) == 0) then
                   write(100+50*(npatch-1)+i/40,'(2(1x,E15.9))') &
                        (n-1.d0) * dt,  fx(n,i)
                end if
             end do
          end if

          call rfftf(nsamples, fx(1,i), fftcoeff)

          if( debug == 3 .or. debug > 10 ) then
             if (mod(i,40) == 0) then
                do n = 2, nsamples-2, 2
                   write(800+50*(npatch-1)+i/40, &
                        '(i5, 2(1x,E15.9))') n/2, &
                     sqrt(fx(n,i)**2+fx(n+1,i)**2), atan2(fx(n,i+1),fx(n,i))
                end do
             end if
          end if

       end do

       ! That's all for solid surfaces so exit. The normals will be
       ! needed in solver, so deallocate later.

       return

    end if


    ! Loop over all of the points in space
    do i = 1, npoints

       ! Normal component of the mean velocity
       Um_n = U1 * normal_x(i) + U2 * normal_y(i)

       fx_avg = ZERO
       fy_avg = ZERO
       thick_avg = ZERO

       ! Loop over each of the times
       do n = 1, nsamples

          ! Normal component of the flow velocity
          u_n = u(n,i) * normal_x(i) + v(n,i) * normal_y(i)

          pp = p(n,i) - Po
          rp = rho(n,i) - RHOo

          ! Velocities are total (including the mean through the surface)

             f1 = pp * normal_x(i) + rho(n,i) * (u(n,i)-2.d0 * U1) * u_n &
                  + RHOo * U1 * Um_n
             f2 = pp * normal_y(i) + rho(n,i) * (v(n,i)-2.d0 * U2) * u_n &
                  + RHOo * U2 * Um_n
             thickness = rho(n,i) * u_n - RHOo * Um_n

          ! Velocities are perturbations (exclude flow through the surface)

!!$             f1 = pp * normal_x(i) + rho(n,i) * (u(n,i)-U1) &
!!$                  * (u_n + Um_n) + RHOo * U1 * Um_n
!!$             f2 = pp * normal_y(i) + rho(n,i) * (v(n,i)-U2) &
!!$                  * (u_n + Um_n) + RHOo * U2 * Um_n
!!$             thickness = rho(n,i) * (u_n + Um_n) - RHOo * Um_n

!!$          f1 = rho(n,i) * u(n,i) * (u_n + Um_n) &
!!$               - U1 * (rho(n,i) * u_n + rp * Um_n) + pp * normal_x(i)
!!$          f2 = rho(n,i) * v(n,i) * (u_n + Um_n) &
!!$               - U2 * (rho(n,i) * u_n + rp * Um_n) + pp * normal_y(i)
!!$          thickness = rho(n,i) * u_n + rp * Um_n

          ! LINEARIZED, Velocities are perturbations with mean flow

!!$             f1 = pp * normal_x(i) &
!!$                  + (u(n,i) - (rho(n,i)-RHOo) * U1) * Um_n - U1 * u_n
!!$             f2 = pp * normal_y(i) &
!!$                  + (v(n,i) - (rho(n,i)-RHOo) * U2) * Um_n - U2 * u_n
!!$             thickness = u_n + (rho(n,i)-RHOo) * Um_n


          ! Velocities are perturbations and NO MEAN FLOW, U1 = U2 =0

!!$	  f1 = pp * normal_x(i) + rho(n,i) * u(n,i) * u_n
!!$	  f2 = pp * normal_y(i) + rho(n,i) * v(n,i) * u_n
!!$	  thickness = rho(n,i) * u_n

          ! LINEARIZED VERSION FOR NO MEAN FLOW

!!$	  f1 = pp * normal_x(i)
!!$	  f2 = pp * normal_y(i)
!!$	  thickness = u_n

          ! Write out the time history of the forcing functions and p at
          ! Every 40th grid point

          if( debug == 2 .or. debug > 10 ) then
             if (mod(i,40) == 0) then
                write(100+50*(npatch-1)+i/40,'(8(1x,E15.9))') (n-1.d0) * dt, &
                     f1, f2, thickness, p(n,i), u(n,i), v(n,i), rp
             end if
          end if

          fx(n,i) = f1
          fy(n,i) = f2
          thick(n,i) = thickness

          ! Calculate the avg value of the forcing terms

          fx_avg = fx_avg + fx(n,i)
          fy_avg = fy_avg + fy(n,i)
          thick_avg = thick_avg + thick(n,i)

       end do ! nsamples

       ! Subtract off averages and multiply by window function
       ! The ZERO mode does not propagate and it screws up the windowing

       if( window .ne. 0 ) then
          fx_avg = fx_avg / dble(nsamples)
          fy_avg = fy_avg / dble(nsamples)
          thick_avg = thick_avg / dble(nsamples)

          do n = 1, nsamples
             fx(n,i) = (fx(n,i) - fx_avg) * window_coeff(n)
             fy(n,i) = (fy(n,i) - fy_avg)  * window_coeff(n)
             thick(n,i) = (thick(n,i) - thick_avg) * window_coeff(n)

          end do
       end if

       ! Call fft routines
       call rfftf(nsamples, fx(1,i), fftcoeff)
       call rfftf(nsamples, fy(1,i), fftcoeff)
       call rfftf(nsamples, thick(1,i), fftcoeff)


       ! Write out the complex fft's of the source terms

       if( debug == 3 .or. debug > 10 ) then
          if (mod(i,40) == 0) then
             do n = 2, nsamples-2, 2
                write(800+50*(npatch-1)+i/40, &
                     '(i5, 6(1x,E15.9))') n/2, &
                     sqrt(fx(n,i)**2+fx(n+1,i)**2), atan2(fx(n,i+1),fx(n,i)), &
                     sqrt(fy(n,i)**2+fy(n+1,i)**2), atan2(fy(n,i+1),fy(n,i)), &
                     sqrt(thick(n,i)**2+thick(n+1,i)**2), &
                     atan2(thick(n,i+1),thick(n,i))
             end do
          end if
       end if
       
    end do ! npoints

  end subroutine time_domain


  subroutine assign_pointers( npatch )

    implicit none

    integer npatch

    x => xy(:,1)
    y => xy(:,2)

    rho => q(:,:,1)
    p => q(:,:,2)
    u => q(:,:,3)
    v => q(:,:,4)

    f => q(:,:,1)

    fx => q(:,:,1)
    fy => q(:,:,2)
    thick => q(:,:,3)

  end subroutine assign_pointers


  subroutine cleanup_patches( )

    implicit none

    integer npatch

    if(associated( q )) deallocate( q )
    if(associated( s )) deallocate( s )

    if(associated( xy )) deallocate( xy )

    deallocate( fftcoeff )
    deallocate( window_coeff )
    if(allocated( xsource )) deallocate( xsource )
    if(allocated( ysource )) deallocate( ysource )

    if(allocated(usable_patches)) deallocate( usable_patches )

  end subroutine cleanup_patches


  subroutine get_sources(npatch)
    implicit none

    integer npatch
    integer err

    ! Deallocate some of the source data

    if(associated( xy )) deallocate( xy )
    if(associated(q)) deallocate( q )
    if(allocated(normal_x)) deallocate( normal_x )
    if(allocated(normal_y)) deallocate( normal_y )
    if(associated( s )) deallocate( s )

    ! Read in the grid

    call read_patch_grid( npatch, err )
    if( err .eq. 0 ) then
       write(*,*) ' Error reading patch # ', npatch,' exiting '
       stop
    end if

    ! Read in the flow variables

    call read_patch( npatch, nsamples, err )
    if( err == 0 ) then
       write(*,*) 'Error reading q from patch ', npatch
       stop
    end if


    allocate( normal_x(npoints), normal_y(npoints) )

    ! Allocate and read the data for each patch

    if( domain .eq. 0 ) then
          
       ! Time domain data read in
       
       call time_domain( npatch )
          
    else if( domain .eq. 1 ) then
          
       ! Time domain data read in
          
       call freq_domain( npatch )
          
    end if
       
  end subroutine get_sources

end module patches
