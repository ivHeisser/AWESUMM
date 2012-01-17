module patches

  implicit none

  FLOATS, parameter :: PI = 3.1415926535897932384626433832795d0
  FLOATS, parameter :: gamma = 1.4d0
  FLOATS, parameter :: RHOo = 1.d0
  FLOATS, parameter :: Po = 1.d0/gamma
  FLOATS, parameter :: ZERO = 0.d0
  FLOATS, parameter :: UNITY = 1.d0
  FLOATS, parameter :: TWO = 2.d0

  logical solid_surface          ! F=>flow through, T=>solid surface
  logical use_patch_list         ! T=> read fwh3d.list = list of patches
  integer, allocatable, dimension(:) :: usable_patches
                                 ! List of patches to use
  integer npatches_used          ! number of patches in above list
  logical output_source_strengths ! Calc & output source strengths on surfs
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
                                 ! 3 means read the file fwh.orient into
                                 ! xsource and then act like 2

  FLOATS, allocatable, dimension(:) :: xsource, ysource, zsource
                                 ! location of the source 
                                 ! used to calculate the outward normal

  FLOATS U1, U2, U3              ! Mean Velocity (1=x, 2=y, 3=z)

  FLOATS Mach                    ! Mach = sqrt(U1^2 + U2^2 + U3^2)

  FLOATS beta, beta2             ! beta2 = 1 - Mach^2 -> square of the 
                                 ! Prandtl-Glauert Factor
                                 ! beta  = sqrt(1 - Mach^2)

  FLOATS ca, sa                  ! cos(alpha), sin(alpha)
  FLOATS cp, sp                  ! cos(phi), sin(phi)
                                 ! where U1 = M cos(alpha) cos(phi)
                                 ! U2 = M sin(alpha)
                                 ! U3 = M cos(alpha) sin(phi)


  integer imax, jmax             ! number of spatial points in the patch

  ! xyz is imax * jmax * 2 (x is 1 and y is 2 and z is 3)

  FLOATS, dimension(:,:,:), allocatable, target :: xyz

  ! normal_x, normal_y, normal_z = unit normals at each grid point

  FLOATS, allocatable, dimension(:,:) :: normal_x, normal_y, normal_z

  ! q is nsamples x npoints x 4
  ! q(:,1,:,:) is total rho
  ! q(:,2,:,:) is total p
  ! q(:,3,:,:) is total u
  ! q(:,4,:,:) is total v
  ! q(:,5,:,:) is total w

  FLOATS, dimension(:,:,:,:), allocatable, target :: q


  ! FFT coeffs

  FLOATS, dimension(:), allocatable :: fftcoeff

  ! Convenience pointers
  FLOATS, dimension(:,:), pointer :: x, y, z
  FLOATS, dimension(:,:,:), pointer :: rho, p, u, v, w

  ! Data for the thickness and loading components
  FLOATS, dimension(:,:,:), pointer :: fx, fy, fz, thick, f

  save


contains


  subroutine init_patches()
    use read_patches

    implicit none

    integer npatch, i

    ! Calulate dt and domega

    dt = tmax / nsamples

    domega = TWO * PI / tmax

    ! Initialize fft coeff array

    allocate( fftcoeff( nsamples * 2 + 16 ) )
    call rffti(nsamples,fftcoeff)

    ! Allocate the window coefficients

    allocate( window_coeff(nsamples) )

    if(window <= 0 .or. window > 3) then      !Rectangular window
       do i=1,nsamples
          window_coeff(i)=UNITY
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
          window_coeff(i) = UNITY
       enddo
       do i=1,nsamples/8
          window_coeff(i)=0.5d0-0.5d0*cos(8.0*PI*dble(i-1)/dble(nsamples))
       end do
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
    ! 3D Ffowcs Williams and Hawkings eqn from time histories of the 
    ! rho, p, u, v, w. npatch is the number of the patch that is processed.
    
    use read_patches

    implicit none

    integer npatch

    integer i, j, n
    FLOATS u_n, Um_n
    FLOATS f1, f2, f3, thickness

    ! Variables
    ! u_n = u dot n where u is the flow velocity vector and n the unit normal
    ! Um_n = U dot n where U is the mean velocity vector and n the unit normal

    ! Loop over all of the points in space
    do j = 1, jmax
       do i = 1, imax

          ! Normal component of the mean velocity
          Um_n = U1 * normal_x(i,j) + U2 * normal_y(i,j) &
               + U3 * normal_z(i,j)

          ! Loop over each of the frequencies
          do n = 1, nsamples

             ! LINEARIZED, Velocities are perturbations 
             ! (exclude flow through surface)

             ! Normal component of the flow velocity
             u_n = u(n,i,j) * normal_x(i,j) + v(n,i,j) * normal_y(i,j) &
                  + w(n,i,j) * normal_z(i,j)
             
             f1 = p(n,i,j) * normal_x(i,j) &
                  + (RHOo*u(n,i,j) - rho(n,i,j)*U1) * Um_n &
                  - RHOo * U1 * u_n
             f2 = p(n,i,j) * normal_y(i,j) &
                  + (RHOo*v(n,i,j) - rho(n,i,j)*U2) * Um_n &
                  - RHOo * U2 * u_n
             f3 = p(n,i,j) * normal_z(i,j) &
                  + (RHOo*w(n,i,j) - rho(n,i,j)*U3) * Um_n &
                  - RHOo * U3 * u_n
             thickness = RHOo * u_n + rho(n,i,j) * Um_n

             ! fx .. thick are actually pointers at q (rho...w) so don't
             ! mix them in a statement
             
             fx(n,i,j) = f1
             fy(n,i,j) = f2
             fz(n,i,j) = f3
             thick(n,i,j) = thickness

          end do ! nsamples i.e. loop over the frequencies


       end do ! imax
    end do ! jmax

  end subroutine freq_domain



  subroutine time_domain( npatch )
    ! Calculates the frequency domain versions of the forcing terms in the 
    ! 3D Ffowcs Williams and Hawkings eqn from time histories of the 
    ! rho, p, u, v, w. npatch is the number of the patch that is processed.

    use read_patches

    implicit none

    integer npatch

    integer i, j, n, err
    FLOATS u_n, Um_n, pp, rp
    FLOATS fx_avg, fy_avg, fz_avg, thick_avg
    FLOATS f1, f2, f3, thickness

    ! Variables
    ! u_n = u dot n where u is the flow velocity vector and n the unit normal
    ! Um_n = U dot n where U is the mean velocity vector and n the unit normal
    ! pp = p' = p - Po
    ! rp = rho' = rho - RHOo
    ! fx_avg, fy_avg, fz_avg, thick_avg = avg value of the forcing term in time
    ! dx, dy, dz = distances between adjacent grid points
    ! normal_x, normal_y, normal_z = unit normals at each grid point

    ! For a solid surface, all we need is p for the source terms which
    ! is already available as f. We just need to run an fft on it.

    if( solid_surface ) then

       ! Loop over all of the points in space
       do j = 1, jmax
          do i = 1, imax
             fx_avg = ZERO
             do n = 1, nsamples
                fx_avg = fx_avg + f(n,i,j)
             end do

             ! Write out the time history of the forcing functions and p at
             ! Every 40th grid point in i at the mid j

             if( debug == 2 .or. debug > 10 ) then
                if (mod(j,40) == 0 .and. i == imax/2) then
                   do n = 1, nsamples
                      write(200+100*(npatch-1)+j/40,'(2(1x,E15.9))') &
                          (n-UNITY) * dt, f(n,i,j)
                   end do
                end if
             end if

             if( window .ne. 0 ) then
                fx_avg = fx_avg / dble(nsamples)
                do n = 1, nsamples
                   f(n,i,j) = (f(n,i,j) - fx_avg) * window_coeff(n)
                end do
             end if

             call rfftf(nsamples, f(1,i,j), fftcoeff)


             if( debug == 3 .or. debug > 10 ) then
                if (mod(j,40) == 0 .and. i == imax/2) then
                   do n = 2, nsamples-2, 2
                      write(800+100*(npatch-1)+j/40, &
                           '(i5, 2(1x,E15.9))') n/2, &
                     sqrt(f(n,i,j)**2+f(n+1,i,j)**2), &
                     atan2(f(n,i+1,j),f(n,i,j))
                   end do
                end if
             end if

          end do
       end do

       ! That's all for solid surfaces so exit. The normals will be
       ! needed in solver, so deallocate later.

       return

    end if

    ! Loop over all of the points in space
    do j = 1, jmax
       do i = 1, imax

          ! Normal component of the mean velocity
          Um_n = U1 * normal_x(i,j) + U2 * normal_y(i,j) &
               + U3 * normal_z(i,j)

          fx_avg = ZERO
          fy_avg = ZERO
          fz_avg = ZERO
          thick_avg = ZERO

          ! Loop over each of the times
          do n = 1, nsamples

             pp = p(n,i,j) - Po
             rp = rho(n,i,j) - RHOo
             
             ! Normal component of the flow velocity
             u_n = u(n,i,j) * normal_x(i,j) + v(n,i,j) * normal_y(i,j) &
                  + w(n,i,j) * normal_z(i,j)
             
             ! Velocities are total (including the mean through the surface)

                f1 = pp * normal_x(i,j) &
                     + rho(n,i,j) * (u(n,i,j)-TWO * U1) * u_n &
                     + RHOo * U1 * Um_n
                f2 = pp * normal_y(i,j) &
                     + rho(n,i,j) * (v(n,i,j)-TWO * U2) * u_n &
                     + RHOo * U2 * Um_n
                f3 = pp * normal_z(i,j) &
                     + rho(n,i,j) * (w(n,i,j)-TWO * U3) * u_n &
                     + RHOo * U3 * Um_n
                thickness = rho(n,i,j) * u_n - RHOo * Um_n

             ! Velocities are perturbations (exclude flow through surface)

!!$                f1 = pp * normal_x(i,j) + rho(n,i,j)*(u(n,i,j)-U1) &
!!$                     * (u_n + Um_n) + RHOo * U1 * Um_n
!!$                f2 = pp * normal_y(i,j) + rho(n,i,j)*(v(n,i,j)-U2) &
!!$                     * (u_n + Um_n) + RHOo * U2 * Um_n
!!$                f3 = pp * normal_z(i,j) + rho(n,i,j)*(w(n,i,j)-U3) &
!!$                     * (u_n + Um_n) + RHOo * U3 * Um_n
!!$                thickness = rho(n,i,j) * (u_n + Um_n) - RHOo * Um_n

!!$             f1 = rho(n,i,j) * u(n,i,j) * (u_n + Um_n) &
!!$                  - U1 * (rho(n,i,j) * u_n + rp * Um_n) + pp * normal_x(i,j)
!!$             f2 = rho(n,i,j) * v(n,i,j) * (u_n + Um_n) &
!!$                  - U2 * (rho(n,i,j) * u_n + rp * Um_n) + pp * normal_y(i,j)
!!$             f3 = rho(n,i,j) * w(n,i,j) * (u_n + Um_n) &
!!$                  - U3 * (rho(n,i,j) * u_n + rp * Um_n) + pp * normal_z(i,j)
!!$                
!!$             thickness = rho(n,i,j) * u_n + rp * Um_n

!!$                f1 = rho(n,i,j) * u(n,i,j) * (u_n - Um_n) &
!!$                     + U1 * (rho(n,i,j) * u_n - rp * Um_n) + pp * normal_x(i,j)
!!$                f2 = rho(n,i,j) * v(n,i,j) * (u_n - Um_n) &
!!$                     + U2 * (rho(n,i,j) * u_n - rp * Um_n) + pp * normal_y(i,j)
!!$                f3 = rho(n,i,j) * w(n,i,j) * (u_n - Um_n) &
!!$                     + U3 * (rho(n,i,j) * u_n - rp * Um_n) + pp * normal_z(i,j)
!!$                
!!$                thickness = rho(n,i,j) * u_n - rp * Um_n

             ! Write out the time history of the forcing functions and p at
             ! Every 40th grid point in i at the mid j

             if( debug == 2 .or. debug > 10 ) then
                if (mod(i,40) == 0 .and. j == jmax/2) then
                   write(200+100*(npatch-1)+i/40,'(10(1x,E15.9))') &
                        (n-UNITY) * dt, f1, f2, f3, thickness, &
                        p(n,i,j),u(n,i,j), v(n,i,j), w(n,i,j), rp
                   end if
             end if

             fx(n,i,j) = f1
             fy(n,i,j) = f2
             fz(n,i,j) = f3                
             thick(n,i,j) = thickness
             
             ! Calculate the avg value of the forcing terms

             fx_avg = fx_avg + fx(n,i,j)
             fy_avg = fy_avg + fy(n,i,j)
             fz_avg = fz_avg + fz(n,i,j)
             thick_avg = thick_avg + thick(n,i,j)

          end do ! nsamples

          ! Subtract off averages and multiply by window function
          ! The ZERO mode does not propagate and it screws up the windowing

          if( window .ne. 0 ) then
             fx_avg = fx_avg / dble(nsamples)
             fy_avg = fy_avg / dble(nsamples)
             fz_avg = fz_avg / dble(nsamples)
             thick_avg = thick_avg / dble(nsamples)

             do n = 1, nsamples
                fx(n,i,j) = (fx(n,i,j) - fx_avg) * window_coeff(n)
                fy(n,i,j) = (fy(n,i,j) - fy_avg) * window_coeff(n)
                fz(n,i,j) = (fz(n,i,j) - fz_avg) * window_coeff(n)
                thick(n,i,j) = (thick(n,i,j) - thick_avg) * window_coeff(n)

             end do
          end if

          ! Call fft routines
          call rfftf(nsamples, fx(1,i,j), fftcoeff)
          call rfftf(nsamples, fy(1,i,j), fftcoeff)
          call rfftf(nsamples, fz(1,i,j), fftcoeff)
          call rfftf(nsamples, thick(1,i,j), fftcoeff)

          ! Write out the frequency domain source terms 
          
          if( debug == 3 .or. debug > 10 ) then
             if (mod(j,40) == 0 .and. i == imax/2) then
                do n = 2, nsamples-2, 2
                   write(800+100*(npatch-1)+j/40, &
                        '(i5, 6(1x,E15.9))') n/2, &
                     sqrt(fx(n,i,j)**2+fx(n+1,i,j)**2), &
                     atan2(fx(n,i+1,j),fx(n,i,j)), &
                     sqrt(fy(n,i,j)**2+fy(n+1,i,j)**2), &
                     atan2(fy(n,i+1,j),fy(n,i,j)), &
                     sqrt(thick(n,i,j)**2+thick(n+1,i,j)**2), &
                     atan2(thick(n,i+1,j),thick(n,i,j))
                end do
             end if
          end if

       end do ! imax
    end do ! jmax

    deallocate( normal_x, normal_y, normal_z )

  end subroutine time_domain

  subroutine get_normals( npatch )

    implicit none

    integer npatch

    integer i, j
    FLOATS a, b, c, norm, dir, num
    FLOATS area
    FLOATS, allocatable, dimension(:,:,:), target :: metrics
    FLOATS, dimension(:,:), pointer :: x_xi, y_xi, z_xi, x_eta, y_eta, z_eta
    character(80) file_name, id

    ! Variables
    ! a,b,c  = temp storage
    ! norm = magnitude of the normal vector
    ! dir = direction - used when an interior pt is specified
    ! normal_x, normal_y, normal_z = unit normals at each grid point
    ! metrics = grid metrics. metrics(:,:,1) is dx/dxi ... 
    ! metrics(:,:,6) = dz/deta

    ! Allocate the metrics

    allocate( metrics(imax, jmax, 6) )

    call assign_pointers( npatch )

    call get_metrics(xyz, metrics, imax, jmax)
    x_xi  => metrics(:,:,1)
    x_eta => metrics(:,:,2)
    y_xi  => metrics(:,:,3)
    y_eta => metrics(:,:,4)
    z_xi  => metrics(:,:,5)
    z_eta => metrics(:,:,6)

    do j = 1, jmax
       do i = 1, imax

          ! Calculate the normals using 
          ! dn = (x_xi, y_xi, z_xi) x (x_eta, y_eta, z_eta)

          normal_x(i,j) = y_xi(i,j) * z_eta(i,j) - y_eta(i,j) * z_xi(i,j)
          normal_y(i,j) = - x_xi(i,j) * z_eta(i,j) + x_eta(i,j) * z_xi(i,j)
          normal_z(i,j) = x_xi(i,j) * y_eta(i,j) - x_eta(i,j) * y_xi(i,j)

          area = sqrt(normal_x(i,j)**2 + normal_y(i,j)**2 &
               + normal_z(i,j)**2)


          if( area < 1.d-10 ) then
             write(*,*) 'AREA RESET ', area, npatch, i, j, metrics(i,j,:)
             area = 1.d19 !Eric: changed from 1.d99
          end if

          ! Make it a unit normal

          normal_x(i,j) = normal_x(i,j) / area
          normal_y(i,j) = normal_y(i,j) / area
          normal_z(i,j) = normal_z(i,j) / area


          ! Make sure we have an outward pointing normal

          if ( clockwise == 0 ) then
             ! Use the input source locations
             
             dir =  (x(i,j) - xsource(npatch)) * normal_x(i,j) &
                  + (y(i,j) - ysource(npatch)) * normal_y(i,j) &
                  + (z(i,j) - zsource(npatch)) * normal_z(i,j)

             if( abs(dir) .lt. 1.d-7 ) then
                dir = 1.d-2
                write(50,*) npatch, i, j, x(i,j), y(i,j), z(i,j)
                write(51,*) npatch, i, j, normal_x(i,j), normal_y(i,j), &
                     normal_z(i,j)
                write(52,*) npatch, i, j, x(i,j), x(i+1,j+1)
                write(53,*) npatch, i, j, y(i,j), y(i+1,j+1)
                write(54,*) npatch, i, j, z(i,j), z(i+1,j+1)
             end if

             dir = dir / abs(dir)

             normal_x(i,j) = dir * normal_x(i,j)
             normal_y(i,j) = dir * normal_y(i,j)
             normal_z(i,j) = dir * normal_z(i,j)
          else if( clockwise == 1 ) then
             ! Input data ordering produces incorrect normals
             normal_x(i,j) = - normal_x(i,j)
             normal_y(i,j) = - normal_y(i,j)
             normal_z(i,j) = - normal_z(i,j)
          else if( clockwise == -1 ) then
             ! Input data ordering produces correct normals

          else 
             ! Determine whether clockwise by sign of xsource
             normal_x(i,j) = -normal_x(i,j) * sign(UNITY, xsource(npatch))
             normal_y(i,j) = -normal_y(i,j) * sign(UNITY, xsource(npatch))
             normal_z(i,j) = -normal_z(i,j) * sign(UNITY, xsource(npatch))
          end if

       end do
    end do

    if( debug == 1 .or. debug > 10 ) then

       write(id, '(I5.5)') npatch
       id = adjustl(id)
       file_name = "n_" // id(1:len_trim(id)) // ".g"

       open(UNIT=60, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")
             
       write(60) imax, jmax, 1
       write(60) xyz
             
       close(60)
             
       write(id, '(I5.5)') npatch
       id = adjustl(id)
       file_name = "n_" // id(1:len_trim(id)) // ".f"
       
       open(UNIT=60, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

       write(60) imax, jmax, 1, 9
       write(60) normal_x, normal_y, normal_z, metrics

       close(60)

    end if

    ! deallocate the metrics

    deallocate( metrics)

  end subroutine get_normals

  subroutine assign_pointers( npatch )

    implicit none

    integer npatch

    x => xyz(:,:,1)
    y => xyz(:,:,2)
    z => xyz(:,:,3)


    if( solid_surface ) then
       p => q(:,1,:,:)
       f => q(:,1,:,:)
    else
       rho => q(:,1,:,:)
       p => q(:,2,:,:)

       u => q(:,3,:,:)
       v => q(:,4,:,:)
       w => q(:,5,:,:)

       fx => q(:,1,:,:)
       fy => q(:,2,:,:)
       fz => q(:,3,:,:)
       thick => q(:,4,:,:)

    end if

  end subroutine assign_pointers


  subroutine cleanup_patches( )

    implicit none

    if(allocated(q)) deallocate( q )

    if(allocated(xyz)) deallocate( xyz )

    deallocate( fftcoeff )
    deallocate( window_coeff )
    if(allocated( xsource )) deallocate( xsource )
    if(allocated( ysource )) deallocate( ysource )
    if(allocated( zsource )) deallocate( zsource )

    if(allocated( usable_patches )) deallocate( usable_patches )

  end subroutine cleanup_patches


  subroutine get_metrics(xyz, metrics, imax, jmax)
    integer imax, jmax
    FLOATS, dimension(imax, jmax, 3) :: xyz
    FLOATS, dimension(imax, jmax, 6), target :: metrics
    
    integer i, j
    FLOATS, dimension(:,:), pointer :: x_xi, y_xi, z_xi, x_eta, y_eta, z_eta

    x_xi  => metrics(:,:,1)
    x_eta => metrics(:,:,2)
    y_xi  => metrics(:,:,3)
    y_eta => metrics(:,:,4)
    z_xi  => metrics(:,:,5)
    z_eta => metrics(:,:,6)


    ! Calculate the xi (i) directed derivatives. 4th order on the interior, and
    ! second order near boundaries

    do j = 1, jmax
       i = 1

       x_xi(i,j) = (-1.5d0 * xyz(i, j, 1) + 2.d0 * xyz(i+1, j, 1) &
            - 0.5d0 * xyz(i+2, j, 1))
       y_xi(i,j) = (-1.5d0 * xyz(i, j, 2) + 2.d0 * xyz(i+1, j, 2) &
            - 0.5d0 * xyz(i+2, j, 2))
       z_xi(i,j) = (-1.5d0 * xyz(i, j, 3) + 2.d0 * xyz(i+1, j, 3) &
            - 0.5d0 * xyz(i+2, j, 3))

       i = 2
       x_xi(i,j) = (xyz(i+1, j, 1)  -  xyz(i-1, j, 1))*0.5d0
       y_xi(i,j) = (xyz(i+1, j, 2)  -  xyz(i-1, j, 2))*0.5d0
       z_xi(i,j) = (xyz(i+1, j, 3)  -  xyz(i-1, j, 3))*0.5d0


       do i = 3, imax-2
          
          x_xi(i,j) = (xyz(i-2, j, 1)  - 8.d0 * xyz(i-1, j, 1) & 
               + 8.d0 * xyz(i+1, j, 1)  -  xyz(i+2, j, 1))/12.d0

          y_xi(i,j) = (xyz(i-2, j, 2)  - 8.d0 * xyz(i-1, j, 2) & 
               + 8.d0 * xyz(i+1, j, 2)  -  xyz(i+2, j, 2))/12.d0

          z_xi(i,j) = (xyz(i-2, j, 3)  - 8.d0 * xyz(i-1, j, 3) & 
               + 8.d0 * xyz(i+1, j, 3)  -  xyz(i+2, j, 3))/12.d0

       end do

       i = imax - 1
       x_xi(i,j) = (xyz(i+1, j, 1)  -  xyz(i-1, j, 1))*0.5d0
       y_xi(i,j) = (xyz(i+1, j, 2)  -  xyz(i-1, j, 2))*0.5d0
       z_xi(i,j) = (xyz(i+1, j, 3)  -  xyz(i-1, j, 3))*0.5d0

       i = imax

       x_xi(i,j) = (1.5d0 * xyz(i, j, 1) - 2.d0 * xyz(i-1, j, 1) &
            + 0.5d0 * xyz(i-2, j, 1))
       y_xi(i,j) = (1.5d0 * xyz(i, j, 2) - 2.d0 * xyz(i-1, j, 2) &
            + 0.5d0 * xyz(i-2, j, 2))
       z_xi(i,j) = (1.5d0 * xyz(i, j, 3) - 2.d0 * xyz(i-1, j, 3) &
            + 0.5d0 * xyz(i-2, j, 3))

    end do


    ! Calculate the eta (j) directed derivatives. 4th order on the interior,
    ! and second order near boundaries

    do i = 1, imax
       j = 1

       x_eta(i,j) = (-1.5d0 * xyz(i, j, 1) + 2.d0 * xyz(i, j+1, 1) &
            - 0.5d0 * xyz(i, j+2, 1))
       y_eta(i,j) = (-1.5d0 * xyz(i, j, 2) + 2.d0 * xyz(i, j+1, 2) &
            - 0.5d0 * xyz(i, j+2, 2))
       z_eta(i,j) = (-1.5d0 * xyz(i, j, 3) + 2.d0 * xyz(i, j+1, 3) &
            - 0.5d0 * xyz(i, j+2, 3))

       j = 2
       x_eta(i,j) = (xyz(i, j+1, 1)  -  xyz(i, j-1, 1))*0.5d0
       y_eta(i,j) = (xyz(i, j+1, 2)  -  xyz(i, j-1, 2))*0.5d0
       z_eta(i,j) = (xyz(i, j+1, 3)  -  xyz(i, j-1, 3))*0.5d0


       do j = 3, jmax-2
          
          x_eta(i,j) = (xyz(i, j-2, 1)  - 8.d0 * xyz(i, j-1, 1) & 
               + 8.d0 * xyz(i, j+1, 1)  -  xyz(i, j+2, 1))/12.d0

          y_eta(i,j) = (xyz(i, j-2, 2)  - 8.d0 * xyz(i, j-1, 2) & 
               + 8.d0 * xyz(i, j+1, 2)  -  xyz(i, j+2, 2))/12.d0

          z_eta(i,j) = (xyz(i, j-2, 3)  - 8.d0 * xyz(i, j-1, 3) & 
               + 8.d0 * xyz(i, j+1, 3)  -  xyz(i, j+2, 3))/12.d0

       end do

       j = jmax - 1
       x_eta(i,j) = (xyz(i, j+1, 1)  -  xyz(i, j-1, 1))*0.5d0
       y_eta(i,j) = (xyz(i, j+1, 2)  -  xyz(i, j-1, 2))*0.5d0
       z_eta(i,j) = (xyz(i, j+1, 3)  -  xyz(i, j-1, 3))*0.5d0


       j = jmax

       x_eta(i,j) = (1.5d0 * xyz(i, j, 1) - 2.d0 * xyz(i, j-1, 1) &
            + 0.5d0 * xyz(i, j-2, 1))
       y_eta(i,j) = (1.5d0 * xyz(i, j, 2) - 2.d0 * xyz(i, j-1, 2) &
            + 0.5d0 * xyz(i, j-2, 2))
       z_eta(i,j) = (1.5d0 * xyz(i, j, 3) - 2.d0 * xyz(i, j-1, 3) &
            + 0.5d0 * xyz(i, j-2, 3))

    end do

  end subroutine get_metrics


  subroutine get_sources(npatch)
    implicit none

    integer npatch
    integer err

    ! Deallocate some of the source data

    if(allocated(q)) deallocate( q )
    if(allocated(normal_x)) deallocate( normal_x )
    if(allocated(normal_y)) deallocate( normal_y )
    if(allocated(normal_z)) deallocate( normal_z )

    ! Read in the grid

    call read_patch_grid( npatch, err )
    if( err == 0 ) then
       write(*,*) ' Error reading patch # ', npatch,' exiting '
       stop
    end if

    ! Allocate the normals
    
    allocate( normal_x(imax, jmax), normal_y(imax, jmax) )
    allocate( normal_z(imax, jmax) )

    ! Get the normals

    call get_normals( npatch )

    ! Read in the flow variables

    call read_patch( npatch, nsamples, err )
    if( err == 0 ) then
       write(*,*) 'Error reading q from patch ', npatch
       stop
    end if

    call assign_pointers( npatch )

    if( domain == 0 ) then
          
       ! Time domain data read in
          
       call time_domain( npatch )
          
    else if( domain == 1 ) then
          
       ! Frequency domain data read in
          
       ! For a solid surface, all we need is p for the source terms which
       ! is already available

       if( .not. solid_surface ) then
          call freq_domain( npatch )
       end if

       deallocate( normal_x, normal_y, normal_z )
          
    end if

  end subroutine get_sources


end module patches
