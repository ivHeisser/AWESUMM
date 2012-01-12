module solver

  use patches

  integer nobservers             ! Number of observers to calculate
  integer nmodes                 ! max # of modes available * 2
  integer freq_min               ! index of the min harmonic to calculate
  integer freq_max               ! index of the max harmonic to calculate

  ! press is nout x nobservers 
  FLOATS, dimension(:,:), allocatable :: press

  ! The x and y locations of the observers and start/stop times
  ! xyzt(5,nobservers)
  ! where xyzt(1,:) is x and xyzt(2,:) is y and xyzt(3,:) is z
  ! xyzt(4,:) is tstart xyzt(5,:) is tstop

  FLOATS, dimension(:,:), allocatable :: xyzt

  ! Number of Gaussian quadrature points in each direction
  integer, parameter :: NX = 2

  ! Total number of Gaussian quadrature points
  integer, parameter :: NPTS = NX * NX

  ! Gaussian quadrature points and weights
  real(8), dimension(NPTS) :: xi, eta, wt

  ! Shape functions describing the variation within each cell
  real(8), dimension(NPTS) :: N1, N2, N3, N4

  ! Differential area at each quadrature point
  FLOATS, dimension(:,:,:), allocatable :: dA ! dA(imax, jmax, NPTS)

  ! Observers this processor should work on. Part of MPI problem division.
  integer obs_start, obs_end

  ! What kind of window to apply to data before fft
  integer window

  save

contains

  subroutine init_solver()
    
    use mympi

    implicit none

    integer obs, n

    ! Read from the file observers3d.in
    ! format is 
    ! LINE 1: number of observers
    ! LINE ?: x, y, z, tmin, tmax

    if( myid == MASTER ) then

       open(UNIT=81, FILE = "observers3d.in", STATUS = 'UNKNOWN', &
            form="FORMATTED")

       ! read the number of points

       read(81,*) obs

       if( obs .ne. nobservers ) then
          write(*,*) 'Inconsistent # of observers in observers3d.in ', &
               '- Using smaller # ', obs, nobservers
          nobservers = min(obs, nobservers)
       end if

       ! Allocate storage

       allocate( xyzt(5, nobservers) )

       ! Read in the observer locations

       do obs = 1, nobservers
          read(81, *) xyzt(1, obs), xyzt(2, obs), xyzt(3, obs), xyzt(4, obs), &
               xyzt(5, obs)
       end do
       
       close(81)

       call mpi_bcast(nobservers, 1, MPI_INTEGER, MASTER, &
            MPI_COMM_WORLD, ierr)
    else

       call mpi_bcast(nobservers, 1, MPI_INTEGER, MASTER, &
            MPI_COMM_WORLD, ierr)

       allocate( xyzt(5, nobservers) )

    end if


    call mpi_bcast(xyzt, 5*nobservers, MPI_FLOATS, MASTER, &
         MPI_COMM_WORLD, ierr)


    ! Perform calculation for all observers
    
    obs_start = 1
    obs_end = nobservers
    
    ! Allocate space for the solution

    allocate( press(nout, nobservers) )
    press = 0.d0

    ! Set up the gaussian quadrature weights/points
    
    call get_weights(xi, eta, wt, NPTS, NX)

  end subroutine init_solver


  ! Process -> Choose which process routine to use. The solid surface version
  ! is highly specialized and much more efficient. 

  subroutine process(npatch, mirrorx, mirrory, mirrorz)
    use mympi

    implicit none

    logical mirrorx, mirrory, mirrorz
    integer npatch

    if( mirrorx ) then
       if( abs(U1) < 1.d-5 ) then
          normal_x = - normal_x
          x = - x
       else
          write(*,*) 'Invalid mirroring in x direction with nonzero U1 '
          call mpi_abort(182, mpi_comm_world, ierr)
       end if
    end if

    if( mirrory ) then
       if( abs(U2) < 1.d-5 ) then
          normal_y = - normal_y
          y = - y
       else
          write(*,*) 'Invalid mirroring in y direction with nonzero U2 '
          call mpi_abort(182, mpi_comm_world, ierr)
       end if
    end if

    if( mirrorz ) then
       if( abs(U3) < 1.d-5 ) then
          normal_z = - normal_z
          z = - z
       else
          write(*,*) 'Invalid mirroring in z direction with nonzero U3 '
          call mpi_abort(182, mpi_comm_world, ierr)
       end if
    end if


    if( solid_surface ) then

       call process_solid(npatch, mirrorx, mirrory, mirrorz)

    else
    
       call process_penetrable(npatch, mirrorx, mirrory, mirrorz)

    end if

  end subroutine process


  ! Process -> Calculate the signals at each of the observers. Everything
  ! is done in the time domain. The source terms Lx, Ly, Lz, and thick (in L)
  ! should already be loaded with values from patches. They are allocated as
  ! (nsamples, imax,jmax). 

  subroutine process_penetrable(npatch, mirrorx, mirrory, mirrorz)
    use mympi

    implicit none

    logical mirrorx, mirrory, mirrorz
    integer npatch, i, j, n, obs
    FLOATS hypot
    FLOATS, dimension(:,:), allocatable :: func
    FLOATS, dimension(:,:,:), allocatable :: dist
    FLOATS :: d1, d2, d3, r, r2, re, ct, st2, pc
    FLOATS :: time, dt, tau
    FLOATS :: Mr, Mr_t, omMr, omMr2, omMr3
    FLOATS :: Lr, Lm, Lr_t
    FLOATS, dimension(8), target :: L
    FLOATS, dimension(:), pointer :: L_t
    integer nt
    FLOATS tn, dt0, dt1, dt2, dt3, cdt, a1, a2, a3, a4

    ! Variables
    ! npatch = number of the patch (1 to npatches)
    ! i = i grid pt number (1 to imax)
    ! j = j grid pt number (1 to jmax)
    ! n = time index
    ! obs = observer number (1 to nobs)
    ! r = radius = sqrt( (x-xo)^2 + (y-yo)^2 + (z-zo)^2)
    ! re = distance from source to observer at emmision time
    ! func = the integrand (as a function of distance along the curve)
    ! dist = d1, d2, d3, r, r2 from each grid point to the observer
    ! time = observer time
    ! dt = observer delta time
    ! tau = retarded or source time
    ! ct = cos(theta) where theta is the angle between the surface velocity
    !  vector and the visual distance vector
    ! st2 = sin(theta)^2
    ! L(1:3) are Lx, Ly, Lz and L(4) is thickness at time tau
    ! L_t(1:3) are Lx_t, Ly_t, Lz_t and L_t(4) is thickness_t at time tau


    L_t => L(5:8)

    call init_integrate()

    call assign_pointers( npatch )
    allocate( func(imax, jmax) )
    if( motion ) allocate( dist(4,imax, jmax) )

    ! Loop over the number of observers
    !    do obs = 1, nobservers
    do obs = obs_start, obs_end

       ! Since geometric distances don't change with time when the
       ! observers move with the surface, calculate them
       ! once and store the info

       if( motion ) then

          do j = 1, jmax
             do i = 1, imax
                d1 = xyzt(1,obs) - x(i,j)
                d2 = xyzt(2,obs) - y(i,j)
                d3 = xyzt(3,obs) - z(i,j)

                r2 = d1*d1 + d2*d2 + d3*d3
                r = sqrt(r2)

                if( r < 1.d-6 ) then
                   r2 = 1.d-6
                   r = 1.d-6
                end if

                dist(1,i,j) = d1
                dist(2,i,j) = d2
                dist(3,i,j) = d3
                dist(4,i,j) = r

             end do
          end do
       end if

       ! Calculate the delta observer time
       dt = (xyzt(5,obs) - xyzt(4,obs)) / dble(nout - 1.d0)

       ! Loop over the observer times
       do n = 1, nout

          time = xyzt(4,obs) + (n-1.d0) * dt

          ! Evaluate the integrand (func) for all points

          do j = 1, jmax
             do i = 1, imax

                ! Determine the retarded (source or emission) time
                ! This version is restricted to constant speed, rectilinear
                ! motion. The retarded time for general motion cannot be
                ! determined analytically.

                if( motion ) then

                   ! The visual distance at the time of reception 
                   ! is dist(4,i,j) and its components are dist(1:3,i,j)

                   d1 = dist(1,i,j)
                   d2 = dist(2,i,j)
                   d3 = dist(3,i,j)
                   r  = dist(4,i,j)

                else

                   d1 = xyzt(1,obs) - x(i,j) - U1 * time
                   d2 = xyzt(2,obs) - y(i,j) - U2 * time
                   d3 = xyzt(3,obs) - z(i,j) - U3 * time

                   r2 = d1*d1 + d2*d2 + d3*d3
                   r = sqrt(r2)

                   if( r < 1.d-6 ) then
                      r2 = 1.d-6
                      r = 1.d-6
                   end if

                end if


                ! The cosine of angle between the visual distance vector
                ! and the surface velocity is found via the dot product

                if( Mach > 0.d0 ) then
                   ct = (U1 * d1 + U2 * d2 + U3 * d3) / (Mach * r)
                   st2 = 1.d0 - ct*ct

                   re = r / beta2 * (Mach * ct &
                        + sqrt(1.d0 - Mach*Mach * st2))

                   tau = time - re ! / Co = 1

                   ! d's are the NORMALIZED components of r (i.e. rhat) 
                   ! with the OBSERVER at its position at t=tobs and the
                   ! source at its position at t=tau

                   d1 = (xyzt(1,obs) + U1 * time - (x(i,j) + U1 * tau)) / re
                   d2 = (xyzt(2,obs) + U2 * time - (y(i,j) + U2 * tau)) / re
                   d3 = (xyzt(3,obs) + U3 * time - (z(i,j) + U3 * tau)) / re

!!$                   write(32,*) xyzt(1:3,obs), time, tau, r
!!$                   write(33,*) x(i,j), y(i,j), z(i,j), time, tau
!!$                   write(34,*) d1, d2, d3, re, sqrt(d1*d1+d2*d2+d3*d3)

!!$                   if( abs(re - sqrt(d1*d1+d2*d2+d3*d3)) > 1.d-6 ) then
!!$                      write(*,*) 'Inconsistent re ', re, &
!!$                           sqrt(d1*d1+d2*d2+d3*d3)
!!$                   end if
!!$
!!$                   d1 = d1 / re
!!$                   d2 = d2 / re
!!$                   d3 = d3 / re

                else
                   ! ct = 0 and st = 1 ==> emission and visual r identical

                   re = r

                   tau = time - re ! / Co = 1

                   ! d's are the NORMALIZED components of r (i.e. rhat) 
                   ! at t=tau

                   d1 = (xyzt(1,obs) - (x(i,j) + U1 * tau)) / re
                   d2 = (xyzt(2,obs) - (y(i,j) + U2 * tau)) / re
                   d3 = (xyzt(3,obs) - (z(i,j) + U3 * tau)) / re

!!$                   write(32,*) xyzt(1:3,obs), time, tau
!!$                   write(33,*) x(i,j), y(i,j), z(i,j), time, tau
!!$                   write(34,*) d1, d2, d3, re, sqrt(d1*d1+d2*d2+d3*d3)

                end if

                ! Make sure the input data is available at tau. If not, exit.

                if( tau < tmin ) then
                   write(*,*) 'Error: Starting input time greater than ', &
                        'retarded time '
                   write(*,*) 'Observer # ', obs, ' Tau = ', tau, &
                        ' Tmin = ', tmin
                   call mpi_abort(122, mpi_comm_world, ierr)
                else if(tau >= tmax ) then
                   write(*,*) 'Error: Ending input time less than ', &
                        'retarded time '
                   write(*,*) 'Observer # ', obs, ' Tau = ', &
                        tau, ' Tmax = ', tmax
                   call mpi_abort(123, mpi_comm_world, ierr)
                end if

                ! Now evaluate the kernel function at the retarded time tau

                r = re
                r2 = r * r

                Mr = U1 * d1 + U2 * d2 + U3 * d3
                omMr = 1.d0 - Mr
                omMr2 = omMr * omMr
                omMr3 = omMr2 * omMr

                ! The time derivative of Mi is zero (constant speed)

                Mr_t = 0.d0

                ! Perform the interpolation of source data at tau

                nt = (tau - tmin) / dtau + 1
                nt = min(nt, nsamples-1)
                tn = tmin + (nt-1.d0) * dtau

                if( nt < 3 .or. nt > nsamples-3 ) then               

                   L(1) = source(nt,1,i,j) + (tau - tn) &
                        * (source(nt+1,1,i,j) - source(nt,1,i,j)) / dtau

                   L(2) = source(nt,2,i,j) + (tau - tn) &
                        * (source(nt+1,2,i,j) - source(nt,2,i,j)) / dtau

                   L(3) = source(nt,3,i,j) + (tau - tn) &
                        * (source(nt+1,3,i,j) - source(nt,3,i,j)) / dtau

                   L(4) = source(nt,4,i,j) + (tau - tn) &
                        * (source(nt+1,4,i,j) - source(nt,4,i,j)) / dtau

                   L(5) = source(nt,5,i,j) + (tau - tn) &
                        * (source(nt+1,5,i,j) - source(nt,5,i,j)) / dtau

                   L(6) = source(nt,6,i,j) + (tau - tn) &
                        * (source(nt+1,6,i,j) - source(nt,6,i,j)) / dtau

                   L(7) = source(nt,7,i,j) + (tau - tn) &
                        * (source(nt+1,7,i,j) - source(nt,7,i,j)) / dtau

                   L(8) = source(nt,8,i,j) + (tau - tn) &
                        * (source(nt+1,8,i,j) - source(nt,8,i,j)) / dtau

                else

                   dt0 = tau - (tn - dtau)
                   dt1 = tau - tn
                   dt2 = dt1 - dtau
                   dt3 = dt2 - dtau

                   cdt = dtau*dtau*dtau

                   a1 = dt1*dt2*dt3/(6.d0*cdt)
                   a2 = dt0*dt2*dt3/(2.d0*cdt)
                   a3 = dt0*dt1*dt3/(2.d0*cdt)
                   a4 = dt0*dt1*dt2/(6.d0*cdt)


                   L(1) = -source(nt-1,1,i,j) * a1 &
                        + source(nt,1,i,j)    * a2 &
                        - source(nt+1,1,i,j)  * a3 &
                        + source(nt+2,1,i,j)  * a4

                   L(2) = -source(nt-1,2,i,j) * a1 &
                        + source(nt,2,i,j)    * a2 &
                        - source(nt+1,2,i,j)  * a3 &
                        + source(nt+2,2,i,j)  * a4

                   L(3) = -source(nt-1,3,i,j) * a1 &
                        + source(nt,3,i,j)    * a2 &
                        - source(nt+1,3,i,j)  * a3 &
                        + source(nt+2,3,i,j)  * a4

                   L(4) = -source(nt-1,4,i,j) * a1 &
                        + source(nt,4,i,j)    * a2 &
                        - source(nt+1,4,i,j)  * a3 &
                        + source(nt+2,4,i,j)  * a4

                   L(5) = -source(nt-1,5,i,j) * a1 &
                        + source(nt,5,i,j)    * a2 &
                        - source(nt+1,5,i,j)  * a3 &
                        + source(nt+2,5,i,j)  * a4

                   L(6) = -source(nt-1,6,i,j) * a1 &
                        + source(nt,6,i,j)    * a2 &
                        - source(nt+1,6,i,j)  * a3 &
                        + source(nt+2,6,i,j)  * a4

                   L(7) = -source(nt-1,7,i,j) * a1 &
                        + source(nt,7,i,j)    * a2 &
                        - source(nt+1,7,i,j)  * a3 &
                        + source(nt+2,7,i,j)  * a4

                   L(8) = -source(nt-1,8,i,j) * a1 &
                        + source(nt,8,i,j)    * a2 &
                        - source(nt+1,8,i,j)  * a3 &
                        + source(nt+2,8,i,j)  * a4

                end if

!                call interp(tau, L, i, j, obs)

                Lr = L(1) * d1 + L(2) * d2 + L(3) * d3

                Lm = L(1) * U1 + L(2) * U2 + L(3) * U3

                Lr_t = L_t(1) * d1 + L_t(2) * d2 + L_t(3) * d3


                ! NOTE: The 4pi is left out of this. It is included when
                ! the contribution from the patch is added to press

                func(i,j) = (L_t(4) + Lr_t) / (r * omMr2) &
                     + (Lr - Lm) / (r2 * omMr2) &
                     + (L(4) + Lr) * (r*Mr_t + (Mr-Mach*Mach)) / (r2 * omMr3)


!!$                if( obs == 3 .and. n == 2) then
!!$                   write(50+npatch, '(18(1x,E15.9))') atan2(y(i), x(i)), &
!!$                        x(i), y(i), func(i), &
!!$                        g, dg1, dg2, f1, f2, q, abs(q)
!!$                end if
             end do
          end do

!!$          if( obs == 3 .and. n == 2) then
!!$             write(50,*) real(func)
!!$             write(51,*) imag(func)
!!$          end if

          call integrate( imax, jmax, func, pc )

!          write(30,*) npatch, pc

          ! Check the value

          if( isNaN( pc ) ) then
             write(*,*) 'NaN on processor ', myid, ' patch = ', npatch, &
                  'observer ', obs, ' time = ', time, ' ts = ', n
          end if

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + pc / (4.d0 * Pi)

       end do
    end do
    deallocate( func )
    if( allocated(dist) ) deallocate(dist)

    call end_integrate()

  end subroutine process_penetrable


  ! Process -> Calculate the signals at each of the observers. Everything
  ! is done in the time domain. The source terms Lx, Ly, Lz, and thick (in L)
  ! should already be loaded with values from patches. 
  ! source(1,n,i,j) is pprime and source(2,n,i,j) is d/dt(pprime).
  ! The actual source terms Lx, Ly, Lz are
  ! Lx = source(1,n,i,j) * normal_x(i,j)
  ! Ly = source(1,n,i,j) * normal_y(i,j)
  ! Lz = source(1,n,i,j) * normal_z(i,j)
  ! thick(1,i,j) is RHOo Um_n


  subroutine process_solid(npatch, mirrorx, mirrory, mirrorz)
    use mympi

    implicit none

    logical mirrorx, mirrory, mirrorz
    integer npatch, i, j, n, obs
    FLOATS hypot
    FLOATS, dimension(:,:), allocatable :: func
    FLOATS, dimension(:,:,:), allocatable :: dist
    FLOATS :: d1, d2, d3, r, r2, re, ct, st2, pc
    FLOATS :: time, dt, tau
    FLOATS :: Mr, Mr_t, omMr, omMr2, omMr3
    FLOATS :: Lr, Lm, Lr_t
    FLOATS, dimension(8), target :: L
    FLOATS, dimension(:), pointer :: L_t
    integer nt
    FLOATS tn, dt0, dt1, dt2, dt3, cdt, a1, a2, a3, a4
    FLOATS Lpp, Lpp_t

    ! Variables
    ! npatch = number of the patch (1 to npatches)
    ! i = i grid pt number (1 to imax)
    ! j = j grid pt number (1 to jmax)
    ! n = time index
    ! obs = observer number (1 to nobs)
    ! r = radius = sqrt( (x-xo)^2 + (y-yo)^2 + (z-zo)^2)
    ! re = distance from source to observer at emmision time
    ! func = the integrand (as a function of distance along the curve)
    ! dist = d1, d2, d3, r, r2 from each grid point to the observer
    ! time = observer time
    ! dt = observer delta time
    ! tau = retarded or source time
    ! ct = cos(theta) where theta is the angle between the surface velocity
    !  vector and the visual distance vector
    ! st2 = sin(theta)^2
    ! L(1:3) are Lx, Ly, Lz and L(4) is thickness at time tau
    ! L_t(1:3) are Lx_t, Ly_t, Lz_t and L_t(4) is thickness_t at time tau
    ! Lpp = pprime at tau
    ! Lpp_t = d/dt(pprime) at tau

    ! This version of solver ONLY works for solid surfaces

    L_t => L(5:8)

    call init_integrate()

    call assign_pointers( npatch )
    allocate( func(imax, jmax) )
    if( motion ) allocate( dist(4,imax, jmax) )

    ! Loop over the number of observers
    !    do obs = 1, nobservers
    do obs = obs_start, obs_end

       ! Since geometric distances don't change with time when the
       ! observers move with the surface, calculate them
       ! once and store the info

       if( motion ) then

          do j = 1, jmax
             do i = 1, imax
                d1 = xyzt(1,obs) - x(i,j)
                d2 = xyzt(2,obs) - y(i,j)
                d3 = xyzt(3,obs) - z(i,j)

                r2 = d1*d1 + d2*d2 + d3*d3
                r = sqrt(r2)

                if( r < 1.d-6 ) then
                   r2 = 1.d-6
                   r = 1.d-6
                end if

                dist(1,i,j) = d1
                dist(2,i,j) = d2
                dist(3,i,j) = d3
                dist(4,i,j) = r

             end do
          end do
       end if

       ! Calculate the delta observer time
       dt = (xyzt(5,obs) - xyzt(4,obs)) / dble(nout - 1.d0)

       ! Loop over the observer times
       do n = 1, nout

          time = xyzt(4,obs) + (n-1.d0) * dt

          ! Evaluate the integrand (func) for all points

          do j = 1, jmax
             do i = 1, imax

                ! Determine the retarded (source or emission) time
                ! This version is restricted to constant speed, rectilinear
                ! motion. The retarded time for general motion cannot be
                ! determined analytically.

                if( motion ) then

                   ! The visual distance at the time of reception 
                   ! is dist(4,i,j) and its components are dist(1:3,i,j)

                   d1 = dist(1,i,j)
                   d2 = dist(2,i,j)
                   d3 = dist(3,i,j)
                   r  = dist(4,i,j)

                else

                   d1 = xyzt(1,obs) - x(i,j) - U1 * time
                   d2 = xyzt(2,obs) - y(i,j) - U2 * time
                   d3 = xyzt(3,obs) - z(i,j) - U3 * time

                   r2 = d1*d1 + d2*d2 + d3*d3
                   r = sqrt(r2)

                   if( r < 1.d-6 ) then
                      r2 = 1.d-6
                      r = 1.d-6
                   end if

                end if


                ! The cosine of angle between the visual distance vector
                ! and the surface velocity is found via the dot product

                if( Mach > 0.d0 ) then
                   ct = (U1 * d1 + U2 * d2 + U3 * d3) / (Mach * r)
                   st2 = 1.d0 - ct*ct

                   re = r / beta2 * (Mach * ct &
                        + sqrt(1.d0 - Mach*Mach * st2))

                   tau = time - re ! / Co = 1

                   ! d's are the NORMALIZED components of r (i.e. rhat) 
                   ! with the OBSERVER at its position at t=tobs and the
                   ! source at its position at t=tau

                   d1 = (xyzt(1,obs) + U1 * time - (x(i,j) + U1 * tau)) / re
                   d2 = (xyzt(2,obs) + U2 * time - (y(i,j) + U2 * tau)) / re
                   d3 = (xyzt(3,obs) + U3 * time - (z(i,j) + U3 * tau)) / re

!!$                   write(32,*) xyzt(1:3,obs), time, tau, r
!!$                   write(33,*) x(i,j), y(i,j), z(i,j), time, tau
!!$                   write(34,*) d1, d2, d3, re, sqrt(d1*d1+d2*d2+d3*d3)

!!$                   if( abs(re - sqrt(d1*d1+d2*d2+d3*d3)) > 1.d-6 ) then
!!$                      write(*,*) 'Inconsistent re ', re, &
!!$                           sqrt(d1*d1+d2*d2+d3*d3)
!!$                   end if
!!$
!!$                   d1 = d1 / re
!!$                   d2 = d2 / re
!!$                   d3 = d3 / re

                else
                   ! ct = 0 and st = 1 ==> emission and visual r identical

                   re = r

                   tau = time - re ! / Co = 1

                   ! d's are the NORMALIZED components of r (i.e. rhat) 
                   ! at t=tau

                   d1 = (xyzt(1,obs) - (x(i,j) + U1 * tau)) / re
                   d2 = (xyzt(2,obs) - (y(i,j) + U2 * tau)) / re
                   d3 = (xyzt(3,obs) - (z(i,j) + U3 * tau)) / re

!!$                   write(32,*) xyzt(1:3,obs), time, tau
!!$                   write(33,*) x(i,j), y(i,j), z(i,j), time, tau
!!$                   write(34,*) d1, d2, d3, re, sqrt(d1*d1+d2*d2+d3*d3)

                end if

                ! Make sure the input data is available at tau. If not, exit.

                if( tau < tmin ) then
                   write(*,*) 'Error: Starting input time greater than ', &
                        'retarded time '
                   write(*,*) 'Observer # ', obs, ' Tau = ', tau, &
                        ' Tmin = ', tmin
                   call mpi_abort(122, mpi_comm_world, ierr)
                else if(tau >= tmax ) then
                   write(*,*) 'Error: Ending input time less than ', &
                        'retarded time '
                   write(*,*) 'Observer # ', obs, ' Tau = ', &
                        tau, ' Tmax = ', tmax
                   call mpi_abort(123, mpi_comm_world, ierr)
                end if

                ! Now evaluate the kernel function at the retarded time tau

                r = re
                r2 = r * r

                Mr = U1 * d1 + U2 * d2 + U3 * d3
                omMr = 1.d0 - Mr
                omMr2 = omMr * omMr
                omMr3 = omMr2 * omMr

                ! The time derivative of Mi is zero (constant speed)

                Mr_t = 0.d0

                ! Perform the interpolation of source data at tau

                nt = (tau - tmin) / dtau + 1
                nt = min(nt, nsamples-1)
                tn = tmin + (nt-1.d0) * dtau

                if( nt < 3 .or. nt > nsamples-3 ) then               

                   Lpp = pp(nt,i,j) + (tau - tn) &
                        * (pp(nt+1,i,j) - pp(nt,i,j)) / dtau

                   Lpp_t = pp_t(nt,i,j) + (tau - tn) &
                        * (pp_t(nt+1,i,j) - pp_t(nt,i,j)) / dtau

                else

                   dt0 = tau - (tn - dtau)
                   dt1 = tau - tn
                   dt2 = dt1 - dtau
                   dt3 = dt2 - dtau

                   cdt = dtau*dtau*dtau

                   a1 = dt1*dt2*dt3/(6.d0*cdt)
                   a2 = dt0*dt2*dt3/(2.d0*cdt)
                   a3 = dt0*dt1*dt3/(2.d0*cdt)
                   a4 = dt0*dt1*dt2/(6.d0*cdt)

                   Lpp = -pp(nt-1,i,j) * a1 &
                        + pp(nt,i,j)    * a2 &
                        - pp(nt+1,i,j)  * a3 &
                        + pp(nt+2,i,j)  * a4


                   Lpp_t = -pp_t(nt-1,i,j) * a1 &
                        + pp_t(nt,i,j)    * a2 &
                        - pp_t(nt+1,i,j)  * a3 &
                        + pp_t(nt+2,i,j)  * a4

                end if

                L(1) = Lpp * normal_x(i,j)
                
                L(2) = Lpp * normal_y(i,j)

                L(3) = Lpp * normal_z(i,j)

                L(4) = thick(1,i,j)

                L(5) = Lpp_t * normal_x(i,j)

                L(6) = Lpp_t * normal_y(i,j)

                L(7) = Lpp_t * normal_z(i,j)

                L(8) = 0.d0


                Lr = L(1) * d1 + L(2) * d2 + L(3) * d3

                Lm = L(1) * U1 + L(2) * U2 + L(3) * U3

                Lr_t = L_t(1) * d1 + L_t(2) * d2 + L_t(3) * d3


                ! NOTE: The 4pi is left out of this. It is included when
                ! the contribution from the patch is added to press

                func(i,j) = (L_t(4) + Lr_t) / (r * omMr2) &
                     + (Lr - Lm) / (r2 * omMr2) &
                     + (L(4) + Lr) * (r*Mr_t + (Mr-Mach*Mach)) / (r2 * omMr3)


!!$                if( obs == 3 .and. n == 2) then
!!$                   write(50+npatch, '(18(1x,E15.9))') atan2(y(i), x(i)), &
!!$                        x(i), y(i), func(i), &
!!$                        g, dg1, dg2, f1, f2, q, abs(q)
!!$                end if
             end do
          end do

!!$          if( obs == 3 .and. n == 2) then
!!$             write(50,*) real(func)
!!$             write(51,*) imag(func)
!!$          end if

          call integrate( imax, jmax, func, pc )

!          write(30,*) npatch, pc

          ! Check the value

          if( isNaN( pc ) ) then
             write(*,*) 'NaN on processor ', myid, ' patch = ', npatch, &
                  'observer ', obs, ' time = ', time, ' ts = ', n
          end if

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + pc / (4.d0 * Pi)

       end do
    end do
    deallocate( func )
    if( allocated(dist) ) deallocate(dist)

    call end_integrate()

  end subroutine process_solid




  subroutine cleanup_solver( )

    implicit none

    deallocate( press )
    deallocate( xyzt )

  end subroutine cleanup_solver


  subroutine init_integrate()

    ! Set up some of the interpolation functions used in the 
    ! integration that are used repeatedly.

    implicit none

    integer n, i, j
    FLOATS a1, a2, a3
    FLOATS x_xi, y_xi, z_xi, x_eta, y_eta, z_eta
    FLOATS N1_xi, N2_xi, N3_xi, N4_xi
    FLOATS N1_eta, N2_eta, N3_eta, N4_eta
    FLOATS omxi, opxi, ome, ope

    ! See Cook, Malkus, Pletcher, Concepts and Applications of FEM, p 178
    ! Linear mapping of a rectangular, 3d cell to a flat square (-1 tot 1)
    ! f(xi, eta) = Sum N_i f_i where
    ! N_1 = 1/4(1-xi)(1-eta)   -> (i, j)    = (-1,-1)
    ! N_2 = 1/4(1+xi)(1-eta)   -> (i+1, j)  = ( 1,-1)
    ! N_3 = 1/4(1+xi)(1+eta)   -> (i+1,j+1) = ( 1, 1)
    ! N_4 = 1/4(1-xi)(1+eta)   -> (i, j+1)  = (-1, 1)
    ! These shape functions are only a function of the quadrature point

    allocate(dA(NPTS,imax,jmax))

    do n = 1, NPTS

       omxi = (1.d0-xi(n))
       opxi = (1.d0+xi(n))
       ome = (1.d0-eta(n))
       ope = (1.d0+eta(n))

       N1(n) = 0.25d0 * omxi * ome
       N2(n) = 0.25d0 * opxi * ome
       N3(n) = 0.25d0 * opxi * ope
       N4(n) = 0.25d0 * omxi * ope

    end do
            
    ! The functional variations of the surface definition 
    ! [x(xi,eta), y(xi,eta), z(xi,eta)] is determined using these
    ! shape functions. An elemental surface area over which the integration
    ! is performed is determined via 
    ! dA = |{dx/dxi,dy/dxi,dz/dxi} x {dx/deta,dy/deta,dz/deta}| dxi deta
    ! dA is a function of the cell (i,j) and the quadature point (n)

    do j = 1, jmax - 1
       do i = 1, imax - 1
          do n = 1, NPTS

             omxi = (1.d0-xi(n))
             opxi = (1.d0+xi(n))
             ome = (1.d0-eta(n))
             ope = (1.d0+eta(n))

             N1_xi = -0.25d0 * ome
             N2_xi =  0.25d0 * ome
             N3_xi =  0.25d0 * ope
             N4_xi = -0.25d0 * ope

             N1_eta = -0.25d0 * omxi
             N2_eta = -0.25d0 * opxi
             N3_eta =  0.25d0 * opxi
             N4_eta =  0.25d0 * omxi

             x_xi = (N1_xi * x(i,j) + N2_xi * x(i+1,j) + N3_xi * x(i+1,j+1) &
                  + N4_xi * x(i,j+1))
             y_xi = (N1_xi * y(i,j) + N2_xi * y(i+1,j) + N3_xi * y(i+1,j+1) &
                  + N4_xi * y(i,j+1))
             z_xi = (N1_xi * z(i,j) + N2_xi * z(i+1,j) + N3_xi * z(i+1,j+1) &
                  + N4_xi * z(i,j+1))

             x_eta = (N1_eta * x(i,j) + N2_eta * x(i+1,j) + N3_eta*x(i+1,j+1) &
                  + N4_eta * x(i,j+1))
             y_eta = (N1_eta * y(i,j) + N2_eta * y(i+1,j) + N3_eta*y(i+1,j+1) &
                  + N4_eta * y(i,j+1))
             z_eta = (N1_eta * z(i,j) + N2_eta * z(i+1,j) + N3_eta*z(i+1,j+1) &
                  + N4_eta * z(i,j+1))

             a1 = y_xi * z_eta - y_eta * z_xi
             a2 = x_eta * z_xi - x_xi * z_eta
             a3 = x_xi * y_eta - x_eta * y_xi

             dA(n,i,j) = sqrt(a1**2 + a2**2 + a3**2)

          end do
       end do
    end do

  end subroutine init_integrate

  subroutine end_integrate()

    deallocate( dA )

  end subroutine end_integrate


  subroutine integrate( imax, jmax, f, ans )
    use mympi
    use nan

    ! This subroutine calculates the integral of a discrete function by
    ! mapping the domain into a square. The integral of (f dS) over the
    ! 3d surface defined by xyz is calculated. The integral over each 
    ! cell (i,j) to (i+1,j+1) is computed via linear or quadratic variation
    ! within the cell of both the surface and the function.
    
    implicit none

    !  Declaration of subroutine arguments
    integer, intent(IN) :: imax, jmax
    FLOATS, intent(OUT) :: ans
    FLOATS, dimension(imax,jmax), intent(IN) :: f

    !  Declaration of local variables
    integer :: i, j, n

    if ( imax + jmax .le. 1 ) then
       write (*, *) 'Error: Number of discrete points cannot be one.  ', &
            'Abort program.'
       call mpi_abort(121, mpi_comm_world, ierr)
    end if

    ! See Cook, Malkus, Pletcher, Concepts and Applications of FEM, p 178
    ! Linear mapping of a rectangular, 3d cell to a flat square (-1 to 1)
    ! f(xi, eta) = Sum N_i f_i where
    ! N_1 = 1/4(1-xi)(1-eta)   -> (i, j)    = (-1,-1)
    ! N_2 = 1/4(1+xi)(1-eta)   -> (i+1, j)  = ( 1,-1)
    ! N_3 = 1/4(1+xi)(1+eta)   -> (i+1,j+1) = ( 1, 1)
    ! N_4 = 1/4(1-xi)(1+eta)   -> (i, j+1)  = (-1, 1)
    
    ! The functional variations of the surface definition 
    ! [x(xi,eta), y(xi,eta), z(xi,eta)] and the
    ! function to be integrated func(xi,eta) are determined using these
    ! shape functions. An elemental surface area over which the integration
    ! is performed is determined via 
    ! dA = |{dx/dxi,dy/dxi,dz/dxi} x {dx/deta,dy/deta,dz/deta}| dxi deta

    ! Calculate the integral using Gaussian Quadrature. The solution is 
    ! sampled at the Gaussian quadrature points to determine the integral.

    ans = 0.0d0
    do j = 1, jmax - 1
      do i = 1, imax -1
          do n = 1, NPTS

             ans = ans + (N1(n) * f(i,j) + N2(n) * f(i+1,j) &
                  + N3(n) * f(i+1,j+1) &
                  + N4(n) * f(i,j+1)) * dA(n,i,j) * wt(n)

!!$             write(20,51) n, n1,n2,n3,dA, ans
!!$             write(21,51) n, y(i,j), y(i+1,j+1), z(i,j), z(i+1,j+1), &
!!$                  real(N1 * f(i,j) + N2 * f(i+1,j) + N3 * f(i,j+1) &
!!$                  + N4 * f(i+1,j+1))
!!$             write(22,51) n, N1, N2, N3, N4, N1+N2+N3+N4
!!$
!!$             51 format(I5, 5(1x,E12.5))

          end do
       end do
    end do

    return
  end subroutine integrate

  subroutine interp(tau, L, i, j, obs)
    use mympi

    implicit none

    FLOATS, intent(IN) :: tau
    integer, intent(IN) :: i, j, obs
    FLOATS, dimension(4), intent(OUT) :: L

    integer n, var
    FLOATS tn, dt0, dt1, dt2, dt3, cdt
    FLOATS a1, a2, a3, a4

    if( tau < tmin ) then
       write(*,*) 'Error: Starting input time greater than retarded time '
       write(*,*) 'Observer # ', obs, ' Tau = ', tau, ' Tmin = ', tmin
       call mpi_abort(122, mpi_comm_world, ierr)
    else if(tau >= tmax ) then
       write(*,*) 'Error: Ending input time less than retarded time '
       write(*,*) 'Observer # ', obs, ' Tau = ', tau, ' Tmax = ', tmax
       call mpi_abort(123, mpi_comm_world, ierr)
    end if

    n = (tau - tmin) / dtau + 1
    n = min(n, nsamples-1)
    tn = tmin + (n-1.d0) * dtau

    if( n < 4 .or. n > nsamples-3 ) then

       L(1) = source(n,1,i,j) + (tau - tn) &
            * (source(n+1,1,i,j) - source(n,1,i,j)) / dtau

       L(2) = source(n,2,i,j) + (tau - tn) &
            * (source(n+1,2,i,j) - source(n,2,i,j)) / dtau

       L(3) = source(n,3,i,j) + (tau - tn) &
            * (source(n+1,3,i,j) - source(n,3,i,j)) / dtau

       L(4) = source(n,4,i,j) + (tau - tn) &
            * (source(n+1,4,i,j) - source(n,4,i,j)) / dtau

       L(5) = source(n,5,i,j) + (tau - tn) &
            * (source(n+1,5,i,j) - source(n,5,i,j)) / dtau

       L(6) = source(n,6,i,j) + (tau - tn) &
            * (source(n+1,6,i,j) - source(n,6,i,j)) / dtau

       L(7) = source(n,7,i,j) + (tau - tn) &
            * (source(n+1,7,i,j) - source(n,7,i,j)) / dtau

       L(8) = source(n,8,i,j) + (tau - tn) &
            * (source(n+1,8,i,j) - source(n,8,i,j)) / dtau

    else

       dt0 = tau - (tn - dtau)
       dt1 = tau - tn
       dt2 = dt1 - dtau
       dt3 = dt2 - dtau

       cdt = dtau*dtau*dtau

       a1 = dt1*dt2*dt3/(6.d0*cdt)
       a2 = dt0*dt2*dt3/(2.d0*cdt)
       a3 = dt0*dt1*dt3/(2.d0*cdt)
       a4 = dt0*dt1*dt2/(6.d0*cdt)


       L(1) = -source(n-1,1,i,j) * a1 &
            + source(n,1,i,j)    * a2 &
            - source(n+1,1,i,j)  * a3 &
            + source(n+2,1,i,j)  * a4

       L(2) = -source(n-1,2,i,j) * a1 &
            + source(n,2,i,j)    * a2 &
            - source(n+1,2,i,j)  * a3 &
            + source(n+2,2,i,j)  * a4

       L(3) = -source(n-1,3,i,j) * a1 &
            + source(n,3,i,j)    * a2 &
            - source(n+1,3,i,j)  * a3 &
            + source(n+2,3,i,j)  * a4

       L(4) = -source(n-1,4,i,j) * a1 &
            + source(n,4,i,j)    * a2 &
            - source(n+1,4,i,j)  * a3 &
            + source(n+2,4,i,j)  * a4

       L(5) = -source(n-1,5,i,j) * a1 &
            + source(n,5,i,j)    * a2 &
            - source(n+1,5,i,j)  * a3 &
            + source(n+2,5,i,j)  * a4

       L(6) = -source(n-1,6,i,j) * a1 &
            + source(n,6,i,j)    * a2 &
            - source(n+1,6,i,j)  * a3 &
            + source(n+2,6,i,j)  * a4

       L(7) = -source(n-1,7,i,j) * a1 &
            + source(n,7,i,j)    * a2 &
            - source(n+1,7,i,j)  * a3 &
            + source(n+2,7,i,j)  * a4

       L(8) = -source(n-1,8,i,j) * a1 &
            + source(n,8,i,j)    * a2 &
            - source(n+1,8,i,j)  * a3 &
            + source(n+2,8,i,j)  * a4

       !       write(50,*) L(1), source(n-1:n+2,1,i,j), tau, tn, dtau

    end if

  end subroutine interp

end module solver



FLOATS function hypot(x, y)
  ! This function calculates sqrt(x^2 + y^2) with minimal under/overflows

  implicit none

  FLOATS x, y

  FLOATS a, b

  a = x * x
  b = y * y
  if( abs(a) < 1.d-13 ) then
     hypot = abs(y)
  else if( a >= b ) then
     hypot = abs(x) * sqrt( 1.d0 + b/a )
  else
     hypot = abs(y) * sqrt( 1.d0 + a/b )
  endif

  return
end function hypot
