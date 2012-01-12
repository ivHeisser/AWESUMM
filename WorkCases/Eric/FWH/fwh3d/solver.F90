module solver

  use patches

  integer nobservers             ! Number of observers to calculate
  integer nmodes                 ! max # of modes available * 2
  integer freq_min               ! index of the min harmonic to calculate
  integer freq_max               ! index of the max harmonic to calculate

  ! press is nsamples x nobservers 
  FLOATS, dimension(:,:), allocatable :: press

  ! The x and y locations of the observers xyzt(5,nobservers)
  ! where xyzt(1,:) is x and xyzt(2,:) is y and xyzt(3,:) is z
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

  save

contains

  subroutine init_solver()

    use mympi

    implicit none

    integer obs, n

    ! Read from the file observers3d.in
    ! format is the 
    ! LINE 1: number of observers
    ! LINE ?: x, y, z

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

    allocate( press(nsamples, nobservers) )
    press = ZERO


    ! Set up the gaussian quadrature weights/points

    call get_weights(xi, eta, wt, NPTS, NX)

  end subroutine init_solver



  ! Process -> Calculate the signals at each of the observers. Everything
  ! is done in the frequency domain. The source terms fx, fy, and thick
  ! should already be loaded with values from patches. They are allocated as
  ! (nsamples, npoints). fx(1,:) is the zero mode, and the CMPLX nth mode is
  ! fx(n,:) + I fx(n+1,:).
  ! freq_min and freq_max specify the range of frequencies to be calculated,
  ! in terms of double the mode number
  ! The function green is called to get the correct Green function.


  subroutine process(npatch, mirrorx, mirrory, mirrorz)
    implicit none

    logical mirrorx, mirrory, mirrorz
    integer npatch

    if( solid_surface ) then

       call process_solid(npatch, mirrorx, mirrory, mirrorz)

    else

       call process_penetrable(npatch, mirrorx, mirrory, mirrorz)

    end if
    
  end subroutine process
    

  subroutine process_penetrable(npatch, mirrorx, mirrory, mirrorz)

    logical mirrorx, mirrory, mirrorz
    integer npatch, i, j, n, obs
    FLOATS omega, wr, hypot
    CMPLX f1, f2, f3, q, pc
    CMPLX g, dg1, dg2, dg3
    CMPLX, parameter :: II = (0.d0, 1.d0)
    CMPLX, dimension(:,:), allocatable :: func
    FLOATS, dimension(:,:,:), allocatable :: dist
    FLOATS :: d1, d2, d3, r, r2, a1, a2, a3

    ! Variables
    ! npatch = number of the patch (1 to npatches)
    ! i = i grid pt number (1 to imax)
    ! j = j grid pt number (1 to jmax)
    ! n = mode number * 2
    ! obs = observer number (1 to nobs)
    ! omega = frequency = domega * mode #
    ! r = radius = sqrt( (x-xo)^2 + (y-yo)^2 + (z-zo)^2)
    ! wr = omega * r
    ! Mach = mach number of the mean flow
    ! f1,f2 = complex versions of fx, fy, fz
    ! q = complex version of thick
    ! pc = complex contribution to p for the given patch
    ! g = green function
    ! dg1, dg2, dg3 = derivative of green function in the 1=x, 2=y, 3=z dirs
    ! func = the integrand (as a function of distance along the curve)
    ! dist = d1, d2, d3, r, r2 from each grid point to the observer

    if( mirrorx ) then
       if( abs(U1) < 1.d-5 ) then
          fx = - fx
          x = - x
       else
          write(*,*) 'Invalid mirroring in x direction with nonzero U1 '
       end if
    end if

    if( mirrory ) then
       if( abs(U2) < 1.d-5 ) then
          fy = - fy
          y = - y
       else
          write(*,*) 'Invalid mirroring in y direction with nonzero U2 '
       end if
    end if

    if( mirrorz ) then
       if( abs(U3) < 1.d-5 ) then
          fz = -fz
          z = - z
       else
          write(*,*) 'Invalid mirroring in z direction with nonzero U3 '
       end if
    end if


    call init_integrate()

    call assign_pointers( npatch )
    allocate( func(imax, jmax) )
    allocate( dist(imax, jmax,5) )

    ! Loop over the number of observers
    do obs = obs_start, obs_end

       ! Since geometric distances don't change with frequency, calculate
       ! them once and store the info

       do j = 1, jmax
          do i = 1, imax
             a1 = xyzt(1,obs) - x(i,j)
             a2 = xyzt(2,obs) - y(i,j)
             a3 = xyzt(3,obs) - z(i,j)
  
             d1 = ca * cp * a1 + sa * a2 + ca * sp * a3
             d2 = -sa * cp * a1 + ca * a2 - sa * sp * a3
             d3 = -sp * a1 + cp * a3

             r2 = d1*d1 + beta2 * (d2*d2 + d3*d3)
             r = sqrt(r2)
             
             if( r < 1.d-6 ) then
                r2 = 1.d-6
                r = 1.d-6
             end if

             dist(i,j,1) = d1
             dist(i,j,2) = d2
             dist(i,j,3) = d3
             dist(i,j,4) = r
             dist(i,j,5) = r2
          end do
       end do

       ! Loop over the fourier modes
       do n = freq_min, freq_max, 2

          omega = domega * dble(n/2)

          ! The fx, fy, and thick data have been run through an fft that
          ! puts the real avg of the sequence in 1 and then the
          ! real and complex components for each frequency. i.e.
          ! fx(2,i) + I fx(3,i) = fundamental fourier coeff
          ! fx(4,i) + I fx(5,i) = 1st harmonic fourier coeff

          ! Evaluate the integrand (func) for all points
          do j = 1, jmax
             do i = 1, imax
                f1 = cmplx(fx(n,i,j), fx(n+1,i,j))
                f2 = cmplx(fy(n,i,j), fy(n+1,i,j))
                f3 = cmplx(fz(n,i,j), fz(n+1,i,j))
                q = cmplx(thick(n,i,j), thick(n+1,i,j))

                d1 = dist(i,j,1)
                d2 = dist(i,j,2)
                d3 = dist(i,j,3)
                r  = dist(i,j,4)
                r2 = dist(i,j,5)

                ! More efficient to use greenr which assumes some of 
                ! the transformation info has been precalculated

!!$                call green(xyzt(1,obs), xyzt(2,obs), xyzt(3,obs), &
!!$                     x(i,j), y(i,j), z(i,j), omega, &
!!$                     Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$                     ca, sa, cp, sp)
                call greenr(omega, Mach, g, dg1, dg2, dg3, &
                     beta, beta2, d1, d2, d3, r, r2, ca, sa, cp, sp)


                func(i,j) = - f1 * dg1 - f2 * dg2 - f3 * dg3 &
                     - II * omega * q * g

             end do
          end do

          
          call integrate( imax, jmax, func, pc )

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + real( pc )
          press(n+1, obs) = press(n+1, obs) + aimag( pc )

       end do
    end do

    if( output_source_strengths) then
       
       call dump_source(npatch, func, imax, jmax)
!       call dump_normals(npatch, imax, jmax)

    end if

    deallocate( func, dist )
    call end_integrate()

  end subroutine process_penetrable

  subroutine process_solid(npatch, mirrorx, mirrory, mirrorz)

    logical mirrorx, mirrory, mirrorz
    integer npatch, i, j, n, obs
    FLOATS omega, wr, hypot
    CMPLX f1, f2, f3, q, pc
    CMPLX g, dg1, dg2, dg3
    CMPLX, parameter :: II = (0.d0, 1.d0)
    CMPLX, dimension(:,:), allocatable :: func
    FLOATS, dimension(:,:,:), allocatable :: dist
    FLOATS :: d1, d2, d3, r, r2, a1, a2, a3

    ! Variables
    ! npatch = number of the patch (1 to npatches)
    ! i = i grid pt number (1 to imax)
    ! j = j grid pt number (1 to jmax)
    ! n = mode number * 2
    ! obs = observer number (1 to nobs)
    ! omega = frequency = domega * mode #
    ! r = radius = sqrt( (x-xo)^2 + (y-yo)^2 + (z-zo)^2)
    ! wr = omega * r
    ! Mach = mach number of the mean flow
    ! f1,f2 = complex versions of fx, fy, fz
    ! q = complex version of thick
    ! pc = complex contribution to p for the given patch
    ! g = green function
    ! dg1, dg2, dg3 = derivative of green function in the 1=x, 2=y, 3=z dirs
    ! func = the integrand (as a function of distance along the curve)
    ! dist = d1, d2, d3, r, r2 from each grid point to the observer

    if( mirrorx ) then
       if( abs(U1) < 1.d-5 ) then
          normal_x = - normal_x
          x = - x
       else
          write(*,*) 'Invalid mirroring in x direction with nonzero U1 '
       end if
    end if

    if( mirrory ) then
       if( abs(U2) < 1.d-5 ) then
          normal_y = - normal_y
          y = - y
       else
          write(*,*) 'Invalid mirroring in y direction with nonzero U2 '
       end if
    end if

    if( mirrorz ) then
       if( abs(U3) < 1.d-5 ) then
          normal_z = -normal_z
          z = - z
       else
          write(*,*) 'Invalid mirroring in z direction with nonzero U3 '
       end if
    end if


    call init_integrate()

    call assign_pointers( npatch )
    allocate( func(imax, jmax) )
    allocate( dist(imax, jmax,5) )

    ! Loop over the number of observers
    do obs = obs_start, obs_end

       ! Since geometric distances don't change with frequency, calculate
       ! them once and store the info

       do j = 1, jmax
          do i = 1, imax
             a1 = xyzt(1,obs) - x(i,j)
             a2 = xyzt(2,obs) - y(i,j)
             a3 = xyzt(3,obs) - z(i,j)
  
             d1 = ca * cp * a1 + sa * a2 + ca * sp * a3
             d2 = -sa * cp * a1 + ca * a2 - sa * sp * a3
             d3 = -sp * a1 + cp * a3

             r2 = d1*d1 + beta2 * (d2*d2 + d3*d3)
             r = sqrt(r2)
             
             if( r < 1.d-6 ) then
                r2 = 1.d-6
                r = 1.d-6
             end if

             dist(i,j,1) = d1
             dist(i,j,2) = d2
             dist(i,j,3) = d3
             dist(i,j,4) = r
             dist(i,j,5) = r2
          end do
       end do

       ! Loop over the fourier modes
       do n = freq_min, freq_max, 2

          omega = domega * dble(n/2)

          ! The fx, fy, and thick data have been run through an fft that
          ! puts the real avg of the sequence in 1 and then the
          ! real and complex components for each frequency. i.e.
          ! fx(2,i) + I fx(3,i) = fundamental fourier coeff
          ! fx(4,i) + I fx(5,i) = 1st harmonic fourier coeff

          ! Evaluate the integrand (func) for all points
          do j = 1, jmax
             do i = 1, imax
                f1 = cmplx(f(n,i,j), f(n+1,i,j)) * normal_x(i,j)
                f2 = cmplx(f(n,i,j), f(n+1,i,j)) * normal_y(i,j)
                f3 = cmplx(f(n,i,j), f(n+1,i,j)) * normal_z(i,j)
                q = ZERO

                d1 = dist(i,j,1)
                d2 = dist(i,j,2)
                d3 = dist(i,j,3)
                r  = dist(i,j,4)
                r2 = dist(i,j,5)

                ! More efficient to use greenr which assumes that some of the
                ! transformations have been precalculated

!!$                call green(xyzt(1,obs), xyzt(2,obs), xyzt(3,obs), &
!!$                     x(i,j), y(i,j), z(i,j), omega, &
!!$                     Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$                     ca, sa, cp, sp)
                call greenr(omega, Mach, g, dg1, dg2, dg3, &
                     beta, beta2, d1, d2, d3, r, r2, ca, sa, cp, sp)


                func(i,j) = - f1 * dg1 - f2 * dg2 - f3 * dg3 &
                     - II * omega * q * g

             end do
          end do

          
          call integrate( imax, jmax, func, pc )

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + real( pc )
          press(n+1, obs) = press(n+1, obs) + aimag( pc )

       end do
    end do

    if( output_source_strengths) then
       
       call dump_source(npatch, func, imax, jmax)

    end if

    deallocate( func, dist )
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
    FLOATS, parameter :: QUARTER = 0.25d0


    ! See Cook, Malkus, Pletcher, Concepts and Applications of FEM, p 178
    ! Linear mapping of a rectangular, 3d cell to a flat square (-1 tot 1)
    ! f(xi, eta) = Sum N_i f_i where
    ! N_1 = 1/4(1-xi)(1-eta)   -> (i, j)    = (-1,-1)
    ! N_2 = 1/4(1+xi)(1-eta)   -> (i+1, j)  = ( 1,-1)
    ! N_3 = 1/4(1+xi)(1+eta)   -> (i+1,j+1) = ( 1, 1)
    ! N_4 = 1/4(1-xi)(1+eta)   -> (i, j+1)  = (-1, 1)
    ! These shape functions are only a function of the quadrature point

    allocate(dA(imax,jmax,NPTS))

    do n = 1, NPTS

       omxi = (1.d0-xi(n))
       opxi = (1.d0+xi(n))
       ome = (1.d0-eta(n))
       ope = (1.d0+eta(n))

       N1(n) = QUARTER * omxi * ome
       N2(n) = QUARTER * opxi * ome
       N3(n) = QUARTER * opxi * ope
       N4(n) = QUARTER * omxi * ope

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

             N1_xi = -QUARTER * ome
             N2_xi =  QUARTER * ome
             N3_xi =  QUARTER * ope
             N4_xi = -QUARTER * ope

             N1_eta = -QUARTER * omxi
             N2_eta = -QUARTER * opxi
             N3_eta =  QUARTER * opxi
             N4_eta =  QUARTER * omxi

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

             dA(i,j,n) = sqrt(a1**2 + a2**2 + a3**2)

          end do
       end do
    end do

  end subroutine init_integrate

  subroutine end_integrate()

    deallocate( dA )

  end subroutine end_integrate


  subroutine integrate( imax, jmax, f, ans )
    ! This subroutine calculates the integral of a discrete function by
    ! mapping the domain into a square. The integral of (f dS) over the
    ! 3d surface defined by xyz is calculated. The integral over each 
    ! cell (i,j) to (i+1,j+1) is computed via linear or quadratic variation
    ! within the cell of both the surface and the function.
    
    use mympi

    implicit none

    !  Declaration of subroutine arguments
    integer, intent(IN) :: imax, jmax
    CMPLX, intent(OUT) :: ans
    CMPLX, dimension(imax,jmax), intent(IN) :: f

    !  Declaration of local variables
    integer :: i, j, n

    if ( imax + jmax .le. 1 ) then
        write (*, *) 'Error: Number of discrete points cannot be one.  ', &
            'Abort program.'
       call mpi_abort(121, mpi_comm_world, ierr)
   end if

    ! See Cook, Malkus, Pletcher, Concepts and Applications of FEM, p 178
    ! Linear mapping of a rectangular, 3d cell to a flat square (-1 tot 1)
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

    ans = ZERO
    do j = 1, jmax - 1
      do i = 1, imax -1
          do n = 1, NPTS

             ans = ans + (N1(n) * f(i,j) + N2(n) * f(i+1,j) &
                  + N3(n) * f(i+1,j+1) &
                  + N4(n) * f(i,j+1)) * dA(i,j,n) * wt(n)

          end do
       end do
    end do

    return
  end subroutine integrate


  subroutine dump_source(npatch, func, imax, jmax)

    integer npatch, imax, jmax
    !  FLOATS, dimension(:,:,:) :: xyz
    CMPLX, dimension(:,:) :: func
    character(89) :: id, file_name

    write(id, '(I5.5)') npatch
    id = adjustl(id)
    file_name = "source_" // id(1:len_trim(id)) // ".g"

    open(UNIT=89, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

    write(89) imax, jmax, 1

    write(89) ((real(x(i,j)), i=1,imax), j=1,jmax), &
         ((real(y(i,j)), i=1,imax), j=1,jmax), &
         ((real(z(i,j)), i=1,imax), j=1,jmax)

    close(89)


    file_name = "source_" // id(1:len_trim(id)) // ".f"

    open(UNIT=89, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

    write(89) imax, jmax, 1, 3
    write(89) ((abs(func(i,j)), i=1,imax), j=1,jmax), &
         ((real(func(i,j)), i=1,imax), j=1,jmax), &
         ((imag(func(i,j)), i=1,imax), j=1,jmax)
    close(89)

  end subroutine dump_source


end module solver



FLOATS function hypot(x, y)
  ! This function calculates sqrt(x^2 + y^2) with minimal under/overflows

  implicit none

  FLOATS x, y

  FLOATS a, b
  FLOATS, parameter :: UNITY = 1.d0

  a = x * x
  b = y * y
  if( abs(a) < 1.d-13 ) then
     hypot = abs(y)
  else if( a >= b ) then
     hypot = abs(x) * sqrt( UNITY + b/a )
  else
     hypot = abs(y) * sqrt( UNITY + a/b )
  endif

  return
end function hypot

