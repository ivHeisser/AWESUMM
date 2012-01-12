module solver

  use patches

  integer nobservers             ! Number of observers to calculate
  integer nmodes                 ! max # of modes available * 2
  integer freq_min               ! index of the min harmonic to calculate
  integer freq_max               ! index of the max harmonic to calculate

  ! press is nsamples x nobservers 
  FLOATS, dimension(:,:), allocatable :: press

  ! The x and y locations of the observers xyp(2,nobservers)
  ! where xyp(1,:) is x and xyp(2,:) is y and xyp(3,:) is z
  FLOATS, dimension(:,:), allocatable :: xyp

  ! Number of Gaussian quadrature points in each direction
  integer, parameter :: NX = 3

  ! Total number of Gaussian quadrature points
  integer, parameter :: NPTS = NX * NX

  ! Gaussian quadrature points and weights
  real(8), dimension(NPTS) :: xi, eta, wt

  ! Shape functions describing the variation within each cell
  real(8), dimension(NPTS) :: N1, N2, N3, N4, N5, N6, N7, N8, N9

  ! Differential area at each quadrature point
  FLOATS, dimension(:,:,:), allocatable :: dA ! dA(imax, jmax, NPTS)

  save

contains

  subroutine init_solver()
    
    implicit none

    integer obs, n

    ! Read from the file observers3d.in
    ! format is the 
    ! LINE 1: number of observers
    ! LINE ?: x, y, z
    open(UNIT=81, FILE = "observers3d.in", STATUS = 'UNKNOWN', form="FORMATTED")

    ! read the number of points

    read(81,*) obs

    if( obs .ne. nobservers ) then
       write(*,*) 'Inconsistent # of observers in observers3d.in ', &
            '- Using smaller # ', obs, nobservers
       nobservers = min(obs, nobservers)
    end if

    ! Allocate storage

    allocate( press(nsamples, nobservers) )
    allocate( xyp(3, nobservers) )

    ! Read in the observer locations

    do obs = 1, nobservers
       read(81, *) xyp(1, obs), xyp(2, obs), xyp(3, obs)

       ! Zero all elements of press
       do n = 1, nsamples
	  press(n, obs) = 0.d0
       end do

    end do

    close(81)

    ! Set up the gaussian quadrature weights/points

    call get_weights(xi, eta, wt, NPTS, NX)

  end subroutine init_solver



  ! Process -> Calculate the signals at each of the observers. Everything
  ! is done in the frequency domain. The source terms fx, fy, and thick
  ! should already be loaded with values from patches. They are allocated as
  ! (nsamples, npoints). fx(1,:) is the zero mode, and the COMPLEX nth mode is
  ! fx(n,:) + I fx(n+1,:).
  ! freq_min and freq_max specify the range of frequencies to be calculated,
  ! in terms of double the mode number
  ! The function green is called to get the correct Green function.

  subroutine process(npatch)
    implicit none

    integer npatch, i, j, n, obs
    FLOATS omega, wr, r, hypot
    COMPLEX f1, f2, f3, q, pc
    COMPLEX g, dg1, dg2, dg3
    COMPLEX, parameter :: II = (0.d0, 1.d0)
    COMPLEX, dimension(:,:), allocatable :: func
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

    call init_integrate()

    call assign_pointers( npatch )
    allocate( func(imax, jmax) )
    allocate( dist(imax, jmax,5) )

    ! Loop over the number of observers
    do obs = 1, nobservers

       ! Since geometric distances don't change with frequency, calculate
       ! them once and store the info

       do j = 1, jmax
          do i = 1, imax
             a1 = xyp(1,obs) - x(i,j)
             a2 = xyp(2,obs) - y(i,j)
             a3 = xyp(3,obs) - z(i,j)
  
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
                f1 = dcmplx(fx(n,i,j), fx(n+1,i,j))
                f2 = dcmplx(fy(n,i,j), fy(n+1,i,j))
                f3 = dcmplx(fz(n,i,j), fz(n+1,i,j))
                q = dcmplx(thick(n,i,j), thick(n+1,i,j))

                d1 = dist(i,j,1)
                d2 = dist(i,j,2)
                d3 = dist(i,j,3)
                r  = dist(i,j,4)
                r2 = dist(i,j,5)

!!$                call green(xyp(1,obs), xyp(2,obs), xyp(3,obs), &
!!$                     x(i,j), y(i,j), z(i,j), omega, &
!!$                     Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$                     ca, sa, cp, sp)
                call greenr(omega, Mach, g, dg1, dg2, dg3, &
                     beta, beta2, d1, d2, d3, r, r2, ca, sa, cp, sp)


                func(i,j) = - f1 * dg1 - f2 * dg2 - f3 * dg3 &
                     - II * omega * q * g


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

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + real( pc )
          press(n+1, obs) = press(n+1, obs) + aimag( pc )

       end do
    end do
    deallocate( func, dist )
    call end_integrate()

  end subroutine process

  subroutine output()

    implicit none

    integer n, obs
    FLOATS num
    character*60 file_name, id

    ! This writes out the frequency data in an unnormalized format. i.e.
    ! the amplitudes depend on the bandwith.

    num = 1.d0/dble(nsamples)
    do obs = 1, nobservers

       write(id, '(I5)') obs
       id = adjustl(id)
       file_name = "w_" // id(1:len_trim(id)) // ".dat"
       
       open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")
   
       do n = 2, freq_max, 2
          write(80,'(5(E20.12))') n/2.d0 * domega, press(n, obs)*num, &
               press(n+1, obs)*num, &
               num * sqrt(press(n, obs)**2 + press(n+1, obs)**2), &
               atan2(press(n+1,obs), press(n,obs))
       end do
       close(80)

    end do


    ! This writes out the amplitude of the frequency data 
    ! normalized to 1 Hz bandwidths and unnormalized.
    ! Everything is also dimensional on output using c=340.0, L=0.55

!!$    num = 2.d0/dble(nsamples) * dt / 618.18d0
!!$    do obs = 1, nobservers
!!$
!!$       write(id, '(I5)') obs
!!$       id = adjustl(id)
!!$       file_name = "w_" // id(1:len_trim(id)) // ".dat"
!!$       
!!$       open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")
!!$   
!!$       do n = 2, freq_max, 2
!!$          write(80,'(6(E20.12))') (n/2.d0 * domega) * 618.18d0 / (2.d0 * PI), &
!!$               sqrt(num * (press(n, obs)**2 + press(n+1, obs)**2)) &
!!$               * (340.d0**2 * 1.19d0), &
!!$               sqrt(press(n, obs)**2 + press(n+1, obs)**2) / dble(nsamples)
!!$       end do
!!$       close(80)
!!$
!!$    end do


    ! This writes out the time vs p files

    num = 1.d0/dble(nsamples)
    do obs = 1, nobservers

       ! Take the inverse fft to get back to the time domain
       call rfftb(nsamples, press(1, obs), fftcoeff)

       write(id, '(I5)') obs
       id = adjustl(id)
       file_name = "t_" // id(1:len_trim(id)) // ".dat"
       
       open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")
   
       do n = 1, nsamples
          write(80,'(2(E20.12))') (n-1.d0) * dt, press(n, obs) * num
       end do
       close(80)

    end do


  end subroutine output

  subroutine cleanup_solver( )

    implicit none

    deallocate( press )
    deallocate( xyp )

  end subroutine cleanup_solver


  subroutine init_integrate()

    ! Set up some of the interpolation functions used in the 
    ! integration that are used repeatedly.

    implicit none

    integer n, i, j
    FLOATS a1, a2, a3
    FLOATS x_xi, y_xi, z_xi, x_eta, y_eta, z_eta
    FLOATS N1_xi, N2_xi, N3_xi, N4_xi, N5_xi, N6_xi, N7_xi, N8_xi, N9_xi
    FLOATS N1_eta, N2_eta, N3_eta, N4_eta, N5_eta, N6_eta, N7_eta, N8_eta
    FLOATS N9_eta
    FLOATS omxi, opxi, ome, ope
    FLOATS omxi2, opxi2, ome2, ope2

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

       omxi2 = (1.d0-xi(n)*xi(n))
       opxi2 = (1.d0+xi(n)*xi(n))
       ome2 = (1.d0-eta(n)*eta(n))
       ope2 = (1.d0+eta(n)*eta(n))

       N9(n) = omxi2 * ome2

       N5(n) = 0.5d0 * (omxi2 * ome  - N9(n))
       N6(n) = 0.5d0 * (opxi  * ome2 - N9(n))
       N7(n) = 0.5d0 * (omxi2 * ope  - N9(n))
       N8(n) = 0.5d0 * (omxi  * ome2 - N9(n))

       N1(n) = 0.25d0 * (omxi * ome - N9(n)) - 0.5d0 * (N5(n) + N8(n))
       N2(n) = 0.25d0 * (opxi * ome - N9(n)) - 0.5d0 * (N5(n) + N6(n))
       N3(n) = 0.25d0 * (opxi * ope - N9(n)) - 0.5d0 * (N6(n) + N7(n))
       N4(n) = 0.25d0 * (omxi * ope - N9(n)) - 0.5d0 * (N7(n) + N8(n))

    end do
            
    ! The functional variations of the surface definition 
    ! [x(xi,eta), y(xi,eta), z(xi,eta)] is determined using these
    ! shape functions. An elemental surface area over which the integration
    ! is performed is determined via 
    ! dA = |{dx/dxi,dy/dxi,dz/dxi} x {dx/deta,dy/deta,dz/deta}| dxi deta
    ! dA is a function of the cell (i,j) and the quadature point (n)

    do j = 1, jmax - 1, 2
       do i = 1, imax - 1, 2
          do n = 1, NPTS

             omxi = (1.d0-xi(n))
             opxi = (1.d0+xi(n))
             ome = (1.d0-eta(n))
             ope = (1.d0+eta(n))

             omxi2 = (1.d0-xi(n)*xi(n))
             opxi2 = (1.d0+xi(n)*xi(n))
             ome2 = (1.d0-eta(n)*eta(n))
             ope2 = (1.d0+eta(n)*eta(n))

             N9_xi  = -2.d0 * xi(n) * ome2
             N9_eta = -2.d0 * eta(n) * omxi2
             
             N8_xi = -0.5d0 * ome2 - 0.5d0 * N9_xi
             N7_xi = -xi(n) * ope  - 0.5d0 * N9_xi
             N6_xi =  0.5d0 * ome2 - 0.5d0 * N9_xi
             N5_xi = -xi(n) * ome  - 0.5d0 * N9_xi

             N8_eta = -eta(n) * omxi  - 0.5d0 * N9_eta
             N7_eta =  0.5d0  * omxi2 - 0.5d0 * N9_eta
             N6_eta = -eta(n) * opxi  - 0.5d0 * N9_eta
             N5_eta = -0.5d0  * omxi2 - 0.5d0 * N9_eta


             N1_xi = -0.25d0 * ome - 0.25d0*N9_xi - 0.5d0 * (N5_xi + N8_xi)
             N2_xi =  0.25d0 * ome - 0.25d0*N9_xi - 0.5d0 * (N5_xi + N6_xi)
             N3_xi =  0.25d0 * ope - 0.25d0*N9_xi - 0.5d0 * (N6_xi + N7_xi)
             N4_xi = -0.25d0 * ope - 0.25d0*N9_xi - 0.5d0 * (N7_xi + N8_xi)

             N1_eta = -0.25d0 * omxi - 0.25d0*N9_eta - 0.5d0 * (N5_eta+N8_eta)
             N2_eta = -0.25d0 * opxi - 0.25d0*N9_eta - 0.5d0 * (N5_eta+N6_eta)
             N3_eta =  0.25d0 * opxi - 0.25d0*N9_eta - 0.5d0 * (N6_eta+N7_eta)
             N4_eta =  0.25d0 * omxi - 0.25d0*N9_eta - 0.5d0 * (N7_eta+N8_eta)

             x_xi = N1_xi * x(i,j) + N2_xi * x(i+2,j) + N3_xi * x(i+2,j+2) &
                  + N4_xi * x(i,j+2) + N5_xi * x(i+1,j) &
                  + N6_xi * x(i+2,j+1) + N7_xi * x(i+1,j+2) &
                  + N8_xi * x(i,j+1) + N9_xi * x(i+1,j+1)

             y_xi = N1_xi * y(i,j) + N2_xi * y(i+2,j) + N3_xi * y(i+2,j+2) &
                  + N4_xi * y(i,j+2) + N5_xi * y(i+1,j) &
                  + N6_xi * y(i+2,j+1) + N7_xi * y(i+1,j+2) &
                  + N8_xi * y(i,j+1) + N9_xi * y(i+1,j+1)

             z_xi = N1_xi * z(i,j) + N2_xi * z(i+2,j) + N3_xi * z(i+2,j+2) &
                  + N4_xi * z(i,j+2) + N5_xi * z(i+1,j) &
                  + N6_xi * z(i+2,j+1) + N7_xi * z(i+1,j+2) &
                  + N8_xi * z(i,j+1) + N9_xi * z(i+1,j+1)

             x_eta = N1_eta * x(i,j) + N2_eta * x(i+2,j) &
                  + N3_eta * x(i+2,j+2) &
                  + N4_eta * x(i,j+2) + N5_eta * x(i+1,j) &
                  + N6_eta * x(i+2,j+1) + N7_eta * x(i+1,j+2) &
                  + N8_eta * x(i,j+1) + N9_eta * x(i+1,j+1)

             y_eta = N1_eta * y(i,j) + N2_eta * y(i+2,j) &
                  + N3_eta * y(i+2,j+2) &
                  + N4_eta * y(i,j+2) + N5_eta * y(i+1,j) &
                  + N6_eta * y(i+2,j+1) + N7_eta * y(i+1,j+2) &
                  + N8_eta * y(i,j+1) + N9_eta * y(i+1,j+1)

             z_eta = N1_eta * z(i,j) + N2_eta * z(i+2,j) &
                  + N3_eta * z(i+2,j+2) &
                  + N4_eta * z(i,j+2) + N5_eta * z(i+1,j) &
                  + N6_eta * z(i+2,j+1) + N7_eta * z(i+1,j+2) &
                  + N8_eta * z(i,j+1) + N9_eta * z(i+1,j+1)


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
    
    implicit none

    !  Declaration of subroutine arguments
    integer, intent(IN) :: imax, jmax
    COMPLEX, intent(OUT) :: ans
    COMPLEX, dimension(imax,jmax), intent(IN) :: f

    !  Declaration of local variables
    integer :: i, j, n

    if ( imax + jmax .le. 1 ) then
       write (*, *) 'Error: Number of discrete points cannot be one.  ', &
            'Abort program.'
       stop 1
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

    ans = 0.0d0
    do j = 1, jmax - 1, 2
      do i = 1, imax -1, 2
          do n = 1, NPTS

             ans = ans + (N1(n) * f(i,j) + N2(n) * f(i+2,j) &
                  + N3(n) * f(i+2,j+2) &
                  + N4(n) * f(i,j+2) + N5(n) * f(i+1,j) &
                  + N6(n) * f(i+2,j+1) + N7(n) * f(i+1,j+2) &
                  + N8(n) * f(i,j+1) + N9(n) * f(i+1,j+1)) * dA(i,j,n) * wt(n)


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
