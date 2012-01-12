module solver

  ! Spline is cublic splines for integration - it is slower and rarely
  ! yields a solution that is any better than that from trapezoidal rule
  !  use spline
  

  integer nobservers             ! Number of observers to calculate
  integer nmodes                 ! max # of modes available * 2
  integer freq_min               ! index of the min harmonic to calculate
  integer freq_max               ! index of the max harmonic to calculate

  ! press is nsamples x nobservers 
  FLOATS, dimension(:,:), allocatable :: press

  ! The x and y locations of the observers xyp(2,nobservers)
  ! where xyp(1,:) is x and xyp(2,:) is y
  FLOATS, dimension(:,:), allocatable :: xyp

  save

contains

  subroutine init_solver()
    use patches
    
    implicit none

    integer obs, n

    ! Read from the file observers.in
    ! format is the 
    ! LINE 1: number of observers
    ! LINE ?: x, y
    open(UNIT=81, FILE = "observers.in", STATUS = 'UNKNOWN', form="FORMATTED")

    ! read the number of points

    read(81,*) obs

    if( obs .ne. nobservers ) then
       nobservers = min(obs, nobservers)
       write(*,*) 'Inconsistent # of observers in observers.in ', &
            '- Using smaller # ', nobservers
    end if

    ! Allocate storage

    allocate( press(nsamples, nobservers) )
    allocate( xyp(2, nobservers) )

    ! Read in the observer locations

    do obs = 1, nobservers
       read(81, *) xyp(1, obs), xyp(2, obs)

       ! Zero all elements of press
       do n = 1, nsamples
          press(n, obs) = ZERO
       end do

    end do

    close(81)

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
    use patches

    implicit none

    integer npatch

    if( solid_surface ) then

       call process_solid(npatch)

    else

       call process_penetrable(npatch)

    end if
    
  end subroutine process


  subroutine process_penetrable(npatch)
    use patches, flow_vars=>q

    implicit none

    integer npatch, i, n, obs
    FLOATS omega, wr, r, hypot, beta2, Mach
    CMPLX f1, f2, q, pc
    CMPLX g, dg1, dg2
    CMPLX, parameter :: II = (0.d0, 1.d0)
    CMPLX, dimension(:), allocatable :: func

    ! Variables
    ! npatch = number of the patch (1 to npatches)
    ! i = point number (1 to npoints)
    ! n = mode number * 2
    ! obs = observer number (1 to nobs)
    ! omega = frequency = domega * mode #
    ! r = radius = sqrt( (x-xo)^2 + (y-yo)^2)
    ! wr = omega * r
    ! Mach = mach number of the mean flow
    ! beta2 = 1 - Mach^2 -> square of the Prandtl-Glauert Factor
    ! f1,f2 = complex versions of fx and fy
    ! q = complex version of thick
    ! pc = complex contribution to p for the given patch
    ! g = green function
    ! dg1, dg2 = derivative of green function in the 1=x and 2=y direction
    ! func = the integrand (as a function of distance along the curve)
    

    Mach = hypot(U1, U2)
    beta2 = UNITY - Mach*Mach

    call assign_pointers( npatch )
    allocate( func(npoints) )
    
    ! Loop over the number of observers
    do obs = 1, nobservers

       ! Loop over the fourier modes
       do n = freq_min, freq_max, 2
             
          omega = domega * dble(n/2)
          
          ! The fx, fy, and thick data have been run through an fft that
          ! puts the real avg of the sequence in 1 and then the
          ! real and complex components for each frequency. i.e.
          ! fx(2,i) + I fx(3,i) = fundamental fourier coeff
          ! fx(4,i) + I fx(5,i) = 1st harmonic fourier coeff
          
          ! Evaluate the integrand (func) for all points
          do i = 1, npoints

             f1 = cmplx(fx(n,i), fx(n+1,i))
             f2 = cmplx(fy(n,i), fy(n+1,i))
             q = cmplx(thick(n,i), thick(n+1,i))
             
             call green( xyp(1,obs), xyp(2,obs), x(i), y(i), omega, &
                  Mach, U1, U2, g, dg1, dg2 )
             
             
             func(i) = - f1 * dg1 - f2 * dg2 - II * omega * q * g
             
          end do
          
          call traped( npoints, s, func, pc)

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + real( pc )
          press(n+1, obs) = press(n+1, obs) + aimag( pc )

       end do
    end do
    deallocate( func )

  end subroutine process_penetrable



  subroutine process_solid(npatch)
    use patches, flow_vars=>q

    implicit none

    integer npatch, i, n, obs
    FLOATS omega, wr, r, hypot, beta2, Mach
    CMPLX f1, f2, q, pc
    CMPLX g, dg1, dg2
    CMPLX, parameter :: II = (0.d0, 1.d0)
    CMPLX, dimension(:), allocatable :: func

    ! Variables
    ! npatch = number of the patch (1 to npatches)
    ! i = point number (1 to npoints)
    ! n = mode number * 2
    ! obs = observer number (1 to nobs)
    ! omega = frequency = domega * mode #
    ! r = radius = sqrt( (x-xo)^2 + (y-yo)^2)
    ! wr = omega * r
    ! Mach = mach number of the mean flow
    ! beta2 = 1 - Mach^2 -> square of the Prandtl-Glauert Factor
    ! f1,f2 = complex versions of fx and fy
    ! q = complex version of thick
    ! pc = complex contribution to p for the given patch
    ! g = green function
    ! dg1, dg2 = derivative of green function in the 1=x and 2=y direction
    ! func = the integrand (as a function of distance along the curve)
    

    Mach = hypot(U1, U2)
    beta2 = UNITY - Mach*Mach

    call assign_pointers( npatch )
    allocate( func(npoints) )
    
    ! Loop over the number of observers
    do obs = 1, nobservers

       ! Loop over the fourier modes
       do n = freq_min, freq_max, 2
             
          omega = domega * dble(n/2)

          ! The fx, fy, and thick data have been run through an fft that
          ! puts the real avg of the sequence in 1 and then the
          ! real and complex components for each frequency. i.e.
          ! fx(2,i) + I fx(3,i) = fundamental fourier coeff
          ! fx(4,i) + I fx(5,i) = 1st harmonic fourier coeff
          
          ! Evaluate the integrand (func) for all points
          do i = 1, npoints
             f1 = cmplx(f(n,i), f(n+1,i)) * normal_x(i)
             f2 = cmplx(f(n,i), f(n+1,i)) * normal_y(i)
             q = ZERO
             
             call green( xyp(1,obs), xyp(2,obs), x(i), y(i), omega, &
                  Mach, U1, U2, g, dg1, dg2 )
             
             
             func(i) = - f1 * dg1 - f2 * dg2 - II * omega * q * g

          end do

          call traped( npoints, s, func, pc)

          ! Add the contribution in for this patch

          press(n, obs) = press(n, obs) + real( pc )
          press(n+1, obs) = press(n+1, obs) + aimag( pc )

       end do
    end do
    deallocate( func )

  end subroutine process_solid



  subroutine cleanup_solver( )

    implicit none

    deallocate( press )
    deallocate( xyp )

  end subroutine cleanup_solver


  subroutine traped( nmax, x, func, area )
    !  This subroutine calculates the integral of a discrete function using
    !  the Repeated Trapezoidal Rule.

    implicit none

    !  Declaration of subroutine arguments
    integer, intent(IN) :: nmax
    CMPLX, intent(OUT) :: area
    FLOATS, dimension(nmax), intent(IN) :: x
    CMPLX, dimension(nmax), intent(IN) :: func
    FLOATS, parameter :: ZERO = 0.d0
    FLOATS, parameter :: HALF = 0.5d0

    !  Declaration of local variables
    integer :: npanel, n
    FLOATS :: dx

    !  Initialize variables
    npanel = nmax - 1

    if ( nmax == 1 ) then
       write (*, *) 'Error: Number of discrete points cannot be one.  ', &
            'Abort program.'
       stop 1
    end if

    !  Calculate the integral using the Repeated Trapezoidal Rule
    area = ZERO
    do n = 1, npanel
       dx = x(n + 1) - x(n)
       area = area + HALF * dx * (func(n + 1) + func(n))
    end do

    return
  end subroutine traped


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
