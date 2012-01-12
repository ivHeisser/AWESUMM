! THIS ASSUMES THAT U2=U3=0
! Observer is x,y,z and source is xi, eta, zeta
subroutine green(x, y, z, xi, eta, zeta, omega, Mach, &
     g, dg1, dg2, dg3, beta, beta2, ca, sa, cp, sp)

  implicit none

  FLOATS, intent(IN) :: x, y, z, xi, eta, zeta, Mach
  FLOATS, intent(IN) :: beta, beta2, ca, sa, cp, sp
  CMPLX, intent(INOUT) ::  g, dg1, dg2, dg3
  FLOATS r, r2, omega, wob, d1, d2, d3
  CMPLX num
  CMPLX, parameter :: II = (0.d0, 1.d0)
  real(8), parameter :: Pi = 3.1415926535897932384626433832795d0


  if( (abs(sa) + abs(sp)) > 1.d-4 ) then
     write(*,*) 'Invalid Green function for arbitrary flow '
  end if

  d1 = x - xi
  d2 = y - eta
  d3 = z - zeta
  
  r2 = d1*d1 + beta2 * (d2*d2 + d3*d3)
  r = sqrt(r2)
 
  wob = omega / beta2

  if( r < 1.d-6 ) then
     r2 = 1.d-6
     r = 1.d-6
  end if


  g = -0.25d0 / (Pi * r) &
       * exp(-II * wob * (r - Mach * d1))

  num = (II * wob * r + 1.d0)

  dg1 = g * (num * d1/r2 - II * wob * Mach)

  dg2 = g * (num * d2/r2 * beta2)

  dg3 = g * (num * d3/r2 * beta2)


end subroutine green



subroutine greenr(omega, Mach, &
     g, dg1, dg2, dg3, beta, beta2, d1, d2, d3, r, r2, ca, sa, cp, sp)

  implicit none

  FLOATS, intent(IN) :: Mach, d1, d2, d3
  FLOATS, intent(IN) :: beta, beta2, r, r2, ca, sa, cp, sp
  CMPLX, intent(INOUT) ::  g, dg1, dg2, dg3
  FLOATS omega, wob
  CMPLX num
  CMPLX, parameter :: II = (0.d0, 1.d0)
  real(8), parameter :: Pi = 3.1415926535897932384626433832795d0


  if( (abs(sa) + abs(sp)) > 1.d-4 ) then
     write(*,*) 'Invalid Green function for arbitrary flow '
  end if

  wob = omega / beta2

  g = -0.25d0 / (Pi * r) &
       * exp(-II * wob * (r - Mach * d1))

  num = (II * wob * r + 1.d0)

  dg1 = g * (num * d1/r2 - II * wob * Mach)

  dg2 = g * (num * d2/r2 * beta2)

  dg3 = g * (num * d3/r2 * beta2)


end subroutine greenr
