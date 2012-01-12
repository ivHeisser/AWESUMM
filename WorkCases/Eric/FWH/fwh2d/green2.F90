! This allows U1 and U2 to be nonzero

subroutine green(x, y, xi, eta, omega, Mach, U1, U2, g, dg1, dg2)

  implicit none

  FLOATS x, y, xi, eta, Mach, U1, U2
  FLOATS r, omega, wr, beta, beta2, d1, d2, a1, a2, hypot, c, s
  CMPLX num, h0, h1, g, dg1, dg2, adg1, adg2
  CMPLX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: ZERO = 0.d0
  FLOATS, parameter :: UNITY = 1.d0
  FLOATS, parameter :: QUARTER = 0.25d0

  beta2 = UNITY - Mach*Mach
  beta = sqrt(beta2)

  a1 = x - xi
  a2 = y - eta
  
  ! d1 = (x-xi) * cos(theta) + (y-eta) * sin(theta)
  ! d2 = (x-xi) * sin(theta) - (y-eta) * cos(theta)
  ! where tan(theta) = U2/U1 so cos => U/sqrt(U1^2+U2^2) = U1/M, etc

  If( Mach > 0.d0 ) then
     c = U1 / Mach
     s = U2 / Mach
  else
     c = UNITY
     s = ZERO
  end if

  d1 = a1 * c + a2 * s
  d2 = - a1 * s + a2 * c

  r = sqrt(d1*d1 + beta2 * d2*d2)
 
  wr = omega * r / beta2
  
  if( abs(r) < 1.d-6 ) then   
     h0 = ZERO
     h1 = ZERO
  else
     call hankels0(wr, h0)
     call hankels1(wr, h1)
  end if

  num = QUARTER * II / beta &
       * exp(II * omega * Mach/beta2 * d1)

  g = num * h0


  ! Derivative of G wrt d1

  adg1 = num / beta2 * omega &
          * (-II * Mach * h0 + d1 * h1 / r) 

  ! Derivative of G wrt d2

  adg2 = num * omega * d2 * h1 / r

  ! Derivative of G wrt x1 (or x)

  dg1 = adg1 * c - adg2 * s

  ! Derivative of G wrt x2 (or y)

  dg2 = adg1 * s + adg2 * c 

end subroutine green
