! THIS ASSUMES THAT U2=0

subroutine green(x, y, xi, eta, omega, Mach, U1, U2, g, dg1, dg2)

  implicit none

  FLOATS x, y, xi, eta, Mach, U1, U2
  FLOATS r, omega, wr, beta, beta2, d1, d2
  CMPLX num, h0, h1, g, dg1, dg2
  CMPLX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: ZERO = 0.d0
  FLOATS, parameter :: UNITY = 1.d0
  FLOATS, parameter :: QUARTER = 0.25d0

  beta2 = UNITY - Mach*Mach
  beta = sqrt(beta2)

  d1 = x - xi
  d2 = y - eta
  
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

  dg1 = num / beta2 * omega &
          * (-II * Mach * h0 + d1 * h1 / r) 

  dg2 = num * omega * d2 * h1 / r

end subroutine green
