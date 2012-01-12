! Observer is x,y,z and source is xi, eta, zeta
subroutine green(x, y, z, xi, eta, zeta, omega, Mach, &
     g, dg1, dg2, dg3, beta, beta2, ca, sa, cp, sp)

  implicit none

  FLOATS, intent(IN) :: x, y, z, xi, eta, zeta, Mach
  FLOATS, intent(IN) :: beta, beta2
  FLOATS, INTENT(IN) :: ca, sa, cp, sp
  COMPLEX, intent(INOUT) :: g, dg1, dg2, dg3
  COMPLEX :: da1, da2, da3
  FLOATS r, r2, omega, wob, d1, d2, d3, a1, a2, a3
  COMPLEX num
  COMPLEX, parameter :: II = (0.d0, 1.d0)
  real(8), parameter :: Pi = 3.1415926535897932384626433832795d0


  a1 = x - xi
  a2 = y - eta
  a3 = z - zeta
  
  d1 = ca * cp * a1 + sa * a2 + ca * sp * a3
  d2 = -sa * cp * a1 + ca * a2 - sa * sp * a3
  d3 = -sp * a1 + cp * a3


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

  ! Derivatives wrt the flow vector aligned coordinates

  da1 = g * (num * d1/r2 - II * wob * Mach)

  da2 = g * (num * d2/r2 * beta2)

  da3 = g * (num * d3/r2 * beta2)

  ! Derivatives wrt the untransformed variables (x,y,z) using the chain rule

  dg1 = ca * cp * da1 - sa * cp * da2 - sp * da3

  dg2 = sa * da1 + ca * da2

  dg3 = ca * sp * da1 - sa * sp * da2 + cp * da3

end subroutine green



subroutine greenr(omega, Mach, &
     g, dg1, dg2, dg3, beta, beta2, d1, d2, d3, r, r2, ca, sa, cp, sp)

  implicit none

  FLOATS, intent(IN) :: Mach, d1, d2, d3
  FLOATS, intent(IN) :: beta, beta2, r, r2, ca, sa, cp, sp
  COMPLEX, intent(INOUT) :: g, dg1, dg2, dg3
  COMPLEX :: da1, da2, da3
  FLOATS omega, wob, a1, a2, a3
  COMPLEX num
  COMPLEX, parameter :: II = (0.d0, 1.d0)
  real(8), parameter :: Pi = 3.1415926535897932384626433832795d0


  wob = omega / beta2

  g = -0.25d0 / (Pi * r) &
       * exp(-II * wob * (r - Mach * d1))

  num = (II * wob * r + 1.d0)


  ! Derivatives wrt the flow vector aligned coordinates

  da1 = g * (num * d1/r2 - II * wob * Mach)

  da2 = g * (num * d2/r2 * beta2)

  da3 = g * (num * d3/r2 * beta2)


  ! Derivatives wrt the untransformed variables (x,y,z) using the chain rule

  dg1 = ca * cp * da1 - sa * cp * da2 - sp * da3

  dg2 = sa * da1 + ca * da2

  dg3 = ca * sp * da1 - sa * sp * da2 + cp * da3

end subroutine greenr
