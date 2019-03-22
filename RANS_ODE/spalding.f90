module spalding
  use precision
  implicit none
  REAL (pr), PARAMETER :: kappa = 0.41_pr
  REAL (pr), PARAMETER :: b = 5.1_pr
  REAL (pr), PARAMETER :: u_plus_mx = 17.0_pr !18.0_pr   !This value is a initial guess. Ideal value should give desired bulk mass flow
  REAL (pr) :: a = kappa*b

contains

  SUBROUTINE newton_iteration(x, y, f, df, Re_tau_init)
    use precision
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: y
    REAL (pr) :: Re_tau_init
    REAL (pr) :: x, xn, tol, floor, pi, g, yn
    INTEGER :: maxit, i
    INTERFACE 
      FUNCTION f(x)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, f
      END FUNCTION f

      FUNCTION df(x)
        USE precision
        IMPLICIT NONE
        REAL (pr) :: x, df
      END FUNCTION df
    END INTERFACE

    tol = 1.0e-07_pr
    floor = 1.0e-13_pr
    maxit = 1000

    !coles's law
    pi = (kappa/2.0_pr)*(u_plus_mx - 1.0_pr/kappa*(log(Re_tau_init)+a))
    g = (1.0_pr+6.0_pr*pi)*(y/Re_tau_init)**2 - (1.0_pr+4.0_pr*pi)*(y/Re_tau_init)**3
    yn = y * exp(g) ! y^+ * exp(g) = f(u^+)

    DO i = 1, maxit
       IF (abs(df(x)) .LE. floor) STOP
       xn = x - (f(x)-yn)/df(x)
       IF ( abs(x-xn) .LE. tol*abs(xn) ) EXIT
       x = xn
    END DO
       
  END SUBROUTINE newton_iteration

  FUNCTION func(x)
    use precision
    IMPLICIT NONE
    REAL (pr) :: x, func

    !spalding's law
    func = x + exp(-a)*(exp(kappa*x) - 1.0_pr - kappa*x - (kappa*x)**2/(2.0_pr*1.0_pr) - (kappa*x)**3/(3.0_pr*2.0_pr*1.0_pr) - (kappa*x)**4/(4.0_pr*3.0_pr*2.0_pr*1.0_pr))

  END FUNCTION func

  FUNCTION dfunc(x)
    use precision
    IMPLICIT NONE
    REAL (pr) :: x, dfunc

    dfunc = 1.0_pr + exp(-a)*(exp(kappa*x)*kappa - kappa - 2.0_pr*x*kappa**2/(2.0_pr*1.0_pr) - 3.0_pr*x**2*kappa**3/(3.0_pr*2.0_pr*1.0_pr) - 4.0_pr*x**3*kappa**4/(4.0_pr*3.0_pr*2.0_pr*1.0_pr))

  END FUNCTION dfunc

end module spalding
