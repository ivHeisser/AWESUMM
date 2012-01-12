module integrate

contains

  SUBROUTINE trapzd(func,a,b,s,n,npts)

    implicit none

    INTEGER n
    FLOATS a,b,func
    CMPLX func(npts), s
    INTEGER it,j
    integer delta_index, remainder, index
    FLOATS tnm
    CMPLX sum
    if (n.eq.1) then
       s=0.5d0*(b-a)*(func(1)+func(npts))
    else
       it=2**(n-2)
       tnm=it
       delta_index=(npts-1)/it
       remainder = mod(n-1, it)
       x=a+0.5d0*del
       sum=0.
       do j=1,it
          sum=sum+func(x)
          x=x+del
       end do
       s=0.5d0*(s+(b-a)*sum/tnm)
    endif
    return
  END SUBROUTINE trapzd

  SUBROUTINE qromb(func,a,b,ss,npts)
    implicit none


    INTEGER JMAX,JMAXP,K,KM
    FLOATS a,b,EPS
    CMPLX func(npts), ss
    PARAMETER (EPS=1.e-6, JMAX=20, JMAXP=JMAX+1, K=5, KM=K-1)
    INTEGER j
    FLOATS dss,h(JMAXP),s(JMAXP)
    h(1)=1.d0
    do j=1,JMAX
       call trapzd(func,a,b,s(j),j)
       if (j.ge.K) then
          call polint(h(j-KM),s(j-KM),K,0.,ss,dss)
          if (abs(dss).le.EPS*abs(ss)) return
       endif
       s(j+1)=s(j)
       h(j+1)=0.25d0*h(j)
    end do
  END SUBROUTINE qromb

  SUBROUTINE polint(xa,ya,n,x,y,dy)
    implicit none

    INTEGER n,NMAX
    FLOATS x,xa(n)
    CMPLX dy,y,ya(n)
    PARAMETER (NMAX=10)
    INTEGER i,m,ns
    FLOATS den,dif,dift,ho,hp
    CMPLX w,c(NMAX),d(NMAX)
    ns=1
    dif=abs(x-xa(1))
    do i=1,n
       dift=abs(x-xa(i))
       if (dift.lt.dif) then
          ns=i
          dif=dift
       endif
       c(i)=ya(i)
       d(i)=ya(i)
    end do
    y=ya(ns)
    ns=ns-1
    do m=1,n-1
       do i=1,n-m
          ho=xa(i)-x
          hp=xa(i+m)-x
          w=c(i+1)-d(i)
          den=ho-hp
          if(den.eq.0.) stop
          den=w/den
          d(i)=hp*den
          c(i)=ho*den
       end do
       if (2*ns.lt.n-m)then
          dy=c(ns+1)
       else
          dy=d(ns)
          ns=ns-1
       endif
       y=y+dy
    end do
    return
  END SUBROUTINE polint

  subroutine traped( nmax, x, func, area )
    !  This subroutine calculates the integral of a discrete function using
    !  the Repeated Trapezoidal Rule.

    implicit none

    !  Declaration of subroutine arguments
    integer, intent(IN) :: nmax
    FLOATS, intent(OUT) :: area
    FLOATS, dimension(nmax), intent(IN) :: x
    CMPLX, dimension(nmax), intent(IN) :: func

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
    area = 0.0d0
    do n = 1, npanel
       dx = x(n + 1) - x(n)
       area = area + 0.5d0 * dx * (func(n + 1) + func(n))
    end do

    return
  end subroutine traped


end module integrate
