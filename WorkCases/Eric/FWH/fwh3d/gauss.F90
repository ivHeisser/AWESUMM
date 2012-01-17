subroutine get_weights(xi, eta, w, n, nx)
  implicit none
  !all real(16) -> real(8)
  integer, intent(IN) :: n, nx
  real(8), dimension(n), intent(OUT) :: xi, eta, w
  
  integer i, j, k
  real(8), dimension(nx) :: weightx, xx
  real(8) x1, x2

  ! Integration over a rectangle, so weights and sampling points are the same
  ! in x and y

  x1 = -1.d0
  x2 = 1.d0

  call gauleg(x1, x2, xx, weightx, nx);

  k = 1
  do i = 1, nx
     do j = 1, nx

        xi(k) = xx(i)
        eta(k) = xx(j)
        w(k) = weightx(i) * weightx(j)

        k = k + 1

     end do
  end do

end subroutine get_weights

SUBROUTINE gauleg(x1,x2,x,w,n)
  INTEGER, intent(IN):: n
  real(8), intent(INOUT) :: x1, x2 
  real(8), dimension(n), intent(OUT) :: x, w
  real(8) EPS, PI
  PARAMETER (EPS=3.d-22)
  PARAMETER (PI=3.1415926535897932384626433832795d0)
  INTEGER i,j,m
  real(8) p1,p2,p3,pp,xl,xm,z,z1

  m=(n+1)/2
  xm=0.5d0*(x2+x1)
  xl=0.5d0*(x2-x1)
  do i=1,m
     z=cos(PI*(i-.25d0)/(n+.5d0))
1    continue
     p1=1.d0
     p2=0.d0
     do j=1,n
        p3=p2
        p2=p1
        p1=((2.d0*j-1.d0)*z*p2-(j-1.d0)*p3)/j
     end do
     pp=n*(z*p1-p2)/(z*z-1.d0)
     z1=z
     z=z1-p1/pp
     if(abs(z-z1).gt.EPS)goto 1
     x(i)=xm-xl*z
     x(n+1-i)=xm+xl*z
     w(i)=2.d0*xl/((1.d0-z*z)*pp*pp)
     w(n+1-i)=w(i)
  end do

  return
END SUBROUTINE gauleg
