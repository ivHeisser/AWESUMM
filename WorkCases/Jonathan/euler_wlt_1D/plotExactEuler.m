function output = plotExactEuler(ieq,t, n)
% ieq is which variable to plot
% t is what output time to plot
% n is the number of grid points used in the solution

xmin=-1;
xmax=1;
dx=(xmax-xmin)/n;
x=xmin:dx:xmax;

if (t == 0) 
    t=.00001;
end
p4 = 1;
p1 = .1;
rho4 = 1;
rho1 = .125;
u4=0;
u1=0;
gamma=1.4;
a4=sqrt(gamma*p4/rho4)
a1=sqrt(gamma*p1/rho1)
ratio = 3.0313 %p2/p1
p2=ratio*p1;
S = u1+a1*sqrt((gamma+1)/(2*gamma)*(ratio-1)+1);
u2=u1+a1/gamma*(ratio-1)/sqrt((gamma+1)/(2*gamma)*(ratio-1)+1);
u3=u2;
a3=a4*(p2/p4)^((gamma-1)/(2*gamma))

for k=1:length(x)
  if(x(k)/t < u4-a4)
     rho(k)=rho4;
     Ux(k)=u4;
     p(k)=p4;
  elseif(x(k)/t >(u4-a4) & x(k)/t < (u3-a3))
     rho(k)=rho4*(2/(gamma+1)+(gamma-1)/(gamma+1)/a4*(u4-x(k)/t))^(2/(gamma-1));
     Ux(k)=2/(gamma+1)*(x(k)/t+(gamma-1)/2*u4+a4);
     p(k)=p4*( (Ux(k)-x(k)/t)/a4 )^(2.0*gamma/(gamma-1.0));
  elseif(x(k)/t > u2 & x(k)/t<S)
     rho(k)=rho1*(ratio+(gamma-1)/(gamma+1))/((gamma-1)/(gamma+1)*ratio+1);
     Ux(k)=u2;
     p(k)=p2;
  elseif(x(k)/t >(u3-a3) & x(k)/t < u2)
     rho(k)=rho4*(p2/p4)^(1/gamma);
     Ux(k)=u2;
     p(k)=p2;
  else
     rho(k)=rho1;
     Ux(k)=u1;
     p(k)=p1;
  end
end

    Energy = p./(gamma-1) + 0.5.*rho.*Ux.^2;

    hold on
if (ieq==1)
    plot(x,rho,'-b')
     title('Density \rho')
elseif (ieq==2)
     plot(x,rho.*Ux,'-b')
     title('X-Momentum')
elseif (ieq==3)
     plot(x,Energy,'-b')
     title('Total Energy')
elseif (ieq==4)
     plot(x,p,'-b')
     title('Pressure')
elseif (ieq==5)
     plot(x,Ux,'-b')
     title('Velocity u')
end
    hold off
    shg
 
