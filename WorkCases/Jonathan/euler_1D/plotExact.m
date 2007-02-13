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
gama=1.4;
a4=sqrt(gama*p4/rho4)
a1=sqrt(gama*p1/rho1)
ratio = 3.0313 %p2/p1
p2=ratio*p1;
S = u1+a1*sqrt((gama+1)/(2*gama)*(ratio-1)+1);
u2=u1+a1/gama*(ratio-1)/sqrt((gama+1)/(2*gama)*(ratio-1)+1);
u3=u2;
a3=a4*(p2/p4)^((gama-1)/(2*gama))

for k=1:length(x)
  if(x(k)/time < u4-a4)
     rho(k)=rho4;
     Ux(k)=u4;
     p(k)=p4;
  elseif(x(k)/time >(u4-a4) & x(k)/time < (u3-a3))
     rho(k)=rho4*(2/(gama+1)+(gama-1)/(gama+1)/a4*(u4-x(k)/time))^(2/(gama-1));
     Ux(k)=u3;
     p(k)=p4*( (Ux(k)-x(k,1)/time)/a4 )**(2.0_pr*gamma/(gamma-1.0_pr));
  elseif(x(k)/time > u2 & x(k)/time<S)
     rho(k)=rho1*(ratio+(gama-1)/(gama+1))/((gama-1)/(gama+1)*ratio+1);
     Ux(k)=u2;
     p(k)=p2;
  elseif(x(k)/time >(u3-a3) & x(k)/time < u2)
     rho(k)=rho4*(p2/p4)^(1/gama);
     Ux(k)=u1;
     p(k)=p2;
  else
     rho(k)=rho1;
     Ux(k)=u1;
     p(k)=p1;
  end
end

  Energy = p/(gamma-1) + 0.5*rho*Ux**2
  
    hold on
    plot(x,rho,'-b')
    hold off
    shg
 
