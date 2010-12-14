function showme_LST_lr2

%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11bgple' ,0.0,0.01,1,0.1,5000,10.6,1500,1,0.0,0);%
[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11b' ,0.0,0.01,1,0.1,5000,5.0,2500,1,0.0,0); 
%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('Sc3' ,0.0,0.01,1,0.1,5000,1.6,1500,1,0.0,0);%

t0=1;
tn=t0+1;

At=0.1;
Re=5000;
Fr=1.0;%sqrt(5.0);
Sc=1.0;
psi=2.0;
dpeak=0.01;
kstar=2*pi;
c=0.883;

plotall=1;

At=At/(1.0-2.0*dpeak);

inds=logical((t1 >= t0).*(t1 <= tn));
ti=t1(inds);
ui=b1(inds);

x0=[ui(1);ui(1);sqrt(2*pi*At/psi)];
options=optimset('Display','iter');
[x,fval] = fsolve(@myfun,x0,options)


vb=sqrt(2*At/(1+At)/6/pi);
%vs=sqrt(2*At/(1-At)/6/pi);

close all

figure(2)
plot(t1,b1,'LineWidth',2)
hold on
ylims=get(gca,'ylim');
if plotall==1
    plot(t1,x(1)*exp(x(3)*t1)+x(2)*exp(-x(3)*t1),'k--','MarkerSize',8,'LineWidth',1)
else
    plot(ti,x(1)*exp(x(3)*ti)+x(2)*exp(-x(3)*ti),'kx','MarkerSize',8,'LineWidth',2)
end
plot(ti,x(1)*exp(x(3)*ti)+x(2)*exp(-x(3)*ti),'kx','MarkerSize',8,'LineWidth',2)
hold off
%set(gca,'ylim',ylims)
%set(gca,'YScale','log')
set(gca,'xlim',[0 15])
set(gca,'FontSize',16)
title('Bubble Height Evolution')
xlabel('t')
ylabel('h_b')
%lh=legend('DNS data','$\sim e^{nt}$','$\sim \sqrt{Dt} $');
%set(lh,'Interpreter','latex')
%set(lh,'Location','NorthWest')

figure(1)
plot(dt1,db1,'LineWidth',2)
hold on
plot([0 dt1(end)],[vb(1) vb(1)],'k--','LineWidth',1)
hold off
set(gca,'xlim',[0 15])
set(gca,'FontSize',16)
title('Bubble Velocity Evolution')
xlabel('t')
ylabel('v_b')

alpha=x(3)
Acoef=x(1)
Bcoef=x(2)

expectn=sqrt(At*kstar/psi/Fr^2+kstar^4/Re^2)-1/Re*(1+1/Sc)*kstar^2
actualeps=(1/((alpha+1/Re*(1+1/Sc)*kstar^2)^2-kstar^4/Re^2)*At*kstar/Fr^2-1)/c/kstar

function F=myfun(x)
    F= [sum(exp(x(3)*ti).*(x(1)*exp(x(3)*ti) + x(2)*exp(-x(3)*ti) - ui)) ; sum(exp(-x(3)*ti).*(x(1)*exp(x(3)*ti) + x(2)*exp(-x(3)*ti) - ui)) ; sum( ti.*(x(1)*exp(x(3)*ti) + x(2)*exp(-x(3)*ti) - ui).*(x(1)*exp(x(3)*ti) - x(2)*exp(-x(3)*ti)) )  ];
end


end