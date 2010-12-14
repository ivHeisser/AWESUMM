%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('test_RT_P3_Ma10A10' ,0.0,0.01,1,0.1,5000,10.6,100,1,0.0,0);%
[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('APS_MA22' ,0.0,0.01,1,0.1,5000,5.0,500,1,0.0,0); 
%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('Sc2' ,0.0,0.01,1,0.1,5000,1.6,1500,1,0.0,0);%
%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('jtd4A2' ,0.0,0.01,1,0.1,5000,10.6,100,1,0.0,0);%
dothree=1;
holdup=0;
%t1=t1-0.067;
%t1=t1-0.025;

t0=3.0;
tn=t0+2.0;
%if dothree==1
t0r=3.0;
tnr=t0r+0.5;
%end
% 
% [t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11s' ,0.0,0.01,1,0.1,5000,1.4,1000,1,0.0);
% 
% t0=5;
% tn=7;

dt0=0.1;
dtn=dt0+1.5;

At=0.1;
Re=5000;
Fr=1.0;%sqrt(5.0);
Sc=1.0;
dthick=0.2;
%dthick=0.035;
%dthick=0.03;
psi=1.0+0.833*2*pi*dthick
dpeak=0.01;

diffAs=1;
plotall=1;

At=At/(1.0-2.0*dpeak);

inds=logical((t1 >= t0).*(t1 <= tn));
if dothree==1
    indsr=logical((t1 >= t0r).*(t1 <= tnr));
end

%n=sqrt(2*pi*At/psi);
n=sqrt(2*pi*At/psi/Fr^2 + (2*pi)^4/Re^2) - 1/Re*(1+1/Sc)*(2*pi)^2;
nr=n;
%n=n*0.55;
%n=n*0.75
%n=sqrt(2*pi*At)
%n=n/sqrt(2*pi)
%n=n/5
%n=sqrt(At/psi/Fr^2 + 1/Re^2) - 1/Re*(1+1/Sc)
%n=n*0.4;

if diffAs==1
    f1=exp(n*t1(inds));
    f2=exp(-n*t1(inds));
    u =b1(inds);
    
    a11=sum(f1.^2);
    a12=sum(f1.*f2);
    a21=a12;
    a22=sum(f2.^2);
    b11=sum(u.*f1);
    b22=sum(u.*f2);
    
    A2=(a21/a11*b11-b22)/(a21/a11*a12-a22)
    A1=(b11-a12*A2)/a11
else
    f=exp(n*t1(inds))+exp(-n*t1(inds));
    u =b1(inds);
    AA=sum(u.*f)/sum(f.^2)
end


if dtn>dt0
dinds=logical((t1 >= dt0).*(t1 <= dtn));

% df1=t1(dinds);
% du =b1(dinds);
% 
% u000 = du(1);
% t000 = df1(1);
% 
% df1 = df1 - t000;
% du = du - u000;
% 
% dA1 = sum(du.*sqrt(df1))/sum(df1);

df1=t1(dinds);
df2=t1(dinds)./t1(dinds);
du =b1(dinds).^2;

 da11=sum(df1.^2);
 da12=sum(df1.*df2);
 da21=da12;
 da22=sum(df2.^2);
 db11=sum(du.*df1);
 db22=sum(du.*df2);
 dA2=(da21/da11*db11-db22)/(da21/da11*da12-da22) %C
 dA1=(db11-da12*dA2)/da11 %B
% df=sqrt(t1(dinds));
% du =b1(dinds);
% dAA=sum(du.*df)/sum(df.^2)
end

if dothree==1
if diffAs==1
    f1r=exp( nr*t1(indsr));
    f2r=exp(-nr*t1(indsr));
    ur =b1(indsr);
    
    a11r=sum(f1r.^2);
    a12r=sum(f1r.*f2r);
    a21r=a12r;
    a22r=sum(f2r.^2);
    b11r=sum(ur.*f1r);
    b22r=sum(ur.*f2r);
    
    A2r=(a21r/a11r*b11r-b22r)/(a21r/a11r*a12r-a22r)
    A1r=(b11r-a12r*A2r)/a11r
else
    f=exp(nr*t1(indsr))+exp(-nr*t1(indsr));
    ur =b1(indsr);
    AAr=sum(ur.*f)/sum(f.^2)
end
end

vb=sqrt(2*At/(1+At)/6/pi);
vs=sqrt(2*At/(1-At)/6/pi);

close all

figure(1)
plot(t1,b1,'LineWidth',2)
hold on
ylims=get(gca,'ylim');
if dothree==1
if diffAs==1
    if plotall==1
        plot(t1,A1r*exp(nr*t1)+A2r*exp(-nr*t1),'r-.','MarkerSize',8,'LineWidth',1)
    else
        plot(t1(indsr),A1r*exp(nr*t1(indsr))+A2r*exp(-nr*t1(indsr)),'r-.','MarkerSize',8,'LineWidth',1)
    end
    plot(t1(indsr),A1r*exp(nr*t1(indsr))+A2r*exp(-nr*t1(indsr)),'rx','MarkerSize',8,'LineWidth',2)
else
    if plotall==1
        plot(t1,AAr*(exp(nr*t1)+exp(-nr*t1)),'r-.','MarkerSize',8,'LineWidth',1)
    else
        plot(t1(indsr),AAr*(exp(nr*t1(indsr))+exp(-nr*t1(indsr))),'r-.','MarkerSize',8,'LineWidth',1)
    end
    plot(t1(indsr),AAr*(exp(nr*t1(indsr))+exp(-nr*t1(indsr))),'rx','MarkerSize',8,'LineWidth',2)
end
end
if holdup==0
if diffAs==1
    if plotall==1
        plot(t1,A1*exp(n*t1)+A2*exp(-n*t1),'k--','MarkerSize',8,'LineWidth',1)
    else
        plot(t1(inds),A1*exp(n*t1(inds))+A2*exp(-n*t1(inds)),'k--','MarkerSize',8,'LineWidth',1)
    end
    plot(t1(inds),A1*exp(n*t1(inds))+A2*exp(-n*t1(inds)),'kx','MarkerSize',8,'LineWidth',2)
else
    if plotall==1
        plot(t1,AA*(exp(n*t1)+exp(-n*t1)),'k--','MarkerSize',8,'LineWidth',1)
    else
        plot(t1(inds),AA*(exp(n*t1(inds))+exp(-n*t1(inds))),'k--','MarkerSize',8,'LineWidth',1)
    end
    plot(t1(inds),AA*(exp(n*t1(inds))+exp(-n*t1(inds))),'kx','MarkerSize',8,'LineWidth',2)
end
end
if dtn>dt0
hold on
 if plotall==1
     plot(t1,sqrt(dA1*t1+dA2),'ro','MarkerSize',8,'LineWidth',2)
     %plot(t1,dA1*sqrt(t1-t000)+u000,'rx')
     %semilogy(t1,dAA*sqrt(t1),'rx')     
 else
     plot(t1(dinds),sqrt(dA1*t1(dinds)+dA2),'ro','MarkerSize',8,'LineWidth',2)
     %plot(t1(dinds),dA1*sqrt(t1(dinds)-t000)+u000,'rx')
     %semilogy(t1(dinds),dAA*sqrt(t1(dinds)),'rx')
 end
%if plotall==1
%    plot(t1,dA1*sqrt(t1)+dA2,'kx')
%else
%    plot(t1(dinds),dA1*sqrt(t1(dinds))+dA2,'rx')
%end
end
hold off
%set(gca,'ylim',ylims)
set(gca,'ylim',[0 1.5])
%set(gca,'YScale','log')
set(gca,'xlim',[0 15])
set(gca,'FontSize',16)
title('Bubble Height Evolution')
xlabel('time')
ylabel('bubble height')
lh=legend('DNS','linear growth','long-time linear growth');
%lh=legend('DNS data','$\sim e^{nt}$','$\sim \sqrt{Dt} $');
%set(lh,'Interpreter','latex')
set(lh,'Location','NorthWest')

figure(2)
plot(dt1,db1,'LineWidth',2)
hold on
plot([0 dt1(end)],[vb(1) vb(1)],'k:','LineWidth',2)
hold off
%set(gca,'xlim',[0 15])
set(gca,'FontSize',16)
title('Bubble Velocity Evolution')
xlabel('time')
ylabel('bubble velocity')
lhv=legend('DNS','terminal velocity');
set(lhv,'Location','NorthWest')
