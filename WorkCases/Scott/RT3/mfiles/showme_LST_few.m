numlins=66;

if numlins==6
    [t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('linE3D1s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('linE3D2s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('linE3D3s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('linE3D4s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t5,dt5,w5,b5,s5,dw5,db5,ds5,a5] = showme_LST('linE3D5s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t6,dt6,w6,b6,s6,dw6,db6,ds6,a6] = showme_LST('linE3D6s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
elseif numlins==8
    [t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('linE3D4sR1' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('linE3D4sR2' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('linE3D4sR5' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('linE3D4sR7' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t5,dt5,w5,b5,s5,dw5,db5,ds5,a5] = showme_LST('linE3D4s' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t6,dt6,w6,b6,s6,dw6,db6,ds6,a6] = showme_LST('linE3D4sR8' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t7,dt7,w7,b7,s7,dw7,db7,ds7,a7] = showme_LST('linE3D4sR6' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t8,dt8,w8,b8,s8,dw8,db8,ds8,a8] = showme_LST('linE3D4sR4' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
else
    [t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('Sc0' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('Sc1' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('Sc2' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('Sc3' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t5,dt5,w5,b5,s5,dw5,db5,ds5,a5] = showme_LST('Sc4' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    [t6,dt6,w6,b6,s6,dw6,db6,ds6,a6] = showme_LST('Sc0' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    
    %[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('Sc0' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    %[t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('Re1' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    %[t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('Re2' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    %[t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('Re3' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    %[t5,dt5,w5,b5,s5,dw5,db5,ds5,a5] = showme_LST('Re4' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);
    %[t6,dt6,w6,b6,s6,dw6,db6,ds6,a6] = showme_LST('Sc0' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);    
end

% [t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('linE4D1' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0);
% [t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('linE4D2' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0);
% [t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('linE4D3' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0);
% [t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('linE4D4' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0);
% [t5,dt5,w5,b5,s5,dw5,db5,ds5,a5] = showme_LST('linE4D5' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0);
% [t6,dt6,w6,b6,s6,dw6,db6,ds6,a6] = showme_LST('linE4D6' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0);



%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11b_e3s' ,0.0,0.01,1,0.1,5000,0.4,2000,1,0.0);
%[t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('LANL_MA11b_e4s' ,0.0,0.01,1,0.1,5000,0.4,1000,1,0.0);
%[t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('LANL_MA11b_e5s' ,0.0,0.01,1,0.1,5000,0.4,1000,1,0.0);
%[t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('LANL_MA11b_e6s' ,0.0,0.01,1,0.1,5000,0.4,1,1,0.0) ;

%[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11bg'    ,0.0,0.01,1,0.1,5000,5.0,3000,1,0.0);
%[t2,dt2,w2,b2,s2,dw2,db2,ds2,a2] = showme_LST('LANL_MA11bgpl2' ,0.0,0.01,1,0.1,5000,5.0,3000,1,0.0);
%[t3,dt3,w3,b3,s3,dw3,db3,ds3,a3] = showme_LST('LANL_MA11bgpll' ,0.0,0.01,1,0.1,5000,5.0,3000,1,0.0);
%[t4,dt4,w4,b4,s4,dw4,db4,ds4,a4] = showme_LST('LANL_MA11bgple' ,0.0,0.01,1,0.1,5000,5.0,2000,1,0.0) ;

%[t5,w5,b5,s5,dw5,db5,ds5,a5] = showme_LST('LANL_MA22b' ,0.0,0.01,1,0.5,5000,2.2,500,0.0); 
%[t6,w6,b6,s6,dw6,db6,ds6,a6] = showme_LST('LANL_MA23b' ,0.0,0.01,1,0.8,5000,2.2,500 ,0.0) ;
%[t7,w7,b7,s7,dw7,db7,ds7,a7] = showme_LST('LANL_MA31b' ,0.0,0.01,1,0.1,5000,2.2,2000,0.0) ;
%[t8,w8,b8,s8,dw8,db8,ds8,a8] = showme_LST('LANL_MA32b' ,0.0,0.01,1,0.5,5000,2.2,500,0.0) ;
%[t9,w9,b9,s9,dw9,db9,ds9,a9] = showme_LST('LANL_MA33b4',0.0,0.01,1,0.8,5000,2.2,500 ,0.0); 

At=[0.1];
%At=[0.1 0.5 0.8];
Ma=[0.2 0.8 1.2];
Fr=1.0;
dpeak=0.01;
erfdelta=2*10^-2;

At=At/(1.0-2.0*dpeak);

vb=sqrt(2*At./(1+At)/6/pi);
vs=sqrt(2*At./(1-At)/6/pi);

close all

% figure(35)
% for i=0:180
% curt=i*0.1
% inds=t1<curt;
% plot(t1(inds),db1(inds),'LineWidth',2)
% hold on
% plot([0 t1(end)],[vb(1) vb(1)],'k--','LineWidth',1)
% hold off
% %lh=legend('At = 0.1','At = 0.5','At = 0.8');
% %set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% set(gca,'ylim',[0 0.2])
% set(gca,'xlim',[0 20])
% xlabel('Time')
% title('Bubble Velocity for A=0.1, M=0.2')
% ylabel('Bubble Velocity')
% svstr=['plots/vb_', num2str(i), '.fig']
% saveas(gcf,svstr)
% end
% stop
% 
% figure(31)
% plot(t1(1:end-2),db1,'LineWidth',2)
% hold on
% plot([0 t1(end)],[vb(1) vb(1)],'k--','LineWidth',1)
% hold off
% %lh=legend('At = 0.1','At = 0.5','At = 0.8');
% %set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% title('Bubble Velocity for A=0.1, M=0.2')
% ylabel('Bubble Velocity')
% saveas(gcf,'vb5.0.fig')
% 
% figure(32)
% plot(t1,b1,'LineWidth',2)
% %lh=legend('At = 0.1','At = 0.5','At = 0.8');
% %set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('Bubble Height for A=0.1, M=0.2')
% saveas(gcf,'hb5.0.fig')
% 
% stop

toff=3.15;
hoff=0.1227;

n1=sqrt(At);
n2=sqrt(At*2*pi);

figure(2)
if numlins==6
    plot(t1,b1,t2,b2,t3,b3,t4,b4,t5,b5,t6,b6,'LineWidth',2)
elseif numlins==8
    plot(t3,b3,t4,b4,t5,b5,t6,b6,t7,b7,t8,b8,'LineWidth',2)
else
    plot(t1,b1,t2,b2,t3,b3,t4,b4,t5,b5,t6,b6,'LineWidth',2)  
end
hold on
plot(t1,hoff*exp(n1*(t1-toff)),'k--')
plot(t1,hoff*exp(n2*(t1-toff)),'k:')
hold off
%lh=legend('At = 0.1','At = 0.5','At = 0.8');
%set(lh,'FontSize',18)
set(gca,'FontSize',16)
xlabel('Time')
ylabel('Bubble Height')
set(gca,'Yscale','log')
if numlins==6
    legend('\delta=5e-2','\delta=2e-2','\delta=1e-2','\delta=5e-3','\delta=2e-3','\delta=1e-3','n^2=gkA/2 \pi','n^2=gkA')
elseif numlins==8
    legend('Re=2500','Re=4000','Re=5000','Re=6000','Re=7500','Re=10000','n^2=gkA/2 \pi','n^2=gkA')
else
     legend('Sc=1','Sc=10','Sc=100','Sc=1000','Sc=10000','Sc=100000')   
end
%set(gca,'xlim',[3 5])
%set(gca,'ylim',[0.11 0.22])

figure(1)
if numlins==6
    plot(dt1,db1,dt2,db2,dt3,db3,dt4,db4,dt5,db5,dt6,db6,'LineWidth',2)
elseif numlins==8
    plot(dt3,db3,dt4,db4,dt5,db5,dt6,db6,dt7,db7,dt8,db8,'LineWidth',2)
else
    plot(dt1,db1,dt2,db2,dt3,db3,dt4,db4,dt5,db5,dt6,db6,'LineWidth',2)   
end
tend=max([dt1(end) dt2(end) dt3(end) dt4(end)]);
hold on
plot([0 dt1(end)],[vb(1) vb(1)],'k--','LineWidth',1)
%hold on
%plot([0 dt2(end)],[vb(2) vb(2)],'k--','LineWidth',1)
%hold on
%plot([0 dt3(end)],[vb(3) vb(3)],'k--','LineWidth',1)
hold off
%lh=legend('At = 0.1','At = 0.5','At = 0.8');
%set(lh,'FontSize',18)
set(gca,'FontSize',16)
xlabel('Time')
ylabel('Bubble Velocity')
%title('Ma = 0.2')
% 
% figure(2)
% plot(t4(1:end-2),db4,t5(1:end-2),db5,t6(1:end-2),db6,'LineWidth',2)
% tend=max([t4(end) t5(end) t6(end)]);
% hold on
% plot([0 t4(end)],[vb(1) vb(1)],'k--','LineWidth',1)
% hold on
% plot([0 t5(end)],[vb(2) vb(2)],'k--','LineWidth',1)
% hold on
% plot([0 t6(end)],[vb(3) vb(3)],'k--','LineWidth',1)
% hold off
% %lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Velocity')
% title('Ma = 0.8')
% 
% figure(3)
% plot(t7(1:end-2),db7,t8(1:end-2),db8,t9(1:end-2),db9,'LineWidth',2)
% tend=max([t7(end) t8(end) t9(end)]);
% hold on
% plot([0 t7(end)],[vb(1) vb(1)],'k--','LineWidth',1)
% hold on
% plot([0 t8(end)],[vb(2) vb(2)],'k--','LineWidth',1)
% hold on
% plot([0 t9(end)],[vb(3) vb(3)],'k--','LineWidth',1)
% hold off
% %lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Velocity')
% title('Ma = 1.2')

% figure(4)
% plot(t1,b1,t2,b2,t3,b3,'LineWidth',2)
% lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('Ma = 0.2')
% 
% figure(5)
% plot(t4,b4,t5,b5,t6,b6,'LineWidth',2)
% lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('Ma = 0.8')
% 
% figure(6)
% plot(t7,b7,t8,b8,t9,b9,'LineWidth',2)
% lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('Ma = 1.2')
% 
% figure(7)
% plot(t1(1:end-2),db1,t4(1:end-2),db4,t7(1:end-2),db7,'LineWidth',2)
% tend=max([t1(end) t4(end) t7(end)]);
% hold on
% plot([0 tend],[vb(1) vb(1)],'k--','LineWidth',1)
% hold off
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Velocity')
% title('At = 0.1')
% 
% figure(8)
% plot(t2(1:end-2),db2,t5(1:end-2),db5,t8(1:end-2),db8,'LineWidth',2)
% tend=max([t2(end) t5(end) t8(end)]);
% hold on
% plot([0 tend],[vb(2) vb(2)],'k--','LineWidth',1)
% hold off
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Velocity')
% title('At = 0.5')
% 
% figure(9)
% plot(t3(1:end-2),db3,t6(1:end-2),db6,t9(1:end-2),db9,'LineWidth',2)
% tend=max([t3(end) t6(end) t9(end)]);
% hold on
% plot([0 tend],[vb(3) vb(3)],'k--','LineWidth',1)
% hold off
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Velocity')
% title('At = 0.8')
% 
% figure(10)
% plot(t1,b1,t4,b4,t7,b7,'LineWidth',2)
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('At = 0.1')
% 
% figure(11)
% plot(t2,b2,t5,b5,t8,b8,'LineWidth',2)
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('At = 0.5')
% 
% figure(12)
% plot(t3,b3,t6,b6,t9,b9,'LineWidth',2)
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% set(gca,'FontSize',18)
% xlabel('Time')
% ylabel('Bubble Height')
% title('At = 0.8')
% 
% pstys=['kbr']
% 
% x=-3:0.01:3;
% for ait=1:3
%     for mit=1:3
%         P=exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         rho=(1+At(ait))*exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + (1-At(ait))*exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         figure(20)
%         plot(x,P,pstys(mit),'LineWidth',2)
%         hold on
%         figure(21)
%         plot(x,rho,pstys(mit),'LineWidth',2)
%         hold on
% 
%     end
% end
% figure(20)
% hold off
% set(gca,'ylim',[0 2])
% set(gca,'FontSize',18)
% xlabel('x')
% ylabel('Pressure')
% title('Pressure Profiles - Color by Mach number')
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% 
% figure(21)
% hold off
% set(gca,'ylim',[0 2])
% set(gca,'FontSize',18)
% xlabel('x')
% ylabel('Density')
% title('Density Profiles - Color by Mach number')
% lh=legend('Ma = 0.2','Ma = 0.8','Ma = 1.2');
% set(lh,'FontSize',18)
% 
% 
% 
% x=-3:0.01:3;
% for mit=1:3
%     for ait=1:3
%         P=exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         rho=(1+At(ait))*exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + (1-At(ait))*exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         figure(22)
%         plot(x,P,pstys(ait),'LineWidth',2)
%         hold on
%         figure(23)
%         plot(x,rho,pstys(ait),'LineWidth',2)
%         hold on
% 
%     end
% end
% figure(22)
% hold off
% set(gca,'ylim',[0 2])
% set(gca,'FontSize',18)
% xlabel('x')
% ylabel('Pressure')
% title('Pressure Profiles - Color by Atwood number')
% lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% 
% figure(23)
% hold off
% set(gca,'ylim',[0 2])
% set(gca,'FontSize',18)
% xlabel('x')
% ylabel('Density')
% title('Density Profiles - Color by Atwood number')
% lh=legend('At = 0.1','At = 0.5','At = 0.8');
% set(lh,'FontSize',18)
% 
% 
% 
% x=-3:0.01:3;
% mit=1;
% ait=1;
%         P=exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         rho=(1+At(ait))*exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + (1-At(ait))*exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         figure(24)
%         plot(x,P,pstys(1),'LineWidth',2)
%         hold on
%         figure(25)
%         plot(x,rho,pstys(1),'LineWidth',2)
%         hold on
% 
% mit=1;
% ait=3;
% 
%         P=exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         rho=(1+At(ait))*exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + (1-At(ait))*exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         figure(24)
%         plot(x,P,pstys(2),'LineWidth',2)
%         hold on
%         figure(25)
%         plot(x,rho,pstys(2),'LineWidth',2)
%         hold on
% 
% mit=3;
% ait=1;
% 
%         P=exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         rho=(1+At(ait))*exp(-Ma(mit)^2*x*(1+At(ait))/Fr^2).*(1+erf(x/erfdelta))/2 + (1-At(ait))*exp(-Ma(mit)^2*x*(1-At(ait))/Fr^2).*(1-erf(x/erfdelta))/2;
%         figure(24)
%         plot(x,P,pstys(3),'LineWidth',2)
%         hold on
%         figure(25)
%         plot(x,rho,pstys(3),'LineWidth',2)
%         hold on
% 
% figure(24)
% hold off
% set(gca,'ylim',[0 2])
% set(gca,'FontSize',18)
% xlabel('x')
% ylabel('Pressure')
% title('Pressure Profile')
% lh=legend('A=0.1, M=0.2','At=0.8, M=0.2','At = 0.1, Ma=1.2');
% set(lh,'FontSize',18)
% 
% figure(25)
% hold off
% set(gca,'ylim',[0 2])
% set(gca,'FontSize',18)
% xlabel('x')
% ylabel('Density')
% title('Density Profile')
% lh=legend('A=0.1, M=0.2','At=0.8, M=0.2','At = 0.1, Ma=1.2');
% set(lh,'FontSize',18)
