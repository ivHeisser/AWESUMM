%% finds and compute error in velocity and pressure
clc;clear;close all;
N = 200;
Cm =[0.02 0.1 0.2 1];
CmN = [01 05 1 2];
error = zeros(4,3);
%% CASE 1: Pressure

     figure(1)
    i=1;
    filename = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0040.dat'];
    [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
    semilogy(X(1:2:end),abs(pressure(1:2:end)-1),'s','Linewidth',2,'Color',[1 0 0.25],'Linewidth',2,'MarkerFaceColor',[1 0 0.25]); hold on;
    i=2;
    filename = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0040.dat'];
    [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
    semilogy(X(1:2:end),abs(pressure(1:2:end)-1),'^','Linewidth',2,'Color',[0 0 0],'Linewidth',2,'MarkerFaceColor',[0 0 0]);    
    i=3;
    filename = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0040.dat'];
    [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
    semilogy(X(1:2:end),abs(pressure(1:2:end)-1),'o','Linewidth',2,'Color',[0 0 1],'Linewidth',2,'MarkerFaceColor',[0 0 1]);    
    i=4;
    filename = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0040.dat'];
    [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
    semilogy(X(1:2:end),abs(pressure(1:2:end)-1),'v','Linewidth',2,'Color',[0 0.9 0.5],'Linewidth',2,'MarkerFaceColor',[0 0.9 0.5]); hold on;
    
 %% CASE 2: Velocity

%     figure(1)
%     i=1;
%     filename = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     semilogy(X(1:2:end),abs(rhou(1:2:end)./(rho1(1:2:end)+rho2(1:2:end))-1),'s','Color',[1 0 0.25],'Linewidth',2,'MarkerFaceColor',[1 0 0.25]); hold on;
%     
%     i=2;
%     filename = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     semilogy(X(1:2:end),abs(rhou(1:2:end)./(rho1(1:2:end)+rho2(1:2:end))-1),'^','Color',[0 0 0],'Linewidth',2,'MarkerFaceColor',[0 0 0.]); hold on;
%     
%     i=3;
%     filename = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     semilogy(X(1:2:end),abs(rhou(1:2:end)./(rho1(1:2:end)+rho2(1:2:end))-1),'o','Color',[0 0 1],'Linewidth',2,'MarkerFaceColor',[0 0 1]); hold on;
%     
%     i=4;
%     filename = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     semilogy(X(1:2:end),abs(rhou(1:2:end)./(rho1(1:2:end)+rho2(1:2:end))-1),'v','Color',[0 0.9 0.5],'Linewidth',2,'MarkerFaceColor',[0 0.9 0.5]); hold on;
%     axis([-1 1 1E-15 5E-10]);   
 %% CASE 2: Temperature    
%     figure(1)
%     i=1;
%     
%     filename_0 = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0000.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename_0);
%     T0 = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     
%     filename = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     T = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     T = 1E-3*abs(T-T0)./T0;
%     
%     semilogy(X(1:2:end),T(1:2:end),'^','Linewidth',2,'Color',[1 0 0.25],'MarkerFaceColor',[1 0 0.25]); hold on;
%     
%     i=2;
%     filename_0 = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0000.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename_0);
%     T0 = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     
%     filename = ['results/moving_interface_10_0' num2str(CmN(i)) '_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     T = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     T = 1E-3*abs(T-T0)./T0;
%     
%     semilogy(X(1:2:end),T(1:2:end),'ks','Linewidth',2,'MarkerFaceColor',[0 0 0.]); hold on;
%     
%     i=3;
%     filename_0 = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0000.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename_0);
%     T0 = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     
%     filename = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     T = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     T = 1E-3*abs(T-T0)./T0;
%     
%     semilogy(X(1:2:end),T(1:2:end),'bo','Linewidth',2,'Color',[0 0 1],'MarkerFaceColor',[0 0 1]); hold on;
%     
%     i=4;
%     filename_0 = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0000.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename_0);
%     T0 = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     
%     filename = ['results/moving_interface_10_' num2str(CmN(i)) '0_' num2str(N) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     T = (pressure + alpha*10)./(rho1+rho2)./(alpha*4.4/3.4 + (1-alpha)*1.4/0.4)./(alpha*1.816+(1-alpha)*0.718);
%     T = 1E-3*abs(T-T0)./T0;
%     
%     semilogy(X(1:2:end),T(1:2:end),'gv','Linewidth',2,'MarkerFaceColor',[0 0.9 0.5]); hold on;

h1=legend('$0.02$', ...
    '$0.1$', ...
    '$0.2$', ...
    '$1$', ...
    'Location','northwest'); 

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

%h1 = ylabel('$\frac{|T-T_{0}|}{T_{0}} $','Interpreter','TeX','fontsize',18);
h1 = ylabel('$|p-p_{0} |$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');
%axis([-1 1 1E-15 5E-10]);