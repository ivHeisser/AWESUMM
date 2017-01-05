%% finds and compute the wiggle and thickness
clc;clear;close all;
N = [100 200 400];
Cm =[0.1 0.5 1 2 4];
Wgl = zeros(3,5);
% load in the data
%%
figure(1)
i=1;
filename = ['results/moving_interface_10_01_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,1) = max(alpha)-1;

filename = ['results/moving_interface_10_05_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,2) = max(alpha)-1;

filename = ['results/moving_interface_10_10_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,3) = max(alpha)-1;

filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,4) = max(alpha)-1;

filename = ['results/moving_interface_10_40_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,5) = max(alpha)-1;

semilogy(Cm(1:5),100*Wgl(i,1:5),'k-s','Linewidth',2); hold on;
%%
i=2;
filename = ['results/moving_interface_10_01_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,1) = max(alpha)-1;

filename = ['results/moving_interface_10_05_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,2) = max(alpha)-1;

filename = ['results/moving_interface_10_10_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,3) = max(alpha)-1;

filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,4) = max(alpha)-1;

filename = ['results/moving_interface_10_40_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,5) = max(alpha)-1;

semilogy(Cm(1:5),100*Wgl(i,1:5),'r-^','Linewidth',2); hold on;
%%
i=3;
filename = ['results/moving_interface_10_01_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,1) = max(alpha)-1;

filename = ['results/moving_interface_10_05_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,2) = max(alpha)-1;

filename = ['results/moving_interface_10_10_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,3) = max(alpha)-1;

filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,4) = max(alpha)-1;

filename = ['results/moving_interface_10_40_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Wgl(i,5) = max(alpha)-1;

semilogy(Cm(1:5),100*Wgl(i,1:5),'b-o','Linewidth',2); hold on;

%%
h1=legend('$100$', ...
    '$200$', ...
    '$400$', ...
    'Location','northeast');

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

h1 = xlabel('$C_{\alpha}$','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('\% of max. wiggle','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');
axis([0.05 4 0.0 3.5]);