%% finds and compute the wiggle and thickness
clc;clear;close all;
N = [100 200 400];
Cm =[0.02 0.1 0.2 1 2];
Wgl = zeros(3,5);
% load in the data
%%
figure(1)
i=1;
filename = ['results/moving_interface_10_01_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,1) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_05_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,2) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_10_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,3) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,4) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

% filename = ['results/moving_interface_10_40_' num2str(N(i)) '.0040.dat'];
% [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
% Thck(i,5) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

plot(Cm(1:4),-Thck(i,1:4),'k--s','Linewidth',1,'MarkerSize',10); hold on;%,'MarkerFaceColor',[0 0.9 0.5]); hold on;

%%
i=2;
filename = ['results/moving_interface_10_01_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,1) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_05_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,2) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_10_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,3) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2))-0.4;

filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,4) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

% filename = ['results/moving_interface_10_40_' num2str(N(i)) '.0040.dat'];
% [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
% Thck(i,5) = 1.0/(alpha(N(i)/2+2) - alpha(N(i)/2));

plot(Cm(1:4),-Thck(i,1:4),'k-^','Linewidth',1,'MarkerSize',10)%,'MarkerFaceColor',[1 0 0.25]); hold on;

%%
i=3;
filename = ['results/moving_interface_10_01_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,1) = (max(alpha(:))-min(alpha(:)))/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_05_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,2) = (max(alpha(:))-min(alpha(:)))/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_10_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,3) = (max(alpha(:))-min(alpha(:)))/(alpha(N(i)/2+2) - alpha(N(i)/2));

filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
Thck(i,4) = (max(alpha(:))-min(alpha(:)))/(alpha(N(i)/2+2) - alpha(N(i)/2));

% filename = ['results/moving_interface_10_40_' num2str(N(i)) '.0040.dat'];
% [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
% Thck(i,5) = (max(alpha(:))-min(alpha(:)))/(alpha(N(i)/2+2) - alpha(N(i)/2));

plot(Cm(1:4),-Thck(i,1:4),'k-.o','Linewidth',1,'MarkerSize',10)%,'MarkerFaceColor',[0 0 1]); hold on;

%%
h1=legend('$100$', ...
    '$200$', ...
    '$400$', ...
    'Location','northwest');

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

h1 = xlabel('$C_{\alpha}$','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('Interface thickness','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');
axis([0.02 1 2 6]);