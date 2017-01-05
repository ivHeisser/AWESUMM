%% finds and compute the wiggle and thickness
clc;clear;close all;
N = [100 200 400];
Cm =[0.1 0.5 1 2 4];
Wgl = zeros(3,5);
% load in the data
%%
figure(1)

load('weno5_1600.mat');
plot(weno5_1600(:,1),weno5_1600(:,2),'k-','Linewidth',1.5); hold on;

filename = ['results/Sho-osher_problem_500.0180.dat'];
[X rho1] = importfile_hyper(filename);
plot(X(1:2:end),rho1(1:2:end),'bs','Linewidth',1.5); hold on;

filename = ['results/Sho-osher_problem_1000.0180.dat'];
[X rho1] = importfile_hyper(filename);
plot(X(1:4:end),rho1(1:4:end),'ro','Linewidth',1.5); hold on;

h1=legend('WENO-5,1600', ...
    'LAD,500', ...
    'LAD,1000', ...
    'Location','southwest');

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('Density','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');

%axis([-3 -1 3.55 4.1]);