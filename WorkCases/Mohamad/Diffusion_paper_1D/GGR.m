

clc;close all;clear;

filename = ['results/Riemman_new_1600.0040.dat'];
[X rho1 rho2 mom eng alpha pressure] = importfile_hyper(filename);
plot(X(1:2:end),pressure(1:2:end),'k','Linewidth',1.5); hold on;



% filename = ['results/Riemman_new_400.0040.dat'];
% [X rho1 rho2 mom eng alpha pressure] = importfile_hyper(filename);
% plot(X(1:8:end),pressure(1:8:end),'bs','Linewidth',1.5); hold on;

filename = ['results/Riemman_new_200.0040.dat'];
[X rho1 rho2 mom eng alpha pressure] = importfile_hyper(filename);
plot(X(1:2:end),pressure(1:2:end),'ro','Linewidth',1.5); hold on;

filename = ['results/Riemman_new_100.0040.dat'];
[X rho1 rho2 mom eng alpha pressure] = importfile_hyper(filename);
plot(X(1:1:end),pressure(1:1:end),'bs','Linewidth',1.5); hold on;


h1=legend('Exact', ...
     'LAD,100', ...
    'LAD,200', ...
    'Location','northeast');

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');

h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('Pressure','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');

legend boxoff ;


%% Exact
% pressure =[-1.0	10;
% -0.5	10;
% 0   2.846;
% 0.751	2.846;
% 0.752	1.0;
% 1	1];
% 
% 
% plot(pressure(:,1),pressure(:,2),'b'); hold on;