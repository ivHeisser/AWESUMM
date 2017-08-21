clc;clear;close all;
%%% Gas Liq Riemann problem
% Density = [-0.992304	1.24;
% -0.36	1.240;
% -0.229797	0.9215;
% 0.098	0.9215;
% 0.098	1.1545;
% 0.72	1.1545;
% 0.72	0.991;
% 0.996596	0.991
% ];
% plot(Density(:,1),Density(:,2),'k','Linewidth',2); hold on;

pressure =[-0.98626	2.75;
-0.36	2.75662;
-0.231708	1.815;
0.72	1.810;
0.72	0.0003;
1.0 0.0003
];


plot(pressure(:,1),pressure(:,2),'k','LineWidth',2); hold on;

% Alpha = [-0.999658	1.00;
% 0.098	1.00;
% 0.098	0.00;
% 0.995699	0.00
% ];
% 
% plot(Alpha(:,1),Alpha(:,2),'k'); hold on;

%%% 500
filename = ['results/GL_Riemman_500.0020.dat'];
[X rho1 rho2 mom eng alpha pressure] = importfile_hyper(filename);
%rho_T = max(rho2(1:1:end) + rho1(1:1:end),0.915);
%plot(X(1:1:end),rho_T,'-o','Color',[1 0 0],'MarkerSize',6,'MarkerFaceColor',[1 0 0]); hold on;
%plot(X(1:2:end),rho_T(1:2:end),'-o','Color',[1 0 0],'MarkerSize',6,'MarkerFaceColor',[1 0 0]); hold on;

plot(X(1:1:end),pressure(1:1:end),'-o','Color',[1 0 0],'MarkerSize',6,'MarkerFaceColor',[1 0 0]); hold on;
%plot(X(1:6:end),pressure(1:6:end),'r-s','Linewidth',1); hold on;
%plot(X(1:12:end),alpha(1:12:end),'r-s','Linewidth',1); hold on;
%plot(X(1:1:end),alpha(1:1:end),'r-','Linewidth',1); hold on;

%%% 1000
filename = ['results/GL_Riemman_1000.0020.dat'];
[X rho1 rho2 mom eng alpha pressure] = importfile_hyper(filename);
%rho_T = max(rho2(1:1:end) + rho1(1:1:end),0.915);
%plot(X(1:1:end),rho_T,'-','Color',[0 0 1],'MarkerSize',4); hold on;
%plot(X(1:4:end),rho_T(1:4:end),'-^','Color',[0 0 1],'MarkerSize',4); hold on;

plot(X(1:1:end),pressure(1:1:end),'-^','Color',[0 0 1],'MarkerSize',4); hold on;

 %plot(X(1:24:end),rho2(1:24:end) + rho1(1:24:end),'bo','Linewidth',1);
 axis([-1 1 -0.1 3])
  %axis([-1 1 0.85 1.3])
%plot(X(1:24:end),alpha(1:24:end),'b-o','Linewidth',1); hold on;
 %plot(X(1:1:end),alpha(1:1:end),'b-','Linewidth',1); hold on;
 
 %axis([-1 1 -0.01 1.01]);
%plot(X(1:12:end),pressure(1:12:end),'b-o','Linewidth',1); hold on;

h1=legend('Exact', ...
     'LAD,500', ...
    'LAD,1000', ...
    'Location','northeast');

set(h1,'Interpreter','latex','fontsize',18);

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
%axis square;
h1 = xlabel('Position','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');

h1 = ylabel('P','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');
legend boxoff ;