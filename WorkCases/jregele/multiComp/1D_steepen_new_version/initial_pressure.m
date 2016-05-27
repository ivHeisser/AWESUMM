%%% plot 1D data:
close all;
clear;
clc;

 pressure =[-1	2.753;
0 2.753;
0 3.059*1E-4;
1 3.059*1E-4];
% 1.0 0.0003
% ];
% 
% 
 plot(pressure(:,1),pressure(:,2),'b'); hold on;
 
 
 set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;
 
 axis square;
h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('Pressure','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');