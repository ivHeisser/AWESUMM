clear;clc;close all;
Pmax = ones(202,1)*2.0;
Pmin = ones(202,1)*1.0;
% import pressure for parasite currents
% filename = ['parasitic/pressure_j1.csv'];
% 
% P1 = importfile_pressure(filename);
% 
% filename = ['parasitic/pressure_j2.csv'];
% 
% P2 = importfile_pressure(filename);
% 
% filename = ['parasitic/pressure_j3.csv'];
% 
% P3 = importfile_pressure(filename);


load('pressures.mat')

P1=min(P1,Pmax);
P1=max(P1,Pmin);  

P2=min(P2,Pmax);
P2=max(P2,Pmin); 

P3=min(P3,Pmax);
P3=max(P3,Pmin); 

X = -2.5:5/(202-1):2.5;

plot(X,P1,'-r'); hold on;
plot(X,P2,'--b'); hold on;
plot(X,P3,'k');


h1=legend('$j_{max}=2$', ...
    '$j_{max}=3$', ...
    '$j_{max}=4$', ...
                     'Location','northwest'); 

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

axis square;
h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('$P$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');
xlim([-2.5 2.5]);
ylim([1 2.001]);