%%% plot 1D data:
close all;
clear;
clc;

filename = ['results/Colonius_Shock_bubble1D_steepen_adapted.0450.dat'];
[VarName1,VarName2,VarName4,VarName5,VarName7,VarName8] = importfile_1D(filename);
plot(VarName1,VarName2,'^g'); hold on;

filename = ['results/Colonius_Shock_bubble1D_no_steepen.0450.dat'];
[VarName1,VarName2,VarName4,VarName5,VarName7,VarName8] = importfile_1D(filename);
plot(VarName1,VarName2,'or'); 

  %%'$j_max=8$', ...
h1=legend('Steepened', ...
    'Not-steepened', ...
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

h1 = ylabel('$\rho$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');