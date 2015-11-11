%%% plot 1D data:
close all;
clear;
clc;

filename = ['results/Advection_problem_400.0020.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
plot(VarName1,VarName2,'^g'); hold on;

filename = ['results/Advection_problem_unresolved.0020.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
plot(VarName1,VarName2,'or'); 

  %%'$j_max=8$', ...
h1=legend('$Nx=400$', ...
    '$j_{max}=8$', ...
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