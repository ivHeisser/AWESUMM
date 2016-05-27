%%% plot 1D data:
close all;
clear;
clc;
format long;
filename = ['results/Advection_problem_puniform.0000.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
exactT0 = VarName9;

filename = ['results/Advection_problem_puniform.0020.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
plot(VarName1,abs(VarName9-exactT0)./exactT0,'^b'); hold on;
% plot(VarName1,abs(VarName8-1.0),'^g'); hold on;
% VarName2(3:98) = 1.0;
% plot(VarName1,VarName2,'^b'); hold on;

filename = ['results/Advection_problem_padaptive.0000.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
exactT0 = VarName9;
filename = ['results/Advection_problem_padaptive.0020.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
%VarName2(3:57) = 1.0;
plot(VarName1,abs(VarName9-1.0),'or'); 
% plot(VarName1,abs(VarName8-1.0),'or'); hold on;
% plot(VarName1,VarName2,'or'); hold on;

  %%'$j_max=8$', ...
h1=legend('Uniform', ...
    'Adapted', ...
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

h1 = ylabel('$| T-T_0 |$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');

%  h1 = ylabel('$\rho$','Interpreter','TeX','fontsize',18);
%  set(h1,'Interpreter','latex');