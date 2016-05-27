%%% plot 1D data:
close all;
clear;
clc;

filename = ['Advection_problem_unresolved.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
plot(VarName1,abs(VarName5./VarName2-1.0),'^g'); hold on;
% plot(VarName1,abs(VarName8-1.0),'^g'); hold on;
% VarName2(3:98) = 1.0;
% plot(VarName1,VarName2,'^b'); hold on;

filename = ['Advection_problem_resolved.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
%VarName2(3:57) = 1.0;
plot(VarName1,abs(VarName5./VarName2-1.0),'or'); 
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

h1 = ylabel('$| u-u_0 |$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');

%  h1 = ylabel('$\rho$','Interpreter','TeX','fontsize',18);
%  set(h1,'Interpreter','latex');