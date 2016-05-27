%%% plot 1D data:
close all;
clear;
clc;

% filename = ['results/Gas_Liq_Riemman.0020.dat'];
% [VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
% plot(VarName1,VarName2,'^g'); hold on;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Density = [-0.992304	1.24219;
% -0.342854	1.24096;
% -0.229797	0.9204;
% 0.0970929	0.9205;
% 0.10773	1.154;
% 0.72	1.154;
% 0.72	0.991482;
% 0.996596	0.990446
% ];
% 
% plot(Density(:,1),Density(:,2),'b'); hold on;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Alpha = [-0.999658	1.00235;
0.0928103	1.00363;
0.0967691	0.00128428;
0.995699	-5.03639e-06
];


plot(Alpha(:,1),Alpha(:,2),'b'); hold on;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% pressure =[-0.98626	2.75;
% -0.347581	2.75662;
% -0.231708	1.84243;
% 0.724	1.810;
% 0.727	-0.0123594;
% 1.0 0.0003
% ];
% 
% 
% plot(pressure(:,1),pressure(:,2),'b'); hold on;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% vel=[-1.00	0.000930336;
% -0.35345	0.000301188;
% -0.229193	0.509;
% 0.722	0.509;
% 0.725	0.00175492;
% 1.0	0
% ];
% 
% plot(vel(:,1),vel(:,2),'b'); hold on;ylim([0 0.62]);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
filename = ['Gas_Liq_Riemman_resolved.dat'];
[VarName1,VarName2,VarName3,VarName4,VarName5,VarName6,VarName7,VarName8,VarName9,VarName10,VarName11] = importfile_1D(filename);
%plot(VarName1,VarName5./VarName2,'or'); 
%plot(VarName1,VarName8,'or'); 
 plot(VarName1,VarName7,'or'); 
 VarName7 = max(VarName7,0.0);
 VarName7 = min(VarName7,1.0);
%plot(VarName1,VarName2,'or'); 
  %%'$j_max=8$', ...
h1=legend('$Exact$', ...
    '$Adapted$', ...
                     'Location','northeast'); 

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

axis square;
h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('$\alpha$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');