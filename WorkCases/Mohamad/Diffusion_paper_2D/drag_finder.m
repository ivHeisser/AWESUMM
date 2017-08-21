%% find drag data
clc;clear;close all;format long;
N = 400;
dt = 0.05;
D = zeros(2,N);

for (i=0:1:N)
    filename = ['Drag_data/drag_data.' num2str(i) '.csv'];
    [D(1,i+1) D(2,i+1)] = import_drag(filename);
    
end

u_bar(1:N) = D(2,1:N)./D(1,1:N);

a_bar = zeros(1,N);
for (i=0:1:N-1)
    a_bar(1,i+1) = (D(2,i+2) - D(2,i+1))./dt;
end

a_bar = a_bar./D(1,1:N);

m = pi/4*828.904;
ug = 0.658;
rhog = 2.12;

Cd(1:N) = abs((m*a_bar(1,1:N))./(0.5*rhog*(ug - u_bar(1:N)).^2));

T = linspace(-0.1,7,400);
plot(T,Cd); hold on;
load('meng_data.mat');
plot(VarName1,VarName2,'ro','MarkerSize', 8);

xlabel('$t_{a}$','FontSize',18,'FontWeight','bold','Interpreter','latex');
ylabel('$C_D$','FontSize',18,'FontWeight','bold','Interpreter','latex');
    
    set(gca,'fontsize',16);
    legend boxoff;
    set(gcf,'color','w');
    hc = legend('Present study','WENO-5 (Meng and Colonius, 2015)');%,'$j_{max}=8$');
    set(hc,'Interpreter','latex', 'Location','northeast');
    legend boxoff; grid off;
axis([0 7 0 6])    
%plot(D(1,1:N))