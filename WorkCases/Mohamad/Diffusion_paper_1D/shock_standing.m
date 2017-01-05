%% finds and compute the wiggle and thickness
clc;clear;close all;
N = [200 400 800 1600];
Cm =[0.1 0.5 1];
Wgl = zeros(4,3);
% load in the data
%% CASE 1:
for i=1:4
    figure(1)
    filename = ['results/standing_shock_' num2str(N(i)) '.0020.dat'];
    [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
    plot(X,pressure,'--'); hold on;
    Wgl(i,1) = max(alpha)-1;
end

h1=legend('$200$', ...
    '$400$', ...
    '$800$', ...
    '$1600$', ...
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
%axis([-1 1 -1.0 101]);

%% 2
% for i=1:4
%     figure(2)
%     filename = ['results/moving_interface_' num2str(N(i)) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     plot(X,alpha,'--'); hold on;
%     Wgl(i,2) = max(alpha)-1;
% end
%% 3
% for i=1:4
%     figure(3)
%     filename = ['results/moving_interface_' num2str(N(i)) '_2.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     plot(X,alpha,'--'); hold on;
%     Wgl(i,3) = max(alpha)-1;
% end
% for i=1,4
%     filename = ['results/moving_interface_' N(i) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     plot(X,alpha,'--'); hold on;
%     Wgl(i,4) = max(alpha)-1;
% end

%axis([-1 1 -1.0 101]);
% hold off;
% figure(5);
% Wgl = Wgl*100;
% 
% plot(Cm,Wgl(1,:),'r-*'); hold on;
% plot(Cm,Wgl(2,:),'b-*');
% plot(Cm,Wgl(3,:),'k-*'); 
% plot(Cm,Wgl(4,:),'g-*'); 
% 
% h1=legend('$200$', ...
%     '$400$', ...
%     '$800$', ...
%     '$1600$', ...
%       'Location','northeast'); 
% 
% set(h1,'Interpreter','latex');
% 
% set(gcf,'color','white');
% set(gca,'color','white');
% set(gcf,'InvertHardCopy','off');
% set(gca,'XMinorTick','on','YMinorTick','on');
% legend boxoff ;
% 
% axis square;
% h1 = xlabel('$C_{\alpha}$','Interpreter','TeX','fontsize',16);
% set(h1,'Interpreter','latex');
% 
% h1 = ylabel('$\%$ of max wiggle','Interpreter','TeX','fontsize',18);
% set(h1,'Interpreter','latex');