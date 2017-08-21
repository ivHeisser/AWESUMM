%% finds and compute the wiggle and thickness
clc;clear;close all;
N = [100 200 400];
Cm =[0.1 0.5 1];
Wgl = zeros(4,3);
% load in the data 0.02/0.1/0.2/1 ==> 01/05/10/20
%% CASE 1:
figure(1)
plot([-1 0 0 1],[1 1 0 0],'k-','Linewidth',3); hold on;
i=3;
filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
plot(X(1:8:end),alpha(1:8:end),'^','Linewidth',1.5, 'Color',[0 0.9 0.5],'MarkerFaceColor',[0 0.9 0.5]); hold on;
i=2;
filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
plot(X(1:4:end),alpha(1:4:end),'o','Linewidth',1.5,'Color',[1 0 0.25],'MarkerFaceColor',[1 0 0.25]); hold on;

i=1;
filename = ['results/moving_interface_10_20_' num2str(N(i)) '.0040.dat'];
[X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
plot(X(1:2:end),alpha(1:2:end),'s','Linewidth',1.5,'Color',[0 0 1],'MarkerFaceColor',[0 0 1]); hold on;

h1=legend('Exact','$400$', ...
    '$200$', ...
    '$100$', ...
    'Location','northeast');

set(h1,'Interpreter','latex');

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
set(h1,'Interpreter','latex');

h1 = ylabel('$\alpha$','Interpreter','TeX','fontsize',18);
set(h1,'Interpreter','latex');
axis([-1 1 -0.05 1.05]);

% %% 2
% for i=1:4
%     figure(2)
%     filename = ['results/moving_interface_' num2str(N(i)) '.0040.dat'];
%     [X rho1 rho2 rhou eng alpha pressure] = importfile_hyper(filename);
%     plot(X,alpha,'--'); hold on;
%     Wgl(i,2) = max(alpha)-1;
% end
% % 3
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
% 
% axis([-1 1 -1.0 101]);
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