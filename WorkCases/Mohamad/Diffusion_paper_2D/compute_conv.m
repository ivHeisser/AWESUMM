clc;clear;close all; format long;
NoF = 401;
A = zeros(1,NoF);
for I=1:1:NoF
    filename = ['Mass_conservation/mass_cons.' num2str(I) '.csv'];
    A(I) = importfile_integrated(filename);
end
A(1:NoF) = abs((A(1:NoF) - A(1))./A(1)*100);

semilogy([0:0.05:20],A(1:NoF),'-','linewidth',1.8); hold on;
%yticks([1E-5 1E-4 1E-3 1E-2 1E-1 1]);

xlabel('Time','FontSize',18,'FontWeight','bold','Interpreter','latex');
ylabel('Error $(\%)$','FontSize',18,'FontWeight','bold','Interpreter','latex');

set(gca,'fontsize',16);
set(gcf,'color','w');

axis ([0 20 1E-5 1]);