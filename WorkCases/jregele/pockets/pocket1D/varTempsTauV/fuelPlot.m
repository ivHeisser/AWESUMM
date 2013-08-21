% Create fuel plots comparing mass fractions between constant volume and
% constant pressure combustion.

% Heat of reaction
q=42;
rho0=1;
gamma=1.2;

% T=80 -----------------------------------------------------
% Read in constant pressure data
M = csvread('../../pocket0D/isoChoric_T080.csv');
tcv80 = M(:,1);
Ycv80 = M(:,2);
nt80 = length(tcv80);
% p0 = 80;
% rho0 = 1;
% Pcv = p0 + (gamma-1)*q*rho0.*(1-Ycv80);
% PcvMax = max(Pcv);
% PiCv = (Pcv-p0)./(PcvMax-p0);
% 
% figure(3)
% plot(Ycv80,PiCv)


% T=infinity
tinf=tcv80;
B=10;
Yinf=exp(-B.*tinf);

% T=10 -----------------------------------------------------
% Read in constant pressure data
M = csvread('../../pocket0D/isoBaric_T010.csv');
tcp10 = M(:,1);
Ycp10 = M(:,2);

% Read in constant volume data
M = csvread('../../pocket0D/isoChoric_T010.csv');
tcv10 = M(:,1);
Ycv10 = M(:,2);
nt10 = length(tcv10)


% T=5 -----------------------------------------------------
% Read in constant pressure data
M = csvread('../../pocket0D/isoBaric_T005.csv');
tcp5 = M(:,1);
Ycp5 = M(:,2);

% Read in constant volume data
M = csvread('../../pocket0D/isoChoric_T005.csv');
tcv5 = M(:,1);
Ycv5 = M(:,2);
nt5 = length(tcv5)



% % Read in small10 data
% small10 = readMonitor('results/case2_3.small10.monitor.txt');
% YpS10 = small10.Y./small10.Y(1);
% 
% % Read in pocket1D data
% pocket1D = readMonitor('results/case2_3.pocket1D.monitor.txt');
% Yp = pocket1D.Y./pocket1D.Y(1);
% 
% % Read in large10 data
% large10 = readMonitor('results/case2_3.large10.monitor.txt');
% YpL10 = large10.Y./large10.Y(1);

% T=3 -----------------------------------------------------
% Read in constant pressure data
M = csvread('../../pocket0D/isoBaric_T003.csv');
tcp3 = M(:,1);
Ycp3 = M(:,2);

% Read in constant volume data
M = csvread('../../pocket0D/isoChoric_T003.csv');
tcv3 = M(:,1);
Ycv3 = M(:,2);
nt3 = length(tcv3)

% T=2 -----------------------------------------------------
% Read in constant pressure data
M = csvread('../../pocket0D/isoBaric_T002.csv');
tcp2 = M(:,1);
Ycp2 = M(:,2);

% Read in constant volume data
M = csvread('../../pocket0D/isoChoric_T002.csv');
tcv2 = M(:,1);
Ycv2 = M(:,2);
nt2 = length(tcv2)


% Plot data on log scale
figure1 = figure(1)
clf
%plot(small10.t,YpS10,'-b',pocket1D.t,Yp,'--r',...
%     large10.t,YpL10,'-.g','LineWidth',1)
semilogx(tcv2(2:nt2),Ycv2(2:nt2),'-k',tcv3(2:nt3),Ycv3(2:nt3),'-b',...
    tcv5(2:nt5),Ycv5(2:nt5),'-r',tcv10(2:nt10),Ycv10(2:nt10),'-g',...
    tcv80(2:nt80),Ycv80(2:nt80),'-m',tinf,Yinf,'--k','LineWidth',2)
hold on
%semilogx(tcv2(2:nt2),Ycv2(2:nt2),'-k',tcv3(2:nt3),Ycv3(2:nt3),'-b',...
%    tcv5(2:nt5),Ycv5(2:nt5),'-r',tcv10(2:nt10),Ycv10(2:nt10),'-g',...
%    tcv80(2:nt80),Ycv80(2:nt80),'-m','LineWidth',2)
%semilogx(tcp2,Ycp2,'--k',tcp3,Ycp3,'--b',tcp5,Ycp5,'--r',tcp10,Ycp10,'--g','LineWidth',2)
hold off
%xlim([0, 3])
ylim([0, 1])
set(gca,'fontsize',18)
legh=legend('$T=2$','$T=3$','$T=5$','$T=10$','$T=80$','$T\rightarrow \infty$','Location','SouthWest');
set(legh,'Interpreter','Latex')
%     'Position',[0.70 0.68 0.18 0.24],...
%     'FontSize',18);
%legend boxoff
xlabel('Time $t$','fontsize',18,'Interpreter','Latex')
ylabel('Fuel Fraction Y','fontsize',18)
box on

% annotation(figure1,'textarrow',[0.54 0.395],[0.47 0.47],...
%     'TextEdgeColor','none',...
%     'FontSize',18,...
%     'FontName','Times New Roman',...
%     'String',{'Isobaric'});
% 
% annotation(figure1,'textarrow',[0.3 0.43],[0.32 0.32],...
%     'TextEdgeColor','none',...
%     'FontSize',18,...
%     'FontName','Times New Roman',...
%     'String',{'Isochoric'});
% 
% Export figure
print -dpng -r300 figures/fuelPlotLog.png
print -dpdf -r600 figures/fuelPlotLog.pdf
!pdfcrop figures/fuelPlotLog.pdf figures/fuelPlotLog.pdf


% Find auto-ignition times
tau80= tau(tcv80,Ycv80)
tau10= tau(tcv10,Ycv10)
tau5 = tau(tcv5, Ycv5)
tau3 = tau(tcv3, Ycv3)
tau2 = tau(tcv2, Ycv2)

% Find half-reaction times
tauHR80 = tauReact(tcv80,Ycv80)
tauHR10= tauReact(tcv10,Ycv10)
tauHR5 = tauReact(tcv5, Ycv5)
tauHR3 = tauReact(tcv3, Ycv3)
tauHR2 = tauReact(tcv2, Ycv2)

% Renormalize times
tcp3 = tcp3./tau3;
tcv3 = tcv3./tau3;
tcp5 = tcp5./tau5;
tcv5 = tcv5./tau5;
tcp2 = tcp2./tau2;
tcv2 = tcv2./tau2;
tcp10= tcp10./tau10;
tcv10= tcv10./tau10;
tcv80= tcv80./tau80;

% Plot normalized data
figure2 = figure(2)
clf
%plot(small10.t,YpS10,'-b',pocket1D.t,Yp,'--r',...
%     large10.t,YpL10,'-.g','LineWidth',1)
hold on
plot(tcv2,Ycv2,'-k',tcv3,Ycv3,'-b',tcv5,Ycv5,'-r',tcv10,Ycv10,'-g',tcv80,Ycv80,'-m','LineWidth',2)
%plot(tcp2,Ycp2,'--k',tcp3,Ycp3,'--b',tcp5,Ycp5,'--r',tcp10,Ycp10,'--g','LineWidth',2)
hold off
xlim([0, 3])
ylim([0, 1])
set(gca,'fontsize',18)
legh2=legend('T=2','T=3','T=5','T=10','T=80');
set(legh2,'Interpreter','Latex')
%     'Position',[0.70 0.68 0.18 0.24],...
%     'FontSize',18);
%legend boxoff
xlabel('Time $t/\tau_v$','fontsize',18,'Interpreter','Latex')
ylabel('Fuel Fraction Y','fontsize',18)
box on

% annotation(figure1,'textarrow',[0.54 0.395],[0.47 0.47],...
%     'TextEdgeColor','none',...
%     'FontSize',18,...
%     'FontName','Times New Roman',...
%     'String',{'Isobaric'});
% 
% annotation(figure1,'textarrow',[0.3 0.43],[0.32 0.32],...
%     'TextEdgeColor','none',...
%     'FontSize',18,...
%     'FontName','Times New Roman',...
%     'String',{'Isochoric'});
% 
% Export figure
print -dpng -r300 figures/fuelPlot.png
print -dpdf -r600 figures/fuelPlot.pdf
!pdfcrop figures/fuelPlot.pdf figures/fuelPlot.pdf
