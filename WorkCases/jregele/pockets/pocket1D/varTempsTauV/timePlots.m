% Create time plots comparing centerline pressure between constant 
% volume and constant pressure combustion.

% Gas parameters
gamma = 1.2;
q=42;
p0 = 5;
rho0 = 1;
pMax = p0 + (gamma-1)*q*rho0
tau = 0.82916;

% Read in constant volume data
M = csvread('../../pocket0D/isoChoric_T005.csv');
tcv = M(:,1);
Ycv = M(:,2);
Pcv = p0 + (gamma-1)*q*rho0*(1-Ycv);


% Create Constant pressure data
tcp = tcv;
Pcp = tcp.*0+p0;

% Read in small10 data
iStart = 0;
iStop = 800;
iStep = 10;
dt = 5E-3;
Mps = timeData('T05/results/T05.r1e-1.',iStart, iStop, iStep, dt);
pColumn=9;
Pps = Mps.center(:,pColumn);
PpsMean = Mps.mean(:,pColumn);
tps = Mps.center(:,1);
rhops = Mps.mean(:,2);
Yps = Mps.mean(:,5)./rhops;

% Read in pocket1D data
dt = 4E-2;
iStart = 0;
iStop = 200;
iStep = 5;
Mp = timeData('T05/results/T05.r1e0.',iStart, iStop, iStep, dt);
%Mp = timeData('../cases3_2/results/case2_3.pocket1D',iStart, iStop, iStep, dt);
Pp = Mp.center(:,pColumn);
PpMean = Mp.mean(:,pColumn);
tp = Mp.center(:,1);
rhop = Mp.mean(:,2);
Yp = Mp.mean(:,5)./rhop;

% Read in large10 data
dt = 5E-2;
Mpl = timeData('T05/results/T05.r1e+1.',0, 300, 5, dt);
Ppl = Mpl.center(:,pColumn);
PplMean = Mpl.mean(:,pColumn);
tpl = Mpl.center(:,1);
rhopl = Mpl.mean(:,2);
Ypl = Mpl.mean(:,5)./rhopl;


% % Center plot of pressure
% figure2 = figure(2)
% clf
% hold on
% plot(tps,Pps,'--b',tp,Pp,'-.g',tpl,Ppl,':r','LineWidth',2)
% plot(tcv,Pcv5,'-k',tcp,Pcp,'-k','Linewidth',2)
% hold off
% xlim([0, 8])
% ylim([4.5, 14])
% set(gca,'fontsize',18)
% legend1 = legend('t_a = \tau / 10','t_a = \tau','t_a = 10 \tau','Location','NorthEast')
% set(legend1,...
%     'Position',[0.67 0.15 0.1 0.26],'fontsize',18);
% legend boxoff
% xlabel('Time t','fontsize',18)
% ylabel('Center P','fontsize',18)
% 
% print '-dpng' '-r300' 'figures/centerPressure.png'
% print '-dpdf' '-r600' 'figures/centerPressure.pdf'
% !pdfcrop 'figures/centerPressure.pdf' 'figures/centerPressure.pdf'

% Normalize times
tps=tps./tau;
tp=tp./tau;
tpl=tpl./tau;
tcv=tcv./tau;
tcp=tcp./tau;


% Mean pressure
figure1 = figure(1)
clf
hold on
plot(tps,PpsMean,'--b',tp,PpMean,'-.g',tpl,PplMean,':r','LineWidth',2)
plot(tcv,Pcv,'-k',tcp,Pcp,'-k','Linewidth',2)
hold off
xlim([0, 8])
ylim([4.5, 14])
set(gca,'fontsize',18)
legend2=legend('$t_a = \tau / 10$','$t_a = \tau$','$t_a = 10 \tau$','Location','NorthEast')
set(legend2,...
    'Position',[0.66 0.63 0.25 0.26],'fontsize',16,'Interpreter','Latex');
legend boxoff
box on
xlabel('Time $t/\tau_v$','fontsize',18,'Interpreter','Latex')
ylabel('Mean Pocket P','fontsize',18)
print '-dpng' '-r300' 'figures/meanPressure.png'
print '-dpdf' 'figures/meanPressure.pdf'
!pdfcrop 'figures/meanPressure.pdf' 'figures/meanPressure.pdf'

% Mean pressure vs Y
figure2 = figure(2)
clf
hold on
plot(Yps,PpsMean,'--b',Yp,PpMean,'-.g',Ypl,PplMean,':r','LineWidth',2)
plot(Ycv,Pcv,'-k',Ycv,Pcp,'-k','Linewidth',2)
hold off
xlim([0, 1])
ylim([4.5, 14])
set(gca,'fontsize',18)
legend2=legend('$t_a = \tau / 10\,$','$t_a = \tau$','$t_a = 10 \tau$','Location','NorthEast')
%set(legend2,...
%    'Position',[0.66 0.63 0.25 0.26],'fontsize',16);
set(legend2,'Interpreter','Latex')
%legend boxoff
box on
% Create arrow
annotation(figure2,'textarrow',[0.4 0.32],...
    [0.7 0.7],'fontsize',16,'String',{'Isochoric'});
annotation(figure2,'textarrow',[0.31 0.27],...
    [0.25 0.16],'FontSize',16,'String',{'Isobaric'});
xlabel('Fuel Fraction $Y$','fontsize',18,'Interpreter','Latex')
ylabel('Mean Pocket P','fontsize',18)
print '-dpng' '-r300' 'figures/meanPressureY.png'
print '-dpdf' 'figures/meanPressureY.pdf'
!pdfcrop 'figures/meanPressureY.pdf' 'figures/meanPressureY.pdf'

% Mean Pi calculation
PiPs = (PpsMean-p0)./(pMax-p0);
PiP  = (PpMean-p0)./(pMax-p0);
PiPl = (PplMean-p0)./(pMax-p0); 
PiCv = (Pcv-p0)./(pMax-p0);
PiCp = Pcp.*0.0;

% Mean Pi
figure3 = figure(3)
clf
hold on
plot(tps,PiPs,'--b',tp,PiP,'-.g',tpl,PiPl,':r','LineWidth',2)
plot(tcv,PiCv,'-k',tcp,PiCp,'-k','Linewidth',2)
hold off
xlim([0, 5])
ylim([0, 1])
set(gca,'fontsize',18)
legend2=legend('$t_a = \tau / 10$','$t_a = \tau$','$t_a = 10 \tau$','Location','NorthEast')
% set(legend2,...
%     'Position',[0.66 0.63 0.25 0.26],'fontsize',16,'Interpreter','Latex');
set(legend2,'fontsize',16,'Interpreter','Latex');
%legend boxoff
box on
xlabel('Time $t/\tau_v$','fontsize',18,'Interpreter','Latex')
ylabel('Mean Pocket P','fontsize',18)
print '-dpng' '-r300' 'figures/meanPi_T5.png'
print '-dpdf' 'figures/meanPi_T5.pdf'
!pdfcrop 'figures/meanPi_T5.pdf' 'figures/meanPi_T5.pdf'

% Mean pressure vs Y
figure4 = figure(4)
clf
hold on
plot(Yps,PiPs,'--b',Yp,PiP,'-.g',Ypl,PiPl,':r','LineWidth',2)
plot(Ycv,PiCv,'-k',Ycv,PiCp,'-k','Linewidth',2)
hold off
xlim([0, 1])
ylim([0, 1])
set(gca,'fontsize',18)
legend2=legend('$t_a = \tau / 10\,$','$t_a = \tau$','$t_a = 10 \tau$','Location','NorthEast')
%set(legend2,...
%    'Position',[0.66 0.63 0.25 0.26],'fontsize',16);
set(legend2,'Interpreter','Latex')
%legend boxoff
box on
% Create arrow
annotation(figure4,'textarrow',[0.4 0.32],...
    [0.72 0.72],'fontsize',16,'String',{'Isochoric'});
annotation(figure4,'textarrow',[0.31 0.27],...
    [0.2 0.11],'FontSize',16,'String',{'Isobaric'});
xlabel('Fuel Fraction $Y$','fontsize',18,'Interpreter','Latex')
ylabel('Mean Pocket P','fontsize',18)
print '-dpng' '-r300' 'figures/meanPiY_T5.png'
print '-dpdf' 'figures/meanPiY_T5.pdf'
!pdfcrop 'figures/meanPiY_T5.pdf' 'figures/meanPiY_T5.pdf'
