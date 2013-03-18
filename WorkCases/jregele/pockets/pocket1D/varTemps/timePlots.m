% Create time plots comparing centerline pressure between constant 
% volume and constant pressure combustion.

% Gas parameters
gamma = 1.2;
q=42;
p0 = 5;
rho0 = 1;
pMax = p0 + (gamma-1)*q*rho0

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
iStop = 750;
iStep = 10;
dt = 4E-3;
Mps = timeData('case2_3.small10.',iStart, iStop, iStep, dt);
pColumn=9;
Pps = Mps.center(:,pColumn);
PpsMean = Mps.mean(:,pColumn);
tps = Mps.center(:,1);

% Read in pocket1D data
dt = 4E-3;
Mp = timeData('case2_3.pocket1D.',iStart, iStop, iStep, dt);
Pp = Mp.center(:,pColumn);
PpMean = Mp.mean(:,pColumn);
tp = Mp.center(:,1);

% Read in large10 data
dt = 4E-2;
Mpl = timeData('case3_3.large10.',0, 375, 5, dt);
Ppl = Mpl.center(:,pColumn);
PplMean = Mpl.mean(:,pColumn);
tpl = Mpl.center(:,1);


% Center plot of pressure
figure2 = figure(2)
clf
hold on
plot(tps,Pps,'--b',tp,Pp,'-.g',tpl,Ppl,':r','LineWidth',2)
plot(tcv,Pcv,'-k',tcp,Pcp,'-k','Linewidth',2)
hold off
xlim([0, 8])
ylim([4.5, 14])
set(gca,'fontsize',18)
legend1 = legend('t_a = \tau / 10','t_a = \tau','t_a = 10 \tau','Location','NorthEast')
set(legend1,...
    'Position',[0.67 0.15 0.1 0.26],'fontsize',18);
legend boxoff
xlabel('Time t','fontsize',18)
ylabel('Center P','fontsize',18)

print '-dpng' '-r300' 'figures/centerPressure.png'
print '-dpdf' '-r600' 'figures/centerPressure.pdf'
!pdfcrop 'figures/centerPressure.pdf' 'figures/centerPressure.pdf'



% Center plot of pressure
figure3 = figure(3)
clf
hold on
plot(tps,PpsMean,'--b',tp,PpMean,'-.g',tpl,PplMean,':r','LineWidth',2)
plot(tcv,Pcv,'-k',tcp,Pcp,'-k','Linewidth',2)
hold off
xlim([0, 8])
ylim([4.5, 14])
set(gca,'fontsize',18)
legend2=legend('t_a = \tau / 10','t_a = \tau','t_a = 10 \tau','Location','NorthEast')
set(legend2,...
    'Position',[0.66 0.63 0.25 0.26],'fontsize',16);
legend boxoff

xlabel('Time t','fontsize',18)
ylabel('Mean Pocket P','fontsize',18)
print '-dpng' '-r300' 'figures/meanPressure.png'
print '-dpdf' 'figures/meanPressure.pdf'
!pdfcrop 'figures/meanPressure.pdf' 'figures/meanPressure.pdf'

