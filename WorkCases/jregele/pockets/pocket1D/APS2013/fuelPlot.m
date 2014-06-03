% Create fuel plots comparing mass fractions between constant volume and
% constant pressure combustion.
set(0,'DefaultAxesFontName','Times')
set(0,'DefaultTextFontName','Times')

% Read in constant pressure data
M = csvread('../../pocket0D/isoBaric_T005.csv');
tcp = M(:,1);
Ycp = M(:,2);

% Read in constant volume data
M = csvread('../../pocket0D/isoChoric_T005.csv');
tcv = M(:,1);
Ycv = M(:,2);

% Read in small10 data
small10 = readMonitor('results/case2_3.small10.monitor.txt');
YpS10 = small10.Y./small10.Y(1);

% Read in pocket1D data
pocket1D = readMonitor('results/case2_3.pocket1D.monitor.txt');
Yp = pocket1D.Y./pocket1D.Y(1);

% Read in large10 data
large10 = readMonitor('results/case2_3.large10.monitor.txt');
YpL10 = large10.Y./large10.Y(1);


% Plot data
figure1 = figure(1)
clf
plot(small10.t,YpS10,'-b',pocket1D.t,Yp,'--r',...
     large10.t,YpL10,'-.g','LineWidth',1)
hold on
plot(tcp,Ycp,'-k',tcv,Ycv,'-k','LineWidth',1)
hold off
xlim([0, 3])
set(gca,'fontsize',18)
legh=legend('t_a = \tau / 10','t_a = \tau','t_a = 10 \tau')
set(legh,...
    'Position',[0.70 0.68 0.18 0.24],...
    'FontSize',16);
legend boxoff
xlabel('Time t','fontsize',18)
ylabel('Fuel Fraction Y','fontsize',18)

annotation(figure1,'textarrow',[0.54 0.395],[0.47 0.47],...
    'TextEdgeColor','none',...
    'FontSize',18,...
    'FontName','Times New Roman',...
    'String',{'Isobaric'});

annotation(figure1,'textarrow',[0.3 0.43],[0.32 0.32],...
    'TextEdgeColor','none',...
    'FontSize',18,...
    'FontName','Times New Roman',...
    'String',{'Isochoric'});

% Export figure
print -dpng -r300 figures/fuelPlot.png
print -dpdf -r600 figures/fuelPlot.pdf
!pdfcrop figures/fuelPlot.pdf figures/fuelPlot.pdf
