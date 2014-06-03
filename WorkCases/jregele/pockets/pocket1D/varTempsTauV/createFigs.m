function nFig = createFigs(dataObj)


% Extract variables to plot
x= dataObj.x;
t = dataObj.t;
tmin = dataObj.tmin;
tmax = dataObj.tmax
rho = dataObj.rho;
p = dataObj.p;
Pi = dataObj.Pi;
u = dataObj.u;
Y = dataObj.Y;
temp = dataObj.temp;
mach = dataObj.mach;
rhoYt = dataObj.rhoYt;
Yt = dataObj.Yt;


[xx, tt]=meshgrid(x,t);
figNum=1;
%y=10.*(sign(x+0.5)-sign(x-0.5))-1;
nc=20;

cmap = 'default';
%cmap = 'copper';
%cmap = 'gray';


% Pressure
nFig.p = figNum;
figure(figNum)
figNum=figNum+1;
contourf(xx,tt,p,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
%title('Pressure p')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
set(h, 'YTickLabel', num2str(get(h, 'YTick')', '%.1f'));


% Normalized Pressure Pi
nFig.Pi = figNum;
figure(figNum)
figNum=figNum+1;
contourf(xx,tt,Pi,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
title('Not to be used')
h1=colorbar;
caxis([0 1])
set(h1, 'YTickLabel', num2str(get(h1, 'YTick')', '%.1f'));
set(h1,'fontsize',20)



% 
% 
% Velocity
figure(figNum)
nFig.u = figNum;
figNum=figNum+1;
contourf(xx,tt,u,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
%title('Velocity u')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
%caxis([0, 1.0])
set(h, 'YTickLabel', num2str(get(h, 'YTick')', '%.1f'));

% 
% Fuel Mass Fraction
figure(figNum)
nFig.Y = figNum;
figNum=figNum+1;
contourf(xx,tt,Y,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
%title('Fuel Fraction Y')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
set(h, 'YTickLabel', num2str(get(h, 'YTick')', '%.1f'));


% 
% rho
figure(figNum)
nFig.rho = figNum;
figNum=figNum+1;
contourf(xx,tt,rho,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
%title('Density')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
set(h, 'YTickLabel', num2str(get(h, 'YTick')', '%.1f'));


% 
% Mach number
figure(figNum)
nFig.mach = figNum;
figNum=figNum+1;
contourf(xx,tt,mach,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
%title('Mach Number')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
set(h, 'YTickLabel', num2str(get(h, 'YTick')', '%.2f'));


% 
% Temperature
figure(figNum)
nFig.temp = figNum;
figNum=figNum+1;
contourf(xx,tt,temp,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('$x/L$','Interpreter','Latex')
ylabel('$t/\tau_v$','Interpreter','Latex')
%title('Temperature T')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)

