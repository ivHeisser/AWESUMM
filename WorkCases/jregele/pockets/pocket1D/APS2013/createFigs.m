function nFig = createFigs(dataObj)


% Extract variables to plot
x= dataObj.x;
t = dataObj.t;
tmin = dataObj.tmin;
tmax = dataObj.tmax;
rho = dataObj.rho;
p = dataObj.p;
u = dataObj.u;
Y = dataObj.Y;
temp = dataObj.temp;
mach = dataObj.mach;
rhoYt = dataObj.rhoYt;
Yt = dataObj.Yt;

[xx, tt]=meshgrid(x,t);
figNum=1;
%y=10.*(sign(x+0.5)-sign(x-0.5))-1;
nc=64;

% Plot info
cmap = 'default';
tmax = 3;
p0 = min(min(p));
p = p./p0;


% Pressure
nFig.p = figNum;
figure(figNum)
figNum=figNum+1;
contourf(xx,tt,p,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('x/L')
ylabel('t')
%title('Pressure p')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
%caxis([1, 6])
% print -dpdf -r600 xtPressure2D.pdf
% !pdfcrop --resolution 300 xtPressure2D.pdf xtPressure2D.pdf
% colormap('default')
% print -dpng -r300 xtPressure2Dc.png
% 
% 
% Velocity
figure(figNum)
nFig.u = figNum;
figNum=figNum+1;
contourf(xx,tt,u,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('x')
ylabel('t')
%title('Velocity u')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
%caxis([0, 1.0])

%print -dpng -r200 xtVelocity2D.png
%print -dpdf -r300 xtVelocity2D.pdf
%!pdfcrop --resolution 300 xtVelocity2D.pdf xtVelocity2D.pdf
% 
% Fuel Mass Fraction
figure(figNum)
nFig.Y = figNum;
figNum=figNum+1;
contourf(xx,tt,Y,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('x')
ylabel('t')
%title('Fuel Fraction Y')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
% hold on
% plot(x,y,'-w','LineWidth',2)
% hold off
% print -dpng -r200 xtMomentum2D.png
% print -dpdf -r300 xtMomentum2D.pdf
% !pdfcrop --resolution 300 xtMomentum2D.pdf xtMomentum2D.pdf
% 
% rho
figure(figNum)
nFig.rho = figNum;
figNum=figNum+1;
contourf(xx,tt,rho,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('x')
ylabel('t')
%title('Density')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
% caxis([1, 3.3])
% hold on
% plot(x,y,'-w','LineWidth',2)
% hold off
% print -dpng -r200 xtDensity2D.png
% print -dpdf -r300 xtDensity2D.pdf
% !pdfcrop --resolution 300 xtDensity2D.pdf xtDensity2D.pdf
% 
% Mach number
figure(figNum)
nFig.mach = figNum;
figNum=figNum+1;
contourf(xx,tt,mach,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('x')
ylabel('t')
%title('Mach Number')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
% caxis([0, 1])
% hold on
% plot(x,y,'-w','LineWidth',2)
% hold off
% print -dpng -r200 xtMach2D.png
% print -dpdf -r300 xtMach2D.pdf
% !pdfcrop --resolution 300 xtMach2D.pdf xtMach2D.pdf
% 
% Temperature
figure(figNum)
nFig.temp = figNum;
figNum=figNum+1;
contourf(xx,tt,temp,nc,'LineColor','none')
ylim([tmin, tmax])
set(gca,'fontsize',20)
xlabel('x')
ylabel('t')
%title('Temperature T')
h=colorbar;
colormap(cmap);
set(h,'fontsize',20)
% caxis([0, 0.52])
% hold on
% plot(x,y,'-w','LineWidth',2)
% hold off
% print -dpng -r200 xtEntropy2D.png
% print -dpdf -r300 xtEntropy2D.pdf
% !pdfcrop --resolution 300 xtEntropy2D.pdf xtEntropy2D.pdf
% 

