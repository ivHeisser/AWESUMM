clear, clc
set(0,'DefaultAxesFontName','Times')
set(0,'DefaultAxesFontSize',24)
set(0,'DefaultTextFontName','Times')
set(0,'DefaultTextFontSize',24)


% Read all 1-D files and create x-t diagram

% File information
iStart=0;
iEnd=1300;
iStep = 1;
baseName = 'data600x120.1D/data600x120.1D';

% Timestep from simulation
dt=0.02;

% Get meta data 
iStr = sprintf('%04d',iStart);
testFile = [baseName,'.',iStr,'.csv'];
M=csvread(testFile);
[Nx, dum] = size(M);
x=M(1:Nx,1);


% Create 2D arrays
Nt = (iEnd-iStart)/iStep+1;
Rho=zeros(Nt,Nx);
Fuel=Rho;
Reaction=Rho;
Temperature=Rho;
rhoU=Rho;
Pressure=Rho;



% Read data into 2-D arrays
k=0;
for i=iStart:iStep:iEnd
    k=k+1;
    iStr = sprintf('%04d',i);
    fileName = [baseName,'.',iStr,'.csv'];
    M=csvread(fileName);

    Rho(k,1:Nx)=M(1:Nx,2);
    Fuel(k,1:Nx)=M(1:Nx,3);
    Reaction(k,1:Nx)=M(1:Nx,4);
    Temperature(k,1:Nx)=M(1:Nx,5);
    rhoU(k,1:Nx)=M(1:Nx,6);
    Pressure(k,1:Nx)=M(1:Nx,7);

    t(k)=i*dt;
end
Nt = k;

Yf=Fuel./Rho;
U = rhoU./Rho;
V = U.*0+1.0;
cSound = sqrt(Temperature);



% Find reaction front
k=0;
for i=550:5:iEnd 

% Take mean value approach
    [xT,cT] = xHalf3(Yf(i,1:Nx),x,cSound);
    xTemp = mean(xT);
    cTemp = mean(cT);
    tTemp = t(i);

    % Add values to array
    if (k==0)
        xHalf1 = xTemp;
        tHalf1 = tTemp;
        cHalf1 = cTemp;
    else
        xHalf1 = [xHalf1, xTemp];
        tHalf1 = [tHalf1, tTemp];
        cHalf1 = [cHalf1, cTemp];
    end
    k=k+1;

    clear xTemp
    clear tTemp
end

%[fitresult, gof] = fitData(xHalf1, tHalf1)
%xSmooth = smooth(tHalf1,xHalf1,0.1,'loess');
xSmooth = smooth(tHalf1,xHalf1);
%sp = spaps(tHalf1,xHalf1,1e-2)

figure(5)
plot(xHalf1,tHalf1,'xr',xSmooth,tHalf1,'-k')
% hold on
% plot(tHalf1,uS)
% hold off


figure(6)
uS = transpose(gradient(xSmooth,tHalf1));
%plot(tHalf1,uS)
plot(tHalf1,cHalf1./uS,'-k','LineWidth',1)
xlim([10,26])
set(gca,'Xtick',[10:2:26])
grid on
xlabel('Time $t$','Interpreter','Latex')
ylabel('$t_h/t_a$','Interpreter','Latex')
print -dpdf -r600 tRatio.pdf


[X,Y]=meshgrid(x,t);
nc = 20;

% Get shock lines
dU = abs(gradient(U));
k=0;
xTemp=zeros(1,Nx*Nt);
tTemp=xTemp;
for i=1:Nx
    for j=1:Nt
        if (dU(j,i) > 0.07) 
            k=k+1;
            xTemp(k)=x(i);
            tTemp(k)=t(j);
        end
    end
end
xS=zeros(1,k);
tS=xS;
xS=xTemp(1:k);
tS=tTemp(1:k);

% Setup quiver grid
ng=14;
dx=(max(x)-min(x))/ng;
dt=(max(t)-min(t))/ng;
xx=min(x)+dx:dx:max(x)-dx;
tt=min(t)+dt:dt:max(t)-dt;
% interpolate to new grid
[XX,YY]=meshgrid(xx,tt);
UI = interp2(X,Y,U,XX,YY);
VI = UI*0.0+1.0;

colormap gray
cmap= colormap;

fsize = 24;

figure(1)
contourf(X,Y,Yf,nc,'LineColor','none')
set(gca,'Fontsize',fsize)
caxis([0, 1]) 
%title('Fuel Mass Fraction')
h=colorbar
set(h,'Fontsize',fsize)
colormap(cmap)
xlabel('$x$','Interpreter','Latex','Fontsize',fsize)
ylabel('$t$','Interpreter','Latex','Fontsize',fsize)
hold on 
plot(xS,tS,'.g','MarkerSize',5)
quiver(XX,YY,UI,VI,'Color',[1 0 0],'AutoScaleFactor',0.6,'Markersize',5,'Linewidth',2)
hold off
print -dpng -r600 fuelXt.png
%!convert fuelXt.png eps3:fuelXt.eps

cmap = flipud(cmap);

figure(2)
contourf(X,Y,Temperature,nc,'LineColor','none')
set(gca,'Fontsize',fsize)
%title('Temperature')
h=colorbar
set(h,'Fontsize',fsize)
colormap(cmap)
caxis([1, 14]) 
xlabel('$x$','Interpreter','Latex','Fontsize',fsize)
ylabel('$t$','Interpreter','Latex','Fontsize',fsize)
hold on 
plot(xS,tS,'.g','MarkerSize',5)
quiver(XX,YY,UI,VI,'Color',[1 0 0],'AutoScaleFactor',0.6,'Markersize',5,'Linewidth',2)
% print -dpdf -r600 temperatureXt.pdf
% !pdfcrop temperatureXt.pdf
hold off
print -dpng -r600 temperatureXt.png
%!convert temperatureXt.png eps3:temperatureXt.eps


figure(3)
logP=log2(Pressure);
contourf(X,Y,logP,nc,'LineColor','none')
set(gca,'Fontsize',fsize)
%title('Pressure')
h=colorbar
set(h,'Fontsize',fsize)
colormap(cmap)
xlabel('$x$','Interpreter','Latex','Fontsize',fsize)
ylabel('$t$','Interpreter','Latex','Fontsize',fsize)
hold on 
plot(xS,tS,'.g','MarkerSize',5)
quiver(XX,YY,UI,VI,'Color',[1 0 0],'AutoScaleFactor',0.6,'Markersize',5,'Linewidth',2)
hold off
print -dpng -r600 pressureXt.png

%cmap = flipud(cmap);

figure(4)
Reaction = Reaction+1E-3;
logReac = log10(Reaction);
contourf(X,Y,logReac,nc,'LineColor','none')
set(gca,'Fontsize',fsize)
%title('log_{10} Reaction')
h=colorbar
set(h,'Fontsize',fsize)
colormap(cmap)
xlabel('$x$','Interpreter','Latex','Fontsize',fsize)
ylabel('$t$','Interpreter','Latex','Fontsize',fsize)
hold on 
plot(xS,tS,'.g','MarkerSize',5)
quiver(XX,YY,UI,VI,'Color',[1 0 0],'AutoScaleFactor',0.6,'Markersize',5,'Linewidth',2)
hold off
print -dpng -r600 reactionXt.png


