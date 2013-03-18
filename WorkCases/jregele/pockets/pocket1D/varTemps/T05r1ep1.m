% Create x-t diagram
clear all
format long

% Run information
runName={'T05.r1e+1.'};
dirName={'results/'};
gamma=1.2;
q=42;
T0 = 5;
c0 = sqrt(gamma*T0);
dt =5E-2;
xmin = 0;
xmax = 100;
Lp = 20;
ta = Lp/c0;
tau = 0.83;
p0=T0;
pV=p0+(gamma-1)*q*1; % Constant volume final pressure
mx = 40;
jmax = 7;
prd = 1;
nx = mx/2*2^jmax+prd;
dx = (xmax-xmin)/(nx-1);
x=xmin:dx:xmax;
runObj.dt = dt;
runObj.xmax = xmin;
runObj.xmin = xmax;
runObj.x = x;
runObj.nx = nx;
runObj.runName = runName;
runObj.dirName = dirName;
runObj.gamma = gamma;
runObj.Lp = Lp;
runObj.p0 = p0;
runObj.pV = pV;

% Time information
nStart = 0;
nStop = 300;
nStep = 3;
iTime = nStart:nStep:nStop;
t = iTime.*dt;
%t = t./tau;
nt = length(iTime);
timeObj.iTime = iTime;
timeObj.nt = nt;
timeObj.t = t;
timeObj.tmin = t(1);
timeObj.tmax = t(nt);

% Create x-t data array objects
dataObj = xtData(runObj,timeObj);

% Create figures
figNum = createFigs(dataObj);    

% Get burnt-unburnt gas interface location
xHalf = dataObj.xHalf;

% Customize figures
x=x./Lp;
y=(2*sign(x-1)-1)*1000;
yTau=x.*0+tau;
yta =x.*0+ta;

% Pressure
figure(figNum.p)
hold on
%plot(x,y,'-w','LineWidth',2)
xlabel('x/L')
%plot(x,yTau,'-w',x,yta,'-w','LineWidth',2)
plot(x,yTau,'-w','LineWidth',2)
plot(xHalf,t,'-w','LineWidth',2)
ylim([0 15])
hold off
%set(gca, 'YTickLabel', num2str(get(gca, 'YTick')', '%.1f'));
%set(gca, 'yscale', 'log')

% Velocity
figure(figNum.u)
hold on
%plot(x,y,'-w','LineWidth',2)
%plot(x,yTau,'-w',x,yta,'-w','LineWidth',2)
plot(x,yTau,'-w','LineWidth',2)
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off
ylim([0 15])
%set(gca, 'YTickLabel', num2str(get(gca, 'YTick')', '%.1f'));

% Fuel Fraction
figure(figNum.Y)
hold on
%plot(x,y,'-w','LineWidth',2)
%plot(x,yTau,'-w',x,yta,'-w','LineWidth',2)
plot(x,yTau,'-w','LineWidth',2)
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off
ylim([0 15])
%set(gca, 'YTickLabel', num2str(get(gca, 'YTick')', '%.1f'));

% Density
figure(figNum.rho)
hold on
%plot(x,y,'-w','LineWidth',2)
%plot(x,yTau,'-w',x,yta,'-w','LineWidth',2)
plot(x,yTau,'-w','LineWidth',2)
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off
ylim([0 15])
%set(gca, 'YTickLabel', num2str(get(gca, 'YTick')', '%.1f'));

% Mach
figure(figNum.mach)
hold on
%plot(x,y,'-w','LineWidth',2)
%plot(x,yTau,'-w',x,yta,'-w','LineWidth',2)
plot(x,yTau,'-w','LineWidth',2)
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
h=colorbar;
set(h, 'YTickLabel', num2str(get(h, 'YTick')', '%.2f'));
hold off
ylim([0 15])

% Temperature
figure(figNum.temp)
hold on
%plot(x,y,'-w','LineWidth',2)
%plot(x,yTau,'-w',x,yta,'-w','LineWidth',2)
plot(x,yTau,'-w','LineWidth',2)
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
%set(gca, 'YTickLabel', num2str(get(gca, 'YTick')', '%.1f'));
hold off
ylim([0 15])


% Export figures
exportDir='figures/';
expObj.exportDir = exportDir;
expObj.runName = runName;
expObj.res = 150;

exportFigs(expObj,figNum)






