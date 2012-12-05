% Create x-t diagram
clear all

% Run directory
dirName = {'results/'};
format long

% Run information
runName={'case1_3.small10.'};
dirName={'results/'};
gamma=1.4;
dt =4E-4;
xmin = 0;
xmax = 1;
Lp = 0.2;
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

% Time information
nStart = 0;
nStop = 820;
nStep = 10;
iTime = nStart:nStep:nStop;
t = iTime.*dt;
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

% Pressure
figure(figNum.p)
hold on
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off

% Velocity
figure(figNum.u)
hold on
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off

% Fuel Fraction
figure(figNum.Y)
hold on
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off

% Density
figure(figNum.rho)
hold on
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off

% Mach
figure(figNum.mach)
hold on
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off

% Temperature
figure(figNum.temp)
hold on
plot(xHalf,t,'-w','LineWidth',2)
xlabel('x/L')
hold off


% Export figures
exportDir='figures/';
expObj.exportDir = exportDir;
expObj.runName = runName;
expObj.res = 150;

exportFigs(expObj,figNum)




