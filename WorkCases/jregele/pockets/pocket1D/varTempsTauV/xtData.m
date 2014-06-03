function dataObj = xtData(runObj,timeObj)

% Save data from objects
runName = runObj.runName;
dirName = runObj.dirName;
dt = runObj.dt;
xmax = runObj.xmax;
xmin = runObj.xmin;
x = runObj.x;
nx = runObj.nx;
gamma = runObj.gamma;
Lp = runObj.Lp;
p0 = runObj.p0;
pV = runObj.pV;

iTime = timeObj.iTime;
t= timeObj.t;
nt = timeObj.nt;
tmin = timeObj.tmin;
tmax = timeObj.tmax;

% Read data each file at time
for i=1:nt
    % Create filename
    strTime = sprintf('%04d',iTime(i));
    fileName = strcat(dirName,runName,strTime,'.dat')
    
    % import data
    obj = importdata(char(fileName));
    data_ = obj.data;   
    [nx_, nc] = size(data_);
    
    % Fill variables with new time values
    data = zeros(nx,nc);
    data(1:nx,1)=x;
    x_ = data_(1:nx_,1);
    for j=2:nc
        tmp_ = data_(:,j);
        tmp = interp1(x_,tmp_,x,'linear');
        data(1:nx,j) = tmp;
    end

    % Create x-t array
    if i==1
        p = zeros(nt,nx);
        u = zeros(nt,nx);
        temp = zeros(nt,nx);
        rhoY = zeros(nt,nx);
        rhoYt= zeros(nt,nx);
    end
    rho(i,1:nx) = data(1:nx,2);
    p(i,1:nx) = data(1:nx,9)';
    rhoU(i,1:nx) = data(1:nx,3);
    temp(i,1:nx) = data(1:nx,10);
    rhoY(i,1:nx) = data(1:nx,5);
    rhoYt(i,1:nx) = data(1:nx,6);
    
end

% Additional variables
u = rhoU./rho;
Y = rhoY./rho;
Yt = rhoYt./rho;
c = sqrt(gamma.*p./rho);
mach = u./c;

% Normalize x by pocket length
x = x./Lp;

% Normalize pressure
Pi = (p-p0)./(pV-p0);

% Write Pressure as pressure ratio p/p0
p = p./p0;


% Locate burnt-unburnt gas interface
% Assumes unburnt pocket is in center of domain

x1 = 0;
x2 = x(1);
j=2;
ym = 0.5;
for i=1:nt
   %disp(sprintf('i=%d, Ytmin=%0.1f, Ytmax=%0.1f',i,min(Yt(i,:)),max(Yt(i,:))))
   while Yt(i,j) > ym
       j=j+1;
       % Exits loop when y(j) < 0.5
   end
   x1=x(j-1);
   x2=x(j);
   y1 = Yt(i,j-1);
   y2 = Yt(i,j);
   xHalf(i) = x2*(ym-y1)/(y2-y1)+x1*(y2-ym)/(y2-y1);
end

% Create data object
dataObj.x = x;
dataObj.t = t;
dataObj.tmin = tmin;
dataObj.tmax = tmax;
dataObj.rho = rho;
dataObj.p = p;
dataObj.Pi = Pi;
dataObj.u = u;
dataObj.Y = Y;
dataObj.Yt = Yt;
dataObj.temp = temp;
dataObj.mach = mach;
dataObj.xHalf = xHalf;
dataObj.rhoYt = rhoYt;