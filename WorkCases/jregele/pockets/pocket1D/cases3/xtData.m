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
    end
    rho(i,1:nx) = data(1:nx,2);
    p(i,1:nx) = data(1:nx,8)';
    rhoU(i,1:nx) = data(1:nx,3);
    temp(i,1:nx) = data(1:nx,9);
    rhoY(i,1:nx) = data(1:nx,5);
    
end

% Additional variables
u = rhoU./rho;
Y = rhoY./rho;
c = sqrt(gamma.*p./rho);
mach = u./c;

% Normalize x by pocket length
x = x./Lp;

% Create data object
dataObj.x = x;
dataObj.t = t;
dataObj.tmin = tmin;
dataObj.tmax = tmax;
dataObj.rho = rho;
dataObj.p = p;
dataObj.u = u;
dataObj.Y = Y;
dataObj.temp = temp;
dataObj.mach = mach;