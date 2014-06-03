function vars = readMonitor(casename)
% Planar averaged results for particle curtain
%clear all;

% import data
obj = importdata(casename);
data = obj.data;
[nx, nc] = size(data);

% Export vars in data structure
vars.t = data(:,1);
vars.Y = data(:,2);
vars.rhoMax = data(:,3);
vars.rhoMin = data(:,4);
vars.pMax = data(:,5);
vars.pMin = data(:,6);
vars.Tmax = data(:,7);
vars.Tmin = data(:,8);



