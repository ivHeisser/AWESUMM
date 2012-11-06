function vars = readData(filename)
% Planar averaged results for particle curtain
%clear all;
gamma=1.4;

% import data
obj = importdata(filename);
data = obj.data;
[nx, nc] = size(data);

% Export vars in data structure
vars.x = data(:,1);
vars.rho = data(:,2);
vars.rhoU = data(:,3);
vars.rhoE = data(:,4);
vars.Yf = data(:,5);
vars.p = data(:,8);
vars.T = data(:,9);
vars.Wq = data(:,7);
vars.phi = data(:,10);

% Extra variables
vars.u = vars.rhoU./vars.rho;
vars.c = sqrt(gamma*vars.p./vars.rho);

