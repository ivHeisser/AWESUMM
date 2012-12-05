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
vars.Yt = data(:,6);
vars.Wq = data(:,8);
vars.p = data(:,9);
vars.T = data(:,10);
vars.phi = data(:,11);

% Extra variables
vars.u = vars.rhoU./vars.rho;
vars.c = sqrt(gamma*vars.p./vars.rho);

