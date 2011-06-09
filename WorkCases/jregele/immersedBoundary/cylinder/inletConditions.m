% Inlet shock conditions
format long

% Initial conditions of undisturbed gas
p0=101325;          % Pa
T0=300;              % K
R=287;              % J/kg/K
rho0=p0/R/T0;          % kg/m3
k=1.4;
a0=sqrt(k*p0/rho0);  % speed of sound

% Shock Wave flow conditions
Mr=0;               % Flow mach number for undisturbed fluid
pR=2               % pressure ratio
rhoR=(pR+(k-1)/(k+1))/((k-1)/(k+1)*pR+1) % Density ratio
Ms=Mr+sqrt((k+1)/(2*k)*pR+(k-1)/(2*k))
u1=(1-1/rhoR)*Ms*sqrt(k)

% Relative condition is inflow with u=Ms
Mr=0;               % Flow mach number for undisturbed fluid
pR=2               % pressure ratio
rhoR=(pR+(k-1)/(k+1))/((k-1)/(k+1)*pR+1) % Density ratio
Ms=Mr+sqrt((k+1)/(2*k)*pR+(k-1)/(2*k))
u1=(1-1/rhoR)*Ms*sqrt(k)
p1=1
p0=p1/pR
rho1=k
rho0=rho1/rhoR
%u1=(1-1/rhoR)*Ms
disp(sprintf('p1=%6.4f, rho1=k, u1=%6.4f',p1,u1))
disp(sprintf('p0=%6.4f, rho0=%6.4f, u0=0',p0,rho0))

% Inlet Conditions
mom=rho1*u1;





% 
% % Inflow Boundary conditions 
% rho1=rho0*( (k+1)*(Mr-Ms)^2/((k-1)*(Mr-Ms)^2+2) )
% p1=p0*( (2*k*(Mr-Ms)^2-(k-1))/(k+1) )
% u1

% % Cylinder mask
% xmin=-2;
% xmax=2;
% ymin=xmin;
% ymax=xmax;
% dx=0.01;
% dy=dx;
% 
% x=xmin:dx:xmax;
% y=ymin:dy:ymax;
% [xx, yy]=meshgrid(x,y);
% 
% mask=(1+sign(sqrt(xx.^2+yy.^2)-0.2))*0.5;
% 
% figure(1)
% contourf(xx,yy,mask)
% colorbar


