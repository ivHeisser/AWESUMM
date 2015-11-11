clear;close all; 
filename = 'results/Pi1000T2_1D_baseline.2000.dat';
[X,Density,Gamma,Pi] = import_data_gamma(filename, 5);
gamma2= 1.40000000e+00;  
gamma1= 4.00000000e+00; 
pi_inf2 = 0.000000e+00;	
pi_inf1 = 2.000000e+03;
%% find the distribution from gamma:
%Pi_G = (gamma1*pi_inf1)/(gamma1-1)+(gamma1*pi_inf1)/(gamma1-1)*(-Gamma + min(Gamma))/(max(Gamma) - min(Gamma));
Pi_G = (Gamma - min(Gamma))/(max(Gamma) - min(Gamma));
Pi_G = (gamma1*pi_inf1)/(gamma1-1)*(1-Pi_G) + (gamma2*pi_inf2)/(gamma2-1)*Pi_G;

% Pi_G = Gamma.*Pi_G;

%% find the real Pi dfistribution
Pi_real = Pi;

% plot(X,Pi_G,'bo'); hold on;
% plot(X,Pi_real,'r-','linewidth',3); 
Error = (Pi_G - Pi_real)/(max(max(Pi_G),max(Pi_real)));
plot(X,Error,'bo');

grid on;