%% Normal shock relations: Given pressure ratio or Mach number
%%% Assumptions: condition 1 is undistrubed gas and non dimensional
%%% p1 = 1/gamma rho1 = 1 
%%% a1 = 1
clc;clear;close all;format long;
gamma = 1.4;
I = 3; %[1,2,3] ==> pressure ratio, mach1: initial or mach2: post shock

switch I
    case 1
        % GIVEN P2P1
        p2p1 = 3.0;
        M1 = sqrt((p2p1 - 1)*(gamma + 1)/2/gamma +  1);
        M2 = 1+ (gamma - 1)/2*M1^2;
        M2 = sqrt(M2/(gamma*M1^2 - (gamma-1)/2));        
    case 2
        % GIVEN M1
        M1 = 1.647509;
        M2 = 1+ (gamma - 1)/2*M1^2;
        M2 = sqrt(M2/(gamma*M1^2 - (gamma-1)/2));
        p2p1 = 1+ 2*gamma/(gamma + 1)*(M1^2-1);
    case 3
        % GIVEN M2
        M2 = 0.654653670707977;
        M1 = 1 + (gamma-1)/2*M2^2;
        M1 = sqrt(M1/(gamma*M2^2 - (gamma-1)/2));
        p2p1 = 1+ 2*gamma/(gamma + 1)*(M1^2-1);
end

%% Calculations
Gammaf = (gamma + 1)/(gamma - 1);
rho21 = 1 + Gammaf*p2p1;
rho21 = rho21/(Gammaf + p2p1);

up = (M1 - M2*sqrt(p2p1/rho21));

M1
M2
p2p1
rho21
up