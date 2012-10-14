%% Plot out induction field for different initial temperatures
clear all;

% Declare global variables
global gamma;
global q;
global B;
global Eact;

% Specify parameters for reactive mixture similar to Mazaheri 2012
gamma=1.2;
q=42;
B=10;
Eact=20;

Tmin=4;
Tmax=20;
T=Tmin:4:Tmax;
T=T/gamma;
nT=length(T);

for i=1:nT
    tauCV(i)=isoChoric(T(i));
    tauCP(i)=isoBaric(T(i));
end

figure(1)
semilogy(T,tauCV,'-b',T,tauCP,'--r')
