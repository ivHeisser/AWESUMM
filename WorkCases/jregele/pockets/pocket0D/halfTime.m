% Solve ODE for half-reaction time of a volume of fluid
clear all
format long
global To;
global gamma;
global q;
global B;
global Eact;

gamma=1.2;
To=5;
q=42;
B=10;
Eact=17;

figure(1)
clf
cla
hold on
j=1;
% for i=40:2:40
%     j=j+1;
%     To=i/10/gamma;
%    ToV(j)=To/gamma;
    ToV(j)=To;
options = odeset('RelTol',1e-5','AbsTol',[1e-5]);
[T,Y] = ode45(@constV,[0:0.01:3],[1],options);

% Find half-reaction time
k=0;
yHalf=0.5;
y1=1.2;
y2=Y(1);
while y2>yHalf
    k=k+1;
    
    y1=Y(k);
    y2=Y(k+1);
    t1=T(k);
    t2=T(k+1);
end
t1;
t2;
tau(j) = t1*(yHalf-y2)/(y1-y2) + t2*(yHalf-y1)/(y2-y1)

loglog(T,Y)
%end
shg
xlabel('Time t')
ylabel('Fuel Mass Fraction Y_f')
hold off

M(:,1)=ToV;
M(:,2)=tau;
M
csvwrite('halfTimes.csv',M)


figure(2)
semilogy(ToV,tau)
xlabel('\gamma T_0')
ylabel('\tau')
title('Homogeneous Autoignition Time')
