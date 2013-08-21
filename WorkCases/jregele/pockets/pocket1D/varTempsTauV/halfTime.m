% Solve ODE for half-reaction time of a volume of fluid
clear all
global To;
global gamma;
global q;
global B;
global Eact;

To=10;
gamma=1.4;
q=10;
B=10;
Eact=10;

figure(1)
hold on
j=0;
for i=10:2:100
    j=j+1;
    To=i/10;
    ToV(j)=To;
options = odeset('RelTol',1e-5','AbsTol',[1e-5]);
[T,Y] = ode45(@fun,[0:0.01:400],[1],options);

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
tau(j) = t1*(yHalf-y2)/(y1-y2) + t2*(yHalf-y1)/(y2-y1);

plot(T,Y)
end
shg
hold off

M(:,1)=ToV;
M(:,2)=tau;
M
csvwrite('halfTimes.csv',M)


figure(2)
semilogy(ToV,tau)
xlabel('\gamma T_0')
ylabel('\tau')
title('Characteristic Reaction Time')