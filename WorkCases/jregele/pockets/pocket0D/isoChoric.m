function out = isoChoric(Tin)
% Solve ODE for half-reaction time of a volume of fluid

format long
global To;
global gamma;
global q;
global B;
global Eact;
To = Tin;

% gamma=1.2;
% q=42;
% B=100;
% Eact=50;

%figure(1)
%clf
%cla
%h/old on
%j=0;

% Solve ode
options = odeset('RelTol',1e-5','AbsTol',[1e-5]);
[T,Y] = ode23(@constV,[0:0.01:100],[1],options);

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
out = t1*(yHalf-y2)/(y1-y2) + t2*(yHalf-y1)/(y2-y1);

%loglog(T,Y)
end
%shg
%xlabel('Time t')
%ylabel('Fuel Mass Fraction Y_f')
%hold off


