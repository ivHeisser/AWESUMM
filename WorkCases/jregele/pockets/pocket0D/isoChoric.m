function out = isoChoric(Tin)
% Solve ODE for half-reaction time of a volume of fluid

format long
global To;
global gamma;
global q;
global B;
global Eact;
To = Tin;

% Run parameters
gamma=1.2;
q=42;
B=10;
Eact=17;
t_end = 20;

% Solve ode
options = odeset('RelTol',1e-5','AbsTol',[1e-5]);
[T,Y] = ode23(@constV,[0:0.001:t_end],[1],options);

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

% Plot data
figure(1)
plot(T,Y)
xlabel('Time t')
ylabel('Fuel Fraction Y')

% Save data to file
M = [T, Y];
fileName = sprintf('isoChoric_T%03d.csv',To);
dlmwrite(fileName,M,'precision','%.10e');

%reaction_time = tauReact(fileName)

end





