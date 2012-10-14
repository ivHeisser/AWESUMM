function out = tHalf(casename)
% Calculates half reaction time for fluid reactants in simulation casename
% Usage t = tHalf(casename)
% e.g. casename = 'results/file'
% Do not include end dot in casename. '.fuel.txt' will be added
% automatically

format long

% Read in mass data
fuelData = importdata([casename, '.fuel.txt']);
[n_step, dum] = size(fuelData);

% Assign time and mass fraction
m0= fuelData(1,2)      % Initial mass
t = fuelData(:,1);      % time
y = fuelData(:,2)/m0;   % Mass fraction

% Plot fuel mass fraction vs time
figure(3)
plot(t,y,'+k')

% Find half reaction time
k=1;
yHalf=0.5;
y1=y(1);
y2=y(2);
t1=t(1);
t2=t(2);
if (y(n_step)<yHalf & y2 >yHalf)
    while (y2>yHalf)
        k=k+1;
        
        y1=y(k);
        y2=y(k+1);
        t1=t(k);
        t2=t(k+1);
    end
    t1
    t2
    out = t1*(yHalf-y2)/(y1-y2) + t2*(yHalf-y1)/(y2-y1);
else
    disp('Simulation did not run long enough to consume half reactants.')
    out = 0;
end

out

