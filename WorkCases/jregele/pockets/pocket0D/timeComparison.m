% Time scale comparison
clear all

% Activation Energy
Ea = 17;
% Temperatures to consider
T(1)=2;
T(2)=3;
T(3)=5;
T(4)=6;
T(5)=8;
T(6)=10;
T(7)=20;
T(8)=40;
T(9)=80;

% Number of files to read
nf = length(T);

% Create filename array
for i=1:nf
    str = sprintf('isoChoric_T%03d.csv',T(i));
    fileName(i,:) = str;
end

% Read autoignition and reaction times for each temperature
for i=1:nf
    tauV(i) = autoignition(fileName(i,:));
    tauR(i) = tauReact(fileName(i,:));
end
% Total tau
tau = tauV+tauR;

% Plot results
figure(1)
loglog(T,tauV,'-+b',T,tauR,'-dk','LineWidth',2)
legend('Delay Time \tau_v','Reaction Time \tau_r','Location','NorthWest')
xlabel('Temperature T')
ylabel('Time t')
set(gca,'XTick',[2,3,5,6,8,10,20,40, 80])
set(gca,'XDir','reverse')
grid on
set(gca,'fontsize',18)
print -dpdf timeCompare.pdf
! pdfcrop timeCompare.pdf timeCompare.pdf
