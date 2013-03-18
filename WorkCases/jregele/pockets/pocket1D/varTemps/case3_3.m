%% Plot flow quantities at different times and compare between cases.
clear all
format long

% Different cases to read
casename1='results/case3_3.small10.';
len1=0.2;
casename2='results/case3_3.pocket1D.';
len2=2;
casename3='results/case3_3.large10.';
len3=20;

%casename1=casename2;

for it=0:1:375
    % First case
    if it <= 150 
        it1 = it;
    else
        it1 = 150;
    end
    % read position x
    x1 = readColumn(casename1,it1,1)./len1;
    % read pressure p
    p1 = readColumn(casename1,it1,8);
    rho1 = readColumn(casename1,it1,2);
    u1 = readColumn(casename1,it1,3)./rho1;
    Y1 = readColumn(casename1,it1,5)./rho1;
    
    if it <= 200
        it2 = it;
    else
        it2 = 200;
    end
    % Second case
    % read position x
    x2 = readColumn(casename2,it2,1)./len2;
    % read pressure p
    p2 = readColumn(casename2,it2,8);
    rho2 = readColumn(casename2,it2,2);
    u2 = readColumn(casename2,it2,3)./rho2;
    Y2 = readColumn(casename2,it2,5)./rho2;
    
    % Third case
    % read position x
    x3 = readColumn(casename3,it,1)./len3;
    % read pressure p
    p3 = readColumn(casename3,it,8);
    rho3 = readColumn(casename3,it,2);
    u3 = readColumn(casename3,it,3)./rho3;
    Y3 = readColumn(casename3,it,5)./rho3;    
    
    % Plot the data
    h1=figure(1)
    subplot(2,2,1)
    plot(x1,rho1,'+b', x2,rho2,'xr', x3,rho3,'.k')
    ylabel('Density','fontsize',12)
    xlabel('x / L')
    ylim([0.3 1])
    subplot(2,2,2)
    plot(x1,Y1,'+b', x2,Y2,'xr', x3,Y3,'.k')
    ylabel('Fuel Fraction Y','fontsize',12)
    xlabel('x / L')
    ylim([0 1])
    legend('L = 0.2','L = 2','L = 20')
    subplot(2,2,3)
    plot(x1,u1,'+b', x2,u2,'xr', x3,u3,'.k')
    ylabel('Velocity u','fontsize',12)
    xlabel('x / L')
    ylim([-0.05 1.8])
    subplot(2,2,4)
    plot(x1,p1,'+b', x2,p2,'xr', x3,p3,'.k')
    ylabel('Pressure p','fontsize',12)
    xlabel('x / L')
    ylim([4.9, 14])
    
    % Create filename to read
%    filename = regexprep(casename1, 'results/', 'figures/');
    filename = 'figures/case3_3/case3_3.';
    itime=sprintf('%04d',it);
    filename = [filename itime '.png']
    print(h1,'-dpng',filename)
    

end




% fuelData = importdata([casename, '.monitor.txt'])
% data = fuelData.data;
% [n_step, dum] = size(data)
% 
% % Assign time and mass fraction
% m0= data(1,2)      % Initial mass
% t(:,1) = data(:,1);      % time
% y(:,1) = data(:,2)/m0;   % Mass fraction

