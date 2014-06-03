function out = timeData(casename, iStart, iStop, iStep,dt)

% Time interval
it = iStart:iStep:iStop;
nt = length(it);
t = it*dt;

% Loop through files and read centerline data
for i=1:nt

    % Create filename to read
    itime=sprintf('%04d',it(i));
    filename = [casename itime '.dat']
    
    % import data
    obj = importdata(filename);
    data = obj.data;
    [nx, nc] = size(data);
    
    % create output array
    if i == 1
        out.center = zeros(nt,nc);
        out.mean = out.center;
    end
    
    % Extract desired column
    out.center(i,1:nc) = data(1,1:nc);
    
    % Replace x value with time
    out.center(i,1) = t(i);
    out.mean(i,1) = t(i);
    
    %
    % Create pocket averaged quantities
    %
    x=data(:,1);
    rho = data(:,2);
    y= data(:,6)./rho;
    nx = length(x);
    
    % Construct numerator and denominator weights
    eps = 1E-6;
    wgh = round(max(y,eps-2*eps));
%    wgh = ceil(max(y,eps)-2*eps);
    
    % % Debugging
%     p = data(:,9);
%     figure(1)
% %    plot(x,wgh)
%     plot(x,p,'-k',x,wgh.*p,'--b',x,y,'-r')
%     xlim([0 100])
    
    
    % Find weighted average
    for iVar = 2:nc
        tmp = data(:,iVar);
        numSum = 0;
        denSum = 0;
        for k=2:nx
            numSum = numSum + (x(k)-x(k-1))*0.5*(wgh(k)*tmp(k)+wgh(k-1)*tmp(k-1));
            denSum = denSum + (x(k)-x(k-1))*0.5*(wgh(k)+wgh(k-1));
        end
        tmpMean = numSum/(denSum+1E-8);
        out.mean(i,iVar) = tmpMean;
    end
    
%    pMean = out.mean(1,9)
    
    
end