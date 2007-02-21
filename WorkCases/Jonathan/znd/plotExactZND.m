function output = plotExactZND(ie,time,n,ymax)
% ieq is which variable to plot
% t is what output time to plot
% n is the number of grid points used in the solution

xmin=0;
xmax=38.4;
dx=(xmax-xmin)/n;
x=xmin:dx:xmax;
gamma=1.4;

% Import exact solution ---------------------------------------
filename = 'ZND_input2000.txt'
fid = fopen(filename, 'r');
  if (fid == -1) 
    error('write_file: cannot open file for reading');
  end

  [A,count] = fscanf(fid, '%e  %e  %e  %e  %e\n', [5 inf]) ;          
  xE=A(1,1:n+1);
  rhoE=A(2,1:n+1);
  pE=A(3,1:n+1);
  uE=A(4,1:n+1);
  YE=A(5,1:n+1);
  
% Time information
%  dt=.05;
%  time = it*dt;
  Mo=5;  
  Dcj=Mo*sqrt(gamma);
  dist=Dcj*time;
  nx=n;
  dx=(xmax-xmin)/nx;
  dN=round(dist/dx);

%  if (length(xE) ~= length(x))
%    error('Error: Solutions are not of the same size');
%  end

  for i=1:dN
    rhoE(i)=A(2,1);
    pE(i)=A(3,1);
    uE(i)=A(4,1);
    YE(i)=A(5,1);
  end
  for i=dN+1:length(xE)
    j=i-dN;
    rhoE(i) = A(2,j);
    pE(i) = A(3,j);
    uE(i) = A(4,j);
    YE(i) = A(5,j);
  end
  



% ------------------------------------------------------------

%  set(cla,'nextplot','replace'); 

% Plot exact solution
  if (ie == 1)
    solE = rhoE;
  end
  if (ie == 2)
    solE = uE;
  end
  if (ie == 3)
    solE = pE;
  end
  if (ie == 4)
    solE = rhoE*YE;
  end
  if (ie == 15)
    solE = YE;
  end
hold on
  plot(x,solE(:),'-r','linewidth',2);
  minVal = min(solE);
  maxVal = max(solE);

% Format plot
  ymin=minVal; %min(min(min(u)),minVal);
  ymax=max(ymax,maxVal);
  dy=ymax-ymin;
  yav=0.5*(ymin+ymax);
  if dy < 0.1*yav
     dy=0.01;
   else
     dy=max(0.05*yav,0.001);
   end
  ymin=ymin-dy
  ymax=ymax+dy
%     set(gca,'ylim',[ymin,ymax],'clim',[ymin,ymax],'PlotBoxAspectRatio',[4,1,1]);
     set(gca,'ylim',[ymin,ymax],'clim',[ymin,ymax]);
hold off

