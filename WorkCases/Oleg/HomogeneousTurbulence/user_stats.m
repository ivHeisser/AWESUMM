  if(~exist('timeshift'))
      timeshift = 0.0;
  end
  %status = 'new';
  if (exist('status') & status == 'new') | ~exist('status')
      close all;
      status = 'new';
      plotnum = 1;
  else
      plotnum = plotnum + 1;
  end
  if logical(1)
      if(plotnum==1) ;lclr = 'k--';end
      if(plotnum==2) ;lclr = 'r--';end
      if(plotnum==3) ;lclr = 'b-.';end
      if(plotnum==4) ;lclr = 'g- ';end
      if(plotnum==5) ;lclr = 'm: ';end
      if(plotnum==6) ;lclr = 'k--';end
      if(plotnum==7) ;lclr = 'b-.';end
      if(plotnum==8) ;lclr = 'g-.';end
      if(plotnum==9) ;lclr = 'k';end
      if(plotnum==10) ;lclr = 'r';end
      if(plotnum==11) ;lclr = 'b';end
      if(plotnum==12) ;lclr = 'g';end
  end


  lineThickness = 2;

  % Load fitness history file and plot
  [FileNameTarget PathNameTarget] = uigetfile('./results/*_user_stats','Insert user_stats file');
  FileNameTarget =  [PathNameTarget FileNameTarget];
  fidTarget = fopen(FileNameTarget,'r');
  data = importdata(FileNameTarget);
  dimension = size(data);
  lg(:,plotnum) = cell(1,dimension(2)-1);
  lg{1,plotnum} = [num2str(plotnum) ': \tau_{eddy}'];
  lg{2,plotnum} = [num2str(plotnum) ': N_{>}'];
  lg{3,plotnum} = [num2str(plotnum) ': N_{>}/N_{max}'];
  lg{4,plotnum} = [num2str(plotnum) ': Re_{\tau}'];
  lg{5,plotnum} = [num2str(plotnum) ': \eta/h'];
  lg{6,plotnum} = [num2str(plotnum) ': KE'];
  lg{7,plotnum} = [num2str(plotnum) ': DISS'];
  lg{8,plotnum} = [num2str(plotnum) ': DISS_{SGS}'];
  lg{9,plotnum} = [num2str(plotnum) ': %DISS_{SGS}'];
  lg{10,plotnum} = [num2str(plotnum) ': \epsilon'];
  lname{1} ='eddy turnover time';
  lname{2} ='Nwlt';
  lname{3} ='compression';
  lname{4} ='Re';
  lname{5} ='Kolmogorov length to grid ratio';
  lname{6} ='kinetic energy';
  lname{7} ='resolved dissipation';
  lname{8} ='SGS dissipation';
  lname{9} ='% of SGS dissipation';
  lname{10} ='epsilon';
  timeshift
  t = data(:,1)+timeshift;
  y = data(:,2:dimension(2));
  for var_num = 1:dimension(2)-1
      figure(var_num);
      if(status ~= 'new'); hold on; end
      %figname=lname(var_num)
      set(gcf,'Name',lname{var_num}); %set the window title
      plot(t,y(:,var_num),[lclr ],'LineWidth',lineThickness);
      legend(lg(var_num,:),'Location','EastOutside')
  end
  fclose( fidTarget );
  if status == 'new'
      status = 'old';
  end















