%status = 'new';
if (exist('status') & status == 'new') | ~exist('status')
  close all;
  clear all;
  clc;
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
lg{1,plotnum} = [num2str(plotnum) ': Drag'];
lg{2,plotnum} = [num2str(plotnum) ': Lift'];
lname{1} ='Drag';
lname{2} ='Lift';
t = data(:,1);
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
















