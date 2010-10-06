function showsolYs
close all

%scrsz=get(0, 'ScreenSize')
%xshift=320;
%yshift=scrsz(4)/scrsz(3)*xshift;
%newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

figure(1)
%set(gcf,'Position',newpos)

subplot(2,2,1)
[minval,maxval] = showsol(3,0,10,0.1,0.01,1,1,0,0,1,0,0,'','p',0,'Y','cLANL_MA11bgple',0);
%colorbar('location','eastoutside')
%title(['Mass Fraction at time 0'],'FontSize',16)
title('Time = 0','FontSize',16)
set(gca,'FontSize',16)
set(gca,'Visible','off')

subplot(2,2,2)
[minval,maxval] = showsol(3,0,10,0.1,0.01,1,1,0,0,1,0,0,'','p',0,'Y','cLANL_MA11bgple',500);
%colorbar('location','eastoutside')
%title(['Mass Fraction at time 5'],'FontSize',16)
title('Time = 5','FontSize',16)
set(gca,'FontSize',16)
set(gca,'Visible','off')

subplot(2,2,3)
[minval,maxval] = showsol(3,0,10,0.1,0.01,1,1,0,0,1,0,0,'','p',0,'Y','cLANL_MA11bgple',1000);
%colorbar('location','eastoutside')
%title(['Mass Fraction at time 10'],'FontSize',16)
title('Time = 10','FontSize',16)
set(gca,'FontSize',16)
set(gca,'Visible','off')

subplot(2,2,4)
[minval,maxval] = showsol(3,0,10,0.1,0.01,1,1,0,0,1,0,0,'','p',0,'Y','cLANL_MA11bgple',1500);
%colorbar('location','eastoutside')
%title(['Mass Fraction at time 15'],'FontSize',16)
title('Time = 15','FontSize',16)
set(gca,'FontSize',16)
set(gca,'Visible','off')
end