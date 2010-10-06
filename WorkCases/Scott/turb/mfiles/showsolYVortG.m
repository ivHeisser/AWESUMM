function showsolYVortG(station_num)
close all

[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11bgple' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);


scrsz=get(0, 'ScreenSize')
xshift=320;
yshift=scrsz(4)/scrsz(3)*xshift;
newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

figure
set(gcf,'Position',newpos)

subplot(3,3,1:3:6)
[minval,maxval] = showsol(2,0,10,0.1,0.01,1,1,0,1,0,0,0,'','p',0,'Y','cLANL_MA11bgple',station_num)
colorbar('location','eastoutside')
title('Mass Fraction','FontSize',16)
set(gca,'FontSize',16)

subplot(3,3,2:3:6)
[minval,maxval] = showsol(2,0,10,0.1,0.01,1,1,0,1,0,0,0,'','p',0,'myvort','cLANL_MA11bgple',station_num)
colorbar('location','eastoutside')
title('Vorticity','FontSize',16)
set(gca,'FontSize',16)

subplot(3,3,3:3:6)
showgrid(2,0,1000,10,[0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15],0,0,'p',0,'cLANL_MA11bgple',station_num)
title('Grid','FontSize',16)
%set(gca,'FontSize',16)

subplot(3,3,7:9)
plot(dt1(dt1<station_num/100),db1(dt1<station_num/100))