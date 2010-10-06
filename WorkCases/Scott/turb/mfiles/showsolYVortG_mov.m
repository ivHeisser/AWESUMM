function showsolYVortG
close all

[t1,dt1,w1,b1,s1,dw1,db1,ds1,a1] = showme_LST('LANL_MA11bgple' ,0.0,0.01,1,0.1,5000,5.4,2000,1,0.0,0);

snlo=00; %0
snhi=00;
snsp=10;

tlo=0;
thi=15;%snhi/100;
vhi=0.2;%max(db1(dt1<(snhi/100)))*1.1;
vlo=0.0;%min(db1(dt1<(snhi/100)))*0.9;

At=0.1;
dpeak=0.01;
At=At/(1.0-2.0*dpeak);
vb=sqrt(2*At./(1+At)/6/pi);
vs=sqrt(2*At./(1-At)/6/pi);

savefilebase=['plots/movies/YVG']

scrsz=get(0, 'ScreenSize')
xshift=320;
yshift=scrsz(4)/scrsz(3)*xshift;
newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

ii=1;

for sniter=snlo:snsp:snhi
    close all
    
    figure(1)
    set(gcf,'Position',newpos)
    
    subplot(3,3,1:3:6)
    [minval,maxval] = showsol(3,0,10,0.1,0.01,1,1,0,0,1,0,0,'','p',0,'Y','cLANL_MA11bgple',sniter);
    colorbar('location','eastoutside')
    title('Mass Fraction','FontSize',16)
    set(gca,'FontSize',16)
    
    subplot(3,3,2:3:6)
    [minval,maxval] = showsol(3,0,10,0.1,0.01,1,1,0,-5,5,0,0,'','p',0,'myvort','cLANL_MA11bgple',sniter);
    colorbar('location','eastoutside')
    title('Vorticity','FontSize',16)
    set(gca,'FontSize',16)
    
    subplot(3,3,3:3:6)
    showgrid(3,0,1000,10,[0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15],0,0,'p',0,'cLANL_MA11bgple',sniter);
    title('Grid','FontSize',16)
    sp3ps=get(gca,'Position')
    set(gca,'Position',[sp3ps(1)-0.22 sp3ps(1)-0.24 sp3ps(1)*0.84 sp3ps(4)*0.84])
    %set(gca,'FontSize',16)
    
    subplot(3,3,7:9)
    plot(dt1(dt1<sniter/100),db1(dt1<sniter/100),'LineWidth',2)
    hold on
    plot([tlo thi],[vb vb],'k--','LineWidth',2)
    hold off
    set(gca,'FontSize',16)
    title('Bubble Velocity','FontSize',16)
    xlabel('t','FontSize',16)
    ylabel('v_b','FontSize',16)
    set(gca,'xlim',[tlo thi])
    set(gca,'ylim',[vlo vhi])
    
    G(ii)=getframe(gcf);
    ii=ii+1
end

    movie2avi(G, [savefilebase, '_000.avi'], 'fps', 15)