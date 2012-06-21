function combinelines
close all

Mas=[0.1 0.3 0.5 0.75 1.0 1.5];
Ats=[0.1 0.25 0.5 0.75 0.9];
delp = 0.01;
dim = 2;

%Ats=Ats/(1-2*delp);
DragCoef = 6*pi/(2*dim-3);
Velbs = sqrt(2*Ats./(1+Ats)/DragCoef);
Velss = sqrt(2*Ats./(1-Ats)/DragCoef);

scrsz = get(0,'ScreenSize');
posfrac = [0.9 0.85];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1


[hbx11,hb11,hsx11,hs11,vbx11,vb11,vsx11,vs11]=readdat('plots/Beau/rt_Beau11.hvbs.fig',200);%);
[hbx12,hb12,hsx12,hs12,vbx12,vb12,vsx12,vs12]=readdat('plots/Beau/rt_Beau12.hvbs.fig',200);%,);
[hbx13,hb13,hsx13,hs13,vbx13,vb13,vsx13,vs13]=readdat('plots/Beau/rt_Beau13.hvbs.fig',200);%,);
[hbx14,hb14,hsx14,hs14,vbx14,vb14,vsx14,vs14]=readdat('plots/Beau/rt_Beau14.hvbs.fig',200);%,);
[hbx15,hb15,hsx15,hs15,vbx15,vb15,vsx15,vs15]=readdat('plots/Beau/rt_Beau15.hvbs.fig',200);%,);


[hbx21,hb21,hsx21,hs21,vbx21,vb21,vsx21,vs21]=readdat('plots/Beau/rt_Beau21.hvbs.fig',200);%,5.7);
[hbx22,hb22,hsx22,hs22,vbx22,vb22,vsx22,vs22]=readdat('plots/Beau/rt_Beau22.hvbs.fig',200);%,6.9);
[hbx23,hb23,hsx23,hs23,vbx23,vb23,vsx23,vs23]=readdat('plots/Beau/rt_Beau23.hvbs.fig',200);%,10.5);
[hbx24,hb24,hsx24,hs24,vbx24,vb24,vsx24,vs24]=readdat('plots/Beau/rt_Beau24.hvbs.fig',200);%,11.3);
[hbx25,hb25,hsx25,hs25,vbx25,vb25,vsx25,vs25]=readdat('plots/Beau/rt_Beau25.hvbs.fig',200);%,9.5);


[hbx31,hb31,hsx31,hs31,vbx31,vb31,vsx31,vs31]=readdat('plots/Beau/rt_Beau31.hvbs.fig',200);%,4);
[hbx32,hb32,hsx32,hs32,vbx32,vb32,vsx32,vs32]=readdat('plots/Beau/rt_Beau32.hvbs.fig',200);%,6.9);
[hbx33,hb33,hsx33,hs33,vbx33,vb33,vsx33,vs33]=readdat('plots/Beau/rt_Beau33.hvbs.fig',200);%,6.9);
[hbx34,hb34,hsx34,hs34,vbx34,vb34,vsx34,vs34]=readdat('plots/Beau/rt_Beau34.hvbs.fig',200);%,9.8);
[hbx35,hb35,hsx35,hs35,vbx35,vb35,vsx35,vs35]=readdat('plots/Beau/rt_Beau35.hvbs.fig',200);%,8.8);

[hbx41,hb41,hsx41,hs41,vbx41,vb41,vsx41,vs41]=readdat('plots/Beau/rt_Beau41.hvbs.fig',200);%,3);
[hbx42,hb42,hsx42,hs42,vbx42,vb42,vsx42,vs42]=readdat('plots/Beau/rt_Beau42.hvbs.fig',200);%,4.5);
[hbx43,hb43,hsx43,hs43,vbx43,vb43,vsx43,vs43]=readdat('plots/Beau/rt_Beau43.hvbs.fig',200);%,5.6);
[hbx44,hb44,hsx44,hs44,vbx44,vb44,vsx44,vs44]=readdat('plots/Beau/rt_Beau44.hvbs.fig',200);%,6.9);
[hbx45,hb45,hsx45,hs45,vbx45,vb45,vsx45,vs45]=readdat('plots/Beau/rt_Beau45.hvbs.fig',200);%,6.4);

[hbx51,hb51,hsx51,hs51,vbx51,vb51,vsx51,vs51]=readdat('plots/Beau/rt_Beau51.hvbs.fig',200);%,2.5);
[hbx52,hb52,hsx52,hs52,vbx52,vb52,vsx52,vs52]=readdat('plots/Beau/rt_Beau52.hvbs.fig',200);%,3);
[hbx53,hb53,hsx53,hs53,vbx53,vb53,vsx53,vs53]=readdat('plots/Beau/rt_Beau53.hvbs.fig',200);%,5);
[hbx54,hb54,hsx54,hs54,vbx54,vb54,vsx54,vs54]=readdat('plots/Beau/rt_Beau54.hvbs.fig',200);%,6);
[hbx55,hb55,hsx55,hs55,vbx55,vb55,vsx55,vs55]=readdat('plots/Beau/rt_Beau55.hvbs.fig',200);%,4.6);

[hbx61,hb61,hsx61,hs61,vbx61,vb61,vsx61,vs61]=readdat('plots/Beau/rt_Beau61.hvbs.fig',200);%,25);
[hbx62,hb62,hsx62,hs62,vbx62,vb62,vsx62,vs62]=readdat('plots/Beau/rt_Beau62.hvbs.fig',200);%,25);
[hbx63,hb63,hsx63,hs63,vbx63,vb63,vsx63,vs63]=readdat('plots/Beau/rt_Beau63.hvbs.fig',200);%,40);
[hbx64,hb64,hsx64,hs64,vbx64,vb64,vsx64,vs64]=readdat('plots/Beau/rt_Beau64.hvbs.fig',200);%,80);
[hbx65,hb65,hsx65,hs65,vbx65,vb65,vsx65,vs65]=readdat('plots/Beau/rt_Beau65.hvbs.fig',200);%,70);


%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
%plotAconst(...
%    hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5, ...
%    hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5, ...
%    vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5, ...
%    vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5, Velbs(), Velss(),Ats(),Mas)


figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx11,hb11,hbx21,hb21,hbx31,hb31,hbx41,hb41,hbx51,hb51,hbx61,hb61, ...
    hsx11,hs11,hsx21,hs21,hsx31,hs31,hsx41,hs41,hsx51,hs51,hsx61,hs61, ...
    vbx11,vb11,vbx21,vb21,vbx31,vb31,vbx41,vb41,vbx51,vb51,vbx61,vb61, ...
    vsx11,vs11,vsx21,vs21,vsx31,vs31,vsx41,vs41,vsx51,vs51,vsx61,vs61, Velbs(1), Velss(1),Ats(1),Mas,100,'plots/Beau/A1')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx12,hb12,hbx22,hb22,hbx32,hb32,hbx42,hb42,hbx52,hb52,hbx62,hb62, ...
    hsx12,hs12,hsx22,hs22,hsx32,hs32,hsx42,hs42,hsx52,hs52,hsx62,hs62, ...
    vbx12,vb12,vbx22,vb22,vbx32,vb32,vbx42,vb42,vbx52,vb52,vbx62,vb62, ...
    vsx12,vs12,vsx22,vs22,vsx32,vs32,vsx42,vs42,vsx52,vs52,vsx62,vs62, Velbs(2), Velss(2),Ats(2),Mas,100,'plots/Beau/A2')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx13,hb13,hbx23,hb23,hbx33,hb33,hbx43,hb43,hbx53,hb53,hbx63,hb63, ...
    hsx13,hs13,hsx23,hs23,hsx33,hs33,hsx43,hs43,hsx53,hs53,hsx63,hs63, ...
    vbx13,vb13,vbx23,vb23,vbx33,vb33,vbx43,vb43,vbx53,vb53,vbx63,vb63, ...
    vsx13,vs13,vsx23,vs23,vsx33,vs33,vsx43,vs43,vsx53,vs53,vsx63,vs63, Velbs(3), Velss(3),Ats(3),Mas,100,'plots/Beau/A3')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx14,hb14,hbx24,hb24,hbx34,hb34,hbx44,hb44,hbx54,hb54,hbx64,hb64, ...
    hsx14,hs14,hsx24,hs24,hsx34,hs34,hsx44,hs44,hsx54,hs54,hsx64,hs64, ...
    vbx14,vb14,vbx24,vb24,vbx34,vb34,vbx44,vb44,vbx54,vb54,vbx64,vb64, ...
    vsx14,vs14,vsx24,vs24,vsx34,vs34,vsx44,vs44,vsx54,vs54,vsx64,vs64, Velbs(4), Velss(4),Ats(4),Mas,100,'plots/Beau/A4')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx15,hb15,hbx25,hb25,hbx35,hb35,hbx45,hb45,hbx55,hb55,hbx65,hb65, ...
    hsx15,hs15,hsx25,hs25,hsx35,hs35,hsx45,hs45,hsx55,hs55,hsx65,hs65, ...
    vbx15,vb15,vbx25,vb25,vbx35,vb35,vbx45,vb45,vbx55,vb55,vbx65,vb65, ...
    vsx15,vs15,vsx25,vs25,vsx35,vs35,vsx45,vs45,vsx55,vs55,vsx65,vs65, Velbs(5), Velss(5),Ats(5),Mas,100,'plots/Beau/A5')



%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
%plotMconst( ...
%    hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,hbx6,hb6, ...
%    hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,hsx6,hs6, ...
%    vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,vbx6,vb6, ...
%    vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,vsx6,vs6, Mas(),Ats)

end

function plotMconst( ...
    hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5, ...
    hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5, ...
    vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5, ...
    vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5, meMa,meAts,maxtime,filename)

subplot(2,2,1)
plot(hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,'LineWidth',2)
title(['M=',num2str(meMa)],'FontSize',18)
xlabel('t','FontSize',16)
ylabel('h_b','FontSize',16)
myleg=legend(['A=',num2str(meAts(1))],['A=',num2str(meAts(2))],['A=',num2str(meAts(3))],['A=',num2str(meAts(4))],['A=',num2str(meAts(5))]);
set(myleg,'Location','NorthWest')
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,2)
plot(hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('h_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,3)
plot(vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('v_b','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,4)
plot(vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('v_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'.fig'];
saveas(gcf,curstr)
savefig(filename, 'eps')
end

function plotAconst( ...
    hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,hbx6,hb6, ...
    hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,hsx6,hs6, ...
    vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,vbx6,vb6, ...
    vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,vsx6,vs6, Velb, Vels,meAt,meMas,maxtime,filename)

subplot(2,2,1)
plot(hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,hbx6,hb6,'LineWidth',2)
title(['A=',num2str(meAt)],'FontSize',18)
xlabel('t','FontSize',16)
ylabel('h_b','FontSize',16)
myleg=legend(['M=',num2str(meMas(1))],['M=',num2str(meMas(2))],['M=',num2str(meMas(3))],['M=',num2str(meMas(4))],['M=',num2str(meMas(5))],['M=',num2str(meMas(6))]);
set(myleg,'Location','NorthWest')
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,2)
plot(hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,hsx6,hs6,'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('h_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,3)
plot([0 max([max(vbx1(:)),max(vbx2(:)),max(vbx3(:)),max(vbx4(:)),max(vbx5(:))])],[Velb Velb],'k--','LineWidth',1)
hold on
plot(vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,vbx6,vb6,'LineWidth',2)
hold off
xlabel('t','FontSize',16)
ylabel('v_b','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,4)
plot([0 max([max(vsx1(:)),max(vsx2(:)),max(vsx3(:)),max(vsx4(:)),max(vsx5(:))])],[Vels Vels],'k--','LineWidth',1)
hold on
plot(vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,vsx6,vs6,'LineWidth',2)
hold off
xlabel('t','FontSize',16)
ylabel('v_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'.fig'];
saveas(gcf,curstr)
savefig(filename, 'eps')
end

function [hbx,hb,hsx,hs,vbx,vb,vsx,vs]=readdat(filename,xcut)
open(filename);

subplot(2,1,1)

x=get(get(gca,'Children'),'xdata');
y=get(get(gca,'Children'),'ydata');

%hslox=cell2mat(x(1));
%hblox=cell2mat(x(2));
hsx=cell2mat(x(3));
hbx=cell2mat(x(4));

%hslo=cell2mat(y(1));
%hblo=cell2mat(y(2));
hs=cell2mat(y(3));
hb=cell2mat(y(4));

hs=hs(hsx<=xcut);
hb=hb(hbx<=xcut);
hsx=hsx(hsx<=xcut);
hbx=hbx(hbx<=xcut);

subplot(2,1,2)

x=get(get(gca,'Children'),'xdata');
y=get(get(gca,'Children'),'ydata');

vsx=cell2mat(x(1));
vbx=cell2mat(x(2));

vs=cell2mat(y(1));
vb=cell2mat(y(2));

vs=vs(vsx<=xcut);
vb=vb(vbx<=xcut);
vsx=vsx(vsx<=xcut);
vbx=vbx(vbx<=xcut);

close
end