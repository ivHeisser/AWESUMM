close all
peakchange=0.01;
delx=0.0001;
x=-1:delx:1;
XX=(1-2*peakchange)*(erf(x/0.2)+1)/2 + peakchange;

layerthresh=0.01;
Xtop=(1.0-layerthresh)*(1.0-peakchange)+layerthresh*peakchange;
Xbot=layerthresh*(1.0-peakchange)+(1.0-layerthresh)*peakchange;
%Xdelta=sqrt(layerthresh*(1-2*peakchange));
Xdelta=sqrt(layerthresh);

Xtopc=(Xtop-XX)./((XX-Xtop).^2+Xdelta^2);
%Xtopc=(XX-Xtop)./((XX-Xtop).^2+Xdelta^2);
Xbotc=(XX-Xbot)./((XX-Xbot).^2+Xdelta^2);
%Xbotc=(Xbot-XX)./((XX-Xbot).^2+Xdelta^2);

dXtopc=(Xtopc(3:end)-Xtopc(1:end-2))/2/delx;
ddXtopc=(Xtopc(3:end)-2*Xtopc(2:end-1)+Xtopc(1:end-2))/delx^2;

dXbotc=(Xbotc(3:end)-Xbotc(1:end-2))/2/delx;
ddXbotc=(Xbotc(3:end)-2*Xbotc(2:end-1)+Xbotc(1:end-2))/delx^2;

figure
plot(x,XX,x,Xtopc,x,Xbotc)

figure
plot(x,Xtopc,x(2:end-1),dXtopc,x(2:end-1),ddXtopc)

figure
plot(x,Xbotc,x(2:end-1),dXbotc,x(2:end-1),ddXbotc)

ftoprat=Xtopc(2:end-1).*dXtopc;
stoprat=dXtopc.^2 - 2*Xtopc(2:end-1).*ddXtopc;

fbotrat=Xbotc(2:end-1).*dXbotc;
sbotrat=dXbotc.^2 - 2*Xbotc(2:end-1).*ddXbotc;

figure
plot(x,Xtopc,x(2:end-1),ftoprat,x(2:end-1),stoprat)

figure
plot(x,Xbotc,x(2:end-1),fbotrat,x(2:end-1),sbotrat)
