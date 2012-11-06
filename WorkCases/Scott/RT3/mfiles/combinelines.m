function combinelines
close all

Mas=[0.1 0.3 0.5 0.75 1.0 1.5]
Ats=[0.1 0.3 0.5 0.7 0.9]
delp = 0.01;
dim = 2;
hbmaxmin=-[ 0 2 ; 0 2 ; 0 2.5 ; 0 2.5 ; 0 2 ];
hsmaxmin=-[ 0 2.5 ; 0 3.5 ; 0 4.5 ; 0 3 ; 0 2.5 ];
vbmaxmin=-[ -0.05 0.25 ; 0 0.35 ; 0 0.45 ; 0 0.9 ; 0 1.8 ];
vsmaxmin=-[ -0.05 0.25 ; -0.1 0.7 ; 0 1 ; 0 1.4 ; 0 1.4 ];

%Ats=Ats/(1-2*delp);
DragCoef = 6*pi/(2*dim-3);
Velbs = sqrt(2*Ats./(1+Ats)/DragCoef)
Velss = sqrt(2*Ats./(1-Ats)/DragCoef)

incompns=sqrt(Ats)

scrsz = get(0,'ScreenSize');
posfrac = [0.9 0.85];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1

if 1==0

%[hbx14,hb14,hsx14,hs14,vbx14,vb14,vsx14,vs14]=readdat('plots/Long2d/rt_Long2dRepsM14.hvbs.fig',50);%,);
[hbx24,hb24,hsx24,hs24,vbx24,vb24,vsx24,vs24]=readdat('plots/Long2d/rt_Long2dRepsM24.hvbs.fig',50);%,);
%[hbx34,hb34,hsx34,hs34,vbx34,vb34,vsx34,vs34]=readdat('plots/Long2d/rt_Long2dRepsM34.hvbs.fig',50);%,);
%[hbx44,hb44,hsx44,hs44,vbx44,vb44,vsx44,vs44]=readdat('plots/Long2d/rt_Long2dRepsM44.hvbs.fig',50);%,);
[hbx54,hb54,hsx54,hs54,vbx54,vb54,vsx54,vs54]=readdat('plots/Long2d/rt_Long2dRepsM54.hvbs.fig',50);%,);
%[hbx64,hb64,hsx64,hs64,vbx64,vb64,vsx64,vs64]=readdat('plots/Long2d/rt_Long2dRepsM64.hvbs.fig',50);%,);

%B1=hb14;
B2=hb24;
%B3=hb34;
%B4=hb44;
B5=hb54;
%B6=hb64;

%Bx1=hbx14;
Bx2=hbx24;
%Bx3=hbx34;
%Bx4=hbx44;
Bx5=hbx54;
%Bx6=hbx64;

%[hbx14,hb14,hsx14,hs14,vbx14,vb14,vsx14,vs14]=readdat('plots/Long2d/rt_Long2Dlo14.hvbs.fig',50);%,);
[hbx24,hb24,hsx24,hs24,vbx24,vb24,vsx24,vs24]=readdat('plots/Long2d/rt_Long2Dlo24.hvbs.fig',50);%,);
%[hbx34,hb34,hsx34,hs34,vbx34,vb34,vsx34,vs34]=readdat('plots/Long2d/rt_Long2Dlo34.hvbs.fig',50);%,);
%[hbx44,hb44,hsx44,hs44,vbx44,vb44,vsx44,vs44]=readdat('plots/Long2d/rt_Long2Dlo44.hvbs.fig',50);%,);
[hbx54,hb54,hsx54,hs54,vbx54,vb54,vsx54,vs54]=readdat('plots/Long2d/rt_Long2Dlo54.hvbs.fig',50);%,);
%[hbx64,hb64,hsx64,hs64,vbx64,vb64,vsx64,vs64]=readdat('plots/Long2d/rt_Long2Dlo64.hvbs.fig',50);%,);

%C1=hb14;
C2=hb24;
%C3=hb34;
%C4=hb44;
C5=hb54;
%C6=hb64;

%Cx1=hbx14;
Cx2=hbx24;
%Cx3=hbx34;
%Cx4=hbx44;
Cx5=hbx54;
%Cx6=hbx64;

%[hbx14,hb14,hsx14,hs14,vbx14,vb14,vsx14,vs14]=readdat('plots/Long2d/rt_Long2Dhi14.hvbs.fig',50);%,);
[hbx24,hb24,hsx24,hs24,vbx24,vb24,vsx24,vs24]=readdat('plots/Long2d/rt_Long2Dhi24.hvbs.fig',50);%,);
%[hbx34,hb34,hsx34,hs34,vbx34,vb34,vsx34,vs34]=readdat('plots/Long2d/rt_Long2Dhi34.hvbs.fig',50);%,);
%[hbx44,hb44,hsx44,hs44,vbx44,vb44,vsx44,vs44]=readdat('plots/Long2d/rt_Long2Dhi44.hvbs.fig',50);%,);
[hbx54,hb54,hsx54,hs54,vbx54,vb54,vsx54,vs54]=readdat('plots/Long2d/rt_Long2Dhi54.hvbs.fig',50);%,);
%[hbx64,hb64,hsx64,hs64,vbx64,vb64,vsx64,vs64]=readdat('plots/Long2d/rt_Long2Dhi64.hvbs.fig',50);%,);

%F1=hb14;
F2=hb24;
%F3=hb34;
%F4=hb44;
F5=hb54;
%F6=hb64;

%Fx1=hbx14;
Fx2=hbx24;
%Fx3=hbx34;
%Fx4=hbx44;
Fx5=hbx54;
%Fx6=hbx64;



plotAResStud(...
    Bx2,B2,Bx5,B5, ...
    Cx2,C2,Cx5,C5, ...
    Fx2,F2,Fx5,F5, ...
    Ats(1),Mas,100,'plots/Long2d/Ass1')
   % Bx1,B1,Bx2,B2,Bx3,B3,Bx4,B4,Bx5,B5,Bx6,B6, ...
   % Cx1,C1,Cx2,C2,Cx3,C3,Cx4,C4,Cx5,C5,Cx6,C6, ...
   % Fx1,F1,Fx2,F2,Fx3,F3,Fx4,F4,Fx5,F5,Fx6,F6, ...
   % Ats(1),Mas,100,'plots/Long2d/Ass1')







return
end

[hbx11,hb11,hsx11,hs11,vbx11,vb11,vsx11,vs11]=readdat('plots/Long2d/rt_LongRe10k11.hvbs.fig',10000);%);
[hbx12,hb12,hsx12,hs12,vbx12,vb12,vsx12,vs12]=readdat('plots/Long2d/rt_LongRe10k12.hvbs.fig',8000);%,);
[hbx13,hb13,hsx13,hs13,vbx13,vb13,vsx13,vs13]=readdat('plots/Long2d/rt_LongRe10k13.hvbs.fig',6000);%,);
[hbx14,hb14,hsx14,hs14,vbx14,vb14,vsx14,vs14]=readdat('plots/Long2d/rt_LongRe10k14.hvbs.fig',5000);%,);
[hbx15,hb15,hsx15,hs15,vbx15,vb15,vsx15,vs15]=readdat('plots/Long2d/rt_LongRe10k15.hvbs.fig',4000);%,);


[hbx21,hb21,hsx21,hs21,vbx21,vb21,vsx21,vs21]=readdat('plots/Long2d/rt_LongRe10k21.hvbs.fig',10000);%,5.7);
[hbx22,hb22,hsx22,hs22,vbx22,vb22,vsx22,vs22]=readdat('plots/Long2d/rt_LongRe10k22.hvbs.fig',8000);%,6.9);
[hbx23,hb23,hsx23,hs23,vbx23,vb23,vsx23,vs23]=readdat('plots/Long2d/rt_LongRe10k23.hvbs.fig',6000);%,10.5);
[hbx24,hb24,hsx24,hs24,vbx24,vb24,vsx24,vs24]=readdat('plots/Long2d/rt_LongRe10k24.hvbs.fig',5000);%,11.3);
[hbx25,hb25,hsx25,hs25,vbx25,vb25,vsx25,vs25]=readdat('plots/Long2d/rt_LongRe10k25.hvbs.fig',4000);%,9.5);


[hbx31,hb31,hsx31,hs31,vbx31,vb31,vsx31,vs31]=readdat('plots/Long2d/rt_LongRe10k31.hvbs.fig',10000);%,4);
[hbx32,hb32,hsx32,hs32,vbx32,vb32,vsx32,vs32]=readdat('plots/Long2d/rt_LongRe10k32.hvbs.fig',8000);%,6.9);
[hbx33,hb33,hsx33,hs33,vbx33,vb33,vsx33,vs33]=readdat('plots/Long2d/rt_LongRe10k33.hvbs.fig',6000);%,6.9);
[hbx34,hb34,hsx34,hs34,vbx34,vb34,vsx34,vs34]=readdat('plots/Long2d/rt_LongRe10k34.hvbs.fig',5000);%,9.8);
[hbx35,hb35,hsx35,hs35,vbx35,vb35,vsx35,vs35]=readdat('plots/Long2d/rt_LongRe10k35.hvbs.fig',4000);%,8.8);

[hbx41,hb41,hsx41,hs41,vbx41,vb41,vsx41,vs41]=readdat('plots/Long2d/rt_LongRe10k41.hvbs.fig',10000);%,3);
[hbx42,hb42,hsx42,hs42,vbx42,vb42,vsx42,vs42]=readdat('plots/Long2d/rt_LongRe10k42.hvbs.fig',8000);%,4.5);
[hbx43,hb43,hsx43,hs43,vbx43,vb43,vsx43,vs43]=readdat('plots/Long2d/rt_LongRe10k43.hvbs.fig',6000);%,5.6);
[hbx44,hb44,hsx44,hs44,vbx44,vb44,vsx44,vs44]=readdat('plots/Long2d/rt_LongRe10k44.hvbs.fig',5000);%,6.9);
[hbx45,hb45,hsx45,hs45,vbx45,vb45,vsx45,vs45]=readdat('plots/Long2d/rt_LongRe10k45.hvbs.fig',4000);%,6.4);

[hbx51,hb51,hsx51,hs51,vbx51,vb51,vsx51,vs51]=readdat('plots/Long2d/rt_LongRe10k51.hvbs.fig',10000);%,2.5);
[hbx52,hb52,hsx52,hs52,vbx52,vb52,vsx52,vs52]=readdat('plots/Long2d/rt_LongRe10k52.hvbs.fig',8000);%,3);
[hbx53,hb53,hsx53,hs53,vbx53,vb53,vsx53,vs53]=readdat('plots/Long2d/rt_LongRe10k53.hvbs.fig',6000);%,5);
[hbx54,hb54,hsx54,hs54,vbx54,vb54,vsx54,vs54]=readdat('plots/Long2d/rt_LongRe10k54.hvbs.fig',5000);%,6);
[hbx55,hb55,hsx55,hs55,vbx55,vb55,vsx55,vs55]=readdat('plots/Long2d/rt_LongRe10k55.hvbs.fig',4000);%,4.6);

[hbx61,hb61,hsx61,hs61,vbx61,vb61,vsx61,vs61]=readdat('plots/Long2d/rt_LongRe10k61.hvbs.fig',10000);%,25);
[hbx62,hb62,hsx62,hs62,vbx62,vb62,vsx62,vs62]=readdat('plots/Long2d/rt_LongRe10k62.hvbs.fig',8000);%,25);
[hbx63,hb63,hsx63,hs63,vbx63,vb63,vsx63,vs63]=readdat('plots/Long2d/rt_LongRe10k63.hvbs.fig',6000);%,40);
[hbx64,hb64,hsx64,hs64,vbx64,vb64,vsx64,vs64]=readdat('plots/Long2d/rt_LongRe10k64.hvbs.fig',5000);%,80);
[hbx65,hb65,hsx65,hs65,vbx65,vb65,vsx65,vs65]=readdat('plots/Long2d/rt_LongRe10k65.hvbs.fig',4000);%,70);


%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
%plotAconst(...
%    hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5, ...
%    hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5, ...
%    vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5, ...
%    vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5, Velbs(), Velss(),Ats(),Mas)

if 1==0
figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
fitAbconst( ...
    hbx11,hb11,[2.50 5.95],hbx21,hb21,[2.52 6.05],hbx31,hb31,[2.57 6.24],hbx41,hb41,[2.65 6.64],hbx51,hb51,[2.77 7.32],hbx61,hb61,[3.15 8.00], ...
    hsx11,hs11,[2.50 5.95],hsx21,hs21,[2.52 6.05],hsx31,hs31,[2.57 6.24],hsx41,hs41,[2.65 6.64],hsx51,hs51,[2.77 7.32],hsx61,hs61,[3.15 8.00], Ats(1),Mas,'plots/Long2d/linfitsb1')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
fitAbconst( ...
    hbx12,hb12,[1.47 3.33],hbx22,hb22,[1.48 3.36],hbx32,hb32,[1.49 3.39],hbx42,hb42,[1.51 3.46],hbx52,hb52,[1.53 3.56],hbx62,hb62,[1.62 3.88], ...
    hsx12,hs12,[1.47 3.33],hsx22,hs22,[1.48 3.36],hsx32,hs32,[1.49 3.39],hsx42,hs42,[1.51 3.46],hsx52,hs52,[1.53 3.56],hsx62,hs62,[1.62 3.88], Ats(2),Mas,'plots/Long2d/linfitsb2')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
fitAbconst( ...
    hbx13,hb13,[1.15 2.49],hbx23,hb23,[1.15 2.51],hbx33,hb33,[1.16 2.53],hbx43,hb43,[1.17 2.56],hbx53,hb53,[1.18 2.61],hbx63,hb63,[1.22 2.74], ...
    hsx13,hs13,[1.15 2.49],hsx23,hs23,[1.15 2.51],hsx33,hs33,[1.16 2.53],hsx43,hs43,[1.17 2.56],hsx53,hs53,[1.18 2.61],hsx63,hs63,[1.22 2.74], Ats(3),Mas,'plots/Long2d/linfitsb3')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
fitAbconst( ...
    hbx14,hb14,[0.96 2.01],hbx24,hb24,[0.97 2.02],hbx34,hb34,[0.97 2.03],hbx44,hb44,[0.98 2.06],hbx54,hb54,[0.98 2.08],hbx64,hb64,[1.01 2.15], ...
    hsx14,hs14,[0.96 2.01],hsx24,hs24,[0.97 2.02],hsx34,hs34,[0.97 2.03],hsx44,hs44,[0.98 2.06],hsx54,hs54,[0.98 2.08],hsx64,hs64,[1.01 2.15], Ats(4),Mas,'plots/Long2d/linfitsb4')

figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
fitAbconst( ...
    hbx15,hb15,[0.82 1.63],hbx25,hb25,[0.82 1.64],hbx35,hb35,[0.83 1.65],hbx45,hb45,[0.83 1.66],hbx55,hb55,[0.83 1.68],hbx65,hb65,[0.84 1.71], ...
    hsx15,hs15,[0.82 1.63],hsx25,hs25,[0.82 1.64],hsx35,hs35,[0.83 1.65],hsx45,hs45,[0.83 1.66],hsx55,hs55,[0.83 1.68],hsx65,hs65,[0.84 1.71], Ats(5),Mas,'plots/Long2d/linfitsb5')
end


if 1==1
%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx11,hb11,hbx21,hb21,hbx31,hb31,hbx41,hb41,hbx51,hb51,hbx61,hb61, ...
    hsx11,hs11,hsx21,hs21,hsx31,hs31,hsx41,hs41,hsx51,hs51,hsx61,hs61, ...
    vbx11,vb11,vbx21,vb21,vbx31,vb31,vbx41,vb41,vbx51,vb51,vbx61,vb61, ...
    vsx11,vs11,vsx21,vs21,vsx31,vs31,vsx41,vs41,vsx51,vs51,vsx61,vs61, ...
    Velbs(1), Velss(1),Ats(1),Mas,20,hbmaxmin(1,:),hsmaxmin(1,:),vbmaxmin(1,:),vsmaxmin(1,:),'plots/Long2d/LongRe10kA1')

%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx12,hb12,hbx22,hb22,hbx32,hb32,hbx42,hb42,hbx52,hb52,hbx62,hb62, ...
    hsx12,hs12,hsx22,hs22,hsx32,hs32,hsx42,hs42,hsx52,hs52,hsx62,hs62, ...
    vbx12,vb12,vbx22,vb22,vbx32,vb32,vbx42,vb42,vbx52,vb52,vbx62,vb62, ...
    vsx12,vs12,vsx22,vs22,vsx32,vs32,vsx42,vs42,vsx52,vs52,vsx62,vs62, ...
    Velbs(2), Velss(2),Ats(2),Mas,12,hbmaxmin(2,:),hsmaxmin(2,:),vbmaxmin(2,:),vsmaxmin(2,:),'plots/Long2d/LongRe10kA2')

%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx13,hb13,hbx23,hb23,hbx33,hb33,hbx43,hb43,hbx53,hb53,hbx63,hb63, ...
    hsx13,hs13,hsx23,hs23,hsx33,hs33,hsx43,hs43,hsx53,hs53,hsx63,hs63, ...
    vbx13,vb13,vbx23,vb23,vbx33,vb33,vbx43,vb43,vbx53,vb53,vbx63,vb63, ...
    vsx13,vs13,vsx23,vs23,vsx33,vs33,vsx43,vs43,vsx53,vs53,vsx63,vs63, ...
    Velbs(3), Velss(3),Ats(3),Mas,10,hbmaxmin(3,:),hsmaxmin(3,:),vbmaxmin(3,:),vsmaxmin(3,:),'plots/Long2d/LongRe10kA3')

%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx14,hb14,hbx24,hb24,hbx34,hb34,hbx44,hb44,hbx54,hb54,hbx64,hb64, ...
    hsx14,hs14,hsx24,hs24,hsx34,hs34,hsx44,hs44,hsx54,hs54,hsx64,hs64, ...
    vbx14,vb14,vbx24,vb24,vbx34,vb34,vbx44,vb44,vbx54,vb54,vbx64,vb64, ...
    vsx14,vs14,vsx24,vs24,vsx34,vs34,vsx44,vs44,vsx54,vs54,vsx64,vs64, ...
    Velbs(4), Velss(4),Ats(4),Mas, 6,hbmaxmin(4,:),hsmaxmin(4,:),vbmaxmin(4,:),vsmaxmin(4,:),'plots/Long2d/LongRe10kA4')

%figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plotAconst(...
    hbx15,hb15,hbx25,hb25,hbx35,hb35,hbx45,hb45,hbx55,hb55,hbx65,hb65, ...
    hsx15,hs15,hsx25,hs25,hsx35,hs35,hsx45,hs45,hsx55,hs55,hsx65,hs65, ...
    vbx15,vb15,vbx25,vb25,vbx35,vb35,vbx45,vb45,vbx55,vb55,vbx65,vb65, ...
    vsx15,vs15,vsx25,vs25,vsx35,vs35,vsx45,vs45,vsx55,vs55,vsx65,vs65, ...
    Velbs(5), Velss(5),Ats(5),Mas, 4,hbmaxmin(5,:),hsmaxmin(5,:),vbmaxmin(5,:),vsmaxmin(5,:),'plots/Long2d/LongRe10kA5')
end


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
%plot(hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,'LineWidth',2)
semilogy(hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,'LineWidth',2)
title(['M=',num2str(meMa)],'FontSize',18)
xlabel('t','FontSize',16)
ylabel('h_b','FontSize',16)
myleg=legend(['A=',num2str(meAts(1))],['A=',num2str(meAts(2))],['A=',num2str(meAts(3))],['A=',num2str(meAts(4))],['A=',num2str(meAts(5))]);
set(myleg,'Location','NorthWest')
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,2)
%plot(hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,'LineWidth',2)
semilogy(hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('h_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,3)
%plot(vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,'LineWidth',2)
semilogy(vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('v_b','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
subplot(2,2,4)
%plot(vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,'LineWidth',2)
semilogy(vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,'LineWidth',2)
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
    vsx1,vs1,vsx2,vs2,vsx3,vs3,vsx4,vs4,vsx5,vs5,vsx6,vs6, Velb, Vels,meAt,meMas,maxtime,hbmm,hsmm,vbmm,vsmm,filename)

scrsz = get(0,'ScreenSize');
posfrac = [0.9 0.85];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1
        rgbarray(1,1:3) =  0/255;        %black        
        rgbarray(5,1:3) = [60 135 190]/255;   %spec blue
        rgbarray(4,1:3) = [164 40 40]/255;    %spec red
        rgbarray(3,1:3) = [90 192 146]/255;   %spec green,  [90 215 127]/255
        rgbarray(2,1:3) = [250 212 64]/255;   %spec yellow
        rgbarray(6,1:3) = [215 127 90]/255*1.18; %[164 86 28]/255;    %spec orange
        rgbarray(7,1:3) = [127 90 255]/255; %[240 120 120]/255;  %vort red

%subplot(2,2,1)
figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plot(hbx1,hb1,'Color',rgbarray(1,1:3),'LineWidth',2)
hold on
plot(hbx2,hb2,'Color',rgbarray(2,1:3),'LineWidth',2)
plot(hbx3,hb3,'Color',rgbarray(3,1:3),'LineWidth',2)
plot(hbx4,hb4,'Color',rgbarray(4,1:3),'LineWidth',2)
plot(hbx5,hb5,'Color',rgbarray(5,1:3),'LineWidth',2)
plot(hbx6,hb6,'Color',rgbarray(6,1:3),'LineWidth',2)
hold off
%plot(hbx1,hb1,'LineColor',rgbarray(1,1:3),hbx2,hb2,'LineColor',rgbarray(2,1:3),hbx3,hb3,'LineColor',rgbarray(3,1:3),hbx4,hb4,'LineColor',rgbarray(4,1:3),hbx5,hb5,'LineColor',rgbarray(5,1:3),hbx6,hb6,'LineColor',rgbarray(6,1:3),'LineWidth',2)
title(['A=',num2str(meAt)],'FontSize',18)
xlabel('t','FontSize',16)
ylabel('h_b','FontSize',16)
myleg=legend(['M=',num2str(meMas(1))],['M=',num2str(meMas(2))],['M=',num2str(meMas(3))],['M=',num2str(meMas(4))],['M=',num2str(meMas(5))],['M=',num2str(meMas(6))]);
set(myleg,'Location','NorthWest')
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
if hbmm(2)>hbmm(1)
    set(gca,'ylim',hbmm)
end

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'_hb.fig'];
saveas(gcf,curstr)
savefig([filename,'hb'], 'eps')
close all
%subplot(2,2,2)
figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plot(hsx1,hs1,'Color',rgbarray(1,1:3),'LineWidth',2)
hold on
plot(hsx2,hs2,'Color',rgbarray(2,1:3),'LineWidth',2)
plot(hsx3,hs3,'Color',rgbarray(3,1:3),'LineWidth',2)
plot(hsx4,hs4,'Color',rgbarray(4,1:3),'LineWidth',2)
plot(hsx5,hs5,'Color',rgbarray(5,1:3),'LineWidth',2)
plot(hsx6,hs6,'Color',rgbarray(6,1:3),'LineWidth',2)
hold off
%plot(hsx1,hs1,'Color',rgbarray(1,1:3),hsx2,hs2,'Color',rgbarray(2,1:3),hsx3,hs3,'Color',rgbarray(3,1:3),hsx4,hs4,'Color',rgbarray(4,1:3),hsx5,hs5,'Color',rgbarray(5,1:3),hsx6,hs6,'Color',rgbarray(6,1:3),'LineWidth',2)
xlabel('t','FontSize',16)
ylabel('h_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
if hsmm(2)>hsmm(1)
    set(gca,'ylim',hsmm)
end

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'_hs.fig'];
saveas(gcf,curstr)
savefig([filename,'hs'], 'eps')
close all
%subplot(2,2,3)
figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plot([0 max([max(vbx1(:)),max(vbx2(:)),max(vbx3(:)),max(vbx4(:)),max(vbx5(:))])],[Velb Velb],'k--','LineWidth',1)
hold on
plot(vbx1,vb1,'Color',rgbarray(1,1:3),'LineWidth',2)
plot(vbx2,vb2,'Color',rgbarray(2,1:3),'LineWidth',2)
plot(vbx3,vb3,'Color',rgbarray(3,1:3),'LineWidth',2)
plot(vbx4,vb4,'Color',rgbarray(4,1:3),'LineWidth',2)
plot(vbx5,vb5,'Color',rgbarray(5,1:3),'LineWidth',2)
plot(vbx6,vb6,'Color',rgbarray(6,1:3),'LineWidth',2)
%plot(vbx1,vb1,'Color',rgbarray(1,1:3),vbx2,vb2,'Color',rgbarray(2,1:3),vbx3,vb3,'Color',rgbarray(3,1:3),vbx4,vb4,'Color',rgbarray(4,1:3),vbx5,vb5,'Color',rgbarray(5,1:3),vbx6,vb6,'Color',rgbarray(6,1:3),'LineWidth',2)
hold off
xlabel('t','FontSize',16)
ylabel('v_b','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
if vbmm(2)>vbmm(1)
    set(gca,'ylim',vbmm)
end

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'_vb.fig'];
saveas(gcf,curstr)
savefig([filename,'vb'], 'eps')
close all
%subplot(2,2,4)
figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
plot([0 max([max(vsx1(:)),max(vsx2(:)),max(vsx3(:)),max(vsx4(:)),max(vsx5(:))])],[Vels Vels],'k--','LineWidth',1)
hold on
plot(vsx1,vs1,'Color',rgbarray(1,1:3),'LineWidth',2)
plot(vsx2,vs2,'Color',rgbarray(2,1:3),'LineWidth',2)
plot(vsx3,vs3,'Color',rgbarray(3,1:3),'LineWidth',2)
plot(vsx4,vs4,'Color',rgbarray(4,1:3),'LineWidth',2)
plot(vsx5,vs5,'Color',rgbarray(5,1:3),'LineWidth',2)
plot(vsx6,vs6,'Color',rgbarray(6,1:3),'LineWidth',2)
hold off
xlabel('t','FontSize',16)
ylabel('v_s','FontSize',16)
set(gca,'FontSize',16)
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
if vsmm(2)>vsmm(1)
    set(gca,'ylim',vsmm)
end

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'_vs.fig'];
saveas(gcf,curstr)
savefig([filename,'vs'], 'eps')
close all
end

function plotAResStud( ...
    hbx2,hb2,hbx5,hb5, ...
    hsx2,hs2,hsx5,hs5, ...
    vbx2,vb2,vbx5,vb5, ...
    meAt,meMas,maxtime,filename)
    %hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,hbx6,hb6, ...
    %hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,hsx6,hs6, ...
    %vbx1,vb1,vbx2,vb2,vbx3,vb3,vbx4,vb4,vbx5,vb5,vbx6,vb6, ...
    %meAt,meMas,maxtime,filename)

scrsz = get(0,'ScreenSize');
posfrac = [0.9 0.85];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1
        rgbarray(1,1:3) =  0/255;        %black        
        rgbarray(5,1:3) = [60 135 190]/255;   %spec blue
        rgbarray(4,1:3) = [164 40 40]/255;    %spec red
        rgbarray(3,1:3) = [90 192 146]/255;   %spec green,  [90 215 127]/255
        rgbarray(2,1:3) = [250 212 64]/255;   %spec yellow
        rgbarray(6,1:3) = [215 127 90]/255*1.18; %[164 86 28]/255;    %spec orange
        rgbarray(7,1:3) = [127 90 255]/255; %[240 120 120]/255;  %vort red

%subplot(2,2,1)
figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
set(gcf,'Position',[100 100 900 600])
%plot(hbx1,hb1,'Color',rgbarray(1,1:3),'LineWidth',2)
plot(hbx2,hb2,'Color',rgbarray(2,1:3),'LineWidth',2)
hold on
plot(hsx2,hs2,'--','Color',(rgbarray(4,1:3)+0)/1,'LineWidth',2)
plot(vbx2,vb2,'-.','Color',(rgbarray(3,1:3)+0)/1,'LineWidth',2)
%plot(hbx3,hb3,'Color',rgbarray(3,1:3),'LineWidth',2)
%plot(hbx4,hb4,'Color',rgbarray(4,1:3),'LineWidth',2)
plot(hbx5,hb5,'Color',rgbarray(5,1:3),'LineWidth',2)
%plot(hbx6,hb6,'Color',rgbarray(6,1:3),'LineWidth',2)

%plot(hsx1,hs1,'--','Color',rgbarray(1,1:3),'LineWidth',1)
%plot(hsx3,hs3,'--','Color',rgbarray(3,1:3),'LineWidth',1)
%plot(hsx4,hs4,'--','Color',rgbarray(4,1:3),'LineWidth',1)
plot(hsx5,hs5,'--','Color',(rgbarray(6,1:3)+0)/1,'LineWidth',2)
%plot(hsx6,hs6,'--','Color',rgbarray(6,1:3),'LineWidth',1)

%plot(vbx1,vb1,':','Color',rgbarray(1,1:3),'LineWidth',1)
%plot(vbx3,vb3,':','Color',rgbarray(3,1:3),'LineWidth',1)
%plot(vbx4,vb4,':','Color',rgbarray(4,1:3),'LineWidth',1)
plot(vbx5,vb5,'-.','Color',(rgbarray(1,1:3)+0)/1,'LineWidth',2)
%plot(vbx6,vb6,':','Color',rgbarray(6,1:3),'LineWidth',1)
hold off
xlabel('t','FontSize',20,'interpreter','latex')
ylabel('$h_b$','FontSize',20,'interpreter','latex')
%myleg=legend(['M=',num2str(meMas(1))],['M=',num2str(meMas(2))],['M=',num2str(meMas(3))],['M=',num2str(meMas(4))],['M=',num2str(meMas(5))],['M=',num2str(meMas(6))]);
myleg=legend('M=0.3, J=6',...
             'M=0.3, J=5',...
             'M=0.3, J=7',...
             'M=1.0, J=6',...
             'M=1.0, J=5',...
             'M=1.0, J=7' )
set(myleg,'Location','NorthWest')
set(myleg,'interpreter','latex')
set(myleg,'FontSize',20)
title('Resolution Study of Bubble Evolution','FontSize',20,'interpreter','latex')
curlims=get(gca,'xlim');
set(gca,'xlim',[0 min(maxtime,curlims(2))])
set(gca,'fontsize',18)
set(gca, ...
    'box', 'on',...
    'tickdir', 'in',...
    'ticklength',[.02 .02],...
    'xminortick','on',...
    'yminortick','on',...
    'linewidth',2,...
    'ygrid','off')
set(gcf,'paperpositionmode','auto','Color',[1,1,1])


set(gcf,'PaperPositionMode','auto')
curstr=[filename,'_ResStud.fig'];
saveas(gcf,curstr)
        print ('-depsc2', [curstr, '.eps' ])
set(gca,'xlim',[2 2.5])

        print ('-depsc2', [curstr, '.zm.eps' ])
%savefig(filename, 'eps')
end

function fitAconst( ...
    hbx1,hb1,tb1,hbx2,hb2,tb2,hbx3,hb3,tb3,hbx4,hb4,tb4,hbx5,hb5,tb5,hbx6,hb6,tb6, ...
    hsx1,hs1,ts1,hsx2,hs2,ts2,hsx3,hs3,ts3,hsx4,hs4,ts4,hsx5,hs5,ts5,hsx6,hs6,ts6, meAt,meMas,filename)

hbxu1 = hbx1((hbx1>tb1(1))&(hbx1<tb1(2)));
hbu1  = hb1 ((hbx1>tb1(1))&(hbx1<tb1(2)));
hbxu2 = hbx2((hbx2>tb2(1))&(hbx2<tb2(2)));
hbu2  = hb2 ((hbx2>tb2(1))&(hbx2<tb2(2)));
hbxu3 = hbx3((hbx3>tb3(1))&(hbx3<tb3(2)));
hbu3  = hb3 ((hbx3>tb3(1))&(hbx3<tb3(2)));
hbxu4 = hbx4((hbx4>tb4(1))&(hbx4<tb4(2)));
hbu4  = hb4 ((hbx4>tb4(1))&(hbx4<tb4(2)));
hbxu5 = hbx5((hbx5>tb5(1))&(hbx5<tb5(2)));
hbu5  = hb5 ((hbx5>tb5(1))&(hbx5<tb5(2)));
hbxu6 = hbx6((hbx6>tb6(1))&(hbx6<tb6(2)));
hbu6  = hb6 ((hbx6>tb6(1))&(hbx6<tb6(2)));

hsxu1 = hsx1((hsx1>ts1(1))&(hsx1<ts1(2)));
hsu1  = hs1 ((hsx1>ts1(1))&(hsx1<ts1(2)));
hsxu2 = hsx2((hsx2>ts2(1))&(hsx2<ts2(2)));
hsu2  = hs2 ((hsx2>ts2(1))&(hsx2<ts2(2)));
hsxu3 = hsx3((hsx3>ts3(1))&(hsx3<ts3(2)));
hsu3  = hs3 ((hsx3>ts3(1))&(hsx3<ts3(2)));
hsxu4 = hsx4((hsx4>ts4(1))&(hsx4<ts4(2)));
hsu4  = hs4 ((hsx4>ts4(1))&(hsx4<ts4(2)));
hsxu5 = hsx5((hsx5>ts5(1))&(hsx5<ts5(2)));
hsu5  = hs5 ((hsx5>ts5(1))&(hsx5<ts5(2)));
hsxu6 = hsx6((hsx6>ts6(1))&(hsx6<ts6(2)));
hsu6  = hs6 ((hsx6>ts6(1))&(hsx6<ts6(2)));

hbp1=polyfit(hbxu1,log(hbu1),1)
hbp2=polyfit(hbxu2,log(hbu2),1)
hbp3=polyfit(hbxu3,log(hbu3),1)
hbp4=polyfit(hbxu4,log(hbu4),1)
hbp5=polyfit(hbxu5,log(hbu5),1)
hbp6=polyfit(hbxu6,log(hbu6),1)

hsp1=polyfit(hsxu1,log(hsu1),1)
hsp2=polyfit(hsxu2,log(hsu2),1)
hsp3=polyfit(hsxu3,log(hsu3),1)
hsp4=polyfit(hsxu4,log(hsu4),1)
hsp5=polyfit(hsxu5,log(hsu5),1)
hsp6=polyfit(hsxu6,log(hsu6),1)

subplot(1,2,1)
%semilogy(hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,hbx6,hb6,    'LineWidth',2)
plot(hbx1,hb1,hbx2,hb2,hbx3,hb3,hbx4,hb4,hbx5,hb5,hbx6,hb6,    'LineWidth',2)
myxlim=get(gca,'xlim');
myylim=get(gca,'ylim');
hold on
%semilogy( ...
plot( ...
         hbx1,exp(hbp1(1)*hbx1+hbp1(2)),'--',...
         hbx2,exp(hbp2(1)*hbx2+hbp2(2)),'--',...
         hbx3,exp(hbp3(1)*hbx3+hbp3(2)),'--',...
         hbx4,exp(hbp4(1)*hbx4+hbp4(2)),'--',...
         hbx5,exp(hbp5(1)*hbx5+hbp5(2)),'--',...
         hbx6,exp(hbp6(1)*hbx6+hbp6(2)),'--',    'LineWidth',1)
hold off
set(gca,'xlim',myxlim);
set(gca,'ylim',myylim);
title(['A=',num2str(meAt)],'FontSize',18)
xlabel('t','FontSize',16)
ylabel('h_b','FontSize',16)
myleg=legend(['M=',num2str(meMas(1))],['M=',num2str(meMas(2))],['M=',num2str(meMas(3))],['M=',num2str(meMas(4))],['M=',num2str(meMas(5))],['M=',num2str(meMas(6))]);
set(myleg,'Location','NorthWest')
set(gca,'FontSize',16)
%curlims=get(gca,'xlim');
%set(gca,'xlim',[0 min(maxtime,curlims(2))])

subplot(1,2,2)
%semilogy(hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,hsx6,hs6,    'LineWidth',2)
plot(hsx1,hs1,hsx2,hs2,hsx3,hs3,hsx4,hs4,hsx5,hs5,hsx6,hs6,    'LineWidth',2)
myxlim=get(gca,'xlim');
myylim=get(gca,'ylim');
hold on
%semilogy( ...
plot( ...
         hsx1,exp(hsp1(1)*hsx1+hsp1(2)),'--',...
         hsx2,exp(hsp2(1)*hsx2+hsp2(2)),'--',...
         hsx3,exp(hsp3(1)*hsx3+hsp3(2)),'--',...
         hsx4,exp(hsp4(1)*hsx4+hsp4(2)),'--',...
         hsx5,exp(hsp5(1)*hsx5+hsp5(2)),'--',...
         hsx6,exp(hsp6(1)*hsx6+hsp6(2)),'--',    'LineWidth',1)
hold off
set(gca,'xlim',myxlim);
set(gca,'ylim',myylim);
xlabel('t','FontSize',16)
ylabel('h_s','FontSize',16)
set(gca,'FontSize',16)
%curlims=get(gca,'xlim');
%set(gca,'xlim',[0 min(maxtime,curlims(2))])

set(gcf,'PaperPositionMode','auto')
curstr=[filename,'.fig'];
saveas(gcf,curstr)
savefig(filename, 'eps')
end

function fitAbconst( ...
    hbx1,hb1,tb1,hbx2,hb2,tb2,hbx3,hb3,tb3,hbx4,hb4,tb4,hbx5,hb5,tb5,hbx6,hb6,tb6, ...
    hsx1,hs1,ts1,hsx2,hs2,ts2,hsx3,hs3,ts3,hsx4,hs4,ts4,hsx5,hs5,ts5,hsx6,hs6,ts6, meAt,meMas,filename)

hbxu1 = hbx1((hbx1>tb1(1))&(hbx1<tb1(2)));
hbu1  = hb1 ((hbx1>tb1(1))&(hbx1<tb1(2)));
hbxu2 = hbx2((hbx2>tb2(1))&(hbx2<tb2(2)));
hbu2  = hb2 ((hbx2>tb2(1))&(hbx2<tb2(2)));
hbxu3 = hbx3((hbx3>tb3(1))&(hbx3<tb3(2)));
hbu3  = hb3 ((hbx3>tb3(1))&(hbx3<tb3(2)));
hbxu4 = hbx4((hbx4>tb4(1))&(hbx4<tb4(2)));
hbu4  = hb4 ((hbx4>tb4(1))&(hbx4<tb4(2)));
hbxu5 = hbx5((hbx5>tb5(1))&(hbx5<tb5(2)));
hbu5  = hb5 ((hbx5>tb5(1))&(hbx5<tb5(2)));
hbxu6 = hbx6((hbx6>tb6(1))&(hbx6<tb6(2)));
hbu6  = hb6 ((hbx6>tb6(1))&(hbx6<tb6(2)));

hsxu1 = hsx1((hsx1>ts1(1))&(hsx1<ts1(2)));
hsu1  = hs1 ((hsx1>ts1(1))&(hsx1<ts1(2)));
hsxu2 = hsx2((hsx2>ts2(1))&(hsx2<ts2(2)));
hsu2  = hs2 ((hsx2>ts2(1))&(hsx2<ts2(2)));
hsxu3 = hsx3((hsx3>ts3(1))&(hsx3<ts3(2)));
hsu3  = hs3 ((hsx3>ts3(1))&(hsx3<ts3(2)));
hsxu4 = hsx4((hsx4>ts4(1))&(hsx4<ts4(2)));
hsu4  = hs4 ((hsx4>ts4(1))&(hsx4<ts4(2)));
hsxu5 = hsx5((hsx5>ts5(1))&(hsx5<ts5(2)));
hsu5  = hs5 ((hsx5>ts5(1))&(hsx5<ts5(2)));
hsxu6 = hsx6((hsx6>ts6(1))&(hsx6<ts6(2)));
hsu6  = hs6 ((hsx6>ts6(1))&(hsx6<ts6(2)));

hbp1=polyfit(hbxu1,log(hbu1+hsu1),1)
hbp2=polyfit(hbxu2,log(hbu2+hsu2),1)
hbp3=polyfit(hbxu3,log(hbu3+hsu3),1)
hbp4=polyfit(hbxu4,log(hbu4+hsu4),1)
hbp5=polyfit(hbxu5,log(hbu5+hsu5),1)
hbp6=polyfit(hbxu6,log(hbu6+hsu6),1)

plot(hbx1,hb1+hs1,hbx2,hb2+hs2,hbx3,hb3+hs3,hbx4,hb4+hs4,hbx5,hb5+hs5,hbx6,hb6+hs6,    'LineWidth',2)
myxlim=get(gca,'xlim');
myylim=get(gca,'ylim');
hold on
%semilogy( ...
plot( ...
         hbx1,exp(hbp1(1)*hbx1+hbp1(2)),'--',...
         hbx2,exp(hbp2(1)*hbx2+hbp2(2)),'--',...
         hbx3,exp(hbp3(1)*hbx3+hbp3(2)),'--',...
         hbx4,exp(hbp4(1)*hbx4+hbp4(2)),'--',...
         hbx5,exp(hbp5(1)*hbx5+hbp5(2)),'--',...
         hbx6,exp(hbp6(1)*hbx6+hbp6(2)),'--',    'LineWidth',1)
hold off
set(gca,'xlim',myxlim);
set(gca,'ylim',myylim);
title(['A=',num2str(meAt)],'FontSize',18)
xlabel('t','FontSize',16)
ylabel('h_b','FontSize',16)
myleg=legend(['M=',num2str(meMas(1))],['M=',num2str(meMas(2))],['M=',num2str(meMas(3))],['M=',num2str(meMas(4))],['M=',num2str(meMas(5))],['M=',num2str(meMas(6))]);
set(myleg,'Location','NorthWest')
set(gca,'FontSize',16)
%curlims=get(gca,'xlim');
%set(gca,'xlim',[0 min(maxtime,curlims(2))])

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
