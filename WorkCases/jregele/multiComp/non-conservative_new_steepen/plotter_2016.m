close all;clc;clear;
figure('position', [0, 0, 1000, 600])
%load ('A.mat')
%% Data export for the ellipse problem
Nof = 2130;
A = zeros(Nof,1);
% [kineticenergy,Density,Density1,Density2,XMomentum,YMomentum,Energy,Alpha1,Pressure,Temperature,data_10,Points0,Points1,Points2]

for i=1:9
    filename = ['integrated_variables/integrated_vars.' num2str(i) '.csv'];
    A(i,1) = importfile_ellipse(filename);
end

for i=10:99
    filename = ['integrated_variables/integrated_vars.' num2str(i) '.csv'];
    A(i,1) = importfile_ellipse(filename);
end

for i=100:999
    filename = ['integrated_variables/integrated_vars.' num2str(i) '.csv'];
    A(i,1) = importfile_ellipse(filename);
end

for i=1000:Nof
    filename = ['integrated_variables/integrated_vars.' num2str(i) '.csv'];
    A(i,1) = importfile_ellipse(filename);
end


imin = 1;
imax = 876;
a = axes;
set(a,'TickLabelInterpreter', 'tex');
K = A(imin:imax)';
X = -pi:2*pi/(imax-imin):pi;
plot(X,K,'--k');
set(gca,'xlim',[-pi() pi]);
h1 = xlabel('Time','Interpreter','TeX','fontsize',24);
set(h1,'Interpreter','latex');
h1 = ylabel('Kinetic Energy','Interpreter','TeX','fontsize',24);
set(h1,'Interpreter','latex');
set(a,'XTick',-pi:2*pi/4:pi);
set(a,'XTickLabel',{'0','T/4','T/2','3T/4','T'});


set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
grid on;
% Ellips 1
a1 = .1*5;
a2=  .02;
x1 = -pi+pi/6;
x2 =  2*a1-pi+pi/6;
y1 = 0.05;
y2 = 0.05;
e =  sqrt(1-a2^2/a1^2);
a = 1/2*sqrt((x2-x1)^2+(y2-y1)^2);
b = a*sqrt(1-e^2);
t = linspace(0,2*pi);
X = a*cos(t);
Y = b*sin(t);
w = atan2(y2-y1,x2-x1);
x = (x1+x2)/2 + X*cos(w) - Y*sin(w);
y = (y1+y2)/2 + X*sin(w) + Y*cos(w);
hold on; plot(x,y,'r-')
% Ellips 2
a1 = .1*2;
a2=  0.05;
x1 = -a1;
x2 =  a1;
y1 = 0.15;
y2 = 0.15;
e =  sqrt(1-a2^2/a1^2);
a = 1/2*sqrt((x2-x1)^2+(y2-y1)^2);
b = a*sqrt(1-e^2);
t = linspace(0,2*pi);
X = a*cos(t);
Y = b*sin(t);
w = atan2(y2-y1,x2-x1);
x = (x1+x2)/2 + X*cos(w) - Y*sin(w);
y = (y1+y2)/2 + X*sin(w) + Y*cos(w);
hold on; plot(x,y,'r-')
% Ellips 3
a1 = .1*5;
a2=  .02;
x1 =  -2*a1+pi-pi/6;
x2 =  pi-pi/6;
y1 = 0.05;
y2 = 0.05;
e =  sqrt(1-a2^2/a1^2);
a = 1/2*sqrt((x2-x1)^2+(y2-y1)^2);
b = a*sqrt(1-e^2);
t = linspace(0,2*pi);
X = a*cos(t);
Y = b*sin(t);
w = atan2(y2-y1,x2-x1);
x = (x1+x2)/2 + X*cos(w) - Y*sin(w);
y = (y1+y2)/2 + X*sin(w) + Y*cos(w);
hold on; plot(x,y,'r-')
% Ellips 4
a1 = .1*3;
a2=  .03;
x1 =  -a1+pi/2+1;
x2 =  pi/2+1+a1;
y1 = 0.3;
y2 = 0.3;
e =  sqrt(1-a2^2/a1^2);
a = 1/2*sqrt((x2-x1)^2+(y2-y1)^2);
b = a*sqrt(1-e^2);
t = linspace(0,2*pi);
X = a*cos(t);
Y = b*sin(t);
w = atan2(y2-y1,x2-x1);
x = (x1+x2)/2 + X*cos(w) - Y*sin(w);
y = (y1+y2)/2 + X*sin(w) + Y*cos(w);
hold on; plot(x,y,'r-')
% Ellips 5
a1 = .1*3;
a2=  .03;
x1 =  -a1-pi/2 -1;
x2 =  -pi/2+a1- 1;
y1 = 0.3;
y2 = 0.3;
e =  sqrt(1-a2^2/a1^2);
a = 1/2*sqrt((x2-x1)^2+(y2-y1)^2);
b = a*sqrt(1-e^2);
t = linspace(0,2*pi);
X = a*cos(t);
Y = b*sin(t);
w = atan2(y2-y1,x2-x1);
x = (x1+x2)/2 + X*cos(w) - Y*sin(w);
y = (y1+y2)/2 + X*sin(w) + Y*cos(w);
hold on; plot(x,y,'r-')


box off;
grid off;
% set(gca,'XMinorTick','on','YMinorTick','on');