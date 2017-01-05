clear;close all;clc;

%% LAD
subplot(1,2,1)
% FINAL
filename = ['LAD_final_0.1.csv'];
[X Y] = import_LAD(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = X(I);X=[X;X(1)];
Y = Y(I);Y=[Y;Y(1)];
plot(X(1:end),Y(1:end),'r--'); hold on;

filename = ['LAD_final_0.5.csv'];
[X Y] = import_LAD(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = X(I);X=[X;X(1)];
Y = Y(I);Y=[Y;Y(1)];
plot(X,Y,'r');

filename = ['LAD_final_0.9.csv'];
[X Y] = import_LAD(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = X(I);X=[X;X(1)];
Y = Y(I);Y=[Y;Y(1)];
plot(X,Y,'r--');

% INITIAL
filename = ['LAD_initial_0.1.csv'];
[X Y] = import_LAD(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = X(I);X=[X;X(1)];
Y = Y(I);Y=[Y;Y(1)];
plot(X,Y,'k--')

filename = ['LAD_initial_0.5.csv'];
[X Y] = import_LAD(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = X(I);X=[X;X(1)];
Y = Y(I);Y=[Y;Y(1)];
plot(X,Y,'k')

filename = ['LAD_initial_0.9.csv'];
[X Y] = import_LAD(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = X(I);X=[X;X(1)];
Y = Y(I);Y=[Y;Y(1)];
plot(X,Y,'k--'); hold off;
axis([-1.5 1.5 -1.75 1.75])
 set(gca,'visible','off');
set(gcf,'color','white');
set(gca,'color','white');
axis equal;
%% MUSCL
clear all;
subplot(1,2,2)
% FINAL
filename = ['wyatt_final_0.1.csv'];
[X Y] = import_wyatt(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = 2*X(I);X=[X;X(1)];
Y = 2*Y(I);Y=[Y;Y(1)];
plot(X(1:end),Y(1:end),'r--'); hold on;

filename = ['wyatt_final_0.5.csv'];
[X Y] = import_wyatt(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = 2*X(I);X=[X;X(1)];
Y = 2*Y(I);Y=[Y;Y(1)];
plot(X,Y,'r-');

filename = ['wyatt_final_0.9.csv'];
[X Y] = import_wyatt(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = 2*X(I);X=[X;X(1)];
Y = 2*Y(I);Y=[Y;Y(1)];
plot(X,Y,'r--');

% INITIAL
filename = ['wyatt_initial_0.1.csv'];
[X Y] = import_wyatt(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = 2*X(I);X=[X;X(1)];
Y = 2*Y(I);Y=[Y;Y(1)];
plot(X,Y,'k--')

filename = ['wyatt_initial_0.5.csv'];
[X Y] = import_wyatt(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = 2*X(I);X=[X;X(1)];
Y = 2*Y(I);Y=[Y;Y(1)];
plot(X,Y,'k')

filename = ['wyatt_initial_0.9.csv'];
[X Y] = import_wyatt(filename,2,93);
theta = atan(Y./(X+1e-32));
theta = pi.*(X<0.0) + pi/2.*(Y<0.0).*(X<0.0) + theta;
[theta I] = sort(theta);
X = 2*X(I);X=[X;X(1)];
Y = 2*Y(I);Y=[Y;Y(1)];
plot(X,Y,'k--'); hold off;
axis([-1.5 1.5 -1.75 1.75]);
 set(gca,'visible','off');
set(gcf,'color','white');
set(gca,'color','white');
axis equal;