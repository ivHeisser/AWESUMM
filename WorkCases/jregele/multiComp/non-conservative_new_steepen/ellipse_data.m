close all;clc;clear;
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

X = 0:213/(2130-1):213
plot(X,A);


%set(h1,'Interpreter','latex');