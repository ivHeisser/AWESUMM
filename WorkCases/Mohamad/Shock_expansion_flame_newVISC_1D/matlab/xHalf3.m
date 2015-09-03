function [xHa,cHa] = xHalf3(y,x,c)
% Calculates half reaction location for fluid reactants for given time and fuel
% mass fraction vectors

n_step = length(x);

format long

% Find all locations where Y=0.5
k=0;
yHalf=0.0;
y=y-0.5;

y1=y(1);
y2=y(2);
x1=x(1);
x2=x(2);
%if (y(n_step)<yHalf & y2 >yHalf)
for i=1:n_step-1
    y1=y(i);
    y2=y(i+1);
    x1=x(i);
    x2=x(i+1);
    if (y1*y2 <= 0)
        k=k+1;
        y1;
        y2;
        xH = x1*(yHalf-y2)/(y1-y2) + x2*(yHalf-y1)/(y2-y1);
        xHalf(k) = xH;
        cHalf(k) = c(i)*(xH-x2)/(x1-x2) + c(i+1)*(xH-x1)/(x2-x1);
    end
end
x1;
x2;
xHa = xHalf;
cHa = cHalf;
%out = x1*(yHalf-y2)/(y1-y2) + x2*(yHalf-y1)/(y2-y1);
% else
%     disp('Simulation did not run long enough to consume half reactants.')
%     out = 0;
% end

% Plot fuel mass fraction vs time
% figure(3)
% plot(x,y,'-k')
% hold on
% plot(xHalf,zeros(size(xHalf)),'xr')
% hold off

