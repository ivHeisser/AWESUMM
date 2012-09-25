clc
delta = 0.1;
x0 = 1;
x = 0.9:0.000001:1.1;
y = ((x - x0)/delta - 1).^2.*((x - x0)/delta + 1).^2;
plot(x, y)