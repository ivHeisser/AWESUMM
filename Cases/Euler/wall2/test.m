clc
delta1 = 0.5;
delta2 = 0.01;
delta3 = 0.1;
delta4 = 0.1;

x1 = 2;
x2 = 3;
x3 = 2;
x4 = 2;

x = linspace(0, 5, 20000);
y1 = 0.5*(1 - tanh((x-x1)/delta1));
y2 = 0.5*(1 + tanh((x-x2)/delta2));
y3 = 0.5*(tanh((x-x3)/delta3) - tanh((x - x4)/delta4));
subplot(4, 1, 1)
plot(x, y1, 'r', x, y2, 'g', x, y3, 'b')
subplot(4, 1, 2)
plot(x, y1, 'r')
subplot(4, 1, 3)
plot(x, y2, 'g')
subplot(4, 1, 4)
plot(x, y3, 'b')