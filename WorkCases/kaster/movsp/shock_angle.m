function beta = shock_angle(theta, Mach, beta0)
% beta0 = beta0*pi/180;
beta = fzero(@(x) wedge(theta, x, Mach), beta0);
% x = 0:pi/100:pi/2;
% y = arrayfun(@(x) wedge(theta, x, Mach), x);
% plot(x,y)

function val = wedge(theta, beta, Mach)
gamma = 1.4;
val = tan(theta)*((gamma+1)/2 - sin(beta)^2+1/Mach^2)*sin(beta) - (sin(beta)^2 - 1/Mach^2)*cos(beta);