function beta = th_b_m_roots(M, theta)
global gamma
gamma = 1.4;
theta = theta*pi/180;
beta = 180*fzero(@(x) th_b_m(theta, x, M), pi/4)/pi;

function f = th_b_m(theta, beta, M)
global gamma
f = sin(theta)*sin(beta) - 2*cos(theta)*cos(beta)*(M^2*sin(beta)^2-1)/(M^2*(gamma+cos(2*beta))+2);