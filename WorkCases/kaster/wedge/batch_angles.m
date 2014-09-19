function batch_angles
M = 1.6;
theta = 0:0.01:14.5;
beta1 = arrayfun(@(x) th_b_m_roots(M, x, pi/4), theta);
beta2 = arrayfun(@(x) th_b_m_roots(M, x, pi/2), theta);
plot(theta, beta1)
hold on
plot(theta, beta2)


function beta = th_b_m_roots(M, theta, b0)
global gamma
gamma = 1.4;
theta = theta*pi/180;
beta = 180*fzero(@(x) th_b_m(theta, x, M), b0)/pi;


function root = SecantSolver(fun, p1, p2, e)
if abs(fun(p1)) < e
	root = p1;
	return
elseif abs(fun(p2)) < e
	root = p2;
	return
end
while true
	root = p2 - fun(p2)*(p2 - p1)/(fun(p2) - fun(p1));
	if abs(fun(root)) < e
		break
	end
	p1 = p2; p2 = root;
end

function f = th_b_m(theta, beta, M)
global gamma
f = sin(theta)*sin(beta) - 2*cos(theta)*cos(beta)*(M^2*sin(beta)^2-1)/(M^2*(gamma+cos(2*beta))+2);
