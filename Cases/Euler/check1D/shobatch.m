figure
station = 500;
params{1} = 'Den_rho';
params{2} = 'Pressure';
params{3} = 'XMom';
params{4} = 'E_Total';
lim1 = [1 - 1e-4, 1.0012];
lim2 = [1-1e-4, 1.0017];
lim3 = [-1e-3, 0.0013];
lim4 = [2.5-1e-4, 2.504];
% lim4 = [0, 2.5];
limits = [lim1;lim2;lim3;lim4];

n0 = 0;
N = 500;
each = 5;
for i = n0:each:N
    plot_1D('results/1D_visc4_diff', i, params, limits)
    pause(0.05)
end
% plot_1D('results/1D_sharp', station, params)