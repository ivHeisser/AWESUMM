figure
station = 122;
params{1} = 'Den_rho';
params{2} = 'visc';
params{3} = 'XMom';
params{4} = 'Den_rho';
lim1 = [1 - 1e-4, 1.0012];
lim2 = [1-1e-4, 1.0017];
lim3 = [-1e-3, 0.0013];
lim4 = [2.5-1e-4, 2.504];
% lim4 = [0, 2.5];
limits = [lim1;lim2;lim3;lim4];

n0 = 0;
N = 320;
each = 1;
for i = n0:each:N
    plot_1D('results/wall_c0001b000001_TL_visc', i, params)%, limits)
	xlim([0.95, 1.05])
	ylim([2.2, 2.4])
    pause(0.1)
end
% plot_1D('results/1D_sharp', station, params)