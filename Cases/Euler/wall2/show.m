figure
station = 1000;
params{1} = 'Den_rho';
params{2} = 'visc';
params{3} = 'E_Total';
params{4} = 'Pressure';
lim1 = [1 - 1e-4, 1.0012];
lim2 = [1-1e-4, 1.0017];
lim3 = [2.5-1e-4, 2.504];
% lim3 = [05, 2.5];
lim4 = [0, 2.504];
% lim4 = [0, 2.5];
% lim1 = [10, 1.0012];
limits = [lim1;lim2;lim3;lim4];
% plot_1D('results/1D_visc', station, params, limits)
% plot_1D('results/1D_novisc', station, params, limits)
% plot_1D('results/1D_visc4_diff', station, params, limits)
% plot_1D('results/1D_visc_backw', station, params, limits)
plot_1D('results/wall_c0001b000001_TL_visc', station, params)%, limits)
% plot_1D('results/1D_visc_bigger_shifts_HIGH2', station, params, limits)
% plot_1D('results/1D_visc_bigger_shifts_checkorder', station, params, limits)