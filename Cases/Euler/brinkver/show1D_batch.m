function show1D_batch
N = 1000;
dN = 4;
N0 = 0;
casename = 'results/initial_1D';
casename = 'results/etac0001/etac0001etaB001_1D_OBS_1';
param1 = 'Den_rho';
param2 = 'Pressure';
param3 = 'visc';
param4 = 'XMom';
figure
for i = N0:dN:N
	plot_1D(casename, i, param1, param2, param3, param4)
	%plot_1D(casename, i, param1, param4)
	pause(0.01)
end