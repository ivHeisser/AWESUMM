function show1D_batch
N = 21;
dN = 1;
N0 = 0000;
casename = 'results/1D_sharp';
param1 = 'Den_rho';
param2 = 'Pressure';
param3 = 'E_Total';
param4 = 'XMom';
figure
for i = N0:dN:N
	plot_1D(casename, i, param1, param2, param3, param4)
	%plot_1D(casename, i, param1, param4)
	pause(0.01)
end