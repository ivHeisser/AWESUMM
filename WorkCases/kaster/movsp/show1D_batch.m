function show1D_batch
N = 1500;
dN = 10;
N0 = 0000;
casename = 'results/1D/shock_1D';
param = {'Den_rho', 'Pressure', 'E_Total', 'XMom'};
figure
for i = N0:dN:N
% 	plot_1D(casename, i, param1, param2, param3, param4)
	plot_1D(casename, i, param)
	pause(0.01)
end