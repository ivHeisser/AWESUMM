clc
cases = {'results/wall_c0001b000001_TL_visc'};
eta = [0.1, 0.2, 0.3];
cols = ['r'; 'b'; 'g'];
param = 'Den_rho';
t_start = 0;
t_end = 821;
t_iter = 1;
x0 = 0.6;

for i = 1:1
	plotdata{i} = time_ext(cases{i}, param, t_start, t_end, t_iter, x0); %#ok
	disp(['done ', int2str(i)])
end

% subplot(2, 1, 1)
for i = 1:1
	plot(t_start:t_iter:t_end, plotdata{i}, cols(i))
	hold on
end
% grid on
% subplot(2, 1, 2)
% plot(eta, [plotdata{1}(end), plotdata{2}(end), plotdata{3}(end)])
% grid on