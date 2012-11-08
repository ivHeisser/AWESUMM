clc
cases = {'results/wall_c01b001', 'results/wall_c001b0001', 'results/wall_c0001b00001'};
eta = [0.1, 0.2, 0.3];
cols = ['r'; 'b'; 'g'];
param = 'Den_rho';
t_start = 0;
t_end = 1000;
t_iter = 1;
x0 = 1.0;

for i = 1:3
	plotdata{i} = time_ext(cases{i}, param, t_start, t_end, t_iter, x0); %#ok
	disp(['done ', int2str(i)])
end

subplot(2, 1, 1)
for i = 1:3
	plot(t_start:t_iter:t_end, plotdata{i}, cols(i))
	hold on
end
grid on
subplot(2, 1, 2)
plot(eta, [plotdata{1}(end), plotdata{2}(end), plotdata{3}(end)])
grid on