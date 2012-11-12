function val = time_ext(caserootname, param, t_start, t_end, t_iter, x0)
[~, nvals] = size(t_start:t_iter:t_end);
val = zeros(1, nvals);
k = 1;
eps = 1e-1;
for i = t_start:t_iter:t_end
	data = importdata([caserootname, '.', sprintf('%04d', i), '.dat']);
	params = data.textdata(4,:);
	paramnum = length(params);
	plotdata.x = data.data(:, 1)';
	for j = 2:paramnum
		plotdata.(params{j}) = data.data(:, j)';
	end
	ind = find(abs(plotdata.x - x0) <= eps);
	vals = plotdata.(param);
	val(k) = vals(1, ind(1));
	k = k + 1;
	disp(['done ', int2str(i)])
end
% plot(t_start:t_iter:t_end, val, col)