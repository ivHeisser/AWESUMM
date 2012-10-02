function plot_1D(casename, station, outputs)
lcols = {'x-k', 'x-r', 'x-b', 'x-g'};
if nargin == 1
	data = importdata([casename, '.0000.dat']);
	params = data.textdata(4,:);
	paramnum = length(params);
	disp('Parameters:')
	disp('-------------------------------------')
	for i = 2:paramnum
		disp(params{i})
	end
	disp('-------------------------------------')
else
	data = importdata([casename, '.', sprintf('%04d', station), '.dat']);
	params = data.textdata(4,:);
	paramnum = length(params);
% 	plotdata = [];
	plotdata.x = data.data(:, 1)';
	for i = 2:paramnum
		plotdata.(params{i}) = data.data(:, i)';
	end
	if nargin == 2
		disp(['No parameter is given. ', params{2}, ' will be ploted'])
		plot(plotdata.x, plotdata.(params{2}), lcols{1})
		title(params{2}, 'Interpreter', 'none')
	elseif nargin == 3
		plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
		title(outputs{1}, 'Interpreter', 'none')
	elseif nargin == 4
		subplot(1, 2, 1)
		plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
		title(outputs{1}, 'Interpreter', 'none')
		subplot(1, 2, 2)
		plot(plotdata.x, plotdata.(outputs{2}), lcols{2})
		title(outputs{2}, 'Interpreter', 'none')
	elseif nargin == 5
		subplot(2, 2, [1, 3])
		plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
		title(outputs{1}, 'Interpreter', 'none')
		subplot(2, 2, 2)
		plot(plotdata.x, plotdata.(outputs{2}), lcols{2})
		title(outputs{3}, 'Interpreter', 'none')
		subplot(2, 2, 4)
		plot(plotdata.x, plotdata.(outputs{3}), lcols{3})
		title(outputs{3}, 'Interpreter', 'none')
	elseif nargin >= 6
		if nargin > 6
			disp('Can accept only up to 4 parameters. More than that ignored')
		end
		subplot(2, 2, 1)
		plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
		title(outputs{1}, 'Interpreter', 'none')
		subplot(2, 2, 2)
		plot(plotdata.x, plotdata.(outputs{2}), lcols{2})
		title(outputs{2}, 'Interpreter', 'none')
		subplot(2, 2, 3)
		plot(plotdata.x, plotdata.(outputs{3}), lcols{3})
		title(outputs{3}, 'Interpreter', 'none')
		subplot(2, 2, 4)
		plot(plotdata.x, plotdata.(outputs{4}), lcols{4})
		title(outputs{4}, 'Interpreter', 'none')
	end
end