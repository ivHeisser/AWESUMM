function plotdata = plot_1D(casename, varargin)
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
	data = importdata([casename, '.', sprintf('%04d', varargin{1}), '.dat']);
	params = data.textdata(4,:);
	paramnum = length(params);
% 	plotdata = [];
	plotdata.x = data.data(:, 1)';
    
    plotdata.Density = data.data(:,2)';
    plotdata.xMom = data.data(:,3)';
    plotdata.Energy = data.data(:,4)';
    
    
    %plot (plotdata.x,plotdata.Density,'xk')
% 	for i = 2:paramnum
% 		plotdata.(params{i}) = data.data(:, i)';
% 	end
% 	if nargin == 2
% 		disp(['No parameter is given. ', params{2}, ' will be ploted'])
% 		plot(plotdata.x, plotdata.(params{2}), lcols{1})
% 		title(params{2}, 'Interpreter', 'none')
% 	elseif nargin == 3
% 		plot(plotdata.x, plotdata.(varargin{2}), lcols{1})
% 		title(varargin{2}, 'Interpreter', 'none')
% 	elseif nargin == 4
% 		subplot(1, 2, 1)
% 		plot(plotdata.x, plotdata.(varargin{2}), lcols{1})
% 		title(varargin{2}, 'Interpreter', 'none')
% 		subplot(1, 2, 2)
% 		plot(plotdata.x, plotdata.(varargin{3}), lcols{2})
% 		title(varargin{3}, 'Interpreter', 'none')
% 	elseif nargin == 5
% 		subplot(2, 2, [1, 3])
% 		plot(plotdata.x, plotdata.(varargin{2}), lcols{1})
% 		title(varargin{2}, 'Interpreter', 'none')
% 		subplot(2, 2, 2)
% 		plot(plotdata.x, plotdata.(varargin{3}), lcols{2})
% 		title(varargin{3}, 'Interpreter', 'none')
% 		subplot(2, 2, 4)
% 		plot(plotdata.x, plotdata.(varargin{4}), lcols{3})
% 		title(varargin{4}, 'Interpreter', 'none')
% 	elseif nargin >= 6
% 		if nargin > 6
% 			disp('Can accept only up to 4 parameters. More than that ignored')
% 		end
% 		subplot(2, 2, 1)
% 		plot(plotdata.x, plotdata.(varargin{2}), lcols{1})
% 		title(varargin{2}, 'Interpreter', 'none')
% 		subplot(2, 2, 2)
% 		plot(plotdata.x, plotdata.(varargin{3}), lcols{2})
% 		title(varargin{3}, 'Interpreter', 'none')
% 		subplot(2, 2, 3)
% 		plot(plotdata.x, plotdata.(varargin{4}), lcols{3})
% 		title(varargin{4}, 'Interpreter', 'none')
% 		subplot(2, 2, 4)
% 		plot(plotdata.x, plotdata.(varargin{5}), lcols{4})
% 		title(varargin{5}, 'Interpreter', 'none')
% 	end
end