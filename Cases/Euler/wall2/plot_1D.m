function plot_1D(casename, station, outputs, limits)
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
	plotdata.x = data.data(:, 1)';
	for i = 2:paramnum
		plotdata.(params{i}) = data.data(:, i)';
	end
    if nargin == 2
		disp(['No parameter is given. ', params{2}, ' will be ploted'])
		plot(plotdata.x, plotdata.(params{2}), lcols{1})
        ax(1) = gca;
		title(params{2}, 'Interpreter', 'none')
        plotsnum = 1;
    else
        if length(outputs) == 1
            plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
            ax(1) = gca;
            plotsnum = 1;
            title(outputs{1}, 'Interpreter', 'none')
        elseif length(outputs) == 2
            subplot(1, 2, 1)
            plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
            ax(1) = gca;
            title(outputs{1}, 'Interpreter', 'none')
            subplot(1, 2, 2)
            plot(plotdata.x, plotdata.(outputs{2}), lcols{2})
            ax(2) = gca;
            title(outputs{2}, 'Interpreter', 'none')
            plotsnum = 2;
        elseif length(outputs) == 3
            subplot(2, 2, [1, 3])
            plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
            ax(1) = gca;
            title(outputs{1}, 'Interpreter', 'none')
            subplot(2, 2, 2)
            plot(plotdata.x, plotdata.(outputs{2}), lcols{2})
            ax(2) = gca;
            title(outputs{3}, 'Interpreter', 'none')
            subplot(2, 2, 4)
            plot(plotdata.x, plotdata.(outputs{3}), lcols{3})
            ax(3) = gca;
            title(outputs{3}, 'Interpreter', 'none')
            plotsnum = 3;
    	elseif length(outputs) >= 4
            if length(outputs) > 4
                disp('Can accept only up to 4 parameters. More than that ignored')
            end
            subplot(2, 2, 1)
            plot(plotdata.x, plotdata.(outputs{1}), lcols{1})
            ax(1) = gca;
            title(outputs{1}, 'Interpreter', 'none')
            subplot(2, 2, 2)
            plot(plotdata.x, plotdata.(outputs{2}), lcols{2})
            ax(2) = gca;
            title(outputs{2}, 'Interpreter', 'none')
            subplot(2, 2, 3)
            plot(plotdata.x, plotdata.(outputs{3}), lcols{3})
            ax(3) = gca;
            title(outputs{3}, 'Interpreter', 'none')
            subplot(2, 2, 4)
            plot(plotdata.x, plotdata.(outputs{4}), lcols{4})
            ax(4) = gca;
            title(outputs{4}, 'Interpreter', 'none')
            plotsnum = 4;
			text(1, 2.5, int2str(station))
        end 
        if nargin == 4
            for i = 1:plotsnum
                set(ax(i), 'YLim', limits(i, :))
            end
        end
    end
end