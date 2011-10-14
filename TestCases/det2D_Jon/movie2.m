names = {'_lset_test', '_test', '_lset_sm', '_lset', '_lset20', '_lset1', '_sm', '', '1'; ...
		  200, 200, 200, 200, 200, 51, 200, 200, 76}
% names = {'_lset_test', '_test', '_lset_sm', '_lset', '_lset20', '_lset1', '_sm', '', '1'; ...
% 		  1, 1, 1, 1, 1, 1, 1, 1, 1}

NCell = size(names, 2);
for j = 1:NCell
	for i = 0:names{2, j}
% 		if i == 0 
		showme3D(['conduction', names{1, j}, '.'],'T', i,'solution')
		set(gcf, 'Visible', 'Off')
		sz1 = get(gca, 'Position');
		pause(0.1)
		xlim([-1, 1])
		ylim([-1, 1])
% 		subplot('Position', [.5, .01, .4, .4])
		subplot(1, 2, 2)
		showgrid_clean(6,[1 5:9],0,'s','conduction',i)
		sz2 = get(gca, 'Position');
		set(gca, 'Position', [sz2(1), sz2(2), sz1(3), sz1(4)])
		mkdir(['pics/cond', names{1, j}])
		name = [['pics/cond', names{1, j}, '/', names{1, j}, '.'], int2str(i), '.png'];
		print(gcf, '-dpng', name)
	end
end

% for i = 0:10:200
%     showme3D('conduction_lset20.','T', i,'solution')
%     pause(0.1)
%     set(gcf, 'OuterPosition', [100, 100, 500, 500]);
%     xlim([-1, 1])
%     ylim([-1, 1])
%     name = ['pics/cond_lset20.', int2str(i), '.png']
%     print(gcf, '-dpng', name)
% end
% 
% for i = 0:5:70
%     showme3D('conduction1.','T', i,'solution')
%     pause(0.1)
%     set(gcf, 'OuterPosition', [100, 100, 500, 500]);
%     xlim([-1, 1])
%     ylim([-1, 1])
%     name = ['pics/cond1.', int2str(i), '.png']
%     print(gcf, '-dpng', name)
% end
