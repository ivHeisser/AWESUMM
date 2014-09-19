% h1 = figure('P'); h2 = figure();
splmaxi = 1; splmaxj = 1;
scr = get(0, 'ScreenSize');
h = figure('Position', [0, 0, scr(3), scr(4)]);
vis = false;
if vis, set(h, 'PaperPositionMode', 'auto'), end
N = 4000; each = 20;
var = 'Den_rho'; ptype = 'solution';
% CASE = 'non-moving/nonmov';
CASE = 'nonmov_modvisc/nonmov_modvisc';
rootdir = 'movie2/';
for i = 0:each:N
	clc
%  	subplot(splmaxi, splmaxj, 1)
% 	figure(h)
% 	u1 = showme3D('hires/woutBrink.hires.', var, i, ptype, splmaxi, splmaxj, 1);
	%showme3D('wedge_M2.0Q15.JMX5', var, i, ptype, splmaxi, splmaxj, 1);
	%showsolgrid(3, 's', 'Pressure', 'wedge_M2.0Q15.JMX5', i)
	showsolgrid(1, 'p', var, CASE, i)
%     hold on
%     plot3([0.25, 1.25], [0, (1.25 - 0.25)*tan(pi*10/180.0)], [10,10],  'k', 'LineWidth', 3)
%     plot3([0.25, 1.5], [0, (1.5 - 0.25)*tan(pi*(51.1153)/180.0)], [10,10], 'k', 'LineWidth', 3)
%     plot3([1.25, 1.5], [1, 1]*(1.25 - 0.25)*tan(pi*10/180.0), [10,10], 'k', 'LineWidth', 3)
%     hold off
% 	ylim([0, 1])
%  	hold on
% 	subplot(1, 2, 1)
% 	mask(1);
% 	hold off
	if vis
		set(h, 'Visible', 'Off')
		print(gcf, '-depsc', [rootdir, var, '_SP_R075_JMX5_', num2str(i/each), '.eps'])
	else
		pause(0.01)
	end
end