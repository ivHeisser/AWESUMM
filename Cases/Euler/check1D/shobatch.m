% h1 = figure('P'); h2 = figure();
splmaxi = 1; splmaxj = 1;
scr = get(0, 'ScreenSize');
h = figure('Position', [0, 0, scr(3), scr(4)]);
vis = false;
if vis, set(h, 'PaperPositionMode', 'auto'), end
N = 66; each = 2;
var = 'Pressure'; ptype = 'solution';
CASE = 'manysph.etac01etaB001.JMX7';
rootdir = 'movie2/';
for i = 0:each:N
	clc
%  	subplot(splmaxi, splmaxj, 1)
% 	figure(h)
% 	u1 = showme3D('hires/woutBrink.hires.', var, i, ptype, splmaxi, splmaxj, 1);
	%showme3D('wedge_M2.0Q15.JMX5', var, i, ptype, splmaxi, splmaxj, 1);
	%showsolgrid(3, 's', 'Pressure', 'wedge_M2.0Q15.JMX5', i)
	showsolgrid(1, 'p', var, CASE, i)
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