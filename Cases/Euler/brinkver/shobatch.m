% h1 = figure('P'); h2 = figure();
clc
splmaxi = 1; splmaxj = 1;
scr = get(0, 'ScreenSize');
h = figure('Position', [0, 0, scr(3), scr(4)]);
vis = false;
if vis, set(h, 'PaperPositionMode', 'auto'), end
N = 298; each = 2;
var = 'Pressure'; ptype = 'solution';
rootdir = 'movie2/';
for i = 0:each:N
 	subplot(splmaxi, splmaxj, 1)
% 	figure(h)
% 	u1 = showme3D('hires/woutBrink.hires.', var, i, ptype, splmaxi, splmaxj, 1);
	u1 = showme3D('wedge_M2.0Q15.JMX4.H2', var, i, ptype, splmaxi, splmaxj, 1);
	set(gca, 'CLim', [0, 3])
% 	hold on
% 	z1 = zeros(100, 100);
% 	z1(:, :) = 100; 
% 	x1 = 0:0.01:1.5; y1
% 	xlim([0, 1])
%	lim = get(gca, 'Clim');
% 	u1 = showme3D('lores/wnewBrink.lores.', var, i, ptype, splmaxi, splmaxj, 1);
% 	u1 = showme3D('lores/woutBrink.lores.', var, i, ptype, splmaxi, splmaxj, 1);
% 	set(gca, 'CLim', [0.1, 1], 'zlim', [0, 1])
% 	caxis([0.1, 1])
%	text(0, 1, int2str(i))
	if vis, set(h, 'Visible', 'Off'), end;
	
% 	subplot(splmaxi, splmaxj, 2)
% % % 	figure(h)
% 	u2 = showme3D('hires/wBrink.hires.', var, i, ptype, splmaxi, splmaxj, 2);
% % 	u2 = showme3D('blob_hires/test/nopenper.', var, i, ptype, splmaxi, splmaxj, 2);
% % 	u2 = showme3D('blob_hires/test/pen9_hires.', var, i, ptype, splmaxi, splmaxj, 2);
% % 	u2 = showme3D('lores/wnewBrink.lores.', var, i, ptype, splmaxi, splmaxj, 1);
% 	xlim([-1, 1])
% 	set(gca, 'CLim', lim)%, 'zlim', [0, 1])
% 	caxis(lim)
% % 	showme3D('good2/gauss_NRBC.', 'Pressure', i, 'solution')
% %  	err1 = abs(u2(1, :) - u1(1, :));
% % 	s = max(err1);
% % 	subplot(splmaxi, splmaxj, [2, 4])
% % 	plot(i, s, 's')
% % 	xlim([0, N])
% % 	hold on
% 	if vis, set(h, 'Visible', 'Off'), end;
% 	subplot(splmaxi, splmaxj, 3)
% % 	u3 = showme3D('hires/wnewBrink.hires.', var, i, ptype, splmaxi, splmaxj, 3);
% 	u3 = showme3D('hires/wnewBrink_vn10.hires.', var, i, ptype, splmaxi, splmaxj, 3);
% 	set(gca, 'CLim', [0.1, 1], 'zlim', [0, 1])
% 	xlim([-1, 1])
% 	caxis([0.1, 1])
% 	if vis, set(h, 'Visible', 'Off'), end;
% 	
% 	u4 = showme3D('hires/wBrink.hires.', var, i, ptype, splmaxi, splmaxj, 4);
% 	if vis, set(h, 'Visible', 'Off'), end;
% % 	u2 = showme3D('lores/wnewBrink.lores.', var, i, ptype, splmaxi, splmaxj, 1);
% % 	text(0, 1, int2str(i))
% 	xlim([-1, 1])
% 	set(gca, 'CLim', [0.1, 1], 'zlim', [0, 1])
% 	caxis([0.1, 1])


	pause(0.01)
	if vis, print(gcf, '-dpng', [rootdir, var, '_MS_WEDGE_', num2str(i/each)]), end
end
