set(0,'Units','normalized')
fHandle = figure;

h = openfig('plots/vb_0.fig','new','invisible');
set(gca(h),'Position', [0 0.5 1 .5]);
copyobj(gca(h),fHandle)

h = openfig('plots/LANL_MA11b_Y_0.fig','new','invisible');
set(gca(h),'Position', [0.5 0 1 .5]);
copyobj(gca(h),fHandle)

saveas(gcf,'plots/temp.fig')
