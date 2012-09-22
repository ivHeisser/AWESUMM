%function out = showme3D(fileName, figType, plotType, varName, time)

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\'; %'
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = '/home/jregele/personal/wlt_code/25March2011/post_process'
%POSTPROCESS_DIR = [pwd pl 'post_process'];
path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)

% plot output from poisson_3d.out
%
%
% args 
%    file       output file name
%    j_range    = [j_min j_max] (range of levels to plot )
%    eps        plot only valuse > eps (if<0  percent of wlt coeff. range)
%    bounds     = [xmin xmax ymin ymax zmin zmax] plot within bounds
%    fig_type   'coeff' = plot wlt coefficents, 'grid' = plot grid, 'solution' = plot solution
%    plot_type  'surf' = surface plotsz, 'contour' = contour plots, 'isosurface' = plot isosurface
%               'slice' = sliceomatic
%    obstacle   'none' = no obstacle plot, 'sphere', 'cylinder' 
%    az, el     azimuth and elevation for the direction to look at the plot
%    slev       level of isosurface choosed (in % of maximum value)
%    plot_comp ux, uy, uz, wx, wy, wz, magu, magw
%    station_num         station # (ie. the number of the output file
%    fignum     figure number to use for output
%   x0 - coordinate and the slise half thickness, e.g.  x0=[x y z del];
%   n0 - array of vectors normal to the slice planes, e.g. n0=[[0 1 1]' [0 1 -1]']; 

%
%
% function pl = c_wlt_3d(file,j_range,eps,bounds,fig_type,plot_type,obstacle,az,el,slev,plot_comp,station_num,fignum,x0,n0)
%twoPlot('channel_0800b5.', [ 0 20], 0.0, [0], 'solution', 'contour', 'none', 0, 0, 0.9, 'Temperature', 145, 0, [0 0 0 2], [[0 1 1]' [0 1 -1]'] )


c_wlt_3d( ... 
'det2D_E0725_B035_j7.' ... %file,
...%'channel_0725_140_14b1_small.' ... %file,
...%'cchannel_0725_035c1.' ... %file,
, [ 0 20] ...% j_range,
, 0.0 ...% eps,
, [0]...% bounds,
, 'solution' ...% fig_type,
, 'contour' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 0 ...% el,
, 0.9 ...% slev,
, 'Pressure' ...% plot_comp,
, 160 ...% station_num,
, 0 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]']... % n0 
, 'p') % s/p

%caxis([ 0 15])
set(gca,'clim',[0 ,15])

%colorbar
