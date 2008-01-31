%function out = showme3D(fileName, figType, plotType, varName, time)

function showme3D(st_num)
close all

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\';
end
global POSTPROCESS_DIR
%POSTPROCESS_DIR = '/home/vasilyev/wlt_3d_DBs_Jonathan/post_process'
%POSTPROCESS_DIR = 'D:\Oleg_Vasilyev\Research\FORTRAN\wlt_3d_DBs\post_process'
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl 'post_process']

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
%    plot_type  'surf' = surface plots, 'contour' = contour plots, 'isosurface' = plot isosurface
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

[h]=figure
c_wlt_3d( ...
 'shallow_water_2d.' ... %file,
, [ 0 20] ...% j_range,
, 0.0 ...% eps,
, [0]...% bounds,
, 'solution' ...% fig_type,
, 'contour' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 0 ...% el,
, 0.9 ...% slev,
, 'eta' ...% plot_comp,
, st_num ...% station_num,
, 0 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]'] ) % n0 
title('eta')
saveas(h, ['Images/swres_eta_', num2str(st_num),'.jpg'])

[h]=figure

c_wlt_3d( ...
 'shallow_water_2d.' ... %file,
, [ 0 20] ...% j_range,
, 0.0 ...% eps,
, [0]...% bounds,
, 'solution' ...% fig_type,
, 'contour' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 0 ...% el,
, 0.9 ...% slev,
, 'Ux' ...% plot_comp,
, st_num ...% station_num,
, 1 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]'] ) % n0 
title('Ux')
saveas(h, ['Images/swres_Ux_', num2str(st_num),'.jpg'])

[h]=figure

c_wlt_3d( ...
 'shallow_water_2d.' ... %file,
, [ 0 20] ...% j_range,
, 0.0 ...% eps,
, [0]...% bounds,
, 'solution' ...% fig_type,
, 'contour' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 0 ...% el,
, 0.9 ...% slev,
, 'Uy' ...% plot_comp,
, st_num ...% station_num,
, 1 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]'] ) % n0 
title('Uy')
saveas(h, ['Images/swres_Uy_', num2str(st_num),'.jpg'])


[h]=figure

c_wlt_3d( ...
 'shallow_water_2d.' ... %file,
, [ 0 20] ...% j_range,
, 0.0 ...% eps,
, [0]...% bounds,
, 'grid' ...% fig_type,
, 'contour' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 0 ...% el,
, 0.9 ...% slev,
, 'Uy' ...% plot_comp,
, st_num ...% station_num,
, 1 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]'] ) % n0 
title('Uy')
saveas(h, ['Images/swres_Uy_', num2str(st_num),'.jpg'])

