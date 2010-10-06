%function out = showme3D(fileName, figType, plotType, varName, time)

function showme3D(eps)

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\';
end
global POSTPROCESS_DIR
%POSTPROCESS_DIR = '/home/vasilyev/wlt_3d_DBs_Jonathan/post_process'
%POSTPROCESS_DIR = 'D:\Oleg_Vasilyev\Research\FORTRAN\wlt_3d_DBs\post_process'
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl '..' pl 'post_process']

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)
cd('..')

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

plot_comp='Density_rho'



%for iter=1:31
iter=0



c_wlt_3d( ...
 'test.' ... %file,
, [0 20] ...% j_range,
, eps ...% eps,
, [0]...% bounds,
, 'coeff' ...% fig_type,
, 'surf' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 90 ...% el,
, 0.9 ...% slev,
, plot_comp ...% plot_comp,
, iter ...% station_num,
, 1 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]'] ) % n0 
pause(0.1)
%end


%, 'Species_Scalar_1' ...% plot_comp,


cd('mfiles')
