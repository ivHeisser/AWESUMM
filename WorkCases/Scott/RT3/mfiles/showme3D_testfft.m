%function out = showme3D(fileName, figType, plotType, varName, time)
function showme3D_testfft(iter,file)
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





%for iter=1:31



global mrkcl mrksz
mrkcl = [1,0,0]
mrksz = 1

figure(1) 

%iter=100

%file='rt_DIFF.'
eps=0.0 
bounds=[0]
plot_component='X-Momentum' 
j_range= [0 20]
station_num= iter
plot_type = 'surf'
x0=[0 0 0 2]
n0=[[0 1 1]' [0 1 -1]']


if size(j_range,2) == 1                           % set j_min and j_max
  j_min=j_range;
  j_max=j_range;
elseif size(j_range,2) == 2  
  j_min=j_range(1);
  j_max=j_range(2);
else
  j_min=0;
  j_max=20;
end

%c_wlt_3d( ...
%  file  ... %file,
%, j_range ...% j_range,
%, eps ...% eps,
%, bounds...% bounds,
%, 'solution' ...% fig_type,
%, plot_type ...% plot_type,
%, 'none' ...% obstacle,
%, 0 ...% az,
%, 90 ...% el,
%, 0.9 ...% slev,
%, plot_component ...% plot_comp,
%, iter ...% station_num,
%, 1 ...% fignum,
%, x0...% x0,
%, n0 ) % n0 
%pause(0.1)
%end

  [u,x,y,z,nx,ny,nz,dim,tm] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);
[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax] ...
      = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0);

  cd('mfiles')
for i=1:length(x)
for j=1:length(y)
uexact(i,j)=cos(2*pi*x(j));
err(i,j)=abs(uexact(i,j)-u(i,j,1))/max(abs(uexact(:)));
end
end

figure(1)
contour(x,y,u(:,:,1),50)
figure(2)
contour(x,y,uexact,50)
figure(3)
contour(x,y,err)

