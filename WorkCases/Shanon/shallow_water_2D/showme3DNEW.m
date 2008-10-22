%function out = showme3D(fileName, figType, plotType, varName, time)
function showme3DNEW(proc, file, iter)
% close all
local_dir = pwd;
if isunix
pl = '/';
else
    pl = '\';
endglobal POSTPROCESS_DIR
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



% function pl =
% c_wlt_3d(file,j_range,eps,bounds,fig_type,plot_type,obstacle,az,el,slev,plot_comp,station_num,fignum,x0,n0)

%for iter=1:31



global mrkcl mrksz
mrkcl = [0,0,0]
mrksz = 1

%figure(1) 

%iter=100

%file='rt_DIFF.'
eps=0.0 
bounds=[0]
plot_component='eta' 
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
j_range = [j_min, j_max];
%j_range = [3, 3];

  [eta,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,plot_component,j_range,station_num, proc);
 

  plot_component='Ux' 
  
  [etau,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,plot_component,j_range,station_num, proc);
  u=etau./eta;

  plot_component='Uy' 
  
  [etav,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,plot_component,j_range,station_num, proc);
  v=etav./eta;

%close all
space=1;
cntnum=100;
scrsz = get(0,'ScreenSize')
%figure('Position',[1 scrsz(4)/2 scrsz(3)/4 scrsz(4)/2])
figure
whitebg([1 1 1])
set(gcf, 'Color', 'w')
% 
%subplot(2, 1, 1)
%subplot(2, 2, 1)

%mycontourf(x, y, eta,cntnum)
%%shading interp
%title('Eta, Sea Surface Height', 'fontsize', 16, 'fontweight', 'b')
%xlabel('x', 'fontsize', 14, 'fontweight', 'b')
%ylabel('y', 'fontsize', 14, 'fontweight', 'b')
%%axis([min(x), max(x) min(y), max(y), 0.99, 1.05])
%%colormap winter
%%colorbar
%% 
% subplot(2, 2, 2)
% 
%%mycontourf(x, y, u, cntnum)
%hold on
% %colorbar
% quiver(x(1:space:end)', y(1:space:end)', u(1:space:end,1:space:end), v(1:space:end,1:space:end), 'k', 'Linewidth', 1, 'MaxHeadSize', 2)
% title('Horizontal Velocity, u', 'fontsize', 16, 'fontweight', 'b')
% xlabel('x', 'fontsize', 14, 'fontweight', 'b')
% ylabel('y', 'fontsize', 14, 'fontweight', 'b')% hold off
%% colormap jet
% 
% subplot(2, 2, 3)
% 
% mycontourf(x, y, v, cntnum)
% hold on
% %colorbar
% quiver(x(1:space:end)', y(1:space:end)', u(1:space:end,1:space:end), v(1:space:end,1:space:end), 'k', 'Linewidth', 1, 'MaxHeadSize', 2)
% title('Horizontal Velocity, u', 'fontsize', 16, 'fontweight', 'b')
% xlabel('x', 'fontsize', 14, 'fontweight', 'b')
% ylabel('y', 'fontsize', 14, 'fontweight', 'b')
% hold off
% 
% subplot(2, 2, 4)
%%subplot(2, 1, 2)

%[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
%    = res2matlab(file,eps,bounds,plot_component,j_range(1),j_range(2),station_num,1,x0,n0, proc);

%plot(xstm,ystm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
%set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);

%title('Adaptive Grid', 'fontsize', 16, 'fontweight', 'b')
%xlabel('x', 'fontsize', 14, 'fontweight', 'b')
%ylabel('y', 'fontsize', 14, 'fontweight', 'b')

disp(min(eta))
min(u)
min(v) 
max(eta)
max(u)
max(v)

%saveas(gcf, 'CASE4.eps')
%print -depsc CASE4


end
