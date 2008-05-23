%function out = showme3D(fileName, figType, plotType, varName, time)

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
iter=1000



file='test.'
eps=0.0 
bounds=[0]
plot_component='Species_Scalar_1' 
j_max=
station_num= iter


c_wlt_3d( ...
 'test.' ... %file,
, [0 20] ...% j_range,
, 0.0 ...% eps,
, [0]...% bounds,
, 'solution' ...% fig_type,
, 'surf' ...% plot_type,
, 'none' ...% obstacle,
, 0 ...% az,
, 90 ...% el,
, 0.9 ...% slev,
, 'Species_Scalar_1' ...% plot_comp,
, iter ...% station_num,
, 1 ...% fignum,
, [0 0 0 2]...% x0,
, [[0 1 1]' [0 1 -1]'] ) % n0 
pause(0.1)
%end









  [u,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);
  
cd('mfiles')
  if ( dim == 2 )&((strcmp(plot_type,'isosurface'))|(strcmp(plot_type,'slice')))
    plot_type = 'surf';
  end
  
  fprintf(1,'size(u) =');
  disp(size(u));
  fprintf(1,'nz = %d\n',nz)
  
  
  
  if size(bounds,2) == 6
    xmin=bounds(1);
    xmax=bounds(2);
    ymin=bounds(3);
    ymax=bounds(4);
    zmin=bounds(5);
    zmax=bounds(6);
  else
    xmin=min(x);
    xmax=max(x);
    ymin=min(y);
    ymax=max(y);
    if(dim == 3 )
      zmin=min(z);
      zmax=max(z);
    end
  end 
  
  
  if( strcmp(plot_type  , 'surf'))
    if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
      zmin=min(min(min(u)));
      zmax=max(max(max(u)));
    else
      zmin=min(min(u));
      zmax=max(max(u));
    end
    if( zmin == zmax ) 
      zmin = zmin -1;
      zmax= zmax +1;
    end
    zmin=min(min(min(u)));
    zmax=max(max(max(u)));
    
    for zslice = 1:nz
      set(cla,'nextplot','replace')
      clf;
      l1=0.1;b1=0.1;w1=0.75;h1=0.75;
      ax1 = axes('position',[l1,b1,w1,h1]);
      surface(x,y,u(:,:,zslice));
      shading interp;
      view(az,el);
      % for vorticity to look nice use :    vor_pal;
      %  wmax = max(max(abs(u(:,:,zslice))))
      caxis([zmin zmax]);
      %ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
      %set(ax2,'fontsize',16);
      set(gcf,'renderer','zbuffer');
      set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
      set(gca,'PlotBoxAspectRatio',[1 1 1])
      %set(gca,'View',[40 30])
      %colorbar(ax2,'peer',ax1);
      mycolorbar('vert');
      zlabel('solution')
      if( nz ~= 1 )
	title(['Solution, zSlice =' , num2str(zslice) ])
	fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
      else
	title(['Solution' ])
      end
      %xlabel('x')
      %ylabel('y')
      set(gca,'clim',[zmin,zmax])
      if( nz ~= 1 ) 
	pause;
      end
      
    end
  end
  

    