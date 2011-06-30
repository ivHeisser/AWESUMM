function showme3D_Shanon(file,j_min_forgrid, j_max_forgrid, colorforgrid, mrkszforgrid, ivar1, var1, ivar2, var2, ivar3, var3, ivar4, var4, ivar5, var5, ivar6, var6, igrid, iter)
%close all
%close all hidden

%Info on types of plots, 
  cntnum=100;   %sets number of contours
  vectoryn=1;   %1-yes, otherwise no, used to plot vectors over first velocity plot
  space=1;      %used to space out vectors
  fileformat = '.fig';
  setsurfscale = 1;   %0-want to set scale for surface/line plots, 1-default
  surfscale = 10e-4;   %set scale for surface/line plots
  savefile = 0;  %1-if want figure saved to file, 0-don't save to file
  dt_write = 0.01;   %used for plotting analytic solution
  analyticsoln=0;      %1-want to plot analytic solution of eta
  colorabaropt = 0;     %if 1, colorbar is on
  j_max_vector = 3;      %j_max for velocity vector plot

typeall=[1, 1, 1, 1, 1, 1];     %type:  1-contourf, 2-surf, 3-line plot
 slice=80;           %slice for using line plot above
%itotal=SUM(ivar1, ivar2, ivar3, ivar4, ivar5, ivar6);
ivarall=[ivar1, ivar2, ivar3, ivar4, ivar5, ivar6];
indices=find(ivarall);
itotal=length(indices);

if (itotal==0) && (igrid==1)
    gridonly=1;
else
    gridonly=0;
end
%To get path

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl 'post_process']

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)

%Parameters for inter3d
global mrkcl mrksz
mrkcl = [0,0,0];
mrksz = 1;
eps=0.0;
bounds=[0];
j_range= [0 9];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum='s';

%Plot variable(s)
%scrsz = get(0,'ScreenSize');
%figure
%('OuterPosition',[1 scrsz(4)/2 scrsz(3)/2 scrsz(4)/2])

if itotal==1 || gridonly==1
    if gridonly==0
    subplot(1, 1+igrid, 1)
    plotvar(indices(1), typeall(indices(1)))
    if igrid==1
      subplot(1, 1+igrid, 2)
      plotgrid
    end
    if savefile==1
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)), fileformat]
    saveas(gcf, name)
    end
    elseif gridonly==1
        plotgrid
    end
elseif itotal==2
    subplot(1, 2+igrid,  1)
    plotvar(indices(1), typeall(indices(1)))
    subplot(1, 2+igrid,  2)
    plotvar(indices(2), typeall(indices(2)))
    if igrid==1
      subplot(2+igrid,1, 3)
      plotgrid
    end
    if savefile==1
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)), fileformat]
    saveas(gcf, name)
    end
elseif itotal==3
    subplot(2, 2, 1)
    plotvar(indices(1), typeall(indices(1)))
    axis equal
    axis tight
    subplot(2, 2, 2)
    plotvar(indices(2), typeall(indices(2)))
        axis equal
    axis tight
    subplot(2, 2, 3)
    plotvar(indices(3), typeall(indices(3)))
    axis equal
    axis tight
    if igrid==1
      subplot(2, 2, 4)
      plotgrid
    end
    if savefile==1
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)),num2str(indices(3)), fileformat]
    saveas(gcf, name)
    end
elseif itotal==4
    subplot(2, 2, 1)
    plotvar(indices(1), typeall(indices(1)))
    subplot(2, 2, 2)
    plotvar(indices(2), typeall(indices(2)))
    subplot(2, 2, 3)
    plotvar(indices(3), typeall(indices(3)))
    subplot(2, 2, 4)
    plotvar(indices(4), typeall(indices(4)))
    if savefile==1
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)),num2str(indices(3)),num2str(indices(4)), fileformat]
    saveas(gcf, name)
    end
    close all
    if igrid==1
      figure
      plotgrid
      if savefile==1
      name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)),num2str(indices(3)),num2str(indices(4)),'_grid', fileformat]
      saveas(gcf, name)  
      end
    end
elseif itotal==5

elseif itotal==6

elseif itotal==7

end
 






function plotvar(varnum, type)

if varnum==1
var=var1;
elseif varnum==2
var=var2
elseif varnum==3
var=var3
elseif varnum==4
var=var4
elseif varnum==5
var=var5
elseif varnum==6
var=var6
end

if vectoryn==1
var_u=var2;
var_v=var3;
end

  [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,var,j_range,station_num, procnum);

  [x_comp,x_v,y_v,z_v,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,var_u,[0, j_max_vector],station_num, procnum);

  [y_comp,x_v,y_v,z_v,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,var_v,[0, j_max_vector],station_num, procnum);
disp('min')
    
     %[minval,minind]=min(u_var);
     %[allminval,allminind]=min(minval);
     %disp('loc of min val')
     %xxxx=x(minind(allminind))
     %yyyy=y(allminind)
     %disp('size')
     %size(u_var)
 
     disp('max')
     max(max(u_var))
     disp('min')
     min(min(u_var))
if type==1
  mycontourf(x, y, u_var, cntnum)
  %caxis([1 1.0008])
  %colormap lines
  hold on
  title([var, ', It= ', num2str(iter)], 'fontsize', 14, 'fontweight', 'b')
  xlabel('x', 'fontsize', 14, 'fontweight', 'b')
  ylabel('y', 'fontsize', 14, 'fontweight', 'b')
  axis square
  if vectoryn==1
    if varnum==2
      quiver(x_v(1:space:end)', y_v(1:space:end)', x_comp(1:space:end,1:space:end), y_comp(1:space:end,1:space:end), 'k', 'Linewidth', 1, 'MaxHeadSize', 1)
    end
  end
  if colorabaropt == 1
  colorbar
  end
  hold off
elseif type==2
  surf(x, y, u_var)
  shading interp
  title([var, ', It= ', num2str(iter)], 'fontsize', 14, 'fontweight', 'b')
  xlabel('x', 'fontsize', 14, 'fontweight', 'b')
  ylabel('y', 'fontsize', 14, 'fontweight', 'b')
  if setsurfscale==0
    axis([min(x), max(x), min(y), max(y), 1-2*0.1*surfscale, 1+1*surfscale])
  end
  if colorabaropt == 1
  colorbar
  end
elseif type==3
  ind1=find(y(:, 1)==0.5);
  number=0;
  plot(x(:, 1), (u_var(ind1, :)-number), 'k', 'Linewidth', 1)
  title([var, ', It= ', num2str(iter)], 'fontsize', 14, 'fontweight', 'b')
  xlabel('x', 'fontsize', 14, 'fontweight', 'b')
  ylabel(var, 'fontsize', 14, 'fontweight', 'b')
  if setsurfscale==0
    %axis([min(x), max(x), -surfscale, surfscale])
    axis([min(x), max(x), 0, surfscale])
  end
  if analyticsoln==1
    hold on
    eta_0_a=0.001;
    k_a=2*pi;
    Re_a=50;
    Fr_a=1;
    eta_a=eta_0_a*cos(-k_a*x(:, 1)+(k_a^2*(iter*dt_write)/Re_a)*sqrt((Re_a/k_a/Fr_a)^2 - 1/4))*exp(-k_a^2*(iter*dt_write)/2/Re_a);
    plot(x(:, 1), eta_a, 'r', 'Linewidth', 1)
    hold off
  end
end

end

function plotgrid

[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
     = res2matlab(file,eps,bounds,var1,j_min_forgrid,j_max_forgrid,station_num,1,x0,n0, procnum);
 
plot(xstm,ystm,'o','MarkerEdgeColor',colorforgrid,'MarkerFaceColor',colorforgrid,'Markersize',mrkszforgrid);
axis equal
set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
 
title('Adaptive Grid', 'fontsize', 14, 'fontweight', 'b')
xlabel('x', 'fontsize', 14, 'fontweight', 'b')
ylabel('y', 'fontsize', 14, 'fontweight', 'b')



end

end
