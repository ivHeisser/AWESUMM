function comparefiles(file1, file2, ivar1, var1, ivar2, var2, ivar3, var3, ivar4, var4, ivar5, var5, ivar6, var6, igrid, iter)
close all
%close all hidden

%Info on types of plots, 
  cntnum=100;   %sets number of contours
  vectoryn=1;   %1-yes, otherwise no, used to plot vectors over first velocity plot
  space=5;      %used to space out vectors
  fileformat = '.fig';
  setsurfscale = 1;   %0-want to set scale for surface/line plots, 1-default
  surfscale = 1e-4;   %set scale for surface/line plots
  savefile = 0;  %1-if want figure saved to file, 0-don't save to file
  dt_write = 0.01;   %used for plotting analytic solution
  analyticsoln=0;      %1-want to plot analytic solution of eta
  colorabaropt = 1;     %if 1, colorbar is on
  diffsize = 1;      %1-if domain is different size

typeall=[3, 1, 1, 1, 1, 1];     %type:  1-contourf, 2-surf, 3-line plot
slice=1;           %slice for using line plot above
%itotal=SUM(ivar1, ivar2, ivar3, ivar4, ivar5, ivar6);
ivarall=[ivar1, ivar2, ivar3, ivar4, ivar5, ivar6];
indices=find(ivarall);
itotal=length(indices);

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
eps=0.0 ;
bounds=[0];
j_range= [0 5];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum='s';

%Plot variable(s)
%scrsz = get(0,'ScreenSize');
figure
%('OuterPosition',[1 scrsz(4)/2 scrsz(3)/2 scrsz(4)/2])

subplot(2, 2, 1)
plotvar(indices(1), typeall(indices(1)))
subplot(2, 2, 2)
plotvar(indices(2), typeall(indices(2)))
subplot(2, 2, 3)
plotvar(indices(3), typeall(indices(3)))
subplot(2, 2, 4)
plotvar(indices(4), typeall(indices(4)))

 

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

j_range=[0, 2]
  [u_var1,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file1,eps,bounds,var,j_range,station_num, procnum);
  
  [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file2,eps,bounds,var,j_range,station_num, procnum);
  if diffsize==1
      y_temp=y(end:-1:1);
  indices=find(y_temp>=-1);
  y_new=y(indices);
  size(u_var1)
  size(u_var2)
  u_var1_new = u_var1(indices, :);
  u_var2_new = u_var2(indices, :);
  else
  u_var1_new = u_var1;
  u_var2_new = u_var2;
  y_new=y;
  end
  
 
%   size(u_var1_new)
%   size(u_var2_new)
%   size(y_new)
%   size(x)
%   
%   size(u_var1)
%   size(u_var2)
%   size(y)
%   [x_comp,x,y,z,nx,ny,nz,dim,time] ...
%       =  inter3d(file1,eps,bounds,var_u,j_range,station_num, procnum);
% 
%   [y_comp,x,y,z,nx,ny,nz,dim,time] ...
%       =  inter3d(file1,eps,bounds,var_v,j_range,station_num, procnum);
% 
% if type==1

error = sqrt(sum(sum((u_var1_new-u_var2_new).^2))/length(u_var1_new(:)))/max(max(u_var1_new))
pause

  mycontourf(x, y_new, abs(u_var1_new-u_var2_new), cntnum)
  hold on
  title([var, ', It= ', num2str(iter)], 'fontsize', 14, 'fontweight', 'b')
  xlabel('x', 'fontsize', 14, 'fontweight', 'b')
  ylabel('y', 'fontsize', 14, 'fontweight', 'b')
%   if vectoryn==1
%     if varnum==2
%       quiver(x(1:space:end)', y(1:space:end)', x_comp(1:space:end,1:space:end), y_comp(1:space:end,1:space:end), 'k', 'Linewidth', 1, 'MaxHeadSize', 1)
%     end
%   end
  if colorabaropt == 1
  colorbar
  end
  hold off
% elseif type==2
%   surf(x, y, u_var)
%   shading interp
%   title([var, ', It= ', num2str(iter)], 'fontsize', 14, 'fontweight', 'b')
%   xlabel('x', 'fontsize', 14, 'fontweight', 'b')
%   ylabel('y', 'fontsize', 14, 'fontweight', 'b')
%   if setsurfscale==0
%     axis([min(x), max(x), min(y), max(y), -2*0.1*surfscale, 1*surfscale])
%   end
%   if colorabaropt == 1
%   colorbar
%   end
% elseif type==3
%   plot(x(:, 1), u_var(slice, :), 'k', 'Linewidth', 1)
%   title([var, ', It= ', num2str(iter)], 'fontsize', 14, 'fontweight', 'b')
%   xlabel('x', 'fontsize', 14, 'fontweight', 'b')
%   ylabel(var, 'fontsize', 14, 'fontweight', 'b')
%   if setsurfscale==0
%     axis([min(x), max(x), -surfscale, surfscale])
%   end
%   if analyticsoln==1
%     hold on
%     eta_0_a=0.001;
%     k_a=2*pi;
%     Re_a=50;
%     Fr_a=1;
%     eta_a=eta_0_a*cos(-k_a*x(:, 1)+(k_a^2*(iter*dt_write)/Re_a)*sqrt((Re_a/k_a/Fr_a)^2 - 1/4))*exp(-k_a^2*(iter*dt_write)/2/Re_a);
%     plot(x(:, 1), eta_a, 'r', 'Linewidth', 1)
%     hold off
%   end
% end
end

% function plotgrid
% 
% [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
%      = res2matlab(file,eps,bounds,var1,j_range(1),j_range(2),station_num,1,x0,n0);
%  
% plot(xstm,ystm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
% set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
%  
% title('Adaptive Grid', 'fontsize', 14, 'fontweight', 'b')
% xlabel('x', 'fontsize', 14, 'fontweight', 'b')
% ylabel('y', 'fontsize', 14, 'fontweight', 'b')
% 
% 
%end

end
